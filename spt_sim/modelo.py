"""
Montagem do sistema do SPT (NBR 6484:2020) como cadeia massa-mola e simulação de UM golpe.

    martelo 65 kg (massa concentrada), velocidade de impacto v0 = √(2·g·h·η_queda)
      │ coxim de madeira dura (ou aço-aço): mola só de compressão, restituição e
    cabeça de bater 3,5–4,5 kg, rosqueada na haste
      │ hastes de aço Ø 33,4 mm, 3,23 kg/m, em peças de 1, 2 ou 3 m
      │   luva em cada emenda: massa concentrada + mola com folga e amortecedor
      │ ...
    amostrador Raymond (Ø ext. 50,8 mm, int. 34,9 mm): cabeça + corpo
      └─ solo: atrito externo + atrito interno + ponta no anel  (lei de Smith)

Comprimento das hastes ℓ (Odebrecht et al. 2005) = do topo da composição (cabeça de bater)
até o amostrador = profundidade do amostrador + altura das hastes acima da boca do furo.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import nucleo as nc

G = 9.81
RHO_ACO, E_ACO = 7850.0, 205e9
M_MARTELO, H_NOMINAL = 65.0, 0.75
E_NOMINAL = M_MARTELO * G * H_NOMINAL          # 478,2 J

# amostrador-padrão brasileiro (NBR 6484)
DE_AMOST, DI_AMOST = 0.0508, 0.0349
A_ANEL = math.pi / 4 * (DE_AMOST ** 2 - DI_AMOST ** 2)       # 10,7 cm²
A_INTERNA = math.pi / 4 * DI_AMOST ** 2                       # 9,6 cm²


# ----------------------------------------------------------------------------- equipamento
@dataclass
class Martelo:
    sistema: str = "manual_corda"   # manual_corda | manual_gatilho | automatico
    massa: float = M_MARTELO
    h: float = H_NOMINAL            # altura de queda efetiva deste golpe (m)
    eta_queda: float = 0.85         # perdas na queda (atrito da corda/guia): v0² = 2·g·h·η
    k_coxim: float = 2.5e8          # rigidez do coxim (N/m)
    e_coxim: float = 0.7            # restituição do coxim
    m_cabeca: float = 4.0           # cabeça de bater (kg)
    coxim: str = "madeira"          # madeira | madeira_gasta | aco

    @property
    def v0(self) -> float:
        return math.sqrt(2 * G * self.h * self.eta_queda)


@dataclass
class Luva:
    z: float                 # distância a partir do topo das hastes (m)
    estado: str = "apertada"  # apertada | frouxa | desgastada
    massa: float = 0.5       # kg
    k_fator: float = 1.0     # rigidez relativa à da haste
    folga: float = 0.0       # folga de rosca (m)
    zeta: float = 0.0        # amortecimento da junta (fração do crítico)


@dataclass
class Hastes:
    ell: float               # comprimento total das hastes ℓ (m), da cabeça ao amostrador
    prof: float              # profundidade do amostrador (m)
    massa_m: float = 3.23    # kg/m
    luvas: list = field(default_factory=list)
    E: float = E_ACO

    @property
    def A(self) -> float:
        return self.massa_m / RHO_ACO

    @property
    def massa(self) -> float:
        return self.massa_m * self.ell + sum(l.massa for l in self.luvas)


def montar_luvas(ell: float, estados, rng: np.random.Generator | None = None,
                 pecas=(3.0,)) -> list:
    """Monta a composição a partir do amostrador com peças de 3 m (a última, no topo, é cortada:
    na prática é uma peça de 1, 2 ou 3 m). `estados`: um estado ou uma lista por luva."""
    z = []
    pos = ell
    while True:
        pos -= pecas[0]
        if pos <= 0.3:
            break
        z.append(pos)
    z = sorted(z)
    if isinstance(estados, str):
        estados = [estados] * len(z)
    luvas = []
    for zi, est in zip(z, estados):
        luvas.append(luva_padrao(zi, est, rng))
    return luvas


def luva_padrao(z: float, estado: str, rng: np.random.Generator | None = None) -> Luva:
    r = rng if rng is not None else None
    u = (lambda a, b: float(r.uniform(a, b))) if r is not None else (lambda a, b: 0.5 * (a + b))
    if estado == "apertada":
        return Luva(z, estado, massa=u(0.4, 0.6), k_fator=u(0.9, 1.0), folga=0.0, zeta=u(0.0, 0.02))
    if estado == "frouxa":
        return Luva(z, estado, massa=u(0.4, 0.6), k_fator=u(0.6, 0.9), folga=u(0.05e-3, 0.40e-3), zeta=u(0.02, 0.08))
    if estado == "desgastada":
        return Luva(z, estado, massa=u(0.4, 0.6), k_fator=u(0.3, 0.6), folga=u(0.0, 0.15e-3), zeta=u(0.05, 0.15))
    raise ValueError(estado)


# ----------------------------------------------------------------------------- solo
@dataclass
class SoloAmostrador:
    """Resistências unitárias "verdadeiras" no amostrador + parâmetros de Smith."""
    tipo: str
    qb: float          # resistência de ponta unitária no anel (Pa)
    f_ext: float       # atrito unitário externo (Pa)
    f_int: float       # atrito unitário interno (Pa)
    qf: float = 1.0e-3   # quake do atrito (m)
    qt: float = 1.5e-3   # quake da ponta (m)
    Jf: float = 0.3      # damping de Smith do atrito (s/m)
    Jt: float = 0.5      # damping de Smith da ponta (s/m)

    def resistencias(self, p: float):
        """Resistência estática (N) com o amostrador enterrado p (m) no solo do fundo do furo.
        Atrito interno limitado pela capacidade do "tampão" (embuchamento): qb·A_interna."""
        Rext = self.f_ext * math.pi * DE_AMOST * p
        Rint = self.f_int * math.pi * DI_AMOST * p
        Rint_lim = min(Rint, self.qb * A_INTERNA)
        Rponta = self.qb * A_ANEL
        return Rext + Rint_lim, Rponta, Rint > self.qb * A_INTERNA

    def gradiente_atrito(self, p: float, dp: float = 0.01):
        """dRuf/dp (N/m) e o atrito máximo dentro dos 45 cm do ensaio (para o crescimento durante o golpe)."""
        a, _, _ = self.resistencias(p)
        b, _, _ = self.resistencias(p + dp)
        amax, _, _ = self.resistencias(0.60)
        return (b - a) / dp, amax

    def Ru(self, p: float) -> float:
        a, b, _ = self.resistencias(p)
        return a + b


# ----------------------------------------------------------------------------- montagem
@dataclass
class Sistema:
    m: np.ndarray
    k: np.ndarray
    tipo: np.ndarray
    folga: np.ndarray
    e2: np.ndarray
    cd: np.ndarray
    alfa: np.ndarray
    i_solo: int
    j_topo: int
    j_base: int
    dt: float
    W_sem_martelo: float     # peso de cabeça + hastes + luvas + amostrador (N)
    massa_hastes: float      # tudo abaixo do martelo (kg) — o "Mh" de Odebrecht


def montar(mart: Martelo, hastes: Hastes, dz: float = 0.1, prof_sensor_topo: float = 0.4,
           alfa_hastes: float = 2.0, cfl: float = 0.85) -> Sistema:
    EA = hastes.E * hastes.A
    nr = max(4, int(math.ceil(hastes.ell / dz)))
    dzr = hastes.ell / nr
    m_r = RHO_ACO * hastes.A * dzr
    # amostrador: cabeça 0,15 m maciça (Ø 50,8, furo 20 mm) + corpo 0,60 m (anel)
    A_cab = math.pi / 4 * (DE_AMOST ** 2 - 0.020 ** 2)
    seg_am = [(A_cab, 0.075)] * 2 + [(A_ANEL, 0.10)] * 6
    # massas
    m = [mart.massa, mart.m_cabeca] + [m_r] * nr + [RHO_ACO * a * d for a, d in seg_am]
    m = np.array(m, float)
    m[1] += 0.5 * m_r            # meia massa do primeiro segmento junto da cabeça
    # molas
    k = [mart.k_coxim, 2 * EA / dzr] + [EA / dzr] * (nr - 1)
    tipo = [1, 0] + [0] * (nr - 1)
    folga = [0.0] * len(k)
    e2 = [mart.e_coxim ** 2] + [1.0] * (len(k) - 1)
    # haste -> cabeça do amostrador (rosca): meia haste em série com meia cabeça
    k_jun = 1 / (dzr / (2 * EA) + seg_am[0][1] / (2 * hastes.E * seg_am[0][0]))
    k += [k_jun]; tipo += [0]; folga += [0.0]; e2 += [1.0]
    for i in range(1, len(seg_am)):
        (a1, d1), (a2, d2) = seg_am[i - 1], seg_am[i]
        k += [1 / (d1 / (2 * hastes.E * a1) + d2 / (2 * hastes.E * a2))]
        tipo += [0]; folga += [0.0]; e2 += [1.0]
    k = np.array(k); tipo = np.array(tipo, np.int64); folga = np.array(folga); e2 = np.array(e2)
    cd = np.zeros(k.size)
    # luvas: mola j = 2 + índice do segmento acima da junta - 1  (nós 2..nr+1 são as hastes)
    for lv in hastes.luvas:
        js = int(min(max(round(lv.z / dzr), 1), nr - 1))   # junta entre segmento js-1 e js
        j = 1 + js                                           # mola entre os nós (1+js) e (2+js)
        k[j] *= lv.k_fator
        tipo[j] = 2
        folga[j] = lv.folga
        m[1 + js] += 0.5 * lv.massa
        m[2 + js] += 0.5 * lv.massa
        cd[j] = lv.zeta * 2 * math.sqrt(k[j] * 0.5 * (m[1 + js] + m[2 + js]))
    alfa = np.full(m.size, alfa_hastes)
    alfa[0] = 0.0
    # passo de tempo (Gershgorin), com rigidez de descarga do coxim k/e²
    kk = np.where(tipo == 1, k / e2, k)
    soma = np.zeros(m.size)
    soma[:-1] += kk
    soma[1:] += kk
    w2 = 2 * soma / m
    dt = cfl * 2 / math.sqrt(w2.max())
    j_topo = 1 + int(round(prof_sensor_topo / dzr))
    j_base = 1 + nr - 2          # mola entre os dois últimos segmentos de haste (logo acima do amostrador)
    return Sistema(m=m, k=k, tipo=tipo, folga=folga, e2=e2, cd=cd, alfa=alfa,
                   i_solo=m.size - 1, j_topo=j_topo, j_base=j_base, dt=dt,
                   W_sem_martelo=float(m[1:].sum() * G), massa_hastes=float(m[1:].sum()))


# ----------------------------------------------------------------------------- estado estático
def estado_estatico(sis: Sistema, Ruf: float, qf: float, Rut: float, qt: float, W: float):
    """Deslocamentos de equilíbrio com o peso W apoiado no solo (martelo fora).
    Devolve (u, up) ou None se W > Ru (a composição afunda pelo próprio peso)."""
    kf, kt = Ruf / qf, Rut / qt
    if W > Ruf + Rut:
        return None
    ub = W / (kf + kt)
    upf = upt = 0.0
    if kf * ub > Ruf:                       # atrito plastifica primeiro
        ub = (W - Ruf) / kt; upf = ub - qf
    elif kt * ub > Rut:                     # ponta plastifica primeiro
        ub = (W - Rut) / kf; upt = ub - qt
    n = sis.m.size
    u = np.zeros(n)
    u[-1] = ub
    peso_acima = np.cumsum(sis.m * G)      # peso dos nós 0..j
    peso_acima -= sis.m[0] * G              # martelo fora
    for j in range(n - 2, 0, -1):           # mola j comprime com o peso dos nós 1..j
        Fj = peso_acima[j]
        c = Fj / sis.k[j] if sis.tipo[j] != 1 else 0.0
        u[j] = u[j + 1] + c
    u[0] = u[1]
    return u, np.array([upf, upt])


# ----------------------------------------------------------------------------- um golpe
@dataclass
class ResultadoGolpe:
    p: float                 # enterramento do amostrador antes do golpe (m)
    s: float                 # penetração permanente do golpe (m)
    E: np.ndarray            # vetor de energias do núcleo
    hist: np.ndarray         # t, F_topo, v_topo, F_base, v_base, u_amostrador
    Ru: float
    Ruf: float
    Rut: float
    embuchado: bool
    v0: float

    def __getitem__(self, i):
        return self.E[i]


def golpe(sis: Sistema, mart: Martelo, solo: SoloAmostrador, p: float, t_max: float = 1.0,
          registro_dt: float = 5e-5, v_tol: float = 0.05) -> ResultadoGolpe:
    Ruf, Rut, emb = solo.resistencias(p)
    Ruf = max(Ruf, 1.0)
    est = estado_estatico(sis, Ruf, solo.qf, Rut, solo.qt, sis.W_sem_martelo)
    if est is None:
        raise ValueError("A composição afunda pelo peso próprio: trate antes com penetracao_por_peso().")
    u, up = est
    u0_amost = u[-1]
    v = np.zeros(u.size)
    v[0] = mart.v0
    cmax = np.zeros(sis.k.size)
    dt = sis.dt
    n_max = int(t_max / dt)
    a_reg = max(1, int(round(registro_dt / dt)))
    hist = np.zeros((n_max // a_reg + 2, 6))
    dRdp, Rufmax = solo.gradiente_atrito(p)
    solo_v = np.array([Ruf, solo.qf, solo.Jf, Rut, solo.qt, solo.Jt, dRdp, max(Rufmax, Ruf)])
    nreg, E = nc.integrar(sis.m, sis.m * G, sis.alfa, sis.k, sis.tipo, sis.folga, sis.e2, sis.cd,
                          u, v, cmax, solo_v, up, sis.i_solo, 0, dt, n_max, 0.03, v_tol,
                          sis.j_topo, sis.j_base, a_reg, hist)
    hist = hist[:nreg]
    # posição final: média dos últimos 20 ms (filtra a vibração residual) e retirada do martelo
    t = hist[:, 0]
    fim = t >= t[-1] - 0.02
    u_fim = float(hist[fim, 5].mean())
    Ruf_fim = min(Ruf + dRdp * max(u_fim - u0_amost, 0.0), max(Rufmax, Ruf))
    kf, kt = Ruf_fim / solo.qf, Rut / solo.qt
    s = u_fim - mart.massa * G / (kf + kt) - u0_amost     # descarga elástica do peso do martelo
    hist[:, 5] -= u0_amost
    return ResultadoGolpe(p=p, s=max(s, 0.0), E=E, hist=hist, Ru=Ruf + Rut, Ruf=Ruf, Rut=Rut,
                          embuchado=emb, v0=mart.v0)


def penetracao_por_peso(solo: SoloAmostrador, W: float, p_max: float = 0.45) -> float:
    """Enterramento p em que Ru(p) = W (NBR 6484: penetração sob o peso de hastes + martelo)."""
    if solo.Ru(0.0) >= W:
        return 0.0
    if solo.Ru(p_max) < W:
        return p_max
    a, b = 0.0, p_max
    for _ in range(50):
        c = 0.5 * (a + b)
        if solo.Ru(c) < W:
            a = c
        else:
            b = c
    return b          # menor enterramento com Ru >= W
