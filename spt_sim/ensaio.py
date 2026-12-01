"""
Um ensaio SPT completo: penetração sob o peso + golpes até cravar 45 cm, contando os golpes
em cada trecho de 15 cm (NBR 6484:2020). N = golpes dos últimos 30 cm.

Dois modos, que dão o mesmo resultado (há teste comparando):
  "golpe": golpe a golpe, como no campo. O enterramento p cresce a cada golpe, o atrito também.
  "curva": simula golpes em ~8 enterramentos entre p0 e 45 cm, interpola a penetração por golpe s(p)
           e integra o número de golpes:  n(a→b) = ∫ dp / s(p).  É ~5–10× mais rápido; usado no banco.

Além disso, um GOLPE DE REFERÊNCIA com p = 30 cm e altura média gera os rótulos de energia
(ER no topo, energia no amostrador, η3, Fd) e os sinais F e v no topo e logo acima do amostrador.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from . import nucleo as nc
from . import odebrecht as od
from .modelo import (G, E_NOMINAL, Martelo, Hastes, SoloAmostrador, montar, golpe, penetracao_por_peso)

TRECHOS = (0.15, 0.30, 0.45)
LIM_GOLPES_TRECHO = 50      # paralisação: mais de 50 golpes num trecho de 15 cm


@dataclass
class Equipamento:
    """Martelo "médio" + dispersão da altura de queda golpe a golpe."""
    martelo: Martelo
    sigma_h: float = 0.0      # desvio-padrão da altura de queda (m)

    def sortear_golpe(self, rng: np.random.Generator | None) -> Martelo:
        if rng is None or self.sigma_h <= 0:
            return self.martelo
        h = float(np.clip(rng.normal(self.martelo.h, self.sigma_h), 0.55, 0.95))
        return replace(self.martelo, h=h)


@dataclass
class ResultadoEnsaio:
    N15: list                 # golpes em cada trecho de 15 cm (contínuo no modo curva)
    N: float                  # golpes dos últimos 30 cm
    recusa: bool
    p0: float                 # penetração sob o peso de hastes + martelo (m)
    rotulos: dict = field(default_factory=dict)
    sinais: dict = field(default_factory=dict)
    golpes: list = field(default_factory=list)   # (p, s) de cada golpe simulado

    @property
    def notacao(self) -> str:
        """Como no boletim: N ou, se houve paralisação, golpes/penetração."""
        if self.p0 >= 0.45:
            return "P/45"
        return f"{self.N:.0f}" if not self.recusa else f"{min(self.N, 99):.0f}*"


def _contar_trechos(ps: np.ndarray, ss: np.ndarray, p0: float):
    """Golpes por trecho a partir da curva s(p) (interpolação de log s)."""
    lo = np.log(np.maximum(ss, 1e-6))
    pf = np.linspace(p0, 0.45, 400)
    sf = np.exp(np.interp(pf, ps, lo))
    dn = np.diff(pf) / (0.5 * (sf[1:] + sf[:-1]))        # golpes em cada sub-intervalo
    pm = 0.5 * (pf[1:] + pf[:-1])
    N15 = []
    for a, b in zip((0.0, 0.15, 0.30), TRECHOS):
        N15.append(float(dn[(pm >= a) & (pm < b)].sum()))
    return N15


def ensaio_spt(eq: Equipamento, hastes: Hastes, solo: SoloAmostrador, modo: str = "curva",
               rng: np.random.Generator | None = None, dz: float = 0.1, alfa_hastes: float = 2.0,
               n_curva: int = 8, p_ref: float = 0.30, fs_sinal: float = 20_000.0,
               n_sinal: int = 1024) -> ResultadoEnsaio:
    mart0 = eq.martelo
    sis = montar(mart0, hastes, dz=dz, alfa_hastes=alfa_hastes)
    W_total = sis.W_sem_martelo + mart0.massa * G
    p0 = penetracao_por_peso(solo, W_total)
    golpes = []
    recusa = False
    if p0 >= 0.45:
        N15, N = [0.0, 0.0, 0.0], 0.0
    elif modo == "golpe":
        N15 = [0, 0, 0]
        p = p0
        while p < 0.45:
            r = golpe(sis, eq.sortear_golpe(rng), solo, p)
            i = min(int(p / 0.15 + 1e-9), 2)
            N15[i] += 1
            golpes.append((p, r.s))
            p += r.s
            if N15[i] > LIM_GOLPES_TRECHO:
                recusa = True
                break
        N = float(N15[1] + N15[2])
    elif modo == "curva":
        ps = np.unique(np.concatenate([np.linspace(p0, 0.45, n_curva), [p_ref]]))
        ps = ps[ps >= p0]
        ss = np.array([golpe(sis, eq.sortear_golpe(rng), solo, float(p)).s for p in ps])
        golpes = list(zip(ps.tolist(), ss.tolist()))
        N15 = _contar_trechos(ps, ss, p0)
        recusa = any(n > LIM_GOLPES_TRECHO for n in N15)
        N = N15[1] + N15[2]
    else:
        raise ValueError(modo)

    # ---------------- golpe de referência (altura média, p = p_ref) -> rótulos de energia
    p_r = max(p_ref, p0)
    if p0 >= 0.45:      # afundou mais de 45 cm sob o peso: referência onde o solo já suporta o peso
        p_r = penetracao_por_peso(solo, W_total, p_max=10.0) + 0.01
    r = golpe(sis, mart0, solo, p_r)
    E = r.E
    ell = hastes.ell
    drho = r.s
    EFV = E[nc.E_TOPO_MAX]
    ER = EFV / E_NOMINAL
    h = r.hist
    t = h[:, 0]
    # ER "de janela curta": só a 1ª onda (até 2ℓ/c + 5 ms), como em parte da literatura
    c = math.sqrt(hastes.E / 7850.0)
    jan = t <= 2 * ell / c + 0.005
    EFV1 = float(np.cumsum(h[jan, 1] * h[jan, 2])[-1] * (t[1] - t[0])) if jan.sum() > 1 else float("nan")
    W_solo = E[nc.W_SOLO_EST] + E[nc.W_SOLO_DIN]
    Mh = sis.massa_hastes
    # η1 "verdadeiro": energia cinética do martelo no impacto / 478 J (perdas da queda; o coxim e a
    # descida posterior do martelo ficam dentro de η3). O ER medido no topo já contém parte do
    # termo Mm·g·Δρ (o martelo desce durante o registro), por isso não serve de η1 "puro".
    eta1_real = 0.5 * mart0.massa * mart0.v0 ** 2 / E_NOMINAL
    base_teo = od.parcela_potencial(drho, Mh, eta1=eta1_real)
    base_teo_ER = od.parcela_potencial(drho, Mh, eta1=ER)
    E_od_nom = od.energia_amostrador(drho, ell, Mh)                      # η1 = 0,761, η3 = 1-0,0042ℓ
    E_od_ER = od.energia_amostrador(drho, ell, Mh, eta1=ER)              # η1 = ER medido
    rot = dict(
        ell_m=ell, prof_m=hastes.prof, massa_hastes_kg=Mh, p0_cm=p0 * 100,
        N15_1=N15[0], N15_2=N15[1], N15_3=N15[2], N=N, recusa=int(recusa),
        p_ref_cm=p_r * 100, Ru_ref_kN=r.Ru / 1e3, Ruf_ref_kN=r.Ruf / 1e3, Rut_ref_kN=r.Rut / 1e3,
        embuchado=int(r.embuchado),
        v0_ms=r.v0, s_ref_mm=drho * 1e3, N_ref_30_s=(0.30 / drho if drho > 0 else np.inf),
        EFV_topo_J=EFV, ER=ER, EFV_1a_onda_J=EFV1, ER_1a_onda=EFV1 / E_NOMINAL,
        E_base_J=E[nc.E_BASE_MAX], E_solo_J=W_solo, E_solo_estatica_J=E[nc.W_SOLO_EST],
        E_solo_viscosa_J=E[nc.W_SOLO_DIN], E_perda_luvas_J=E[nc.W_LUVAS], E_perda_hastes_J=E[nc.W_HASTES],
        E_gravidade_J=E[nc.W_GRAV],
        eta1_real=eta1_real,
        eta3_sim=W_solo / base_teo if base_teo > 0 else np.nan,
        eta3_sim_ER=W_solo / base_teo_ER if base_teo_ER > 0 else np.nan,
        eta3_odebrecht=od.eta3_odebrecht(ell),
        razao_base_topo=E[nc.E_BASE_MAX] / EFV if EFV > 0 else np.nan,
        E_odebrecht_nominal_J=E_od_nom, E_odebrecht_ER_J=E_od_ER,
        Fd_sim_kN=od.forca_dinamica(W_solo, drho) / 1e3,
        Fd_odebrecht_kN=od.forca_dinamica(E_od_ER, drho) / 1e3,
        Fd_sobre_Ru=od.forca_dinamica(W_solo, drho) / r.Ru if drho > 0 else np.nan,
        n_impactos=E[nc.N_IMPACTOS], F_topo_max_kN=E[nc.F_TOPO_MAX] / 1e3,
        F_topo_min_kN=E[nc.F_TOPO_MIN] / 1e3, F_base_max_kN=E[nc.F_BASE_MAX] / 1e3,
        t_golpe_s=E[nc.T_FIM],
    )
    rot["N60"] = od.N60(N, ER)
    rot["N_x_ER"] = N * ER
    # sinais do golpe de referência reamostrados (como um SPT Analyzer / PDA no topo e na base)
    tt = np.arange(n_sinal) / fs_sinal
    sinais = {k: np.interp(tt, t, h[:, i]).astype(np.float32)
              for i, k in ((1, "F_topo"), (2, "v_topo"), (3, "F_base"), (4, "v_base"), (5, "u_amostrador"))}
    sinais["t"] = tt.astype(np.float32)
    return ResultadoEnsaio(N15=list(N15), N=float(N), recusa=recusa, p0=p0, rotulos=rot,
                           sinais=sinais, golpes=golpes)
