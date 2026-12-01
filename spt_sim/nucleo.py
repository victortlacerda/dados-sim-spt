"""
Núcleo numérico: integração explícita da cadeia massa-mola (equação da onda de Smith) COM GRAVIDADE.

Por que a gravidade importa no SPT (Odebrecht et al., 2005):
    depois do impacto, o martelo e as hastes continuam descendo junto com o amostrador.
    A energia potencial perdida nessa descida, (M_martelo + M_hastes)·g·Δρ, também é entregue ao solo.
    Em hastes longas e solos moles (Δρ grande) esse termo deixa de ser desprezível.
    Sem gravidade no modelo, essa parcela simplesmente não existiria.

Nós (de cima para baixo) e molas j (entre o nó j e o nó j+1). Tipos de mola:
    0  linear (aço da haste, rosca apertada)
    1  só compressão com restituição e (coxim do martelo): carrega com k, descarrega com k/e²;
       a memória de compressão máxima zera quando o contato abre (permite novos impactos)
    2  luva com folga (backlash): comprime linear para c > 0, força nula para -folga < c < 0,
       tração k·(c + folga) para c < -folga; tem amortecedor cd quando em contato

Solo (só no nó do amostrador, `i_solo`) — lei de Smith:
    atrito (interno + externo): elastoplástico nos dois sentidos, quake qf, damping Jf·Ruf·v
    ponta (anel do amostrador): só compressão, quake qt, damping Jt·Rut·v (só com contato)

Convenção: u, v positivos PARA BAIXO; força de compressão positiva.
Integração: Euler simplético (como Smith 1960):  v += a·dt ;  u += v·dt
"""
from __future__ import annotations

import numpy as np

try:
    from numba import njit
    TEM_NUMBA = True
except ImportError:  # funciona sem numba, só que ~100x mais lento
    TEM_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

# índices do vetor de energias devolvido pelo núcleo
E_TOPO, E_BASE, W_SOLO_EST, W_SOLO_DIN, W_LUVAS, W_HASTES, W_GRAV, E_TOPO_MAX, E_BASE_MAX, \
    N_IMPACTOS, T_FIM, F_TOPO_MAX, F_TOPO_MIN, F_BASE_MAX = range(14)
N_ENERGIAS = 14


@njit(cache=True)
def _forca_mola(j, c, k, tipo, folga, e2, cmax):
    tp = tipo[j]
    if tp == 0:
        return k[j] * c
    if tp == 1:
        if c <= 0.0:
            cmax[j] = 0.0
            return 0.0
        if c >= cmax[j]:
            cmax[j] = c
            return k[j] * c
        f = k[j] * cmax[j] - (k[j] / e2[j]) * (cmax[j] - c)
        return f if f > 0.0 else 0.0
    # tipo 2: luva com folga
    if c > 0.0:
        return k[j] * c
    if c < -folga[j]:
        return k[j] * (c + folga[j])
    return 0.0


@njit(cache=True)
def integrar(m, fg, alfa, k, tipo, folga, e2, cd, u, v, cmax, solo, up, i_solo, i0,
             dt, n_max, t_min, v_tol, j_topo, j_base, a_reg, hist):
    """
    Integra até o golpe acabar (solo sem deslizar há 30 ms, martelo apoiado com |v| < v_tol) ou n_max passos.

    m, fg, alfa: massa, peso (m·g) e amortecimento proporcional à massa (1/s) de cada nó
    k, tipo, folga, e2, cd: molas
    u, v, cmax, up: estado (alterado no lugar)
    solo = [Ruf, qf, Jf, Rut, qt, Jt, dRuf_dp, Ruf_max]
           o atrito cresce durante o golpe com o avanço do amostrador (mais área de fuste enterrada):
           Ruf(t) = min(Ruf + dRuf_dp·max(u - u_inicial, 0), Ruf_max)
    up = [offset plástico do atrito, da ponta]
    i0: primeiro nó ativo (1 = martelo fora, usado só em testes)
    hist: matriz [n_reg × 6] -> t, F_topo, v_topo, F_base, v_base, u_amostrador (a cada a_reg passos)
    Devolve (nº de registros, vetor de energias).
    """
    n = m.size
    ns = k.size
    E = np.zeros(N_ENERGIAS)
    f = np.zeros(n)
    Fs = np.zeros(ns)
    Ruf0, qf, Jf, Rut, qt, Jt, dRdp, Rufmax = solo[0], solo[1], solo[2], solo[3], solo[4], solo[5], solo[6], solo[7]
    us0 = u[i_solo]
    Ruf = Ruf0
    kt = Rut / qt if qt > 0 else 0.0
    contato_ant = True
    t_sem_contato = 0.0
    t_ult_desliz = 0.0
    f_imp = 5.0 * m[0] * 9.81
    n_reg = 0
    for s in range(n_max):
        # ---- forças nas molas
        for j in range(i0, ns):
            Fs[j] = _forca_mola(j, u[j] - u[j + 1], k, tipo, folga, e2, cmax)
        # ---- conta impactos martelo-cabeça (contato que abre e fecha)
        # (novo impacto = força no coxim > 5 × peso do martelo depois de >= 1 ms sem contato)
        if Fs[0] <= 0.0:
            t_sem_contato += dt
        else:
            if Fs[0] > f_imp and t_sem_contato >= 0.001:
                E[N_IMPACTOS] += 1.0
            if Fs[0] > f_imp:
                t_sem_contato = 0.0
        # ---- registro
        if s % a_reg == 0 and n_reg < hist.shape[0]:
            hist[n_reg, 0] = s * dt
            hist[n_reg, 1] = Fs[j_topo]
            hist[n_reg, 2] = 0.5 * (v[j_topo] + v[j_topo + 1])
            hist[n_reg, 3] = Fs[j_base]
            hist[n_reg, 4] = 0.5 * (v[j_base] + v[j_base + 1])
            hist[n_reg, 5] = u[i_solo]
            n_reg += 1
        if Fs[j_topo] > E[F_TOPO_MAX]:
            E[F_TOPO_MAX] = Fs[j_topo]
        if Fs[j_topo] < E[F_TOPO_MIN]:
            E[F_TOPO_MIN] = Fs[j_topo]
        if Fs[j_base] > E[F_BASE_MAX]:
            E[F_BASE_MAX] = Fs[j_base]
        # ---- resultante: gravidade, molas, amortecimentos
        for i in range(i0, n):
            f[i] = fg[i] - alfa[i] * m[i] * v[i]
        for j in range(i0, ns):
            fj = Fs[j]
            if tipo[j] == 2 and cd[j] > 0.0 and fj != 0.0:
                dv = v[j] - v[j + 1]
                fd = cd[j] * dv
                fj += fd
                E[W_LUVAS] += fd * dv * dt
            f[j] -= fj
            f[j + 1] += fj
        # ---- solo no amostrador
        us = u[i_solo]
        vs = v[i_solo]
        Rs = 0.0
        Rd = 0.0
        if dRdp > 0.0 and us > us0:
            Ruf = min(Ruf0 + dRdp * (us - us0), Rufmax)
        if Ruf > 0.0:
            rf = Ruf / qf * (us - up[0])
            if rf > Ruf:
                up[0] = us - qf
                t_ult_desliz = s * dt
                rf = Ruf
            elif rf < -Ruf:
                up[0] = us + qf
                t_ult_desliz = s * dt
                rf = -Ruf
            Rs += rf
            Rd += Jf * Ruf * vs
        if Rut > 0.0:
            rt = kt * (us - up[1])
            if rt > Rut:
                up[1] = us - qt
                rt = Rut
                t_ult_desliz = s * dt
            if rt > 0.0:
                Rs += rt
                rd = Jt * Rut * vs
                if rt + rd < 0.0:
                    rd = -rt
                Rd += rd
        f[i_solo] -= Rs + Rd
        # ---- energias (potência × dt, com v no início do passo)
        E[E_TOPO] += Fs[j_topo] * 0.5 * (v[j_topo] + v[j_topo + 1]) * dt
        E[E_BASE] += Fs[j_base] * 0.5 * (v[j_base] + v[j_base + 1]) * dt
        if E[E_TOPO] > E[E_TOPO_MAX]:
            E[E_TOPO_MAX] = E[E_TOPO]
        if E[E_BASE] > E[E_BASE_MAX]:
            E[E_BASE_MAX] = E[E_BASE]
        E[W_SOLO_EST] += Rs * vs * dt
        E[W_SOLO_DIN] += Rd * vs * dt
        for i in range(i0, n):
            E[W_HASTES] += alfa[i] * m[i] * v[i] * v[i] * dt
            E[W_GRAV] += fg[i] * v[i] * dt
        # ---- integração
        for i in range(i0, n):
            v[i] += f[i] / m[i] * dt
            u[i] += v[i] * dt
        # ---- parada: sem deslizamento no solo há 30 ms, martelo apoiado e quase parado
        t = s * dt
        if t > t_min and t - t_ult_desliz > 0.03 and Fs[0] > 0.0 and abs(v[0]) < v_tol:
            break
    E[T_FIM] = s * dt
    return n_reg, E
