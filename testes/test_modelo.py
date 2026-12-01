"""
Verificações físicas do modelo (python -m pytest testes -q).

1. Sem solo e sem perdas, a onda percorre as hastes com c = √(E/ρ) (chegada na base em ℓ/c).
2. Na 1ª onda, F = Z·v no topo (onda descendente pura), com Z = E·A/c.
3. Balanço de energia: energia cinética do martelo + trabalho da gravidade =
   solo + luvas + hastes + perdas no coxim + energia residual (fecha em poucos %).
4. Estado estático: a composição apoiada no solo está em equilíbrio (nada se mexe sem o golpe).
5. Mais resistência -> mais golpes; mais energia (η da queda) -> menos golpes.
6. Luvas frouxas dissipam energia e reduzem η3 em hastes longas.
7. Os modos "golpe a golpe" e "curva" dão o mesmo N (± 15% + 1 golpe).
8. Convergência da malha: dz = 0,1 m × 0,05 m (penetração e energia < 3%).
9. Penetração pelo peso: solo muito mole + hastes longas -> P/45.
"""
import math
import numpy as np
import pytest

from spt_sim.modelo import (Martelo, Hastes, SoloAmostrador, montar, golpe, montar_luvas, G,
                            estado_estatico, E_NOMINAL)
from spt_sim.ensaio import Equipamento, ensaio_spt
from spt_sim import nucleo as nc

SOLO = SoloAmostrador("areia_siltosa", qb=3.5e6, f_ext=45e3, f_int=40e3, qf=0.8e-3, qt=1.2e-3, Jf=0.15, Jt=0.20)


def _hastes(ell, est="apertada"):
    return Hastes(ell=ell, prof=ell - 1, luvas=montar_luvas(ell, est))


def test_velocidade_da_onda_e_F_igual_Zv():
    h = _hastes(20.0)
    mart = Martelo(eta_queda=1.0)
    sis = montar(mart, h)
    r = golpe(sis, mart, SOLO, 0.30)
    t, Ft, vt, Fb = r.hist[:, 0], r.hist[:, 1], r.hist[:, 2], r.hist[:, 3]
    c = math.sqrt(205e9 / 7850)
    # chegada na base: força passa de 5 kN acima do peso estático
    i = np.argmax(Fb > Fb[0] + 5e3)
    assert abs(t[i] - (h.ell - 0.4) / c) < 0.4e-3
    Z = 205e9 * h.A / c
    jan = (t > 0.3e-3) & (t < 2 * (h.ell - 0.4) / c * 0.9)
    erro = np.abs(Ft[jan] - Z * vt[jan]).mean() / Ft[jan].max()
    assert erro < 0.08


def test_balanco_de_energia():
    h = _hastes(15.0)
    mart = Martelo(eta_queda=1.0, e_coxim=1.0)   # coxim elástico: sem perda de restituição
    sis = montar(mart, h, alfa_hastes=0.0)
    r = golpe(sis, mart, SOLO, 0.30)
    E = r.E
    entrada = 0.5 * mart.massa * mart.v0 ** 2 + E[nc.W_GRAV]
    saida = E[nc.W_SOLO_EST] + E[nc.W_SOLO_DIN] + E[nc.W_LUVAS] + E[nc.W_HASTES]
    assert saida / entrada == pytest.approx(1.0, abs=0.06)   # o resto é energia elástica/cinética residual


def test_estado_estatico_em_equilibrio():
    h = _hastes(25.0)
    mart = Martelo()
    sis = montar(mart, h)
    Ruf, Rut, _ = SOLO.resistencias(0.2)
    u, up = estado_estatico(sis, Ruf, SOLO.qf, Rut, SOLO.qt, sis.W_sem_martelo)
    v = np.zeros(u.size); cmax = np.zeros(sis.k.size)
    hist = np.zeros((1000, 6))
    u0 = u.copy()
    sol = np.array([Ruf, SOLO.qf, SOLO.Jf, Rut, SOLO.qt, SOLO.Jt, 0.0, Ruf])
    nc.integrar(sis.m, sis.m * G, sis.alfa, sis.k, sis.tipo, sis.folga, sis.e2, sis.cd, u, v, cmax, sol, up,
                sis.i_solo, 1, sis.dt, 2000, 1.0, 0.0, sis.j_topo, sis.j_base, 10, hist)
    assert np.abs(u[1:] - u0[1:]).max() < 1e-6


def test_tendencias_resistencia_e_energia():
    h = _hastes(10.0)
    duro = SoloAmostrador("areia", qb=9e6, f_ext=75e3, f_int=70e3, qf=0.8e-3, qt=1.0e-3, Jf=0.1, Jt=0.15)
    N_mole = ensaio_spt(Equipamento(Martelo()), h, SOLO, n_curva=4).N
    N_duro = ensaio_spt(Equipamento(Martelo()), h, duro, n_curva=4).N
    assert N_duro > 1.5 * N_mole
    N_fraco = ensaio_spt(Equipamento(Martelo(eta_queda=0.65)), h, duro, n_curva=4).N
    N_forte = ensaio_spt(Equipamento(Martelo(eta_queda=0.95)), h, duro, n_curva=4).N
    assert N_fraco > 1.15 * N_forte


def test_luvas_frouxas_dissipam():
    r_ok = ensaio_spt(Equipamento(Martelo()), _hastes(35.0, "apertada"), SOLO, n_curva=3).rotulos
    r_fr = ensaio_spt(Equipamento(Martelo()), _hastes(35.0, "frouxa"), SOLO, n_curva=3).rotulos
    assert r_fr["E_perda_luvas_J"] > 5 * r_ok["E_perda_luvas_J"]
    assert r_fr["eta3_sim"] < r_ok["eta3_sim"] - 0.02


def test_golpe_a_golpe_igual_curva():
    h = _hastes(12.0)
    eq = Equipamento(Martelo())
    Ng = ensaio_spt(eq, h, SOLO, modo="golpe").N
    Nc = ensaio_spt(eq, h, SOLO, modo="curva").N
    assert abs(Ng - Nc) <= 0.15 * Nc + 1


def test_convergencia_malha():
    h = _hastes(15.0)
    mart = Martelo()
    r1 = golpe(montar(mart, h, dz=0.10), mart, SOLO, 0.30)
    r2 = golpe(montar(mart, h, dz=0.05), mart, SOLO, 0.30)
    assert r1.s == pytest.approx(r2.s, rel=0.03)
    assert r1.E[nc.E_TOPO_MAX] == pytest.approx(r2.E[nc.E_TOPO_MAX], rel=0.03)


def test_penetracao_pelo_peso():
    mole = SoloAmostrador("argila", qb=0.15e6, f_ext=3e3, f_int=3e3)
    r = ensaio_spt(Equipamento(Martelo()), _hastes(35.0), mole, n_curva=3)
    assert r.p0 >= 0.45 and r.notacao == "P/45" and r.N == 0
