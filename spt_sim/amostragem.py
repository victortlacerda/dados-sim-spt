"""
Sorteio dos casos do banco: solo no amostrador, equipamento e composição de hastes.

SOLO — a "verdade" é dada como num ensaio de cone (CPT), independente do SPT:
    qc  (resistência de ponta)  log-uniforme na faixa do tipo de solo
    Rf  (razão de atrito fs/qc) uniforme na faixa do tipo
    qb  = qc · U(0,50; 0,75)        ponta unitária no anel do amostrador
    f_ext = fs · U(0,50; 0,95)      atrito externo   (fs = Rf · qc)
    (os fatores foram CALIBRADOS para que a mediana de (qc/pa)/N60 por tipo de solo caia nas faixas de
     Robertson et al. 1983 — ver README; as conclusões sobre energia, ℓ e luvas não dependem deles)
    f_int = f_ext · U(0,5; 1,5)     atrito interno (limitado pelo embuchamento, em modelo.py)
    quake e damping de Smith com dispersão lognormal em torno de medianas por tipo.
Assim a razão qc/N60 SAI da simulação e pode ser comparada às correlações publicadas
(Robertson, Campanella & Wightman 1983; Kulhawy & Mayne 1990) — validação independente.

EQUIPAMENTO (NBR 6484: martelo 65 kg, 75 cm):
    manual_corda    corda e roldana, operador solta o martelo: altura e perdas variáveis
    manual_gatilho  levantamento manual com desarme mecânico na altura certa
    automatico      levantamento e desarme mecânicos
COXIM: madeira dura nova, madeira gasta (mais rígida, menos restituição) ou aço-aço.
LUVAS: estado geral da composição — boas | mistas | ruins (probabilidade de luva frouxa/desgastada).
"""
from __future__ import annotations

import math
import numpy as np

from .modelo import Martelo, Hastes, SoloAmostrador, montar_luvas, luva_padrao
from .ensaio import Equipamento

# tipo: qc (MPa), Rf (%), medianas de Smith: Jt, Jf (s/m), qt, qf (mm)
TIPOS = {
    "argila":         dict(qc=(0.3, 2.5), Rf=(3.0, 7.0), Jt=0.50, Jf=0.35, qt=2.5, qf=1.5),
    "silte_argiloso": dict(qc=(0.8, 4.0), Rf=(2.5, 5.0), Jt=0.40, Jf=0.30, qt=2.0, qf=1.2),
    "silte_arenoso":  dict(qc=(2.0, 8.0), Rf=(1.5, 3.0), Jt=0.30, Jf=0.20, qt=1.5, qf=1.0),
    "areia_siltosa":  dict(qc=(3.0, 15.0), Rf=(1.0, 2.0), Jt=0.20, Jf=0.15, qt=1.2, qf=0.8),
    "areia":          dict(qc=(4.0, 30.0), Rf=(0.4, 1.2), Jt=0.15, Jf=0.10, qt=1.0, qf=0.8),
}
NOMES_TIPOS = list(TIPOS)
CLASSE_SOLO = {"argila": "fino", "silte_argiloso": "fino", "silte_arenoso": "intermediario",
               "areia_siltosa": "granular", "areia": "granular"}
TIPOS_DA_CLASSE = {"fino": ["argila", "silte_argiloso"], "intermediario": ["silte_arenoso"],
                   "granular": ["areia_siltosa", "areia"]}
SISTEMAS = ["manual_corda", "manual_gatilho", "automatico"]
ESTADO_LUVAS = {"boas": (0.0, 0.0), "mistas": (0.30, 0.10), "ruins": (0.50, 0.30)}  # P(frouxa), P(desgastada)


def _ln(rng, mediana, sigma, lo, hi):
    return float(np.clip(mediana * rng.lognormal(0.0, sigma), lo, hi))


def sortear_solo(rng: np.random.Generator, tipo: str | None = None) -> tuple[SoloAmostrador, dict]:
    tipo = tipo or NOMES_TIPOS[int(rng.integers(len(NOMES_TIPOS)))]
    P = TIPOS[tipo]
    qc = math.exp(rng.uniform(math.log(P["qc"][0]), math.log(P["qc"][1]))) * 1e6
    Rf = rng.uniform(*P["Rf"]) / 100
    fs = Rf * qc
    solo = SoloAmostrador(
        tipo=tipo,
        qb=qc * rng.uniform(0.50, 0.75),
        f_ext=fs * rng.uniform(0.50, 0.95),
        f_int=0.0,
        qf=_ln(rng, P["qf"] * 1e-3, 0.35, 0.3e-3, 5e-3),
        qt=_ln(rng, P["qt"] * 1e-3, 0.35, 0.3e-3, 8e-3),
        Jf=_ln(rng, P["Jf"], 0.35, 0.03, 1.2),
        Jt=_ln(rng, P["Jt"], 0.35, 0.03, 1.5),
    )
    solo.f_int = solo.f_ext * rng.uniform(0.5, 1.5)
    info = dict(tipo_solo=tipo, classe_solo=CLASSE_SOLO[tipo], qc_MPa=qc / 1e6, Rf_pct=Rf * 100,
                fs_kPa=fs / 1e3, qb_MPa=solo.qb / 1e6, f_ext_kPa=solo.f_ext / 1e3,
                f_int_kPa=solo.f_int / 1e3, quake_atrito_mm=solo.qf * 1e3,
                quake_ponta_mm=solo.qt * 1e3, J_atrito_s_m=solo.Jf, J_ponta_s_m=solo.Jt)
    return solo, info


def sortear_equipamento(rng: np.random.Generator, sistema: str | None = None) -> tuple[Equipamento, dict]:
    sistema = sistema or SISTEMAS[int(rng.integers(3))]
    if sistema == "manual_corda":
        h, sh, eta = rng.uniform(0.70, 0.80), rng.uniform(0.02, 0.05), rng.uniform(0.62, 0.85)
        coxim = str(rng.choice(["madeira", "madeira_gasta"]))
        m_cab = rng.uniform(3.5, 4.5)
    elif sistema == "manual_gatilho":
        h, sh, eta = rng.uniform(0.74, 0.77), rng.uniform(0.005, 0.015), rng.uniform(0.75, 0.92)
        coxim = str(rng.choice(["madeira", "madeira_gasta"]))
        m_cab = rng.uniform(3.5, 4.5)
    else:
        h, sh, eta = rng.uniform(0.745, 0.755), rng.uniform(0.001, 0.004), rng.uniform(0.82, 0.97)
        coxim = str(rng.choice(["madeira", "aco"]))
        m_cab = rng.uniform(4.0, 10.0)
    if coxim == "madeira":
        k, e = rng.uniform(1.0e8, 3.0e8), rng.uniform(0.55, 0.75)
    elif coxim == "madeira_gasta":
        k, e = rng.uniform(3.0e8, 8.0e8), rng.uniform(0.40, 0.60)
    else:
        k, e = rng.uniform(1.5e9, 4.0e9), rng.uniform(0.80, 0.90)
    mart = Martelo(sistema=sistema, h=float(h), eta_queda=float(eta), k_coxim=float(k), e_coxim=float(e),
                   m_cabeca=float(m_cab), coxim=coxim)
    info = dict(sistema=sistema, h_media_m=h, sigma_h_m=sh, eta_queda=eta, coxim=coxim,
                k_coxim_MN_m=k / 1e6, e_coxim=e, m_cabeca_kg=m_cab)
    return Equipamento(mart, float(sh)), info


def sortear_hastes(rng: np.random.Generator, prof: float | None = None, faixa_ell=(1.5, 41.0),
                   estado: str | None = None) -> tuple[Hastes, dict]:
    sobra = rng.uniform(0.5, 2.0)
    if prof is None:
        ell = rng.uniform(*faixa_ell)
        prof = max(ell - sobra, 0.5)
    ell = prof + sobra
    estado = estado or str(rng.choice(list(ESTADO_LUVAS)))
    pf, pd = ESTADO_LUVAS[estado]
    luvas = montar_luvas(ell, "apertada", rng)
    for i, lv in enumerate(luvas):
        x = rng.uniform()
        est = "frouxa" if x < pf else ("desgastada" if x < pf + pd else "apertada")
        luvas[i] = luva_padrao(lv.z, est, rng)
    h = Hastes(ell=float(ell), prof=float(prof), luvas=luvas, massa_m=float(rng.uniform(3.1, 3.4)))
    info = dict(ell_m=ell, prof_m=prof, sobra_m=sobra, estado_luvas=estado, n_luvas=len(luvas),
                n_luvas_frouxas=sum(l.estado == "frouxa" for l in luvas),
                n_luvas_desgastadas=sum(l.estado == "desgastada" for l in luvas),
                folga_media_mm=float(np.mean([l.folga for l in luvas]) * 1e3) if luvas else 0.0,
                alfa_hastes=float(rng.uniform(0.5, 5.0)))
    return h, info
