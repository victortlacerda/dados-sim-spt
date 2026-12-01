"""
Um ensaio SPT simulado, explicado passo a passo.

    python exemplo.py                       (areia média, ℓ = 15 m, martelo manual com gatilho)
    python exemplo.py --ell 30 --luvas frouxa --solo argila
    python exemplo.py --modo golpe          (golpe a golpe, como no campo)

Grava saida/exemplo_ensaio.png: sinais F e Z·v no topo e na base, energia acumulada,
penetração do amostrador no golpe e a curva penetração por golpe × enterramento.
"""
import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from spt_sim.modelo import Martelo, Hastes, SoloAmostrador, montar_luvas, E_NOMINAL
from spt_sim.ensaio import Equipamento, ensaio_spt

AZUL = (21 / 255, 102 / 255, 209 / 255)
LARANJA = (0.85, 0.45, 0.10)
SOLOS = {
    "argila": SoloAmostrador("argila", qb=0.45e6, f_ext=18e3, f_int=15e3, qf=1.5e-3, qt=2.5e-3, Jf=0.35, Jt=0.50),
    "areia":  SoloAmostrador("areia_siltosa", qb=3.5e6, f_ext=45e3, f_int=40e3, qf=0.8e-3, qt=1.2e-3, Jf=0.15, Jt=0.20),
    "densa":  SoloAmostrador("areia", qb=9.0e6, f_ext=75e3, f_int=70e3, qf=0.8e-3, qt=1.0e-3, Jf=0.10, Jt=0.15),
}

ap = argparse.ArgumentParser()
ap.add_argument("--ell", type=float, default=15.0, help="comprimento das hastes (m)")
ap.add_argument("--solo", default="areia", choices=list(SOLOS))
ap.add_argument("--luvas", default="apertada", choices=["apertada", "frouxa", "desgastada"])
ap.add_argument("--eta", type=float, default=0.85, help="eficiência da queda (corda/guia)")
ap.add_argument("--modo", default="curva", choices=["curva", "golpe"])
a = ap.parse_args()
os.makedirs("saida", exist_ok=True)

mart = Martelo(sistema="manual_gatilho", eta_queda=a.eta)
h = Hastes(ell=a.ell, prof=a.ell - 1.0, luvas=montar_luvas(a.ell, a.luvas))
solo = SOLOS[a.solo]
r = ensaio_spt(Equipamento(mart, 0.01), h, solo, modo=a.modo, rng=np.random.default_rng(1))
R = r.rotulos

print(f"""
ENSAIO SPT SIMULADO
  hastes: ℓ = {a.ell:g} m ({len(h.luvas)} luvas {a.luvas}), massa abaixo do martelo = {R['massa_hastes_kg']:.1f} kg
  martelo: 65 kg, h = 0,75 m, η da queda = {a.eta:.2f}  ->  v0 = {mart.v0:.2f} m/s
  solo: {solo.tipo}  qb = {solo.qb/1e6:.2f} MPa, atrito ext./int. = {solo.f_ext/1e3:.0f}/{solo.f_int/1e3:.0f} kPa

RESULTADO (NBR 6484)
  penetração sob o peso de hastes + martelo: {r.p0*100:.1f} cm
  golpes por 15 cm: {' / '.join(f'{n:.1f}' for n in r.N15)}   ->   N = {r.N:.1f}   (boletim: {r.notacao})

GOLPE DE REFERÊNCIA (amostrador enterrado {R['p_ref_cm']:.0f} cm, Ru estática = {R['Ru_ref_kN']:.1f} kN)
  penetração permanente Δρ = {R['s_ref_mm']:.2f} mm,  impactos do martelo = {R['n_impactos']:.0f}
  EFV no topo = {R['EFV_topo_J']:.0f} J   ->  ER = {R['ER']:.2f}   (só a 1ª onda: {R['ER_1a_onda']:.2f})
  energia acima do amostrador = {R['E_base_J']:.0f} J,  energia no solo = {R['E_solo_J']:.0f} J
     (estática {R['E_solo_estatica_J']:.0f} J + viscosa {R['E_solo_viscosa_J']:.0f} J)
  perdas: luvas {R['E_perda_luvas_J']:.1f} J, hastes {R['E_perda_hastes_J']:.1f} J;  trabalho da gravidade {R['E_gravidade_J']:.0f} J
  η3 simulado = {R['eta3_sim']:.3f}    ×    Odebrecht 1 − 0,0042ℓ = {R['eta3_odebrecht']:.3f}
  energia de Odebrecht (η1 = ER) = {R['E_odebrecht_ER_J']:.0f} J  (erro {R['E_odebrecht_ER_J']/R['E_solo_J']-1:+.1%})
  Fd = E/Δρ = {R['Fd_sim_kN']:.1f} kN   (Fd/Ru = {R['Fd_sobre_Ru']:.2f})
  N60 = N·ER/0,60 = {R['N60']:.1f}
""")

s = r.sinais
t = s["t"] * 1e3
Z = 205e9 * h.A / 5110
dtt = s["t"][1] - s["t"][0]
fig, ax = plt.subplots(2, 2, figsize=(12, 7.5))
ax[0, 0].plot(t, s["F_topo"] / 1e3, color=AZUL, label="F topo")
ax[0, 0].plot(t, Z * s["v_topo"] / 1e3, color=LARANJA, lw=1, label="Z·v topo")
ax[0, 0].plot(t, s["F_base"] / 1e3, color=AZUL, ls=":", label="F base")
ax[0, 0].set_ylabel("kN"); ax[0, 0].legend(fontsize=8)
ax[0, 1].plot(t, np.cumsum(s["F_topo"] * s["v_topo"]) * dtt, color=AZUL, label="energia no topo")
ax[0, 1].plot(t, np.cumsum(s["F_base"] * s["v_base"]) * dtt, color=LARANJA, label="energia acima do amostrador")
ax[0, 1].axhline(E_NOMINAL, color="k", ls="--", lw=1, label="478 J (nominal)")
ax[0, 1].set_ylabel("J"); ax[0, 1].legend(fontsize=8)
ax[1, 0].plot(t, s["u_amostrador"] * 1e3, color=AZUL)
ax[1, 0].set_ylabel("deslocamento do amostrador (mm)")
for x in (ax[0, 0], ax[0, 1], ax[1, 0]):
    x.set_xlabel("t (ms)"); x.grid(alpha=0.3)
if r.golpes:
    p, ss = np.array(r.golpes).T
    ax[1, 1].plot(p * 100, ss * 1e3, "o-", color=AZUL)
    ax[1, 1].set_xlabel("enterramento do amostrador antes do golpe (cm)")
    ax[1, 1].set_ylabel("penetração por golpe (mm)"); ax[1, 1].grid(alpha=0.3)
    for z in (15, 30):
        ax[1, 1].axvline(z, color="0.6", lw=0.8)
fig.suptitle(f"SPT simulado — ℓ = {a.ell:g} m, {solo.tipo}, luvas {a.luvas}: N = {r.N:.1f}, ER = {R['ER']:.2f}")
fig.tight_layout(); fig.savefig("saida/exemplo_ensaio.png", dpi=150)
print("Figura: saida/exemplo_ensaio.png")
