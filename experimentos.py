"""
Experimentos controlados para o artigo (sem sorteio: só a variável estudada muda).

    python experimentos.py            -> saida/experimentos/*.csv e saida/figuras/E*.png

  E1  comprimento das hastes ℓ (2 a 40 m) × 3 solos × luvas boas/ruins
      -> ER no topo, energia no amostrador, η3 simulado × η3 = 1 − 0,0042ℓ, N, Fd/Ru
  E2  sistema do martelo e coxim (ℓ = 15 m) × 3 solos
      -> N cai quando a energia sobe; N60 (= N·ER/0,6) "colapsa" para o mesmo solo?
  E3  modo golpe a golpe × modo curva (validação da integração s(p))
"""
import argparse
import os
import time
from dataclasses import replace

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from spt_sim.modelo import Martelo, Hastes, SoloAmostrador, montar_luvas
from spt_sim.ensaio import Equipamento, ensaio_spt
from spt_sim.odebrecht import eta3_odebrecht

AZUL = (21 / 255, 102 / 255, 209 / 255)
CORES = [AZUL, (0.85, 0.45, 0.10), (0.30, 0.30, 0.30)]

ap = argparse.ArgumentParser()
ap.add_argument("--pasta", default="saida")
ap.add_argument("--rapido", action="store_true", help="menos pontos (para testar)")
a = ap.parse_args()
OUT = f"{a.pasta}/experimentos"
FIG = f"{a.pasta}/figuras"
os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
salvar = lambda d, f: d.to_csv(f"{OUT}/{f}", sep=";", decimal=",", index=False, encoding="utf-8-sig")

SOLOS = {
    "argila siltosa mole":  SoloAmostrador("argila", qb=0.45e6, f_ext=18e3, f_int=15e3, qf=1.5e-3, qt=2.5e-3, Jf=0.35, Jt=0.50),
    "areia média":          SoloAmostrador("areia_siltosa", qb=3.5e6, f_ext=45e3, f_int=40e3, qf=0.8e-3, qt=1.2e-3, Jf=0.15, Jt=0.20),
    "areia compacta":       SoloAmostrador("areia", qb=9.0e6, f_ext=75e3, f_int=70e3, qf=0.8e-3, qt=1.0e-3, Jf=0.10, Jt=0.15),
}
MART_REF = Martelo(sistema="manual_gatilho", h=0.75, eta_queda=0.85, k_coxim=2e8, e_coxim=0.65, m_cabeca=4.0)
t0 = time.time()

# ------------------------------------------------------------------ E1: comprimento das hastes
ells = [2, 4, 8, 13, 20, 30, 40] if a.rapido else [2, 3, 4, 6, 8, 10, 13, 16, 20, 25, 30, 35, 40]
lin = []
for nome, solo in SOLOS.items():
    for luvas in ["apertada", "frouxa"]:
        for ell in ells:
            h = Hastes(ell=float(ell), prof=max(ell - 1.0, 0.5), luvas=montar_luvas(float(ell), luvas))
            r = ensaio_spt(Equipamento(MART_REF), h, solo, modo="curva")
            d = dict(solo=nome, luvas=luvas); d.update(r.rotulos); lin.append(d)
    print(f"E1 {nome}: ok ({time.time() - t0:.0f} s)", flush=True)
E1 = pd.DataFrame(lin); salvar(E1, "E1_comprimento_hastes.csv")

fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
xs = np.linspace(0, 41, 50)
for i, (nome, g0) in enumerate(E1.groupby("solo", sort=False)):
    for luvas, ls in (("apertada", "-"), ("frouxa", "--")):
        g = g0[g0.luvas == luvas]
        lab = f"{nome} ({'luvas boas' if luvas == 'apertada' else 'luvas frouxas'})"
        ax[0, 0].plot(g.ell_m, g.ER, ls, color=CORES[i], marker="o", ms=3, label=lab)
        ax[0, 1].plot(g.ell_m, g.eta3_sim, ls, color=CORES[i], marker="o", ms=3)
        ax[1, 0].plot(g.ell_m, g.N, ls, color=CORES[i], marker="o", ms=3)
        ax[1, 1].plot(g.ell_m, g.E_solo_J / g.EFV_topo_J, ls, color=CORES[i], marker="o", ms=3)
ax[0, 1].plot(xs, [eta3_odebrecht(x) for x in xs], color="k", lw=2, label="Odebrecht et al. (2005): 1 − 0,0042ℓ")
ax[0, 0].set_ylabel("ER = EFV no topo / 478 J"); ax[0, 1].set_ylabel("η3 simulado")
ax[1, 0].set_ylabel("N (golpes nos últimos 30 cm)"); ax[1, 1].set_ylabel("energia no solo / EFV no topo")
for x in ax.flat:
    x.set_xlabel("comprimento das hastes ℓ (m)"); x.grid(alpha=0.3)
ax[0, 0].legend(fontsize=7); ax[0, 1].legend(fontsize=8)
fig.suptitle("E1 — efeito do comprimento das hastes (mesmo martelo, mesmo solo)")
fig.tight_layout(); fig.savefig(f"{FIG}/E1_comprimento_hastes.png", dpi=150); plt.close(fig)

# ------------------------------------------------------------------ E2: sistema e coxim
var = {
    "corda, η=0,70, madeira": replace(MART_REF, sistema="manual_corda", eta_queda=0.70),
    "corda, η=0,78, madeira gasta": replace(MART_REF, sistema="manual_corda", eta_queda=0.78, k_coxim=6e8, e_coxim=0.5),
    "gatilho, η=0,85, madeira": MART_REF,
    "automático, η=0,93, madeira": replace(MART_REF, sistema="automatico", eta_queda=0.93),
    "automático, η=0,93, aço": replace(MART_REF, sistema="automatico", eta_queda=0.93, k_coxim=3e9, e_coxim=0.85, m_cabeca=8.0),
}
lin = []
for nome, solo in SOLOS.items():
    for vn, m in var.items():
        h = Hastes(ell=15.0, prof=14.0, luvas=montar_luvas(15.0, "apertada"))
        r = ensaio_spt(Equipamento(m), h, solo, modo="curva")
        d = dict(solo=nome, equipamento=vn); d.update(r.rotulos); lin.append(d)
E2 = pd.DataFrame(lin); salvar(E2, "E2_sistema_coxim.csv")
cv = E2.groupby("solo", sort=False).agg(CV_N=("N", lambda x: x.std() / x.mean()),
                                        CV_N60=("N60", lambda x: x.std() / x.mean()),
                                        CV_N_Esolo=("N", lambda x: np.nan))
for s in cv.index:
    g = E2[E2.solo == s]
    v = g.N * g.E_solo_J
    cv.loc[s, "CV_N_Esolo"] = v.std() / v.mean()
salvar(cv.reset_index(), "E2_coeficientes_variacao.csv")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for i, (nome, g) in enumerate(E2.groupby("solo", sort=False)):
    ax[0].plot(g.ER, g.N, "o", color=CORES[i], label=nome)
    ax[1].plot(g.ER, g.N60, "o", color=CORES[i], label=nome)
ax[0].set_ylabel("N"); ax[1].set_ylabel("N60 = N·ER/0,60")
for x in ax:
    x.set_xlabel("ER"); x.grid(alpha=0.3); x.legend(fontsize=8)
fig.suptitle("E2 — 5 equipamentos, ℓ = 15 m: a normalização pela energia")
fig.tight_layout(); fig.savefig(f"{FIG}/E2_sistema_coxim.png", dpi=150); plt.close(fig)
print(f"E2 ok ({time.time() - t0:.0f} s)", flush=True)

# ------------------------------------------------------------------ E3: golpe a golpe × curva
lin = []
rng0 = 11
for nome, solo in SOLOS.items():
    for ell in ([5, 25] if a.rapido else [3, 10, 25]):
        h = Hastes(ell=float(ell), prof=ell - 1.0, luvas=montar_luvas(float(ell), "apertada"))
        for modo in ("golpe", "curva"):
            r = ensaio_spt(Equipamento(MART_REF, 0.02), h, solo, modo=modo, rng=np.random.default_rng(rng0))
            lin.append(dict(solo=nome, ell_m=ell, modo=modo, N15_1=r.N15[0], N15_2=r.N15[1],
                            N15_3=r.N15[2], N=r.N))
E3 = pd.DataFrame(lin); salvar(E3, "E3_golpe_x_curva.csv")
print(f"E3 ok ({time.time() - t0:.0f} s)")

# ------------------------------------------------------------------ golpe de referência: sinais
nome, solo = "areia média", SOLOS["areia média"]
fig, ax = plt.subplots(2, 2, figsize=(11, 6.5))
for j, ell in enumerate([5.0, 30.0]):
    h = Hastes(ell=ell, prof=ell - 1, luvas=montar_luvas(ell, "apertada"))
    r = ensaio_spt(Equipamento(MART_REF), h, solo, modo="curva", n_curva=3)
    s = r.sinais
    t = s["t"] * 1e3
    Z = 205e9 * (3.23 / 7850) / 5110
    ax[0, j].plot(t, s["F_topo"] / 1e3, color=AZUL, label="F topo")
    ax[0, j].plot(t, Z * s["v_topo"] / 1e3, color=CORES[1], lw=1, label="Z·v topo")
    ax[1, j].plot(t, s["F_base"] / 1e3, color=AZUL, label="F base (acima do amostrador)")
    ax[1, j].plot(t, Z * s["v_base"] / 1e3, color=CORES[1], lw=1, label="Z·v base")
    ax[0, j].set_title(f"ℓ = {ell:g} m — {nome}")
    for x in ax[:, j]:
        x.set_xlabel("t (ms)"); x.set_ylabel("kN"); x.grid(alpha=0.3); x.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{FIG}/E0_sinais_referencia.png", dpi=150); plt.close(fig)

with open(f"{a.pasta}/log_execucao.txt", "a", encoding="utf-8") as f:
    f.write(f"{time.strftime('%Y-%m-%d %H:%M')} | experimentos | {time.time() - t0:.0f} s\n")
print("Pronto: saida/experimentos e saida/figuras/E*.png")
