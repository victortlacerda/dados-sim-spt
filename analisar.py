"""
Análises do banco para o artigo.

    python analisar.py            (lê saida/spt.csv, grava saida/figuras/F*.png e saida/resumo.md)

  F1  η3 simulado × ℓ, por estado das luvas, contra Odebrecht et al. (2005): 1 − 0,0042ℓ
  F2  energia que chega ao solo: verdadeira × Odebrecht (η1 = 0,761 e η1 = ER medido)
  F3  força dinâmica Fd = E/Δρ × resistência estática Ru (por tipo de solo)
  F4  (qc/pa)/N60 por tipo de solo × faixas de Robertson, Campanella & Wightman (1983)
  F5  ER por sistema e coxim; N × N60 contra qc (a normalização reduz a dispersão?)
  F6  machine learning: prever a energia no amostrador a partir do que se mede no topo
"""
import argparse
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from spt_sim.amostragem import NOMES_TIPOS
from spt_sim.odebrecht import eta3_odebrecht

AZUL = (21 / 255, 102 / 255, 209 / 255)
LARANJA, CINZA = (0.85, 0.45, 0.10), "0.35"
CORES_TIPO = dict(zip(NOMES_TIPOS, [CINZA, (0.55, 0.35, 0.20), LARANJA, (0.45, 0.65, 0.95), AZUL]))
ROBERTSON = {"argila": (1, 2), "silte_argiloso": (2, 3), "silte_arenoso": (3, 4),
             "areia_siltosa": (4, 5), "areia": (5, 6)}   # (qc/pa)/N60

ap = argparse.ArgumentParser()
ap.add_argument("--pasta", default="saida")
a = ap.parse_args()
P = a.pasta
FIG = f"{P}/figuras"
os.makedirs(FIG, exist_ok=True)
df = pd.read_csv(f"{P}/spt.csv", sep=";", decimal=",", encoding="utf-8-sig")
md = ["# Resumo das análises — banco sintético SPT\n"]
md.append(f"- Casos: **{len(df)}** | estratos: {df['estrato'].nunique()} | "
          f"divisão: {df['divisao'].value_counts().to_dict()}\n")
md.append(f"- Penetração > 45 cm sob o peso (P/45): {(df.p0_cm >= 45).sum()} | "
          f"paralisação (> 50 golpes em 15 cm): {df.recusa.sum()}\n")
ok = (df.p0_cm < 45) & (df.recusa == 0) & np.isfinite(df.N60) & (df.s_ref_mm > 0)
d = df[ok].copy()


def md_tab(t: pd.DataFrame, nd=3) -> str:
    t = t.copy()
    cols = [str(t.index.name or "")] + [str(c) for c in t.columns]
    lin = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for i, row in t.iterrows():
        lin.append("| " + " | ".join([str(i)] + [f"{v:.{nd}f}" if isinstance(v, (float, np.floating)) else str(v)
                                                 for v in row.values]) + " |")
    return "\n".join(lin) + "\n"


# ------------------------------------------------------------------ F1 η3 × ℓ
fig, ax = plt.subplots(figsize=(7.5, 5))
for est, cor in (("boas", AZUL), ("mistas", LARANJA), ("ruins", CINZA)):
    g = d[d.estado_luvas == est]
    ax.plot(g.ell_m, g.eta3_sim, ".", ms=3, alpha=0.35, color=cor, label=f"luvas {est}")
    b = pd.cut(g.ell_m, np.arange(0, 44, 4))
    m = g.groupby(b, observed=True).eta3_sim.median()
    ax.plot([i.mid for i in m.index], m.values, "-o", color=cor, lw=2, ms=4)
xs = np.linspace(0, 41, 50)
ax.plot(xs, eta3_odebrecht(xs), "k--", lw=2, label="1 − 0,0042ℓ (Odebrecht et al. 2005)")
ax.set_xlabel("comprimento das hastes ℓ (m)"); ax.set_ylabel("η3 simulado = E no solo / [η1(H+Δρ)Mm g + Δρ Mh g]")
ax.set_ylim(0.5, 1.15); ax.grid(alpha=0.3); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{FIG}/F1_eta3_comprimento.png", dpi=150); plt.close(fig)
reg = {}
for est, g in d.groupby("estado_luvas"):
    A = np.vstack([np.ones(len(g)), g.ell_m]).T
    c = np.linalg.lstsq(A, g.eta3_sim, rcond=None)[0]
    reg[est] = c
md.append("\n## F1 — η3 × comprimento das hastes (ajuste linear η3 = a + b·ℓ)\n")
md.append(md_tab(pd.DataFrame({e: dict(a=c[0], b_por_m=c[1]) for e, c in reg.items()}).T, 4))
md.append("Odebrecht et al. (2005): a = 1, b = −0,0042/m.\n")

# ------------------------------------------------------------------ F2 energia no solo × Odebrecht
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
lim = [0, max(d.E_solo_J.max(), d.E_odebrecht_ER_J.max()) * 1.05]
for x, col, tit in ((ax[0], "E_odebrecht_nominal_J", "η1 = 0,761 (manual brasileiro)"),
                    (ax[1], "E_odebrecht_ER_J", "η1 = ER medido no topo")):
    for t, g in d.groupby("tipo_solo"):
        x.plot(g.E_solo_J, g[col], ".", ms=3, alpha=0.5, color=CORES_TIPO[t], label=t)
    x.plot(lim, lim, "k-", lw=1); x.set_xlim(lim); x.set_ylim(lim)
    x.set_xlabel("energia entregue ao solo — verdadeira (J)"); x.set_ylabel("Odebrecht et al. (J)")
    x.set_title(tit, fontsize=10); x.grid(alpha=0.3)
ax[0].legend(fontsize=7, markerscale=3)
fig.tight_layout(); fig.savefig(f"{FIG}/F2_energia_odebrecht.png", dpi=150); plt.close(fig)
er = pd.DataFrame({
    "η1 = 0,761": (d.E_odebrecht_nominal_J / d.E_solo_J - 1).describe(percentiles=[.05, .5, .95]),
    "η1 = ER": (d.E_odebrecht_ER_J / d.E_solo_J - 1).describe(percentiles=[.05, .5, .95])}).T
md.append("\n## F2 — erro relativo da energia de Odebrecht et al. contra a verdadeira\n")
md.append(md_tab(er[["mean", "std", "5%", "50%", "95%"]]))
md.append("\nPor sistema (η1 = 0,761):\n")
md.append(md_tab(d.assign(e=d.E_odebrecht_nominal_J / d.E_solo_J - 1).groupby("sistema").e
                 .describe(percentiles=[.05, .5, .95])[["mean", "5%", "50%", "95%"]]))

# ------------------------------------------------------------------ F3 Fd × Ru
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
for t, g in d.groupby("tipo_solo"):
    ax[0].loglog(g.Ru_ref_kN, g.Fd_sim_kN, ".", ms=3, alpha=0.5, color=CORES_TIPO[t], label=t)
lo, hi = d.Ru_ref_kN.min() * 0.8, d.Fd_sim_kN.max() * 1.2
ax[0].plot([lo, hi], [lo, hi], "k-", lw=1, label="Fd = Ru")
ax[0].set_xlabel("resistência estática Ru (kN), p = 30 cm"); ax[0].set_ylabel("Fd = E no solo / Δρ (kN)")
ax[0].grid(alpha=0.3, which="both"); ax[0].legend(fontsize=7, markerscale=3)
ax[1].boxplot([d[d.tipo_solo == t].Fd_sobre_Ru for t in NOMES_TIPOS], tick_labels=NOMES_TIPOS)
ax[1].set_ylabel("Fd / Ru"); ax[1].tick_params(axis="x", rotation=25); ax[1].grid(alpha=0.3)
fig.tight_layout(); fig.savefig(f"{FIG}/F3_Fd_Ru.png", dpi=150); plt.close(fig)
md.append("\n## F3 — Fd / Ru por tipo de solo (parcela viscosa de Smith)\n")
md.append(md_tab(d.groupby("tipo_solo").Fd_sobre_Ru.describe(percentiles=[.05, .5, .95])[["count", "5%", "50%", "95%"]]))

# ------------------------------------------------------------------ F4 qc/N60 × Robertson
d["qcpa_N60"] = d.qc_MPa * 1e6 / 101.3e3 / d.N60
fig, ax = plt.subplots(figsize=(8, 4.6))
ax.boxplot([d[d.tipo_solo == t].qcpa_N60 for t in NOMES_TIPOS], tick_labels=NOMES_TIPOS, showfliers=False)
for i, t in enumerate(NOMES_TIPOS):
    lo, hi = ROBERTSON[t]
    ax.add_patch(plt.Rectangle((i + 0.6, lo), 0.8, hi - lo, color=AZUL, alpha=0.2))
ax.set_ylabel("(qc/pa) / N60"); ax.set_title("caixas azuis: faixas de Robertson et al. (1983)", fontsize=10)
ax.tick_params(axis="x", rotation=20); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(f"{FIG}/F4_qc_N60_robertson.png", dpi=150); plt.close(fig)
md.append("\n## F4 — (qc/pa)/N60 simulado × Robertson et al. (1983)\n")
t4 = d.groupby("tipo_solo").qcpa_N60.median().to_frame("mediana_sim")
t4["Robertson"] = [f"{ROBERTSON[t][0]}–{ROBERTSON[t][1]}" for t in t4.index]
md.append(md_tab(t4, 2))

# ------------------------------------------------------------------ F5 ER por sistema; N × N60
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
grupos = [(s, c) for s in ("manual_corda", "manual_gatilho", "automatico") for c in sorted(d.coxim.unique())
          if ((d.sistema == s) & (d.coxim == c)).sum() > 5]
ax[0].boxplot([d[(d.sistema == s) & (d.coxim == c)].ER for s, c in grupos],
              tick_labels=[f"{s}\n{c}" for s, c in grupos], showfliers=False)
ax[0].set_ylabel("ER (EFV no topo / 478 J)"); ax[0].tick_params(axis="x", rotation=35, labelsize=7); ax[0].grid(alpha=0.3)
g = d[d.tipo_solo == "areia"]
ax[1].loglog(g.qc_MPa, g.N, ".", ms=4, color=CINZA, alpha=0.6, label="N")
ax[1].loglog(g.qc_MPa, g.N60, ".", ms=4, color=AZUL, alpha=0.6, label="N60")
ax[1].set_xlabel("qc (MPa) — areias"); ax[1].set_ylabel("golpes"); ax[1].legend(); ax[1].grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(f"{FIG}/F5_ER_normalizacao.png", dpi=150); plt.close(fig)
md.append("\n## F5 — ER por sistema e coxim\n")
md.append(md_tab(d.groupby(["sistema", "coxim"]).ER.describe(percentiles=[.5])[["count", "mean", "std", "50%"]]))
res = {}
for t, g in d.groupby("tipo_solo"):
    x = np.log(g.qc_MPa)
    r = {}
    for col in ("N", "N60"):
        y = np.log(g[col].clip(lower=0.3))
        c = np.polyfit(x, y, 1)
        r[f"desvio_log_{col}"] = float(np.std(y - np.polyval(c, x)))
    res[t] = r
md.append("\nDispersão (desvio-padrão do resíduo de log N contra log qc) — menor = normalização funciona:\n")
md.append(md_tab(pd.DataFrame(res).T))

# ------------------------------------------------------------------ F6 ML: energia no amostrador
try:
    from sklearn.ensemble import HistGradientBoostingRegressor
    feats = ["ER", "ell_m", "N", "massa_hastes_kg", "F_topo_max_kN", "n_impactos"]
    tr, te = d[d.divisao == "treino"], d[d.divisao == "teste"]
    m = HistGradientBoostingRegressor(max_iter=400, learning_rate=0.05, random_state=0)
    m.fit(tr[feats], np.log(tr.E_solo_J))
    pred = np.exp(m.predict(te[feats]))
    e_ml = pred / te.E_solo_J - 1
    e_od = te.E_odebrecht_ER_J / te.E_solo_J - 1
    fig, ax = plt.subplots(figsize=(7, 4.4))
    bins = np.linspace(-0.4, 0.4, 61)
    ax.hist(e_od.clip(-0.4, 0.4), bins, color=CINZA, alpha=0.6, label=f"Odebrecht (η1 = ER): σ = {e_od.std():.3f}")
    ax.hist(e_ml.clip(-0.4, 0.4), bins, color=AZUL, alpha=0.6, label=f"ML (dados do topo): σ = {e_ml.std():.3f}")
    ax.set_xlabel("erro relativo da energia entregue ao solo"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(f"{FIG}/F6_ml_energia.png", dpi=150); plt.close(fig)
    md.append("\n## F6 — prever a energia no solo com o que se mede no topo (conjunto de teste)\n")
    md.append(f"- atributos: {', '.join(feats)}\n- n treino = {len(tr)}, n teste = {len(te)}\n")
    md.append(md_tab(pd.DataFrame({"Odebrecht η1 = ER": e_od.describe(percentiles=[.05, .5, .95]),
                                   "ML": e_ml.describe(percentiles=[.05, .5, .95])}).T[["mean", "std", "5%", "50%", "95%"]]))
except Exception as ex:   # banco pequeno demais etc.
    md.append(f"\n(F6 não rodou: {ex})\n")

open(f"{P}/resumo.md", "w", encoding="utf-8").write("\n".join(md))
print("\n".join(md))
print(f"\nFiguras em {FIG}")
