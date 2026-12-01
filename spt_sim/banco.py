"""
Geração do banco sintético de ensaios SPT (estatística e machine learning).

Um CASO = solo no amostrador + equipamento + composição de hastes (com luvas) -> ensaio completo.

Amostragem estratificada com COTAS iguais (o modelo de ML não aprende só o caso mais comum):
    estrato = sistema (3) × faixa de comprimento de hastes ℓ (4) × classe do solo (3) = 36 estratos
        sistema: manual_corda | manual_gatilho | automatico
        ℓ:       1,5–6 | 6–12 | 12–24 | 24–41 m
        solo:    fino (argila, silte argiloso) | intermediario (silte arenoso) | granular (areias)
    O resto (luvas, coxim, qc, quakes, dampings...) é sorteado livremente.

Cada caso k tem semente própria SeedSequence([semente, k]): o banco é reprodutível e pode ser
gerado em paralelo sem mudar o resultado.

Saídas (pasta saida/):
  spt.csv          1 linha por caso: entradas (verdade), N por trecho, energias, η, Fd, divisão treino/val/teste
  sinais_spt.npz   F e v no topo e na base do golpe de referência (n_casos × 1024, 20 kHz), id
  log_execucao.txt tempos
"""
from __future__ import annotations

import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from .amostragem import (sortear_solo, sortear_equipamento, sortear_hastes, SISTEMAS,
                         TIPOS_DA_CLASSE)
from .ensaio import ensaio_spt

FAIXAS_ELL = [(1.5, 6.0), (6.0, 12.0), (12.0, 24.0), (24.0, 41.0)]
CLASSES = ["fino", "intermediario", "granular"]
ESTRATOS = [(s, i, c) for s in SISTEMAS for i in range(len(FAIXAS_ELL)) for c in CLASSES]
SINAIS = ("F_topo", "v_topo", "F_base", "v_base")


def simular_caso(args):
    semente, k, modo = args
    sis, i_ell, classe = ESTRATOS[k % len(ESTRATOS)]
    rng = np.random.default_rng(np.random.SeedSequence([semente, k]))
    tipos = TIPOS_DA_CLASSE[classe]
    solo, info_s = sortear_solo(rng, tipos[int(rng.integers(len(tipos)))])
    eq, info_e = sortear_equipamento(rng, sis)
    hastes, info_h = sortear_hastes(rng, faixa_ell=FAIXAS_ELL[i_ell])
    r = ensaio_spt(eq, hastes, solo, modo=modo, rng=rng, alfa_hastes=info_h["alfa_hastes"])
    lin = dict(id=k, estrato=f"{sis}|{FAIXAS_ELL[i_ell][0]:g}-{FAIXAS_ELL[i_ell][1]:g}m|{classe}")
    lin.update(info_s); lin.update(info_e); lin.update(info_h)
    lin.update(r.rotulos)
    lin["notacao_boletim"] = r.notacao
    sinais = np.stack([r.sinais[s] for s in SINAIS])
    return lin, sinais


def gerar(n_por_estrato: int = 100, semente: int = 2026, pasta: str = "saida", modo: str = "curva",
          nucleos: int | None = None, inicio: int = 0) -> pd.DataFrame:
    os.makedirs(pasta, exist_ok=True)
    n = n_por_estrato * len(ESTRATOS)
    nucleos = nucleos or os.cpu_count() or 1
    ks = list(range(inicio, inicio + n))
    t0 = time.time()
    linhas, sinais = [], []
    if nucleos > 1:
        with ProcessPoolExecutor(nucleos) as ex:
            for i, (lin, s) in enumerate(ex.map(simular_caso, [(semente, k, modo) for k in ks], chunksize=4)):
                linhas.append(lin); sinais.append(s)
                if (i + 1) % max(1, n // 20) == 0:
                    print(f"  {i + 1}/{n} casos  ({time.time() - t0:.0f} s)", flush=True)
    else:
        for i, k in enumerate(ks):
            lin, s = simular_caso((semente, k, modo))
            linhas.append(lin); sinais.append(s)
            if (i + 1) % max(1, n // 20) == 0:
                print(f"  {i + 1}/{n} casos  ({time.time() - t0:.0f} s)", flush=True)
    df = pd.DataFrame(linhas)
    rng = np.random.default_rng(semente)
    df["divisao"] = "treino"
    for _, g in df.groupby("estrato"):
        idx = rng.permutation(g.index.values)
        n_v = int(round(0.15 * len(idx)))
        df.loc[idx[:n_v], "divisao"] = "validacao"
        df.loc[idx[n_v:2 * n_v], "divisao"] = "teste"
    df.to_csv(f"{pasta}/spt.csv", sep=";", decimal=",", index=False, encoding="utf-8-sig")
    S = np.stack(sinais)
    np.savez_compressed(f"{pasta}/sinais_spt.npz", id=df["id"].values, fs_Hz=20_000.0,
                        canais=np.array(SINAIS), sinais=S.astype(np.float32))
    dt = time.time() - t0
    with open(f"{pasta}/log_execucao.txt", "a", encoding="utf-8") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M')} | banco SPT | modo {modo} | {n} casos | "
                f"{dt:.0f} s | {n / dt:.2f} casos/s | {nucleos} núcleos | semente {semente}\n")
    return df


def ler(pasta: str = "saida") -> pd.DataFrame:
    return pd.read_csv(f"{pasta}/spt.csv", sep=";", decimal=",", encoding="utf-8-sig")
