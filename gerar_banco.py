"""
Gera o banco sintético de ensaios SPT.

    python gerar_banco.py                        (100 casos por estrato × 36 estratos = 3 600 ensaios)
    python gerar_banco.py --n 20 --nucleos 4     (teste rápido)
    python gerar_banco.py --modo golpe           (golpe a golpe: mais lento, mesmo resultado médio)
"""
import argparse
import time

from spt_sim.banco import gerar, ESTRATOS

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=100, help="casos por estrato (36 estratos)")
    ap.add_argument("--semente", type=int, default=2026)
    ap.add_argument("--pasta", default="saida")
    ap.add_argument("--modo", default="curva", choices=["curva", "golpe"])
    ap.add_argument("--nucleos", type=int, default=None, help="padrão: todos")
    a = ap.parse_args()
    print(f"Gerando {a.n * len(ESTRATOS)} ensaios ({a.n} por estrato, modo {a.modo})...")
    t = time.time()
    df = gerar(a.n, a.semente, a.pasta, a.modo, a.nucleos)
    print(f"Pronto em {time.time() - t:.0f} s: {a.pasta}/spt.csv e {a.pasta}/sinais_spt.npz")
    print(df.groupby("tipo_solo")[["N", "N60", "ER", "eta3_sim"]].median().round(2))
