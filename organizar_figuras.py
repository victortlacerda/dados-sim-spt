"""Copia as figuras geradas pelos scripts para figuras/ com a numeração do artigo."""
import os, shutil

AQUI = os.path.dirname(os.path.abspath(__file__))
MAPA = [
    ('saida/exemplo_ensaio.png', 'Fig01_exemplo_ensaio.png'),
    ('saida/figuras/F1_eta3_comprimento.png', 'Fig02_eta3_comprimento.png'),
    ('saida/figuras/F2_energia_odebrecht.png', 'Fig03_energia_odebrecht.png'),
    ('saida/figuras/F3_Fd_Ru.png', 'Fig04_Fd_Ru.png'),
    ('saida/figuras/F5_ER_normalizacao.png', 'Fig05_ER_normalizacao.png'),
    ('saida/figuras/F4_qc_N60_robertson.png', 'Fig06_qc_N60_robertson.png'),
    ('saida/figuras/E0_sinais_referencia.png', 'Fig07_sinais_referencia.png'),
    ('saida/figuras/E1_comprimento_hastes.png', 'Fig08_E1_comprimento_hastes.png'),
    ('saida/figuras/E2_sistema_coxim.png', 'Fig09_E2_sistema_coxim.png'),
    ('saida/figuras/F6_ml_energia.png', 'Fig10_ml_energia.png'),
]

for src, nome in MAPA:
    s = os.path.join(AQUI, *src.split('/'))
    if os.path.exists(s):
        shutil.copy2(s, os.path.join(AQUI, 'figuras', nome))
        print('ok ', nome)
    else:
        print('falta', src)
