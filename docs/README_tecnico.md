> Manual técnico original do repositório (antes era o README da raiz). O README da raiz agora traz a introdução e o rascunho do artigo.

# dados-sim-spt — o golpe do SPT pela equação da onda

Simulador do ensaio SPT (NBR 6484:2020) como **equação da onda de Smith (1960) com gravidade**:
martelo, coxim, cabeça de bater, hastes com luvas e amostrador, com o solo agindo no amostrador
(atrito externo, atrito interno e ponta). Variando **comprimento das hastes, equipamento, luvas e solo**,
o simulador entrega o que no campo só se obtém com instrumentação: a **energia que chega ao amostrador**,
a penetração de cada golpe e o **N** resultante — com a "verdade" conhecida em cada caso.

A base teórica é a **abordagem energética de Odebrecht, Schnaid, Rocha & Bernardes (2005)**, e o
código de equação da onda vem do projeto irmão [dados-sim-capwap](https://github.com/victortlacerda/dados-sim-capwap)
(Smith 1960; Goble, Rausche & Likins).

Perguntas que o banco responde:

1. Quanto da energia do martelo chega ao amostrador, em função de ℓ, do equipamento e das luvas?
   O η3 = 1 − 0,0042ℓ de Odebrecht et al. aparece na simulação?
2. A energia de Odebrecht (com η1 nominal ou com o ER medido no topo) acerta a energia verdadeira no solo?
3. Qual a relação entre a força dinâmica Fd = E/Δρ e a resistência estática do solo?
4. A normalização N60 = N·ER/0,60 elimina o efeito do equipamento?
5. Dá para prever a energia no amostrador só com o que se mede no topo (machine learning)?

---

## Como usar (Windows)

| arquivo | o que faz |
|---|---|
| `0_instalar.bat` | instala numpy, scipy, pandas, matplotlib, scikit-learn, **numba** e pytest |
| `1_exemplo_um_ensaio.bat` | simula **um** ensaio, imprime tudo explicado e salva `saida/exemplo_ensaio.png` |
| `2_experimentos.bat` | experimentos controlados E1–E3 (ℓ, equipamento, validação) → `saida/experimentos/` e figuras E* |
| `3_gerar_banco.bat` | gera o banco (padrão: 36 estratos × 100 = 3 600 ensaios), usando todos os núcleos |
| `4_analisar.bat` | figuras F1–F6 em `saida/figuras/` e tabelas em `saida/resumo.md` |
| `5_testes.bat` | verificações físicas do modelo |
| `7_atualizar_github.bat` | envia as mudanças da pasta para o GitHub (na 1ª vez liga a pasta ao repositório) |
| `RODAR_TUDO.bat` | testes → exemplo → experimentos → banco → análises |

Cada execução registra o tempo em `saida/log_execucao.txt`.
Pela linha de comando: `python exemplo.py --ell 30 --luvas frouxa --solo argila`, `python gerar_banco.py --help`.

O **numba** compila o núcleo e deixa a simulação ~100× mais rápida (sem ele o código roda, só que muito devagar).
A 1ª execução demora alguns segundos a mais por causa da compilação (fica em cache).

---

## O modelo

```
 martelo 65 kg  (v0 = √(2·g·h·η_queda); continua sob a gravidade depois do impacto)
   │ coxim de madeira (ou aço-aço): mola só de compressão, restituição e
 cabeça de bater 3,5–4,5 kg (rosqueada)
 ┌┴┐ ← sensor do topo (F e v, 0,4 m abaixo da cabeça) — como o SPT Analyzer/PDA
 │m│   hastes Ø 33,4 mm, 3,23 kg/m: massas m = ρ·A·dz e molas k = E·A/dz (dz = 0,1 m)
 │m│
 ╪═╪ ← luva a cada 3 m: massa 0,4–0,6 kg + mola com folga de rosca + amortecedor
 │m│
 │m│ ← sensor da base (logo acima do amostrador)
 ┌┴┐ amostrador Raymond (cabeça + corpo Ø 50,8/34,9 mm)
 └┬┘── solo (Smith):  atrito externo + interno (elastoplástico, quake qf, damping Jf)
   ── ponta no anel (só compressão, quake qt, damping Jt)
```

**Gravidade em todos os nós.** É o que faz aparecer o ganho de energia potencial de Odebrecht et al.:
depois do impacto, martelo e hastes descem junto com o amostrador e entregam ao solo (Mm + Mh)·g·Δρ.
Em hastes longas e solos moles esse termo é grande (ER no topo pode passar de 1, como medido por Perotti 2019).

**Solo no amostrador** com o amostrador enterrado p (0 a 45 cm):

    atrito = f_ext·π·De·p + min(f_int·π·Di·p ; qb·A_interna)      (o atrito interno para de crescer quando embucha)
    ponta  = qb·A_anel

O atrito cresce durante o próprio golpe, à medida que o amostrador avança.

**Luvas** (emendas das hastes), três estados:

| estado | rigidez relativa | folga de rosca | amortecimento |
|---|---|---|---|
| apertada | 0,9–1,0 | 0 | 0–2% |
| frouxa | 0,6–0,9 | 0,05–0,40 mm | 2–8% |
| desgastada | 0,3–0,6 | 0–0,15 mm | 5–15% |

A luva com folga só transmite tração depois de fechar a folga — é a perda de energia nas emendas que
aparece no η3 de Odebrecht et al.

**Equipamento** (NBR 6484: 65 kg, 75 cm):

| sistema | altura média | dispersão golpe a golpe | η da queda | coxim |
|---|---|---|---|---|
| manual com corda e roldana | 0,70–0,80 m | 2–5 cm | 0,62–0,85 | madeira / madeira gasta |
| manual com gatilho | 0,74–0,77 m | 0,5–1,5 cm | 0,75–0,92 | madeira / madeira gasta |
| automático | 0,745–0,755 m | 1–4 mm | 0,82–0,97 | madeira / aço |

**Um golpe** começa com a composição em equilíbrio estático (peso das hastes apoiado no solo) e
termina quando o solo para de deslizar e o martelo está apoiado. A penetração permanente Δρ é a
posição final do amostrador, descontada a descarga elástica do peso do martelo.

**O ensaio** (NBR 6484): primeiro a penetração sob o peso de hastes + martelo; depois golpes até 45 cm,
contando os golpes de cada 15 cm. N = golpes dos últimos 30 cm. Paralisação com mais de 50 golpes num trecho.
Dois modos dão o mesmo resultado (teste 7 e experimento E3):
- `golpe`: golpe a golpe, como no campo;
- `curva`: simula ~8 golpes entre p0 e 45 cm, interpola a penetração por golpe s(p) e integra
  n = ∫ dp/s(p) (N contínuo). É o modo do banco, ~5× mais rápido.

### Abordagem energética (Odebrecht et al. 2005)

    E_amostrador = η3 · [ η1·(H + Δρ)·Mm·g + η2·Δρ·Mh·g ]       Fd = E_amostrador / Δρ
    η1 ≈ 0,761 (manual brasileiro)   η2 = 1   η3 = 1 − 0,0042·ℓ

No simulador cada termo tem um valor verdadeiro:

| grandeza | como é calculada |
|---|---|
| ER | EFV = ∫F·v no sensor do topo (máximo da integral no golpe todo) / 478,2 J |
| ER da 1ª onda | a mesma integral até 2ℓ/c + 5 ms |
| energia no solo | trabalho das forças do solo sobre o amostrador (parcela estática + viscosa) |
| η1 verdadeiro | energia cinética do martelo no impacto / 478,2 J (= h·η_queda/0,75) |
| η3 simulado | energia no solo / [η1·(H+Δρ)·Mm·g + Δρ·Mh·g] (`eta3_sim`; com η1 = ER: `eta3_sim_ER`) |
| Fd simulado | energia no solo / Δρ, comparada com Ru estática (p = 30 cm) |

### Calibração do solo (o que é hipótese)

O solo é dado como num ensaio de cone, independente do SPT: qc e Rf sorteados por tipo de solo, e
`qb = qc·U(0,50; 0,75)`, `f_ext = fs·U(0,50; 0,95)`, `f_int = f_ext·U(0,5; 1,5)`.
**Esses fatores foram calibrados** para que a mediana de (qc/pa)/N60 por tipo de solo caia nas faixas
de Robertson, Campanella & Wightman (1983) — a figura F4 mostra o resultado. Ou seja, F4 é uma
verificação da calibração, não uma validação independente. As conclusões sobre energia, η3, comprimento
das hastes e luvas são **relativas** e não dependem desses fatores.

Quakes e dampings de Smith seguem medianas por tipo de solo (GRLWEAP) com dispersão lognormal:
o damping viscoso é o que faz Fd ser maior que Ru (F3). Troque em `spt_sim/amostragem.py` para testar outra hipótese.

---

## Saídas

- **`saida/spt.csv`** (separador `;`, decimal `,`): 1 linha por ensaio
  - verdade: `tipo_solo`, `qc_MPa`, `Rf_pct`, `qb_MPa`, `f_ext_kPa`, `f_int_kPa`, quakes, dampings
  - equipamento: `sistema`, `h_media_m`, `sigma_h_m`, `eta_queda`, `coxim`, `k_coxim_MN_m`, `e_coxim`, `m_cabeca_kg`
  - hastes: `ell_m`, `prof_m`, `estado_luvas`, `n_luvas`, `n_luvas_frouxas`, `folga_media_mm`, `massa_hastes_kg`
  - ensaio: `p0_cm`, `N15_1`, `N15_2`, `N15_3`, `N`, `recusa`, `notacao_boletim`, `N60`
  - energia: `EFV_topo_J`, `ER`, `ER_1a_onda`, `eta1_real`, `E_base_J`, `E_solo_J` (estática + viscosa), perdas nas luvas e
    hastes, `eta3_sim`, `eta3_odebrecht`, `E_odebrecht_nominal_J`, `E_odebrecht_ER_J`, `Fd_sim_kN`, `Fd_sobre_Ru`
  - `estrato` e `divisao` (treino 70% / validação 15% / teste 15%, estratificada)
- **`saida/sinais_spt.npz`**: F e v no topo e na base do golpe de referência (20 kHz, 1024 pontos), mesma ordem de `id`
- **`saida/experimentos/`**: E1 (ℓ), E2 (equipamento), E3 (golpe a golpe × curva)
- **`saida/figuras/`** e **`saida/resumo.md`**

## Verificações (5_testes.bat)

1. A onda chega na base em ℓ/c e F = Z·v na 1ª onda.
2. Balanço de energia fecha (energia do martelo + gravidade = solo + luvas + hastes + residual).
3. A composição apoiada no solo fica parada sem golpe (equilíbrio estático correto).
4. Mais resistência → mais golpes; mais energia → menos golpes.
5. Luvas frouxas dissipam energia e reduzem η3.
6. Golpe a golpe = curva.
7. Malha: dz = 0,1 m × 0,05 m difere < 3%.
8. Solo muito mole + hastes longas → P/45.

## Limitações

- Martelo como massa concentrada (o comprimento dele é pequeno perto das hastes); sem golpe excêntrico.
- Hastes sem atrito com o furo; a perda ao longo das hastes vem das luvas e de um amortecimento leve (0,5–5 s⁻¹).
- Solo do amostrador concentrado na base (o amostrador é curto: 0,1 ms de trânsito).
- Cada golpe começa do equilíbrio estático (sem tensões residuais travadas nas hastes de um golpe para o outro).
- Solo homogêneo nos 45 cm do ensaio; sem efeito de amolgamento, poropressão ou SPT-T (torque fica para depois).

## Estrutura

```
spt_sim/
  nucleo.py      integração explícita (numba) com gravidade, coxim, luvas com folga e solo de Smith
  modelo.py      martelo, luvas, hastes, amostrador, solo; montagem; estado estático; um golpe
  ensaio.py      ensaio completo (NBR 6484): P/peso, golpes por 15 cm, N; rótulos de energia
  odebrecht.py   abordagem energética de Odebrecht et al. (2005) e Fd
  amostragem.py  sorteio de solo, equipamento e composição de hastes
  banco.py       geração em lote estratificada e paralela
exemplo.py  experimentos.py  gerar_banco.py  analisar.py
testes/test_modelo.py
```

## Referências

- Smith, E.A.L. (1960). Pile-driving analysis by the wave equation. *J. Soil Mech. Found. Div.*, ASCE, 86(4).
- Goble, G.G., Rausche, F. & Likins, G.E. (1975–1985). Método Case, CAPWAP e GRLWEAP.
- Schmertmann, J.H. & Palacios, A. (1979). Energy dynamics of SPT. *J. Geotech. Eng. Div.*, ASCE, 105(8).
- Odebrecht, E., Schnaid, F., Rocha, M.M. & Bernardes, G.P. (2005). Energy efficiency for standard
  penetration tests. *J. Geotech. Geoenviron. Eng.*, ASCE, 131(10), 1252–1263.
- Lobo, B.O., Schnaid, F. & Odebrecht, E. Previsão de capacidade de carga de estacas através de conceitos
  de transferência de energia no SPT. *Geotecnia* (SPG).
- Perotti, D.A. (2019). Ensaio dinâmico de energia crescente com amostrador SPT. Dissertação, EESC-USP.
- Robertson, P.K., Campanella, R.G. & Wightman, A. (1983). SPT-CPT correlations. *J. Geotech. Eng.*, ASCE, 109(11).
- ABNT NBR 6484:2020 — Solo — Sondagem de simples reconhecimento com SPT — Método de ensaio.
