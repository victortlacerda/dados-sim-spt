# dados-sim-spt — o golpe do SPT pela equação da onda

> Série **artigos-dados** · pasta local `C:\Users\User\artigos-dados\dados-sim-spt` · situação em 06/12/2026: **simulador, experimentos E1–E3 e banco de 3600 ensaios prontos; artigo a escrever**

## Tema

Simulador do ensaio **SPT (NBR 6484:2020)** como equação da onda de Smith com gravidade: martelo, coxim, cabeça de
bater, hastes com luvas e amostrador, com o solo agindo no amostrador. Variando comprimento das hastes, equipamento,
luvas e solo, o simulador entrega a **energia que chega ao amostrador**, a penetração de cada golpe e o **N**, com a
verdade conhecida em cada caso. A base teórica é a abordagem energética de **Odebrecht et al. (2005)**.

## Objetivos

- Verificar se o η3 = 1 − 0,0042ℓ de Odebrecht et al. aparece na simulação.
- Medir o erro da energia de Odebrecht (η1 nominal × ER medido) contra a energia verdadeira.
- Relacionar Fd = E/Δρ com a resistência estática e testar a normalização N60.
- Prever a energia no amostrador só com o que se mede no topo.

## Procedimento

1. Modelo de Smith com gravidade, núcleo compilado com numba (`spt_sim/nucleo.py`, `modelo.py`).
2. Ensaio completo com três trechos de 15 cm (`spt_sim/ensaio.py`).
3. Experimentos controlados E1–E3 (`experimentos.py`).
4. Banco estratificado de 3600 ensaios (`gerar_banco.py`) e análises F1–F6 (`analisar.py`).

## Principais resultados até agora

- η3 × ℓ: inclinação de −0,0013 a −0,0026/m conforme as luvas (Odebrecht: −0,0042/m), intercepto ≈ 0,92.
- Energia de Odebrecht com η1 = 0,761: erro mediano −3 % (5–95 %: −15 % a +21 %); com o ER medido, +4 %.
- Fd/Ru mediano: 1,42 (areia) a 2,08 (argila).
- (qc/pa)/N60 simulado dentro das faixas de Robertson et al. (1983) em areia e argila.

## Organização do repositório

| caminho | conteúdo |
|---|---|
| `README.md` | introdução e rascunho do artigo |
| `ROADMAP.md, DECISOES.md` | etapas e decisões |
| `spt_sim/` | modelo, núcleo, ensaio, Odebrecht, amostragem e banco |
| `*.py na raiz` | exemplo, experimentos, geração e análises |
| `resultados/` | resumo, experimentos E1–E3 e log (cópia de `saida/`) |
| `figuras/` | figuras do artigo |
| `testes/` | verificações |
| `referencias/, docs/` | referências ABNT; manual técnico anterior e regras COBRAMSEG |

## Relação com outros repositórios

- Motor de equação da onda herdado do **dados-sim-capwap** (que também tem uma parte de SPT: concentrar o tema SPT aqui).
- Ideias relacionadas: SPT-T (T/N) e variabilidade espacial (doc de ideias do projeto).

---

# Rascunho do artigo — formato COBRAMSEG 2026

> Regras em [`docs/COBRAMSEG2026.md`](docs/COBRAMSEG2026.md): **4 a 8 páginas**, template oficial, sem divulgação comercial, resumo + abstract, referências ABNT. Texto entre **[colchetes]** indica o que falta escrever; o restante já é texto de rascunho a partir dos resultados do repositório.

**Tema do congresso sugerido:** Ensaios de campo / investigação geotécnica

**Título:** Energia no amostrador do SPT pela equação da onda: o efeito do comprimento das hastes, do equipamento e das luvas

**Title:** SPT sampler energy from the wave equation: effects of rod length, equipment and couplings

**Autores:** [AUTORES — nome completo, filiação (instituição/empresa), cidade, e-mail; coautores, se houver]

## RESUMO

[RESUMO — um parágrafo com contexto, objetivo, método, principais números e conclusão; mesmo conteúdo do abstract; conferir o limite de palavras no template (sugestão: até 200 palavras)]

[Rascunho] O ensaio SPT foi simulado como equação da onda com gravidade, incluindo martelo, coxim, hastes com luvas e
amostrador. Em 3600 ensaios sintéticos, a eficiência η3 caiu com o comprimento das hastes a uma taxa de 0,0013 a
0,0026 por metro, menor que a de Odebrecht et al. (2005). A energia calculada pela abordagem de Odebrecht et al. com
eficiência nominal apresentou erro mediano de −3 %, com 90 % dos casos entre −15 % e +21 %. [completar]

**PALAVRAS-CHAVE:** SPT; energia; equação da onda; eficiência; N60.

## ABSTRACT

[ABSTRACT — tradução fiel do resumo para o inglês, depois que o resumo estiver fechado]

**KEYWORDS:** SPT; energy; wave equation; efficiency; N60.

## 1 INTRODUÇÃO

[INTRODUÇÃO — o que colocar: importância da energia no N; abordagem de Odebrecht; objetivo; 0,6 página]

## 2 FUNDAMENTAÇÃO TEÓRICA

[FUNDAMENTAÇÃO — o que colocar: η1, η2, η3; energia no amostrador; Fd = E/Δρ; N60; 0,9 página]

## 3 METODOLOGIA

[METODOLOGIA — o que colocar: modelo, experimentos E1–E3, banco; 1,4 página]

## 4 RESULTADOS E DISCUSSÃO

[RESULTADOS — o que colocar: Figs. 2–5 e tabelas de F1/F2; 3,2 páginas]

![Fig. 2](figuras/Fig02_eta3_comprimento.png)

![Fig. 3](figuras/Fig03_energia_odebrecht.png)

[completar]

## 5 CONCLUSÕES

[CONCLUSÕES — o que colocar: 3 a 4 conclusões; limitação (calibração do solo); 0,4 página]

## AGRADECIMENTOS

[AGRADECIMENTOS — opcional; instituições, licenças de software, quem cedeu dados]

## REFERÊNCIAS BIBLIOGRÁFICAS

[REFERÊNCIAS — ABNT NBR 6023, ordem alfabética; só o que for citado no texto. Lista de trabalho em [`referencias/REFERENCIAS.md`](referencias/REFERENCIAS.md)]

## Orçamento de páginas (meta: 8 páginas no template)

| parte | páginas | figuras/tabelas |
|---|---|---|
| Título, resumo, abstract | 0,6 | — |
| 1 Introdução | 0,6 | — |
| 2 Fundamentação | 0,9 | — |
| 3 Metodologia | 1,4 | Tabela 1 |
| 4 Resultados | 3,2 | Figs. 2–5 |
| 5 Conclusões | 0,4 | — |
| Referências | 0,9 | — |

