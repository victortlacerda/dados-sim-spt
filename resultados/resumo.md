# Resumo das análises — banco sintético SPT

- Casos: **3600** | estratos: 36 | divisão: {'treino': 2520, 'teste': 540, 'validacao': 540}

- Penetração > 45 cm sob o peso (P/45): 37 | paralisação (> 50 golpes em 15 cm): 0


## F1 — η3 × comprimento das hastes (ajuste linear η3 = a + b·ℓ)

|  | a | b_por_m |
|---|---|---|
| boas | 0.9201 | -0.0013 |
| mistas | 0.9213 | -0.0023 |
| ruins | 0.9160 | -0.0026 |

Odebrecht et al. (2005): a = 1, b = −0,0042/m.


## F2 — erro relativo da energia de Odebrecht et al. contra a verdadeira

|  | mean | std | 5% | 50% | 95% |
|---|---|---|---|---|---|
| η1 = 0,761 | -0.013 | 0.108 | -0.153 | -0.034 | 0.208 |
| η1 = ER | 0.055 | 0.076 | -0.040 | 0.039 | 0.198 |


Por sistema (η1 = 0,761):

| sistema | mean | 5% | 50% | 95% |
|---|---|---|---|---|
| automatico | -0.081 | -0.173 | -0.083 | 0.015 |
| manual_corda | 0.085 | -0.077 | 0.074 | 0.277 |
| manual_gatilho | -0.044 | -0.150 | -0.047 | 0.066 |


## F3 — Fd / Ru por tipo de solo (parcela viscosa de Smith)

| tipo_solo | count | 5% | 50% | 95% |
|---|---|---|---|---|
| areia | 583.000 | 1.298 | 1.420 | 1.643 |
| areia_siltosa | 617.000 | 1.361 | 1.528 | 1.738 |
| argila | 537.000 | 1.728 | 2.080 | 2.561 |
| silte_arenoso | 1200.000 | 1.478 | 1.690 | 2.003 |
| silte_argiloso | 626.000 | 1.612 | 1.902 | 2.341 |


## F4 — (qc/pa)/N60 simulado × Robertson et al. (1983)

| tipo_solo | mediana_sim | Robertson |
|---|---|---|
| areia | 5.75 | 5–6 |
| areia_siltosa | 3.99 | 4–5 |
| argila | 1.61 | 1–2 |
| silte_arenoso | 2.93 | 3–4 |
| silte_argiloso | 2.01 | 2–3 |


## F5 — ER por sistema e coxim

|  | count | mean | std | 50% |
|---|---|---|---|---|
| ('automatico', 'aco') | 606.000 | 0.898 | 0.071 | 0.896 |
| ('automatico', 'madeira') | 581.000 | 0.884 | 0.067 | 0.878 |
| ('manual_corda', 'madeira') | 612.000 | 0.752 | 0.089 | 0.746 |
| ('manual_corda', 'madeira_gasta') | 579.000 | 0.736 | 0.086 | 0.728 |
| ('manual_gatilho', 'madeira') | 576.000 | 0.854 | 0.072 | 0.848 |
| ('manual_gatilho', 'madeira_gasta') | 609.000 | 0.840 | 0.069 | 0.833 |


Dispersão (desvio-padrão do resíduo de log N contra log qc) — menor = normalização funciona:

|  | desvio_log_N | desvio_log_N60 |
|---|---|---|
| areia | 0.222 | 0.194 |
| areia_siltosa | 0.213 | 0.186 |
| argila | 0.434 | 0.445 |
| silte_arenoso | 0.206 | 0.182 |
| silte_argiloso | 0.287 | 0.257 |


## F6 — prever a energia no solo com o que se mede no topo (conjunto de teste)

- atributos: ER, ell_m, N, massa_hastes_kg, F_topo_max_kN, n_impactos
- n treino = 2491, n teste = 536

|  | mean | std | 5% | 50% | 95% |
|---|---|---|---|---|---|
| Odebrecht η1 = ER | 0.053 | 0.078 | -0.041 | 0.039 | 0.206 |
| ML | 0.001 | 0.036 | -0.052 | -0.003 | 0.068 |
