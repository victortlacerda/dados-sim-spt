# Registro de decisões — dados-sim-spt

Cada entrada diz **o que** foi decidido, **por quê** e **onde** está no repositório.

### D01 — Equação da onda de Smith com gravidade (o martelo cai e o sistema continua a penetrar após o 1º impacto)
- **Por quê:** a energia de Odebrecht inclui a parcela da gravidade
- **Onde:** `spt_sim/modelo.py`, README técnico

### D02 — Núcleo compilado com numba
- **Por quê:** ~100× mais rápido
- **Onde:** `spt_sim/nucleo.py`

### D03 — Hipóteses de calibração do solo declaradas como hipótese
- **Por quê:** não há base de medições direta
- **Onde:** README técnico, "Calibração do solo"

### D04 — `sinais_spt.npz` (55 MB) e `spt.csv` (4 MB) fora do Git
- **Por quê:** regeneráveis pela semente
- **Onde:** `.gitignore`

### D05 — Estrutura padrão da série artigos-dados (README = introdução + rascunho do artigo; ROADMAP.md; DECISOES.md; docs/; figuras/; referencias/)
- **Por quê:** deixar todos os repositórios com a mesma cara e o artigo pronto para preencher no formato COBRAMSEG 2026
- **Onde:** raiz do repositório; regras em docs/COBRAMSEG2026.md

### D06 — O README técnico anterior foi preservado em docs/README_tecnico.md (links corrigidos)
- **Por quê:** o README da raiz passou a ser o texto do artigo; o manual de uso continua disponível
- **Onde:** docs/README_tecnico.md

### D07 — figuras/ guarda cópias numeradas na ordem do artigo; os scripts não foram alterados
- **Por quê:** organizar as imagens sem arriscar quebrar caminhos dos scripts já validados
- **Onde:** figuras/README.md (índice com legenda, origem e script) e organizar_figuras.py
