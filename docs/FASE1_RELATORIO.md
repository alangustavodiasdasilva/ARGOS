# ARGOS — Relatório da Fase 1: Prova de conceito científica

**Data:** 2026-12-07 · **Versão do algoritmo:** 0.1.0 · **Hash da configuração:** `cbcf9a7175afc7a4`
**Status:** aguardando sua confirmação (critério C10)

Legenda: **[OBSERVADO]** dado medido · **[CALCULADO]** resultado do pipeline · **[INTERPRETAÇÃO]** hipótese

---

## 1. O que foi realizado

| Item | Arquivo |
|---|---|
| Configuração centralizada, parâmetros justificados, hash | `argos/config.py`, `config/argos.toml` |
| Logging estruturado (JSON lines) | `argos/logs.py` |
| Aquisição MAST com cache, SHA-256, retentativas, erro ≠ ausência | `argos/download.py` |
| Limpeza "marcar, não apagar" (qualidade, NaN, normalização, outliers só para cima, detrending opcional) | `argos/clean.py` |
| Lomb-Scargle com pré-branqueamento, S/N local, FAP Baluev, σ MO99, harmônicos, janela espectral, BLS | `argos/detect.py` |
| Vetting: P vs 2P (par/ímpar por ciclo), SAP vs PDCSAP, CROWDSAP, períodos instrumentais, consistência entre setores | `argos/vetting.py` |
| Orquestração por setor + blocos contíguos, regras de status explícitas | `argos/pipeline.py` |
| Gráficos + manifesto JSON reprodutível | `argos/report.py` |
| CLI em português: `baixar`, `analisar`, `diagnostico` | `argos/cli.py` |
| Seleção reprodutível da estrela de controle | `research/selecionar_controle.py` |
| Alvos de referência com valores publicados e fontes | `data/references/alvos_referencia.json` |

Ambiente: Python 3.12.10 em `C:\argos_venv`; dados em `C:\argos_data` (fora do OneDrive). Versões fixadas em `requirements.lock` (lightkurve 2.6.0, astropy 8.0.3, astroquery 0.4.12, numpy 2.5.5, scipy 1.18.1).

---

## 2. Itens [A VERIFICAR] da Fase 0, agora verificados

| Item | Resultado |
|---|---|
| Lightkurve mais recente | 2.6.0 (instalada e funcionando em Python 3.12) |
| RR Lyr tem dados 2 min? | Sim: TIC 159717514, setores 14, 40, 41 (sem 20 s) |
| CM Dra | TIC 199574208; 25 setores em 120 s e 18 em 20 s. **A busca por nome também retornou TIC 1201149666** → o pipeline deve usar o TIC |
| WASP-18 | TIC 100100827 confirmado; setores 2, 3, 29, 30, 69, 96, 103–106 |
| Período VSX de RR Lyr | 0,566775 d, tipo RRAB/BL (consultado hoje) |
| Estrela de controle | TIC 41336498 (ver §3.4) |

---

## 3. Evidências obtidas (dados TESS reais, SPOC 120 s)

### 3.1 RR Lyr (TIC 159717514), pulsante RRab com Blazhko

| Série | P medido (d) | σ_P MO99 (d) | Δ vs VSX (d) | Tolerância (d) | Resultado |
|---|---|---|---|---|---|
| S14 | 0,566780 | 1,4×10⁻⁵ | 5×10⁻⁶ | 1,5×10⁻³ | ✅ |
| S40 | 0,566820 | 1,8×10⁻⁵ | 4,5×10⁻⁵ | 1,5×10⁻³ | ✅ |
| S41 | 0,566833 | 1,3×10⁻⁵ | 5,8×10⁻⁵ | 1,5×10⁻³ | ✅ |
| S40+41 | 0,566823 | 6,8×10⁻⁶ | 4,8×10⁻⁵ | 1,5×10⁻³ | ✅ |

- [CALCULADO] f1 + harmônicos 2f1, 3f1, 4f1 em todos os setores (S/N 60–130).
- [CALCULADO] χ²_red entre setores = 4,1: as diferenças (~4×10⁻⁵ d) são ~3× o σ formal.
- [INTERPRETAÇÃO] Compatível com a variação de período causada pelo Blazhko (±1,5×10⁻³ d no Kepler) e com o fato de o σ de MO99 assumir ruído branco.
- **Achado importante [OBSERVADO]:** o TIC atribui **Tmag = 16,61** a uma estrela de **V = 7,18**. Por isso o SPOC calculou **CROWDSAP ≈ 0,08** e o PDC removeu ~92% do fluxo como "contaminação". O PDCSAP chega a **fluxo relativo negativo (−2 a +6)**, o que é fisicamente impossível (ver `01_curvas_de_luz.png`).
- [CALCULADO] A razão de amplitudes SAP/PDCSAP é 0,077, **igual ao CROWDSAP** (0,077). Isso prova que a discrepância vem inteiramente da correção de diluição.
- **Status automático: `duvidosa`.** É o comportamento correto: sem o cruzamento de catálogos da Fase 3, o pipeline não tem como distinguir "o sinal é de uma vizinha" de "o TIC está errado". Os períodos não são afetados; as **amplitudes PDCSAP não são confiáveis** (usar SAP: semi-amplitude ~19% em f1).

### 3.2 CM Dra (TIC 199574208), binária eclipsante

| Série | P_LS (d) | P adotado (d) | σ_P (d) | Δ vs publicado (d) | Resultado |
|---|---|---|---|---|---|
| S16 | 0,63421 | 1,268412 | 1,8×10⁻⁴ | 2,2×10⁻⁵ | ✅ |
| S22 | 0,63419 | 1,268373 | 1,5×10⁻⁴ | 1,7×10⁻⁵ | ✅ |
| S23 | 0,63423 | 1,268451 | 1,7×10⁻⁴ | 6,1×10⁻⁵ | ✅ |
| S24 | 0,63422 | 1,268446 | 1,6×10⁻⁴ | 5,6×10⁻⁵ | ✅ |
| S22+23+24 | 0,63420 | **1,268408** | 2,9×10⁻⁵ | **1,8×10⁻⁵** | ✅ |

- [CALCULADO] O LS encontrou **P/2 em todos os casos**, como previsto (eclipses quase iguais). Dez harmônicos foram detectados.
- [CALCULADO] O teste par/ímpar por ciclo detectou a diferença entre os mínimos alternados (eclipse primário vs. secundário) e **corrigiu para P em 5/5 séries**.
- [CALCULADO] A consistência entre setores tem χ²_red = 0,05, o que indica que o σ do período duplicado é conservador.

### 3.3 WASP-18 b (TIC 100100827), trânsito (BLS)

| Série | P (d) | Δ vs publicado (d) | Tolerância (d) | Profundidade | Par/ímpar | Resultado |
|---|---|---|---|---|---|---|
| S2 | 0,941334 | 1,2×10⁻⁴ | 3,3×10⁻³ | 0,97% | compatível | ✅ |
| S3 | 0,941334 | 1,2×10⁻⁴ | 4,4×10⁻³ | 0,97% | compatível | ✅ |
| S2+3 | 0,941509 | 5,9×10⁻⁵ | 1,7×10⁻³ | 0,97% | compatível | ✅ |

[OBSERVADO] O trânsito dobrado mostra ~1,1% de profundidade no centro e duração de ~2 h (`02_periodograma.png`).

### 3.4 Controle (TIC 41336498)

- **Seleção** [CALCULADO] por `research/selecionar_controle.py`: dentro de 1° do polo eclíptico sul, F anã (Teff 6259 K, logg 4,11), Tmag 9,15; sem VSX em 30″; Gaia DR3 VarFlag ≠ VARIABLE; RUWE 0,99; CROWDSAP 0,96–0,97.
- **Resultado:** nenhum pico com S/N ≥ 5 nos setores 1, 4, 5 nem no bloco 4+5. Status: `sem_deteccao`. ✅
- **Observação [OBSERVADO]:** um dos candidatos rejeitados já está no VSX **com nome Gaia DR3**. O VSX já incorporou variáveis do Gaia, o que reforça que "ausente do VSX" precisa ser checado contra os catálogos de origem.

---

## 4. Testes executados (saída real)

- `pytest -v`: **37 passaram, 2 pulados** (os de rede) — `docs/fase1_pytest_saida.txt`, 4 min 34 s.
- `pytest tests/integration --rede -v`: **3 passaram** — `docs/fase1_pytest_rede_saida.txt`.

| Camada | Testes | O que demonstram |
|---|---|---|
| Unitários `detect` | 9 | amplitude correta; recuperação de período dentro de 3σ; σ MO99 realista (dispersão/σ entre 0,5 e 2 em 30 realizações); harmônicos; **0/100 falsos positivos em ruído branco**; **ruído vermelho AR(1): FAP isolada 60/60 falsos positivos, critério combinado 0/60**; janela espectral; BLS |
| Unitários `clean` | 9 | eclipses não são cortados; flares marcados e preservados; detrending preserva P ≤ 0,5 d (≥ 90% da amplitude); **detrending com janela de 3 d destrói P = 5 d** (perigo documentado); injeção-recuperação de 0,08 a 8 d |
| Unitários `vetting`/`config` | 10 | correção P → 2P; pulsador não duplicado; par/ímpar sem falso alarme com ruído vermelho; detecção de binária disfarçada de planeta; CROWDSAP; hash do TOML = padrões do código |
| Integração | 3 | download real + cache por SHA-256; alvo inexistente → erro explícito; falha de rede → `ErroAquisicao` |
| Científicos | 8 | §3, mais **reprodutibilidade: hash idêntico em duas execuções** |

---

## 5. Critérios de aceitação

| # | Critério | Situação |
|---|---|---|
| C1 | Dados de todos os alvos + manifesto | ✅ 4/4 alvos, 12 arquivos, SHA-256 verificado |
| C2 | Preservação de sinal ≥ 90% | ✅ (sintético; ver limitação L5) |
| C3 | RR Lyr no período, ≥ 3 harmônicos | ✅ |
| C4 | CM Dra: P/2 → P | ✅ 5/5 séries |
| C5 | WASP-18 b: período e profundidade | ✅ período; profundidade ~1% (valor publicado exato ainda [A VERIFICAR]) |
| C6 | Controle sem detecção | ✅ |
| C7 | Sintéticos: recuperação e falsos positivos ≤ 1% | ✅ 0/100 (branco), 0/60 (vermelho) |
| C8 | Reprodutibilidade | ✅ hash idêntico |
| C9 | Testes passando, com saída anexada | ✅ |
| C10 | Limitações documentadas + sua confirmação | ⏳ **pendente** |

---

## 6. Problemas identificados durante a fase (e corrigidos)

1. **O teste par/ímpar v1** media o erro pela dispersão num intervalo de fase. O próprio formato do eclipse inflava o erro, e no CM Dra a diferença de ~4% entre os eclipses apareceu com só ~2σ.
2. **O erro formal do BLS** gerou um falso alarme par/ímpar de **8σ** num planeta real (WASP-18 b) por causa do ruído correlacionado.
3. **O teste par/ímpar v2** combinava bins de um mesmo trânsito como se fossem independentes e deu um falso 4σ no teste sintético com ruído vermelho. **A versão final (v3)** mede uma profundidade por ciclo e compara pares com ímpares pela dispersão real entre ciclos (teste t de Welch).
4. **O endpoint do VizieR no CDS** (`viz-bin/votable`) retornou **HTTP 404** hoje. Agora o servidor é configurável, com fallback para o espelho do CfA, e uma falha de todos os servidores levanta erro (nunca vira "sem registro").
5. **A coluna `VarFlag`** do Gaia DR3 no VizieR não vem no conjunto padrão de colunas, e foi um palpite meu que falhou. Corrigido pedindo as colunas explicitamente.
6. **Movimento próprio:** RR Lyr se desloca ~3,6″ entre J2000 e a época do Gaia (2016), e um raio de 3″ não encontrou a contrapartida. O cruzamento da Fase 3 precisa propagar posições por movimento próprio.
7. **Detalhes de engenharia:** o pytest coleta funções `teste_*` (renomeadas para `verificar_*`); o OneDrive bloqueia o `.pytest_cache` (cache desligado); o TOML com `0` em vez de `0.0` mudava o hash (pego pelo teste).

---

## 7. Limitações

- **L1.** Só dados SPOC de 120 s (estrelas brilhantes e pré-selecionadas). FFIs, onde está o espaço de descoberta, não foram testadas.
- **L2.** Setores separados por meses/anos não são combinados: falta uma análise O−C para resolver a contagem de ciclos.
- **L3.** O σ de MO99 assume ruído branco. No RR Lyr os setores discordam a ~3σ; a incerteza real é maior. O bootstrap ainda não está implementado.
- **L4.** O σ do período no BLS é heurístico (1/10 da largura do pico). Nos setores 2 e 3 o BLS devolveu valores idênticos (0,941334), sinal de quantização da grade de períodos.
- **L5.** A preservação de sinal foi testada com injeções sintéticas, não com injeções nas curvas reais.
- **L6.** Não há cruzamento de catálogos, análise de contaminação por Gaia nem análise de pixels (TPF). Por isso o pipeline **ainda não emite `candidata_nova`** (por regra).
- **L7.** Uma única estrela de controle, uma única classe de pulsante e uma única binária. Isso é insuficiente para calibrar taxas de falso positivo em dados reais.
- **L8.** O pipeline assume que o sinal dominante é o de interesse. Sinais multiperiódicos (δ Scuti, γ Dor) e quase periódicos (rotação) ainda não foram testados.
- **L9.** O SAP não tem correção de sistemáticas. Para sinais longos, falta uma correção por CBV com cautela.

---

## 8. Decisões tomadas

- O status `duvidosa` para RR Lyr foi mantido em vez de criar uma exceção. A regra é cega ao nome da estrela, e isso é desejável.
- `periodo_duplo` com nível "alto" é tratado como **correção** (não suspeita); `par_impar` alto em trânsitos é tratado como suspeita (binária disfarçada).
- O teste par/ímpar opera sobre o PDCSAP. As amplitudes absolutas devem vir do SAP quando o CROWDSAP for baixo.
- Setores contíguos são combinados; não contíguos, não (L2).

---

## 9. Próximos passos (Fase 2, só com sua autorização)

Primeiro, pendências que eu recomendo resolver **antes** da Fase 2 (Fase 1b):

1. Bootstrap para σ_P e para a FAP de candidatas (L3).
2. Injeção-recuperação em curvas reais do controle (L5).
3. Mais referências: uma δ Scuti multiperiódica e uma rotacional (L7, L8).
4. Conferir a profundidade publicada de WASP-18 b na fonte (C5).

Depois, a Fase 2 conforme o planejamento: SQLite, processamento em lote, retomada, limites de requisição e paralelização controlada.

---

## 10. Critérios para você aprovar a Fase 1

1. Os resultados do §3 batem com o que você esperava a partir das fontes?
2. Você concorda com a interpretação do caso RR Lyr (§3.1) e com o status `duvidosa`?
3. Você aceita as limitações L1–L9 como escopo de fases futuras?
4. Fazemos a Fase 1b (§9) antes da Fase 2, ou seguimos direto?

Os relatórios gráficos ficam em `reports/<TIC>/<data>/` (não versionados).
