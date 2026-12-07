# ARGOS — Fase 0: Fundamentação e Planejamento

> *Detectar é apenas o começo. Demonstrar é o objetivo.*

**Data:** 2026-12-07 · **Status:** aguardando aprovação · **Código escrito:** nenhum

Convenção usada neste documento:

- **[FATO]** — afirmação verificada em fonte citada.
- **[A VERIFICAR]** — plausível, mas precisa ser confirmada (via consulta real) no início da Fase 1.
- **[DECISÃO]** — escolha de projeto que precisa da sua aprovação.

---

## 1. Avaliação crítica da viabilidade científica

**Veredito: viável como plataforma de pesquisa, mas a taxa de "descobertas reais" será baixa e exige estratégia.**

O que joga a favor:

- Os dados TESS são públicos, bem documentados e com ferramentas maduras (Lightkurve, Astropy, Astroquery).
- Vários trabalhos de amadores avançados e pesquisadores independentes já submeteram variáveis novas ao VSX a partir de TESS.
- Lomb-Scargle e BLS são métodos estabelecidos e implementados em bibliotecas revisadas.

O que joga contra (e que o prompt original subestima):

1. **O espaço de descoberta "fácil" já foi minerado.** Os alvos de cadência de 2 min (SPOC) — estrelas brilhantes selecionadas por propostas — foram varridos por catálogos sistemáticos (ex.: catálogo de variabilidade do TESS de Fetherolf et al. 2023; catálogo de binárias eclipsantes do TESS de Prša et al. 2022). Estrelas brilhantes e de grande amplitude quase certamente já estão no VSX, ASAS-SN, ZTF, ATLAS ou Gaia.
2. **Gaia DR4 foi publicado em 2 de dezembro de 2026** [FATO] — cinco dias atrás. Ele cobre 66 meses de observação e ~2,8 bilhões de fontes processadas, com análise de variabilidade expandida em relação ao DR3 (que já classificou ~10,5 milhões de variáveis). Isso muda o jogo: **muitas "novas" candidatas do ARGOS já estarão no DR4**. O cruzamento precisa incluir o DR4 assim que o arquivo estiver estável.
3. **O espaço de descoberta real está nos lugares difíceis:** estrelas mais fracas (Tmag ~11–15) observadas somente nas FFIs, campos densos (plano galáctico) e sinais de baixa amplitude. Exatamente onde contaminação fotométrica é pior (pixel de 21″). Ou seja: **o módulo de contaminação não é acessório — é o núcleo científico do projeto.**
4. **Atribuir a variabilidade à estrela certa** é o maior problema científico. Uma abertura TESS típica cobre vários pixels (~1–2 arcmin). É comum que o sinal venha de uma vizinha mais fraca e variável.

**Implicação estratégica:** a Fase 1 deve usar dados de 2 min (SPOC) porque são os mais limpos para *validar* o pipeline. Mas a busca por novidades (Fases 2–3) deve mirar FFIs, e a análise de pixels deve ser obrigatória para qualquer candidata, não opcional.

---

## 2. Pesquisa documental (estado em dez/2026)

### 2.1 TESS (Transiting Exoplanet Survey Satellite)

| Item | Valor | Status |
|---|---|---|
| Lançamento | abril de 2018 | [FATO] Ricker et al. 2015 |
| Câmeras | 4 câmeras, 4 CCDs cada (2048×2048), campo de 24°×24° por câmera → faixa de 24°×96° | [FATO] |
| Escala de pixel | ~21″/pixel | [FATO] |
| Banda | ~600–1000 nm (centrada próximo à banda Cousins I) | [FATO] |
| Órbita | ressonância 2:1 com a Lua, período ~13,7 d; downlink no perigeu gera uma **lacuna no meio de cada setor** | [FATO] |
| Setor | normalmente ~27 d (2 órbitas). No Ciclo 8 (a partir do Setor 97, set/2025), há setores mais longos (~54 d) e setores "rolados" | [FATO] NASA ExoPAG32, HEASARC |
| Cadência FFI | 30 min (S1–26, 2018–2020) → 10 min (S27–55) → 200 s (S56 em diante) | [FATO] |
| Cadência de alvos selecionados | 120 s (desde o início) e 20 s (desde o 1º estendido) | [FATO] |
| Missão atual | 3ª missão estendida (EM3, set/2025–set/2028), com corte de ~30% no orçamento a partir de out/2025 | [FATO] planejamento NASA; cadência final do EM3 [A VERIFICAR] |
| Saturação | estrelas com Tmag ≲ 6,8 saturam e escorrem carga pelas colunas | [A VERIFICAR] valor exato |

**Por que isso importa para variabilidade:**

- **Linha de base de ~27 d por setor** → resolução em frequência δf ≈ 1/T ≈ 0,037 ciclo/dia. Períodos acima de ~10–13 d ficam mal amostrados em um setor só; Miras (centenas de dias) são **inacessíveis** com um setor e muito difíceis mesmo costurando setores (deriva instrumental entre setores domina).
- **Lacuna no meio do setor e o período orbital de 13,7 d** geram estrutura espectral espúria (janela espectral) e tendências de luz espalhada com essa periodicidade.

### 2.2 Produtos de dados

| Produto | O que é | Uso no ARGOS |
|---|---|---|
| **SAP_FLUX** | Simple Aperture Photometry: soma do fluxo nos pixels da abertura, com fundo subtraído | Referência "crua"; preserva sinais longos |
| **PDCSAP_FLUX** | SAP corrigido pelo *Presearch Data Conditioning*: remove sistemáticas via CBVs (Co-trending Basis Vectors) e corrige diluição por vizinhas (keywords CROWDSAP e FLFRCSAP no cabeçalho) | Produto principal para sinais curtos |
| **TPF** (Target Pixel File) | Cubo (tempo × pixels) ao redor do alvo, com abertura usada | Análise de origem espacial, centroide |
| **FFI** (Full Frame Image) | Imagem completa do CCD | Fonte de alvos fracos; acesso via TESScut (cutouts) |
| **Curvas de luz de FFI de alto nível** | QLP (MIT), TESS-SPOC FFI, TGLC, eleanor | Fases 2–3 |

**Ponto crítico [FATO, documentação SPOC]:** o PDC pode **atenuar ou remover sinais astrofísicos de longo período** (dias a semanas), porque eles se confundem com sistemáticas. Por isso SAP vs. PDCSAP não é um "extra" — é um teste obrigatório para qualquer período > ~2–3 d.

O campo `QUALITY` usa uma máscara de bits (momentum dumps, luz espalhada, saturação, etc.). A tabela oficial de bits está no *TESS Science Data Products Description Document* (SDPDD). Lightkurve oferece `quality_bitmask='default' | 'hard' | 'hardest'`; a escolha será configurável e registrada.

### 2.3 Catálogos

| Catálogo | Função | Acesso planejado | Nota |
|---|---|---|---|
| **TIC v8.2** | catálogo de entrada do TESS; Tmag, coordenadas, IDs Gaia | `astroquery.mast.Catalogs` | Stassun et al. 2019; Paegert et al. 2021 |
| **Gaia DR3** | astrometria, fotometria, `phot_variable_flag`, tabelas `vari_*` | `astroquery.gaia` | Vallenari et al. 2023; Eyer et al. 2023 |
| **Gaia DR4** | 66 meses, ~2,8 bi fontes, variabilidade expandida | Gaia Archive (TAP) | **publicado em 02/12/2026**; esquema de tabelas e suporte no astroquery [A VERIFICAR] |
| **VSX (AAVSO)** | índice internacional de estrelas variáveis | VizieR `B/vsx` [A VERIFICAR versão] | Watson et al. 2006 |
| **SIMBAD** | identificadores cruzados, tipos de objeto, bibliografia | `astroquery.simbad` | |
| **VizieR** | ASAS-SN variables, ZTF periodic variables, ATLAS variables, TESS EB catalog, etc. | `astroquery.vizier` | IDs exatos dos catálogos [A VERIFICAR] |

**Distinção essencial:** "a estrela está no Gaia" ≠ "a estrela é conhecida como variável". E "não encontrada no VSX" ≠ "nova", porque ASAS-SN, ZTF, ATLAS, Gaia DR3/DR4 e catálogos TESS contêm milhões de variáveis que podem ainda não estar no VSX.

### 2.4 Publicação: VSX/AAVSO

[FATO, manual e políticas do VSX — documentos de 2017–2019; versão atual [A VERIFICAR]]:

- O objeto precisa ter a **variabilidade demonstrada** (curva de luz, periodograma, curva dobrada).
- O submissor deve checar o próprio VSX e a literatura (SIMBAD/VizieR) antes.
- A AAVSO pede experiência prévia em análise de curvas de luz e já impôs limite de **1 submissão por dia** por pessoa/grupo. **Buscas sistemáticas grandes devem ir para um periódico** (ex.: JAAVSO, OEJV), não submissões individuais.

**Consequência para o ARGOS:** o produto final de longo prazo é mais um *artigo/catálogo* do que uma enxurrada de submissões VSX. O dossiê da Fase 4 deve ser desenhado para isso.

### 2.5 Métodos

| Método | Bom para | Limitação |
|---|---|---|
| Lomb-Scargle (LS) — Lomb 1976, Scargle 1982; VanderPlas 2018 | sinais quase senoidais, amostragem irregular | sinais não senoidais (eclipses) aparecem em P/2 ou espalhados em harmônicos |
| LS generalizado (média flutuante + erros) | igual ao LS, mais correto com erros | — `astropy.timeseries.LombScargle` já implementa (`fit_mean=True`) |
| BLS — Kovács, Zucker & Mazeh 2002 | trânsitos/eclipses curtos em formato de caixa | ruim para pulsações |
| PDM — Stellingwerf 1978 | formas arbitrárias de curva | mais lento; não está no Astropy |
| Critério S/N no espectro de amplitude — Breger et al. 1993 (S/N ≥ 4) | pulsadoras | para TESS, limiares mais altos (~5) foram propostos (Baran & Koen 2021) [A VERIFICAR valor] |
| FAP — Baluev 2008 | significância analítica | **assume ruído branco**; com ruído correlacionado (vermelho), subestima a FAP |

---

## 3. Correções necessárias na metodologia proposta

| # | Proposta original | Problema | Correção |
|---|---|---|---|
| 1 | Gaia DR3 como referência | DR4 saiu em 02/12/2026 | Suportar DR3 **e** DR4; DR4 como prioritário quando o esquema estiver confirmado |
| 2 | Cruzamento: VSX, SIMBAD, Gaia, VizieR | Falta ASAS-SN, ZTF, ATLAS, catálogos TESS específicos | Lista mínima obrigatória de catálogos; candidata só vira "nova" se **todas** as consultas obrigatórias forem bem-sucedidas |
| 3 | Status `nova` | Sugere descoberta | Renomear para `candidata_nova` (nunca exibir "nova" sem qualificador) |
| 4 | FAP como medida de significância | Ruído vermelho invalida a FAP analítica | Reportar FAP (Baluev) **e** S/N local no espectro de amplitude **e**, para candidatas, FAP por bootstrap. Nenhuma métrica sozinha decide |
| 5 | Tolerância de período "fundamentada" | Ainda não definida | Ver §10: σ analítico (Montgomery & O'Donoghue 1999) + resolução de Rayleigh + variação intrínseca conhecida |
| 6 | Detrending genérico | `flatten()` com janela curta destrói sinais com período comparável à janela | Regra: janela de detrending ≥ ~3× o período de interesse; para busca de períodos longos, **não aplicar flatten**, usar SAP + CBV com cautela |
| 7 | Remoção de outliers | Sigma-clipping simétrico apaga eclipses (para baixo) e flares (para cima) | Clipping assimétrico/conservador por padrão; outliers são **marcados**, nunca apagados dos dados brutos |
| 8 | Classes como Mira e Semirregulares | Fora do alcance de 1 setor TESS | Declarar formalmente como fora de escopo na Fase 1; exigem dados de solo (ASAS-SN/ZTF) |
| 9 | SQLite já na Fase 1 | Aumenta escopo sem ganho científico na POC | Fase 1 usa **manifesto JSON por execução** (proveniência completa); SQLite entra na Fase 2 com o esquema já informado pelos manifestos |
| 10 | Projeto dentro do OneDrive | Sincronizar GB de FITS e um arquivo SQLite no OneDrive causa lentidão e risco de corrupção por lock | Diretório de dados configurável (`ARGOS_DATA_DIR`), por padrão **fora** do OneDrive (ex.: `C:\argos_data`) |

---

## 4. Principais riscos

### Científicos

| Risco | Impacto | Mitigação |
|---|---|---|
| Contaminação por vizinhas (pixel de 21″) | Falsa atribuição: o erro mais comum e mais grave | Gaia na abertura + CROWDSAP + centroide + mapas de pixels (Fase 3) |
| Sistemáticas com período ~13,7 d, momentum dumps, luz espalhada | Falsos positivos | Lista de períodos instrumentais + teste entre setores + SAP vs. PDCSAP |
| PDC suprimindo sinais longos | Falsos negativos e amplitudes erradas | Comparação obrigatória SAP/PDCSAP |
| Ambiguidade P vs. 2P em binárias eclipsantes | Período errado por fator 2 | Teste par/ímpar de profundidade, dobrar em 2P, PDM |
| Aliasing e janela espectral | Picos espúrios | Calcular e salvar a janela espectral de cada curva |
| FAP enganosa com ruído vermelho | Excesso de confiança | Múltiplas métricas (ver §3.4) |
| "Novidade" falsa por catálogo faltante ou consulta falha | Submissão constrangedora | Consultas obrigatórias; falha de consulta → `duvidosa`, nunca `candidata_nova` |
| Blazhko, modos múltiplos, períodos que variam | Período "fora da tolerância" sem ser erro | Tolerância inclui a variação intrínseca publicada |

### Técnicos

| Risco | Mitigação |
|---|---|
| Instabilidade do MAST / Gaia Archive (DR4 recém-lançado = carga alta) | Retentativas com backoff, cache local, erros registrados explicitamente |
| Quebras de API entre versões (Lightkurve 2.x, NumPy 2, Astropy 7) | Versões travadas em arquivo de lock; testes de regressão |
| Volume de dados (TPFs, cadência de 20 s) | Baixar TPF só sob demanda; LC primeiro |
| Windows: caminhos longos, OneDrive | `pathlib`, diretório de dados fora do OneDrive |
| Testes dependentes de rede ficando "flaky" | Marcador `@pytest.mark.rede` separado; testes científicos locais usam FITS em cache com checksum |

---

## 5. Arquitetura mínima da prova de conceito (Fase 1)

Somente estes módulos serão criados na Fase 1:

```text
ARGOS/
├── argos/
│   ├── __init__.py        # versão do algoritmo (__version__)
│   ├── config.py          # todos os parâmetros científicos, com justificativa; carregado de TOML
│   ├── logs.py            # logging estruturado (JSON lines) — utilitário
│   ├── download.py        # busca/baixa LCs SPOC (e TPF sob demanda), cache, proveniência
│   ├── clean.py           # máscaras de qualidade, NaN, normalização, outliers (marcar), detrending opcional
│   ├── detect.py          # Lomb-Scargle (pulsadoras) + BLS (trânsito), harmônicos, S/N, FAP, incerteza
│   ├── vetting.py         # mínimo: SAP vs PDCSAP, períodos instrumentais, par/ímpar, consistência entre setores
│   ├── report.py          # gráficos (LC bruta, processada, periodograma, janela espectral, dobrada) + manifesto JSON
│   ├── pipeline.py        # orquestra: baixar → limpar → detectar → vetar → relatar
│   └── cli.py             # Typer: `argos baixar`, `argos analisar`, `argos diagnostico`
├── config/argos.toml      # parâmetros padrão
├── tests/{unit,integration,scientific}/
├── docs/                  # este documento + decisões (ADRs)
└── research/              # referências e notas
```

**Fora da Fase 1:** `crossmatch.py`, `contamination.py`, `classification.py`, `scoring.py`, `db.py` (Fases 2–3).

**Princípios:**

- Cada módulo recebe e devolve objetos explícitos (dataclasses tipadas). Nenhum módulo chama outro por efeito colateral.
- Todo resultado carrega: versão do ARGOS, hash da configuração, versões das bibliotecas e IDs dos arquivos de entrada.
- Dados brutos ficam **imutáveis** em `data/raw/`, e o processamento escreve em `data/processed/`.

---

## 6. Dependências e compatibilidade com Windows

| Pacote | Função | Observação |
|---|---|---|
| Python **3.12** [DECISÃO] | — | Lightkurve 2.5.x exige ≥3.9; 3.12 tem wheels estáveis de todo o stack científico no Windows. 3.13+ só após verificar wheels |
| lightkurve | busca/download/manipulação de LCs e TPFs | versão mais recente vista: 2.6.0 (abr/2026) [A VERIFICAR `Requires-Python`] |
| astropy | `LombScargle`, `BoxLeastSquares`, tempo, unidades, FITS | |
| astroquery | MAST, Gaia, SIMBAD, VizieR, TESScut | |
| numpy, scipy, pandas, matplotlib | base numérica e gráficos | |
| typer | CLI | |
| pytest | testes | |
| tomli-w / tomllib (stdlib) | configuração TOML | `tomllib` já vem na 3.11+ |

**Adicionais apenas se justificados (não na Fase 1):** `tess-point` (descobrir setores por coordenada), PDM (implementação própria ou pacote), `uv` como gerenciador de ambiente.

**Ambiente:** `venv` + `pip`, com `requirements.lock` gerado por `pip freeze` após a instalação validada [DECISÃO; alternativa: `uv` com `uv.lock`, mais rápido e reprodutível, mas é uma ferramenta a mais].

Todas as bibliotecas acima publicam wheels para Windows x86-64. Não há dependência que exija compilador C.

---

## 7. Objetos astronômicos de referência

| Papel | Objeto | Classe | Período publicado | Fonte | Por que foi escolhido |
|---|---|---|---|---|---|
| Variável 1 | **RR Lyr** (RR Lyrae, protótipo) | RRab, pulsação radial | P ≈ 0,5668 d; varia entre 0,5655 e 0,5685 d ao longo do ciclo Blazhko; Blazhko ≈ 39,1 d | Kepler SC: Kolenberg/Szabó et al. (arXiv:1310.0543); VSX | Grande amplitude, harmônicos fortes (testa detecção de harmônicos), modulação Blazhko (testa tolerância com variação intrínseca) |
| Variável 2 | **CM Dra** | Binária eclipsante (anãs M) | P = 1,2683900573 d (±1,7×10⁻¹⁰) | Martin et al. 2023 (arXiv:2301.10858), 15+ setores TESS; Morales et al. 2009 | Eclipses quase iguais (~50%) → **LS deve achar P/2**: teste ideal da ambiguidade de período; flares → testa se a limpeza preserva eventos |
| Controle | **A selecionar por critério** [DECISÃO] | sem variabilidade conhecida | — | — | Ver abaixo |
| Exoplaneta | **WASP-18 b** (TIC 100100827 [A VERIFICAR]) | trânsito | P ≈ 0,94145 d | Hellier et al. 2009; Shporer et al. 2019 (TESS S2–S3) | Trânsito profundo (~1%), período curto → BLS deve recuperar com folga |

**Riscos dos alvos escolhidos:**

- **RR Lyr** tem T ≈ 7 mag, perto do limite de saturação. Os setores TESS em que foi observada em 2 min ainda **não foram confirmados** [A VERIFICAR: o primeiro passo da Fase 1 é `search_lightcurve("RR Lyr")`]. **Plano B:** uma RRab da amostra de Molnár et al. 2022 (ApJS 258, 8; 118 RR Lyrae nos setores 1–2), escolhida por ter período publicado e Tmag 9–11.
- **Estrela de controle:** não vou inventar um nome. Critérios propostos: Tmag 9–11; observada em ≥2 setores de 2 min; sem entrada no VSX/ASAS-SN/ZTF/ATLAS; Gaia `phot_variable_flag` ≠ VARIABLE; RUWE < 1,4; CROWDSAP > 0,95; tipo espectral F/G anã (sem pulsação δ Sct/γ Dor esperada). Selecionada e documentada no início da Fase 1. **Observação honesta:** com a precisão do TESS, quase toda estrela mostra *alguma* variabilidade (granulação, rotação). "Controle" significa "sem sinal acima do limiar de detecção configurado", não "constante".

**Expansão sugerida (Fase 1b, opcional):** uma δ Scuti (multiperiódica, períodos de horas) e uma rotacional com manchas (sinal quase periódico e evolutivo). Elas testam regimes que RR Lyr e CM Dra não cobrem.

---

## 8. Estratégia de tratamento das curvas de luz

Ordem fixa e registrada no manifesto:

1. **Leitura** do FITS original (nunca modificado). Registrar setor, câmera, CCD, cadência, autor (SPOC/QLP...), `CROWDSAP`, `FLFRCSAP`, data do download, checksum.
2. **Máscara de qualidade:** `quality_bitmask='default'` [DECISÃO]. Registrar quantos pontos foram removidos por bit.
3. **Remoção de NaN** no fluxo/tempo.
4. **Separação por setor:** cada setor é analisado isoladamente antes de qualquer costura.
5. **Normalização:** dividir pela mediana de cada setor (fluxo relativo; ppt).
6. **Outliers:** sigma-clipping **apenas para cima** com limiar alto (ex.: 5σ, robusto via MAD) e marcação. Os pontos são marcados como suspeitos, não apagados. Eclipses (para baixo) nunca são cortados. Flares (para cima) são **marcados e preservados** em uma série paralela.
7. **Detrending — duas trilhas:**
   - **Trilha A (sinais curtos, P < ~1 d):** PDCSAP + `flatten` (Savitzky-Golay) com janela ≥ 3× o maior período buscado.
   - **Trilha B (sinais longos):** SAP e PDCSAP sem `flatten`; comparação direta.
   - O detrending é **sempre opcional e registrado**; o periodograma é calculado com e sem ele.
8. **Lacunas:** não interpolar. A janela espectral é calculada a partir dos tempos reais.

**Teste de preservação de sinal (obrigatório):** injetar sinais sintéticos (senoide, eclipse em caixa, flare) em curvas reais, rodar a limpeza e medir a fração de amplitude recuperada. Critério: ≥ 90% da amplitude recuperada para períodos dentro do regime da trilha usada.

---

## 9. Estratégia de detecção e validação

### Detecção

- **Lomb-Scargle** (`astropy.timeseries.LombScargle`, `fit_mean=True`, com erros), em grade de frequências com **sobreamostragem de 10×** em relação a 1/T [DECISÃO], de f_min = 2/T até a frequência de Nyquist da cadência (ou um teto configurável).
- **Métricas extraídas:** frequência dominante, período, amplitude (do ajuste senoidal), potência, FAP (Baluev), S/N local (amplitude do pico ÷ amplitude média em uma janela de ±1 c/d após remover o pico) e N de pontos válidos e baseline.
- **Incerteza do período:** fórmula analítica de Montgomery & O'Donoghue (1999) — σ_f = √6 · σ_N / (π · √N · A · T) — e, para candidatas, bootstrap.
- **Pré-branqueamento (prewhitening)** iterativo para frequências secundárias, até S/N < limiar.
- **Harmônicos:** marcar f_i ≈ k·f_1 (k inteiro) e subharmônicos f_1/2 dentro da resolução.
- **BLS** (`astropy.timeseries.BoxLeastSquares`) somente no teste do exoplaneta e como teste de eclipse.

### Validação (vetting) mínima na Fase 1

| Teste | O que detecta | Saída |
|---|---|---|
| Consistência entre setores | sistemática específica de um setor | período por setor; dispersão |
| SAP vs. PDCSAP | sinal criado ou destruído pelo PDC | razão de amplitudes |
| Períodos instrumentais (13,7 d, 6,85 d, ~1/T, intervalos de momentum dump) | coincidência com sistemática | **indicador de suspeita** (não descarte automático) |
| Par/ímpar (eclipses) | P vs. 2P | diferença de profundidade em σ |
| Janela espectral | alias | picos da janela vs. picos do sinal |

Resultados de vetting viram **indicadores** com nível de suspeita (baixo/médio/alto) e justificativa textual. O estado principal (`status`) é derivado por regras explícitas e versionadas.

---

## 10. Critérios mensuráveis de sucesso (Fase 1)

**Tolerância de período**, aplicada por objeto e por setor:

```
|P_medido − P_publicado| ≤ max( 3·σ_P(MO99),  0,1·P²/T,  ΔP_intrínseco )
```

- `0,1·P²/T` = 10% do elemento de resolução de Rayleigh (impede tolerância irrealisticamente estreita quando σ analítico é minúsculo).
- `ΔP_intrínseco` = variação física publicada (ex.: RR Lyr, ±0,0015 d pelo Blazhko).

Exemplos numéricos (1 setor, T ≈ 27 d):

| Objeto | P (d) | 0,1·P²/T (d) | Critério esperado |
|---|---|---|---|
| RR Lyr | 0,5668 | ≈ 0,0012 | domina ΔP_intrínseco ≈ 0,0015 d |
| CM Dra | 1,26839 | ≈ 0,0060 | após resolver P vs. P/2 |
| WASP-18 b (2 setores, T ≈ 54 d) | 0,94145 | ≈ 0,0016 | BLS |

**Critérios de aceitação:**

| # | Critério | Medida |
|---|---|---|
| C1 | Pipeline obtém dados de todos os alvos | 4/4 alvos com ≥1 setor baixado e manifesto completo |
| C2 | Preservação de sinal | testes de injeção: ≥90% da amplitude recuperada |
| C3 | RR Lyr | P dentro da tolerância em todos os setores; ≥3 harmônicos identificados |
| C4 | CM Dra | LS encontra P/2; o vetting (par/ímpar + dobra) corrige para P dentro da tolerância |
| C5 | WASP-18 b | BLS recupera P dentro da tolerância; profundidade compatível com a publicada (~1%) [A VERIFICAR valor exato] |
| C6 | Controle | nenhum pico com S/N acima do limiar **e** FAP < 10⁻³; ou, se houver, documentado como granulação/rotação plausível |
| C7 | Sintéticos | recuperação de período em 100% dos casos com S/N ≥ 10, e taxa de falsos positivos ≤ 1% em ruído puro (incluindo ruído vermelho) |
| C8 | Reprodutibilidade | duas execuções com a mesma config e os mesmos FITS produzem saídas idênticas (hash) |
| C9 | Testes | 100% dos testes unitários e científicos locais passando; resultados reais anexados ao relatório |
| C10 | Documentação | limitações escritas; sua confirmação explícita |

---

## 11. Plano de testes automatizados

| Camada | Pasta | Rede? | Exemplos |
|---|---|---|---|
| Unitários | `tests/unit/` | não | senoide + ruído branco → período e σ corretos; lacunas artificiais; harmônicos; máscara de bits; outlier assimétrico não remove eclipse; detrending com janela curta **falha** de forma esperada (teste que documenta o perigo) |
| Sintéticos estatísticos | `tests/unit/` | não | curvas de ruído puro (branco e vermelho/AR(1)) → taxa de falso positivo; injeção-recuperação em grade de P × amplitude |
| Integração | `tests/integration/` | **sim** (`@pytest.mark.rede`, pulado por padrão) | busca e download no MAST; tratamento de falha de rede (deve registrar erro, nunca "sem resultado") |
| Científicos | `tests/scientific/` | não, após o primeiro download | rodam nos FITS reais em cache, com checksum verificado; comparam com períodos publicados de §7 |

Os FITS **não** entram no Git. Será versionado um `data/references/manifest.json` com IDs MAST, setores e SHA-256; um comando `argos diagnostico` re-baixa e verifica.

Regra: o relatório de fim de fase anexa a saída real do `pytest` — nada é relatado como executado sem ter sido.

---

## 12. Ordem de desenvolvimento dos arquivos

1. `pyproject.toml`, `.gitignore`, `README.md`, `git init`, ambiente virtual e lock.
2. `argos/config.py` + `config/argos.toml` — parâmetros com justificativa e referência em comentário.
3. `argos/logs.py` — logging estruturado.
4. `tests/unit/` sintéticos **primeiro** (TDD para `detect.py`).
5. `argos/detect.py` — LS, métricas, incerteza, harmônicos, BLS.
6. `argos/clean.py` + testes de injeção/preservação.
7. `argos/download.py` + testes de integração marcados.
8. `argos/vetting.py` (mínimo).
9. `argos/report.py` — gráficos e manifesto JSON.
10. `argos/pipeline.py` + `argos/cli.py` (`baixar`, `analisar`, `diagnostico`).
11. `tests/scientific/` com os quatro alvos.
12. Relatório de fim de Fase 1 (`docs/FASE1_RELATORIO.md`).

---

## 13. Armazenamento e recursos computacionais

Valores aproximados, a medir na Fase 1 [A VERIFICAR]:

| Produto | Tamanho típico por setor |
|---|---|
| LC SPOC 2 min | ~2–3 MB |
| LC 20 s | ~6× maior (~15 MB) |
| TPF 2 min (~11×11 px) | ~30–60 MB |
| Cutout TESScut de FFI (ex.: 15×15 px) | ~10–50 MB conforme cadência |

- **Fase 1:** 4 alvos × até ~20 setores (CM Dra e RR Lyr têm muitos) → LCs < 200 MB; TPFs só para alguns setores → ~1–3 GB. Muito tranquilo.
- **Fase 2 (estimativa):** 10.000 estrelas × 3 setores × ~2,5 MB ≈ 75 GB só de LCs. Isso exige disco dedicado fora do OneDrive e política de cache (manter manifestos e resultados, permitir descartar FITS re-baixáveis).
- **CPU/RAM:** LS em ~20 mil pontos com grade sobreamostrada leva de milissegundos a ~1 s; bootstrap (1.000 réplicas) leva alguns minutos por alvo, por isso só será feito para candidatas. 8 GB de RAM é suficiente. O gargalo real será **rede** (MAST), não CPU.

---

## 14. Referências

**Missão e dados**

- Ricker, G. R. et al. 2015, *JATIS* 1, 014003 — Transiting Exoplanet Survey Satellite.
- Jenkins, J. M. et al. 2016, *Proc. SPIE* 9913 — The TESS Science Processing Operations Center.
- TESS Science Data Products Description Document (SDPDD) — STScI/MAST, https://archive.stsci.edu/missions-and-data/tess
- HEASARC — TESS sector table: https://heasarc.gsfc.nasa.gov/docs/tess/sector.html
- NASA ExoPAG 32 — TESS Mission Update (EM3, Ciclo 8, orçamento): https://exoplanets.nasa.gov/internal_resources/3340/ExoPAG32-1230_Youngblood_TESS_Mission_Update.pdf
- Guide to TESS for EM planning: https://heasarc.gsfc.nasa.gov/docs/tess/docs/Guide-to-TESS-for-EM-planning.pdf
- MIT TESS Observations: https://tess.mit.edu/?p=2565
- Stassun, K. G. et al. 2019, *AJ* 158, 138 — TIC; Paegert, M. et al. 2021 — TIC v8.2.

**Gaia**

- Gaia Collaboration, Vallenari, A. et al. 2023, *A&A* 674, A1 — Gaia DR3.
- Eyer, L. et al. 2023, *A&A* 674, A13 — DR3 variability summary.
- Rimoldini, L. et al. 2023 — DR3: classificação de 12,4 milhões de fontes variáveis em 25 classes (arXiv:2211.17238).
- Gaia DR4 — conteúdo: https://www.cosmos.esa.int/web/gaia/dr4 · data release: https://www.cosmos.esa.int/web/gaia/data-release-4 · notícias 2026: https://www.cosmos.esa.int/web/gaia/news-2026 · release CNES 02/12/2026: https://cnes.fr/en/node/2995

**Catálogos de variáveis**

- Watson, C. L., Henden, A. A. & Price, A. 2006, *SASS* 25, 47 — VSX.
- AAVSO — "What do I do when I discover a new variable star?": https://aavso.org/node/74808 · Políticas VSX: https://www.aavso.org/index.php/node/83028 · Manual de submissão VSX: https://www.aavso.org/new-vsx-manual-data-submissions
- Prša, A. et al. 2022, *ApJS* 258, 16 — TESS Eclipsing Binaries (setores 1–26).
- Fetherolf, T. et al. 2023, *ApJS* — catálogo de variabilidade da missão primária TESS [A VERIFICAR volume].

**Métodos**

- Lomb, N. R. 1976, *Ap&SS* 39, 447; Scargle, J. D. 1982, *ApJ* 263, 835.
- VanderPlas, J. T. 2018, *ApJS* 236, 16 — Understanding the Lomb-Scargle Periodogram.
- Baluev, R. V. 2008, *MNRAS* 385, 1279 — FAP analítica.
- Kovács, G., Zucker, S. & Mazeh, T. 2002, *A&A* 391, 369 — BLS.
- Stellingwerf, R. F. 1978, *ApJ* 224, 953 — PDM.
- Montgomery, M. H. & O'Donoghue, D. 1999, *Delta Scuti Star Newsletter* 13, 28 — incertezas em ajustes senoidais.
- Breger, M. et al. 1993, *A&A* 271, 482 — critério S/N ≥ 4.
- Baran, A. S. & Koen, C. 2021, *Acta Astron.* — limiar de detecção para dados TESS [A VERIFICAR].

**Objetos de referência**

- RR Lyr — Kepler SC, variação de período e Blazhko: arXiv:1310.0543.
- Molnár, L. et al. 2022, *ApJS* 258, 8 — First Results on RR Lyrae Stars with TESS (DOI 10.3847/1538-4365/ac2ee2; arXiv:2109.07329).
- CM Dra — Martin, D. V. et al. 2023 (arXiv:2301.10858), TESS; estudo de variações de tempo de eclipse (arXiv:2507.17035); Morales, J. C. et al. 2009.
- WASP-18 b — Hellier, C. et al. 2009, *Nature* 460, 1098; Shporer, A. et al. 2019, *AJ* 157, 178 (arXiv:1811.06020).

**Software**

- Lightkurve Collaboration 2018, ASCL 1812.013 — https://lightkurve.github.io/lightkurve/ · PyPI: https://pypi.org/project/lightkurve
- Astropy Collaboration 2022, *ApJ* 935, 167.
- Ginsburg, A. et al. 2019, *AJ* 157, 98 — Astroquery.

**Limitações desta pesquisa:** as referências bibliográficas clássicas foram citadas de memória especializada e as marcadas com [A VERIFICAR] ainda não foram conferidas na fonte. As páginas da AAVSO encontradas são de 2017–2019, e a versão vigente do manual VSX precisa ser lida diretamente. O esquema de tabelas do Gaia DR4 e o suporte do astroquery a ele ainda não foram confirmados (lançamento de 5 dias atrás). A primeira tarefa da Fase 1 é converter todos os [A VERIFICAR] em [FATO] ou em correção.

---

## Decisões que precisam da sua aprovação

1. Python 3.12 + `venv`/`pip` com lock (vs. `uv`).
2. Alvos: RR Lyr (plano B: RRab de Molnár 2022), CM Dra, controle por critério, WASP-18 b.
3. Fase 1 sem SQLite (manifesto JSON); SQLite na Fase 2.
4. Diretório de dados fora do OneDrive (`C:\argos_data`, configurável).
5. Status `nova` → `candidata_nova`.
6. Fórmula de tolerância de §10 e critérios C1–C10.
7. Inclusão de Gaia DR4 + ASAS-SN/ZTF/ATLAS na lista obrigatória de cruzamento (Fase 3).
