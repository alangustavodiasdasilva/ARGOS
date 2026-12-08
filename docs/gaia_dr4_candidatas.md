# Gaia DR4 × candidatas do ARGOS

Consulta feita em 07/12/2026. Só consulta: nenhum código, configuração ou banco do ARGOS foi alterado.
As quatro estrelas continuam sendo **candidatas**. Nada aqui confirma variabilidade nova.

## 1. Serviço e tabelas

| Item | Valor |
|---|---|
| Endpoint TAP | `https://gea.esac.esa.int/tap-server/tap` (ESA Gaia Archive), schema `gaiadr4` com 120 tabelas |
| Gaia@AIP | `https://gaia.aip.de/tap` falhou: `DALServiceError 405 Client Error: Method Not Allowed for url: https://gaia.aip.de/tap/sync`. Não usei |
| Fotometria por época | DataLink do ESA (`astroquery.gaia.Gaia.load_data`, `data_release='Gaia DR4'`, `retrieval_type='EPOCH_PHOTOMETRY'`, `data_structure='DATAMODEL_STANDARD'`). Com `'INDIVIDUAL'` o servidor responde HTTP 500: *"The 'INDIVIDUAL' data structure has been deprecated - use 'DATAMODEL_STANDARD' instead"* |
| Tabelas usadas | `gaia_source`, `dr3_neighbourhood` (e `gaiadr3.dr2_neighbourhood`), `vari_summary`, `vari_classifier_result`, `vari_classifier_feature`, `vari_gvd_classifier_feature`, `vari_rotation_modulation`, `vari_eclipsing_binary`, `vari_short_timescale` |
| Outras tabelas `vari_*` | Verificadas pelas flags `in_vari_*` de `vari_summary` (rrlyrae, cepheid, long_period_variable, planetary_transit, pms_oscillator, compact_companion, yso, flaring_star, agn, microlensing, unsupervised). Nenhum alvo aparece em nenhuma delas |

Listei as colunas de cada tabela em `TAP_SCHEMA.columns` antes de montar as consultas.

## 2. Consultas ADQL

**TIC v8.2 (astroquery.mast, `catalog="TIC"`)**: RA/Dec, Tmag, GAIA (DR2) e GAIAmag.

**Ponte DR2 → DR3 → DR4**
```sql
SELECT dr2_source_id, dr3_source_id, angular_distance, magnitude_difference
FROM gaiadr3.dr2_neighbourhood
WHERE dr2_source_id IN (5646670336733043456,4303953437047476480,4304005732571109888,3941170709318157440);

SELECT source_id, dr3_source_id, angular_distance, magnitude_difference, probable_match, proper_motion_propagation
FROM gaiadr4.dr3_neighbourhood
WHERE dr3_source_id IN (5646670336733043456,4303953437047476480,4304005732571109888,3941170709318157440);
```
Resultado: nos quatro casos o `source_id` é o mesmo em DR2, DR3 e DR4, com `probable_match = True`, separação de 0,16 a 0,26 mas e ΔG de 0,013 a 0,025 mag.

**Cone de 63" (3 pixels TESS)**, um por alvo (exemplo do TIC 198285961):
```sql
SELECT g.source_id, g.ra, g.dec, g.ref_epoch, g.phot_g_mean_mag, g.bp_rp, g.pmra, g.pmdec, g.ruwe,
       g.phot_variable_flag, g.phot_variable_best_class, g.phot_variable_score,
       DISTANCE(POINT(g.ra,g.dec), POINT(193.70930233839,18.9747744108227))*3600 AS sep_arcsec
FROM gaiadr4.gaia_source AS g
WHERE 1=CONTAINS(POINT(g.ra,g.dec), CIRCLE(193.70930233839,18.9747744108227,0.0175))
ORDER BY sep_arcsec
```
Vizinhas consideradas: G ≤ G_alvo + 4,0 dentro de 63". Os IDs abaixo (`<ids>`) são o alvo mais essas vizinhas (9 fontes no total).

**Tabelas de variabilidade**
```sql
SELECT source_id, num_selected_g_fov, time_duration_g_fov, std_dev_mag_g_fov, range_mag_g_fov,
       in_vari_classifier_result, in_vari_classifier_feature, in_vari_rotation_modulation,
       in_vari_eclipsing_binary, in_vari_short_timescale, in_vari_rrlyrae, in_vari_cepheid,
       in_vari_long_period_variable, in_vari_planetary_transit, in_vari_pms_oscillator,
       in_vari_compact_companion, in_vari_yso, in_vari_flaring_star, in_vari_agn,
       in_vari_microlensing, in_vari_unsupervised, in_vari_gvd_classifier_feature
FROM gaiadr4.vari_summary WHERE source_id IN (<ids>);

SELECT source_id, classifier_name, classifier_best_class_name, classifier_best_class_prob, used_in_training
FROM gaiadr4.vari_classifier_result WHERE source_id IN (<ids>);

SELECT source_id, best_rotation_period, best_rotation_period_error, best_rotation_period_fap, num_valid_segments
FROM gaiadr4.vari_rotation_modulation WHERE source_id IN (<ids>);

SELECT source_id, frequency, frequency_error, model_type, sample_classification, g_median, derived_primary_ecl_depth
FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN (<ids>);

SELECT source_id, frequency, amplitude_estimate, number_of_fov_transits
FROM gaiadr4.vari_short_timescale WHERE source_id IN (<ids>);

SELECT source_id, ls_frequency, ls_frequency_fap_log10_g_fov, ls_frequency_ls_power_g_fov,
       hybrid_frequency, model_frequency, model_half_frequency
FROM gaiadr4.vari_classifier_feature WHERE source_id IN (<ids>);

SELECT source_id, gvd_probability, reduced_chi_squared_mag_g_fov_pval, stetson_mag_g_fov_pval,
       iqr_mag_g_fov_pval, abbe_mag_g_fov_left_pval, abbe_folded_mag_g_fov, log_std_dev_mag_g_fov, is_primary
FROM gaiadr4.vari_gvd_classifier_feature WHERE source_id IN (<ids>);
```

## 3. Resultado geral

- **Nenhum dos quatro alvos tem classe, probabilidade de classe nem período no Gaia DR4.** Nenhum está em `vari_classifier_result`, `vari_classifier_feature`, `vari_rotation_modulation`, `vari_eclipsing_binary`, `vari_short_timescale` ou em qualquer outra tabela `vari_*` com período.
- Três alvos estão só em `vari_summary` e `vari_gvd_classifier_feature` (o filtro geral de variabilidade, GVD) com `phot_variable_flag = POSSIBLE`. O quarto (TIC 388619448) é `NON_VARIABLE` e nem entra em `vari_summary`.
- Por isso **não há período DR4 para comparar** com P, 2P e P/2 nos alvos. A comparação abaixo usa só o Lomb-Scargle que rodei na fotometria por época (seção 5).
- Vizinhas com G ≤ G_alvo+4 classificadas ou com período: só duas, ambas com períodos de rotação longos (32,9 d e 40,9 d). Nenhum período de vizinha fica a 1% de P, 2P ou P/2.

## 4. Por candidata

Tolerância de 1% para "relação com P".

### TIC 198285961 (P_ARGOS = 3,87 d; Tmag 8,93)

| source_id DR4 | G | flag / GVD prob | classe | prob. | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 3941170709318157440 (sep 0,26") | 9,783 | POSSIBLE / 0,058 | nenhuma (fora de `vari_classifier_result`) | n/d | nenhum | n/d |

- vari_summary: 103 trânsitos G-FoV em 1957,7 d, desvio-padrão 3,9 mmag, amplitude total (range) 22,6 mmag.
- Vizinhas com G ≤ 13,78 em 63": **nenhuma**. As 4 fontes no cone têm G de 19,3 a 21,1. A única `VARIABLE` (G = 21,06 a 39,5") tem classe GALAXY no `phot_variable_best_class`.
- O "2P = 7,6 d" que o Gaia antigo teria "confirmado" **não aparece no DR4** como período catalogado.

### TIC 231500070 (P_ARGOS = 4,28 d; Tmag 9,30)

| source_id DR4 | G | flag / GVD prob | classe | prob. | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 5646670336733043456 (sep 0,05") | 10,193 | POSSIBLE / 0,054 | nenhuma | n/d | nenhum | n/d |

- vari_summary: 227 trânsitos em 1900,9 d, desvio-padrão 3,8 mmag, range 21,7 mmag.
- Vizinhas com G ≤ 14,19:

| source_id | sep | G | flag | classe (best_class) | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 5646670164934336384 | 61,9" | 13,989 | VARIABLE (score 0,0003) | SOLARLIKE | rotação 32,86 ± 2,00 d (FAP 0,0054, 2 segmentos) | nenhuma (7,7 P) |

- Há também uma fonte fraca, 5646670336733257472 (G = 18,56, a 2,6", `VARIABLE`, classe S, score 0,95). É 8,4 mag mais fraca que o alvo: não explica a amplitude vista pelo TESS, mas fica registrada.

### TIC 388366555 (P_ARGOS = 3,09 d; Tmag 10,30)

| source_id DR4 | G | flag / GVD prob | classe | prob. | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 4304005732571109888 (sep 0,13") | 11,297 | POSSIBLE / 0,405 | nenhuma | n/d | nenhum | n/d |

- vari_summary: 99 trânsitos em 1828,0 d, desvio-padrão 5,6 mmag, range 26,7 mmag. Entre os quatro alvos, este tem o maior escore GVD (0,41) e a menor p-valor de χ² reduzido (0,0021).
- Vizinhas com G ≤ 15,30:

| source_id | sep | G | flag | classe | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 4304005526412677760 | 51,5" | 13,542 | POSSIBLE (0,46) | nenhuma | nenhum | n/d |

- O ARGOS conta 6 vizinhas "capazes". No DR4, com o corte G ≤ G_alvo+4 em 63", só sobra 1. O critério do ARGOS (Tmag, raio, amplitude exigida) é outro: a diferença não é uma contradição, mas convém revisar.

### TIC 388619448 (P_ARGOS = 1,48 d; Tmag 10,56)

| source_id DR4 | G | flag / GVD prob | classe | prob. | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 4303953437047476480 (sep 0,07") | 10,908 | NON_VARIABLE / 0,0009 | nenhuma (fora de `vari_summary`) | n/d | nenhum | n/d |

- Vizinhas com G ≤ 14,91:

| source_id | sep | G | flag | classe | período DR4 | relação com P |
|---|---|---|---|---|---|---|
| 4303953540115583360 | 49,4" | 13,880 | VARIABLE (0,979) | `phot_variable_best_class` SOLARLIKE; classificador Ovr sem best class (prob_other 0,827, prob_solarlike 0,082) | rotação 40,94 ± 0,002 d (FAP 2,5e-11, 1 segmento); LS 11,866 c/d = 0,0843 d (log10 FAP = −0,97, não significativo) | nenhuma (27,7 P) |
| 4303953437047471232 | 40,9" | 14,307 | NON_VARIABLE | nenhuma | nenhum | n/d |
| 4303953364020800768 | 54,6" | 14,180 | NON_VARIABLE | nenhuma | nenhum | n/d |

- O ARGOS conta 16 vizinhas "capazes". No DR4 há 3 com G ≤ G_alvo+4 em 63". Mesma ressalva de critério do caso acima.

## 5. Fotometria por época DR4 + Lomb-Scargle

Método: G por trânsito (`g_obs_time`, `g_mag`, erro = 1,0857·`g_flux_error`/`g_flux`). Removi NaN e pontos a mais de 5×MAD da mediana. Não filtrei pelas flags de processamento porque não verifiquei o significado dos bits. LS do astropy ponderado pelos erros, de 0,1 a 30 d (400 mil frequências). FAP pelo método padrão do astropy (Baluev). Em "valor em P/2P/P/2" anoto a potência máxima dentro de ±1% de cada período.

| Alvo | N | base (d) | σ (mmag) / erro mediano (mmag) | pico 0,1–30 d (pot., FAP) | P: Pmax, pot., FAP | 2P: Pmax, pot., FAP | P/2: Pmax, pot., FAP |
|---|---|---|---|---|---|---|---|
| TIC 198285961 | 110 | 1958 | 4,3 / 0,68 | 9,097 d (0,434; 9e-9) | 3,886 d; 0,224; 0,11 | 7,695 d; 0,139; ~1 | 1,949 d; 0,282; 0,0021 |
| TIC 231500070 | 234 | 1901 | 3,9 / 0,63 | 29,15 d (0,410; 6e-22) | 4,290 d; 0,142; 0,0019 | 8,639 d; 0,150; 0,0007 | 2,120 d; 0,092; 0,64 |
| TIC 388366555 | 105 | 1828 | 5,5 / 0,69 | 4,722 d (0,400; 6e-7) | 3,078 d; 0,137; ~1 | 6,121 d; 0,228; 0,14 | 1,556 d; 0,163; ~1 |
| TIC 388619448 | 93 | 1828 | 1,5 / 0,55 | 0,1417 d (0,240; 0,26) | 1,467 d; 0,194; 0,97 | 2,960 d; 0,084; 1 | 0,743 d; 0,142; 1 |

Os cinco maiores picos de cada alvo:
- TIC 198285961: 9,10, 8,22, 19,81, 7,00, 25,32 d
- TIC 231500070: 29,15, 21,74, 27,51, 17,52, 13,85 d. O pico da janela espectral fica em 26,8 d
- TIC 388366555: 4,72, 5,17, 5,32, 3,84, 30,0 d
- TIC 388619448: 0,142, 0,112, 0,114, 0,301, 0,112 d (nenhum significativo)

Vizinhas (mesmo método):
- TIC 231500070 → 5646670164934336384: pico 19,84 d (FAP 0,004). Em P = 4,28 d, FAP ~1.
- TIC 388366555 → 4304005526412677760: pico 2,42 d (FAP 5e-5). Em 2P (6,12 d) a FAP é 2,6e-4; em P, ~1.
- TIC 388619448 → 4303953540115583360: pico 7,19 d (FAP 0,32). 4303953437047471232: pico 0,1006 d (FAP 0,003). 4303953364020800768: pico 0,368 d (FAP 0,59). Em P = 1,48 d, FAP ~1 nas três.

### Como ler esses números (cautela)

- O espalhamento das séries (σ de 1,5 a 5,5 mmag) é **3 a 8 vezes o erro formal**. Isso é típico de estrelas brilhantes (G de 10 a 11) no Gaia, por excesso de ruído de calibração. Com erros subestimados, as FAPs de Baluev saem **otimistas demais**. Nenhuma FAP acima deve ser lida como detecção.
- A amostragem do Gaia (cerca de 100 a 230 pontos em 5 anos, com padrões de varredura) gera aliases fortes. Os picos mais altos de TIC 231500070 (29 d) e de TIC 198285961 (9 a 25 d) ficam na região da janela espectral (pico da janela entre 20 e 27 d) e são suspeitos.
- **Alinhamentos com o ARGOS** (fracos, não confirmatórios):
  - TIC 198285961: há potência local em 3,886 d (P, FAP 0,11) e em 1,949 d (P/2, FAP 0,002), mas o pico global está em 9,10 d. A 7,6 d (2P) não há nada notável (FAP ~1). Isso **não sustenta** a "confirmação" antiga de 2P.
  - TIC 231500070: existe um pico local em 4,290 d (P; potência 0,14; FAP nominal 0,002), mas ele é bem menor que os picos de longo período. É indício fraco, que precisa de outro instrumento (ZTF, ASAS-SN) ou de mais setores TESS.
  - TIC 388366555: nada em P. O pico global (4,72 d) não tem relação de 1% com P, 2P nem P/2. A vizinha brilhante a 51" tem potência em 6,12 d ≈ 2P (1,98 P), coincidência que convém checar como possível contaminação, sem tirar conclusão.
  - TIC 388619448: série plana (σ = 1,5 mmag), sem potência significativa em lugar nenhum. No DR4 a estrela é NON_VARIABLE.

## 6. Arquivos de trabalho

Os JSON das consultas e as séries por época em VOTable ficaram no scratchpad da sessão, fora do repositório: `C:\Users\alang\AppData\Local\Temp\claude\s\502080095884\scratchpad\dr4\`. Esse diretório é temporário.
