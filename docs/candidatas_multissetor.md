# Candidatas do ARGOS: teste do período em outros setores TESS, em outros pipelines e no ZTF

Consulta feita em 07/12/2026. Só leitura: nenhum código, configuração ou banco do ARGOS foi alterado. Os downloads do lightkurve ficaram em `C:\argos_data\lk_cache_consulta`.
Continua valendo a regra: são **candidatas**, não descobertas. Este documento complementa [gaia_dr4_candidatas.md](gaia_dr4_candidatas.md).

## Método

- `lightkurve.search_lightcurve("TIC n")`: baixei todos os produtos publicados no MAST, de qualquer autor (SPOC, TESS-SPOC, QLP, GSFC-ELEANOR-LITE, TGLC, T16), com `quality_bitmask='default'`.
- Usei o fluxo padrão de cada produto: `pdcsap_flux` no SPOC e TESS-SPOC, `sap_flux` no QLP, `corr_flux` no eleanor e `cal_psf_flux` no TGLC. Normalizei e cortei pontos a mais de 6×MAD.
- Lomb-Scargle (astropy) de 0,1 d até metade da duração do setor (cerca de 12 a 14 d).
- Anoto: o pico global, os 3 maiores picos distintos, a potência máxima dentro de ±1% de P, 2P e P/2, e a semi-amplitude de um seno ajustado em P.
- **Resolução.** Com um setor de cerca de 25 d, a resolução em período é δP ≈ P²/T: 0,6 d em P = 3,9 d e 0,09 d em P = 1,5 d. A janela de ±1% é bem mais estreita que o pico. Por isso "bater a 1%" num único setor diz pouco: o que importa é o pico aparecer, e se ele se repete em setores e pipelines independentes.
- Não calculei FAP para o TESS. Com ruído vermelho e sistemáticas de 13,7 d, a FAP analítica não tem sentido. Uso a posição do pico no ranking.
- Ressalva: produtos diferentes do **mesmo setor** usam os mesmos pixels. Eles testam o pipeline, não o céu. Só setores diferentes são observações independentes.

## Resultados

Formato das colunas P, 2P e P/2: período do máximo local (d) / potência.

### TIC 198285961 (P_ARGOS = 3,87 d). Só existe o setor 23.

| Produto | Pico global | Top 3 (d) | P | 2P | P/2 | A(P) ppt |
|---|---|---|---|---|---|---|
| S23 SPOC 120 s | 3,938 d (0,586) | 3,94, 5,23, 11,5 | 3,908 / 0,581 | 7,815 / 0,003 | 1,916 / 0,014 | 2,62 |
| S23 TESS-SPOC 1800 s | 3,956 d (0,630) | 3,96, 5,33, 2,62 | 3,909 / 0,618 | 7,664 / 0,017 | 1,916 / 0,026 | 2,47 |
| S23 QLP 1800 s | 5,349 d (0,337) | 5,35, 13,0, 3,98 | 3,908 / 0,128 | 7,664 / 0,156 | 1,954 / 0,007 | 2,03 |

Leitura: o sinal de cerca de 3,9 d é o pico dominante no PDCSAP do SPOC e do TESS-SPOC, e fica em 3º lugar no QLP (SAP). É o mesmo setor, então o sinal **não está confirmado em outra época**. Não há potência em 2P (7,6 d) em nenhum produto, e o Gaia DR4 também não mostra nada lá. Não há dados ZTF a 1,4" (a estrela é brilhante demais para o ZTF de qualquer forma).

### TIC 231500070 (P_ARGOS = 4,28 d). Setores 8, 34, 35, 61 e 88.

| Produto | Pico global | Top 3 (d) | P | 2P | P/2 | A(P) ppt |
|---|---|---|---|---|---|---|
| S61 TESS-SPOC 200 s | 4,216 d (0,540) | 4,22, 3,30, 6,91 | 4,238 / 0,538 | 8,478 / 0,001 | 2,161 / 0,002 | 1,89 |
| S61 QLP 200 s | 4,323 d (0,303) | 4,32, 12,7, 6,99 | 4,322 / 0,303 | 8,478 / 0,009 | 2,137 / 0,009 | 1,73 |
| S08 QLP 1800 s | 11,84 d (0,348) | 11,8, **4,31**, 2,58 | 4,308 / 0,168 | 8,643 / 0,013 | 2,161 / 0,012 | 0,69 |
| S08 GSFC-ELEANOR-LITE | 3,240 d (0,192) | 3,24, 2,36, 1,69 | 4,322 / 0,077 | 8,643 / 0,027 | 2,161 / 0,032 | 0,40 |
| S08 TGLC | 1,584 d (0,038) | 1,58, 1,17, 0,94 | 4,238 / 0,021 | 8,475 / 0,007 | 2,137 / 0,022 | 0,27 |
| S08 T16 | erro: `LightkurveError: Error in reading Data product ... hlsp_t16_tess_ffi_s0008-cam2-ccd1-05646670336733043456_tess_v01_llc.fits of type generic` | | | | | |
| S34 QLP 600 s | 3,747 d (0,246) | 3,75, 4,82, 2,12 | 4,322 / 0,090 | 8,644 / 0,057 | 2,124 / 0,086 | 0,53 |
| S35 QLP 600 s | 9,038 d (0,190) | 9,04, 3,81, 4,93 | 4,237 / 0,009 | 8,642 / 0,184 | 2,119 / 0,008 | 0,17 |
| S88 QLP 200 s | 4,789 d (0,301) | 4,79, 10,2, 3,80 | 4,322 / 0,117 | 8,643 / 0,085 | 2,155 / 0,010 | 0,93 |

Leitura:
- Em S61 o sinal é forte nos dois pipelines, com A ≈ 1,8 ppt.
- Em S08 aparece fraco, só no QLP, em 2º lugar com A ≈ 0,7 ppt. O eleanor e o TGLC do mesmo setor não veem o sinal.
- Em S34, S35 e S88 não é o pico, e a amplitude em P cai para 0,2 a 0,9 ppt. Em S34 e S88 aparecem picos de 3,7 a 4,8 d, a uma resolução (cerca de 0,7 d) de P, mas não coincidentes.
- Um sinal de período parecido, com amplitude e fase mudando de um setor para outro, combina com modulação por manchas (rotação) evoluindo, **mas também** com sistemática ou contaminação. Isso não está decidido.
- ZTF: nada a 1,4" (declinação −27,9° e G = 10,2, saturada).

### TIC 388366555 (P_ARGOS = 3,09 d). Setores 54 e 81.

| Produto | Pico global | Top 3 (d) | P | 2P | P/2 | A(P) ppt |
|---|---|---|---|---|---|---|
| S81 TESS-SPOC 200 s | 3,090 d (0,377) | 3,09, 3,74, 2,63 | 3,090 / 0,377 | 6,119 / 0,043 | 1,560 / 0,002 | 2,11 |
| S81 QLP 200 s | 13,31 d (0,317) | 13,3, 3,58, 6,68 | 3,071 / 0,072 | 6,241 / 0,065 | 1,541 / 0,005 | 1,82 |
| S54 QLP 600 s | 11,78 d (0,213) | 11,8, 2,89, 7,04 | 3,060 / 0,044 | 6,241 / 0,059 | 1,560 / 0,006 | 0,59 |

ZTF (IRSA, zg, `catflags = 0`):

| oid | N | g mediana | σ / erro mediano | Pico global | P | 2P | P/2 |
|---|---|---|---|---|---|---|---|
| 541110400023709 | 479 | 12,79 | 19 / 11 mmag | 0,4986 d (FAP 9e-6, alias de 1 dia) | 3,081 / 0,022 (FAP 1) | 6,230 / 0,020 | 1,553 / 0,018 |
| 1587101300010849 | 50 | 12,78 | 22 / 11 mmag | 0,143 d (FAP 0,08) | 3,083 / 0,233 (FAP 1) | 6,169 / 0,100 | 1,546 / 0,224 |

Leitura:
- O 3,09 d é o pico só no PDCSAP do TESS-SPOC de S81. No QLP do **mesmo setor**, com os mesmos pixels, não aparece entre os 3 maiores picos.
- Em S54 também não aparece.
- Divergência entre PDCSAP e SAP no mesmo setor é sinal clássico de sistemática do PDC ou de diferença de abertura/contaminação. **Hoje é a candidata mais fraca das quatro.**
- O ZTF não ajuda. A estrela está perto da saturação em g, e o ruído (cerca de 19 mmag) é muito maior que a amplitude TESS (cerca de 2 mmag). Uma não-detecção ali não diz nada.

### TIC 388619448 (P_ARGOS = 1,48 d). Setores 54 e 81.

| Produto | Pico global | Top 3 (d) | P | 2P | P/2 | A(P) ppt |
|---|---|---|---|---|---|---|
| S54 TESS-SPOC 600 s | 1,4785 d (0,102) | **1,478**, 1,615, 1,363 | 1,478 / 0,102 | 2,931 / 0,008 | 0,734 / 0,007 | 0,37 |
| S54 QLP 600 s | 13,11 d (0,257) | 13,1, **1,480**, 6,01 | 1,480 / 0,049 | 2,931 / 0,011 | 0,733 / 0,003 | 0,46 |
| S81 QLP 200 s | 13,31 d (0,077) | 13,3, 7,60, **1,469** | 1,469 / 0,011 | 2,977 / 0,007 | 0,742 / 0,000 | 0,31 |

Leitura:
- O 1,48 d aparece entre os 3 maiores picos nos três produtos, incluindo o **outro setor (S81)**, sempre com amplitude parecida (0,3 a 0,46 ppt). Os picos de 13 d no QLP estão na escala da órbita do TESS (13,7 d) e são sistemática típica.
- Esta é a única candidata em que o mesmo período reaparece em duas épocas independentes.
- A amplitude é muito pequena: cerca de 0,4 ppt ≈ 0,4 mmag. Isso explica o Gaia DR4 marcar a estrela como NON_VARIABLE (σ Gaia de 1,5 mmag).
- Ressalva forte: com 16 vizinhas "capazes" (critério do ARGOS) num campo denso perto do plano galáctico, um sinal de 0,4 ppt pode vir de uma vizinha contaminando a abertura. O teste decisivo é a análise de pixels (centroide e diferença de imagem) nos dois setores. Não fiz esse teste aqui.

## Resumo

| Candidata | Repete em outra época? | Repete em outro pipeline do mesmo setor? | Situação |
|---|---|---|---|
| TIC 198285961 | não há outra época | sim (SPOC, TESS-SPOC; QLP em 3º) | sinal real nos pixels de S23, sem confirmação temporal; 2P = 7,6 d descartado como período |
| TIC 231500070 | parcial (S08 fraco; ausente ou fraco em S34, S35, S88) | sim em S61 | período compatível em 2 de 5 setores; amplitude variável |
| TIC 388366555 | não (S54) | **não** (QLP de S81 não vê) | provável sistemática do PDCSAP; a mais fraca |
| TIC 388619448 | **sim** (S54 e S81, top 3) | sim (QLP de S54) | a mais consistente, mas com amplitude de 0,4 ppt e risco alto de contaminação |

Próximo passo sugerido, sem executar e esperando decisão: análise de pixels (centroide e diferença de imagem) de TIC 388619448 em S54 e S81, e de TIC 231500070 em S61 e S08. O módulo `argos/pixels.py` já está sendo escrito por outra sessão na pasta.
