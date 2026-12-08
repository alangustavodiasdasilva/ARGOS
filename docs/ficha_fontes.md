# Ficha física e química: fontes e o que foi conferido

Levantamento feito em 2026-12-07 com consultas reais (estrelas de teste: TIC 388368479, CM Dra,
AB Dor, Arcturus). Aqui fica só o que o código de `argos/ficha.py` usa e o que foi aprendido
errando. Tudo que não foi conferido por consulta está marcado como **não verificado**.

## Identificação da estrela no Gaia DR4

- Serviço: ESA Gaia Archive (TAP), schema `gaiadr4`. Época de referência do DR4: 2017,5 (DR3: 2016,0).
- Um cone simples na posição do TIC pega a estrela errada:
  - CM Dra anda 1,6″/ano. A 2,3″ da posição J2000 há outra fonte, de G = 20,2; a CM Dra está a 28″.
    Com cone de 60″ e cada fonte levada de volta à época 2000, a separação cai para 0,02″.
  - No DR4, `gaia_source.parallax/pmra/pmdec/ruwe` vêm vazios para estrelas com solução de estrela
    não única (TIC 388368479, G = 11,46). A astrometria está em `gaiadr4.nss_acceleration_astro` e em
    `gaiadr4.all_source_astrometry`. Exigir movimento próprio não nulo devolvia a vizinha de G = 17.
- `COALESCE` não existe no ADQL do arquivo (HTTP 400): a propagação é feita no cliente.
- `source_id` tem 19 dígitos: lido como texto, nunca como número de ponto flutuante.

## Tabelas do Gaia DR4 usadas

| Tabela | Para quê |
|---|---|
| `gaia_source` | posição, brilho, cor, velocidade radial, RUWE, resumo de extinção |
| `all_source_flags` | `non_single_star` (bits: 1 astrométrica, 2 espectroscópica, 4 eclipsante) |
| `nss_acceleration_astro`, `all_source_astrometry` | astrometria quando o `gaia_source` vem vazio |
| `nss_two_body_orbit`, `nss_masses` | órbita e massas de binárias |
| `ap_xp` | parâmetros pelos espectros BP/RP (GSP-Phot, FLAME), extinção, H-alfa |
| `ap_rvs` | parâmetros e metalicidade pelo espectro RVS (GSP-Spec) |
| `ap_chem` | abundâncias por elemento |
| `ap_emission` | classe de linhas de emissão e índice de atividade (Ca II) |
| `dr3_neighbourhood` | ponte para o identificador do DR3 |
| `external.gaiaedr3_distance` | distâncias de Bailer-Jones et al. 2021 |

Não existe `gaiadr4.astrophysical_parameters`: no DR4 ela foi dividida nas tabelas `ap_*`.
`SELECT *` em `nss_two_body_orbit` devolve um campo de texto que o leitor de VOTable recusa
("Invalid size specifier '50x'"); o código pede só as colunas que usa.

## Armadilhas que viraram regra no código

- **Abundância calibrada sem medida.** `X_gspspec_calib` vem preenchida mesmo quando `X_gspspec`
  é nula. Contando pela calibrada, o cálcio "existiria" em 35% das estrelas; de fato existe em 16%.
  Só entra elemento com valor não calibrado.
- **Medida com uma linha só.** [N/Fe] da TIC 388368479: +0,56 no DR3 e −0,09 no DR4. Marcada "frágil".
- **Calibrado × não calibrado divergem.** Mesma estrela: [M/H] +0,32 e +0,06; o LAMOST dá +0,21.
  A ficha mostra as fontes lado a lado; a faixa entre elas é a incerteza honesta.
- **Massa, raio e idade supõem estrela isolada.** Para a CM Dra o FLAME dá 0,33 M☉ para um par de
  0,27 e 0,25 M☉. Havendo indício de binária a ficha avisa.
- **RUWE sozinho não basta.** CM Dra: 1,42 no DR3 e 1,03 no DR4, sendo binária nos dois.
- **Mapa de poeira 2D (SFD) não corrige estrela próxima.** TIC 388368479, a 670 pc: SFD dá
  E(B−V) = 0,16 a 0,19; até a estrela são 0,06 a 0,07. Entra só como limite superior.
- **eROSITA DR1 cobre metade do céu** (longitude galáctica de 179,9° a 359,9°, segundo a descrição
  do catálogo). Fora dela a ficha diz "sem cobertura", não "sem detecção".

## Cobertura medida da parte química (estrelas de RP 7 a 13,5; amostra de 50.000 no Gaia, 1.000 nos demais)

| Fonte | Cobertura | O que dá |
|---|---|---|
| Gaia DR4 `ap_rvs` | 97% | [M/H] e [α/Fe], céu inteiro |
| Gaia DR4 `ap_chem` | 16% (70% se RP < 11; ~0% se RP > 12) | até 21 elementos |
| LAMOST DR11 (`V/162/dr11sl`) | 12% (25% no norte) | [Fe/H] |
| GALAH DR4 (`J/other/PASA/42.51/allstar`) | 3% (sul) | ~30 elementos e lítio |
| APOGEE DR17 (`III/286/catalog`) | 2% | 20 elementos |

Estrelas muito brilhantes não estão no Gaia (Arcturus: cone de 30″ vazio); APOGEE e GALAH têm.

## Não verificado (não usado no código por isso)

- Conversão de taxa de contagem do ROSAT para fluxo: a ficha mostra só a taxa.
- Bordas da faixa de instabilidade no diagrama HR.
- Cores fotosféricas do WISE para dizer "excesso no infravermelho"; pontos zero de fluxo para a
  distribuição espectral de energia. Por isso a ficha ainda não tem fotometria multibanda.
- Significado dos novos valores de `flags_flame` no DR4 e da 59ª posição de `flags_gspspec`. Só as
  posições 1 a 13 (qualidade dos parâmetros globais) são usadas.
- Mapas de poeira 3D: Bayestar e Stilism não responderam em 2026-12-07.
