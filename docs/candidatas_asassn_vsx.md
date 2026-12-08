# Candidatas do ARGOS × VSX e ASAS-SN

Consulta feita entre 07 e 08/12/2026. Só consulta: nenhum código, configuração, banco ou ambiente (`C:\argos_venv`) do ARGOS foi alterado.
As quatro estrelas continuam sendo **candidatas**. Nada aqui confirma variabilidade nova. Complementa [gaia_dr4_candidatas.md](gaia_dr4_candidatas.md) e [candidatas_multissetor.md](candidatas_multissetor.md).

## 1. Serviços

| Item | Resultado |
|---|---|
| Coordenadas | TIC v8.2 via `astroquery.mast.Catalogs.query_criteria(catalog="TIC", ID=...)` |
| VizieR CDS (`vizier.cds.unistra.fr`) | falhou: `HTTPError('404 Client Error: Not Found for url: https://vizier.cds.unistra.fr/viz-bin/votable')` |
| VizieR CfA (`vizier.cfa.harvard.edu`) | funcionou. Usado em todas as consultas abaixo |
| VSX | `B/vsx/vsx` |
| Catálogo de variáveis do ASAS-SN | O identificador `II/366/catalog` **não existe** (`RemoteServiceError: Table 'catalog' does not exist in catalog: II/366`). `find_catalogs("ASAS-SN variable")` devolve só `II/366/catv2021` (Jayasinghe+ 2018-2020, versão de 08/10/2021), que foi o usado |
| Controle | Cone de 30" na RR Lyr: o VSX devolve `RR Lyr RRAB/BL 0.566775` a 0,03" e o II/366/catv2021 devolve `ASASSN-V J192527.61+424701.9` (RR Lyr) a 3,8". As consultas funcionam e devolvem linhas quando há variável |

Consulta (astroquery): `Vizier(columns=["**","+_r"], row_limit=-1).query_region(coord, radius=63*u.arcsec, catalog=...)`. Repeti com raio de 300" para ver as variáveis conhecidas mais próximas.

Coordenadas usadas (TIC, J2000):

| TIC | RA | Dec | Tmag | V (TIC) |
|---|---|---|---|---|
| 388619448 | 300,429143 | +12,115305 | 10,56 | 11,20 |
| 231500070 | 127,286809 | −27,876469 | 9,30 | 10,61 |
| 198285961 | 193,709302 | +18,974774 | 8,93 | 10,29 |
| 388366555 | 300,237946 | +12,234142 | 10,30 | 12,01 |

## 2. Resultado: cone de 63"

**Nenhuma das quatro candidatas tem variável conhecida a até 63" no VSX nem no catálogo de variáveis do ASAS-SN.** Nenhuma delas está catalogada como variável nesses dois catálogos. Assim, não há variável conhecida nesse raio que explique o sinal como contaminação.

Isso não descarta contaminação por uma vizinha que **ninguém catalogou** como variável. O teste de pixels continua sendo o decisivo.

## 3. Variáveis conhecidas entre 63" e 300" (contexto)

Tolerância de 2% para "compatível com P, 2P ou P/2". Coloquei aqui só as que têm período ou que são brilhantes (V ou G ≲ 14,5). A lista completa está no JSON de trabalho (seção 6).

### TIC 388619448 (P = 1,48 d): 19 no VSX e 2 no ASAS-SN em 300"

| Nome | sep | Tipo | Mag | Período (d) | Relação com P |
|---|---|---|---|---|---|
| Gaia DR3 4303953024719418880 | 96,7" | ROT | G 14,86 | — | n/d |
| Gaia DR3 4303953471396089856 | 100,1" | ROT | G 16,42 | 5,5587 | nenhuma (3,76 P) |
| ZTF J200143.82+120501.3 (= ASAS-SN AP32671690) | 114,4" | EB | r 13,6 / V 13,8, amp. 0,12 a 0,13 mag | 1,1722 | nenhuma (0,79 P) |
| ASAS J200133+1206.1 (= ASAS-SN 183386) | 158,7" | MISC / L | V 10,56 a 10,66, amp. 0,1 a 0,22 mag | 24,6 (VSX) | nenhuma |
| Gaia DR3 4303960480794289920 | 176,3" | ROT | G 15,6 | 5,2529 | nenhuma |

A binária eclipsante ZTF a 114" (5,4 pixels TESS) tem período de 1,172 d, que não é compatível com 1,48 d. A irregular brilhante ASAS J200133+1206.1 (V ≈ 10,6, a 159" ≈ 7,6 pixels) é parecida em brilho com o alvo e deve ser lembrada no teste de pixels, embora seu tipo e período não combinem com um sinal coerente de 1,48 d.

### TIC 231500070 (P = 4,28 d): 14 no VSX e 3 no ASAS-SN em 300"

| Nome | sep | Tipo | Mag | Período (d) | Relação com P |
|---|---|---|---|---|---|
| Gaia DR3 5646670268013529088 | 123,4" | ROT | G 16,23 | — | n/d |
| Gaia DR3 5646669649538304896 | 180,3" | E | G 12,54 | 0,92463 | nenhuma |
| ASASSN-V J082911.27-275541.2 | 188,7" | SR | V 11,1 | 179 | nenhuma |
| ASAS J082854-2753.9 | 219,1" | MISC/ED (VSX); SR 90,7 d (ASAS-SN) | V 11,8 a 12,0 | 83,9 / 90,7 | nenhuma |
| Gaia DR3 5646672810634142592 | 242,3" | ROT | G 15,61 | 6,6098 | nenhuma (1,54 P) |
| Gaia DR3 5646671019621104256 | 206,5" | ROT | G 18,69 | 3,13981 | nenhuma |

### TIC 198285961 (P = 3,87 d)

Zero variáveis no VSX e no ASAS-SN em 300" (alta latitude galáctica, campo vazio).

### TIC 388366555 (P = 3,09 d): 12 no VSX e 1 no ASAS-SN em 300"

| Nome | sep | Tipo | Mag | Período (d) | Relação com P |
|---|---|---|---|---|---|
| **Gaia DR3 4304005663851706240** | **72,5"** | ROT | G 12,36 | **7,495** | nenhuma a 2% (2,43 P; 1,21 × 2P) |
| Gaia DR3 4304006557206901120 | 79,7" | E | G 17,8 | 11,944 | nenhuma |
| ASASSN-V J200055.72+121202.6 | 122,0" | L | V 14,5 | — | n/d |
| Gaia DR3 4304005285888189952 | 151,4" | DSCT/GDOR/SXPHE | G 11,22 | — | n/d |

A rotacional a 72,5" (3,5 pixels TESS, logo fora do cone de 63") tem G = 12,36, só cerca de 1 mag mais fraca que o alvo (G = 11,30). O período dela (7,5 d) não é compatível com P, 2P nem P/2. Mesmo assim, como a candidata já é suspeita de sistemática do PDC, essa vizinha brilhante e variável é mais um motivo para não levar o sinal a sério sem análise de pixels.

## 4. Curvas do ASAS-SN Sky Patrol: **não concluído**

- Instalei `skypatrol==0.6.21` (módulo `pyasassn`) e `pyarrow` 26.0.1 numa pasta separada do scratchpad (`pip install --target`, com `--no-deps` no skypatrol), **não** no `C:\argos_venv`, para não mudar as dependências que a outra sessão usa. O pip resolveu o pacote sem erro.
- Três execuções do script (`SkyPatrolClient()` → `cone_search(..., radius=30 arcsec, catalog='master_list')` → `query_list(..., download=True)`) não produziram nenhuma saída. Duas foram interrompidas porque a sessão local caiu antes de o resultado voltar. A terceira, em segundo plano com `python -u`, terminou com código 0 e **log vazio**, sem nenhuma linha impressa (nem a do cone). Não consegui isolar se o travamento está no import do `pyarrow` instalado via `--target`, na criação do cliente ou na rede do Sky Patrol. **Não há curvas ASAS-SN nem Lomb-Scargle neste relatório.**
- O script de análise (LS de 0,5 a 30 d com astropy, só pontos de qualidade `G`, corte de 5×MAD, mediana por câmera subtraída, potência e FAP em P, 2P e P/2, semi-amplitude ajustada em P e limite de detecção ≈ 4σ·√(2/N)) ficou pronto no scratchpad para quando o download funcionar.

**Expectativa honesta, mesmo se as curvas vierem:** o ASAS-SN tem pixel de cerca de 8" e ruído típico de 10 a 20 mmag em V de 10 a 12. Com N de cerca de 1000 a 3000 pontos, a semi-amplitude mínima detectável fica perto de 1 a 2 mmag no melhor caso. As amplitudes TESS são de 0,4 ppt (TIC 388619448), cerca de 1,8 ppt (TIC 231500070, só em S61), cerca de 2,5 ppt (TIC 198285961) e cerca de 2 ppt (TIC 388366555). Isso dá ≈ 0,4 a 2,7 mmag, **no limite ou abaixo do que o ASAS-SN detecta**. Além disso, TIC 198285961 e TIC 231500070 (V ≈ 10,3 a 10,6) estão perto da saturação do ASAS-SN em V. Uma não-detecção no ASAS-SN **não descartaria** nenhuma das quatro. Para TIC 388619448 (0,4 mmag) o ASAS-SN é inútil.

## 5. Conclusão por candidata

| Candidata | VSX 63" | ASAS-SN 63" | Variável conhecida próxima com período compatível? | Sky Patrol |
|---|---|---|---|---|
| TIC 388619448 (1,48 d) | nenhuma | nenhuma | não (EB a 114" com 1,172 d; irregular brilhante a 159") | não obtido; amplitude (0,4 mmag) indetectável lá |
| TIC 231500070 (4,28 d) | nenhuma | nenhuma | não | não obtido; no limite de detecção |
| TIC 198285961 (3,87 d) | nenhuma | nenhuma | nenhuma variável em 300" | não obtido; no limite e perto da saturação |
| TIC 388366555 (3,09 d) | nenhuma | nenhuma | não; mas há uma ROT de G 12,4 (7,5 d) a 72,5" | não obtido |

Resumo: os catálogos de variáveis não explicam nenhum dos quatro sinais como contaminação por variável conhecida. Isso **elimina uma explicação trivial**, mas não confirma nada. Todas continuam candidatas não verificadas, e o teste decisivo segue sendo a análise de pixels (centroide e diferença de imagem), sobretudo de TIC 388619448 (S54, S81) e TIC 231500070 (S61, S08).

## 6. Arquivos de trabalho

Temporários, fora do repositório: `C:\Users\alang\AppData\Local\Temp\claude\s\401506665187\scratchpad\asassn\` (`vsx.json` com todas as linhas devolvidas, os scripts `vsx*.py`, `sp.py` e `ls.py`, e a pasta `lib\` com skypatrol e pyarrow).
