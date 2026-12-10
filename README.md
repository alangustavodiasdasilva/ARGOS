# ARGOS

Sistema autônomo de busca de estrelas variáveis ainda não catalogadas, a partir de dados públicos do satélite TESS.

> *Detectar é apenas o começo. Demonstrar é o objetivo.*

**🔭 Explore o painel online: <https://alangustavodiasdasilva.github.io/ARGOS/>** — o céu, as estrelas já analisadas e o relatório de cada uma, direto no navegador, sem instalar nada.

**Estado em 7 de dezembro de 2026: protótipo em validação.** O método recupera os períodos publicados de seis estrelas de referência. A varredura do céu mal começou (algumas dezenas de estrelas) e **não há nenhuma descoberta**. Este repositório está sendo aberto para revisão crítica por quem entende de fotometria e variabilidade estelar.

## O que o sistema faz

Para cada estrela, em sequência:

1. **Baixa** as curvas de luz do TESS (SPOC de 2 min e TESS-SPOC de imagens completas) pelo MAST, com cache e SHA-256.
2. **Limpa** os dados: máscara de qualidade, normalização, outliers marcados e nunca apagados (eclipses e erupções são preservados).
3. **Procura períodos** com Lomb-Scargle e pré-branqueamento iterativo, escolhendo picos pelo S/N local. Identifica harmônicos e combinações de frequências. Para trânsitos, BLS seguido de efeméride ajustada aos trânsitos individuais.
4. **Verifica** o sinal: P contra 2P (comparação de ciclos pares e ímpares), SAP contra PDCSAP, CROWDSAP, coincidência com períodos instrumentais, consistência e reprodutibilidade entre setores.
5. **Cruza com catálogos** de variáveis: VSX, Gaia DR3, ASAS-SN, ZTF, ATLAS e binárias eclipsantes do TESS (via VizieR), mais o indicador de variabilidade do Gaia DR4 (arquivo da ESA). Uma consulta que falha nunca é tratada como "sem registro".
6. **Testa o período em outro instrumento**: fotometria por época do Gaia DR4 e curvas de luz do ZTF.
7. **Decide uma situação** por regras explícitas e grava tudo num banco SQLite, com a justificativa.

Situações possíveis: `sem_deteccao`, `conhecida`, `contaminada`, `artefato`, `duvidosa`, `candidata_nova`.

`candidata_nova` significa apenas: sinal periódico significativo, reproduzido em todos os setores analisados, sem registro de variabilidade nos catálogos consultados. **Não é uma descoberta.**

## Validação nas estrelas de referência

| Estrela | Tipo | Período medido | Publicado |
|---|---|---|---|
| RR Lyr | RRab com efeito Blazhko | 0,566823 d | 0,566775 d (VSX) |
| CM Dra | binária eclipsante | 1,268408 d | 1,2683900573 d (Martin et al. 2023) |
| AE UMa | δ Scuti de duplo modo | f0 = 11,6257, f1 = 15,0314 c/d | 11,6257 e 15,0314 c/d (Xue et al. 2022) |
| AU Mic | rotacional com manchas | 4,854 a 4,891 d conforme o setor | 4,863 d (Plavchan et al. 2020) |
| WASP-18 b | trânsito planetário | 0,9414498 ± 0,0000027 d | 0,94145 d (Hellier et al. 2009) |
| TIC 41336498 | controle | sem detecção | sem variabilidade conhecida |

Os valores de referência e as fontes estão em `data/references/alvos_referencia.json`. O planejamento e o relatório da primeira fase estão em `docs/`.

## Limitações conhecidas

Estas são as razões pelas quais nenhuma candidata deste sistema deve ser levada adiante hoje:

- **Não há análise de pixels.** Um pixel do TESS cobre 21″, então o sinal pode vir de uma vizinha. É a lacuna mais séria.
- **Eclipses estreitos:** em 3 de 9 injeções em curva real, o Lomb-Scargle devolveu um submúltiplo do período (P/3, P/4, P/5).
- **Sensibilidade:** em uma estrela calma de Tmag 9, o limite de detecção ficou em 50 a 100 ppm para períodos abaixo de 1 dia e perto de 1000 ppm para 3 dias ou mais.
- **Confirmação por segunda fonte ainda em validação.** Em duas das cinco estrelas de referência o resultado "confirmado" não é confiável (pico na borda da janela; confirmação no dobro do período). O teste foi endurecido depois, mas a validação de falsos positivos não foi concluída.
- **Incertezas:** o erro analítico do período supõe ruído branco. Há um bootstrap em blocos, mais realista, que só roda sob pedido.
- **Catálogos:** o Gaia DR4 é consultado pelo indicador `phot_variable_flag`, não pelas tabelas de classificação.
- **Sem classificação física:** o sistema não usa paralaxe, cor nem posição no diagrama HR.
- **Amostra de referência pequena:** seis estrelas, uma de cada tipo.

## Instalação (Windows)

Requer Python 3.11 ou 3.12. O ambiente virtual e os dados ficam fora de pastas sincronizadas.

```powershell
py -3.12 -m venv C:\argos_venv
C:\argos_venv\Scripts\python.exe -m pip install -r requirements.lock
C:\argos_venv\Scripts\python.exe -m pip install -e . --no-deps
```

Os dados vão para `C:\argos_data` (ou para o caminho da variável `ARGOS_DATA_DIR`).

## Uso

```powershell
argos painel --varrer          # abre o painel no navegador e inicia a varredura autônoma
argos analisar --alvo "TIC 199574208"
argos varrer --ra 248.58 --dec 57.16 --raio 0.12
argos candidatas
argos diagnostico
```

O painel mostra o céu com o [Aladin Lite](https://aladin.cds.unistra.fr/) (CDS, Estrasburgo), a estrela em análise, a fila e um relatório por estrela.

## Testes

```powershell
pytest            # unitários e científicos (os científicos exigem os dados de referência baixados)
pytest --rede     # inclui os que acessam o MAST
```

As saídas reais das execuções estão em `docs/`. A última suíte completa registrada (50 testes aprovados, 2 de rede não executados) é anterior à confirmação por segunda fonte e à regra de reprodutibilidade entre setores.

## Estrutura

```text
argos/
  download.py     aquisição e cache
  clean.py        tratamento fotométrico
  detect.py       Lomb-Scargle, BLS, efeméride, bootstrap, surrogates
  vetting.py      verificações do sinal
  pipeline.py     análise por setor e por blocos contíguos
  crossmatch.py   catálogos de variáveis
  confirmacao.py  Gaia DR4 e ZTF como instrumentos independentes
  varredura.py    regiões, fila, modo autônomo, regras de situação
  db.py           SQLite
  painel.py/.html painel local
research/         scripts de validação reprodutíveis
tests/            unitários, de integração e científicos
docs/             planejamento, relatório e saídas dos testes
```

## Dados e créditos

Este trabalho usa dados da missão TESS (NASA), obtidos no MAST (STScI); da missão Gaia (ESA), processados pelo consórcio DPAC; do ZTF, via IRSA; e os serviços VizieR e Aladin Lite do CDS, Estrasburgo, além do VSX da AAVSO. Bibliotecas principais: Lightkurve, Astropy e Astroquery.

Projeto independente, sem vínculo com essas instituições.

## Licença e citação

Código sob a licença MIT (arquivo `LICENSE`): pode ser usado, modificado e redistribuído, desde que o aviso de direitos autorais seja mantido. Para citar, use o arquivo `CITATION.cff` (o GitHub mostra o botão "Cite this repository"). Ainda não há DOI.
