# Auditoria de atribuição: o sinal vem mesmo da estrela catalogada?

Resultado de 2026-12-08: 106 estrelas auditadas (das 109 da lista, 3 ficaram sem resultado por falha
de acesso às imagens e entram numa próxima execução).
Programa: `research/auditoria_atribuicao.py`; execução no GitHub Actions; um JSON por estrela na
release `auditoria`; tabela em `docs/auditoria_atribuicao.csv`.

## O que foi feito

Para cada estrela da varredura cuja análise mais recente era `conhecida` (há registro de
variabilidade na posição) ou `contaminada` (há vizinha catalogada ou capaz de gerar o sinal),
rodou-se a análise de pixels do TESS no período que o ARGOS mediu, para ver de que ponto da
imagem o sinal sai.

| Grupo | Total | No alvo | Em vizinha | Fora do alvo | Inconclusivo |
|---|---|---|---|---|---|
| conhecida | 61 | 25 | 5 | 3 | 28 |
| contaminada | 45 | 3 | 10 | 0 | 32 |

Dos 60 inconclusivos, quase todos são "sinal fraco demais na imagem de pixels".

## Como ler a tabela (e como não ler)

**"Conhecida com sinal fora do alvo" não quer dizer "catálogo errado".** O ARGOS marca `conhecida`
quando existe registro de variabilidade na posição, mesmo que o período catalogado seja outro.
Das 8 conhecidas com sinal fora do alvo:

- em 7 o período do ARGOS **não** é o do catálogo (ou o catálogo não traz período), e o sinal
  medido é fraco (S/N de 5 a 8) e longo (3,7 a 24 dias). O mais provável é que o ARGOS tenha
  pegado, nessas, um sinal de vizinha ou uma sistemática do TESS, e não a variabilidade catalogada.
  Isso diz respeito à varredura do ARGOS, não ao catálogo;
- em **1** o período é o mesmo do catálogo. É o único caso que diz algo sobre o catálogo.

## O caso que se sustenta: TIC 410902249

| | |
|---|---|
| Entrada de catálogo | TESS-SVC (Fetherolf et al. 2023, ApJS 268, 4), tabela 1: TIC 410902249, P = 0,155185 d |
| O que o ARGOS mede no alvo | P = 0,15518 d, S/N 96, variação de 0,47% pico a pico (setores 6 e 7) |
| De onde o sinal sai nos pixels | 44,6″ do alvo (39″ a leste, 22″ ao sul), incerteza de 2″; mesmo resultado nos dois setores, em imagens de 2 minutos, com S/N acima de 400 na imagem do sinal |
| O que há nesse ponto | Gaia DR3 5504734621212730240, G = 14,89, a 0,0″ da posição ajustada |
| O que essa estrela é | Binária de contato já conhecida: VSX SSS_J070835.4-505607 (tipo EW, P = 0,310358 d); ASAS-SN (EW, P = 0,31036 d); Gaia DR4 (classe ECL com 96%, P = 0,3103643 d, e 0,155182 d na tabela de variabilidade rápida) |

Leitura: 0,155185 d é exatamente metade de 0,310358 d, e é o que uma binária de contato mostra
num periodograma (dois mínimos quase iguais por ciclo). O sinal que o TESS-SVC atribui à TIC
410902249 (Tmag 10,6) é a luz da binária de contato SSS_J070835.4-505607, 4 magnitudes mais
fraca e a 45″, caindo na abertura fotométrica. A estrela variável não é nova; **a atribuição no
TESS-SVC é que está na estrela errada**, e com metade do período.

O que falta para afirmar isso em público: conferir no artigo do TESS-SVC se eles já marcam essa
entrada como possível contaminação; olhar a curva de luz da TIC 410902249 e da vizinha em outro
levantamento com resolução melhor; e repetir a localização com outra ferramenta (TESS-Localize).

Um detalhe do próprio ARGOS: a vizinha está a 44,6″ e o raio de vizinhança do cruzamento é 42″.
Por 2,6″ a varredura não viu o registro do VSX e marcou a estrela como `conhecida` em vez de
`contaminada`. Só a análise de pixels pegou.

## Contaminações desfeitas

Em 3 das 45 `contaminada`, os pixels põem o sinal **no alvo**: TIC 321431313 (P = 0,331 d),
TIC 343966711 (P = 0,914 d) e TIC 408987766 (P = 8,74 d; registro ATLAS na posição). Para as duas
primeiras não havia registro de catálogo no alvo; elas voltam a ser sinais do próprio alvo sem
registro, e precisam passar pelos outros testes da varredura antes de qualquer rótulo.

## Limites

- A amostra são os campos sorteados pela varredura, com Tmag de 7 a 13,5. Não é amostra de catálogo.
- Metade dos casos é inconclusiva: a análise de pixels precisa de sinal forte na imagem.
- A análise de pixels foi validada em 10 casos (`docs/validacao_pixels.txt`). Isso não dá a taxa
  de erro do método.
- Só 8 das 33 conhecidas com veredito conclusivo têm período do ARGOS compatível com o do catálogo
  (igual, metade ou dobro): em 7 o sinal sai do alvo e em 1 sai da vizinha. Uma atribuição errada
  em 8 é uma contagem, não uma taxa.
