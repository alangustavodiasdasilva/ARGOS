"""Extração de características (features) para classificar o TIPO de variável.

Para que serve
--------------
O restante do ARGOS responde "esta estrela varia periodicamente? com que
período?". Este módulo dá o primeiro passo para responder "que tipo de variável
é?": transforma uma curva de luz + período em um pequeno conjunto de números
(um dicionário plano) que descrevem a FORMA da variação. Um classificador
(etapa futura; aqui nada é treinado) recebe esses números, não a curva.

Todas as características são adimensionais ou em fluxo relativo (a curva chega
normalizada, mediana = 1), de modo que não dependem do brilho da estrela.

A ideia central: dobrar a curva em fase
---------------------------------------
"Dobrar" é substituir o tempo pela fase φ = (t / P) mod 1: todos os ciclos são
empilhados num só. Se P está certo, o sinal periódico se reforça e o ruído se
espalha. A "curva dobrada" usada aqui é a MEDIANA do fluxo em `n_bins` faixas
de fase (padrão 100): a mediana ignora flares e pontos espúrios.

Por que cada grupo de características separa classes
----------------------------------------------------
1. Período (`log10_periodo`). Cada mecanismo físico tem sua escala de tempo:
   δ Scuti pulsam em minutos a horas (P < 0,3 d), RR Lyrae em 0,2–1 d, binárias
   de contato (EW) em 0,25–1 d, Cefeidas em 1–100 d, rotação com manchas em
   0,2–50 d. Sozinho o período não decide (as faixas se sobrepõem), mas elimina
   muitas hipóteses. Usa-se o logaritmo porque as faixas cobrem ordens de grandeza.

2. Amplitude (`amplitude_pp`, `amplitude_robusta`, `amp_fourier_1`). RR Lyrae e
   Cefeidas variam dezenas de por cento; manchas e δ Scuti de baixa amplitude,
   de 0,01% a poucos por cento; eclipses podem ir de 0,1% a mais de 50%.

3. Decomposição de Fourier (`r21`, `r31`, `r41`, `phi21`, `phi31`). A curva
   dobrada é ajustada por
       m(φ) = A0 + Σ_k A_k · cos(2π k φ + φ_k),  k = 1..4
   (Simon & Lee 1981). R_k1 = A_k / A_1 mede quanto do sinal está nos harmônicos
   (0 para uma senoide pura); φ_k1 = φ_k − k·φ_1 mede COMO os harmônicos se
   alinham com a fundamental, e não depende da origem dos tempos.
   - RR Lyrae do tipo ab e Cefeidas: subida rápida e descida lenta ("dente de
     serra") → R21 grande (0,3–0,6) e φ21 num intervalo estreito e característico.
   - RR Lyrae tipo c, binárias de contato e rotação: quase senoidais → R21 pequeno.
   - Uma senoide dobrada no DOBRO do período (caso das EW, cujo período orbital
     contém dois mínimos) tem A_1 ≈ 0 e A_2 grande → R21 enorme. Isso é uma
     assinatura útil de binária, não um defeito.
   Convenção: série de COSSENOS aplicada ao FLUXO. A literatura clássica usa
   magnitudes; trocar fluxo por magnitude inverte o sinal da curva, o que soma π
   a φ21 e não altera φ31. Compare com tabelas publicadas levando isso em conta.

4. Momentos do fluxo (`assimetria`, `curtose`). Uma binária eclipsante tipo
   Algol (EA) passa quase todo o tempo num patamar e mergulha brevemente:
   distribuição com cauda longa para baixo → assimetria muito negativa e curtose
   alta. Uma senoide tem assimetria 0 e curtose −1,5 (distribuição em "U").
   Uma RR Lyrae em fluxo passa mais tempo fraca que brilhante → assimetria positiva.

5. Tempo em mergulho (`fracao_abaixo_3sigma`, `fracao_fase_abaixo_meio`).
   Eclipses são quedas BREVES; pulsações ocupam o ciclo todo. A primeira mede a
   fração dos pontos abaixo de mediana − 3σ (σ robusto, pelo MAD): numa EA é a
   fração do tempo em eclipse (alguns %), numa senoide é 0. A segunda mede a
   fração do ciclo em que a curva dobrada está abaixo do ponto médio entre topo
   e fundo: ~0,5 para senoide ou dente de serra, ≪ 0,5 para eclipses estreitos.

6. Dois mínimos (`razao_minimos`, `separacao_minimos`). Numa binária, cada
   estrela eclipsa a outra uma vez por órbita: dois mínimos por ciclo, separados
   por 0,5 em fase se a órbita é circular. A razão de profundidades (secundário /
   primário) ≈ razão de brilhos superficiais: ~1 em binárias de contato (EW, as
   duas estrelas têm quase a mesma temperatura), < 1 em EA. Pulsadores têm um só
   mínimo por ciclo → razão 0.

7. Não senoidalidade (`razao_rms_h1_h4`, `fracao_nao_senoidal`). A primeira é
   RMS do resíduo de um ajuste com 1 harmônico / RMS com 4 harmônicos: ≈ 1 para
   senoide (os harmônicos extras não ajudam), > 1 para dente de serra. Atenção:
   eclipses ESTREITOS também não são bem descritos por 4 harmônicos, então essa
   razão fica modesta para EA. Por isso existe a segunda: fração da variância da
   curva dobrada NÃO explicada pela fundamental (0 = senoide; → 1 para eclipses
   estreitos). Ruído puro também dá ≈ 1 nesta última: quem o distingue é o item 8.

8. Coerência (`dispersao_relativa`, `excesso_dispersao`). Uma pulsação radial é
   um relógio: ciclo após ciclo a curva se repete e a dobrada fica "fina".
   Manchas estelares nascem, somem e migram (rotação diferencial): a forma muda
   de um ciclo para outro e a dobrada fica "grossa".
   - `dispersao_relativa` = σ dos resíduos em torno da curva dobrada / amplitude.
     Grande também quando o sinal é fraco frente ao ruído fotométrico (S/N baixo)
     ou quando não há sinal nenhum (ruído puro: ≫ 1).
   - `excesso_dispersao` = σ dos resíduos / σ do ruído branco (este estimado
     pelas diferenças entre pontos consecutivos dos resíduos). ≈ 1 se o que sobra
     é só ruído branco; > 1 se sobra variação lenta — sinal que evolui (manchas),
     ou outras frequências além da dobrada (δ Scuti multiperiódica; nesse caso o
     período curto e o item 9 desfazem a ambiguidade), ou ruído vermelho.

9. Conteúdo em frequências (`n_freq_independentes`, `razao_freq_independentes`,
   `razao_amp_independentes`), a partir da lista do pré-branqueamento
   (`detect.Frequencia`). Harmônicos e combinações são consequência da forma da
   curva; frequências INDEPENDENTES são modos físicos distintos. δ Scuti têm
   vários; RR Lyrae e Cefeidas, um (ou dois nos tipos de duplo modo, com razão
   de frequências característica: ≈ 0,745 em RRd, ≈ 0,77 em δ Scuti
   fundamental + 1º sobretom); binárias e rotação estável, um.

Robustez
--------
`extrair` nunca levanta exceção por causa dos dados: toda característica é um
float finito ou NaN, e o conjunto de chaves é sempre `NOMES`. NaN significa
"não se aplica ou não pôde ser medido" (ver a tabela na docstring de `extrair`).
Modelos de árvores com suporte nativo a ausentes (ex.: HistGradientBoosting do
scikit-learn) consomem esses NaN diretamente.

Limitações conhecidas
---------------------
- Tudo depende de o período estar certo. Dobrada em P/2, uma binária perde o
  mínimo secundário; dobrada em 2P, uma pulsante ganha um "secundário" igual.
- Eclipses mais estreitos que um bin de fase (1/n_bins do ciclo) são atenuados.
- `excesso_dispersao` supõe que o que resta após subtrair a curva dobrada varia
  pouco entre duas medidas consecutivas. Se restam sinais com período de poucas
  cadências (ex.: segundo modo de 1,5 h amostrado a cada 10 min), eles inflam a
  estimativa do ruído branco e o excesso sai subestimado.
- Em ruído puro, `razao_minimos`, `r21` e as fases são números sem significado
  (finitos, mas aleatórios): só valem junto com `dispersao_relativa` pequena.
- Com menos de ~3 ciclos observados a curva dobrada mal se distingue da série
  temporal e a coerência não pode ser avaliada.
"""

from __future__ import annotations

from typing import Any, Iterable

import numpy as np

FATOR_MAD_SIGMA = 1.4826   # MAD → σ para distribuição normal (mesmo valor de clean.py)
ORDEM_FOURIER = 4
N_MINIMO = 50              # mesmo piso de detect.analisar_lomb_scargle
BINS_MINIMO = 20           # abaixo disso 9 coeficientes de Fourier ficam mal determinados
PONTOS_POR_BIN = 4         # com poucos pontos, usa-se menos bins (≥ 4 pontos por bin em média)
COBERTURA_MINIMA = 0.75    # fração dos bins de fase que precisa ter dados
SIGMAS_MERGULHO = 3.0      # limiar de `fracao_abaixo_3sigma`
SIGMAS_SECUNDARIO = 5.0    # um 2º mínimo só conta se for mais fundo que 5× o erro de um bin
FRACAO_MIN_SECUNDARIO = 0.01   # ... e que 1% do mínimo primário
SEPARACAO_MINIMA_FASE = 0.10   # 2º mínimo a menos que isso do primário é o mesmo mínimo

NOMES: tuple[str, ...] = (
    "log10_periodo",
    "amplitude_pp", "amplitude_robusta", "amp_fourier_1",
    "r21", "r31", "r41", "phi21", "phi31",
    "assimetria", "curtose",
    "fracao_abaixo_3sigma", "fracao_fase_abaixo_meio",
    "razao_minimos", "separacao_minimos",
    "razao_rms_h1_h4", "fracao_nao_senoidal",
    "dispersao_relativa", "excesso_dispersao",
    "n_freq_independentes", "razao_freq_independentes", "razao_amp_independentes",
)


# ---------------------------------------------------------------------------
# Funções elementares
# ---------------------------------------------------------------------------

def _sigma_mad(x: np.ndarray) -> float:
    return float(FATOR_MAD_SIGMA * np.median(np.abs(x - np.median(x))))


def _finito(v: Any) -> float:
    """Converte para float; qualquer coisa não finita vira NaN."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return v if np.isfinite(v) else float("nan")


def dobrar(t: np.ndarray, y: np.ndarray, periodo: float, n_bins: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Curva dobrada: mediana do fluxo por bin de fase.

    Retorna (fase de cada ponto, mediana por bin, nº de pontos por bin, erro da
    mediana por bin). Bins vazios ficam com NaN. O erro da mediana de n pontos
    com dispersão σ é ≈ 1,2533·σ/√n (a mediana é ~25% menos eficiente que a média).
    """
    fase = ((t - t.min()) / periodo) % 1.0
    idx = np.minimum((fase * n_bins).astype(int), n_bins - 1)
    ordem = np.argsort(idx, kind="stable")
    cortes = np.searchsorted(idx[ordem], np.arange(1, n_bins))
    mediana = np.full(n_bins, np.nan)
    erro = np.full(n_bins, np.nan)
    cont = np.zeros(n_bins, int)
    for i, grupo in enumerate(np.split(y[ordem], cortes)):
        cont[i] = grupo.size
        if grupo.size:
            mediana[i] = np.median(grupo)
        if grupo.size >= 3:
            erro[i] = 1.2533 * _sigma_mad(grupo) / np.sqrt(grupo.size)
    return fase, mediana, cont, erro


def ajustar_fourier(fase: np.ndarray, y: np.ndarray, ordem: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ajuste linear (mínimos quadrados) de y = A0 + Σ_k [a_k cos(2πkφ) + b_k sin(2πkφ)].

    O problema é linear nos coeficientes (a_k, b_k) porque as frequências estão
    fixas em múltiplos de 1 ciclo: não há iteração nem risco de mínimo local.
    Converte para a forma A_k·cos(2πkφ + φ_k): como
        A cos(x + φ) = A cos φ · cos x − A sin φ · sin x,
    tem-se a_k = A_k cos φ_k e b_k = −A_k sin φ_k, logo A_k = hypot(a_k, b_k) e
    φ_k = atan2(−b_k, a_k).

    Retorna (amplitudes A_1..A_ordem, fases φ_1..φ_ordem, resíduos).
    """
    colunas = [np.ones_like(fase)]
    for k in range(1, ordem + 1):
        colunas += [np.cos(2 * np.pi * k * fase), np.sin(2 * np.pi * k * fase)]
    m = np.column_stack(colunas)
    coef, *_ = np.linalg.lstsq(m, y, rcond=None)
    a, b = coef[1::2], coef[2::2]
    return np.hypot(a, b), np.arctan2(-b, a), y - m @ coef


def _atributo(fr: Any, nome: str) -> Any:
    """Lê um campo de `detect.Frequencia` ou de seu dicionário (`como_dict`)."""
    return fr.get(nome) if isinstance(fr, dict) else getattr(fr, nome, None)


def _de_frequencias(frequencias: Iterable[Any] | None) -> dict[str, float]:
    """Características do item 9. Independente = `harmonico` vazio (não é k·f nem combinação)."""
    nan = float("nan")
    d = {"n_freq_independentes": nan, "razao_freq_independentes": nan, "razao_amp_independentes": nan}
    if frequencias is None:
        return d
    independentes = []
    for fr in frequencias:
        f, a = _finito(_atributo(fr, "frequencia")), _finito(_atributo(fr, "amplitude"))
        if not _atributo(fr, "harmonico") and f > 0 and a > 0:
            independentes.append((a, f))
    d["n_freq_independentes"] = float(len(independentes))
    if len(independentes) >= 2:
        independentes.sort(reverse=True)            # por amplitude, maior primeiro
        (a1, f1), (a2, f2) = independentes[:2]
        # menor/maior: é a razão de períodos "curto/longo" dos diagramas de Petersen
        d["razao_freq_independentes"] = min(f1, f2) / max(f1, f2)
        d["razao_amp_independentes"] = a2 / a1
    return d


def _dois_minimos(curva: np.ndarray, topo: float, erro_bin: float) -> tuple[float, float]:
    """Razão de profundidades (2º/1º) e separação em fase dos dois mínimos mais fundos.

    `curva` é a curva dobrada completa (sem NaN), tratada como circular. Um bin
    é mínimo local se nenhum vizinho a ±1/16 de ciclo é mais baixo; candidatos a
    menos de 0,1 de ciclo do primário são o próprio primário.

    A profundidade do primário é medida a partir do topo da curva. A do
    secundário é a sua PROEMINÊNCIA: quanto é preciso subir, a partir dele, para
    conseguir chegar ao primário (o menor dos dois máximos que os separam, um de
    cada lado do ciclo, menos o valor no mínimo). Num eclipse sobre um patamar a
    proeminência é a própria profundidade; já uma ondulação na rampa de um dente
    de serra, que fica "abaixo do topo" sem ser um mergulho, tem proeminência
    quase nula. Sem secundário significativo: (0.0, NaN).
    """
    n = curva.size
    i1 = int(np.argmin(curva))
    prof1 = topo - curva[i1]
    if not prof1 > 0:
        return float("nan"), float("nan")
    w = max(2, n // 16)
    # janela deslizante circular: empilha a curva deslocada de −w a +w
    vizinhos = np.stack([np.roll(curva, d) for d in range(-w, w + 1)])
    minimo_local = curva <= vizinhos.min(axis=0)
    girada = np.roll(curva, -i1)                     # primário na posição 0
    pos = (np.arange(n) - i1) % n                    # posição de cada bin na curva girada
    dist = np.minimum(pos, n - pos) / n              # distância circular em fase ao primário
    melhor, i2 = 0.0, -1
    for c in np.where(minimo_local & (dist >= SEPARACAO_MINIMA_FASE))[0]:
        k = int(pos[c])
        barreira = min(girada[:k + 1].max(), girada[k:].max())
        proeminencia = float(barreira - curva[c])
        if proeminencia > melhor:
            melhor, i2 = proeminencia, int(c)
    limiar = max(SIGMAS_SECUNDARIO * erro_bin, FRACAO_MIN_SECUNDARIO * prof1)
    if i2 < 0 or not melhor > limiar:
        return 0.0, float("nan")
    return float(min(melhor / prof1, 1.0)), float(dist[i2])


# ---------------------------------------------------------------------------
# Função principal
# ---------------------------------------------------------------------------

def extrair(t, y, periodo, frequencias: Iterable[Any] | None = None, n_bins: int = 100) -> dict[str, float]:
    """Características de forma de uma curva de luz dobrada no período adotado.

    Parâmetros
    ----------
    t : tempos em dias (qualquer origem; lacunas são normais).
    y : fluxo normalizado (mediana ≈ 1). Pontos não finitos em t ou y são descartados.
    periodo : período adotado, em dias (ex.: `Analise.periodo_adotado`).
    frequencias : lista de `detect.Frequencia` (ou seus dicionários), opcional.
    n_bins : nº de bins de fase da curva dobrada (reduzido automaticamente se
        houver poucos pontos).

    Retorna um dicionário com exatamente as chaves `NOMES`; cada valor é float
    finito ou NaN. Nunca levanta exceção por causa dos dados.

    Quando o valor é NaN
    --------------------
    - TODAS (exceto as de `frequencias`): menos de 50 pontos finitos.
    - `log10_periodo` e tudo que depende da dobra: período não finito ou ≤ 0.
    - tudo que depende da dobra (amplitudes, Fourier, mínimos, não senoidalidade,
      coerência): menos de 20 bins de fase utilizáveis ou menos de 75% do ciclo
      coberto (ex.: período maior que a duração dos dados).
    - `r21`, `r31`, `r41`, `phi21`, `phi31`: fundamental com amplitude nula (fluxo constante).
    - `assimetria`, `curtose`, `fracao_abaixo_3sigma`: fluxo sem dispersão.
    - `razao_minimos`: curva dobrada plana. Vale 0.0 (não NaN) quando só existe um mínimo.
    - `separacao_minimos`: não há segundo mínimo significativo.
    - `razao_rms_h1_h4`, `fracao_nao_senoidal`: curva dobrada plana, ou já
      descrita exatamente por 4 harmônicos (resíduo nulo).
    - `dispersao_relativa`: amplitude nula. `excesso_dispersao`: ruído branco nulo.
    - `n_freq_independentes` e razões: `frequencias=None` (0.0 se lista vazia);
      as razões também quando há menos de duas frequências independentes.

    Cuidado de interpretação: quando o harmônico correspondente é desprezível
    (R21 ≈ 0), φ21 é a fase de ruído — finita, mas sem significado.
    """
    nan = float("nan")
    d: dict[str, float] = {nome: nan for nome in NOMES}
    try:
        d.update(_de_frequencias(frequencias))
    except Exception:  # noqa: BLE001 — lista malformada não pode derrubar a extração
        pass
    try:
        with np.errstate(all="ignore"):
            _extrair(d, t, y, periodo, n_bins)
    except Exception:  # noqa: BLE001 — rede de segurança: o contrato é "nunca levanta"
        pass
    return {nome: _finito(d[nome]) for nome in NOMES}


def _extrair(d: dict[str, float], t, y, periodo, n_bins: int) -> None:
    t = np.asarray(t, float).ravel()
    y = np.asarray(y, float).ravel()
    if t.size != y.size:
        return
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    n = t.size
    if n < N_MINIMO:
        return

    # --- 4 e 5a: estatísticas do fluxo no tempo (não dependem do período) ----------------
    mediana = float(np.median(y))
    desvio = float(np.std(y))
    if desvio > 0:
        z = (y - np.mean(y)) / desvio
        d["assimetria"] = float(np.mean(z**3))
        d["curtose"] = float(np.mean(z**4) - 3.0)       # excesso: 0 para gaussiana
        sigma = _sigma_mad(y)
        if sigma > 0:
            d["fracao_abaixo_3sigma"] = float(np.mean(y < mediana - SIGMAS_MERGULHO * sigma))
        else:
            # mais da metade dos pontos idênticos: qualquer ponto abaixo é "mergulho"
            d["fracao_abaixo_3sigma"] = float(np.mean(y < mediana))

    periodo = _finito(periodo)
    if not periodo > 0:
        return
    d["log10_periodo"] = float(np.log10(periodo))

    # --- curva dobrada -----------------------------------------------------------------
    n_bins = int(min(n_bins, n // PONTOS_POR_BIN))
    if n_bins < BINS_MINIMO:
        return
    fase, med_bin, cont, err_bin = dobrar(t, y, periodo, n_bins)
    ocupado = cont > 0
    if ocupado.sum() < BINS_MINIMO or ocupado.mean() < COBERTURA_MINIMA:
        return
    centros = (np.arange(n_bins) + 0.5) / n_bins
    fc, yc = centros[ocupado], med_bin[ocupado]
    # curva completa: bins vazios preenchidos por interpolação circular
    curva = np.interp(centros, fc, yc, period=1.0)

    # --- 2: amplitudes ------------------------------------------------------------------
    amp_pp = float(yc.max() - yc.min())
    p5, p95 = np.percentile(yc, [5, 95])
    amp_rob = float(p95 - p5)
    d["amplitude_pp"], d["amplitude_robusta"] = amp_pp, amp_rob

    # --- 3 e 7: Fourier -----------------------------------------------------------------
    amp4, fases4, res4 = ajustar_fourier(fc, yc, ORDEM_FOURIER)
    _, _, res1 = ajustar_fourier(fc, yc, 1)
    # "nula"/"plana"/"exata" a menos do arredondamento de ponto flutuante
    eps = 1e-12 * max(abs(mediana), 1.0)
    d["amp_fourier_1"] = float(amp4[0])
    if amp4[0] > eps:
        d["r21"], d["r31"], d["r41"] = (float(amp4[k] / amp4[0]) for k in (1, 2, 3))
        d["phi21"] = float((fases4[1] - 2 * fases4[0]) % (2 * np.pi))
        d["phi31"] = float((fases4[2] - 3 * fases4[0]) % (2 * np.pi))
    rms1, rms4 = float(np.sqrt(np.mean(res1**2))), float(np.sqrt(np.mean(res4**2)))
    variancia = float(np.var(yc))
    if variancia > eps**2:
        if rms4 > eps:
            d["razao_rms_h1_h4"] = rms1 / rms4
            d["fracao_nao_senoidal"] = float(np.clip(rms1**2 / variancia, 0.0, 1.0))

    # --- 5b e 6: mergulhos e mínimos na curva dobrada -----------------------------------
    topo = float(np.percentile(curva, 95))
    fundo = float(curva.min())
    if topo - fundo > eps:
        d["fracao_fase_abaixo_meio"] = float(np.mean(curva < 0.5 * (topo + fundo)))
        erro_tipico = float(np.nanmedian(err_bin)) if np.isfinite(err_bin).any() else 0.0
        d["razao_minimos"], d["separacao_minimos"] = _dois_minimos(curva, topo, erro_tipico)

    # --- 8: coerência -------------------------------------------------------------------
    # Resíduo de cada ponto em relação à curva dobrada (interpolada entre os bins, para
    # que a inclinação dentro de um bin não vire "dispersão").
    residuos = y - np.interp(fase, centros, curva, period=1.0)
    sigma_res = _sigma_mad(residuos)
    if amp_rob > eps:
        d["dispersao_relativa"] = sigma_res / amp_rob
    # Ruído branco: diferença entre vizinhos no tempo cancela tudo que varia devagar e
    # deixa √2·σ_branco. Só pares realmente consecutivos (não se atravessa lacunas).
    ordem = np.argsort(t)
    dt = np.diff(t[ordem])
    dr = np.diff(residuos[ordem])
    if dt.size:
        cadencia = float(np.median(dt))
        pares = dt <= 1.5 * cadencia
        if pares.sum() >= 10:
            sigma_branco = _sigma_mad(dr[pares]) / np.sqrt(2.0)
            if sigma_branco > 0:
                d["excesso_dispersao"] = sigma_res / sigma_branco
