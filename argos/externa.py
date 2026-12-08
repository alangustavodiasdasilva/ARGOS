"""Curva de luz de QUALQUER instrumento: lê um arquivo de série temporal e aplica a mesma busca
de períodos usada no TESS.

Para que serve
--------------
O ARGOS nasceu lendo só os produtos SPOC do TESS. Esta entrada aceita uma tabela simples
(tempo, brilho e, se houver, erro) vinda de outro lugar — Kepler/K2, ZTF, ASAS-SN, observações
próprias, e os levantamentos de domínio do tempo que ainda vão publicar dados (Roman, Rubin).
Quando um instrumento novo liberar séries temporais, basta exportá-las neste formato.

O que é igual ao TESS: Lomb-Scargle com pré-branqueamento e S/N local (`argos.detect`), teste
P × 2P por ciclos alternados, piso de incerteza quando há poucos ciclos, e a forma da curva
(`argos.fourier`).

O que NÃO é feito aqui, e por isso o resultado nunca é "candidata":
- testes que dependem do instrumento (SAP × PDCSAP, períodos instrumentais, contaminação por
  vizinhas, análise de pixels);
- cruzamento com catálogos (o arquivo não diz que estrela é);
- tratamento dos aliases da janela de observação. Em dados de solo, com uma medida por noite,
  o período verdadeiro e seus aliases de 1 dia são indistinguíveis só pelo periodograma: quando
  a amostragem é esparsa o resultado sai marcado como apenas indicativo.

Formato de entrada: texto com colunas separadas por vírgula, ponto e vírgula, tabulação ou
espaços; linhas começadas por '#' são ignoradas. As colunas são reconhecidas pelo nome
(ver `NOMES_*`) ou informadas explicitamente. O brilho pode vir em fluxo ou em magnitudes.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from argos.config import Config

NOMES_TEMPO = ("time", "tempo", "t", "bjd", "btjd", "hjd", "jd", "mjd", "date", "data", "bkjd")
NOMES_FLUXO = ("flux", "fluxo", "pdcsap_flux", "sap_flux", "f", "flux_rel", "fluxo_rel")
NOMES_MAG = ("mag", "magnitude", "m", "mag_auto", "vmag", "gmag")
NOMES_ERRO = ("flux_err", "fluxo_err", "erro", "err", "error", "sigma", "magerr", "mag_err", "e_mag", "pdcsap_flux_err",
              "sap_flux_err")

CORTE_OUTLIER_SIGMAS = 8.0        # só o grosseiro: eclipses e flares reais não podem ser cortados
MAX_PONTOS_GRADE = 1_500_000      # teto do periodograma (memória e tempo)
COBERTURA_DENSA = 0.3             # fração do tempo coberta acima da qual a série conta como contínua
RAZAO_INTERVALOS_REGULAR = 2.0    # intervalo p90/p10 abaixo disto = cadência regular (TESS, Kepler: ≈ 1)
CICLOS_MINIMOS_PERIODO_FIRME = 10.0


class FormatoInvalido(ValueError):
    pass


@dataclass
class SerieLida:
    tempo: np.ndarray
    fluxo: np.ndarray               # relativo: mediana = 1
    erro: np.ndarray | None
    origem: str
    colunas: dict
    em_magnitudes: bool
    n_lidos: int
    n_descartados: int
    observacoes: list[str] = field(default_factory=list)


def _achar(colunas: list[str], pedido: str | None, nomes: tuple[str, ...], obrigatoria: bool, oque: str) -> str | None:
    minus = {c.lower().strip(): c for c in colunas}
    if pedido is not None:
        if pedido.lower().strip() not in minus:
            raise FormatoInvalido(f"coluna '{pedido}' não existe; colunas do arquivo: {', '.join(colunas)}")
        return minus[pedido.lower().strip()]
    for n in nomes:
        if n in minus:
            return minus[n]
    if obrigatoria:
        raise FormatoInvalido(f"não reconheci a coluna de {oque}; colunas do arquivo: {', '.join(colunas)}. "
                              "Informe o nome da coluna.")
    return None


def ler_serie(caminho: str | Path, col_tempo: str | None = None, col_brilho: str | None = None,
              col_erro: str | None = None, magnitudes: bool | None = None) -> SerieLida:
    """Lê a tabela e devolve a série em fluxo relativo. `magnitudes=None` decide pelo nome da coluna."""
    import pandas as pd

    caminho = Path(caminho)
    try:
        df = pd.read_csv(caminho, sep=None, engine="python", comment="#")
    except Exception as e:  # noqa: BLE001
        raise FormatoInvalido(f"não consegui ler '{caminho.name}' como tabela de texto: {e}") from e
    colunas = [str(c) for c in df.columns]
    if all(_e_numero(c) for c in colunas):
        raise FormatoInvalido("o arquivo não tem linha de cabeçalho com os nomes das colunas")
    ct = _achar(colunas, col_tempo, NOMES_TEMPO, True, "tempo")
    if col_brilho is not None:
        cb = _achar(colunas, col_brilho, (), True, "brilho")
        em_mag = bool(magnitudes) if magnitudes is not None else cb.lower().strip() in NOMES_MAG
    else:
        cb = _achar(colunas, None, NOMES_FLUXO, False, "fluxo")
        em_mag = False
        if cb is None or magnitudes:
            cm = _achar(colunas, None, NOMES_MAG, cb is None, "brilho (fluxo ou magnitude)")
            if cm is not None and (cb is None or magnitudes):
                cb, em_mag = cm, True
    ce = _achar(colunas, col_erro, NOMES_ERRO, False, "erro")

    t = pd.to_numeric(df[ct], errors="coerce").to_numpy(float)
    b = pd.to_numeric(df[cb], errors="coerce").to_numpy(float)
    e = pd.to_numeric(df[ce], errors="coerce").to_numpy(float) if ce else None
    n_lidos = int(t.size)
    ok = np.isfinite(t) & np.isfinite(b)
    if not em_mag:
        ok &= b > 0
    if e is not None:
        ok &= np.isfinite(e) & (e > 0)
    t, b = t[ok], b[ok]
    e = e[ok] if e is not None else None
    if t.size < 50:
        raise FormatoInvalido(f"só {t.size} medidas válidas; a busca de períodos precisa de pelo menos 50")
    ordem = np.argsort(t, kind="stable")
    t, b = t[ordem], b[ordem]
    e = e[ordem] if e is not None else None
    unicos = np.concatenate([[True], np.diff(t) > 0])
    t, b = t[unicos], b[unicos]
    e = e[unicos] if e is not None else None

    obs = []
    if em_mag:
        med = float(np.median(b))
        f = 10 ** (-0.4 * (b - med))
        ef = 0.4 * np.log(10) * e * f if e is not None else None
        obs.append(f"brilho lido em magnitudes (mediana {med:.3f}) e convertido para fluxo relativo")
    else:
        med = float(np.median(b))
        f = b / med
        ef = e / med if e is not None else None
    s = 1.4826 * float(np.median(np.abs(f - 1.0)))
    if s > 0:
        dentro = np.abs(f - 1.0) < CORTE_OUTLIER_SIGMAS * s
        if not dentro.all():
            obs.append(f"{int((~dentro).sum())} medida(s) a mais de {CORTE_OUTLIER_SIGMAS:g}σ da mediana foram descartadas")
            t, f = t[dentro], f[dentro]
            ef = ef[dentro] if ef is not None else None
    return SerieLida(tempo=t, fluxo=f, erro=ef, origem=caminho.name,
                     colunas={"tempo": ct, "brilho": cb, "erro": ce}, em_magnitudes=em_mag,
                     n_lidos=n_lidos, n_descartados=n_lidos - int(t.size), observacoes=obs)


def _e_numero(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def amostragem(t: np.ndarray) -> dict:
    """Quão contínua é a série: decide o teto de frequência e se os aliases de janela preocupam."""
    dt = np.diff(t)
    med = float(np.median(dt))
    base = float(np.ptp(t))
    cobertura = float(min(1.0, t.size * med / base)) if base > 0 else 0.0
    # Cadência regular (satélite): os intervalos são quase todos iguais. Em dados de solo eles
    # variam de minutos a dias, e é aí que nascem os aliases da janela de observação.
    p10, p90 = np.percentile(dt, [10, 90])
    regularidade = float(p90 / p10) if p10 > 0 else float("inf")
    return {"n_pontos": int(t.size), "baseline_d": base, "cadencia_mediana_d": med, "cobertura": cobertura,
            "razao_intervalos_p90_p10": regularidade,
            "densa": bool(cobertura >= COBERTURA_DENSA and regularidade < RAZAO_INTERVALOS_REGULAR)}


def analisar_serie(t: np.ndarray, fluxo: np.ndarray, erro: np.ndarray | None, cfg: Config,
                   instrumento: str = "não informado") -> dict:
    """Busca de períodos numa série qualquer. Devolve um dicionário pronto para JSON."""
    from argos.detect import analisar_lomb_scargle
    from argos.fourier import decompor
    from argos.vetting import verificar_periodo_duplo

    am = amostragem(t)
    cd = cfg.deteccao
    nyquist = 0.5 / am["cadencia_mediana_d"]
    # `detect.grade_frequencias` nunca passa de 0,5/cadência mediana; aqui o limite fica explícito.
    f_max = min(cd.freq_maxima_cd, nyquist)
    # a grade tem `sobreamostragem` pontos por 1/T: limita o teto para caber no orçamento
    teto_grade = MAX_PONTOS_GRADE / (cd.sobreamostragem * am["baseline_d"])
    notas = []
    if not am["densa"]:
        notas.append(f"série esparsa: a busca vai só até {f_max:.3f} ciclos/dia (cadência mediana de "
                     f"{am['cadencia_mediana_d']:.2f} d); períodos abaixo de {1 / f_max:.2f} d não foram procurados")
    if f_max > teto_grade:
        notas.append(f"teto de busca reduzido de {f_max:.2f} para {teto_grade:.2f} ciclos/dia para o periodograma caber "
                     f"na memória (série de {am['baseline_d']:.0f} dias); períodos abaixo de {1 / teto_grade:.3f} d não foram procurados")
        f_max = teto_grade
    indicadores = [{"codigo": "sem_testes_de_instrumento", "nivel": "medio",
                    "descricao": "Série de outro instrumento: não há teste de contaminação por vizinhas, de sistemáticas "
                                 "do detector nem de pixels. Um sinal aqui não é uma candidata"}]
    if not am["densa"]:
        indicadores.append({"codigo": "amostragem_esparsa", "nivel": "alto",
                            "descricao": "Medidas em intervalos irregulares ou com grandes lacunas: os aliases da janela "
                                         "de observação (1 dia, 1 ano) não são tratados e o período pode ser um alias do "
                                         "verdadeiro. Resultado apenas indicativo"})
    saida = {"instrumento": instrumento, "amostragem": am, "freq_max_cd": float(f_max), "notas": notas,
             "indicadores": indicadores, "situacao": "sem_deteccao", "periodo_d": None}
    ls = analisar_lomb_scargle(t, fluxo, erro, cd, f_max)
    saida["frequencias"] = (ls.como_dict().get("frequencias") or [])[:12]
    if ls.grade is not None:
        g, a = ls.grade, ls.amplitude_espectro
        cortes = np.linspace(0, len(g), 241).astype(int)
        saida["espectro"] = {"f_min": float(g[0]), "f_max": float(g[-1]),
                             "amplitude": [round(float(a[i:j].max()), 8) if j > i else 0.0 for i, j in zip(cortes[:-1], cortes[1:])]}
    if not ls.detectado:
        return saida
    f1 = ls.dominante
    ind, p = verificar_periodo_duplo(t, fluxo, f1.periodo, cfg.vetting)
    indicadores.append(ind.como_dict())
    s = max(f1.sigma_periodo, f1.sigma_periodo_bootstrap or 0.0)
    sigma = 2 * s if p != f1.periodo else s
    n_ciclos = am["baseline_d"] / p
    if n_ciclos < CICLOS_MINIMOS_PERIODO_FIRME:
        sigma = max(sigma, p * p / (4.0 * am["baseline_d"]))
        indicadores.append({"codigo": "poucos_ciclos", "nivel": "medio",
                            "descricao": f"Só {n_ciclos:.1f} ciclos observados: o período é conhecido a ±{sigma:.2f} d "
                                         "(resolução dos dados), não com a precisão do ajuste"})
    n_fase = 120
    idx = np.minimum((((t / p) % 1.0) * n_fase).astype(int), n_fase - 1)
    dobrada = [float(np.median(fluxo[idx == i])) if np.any(idx == i) else None for i in range(n_fase)]
    k = (int(np.argmin([v if v is not None else np.inf for v in dobrada])) - n_fase // 4) % n_fase
    saida.update({"situacao": "sinal", "periodo_d": float(p), "sigma_periodo_d": float(sigma), "amplitude": float(f1.amplitude),
                  "snr": float(f1.snr), "n_ciclos": float(n_ciclos),
                  "dobrada": [None if v is None else round(v, 6) for v in dobrada[k:] + dobrada[:k]],
                  "fourier": decompor(t, fluxo, p)})
    return saida


def analisar_arquivo(caminho: str | Path, cfg: Config, instrumento: str = "não informado", **leitura) -> dict:
    s = ler_serie(caminho, **leitura)
    r = analisar_serie(s.tempo, s.fluxo, s.erro, cfg, instrumento)
    r["arquivo"] = {"nome": s.origem, "colunas": s.colunas, "em_magnitudes": s.em_magnitudes, "linhas_lidas": s.n_lidos,
                    "linhas_descartadas": s.n_descartados, "observacoes": s.observacoes}
    return r
