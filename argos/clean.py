"""Tratamento fotométrico das curvas de luz.

Princípio: **marcar, não apagar**. Cada etapa produz uma máscara ou uma série
nova, e o registro (`etapas`) descreve exatamente o que foi feito. Os arquivos
FITS originais nunca são modificados.

Fundamentos
-----------
- *Fluxo* é a quantidade de luz (elétrons/s no detector) recebida da estrela.
  Normalizamos dividindo pela mediana: 1,0 = brilho médio; 0,99 = 1% mais fraco.
- *SAP* (Simple Aperture Photometry) soma os pixels da abertura. *PDCSAP*
  remove sistemáticas instrumentais e corrige a diluição por vizinhas — mas pode
  atenuar sinais astrofísicos longos (dias a semanas).
- *QUALITY*: máscara de bits por cadência indicando eventos instrumentais
  (momentum dumps, luz espalhada, Terra/Lua no campo, etc.).
- *Outliers*: raios cósmicos e artefatos criam pontos isolados, mas eclipses
  (quedas) e flares (subidas) são reais. Por isso não cortamos para baixo e
  apenas marcamos os pontos para cima.
- *Detrending* (remover tendências lentas) é um filtro passa-alta: atenua
  qualquer sinal com período comparável à janela. Desligado por padrão.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from argos.config import ConfigLimpeza

FATOR_MAD_SIGMA = 1.4826  # MAD → σ para distribuição normal


@dataclass
class CurvaProcessada:
    tempo: np.ndarray            # BTJD (BJD - 2457000), dias
    fluxo: np.ndarray            # normalizado (mediana = 1)
    erro: np.ndarray
    outlier: np.ndarray          # bool: marcado como outlier (excluído da análise, mantido nos dados)
    coluna: str                  # 'pdcsap_flux' ou 'sap_flux'
    setor: int | None
    etapas: list[dict[str, Any]] = field(default_factory=list)
    fluxo_tendencia: np.ndarray | None = None   # tendência removida, se houve detrending

    @property
    def validos(self) -> np.ndarray:
        return ~self.outlier

    def series_analise(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        v = self.validos
        return self.tempo[v], self.fluxo[v], self.erro[v]


# ---------------------------------------------------------------------------
# Funções elementares (arrays numpy)
# ---------------------------------------------------------------------------

def sigma_robusto(y: np.ndarray) -> float:
    """σ estimado pelo MAD: insensível aos próprios outliers e a eclipses raros."""
    return float(FATOR_MAD_SIGMA * np.median(np.abs(y - np.median(y))))


def normalizar(fluxo: np.ndarray, erro: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    med = float(np.nanmedian(fluxo))
    if not np.isfinite(med) or med <= 0:
        raise ValueError(f"Mediana do fluxo inválida para normalização: {med}")
    return fluxo / med, erro / med, med


def marcar_outliers(y: np.ndarray, sigma_sup: float, sigma_inf: float = 0.0) -> np.ndarray:
    """Marca pontos acima de med + sigma_sup·σ (e abaixo de med - sigma_inf·σ, se > 0).

    Para sinais de grande amplitude (ex.: RR Lyrae, 30–50% de variação) o σ
    robusto é dominado pela própria variabilidade, o que torna o corte ainda mais
    conservador — comportamento desejado.
    """
    med = np.median(y)
    s = sigma_robusto(y)
    if s == 0:
        return np.zeros(y.shape, bool)
    m = y > med + sigma_sup * s
    if sigma_inf > 0:
        m |= y < med - sigma_inf * s
    return m


def remover_tendencia(t: np.ndarray, y: np.ndarray, janela_d: float,
                      polyorder: int = 2, lacuna_d: float = 0.5) -> np.ndarray:
    """Tendência via filtro Savitzky-Golay aplicado por segmento contínuo.

    Segmentos são separados em lacunas > lacuna_d (o filtro não deve "atravessar"
    a lacuna de downlink). Retorna a tendência (dividir y por ela).
    """
    from scipy.signal import savgol_filter

    tendencia = np.ones_like(y)
    cad = float(np.median(np.diff(t)))
    cortes = np.where(np.diff(t) > lacuna_d)[0] + 1
    for seg in np.split(np.arange(t.size), cortes):
        n = int(round(janela_d / cad)) | 1   # ímpar
        if seg.size <= polyorder + 2:
            continue
        n = min(n, seg.size if seg.size % 2 else seg.size - 1)
        if n <= polyorder:
            continue
        tendencia[seg] = savgol_filter(y[seg], n, polyorder)
    return tendencia


def janela_minima(periodo_maximo_d: float, cfg: ConfigLimpeza) -> float:
    return cfg.fator_janela_periodo * periodo_maximo_d


# ---------------------------------------------------------------------------
# Máscara de qualidade TESS
# ---------------------------------------------------------------------------

def mascara_qualidade(quality: np.ndarray, bitmask: str | int) -> tuple[np.ndarray, dict[str, int]]:
    """Retorna (cadências_boas, contagem_por_flag) usando as definições do Lightkurve
    (`TessQualityFlags`), que seguem o SDPDD do TESS."""
    from lightkurve.utils import TessQualityFlags

    quality = np.asarray(quality, dtype=int)
    boas = TessQualityFlags.create_quality_mask(quality, bitmask=bitmask)
    contagem = {}
    for bit, nome in TessQualityFlags.STRINGS.items():
        n = int(np.sum((quality & bit) > 0))
        if n:
            contagem[nome] = n
    return boas, contagem


# ---------------------------------------------------------------------------
# Pipeline de limpeza para um LightCurve do Lightkurve
# ---------------------------------------------------------------------------

def preparar_curva(lc, coluna: str, cfg: ConfigLimpeza, quality_bitmask: str = "default") -> CurvaProcessada:
    """Aplica a sequência fixa: qualidade → NaN → normalização → outliers → (detrending).

    `lc` deve ter sido lido com quality_bitmask='none' para que a máscara seja
    aplicada (e contabilizada) aqui.
    """
    etapas: list[dict[str, Any]] = []
    t = np.asarray(lc.time.value, float)
    fluxo = np.asarray(lc[coluna].value, float)
    erro = np.asarray(lc[f"{coluna}_err"].value, float)
    n0 = t.size
    setor = lc.meta.get("SECTOR")

    boas, contagem = mascara_qualidade(lc.quality.value, quality_bitmask)
    etapas.append({"etapa": "mascara_qualidade", "bitmask": quality_bitmask, "n_entrada": n0,
                   "n_removidos": int((~boas).sum()), "flags_presentes": contagem})
    t, fluxo, erro = t[boas], fluxo[boas], erro[boas]

    finitos = np.isfinite(t) & np.isfinite(fluxo) & np.isfinite(erro)
    etapas.append({"etapa": "remocao_nan", "n_removidos": int((~finitos).sum())})
    t, fluxo, erro = t[finitos], fluxo[finitos], erro[finitos]
    if t.size == 0:
        raise ValueError(f"Nenhuma cadência válida após máscaras ({coluna}, setor {setor})")

    fluxo, erro, med = normalizar(fluxo, erro)
    etapas.append({"etapa": "normalizacao", "metodo": "mediana", "mediana_e_por_s": med})

    tendencia = None
    if cfg.detrending:
        tendencia = remover_tendencia(t, fluxo, cfg.janela_detrending_d)
        fluxo, erro = fluxo / tendencia, erro / tendencia
        etapas.append({"etapa": "detrending", "metodo": "savgol", "janela_d": cfg.janela_detrending_d,
                       "aviso": f"atenua sinais com P >~ {cfg.janela_detrending_d / cfg.fator_janela_periodo:.2f} d"})

    outlier = marcar_outliers(fluxo, cfg.outlier_sigma_superior, cfg.outlier_sigma_inferior)
    etapas.append({"etapa": "outliers", "metodo": "MAD", "sigma_superior": cfg.outlier_sigma_superior,
                   "sigma_inferior": cfg.outlier_sigma_inferior, "n_marcados": int(outlier.sum()),
                   "politica": "marcados e excluídos da análise; preservados nos dados"})

    return CurvaProcessada(tempo=t, fluxo=fluxo, erro=erro, outlier=outlier, coluna=coluna,
                           setor=int(setor) if setor is not None else None, etapas=etapas,
                           fluxo_tendencia=tendencia)
