"""Análise de pixels: o sinal periódico vem mesmo da estrela-alvo?

Problema
--------
Um pixel do TESS cobre 21"; a abertura fotométrica soma vários. A curva de luz
de um alvo pode carregar o sinal de uma vizinha (contaminação). O argumento de
conservação de fluxo (`vizinhanca.py`) só exclui vizinhas fracas demais; entre
as que sobram, apenas os pixels decidem.

Método (três medidas independentes, todas sobre os pixels reais do TPF/FFI)
--------------------------------------------------------------------------
1. **Imagem do sinal** (generalização da imagem de diferença). Dobra-se a curva
   da abertura no período medido e monta-se um gabarito empírico m(t) da forma do
   sinal (fração do fluxo). Em CADA pixel, ajusta-se por mínimos quadrados
   F_pix(t) = c_pix · m(t) + linha de base lenta. A imagem c_pix mostra onde o
   sinal está, com o sinal da fase: uma fonte única produz uma mancha com a
   forma da PRF. Para um trânsito/eclipse em caixa, c_pix é exatamente a imagem
   "fora menos dentro do evento" (Bryson et al. 2013, PASP 125, 889; Twicken et
   al. 2018, PASP 130, 064502); para uma senoide, é o mapa de amplitude na fase
   do sinal, como no TESS-Localize (Higgins & Bell 2023, AJ 165, 141).
   O gabarito de cada bloco de tempo é construído com os OUTROS blocos (validação
   cruzada): assim o ruído da própria abertura não "puxa" o sinal para o alvo.
2. **Localização por PRF.** Ajusta-se à imagem do sinal o modelo de resposta de
   pixel do TESS (arquivos oficiais no MAST, pacote TESS_PRF) com posição livre.
   O referencial é amarrado ao Gaia: a imagem média é ajustada pela soma das PRFs
   de todas as fontes Gaia do recorte, com um deslocamento global livre (corrige
   o erro de alguns segundos de arco do WCS do TESS).
   Incerteza: jackknife sobre blocos de tempo (inclui ruído correlacionado);
   piso sistemático configurável. Nunca se usa só o erro formal sem avisar.
3. **Deslocamento do centroide** (teste clássico de movimento do centroide):
   regride-se o centroide ponderado pelo fluxo da abertura contra a variação
   fracionária do fluxo. Se só a fonte s varia, c(t) − c̄ ≈ (ΔF/F)·(p_s − c̄),
   logo p_s = c̄ + inclinação. É viesado para dentro da abertura (truncamento),
   por isso entra só como indicador informativo.

Veredito por setor e combinado (posições em segundos de arco, leste/norte,
relativas ao alvo no Gaia):
  pixels_no_alvo       fonte compatível (3σ, 2D) com o alvo e com nenhuma vizinha capaz
  pixels_em_vizinha    incompatível com o alvo e compatível com uma vizinha capaz
  pixels_fora_do_alvo  incompatível com o alvo e com qualquer fonte capaz catalogada
  pixels_inconclusivo  sinal fraco na imagem, ajuste ruim, poucos blocos, ou a
                       posição não separa o alvo de uma vizinha capaz

Este módulo não decide status sozinho: produz um indicador. A regra que o usa
fica em `varredura.decidir_status`.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from argos.config import Config
from argos.logs import obter_logger

log = obter_logger("pixels")

PIXEL_TESS_ARCSEC = 21.0
# χ² com 2 graus de liberdade para 3σ (probabilidade 0,9973): 11,83.
CHI2_3SIGMA_2D = 11.829


# ---------------------------------------------------------------------------
# Parâmetros (com justificativa). Ficam aqui até a seção [pixels] entrar em config.py.
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ConfigPixels:
    # Recorte de FFI (TESScut) quando não há TPF de 2 min: 15×15 px = 5,2' cobre a
    # PRF inteira do alvo (~95% da luz em 3×3 px) e as vizinhas até ~2,5'.
    tamanho_recorte_ffi: int = 15
    # Preferência de produto: TPF do SPOC (2 min, fundo já subtraído) e, se não houver, FFI.
    autor_tpf: str = "SPOC"
    # Lacuna que separa segmentos (órbitas do TESS têm lacunas de ~1 d no downlink).
    lacuna_segmento_d: float = 0.5
    # Linha de base lenta por segmento: polinômios de Legendre de ordem até `ordem_base_max`,
    # limitada para que a escala da linha de base seja ≥ fator × período (não absorve o sinal).
    ordem_base_max: int = 3
    fator_escala_base: float = 3.0
    # Blocos de tempo para validação cruzada e jackknife: cada bloco com ≥ 2 ciclos,
    # no máximo 4 blocos por segmento (blocos de ~3 d para sinais rápidos).
    ciclos_min_por_bloco: float = 2.0
    max_blocos_por_segmento: int = 4
    # Jackknife precisa de pelo menos 3 blocos; abaixo disso usa-se o erro formal × inflação
    # (e o resultado é marcado como "erro formal").
    n_blocos_min: int = 3
    fator_inflacao_erro_formal: float = 3.0
    # Bins de fase do gabarito: largura ≤ 30 min (resolve eclipses de horas) e ≥ 10 pontos por bin.
    largura_bin_fase_max_min: float = 30.0
    pontos_min_por_bin: int = 10
    n_bins_fase_min: int = 20
    n_bins_fase_max: int = 400
    # Abaixo deste S/N da amplitude ajustada na imagem, a localização não é confiável.
    snr_imagem_min: float = 5.0
    # Piso sistemático da posição: 0,1 px ≈ 2" (precisão típica de registro com PRF no TESS;
    # Higgins & Bell 2023 relatam localização a ~0,1 px para sinais fortes).
    sigma_piso_pix: float = 0.1
    # Modelo de PRF: "tess" (arquivos oficiais do MAST via TESS_PRF) ou "gauss" (só para testes).
    prf: str = "tess"
    sigma_gauss_pix: float = 0.75
    # Fontes Gaia usadas no registro do referencial: até este Δmag do alvo.
    delta_mag_registro: float = 6.0
    # Fluxo de fundo para FFI (não subtraído no TESScut): mediana, por cadência, dos pixels
    # abaixo deste percentil da imagem média.
    percentil_fundo: float = 30.0
    # Raio usado para somar a luz que dilui o sinal na abertura (mesmo de [catalogos]: 2 px).
    raio_abertura_arcsec: float = 42.0
    # Identificação do alvo no Gaia DR4: se falhar com os critérios da confirmação (3", 1,5 mag),
    # tenta de novo com estes, mais folgados, e registra que foi folgado.
    # Sem critério de brilho na 2ª tentativa (99 mag): o TIC pode ter magnitude errada. Caso real:
    # RR Lyr = TIC 159717514 tem Tmag 16,6 no TIC, mas é a fonte Gaia DR4 de G = 7,65 a 3,9".
    raio_gaia_folgado_arcsec: float = 6.0
    tolerancia_mag_folgada: float = 99.0
    # Saturação: o TESS satura por volta de Tmag 6,8 (pico de variáveis brilhantes ainda mais fundo).
    # A PRF não modela a coluna de carga sangrada, então a posição ajustada fica enviesada quando há
    # fonte capaz mais brilhante que isto no recorte. Caso real: recorte FFI a 30" de RR Lyr
    # (G = 7,65) colocou o sinal a 11,7" de RR Lyr. Margem de ~1 mag sobre o limite nominal.
    g_saturacao: float = 7.8


# ---------------------------------------------------------------------------
# Dados de pixels
# ---------------------------------------------------------------------------

@dataclass
class DadosPixels:
    tempo: np.ndarray          # BTJD, (n,)
    fluxo: np.ndarray          # e-/s, (n, ny, nx)
    erro: np.ndarray           # e-/s, (n, ny, nx)
    abertura: np.ndarray       # bool (ny, nx)
    wcs: object                # astropy WCS do recorte (pixel 0-based, centros inteiros)
    setor: int
    camera: int
    ccd: int
    coluna0: int               # coluna do CCD do pixel [.., 0]
    linha0: int                # linha do CCD do pixel [0, ..]
    origem: str                # "TPF SPOC 120 s" ou "FFI TESScut"
    caminho: str = ""
    sha256: str = ""
    fundo_subtraido: bool = True

    @property
    def forma(self) -> tuple[int, int]:
        return self.fluxo.shape[1], self.fluxo.shape[2]


def _sha256(caminho: Path) -> str:
    from argos.download import sha256_arquivo
    return sha256_arquivo(caminho)


def de_tpf(tpf, caminho: str = "", origem: str = "") -> DadosPixels:
    """Converte um TargetPixelFile do Lightkurve (já com máscara de qualidade aplicada)."""
    fluxo = np.asarray(tpf.flux.value, dtype=float)
    erro = np.asarray(tpf.flux_err.value, dtype=float)
    t = np.asarray(tpf.time.value, dtype=float)
    # Cadências inválidas: tempo não finito ou imagem inteira sem dados.
    ok = np.isfinite(t) & np.any(np.isfinite(fluxo), axis=(1, 2))
    fluxo, erro, t = fluxo[ok], erro[ok], t[ok]
    eh_ffi = "tesscut" in str(caminho).lower() or "astrocut" in str(caminho).lower() or origem.startswith("FFI")
    mascara = None if eh_ffi else getattr(tpf, "pipeline_mask", None)
    abertura = np.asarray(mascara, dtype=bool) if mascara is not None else np.zeros(fluxo.shape[1:], dtype=bool)
    # FFI (ou TPF sem máscara): abertura vazia aqui, definida depois em torno do alvo.
    d = DadosPixels(tempo=t, fluxo=fluxo, erro=erro, abertura=abertura, wcs=tpf.wcs, setor=int(tpf.sector),
                    camera=int(tpf.camera), ccd=int(tpf.ccd), coluna0=int(tpf.column), linha0=int(tpf.row),
                    origem=origem or ("FFI TESScut" if eh_ffi else "TPF SPOC"), caminho=str(caminho),
                    fundo_subtraido=not eh_ffi)
    if caminho and Path(caminho).exists():
        d.sha256 = _sha256(Path(caminho))
    return d


def obter_pixels(tic: int, setor: int, cfg: Config, cp: ConfigPixels | None = None) -> DadosPixels:
    """TPF de 2 min do SPOC, se existir; senão, recorte da FFI pelo TESScut. Com cache em
    <dados>/raw/pixels. Falha de rede levanta ErroAquisicao (nunca vira "sem sinal")."""
    import lightkurve as lk

    from argos.download import ErroAquisicao, SemDados, _com_retentativas

    cp = cp or ConfigPixels()
    pasta = cfg.diretorio_dados / "raw" / "pixels"
    pasta.mkdir(parents=True, exist_ok=True)
    alvo = f"TIC {tic}"
    sr = _com_retentativas(lambda: lk.search_targetpixelfile(alvo, sector=setor, author=cp.autor_tpf),
                           f"busca de TPF '{alvo}' setor {setor}")
    linhas = [i for i in range(len(sr)) if str(sr.table["target_name"][i]).strip() == str(tic)]
    # Cadência mais próxima de 120 s (20 s evitada: 6× maior sem ganho aqui).
    linhas.sort(key=lambda i: abs(float(sr.table["exptime"][i]) - 120.0) + (1e4 if float(sr.table["exptime"][i]) < 100 else 0))
    if linhas:
        i = linhas[0]
        tpf = _com_retentativas(lambda: sr[i].download(download_dir=str(pasta), quality_bitmask="default"),
                                f"download de TPF '{alvo}' setor {setor}")
        if tpf is None:
            raise ErroAquisicao(f"download de TPF de '{alvo}' setor {setor} retornou vazio")
        return de_tpf(tpf, tpf.path, f"TPF {cp.autor_tpf} {float(sr.table['exptime'][i]):.0f} s")
    sc = _com_retentativas(lambda: lk.search_tesscut(alvo, sector=setor), f"busca TESScut '{alvo}' setor {setor}")
    if len(sc) == 0:
        raise SemDados(f"'{alvo}' não tem TPF nem FFI no setor {setor}")
    tpf = _com_retentativas(lambda: sc[0].download(cutout_size=cp.tamanho_recorte_ffi, download_dir=str(pasta),
                                                   quality_bitmask="default"),
                            f"download TESScut '{alvo}' setor {setor}")
    if tpf is None:
        raise ErroAquisicao(f"TESScut de '{alvo}' setor {setor} retornou vazio")
    return de_tpf(tpf, tpf.path, "FFI TESScut")


# ---------------------------------------------------------------------------
# Modelos de PRF (convenção: coordenadas de pixel 0-based, inteiro = centro do pixel)
# ---------------------------------------------------------------------------

class PRFGauss:
    """PRF gaussiana integrada no pixel. Só para testes e diagnóstico: a PRF real do TESS
    é assimétrica e varia no detector."""

    def __init__(self, sigma_pix: float = 0.75, superamostra: int = 9):
        self.sigma = sigma_pix
        self.s = superamostra

    def locate(self, col: float, lin: float, forma: tuple[int, int]) -> np.ndarray:
        ny, nx = forma
        off = (np.arange(self.s) + 0.5) / self.s - 0.5
        xs = (np.arange(nx)[:, None] + off[None, :]).ravel()
        ys = (np.arange(ny)[:, None] + off[None, :]).ravel()
        gx = np.exp(-0.5 * ((xs - col) / self.sigma) ** 2).reshape(nx, self.s).mean(axis=1)
        gy = np.exp(-0.5 * ((ys - lin) / self.sigma) ** 2).reshape(ny, self.s).mean(axis=1)
        img = np.outer(gy, gx)
        return img / (2 * np.pi * self.sigma**2)


def criar_prf(d: DadosPixels, cp: ConfigPixels):
    if cp.prf == "gauss":
        return PRFGauss(cp.sigma_gauss_pix)
    from PRF import TESS_PRF   # pacote TESS_PRF (Bell & Higgins); baixa os modelos do MAST

    ny, nx = d.forma
    return TESS_PRF(d.camera, d.ccd, d.setor, d.coluna0 + nx / 2.0, d.linha0 + ny / 2.0)


# ---------------------------------------------------------------------------
# Peças do método
# ---------------------------------------------------------------------------

def segmentos(t: np.ndarray, lacuna_d: float) -> np.ndarray:
    """Rótulo de segmento (órbita) de cada ponto."""
    return np.concatenate([[0], np.cumsum(np.diff(t) > lacuna_d)]).astype(int)


def blocos_tempo(t: np.ndarray, periodo: float, cp: ConfigPixels) -> np.ndarray:
    """Rótulo de bloco de cada ponto: cada segmento dividido em blocos de ≥ N ciclos."""
    seg = segmentos(t, cp.lacuna_segmento_d)
    rot = np.zeros(t.size, dtype=int)
    prox = 0
    for s in np.unique(seg):
        m = seg == s
        ts = t[m]
        n = int(np.clip(np.floor(np.ptp(ts) / (cp.ciclos_min_por_bloco * periodo)), 1, cp.max_blocos_por_segmento))
        bordas = np.linspace(ts.min(), ts.max() + 1e-9, n + 1)
        rot[m] = prox + np.clip(np.searchsorted(bordas, ts, side="right") - 1, 0, n - 1)
        prox += n
    return rot


def matriz_base(t: np.ndarray, periodo: float, cp: ConfigPixels) -> np.ndarray:
    """Regressoras da linha de base lenta: Legendre por segmento, ordem limitada pelo período."""
    seg = segmentos(t, cp.lacuna_segmento_d)
    cols = []
    for s in np.unique(seg):
        m = seg == s
        ts = t[m]
        L = max(np.ptp(ts), 1e-6)
        ordem = int(np.clip(np.floor(L / (cp.fator_escala_base * periodo)), 0, cp.ordem_base_max))
        x = 2 * (t - ts.min()) / L - 1
        for k in range(ordem + 1):
            c = np.zeros(t.size)
            c[m] = np.polynomial.legendre.legval(x[m], [0] * k + [1])
            cols.append(c)
    return np.column_stack(cols)


def remover_base(y: np.ndarray, B: np.ndarray) -> np.ndarray:
    coef, *_ = np.linalg.lstsq(B, y, rcond=None)
    return y - B @ coef


def n_bins_fase(n_pontos: int, periodo: float, cp: ConfigPixels) -> int:
    por_largura = periodo * 1440.0 / cp.largura_bin_fase_max_min
    por_pontos = n_pontos / cp.pontos_min_por_bin
    return int(np.clip(min(por_largura, por_pontos), cp.n_bins_fase_min, cp.n_bins_fase_max))


def gabarito(fase: np.ndarray, y: np.ndarray, n_bins: int) -> np.ndarray:
    """Forma média do sinal por bin de fase (mediana), média zero; bins vazios = 0."""
    idx = np.minimum((fase * n_bins).astype(int), n_bins - 1)
    g = np.zeros(n_bins)
    for i in range(n_bins):
        v = y[idx == i]
        g[i] = np.median(v) if v.size else np.nan
    if np.all(np.isnan(g)):
        return np.zeros(n_bins)
    # Preenche bins vazios por interpolação circular.
    ok = np.isfinite(g)
    if not ok.all():
        x = np.arange(n_bins)
        g = np.interp(x, x[ok], g[ok], period=n_bins)
    return g - np.mean(g)


def gabarito_validacao_cruzada(t: np.ndarray, y_frac: np.ndarray, periodo: float, t0: float,
                               blocos: np.ndarray, cp: ConfigPixels) -> tuple[np.ndarray, bool]:
    """m(t): para cada bloco, gabarito construído com os OUTROS blocos (evita viés para a abertura).
    Com um bloco só, usa todos os dados e devolve validado=False."""
    fase = ((t - t0) / periodo) % 1.0
    nb = n_bins_fase(t.size, periodo, cp)
    m = np.zeros(t.size)
    ub = np.unique(blocos)
    if ub.size < 2:
        g = gabarito(fase, y_frac, nb)
        return g[np.minimum((fase * nb).astype(int), nb - 1)], False
    for b in ub:
        dentro = blocos == b
        g = gabarito(fase[~dentro], y_frac[~dentro], nb)
        m[dentro] = g[np.minimum((fase[dentro] * nb).astype(int), nb - 1)]
    return m, True


def imagem_do_sinal(fluxo2d: np.ndarray, m: np.ndarray, B: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Regressão por pixel F = c·m + B·β. Devolve c (por pixel) e o erro formal de c."""
    X = np.column_stack([m, B])
    XtX_inv = np.linalg.pinv(X.T @ X)
    coef = XtX_inv @ (X.T @ fluxo2d)
    resid = fluxo2d - X @ coef
    dof = max(X.shape[0] - X.shape[1], 1)
    s2 = np.sum(resid**2, axis=0) / dof
    return coef[0], np.sqrt(s2 * XtX_inv[0, 0])


@dataclass
class AjustePRF:
    col: float
    lin: float
    amplitude: float
    fundo: float
    sigma_col: float          # erro formal
    sigma_lin: float
    sigma_amplitude: float
    chi2_red: float
    sucesso: bool
    motivo: str = ""


def ajustar_prf(img: np.ndarray, erro: np.ndarray, prf, inicio: tuple[float, float] | None = None) -> AjustePRF:
    """img ≈ A·PRF(col, lin) + b, com (col, lin) livres e (A, b) lineares (projeção variável)."""
    from scipy.optimize import least_squares

    ny, nx = img.shape
    ok = np.isfinite(img) & np.isfinite(erro) & (erro > 0)
    if ok.sum() < 6:
        return AjustePRF(np.nan, np.nan, np.nan, np.nan, np.inf, np.inf, np.inf, np.inf, False, "pixels válidos insuficientes")
    w = 1.0 / erro[ok]
    y = img[ok]

    def lineares(p):
        mod = prf.locate(p[0], p[1], (ny, nx))[ok]
        X = np.column_stack([mod, np.ones_like(mod)]) * w[:, None]
        coef, *_ = np.linalg.lstsq(X, y * w, rcond=None)
        return coef, mod

    def resid(p):
        coef, mod = lineares(p)
        return (y - coef[0] * mod - coef[1]) * w

    if inicio is None:
        suave = np.where(ok, img, 0.0)
        j = int(np.argmax(suave))
        inicio = (float(j % nx), float(j // nx))
    try:
        r = least_squares(resid, x0=np.array(inicio, float), bounds=([-0.5, -0.5], [nx - 0.5, ny - 0.5]),
                          diff_step=1e-3)
    except Exception as e:  # noqa: BLE001
        return AjustePRF(np.nan, np.nan, np.nan, np.nan, np.inf, np.inf, np.inf, np.inf, False, f"ajuste falhou: {e}")
    coef, mod = lineares(r.x)
    dof = max(int(ok.sum()) - 4, 1)
    chi2_red = float(np.sum(r.fun**2) / dof)
    # Covariância formal completa (4 parâmetros), escalada pelo χ² reduzido quando > 1.
    eps = 1e-3

    def modelo_completo(q):
        return (q[2] * prf.locate(q[0], q[1], (ny, nx))[ok] + q[3]) * w

    q0 = np.array([r.x[0], r.x[1], coef[0], coef[1]])
    J = np.empty((y.size, 4))
    for k in range(4):
        dq = np.zeros(4)
        dq[k] = eps if k < 2 else max(abs(q0[k]) * 1e-4, 1e-6)
        J[:, k] = (modelo_completo(q0 + dq) - modelo_completo(q0 - dq)) / (2 * dq[k])
    cov = np.linalg.pinv(J.T @ J) * max(chi2_red, 1.0)
    s = np.sqrt(np.clip(np.diag(cov), 0, None))
    return AjustePRF(float(r.x[0]), float(r.x[1]), float(coef[0]), float(coef[1]), float(s[0]), float(s[1]),
                     float(s[2]), chi2_red, bool(r.success), r.message if not r.success else "")


def ajustar_varias_prf(img: np.ndarray, erro: np.ndarray, prf, posicoes: list[tuple[float, float]]) -> dict:
    """Ajuste com posição FIXA em cada fonte candidata (só amplitude e fundo livres): χ² de cada hipótese."""
    ny, nx = img.shape
    ok = np.isfinite(img) & np.isfinite(erro) & (erro > 0)
    w = 1.0 / erro[ok]
    y = img[ok]
    chi2 = []
    for c, l in posicoes:
        mod = prf.locate(c, l, (ny, nx))[ok]
        X = np.column_stack([mod, np.ones_like(mod)]) * w[:, None]
        coef, *_ = np.linalg.lstsq(X, y * w, rcond=None)
        chi2.append(float(np.sum((y * w - X @ coef) ** 2)))
    return {"chi2": chi2}


def registrar_referencial(imagem_media: np.ndarray, erro_media: np.ndarray, prf,
                          fontes_pix: list[tuple[float, float, float]]) -> dict:
    """Ajusta a imagem média como Σ f_j·PRF(x_j + dx, y_j + dy) + b, com fluxos relativos f_j
    fixos (Gaia G), escala, fundo e deslocamento (dx, dy) livres. Corrige o erro do WCS."""
    from scipy.optimize import least_squares

    ny, nx = imagem_media.shape
    ok = np.isfinite(imagem_media) & np.isfinite(erro_media) & (erro_media > 0)
    if not fontes_pix or ok.sum() < 6:
        return {"dx": 0.0, "dy": 0.0, "registrado": False, "motivo": "sem fontes ou pixels"}
    w = 1.0 / np.maximum(erro_media[ok], 1e-9)
    y = imagem_media[ok]

    def modelo(p):
        soma = np.zeros((ny, nx))
        for (x, yy, f) in fontes_pix:
            if -3 < x + p[0] < nx + 2 and -3 < yy + p[1] < ny + 2:
                soma += f * prf.locate(x + p[0], yy + p[1], (ny, nx))
        return soma[ok]

    def resid(p):
        mod = modelo(p)
        X = np.column_stack([mod, np.ones_like(mod)]) * w[:, None]
        coef, *_ = np.linalg.lstsq(X, y * w, rcond=None)
        return y * w - X @ coef

    try:
        r = least_squares(resid, x0=[0.0, 0.0], bounds=([-2.0, -2.0], [2.0, 2.0]), diff_step=1e-3)
    except Exception as e:  # noqa: BLE001
        return {"dx": 0.0, "dy": 0.0, "registrado": False, "motivo": f"ajuste falhou: {e}"}
    return {"dx": float(r.x[0]), "dy": float(r.x[1]), "registrado": bool(r.success),
            "motivo": "" if r.success else str(r.message)}


def centroide_movimento(fluxo2d: np.ndarray, forma: tuple[int, int], abertura: np.ndarray, m: np.ndarray,
                        B: np.ndarray) -> dict:
    """Teste de movimento do centroide: p_s = c̄ + d c / d(ΔF/F). Viesado para dentro da abertura."""
    ny, nx = forma
    yy, xx = np.mgrid[0:ny, 0:nx]
    a = abertura.ravel()
    F = fluxo2d[:, a]
    tot = np.nansum(F, axis=1)
    cx = np.nansum(F * xx.ravel()[a], axis=1) / tot
    cy = np.nansum(F * yy.ravel()[a], axis=1) / tot
    frac = tot / np.nanmedian(tot) - 1.0
    ff = remover_base(frac, B)
    mm = remover_base(m, B)
    res = {}
    # Inclinação de c contra a parte periódica de ΔF/F (projeção no gabarito: menos ruído).
    for nome, c in (("col", cx), ("lin", cy)):
        cc = remover_base(c, B)
        k_f = float(np.dot(ff, mm) / np.dot(mm, mm))          # ΔF/F por unidade de m
        k_c = float(np.dot(cc, mm) / np.dot(mm, mm))          # Δc por unidade de m
        resid = cc - k_c * mm
        s_kc = float(np.std(resid) / np.sqrt(np.dot(mm, mm)))
        incl = k_c / k_f if k_f != 0 else np.nan
        res[nome] = {"centro": float(np.nanmedian(c)), "inclinacao_pix": float(incl),
                     "sigma_pix": float(abs(s_kc / k_f)) if k_f else np.inf,
                     "fonte_pix": float(np.nanmedian(c) + incl)}
    return res


def abertura_em_torno(imagem_media: np.ndarray, col: float, lin: float, raio_pix: float = 2.0) -> np.ndarray:
    """Abertura para FFI: pixels a ≤ raio do alvo e acima da mediana da imagem."""
    ny, nx = imagem_media.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    perto = np.hypot(xx - col, yy - lin) <= raio_pix
    return perto & (imagem_media > np.nanmedian(imagem_media))


def subtrair_fundo(fluxo: np.ndarray, percentil: float) -> np.ndarray:
    media = np.nanmedian(fluxo, axis=0)
    fundo_pix = media <= np.nanpercentile(media, percentil)
    f = np.nanmedian(fluxo[:, fundo_pix], axis=1)
    return fluxo - f[:, None, None]


# ---------------------------------------------------------------------------
# Análise de um setor
# ---------------------------------------------------------------------------

@dataclass
class FonteCatalogo:
    nome: str                  # "alvo" ou source_id do Gaia
    ra: float
    dec: float
    g_mag: float | None
    capaz: bool | None         # pode produzir o sinal (conservação de fluxo)? None = não avaliado
    eh_alvo: bool = False
    pmra: float | None = None  # mas/ano (Gaia DR4, época 2017,5)
    pmdec: float | None = None


JD_GAIA_DR4 = 2457936.875      # J2017,5: época de referência das posições do Gaia DR4
BTJD0 = 2457000.0


def propagar(fontes: list[FonteCatalogo], btjd: float) -> list[FonteCatalogo]:
    """Leva as posições do Gaia DR4 (J2017,5) para a época da observação com o movimento próprio.
    Necessário para estrelas rápidas: CM Dra anda ~2,3"/ano, ou seja ~5" entre 2017,5 e o setor 16."""
    from dataclasses import replace
    dt = (btjd + BTJD0 - JD_GAIA_DR4) / 365.25
    out = []
    for f in fontes:
        if f.pmra is not None and f.pmdec is not None and np.isfinite(f.pmra) and np.isfinite(f.pmdec):
            f = replace(f, ra=f.ra + f.pmra * dt / 3.6e6 / np.cos(np.radians(f.dec)), dec=f.dec + f.pmdec * dt / 3.6e6)
        out.append(f)
    return out


@dataclass
class ResultadoSetor:
    setor: int
    origem: str
    caminho: str
    sha256: str
    veredito: str
    motivo: str
    n_blocos: int
    validacao_cruzada: bool
    erro_tipo: str                       # "jackknife" ou "formal×inflação"
    snr_imagem: float | None = None
    fonte_pix: tuple[float, float] | None = None
    sigma_pix: tuple[float, float] | None = None
    fonte_leste_norte_arcsec: tuple[float, float] | None = None   # relativo ao alvo
    sigma_leste_norte_arcsec: tuple[float, float] | None = None
    distancias: list[dict] = field(default_factory=list)
    registro: dict | None = None
    centroide: dict | None = None
    chi2_hipoteses: dict | None = None
    imagem_sinal: list | None = None
    imagem_media: list | None = None
    alvo_pix: tuple[float, float] | None = None

    def como_dict(self) -> dict:
        return asdict(self)


def _offset_leste_norte(wcs, col: float, lin: float, ref_ra: float, ref_dec: float) -> tuple[float, float]:
    ra, dec = wcs.pixel_to_world_values(col, lin)
    de = (float(ra) - ref_ra) * np.cos(np.radians(ref_dec)) * 3600.0
    dn = (float(dec) - ref_dec) * 3600.0
    return de, dn


def _jacobiano_arcsec(wcs, col: float, lin: float, ref_dec: float) -> np.ndarray:
    """d(leste, norte)/d(col, lin) em arcsec/pixel."""
    h = 0.01
    e0 = np.array(wcs.pixel_to_world_values(col, lin), float)
    ex = np.array(wcs.pixel_to_world_values(col + h, lin), float)
    ey = np.array(wcs.pixel_to_world_values(col, lin + h), float)
    c = np.cos(np.radians(ref_dec)) * 3600.0
    J = np.array([[(ex[0] - e0[0]) * c / h, (ey[0] - e0[0]) * c / h],
                  [(ex[1] - e0[1]) * 3600.0 / h, (ey[1] - e0[1]) * 3600.0 / h]])
    return J


def analisar_setor(d: DadosPixels, periodo: float, t0: float, fontes: list[FonteCatalogo],
                   cp: ConfigPixels | None = None, prf=None) -> ResultadoSetor:
    """Imagem do sinal, localização por PRF, jackknife e veredito, para UM setor."""
    cp = cp or ConfigPixels()
    prf = prf or criar_prf(d, cp)
    ny, nx = d.forma
    fluxo = d.fluxo if d.fundo_subtraido else subtrair_fundo(d.fluxo, cp.percentil_fundo)
    # Pixels com qualquer NaN ficam fora (colunas inteiras do 2D).
    f2 = fluxo.reshape(fluxo.shape[0], -1)
    e2 = d.erro.reshape(d.erro.shape[0], -1)
    pix_ok = np.all(np.isfinite(f2), axis=0)
    t = d.tempo
    fontes = propagar(fontes, float(np.median(t)))
    alvo = next(f for f in fontes if f.eh_alvo)
    col_a, lin_a = (float(v) for v in d.wcs.world_to_pixel_values(alvo.ra, alvo.dec))
    media = np.nanmedian(fluxo, axis=0)
    erro_media = np.sqrt(np.nanmedian(d.erro**2, axis=0) / max(t.size, 1))

    # Registro do referencial com o Gaia (deslocamento global do WCS).
    fontes_pix = []
    for f in fontes:
        if f.g_mag is None or alvo.g_mag is None or f.g_mag - alvo.g_mag > cp.delta_mag_registro:
            continue
        x, y = (float(v) for v in d.wcs.world_to_pixel_values(f.ra, f.dec))
        fontes_pix.append((x, y, 10 ** (-0.4 * (f.g_mag - alvo.g_mag))))
    reg = registrar_referencial(media, erro_media, prf, fontes_pix)
    dx, dy = reg["dx"], reg["dy"]

    def pix_de(f: FonteCatalogo) -> tuple[float, float]:
        x, y = (float(v) for v in d.wcs.world_to_pixel_values(f.ra, f.dec))
        return x + dx, y + dy

    col_a, lin_a = col_a + dx, lin_a + dy
    abertura = d.abertura if d.abertura.any() else abertura_em_torno(media, col_a, lin_a)
    abertura = abertura & pix_ok.reshape(ny, nx)
    base = ResultadoSetor(setor=d.setor, origem=d.origem, caminho=d.caminho, sha256=d.sha256,
                          veredito="pixels_inconclusivo", motivo="", n_blocos=0, validacao_cruzada=False,
                          erro_tipo="", registro=reg, alvo_pix=(col_a, lin_a),
                          imagem_media=np.round(np.where(np.isfinite(media), media, 0.0), 3).tolist())
    if abertura.sum() < 1 or t.size < 100:
        base.motivo = "abertura vazia ou cadências insuficientes"
        return base

    B = matriz_base(t, periodo, cp)
    ap = np.nansum(f2[:, abertura.ravel()], axis=1)
    y_frac = remover_base(ap / np.nanmedian(ap) - 1.0, B)
    blocos = blocos_tempo(t, periodo, cp)
    m, validado = gabarito_validacao_cruzada(t, y_frac, periodo, t0, blocos, cp)
    if np.allclose(m, 0):
        base.motivo = "gabarito do sinal nulo"
        return base
    base.validacao_cruzada = validado
    fontes = capacidade_pela_amplitude(fontes, t, y_frac, periodo, t0, cp)

    c, sc = imagem_do_sinal(f2[:, pix_ok], m, B)
    img = np.full(ny * nx, np.nan); img[pix_ok] = c
    err = np.full(ny * nx, np.nan); err[pix_ok] = sc
    img, err = img.reshape(ny, nx), err.reshape(ny, nx)
    base.imagem_sinal = np.round(np.where(np.isfinite(img), img, 0.0), 4).tolist()
    aj = ajustar_prf(img, err, prf)
    if not aj.sucesso or not np.isfinite(aj.col):
        base.motivo = f"ajuste de PRF à imagem do sinal falhou ({aj.motivo})"
        return base
    snr = aj.amplitude / aj.sigma_amplitude if aj.sigma_amplitude > 0 else 0.0
    base.snr_imagem = float(snr)
    if aj.amplitude <= 0:
        base.motivo = "amplitude ajustada negativa na imagem do sinal (gabarito sem sinal coerente)"
        return base

    # Incerteza: jackknife sobre blocos (cada repetição deixa um bloco de fora).
    ub = np.unique(blocos)
    base.n_blocos = int(ub.size)
    sig_c, sig_l = aj.sigma_col * cp.fator_inflacao_erro_formal, aj.sigma_lin * cp.fator_inflacao_erro_formal
    base.erro_tipo = "formal×inflação"
    if ub.size >= cp.n_blocos_min:
        jc, jl = [], []
        for b in ub:
            fora = blocos != b
            cj, scj = imagem_do_sinal(f2[fora][:, pix_ok], m[fora], B[fora])
            ij = np.full(ny * nx, np.nan); ij[pix_ok] = cj
            ej = np.full(ny * nx, np.nan); ej[pix_ok] = scj
            a2 = ajustar_prf(ij.reshape(ny, nx), ej.reshape(ny, nx), prf, inicio=(aj.col, aj.lin))
            if a2.sucesso and np.isfinite(a2.col):
                jc.append(a2.col); jl.append(a2.lin)
        n = len(jc)
        if n >= cp.n_blocos_min:
            fac = (n - 1) / n
            sig_c = float(np.sqrt(fac * np.sum((np.array(jc) - np.mean(jc)) ** 2)))
            sig_l = float(np.sqrt(fac * np.sum((np.array(jl) - np.mean(jl)) ** 2)))
            # O jackknife nunca fica abaixo do erro formal (amostras pequenas podem subestimar).
            sig_c, sig_l = max(sig_c, aj.sigma_col), max(sig_l, aj.sigma_lin)
            base.erro_tipo = "jackknife"
    sig_c, sig_l = float(np.hypot(sig_c, cp.sigma_piso_pix)), float(np.hypot(sig_l, cp.sigma_piso_pix))
    base.fonte_pix, base.sigma_pix = (aj.col, aj.lin), (sig_c, sig_l)

    # Posições em arcsec (leste, norte) relativas ao alvo registrado; covariância via jacobiano.
    J = _jacobiano_arcsec(d.wcs, aj.col, aj.lin, alvo.dec)
    cov = J @ np.diag([sig_c**2, sig_l**2]) @ J.T
    off_s = J @ np.array([aj.col - col_a, aj.lin - lin_a])
    base.fonte_leste_norte_arcsec = (float(off_s[0]), float(off_s[1]))
    base.sigma_leste_norte_arcsec = (float(np.sqrt(cov[0, 0])), float(np.sqrt(cov[1, 1])))
    cov_inv = np.linalg.pinv(cov)
    posicoes = []
    for f in fontes:
        x, y = pix_de(f)
        off_f = J @ np.array([x - col_a, y - lin_a])
        dd = off_s - off_f
        chi2 = float(dd @ cov_inv @ dd)
        base.distancias.append({"fonte": f.nome, "eh_alvo": f.eh_alvo, "capaz": f.capaz, "g_mag": f.g_mag,
                                "dist_arcsec": float(np.hypot(*dd)), "chi2_2d": chi2,
                                "compativel_3sigma": chi2 <= CHI2_3SIGMA_2D})
        posicoes.append((x, y))
    base.chi2_hipoteses = {"fontes": [f.nome for f in fontes], **ajustar_varias_prf(img, err, prf, posicoes)}
    base.centroide = centroide_movimento(f2, (ny, nx), abertura, m, B)
    base.veredito, base.motivo = veredito(base, cp)
    return base


def capacidade_pela_amplitude(fontes: list[FonteCatalogo], t: np.ndarray, y_frac: np.ndarray, periodo: float,
                              t0: float, cp: ConfigPixels) -> list[FonteCatalogo]:
    """Preenche 'capaz' (quando ainda None) por conservação de fluxo, com a variação pico a pico
    medida na própria abertura deste setor: uma vizinha só pode produzir o sinal se
    pico × F_total / F_v ≤ margem (mesmo critério de vizinhanca.avaliar_origem, mas valendo para
    todas as fontes do recorte, não só as da abertura). Sem isso, toda vizinha fraca colada no
    alvo conta como "capaz" e o veredito fica inconclusivo à toa (visto na 1ª validação real:
    CM Dra, AE UMa e WASP-18)."""
    from argos.vizinhanca import MARGEM_BANDA

    alvo = next(f for f in fontes if f.eh_alvo)
    if alvo.g_mag is None:
        return fontes
    fase = ((t - t0) / periodo) % 1.0
    g = gabarito(fase, y_frac, n_bins_fase(t.size, periodo, cp))
    pico = float(np.ptp(g))
    if not np.isfinite(pico) or pico <= 0:
        return fontes
    cosd = np.cos(np.radians(alvo.dec))

    def sep(f):
        return float(np.hypot((f.ra - alvo.ra) * cosd, f.dec - alvo.dec) * 3600.0)

    f_total = 1.0 + sum(10 ** (-0.4 * (f.g_mag - alvo.g_mag)) for f in fontes
                        if not f.eh_alvo and f.g_mag is not None and sep(f) <= cp.raio_abertura_arcsec)
    novas = []
    for f in fontes:
        if f.capaz is None and not f.eh_alvo and f.g_mag is not None:
            f_v = 10 ** (-0.4 * (f.g_mag - alvo.g_mag))
            f = FonteCatalogo(f.nome, f.ra, f.dec, f.g_mag, bool(pico * f_total / f_v <= MARGEM_BANDA), f.eh_alvo,
                              f.pmra, f.pmdec)
        novas.append(f)
    return novas


def veredito(r: ResultadoSetor, cp: ConfigPixels) -> tuple[str, str]:
    saturadas = [x for x in r.distancias if x["g_mag"] is not None and x["g_mag"] < cp.g_saturacao
                 and x["capaz"] is not False]
    if saturadas:
        nomes = ", ".join(("o alvo" if x["eh_alvo"] else f"Gaia {x['fonte']}") + f" (G = {x['g_mag']:.2f})"
                          for x in saturadas)
        return "pixels_inconclusivo", (f"fonte provavelmente saturada no recorte: {nomes}; a PRF não modela a "
                                       "saturação e a posição ajustada não é confiável")
    if r.snr_imagem is None or r.snr_imagem < cp.snr_imagem_min:
        return "pixels_inconclusivo", f"sinal fraco na imagem de pixels (S/N {r.snr_imagem or 0:.1f} < {cp.snr_imagem_min})"
    alvo = next(x for x in r.distancias if x["eh_alvo"])
    capazes = [x for x in r.distancias if not x["eh_alvo"] and x["capaz"] is not False]
    comp_cap = [x for x in capazes if x["compativel_3sigma"]]
    sig = max(r.sigma_leste_norte_arcsec or (0, 0))
    txt_pos = (f"fonte do sinal a {alvo['dist_arcsec']:.1f}\" do alvo (σ ≈ {sig:.1f}\", "
               f"{r.erro_tipo}, {r.n_blocos} blocos)")
    if alvo["compativel_3sigma"]:
        if comp_cap:
            nomes = ", ".join(f"Gaia {x['fonte']} a {x['dist_arcsec']:.1f}\"" for x in comp_cap[:3])
            return "pixels_inconclusivo", f"{txt_pos}; a posição não separa o alvo de vizinha(s) capaz(es): {nomes}"
        return "pixels_no_alvo", f"{txt_pos}: compatível com o alvo e com nenhuma vizinha capaz"
    if comp_cap:
        v = min(comp_cap, key=lambda x: x["chi2_2d"])
        return "pixels_em_vizinha", (f"{txt_pos}: incompatível com o alvo (χ² = {alvo['chi2_2d']:.1f}) e compatível com "
                                     f"Gaia {v['fonte']} (G = {v['g_mag']:.2f}, a {v['dist_arcsec']:.1f}\" da fonte ajustada)")
    return "pixels_fora_do_alvo", (f"{txt_pos}: incompatível com o alvo (χ² = {alvo['chi2_2d']:.1f}) e com qualquer "
                                   "fonte capaz do Gaia DR4 no recorte")


# ---------------------------------------------------------------------------
# Combinação de setores e indicador
# ---------------------------------------------------------------------------

def combinar(setores: list[ResultadoSetor]) -> tuple[str, str]:
    """Regra conservadora: qualquer setor bem medido fora do alvo prevalece; 'no alvo' exige que
    TODOS os setores conclusivos concordem e pelo menos um seja conclusivo."""
    if not setores:
        return "pixels_inconclusivo", "nenhum setor com pixels analisados"
    conc = [s for s in setores if s.veredito != "pixels_inconclusivo"]
    if not conc:
        return "pixels_inconclusivo", "; ".join(f"S{s.setor}: {s.motivo}" for s in setores)
    fora = [s for s in conc if s.veredito in ("pixels_em_vizinha", "pixels_fora_do_alvo")]
    if fora:
        s = fora[0]
        outros = "" if len(fora) == len(conc) else f" (outros setores: {', '.join(f'S{x.setor} {x.veredito}' for x in conc if x not in fora)})"
        return s.veredito, f"S{s.setor}: {s.motivo}{outros}"
    return "pixels_no_alvo", "; ".join(f"S{s.setor}: {s.motivo}" for s in conc)


NIVEL_VEREDITO = {"pixels_no_alvo": "informativo", "pixels_inconclusivo": "medio",
                  "pixels_em_vizinha": "alto", "pixels_fora_do_alvo": "alto"}


@dataclass
class ResultadoPixels:
    alvo: str
    periodo_d: float
    t0: float
    veredito: str
    motivo: str
    setores: list[ResultadoSetor]
    gerado_em: str
    erro: str | None = None

    def como_dict(self) -> dict:
        return {"alvo": self.alvo, "periodo_d": self.periodo_d, "t0": self.t0, "veredito": self.veredito,
                "motivo": self.motivo, "gerado_em": self.gerado_em, "erro": self.erro,
                "setores": [s.como_dict() for s in self.setores]}

    def indicador(self) -> dict:
        return {"serie": "pixels", "codigo": self.veredito, "nivel": NIVEL_VEREDITO[self.veredito],
                "descricao": "Análise de pixels: " + self.motivo,
                "valores": {"setores": [{"setor": s.setor, "veredito": s.veredito, "snr_imagem": s.snr_imagem,
                                         "fonte_leste_norte_arcsec": s.fonte_leste_norte_arcsec,
                                         "sigma_leste_norte_arcsec": s.sigma_leste_norte_arcsec}
                                        for s in self.setores]}}


def fontes_de_vizinhanca(av: dict) -> list[FonteCatalogo]:
    """Converte a saída de `vizinhanca.avaliar_origem` em fontes (alvo + vizinhas, com 'capaz')."""
    a = av["alvo"]
    fontes = [FonteCatalogo("alvo", a["ra"], a["dec"], a.get("g_mag"), True, eh_alvo=True)]
    for v in av.get("vizinhas", []):
        fontes.append(FonteCatalogo(str(v["source_id"]), v["ra"], v["dec"], v.get("g_mag"), v.get("capaz")))
    return fontes


def analisar_pixels(tic: int, setores: list[int], periodo: float, t0: float, fontes: list[FonteCatalogo],
                    cfg: Config, cp: ConfigPixels | None = None) -> ResultadoPixels:
    """Ponto de entrada: baixa pixels de cada setor, analisa e combina. Falhas de aquisição viram
    'pixels_inconclusivo' com o motivo (nunca 'no alvo')."""
    cp = cp or ConfigPixels()
    res = []
    erros = []
    for s in setores:
        try:
            d = obter_pixels(tic, s, cfg, cp)
            res.append(analisar_setor(d, periodo, t0, fontes, cp))
        except Exception as e:  # noqa: BLE001 — um setor com problema não decide nada
            log.warning(f"TIC {tic} S{s}: análise de pixels falhou: {type(e).__name__}: {e}")
            erros.append(f"S{s}: {type(e).__name__}: {str(e)[:160]}")
    v, mot = combinar(res)
    if erros:
        mot += " | falhas: " + "; ".join(erros)
    return ResultadoPixels(alvo=f"TIC {tic}", periodo_d=periodo, t0=t0, veredito=v, motivo=mot, setores=res,
                           gerado_em=datetime.now(timezone.utc).isoformat(), erro="; ".join(erros) or None)


def gravar_json(r: ResultadoPixels, pasta: Path) -> Path:
    pasta.mkdir(parents=True, exist_ok=True)
    p = pasta / "pixels.json"
    p.write_text(json.dumps(r.como_dict(), indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    return p


def figura(r: ResultadoPixels, pasta: Path, fontes: list[FonteCatalogo] | None = None) -> Path | None:
    """Imagem média e imagem do sinal de cada setor, com o alvo (+), a fonte ajustada (×, elipse 3σ)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ss = [s for s in r.setores if s.imagem_sinal is not None]
    if not ss:
        return None
    fig, eixos = plt.subplots(len(ss), 2, figsize=(8, 3.8 * len(ss)), squeeze=False)
    for (a1, a2), s in zip(eixos, ss):
        a1.imshow(np.array(s.imagem_media), origin="lower", cmap="gray")
        a1.set_title(f"S{s.setor} {s.origem}: imagem média", fontsize=9)
        sinal = np.array(s.imagem_sinal)
        lim = float(np.nanmax(np.abs(sinal))) or 1.0
        a2.imshow(sinal, origin="lower", cmap="RdBu_r", vmin=-lim, vmax=lim)   # vermelho = em fase com a abertura
        a2.set_title(f"imagem do sinal — {s.veredito}", fontsize=9)
        for ax in (a1, a2):
            if s.alvo_pix:
                ax.plot(*s.alvo_pix, "+", color="lime", ms=14, mew=2, label="alvo (Gaia)")
            if s.fonte_pix:
                ax.plot(*s.fonte_pix, "x", color="yellow", ms=10, mew=2, label="fonte do sinal")
                from matplotlib.patches import Ellipse
                ax.add_patch(Ellipse(s.fonte_pix, 6 * s.sigma_pix[0], 6 * s.sigma_pix[1], fill=False,
                                     color="yellow", lw=1))
        a2.legend(fontsize=7, loc="upper right")
    fig.suptitle(f"{r.alvo} — P = {r.periodo_d:.6f} d — {r.veredito}", fontsize=10)
    fig.tight_layout()
    p = pasta / "pixels.png"
    fig.savefig(p, dpi=110)
    plt.close(fig)
    return p


# ---------------------------------------------------------------------------
# Orquestração para um alvo (usada pelo comando `argos pixels` e pela varredura)
# ---------------------------------------------------------------------------

def capacidade_vizinhas(av: dict, pico_a_pico: float | None, margem_banda: float | None = None) -> list[FonteCatalogo]:
    """Fontes (alvo + TODAS as vizinhas do recorte) com 'capaz' por conservação de fluxo.

    Diferente de `vizinhanca.avaliar_origem`, que só considera capazes as vizinhas dentro
    do raio da abertura: aqui o sinal pode estar em qualquer lugar do recorte, então toda
    vizinha brilhante o bastante conta. Sem amplitude, todas ficam 'capaz=None' (tratadas
    como possíveis: o lado conservador)."""
    from argos.vizinhanca import MARGEM_BANDA

    margem = MARGEM_BANDA if margem_banda is None else margem_banda
    a = av["alvo"]
    fontes = [FonteCatalogo("alvo", a["ra"], a["dec"], a.get("g_mag"), True, eh_alvo=True,
                            pmra=a.get("pmra"), pmdec=a.get("pmdec"))]
    f_total = 1.0 / av["fracao_fluxo_alvo"] if av.get("fracao_fluxo_alvo") else None
    for v in av.get("vizinhas", []):
        capaz = None
        if pico_a_pico and f_total and v.get("delta_g") is not None:
            f_v = 10 ** (-0.4 * v["delta_g"])
            capaz = bool(pico_a_pico * f_total / f_v <= margem)
        fontes.append(FonteCatalogo(str(v["source_id"]), v["ra"], v["dec"], v.get("g_mag"), capaz,
                                    pmra=v.get("pmra"), pmdec=v.get("pmdec")))
    return fontes


def dados_tic(tic: int) -> dict:
    """Posição, movimento próprio e Tmag do TIC (uma consulta ao MAST)."""
    from astroquery.mast import Catalogs

    from argos.download import _com_retentativas

    t = _com_retentativas(lambda: Catalogs.query_criteria(catalog="TIC", ID=int(tic)), f"consulta TIC {tic}")
    if len(t) == 0:
        raise LookupError(f"TIC {tic} não encontrado")
    l = t[0]

    def num(x):
        try:
            x = float(x)
            return x if np.isfinite(x) else None
        except (TypeError, ValueError):
            return None

    pmra, pmdec = num(l["pmRA"]), num(l["pmDEC"])
    return {"ra": num(l["ra"]), "dec": num(l["dec"]), "tmag": num(l["Tmag"]), "pmra": pmra, "pmdec": pmdec,
            "pm": float(np.hypot(pmra, pmdec)) if pmra is not None and pmdec is not None else None}


def investigar(tic: int, setores: list[int], periodo: float, cfg: Config, t0: float = 0.0,
               pico_a_pico: float | None = None, info_tic: dict | None = None,
               cp: ConfigPixels | None = None) -> tuple[ResultadoPixels, dict]:
    """Vizinhança no Gaia DR4 (raio que cobre o recorte) + análise de pixels de cada setor."""
    from argos.vizinhanca import avaliar_origem, consultar_vizinhas

    cp = cp or ConfigPixels()
    info = info_tic or dados_tic(tic)
    # Meia-diagonal do maior recorte usado (FFI) em arcsec: toda fonte que cabe na imagem.
    raio = cp.tamanho_recorte_ffi / 2.0 * np.sqrt(2) * PIXEL_TESS_ARCSEC
    viz = avaliar_origem(consultar_vizinhas(info["ra"], info["dec"], info["pm"], info["tmag"], cfg, raio_arcsec=raio),
                         pico_a_pico)
    if not viz.get("avaliado"):
        from dataclasses import replace
        folgada = replace(cfg, confirmacao=replace(cfg.confirmacao, raio_gaia_arcsec=cp.raio_gaia_folgado_arcsec,
                                                   tolerancia_mag=cp.tolerancia_mag_folgada))
        motivo_estrito = viz.get("motivo", "")
        viz = avaliar_origem(consultar_vizinhas(info["ra"], info["dec"], info["pm"], info["tmag"], folgada,
                                                raio_arcsec=raio), pico_a_pico)
        if viz.get("avaliado"):
            viz["identificacao_folgada"] = f"critério estrito falhou ({motivo_estrito}); identificado com " \
                                           f"{cp.raio_gaia_folgado_arcsec}\" e {cp.tolerancia_mag_folgada} mag"
            log.warning(f"TIC {tic}: " + viz["identificacao_folgada"])
    if not viz.get("avaliado"):
        motivo = "alvo não identificado no Gaia DR4: " + viz.get("motivo", "")
        return ResultadoPixels(f"TIC {tic}", periodo, t0, "pixels_inconclusivo", motivo, [],
                               datetime.now(timezone.utc).isoformat(), erro=motivo), viz
    fontes = capacidade_vizinhas(viz, pico_a_pico)
    r = analisar_pixels(tic, setores, periodo, t0, fontes, cfg, cp)
    if viz.get("identificacao_folgada"):
        r.motivo += " | atenção: " + viz["identificacao_folgada"]
    return r, viz
