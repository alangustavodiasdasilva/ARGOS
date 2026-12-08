"""Confirmação por instrumento independente (Gaia DR4 e ZTF).

Pergunta: "o período que o TESS mostrou aparece também em dados de OUTRO
instrumento, analisados sozinhos?" Um sinal visto por dois instrumentos com
detectores, órbitas, resoluções e sistemáticas diferentes dificilmente é
artefato de um deles. E como Gaia (~0,2") e ZTF (~2") separam estrelas que o
TESS (21"/pixel) mistura, a confirmação também indica que o sinal é DESTA estrela.

Fontes (acessos verificados com consultas reais em 2026-12-07):
- Gaia DR4, fotometria por época na banda G (arquivo ESA, DataLink
  EPOCH_PHOTOMETRY). Céu inteiro; ~40–150 passagens em 5,5 anos.
- ZTF, curvas de luz públicas (IRSA). Dec > −28°; satura perto de mag 12,5.

Método
------
Dados esparsos (dezenas a centenas de pontos em anos) não permitem dobrar a
curva no período exato do TESS: um erro minúsculo no período embaralha a fase
após milhares de ciclos. Em vez disso:
1. calcula-se o periodograma de Lomb-Scargle da segunda fonte;
2. mede-se a potência máxima numa janela estreita em torno da frequência do
   TESS (e de f/2 e 2f, pois binárias eclipsantes aparecem em metade do período);
3. compara-se com a potência máxima em centenas de janelas de MESMA largura em
   frequências de controle. O valor-p empírico é a fração de janelas de controle
   com pico igual ou maior — ele já inclui ruído correlacionado e aliases da
   amostragem daquela fonte.

Veredictos: 'confirmado' · 'nao_confirmado' (a fonte teria sensibilidade para ver
o sinal e não viu: suspeita real) · 'inconclusivo' (poucos pontos, saturação ou
amplitude abaixo da sensibilidade) · 'indisponivel' (sem dados ou falha de acesso).
"""

from __future__ import annotations

import io
import time
from dataclasses import asdict, dataclass, field

import numpy as np
from astropy.timeseries import LombScargle

from argos.config import Config
from argos.logs import obter_logger

log = obter_logger("confirmacao")

ANOS_TIC_ATE_GAIA_DR4 = 17.5      # TIC: época 2000,0 · Gaia DR4: época 2017,5
URL_ZTF = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


@dataclass
class SerieExterna:
    fonte: str                      # 'Gaia DR4 (G)' ou 'ZTF (zr)'
    tempo: np.ndarray               # dias (escala própria de cada fonte)
    fluxo: np.ndarray               # relativo (mediana = 1)
    n: int
    baseline_d: float
    mag_mediana: float | None
    sep_arcsec: float | None
    observacoes: list[str] = field(default_factory=list)
    meta: dict = field(default_factory=dict)


@dataclass
class TesteFonte:
    fonte: str
    veredicto: str                  # confirmado | nao_confirmado | inconclusivo | indisponivel
    motivo: str
    n_pontos: int = 0
    baseline_d: float = 0.0
    relacao: str | None = None      # 'f', 'f/2' ou '2f' — onde o pico apareceu
    frequencia_cd: float | None = None
    periodo_d: float | None = None
    valor_p: float | None = None
    amplitude: float | None = None
    snr_esperado: float | None = None
    mag_mediana: float | None = None
    sep_arcsec: float | None = None
    meta: dict = field(default_factory=dict)

    def como_dict(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------
# Aquisição
# ---------------------------------------------------------------------------

def gaia_dr4_fonte(ra: float, dec: float, pm_mas_ano: float | None, tmag: float | None, cfg: Config) -> dict | None:
    """Fonte Gaia DR4 correspondente ao alvo: a mais próxima cujo brilho é compatível.

    Retorna também o indicador de variabilidade do próprio DR4 (serve de cruzamento
    de catálogo: o DR4 ainda não estava no VizieR em 2026-12-07).
    """
    from astroquery.gaia import Gaia

    pm = pm_mas_ano if pm_mas_ano and np.isfinite(pm_mas_ano) else 0.0
    raio = (cfg.confirmacao.raio_gaia_arcsec + pm * 1e-3 * ANOS_TIC_ATE_GAIA_DR4) / 3600.0
    sql = ("SELECT source_id, ra, dec, phot_g_mean_mag, phot_variable_flag, phot_variable_score, "
           "phot_variable_best_class, ruwe, "
           f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) AS sep "
           f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {raio})) "
           "ORDER BY sep")
    t = Gaia.launch_job(sql).get_results()
    if len(t) == 0:
        return None
    candidatos = []
    for l in t:
        g = float(l["phot_g_mean_mag"]) if not np.ma.is_masked(l["phot_g_mean_mag"]) else None
        # G − T vale tipicamente 0 a 1,5 mag; a folga evita casar com uma vizinha fraca
        compativel = tmag is None or g is None or abs(g - tmag - 0.5) < cfg.confirmacao.tolerancia_mag
        candidatos.append((not compativel, float(l["sep"]), l, g))
    candidatos.sort(key=lambda c: (c[0], c[1]))
    incompat, sep, l, g = candidatos[0]

    def txt(c):
        return None if np.ma.is_masked(l[c]) else str(l[c]).strip()

    return {"source_id": int(l["source_id"]), "sep_arcsec": sep * 3600.0, "g_mag": g,
            "brilho_compativel": not incompat, "n_fontes_no_raio": len(t),
            "phot_variable_flag": txt("phot_variable_flag"), "phot_variable_best_class": txt("phot_variable_best_class"),
            "phot_variable_score": None if np.ma.is_masked(l["phot_variable_score"]) else float(l["phot_variable_score"]),
            "ruwe": None if np.ma.is_masked(l["ruwe"]) else float(l["ruwe"])}


# Tabelas de variabilidade do Gaia DR4 (nomes de tabela e coluna conferidos com consultas reais em
# 2026-12-07; ver docs/gaia_dr4_candidatas.md). Uma estrela com classe ou período aqui JÁ ESTÁ
# catalogada como variável, mesmo que não apareça em nenhum catálogo do VizieR.
TABELAS_VARI_DR4 = (
    ("classificador", "gaiadr4.vari_classifier_result", "classifier_best_class_name, classifier_best_class_prob"),
    ("rotação", "gaiadr4.vari_rotation_modulation", "best_rotation_period, best_rotation_period_error"),
    ("binária eclipsante", "gaiadr4.vari_eclipsing_binary", "frequency, frequency_error"),
    ("variabilidade rápida", "gaiadr4.vari_short_timescale", "frequency"),
)


def variabilidade_gaia_dr4(source_id: int | str) -> dict:
    """Classe e períodos que o próprio Gaia DR4 publica para a fonte. Falha de consulta levanta
    exceção (quem chama registra): ausência só é afirmada quando todas as tabelas responderam."""
    from astroquery.gaia import Gaia

    saida: dict = {"classe": None, "prob_classe": None, "periodos": []}
    for origem, tabela, colunas in TABELAS_VARI_DR4:
        t = Gaia.launch_job(f"SELECT TOP 1 {colunas} FROM {tabela} WHERE source_id = {int(source_id)}").get_results()
        if len(t) == 0:
            continue
        l = t[0]

        def num(c):
            return None if np.ma.is_masked(l[c]) or not np.isfinite(float(l[c])) else float(l[c])

        if origem == "classificador":
            saida["classe"] = None if np.ma.is_masked(l["classifier_best_class_name"]) else str(l["classifier_best_class_name"]).strip()
            saida["prob_classe"] = num("classifier_best_class_prob")
        elif origem == "rotação":
            if num("best_rotation_period"):
                saida["periodos"].append({"origem": origem, "periodo_d": num("best_rotation_period")})
        elif num("frequency"):
            saida["periodos"].append({"origem": origem, "periodo_d": 1.0 / num("frequency")})
    saida["catalogada"] = bool(saida["classe"] or saida["periodos"])
    return saida


def serie_gaia_dr4(fonte: dict) -> SerieExterna | None:
    from astroquery.gaia import Gaia

    d = Gaia.load_data(ids=[fonte["source_id"]], data_release="Gaia DR4", retrieval_type="EPOCH_PHOTOMETRY",
                       data_structure="DATAMODEL_STANDARD", format="votable")
    if not d:
        return None
    produto = next(iter(d.values()))[0]
    tb = produto.to_table() if hasattr(produto, "to_table") else produto
    t = np.ma.filled(np.ma.asarray(tb["g_obs_time"], float), np.nan)
    f = np.ma.filled(np.ma.asarray(tb["g_flux"], float), np.nan)
    ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    if t.size == 0:
        return None
    return SerieExterna(fonte="Gaia DR4 (G)", tempo=t, fluxo=f / np.median(f), n=int(t.size),
                        baseline_d=float(np.ptp(t)), mag_mediana=fonte["g_mag"], sep_arcsec=fonte["sep_arcsec"],
                        meta={"source_id": str(fonte["source_id"])})


def serie_ztf(ra: float, dec: float, cfg: Config) -> SerieExterna | None:
    """Curva ZTF: o objeto (oid) com mais pontos; filtros/campos diferentes não são misturados."""
    import pandas as pd
    import requests

    if dec < cfg.confirmacao.dec_min_ztf:
        return None
    r = requests.get(URL_ZTF, params={"POS": f"CIRCLE {ra} {dec} {cfg.confirmacao.raio_ztf_arcsec / 3600.0}",
                                      "FORMAT": "csv", "BAD_CATFLAGS_MASK": 32768}, timeout=120)
    r.raise_for_status()
    if not r.text.strip() or "\n" not in r.text.strip():
        return None
    df = pd.read_csv(io.StringIO(r.text))
    if df.empty or "oid" not in df:
        return None
    df = df[df["catflags"] == 0]
    if df.empty:
        return None
    oid = df["oid"].value_counts().idxmax()
    g = df[df["oid"] == oid].sort_values("hjd")
    mag = g["mag"].to_numpy(float)
    med = float(np.median(mag))
    obs = []
    if med < cfg.confirmacao.mag_saturacao_ztf:
        obs.append(f"mag mediana {med:.2f} < {cfg.confirmacao.mag_saturacao_ztf}: possível saturação no ZTF")
    cosd = np.cos(np.radians(dec))
    sep = float(np.hypot((g["ra"].median() - ra) * cosd, g["dec"].median() - dec) * 3600.0)
    return SerieExterna(fonte=f"ZTF ({g['filtercode'].iloc[0]})", tempo=g["hjd"].to_numpy(float),
                        fluxo=10 ** (-0.4 * (mag - med)), n=int(len(g)), baseline_d=float(np.ptp(g["hjd"])),
                        mag_mediana=med, sep_arcsec=sep, observacoes=obs, meta={"oid": str(oid)})


# ---------------------------------------------------------------------------
# Teste estatístico
# ---------------------------------------------------------------------------

def testar_frequencia(serie: SerieExterna, f0: float, meia_largura: float, amplitude_tess: float | None,
                      cfg: Config, rng: np.random.Generator | None = None) -> TesteFonte:
    cc = cfg.confirmacao
    base = dict(fonte=serie.fonte, n_pontos=serie.n, baseline_d=serie.baseline_d, mag_mediana=serie.mag_mediana,
                sep_arcsec=serie.sep_arcsec, meta=serie.meta)
    if serie.n < cc.min_pontos:
        return TesteFonte(veredicto="inconclusivo", motivo=f"apenas {serie.n} pontos (mínimo {cc.min_pontos})", **base)
    rng = rng or np.random.default_rng(cfg.deteccao.semente)
    t, y = serie.tempo, serie.fluxo
    # remove outliers grosseiros (5σ robusto, dos dois lados: aqui não buscamos eclipses raros, e sim periodicidade)
    med = np.median(y); s = 1.4826 * np.median(np.abs(y - med))
    if s > 0:
        ok = np.abs(y - med) < 8 * s
        t, y = t[ok], y[ok]
    ls = LombScargle(t, y, fit_mean=True, center_data=True)

    def pico(fc: float, exigir_interior: bool = False) -> tuple[float, float]:
        f = np.linspace(max(fc - meia_largura, 1e-4), fc + meia_largura, cc.pontos_por_janela)
        p = ls.power(f, method="cython" if len(t) < 5000 else "fast")
        i = int(np.argmax(p))
        # Na janela do alvo, o máximo precisa ser um pico de verdade (máximo local
        # no interior). Máximo na borda significa que a potência continua subindo
        # fora da janela: o pico é de outra frequência (caso observado: CM Dra no Gaia).
        if exigir_interior and (i < 2 or i > len(f) - 3):
            return 0.0, float(f[i])
        return float(p[i]), float(f[i])

    # janelas de controle: mesma largura, longe de f0 e de seus (sub)harmônicos
    proibidas = np.array([f0 * k for k in (0.5, 1, 2, 3)] + [f0 / 3])
    f_ctrl_max = max(cc.freq_controle_max_cd, 2.5 * f0)
    controles = []
    while len(controles) < cc.n_janelas_controle:
        fc = rng.uniform(cc.freq_controle_min_cd, f_ctrl_max)
        resto = np.abs(proibidas - fc) % 1.0          # aliases diários (f ± n c/d) de fontes no solo
        if np.min(np.abs(proibidas - fc)) > 10 * meia_largura and np.min(np.minimum(resto, 1 - resto)) > 0.02:
            controles.append(pico(fc)[0])
    controles = np.array(controles)

    melhor = None
    for relacao, fc in (("f", f0), ("f/2", f0 / 2), ("2f", 2 * f0)):
        p, f = pico(fc, exigir_interior=True)
        valor_p = float((np.sum(controles >= p) + 1) / (len(controles) + 1))
        if melhor is None or valor_p < melhor[0]:
            melhor = (valor_p, relacao, f, p)
    valor_p, relacao, f_pico, _ = melhor
    # amplitude na frequência do pico (ajuste senoidal linear)
    tc = t - t.mean()
    X = np.column_stack([np.sin(2 * np.pi * f_pico * tc), np.cos(2 * np.pi * f_pico * tc), np.ones_like(tc)])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    amp = float(np.hypot(coef[0], coef[1]))
    ruido = float(1.4826 * np.median(np.abs((y - X @ coef) - np.median(y - X @ coef))))
    snr_esp = float(amplitude_tess * np.sqrt(len(t) / 2) / ruido) if amplitude_tess and ruido > 0 else None

    limiar = cc.valor_p_confirmacao / 3.0     # Bonferroni: três frequências testadas (f, f/2, 2f)
    base["n_pontos"] = int(len(t))
    comum = dict(relacao=relacao, frequencia_cd=f_pico, periodo_d=1.0 / f_pico, valor_p=valor_p, amplitude=amp,
                 snr_esperado=snr_esp, **base)
    nota = ("; " + "; ".join(serie.observacoes)) if serie.observacoes else ""
    if valor_p <= limiar:
        return TesteFonte(veredicto="confirmado",
                          motivo=f"pico em {relacao} (P = {1 / f_pico:.6f} d), valor-p empírico {valor_p:.4f} "
                                 f"com {len(controles)} janelas de controle{nota}", **comum)
    if serie.observacoes:
        return TesteFonte(veredicto="inconclusivo", motivo=f"sem pico significativo (p = {valor_p:.3f}){nota}", **comum)
    if snr_esp is not None and snr_esp >= cc.snr_minimo_para_negar:
        return TesteFonte(veredicto="nao_confirmado",
                          motivo=f"a fonte teria sensibilidade para o sinal (S/N esperado ≈ {snr_esp:.0f}), "
                                 f"mas não há pico (p = {valor_p:.3f})", **comum)
    return TesteFonte(veredicto="inconclusivo",
                      motivo=f"sem pico (p = {valor_p:.3f}); sensibilidade insuficiente para afirmar ausência "
                             f"(S/N esperado ≈ {snr_esp:.1f})" if snr_esp is not None else f"sem pico (p = {valor_p:.3f})",
                      **comum)


# ---------------------------------------------------------------------------
# Orquestração
# ---------------------------------------------------------------------------

@dataclass
class ResultadoConfirmacao:
    testes: list[TesteFonte]
    gaia_dr4: dict | None           # identificação e indicador de variabilidade do DR4
    erro_gaia: str | None = None

    @property
    def veredicto(self) -> str:
        v = [t.veredicto for t in self.testes]
        if "confirmado" in v:
            return "confirmado"
        if "nao_confirmado" in v:
            return "nao_confirmado"
        return "inconclusivo" if "inconclusivo" in v else "indisponivel"

    def resumo(self) -> str:
        partes = [f"{t.fonte}: {t.veredicto} ({t.motivo})" for t in self.testes]
        return " | ".join(partes) if partes else "nenhuma fonte independente disponível"

    def como_dict(self) -> dict:
        return {"veredicto": self.veredicto, "gaia_dr4": self.gaia_dr4, "erro_gaia": self.erro_gaia,
                "testes": [t.como_dict() for t in self.testes]}


def confirmar(ra: float, dec: float, pm_mas_ano: float | None, tmag: float | None, frequencia_cd: float,
              baseline_tess_d: float, amplitude_tess: float | None, cfg: Config) -> ResultadoConfirmacao:
    """Testa a frequência do TESS em cada fonte independente disponível."""
    # A frequência do TESS é conhecida a ~0,1/T (fração do elemento de resolução)
    meia_largura = cfg.confirmacao.fracao_rayleigh_janela / baseline_tess_d
    testes: list[TesteFonte] = []
    fonte_gaia, erro_gaia = None, None
    try:
        fonte_gaia = gaia_dr4_fonte(ra, dec, pm_mas_ano, tmag, cfg)
        if fonte_gaia is None:
            testes.append(TesteFonte(fonte="Gaia DR4 (G)", veredicto="indisponivel", motivo="nenhuma fonte Gaia DR4 na posição"))
        elif not fonte_gaia["brilho_compativel"]:
            testes.append(TesteFonte(fonte="Gaia DR4 (G)", veredicto="indisponivel",
                                     motivo=f"fonte Gaia mais próxima tem G = {fonte_gaia['g_mag']}, incompatível com Tmag = {tmag}"))
        else:
            # antes de tudo: o próprio Gaia já classifica ou dá período para esta fonte?
            fonte_gaia["variabilidade"] = variabilidade_gaia_dr4(fonte_gaia["source_id"])
            serie = serie_gaia_dr4(fonte_gaia)
            testes.append(testar_frequencia(serie, frequencia_cd, meia_largura, amplitude_tess, cfg) if serie else
                          TesteFonte(fonte="Gaia DR4 (G)", veredicto="indisponivel", motivo="sem fotometria por época"))
    except Exception as e:  # noqa: BLE001
        erro_gaia = f"{type(e).__name__}: {str(e)[:200]}"
        log.warning(f"Gaia DR4 falhou: {erro_gaia}")
        testes.append(TesteFonte(fonte="Gaia DR4 (G)", veredicto="indisponivel", motivo=f"falha de acesso: {erro_gaia}"))
    time.sleep(cfg.catalogos.intervalo_s)
    try:
        serie = serie_ztf(ra, dec, cfg)
        if serie is None:
            motivo = "fora da cobertura do ZTF (Dec < −28°)" if dec < cfg.confirmacao.dec_min_ztf else "sem curva de luz ZTF na posição"
            testes.append(TesteFonte(fonte="ZTF", veredicto="indisponivel", motivo=motivo))
        else:
            testes.append(testar_frequencia(serie, frequencia_cd, meia_largura, amplitude_tess, cfg))
    except Exception as e:  # noqa: BLE001
        log.warning(f"ZTF falhou: {type(e).__name__}: {e}")
        testes.append(TesteFonte(fonte="ZTF", veredicto="indisponivel", motivo=f"falha de acesso: {type(e).__name__}: {str(e)[:150]}"))
    return ResultadoConfirmacao(testes=testes, gaia_dr4=fonte_gaia, erro_gaia=erro_gaia)
