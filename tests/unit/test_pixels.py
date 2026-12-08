"""Testes do código de análise de pixels com cubos SINTÉTICOS de geometria conhecida.

Estes testes verificam a matemática (gabarito, regressão por pixel, ajuste de PRF,
jackknife, veredito). A validação científica, com pixels reais do TESS, fica em
research/validar_pixels.py.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy.wcs import WCS

from argos.pixels import (ConfigPixels, DadosPixels, FonteCatalogo, PRFGauss, ResultadoSetor, ajustar_prf,
                          analisar_setor, blocos_tempo, combinar, gabarito_validacao_cruzada, matriz_base,
                          registrar_referencial)
from tests.conftest import tempos_tess

RA0, DEC0 = 150.0, 30.0
ESCALA = 21.0 / 3600.0
CP = ConfigPixels(prf="gauss")


def wcs_simples(nx=11, ny=11, deslocamento_pix=(0.0, 0.0)) -> WCS:
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [RA0, DEC0]
    # deslocamento simula um erro do WCS: a estrela "verdadeira" está em crpix + desloc
    w.wcs.crpix = [(nx - 1) / 2 + 1 + deslocamento_pix[0], (ny - 1) / 2 + 1 + deslocamento_pix[1]]
    w.wcs.cdelt = [-ESCALA, ESCALA]   # leste para a esquerda (convenção do céu)
    return w


def radec_de_pix(w: WCS, x: float, y: float) -> tuple[float, float]:
    ra, dec = w.pixel_to_world_values(x, y)
    return float(ra), float(dec)


def cubo(t, fontes, prf, forma=(11, 11), ruido=5.0, rng=None, fundo=10.0):
    """fontes: lista de (x, y, fluxo_medio, curva_fracionaria(t))."""
    ny, nx = forma
    f = np.full((t.size, ny, nx), fundo)
    for x, y, F, curva in fontes:
        img = prf.locate(x, y, forma)
        f += (F * (1.0 + curva))[:, None, None] * img[None]
    f += rng.normal(0, ruido, f.shape)
    return f, np.full_like(f, ruido)


def dados(t, f, e, w, abertura=None):
    ab = abertura if abertura is not None else np.zeros(f.shape[1:], bool)
    return DadosPixels(tempo=t, fluxo=f, erro=e, abertura=ab, wcs=w, setor=1, camera=1, ccd=1, coluna0=100,
                       linha0=100, origem="sintético", fundo_subtraido=True)


def senoide(t, P, amp):
    return amp * np.sin(2 * np.pi * t / P)


def test_blocos_e_base_respeitam_periodo():
    t = tempos_tess()
    b = blocos_tempo(t, 1.0, CP)
    assert np.unique(b).size == 8          # 2 segmentos × 4 blocos (máximo)
    b = blocos_tempo(t, 5.0, CP)
    assert np.unique(b).size == 2          # ~13 d por segmento: 1 bloco de ≥ 2 ciclos cada
    B = matriz_base(t, 5.0, CP)
    assert B.shape[1] == 2                 # só constante por segmento (13 d < 3 × 5 d × 1)


def test_gabarito_validacao_cruzada_reproduz_forma(rng):
    t = tempos_tess()
    y = senoide(t, 1.3, 0.01) + rng.normal(0, 0.002, t.size)
    m, ok = gabarito_validacao_cruzada(t, y, 1.3, 0.0, blocos_tempo(t, 1.3, CP), CP)
    assert ok
    assert np.corrcoef(m, senoide(t, 1.3, 0.01))[0, 1] > 0.98


def test_ajuste_prf_recupera_posicao(rng):
    prf = PRFGauss(0.75)
    img = 500 * prf.locate(4.3, 6.7, (11, 11)) + rng.normal(0, 0.5, (11, 11))
    a = ajustar_prf(img, np.full((11, 11), 0.5), prf)
    assert a.sucesso
    assert abs(a.col - 4.3) < 0.05 and abs(a.lin - 6.7) < 0.05


def test_registro_corrige_erro_do_wcs(rng):
    prf = PRFGauss(0.75)
    # imagem real com estrelas deslocadas de (+0,6, −0,4) px em relação ao catálogo
    cat = [(5.0, 5.0, 1.0), (8.0, 3.0, 0.3), (2.0, 8.5, 0.1)]
    img = sum(1e4 * f * prf.locate(x + 0.6, y - 0.4, (11, 11)) for x, y, f in cat) + rng.normal(0, 1, (11, 11))
    r = registrar_referencial(img, np.ones((11, 11)), prf, cat)
    assert r["registrado"]
    assert abs(r["dx"] - 0.6) < 0.05 and abs(r["dy"] + 0.4) < 0.05


def _cenario(rng, variavel_em="alvo", amp=0.01, desloc_wcs=(0.0, 0.0), ruido=5.0, P=1.3):
    """Alvo brilhante no centro; vizinha 4× mais fraca a 2 px (42"). Só uma das duas varia."""
    prf = PRFGauss(0.75)
    t = tempos_tess()
    w_cat = wcs_simples()                                # WCS "do catálogo" (verdade)
    xa, ya, xv, yv = 5.0, 5.0, 7.0, 5.0
    var = senoide(t, P, amp)
    fontes = [(xa, ya, 20000.0, var if variavel_em == "alvo" else 0 * t),
              (xv, yv, 5000.0, var * 4 if variavel_em == "vizinha" else 0 * t)]
    f, e = cubo(t, fontes, prf, ruido=ruido, rng=rng)
    ab = np.zeros((11, 11), bool); ab[4:7, 4:7] = True
    w_tpf = wcs_simples(deslocamento_pix=desloc_wcs)     # WCS do arquivo, possivelmente errado
    d = dados(t, f, e, w_tpf, ab)
    ra_a, dec_a = radec_de_pix(w_cat, xa, ya)
    ra_v, dec_v = radec_de_pix(w_cat, xv, yv)
    cat = [FonteCatalogo("alvo", ra_a, dec_a, 10.0, True, eh_alvo=True),
           FonteCatalogo("123", ra_v, dec_v, 11.5, True)]
    return d, cat, prf, P


def test_sinal_do_alvo(rng):
    d, cat, prf, P = _cenario(rng, "alvo")
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_no_alvo", r.motivo
    assert r.erro_tipo == "jackknife"


def test_sinal_da_vizinha(rng):
    d, cat, prf, P = _cenario(rng, "vizinha")
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_em_vizinha", r.motivo
    assert "123" in r.motivo


def test_sinal_da_vizinha_com_wcs_errado(rng):
    # Erro de 0,7 px (15") no WCS: sem o registro pelo Gaia, a posição sairia errada.
    d, cat, prf, P = _cenario(rng, "vizinha", desloc_wcs=(0.7, -0.5))
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert abs(r.registro["dx"] + 0.7) < 0.1 and abs(r.registro["dy"] - 0.5) < 0.1
    assert r.veredito == "pixels_em_vizinha", r.motivo


def test_vizinha_nao_catalogada_e_fora_do_alvo(rng):
    d, cat, prf, P = _cenario(rng, "vizinha")
    cat = [c for c in cat if c.eh_alvo]               # a vizinha variável não está no catálogo
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_fora_do_alvo", r.motivo


def test_vizinha_incapaz_nao_conta(rng):
    d, cat, prf, P = _cenario(rng, "vizinha")
    cat[1].capaz = False                              # por conservação de fluxo não poderia
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_fora_do_alvo", r.motivo


def test_sinal_fraco_e_inconclusivo(rng):
    d, cat, prf, P = _cenario(rng, "alvo", amp=2e-5, ruido=20.0)
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_inconclusivo", r.motivo


def test_eclipse_estreito_na_vizinha(rng):
    prf = PRFGauss(0.75)
    t = tempos_tess()
    P, dur = 1.27, 0.06
    fase = (t / P) % 1.0
    ecl = np.where(np.abs(fase - 0.5) < dur / P / 2, -0.2, 0.0)
    f, e = cubo(t, [(5.0, 5.0, 20000.0, 0 * t), (6.6, 6.2, 5000.0, ecl)], prf, rng=rng)
    ab = np.zeros((11, 11), bool); ab[4:7, 4:7] = True
    w = wcs_simples()
    cat = [FonteCatalogo("alvo", *radec_de_pix(w, 5.0, 5.0), 10.0, True, eh_alvo=True),
           FonteCatalogo("999", *radec_de_pix(w, 6.6, 6.2), 11.5, True)]
    r = analisar_setor(dados(t, f, e, w, ab), P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_em_vizinha", r.motivo


def _rs(setor, v):
    return ResultadoSetor(setor=setor, origem="", caminho="", sha256="", veredito=v, motivo=v, n_blocos=4,
                          validacao_cruzada=True, erro_tipo="jackknife")


@pytest.mark.parametrize("vs,esperado", [
    (["pixels_no_alvo", "pixels_no_alvo"], "pixels_no_alvo"),
    (["pixels_no_alvo", "pixels_em_vizinha"], "pixels_em_vizinha"),
    (["pixels_inconclusivo", "pixels_no_alvo"], "pixels_no_alvo"),
    (["pixels_inconclusivo"], "pixels_inconclusivo"),
    ([], "pixels_inconclusivo"),
])
def test_combinar_setores(vs, esperado):
    assert combinar([_rs(i, v) for i, v in enumerate(vs)])[0] == esperado


def test_vizinha_fraca_colada_no_alvo_nao_atrapalha(rng):
    # Caso da 1ª validação real (AE UMa, WASP-18): vizinha muito fraca a ~1" do alvo, com 'capaz'
    # desconhecido. Pela amplitude medida na abertura ela não pode produzir o sinal: veredito no alvo.
    d, cat, prf, P = _cenario(rng, "alvo")
    w = wcs_simples()
    cat.append(FonteCatalogo("777", *radec_de_pix(w, 5.05, 5.0), 17.0, None))
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_no_alvo", r.motivo
    assert next(x for x in r.distancias if x["fonte"] == "777")["capaz"] is False


def test_vizinha_brilhante_colada_e_inconclusivo(rng):
    # Vizinha quase tão brilhante quanto o alvo, a ~1": a imagem não separa as duas.
    d, cat, prf, P = _cenario(rng, "alvo")
    w = wcs_simples()
    cat.append(FonteCatalogo("778", *radec_de_pix(w, 5.05, 5.0), 10.3, None))
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_inconclusivo", r.motivo


def test_fonte_saturada_no_recorte_e_inconclusivo(rng):
    # A PRF não modela saturação (caso real: recorte FFI ao lado de RR Lyr, G = 7,65).
    d, cat, prf, P = _cenario(rng, "vizinha")
    cat[1].g_mag = 7.2
    r = analisar_setor(d, P, 0.0, cat, CP, prf)
    assert r.veredito == "pixels_inconclusivo" and "saturada" in r.motivo, r.motivo
