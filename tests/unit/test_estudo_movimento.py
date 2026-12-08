"""Estudo sob demanda: posição propagada por movimento próprio e compatibilidade das séries externas.

Sem rede: as consultas ao IRSA/ZTF/Gaia são substituídas por dados sintéticos. Os números da CM Dra
(TIC 199574208) vêm do dossiê real em que o ZTF casou r = 20,79 a 2,2" e o NEOWISE W1 = 16,34
(3 pontos) na posição J2000, enquanto a estrela tem G = 11,51 e hoje está ~28" dali.
"""

from __future__ import annotations

import io
import math
import re

import numpy as np
import pandas as pd
import pytest

import argos.estudo as estudo
from argos.config import Config
from argos.confirmacao import SerieExterna
from argos.ficha import para_epoca_2000

CM = {"tic": 199574208, "ra": 248.58470795746, "dec": 57.1623237628578, "tmag": 10.1645,
      "pmra": -1113.61, "pmdec": 1181.21}
G_CM = 11.51


def _ano_para_mjd(ano):
    return (np.asarray(ano, float) - 2000.0) * 365.25 + 2451545.0 - 2400000.5


# ---------------------------------------------------------------------------
# posição na época
# ---------------------------------------------------------------------------

def test_posicao_na_epoca_e_inversa_de_para_epoca_2000():
    r, d = estudo.posicao_na_epoca(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], 2017.5)
    r0, d0 = para_epoca_2000(r, d, CM["pmra"], CM["pmdec"], 2017.5)
    assert abs(r0 - CM["ra"]) < 2e-6 and abs(d0 - CM["dec"]) < 2e-6
    # 17,5 anos a 1,62"/ano ≈ 28" (o deslocamento visto no Gaia DR4)
    assert float(estudo._sep_arcsec(r, d, CM["ra"], CM["dec"])) == pytest.approx(28.4, abs=0.3)


def test_posicao_na_epoca_aceita_vetor_de_anos():
    r, d = estudo.posicao_na_epoca(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], np.array([2000.0, 2010.0]))
    assert r.shape == (2,) and abs(r[0] - CM["ra"]) < 1e-12 and d[1] > CM["dec"]


def test_posicao_busca_cm_dra_ztf_e_neowise():
    z = estudo.posicao_busca(CM, estudo.INTERVALO_ZTF, "ZTF")
    assert z["movimento_proprio_aplicado"] is True
    assert z["epoca"] == pytest.approx(0.5 * sum(estudo.INTERVALO_ZTF))
    assert z["deslocamento_desde_j2000_arcsec"] == pytest.approx(1.6233 * (z["epoca"] - 2000), abs=0.2)
    assert z["dec"] > CM["dec"] and z["ra"] < CM["ra"]          # pmdec > 0, pmra < 0
    w = estudo.posicao_busca(CM, estudo.INTERVALO_NEOWISE, "NEOWISE")
    assert w["epoca"] == pytest.approx(0.5 * sum(estudo.INTERVALO_NEOWISE))
    assert 25 < w["deslocamento_desde_j2000_arcsec"] < z["deslocamento_desde_j2000_arcsec"]


def test_posicao_busca_sem_movimento_proprio_fica_em_j2000():
    p = estudo.posicao_busca({**CM, "pmra": None}, estudo.INTERVALO_ZTF, "ZTF")
    assert p["movimento_proprio_aplicado"] is False and p["epoca"] == 2000.0
    assert p["ra"] == pytest.approx(CM["ra"]) and p["deslocamento_desde_j2000_arcsec"] == 0.0
    assert "sem correção" in p["criterio"]


def test_ano_decimal_reconhece_jd_e_mjd():
    assert estudo.ano_decimal(np.array([2458198.9, 2460965.6])) == pytest.approx(2021.9, abs=0.1)
    assert estudo.ano_decimal(_ano_para_mjd([2015.0, 2023.0])) == pytest.approx(2019.0, abs=0.01)
    assert estudo.ano_decimal(np.array([1769.2, 3650.0])) is None       # escala própria (Gaia)


# ---------------------------------------------------------------------------
# compatibilidade de brilho
# ---------------------------------------------------------------------------

def test_compatibilidade_casos_reais_da_cm_dra_sao_incompativeis():
    z = estudo.compatibilidade("ZTF (zr)", 20.785, 1038, G_CM, CM["tmag"])
    assert z["compativel"] is False and "outra estrela" in z["compatibilidade"]
    assert z["mag_esperada"] == pytest.approx(G_CM) and z["mag_esperada_origem"] == "G do Gaia DR4"
    w = estudo.compatibilidade("NEOWISE (W1, 3,4 µm)", 16.337, 3, G_CM, CM["tmag"])
    assert w["compativel"] is False
    assert "pontos insuficientes para dobrar" in w["compatibilidade"] and "outra estrela" in w["compatibilidade"]


def test_compatibilidade_valores_plausiveis_da_cm_dra():
    assert estudo.compatibilidade("ZTF (zr)", 12.9, 900, G_CM, CM["tmag"])["compativel"] is True
    # W1 muito mais brilhante que G é o normal para uma anã M: não é avaliado como problema
    assert estudo.compatibilidade("NEOWISE (W1, 3,4 µm)", 6.0, 40, G_CM, CM["tmag"])["compativel"] is True
    # g de uma estrela vermelha pode ser ~2 mag mais fraco que G
    assert estudo.compatibilidade("ZTF (zg)", 13.6, 500, G_CM, CM["tmag"])["compativel"] is True
    assert estudo.compatibilidade("ZTF (zg)", 15.0, 500, G_CM, CM["tmag"])["compativel"] is False


def test_compatibilidade_limite_de_pontos():
    assert estudo.compatibilidade("ZTF (zr)", 12.0, 9, G_CM, None)["compativel"] is False
    assert estudo.compatibilidade("ZTF (zr)", 12.0, 10, G_CM, None)["compativel"] is True


def test_compatibilidade_sem_gaia_usa_tmag_so_para_diferenca_grosseira():
    c = estudo.compatibilidade("ZTF (zr)", 11.5, 500, None, 10.16)
    assert c["compativel"] is None and c["mag_esperada_origem"].startswith("Tmag")
    assert estudo.compatibilidade("ZTF (zr)", 20.79, 500, None, 10.16)["compativel"] is False
    # W1 sem G: compara com Tmag + 3
    assert estudo.compatibilidade("NEOWISE (W1, 3,4 µm)", 16.3, 50, None, 10.16)["compativel"] is False
    assert estudo.compatibilidade("NEOWISE (W1, 3,4 µm)", 9.0, 50, None, 10.16)["compativel"] is True


def test_compatibilidade_sem_referencia_fica_nula():
    c = estudo.compatibilidade("ZTF (zr)", 14.0, 500, None, None)
    assert c["compativel"] is None and c["mag_esperada"] is None
    assert estudo.compatibilidade("ZTF (zr)", None, 500, G_CM, None)["compativel"] is None
    # poucos pontos continua bastando para marcar incompatível, mesmo sem referência
    assert estudo.compatibilidade("ZTF (zr)", 14.0, 3, None, None)["compativel"] is False


# ---------------------------------------------------------------------------
# NEOWISE: medida a medida na posição da data
# ---------------------------------------------------------------------------

class _Resposta:
    def __init__(self, texto):
        self.text = texto

    def raise_for_status(self):
        pass


def _csv_neowise():
    """CM Dra andando (W1 ≈ 6,2, saturada) + uma estrela de fundo parada a 2" da posição J2000 (W1 ≈ 16,3)."""
    anos = np.repeat(np.arange(2014.3, 2024.5, 0.5), 3)
    r, d = estudo.posicao_na_epoca(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], anos)
    linhas = [(rr, dd, m, 6.2, 0.02) for rr, dd, m in zip(r, d, _ano_para_mjd(anos))]
    rf, df_ = CM["ra"] + 2.0 / 3600 / math.cos(math.radians(CM["dec"])), CM["dec"]
    linhas += [(rf, df_, m, 16.3, 0.2) for m in _ano_para_mjd([2016.1, 2019.2, 2023.3])]
    tab = pd.DataFrame(linhas, columns=["ra", "dec", "mjd", "w1mpro", "w1sigmpro"])
    tab["qual_frame"] = 10
    tab["cc_flags"] = "0000"
    return tab.to_csv(index=False)


def _mock_irsa(monkeypatch, texto):
    pedidos = []

    def get(url, params=None, timeout=None):
        pedidos.append(params["QUERY"])
        return _Resposta(texto)

    import requests
    monkeypatch.setattr(requests, "get", get)
    return pedidos


def _circulo(sql):
    ra, dec, raio = (float(x) for x in re.search(r"CIRCLE\('ICRS', ([-\d.e]+), ([-\d.e]+), ([-\d.e]+)\)", sql).groups())
    return ra, dec, raio * 3600


def test_neowise_com_movimento_proprio_fica_so_com_a_estrela(monkeypatch):
    pedidos = _mock_irsa(monkeypatch, _csv_neowise())
    s = estudo.serie_neowise(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"])
    ra, dec, raio = _circulo(pedidos[0])
    meio = estudo.posicao_na_epoca(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], 0.5 * sum(estudo.INTERVALO_NEOWISE))
    assert abs(ra - meio[0]) < 1e-6 and abs(dec - meio[1]) < 1e-6
    assert raio > estudo.RAIO_NEOWISE_ARCSEC + 8               # cobre o caminho da estrela nos 10 anos
    assert s.mag_mediana == pytest.approx(6.2) and s.n == 63 and s.sep_arcsec < 0.1
    assert s.meta["medidas_fora_da_posicao_na_data"] == 3 and s.meta["posicao_por_medida"] is True
    assert any("saturado" in o for o in s.observacoes)


def test_neowise_sem_movimento_proprio_mantem_busca_fixa(monkeypatch):
    pedidos = _mock_irsa(monkeypatch, _csv_neowise())
    s = estudo.serie_neowise(CM["ra"], CM["dec"])
    ra, dec, raio = _circulo(pedidos[0])
    assert abs(ra - CM["ra"]) < 1e-9 and raio == pytest.approx(estudo.RAIO_NEOWISE_ARCSEC)
    # na posição fixa só a estrela de fundo cai no raio (é o erro do dossiê antigo)
    assert s.n == 3 and s.mag_mediana == pytest.approx(16.3) and s.meta["posicao_por_medida"] is False


# ---------------------------------------------------------------------------
# estudar(): o ZTF recebe a posição propagada e o dossiê ganha os campos novos
# ---------------------------------------------------------------------------

def _serie(fonte, t, mag):
    t = np.asarray(t, float)
    return SerieExterna(fonte=fonte, tempo=t, fluxo=np.ones_like(t), n=int(t.size), baseline_d=float(np.ptp(t)),
                        mag_mediana=mag, sep_arcsec=2.24, observacoes=[], meta={})


@pytest.fixture
def estudo_sem_rede(monkeypatch):
    import argos.crossmatch
    import argos.download
    import argos.ficha
    import argos.vizinhanca

    chamadas = {}
    monkeypatch.setattr(estudo, "identificar", lambda tic, ra, dec: {**CM, "escolha": "teste"})

    def sem_tess(tic, cfg):
        raise argos.download.SemDados("sem TESS no teste")

    def falha(*a, **k):
        raise RuntimeError("sem rede no teste")

    monkeypatch.setattr(argos.download, "baixar_tic", sem_tess)
    monkeypatch.setattr(argos.crossmatch, "cruzar", falha)
    monkeypatch.setattr(argos.vizinhanca, "consultar_vizinhas", falha)
    monkeypatch.setattr(argos.ficha, "montar", lambda *a, **k: {})
    monkeypatch.setattr(estudo, "gaia_dr4_fonte", lambda *a, **k: {"g_mag": G_CM, "brilho_compativel": True,
                                                                   "sep_arcsec": 28.4})
    monkeypatch.setattr(estudo, "serie_gaia_dr4", lambda f: _serie("Gaia DR4 (G)", np.linspace(1700, 3500, 69), G_CM))

    def ztf(ra, dec, cfg):
        chamadas["ztf"] = (ra, dec)
        return _serie("ZTF (zr)", np.linspace(2458198.9, 2460967.6, 1038), 20.785)

    def neowise(ra, dec, pmra=None, pmdec=None, epoca_ref=2000.0):
        chamadas["neowise"] = (ra, dec, pmra, pmdec, epoca_ref)
        return _serie("NEOWISE (W1, 3,4 µm)", _ano_para_mjd([2019.1, 2020.1, 2023.5]), 16.337)

    monkeypatch.setattr(estudo, "serie_ztf", ztf)
    monkeypatch.setattr(estudo, "serie_neowise", neowise)
    return chamadas


def test_estudar_propaga_posicao_e_marca_series_incompativeis(estudo_sem_rede):
    d = estudo.estudar(Config(), tic=CM["tic"])
    ch = estudo_sem_rede
    esperado = estudo.posicao_na_epoca(CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], 0.5 * sum(estudo.INTERVALO_ZTF))
    assert ch["ztf"][0] == pytest.approx(esperado[0], abs=1e-6) and ch["ztf"][1] == pytest.approx(esperado[1], abs=1e-6)
    assert float(estudo._sep_arcsec(*ch["ztf"], CM["ra"], CM["dec"])) > 30       # longe da posição J2000
    assert ch["neowise"] == (CM["ra"], CM["dec"], CM["pmra"], CM["pmdec"], 2000.0)

    f = {x["fonte"].split(" ")[0]: x for x in d["fontes"]}
    for nome in ("ZTF", "NEOWISE"):
        x = f[nome]
        for campo in ("mag_mediana", "sep_arcsec", "posicao_busca", "epoca_media_dados", "compativel",
                      "compatibilidade", "mag_esperada", "mag_esperada_origem"):
            assert campo in x, (nome, campo)
        assert x["compativel"] is False and x["mag_esperada"] == pytest.approx(G_CM)
        assert x["posicao_busca"]["movimento_proprio_aplicado"] is True
        assert set(x["posicao_busca"]) >= {"ra", "dec", "epoca", "criterio", "deslocamento_desde_j2000_arcsec"}
    assert "pontos insuficientes para dobrar" in f["NEOWISE"]["compatibilidade"]
    assert f["ZTF"]["epoca_media_dados"] == pytest.approx(2022.0, abs=0.05)
    assert "compativel" not in f["Gaia"]                     # Gaia: sem regra nova (não muda)
    assert d["leitura"]["situacao"] == "sem_tess"


def test_leitura_ignora_fonte_incompativel():
    class Res:
        status = "variavel_conhecida"

    fontes = [{"fonte": "ZTF (zr)", "veredicto": "nao_confirmado", "compativel": False},
              {"fonte": "Gaia DR4 (G)", "veredicto": "nao_confirmado"}]
    out = estudo._leitura(Res(), None, None, fontes, lambda *a: ("variavel_conhecida", "conhecida."))
    assert out["negam"] == ["Gaia DR4 (G)"]
