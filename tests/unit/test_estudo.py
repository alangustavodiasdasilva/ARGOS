"""Estudo sob demanda: partes sem rede (formato do pedido, leitura final, dossiês gravados)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from argos.confirmacao import SerieExterna
from argos.estudo import MAX_PONTOS_SERIE, _leitura, _serie_para_desenho, gravar_dossie, listar_dossies

RAIZ = Path(__file__).resolve().parents[2]


def _executor():
    spec = importlib.util.spec_from_file_location("estudo_gh", RAIZ / "deploy" / "github" / "estudo.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_pedido_so_aceita_os_dois_formatos():
    interpretar = _executor().interpretar
    assert interpretar("Estudo: TIC 199574208") == {"tic": 199574208}
    assert interpretar("estudo:  ra 248.58471 dec +57.16232 ") == {"ra": 248.58471, "dec": 57.16232}
    assert interpretar("Estudo: RA 10 Dec -5.5") == {"ra": 10.0, "dec": -5.5}
    for ruim in ("", "Estudo: TIC", "Estudo: TIC 12; rm -rf /", "Estudo: TIC 12\nEstudo: TIC 13", "Estudo: RA 400 Dec 0",
                 "Estudo: RA 10 Dec 95", "TIC 123", "Estudo: TIC $(whoami)", "Estudo: RA 1e5 Dec 0"):
        with pytest.raises(ValueError):
            interpretar(ruim)


def test_leitura_nunca_devolve_candidata():
    res = SimpleNamespace(status="em_validacao")
    decidir = lambda *a: ("candidata_nova", "Sinal detectado sem registro")   # noqa: E731
    fontes = [{"fonte": "Gaia DR4 (G)", "veredicto": "confirmado", "relacao": "f"},
              {"fonte": "ZTF (zr)", "veredicto": "confirmado", "relacao": "2f"},      # f/2 e 2f não contam
              {"fonte": "NEOWISE", "veredicto": "nao_confirmado", "relacao": "f"}]
    L = _leitura(res, None, None, fontes, decidir)
    assert L["situacao"] == "sinal_sem_registro" and "NÃO é uma candidata" in L["texto"]
    assert L["confirmam"] == ["Gaia DR4 (G)"] and L["negam"] == ["NEOWISE"]
    assert ". O mesmo período" in L["texto"]                     # frases separadas por ponto
    assert _leitura(None, None, None, [], decidir)["situacao"] == "sem_tess"
    assert _leitura(SimpleNamespace(status="sem_deteccao"), None, None, [], decidir)["situacao"] == "sem_deteccao"


def test_serie_para_desenho_usa_pontos_reais():
    t = np.arange(5000.0)
    s = SerieExterna(fonte="x", tempo=t, fluxo=1 + t * 1e-6, n=t.size, baseline_d=4999.0, mag_mediana=None, sep_arcsec=None)
    d = _serie_para_desenho(s)
    assert len(d["t"]) <= MAX_PONTOS_SERIE and not d["todos_os_pontos"]
    assert set(d["t"]) <= set(t.tolist())                        # subconjunto, sem interpolar
    curta = SerieExterna(fonte="x", tempo=t[:50], fluxo=np.ones(50), n=50, baseline_d=49.0, mag_mediana=None, sep_arcsec=None)
    assert _serie_para_desenho(curta)["todos_os_pontos"] and len(_serie_para_desenho(curta)["t"]) == 50


def test_dossies_gravados_e_listados(tmp_path):
    base = {"alvo": {"tic": 1, "ra": 1.0, "dec": 2.0, "tmag": 10.0}, "leitura": {"situacao": "conhecida"},
            "tess": {"periodo_d": 1.5}}
    gravar_dossie({**base, "gerado_em": "2026-12-07T10:00:00+00:00"}, tmp_path)
    gravar_dossie({**base, "alvo": {**base["alvo"], "tic": 2}, "gerado_em": "2026-12-08T10:00:00+00:00"}, tmp_path)
    (tmp_path / "TIC_3.json").write_text("{quebrado", encoding="utf-8")        # arquivo ruim não esconde os outros
    lista = listar_dossies(tmp_path)
    assert [e["tic"] for e in lista] == [2, 1] and lista[0]["periodo_d"] == 1.5
    assert listar_dossies(tmp_path / "nao_existe") == []
