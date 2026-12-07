"""Cruzamento com catálogos: lógica pura e comportamento em caso de falha (sem rede)."""

from __future__ import annotations

from dataclasses import replace

import astropy.units as u
import pytest
from astropy.table import Table

from argos import crossmatch as cm
from argos.config import Config
from argos.varredura import decidir_status

RA, DEC, TIC = 24.35431, -45.67789, 100100827
# Linha real devolvida pelo serviço em 2026-12-07 para o TIC 100100827 (WASP-18).
LINHA_WASP18 = {"tid": "100100827", "toidisplay": "TOI-185.01", "tfopwg_disp": "KP", "pl_orbper": "0.9414525",
                "ra": "24.3544620", "dec": "-45.6777940"}


@pytest.fixture
def cfg():
    """Configuração padrão sem pausas entre requisições."""
    padrao = Config()
    return replace(padrao, catalogos=replace(padrao.catalogos, intervalo_s=0.0))


def _vizier_vazio(coord, raio, cc):
    return {}, "servidor-falso", None


def _vizier_fora(coord, raio, cc):
    return None, None, "servidor-falso: HTTPError: 404"


def _toi_fora(adql, cc):
    raise ConnectionError("HTTP 403 bloqueado")


def test_catalogos_incluem_tess_svc():
    for tabela, periodo in (("table1", "Pvar"), ("table2", "P1"), ("table3", "Pvar")):
        _, nome, _, per = cm.CATALOGOS[f"J/ApJS/268/4/{tabela}"]
        assert (nome, per) == ("TIC", periodo)
    assert cm.N_CATALOGOS == len(cm.CATALOGOS) + 1


def test_normalizar_toi():
    r = cm._normalizar_toi(LINHA_WASP18, RA, DEC)
    assert r["catalogo"] == cm.CATALOGO_TOI and r["nome"] == "TOI-185.01" and r["tipo"] == "TOI/KP"
    assert r["periodo_d"] == pytest.approx(0.9414525) and r["tic"] == TIC
    assert 0.0 < r["sep_arcsec"] < 1.0
    # Campos vazios (CSV) viram None, nunca zero nem NaN.
    vazia = cm._normalizar_toi({"tid": "5", "toidisplay": "TOI-1.01", "tfopwg_disp": "", "pl_orbper": "",
                                "ra": "", "dec": ""}, RA, DEC)
    assert vazia["tipo"] == "TOI" and vazia["periodo_d"] is None and vazia["sep_arcsec"] is None


def test_separacao_arcsec():
    assert cm._separacao_arcsec(10.0, 0.0, 10.0, 1.0 / 3600) == pytest.approx(1.0, rel=1e-6)
    assert cm._separacao_arcsec(0.0, 60.0, 1.0 / 3600, 60.0) == pytest.approx(0.5, rel=1e-4)
    assert cm._separacao_arcsec(359.9999, 0.0, 0.0001, 0.0) == pytest.approx(0.72, rel=1e-4)


def test_adql_toi():
    q = cm._adql_toi(RA, DEC, 42.0, TIC)
    assert q.startswith("select tid,toidisplay,tfopwg_disp,pl_orbper,ra,dec from toi where tid=100100827 or (")
    assert "dec between -45.689557 and -45.666223" in q and "ra between" in q
    assert "contains" not in q.lower()            # funções geométricas são bloqueadas pelo serviço
    assert "tid=" not in cm._adql_toi(RA, DEC, 42.0, None)
    # A caixa atravessa RA = 0 e, perto do polo, cobre todas as ascensões retas.
    assert "(ra >= 359.98" in cm._adql_toi(0.001, 10.0, 42.0, None)
    assert "ra" not in cm._adql_toi(100.0, 89.99, 42.0, None).split("where")[1]


def test_toi_do_alvo_pelo_tic(monkeypatch, cfg):
    vizinha = dict(LINHA_WASP18, tid="999", toidisplay="TOI-9.01", ra="24.3600", dec="-45.6779")
    canto = dict(LINHA_WASP18, tid="998", toidisplay="TOI-8.01", ra="24.3700", dec="-45.6890")
    monkeypatch.setattr(cm, "_consultar_vizier", _vizier_vazio)
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: [vizinha, LINHA_WASP18, canto])
    res = cm.cruzar(RA, DEC, 0.0, cfg, tic=TIC)
    assert res.completo and res.conhecida and res.erro is None
    assert [r["nome"] for r in res.registros_alvo] == ["TOI-185.01"]
    assert [r["nome"] for r in res.registros_vizinhos] == ["TOI-9.01"]      # o do canto da caixa fica fora dos 42"
    assert len(res.consultas) == cm.N_CATALOGOS
    assert res.consultas[-1]["catalogo"] == cm.CATALOGO_TOI and res.consultas[-1]["n_registros"] == 2
    assert all(c["sucesso"] for c in res.consultas)


def test_toi_por_posicao_sem_tic(monkeypatch, cfg):
    """Sem TIC, vale a posição; com TIC diferente, o TOI a 0,5" é de outra estrela (vizinha)."""
    monkeypatch.setattr(cm, "_consultar_vizier", _vizier_vazio)
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: [LINHA_WASP18])
    assert cm.cruzar(RA, DEC, 0.0, cfg).conhecida                           # assinatura posicional antiga
    outro = cm.cruzar(RA, DEC, 0.0, cfg, tic=1)
    assert not outro.conhecida and len(outro.registros_vizinhos) == 1


def test_sem_registros_e_cruzamento_completo(monkeypatch, cfg):
    monkeypatch.setattr(cm, "_consultar_vizier", _vizier_vazio)
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: [])
    res = cm.cruzar(RA, DEC, None, cfg, tic=TIC)
    assert res.completo and not res.conhecida and not res.registros_vizinhos
    assert res.resumo() == f"nenhum registro de variabilidade em {cm.N_CATALOGOS} catálogos"


def test_falha_do_toi_deixa_cruzamento_incompleto(monkeypatch, cfg):
    chamadas = []
    monkeypatch.setattr(cm, "_consultar_vizier", _vizier_vazio)
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: chamadas.append(adql) or _toi_fora(adql, cc))
    res = cm.cruzar(RA, DEC, 0.0, cfg, tic=TIC)
    assert len(chamadas) == cfg.catalogos.tentativas
    assert not res.completo and not res.conhecida
    assert "ConnectionError" in res.erro and "HTTP 403 bloqueado" in res.erro
    toi = res.consultas[-1]
    assert toi["catalogo"] == cm.CATALOGO_TOI and toi["sucesso"] is False and toi["erro"] == res.erro
    assert all(c["sucesso"] for c in res.consultas[:-1])                    # o VizieR respondeu
    # Consequência na regra de status: nunca "candidata_nova".
    from types import SimpleNamespace
    status, _ = decidir_status(SimpleNamespace(status="candidata_nova", justificativa="j",
                                               final=SimpleNamespace(periodo_adotado=1.0)), res)
    assert status == "duvidosa"


def test_falha_do_vizier_preserva_erro_e_registros_do_toi(monkeypatch, cfg):
    monkeypatch.setattr(cm, "_consultar_vizier", _vizier_fora)
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: [LINHA_WASP18])
    res = cm.cruzar(RA, DEC, 0.0, cfg, tic=TIC)
    assert not res.completo and res.servidor is None and res.erro == "servidor-falso: HTTPError: 404"
    assert [c["sucesso"] for c in res.consultas] == [False] * len(cm.CATALOGOS) + [True]
    assert res.conhecida                                                    # o TOI encontrado não se perde
    monkeypatch.setattr(cm, "_buscar_toi", _toi_fora)
    ambos = cm.cruzar(RA, DEC, 0.0, cfg, tic=TIC)
    assert "404" in ambos.erro and "HTTP 403 bloqueado" in ambos.erro


def test_registros_do_vizier_e_ordem(monkeypatch, cfg):
    """TESS-SVC entra pelo caminho comum do VizieR; o TOI fica depois dos catálogos de variáveis."""
    svc = Table({"TIC": [TIC, 7], "P1": [0.47, 3.0], "P2": [0.94, 1.5], "_r": [0.3, 30.0] * u.arcsec})
    monkeypatch.setattr(cm, "_consultar_vizier", lambda coord, raio, cc: ({"J/ApJS/268/4/table2": svc}, "s", None))
    monkeypatch.setattr(cm, "_buscar_toi", lambda adql, cc: [LINHA_WASP18])
    res = cm.cruzar(RA, DEC, 0.0, cfg, tic=TIC)
    assert [r["catalogo"] for r in res.registros_alvo] == ["J/ApJS/268/4/table2", cm.CATALOGO_TOI]
    assert res.registros_alvo[0] == {"catalogo": "J/ApJS/268/4/table2", "nome": TIC, "tipo": None,
                                     "periodo_d": 0.47, "sep_arcsec": pytest.approx(0.3)}
    assert [r["nome"] for r in res.registros_vizinhos] == [7]


def test_buscar_toi_rejeita_resposta_que_nao_e_csv(monkeypatch, cfg):
    """Página de bloqueio (HTML) com HTTP 200 não pode ser lida como 'nenhum TOI'."""
    import requests
    from types import SimpleNamespace

    def _resposta(texto):
        return lambda *a, **k: SimpleNamespace(text=texto, raise_for_status=lambda: None)

    monkeypatch.setattr(requests, "get", _resposta("<!DOCTYPE html><html>blocked</html>"))
    with pytest.raises(RuntimeError, match="resposta inesperada"):
        cm._buscar_toi("select", cfg.catalogos)
    monkeypatch.setattr(requests, "get", _resposta("tid,toidisplay,tfopwg_disp,pl_orbper,ra,dec\n"))
    assert cm._buscar_toi("select", cfg.catalogos) == []
