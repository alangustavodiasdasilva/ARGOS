"""Ficha física: identificação da estrela e contas (sem rede). Valores de referência conferidos
com consultas reais ao Gaia DR4 em 2026-12-07 (CM Dra e TIC 388368479)."""

from __future__ import annotations

import math

from argos.ficha import (cinematica, classe_por_logg, dispersao, distancia, elementos_gaia, escolher_fonte,
                         indicios_binaria, luminosidade_x, magnitude_absoluta, para_epoca_2000)

# CM Dra no TIC (época 2000) e no Gaia DR4 (época 2017,5): 28" de deslocamento por movimento próprio.
CM_TIC = (248.58470795746, 57.1623237628578, 10.1645)
PM = (-1113.92, 1181.07)


def _cm_dra_dr4():
    anos = 17.5
    dec = CM_TIC[1] + PM[1] / 3.6e6 * anos
    ra = CM_TIC[0] + PM[0] / 3.6e6 * anos / math.cos(math.radians(dec))
    return {"source_id": "1431176943768690816", "ra": ra, "dec": dec, "pmra": PM[0], "pmdec": PM[1], "phot_g_mean_mag": 11.51}


def test_identificacao_nao_pega_a_vizinha_parada_na_posicao_antiga():
    intrusa = {"source_id": "1431176875049213440", "ra": CM_TIC[0] + 0.0008, "dec": CM_TIC[1] + 0.0004,
               "pmra": 1.0, "pmdec": -2.0, "phot_g_mean_mag": 20.2}          # a 2" da posição J2000, G = 20
    f, motivo = escolher_fonte([intrusa, _cm_dra_dr4()], CM_TIC[0], CM_TIC[1], CM_TIC[2])
    assert f["source_id"] == "1431176943768690816" and f["sep_j2000_arcsec"] < 0.1 and motivo == ""
    r0, d0 = para_epoca_2000(_cm_dra_dr4()["ra"], _cm_dra_dr4()["dec"], *PM)
    assert abs(r0 - CM_TIC[0]) < 1e-5 and abs(d0 - CM_TIC[1]) < 1e-6


def test_identificacao_com_movimento_proprio_vazio_e_recusa_quando_nao_ha_candidata():
    # DR4: estrela brilhante com pm NULL no gaia_source (astrometria em tabela NSS) tem de casar mesmo assim
    brilhante = {"source_id": "1", "ra": 300.24732, "dec": 12.73138, "pmra": None, "pmdec": None, "phot_g_mean_mag": 11.46}
    fraca = {"source_id": "2", "ra": 300.24852, "dec": 12.73138, "pmra": 3.0, "pmdec": 1.0, "phot_g_mean_mag": 17.0}
    f, _ = escolher_fonte([fraca, brilhante], 300.24732, 12.73138, 11.03)
    assert f["source_id"] == "1"
    f, motivo = escolher_fonte([fraca], 300.24732, 12.73138, 11.03)
    assert f is None and "brilho compatível" in motivo
    assert escolher_fonte([], 1.0, 2.0, 10.0)[0] is None


def test_distancia_brilho_e_velocidades_batem_com_os_valores_reais():
    d = distancia(67.3276, 0.0075, {"r_med_geo": 14.8547}, 14.8422)
    assert abs(d["adotada_pc"] - 14.8547) < 1e-6 and abs(d["inverso_paralaxe_pc"] - 14.853) < 0.01
    assert abs(magnitude_absoluta(11.5103, 14.8547, 0.0)["M_G"] - 10.651) < 0.005
    c = cinematica(-1113.92, 1181.07, 67.3276, -118.87)
    assert abs(c["v_tangencial_km_s"] - 114.3) < 0.1 and abs(c["v_espacial_km_s"] - 164.9) < 0.1
    ruim = distancia(0.5, 0.4, None, None)                      # paralaxe/erro = 1,25: 1000/ϖ não é usado
    assert ruim["adotada_pc"] is None and "erro relativo alto" in ruim["observacao"]
    assert magnitude_absoluta(11.0, None, 0.1)["M_G"] is None
    assert "sem correção" in magnitude_absoluta(11.0, 100.0, None)["observacao"]
    assert cinematica(None, None, 1.0, None)["mov_proprio_mas_ano"] is None


def test_binaria_dispersao_classe_e_raios_x():
    fonte = {"ruwe": 1.03, "rv_assumed_sb2": True, "fraction_double_lined": 0.8}
    s = indicios_binaria(fonte, {"non_single_star": 2.0}, {"period": 1.26839, "solution_type": "SB2"}, None)
    assert any("espectroscópica" in x for x in s) and any("1.26839" in x for x in s) and any("linhas duplas" in x for x in s)
    assert indicios_binaria({"ruwe": 1.0}, {"non_single_star": 0.0}, None, None) == []
    assert any("aceleração" in x for x in indicios_binaria({}, {"non_single_star": 1.0}, None, {"ruwe": 1.05}))
    assert any("RUWE" in x for x in indicios_binaria({"ruwe": 2.3}, None, None, None))
    m = dispersao({"a": 1.70, "b": 1.51, "c": None, "d": 1.14})
    assert m["n"] == 3 and m["minimo"] == 1.14 and m["maximo"] == 1.70 and dispersao({"a": None})["n"] == 0
    assert classe_por_logg(4.89).startswith("anã") and classe_por_logg(3.7) == "subgigante" and classe_por_logg(2.6) == "gigante"
    assert classe_por_logg(None) is None
    x = luminosidade_x(4.78e-11, 14.85, 0.4)
    assert 1.2e30 < x["L_X_erg_s"] < 1.4e30 and luminosidade_x(None, 10.0, 1.0)["L_X_erg_s"] is None


def test_elementos_do_gaia_so_com_valor_nao_calibrado():
    chem = {"cafe_gspspec": -0.031, "cafe_gspspec_nlines": 6.0, "cafe_gspspec_calib": -0.003,
            "sfe_gspspec": 0.212, "sfe_gspspec_nlines": 1.0,
            "sife_gspspec": None, "sife_gspspec_calib": 0.169}       # calibrado sem medida: não entra
    e = {x["elemento"]: x for x in elementos_gaia(chem)}
    assert set(e) == {"[Ca/Fe]", "[S/Fe]"} and e["[Ca/Fe]"]["firme"] and not e["[S/Fe]"]["firme"]
    assert elementos_gaia(None) == []


def test_periodo_luminosidade_so_testa_o_que_se_aplica():
    from argos.ficha import periodo_luminosidade

    # AE UMa (valores reais de 2026-12-07): P = 0,08602 d, 710,7 pc, V = 11,342 (APASS), A_V ≈ 0,08
    t = periodo_luminosidade(0.08602, 710.7, 11.236, 0.388, 11.342, 0.08)
    assert [x["classe"] for x in t] == ["delta Scuti (modo fundamental)"]
    assert abs(t[0]["previsto_mag"] - 1.792) < 0.005 and t[0]["compativel"] and abs(t[0]["residuo_mag"]) < 0.3
    # a mesma estrela dez vezes mais perto seria 5 mag mais fraca do que a relação prevê: incompatível
    assert periodo_luminosidade(0.08602, 71.07, 11.236, 0.388, 11.342, 0.08)[0]["compativel"] is False
    # P = 0,25 d cai em duas faixas (delta Scuti e RR Lyrae); P = 5 d só na de Cefeidas, pelo Wesenheit
    assert len(periodo_luminosidade(0.25, 500.0, 11.0, 0.5, 11.2, 0.0)) == 2
    c = periodo_luminosidade(5.0, 2000.0, 8.0, 1.0, None, None)
    assert c[0]["banda"] == "W" and abs(c[0]["previsto_mag"] - (-2.701 - 3.320 * 0.69897)) < 1e-3 and c[0]["observado_mag"] is not None
    sem_v = periodo_luminosidade(0.08, 700.0, 11.0, 0.4, None, None)
    assert sem_v[0]["compativel"] is None and "sem magnitude V" in sem_v[0]["motivo"]
    assert periodo_luminosidade(300.0, 100.0, 9.0, 1.0, 9.0, 0.0) == []      # fora de todas as faixas
    assert periodo_luminosidade(0.1, None, 9.0, 1.0, 9.0, 0.0) == []        # sem distância não há teste


def test_fundo_do_diagrama_cor_magnitude_e_real_e_coerente():
    import json
    from pathlib import Path

    import argos

    f = json.loads((Path(argos.__file__).parent / "dados" / "cmd_fundo.json").read_text(encoding="utf-8"))
    assert f["n_estrelas"] > 10000 and "gaiadr3.gaia_source" in f["consulta"]
    assert len(f["contagem"]) == f["cor"]["n"] and len(f["contagem"][0]) == f["mag"]["n"]
    assert sum(map(sum, f["contagem"])) <= f["n_estrelas"]
