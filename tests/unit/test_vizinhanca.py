"""Critério de conservação de fluxo para a origem do sinal (sem rede)."""

from __future__ import annotations

import pytest

from argos.vizinhanca import MARGEM_BANDA, avaliar_origem, resumo_texto


def _viz(*vizinhas):
    return {"alvo": {"source_id": "1", "ra": 10.0, "dec": 0.0, "g_mag": 10.0}, "raio_abertura_arcsec": 42.0,
            "vizinhas": [{"source_id": str(i + 2), "sep_arcsec": s, "delta_g": dg} for i, (s, dg) in enumerate(vizinhas)]}


def test_vizinha_fraca_nao_pode_produzir_sinal_grande():
    # vizinha 5 mag mais fraca = 1% do fluxo do alvo; sinal de 10% pico a pico
    av = avaliar_origem(_viz((10.0, 5.0)), pico_a_pico=0.10)
    v = av["vizinhas"][0]
    assert v["fluxo_rel_alvo"] == pytest.approx(0.01)
    assert v["amplitude_necessaria"] == pytest.approx(0.10 * 1.01 / 0.01)     # ≈ 1010%: impossível
    assert v["capaz"] is False and av["capazes"] == 0
    nivel, texto = resumo_texto(av)
    assert nivel == "informativo" and "Nenhuma vizinha" in texto


def test_vizinha_fraca_pode_produzir_sinal_pequeno():
    # mesmo cenário, sinal de 500 ppm pico a pico: bastaria a vizinha variar 5%
    av = avaliar_origem(_viz((10.0, 5.0)), pico_a_pico=0.0005)
    assert av["vizinhas"][0]["amplitude_necessaria"] == pytest.approx(0.0005 * 1.01 / 0.01)
    assert av["vizinhas"][0]["capaz"] is True
    assert resumo_texto(av)[0] == "medio"


def test_fora_da_abertura_nao_conta_e_diluicao_do_alvo():
    av = avaliar_origem(_viz((60.0, 0.0), (5.0, 0.0)), pico_a_pico=0.10)
    fora, dentro = sorted(av["vizinhas"], key=lambda v: -v["sep_arcsec"])
    assert fora["na_abertura"] is False and fora["capaz"] is False
    assert dentro["no_pixel"] is True
    assert av["fracao_fluxo_alvo"] == pytest.approx(0.5)            # alvo + uma gêmea na abertura
    assert av["amplitude_intrinseca_alvo"] == pytest.approx(0.2)    # 10% observado ⇒ 20% no alvo


def test_margem_de_banda_e_conservadora():
    # exatamente no limite físico (100%): ainda tratada como capaz, por causa da margem G→TESS
    av = avaliar_origem(_viz((10.0, 2.5)), pico_a_pico=0.10 / 1.1)
    assert av["vizinhas"][0]["amplitude_necessaria"] < MARGEM_BANDA
    assert av["vizinhas"][0]["capaz"] is True


def test_sem_alvo_identificado():
    av = avaliar_origem({"alvo": None, "vizinhas": [], "raio_abertura_arcsec": 42.0, "motivo": "x"}, 0.02)
    assert av["avaliado"] is False and resumo_texto(av)[0] == "medio"
