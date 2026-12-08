"""Regra da análise de pixels no status (varredura.aplicar_pixels)."""

import pytest

from argos.varredura import aplicar_pixels

BASE = ("Sinal detectado (P = 1.480000 d); sem registro em 9 catálogos e sem registro de variabilidade "
        "confirmada no Gaia DR4. Pendente: análise de pixels e revisão humana Teste de ruído: ok.")


def test_no_alvo_mantem_candidata_e_tira_pendencia_de_pixels():
    s, j = aplicar_pixels("candidata_nova", BASE, {"veredito": "pixels_no_alvo", "motivo": "0,8\" do alvo"})
    assert s == "candidata_nova"
    assert "Pendente: análise de pixels" not in j and j.endswith("Pendente: revisão humana")


@pytest.mark.parametrize("veredito,status", [("pixels_em_vizinha", "contaminada"),
                                             ("pixels_fora_do_alvo", "duvidosa"),
                                             ("pixels_inconclusivo", "duvidosa")])
def test_vereditos_que_rebaixam(veredito, status):
    s, j = aplicar_pixels("candidata_nova", BASE, {"veredito": veredito, "motivo": "x"})
    assert s == status and "análise de pixels" in j


def test_sem_analise_nao_vira_candidata():
    assert aplicar_pixels("candidata_nova", BASE, None)[0] == "duvidosa"


def test_nao_mexe_em_quem_nao_e_candidata():
    for s0 in ("duvidosa", "conhecida", "contaminada", "artefato", "sem_deteccao"):
        assert aplicar_pixels(s0, "j", {"veredito": "pixels_no_alvo", "motivo": "x"}) == (s0, "j")
