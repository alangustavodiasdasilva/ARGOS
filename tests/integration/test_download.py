"""Testes de integração com o MAST (rodam só com --rede)."""

from __future__ import annotations

from dataclasses import replace

import pytest

from argos.config import Config, ConfigDados
from argos.download import ErroAquisicao, Repositorio, SemDados, _com_retentativas, baixar


@pytest.mark.rede
def test_baixar_um_setor_e_reutilizar_cache(tmp_path):
    cfg = replace(Config(), dados=replace(ConfigDados(), diretorio=str(tmp_path)))
    import os
    os.environ.pop("ARGOS_DATA_DIR", None)
    a = baixar("WASP-18", cfg, setores=[2])
    assert len(a) == 1 and a[0].setor == 2
    assert a[0].metadados["TICID"] == 100100827
    b = baixar("WASP-18", cfg, setores=[2])           # segunda vez: cache
    assert a[0].sha256 == b[0].sha256
    assert Repositorio(cfg).arquivos("WASP-18")[0].setor == 2


@pytest.mark.rede
def test_alvo_inexistente_nao_e_falha_silenciosa(tmp_path):
    cfg = replace(Config(), dados=replace(ConfigDados(), diretorio=str(tmp_path)))
    with pytest.raises((SemDados, ErroAquisicao)):
        baixar("ALVO_QUE_NAO_EXISTE_ARGOS_123", cfg)


def test_falha_de_rede_vira_erro_explicito():
    """Sem rede: a falha deve virar ErroAquisicao, nunca 'nenhum resultado'."""
    def quebra():
        raise ConnectionError("simulada")
    with pytest.raises(ErroAquisicao):
        _com_retentativas(quebra, "teste", tentativas=2, espera_s=0.01)
