"""Fixtures compartilhadas e controle de testes dependentes de rede."""

from __future__ import annotations

import numpy as np
import pytest


def pytest_addoption(parser):
    parser.addoption("--rede", action="store_true", default=False,
                     help="executa testes que acessam a internet (MAST)")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--rede"):
        return
    pular = pytest.mark.skip(reason="teste de rede: use --rede para executar")
    for item in items:
        if "rede" in item.keywords:
            item.add_marker(pular)


def tempos_tess(dias: float = 27.0, cadencia_min: float = 2.0, lacuna_d: float = 1.0,
                rng: np.random.Generator | None = None) -> np.ndarray:
    """Tempos parecidos com um setor TESS: amostragem regular com lacuna no meio
    (downlink no perigeu, a cada ~13,7 d)."""
    t = np.arange(0.0, dias, cadencia_min / 1440.0)
    meio = dias / 2
    return t[(t < meio - lacuna_d / 2) | (t > meio + lacuna_d / 2)]


@pytest.fixture
def rng():
    return np.random.default_rng(20261207)
