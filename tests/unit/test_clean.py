"""Testes de preservação de sinal (critério C2): a limpeza não pode destruir
eclipses, flares nem pulsações."""

from __future__ import annotations

import numpy as np
import pytest

from argos.clean import marcar_outliers, normalizar, remover_tendencia, sigma_robusto
from argos.config import ConfigDeteccao
from argos.detect import analisar_lomb_scargle
from tests.conftest import tempos_tess


def _eclipse(t, p, t0, prof, dur):
    fase = ((t - t0) / p + 0.5) % 1 - 0.5
    return 1 - prof * (np.abs(fase * p) < dur / 2)


def test_outliers_nao_removem_eclipses(rng):
    t = tempos_tess()
    y = _eclipse(t, 1.2684, 0.4, 0.45, 0.1) + rng.normal(0, 0.001, t.size)
    em_eclipse = y < 0.8
    m = marcar_outliers(y, 5.0, 0.0)
    assert not m[em_eclipse].any()


def test_flare_e_marcado_mas_preservado(rng):
    t = tempos_tess()
    y = 1 + rng.normal(0, 0.001, t.size)
    i = t.size // 3
    y[i:i + 5] += np.array([0.05, 0.03, 0.02, 0.01, 0.006])
    m = marcar_outliers(y, 5.0)
    assert m[i:i + 3].all()
    # os pontos continuam no array (a função só devolve a máscara)
    assert y[i] > 1.04


def test_outliers_ruido_gaussiano_quase_nada(rng):
    y = 1 + rng.normal(0, 0.001, 20000)
    assert marcar_outliers(y, 5.0).sum() <= 2


def test_sigma_robusto_ignora_outliers(rng):
    y = rng.normal(0, 1, 10000)
    y[:100] = 50
    assert sigma_robusto(y) == pytest.approx(1.0, rel=0.05)


def test_normalizar_rejeita_mediana_invalida():
    with pytest.raises(ValueError):
        normalizar(np.array([-1.0, -2.0]), np.array([0.1, 0.1]))


@pytest.mark.parametrize("periodo", [0.1, 0.5])
def test_detrending_preserva_sinal_curto(rng, periodo):
    """Janela de 3 d ≥ 3×P: a amplitude deve ser preservada em ≥ 90%."""
    t = tempos_tess(cadencia_min=10)
    a = 0.01
    tendencia = 1 + 0.003 * np.sin(2 * np.pi * t / 20)   # deriva lenta tipo instrumental
    y = tendencia * (1 + a * np.sin(2 * np.pi * t / periodo)) + rng.normal(0, 0.001, t.size)
    yd = y / remover_tendencia(t, y, 3.0)
    r = analisar_lomb_scargle(t, yd, None, ConfigDeteccao(), freq_max=15)
    assert abs(r.dominante.periodo - periodo) < 0.01 * periodo
    assert r.dominante.amplitude / a >= 0.90


def test_detrending_com_janela_curta_destroi_sinal_longo(rng):
    """Documenta o perigo (Fase 0, correção #6): P = 5 d com janela de 3 d é
    fortemente atenuado. Este teste PASSA quando o sinal é destruído."""
    t = tempos_tess(cadencia_min=10)
    a = 0.01
    y = 1 + a * np.sin(2 * np.pi * t / 5.0) + rng.normal(0, 0.001, t.size)
    yd = y / remover_tendencia(t, y, 3.0)
    r = analisar_lomb_scargle(t, yd, None, ConfigDeteccao(), freq_max=15)
    amp_5d = max((f.amplitude for f in r.frequencias if abs(f.periodo - 5.0) < 0.5), default=0.0)
    assert amp_5d / a < 0.5


def test_injecao_recuperacao_sem_detrending(rng):
    """Grade de injeção: sem detrending, recuperação de amplitude ≥ 90% e período
    dentro de 3σ para S/N alto."""
    t = tempos_tess(cadencia_min=10)
    for periodo in (0.08, 0.3, 1.0, 3.0, 8.0):
        a = 0.005
        y = 1 + a * np.sin(2 * np.pi * t / periodo + 1.0) + rng.normal(0, 0.001, t.size)
        m = marcar_outliers(y, 5.0)
        r = analisar_lomb_scargle(t[~m], y[~m], None, ConfigDeteccao(), freq_max=15)
        f1 = r.dominante
        assert abs(f1.periodo - periodo) < max(3 * f1.sigma_periodo, 1e-6), periodo
        assert f1.amplitude / a >= 0.90, periodo
