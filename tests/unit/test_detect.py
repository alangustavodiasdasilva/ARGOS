"""Testes sintéticos de detect.py — sinais com parâmetros conhecidos."""

from __future__ import annotations

import numpy as np
import pytest

from argos.config import ConfigBLS, ConfigDeteccao
from argos.detect import (analisar_bls, analisar_lomb_scargle, espectro_amplitude,
                          grade_frequencias, janela_espectral, tolerancia_periodo)
from tests.conftest import tempos_tess

CFG = ConfigDeteccao()


def test_amplitude_do_espectro_corresponde_a_semiamplitude(rng):
    """A normalização sqrt(4P/N) deve devolver a semi-amplitude da senoide."""
    t = tempos_tess(cadencia_min=10)
    y = 0.01 * np.sin(2 * np.pi * 1.7 * t)
    grade = grade_frequencias(t, CFG, 5.0)
    amp = espectro_amplitude(t, y, grade)
    assert amp.max() == pytest.approx(0.01, rel=0.03)


def test_recupera_senoide_com_ruido_branco(rng):
    t = tempos_tess()
    p_real, a_real = 0.5, 0.01
    y = 1 + a_real * np.sin(2 * np.pi * t / p_real) + rng.normal(0, 0.002, t.size)
    r = analisar_lomb_scargle(t, y, np.full(t.size, 0.002), CFG)
    assert r.detectado
    f1 = r.dominante
    assert abs(f1.periodo - p_real) < 3 * f1.sigma_periodo
    assert f1.amplitude == pytest.approx(a_real, rel=0.05)
    # senoide pura: nenhuma frequência extra significativa
    assert len(r.frequencias) <= 2


def test_incerteza_mo99_e_realista(rng):
    """Dispersão real das frequências medidas deve ser compatível com σ_f (fator 2)."""
    t = tempos_tess(cadencia_min=10)
    f_real = 2.3
    erros, sigmas = [], []
    for _ in range(30):
        y = 0.005 * np.sin(2 * np.pi * f_real * t + rng.uniform(0, 6.28)) + rng.normal(0, 0.003, t.size)
        r = analisar_lomb_scargle(t, y, None, CFG, freq_max=10)
        erros.append(r.dominante.frequencia - f_real)
        sigmas.append(r.dominante.sigma_frequencia)
    razao = np.std(erros) / np.mean(sigmas)
    assert 0.5 < razao < 2.0, f"dispersão/σ_MO99 = {razao:.2f}"


def test_harmonicos_de_sinal_nao_senoidal(rng):
    """Curva tipo RR Lyrae (subida rápida, descida lenta) = fundamental + harmônicos."""
    t = tempos_tess(cadencia_min=10)
    f1 = 1.0 / 0.5668
    y = sum((0.2 / k) * np.sin(2 * np.pi * k * f1 * t) for k in range(1, 6))
    y = y + rng.normal(0, 0.002, t.size)
    r = analisar_lomb_scargle(t, y, None, CFG)
    assert abs(r.dominante.frequencia - f1) < 0.1 / r.baseline_d
    harm = {f.harmonico for f in r.frequencias if f.harmonico}
    assert {"2f1", "3f1", "4f1"} <= harm


def test_nao_extrai_frequencias_nao_resolvidas(rng):
    """Regressão (TIC 198285961): sinal quase periódico de período longo, cuja amplitude muda ao
    longo do setor, não pode virar um par de senoides degeneradas com amplitudes absurdas."""
    t = tempos_tess(cadencia_min=10)
    a = 0.002 * (1 + 0.5 * (t - t.mean()) / np.ptp(t))          # amplitude crescente (manchas evoluindo)
    y = 1 + a * np.sin(2 * np.pi * t / 4.4) + rng.normal(0, 0.0003, t.size)
    r = analisar_lomb_scargle(t, y, None, CFG)
    fs = sorted(f.frequencia for f in r.frequencias)
    assert all(b - a_ > 0.2 / r.baseline_d for a_, b in zip(fs, fs[1:])), fs
    assert r.dominante.amplitude < 0.004, r.dominante.amplitude   # da ordem da amplitude real, não dezenas de vezes maior
    assert abs(r.dominante.periodo - 4.4) < 0.15


def test_ruido_branco_taxa_de_falso_positivo(rng):
    """Critério C7: ≤ 1% de falsos positivos em ruído branco puro."""
    t = tempos_tess(cadencia_min=10)
    fp = 0
    for _ in range(100):
        y = 1 + rng.normal(0, 0.001, t.size)
        r = analisar_lomb_scargle(t, y, np.full(t.size, 0.001), CFG)
        fp += r.detectado
    assert fp <= 1, f"{fp}/100 falsos positivos em ruído branco"


def _ar1(n, phi, sigma, rng):
    e = rng.normal(0, sigma, n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def test_ruido_vermelho_fap_isolada_engana(rng):
    """Documenta o risco: com ruído AR(1), a FAP de Baluev sozinha acusa
    "detecção" com frequência muito maior que a nominal. O critério combinado
    (S/N local + FAP) deve reduzir essa taxa."""
    t = tempos_tess(cadencia_min=10)
    so_fap, combinado = 0, 0
    n = 60
    for _ in range(n):
        y = 1 + _ar1(t.size, 0.95, 0.0005, rng)
        r = analisar_lomb_scargle(t, y, np.full(t.size, 0.0005), CFG)
        so_fap += r.fap_dominante < CFG.fap_limiar
        combinado += r.detectado
    print(f"\nAR(1) φ=0,95: FAP isolada {so_fap}/{n}, critério combinado {combinado}/{n}")
    assert so_fap > n * 0.5          # a FAP analítica é enganada
    assert combinado < so_fap        # o S/N local ajuda


def test_janela_espectral_tem_pico_unitario_em_zero():
    t = tempos_tess()
    f, w = janela_espectral(t)
    assert w[0] == pytest.approx(1.0)
    assert np.all(w <= 1.0 + 1e-9)


def test_bls_recupera_transito(rng):
    """Trânsito em caixa: P = 0,94145 d (WASP-18 b), profundidade 1%, 2 h."""
    t = np.concatenate([tempos_tess(), tempos_tess() + 27.4])
    p, prof, dur = 0.94145, 0.01, 2.0 / 24
    fase = ((t - 0.3) / p + 0.5) % 1 - 0.5
    y = 1 - prof * (np.abs(fase * p) < dur / 2) + rng.normal(0, 0.003, t.size)
    # binagem para 10 min acelera o teste sem afetar trânsitos de 2 h
    tb = t[::5]; yb = np.array([y[i:i + 5].mean() for i in range(0, t.size, 5)])
    r = analisar_bls(tb, yb, None, ConfigBLS(periodo_min_d=0.5, periodo_max_d=3.0))
    assert abs(r.periodo - p) < tolerancia_periodo(p, 0, np.ptp(t))
    assert r.profundidade == pytest.approx(prof, rel=0.1)


def test_tolerancia_periodo_respeita_os_tres_termos():
    assert tolerancia_periodo(1.0, 0.01, 27) == pytest.approx(0.03)
    assert tolerancia_periodo(1.0, 1e-6, 27) == pytest.approx(0.1 / 27)
    assert tolerancia_periodo(0.5668, 1e-6, 27, variacao_intrinseca=0.0015) == pytest.approx(0.0015)
