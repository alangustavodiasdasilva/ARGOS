"""Fase 1b: combinações de frequências, bootstrap em blocos, FAP por surrogates, BLS refinado."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from argos.config import ConfigBLS, ConfigDeteccao
from argos.detect import analisar_bls, analisar_lomb_scargle, bootstrap_frequencias, fap_surrogates
from tests.conftest import tempos_tess

CFG = ConfigDeteccao()


def _ar1(n, phi, sigma, rng):
    e = rng.normal(0, sigma, n)
    x = np.empty(n); x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def test_duplo_modo_com_combinacoes(rng):
    """δ Scuti de duplo modo (frequências da AE UMa): f0 e f1 independentes;
    2f0 e f0+f1 classificados como harmônico e combinação."""
    t = tempos_tess()
    f0, f1 = 11.6257, 15.0314
    y = (0.20 * np.sin(2 * np.pi * f0 * t) + 0.08 * np.sin(2 * np.pi * 2 * f0 * t + 1)
         + 0.05 * np.sin(2 * np.pi * f1 * t + 2) + 0.02 * np.sin(2 * np.pi * (f0 + f1) * t + 0.5)
         + rng.normal(0, 0.002, t.size))
    r = analisar_lomb_scargle(t, y, None, CFG)
    indep = sorted(f.frequencia for f in r.frequencias if f.harmonico is None)
    assert len(indep) == 2
    assert abs(indep[0] - f0) < 1e-3 and abs(indep[1] - f1) < 1e-3
    rotulos = {round(f.frequencia, 2): f.harmonico for f in r.frequencias}
    assert rotulos[round(2 * f0, 2)] == "2f1"
    assert "+" in rotulos[round(f0 + f1, 2)]


def _uma_frequencia(t, y):
    r = analisar_lomb_scargle(t, y, None, replace(CFG, max_frequencias=1), freq_max=10)
    return r.frequencias


def test_bootstrap_concorda_com_mo99_em_ruido_branco(rng):
    t = tempos_tess(cadencia_min=10)
    y = 1 + 0.005 * np.sin(2 * np.pi * 2.3 * t) + rng.normal(0, 0.003, t.size)
    fr = _uma_frequencia(t, y)
    b = bootstrap_frequencias(t, y, fr, 100, 0.5, 3.0, 1)
    razao = b["sigma_frequencia"][0] / fr[0].sigma_frequencia
    assert 0.5 < razao < 2.0, razao


def test_bootstrap_maior_que_mo99_em_ruido_vermelho(rng):
    """Com ruído correlacionado, o bootstrap em blocos deve dar σ maior que MO99."""
    t = tempos_tess(cadencia_min=10)
    y = 1 + 0.005 * np.sin(2 * np.pi * 2.3 * t) + _ar1(t.size, 0.98, 0.0006, rng)
    fr = _uma_frequencia(t, y)
    b = bootstrap_frequencias(t, y, fr, 100, 0.5, 3.0, 1)
    assert b["tempo_decorrelacao_d"] > 0.05
    assert b["sigma_frequencia"][0] / fr[0].sigma_frequencia > 1.5


def test_surrogates_rejeitam_ruido_vermelho_e_aceitam_sinal(rng):
    t = tempos_tess(cadencia_min=10)
    from argos.detect import grade_frequencias
    from astropy.timeseries import LombScargle
    grade = grade_frequencias(t, CFG)

    def pico(y):
        return LombScargle(t, y, normalization="standard").power(grade, method="fast",
                                                                 assume_regular_frequency=True).max()
    ruido = 1 + _ar1(t.size, 0.95, 0.0005, rng)
    s1 = fap_surrogates(t, ruido, None, [], grade, pico(ruido), 200, 2)
    assert s1["fap"] > 0.01          # o "pico" do ruído vermelho é comum entre surrogates

    sinal = ruido + 0.003 * np.sin(2 * np.pi * 1.7 * t)
    fr = analisar_lomb_scargle(t, sinal, None, CFG).frequencias
    s2 = fap_surrogates(t, sinal, None, fr, grade, pico(sinal), 200, 2)
    assert s2["excedentes"] == 0


def test_efemeride_corrige_quantizacao_do_bls_com_sigma_realista(rng):
    """A efeméride por trânsitos individuais parte de um chute com o viés típico do
    BLS e dá σ_P compatível com o erro real em 20 realizações (dispersão/σ entre 0,5 e 2)."""
    from argos.detect import _trapezio, efemeride_por_transitos
    t = tempos_tess()
    p = 0.94145
    base = np.ones_like(t)
    for n in range(-1, 32):
        base *= _trapezio(t, 0.3 + n * p, 2.0 / 24, 0.01, 0.1)
    erros, sigmas = [], []
    for _ in range(20):
        y = base + rng.normal(0, 0.002, t.size)
        # chute deslocado em 1,8e-4 d, como o viés observado no BLS
        ef = efemeride_por_transitos(t, y, p - 1.8e-4, 0.3, 2.0 / 24, 0.01)
        assert ef["valido"] and ef["n_transitos"] >= 20
        erros.append(ef["periodo"] - p); sigmas.append(ef["sigma_periodo"])
    razao = np.std(erros) / np.mean(sigmas)
    assert 0.5 < razao < 2.0, razao
    assert abs(np.mean(erros)) < 3 * np.mean(sigmas) / np.sqrt(20) + np.std(erros)
