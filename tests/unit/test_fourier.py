"""Decomposição de Fourier: recupera amplitudes e fases conhecidas e não inventa o que não mede."""

from __future__ import annotations

import numpy as np

from argos.fourier import DOIS_PI, decompor


def _curva(A, phi, p=0.57, n=6000, ruido=0.002, dias=25.0, semente=1):
    rng = np.random.default_rng(semente)
    t = np.sort(rng.uniform(0, dias, n)) + 1500.0
    w = DOIS_PI / p
    m = sum(a * np.cos(k * w * (t - t.mean()) + f) for k, (a, f) in enumerate(zip(A, phi), start=1))
    return t, 10 ** (-0.4 * (m + rng.normal(0, ruido, n))), p


def test_recupera_razoes_e_fases_conhecidas():
    A, phi = [0.30, 0.12, 0.06], [1.0, 2.5, 0.7]
    t, f, p = _curva(A, phi)
    d = decompor(t, f, p)
    assert d["medido"] and d["n_harmonicos_significativos"] >= 3
    assert abs(d["R21"] - 0.4) < 5 * d["sigma_R21"] and abs(d["R21"] - 0.4) < 0.01
    assert abs(d["R31"] - 0.2) < 0.01
    esperado21 = (2.5 - 2 * 1.0) % DOIS_PI
    esperado31 = (0.7 - 3 * 1.0) % DOIS_PI
    dif = lambda a, b: abs((a - b + np.pi) % DOIS_PI - np.pi)   # noqa: E731 — diferença angular
    assert dif(d["phi21"], esperado21) < 0.02 and dif(d["phi31"], esperado31) < 0.05
    assert abs(d["harmonicos"][0]["amplitude_mag"] - 0.30) < 0.002


def test_senoide_pura_nao_ganha_harmonicos():
    t, f, p = _curva([0.05], [0.3], ruido=0.003)
    d = decompor(t, f, p)
    assert d["medido"] and d["harmonicos"][0]["significativo"]
    assert d["R21"] is None and d["phi21"] is None and "senoide" in d["observacao"]


def test_so_ruido_nao_vira_medida():
    rng = np.random.default_rng(3)
    t = np.sort(rng.uniform(0, 25, 4000))
    d = decompor(t, 1 + rng.normal(0, 0.002, t.size), 1.37)
    assert d["medido"] and d["n_harmonicos_significativos"] == 0 and d["R21"] is None


def test_recusa_casos_sem_base():
    t, f, p = _curva([0.1], [0.0])
    assert not decompor(t, f, 20.0)["medido"]            # menos de dois ciclos em 25 dias
    assert not decompor(t[:20], f[:20], p)["medido"]     # poucos pontos
    assert not decompor(t, f, 0.0)["medido"]
