"""Tempos de mínimo: recupera a efeméride e um atraso conhecido; recusa curva sem eclipse."""

from __future__ import annotations

import numpy as np

from argos.minimos import tempos_de_minimo

P, T0 = 1.3217, 1800.4321


def _eclipsante(atraso_min=0.0, ciclo_atrasado=None, sec=0.3, ruido=0.0008, dias=54.0, semente=2):
    rng = np.random.default_rng(semente)
    t = np.arange(1800.0, 1800.0 + dias, 2 / 1440.0)
    t = t[(t < 1812.5) | (t > 1814.0)]                          # lacuna, como entre órbitas do TESS
    y = np.ones_like(t)
    for n in range(-1, int(dias / P) + 2):
        d = atraso_min / 1440.0 if n == ciclo_atrasado else 0.0
        y -= 0.20 * np.exp(-0.5 * ((t - (T0 + n * P + d)) / 0.022) ** 2)
        y -= 0.20 * sec * np.exp(-0.5 * ((t - (T0 + (n + 0.5) * P)) / 0.022) ** 2)
    return t, y + rng.normal(0, ruido, t.size)


def test_recupera_periodo_e_t0():
    t, y = _eclipsante()
    r = tempos_de_minimo(t, y, P * (1 + 2e-5))                   # período de entrada ligeiramente errado
    assert r["medido"] and r["n_primarios"] >= 35 and r["n_secundarios"] >= 35
    ef = r["efemeride"]
    assert abs(ef["periodo_d"] - P) < 5 * ef["sigma_periodo_d"] and abs(ef["periodo_d"] - P) < 2e-6
    fase = ((ef["t0_btjd"] - T0) / P + 0.5) % 1.0 - 0.5
    assert abs(fase * P * 1440) < 0.2                            # T0 a menos de 0,2 min
    assert r["rms_o_c_min"] < 0.2 and abs(r["fase_do_secundario"] - 0.5) < 0.01
    assert abs(r["eclipse_primario"]["profundidade"] - 0.20) < 0.02
    sec = np.array([x["o_c_min"] for x in r["minimos"] if x["tipo"] == "secundário"])
    assert np.max(np.abs(sec)) < 1.0                             # secundários na mesma efeméride, meio ciclo depois
    import json
    json.dumps(r)                                                # tudo serializável (sem tipos do numpy)


def test_ve_um_eclipse_atrasado_de_tres_minutos():
    t, y = _eclipsante(atraso_min=3.0, ciclo_atrasado=20)
    r = tempos_de_minimo(t, y, P)
    prim = [x for x in r["minimos"] if x["tipo"] == "primário"]
    oc = np.array([x["o_c_min"] for x in prim])
    k = int(np.argmax(np.abs(oc)))
    assert 2.5 < oc[k] < 3.5 and np.sort(np.abs(oc))[-2] < 0.5   # só aquele ciclo se destaca


def test_recusa_senoide_ruido_e_dados_curtos():
    rng = np.random.default_rng(4)
    t = np.arange(0, 27, 2 / 1440.0)
    sen = tempos_de_minimo(t, 1 + 0.05 * np.sin(2 * np.pi * t / 0.8) + rng.normal(0, 0.001, t.size), 0.8)
    assert not sen["medido"] and "eclipses estreitos" in sen["motivo"]
    assert not tempos_de_minimo(t, 1 + rng.normal(0, 0.001, t.size), 1.7)["medido"]
    te, ye = _eclipsante(dias=3.0)
    assert not tempos_de_minimo(te, ye, P)["medido"]
