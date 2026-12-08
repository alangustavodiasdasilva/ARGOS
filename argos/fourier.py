"""Decomposição de Fourier da curva de luz no período adotado: a FORMA do sinal.

Para que serve
--------------
Período e amplitude não dizem que tipo de variável é. A forma da curva diz muito: uma RR Lyrae
do tipo ab sobe rápido e desce devagar (harmônicos fortes); uma do tipo c e uma binária de
contato são quase senoidais. A medida padrão dessa forma são as razões de amplitude e as
diferenças de fase entre os harmônicos (Simon & Lee 1981, ApJ 248, 291).

Modelo (ajuste linear por mínimos quadrados, em magnitudes):

    m(t) = A0 + Σ_k A_k · cos(k·ω·t + φ_k),   ω = 2π/P,   k = 1..N

    R_k1 = A_k / A_1          φ_k1 = φ_k − k·φ_1   (reduzido a [0, 2π))

Convenções e limites — declarados porque mudam os números:
- série em COSSENOS e em MAGNITUDES (m = −2,5·log10 do fluxo relativo). Em senos, φ21 difere
  de π/2 e φ31 de π; comparar com tabelas da literatura exige a mesma convenção;
- a banda é a do TESS (600–1000 nm). Calibrações publicadas em V ou I NÃO valem direto;
- luz de vizinhas na abertura reduz todas as amplitudes pelo mesmo fator: as razões R_k1 e as
  fases não mudam, mas A_1 em si fica subestimada;
- a incerteza vem da covariância do ajuste com a variância dos resíduos. Com ruído
  correlacionado (o normal no TESS) ela é otimista; por isso um harmônico só é considerado
  medido se A_k ≥ `SIGNIFICANCIA_MINIMA`·σ. Abaixo disso a fase não tem significado e os
  parâmetros que dependem dele saem como None, não como um número sem sentido.

Este módulo só mede. Não classifica.
"""

from __future__ import annotations

import numpy as np

N_HARMONICOS = 4
SIGNIFICANCIA_MINIMA = 4.0
DOIS_PI = 2.0 * np.pi


def decompor(t: np.ndarray, fluxo: np.ndarray, periodo: float, n_harmonicos: int = N_HARMONICOS) -> dict:
    """Ajusta a série de Fourier no período dado. `fluxo` é relativo (mediana ≈ 1), positivo."""
    t = np.asarray(t, float); f = np.asarray(fluxo, float)
    ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    n_par = 1 + 2 * n_harmonicos
    if not (periodo and np.isfinite(periodo) and periodo > 0) or t.size < 5 * n_par:
        return {"medido": False, "motivo": "pontos insuficientes ou período inválido"}
    if np.ptp(t) < 2.0 * periodo:
        return {"medido": False, "motivo": "menos de dois ciclos observados: a forma da curva não fica definida"}
    m = -2.5 * np.log10(f)
    w = DOIS_PI / periodo
    tc = t - t.mean()
    X = np.column_stack([np.ones_like(tc)] + [g(k * w * tc) for k in range(1, n_harmonicos + 1) for g in (np.cos, np.sin)])
    coef, *_ = np.linalg.lstsq(X, m, rcond=None)
    res = m - X @ coef
    var = float(res @ res) / (t.size - n_par)
    cov = var * np.linalg.inv(X.T @ X)

    harm = []
    for k in range(1, n_harmonicos + 1):
        i = 2 * k - 1
        a, b = coef[i], coef[i + 1]                     # a·cos + b·sin = A·cos(kωt + φ), φ = atan2(−b, a)
        A = float(np.hypot(a, b))
        saa, sbb, sab = cov[i, i], cov[i + 1, i + 1], cov[i, i + 1]
        sA = float(np.sqrt(max((a * a * saa + b * b * sbb + 2 * a * b * sab) / (A * A), 0.0))) if A > 0 else float("inf")
        sphi = float(np.sqrt(max((b * b * saa + a * a * sbb - 2 * a * b * sab) / (A ** 4), 0.0))) if A > 0 else float("inf")
        harm.append({"k": k, "amplitude_mag": A, "sigma_amplitude_mag": sA, "fase_rad": float(np.arctan2(-b, a) % DOIS_PI),
                     "sigma_fase_rad": sphi, "significativo": bool(A >= SIGNIFICANCIA_MINIMA * sA)})

    h1 = harm[0]
    saida = {"medido": True, "periodo_d": float(periodo), "n_pontos": int(t.size), "n_ciclos": float(np.ptp(t) / periodo),
             "convencao": "cossenos, em magnitudes, banda do TESS", "residuo_mag": float(np.sqrt(var)),
             "harmonicos": harm, "n_harmonicos_significativos": int(sum(h["significativo"] for h in harm))}
    for k in (2, 3):
        hk = harm[k - 1] if n_harmonicos >= k else None
        r = phi = sr = sphi = None
        if hk is not None and h1["significativo"] and hk["significativo"]:
            r = hk["amplitude_mag"] / h1["amplitude_mag"]
            sr = r * float(np.hypot(hk["sigma_amplitude_mag"] / hk["amplitude_mag"], h1["sigma_amplitude_mag"] / h1["amplitude_mag"]))
            phi = float((hk["fase_rad"] - k * h1["fase_rad"]) % DOIS_PI)
            sphi = float(np.hypot(hk["sigma_fase_rad"], k * h1["sigma_fase_rad"]))
        saida.update({f"R{k}1": r, f"sigma_R{k}1": sr, f"phi{k}1": phi, f"sigma_phi{k}1": sphi})
    if not h1["significativo"]:
        saida["observacao"] = "o harmônico fundamental não é significativo neste período"
        if n_harmonicos >= 2 and harm[1]["significativo"]:
            # Fato de forma, não classificação: potência só nos harmônicos pares = a curva se repete
            # a cada meio período (caso real: CM Dra, eclipses primário e secundário quase iguais).
            saida["observacao"] += ("; o 2º harmônico é: a curva tem dois mínimos quase iguais por ciclo "
                                    "(as razões em relação ao fundamental não ficam definidas)")
    elif saida["R21"] is None:
        saida["observacao"] = ("só o harmônico fundamental é significativo: curva compatível com uma senoide "
                               "(R21 e φ21 não ficam definidos)")
    return saida


def de_resultado(res) -> dict:
    """Decompõe a curva usada na análise final do pipeline (`ResultadoAlvo`), no período adotado."""
    final = res.final
    if final is None or not final.periodo_adotado:
        return {"medido": False, "motivo": "sem período adotado"}
    series = [res.curvas_pdc[s].series_analise() for s in final.setores]
    t = np.concatenate([x[0] for x in series]); y = np.concatenate([x[1] for x in series])
    return decompor(t, y, final.periodo_adotado)
