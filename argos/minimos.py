"""Tempos de mínimo e diagrama O−C de eclipsantes.

Para que serve
--------------
O instante de cada eclipse é o produto clássico de uma binária eclipsante: comparando o
observado (O) com o calculado por uma efeméride linear (C = T0 + P·E), a tendência do O−C
mostra se o período está errado (reta), mudando (parábola) ou se há um terceiro corpo (onda).
Décadas de tempos de mínimo de amadores e profissionais são combináveis entre si.

Método (ajuste de molde; não usa Kwee & van Woerden)
----------------------------------------------------
1. A curva é dobrada no período e reduzida a um molde empírico (mediana por fase). O mínimo
   mais fundo define o eclipse primário; a largura vem do próprio molde.
2. Em cada ciclo com o eclipse bem coberto, ajusta-se aos dados  a + b · molde(t − δ):  a e b
   absorvem variações lentas de brilho e de profundidade (manchas), δ é o deslocamento no tempo.
   δ é procurado numa grade e refinado por parábola no mínimo do χ².
3. Os tempos entram num ajuste linear ponderado T = T0 + P·E; os resíduos são o O−C.

Incerteza: a curvatura do χ² dá um erro formal, multiplicado por √χ²_reduzido do ajuste local.
Deeg (2020, Galaxies 9, 1) mostra que o erro do método clássico de Kwee & van Woerden é
otimista; o ajuste de molde sofre menos, mas ruído correlacionado e manchas ainda deslocam
mínimos. Por isso a saída traz também a razão entre a dispersão real do O−C e o erro mediano:
muito acima de 1, os erros individuais não devem ser levados ao pé da letra.

Limites: só se aplica a mínimos ESTREITOS (eclipses). Numa curva senoidal (pulsante, elipsoidal,
rotação) o "mínimo" ocupa meio ciclo e o módulo se recusa a medir. Tempos em BTJD (BJD_TDB −
2457000), a escala do TESS; a conversão para HJD, que o VSX pede, não é feita aqui.
"""

from __future__ import annotations

import numpy as np

N_FASE = 200
LARGURA_MAXIMA_FASE = 0.25        # largura total a um quarto da profundidade; acima disto não é eclipse
SIGNIFICANCIA_MINIMA = 5.0        # profundidade do molde em unidades do seu ruído
COBERTURA_MINIMA = 0.7            # fração dos pontos esperados dentro da janela do eclipse
MIN_PONTOS_ECLIPSE = 8
MIN_MINIMOS = 3
BTJD_PARA_BJD = 2457000.0


def _molde(t: np.ndarray, y: np.ndarray, periodo: float):
    fase = (t / periodo) % 1.0
    idx = np.minimum((fase * N_FASE).astype(int), N_FASE - 1)
    m = np.array([np.median(y[idx == i]) if np.any(idx == i) else np.nan for i in range(N_FASE)])
    if np.isnan(m).any():                       # fases sem dado: interpola circularmente
        ok = ~np.isnan(m)
        if ok.sum() < N_FASE // 2:
            return None
        x = np.arange(N_FASE)
        m = np.interp(x, np.concatenate([x[ok] - N_FASE, x[ok], x[ok] + N_FASE]), np.tile(m[ok], 3))
    return m


def _interp_molde(m: np.ndarray, fase: np.ndarray) -> np.ndarray:
    """Molde em fase arbitrária (interpolação linear circular; centro das caixas em (i + 0,5)/N)."""
    x = (fase % 1.0) * N_FASE - 0.5
    i0 = np.floor(x).astype(int)
    f = x - i0
    return m[i0 % N_FASE] * (1 - f) + m[(i0 + 1) % N_FASE] * f


def _eclipse_no_molde(m: np.ndarray, i_min: int) -> dict:
    base = float(np.median(m))
    prof = base - float(m[i_min])
    ruido = float(1.4826 * np.median(np.abs(np.diff(m)))) / np.sqrt(2) or 1e-12
    corte = base - 0.25 * prof
    esq = dir_ = 0
    while esq < N_FASE // 2 and m[(i_min - esq - 1) % N_FASE] < corte:
        esq += 1
    while dir_ < N_FASE // 2 and m[(i_min + dir_ + 1) % N_FASE] < corte:
        dir_ += 1
    return {"fase": (i_min + 0.5) / N_FASE, "profundidade": float(prof), "significancia": float(prof / ruido),
            "largura_fase": (esq + dir_ + 1) / N_FASE}


def _centro_de_simetria(m: np.ndarray, fase: float, largura_fase: float) -> float:
    """Centro do eclipse NO MOLDE, com precisão melhor que a caixa de fase: a fase em torno da qual
    o molde é mais simétrico (a ideia de Kwee & van Woerden, aplicada ao molde, que tem ruído baixo).
    Sem isto todos os tempos herdariam o arredondamento do centro para o meio de uma caixa
    (até 1/400 do período: 0,6 min num teste com P = 1,3 d)."""
    x = np.linspace(0.0, 1.5 * largura_fase, 60)[1:]
    grade = fase + np.linspace(-1.0, 1.0, 201) / N_FASE
    custo = np.array([np.sum((_interp_molde(m, c + x) - _interp_molde(m, c - x)) ** 2) for c in grade])
    k = int(np.argmin(custo))
    if k in (0, grade.size - 1):
        return fase
    a, b, c = custo[k - 1], custo[k], custo[k + 1]
    den = a - 2 * b + c
    return float(grade[k] - 0.5 * (grade[1] - grade[0]) * (c - a) / den) if den > 0 else float(grade[k])


def _medir(t, y, periodo, m, fase_centro: float, largura_fase: float, tipo: str) -> list[dict]:
    cad = float(np.median(np.diff(t)))
    meia = max(1.5 * largura_fase * periodo, 4 * cad)          # meia-janela em dias: eclipse + ombros
    busca = 0.5 * largura_fase * periodo                        # deslocamento máximo procurado
    n0 = int(np.floor((t.min() - fase_centro * periodo) / periodo))
    n1 = int(np.ceil((t.max() - fase_centro * periodo) / periodo))
    grade = np.linspace(-busca, busca, 201)
    passo = grade[1] - grade[0]
    saida = []
    for n in range(n0, n1 + 1):
        tc = (n + fase_centro) * periodo
        j = np.abs(t - tc) < meia
        nucleo = np.abs(t - tc) < 0.5 * largura_fase * periodo
        if j.sum() < COBERTURA_MINIMA * 2 * meia / cad or nucleo.sum() < MIN_PONTOS_ECLIPSE:
            continue
        tj, yj = t[j], y[j]
        chi2 = np.empty(grade.size)
        for k, d in enumerate(grade):
            g = _interp_molde(m, (tj - d) / periodo)
            A = np.column_stack([np.ones_like(g), g])
            coef, *_ = np.linalg.lstsq(A, yj, rcond=None)
            r = yj - A @ coef
            chi2[k] = r @ r
        k = int(np.argmin(chi2))
        if k < 2 or k > grade.size - 3:
            continue                                            # mínimo na borda: eclipse mal definido neste ciclo
        a, b, c = chi2[k - 1], chi2[k], chi2[k + 1]
        curv = (a - 2 * b + c) / passo**2                       # segunda derivada do χ²
        if curv <= 0:
            continue
        delta = grade[k] - 0.5 * passo * (c - a) / (a - 2 * b + c)
        s2 = b / max(tj.size - 3, 1)                            # variância dos resíduos no melhor ajuste
        saida.append({"epoca": n, "tipo": tipo, "tempo_btjd": float(tc + delta), "erro_d": float(np.sqrt(2 * s2 / curv)),
                      "n_pontos": int(tj.size)})
    return saida


def tempos_de_minimo(t: np.ndarray, fluxo: np.ndarray, periodo: float) -> dict:
    """Tempos de mínimo (primário e, se existir, secundário) e O−C contra a efeméride linear ajustada."""
    t = np.asarray(t, float); y = np.asarray(fluxo, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    ordem = np.argsort(t)
    t, y = t[ordem], y[ordem]
    if not (periodo and periodo > 0) or t.size < 200 or np.ptp(t) < 3 * periodo:
        return {"medido": False, "motivo": "dados insuficientes (menos de três ciclos ou de 200 pontos)"}
    m = _molde(t, y, periodo)
    if m is None:
        return {"medido": False, "motivo": "a curva dobrada tem fases demais sem dado"}
    suave = (np.roll(m, 1) + m + np.roll(m, -1)) / 3.0
    prim = _eclipse_no_molde(m, int(np.argmin(suave)))
    if prim["significancia"] < SIGNIFICANCIA_MINIMA:
        return {"medido": False, "motivo": "o molde da curva não tem um mínimo significativo"}
    if prim["largura_fase"] > LARGURA_MAXIMA_FASE:
        return {"medido": False, "motivo": f"o mínimo ocupa {100 * prim['largura_fase']:.0f}% do ciclo: a curva não tem "
                                           "eclipses estreitos (tempos de mínimo não se aplicam)"}
    prim["fase"] = _centro_de_simetria(m, prim["fase"], prim["largura_fase"])
    minimos = _medir(t, y, periodo, m, prim["fase"], prim["largura_fase"], "primário")
    # secundário: o ponto mais fundo na metade oposta do ciclo, se for significativo e estreito
    i_p = int(round(prim["fase"] * N_FASE - 0.5)) % N_FASE
    oposto = [(i_p + N_FASE // 4 + k) % N_FASE for k in range(N_FASE // 2)]
    i_s = oposto[int(np.argmin(suave[oposto]))]
    sec = _eclipse_no_molde(m, i_s)
    tem_sec = sec["significancia"] >= SIGNIFICANCIA_MINIMA and sec["largura_fase"] <= LARGURA_MAXIMA_FASE
    if tem_sec:
        sec["fase"] = _centro_de_simetria(m, sec["fase"], sec["largura_fase"])
        minimos += _medir(t, y, periodo, m, sec["fase"], sec["largura_fase"], "secundário")
    prims = [x for x in minimos if x["tipo"] == "primário"]
    if len(prims) < MIN_MINIMOS:
        return {"medido": False, "motivo": f"só {len(prims)} eclipse(s) primário(s) bem coberto(s); são precisos {MIN_MINIMOS}"}

    # Época 0 = primeiro primário medido. Contando a partir de t = 0 o T0 seria extrapolado por mais
    # de mil ciclos e herdaria o erro do período (0,9 min num teste em que os tempos erravam 0,05 min).
    e0 = min(x["epoca"] for x in prims)
    for x in minimos:
        x["epoca"] -= e0
    # efeméride linear ponderada com os primários
    E = np.array([x["epoca"] for x in prims], float); T = np.array([x["tempo_btjd"] for x in prims])
    w = 1.0 / np.maximum(np.array([x["erro_d"] for x in prims]), 1e-7) ** 2
    A = np.column_stack([np.ones_like(E), E - E.mean()])
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    coef = cov @ (A.T @ (w * T))
    res = T - A @ coef
    chi2r = float((w * res**2).sum() / max(len(E) - 2, 1))
    cov = cov * max(chi2r, 1.0)                                  # erros inflados quando a dispersão real é maior
    p_fit = float(coef[1]); t0 = float(coef[0] - coef[1] * E.mean())
    for x in minimos:
        desloc = (sec["fase"] - prim["fase"]) % 1.0 if x["tipo"] == "secundário" else 0.0
        if desloc:      # secundário: ciclo contado pela efeméride dos primários (o de mesma janela pode vir antes)
            x["epoca"] = int(round((x["tempo_btjd"] - t0) / p_fit - desloc))
        x["o_c_min"] = float((x["tempo_btjd"] - (t0 + (x["epoca"] + desloc) * p_fit)) * 1440.0)
        x["tempo_bjd"] = x["tempo_btjd"] + BTJD_PARA_BJD
    oc = np.array([x["o_c_min"] for x in prims]); err = np.array([x["erro_d"] for x in prims]) * 1440.0
    saida = {"medido": True, "periodo_entrada_d": float(periodo), "n_primarios": len(prims),
             "n_secundarios": len(minimos) - len(prims),
             "eclipse_primario": prim, "eclipse_secundario": sec if tem_sec else None,
             "efemeride": {"t0_btjd": t0, "t0_bjd": t0 + BTJD_PARA_BJD, "periodo_d": p_fit,
                           "sigma_periodo_d": float(np.sqrt(cov[1, 1])),
                           "sigma_t0_d": float(np.sqrt(cov[0, 0] + cov[1, 1] * E.mean() ** 2))},
             "rms_o_c_min": float(np.sqrt(np.mean(oc**2))), "erro_mediano_min": float(np.median(err)),
             "razao_dispersao_erro": float(np.sqrt(max(chi2r, 0.0))),
             "minimos": sorted(minimos, key=lambda x: x["tempo_btjd"]),
             "escala_de_tempo": "BTJD = BJD_TDB − 2457000 (tempo do TESS); não é HJD"}
    if tem_sec:
        saida["fase_do_secundario"] = float((sec["fase"] - prim["fase"]) % 1.0)
    if saida["razao_dispersao_erro"] > 2.0:
        saida["observacao"] = (f"a dispersão do O−C é {saida['razao_dispersao_erro']:.1f}× o erro dos tempos: há variação "
                               "real (manchas, terceiro corpo, período mudando) ou os erros estão subestimados")
    return saida


def de_resultado(res) -> dict:
    """Tempos de mínimo na curva usada na análise final do pipeline, no período adotado."""
    final = res.final
    if final is None or not final.periodo_adotado:
        return {"medido": False, "motivo": "sem período adotado"}
    series = [res.curvas_pdc[s].series_analise() for s in final.setores]
    t = np.concatenate([x[0] for x in series]); y = np.concatenate([x[1] for x in series])
    return tempos_de_minimo(t, y, final.periodo_adotado)
