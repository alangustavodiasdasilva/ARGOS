"""Vizinhança no Gaia DR4: que outras estrelas caem na abertura do TESS e quais
delas PODERIAM, fisicamente, ser a origem do sinal?

Fundamento
----------
Um pixel do TESS cobre 21"; a abertura fotométrica soma alguns pixels. Toda
estrela dentro dela contribui para o fluxo medido. Se uma vizinha de fluxo F_v
varia com amplitude relativa a_v (pico a pico), o que aparece na curva somada é

    a_obs = a_v · F_v / F_total          →          a_v = a_obs · F_total / F_v

Nenhuma estrela pode variar mais que 100% do próprio fluxo (a_v ≤ 1; um eclipse
total é o limite). Logo, uma vizinha só é uma origem POSSÍVEL do sinal se

    F_v / F_total ≥ a_obs.

Vizinhas mais fracas que isso são excluídas por conservação de fluxo — sem
precisar de análise de pixels. É o argumento clássico de diluição usado na
validação de trânsitos (ex.: Morton 2012; Giacalone et al. 2021).

Aproximações (todas no sentido de NÃO excluir vizinhas indevidamente, exceto a 3):
1. Fluxos na banda G do Gaia, não na banda do TESS (vizinhas vermelhas são um
   pouco mais brilhantes no TESS do que o G sugere: margem de segurança abaixo).
2. Toda vizinha dentro do raio conta com 100% do seu fluxo na abertura (na
   realidade a PSF deixa parte de fora): superestima a capacidade das vizinhas.
3. Estrelas não resolvidas pelo Gaia (separação ≲ 0,5") ou mais fracas que
   G ≈ 20,7 não aparecem. RUWE alto é registrado como indício de companheira.
"""

from __future__ import annotations

import numpy as np

from argos.config import Config

ANOS_TIC_ATE_GAIA_DR4 = 17.5
PIXEL_TESS_ARCSEC = 21.0
# Margem para a diferença entre a banda G e a banda do TESS: uma vizinha é tratada
# como até 2,5× (1 mag) mais brilhante no TESS do que no G antes de ser excluída.
MARGEM_BANDA = 2.5


def consultar_vizinhas(ra: float, dec: float, pm_mas_ano: float | None, tmag: float | None, cfg: Config,
                       raio_arcsec: float | None = None) -> dict:
    """Fontes do Gaia DR4 em torno do alvo, com separação medida a partir do próprio alvo no Gaia."""
    from astroquery.gaia import Gaia

    raio_abertura = cfg.catalogos.raio_vizinhanca_arcsec
    raio = raio_arcsec or 1.5 * raio_abertura
    pm = pm_mas_ano if pm_mas_ano and np.isfinite(pm_mas_ano) else 0.0
    desloc = pm * 1e-3 * ANOS_TIC_ATE_GAIA_DR4
    sql = ("SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, phot_variable_flag, ruwe, pmra, pmdec "
           f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
           f"CIRCLE('ICRS', {ra}, {dec}, {(raio + desloc) / 3600.0}))")
    # Assíncrono: o modo síncrono corta em 2000 linhas, e em campos densos (LMC, plano da Galáxia)
    # isso devolvia um subconjunto arbitrário das fontes (alvo às vezes "não identificado").
    job = Gaia.launch_job_async(sql)
    t = job.get_results()

    def num(v):
        return None if np.ma.is_masked(v) or not np.isfinite(float(v)) else float(v)

    fontes = []
    cosd = np.cos(np.radians(dec))
    for l in t:
        g = num(l["phot_g_mean_mag"])
        if g is None:
            continue
        r, d = float(l["ra"]), float(l["dec"])
        fontes.append({"source_id": str(l["source_id"]), "ra": r, "dec": d, "g_mag": g, "bp_rp": num(l["bp_rp"]),
                       "ruwe": num(l["ruwe"]), "pmra": num(l["pmra"]), "pmdec": num(l["pmdec"]),
                       "variavel": None if np.ma.is_masked(l["phot_variable_flag"]) else str(l["phot_variable_flag"]).strip(),
                       "_sep_tic": float(np.hypot((r - ra) * cosd, d - dec) * 3600.0)})
    if not fontes:
        return {"alvo": None, "vizinhas": [], "raio_abertura_arcsec": raio_abertura, "n_consultadas": 0}

    # Alvo: fonte de brilho compatível com o Tmag mais próxima da posição esperada
    # (o TIC está na época 2000; o Gaia DR4, em 2017,5: admite o deslocamento por movimento próprio).
    tol = cfg.confirmacao.tolerancia_mag
    limite = cfg.confirmacao.raio_gaia_arcsec + desloc
    cand = [f for f in fontes if f["_sep_tic"] <= limite and (tmag is None or abs(f["g_mag"] - tmag - 0.5) < tol)]
    if not cand:
        return {"alvo": None, "vizinhas": [], "raio_abertura_arcsec": raio_abertura, "n_consultadas": len(fontes),
                "motivo": f"nenhuma fonte Gaia DR4 de brilho compatível a menos de {limite:.1f}\" da posição do TIC"}
    alvo = min(cand, key=lambda f: f["_sep_tic"])
    cos_a = np.cos(np.radians(alvo["dec"]))
    vizinhas = []
    for f in fontes:
        if f is alvo:
            continue
        dx = (f["ra"] - alvo["ra"]) * cos_a * 3600.0      # leste positivo
        dy = (f["dec"] - alvo["dec"]) * 3600.0
        sep = float(np.hypot(dx, dy))
        if sep <= raio:
            vizinhas.append({**{k: v for k, v in f.items() if not k.startswith("_")}, "sep_arcsec": sep,
                             "delta_g": f["g_mag"] - alvo["g_mag"]})
    vizinhas.sort(key=lambda v: v["sep_arcsec"])
    return {"alvo": {k: v for k, v in alvo.items() if not k.startswith("_")}, "vizinhas": vizinhas,
            "raio_abertura_arcsec": raio_abertura, "raio_consulta_arcsec": raio, "n_consultadas": len(fontes)}


def avaliar_origem(viz: dict, pico_a_pico: float | None) -> dict:
    """Aplica o critério de conservação de fluxo. `pico_a_pico` é a variação total observada
    (fração do fluxo), medida na curva dobrada: para eclipses, é a profundidade. Não se usa a
    amplitude do ajuste senoidal, que subestima sinais estreitos (caso observado: CM Dra)."""
    if viz.get("alvo") is None:
        return {**viz, "avaliado": False}
    raio = viz["raio_abertura_arcsec"]
    dentro = [v for v in viz["vizinhas"] if v["sep_arcsec"] <= raio]
    f_alvo = 1.0
    for v in viz["vizinhas"]:
        v["fluxo_rel_alvo"] = float(10 ** (-0.4 * v["delta_g"]))
        v["na_abertura"] = v["sep_arcsec"] <= raio
        v["no_pixel"] = v["sep_arcsec"] <= PIXEL_TESS_ARCSEC
    f_total = f_alvo + sum(v["fluxo_rel_alvo"] for v in dentro)
    res = {**viz, "avaliado": True, "n_na_abertura": len(dentro),
           "n_no_pixel": sum(v["no_pixel"] for v in viz["vizinhas"]),
           "fracao_fluxo_alvo": f_alvo / f_total, "amplitude_pico_a_pico": None, "capazes": 0}
    if pico_a_pico is None or pico_a_pico <= 0:
        for v in viz["vizinhas"]:
            v["capaz"] = None
        return res
    a_obs = float(pico_a_pico)
    res["amplitude_pico_a_pico"] = a_obs
    res["amplitude_intrinseca_alvo"] = a_obs * f_total / f_alvo     # se o sinal for do alvo, corrigido da diluição
    for v in viz["vizinhas"]:
        if not v["na_abertura"]:
            v["capaz"] = False
            v["amplitude_necessaria"] = None
            continue
        necessaria = a_obs * f_total / v["fluxo_rel_alvo"]
        v["amplitude_necessaria"] = float(necessaria)
        v["capaz"] = bool(necessaria <= 1.0 * MARGEM_BANDA)
    res["capazes"] = sum(1 for v in dentro if v["capaz"])
    return res


def resumo_texto(av: dict) -> tuple[str, str]:
    """(nível, frase) para virar indicador."""
    if not av.get("avaliado"):
        return "medio", "Vizinhança não avaliada: " + av.get("motivo", "alvo não identificado no Gaia DR4")
    n, cap, frac = av["n_na_abertura"], av["capazes"], av["fracao_fluxo_alvo"]
    base = (f"{n} fonte(s) do Gaia DR4 a menos de {av['raio_abertura_arcsec']:.0f}\" "
            f"({av['n_no_pixel']} no mesmo pixel de 21\"); o alvo responde por {100 * frac:.1f}% da luz")
    if av["amplitude_pico_a_pico"] is None:
        return "informativo", base
    if cap == 0:
        return "informativo", (base + ". Nenhuma vizinha é brilhante o bastante para produzir o sinal "
                                      f"({100 * av['amplitude_pico_a_pico']:.3g}% pico a pico): por conservação de fluxo, "
                                      "o sinal vem do alvo ou de uma companheira não resolvida pelo Gaia")
    return "medio", (base + f". {cap} vizinha(s) poderia(m) produzir o sinal sozinha(s): "
                            "a origem só se decide com análise de pixels")
