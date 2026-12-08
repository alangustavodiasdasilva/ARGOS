"""Ficha física de uma estrela, só com catálogos públicos: que estrela é esta?

O ARGOS mede período e amplitude. Esta ficha junta o que outros levantamentos já mediram da
mesma estrela, para que quem lê o resultado saiba de que objeto se trata:

- distância e brilho intrínseco (paralaxe do Gaia DR4; distância de Bailer-Jones et al. 2021);
- temperatura, gravidade, raio, luminosidade, massa e idade (Gaia DR4 `ap_xp` e `ap_rvs`; TIC v8);
- poeira no caminho da luz (extinção por estrela do Gaia; mapa SFD como limite superior);
- movimento (movimento próprio, velocidade radial, velocidade tangencial);
- indícios de que é um sistema binário (soluções de estrela não única do Gaia, RUWE);
- emissão em raios X (ROSAT 2RXS em todo o céu; eROSITA DR1 em metade dele).

Nomes de tabelas e colunas: todos conferidos com consultas reais em 2026-12-07 (ver
docs/ficha_fontes.md). Onde o nome de coluna pode variar, a tabela é lida inteira e o campo
só é usado se existir.

Regras deste módulo
-------------------
1. Identificação antes de tudo. Um cone simples na posição do TIC pega a estrela errada quando
   o alvo se move depressa (CM Dra: a fonte a 2" da posição J2000 é outra, de G = 20) e quando
   o Gaia DR4 deixa o movimento próprio vazio no `gaia_source` (TIC 388368479: astrometria em
   `nss_acceleration_astro`). Aqui cada fonte do cone é levada de volta à época 2000 com o
   próprio movimento próprio e a escolhida é a mais próxima cujo brilho é compatível.
2. Falha de acesso nunca vira "não tem": cada bloco diz se veio, se não existe ou se falhou.
3. Massa, raio e idade supõem estrela isolada. Havendo indício de binária, a ficha avisa.
4. Os intervalos do Gaia são erro formal. A incerteza honesta é a dispersão entre as fontes
   independentes, que a ficha mostra lado a lado.
5. Nada aqui classifica o tipo de variável.
"""

from __future__ import annotations

import math
from datetime import datetime, timezone

import numpy as np

from argos.config import Config
from argos.logs import obter_logger

log = obter_logger("ficha")

EPOCA_GAIA_DR4 = 2017.5
RAIO_CONE_ARCSEC = 60.0            # cobre 1,6"/ano × 17,5 anos (CM Dra) com folga
SEP_MAXIMA_J2000_ARCSEC = 3.0      # depois de levar a fonte de volta à época 2000
TOLERANCIA_MAG = 1.5               # |G − Tmag − 0,5|: evita casar com vizinha fraca
PARALAXE_SNR_MINIMO = 5.0          # abaixo disto 1000/ϖ é enviesado: usa-se só Bailer-Jones
K_VTAN = 4.74047                   # km/s por (mas/ano)/mas
TEFF_SOL = 5772.0
PC_EM_CM = 3.0857e18
RUWE_LIMIAR = 1.4                  # limiar usual; sozinho não basta (CM Dra: 1,42 no DR3, 1,03 no DR4)
URL_IRSA_DUST = "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust"
TAB_2RXS = "J/A+A/588/A103/cat2rxs"
TAB_APASS, RAIO_APASS_ARCSEC = "II/336/apass9", 5.0
TAB_ERASS1 = "J/A+A/682/A34/erass1-m"
RAIO_ROSAT_ARCSEC = 40.0           # incerteza de posição do ROSAT: 10 a 30"
RAIO_EROSITA_ARCSEC = 10.0
EPOCA_ROSAT, EPOCA_EROSITA = 1990.8, 2020.2
BITS_NSS = {1: "astrométrica", 2: "espectroscópica", 4: "eclipsante"}

COLUNAS_FONTE = ("source_id, ra, dec, pmra, pmdec, parallax, parallax_error, parallax_over_error, phot_g_mean_mag, "
                 "phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe, radial_velocity, radial_velocity_error, "
                 "radial_velocity_origin, rv_nb_transits, rv_assumed_sb2, fraction_double_lined, astrometry_origin, "
                 "teff, logg, mh, ag, ebpminrp, distance_gspphot")


# ---------------------------------------------------------------------------
# Contas (sem rede)
# ---------------------------------------------------------------------------

def _f(v) -> float | None:
    """Número finito ou None (valores mascarados, NaN e textos vazios viram None)."""
    try:
        if v is None or np.ma.is_masked(v):
            return None
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def para_epoca_2000(ra: float, dec: float, pmra: float | None, pmdec: float | None, epoca: float = EPOCA_GAIA_DR4):
    """Posição da fonte na época 2000 (movimento próprio vazio conta como zero)."""
    anos = epoca - 2000.0
    d = dec - ((pmdec or 0.0) / 3.6e6) * anos
    r = ra - ((pmra or 0.0) / 3.6e6) * anos / max(math.cos(math.radians(dec)), 1e-6)
    return r, d


def sep_arcsec(ra1, dec1, ra2, dec2) -> float:
    dra = (ra1 - ra2 + 180.0) % 360.0 - 180.0
    return float(math.hypot(dra * math.cos(math.radians(0.5 * (dec1 + dec2))), dec1 - dec2) * 3600.0)


def escolher_fonte(fontes: list[dict], ra: float, dec: float, tmag: float | None) -> tuple[dict | None, str]:
    """A fonte do cone que, levada à época 2000, cai na posição do TIC e tem brilho compatível."""
    cand = []
    for f in fontes:
        r0, d0 = para_epoca_2000(f["ra"], f["dec"], f.get("pmra"), f.get("pmdec"))
        g = f.get("phot_g_mean_mag")
        compat = tmag is None or g is None or abs(g - tmag - 0.5) < TOLERANCIA_MAG
        cand.append((sep_arcsec(r0, d0, ra, dec), compat, f))
    bons = sorted((c for c in cand if c[1] and c[0] <= SEP_MAXIMA_J2000_ARCSEC), key=lambda c: c[0])
    if not bons:
        perto = min(cand, key=lambda c: c[0]) if cand else None
        det = (f"; a fonte mais próxima fica a {perto[0]:.1f}\" e tem G = {perto[2].get('phot_g_mean_mag')}" if perto else "")
        return None, (f"nenhuma fonte do Gaia DR4 a menos de {SEP_MAXIMA_J2000_ARCSEC:g}\" da posição do TIC (na época "
                      f"2000) com brilho compatível{det}")
    sep, _, f = bons[0]
    return {**f, "sep_j2000_arcsec": sep, "n_fontes_no_cone": len(fontes)}, ""


def distancia(paralaxe: float | None, erro: float | None, bailer_jones: dict | None, gspphot: float | None) -> dict:
    """Distâncias disponíveis e qual é a adotada (Bailer-Jones quando existe; senão 1000/ϖ com S/N ≥ 5)."""
    d = {"paralaxe_mas": paralaxe, "erro_paralaxe_mas": erro, "bailer_jones": bailer_jones, "gspphot_pc": gspphot,
         "inverso_paralaxe_pc": None, "adotada_pc": None, "origem": None}
    snr = paralaxe / erro if paralaxe and erro and erro > 0 else None
    d["paralaxe_sobre_erro"] = snr
    if paralaxe and paralaxe > 0 and snr is not None and snr >= PARALAXE_SNR_MINIMO:
        d["inverso_paralaxe_pc"] = 1000.0 / paralaxe
    if bailer_jones and bailer_jones.get("r_med_geo"):
        d["adotada_pc"], d["origem"] = bailer_jones["r_med_geo"], "Bailer-Jones et al. 2021 (geométrica, Gaia EDR3)"
    elif d["inverso_paralaxe_pc"]:
        d["adotada_pc"], d["origem"] = d["inverso_paralaxe_pc"], "1000/paralaxe (Gaia DR4)"
    else:
        d["observacao"] = ("sem distância confiável: paralaxe ausente ou com erro relativo alto "
                           f"(paralaxe/erro < {PARALAXE_SNR_MINIMO:g})")
    return d


def magnitude_absoluta(g: float | None, dist_pc: float | None, ag: float | None) -> dict:
    if g is None or not dist_pc:
        return {"M_G": None}
    m = g - 5.0 * math.log10(dist_pc) + 5.0 - (ag or 0.0)
    return {"M_G": m, "extincao_usada_mag": ag,
            "observacao": None if ag is not None else "sem correção de extinção: a estrela pode ser mais brilhante que isto"}


def cinematica(pmra, pmdec, paralaxe, vr) -> dict:
    if pmra is None or pmdec is None:
        return {"mov_proprio_mas_ano": None}
    mu = math.hypot(pmra, pmdec)
    d = {"pmra_mas_ano": pmra, "pmdec_mas_ano": pmdec, "mov_proprio_mas_ano": mu, "v_radial_km_s": vr,
         "v_tangencial_km_s": None, "v_espacial_km_s": None}
    if paralaxe and paralaxe > 0:
        d["v_tangencial_km_s"] = K_VTAN * mu / paralaxe
        if vr is not None:
            d["v_espacial_km_s"] = math.hypot(d["v_tangencial_km_s"], vr)
    return d


def classe_por_logg(logg: float | None) -> str | None:
    """Separação grosseira e convencional; não substitui a posição no diagrama HR."""
    if logg is None:
        return None
    return "anã (sequência principal)" if logg >= 4.1 else "subgigante" if logg >= 3.5 else "gigante"


def dispersao(valores: dict[str, float | None]) -> dict:
    """Mesma grandeza em fontes independentes: a faixa entre elas é a incerteza honesta."""
    v = {k: x for k, x in valores.items() if x is not None}
    if not v:
        return {"valores": {}, "n": 0}
    xs = list(v.values())
    return {"valores": v, "n": len(xs), "minimo": min(xs), "maximo": max(xs), "mediana": float(np.median(xs))}


def indicios_binaria(fonte: dict, flags: dict | None, orbita: dict | None, aceleracao: dict | None) -> list[str]:
    s = []
    nss = int(flags["non_single_star"]) if flags and _f(flags.get("non_single_star")) is not None else 0
    tipos = [nome for bit, nome in BITS_NSS.items() if nss & bit]
    if tipos:
        s.append("o Gaia DR4 marca a estrela como não única: " + ", ".join(tipos))
    if orbita:
        p = _f(orbita.get("period"))
        s.append("o Gaia DR4 tem solução orbital" + (f" com período de {p:.5f} d" if p else "")
                 + (f" ({orbita.get('solution_type')})" if orbita.get("solution_type") else ""))
    if aceleracao:
        s.append("o Gaia DR4 mede aceleração no movimento próprio (companheira de período longo)")
    ruwe = _f(fonte.get("ruwe")) or _f((aceleracao or {}).get("ruwe"))
    if ruwe is not None and ruwe > RUWE_LIMIAR:
        s.append(f"RUWE = {ruwe:.2f} (> {RUWE_LIMIAR:g}: o ajuste de estrela única é ruim)")
    if str(fonte.get("rv_assumed_sb2")).strip().lower() in ("true", "1"):
        s.append("a velocidade radial foi medida supondo espectro de duas estrelas")
    fdl = _f(fonte.get("fraction_double_lined"))
    if fdl is not None and fdl > 0.5:
        s.append(f"{100 * fdl:.0f}% dos espectros mostram linhas duplas")
    return s


def luminosidade_x(fluxo_erg_cm2_s: float | None, dist_pc: float | None, lum_bol_lsun: float | None) -> dict:
    if not fluxo_erg_cm2_s or not dist_pc:
        return {"L_X_erg_s": None}
    lx = 4.0 * math.pi * (dist_pc * PC_EM_CM) ** 2 * fluxo_erg_cm2_s
    d = {"L_X_erg_s": lx, "log_LX_Lbol": None}
    if lum_bol_lsun:
        d["log_LX_Lbol"] = math.log10(lx / (lum_bol_lsun * 3.828e33))
    return d


# Relações período-luminosidade usadas SÓ como teste de consistência com a distância do Gaia.
# (nome, faixa de período em dias, banda, função do período -> magnitude absoluta prevista, referência, ressalva)
TOLERANCIA_PL_MAG = 0.5     # convenção do ARGOS para dizer "compatível"; não é o espalhamento publicado
RELACOES_PL = (
    ("delta Scuti (modo fundamental)", (0.02, 0.30), "V", lambda p: -2.94 * math.log10(p) - 1.34,
     "Ziaali et al. 2019, MNRAS 486, 4348",
     "o pico dominante nem sempre é o modo fundamental: há uma segunda crista em metade do período"),
    ("RR Lyrae", (0.20, 1.00), "V", lambda p: 0.66,
     "Muraveva et al. 2018, MNRAS 481, 1195 (valor em [Fe/H] = -1,5)",
     "a magnitude depende da metalicidade, e essa dependência não foi aplicada aqui"),
    ("Cefeida clássica (modo fundamental)", (1.0, 100.0), "W", lambda p: -2.701 - 3.320 * math.log10(p),
     "Ripepi et al. 2019, A&A 625, A14 (Wesenheit W = G - 1,90 (BP - RP))",
     "vale para Cefeidas clássicas da Via Láctea no modo fundamental"),
)


def periodo_luminosidade(periodo_d: float | None, dist_pc: float | None, g: float | None, bp_rp: float | None,
                         v_mag: float | None, av: float | None) -> list[dict]:
    """Para cada classe de pulsante cujo intervalo de períodos contém P: que brilho a estrela DEVERIA
    ter se fosse dessa classe, e que brilho tem à distância do Gaia. Não classifica: só diz o que é
    incompatível. Uma estrela pode ser compatível com uma relação por acaso."""
    if not periodo_d or not dist_pc:
        return []
    mod = 5.0 * math.log10(dist_pc) - 5.0
    saida = []
    for nome, (pmin, pmax), banda, previsto, ref, ressalva in RELACOES_PL:
        if not pmin <= periodo_d <= pmax:
            continue
        item = {"classe": nome, "banda": banda, "previsto_mag": previsto(periodo_d), "referencia": ref, "ressalva": ressalva,
                "observado_mag": None, "residuo_mag": None, "compativel": None}
        if banda == "W" and g is not None and bp_rp is not None:
            item["observado_mag"] = g - 1.90 * bp_rp - mod           # livre de avermelhamento por construção
        elif banda == "V" and v_mag is not None:
            item["observado_mag"] = v_mag - mod - (av or 0.0)
            if av is None:
                item["ressalva"] += "; sem correção de extinção"
        else:
            item["motivo"] = "sem magnitude V desta estrela" if banda == "V" else "sem cor Gaia"
        if item["observado_mag"] is not None:
            item["residuo_mag"] = item["observado_mag"] - item["previsto_mag"]
            item["compativel"] = bool(abs(item["residuo_mag"]) <= TOLERANCIA_PL_MAG)
        saida.append(item)
    return saida


# ---------------------------------------------------------------------------
# Consultas
# ---------------------------------------------------------------------------

def _linhas(tabela) -> list[dict]:
    saida = []
    for l in tabela:
        d = {}
        for c in tabela.colnames:
            v = l[c]
            if np.ma.is_masked(v):
                d[c.lower()] = None
            elif c.lower().endswith("source_id"):
                d[c.lower()] = str(v)                    # inteiro de 19 dígitos: nunca passar por float
            elif isinstance(v, (bytes, str, np.str_)):
                d[c.lower()] = (v.decode() if isinstance(v, bytes) else str(v)).strip() or None
            elif isinstance(v, (bool, np.bool_)):
                d[c.lower()] = bool(v)
            else:
                d[c.lower()] = _f(v)
        saida.append(d)
    return saida


def _gaia(sql: str, assincrona: bool = False) -> list[dict]:
    from astroquery.gaia import Gaia

    job = Gaia.launch_job_async(sql) if assincrona else Gaia.launch_job(sql)
    return _linhas(job.get_results())


def _bloco(nome: str, obter, erros: dict):
    """Executa uma consulta; devolve o resultado, ou None registrando a falha (nunca 'não tem')."""
    try:
        return obter()
    except Exception as e:  # noqa: BLE001
        erros[nome] = f"{type(e).__name__}: {str(e)[:160]}"
        log.warning(f"ficha: {nome} falhou: {erros[nome]}")
        return None


def _uma(tabela: str, source_id: str, chave: str = "source_id", colunas: str = "*") -> dict | None:
    r = _gaia(f"SELECT TOP 1 {colunas} FROM {tabela} WHERE {chave} = {int(source_id)}")
    return r[0] if r else None


COLUNAS_ORBITA = "solution_type, period, eccentricity, semi_amplitude_primary, semi_amplitude_secondary, mass_ratio, significance"


def _orbita(source_id: str) -> dict | None:
    """`SELECT *` nesta tabela devolve um campo de texto que o leitor de VOTable recusa
    ("Invalid size specifier '50x'", visto em 2026-12-07): pedem-se só as colunas usadas."""
    try:
        return _uma("gaiadr4.nss_two_body_orbit", source_id, colunas=COLUNAS_ORBITA + ", period_error")
    except Exception:  # noqa: BLE001 — se for a coluna de erro que não existe, tenta sem ela; outra falha sobe na 2ª
        return _uma("gaiadr4.nss_two_body_orbit", source_id, colunas=COLUNAS_ORBITA)


def poeira_sfd(ra: float, dec: float) -> dict | None:
    """E(B−V) da coluna TOTAL de poeira na direção (mapa 2D SFD, recalibração de S&F 2011)."""
    import re

    import requests

    r = requests.get(URL_IRSA_DUST, params={"locstr": f"{ra} {dec} equ j2000"}, timeout=60)
    r.raise_for_status()
    m = re.search(r"<meanValueSandF>\s*([-\d.eE+]+)", r.text)
    s = re.search(r"<meanValueSFD>\s*([-\d.eE+]+)", r.text)
    if not m and not s:
        return None
    return {"ebv_sf2011": float(m.group(1)) if m else None, "ebv_sfd1998": float(s.group(1)) if s else None}


def _vizier(tabela: str, ra: float, dec: float, raio_arcsec: float, cfg: Config) -> list[dict]:
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.vizier import Vizier

    ultimo = None
    for servidor in cfg.catalogos.servidores_vizier:
        try:
            v = Vizier(columns=["**", "+_r"], row_limit=20, vizier_server=servidor, timeout=60)
            res = v.query_region(SkyCoord(ra * u.deg, dec * u.deg), radius=raio_arcsec * u.arcsec, catalog=tabela)
            return _linhas(res[0]) if len(res) else []
        except Exception as e:  # noqa: BLE001 — tenta o próximo espelho
            ultimo = e
    raise ultimo if ultimo else RuntimeError("nenhum servidor VizieR configurado")


def raios_x(ra: float, dec: float, pmra, pmdec, dist_pc, lum_bol, cfg: Config, erros: dict) -> dict:
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    def em(epoca):   # posição da estrela na época do levantamento
        anos = epoca - 2000.0
        return (ra + ((pmra or 0.0) / 3.6e6) * anos / max(math.cos(math.radians(dec)), 1e-6),
                dec + ((pmdec or 0.0) / 3.6e6) * anos)

    saida = {}
    r1, d1 = em(EPOCA_ROSAT)
    lin = _bloco("ROSAT 2RXS", lambda: _vizier(TAB_2RXS, r1, d1, RAIO_ROSAT_ARCSEC, cfg), erros)
    if lin is not None:
        saida["rosat"] = ({"detectada": True, "nome": lin[0].get("2rxs"), "taxa_ct_s": lin[0].get("crate"),
                           "erro_taxa_ct_s": lin[0].get("e_crate"), "sep_arcsec": lin[0].get("_r"),
                           "n_fontes_no_raio": len(lin), "raio_busca_arcsec": RAIO_ROSAT_ARCSEC}
                          if lin else {"detectada": False, "raio_busca_arcsec": RAIO_ROSAT_ARCSEC})
    l_gal = float(SkyCoord(ra * u.deg, dec * u.deg).galactic.l.deg)
    # eRASS1 público = hemisfério galáctico oeste (179,9° < l < 359,9°), segundo a descrição do catálogo.
    if not 179.9 < l_gal < 359.9:
        saida["erosita"] = {"coberta": False, "motivo": f"longitude galáctica {l_gal:.1f}°: fora da metade do céu "
                                                         "do eROSITA DR1 público"}
    else:
        r2, d2 = em(EPOCA_EROSITA)
        lin = _bloco("eROSITA DR1", lambda: _vizier(TAB_ERASS1, r2, d2, RAIO_EROSITA_ARCSEC, cfg), erros)
        if lin is not None:
            if lin:
                fx = lin[0].get("mlflux1")
                saida["erosita"] = {"coberta": True, "detectada": True, "nome": lin[0].get("iauname"),
                                    "fluxo_erg_cm2_s": fx, "banda": "0,2 a 2,3 keV", "sep_arcsec": lin[0].get("_r"),
                                    **luminosidade_x(fx, dist_pc, lum_bol)}
            else:
                saida["erosita"] = {"coberta": True, "detectada": False}
    return saida


# ---------------------------------------------------------------------------
# Composição química (abundâncias fotosféricas já medidas por espectroscopia)
# ---------------------------------------------------------------------------

# Prefixos de coluna em gaiadr4.ap_chem -> o que medem ([X/Fe] em dex, relativo ao Sol).
ELEMENTOS_GAIA = {"fem": "[Fe/M]", "feiim": "[FeII/M]", "sife": "[Si/Fe]", "cafe": "[Ca/Fe]", "tife": "[Ti/Fe]",
                  "mgfe": "[Mg/Fe]", "sfe": "[S/Fe]", "nfe": "[N/Fe]", "crfe": "[Cr/Fe]", "nife": "[Ni/Fe]",
                  "zrfe": "[Zr/Fe]", "cefe": "[Ce/Fe]", "ndfe": "[Nd/Fe]", "nafe": "[Na/Fe]", "alfe": "[Al/Fe]",
                  "pfe": "[P/Fe]", "clfe": "[Cl/Fe]", "kfe": "[K/Fe]", "srfe": "[Sr/Fe]", "smfe": "[Sm/Fe]",
                  "hffe": "[Hf/Fe]"}
LINHAS_MINIMAS_FIRME = 2          # com uma linha só a medida muda de sinal entre DR3 e DR4 (caso real: [N/Fe])
RAIO_ESPECTRO_ARCSEC = 3.0        # LAMOST/APOGEE/GALAH: casar de perto (luz espalhada de vizinha brilhante engana)
TAB_LAMOST, TAB_APOGEE, TAB_GALAH = "V/162/dr11sl", "III/286/catalog", "J/other/PASA/42.51/allstar"
ELEMENTOS_APOGEE = ("C", "N", "O", "Na", "Mg", "Al", "Si", "S", "K", "Ca", "Ti", "V", "Cr", "Mn", "Co", "Ni", "Ce")
ELEMENTOS_GALAH = ("Li", "C", "N", "O", "Na", "Mg", "Al", "Si", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Co", "Ni", "Cu",
                   "Zn", "Rb", "Sr", "Y", "Zr", "Mo", "Ru", "Ba", "La", "Ce", "Nd", "Sm", "Eu")


def elementos_gaia(chem: dict | None) -> list[dict]:
    """Abundâncias por elemento do Gaia DR4. Só entra o que tem valor NÃO calibrado: a coluna
    calibrada vem preenchida mesmo quando não houve medida, e a documentação manda não usá-la assim."""
    saida = []
    for pref, nome in ELEMENTOS_GAIA.items():
        v = _f((chem or {}).get(f"{pref}_gspspec"))
        if v is None:
            continue
        n = _f(chem.get(f"{pref}_gspspec_nlines"))
        saida.append({"elemento": nome, "valor": v, "inferior": _f(chem.get(f"{pref}_gspspec_lower")),
                      "superior": _f(chem.get(f"{pref}_gspspec_upper")), "calibrado": _f(chem.get(f"{pref}_gspspec_calib")),
                      "n_linhas": int(n) if n is not None else None,
                      "firme": bool(n is not None and n >= LINHAS_MINIMAS_FIRME)})
    return saida


def _melhor_linha(linhas: list[dict], chave_snr: str) -> dict | None:
    """Várias observações da mesma estrela: fica a de maior sinal-ruído (entre as mais próximas)."""
    if not linhas:
        return None
    return max(linhas, key=lambda l: _f(l.get(chave_snr)) or 0.0)


def quimica(ra: float, dec: float, sid: str, rvs: dict, xp: dict, cfg: Config, erros: dict) -> dict:
    chem = _bloco("Gaia DR4 (ap_chem)", lambda: _uma("gaiadr4.ap_chem", sid), erros)
    emis = _bloco("Gaia DR4 (ap_emission)", lambda: _uma("gaiadr4.ap_emission", sid), erros)
    flags = rvs.get("flags_gspspec") or ""
    q: dict = {"gaia_dr4": {
        "metalicidade_MH": _f(rvs.get("mh_gspspec")), "metalicidade_MH_calibrada": _f(rvs.get("mh_gspspec_calib")),
        "alfa_Fe": _f(rvs.get("alphafe_gspspec")), "alfa_Fe_calibrado": _f(rvs.get("alphafe_gspspec_calib")),
        "metalicidade_MH_rede_neural": _f(rvs.get("mh_gspspec_ann")),
        # posições 1 a 13 das flags: qualidade dos parâmetros globais ("0" é o melhor, "9" o pior)
        "qualidade_parametros": flags[:13] or None, "parametros_sem_ressalva": bool(flags) and set(flags[:13]) <= {"0"},
        "elementos": elementos_gaia(chem),
        "h_alfa": {"largura_equivalente_nm": _f(xp.get("ew_espels_halpha")),
                   "probabilidade_de_emissao": _f(xp.get("ew_espels_halpha_probability")),
                   "observacao": "largura positiva = absorção (normal); negativa = emissão"},
        "classe_de_emissao": (emis or {}).get("classlabel_espels"),
        "indice_de_atividade_nm": _f((emis or {}).get("activityindex")),
        "erro_indice_de_atividade_nm": _f((emis or {}).get("activityindex_uncertainty"))}}

    lam = _bloco("LAMOST DR11", lambda: _vizier(TAB_LAMOST, ra, dec, RAIO_ESPECTRO_ARCSEC, cfg), erros)
    if lam is not None:
        l = _melhor_linha(lam, "snrg")
        q["lamost_dr11"] = ({"observada": True, "sep_arcsec": l.get("_r"), "tipo_espectral": l.get("subclass"),
                             "teff_K": l.get("teff"), "logg": l.get("logg"), "Fe_H": l.get("[fe/h]"), "erro_Fe_H": l.get("e_[fe/h]"),
                             "snr_g": l.get("snrg"), "n_espectros": len(lam)} if l else {"observada": False})
    apo = _bloco("APOGEE DR17", lambda: _vizier(TAB_APOGEE, ra, dec, RAIO_ESPECTRO_ARCSEC, cfg), erros)
    if apo is not None:
        l = _melhor_linha(apo, "snr")
        q["apogee_dr17"] = ({"observada": True, "sep_arcsec": l.get("_r"), "teff_K": l.get("teff"), "logg": l.get("logg"),
                             "Fe_H": l.get("[fe/h]"), "M_H": l.get("[m/h]"), "alfa_M": l.get("[a/m]"), "snr": l.get("snr"),
                             "elementos": [{"elemento": f"[{e}/Fe]", "valor": l.get(f"[{e.lower()}/fe]"),
                                            "erro": l.get(f"e_[{e.lower()}/fe]")} for e in ELEMENTOS_APOGEE
                                           if l.get(f"[{e.lower()}/fe]") is not None and not l.get(f"f_[{e.lower()}/fe]")]}
                            if l else {"observada": False})
    gal = _bloco("GALAH DR4", lambda: _vizier(TAB_GALAH, ra, dec, RAIO_ESPECTRO_ARCSEC, cfg), erros)
    if gal is not None:
        l = gal[0] if gal else None
        q["galah_dr4"] = ({"observada": True, "sep_arcsec": l.get("_r"), "teff_K": l.get("teff"), "logg": l.get("logg"),
                           "Fe_H": l.get("[fe/h]"), "erro_Fe_H": l.get("e_[fe/h]"), "qualidade_flagSp": l.get("flagsp"),
                           "litio_A_Li": l.get("ali"), "litio_so_limite_superior": bool(l.get("f_ali")),
                           "elementos": [{"elemento": f"[{e}/Fe]", "valor": l.get(f"[{e.lower()}/fe]"),
                                          "erro": l.get(f"e_[{e.lower()}/fe]")} for e in ELEMENTOS_GALAH
                                         if l.get(f"[{e.lower()}/fe]") is not None and not l.get(f"f_[{e.lower()}/fe]")]}
                          if l else {"observada": False})
    fe = dispersao({"Gaia DR4 ([M/H], espectro RVS)": q["gaia_dr4"]["metalicidade_MH"],
                    "Gaia DR4 ([M/H] calibrado)": q["gaia_dr4"]["metalicidade_MH_calibrada"],
                    "LAMOST DR11 ([Fe/H])": (q.get("lamost_dr11") or {}).get("Fe_H"),
                    "APOGEE DR17 ([Fe/H])": (q.get("apogee_dr17") or {}).get("Fe_H"),
                    "GALAH DR4 ([Fe/H])": (q.get("galah_dr4") or {}).get("Fe_H")})
    q["metalicidade_entre_fontes"] = fe
    q["observacao"] = ("São abundâncias da atmosfera da estrela, em dex relativos ao Sol (0 = igual ao Sol; +0,3 = o dobro), "
                       "medidas por outros levantamentos no espectro médio. O ARGOS não mede espectros. Em pulsantes de "
                       "grande amplitude o espectro médio mistura fases e estes números são suspeitos")
    return q


# ---------------------------------------------------------------------------
# Ficha
# ---------------------------------------------------------------------------

def montar(alvo: dict, cfg: Config, periodo_tess_d: float | None = None, ao_avancar=None) -> dict:
    """Ficha completa. `alvo` = dicionário do TIC (ra, dec, tmag e, se houver, teff, logg, rad, mass, lum, ebv)."""
    def etapa(t):
        if ao_avancar:
            ao_avancar(t)

    ra, dec, tmag = alvo["ra"], alvo["dec"], alvo.get("tmag")
    erros: dict[str, str] = {}
    ficha: dict = {"gerado_em": datetime.now(timezone.utc).isoformat(timespec="seconds"), "erros_de_acesso": erros,
                   "identificacao": None}

    etapa("identificando a estrela no Gaia DR4")
    cone = _bloco("Gaia DR4 (identificação)", lambda: _gaia(
        f"SELECT {COLUNAS_FONTE} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
        f"CIRCLE('ICRS', {ra}, {dec}, {RAIO_CONE_ARCSEC / 3600.0}))", assincrona=True), erros)
    if cone is None:
        ficha["identificacao"] = {"encontrada": False, "motivo": "consulta ao Gaia DR4 falhou"}
        return ficha
    fonte, motivo = escolher_fonte(cone, ra, dec, tmag)
    if fonte is None:
        ficha["identificacao"] = {"encontrada": False, "motivo": motivo}
        return ficha
    sid = fonte["source_id"]
    ficha["identificacao"] = {"encontrada": True, "gaia_dr4_source_id": sid, "sep_j2000_arcsec": fonte["sep_j2000_arcsec"],
                              "g_mag": fonte.get("phot_g_mean_mag"), "bp_rp": fonte.get("bp_rp"),
                              "n_fontes_no_cone": fonte["n_fontes_no_cone"]}

    etapa("lendo astrometria, parâmetros e soluções de binária no Gaia DR4")
    flags = _bloco("Gaia DR4 (all_source_flags)", lambda: _uma("gaiadr4.all_source_flags", sid), erros)
    acel = _bloco("Gaia DR4 (nss_acceleration_astro)", lambda: _uma("gaiadr4.nss_acceleration_astro", sid), erros)
    orbita = _bloco("Gaia DR4 (nss_two_body_orbit)", lambda: _orbita(sid), erros)
    xp = _bloco("Gaia DR4 (ap_xp)", lambda: _uma("gaiadr4.ap_xp", sid), erros) or {}
    rvs = _bloco("Gaia DR4 (ap_rvs)", lambda: _uma("gaiadr4.ap_rvs", sid), erros) or {}

    # Astrometria: o gaia_source do DR4 pode vir vazio em estrela com solução de estrela não única.
    plx, eplx = fonte.get("parallax"), fonte.get("parallax_error")
    pmra, pmdec, origem_astro = fonte.get("pmra"), fonte.get("pmdec"), "gaia_source"
    if plx is None and acel:
        plx, eplx, pmra, pmdec = (_f(acel.get(k)) for k in ("parallax", "parallax_error", "pmra", "pmdec"))
        origem_astro = "nss_acceleration_astro"
    if plx is None:
        asa = _bloco("Gaia DR4 (all_source_astrometry)", lambda: _uma("gaiadr4.all_source_astrometry", sid), erros)
        if asa:
            plx, eplx, pmra, pmdec = (_f(asa.get(k)) for k in ("parallax", "parallax_error", "pmra", "pmdec"))
            origem_astro = "all_source_astrometry"

    def bj():
        viz = _gaia(f"SELECT TOP 1 dr3_source_id FROM gaiadr4.dr3_neighbourhood WHERE source_id = {int(sid)} "
                    "ORDER BY angular_distance")
        dr3 = viz[0]["dr3_source_id"] if viz else sid
        return _uma("external.gaiaedr3_distance", dr3)

    b = _bloco("Bailer-Jones (external.gaiaedr3_distance)", bj, erros)
    b = {k: _f(b.get(k)) for k in ("r_med_geo", "r_lo_geo", "r_hi_geo", "r_med_photogeo")} if b else None
    dist = distancia(plx, eplx, b, _f(fonte.get("distance_gspphot")))
    dist["origem_astrometria"] = origem_astro
    ficha["distancia"] = dist
    d_pc = dist["adotada_pc"]

    ag = _f(xp.get("ag_gspphot")) if xp else None
    if ag is None:
        ag = fonte.get("ag")
    ficha["brilho"] = {"g_mag": fonte.get("phot_g_mean_mag"), "bp_rp": fonte.get("bp_rp"),
                       **magnitude_absoluta(fonte.get("phot_g_mean_mag"), d_pc, ag),
                       "M_G_gaia_gspphot": _f(xp.get("absmag_g_gspphot"))}
    if periodo_tess_d:
        # magnitude V sintética do próprio Gaia (espectro BP/RP integrado na banda de Johnson)
        sint = _bloco("Gaia DR4 (synthetic_photometry_gspc)",
                      lambda: _uma("gaiadr4.synthetic_photometry_gspc", sid, colunas="v_jkc_mag"), erros)
        v_mag, origem_v = _f((sint or {}).get("v_jkc_mag")), "Gaia DR4 (fotometria sintética)"
        if v_mag is None:
            # o Gaia não tem V sintética de toda estrela (caso real: AE UMa): usa o APASS DR9
            ap = _bloco("APASS DR9", lambda: _vizier(TAB_APASS, ra, dec, RAIO_APASS_ARCSEC, cfg), erros)
            v_mag, origem_v = (_f(ap[0].get("vmag")) if ap else None), "APASS DR9"
        ficha["brilho"]["v_mag"] = v_mag
        ficha["brilho"]["origem_v_mag"] = origem_v if v_mag is not None else None
        ficha["periodo_luminosidade"] = {
            "periodo_d": periodo_tess_d, "tolerancia_mag": TOLERANCIA_PL_MAG,
            "testes": periodo_luminosidade(periodo_tess_d, d_pc, fonte.get("phot_g_mean_mag"), fonte.get("bp_rp"), v_mag,
                                           _f(xp.get("av_gspphot")) if xp else None),
            "observacao": "Teste de consistência, não classificação: diz com quais classes de pulsante o brilho da "
                          "estrela é incompatível à distância do Gaia. Se a estrela não for pulsante, nada disto se aplica"}
    ebpminrp = _f(xp.get("ebpminrp_gspphot")) if xp else fonte.get("ebpminrp")
    if fonte.get("bp_rp") is not None and ebpminrp is not None:
        ficha["brilho"]["bp_rp_sem_poeira"] = fonte["bp_rp"] - ebpminrp

    teff = dispersao({"Gaia DR4 (espectro BP/RP)": _f(xp.get("teff_gspphot")), "Gaia DR4 (espectro RVS)": _f(rvs.get("teff_gspspec")),
                      "TIC v8": _f(alvo.get("teff"))})
    logg = dispersao({"Gaia DR4 (espectro BP/RP)": _f(xp.get("logg_gspphot")), "Gaia DR4 (espectro RVS)": _f(rvs.get("logg_gspspec")),
                      "TIC v8": _f(alvo.get("logg"))})
    raio = dispersao({"Gaia DR4 (FLAME)": _f(xp.get("radius_flame")), "Gaia DR4 (GSP-Phot)": _f(xp.get("radius_gspphot")),
                      "Gaia DR4 (FLAME, RVS)": _f(rvs.get("radius_flame_spec")), "TIC v8": _f(alvo.get("rad"))})
    lum = dispersao({"Gaia DR4 (FLAME)": _f(xp.get("lum_flame")), "Gaia DR4 (FLAME, RVS)": _f(rvs.get("lum_flame_spec")),
                     "TIC v8": _f(alvo.get("lum"))})
    massa = dispersao({"Gaia DR4 (FLAME)": _f(xp.get("mass_flame")), "Gaia DR4 (GSP-Phot)": _f(xp.get("mass_gspphot")),
                       "Gaia DR4 (FLAME, RVS)": _f(rvs.get("mass_flame_spec")), "TIC v8": _f(alvo.get("mass"))})
    idade = dispersao({"Gaia DR4 (FLAME)": _f(xp.get("age_flame")), "Gaia DR4 (GSP-Phot)": _f(xp.get("age_gspphot")),
                       "Gaia DR4 (FLAME, RVS)": _f(rvs.get("age_flame_spec"))})
    metal = dispersao({"Gaia DR4 (espectro BP/RP)": _f(xp.get("mh_gspphot")), "Gaia DR4 (espectro RVS)": _f(rvs.get("mh_gspspec"))})
    ficha["parametros"] = {"teff_K": teff, "logg": logg, "raio_Rsol": raio, "luminosidade_Lsol": lum, "massa_Msol": massa,
                           "idade_Gano": idade, "metalicidade_MH": metal, "classe_por_logg": classe_por_logg(logg.get("mediana")),
                           "estagio_evolutivo_flame": {"Gaia DR4 (FLAME)": _f(xp.get("evolstage_flame")),
                                                       "Gaia DR4 (FLAME, RVS)": _f(rvs.get("evolstage_flame_spec"))},
                           "ew_halfa_nm": _f(xp.get("ew_espels_halpha"))}

    etapa("consultando a poeira na linha de visada")
    sfd = _bloco("IRSA Dust (SFD)", lambda: poeira_sfd(ra, dec), erros)
    ficha["poeira"] = {"ate_a_estrela": {"A_G_mag": ag, "E_B_V_gaia": _f(xp.get("ebminv_gspphot")),
                                         "E_BP_RP": ebpminrp, "E_B_V_tic": _f(alvo.get("ebv"))},
                       "coluna_total": sfd,
                       "observacao": "o mapa SFD soma toda a poeira da Galáxia naquela direção: para estrela próxima é só "
                                     "um limite superior"}

    ficha["movimento"] = cinematica(pmra, pmdec, plx, fonte.get("radial_velocity"))
    ficha["movimento"]["origem_v_radial"] = fonte.get("radial_velocity_origin")

    sinais = indicios_binaria(fonte, flags, orbita, acel)
    bina = {"indicios": sinais, "ruwe": fonte.get("ruwe") if fonte.get("ruwe") is not None else _f((acel or {}).get("ruwe")),
            "non_single_star": _f((flags or {}).get("non_single_star")), "orbita": None}
    if orbita:
        p_orb = _f(orbita.get("period"))
        bina["orbita"] = {k: (orbita.get(k) if k == "solution_type" else _f(orbita.get(k)))
                          for k in ("solution_type", "period", "period_error", "eccentricity", "semi_amplitude_primary",
                                    "semi_amplitude_secondary", "mass_ratio", "significance")}
        if p_orb and periodo_tess_d:
            from argos.crossmatch import comparar_periodo
            bina["periodo_tess_vs_orbital"] = comparar_periodo(periodo_tess_d, p_orb)
        massas = _bloco("Gaia DR4 (nss_masses)", lambda: _uma("gaiadr4.nss_masses", sid), erros)
        if massas:
            bina["massas_Msol"] = {k: _f(massas.get(k)) for k in ("m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper")}
    if sinais:
        bina["aviso"] = ("Há indício de sistema binário: massa, raio, luminosidade e idade acima supõem estrela isolada "
                         "e valem para a luz somada do sistema, não para cada componente")
    ficha["binaridade"] = bina

    def vari():
        from argos.confirmacao import variabilidade_gaia_dr4
        v = variabilidade_gaia_dr4(sid)
        if periodo_tess_d:
            from argos.crossmatch import comparar_periodo
            for x in v["periodos"]:
                x["relacao_com_o_tess"] = comparar_periodo(periodo_tess_d, x["periodo_d"])
        return v

    # O próprio Gaia DR4 já classifica a estrela como variável ou publica período para ela?
    ficha["variabilidade_gaia_dr4"] = _bloco("Gaia DR4 (tabelas de variáveis)", vari, erros)

    etapa("lendo a composição química já medida por espectroscopia")
    ficha["quimica"] = quimica(ra, dec, sid, rvs, xp, cfg, erros)

    etapa("procurando emissão em raios X")
    ficha["raios_x"] = raios_x(ra, dec, pmra, pmdec, d_pc, lum.get("mediana"), cfg, erros)
    return ficha
