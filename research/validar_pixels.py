"""Validação da análise de pixels com DADOS REAIS do TESS e resposta conhecida.

Três grupos:
A. Sinal no próprio alvo (estrelas de referência brilhantes e conhecidas): o veredito
   esperado é `pixels_no_alvo`.
B. Contaminação controlada: um recorte da FFI (TESScut) centrado numa estrela VIZINHA
   e mais fraca de uma variável conhecida, analisado no período da variável. A fonte do
   sinal tem que cair na variável conhecida (`pixels_em_vizinha`), não no centro.
C. Contaminação publicada: supergigantes amarelas da LMC cujos sinais vêm de vizinhas
   (Pedersen & Bell 2023, MNRAS; arXiv:2304.05706, localização com TESS-Localize):
   - HD 268687 (TIC 29984014): f0 = 2,76526 c/d, origem OGLE LMC-ECL-1544
     (V = 16,04; P = 2,169763 d), a 20,5".
   - HD 269787 (TIC 276863889): f0 = 0,90868 c/d, origem AL 327 (TIC 276863886,
     V = 14,80), a 31,5"; setor mostrado no artigo: 28.

Critério de aprovação de cada caso: veredito igual ao esperado E, nos casos de
contaminação, a fonte ajustada compatível (3σ) com a posição da estrela que é a origem
conhecida. Saída: docs/validacao_pixels.json e docs/validacao_pixels.txt.

Uso (no PC com acesso ao MAST e ao Gaia):
    C:\\argos_venv\\Scripts\\python.exe research\\validar_pixels.py [--casos A,B,C]
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

RAIZ = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ))

from argos.config import carregar_config  # noqa: E402
from argos.pixels import (ConfigPixels, dados_tic, figura, gravar_json, investigar)  # noqa: E402

# Períodos publicados (mesmas fontes de data/references/alvos_referencia.json).
# O TIC de cada estrela é resolvido PELO NOME (Sesame → TIC mais brilhante a ≤ 10"), e não
# copiado de alvos_referencia.json: a 1ª rodada mostrou que o TIC de RR Lyr lá não casa com o Gaia.
GRUPO_A = [
    # RR Lyr (G = 7,65) satura: o esperado é o veredito se recusar (inconclusivo), não "no alvo".
    {"nome": "RR Lyr", "setor": 14, "periodo": 0.566775, "esperado": "pixels_inconclusivo"},
    {"nome": "CM Dra", "setor": 16, "periodo": 1.2683900573},
    {"nome": "AE UMa", "setor": 21, "periodo": 0.0860163},
    {"nome": "WASP-18", "setor": 2, "periodo": 0.94145},
    {"nome": "AU Mic", "setor": 1, "periodo": 4.863},
]
# B: variáveis conhecidas cuja vizinha mais fraca vira o "alvo" do recorte.
GRUPO_B = [
    # RR Lyr satura: o esperado é inconclusivo (teste da trava de saturação).
    {"nome": "vizinha de RR Lyr", "tic_variavel": 159717514, "setor": 14, "periodo": 0.566775,
     "esperado": "pixels_inconclusivo"},
    {"nome": "vizinha de CM Dra", "tic_variavel": 199574208, "setor": 16, "periodo": 1.2683900573},
    {"nome": "vizinha de AE UMa", "tic_variavel": 357132618, "setor": 21, "periodo": 0.0860163},
]
GRUPO_C = [
    {"nome": "HD 268687", "tic": 29984014, "setor": None, "periodo": 2.169763,
     "origem": "OGLE LMC-ECL-1544", "sep_publicada": 20.5},
    {"nome": "HD 269787", "tic": 276863889, "setor": 28, "periodo": 1 / 0.90868,
     "origem": "TIC 276863886", "sep_publicada": 31.5},
]


def tic_pelo_nome(nome: str) -> int:
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Catalogs

    c = SkyCoord.from_name(nome)
    t = Catalogs.query_region(c, radius=10 * u.arcsec, catalog="TIC")
    t = [l for l in t if str(l["objType"]) == "STAR"]
    if not t:
        raise LookupError(f"nenhum TIC a 10\" de {nome}")
    return int(min(t, key=lambda l: float(l["Tmag"]))["ID"])


def nome_pasta(texto: str) -> str:
    """Nome de pasta válido no Windows (sem \\ / : * ? \" < > |)."""
    import re
    return re.sub(r'[\\/:*?"<>|]+', "", texto).replace(" ", "_").strip("._")


def setor_disponivel(tic: int) -> int | None:
    import lightkurve as lk
    sr = lk.search_targetpixelfile(f"TIC {tic}", author="SPOC")
    s = sorted({int(x) for x, n in zip(sr.table["sequence_number"], sr.table["target_name"]) if str(n).strip() == str(tic)})
    if s:
        return s[0]
    sc = lk.search_tesscut(f"TIC {tic}")
    return int(sc.table["sequence_number"][0]) if len(sc) else None


def vizinha_mais_fraca(tic_var: int, cfg) -> dict:
    """Estrela do TIC a 30–90" da variável, 1,5 a 4 mag mais fraca: a mais próxima."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Catalogs

    v = dados_tic(tic_var)
    t = Catalogs.query_region(SkyCoord(v["ra"] * u.deg, v["dec"] * u.deg), radius=95 * u.arcsec, catalog="TIC")
    melhor = None
    for l in t:
        try:
            sep, tm = float(l["dstArcSec"]), float(l["Tmag"])
        except (TypeError, ValueError):
            continue
        if 30 <= sep <= 90 and 1.5 <= tm - v["tmag"] <= 4.0 and str(l["objType"]) == "STAR":
            if melhor is None or sep < melhor["sep"]:
                melhor = {"tic": int(l["ID"]), "sep": sep, "tmag": tm}
    if melhor is None:
        raise LookupError(f"nenhuma vizinha adequada para TIC {tic_var}")
    return {**melhor, "var": v}


def posicao_origem(nome: str) -> tuple[float, float]:
    if nome.startswith("TIC "):
        d = dados_tic(int(nome.split()[1]))
        return d["ra"], d["dec"]
    from astropy.coordinates import SkyCoord
    c = SkyCoord.from_name(nome)       # Sesame (CDS)
    return float(c.ra.deg), float(c.dec.deg)


def compativel_com(res, ra_o: float, dec_o: float, ra_alvo: float, dec_alvo: float,
                   pm_o: tuple | None = None, pm_alvo: tuple | None = None) -> list[dict]:
    """Para cada setor: a fonte ajustada é compatível (3σ) com a posição (ra_o, dec_o)?
    Posições do TIC (J2000) levadas à época do setor com o movimento próprio (CM Dra: ~2,3"/ano)."""
    out = []
    for s in res.setores:
        if s.fonte_leste_norte_arcsec is None:
            out.append({"setor": s.setor, "compativel": None})
            continue
        anos = 18.5 + (s.setor - 1) * 27.4 / 365.25          # J2000 → meio do setor (S1 ≈ 2018,6)

        def mover(ra, dec, pm):
            if not pm or pm[0] is None or pm[1] is None:
                return ra, dec
            return ra + pm[0] * anos / 3.6e6 / np.cos(np.radians(dec)), dec + pm[1] * anos / 3.6e6

        ra_o2, dec_o2 = mover(ra_o, dec_o, pm_o)
        ra_a2, dec_a2 = mover(ra_alvo, dec_alvo, pm_alvo)
        e = (ra_o2 - ra_a2) * np.cos(np.radians(dec_a2)) * 3600.0
        n = (dec_o2 - dec_a2) * 3600.0
        fe, fn = s.fonte_leste_norte_arcsec
        se, sn = s.sigma_leste_norte_arcsec
        chi2 = ((fe - e) / se) ** 2 + ((fn - n) / sn) ** 2
        out.append({"setor": s.setor, "origem_leste_norte": [e, n], "fonte_leste_norte": [fe, fn],
                    "dist_arcsec": float(np.hypot(fe - e, fn - n)), "chi2": float(chi2),
                    "compativel": bool(chi2 <= 11.829)})
    return out


def rodar(casos: set[str]) -> list[dict]:
    cfg = carregar_config()
    cp = ConfigPixels()
    pasta = RAIZ / "reports" / "validacao_pixels" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    linhas = []

    def registrar(grupo, nome, esperado, res, extra=None):
        ok = res.veredito == esperado and (extra is None or any(x.get("compativel") for x in extra))
        sub = pasta / nome_pasta(nome)
        gravar_json(res, sub)
        try:
            figura(res, sub)
        except Exception as e:  # noqa: BLE001
            print(f"  (figura falhou: {e})")
        lin = {"grupo": grupo, "caso": nome, "esperado": esperado, "obtido": res.veredito, "aprovado": bool(ok),
               "motivo": res.motivo, "origem_conhecida": extra, "pasta": str(sub)}
        linhas.append(lin)
        print(f"[{grupo}] {nome}: esperado {esperado}, obtido {res.veredito} -> {'OK' if ok else 'FALHOU'}")
        print(f"     {res.motivo}")

    if "A" in casos:
        for c in GRUPO_A:
            tic = tic_pelo_nome(c["nome"])
            res, _ = investigar(tic, [c["setor"]], c["periodo"], cfg, cp=cp)
            registrar("A", f"{c['nome']} (TIC {tic})", c.get("esperado", "pixels_no_alvo"), res)
    if "B" in casos:
        for c in GRUPO_B:
            viz = vizinha_mais_fraca(c["tic_variavel"], cfg)
            res, _ = investigar(viz["tic"], [c["setor"]], c["periodo"], cfg, cp=cp)
            alvo = dados_tic(viz["tic"])
            extra = compativel_com(res, viz["var"]["ra"], viz["var"]["dec"], alvo["ra"], alvo["dec"],
                                   (viz["var"]["pmra"], viz["var"]["pmdec"]), (alvo["pmra"], alvo["pmdec"]))
            esperado = c.get("esperado", "pixels_em_vizinha")
            registrar("B", f"{c['nome']} (TIC {viz['tic']}, {viz['sep']:.0f}\")", esperado, res,
                      extra if esperado == "pixels_em_vizinha" else None)
    if "C" in casos:
        for c in GRUPO_C:
            setor = c["setor"] or setor_disponivel(c["tic"])
            res, _ = investigar(c["tic"], [setor], c["periodo"], cfg, cp=cp)
            alvo = dados_tic(c["tic"])
            ra_o, dec_o = posicao_origem(c["origem"])
            extra = compativel_com(res, ra_o, dec_o, alvo["ra"], alvo["dec"])
            # A origem publicada pode não estar no Gaia DR4 como fonte separada: aceita-se
            # em_vizinha OU fora_do_alvo, desde que a posição bata com a origem publicada.
            esperado = res.veredito if res.veredito in ("pixels_em_vizinha", "pixels_fora_do_alvo") else "pixels_em_vizinha"
            registrar("C", f"{c['nome']} S{setor}", esperado, res, extra)
    return linhas


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--casos", default="A,B,C")
    args = ap.parse_args()
    grupos = set(args.casos.split(","))
    linhas = rodar(grupos)
    docs = RAIZ / "docs"
    # Rodar por grupos não apaga os outros: substitui só as linhas dos grupos desta execução.
    arq = docs / "validacao_pixels.json"
    if arq.exists():
        antigas = [l for l in json.loads(arq.read_text(encoding="utf-8")) if l["grupo"] not in grupos]
        linhas = sorted(antigas + linhas, key=lambda l: l["grupo"])
    arq.write_text(json.dumps(linhas, indent=1, ensure_ascii=False, default=float),
                                                encoding="utf-8")
    txt = [f"Validação da análise de pixels — {datetime.now(timezone.utc).isoformat()}"]
    txt += [f"[{l['grupo']}] {l['caso']}: esperado {l['esperado']}, obtido {l['obtido']} -> "
            f"{'OK' if l['aprovado'] else 'FALHOU'}\n     {l['motivo']}" for l in linhas]
    n_ok = sum(l["aprovado"] for l in linhas)
    txt.append(f"Aprovados: {n_ok} de {len(linhas)}")
    (docs / "validacao_pixels.txt").write_text("\n".join(txt), encoding="utf-8")
    print(txt[-1])


if __name__ == "__main__":
    main()
