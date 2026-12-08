"""Estudo sob demanda de UMA estrela, com vários instrumentos.

Diferente da varredura (que percorre campos e só aprofunda o que tem sinal), o estudo é
pedido por uma pessoa para uma estrela específica e sempre faz tudo:

1. identifica a estrela no catálogo TIC (pelo número ou pela posição marcada no mapa);
2. baixa e analisa as curvas de luz do TESS (até `SETORES_ESTUDO` setores);
3. consulta os catálogos de variáveis — sempre, haja sinal ou não;
4. conta as vizinhas no Gaia DR4 que poderiam produzir o sinal;
6. monta a ficha física e química da estrela (`argos.ficha`): distância, parâmetros, poeira,
   movimento, indícios de binária, composição química e raios X;
5. busca a mesma estrela em outros instrumentos e, se o TESS deu um período, testa-o em cada
   um deles (mesmo teste da confirmação: `argos.confirmacao.testar_frequencia`).

Instrumentos (todos de acesso público):
- TESS (satélite, NASA) — curva principal;
- Gaia DR4 (satélite, ESA) — fotometria por época na banda G;
- NEOWISE (satélite, NASA) — infravermelho, 3,4 µm (W1), ~2 visitas por ano de 2013 a 2024;
- ZTF (telescópio em solo, Palomar) — só Dec > −28°.

O estudo NÃO grava no banco da varredura e NÃO declara candidata: ele não aplica o teste de
ruído simulado nem a análise de pixels. O resultado é um dossiê (dicionário/JSON) para leitura
humana. Falha de acesso a qualquer serviço aparece como "indisponível", nunca como ausência.
"""

from __future__ import annotations

import io
from dataclasses import replace
from datetime import datetime, timezone

import numpy as np

import argos
from argos.config import Config
from argos.confirmacao import (SerieExterna, TesteFonte, gaia_dr4_fonte, serie_gaia_dr4, serie_ztf,
                               testar_frequencia)
from argos.logs import obter_logger

log = obter_logger("estudo")

SETORES_ESTUDO = 6                 # a varredura usa 2; o estudo de uma estrela pode ir mais fundo
RAIO_BUSCA_POSICAO_ARCSEC = 30.0   # ao marcar no mapa: procura a estrela do TIC perto do clique
TMAG_MAX_POSICAO = 16.0
MAX_PONTOS_SERIE = 800             # pontos de cada série guardados no dossiê para desenho
URL_TAP_IRSA = "https://irsa.ipac.caltech.edu/TAP/sync"
RAIO_NEOWISE_ARCSEC = 3.0          # a PSF do WISE em W1 tem ~6" de largura
MAG_SATURACAO_W1 = 8.0
PM_MAX_NEOWISE_MAS_ANO = 200.0     # acima disso a estrela anda > 2" no período do NEOWISE

TIPO_FONTE = {"Gaia": "satélite (ESA)", "NEOWISE": "satélite (NASA)", "ZTF": "telescópio em solo (Palomar)"}


class EstrelaNaoEncontrada(LookupError):
    pass


# ---------------------------------------------------------------------------
# Identificação
# ---------------------------------------------------------------------------

def _linha_tic(l, sep: float | None = None) -> dict:
    def num(x):
        try:
            x = float(x)
            return x if np.isfinite(x) else None
        except (TypeError, ValueError):
            return None

    return {"tic": int(l["ID"]), "ra": num(l["ra"]), "dec": num(l["dec"]), "tmag": num(l["Tmag"]),
            "teff": num(l["Teff"]), "logg": num(l["logg"]), "pmra": num(l["pmRA"]), "pmdec": num(l["pmDEC"]),
            "rad": num(l["rad"]), "mass": num(l["mass"]), "lum": num(l["lum"]), "ebv": num(l["ebv"]),
            "sep_clique_arcsec": sep}


def identificar(tic: int | None, ra: float | None, dec: float | None) -> dict:
    """Estrela do TIC pedida. Por posição: a mais próxima do ponto marcado, entre as de Tmag ≤ 16."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Catalogs

    from argos.download import _com_retentativas

    if tic is not None:
        t = _com_retentativas(lambda: Catalogs.query_criteria(catalog="TIC", ID=int(tic)), f"consulta TIC {tic}")
        if len(t) == 0:
            raise EstrelaNaoEncontrada(f"TIC {tic} não existe no catálogo")
        return {**_linha_tic(t[0]), "escolha": f"pedido pelo número TIC {tic}"}
    if ra is None or dec is None:
        raise ValueError("informe o TIC ou a posição (RA e Dec)")
    c = SkyCoord(ra * u.deg, dec * u.deg)
    t = _com_retentativas(lambda: Catalogs.query_region(c, radius=RAIO_BUSCA_POSICAO_ARCSEC * u.arcsec, catalog="TIC"),
                          f"consulta TIC na posição ({ra:.5f}, {dec:.5f})")
    cand = []
    for l in t:
        d = _linha_tic(l)
        if d["ra"] is None or d["tmag"] is None or d["tmag"] > TMAG_MAX_POSICAO:
            continue
        d["sep_clique_arcsec"] = float(c.separation(SkyCoord(d["ra"] * u.deg, d["dec"] * u.deg)).arcsec)
        cand.append(d)
    if not cand:
        raise EstrelaNaoEncontrada(f"nenhuma estrela do TIC com Tmag ≤ {TMAG_MAX_POSICAO:g} a menos de "
                                   f"{RAIO_BUSCA_POSICAO_ARCSEC:g}\" da posição marcada")
    alvo = min(cand, key=lambda d: d["sep_clique_arcsec"])
    alvo["escolha"] = (f"estrela do TIC mais próxima da posição marcada ({alvo['sep_clique_arcsec']:.1f}\"); "
                       f"havia {len(cand)} com Tmag ≤ {TMAG_MAX_POSICAO:g} a menos de {RAIO_BUSCA_POSICAO_ARCSEC:g}\"")
    return alvo


# ---------------------------------------------------------------------------
# NEOWISE
# ---------------------------------------------------------------------------

def serie_neowise(ra: float, dec: float) -> SerieExterna | None:
    """Fotometria por exposição do NEOWISE-R em W1 (tabela neowiser_p1bs_psd do IRSA).

    Só entram medidas com qualidade de quadro > 0, sem artefato marcado em W1 (cc_flags) e com
    erro medido. Abaixo de W1 ≈ 8 o detector satura e o resultado negativo não é conclusivo.
    """
    import pandas as pd
    import requests

    sql = ("SELECT ra, dec, mjd, w1mpro, w1sigmpro, qual_frame, cc_flags FROM neowiser_p1bs_psd "
           f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {RAIO_NEOWISE_ARCSEC / 3600.0})) = 1")
    r = requests.get(URL_TAP_IRSA, params={"QUERY": sql, "FORMAT": "CSV"}, timeout=300)
    r.raise_for_status()
    if "<VOTABLE" in r.text[:2000] or "ERROR" in r.text[:200].upper():
        raise RuntimeError(f"IRSA devolveu erro: {r.text[:200]}")
    df = pd.read_csv(io.StringIO(r.text))
    if df.empty:
        return None
    n_bruto = len(df)
    df = df[(df["qual_frame"] > 0) & df["w1mpro"].notna() & df["w1sigmpro"].notna()
            & (df["cc_flags"].astype(str).str[0] == "0")].sort_values("mjd")
    if df.empty:
        return None
    mag = df["w1mpro"].to_numpy(float)
    med = float(np.median(mag))
    obs = []
    if med < MAG_SATURACAO_W1:
        obs.append(f"W1 mediana {med:.2f} < {MAG_SATURACAO_W1:g}: detector saturado nesta estrela")
    cosd = np.cos(np.radians(dec))
    sep = float(np.hypot((df["ra"].median() - ra) * cosd, df["dec"].median() - dec) * 3600.0)
    t = df["mjd"].to_numpy(float)
    return SerieExterna(fonte="NEOWISE (W1, 3,4 µm)", tempo=t, fluxo=10 ** (-0.4 * (mag - med)), n=int(t.size),
                        baseline_d=float(np.ptp(t)), mag_mediana=med, sep_arcsec=sep, observacoes=obs,
                        meta={"medidas_brutas": int(n_bruto), "medidas_usadas": int(t.size)})


# ---------------------------------------------------------------------------
# Outros instrumentos
# ---------------------------------------------------------------------------

def _serie_para_desenho(s: SerieExterna) -> dict:
    """Subconjunto regular dos pontos REAIS (nada é interpolado) para o painel desenhar."""
    passo = max(1, int(np.ceil(s.n / MAX_PONTOS_SERIE)))
    return {"t": [round(float(x), 5) for x in s.tempo[::passo]], "f": [round(float(x), 5) for x in s.fluxo[::passo]],
            "todos_os_pontos": passo == 1}


def _dispersao(y: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(y - np.median(y))))


def _avaliar(nome: str, obter, f0: float | None, meia_largura: float | None, amp: float | None, cfg: Config) -> dict:
    """Busca a série de um instrumento e, se houver período do TESS, testa-o nela."""
    base = {"fonte": nome, "tipo": next((v for k, v in TIPO_FONTE.items() if nome.startswith(k)), None)}
    try:
        serie = obter()
    except Exception as e:  # noqa: BLE001 — falha de acesso é registrada, nunca vira "sem dados"
        log.warning(f"{nome} falhou: {type(e).__name__}: {e}")
        return {**base, "veredicto": "indisponivel", "motivo": f"falha de acesso: {type(e).__name__}: {str(e)[:160]}"}
    if isinstance(serie, str):
        return {**base, "veredicto": "indisponivel", "motivo": serie}
    if serie is None:
        return {**base, "veredicto": "indisponivel", "motivo": "sem medidas desta estrela"}
    d = {**base, "fonte": serie.fonte, "n_pontos": serie.n, "baseline_d": serie.baseline_d,
         "mag_mediana": serie.mag_mediana, "sep_arcsec": serie.sep_arcsec, "dispersao": _dispersao(serie.fluxo),
         "observacoes": serie.observacoes, "meta": serie.meta, "serie": _serie_para_desenho(serie)}
    if f0 is None:
        return {**d, "veredicto": "sem_teste", "motivo": "o TESS não deu um período para procurar aqui"}
    teste: TesteFonte = testar_frequencia(serie, f0, meia_largura, amp, cfg)
    t = teste.como_dict()
    return {**d, **{k: t[k] for k in ("veredicto", "motivo", "relacao", "frequencia_cd", "periodo_d", "valor_p",
                                      "amplitude", "snr_esperado")}}


# ---------------------------------------------------------------------------
# Estudo
# ---------------------------------------------------------------------------

def estudar(cfg: Config, tic: int | None = None, ra: float | None = None, dec: float | None = None,
            ao_avancar=None) -> dict:
    """Dossiê completo de uma estrela. `ao_avancar(texto)` é chamado a cada etapa (opcional)."""
    from argos.crossmatch import cruzar
    from argos.download import SemDados, baixar_tic
    from argos.pipeline import analisar_alvo
    from argos.varredura import dados_para_desenho, decidir_status, pico_a_pico
    from argos.vizinhanca import avaliar_origem, consultar_vizinhas, resumo_texto

    def etapa(txt: str) -> None:
        log.info(txt)
        if ao_avancar:
            ao_avancar(txt)

    etapa("identificando a estrela no catálogo TIC")
    alvo = identificar(tic, ra, dec)
    tic = alvo["tic"]
    pm = float(np.hypot(alvo["pmra"], alvo["pmdec"])) if alvo["pmra"] is not None and alvo["pmdec"] is not None else None
    dossie: dict = {"versao_argos": argos.__version__, "gerado_em": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    "pedido": {"tic": tic if ra is None else None, "ra": ra, "dec": dec}, "alvo": alvo}

    # ---- TESS -------------------------------------------------------------
    cfg_estudo = replace(cfg, varredura=replace(cfg.varredura, max_setores=SETORES_ESTUDO))
    res = final = dom = desenho = None
    etapa(f"TIC {tic}: baixando as curvas de luz do TESS (até {SETORES_ESTUDO} setores)")
    try:
        arquivos = baixar_tic(tic, cfg_estudo)
        etapa(f"TIC {tic}: analisando os setores {', '.join(str(a.setor) for a in arquivos)}")
        res = analisar_alvo(f"TIC {tic}", cfg_estudo, [a.setor for a in arquivos], "ls")
        final = res.final
        dom = final.ls.dominante if final and final.ls else None
        desenho = dados_para_desenho(res) if final is not None and final.periodo_adotado else None
        dossie["tess"] = {"disponivel": True, "setores": [a.setor for a in arquivos],
                          "autor_dados": sorted({a.autor for a in arquivos}),
                          "resultado_bruto": res.status, "justificativa_bruta": res.justificativa,
                          "periodo_d": final.periodo_adotado if final else None,
                          "sigma_periodo_d": final.sigma_periodo if final else None,
                          "amplitude": dom.amplitude if dom else None, "snr": dom.snr if dom else None,
                          "baseline_d": final.baseline_d if final else None,
                          "frequencias": ((final.como_dict().get("ls") or {}).get("frequencias") or [])[:12] if final else [],
                          "indicadores": [{"serie": a.rotulo, **i.como_dict()} for a in res.por_setor + res.blocos
                                          for i in a.indicadores] + [{"serie": "geral", **i.como_dict()}
                                                                      for i in res.indicadores_gerais],
                          "desenho": desenho}
        if desenho is not None:
            from argos.fourier import de_resultado
            dossie["tess"]["fourier"] = de_resultado(res)
            try:    # só mede quando a curva tem eclipses estreitos; senão devolve o motivo
                from argos.minimos import de_resultado as minimos_de_resultado
                dossie["tess"]["minimos"] = minimos_de_resultado(res)
            except Exception as e:  # noqa: BLE001 — acessório
                dossie["tess"]["minimos"] = {"medido": False, "motivo": f"falha: {type(e).__name__}: {str(e)[:120]}"}
    except SemDados as e:
        dossie["tess"] = {"disponivel": False, "motivo": str(e)}
    except Exception as e:  # noqa: BLE001 — o estudo segue com os outros instrumentos
        log.exception(f"TIC {tic}: falha na análise do TESS")
        dossie["tess"] = {"disponivel": False, "motivo": f"falha: {type(e).__name__}: {str(e)[:200]}"}

    tem_sinal = res is not None and res.status != "sem_deteccao" and dom is not None
    f0 = dom.frequencia if tem_sinal else None
    meia = cfg.confirmacao.fracao_rayleigh_janela / final.baseline_d if tem_sinal else None
    amp = dom.amplitude if tem_sinal else None

    # ---- catálogos (sempre) -------------------------------------------------
    etapa(f"TIC {tic}: consultando os catálogos de variáveis")
    cruz = None
    try:
        cruz = cruzar(alvo["ra"], alvo["dec"], pm, cfg, tic=tic)
        dossie["catalogos"] = {"completo": cruz.completo, "erro": cruz.erro, "registros_alvo": cruz.registros_alvo,
                               "registros_vizinhos": cruz.registros_vizinhos,
                               "consultas": [{k: q.get(k) for k in ("catalogo", "sucesso", "erro", "n_registros")}
                                             for q in cruz.consultas]}
    except Exception as e:  # noqa: BLE001
        dossie["catalogos"] = {"completo": False, "erro": f"{type(e).__name__}: {str(e)[:200]}",
                               "registros_alvo": [], "registros_vizinhos": [], "consultas": []}

    # ---- vizinhança ---------------------------------------------------------
    etapa(f"TIC {tic}: contando as vizinhas no Gaia DR4")
    viz = None
    try:
        viz = avaliar_origem(consultar_vizinhas(alvo["ra"], alvo["dec"], pm, alvo["tmag"], cfg),
                             pico_a_pico(desenho) if tem_sinal else None)
        dossie["vizinhanca"] = {**{k: viz.get(k) for k in ("avaliado", "n_na_abertura", "n_no_pixel", "capazes",
                                                           "fracao_fluxo_alvo", "amplitude_pico_a_pico", "motivo")},
                                "resumo": resumo_texto(viz)[1]}
    except Exception as e:  # noqa: BLE001
        viz = {"avaliado": False, "motivo": f"consulta ao Gaia DR4 falhou ({type(e).__name__}: {str(e)[:120]})"}
        dossie["vizinhanca"] = {**viz, "resumo": resumo_texto(viz)[1]}

    # ---- outros instrumentos ------------------------------------------------
    def gaia():
        fonte = gaia_dr4_fonte(alvo["ra"], alvo["dec"], pm, alvo["tmag"], cfg)
        if fonte is None:
            return "nenhuma fonte Gaia DR4 na posição"
        dossie["gaia_dr4"] = fonte
        if not fonte["brilho_compativel"]:
            return f"a fonte Gaia mais próxima tem G = {fonte['g_mag']}, incompatível com Tmag = {alvo['tmag']}"
        return serie_gaia_dr4(fonte) or "o Gaia DR4 não tem fotometria por época desta fonte"

    def ztf():
        if alvo["dec"] < cfg.confirmacao.dec_min_ztf:
            return f"fora da cobertura do ZTF (Dec < {cfg.confirmacao.dec_min_ztf:g}°)"
        return serie_ztf(alvo["ra"], alvo["dec"], cfg)

    def neowise():
        # A busca é por posição fixa. Estrela que anda rápido no céu sai do raio de busca ao longo
        # dos 10 anos do NEOWISE, e o que sobra são detecções espúrias (visto na CM Dra, 1,6"/ano).
        if pm is not None and pm > PM_MAX_NEOWISE_MAS_ANO:
            return (f"movimento próprio alto ({pm:.0f} mas/ano): a associação por posição fixa não é "
                    "confiável nos 10 anos do NEOWISE")
        return serie_neowise(alvo["ra"], alvo["dec"])

    fontes = []
    for nome, obter in (("Gaia DR4 (G)", gaia), ("NEOWISE (W1, 3,4 µm)", neowise), ("ZTF", ztf)):
        etapa(f"TIC {tic}: buscando a estrela em {nome}")
        fontes.append(_avaliar(nome, obter, f0, meia, amp, cfg))
    dossie["fontes"] = fontes

    # ---- ficha física e química (catálogos públicos; não entra na leitura da variabilidade) ----
    try:
        from argos.ficha import montar
        dossie["ficha"] = montar(alvo, cfg, final.periodo_adotado if tem_sinal else None,
                                 ao_avancar=lambda t: etapa(f"TIC {tic}: ficha — {t}"))
    except Exception as e:  # noqa: BLE001 — a ficha é complementar: falha aqui não derruba o estudo
        log.exception(f"TIC {tic}: falha ao montar a ficha")
        dossie["ficha"] = {"identificacao": {"encontrada": False, "motivo": f"falha: {type(e).__name__}: {str(e)[:160]}"},
                           "erros_de_acesso": {}}

    # ---- leitura final ------------------------------------------------------
    dossie["leitura"] = _leitura(res, cruz, viz, fontes, decidir_status)
    return dossie


def _leitura(res, cruz, viz, fontes: list[dict], decidir_status) -> dict:
    """Situação em palavras. Usa as mesmas regras da varredura, mas nunca devolve 'candidata_nova'."""
    confirmam = [f["fonte"] for f in fontes if f.get("veredicto") == "confirmado" and f.get("relacao") == "f"]
    negam = [f["fonte"] for f in fontes if f.get("veredicto") == "nao_confirmado"]
    if res is None:
        return {"situacao": "sem_tess", "texto": "Sem curva de luz do TESS para esta estrela: não há período para testar. "
                                                  "As séries dos outros instrumentos estão no dossiê só como registro."}
    if res.status == "sem_deteccao":
        txt = "O TESS não mostra sinal periódico acima dos limiares."
        if cruz is not None and cruz.conhecida:
            txt += " Mesmo assim a estrela consta em catálogo de variáveis: " + cruz.resumo() + "."
        return {"situacao": "sem_deteccao", "texto": txt}
    status, justificativa = decidir_status(res, cruz, None, viz)
    if status == "candidata_nova":
        status = "sinal_sem_registro"
        justificativa += (" Isto NÃO é uma candidata: o estudo não aplica o teste de ruído simulado nem a análise de "
                          "pixels, que a varredura exige antes desse rótulo.")
    justificativa = justificativa.rstrip()
    if not justificativa.endswith("."):
        justificativa += "."
    if confirmam:
        justificativa += f" O mesmo período aparece, de forma independente, em: {', '.join(confirmam)}."
    if negam:
        justificativa += f" Teria sensibilidade para ver o sinal e não viu: {', '.join(negam)}."
    return {"situacao": status, "texto": justificativa, "confirmam": confirmam, "negam": negam}


# ---------------------------------------------------------------------------
# Dossiês gravados (um arquivo por estrela; o mais recente substitui o anterior)
# ---------------------------------------------------------------------------

def gravar_dossie(dossie: dict, pasta) -> "Path":
    import json
    from pathlib import Path

    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    arq = pasta / f"TIC_{dossie['alvo']['tic']}.json"
    arq.write_text(json.dumps(dossie, ensure_ascii=False, default=str), encoding="utf-8")
    return arq


def listar_dossies(pasta) -> list[dict]:
    """Resumo de cada dossiê gravado, do mais recente para o mais antigo."""
    import json
    from pathlib import Path

    itens = []
    for arq in Path(pasta).glob("TIC_*.json"):
        try:
            d = json.loads(arq.read_text(encoding="utf-8"))
            itens.append({"tic": d["alvo"]["tic"], "ra": d["alvo"]["ra"], "dec": d["alvo"]["dec"], "tmag": d["alvo"]["tmag"],
                          "gerado_em": d["gerado_em"], "situacao": d["leitura"]["situacao"],
                          "periodo_d": (d.get("tess") or {}).get("periodo_d")})
        except Exception as e:  # noqa: BLE001 — um arquivo ruim não pode esconder os outros
            log.warning(f"dossiê ilegível {arq.name}: {type(e).__name__}: {e}")
    return sorted(itens, key=lambda x: x["gerado_em"], reverse=True)
