"""Cruzamento com catálogos de variabilidade (via VizieR).

Pergunta respondida: "já existe um REGISTRO DE VARIABILIDADE para esta estrela
(ou para uma vizinha que cai na mesma abertura fotométrica)?"

Distinções importantes:
- Estar num catálogo de estrelas (Gaia, TIC) ≠ estar catalogada como variável.
  Por isso consultamos apenas tabelas de VARIÁVEIS.
- Consulta que falha ≠ ausência de registro. Qualquer falha marca o cruzamento
  como incompleto, e o alvo não pode ser classificado como candidata nova.
- Uma variável conhecida a 30" do alvo não é "o alvo", mas cai dentro da abertura
  do TESS (pixel de 21") e pode ser a verdadeira origem do sinal.

Catálogos (IDs e colunas verificados com consultas reais em 2026-12-07):
- VizieR: tabelas do dicionário CATALOGOS, todas numa única requisição.
- NASA Exoplanet Archive, tabela `toi` (serviço TAP): estrela com TOI já foi
  apontada como objeto de interesse (trânsito, binária eclipsante...) e não é
  uma "variável nova". Colunas usadas: tid (TIC), toidisplay, tfopwg_disp
  (disposição: CP, KP, PC, APC, FP, FA), pl_orbper (dias), ra, dec (graus).
"""

from __future__ import annotations

import csv
import io
import time
from dataclasses import dataclass, field

import numpy as np

from argos.config import Config
from argos.db import agora
from argos.logs import obter_logger

log = obter_logger("crossmatch")

# id VizieR → (descrição, coluna de nome/ID, coluna de tipo, coluna de período em dias)
CATALOGOS: dict[str, tuple[str, str, str | None, str | None]] = {
    "B/vsx/vsx": ("VSX/AAVSO — International Variable Star Index", "Name", "Type", "Period"),
    "I/358/vclassre": ("Gaia DR3 — classificação de variáveis (Rimoldini+ 2023)", "Source", "Class", None),
    "II/366/catv2021": ("ASAS-SN — catálogo de variáveis", "ID", "Type", "Per"),
    "J/ApJS/249/18/table2": ("ZTF — variáveis periódicas (Chen+ 2020)", "ID", "Type", "Per"),
    "J/AJ/156/241/table4": ("ATLAS — variáveis (Heinze+ 2018)", "ATOID", None, "fp-LSper"),
    "J/ApJS/258/16/tess-ebs": ("TESS — binárias eclipsantes, setores 1–26 (Prša+ 2022)", "TIC", None, "Per"),
    # TESS-SVC (Fetherolf+ 2023, ApJS 268, 4): cadência de 2 min, setores 1–26. Três tabelas,
    # uma por tipo de ajuste. Na table2 há dois períodos (P1 e P2); guardamos o do pico principal.
    "J/ApJS/268/4/table1": ("TESS-SVC — variáveis, ajuste de 1 senoide (Fetherolf+ 2023)", "TIC", None, "Pvar"),
    "J/ApJS/268/4/table2": ("TESS-SVC — variáveis, ajuste de 2 senoides (Fetherolf+ 2023)", "TIC", None, "P1"),
    "J/ApJS/268/4/table3": ("TESS-SVC — variáveis, autocorrelação (Fetherolf+ 2023)", "TIC", None, "Pvar"),
}
# Gaia DR4 (publicado em 2026-12-02) ainda não estava no VizieR em 2026-12-07;
# deve ser acrescentado aqui quando disponível.
EPOCA_GAIA_MENOS_J2000_ANOS = 16.0

# Lista de TOIs: não vem do VizieR; é uma consulta à parte (ver `_consultar_toi`).
CATALOGO_TOI = "NASA Exoplanet Archive — TOI"
COLUNAS_TOI = ("tid", "toidisplay", "tfopwg_disp", "pl_orbper", "ra", "dec")
# Total de catálogos consultados por alvo (para mensagens ao usuário).
N_CATALOGOS = len(CATALOGOS) + 1


@dataclass
class ResultadoCruzamento:
    completo: bool                       # todas as consultas obrigatórias tiveram sucesso
    servidor: str | None
    consultas: list[dict] = field(default_factory=list)       # uma por catálogo (formato do banco)
    registros_alvo: list[dict] = field(default_factory=list)   # variabilidade catalogada na posição do alvo
    registros_vizinhos: list[dict] = field(default_factory=list)
    raio_match_arcsec: float = 0.0
    erro: str | None = None

    @property
    def conhecida(self) -> bool:
        return bool(self.registros_alvo)

    def resumo(self) -> str:
        if not self.completo:
            return f"cruzamento incompleto ({self.erro})"
        if self.registros_alvo:
            r = self.registros_alvo[0]
            return (f"variabilidade já catalogada: {r['catalogo']} '{r['nome']}' tipo {r['tipo']} "
                    f"P={r['periodo_d']} d a {r['sep_arcsec']:.1f}\"")
        if self.registros_vizinhos:
            r = self.registros_vizinhos[0]
            return (f"sem registro no alvo, mas há variável catalogada a {r['sep_arcsec']:.1f}\" "
                    f"({r['catalogo']} '{r['nome']}')")
        return f"nenhum registro de variabilidade em {len(self.consultas)} catálogos"


def _valor(linha, coluna):
    if coluna is None or coluna not in linha.colnames:
        return None
    v = linha[coluna]
    if np.ma.is_masked(v):
        return None
    if isinstance(v, (np.floating, float)):
        return float(v) if np.isfinite(v) else None
    if isinstance(v, np.integer):
        return int(v)
    return str(v).strip() or None


# ---------------------------------------------------------------------------
# VizieR
# ---------------------------------------------------------------------------

def _consultar_vizier(coord, raio_busca_arcsec: float, cc):
    """Uma requisição com todas as tabelas. Devolve (tabelas, servidor, erro); servidor None = falha."""
    import astropy.units as u
    from astroquery.vizier import Vizier

    tabelas, servidor, ultimo_erro = None, None, None
    for srv in cc.servidores_vizier:
        for tentativa in range(cc.tentativas):
            try:
                v = Vizier(columns=["**", "_r"], row_limit=50)
                v.VIZIER_SERVER = srv
                tabelas = v.query_region(coord, radius=raio_busca_arcsec * u.arcsec, catalog=list(CATALOGOS))
                if tabelas is None:
                    raise RuntimeError("resposta vazia do servidor")
                servidor = srv
                break
            except Exception as e:  # noqa: BLE001
                ultimo_erro = f"{srv}: {type(e).__name__}: {str(e)[:150]}"
                log.warning(f"VizieR falhou ({ultimo_erro}), tentativa {tentativa + 1}/{cc.tentativas}")
                time.sleep(cc.intervalo_s * (tentativa + 1))
        if servidor:
            break
    return tabelas, servidor, ultimo_erro


def _registros_vizier(cid: str, tabela) -> list[dict]:
    import astropy.units as u

    _, c_nome, c_tipo, c_per = CATALOGOS[cid]
    seps = tabela["_r"].quantity.to(u.arcsec).value if tabela["_r"].unit else np.asarray(tabela["_r"], float)
    registros = [{"catalogo": cid, "nome": _valor(linha, c_nome), "tipo": _valor(linha, c_tipo),
                  "periodo_d": _valor(linha, c_per), "sep_arcsec": float(sep)} for linha, sep in zip(tabela, seps)]
    registros.sort(key=lambda r: r["sep_arcsec"])
    return registros


# ---------------------------------------------------------------------------
# TOIs (NASA Exoplanet Archive, TAP)
# ---------------------------------------------------------------------------

def _separacao_arcsec(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    """Separação angular (haversine), em segundos de arco. Entradas em graus."""
    a1, d1, a2, d2 = np.radians([ra1, dec1, ra2, dec2])
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a2 - a1) / 2) ** 2
    return float(np.degrees(2 * np.arcsin(np.sqrt(min(1.0, h)))) * 3600.0)


def _adql_toi(ra: float, dec: float, raio_arcsec: float, tic: int | None) -> str:
    """Consulta à tabela `toi`: pelo TIC (se conhecido) OU por uma caixa em torno da posição.

    Usa-se caixa (BETWEEN) e não CONTAINS/CIRCLE porque, em 2026-12-07, o firewall
    do serviço bloqueava (HTTP 403) consultas com funções geométricas do ADQL.
    A separação exata é calculada depois, em `_normalizar_toi`.
    """
    r = raio_arcsec / 3600.0
    d0, d1 = max(-90.0, dec - r), min(90.0, dec + r)
    caixa = f"dec between {d0:.6f} and {d1:.6f}"
    if max(abs(d0), abs(d1)) < 89.9:
        dra = r / np.cos(np.radians(max(abs(d0), abs(d1))))
        a0, a1 = ra - dra, ra + dra
        if dra >= 180.0:
            pass                                  # caixa cobre todas as ascensões retas
        elif a0 < 0.0:                            # caixa atravessa RA = 0
            caixa += f" and (ra >= {a0 + 360.0:.6f} or ra <= {a1:.6f})"
        elif a1 >= 360.0:
            caixa += f" and (ra >= {a0:.6f} or ra <= {a1 - 360.0:.6f})"
        else:
            caixa += f" and ra between {a0:.6f} and {a1:.6f}"
    onde = f"tid={int(tic)} or ({caixa})" if tic is not None else caixa
    return f"select {','.join(COLUNAS_TOI)} from toi where {onde}"


def _buscar_toi(adql: str, cc) -> list[dict]:
    """Executa a consulta no TAP e devolve as linhas como dicionários de texto.

    Levanta exceção em qualquer resposta que não seja um CSV com as colunas
    esperadas (erro HTTP, página de bloqueio, VOTable de erro): falha ≠ "sem TOI".
    """
    import requests

    resp = requests.get(cc.url_tap_exoplanetas, params={"query": adql, "format": "csv"}, timeout=cc.timeout_toi_s)
    resp.raise_for_status()
    leitor = csv.DictReader(io.StringIO(resp.text))
    if not leitor.fieldnames or set(COLUNAS_TOI) - set(leitor.fieldnames):
        raise RuntimeError(f"resposta inesperada do serviço: {resp.text[:100]!r}")
    return list(leitor)


def _normalizar_toi(linha: dict, ra: float, dec: float) -> dict:
    """Linha da tabela `toi` → registro no mesmo formato dos catálogos do VizieR (+ campo `tic`)."""
    def _num(chave):
        try:
            x = float(linha.get(chave) or "nan")
        except ValueError:
            return None
        return x if np.isfinite(x) else None

    tid, ra_t, dec_t = _num("tid"), _num("ra"), _num("dec")
    disp = (linha.get("tfopwg_disp") or "").strip()
    sep = _separacao_arcsec(ra, dec, ra_t, dec_t) if ra_t is not None and dec_t is not None else None
    return {"catalogo": CATALOGO_TOI, "nome": (linha.get("toidisplay") or "").strip() or None,
            "tipo": f"TOI/{disp}" if disp else "TOI", "periodo_d": _num("pl_orbper") or None,
            "sep_arcsec": sep, "tic": int(tid) if tid is not None else None}


def _toi_e_do_alvo(r: dict, tic: int | None, raio_match_arcsec: float) -> bool:
    """O TOI pertence ao alvo se tem o mesmo TIC; sem TIC (ou TIC diferente), decide a posição."""
    if tic is not None and r["tic"] is not None:
        return r["tic"] == int(tic)
    return r["sep_arcsec"] is not None and r["sep_arcsec"] <= raio_match_arcsec


def _consultar_toi(ra: float, dec: float, tic: int | None, raio_busca_arcsec: float, raio_match_arcsec: float,
                   cc) -> tuple[dict, list[dict], list[dict]]:
    """Devolve (consulta no formato do banco, registros do alvo, registros de vizinhas)."""
    from urllib.parse import urlsplit

    servidor = urlsplit(cc.url_tap_exoplanetas).netloc or cc.url_tap_exoplanetas
    adql = _adql_toi(ra, dec, raio_busca_arcsec, tic)
    linhas, erro = None, None
    for tentativa in range(cc.tentativas):
        try:
            linhas = _buscar_toi(adql, cc)
            break
        except Exception as e:  # noqa: BLE001
            erro = f"{servidor}: {type(e).__name__}: {str(e)[:150]}"
            log.warning(f"Consulta de TOIs falhou ({erro}), tentativa {tentativa + 1}/{cc.tentativas}")
            time.sleep(cc.intervalo_s * (tentativa + 1))
    if linhas is None:
        return ({"catalogo": CATALOGO_TOI, "servidor": None, "consultado_em": agora(), "sucesso": False,
                 "erro": erro}, [], [])

    alvo, vizinhos = [], []
    for r in (_normalizar_toi(linha, ra, dec) for linha in linhas):
        if _toi_e_do_alvo(r, tic, raio_match_arcsec):
            if r["sep_arcsec"] is None:               # mesmo TIC, linha sem posição: é o próprio alvo
                r["sep_arcsec"] = 0.0
            alvo.append(r)
        elif r["sep_arcsec"] is not None and r["sep_arcsec"] <= raio_busca_arcsec:   # descarta os cantos da caixa
            vizinhos.append(r)
    registros = sorted(alvo + vizinhos, key=lambda r: r["sep_arcsec"])
    consulta = {"catalogo": CATALOGO_TOI, "servidor": servidor, "consultado_em": agora(), "sucesso": True,
                "n_registros": len(registros),
                "sep_minima_arcsec": registros[0]["sep_arcsec"] if registros else None, "registros": registros}
    return consulta, alvo, vizinhos


# ---------------------------------------------------------------------------
# Cruzamento
# ---------------------------------------------------------------------------

def cruzar(ra: float, dec: float, pm_total_mas_ano: float | None, cfg: Config,
           tic: int | None = None) -> ResultadoCruzamento:
    """Consulta o VizieR (todas as tabelas numa única requisição) e a lista de TOIs.

    Raio de busca = vizinhança (abertura TESS). Um registro pertence ao ALVO se
    sep ≤ raio_match + movimento próprio × 16 anos (as posições de alguns
    catálogos estão na época 2016 do Gaia; as do TIC, em 2000). Para os TOIs,
    se `tic` é informado, o próprio TIC decide (a posição só serve às vizinhas).

    Falha de QUALQUER dos dois serviços deixa o cruzamento incompleto; os
    registros obtidos do serviço que respondeu são mantidos.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    cc = cfg.catalogos
    pm = pm_total_mas_ano if pm_total_mas_ano and np.isfinite(pm_total_mas_ano) else 0.0
    raio_match = cc.raio_match_arcsec + pm * 1e-3 * EPOCA_GAIA_MENOS_J2000_ANOS
    raio_busca = max(cc.raio_vizinhanca_arcsec, raio_match)

    tabelas, servidor, erro_vizier = _consultar_vizier(SkyCoord(ra * u.deg, dec * u.deg), raio_busca, cc)
    time.sleep(cc.intervalo_s)   # limite de requisições
    consulta_toi, toi_alvo, toi_vizinhos = _consultar_toi(ra, dec, tic, raio_busca, raio_match, cc)
    time.sleep(cc.intervalo_s)

    erros = [e for e in (erro_vizier if servidor is None else None, consulta_toi.get("erro")) if e]
    res = ResultadoCruzamento(completo=not erros, servidor=servidor, raio_match_arcsec=raio_match,
                              erro="; ".join(erros) or None)
    quando = agora()
    if servidor is None:
        res.consultas = [{"catalogo": i, "servidor": None, "consultado_em": quando, "sucesso": False,
                          "erro": erro_vizier} for i in CATALOGOS]
    else:
        devolvidas = {nome: tabelas[nome] for nome in tabelas.keys()}
        for cid in CATALOGOS:
            t = devolvidas.get(cid)
            registros = _registros_vizier(cid, t) if t is not None else []
            res.consultas.append({"catalogo": cid, "servidor": servidor, "consultado_em": quando, "sucesso": True,
                                  "n_registros": len(registros),
                                  "sep_minima_arcsec": registros[0]["sep_arcsec"] if registros else None,
                                  "registros": registros})
            for r in registros:
                (res.registros_alvo if r["sep_arcsec"] <= raio_match else res.registros_vizinhos).append(r)
    res.consultas.append(consulta_toi)
    res.registros_alvo.extend(toi_alvo)
    res.registros_vizinhos.extend(toi_vizinhos)
    # VSX primeiro; TOIs por último (um catálogo de variáveis descreve melhor o sinal do que a lista de TOIs).
    res.registros_alvo.sort(key=lambda r: (r["catalogo"] != "B/vsx/vsx", r["catalogo"] == CATALOGO_TOI, r["sep_arcsec"]))
    res.registros_vizinhos.sort(key=lambda r: r["sep_arcsec"])
    return res


def comparar_periodo(p_medido: float, p_catalogo: float | None, tolerancia_rel: float = 0.01) -> str | None:
    """Relação entre o período medido e o catalogado: 'igual', 'metade', 'dobro' ou 'diferente'."""
    if not p_catalogo or not p_medido or p_catalogo <= 0:
        return None
    razao = p_medido / p_catalogo
    for nome, alvo in (("igual", 1.0), ("metade", 0.5), ("dobro", 2.0)):
        if abs(razao - alvo) / alvo < tolerancia_rel:
            return nome
    return "diferente"
