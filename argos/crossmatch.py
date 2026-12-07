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
"""

from __future__ import annotations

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
}
# Gaia DR4 (publicado em 2026-12-02) ainda não estava no VizieR em 2026-12-07;
# deve ser acrescentado aqui quando disponível.
EPOCA_GAIA_MENOS_J2000_ANOS = 16.0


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


def cruzar(ra: float, dec: float, pm_total_mas_ano: float | None, cfg: Config) -> ResultadoCruzamento:
    """Consulta todos os catálogos numa única requisição (gentil com o servidor).

    Raio de busca = vizinhança (abertura TESS). Um registro pertence ao ALVO se
    sep ≤ raio_match + movimento próprio × 16 anos (as posições de alguns
    catálogos estão na época 2016 do Gaia; as do TIC, em 2000).
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.vizier import Vizier

    cc = cfg.catalogos
    pm = pm_total_mas_ano if pm_total_mas_ano and np.isfinite(pm_total_mas_ano) else 0.0
    raio_match = cc.raio_match_arcsec + pm * 1e-3 * EPOCA_GAIA_MENOS_J2000_ANOS
    raio_busca = max(cc.raio_vizinhanca_arcsec, raio_match)
    coord = SkyCoord(ra * u.deg, dec * u.deg)
    ids = list(CATALOGOS)

    tabelas, servidor, ultimo_erro = None, None, None
    for srv in cc.servidores_vizier:
        for tentativa in range(cc.tentativas):
            try:
                v = Vizier(columns=["**", "_r"], row_limit=50)
                v.VIZIER_SERVER = srv
                tabelas = v.query_region(coord, radius=raio_busca * u.arcsec, catalog=ids)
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
    time.sleep(cc.intervalo_s)   # limite de requisições

    quando = agora()
    if servidor is None:
        consultas = [{"catalogo": i, "servidor": None, "consultado_em": quando, "sucesso": False,
                      "erro": ultimo_erro} for i in ids]
        return ResultadoCruzamento(completo=False, servidor=None, consultas=consultas,
                                   raio_match_arcsec=raio_match, erro=ultimo_erro)

    res = ResultadoCruzamento(completo=True, servidor=servidor, raio_match_arcsec=raio_match)
    devolvidas = {nome: tabelas[nome] for nome in tabelas.keys()}
    for cid, (descricao, c_nome, c_tipo, c_per) in CATALOGOS.items():
        t = devolvidas.get(cid)
        registros = []
        if t is not None:
            seps = t["_r"].quantity.to(u.arcsec).value if t["_r"].unit else np.asarray(t["_r"], float)
            for linha, sep in zip(t, seps):
                registros.append({"catalogo": cid, "nome": _valor(linha, c_nome), "tipo": _valor(linha, c_tipo),
                                  "periodo_d": _valor(linha, c_per), "sep_arcsec": float(sep)})
            registros.sort(key=lambda r: r["sep_arcsec"])
        res.consultas.append({"catalogo": cid, "servidor": servidor, "consultado_em": quando, "sucesso": True,
                              "n_registros": len(registros),
                              "sep_minima_arcsec": registros[0]["sep_arcsec"] if registros else None,
                              "registros": registros})
        for r in registros:
            (res.registros_alvo if r["sep_arcsec"] <= raio_match else res.registros_vizinhos).append(r)
    res.registros_alvo.sort(key=lambda r: (r["catalogo"] != "B/vsx/vsx", r["sep_arcsec"]))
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
