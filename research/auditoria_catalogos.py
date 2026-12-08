"""Auditoria: período medido pelo ARGOS no TESS × período publicado nos catálogos.

Para cada estrela cuja análise mais recente é `conhecida`, compara o período adotado com o de
cada registro de catálogo na posição do alvo. Não consulta a rede: usa só o que a varredura já
gravou no banco. Serve para responder, com dados, à pergunta do piloto: com que frequência um
período de catálogo discorda do que o TESS mostra?

Relações: igual (±1%), metade, dobro, terço, triplo, diferente. Períodos medidos com poucos
ciclos (indicador `poucos_ciclos`) são marcados, porque a discordância pode ser só falta de
resolução dos dados e não erro do catálogo.

Saída: docs/auditoria_catalogos.csv e um resumo no terminal.
Uso: python research/auditoria_catalogos.py
"""
from __future__ import annotations

import csv
import json
import sqlite3
from collections import Counter

from argos.config import RAIZ_PROJETO, carregar_config

RELACOES = (("igual", 1.0), ("metade", 0.5), ("dobro", 2.0), ("terço", 1 / 3), ("triplo", 3.0))
TOLERANCIA = 0.01


def relacao(p_medido: float, p_catalogo: float) -> str:
    r = p_medido / p_catalogo
    for nome, alvo in RELACOES:
        if abs(r - alvo) / alvo < TOLERANCIA:
            return nome
    return "diferente"


def main() -> None:
    cfg = carregar_config()
    con = sqlite3.connect(f"file:{(cfg.diretorio_dados / 'argos.db').as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    linhas = []
    sem_periodo = Counter()
    n_estrelas = 0
    for a in con.execute("SELECT an.id, an.tic, an.periodo_d, an.sigma_periodo_d, an.setores, an.resultados_json, al.tmag "
                         "FROM analises an JOIN alvos al ON al.tic=an.tic WHERE an.status='conhecida' "
                         "AND an.id IN (SELECT MAX(id) FROM analises GROUP BY tic) ORDER BY an.tic"):
        n_estrelas += 1
        res = json.loads(a["resultados_json"])
        poucos = bool(con.execute("SELECT 1 FROM indicadores WHERE analise_id=? AND codigo='poucos_ciclos'", (a["id"],)).fetchone())
        for reg in (res.get("cruzamento") or {}).get("registros_alvo", []):
            pc = reg.get("periodo_d")
            if not pc or not a["periodo_d"]:
                sem_periodo[reg["catalogo"]] += 1
                continue
            linhas.append({"tic": a["tic"], "tmag": a["tmag"], "setores": a["setores"], "periodo_argos_d": a["periodo_d"],
                           "sigma_argos_d": a["sigma_periodo_d"], "poucos_ciclos": poucos, "catalogo": reg["catalogo"],
                           "nome": reg.get("nome"), "tipo": reg.get("tipo"), "periodo_catalogo_d": pc,
                           "razao": a["periodo_d"] / pc, "relacao": relacao(a["periodo_d"], pc)})
    saida = RAIZ_PROJETO / "docs" / "auditoria_catalogos.csv"
    if linhas:
        with saida.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(linhas[0]))
            w.writeheader(); w.writerows(linhas)
    print(f"{n_estrelas} estrelas 'conhecida'; {len(linhas)} comparações de período; registros sem período: {dict(sem_periodo)}")
    for cat in sorted({l["catalogo"] for l in linhas}):
        sub = [l for l in linhas if l["catalogo"] == cat]
        print(f"\n{cat}: {len(sub)} comparações -> {dict(Counter(l['relacao'] for l in sub))}")
        for l in sub:
            if l["relacao"] != "igual":
                aviso = " [poucos ciclos]" if l["poucos_ciclos"] else ""
                print(f"   TIC {l['tic']} ({l['nome']}, tipo {l['tipo']}): ARGOS {l['periodo_argos_d']:.5f} d × catálogo "
                      f"{l['periodo_catalogo_d']} d -> {l['relacao']} (razão {l['razao']:.3f}){aviso}")
    print(f"\nGravado {saida}" if linhas else "\nNenhuma comparação possível")


if __name__ == "__main__":
    main()
