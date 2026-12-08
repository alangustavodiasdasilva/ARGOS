"""Aplica ao banco a análise de pixels feita depois, pela auditoria, nas candidatas que ficaram sem ela.

Uma estrela só deve ficar como `candidata_nova` depois da análise de pixels (regra de 2026-12-07).
Se uma rodada a marcou sem esse teste (código anterior à regra, ou banco vindo de outra máquina) e a
auditoria (research/auditoria_atribuicao.py) analisou os pixels DESSA MESMA análise, este script
aplica a regra de sempre (`argos.varredura.aplicar_pixels`) e grava o resultado na análise.

Só mexe em análise cujo `resultados_json` não tem "pixels" e cujo id é o que a auditoria examinou.
Uso: python deploy/github/aplicar_auditoria.py <argos.db> <pasta_da_auditoria>
"""
from __future__ import annotations

import json
import sqlite3
import sys
from pathlib import Path

from argos.varredura import aplicar_pixels


def main() -> None:
    db, pasta = Path(sys.argv[1]), Path(sys.argv[2])
    con = sqlite3.connect(db)
    mudadas = 0
    for aid, tic, status, just, res_json in con.execute(
            "SELECT id, tic, status, justificativa, resultados_json FROM analises WHERE status='candidata_nova' "
            "AND id IN (SELECT MAX(id) FROM analises GROUP BY tic)").fetchall():
        res = json.loads(res_json or "{}")
        arq = pasta / f"TIC_{tic}.json"
        if res.get("pixels") is not None or not arq.exists():
            continue
        aud = json.loads(arq.read_text(encoding="utf-8"))
        pix = aud.get("pixels")
        if aud.get("analise_id") != aid or not pix or not pix.get("veredito"):
            continue
        novo, nova_just = aplicar_pixels(status, just, pix)
        res["pixels"] = pix
        res["pixels_origem"] = "auditoria de atribuição (feita depois da rodada que analisou a estrela)"
        con.execute("UPDATE analises SET status=?, justificativa=?, resultados_json=? WHERE id=?",
                    (novo, nova_just, json.dumps(res, ensure_ascii=False, default=str), aid))
        nivel = {"pixels_no_alvo": "informativo", "pixels_inconclusivo": "medio"}.get(pix["veredito"], "alto")
        con.execute("INSERT INTO indicadores (analise_id, serie, codigo, nivel, descricao, valores_json) VALUES (?,?,?,?,?,?)",
                    (aid, "pixels", pix["veredito"], nivel, "Análise de pixels (auditoria): " + (pix.get("motivo") or ""), "{}"))
        mudadas += 1
        print(f"TIC {tic} (análise {aid}): {pix['veredito']} -> {status} vira {novo}")
    con.commit()
    print(f"{mudadas} candidata(s) revista(s) com a análise de pixels da auditoria")


if __name__ == "__main__":
    main()
