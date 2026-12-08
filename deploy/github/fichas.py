"""Monta a ficha física e química (argos.ficha) das estrelas COM SINAL da varredura.

A ficha custa ~15 consultas e ~35 s por estrela, por isso não é feita para as milhares de
estrelas sem sinal nem dentro da varredura: roda à parte, só para as que têm período medido
(conhecida, contaminada, duvidosa, candidata). Incremental: quem já tem arquivo é pulado.
Uma ficha cuja identificação no Gaia falhou por erro de acesso não é gravada (tenta de novo).

Uso: python deploy/github/fichas.py <argos.db> <pasta_das_fichas> [--max N] [--minutos M]
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import time
from pathlib import Path


def main() -> None:
    from argos.config import carregar_config
    from argos.ficha import montar
    from argos.logs import configurar_logs

    ap = argparse.ArgumentParser()
    ap.add_argument("db", type=Path)
    ap.add_argument("pasta", type=Path)
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--minutos", type=float, default=300.0)
    a = ap.parse_args()
    cfg = carregar_config()
    configurar_logs(cfg.diretorio_dados / "logs")
    a.pasta.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(f"file:{a.db.as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    alvos = [dict(r) for r in con.execute(
        "SELECT al.tic, al.ra, al.dec, al.tmag, al.teff, al.logg, al.pmra, al.pmdec, an.periodo_d, an.status "
        "FROM analises an JOIN alvos al ON al.tic = an.tic WHERE an.status != 'sem_deteccao' AND an.periodo_d IS NOT NULL "
        "AND al.ra IS NOT NULL AND an.id IN (SELECT MAX(id) FROM analises GROUP BY tic) ORDER BY al.tmag")]
    pend = [x for x in alvos if not (a.pasta / f"TIC_{x['tic']}.json").exists()]
    print(f"{len(alvos)} estrelas com sinal; {len(pend)} sem ficha")
    fim, feitas = time.time() + a.minutos * 60, 0
    for x in pend:
        if (a.max is not None and feitas >= a.max) or time.time() > fim:
            break
        t0 = time.time()
        try:
            f = montar(x, cfg, x["periodo_d"])
        except Exception as e:  # noqa: BLE001 — uma estrela com problema não para as outras
            print(f"TIC {x['tic']}: falhou ({type(e).__name__}: {str(e)[:120]})", flush=True)
            continue
        ident = f.get("identificacao") or {}
        if not ident.get("encontrada") and "falhou" in (ident.get("motivo") or ""):
            print(f"TIC {x['tic']}: Gaia fora do ar, fica para a próxima", flush=True)
            continue
        f["tic"], f["status_na_varredura"] = x["tic"], x["status"]
        (a.pasta / f"TIC_{x['tic']}.json").write_text(json.dumps(f, ensure_ascii=False, default=str), encoding="utf-8")
        feitas += 1
        print(f"TIC {x['tic']}: ficha em {time.time() - t0:.0f} s; erros de acesso: {list(f.get('erros_de_acesso', {})) or 'nenhum'}", flush=True)
    print(f"{feitas} ficha(s) nova(s)")


if __name__ == "__main__":
    main()
