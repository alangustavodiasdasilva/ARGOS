"""Uma rodada de varredura autônoma com hora para acabar (GitHub Actions).

Roda `modo_autonomo` até o tempo acabar; a estrela em andamento sempre termina (a pausa é
cooperativa, a mesma do painel), então nada fica pela metade. No fim, consolida o banco num
arquivo só para ele poder ser guardado entre uma rodada e outra.

Uso: python deploy/github/rodada.py --minutos 300
"""
from __future__ import annotations

import argparse
import time

from argos.config import carregar_config
from argos.db import abrir
from argos.logs import configurar_logs
from argos.varredura import modo_autonomo


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--minutos", type=float, default=300.0)
    minutos = ap.parse_args().minutos
    cfg = carregar_config()
    configurar_logs(cfg.diretorio_dados / "logs")
    banco = abrir(cfg)
    antes = banco.con.execute("SELECT COUNT(*) FROM analises").fetchone()[0]
    fim = time.time() + minutos * 60
    try:
        r = modo_autonomo(banco, cfg, deve_parar=lambda: time.time() > fim,
                          ao_processar=lambda tic, status: print(f"TIC {tic}: {status}", flush=True))
        print(f"Rodada: {r.processados} alvos, {r.erros} erros, {r.sem_dados} sem dados, por situação {r.por_status}")
    finally:
        depois = banco.con.execute("SELECT COUNT(*) FROM analises").fetchone()[0]
        print(f"Análises no banco: {antes} -> {depois}")
        banco.con.execute("PRAGMA wal_checkpoint(TRUNCATE)")
        banco.fechar()


if __name__ == "__main__":
    main()
