"""Logging estruturado (JSON lines em arquivo + texto legível no console)."""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone
from pathlib import Path


class FormatadorJSON(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        dados = {
            "ts": datetime.fromtimestamp(record.created, tz=timezone.utc).isoformat(),
            "nivel": record.levelname,
            "modulo": record.name,
            "msg": record.getMessage(),
        }
        extra = getattr(record, "dados", None)
        if extra:
            dados["dados"] = extra
        if record.exc_info:
            dados["excecao"] = self.formatException(record.exc_info)
        return json.dumps(dados, ensure_ascii=False, default=str)


def configurar_logs(diretorio: Path | None = None, nivel: int = logging.INFO) -> None:
    raiz = logging.getLogger("argos")
    if raiz.handlers:
        return
    raiz.setLevel(nivel)
    console = logging.StreamHandler()
    console.setFormatter(logging.Formatter("%(levelname)s %(name)s: %(message)s"))
    raiz.addHandler(console)
    if diretorio is not None:
        diretorio.mkdir(parents=True, exist_ok=True)
        arquivo = logging.FileHandler(diretorio / "argos.jsonl", encoding="utf-8")
        arquivo.setFormatter(FormatadorJSON())
        raiz.addHandler(arquivo)


def obter_logger(nome: str) -> logging.Logger:
    return logging.getLogger(f"argos.{nome}")
