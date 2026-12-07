"""Reprocessa, com o código atual, todas as estrelas cuja análise mais recente tem sinal.

Uso: depois de uma correção no detector ou nas regras, para que o banco não guarde
resultados produzidos pela versão anterior. O histórico é preservado: cada
reprocessamento vira uma análise nova, e a antiga continua no banco.

    python research/reprocessar_com_sinal.py
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

from argos.config import carregar_config
from argos.db import abrir
from argos.varredura import processar_alvo


def main() -> None:
    cfg = carregar_config()
    banco = abrir(cfg)
    banco.recuperar_interrompidos()
    antes = {r["tic"]: (r["status"], r["amplitude"], r["periodo_d"]) for r in banco.ultimas_analises()
             if r["status"] != "sem_deteccao"}
    print(f"{len(antes)} estrela(s) com sinal a reprocessar", flush=True)
    for tic, (st0, amp0, p0) in sorted(antes.items()):
        try:
            st1 = processar_alvo(banco, tic, cfg)
            r = banco.con.execute("SELECT amplitude, periodo_d, snr FROM analises WHERE tic=? ORDER BY id DESC LIMIT 1",
                                  (tic,)).fetchone()
            amp1, p1 = r["amplitude"], r["periodo_d"]
            fmt = lambda a: "—" if a is None else f"{a * 1e6:.0f} ppm"   # noqa: E731
            fp = lambda p: "—" if p is None else f"{p:.5f} d"            # noqa: E731
            mudou = " <-- mudou" if (st0 != st1 or (amp0 and amp1 and abs(amp1 / amp0 - 1) > 0.2)) else ""
            print(f"TIC {tic}: {st0} -> {st1} | amplitude {fmt(amp0)} -> {fmt(amp1)} | P {fp(p0)} -> {fp(p1)}{mudou}", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"TIC {tic}: ERRO {type(e).__name__}: {e}", flush=True)
    banco.progresso(None)
    print("situação final:", banco.contagem_status())


if __name__ == "__main__":
    main()
