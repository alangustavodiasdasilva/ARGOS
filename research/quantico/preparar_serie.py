"""Reduz uma curva de luz real do TESS a 2^n amostras igualmente espaçadas, para o experimento
quântico (research/quantico/periodo_qft.py). Roda no ambiente normal do ARGOS.

Um registrador de n qubits guarda 2^n amplitudes; por isso a curva de ~17 mil pontos tem de ser
reduzida a 32, 64 ou 128. Pega-se o primeiro trecho contínuo com `--duracao` dias e toma-se a
média em 2^n caixas de tempo iguais. A duração é fixada ANTES e não depende do período: escolher
o trecho como um número inteiro de ciclos do período já conhecido faria o pico cair exatamente
numa caixa de frequência e o "acerto" seria circular (erro cometido na primeira versão). A média em caixas é um filtro
passa-baixa: sinais mais rápidos que a caixa somem. Nada é interpolado.

Uso: python research/quantico/preparar_serie.py --tic 357132618 --qubits 6 --duracao 0.75 --saida serie.json
"""
from __future__ import annotations

import argparse
import json

import numpy as np


def main() -> None:
    from argos.config import carregar_config
    from argos.download import baixar_tic
    from argos.pipeline import analisar_alvo

    ap = argparse.ArgumentParser()
    ap.add_argument("--tic", type=int, required=True)
    ap.add_argument("--qubits", type=int, default=6)
    ap.add_argument("--duracao", type=float, default=0.75, help="duração do trecho, em dias (não depende do período)")
    ap.add_argument("--saida", required=True)
    a = ap.parse_args()
    cfg = carregar_config()
    arqs = baixar_tic(a.tic, cfg)
    res = analisar_alvo(f"TIC {a.tic}", cfg, [x.setor for x in arqs], "ls")
    p = res.final.periodo_adotado
    t, y, _ = res.curvas_pdc[res.final.setores[0]].series_analise()
    n = 2 ** a.qubits
    dur = a.duracao
    # primeiro trecho de duração `dur` sem lacuna maior que 5 cadências
    cad = float(np.median(np.diff(t)))
    ini = None
    for i in range(0, t.size, 50):
        j = np.searchsorted(t, t[i] + dur)
        if j < t.size and np.max(np.diff(t[i:j + 1])) < 5 * cad:
            ini = i
            break
    if ini is None:
        raise SystemExit("não há trecho contínuo com essa duração")
    t0 = t[ini]
    idx = np.floor((t - t0) / dur * n).astype(int)
    amostras = [float(np.mean(y[idx == k])) for k in range(n)]
    if any(not np.isfinite(v) for v in amostras):
        raise SystemExit("alguma caixa ficou sem pontos: use menos qubits ou mais ciclos")
    json.dump({"tic": a.tic, "setor": int(res.final.setores[0]), "periodo_argos_d": float(p),
               "sigma_periodo_argos_d": float(res.final.sigma_periodo), "n_pontos_originais": int(t.size),
               "qubits": a.qubits, "n_amostras": n, "duracao_d": float(dur), "passo_d": float(dur / n),
               "ciclos_no_trecho": float(dur / p), "t_inicio_btjd": float(t0), "fluxo": amostras},
              open(a.saida, "w", encoding="utf-8"))
    print(f"TIC {a.tic}: P(ARGOS) = {p:.6f} d; {n} amostras em {dur:.4f} d (passo {dur / n * 1440:.1f} min) gravadas em {a.saida}")


if __name__ == "__main__":
    main()
