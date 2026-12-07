"""Fase 1b: σ_P por bootstrap em blocos e FAP por surrogates nos alvos de referência.

Compara o σ analítico (MO99, ruído branco) com o σ por bootstrap em blocos e
com a dispersão real entre setores. Um setor por alvo (custo computacional),
exceto AU Mic (três setores: a dispersão entre setores é o ponto de interesse).

Saída: docs/fase1b_bootstrap.txt
Uso: python research/bootstrap_referencias.py
"""
from __future__ import annotations

import warnings
from dataclasses import replace

warnings.filterwarnings("ignore")

from argos.config import RAIZ_PROJETO, carregar_config
from argos.pipeline import analisar_alvo

CASOS = [("RR Lyr", "TIC 159717514", [14, 40, 41]), ("CM Dra", "TIC 199574208", [16]),
         ("AE UMa", "TIC 357132618", [21, 48]), ("AU Mic", "TIC 441420236", [1, 27, 95]),
         ("Controle", "TIC 41336498", [1])]


def main() -> None:
    cfg = carregar_config()
    # 5 frequências bastam para o σ da dominante e tornam o reajuste viável
    cfg = replace(cfg, deteccao=replace(cfg.deteccao, bootstrap=True, max_frequencias=5))
    linhas = []
    for nome, tic, setores in CASOS:
        res = analisar_alvo(tic, cfg, setores, "ls")
        for a in res.por_setor:
            if not a.ls.frequencias:
                linhas.append(f"{nome:9} {a.rotulo:5} sem detecção ({a.ls.motivo})")
                continue
            f = a.ls.dominante
            b, s = a.ls.bootstrap, a.ls.fap_surrogates
            linhas.append(
                f"{nome:9} {a.rotulo:5} P_LS={f.periodo:.6f} d  sigma_MO99={f.sigma_periodo:.2e}  "
                f"sigma_boot={f.sigma_periodo_bootstrap:.2e}  razao={f.sigma_periodo_bootstrap / f.sigma_periodo:5.1f}  "
                f"tau={b['tempo_decorrelacao_d'] * 24:.1f} h  bloco={b['bloco_d']:.2f} d  "
                f"FAP_surr={s['excedentes']}/{s['n_surrogates']}  detectado={a.ls.detectado}")
            print(linhas[-1], flush=True)
        linhas.append(f"{nome:9} consistência: {res.indicadores_gerais[0].descricao}")
        print(linhas[-1], flush=True)
    (RAIZ_PROJETO / "docs" / "fase1b_bootstrap.txt").write_text("\n".join(linhas), encoding="utf-8")


if __name__ == "__main__":
    main()
