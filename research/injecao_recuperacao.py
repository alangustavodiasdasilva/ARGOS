"""Injeção-recuperação em curvas REAIS (Fase 1b, limitação L5 da Fase 1).

Injeta sinais conhecidos no fluxo PDCSAP *bruto* da estrela de controle
(TIC 41336498), antes de qualquer limpeza, e roda limpeza + detecção. Assim o
teste inclui o ruído real do TESS (sistemáticas residuais, ruído correlacionado,
lacunas, máscara de qualidade), não só ruído gaussiano sintético.

Sinais:
  - senoides: grade de períodos × amplitudes (fase aleatória com semente fixa);
  - eclipses em caixa: grade de períodos × profundidades.

Critério de recuperação (senoides): detectado E |P − P_inj| ≤ tolerância
(Fase 0, §10) E 0,8 ≤ A_rec/A_inj ≤ 1,2. Eclipses: período (ou P/2, resolvido
pelo vetting) dentro da tolerância e nenhum ponto do eclipse marcado como outlier.

Saída: docs/fase1b_injecao.csv e docs/fase1b_injecao.png
Uso: python research/injecao_recuperacao.py
"""
from __future__ import annotations

import csv
import warnings
from dataclasses import replace

warnings.filterwarnings("ignore")

import numpy as np

from argos.clean import preparar_curva
from argos.config import RAIZ_PROJETO, carregar_config
from argos.detect import analisar_lomb_scargle, tolerancia_periodo
from argos.download import Repositorio, ler_lc
from argos.vetting import verificar_periodo_duplo

ALVO = "TIC 41336498"
PERIODOS = [0.05, 0.1, 0.3, 1.0, 3.0, 8.0]
AMPLITUDES_PPM = [10, 20, 50, 100, 1000]
ECL_PERIODOS = [0.7, 1.3, 2.5]
ECL_PROF = [0.001, 0.01, 0.1]


def main() -> None:
    cfg = carregar_config()
    cfg = replace(cfg, deteccao=replace(cfg.deteccao, max_frequencias=3))   # velocidade: só o sinal dominante importa
    rng = np.random.default_rng(cfg.deteccao.semente)
    linhas = []
    for arq in Repositorio(cfg).arquivos(ALVO):
        if arq.setor != 1:
            continue
        lc0 = ler_lc(arq)
        t_bruto = lc0.time.value
        for p in PERIODOS:
            for a_ppm in AMPLITUDES_PPM:
                a = a_ppm * 1e-6
                fase = rng.uniform(0, 2 * np.pi)
                lc = lc0.copy()
                lc["pdcsap_flux"] = lc0["pdcsap_flux"] * (1 + a * np.sin(2 * np.pi * t_bruto / p + fase))
                c = preparar_curva(lc, "pdcsap_flux", cfg.limpeza, cfg.dados.quality_bitmask)
                t, y, dy = c.series_analise()
                r = analisar_lomb_scargle(t, y, dy, cfg.deteccao)
                ok, p_rec, a_rec = False, np.nan, np.nan
                if r.detectado:
                    f = r.dominante
                    p_rec, a_rec = f.periodo, f.amplitude
                    tol = tolerancia_periodo(p, f.sigma_periodo, r.baseline_d)
                    ok = abs(p_rec - p) <= tol and 0.8 <= a_rec / a <= 1.2
                linhas.append({"tipo": "senoide", "setor": arq.setor, "periodo_inj": p, "sinal_inj_ppm": a_ppm,
                               "detectado": r.detectado, "periodo_rec": p_rec,
                               "amp_rec_ppm": a_rec * 1e6 if np.isfinite(a_rec) else np.nan,
                               "recuperado": ok, "outliers_no_sinal": 0})
                print(f"senoide P={p:<5} A={a_ppm:>5} ppm: detectado={r.detectado} recuperado={ok} "
                      f"P_rec={p_rec:.5f} A_rec={a_rec * 1e6:.1f}", flush=True)
        for p in ECL_PERIODOS:
            for prof in ECL_PROF:
                dur = 0.06 * p
                fase_ecl = (((t_bruto - 1325.3) / p + 0.5) % 1) - 0.5
                em_ecl = np.abs(fase_ecl * p) < dur / 2
                lc = lc0.copy()
                lc["pdcsap_flux"] = lc0["pdcsap_flux"] * (1 - prof * em_ecl)
                c = preparar_curva(lc, "pdcsap_flux", cfg.limpeza, cfg.dados.quality_bitmask)
                # pontos de eclipse marcados como outlier?
                fase_c = (((c.tempo - 1325.3) / p + 0.5) % 1) - 0.5
                n_out = int(np.sum(c.outlier & (np.abs(fase_c * p) < dur / 2)))
                t, y, dy = c.series_analise()
                r = analisar_lomb_scargle(t, y, dy, cfg.deteccao)
                ok, p_rec = False, np.nan
                if r.detectado:
                    f = r.dominante
                    # eclipse único por ciclo: LS acha P (fundamental) ou harmônico; aceita P
                    p_rec = f.periodo
                    ind, p_adot = verificar_periodo_duplo(t, y, f.periodo, cfg.vetting)
                    tol = tolerancia_periodo(p, f.sigma_periodo, r.baseline_d)
                    ok = (abs(p_rec - p) <= tol or abs(p_adot - p) <= tol) and n_out == 0
                linhas.append({"tipo": "eclipse", "setor": arq.setor, "periodo_inj": p, "sinal_inj_ppm": prof * 1e6,
                               "detectado": r.detectado, "periodo_rec": p_rec, "amp_rec_ppm": np.nan,
                               "recuperado": ok, "outliers_no_sinal": n_out})
                print(f"eclipse P={p} prof={prof}: detectado={r.detectado} recuperado={ok} P_rec={p_rec:.5f} "
                      f"outliers_no_eclipse={n_out}", flush=True)

    saida = RAIZ_PROJETO / "docs" / "fase1b_injecao.csv"
    with saida.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0]))
        w.writeheader(); w.writerows(linhas)
    _grafico(linhas)
    print(f"Gravado {saida}")


def _grafico(linhas):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sen = [l for l in linhas if l["tipo"] == "senoide"]
    m = np.zeros((len(AMPLITUDES_PPM), len(PERIODOS)))
    for l in sen:
        m[AMPLITUDES_PPM.index(l["sinal_inj_ppm"]), PERIODOS.index(l["periodo_inj"])] = l["recuperado"]
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.imshow(m, cmap="RdYlGn", vmin=0, vmax=1, origin="lower", aspect="auto")
    ax.set_xticks(range(len(PERIODOS)), [str(p) for p in PERIODOS])
    ax.set_yticks(range(len(AMPLITUDES_PPM)), [str(a) for a in AMPLITUDES_PPM])
    ax.set_xlabel("Período injetado (d)"); ax.set_ylabel("Semi-amplitude injetada (ppm)")
    ax.set_title(f"Recuperação em curva real ({ALVO}, setor 1): verde = recuperado", fontsize=9)
    fig.tight_layout(); fig.savefig(RAIZ_PROJETO / "docs" / "fase1b_injecao.png", dpi=110)


if __name__ == "__main__":
    main()
