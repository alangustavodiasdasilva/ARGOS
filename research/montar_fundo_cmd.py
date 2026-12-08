"""Fundo REAL do diagrama cor-magnitude: densidade de estrelas próximas do Gaia DR3.

Baixa uma amostra aleatória de estrelas a menos de 200 pc com paralaxe muito boa e grava só o
histograma 2D (cor BP−RP × magnitude absoluta M_G). A 200 pc a poeira é pouca, então nenhuma
correção de extinção é aplicada ao fundo — o mesmo procedimento de Gaia Collaboration, Babusiaux
et al. 2018 (A&A 616, A10) para a amostra local.

Seleção (ADQL, gaiadr3.gaia_source): parallax > 5 mas, parallax_over_error > 20, ruwe < 1.4,
cor medida, e random_index abaixo de um corte (amostra aleatória reprodutível).

Saída: argos/dados/cmd_fundo.json. Uso: python research/montar_fundo_cmd.py
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

CORTE_RANDOM_INDEX = 40_000_000          # ~2,2% do catálogo
COR = (-0.6, 4.6, 104)                   # mínimo, máximo, nº de caixas (0,05 mag)
MAG = (-5.0, 17.0, 110)                  # 0,2 mag
SQL = ("SELECT phot_g_mean_mag + 5 * LOG10(parallax) - 10 AS mg, bp_rp FROM gaiadr3.gaia_source "
       "WHERE parallax > 5 AND parallax_over_error > 20 AND ruwe < 1.4 AND bp_rp IS NOT NULL "
       f"AND phot_g_mean_mag IS NOT NULL AND random_index < {CORTE_RANDOM_INDEX}")


def main() -> None:
    from astroquery.gaia import Gaia

    t = Gaia.launch_job_async(SQL).get_results()
    mg = np.asarray(t["mg"], float); cor = np.asarray(t["bp_rp"], float)
    ok = np.isfinite(mg) & np.isfinite(cor)
    h, _, _ = np.histogram2d(cor[ok], mg[ok], bins=[COR[2], MAG[2]], range=[COR[:2], MAG[:2]])
    saida = Path(__file__).resolve().parent.parent / "argos" / "dados" / "cmd_fundo.json"
    saida.write_text(json.dumps({
        "fonte": "Gaia DR3 (gaiadr3.gaia_source), ESA Gaia Archive", "consulta": SQL,
        "gerado_em": datetime.now(timezone.utc).isoformat(timespec="seconds"), "n_estrelas": int(ok.sum()),
        "observacao": "amostra aleatória a menos de 200 pc; magnitude absoluta sem correção de extinção",
        "cor": {"min": COR[0], "max": COR[1], "n": COR[2]}, "mag": {"min": MAG[0], "max": MAG[1], "n": MAG[2]},
        "contagem": h.astype(int).tolist()}), encoding="utf-8")       # contagem[i_cor][i_mag]
    print(f"{int(ok.sum())} estrelas; {int((h > 0).sum())} caixas ocupadas; gravado {saida}")


if __name__ == "__main__":
    main()
