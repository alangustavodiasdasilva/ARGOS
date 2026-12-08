"""Posição de cada estrela analisada no diagrama cor-magnitude (para a tela "Diagrama HR").

Lê o banco (só leitura), acha no Gaia DR3 cada estrela pelo identificador Gaia DR2 que o TIC
traz (ponte `gaiadr3.dr2_neighbourhood`, correspondência mais próxima) e grava um JSON com
magnitude absoluta M_G e cor BP−RP. Incremental: estrelas já presentes no arquivo não são
consultadas de novo.

M_G = G + 5·log10(paralaxe/1000) + 5, só quando paralaxe/erro ≥ 5, SEM correção de extinção
(a estrela pode ser mais brilhante e mais azul do que aparece; a ficha do estudo corrige).

Uso: python deploy/github/hr.py <argos.db> <hr.json>
"""
from __future__ import annotations

import json
import math
import sqlite3
import sys
from pathlib import Path

LOTE = 400
PARALAXE_SNR_MINIMO = 5.0


def main() -> None:
    from astroquery.gaia import Gaia

    db, saida = Path(sys.argv[1]), Path(sys.argv[2])
    dados = json.loads(saida.read_text(encoding="utf-8")) if saida.exists() else {"estrelas": {}}
    feitas = dados["estrelas"]
    con = sqlite3.connect(f"file:{db.as_posix()}?mode=ro", uri=True)
    pend = [(str(t), str(g)) for t, g in con.execute(
        "SELECT a.tic, a.gaia_dr3 FROM alvos a WHERE a.gaia_dr3 IS NOT NULL AND a.tic IN (SELECT tic FROM analises)")
            if str(t) not in feitas and str(g).isdigit()]
    print(f"{len(feitas)} já no arquivo; {len(pend)} a consultar")
    for i in range(0, len(pend), LOTE):
        lote = pend[i:i + LOTE]
        ids = ",".join(g for _, g in lote)
        t = Gaia.launch_job_async(
            "SELECT d.dr2_source_id, d.angular_distance, g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_over_error "
            "FROM gaiadr3.dr2_neighbourhood AS d JOIN gaiadr3.gaia_source AS g ON g.source_id = d.dr3_source_id "
            f"WHERE d.dr2_source_id IN ({ids})").get_results()
        melhor: dict[str, tuple] = {}
        for l in t:
            k = str(l["dr2_source_id"])
            if k not in melhor or float(l["angular_distance"]) < melhor[k][0]:
                melhor[k] = (float(l["angular_distance"]), l)
        for tic, g in lote:
            reg = {"mg": None, "cor": None}
            if g in melhor:
                l = melhor[g][1]

                def num(c):
                    v = l[c]
                    try:
                        x = float(v)
                        return x if math.isfinite(x) else None
                    except (TypeError, ValueError):
                        return None

                G, cor, plx, snr = num("phot_g_mean_mag"), num("bp_rp"), num("parallax"), num("parallax_over_error")
                if G is not None and cor is not None and plx and plx > 0 and snr is not None and snr >= PARALAXE_SNR_MINIMO:
                    reg = {"mg": round(G + 5 * math.log10(plx / 1000.0) + 5, 3), "cor": round(cor, 3)}
            feitas[tic] = reg          # sem medida utilizável também é registrado, para não reconsultar
    dados["observacao"] = ("M_G sem correção de extinção; só estrelas com paralaxe/erro >= 5 no Gaia DR3. "
                           "mg/cor nulos = sem medida utilizável")
    saida.write_text(json.dumps(dados), encoding="utf-8")
    print(f"{sum(1 for v in feitas.values() if v['mg'] is not None)} de {len(feitas)} com posição no diagrama; gravado {saida}")


if __name__ == "__main__":
    main()
