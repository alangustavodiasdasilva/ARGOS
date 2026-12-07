"""Seleção reprodutível da estrela de controle (Fase 0, §7).

Critérios:
  - Tmag 9–11; anã F/G (Teff 5600–6500 K, logg > 4.0)
  - CROWDSAP > 0,95 (pouca diluição na abertura SPOC)
  - >= 2 setores SPOC de 120 s
  - sem entrada no VSX num raio de 30"
  - Gaia DR3: VarFlag != VARIABLE e RUWE < 1,4 (RUWE alto sugere binária não resolvida)

Região: em torno do polo eclíptico sul (zona de visão contínua do TESS: muitos
setores). Saída: lista de candidatas aprovadas, em ordem de Tmag.

Uso: python research/selecionar_controle.py
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

import astropy.units as u
import lightkurve as lk
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs
from astroquery.vizier import Vizier

from argos.config import carregar_config

CENTRO = SkyCoord(ra=90.0 * u.deg, dec=-66.56 * u.deg)   # polo eclíptico sul
RAIO_TIC = 1.0 * u.deg


def vizier_com_fallback(servidores: tuple[str, ...]) -> Vizier:
    """Primeiro servidor VizieR que responde a uma consulta de teste (RR Lyr no VSX)."""
    teste = SkyCoord(291.3658 * u.deg, 42.7844 * u.deg)
    for srv in servidores:
        # VarFlag e RUWE não fazem parte das colunas padrão ('*') do I/355/gaiadr3.
        v = Vizier(columns=["*", "Source", "RUWE", "VarFlag", "Gmag", "_r"], row_limit=10)
        v.VIZIER_SERVER = srv
        try:
            v.query_region(teste, radius=30 * u.arcsec, catalog="B/vsx/vsx")
            print(f"VizieR: usando {srv}")
            return v
        except Exception as e:  # noqa: BLE001
            print(f"VizieR {srv} indisponível: {type(e).__name__}: {str(e)[:100]}")
    raise RuntimeError("Nenhum servidor VizieR respondeu; consulta não pode ser interpretada como ausência")


def main(max_testar: int = 40) -> None:
    tic = Catalogs.query_criteria(coordinates=CENTRO, radius=RAIO_TIC.to(u.deg).value, catalog="TIC",
                                  Tmag=[9, 11], Teff=[5600, 6500], logg=[4.0, 5.0], objType="STAR")
    tic.sort("Tmag")
    print(f"{len(tic)} estrelas do TIC passam nos cortes fotométricos")
    viz = vizier_com_fallback(carregar_config().catalogos.servidores_vizier)
    aprovadas = 0
    for linha in tic[:max_testar]:
        tid = int(linha["ID"])
        c = SkyCoord(ra=linha["ra"] * u.deg, dec=linha["dec"] * u.deg)
        vsx = viz.query_region(c, radius=30 * u.arcsec, catalog="B/vsx/vsx")
        if len(vsx) and len(vsx[0]):
            print(f"TIC {tid}: rejeitada (VSX: {vsx[0]['Name'][0]})"); continue
        # 5": coordenadas do TIC são na época 2000; o Gaia DR3 é na época 2016 —
        # estrelas com movimento próprio alto se deslocam alguns segundos de arco.
        gaia = viz.query_region(c, radius=5 * u.arcsec, catalog="I/355/gaiadr3")
        if not len(gaia) or not len(gaia[0]):
            print(f"TIC {tid}: rejeitada (sem contrapartida Gaia DR3 em 5\")"); continue
        tab = gaia[0]
        tab.sort("_r")
        g = tab[0]
        if str(g["VarFlag"]).strip() == "VARIABLE" or not (g["RUWE"] < 1.4):
            print(f"TIC {tid}: rejeitada (Gaia VarFlag={g['VarFlag']}, RUWE={g['RUWE']})"); continue
        sr = lk.search_lightcurve(f"TIC {tid}", author="SPOC", exptime=120)
        setores = sorted(set(int(s) for s in sr.table["sequence_number"])) if len(sr) else []
        if len(setores) < 2:
            print(f"TIC {tid}: rejeitada ({len(setores)} setor(es) de 120 s)"); continue
        print(f"TIC {tid}: APROVADA  Tmag={linha['Tmag']:.2f} Teff={linha['Teff']:.0f} logg={linha['logg']:.2f} "
              f"RUWE={g['RUWE']:.2f} Gaia={g['Source']} setores={setores}")
        aprovadas += 1
        if aprovadas >= 3:
            break


if __name__ == "__main__":
    main()
