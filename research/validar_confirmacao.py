"""Valida a confirmação por 2ª fonte nos alvos de referência (rede: Gaia Archive e IRSA).

1. Sinais reais: a frequência medida pelo ARGOS no TESS deve reaparecer em Gaia DR4 e/ou ZTF.
2. Taxa de falso positivo: frequências ALEATÓRIAS testadas na estrela de controle
   (e nos próprios alvos) não devem ser "confirmadas" acima da taxa nominal (~1%).

Saída: docs/fase2_confirmacao.txt
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")

import numpy as np

from argos.config import RAIZ_PROJETO, carregar_config
from argos.confirmacao import confirmar, gaia_dr4_fonte, serie_gaia_dr4, serie_ztf, testar_frequencia
from argos.download import Repositorio

# (nome, TIC, frequência medida no TESS [c/d], baseline TESS [d], semi-amplitude TESS, pm total [mas/ano])
CASOS = [("AE UMa", "TIC 357132618", 11.62570, 27.0, 0.135, 20.0),
         ("CM Dra", "TIC 199574208", 1.57678, 78.0, 0.036, 1630.0),
         ("RR Lyr", "TIC 159717514", 1.76422, 54.0, 0.19, 225.0),
         ("AU Mic", "TIC 441420236", 0.20600, 25.0, 0.018, 455.0),
         ("WASP-18", "TIC 100100827", 1.06219, 54.0, 0.003, 30.0)]


def main() -> None:
    cfg = carregar_config()
    repo = Repositorio(cfg)
    linhas = []

    def eco(s):
        print(s, flush=True); linhas.append(s)

    eco("== 1. Sinais reais ==")
    for nome, tic, f, T, amp, pm in CASOS:
        m = repo.arquivos(tic, verificar=False)[0].metadados
        r = confirmar(m["RA_OBJ"], m["DEC_OBJ"], pm, m.get("TESSMAG"), f, T, amp, cfg)
        g = r.gaia_dr4 or {}
        eco(f"{nome:8} -> {r.veredicto.upper()} | Gaia DR4 flag={g.get('phot_variable_flag')} classe={g.get('phot_variable_best_class')} "
            f"G={g.get('g_mag')} sep={g.get('sep_arcsec')}")
        for t in r.testes:
            eco(f"    {t.fonte:14} {t.veredicto:15} n={t.n_pontos:<5} p={t.valor_p} rel={t.relacao} P={t.periodo_d} | {t.motivo}")

    eco("== 2. Falsos positivos: frequências aleatórias ==")
    rng = np.random.default_rng(7)
    for nome, tic, pm in [("Controle", "TIC 41336498", 10.0), ("AE UMa", "TIC 357132618", 20.0), ("CM Dra", "TIC 199574208", 1630.0)]:
        m = repo.arquivos(tic, verificar=False)[0].metadados
        series = []
        fonte = gaia_dr4_fonte(m["RA_OBJ"], m["DEC_OBJ"], pm, m.get("TESSMAG"), cfg)
        if fonte:
            s = serie_gaia_dr4(fonte)
            if s: series.append(s)
        s = serie_ztf(m["RA_OBJ"], m["DEC_OBJ"], cfg)
        if s: series.append(s)
        for s in series:
            n_conf, n = 0, 100
            for _ in range(n):
                f = rng.uniform(0.3, 15.0)
                t = testar_frequencia(s, f, 0.1 / 27.0, None, cfg, rng)
                n_conf += t.veredicto == "confirmado"
            eco(f"{nome:8} {s.fonte:14} n={s.n:<5} falsas confirmações: {n_conf}/{n}")
    (RAIZ_PROJETO / "docs" / "fase2_confirmacao.txt").write_text("\n".join(linhas), encoding="utf-8")


if __name__ == "__main__":
    main()
