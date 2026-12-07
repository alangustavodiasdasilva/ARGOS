"""Amostra rotulada pequena: as características de `argos.caracteristicas` em dados TESS reais.

Objetivo: mostrar, em uma dúzia de variáveis clássicas de tipos distintos, que as
características separam as classes também em dados reais (não só nos testes
sintéticos). NÃO é um conjunto de treino: são poucas estrelas, escolhidas por
serem brilhantes e bem conhecidas — exemplares "de livro-texto", bem mais fáceis
que as candidatas fracas que a varredura encontra.

De onde vêm os rótulos
----------------------
Só a LISTA DE NOMES abaixo foi escolhida à mão. O tipo e o período de catálogo
de cada estrela são lidos, em tempo de execução, do VSX (AAVSO International
Variable Star Index, Watson et al. 2006) via VizieR, tabela B/vsx/vsx. Nada é
digitado de memória; se o VSX não devolver a estrela, ela é pulada.

Notação do VSX (segue o GCVS): RRAB/RRC = RR Lyrae fundamental / 1º sobretom;
DCEP = Cefeida clássica; DSCT/SXPHE = δ Scuti / SX Phoenicis; EA, EB, EW =
eclipsantes tipo Algol, β Lyrae e W UMa (contato); BY, ROT = manchas em rotação;
UV = flares. "+" junta tipos na mesma estrela, "/" acrescenta subtipo, ":" = incerto.

Dados
-----
Um setor por estrela, SPOC, cadência de 2 min. Quatro estrelas de referência já
estão no repositório local do projeto (lidas pelo índice, sem rede); as demais
são baixadas do MAST para um diretório temporário FORA de C:/argos_data (o banco
e o índice do projeto não são tocados). Cada curva passa pelo mesmo caminho da
pipeline: clean.preparar_curva → detect.analisar_lomb_scargle →
vetting.verificar_periodo_duplo (período adotado) → caracteristicas.extrair.

Saída: tabela no terminal e docs/amostra_rotulada_caracteristicas.csv
Uso:   python research/montar_amostra_rotulada.py [--dir <diretório temporário>]
"""
from __future__ import annotations

import argparse
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

from argos.caracteristicas import NOMES, extrair
from argos.clean import preparar_curva
from argos.config import RAIZ_PROJETO, Config, carregar_config
from argos.detect import analisar_lomb_scargle
from argos.download import Repositorio, ler_lc
from argos.vetting import verificar_periodo_duplo

DIR_PADRAO = Path(r"C:\Users\alang\AppData\Local\Temp\claude\s\095288426296\scratchpad\amostra")
SAIDA = RAIZ_PROJETO / "docs" / "amostra_rotulada_caracteristicas.csv"
SERVIDOR_VIZIER = "vizier.cfa.harvard.edu"     # vizier.cds.unistra.fr respondia 404 em 2026-12-07
CATALOGO_VSX = "B/vsx/vsx"
MAX_ESTRELAS = 12
RAIO_BUSCA_MAST_ARCSEC = 20.0

# (nome no VSX, TIC no repositório local ou None para baixar). As últimas são
# reservas: só entram se alguma anterior não tiver dados SPOC de 2 min.
ESTRELAS: list[tuple[str, str | None]] = [
    ("RR Lyr", "TIC 159717514"), ("CM Dra", "TIC 199574208"),
    ("AE UMa", "TIC 357132618"), ("AU Mic", "TIC 441420236"),
    ("XZ Cyg", None), ("TV Boo", None), ("del Cep", None), ("V1162 Ori", None),
    ("AI Dra", None), ("W UMa", None), ("VW Cep", None), ("BY Dra", None),
    ("SW And", None), ("RZ Cas", None), ("DY Peg", None), ("T Sex", None),
]

COLUNAS_TABELA = ["r21", "phi21", "razao_minimos", "fracao_nao_senoidal", "excesso_dispersao",
                  "n_freq_independentes"]


def consultar_vsx(nome: str) -> dict | None:
    """Tipo, período e posição da estrela no VSX (consulta por nome exato)."""
    from astroquery.vizier import Vizier

    v = Vizier(columns=["Name", "Type", "Period", "RAJ2000", "DEJ2000"], row_limit=5)
    v.VIZIER_SERVER = SERVIDOR_VIZIER
    for tentativa in range(3):
        try:
            tabelas = v.query_constraints(catalog=CATALOGO_VSX, Name="==" + nome)
            break
        except Exception as e:  # noqa: BLE001
            print(f"  VizieR falhou ({type(e).__name__}), tentativa {tentativa + 1}/3", flush=True)
            time.sleep(3 * (tentativa + 1))
    else:
        return None
    if len(tabelas) == 0 or len(tabelas[0]) == 0:
        return None
    linha = tabelas[0][0]
    periodo = linha["Period"]
    return {"nome_vsx": str(linha["Name"]), "tipo_vsx": str(linha["Type"]),
            "periodo_vsx_d": float(periodo) if np.ma.is_masked(periodo) is False else float("nan"),
            "ra": float(linha["RAJ2000"]), "dec": float(linha["DEJ2000"])}


def curva_local(tic: str, cfg: Config):
    """Primeiro setor da estrela no repositório do projeto (somente leitura)."""
    arq = Repositorio(cfg).arquivos(tic)[0]
    return ler_lc(arq), tic, arq.setor, "local"


def curva_baixada(ra: float, dec: float, diretorio: Path):
    """Primeiro setor SPOC de 2 min do alvo mais próximo da posição do VSX."""
    import lightkurve as lk

    sr = lk.search_lightcurve(f"{ra:.5f} {dec:+.5f}", radius=RAIO_BUSCA_MAST_ARCSEC, author="SPOC", exptime=120)
    if len(sr) == 0:
        return None
    # pode haver vizinhas dentro do raio: fica-se com o alvo mais próximo e seu setor mais antigo
    tab = sr.table.to_pandas()
    alvo = tab.sort_values("distance")["target_name"].iloc[0]
    i = int(np.where((tab["target_name"] == alvo).to_numpy())[0][0])
    lc = sr[i].download(quality_bitmask="none", download_dir=str(diretorio))
    return lc, f"TIC {alvo}", int(lc.meta.get("SECTOR")), "MAST"


def analisar(lc, cfg: Config) -> dict:
    """Mesmo caminho da pipeline para um setor; devolve períodos e características."""
    curva = preparar_curva(lc, "pdcsap_flux", cfg.limpeza, cfg.dados.quality_bitmask)
    t, y, dy = curva.series_analise()
    ls = analisar_lomb_scargle(t, y, dy, cfg.deteccao)
    if not ls.frequencias:
        return {"n_pontos": t.size, "periodo_ls_d": float("nan"), "periodo_adotado_d": float("nan"),
                "detectado": False, **extrair(t, y, float("nan"), [])}
    _, p = verificar_periodo_duplo(t, y, ls.dominante.periodo, cfg.vetting)
    return {"n_pontos": t.size, "periodo_ls_d": ls.dominante.periodo, "periodo_adotado_d": p,
            "detectado": ls.detectado, **extrair(t, y, p, ls.frequencias)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=DIR_PADRAO, help="diretório temporário dos downloads")
    args = ap.parse_args()
    args.dir.mkdir(parents=True, exist_ok=True)
    cfg = carregar_config()

    linhas = []
    for nome, tic_local in ESTRELAS:
        if len(linhas) >= MAX_ESTRELAS:
            break
        t0 = time.time()
        print(f"{nome}: consultando VSX...", flush=True)
        vsx = consultar_vsx(nome)
        if vsx is None:
            print(f"  sem registro no VSX (ou VizieR indisponível): pulada", flush=True)
            continue
        try:
            dados = curva_local(tic_local, cfg) if tic_local else curva_baixada(vsx["ra"], vsx["dec"], args.dir)
            if dados is None:
                print("  sem curva SPOC de 2 min no MAST: pulada", flush=True)
                continue
            lc, tic, setor, origem = dados
            res = analisar(lc, cfg)
        except Exception as e:  # noqa: BLE001 — uma estrela com problema não derruba a amostra
            print(f"  falhou: {type(e).__name__}: {str(e)[:200]}", flush=True)
            continue
        linhas.append({"nome": nome, "tic": tic, "setor": setor, "origem": origem,
                       "tipo_vsx": vsx["tipo_vsx"], "periodo_vsx_d": vsx["periodo_vsx_d"], **res})
        print(f"  {tic} S{setor} ({origem}): VSX {vsx['tipo_vsx']} P={vsx['periodo_vsx_d']:.6g} d; "
              f"medido P={res['periodo_adotado_d']:.6g} d  [{time.time() - t0:.0f} s]", flush=True)

    df = pd.DataFrame(linhas)
    if df.empty:
        print("Nenhuma estrela processada.")
        return
    df["razao_periodo"] = df["periodo_adotado_d"] / df["periodo_vsx_d"]
    fixas = ["nome", "tic", "setor", "origem", "tipo_vsx", "periodo_vsx_d", "periodo_ls_d",
             "periodo_adotado_d", "razao_periodo", "detectado", "n_pontos"]
    df = df[fixas + list(NOMES)]
    SAIDA.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(SAIDA, index=False, float_format="%.6g", encoding="utf-8")

    print()
    cab = f"{'nome':10}{'tipo VSX':15}{'P_VSX':>9}{'P_med':>9}" + "".join(
        f"{c[:11]:>12}" for c in COLUNAS_TABELA)
    print(cab)
    print("-" * len(cab))
    for _, r in df.iterrows():
        print(f"{r['nome']:10}{r['tipo_vsx'][:14]:15}{r['periodo_vsx_d']:9.4f}{r['periodo_adotado_d']:9.4f}"
              + "".join(f"{r[c]:12.3f}" for c in COLUNAS_TABELA))
    print(f"\n{len(df)} estrelas; tabela completa ({len(NOMES)} características) em {SAIDA}")


if __name__ == "__main__":
    main()
