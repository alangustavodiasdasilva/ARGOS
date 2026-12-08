"""Entrada genérica de curva de luz: leitura tolerante, recuperação de período e avisos honestos."""

from __future__ import annotations

import numpy as np
import pytest

from argos.config import carregar_config
from argos.externa import FormatoInvalido, amostragem, analisar_arquivo, ler_serie

CFG = carregar_config()


def _grava(tmp_path, nome, cabecalho, linhas, sep=","):
    arq = tmp_path / nome
    arq.write_text("# comentário\n" + sep.join(cabecalho) + "\n" + "\n".join(sep.join(f"{v:.8f}" for v in l) for l in linhas),
                   encoding="utf-8")
    return arq


def test_serie_densa_em_fluxo_recupera_o_periodo(tmp_path):
    rng = np.random.default_rng(5)
    t = np.arange(0, 30, 10 / 1440.0) + 2000.0
    f = 1000.0 * (1 + 0.01 * np.sin(2 * np.pi * t / 0.7321) + rng.normal(0, 0.001, t.size))
    arq = _grava(tmp_path, "densa.csv", ["BJD", "Flux", "Flux_err"], np.column_stack([t, f, np.full(t.size, 1.0)]))
    r = analisar_arquivo(arq, CFG, "teste")
    assert r["situacao"] == "sinal" and abs(r["periodo_d"] - 0.7321) < 3 * r["sigma_periodo_d"] + 1e-4
    assert r["amostragem"]["densa"] and r["arquivo"]["colunas"] == {"tempo": "BJD", "brilho": "Flux", "erro": "Flux_err"}
    cods = {i["codigo"] for i in r["indicadores"]}
    assert "sem_testes_de_instrumento" in cods and "amostragem_esparsa" not in cods
    assert r["fourier"]["medido"]


def test_magnitudes_e_separador_por_espacos(tmp_path):
    rng = np.random.default_rng(6)
    t = np.arange(0, 20, 5 / 1440.0)
    mag = 12.3 - 0.05 * np.sin(2 * np.pi * t / 0.31) + rng.normal(0, 0.003, t.size)
    arq = _grava(tmp_path, "mag.txt", ["hjd", "mag", "magerr"], np.column_stack([t, mag, np.full(t.size, 0.003)]), sep=" ")
    s = ler_serie(arq)
    assert s.em_magnitudes and abs(np.median(s.fluxo) - 1) < 1e-9
    assert abs(np.ptp(s.fluxo) - 0.092) < 0.03                    # 0,1 mag pico a pico ≈ 9,2% em fluxo
    r = analisar_arquivo(arq, CFG)
    assert r["situacao"] == "sinal" and abs(r["periodo_d"] - 0.31) < 1e-3


def test_serie_esparsa_sai_com_aviso_de_alias(tmp_path):
    rng = np.random.default_rng(7)
    t = np.sort(rng.integers(0, 900, 300) + rng.uniform(0.3, 0.45, 300))     # uma medida por noite, três anos
    f = 1 + 0.05 * np.sin(2 * np.pi * t / 17.3) + rng.normal(0, 0.01, t.size)
    arq = _grava(tmp_path, "solo.csv", ["jd", "flux"], np.column_stack([t, f]))
    r = analisar_arquivo(arq, CFG, "solo")
    assert not r["amostragem"]["densa"]
    assert any(i["codigo"] == "amostragem_esparsa" and i["nivel"] == "alto" for i in r["indicadores"])
    assert any("não foram procurados" in n for n in r["notas"])


def test_arquivos_ruins_sao_recusados_com_motivo(tmp_path):
    a = tmp_path / "sem_cab.csv"
    a.write_text("\n".join(f"{i},{1 + i * 1e-4}" for i in range(100)), encoding="utf-8")
    with pytest.raises(FormatoInvalido, match="cabeçalho"):
        ler_serie(a)
    b = _grava(tmp_path, "curto.csv", ["time", "flux"], [[i, 1.0] for i in range(10)])
    with pytest.raises(FormatoInvalido, match="pelo menos 50"):
        ler_serie(b)
    c = _grava(tmp_path, "nomes.csv", ["a", "b"], [[i, 1.0] for i in range(100)])
    with pytest.raises(FormatoInvalido, match="coluna de tempo"):
        ler_serie(c)
    assert ler_serie(c, col_tempo="a", col_brilho="b", magnitudes=False).tempo.size == 100


def test_amostragem():
    assert amostragem(np.arange(0, 10, 0.01))["densa"]
    assert not amostragem(np.sort(np.random.default_rng(1).uniform(0, 1000, 200)))["densa"]
