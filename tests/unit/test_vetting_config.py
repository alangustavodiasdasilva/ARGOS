from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from argos.config import Config, ConfigDeteccao, ConfigVetting, carregar_config
from argos.detect import analisar_lomb_scargle
from argos.vetting import (consistencia_setores, verificar_crowdsap, verificar_instrumental,
                           verificar_par_impar_transito, verificar_periodo_duplo)
from tests.conftest import tempos_tess

CV = ConfigVetting()


def _binaria(t, p, prof1, prof2, dur):
    fase = (t / p) % 1.0
    y = np.ones_like(t)
    y[np.abs(fase - 0.0) < dur / p / 2] -= prof1
    y[np.abs(fase - 1.0) < dur / p / 2] -= prof1
    y[np.abs(fase - 0.5) < dur / p / 2] -= prof2
    return y


def test_binaria_com_eclipses_diferentes_corrige_para_2p(rng):
    """LS acha P/2; o teste par/ímpar deve recuperar o período orbital."""
    t = tempos_tess()
    p = 1.26839
    y = _binaria(t, p, 0.45, 0.40, 0.06) + rng.normal(0, 0.002, t.size)
    r = analisar_lomb_scargle(t, y, None, ConfigDeteccao())
    assert abs(r.dominante.periodo - p / 2) < 0.001
    ind, p_adot = verificar_periodo_duplo(t, y, r.dominante.periodo, CV)
    assert ind.nivel == "alto"
    assert abs(p_adot - p) < 0.002


def test_pulsador_nao_e_duplicado(rng):
    t = tempos_tess()
    y = 1 + 0.1 * np.sin(2 * np.pi * t / 0.5668) + 0.05 * np.sin(4 * np.pi * t / 0.5668) + rng.normal(0, 0.002, t.size)
    ind, p = verificar_periodo_duplo(t, y, 0.5668, CV)
    assert p == 0.5668 and ind.nivel == "informativo"


def test_par_impar_transito_nao_da_falso_alarme_com_ruido_vermelho(rng):
    """Planeta (trânsitos idênticos) + ruído correlacionado: o erro empírico
    não deve acusar diferença par/ímpar (falha observada com o erro formal do BLS)."""
    t = np.concatenate([tempos_tess(), tempos_tess() + 27.4])
    p, t0 = 0.94145, 0.3
    fase = ((t - t0) / p + 0.5) % 1 - 0.5
    e = rng.normal(0, 0.0004, t.size)
    vermelho = np.convolve(e, np.ones(60) / np.sqrt(60), mode="same")   # correlação de ~2 h
    y = 1 - 0.0097 * (np.abs(fase * p) < 1.0 / 24) + vermelho + rng.normal(0, 0.001, t.size)
    ind = verificar_par_impar_transito(t, y, p, t0, CV)
    assert ind.nivel == "informativo", ind.descricao


def test_par_impar_detecta_binaria_disfarcada_de_planeta(rng):
    t = np.concatenate([tempos_tess(), tempos_tess() + 27.4])
    p_falso, t0 = 0.94145, 0.3
    ciclo = np.floor((t - t0) / p_falso + 0.5).astype(int)
    fase = ((t - t0) / p_falso + 0.5) % 1 - 0.5
    prof = np.where(ciclo % 2 == 0, 0.010, 0.007)
    y = 1 - prof * (np.abs(fase * p_falso) < 1.0 / 24) + rng.normal(0, 0.001, t.size)
    assert verificar_par_impar_transito(t, y, p_falso, t0, CV).nivel == "alto"


def test_crowdsap_baixo_com_razao_igual_denuncia_correcao_de_diluicao():
    ind = verificar_crowdsap(0.077, 0.0772, CV)
    assert ind.nivel == "alto" and "diluição" in ind.descricao


def test_periodo_instrumental_e_sinalizado_sem_descartar():
    ind = verificar_instrumental(13.5, 27.0, CV)
    assert ind.nivel == "alto" and 13.7 in ind.valores["coincidencias_d"]


def test_consistencia_um_setor_e_limitacao():
    assert consistencia_setores([(1, 1.0, 0.001)]).nivel == "medio"


def test_consistencia_detecta_discrepancia():
    assert consistencia_setores([(1, 1.0, 1e-4), (2, 1.1, 1e-4)]).nivel == "alto"


def test_config_padrao_igual_ao_toml():
    """O TOML versionado deve reproduzir exatamente os padrões documentados no código."""
    assert carregar_config().hash() == Config().hash()


def test_config_rejeita_chave_desconhecida(tmp_path: Path):
    arq = tmp_path / "c.toml"
    arq.write_text("[deteccao]\nsnr_limar = 4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="snr_limar"):
        carregar_config(arq)
