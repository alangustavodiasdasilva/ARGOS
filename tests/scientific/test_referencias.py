"""Testes científicos (critérios C3–C6, C8) com dados TESS reais em cache local.

Pré-requisito: `argos baixar` para cada alvo de data/references/alvos_referencia.json.
Sem os dados locais, os testes são pulados (não falham silenciosamente como
"aprovados").
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from argos.config import RAIZ_PROJETO, carregar_config
from argos.detect import tolerancia_periodo
from argos.download import Repositorio
from argos.pipeline import analisar_alvo
from argos.report import hash_estavel

pytestmark = pytest.mark.cientifico

REF = json.loads((RAIZ_PROJETO / "data" / "references" / "alvos_referencia.json").read_text(encoding="utf-8"))["alvos"]
CFG = carregar_config()
_cache: dict = {}


def _resultado(tic: str):
    if tic not in _cache:
        info = REF[tic]
        locais = {a.setor for a in Repositorio(CFG).arquivos(tic, verificar=True)}
        faltando = set(info["setores"]) - locais
        if faltando:
            pytest.skip(f"{tic}: setores {sorted(faltando)} ausentes; rode argos baixar --alvo \"{tic}\"")
        _cache[tic] = analisar_alvo(tic, CFG, info["setores"], info["metodo"])
    return _cache[tic]


def _verificar_periodo(analise, info):
    p_pub = info["periodo_publicado_d"]
    tol = tolerancia_periodo(p_pub, analise.sigma_periodo, analise.baseline_d, info["variacao_intrinseca_d"])
    delta = abs(analise.periodo_adotado - p_pub)
    assert delta <= tol, (f"{info['nome']} {analise.rotulo}: P={analise.periodo_adotado:.7f}, publicado {p_pub}, "
                          f"|Δ|={delta:.2e} > tolerância {tol:.2e}")
    return delta, tol


@pytest.mark.parametrize("tic", ["TIC 159717514", "TIC 199574208", "TIC 100100827", "TIC 357132618",
                                 "TIC 441420236"])
def test_periodo_recuperado_em_todos_os_setores_e_blocos(tic):
    res = _resultado(tic)
    info = REF[tic]
    analises = res.por_setor + res.blocos
    assert all(a.periodo_adotado for a in analises), "algum setor sem detecção"
    for a in analises:
        _verificar_periodo(a, info)


def test_rr_lyr_harmonicos_e_alerta_de_diluicao():
    res = _resultado("TIC 159717514")
    for a in res.por_setor:
        harm = [f.harmonico for f in a.ls.frequencias if f.harmonico]
        assert len(harm) >= REF["TIC 159717514"]["harmonicos_minimos"]
        codigos = {i.codigo: i for i in a.indicadores}
        # O TIC atribui Tmag ≈ 16,6 a uma estrela de V ≈ 7,2: CROWDSAP espúrio.
        assert codigos["crowdsap"].nivel == "alto"
        assert abs(codigos["crowdsap"].valores["razao_sobre_crowdsap"] - 1) < 0.1


def test_cm_dra_ambiguidade_resolvida_para_periodo_orbital():
    res = _resultado("TIC 199574208")
    for a in res.por_setor + res.blocos:
        assert a.ls.dominante.periodo == pytest.approx(REF["TIC 199574208"]["periodo_publicado_d"] / 2, rel=1e-3)
        duplo = next(i for i in a.indicadores if i.codigo == "periodo_duplo")
        assert duplo.nivel == "alto", duplo.descricao


def test_wasp18_transito_sem_falso_alarme_par_impar():
    res = _resultado("TIC 100100827")
    rp2 = REF["TIC 100100827"]["profundidade_rp_rs_quadrado"]
    for a in res.por_setor + res.blocos:
        # caixa do BLS: entre (Rp/R*)² e ~1,15×(Rp/R*)² (escurecimento de limbo)
        assert rp2 * 0.97 <= a.bls.profundidade <= rp2 * 1.15, a.bls.profundidade
        par_impar = next(i for i in a.indicadores if i.codigo == "par_impar")
        assert par_impar.nivel == "informativo", par_impar.descricao
        assert a.efemeride["valido"] and a.efemeride["n_transitos"] >= 10


def test_ae_uma_dois_modos_independentes():
    """δ Scuti de duplo modo: f0 e f1 recuperados como independentes; demais
    frequências classificadas como harmônicos/combinações."""
    info = REF["TIC 357132618"]
    res = _resultado("TIC 357132618")
    for a in res.por_setor:
        indep = [f for f in a.ls.frequencias if f.harmonico is None]
        for f_pub, s_pub in zip(info["frequencias_independentes_cd"], info["sigma_frequencias_publicadas_cd"]):
            achada = min(indep, key=lambda f: abs(f.frequencia - f_pub))
            tol = max(3 * np.hypot(achada.sigma_frequencia, s_pub), 0.1 / a.baseline_d)
            assert abs(achada.frequencia - f_pub) <= tol, (a.rotulo, achada.frequencia, f_pub, tol)
        combinacoes = [f for f in a.ls.frequencias if f.harmonico and ("+" in f.harmonico or "-" in f.harmonico)]
        assert combinacoes, "nenhuma combinação f0±f1 identificada"


def test_au_mic_poucos_ciclos_incerteza_realista():
    """Rotação com manchas, ~5 ciclos por setor. O erro formal do ajuste subestimava a
    incerteza por um fator de dezenas (χ²_red entre setores era ~780). Com o piso de
    resolução para poucos ciclos, cada setor declara a limitação e os três períodos
    passam a ser mutuamente compatíveis."""
    res = _resultado("TIC 441420236")
    for a in res.por_setor:
        pc = next(i for i in a.indicadores if i.codigo == "poucos_ciclos")
        assert pc.valores["n_ciclos"] < 10
        assert a.sigma_periodo >= 0.1                      # dias: ordem da resolução, não milésimos
    cons = res.indicadores_gerais[0]
    assert cons.nivel != "alto" and cons.valores["chi2_reduzido"] < 10


def test_controle_sem_deteccao():
    res = _resultado("TIC 41336498")
    assert res.status == "sem_deteccao"
    assert all(not a.ls.detectado for a in res.por_setor + res.blocos)


def test_reprodutibilidade_hash_identico():
    """C8: mesma entrada + mesma configuração ⇒ resultados idênticos."""
    info = REF["TIC 199574208"]
    r1 = analisar_alvo("TIC 199574208", CFG, [16], info["metodo"]).como_dict()
    r2 = analisar_alvo("TIC 199574208", CFG, [16], info["metodo"]).como_dict()
    assert hash_estavel(r1) == hash_estavel(r2)
