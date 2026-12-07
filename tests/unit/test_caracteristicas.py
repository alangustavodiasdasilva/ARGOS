"""Testes sintéticos de caracteristicas.py — as características separam formas conhecidas?

Quatro curvas de referência, todas com a amostragem de um setor TESS e o mesmo
ruído branco (0,2%):
  (a) dente de serra: subida rápida, descida lenta, como uma RR Lyrae tipo ab;
  (b) binária tipo Algol (EA): patamar com dois eclipses estreitos e desiguais;
  (c) senoide pura;
  (d) ruído branco, sem sinal.
Os testes verificam a ORDEM qualitativa esperada entre elas (é isso que um
classificador vai explorar) e, onde o valor é conhecido analiticamente, o valor.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from argos.caracteristicas import NOMES, ajustar_fourier, dobrar, extrair
from argos.config import ConfigDeteccao
from argos.detect import Frequencia, analisar_lomb_scargle
from tests.conftest import tempos_tess

SEMENTE = 20261207
SIGMA = 0.002
P_SERRA, P_EA, P_SENO = 0.5668, 2.3, 0.7
PROF_PRIMARIO, PROF_SECUNDARIO, LARGURA_ECLIPSE = 0.30, 0.12, 0.05


def serra(t: np.ndarray, periodo: float = P_SERRA, amp: float = 0.2, n_harm: int = 8) -> np.ndarray:
    """Σ (A/k)·sin(2πkt/P): série de Fourier do dente de serra (R_k1 = 1/k)."""
    return 1 + sum((amp / k) * np.sin(2 * np.pi * k * t / periodo) for k in range(1, n_harm + 1))


def _trapezio(fase: np.ndarray, centro: float, largura: float, prof: float) -> np.ndarray:
    dist = np.abs((fase - centro + 0.5) % 1 - 0.5)      # distância circular ao centro do eclipse
    return -prof * np.clip((largura / 2 - dist) / (0.2 * largura), 0, 1)


def algol(t: np.ndarray, periodo: float = P_EA) -> np.ndarray:
    """Patamar em 1 com eclipse primário (fase 0,3) e secundário (fase 0,8), órbita circular."""
    fase = (t / periodo) % 1
    return (1 + _trapezio(fase, 0.3, LARGURA_ECLIPSE, PROF_PRIMARIO)
            + _trapezio(fase, 0.8, LARGURA_ECLIPSE, PROF_SECUNDARIO))


def senoide(t: np.ndarray, periodo: float = P_SENO, amp: float = 0.05) -> np.ndarray:
    return 1 + amp * np.sin(2 * np.pi * t / periodo)


@pytest.fixture(scope="module")
def casos() -> dict[str, dict[str, float]]:
    rng = np.random.default_rng(SEMENTE)
    t = tempos_tess()
    ruido = lambda: rng.normal(0, SIGMA, t.size)  # noqa: E731
    return {
        "serra": extrair(t, serra(t) + ruido(), P_SERRA),
        "algol": extrair(t, algol(t) + ruido(), P_EA),
        "seno": extrair(t, senoide(t) + ruido(), P_SENO),
        "ruido": extrair(t, 1 + ruido(), P_SENO),
    }


def _valido(d: dict) -> bool:
    """Contrato de saída: exatamente as chaves NOMES, todas float finito ou NaN."""
    return (tuple(d) == NOMES
            and all(isinstance(v, float) and (np.isfinite(v) or np.isnan(v)) for v in d.values()))


# ---------------------------------------------------------------------------
# Peças elementares
# ---------------------------------------------------------------------------

def test_ajuste_de_fourier_recupera_amplitudes_e_fases():
    """Convenção A_k·cos(2πkφ + φ_k): coeficientes conhecidos devem voltar exatos."""
    fase = np.linspace(0, 1, 200, endpoint=False)
    y = 1 + 0.3 * np.cos(2 * np.pi * fase + 0.4) + 0.1 * np.cos(4 * np.pi * fase + 2.0)
    amp, fi, res = ajustar_fourier(fase, y, 4)
    assert amp == pytest.approx([0.3, 0.1, 0.0, 0.0], abs=1e-12)
    assert fi[:2] == pytest.approx([0.4, 2.0], abs=1e-10)
    assert np.abs(res).max() < 1e-12


def test_dobrar_usa_mediana_e_ignora_flare(rng):
    """Um flare (poucos pontos muito altos) não pode deslocar a curva dobrada."""
    t = tempos_tess(cadencia_min=10)
    y = senoide(t) + rng.normal(0, SIGMA, t.size)
    y_flare = y.copy()
    y_flare[1000:1006] += 0.5
    _, limpa, cont, _ = dobrar(t, y, P_SENO, 50)
    _, suja, _, _ = dobrar(t, y_flare, P_SENO, 50)
    assert cont.sum() == t.size
    assert np.abs(suja - limpa).max() < 3 * SIGMA


# ---------------------------------------------------------------------------
# Valores conhecidos
# ---------------------------------------------------------------------------

def test_saida_tem_sempre_as_mesmas_chaves(casos):
    for d in casos.values():
        assert _valido(d)


def test_periodo_e_amplitude(casos):
    assert casos["seno"]["log10_periodo"] == pytest.approx(np.log10(P_SENO))
    assert casos["seno"]["amplitude_pp"] == pytest.approx(0.10, rel=0.03)
    assert casos["seno"]["amp_fourier_1"] == pytest.approx(0.05, rel=0.02)
    assert casos["algol"]["amplitude_pp"] == pytest.approx(PROF_PRIMARIO, rel=0.05)
    # a amplitude robusta (percentis 5–95 da curva dobrada) ignora o fundo do eclipse estreito
    assert casos["algol"]["amplitude_robusta"] < casos["algol"]["amplitude_pp"]


def test_fourier_do_dente_de_serra(casos):
    """Σ sin(kx)/k = Σ (1/k)·cos(kx − π/2): R_k1 = 1/k, φ21 = −π/2 + π = π/2, φ31 = −π/2 + 3π/2 = π."""
    s = casos["serra"]
    assert s["r21"] == pytest.approx(1 / 2, abs=0.01)
    assert s["r31"] == pytest.approx(1 / 3, abs=0.01)
    assert s["r41"] == pytest.approx(1 / 4, abs=0.01)
    assert s["phi21"] == pytest.approx(np.pi / 2, abs=0.02)
    assert s["phi31"] == pytest.approx(np.pi, abs=0.03)


def test_diferencas_de_fase_nao_dependem_da_origem_dos_tempos(rng):
    """φ21 e φ31 descrevem a forma; deslocar o tempo (ou a época de observação) não pode alterá-las."""
    t = tempos_tess(cadencia_min=10)
    y = serra(t) + rng.normal(0, SIGMA, t.size)
    a, b = extrair(t, y, P_SERRA), extrair(t + 1234.5678, y, P_SERRA)
    for nome in ("phi21", "phi31", "r21", "r31"):
        assert a[nome] == pytest.approx(b[nome], abs=0.02)


def test_momentos_de_uma_senoide(casos):
    """Senoide: distribuição simétrica em "U" → assimetria 0 e curtose de excesso −1,5."""
    assert casos["seno"]["assimetria"] == pytest.approx(0.0, abs=0.05)
    assert casos["seno"]["curtose"] == pytest.approx(-1.5, abs=0.05)


def test_dois_minimos_da_binaria(casos):
    b = casos["algol"]
    assert b["razao_minimos"] == pytest.approx(PROF_SECUNDARIO / PROF_PRIMARIO, abs=0.05)
    assert b["separacao_minimos"] == pytest.approx(0.5, abs=0.02)
    # 2 eclipses de 5% do ciclo; ~80% de cada um está abaixo de mediana − 3σ
    assert b["fracao_abaixo_3sigma"] == pytest.approx(2 * LARGURA_ECLIPSE, abs=0.02)


# ---------------------------------------------------------------------------
# Poder de separação (ordem qualitativa entre as classes)
# ---------------------------------------------------------------------------

def test_r21_separa_dente_de_serra_de_senoide(casos):
    assert casos["seno"]["r21"] < 0.02
    assert casos["serra"]["r21"] > 20 * casos["seno"]["r21"]


def test_caracteristicas_de_eclipse_marcam_a_binaria_e_nao_as_pulsantes(casos):
    b = casos["algol"]
    assert b["fracao_abaixo_3sigma"] > 0.05
    assert b["fracao_fase_abaixo_meio"] < 0.15
    assert b["assimetria"] < -2 and b["curtose"] > 5
    for nome in ("seno", "serra"):
        c = casos[nome]
        assert c["fracao_abaixo_3sigma"] < 0.005
        assert 0.4 < c["fracao_fase_abaixo_meio"] < 0.6
        assert abs(c["assimetria"]) < 0.2 and c["curtose"] < 0
        assert c["razao_minimos"] < 0.1          # um só mínimo por ciclo
    assert casos["seno"]["razao_minimos"] == 0.0
    assert np.isnan(casos["seno"]["separacao_minimos"])


def test_nao_senoidalidade_ordena_eclipse_serra_senoide(casos):
    """Fração da variância não explicada pela fundamental: eclipses > dente de serra > senoide."""
    b, s, c = (casos[k]["fracao_nao_senoidal"] for k in ("algol", "serra", "seno"))
    assert b > 0.9
    assert s == pytest.approx(1 - 1 / sum(1 / k**2 for k in range(1, 9)), abs=0.02)   # ≈ 0,35
    assert c < 0.01
    assert b > s > c


def test_razao_rms_h1_h4(casos):
    """≈ 1 para senoide; > 1 quando harmônicos ajudam. LIMITAÇÃO documentada: eclipses
    estreitos também não cabem em 4 harmônicos, então a binária fica ABAIXO do dente de
    serra nesta razão (por isso existe `fracao_nao_senoidal`)."""
    b, s, c = (casos[k]["razao_rms_h1_h4"] for k in ("algol", "serra", "seno"))
    assert c == pytest.approx(1.0, abs=0.15)
    assert s > 1.8
    assert b > c + 0.05
    assert s > b


def test_dispersao_relativa_separa_sinal_de_ruido(casos):
    assert casos["ruido"]["dispersao_relativa"] > 1.0
    for nome in ("seno", "serra", "algol"):
        assert casos[nome]["dispersao_relativa"] < 0.1


def test_excesso_de_dispersao_denuncia_sinal_que_evolui(casos, rng):
    """Sinal estável + ruído branco → ≈ 1. "Manchas" (amplitude e fase que derivam ao
    longo do setor) → a curva dobrada fica grossa e o excesso cresce."""
    for nome in ("seno", "serra", "algol", "ruido"):
        assert casos[nome]["excesso_dispersao"] == pytest.approx(1.0, abs=0.2)
    t = tempos_tess()
    p = 3.1
    manchas = 1 + 0.01 * (1 + 0.6 * np.sin(2 * np.pi * t / 19)) * np.sin(
        2 * np.pi * t / p + 1.2 * np.sin(2 * np.pi * t / 23))
    r = extrair(t, manchas + rng.normal(0, SIGMA, t.size), p)
    assert r["excesso_dispersao"] > 2.0
    assert r["dispersao_relativa"] > 5 * casos["seno"]["dispersao_relativa"]
    assert r["r21"] < 0.3                      # continua quase senoidal


def test_contato_dobrada_no_periodo_orbital_tem_minimos_iguais(rng):
    """Binária de contato (EW): dois mínimos quase iguais por órbita, a 0,5 de fase.
    A fundamental quase some (o sinal está em 2f) → R21 muito grande."""
    t = tempos_tess()
    p_orb = 0.66
    y = 1 - 0.1 * np.abs(np.sin(2 * np.pi * t / p_orb)) + rng.normal(0, SIGMA, t.size)
    r = extrair(t, y, p_orb)
    assert r["razao_minimos"] > 0.95
    assert r["separacao_minimos"] == pytest.approx(0.5, abs=0.02)
    assert r["r21"] > 10


# ---------------------------------------------------------------------------
# Conteúdo em frequências
# ---------------------------------------------------------------------------

def _freq(ordem: int, f: float, amp: float, harmonico: str | None = None) -> Frequencia:
    return Frequencia(ordem=ordem, frequencia=f, periodo=1 / f, amplitude=amp, fase=0.0, snr=20.0,
                      sigma_frequencia=0.0, sigma_periodo=0.0, sigma_amplitude=0.0, harmonico=harmonico)


def test_frequencias_independentes_contam_modos_e_nao_harmonicos(rng):
    t = tempos_tess(cadencia_min=10)
    y = senoide(t) + rng.normal(0, SIGMA, t.size)
    lista = [_freq(1, 10.0, 0.05), _freq(2, 20.0, 0.02, "2f1"), _freq(3, 12.9, 0.01),
             _freq(4, 22.9, 0.004, "f1+f3"), _freq(5, 17.3, 0.002)]
    r = extrair(t, y, 0.1, lista)
    assert r["n_freq_independentes"] == 3.0
    assert r["razao_freq_independentes"] == pytest.approx(10.0 / 12.9)     # as duas de maior amplitude
    assert r["razao_amp_independentes"] == pytest.approx(0.2)
    # dicionários (Frequencia.como_dict) são aceitos da mesma forma
    assert extrair(t, y, 0.1, [f.como_dict() for f in lista]) == pytest.approx(r, nan_ok=True)

    sem = extrair(t, y, 0.1)                       # lista não fornecida: desconhecido
    assert all(np.isnan(sem[k]) for k in ("n_freq_independentes", "razao_freq_independentes"))
    vazia = extrair(t, y, 0.1, [])                 # fornecida e vazia: nenhuma frequência
    assert vazia["n_freq_independentes"] == 0.0 and np.isnan(vazia["razao_freq_independentes"])
    uma = extrair(t, y, 0.1, lista[:2])
    assert uma["n_freq_independentes"] == 1.0 and np.isnan(uma["razao_freq_independentes"])


def test_integra_com_o_pre_branqueamento_duplo_modo(rng):
    """δ Scuti de duplo modo sintética (f0 e f1 = f0/0,773) passada pelo detector real."""
    t = tempos_tess(cadencia_min=10)
    f0 = 11.6
    f1 = f0 / 0.773
    y = (1 + 0.05 * np.sin(2 * np.pi * f0 * t) + 0.02 * np.sin(2 * np.pi * f1 * t + 1.0)
         + rng.normal(0, SIGMA, t.size))
    ls = analisar_lomb_scargle(t, y, None, ConfigDeteccao())
    r = extrair(t, y, ls.dominante.periodo, ls.frequencias)
    assert r["n_freq_independentes"] >= 2
    assert r["razao_freq_independentes"] == pytest.approx(0.773, abs=0.002)
    assert r["razao_amp_independentes"] == pytest.approx(0.4, rel=0.1)
    assert r["log10_periodo"] < -1
    # a segunda frequência não se repete na fase da primeira: sobra variação não branca.
    # (O excesso é modesto aqui porque, com cadência de 10 min, um modo de 96 min varia
    # bastante entre pontos vizinhos e contamina a estimativa do ruído branco.)
    assert r["excesso_dispersao"] > 1.5


# ---------------------------------------------------------------------------
# Entradas degeneradas: nunca levantar, só float finito ou NaN
# ---------------------------------------------------------------------------

def _degenerados() -> dict[str, tuple]:
    rng = np.random.default_rng(SEMENTE)
    t = tempos_tess(cadencia_min=10)
    y = senoide(t) + rng.normal(0, SIGMA, t.size)
    return {
        "vazio": ([], [], 1.0),
        "um_ponto": ([1.0], [1.0], 1.0),
        "poucos_pontos": (t[:10], y[:10], P_SENO),
        "abaixo_do_minimo": (t[:49], y[:49], P_SENO),
        "pouco_acima_do_minimo": (t[:60], y[:60], 0.05),
        "constante": (t, np.ones_like(t), P_SENO),
        "constante_zero": (t, np.zeros_like(t), P_SENO),
        "quase_constante": (t, np.where(np.arange(t.size) % 500 == 0, 0.9, 1.0), P_SENO),
        "tudo_nan": (t, np.full(t.size, np.nan), P_SENO),
        "tempo_nan": (np.full(t.size, np.nan), y, P_SENO),
        "infinitos": (t, np.where(np.arange(t.size) % 7 == 0, np.inf, y), P_SENO),
        "periodo_nan": (t, y, float("nan")),
        "periodo_none": (t, y, None),
        "periodo_zero": (t, y, 0.0),
        "periodo_negativo": (t, y, -1.0),
        "periodo_infinito": (t, y, float("inf")),
        "periodo_maior_que_os_dados": (t, y, 500.0),
        "periodo_minusculo": (t, y, 1e-9),
        "tempos_repetidos": (np.zeros(t.size), y, P_SENO),
        "tamanhos_diferentes": (t, y[:-5], P_SENO),
        "frequencias_malformadas": (t, y, P_SENO, [None, {"frequencia": "x"}, 3.0, {"amplitude": np.nan}]),
        "inteiros": (np.arange(200), np.ones(200, int), 7),
    }


@pytest.mark.parametrize("nome", list(_degenerados()))
def test_entrada_degenerada_nao_levanta_e_devolve_finito_ou_nan(nome):
    with warnings.catch_warnings():
        warnings.simplefilter("error")      # nem avisos numéricos (divisão por zero etc.) podem vazar
        d = extrair(*_degenerados()[nome])
    assert _valido(d), d


def test_poucos_pontos_e_tudo_nan_devolvem_so_nan():
    casos_nan = _degenerados()
    for nome in ("vazio", "um_ponto", "poucos_pontos", "abaixo_do_minimo", "tudo_nan", "tempo_nan",
                 "tamanhos_diferentes"):
        assert all(np.isnan(v) for v in extrair(*casos_nan[nome]).values()), nome


def test_fluxo_constante_nao_inventa_forma():
    d = extrair(*_degenerados()["constante"])
    assert d["amplitude_pp"] == 0.0 and d["amplitude_robusta"] == 0.0
    for nome in ("r21", "phi21", "assimetria", "curtose", "razao_minimos", "separacao_minimos",
                 "razao_rms_h1_h4", "fracao_nao_senoidal", "dispersao_relativa", "excesso_dispersao"):
        assert np.isnan(d[nome]), nome


def test_periodo_invalido_preserva_o_que_nao_depende_dele():
    d = extrair(*_degenerados()["periodo_nan"])
    assert np.isnan(d["log10_periodo"]) and np.isnan(d["amplitude_pp"]) and np.isnan(d["r21"])
    assert np.isfinite(d["assimetria"]) and np.isfinite(d["curtose"])
    longo = extrair(*_degenerados()["periodo_maior_que_os_dados"])
    assert np.isfinite(longo["log10_periodo"]) and np.isnan(longo["amplitude_pp"])   # ciclo não coberto


def test_nans_espalhados_equivalem_a_remove_los(rng):
    t = tempos_tess(cadencia_min=10)
    y = serra(t) + rng.normal(0, SIGMA, t.size)
    furos = rng.random(t.size) < 0.1
    y_nan = np.where(furos, np.nan, y)
    com_nan = extrair(t, y_nan, P_SERRA)
    assert _valido(com_nan)
    assert com_nan == pytest.approx(extrair(t[~furos], y[~furos], P_SERRA), nan_ok=True)
    assert com_nan["r21"] == pytest.approx(0.5, abs=0.02)
