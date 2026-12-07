"""Validação mínima (Fase 1): testes que perguntam "o sinal é real e o período
está certo?" antes de qualquer interpretação.

Cada teste devolve um `Indicador` com nível de suspeita e justificativa. Nenhum
teste descarta um sinal sozinho: os indicadores são evidências registradas.

Fundamentos
-----------
- **P vs. 2P**: numa binária eclipsante há dois eclipses por órbita (primário,
  quando a estrela mais fria passa na frente da mais quente, e secundário). Se
  forem parecidos, a curva "se repete" a cada meia órbita e o periodograma acusa
  P_orb/2. Dobrando a curva em 2P e comparando os dois mínimos, eclipses de
  profundidades diferentes revelam o período verdadeiro.
- **SAP vs. PDCSAP**: se a amplitude muda muito entre as duas, o PDC pode ter
  criado (sistemática mal corrigida) ou suprimido (sinal longo) a variação.
- **Períodos instrumentais**: o período orbital do TESS (~13,7 d) e frações
  dele concentram sistemáticas (luz espalhada, downlink).
- **Consistência entre setores**: um sinal astrofísico estável deve ter o mesmo
  período em setores diferentes, dentro das incertezas.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from argos.config import ConfigVetting

NIVEIS = ("informativo", "baixo", "medio", "alto")


@dataclass
class Indicador:
    codigo: str
    nivel: str          # um de NIVEIS
    descricao: str
    valores: dict

    def como_dict(self) -> dict:
        return asdict(self)


def amplitude_em_frequencia(t: np.ndarray, y: np.ndarray, f: float) -> tuple[float, float]:
    """Semi-amplitude (e erro) de uma senoide de frequência fixa por mínimos quadrados lineares."""
    tc = t - np.mean(t)
    X = np.column_stack([np.sin(2 * np.pi * f * tc), np.cos(2 * np.pi * f * tc), np.ones_like(t)])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    sigma = np.std(resid) * np.sqrt(2.0 / len(t))
    return float(np.hypot(coef[0], coef[1])), float(sigma)


# ---------------------------------------------------------------------------

def comparar_paridades(t: np.ndarray, y: np.ndarray, periodo: float, t_ref: float | None = None,
                       largura_bin_d: float | None = None, fracao_mergulho: float = 0.5) -> dict:
    """Teste par/ímpar por ciclo individual.

    1. Dobra em `periodo` e posiciona o mínimo em fase 0,5 (evita a borda).
    2. Define o "mergulho" como os bins de fase abaixo de mediana − fração·profundidade.
    3. Para CADA ciclo, mede a profundidade do evento: média fora do mergulho
       (base local daquele ciclo) − média dentro do mergulho.
    4. Compara as profundidades dos ciclos ímpares e pares (teste t de Welch),
       com erro tirado da dispersão REAL entre ciclos.

    Por que um número por ciclo: ruído correlacionado (escala de horas) move juntos
    todos os pontos de um evento. Tratar os pontos (ou os bins) como independentes
    subestima o erro: isso produziu falsos alarmes de 8σ (erro formal do BLS,
    WASP-18 b real) e 4σ (erro por bin, teste sintético com ruído vermelho).
    A base local por ciclo também remove tendências lentas. Comparar profundidades
    (e não a dispersão num intervalo de fase) evita que o *formato* do eclipse
    infle o erro (problema observado em CM Dra).
    """
    if largura_bin_d is None:
        largura_bin_d = float(np.median(np.diff(np.sort(t))))
    n_bins = max(int(round(periodo / largura_bin_d)), 20)
    if t_ref is None:
        fase0 = (t / periodo) % 1.0
        bins0 = np.minimum((fase0 * n_bins).astype(int), n_bins - 1)
        med0 = np.bincount(bins0, y, n_bins) / np.maximum(np.bincount(bins0, None, n_bins), 1)
        med0[np.bincount(bins0, None, n_bins) == 0] = np.nan
        t_ref = (np.nanargmin(med0) + 0.5) / n_bins * periodo - 0.5 * periodo
    x = (t - t_ref) / periodo
    ciclo = np.floor(x).astype(int)
    fase = x - ciclo
    paridade = ciclo % 2
    bins = np.minimum((fase * n_bins).astype(int), n_bins - 1)

    n_por_bin = np.bincount(bins, None, n_bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        perfil = np.bincount(bins, y, n_bins) / n_por_bin
    perfil[n_por_bin < 3] = np.nan
    ref = float(np.median(y))
    prof = ref - float(np.nanmin(perfil))
    bins_mergulho = perfil < ref - fracao_mergulho * prof
    no_mergulho = bins_mergulho[bins]
    n_bins_mergulho = int(np.sum(bins_mergulho))

    profundidades, paridades = [], []
    for c in np.unique(ciclo):
        sel = ciclo == c
        dentro, fora = sel & no_mergulho, sel & ~no_mergulho
        # exige cobertura de pelo menos metade do mergulho e base local
        if len(np.unique(bins[dentro])) < 0.5 * n_bins_mergulho or fora.sum() < 10:
            continue
        profundidades.append(float(np.mean(y[fora]) - np.mean(y[dentro])))
        paridades.append(int(c % 2))
    prof_c = np.array(profundidades)
    par_c = np.array(paridades)
    a, b = prof_c[par_c == 1], prof_c[par_c == 0]
    if a.size < 3 or b.size < 3:
        return {"valido": False, "motivo": f"ciclos completos insuficientes (ímpares={a.size}, pares={b.size})"}
    dif = float(a.mean() - b.mean())
    sdif = float(np.sqrt(a.var(ddof=1) / a.size + b.var(ddof=1) / b.size))
    prof_media = float(prof_c.mean())
    return {"valido": True, "periodo": periodo, "t_ref": float(t_ref), "profundidade": prof_media,
            "profundidade_impar": float(a.mean()), "profundidade_par": float(b.mean()),
            "dispersao_impar": float(a.std(ddof=1)), "dispersao_par": float(b.std(ddof=1)),
            "n_ciclos_impar": int(a.size), "n_ciclos_par": int(b.size),
            "diferenca_impar_menos_par": dif, "sigma_diferenca": sdif,
            "diferenca_sigma": abs(dif) / sdif if sdif > 0 else float("inf"),
            "diferenca_relativa": abs(dif) / prof_media if prof_media > 0 else float("nan"),
            "n_bins_mergulho": n_bins_mergulho}


def verificar_periodo_duplo(t: np.ndarray, y: np.ndarray, periodo_ls: float,
                            cfg: ConfigVetting) -> tuple[Indicador, float]:
    """Os mínimos alternados (ciclos pares vs. ímpares de P_LS) são diferentes?
    Se sim, o período verdadeiro é 2·P_LS. Retorna (indicador, período adotado)."""
    r = comparar_paridades(t, y, periodo_ls)
    p2 = 2.0 * periodo_ls
    if not r["valido"]:
        return Indicador("periodo_duplo", "medio", f"Teste par/ímpar inconclusivo: {r['motivo']}", r), periodo_ls
    r["periodo_ls"], r["periodo_duplo"] = periodo_ls, p2
    if r["diferenca_sigma"] > cfg.limiar_par_impar_sigma:
        return (Indicador("periodo_duplo", "alto",
                          f"Mínimos alternados diferem em {r['diferenca_sigma']:.1f}σ "
                          f"({100 * r['diferenca_relativa']:.1f}% da profundidade): "
                          f"período verdadeiro provavelmente {p2:.6f} d (2×P_LS)", r), p2)
    return (Indicador("periodo_duplo", "informativo",
                      f"Mínimos alternados compatíveis ({r['diferenca_sigma']:.1f}σ): sem evidência de que "
                      "P = 2×P_LS. Se a morfologia for de eclipses, a ambiguidade P/2P permanece.", r), periodo_ls)


def verificar_par_impar_transito(t: np.ndarray, y: np.ndarray, periodo: float, t0: float,
                                 cfg: ConfigVetting) -> Indicador:
    """Para trânsitos (BLS): profundidades par/ímpar diferentes sugerem binária
    eclipsante com período 2P (falso positivo planetário clássico)."""
    r = comparar_paridades(t, y, periodo, t_ref=t0 - 0.5 * periodo)
    if not r["valido"]:
        return Indicador("par_impar", "medio", f"Teste par/ímpar inconclusivo: {r['motivo']}", r)
    nivel = "alto" if r["diferenca_sigma"] > cfg.limiar_par_impar_sigma else "informativo"
    return Indicador("par_impar", nivel,
                     f"Profundidade ímpar − par = {1e6 * r['diferenca_impar_menos_par']:.0f} ± "
                     f"{1e6 * r['sigma_diferenca']:.0f} ppm ({r['diferenca_sigma']:.1f}σ, erro empírico)", r)


def verificar_crowdsap(crowdsap: float | None, razao_sap_pdc: float | None, cfg: ConfigVetting) -> Indicador:
    """CROWDSAP = fração do fluxo na abertura atribuída ao alvo pelo SPOC (a partir
    do TIC). O PDC subtrai (1 − CROWDSAP) do fluxo como contaminação, o que
    amplifica a variação relativa por 1/CROWDSAP. Se o TIC estiver errado, a
    amplitude PDCSAP também estará — e a razão SAP/PDCSAP ≈ CROWDSAP denuncia isso.
    """
    valores = {"crowdsap": crowdsap, "razao_sap_pdc": razao_sap_pdc}
    if crowdsap is None:
        return Indicador("crowdsap", "medio", "CROWDSAP ausente no cabeçalho", valores)
    if razao_sap_pdc is not None and crowdsap > 0:
        valores["razao_sobre_crowdsap"] = razao_sap_pdc / crowdsap
    if crowdsap < cfg.limiar_crowdsap_alto:
        extra = ""
        if "razao_sobre_crowdsap" in valores and abs(valores["razao_sobre_crowdsap"] - 1) < 0.1:
            extra = (" A razão SAP/PDCSAP ≈ CROWDSAP: a diferença de amplitude vem inteiramente da correção de "
                     "diluição. Ou o sinal pode ser de uma vizinha, ou o TIC está errado — verificar (Fase 3). "
                     "Amplitudes PDCSAP não confiáveis; usar SAP.")
        return Indicador("crowdsap", "alto",
                         f"CROWDSAP = {crowdsap:.3f}: o SPOC atribui só {100 * crowdsap:.0f}% do fluxo ao alvo.{extra}",
                         valores)
    if crowdsap < cfg.limiar_crowdsap_medio:
        return Indicador("crowdsap", "medio", f"CROWDSAP = {crowdsap:.3f}: diluição relevante na abertura", valores)
    return Indicador("crowdsap", "informativo", f"CROWDSAP = {crowdsap:.3f}", valores)


def verificar_sap_pdc(t_sap, y_sap, t_pdc, y_pdc, frequencia: float, cfg: ConfigVetting) -> Indicador:
    a_sap, s_sap = amplitude_em_frequencia(t_sap, y_sap, frequencia)
    a_pdc, s_pdc = amplitude_em_frequencia(t_pdc, y_pdc, frequencia)
    razao = a_sap / a_pdc if a_pdc > 0 else float("inf")
    r = cfg.razao_sap_pdc_suspeita
    valores = {"amplitude_sap": a_sap, "amplitude_pdc": a_pdc, "sigma_sap": s_sap, "sigma_pdc": s_pdc,
               "razao_sap_pdc": razao}
    if razao < r or razao > 1 / r:
        return Indicador("sap_pdc", "medio",
                         f"Amplitude SAP/PDCSAP = {razao:.2f}: o PDC pode ter criado ou suprimido o sinal", valores)
    nota = ""
    if razao < 1:
        nota = " (SAP menor: esperado se o PDC corrigiu diluição por vizinhas — ver CROWDSAP)"
    return Indicador("sap_pdc", "informativo", f"Amplitude SAP/PDCSAP = {razao:.2f}{nota}", valores)


def verificar_instrumental(periodo: float, baseline: float, cfg: ConfigVetting) -> Indicador:
    coincidencias = []
    for p_inst in cfg.periodos_instrumentais_d:
        if abs(periodo - p_inst) / p_inst < cfg.tolerancia_instrumental_relativa:
            coincidencias.append(p_inst)
    valores = {"periodo": periodo, "coincidencias_d": coincidencias, "periodo_sobre_baseline": periodo / baseline}
    if coincidencias:
        return Indicador("periodo_instrumental", "alto",
                         f"Período {periodo:.3f} d coincide com escala instrumental {coincidencias} d", valores)
    if periodo > baseline / 3:
        return Indicador("periodo_instrumental", "medio",
                         f"Período {periodo:.2f} d > T/3: menos de 3 ciclos no setor; vulnerável a sistemáticas", valores)
    return Indicador("periodo_instrumental", "informativo", "Sem coincidência com escalas instrumentais", valores)


def consistencia_setores(medidas: list[tuple[int, float, float]]) -> Indicador:
    """medidas = [(setor, periodo, sigma)]. χ² em torno da média ponderada."""
    if len(medidas) < 2:
        return Indicador("consistencia_setores", "medio",
                         "Apenas um setor: estabilidade do período não pode ser verificada", {"n_setores": len(medidas)})
    p = np.array([m[1] for m in medidas]); s = np.array([m[2] for m in medidas])
    w = 1 / s**2
    media = float(np.sum(w * p) / np.sum(w))
    desvios = (p - media) / s
    chi2_red = float(np.sum(desvios**2) / (len(p) - 1))
    valores = {"setores": [m[0] for m in medidas], "periodos": p.tolist(), "sigmas": s.tolist(),
               "media_ponderada": media, "chi2_reduzido": chi2_red, "dispersao_relativa": float(np.std(p) / media)}
    if np.std(p) / media > 0.01:
        return Indicador("consistencia_setores", "alto",
                         f"Períodos discrepantes entre setores (dispersão {100 * np.std(p) / media:.2f}%)", valores)
    if chi2_red > 10:
        return Indicador("consistencia_setores", "baixo",
                         f"Períodos concordam a {100 * np.std(p) / media:.3f}%, mas χ²_red = {chi2_red:.1f}: "
                         "σ(MO99) subestimada (ruído correlacionado) ou período intrinsecamente variável", valores)
    return Indicador("consistencia_setores", "informativo",
                     f"Períodos consistentes entre {len(p)} setores (χ²_red = {chi2_red:.2f})", valores)
