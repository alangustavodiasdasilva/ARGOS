"""Detecção de periodicidade: Lomb-Scargle com pré-branqueamento e BLS.

Fundamentos
-----------
Uma curva de luz é o fluxo da estrela medido ao longo do tempo. Se a estrela
pulsa, gira com manchas ou é uma binária eclipsante, o fluxo se repete com um
período P (frequência f = 1/P, em ciclos por dia, "c/d").

O periodograma de Lomb-Scargle (Lomb 1976; Scargle 1982; VanderPlas 2018) mede,
para cada frequência de teste, quanto um ajuste senoidal reduz a variância dos
dados. Ele funciona com amostragem irregular (lacunas são inevitáveis no TESS).

Resolução: com uma série de duração T, duas frequências só são distinguíveis se
separadas por mais que ~1/T (critério de Rayleigh). Um setor TESS (T ≈ 27 d)
resolve ~0,037 c/d. A *precisão* de uma frequência isolada é bem melhor que isso
e depende do S/N (Montgomery & O'Donoghue 1999).

Sinais não senoidais (RR Lyrae, eclipses) aparecem como uma frequência
fundamental mais harmônicos (2f, 3f, ...). Em binárias com eclipses de
profundidade parecida, o pico mais forte costuma ser 2·f_orb, isto é, o
periodograma "vê" P/2 — essa ambiguidade é tratada em `vetting.py`.

Todas as funções aqui recebem arrays numpy (tempo em dias, fluxo relativo),
para serem independentes do formato de entrada e testáveis com dados sintéticos.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.optimize import least_squares

from argos.config import ConfigBLS, ConfigDeteccao


@dataclass
class Frequencia:
    """Uma frequência extraída por pré-branqueamento."""
    ordem: int                 # ordem de extração (1 = dominante)
    frequencia: float          # c/d
    periodo: float             # dias
    amplitude: float           # mesma unidade do fluxo (ex.: fração)
    fase: float                # rad
    snr: float                 # amplitude / ruído local do espectro de amplitude
    sigma_frequencia: float    # MO99
    sigma_periodo: float
    sigma_amplitude: float
    harmonico: str | None = None   # ex.: "2f1", "f1/2", "f1+f3"; None se independente
    sigma_frequencia_bootstrap: float | None = None
    sigma_periodo_bootstrap: float | None = None

    def como_dict(self) -> dict:
        return asdict(self)


@dataclass
class ResultadoLS:
    n_pontos: int
    baseline_d: float
    resolucao_rayleigh_cd: float
    freq_min_cd: float
    freq_max_cd: float
    n_frequencias_grade: int
    fap_dominante: float               # Baluev (2008), assume ruído branco
    potencia_dominante: float           # normalização 'standard' (0–1)
    detectado: bool
    motivo: str
    frequencias: list[Frequencia] = field(default_factory=list)
    desvio_residuos: float = float("nan")
    bootstrap: dict | None = None
    fap_surrogates: dict | None = None
    # Espectros (não serializados no manifesto por tamanho)
    grade: np.ndarray | None = field(default=None, repr=False)
    amplitude_espectro: np.ndarray | None = field(default=None, repr=False)

    @property
    def dominante(self) -> Frequencia | None:
        return self.frequencias[0] if self.frequencias else None

    def como_dict(self) -> dict:
        d = {k: v for k, v in asdict(self).items() if k not in ("grade", "amplitude_espectro")}
        d["frequencias"] = [f.como_dict() for f in self.frequencias]
        return d


# ---------------------------------------------------------------------------
# Grade e espectros
# ---------------------------------------------------------------------------

def grade_frequencias(t: np.ndarray, cfg: ConfigDeteccao,
                      freq_max: float | None = None) -> np.ndarray:
    """Grade uniforme em frequência.

    Passo = 1/(sobreamostragem·T): sem sobreamostragem, o máximo verdadeiro de um
    pico pode cair entre dois pontos da grade e ser subestimado.
    """
    baseline = float(np.ptp(t))
    fmin = cfg.fator_freq_minima / baseline
    fmax = freq_max if freq_max is not None else cfg.freq_maxima_cd
    nyquist = 0.5 / float(np.median(np.diff(np.sort(t))))
    fmax = min(fmax, nyquist)
    passo = 1.0 / (cfg.sobreamostragem * baseline)
    return np.arange(fmin, fmax, passo)


def espectro_amplitude(t: np.ndarray, y: np.ndarray, grade: np.ndarray) -> np.ndarray:
    """Espectro de amplitude (semi-amplitude senoidal por frequência).

    Usa LS não ponderado na normalização 'psd'. Para N pontos e um sinal
    A·sin(2πft), a potência PSD do astropy vale ≈ N·A²/4, logo A ≈ sqrt(4P/N).
    É a convenção usual em asterossismologia para medir S/N (Breger et al. 1993).
    """
    ls = LombScargle(t, y, fit_mean=True, center_data=True, normalization="psd")
    p = ls.power(grade, method="fast", assume_regular_frequency=True)
    return np.sqrt(np.clip(4.0 * p / len(t), 0.0, None))


def janela_espectral(t: np.ndarray, freq_max: float = 3.0, sobreamostragem: int = 10) -> tuple[np.ndarray, np.ndarray]:
    """Janela espectral W(f) = |Σ exp(2πift)|/N.

    Mostra os picos "fantasmas" que a própria amostragem cria (ex.: lacuna de
    13,7 d). Todo pico do sinal aparece convolvido com W: um pico real em f0
    gera réplicas (aliases) em f0 ± picos de W.
    """
    baseline = float(np.ptp(t))
    f = np.arange(0.0, freq_max, 1.0 / (sobreamostragem * baseline))
    w = np.empty_like(f)
    bloco = 256
    for i in range(0, len(f), bloco):
        fase = 2j * np.pi * np.outer(f[i:i + bloco], t)
        w[i:i + bloco] = np.abs(np.exp(fase).sum(axis=1)) / len(t)
    return f, w


# ---------------------------------------------------------------------------
# Ajuste senoidal múltiplo
# ---------------------------------------------------------------------------

def _modelo(params: np.ndarray, t: np.ndarray, n: int) -> np.ndarray:
    m = np.full_like(t, params[-1])
    for i in range(n):
        f, a, ph = params[3 * i:3 * i + 3]
        m += a * np.sin(2 * np.pi * f * t + ph)
    return m


def ajustar_senoides(t: np.ndarray, y: np.ndarray, freqs: list[float],
                     amps: list[float], fases: list[float], largura_cd: float) -> np.ndarray:
    """Ajuste não linear simultâneo de todas as senoides (refina f, A, φ).

    Cada frequência é limitada a ±largura_cd do chute inicial para que o ajuste
    não "salte" para outro pico.
    """
    n = len(freqs)
    p0, lo, hi = [], [], []
    for f, a, ph in zip(freqs, amps, fases):
        p0 += [f, abs(a), ph]
        lo += [f - largura_cd, 0.0, -np.inf]
        hi += [f + largura_cd, np.inf, np.inf]
    p0.append(0.0); lo.append(-np.inf); hi.append(np.inf)
    tc = t - float(np.mean(t))  # centrar o tempo reduz a correlação f–φ

    def jac(p):
        J = np.empty((tc.size, 3 * n + 1))
        for i in range(n):
            f, a, ph = p[3 * i:3 * i + 3]
            arg = 2 * np.pi * f * tc + ph
            c = np.cos(arg)
            J[:, 3 * i] = a * c * 2 * np.pi * tc
            J[:, 3 * i + 1] = np.sin(arg)
            J[:, 3 * i + 2] = a * c
        J[:, -1] = 1.0
        return J

    res = least_squares(lambda p: _modelo(p, tc, n) - y, np.array(p0), jac=jac,
                        bounds=(np.array(lo), np.array(hi)), x_scale="jac")
    return res.x


def _fase_inicial(t: np.ndarray, y: np.ndarray, f: float) -> tuple[float, float]:
    """Amplitude e fase por mínimos quadrados lineares em frequência fixa."""
    t0 = float(np.mean(t))
    X = np.column_stack([np.sin(2 * np.pi * f * (t - t0)), np.cos(2 * np.pi * f * (t - t0)), np.ones_like(t)])
    (s, c, _), *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(np.hypot(s, c)), float(np.arctan2(c, s))


FATOR_MEDIANA_MEDIA_RAYLEIGH = 1.0645   # média/mediana de uma distribuição de Rayleigh


def espectro_ruido(amp: np.ndarray, n_janela: int) -> np.ndarray:
    """Nível de ruído local em cada frequência: mediana móvel do espectro de
    amplitude (robusta ao próprio pico), convertida para a MÉDIA local — a
    convenção de Breger et al. (1993) — supondo amplitudes de ruído com
    distribuição de Rayleigh."""
    from scipy.ndimage import median_filter
    r = median_filter(amp, size=n_janela, mode="reflect") * FATOR_MEDIANA_MEDIA_RAYLEIGH
    return np.where(r > 0, r, np.inf)


def ruido_local(grade: np.ndarray, amp: np.ndarray, f0: float, largura: float) -> float:
    """Média do espectro de amplitude dos resíduos em [f0 - L/2, f0 + L/2]."""
    sel = np.abs(grade - f0) <= largura / 2
    if sel.sum() < 5:
        return float(np.mean(amp))
    return float(np.mean(amp[sel]))


def incertezas_mo99(n: int, baseline: float, sigma_res: float, amplitude: float, f: float) -> tuple[float, float, float]:
    """Incertezas analíticas de Montgomery & O'Donoghue (1999) para ruído branco.

    σ_f = √6·σ / (π·√N·A·T),  σ_A = √(2/N)·σ,  σ_P = σ_f / f².
    Subestimam a incerteza real se o ruído for correlacionado.
    """
    if amplitude <= 0:
        return float("inf"), float("inf"), float("inf")
    sf = np.sqrt(6.0) * sigma_res / (np.pi * np.sqrt(n) * amplitude * baseline)
    sa = np.sqrt(2.0 / n) * sigma_res
    return float(sf), float(sf / f**2), float(sa)


MAX_ORDEM_COMBINACAO = 4


def _rotulo_combinacao(m: int, a: str, n: int, b: str) -> str:
    def termo(c, nome, primeiro):
        if c == 0:
            return ""
        sinal = "" if (primeiro and c > 0) else ("+" if c > 0 else "-")
        mag = "" if abs(c) == 1 else str(abs(c))
        return f"{sinal}{mag}{nome}"
    return termo(m, a, True) + termo(n, b, m == 0)


def classificar_harmonicos(freqs: list[Frequencia], baseline: float, tol_rayleigh: float) -> None:
    """Classifica frequências como harmônicos ou combinações lineares.

    Fundamento: uma pulsação não senoidal gera harmônicos (k·f). Quando há dois
    modos independentes (ex.: δ Scuti de duplo modo, fundamental + 1º sobretom),
    a não linearidade gera também combinações m·fA + n·fB. Só modos independentes
    carregam informação física nova; harmônicos e combinações são consequência.

    Procedimento: f1 é a primeira base; a segunda base é a primeira frequência
    (por ordem de extração) que não é harmônico/subharmônico de f1. As demais
    são testadas contra m·fA + n·fB com |m|, |n| ≤ 4.
    """
    if not freqs:
        return
    tol = tol_rayleigh / baseline
    fa = freqs[0]
    nome_a = f"f{fa.ordem}"
    base_b: Frequencia | None = None
    for fr in freqs[1:]:
        k = round(fr.frequencia / fa.frequencia)
        if k >= 2 and abs(fr.frequencia - k * fa.frequencia) < tol:
            fr.harmonico = f"{k}{nome_a}"
            continue
        if abs(fr.frequencia - fa.frequencia / 2) < tol:
            fr.harmonico = f"{nome_a}/2"
            continue
        if base_b is None:
            base_b = fr            # segundo modo independente
            continue
        nome_b = f"f{base_b.ordem}"
        melhor = None
        for m in range(-MAX_ORDEM_COMBINACAO, MAX_ORDEM_COMBINACAO + 1):
            for n in range(-MAX_ORDEM_COMBINACAO, MAX_ORDEM_COMBINACAO + 1):
                if n == 0 or (m == 0 and n == 1):
                    continue
                comb = m * fa.frequencia + n * base_b.frequencia
                erro = abs(fr.frequencia - comb)
                if comb > 0 and erro < tol and (melhor is None or abs(m) + abs(n) < melhor[0]):
                    melhor = (abs(m) + abs(n), m, n)
        if melhor:
            fr.harmonico = _rotulo_combinacao(melhor[1], nome_a, melhor[2], nome_b)


# ---------------------------------------------------------------------------
# Lomb-Scargle com pré-branqueamento
# ---------------------------------------------------------------------------

def analisar_lomb_scargle(t: np.ndarray, y: np.ndarray, dy: np.ndarray | None,
                          cfg: ConfigDeteccao, freq_max: float | None = None) -> ResultadoLS:
    """Extrai frequências por pré-branqueamento iterativo.

    A cada passo: espectro de amplitude dos resíduos → pico de MAIOR S/N local →
    ajuste simultâneo de todas as senoides → novos resíduos. Para quando o S/N do
    novo pico cai abaixo do limiar ou atinge `max_frequencias`.

    Por que S/N e não amplitude (correção da Fase 1b): em dados reais, o pico de
    maior amplitude costuma ser ruído vermelho de baixa frequência, cujo S/N é
    baixo porque o ruído local também é alto. Escolhendo por amplitude, o laço
    parava nele e nunca examinava sinais mais fracos porém muito significativos
    (injeções de 100 ppm não eram detectadas numa estrela com ruído de ~3 ppm).

    Ao final, as frequências são reordenadas por amplitude (f1 = maior amplitude),
    porque harmônicos podem ter S/N maior que a fundamental.

    O critério de detecção combina S/N (robusto a ruído com cor, porque o ruído é
    medido localmente) e FAP de Baluev (que assume ruído branco), esta calculada
    na frequência dominante extraída. Nenhum dos dois sozinho é suficiente.
    """
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    if dy is not None:
        dy = np.asarray(dy, float)
        ok &= np.isfinite(dy) & (dy > 0)
    t, y = t[ok], y[ok]
    dy = dy[ok] if dy is not None else None
    n = len(t)
    if n < 50:
        raise ValueError(f"Pontos válidos insuficientes para análise de periodicidade: {n}")
    baseline = float(np.ptp(t))
    grade = grade_frequencias(t, cfg, freq_max)
    t0 = float(np.mean(t))

    ls_std = LombScargle(t, y, dy, fit_mean=True, center_data=True, normalization="standard")

    amp0 = espectro_amplitude(t, y, grade)
    resid = y - np.mean(y)
    fs, As, phs = [], [], []
    extraidas: list[Frequencia] = []
    # No ajuste simultâneo cada frequência pode se mover ±0,4/T em torno do pico da grade:
    # com picos escolhidos a mais de 1/T uns dos outros, duas nunca colapsam uma sobre a outra.
    largura = 0.4 / baseline
    params = None
    # janela do ruído local em número de pontos da grade (ímpar)
    n_janela = max(int(cfg.janela_ruido_cd / (grade[1] - grade[0])) | 1, 5)

    meio_lobo = cfg.sobreamostragem + cfg.sobreamostragem // 2   # ±1,5/T em pontos da grade

    for ordem in range(1, cfg.max_frequencias + 1):
        amp_res = espectro_amplitude(t, resid, grade)
        # Candidatos: (1) maior S/N local, refinado para o máximo de amplitude do
        # mesmo lobo; (2) maior amplitude absoluta — rede de segurança para picos na
        # borda da grade, onde a mediana móvel é contaminada pelo próprio pico.
        # Frequências mais próximas que 1/T de uma já extraída não são resolvidas pelos dados.
        # Aceitá-las gera pares degenerados: duas senoides quase iguais, de amplitudes enormes,
        # que se cancelam (observado em TIC 198285961: 8,4% "medidos" para uma variação real de
        # 0,4%). Esses pontos da grade ficam fora da escolha.
        livre = np.ones(len(grade), bool)
        for f_ext in fs:
            livre &= np.abs(grade - f_ext) > 1.0 / baseline
        if not livre.any():
            break
        razao = np.where(livre, amp_res / espectro_ruido(amp_res, n_janela), -np.inf)
        amp_livre = np.where(livre, amp_res, -np.inf)
        j_snr = int(np.argmax(razao))
        lo, hi = max(j_snr - meio_lobo, 0), min(j_snr + meio_lobo + 1, len(grade))
        j_snr = lo + int(np.argmax(amp_livre[lo:hi]))
        candidatos = [j_snr]
        j_amp = int(np.argmax(amp_livre))
        if abs(j_amp - j_snr) > meio_lobo:
            candidatos.append(j_amp)
        aceito = False
        for j in candidatos:
            f_novo = float(grade[j])
            a_novo, ph_novo = _fase_inicial(t, resid, f_novo)
            params = ajustar_senoides(t, y, fs + [f_novo], As + [a_novo], phs + [ph_novo], largura)
            novo_resid = y - _modelo(params, t - t0, len(fs) + 1)
            # Ruído local: espectro dos resíduos APÓS remover o novo pico
            amp_depois = espectro_amplitude(t, novo_resid, grade)
            f_aj, a_aj = float(params[3 * ordem - 3]), float(params[3 * ordem - 2])
            ruido = ruido_local(grade, amp_depois, f_aj, cfg.janela_ruido_cd)
            snr = a_aj / ruido if ruido > 0 else float("inf")
            if snr >= cfg.snr_limiar:
                aceito = True
                break
        if not aceito:
            break
        fs, As, phs = list(params[0:-1:3]), list(params[1:-1:3]), list(params[2:-1:3])
        resid = novo_resid
        extraidas.append(Frequencia(ordem=ordem, frequencia=f_aj, periodo=1.0 / f_aj, amplitude=a_aj,
                                    fase=float(params[3 * ordem - 1]), snr=float(snr),
                                    sigma_frequencia=0.0, sigma_periodo=0.0, sigma_amplitude=0.0))

    # Atualiza parâmetros finais (o último ajuste aceito refina todas) e incertezas
    sigma_res = float(np.std(resid))
    if extraidas:
        for i, fr in enumerate(extraidas):
            fr.frequencia, fr.amplitude, fr.fase = float(fs[i]), float(As[i]), float(phs[i])
            fr.periodo = 1.0 / fr.frequencia
            fr.sigma_frequencia, fr.sigma_periodo, fr.sigma_amplitude = incertezas_mo99(
                n, baseline, sigma_res, fr.amplitude, fr.frequencia)
        extraidas.sort(key=lambda fr: -fr.amplitude)
        for k, fr in enumerate(extraidas, start=1):
            fr.ordem = k
        classificar_harmonicos(extraidas, baseline, cfg.tolerancia_harmonico_rayleigh)

    # FAP de Baluev na frequência dominante extraída (ou no pico máximo, se nada foi extraído)
    if extraidas:
        pot_obs = float(ls_std.power(np.array([extraidas[0].frequencia]))[0])
    else:
        pot_obs = float(ls_std.power(grade, method="fast", assume_regular_frequency=True).max())
    fap = float(ls_std.false_alarm_probability(pot_obs, method="baluev",
                                               minimum_frequency=grade[0], maximum_frequency=grade[-1]))

    boot = surr = None
    if cfg.bootstrap and extraidas:
        boot = bootstrap_frequencias(t, y, extraidas, cfg.n_bootstrap, cfg.bloco_min_bootstrap_d,
                                     cfg.fator_bloco_bootstrap, cfg.semente)
        for fr, sf, sp in zip(extraidas, boot["sigma_frequencia"], boot["sigma_periodo"]):
            fr.sigma_frequencia_bootstrap, fr.sigma_periodo_bootstrap = float(sf), float(sp)
        surr = fap_surrogates(t, y, dy, extraidas, grade, pot_obs, cfg.n_surrogates, cfg.semente)

    detectado = bool(extraidas) and fap < cfg.fap_limiar
    if not extraidas:
        motivo = f"nenhum pico com S/N >= {cfg.snr_limiar}"
    elif fap >= cfg.fap_limiar:
        motivo = f"S/N suficiente, mas FAP={fap:.2e} >= {cfg.fap_limiar}"
    else:
        motivo = f"S/N={extraidas[0].snr:.1f} e FAP={fap:.2e}"
    if detectado and surr is not None and surr["fap"] >= cfg.fap_limiar:
        # Com surrogates disponíveis, eles prevalecem: refletem o ruído real.
        detectado = False
        motivo += (f"; porém FAP por surrogates = {surr['fap']:.3f} ({surr['excedentes']}/{surr['n_surrogates']} "
                   "séries de ruído com o mesmo espectro produziram pico maior)")
    elif surr is not None:
        motivo += f"; FAP surrogates < {surr['fap_limite_superior']:.1e}"

    return ResultadoLS(n_pontos=n, baseline_d=baseline, resolucao_rayleigh_cd=1.0 / baseline,
                       freq_min_cd=float(grade[0]), freq_max_cd=float(grade[-1]),
                       n_frequencias_grade=len(grade), fap_dominante=fap,
                       potencia_dominante=pot_obs, detectado=detectado, motivo=motivo,
                       frequencias=extraidas, desvio_residuos=sigma_res, bootstrap=boot, fap_surrogates=surr,
                       grade=grade, amplitude_espectro=amp0)


# ---------------------------------------------------------------------------
# Incertezas e significância por reamostragem (Fase 1b)
# ---------------------------------------------------------------------------

def _modelo_e_residuos(t: np.ndarray, y: np.ndarray, freqs: list[Frequencia]) -> tuple[np.ndarray, np.ndarray]:
    """Modelo multi-senoidal (fases referidas a mean(t), como em ajustar_senoides) e resíduos."""
    t0 = float(np.mean(t))
    p = np.array([v for fr in freqs for v in (fr.frequencia, fr.amplitude, fr.fase)] + [0.0])
    m = _modelo(p, t - t0, len(freqs))
    m += float(np.mean(y - m))   # constante
    return m, y - m


def tempo_decorrelacao(residuos: np.ndarray, cadencia_d: float, max_lag: int = 2000) -> float:
    """Primeiro lag (em dias) em que a autocorrelação dos resíduos cai abaixo de 1/e.

    Ruído branco: ~1 cadência. Ruído correlacionado (sistemáticas, granulação,
    variabilidade não modelada): horas a dias.
    """
    r = residuos - residuos.mean()
    n = min(max_lag, r.size // 2)
    var = float(np.dot(r, r) / r.size)
    if var == 0:
        return cadencia_d
    for lag in range(1, n):
        if np.dot(r[:-lag], r[lag:]) / (r.size - lag) / var < np.exp(-1):
            return lag * cadencia_d
    return n * cadencia_d


def bootstrap_frequencias(t: np.ndarray, y: np.ndarray, freqs: list[Frequencia], n_replicas: int,
                          bloco_min_d: float, fator_bloco: float, semente: int) -> dict:
    """Bootstrap em blocos móveis dos resíduos (Künsch 1989).

    Cada réplica = modelo ajustado + resíduos reamostrados em blocos contíguos;
    todas as senoides são reajustadas. Blocos preservam a correlação temporal do
    ruído dentro de cada bloco, o que o σ analítico (MO99) ignora.

    Comprimento do bloco: max(bloco_min_d, fator_bloco × tempo de decorrelação).
    Reprodutível (semente fixa).
    """
    rng = np.random.default_rng(semente)
    modelo, res = _modelo_e_residuos(t, y, freqs)
    cad = float(np.median(np.diff(t)))
    tau = tempo_decorrelacao(res, cad)
    bloco = max(bloco_min_d, fator_bloco * tau)
    L = max(int(round(bloco / cad)), 1)
    n = res.size
    largura = 1.0 / float(np.ptp(t))
    f0 = [fr.frequencia for fr in freqs]
    a0 = [fr.amplitude for fr in freqs]
    ph0 = [fr.fase for fr in freqs]
    amostras_f = np.empty((n_replicas, len(freqs)))
    for i in range(n_replicas):
        inicios = rng.integers(0, n, size=int(np.ceil(n / L)))
        idx = (inicios[:, None] + np.arange(L)[None, :]).ravel()[:n] % n   # blocos circulares
        y_rep = modelo + res[idx]
        p = ajustar_senoides(t, y_rep, f0, a0, ph0, largura)
        amostras_f[i] = p[0:-1:3]
    sig_f = amostras_f.std(axis=0, ddof=1)
    return {"n_replicas": n_replicas, "bloco_d": bloco, "tempo_decorrelacao_d": tau,
            "sigma_frequencia": sig_f.tolist(),
            "sigma_periodo": (sig_f / np.array(f0) ** 2).tolist()}


def fap_surrogates(t: np.ndarray, y: np.ndarray, dy: np.ndarray | None, freqs: list[Frequencia],
                   grade: np.ndarray, potencia_observada: float, n_surrogates: int, semente: int,
                   janela_cd: float = 1.0) -> dict:
    """FAP empírica com ruído do mesmo espectro (suavizado) dos resíduos.

    Séries de ruído sintético com o espectro de potência dos resíduos — incluindo
    ruído vermelho — mas nenhum sinal coerente. FAP = fração de surrogates cujo
    pico máximo de LS supera o pico observado. Cada surrogate é comparado na
    mesma escala: a potência normalizada ('standard' = fração da variância
    explicada) observada é recalculada aqui sobre (senoide dominante + resíduos).
    Comparar com a potência na série completa seria injusto para sinais ricos em
    harmônicos, cuja fundamental explica só uma fração da variância total.

    Aproximação: a FFT trata as amostras como regularmente espaçadas (ignora as
    lacunas); adequado para cadência fixa com poucas lacunas.
    """
    from scipy.ndimage import median_filter

    rng = np.random.default_rng(semente)
    if freqs:
        _, res = _modelo_e_residuos(t, y, freqs)
        f1 = freqs[0]
        dominante = f1.amplitude * np.sin(2 * np.pi * f1.frequencia * (t - float(np.mean(t))) + f1.fase)
        ls_obs = LombScargle(t, res + dominante, dy, fit_mean=True, center_data=True, normalization="standard")
        potencia_observada = float(ls_obs.power(np.array([f1.frequencia]))[0])
    else:
        res = y - np.mean(y)
    # Modelo de ruído = espectro de potência dos resíduos SUAVIZADO (mediana móvel
    # de ~janela_cd), e não o espectro bruto. Correção da Fase 1b: a aleatorização
    # de fase pura preserva linhas espectrais, então harmônicos não removidos do
    # próprio sinal contaminavam os surrogates e geravam falsos negativos
    # (RR Lyr S40 e CM Dra S16 "rejeitadas" com S/N > 60). A mediana ignora linhas
    # estreitas. Geração pelo método de Timmer & König (1995): partes real e
    # imaginária gaussianas com variância dada pelo espectro suavizado.
    potencia = np.abs(np.fft.rfft(res - res.mean())) ** 2
    cad = float(np.median(np.diff(t)))
    df = 1.0 / (res.size * cad)
    n_jan = max(int(janela_cd / df) | 1, 5)
    # mediana → média de uma distribuição exponencial (potência de ruído): ÷ ln 2
    # Janela ADAPTATIVA: proporcional à frequência (±30%), com teto em janela_cd. Uma janela
    # fixa de 1 c/d faria a mediana, nas frequências baixas, ser dominada pelo ruído mais fraco
    # das frequências altas — subestimando o ruído vermelho exatamente onde estão os sinais de
    # período de dias, e tornando o teste permissivo para eles.
    n_bins = potencia.size
    suave = np.empty(n_bins)
    meio_max = max(n_jan // 2, 3)
    for i in range(n_bins):
        meio = int(min(max(3, 0.3 * i), meio_max))
        suave[i] = np.median(potencia[max(i - meio, 1):min(i + meio + 1, n_bins)]) if n_bins > 1 else potencia[i]
    suave /= np.log(2.0)
    desvio = np.sqrt(suave / 2.0)
    maximos = np.empty(n_surrogates)
    for i in range(n_surrogates):
        coef = desvio * (rng.normal(size=desvio.size) + 1j * rng.normal(size=desvio.size))
        coef[0] = 0.0
        s = np.fft.irfft(coef, n=res.size)
        ls = LombScargle(t, s, dy, fit_mean=True, center_data=True, normalization="standard")
        maximos[i] = ls.power(grade, method="fast", assume_regular_frequency=True).max()
    excedentes = int(np.sum(maximos >= potencia_observada))
    return {"n_surrogates": n_surrogates, "excedentes": excedentes,
            "fap": excedentes / n_surrogates, "fap_limite_superior": (excedentes + 1) / (n_surrogates + 1),
            "potencia_observada": potencia_observada, "max_surrogate_mediana": float(np.median(maximos)),
            "max_surrogate_p99": float(np.percentile(maximos, 99))}


# ---------------------------------------------------------------------------
# Box Least Squares (trânsitos / eclipses)
# ---------------------------------------------------------------------------

@dataclass
class ResultadoBLS:
    periodo: float
    t0: float
    duracao_d: float
    profundidade: float
    sigma_profundidade: float
    snr_profundidade: float
    profundidade_impar: float
    profundidade_par: float
    sigma_impar: float
    sigma_par: float
    n_periodos_grade: int
    resolucao_periodo_d: float
    periodos: np.ndarray | None = field(default=None, repr=False)
    potencia: np.ndarray | None = field(default=None, repr=False)

    def como_dict(self) -> dict:
        return {k: v for k, v in asdict(self).items() if k not in ("periodos", "potencia")}


def analisar_bls(t: np.ndarray, y: np.ndarray, dy: np.ndarray | None, cfg: ConfigBLS,
                 fator_frequencia: float = 1.0) -> ResultadoBLS:
    """BLS (Kovács, Zucker & Mazeh 2002): ajusta um modelo de "caixa" (fluxo
    constante com uma queda de duração D a cada P) e busca o melhor P.

    Ideal para trânsitos planetários e eclipses estreitos, que o LS representa mal
    (precisaria de dezenas de harmônicos).
    """
    t = np.asarray(t, float); y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    if dy is not None:
        dy = np.asarray(dy, float); ok &= np.isfinite(dy)
    t, y = t[ok], y[ok]
    dy = dy[ok] if dy is not None else None
    duracoes = np.array(cfg.duracoes_h) / 24.0
    baseline = float(np.ptp(t))
    bls = BoxLeastSquares(t, y, dy)
    periodos = bls.autoperiod(duracoes, minimum_period=cfg.periodo_min_d,
                              maximum_period=min(cfg.periodo_max_d, baseline / 2),
                              frequency_factor=fator_frequencia)
    res = bls.power(periodos, duracoes, objective="likelihood")
    i = int(np.argmax(res.power))
    # Nota (Fase 1b): o período do BLS é quantizado e pode ter viés de ~1e-4 d,
    # porque o BoxLeastSquares bina a fase internamente (~10 bins por duração).
    # Use-o como chute inicial; o período adotado vem de `efemeride_por_transitos`.
    p, t0, dur = float(res.period[i]), float(res.transit_time[i]), float(res.duration[i])
    stats = bls.compute_stats(p, dur, t0)
    prof, sprof = float(res.depth[i]), float(res.depth_err[i])
    di, de = stats["depth_odd"], stats["depth_even"]
    return ResultadoBLS(periodo=p, t0=t0, duracao_d=dur, profundidade=prof, sigma_profundidade=sprof,
                        snr_profundidade=prof / sprof if sprof > 0 else float("inf"),
                        profundidade_impar=float(di[0]), sigma_impar=float(di[1]),
                        profundidade_par=float(de[0]), sigma_par=float(de[1]),
                        n_periodos_grade=len(periodos), resolucao_periodo_d=p**2 / baseline,
                        periodos=np.asarray(res.period), potencia=np.asarray(res.power))


def _trapezio(t: np.ndarray, tc: float, dur: float, prof: float, fracao_ingresso: float) -> np.ndarray:
    """Queda trapezoidal: fundo plano + ingresso/egresso lineares (contínuo em tc)."""
    meia = dur / 2
    ing = max(fracao_ingresso * dur, 1e-6)
    d = np.abs(t - tc)
    queda = np.clip((meia - d) / ing, 0.0, 1.0)
    return 1.0 - prof * queda


def efemeride_por_transitos(t: np.ndarray, y: np.ndarray, periodo: float, t0: float, duracao: float,
                            profundidade: float, fracao_ingresso: float = 0.1,
                            min_cobertura: float = 0.8, iteracoes: int = 2) -> dict:
    """Período e incerteza a partir dos instantes centrais de cada trânsito.

    Para cada época n: ajusta o centro tc_n de um trapézio (profundidade e duração
    fixas) por χ² numa grade fina local; depois ajusta Tn = T0 + n·P por mínimos
    quadrados. σ_P vem da dispersão REAL dos instantes em torno da reta (inclui
    ruído correlacionado, manchas e eventuais variações de tempo de trânsito).

    É o procedimento padrão de efemérides de trânsito; substitui o critério
    Δ(log L) = 0,5 do BLS, que falhou na superfície serrilhada do modelo de caixa.

    Itera: a efeméride ajustada recentra as janelas da iteração seguinte.
    """
    resultado: dict = {"valido": False, "motivo": "sem iterações"}
    for _ in range(max(iteracoes, 1)):
        r = _efemeride_uma_vez(t, y, periodo, t0, duracao, profundidade, fracao_ingresso, min_cobertura)
        if not r["valido"]:
            return r if not resultado["valido"] else resultado
        resultado, periodo, t0 = r, r["periodo"], r["t0"]
    return resultado


def _efemeride_uma_vez(t, y, periodo, t0, duracao, profundidade, fracao_ingresso, min_cobertura) -> dict:
    cad = float(np.median(np.diff(t)))
    n_min = int(np.floor((t.min() - t0) / periodo)) - 1
    n_max = int(np.ceil((t.max() - t0) / periodo)) + 1
    epocas, centros = [], []
    for n in range(n_min, n_max + 1):
        tp = t0 + n * periodo
        janela = np.abs(t - tp) < 1.5 * duracao
        dentro = np.abs(t - tp) < duracao / 2
        if dentro.sum() < min_cobertura * duracao / cad or janela.sum() < 2 * dentro.sum():
            continue
        tj, yj = t[janela], y[janela]
        base = float(np.median(yj[np.abs(tj - tp) > 0.75 * duracao]))
        grade = tp + np.linspace(-0.25 * duracao, 0.25 * duracao, 241)
        chi2 = [np.sum((yj - base * _trapezio(tj, tc, duracao, profundidade, fracao_ingresso)) ** 2) for tc in grade]
        k = int(np.argmin(chi2))
        if k in (0, len(grade) - 1):
            continue   # mínimo na borda: trânsito mal definido nesta época
        epocas.append(n); centros.append(float(grade[k]))
    if len(epocas) < 3:
        return {"valido": False, "motivo": f"apenas {len(epocas)} trânsitos completos"}
    n = np.array(epocas, float); tc = np.array(centros)
    A = np.column_stack([np.ones_like(n), n])
    coef, *_ = np.linalg.lstsq(A, tc, rcond=None)
    res = tc - A @ coef
    s2 = float(np.sum(res**2) / (len(n) - 2))
    cov = s2 * np.linalg.inv(A.T @ A)
    return {"valido": True, "periodo": float(coef[1]), "sigma_periodo": float(np.sqrt(cov[1, 1])),
            "t0": float(coef[0]), "sigma_t0": float(np.sqrt(cov[0, 0])), "n_transitos": int(len(n)),
            "rms_o_menos_c_min": float(np.sqrt(np.mean(res**2)) * 1440)}


# ---------------------------------------------------------------------------
# Tolerância de comparação com valores publicados (Fase 0, §10)
# ---------------------------------------------------------------------------

def tolerancia_periodo(periodo: float, sigma_periodo: float, baseline: float,
                       variacao_intrinseca: float = 0.0, n_sigma: float = 3.0,
                       fracao_rayleigh: float = 0.1) -> float:
    """max(n·σ_P, fração·P²/T, ΔP_intrínseco).

    - n·σ_P: incerteza estatística (MO99, ruído branco: otimista).
    - fração·P²/T: piso proporcional ao elemento de resolução em período, evita
      tolerâncias irrealisticamente estreitas quando σ_P é minúsculo.
    - ΔP_intrínseco: variação física publicada (ex.: modulação Blazhko).
    """
    return float(max(n_sigma * sigma_periodo, fracao_rayleigh * periodo**2 / baseline, variacao_intrinseca))
