"""Orquestração: dados locais → limpeza → detecção → validação → resultado.

Estratégia temporal
-------------------
Cada setor é analisado isoladamente (sistemáticas mudam de setor para setor).
Setores *contíguos* (sem grande lacuna entre eles) são também analisados em
conjunto: a linha de base maior melhora a resolução em frequência (~1/T).
Setores separados por meses/anos NÃO são combinados nesta fase: a lacuna gera
aliases de contagem de ciclos (não se sabe quantos ciclos ocorreram no
intervalo), o que exige análise O−C dedicada.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from argos.clean import CurvaProcessada, preparar_curva
from argos.config import Config
from argos.detect import (ResultadoBLS, ResultadoLS, analisar_bls, analisar_lomb_scargle,
                          efemeride_por_transitos)
from argos.download import ArquivoLC, ErroAquisicao, Repositorio, ler_lc
from argos.logs import obter_logger
from argos.vetting import (Indicador, consistencia_setores, verificar_crowdsap, verificar_instrumental,
                           verificar_par_impar_transito, verificar_periodo_duplo, verificar_sap_pdc)

log = obter_logger("pipeline")

LACUNA_MAX_CONTIGUO_D = 10.0   # setores consecutivos têm lacunas de ~1 d entre si
CICLOS_MINIMOS_PERIODO_FIRME = 10.0   # abaixo disto, o período fica limitado pela resolução (P²/T)
BIN_BLS_MIN = 10.0             # binagem para BLS: trânsitos de horas ficam bem amostrados


@dataclass
class Analise:
    """Resultado de uma série (um setor ou um bloco de setores contíguos)."""
    rotulo: str
    setores: list[int]
    n_pontos: int
    baseline_d: float
    ls: ResultadoLS | None = None
    bls: ResultadoBLS | None = None
    periodo_adotado: float | None = None
    sigma_periodo: float | None = None
    indicadores: list[Indicador] = field(default_factory=list)
    efemeride: dict | None = None

    def como_dict(self) -> dict:
        return {"rotulo": self.rotulo, "setores": self.setores, "n_pontos": self.n_pontos,
                "efemeride": self.efemeride,
                "baseline_d": self.baseline_d, "periodo_adotado": self.periodo_adotado,
                "sigma_periodo": self.sigma_periodo,
                "ls": self.ls.como_dict() if self.ls else None,
                "bls": self.bls.como_dict() if self.bls else None,
                "indicadores": [i.como_dict() for i in self.indicadores]}


@dataclass
class ResultadoAlvo:
    alvo: str
    metodo: str
    arquivos: list[ArquivoLC]
    curvas_pdc: dict[int, CurvaProcessada]
    curvas_sap: dict[int, CurvaProcessada]
    por_setor: list[Analise]
    blocos: list[Analise]
    final: Analise | None
    indicadores_gerais: list[Indicador]
    status: str
    justificativa: str

    def como_dict(self) -> dict:
        return {"alvo": self.alvo, "metodo": self.metodo, "status": self.status,
                "justificativa": self.justificativa,
                "arquivos": [a.como_dict() for a in self.arquivos],
                "limpeza": {str(s): c.etapas for s, c in self.curvas_pdc.items()},
                "por_setor": [a.como_dict() for a in self.por_setor],
                "blocos": [a.como_dict() for a in self.blocos],
                "final": self.final.como_dict() if self.final else None,
                "indicadores_gerais": [i.como_dict() for i in self.indicadores_gerais]}


def binar(t: np.ndarray, y: np.ndarray, dy: np.ndarray, largura_d: float):
    idx = np.floor((t - t.min()) / largura_d).astype(int)
    _, inv, cont = np.unique(idx, return_inverse=True, return_counts=True)
    tb = np.bincount(inv, t) / cont
    yb = np.bincount(inv, y) / cont
    dyb = np.sqrt(np.bincount(inv, dy**2)) / cont
    return tb, yb, dyb


def _analisar_serie(rotulo, setores, t, y, dy, cfg: Config, metodo: str,
                    sap: tuple[np.ndarray, np.ndarray], crowdsap: float | None) -> Analise:
    a = Analise(rotulo=rotulo, setores=setores, n_pontos=int(t.size), baseline_d=float(np.ptp(t)))
    if metodo == "bls":
        tb, yb, dyb = binar(t, y, dy, BIN_BLS_MIN / 1440)
        a.bls = analisar_bls(tb, yb, dyb, cfg.bls)
        a.periodo_adotado = a.bls.periodo
        # Fase 1b: período e σ pela efeméride dos trânsitos individuais (dados não binados).
        ef = efemeride_por_transitos(t, y, a.bls.periodo, a.bls.t0, a.bls.duracao_d, a.bls.profundidade)
        a.efemeride = ef
        if ef["valido"]:
            a.periodo_adotado, a.sigma_periodo = ef["periodo"], ef["sigma_periodo"]
        else:
            # sem efeméride: σ conservador = elemento de resolução em período (P²/T)
            a.sigma_periodo = a.bls.resolucao_periodo_d
            a.indicadores.append(Indicador("efemeride", "medio", f"Efeméride não ajustada: {ef['motivo']}", ef))
        # Par/ímpar com erro empírico nos dados não binados (o erro formal do BLS
        # subestimou a incerteza: falso "8σ" em WASP-18 b no primeiro teste).
        a.indicadores.append(verificar_par_impar_transito(t, y, a.bls.periodo, a.bls.t0, cfg.vetting))
        a.indicadores.append(verificar_crowdsap(crowdsap, None, cfg.vetting))
        a.indicadores.append(verificar_instrumental(a.periodo_adotado, a.baseline_d, cfg.vetting))
        return a

    a.ls = analisar_lomb_scargle(t, y, dy, cfg.deteccao)
    if not a.ls.detectado:
        return a
    f1 = a.ls.dominante
    ind, p = verificar_periodo_duplo(t, y, f1.periodo, cfg.vetting)
    a.indicadores.append(ind)
    a.periodo_adotado = p
    # σ adotado: bootstrap em blocos (inclui ruído correlacionado) quando disponível;
    # senão MO99 (ruído branco, otimista). Se P = 2/f1, σ_P = 2·σ_f/f1² = 2·σ_P(LS).
    # Adota-se o MAIOR dos dois: nos alvos de referência o bootstrap ficou entre
    # 0,6× (AE UMa) e 240× (AU Mic) o valor de MO99; valores abaixo de 1 estão
    # dentro da tolerância de calibração (fator 2) e não justificam reduzir σ.
    s = max(f1.sigma_periodo, f1.sigma_periodo_bootstrap or 0.0)
    a.sigma_periodo = 2 * s if p != f1.periodo else s
    # Poucos ciclos observados: o erro formal (que supõe uma senoide estável) promete precisão
    # que os dados não têm. Caso real (TIC 198285961, ~6 ciclos em 25 d, amplitude variável): o
    # período saiu 4,41 d ou 3,87 d conforme o ajuste, com erro formal de milésimos de dia.
    # Piso adotado: um quarto do elemento de resolução em período (P²/T), e um indicador.
    n_ciclos = a.baseline_d / p
    if n_ciclos < CICLOS_MINIMOS_PERIODO_FIRME:
        piso = p * p / (4.0 * a.baseline_d)
        if piso > a.sigma_periodo:
            a.sigma_periodo = piso
        a.indicadores.append(Indicador(
            "poucos_ciclos", "medio",
            f"Só {n_ciclos:.1f} ciclos observados: o período é conhecido a ±{a.sigma_periodo:.2f} d "
            f"(resolução dos dados), não com a precisão do ajuste",
            {"n_ciclos": float(n_ciclos), "piso_sigma_periodo_d": float(piso)}))
    ind_sap = verificar_sap_pdc(sap[0], sap[1], t, y, f1.frequencia, cfg.vetting)
    a.indicadores.append(ind_sap)
    a.indicadores.append(verificar_crowdsap(crowdsap, ind_sap.valores["razao_sap_pdc"], cfg.vetting))
    a.indicadores.append(verificar_instrumental(p, a.baseline_d, cfg.vetting))
    return a


def _crowdsap(arquivos: list[ArquivoLC], setores: list[int]) -> float | None:
    v = [a.metadados.get("CROWDSAP") for a in arquivos if a.setor in setores]
    v = [x for x in v if x is not None]
    return float(np.mean(v)) if v else None


def blocos_contiguos(curvas: dict[int, CurvaProcessada]) -> list[list[int]]:
    setores = sorted(curvas)
    grupos: list[list[int]] = []
    for s in setores:
        if grupos:
            anterior = curvas[grupos[-1][-1]]
            if curvas[s].tempo.min() - anterior.tempo.max() < LACUNA_MAX_CONTIGUO_D:
                grupos[-1].append(s)
                continue
        grupos.append([s])
    return grupos


def analisar_alvo(alvo: str, cfg: Config, setores: list[int] | None = None, metodo: str = "ls") -> ResultadoAlvo:
    if metodo not in ("ls", "bls"):
        raise ValueError("metodo deve ser 'ls' ou 'bls'")
    arquivos = Repositorio(cfg).arquivos(alvo)
    if setores:
        arquivos = [a for a in arquivos if a.setor in setores]
    if not arquivos:
        raise ErroAquisicao(f"Nenhum dado local para '{alvo}'. Rode antes: argos baixar --alvo \"{alvo}\"")

    pdc: dict[int, CurvaProcessada] = {}
    sap: dict[int, CurvaProcessada] = {}
    for arq in arquivos:
        lc = ler_lc(arq)
        pdc[arq.setor] = preparar_curva(lc, "pdcsap_flux", cfg.limpeza, cfg.dados.quality_bitmask)
        sap[arq.setor] = preparar_curva(lc, "sap_flux", cfg.limpeza, cfg.dados.quality_bitmask)

    por_setor = []
    for s in sorted(pdc):
        t, y, dy = pdc[s].series_analise()
        ts, ys, _ = sap[s].series_analise()
        log.info(f"{alvo}: analisando setor {s} ({t.size} pontos)")
        por_setor.append(_analisar_serie(f"S{s}", [s], t, y, dy, cfg, metodo, (ts, ys), _crowdsap(arquivos, [s])))

    blocos = []
    for grupo in blocos_contiguos(pdc):
        if len(grupo) < 2:
            continue
        series = [pdc[s].series_analise() for s in grupo]
        t = np.concatenate([x[0] for x in series]); y = np.concatenate([x[1] for x in series])
        dy = np.concatenate([x[2] for x in series])
        ss = [sap[s].series_analise() for s in grupo]
        sap_bloco = (np.concatenate([x[0] for x in ss]), np.concatenate([x[1] for x in ss]))
        log.info(f"{alvo}: analisando bloco contíguo {grupo} ({t.size} pontos)")
        blocos.append(_analisar_serie("S" + "+".join(map(str, grupo)), grupo, t, y, dy, cfg, metodo, sap_bloco,
                                      _crowdsap(arquivos, grupo)))

    medidas = [(a.setores[0], a.periodo_adotado, a.sigma_periodo) for a in por_setor if a.periodo_adotado]
    gerais = [consistencia_setores(medidas)]
    # Reprodutibilidade: um sinal astrofísico estável deve aparecer em todos os setores
    # observados. Regra acrescentada após a primeira "candidata" da varredura real
    # (TIC 231500287: S/N 6,3 em um setor, nada no outro). É conservadora: sinais reais
    # que mudam de amplitude (manchas) também caem aqui e ficam para revisão.
    if len(por_setor) >= 2 and 0 < len(medidas) < len(por_setor):
        sem = [a.setores[0] for a in por_setor if not a.periodo_adotado]
        gerais.append(Indicador(
            "reprodutibilidade", "alto",
            f"Sinal detectado em {len(medidas)} de {len(por_setor)} setores; ausente no(s) setor(es) {sem}",
            {"setores_com_sinal": [m[0] for m in medidas], "setores_sem_sinal": sem}))

    candidatos = [a for a in blocos + por_setor if a.periodo_adotado]
    final = max(candidatos, key=lambda a: a.baseline_d) if candidatos else None
    status, just = _decidir_status(final, por_setor, gerais)
    return ResultadoAlvo(alvo=alvo, metodo=metodo, arquivos=arquivos, curvas_pdc=pdc, curvas_sap=sap,
                         por_setor=por_setor, blocos=blocos, final=final, indicadores_gerais=gerais,
                         status=status, justificativa=just)


def _decidir_status(final: Analise | None, por_setor: list[Analise], gerais: list[Indicador]) -> tuple[str, str]:
    """Regras explícitas (Fase 1, sem cruzamento de catálogos): só há
    'sem_deteccao', 'artefato', 'duvidosa' ou 'em_validacao'. O status
    'candidata_nova' exige as consultas a catálogos da Fase 3."""
    if final is None:
        motivos = "; ".join(a.ls.motivo for a in por_setor if a.ls)
        return "sem_deteccao", f"Nenhum sinal acima dos limiares em nenhum setor ({motivos})"
    todos = final.indicadores + gerais
    # 'periodo_duplo' alto não é suspeita: é a correção P → 2P (binária eclipsante).
    altos = [i for i in todos if i.nivel == "alto" and i.codigo != "periodo_duplo"]
    if any(i.codigo == "periodo_instrumental" for i in altos):
        return "artefato", "Período coincide com escala instrumental: " + "; ".join(i.descricao for i in altos)
    if altos:
        return "duvidosa", "Indicadores de suspeita alta: " + "; ".join(i.descricao for i in altos)
    return "em_validacao", (f"Sinal detectado (P = {final.periodo_adotado:.6f} d, série {final.rotulo}); "
                            "aguarda cruzamento de catálogos e análise de contaminação (Fase 3)")
