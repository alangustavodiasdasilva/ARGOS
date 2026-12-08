"""Varredura em lote e modo autônomo.

Fluxo por alvo: baixar → analisar → (se há sinal) cruzar catálogos → decidir
status → gravar no banco (+ relatório gráfico). Cada alvo é independente: uma
falha é registrada e a fila segue. Interrupções (Ctrl+C, queda de energia) são
recuperadas por `recuperar_interrompidos`.

Status finais possíveis nesta fase (regras explícitas em `decidir_status`):
  sem_deteccao · artefato · duvidosa · conhecida · contaminada · candidata_nova

`candidata_nova` significa APENAS: sinal periódico significativo + nenhum
registro de variabilidade nos catálogos consultados (todos com sucesso) + sem
indicador de suspeita alta + sinal em ≥2 setores do TESS + vizinhança no Gaia DR4
avaliada e sem vizinha capaz de produzir o sinal (regras de 2026-12-07; a 2ª fonte
só confirma no mesmo f, nunca em f/2 ou 2f) + análise de pixels (TPF/FFI) localizando a
fonte do sinal no alvo (`aplicar_pixels`; em vizinha => contaminada, fora do alvo ou
inconclusiva => duvidosa). Não é uma descoberta: ainda falta revisão humana.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import argos
from argos.config import Config
from argos.crossmatch import N_CATALOGOS, ResultadoCruzamento, comparar_periodo, cruzar
from argos.db import Banco
from argos.detect import fap_surrogates
from argos.download import (ErroAquisicao, SemDados, _com_retentativas, baixar_produtos, baixar_tic,
                            listar_produtos_regiao)
from argos.logs import obter_logger
from argos.pipeline import ResultadoAlvo, analisar_alvo
from argos.vizinhanca import avaliar_origem, consultar_vizinhas, resumo_texto

log = obter_logger("varredura")


# ---------------------------------------------------------------------------
# Seleção de alvos
# ---------------------------------------------------------------------------

def listar_alvos_regiao(ra: float, dec: float, raio_graus: float, cfg: Config) -> list[dict]:
    """Estrelas do TIC na região, dentro da faixa de magnitude configurada."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Catalogs

    v = cfg.varredura
    tabela = _com_retentativas(
        lambda: Catalogs.query_criteria(coordinates=SkyCoord(ra * u.deg, dec * u.deg), radius=raio_graus,
                                        catalog="TIC", Tmag=[v.tmag_min, v.tmag_max], objType="STAR"),
        f"consulta TIC ({ra:.4f}, {dec:.4f}, r={raio_graus}°)")

    def num(x):
        try:
            x = float(x)
            return x if np.isfinite(x) else None
        except (TypeError, ValueError):
            return None

    alvos = []
    for l in tabela:
        gaia = str(l["GAIA"]).strip()
        alvos.append({"tic": int(l["ID"]), "ra": num(l["ra"]), "dec": num(l["dec"]), "tmag": num(l["Tmag"]),
                      "teff": num(l["Teff"]), "logg": num(l["logg"]), "pmra": num(l["pmRA"]),
                      "pmdec": num(l["pmDEC"]), "gaia_dr3": gaia if gaia not in ("", "--", "nan") else None})
    return alvos


def adicionar_regiao(banco: Banco, ra: float, dec: float, raio_graus: float, cfg: Config, origem: str) -> int:
    # Consulta o TIC ANTES de registrar: se a consulta falhar, a região não fica
    # marcada como feita e será tentada de novo.
    alvos = listar_alvos_regiao(ra, dec, raio_graus, cfg)
    rid, nova = banco.registrar_regiao(round(ra, 5), round(dec, 5), raio_graus, origem)
    if not nova:
        log.info(f"região ({ra:.4f}, {dec:.4f}) já registrada (id {rid})")
        return 0
    novos = banco.adicionar_alvos(alvos, rid)
    # Uma consulta só para saber quais estrelas do campo têm curva de luz do TESS.
    # Se ela falhar, nada é marcado: os alvos seguem pelo caminho antigo (busca por estrela).
    com_dados = None
    try:
        produtos = listar_produtos_regiao(ra, dec, raio_graus, cfg)
        tics = {a["tic"] for a in alvos}
        produtos = {t: p for t, p in produtos.items() if t in tics}
        banco.gravar_produtos(produtos)
        sem = sorted(tics - set(produtos))
        banco.marcar_sem_dados(sem, f"MAST não lista curva de luz de {cfg.varredura.autores} para este alvo")
        com_dados = len(produtos)
    except ErroAquisicao as e:
        banco.evento("erro", f"Região {rid}: consulta de produtos falhou ({e}); alvos seguirão com busca individual")
    detalhe = f", {com_dados} com dados do TESS" if com_dados is not None else ""
    banco.evento("regiao", f"Região {rid} ({ra:.3f}, {dec:.3f}, r={raio_graus}°): {len(alvos)} estrelas{detalhe}")
    return novos


def proximo_campo(banco: Banco, cfg: Config) -> tuple[float, float]:
    """Campo seguinte de uma sequência pseudoaleatória uniforme na esfera (semente fixa:
    a sequência é reprodutível e continua de onde parou)."""
    n = banco.con.execute("SELECT COUNT(*) FROM regioes WHERE origem='autonomo'").fetchone()[0]
    rng = np.random.default_rng(cfg.varredura.semente_campos)
    pts = rng.uniform(size=(n + 1, 2))
    ra = float(360.0 * pts[n, 0])
    dec = float(np.degrees(np.arcsin(2 * pts[n, 1] - 1)))   # uniforme em sen(dec)
    return ra, dec


# ---------------------------------------------------------------------------
# Decisão de status
# ---------------------------------------------------------------------------

MIN_SETORES_COM_SINAL = 2   # sinal visto em um setor só nunca passa de "duvidosa"
MIN_CICLOS_POR_SETOR = 3.0  # menos ciclos completos que isto em algum setor: no máximo "duvidosa"


def veredicto_em_f(conf) -> str | None:
    """Veredicto da 2ª fonte contando como confirmação SÓ o pico na mesma frequência f do TESS.

    Regra de 2026-12-07: pico em f/2 ou 2f não confirma (caso TIC 198285961, "confirmada" em
    f/2 = 7,6 d com p = 0,0033). Um teste assim passa a valer como inconclusivo."""
    if conf is None:
        return None
    if any(t.veredicto == "confirmado" and t.relacao == "f" for t in conf.testes):
        return "confirmado"
    v = ["inconclusivo" if t.veredicto == "confirmado" else t.veredicto for t in conf.testes]
    if "nao_confirmado" in v:
        return "nao_confirmado"
    return "inconclusivo" if "inconclusivo" in v else "indisponivel"


def _setores_com_sinal(res: ResultadoAlvo) -> list[int]:
    return [a.setores[0] for a in (getattr(res, "por_setor", None) or []) if a.periodo_adotado]


def decidir_status(res: ResultadoAlvo, cruz: ResultadoCruzamento | None, conf=None,
                   viz: dict | None = None) -> tuple[str, str]:
    """Regras, em ordem. `conf` é o ResultadoConfirmacao (2ª fonte + Gaia DR4), se houve;
    `viz` é a avaliação de vizinhas do Gaia DR4 (`avaliar_origem`), se houve."""
    if res.status == "sem_deteccao" or cruz is None:
        return res.status, res.justificativa
    p = res.final.periodo_adotado if res.final else None
    if cruz.conhecida:
        r = cruz.registros_alvo[0]
        rel = comparar_periodo(p, r["periodo_d"]) if p else None
        nota = f"; período medido {p:.6f} d é {rel} em relação ao catalogado" if rel else ""
        return "conhecida", cruz.resumo() + nota
    dr4 = (conf.gaia_dr4 or {}) if conf is not None else {}
    var4 = dr4.get("variabilidade") or {}
    if dr4.get("phot_variable_flag") == "VARIABLE" or var4.get("catalogada"):
        # Regra de 2026-12-08: classe ou período nas tabelas vari_* do DR4 também conta como "já catalogada".
        classe = var4.get("classe") or dr4.get("phot_variable_best_class") or "sem classe"
        pers = "; ".join(f"período de {x['origem']} no Gaia = {x['periodo_d']:.6f} d ({comparar_periodo(p, x['periodo_d'])} em "
                         "relação ao medido)" for x in var4.get("periodos", []) if p)
        return "conhecida", (f"variabilidade já registrada no Gaia DR4 (fonte {dr4['source_id']}, indicador "
                             f"{dr4.get('phot_variable_flag') or 'ausente'}, classe {classe}){'; ' + pers if pers else ''}; "
                             f"ausente dos demais catálogos consultados. P medido = {p:.6f} d")
    if not cruz.completo:
        return "duvidosa", f"Sinal detectado (P = {p:.6f} d), mas {cruz.resumo()}: não é possível afirmar ausência de registro"
    if conf is not None and conf.erro_gaia:
        return "duvidosa", (f"Sinal detectado (P = {p:.6f} d) e sem registro nos catálogos do VizieR, mas a consulta ao "
                            f"Gaia DR4 falhou ({conf.erro_gaia}): não é possível afirmar ausência de registro")
    if res.status == "artefato":
        return res.status, res.justificativa
    if cruz.registros_vizinhos:
        return "contaminada", f"Sinal detectado (P = {p:.6f} d); {cruz.resumo()}: origem do sinal incerta"
    # Vizinhança (regra de 2026-12-07): vizinha do Gaia capaz de gerar o sinal sozinha => contaminada;
    # vizinhança não avaliada => não dá para descartar contaminação => no máximo duvidosa.
    if viz is not None and viz.get("avaliado") and (viz.get("capazes") or 0) > 0:
        return "contaminada", (f"Sinal detectado (P = {p:.6f} d) e sem registro em catálogos, mas {viz['capazes']} "
                               "vizinha(s) do Gaia DR4 na abertura poderia(m) produzir o sinal sozinha(s) por "
                               "conservação de fluxo: origem do sinal não atribuída sem análise de pixels")
    if viz is None or not viz.get("avaliado") or viz.get("amplitude_pico_a_pico") is None:
        motivo = "não houve avaliação" if viz is None else viz.get("motivo") or (
            "amplitude pico a pico indisponível" if viz.get("avaliado") else "alvo não identificado no Gaia DR4")
        return "duvidosa", (f"Sinal detectado (P = {p:.6f} d) e sem registro em catálogos, mas a vizinhança no Gaia "
                            f"DR4 não foi avaliada ({motivo}): não é possível descartar contaminação")
    if res.status == "duvidosa":
        return "duvidosa", res.justificativa + "; " + cruz.resumo()
    # Regra de 2026-12-08: com menos de 3 ciclos completos num setor, ruído vermelho e sistemáticas
    # imitam periodicidade com facilidade (um setor dura ~27 d: vale para períodos acima de ~9 d).
    ciclos = [a.baseline_d / a.periodo_adotado for a in res.por_setor
              if a.periodo_adotado and getattr(a, "baseline_d", None)]
    if ciclos and min(ciclos) < MIN_CICLOS_POR_SETOR:
        return "duvidosa", (f"Sinal detectado (P = {p:.6f} d) e sem registro em catálogos, mas cabem só "
                            f"{min(ciclos):.1f} ciclos num setor (mínimo {MIN_CICLOS_POR_SETOR:g}): com tão poucas "
                            "repetições não dá para separar periodicidade real de ruído correlacionado")
    com_sinal = _setores_com_sinal(res)
    if len(com_sinal) < MIN_SETORES_COM_SINAL:
        onde = f"setor {com_sinal[0]}" if com_sinal else "nenhum setor isolado"
        return "duvidosa", (f"Sinal detectado (P = {p:.6f} d) e sem registro em catálogos, mas visto em apenas "
                            f"{len(com_sinal)} setor(es) ({onde}): sinal de setor único não basta para candidata "
                            "(precisa reaparecer em outro setor do TESS)")
    vf = veredicto_em_f(conf)
    if vf == "nao_confirmado":
        return "duvidosa", (f"Sinal detectado no TESS (P = {p:.6f} d) e sem registro em catálogos, mas NÃO reaparece em "
                            f"fonte independente com sensibilidade suficiente: {conf.resumo()}. Possível sinal de vizinha "
                            "ou artefato do TESS")
    extra = ""
    if conf is not None:
        if dr4.get("phot_variable_flag") == "POSSIBLE":
            extra += " Gaia DR4 marca a fonte como variável POSSÍVEL (não confirmada)."
        extra += {"confirmado": " Período CONFIRMADO (mesmo f) em instrumento independente: ",
                  "inconclusivo": " 2ª fonte inconclusiva (pico em f/2 ou 2f não conta): ",
                  "indisponivel": " Sem 2ª fonte disponível: "}[vf]
        extra += conf.resumo() + "."
    return "candidata_nova", (f"Sinal detectado (P = {p:.6f} d); {cruz.resumo()} e sem registro de variabilidade "
                              f"confirmada no Gaia DR4.{extra} Pendente: análise de pixels e revisão humana")


def aplicar_pixels(status: str, justificativa: str, pix: dict | None) -> tuple[str, str]:
    """Regra da análise de pixels (2026-12-07), aplicada só a quem chegou a candidata_nova.

    `pix` é `ResultadoPixels.como_dict()` (argos.pixels), ou None se a análise não rodou.
    - pixels_no_alvo: a fonte do sinal ajustada na imagem de pixels cai no alvo -> mantém candidata_nova;
    - pixels_em_vizinha: cai numa vizinha do Gaia DR4 capaz de produzir o sinal -> contaminada;
    - pixels_fora_do_alvo: longe do alvo e de toda vizinha catalogada -> duvidosa;
    - inconclusivo / não rodou: mesma lógica da vizinhança não avaliada -> duvidosa (sem localizar
      a fonte não dá para descartar contaminação)."""
    if status != "candidata_nova":
        return status, justificativa
    pix = pix or {"veredito": "pixels_inconclusivo", "motivo": "análise de pixels não executada"}
    v, motivo = pix.get("veredito"), pix.get("motivo") or "sem detalhes"
    base = justificativa.replace(" Pendente: análise de pixels e revisão humana", "")
    if v == "pixels_no_alvo":
        return "candidata_nova", f"{base} Pixels: sinal localizado no alvo ({motivo}). Pendente: revisão humana"
    if v == "pixels_em_vizinha":
        return "contaminada", f"{base} Mas a análise de pixels localiza a fonte do sinal numa vizinha: {motivo}"
    if v == "pixels_fora_do_alvo":
        return "duvidosa", (f"{base} Mas a análise de pixels coloca a fonte do sinal fora do alvo, sem vizinha "
                            f"catalogada compatível: {motivo}")
    return "duvidosa", (f"{base} Mas a análise de pixels foi inconclusiva ({motivo}): não é possível confirmar que "
                        "o sinal vem do alvo")


# ---------------------------------------------------------------------------
# Processamento
# ---------------------------------------------------------------------------

def processar_alvo(banco: Banco, tic: int, cfg: Config) -> str:
    from argos.report import gerar_relatorio

    from argos.confirmacao import confirmar

    alvo = banco.alvo(tic)
    produtos = banco.produtos(tic)
    if produtos:
        banco.progresso(tic, 1, "baixando as curvas de luz do TESS (endereços já conhecidos)")
        arquivos = baixar_produtos(tic, produtos, cfg)
    else:
        banco.progresso(tic, 1, "buscando e baixando as curvas de luz do TESS no arquivo MAST")
        arquivos = baixar_tic(tic, cfg)
    setores = ", ".join(str(a.setor) for a in arquivos)
    banco.progresso(tic, 2, f"limpando os dados e procurando períodos (setores {setores}, {arquivos[0].autor})")
    res = analisar_alvo(f"TIC {tic}", cfg, [a.setor for a in arquivos], "ls")
    cruz = conf = viz = None
    final = res.final
    dom = final.ls.dominante if final and final.ls else None
    desenho = dados_para_desenho(res) if final is not None and final.periodo_adotado else None
    if res.status != "sem_deteccao":
        pm = None
        if alvo is not None and alvo["pmra"] is not None and alvo["pmdec"] is not None:
            pm = float(np.hypot(alvo["pmra"], alvo["pmdec"]))
        ra = alvo["ra"] if alvo is not None and alvo["ra"] is not None else arquivos[0].metadados["RA_OBJ"]
        dec = alvo["dec"] if alvo is not None and alvo["dec"] is not None else arquivos[0].metadados["DEC_OBJ"]
        tmag = alvo["tmag"] if alvo is not None else arquivos[0].metadados.get("TESSMAG")
        banco.progresso(tic, 3, f"sinal encontrado (P = {final.periodo_adotado:.5f} d); consultando {N_CATALOGOS} catálogos de variáveis")
        cruz = cruzar(ra, dec, pm, cfg, tic=tic)
        if not cruz.conhecida and dom is not None:
            # Estrelas já catalogadas não precisam de confirmação: poupa os serviços externos.
            banco.progresso(tic, 4, "sem registro nos catálogos; procurando o mesmo período no Gaia DR4 e no ZTF")
            conf = confirmar(ra, dec, pm, tmag, dom.frequencia, final.baseline_d, dom.amplitude, cfg)
            banco.progresso(tic, 4, "contando as vizinhas no Gaia DR4 que poderiam produzir o sinal")
            try:
                viz = avaliar_origem(consultar_vizinhas(ra, dec, pm, tmag, cfg), pico_a_pico(desenho))
            except Exception as e:  # noqa: BLE001 — falha de rede não pode virar "sem vizinhas"
                viz = {"avaliado": False, "motivo": f"consulta ao Gaia DR4 falhou ({type(e).__name__}: {str(e)[:120]})"}
    banco.progresso(tic, 5, "decidindo a situação e gravando no banco")
    status, justificativa = decidir_status(res, cruz, conf, viz)
    surr = None
    if status == "candidata_nova" and final is not None and final.ls is not None and final.ls.grade is not None:
        # Última barreira antes do rótulo de candidata: ruído com o MESMO espectro dos resíduos
        # consegue produzir um pico tão forte? Regra acrescentada em 2026-12-07, depois de 3
        # "candidatas" em 76 estrelas, todas com S/N entre 5 e 7 e períodos de dias — o perfil
        # típico de ruído correlacionado do TESS. Custa ~1 min, mas só roda para estas poucas.
        banco.progresso(tic, 5, "candidata em potencial: simulando ruído com o mesmo espectro para testar o sinal")
        series = [res.curvas_pdc[s].series_analise() for s in final.setores]
        ts = np.concatenate([x[0] for x in series]); ys = np.concatenate([x[1] for x in series])
        ds = np.concatenate([x[2] for x in series])
        surr = fap_surrogates(ts, ys, ds, final.ls.frequencias, final.ls.grade, 0.0,
                              cfg.varredura.n_surrogates_candidata, cfg.deteccao.semente)
        if surr["excedentes"] > 0:
            status = "duvidosa"
            justificativa = (f"Sinal fraco (P = {final.periodo_adotado:.6f} d, S/N {dom.snr:.1f}) que NÃO se distingue do "
                             f"ruído: {surr['excedentes']} de {surr['n_surrogates']} séries de ruído simulado com o mesmo "
                             "espectro produziram um pico igual ou maior. Sem registro em catálogos, mas provavelmente "
                             "ruído correlacionado do instrumento")
        else:
            justificativa += (f" Teste de ruído: nenhuma de {surr['n_surrogates']} simulações com o mesmo espectro "
                              f"reproduziu o pico (FAP < {surr['fap_limite_superior']:.1e}).")
    if viz is not None and status == "candidata_nova":
        justificativa += " Vizinhança: " + resumo_texto(viz)[1] + "."
    pix = rp = None
    if status == "candidata_nova":
        # Última barreira (regra de 2026-12-07): de onde vem o sinal na imagem de pixels (TPF/FFI)?
        # Só roda para as poucas que chegam aqui: baixa pixels e leva alguns minutos por setor.
        banco.progresso(tic, 5, "candidata em potencial: localizando a fonte do sinal nos pixels (TPF/FFI)")
        try:
            from argos.pixels import investigar
            info = {"ra": ra, "dec": dec, "tmag": tmag, "pm": pm,
                    "pmra": alvo["pmra"] if alvo is not None else None,
                    "pmdec": alvo["pmdec"] if alvo is not None else None}
            rp, _ = investigar(tic, [a.setor for a in arquivos], final.periodo_adotado, cfg,
                               pico_a_pico=pico_a_pico(desenho), info_tic=info)
            pix = rp.como_dict()
        except Exception as e:  # noqa: BLE001 — falha na análise de pixels não pode virar "no alvo"
            pix = {"veredito": "pixels_inconclusivo",
                   "motivo": f"análise de pixels falhou ({type(e).__name__}: {str(e)[:120]})"}
        status, justificativa = aplicar_pixels(status, justificativa, pix)
    res.status, res.justificativa = status, justificativa

    pasta = str(gerar_relatorio(res, cfg)) if res.final is not None else None
    crowd = [a.metadados.get("CROWDSAP") for a in arquivos if a.metadados.get("CROWDSAP") is not None]
    resumo = {"versao_argos": argos.__version__, "hash_config": cfg.hash(),
              "setores": ",".join(str(a.setor) for a in arquivos),
              "autor_dados": ",".join(sorted({a.autor for a in arquivos})), "metodo": "ls",
              "status": status, "justificativa": justificativa,
              "periodo_d": final.periodo_adotado if final else None,
              "sigma_periodo_d": final.sigma_periodo if final else None,
              "amplitude": dom.amplitude if dom else None, "snr": dom.snr if dom else None,
              "fap": final.ls.fap_dominante if final and final.ls else None,
              "n_frequencias": len(final.ls.frequencias) if final and final.ls else 0,
              "crowdsap": float(np.mean(crowd)) if crowd else None, "pasta_relatorio": pasta,
              "confirmacao": veredicto_em_f(conf)}
    indicadores = [{"serie": a.rotulo, **i.como_dict()} for a in res.por_setor + res.blocos for i in a.indicadores]
    indicadores += [{"serie": "geral", **i.como_dict()} for i in res.indicadores_gerais]
    resultados = res.como_dict()
    if desenho is not None:
        resultados["desenho"] = desenho
        try:    # forma da curva (R21, φ21...): só medida; não entra na decisão de status
            from argos.fourier import de_resultado
            resultados["fourier"] = de_resultado(res)
        except Exception as e:  # noqa: BLE001 — acessório: falha aqui não pode derrubar a análise
            resultados["fourier"] = {"medido": False, "motivo": f"falha: {type(e).__name__}: {str(e)[:120]}"}
    if surr is not None:
        resultados["surrogates"] = surr
        indicadores.append({"serie": final.rotulo, "codigo": "teste_de_ruido",
                            "nivel": "alto" if surr["excedentes"] > 0 else "informativo",
                            "descricao": f"{surr['excedentes']} de {surr['n_surrogates']} simulações de ruído com o mesmo "
                                         "espectro produziram pico igual ou maior que o observado",
                            "valores": surr})
    if viz is not None:
        resultados["vizinhanca"] = viz
        nivel, frase = resumo_texto(viz)
        indicadores.append({"serie": "vizinhança", "codigo": "origem_do_sinal", "nivel": nivel, "descricao": frase,
                            "valores": {"capazes": viz.get("capazes"), "n_na_abertura": viz.get("n_na_abertura")}})
    if pix is not None:
        resultados["pixels"] = pix
        if rp is not None:
            indicadores.append(rp.indicador())
            if pasta:
                try:
                    from argos.pixels import figura, gravar_json
                    gravar_json(rp, Path(pasta)); figura(rp, Path(pasta))
                except Exception:  # noqa: BLE001 — a figura é acessória; o veredito já está gravado
                    pass
        else:
            indicadores.append({"serie": "pixels", "codigo": "pixels_inconclusivo", "nivel": "medio",
                                "descricao": "Análise de pixels: " + pix["motivo"], "valores": {}})
    if conf is not None:
        resultados["confirmacao"] = conf.como_dict()
        nivel = {"confirmado": "informativo", "nao_confirmado": "alto"}.get(veredicto_em_f(conf), "medio")
        indicadores.append({"serie": "2ª fonte", "codigo": "segunda_fonte", "nivel": nivel,
                            "descricao": conf.resumo(), "valores": {"veredicto": veredicto_em_f(conf), "veredicto_bruto": conf.veredicto}})
    if cruz is not None:
        resultados["cruzamento"] = {"completo": cruz.completo, "raio_match_arcsec": cruz.raio_match_arcsec,
                                    "registros_alvo": cruz.registros_alvo, "registros_vizinhos": cruz.registros_vizinhos}
    banco.gravar_analise(tic, resumo, resultados, indicadores, cruz.consultas if cruz else [])
    return status


def pico_a_pico(desenho: dict | None) -> float | None:
    """Variação total observada na curva dobrada (máximo − mínimo das medianas por fase)."""
    if not desenho:
        return None
    v = [x for x in desenho.get("dobrada", []) if x is not None]
    return float(max(v) - min(v)) if len(v) >= 2 else None


def dados_para_desenho(res: ResultadoAlvo, n_fase: int = 120, n_espectro: int = 240, n_tempo: int = 600) -> dict:
    """Versões compactas dos DADOS REAIS para o painel desenhar (nada é sintetizado):
    curva dobrada (mediana por bin de fase), espectro de amplitude (máximo por bin)
    e curva de luz no tempo (mediana por bin)."""
    final = res.final
    series = [res.curvas_pdc[s].series_analise() for s in final.setores]
    t = np.concatenate([x[0] for x in series]); y = np.concatenate([x[1] for x in series])
    p = final.periodo_adotado
    fase = (t / p) % 1.0
    idx = np.minimum((fase * n_fase).astype(int), n_fase - 1)
    dobrada = [float(np.median(y[idx == i])) if np.any(idx == i) else None for i in range(n_fase)]
    # desloca para o mínimo ficar em fase 0,25 (visual estável entre análises)
    validos = [v if v is not None else np.inf for v in dobrada]
    k = (int(np.argmin(validos)) - n_fase // 4) % n_fase
    dobrada = dobrada[k:] + dobrada[:k]
    it = np.minimum(((t - t.min()) / max(np.ptp(t), 1e-9) * n_tempo).astype(int), n_tempo - 1)
    tempo = [float(np.median(y[it == i])) if np.any(it == i) else None for i in range(n_tempo)]
    d = {"dobrada": [None if v is None else round(v, 6) for v in dobrada],
         "tempo": [None if v is None else round(v, 6) for v in tempo],
         "t_inicio": float(t.min()), "t_fim": float(t.max()), "periodo_d": p}
    if final.ls is not None and final.ls.grade is not None:
        g, a = final.ls.grade, final.ls.amplitude_espectro
        cortes = np.linspace(0, len(g), n_espectro + 1).astype(int)
        d["espectro"] = [round(float(a[i:j].max()), 8) if j > i else 0.0 for i, j in zip(cortes[:-1], cortes[1:])]
        d["f_min"], d["f_max"] = float(g[0]), float(g[-1])
    return d


@dataclass
class ResumoExecucao:
    processados: int = 0
    por_status: dict | None = None
    erros: int = 0
    sem_dados: int = 0


def executar_fila(banco: Banco, cfg: Config, max_alvos: int | None = None,
                  ao_processar=None, deve_parar=None) -> ResumoExecucao:
    """Processa a fila até esvaziar (ou até `max_alvos`). Seguro para interromper.

    `deve_parar`: função sem argumentos consultada entre uma estrela e outra
    (pausa pedida pelo painel); a estrela em andamento sempre termina.
    """
    rec = banco.recuperar_interrompidos()
    if rec:
        banco.evento("retomada", f"{rec} alvo(s) interrompido(s) voltaram para a fila")
    r = ResumoExecucao(por_status={})
    while (max_alvos is None or r.processados < max_alvos) and not (deve_parar and deve_parar()):
        tic = banco.proximo_pendente(cfg.varredura.max_tentativas)
        if tic is None:
            break
        banco.marcar(tic, "processando")
        try:
            status = processar_alvo(banco, tic, cfg)
            banco.marcar(tic, "concluido")
            r.por_status[status] = r.por_status.get(status, 0) + 1
            if status == "candidata_nova":
                banco.evento("candidata", f"TIC {tic}: candidata nova")
        except SemDados as e:
            banco.marcar(tic, "sem_dados", str(e))
            r.sem_dados += 1
            status = "sem_dados"
        except KeyboardInterrupt:
            banco.marcar(tic, "pendente")
            banco.progresso(None)
            raise
        except Exception as e:  # noqa: BLE001 — um alvo com problema não pode parar a fila
            log.exception(f"TIC {tic}: falha no processamento")
            banco.marcar(tic, "erro", f"{type(e).__name__}: {e}"[:500], conta_tentativa=True)
            r.erros += 1
            status = "erro"
        banco.progresso(None)
        r.processados += 1
        if ao_processar:
            ao_processar(tic, status)
        time.sleep(cfg.varredura.pausa_entre_alvos_s)
    return r


def modo_autonomo(banco: Banco, cfg: Config, max_alvos: int | None = None, ao_processar=None,
                  deve_parar=None) -> ResumoExecucao:
    """Laço contínuo: esvazia a fila; quando vazia, sorteia o próximo campo do céu.

    Para com Ctrl+C (ou ao atingir `max_alvos`); ao reiniciar, continua de onde parou.
    """
    total = ResumoExecucao(por_status={})
    banco.evento("inicio", "Modo autônomo iniciado")
    try:
        while (max_alvos is None or total.processados < max_alvos) and not (deve_parar and deve_parar()):
            restante = None if max_alvos is None else max_alvos - total.processados
            r = executar_fila(banco, cfg, restante, ao_processar, deve_parar)
            total.processados += r.processados
            total.erros += r.erros
            total.sem_dados += r.sem_dados
            for k, v in r.por_status.items():
                total.por_status[k] = total.por_status.get(k, 0) + v
            if (max_alvos is not None and total.processados >= max_alvos) or (deve_parar and deve_parar()):
                break
            ra, dec = proximo_campo(banco, cfg)
            banco.progresso(0, 0, f"fila vazia; consultando o catálogo TIC para o próximo campo "
                                  f"(RA {ra:.3f}°, Dec {dec:+.3f}°, raio {cfg.varredura.raio_campo_graus}°)")
            try:
                adicionar_regiao(banco, ra, dec, cfg.varredura.raio_campo_graus, cfg, "autonomo")
            except ErroAquisicao as e:
                banco.evento("erro", f"Falha ao consultar o TIC para o campo ({ra:.3f}, {dec:.3f}): {e}")
                for _ in range(60):      # espera 1 min, mas atende a um pedido de pausa
                    if deve_parar and deve_parar():
                        break
                    time.sleep(1)
    finally:
        banco.progresso(None)
        banco.evento("fim", f"Modo autônomo parou após {total.processados} alvos")
    return total
