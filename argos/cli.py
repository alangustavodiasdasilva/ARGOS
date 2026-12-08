"""Interface de linha de comando do ARGOS (Fase 1: baixar, analisar, diagnostico)."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Optional

import typer

from argos import __version__
from argos.config import carregar_config
from argos.logs import configurar_logs

app = typer.Typer(help="ARGOS — investigação de variabilidade estelar com dados TESS.", no_args_is_help=True,
                  add_completion=False)


def _setores(texto: Optional[str]) -> Optional[list[int]]:
    if not texto:
        return None
    return [int(x) for x in texto.replace(" ", "").split(",") if x]


def _iniciar(config: Optional[Path]):
    cfg = carregar_config(config)
    configurar_logs(cfg.diretorio_dados / "logs")
    return cfg


@app.command()
def baixar(alvo: str = typer.Option(..., "--alvo", help='Ex.: "TIC 199574208", "WASP-18"'),
           setores: Optional[str] = typer.Option(None, help="Lista separada por vírgulas, ex.: 14,40"),
           config: Optional[Path] = typer.Option(None, help="Arquivo TOML de configuração")):
    """Baixa (ou reutiliza do cache) as curvas de luz TESS do alvo."""
    from argos.download import ErroAquisicao, SemDados, baixar as _baixar

    cfg = _iniciar(config)
    try:
        arqs = _baixar(alvo, cfg, _setores(setores))
    except SemDados as e:
        typer.echo(f"Sem dados: {e}"); raise typer.Exit(2)
    except ErroAquisicao as e:
        typer.echo(f"ERRO de aquisição (não significa ausência de dados): {e}", err=True); raise typer.Exit(1)
    for a in arqs:
        m = a.metadados
        typer.echo(f"Setor {a.setor:>3}  TIC {m.get('TICID')}  cadência {a.exptime_s:.0f} s  "
                   f"CROWDSAP={m.get('CROWDSAP')}  {a.nome_produto}")


@app.command()
def analisar(alvo: str = typer.Option(..., "--alvo"),
             setores: Optional[str] = typer.Option(None),
             metodo: str = typer.Option("ls", help="ls (Lomb-Scargle) ou bls (trânsitos)"),
             bootstrap: bool = typer.Option(False, help="σ_P por bootstrap em blocos e FAP por surrogates (lento)"),
             config: Optional[Path] = typer.Option(None)):
    """Analisa os dados locais do alvo e gera relatório (gráficos + manifesto)."""
    from dataclasses import replace

    from argos.download import ErroAquisicao
    from argos.pipeline import analisar_alvo
    from argos.report import gerar_relatorio

    cfg = _iniciar(config)
    if bootstrap:
        cfg = replace(cfg, deteccao=replace(cfg.deteccao, bootstrap=True))
    try:
        res = analisar_alvo(alvo, cfg, _setores(setores), metodo)
    except ErroAquisicao as e:
        typer.echo(f"ERRO: {e}", err=True); raise typer.Exit(1)
    pasta = gerar_relatorio(res, cfg)
    for a in res.por_setor + res.blocos:
        p = f"{a.periodo_adotado:.6f} ± {a.sigma_periodo:.1e} d" if a.periodo_adotado else "sem detecção"
        typer.echo(f"{a.rotulo:>14}: {p}")
    typer.echo(f"Status: {res.status} — {res.justificativa}")
    typer.echo(f"Relatório: {pasta}")


def _eco_alvo(tic: int, status: str) -> None:
    typer.echo(f"  TIC {tic}: {status}")


def _eco_resumo(r) -> None:
    typer.echo(f"Processados: {r.processados} | sem dados: {r.sem_dados} | erros: {r.erros}")
    for k, v in sorted((r.por_status or {}).items()):
        typer.echo(f"  {k}: {v}")


@app.command()
def varrer(ra: float = typer.Option(..., help="Ascensão reta do centro (graus)"),
           dec: float = typer.Option(..., help="Declinação do centro (graus)"),
           raio: float = typer.Option(0.15, help="Raio da região (graus)"),
           max_alvos: Optional[int] = typer.Option(None, help="Limite de alvos nesta execução"),
           config: Optional[Path] = typer.Option(None)):
    """Varre uma região do céu: lista as estrelas do TIC, analisa e cruza com catálogos."""
    from argos.db import abrir
    from argos.varredura import adicionar_regiao, executar_fila

    cfg = _iniciar(config)
    banco = abrir(cfg)
    novos = adicionar_regiao(banco, ra, dec, raio, cfg, "manual")
    typer.echo(f"{novos} alvo(s) novo(s) na fila")
    _eco_resumo(executar_fila(banco, cfg, max_alvos, _eco_alvo))


@app.command()
def autonomo(max_alvos: Optional[int] = typer.Option(None, help="Parar após N alvos (padrão: roda até Ctrl+C)"),
             config: Optional[Path] = typer.Option(None)):
    """Modo autônomo: escolhe campos do céu sozinho e processa continuamente. Ctrl+C para parar."""
    from argos.db import abrir
    from argos.varredura import modo_autonomo

    cfg = _iniciar(config)
    banco = abrir(cfg)
    typer.echo("Modo autônomo iniciado. Ctrl+C para parar; ao reiniciar, continua de onde parou.")
    try:
        _eco_resumo(modo_autonomo(banco, cfg, max_alvos, _eco_alvo))
    except KeyboardInterrupt:
        typer.echo("Interrompido. O alvo em andamento voltou para a fila.")


@app.command()
def retomar(max_alvos: Optional[int] = typer.Option(None), config: Optional[Path] = typer.Option(None)):
    """Continua o processamento da fila após uma interrupção."""
    from argos.db import abrir
    from argos.varredura import executar_fila

    cfg = _iniciar(config)
    _eco_resumo(executar_fila(abrir(cfg), cfg, max_alvos, _eco_alvo))


@app.command()
def candidatas(status: str = typer.Option("candidata_nova", help="Status a listar"),
               config: Optional[Path] = typer.Option(None)):
    """Lista os alvos pela situação da análise mais recente."""
    from argos.db import abrir

    cfg = _iniciar(config)
    banco = abrir(cfg)
    typer.echo(f"Fila: {banco.resumo_fila()} | Status: {banco.contagem_status()}")
    for a in banco.ultimas_analises(status):
        p = f"{a['periodo_d']:.6f} d" if a["periodo_d"] else "—"
        typer.echo(f"TIC {a['tic']:>11}  Tmag {a['tmag']:.2f}  P = {p}  S/N {a['snr'] or 0:.0f}  — {a['justificativa'][:110]}")


@app.command()
def painel(porta: int = typer.Option(8765, envvar="PORT", help="Porta local"),
           abrir_navegador: bool = typer.Option(True, "--abrir/--nao-abrir", help="Abrir o navegador"),
           varrer_ja: bool = typer.Option(False, "--varrer", help="Já iniciar a varredura autônoma"),
           config: Optional[Path] = typer.Option(None)):
    """Abre o painel visual em http://127.0.0.1:<porta>; a varredura é ligada e pausada pela tela."""
    import webbrowser

    from argos.painel import ControleVarredura, criar_servidor

    cfg = carregar_config(config)
    controle = ControleVarredura(cfg)
    servidor = criar_servidor(cfg.diretorio_dados / "argos.db", porta, cfg.catalogos.servidores_vizier, controle)
    if varrer_ja:
        r = controle.iniciar()
        typer.echo("Varredura iniciada." if r.get("ok") else f"A varredura NÃO foi iniciada: {r.get('erro')}")
    url = f"http://127.0.0.1:{porta}"
    typer.echo(f"Painel do ARGOS em {url} (Ctrl+C para fechar)")
    if abrir_navegador:
        webbrowser.open(url)
    try:
        servidor.serve_forever()
    except KeyboardInterrupt:
        # A estrela em andamento termina antes de sair (pausa cooperativa), para nada ficar pela metade.
        if controle.rodando:
            typer.echo("Pausando a varredura: esperando a estrela em andamento terminar (Ctrl+C de novo força a saída)...")
            controle.parar()
            try:
                while controle.rodando:
                    controle._thread.join(timeout=1)
            except KeyboardInterrupt:
                typer.echo("Saída forçada: a estrela em andamento volta para a fila no próximo início.")
        servidor.server_close()
        typer.echo("Painel encerrado.")


@app.command()
def diagnostico(config: Optional[Path] = typer.Option(None)):
    """Mostra versões, configuração e integridade dos dados locais."""
    from argos.download import ErroAquisicao, Repositorio
    from argos.report import versoes_software

    cfg = _iniciar(config)
    typer.echo(f"ARGOS {__version__} | Python {sys.version.split()[0]}")
    for k, v in versoes_software().items():
        typer.echo(f"  {k}: {v}")
    typer.echo(f"Diretório de dados: {cfg.diretorio_dados}")
    typer.echo(f"Hash da configuração: {cfg.hash()}")
    repo = Repositorio(cfg)
    for chave in sorted(repo._ler()):
        try:
            arqs = repo.arquivos(chave)
            typer.echo(f"  {chave}: {len(arqs)} arquivo(s), SHA-256 OK, setores {[a.setor for a in arqs]}")
        except ErroAquisicao as e:
            typer.echo(f"  {chave}: FALHA DE INTEGRIDADE — {e}")


@app.command()
def pixels(alvo: str = typer.Option(..., "--alvo", help='Ex.: "TIC 199574208"'),
           setores: Optional[str] = typer.Option(None, help="Setores (padrão: os das curvas locais)"),
           periodo: Optional[float] = typer.Option(None, help="Período em dias (padrão: o medido pelo pipeline)"),
           config: Optional[Path] = typer.Option(None)):
    """Análise de pixels (TPF/FFI): o sinal vem da estrela-alvo ou de uma vizinha?"""
    from datetime import datetime, timezone

    from argos.config import RAIZ_PROJETO
    from argos.pixels import figura, gravar_json, investigar

    cfg = _iniciar(config)
    tic = int(alvo.upper().replace("TIC", "").strip())
    lista = _setores(setores)
    pico = None
    if periodo is None or not lista:
        from argos.pipeline import analisar_alvo
        from argos.varredura import dados_para_desenho, pico_a_pico

        res = analisar_alvo(f"TIC {tic}", cfg, lista, "ls")
        if res.final is None or not res.final.periodo_adotado:
            typer.echo(f"Sem sinal detectado nas curvas locais ({res.justificativa}); informe --periodo.")
            raise typer.Exit(2)
        periodo = periodo or res.final.periodo_adotado
        lista = lista or [a.setor for a in res.por_setor]
        pico = pico_a_pico(dados_para_desenho(res))
    r, _ = investigar(tic, lista, periodo, cfg, pico_a_pico=pico)
    pasta = RAIZ_PROJETO / "reports" / f"TIC{tic}" / ("pixels_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S"))
    gravar_json(r, pasta)
    figura(r, pasta)
    for s in r.setores:
        typer.echo(f"  S{s.setor} ({s.origem}): {s.veredito} — {s.motivo}")
    typer.echo(f"Veredito: {r.veredito} — {r.motivo}")
    typer.echo(f"Relatório: {pasta}")


@app.command()
def arquivo(caminho: Path = typer.Option(..., "--caminho", help="Tabela de texto com tempo e brilho (CSV, TSV ou colunas)"),
            instrumento: str = typer.Option("não informado", help='De onde vêm os dados, ex.: "Kepler", "ZTF", "Roman"'),
            col_tempo: Optional[str] = typer.Option(None, help="Nome da coluna de tempo (padrão: reconhece sozinho)"),
            col_brilho: Optional[str] = typer.Option(None, help="Nome da coluna de fluxo ou magnitude"),
            col_erro: Optional[str] = typer.Option(None, help="Nome da coluna de erro"),
            magnitudes: Optional[bool] = typer.Option(None, "--magnitudes/--fluxo", help="Força a leitura do brilho como magnitude ou fluxo"),
            config: Optional[Path] = typer.Option(None)):
    """Busca de períodos numa curva de luz de QUALQUER instrumento (não é candidata: sem testes de contaminação)."""
    import json

    from argos.config import RAIZ_PROJETO
    from argos.externa import FormatoInvalido, analisar_arquivo

    cfg = _iniciar(config)
    try:
        r = analisar_arquivo(caminho, cfg, instrumento, col_tempo=col_tempo, col_brilho=col_brilho, col_erro=col_erro,
                             magnitudes=magnitudes)
    except FormatoInvalido as e:
        typer.echo(f"Arquivo não aceito: {e}")
        raise typer.Exit(2)
    am, arq = r["amostragem"], r["arquivo"]
    typer.echo(f"{arq['nome']} ({instrumento}): {am['n_pontos']} medidas em {am['baseline_d']:.1f} dias, "
               f"cadência mediana {am['cadencia_mediana_d'] * 1440:.1f} min, cobertura {100 * am['cobertura']:.0f}%")
    for o in arq["observacoes"] + r["notas"]:
        typer.echo(f"  obs.: {o}")
    if r["situacao"] == "sinal":
        typer.echo(f"Sinal: P = {r['periodo_d']:.6f} ± {r['sigma_periodo_d']:.2g} d, amplitude {r['amplitude']:.3g}, S/N {r['snr']:.1f}")
        fo = r["fourier"]
        if fo.get("medido") and fo.get("R21") is not None:
            typer.echo(f"Forma: R21 = {fo['R21']:.3f}, phi21 = {fo['phi21']:.2f} rad")
    else:
        typer.echo("Nenhum sinal periódico acima dos limiares.")
    for i in r["indicadores"]:
        typer.echo(f"  [{i['nivel']}] {i['descricao']}")
    pasta = RAIZ_PROJETO / "reports" / "externo"
    pasta.mkdir(parents=True, exist_ok=True)
    saida = pasta / (Path(caminho).stem + ".json")
    saida.write_text(json.dumps(r, ensure_ascii=False, default=str), encoding="utf-8")
    typer.echo(f"Resultado completo: {saida}")


if __name__ == "__main__":
    app()
