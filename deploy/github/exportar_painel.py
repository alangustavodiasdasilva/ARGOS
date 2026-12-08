"""Exporta o painel como página estática, somente leitura (GitHub Pages).

Usa as MESMAS funções que o painel local usa para responder (`argos.painel`), grava cada
resposta num arquivo JSON e copia o `painel.html` com um pequeno desvio: as chamadas a
`/api/...` passam a ler esses arquivos. Nada é recalculado nem inventado aqui.

Diferenças em relação ao painel local, por ser uma página parada:
- não há varredura para ligar ou pausar (ela roda nas rodadas do GitHub Actions);
- não há "ao vivo": a página mostra o estado do banco no fim da última rodada;
- a vizinhança no Gaia DR4 aparece só quando a varredura a gravou na análise;
- os gráficos em PNG dos relatórios não são publicados (as curvas desenhadas na tela são);
- pedir um estudo abre uma tarefa (issue) no GitHub, que dispara o estudo por lá.

Uso: python deploy/github/exportar_painel.py <pasta_de_saida>
"""
from __future__ import annotations

import json
import os
import re
import sqlite3
import sys
from pathlib import Path

from argos import painel
from argos.config import carregar_config
from argos.vizinhanca import resumo_texto

DESVIO = """<script>
/* Página publicada (somente leitura): as respostas da API são arquivos gerados na última rodada. */
(() => { const original = window.fetch.bind(window);
  window.fetch = (u, o) => {
    if (typeof u === "string" && u.startsWith("/api/")) {
      if (o && o.method === "POST") return Promise.resolve(new Response(JSON.stringify({ ok: false, rodando: false, parando: false,
        erro: "Página publicada, somente leitura: a varredura roda sozinha nas rodadas agendadas do GitHub." }), { headers: { "Content-Type": "application/json" } }));
      u = u.slice(1).split("?")[0] + ".json";
    }
    return original(u, o); }; })();
</script>
"""


def gravar(arq: Path, obj) -> None:
    arq.parent.mkdir(parents=True, exist_ok=True)
    arq.write_text(json.dumps(obj, ensure_ascii=False, default=str), encoding="utf-8")


def main() -> None:
    saida = Path(sys.argv[1])
    cfg = carregar_config()
    caminho = cfg.diretorio_dados / "argos.db"
    con = sqlite3.connect(f"file:{caminho.as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    api = saida / "api"

    r = painel.resumo(con)
    r["progresso"] = None            # nada roda enquanto a página está parada
    r["processando"] = None
    gravar(api / "resumo.json", r)
    gravar(api / "alvos.json", painel.alvos(con, None))
    gravar(api / "varredura.json", {"rodando": False, "parando": False, "erro": None})

    pasta_auditoria = cfg.diretorio_dados / "auditoria"
    n = 0
    for (aid,) in con.execute("SELECT id FROM analises ORDER BY id").fetchall():
        d = painel.analise(con, aid)
        aud = pasta_auditoria / f"TIC_{d['tic']}.json"
        if d.get("pixels") is None and aud.exists():
            # a varredura só olha os pixels de quem chega a candidata; a auditoria olhou as catalogadas e as contaminadas
            d["pixels"] = painel._pixels_resumido(json.loads(aud.read_text(encoding="utf-8")).get("pixels"))
            if d["pixels"]:
                d["pixels"]["motivo"] = "(da auditoria de atribuição) " + (d["pixels"].get("motivo") or "")
        d["imagens"] = []
        gravar(api / "analise" / f"{aid}.json", d)
        res = json.loads(con.execute("SELECT resultados_json FROM analises WHERE id=?", (aid,)).fetchone()[0] or "{}")
        viz = res.get("vizinhanca")
        if viz is None:
            viz = {"avaliado": False, "motivo": "a varredura não consultou a vizinhança desta estrela "
                                                "(só é consultada quando há sinal sem registro em catálogo)"}
        else:
            viz["resumo"] = resumo_texto(viz)[1]
        gravar(api / "vizinhas" / f"{aid}.json", viz)
        n += 1

    try:
        ceu = painel.fundo_ceu(cfg.diretorio_dados, cfg.catalogos.servidores_vizier)
    except Exception as e:  # noqa: BLE001 — o fundo é decorativo; sem ele o mapa só fica sem as estrelas brilhantes
        print(f"fundo do céu indisponível: {type(e).__name__}: {e}")
        # Formato completo (com as linhas vazias): a página espera essas chaves e quebrava sem elas.
        ceu = {"estrelas": [], "erro_estrelas": f"{type(e).__name__}: {str(e)[:120]}", "galactico": [],
               "ecliptica": [], "centro_galactico": None}
    gravar(api / "ceu.json", ceu)

    # Estudos sob demanda: dossiês já gravados (baixados da release "estudos" antes desta etapa)
    from argos.estudo import listar_dossies
    pasta_estudos = cfg.diretorio_dados / "estudos"
    lista = listar_dossies(pasta_estudos)
    gravar(api / "estudos.json", lista)
    for e in lista:
        (api / "estudo").mkdir(parents=True, exist_ok=True)
        (api / "estudo" / f"{e['tic']}.json").write_bytes((pasta_estudos / f"TIC_{e['tic']}.json").read_bytes())
    print(f"{len(lista)} estudo(s) publicados")

    fichas = sorted((cfg.diretorio_dados / "fichas").glob("TIC_*.json"))
    for f in fichas:      # ficha física das estrelas com sinal (deploy/github/fichas.py)
        (api / "ficha").mkdir(parents=True, exist_ok=True)
        (api / "ficha" / (f.stem.removeprefix("TIC_") + ".json")).write_bytes(f.read_bytes())
    print(f"{len(fichas)} ficha(s) publicadas")
    hr = cfg.diretorio_dados / "hr.json"
    (api / "hr.json").write_bytes(hr.read_bytes() if hr.exists() else b'{"estrelas": {}}')
    cmd = painel.PAGINA.parent / "dados" / "cmd_fundo.json"
    if cmd.exists():
        (api / "cmd.json").write_bytes(cmd.read_bytes())

    html = painel.PAGINA.read_text(encoding="utf-8")
    if "<head>" not in html:
        raise SystemExit("painel.html sem <head>: não sei onde pôr o desvio da API")
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    if not re.fullmatch(r"[\w.-]+/[\w.-]+", repo):
        repo = ""          # fora do GitHub: a página fica sem o botão de pedir estudo
    desvio = DESVIO.replace("<script>", f"<script>\nwindow.ARGOS_REPO = {json.dumps(repo or None)};\nwindow.ARGOS_ESTATICO = true;", 1)
    (saida / "index.html").write_text(html.replace("<head>", "<head>\n" + desvio, 1), encoding="utf-8")
    (saida / ".nojekyll").write_text("", encoding="utf-8")
    print(f"Painel exportado em {saida}: {n} análises")


if __name__ == "__main__":
    main()
