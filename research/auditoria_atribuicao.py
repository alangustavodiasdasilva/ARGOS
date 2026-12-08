"""Auditoria de atribuição: o sinal de uma variável JÁ CATALOGADA vem mesmo da estrela catalogada?

Motivação: Pedersen & Bell (2023, AJ 165, 239) localizaram nos pixels do TESS os sinais de 17
supergigantes "pulsantes" e nenhum vinha da supergigante. Não há levantamento sistemático de
quantas entradas de catálogo estão presas à estrela errada. Este script mede isso na amostra
que a varredura do ARGOS já produziu.

Para cada estrela cuja análise mais recente é `conhecida` (há registro de variabilidade na
posição do alvo) ou `contaminada` (há vizinha catalogada ou vizinha capaz de gerar o sinal),
roda a análise de pixels (`argos.pixels.investigar`) no período que o ARGOS mediu e guarda:

  pixels_no_alvo       o sinal sai do alvo: atribuição confirmada
  pixels_em_vizinha    o sinal sai de uma vizinha identificada no Gaia DR4: atribuição errada
                       (se o status era `conhecida`) ou contaminação confirmada
  pixels_fora_do_alvo  o sinal não sai do alvo nem de fonte capaz catalogada
  pixels_inconclusivo  não dá para dizer (estrela saturada, sinal fraco na imagem, falha de acesso)

Limites que valem para qualquer conclusão: a amostra é a da varredura (campos sorteados, Tmag 7
a 13,5), não uma amostra de catálogo; "inconclusivo" não é confirmação; a análise foi validada
em 10 casos (docs/validacao_pixels.txt), o que não dá uma taxa de erro do próprio método.

Uma estrela = um arquivo JSON em <saida>/TIC_<n>.json; rodar de novo pula as que já têm arquivo.
Uso: python research/auditoria_atribuicao.py --db argos.db --saida pasta [--fatia 0/4] [--max N]
     python research/auditoria_atribuicao.py --resumir pasta          (tabela e resumo em Markdown)
"""
from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import time
from collections import Counter
from pathlib import Path

GRUPOS = ("candidata_nova", "conhecida", "contaminada")     # candidatas primeiro: são as que mais dependem dos pixels
VEREDITOS = ("pixels_no_alvo", "pixels_em_vizinha", "pixels_fora_do_alvo", "pixels_inconclusivo")


def alvos(db: Path) -> list[dict]:
    con = sqlite3.connect(f"file:{db.as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    saida = []
    for a in con.execute(
            "SELECT an.id, an.tic, an.status, an.periodo_d, an.snr, an.amplitude, an.setores, an.crowdsap, an.resultados_json, "
            "al.ra, al.dec, al.tmag, al.pmra, al.pmdec FROM analises an JOIN alvos al ON al.tic=an.tic "
            f"WHERE an.status IN ({','.join('?' * len(GRUPOS))}) AND an.periodo_d IS NOT NULL "
            "AND an.id IN (SELECT MAX(id) FROM analises GROUP BY tic) ORDER BY (an.status != 'candidata_nova'), an.tic", GRUPOS):
        res = json.loads(a["resultados_json"] or "{}")
        cruz = res.get("cruzamento") or {}
        dob = [x for x in (res.get("desenho") or {}).get("dobrada", []) if x is not None]
        saida.append({"tic": a["tic"], "analise_id": a["id"], "grupo": a["status"], "periodo_d": a["periodo_d"],
                      "snr": a["snr"], "amplitude": a["amplitude"], "crowdsap": a["crowdsap"],
                      "setores": [int(s) for s in str(a["setores"]).split(",") if s],
                      "pico_a_pico": (max(dob) - min(dob)) if len(dob) >= 2 else None,
                      "info": {"ra": a["ra"], "dec": a["dec"], "tmag": a["tmag"], "pmra": a["pmra"], "pmdec": a["pmdec"],
                               "pm": (a["pmra"] ** 2 + a["pmdec"] ** 2) ** 0.5 if a["pmra"] is not None and a["pmdec"] is not None else None},
                      "registros_alvo": cruz.get("registros_alvo", []), "registros_vizinhos": cruz.get("registros_vizinhos", [])})
    return saida


def auditar(db: Path, saida: Path, fatia: tuple[int, int], maximo: int | None) -> None:
    from argos.config import carregar_config
    from argos.logs import configurar_logs
    from argos.pixels import investigar

    cfg = carregar_config()
    configurar_logs(cfg.diretorio_dados / "logs")
    saida.mkdir(parents=True, exist_ok=True)
    lista = [a for i, a in enumerate(alvos(db)) if i % fatia[1] == fatia[0]]
    feitos = 0
    for a in lista:
        arq = saida / f"TIC_{a['tic']}.json"
        if arq.exists():
            continue
        if maximo is not None and feitos >= maximo:
            break
        t0 = time.time()
        try:
            r, _ = investigar(a["tic"], a["setores"], a["periodo_d"], cfg, pico_a_pico=a["pico_a_pico"], info_tic=a["info"])
            pix = r.como_dict()
        except Exception as e:  # noqa: BLE001 — falha vira inconclusivo com o motivo, nunca "no alvo"
            pix = {"veredito": "pixels_inconclusivo", "motivo": f"análise falhou ({type(e).__name__}: {str(e)[:200]})", "setores": []}
        if pix["veredito"] == "pixels_inconclusivo" and (pix.get("erro") or "análise falhou" in (pix.get("motivo") or "")):
            # falha de acesso (MAST fora do ar, tempo esgotado) não é resultado: fica para a próxima execução
            print(f"TIC {a['tic']}: falha de acesso, será tentada de novo ({(pix.get('erro') or pix.get('motivo'))[:120]})", flush=True)
            continue
        reg = {k: a[k] for k in ("tic", "analise_id", "grupo", "periodo_d", "snr", "amplitude", "crowdsap", "setores",
                                 "pico_a_pico", "registros_alvo", "registros_vizinhos")}
        reg.update({"tmag": a["info"]["tmag"], "ra": a["info"]["ra"], "dec": a["info"]["dec"], "pixels": pix,
                    "duracao_s": round(time.time() - t0, 1)})
        arq.write_text(json.dumps(reg, ensure_ascii=False, default=str), encoding="utf-8")
        feitos += 1
        print(f"TIC {a['tic']} ({a['grupo']}, P = {a['periodo_d']:.5f} d): {pix['veredito']} em {reg['duracao_s']:.0f} s", flush=True)
    print(f"Fatia {fatia[0]}/{fatia[1]}: {feitos} estrela(s) auditada(s) nesta execução; {len(lista)} na fatia")


def resumir(pasta: Path) -> None:
    regs = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(pasta.glob("TIC_*.json"))]
    if not regs:
        print("Nenhum resultado para resumir")
        return
    linhas = []
    for r in regs:
        cat = r["registros_alvo"][0] if r["registros_alvo"] else (r["registros_vizinhos"][0] if r["registros_vizinhos"] else {})
        linhas.append({"tic": r["tic"], "grupo": r["grupo"], "tmag": r["tmag"], "periodo_d": r["periodo_d"], "snr": r["snr"],
                       "crowdsap": r["crowdsap"], "setores": " ".join(map(str, r["setores"])), "veredito": r["pixels"]["veredito"],
                       "catalogo": cat.get("catalogo"), "nome_no_catalogo": cat.get("nome"), "tipo": cat.get("tipo"),
                       "motivo": r["pixels"].get("motivo")})
    with (pasta / "auditoria_atribuicao.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0]))
        w.writeheader(); w.writerows(linhas)
    md = ["# Auditoria de atribuição por análise de pixels", "",
          f"{len(regs)} estrelas auditadas. Amostra: estrelas da varredura do ARGOS (campos sorteados, Tmag 7 a 13,5) "
          "cuja análise mais recente era `conhecida` ou `contaminada`. Não é uma amostra de catálogo.", ""]
    md += ["| Grupo | Total | " + " | ".join(v.replace("pixels_", "").replace("_", " ") for v in VEREDITOS) + " |",
           "|---|---|" + "---|" * len(VEREDITOS)]
    for g in GRUPOS:
        c = Counter(l["veredito"] for l in linhas if l["grupo"] == g)
        md.append(f"| {g} | {sum(c.values())} | " + " | ".join(str(c.get(v, 0)) for v in VEREDITOS) + " |")
    conc = [l for l in linhas if l["grupo"] == "conhecida" and l["veredito"] != "pixels_inconclusivo"]
    erradas = [l for l in conc if l["veredito"] in ("pixels_em_vizinha", "pixels_fora_do_alvo")]
    md += ["", f"Entre as `conhecida` com veredito conclusivo ({len(conc)}), {len(erradas)} têm o sinal fora da estrela "
               "catalogada. Com amostra deste tamanho isto é uma contagem, não uma taxa."]
    for titulo, sel in (("Catalogadas cujo sinal não sai do alvo", erradas),
                        ("Possíveis contaminações em que o sinal sai do alvo",
                         [l for l in linhas if l["grupo"] == "contaminada" and l["veredito"] == "pixels_no_alvo"])):
        md += ["", f"## {titulo}", ""]
        md += [f"- TIC {l['tic']} (Tmag {l['tmag']:.2f}, P = {l['periodo_d']:.5f} d, {l['catalogo'] or 'sem catálogo'} "
               f"{l['nome_no_catalogo'] or ''}): {l['motivo']}" for l in sel] or ["Nenhuma."]
    (pasta / "auditoria_atribuicao.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md[:14]))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", type=Path)
    ap.add_argument("--saida", type=Path)
    ap.add_argument("--fatia", default="0/1")
    ap.add_argument("--max", type=int, default=None)
    ap.add_argument("--resumir", type=Path)
    a = ap.parse_args()
    if a.resumir:
        return resumir(a.resumir)
    i, n = (int(x) for x in a.fatia.split("/"))
    if not (a.db and a.saida and 0 <= i < n):
        ap.error("informe --db, --saida e uma --fatia válida (ex.: 0/4)")
    auditar(a.db, a.saida, (i, n), a.max)


if __name__ == "__main__":
    main()
