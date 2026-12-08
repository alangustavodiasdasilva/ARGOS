"""Roda um estudo sob demanda a partir de um pedido em texto (GitHub Actions).

O pedido vem do título de uma issue aberta pelo painel, ou do disparo manual:
    Estudo: TIC 199574208
    Estudo: RA 248.58471 Dec +57.16232

O texto é lido da variável de ambiente PEDIDO e só é aceito se casar exatamente com um desses
dois formatos. Grava o dossiê em <dados>/estudos e um resumo em Markdown (para o comentário).

Saída: código 0 se o dossiê foi gravado; 3 se o pedido é inválido ou a estrela não foi achada
(o resumo explica o motivo).
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

from argos.config import carregar_config
from argos.estudo import EstrelaNaoEncontrada, estudar, gravar_dossie
from argos.logs import configurar_logs

NUM = r"[+-]?\d{1,3}(?:\.\d{1,8})?"
RE_TIC = re.compile(r"\s*Estudo:\s*TIC\s*(\d{1,12})\s*", re.I)
RE_POS = re.compile(rf"\s*Estudo:\s*RA\s*({NUM})\s*Dec\s*({NUM})\s*", re.I)

SITUACAO = {"conhecida": "variável já conhecida", "contaminada": "possível contaminação", "duvidosa": "duvidosa",
            "artefato": "artefato", "sem_deteccao": "sem sinal no TESS", "sem_tess": "sem dados do TESS",
            "sinal_sem_registro": "sinal sem registro em catálogo (não é candidata)"}
VEREDICTO = {"confirmado": "confirmado", "nao_confirmado": "não confirmado", "inconclusivo": "inconclusivo",
             "indisponivel": "indisponível", "sem_teste": "sem período para testar"}


def interpretar(pedido: str) -> dict:
    m = RE_TIC.fullmatch(pedido)
    if m:
        return {"tic": int(m.group(1))}
    m = RE_POS.fullmatch(pedido)
    if m:
        ra, dec = float(m.group(1)), float(m.group(2))
        if 0 <= ra < 360 and -90 <= dec <= 90:
            return {"ra": ra, "dec": dec}
    raise ValueError('pedido fora do formato. Use "Estudo: TIC 123456" ou "Estudo: RA 248.58471 Dec +57.16232"')


def resumo_md(d: dict, url_painel: str) -> str:
    a, t, L = d["alvo"], d["tess"], d["leitura"]
    linhas = [f"## Estudo do TIC {a['tic']}", "",
              f"**Leitura:** {SITUACAO.get(L['situacao'], L['situacao'])}. {L['texto']}", "",
              f"- Estrela: {a['escolha']}; Tmag {a['tmag']}, RA {a['ra']:.5f}°, Dec {a['dec']:+.5f}°"]
    if t.get("disponivel"):
        p = "sem sinal periódico" if t["periodo_d"] is None else f"P = {t['periodo_d']:.6f} d, S/N {t['snr']:.0f}"
        linhas.append(f"- TESS: setores {', '.join(map(str, t['setores']))}; {p}")
    else:
        linhas.append(f"- TESS: sem curva de luz ({t.get('motivo')})")
    for f in d["fontes"]:
        n = f" ({f['n_pontos']} medidas)" if f.get("n_pontos") else ""
        linhas.append(f"- {f['fonte']}{n}: {VEREDICTO.get(f['veredicto'], f['veredicto'])}. {f.get('motivo') or ''}")
    linhas += ["", f"O dossiê completo, com as curvas, aparece no painel em “Estudos pedidos”: {url_painel}", "",
               "_Resultado automático do ARGOS. Não é uma descoberta nem uma confirmação: precisa de revisão humana._"]
    return "\n".join(linhas)


def main() -> int:
    saida_md = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("resumo.md")
    pedido = os.environ.get("PEDIDO", "")
    cfg = carregar_config()
    configurar_logs(cfg.diretorio_dados / "logs")
    try:
        alvo = interpretar(pedido)
        dossie = estudar(cfg, ao_avancar=lambda s: print(s, flush=True), **alvo)
    except (ValueError, EstrelaNaoEncontrada) as e:
        saida_md.write_text(f"Não foi possível fazer o estudo: {e}.", encoding="utf-8")
        print(f"Pedido recusado: {e}")
        return 3
    arq = gravar_dossie(dossie, cfg.diretorio_dados / "estudos")
    repo = os.environ.get("GITHUB_REPOSITORY", "")
    dono, _, nome = repo.partition("/")
    saida_md.write_text(resumo_md(dossie, f"https://{dono}.github.io/{nome}/" if nome else "painel local"), encoding="utf-8")
    print(f"Dossiê gravado em {arq}")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as f:
            f.write(f"arquivo={arq}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
