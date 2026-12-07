"""Relatórios: gráficos padronizados + manifesto JSON reprodutível.

O manifesto separa:
- `execucao`: metadados voláteis (data, máquina) — não entram no hash;
- `entrada`: arquivos (com SHA-256), configuração e versões de software;
- `resultados`: tudo o que foi calculado. `hash_resultados` permite verificar
  reprodutibilidade (critério C8): mesma entrada + mesma config ⇒ mesmo hash.
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np

import argos
from argos.config import RAIZ_PROJETO, Config
from argos.detect import janela_espectral
from argos.pipeline import ResultadoAlvo

PACOTES = ("lightkurve", "astropy", "astroquery", "numpy", "scipy", "pandas", "matplotlib")


def versoes_software() -> dict:
    v = {"python": sys.version.split()[0], "argos": argos.__version__}
    for p in PACOTES:
        try:
            v[p] = version(p)
        except Exception:  # noqa: BLE001
            v[p] = "desconhecida"
    return v


def _json_padrao(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def hash_estavel(obj) -> str:
    txt = json.dumps(obj, sort_keys=True, default=_json_padrao, ensure_ascii=False)
    return hashlib.sha256(txt.encode("utf-8")).hexdigest()


def montar_manifesto(res: ResultadoAlvo, cfg: Config) -> dict:
    resultados = res.como_dict()
    resultados.pop("arquivos")
    return {
        "execucao": {"gerado_em": datetime.now(timezone.utc).isoformat(), "maquina": platform.platform()},
        "entrada": {"alvo": res.alvo, "arquivos": [a.como_dict() for a in res.arquivos],
                    "configuracao": cfg.como_dict(), "hash_configuracao": cfg.hash(),
                    "software": versoes_software()},
        "resultados": resultados,
        "hash_resultados": hash_estavel(resultados),
    }


def _nome_pasta(alvo: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in alvo).strip("_")


def gerar_relatorio(res: ResultadoAlvo, cfg: Config, destino: Path | None = None) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    carimbo = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    pasta = destino or (RAIZ_PROJETO / "reports" / _nome_pasta(res.alvo) / carimbo)
    pasta.mkdir(parents=True, exist_ok=True)
    manifesto = montar_manifesto(res, cfg)
    (pasta / "manifesto.json").write_text(json.dumps(manifesto, indent=2, default=_json_padrao, ensure_ascii=False),
                                          encoding="utf-8")

    setores = sorted(res.curvas_pdc)
    # 1. Curvas brutas (SAP) e processadas (PDCSAP) por setor
    fig, eixos = plt.subplots(len(setores), 1, figsize=(12, 2.6 * len(setores)), squeeze=False)
    for ax, s in zip(eixos[:, 0], setores):
        c_sap, c_pdc = res.curvas_sap[s], res.curvas_pdc[s]
        ax.plot(c_sap.tempo, c_sap.fluxo + 0.0, ",", color="0.6", label="SAP (normalizado)")
        ax.plot(c_pdc.tempo[c_pdc.validos], c_pdc.fluxo[c_pdc.validos], ",", color="k", label="PDCSAP (normalizado)")
        if c_pdc.outlier.any():
            ax.plot(c_pdc.tempo[c_pdc.outlier], c_pdc.fluxo[c_pdc.outlier], "r.", ms=3, label="outliers marcados")
        ax.set_ylabel("fluxo rel."); ax.set_title(f"{res.alvo} — Setor {s}", fontsize=9)
        ax.legend(fontsize=7, loc="upper right", markerscale=8)
    eixos[-1, 0].set_xlabel("Tempo (BTJD = BJD − 2457000)")
    fig.tight_layout(); fig.savefig(pasta / "01_curvas_de_luz.png", dpi=110); plt.close(fig)

    final = res.final
    if final is None:
        return pasta
    t = np.concatenate([res.curvas_pdc[s].series_analise()[0] for s in final.setores])
    y = np.concatenate([res.curvas_pdc[s].series_analise()[1] for s in final.setores])

    # 2. Periodograma (LS: espectro de amplitude + janela) ou BLS
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7))
    if final.ls is not None:
        ls = final.ls
        ax1.plot(ls.grade, ls.amplitude_espectro * 1e3, "k-", lw=0.6)
        for fr in ls.frequencias:
            ax1.axvline(fr.frequencia, color="tab:red" if fr.harmonico is None else "tab:orange", lw=0.8, alpha=0.6)
            ax1.text(fr.frequencia, ax1.get_ylim()[1] * 0.92, fr.harmonico or f"f{fr.ordem}", fontsize=7, rotation=90)
        ax1.set_xlabel("Frequência (c/d)"); ax1.set_ylabel("Amplitude (ppt)")
        ax1.set_title(f"Espectro de amplitude — série {final.rotulo} (vermelho: independentes; laranja: harmônicos)",
                      fontsize=9)
        fw, w = janela_espectral(t, freq_max=min(3.0, ls.freq_max_cd))
        ax2.plot(fw, w, "k-", lw=0.6)
        ax2.set_xlabel("Frequência (c/d)"); ax2.set_ylabel("W(f)")
        ax2.set_title("Janela espectral (padrão de aliases criado pela amostragem)", fontsize=9)
    else:
        b = final.bls
        ax1.plot(b.periodos, b.potencia, "k-", lw=0.5)
        ax1.axvline(b.periodo, color="tab:red", alpha=0.5)
        ax1.set_xscale("log"); ax1.set_xlabel("Período (d)"); ax1.set_ylabel("Log-verossimilhança BLS")
        ax1.set_title(f"Periodograma BLS — série {final.rotulo}", fontsize=9)
        fase = ((t - b.t0) / b.periodo + 0.5) % 1 - 0.5
        ax2.plot(fase * b.periodo * 24, y, ",", color="0.5")
        ax2.set_xlim(-4 * b.duracao_d * 24, 4 * b.duracao_d * 24)
        ax2.set_xlabel("Horas desde o centro do trânsito"); ax2.set_ylabel("fluxo rel.")
        ax2.set_title("Trânsito dobrado", fontsize=9)
    fig.tight_layout(); fig.savefig(pasta / "02_periodograma.png", dpi=110); plt.close(fig)

    # 3. Curva dobrada no período adotado (2 ciclos de fase), com médias por bin
    p = final.periodo_adotado
    fase = (t / p) % 1.0
    fig, ax = plt.subplots(figsize=(10, 4.5))
    for k in (0, 1):
        ax.plot(fase + k, y, ",", color="0.6")
    bordas = np.linspace(0, 1, 201)
    idx = np.digitize(fase, bordas) - 1
    med = np.array([np.median(y[idx == i]) if np.any(idx == i) else np.nan for i in range(200)])
    centros = 0.5 * (bordas[1:] + bordas[:-1])
    for k in (0, 1):
        ax.plot(centros + k, med, "r-", lw=1.2)
    ax.set_xlabel("Fase"); ax.set_ylabel("fluxo rel.")
    ax.set_title(f"{res.alvo} dobrada em P = {p:.6f} ± {final.sigma_periodo:.1e} d (série {final.rotulo})", fontsize=9)
    fig.tight_layout(); fig.savefig(pasta / "03_curva_dobrada.png", dpi=110); plt.close(fig)
    return pasta
