"""Painel local do ARGOS: servidor HTTP mínimo (biblioteca padrão) sobre o banco.

Somente leitura: o painel nunca altera dados nem dispara análises — é uma janela
sobre o que a varredura produz. Escuta apenas em 127.0.0.1.
"""

from __future__ import annotations

import json
import sqlite3
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from argos import __version__
from argos.crossmatch import CATALOGOS

IMAGENS = {"01_curvas_de_luz.png", "02_periodograma.png", "03_curva_dobrada.png"}
PAGINA = Path(__file__).with_name("painel.html")


def construir_fundo_ceu(servidores: tuple[str, ...], vmag_max: float = 5.5) -> dict:
    """Fundo REAL do mapa: estrelas do Bright Star Catalogue (Hoffleit & Warren 1991,
    VizieR V/50) e as linhas do plano galáctico e da eclíptica calculadas pelo astropy.
    Nada é desenhado "de enfeite": cada ponto é uma estrela catalogada."""
    import astropy.units as u
    import numpy as np
    from astropy.coordinates import BarycentricMeanEcliptic, SkyCoord
    from astroquery.vizier import Vizier

    estrelas, erro = [], None
    for srv in servidores:
        try:
            v = Vizier(columns=["_RAJ2000", "_DEJ2000", "Vmag", "B-V", "Name"], row_limit=-1)
            v.VIZIER_SERVER = srv
            t = v.query_constraints(catalog="V/50/catalog", Vmag=f"<{vmag_max}")[0]
            for l in t:
                if np.ma.is_masked(l["_RAJ2000"]) or np.ma.is_masked(l["Vmag"]):
                    continue
                bv = None if np.ma.is_masked(l["B-V"]) else round(float(l["B-V"]), 2)
                estrelas.append([round(float(l["_RAJ2000"]), 3), round(float(l["_DEJ2000"]), 3),
                                 round(float(l["Vmag"]), 2), bv])
            erro = None
            break
        except Exception as e:  # noqa: BLE001
            erro = f"{srv}: {type(e).__name__}: {str(e)[:120]}"
    ang = np.linspace(0, 360, 361) * u.deg
    gal = SkyCoord(l=ang, b=np.zeros(361) * u.deg, frame="galactic").icrs
    ecl = SkyCoord(lon=ang, lat=np.zeros(361) * u.deg, frame=BarycentricMeanEcliptic).icrs
    centro = SkyCoord(l=0 * u.deg, b=0 * u.deg, frame="galactic").icrs
    return {"estrelas": estrelas, "erro_estrelas": erro, "fonte_estrelas": "Bright Star Catalogue, 5ª ed. (VizieR V/50)",
            "vmag_max": vmag_max,
            "galactico": [[round(float(c.ra.deg), 3), round(float(c.dec.deg), 3)] for c in gal],
            "ecliptica": [[round(float(c.ra.deg), 3), round(float(c.dec.deg), 3)] for c in ecl],
            "centro_galactico": [round(float(centro.ra.deg), 3), round(float(centro.dec.deg), 3)]}


def fundo_ceu(diretorio: Path, servidores: tuple[str, ...]) -> dict:
    """Lê o fundo do cache; constrói na primeira vez (só grava em cache se as estrelas vieram)."""
    cache = diretorio / "cache" / "ceu_fundo.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    d = construir_fundo_ceu(servidores)
    if d["estrelas"]:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(d), encoding="utf-8")
    return d


def _conectar(caminho: Path) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{caminho.as_posix()}?mode=ro", uri=True, timeout=10)
    con.row_factory = sqlite3.Row
    return con


def resumo(con: sqlite3.Connection) -> dict:
    fila = {r["estado"]: r["n"] for r in con.execute("SELECT estado, COUNT(*) n FROM fila GROUP BY estado")}
    status = {r["status"]: r["n"] for r in con.execute(
        "SELECT status, COUNT(*) n FROM analises WHERE id IN (SELECT MAX(id) FROM analises GROUP BY tic) GROUP BY status")}
    eventos = [dict(r) for r in con.execute("SELECT quando, tipo, mensagem FROM eventos ORDER BY id DESC LIMIT 40")]
    regioes = [dict(r) for r in con.execute(
        "SELECT r.id, r.ra, r.dec, r.raio_graus, r.origem, r.n_alvos, "
        "(SELECT COUNT(*) FROM alvos a JOIN fila f ON f.tic=a.tic WHERE a.regiao_id=r.id AND f.estado='pendente') pendentes "
        "FROM regioes r ORDER BY r.id")]
    ultimo = con.execute("SELECT MAX(executado_em) u FROM analises").fetchone()["u"]
    em_curso = con.execute("SELECT tic FROM fila WHERE estado='processando' LIMIT 1").fetchone()
    prog = None
    if con.execute("SELECT 1 FROM sqlite_master WHERE name='progresso'").fetchone():
        p = con.execute("SELECT p.tic, p.etapa, p.detalhe, p.iniciado_em, p.atualizado_em, a.tmag, a.ra, a.dec "
                        "FROM progresso p LEFT JOIN alvos a ON a.tic=p.tic WHERE p.id=1").fetchone()
        prog = dict(p) if p else None
    recentes = [dict(r) for r in con.execute(
        "SELECT id, tic, status, periodo_d, executado_em FROM analises ORDER BY id DESC LIMIT 8")]
    from datetime import datetime, timezone
    return {"versao": __version__, "fila": fila, "status": status, "eventos": eventos, "regioes": regioes,
            "ultima_analise": ultimo, "processando": em_curso["tic"] if em_curso else None,
            "progresso": prog, "recentes": recentes, "agora": datetime.now(timezone.utc).isoformat(timespec="seconds")}


def alvos(con: sqlite3.Connection, status: str | None) -> list[dict]:
    tem_conf = any(r["name"] == "confirmacao" for r in con.execute("PRAGMA table_info(analises)"))
    sql = ("SELECT an.id, an.tic, an.status, an.periodo_d, an.sigma_periodo_d, an.amplitude, an.snr, an.setores,"
           + (" an.confirmacao," if tem_conf else " NULL AS confirmacao,") +
           " an.autor_dados, an.crowdsap, an.justificativa, an.executado_em, a.ra, a.dec, a.tmag, a.teff "
           "FROM analises an JOIN alvos a ON a.tic=an.tic WHERE an.id IN (SELECT MAX(id) FROM analises GROUP BY tic)")
    args: list = []
    if status:
        sql += " AND an.status=?"
        args.append(status)
    return [dict(r) for r in con.execute(sql + " ORDER BY an.id DESC LIMIT 2000", args)]


def analise(con: sqlite3.Connection, aid: int) -> dict | None:
    a = con.execute("SELECT an.*, a.ra, a.dec, a.tmag, a.teff, a.logg, a.gaia_dr3 FROM analises an "
                    "JOIN alvos a ON a.tic=an.tic WHERE an.id=?", (aid,)).fetchone()
    if a is None:
        return None
    d = dict(a)
    res = json.loads(d.pop("resultados_json") or "{}")
    final = res.get("final") or {}
    d["frequencias"] = ((final.get("ls") or {}).get("frequencias") or [])[:12]
    d["segunda_fonte"] = res.get("confirmacao")
    d["desenho"] = res.get("desenho")
    d["indicadores"] = [dict(r) for r in con.execute(
        "SELECT serie, codigo, nivel, descricao FROM indicadores WHERE analise_id=? ORDER BY "
        "CASE nivel WHEN 'alto' THEN 0 WHEN 'medio' THEN 1 WHEN 'baixo' THEN 2 ELSE 3 END, id", (aid,))]
    consultas = []
    for r in con.execute("SELECT catalogo, sucesso, erro, n_registros, sep_minima_arcsec, registros_json "
                         "FROM consultas_catalogo WHERE analise_id=? ORDER BY id", (aid,)):
        c = dict(r)
        c["descricao"] = CATALOGOS.get(c["catalogo"], (c["catalogo"],))[0]
        c["registros"] = (json.loads(c.pop("registros_json") or "null") or [])[:5]
        consultas.append(c)
    d["consultas"] = consultas
    pasta = d.pop("pasta_relatorio")
    d["imagens"] = sorted(n for n in IMAGENS if pasta and (Path(pasta) / n).exists())
    d["historico"] = [dict(r) for r in con.execute(
        "SELECT id, executado_em, status, periodo_d FROM analises WHERE tic=? ORDER BY id DESC", (d["tic"],))]
    return d


class ControleVarredura:
    """Liga e pausa a varredura autônoma a partir do painel.

    A varredura roda numa thread deste processo. 'Pausar' é cooperativo: a estrela
    em andamento termina (nada fica pela metade) e a fila é retomada depois.
    """

    def __init__(self, cfg):
        import threading

        self.cfg = cfg
        self._thread: threading.Thread | None = None
        self._parar = threading.Event()
        self._trava = threading.Lock()
        self.erro: str | None = None

    @property
    def rodando(self) -> bool:
        return self._thread is not None and self._thread.is_alive()

    def estado(self) -> dict:
        return {"rodando": self.rodando, "parando": self.rodando and self._parar.is_set(), "erro": self.erro}

    def _externa_ativa(self) -> bool:
        """Outra varredura (ex.: `argos autonomo` num terminal) atualizou o progresso há pouco?"""
        from datetime import datetime, timezone

        caminho = self.cfg.diretorio_dados / "argos.db"
        if not caminho.exists():
            return False
        con = _conectar(caminho)
        try:
            if not con.execute("SELECT 1 FROM sqlite_master WHERE name='progresso'").fetchone():
                return False
            r = con.execute("SELECT atualizado_em FROM progresso WHERE id=1").fetchone()
        finally:
            con.close()
        if not r or not r["atualizado_em"]:
            return False
        idade = (datetime.now(timezone.utc) - datetime.fromisoformat(r["atualizado_em"])).total_seconds()
        return idade < 600

    def iniciar(self) -> dict:
        import threading

        with self._trava:
            if self.rodando:
                return {"ok": True, **self.estado()}
            if self._externa_ativa():
                return {"ok": False, "erro": "já existe uma varredura em andamento em outro terminal", **self.estado()}
            self._parar.clear()
            self.erro = None
            self._thread = threading.Thread(target=self._executar, name="argos-varredura", daemon=True)
            self._thread.start()
        return {"ok": True, **self.estado()}

    def parar(self) -> dict:
        self._parar.set()
        return {"ok": True, **self.estado()}

    def _executar(self) -> None:
        from argos.db import abrir
        from argos.logs import configurar_logs
        from argos.varredura import modo_autonomo

        try:
            configurar_logs(self.cfg.diretorio_dados / "logs")
            banco = abrir(self.cfg)
            try:
                modo_autonomo(banco, self.cfg, deve_parar=self._parar.is_set)
            finally:
                banco.fechar()
        except Exception as e:  # noqa: BLE001 — o erro precisa aparecer no painel, não sumir na thread
            self.erro = f"{type(e).__name__}: {e}"


def criar_servidor(caminho_db: Path, porta: int,
                   servidores_vizier: tuple[str, ...] = ("vizier.cfa.harvard.edu",),
                   controle: ControleVarredura | None = None) -> ThreadingHTTPServer:
    class Tratador(BaseHTTPRequestHandler):
        def log_message(self, *args):   # silencia o log de acesso
            pass

        def _enviar(self, corpo: bytes, tipo: str, codigo: int = 200):
            self.send_response(codigo)
            self.send_header("Content-Type", tipo)
            self.send_header("Content-Length", str(len(corpo)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(corpo)

        def _json(self, obj, codigo: int = 200):
            self._enviar(json.dumps(obj, ensure_ascii=False, default=str).encode("utf-8"),
                         "application/json; charset=utf-8", codigo)

        def do_POST(self):  # noqa: N802
            # Só aceita comandos vindos da própria página local (protege contra outros sites abertos no navegador).
            origem = self.headers.get("Origin") or ""
            host = urlparse(origem).hostname if origem else None
            if host not in (None, "127.0.0.1", "localhost"):
                return self._json({"erro": "origem não permitida"}, 403)
            partes = [p for p in urlparse(self.path).path.split("/") if p]
            if controle is None or len(partes) != 3 or partes[:2] != ["api", "varredura"]:
                return self._json({"erro": "não encontrado"}, 404)
            if partes[2] == "iniciar":
                return self._json(controle.iniciar())
            if partes[2] == "pausar":
                return self._json(controle.parar())
            self._json({"erro": "ação desconhecida"}, 404)

        def do_GET(self):  # noqa: N802
            url = urlparse(self.path)
            partes = [p for p in url.path.split("/") if p]
            try:
                if not partes:
                    return self._enviar(PAGINA.read_bytes(), "text/html; charset=utf-8")
                if partes == ["api", "varredura"]:
                    return self._json(controle.estado() if controle else {"rodando": False, "parando": False, "erro": None})
                if partes == ["api", "ceu"]:
                    return self._json(fundo_ceu(caminho_db.parent, servidores_vizier))
                if not caminho_db.exists():
                    return self._json({"erro": "banco ainda não existe: clique em Iniciar varredura"}, 503)
                con = _conectar(caminho_db)
                try:
                    if partes == ["api", "resumo"]:
                        return self._json(resumo(con))
                    if partes == ["api", "alvos"]:
                        return self._json(alvos(con, parse_qs(url.query).get("status", [None])[0]))
                    if len(partes) == 3 and partes[:2] == ["api", "analise"] and partes[2].isdigit():
                        d = analise(con, int(partes[2]))
                        return self._json(d) if d else self._json({"erro": "análise não encontrada"}, 404)
                    if len(partes) == 3 and partes[0] == "img" and partes[1].isdigit() and partes[2] in IMAGENS:
                        r = con.execute("SELECT pasta_relatorio FROM analises WHERE id=?", (int(partes[1]),)).fetchone()
                        arq = Path(r["pasta_relatorio"]) / partes[2] if r and r["pasta_relatorio"] else None
                        if arq and arq.exists():
                            return self._enviar(arq.read_bytes(), "image/png")
                finally:
                    con.close()
                self._json({"erro": "não encontrado"}, 404)
            except Exception as e:  # noqa: BLE001
                self._json({"erro": f"{type(e).__name__}: {e}"}, 500)

    return ThreadingHTTPServer(("127.0.0.1", porta), Tratador)
