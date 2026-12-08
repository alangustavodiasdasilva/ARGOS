"""Painel local do ARGOS: servidor HTTP mínimo (biblioteca padrão) sobre o banco.

As leituras do banco são feitas numa conexão somente leitura (mode=ro). O painel, porém,
não é passivo: os POST /api/varredura/iniciar|pausar ligam e pausam a varredura (que grava
no banco), e alguns GET gravam cache local (fundo do céu, vizinhança consultada na hora).
Escuta apenas em 127.0.0.1; os POST só são aceitos da própria página (Origin exato + cabeçalho
X-Argos) e todo pedido precisa de Host 127.0.0.1/localhost (contra DNS rebinding).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sqlite3
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from argos import __version__
from argos.crossmatch import CATALOGOS

IMAGENS = {"01_curvas_de_luz.png", "02_periodograma.png", "03_curva_dobrada.png", "pixels.png"}
LIMITE_ALVOS = 2000          # a lista devolve as análises mais recentes; o resumo traz o total por situação
_TRAVAS_VIZ: dict[int, threading.Lock] = {}
_TRAVA_GERAL = threading.Lock()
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
        colunas = {r["name"] for r in con.execute("PRAGMA table_info(progresso)")}
        sel_pid = "p.pid" if "pid" in colunas else "NULL AS pid"
        sel_cri = "p.pid_criado" if "pid_criado" in colunas else "NULL AS pid_criado"
        p = con.execute(f"SELECT p.tic, p.etapa, p.detalhe, p.iniciado_em, p.atualizado_em, {sel_pid}, {sel_cri}, "
                        "a.tmag, a.ra, a.dec FROM progresso p LEFT JOIN alvos a ON a.tic=p.tic WHERE p.id=1").fetchone()
        prog = dict(p) if p else None
        # Registro deixado por um processo que morreu (queda, sessão encerrada) não é progresso:
        # mostrá-lo fazia o painel dizer "varrendo" e travar o botão com nada em execução.
        # Sem o instante de criação (registro de versão antiga) não há como identificar o
        # processo com segurança — o PID pode ter sido reaproveitado —, então é tratado como morto.
        if prog is not None:
            from argos.db import processo_vivo

            if prog.get("pid_criado") is None or not processo_vivo(prog["pid"], prog["pid_criado"]):
                prog = None
            else:
                prog.pop("pid_criado", None)
    recentes = [dict(r) for r in con.execute(
        "SELECT an.id, an.tic, an.status, an.periodo_d, an.snr, an.executado_em, a.ra, a.dec, a.tmag "
        "FROM analises an JOIN alvos a ON a.tic=an.tic ORDER BY an.id DESC LIMIT 12")]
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
    return [dict(r) for r in con.execute(sql + f" ORDER BY an.id DESC LIMIT {LIMITE_ALVOS}", args)]


def _pixels_resumido(pix: dict | None) -> dict | None:
    """Resultado da análise de pixels sem as imagens brutas (só o que a tela mostra)."""
    if not pix:
        return None
    setores = []
    for s in pix.get("setores") or []:
        setores.append({k: s.get(k) for k in ("setor", "origem", "veredito", "motivo", "snr_imagem", "n_blocos",
                                              "validacao_cruzada", "erro_tipo", "fonte_leste_norte_arcsec",
                                              "sigma_leste_norte_arcsec", "distancias")})
    return {k: pix.get(k) for k in ("veredito", "motivo", "periodo_d", "gerado_em", "erro")} | {"setores": setores}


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
    d["fourier"] = res.get("fourier")
    d["pixels"] = _pixels_resumido(res.get("pixels"))
    d["tem_vizinhanca_gravada"] = res.get("vizinhanca") is not None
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


def _ler_cache_json(arq: Path) -> dict | None:
    try:
        return json.loads(arq.read_text(encoding="utf-8")) if arq.exists() else None
    except (OSError, ValueError):     # arquivo pela metade/corrompido: trata como ausente
        return None


def vizinhas_da_analise(caminho_db: Path, aid: int, cfg, dir_cache: Path) -> dict | None:
    """Vizinhança Gaia DR4 de uma análise: usa a gravada na análise ou no cache local; para análises
    antigas ou de estrelas já catalogadas, consulta agora (só se `cfg` existir, isto é, no `argos painel`)
    e guarda no cache local (o banco não é alterado). A conexão ao banco é fechada antes da consulta
    de rede, e pedidos simultâneos da mesma análise esperam a primeira consulta."""
    from argos.vizinhanca import resumo_texto

    con = _conectar(caminho_db)
    try:
        r = con.execute("SELECT an.resultados_json, an.amplitude, a.ra, a.dec, a.tmag, a.pmra, a.pmdec FROM analises an "
                        "JOIN alvos a ON a.tic=an.tic WHERE an.id=?", (aid,)).fetchone()
        r = dict(r) if r else None
    finally:
        con.close()
    if r is None:
        return None
    res = json.loads(r["resultados_json"] or "{}")
    viz = res.get("vizinhanca")
    arq = dir_cache / f"vizinhas_{aid}.json"
    if viz is None:
        viz = _ler_cache_json(arq)
    if viz is None:
        if cfg is None:
            return {"avaliado": False, "motivo": "vizinhança não gravada nesta análise (a consulta na hora só "
                                                 "funciona no painel local aberto por `argos painel`)"}
        if r["ra"] is None:
            return {"avaliado": False, "motivo": "alvo sem coordenadas"}
        with _TRAVA_GERAL:
            trava = _TRAVAS_VIZ.setdefault(aid, threading.Lock())
        with trava:
            viz = _ler_cache_json(arq)          # outro pedido pode ter acabado de gravar
            if viz is None:
                from argos.varredura import pico_a_pico
                from argos.vizinhanca import avaliar_origem, consultar_vizinhas

                pm = None
                if r["pmra"] is not None and r["pmdec"] is not None:
                    pm = (r["pmra"] ** 2 + r["pmdec"] ** 2) ** 0.5
                pico = pico_a_pico(res.get("desenho")) or (2 * r["amplitude"] if r["amplitude"] else None)
                try:
                    viz = avaliar_origem(consultar_vizinhas(r["ra"], r["dec"], pm, r["tmag"], cfg), pico)
                except Exception as e:  # noqa: BLE001
                    return {"avaliado": False, "falha_acesso": True,
                            "motivo": f"consulta ao Gaia DR4 falhou ({type(e).__name__}: {str(e)[:120]})"}
                dir_cache.mkdir(parents=True, exist_ok=True)
                tmp = arq.with_suffix(".tmp")
                tmp.write_text(json.dumps(viz), encoding="utf-8")
                tmp.replace(arq)
    viz["resumo"] = resumo_texto(viz)[1]
    return viz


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
        """Há outra varredura viva (ex.: `argos autonomo` num terminal)?

        Critério: o processo que gravou o registro de progresso ainda existe e não é este.
        (A versão anterior olhava a idade do registro e confundia um processo morto num reinício
        com uma varredura em andamento: o painel recusou-se a iniciar em 2026-12-07.)
        """
        import os

        from argos.db import processo_vivo

        caminho = self.cfg.diretorio_dados / "argos.db"
        if not caminho.exists():
            return False
        con = _conectar(caminho)
        try:
            colunas = {r["name"] for r in con.execute("PRAGMA table_info(progresso)")}
            if "pid_criado" not in colunas:
                return False          # registro de versão antiga: não há como saber; não bloqueia
            r = con.execute("SELECT pid, pid_criado FROM progresso WHERE id=1").fetchone()
        finally:
            con.close()
        # PID sozinho não identifica o processo (o sistema reaproveita números): exige também o
        # mesmo instante de criação.
        return (bool(r) and r["pid"] != os.getpid() and r["pid_criado"] is not None
                and processo_vivo(r["pid"], r["pid_criado"]))

    def iniciar(self) -> dict:
        import threading

        with self._trava:
            if self.rodando:
                return {"ok": True, **self.estado()}
            if self._externa_ativa():
                # a mensagem vem DEPOIS do estado: antes, o 'erro: None' do estado a apagava
                return {**self.estado(), "ok": False, "erro": "já existe uma varredura em andamento em outro terminal"}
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
    hosts_ok = {f"127.0.0.1:{porta}", f"localhost:{porta}"}
    origens_ok = {f"http://{h}" for h in hosts_ok}

    class Tratador(BaseHTTPRequestHandler):
        def log_message(self, *args):   # silencia o log de acesso
            pass

        def _host_ok(self) -> bool:
            # Contra DNS rebinding: um site que aponte seu domínio para 127.0.0.1 chega aqui com outro Host.
            if (self.headers.get("Host") or "") in hosts_ok:
                return True
            self._json({"erro": "host não permitido"}, 421)
            return False

        def _enviar(self, corpo: bytes, tipo: str, codigo: int = 200):
            etag = None
            if codigo == 200 and self.command == "GET":
                etag = '"' + hashlib.sha1(corpo).hexdigest()[:20] + '"'
                if self.headers.get("If-None-Match") == etag:
                    self.send_response(304)
                    self.send_header("ETag", etag)
                    self.send_header("Cache-Control", "no-cache")
                    self.end_headers()
                    return
            comprimir = len(corpo) > 1024 and "gzip" in (self.headers.get("Accept-Encoding") or "") \
                and not tipo.startswith("image/")
            if comprimir:
                corpo = gzip.compress(corpo, compresslevel=5)
            self.send_response(codigo)
            self.send_header("Content-Type", tipo)
            self.send_header("Content-Length", str(len(corpo)))
            if comprimir:
                self.send_header("Content-Encoding", "gzip")
                self.send_header("Vary", "Accept-Encoding")
            if etag:
                self.send_header("ETag", etag)
                self.send_header("Cache-Control", "no-cache")   # sempre revalida (304 se nada mudou)
            else:
                self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(corpo)

        def _json(self, obj, codigo: int = 200):
            self._enviar(json.dumps(obj, ensure_ascii=False, default=str).encode("utf-8"),
                         "application/json; charset=utf-8", codigo)

        def do_POST(self):  # noqa: N802
            # Só aceita comandos vindos da própria página local (protege contra outros sites abertos no navegador):
            # Origin tem de ser exatamente esta página (ausente ou "null" é recusado: iframe sandbox, file://)
            # e o cabeçalho próprio X-Argos força o navegador a fazer preflight CORS, que este servidor não autoriza.
            if not self._host_ok():
                return
            if (self.headers.get("Origin") or "") not in origens_ok or self.headers.get("X-Argos") != "1":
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
            if not self._host_ok():
                return
            url = urlparse(self.path)
            partes = [p for p in url.path.split("/") if p]
            # ids absurdos (OverflowError no SQLite, int() de milhares de dígitos) respondem 404, não 500
            if any(p.isdigit() and len(p) > 12 for p in partes):
                return self._json({"erro": "não encontrado"}, 404)
            try:
                if not partes:
                    return self._enviar(PAGINA.read_bytes(), "text/html; charset=utf-8")
                if partes == ["api", "varredura"]:
                    return self._json(controle.estado() if controle else {"rodando": False, "parando": False, "erro": None})
                if partes == ["api", "ceu"]:
                    return self._json(fundo_ceu(caminho_db.parent, servidores_vizier))
                # Estudos sob demanda: dossiês gravados em <dados>/estudos (um arquivo por estrela)
                if partes == ["api", "cmd"]:   # fundo real do diagrama cor-magnitude (Gaia DR3, estrelas próximas)
                    arq = PAGINA.parent / "dados" / "cmd_fundo.json"
                    if not arq.exists():
                        return self._json({"erro": "fundo do diagrama cor-magnitude não instalado"}, 404)
                    return self._enviar(arq.read_bytes(), "application/json; charset=utf-8")
                if len(partes) == 3 and partes[:2] == ["api", "ficha"] and partes[2].isdigit():   # deploy/github/fichas.py
                    arq = caminho_db.parent / "fichas" / f"TIC_{int(partes[2])}.json"
                    if arq.exists():
                        return self._enviar(arq.read_bytes(), "application/json; charset=utf-8")
                    return self._json({"erro": "ficha ainda não montada"}, 404)
                if partes == ["api", "hr"]:    # posição das estrelas analisadas no diagrama (deploy/github/hr.py)
                    arq = caminho_db.parent / "hr.json"
                    return self._enviar(arq.read_bytes() if arq.exists() else b'{"estrelas": {}}', "application/json; charset=utf-8")
                if partes == ["api", "estudos"]:
                    from argos.estudo import listar_dossies
                    return self._json(listar_dossies(caminho_db.parent / "estudos"))
                if len(partes) == 3 and partes[:2] == ["api", "estudo"] and partes[2].isdigit():
                    arq = caminho_db.parent / "estudos" / f"TIC_{int(partes[2])}.json"
                    if arq.exists():
                        return self._enviar(arq.read_bytes(), "application/json; charset=utf-8")
                    return self._json({"erro": "não há estudo desta estrela"}, 404)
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
                    if len(partes) == 3 and partes[:2] == ["api", "vizinhas"] and partes[2].isdigit():
                        con.close()   # a vizinhança abre a própria conexão e a fecha antes de ir à rede
                        d = vizinhas_da_analise(caminho_db, int(partes[2]), controle.cfg if controle else None,
                                                caminho_db.parent / "cache")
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
