"""Banco de dados científico (SQLite).

Princípios:
- Histórico preservado: cada análise é uma linha nova em `analises`; nada é
  sobrescrito. O "estado atual" de um alvo é a análise mais recente.
- Rastreabilidade: toda análise guarda versão do algoritmo, hash da configuração
  e o JSON completo dos resultados; toda consulta a catálogo guarda sucesso/erro.
- A fila (`fila`) permite retomar após interrupção: um alvo em 'processando'
  quando o programa morreu volta para 'pendente' na retomada.

O arquivo fica em <ARGOS_DATA_DIR>/argos.db (fora do OneDrive: SQLite e
sincronização de arquivos não combinam).
"""

from __future__ import annotations

import json
import os
import sqlite3
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterator

ESQUEMA = """
CREATE TABLE IF NOT EXISTS regioes (
    id INTEGER PRIMARY KEY, ra REAL NOT NULL, dec REAL NOT NULL, raio_graus REAL NOT NULL,
    origem TEXT NOT NULL, criado_em TEXT NOT NULL, n_alvos INTEGER,
    UNIQUE(ra, dec, raio_graus)
);
CREATE TABLE IF NOT EXISTS alvos (
    tic INTEGER PRIMARY KEY, ra REAL, dec REAL, tmag REAL, teff REAL, logg REAL,
    pmra REAL, pmdec REAL, gaia_dr3 TEXT, regiao_id INTEGER REFERENCES regioes(id), criado_em TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS fila (
    tic INTEGER PRIMARY KEY REFERENCES alvos(tic),
    estado TEXT NOT NULL CHECK (estado IN ('pendente','processando','concluido','erro','sem_dados')),
    tentativas INTEGER NOT NULL DEFAULT 0, erro TEXT, atualizado_em TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS analises (
    id INTEGER PRIMARY KEY, tic INTEGER NOT NULL REFERENCES alvos(tic),
    executado_em TEXT NOT NULL, versao_argos TEXT NOT NULL, hash_config TEXT NOT NULL,
    setores TEXT NOT NULL, autor_dados TEXT, metodo TEXT NOT NULL,
    status TEXT NOT NULL, justificativa TEXT NOT NULL,
    periodo_d REAL, sigma_periodo_d REAL, amplitude REAL, snr REAL, fap REAL,
    n_frequencias INTEGER, crowdsap REAL, pasta_relatorio TEXT, resultados_json TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS ix_analises_tic ON analises(tic);
CREATE INDEX IF NOT EXISTS ix_analises_status ON analises(status);
CREATE TABLE IF NOT EXISTS indicadores (
    id INTEGER PRIMARY KEY, analise_id INTEGER NOT NULL REFERENCES analises(id),
    serie TEXT NOT NULL, codigo TEXT NOT NULL, nivel TEXT NOT NULL, descricao TEXT NOT NULL, valores_json TEXT
);
CREATE INDEX IF NOT EXISTS ix_indicadores_analise ON indicadores(analise_id);
CREATE TABLE IF NOT EXISTS consultas_catalogo (
    id INTEGER PRIMARY KEY, analise_id INTEGER NOT NULL REFERENCES analises(id),
    catalogo TEXT NOT NULL, servidor TEXT, consultado_em TEXT NOT NULL,
    sucesso INTEGER NOT NULL, erro TEXT, n_registros INTEGER, sep_minima_arcsec REAL, registros_json TEXT
);
CREATE INDEX IF NOT EXISTS ix_consultas_analise ON consultas_catalogo(analise_id);
CREATE TABLE IF NOT EXISTS produtos (
    tic INTEGER NOT NULL, setor INTEGER NOT NULL, autor TEXT NOT NULL, exptime_s REAL NOT NULL, data_url TEXT NOT NULL,
    PRIMARY KEY (tic, setor, autor, exptime_s)
);
CREATE TABLE IF NOT EXISTS progresso (
    id INTEGER PRIMARY KEY CHECK (id = 1), tic INTEGER, etapa INTEGER, detalhe TEXT,
    iniciado_em TEXT, atualizado_em TEXT, pid INTEGER, pid_criado INTEGER
);
CREATE TABLE IF NOT EXISTS eventos (
    id INTEGER PRIMARY KEY, quando TEXT NOT NULL, tipo TEXT NOT NULL, mensagem TEXT NOT NULL
);
"""


def criacao_processo(pid: int | None) -> int | None:
    """Instante de criação do processo (inteiro opaco), ou None se ele não existe.

    PID + instante de criação identificam um processo sem ambiguidade. Só o PID não basta: o
    sistema operacional reaproveita números. Caso real (2026-12-07): o PID de um reprocessamento
    morto foi dado, dois minutos depois, a um serviço do Windows, e o painel concluiu que havia
    uma varredura em andamento.
    """
    if not pid:
        return None
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes

        h = ctypes.windll.kernel32.OpenProcess(0x1000, False, int(pid))   # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return None
        try:
            criado, saida, nucleo, usuario = (wintypes.FILETIME() for _ in range(4))
            if not ctypes.windll.kernel32.GetProcessTimes(h, ctypes.byref(criado), ctypes.byref(saida),
                                                          ctypes.byref(nucleo), ctypes.byref(usuario)):
                return None
            return (criado.dwHighDateTime << 32) | criado.dwLowDateTime
        finally:
            ctypes.windll.kernel32.CloseHandle(h)
    try:
        return int(os.stat(f"/proc/{int(pid)}").st_ctime_ns)
    except OSError:
        return None


def processo_vivo(pid: int | None, criado: int | None = None) -> bool:
    """O processo com este PID ainda existe e, se `criado` for dado, é o MESMO processo?
    Distingue uma varredura realmente em andamento de um registro deixado por um processo que
    morreu (queda, reinício), mesmo que o número tenha sido reaproveitado."""
    if not pid:
        return False
    if criado is not None and criacao_processo(pid) != criado:
        return False
    if os.name == "nt":
        import ctypes

        CONSULTA_LIMITADA, AINDA_ATIVO = 0x1000, 259
        h = ctypes.windll.kernel32.OpenProcess(CONSULTA_LIMITADA, False, int(pid))
        if not h:
            return False
        try:
            codigo = ctypes.c_ulong()
            ok = ctypes.windll.kernel32.GetExitCodeProcess(h, ctypes.byref(codigo))
            return bool(ok) and codigo.value == AINDA_ATIVO
        finally:
            ctypes.windll.kernel32.CloseHandle(h)
    try:
        os.kill(int(pid), 0)
        return True
    except OSError:
        return False


def agora() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class Banco:
    def __init__(self, caminho: Path):
        caminho.parent.mkdir(parents=True, exist_ok=True)
        self.caminho = caminho
        self.con = sqlite3.connect(caminho, timeout=30)
        self.con.row_factory = sqlite3.Row
        self.con.execute("PRAGMA journal_mode=WAL")   # leitura (painel) concorrente com escrita (varredura)
        self.con.execute("PRAGMA foreign_keys=ON")
        self.con.executescript(ESQUEMA)
        # migração: 'progresso' é transitória; recriada se for de uma versão sem pid/pid_criado
        if "pid_criado" not in {r["name"] for r in self.con.execute("PRAGMA table_info(progresso)")}:
            self.con.executescript("DROP TABLE progresso;" + ESQUEMA)
        # migração: coluna acrescentada na Fase 2 (confirmação por 2ª fonte)
        colunas = {r["name"] for r in self.con.execute("PRAGMA table_info(analises)")}
        if "confirmacao" not in colunas:
            self.con.execute("ALTER TABLE analises ADD COLUMN confirmacao TEXT")
        self.con.commit()

    # ---- progresso ao vivo (lido pelo painel) --------------------------------
    def progresso(self, tic: int | None, etapa: int = 0, detalhe: str = "") -> None:
        """Etapa atual do alvo em processamento; tic=None limpa (sistema ocioso)."""
        with self.transacao() as c:
            if tic is None:
                c.execute("DELETE FROM progresso")
                return
            ant = c.execute("SELECT tic, iniciado_em FROM progresso WHERE id=1").fetchone()
            # tic 0 = "escolhendo o próximo campo": cada escolha reinicia o cronômetro
            inicio = ant["iniciado_em"] if ant and ant["tic"] == tic and tic > 0 else agora()
            # pid + instante de criação: permitem saber se quem gravou este registro ainda está vivo
            c.execute("INSERT OR REPLACE INTO progresso (id, tic, etapa, detalhe, iniciado_em, atualizado_em, pid, "
                      "pid_criado) VALUES (1,?,?,?,?,?,?,?)",
                      (tic, etapa, detalhe, inicio, agora(), os.getpid(), criacao_processo(os.getpid())))

    def fechar(self) -> None:
        self.con.close()

    @contextmanager
    def transacao(self) -> Iterator[sqlite3.Connection]:
        try:
            yield self.con
            self.con.commit()
        except Exception:
            self.con.rollback()
            raise

    # ---- eventos -----------------------------------------------------------
    def evento(self, tipo: str, mensagem: str) -> None:
        with self.transacao() as c:
            c.execute("INSERT INTO eventos (quando, tipo, mensagem) VALUES (?,?,?)", (agora(), tipo, mensagem))

    # ---- regiões e alvos ---------------------------------------------------
    def registrar_regiao(self, ra: float, dec: float, raio: float, origem: str) -> tuple[int, bool]:
        """Retorna (id, nova). Regiões repetidas não são duplicadas."""
        r = self.con.execute("SELECT id FROM regioes WHERE ra=? AND dec=? AND raio_graus=?", (ra, dec, raio)).fetchone()
        if r:
            return int(r["id"]), False
        with self.transacao() as c:
            cur = c.execute("INSERT INTO regioes (ra, dec, raio_graus, origem, criado_em) VALUES (?,?,?,?,?)",
                            (ra, dec, raio, origem, agora()))
        return int(cur.lastrowid), True

    def adicionar_alvos(self, alvos: list[dict[str, Any]], regiao_id: int | None) -> int:
        """Insere alvos novos e os coloca na fila. Alvos já existentes são ignorados."""
        novos = 0
        with self.transacao() as c:
            for a in alvos:
                cur = c.execute(
                    "INSERT OR IGNORE INTO alvos (tic, ra, dec, tmag, teff, logg, pmra, pmdec, gaia_dr3, regiao_id, criado_em)"
                    " VALUES (:tic,:ra,:dec,:tmag,:teff,:logg,:pmra,:pmdec,:gaia_dr3,:regiao_id,:criado_em)",
                    {**a, "regiao_id": regiao_id, "criado_em": agora()})
                if cur.rowcount:
                    novos += 1
                    c.execute("INSERT OR IGNORE INTO fila (tic, estado, atualizado_em) VALUES (?, 'pendente', ?)",
                              (a["tic"], agora()))
            if regiao_id is not None:
                c.execute("UPDATE regioes SET n_alvos=? WHERE id=?", (len(alvos), regiao_id))
        return novos

    # ---- produtos TESS conhecidos (uma consulta ao MAST por campo) ------------
    def gravar_produtos(self, produtos: dict[int, list[dict]]) -> None:
        with self.transacao() as c:
            c.executemany(
                "INSERT OR REPLACE INTO produtos (tic, setor, autor, exptime_s, data_url) VALUES (?,?,?,?,?)",
                [(tic, p["setor"], p["autor"], p["exptime_s"], p["data_url"]) for tic, lista in produtos.items() for p in lista])

    def produtos(self, tic: int) -> list[dict]:
        return [dict(r) for r in self.con.execute(
            "SELECT setor, autor, exptime_s, data_url FROM produtos WHERE tic=? ORDER BY setor", (tic,))]

    def marcar_sem_dados(self, tics: list[int], motivo: str) -> None:
        """Estrelas que o MAST informou não terem curva de luz: saem da fila sem custo de rede."""
        with self.transacao() as c:
            c.executemany("UPDATE fila SET estado='sem_dados', erro=?, atualizado_em=? WHERE tic=? AND estado='pendente'",
                          [(motivo, agora(), t) for t in tics])

    def alvo(self, tic: int) -> sqlite3.Row | None:
        return self.con.execute("SELECT * FROM alvos WHERE tic=?", (tic,)).fetchone()

    # ---- fila --------------------------------------------------------------
    def recuperar_interrompidos(self) -> int:
        with self.transacao() as c:
            cur = c.execute("UPDATE fila SET estado='pendente', atualizado_em=? WHERE estado='processando'", (agora(),))
        return cur.rowcount

    def proximo_pendente(self, max_tentativas: int) -> int | None:
        """Próximo alvo: mais brilhante primeiro (melhor S/N); erros são retentados até o limite."""
        r = self.con.execute(
            "SELECT f.tic FROM fila f JOIN alvos a ON a.tic=f.tic "
            "WHERE f.estado='pendente' OR (f.estado='erro' AND f.tentativas < ?) "
            "ORDER BY (f.estado='erro'), a.tmag LIMIT 1", (max_tentativas,)).fetchone()
        return int(r["tic"]) if r else None

    def marcar(self, tic: int, estado: str, erro: str | None = None, conta_tentativa: bool = False) -> None:
        with self.transacao() as c:
            c.execute("UPDATE fila SET estado=?, erro=?, tentativas=tentativas+?, atualizado_em=? WHERE tic=?",
                      (estado, erro, int(conta_tentativa), agora(), tic))

    def resumo_fila(self) -> dict[str, int]:
        return {r["estado"]: r["n"] for r in self.con.execute("SELECT estado, COUNT(*) n FROM fila GROUP BY estado")}

    # ---- análises ----------------------------------------------------------
    def gravar_analise(self, tic: int, resumo: dict[str, Any], resultados: dict, indicadores: list[dict],
                       consultas: list[dict]) -> int:
        with self.transacao() as c:
            cur = c.execute(
                "INSERT INTO analises (tic, executado_em, versao_argos, hash_config, setores, autor_dados, metodo, status,"
                " justificativa, periodo_d, sigma_periodo_d, amplitude, snr, fap, n_frequencias, crowdsap,"
                " pasta_relatorio, confirmacao, resultados_json) VALUES (:tic,:executado_em,:versao_argos,:hash_config,:setores,"
                ":autor_dados,:metodo,:status,:justificativa,:periodo_d,:sigma_periodo_d,:amplitude,:snr,:fap,"
                ":n_frequencias,:crowdsap,:pasta_relatorio,:confirmacao,:resultados_json)",
                {"confirmacao": None, **resumo, "tic": tic, "executado_em": agora(),
                 "resultados_json": json.dumps(resultados, ensure_ascii=False, default=str)})
            aid = int(cur.lastrowid)
            c.executemany(
                "INSERT INTO indicadores (analise_id, serie, codigo, nivel, descricao, valores_json) VALUES (?,?,?,?,?,?)",
                [(aid, i["serie"], i["codigo"], i["nivel"], i["descricao"],
                  json.dumps(i.get("valores"), ensure_ascii=False, default=str)) for i in indicadores])
            c.executemany(
                "INSERT INTO consultas_catalogo (analise_id, catalogo, servidor, consultado_em, sucesso, erro, n_registros,"
                " sep_minima_arcsec, registros_json) VALUES (?,?,?,?,?,?,?,?,?)",
                [(aid, q["catalogo"], q.get("servidor"), q["consultado_em"], int(q["sucesso"]), q.get("erro"),
                  q.get("n_registros"), q.get("sep_minima_arcsec"),
                  json.dumps(q.get("registros"), ensure_ascii=False, default=str)) for q in consultas])
        return aid

    def ultimas_analises(self, status: str | None = None, limite: int = 500) -> list[sqlite3.Row]:
        """Análise mais recente de cada alvo (opcionalmente filtrada por status)."""
        sql = ("SELECT an.*, a.ra, a.dec, a.tmag, a.teff FROM analises an JOIN alvos a ON a.tic=an.tic "
               "WHERE an.id IN (SELECT MAX(id) FROM analises GROUP BY tic)")
        args: list[Any] = []
        if status:
            sql += " AND an.status=?"
            args.append(status)
        sql += " ORDER BY an.id DESC LIMIT ?"
        args.append(limite)
        return list(self.con.execute(sql, args))

    def contagem_status(self) -> dict[str, int]:
        return {r["status"]: r["n"] for r in self.con.execute(
            "SELECT status, COUNT(*) n FROM analises WHERE id IN (SELECT MAX(id) FROM analises GROUP BY tic) GROUP BY status")}


def abrir(cfg) -> Banco:
    return Banco(cfg.diretorio_dados / "argos.db")
