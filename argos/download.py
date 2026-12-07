"""Aquisição de curvas de luz TESS no MAST, com cache e proveniência.

Regras:
- Arquivos originais ficam imutáveis em <dados>/raw/mast/ (estrutura do astroquery).
- Cada arquivo baixado recebe um registro de proveniência com SHA-256.
- "Nenhum dado encontrado" (busca válida, resultado vazio) é diferente de
  "falha na consulta" (rede/servidor). Falhas levantam `ErroAquisicao` e nunca
  são interpretadas como ausência de dados.
"""

from __future__ import annotations

import hashlib
import json
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from argos.config import Config
from argos.logs import obter_logger

log = obter_logger("download")

CHAVES_META = ("SECTOR", "CAMERA", "CCD", "TICID", "OBJECT", "RA_OBJ", "DEC_OBJ", "TESSMAG", "TEFF",
               "RADIUS", "CROWDSAP", "FLFRCSAP", "PDCVAR", "PDCMETHD", "PROCVER", "DATA_REL",
               "TIMEDEL", "TSTART", "TSTOP")


class ErroAquisicao(RuntimeError):
    """Falha técnica de acesso aos dados (não significa ausência de dados)."""


class SemDados(LookupError):
    """A consulta foi bem-sucedida, mas não há produtos com os critérios pedidos."""


@dataclass
class ArquivoLC:
    alvo: str
    caminho: str
    setor: int
    autor: str
    exptime_s: float
    nome_produto: str
    sha256: str
    baixado_em: str
    metadados: dict

    def como_dict(self) -> dict:
        return asdict(self)


def sha256_arquivo(caminho: Path) -> str:
    h = hashlib.sha256()
    with caminho.open("rb") as f:
        for bloco in iter(lambda: f.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def _com_retentativas(func, descricao: str, tentativas: int = 4, espera_s: float = 5.0):
    """Executa com backoff exponencial; respeita o MAST espaçando as tentativas."""
    ultimo = None
    for i in range(tentativas):
        try:
            return func()
        except Exception as e:  # noqa: BLE001 — erros de rede vêm de várias bibliotecas
            ultimo = e
            log.warning(f"{descricao}: tentativa {i + 1}/{tentativas} falhou: {type(e).__name__}: {e}")
            if i < tentativas - 1:
                time.sleep(espera_s * 2**i)
    raise ErroAquisicao(f"{descricao} falhou após {tentativas} tentativas: {ultimo}") from ultimo


def _serializavel(v):
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return float(v)
    if isinstance(v, (str, int, float, bool)) or v is None:
        return v
    return str(v)


def extrair_metadados(lc) -> dict:
    return {k: _serializavel(lc.meta.get(k)) for k in CHAVES_META if k in lc.meta}


class Repositorio:
    """Índice local de arquivos por alvo: <dados>/raw/indice.json."""

    def __init__(self, cfg: Config):
        self.cfg = cfg
        self.raiz = cfg.diretorio_dados / "raw"
        self.dir_mast = self.raiz / "mast"
        self.arquivo_indice = self.raiz / "indice.json"

    def _ler(self) -> dict:
        if self.arquivo_indice.exists():
            return json.loads(self.arquivo_indice.read_text(encoding="utf-8"))
        return {}

    def _gravar(self, dados: dict) -> None:
        self.raiz.mkdir(parents=True, exist_ok=True)
        tmp = self.arquivo_indice.with_suffix(".tmp")
        tmp.write_text(json.dumps(dados, indent=2, ensure_ascii=False), encoding="utf-8")
        tmp.replace(self.arquivo_indice)   # escrita atômica

    @staticmethod
    def chave(alvo: str) -> str:
        return " ".join(alvo.strip().upper().split())

    def registrar(self, arquivos: list[ArquivoLC]) -> None:
        dados = self._ler()
        for a in arquivos:
            lista = dados.setdefault(self.chave(a.alvo), [])
            lista[:] = [x for x in lista if x["nome_produto"] != a.nome_produto]
            lista.append(a.como_dict())
            lista.sort(key=lambda x: x["setor"])
        self._gravar(dados)

    def arquivos(self, alvo: str, verificar: bool = True) -> list[ArquivoLC]:
        """Arquivos locais do alvo; verifica o SHA-256 (dados corrompidos = erro)."""
        itens = [ArquivoLC(**x) for x in self._ler().get(self.chave(alvo), [])]
        if verificar:
            for a in itens:
                p = Path(a.caminho)
                if not p.exists():
                    raise ErroAquisicao(f"Arquivo do índice ausente: {p}")
                if sha256_arquivo(p) != a.sha256:
                    raise ErroAquisicao(f"SHA-256 não confere (arquivo alterado/corrompido): {p}")
        return itens


def buscar(alvo: str, cfg: Config):
    """Busca produtos de curva de luz no MAST (autor e cadência da configuração)."""
    import lightkurve as lk

    sr = _com_retentativas(
        lambda: lk.search_lightcurve(alvo, author=cfg.dados.autor_preferido, exptime=cfg.dados.cadencia_s),
        f"busca MAST '{alvo}'")
    return sr


def selecionar_produtos(tabela, tic: int, autores: tuple[str, ...], max_setores: int) -> list[int]:
    """Índices das linhas a baixar: um produto por setor, do próprio TIC.

    Preferência: ordem de `autores`; depois a cadência mais próxima de 120 s
    (20 s é evitada: arquivos 6× maiores sem ganho para os períodos buscados).
    Setores mais antigos primeiro, até `max_setores`.
    """
    por_setor: dict[int, tuple[tuple[int, float], int]] = {}
    for i in range(len(tabela)):
        if str(tabela["target_name"][i]).strip() != str(tic):
            continue   # a busca por posição também devolve vizinhas
        autor = str(tabela["author"][i])
        if autor not in autores:
            continue
        exptime = float(tabela["exptime"][i])
        chave = (autores.index(autor), abs(exptime - 120.0) + (1e4 if exptime < 100 else 0))
        setor = int(tabela["sequence_number"][i])
        if setor not in por_setor or chave < por_setor[setor][0]:
            por_setor[setor] = (chave, i)
    return [por_setor[s][1] for s in sorted(por_setor)[:max_setores]]


def listar_produtos_regiao(ra: float, dec: float, raio_graus: float, cfg: Config) -> dict[int, list[dict]]:
    """UMA consulta ao MAST para o campo inteiro: quais estrelas têm curva de luz, de qual autor,
    em qual setor, e o endereço de cada arquivo.

    Substitui uma busca por estrela (5–15 s cada, e dois terços delas só para descobrir que
    não há dados). Medido em 2026-12-07: 16 s para um campo de 0,15°; 25 s para 0,5°.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import Observations

    t = _com_retentativas(
        lambda: Observations.query_criteria(coordinates=SkyCoord(ra * u.deg, dec * u.deg), radius=raio_graus * u.deg,
                                            obs_collection=["TESS", "HLSP"],
                                            provenance_name=list(cfg.varredura.autores),
                                            dataproduct_type="timeseries"),
        f"consulta de produtos MAST ({ra:.4f}, {dec:.4f}, r={raio_graus}°)")
    produtos: dict[int, list[dict]] = {}
    for l in t:
        nome, url = str(l["target_name"]).strip(), str(l["dataURL"]).strip()
        if not nome.isdigit() or not url.endswith("_lc.fits"):
            continue     # só curvas de luz de alvos TIC (ignora, p.ex., produtos de imagem)
        produtos.setdefault(int(nome), []).append({"setor": int(l["sequence_number"]), "autor": str(l["provenance_name"]),
                                                   "exptime_s": float(l["t_exptime"]), "data_url": url})
    return produtos


def _escolher(produtos: list[dict], autores: tuple[str, ...], max_setores: int) -> list[dict]:
    """Mesma preferência de `selecionar_produtos`: um produto por setor; autor preferido; cadência
    mais próxima de 120 s (20 s evitada); setores mais antigos primeiro."""
    por_setor: dict[int, tuple[tuple[int, float], dict]] = {}
    for p in produtos:
        if p["autor"] not in autores:
            continue
        e = p["exptime_s"]
        chave = (autores.index(p["autor"]), abs(e - 120.0) + (1e4 if e < 100 else 0))
        if p["setor"] not in por_setor or chave < por_setor[p["setor"]][0]:
            por_setor[p["setor"]] = (chave, p)
    return [por_setor[s][1] for s in sorted(por_setor)[:max_setores]]


def baixar_produtos(tic: int, produtos: list[dict], cfg: Config) -> list[ArquivoLC]:
    """Baixa direto pelo endereço já conhecido (sem nova busca), com cache e SHA-256."""
    import lightkurve as lk
    from astroquery.mast import Observations

    alvo = f"TIC {tic}"
    escolhidos = _escolher(produtos, cfg.varredura.autores, cfg.varredura.max_setores)
    if not escolhidos:
        raise SemDados(f"Nenhuma curva de luz de {cfg.varredura.autores} para '{alvo}'")
    repo = Repositorio(cfg)
    pasta = repo.dir_mast / "direto"
    pasta.mkdir(parents=True, exist_ok=True)
    resultado: list[ArquivoLC] = []
    for p in escolhidos:
        destino = pasta / p["data_url"].rsplit("/", 1)[-1]
        if not destino.exists():
            parcial = destino.with_suffix(".parcial")

            def obter():
                status, msg, _ = Observations.download_file(p["data_url"], local_path=str(parcial))
                if status != "COMPLETE":
                    raise ErroAquisicao(f"download incompleto ({status}): {msg}")

            _com_retentativas(obter, f"download '{alvo}' setor {p['setor']}")
            parcial.replace(destino)       # só vira arquivo válido quando o download termina
        lc = lk.read(str(destino), quality_bitmask="none")
        arq = ArquivoLC(alvo=alvo, caminho=str(destino), setor=p["setor"], autor=p["autor"], exptime_s=p["exptime_s"],
                        nome_produto=destino.name, sha256=sha256_arquivo(destino),
                        baixado_em=datetime.now(timezone.utc).isoformat(), metadados=extrair_metadados(lc))
        log.info(f"{alvo}: setor {p['setor']} disponível em {destino.name}", extra={"dados": arq.como_dict()})
        resultado.append(arq)
    repo.registrar(resultado)
    return resultado


def baixar_tic(tic: int, cfg: Config) -> list[ArquivoLC]:
    """Caminho antigo (uma busca por estrela): usado para alvos sem produtos registrados."""
    import lightkurve as lk

    alvo = f"TIC {tic}"
    sr = _com_retentativas(lambda: lk.search_lightcurve(alvo, author=list(cfg.varredura.autores)),
                           f"busca MAST '{alvo}'")
    indices = selecionar_produtos(sr.table, tic, cfg.varredura.autores, cfg.varredura.max_setores) if len(sr) else []
    if not indices:
        raise SemDados(f"Nenhuma curva de luz de {cfg.varredura.autores} para '{alvo}'")
    return _baixar_linhas(alvo, sr, indices, cfg)


def baixar(alvo: str, cfg: Config, setores: list[int] | None = None) -> list[ArquivoLC]:
    """Baixa (ou reutiliza do cache) as curvas de luz do alvo e registra proveniência."""
    sr = buscar(alvo, cfg)
    if len(sr) == 0:
        raise SemDados(f"Nenhuma curva de luz {cfg.dados.autor_preferido} de {cfg.dados.cadencia_s} s para '{alvo}'")
    indices = list(range(len(sr)))
    if setores:
        indices = [i for i in indices if int(sr.table["sequence_number"][i]) in setores]
        if not indices:
            raise SemDados(f"'{alvo}' não tem dados nos setores {setores}")
    return _baixar_linhas(alvo, sr, indices, cfg)


def _baixar_linhas(alvo: str, sr, indices: list[int], cfg: Config) -> list[ArquivoLC]:
    repo = Repositorio(cfg)
    repo.dir_mast.mkdir(parents=True, exist_ok=True)
    resultado: list[ArquivoLC] = []
    for i in indices:
        linha = sr[i]
        setor = int(linha.table["sequence_number"][0])
        lc = _com_retentativas(
            lambda: linha.download(download_dir=str(repo.dir_mast), quality_bitmask="none"),
            f"download '{alvo}' setor {setor}")
        if lc is None:
            raise ErroAquisicao(f"download de '{alvo}' setor {setor} retornou vazio")
        caminho = Path(lc.meta["FILENAME"])
        arq = ArquivoLC(alvo=alvo, caminho=str(caminho), setor=setor,
                        autor=str(linha.table["author"][0]), exptime_s=float(linha.table["exptime"][0]),
                        nome_produto=caminho.name, sha256=sha256_arquivo(caminho),
                        baixado_em=datetime.now(timezone.utc).isoformat(),
                        metadados=extrair_metadados(lc))
        log.info(f"{alvo}: setor {setor} disponível em {caminho.name}", extra={"dados": arq.como_dict()})
        resultado.append(arq)
    repo.registrar(resultado)
    return resultado


def ler_lc(arquivo: ArquivoLC):
    """Lê o FITS original sem aplicar máscara de qualidade (aplicada em clean.py)."""
    import lightkurve as lk

    return lk.read(arquivo.caminho, quality_bitmask="none")
