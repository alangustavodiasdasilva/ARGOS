"""Configuração centralizada do ARGOS.

Todo parâmetro científico vive aqui (com justificativa) e pode ser sobrescrito
pelo arquivo TOML. Nenhum módulo deve conter "números mágicos" científicos.

O hash da configuração (`Config.hash()`) é gravado em cada manifesto, permitindo
saber exatamente com quais parâmetros um resultado foi produzido.
"""

from __future__ import annotations

import hashlib
import json
import os
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

RAIZ_PROJETO = Path(__file__).resolve().parent.parent
ARQUIVO_PADRAO = RAIZ_PROJETO / "config" / "argos.toml"


@dataclass(frozen=True)
class ConfigDados:
    # Fora do OneDrive: sincronizar GB de FITS no OneDrive degrada o sistema e
    # pode corromper arquivos abertos (ver docs/FASE0, correção #10).
    diretorio: str = "C:/argos_data"
    # SPOC = pipeline oficial do Ames (Jenkins et al. 2016); produtos mais bem
    # caracterizados para validar o pipeline na Fase 1.
    autor_preferido: str = "SPOC"
    # 120 s: cadência disponível desde o Setor 1 para alvos selecionados.
    cadencia_s: int = 120
    # 'default' do Lightkurve remove cadências com problemas sérios (ex.: momentum
    # dumps, desapontamento) sem ser tão agressivo quanto 'hard'.
    quality_bitmask: str = "default"


@dataclass(frozen=True)
class ConfigLimpeza:
    # Corte apenas de outliers positivos muito extremos (raios cósmicos, artefatos).
    # 5σ robusto (MAD) é conservador: em ~20 mil pontos gaussianos, esperamos
    # ~0,006 pontos acima de 5σ por acaso.
    outlier_sigma_superior: float = 5.0
    # 0 desativa o corte inferior: eclipses e trânsitos são quedas de fluxo reais
    # e um sigma-clipping simétrico os apagaria.
    outlier_sigma_inferior: float = 0.0
    # Desligado por padrão: qualquer filtro passa-alta atenua sinais de período
    # comparável à janela (ver Fase 0, correção #6).
    detrending: bool = False
    janela_detrending_d: float = 3.0
    # A janela de detrending deve ser >= este fator × maior período de interesse.
    fator_janela_periodo: float = 3.0


@dataclass(frozen=True)
class ConfigDeteccao:
    # Sobreamostragem da grade de frequências em relação ao elemento de Rayleigh
    # 1/T. VanderPlas (2018, §7.1) recomenda 5–10 para não "pular" picos.
    sobreamostragem: int = 10
    # f_min = fator/T: exige pelo menos ~2 ciclos dentro da série para que um
    # período seja minimamente definido.
    fator_freq_minima: float = 2.0
    # Teto de busca (ciclos/dia). 50 c/d ≈ período de 29 min: cobre δ Scuti típicas
    # e fica abaixo da frequência de Nyquist da cadência de 120 s (360 c/d).
    freq_maxima_cd: float = 50.0
    # S/N no espectro de amplitude. Breger et al. (1993) usam 4; para TESS,
    # Baran & Koen (2021) argumentam por limiares mais altos. Usamos 5.
    snr_limiar: float = 5.0
    # FAP analítica (Baluev 2008) — assume ruído branco; usada só como uma das
    # métricas, nunca isoladamente.
    fap_limiar: float = 1e-3
    # Largura (c/d) da janela em torno do pico usada para estimar o ruído local.
    janela_ruido_cd: float = 1.0
    # Teto do pré-branqueamento. Fase 1b: 10 → 20, porque pulsantes multiperiódicas
    # (δ Scuti de alta amplitude) têm dezenas de frequências significativas e o
    # 2º modo pode ser mais fraco que vários harmônicos do 1º.
    max_frequencias: int = 20
    # Uma frequência é harmônica de f1 se |f - k·f1| < tolerância × (1/T).
    tolerancia_harmonico_rayleigh: float = 0.5
    # --- Reamostragem (Fase 1b). Desligada por padrão (custa minutos por série);
    # ligar para candidatas e referências: `argos analisar --bootstrap`.
    bootstrap: bool = False
    n_bootstrap: int = 200
    # Bloco mínimo de 0,5 d: maior que as escalas típicas de ruído correlacionado
    # de curto prazo (granulação, jitter de apontamento: minutos a horas).
    bloco_min_bootstrap_d: float = 0.5
    fator_bloco_bootstrap: float = 3.0
    # 1000 surrogates permitem afirmar FAP < 1e-3 quando nenhum excede o pico.
    n_surrogates: int = 1000
    semente: int = 20261207


@dataclass(frozen=True)
class ConfigBLS:
    periodo_min_d: float = 0.3
    periodo_max_d: float = 10.0
    # Durações de trânsito testadas (horas); trânsitos de Júpiteres quentes
    # duram tipicamente 1–4 h.
    duracoes_h: tuple[float, ...] = (1.0, 1.5, 2.0, 3.0, 4.0, 6.0)


@dataclass(frozen=True)
class ConfigVetting:
    # Período orbital do TESS (~13,7 d) e sua metade: escalas típicas de
    # sistemáticas (luz espalhada, aquecimento, downlink).
    periodos_instrumentais_d: tuple[float, ...] = (13.7, 6.85)
    tolerancia_instrumental_relativa: float = 0.05
    # Diferença par/ímpar de profundidade acima deste valor (em σ) indica que o
    # período verdadeiro é o dobro (binária com eclipses distintos).
    limiar_par_impar_sigma: float = 3.0
    # Se amplitude_SAP / amplitude_PDCSAP fugir de [r, 1/r], o PDC pode ter criado
    # ou suprimido o sinal.
    razao_sap_pdc_suspeita: float = 0.5
    # CROWDSAP < 0,8: >20% do fluxo da abertura atribuído a outras fontes.
    # < 0,5: a maior parte do fluxo NÃO seria do alvo — atribuição do sinal suspeita.
    limiar_crowdsap_medio: float = 0.8
    limiar_crowdsap_alto: float = 0.5


@dataclass(frozen=True)
class ConfigCatalogos:
    # O endpoint principal do VizieR (CDS) retornou HTTP 404 em 2026-12-07;
    # o espelho do CfA respondeu normalmente. Tentados em ordem.
    servidores_vizier: tuple[str, ...] = ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr")
    # Registro a até 5" (+ movimento próprio) é considerado o próprio alvo:
    # folga para erros de posição de catálogos de solo (ASAS-SN: pixels de 8").
    raio_match_arcsec: float = 5.0
    # 42" = 2 pixels do TESS: raio típico de uma abertura fotométrica. Variáveis
    # conhecidas nessa distância podem ser a origem real do sinal.
    raio_vizinhanca_arcsec: float = 42.0
    tentativas: int = 2
    # Pausa entre requisições: uso educado de serviços públicos.
    intervalo_s: float = 1.0
    # Lista de TOIs: serviço TAP (síncrono) do NASA Exoplanet Archive, tabela `toi`.
    # Verificado em 2026-12-07 (o ExoFOP também respondeu, mas só oferece o CSV inteiro, ~3,8 MB).
    url_tap_exoplanetas: str = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    timeout_toi_s: float = 30.0


@dataclass(frozen=True)
class ConfigConfirmacao:
    # Raio de associação com o Gaia DR4 (somado ao movimento próprio em 17,5 anos).
    raio_gaia_arcsec: float = 3.0
    # |G − Tmag − 0,5| máximo para aceitar a fonte Gaia como o alvo (evita casar com vizinha fraca).
    tolerancia_mag: float = 1.5
    raio_ztf_arcsec: float = 5.0
    dec_min_ztf: float = -28.0
    # Abaixo desta magnitude o ZTF satura: resultado negativo não é conclusivo.
    mag_saturacao_ztf: float = 12.5
    min_pontos: int = 30
    # Meia-largura da janela de teste: fração do elemento de Rayleigh do TESS (1/T).
    fracao_rayleigh_janela: float = 0.1
    pontos_por_janela: int = 400
    n_janelas_controle: int = 600
    freq_controle_min_cd: float = 0.05
    freq_controle_max_cd: float = 20.0
    # Limiar (dividido por 3 testes: f, f/2, 2f) para declarar confirmação. Com 600 janelas de
    # controle, 0,005/3 só é atingido quando NENHUMA janela de controle supera o pico. O valor
    # anterior (0,01) aceitava uma janela de controle acima do pico, e todas as confirmações
    # duvidosas tinham exatamente esse resultado-limite (CM Dra, WASP-18 e TIC 198285961, que foi
    # "confirmada" em 4,45 d e depois em 7,6 d conforme o período de entrada).
    valor_p_confirmacao: float = 0.005
    # S/N esperado mínimo para que a ausência de pico conte como "não confirmado".
    snr_minimo_para_negar: float = 8.0


@dataclass(frozen=True)
class ConfigVarredura:
    # Estrelas mais fracas que isso têm fotometria TESS dominada por ruído e
    # contaminação; 13,5 é o limite das curvas TESS-SPOC de FFI.
    tmag_max: float = 13.5
    # Abaixo de ~6,8 o detector satura.
    tmag_min: float = 7.0
    # Autores aceitos, em ordem de preferência. SPOC = alvos de 2 min;
    # TESS-SPOC = curvas extraídas das imagens completas (FFI) pelo mesmo pipeline.
    autores: tuple[str, ...] = ("SPOC", "TESS-SPOC")
    # Limite de setores por alvo (os mais antigos primeiro): limita tempo e disco.
    max_setores: int = 2
    max_tentativas: int = 2
    # Simulações de ruído exigidas antes do rótulo de candidata: com 300 e nenhuma excedendo
    # o pico observado, a probabilidade de falso alarme fica abaixo de ~0,3%.
    n_surrogates_candidata: int = 300
    # Modo autônomo: raio de cada campo sorteado e pausa entre alvos.
    # 0,4°: dilui o custo fixo por campo (consultas ao TIC e ao MAST, ~1 min) em dezenas de
    # estrelas com dados, em vez de poucas (medição de 2026-12-07: 0,15° rendia ~10 por campo).
    raio_campo_graus: float = 0.4
    # A pausa de 2 s existia para espaçar uma busca ao MAST por estrela; com a consulta única
    # por campo, o que resta por estrela é um download de arquivo.
    pausa_entre_alvos_s: float = 0.5
    semente_campos: int = 20261207


@dataclass(frozen=True)
class Config:
    dados: ConfigDados = field(default_factory=ConfigDados)
    limpeza: ConfigLimpeza = field(default_factory=ConfigLimpeza)
    deteccao: ConfigDeteccao = field(default_factory=ConfigDeteccao)
    bls: ConfigBLS = field(default_factory=ConfigBLS)
    vetting: ConfigVetting = field(default_factory=ConfigVetting)
    catalogos: ConfigCatalogos = field(default_factory=ConfigCatalogos)
    varredura: ConfigVarredura = field(default_factory=ConfigVarredura)
    confirmacao: ConfigConfirmacao = field(default_factory=ConfigConfirmacao)

    @property
    def diretorio_dados(self) -> Path:
        return Path(os.environ.get("ARGOS_DATA_DIR", self.dados.diretorio))

    def como_dict(self) -> dict:
        return asdict(self)

    def hash(self) -> str:
        """SHA-256 curto da configuração (estável entre execuções)."""
        texto = json.dumps(self.como_dict(), sort_keys=True, default=list)
        return hashlib.sha256(texto.encode("utf-8")).hexdigest()[:16]


_SECOES = {
    "dados": ConfigDados,
    "limpeza": ConfigLimpeza,
    "deteccao": ConfigDeteccao,
    "bls": ConfigBLS,
    "vetting": ConfigVetting,
    "catalogos": ConfigCatalogos,
    "varredura": ConfigVarredura,
    "confirmacao": ConfigConfirmacao,
}


def carregar_config(caminho: Path | None = None) -> Config:
    """Carrega a configuração do TOML; ausência de chaves usa os padrões acima.

    Chaves desconhecidas geram erro (evita erro de digitação silencioso).
    """
    caminho = caminho or ARQUIVO_PADRAO
    if not caminho.exists():
        return Config()
    with caminho.open("rb") as f:
        bruto = tomllib.load(f)
    secoes = {}
    for nome, classe in _SECOES.items():
        valores = bruto.get(nome, {})
        validos = set(classe.__dataclass_fields__)
        desconhecidas = set(valores) - validos
        if desconhecidas:
            raise ValueError(f"Chaves desconhecidas em [{nome}]: {sorted(desconhecidas)}")
        valores = {k: tuple(v) if isinstance(v, list) else v for k, v in valores.items()}
        secoes[nome] = classe(**valores)
    extras = set(bruto) - set(_SECOES)
    if extras:
        raise ValueError(f"Seções desconhecidas na configuração: {sorted(extras)}")
    return Config(**secoes)
