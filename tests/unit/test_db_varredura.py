"""Fase 2: banco, fila com retomada, seleção de produtos e regras de status (sem rede)."""

from __future__ import annotations

from types import SimpleNamespace

from argos.crossmatch import ResultadoCruzamento, comparar_periodo
from argos.db import Banco
from argos.download import selecionar_produtos
from argos.varredura import decidir_status


def _alvo(tic, tmag):
    return {"tic": tic, "ra": 10.0, "dec": -5.0, "tmag": tmag, "teff": 6000.0, "logg": 4.3,
            "pmra": 1.0, "pmdec": 2.0, "gaia_dr3": None}


def test_fila_ordem_retomada_e_historico(tmp_path):
    b = Banco(tmp_path / "a.db")
    rid, nova = b.registrar_regiao(10.0, -5.0, 0.1, "manual")
    assert nova and b.registrar_regiao(10.0, -5.0, 0.1, "manual") == (rid, False)
    assert b.adicionar_alvos([_alvo(1, 11.0), _alvo(2, 9.0)], rid) == 2
    assert b.adicionar_alvos([_alvo(2, 9.0)], rid) == 0          # não duplica
    assert b.proximo_pendente(2) == 2                              # mais brilhante primeiro
    b.marcar(2, "processando")
    assert b.recuperar_interrompidos() == 1                        # simula queda no meio
    assert b.proximo_pendente(2) == 2
    b.marcar(2, "erro", "falha", conta_tentativa=True)
    assert b.proximo_pendente(2) == 1                              # pendentes antes de erros
    b.marcar(1, "concluido")
    assert b.proximo_pendente(2) == 2                              # erro é retentado...
    b.marcar(2, "erro", "falha", conta_tentativa=True)
    assert b.proximo_pendente(2) is None                           # ...até o limite

    resumo = dict(versao_argos="0", hash_config="h", setores="1", autor_dados="SPOC", metodo="ls",
                  status="sem_deteccao", justificativa="x", periodo_d=None, sigma_periodo_d=None, amplitude=None,
                  snr=None, fap=None, n_frequencias=0, crowdsap=None, pasta_relatorio=None)
    b.gravar_analise(1, resumo, {}, [], [])
    b.gravar_analise(1, {**resumo, "status": "candidata_nova", "periodo_d": 1.5}, {},
                     [{"serie": "S1", "codigo": "c", "nivel": "alto", "descricao": "d", "valores": {}}],
                     [{"catalogo": "B/vsx/vsx", "consultado_em": "t", "sucesso": True, "n_registros": 0}])
    assert b.con.execute("SELECT COUNT(*) FROM analises WHERE tic=1").fetchone()[0] == 2   # histórico preservado
    assert b.contagem_status() == {"candidata_nova": 1}                                   # estado = mais recente


def test_selecionar_produtos_prefere_spoc_120s_e_ignora_vizinhas():
    t = {"target_name": ["5", "5", "5", "5", "99", "5"],
         "author": ["TESS-SPOC", "SPOC", "SPOC", "QLP", "SPOC", "TESS-SPOC"],
         "exptime": [600.0, 120.0, 20.0, 600.0, 120.0, 1800.0],
         "sequence_number": [3, 3, 3, 3, 4, 1]}
    idx = selecionar_produtos(_Tabela(t), 5, ("SPOC", "TESS-SPOC"), 2)
    assert idx == [5, 1]            # setor 1 (TESS-SPOC), setor 3 (SPOC 120 s); vizinha TIC 99 e QLP fora


def test_registro_de_progresso_de_processo_morto_nao_bloqueia(tmp_path):
    """Regressão de 2026-12-07: um processo morto num reinício deixou o progresso gravado e o
    painel recusou-se a iniciar a varredura. O critério agora é o processo estar vivo."""
    import os
    import subprocess
    import sys

    from argos.db import processo_vivo

    assert processo_vivo(os.getpid()) is True
    p = subprocess.Popen([sys.executable, "-c", "pass"])
    p.wait()
    assert processo_vivo(p.pid) is False
    assert processo_vivo(None) is False
    b = Banco(tmp_path / "v.db")
    b.progresso(123, 2, "teste")
    r = b.con.execute("SELECT pid, pid_criado FROM progresso").fetchone()
    assert r["pid"] == os.getpid()
    # PID reaproveitado (caso real: o número de um processo morto foi dado a um serviço do
    # Windows): mesmo PID vivo, mas outro instante de criação, não é o mesmo processo.
    from argos.db import criacao_processo

    assert r["pid_criado"] == criacao_processo(os.getpid()) and r["pid_criado"] is not None
    assert processo_vivo(os.getpid(), r["pid_criado"]) is True
    assert processo_vivo(os.getpid(), r["pid_criado"] + 12345) is False


def test_produtos_por_campo_e_sem_dados_sem_custo(tmp_path):
    """Consulta única por campo: estrelas sem produto saem da fila; as demais guardam o endereço do arquivo."""
    from argos.download import _escolher

    b = Banco(tmp_path / "p.db")
    rid, _ = b.registrar_regiao(1.0, 2.0, 0.4, "autonomo")
    b.adicionar_alvos([_alvo(1, 9.0), _alvo(2, 10.0), _alvo(3, 11.0)], rid)
    b.gravar_produtos({2: [{"setor": 5, "autor": "TESS-SPOC", "exptime_s": 1800.0, "data_url": "mast:a_lc.fits"},
                           {"setor": 5, "autor": "SPOC", "exptime_s": 20.0, "data_url": "mast:b_fast-lc.fits"},
                           {"setor": 5, "autor": "SPOC", "exptime_s": 120.0, "data_url": "mast:c_lc.fits"},
                           {"setor": 9, "autor": "TESS-SPOC", "exptime_s": 600.0, "data_url": "mast:d_lc.fits"},
                           {"setor": 31, "autor": "TESS-SPOC", "exptime_s": 600.0, "data_url": "mast:e_lc.fits"}]})
    b.marcar_sem_dados([1, 3], "sem curva")
    assert b.resumo_fila() == {"pendente": 1, "sem_dados": 2}
    assert b.proximo_pendente(2) == 2 and b.produtos(1) == []
    escolhidos = _escolher(b.produtos(2), ("SPOC", "TESS-SPOC"), 2)
    assert [p["data_url"] for p in escolhidos] == ["mast:c_lc.fits", "mast:d_lc.fits"]   # SPOC 120 s; depois setor 9


class _Tabela(dict):
    def __len__(self):
        return len(self["author"])


def _setor(n, p=1.0):
    return SimpleNamespace(setores=[n], periodo_adotado=p)


def _res(status, setores=((1, 1.0), (2, 1.0))):
    return SimpleNamespace(status=status, justificativa="j", final=SimpleNamespace(periodo_adotado=1.0),
                           por_setor=[_setor(n, p) for n, p in setores])


VIZ_OK = {"avaliado": True, "capazes": 0, "amplitude_pico_a_pico": 0.01}


def _cruz(completo=True, alvo=(), viz=()):
    return ResultadoCruzamento(completo=completo, servidor="s" if completo else None, consultas=[{}] * 6,
                               registros_alvo=list(alvo), registros_vizinhos=list(viz), erro=None if completo else "404")


REG = {"catalogo": "B/vsx/vsx", "nome": "X", "tipo": "EA", "periodo_d": 2.0, "sep_arcsec": 1.0}


def test_regras_de_status():
    assert decidir_status(_res("sem_deteccao"), None)[0] == "sem_deteccao"
    s, j = decidir_status(_res("em_validacao"), _cruz(alvo=[REG]))
    assert s == "conhecida" and "metade" in j
    # falha de consulta NUNCA vira candidata nova
    assert decidir_status(_res("em_validacao"), _cruz(completo=False))[0] == "duvidosa"
    assert decidir_status(_res("em_validacao"), _cruz(viz=[{**REG, "sep_arcsec": 30.0}]))[0] == "contaminada"
    assert decidir_status(_res("duvidosa"), _cruz())[0] == "duvidosa"
    assert decidir_status(_res("artefato"), _cruz())[0] == "artefato"
    assert decidir_status(_res("em_validacao"), _cruz(), viz=VIZ_OK)[0] == "candidata_nova"
    # conhecida prevalece mesmo com suspeita (ex.: CROWDSAP errado da RR Lyr)
    assert decidir_status(_res("duvidosa"), _cruz(alvo=[REG]))[0] == "conhecida"


def test_comparar_periodo():
    assert comparar_periodo(0.6342, 1.2684) == "metade"
    assert comparar_periodo(1.2684, 1.26839) == "igual"
    assert comparar_periodo(3.0, 1.0) == "diferente"
    assert comparar_periodo(1.0, None) is None


def _conf(*testes):
    from argos.confirmacao import ResultadoConfirmacao, TesteFonte
    return ResultadoConfirmacao(testes=[TesteFonte(fonte=f, veredicto=v, motivo="m", relacao=r) for f, v, r in testes],
                                gaia_dr4=None)


def test_regra_setor_unico_no_maximo_duvidosa():
    s, j = decidir_status(_res("em_validacao", setores=[(5, 1.0)]), _cruz(), viz=VIZ_OK)
    assert s == "duvidosa" and "setor" in j
    # vários setores, sinal em um só: também duvidosa
    assert decidir_status(_res("em_validacao", setores=[(5, 1.0), (6, None)]), _cruz(), viz=VIZ_OK)[0] == "duvidosa"
    # nem confirmação em f salva um sinal de setor único
    conf = _conf(("ZTF", "confirmado", "f"))
    assert decidir_status(_res("em_validacao", setores=[(5, 1.0)]), _cruz(), conf, VIZ_OK)[0] == "duvidosa"


def test_regra_vizinhas_capazes_contaminada():
    viz = {"avaliado": True, "capazes": 3, "amplitude_pico_a_pico": 0.01}
    s, j = decidir_status(_res("em_validacao"), _cruz(), viz=viz)
    assert s == "contaminada" and "3 vizinha" in j
    # contaminada prevalece sobre setor único
    assert decidir_status(_res("em_validacao", setores=[(5, 1.0)]), _cruz(), viz=viz)[0] == "contaminada"
    # vizinhança não avaliada (falha, alvo sem Gaia, sem amplitude ou ausente) nunca vira candidata
    for v in ({"avaliado": False, "motivo": "falhou"}, {"avaliado": True, "capazes": 0, "amplitude_pico_a_pico": None},
              None):
        assert decidir_status(_res("em_validacao"), _cruz(), viz=v)[0] == "duvidosa"


def test_regra_confirmacao_so_no_mesmo_f():
    from argos.varredura import veredicto_em_f
    assert veredicto_em_f(_conf(("Gaia DR4 (G)", "confirmado", "f/2"))) == "inconclusivo"
    assert veredicto_em_f(_conf(("Gaia DR4 (G)", "confirmado", "2f"), ("ZTF", "nao_confirmado", "f"))) == "nao_confirmado"
    assert veredicto_em_f(_conf(("Gaia DR4 (G)", "confirmado", "f/2"), ("ZTF", "confirmado", "f"))) == "confirmado"
    assert veredicto_em_f(None) is None
    s, j = decidir_status(_res("em_validacao"), _cruz(), _conf(("Gaia DR4 (G)", "confirmado", "f/2")), VIZ_OK)
    assert s == "candidata_nova" and "CONFIRMADO" not in j and "f/2 ou 2f não conta" in j


def test_regra_gaia_dr4_com_classe_ou_periodo_ja_e_conhecida():
    """Classe ou período nas tabelas vari_* do Gaia DR4 = já catalogada, mesmo com indicador POSSIBLE."""
    from argos.confirmacao import ResultadoConfirmacao
    dr4 = {"source_id": 123, "phot_variable_flag": "POSSIBLE",
           "variabilidade": {"catalogada": True, "classe": "ECL", "prob_classe": 0.9,
                             "periodos": [{"origem": "binária eclipsante", "periodo_d": 2.0}]}}
    s, j = decidir_status(_res("em_validacao"), _cruz(), ResultadoConfirmacao(testes=[], gaia_dr4=dr4), VIZ_OK)
    assert s == "conhecida" and "ECL" in j and "metade" in j
    dr4["variabilidade"] = {"catalogada": False, "classe": None, "periodos": []}
    assert decidir_status(_res("em_validacao"), _cruz(), ResultadoConfirmacao(testes=[], gaia_dr4=dr4), VIZ_OK)[0] == "candidata_nova"


def test_regra_minimo_de_tres_ciclos_por_setor():
    def res(p, base):
        return SimpleNamespace(status="em_validacao", justificativa="j", final=SimpleNamespace(periodo_adotado=p),
                               por_setor=[SimpleNamespace(setores=[n], periodo_adotado=p, baseline_d=base) for n in (1, 2)])
    s, j = decidir_status(res(10.0, 25.0), _cruz(), viz=VIZ_OK)
    assert s == "duvidosa" and "2.5 ciclos" in j
    assert decidir_status(res(4.0, 25.0), _cruz(), viz=VIZ_OK)[0] == "candidata_nova"
