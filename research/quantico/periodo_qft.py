"""Busca de período por transformada de Fourier QUÂNTICA numa curva de luz real do TESS.

O que é
-------
Um experimento de demonstração, não um método melhor. As 2^n amostras da curva (média removida,
norma 1) viram as amplitudes de um registrador de n qubits; aplica-se a transformada de Fourier
quântica (QFT) e mede-se. A probabilidade de medir o inteiro k é exatamente a potência do
espectro de Fourier clássico em k: quem aparece mais vezes nas medidas é a frequência do sinal.

O que NÃO é (dito com todas as letras, porque é o ponto do experimento)
---------------------------------------------------------------------
- Não há vantagem quântica aqui. Preparar as 2^n amplitudes custa um número de portas da ordem
  de 2^n, o mesmo trabalho de ler os dados; a QFT em si é barata, mas a saída são AMOSTRAS do
  espectro, e para achar o pico com confiança é preciso repetir o circuito muitas vezes. A FFT
  clássica dá o espectro inteiro, exato, em microssegundos.
- A curva tem de ser reduzida de ~17 mil pontos para 32 a 128. A resolução em frequência cai
  junto: o período sai com erro de vários por cento, contra partes por milhão do ARGOS.
- Em máquina real o ruído das portas borra o resultado, e mais qubits pioram (circuito mais fundo).

Três execuções por série: (1) simulador ideal, (2) simulador com ruído de portas (despolarizante,
taxas declaradas), (3) opcional, uma máquina da IBM (`--ibm`), que exige conta do usuário já
gravada no computador com QiskitRuntimeService.save_account — este script não lê nem pede chave.

Roda no ambiente separado C:\\argos_quantico_venv (qiskit, qiskit-aer, qiskit-ibm-runtime).
Uso: python research/quantico/periodo_qft.py serie.json [--tiros 4000] [--ibm] [--saida resultado.json]
"""
from __future__ import annotations

import argparse
import json

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import QFTGate
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

ERRO_1Q, ERRO_2Q = 3e-4, 8e-3      # taxas de erro por porta do simulador ruidoso (ordem de grandeza de máquinas atuais)
PORTAS_BASE = ["rz", "sx", "x", "cx"]


def circuito(amplitudes: np.ndarray) -> QuantumCircuit:
    n = int(np.log2(amplitudes.size))
    qc = QuantumCircuit(n)
    qc.prepare_state(amplitudes, range(n))
    qc.append(QFTGate(n), range(n))
    qc.measure_all()
    return qc


def contagens_para_prob(contagens: dict, n_estados: int) -> np.ndarray:
    p = np.zeros(n_estados)
    total = sum(contagens.values())
    for k, c in contagens.items():
        p[int(k.replace(" ", ""), 2)] = c / total
    return p


def pico(prob: np.ndarray, duracao_d: float) -> dict:
    """Frequência mais medida. k e N−k são o mesmo sinal real (espectro simétrico): somam-se."""
    n = prob.size
    dobrado = np.array([prob[k] + prob[n - k] for k in range(1, n // 2)])
    k = int(np.argmax(dobrado)) + 1
    return {"k": k, "probabilidade": float(dobrado[k - 1]), "periodo_d": duracao_d / k,
            "periodo_min_d": duracao_d / (k + 0.5), "periodo_max_d": duracao_d / (k - 0.5)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("serie")
    ap.add_argument("--tiros", type=int, default=4000)
    ap.add_argument("--ibm", action="store_true", help="roda também numa máquina da IBM (conta já gravada pelo usuário)")
    ap.add_argument("--saida")
    a = ap.parse_args()
    s = json.load(open(a.serie, encoding="utf-8"))
    y = np.asarray(s["fluxo"], float)
    amp = y - y.mean()
    amp = amp / np.linalg.norm(amp)
    n_est, dur = amp.size, s["duracao_d"]

    classico = np.abs(np.fft.fft(amp) / np.sqrt(n_est)) ** 2          # o que a QFT ideal mede, calculado classicamente
    qc = circuito(amp)
    ideal = AerSimulator()
    t_ideal = transpile(qc, ideal, basis_gates=PORTAS_BASE, optimization_level=1, seed_transpiler=7)
    ops = t_ideal.count_ops()
    custo = {"qubits": qc.num_qubits, "profundidade": t_ideal.depth(), "portas_2q": int(ops.get("cx", 0)),
             "portas_1q": int(sum(v for k, v in ops.items() if k in ("rz", "sx", "x")))}

    p_ideal = contagens_para_prob(ideal.run(t_ideal, shots=a.tiros, seed_simulator=11).result().get_counts(), n_est)
    ruido = NoiseModel()
    ruido.add_all_qubit_quantum_error(depolarizing_error(ERRO_1Q, 1), ["sx", "x"])
    ruido.add_all_qubit_quantum_error(depolarizing_error(ERRO_2Q, 2), ["cx"])
    sim_r = AerSimulator(noise_model=ruido)
    p_ruido = contagens_para_prob(sim_r.run(t_ideal, shots=a.tiros, seed_simulator=11).result().get_counts(), n_est)

    res = {"serie": {k: s[k] for k in s if k != "fluxo"}, "tiros": a.tiros, "custo_do_circuito": custo,
           "erro_simulado_por_porta": {"1 qubit": ERRO_1Q, "2 qubits": ERRO_2Q},
           "classico_fft": pico(classico, dur), "simulador_ideal": pico(p_ideal, dur), "simulador_com_ruido": pico(p_ruido, dur),
           "distancia_ao_classico": {"ideal": float(0.5 * np.abs(p_ideal - classico).sum()),
                                     "com_ruido": float(0.5 * np.abs(p_ruido - classico).sum())}}

    if a.ibm:
        from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

        servico = QiskitRuntimeService()                      # usa a conta que o usuário gravou; sem ela, falha aqui
        maquina = servico.least_busy(operational=True, simulator=False, min_num_qubits=qc.num_qubits)
        t_ibm = transpile(qc, maquina, optimization_level=3, seed_transpiler=7)
        job = SamplerV2(mode=maquina).run([t_ibm], shots=a.tiros)
        print(f"Enviado à máquina {maquina.name} (job {job.job_id()}); aguardando a fila…", flush=True)
        cont = job.result()[0].data.meas.get_counts()
        p_ibm = contagens_para_prob(cont, n_est)
        ops_i = t_ibm.count_ops()
        res["ibm"] = {"maquina": maquina.name, "job": job.job_id(), "profundidade": t_ibm.depth(),
                      "portas_2q": int(sum(v for k, v in ops_i.items() if k in ("cx", "ecr", "cz"))),
                      **pico(p_ibm, dur), "distancia_ao_classico": float(0.5 * np.abs(p_ibm - classico).sum())}

    p_argos = s["periodo_argos_d"]
    print(f"TIC {s['tic']}: {n_est} amostras em {qc.num_qubits} qubits; circuito com {custo['portas_2q']} portas de 2 qubits, "
          f"profundidade {custo['profundidade']}")
    print(f"  ARGOS (curva inteira, {s['n_pontos_originais']} pontos): P = {p_argos:.6f} d")
    for nome in ("classico_fft", "simulador_ideal", "simulador_com_ruido", "ibm"):
        if nome in res:
            r = res[nome]
            print(f"  {nome:20s}: k = {r['k']:3d}  P = {r['periodo_d']:.5f} d  (de {r['periodo_min_d']:.5f} a {r['periodo_max_d']:.5f})  "
                  f"prob. do pico {r['probabilidade']:.3f}  desvio de {100 * (r['periodo_d'] / p_argos - 1):+.1f}% do ARGOS")
    print(f"  distância total ao espectro clássico: ideal {res['distancia_ao_classico']['ideal']:.3f}, "
          f"com ruído {res['distancia_ao_classico']['com_ruido']:.3f} (0 = idêntico, 1 = nada a ver)")
    if a.saida:
        json.dump(res, open(a.saida, "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
