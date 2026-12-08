# Experimento quântico: busca de período por transformada de Fourier quântica

Feito em 2026-12-08 com Qiskit 2.6.3 e o simulador qiskit-aer 0.18.4. **Não rodou em computador
quântico real**: isso depende de uma conta na IBM Quantum, que só o dono do projeto pode criar.
O comando para a máquina real está no fim.

## Resumo

A transformada de Fourier quântica acha o mesmo pico que a transformada clássica, como a teoria
prevê, mas não traz vantagem nenhuma para o ARGOS: a curva tem de ser encolhida de 17.293 pontos
para 32 a 128, o período sai com erro de 3% (o ARGOS, na curva inteira, erra partes por milhão)
e o ruído das portas piora o resultado quanto mais qubits se usa.

## O que foi feito

Estrela: AE UMa (TIC 357132618), pulsante com P = 0,086016 d medido pelo ARGOS no setor 21.

1. `research/quantico/preparar_serie.py` pega o primeiro trecho contínuo de 0,75 dia da curva
   real e tira a média em 2^n caixas de tempo. A duração foi fixada antes, sem olhar o período.
2. `research/quantico/periodo_qft.py` põe as 2^n amostras (média removida, norma 1) como
   amplitudes de n qubits, aplica a transformada de Fourier quântica e mede 4.000 vezes. O valor
   mais medido é a frequência do sinal.
3. Três comparações: transformada clássica nas mesmas amostras; simulador ideal; simulador com
   ruído de portas (erro de 0,03% por porta de 1 qubit e 0,8% por porta de 2 qubits, ordem de
   grandeza das máquinas atuais).

## Resultado

Em todos os casos o pico caiu na mesma caixa de frequência (k = 9): P = 0,0833 d, com a caixa
indo de 0,0790 a 0,0882 d. O valor do ARGOS (0,0860 d) está dentro dela; o centro da caixa fica
3,1% abaixo.

| Qubits | Amostras | Portas de 2 qubits | Profundidade | Chance de medir o pico: ideal | com ruído | Distância ao espectro clássico, com ruído |
|---|---|---|---|---|---|---|
| 5 | 32 | 52 | 122 | 60% | 46% | 0,17 |
| 6 | 64 | 96 | 233 | 58% | 32% | 0,32 |
| 7 | 128 | 171 | 487 | 57% | 20% | 0,50 |

"Distância" é a distância de variação total entre o que se mede e o espectro clássico: 0 é
idêntico, 1 é sem relação. No simulador ideal ela fica entre 0,02 e 0,03, que é só o ruído de
contar 4.000 medidas.

## Por que não há vantagem

- **Carregar os dados custa tanto quanto lê-los.** Preparar 2^n amplitudes exige da ordem de 2^n
  portas: o circuito de 7 qubits tem 171 portas de 2 qubits, quase todas só para carregar a curva.
- **A saída são amostras, não o espectro.** Para achar o pico é preciso repetir o circuito
  milhares de vezes. A transformada clássica entrega o espectro inteiro, exato, de uma vez.
- **Mais qubits, mais ruído.** Dobrar as amostras não melhorou a resolução em frequência (ela
  depende da duração do trecho, não do número de amostras) e fez a chance de medir o pico cair de
  46% para 20%.
- **A resolução é a do trecho curto.** Com 0,75 dia de dados a caixa de frequência tem 11% de
  largura. O ARGOS usa os 27 dias do setor.

## Um erro que cometi e corrigi

Na primeira versão escolhi o trecho como exatamente 8 ciclos do período já conhecido. O pico caía
exatamente numa caixa e o período saía com "0,0% de desvio". Era circular: usei a resposta para
montar a pergunta. A versão atual fixa a duração às cegas, e o desvio honesto é de 3,1%.

## Para rodar numa máquina real da IBM

Depende de três passos que só o dono da conta pode dar:

1. Criar a conta gratuita em quantum.cloud.ibm.com e gerar uma chave de API.
2. Gravar a chave no próprio computador, sem passá-la a ninguém:
   `C:\argos_quantico_venv\Scripts\python.exe -c "from qiskit_ibm_runtime import QiskitRuntimeService; QiskitRuntimeService.save_account(token=input('chave: '))"`
3. Rodar: `C:\argos_quantico_venv\Scripts\python.exe research\quantico\periodo_qft.py serie.json --ibm`

O caminho `--ibm` foi escrito mas **nunca executado**: pode precisar de ajuste na primeira vez.
A expectativa, pelos números do simulador com ruído, é que 5 qubits ainda mostrem o pico e 7 não.
