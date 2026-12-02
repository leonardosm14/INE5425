# Registro de decisões e desvios (log do projeto)

Formato: data — decisão — motivo — consequência.

- 2026-12-02 — **Tema inicial (acelerador HDT em hardware)** abandonado a pedido do usuário (querer algo mais geral e simples sobre light fields). Passou-se a *aquisição de light fields por gantry*. Motivo: generalidade/simplicidade. (D1)
- 2026-12-02 — Paradigma **híbrido (EDO + EFSM)** no Ptolemy II (Continuous + ModalModel), mesmo padrão CPS do MS2. (D2)
- 2026-12-02 — **Eixo único equivalente**: planta linear e simétrica ⇒ só o comprimento do movimento importa. (D3)
- 2026-12-02 — **Referência independente em Python** (discretização exata por expm) para verificação e varreduras densas. (D4)
- 2026-12-02 — Verificação V1 revelou divergência de **uma amostra** entre Ptolemy e Python: comparações de tempo em ponto flutuante (`t-tent >= Texp`). Correção: folga de 1e-9 s em ambos e `t = n*Ts` no Python. Após isso: tempos idênticos, erro relativo de `emax` ~1e-7. (D5)
- 2026-12-02 — **Validação do estimador de disparidade** (deslocamentos sintéticos conhecidos) mostrou viés de ~50 % abaixo de 0,25 px. Adotada curva de calibração. (D6)
- 2026-12-02 — Ganhos iniciais (Kp=20000, Kd=300) eram quase instáveis com Ts=5 ms (T mudava 21 % de Ts=1 para 5 ms; instável a partir de 7,5 ms). Nominais: Kp=5000, Kd=80 (suave) e Kp=10000, Kd=100 (agressivo), Ts=5 ms. (D7)
- 2026-12-02 — Ruído de perturbação reduzido de 0,2 N para 0,08 N: com 0,2 N o piso de vibração (~0,24 mm) ficava acima do limiar do sensor (0,5×tolerância = 0,21 mm). (D8)
- 2026-12-02 — Perturbação lida de arquivo (mesma sequência nos dois simuladores) ⇒ comparação exata mesmo com ruído. (D9)
- 2026-12-02 — Solver Ptolemy: ExplicitRK45, errorTolerance 1e-6 (RK23 com 1e-9 era 5–10× mais lento sem ganho de exatidão visível). JVM limitada a 1 CPU/serial GC por execução para permitir paralelismo.
- 2026-12-02 — Ptolemy exige caminho **sem espaços**: execuções temporárias fora da pasta "Projeto Final".
