# Aquisição de light fields por câmera em estágio robotizado (gantry) — Projeto Final INE5425

Estudo de modelagem e simulação (Ptolemy II, sistema ciberfísico híbrido: planta contínua de duas massas + supervisor EFSM)
sobre o compromisso **tempo total de aquisição × fração de vistas fora de tolerância**, com tolerância derivada de
disparidades medidas em light fields reais (Bikes, Greek). Relatório completo: `docs/relatorio/main.pdf`.

## Estrutura
| Pasta                              | Conteúdo                                                                 |
|------------------------------------|--------------------------------------------------------------------------|
| `docs/relatorio/`                  | relatório técnico-científico (LaTeX)                                     |
| `model/ptolemy/`                   | modelos Ptolemy II (`..._visual.xml` com gráficos; `..._lote_15x15.xml`) |
| `src/`                             | código-fonte Python, numerado na ordem de execução                       |
| `data/raw/`                        | manifesto de proveniência (SHA-1) das vistas usadas                      |
| `data/processed/`                  | disparidades medidas, calibração do estimador, parâmetros                |
| `results/{dados,tabelas,figuras}/` | resultados dos experimentos, tabelas e figuras                           |

## Reprodução
Requisitos: Python 3 (numpy, scipy, pandas, matplotlib), JDK 11, Ptolemy II (raiz na variável de ambiente `PTII`).
Os light fields originais (Bikes e Greek) não vão no zip: baixe em https://plenodb.jpeg.org/lf/pleno_lf (junto aos demais da CTC do JPEG Pleno), em PPM, e coloque em `data/lightfields/{Bikes,greek}` ou aponte `LF_DIR`; ver `data/raw/manifesto_vistas.csv`.

```
export PT_RUNS=/tmp/pt_runs && mkdir -p $PT_RUNS     # diretório de trabalho SEM espaços (exigência do Ptolemy)
make dados            # 01..03: medição, calibração, análise e tolerância
make verificacao      # 04: V&V (usa o Ptolemy)
make experimentos     # 05: varreduras (rápido) + fatorial no Ptolemy (~40 min)
make resultados       # 06..08: análise, tabelas LaTeX, modelos de entrega
make relatorio        # compila docs/relatorio/main.pdf
```

## Visualizar o modelo
`$PTII/bin/vergil model/ptolemy/GantryLightField_visual.xml`
