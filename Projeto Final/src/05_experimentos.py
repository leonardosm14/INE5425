#!/usr/bin/env python3
"""
Experimentos de simulacao (Cap. 14).

  F  : fatorial (2^4 executado; o relatorio analisa a fatia 2^2 B x C) x 3 replicas no PTOLEMY II (simulador de referencia do estudo), grade 5x5
  S1 : curva taxa de falha x espera fixa Tw (implementacao de referencia verificada), 30 replicas
  S2 : margem do sensor de vibracao, 30 replicas
Saidas: results/dados/*.csv
Uso: 05_experimentos.py [F S1 S2]
"""
import itertools
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gantry_ref import simular       # noqa: E402
from ptrun import rodar_ptolemy, RAIZ  # noqa: E402

OUT = f"{RAIZ}/results/dados"
os.makedirs(OUT, exist_ok=True)
P = json.load(open(f"{RAIZ}/data/processed/parametros_dados.json"))
TOL = round(P["tol_mm"]["Greek"], 3) * 1e-3          # tolerancia de qualidade (cenario mais exigente) [m]
TOL_BIKES = round(P["tol_mm"]["Bikes"], 3) * 1e-3
NIVEIS = dict(
    A=dict(raster=(0, 1)),                               # serpentina | raster
    B=dict(estrategia=(0, 1)),                           # espera fixa | sensor
    C=dict(Kp=(5000.0, 10000.0), Kd=(80.0, 100.0)),      # controlador suave | agressivo
    D=dict(vref=(0.0, 0.15)),                            # degrau | referencia suavizada
)
GRADE = dict(nc=5, nr=5)


def cfg_de(codigos):
    c = dict(GRADE, Tw=0.2, tolcam=0.5 * TOL)
    for fator, nivel in zip("ABCD", codigos):
        for k, v in NIVEIS[fator].items():
            c[k] = v[nivel]
    return c


def metricas(o):
    return dict(T=o["T"], falha=float((o["emax"] > TOL).mean()), emax_med=float(o["emax"].mean()),
                emax_max=float(o["emax"].max()), n_vistas=int(o["n_vistas"]))


def fatorial():
    arq = f"{OUT}/fatorial_ptolemy.csv"
    feitos = pd.read_csv(arq) if os.path.exists(arq) else pd.DataFrame()
    tarefas = [(cod, seed) for cod in itertools.product((0, 1), repeat=4) for seed in (1, 2, 3)]
    if len(feitos):
        ok = set(zip(feitos.A, feitos.B, feitos.C, feitos.D, feitos.seed))
        tarefas = [t for t in tarefas if (*t[0], t[1]) not in ok]

    def um(t):
        cod, seed = t
        cfg = cfg_de(cod)
        p = rodar_ptolemy(cfg, seed=seed)
        o = simular(cfg, seed=seed)
        r = dict(zip("ABCD", cod)); r["seed"] = seed
        r.update(metricas(p))
        r.update({"T_ref": o["T"], "falha_ref": float((o["emax"] > TOL).mean())})
        return r
    novos = []
    with ThreadPoolExecutor(6) as ex:
        for r in ex.map(um, tarefas):
            novos.append(r)
            pd.concat([feitos, pd.DataFrame(novos)]).to_csv(arq, index=False)
            print(r, flush=True)


def sweep(nome, grid, nrep=30, **fixo):
    rows = []
    for g in grid:
        for sd in range(1, nrep + 1):
            cfg = dict(GRADE, tolcam=0.5 * TOL); cfg.update(fixo); cfg.update(g)
            o = simular(cfg, seed=sd)
            rows.append(dict(**{k: v for k, v in g.items()}, seed=sd, T=o["T"], falha=float((o["emax"] > TOL).mean()),
                             falha_bikes=float((o["emax"] > TOL_BIKES).mean()), emax_med=float(o["emax"].mean())))
    D = pd.DataFrame(rows); D.to_csv(f"{OUT}/{nome}.csv", index=False)
    return D


def s1():
    grid = [dict(Kp=Kp, Kd=Kd, Tw=Tw, estrategia=0, vref=0.15)
            for (Kp, Kd) in [(5000.0, 80.0), (10000.0, 100.0)] for Tw in [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6]]
    sweep("s1_espera_fixa", grid)


def s2():
    grid = [dict(Kp=Kp, Kd=Kd, tolcam=m * TOL, estrategia=1, vref=0.15)
            for (Kp, Kd) in [(5000.0, 80.0), (10000.0, 100.0)] for m in [1.0, 0.85, 0.7, 0.5, 0.35, 0.25]]
    sweep("s2_sensor_margem", grid)


if __name__ == "__main__":
    w = sys.argv[1:] or ["S1", "S2", "F"]
    if "S1" in w: s1()
    if "S2" in w: s2()
    if "F" in w: fatorial()
