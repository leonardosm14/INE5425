#!/usr/bin/env python3
"""
Analise estatistica dos experimentos e figuras (Cap. 15).
Entradas: results/dados/*.csv   Saidas: results/figuras/res_*.pdf, results/tabelas/res_*.csv
"""
import itertools
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D, TAB, FIG = f"{RAIZ}/results/dados", f"{RAIZ}/results/tabelas", f"{RAIZ}/results/figuras"
os.makedirs(TAB, exist_ok=True); os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": .3})
COR = {5000.0: "#1f77b4", 10000.0: "#d62728"}
NOME_C = {5000.0: "controlador suave", 10000.0: "controlador agressivo"}


def ic95(x):
    x = np.asarray(x, float)
    return stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan


# --------------------------------------------------------------------- S1
def fig_s1():
    a = pd.read_csv(f"{D}/s1_espera_fixa.csv")
    g = a.groupby(["Kp", "Tw"]).agg(T=("T", "mean"), T_ic=("T", ic95), f=("falha", "mean"), f_ic=("falha", ic95)).reset_index()
    g.to_csv(f"{TAB}/res_s1.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for kp, h in g.groupby("Kp"):
        ax[0].errorbar(h.Tw, 100 * h.f, yerr=100 * h.f_ic, marker="o", ms=3, capsize=2, color=COR[kp], label=NOME_C[kp])
        ax[1].errorbar(h.Tw, h["T"], yerr=h.T_ic, marker="o", ms=3, capsize=2, color=COR[kp], label=NOME_C[kp])
    ax[0].axhline(1, color="k", ls="--", lw=.8); ax[0].set_xlabel("espera fixa $T_w$ [s]"); ax[0].set_ylabel("vistas fora da tolerância [%]")
    ax[1].set_xlabel("espera fixa $T_w$ [s]"); ax[1].set_ylabel("tempo total de aquisição $T$ [s]"); ax[0].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(f"{FIG}/res_s1_espera_fixa.pdf"); plt.close()
    return g


# --------------------------------------------------------------------- S2 + Pareto
def fig_s2(g1):
    b = pd.read_csv(f"{D}/s2_sensor_margem.csv")
    tol = round(float(pd.read_csv(f"{TAB}/tolerancia.csv").set_index("lf").loc["Greek", "tol_mm"]), 3) * 1e-3
    b["m"] = (b.tolcam / tol).round(2)
    g = b.groupby(["Kp", "m"]).agg(T=("T", "mean"), T_ic=("T", ic95), f=("falha", "mean"), f_ic=("falha", ic95)).reset_index()
    g.to_csv(f"{TAB}/res_s2.csv", index=False)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
    for kp, h in g.groupby("Kp"):
        ax[0].errorbar(h.m, 100 * h.f, yerr=100 * h.f_ic, marker="s", ms=3, capsize=2, color=COR[kp], label=NOME_C[kp])
        ax[1].errorbar(h.m, h["T"], yerr=h.T_ic, marker="s", ms=3, capsize=2, color=COR[kp], label=NOME_C[kp])
    ax[0].axhline(1, color="k", ls="--", lw=.8)
    for a_ in ax: a_.set_xlabel("limiar do sensor / tolerância de qualidade")
    ax[0].set_ylabel("vistas fora da tolerância [%]"); ax[1].set_ylabel("tempo total $T$ [s]"); ax[0].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(f"{FIG}/res_s2_sensor.pdf"); plt.close()
    # Pareto: T x falha
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    for kp in (5000.0, 10000.0):
        h1, h2 = g1[g1.Kp == kp], g[g.Kp == kp]
        ax.plot(100 * h1.f, h1["T"], "o-", ms=3, color=COR[kp], label=f"{NOME_C[kp]}: espera fixa")
        ax.plot(100 * h2.f, h2["T"], "s--", ms=3, color=COR[kp], mfc="white", label=f"{NOME_C[kp]}: sensor")
    ax.set_xscale("symlog", linthresh=0.1); ax.set_xlabel("vistas fora da tolerância [%]"); ax.set_ylabel("tempo total $T$ [s]")
    ax.legend(fontsize=6.5)
    plt.tight_layout(); plt.savefig(f"{FIG}/res_pareto.pdf"); plt.close()
    # comparacao a qualidade igualada (falha <= 1%)
    rows = []
    for kp in (5000.0, 10000.0):
        f_ok = g1[(g1.Kp == kp) & (g1.f <= 0.01)].sort_values("Tw").iloc[0]
        s_ok = g[(g.Kp == kp) & (g.f <= 0.01)].sort_values("T").iloc[0]
        rows.append(dict(controlador=NOME_C[kp], Tw_min=f_ok.Tw, T_fixa=f_ok["T"], f_fixa=100 * f_ok.f,
                         margem_sensor=s_ok.m, T_sensor=s_ok["T"], f_sensor=100 * s_ok.f,
                         ganho_pct=100 * (1 - s_ok["T"] / f_ok["T"])))
    C = pd.DataFrame(rows); C.to_csv(f"{TAB}/res_comparacao_qualidade_igual.csv", index=False)
    return g, C


# --------------------------------------------------------------------- Fatorial
def fatorial():
    """Fatorial 2^2 (B: espera; C: controlador) na configuracao-base: A=0 (serpentina), D=1 (referencia suavizada).
    O arquivo fatorial_ptolemy.csv contem tambem as corridas A,D (2^4); aqui analisa-se apenas a fatia base."""
    d0 = pd.read_csv(f"{D}/fatorial_ptolemy.csv")
    d = d0[(d0.A == 0) & (d0.D == 1)].copy()
    fat = ["B", "C"]
    out = {}
    for resp in ["T", "falha"]:
        y = d[resp].values
        n_rep = int(d.groupby(fat).size().min())
        mse = float(d.groupby(fat)[resp].var(ddof=1).mean())      # variancia pura (replicas)
        dfe = 4 * (n_rep - 1)
        N = len(d)
        rows = []
        for r in range(1, 3):
            for comb in itertools.combinations(fat, r):
                x = np.prod([2 * d[f].values - 1 for f in comb], axis=0)
                ef = (y[x > 0].mean() - y[x < 0].mean())
                se = 2 * np.sqrt(mse / N)
                t = ef / se if se > 0 else np.inf
                rows.append(dict(termo="".join(comb), efeito=ef, ep=se, t=t, p=2 * stats.t.sf(abs(t), dfe) if se > 0 else 0.0))
        E = pd.DataFrame(rows)
        E["sig"] = E.p < 0.05
        E.to_csv(f"{TAB}/res_efeitos_{resp}.csv", index=False)
        out[resp] = (E, mse, dfe)
    M = d.groupby(fat).agg(T=("T", "mean"), T_dp=("T", "std"), falha=("falha", "mean"), T_ref=("T_ref", "mean")).reset_index()
    M.to_csv(f"{TAB}/res_fatorial_celulas.csv", index=False)
    eq = dict(n=len(d0), dif_T_max=float((d0["T"] - d0["T_ref"]).abs().max()), dif_falha_max=float((d0.falha - d0.falha_ref).abs().max()))
    pd.Series(eq).to_csv(f"{TAB}/res_equivalencia_fatorial.csv")
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    for c, nm, col in [(0, "controlador suave", "#1f77b4"), (1, "controlador agressivo", "#d62728")]:
        h = d[d.C == c].groupby("B")["T"].agg(["mean", ic95])
        ax.errorbar([0, 1], h["mean"], yerr=h["ic95"], marker="o", capsize=3, color=col, label=nm)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["espera fixa", "sensor"]); ax.set_ylabel("tempo total $T$ [s]"); ax.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(f"{FIG}/res_interacao_BC.pdf"); plt.close()
    return out, M, eq


if __name__ == "__main__":
    g1 = fig_s1(); g2, C = fig_s2(g1)
    pd.set_option("display.width", 200)
    print(C.to_string())
    if os.path.exists(f"{D}/fatorial_ptolemy.csv"):
        out, M, eq = fatorial()
        for r, (E, mse, dfe) in out.items():
            print(r, "MSE=%.4g gl=%d" % (mse, dfe)); print(E.sort_values("p").head(8).to_string())
        print(M.to_string()); print(eq)
