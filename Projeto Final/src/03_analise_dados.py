#!/usr/bin/env python3
"""
Analise dos dados reais (Cap. 5-6): qualidade, tratamento, ajuste de distribuicoes e
tolerancia de posicionamento; validacao do criterio em dominio de imagem.

Entradas : data/processed/disparidade_blocos.csv (bruto das medicoes), data/processed/calibracao_estimador.csv
Saidas   : data/processed/disparidade_valida.csv, results/tabelas/*.tex|csv, results/figuras/*.pdf
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PICO_MIN = 0.20      # limiar de qualidade da correlacao de fase (ver relatorio)
EPS_PX = 0.25        # desfoque tolerado (pixel)
M_BASE = 25.0        # razao de linha de base gantry / camera plenoptica (HIPOTESE, ver relatorio)
B_GANTRY = 0.010     # passo do gantry [m]
os.makedirs(f"{RAIZ}/results/tabelas", exist_ok=True)
os.makedirs(f"{RAIZ}/results/figuras", exist_ok=True)

d = pd.read_csv(f"{RAIZ}/data/processed/disparidade_blocos.csv")
d["a"] = d.d_px.abs()
n0 = d.groupby("lf").size()
# --- qualidade
d["valido"] = (d.pico >= PICO_MIN)
q = d.groupby("lf").agg(n=("a", "size"), validos=("valido", "sum"))
q["descartados_%"] = 100 * (1 - q.validos / q.n)
v = d[d.valido].copy()
# --- calibracao do estimador (02_calibracao_estimador.py): corrige o vies sub-pixel medido com deslocamentos conhecidos
cal = pd.read_csv(f"{RAIZ}/data/processed/calibracao_estimador.csv")
v["a_bruto"] = v.a
v["a"] = np.interp(v.a_bruto, cal.estimado_px.values, cal.desloc_px.values)
v.loc[v.a_bruto > cal.estimado_px.max(), "a"] = v.a_bruto
v.to_csv(f"{RAIZ}/data/processed/disparidade_valida.csv", index=False)
q.to_csv(f"{RAIZ}/results/tabelas/qualidade_dados.csv")

# --- ajuste de distribuicoes (|d| > 0): candidatas
cands = {"lognormal": stats.lognorm, "gama": stats.gamma, "weibull": stats.weibull_min, "exponencial": stats.expon}
res, params = [], {}
fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, lf in zip(axs, ["Bikes", "Greek"]):
    x = v[(v.lf == lf) & (v.a > 1e-3)].a.values
    ax.hist(x, bins=50, density=True, color="#9ecae1", edgecolor="white", label="dados")
    xs = np.linspace(x.min(), np.quantile(x, 0.995), 300)
    for nm, dist in cands.items():
        p = dist.fit(x, floc=0)
        ll = dist.logpdf(x, *p).sum()
        k = len(p) - 1
        aic = 2 * k - 2 * ll
        ks = stats.kstest(x, dist.cdf, args=p)
        res.append(dict(lf=lf, dist=nm, aic=aic, ks_D=ks.statistic, ks_p=ks.pvalue, n=len(x)))
        params[f"{lf}/{nm}"] = [float(t) for t in p]
        ax.plot(xs, dist.pdf(xs, *p), lw=1.3, label=nm)
    ax.set_title(f"{lf}: $|d|$ (px/passo)"); ax.set_xlabel("disparidade absoluta [px/passo]"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(f"{RAIZ}/results/figuras/ajuste_disparidade.pdf"); plt.close()
R = pd.DataFrame(res)
R["delta_aic"] = R.groupby("lf").aic.transform(lambda s: s - s.min())
R.to_csv(f"{RAIZ}/results/tabelas/ajuste_distribuicoes.csv", index=False)

# --- quantis e tolerancia
rows = []
for lf in ["Bikes", "Greek"]:
    x = v[v.lf == lf].a.values
    d99 = float(np.quantile(x, 0.99))
    d99_bruto = float(np.quantile(v[v.lf == lf].a_bruto.values, 0.99))
    d_g = M_BASE * d99                      # px/passo no gantry (escala por razao de linha de base)
    tol_passo = EPS_PX / d_g                 # em passos de vista
    rows.append(dict(lf=lf, n=len(x), mediana=np.median(x), media=x.mean(), p95=np.quantile(x, .95), p99_bruto=d99_bruto, p99=d99,
                     d99_gantry=d_g, tol_passo=tol_passo, tol_mm=tol_passo * B_GANTRY * 1e3))
T = pd.DataFrame(rows)
T.to_csv(f"{RAIZ}/results/tabelas/tolerancia.csv", index=False)

# --- validacao do criterio em dominio de imagem (vistas reais): desfoque por erro de posicao e
# Modelo: erro uniforme em [-e,e] (em passos) => imagem ~ (1-e/2)*V_j + (e/2)*(V_{j-1}+V_{j+1})
import importlib.util
spec = importlib.util.spec_from_file_location("disp", f"{RAIZ}/src/01_disparidade.py")
disp = importlib.util.module_from_spec(spec); spec.loader.exec_module(disp)
out = []
for lf, cfg in disp.LFS.items():
    c = list(cfg["central"])[len(list(cfg["central"])) // 2]
    ims = {}
    for s in (c - 1, c, c + 1):
        a, mv = disp.le_ppm(f"{cfg['dir']}/{c:03d}_{s:03d}.ppm"); ims[s] = disp.cinza(a, mv)
    for e in [0.02, 0.05, 0.1, 0.2, 0.5, 1.0]:
        im = (1 - e / 2) * ims[c] + (e / 2) * (ims[c - 1] + ims[c + 1])
        mse = np.mean((im - ims[c]) ** 2)
        psnr = 10 * np.log10(1.0 / mse) if mse > 0 else np.inf
        out.append(dict(lf=lf, e_passos=e, psnr_db=psnr))
P = pd.DataFrame(out); P.to_csv(f"{RAIZ}/results/tabelas/validacao_imagem.csv", index=False)
fig, ax = plt.subplots(figsize=(5, 3.2))
for lf, g in P.groupby("lf"):
    ax.semilogx(g.e_passos, g.psnr_db, "o-", label=lf)
ax.set_xlabel("erro de posicao $e$ [passos de vista]"); ax.set_ylabel("PSNR [dB]"); ax.grid(alpha=.3); ax.legend()
plt.tight_layout(); plt.savefig(f"{RAIZ}/results/figuras/validacao_psnr.pdf"); plt.close()

pd.set_option("display.width", 200)
print(q); print(R.sort_values(["lf", "aic"])); print(T); print(P)
json.dump(dict(M_BASE=M_BASE, EPS_PX=EPS_PX, PICO_MIN=PICO_MIN, tol_mm={r.lf: r.tol_mm for r in T.itertuples()}),
          open(f"{RAIZ}/data/processed/parametros_dados.json", "w"), indent=1)
