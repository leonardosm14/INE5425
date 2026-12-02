#!/usr/bin/env python3
"""
VALIDACAO DO ESTIMADOR DE DISPARIDADE (Cap. 13) e sua calibracao.
Aplica a vistas reais deslocamentos sinteticos CONHECIDOS (translacao sub-pixel por Fourier) e compara com o
valor estimado por correlacao de fase.  O vies medido gera a curva de calibracao usada em 03_analise_dados.py.
Saidas: results/tabelas/validacao_estimador.csv, data/processed/calibracao_estimador.csv, results/figuras/validacao_estimador.pdf
"""
import importlib.util
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB, FIG = f"{RAIZ}/results/tabelas", f"{RAIZ}/results/figuras"
os.makedirs(TAB, exist_ok=True); os.makedirs(FIG, exist_ok=True)


# ------------------------------------------------------------------ VAL1
def val1():
    spec = importlib.util.spec_from_file_location("disp", f"{RAIZ}/src/01_disparidade.py")
    disp = importlib.util.module_from_spec(spec); spec.loader.exec_module(disp)
    rows = []
    for lf, cfg in disp.LFS.items():
        c = list(cfg["central"])[len(list(cfg["central"])) // 2]
        a, mv = disp.le_ppm(f"{cfg['dir']}/{c:03d}_{c:03d}.ppm"); im = disp.cinza(a, mv)
        H, W = im.shape
        fy = np.fft.fftfreq(H)[:, None]; fx = np.fft.fftfreq(W)[None, :]
        for sh in [0.01, 0.02, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.35, 0.5, 0.75, 1.0, 2.0, 4.0]:
            im2 = np.real(np.fft.ifft2(np.fft.fft2(im) * np.exp(-2j * np.pi * fx * sh)))   # desloca em x por sh px
            est = []
            for by in range(0, H - disp.BLOCO + 1, disp.BLOCO):
                for bx in range(0, W - disp.BLOCO + 1, disp.BLOCO):
                    dy, dx, pico = disp.corr_fase(im[by:by + 64, bx:bx + 64], im2[by:by + 64, bx:bx + 64])
                    if pico >= 0.2:
                        est.append(-dx)       # convencao: dx>0 quando a imagem 2 esta deslocada em +x
            est = np.array(est)
            rows.append(dict(lf=lf, desloc_px=sh, n=len(est), media=est.mean(), vies=est.mean() - sh,
                             desvio=est.std(), p95_abs_erro=np.quantile(np.abs(est - sh), .95)))
    D = pd.DataFrame(rows); D.to_csv(f"{TAB}/validacao_estimador.csv", index=False); print(D.to_string())
    return D

if __name__ == "__main__":
    D = val1()
    cal = D.groupby("desloc_px").media.mean().reset_index().rename(columns={"media": "estimado_px"})
    cal.to_csv(f"{RAIZ}/data/processed/calibracao_estimador.csv", index=False)
    fig, ax = plt.subplots(figsize=(4.8, 3.3))
    for lf, g in D.groupby("lf"):
        ax.loglog(g.desloc_px, g.media.abs(), "o-", ms=3, label=lf)
    ax.loglog([0.01, 4], [0.01, 4], "k--", lw=.8, label="ideal")
    ax.set_xlabel("deslocamento aplicado [px]"); ax.set_ylabel("deslocamento estimado [px]"); ax.legend(); ax.grid(alpha=.3, which="both")
    plt.tight_layout(); plt.savefig(f"{FIG}/validacao_estimador.pdf")
