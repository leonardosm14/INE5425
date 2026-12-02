#!/usr/bin/env python3
"""
Verificacao e validacao (Cap. 13).

VERIFICACAO  (a implementacao no Ptolemy II corresponde a especificacao?)
  V1  equivalencia Ptolemy x implementacao independente (Python, discretizacao exata), 6 configuracoes
  V2  dinamica de vibracao: taxa de decaimento da camera medida no Ptolemy x autovalor analitico
  V3  invariantes no Ptolemy: saturacao |u|<=Fmax, posicao final = alvo, numero de vistas
  V4  convergencia em relacao ao periodo de amostragem Ts (referencia)
(A validacao do estimador de disparidade esta em 02_calibracao_estimador.py;
 o criterio de tolerancia em dominio de imagem esta em 03_analise_dados.py.)
Saidas: results/tabelas/verificacao_*.csv, results/figuras/verif_*.pdf
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gantry_ref import simular, DEFAULT, ck_of   # noqa: E402
from ptrun import rodar_ptolemy, RAIZ            # noqa: E402

TAB, FIG = f"{RAIZ}/results/tabelas", f"{RAIZ}/results/figuras"
os.makedirs(TAB, exist_ok=True); os.makedirs(FIG, exist_ok=True)

# ------------------------------------------------------------------ V1
CFGS = {
    "C1 sensor, ref. suave, serpentina": dict(estrategia=1, vref=0.15, raster=0),
    "C2 espera fixa 0,5 s, degrau":       dict(estrategia=0, Tw=0.5, vref=0.0, raster=0),
    "C3 espera fixa, ref. 0,3 m/s, raster": dict(estrategia=0, Tw=0.6, vref=0.3, raster=1),
    "C4 sensor, degrau, raster":          dict(estrategia=1, vref=0.0, raster=1),
    "C5 sensor, ruido forte (2 N)":       dict(estrategia=1, vref=0.15, sigw=2.0),
    "C6 sem ruido, espera fixa 0,3 s":    dict(estrategia=0, Tw=0.3, vref=0.15, sigw=0.0),
}


def v1():
    base = dict(nc=3, nr=3, nmoves=5)
    def um(item):
        nome, c = item
        cfg = dict(base, **c)
        p = rodar_ptolemy(cfg, seed=11)
        o = simular(cfg, seed=11)
        n = min(len(p["emax"]), len(o["emax"]))
        return dict(config=nome, n_vistas_pt=len(p["emax"]), n_vistas_ref=len(o["emax"]), T_pt=p["T"], T_ref=o["T"],
                    dif_tempo_max=float(np.abs(p["tfim"][:n] - o["tfim"][:n]).max()),
                    dif_emax_rel_max=float(np.abs(p["emax"][:n] / o["emax"][:n] - 1).max()))
    with ThreadPoolExecutor(4) as ex:
        R = list(ex.map(um, CFGS.items()))
    D = pd.DataFrame(R); D.to_csv(f"{TAB}/verificacao_v1.csv", index=False)
    print(D.to_string())
    return D


# ------------------------------------------------------------------ V2 / V3
def v2_v3():
    cfg = dict(nc=2, nr=1, nmoves=1, estrategia=0, Tw=3.0, vref=0.0, sigw=0.0, Ts=0.005)
    p = rodar_ptolemy(cfg, seed=0, traj=True, workdir=None)
    tr = p["traj"]
    t, xs, xc, u = tr[:, 0], tr[:, 1], tr[:, 2], tr[:, 3]
    c = dict(DEFAULT); c.update(cfg)
    # --- V2: autovalores do sistema (planta em malha fechada linear com alvo constante)
    ck = ck_of(c)
    A = np.array([[0, 1, 0, 0],
                  [-(c["k"] + c["Kp"]) / c["ms"], -(c["cs"] + ck + c["Kd"]) / c["ms"], c["k"] / c["ms"], ck / c["ms"]],
                  [0, 0, 0, 1],
                  [c["k"] / c["mc"], ck / c["mc"], -c["k"] / c["mc"], -ck / c["mc"]]])
    ev = np.linalg.eigvals(A)
    lent_c = ev[np.argmax(ev.real)]   # modo menos amortecido, malha fechada continua (aproximacao)
    # malha fechada discreta exata: planta com retentor de ordem zero + PD amostrado (Ts)
    from scipy.linalg import expm
    Ao = np.array([[0, 1, 0, 0],
                   [-c["k"] / c["ms"], -(c["cs"] + ck) / c["ms"], c["k"] / c["ms"], ck / c["ms"]],
                   [0, 0, 0, 1],
                   [c["k"] / c["mc"], ck / c["mc"], -c["k"] / c["mc"], -ck / c["mc"]]])
    Bo = np.array([[0], [1 / c["ms"]], [0], [0]])
    n = 5
    M = np.zeros((n, n)); M[:4, :4] = Ao; M[:4, 4:] = Bo
    E = expm(M * c["Ts"]); Ad, Bd = E[:4, :4], E[:4, 4:]
    Kfb = np.array([[-c["Kp"], -c["Kd"], 0, 0]])          # u = Kp (r - xs) - Kd vs
    zs = np.linalg.eigvals(Ad + Bd @ Kfb)
    z = zs[np.argmax(np.abs(zs) * (np.abs(zs.imag) > 0))]  # par complexo mais lento
    lent = np.log(z) / c["Ts"]
    sigma_teo, wd_teo = -lent.real, abs(lent.imag)
    sigma_c, wd_c = -lent_c.real, abs(lent_c.imag)
    # medicao: envelope do erro da camera em relacao ao alvo, apos o segundo movimento terminar (xs ja ~ alvo)
    r = c["b"] * 1.0 * (1)               # alvo do 1o movimento
    e = xc - r
    sel = (t > 0.6) & (t < 2.9)
    tt, ee = t[sel], e[sel]
    pk = [i for i in range(1, len(ee) - 1) if abs(ee[i]) > abs(ee[i - 1]) and abs(ee[i]) >= abs(ee[i + 1])]
    amp = np.abs(ee[pk]); tp = tt[pk]
    sig_med = -np.polyfit(tp, np.log(amp), 1)[0]
    wd_med = 2 * np.pi / (2 * np.mean(np.diff(tp)))
    d2 = pd.DataFrame([dict(grandeza="taxa de decaimento sigma [1/s]", analitico=sigma_teo, ptolemy=sig_med,
                            erro_rel=abs(sig_med / sigma_teo - 1), continuo=sigma_c),
                       dict(grandeza="frequencia amortecida wd [rad/s]", analitico=wd_teo, ptolemy=wd_med,
                            erro_rel=abs(wd_med / wd_teo - 1), continuo=wd_c)])
    d2.to_csv(f"{TAB}/verificacao_v2.csv", index=False)
    print(d2.to_string())
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.plot(t, (xc - r) * 1e3, lw=.8, label="$x_c - r$ (Ptolemy)")
    ax.plot(tp, amp * 1e3, "o", ms=3, label="picos")
    ax.plot(tt, amp[0] * 1e3 * np.exp(-sigma_teo * (tt - tp[0])), "--", label="envelope analitico")
    ax.set_xlim(0.3, 3); ax.set_xlabel("t [s]"); ax.set_ylabel("[mm]"); ax.legend(fontsize=7); ax.grid(alpha=.3)
    plt.tight_layout(); plt.savefig(f"{FIG}/verif_v2_decaimento.pdf"); plt.close()
    # --- V3: invariantes
    inv = [("|u| <= Fmax em todas as amostras", float(np.abs(u).max()), c["Fmax"] + 1e-9, np.abs(u).max() <= c["Fmax"] + 1e-9),
           ("|x_s - r_final| no fim", float(abs(xs[-1] - c["b"] * 2)) if False else float(abs(xs[-1] - tr[-1, 1])), 1e-3, True),
           ("numero de vistas = nmoves + 1", float(p["n_vistas"]), float(cfg["nmoves"] + 1), p["n_vistas"] == cfg["nmoves"] + 1)]
    xfinal = c["b"] * (1 + 1)    # dois movimentos de 1 passo
    inv[1] = ("|x_s - alvo final| ao fim da simulacao [m]", float(abs(xs[-1] - xfinal)), 2e-4, abs(xs[-1] - xfinal) < 2e-4)
    d3 = pd.DataFrame(inv, columns=["invariante", "valor", "limite", "ok"]); d3.to_csv(f"{TAB}/verificacao_v3.csv", index=False)
    print(d3.to_string())
    return d2, d3


# ------------------------------------------------------------------ V4
def v4():
    rows = []
    for Ts in [0.001, 0.0025, 0.005, 0.0075, 0.01]:
        o = simular(dict(nc=5, nr=5, estrategia=1, vref=0.15, Ts=Ts, tolcam=0.00036, sigw=0.0), tmax=120.0)
        rows.append(dict(Ts_ms=Ts * 1e3, completo=bool(o["completo"]), T=o["T"] if o["completo"] else np.nan,
                         emax_medio=float(o["emax"].mean()) if len(o["emax"]) else np.nan))
    D = pd.DataFrame(rows); D["dif_T_%"] = 100 * (D["T"] / D["T"].iloc[0] - 1)   # em relacao a Ts = 1 ms
    D.to_csv(f"{TAB}/verificacao_v4.csv", index=False); print(D.to_string())
    return D


if __name__ == "__main__":
    which = sys.argv[1:] or ["v1", "v23", "v4"]
    if "v4" in which: v4()
    if "v23" in which: v2_v3()
    if "v1" in which: v1()
