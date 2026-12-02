#!/usr/bin/env python3
"""
Implementacao de REFERENCIA (independente do Ptolemy) do gantry de aquisicao de light field.

Planta fisica (massa-mola-amortecedor de duas massas, 1 eixo, SI):
    ms*as = u - cs*vs + k*(xc-xs) + ck*(vc-vs)
    mc*ac =   - k*(xc-xs) - ck*(vc-vs) + w
  xs,vs: estagio (atuado);  xc,vc: camera (montada de forma flexivel);  w: perturbacao.
Controlador discreto (periodo Ts, segurador de ordem zero) = EFSM com estados
  Mover -> Assentar -> Expor -> (Mover | Fim)
Integracao EXATA entre amostras (planta linear com u e w constantes por amostra: discretizacao por expm).

Uso como biblioteca: simular(cfg, seed) -> dict com tempos e erros por vista.
"""
import json
import sys
import numpy as np
from scipy.linalg import expm

EPST = 1e-9   # tolerancia nas comparacoes de tempo (evita erro de arredondamento em multiplos de Ts)

DEFAULT = dict(
    ms=1.0, mc=0.3, k=1500.0, zeta=0.02, cs=2.0, Fmax=60.0,   # fisica: massas [kg], rigidez [N/m], amortecimento, atrito, forca max
    Kp=5000.0, Kd=80.0,                                     # PD do estagio
    Ts=0.005,                                                 # periodo de amostragem [s]
    b=0.010,                                                  # passo entre vistas [m]
    nc=15, nr=15,                                             # grade de vistas
    raster=0,                                                 # 1: raster (retorno longo); 0: serpentina
    vref=0.15,                                                # limite de velocidade da referencia [m/s] (<=0: degrau)
    estrategia=1,                                             # 0: espera fixa Tw; 1: espera por sensor (camera assentada)
    Tw=0.20,                                                  # espera fixa [s]
    Th=0.020,                                                 # permanencia dentro da tolerancia (sensor) [s]
    tolcam=0.000206,                                           # limiar do sensor de vibracao [m] (= 0,5 x tolerancia de qualidade)
    tolpos=0.0002, tolvel=0.01,                               # criterio de chegada do estagio
    Texp=0.020,                                               # tempo de exposicao [s]
    sigw=0.08,                                                 # desvio padrao da perturbacao w [N] (ruido branco amostrado)
    nmoves=None,                                              # numero de movimentos (padrao: nc*nr-1)
    tolsolver=1e-6,                                           # tolerancia do solver (so Ptolemy)
)


def ck_of(c):
    return 2.0 * c["zeta"] * np.sqrt(c["k"] * c["mc"])


def delta(c, kk):
    """deslocamento (em passos) do movimento kk (0-indexado)."""
    if c["raster"] and (kk % c["nc"] == c["nc"] - 1):
        return c["nc"] - 1
    return 1


def ruido_seq(sigw, seed, n):
    """sequencia de perturbacao w (uma amostra por periodo Ts), compartilhada com o Ptolemy via arquivo"""
    return np.random.default_rng(seed).normal(0.0, sigw, n) if sigw > 0 else np.zeros(n)


def simular(cfg, seed=0, registrar_trajetoria=False, tmax=1e4, wseq=None):
    c = dict(DEFAULT)
    c.update(cfg)
    if wseq is None:
        wseq = ruido_seq(c["sigw"], seed, int(min(tmax, 600.0) / c["Ts"]) + 10)
    nm = c["nmoves"] if c["nmoves"] is not None else c["nc"] * c["nr"] - 1
    ck = ck_of(c)
    ms, mc, k, cs, Fmax = c["ms"], c["mc"], c["k"], c["cs"], c["Fmax"]

    # x' = A x + Bu u + Bw w, x = [xs, vs, xc, vc]
    A = np.array([[0, 1, 0, 0],
                  [-k / ms, -(cs + ck) / ms, k / ms, ck / ms],
                  [0, 0, 0, 1],
                  [k / mc, ck / mc, -k / mc, -ck / mc]])
    Bu = np.array([0, 1 / ms, 0, 0])
    Bw = np.array([0, 0, 0, 1 / mc])
    M = np.zeros((6, 6)); M[:4, :4] = A * c["Ts"]; M[:4, 4] = Bu * c["Ts"]; M[:4, 5] = Bw * c["Ts"]
    E = expm(M); Ad, Bud, Bwd = E[:4, :4], E[:4, 4], E[:4, 5]

    y = np.array([0.0, 0.0, 0.0, 0.0])
    t = 0.0
    n = 0
    Ts = c["Ts"]
    # estado do controlador (EFSM)
    estado, kk = "Mover", 0
    r = delta(c, 0) * c["b"]      # alvo do movimento kk
    rr = 0.0                      # referencia suavizada
    tent = 0.0                    # instante de entrada no estado
    ok_ini = None                 # inicio da janela de permanencia (sensor)
    emax = 0.0
    vistas = []                   # por vista: t_exp_ini, t_exp_fim, emax
    traj = []
    texp_ini = 0.0
    while t < tmax:
        xs, vs, xc, vc = y
        # --- amostragem e logica da EFSM (usa valores amostrados) ---
        # referencia suavizada
        if c["vref"] > 0:
            rr = rr + np.clip(r - rr, -c["vref"] * Ts, c["vref"] * Ts)
        else:
            rr = r
        u = np.clip(c["Kp"] * (rr - xs) - c["Kd"] * vs, -Fmax, Fmax)
        if estado == "Mover":
            if abs(r - xs) < c["tolpos"] and abs(vs) < c["tolvel"] and abs(r - rr) < 1e-12:
                estado, tent, ok_ini = "Assentar", t, None
        elif estado == "Assentar":
            if c["estrategia"] == 0:
                pronto = (t - tent) >= c["Tw"] - EPST
            else:
                dentro = abs(xc - r) < c["tolcam"]
                if dentro and ok_ini is None:
                    ok_ini = t
                if not dentro:
                    ok_ini = None
                pronto = ok_ini is not None and (t - ok_ini) >= c["Th"] - EPST
            if pronto:
                estado, tent, emax, texp_ini = "Expor", t, 0.0, t
        elif estado == "Expor":
            emax = max(emax, abs(xc - r))
            if (t - tent) >= c["Texp"] - EPST:
                vistas.append((texp_ini, t, emax))
                if kk >= nm:
                    estado = "Fim"
                    break
                kk += 1
                r = r + delta(c, kk) * c["b"]
                estado, tent = "Mover", t
        w = wseq[n] if wseq is not None else 0.0
        if registrar_trajetoria:
            traj.append((t, xs, xc, u, r))
        y = Ad @ y + Bud * u + Bwd * w
        n += 1
        t = n * Ts
    v = np.array(vistas).reshape(-1, 3)
    out = dict(T=t, completo=(estado == "Fim"), n_vistas=len(vistas) + 1, tfim=v[:, 1], emax=v[:, 2], texp_ini=v[:, 0])
    if registrar_trajetoria:
        out["traj"] = np.array(traj)
    return out


if __name__ == "__main__":
    cfg = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {}
    cfg.setdefault("nmoves", 20)
    o = simular(cfg)
    print("T=%.3f s  vistas=%d  emax med=%.2e max=%.2e" % (o["T"], o["n_vistas"], o["emax"].mean(), o["emax"].max()))
