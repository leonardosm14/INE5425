#!/usr/bin/env python3
"""Executa o modelo Ptolemy II (headless) para uma configuracao e semente; devolve resultados por vista."""
import os
import subprocess
import tempfile
import numpy as np
from gantry_ref import DEFAULT, ruido_seq
import gen_gantry

PTII = os.environ.get("PTII")      # raiz do Ptolemy II (obrigatoria): export PTII=/caminho/para/ptII
if not PTII or not os.path.isdir(PTII):
    raise SystemExit("Defina a variavel de ambiente PTII com a raiz do Ptolemy II (ex.: export PTII=/caminho/para/ptII)")
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def rodar_ptolemy(cfg, seed=0, workdir=None, manter=False, traj=False, nsamp=None):
    c = dict(DEFAULT); c.update(cfg)
    wd = workdir or tempfile.mkdtemp(prefix="pt_", dir=os.environ.get("PT_RUNS"))   # caminho sem espacos (exigencia do Ptolemy)
    os.makedirs(wd, exist_ok=True)
    nm = c["nmoves"] if c["nmoves"] is not None else c["nc"] * c["nr"] - 1
    ruido = None
    if c["sigw"] > 0:
        n = nsamp or int(60.0 * (nm + 2) / c["Ts"] * 0.02) + 4000      # folga generosa (checada abaixo)
        n = max(n, int(2.0 * (nm + 2) / c["Ts"]))
        ruido = f"{wd}/w.txt"
        np.savetxt(ruido, ruido_seq(c["sigw"], seed, n), fmt="%.17g")
    modelo, log = f"{wd}/modelo.xml", f"{wd}/log.csv"
    tr = f"{wd}/traj.csv" if traj else None
    gen_gantry.build(modelo, c, log=log, traj=tr, ruido=ruido)
    r = subprocess.run(["bin/ptexecute", os.path.abspath(modelo)], capture_output=True, text=True, timeout=7200, cwd=PTII, env=dict(os.environ, JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=1 -XX:+UseSerialGC -Xmx700m"))
    if not os.path.exists(log) or os.path.getsize(log) == 0:
        raise RuntimeError("Ptolemy falhou: " + r.stderr[-600:])
    a = np.loadtxt(log, delimiter=",", ndmin=2)
    out = dict(tfim=a[:, 0], emax=a[:, 1], T=a[-1, 0], n_vistas=len(a), workdir=wd)
    if traj:
        out["traj"] = np.loadtxt(tr, delimiter=",")
    if not manter:
        for f in os.listdir(wd):
            if not (traj and f == "traj.csv") and f != "log.csv":
                os.remove(f"{wd}/{f}")
    return out
