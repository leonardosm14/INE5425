#!/usr/bin/env python3
"""
Coleta/medicao de dados reais: disparidade entre vistas adjacentes de light fields reais.

Para cada light field (Bikes 15x15, Greek 9x9) e para pares de vistas adjacentes
(horizontal e vertical) estima-se, por correlacao de fase em blocos, o deslocamento (em pixels
por passo de vista).  Saidas:
  data/raw/manifesto_vistas.csv       (proveniencia: caminho, tamanho, SHA1 de cada vista usada)
  data/processed/disparidade_blocos.csv  (lf, dir, t, s, bloco_y, bloco_x, d_px, pico, var)
Uso: 01_disparidade.py
"""
import csv
import hashlib
import os
import sys
import numpy as np

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Light fields originais (PPM, arquivos TTT_SSS.ppm). Diretorio-raiz: variavel de ambiente LF_DIR
# (padrao: data/lightfields/), com subpastas Bikes/ e greek/.
LF_DIR = os.environ.get("LF_DIR", f"{RAIZ}/data/lightfields")
LFS = {
    "Bikes": dict(dir=f"{LF_DIR}/Bikes", n=15, central=range(4, 11)),
    "Greek": dict(dir=f"{LF_DIR}/greek", n=9, central=range(2, 7)),
}
BLOCO = 64
DMAX = 12          # busca |d| <= DMAX px


def le_ppm(path):
    with open(path, "rb") as f:
        dados = f.read()
    tok, pos = [], 0
    while len(tok) < 4:                       # P6 largura altura maxval (separados por espacos/quebras)
        while dados[pos:pos + 1].isspace():
            pos += 1
        if dados[pos:pos + 1] == b"#":
            pos = dados.index(b"\n", pos)
            continue
        ini = pos
        while not dados[pos:pos + 1].isspace():
            pos += 1
        tok.append(dados[ini:pos])
    pos += 1
    assert tok[0] == b"P6", path
    w, h, maxv = int(tok[1]), int(tok[2]), int(tok[3])
    dt = ">u2" if maxv > 255 else "u1"
    a = np.frombuffer(dados, dtype=dt, offset=pos, count=w * h * 3).reshape(h, w, 3).astype(np.float64)
    return a, maxv


def cinza(a, maxv):
    return (0.299 * a[..., 0] + 0.587 * a[..., 1] + 0.114 * a[..., 2]) / maxv


def sha1(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def corr_fase(b0, b1):
    """deslocamento (dy, dx) de b1 em relacao a b0 por correlacao de fase, com refinamento parabolico"""
    w = np.hanning(b0.shape[0])[:, None] * np.hanning(b0.shape[1])[None, :]
    F0 = np.fft.fft2((b0 - b0.mean()) * w)
    F1 = np.fft.fft2((b1 - b1.mean()) * w)
    R = F0 * np.conj(F1)
    R /= np.abs(R) + 1e-12
    r = np.real(np.fft.ifft2(R))
    r = np.fft.fftshift(r)
    cy, cx = np.array(r.shape) // 2
    # restringe a janela de busca
    sub = r[cy - DMAX:cy + DMAX + 1, cx - DMAX:cx + DMAX + 1]
    iy, ix = np.unravel_index(np.argmax(sub), sub.shape)
    pico = sub[iy, ix]

    def parab(m, c, p):
        den = m - 2 * c + p
        return 0.0 if abs(den) < 1e-12 else 0.5 * (m - p) / den
    fy = parab(sub[iy - 1, ix], pico, sub[iy + 1, ix]) if 0 < iy < sub.shape[0] - 1 else 0.0
    fx = parab(sub[iy, ix - 1], pico, sub[iy, ix + 1]) if 0 < ix < sub.shape[1] - 1 else 0.0
    return (iy - DMAX + fy), (ix - DMAX + fx), pico


def main():
    os.makedirs(f"{RAIZ}/data/raw", exist_ok=True)
    os.makedirs(f"{RAIZ}/data/processed", exist_ok=True)
    man = csv.writer(open(f"{RAIZ}/data/raw/manifesto_vistas.csv", "w", newline=""))
    man.writerow(["lf", "arquivo", "bytes", "sha1"])
    out = csv.writer(open(f"{RAIZ}/data/processed/disparidade_blocos.csv", "w", newline=""))
    out.writerow(["lf", "dir", "t", "s", "bloco_y", "bloco_x", "d_px", "pico", "var"])
    for nome, cfg in LFS.items():
        cache = {}

        def view(t, s):
            if (t, s) not in cache:
                p = f"{cfg['dir']}/{t:03d}_{s:03d}.ppm"
                a, mv = le_ppm(p)
                cache[(t, s)] = cinza(a, mv)
                man.writerow([nome, os.path.basename(p), os.path.getsize(p), sha1(p)])
            return cache[(t, s)]
        for t in cfg["central"]:
            for s in cfg["central"]:
                for dirn, (dt, ds) in (("H", (0, 1)), ("V", (1, 0))):
                    if t + dt not in cfg["central"] or s + ds not in cfg["central"]:
                        continue
                    A, B = view(t, s), view(t + dt, s + ds)
                    H, W = A.shape
                    for by in range(0, H - BLOCO + 1, BLOCO):
                        for bx in range(0, W - BLOCO + 1, BLOCO):
                            b0, b1 = A[by:by + BLOCO, bx:bx + BLOCO], B[by:by + BLOCO, bx:bx + BLOCO]
                            dy, dx, pico = corr_fase(b0, b1)
                            d = dx if dirn == "H" else dy
                            out.writerow([nome, dirn, t, s, by // BLOCO, bx // BLOCO, f"{d:.4f}", f"{pico:.4f}", f"{b0.var():.6f}"])
        print(nome, "ok", len(cache), "vistas lidas", file=sys.stderr)


if __name__ == "__main__":
    main()
