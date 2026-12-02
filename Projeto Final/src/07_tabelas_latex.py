#!/usr/bin/env python3
"""Converte os CSV de resultados em tabelas LaTeX (booktabs) em results/tabelas/*.tex, incluidas pelo relatorio."""
import os
import numpy as np
import pandas as pd

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = f"{RAIZ}/results/tabelas"


def sci(x, d=2):
    if pd.isna(x):
        return "--"
    if x == 0:
        return "0"
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    return f"${m:.{d}f}\\times10^{{{e}}}$"


def fmt(x, d=3):
    if isinstance(x, (bool, np.bool_)):
        return "sim" if x else "não"
    if isinstance(x, (int, np.integer)):
        return str(x)
    if isinstance(x, str):
        return x.replace("_", "\\_").replace("%", "\\%")
    if pd.isna(x):
        return "--"
    return f"{x:.{d}f}".replace(".", ",")


def tab(df, cols, heads, fname, spec=None, fm=None):
    fm = fm or {}
    spec = spec or "l" + "r" * (len(cols) - 1)
    s = f"\\begin{{tabular}}{{@{{}}{spec}@{{}}}}\\toprule\n" + " & ".join(heads) + " \\\\\\midrule\n"
    for _, r in df.iterrows():
        s += " & ".join(fm[c](r[c]) if c in fm else fmt(r[c]) for c in cols) + " \\\\\n"
    s += "\\bottomrule\n\\end{tabular}\n"
    open(f"{T}/{fname}.tex", "w").write(s)


def main():
    q = pd.read_csv(f"{T}/qualidade_dados.csv")
    tab(q, ["lf", "n", "validos", "descartados_%"], ["Light field", "Blocos medidos", "Válidos", "Descartados (\\%)"], "t_qualidade",
        fm={"descartados_%": lambda x: fmt(x, 2)})
    z = pd.read_csv(f"{T}/tolerancia.csv")
    tab(z, ["lf", "n", "mediana", "p95", "p99_bruto", "p99", "d99_gantry", "tol_passo", "tol_mm"],
        ["LF", "$n$", "mediana", "p95", "p99 bruto", "p99 calib.", "$d_{99}^{\\text{gantry}}$", "tol. (passos)", "tol. (mm)"], "t_tolerancia",
        fm={c: (lambda x: fmt(x, 3)) for c in ["mediana", "p95", "p99_bruto", "p99", "d99_gantry", "tol_passo", "tol_mm"]})
    v = pd.read_csv(f"{T}/validacao_estimador.csv")
    v = v[v.lf == "Bikes"].copy()
    v["razao"] = v.media.abs() / v.desloc_px
    tab(v, ["desloc_px", "media", "razao", "desvio"], ["Deslocamento aplicado (px)", "Estimado (px)", "Estimado/aplicado", "Desvio entre blocos (px)"],
        "t_val_estimador", fm={"desloc_px": lambda x: fmt(x, 3), "media": lambda x: fmt(abs(x), 4), "razao": lambda x: fmt(x, 3), "desvio": lambda x: fmt(x, 4)})
    p = pd.read_csv(f"{T}/validacao_imagem.csv")
    pp = p.pivot(index="e_passos", columns="lf", values="psnr_db").reset_index()
    tab(pp, ["e_passos", "Bikes", "Greek"], ["Erro $e$ (passos)", "PSNR Bikes (dB)", "PSNR Greek (dB)"], "t_val_imagem",
        fm={"e_passos": lambda x: fmt(x, 2), "Bikes": lambda x: fmt(x, 1), "Greek": lambda x: fmt(x, 1)})
    # V&V
    if os.path.exists(f"{T}/verificacao_v1.csv"):
        d = pd.read_csv(f"{T}/verificacao_v1.csv")
        tab(d, ["config", "n_vistas_pt", "T_pt", "T_ref", "dif_tempo_max", "dif_emax_rel_max"],
            ["Configuração", "Vistas", "$T$ Ptolemy (s)", "$T$ ref. (s)", "$\\max|\\Delta t|$ (s)", "$\\max|\\Delta e_{\\max}|/e_{\\max}$"], "t_v1",
            spec="lrrrrr", fm={"T_pt": lambda x: fmt(x, 3), "T_ref": lambda x: fmt(x, 3), "dif_tempo_max": sci, "dif_emax_rel_max": sci})
    if os.path.exists(f"{T}/verificacao_v2.csv"):
        d = pd.read_csv(f"{T}/verificacao_v2.csv")
        tab(d, ["grandeza", "analitico", "ptolemy", "erro_rel", "continuo"], ["Grandeza", "Analítico (discreto exato)", "Ptolemy", "Erro relativo", "Aprox. contínua"], "t_v2", spec="lrrrr",
            fm={"analitico": lambda x: fmt(x, 3), "ptolemy": lambda x: fmt(x, 3), "erro_rel": lambda x: fmt(100 * x, 2) + "\\%"} if False else
            {"analitico": lambda x: fmt(x, 3), "ptolemy": lambda x: fmt(x, 3), "erro_rel": lambda x: fmt(100 * x, 2) + "\\%", "continuo": lambda x: fmt(x, 3)})
    if os.path.exists(f"{T}/verificacao_v3.csv"):
        d = pd.read_csv(f"{T}/verificacao_v3.csv")
        tab(d, ["invariante", "valor", "limite", "ok"], ["Invariante", "Valor", "Limite", "Satisfeito"], "t_v3", spec="lrrr",
            fm={"valor": lambda x: fmt(x, 4) if abs(x) > 1e-3 else sci(x, 2), "limite": lambda x: fmt(x, 4) if abs(x) > 1e-3 else sci(x, 1)})
    # resultados
    if os.path.exists(f"{T}/res_comparacao_qualidade_igual.csv"):
        d = pd.read_csv(f"{T}/res_comparacao_qualidade_igual.csv")
        tab(d, ["controlador", "Tw_min", "T_fixa", "f_fixa", "margem_sensor", "T_sensor", "f_sensor", "ganho_pct"],
            ["Controlador", "$T_w^{\\min}$", "$T_{\\text{fixa}}$", "Falha", "Limiar", "$T_{\\text{sens.}}$", "Falha", "Ganho"], "t_comparacao", spec="lrrrrrrr",
            fm={c: (lambda x: fmt(x, 2)) for c in ["Tw_min", "T_fixa", "f_fixa", "margem_sensor", "T_sensor", "f_sensor", "ganho_pct"]})
    for r in ["T", "falha"]:
        if os.path.exists(f"{T}/res_efeitos_{r}.csv"):
            d = pd.read_csv(f"{T}/res_efeitos_{r}.csv").copy()
            d["ab"] = d.efeito.abs()
            d = d.sort_values("ab", ascending=False)
            u = 1 if r == "T" else 100
            tab(d, ["termo", "efeito", "ep", "t", "p", "sig"], ["Termo", "Efeito" + (" (s)" if r == "T" else " (p.p.)"), "EP", "$t$", "$p$", "Signif. 5\\%"],
                f"t_efeitos_{r}", spec="lrrrrr",
                fm={"efeito": lambda x, u=u: fmt(u * x, 3), "ep": lambda x, u=u: fmt(u * x, 3), "t": lambda x: fmt(x, 1),
                    "p": lambda x: ("$<10^{-3}$" if x < 1e-3 else fmt(x, 3))})
    if os.path.exists(f"{T}/res_fatorial_celulas.csv"):
        d = pd.read_csv(f"{T}/res_fatorial_celulas.csv")
        for c in "BC": d[c] = d[c].astype(int)
        tab(d, ["B", "C", "T", "T_dp", "falha", "T_ref"], ["B", "C", "$\\bar T$ (s)", "dp", "Falha (\\%)", "$T$ ref. (s)"], "t_celulas",
            spec="rrrrrr", fm={"B": lambda x: str(int(x)), "C": lambda x: str(int(x)), "T": lambda x: fmt(x, 2), "T_dp": lambda x: fmt(x, 2), "falha": lambda x: fmt(100 * x, 1), "T_ref": lambda x: fmt(x, 2)})


if __name__ == "__main__":
    main()
