#!/usr/bin/env python3
"""
Gerador do modelo Ptolemy II (MoML) do gantry de aquisicao de light field.

Arquitetura (cyber-fisica, no mesmo padrao do MS2):
   Planta (4 integradores, contexto continuo)  --xs,vs,xc-->  PeriodicSampler(Ts)
        ^                                                          |
        | ZeroOrderHold                                            v
        +-------------------- u <---------------------  Supervisor (EFSM discreta)

Uso:  gen_gantry.py SAIDA.xml [--cfg JSON] [--log ARQ] [--traj ARQ] [--ruido ARQ]
"""
import json
from xml.sax.saxutils import quoteattr
from moml import HEAD, prop, param, modal
from gantry_ref import DEFAULT


def port(name, d, extra=""):
    t = '<property name="input"/>' if d == "in" else '<property name="output"/>'
    return f'<port name="{name}" class="ptolemy.actor.TypedIOPort">{t}{extra}</port>\n'


def loc(x, y):
    return f'<property name="_location" class="ptolemy.kernel.util.Location" value="[{x}, {y}]"></property>\n'


def ent(name, cls, body="", at=None):
    return f'<entity name="{name}" class="{cls}">\n{body}{loc(*at) if at else ""}</entity>\n'


def expr_actor(name, expression, inputs, at):
    body = prop("expression", "ptolemy.kernel.util.StringAttribute", expression)
    body += "".join(port(p, "in") for p in inputs)
    return ent(name, "ptolemy.actor.lib.Expression", body, at)


def rel(name):
    return f'<relation name="{name}" class="ptolemy.actor.TypedIORelation"></relation>\n'


def lk(p, r):
    return f'<link port="{p}" relation="{r}"/>\n'


def planta(at):
    X = '<entity name="Planta" class="ptolemy.actor.TypedCompositeActor">\n'
    X += "".join(port(p, "in") for p in ["u", "w"]) + "".join(port(p, "out") for p in ["xs", "vs", "xc", "vc"])
    for n, y in [("Ivs", 60), ("Ixs", 140), ("Ivc", 240), ("Ixc", 320)]:
        X += ent(n, "ptolemy.domains.continuous.lib.Integrator", "", (420, y))
    X += expr_actor("Eas", "(u - cs*vs + k*(xc-xs) + ck*(vc-vs))/ms", ["u", "vs", "xs", "xc", "vc"], (230, 60))
    X += expr_actor("Eac", "(-k*(xc-xs) - ck*(vc-vs) + w)/mc", ["w", "xs", "xc", "vc", "vs"], (230, 240))
    for r in ["rU", "rW", "rXS", "rVS", "rXC", "rVC", "rAS", "rAC"]:
        X += rel(r)
    X += lk("u", "rU") + lk("Eas.u", "rU") + lk("w", "rW") + lk("Eac.w", "rW")
    X += lk("xs", "rXS") + lk("Ixs.state", "rXS") + lk("Eas.xs", "rXS") + lk("Eac.xs", "rXS")
    X += lk("vs", "rVS") + lk("Ivs.state", "rVS") + lk("Ixs.derivative", "rVS") + lk("Eas.vs", "rVS") + lk("Eac.vs", "rVS")
    X += lk("xc", "rXC") + lk("Ixc.state", "rXC") + lk("Eas.xc", "rXC") + lk("Eac.xc", "rXC")
    X += lk("vc", "rVC") + lk("Ivc.state", "rVC") + lk("Ixc.derivative", "rVC") + lk("Eas.vc", "rVC") + lk("Eac.vc", "rVC")
    X += lk("Eas.output", "rAS") + lk("Ivs.derivative", "rAS") + lk("Eac.output", "rAC") + lk("Ivc.derivative", "rAC")
    X += loc(*at) + "</entity>\n"
    return X


def supervisor(at):
    """EFSM. Expressoes recorrentes viram parametros nomeados do ModalModel (rotulos curtos no diagrama)."""
    # u e calculado com os valores PRE-transicao (r, rr), como na referencia Python
    U = "u = uPD(r, rr, xs, vs)"
    SETRR = "rr = rrN(r, rr)"
    T = [
        # ---- Mover
        ("m_chega", "Mover", "Assentar", "chegou(r, rr, xs, vs)", U, f"{SETRR}; tent = t; okIni = -1"),
        ("m_segue", "Mover", "Mover", "!chegou(r, rr, xs, vs)", U, SETRR),
        # ---- Assentar (espera fixa)
        ("a_fixa_ok", "Assentar", "Expor", "estrategia==0 && t-tent>=Tw-1e-9", U, f"{SETRR}; tent = t; emax = 0.0"),
        ("a_fixa_esp", "Assentar", "Assentar", "estrategia==0 && t-tent<Tw-1e-9", U, SETRR),
        # ---- Assentar (sensor)
        ("a_sens_ok", "Assentar", "Expor", "estrategia==1 && dentro(xc, r) && okIni>=0 && t-okIni>=Th-1e-9", U,
         f"{SETRR}; tent = t; emax = 0.0"),
        ("a_sens_ini", "Assentar", "Assentar", "estrategia==1 && dentro(xc, r) && okIni<0", U, f"{SETRR}; okIni = t"),
        ("a_sens_esp", "Assentar", "Assentar", "estrategia==1 && dentro(xc, r) && okIni>=0 && t-okIni<Th-1e-9", U, SETRR),
        ("a_sens_fora", "Assentar", "Assentar", "estrategia==1 && !dentro(xc, r)", U, f"{SETRR}; okIni = -1"),
        # ---- Expor
        ("e_fim", "Expor", "Fim", "t-tent>=Texp-1e-9 && kk>=nm", f"{U}; vista = emx(emax, xc, r); fim = true", SETRR),
        ("e_prox", "Expor", "Mover", "t-tent>=Texp-1e-9 && kk<nm", f"{U}; vista = emx(emax, xc, r)",
         f"{SETRR}; emax = 0.0; r = r + deltaProx(kk)*b; kk = kk+1; tent = t"),
        ("e_exp", "Expor", "Expor", "t-tent<Texp-1e-9", U, f"{SETRR}; emax = emx(emax, xc, r)"),
        # ---- Fim
        ("f_fim", "Fim", "Fim", "true", "u = 0.0", ""),
    ]
    vars_ = [("r", "((raster!=0 && (0%nc==nc-1)) ? (nc-1) : 1)*b"), ("rr", "0.0"), ("kk", "0"), ("tent", "0.0"),
             ("okIni", "-1"), ("emax", "0.0"),
             # expressoes derivadas (avaliadas sob demanda a cada disparo)
             ("rrN", "function(r:double, rr:double) (vref>0 ? rr + max(-vref*Ts, min(vref*Ts, r-rr)) : r)"),
             ("uPD", "function(r:double, rr:double, xs:double, vs:double) max(-Fmax, min(Fmax, Kp*(rrN(r,rr)-xs) - Kd*vs))"),
             ("chegou", "function(r:double, rr:double, xs:double, vs:double) abs(r-xs)<tolpos && abs(vs)<tolvel && abs(r-rr)<1e-12"),
             ("dentro", "function(xc:double, r:double) abs(xc-r)<tolcam"),
             ("emx", "function(emax:double, xc:double, r:double) max(emax, abs(xc-r))"),
             ("deltaProx", "function(kk:int) ((raster!=0 && ((kk+1)%nc==nc-1)) ? (nc-1) : 1)")]
    X = modal("Supervisor", at, ["xs", "vs", "xc", "t"], ["u", "vista", "fim"], vars_,
              [("Mover", (90, 260), True), ("Assentar", (330, 90), False), ("Expor", (590, 260), False), ("Fim", (330, 420), False)], T)
    # estado inicial pelo atributo do ModalModel (padrao do MS2)
    X = X.replace('<property name="_tableauFactory"', '<property name="initialStateName" class="ptolemy.kernel.util.StringAttribute" value="Mover"/>\n<property name="_tableauFactory"', 1)
    return X


def build(path, cfg=None, log=None, traj=None, ruido=None, visual=False, title="GantryLightField"):
    c = dict(DEFAULT)
    c.update(cfg or {})
    nm = c["nmoves"] if c["nmoves"] is not None else c["nc"] * c["nr"] - 1
    X = HEAD + f'<entity name="{title}" class="ptolemy.actor.TypedCompositeActor">\n'
    X += prop("Continuous Director", "ptolemy.domains.continuous.kernel.ContinuousDirector", "", (60, 30),
              prop("stopTime", "ptolemy.data.expr.Parameter", "100000.0") +
              prop("maxStepSize", "ptolemy.data.expr.Parameter", "Ts") +
              prop("errorTolerance", "ptolemy.data.expr.Parameter", str(c.get("tolsolver", 1e-9))) +
              prop("ODESolver", "ptolemy.data.expr.StringParameter", "ExplicitRK45Solver") +
              prop("initStepSize", "ptolemy.data.expr.Parameter", "Ts/10"))
    X += ('<property name="Nota" class="ptolemy.vergil.kernel.attributes.TextAttribute">'
          '<property name="text" class="ptolemy.kernel.util.StringAttribute" value="Gantry de aquisicao de light field (CPS hibrido)&#10;'
          'Planta de duas massas (estagio + camera flexivel) em tempo continuo;&#10;'
          'Supervisor = EFSM (Mover, Assentar, Expor, Fim) amostrada com periodo Ts + segurador de ordem zero."></property>' + loc(300, 30) + '</property>\n')
    X += ('<property name="_windowProperties" class="ptolemy.actor.gui.WindowPropertiesAttribute" value="{bounds={40, 40, 1500, 880}, maximized=false}"></property>\n'
          '<property name="_vergilSize" class="ptolemy.actor.gui.SizeAttribute" value="[1350, 740]"></property>\n')
    resumo = (f"Parametros (editar com duplo clique no fundo): ms={c['ms']} kg, mc={c['mc']} kg, k={c['k']} N/m, zeta={c['zeta']}, cs={c['cs']}, "
              f"Fmax={c['Fmax']} N; Kp={c['Kp']}, Kd={c['Kd']}; Ts={c['Ts']} s; passo b={c['b']} m; grade {c['nc']}x{c['nr']}; "
              f"raster={c['raster']} (1=raster, 0=serpentina); vref={c['vref']} m/s; estrategia={c['estrategia']} (0=espera fixa Tw={c['Tw']} s, 1=sensor, limiar {c['tolcam']} m); "
              f"Th={c['Th']} s; Texp={c['Texp']} s; sigw={c['sigw']} N")
    import textwrap
    resumo = textwrap.fill(resumo, 120)
    X += ('<property name="ParametrosChave" class="ptolemy.vergil.kernel.attributes.TextAttribute">'
          f'<property name="text" class="ptolemy.kernel.util.StringAttribute" value={quoteattr(resumo)}></property>' + loc(60, 130) + '</property>\n')
    # parametros
    ordem = ["ms", "mc", "k", "zeta", "cs", "Fmax", "Kp", "Kd", "Ts", "b", "nc", "nr", "raster", "vref", "estrategia",
             "Tw", "Th", "tolcam", "tolpos", "tolvel", "Texp", "sigw"]
    y = 90
    for i, n in enumerate(ordem):
        X += param(n, repr(c[n]) if isinstance(c[n], float) else c[n], (60 + 95 * (i % 8), y + 40 * (i // 8)), visible=False)
    X += param("ck", "2*zeta*sqrt(k*mc)", (60, 190), visible=False)
    X += param("nm", nm, (155, 190), visible=False)
    # blocos
    X += planta((300, 330))
    X += supervisor((820, 330))
    X += ent("Amostra", "ptolemy.domains.continuous.lib.PeriodicSampler",
             prop("samplePeriod", "ptolemy.data.expr.Parameter", "Ts"), (560, 330))
    X += ent("InstanteAmostra", "ptolemy.actor.lib.CurrentTime", "", (560, 440))
    X += ent("SeguraU", "ptolemy.domains.continuous.lib.ZeroOrderHold",
             prop("defaultValue", "ptolemy.data.expr.Parameter", "0.0"), (560, 230))
    X += ent("SeguraW", "ptolemy.domains.continuous.lib.ZeroOrderHold",
             prop("defaultValue", "ptolemy.data.expr.Parameter", "0.0"), (300, 230))
    if ruido:
        X += ent("LeW", "ptolemy.actor.lib.io.LineReader",
                 prop("fileOrURL", "ptolemy.actor.parameters.FilePortParameter", ruido), (60, 250))
        X += ent("ConvW", "ptolemy.actor.lib.conversions.StringToDouble", "", (170, 250))
    else:
        X += ent("ZeroW", "ptolemy.actor.lib.Const", prop("value", "ptolemy.data.expr.Parameter", "0.0"), (60, 250))
    X += ent("Parada", "ptolemy.actor.lib.Stop", "", (1020, 400))
    rels = ["r_u", "r_w", "r_wh", "r_uh", "r_xs", "r_vs", "r_xc", "r_xsS", "r_vsS", "r_xcS", "r_t", "r_vista", "r_fim", "r_trig", "r_wl"]
    X += "".join(rel(r) for r in rels)
    # ligacoes da planta e amostragem
    X += lk("Planta.xs", "r_xs") + lk("Amostra.input", "r_xs")
    X += lk("Planta.vs", "r_vs") + lk("Amostra.input", "r_vs")
    X += lk("Planta.xc", "r_xc") + lk("Amostra.input", "r_xc")
    X += lk("Amostra.output", "r_xsS") + lk("Amostra.output", "r_vsS") + lk("Amostra.output", "r_xcS")
    # Cada canal de saida precisa de seu proprio relation (canal i -> i)
    # (ligacoes de saida ordenadas: xsS, vsS, xcS)
    X += lk("Supervisor.xs", "r_xsS") + lk("Supervisor.vs", "r_vsS") + lk("Supervisor.xc", "r_xcS")
    X += lk("InstanteAmostra.trigger", "r_xsS") + lk("InstanteAmostra.output", "r_t") + lk("Supervisor.t", "r_t")
    X += lk("Supervisor.u", "r_u") + lk("SeguraU.input", "r_u") + lk("SeguraU.output", "r_uh") + lk("Planta.u", "r_uh")
    if ruido:
        X += lk("LeW.trigger", "r_xsS") + lk("LeW.output", "r_wl") + lk("ConvW.input", "r_wl") + lk("ConvW.output", "r_w")
    else:
        X += lk("ZeroW.trigger", "r_xsS") + lk("ZeroW.output", "r_w")
    X += lk("SeguraW.input", "r_w") + lk("SeguraW.output", "r_wh") + lk("Planta.w", "r_wh")
    X += lk("Supervisor.fim", "r_fim") + lk("Parada.input", "r_fim")
    X += lk("Supervisor.vista", "r_vista")
    # registro por vista
    if log:
        X += expr_actor("FormataVista", 'toString(time)+","+toString(e)', ["e"], (820, 470))
        X += ent("EscreveVista", "ptolemy.actor.lib.io.LineWriter",
                 prop("fileName", "ptolemy.actor.parameters.FilePortParameter", log), (1000, 470))
        X += rel("r_fv") + lk("FormataVista.e", "r_vista") + lk("FormataVista.output", "r_fv") + lk("EscreveVista.input", "r_fv")
    if traj:
        X += expr_actor("FormataTraj", 'toString(t)+","+toString(xs)+","+toString(xc)+","+toString(u)',
                        ["t", "xs", "xc", "u"], (820, 560))
        X += ent("EscreveTraj", "ptolemy.actor.lib.io.LineWriter",
                 prop("fileName", "ptolemy.actor.parameters.FilePortParameter", traj), (1000, 560))
        X += rel("r_ft") + lk("FormataTraj.t", "r_t") + lk("FormataTraj.xs", "r_xsS") + lk("FormataTraj.xc", "r_xcS")
        X += lk("FormataTraj.u", "r_u") + lk("FormataTraj.output", "r_ft") + lk("EscreveTraj.input", "r_ft")
    if visual:
        # variante para o Vergil: graficos de posicao (estagio e camera), forca e erro de vibracao da camera
        X += ent("GraficoPosicao", "ptolemy.actor.lib.gui.TimedPlotter",
                 prop("legend", "ptolemy.kernel.util.StringAttribute", "estagio xs, camera xc"), (1020, 260))
        X += ent("GraficoForca", "ptolemy.actor.lib.gui.TimedPlotter",
                 prop("legend", "ptolemy.kernel.util.StringAttribute", "forca u [N]"), (1020, 330))
        X += ent("GraficoErro", "ptolemy.actor.lib.gui.TimedPlotter",
                 prop("legend", "ptolemy.kernel.util.StringAttribute", "emax por vista [m]"), (1020, 560))
        X += rel("r_gp1") + rel("r_gp2") + rel("r_gu") + rel("r_ge")
        X += lk("GraficoPosicao.input", "r_xsS") + lk("GraficoPosicao.input", "r_xcS")
        X += lk("GraficoForca.input", "r_u") + lk("GraficoErro.input", "r_vista")
    X += "</entity>\n"
    open(path, "w").write(X)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("saida")
    ap.add_argument("--cfg", default="{}")
    ap.add_argument("--log")
    ap.add_argument("--traj")
    ap.add_argument("--ruido")
    ap.add_argument("--visual", action="store_true")
    a = ap.parse_args()
    build(a.saida, json.loads(a.cfg), a.log, a.traj, ruido=a.ruido, visual=a.visual)
