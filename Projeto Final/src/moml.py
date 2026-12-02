#!/usr/bin/env python3
"""Funcoes auxiliares para gerar MoML (Ptolemy II) por programa."""
import sys
from xml.sax.saxutils import quoteattr

HEAD = """<?xml version="1.0" standalone="no"?>
<!DOCTYPE entity PUBLIC "-//UC Berkeley//DTD MoML 1//EN"
    "http://ptolemy.eecs.berkeley.edu/xml/dtd/MoML_1.dtd">
"""


def prop(name, cls, value, loc=None, extra=""):
    v = f' value={quoteattr(str(value))}' if value != "" else ""
    s = f'<property name="{name}" class="{cls}"{v}>'
    if loc:
        s += f'<property name="_location" class="ptolemy.kernel.util.Location" value="[{loc[0]}, {loc[1]}]"></property>'
    return s + extra + "</property>\n"


def param(name, value, loc=None, visible=True):
    if not visible:
        loc = None          # sem _location o Vergil nao desenha o parametro no diagrama
    extra = ('<property name="_editorFactory" class="ptolemy.vergil.toolbox.VisibleParameterEditorFactory"></property>'
             if visible else "")
    return prop(name, "ptolemy.data.expr.Parameter", value, loc, extra)


def actor(name, cls, props="", loc=None, inport=None, outdouble=False):
    s = f'<entity name="{name}" class="{cls}">\n{props}'
    if inport:
        s += f'<port name="{inport}" class="ptolemy.actor.TypedIOPort"><property name="input"/></port>\n'
    if outdouble:
        s += '<port name="output" class="ptolemy.actor.TypedIOPort"><property name="output"/><property name="_type" class="ptolemy.actor.TypeAttribute" value="double"/></port>\n'
    if loc:
        s += f'<property name="_location" class="ptolemy.kernel.util.Location" value="[{loc[0]}, {loc[1]}]"></property>\n'
    return s + "</entity>\n"


def mport(name, direction, cls="ptolemy.domains.modal.modal.ModalPort"):
    d = '<property name="input"/>' if direction == "in" else '<property name="output"/>'
    return f'<port name="{name}" class="{cls}">{d}</port>\n'


def transition(name, guard, out="", sets="", angle=0.0, gamma=0.0):
    s = f'<relation name="{name}" class="ptolemy.domains.modal.kernel.Transition">\n'
    s += f'<property name="guardExpression" class="ptolemy.kernel.util.StringAttribute" value={quoteattr(guard)}></property>\n'
    if out:
        s += f'<property name="outputActions" class="ptolemy.domains.modal.kernel.OutputActionsAttribute" value={quoteattr(out)}></property>\n'
    if sets:
        s += f'<property name="setActions" class="ptolemy.domains.modal.kernel.CommitActionsAttribute" value={quoteattr(sets)}></property>\n'
    s += f'<property name="exitAngle" class="ptolemy.data.expr.Parameter" value="{angle}"></property>\n'
    s += f'<property name="gamma" class="ptolemy.data.expr.Parameter" value="{gamma}"></property>\n'
    s += '<property name="reset" class="ptolemy.data.expr.Parameter" value="false"></property>\n</relation>\n'
    return s


def state(name, loc, initial=False):
    s = f'<entity name="{name}" class="ptolemy.domains.modal.kernel.State">\n'
    if initial:
        s += '<property name="isInitialState" class="ptolemy.data.expr.Parameter" value="true"></property>\n'
    s += f'<property name="_location" class="ptolemy.kernel.util.Location" value="[{loc[0]}, {loc[1]}]"></property>\n</entity>\n'
    return s


def modal(name, loc, inputs, outputs, variables, states, transitions):
    """ModalModel (EFSM) sem refinamentos.
    states: [(nome, (x,y), inicial)]; transitions: [(nome, origem, destino, guarda, saida, set)]"""
    s = f'<entity name="{name}" class="ptolemy.domains.modal.modal.ModalModel">\n'
    s += '<property name="_tableauFactory" class="ptolemy.vergil.modal.modal.ModalTableauFactory"></property>\n'
    for v, val in variables:
        s += param(v, val, visible=False)
    for p in inputs:
        s += mport(p, "in")
    for p in outputs:
        s += mport(p, "out")
    s += '<entity name="_Controller" class="ptolemy.domains.modal.modal.ModalController">\n'
    for p in inputs:
        s += mport(p, "in", "ptolemy.domains.modal.modal.RefinementPort")
    for p in outputs:
        s += ('<port name="%s" class="ptolemy.domains.modal.modal.RefinementPort">'
              '<property name="input"/><property name="output"/></port>\n' % p)
    for (sn, sl, ini) in states:
        s += state(sn, sl, ini)
    links = ""
    for (tn, src, dst, g, o, st) in transitions:
        s += transition(tn, g, o, st)
        links += f'<link port="{src}.outgoingPort" relation="{tn}"/>\n<link port="{dst}.incomingPort" relation="{tn}"/>\n'
    s += links + "</entity>\n"
    for p in inputs + outputs:
        s += f'<relation name="rel_{p}" class="ptolemy.actor.TypedIORelation"></relation>\n'
    for p in inputs + outputs:
        s += f'<link port="{p}" relation="rel_{p}"/>\n<link port="_Controller.{p}" relation="rel_{p}"/>\n'
    return s + f'<property name="_location" class="ptolemy.kernel.util.Location" value="[{loc[0]}, {loc[1]}]"></property>\n</entity>\n'


