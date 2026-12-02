#!/usr/bin/env python3
"""Gera os modelos Ptolemy II de entrega em model/ptolemy/ (abrir no Vergil: $PTII/bin/vergil modelo.xml)."""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_gantry
from gantry_ref import DEFAULT

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
M = f"{RAIZ}/model/ptolemy"
os.makedirs(M, exist_ok=True)
nominal = dict(DEFAULT, nc=5, nr=5, sigw=0.0)      # sem ruido: nao precisa de arquivo de perturbacao
# visual: graficos (TimedPlotter) para o Vergil e prints do relatorio; grade 5x5
gen_gantry.build(f"{M}/GantryLightField_visual.xml", nominal, log="log_vistas.csv", visual=True, title="GantryLightField_visual")
# lote: sem graficos; grade 15x15 completa
gen_gantry.build(f"{M}/GantryLightField_lote_15x15.xml", dict(DEFAULT, sigw=0.0), log="log_vistas_15x15.csv", title="GantryLightField_lote")
print("modelos gerados em", M)
