"""
t1_gas_laws.py: course script for Notebook T1, "Ideal and Real Gases".
Loaded in the notebook with:  %run t1_gas_laws.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
R = 0.08314   # gas constant in L·bar/(mol·K)

# van der Waals constants: a in L²·bar/mol², b in L/mol
VDW = pd.DataFrame({
    "a": [0.0346, 0.208, 1.355, 1.370, 1.382, 3.640, 5.537, 2.303, 4.225],
    "b": [0.0238, 0.01672, 0.0320, 0.0387, 0.03186, 0.04267, 0.0305, 0.0431, 0.0371],
}, index=["He", "Ne", "Ar", "N2", "O2", "CO2", "H2O", "CH4", "NH3"])


def _P_ideal(V, T):
    return R * T / V


def _P_vdw(V, T, a, b):
    return R * T / (V - b) - a / V**2


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("P_ideal", P_ideal, _P_ideal, [(1.0, 300.0), (24.79, 298.15)])
check_function("P_vdw", P_vdw, _P_vdw, [(1.0, 300.0, 3.640, 0.04267), (0.2, 250.0, 1.370, 0.0387)], hint="Check the parentheses around V - b.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_vdw() ----
_CODE_explore_vdw = r'''
def _explore_vdw_plot(gas="CO2", T=350):
    a, b = VDW.loc[gas]
    V = np.linspace(1.3 * b, 0.8, 1200)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(V, _P_ideal(V, T), "--", color="0.5", lw=2, label="ideal gas")
    ax.plot(V, _P_vdw(V, T, a, b), lw=2.5, label="van der Waals")
    ax.axvline(b, color="C3", ls=":", label="V = b")
    top = 3 * a / (27 * b**2)
    ax.set_xlim(0, 0.8); ax.set_ylim(-0.3 * top, 2 * top); ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("V (L, for 1 mol)"); ax.set_ylabel("P (bar)"); ax.legend(loc="upper right")
    plot_note(ax, f"a = {a} L² bar mol⁻²\nb = {b} L mol⁻¹", loc="lower right"); plt.show()

interact(_explore_vdw_plot, gas=Dropdown(options=list(VDW.index), value="CO2"), T=IntSlider(value=350, min=20, max=900, step=10, description="T (K)"));
'''

def explore_vdw():
    _run_in_notebook(_CODE_explore_vdw)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
for _g in ("N2", "CO2"):
    _P = _P_vdw(table["V (L)"], 300.0, *VDW.loc[_g])
    check_column(table, f"P {_g}", _P)
    check_column(table, f"Z {_g}", _P * table["V (L)"] / (R * 300.0), hint="Z = PV/RT for one mole.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_Z() ----
_CODE_explore_Z = r'''
def _explore_Z_plot(gas="N2", T=300):
    a, b = VDW.loc[gas]
    V = np.geomspace(1.15 * b, 60, 6000)
    P = _P_vdw(V, T, a, b)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.axhline(1, color="k", ls="--", label="ideal gas")
    ax.plot(P, P * V / (R * T), lw=2.5, label=f"{chem(gas)}, {T} K")
    ax.set_xlim(0, 600); ax.set_ylim(0, 2.2); ax.set_xlabel("P (bar)"); ax.set_ylabel("Z"); ax.legend(loc="upper left"); plt.show()

interact(_explore_Z_plot, gas=Dropdown(options=["He", "N2", "CO2", "NH3"], value="N2"), T=IntSlider(value=300, min=150, max=1200, step=25, description="T (K)"));
'''

def explore_Z():
    _run_in_notebook(_CODE_explore_Z)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["T1"] = [
    quiz_number("One mole of ammonia (NH3) is in a 0.500 L container at 450 K. What is its van der Waals pressure, in bar?"),
    quiz_number("One mole of a gas has a volume of 0.300 L at 350 K and 75.0 bar. What is its compressibility factor Z?"),
    quiz_choice("A gas has Z = 0.80. What does this say about it?", "Repulsions dominate and its pressure is higher than ideal",
                "Attractions dominate and its pressure is lower than ideal", "It behaves ideally", "Its molecules have no volume"),
    quiz_choice("In which conditions does a real gas behave most like an ideal gas?", "High pressure and low temperature",
                "High pressure and high temperature", "Low pressure and low temperature", "Low pressure and high temperature"),
]
