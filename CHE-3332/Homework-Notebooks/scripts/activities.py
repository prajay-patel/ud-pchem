"""
activities.py: course script for Notebook 05b, "Real Solutions: Activities".
Loaded in the notebook with:  %run activities.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

# Vapor pressures over acetone (A) / chloroform (C) mixtures at 35 °C (Atkins, Physical Chemistry)
AC = pd.DataFrame({"xC": [0.0, 0.20, 0.40, 0.60, 0.80, 1.0], "PC (kPa)": [0.0, 4.7, 11.0, 18.9, 26.7, 36.4],
                   "PA (kPa)": [46.3, 33.3, 23.3, 12.3, 4.9, 0.0]})


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_value("PC_pure (kPa)", PC_pure, 36.4)
check_value("PA_pure (kPa)", PA_pure, 46.3)
check_column(AC, "P total (kPa)", AC["PC (kPa)"] + AC["PA (kPa)"])
check_plot(ax, lines=5)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_xc, _pc, _pa = mix["xC"], mix["PC (kPa)"], mix["PA (kPa)"]
check_column(mix, "aC", _pc / 36.4)
check_column(mix, "gamma C", _pc / 36.4 / _xc, hint="Divide the activity by the mole fraction.")
check_column(mix, "gamma A", _pa / 46.3 / (1 - _xc), hint="The mole fraction of acetone is 1 - xC.")
check_value("K_C (kPa)", K_C, 23.5, hint="The slope from the origin to the point at xC = 0.20.")
check_column(mix, "gamma C (Henry)", _pc / 23.5 / _xc, hint="Use K_C in place of the pure vapor pressure.")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_colligative() ----
_CODE_explore_colligative = r'''
def _explore_colligative_plot(x_solute=0.10):
    R, Tm, Tb = 8.314462618, 273.15, 373.15
    T = np.linspace(230, 410, 9001)
    solid, pure, gas = -41.0 * (T - Tm), -63.0 * (T - Tm), -63.0 * (Tb - Tm) - 172.0 * (T - Tb)
    sol = pure + R * T * np.log(1 - x_solute)
    Tf, Tbn = T[abs(sol - solid).argmin()], T[abs(sol - gas).argmin()]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(T, solid / 1e3, color="C0", lw=2.5, label="solid (pure solvent)")
    ax.plot(T, pure / 1e3, ":", color="C2", lw=2, label="pure liquid")
    ax.plot(T, sol / 1e3, color="C2", lw=2.5, label="liquid solution")
    ax.plot(T, gas / 1e3, color="C3", lw=2.5, label="gas (pure solvent)")
    for t in (Tf, Tbn):
        ax.axvline(t, color="k", ls="--", lw=1)
    ax.set_xlabel("T (K)"); ax.set_ylabel(r"$\mu$ of the solvent (kJ/mol)"); ax.set_ylim(-14, 4); ax.legend(loc="lower left")
    plot_note(ax, f"freezing point: {Tf - Tm:+.1f} K\nboiling point: {Tbn - Tb:+.1f} K", loc="upper right"); plt.show()

interact(_explore_colligative_plot, x_solute=FloatSlider(value=0.10, min=0, max=0.3, step=0.01, description="x solute"));
'''

def explore_colligative():
    _run_in_notebook(_CODE_explore_colligative)


# ---- explore_partial_molar() ----
_CODE_explore_partial_molar = r'''
def _explore_partial_molar_plot(x2=0.30, a=-4.0):
    V1, V2 = 18.07, 58.68
    x = np.linspace(0, 1, 300)
    Vm = lambda q: (1 - q) * V1 + q * V2 + q * (1 - q) * a
    slope = V2 - V1 + a * (1 - 2 * x2)
    ends = [Vm(x2) - x2 * slope, Vm(x2) + (1 - x2) * slope]
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(x, Vm(x), lw=2.5, label="mixture"); ax.plot([0, 1], [V1, V2], ":", color="0.5", lw=2, label="ideal")
    ax.plot([0, 1], ends, "C3-o", label="tangent line"); ax.plot(x2, Vm(x2), "ko", ms=9)
    ax.set_xlabel("$x_2$ (ethanol)"); ax.set_ylabel("$V_m$ (cm$^3$/mol)"); ax.legend(loc="lower right")
    plot_note(ax, f"water: {ends[0]:.2f} (pure {V1})\nethanol: {ends[1]:.2f} (pure {V2})", loc="upper left"); plt.show()

interact(_explore_partial_molar_plot, x2=FloatSlider(value=0.30, min=0, max=1, step=0.05), a=FloatSlider(value=-4.0, min=-8, max=4, step=1));
'''

def explore_partial_molar():
    _run_in_notebook(_CODE_explore_partial_molar)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
_nE, _nW = 46.0 / 46.07, 54.0 / 18.015
check_value("V_ethanol (cm³/mol)", V_ethanol, (107.0 - _nW * 17.8) / _nE, rtol=2e-3, hint="Subtract the water's share of the volume first.")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["05b"] = [
    quiz_number("The vapor pressure of B over a solution is 18.0 kPa, and pure B has a vapor pressure of 42.0 kPa. What is the activity of B (Raoult's law basis)?"),
    quiz_number("The mole fraction of B in that solution is 0.55. What is its activity coefficient?"),
    quiz_choice("A component has an activity coefficient of 1.3 (Raoult's law basis). How does its vapor pressure compare with Raoult's law?",
                "It is lower", "It is the same", "It is higher", "It can't be determined"),
    quiz_choice("What does an activity coefficient on the Raoult's law basis approach as the component becomes nearly pure?",
                "0", "1", "The Henry's law constant", "Infinity"),
]
