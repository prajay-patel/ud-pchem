"""
eutectics.py: course script for Notebook 06b, "Eutectics".
Loaded in the notebook with:  %run eutectics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.optimize import brentq

R_GAS = 8.314462618         # J mol^-1 K^-1
TM_BI, DH_BI = 544.5, 11.30e3    # melting point (K) and enthalpy of fusion (J/mol)
TM_CD, DH_CD = 594.2, 6.19e3


def _liq(T, Tm, dH):
    return np.exp(-dH / R_GAS * (1 / T - 1 / Tm))

_TE = brentq(lambda T: _liq(T, TM_BI, DH_BI) + _liq(T, TM_CD, DH_CD) - 1, 300, 540)
_XE = _liq(_TE, TM_CD, DH_CD)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("liquidus_x", liquidus_x, _liq, [(500.0, 544.5, 11.30e3), (550.0, 594.2, 6.19e3)], hint="At T = Tm the result must be 1.")
_T = table["T (K)"]
check_column(table, "x Bi", _liq(_T, TM_BI, DH_BI))
check_column(table, "x Cd", _liq(_T, TM_CD, DH_CD))
check_value("Te (K)", Te, _TE, rtol=3e-3, hint="At the eutectic, one liquid is on both curves, so x Bi + x Cd = 1.")
check_value("xe (Cd)", xe, _XE, rtol=1e-2)
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_cooling() ----
_CODE_explore_cooling = r'''
def _solids(T, x):
    """Moles of solid Bi and solid Cd per mole of alloy, just above or below T."""
    if T < _TE:
        return 1 - x, x
    xl = _liq(T, TM_CD, DH_CD) if T < TM_CD else 1.0
    if x > xl:
        return 0.0, (x - xl) / (1 - xl)
    xl = 1 - _liq(T, TM_BI, DH_BI) if T < TM_BI else 0.0
    return ((xl - x) / xl, 0.0) if x < xl else (0.0, 0.0)

def _explore_cooling_plot(x_Cd=0.80):
    T = np.concatenate([np.linspace(650, _TE + 1e-6, 1500), np.linspace(_TE - 1e-6, 350, 300)])
    s = np.array([_solids(t, x_Cd) for t in T])
    time = -(30.0 * T - DH_BI * s[:, 0] - DH_CD * s[:, 1]) / 30.0      # heat removed at a constant rate
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))
    Tb, Tc = np.linspace(_TE, TM_BI, 200), np.linspace(_TE, TM_CD, 200)
    ax1.plot(1 - _liq(Tb, TM_BI, DH_BI), Tb, lw=2.5, color="C4", label="solid Bi forms")
    ax1.plot(_liq(Tc, TM_CD, DH_CD), Tc, lw=2.5, color="C2", label="solid Cd forms")
    ax1.axhline(_TE, color="k", lw=1.5); ax1.axvline(x_Cd, color="C3", ls="--")
    ax1.text(0.5, 545, "liquid", ha="center"); ax1.text(0.5, 370, "solid Bi + solid Cd", ha="center")
    ax1.set_xlim(0, 1); ax1.set_xlabel("$x_{Cd}$"); ax1.set_ylabel("T (K)"); ax1.legend(loc="upper center")
    ax2.plot(time - time[0], T, lw=2.5, color="C3"); ax2.axhline(_TE, color="k", lw=0.8, ls=":")
    ax2.set_xlabel("time"); ax2.set_ylabel("T (K)"); ax2.set_xticks([])
    for a in (ax1, ax2):
        a.set_ylim(350, 650)
    plt.tight_layout(); plt.show()

interact(_explore_cooling_plot, x_Cd=FloatSlider(value=0.80, min=0.0, max=1.0, step=0.05, description="x Cd"));
'''

def explore_cooling():
    _run_in_notebook(_CODE_explore_cooling)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_value("T_first (K)", T_first, 1 / (1 / TM_CD - R_GAS * np.log(0.80) / DH_CD), rtol=3e-3, hint="Which metal freezes first when the liquid is rich in Cd?")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["06b"] = [
    quiz_number("A Bi-Cd liquid with x_Bi = 0.80 is cooled. At what temperature does solid first appear, in K?"),
    quiz_number("What is the mole fraction of Cd in a liquid that is in equilibrium with solid Cd at 500 K?"),
    quiz_choice("A Bi-Cd liquid with x_Cd = 0.30 is cooled. What forms first?", "Solid Bi", "Solid Cd", "Both solids together", "A solid solution"),
    quiz_choice("Which sample has the longest flat section (halt) at the eutectic temperature on its cooling curve?",
                "Pure Bi", "Pure Cd", "The eutectic mixture", "All samples are the same"),
]
