"""
ideal_solutions.py: course script for Notebook 05, "Ideal Solutions and Azeotropes".
Loaded in the notebook with:  %run ideal_solutions.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.optimize import brentq

P1s, P2s = 139.0, 392.0     # vapor pressures of toluene (1) and benzene (2) at 60 °C, Torr


def _P(x1, P1s, P2s):
    return x1 * P1s + (1 - x1) * P2s


def _y(x1, P1s, P2s):
    return x1 * P1s / _P(x1, P1s, P2s)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_tests = [(0.40, 139, 392), (0.75, 295, 439), (0.1, 50, 80)]
check_function("P_total", P_total, _P, _tests)
check_function("y1", y1, _y, _tests, hint="The vapor mole fraction is the partial pressure divided by the total pressure.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_lever() ----
_CODE_explore_lever = r'''
def _explore_lever_plot(P=250, z=0.40):
    x = np.linspace(0, 1, 300)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(x, _P(x, P1s, P2s), lw=2.5, color="C0", label="liquid line")
    ax.plot(_y(x, P1s, P2s), _P(x, P1s, P2s), lw=2.5, color="C3", label="vapor line")
    ax.axvline(z, color="0.5", ls=":")
    xl = (P - P2s) / (P1s - P2s)
    yl = xl * P1s / P
    if P >= _P(z, P1s, P2s):
        note = "all liquid"
    elif z <= yl:
        note = "all vapor"
    else:
        note = "liquid and vapor"
        ax.plot([xl, yl], [P, P], "k-", lw=1.5)
        ax.plot([xl], [P], "o", color="C0", ms=11); ax.plot([yl], [P], "o", color="C3", ms=11)
    ax.plot(z, P, "ks", ms=9, label="overall composition")
    ax.set_xlabel("mole fraction of toluene"); ax.set_ylabel("P (Torr)"); ax.set_xlim(0, 1); ax.set_ylim(120, 410)
    ax.legend(loc="upper right"); plot_note(ax, note, loc="lower left"); plt.show()

interact(_explore_lever_plot, P=IntSlider(value=250, min=130, max=400, step=5, description="P (Torr)"),
         z=FloatSlider(value=0.40, min=0.05, max=0.95, step=0.05, description="overall z"));
'''

def explore_lever():
    _run_in_notebook(_CODE_explore_lever)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_x = (220 - P2s) / (P1s - P2s); _yv = _x * P1s / 220
check_value("x_liq", x_liq, _x, rtol=2e-3, hint="Solve the total-pressure equation for x1.")
check_value("y_vap", y_vap, _yv, rtol=2e-3)
check_column(table, "fraction liquid", (table["z"] - _yv) / (_x - _yv), rtol=5e-3, hint="At z = x_liq everything is liquid.")
check_column(table, "fraction vapor", (_x - table["z"]) / (_x - _yv), rtol=5e-3)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_azeotrope() ----
def _bubble(x1, A, Tb=(350.0, 370.0), dH=32e3):
    """Boiling temperature (K, 1 atm) and vapor composition for ln(gamma1) = A x2^2, ln(gamma2) = A x1^2."""
    a = [x1 * np.exp(A * (1 - x1) ** 2), (1 - x1) * np.exp(A * x1**2)]
    p = lambda T: [ai * np.exp(-dH / 8.314462618 * (1 / T - 1 / t)) for ai, t in zip(a, Tb)]
    T = brentq(lambda T: sum(p(T)) - 1, 200, 600)
    return T, p(T)[0]

_CODE_explore_azeotrope = r'''
def _explore_azeotrope_plot(A=0.0, x_start=0.10):
    x = np.linspace(0, 1, 201)
    T, y = np.array([_bubble(xi, A) for xi in x]).T
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(x, T, lw=2.5, color="C0", label="liquid line")
    ax.plot(y, T, lw=2.5, color="C3", label="vapor line")
    xi = x_start
    for step in range(12):
        Ti, yi = _bubble(xi, A)
        ax.plot([xi, yi, yi], [Ti, Ti, _bubble(yi, A)[0]], "k-", lw=1.2, label="distillation steps" if step == 0 else None)
        if abs(yi - xi) < 1e-3:
            break
        xi = yi
    ax.set_xlabel("mole fraction of component 1"); ax.set_ylabel("T (K)"); ax.set_xlim(0, 1); ax.legend(loc="best")
    plot_note(ax, f"A = {A:g}\nafter {step + 1} steps: x = {xi:.2f}", loc="lower left"); plt.show()

interact(_explore_azeotrope_plot, A=FloatSlider(value=0.0, min=-2, max=1.8, step=0.2),
         x_start=FloatSlider(value=0.10, min=0.05, max=0.95, step=0.05, description="x start"));
'''

def explore_azeotrope():
    _run_in_notebook(_CODE_explore_azeotrope)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["05"] = [
    quiz_number("An ideal solution has x₁ = 0.35, P₁* = 120 Torr and P₂* = 310 Torr. What is its total vapor pressure, in Torr?"),
    quiz_number("For the same solution, what is the mole fraction of component 1 in the vapor?"),
    quiz_number("A sample with overall mole fraction z = 0.30 splits into a liquid with x = 0.20 and a vapor with y = 0.60. What fraction of the moles is liquid?"),
    quiz_choice("A liquid with x₁ = 0.42 boils and gives a vapor with y₁ = 0.42. What does this tell you?",
                "The mixture is an azeotrope", "The mixture is ideal", "Component 1 is not volatile", "One more distillation will give pure component 1"),
]
