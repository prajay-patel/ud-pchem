"""
t2_work_and_expansion.py: course script for Notebook T2, "Work and Expansion".
Loaded in the notebook with:  %run t2_work_and_expansion.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

R = 8.314462618         # J mol^-1 K^-1


def _w_rev(n, T, V1, V2):
    return -n * R * T * np.log(V2 / V1)


def _w_ext(P_ext, V1, V2):
    return -P_ext * (V2 - V1) * 1e-3


def _w_stages(n, T, V1, V2, stages):
    V = np.linspace(V1, V2, stages + 1)
    return sum(_w_ext(n * R * T / (Vb * 1e-3), Va, Vb) for Va, Vb in zip(V[:-1], V[1:]))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("w_constant", w_constant, _w_ext, [(1.0e5, 10.0, 12.0), (2.5e4, 5.0, 1.0)], hint="Convert the volume change from L to m³.")
check_function("w_reversible", w_reversible, _w_rev, [(1.0, 300.0, 10.0, 30.0), (0.5, 400.0, 5.0, 2.0)], hint="np.log is the natural logarithm.")
check_value("w_one (J)", w_one, _w_ext(1.0 * R * 300 / 30e-3, 10, 30), hint="The external pressure equals the final pressure of the gas, nRT/V2.")
check_value("w_rev (J)", w_rev, _w_rev(1.0, 300.0, 10.0, 30.0))
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_work() ----
_CODE_explore_work = r'''
def _explore_work_plot(stages=1, V2=30):
    n, T, V1 = 1.0, 300.0, 10.0
    V = np.linspace(V1, V2, 400)
    P = lambda v: n * R * T / (v * 1e-3) / 1e5
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(V, P(V), "k-", lw=2.5, label="reversible path")
    steps = np.linspace(V1, V2, stages + 1)
    for q, (va, vb) in enumerate(zip(steps[:-1], steps[1:])):
        ax.fill_between([va, vb], 0, P(vb), color="C0", alpha=0.35, edgecolor="C0", label="work in stages" if q == 0 else None)
    ax.set_xlabel("V (L)"); ax.set_ylabel("P (bar)"); ax.set_ylim(0, 2.8); ax.legend(loc="lower left")
    plot_note(ax, f"in stages: w = {_w_stages(n, T, V1, V2, stages):.0f} J\nreversible: w = {_w_rev(n, T, V1, V2):.0f} J"); plt.show()

interact(_explore_work_plot, stages=IntSlider(value=1, min=1, max=40, description="stages"), V2=IntSlider(value=30, min=12, max=40, step=2, description="V2 (L)"));
'''

def explore_work():
    _run_in_notebook(_CODE_explore_work)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_N = table["stages"]
_w = np.array([_w_stages(1.0, 300.0, 10.0, 30.0, int(s)) for s in _N])
check_function("w_stages", w_stages, _w_stages, [(1.0, 300.0, 10.0, 30.0, 1), (1.0, 300.0, 10.0, 30.0, 4), (2.0, 350.0, 5.0, 8.0, 3)],
               hint="Each stage works against the pressure the gas has at the end of that stage.")
check_column(table, "w (J)", _w)
check_column(table, "percent of reversible", 100 * _w / _w_rev(1.0, 300.0, 10.0, 30.0))
check_plot(ax, lines=2)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["T2"] = [
    quiz_number("A gas expands from 4.00 L to 9.00 L against a constant external pressure of 0.800 bar. What is w, in J? Include the sign."),
    quiz_number("0.500 mol of an ideal gas is compressed reversibly from 12.0 L to 3.00 L at 350 K. What is w, in J? Include the sign."),
    quiz_choice("An ideal gas expands isothermally between the same two volumes in one stage and reversibly. Which expansion takes in more heat?",
                "The one-stage expansion", "The reversible expansion", "Both take in the same heat", "Neither takes in heat"),
    quiz_choice("What does the area under a reversible path on a P-V diagram represent?", "The heat released", "The work done by the gas", "The change in internal energy", "The change in temperature"),
]
