"""
q2b_probabilities_and_expectation_values.py: course script for the notebook
"Particle in a Box: Probabilities and Expectation Values".
Loaded in the notebook with:  %run q2b_probabilities_and_expectation_values.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

from scipy.integrate import trapezoid
import pandas as pd


def psi_box(n, x, L):
    """Normalized particle-in-a-box wavefunction for walls at 0 and L."""
    return np.sqrt(2 / L) * np.sin(n * np.pi * x / L)


def _x2_box(n, L):
    return L**2 * (1 / 3 - 1 / (2 * n**2 * np.pi**2))


def _p2_box(n, L):
    return (n * np.pi / L) ** 2


def _column(table, name):
    """A table column, or ... if the student hasn't filled it in."""
    return ... if any(v is ... for v in table[name]) else table[name]


# ---- explore_box_probability() ----
# Says only "more" or "less" than classical, so it can't be used to read off a homework answer.
_CODE_explore_box_probability = r'''
def _explore_box_probability_plot(n=1, x1=0.0, x2=0.25):
    x = np.linspace(0, 1, 2001)
    y = psi_box(n, x, 1.0) ** 2
    lo, hi = sorted([x1, x2])
    mask = (x >= lo) & (x <= hi)
    P = trapezoid(y[mask], x[mask]) if mask.sum() > 1 else 0.0
    classical = hi - lo
    if classical == 0:
        verdict = "choose a wider region"
    elif abs(P - classical) < 0.02 * classical:
        verdict = "about the same as classical"
    else:
        verdict = "less likely than classical" if P < classical else "more likely than classical"
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(x, y, "k-", lw=2, label=rf"$|\psi_{{{n}}}|^2$")
    ax.fill_between(x, y, where=mask, color="C0", alpha=0.4, label="region")
    ax.axhline(1, color="C3", ls="--", lw=1.5, label="classical")
    ax.set_xlabel(r"$x/L$"); ax.set_ylabel("probability density"); ax.set_ylim(0, 2.9)
    plot_note(ax, verdict, loc="upper left")
    ax.legend(loc="upper right", ncol=3, fontsize=11); plt.show()

interact(_explore_box_probability_plot, n=IntSlider(value=1, min=1, max=8),
         x1=FloatSlider(value=0.0, min=0, max=1, step=0.05), x2=FloatSlider(value=0.25, min=0, max=1, step=0.05));
'''

def explore_box_probability():
    _run_in_notebook(_CODE_explore_box_probability)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_value("P_total", P_total, 1.0, rtol=1e-3, hint="Integrate prob over the whole box. It must be 1 for a normalized state.")
check_value("P_middle", P_middle, 1 / 3 - np.sqrt(3) / (4 * np.pi), rtol=5e-3, hint="Integrate prob[region] over x[region].")
check_plot(ax, lines=1, shaded=True)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_expectation() ----
_CODE_explore_expectation = r'''
def _explore_expectation_plot(observable="x²", n=1):
    x = np.linspace(0, 1, 1501)
    psi = psi_box(n, x, 1.0)
    integrand, label = {"x": (x * psi**2, r"$x\,\psi^2$"), "x²": (x**2 * psi**2, r"$x^2\,\psi^2$"),
                        "p²": ((n * np.pi) ** 2 * psi**2, r"$-\psi\,\frac{d^2\psi}{dx^2}$")}[observable]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(x, psi**2, "k-", lw=2)
    ax1.set_xlabel(r"$x/L$"); ax1.set_ylabel(rf"$|\psi_{{{n}}}|^2$")
    ax2.plot(x, integrand, color="C0", lw=2)
    ax2.fill_between(x, integrand, color="C0", alpha=0.3)
    ax2.set_xlabel(r"$x/L$"); ax2.set_ylabel(label)
    if observable == "p²":
        ax2.set_ylim(0, 340)                       # fixed, so the areas can be compared
    symbol = {"x": r"$\langle x \rangle$", "x²": r"$\langle x^2 \rangle$", "p²": r"$\langle p^2 \rangle$ ($\hbar$ = 1)"}[observable]
    plot_note(ax2, symbol + " = shaded area", loc="upper left")
    plt.tight_layout(); plt.show()

interact(_explore_expectation_plot, observable=Dropdown(options=["x", "x²", "p²"], value="x²"),
         n=IntSlider(value=1, min=1, max=4));
'''

def explore_expectation():
    _run_in_notebook(_CODE_explore_expectation)


# ---- check_2_1() ----
def _on_box(f):
    """Turn f(psi, x) into a function of (n, L) that can be tested on box states."""
    def g(n, L):
        x = np.linspace(0, L, 4001)
        return f(psi_box(n, x, L), x)
    return g

_CODE_check_2_1 = r'''
check_function("expect_x2", _on_box(expect_x2), _x2_box, [(1, 1.0), (3, 2.0)], rtol=1e-3)
check_function("expect_p2", _on_box(expect_p2), _p2_box, [(1, 1.0), (3, 2.0)], rtol=5e-3, hint="Check the minus sign, and that you multiplied by psi before integrating.")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_2_2() ----
_CODE_check_2_2 = r'''
_n = np.array(table.index)
_dx, _dp = np.sqrt(_x2_box(_n, 1.0) - 0.25), np.sqrt(_p2_box(_n, 1.0))
check_value("Δx", _column(table, "Δx"), _dx, rtol=5e-3)
check_value("Δp", _column(table, "Δp"), _dp, rtol=5e-3)
check_value("ΔxΔp", _column(table, "ΔxΔp"), _dx * _dp, rtol=1e-2)
'''

def check_2_2():
    _run_in_notebook(_CODE_check_2_2)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
check_property("normalization", None if P is ... else abs(np.sum(P) - 1) < 1e-9,
               "the probabilities add up to 1.", "the probabilities don't add up to 1. Did you square the magnitudes?")
check_value("probabilities", P, [0.25, 0.25, 0.5])
check_value("<E>", E_avg, 5.75)
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- explore_measurement() ----
_CODE_explore_measurement = r'''
def _explore_measurement_plot(N=10):
    if P is ...:
        print("[To do] Finish Exercise 3.1 first, then run this cell again."); return
    outcomes = np.random.default_rng(1).choice(E_levels, size=N, p=P / P.sum())
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    pos = np.arange(len(E_levels))
    ax1.bar(pos - 0.2, P, 0.4, label=r"predicted $|c_n|^2$")
    ax1.bar(pos + 0.2, [(outcomes == e).mean() for e in E_levels], 0.4, label="measured fraction")
    ax1.set_xticks(pos); ax1.set_xticklabels([rf"{e} $E_1$" for e in E_levels]); ax1.set_ylim(0, 1)
    ax1.set_xlabel("measured energy"); ax1.set_ylabel("probability"); ax1.legend(loc="upper right")
    k = np.arange(1, N + 1)
    ax2.plot(k, outcomes, "k.", alpha=0.4, label="single measurements")
    ax2.plot(k, np.cumsum(outcomes) / k, "C1-", lw=2, label="running average")
    ax2.axhline(np.sum(P * E_levels), color="C0", ls="--", lw=2, label=r"$\langle E \rangle$")
    ax2.set_xscale("log"); ax2.set_ylim(0, 13); ax2.set_xlabel("number of measurements"); ax2.set_ylabel(r"energy ($E_1$)")
    ax2.legend(loc="upper right", ncol=2, fontsize=11)
    plt.tight_layout(); plt.show()

interact(_explore_measurement_plot, N=IntSlider(value=10, min=1, max=5000));
'''

def explore_measurement():
    _run_in_notebook(_CODE_explore_measurement)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q2b"] = [
    quiz_number("For the n = 4 state of a box from 0 to L, what is the probability of finding the particle between x = 0 and x = 0.10 L?"),
    quiz_number("What is ΔxΔp for the n = 6 state, in units of ħ?"),
    quiz_number("A state has c₁ = 0.60 and c₂ = 0.80i, with energies E₁ and 4E₁. What is the average energy, in units of E₁?"),
    quiz_choice("A normalized state contains φ₃ with the coefficient (1 − 2i)/3. What is the probability of measuring E₃?", "1/9", "1/3", "5/9", "√5/3"),
]
