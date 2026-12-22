"""
kinetics_rate_laws.py: course script for Notebook 01, "Rate Laws: Half-Lives, Lifetimes and Reaction Order".
Loaded in the notebook with:  %run kinetics_rate_laws.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd

# "Experimental" data: NO2(g) -> NO(g) + 1/2 O2(g) at 300 °C (simulated, 1% noise)
_t = np.arange(0, 1001, 100, dtype=float)
DATA = pd.DataFrame({"t (s)": _t, "[NO2] (M)": np.round(
    0.0100 / (1 + 0.54 * 0.0100 * _t) * (1 + 0.01 * np.random.default_rng(42).standard_normal(_t.size)), 6)})


def _A_integrated(t, A0, k, order):
    if order == 0:
        return np.clip(A0 - k * t, 0, None)
    if order == 1:
        return A0 * np.exp(-k * t)
    return A0 / (1 + k * A0 * t)


def _column(table, name):
    """A table column, or ... if the student hasn't filled it in."""
    return ... if name not in table or any(v is ... for v in table[name]) else table[name]


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("B_first", B_first, lambda t, A0, k: A0 * (1 - np.exp(-k * t)),
               [(10.0, 1.0, 0.08), (0.0, 1.0, 0.08), (50.0, 2.0, 0.03)], hint="Use conservation of mass: [A] + [B] = [A]0.")
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_halflife() ----
_CODE_explore_halflife = r'''
def _explore_halflife_plot(order=1, k=0.05, A0=1.0):
    half = [n * np.log(2) / k if order == 1 else A0 * (1 - 0.5**n) / k if order == 0 else (2**n - 1) / (k * A0) for n in (1, 2, 3)]
    t = np.linspace(0, 1.15 * half[-1], 800)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(t, _A_integrated(t, A0, k, order), "k-", lw=2.5, label="[A]")
    for i, (th, color) in enumerate(zip(half, ("C0", "C1", "C2"))):
        start = half[i - 1] if i else 0
        y = A0 / 2 ** (i + 1)
        ax.plot([th], [y], "o", color=color, ms=10)
        ax.plot([th, th], [0, y], ":", color=color)
        ax.plot([start, th], [0.02 * A0 * (i + 1)] * 2, "-", color=color, lw=4, label=f"half-life {i + 1}: {th - start:.1f} s")
    ax.set_xlabel("time (s)"); ax.set_ylabel("[A] (M)"); ax.set_ylim(0, 1.05 * A0); ax.set_xlim(0, t[-1])
    ax.legend(loc="upper right"); plt.show()

interact(_explore_halflife_plot, order=Dropdown(options=[0, 1, 2], value=1),
         k=FloatSlider(value=0.05, min=0.01, max=0.2, step=0.01), A0=FloatSlider(value=1.0, min=0.2, max=2.0, step=0.2));
'''

def explore_halflife():
    _run_in_notebook(_CODE_explore_halflife)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_n = np.array([1, 2, 3, 4])
check_value("t after n half-lives", _column(table, "t half (s)"), _n * np.log(2) / 0.05, rtol=1e-3)
check_value("fraction after n half-lives", _column(table, "left, half"), 0.5**_n, rtol=1e-3)
check_value("t after n lifetimes", _column(table, "t life (s)"), _n / 0.05, rtol=1e-3)
check_value("fraction after n lifetimes", _column(table, "left, life"), np.exp(-_n), rtol=1e-3)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
_A = DATA["[NO2] (M)"]
check_value("the ln[A] column", _column(DATA, "ln[A]"), np.log(_A))
check_value("the 1/[A] column", _column(DATA, "1/[A]"), 1 / _A)
check_value("order", order, 2, hint="Which r² is closest to 1?")
check_value("k_fit", k_fit, 0.54, rtol=0.05, hint="Use the slope of the straight-line plot, with the right sign.")
check_plot(ax, lines=2)
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["01"] = [
    quiz_choice("Each half-life of a reaction is twice as long as the one before it. What is the order?",
                "Zero", "First", "Second", "It can't be determined"),
    quiz_number("A first-order reaction has k = 0.035 s⁻¹. How long does it take for 90% of A to react, in seconds?"),
    quiz_number("A second-order reaction gives [A] = 0.800, 0.645, 0.541, 0.465 and 0.408 M at t = 0, 20, 40, 60 and 80 s. What is k, in M⁻¹ s⁻¹?"),
    quiz_choice("Which line adds a column with the natural logarithm of [A] to the table df?",
                "df['ln[A]'] = np.log(df['[A]'])", "df['ln[A]'] = np.log10(df['[A]'])", "ln[A] = np.log(df)", "np.log(df['ln[A]'])"),
]
