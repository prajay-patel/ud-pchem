"""
t4_first_order_kinetics.py: course script for the notebook "Elementary Chemical Kinetics: Half-Lives, Lifetimes, and Reaction Order".
Loaded in the notebook with:  %run t4_first_order_kinetics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd

def _A_first(t, A0, k):
    return A0 * np.exp(-k * t)

def _B_first(t, A0, k):
    return A0 * (1 - np.exp(-k * t))

def _A_integrated(t, A0, k, order):
    if order == 0:
        return np.clip(A0 - k * t, 0, None)
    if order == 1:
        return A0 * np.exp(-k * t)
    return A0 / (1 + k * A0 * t)

# "Experimental" data: NO2(g) -> NO(g) + 1/2 O2(g) at 300 °C (simulated with 1% noise)
_t = np.arange(0, 1001, 100, dtype=float)
_rng = np.random.default_rng(42)
DATA = pd.DataFrame({"t (s)": _t,
                     "[NO2] (M)": np.round(0.0100 / (1 + 0.54 * 0.0100 * _t) * (1 + 0.01 * _rng.standard_normal(_t.size)), 6)})


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("B_first", B_first, _B_first, [(10.0, 1.0, 0.08), (0.0, 1.0, 0.08), (50.0, 2.0, 0.03)])

if done(B_first, 1.0, 1.0, 0.1):
    t = np.linspace(0, 100, 500)
    plt.figure(figsize=(8, 5.5))
    plt.plot(t, _A_first(t, 1, 0.08), "r", label="[A]")
    plt.plot(t, B_first(t, 1, 0.08), "b", label="[B]")
    plt.plot(t, _A_first(t, 1, 0.08) + B_first(t, 1, 0.08), "k--", label="[A] + [B]")
    plt.xlabel(r"$t$ (s)"); plt.ylabel("concentration (M)")
    plot_note(plt.gca(), r"A $\rightarrow$ B, $k$ = 0.08 s$^{-1}$", loc="center right")
    plt.legend(loc="upper right"); plt.show()
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_halflife() ----
_CODE_explore_halflife = r'''
def _explore_halflife_plot(k=0.05, A0=1.0, order=1):
    t = np.linspace(0, 150, 1000)
    A = _A_integrated(t, A0, k, order)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(t, A, "r", lw=2.5, label="[A]")
    ax.plot(t, A0 - A, "b", lw=1.5, alpha=0.6, label="[B]")
    t_prev, colors = 0.0, ["gray", "black", "green"]
    for i in range(3):
        target = A0 / 2 ** (i + 1)
        t_i = t[np.argmin(abs(A - target))] if A.min() <= target else np.nan
        ax.plot([t_i], [target], "o", color=colors[i], ms=9,
                label=rf"$t_{{1/2}}$ #{i+1}: $t$ = {t_i:.1f} s ($\Delta t$ = {t_i - t_prev:.1f} s)")
        ax.plot([0, t_i, t_i], [target, target, 0], ":", color=colors[i])
        t_prev = t_i
    if order == 1:
        for i in range(1, 4):
            ax.plot([i / k], [A0 * np.exp(-i)], "D", color="purple", ms=7,
                    label=r"lifetimes $\tau$, $2\tau$, $3\tau$" if i == 1 else None)
    ax.set_xlim(0, 150); ax.set_ylim(0, 1.05 * A0)
    ax.set_xlabel(r"$t$ (s)"); ax.set_ylabel("concentration (M)")
    plot_note(ax, f"order {order}, $k$ = {k}", loc="center right")
    ax.legend(loc="upper right", fontsize=10); plt.show()

interact(_explore_halflife_plot, k=FloatSlider(value=0.05, min=0.01, max=0.2, step=0.01),
         A0=FloatSlider(value=1.0, min=0.2, max=2.0, step=0.2),
         order=Dropdown(options=[0, 1, 2], value=1));
'''

def explore_halflife():
    _run_in_notebook(_CODE_explore_halflife)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_value("times at 1, 2, 3 half-lives", t_half, [13.863, 27.726, 41.589], rtol=1e-3)
check_value("[A] after 1, 2, 3 half-lives", A_half, [0.5, 0.25, 0.125])
check_value("times at 1, 2, 3 lifetimes", t_life, [20, 40, 60])
check_value("[A] after 1, 2, 3 lifetimes", A_life, np.exp(-np.array([1, 2, 3])), rtol=1e-4)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
plt.tight_layout(); plt.show()

check_value("reaction order", order, 2, hint="Which plot is the straightest (r² closest to 1)?")
check_value("rate constant (M⁻¹ s⁻¹)", k_fit, 0.54, rtol=0.05, hint="For 2nd order, k = slope of 1/[A] vs t")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)
