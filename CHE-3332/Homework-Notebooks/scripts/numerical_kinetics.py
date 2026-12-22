"""
numerical_kinetics.py: course script for Notebook 02, "Numerical Kinetics: Solving Rate Laws with Python".
Loaded in the notebook with:  %run numerical_kinetics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

import pandas as pd
from scipy.integrate import solve_ivp


def _euler_ref(k, A0, dt, t_end):
    n = int(round(t_end / dt))
    return A0 * (1 - k * dt) ** np.arange(n + 1)


def _rhs_ref(t, y, k1, k2):
    B, J, K = y
    return [-k1 * B, k1 * B - k2 * J, k2 * J]


def _exact(t, k1, k2):
    B = np.exp(-k1 * t)
    J = k1 * t * B if np.isclose(k1, k2) else k1 / (k2 - k1) * (B - np.exp(-k2 * t))
    return B, J, 1 - B - J


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
def _euler_test(*a):
    try:
        return euler_first_order(*a)[1]
    except TypeError as err:
        if "ellipsis" in str(err):
            return ...                    # the blank hasn't been filled in yet
        raise

check_function("euler_first_order", _euler_test, _euler_ref,
               [(0.1, 1.0, 1.0, 10.0), (0.5, 2.0, 0.1, 5.0)], hint="The rate of change is d[A]/dt = -k[A], using the current value A[i].")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_euler() ----
_CODE_explore_euler = r'''
def _explore_euler_plot(dt=1.0, k=0.3):
    if not done(lambda: euler_first_order(k, 1.0, dt, 20)[1]):
        return
    t, A = euler_first_order(k, 1.0, dt, 20)
    tt = np.linspace(0, 20, 400)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(tt, np.exp(-k * tt), "k-", lw=2, label="exact")
    ax1.plot(t, A, "o--", color="tab:red", label="Euler")
    ax1.axhline(0, color="0.6", lw=0.8)
    ax1.set_xlabel("time (s)"); ax1.set_ylabel("[A] (M)"); ax1.legend(loc="upper right")
    ax2.plot(t, A - np.exp(-k * t), "o-", color="tab:red")
    ax2.axhline(0, color="0.6", lw=0.8)
    ax2.set_xlabel("time (s)"); ax2.set_ylabel("Euler − exact (M)")
    plot_note(ax2, rf"$k\,\Delta t$ = {k * dt:.2f}", loc="lower right")
    plt.tight_layout(); plt.show()

interact(_explore_euler_plot, dt=FloatSlider(value=1.0, min=0.05, max=8.0, step=0.05),
         k=FloatSlider(value=0.3, min=0.05, max=1.0, step=0.05));
'''

def explore_euler():
    _run_in_notebook(_CODE_explore_euler)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
def _rhs_test(*a):
    r = rhs(*a)
    return ... if any(v is ... for v in r) else r

check_function("rhs", _rhs_test, _rhs_ref, [(0.0, [1.0, 0.0, 0.0], 2.2, 3.3), (1.0, [0.3, 0.4, 0.3], 2.2, 3.3),
                                            (0.0, [0.5, 0.2, 0.3], 1.0, 0.1)],
               hint="J gains k1*B from the first step and loses k2*J to the second.")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_2_2() ----
_CODE_check_2_2 = r'''
if df is ...:
    print("[To do] df: not done yet.")
elif not {"t", "B", "J", "K"} <= set(df.columns):
    print(f"[Not yet] df: it needs the columns t, B, J and K, but has {list(df.columns)}.")
elif len(df) != len(times):
    print("[Not yet] df: it should have one row for every time in `times`. Did you pass t_eval=times?")
else:
    for _name, _ref in zip("BJK", _exact(np.asarray(df["t"]), k1, k2)):
        check_value(f"column {_name}", df[_name], _ref, rtol=1e-4, atol=1e-4, hint="Check the starting concentrations and args.")
check_plot(ax, lines=3)
'''

def check_2_2():
    _run_in_notebook(_CODE_check_2_2)


# ---- check_2_3() ----
_CODE_check_2_3 = r'''
check_property("total", None if total is ... else np.allclose(total, 1.0, atol=1e-5),
               "total: B + J + K is constant, so mass is conserved.", "total: B + J + K should stay at 1.0 M at every time.")
if t_max_numeric is ...:
    print("[To do] t_max_numeric: not done yet.")
else:
    check_value("t_max_numeric", t_max_numeric, np.log(k1 / k2) / (k1 - k2), rtol=0.01,
                hint="Use the row number from idxmax() to look up a value in the t column.")
check_consistency("t_max", t_max_hand(k1, k2), t_max_numeric)
'''

def check_2_3():
    _run_in_notebook(_CODE_check_2_3)


# ---- explore_ssa() ----
_CODE_explore_ssa = r'''
def _explore_ssa_plot(ratio=2.0):
    t = np.linspace(0, 5, 1000)
    B, J, K = _exact(t, 1.0, ratio)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    ax1.plot(t, J, color="tab:orange", lw=2.5, label="[J] exact")
    ax1.plot(t, B / ratio, "--", color="tab:orange", lw=2, label="[J] steady state")
    ax2.plot(t, K, color="tab:green", lw=2.5, label="[K] exact")
    ax2.plot(t, 1 - B, "--", color="tab:green", lw=2, label="[K] steady state")
    ax1.set_ylabel("[J] (M)"); ax2.set_ylabel("[K] (M)")
    ax1.set_ylim(0, 1.05); ax2.set_ylim(0, 1.05)
    for ax_ in (ax1, ax2):
        ax_.set_xlabel("time (s)"); ax_.legend(loc="upper right" if ax_ is ax1 else "lower right")
    plot_note(ax1, f"$k_2/k_1$ = {ratio:.1f}", loc="upper center")
    plt.tight_layout(); plt.show()

interact(_explore_ssa_plot, ratio=FloatSlider(value=2.0, min=0.2, max=50, step=0.2, description="k2/k1"));
'''

def explore_ssa():
    _run_in_notebook(_CODE_explore_ssa)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["02"] = [
    quiz_choice("For A → B with k = 4.0 s⁻¹, which time step makes Euler's method give negative concentrations that still die away to zero?",
                "0.02 s", "0.20 s", "0.35 s", "0.60 s"),
    quiz_number("For B → J → K with k₁ = 2.0 s⁻¹ and k₂ = 0.80 s⁻¹, starting from 1.0 M of B, what is the largest value of [J], in M?"),
    quiz_number("For the same reaction, at what time does [K] reach 0.50 M, in seconds?"),
    quiz_choice("For which pair of rate constants is the steady-state approximation for J the most accurate?",
                "k₁ = 5.0 s⁻¹, k₂ = 0.50 s⁻¹", "k₁ = 1.0 s⁻¹, k₂ = 1.0 s⁻¹", "k₁ = 2.0 s⁻¹, k₂ = 3.0 s⁻¹", "k₁ = 0.10 s⁻¹, k₂ = 10 s⁻¹"),
]
