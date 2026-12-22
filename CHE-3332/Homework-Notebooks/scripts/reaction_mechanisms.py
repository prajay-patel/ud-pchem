"""
reaction_mechanisms.py: course script for Notebook 03, "Reaction Mechanisms".
Loaded in the notebook with:  %run reaction_mechanisms.py
Students do not need to read or edit this file.
"""
from mechanism_simulator import *
from pchem_common import *
from pchem_common import _run_in_notebook


def _ssa(NO, O2, k1, km1, k2):
    return k1 * k2 * NO**2 * O2 / (km1 + k2 * O2)


def _preeq(NO, O2, k1, km1, k2):
    return k2 * k1 / km1 * NO**2 * O2


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_ref = Mechanism("2 NO <=> N2O2 ; k1, km1\nN2O2 + O2 -> 2 NO2 ; k2")
if df is ...:
    print("[To do] df: not done yet.")
elif not {"NO", "O2", "N2O2", "NO2"} <= set(df.columns):
    print(f"[Not yet] df: it needs the species NO, O2, N2O2 and NO2, but has {list(df.columns)}.")
else:
    _d = _ref.simulate({"NO": 0.010, "O2": 0.010}, k_no, t_end=5, n=len(df))
    check_property("simulation", len(df) > 50 and np.allclose(df["NO2"], _d["NO2"], rtol=1e-3, atol=1e-6),
                   "your mechanism gives the right [NO2] curve.", "[NO2] doesn't match. Check both steps, y0 and t_end.")
    _tot = _d["NO"] + 2 * _d["N2O2"] + _d["NO2"]
    check_value("the total N column", ... if "total N" not in df or any(v is ... for v in df["total N"]) else df["total N"], _tot.iloc[0],
                rtol=1e-4, hint="Each N2O2 holds two N atoms.")
check_plot(ax, lines=3)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
_tests = [(0.01, 0.02, 1e3, 1e4, 1e5), (0.05, 0.10, 5e2, 1e2, 1e4)]
check_function("rate_ssa", rate_ssa, _ssa, _tests, hint="Set d[N2O2]/dt = 0, solve for [N2O2], then use rate = k2[N2O2][O2].")
check_function("rate_preeq", rate_preeq, _preeq, _tests, hint="At equilibrium k1[NO]² = k-1[N2O2].")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_approximations() ----
_CODE_explore_approximations = r'''
_no2_mech = Mechanism("2 NO <=> N2O2 ; k1, km1\nN2O2 + O2 -> 2 NO2 ; k2")

def _explore_approximations_plot(log10_ratio=-1.0):
    if not done(lambda: rate_ssa(0.01, 0.01, 1, 1, 1) + rate_preeq(0.01, 0.01, 1, 1, 1)):
        return
    km1, NO0, O20 = 1.0e4, 0.010, 0.010
    k = {"k1": 1.0e3, "km1": km1, "k2": 10**log10_ratio * km1 / O20}
    t_end = 3 / _ssa(NO0, O20, *k.values()) * NO0 / 2
    df = _no2_mech.simulate({"NO": NO0, "O2": O20}, k, t_end=t_end, n=300)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(df.index, 1e3 * df["NO2"], "k-", lw=3, label="full mechanism")
    for f, style, color, name in ((rate_ssa, "--", "C0", "steady state"), (rate_preeq, ":", "C3", "pre-equilibrium")):
        g = lambda t, y: [2 * f(max(NO0 - y[0], 0), O20 - y[0] / 2, *k.values())]
        ax.plot(df.index, 1e3 * solve_ivp(g, (0, t_end), [0.0], t_eval=df.index, method="LSODA", rtol=1e-8, atol=1e-12).y[0],
                style, color=color, lw=3, label=name)
    ax.set_xlabel("time (s)"); ax.set_ylabel("[NO$_2$] (mM)"); ax.set_ylim(0, 11); ax.legend(loc="lower right")
    plot_note(ax, f"$k_2$[O$_2$]$_0$/$k_{{-1}}$ = {10**log10_ratio:.3g}", loc="upper left")
    plt.show()

interact(_explore_approximations_plot, log10_ratio=FloatSlider(value=-1.0, min=-2, max=2, step=0.25, description="log ratio"));
'''

def explore_approximations():
    _run_in_notebook(_CODE_explore_approximations)


# ---- check_3_1() ----
def _order(mech, k, y0, vary):
    """Order in `vary`, from the initial rate of CO2 formation when its starting concentration is doubled."""
    r = [measure_rate(mech, {**y0, vary: f * y0[vary]}, k, "CO2", t_probe=0.1) for f in (1, 2)]
    return np.log2(r[1] / r[0])

_CODE_check_3_1 = r'''
if "..." in my_text or any(v is ... for v in my_k.values()):
    print("[To do] Your mechanism: not done yet.")
else:
    try:
        _m = Mechanism(my_text)
        _net = {}
        for _L, _R, _ in _m.steps:
            for _sp in {**_L, **_R}:
                _net[_sp] = _net.get(_sp, 0) + _R.get(_sp, 0) - _L.get(_sp, 0)
        check_property("overall reaction", {s: n for s, n in _net.items() if n} == {"NO2": -1, "CO": -1, "NO": 1, "CO2": 1},
                       "your steps add up to NO2 + CO -> NO + CO2.", "your steps don't add up to NO2 + CO -> NO + CO2.")
        _y0 = {"NO2": 0.01, "CO": 0.01}
        for _sp in ("NO2", "CO"):
            print(f"measured order in {_sp}: {_order(_m, my_k, _y0, _sp):.2f}")
        check_property("orders", abs(_order(_m, my_k, _y0, "NO2") - 2) < 0.1 and abs(_order(_m, my_k, _y0, "CO")) < 0.05,
                       "they match the experiment.", "they don't match the experiment yet. Think about which step should be slow.")
    except Exception as _e:
        print(f"[Not yet] Python couldn't read or run your mechanism ({type(_e).__name__}: {_e}).")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["03"] = [
    quiz_choice("For the elementary step 2 A → P with rate = k[A]², what is d[A]/dt?", "−k[A]", "−k[A]²", "−2k[A]²", "+2k[A]²"),
    quiz_number("Use your steady-state rate law with k₁ = 2000 M⁻¹ s⁻¹, k₋₁ = 50 s⁻¹, k₂ = 4000 M⁻¹ s⁻¹, [NO] = 0.020 M and [O₂] = 0.010 M. What is the rate, in M/s?"),
    quiz_number("For the same values, how many times larger is the pre-equilibrium rate than the steady-state rate?"),
    quiz_choice("When do the two approximations give nearly the same rate?",
                "When N₂O₂ falls apart much faster than it reacts with O₂", "When N₂O₂ reacts with O₂ much faster than it falls apart",
                "When [NO] is very large", "Always"),
]
