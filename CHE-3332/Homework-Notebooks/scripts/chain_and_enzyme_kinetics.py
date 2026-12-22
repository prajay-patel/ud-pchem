"""
chain_and_enzyme_kinetics.py: course script for Notebook 03b, "Chain Reactions and Enzymes".
Loaded in the notebook with:  %run chain_and_enzyme_kinetics.py
Students do not need to read or edit this file.
"""
from mechanism_simulator import *
from pchem_common import *
from pchem_common import _run_in_notebook

from scipy.optimize import curve_fit

_CHAIN = Mechanism("""
CH3CHO -> CH3 + CHO ; k1
CH3 + CH3CHO -> CH4 + CH2CHO ; k2
CH2CHO -> CO + CH3 ; k3
CH3 + CH3 -> C2H6 ; k4
""")
_K_CHAIN = {"k1": 1e-6, "k2": 1e4, "k3": 1e6, "k4": 1e9}
_c = np.array([0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2])
CHAIN = pd.DataFrame({"[CH3CHO] (M)": _c, "rate (M/s)": [
    float(f"{measure_rate(_CHAIN, {'CH3CHO': c}, _K_CHAIN, 'CH4', t_probe=3.0):.3g}") for c in _c]})

_ENZYME = Mechanism("""
E + S <=> ES ; k1, km1
ES -> E + P ; k2
""")
k_enz = {"k1": 1.0e6, "km1": 1.0e3, "k2": 1.0e2}      # M^-1 s^-1, s^-1, s^-1
E0 = 1.0e-6                                           # M
_S0 = np.array([20, 50, 100, 200, 500, 1000, 2000, 5000]) * 1e-6
ENZ = pd.DataFrame({"[S] (µM)": _S0 * 1e6, "v (µM/s)": [
    float(f"{1e6 * measure_rate(_ENZYME, {'E': E0, 'S': s}, k_enz, 'P', t_probe=0.05):.3g}") for s in _S0]})


def _mm(S, Vmax, KM):
    return Vmax * S / (KM + S)


def _column(table, name):
    """A table column, or ... if the student hasn't filled it in."""
    return ... if name not in table or any(v is ... for v in table[name]) else table[name]


# ---- explore_radicals() ----
_CODE_explore_radicals = r'''
def _explore_radicals_plot(c0=0.1):
    df = _CHAIN.simulate({"CH3CHO": c0}, _K_CHAIN, t_end=1000, n=400, log_time=True, t_start=1e-3)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))
    plot_conc(df, ["CH3CHO", "CH4"], log_time=True, ax=ax1)
    plot_conc(df, ["CH3", "CH2CHO"], log_time=True, log_conc=True, ax=ax2)
    ax1.set_xlim(1e-3, 1e3); ax2.set_xlim(1e-3, 1e3); ax2.set_ylim(1e-14, 1e-6); ax2.set_ylabel("radical concentration (M)")
    plt.tight_layout(); plt.show()

interact(_explore_radicals_plot, c0=FloatSlider(value=0.1, min=0.02, max=0.2, step=0.02, description="[CH3CHO]0"));
'''

def explore_radicals():
    _run_in_notebook(_CODE_explore_radicals)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_lc, _lr = np.log(CHAIN["[CH3CHO] (M)"]), np.log(CHAIN["rate (M/s)"])
check_value("the ln c column", _column(CHAIN, "ln c"), _lc)
check_value("the ln rate column", _column(CHAIN, "ln rate"), _lr)
check_value("order", order, np.polyfit(_lc, _lr, 1)[0], rtol=0.01, hint="Which part of the fit gives the order?")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_enzyme() ----
_CODE_explore_enzyme = r'''
def _explore_enzyme_plot(Vmax=100, KM=500):
    S = np.linspace(0, 5000, 500)
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(S, _mm(S, 100, 500), "--", color="0.6", lw=2, label="starting values")
    ax.plot(S, _mm(S, Vmax, KM), lw=3, label="your values")
    ax.set_xlabel("[S] (µM)"); ax.set_ylabel("rate (µM/s)"); ax.set_ylim(0, 210); ax.legend(loc="upper left")
    plt.show()

interact(_explore_enzyme_plot, Vmax=IntSlider(value=100, min=50, max=200, step=10), KM=IntSlider(value=500, min=50, max=3000, step=50));
'''

def explore_enzyme():
    _run_in_notebook(_CODE_explore_enzyme)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("michaelis_menten", michaelis_menten, _mm, [(10.0, 100.0, 1100.0), (1e4, 50.0, 3.0)])
check_value("Vmax_fit (µM/s)", Vmax_fit, 100, rtol=0.03)
check_value("KM_fit (µM)", KM_fit, 1100, rtol=0.05)
check_value("Vmax_pred (µM/s)", Vmax_pred, 100, hint="Convert M/s to µM/s.")
check_value("KM_pred (µM)", KM_pred, 1100, hint="Convert M to µM.")
check_plot(ax, lines=2)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["03b"] = [
    quiz_choice("A plot of ln(rate) against ln(concentration) has a slope of 0.5. What happens to the rate when the concentration is 4 times larger?",
                "It doesn't change", "It is 2 times larger", "It is 4 times larger", "It is 16 times larger"),
    quiz_number("The rate rises from 2.0e-4 to 7.1e-4 M/s when the concentration rises from 0.010 to 0.025 M. What is the order?"),
    quiz_number("Use your fit from Exercise 2.1 to predict the enzyme's rate at [S] = 400 µM, in µM/s."),
    quiz_choice("At which substrate concentration is the rate 80% of Vmax?", "0.80 KM", "KM", "4 KM", "5 KM"),
]
