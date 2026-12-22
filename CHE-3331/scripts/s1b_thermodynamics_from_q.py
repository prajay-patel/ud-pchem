"""
s1b_thermodynamics_from_q.py: course script for Notebook S1b, "Heat Capacity and Entropy from Partition Functions".
Loaded in the notebook with:  %run s1b_thermodynamics_from_q.py
Students do not need to read or edit this file.
"""
from s1_statistical_mechanics import *
from s1_statistical_mechanics import (_boltzmann, _Cv_diatomic, _Cv_elec, _Cv_rot_sum, _Cv_vib_molar, _q_elec, _q_rot_sum, _q_trans, _q_vib,
                                      _run_in_notebook, _S_from_lnq, _S_trans_molar, _U_vib_molar)

# Measured molar entropies at 298.15 K and 1 bar, J/(mol K)
NOBLE = pd.DataFrame({"gas": ["He", "Ne", "Ar", "Kr", "Xe"], "mass (amu)": [4.0026, 20.180, 39.948, 83.798, 131.29], "S measured": [126.2, 146.3, 154.8, 164.1, 169.7]})


def q_vib(nu, T):
    """Vibrational partition function of a harmonic oscillator. nu in cm^-1, T in K."""
    return _q_vib(nu, T)


def _explore_cv_plot(molecule="N2", rotation="full sum over J"):
    d = MOLECULES[molecule]
    Ts = np.geomspace(1, 6000, 400)
    tr = np.full_like(Ts, 1.5)
    rot = _Cv_rot_sum(d["B"], Ts) / R if rotation == "full sum over J" else np.ones_like(Ts)
    vib = _Cv_vib_molar(d["nu"], Ts) / R
    el = _Cv_elec(d["elec"], Ts) / R
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.fill_between(Ts, 0, tr, color="C0", alpha=0.35, label="translation")
    ax.fill_between(Ts, tr, tr + rot, color="C1", alpha=0.35, label="rotation")
    ax.fill_between(Ts, tr + rot, tr + rot + vib, color="C2", alpha=0.35, label="vibration")
    if el.max() > 1e-3:
        ax.fill_between(Ts, tr + rot + vib, tr + rot + vib + el, color="C3", alpha=0.45, label="electronic")
    ax.plot(Ts, tr + rot + vib + el, "k", lw=2)
    for y in (1.5, 2.5, 3.5):
        ax.axhline(y, color="0.5", ls=":", lw=1)
    ax.set_xscale("log"); ax.set_ylim(0, 4.6); ax.set_xlim(1, 6000)
    ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"$C_{V,m}/R$")
    ax.legend(loc="upper left", fontsize=12)
    plot_note(ax, f"{MOL_TEX[molecule]}\n$\\Theta_{{rot}}$ = {hc_k * d['B']:.3g} K\n$\\Theta_{{vib}}$ = {hc_k * d['nu']:.0f} K",
              loc="lower right")
    plt.tight_layout(); plt.show()


def explore_heat_capacity():
    interact(_explore_cv_plot, molecule=Dropdown(options=list(MOLECULES), value="N2"),
             rotation=Dropdown(options=["full sum over J", "high-T limit (R)"], value="full sum over J"))


def _explore_entropy_plot(molecule="N2", T=298):
    d = MOLECULES[molecule]
    S = {"translational": _S_trans_molar(d["m"], T),
         "rotational": _S_from_lnq(lambda t: np.log(_q_rot_sum(d["B"], t, d["sigma"])), T),
         "vibrational": _S_from_lnq(lambda t: np.log(_q_vib(d["nu"], t)), T),
         "electronic": _S_from_lnq(lambda t: np.log(_q_elec(d["elec"], t)), T)}
    fig, ax = plt.subplots(figsize=(9, 3.8))
    left = 0
    for i, (k, s) in enumerate(S.items()):
        ax.barh(0, s, left=left, height=0.5, color=f"C{i}", label=f"{k}: {s:.1f}")
        left += s
    ax.set_xlim(0, 300); ax.set_ylim(-0.4, 1.4); ax.set_yticks([])
    ax.set_xlabel(r"$S^\circ_m$ (J mol$^{-1}$ K$^{-1}$)")
    ax.legend(loc="upper left", fontsize=12)
    plot_note(ax, f"{MOL_TEX[molecule]} at {T} K, 1 bar\ntotal = {left:.1f} J mol$^{{-1}}$ K$^{{-1}}$", loc="upper right")
    plt.tight_layout(); plt.show()


def explore_entropy():
    interact(_explore_entropy_plot, molecule=Dropdown(options=list(MOLECULES), value="N2"),
             T=IntSlider(value=298, min=50, max=3000, step=10))


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
_t = [(2358.6, 1000.0), (214.5, 298.15), (559.7, 600.0)]
check_function("U_vib", U_vib, _U_vib_molar, _t, rtol=1e-3, hint="U = R T² times the derivative of ln q.")
check_function("Cv_vib", Cv_vib, _Cv_vib_molar, _t, rtol=3e-3, hint="Take the derivative of your U_vib.")
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
_T = CP_DATA["T (K)"]
for _m, _nu in (("N2", 2358.6), ("Cl2", 559.7)):
    _model = 3.5 * R + _Cv_vib_molar(_nu, _T)
    check_column(CP_DATA, f"{_m} model", _model, rtol=3e-3, hint="Add up 3/2 R, R, the vibration and R.")
    check_column(CP_DATA, f"{_m} error (%)", 100 * (_model - CP_DATA[f"{_m} Cp (J/mol K)"]) / CP_DATA[f"{_m} Cp (J/mol K)"], atol=0.35, hint="100 * (model - measured) / measured")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("S_trans", S_trans, _S_trans_molar, [(39.948, 298.15, 1e5), (4.0026, 100.0, 1e3)], hint="The volume for one atom is kB*T/P.")
check_column(NOBLE, "S calculated", [_S_trans_molar(m, 298.15) for m in NOBLE["mass (amu)"]])
check_value("S_low (J/mol K)", S_low, _S_trans_molar(39.948, 298.15, 1e3))
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["S1b"] = [
    quiz_number("What is the vibrational contribution to the molar heat capacity of Br2 (325 cm⁻¹) at 298.15 K, in J K⁻¹ mol⁻¹?"),
    quiz_number("What is the molar entropy of neon (20.180 amu) at 500 K and 1 bar, in J K⁻¹ mol⁻¹?"),
    quiz_choice("At a temperature far below its vibrational temperature, what does a vibration add to the heat capacity?", "R", "R/2", "3R/2", "Almost nothing"),
    quiz_choice("Why does Xe have a larger molar entropy than He at the same T and P?", "Xe atoms move faster", "Heavier atoms have more closely spaced translational levels",
                "Xe has more electrons to arrange", "Xe atoms take up more volume"),
]
