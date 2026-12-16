"""
t2_isothermal_vs_adiabatic.py: course script for the notebook "Isothermal vs. Adiabatic Processes and the Carnot Cycle".
Loaded in the notebook with:  %run t2_isothermal_vs_adiabatic.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

from scipy.integrate import trapezoid
R = 8.314          # J/(mol·K)
R_Lbar = 0.08314   # L·bar/(mol·K)
GASES = {"monatomic (He, Ar)": 1.5, "diatomic (N2, O2)": 2.5, "nonlinear (CH4)": 3.0}   # Cv,m / R

def _w_isothermal(n, T, Vi, Vf):
    return -n * R * T * np.log(Vf / Vi)

def _T_adiabatic(Ti, Vi, Vf, CvR):
    return Ti * (Vi / Vf) ** (1 / CvR)

def carnot_corners(Th, Tc, V1=1.0, V2=3.0, CvR=1.5):
    V3 = V2 * (Th / Tc) ** CvR     # end of adiabatic expansion
    V4 = V1 * (Th / Tc) ** CvR     # start of adiabatic compression
    return V1, V2, V3, V4

def _w_adiabatic(n, Ti, Vi, Vf, CvR):
    return n * CvR * R * (_T_adiabatic(Ti, Vi, Vf, CvR) - Ti)


# ---- explore_paths() ----
_CODE_explore_paths = r'''
def _explore_paths_plot(Vf=3.0, Ti=300, gas="monatomic (He, Ar)", n=1.0, Vi=1.0):
    CvR = GASES[gas]
    V = np.linspace(Vi, Vf, 300)
    P_iso = n * R_Lbar * Ti / V
    T_ad = Ti * (Vi / V) ** (1 / CvR)
    P_ad = n * R_Lbar * T_ad / V
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(V, P_iso, "k-", lw=2, label=r"isotherm ($PV$ = const)")
    ax.plot(V, P_ad, "b-", lw=2, label=rf"adiabat ($PV^\gamma$ = const, $\gamma$ = {1 + 1/CvR:.3f})")
    ax.fill_between(V, P_iso, color="gray", alpha=0.2)
    ax.fill_between(V, P_ad, color="blue", alpha=0.2)
    ax.set_xlabel(r"$V$ (L)"); ax.set_ylabel(r"$P$ (bar)")
    plot_note(ax, f"isothermal: $w$ = {_w_isothermal(n, Ti, Vi, Vf):.0f} J\n"
                  f"adiabatic: $w$ = {_w_adiabatic(n, Ti, Vi, Vf, CvR):.0f} J, $T_f$ = {T_ad[-1]:.0f} K", loc="center right")
    ax.legend(loc="upper right"); plt.show()

interact(_explore_paths_plot, Vf=FloatSlider(value=3.0, min=1.1, max=6.0, step=0.1),
         Ti=IntSlider(value=300, min=100, max=800, step=25),
         gas=Dropdown(options=list(GASES), value="monatomic (He, Ar)"),
         n=FloatSlider(value=1.0, min=0.5, max=3, step=0.5), Vi=fixed(1.0));
'''

def explore_paths():
    _run_in_notebook(_CODE_explore_paths)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
tests = [(1, 300, 1.0, 3.0), (2.5, 450, 2.0, 10.0), (1, 300, 3.0, 1.0)]
check_function("w_isothermal", w_isothermal, _w_isothermal, tests, hint="w = −nRT ln(Vf/Vi)")
check_function("T_adiabatic", T_adiabatic, _T_adiabatic, [(300, 1, 3, 1.5), (300, 1, 3, 2.5), (500, 4, 1, 1.5)])
check_function("w_adiabatic", w_adiabatic, _w_adiabatic, [(1, 300, 1, 3, 1.5), (2, 300, 1, 3, 2.5)],
               hint="w = ΔU = n·Cv,m·(Tf − Ti)")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
print("numerical w =", w_numeric)
check_value("numerical adiabatic work", w_numeric, _w_adiabatic(n, Ti, Vi, Vf, CvR), rtol=1e-3,
            hint="w = −trapezoid(P_path, V) × 100")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_surface3d() ----
_CODE_explore_surface3d = r'''
Vg, Tg = np.meshgrid(np.linspace(1, 3, 30), np.linspace(50, 400, 30))

def _explore_surface3d_plot(elevation=25, azimuth=-40, gas="monatomic (He, Ar)"):
    CvR = GASES[gas]
    v = np.linspace(1, 3, 100)
    fig = plt.figure(figsize=(9, 8))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(Vg, Tg, R_Lbar * Tg / Vg, cmap="viridis", alpha=0.55)
    ax.plot(v, np.full_like(v, 300), R_Lbar * 300 / v, "k-", lw=4, label="isotherm, 300 K")
    Tad = _T_adiabatic(300, 1, v, CvR)
    ax.plot(v, Tad, R_Lbar * Tad / v, "r-", lw=4, label="adiabat from 300 K")
    ax.set_xlabel(r"$V$ (L)"); ax.set_ylabel(r"$T$ (K)"); ax.set_zlabel(r"$P$ (bar)")
    ax.view_init(elevation, azimuth); ax.legend()
    plt.show()

interact(_explore_surface3d_plot, elevation=IntSlider(value=25, min=0, max=90, step=5),
         azimuth=IntSlider(value=-40, min=-180, max=180, step=10),
         gas=Dropdown(options=list(GASES), value="monatomic (He, Ar)"));
'''

def explore_surface3d():
    _run_in_notebook(_CODE_explore_surface3d)


# ---- explore_carnot() ----
_CODE_explore_carnot = r'''
def _explore_carnot_plot(Th=600, Tc=300, CvR=1.5):
    V1, V2, V3, V4 = carnot_corners(Th, Tc, CvR=CvR)
    legs = [(np.linspace(V1, V2, 100), lambda V: R_Lbar * Th / V, r"isothermal expansion ($T_h$)"),
            (np.linspace(V2, V3, 100), lambda V: R_Lbar * _T_adiabatic(Th, V2, V, CvR) / V, "adiabatic expansion"),
            (np.linspace(V3, V4, 100), lambda V: R_Lbar * Tc / V, r"isothermal compression ($T_c$)"),
            (np.linspace(V4, V1, 100), lambda V: R_Lbar * _T_adiabatic(Tc, V4, V, CvR) / V, "adiabatic compression")]
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for V, P, lab in legs:
        ax.plot(V, P(V), lw=2.5, label=lab)
    ax.set_xlabel(r"$V$ (L)"); ax.set_ylabel(r"$P$ (bar)")
    plot_note(ax, rf"$\varepsilon = 1 - T_c/T_h$ = {1 - Tc/Th:.2f}", loc="center right")
    ax.legend(loc="upper right", fontsize=11); plt.show()

interact(_explore_carnot_plot, Th=IntSlider(value=600, min=350, max=1200, step=25),
         Tc=IntSlider(value=300, min=100, max=340, step=10), CvR=fixed(1.5));
'''

def explore_carnot():
    _run_in_notebook(_CODE_explore_carnot)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
print("w for each leg (J):", w1, w2, w3, w4)
adiabatic_sum = ... if (w2 is ... or w4 is ...) else w2 + w4
check_value("w2 + w4 (the adiabatic legs cancel)", adiabatic_sum, 0.0, atol=1e-6)
check_value("Carnot efficiency", efficiency, 1 - Tc / Th, hint="efficiency = −w_cycle / q_h with q_h = −w1")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- explore_work() ----
_CODE_explore_work = r'''
def _explore_work_plot(n=1.0, T=300, Vi=10.0, Vf=30.0, stages=1):
    V = np.linspace(Vi, Vf, 400)
    P = n * R_Lbar * T / V
    w_rev = -n * R * T * np.log(Vf / Vi)
    edges = np.linspace(Vi, Vf, stages + 1)
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(V, P, "k-", lw=2.5, label="reversible path (isotherm)")
    ax.fill_between(V, P, color="C0", alpha=0.15)
    w_irr = 0.0
    for v1, v2 in zip(edges[:-1], edges[1:]):
        p_ext = n * R_Lbar * T / v2
        ax.fill_between([v1, v2], [p_ext, p_ext], color="C3", alpha=0.45, lw=0)
        ax.plot([v1, v2], [p_ext, p_ext], "C3-", lw=2)
        w_irr += -p_ext * (v2 - v1) * 100
    ax.plot([], [], "s", color="C3", alpha=0.6, ms=12, label=f"irreversible, {stages} stage(s)")
    ax.set_xlabel(r"$V$ (L)"); ax.set_ylabel(r"$P$ (bar)"); ax.set_ylim(0, 1.15 * P[0])
    plot_note(ax, rf"$w_{{rev}}$ = {w_rev:.0f} J" + "\n" + rf"$w_{{irr}}$ = {w_irr:.0f} J" + "\n"
              + rf"$w_{{irr}}/w_{{rev}}$ = {w_irr / w_rev:.2f}", loc="center right")
    ax.legend(loc="upper right"); plt.show()

interact(_explore_work_plot, n=FloatSlider(value=1.0, min=0.5, max=3.0, step=0.25),
         T=IntSlider(value=300, min=100, max=600, step=25), Vi=FloatSlider(value=10.0, min=5, max=20, step=1),
         Vf=FloatSlider(value=30.0, min=21, max=60, step=1), stages=IntSlider(value=1, min=1, max=30));
'''

def explore_work():
    _run_in_notebook(_CODE_explore_work)


# ---- check_4_1() ----
_CODE_check_4_1 = r'''
check_consistency("Problem 3a", hand_3a, w_3a)
check_consistency("Problem 3b", hand_3b, w_3b)
'''

def check_4_1():
    _run_in_notebook(_CODE_check_4_1)


# ---- check_4_1b() ----
_CODE_check_4_1b = r'''
check_consistency("Problem 4a", hand_4a, w_4a)
check_consistency("Problem 4b", hand_4b, w_4b)
'''

def check_4_1b():
    _run_in_notebook(_CODE_check_4_1b)
