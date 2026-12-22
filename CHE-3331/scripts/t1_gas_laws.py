"""
t1_gas_laws.py: course script for the notebook "Gas Laws: Ideal and van der Waals Gases".
Loaded in the notebook with:  %run t1_gas_laws.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd
R = 0.08314   # gas constant in L·bar/(mol·K)

# van der Waals constants: a in L²·bar/mol², b in L/mol
VDW = pd.DataFrame({
    "a (L² bar/mol²)": [0.0346, 0.208, 1.355, 1.370, 1.382, 3.640, 5.537, 2.303, 4.225],
    "b (L/mol)":       [0.0238, 0.01672, 0.0320, 0.0387, 0.03186, 0.04267, 0.0305, 0.0431, 0.0371],
}, index=["He", "Ne", "Ar", "N2", "O2", "CO2", "H2O", "CH4", "NH3"])

def _P_ideal(V, T, n=1):
    return n * R * T / V

def _P_vdw(V, T, n, a, b):
    return n * R * T / (V - n * b) - a * n**2 / V**2

# Experimental critical constants (NIST)
EXP = pd.DataFrame({
    "Tc exp (K)":     [5.20, 44.4, 150.7, 126.2, 154.6, 304.1, 647.1, 190.6, 405.4],
    "Pc exp (bar)":   [2.27, 27.6, 48.6, 34.0, 50.4, 73.8, 220.6, 46.0, 113.3],
    "Vc exp (L/mol)": [0.0573, 0.0417, 0.0753, 0.0901, 0.0734, 0.0940, 0.0559, 0.0986, 0.0725],
}, index=["He", "Ne", "Ar", "N2", "O2", "CO2", "H2O", "CH4", "NH3"])

def verify_critical_point(Vc, Tc, Pc):
    """Test formulas Vc(a, b), Tc(a, b), Pc(a, b): both derivatives must vanish and P_vdW(Vc, Tc) = Pc."""
    rows, all_ok = [], True
    for gas, row in VDW.iterrows():
        a, b = row["a (L² bar/mol²)"], row["b (L/mol)"]
        try:
            v, t, p = float(Vc(a, b)), float(Tc(a, b)), float(Pc(a, b))
        except Exception:
            print("[To do] Your Vc, Tc and Pc functions aren't finished yet.")
            return None
        h = 1e-4 * v
        P = lambda V: _P_vdw(V, t, 1, a, b)
        d1 = (P(v + h) - P(v - h)) / (2 * h) * v / abs(p)
        d2 = (P(v + h) - 2 * P(v) + P(v - h)) / h**2 * v**2 / abs(p)
        same = abs(P(v) - p) / abs(p) < 1e-4
        ok = abs(d1) < 1e-4 and abs(d2) < 1e-3 and same
        all_ok &= ok
        rows.append({"gas": gas, "(V/P)·dP/dV at your point": round(d1, 6),
                     "(V²/P)·d²P/dV² at your point": round(d2, 5), "P_vdW(Vc, Tc) = Pc?": same})
    display(pd.DataFrame(rows).set_index("gas"))
    print("[OK] Both derivatives vanish and P_vdW(Vc, Tc) = Pc for every gas: your formulas describe the critical point."
          if all_ok else "[Not yet] At least one condition fails. Find the column that isn't ≈ 0 (or isn't True) and recheck that step.")
    a, b = VDW.loc["CO2"]
    v, t, p = Vc(a, b), Tc(a, b), Pc(a, b)
    V = np.linspace(1.5 * b, 12 * b, 600)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for f, ls in [(0.9, ":"), (1.0, "-"), (1.1, "--")]:
        ax.plot(V, _P_vdw(V, f * t, 1, a, b), ls, lw=2, label=rf"$T$ = {f:.1f} $T_c$")
    ax.plot(v, p, "k*", ms=16, label="your critical point")
    ax.set_ylim(0, 2 * abs(p)); ax.set_xlabel(r"$V_m$ (L mol$^{-1}$)"); ax.set_ylabel(r"$P$ (bar)")
    plot_note(ax, "CO$_2$ isotherms near your $T_c$", loc="upper center"); ax.legend(loc="upper right")
    plt.show()

# HW 1, Problems 5 and 6: derivative checks
def f_hw1(x, y):
    return x**8 * np.exp(x * y) + 4 * x**2 * y**7

TEST_POINTS = [(0.5, 0.7), (1.1, -0.4), (0.8, 1.3), (1.4, 0.2), (-0.9, 0.6)]

def P_vdw_VT(V, T, a=3.640, b=0.04267):
    """vdW pressure (bar) of 1 mol of CO2 as a function of (V, T)."""
    return R * T / (V - b) - a / V**2

VT_POINTS = [(0.3, 280.0), (0.5, 320.0), (1.2, 400.0), (2.0, 250.0), (0.25, 500.0)]

def compare_mixed_partials(fxy, fyx, xrange=(0.2, 1.4), yrange=(-1, 1.2), xlabel=r"$x$", ylabel=r"$y$"):
    """Maps of two mixed partial derivatives and their difference."""
    x, y = np.meshgrid(np.linspace(*xrange, 120), np.linspace(*yrange, 120))
    A, B = fxy(x, y), fyx(x, y)
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    for ax, Z, lab in [(axes[0], A, r"$\partial^2 f/\partial y\,\partial x$"),
                       (axes[1], B, r"$\partial^2 f/\partial x\,\partial y$"), (axes[2], A - B, "difference")]:
        lim = np.abs(Z).max() + 1e-12
        im = ax.pcolormesh(x, y, Z, cmap="RdBu_r", shading="auto", vmin=-lim, vmax=lim)
        fig.colorbar(im, ax=ax); ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
        plot_note(ax, lab, loc="upper left", fontsize=12)
    plt.tight_layout(); plt.show()
    print(f"largest |difference| on the grid: {np.abs(A - B).max():.2e}")


# ---- explore_isotherms() ----
_CODE_explore_isotherms = r'''
def _explore_isotherms_plot(T=300, n=1.0, vs_inverse_V=False):
    V = np.linspace(0.1, 5, 500)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for T_ref, style in [(200, ":"), (400, ":"), (600, ":")]:
        x = 1 / V if vs_inverse_V else V
        ax.plot(x, _P_ideal(V, T_ref, n), style, color="gray", label=f"{T_ref} K")
    x = 1 / V if vs_inverse_V else V
    ax.plot(x, _P_ideal(V, T, n), lw=3, color="C3", label=f"{T} K (slider)")
    ax.set_xlabel(r"$1/V$ (L$^{-1}$)" if vs_inverse_V else r"$V$ (L)")
    ax.set_ylabel(r"$P$ (bar)")
    ax.set_ylim(0, 150)
    ax.set_xlim(0, 10 if vs_inverse_V else 5)
    plot_note(ax, f"ideal gas, $n$ = {n} mol", loc="center right")
    ax.legend(loc="upper right")
    plt.show()

interact(_explore_isotherms_plot, T=IntSlider(value=300, min=50, max=800, step=25),
         n=FloatSlider(value=1.0, min=0.5, max=3.0, step=0.5), vs_inverse_V=Checkbox(value=False, description="plot vs 1/V"));
'''

def explore_isotherms():
    _run_in_notebook(_CODE_explore_isotherms)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
# Self-check
check_function("P_ideal", P_ideal, _P_ideal, [(1.0, 300, 1), (24.79, 298.15, 1), (2.0, 500, 2.5)],
               hint="P = nRT/V")
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
ax1.set_xlabel(r"$T$ (K)"); ax1.set_ylabel(r"$V$ (L)"); plot_note(ax1, "isobars", loc="upper left"); ax1.legend(loc="lower right")
ax2.set_xlabel(r"$T$ (K)"); ax2.set_ylabel(r"$P$ (bar)"); plot_note(ax2, "isochores", loc="upper left"); ax2.legend(loc="lower right")
plt.tight_layout(); plt.show()
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- explore_surface() ----
_CODE_explore_surface = r'''
Vg, Tg = np.meshgrid(np.linspace(0.4, 3, 40), np.linspace(50, 600, 40))

def _explore_surface_plot(elevation=25, azimuth=-60, show_isotherm=True):
    fig = plt.figure(figsize=(9, 8))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(Vg, Tg, _P_ideal(Vg, Tg), cmap="viridis", alpha=0.8)
    if show_isotherm:
        v = np.linspace(0.4, 3, 100)
        ax.plot(v, np.full_like(v, 400), _P_ideal(v, 400), "r-", lw=4, label="400 K isotherm")
        ax.legend()
    ax.set_xlabel(r"$V$ (L)"); ax.set_ylabel(r"$T$ (K)"); ax.set_zlabel(r"$P$ (bar)")
    ax.view_init(elevation, azimuth)
    plt.show()

interact(_explore_surface_plot, elevation=IntSlider(value=25, min=0, max=90, step=5),
         azimuth=IntSlider(value=-60, min=-180, max=180, step=10));
'''

def explore_surface():
    _run_in_notebook(_CODE_explore_surface)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
check_function("P_vdw", P_vdw, _P_vdw,
               [(1.0, 300, 1, 3.640, 0.04267), (0.2, 250, 1, 1.370, 0.0387), (2.0, 400, 2, 5.537, 0.0305)],
               hint="P = nRT/(V − nb) − a·n²/V²")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- explore_vdw() ----
_CODE_explore_vdw = r'''
def _explore_vdw_plot(gas="CO2", T=320):
    a, b = VDW.loc[gas]
    Tc = 8 * a / (27 * R * b)
    V = np.linspace(1.5 * b, 1.0, 800)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(V, _P_ideal(V, T), "--", color="gray", label="ideal gas")
    ax.plot(V, _P_vdw(V, T, 1, a, b), lw=2.5, color="C0", label="van der Waals")
    ax.plot(3 * b, a / (27 * b**2), "k*", ms=14, label="critical point")
    ax.set_ylim(-0.5 * a / (27 * b**2), 3 * a / (27 * b**2))
    ax.set_xlabel(r"$V_m$ (L mol$^{-1}$)"); ax.set_ylabel(r"$P$ (bar)")
    plot_note(ax, f"{chem(gas)} at {T} K\n$T/T_c$ = {T/Tc:.2f}", loc="upper center")
    ax.axhline(0, color="k", lw=0.5)
    ax.legend(loc="upper right"); plt.show()

interact(_explore_vdw_plot, gas=Dropdown(options=list(VDW.index), value="CO2"),
         T=IntSlider(value=320, min=20, max=900, step=5));
'''

def explore_vdw():
    _run_in_notebook(_CODE_explore_vdw)


# ---- check_3_2() ----
_CODE_check_3_2 = r'''
verify_critical_point(Vc, Tc, Pc)
'''

def check_3_2():
    _run_in_notebook(_CODE_check_3_2)


# ---- check_3_3() ----
_CODE_check_3_3 = r'''
display(crit.round(3))
check_value("Zc (van der Waals)", Zc_vdw, 3 / 8, hint="Use your Vc, Tc and Pc functions with the same a and b.")
'''

def check_3_3():
    _run_in_notebook(_CODE_check_3_3)


# ---- explore_Z() ----
_CODE_explore_Z = r'''
def _explore_Z_plot(gas="N2", T=300):
    a, b = VDW.loc[gas]
    Vm = np.linspace(1.2 * b, 50, 4000)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for T_ref, ls in [(0.6 * a / (R * b), ":"), (2 * a / (R * b), ":")]:
        P = _P_vdw(Vm, T_ref, 1, a, b)
        ax.plot(P, P * Vm / (R * T_ref), ls, color="gray", label=f"{T_ref:.0f} K")
    P = _P_vdw(Vm, T, 1, a, b)
    ax.plot(P, P * Vm / (R * T), lw=2.5, color="C3", label=f"{T} K (slider)")
    ax.axhline(1, color="k", lw=0.8, ls="--")
    ax.set_xlim(0, 500); ax.set_ylim(0, 2)
    ax.set_xlabel(r"$P$ (bar)"); ax.set_ylabel(r"$Z = PV_m/RT$")
    plot_note(ax, f"{chem(gas)}: $T_B$ (vdW) = {a/(R*b):.0f} K", loc="upper left")
    ax.legend(loc="lower right"); plt.show()

interact(_explore_Z_plot, gas=Dropdown(options=list(VDW.index), value="N2"),
         T=IntSlider(value=300, min=50, max=3000, step=25));
'''

def explore_Z():
    _run_in_notebook(_CODE_explore_Z)


# ---- check_5_1() ----
_CODE_check_5_1 = r'''
check_derivative("(∂f/∂x)_y", f_hw1, dfdx, "x", TEST_POINTS)
check_derivative("(∂f/∂y)_x", f_hw1, dfdy, "y", TEST_POINTS)
check_derivative("(∂²f/∂x²)_y", f_hw1, d2fdx2, "xx", TEST_POINTS)
check_derivative("(∂²f/∂y²)_x", f_hw1, d2fdy2, "yy", TEST_POINTS)
'''

def check_5_1():
    _run_in_notebook(_CODE_check_5_1)


# ---- check_5_2() ----
_CODE_check_5_2 = r'''
check_derivative("∂²f/∂y∂x", f_hw1, d2f_dydx, "xy", TEST_POINTS)
check_derivative("∂²f/∂x∂y", f_hw1, d2f_dxdy, "yx", TEST_POINTS)
if done(d2f_dydx, 1.0, 1.0) and done(d2f_dxdy, 1.0, 1.0):
    compare_mixed_partials(d2f_dydx, d2f_dxdy)
'''

def check_5_2():
    _run_in_notebook(_CODE_check_5_2)


# ---- check_5_3() ----
_CODE_check_5_3 = r'''
check_derivative("∂/∂V (∂P/∂T)_V", P_vdw_VT, d2P_dVdT, "xy", VT_POINTS)
check_derivative("∂/∂T (∂P/∂V)_T", P_vdw_VT, d2P_dTdV, "yx", VT_POINTS)
'''

def check_5_3():
    _run_in_notebook(_CODE_check_5_3)
