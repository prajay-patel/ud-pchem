"""
q2_particle_in_a_box.py: course script for the notebook "The Particle in a Box (1D, 2D, 3D)".
Loaded in the notebook with:  %run q2_particle_in_a_box.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

from scipy.integrate import trapezoid
import pandas as pd
h = 6.62607015e-34      # J·s
m_e = 9.1093837e-31     # kg
c = 2.99792458e8        # m/s

def _psi_1D(n, x, L):
    return np.sqrt(2 / L) * np.sin(n * np.pi * x / L)

def _E_n(n, L, m=m_e):
    return n**2 * h**2 / (8 * m * L**2)

def _P_quarter(n):
    return 0.25 - np.sin(n * np.pi / 2) / (2 * n * np.pi)

def _polyene_lambda_nm(n_carbons, bond=1.40e-10):
    L = n_carbons * bond
    N = n_carbons                     # one π electron per carbon
    dE = h**2 * (N + 1) / (8 * m_e * L**2)
    return h * c / dE * 1e9

def _levels_3D(nmax=4):
    counts = {}
    for i in range(1, nmax + 1):
        for j in range(1, nmax + 1):
            for k in range(1, nmax + 1):
                E = i**2 + j**2 + k**2
                counts[E] = counts.get(E, 0) + 1
    return counts


# ---- explore_pib() ----
_CODE_explore_pib = r'''
def _explore_pib_plot(levels=5, show="ψ", L=1.0):
    x = np.linspace(0, L, 400)
    fig, ax = plt.subplots(figsize=(9, 8))
    for n in range(1, levels + 1):
        y = _psi_1D(n, x, L) if show == "ψ" else _psi_1D(n, x, L) ** 2
        ax.plot(x, 1.5 * y + n**2, lw=2)
        ax.axhline(n**2, color="gray", lw=0.6, ls=":")
        ax.plot(np.arange(1, n) * L / n, np.full(n - 1, n**2), "ko", ms=5)
        ax.text(L * 1.03, n**2, f"$n$ = {n}, $E$ = {n**2}", va="center", fontsize=12)
    ax.axvline(0, color="k", lw=4); ax.axvline(L, color="k", lw=4)
    ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$E$ (units of $h^2/8mL^2$)"); ax.set_ylim(0, levels**2 + 4)
    plot_note(ax, r"$\psi_n(x)$" if show == "ψ" else r"$|\psi_n(x)|^2$", loc="upper left")
    plt.show()

interact(_explore_pib_plot, levels=IntSlider(value=5, min=1, max=8),
         show=Dropdown(options=["ψ", "|ψ|²"], value="ψ"), L=fixed(1.0));
'''

def explore_pib():
    _run_in_notebook(_CODE_explore_pib)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("psi_1D", psi_1D, _psi_1D, [(1, 0.3, 1.0), (4, 0.71e-9, 1e-9), (2, 2.5, 3.0)])
check_function("E_n", E_n, _E_n, [(1, 1e-9), (3, 0.5e-9), (2, 1e-10, 1.67e-27)], rtol=1e-6)
check_value("normalization of ψ3", norm, 1.0, rtol=1e-4)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_value("P for n = 1 to 30", P, _P_quarter(ns), rtol=1e-4)
check_plot(ax, lines=2)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("polyene_lambda_nm", polyene_lambda_nm, _polyene_lambda_nm, [4, 6, 10], rtol=1e-4)
check_value("the PIB λ (nm) column", ... if polyenes["PIB λ (nm)"].iloc[0] is ... else polyenes["PIB λ (nm)"],
            _polyene_lambda_nm(polyenes["carbons"]), rtol=1e-3)
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- explore_2D() ----
_CODE_explore_2D = r'''
def _explore_2D_plot(nx=1, ny=2, Lx_over_Ly=1.0):
    Lx, Ly = Lx_over_Ly, 1.0
    x, y = np.meshgrid(np.linspace(0, Lx, 150), np.linspace(0, Ly, 150))
    psi = np.sin(nx * np.pi * x / Lx) * np.sin(ny * np.pi * y / Ly)
    E = nx**2 / Lx**2 + ny**2 / Ly**2
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.contourf(x, y, psi, levels=21, cmap="RdBu_r")
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    plot_note(ax, rf"$\psi_{{{nx}{ny}}}$: $E$ = {E:.3f} $h^2/8mL_y^2$", loc="upper left")
    plt.show()

interact(_explore_2D_plot, nx=IntSlider(value=1, min=1, max=5), ny=IntSlider(value=2, min=1, max=5),
         Lx_over_Ly=FloatSlider(value=1.0, min=0.5, max=2.0, step=0.1));
'''

def explore_2D():
    _run_in_notebook(_CODE_explore_2D)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
table = pd.Series(levels, name="degeneracy").sort_index().to_frame()
table.index.name = "E (h²/8mL²)"
if len(table):
    display(table.head(10).T)
check_value("first 10 levels (energies)", list(table.index[:10]) if len(table) >= 10 else ..., sorted(_levels_3D())[:10])
check_value("first 10 degeneracies", list(table["degeneracy"][:10]) if len(table) >= 10 else ...,
            [_levels_3D()[E] for E in sorted(_levels_3D())[:10]])
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- explore_splitting() ----
_CODE_explore_splitting = r'''
def _explore_splitting_plot(Lx=1.0, Ly=1.0, Lz=1.0):
    states = [(i, j, k) for i in range(1, 4) for j in range(1, 4) for k in range(1, 4)]
    groups = {}
    for i, j, k in states:
        E = round(i**2 / Lx**2 + j**2 / Ly**2 + k**2 / Lz**2, 3)
        groups.setdefault(E, []).append(f"{i}{j}{k}")
    fig, ax = plt.subplots(figsize=(8, 6))
    for E, names in groups.items():
        if E > 20:
            continue
        ax.plot([0, 1], [E, E], lw=2)
        ax.text(1.05, E, f"×{len(names)}: " + ", ".join(names), fontsize=7, va="center")
    ax.set_xlim(0, 2.2); ax.set_xticks([]); ax.set_ylabel(r"$E$ (units of $h^2/8m$)")
    plot_note(ax, f"$L_x : L_y : L_z$ = {Lx} : {Ly} : {Lz}", loc="lower right"); ax.set_ylim(0, 20)
    plt.show()

interact(_explore_splitting_plot, Lx=FloatSlider(value=1.0, min=0.8, max=1.5, step=0.05),
         Ly=FloatSlider(value=1.0, min=0.8, max=1.5, step=0.05), Lz=FloatSlider(value=1.0, min=0.8, max=1.5, step=0.05));
'''

def explore_splitting():
    _run_in_notebook(_CODE_explore_splitting)


# ---- explore_3D() ----
_CODE_explore_3D = r'''
g = np.linspace(0, 1, 11)
X3, Y3, Z3 = np.meshgrid(g, g, g)

def _explore_3D_plot(nx=2, ny=1, nz=1, elevation=20, azimuth=-60):
    psi = np.sin(nx * np.pi * X3) * np.sin(ny * np.pi * Y3) * np.sin(nz * np.pi * Z3)
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(projection="3d")
    ax.scatter(X3, Y3, Z3, c=psi, cmap="RdBu_r", s=40 * abs(psi) + 2, alpha=0.6, vmin=-1, vmax=1)
    plot_note(ax, rf"$\psi_{{{nx}{ny}{nz}}}$: $E$ = {nx**2 + ny**2 + nz**2} $h^2/8mL^2$", loc="upper left")
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.view_init(elevation, azimuth)
    plt.show()

interact(_explore_3D_plot, nx=IntSlider(value=2, min=1, max=3), ny=IntSlider(value=1, min=1, max=3),
         nz=IntSlider(value=1, min=1, max=3), elevation=IntSlider(value=20, min=0, max=90, step=10),
         azimuth=IntSlider(value=-60, min=-180, max=180, step=15));
'''

def explore_3D():
    _run_in_notebook(_CODE_explore_3D)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["Q2"] = [
    quiz_choice("In units of h²/8mL², how far apart are the n = 4 and n = 5 levels of a 1D box?", "1", "5", "9", "25"),
    quiz_number("For the n = 2 state, what is the probability of finding the particle between x = 0 and x = 0.10 L?"),
    quiz_number("What absorption wavelength does the box model predict for a polyene with 12 carbons, in nm?"),
    quiz_choice("How many states of a cubic box have an energy of 22 h²/8mL²?", "1", "3", "6", "9"),
]
