"""
q6_hydrogen_atom.py: course script for the notebook "The Hydrogen Atom: Radial Functions and Orbitals".
Loaded in the notebook with:  %run q6_hydrogen_atom.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd
import scipy.special as spe
from scipy.integrate import quad
from math import factorial

def _R_nl(r, n, l):
    """Hydrogen radial function, r in units of a0."""
    coeff = np.sqrt((2.0 / n) ** 3 * factorial(n - l - 1) / (2.0 * n * factorial(n + l)))
    return coeff * np.exp(-r / n) * (2.0 * r / n) ** l * spe.assoc_laguerre(2.0 * r / n, n - l - 1, 2 * l + 1)

def _Y_real(l, m, theta, phi):
    Yc = (lambda L, M: spe.sph_harm_y(L, M, theta, phi)) if hasattr(spe, "sph_harm_y") else (lambda L, M: spe.sph_harm(M, L, phi, theta))
    if m > 0:
        return np.sqrt(2) * (-1) ** m * Yc(l, m).real
    if m < 0:
        return np.sqrt(2) * (-1) ** m * Yc(l, -m).imag
    return Yc(l, 0).real

def _r_avg(n, l):
    return 0.5 * (3 * n**2 - l * (l + 1))

R_H_cm = 109677.58   # Rydberg constant for hydrogen (cm⁻¹)
from scipy.integrate import cumulative_trapezoid, trapezoid
HW6_LINES_NM = np.array([656.46, 486.27, 434.17, 410.29])
ORB_NAMES = {0: 's', 1: 'p', 2: 'd', 3: 'f'}


# ---- explore_radial() ----
_CODE_explore_radial = r'''
def _explore_radial_plot(n=2, l=0):
    if l >= n:
        print(f"⚠️ l must be less than n. For n = {n}, l can be 0 to {n-1}.")
        return
    rmax = 2.5 * n**2 + 5
    r = np.linspace(1e-6, rmax, 3000)
    R = _R_nl(r, n, l)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    ax1.plot(r, R, lw=2); ax1.axhline(0, color="k", lw=0.6)
    s = np.sign(R); idx = np.where(s[1:] != s[:-1])[0]
    ax1.plot(r[idx], np.zeros(len(idx)), "ko")
    ax1.set_xlabel(r"$r$ ($a_0$)"); ax1.set_ylabel(r"$R_{nl}(r)$")
    plot_note(ax1, rf"$R_{{{n}{l}}}$: {len(idx)} radial node(s)", loc="upper right")
    ax2.plot(r, r**2 * R**2, lw=2, color="C3"); ax2.fill_between(r, r**2 * R**2, alpha=0.15, color="C3")
    ax2.axvline(_r_avg(n, l), color="k", ls="--", label=rf"$\langle r \rangle$ = {_r_avg(n, l):.1f} $a_0$")
    ax2.set_xlabel(r"$r$ ($a_0$)"); ax2.set_ylabel(r"$r^2R_{nl}^2$"); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()

interact(_explore_radial_plot, n=IntSlider(value=2, min=1, max=6), l=IntSlider(value=0, min=0, max=5));
'''

def explore_radial():
    _run_in_notebook(_CODE_explore_radial)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("R_nl", R_nl, _R_nl, [(0.5, 1, 0), (3.0, 2, 1), (7.5, 3, 2), (10.0, 4, 1)], rtol=1e-6)
check_value("normalization of 3d", norm_3d, 1.0, rtol=1e-6)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
check_value("most probable r, 1s", r_mp_1s, 1.0, rtol=1e-3)
check_value("most probable r, 2p", r_mp_2p, 4.0, rtol=1e-3)
check_value("<r> for 1s", r_avg_1s, _r_avg(1, 0), rtol=1e-5)
check_value("<r> for 2p", r_avg_2p, _r_avg(2, 1), rtol=1e-5)
check_value("P(r < a0) for 1s", P_inside_a0, 1 - 5 * np.exp(-2), rtol=1e-5)
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- plot_penetration() ----
_CODE_plot_penetration = r'''
r = np.linspace(0, 15, 3000)
plt.figure(figsize=(9, 5.5))
for (n, l, lab) in [(1, 0, "1s"), (2, 0, "2s"), (2, 1, "2p")]:
    P = r**2 * _R_nl(r, n, l) ** 2
    plt.plot(r, P, lw=2, label=lab); plt.fill_between(r, P, alpha=0.1)
plt.xlabel(r"$r$ ($a_0$)"); plt.ylabel(r"$r^2R_{nl}^2$"); plt.legend(loc="upper right")
plot_note(plt.gca(), "2s has an inner lobe\ninside the 1s region", loc="center right")
plt.show()
'''

def plot_penetration():
    _run_in_notebook(_CODE_plot_penetration)


# ---- explore_orbital() ----
_CODE_explore_orbital = r'''
def _explore_orbital_plot(n=3, l=1, m=0):
    if l >= n or abs(m) > l:
        print("⚠️ You need l < n and |m| ≤ l.")
        return
    lim = 2.5 * n**2 + 4
    x, z = np.meshgrid(np.linspace(-lim, lim, 400), np.linspace(-lim, lim, 400))
    r = np.sqrt(x**2 + z**2) + 1e-12
    theta = np.arccos(z / r)
    phi = np.where(x >= 0, 0.0, np.pi)          # in the xz plane, φ is 0 (x > 0) or π (x < 0)
    psi = _R_nl(r, n, l) * _Y_real(l, m, theta, phi)
    vmax = np.abs(psi).max()
    plt.figure(figsize=(7, 6.5))
    plt.contourf(x, z, psi, levels=np.linspace(-vmax, vmax, 41), cmap="RdBu_r")
    plt.colorbar(label=r"$\psi$"); plt.gca().set_aspect("equal")
    plt.xlabel(r"$x$ ($a_0$)"); plt.ylabel(r"$z$ ($a_0$)")
    plot_note(plt.gca(), rf"$\psi_{{{n},{l},{m}}}$ in the $xz$ plane", loc="upper left")
    plt.show()

interact(_explore_orbital_plot, n=IntSlider(value=3, min=1, max=5), l=IntSlider(value=1, min=0, max=4),
         m=IntSlider(value=0, min=-4, max=4));
'''

def explore_orbital():
    _run_in_notebook(_CODE_explore_orbital)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
balmer["measured (nm)"] = [656.3, 486.1, 434.0, 410.2, 397.0]
display(balmer.round(2))
check_value("Balmer wavelengths", balmer["λ (nm)"].tolist() if balmer["λ (nm)"].dtype != object else ...,
            1e7 / (R_H_cm * (0.25 - 1 / n_upper**2)), rtol=1e-6)
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- check_4_1() ----
_CODE_check_4_1 = r'''
plt.show()
'''

def check_4_1():
    _run_in_notebook(_CODE_check_4_1)


# ---- check_4_2() ----
_CODE_check_4_2 = r'''
nodes = pd.DataFrame(rows).set_index("orbital")
display(nodes)
check_value("radial nodes", nodes["radial nodes"].tolist() if ... not in nodes["radial nodes"].tolist() else ..., [3, 2, 1, 0])
check_value("total nodes", nodes["total nodes"].tolist() if ... not in nodes["total nodes"].tolist() else ..., [3, 3, 3, 3])
'''

def check_4_2():
    _run_in_notebook(_CODE_check_4_2)


# ---- check_4_3() ----
_CODE_check_4_3 = r'''
ax.set_xlabel(r"$r$ ($a_0$)"); ax.set_ylabel(r"probability inside $r$"); ax.set_yscale("log")
ax.set_xlim(0, 30); ax.set_ylim(1e-7, 2); ax.axvline(2, color="gray", ls=":"); ax.legend(loc="lower right")
plot_note(ax, "log scale: small inner-region\nprobabilities are visible", loc="upper left", fontsize=11)
plt.show()
print({k: round(float(v), 5) for k, v in P_within_2.items()})
_ref = {f"4{ORB_NAMES[l]}": np.interp(2.0, r, cumulative_trapezoid(r**2 * _R_nl(r, 4, l)**2, r, initial=0)) for l in range(4)}
check_value("probabilities within 2 a0", [P_within_2.get(k, np.nan) for k in _ref] if P_within_2 else ..., list(_ref.values()), rtol=1e-3)
'''

def check_4_3():
    _run_in_notebook(_CODE_check_4_3)


# ---- explore_series() ----
_CODE_explore_series = r'''
def _explore_series_plot(n_lower=1):
    n = np.arange(n_lower + 1, n_lower + 12)
    lam = 1e7 / (R_H_cm * (1 / n_lower**2 - 1 / n**2))
    limit = 1e7 * n_lower**2 / R_H_cm
    fig, ax = plt.subplots(figsize=(11, 3.8))
    for L in HW6_LINES_NM:
        ax.axvline(L, color="k", lw=3, ymin=0.5, ymax=1.0)
    for L in lam:
        ax.axvline(L, color="C3", lw=2, ymin=0.0, ymax=0.5)
    ax.axvline(limit, color="C0", ls="--", lw=2)
    ax.set_xlim(80, 4200); ax.set_xscale("log"); ax.set_yticks([]); ax.set_xlabel(r"wavelength, $\lambda$ (nm)")
    plot_note(ax, f"black: measured (top)\nred: predicted for $n_i$ = {n_lower} (bottom)\nblue dashed: series limit = {limit:.1f} nm", loc="upper left", fontsize=11)
    plt.show()

interact(_explore_series_plot, n_lower=IntSlider(value=1, min=1, max=5));
'''

def explore_series():
    _run_in_notebook(_CODE_explore_series)


# ---- check_4_5() ----
_CODE_check_4_5 = r'''
if R_fit is not ...:
    print(f"R from fit = {R_fit:.1f} cm⁻¹ (R_H = {R_H_cm} cm⁻¹)")
check_property("straight-line fit", None if R_fit is ... else abs(R_fit / R_H_cm - 1) < 0.002,
               "the fitted slope matches the Rydberg constant, so your series assignment is consistent.",
               "the fitted slope doesn't match the Rydberg constant. Is n_i right, and are the n values matched to the lines in order?")
check_consistency("series limit", hand_limit_nm, lam_limit_nm)
check_consistency("ionization energy from n_i", hand_IE_eV, IE_eV)
'''

def check_4_5():
    _run_in_notebook(_CODE_check_4_5)
