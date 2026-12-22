"""
q4_rigid_rotor_spherical_harmonics.py: course script for the notebook "The Rigid Rotor and Spherical Harmonics".
Loaded in the notebook with:  %run q4_rigid_rotor_spherical_harmonics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd
import scipy.special as _sp
from scipy.integrate import trapezoid
from matplotlib import cm

def Y_complex(l, m, theta, phi):
    """Complex spherical harmonic Y_l^m. theta = polar angle (0..π), phi = azimuthal angle (0..2π).
    Works with both new SciPy (sph_harm_y) and old SciPy (sph_harm)."""
    if hasattr(_sp, "sph_harm_y"):
        return _sp.sph_harm_y(l, m, theta, phi)
    return _sp.sph_harm(m, l, phi, theta)

def Y_real(l, m, theta, phi):
    """Real spherical harmonics (the familiar p_x, p_y, d_xy, ... shapes)."""
    if m > 0:
        return np.sqrt(2) * (-1) ** m * Y_complex(l, m, theta, phi).real
    if m < 0:
        return np.sqrt(2) * (-1) ** m * Y_complex(l, -m, theta, phi).imag
    return Y_complex(l, 0, theta, phi).real

REAL_NAMES = {(0, 0): r"$s$", (1, -1): r"$p_y$", (1, 0): r"$p_z$", (1, 1): r"$p_x$",
              (2, -2): r"$d_{xy}$", (2, -1): r"$d_{yz}$", (2, 0): r"$d_{z^2}$", (2, 1): r"$d_{xz}$", (2, 2): r"$d_{x^2-y^2}$"}

_th = np.linspace(0, np.pi, 181)
_ph = np.linspace(0, 2 * np.pi, 361)
_TH, _PH = np.meshgrid(_th, _ph, indexing="ij")

def draw_ring_diagram(m_values, energies_eV, n_electrons=6):
    """Energy-level (term) diagram for a particle on a ring, filled with electrons."""
    fig, ax = plt.subplots(figsize=(7, 6))
    left = n_electrons
    for m, E in zip(m_values, energies_eV):
        states = [0] if m == 0 else [-m, m]
        for k, mm in enumerate(states):
            x0 = 0.2 + 0.5 * k if m else 0.45
            ax.plot([x0, x0 + 0.35], [E, E], "k-", lw=3)
            fill = min(2, left); left -= fill
            ax.text(x0 + 0.175, E, {2: "↑↓", 1: "↑", 0: ""}[fill], ha="center", va="center", fontsize=13, fontweight="bold")
            ax.text(x0 + 0.175, E - 0.035 * max(energies_eV), f"$m_l$ = {mm:+d}" if mm else "$m_l$ = 0", ha="center", va="top", fontsize=11)
    ax.set_xlim(0, 1.6); ax.set_xticks([]); ax.set_ylabel("energy (eV)")
    ax.set_ylim(-0.1 * max(energies_eV), 1.12 * max(energies_eV))
    plot_note(ax, f"particle on a ring\n{n_electrons} π electrons", loc="center right")
    plt.show()

def _overlap(l1, m1, l2, m2):
    f = Y_real(l1, m1, _TH, _PH) * Y_real(l2, m2, _TH, _PH) * np.sin(_TH)
    return trapezoid(trapezoid(f, _ph, axis=1), _th)


# ---- explore_ring() ----
_CODE_explore_ring = r'''
def _explore_ring_plot(m=2.0):
    phi = np.linspace(0, 2 * np.pi, 600)
    r = 1 + 0.3 * np.cos(m * phi)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.plot(np.cos(phi), np.sin(phi), "k:", lw=1)
    ax.plot(r * np.cos(phi), r * np.sin(phi), lw=2.5, color="C3")
    ax.plot([1, r[-1]], [0, 0], "o-", color="C0", ms=6)
    ax.set_aspect("equal"); ax.axis("off")
    ok = "single-valued ✓" if float(m).is_integer() else r"not single-valued after $2\pi$ ✗"
    plot_note(ax, rf"Re $\psi_m$, $m$ = {m}" + "\n" + rf"$E$ = {m**2:.2f} $\hbar^2/2I$" + "\n" + ok, loc="upper left")
    plt.show()

interact(_explore_ring_plot, m=FloatSlider(value=2.0, min=0, max=6, step=0.25));
'''

def explore_ring():
    _run_in_notebook(_CODE_explore_ring)


# ---- explore_Ylm() ----
_CODE_explore_Ylm = r'''
TH, PH = np.meshgrid(np.linspace(0, np.pi, 80), np.linspace(0, 2 * np.pi, 120), indexing="ij")

def _explore_Ylm_plot(l=1, m=0, kind="real", elevation=20, azimuth=30):
    if abs(m) > l:
        print(f"⚠️ |m| must be ≤ l. For l = {l}, m runs from {-l} to {l}.")
        return
    Y = Y_real(l, m, TH, PH) if kind == "real" else np.abs(Y_complex(l, m, TH, PH))
    r = np.abs(Y)
    x, y, z = r * np.sin(TH) * np.cos(PH), r * np.sin(TH) * np.sin(PH), r * np.cos(TH)
    colors = cm.coolwarm(0.5 + 0.5 * np.sign(Y)) if kind == "real" else cm.viridis(r / r.max())
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(x, y, z, facecolors=colors, rstride=1, cstride=1, linewidth=0, antialiased=False)
    lim = r.max()
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim); ax.set_box_aspect([1, 1, 1])
    ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_zlabel("z"); ax.view_init(elevation, azimuth)
    name = REAL_NAMES.get((l, m), "") if kind == "real" else "|Y|"
    plot_note(ax, f"{kind} " + rf"$Y_{{{l}}}^{{{m}}}$  " + name, loc="upper left")
    plt.show()

interact(_explore_Ylm_plot, l=IntSlider(value=1, min=0, max=4), m=IntSlider(value=0, min=-4, max=4),
         kind=Dropdown(options=["real", "complex"], value="real"),
         elevation=IntSlider(value=20, min=-90, max=90, step=10), azimuth=IntSlider(value=30, min=-180, max=180, step=15));
'''

def explore_Ylm():
    _run_in_notebook(_CODE_explore_Ylm)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
display(levels)
check_value("E (cm⁻¹)", levels["E (cm⁻¹)"].tolist() if levels["E (cm⁻¹)"].dtype != object else ..., B * J * (J + 1))
check_value("degeneracy", levels["degeneracy"].tolist() if levels["degeneracy"].dtype != object else ..., 2 * J + 1)
check_value("ΔE to next", levels["ΔE to next (cm⁻¹)"].tolist() if levels["ΔE to next (cm⁻¹)"].dtype != object else ..., 2 * B * (J + 1),
            hint="ΔE = B(J+1)(J+2) − BJ(J+1)")
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- check_2_2() ----
_CODE_check_2_2 = r'''
states = [(l, m) for l in range(3) for m in range(-l, l + 1)]
if done(overlap, 1, 0, 1, 0):
    S = np.array([[overlap(*a, *b) for b in states] for a in states])
    plt.figure(figsize=(6.5, 5.5))
    plt.imshow(S, cmap="RdBu_r", vmin=-1, vmax=1)
    labels = [REAL_NAMES[s] for s in states]
    plt.xticks(range(9), labels, rotation=60); plt.yticks(range(9), labels)
    plt.colorbar(label=r"$\langle Y_i | Y_j \rangle$"); plt.show()
    check_value("overlap matrix = identity", S, np.eye(9), atol=1e-3)
'''

def check_2_2():
    _run_in_notebook(_CODE_check_2_2)


# ---- check_2_3() ----
_CODE_check_2_3 = r'''
if px is not ... and py is not ...:
    print("largest imaginary part of px:", np.abs(np.imag(px)).max())
    print("largest imaginary part of py:", np.abs(np.imag(py)).max())
check_value("p_x is real", np.abs(np.imag(px)).max() if px is not ... else ..., 0.0, atol=1e-12)
check_value("p_x = √(3/4π) sinθ cosφ", np.real(px) if px is not ... else ..., np.sqrt(3 / (4 * np.pi)) * np.sin(TH2) * np.cos(PH2), atol=1e-10)
check_value("p_y = √(3/4π) sinθ sinφ", np.real(py) if py is not ... else ..., np.sqrt(3 / (4 * np.pi)) * np.sin(TH2) * np.sin(PH2), atol=1e-10)
'''

def check_2_3():
    _run_in_notebook(_CODE_check_2_3)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
if energies_eV is not ...:
    draw_ring_diagram(m_values, energies_eV, n_electrons=6)
check_consistency("benzene λ", hand_lam_nm, lam_nm)
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- check_3_2() ----
_CODE_check_3_2 = r'''
for name, d in [("d_plus", d_plus), ("d_minus", d_minus)]:
    if d is ...:
        print(f"[To do] {name}: not done yet."); continue
    real = np.abs(np.imag(d)).max() < 1e-12
    match = [REAL_NAMES[(2, m)] for m in range(-2, 3) if np.allclose(np.real(d), Y_real(2, m, TH2, PH2), atol=1e-10)]
    check_property(name + " is real", real, f"{name} is real everywhere.", f"{name} still has an imaginary part.")
    check_property(name + " matches a real d orbital", bool(match),
                   f"{name} is one of the real d orbitals. Use explore_Ylm() with l = 2 to find out which one.",
                   f"{name} doesn't match a real d orbital. Check the signs and the factor of 1j.")
'''

def check_3_2():
    _run_in_notebook(_CODE_check_3_2)
