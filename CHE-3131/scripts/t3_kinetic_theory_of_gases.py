"""
t3_kinetic_theory_of_gases.py: course script for the notebook "Kinetic Theory of Gases: The Maxwell–Boltzmann Distribution".
Loaded in the notebook with:  %run t3_kinetic_theory_of_gases.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

from scipy.integrate import quad
R = 8.314   # J/(mol·K)
MOLAR_MASS = {"H2": 2.016e-3, "He": 4.003e-3, "N2": 28.01e-3, "O2": 32.00e-3, "CO2": 44.01e-3, "Xe": 131.3e-3}  # kg/mol

def _f_MB(v, M, T):
    a = M / (2 * R * T)
    return 4 * np.pi * (a / np.pi) ** 1.5 * v**2 * np.exp(-a * v**2)

def _speeds(M, T):
    return np.sqrt(2 * R * T / M), np.sqrt(8 * R * T / (np.pi * M)), np.sqrt(3 * R * T / M)

def simulate_gas(N=300, box=100.0, radius=1.5, steps=1500, dt=0.1, v0=1.0, seed=7, save_every=15):
    """2D hard-disk gas (mass = 1). Every particle starts with the SAME speed v0."""
    rng = np.random.default_rng(seed)
    side = int(np.ceil(np.sqrt(N)))
    grid = (np.arange(side) + 0.5) * box / side
    X, Y = np.meshgrid(grid, grid)
    pos = np.c_[X.ravel(), Y.ravel()][:N] + rng.uniform(-0.3, 0.3, (N, 2))
    ang = rng.uniform(0, 2 * np.pi, N)
    vel = v0 * np.c_[np.cos(ang), np.sin(ang)]
    speeds, frames = [], []
    iu = np.triu_indices(N, 1)
    for step in range(steps + 1):
        if step % save_every == 0:
            frames.append(pos.copy())
            speeds.append(np.linalg.norm(vel, axis=1))
        pos += vel * dt
        for d in (0, 1):                                    # bounce off the walls
            low, high = pos[:, d] < radius, pos[:, d] > box - radius
            vel[low | high, d] *= -1
            pos[low, d] = radius; pos[high, d] = box - radius
        diff = pos[:, None, :] - pos[None, :, :]
        d2 = (diff**2).sum(-1)
        close = d2[iu] < (2 * radius) ** 2
        for i, j in zip(iu[0][close], iu[1][close]):        # elastic collisions between equal masses
            rij = pos[i] - pos[j]
            vij = vel[i] - vel[j]
            approach = vij @ rij
            if approach < 0:
                impulse = approach / (rij @ rij) * rij
                vel[i] -= impulse; vel[j] += impulse
    return np.array(frames), np.array(speeds), box


# ---- explore_MB() ----
_CODE_explore_MB = r'''
def _explore_MB_plot(gas="N2", T=298):
    M = MOLAR_MASS[gas]
    v = np.linspace(0, 4000, 800)
    vmp, vavg, vrms = _speeds(M, T)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(v, _f_MB(v, MOLAR_MASS["N2"], 298), "--", color="gray", label=r"N$_2$, 298 K")
    ax.plot(v, _f_MB(v, M, T), lw=2.5, color="C0", label=f"{chem(gas)}, {T} K")
    for val, lab, c in [(vmp, r"$v_{mp}$", "C1"), (vavg, r"$\langle v \rangle$", "C2"), (vrms, r"$v_{rms}$", "C3")]:
        ax.axvline(val, color=c, ls=":", label=f"{lab} = {val:.0f} m s$^{{-1}}$")
    ax.set_xlabel(r"speed, $v$ (m s$^{-1}$)"); ax.set_ylabel(r"$f(v)$ (s m$^{-1}$)")
    ax.legend(loc="upper right", fontsize=11); plt.show()

interact(_explore_MB_plot, gas=Dropdown(options=list(MOLAR_MASS), value="N2"),
         T=IntSlider(value=298, min=50, max=2000, step=25));
'''

def explore_MB():
    _run_in_notebook(_CODE_explore_MB)


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("f_MB", f_MB, _f_MB, [(500.0, 28.01e-3, 298), (1500.0, 4.003e-3, 1000), (200.0, 0.044, 200)], rtol=1e-6)
check_value("normalization (area = 1)", area, 1.0, rtol=1e-6)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- check_1_2() ----
_CODE_check_1_2 = r'''
vmp, vavg, vrms = _speeds(M, T)
print(f"formulas: v_mp = {vmp:.1f}, <v> = {vavg:.1f}, v_rms = {vrms:.1f} m/s")
check_value("<v>", v_avg_numeric, vavg, rtol=1e-4)
check_value("v_rms", v_rms_numeric, vrms, rtol=1e-4)
check_value("v_mp", v_mp_numeric, vmp, rtol=1e-3, hint="v[np.argmax(f_MB(v, M, T))]")
'''

def check_1_2():
    _run_in_notebook(_CODE_check_1_2)


# ---- check_1_3() ----
_CODE_check_1_3 = r'''
print("fraction faster than 1000 m/s at 298 K :", frac_298)
print("fraction faster than 1000 m/s at 1000 K:", frac_1000)
check_value("fraction at 298 K", frac_298, quad(lambda x: _f_MB(x, MOLAR_MASS["N2"], 298), 1000, np.inf)[0], rtol=1e-4)
check_value("fraction at 1000 K", frac_1000, quad(lambda x: _f_MB(x, MOLAR_MASS["N2"], 1000), 1000, np.inf)[0], rtol=1e-4)
'''

def check_1_3():
    _run_in_notebook(_CODE_check_1_3)


# ---- explore_sim() ----
_CODE_explore_sim = r'''
def _explore_sim_plot(snapshot=0):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5))
    ax1.scatter(frames[snapshot][:, 0], frames[snapshot][:, 1], s=12, c=speeds[snapshot], cmap="coolwarm", vmin=0, vmax=3)
    ax1.set_xlim(0, box); ax1.set_ylim(0, box); ax1.set_aspect("equal"); ax1.set_xticks([]); ax1.set_yticks([])
    ax1.set_xlabel(f"snapshot {snapshot} (color = speed)")
    window = speeds[max(0, snapshot - 5): snapshot + 1].ravel()   # pool a few snapshots for a smoother histogram
    ax2.hist(window, bins=30, range=(0, 3.5), density=True, alpha=0.6, edgecolor="k", label="simulation")
    v = np.linspace(0, 3.5, 200)
    ax2.plot(v, v / kT * np.exp(-v**2 / (2 * kT)), "k-", lw=2, label="2D Maxwell–Boltzmann")
    ax2.set_xlabel(r"speed, $v$ (reduced units)"); ax2.set_ylabel(r"$f(v)$"); ax2.set_ylim(0, 2.5); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()

interact(_explore_sim_plot, snapshot=IntSlider(value=0, min=0, max=len(frames) - 1, step=1));
'''

def explore_sim():
    _run_in_notebook(_CODE_explore_sim)


# ---- check_3_0() ----
_CODE_check_3_0 = r'''
if lam is not ...:
    print(f"λ = {lam*1e9:.1f} nm,  z = {z:.2e} s⁻¹")
check_value("mean free path", lam, kB * T / (np.sqrt(2) * sigma * P), rtol=1e-3)
check_value("collision frequency", z, _speeds(MOLAR_MASS["N2"], T)[1] / (kB * T / (np.sqrt(2) * sigma * P)), rtol=1e-2)
'''

def check_3_0():
    _run_in_notebook(_CODE_check_3_0)
