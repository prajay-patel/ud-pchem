"""
s1_statistical_mechanics.py: course script for the notebook
"Statistical Mechanics: The Boltzmann Distribution and Partition Functions".
Loaded in the notebook with:  %run s1_statistical_mechanics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _todo, _encode

from math import factorial as _factorial
import pandas as pd

# ------------------------------------------------------------------ constants (SI, wavenumbers in cm^-1)
h = 6.62607015e-34        # J s
c_cm = 2.99792458e10      # speed of light in cm/s
kB = 1.380649e-23         # J/K
NA = 6.02214076e23        # 1/mol
R = kB * NA               # J/(mol K)
amu = 1.66053906660e-27   # kg
hc_k = h * c_cm / kB      # cm K   (energy in cm^-1 times hc_k = temperature in K)

# ------------------------------------------------------------------ molecular data
# m (amu), B and nu (harmonic wavenumber) in cm^-1, symmetry number sigma, and the
# electronic levels as (energy in cm^-1, degeneracy).
MOLECULES = {
    "H2":  dict(m=2.016,  B=60.853, nu=4401.2, sigma=2, elec=[(0.0, 1)]),
    "HCl": dict(m=36.461, B=10.593, nu=2990.9, sigma=1, elec=[(0.0, 1)]),
    "N2":  dict(m=28.014, B=1.998,  nu=2358.6, sigma=2, elec=[(0.0, 1)]),
    "CO":  dict(m=28.010, B=1.931,  nu=2169.8, sigma=1, elec=[(0.0, 1)]),
    "O2":  dict(m=31.999, B=1.4456, nu=1580.2, sigma=2, elec=[(0.0, 3), (7918.1, 2), (13195.1, 1)]),
    "NO":  dict(m=30.006, B=1.672,  nu=1904.2, sigma=1, elec=[(0.0, 2), (121.1, 2)]),
    "Cl2": dict(m=70.906, B=0.2440, nu=559.7,  sigma=2, elec=[(0.0, 1)]),
    "I2":  dict(m=253.81, B=0.0374, nu=214.5,  sigma=2, elec=[(0.0, 1)]),
}
MOL_TEX = {k: chem(k) for k in MOLECULES}

# Approximate constant-pressure heat capacities from the NIST-JANAF tables, J/(mol K)
CP_DATA = pd.DataFrame({
    "T (K)":          [298.15, 400, 500, 600, 800, 1000, 1500, 2000],
    "N2 Cp (J/mol K)": [29.12, 29.25, 29.58, 30.11, 31.43, 32.70, 34.85, 36.01],
    "Cl2 Cp (J/mol K)": [33.95, 35.30, 36.06, 36.55, 37.12, 37.46, 37.96, 38.31],
})

# ------------------------------------------------------------------ reference functions (used by the checks)
def _boltzmann(energies, degeneracies, T):
    e = np.asarray(energies, dtype=float); g = np.asarray(degeneracies, dtype=float)
    w = g * np.exp(-(e - e.min()) * hc_k / T)
    return w / w.sum()

def _q_trans(m_amu, T, V):
    return (2 * np.pi * m_amu * amu * kB * T / h**2) ** 1.5 * V

def _rot_levels(B, T):
    Jmax = int(np.sqrt(60 * np.max(T) / (hc_k * B))) + 10
    return np.arange(Jmax + 1)

def _q_rot_sum(B, T, sigma=1):
    J = _rot_levels(B, T)
    return np.sum((2 * J + 1) * np.exp(-hc_k * B * J * (J + 1) / T)) / sigma

def _q_rot_highT(B, T, sigma=1):
    return T / (sigma * hc_k * B)

def _q_vib(nu, T):
    return 1.0 / (1.0 - np.exp(-hc_k * nu / T))

def _q_elec(levels, T):
    return sum(g * np.exp(-e * hc_k / T) for e, g in levels)

def _U_vib_molar(nu, T):        # J/mol, zero of energy at v = 0
    th = hc_k * nu
    return R * th / np.expm1(th / T)

def _Cv_vib_molar(nu, T):       # J/(mol K), the Einstein function
    x = hc_k * nu / T
    return R * x**2 * np.exp(-x) / (-np.expm1(-x)) ** 2      # written with exp(-x) so it can't overflow

def _Cv_from_levels(eps_cm, g, T):
    """Heat capacity (J/mol K) of a set of levels from the energy fluctuation <E^2> - <E>^2."""
    T = np.atleast_1d(np.asarray(T, dtype=float))
    x = np.asarray(eps_cm, dtype=float)[None, :] * hc_k / T[:, None]     # epsilon / kT
    w = np.asarray(g, dtype=float)[None, :] * np.exp(-(x - x.min(axis=1, keepdims=True)))
    p = w / w.sum(axis=1, keepdims=True)
    return R * ((p * x**2).sum(axis=1) - (p * x).sum(axis=1) ** 2)

def _Cv_rot_sum(B, T):
    J = _rot_levels(B, T)
    return _Cv_from_levels(B * J * (J + 1), 2 * J + 1, T)

def _Cv_elec(levels, T):
    if len(levels) == 1:
        return np.zeros_like(np.atleast_1d(np.asarray(T, dtype=float)))
    e, g = zip(*levels)
    return _Cv_from_levels(e, g, T)

def _Cv_diatomic(B, nu, T):     # the student model: translation + high-T rotation + Einstein vibration
    return 1.5 * R + R + _Cv_vib_molar(nu, T)

def _S_from_lnq(lnq, T, dT=1e-3):
    """Molar entropy of an internal mode from ln q(T): S = R [ln q + T d(ln q)/dT]."""
    return R * (lnq(T) + T * (lnq(T * (1 + dT)) - lnq(T * (1 - dT))) / (2 * T * dT))

def _S_trans_molar(m_amu, T, P=1e5):
    return R * (np.log(_q_trans(m_amu, T, kB * T / P)) + 2.5)

# hidden keys
_KEY_p_I2 = _encode(_boltzmann(214.5 * np.arange(60), np.ones(60), 298.15)[1])
_KEY_S_Ar = _encode(_S_trans_molar(39.948, 298.15))
_KEY_A_Ar = _encode(-R * 298.15 * (np.log(_q_trans(39.948, 298.15, kB * 298.15 / 1e5)) + 1))
_KEY_q_NO = _encode(_q_elec(MOLECULES["NO"]["elec"], 298.15))


# ------------------------------------------------------------------ helpers
def _ns():
    """The notebook's variables, so the checks can see what you computed."""
    from IPython import get_ipython
    ip = get_ipython()
    return ip.user_ns if ip is not None else globals()

def _get(name):
    return _ns().get(name, ...)

def _works(func, *args):
    """True if a student's function runs and returns numbers."""
    if not callable(func):
        return False
    try:
        r = func(*args)
        if _todo(r):
            return False
        np.asarray(r, dtype=float)
        return True
    except Exception:
        return False

_WAIT = "[To do] The plot appears once your functions above work."


# ================================================================== Part 1
def _configurations(N, E):
    """All ways to put E quanta on N oscillators (equally spaced levels): occupation numbers n_0, n_1, ..."""
    out = []
    def parts(rem, maxpart, cur):
        if rem == 0:
            out.append(cur[:]); return
        for p in range(min(rem, maxpart), 0, -1):
            if len(cur) < N:
                cur.append(p); parts(rem - p, p, cur); cur.pop()
    parts(E, E, [])
    configs = []
    for part in out:                       # part = energies of the excited oscillators
        n = np.zeros(E + 1, dtype=int)
        for p in part:
            n[p] += 1
        n[0] = N - len(part)
        W = _factorial(N)
        for k in n:
            W //= _factorial(int(k))
        configs.append((W, n))
    configs.sort(key=lambda c: -c[0])
    return configs


def _explore_configurations_plot(N=20, E=10):
    configs = _configurations(N, E)
    Ws = np.array([float(c[0]) for c in configs]); total = Ws.sum()
    n_best = configs[0][1]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    show = min(25, len(configs))
    ax1.bar(range(1, show + 1), Ws[:show] / total, color="C0")
    ax1.set_xlabel("configuration (ranked by weight)"); ax1.set_ylabel(r"$W / \sum W$")
    plot_note(ax1, f"$N$ = {N} oscillators, $E$ = {E} quanta\n{len(configs)} configurations\n"
                   f"top one: {Ws[0] / total:.1%} of all microstates", loc="upper right")
    levels = np.arange(E + 1)
    ax2.bar(levels, n_best / N, color="C0", alpha=0.7, label="most probable configuration")
    nbar = E / N; x = nbar / (1 + nbar)              # Boltzmann: p_n = (1 - x) x^n with <n> = E/N
    lv = np.linspace(0, E, 200)
    ax2.plot(lv, (1 - x) * x**lv, "k--", lw=2, label=r"Boltzmann: $p_n \propto e^{-n\varepsilon/k_BT}$")
    ax2.set_xlabel(r"level $n$ (energy $n\varepsilon$)"); ax2.set_ylabel(r"fraction in level, $n_i/N$")
    ax2.set_xlim(-0.6, min(E, 12) + 0.6); ax2.legend(loc="upper right")
    plt.tight_layout(); plt.show()


def explore_configurations():
    interact(_explore_configurations_plot, N=IntSlider(value=20, min=3, max=60, step=1),
             E=IntSlider(value=10, min=1, max=20, step=1))


_SCHEMES = {
    "I2 vibration (harmonic oscillator)": lambda: (214.5 * np.arange(40), np.ones(40)),
    "HCl rotation (rigid rotor)": lambda: (10.593 * np.arange(40) * np.arange(1, 41), 2 * np.arange(40) + 1),
    "two-level system (200 cm⁻¹ gap)": lambda: (np.array([0.0, 200.0]), np.array([1, 1])),
    "NO electronic (two doublets)": lambda: (np.array([0.0, 121.1]), np.array([2, 2])),
}


def _explore_boltzmann_plot(system="I2 vibration (harmonic oscillator)", T=300):
    e, g = _SCHEMES[system]()
    p = _boltzmann(e, g, T)
    q = np.sum(g * np.exp(-e * hc_k / T))
    show = e <= max(e[min(len(e) - 1, 1)] * 1.05, min(e.max(), 12 * kB * T / (h * c_cm)))
    show[:min(len(e), 2)] = True
    fig, ax = plt.subplots(figsize=(9, 6))
    for ei, pi, gi in zip(e[show], p[show], g[show]):
        ax.plot([0, 1], [ei, ei], "k", lw=1.2)
        ax.barh(ei, pi / p.max(), height=(e[show].max() or 1) * 0.025, left=0, color="C0", alpha=0.6)
    ax.set_xlim(0, 1.45); ax.set_xticks([])
    ax.set_xlabel("population of each level (bar length, relative to the largest)")
    ax.set_ylabel(r"energy (cm$^{-1}$)")
    ax.axhline(kB * T / (h * c_cm), color="C3", ls="--", lw=1.5, label=r"$k_BT$")
    ax.legend(loc="lower right")
    plot_note(ax, f"$T$ = {T} K\n$q$ = {q:.3g}\nlowest level: {p[0]:.1%}", loc="upper right")
    plt.tight_layout(); plt.show()


def explore_boltzmann():
    interact(_explore_boltzmann_plot, system=Dropdown(options=list(_SCHEMES), value="I2 vibration (harmonic oscillator)"),
             T=IntSlider(value=300, min=10, max=3000, step=10))


def check_1_1():
    f = _get("boltzmann")
    tests = [([0, 100, 200], [1, 1, 1], 298.15), ([0, 121.1], [2, 2], 150.0),
             ([0, 21.2, 63.6, 127.1], [1, 3, 5, 7], 50.0), ([500, 1500], [1, 3], 1000.0)]
    ok = check_function("boltzmann", f, _boltzmann, tests, rtol=1e-6,
                        hint="divide g·exp(−ε/kT) by the sum over all levels (the partition function)")
    check_hidden("fraction of I₂ in v = 1 at 298 K", _get("p_I2_v1"), _KEY_p_I2, rtol=0.005,
                 hint="use about 50 levels with energies 214.5·v cm⁻¹ and g = 1, then take element [1]")
    if ok and _works(f, [0, 1], [1, 1], 300):
        Ts = np.linspace(20, 1500, 200)
        P = np.array([f(214.5 * np.arange(60), np.ones(60), T)[:4] for T in Ts])
        fig, ax = plt.subplots(figsize=(8, 5))
        for v in range(4):
            ax.plot(Ts, P[:, v], lw=2, label=f"$v$ = {v}")
        ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"fraction of molecules, $p_v$")
        plot_note(ax, r"I$_2$ vibration (your function)", loc="center right"); ax.legend(loc="upper right")
        plt.show()


# ================================================================== Part 2
def check_2_1():
    f = _get("q_trans")
    check_function("q_trans", f, _q_trans, [(39.948, 298.15, 1e-3), (4.0026, 10.0, 1e-6), (2.016, 1000.0, 2.5e-2)],
                   rtol=1e-4, hint="m must be converted from amu to kg (multiply by amu); V is in m³")
    q, N = _get("q_Ar"), _get("N_Ar")
    if _todo(q) or _todo(N):
        print("[To do] q_Ar and N_Ar: not done yet.")
        return
    check_property("q_Ar", np.isclose(float(q), _q_trans(39.948, 298.15, 1e-3), rtol=1e-3),
                   "q_Ar is the translational partition function of Ar in 1.00 L at 298.15 K.",
                   "q_Ar should come from your q_trans() for Ar (39.948 amu) at 298.15 K in 1.00 L = 1.00e-3 m³.")
    check_property("N_Ar", np.isclose(float(N), 1e5 * 1e-3 / (kB * 298.15), rtol=1e-3),
                   "N_Ar is the number of atoms in 1.00 L at 1 bar and 298.15 K.",
                   "N_Ar comes from the ideal gas law, N = PV/(k_B T), with P = 1e5 Pa and V = 1e-3 m³.")


def check_2_2():
    fs, fh = _get("q_rot_sum"), _get("q_rot_highT")
    a = check_function("q_rot_sum", fs, _q_rot_sum, [(10.593, 298.15, 1), (60.853, 50.0, 1), (1.998, 300.0, 2), (60.853, 2000.0, 2)],
                       rtol=1e-4, hint="sum (2J+1)·exp(−hcBJ(J+1)/kT) over enough J (a few hundred is plenty), then divide by σ")
    b = check_function("q_rot_highT", fh, _q_rot_highT, [(10.593, 298.15, 1), (1.998, 300.0, 2)], rtol=1e-6,
                       hint="q_rot ≈ kT / (σ hc B) = T / (σ Θ_rot) with Θ_rot = hc_k·B")
    if a and b:
        Ts = np.geomspace(5, 3000, 150)
        fig, ax = plt.subplots(figsize=(8, 5.5))
        for i, name in enumerate(["H2", "HCl", "N2"]):
            B = MOLECULES[name]["B"]
            ratio = [fs(B, T, 1) / fh(B, T, 1) for T in Ts]
            ax.semilogx(Ts, ratio, lw=2, color=f"C{i}", label=f"{MOL_TEX[name]} ($\\Theta_{{rot}}$ = {hc_k * B:.1f} K)")
        ax.axhline(1, color="k", lw=0.8)
        ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"$q_{rot}$(sum) / $q_{rot}$(high $T$)"); ax.set_ylim(0.95, 2.0)
        ax.legend(loc="upper right"); plt.show()


def check_2_3():
    f = _get("q_vib")
    ok = check_function("q_vib", f, _q_vib, [(214.5, 298.15), (2358.6, 298.15), (2358.6, 3000.0), (559.7, 1000.0)],
                        rtol=1e-6, hint="geometric series: q = 1 / (1 − exp(−hcν̃/kT)), with the zero of energy at v = 0")
    if ok:
        Ts = np.linspace(50, 3000, 200)
        fig, ax = plt.subplots(figsize=(8, 5))
        for i, name in enumerate(["I2", "Cl2", "O2", "N2", "H2"]):
            ax.plot(Ts, [f(MOLECULES[name]["nu"], T) for T in Ts], lw=2, color=f"C{i}", label=MOL_TEX[name])
        ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"$q_{vib}$"); ax.legend(loc="upper left")
        plt.show()


def check_2_4():
    hand, comp = _get("hand_q_elec_NO"), _get("q_elec_NO")
    check_consistency("q_elec of NO at 298 K", hand, comp, rtol=0.005)
    check_hidden("q_elec of NO at 298 K", comp, _KEY_q_NO, rtol=0.002,
                 hint="both levels have g = 2; the upper one is 121.1 cm⁻¹ above the ground state")


def _explore_q_plot(molecule="N2", T=298):
    d = MOLECULES[molecule]
    qs = {"translational\n(per molecule, 1 bar)": _q_trans(d["m"], T, kB * T / 1e5) / 1.0,
          "rotational": _q_rot_sum(d["B"], T, d["sigma"]),
          "vibrational": _q_vib(d["nu"], T),
          "electronic": _q_elec(d["elec"], T)}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw={"width_ratios": [1.4, 1]})
    names = list(qs); vals = np.array(list(qs.values()))
    ax1.bar(range(4), vals, color=["C0", "C1", "C2", "C3"]); ax1.set_yscale("log"); ax1.set_ylim(0.5, 1e9)
    ax1.set_xticks(range(4)); ax1.set_xticklabels(names, fontsize=12); ax1.set_ylabel(r"$q$")
    for i, v in enumerate(vals):
        ax1.text(i, v * 1.6, f"{v:.3g}", ha="center", fontsize=12)
    plot_note(ax1, f"{MOL_TEX[molecule]} at {T} K\n$\\Theta_{{rot}}$ = {hc_k * d['B']:.2f} K\n"
                   f"$\\Theta_{{vib}}$ = {hc_k * d['nu']:.0f} K", loc="upper right")
    # vibrational ladder with populations
    v = np.arange(8); p = _boltzmann(d["nu"] * v, np.ones(8), T)
    for vi, pi in zip(v, p):
        ax2.plot([0, 1], [vi, vi], "k", lw=1)
        ax2.barh(vi, pi, height=0.3, color="C2", alpha=0.7)
        ax2.text(1.02, vi, f"{pi:.2g}", va="center", fontsize=11)
    ax2.set_xlim(0, 1.25); ax2.set_xticks([]); ax2.set_yticks(v)
    ax2.set_ylabel(r"vibrational level $v$"); ax2.set_xlabel("fraction of molecules")
    plt.tight_layout(); plt.show()


def explore_partition_functions():
    interact(_explore_q_plot, molecule=Dropdown(options=list(MOLECULES), value="N2"),
             T=IntSlider(value=298, min=10, max=3000, step=10))


# ================================================================== Part 3
def check_3_1():
    fU, fC = _get("U_vib_molar"), _get("Cv_vib_molar")
    tests = [(2358.6, 298.15), (2358.6, 2000.0), (214.5, 298.15), (559.7, 600.0)]
    a = check_function("U_vib_molar (your finite difference vs. the exact derivative)", fU, _U_vib_molar, tests, rtol=1e-4,
                       hint="U = R T² d(ln q)/dT; take ln of your q_vib at T + dT and T − dT")
    b = check_function("Cv_vib_molar (your finite difference vs. the exact derivative)", fC, _Cv_vib_molar, tests, rtol=1e-3,
                       hint="Cv = dU/dT; use a central difference on your U_vib_molar")
    if a and b:
        check_property("high-T limit", np.isclose(fC(214.5, 5000.0), R, rtol=0.01),
                       "Cv,vib approaches R at high T (equipartition: ½R kinetic + ½R potential).",
                       "At high T, Cv,vib should approach R. Check your derivative.")
        check_property("low-T limit", fC(2358.6, 100.0) < 1e-6 * R,
                       "Cv,vib goes to 0 at low T: the vibration is 'frozen out'.",
                       "At low T, Cv,vib should go to 0.")
        Ts = np.linspace(20, 3000, 200)
        fig, ax = plt.subplots(figsize=(8, 5))
        for i, name in enumerate(["I2", "Cl2", "N2", "H2"]):
            ax.plot(Ts, [fC(MOLECULES[name]["nu"], T) / R for T in Ts], lw=2, color=f"C{i}", label=MOL_TEX[name])
        ax.axhline(1, color="k", ls="--", lw=1)
        ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"$C_{V,vib}/R$"); ax.legend(loc="lower right")
        plt.show()


def check_3_2():
    check_hidden("molar entropy of Ar (Sackur–Tetrode)", _get("S_Ar"), _KEY_S_Ar, rtol=0.002,
                 hint="S_m = R[ln(q/N) + 5/2] with V/N = k_B T / P, so q/N = q_trans(m, T, k_B*T/P)")
    check_hidden("molar Helmholtz energy of Ar", _get("A_Ar"), _KEY_A_Ar, rtol=0.002,
                 hint="A − U₀ = −k_B T ln Q with Q = qᴺ/N!; Stirling gives A_m = −RT[ln(q/N) + 1] (in J/mol)")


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


# ================================================================== Part 4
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


def check_4_1():
    f = _get("Cv_diatomic")
    ok = check_function("Cv_diatomic", f, _Cv_diatomic, [(1.998, 2358.6, 298.15), (0.244, 559.7, 298.15), (1.998, 2358.6, 1500.0)],
                        rtol=1e-4, hint="add (3/2)R for translation, R for rotation (high-T limit) and your Einstein Cv,vib")
    if ok:
        Ts = np.linspace(250, 2100, 200)
        fig, ax = plt.subplots(figsize=(8, 5.5))
        for i, name in enumerate(["N2", "Cl2"]):
            d = MOLECULES[name]
            ax.plot(Ts, [f(d["B"], d["nu"], T) + R for T in Ts], lw=2, color=f"C{i}", label=f"{MOL_TEX[name]} model")
            ax.plot(CP_DATA["T (K)"], CP_DATA[f"{name} Cp (J/mol K)"], "o", color=f"C{i}", ms=8, label=f"{MOL_TEX[name]} NIST-JANAF")
        ax.set_xlabel(r"$T$ (K)"); ax.set_ylabel(r"$C_{P,m}$ (J mol$^{-1}$ K$^{-1}$)")
        ax.legend(loc="lower right", fontsize=11); plt.show()
