"""
s1_statistical_mechanics.py: course script for Notebook S1, "The Boltzmann Distribution and Partition Functions".
Loaded in the notebook with:  %run s1_statistical_mechanics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook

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
DIATOMICS = pd.DataFrame({"molecule": list(MOLECULES), "B (cm⁻¹)": [m["B"] for m in MOLECULES.values()],
                          "wavenumber (cm⁻¹)": [m["nu"] for m in MOLECULES.values()], "sigma": [m["sigma"] for m in MOLECULES.values()]})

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
    interact(_explore_configurations_plot, N=IntSlider(value=5, min=3, max=60, step=1),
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


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_function("boltzmann", boltzmann, _boltzmann, [(np.array([0.0, 100.0, 200.0]), np.array([1, 1, 1]), 298.15), (np.array([0.0, 21.2, 63.6]), np.array([1, 3, 5]), 50.0)],
               hint="Divide the Boltzmann factors by their sum.")
_J = levels["J"]
check_column(levels, "energy", 10.593 * _J * (_J + 1), atol=1e-9)
check_column(levels, "g", 2 * _J + 1)
for _T in (100, 300):
    check_column(levels, f"{_T} K", _boltzmann(10.593 * _J * (_J + 1), 2 * _J + 1, _T), atol=1e-12)
check_plot(ax, lines=2)
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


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


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
check_function("q_rot", q_rot, _q_rot_sum, [(10.593, 298.15, 1), (1.998, 300.0, 2)], hint="Sum the array of terms, then divide by sigma.")
check_function("q_vib", q_vib, _q_vib, [(214.5, 298.15), (2358.6, 3000.0)])
check_column(DIATOMICS, "q rot", [_q_rot_sum(m["B"], 298.15, m["sigma"]) for m in MOLECULES.values()])
check_column(DIATOMICS, "q vib", [_q_vib(m["nu"], 298.15) for m in MOLECULES.values()])
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- graded quiz (questions only; the instructor holds the answers) ----
QUIZZES["S1"] = [
    quiz_number("Two levels have the same degeneracy and are 500 cm⁻¹ apart. What fraction of the molecules is in the upper level at 600 K?"),
    quiz_number("What is the vibrational partition function of F2 (917 cm⁻¹) at 1000 K?"),
    quiz_choice("The vibrational partition function of a molecule is 1.0001. What does this mean?", "Almost all molecules are in the lowest vibrational level",
                "All vibrational levels are equally populated", "The molecule has one vibration", "The molecule can't vibrate"),
    quiz_choice("Why is J = 0 not the most populated rotational level of HCl at 300 K?", "J = 0 has the highest energy", "J = 0 is forbidden",
                "Levels with higher J contain more states", "Molecules can't stop rotating"),
]
