"""
q8_mo_diagrams_diatomics.py: course script for the notebook "Molecular Orbital Diagrams of Diatomic Molecules (with Psi4)".
Loaded in the notebook with:  %run q8_mo_diagrams_diatomics.py
Students do not need to read or edit this file.
"""
from pchem_common import *
from pchem_common import _run_in_notebook, _todo

import pandas as pd
EV = 27.211386
from scipy.linalg import eigh

def two_level_diagram(E_A, E_B, energies, coeffs, labels=("H 1s", "F 2p")):
    """Draw a two-atom MO diagram: atomic levels on the sides, MOs in the middle."""
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot([0, 1], [E_A, E_A], "C0-", lw=3); ax.text(0.5, E_A + 0.3, labels[0], ha="center", fontsize=13)
    ax.plot([4, 5], [E_B, E_B], "C3-", lw=3); ax.text(4.5, E_B - 0.3, labels[1], ha="center", va="top", fontsize=13)
    for E, c, name in zip(energies, coeffs.T, ["bonding", "antibonding"]):
        ax.plot([2, 3], [E, E], "k-", lw=3)
        ax.plot([1, 2], [E_A, E], "k:", lw=1); ax.plot([3, 4], [E, E_B], "k:", lw=1)
        above = name == "antibonding"
        ax.text(2.5, E + (0.25 if above else -0.3), f"{name}: {E:.2f} eV\n$c_H$ = {c[0]:+.3f}, $c_F$ = {c[1]:+.3f}",
                ha="center", va="bottom" if above else "top", fontsize=11)
    ax.text(2.5, energies[0], "↑↓", ha="center", va="center", fontsize=14, fontweight="bold")
    ax.set_xticks([]); ax.set_ylabel("energy (eV)"); ax.set_xlim(-0.3, 5.3)
    lo, hi = min(E_A, E_B, *energies), max(E_A, E_B, *energies)
    ax.set_ylim(lo - 2.2, hi + 2.0)
    plt.show()

def beta_of_r(r, beta0=-3.0, r0=0.87, k=3.0):
    """Resonance (hopping) integral in eV that decays with H–H distance r (Å)."""
    return beta0 * np.exp(-k * (r - r0))

def h3_hamiltonian(angle_deg, r=0.87, alpha=-13.6):
    """3x3 Hückel matrix for H–H–H with two bonds of length r and angle H1–H2–H3 (degrees)."""
    r13 = 2 * r * np.sin(np.radians(angle_deg) / 2)
    b, b13 = beta_of_r(r), beta_of_r(r13)
    return np.array([[alpha, b, b13], [b, alpha, b], [b13, b, alpha]])

def _sto(x, z, x0, z0, zeta, kind):
    dx, dz = x - x0, z - z0
    rr = np.sqrt(dx**2 + dz**2) + 1e-12
    g = np.exp(-zeta * rr)
    return {"s": g, "pz": dz * g, "px": dx * g, "py": 0 * g}[kind]

BEH2_AOS = ["Be 2s", "Be 2px", "Be 2py", "Be 2pz"]
BEH2_SALCS = ["σg (H1s + H1s)", "σu (H1s − H1s)"]
try:
    import psi4
    psi4.core.be_quiet(); psi4.set_memory("2 GB", quiet=True)
    import os; os.makedirs("psi4_outputs", exist_ok=True)
    PSI4_OK = True
except ImportError:
    PSI4_OK = False
    print("[Not yet] Psi4 is not available. Run this notebook on ChemCompute JupyterHub.")

_LABELS = {"Ag": "σg", "B1u": "σu", "B2u": "πu", "B3u": "πu", "B2g": "πg", "B3g": "πg", "B1g": "δg", "Au": "δu",
           "A1": "σ", "B1": "π", "B2": "π", "A2": "δ"}

def run_diatomic(A, B, r, multiplicity=1, method="b3lyp", basis="cc-pVTZ"):
    """Run Psi4 on the diatomic A–B (bond length r in Å).
    Returns a table of orbitals: energy (eV, averaged over α and β spin), symmetry label, and occupation."""
    psi4.core.clean(); psi4.core.clean_options()
    psi4.set_output_file(f"psi4_outputs/{A}{B}.out", False)
    mol = psi4.geometry(f"0 {multiplicity}\n{A}\n{B} 1 {r}")
    psi4.set_options({"basis": basis, "reference": "uks" if multiplicity > 1 else "rks"})
    E, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    irreps = wfn.molecule().irrep_labels()
    ea, eb, na, nb = wfn.epsilon_a(), wfn.epsilon_b(), wfn.nalphapi(), wfn.nbetapi()
    rows = []
    for h in range(wfn.nirrep()):
        for i in range(ea.dimpi()[h]):
            rows.append({"energy (eV)": 0.5 * (ea.get(h, i) + eb.get(h, i)) * EV, "irrep": irreps[h],
                         "label": _LABELS.get(irreps[h], irreps[h]),
                         "occupation": int(i < na[h]) + int(i < nb[h])})
    df = pd.DataFrame(rows).sort_values("energy (eV)").reset_index(drop=True)
    df.attrs["total energy (Eh)"] = E
    return df

def run_atom(el, multiplicity, method="b3lyp", basis="cc-pVTZ"):
    """2s and 2p orbital energies (eV) of an atom (spin-averaged; the 2p value is averaged over px, py, pz)."""
    psi4.core.clean(); psi4.core.clean_options()
    psi4.set_output_file(f"psi4_outputs/{el}.out", False)
    mol = psi4.geometry(f"0 {multiplicity}\n{el}\nsymmetry d2h")
    psi4.set_options({"basis": basis, "reference": "uks" if multiplicity > 1 else "rks"})
    E, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
    irreps = wfn.molecule().irrep_labels()
    ea, eb = wfn.epsilon_a(), wfn.epsilon_b()
    get = lambda name, i: 0.5 * (ea.get(irreps.index(name), i) + eb.get(irreps.index(name), i)) * EV
    e2s = get("Ag", 1)                                         # 1s is Ag[0], 2s is Ag[1]
    e2p = np.mean([get(n, 0) for n in ("B1u", "B2u", "B3u")])   # p_z, p_y, p_x
    return e2s, e2p

def _bond_order(df):
    val = df.iloc[2:]                       # skip the two 1s core orbitals
    bonding = val[val["label"].isin(["σg", "πu"])]["occupation"].sum()
    anti = val[val["label"].isin(["σu", "πg"])]["occupation"].sum()
    return (bonding - anti) / 2

MO_TEX = {"σg": r"$\sigma_g$", "σu": r"$\sigma_u^*$", "πu": r"$\pi_u$", "πg": r"$\pi_g^*$", "σ": r"$\sigma$", "π": r"$\pi$"}

def draw_mo_diagram(df, title="", n_core=2, n_show=10):
    val = df.iloc[n_core:n_core + n_show]
    fig, ax = plt.subplots(figsize=(7, 7.5))
    used, label_y = {}, []
    span = val["energy (eV)"].max() - val["energy (eV)"].min()
    for _, row in val.iterrows():
        E = round(row["energy (eV)"], 2)
        k = used.get(E, 0); used[E] = k + 1               # put degenerate π orbitals side by side
        x0 = 0.3 + 0.45 * k
        color = "C0" if row["label"] in ("σg", "πu", "σ") else ("C3" if row["label"] in ("σu", "πg") else "C2")
        ax.plot([x0, x0 + 0.35], [E, E], color=color, lw=3)
        arrows = {2: "↑↓", 1: "↑", 0: ""}[row["occupation"]]
        ax.text(x0 + 0.175, E, arrows, ha="center", va="center", fontsize=11, fontweight="bold",
                bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.0))
        if k == 0:
            y = E
            if label_y and y - label_y[-1] < 0.045 * span:     # nudge labels that would overlap
                y = label_y[-1] + 0.045 * span
            label_y.append(y)
            ax.text(1.3, y, MO_TEX.get(row["label"], row["label"]), va="center", fontsize=14)
    hetero = any(l in ("σ", "π") for l in val["label"])
    key = "blue = σ, green = π" if hetero else "blue = bonding\nred = antibonding"
    ax.set_xlim(0, 2.4); ax.set_xticks([]); ax.set_ylabel("orbital energy (eV)")
    plot_note(ax, chem(title) + "\n" + key, loc="center right", fontsize=12)
    plt.show()


# ---- check_1_1() ----
_CODE_check_1_1 = r'''
check_value("2s–2p gaps", atoms["gap (eV)"].tolist() if atoms["gap (eV)"].dtype != object else ...,
            (atoms["2p (eV)"] - atoms["2s (eV)"]).tolist())
'''

def check_1_1():
    _run_in_notebook(_CODE_check_1_1)


# ---- explore_mo() ----
_CODE_explore_mo = r'''
def _explore_mo_plot(molecule="N2"):
    draw_mo_diagram(mo[molecule], title=molecule)

interact(_explore_mo_plot, molecule=Dropdown(options=list(DIATOMICS), value="N2"));
'''

def explore_mo():
    _run_in_notebook(_CODE_explore_mo)


# ---- check_2_1() ----
_CODE_check_2_1 = r'''
summary = pd.DataFrame({"r_e (Å)": [2.673, 2.45, 1.590, 1.243, 1.098, 1.208, 1.412],
                        "D0 (kJ/mol)": [105, 11, 290, 599, 942, 495, 155]}, index=list(DIATOMICS))
if done(bond_order, mo["N2"]):
    summary["bond order"] = [bond_order(mo[m]) for m in summary.index]
    display(summary)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    ax1.plot(summary["bond order"], summary["r_e (Å)"], "o")
    ax2.plot(summary["bond order"], summary["D0 (kJ/mol)"], "o")
    for m in summary.index:
        ax1.annotate(chem(m), (summary.loc[m, "bond order"], summary.loc[m, "r_e (Å)"]), fontsize=12)
        ax2.annotate(chem(m), (summary.loc[m, "bond order"], summary.loc[m, "D0 (kJ/mol)"]), fontsize=12)
    ax1.set_xlabel("bond order"); ax1.set_ylabel(r"$r_e$ (Å)")
    ax2.set_xlabel("bond order"); ax2.set_ylabel(r"$D_0$ (kJ mol$^{-1}$)")
    plt.tight_layout(); plt.show()
check_value("bond orders Li2…F2", [bond_order(mo[m]) for m in DIATOMICS] if done(bond_order, mo["N2"]) else ...,
            [1, 0, 1, 2, 3, 2, 1])
'''

def check_2_1():
    _run_in_notebook(_CODE_check_2_1)


# ---- plot_sigma_pi_switch() ----
_CODE_plot_sigma_pi_switch = r'''
rows = []
for name, df in mo.items():
    val = df.iloc[2:]
    sg = val[val["label"] == "σg"]["energy (eV)"].iloc[1]     # second valence σg: the "σ(2p)" orbital
    pu = val[val["label"] == "πu"]["energy (eV)"].iloc[0]
    rows.append({"molecule": name, "σg(2p) (eV)": sg, "πu(2p) (eV)": pu})
order = pd.DataFrame(rows).set_index("molecule")
ax = order.rename(columns={"σg(2p) (eV)": r"$\sigma_g(2p)$", "πu(2p) (eV)": r"$\pi_u(2p)$"}).plot(marker="o", figsize=(8, 5))
ax.set_xticks(range(len(order))); ax.set_xticklabels([chem(m) for m in order.index]); ax.set_xlabel("")
ax.set_ylabel("orbital energy (eV)")
plt.show()
order.round(2)
'''

def plot_sigma_pi_switch():
    _run_in_notebook(_CODE_plot_sigma_pi_switch)


# ---- check_3_1() ----
_CODE_check_3_1 = r'''
print("HOMO:", homo_label, homo_energy)
check_value("CO HOMO is a σ orbital", 1.0 if homo_label == "σ" else (... if homo_label is ... else 0.0), 1.0,
            hint="Sort by energy and take the last occupied orbital.")
'''

def check_3_1():
    _run_in_notebook(_CODE_check_3_1)


# ---- check_4_1() ----
_CODE_check_4_1 = r'''
if energies is not ...:
    c_bond = coeffs[:, 0] * np.sign(coeffs[1, 0])   # choose the sign with c_F > 0
    check_consistency("bonding energy", hand_E_bonding, energies[0])
    check_consistency("antibonding energy", hand_E_antibonding, energies[1])
    check_consistency("c_H (bonding)", abs(hand_cH) if hand_cH is not ... else ..., abs(c_bond[0]))
    check_consistency("c_F (bonding)", abs(hand_cF) if hand_cF is not ... else ..., abs(c_bond[1]))
    check_property("normalization with overlap", abs(c_bond @ S @ c_bond - 1) < 1e-6,
                   "the bonding MO satisfies cᵀSc = 1. Overlap is included in the normalization.",
                   "check the normalization; with overlap it is c_H² + c_F² + 2c_Hc_F S = 1.")
'''

def check_4_1():
    _run_in_notebook(_CODE_check_4_1)


# ---- explore_hf() ----
_CODE_explore_hf = r'''
def _explore_hf_plot(H_HF=-5.4, S_HF=0.2, H_FF=-17.4):
    Hm = np.array([[-13.6, H_HF], [H_HF, H_FF]])
    Sm = np.array([[1.0, S_HF], [S_HF, 1.0]])
    e, c = eigh(Hm, Sm)
    c = c * np.sign(c[1, :])
    two_level_diagram(-13.6, H_FF, e, c)
    print(f"bonding stabilized by {min(-13.6, H_FF) - e[0]:.2f} eV, antibonding destabilized by {e[1] - max(-13.6, H_FF):.2f} eV")
    print(f"bonding MO: {100 * c[1, 0]**2 / (c[:, 0] @ c[:, 0]):.0f}% F character (from c²)")

interact(_explore_hf_plot, H_HF=FloatSlider(value=-5.4, min=-10, max=0, step=0.2),
         S_HF=FloatSlider(value=0.2, min=0, max=0.6, step=0.05),
         H_FF=FloatSlider(value=-17.4, min=-25, max=-13.6, step=0.2));
'''

def explore_hf():
    _run_in_notebook(_CODE_explore_hf)


# ---- check_4_2() ----
_CODE_check_4_2 = r'''
check_value("lowest-energy angle, 2 electrons", best_angle_2e, 60.0, rtol=1e-6)
check_value("lowest-energy angle, 4 electrons", best_angle_4e, 180.0, rtol=1e-6)
'''

def check_4_2():
    _run_in_notebook(_CODE_check_4_2)


# ---- explore_beh2_overlap() ----
_CODE_explore_beh2_overlap = r'''
def _explore_beh2_overlap_plot(be_orbital="Be 2s", salc="σg (H1s + H1s)"):
    x = np.linspace(-4, 4, 321); z = np.linspace(-5, 5, 401)
    X, Z = np.meshgrid(x, z)
    kind = {"Be 2s": "s", "Be 2px": "px", "Be 2py": "py", "Be 2pz": "pz"}[be_orbital]
    be = _sto(X, Z, 0, 0, 1.0, kind)
    sign = 1 if salc.startswith("σg") else -1
    h = _sto(X, Z, 0, 2.5, 1.2, "s") + sign * _sto(X, Z, 0, -2.5, 1.2, "s")
    prod = be * h
    S2d = np.trapezoid(np.trapezoid(prod, x, axis=1), z) if hasattr(np, "trapezoid") else np.trapz(np.trapz(prod, x, axis=1), z)
    fig, ax = plt.subplots(figsize=(6.5, 7))
    m = np.abs(prod).max() or 1
    ax.contourf(X, Z, prod, levels=np.linspace(-m, m, 41), cmap="RdBu_r")
    ax.plot([0, 0, 0], [-2.5, 0, 2.5], "ko", ms=6)
    for zz, t in [(2.5, "H$_A$"), (0, "Be"), (-2.5, "H$_B$")]:
        ax.text(0.25, zz + 0.2, t, fontsize=13)
    ax.set_xlabel(r"$x$ ($a_0$)"); ax.set_ylabel(r"$z$ ($a_0$)"); ax.set_aspect("equal")
    note = f"{be_orbital} × {salc}\noverlap ≈ {S2d:+.3f}" + ("  (zero)" if abs(S2d) < 1e-6 else "")
    if kind == "py":
        note += "\n2py is zero everywhere in the xz plane"
    plot_note(ax, note, loc="lower left", fontsize=11)
    plt.show()

interact(_explore_beh2_overlap_plot, be_orbital=Dropdown(options=BEH2_AOS, value="Be 2s"),
         salc=Dropdown(options=BEH2_SALCS, value="σg (H1s + H1s)"));
'''

def explore_beh2_overlap():
    _run_in_notebook(_CODE_explore_beh2_overlap)


# ---- check_4_3() ----
_CODE_check_4_3 = r'''
display(pd.DataFrame(overlap_table, index=BEH2_AOS, columns=BEH2_SALCS))
check_value("BeH₂ overlap table", ... if any(v is ... for row in overlap_table for v in row) else np.array(overlap_table, float).ravel(),
            [1, 0, 0, 0, 0, 0, 0, 1])
'''

def check_4_3():
    _run_in_notebook(_CODE_check_4_3)
