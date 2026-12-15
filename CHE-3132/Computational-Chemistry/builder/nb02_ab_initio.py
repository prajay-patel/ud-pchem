from nbkit import md, code, setup_cell, HOW_TO, answer, write

cells = []
cells.append(md(r"""
# Computational Methods, Part 1: *Ab Initio* Methods

**What you will do today**
1. Find out how much **correlation energy** the post-Hartree–Fock methods MP2, CCSD and CCSD(T) recover for a boron atom.
2. Use these methods to calculate the **electron affinity** of boron, and see what happens when you pick the wrong spin state.
3. Watch a **bond break**: the potential energy curve of H₂ with HF, MP2 and CCSD.
""" + HOW_TO))

cells.append(md(r"""
## Background

| Method | How cost grows with size ($N$) | What it captures |
|---|---|---|
| Hartree–Fock (HF) | $\sim N^4$ | Mean-field picture; exchange but **no** correlation |
| DFT | $\sim N^3$–$N^4$ | Approximate exchange *and* correlation (next week!) |
| MP2 | $\sim N^5$ | Most correlation, via perturbation theory |
| CCSD | $\sim N^6$ | Singles and doubles excitations, to all orders |
| CCSD(T) | $\sim N^7$ | The "gold standard" for small molecules |

All electronic structure methods in computational chemistry are rooted in the time-independent Schrödinger equation,

$$\hat{H}\Psi = E\Psi$$

where $\hat{H}$ is the Hamiltonian operator, $\Psi$ is the many-electron wavefunction, and $E$ is the corresponding electronic energy. The Hamiltonian contains the kinetic energy of the electrons as well as Coulombic interactions between electrons and nuclei and between pairs of electrons. For systems with more than one electron, the explicit electron–electron repulsion term prevents an exact solution. As a result, practical electronic structure calculations rely on approximate solutions to the Schrödinger equation that keep the same Hamiltonian but differ in how the wavefunction is represented and optimized.

The **Born–Oppenheimer approximation** treats the nuclei as effectively stationary, because nuclei are roughly 1000× heavier than electrons and move far more slowly. This separates nuclear and electronic motion, giving the electronic Schrödinger equation,

$$\hat{H}_\text{elec}\Psi_\text{elec} = E_\text{elec}\Psi_\text{elec}$$

which describes the motion of $N$ electrons in the field of fixed nuclei. Because electrons are indistinguishable, the electronic wavefunction must be **antisymmetric** with respect to exchange of any two electrons. This requirement is satisfied by writing the wavefunction as a **Slater determinant** of one-electron spin orbitals:

$$
\Psi(\vec{x}_1, \vec{x}_2, \ldots, \vec{x}_N) = \frac{1}{\sqrt{N!}}
\begin{vmatrix}
\chi_1(\vec{x}_1) & \chi_2(\vec{x}_1) & \cdots & \chi_k(\vec{x}_1) \\
\chi_1(\vec{x}_2) & \chi_2(\vec{x}_2) & \cdots & \chi_k(\vec{x}_2) \\
\vdots & \vdots & \ddots & \vdots \\
\chi_1(\vec{x}_N) & \chi_2(\vec{x}_N) & \cdots & \chi_k(\vec{x}_N)
\end{vmatrix}
$$

where $N$ is the number of electrons and $\chi$ are the $k$ spin orbitals (1s, 2s, 2p, …). The columns are orbitals and the rows are electrons.

Over the next two weeks we will explore the main types of methods used for electronic structure calculations: ***ab initio*** **methods** (this week) and **density functional theory (DFT)** (next week).

### Hartree–Fock theory: a starting point

Hartree–Fock (HF) theory assumes that the many-electron wavefunction can be represented by a **single Slater determinant** built from one-electron spin orbitals. This enforces the Pauli exclusion principle and introduces electron exchange, but it treats electron–electron repulsion in an *average*, or **mean-field**, sense: each electron moves in the average field created by all the others. This leads to the Hartree–Fock equations,

$$\hat{F}\phi_i = \varepsilon_i\phi_i$$

where $\phi_i$ is the $i$th molecular spin orbital, $\varepsilon_i$ is its orbital energy, and $\hat{F}$ is the Fock operator. The Fock operator depends on all occupied orbitals through Coulomb (electron–electron repulsion) and exchange terms, which makes the equations **self-consistent**. They are therefore solved iteratively with the **self-consistent field (SCF)** procedure. HF theory is **variational**, as we saw last week: the HF energy is an upper bound to the exact ground-state energy for a given basis set. However, HF neglects electron correlation beyond exchange.

The difference between the exact electronic energy and the Hartree–Fock energy is called the **correlation energy**. Recovering this missing correlation is the goal of post-Hartree–Fock methods.

### Post-Hartree–Fock methods: MP2 and CCSD(T)

Post-HF methods systematically improve on the HF reference by accounting for electron correlation. They use the HF orbitals as a starting point and include **excitations** of electrons from occupied to unoccupied (virtual) orbitals.

**Second-order Møller–Plesset perturbation theory (MP2)** treats electron correlation as a perturbation to the HF solution. The correlation energy comes mainly from *double excitations*, where two electrons are promoted at the same time from occupied to virtual orbitals:

$$
E_\text{MP2} = E_\text{HF} + \sum_{ijab} \frac{|\langle ij || ab \rangle|^2}{\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b}
$$

where $i, j$ label occupied orbitals, $a, b$ label virtual orbitals, $\varepsilon$ are HF orbital energies, and $\langle ij||ab\rangle$ are antisymmetrized two-electron integrals. MP2 is efficient and often a big improvement over HF, but it can perform poorly for systems with near-degenerate electronic states.

**Coupled-cluster theory** offers a more robust and systematically improvable framework. The correlated wavefunction is written as an exponential operator acting on the HF reference:

$$|\Psi_\text{CC}\rangle = e^{\hat{T}}|\Phi_\text{HF}\rangle$$

where $\hat{T}$ is the cluster operator that generates excited configurations. In **CCSD**, $\hat{T}$ includes single ($\hat{T}_1$) and double ($\hat{T}_2$) excitations. **CCSD(T)** adds a perturbative estimate of triple excitations, written (T). CCSD(T) is often called the **gold standard** of quantum chemistry for small to medium-sized molecules, because it gives high accuracy for equilibrium structures and reaction energies while remaining computationally feasible. Unlike MP2, coupled-cluster methods are **size-extensive** (energies scale correctly with system size).

### Treating electron spin: RHF, ROHF and UHF

* **Restricted Hartree–Fock (RHF)** assumes each spatial orbital holds a pair of electrons with opposite spin. This works well for **closed-shell** molecules, where all electrons are paired.
* **Unrestricted Hartree–Fock (UHF)** lets electrons of different spin occupy *different* spatial orbitals, which can better describe systems with unpaired electrons. The cost of this flexibility is that the UHF wavefunction may mix in contributions from states with the wrong total spin. This is called **spin contamination**, and it can make energies and properties harder to interpret. It tends to appear in systems with non-standard bonding, e.g., metals binding to π bonds of organic molecules. Comparing the computed $\langle S^2 \rangle$ with its ideal value $S(S+1)$ shows whether there is significant spin contamination.
* **Restricted open-shell Hartree–Fock (ROHF)** is a compromise: paired electrons share spatial orbitals while unpaired electrons occupy their own. ROHF often matches chemical intuition for open-shell species and has no spin contamination by construction, but it is more mathematically complex and computationally demanding than RHF.

| | RHF | ROHF | UHF |
|---|:---:|:---:|:---:|
| Picture | ↑↓ ↑↓ | ↑↓ ↑↓ ↑ | ↑ ↑ ↑ / ↓ ↓ (separate α and β orbitals) |
| Spatial orbitals | same for α and β | same, plus singly occupied orbitals | different for α and β |
| Use for | closed shells only | open shells | open shells (allows spin polarization *and* spin contamination) |
"""))

cells.append(md(r"""
## ⚙️ Setup
Run the cell below **once** every time you open this notebook.
"""))
cells.append(setup_cell(extra=r"""
EXP_B_ENERGY = -24.608   # "experimental" energy of the B atom used in this exercise (Hartree)
EXP_B_EA_EV = 0.28       # experimental electron affinity of B (eV)
METHODS = ["Hartree-Fock", "MP2", "CCSD", "CCSD(T)"]
KEYS = {"Hartree-Fock": "scf_energy", "MP2": "mp2_energy", "CCSD": "ccsd_energy", "CCSD(T)": "ccsd_t_energy"}

def all_four_energies(geometry, basis, charge, multiplicity, label):
    # Runs HF, MP2 and CCSD(T) like the ChemCompute input does; CCSD comes from the CCSD(T) run.
    hf   = run_psi4(geometry, "scf",     basis, charge, multiplicity, label=label + "_HF")
    mp2  = run_psi4(geometry, "mp2",     basis, charge, multiplicity, label=label + "_MP2")
    cc   = run_psi4(geometry, "ccsd(t)", basis, charge, multiplicity, label=label + "_CCSD(T)")
    if hf["s2_observed"] is not None:
        print(f"     <S^2> = {hf['s2_observed']:.4f}  (ideal value {hf['s2_expected']:.4f})")
    return {"Hartree-Fock": hf["scf_energy"], "MP2": mp2["mp2_energy"],
            "CCSD": cc["ccsd_energy"], "CCSD(T)": cc["ccsd_t_energy"]}

def energies_from_files(files):
    # files = {"Hartree-Fock": "name.out", ...}. One file may hold several methods.
    found = {}
    for method, filename in files.items():
        if filename is None:
            continue
        r = read_output(filename, show=False)
        if r is None:
            continue
        found[method] = r[KEYS[method]]
        if found[method] is None:
            print(f"⚠️  I couldn't find a {method} energy in {filename}.")
        else:
            print(f"   {method:13s} {found[method]:.6f} Eh   (from {filename})")
    return found
"""))

# ---------------- Part 1 -----------------
cells.append(md(r"""
## Part 1: How much correlation energy can we recover?

We will build an input for **boron**, which has one unpaired electron (1s²2s²2p¹), so its charge is 0 and its multiplicity is 2.

:::{admonition} 🧪 Exercise 1: Correlation energy of B
:class: important
* Run single point calculations with:
  * **Method:** HF → `E, wfn = energy('scf', return_wfn=True)`
  * **Method:** MP2 → `E2 = energy('mp2')`
  * **Method:** CCSD(T) → `E3 = energy('ccsd(t)')`
  * **Basis set:** 6-311+G\* (a preset button on ChemCompute)
* You can get the **CCSD** energy from the CCSD(T) calculation. Look toward the end of the output file.
* Record the **final single point energy** of each (Hartree, at least six decimal places).
* The **correlation energy** is the difference between the final single point energies of HF and each method.
:::

:::{dropdown} 📋 Psi4 input lines to paste into ChemCompute (Option B)
On ChemCompute, use the optional tool to edit the input file and replace the `energy(...)` line with:
```python
set reference uhf
E, wfn = energy('scf', return_wfn=True)
E2 = energy('mp2')
E3 = energy('ccsd(t)')
```
All three can go in **one** input file, so one output file will contain all four energies.
:::
"""))
cells.append(code(r"""
boron = "B 0.0 0.0 0.0"
B_energies = {}   # Table 1 will be built from this
"""))
cells.append(md("### Option A: run the calculations here with Psi4"))
cells.append(code(r"""
B_energies.update(all_four_energies(boron, "6-311+G*", charge=0, multiplicity=2, label="B_6-311+G*"))
"""))
cells.append(md(r"""
### Option B1: read your ChemCompute output file(s)
If all the methods were in one input file, type the **same** file name on every line.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: file name(s), e.g. "boron.out"
B_files = {
    "Hartree-Fock": None,
    "MP2":          None,
    "CCSD":         None,
    "CCSD(T)":      None,
}
fill_in(B_energies, energies_from_files(B_files))
"""))
cells.append(md("### Option B2: type the numbers in"))
cells.append(code(r"""
# ✏️ EDIT HERE: final single point energies in Hartree (don't forget the minus sign!)
B_typed = {
    "Hartree-Fock": None,
    "MP2":          None,
    "CCSD":         None,
    "CCSD(T)":      None,
}
fill_in(B_energies, B_typed)
"""))

cells.append(md(r"""
### Table 1: Energies for the B atom
The "experimental" atomic energy of B for this exercise is **−24.608 Hartree**.
"""))
cells.append(code(r"""
table1 = pd.DataFrame({"Final single point energy (Eh)": B_energies}).reindex(METHODS)
E_HF = table1.loc["Hartree-Fock", "Final single point energy (Eh)"]
table1["Correlation energy (Eh)"] = table1["Final single point energy (Eh)"] - E_HF
table1.loc["Hartree-Fock", "Correlation energy (Eh)"] = None
table1["Difference from experiment (Eh)"] = table1["Final single point energy (Eh)"] - EXP_B_ENERGY
table1
"""))
cells.append(code(r"""
fig, ax = plt.subplots()
ax.plot(METHODS, table1["Final single point energy (Eh)"], marker="o", label="calculated")
ax.axhline(EXP_B_ENERGY, color="gray", linestyle="--", label="experiment (−24.608 Eh)")
ax.set_ylabel("Energy (Hartree)")
ax.set_title("B atom, 6-311+G*")
ax.legend()
plt.show()
"""))
cells.append(answer("Which method gave the best estimate relative to the experimental energy? Put your thoughts here."))

# ---------------- Part 2 -----------------
cells.append(md(r"""
## Part 2: The electron affinity of boron

The **electron affinity** is the energy released in the process

$$\text{B} + e^- \rightarrow \text{B}^-$$

It is the energy difference between the anion and the neutral atom, reported as a positive value:

$$\text{EA} = -(E_\text{anion} - E_\text{neutral})$$

:::{admonition} 🧪 Exercise 2: Which method gives the best electron affinity?
:class: important
* The experimental electron affinity of B is **0.28 eV**. Figure out which *ab initio* method works best by also running **B⁻**: change the **charge to −1** and the **multiplicity to 3**, since there are now 2 unpaired electrons by Hund's rules (1s²2s²2p²).
* Use **separate** input files for B⁻ and B.
* Start with the same basis set (6-311+G\*). You can also try a couple of the basis sets from last week to see whether your estimate improves. Keep track of which method/basis set you used for each.
* Then repeat with B⁻ as a **singlet** (multiplicity 1) instead of the triplet suggested by Hund's rule. How does this affect the calculated electron affinity?
:::

:::{admonition} 💡 Remark
:class: seealso
The **method/basis set** format is the standard way to name a level of theory. For example, CCSD(T)/cc-pVTZ means CCSD(T) with the cc-pVTZ basis set.

Use these conversions for relative energies: $1\ \text{Hartree} = 27.2\ \text{eV} = 627.5095\ \text{kcal/mol}$
:::
"""))
cells.append(code(r"""
EA_energies = {}   # keys look like ("6-311+G*", "B"), ("6-311+G*", "B- triplet"), ("6-311+G*", "B- singlet")
SPECIES = {"B": (0, 2), "B- triplet": (-1, 3), "B- singlet": (-1, 1)}   # (charge, multiplicity)
"""))
cells.append(md(r"""
### Option A: run the calculations here with Psi4
Each basis set takes about a minute or less. Add more basis sets to the list to explore.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: which basis sets to use, e.g. ["6-311+G*", "aug-cc-pVDZ", "aug-cc-pVTZ"]
EA_BASIS_SETS = ["6-311+G*"]

for basis in EA_BASIS_SETS:
    for species, (charge, mult) in SPECIES.items():
        print(f"\n{species} / {basis}:")
        EA_energies[(basis, species)] = all_four_energies(boron, basis, charge, mult,
                                                          label=f"{species.replace(' ', '_')}_{basis}")
"""))
cells.append(md(r"""
### Option B1: read your ChemCompute output files
Add one line per output file. Each line needs the **basis set**, which **species** it is (`"B"`, `"B- triplet"` or `"B- singlet"`), and the **file name**. The reader takes every method it can find in that file.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: (basis set, species, file name). Add or delete lines as needed.
EA_files = [
    # ("6-311+G*", "B",          "B_neutral.out"),
    # ("6-311+G*", "B- triplet", "B_anion_triplet.out"),
    # ("6-311+G*", "B- singlet", "B_anion_singlet.out"),
]
# (Delete the # at the start of a line to use it.)

for basis, species, filename in EA_files:
    print(f"\n{species} / {basis}:")
    found = energies_from_files({m: filename for m in METHODS})
    fill_in(EA_energies, {(basis, species): found})
"""))
cells.append(md("### Option B2: type the numbers in"))
cells.append(code(r"""
# ✏️ EDIT HERE: energies in Hartree. Copy a whole block to add another basis set.
EA_typed = {
    ("6-311+G*", "B"):          {"Hartree-Fock": None, "MP2": None, "CCSD": None, "CCSD(T)": None},
    ("6-311+G*", "B- triplet"): {"Hartree-Fock": None, "MP2": None, "CCSD": None, "CCSD(T)": None},
    ("6-311+G*", "B- singlet"): {"Hartree-Fock": None, "MP2": None, "CCSD": None, "CCSD(T)": None},
}
fill_in(EA_energies, EA_typed)
"""))
cells.append(md(r"""
### Tables 2 and 3: Electron affinities with triplet and singlet B⁻
"""))
cells.append(code(r"""
def ea_table(anion):
    rows = []
    for (basis, species), E in EA_energies.items():
        if species != anion or (basis, "B") not in EA_energies:
            continue
        for method in METHODS:
            E_anion = E.get(method)
            E_neutral = EA_energies[(basis, "B")].get(method)
            if E_anion is None or E_neutral is None:
                continue
            EA = -(E_anion - E_neutral)
            rows.append({"Method": method, "Basis set": basis, "B⁻ (Eh)": E_anion,
                         "B (Eh)": E_neutral, "EA (Eh)": EA, "EA (eV)": EA * HARTREE_TO_EV})
    return pd.DataFrame(rows)

table2 = ea_table("B- triplet")
table3 = ea_table("B- singlet")
print("Table 2: Electron affinity using TRIPLET B⁻   (experiment: 0.28 eV)")
display(table2)
print("Table 3: Electron affinity using SINGLET B⁻   (experiment: 0.28 eV)")
display(table3)
"""))
cells.append(code(r"""
fig, ax = plt.subplots(figsize=(8, 4.5))
width = 0.38
for shift, (tbl, name) in zip([-width/2, width/2], [(table2, "triplet B⁻"), (table3, "singlet B⁻")]):
    if tbl.empty:
        continue
    labels = tbl["Method"] + "\n" + tbl["Basis set"]
    x = range(len(tbl))
    ax.bar([i + shift for i in x], tbl["EA (eV)"], width, label=name)
    ax.set_xticks(list(x)); ax.set_xticklabels(labels, fontsize=8)
ax.axhline(EXP_B_EA_EV, color="gray", linestyle="--", label="experiment (0.28 eV)")
ax.axhline(0, color="black", linewidth=0.8)
ax.set_ylabel("Electron affinity (eV)")
ax.set_title("Electron affinity of boron")
ax.legend()
plt.tight_layout(); plt.show()
"""))
cells.append(answer("Which method/basis set combination gave the best electron affinity? What changed when you used a singlet B⁻? (A negative EA means the calculation predicts the anion is *less* stable than the neutral atom.)"))

# ---------------- Part 3 -----------------
cells.append(md(r"""
## Part 3: Breaking a bond. The H₂ dissociation curve

What do we expect will happen to the energy of a molecule when a bond breaks? At what point do the atoms stop interacting with one another?

:::{admonition} 🧪 Exercise 3: Potential energy curve of H₂
:class: important
* The cells below calculate the energy of H₂ at bond distances from **0.5 to 4.0 Å** at the **HF/cc-pVDZ**, **MP2/cc-pVDZ**, and **CCSD/cc-pVDZ** levels of theory.
* A plot shows the potential energy curve for the dissociation of H₂. What happens to the curves?
* No prior knowledge of Python is needed. All the code is written for you.
:::

:::{note}
This part runs **inside the notebook** (Option A only), just like the original activity. It takes about a minute.
:::

To explore different bond distances, change the numbers below and run the cells again. Also change the CSV file name, so you don't overwrite your earlier data. Adding more points near the minimum improves the estimate of the bond length.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE (optional)
r_start = 0.5            # shortest H–H distance (Å)
r_end   = 4.0            # longest H–H distance (Å)
r_step  = 0.1            # spacing between points (Å)
scan_basis = "cc-pVDZ"
csv_name = "H2_dissociation.csv"
"""))
cells.append(code(r"""
import numpy as np
distances = np.round(np.arange(r_start, r_end + r_step / 2, r_step), 4)
scan_rows = []
print(f"Running {len(distances)} geometries…")
for r in distances:
    geom = f"H 0 0 0\nH 0 0 {r}"
    res = run_psi4(geom, "ccsd", scan_basis, 0, 1, label=f"H2_{r:.2f}A",
                   outfile="psi4_outputs/H2_scan.out", show=False)
    scan_rows.append({"r (Å)": r, "HF": res["scf_energy"], "MP2": res["mp2_energy"], "CCSD": res["ccsd_energy"]})
    print(f"  r = {r:.2f} Å   HF = {res['scf_energy']:.6f}   MP2 = {res['mp2_energy']:.6f}   CCSD = {res['ccsd_energy']:.6f}")

H2_scan = pd.DataFrame(scan_rows).set_index("r (Å)")

# Energy of two separate H atoms (the correct answer at infinite distance).
# One electron has no correlation, so HF, MP2 and CCSD all give the same H-atom energy.
E_H_atom = run_psi4("H 0 0 0", "scf", scan_basis, 0, 2, label="H_atom", show=False)["scf_energy"]
print(f"\n2 × E(H atom) = {2 * E_H_atom:.6f} Eh")
save_csv(H2_scan, csv_name)
"""))
cells.append(code(r"""
EXP_RE = 0.741   # experimental equilibrium bond length of H2 (Å)
EXP_DE = 4.5     # dissociation energy of H2 used in this activity (eV)

fig, ax = plt.subplots(figsize=(8, 5))
for method in ["HF", "MP2", "CCSD"]:
    ax.plot(H2_scan.index, (H2_scan[method] - 2 * E_H_atom) * HARTREE_TO_EV, marker=".", label=method)
ax.axhline(0, color="gray", linestyle="--", label="two separate H atoms")
ax.set_xlabel("H–H distance (Å)")
ax.set_ylabel("Energy relative to 2 H atoms (eV)")
ax.set_title(f"H₂ dissociation ({scan_basis})")
ax.legend()
plt.show()

# Equilibrium bond length (fit a parabola through the lowest points) and dissociation energy
summary = []
for method in ["HF", "MP2", "CCSD"]:
    E = H2_scan[method]
    i = int(np.argmin(E.values))
    lo, hi = max(i - 2, 0), min(i + 3, len(E))
    a, b, c = np.polyfit(E.index[lo:hi], E.values[lo:hi], 2)
    r_e = -b / (2 * a)
    E_min = c - b**2 / (4 * a)
    summary.append({"Method": method, "r_e (Å)": r_e, "Exp. r_e (Å)": EXP_RE,
                    "D_e (eV)": (2 * E_H_atom - E_min) * HARTREE_TO_EV, "Exp. D (eV)": EXP_DE,
                    f"E({r_end} Å) − 2E(H) (eV)": (E.iloc[-1] - 2 * E_H_atom) * HARTREE_TO_EV})
pd.DataFrame(summary).set_index("Method")
"""))
cells.append(answer("What happens to each curve as the bond stretches? Which method behaves correctly at long distance, and why?"))

cells.append(md(r"""
:::{dropdown} ⭐ Going further (optional): let the spins go their separate ways with UHF
Restricted HF forces both electrons of H₂ into the **same** spatial orbital, even when the atoms are far apart. That is why it can't describe two separate H atoms. **Unrestricted** HF lets the α and β electrons localize on different atoms, if we give it a nudge (`guess_mix`). Run the cell below to add a UHF curve. Look for the point where UHF "breaks away" from RHF; this is called the **Coulson–Fischer point**.
:::
"""))
cells.append(code(r"""
uhf = []
for r in distances:
    psi4.core.clean(); psi4.core.clean_options()
    psi4.set_output_file("psi4_outputs/H2_uhf_scan.out", True)
    mol = psi4.geometry(f"0 1\nH 0 0 0\nH 0 0 {r}\nsymmetry c1")
    psi4.set_options({"basis": scan_basis, "reference": "uhf", "guess_mix": True})
    uhf.append(psi4.energy("scf", molecule=mol))
H2_scan["UHF"] = uhf

fig, ax = plt.subplots(figsize=(8, 5))
for method in ["HF", "UHF", "MP2", "CCSD"]:
    ax.plot(H2_scan.index, (H2_scan[method] - 2 * E_H_atom) * HARTREE_TO_EV, marker=".",
            label="RHF" if method == "HF" else method)
ax.axhline(0, color="gray", linestyle="--")
ax.set_xlabel("H–H distance (Å)"); ax.set_ylabel("Energy relative to 2 H atoms (eV)")
ax.legend(); plt.show()
"""))

# ---------------- Follow up -----------------
cells.append(md(r"""
## Follow-up assignment

Create a **max 1–2 page report, single spaced**, that discusses the activity performed in class. Include a graph or two to explain trends (any software is fine, including the plots above). Explain the results presented in your graphs and answer the discussion questions below. This should not be a drawn-out effort; the single spacing and page limit should help keep responses short.

### Discussion questions
1. What trends do you notice for the B atom calculations? Which method recovered the most correlation energy relative to the "experimental" value?
2. Which method + basis set combination was the best for calculating the electron affinity of B? How did using a singlet configuration for B⁻ change the electron affinity compared to using a triplet configuration?
3. For the dissociation curves of H₂, which method performed best *qualitatively*, based on the expected behavior? Try to explain the behavior of all the curves qualitatively. *Quantitatively*, the dissociation energy of H₂ is 4.5 eV, so which method will likely do best? How well does each method calculate the equilibrium bond distance of H₂?
4. Why might an accurate description of electron correlation matter for describing the chemistry and physics of molecules? What are some applications where accurate theoretical models would be useful?
"""))
for q in ["Question 1", "Question 2", "Question 3", "Question 4"]:
    cells.append(answer(q))

cells.append(md(r"""
## Extra information for context

:::{dropdown} Hartree–Fock as a matrix eigenvalue problem
In practical HF calculations, molecular orbitals are expanded as linear combinations of known basis functions,

$$\phi_i(\mathbf{r}) = \sum_\mu C_{\mu i}\,\chi_\mu(\mathbf{r})$$

where $\chi_\mu$ are basis functions, $C_{\mu i}$ are expansion coefficients, and $\phi_i$ are molecular orbitals. Substituting this expansion into the HF equations turns a differential equation into a matrix equation, the **Roothaan–Hall equations**:

$$\mathbf{FC} = \mathbf{SC}\boldsymbol{\varepsilon}$$

where $\mathbf{F}$ is the Fock matrix, $\mathbf{C}$ is the matrix of orbital coefficients, $\mathbf{S}$ is the overlap matrix, and $\boldsymbol{\varepsilon}$ is a diagonal matrix of orbital energies. Because the basis functions are generally non-orthogonal, this is a *generalized* eigenvalue problem. The overlap matrix elements are

$$S_{\mu\nu} = \int \chi_\mu(\mathbf{r})\,\chi_\nu(\mathbf{r})\,d\mathbf{r}$$

and the Fock matrix depends on the density matrix,

$$P_{\mu\nu} = 2\sum_i^\text{occ} C_{\mu i} C_{\nu i}$$

So the Fock matrix itself depends on the solution $\mathbf{C}$, which makes the HF procedure inherently iterative. The SCF process repeatedly builds $\mathbf{F}$, solves the eigenvalue problem, and updates $\mathbf{C}$ until convergence.
:::

:::{dropdown} Coupled-cluster theory and the exponential ansatz
Coupled-cluster (CC) theory builds on the HF reference wavefunction with a systematically improvable description of electron correlation. Instead of modifying the Hamiltonian, CC assumes a correlated wavefunction of the form

$$|\Psi_\text{CC}\rangle = e^{\hat{T}}|\Phi_0\rangle$$

where $|\Phi_0\rangle$ is the HF determinant and $\hat{T}$ is the cluster operator. The exponential form is a defining feature of CC theory and ensures size-extensive energies. The cluster operator is a sum of excitation operators, $\hat{T} = \hat{T}_1 + \hat{T}_2 + \hat{T}_3 + \cdots$, where $\hat{T}_1$ generates single excitations, $\hat{T}_2$ double excitations, and so on:

$$
\hat{T}_1 = \sum_{i,a} t_i^a\, \hat{a}_a^\dagger \hat{a}_i
\qquad
\hat{T}_2 = \frac{1}{4}\sum_{i,j,a,b} t_{ij}^{ab}\, \hat{a}_a^\dagger \hat{a}_b^\dagger \hat{a}_j \hat{a}_i
$$

Here $i, j$ label occupied orbitals, $a, b$ label virtual orbitals, $t$ are excitation amplitudes, and $\hat{a}^\dagger$ and $\hat{a}$ are fermionic creation and annihilation operators.

The exponential generates not only individual excitations but also *products* of excitations, such as coupled double excitations from $\hat{T}_1^2$. This lets CC theory capture correlated electron motion efficiently in a compact form. In practice, truncations such as CCSD or CCSD(T) balance accuracy with cost.

**Conceptual connection.** From a linear algebra perspective, HF reduces the electronic Schrödinger equation to a nonlinear eigenvalue problem in a finite basis, while CC theory reformulates correlation through an exponential operator acting on a reference vector in Hilbert space. Both rely on matrix representations, iterative solution techniques, and controlled approximations to the exact many-electron problem.
:::
"""))

write(cells, "02_Ab_Initio_Methods.ipynb", "Computational Methods, Part 1: Ab Initio Methods")
