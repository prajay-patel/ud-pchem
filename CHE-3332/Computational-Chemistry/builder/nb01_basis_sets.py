from nbkit import md, code, setup_cell, HOW_TO, answer, write

cells = []
cells.append(md(r"""
# Basis Sets

**What you will do today**
1. See how the choice of **basis set** changes the Hartree–Fock energy of a hydrogen atom, where we know the exact answer.
2. Repeat this for a small molecule and see how the **energy**, the **number of basis functions** and the **run time** are connected.
3. Look for **convergence toward the complete basis set (CBS) limit**.
""" + HOW_TO))

cells.append(md(r"""
## Background

Basis sets are classified according to how they are constructed and how they describe core and valence orbitals. In most modern quantum chemistry calculations, basis sets are built from **Gaussian-type functions**,

$$
\phi(\zeta, r) = N e^{-\zeta r^2}
$$

where $N$ is a normalization constant, $\zeta$ is the orbital exponent, and $r$ is the electron–nucleus distance. Gaussian functions are used because the product of two Gaussian functions is itself another Gaussian, which greatly simplifies the most computationally expensive steps involved in evaluating the electronic energy.

In practice, molecular orbitals are expressed as linear combinations of many Gaussian *primitive* functions. Combining primitives into *contracted* basis functions reduces the total number of basis functions required while still providing an accurate mathematical representation of molecular orbitals. Gaussian basis sets are therefore organized into hierarchies of increasing size, commonly referred to by their "zeta" ($\zeta$) level. Increasing the $\zeta$ level increases computational cost, but it also provides a systematic way to improve the quality of the results and approach quantitative accuracy.

A **minimal basis set** (for example, STO-3G) assigns one basis function to each atomic orbital and reflects the simplest molecular orbital picture. However, minimal basis sets are generally very inaccurate because they do not provide sufficient flexibility to describe the full electronic space. The construction of basis sets follows the **variational principle** provided the method is variational: adding more basis functions always lowers the calculated energy, while remaining above the exact ground-state energy. Most practical basis sets are **split-valence** basis sets, in which core electrons are described separately from valence electrons, allowing greater flexibility where it matters most for chemical bonding.

As a practical balance between cost and accuracy, a **triple-$\zeta$** basis set is often sufficient for routine calculations, as it uses three functions to describe each valence orbital. If a lower-cost calculation is required, a **double-$\zeta$** basis set may be used instead. For systems that have difficulty converging the self-consistent field (SCF) procedure, a smaller basis set is often a useful starting point before increasing the basis set size.

| Basis set family | Available atoms | Basis sets to use |
|---|---|---|
| Pople-style | H–Zn | **Double-ζ:** 6-31G, 6-31G\*, 6-31+G, 6-31+G\*<br>**Triple-ζ:** 6-311G, 6-311G\*, 6-311+G\* |
| def2 (Karlsruhe) | H–Rn[^ecp] | **Double-ζ:** def2-SVP<br>**Triple-ζ:** def2-TZVP, def2-TZVPP |
| Correlation consistent | H–Kr | **Double-ζ:** cc-pVDZ, aug-cc-pVDZ<br>**Triple-ζ:** cc-pVTZ, aug-cc-pVTZ<br>**Quadruple-ζ:** cc-pVQZ, aug-cc-pVQZ |

[^ecp]: Rb–Rn use an effective core potential.

### Pople basis sets

Pople basis sets are the common introductory basis sets. Their main feature is the number of Gaussian functions in the linear combination that describes an orbital. For example, the 6-31G basis set uses **6** Gaussian functions to describe the core electrons. Then there are **two** sets of functions for the valence electrons: the first is a linear combination of **3** Gaussians and the second is **1** Gaussian. Having two sets of valence functions makes 6-31G a double-$\zeta$ basis set.

```text
   Linear combination of 6                     Polarization functions
   Gaussians for core e⁻  ───►   6-31+G*   ◄── (the * : "squishiness")
                                   ▲  ▲
   Two sets of Gaussians  ─────────┘  └──────  Diffuse functions on non-H atoms
   for valence e⁻ (3 + 1)                       (the + : long-distance behavior)
```

Additional functions can be added to describe other effects: **polarization** functions (\* in Pople notation) describe the "squishiness" or polarizability of orbitals, and **diffuse** functions (+) describe the behavior far from the nucleus. Because Pople basis sets were built only up to the 3*d* transition metals, they are not as popular as they once were. The trade-off is that they are smaller than comparable basis sets, so calculations finish faster.

### Correlation consistent basis sets

The correlation consistent basis sets are named **cc-pV*n*Z**: correlation consistent (cc), polarized (p), valence (V), *n*-zeta (*n*Z), where *n* = D (double), T (triple), Q (quadruple), and so on. They can be augmented with low-exponent diffuse functions, giving the **aug-cc-pV*n*Z** basis sets. Other variations exist for more specific situations.

### Pseudopotentials

For elements beyond the first-row transition metals ($Z \geq 37$), all-electron basis sets become expensive because many basis functions are needed to describe core electrons, and relativistic effects must be considered. **Effective core potentials (ECPs)**, also called pseudopotentials, replace the core electrons with a fitted potential derived from relativistic calculations, while the valence electrons are treated explicitly. This significantly reduces cost with minimal loss of accuracy. Some programs apply the appropriate ECP automatically when a basis set is selected; others require it to be specified. The [Basis Set Exchange](https://www.basissetexchange.org) is a valuable resource for finding basis sets and ECPs for specific elements.
"""))

cells.append(md(r"""
## ⚙️ Setup

Run the cell below **once** every time you open this notebook. It loads the tools we need. The code is hidden because you don't need to read it, but you can click the **⋯** to peek if you're curious.
"""))
cells.append(setup_cell())

# ---------------- Part 1: H atom -----------------
cells.append(md(r"""
## Part 1: The hydrogen atom

:::{admonition} 🧪 Exercise 1: Basis sets for H
:class: important
* Build an input file for a **hydrogen atom** (charge 0, multiplicity 2) using the **Psi4** program.
* With the **Hartree–Fock (HF)** method, run a single point calculation using each of these basis sets:
  * def2-SVP, def2-TZVP, def2-QZVP
  * cc-pVDZ, cc-pVTZ, cc-pVQZ, aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ
* For each calculation, record the **number of basis functions** and the **final single point energy** (in Hartree, to at least six decimal places).
:::

:::{note}
**If you use ChemCompute (Option B):** you can click the buttons in the setup calculation to build an input file, or use the optional tool to edit the input file by hand (change the basis set to the ones in the list above). The optional tool opens the file in an in-browser text editor. When your input file is ready, click **Submit calculation**. These jobs start almost immediately. Keep the memory and cores the same, since these are small systems.
:::
"""))

cells.append(code(r"""
# The list of basis sets for Part 1 (you don't need to change this)
H_BASIS_SETS = ["def2-SVP", "def2-TZVP", "def2-QZVP",
                "cc-pVDZ", "cc-pVTZ", "cc-pVQZ",
                "aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ"]

# This dictionary will hold your results. It starts out empty.
H_results = {}
"""))

cells.append(md(r"""
### Option A: run the calculations here with Psi4
This takes less than a minute.
"""))
cells.append(code(r"""
# A hydrogen atom: one atom (H) at the origin
hydrogen = "H 0.0 0.0 0.0"

for basis in H_BASIS_SETS:
    r = run_psi4(hydrogen, method="scf", basis=basis, charge=0, multiplicity=2,
                 label=f"H_HF_{basis}")
    H_results[basis] = {"Number of basis functions": r["n_basis_functions"],
                        "Energy (Eh)": r["final_energy"]}
"""))

cells.append(md(r"""
### Option B1: read your ChemCompute output files
Upload your output files to the same folder as this notebook, then type each **file name** (in quotes) next to its basis set. Leave `None` for any you don't have.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: the file name for each basis set, e.g. "H_ccpVDZ.out"
H_files = {
    "def2-SVP":    None,
    "def2-TZVP":   None,
    "def2-QZVP":   None,
    "cc-pVDZ":     None,
    "cc-pVTZ":     None,
    "cc-pVQZ":     None,
    "aug-cc-pVDZ": None,
    "aug-cc-pVTZ": None,
    "aug-cc-pVQZ": None,
}

for basis, filename in H_files.items():
    if filename is not None:
        r = read_output(filename)
        if r is not None:
            fill_in(H_results, {basis: {"Number of basis functions": r["n_basis_functions"],
                                        "Energy (Eh)": r["final_energy"]}})
"""))

cells.append(md(r"""
### Option B2: type the numbers in
Replace each `None` with your number. Energies are in Hartree, so **include the minus sign**.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE:          [number of basis functions, final single point energy in Hartree]
H_typed = {
    "def2-SVP":    [None, None],
    "def2-TZVP":   [None, None],
    "def2-QZVP":   [None, None],
    "cc-pVDZ":     [None, None],
    "cc-pVTZ":     [None, None],
    "cc-pVQZ":     [None, None],
    "aug-cc-pVDZ": [None, None],
    "aug-cc-pVTZ": [None, None],
    "aug-cc-pVQZ": [None, None],
}

fill_in(H_results, {b: {"Number of basis functions": v[0], "Energy (Eh)": v[1]}
                    for b, v in H_typed.items()})
"""))

cells.append(md(r"""
### Table 2: Basis set results for H
Run the cell below to build the table. The last two columns show how far each energy is from the exact answer, $-0.5$ Hartree.

:::{admonition} 💡 Remark
:class: seealso
Hartree–Fock is a **variational** method. The variational principle states that for a given Hamiltonian, *any* trial wavefunction has an average energy that is **greater than or equal to** that of the true ground state. So the HF energy is an **upper bound** to the ground-state energy. By definition, the energy of a hydrogen atom is **−0.5 Hartree**. (See *Extra information* at the end of this notebook.)
:::
"""))
cells.append(code(r"""
EXACT_H = -0.5   # exact energy of a hydrogen atom (Hartree)

missing(H_results, H_BASIS_SETS, ["Number of basis functions", "Energy (Eh)"])
H_table = pd.DataFrame(H_results).T.reindex(H_BASIS_SETS)
H_table["Error (Eh)"] = H_table["Energy (Eh)"] - EXACT_H
H_table["Error (kcal/mol)"] = H_table["Error (Eh)"] * HARTREE_TO_KCAL
H_table
"""))

cells.append(md(r"""
### Plot: energy vs. number of basis functions
"""))
cells.append(code(r"""
fig, ax = plt.subplots()
families = {"def2": "o", "cc-pV": "s", "aug-cc-pV": "^"}
for family, marker in families.items():
    rows = [b for b in H_table.index if b.startswith(family)]
    data = H_table.loc[rows].dropna()
    ax.plot(data["Number of basis functions"], data["Energy (Eh)"], marker=marker,
            label=family + "…")
    for b, row in data.iterrows():
        ax.annotate(b, (row["Number of basis functions"], row["Energy (Eh)"]),
                    textcoords="offset points", xytext=(4, 4), fontsize=8)
ax.axhline(EXACT_H, color="gray", linestyle="--", label="exact (−0.5 Eh)")
ax.set_xlabel("Number of basis functions")
ax.set_ylabel("HF energy (Hartree)")
ax.set_title("Hydrogen atom: HF energy vs. basis set size")
ax.legend()
plt.show()
"""))
cells.append(answer("Which basis set came closest to −0.5 Hartree? Do any of the energies fall *below* −0.5 Hartree? What does that tell you about the variational principle?"))

# ---------------- Part 2: small molecule -----------------
cells.append(md(r"""
## Part 2: A small molecule

:::{admonition} 🧪 Exercise 2: Basis sets for a small molecule
:class: important
* Build a simple molecule, for example water (H₂O), ammonia (NH₃), methane (CH₄) or carbon dioxide (CO₂). Limit it to **4 or fewer non-H atoms** so you can finish all the calculations in class.
* With **Hartree–Fock (HF)**, run a single point calculation with each basis set:
  * 6-31G, 6-31G\*, 6-31+G, 6-31G\*\*, 6-31++G\*\*
  * def2-SVP, def2-TZVP, def2-QZVP
  * cc-pVDZ, cc-pVTZ, cc-pVQZ
  * aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ
* Record the **number of basis functions**, **final single point energy**, and **wall time** for each.
:::

### Step 1: Choose your molecule
Pick one of the ready-made molecules **or** paste coordinates from the ChemCompute molecule builder. On ChemCompute, after you build a molecule, the input file shows lines like `O  0.000  0.000  0.117`. Copy just those atom lines.
"""))
cells.append(code(r'''
# Ready-made molecules (coordinates in Ångström)
ready_made = {
    "water": """
O   0.000000   0.000000   0.117300
H   0.000000   0.757200  -0.469200
H   0.000000  -0.757200  -0.469200""",
    "ammonia": """
N   0.000000   0.000000   0.116700
H   0.000000   0.940700  -0.272300
H   0.814700  -0.470300  -0.272300
H  -0.814700  -0.470300  -0.272300""",
    "methane": """
C   0.000000   0.000000   0.000000
H   0.629100   0.629100   0.629100
H  -0.629100  -0.629100   0.629100
H  -0.629100   0.629100  -0.629100
H   0.629100  -0.629100  -0.629100""",
    "carbon dioxide": """
C   0.000000   0.000000   0.000000
O   0.000000   0.000000   1.160000
O   0.000000   0.000000  -1.160000""",
}

# ✏️ EDIT HERE: type the name of a ready-made molecule, OR "my own"
molecule_choice = "water"

# ✏️ EDIT HERE (only if you chose "my own"): paste your atom lines between the triple quotes
my_own_molecule = """
"""
my_charge = 0          # ✏️ EDIT HERE if needed
my_multiplicity = 1    # ✏️ EDIT HERE if needed (odd number of electrons → 2)

if molecule_choice == "my own":
    molecule_xyz = my_own_molecule
else:
    molecule_xyz = ready_made[molecule_choice]
print("Your molecule:", molecule_xyz)
'''))

cells.append(code(r"""
MOL_BASIS_SETS = ["6-31G", "6-31G*", "6-31+G", "6-31G**", "6-31++G**",
                  "def2-SVP", "def2-TZVP", "def2-QZVP",
                  "cc-pVDZ", "cc-pVTZ", "cc-pVQZ",
                  "aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ"]
COLUMNS = ["Number of basis functions", "Energy (Eh)", "Wall time (s)"]
mol_results = {}
"""))

cells.append(md(r"""
### Option A: run the calculations here with Psi4
For water, all 14 basis sets take a few minutes in total; the quadruple-ζ basis sets are the slowest. Watch the times as they print. That is part of the experiment!
"""))
cells.append(code(r"""
for basis in MOL_BASIS_SETS:
    r = run_psi4(molecule_xyz, method="scf", basis=basis,
                 charge=my_charge, multiplicity=my_multiplicity,
                 label=f"{molecule_choice}_HF_{basis}")
    mol_results[basis] = {"Number of basis functions": r["n_basis_functions"],
                          "Energy (Eh)": r["final_energy"],
                          "Wall time (s)": r["wall_time_s"]}
"""))

cells.append(md(r"""
### Option B1: read your ChemCompute output files
:::{note}
The wall time is read from the line `Psi4 wall time for execution` near the end of each output file. If your file doesn't have it, you can type the time in Option B2 instead.
:::
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: the file name for each basis set (leave None if you don't have it)
mol_files = {
    "6-31G":       None,
    "6-31G*":      None,
    "6-31+G":      None,
    "6-31G**":     None,
    "6-31++G**":   None,
    "def2-SVP":    None,
    "def2-TZVP":   None,
    "def2-QZVP":   None,
    "cc-pVDZ":     None,
    "cc-pVTZ":     None,
    "cc-pVQZ":     None,
    "aug-cc-pVDZ": None,
    "aug-cc-pVTZ": None,
    "aug-cc-pVQZ": None,
}

for basis, filename in mol_files.items():
    if filename is not None:
        r = read_output(filename)
        if r is not None:
            fill_in(mol_results, {basis: {"Number of basis functions": r["n_basis_functions"],
                                          "Energy (Eh)": r["final_energy"],
                                          "Wall time (s)": r["wall_time_s"]}})
"""))

cells.append(md(r"""
### Option B2: type the numbers in
"""))
cells.append(code(r"""
# ✏️ EDIT HERE:   [number of basis functions, energy in Hartree, wall time in seconds]
mol_typed = {
    "6-31G":       [None, None, None],
    "6-31G*":      [None, None, None],
    "6-31+G":      [None, None, None],
    "6-31G**":     [None, None, None],
    "6-31++G**":   [None, None, None],
    "def2-SVP":    [None, None, None],
    "def2-TZVP":   [None, None, None],
    "def2-QZVP":   [None, None, None],
    "cc-pVDZ":     [None, None, None],
    "cc-pVTZ":     [None, None, None],
    "cc-pVQZ":     [None, None, None],
    "aug-cc-pVDZ": [None, None, None],
    "aug-cc-pVTZ": [None, None, None],
    "aug-cc-pVQZ": [None, None, None],
}

fill_in(mol_results, {b: dict(zip(COLUMNS, v)) for b, v in mol_typed.items()})
"""))

cells.append(md(r"""
### Tables 3–5: Results for your molecule, by basis set family

:::{admonition} 💡 Remark
:class: seealso
Use these conversions to turn Hartree ($E_h$) into more familiar units. They make the most sense for **relative** energies (differences between two values) rather than absolute single point energies.

$$1\ \text{Hartree} = 27.2\ \text{eV} = 627.5095\ \text{kcal/mol}$$
:::
"""))
cells.append(code(r"""
missing(mol_results, MOL_BASIS_SETS, COLUMNS)
mol_table = pd.DataFrame(mol_results).T.reindex(MOL_BASIS_SETS)[COLUMNS]

# Which family does each basis set belong to?
def family(b):
    if b.startswith("def2"):  return "def2"
    if b.startswith("6-31"):  return "Pople"
    if b.startswith("aug"):   return "aug-cc-pVnZ"
    return "cc-pVnZ"
mol_table["Family"] = [family(b) for b in mol_table.index]

# Energy relative to the lowest energy you found, in kcal/mol
mol_table["Relative energy (kcal/mol)"] = (mol_table["Energy (Eh)"] - mol_table["Energy (Eh)"].min()) * HARTREE_TO_KCAL

tables = {"Table 3: def2 basis sets": ["def2"],
          "Table 4: Pople basis sets": ["Pople"],
          "Table 5: Correlation consistent basis sets": ["cc-pVnZ", "aug-cc-pVnZ"]}
for title, fams in tables.items():
    print("\n" + title)
    display(mol_table[mol_table["Family"].isin(fams)].drop(columns="Family"))
"""))

cells.append(md(r"""
### Plots: energy and wall time vs. number of basis functions
"""))
cells.append(code(r"""
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
for fam, marker in [("Pople", "D"), ("def2", "o"), ("cc-pVnZ", "s"), ("aug-cc-pVnZ", "^")]:
    data = mol_table[mol_table["Family"] == fam].dropna(subset=["Energy (Eh)"])
    ax1.plot(data["Number of basis functions"], data["Energy (Eh)"], marker=marker, label=fam)
    data_t = mol_table[mol_table["Family"] == fam].dropna(subset=["Wall time (s)"])
    ax2.plot(data_t["Number of basis functions"], data_t["Wall time (s)"], marker=marker,
             linestyle="none", label=fam)
ax1.set_xlabel("Number of basis functions"); ax1.set_ylabel("HF energy (Hartree)")
ax1.set_title(f"{molecule_choice}: energy vs. basis size"); ax1.legend()
ax2.set_xlabel("Number of basis functions"); ax2.set_ylabel("Wall time (s)")
ax2.set_title(f"{molecule_choice}: cost vs. basis size"); ax2.legend()
plt.tight_layout(); plt.show()
"""))
cells.append(answer("What are the correlations between wall time and the number of basis functions? Is the relationship linear?"))

cells.append(md(r"""
### Approaching the complete basis set (CBS) limit

The calculated energies typically decrease as the number of basis functions increases. This is described as **convergence toward the complete basis set (CBS) limit**, the hypothetical result with an infinite number of basis functions. The cell below shows how much the energy drops at each step up the ladder within each family.
"""))
cells.append(code(r"""
ladders = {"def2":        ["def2-SVP", "def2-TZVP", "def2-QZVP"],
           "cc-pVnZ":     ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ"],
           "aug-cc-pVnZ": ["aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ"]}

rows = []
for fam, ladder in ladders.items():
    E = mol_table.loc[ladder, "Energy (Eh)"]
    for small, big in zip(ladder[:-1], ladder[1:]):
        rows.append({"Family": fam, "Step": f"{small} → {big}",
                     "Energy change (kcal/mol)": (E[big] - E[small]) * HARTREE_TO_KCAL})
steps = pd.DataFrame(rows)
display(steps)

fig, ax = plt.subplots()
for fam, ladder in ladders.items():
    E = mol_table.loc[ladder, "Energy (Eh)"]
    ax.plot([2, 3, 4], (E - E.iloc[-1]) * HARTREE_TO_KCAL, marker="o", label=fam)
ax.set_xticks([2, 3, 4]); ax.set_xticklabels(["double-ζ", "triple-ζ", "quadruple-ζ"])
ax.set_ylabel("Energy above the quadruple-ζ result (kcal/mol)")
ax.set_title("Convergence with basis set size"); ax.legend()
plt.show()
"""))

cells.append(md(r"""
:::{dropdown} ⭐ Going further (optional, for Physical Chemistry students): extrapolate to the CBS limit
A common functional form for HF energies is an **exponential decay** in the cardinal number $n$ (D = 2, T = 3, Q = 4):

$$E(n) = E_\text{CBS} + A\,e^{-Bn}$$

With three points (D, T, Q) there are exactly three unknowns, so we can solve for $E_\text{CBS}$ directly:

$$E_\text{CBS} = \frac{E_2 E_4 - E_3^2}{E_2 + E_4 - 2E_3}$$

Run the next cell to try it.
:::
"""))
cells.append(code(r"""
for fam, ladder in ladders.items():
    E2, E3, E4 = mol_table.loc[ladder, "Energy (Eh)"]
    E_cbs = (E2 * E4 - E3**2) / (E2 + E4 - 2 * E3)
    print(f"{fam:12s}  E(CBS) ≈ {E_cbs:.6f} Eh   "
          f"(quadruple-ζ is {(E4 - E_cbs) * HARTREE_TO_KCAL:.3f} kcal/mol above it)")
"""))

cells.append(md(r"""
### 💾 Save your data
These CSV files open in Excel, Google Sheets, etc. Use them for the graphs in your report.
"""))
cells.append(code(r"""
save_csv(H_table, "basis_sets_H_atom.csv")
save_csv(mol_table, f"basis_sets_{molecule_choice.replace(' ', '_')}.csv")
"""))

cells.append(md(r"""
## Follow-up assignment

Create a **max 1–2 page report, single spaced**, that discusses the activity performed in class. Include a graph or two to explain trends (any software is fine, including the plots above). Explain the results presented in your graphs and answer the discussion questions below. This should not be a drawn-out effort; the single spacing and page limit should help keep responses short.

### Discussion questions
1. Create various plots to show trends in the data you collected in Tables 2–5.
2. What trends do you notice for the H atom calculations? Which basis set was closest to the true ground state energy? Why do you think this is? As the remark stated, Hartree–Fock is a variational method; does this generally hold true?
3. What trends do you notice for the small molecule you chose? What are the correlations between wall time and number of basis functions?
4. Using your calculated energies for the small molecule:
   1. Describe how the total energy changes as the basis set size increases.
   2. Do the changes in energy between successive basis sets become larger, smaller, or stay about the same as the basis set improves?
   3. Based on your results, does the energy appear to be approaching a limiting value? Support your answer with evidence from your data.

   Focus on observable trends rather than mathematical or theoretical details. **If you have taken Physical Chemistry (or equivalent)**, also consider:
   1. Explain why finite basis set calculations exhibit basis set incompleteness error.
   2. Discuss how the variational principle constrains Hartree–Fock energies as the basis set size increases.
   3. Briefly describe one common functional form used for CBS extrapolation (e.g., exponential decay or inverse-power behavior) and explain why such an extrapolation is reasonable.
"""))
for q in ["Question 2", "Question 3", "Question 4"]:
    cells.append(answer(q))

cells.append(md(r"""
## Extra information for context

:::{dropdown} The variational principle
The variational principle provides a practical way to approximate the ground-state energy of a quantum system. It guarantees that any approximate description of the wavefunction will produce an energy that is greater than or equal to the true ground-state energy.

For a system described by a Hamiltonian operator $\hat{H}$, the energy computed from any normalized trial wavefunction $\psi_\text{trial}$ is

$$
E[\psi_\text{trial}] = \frac{\langle \psi_\text{trial} | \hat{H} | \psi_\text{trial} \rangle}{\langle \psi_\text{trial} | \psi_\text{trial} \rangle} \geq E_0
$$

where $E_0$ is the exact ground-state energy. Equality occurs only when $\psi_\text{trial}$ is exact.

The ground state is the most stable arrangement allowed by quantum mechanics. Any incorrect spatial shape, curvature, or nodal structure in $\psi_\text{trial}$ introduces extra kinetic or potential energy. As a result, approximate wavefunctions always overestimate the true ground-state energy.

In computational chemistry, the **basis set plays the role of the trial wavefunction**. Instead of guessing the full wavefunction directly, we represent it as a linear combination of basis functions:

$$\psi_\text{trial} = \sum_i c_i \phi_i$$

where $c_i$ are the coefficients and $\phi_i$ are the basis functions. The chosen basis set defines the space of allowed wavefunctions. A small or inflexible basis set restricts the possible shapes of $\psi_\text{trial}$, leading to higher energies. A larger or more flexible basis set allows better approximations and lower energies.

**Key takeaways.** Because the variational principle guarantees an upper bound, increasing the size of the basis set can only lower or leave unchanged the calculated energy. As the basis set becomes complete, the energy approaches the exact solution for the chosen electronic structure method: *systematic convergence toward the basis set limit*.
* Better basis sets provide better trial wavefunctions.
* Better trial wavefunctions give lower energies.
* This behavior is guaranteed by the variational principle.
:::

:::{dropdown} Proof of the variational theorem
Let $\{\psi_n\}$ be the complete, orthonormal set of exact eigenfunctions of $\hat{H}$, $\hat{H}\psi_n = E_n\psi_n$, with $E_0 \leq E_1 \leq E_2 \leq \cdots$

Any normalized trial wavefunction can be expanded in this basis: $\psi_\text{trial} = \sum_n c_n \psi_n$ with $\sum_n |c_n|^2 = 1$.

The expectation value of the energy is then

$$
E[\psi_\text{trial}] = \langle \psi_\text{trial} | \hat{H} | \psi_\text{trial} \rangle = \sum_n |c_n|^2 E_n \geq E_0 \sum_n |c_n|^2 = E_0
$$

Equality holds only when $|c_0|^2 = 1$, meaning the trial wavefunction is exactly the ground-state eigenfunction.

**Interpretation.** The basis set defines the trial wavefunction space. Within that space, the variational principle guarantees the lowest possible energy. The variational energy is a weighted average of exact eigenvalues, and no average can lie below the smallest value being averaged. Basis sets define the guess; Hartree–Fock and other methods perform the variational minimization. Methods derived with perturbation theory (e.g., MP2, CCSD(T)) are **non-variational**.
:::
"""))

write(cells, "01_Basis_Sets.ipynb", "Basis Sets")
