from nbkit import md, code, setup_cell, HOW_TO, answer, write

cells = []
cells.append(md(r"""
# Computational Methods, Part 2: Density Functional Theory

**What you will do today**
1. Calculate **dipole moments** with density functionals from different rungs of **Jacob's ladder** and compare them with reference values.
2. Find out whether some rungs or functional families are **consistently** better, or whether it depends on the molecule.
3. See how the **run time** changes as you climb the ladder, using an organic molecule of your choice.
""" + HOW_TO + r"""
:::{admonition} 🖥️ Using Expanse and ORCA?
:class: seealso
This week's in-class activity also practices running **ORCA** on **Expanse**. If you do your calculations there, you can still use this notebook: Option B1 reads **ORCA output files** as well as Psi4/ChemCompute ones. It picks up the final energy, the dipole moment (`Magnitude (Debye)`), and the `TOTAL RUN TIME`.
:::
"""))

cells.append(md(r"""
## Background

Last week we explored *ab initio* (wavefunction) methods. They are systematically improvable, but their cost rises steeply with system size. CCSD(T), with its $\mathcal{O}(N^7)$ scaling, is only really practical for small organic molecules (≈20–30 atoms), and maybe 40 atoms total on top-of-the-line hardware. So what can we do for larger molecules?

### Density functional theory

**Density functional theory (DFT)** is among the most popular computational methods, because it can give results comparable to more rigorous and demanding methods at a much lower cost. DFT starts from the **Hohenberg–Kohn theorems** (1964), an existence proof showing that the electron density $\rho(\mathbf{r})$ completely determines the ground-state electronic properties, including the energy. In practice, DFT means developing many **functionals** that approximate how electron exchange and correlation depend on the density. They come in many flavors, which can make picking one feel like throwing darts at a dartboard and hoping for a bulls-eye of agreement with experiment.

Instead of solving for the many-electron wavefunction, which depends on the coordinates of *all* electrons, DFT works with the electron density, which depends on only **three** spatial coordinates. This greatly simplifies the problem. The total electronic energy is

$$E[\rho] = T_s[\rho] + V_{ne}[\rho] + J[\rho] + E_{xc}[\rho]$$

Here $T_s[\rho]$ is the kinetic energy of non-interacting electrons, $V_{ne}[\rho]$ is the nuclear–electron attraction, $J[\rho]$ is the classical electron–electron repulsion, and $E_{xc}[\rho]$ is the **exchange–correlation energy**.

The first three terms can be evaluated exactly within the **Kohn–Sham** framework. $E_{xc}[\rho]$ accounts for the remaining quantum mechanical effects of exchange and correlation. Its exact form is **unknown**, so practical DFT relies on approximations to $E_{xc}$. This is where the "alphabet soup" of DFT comes from. In principle, the exact exchange–correlation functional would give the exact ground-state energy. DFT is implemented using the Kohn–Sham equations, which are conceptually similar to the HF equations: electrons are treated as non-interacting particles moving in an effective potential that reproduces the exact ground-state density.

### Jacob's ladder of approximations

| | Rung | Examples | What it uses |
|:---:|---|---|---|
| ☁️ | *"Heaven" of chemical accuracy* | | |
| **5** | Double hybrid (global, range-separated, local) | B2PLYP, PWPB95 | + MP2-like correlation |
| **4** | Hybrid (global, range-separated, local) | ωB97M-V, PBE0 | + some exact (HF) exchange |
| **3** | meta-GGA | TPSS, r²SCAN | + kinetic energy density |
| **2** | GGA | PBE, BP86 | + gradient of the density |
| **1** | LSDA | SVWN | density only |
| 🔥 | *Hartree "Hell"* | | |

Moving up the ladder increases computational cost, and in principle accuracy. Density functionals follow this **Jacob's ladder** in complexity, with each rung doing more with the density. You might expect the highest rungs to always agree best with experiment, but **this is not the case**. Unlike *ab initio* methods, DFT functionals have some built-in parameterization so that results agree *qualitatively*. For this reason, DFT is a great choice for qualitative results. Higher-rung functionals are more complex, but they are not automatically more accurate for every system. The best functional depends on the type of system and the property being studied, so **benchmarking** against experiment or high-level wavefunction methods is important when choosing a method.

### Strengths and limitations

DFT is widely used because it balances accuracy and cost well. It typically scales as $\mathcal{O}(N^4)$, where $N$ is the number of basis functions, which makes it much more affordable than many post-HF methods. However, standard functionals can struggle with:
* Dispersion (van der Waals) interactions
* Self-interaction error
* Long-range charge transfer
* Some open-shell or radical systems

:::{admonition} Summary
:class: tip
DFT replaces the many-electron wavefunction with the **electron density** as the central variable. Its accuracy depends strongly on the approximation used for the exchange–correlation functional, which makes **choosing a functional** a central decision in computational chemistry.
:::

**Table 1: Commonly used density functionals, by rung**

| DFT rung | Functionals |
|---|---|
| GGA | BLYP, PBE |
| Meta-GGA | TPSS, M06L |
| Hybrid GGA | B3LYP, BHandHLYP, PBE0 |
| Hybrid meta-GGA | TPSSh, M06, M06-2X, MN15 |
| Range-separated hybrids | ωB97X, CAM-B3LYP, LC-PBE |

**Table 2: Density functional families**

| Family | Functionals |
|---|---|
| Becke | BLYP, B3LYP, BHandHLYP, CAM-B3LYP |
| Becke | BP86, B3P86 |
| Perdew | PBE, PBE0 |
| Minnesota | M06L, M06-2X, MN15 |
| "ω" | ωB97X, ωB97X-D3, ωB97 |
"""))

cells.append(md(r"""
## ⚙️ Setup
Run the cell below **once** every time you open this notebook.
"""))
cells.append(setup_cell(extra=r'''
# Molecules from Table 3: coordinates in Ångström, reference dipole moments in Debye
MOLECULES = {
    "CN":  {"charge": 0, "multiplicity": 2, "dipole": 1.4318, "xyz": "C 0 0 0\nN 0 0 1.1718"},
    "CO":  {"charge": 0, "multiplicity": 1, "dipole": 0.1172, "xyz": "C 0 0 0\nO 0 0 1.1283"},
    "CS":  {"charge": 0, "multiplicity": 1, "dipole": 1.9692, "xyz": "C 0 0 0\nS 0 0 1.5349"},
    "HCl": {"charge": 0, "multiplicity": 1, "dipole": 1.1055, "xyz": "H 0 0 0\nCl 0 0 1.2746"},
    "HCN": {"charge": 0, "multiplicity": 1, "dipole": 3.0065, "xyz": "H 0 0 -1.0655\nC 0 0 0\nN 0 0 1.1532"},
    "HF":  {"charge": 0, "multiplicity": 1, "dipole": 1.8059, "xyz": "H 0 0 0\nF 0 0 0.9168"},
    "OH":  {"charge": 0, "multiplicity": 2, "dipole": 1.6550, "xyz": "O 0 0 0\nH 0 0 0.9697"},
    "H2O": {"charge": 0, "multiplicity": 1, "dipole": 1.8601,
            "xyz": "O 0 0 0.117300\nH 0 0.757200 -0.469200\nH 0 -0.757200 -0.469200"},
}

RUNGS = ["GGA", "meta-GGA", "Hybrid GGA", "Hybrid meta-GGA", "Range-separated hybrid"]
RUNG_COLORS = dict(zip(RUNGS, ["#4C72B0", "#55A868", "#C44E52", "#8172B2", "#CCB974"]))

# Name shown in tables  →  (rung, family, name Psi4 understands)
FUNCTIONALS = {
    "BLYP":      ("GGA", "Becke", "blyp"),
    "PBE":       ("GGA", "Perdew", "pbe"),
    "BP86":      ("GGA", "Becke", "bp86"),
    "TPSS":      ("meta-GGA", "TPSS", "tpss"),
    "M06-L":     ("meta-GGA", "Minnesota", "m06-l"),
    "r2SCAN":    ("meta-GGA", "Perdew", "r2scan"),
    "B3LYP":     ("Hybrid GGA", "Becke", "b3lyp"),
    "BHandHLYP": ("Hybrid GGA", "Becke", "bhhlyp"),
    "PBE0":      ("Hybrid GGA", "Perdew", "pbe0"),
    "B3P86":     ("Hybrid GGA", "Becke", "b3p86"),
    "TPSSh":     ("Hybrid meta-GGA", "TPSS", "tpssh"),
    "M06":       ("Hybrid meta-GGA", "Minnesota", "m06"),
    "M06-2X":    ("Hybrid meta-GGA", "Minnesota", "m06-2x"),
    "MN15":      ("Hybrid meta-GGA", "Minnesota", "mn15"),
    "ωB97X":     ("Range-separated hybrid", "ω", "wb97x"),
    "ωB97":      ("Range-separated hybrid", "ω", "wb97"),
    "CAM-B3LYP": ("Range-separated hybrid", "Becke", "cam-b3lyp"),
    "LC-ωPBE":   ("Range-separated hybrid", "Perdew", "lc-wpbe"),
}

def rung_of(name):
    return FUNCTIONALS.get(name, ("(other)", "(other)", None))[0]

def family_of(name):
    return FUNCTIONALS.get(name, ("(other)", "(other)", None))[1]
'''))

# ---------------- Part 1 -----------------
cells.append(md(r"""
## Part 1: Dipole moments up Jacob's ladder

We will explore the rungs of DFT with a **triple-ζ** basis set to answer two questions:
* How do computed dipole moments change as we move up the ladder?
* Are some rungs consistently better for all molecules, or does it depend on the system?

:::{admonition} 🧪 Exercise 1: Dipole moments
:class: important
1. Pick **2** molecules from Table 3 and compute their dipole moments with various density functionals and a **single** triple-ζ basis set (def2-TZVP, 6-311G\*, 6-311+G\*, cc-pVTZ, aug-cc-pVTZ, etc.).
2. You can use the ChemCompute input generator to quickly build the molecule.
3. Pick **2–3 functionals from each rung**. Think about functionals in the same **developer family** (with similar names).
:::

**Table 3: Sample molecules with dipole moments**

| Molecule | Charge | Multiplicity | Dipole moment (D) |
|---|:---:|:---:|:---:|
| CN | 0 | 2 | 1.4318 |
| CO | 0 | 1 | 0.1172 |
| CS | 0 | 1 | 1.9692 |
| HCl | 0 | 1 | 1.1055 |
| HCN | 0 | 1 | 3.0065 |
| HF | 0 | 1 | 1.8059 |
| OH | 0 | 2 | 1.6550 |
| H₂O | 0 | 1 | 1.8601 |
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: your two molecules (use the names exactly as in Table 3, e.g. "HCl", "H2O")
my_molecules = ["HF", "CO"]

# ✏️ EDIT HERE: one triple-zeta basis set for everything
dipole_basis = "def2-TZVP"

dipole_results = {}   # keys look like ("HF", "B3LYP")
"""))
cells.append(md(r"""
### Option A: run the calculations here with Psi4
The list below includes 3–4 functionals from each rung. To run fewer, put a `#` at the start of a line to "comment it out". Expect roughly 1–2 minutes per molecule.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE (optional): the functionals to run
my_functionals = [
    "BLYP", "PBE", "BP86",                      # GGA
    "TPSS", "M06-L", "r2SCAN",                  # meta-GGA
    "B3LYP", "BHandHLYP", "PBE0", "B3P86",      # hybrid GGA
    "TPSSh", "M06", "M06-2X", "MN15",           # hybrid meta-GGA
    "ωB97X", "ωB97", "CAM-B3LYP", "LC-ωPBE",    # range-separated hybrids
]

for mol in my_molecules:
    info = MOLECULES[mol]
    print(f"\n{mol}  (reference dipole {info['dipole']} D)")
    for fn in my_functionals:
        r = run_psi4(info["xyz"], method=FUNCTIONALS[fn][2], basis=dipole_basis,
                     charge=info["charge"], multiplicity=info["multiplicity"],
                     dipole=True, label=f"{mol}_{fn}_{dipole_basis}")
        dipole_results[(mol, fn)] = {"Basis set": dipole_basis, "Dipole moment (D)": r["dipole_debye"]}
"""))
cells.append(md(r"""
### Option B1: read your output files (ChemCompute/Psi4 **or** ORCA)
:::{note}
With **Psi4 on ChemCompute**, the dipole moment is only printed if you ask for it. Add this line to the end of your input file:
```python
oeprop(wfn, 'DIPOLE')
```
and make sure the energy line is `E, wfn = energy('b3lyp', return_wfn=True)` (with your functional in place of b3lyp). **ORCA** prints the dipole moment automatically.
:::
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: (molecule, functional, file name), one line per output file
dipole_files = [
    # ("HF", "B3LYP", "HF_b3lyp.out"),
    # ("HF", "PBE",   "HF_pbe.out"),
]
# (Delete the # at the start of a line to use it.)

for mol, fn, filename in dipole_files:
    r = read_output(filename)
    if r is not None:
        fill_in(dipole_results, {(mol, fn): {"Basis set": r.get("basis") or r.get("keywords"),
                                             "Dipole moment (D)": r["dipole_debye"]}})
"""))
cells.append(md(r"""
### Option B2: type the numbers in
Use functional names from Table 1 so the notebook knows which rung each belongs to. Other names still work; they are just grouped as "(other)".
"""))
cells.append(code(r"""
# ✏️ EDIT HERE: (molecule, functional, basis set, dipole moment in Debye)
dipole_typed = [
    # ("HF", "B3LYP", "def2-TZVP", 1.92),
]
for mol, fn, basis, mu in dipole_typed:
    fill_in(dipole_results, {(mol, fn): {"Basis set": basis, "Dipole moment (D)": mu}})
"""))

cells.append(md(r"""
### Table 4: Dipole moments at various levels of theory
"""))
cells.append(code(r"""
rows = []
for (mol, fn), v in dipole_results.items():
    ref = MOLECULES[mol]["dipole"]
    rows.append({"Molecule": mol, "Functional": fn, "Rung": rung_of(fn), "Family": family_of(fn),
                 "Basis set": v["Basis set"], "Dipole moment (D)": v["Dipole moment (D)"],
                 "Reference (D)": ref, "Error (D)": v["Dipole moment (D)"] - ref})
table4 = pd.DataFrame(rows)
table4["Rung"] = pd.Categorical(table4["Rung"], categories=RUNGS + ["(other)"], ordered=True)
table4 = table4.sort_values(["Molecule", "Rung"]).reset_index(drop=True)
display(table4)
save_csv(table4, "dipole_moments.csv")
"""))
cells.append(code(r"""
mols = table4["Molecule"].unique()
fig, axes = plt.subplots(1, len(mols), figsize=(6.5 * len(mols), 4.8), squeeze=False)
for ax, mol in zip(axes[0], mols):
    data = table4[table4["Molecule"] == mol]
    colors = [RUNG_COLORS.get(r, "gray") for r in data["Rung"]]
    ax.bar(data["Functional"], data["Dipole moment (D)"], color=colors)
    ax.axhline(MOLECULES[mol]["dipole"], color="black", linestyle="--", label="reference")
    ax.set_title(mol); ax.set_ylabel("Dipole moment (D)")
    ax.tick_params(axis="x", rotation=60)
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in RUNG_COLORS.values()]
fig.legend(handles + [plt.Line2D([], [], color="black", linestyle="--")],
           RUNGS + ["reference"], loc="upper center", ncol=6, fontsize=9, bbox_to_anchor=(0.5, 1.04))
plt.tight_layout(); plt.show()
"""))
cells.append(md(r"""
### Which rung or family does best?
**Mean absolute error (MAE)** is the average size of the error, ignoring its sign. Smaller is better.
"""))
cells.append(code(r"""
table4["|Error| (D)"] = table4["Error (D)"].abs()
print("Mean absolute error by RUNG (Debye):")
display(table4.pivot_table(index="Rung", columns="Molecule", values="|Error| (D)", aggfunc="mean", observed=True))
print("Mean absolute error by FAMILY (Debye):")
display(table4.pivot_table(index="Family", columns="Molecule", values="|Error| (D)", aggfunc="mean", observed=True))
print("Best functional for each molecule:")
display(table4.loc[table4.groupby("Molecule")["|Error| (D)"].idxmin(), ["Molecule", "Functional", "Rung", "Dipole moment (D)", "Error (D)"]])
"""))
cells.append(md(r"""
:::{admonition} 💡 Tip: the basis set matters too
:class: seealso
Dipole moments depend on how well the basis set describes electron density **far from the nuclei**. If most of your functionals overshoot the reference, change `dipole_basis` to one with **diffuse** functions (e.g., `"aug-cc-pVTZ"` or `"6-311+G*"`), rerun, and compare. Is the ranking of the rungs the same?
:::
"""))
cells.append(answer("What do you notice about functional rung vs. predicted dipole moment? Functional family vs. dipole moment? Did the same functional do best for both molecules?"))

# ---------------- Part 2 -----------------
cells.append(md(r"""
## Part 2: How long does it take? An organic molecule

:::{admonition} 🧪 Exercise 2: Run time vs. rung
:class: important
1. Use the ChemCompute interface to quickly build an organic molecule of your choice. It will most likely have **no charge** and a **multiplicity of 1**. If the output says you have an odd number of electrons, change the multiplicity.
2. Run it with various density functionals (one or more from each rung) and the same basis set.
3. Record the run time of each job.
:::

:::{note}
**On Expanse with ORCA:** copy the coordinates into an ORCA input file and submit the job. You will be using **64 cores** (we've only been using 1 so far), so jobs finish a lot faster than you might expect. The notebook reads the `TOTAL RUN TIME` line from each ORCA output. Only compare run times from the **same** computer and number of cores!
:::
"""))
cells.append(code(r'''
ready_made_organics = {
    "ethanol": """
C  -0.0466   0.5502   0.0000
C   1.2263  -0.2768   0.0000
O  -1.1460  -0.3577   0.0000
H  -0.0995   1.1987   0.8823
H  -0.0995   1.1987  -0.8823
H   2.1022   0.3786   0.0000
H   1.2661  -0.9196   0.8838
H   1.2661  -0.9196  -0.8838
H  -1.9665   0.1488   0.0000""",
    "acetone": """
C   0.0000   0.0000   0.1830
O   0.0000   0.0000   1.3940
C   0.0000   1.2870  -0.6050
C   0.0000  -1.2870  -0.6050
H   0.0000   2.1500   0.0620
H   0.8800   1.3300  -1.2530
H  -0.8800   1.3300  -1.2530
H   0.0000  -2.1500   0.0620
H   0.8800  -1.3300  -1.2530
H  -0.8800  -1.3300  -1.2530""",
    "benzene": """
C   0.0000   1.3970   0.0000
C   1.2098   0.6985   0.0000
C   1.2098  -0.6985   0.0000
C   0.0000  -1.3970   0.0000
C  -1.2098  -0.6985   0.0000
C  -1.2098   0.6985   0.0000
H   0.0000   2.4810   0.0000
H   2.1486   1.2405   0.0000
H   2.1486  -1.2405   0.0000
H   0.0000  -2.4810   0.0000
H  -2.1486  -1.2405   0.0000
H  -2.1486   1.2405   0.0000""",
}

# ✏️ EDIT HERE: a ready-made molecule name, OR "my own"
organic_choice = "ethanol"

# ✏️ EDIT HERE (only for "my own"): paste the atom lines from ChemCompute
my_organic = """
"""
organic_charge = 0          # ✏️ EDIT HERE if needed
organic_multiplicity = 1    # ✏️ EDIT HERE if needed

organic_xyz = my_organic if organic_choice == "my own" else ready_made_organics[organic_choice]
timing_results = {}
'''))
cells.append(md(r"""
### Option A: run the calculations here with Psi4
For ethanol with def2-TZVP, expect anywhere from a few seconds (GGA) to about a minute (hybrid meta-GGA) per functional.
"""))
cells.append(code(r"""
# ✏️ EDIT HERE (optional)
timing_basis = "def2-TZVP"
timing_functionals = ["PBE", "BLYP", "TPSS", "M06-L", "B3LYP", "PBE0", "TPSSh", "M06-2X", "ωB97X", "CAM-B3LYP"]

for fn in timing_functionals:
    r = run_psi4(organic_xyz, method=FUNCTIONALS[fn][2], basis=timing_basis,
                 charge=organic_charge, multiplicity=organic_multiplicity,
                 label=f"{organic_choice}_{fn}_{timing_basis}")
    timing_results[fn] = {"Basis set": timing_basis, "Energy (Eh)": r["final_energy"],
                          "Run time (s)": r["wall_time_s"]}
"""))
cells.append(md("### Option B1: read your output files (ChemCompute/Psi4 **or** ORCA)"))
cells.append(code(r"""
# ✏️ EDIT HERE: (functional, file name), one line per output file
timing_files = [
    # ("B3LYP", "ethanol_b3lyp.out"),
]
for fn, filename in timing_files:
    r = read_output(filename)
    if r is not None:
        fill_in(timing_results, {fn: {"Basis set": r.get("basis") or r.get("keywords"),
                                      "Energy (Eh)": r["final_energy"], "Run time (s)": r["wall_time_s"]}})
"""))
cells.append(md("### Option B2: type the numbers in"))
cells.append(code(r"""
# ✏️ EDIT HERE: (functional, basis set, energy in Hartree, run time in seconds)
timing_typed = [
    # ("B3LYP", "def2-TZVP", -155.123456, 42.0),
]
for fn, basis, E, t in timing_typed:
    fill_in(timing_results, {fn: {"Basis set": basis, "Energy (Eh)": E, "Run time (s)": t}})
"""))
cells.append(code(r"""
timing = pd.DataFrame(timing_results).T
timing["Run time (s)"] = timing["Run time (s)"].astype(float)
timing.insert(0, "Rung", [rung_of(f) for f in timing.index])
timing["Rung"] = pd.Categorical(timing["Rung"], categories=RUNGS + ["(other)"], ordered=True)
timing = timing.sort_values("Rung")
display(timing)
save_csv(timing, f"dft_timing_{organic_choice.replace(' ', '_')}.csv")

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.bar(timing.index, timing["Run time (s)"], color=[RUNG_COLORS.get(r, "gray") for r in timing["Rung"]])
ax.set_ylabel("Run time (s)")
ax.set_title(f"{organic_choice}: run time by functional")
ax.tick_params(axis="x", rotation=45)
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in RUNG_COLORS.values()]
ax.legend(handles, RUNGS, fontsize=8)
plt.tight_layout(); plt.show()
"""))
cells.append(answer("Did you notice anything about the run time based on functional rung?"))

cells.append(md(r"""
## Follow-up assignment

Create a **max 1–2 page report, single spaced**, that discusses the activity performed in class. Include a graph or two to explain trends (any software is fine, including the plots above). Explain the results presented in your graphs and answer the discussion questions below. This should not be a drawn-out effort; the single spacing and page limit should help keep responses short.

### Discussion questions
1. For the dipole moment calculations:
   * What observations can you make about functional rung vs. predicted dipole moment?
   * What about functional family vs. dipole moment?
   * Did the same functional perform best for both molecules? Would you expect this to hold true for every molecule? What factors might make it different?
2. For the organic molecule:
   * What molecule did you build? Which functionals did you pick?
   * Did you notice anything about the time it took to complete the job (total run time) based on functional rung?
   * Where do you see good use cases for DFT, based on this exercise and the best practices article?
"""))
for q in ["Question 1", "Question 2"]:
    cells.append(answer(q))

cells.append(md(r"""
## Extra information for context

:::{dropdown} Local density approximation (LDA)
In the LDA, the exchange–correlation energy depends only on the *value* of the electron density at each point in space:

$$E_{xc}^\text{LDA} = \int \rho(\mathbf{r})\,\varepsilon_{xc}[\rho(\mathbf{r})]\,d^3\mathbf{r}$$

Here $\varepsilon_{xc}$ is the exchange–correlation energy per particle of a uniform electron gas. LDA works reasonably well for some solid-state systems but is often too simple for accurate molecular chemistry.
:::

:::{dropdown} Generalized gradient approximation (GGA)
The GGA improves on LDA by including information about how the electron density changes in space, its **gradient**:

$$E_{xc}^\text{GGA} = \int e_{xc}^\text{GGA}\big(n_\uparrow(\mathbf{r}), n_\downarrow(\mathbf{r}), |\nabla n_\uparrow(\mathbf{r})|, |\nabla n_\downarrow(\mathbf{r})|\big)\,d^3\mathbf{r}$$

By including density gradients, GGAs typically perform better for molecules.
:::

:::{dropdown} Meta-GGA
Meta-GGA functionals add ingredients such as the **kinetic energy density** $\tau$ (or the Laplacian of the density):

$$E_{xc}^\text{M-GGA} = \int e_{xc}\big(n_\uparrow, n_\downarrow, \nabla n_\uparrow, \nabla n_\downarrow, \nabla^2 n_\uparrow, \nabla^2 n_\downarrow, \tau_\uparrow, \tau_\downarrow\big)\,d^3\mathbf{r}$$

These extra variables can reduce certain systematic errors and improve thermochemistry and reaction energies.

LDA, GGA and meta-GGA functionals are often called **local** or **semi-local** functionals, because the energy at a given point depends only on properties of the density in its immediate vicinity.
:::

:::{dropdown} Hybrid functionals
Hybrid functionals mix a fraction of **exact exchange** from Hartree–Fock theory with a GGA or meta-GGA functional:

$$E_{xc}^\text{hybrid} = a\left(E_X^\text{exact} - E_X^\text{GGA}\right) + E_{xc}^\text{GGA}$$

Including exact exchange helps reduce self-interaction error and often improves molecular properties. **Double hybrid** functionals go further by adding a perturbation-theory correlation term, which raises the cost but often improves accuracy.
:::

:::{admonition} Self-interaction error
:class: warning
Self-interaction error is one of the most notorious problems in DFT. It arises because most approximate exchange–correlation functionals do not perfectly cancel the artificial Coulomb repulsion of an electron with **itself**. In exact theory, an electron should not interact with its own charge density, but many common functionals only partly remove this self-repulsion. This can cause systematic errors such as over-delocalization of electrons, underestimated reaction barriers, and poor descriptions of charge-transfer or stretched-bond systems.
:::
"""))

write(cells, "03_Density_Functional_Theory.ipynb", "Computational Methods, Part 2: Density Functional Theory")
