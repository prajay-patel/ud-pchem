# Physical Chemistry Interactive Notebook Series (Engel & Reid, 4th ed.)

Built for ChemCompute JupyterHub (JupyterLab + jupyterlab-myst). The kinetics (T4) and rotational spectroscopy (Q5) notebooks from this series now live in [`CHE-3332/Topic-Notebooks/`](../CHE-3332/Topic-Notebooks/). Each topic has its own folder containing `Student.ipynb`. The instructor keys (completed code and model responses) are kept out of this public repository.

| # | Notebook | Engel & Reid 4th ed. | Built from |
|---|---|---|---|
| T1 | Ideal and Real Gases | Thermo Ch. 1, 7 | Gas_Laws (Student Version) |
| T1b | State Functions and the Critical Point | Thermo Ch. 3, 7 | former Part 5 of T1 (HW 1 #5–7) |
| T2 | Work and Expansion | Thermo Ch. 2 | former Part 4 of T2 (HW 1 #1–4) |
| T2b | Adiabats and the Carnot Cycle | Thermo Ch. 2, 5 | Adiabatic – Gas Laws |
| T3 | Kinetic Theory of Gases: Maxwell–Boltzmann | Thermo Ch. 16 (13) | Kinetic_Theory_Gases |
| Q1 | Waves, Standing Waves, and Matter Waves | Quantum Ch. 1–2 | Wavefunctions |
| Q2 | Particle in a Box (1D, 2D, 3D) | Quantum Ch. 4–5 | Particle_In_a_Box_Interactive + PIB_3D_HW |
| Q2b | Particle in a Box: Probabilities and Expectation Values | Quantum Ch. 4–6 | former Part 4 of Q2 |
| Q3 | Quantum Harmonic Oscillator | Quantum Ch. 7 | Quantum_Harmonic_Oscillator |
| Q4 | Rigid Rotor and Spherical Harmonics | Quantum Ch. 7 | Spherical_Harmonics |
| Q6 | Hydrogen Atom: Radial Functions and Orbitals | Quantum Ch. 9 | Radial_Wave_Functions + Spherical_Harmonics |
| Q7 | Variational Method: H Atom → H₂ | Quantum Ch. 10, 12 | variational |
| Q8 | MO Diagrams of Diatomics (Psi4) | Quantum Ch. 12 (15) | MO_Plots |
| S1 | The Boltzmann Distribution and Partition Functions | Thermo Ch. 13–14 | new (no earlier notebook) |
| S1b | Heat Capacity and Entropy from Partition Functions | Thermo Ch. 14–15 | former second half of S1 |

## Homework notebook problems

These notebooks have problems built on the CHE 3331 homework sets. The point total for each part counts its 💻 Your turn code (graded on completion and on passing self-checks) plus its ❓ written questions (the point values are shown in each question title).

| Notebook | New part | HW problems used | Points |
|---|---|---|---|
| T1b State Functions | The whole notebook | HW 1 #5 (students check their derivatives with a numerical one), #6 (partial derivatives of the van der Waals pressure), #7 (a numerical search for the critical point of CO₂, to compare with the formulas derived on paper) | 6 (4 written, 2 graded quiz) |
| T2 Work and Expansion | The whole notebook | HW 1 #1–4: constant-pressure, staged and reversible work on a pressure-volume diagram, with different numbers from the homework | 6 (4 written, 2 graded quiz) |
| Q2b Probabilities and Expectation Values | The whole notebook (split from Q2 so that each one fits in 30–60 minutes) | Parallel practice for HW 5 #8 (shaded probability), #6 (⟨x²⟩, ⟨p²⟩) and #4 (superposition). Students can check their own homework answers with the functions they write. | 6 (4 written, 2 graded quiz) |
| Q4 Rigid Rotor | Part 3: homework notebook problems | HW 5 #7 (benzene as a particle on a ring: term diagram and λ), HW 6 #3 (real d orbitals from Y₂^±2) | 4 |
| Q6 Hydrogen Atom | Part 4: radial functions, penetration and spectra | HW 6 #6 (4s–4f R and r²R² plots; penetration measured as cumulative probability), #2 (node table in pandas), #1 (2pₓ r_mp, ⟨r⟩, ⟨r²⟩), #4 (series explorer and a linear fit to find the series limit and IE) | 7 |
| Q8 MO Diagrams | Part 4: secular determinants, Walsh diagrams and symmetry | HW 7 #3 (HF secular equations with `scipy.linalg.eigh(H, S)`, plus an explorer for H_HF, S and ΔE), #2 (H₃⁺ vs. H₃⁻ Walsh diagram from a Hückel model), #1 (BeH₂ overlap explorer and table). Part 3 Your turn 3 already covers the CO diagram in #4. | 7 |

Not adapted: HW 6 #5 (term symbols) and HW 7 #5 (study sheets).

## Graded quizzes

T1 to T3, S1, S1b, Q2 and Q2b (and CHE 3332 notebooks 01 to 09b) end with a **Graded Quiz** made with [JupyterQuiz](https://github.com/jmshea/jupyterquiz): multiple-choice and numerical questions, 2 points in total. The Import Packages cell installs JupyterQuiz. The quiz records answers without saying whether they are right, and the public files don't contain the answers. Students copy the answer string into the "Replace Me" cell below the quiz, save, and submit the notebook. Numbers are accepted within 2%.

## Course scripts (`scripts/`) and the GitHub repository

The interactive plots, self-checks and helper functions are no longer in the notebooks. Each notebook has a **Load Course Scripts** cell that downloads two files from the course GitHub repository (if they aren't already in the folder) and runs them with `%run`:

- `pchem_common.py`: plot style, `plot_note()`, the `interact()` fallback, and the self-check functions.
- one script per notebook (for example `q6_hydrogen_atom.py`): that notebook's `explore_...()` and `check_...()` functions.

Students see one line per interactive cell (`explore_series()`) and one line at the end of each exercise (`check_4_5()`).

**Setup:** the loader cells already point at this repository,
`https://raw.githubusercontent.com/prajay-patel/ud-pchem/main/CHE-3331/scripts/`, so the scripts download automatically once this folder is on the `main` branch. If ChemCompute JupyterHub can't reach raw.githubusercontent.com, upload the `scripts/` files into the same folder as the notebook instead. The loader skips the download when a file is already there. The scripts contain no solutions, so they are safe to publish.

## How the self-checks work now

The checks no longer print expected values, so students can't copy an answer from a [Not yet] message. There are three kinds:
- **Consistency checks** (`check_consistency`): compare the student's *hand* answer from the paper homework with the student's *own* code result. Both have to agree, and neither is revealed.
- **Property checks** (`check_property`, `check_derivative`, `check_function`): test whether the student's result behaves correctly (normalization, a finite-difference derivative, matching a hidden reference function at test points, a straight-line fit with slope R_H, and so on).
- **Hidden-value checks** (`check_value`, `check_hidden`): print only [OK] or [Not yet]. The reference values are in the script, not the notebook.

The scripts are readable Python, so a determined student could still find a reference value. The checks guide students rather than secure the answers; the points come from the written responses and the hand work.

**S1** covers the Boltzmann distribution (two levels, HCl rotations, the most probable configuration) and partition functions. **S1b** uses them for C_V and C_P, compared with NIST-JANAF data for N₂ and Cl₂, and for the Sackur–Tetrode entropy of the noble gases. S1b also downloads the S1 script.

**Requirements:** numpy, scipy, matplotlib, pandas, ipywidgets. Q8 also needs psi4, which is available on ChemCompute JupyterHub. The spherical-harmonic code works with both old (`sph_harm`) and new (`sph_harm_y`) SciPy.

**Formatting** follows the department's PChem lab notebooks:
- an Overview listing Science Questions and Programming Objectives;
- a {hint} Background block;
- Import Packages and Load Course Scripts cells;
- Part / section numbering;
- ✏️ Exercise, 🐍 Note, and ❓ Question / 📝 Student Response boxes;
- Key Points at the end.

Plots have no titles. Information goes in text boxes inside the plot window (`plot_note()`), and all labels use mathtext for subscripts and superscripts.

**Each notebook contains:**
- 🎛️ **Explore** cells: ipywidgets sliders and dropdowns. Without ipywidgets, each plot is drawn once with default values.
- 💻 **Your turn** cells: students replace `...` with their own code. Self-check cells print [OK] (correct), [Not yet] (with a hint) or [To do] (not started). Plots that depend on a student's code wait until that code works, so "Run All" never crashes.
- ✍️ **Answer boxes** in MyST admonitions. ⭐ marks optional *Going further* questions for stronger or upper-level students.

**Testing:** every notebook was run top to bottom in both versions, with the scripts loaded, using Psi4 1.11 and SciPy 1.17. In the instructor keys every check passes, and the unedited student versions run without errors (every check shows [To do]).
