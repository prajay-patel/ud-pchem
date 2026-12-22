# Physical Chemistry Interactive Notebook Series (Engel & Reid, 4th ed.)

Built for ChemCompute JupyterHub (JupyterLab + jupyterlab-myst). The rotational spectroscopy notebook (Q5) from this series now lives in [`CHE-3332/Topic-Notebooks/`](../CHE-3332/Topic-Notebooks/), and CHE 3332 homework notebook [01](../CHE-3332/Homework-Notebooks/01_Kinetics_Rate_Laws.ipynb) replaces the kinetics notebook (T4). Each topic has its own folder containing `Student.ipynb`. The instructor keys (completed code and model responses) are kept out of this public repository.

| # | Notebook | Engel & Reid 4th ed. | Built from |
|---|---|---|---|
| T1 | Ideal and Real Gases | Thermo Ch. 1, 7 | Gas_Laws (Student Version) |
| T1b | State Functions and the Critical Point | Thermo Ch. 3, 7 | former Part 5 of T1 (HW 1 #5–7) |
| T2 | Work and Expansion | Thermo Ch. 2 | former Part 4 of T2 (HW 1 #1–4) |
| T2b | Adiabats and the Carnot Cycle | Thermo Ch. 2, 5 | Adiabatic – Gas Laws |
| T3 | Kinetic Theory of Gases: Maxwell–Boltzmann | Thermo Ch. 16 (13) | Kinetic_Theory_Gases |
| Q1 | Waves, Photons and Matter Waves | Quantum Ch. 1–2 | Wavefunctions |
| Q2 | Particle in a Box (1D, 2D, 3D) | Quantum Ch. 4–5 | Particle_In_a_Box_Interactive + PIB_3D_HW |
| Q2b | Particle in a Box: Probabilities and Expectation Values | Quantum Ch. 4–6 | former Part 4 of Q2 |
| Q3 | Quantum Harmonic Oscillator | Quantum Ch. 7 | Quantum_Harmonic_Oscillator |
| Q4 | Particles on Rings and Rigid Rotors | Quantum Ch. 7 | Spherical_Harmonics |
| Q4b | Spherical Harmonics and Real Orbitals | Quantum Ch. 7 | former second half of Q4 |
| Q6 | The Hydrogen Atom: Orbitals and Nodes | Quantum Ch. 9 | Radial_Wave_Functions + Spherical_Harmonics |
| Q6b | Penetration and the Hydrogen Spectrum | Quantum Ch. 9–11 | former second half of Q6 |
| Q7 | Variational Method: H Atom → H₂ | Quantum Ch. 10, 12 | variational |
| Q8 | Molecular Orbitals of Diatomic Molecules (Psi4) | Quantum Ch. 12 (15) | MO_Plots |
| Q8b | Secular Equations and Molecular Shape | Quantum Ch. 12 | former Part 4 of Q8 (HW 7 #1–3) |
| S1 | The Boltzmann Distribution and Partition Functions | Thermo Ch. 13–14 | new (no earlier notebook) |
| S1b | Heat Capacity and Entropy from Partition Functions | Thermo Ch. 14–15 | former second half of S1 |

## How they fit with the homework

Each notebook takes about 30 to 60 minutes. The exercises use different numbers or systems from the homework, so they don't give the answers away. Lines marked *Homework check* say how to use the finished code to test a hand answer.

| Notebook | Goes with |
|---|---|
| T1b State Functions | HW 1 #5–7 |
| T2 Work and Expansion | HW 1 #1–4 |
| Q1 Waves, Photons and Matter Waves | HW 5 #1, 2 |
| Q2 Particle in a Box, Q2b Probabilities and Expectation Values | HW 5 #4, 6, 8 |
| Q4 Rings and Rotors | HW 5 #7 |
| Q4b Spherical Harmonics | HW 6 #2, 3 |
| Q6 Hydrogen Atom | HW 6 #1, 2, 6 |
| Q6b Penetration and Spectrum | HW 6 #4, 6 |
| Q8 MO Diagrams | HW 7 #4 |
| Q8b Secular Equations | HW 7 #1–3 |

T1, T2b, T3, S1, S1b, Q3 and Q7 cover textbook topics without a matching problem in the homework sets used here. HW 5 #3 and 5, HW 6 #5 and HW 7 #5 have no notebook.

## Graded quizzes

Every CHE 3331 notebook (and CHE 3332 notebooks 01 to 09b and Q5) ends with a **Graded Quiz** made with [JupyterQuiz](https://github.com/jmshea/jupyterquiz): multiple-choice and numerical questions, 2 points in total. The Import Packages cell installs JupyterQuiz. The quiz records answers without saying whether they are right, and the public files don't contain the answers. Students copy the answer string into the "Replace Me" cell below the quiz, save, and submit the notebook. Numbers are accepted within 2%.

## Course scripts (`scripts/`) and the GitHub repository

The interactive plots, self-checks and helper functions are no longer in the notebooks. Each notebook has a **Load Course Scripts** cell that downloads two files from the course GitHub repository (if they aren't already in the folder) and runs them with `%run`:

- `pchem_common.py`: plot style, `plot_note()`, the `interact()` fallback, and the self-check functions.
- one script per notebook (for example `q6_hydrogen_atom.py`): that notebook's `explore_...()` and `check_...()` functions.

Students see one line per interactive cell (`explore_series()`) and one line at the end of each exercise (`check_2_1()`).

**Setup:** the loader cells already point at this repository,
`https://raw.githubusercontent.com/prajay-patel/ud-pchem/main/CHE-3331/scripts/`, so the scripts download automatically once this folder is on the `main` branch. If ChemCompute JupyterHub can't reach raw.githubusercontent.com, upload the `scripts/` files into the same folder as the notebook instead. The loader skips the download when a file is already there. The scripts contain no solutions, so they are safe to publish.

## How the self-checks work

A check prints [OK], [Not yet] with a hint, or [To do]. It never prints the expected value, so students can't copy an answer from it. The checks test functions on several inputs, compare table columns and single numbers, and look for the parts of a plot (curves, axis labels, legend).

The scripts are readable Python, so a determined student could still find a reference value. The checks guide students rather than secure the answers. The points come from the written responses and the graded quiz.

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
