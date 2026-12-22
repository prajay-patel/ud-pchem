# Homework Companion Notebooks (CHE 3332)

Interactive Python notebooks that go with the Physical Chemistry II homework sets. Each one mixes short background, sliders to explore a model, ✏️ exercises with instant self-checks ([OK] / [Not yet] / [To do]), and ❓ questions with a 📝 response box.

| # | Notebook | Homework | Topics |
|---|---|---|---|
| 01 | [Rate laws](01_Kinetics_Rate_Laws.ipynb) | HW 3, Problem 2 | integrated rate laws, half-life vs. lifetime, order from linear fits, graded quiz |
| 02 | [Numerical kinetics](02_Numerical_Kinetics.ipynb) | HW 3, Problem 1 | Euler's method, `solve_ivp`, B → J → K exact vs. steady state, graded quiz |
| 02b | [Rate laws and temperature](02b_Rate_Laws_and_Temperature.ipynb) | HW 3, Problems 3, 4 | initial rates, Arrhenius plot, optional Eyring plot, graded quiz |
| 03 | [Reaction mechanisms](03_Kinetics_Mechanisms.ipynb) | HW 4, Problems 6, 9 | mechanism simulator, steady state vs. pre-equilibrium, designing a mechanism, graded quiz |
| 03b | [Chain reactions and enzymes](03b_Chain_Reactions_and_Enzymes.ipynb) | HW 4, Problems 7, 8 | order from log-log plots, radical chain reaction, Michaelis–Menten fitting, graded quiz |
| 03c | [Reactions one molecule at a time](03c_Molecule_by_Molecule.ipynb) | HW 4, Problem 7 (optional: Problem 9) | kinetic Monte Carlo (Gillespie algorithm), radical chain step by step, chain length, comparison with rate equations, graded quiz |
| 04 | [Chemical potential and phase diagrams](04_Phase_Equilibria.ipynb) | HW 4 (phase diagrams), Problems 1–4, 7 | μ vs. T, finding the stable phase, Δμ from T and P, building a phase diagram, graded quiz |
| 04b | [Vapor pressure](04b_Vapor_Pressure.ipynb) | HW 4 (phase diagrams), Problems 5, 6, 8 | boiling points and pressure, Clausius–Clapeyron fit with 95% confidence interval, graded quiz |
| 05 | [Ideal solutions and azeotropes](05_Solutions.ipynb) | HW 5, Problems 2, 3, 5, 6 | Raoult's law, pressure-composition diagram, lever rule, distillation and azeotropes, graded quiz |
| 05b | [Real solutions: activities](05b_Activities.ipynb) | HW 5, Problems 1, 4, 7 | deviations from Raoult's law, activity coefficients on two bases, colligative properties, optional partial molar volumes, graded quiz |
| 06 | [Mixing and miscibility gaps](06_Solutions_to_Materials.ipynb) | HW 5 extension | regular-solution model, miscibility gap, simulation of a solid un-mixing, graded quiz |
| 06b | [Eutectics](06b_Eutectics.ipynb) | HW 5 extension | Bi–Cd phase diagram, eutectic point, cooling curves, graded quiz |
| 07 | [Molecular symmetry](07_Molecular_Symmetry.ipynb) | HW 6, Problems 1–3 | operations as matrices, finding a rotation axis with a plot, point groups, polarity, graded quiz |
| 08 | [Group theory for vibrations](08_Group_Theory_Vibrations.ipynb) | HW 7, Problem 7 | character tables, Γ₃N, reduction formula, IR and Raman activity, graded quiz |
| 09 | [Vibrational spectroscopy](09_Spectroscopy.ipynb) | HW 7, Problems 3–5 | force constants and bond order, isotopes, Morse oscillator, HCl band, graded quiz |
| 09b | [Line shapes and perturbation theory](09b_Line_Shapes.ipynb) | HW 6, Problems 4, 5 | Gaussian and Lorentzian lines, Doppler and lifetime widths, testing first-order perturbation theory, graded quiz |
| 11 | [Perturbation theory and MP2](11_Perturbation_Theory_and_MP2.ipynb) | HW 6, Problem 5 | modified harmonic oscillators, first- and second-order corrections against exact energies, MP2 for H₂ with Psi4, graded quiz |

Exercises use practice molecules and data sets that parallel the homework, so students can check their method here and then apply it to the assigned problems.

## Notebook format
| 10 | [Rotational spectra from structures](10_Rotational_Spectra_from_Structures.ipynb) | HW 6, Problem 6; HW 7, Problems 1, 2, 6, 8 | ASE structures, moments of inertia, unit conversion, absorption and Raman line spectra, bond lengths from isotopologues, graded quiz |

Exercises use practice molecules and data sets that parallel the homework, so students can check their method here and then apply it to the assigned problems.

## Model notebooks: 01 to 10

All of these notebooks use the same format. Each one takes 30–60 minutes and has a working plot cell to read, a function, a pandas step, a plot that students write and label, and a short [JupyterQuiz](https://github.com/jmshea/jupyterquiz) section that is graded. Their sliders and self-checks are in [`scripts/`](scripts/), and a loader cell downloads them. The quiz records answers without saying whether they are right; students copy the answer string into the "Replace Me" cell, save, and submit the notebook.

## Running the notebooks

Open a notebook in JupyterLab (or Google Colab) and run the cells from the top with **Shift + Enter**. The packages used are `numpy`, `scipy`, `pandas`, `matplotlib` and `ipywidgets`. Notebooks 07, 08 and 10 also use the Atomic Simulation Environment, which their Import Packages cell installs. If that fails, run:

```
%pip install ase
```

Part 3 of Notebook 11 needs Psi4, which is available on ChemCompute JupyterHub.

The boxed text (hints, exercises, questions) uses MyST admonition syntax, which renders in JupyterLab with the `jupyterlab-myst` extension and on Jupyter Book sites.
