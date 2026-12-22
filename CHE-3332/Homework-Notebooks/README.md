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
| 07 | [Molecular symmetry in 3D](07_Molecular_Symmetry.ipynb) | HW 6, Problems 1–3 | ASE molecules and 3D viewer, symmetry operations as matrices, automatic point-group assignment, symmetry and polarity |
| 08 | [Group theory for vibrations](08_Group_Theory_Vibrations.ipynb) | HW 7, Problem 7 | character tables, Γ₃N from unmoved atoms, reduction formula, IR/Raman activity, projected displacement patterns |
| 09 | [Spectroscopy](09_Spectroscopy.ipynb) | HW 6, Problems 4–6; HW 7 | rotational constants and spectra, fitting B and D, isotopologue bond lengths, force constants, Morse oscillator, P/R branches, rotational Raman and nuclear spin statistics, line shapes, perturbation theory check |

Exercises use practice molecules and data sets that parallel the homework, so students can check their method here and then apply it to the assigned problems.

## Model notebooks: 01 to 06b

These twelve notebooks use the format planned for the rest of the series. Each one takes 30–60 minutes and has a working plot cell to read, a function, a pandas step, a plot that students write and label, and a short [JupyterQuiz](https://github.com/jmshea/jupyterquiz) section that is graded. Their sliders and self-checks are in [`scripts/`](scripts/), and a loader cell downloads them. The quiz records answers without saying whether they are right; students copy the answer string into the "Replace Me" cell, save, and submit the notebook.

## Running the notebooks

Open a notebook in JupyterLab (or Google Colab) and run the cells from the top with **Shift + Enter**. The packages used are `numpy`, `scipy`, `pandas`, `matplotlib` and `ipywidgets`. Notebooks 07 and 08 also need the Atomic Simulation Environment:

```
%pip install ase
```

The boxed text (hints, exercises, questions) uses MyST admonition syntax, which renders in JupyterLab with the `jupyterlab-myst` extension and on Jupyter Book sites.
