# Homework Companion Notebooks (CHE 3132/3332)

Interactive Python notebooks that go with the Physical Chemistry II homework sets. Each one mixes short background, sliders to explore a model, ✏️ exercises with instant self-checks (✅ / ❌ / ⏳), and ❓ questions with a 📝 response box.

| # | Notebook | Homework | Topics |
|---|---|---|---|
| 01 | [Kinetics: rate laws](01_Kinetics_Rate_Laws.ipynb) | HW 3, Problem 2 | integrated rate laws, half-life vs. lifetime, order from linearized plots |
| 02 | [Numerical kinetics](02_Numerical_Kinetics.ipynb) | HW 3, Problems 1, 3, 4 | Euler's method, `solve_ivp`, B → J → K exact vs. steady state, initial rates, Arrhenius and Eyring plots |
| 03 | [Reaction mechanisms](03_Kinetics_Mechanisms.ipynb) | HW 4 kinetics, Problems 5–9 | text-based mechanism simulator, SSA vs. pre-equilibrium, Michaelis–Menten fitting, chain reactions, measuring orders from virtual experiments |
| 04 | [Phase equilibria](04_Phase_Equilibria.ipynb) | HW 4 (phase diagrams) | μ vs. T, Δμ from T and P, Clapeyron phase diagram builder, Clausius–Clapeyron fit with 95% CI |
| 05 | [Solutions](05_Solutions.ipynb) | HW 5 | Raoult's law and lever rule, T–x diagrams and azeotropes (Margules model, distillation plates), activities on Raoult and Henry bases, partial molar volumes, colligative properties |
| 06 | [From solutions to materials](06_Solutions_to_Materials.ipynb) | HW 5 extension | regular-solution model, miscibility gap (binodal/spinodal), Cahn–Hilliard spinodal decomposition, eutectic phase diagram and cooling curves |
| 07 | [Molecular symmetry in 3D](07_Molecular_Symmetry.ipynb) | HW 6, Problems 1–3 | ASE molecules and 3D viewer, symmetry operations as matrices, automatic point-group assignment, symmetry and polarity |
| 08 | [Group theory for vibrations](08_Group_Theory_Vibrations.ipynb) | HW 7, Problem 7 | character tables, Γ₃N from unmoved atoms, reduction formula, IR/Raman activity, projected displacement patterns |
| 09 | [Spectroscopy](09_Spectroscopy.ipynb) | HW 6, Problems 4–6; HW 7 | rotational constants and spectra, fitting B and D, isotopologue bond lengths, force constants, Morse oscillator, P/R branches, rotational Raman and nuclear spin statistics, line shapes, perturbation theory check |

Exercises use practice molecules and data sets that parallel the homework, so students can check their method here and then apply it to the assigned problems.

## Running the notebooks

Open a notebook in JupyterLab (or Google Colab) and run the cells from the top with **Shift + Enter**. The packages used are `numpy`, `scipy`, `pandas`, `matplotlib` and `ipywidgets`. Notebooks 07 and 08 also need the Atomic Simulation Environment:

```
%pip install ase
```

The boxed text (hints, exercises, questions) uses MyST admonition syntax, which renders in JupyterLab with the `jupyterlab-myst` extension and on Jupyter Book sites.
