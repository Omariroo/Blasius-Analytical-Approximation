# Analytical and Numerical Investigation of the Blasius Boundary Layer via Riccati-Type Transformation

## Overview

This project presents an analytical framework for the Blasius boundary layer equation using a Riccati-type transformation combined with a nonlinear exponential similarity structure. The formulation is validated against a high-accuracy numerical solution of the classical Blasius equation.

The results demonstrate strong agreement between the proposed model and the classical boundary layer solution, with a root-mean-square error (RMSE) on the order of 1.3*10⁻⁶.

---
\section*{Structure of the Paper}

This paper is organized as follows:

The \textbf{Abstract} summarizes the main objective and key findings of the proposed analytical framework.

The \textbf{Introduction} presents the background of boundary layer theory and the motivation for developing alternative similarity-based formulations of the Blasius equation.

The \textbf{Governing Equations} section introduces the classical Blasius boundary layer equation and its boundary conditions.

The section on \textbf{Consistency between Newtonian wall shear stress and von Kármán's integral formulation under Blasius similarity} establishes the theoretical connection between local and integral boundary layer descriptions.

The \textbf{Derivation of the Quadratic--Exponential Similarity Closure} presents the main analytical development of the proposed framework.

The section on \textbf{Generalized Relation between Blasius and von Kármán's Formulation} extends the theoretical interpretation of the derived structure.

The \textbf{Numerical Validation and Computational Procedure} describes the numerical implementation and solution methodology.

The \textbf{Numerical Validation} section presents comparisons between the proposed formulation and the classical Blasius solution, including error analysis.

The \textbf{Nomenclature} defines all variables and symbols used throughout the formulation.

Finally, the \textbf{Conclusion} summarizes the main findings and implications of the proposed framework, and the \textbf{References} section lists the relevant literature.
---

## Governing Equation

The classical Blasius equation is given by:

f''' + 0.5 f f'' = 0

The proposed formulation introduces a transformation:

f'' = (1 - f') K'

leading to a Riccati-type structure in K'.

---

## Methodology

The approach consists of:

- Derivation of a nonlinear similarity transformation
- Reformulation of the boundary layer equations into a Riccati-type structure
- Construction of an analytical closure using exponential mapping
- Numerical validation using a high-precision solver

---

## Results

The model is validated using:

- Direct comparison with numerical Blasius solution
- Verification of governing equation residuals
- Computation of RMSE across the full domain

### Key Results:

- Blasius velocity profile reconstruction
- Residual of governing equation ≈ numerical tolerance
- RMSE ≈ 1.3*10⁻⁶

---

## Figures

### 1. Blasius Velocity Profile
(Screenshot included)

### 2. Governing Equation Residual
(Screenshot included)

### 3. RMSE Error Plot
(Screenshot included)

---

## Files

- solver.py → numerical + analytical implementation
- paper/Blasius_Riccati_Full_Paper.pdf → full derivation (34 pages)
- results/ → figures and validation plots

---

## How to Run

```bash
pip install -r requirements.txt
python solver.py