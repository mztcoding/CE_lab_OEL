# Hybrid and Classical Numerical Methods for Solving Engineering Problems
**Computational Engineering Lab — Open-Ended Laboratory (OEL) Report**
University of Engineering and Technology, Lahore — Department of Mechanical Engineering

---

## Student Information

| Field | Details |
|---|---|
| **Name** | Muhammad Zakariya Tariq |
| **Registration No.** | 2023-ME-63 |
| **Course** | Computational Engineering Lab |
| **Semester** | 6th Semester, Session 2023 |
| **Submitted To** | Sir Waqar Nasir |
| **Submission Date** | 20 April 2026 |

---

## Overview

This project implements and compares **six classical numerical root-finding methods** alongside **three purpose-built hybrid algorithms**, applied to three real-world mechanical engineering problems:

| # | Problem | Unknown | Key Equation |
|---|---|---|---|
| 1 | Johnson–Cook Plasticity Model | Plastic strain *ε* | Implicit flow stress equation |
| 2 | Colebrook–White Pipe Flow | Friction factor *f* | Implicit turbulent pipe equation |
| 3 | Cantilever Beam Natural Frequency | Eigenvalue *βL* | Transcendental frequency equation |

---

## Methods Implemented

### Classical Methods
- **Bisection** — guaranteed convergence, linear rate (order 1)
- **False Position (Regula Falsi)** — faster bracketing via linear interpolation
- **Fixed-Point Iteration** — contraction-mapping-based; problem-dependent
- **Newton–Raphson** — quadratic convergence (order 2); requires derivative
- **Secant** — superlinear convergence (order ≈ 1.618); derivative-free
- **Modified Secant** — single-point, perturbation-based derivative approximation

### Hybrid Methods (one per problem)
| Problem | Hybrid Strategy |
|---|---|
| JC Model | Bisection (3 steps) → Newton–Raphson |
| Colebrook | Fixed-Point Iteration (3 steps) → Newton–Raphson |
| Cantilever Beam | Bisection (5 steps) → Secant |

---

## Key Results

| Method | P1 Iterations | P2 Iterations | P3 Iterations |
|---|---|---|---|
| Bisection | ~37 | ~40 | ~38 |
| False Position | ~22 | ~28 | ~25 |
| Fixed-Point Iter. | 1 *(degenerate)* | ~8 | **Diverges** |
| Newton–Raphson | **5** | **5** | **6** |
| Secant | 7 | 7 | 8 |
| Modified Secant | 6 | 6 | 7 |
| Hybrid | 7 | 8 | 13 |

All converged methods reach near machine-precision error (~10⁻¹⁴ to 10⁻¹⁵) at tolerance εₛ = 10⁻⁸%.

**Computed Engineering Values:**
- Plastic strain: *ε** = 0.3423
- Friction factor: *f** = 0.02511
- Beam natural frequency: *ω₁* ≈ 128.9 rad/s (*f₁* ≈ 20.5 Hz)

---

## Repository Structure

```
OEL-NumericalMethods/
├── OEL_NumericalMethods.m      # Main MATLAB script — run this
├── README.md                   # This file
├── figures/                    # Pre-generated output plots (16 PNG files)
│   ├── P1_function.png
│   ├── P1_convergence.png
│   ├── P1_xhistory.png
│   ├── P1_abserror.png
│   ├── P2_function.png
│   ├── P2_convergence.png
│   ├── P2_xhistory.png
│   ├── P2_abserror.png
│   ├── P3_function.png
│   ├── P3_convergence.png
│   ├── P3_xhistory.png
│   ├── P3_abserror.png
│   ├── AllProblems_iterations.png
│   ├── AllProblems_finalerror.png
│   ├── AllProblems_efficiency.png
│   └── AllProblems_order.png
└── report/
    ├── oel_report.tex          # LaTeX report source
    └── references.bib          # BibTeX references
```

---

## How to Run

**Requirements:** MATLAB R2020a or later (no additional toolboxes needed)

```
1. Clone or download this repository
2. Open MATLAB and set the working directory to the repository root
3. Open OEL_NumericalMethods.m
4. Press F5 (or click Run)
```

All 16 figures will be generated and saved as PNG files in the current folder. Results tables are printed to the Command Window.

---

## Quick Method Selection Guide

Use this to decide which method to apply to a new problem:

```
Do you have a bracket [a, b] with a sign change?
├── YES → Do you need a derivative?
│         ├── YES → Newton–Raphson  (fastest)
│         └── NO  → False Position  (faster than Bisection)
│                   Bisection       (safest fallback)
└── NO  → Can you write x = g(x) with |g'| < 1?
          ├── YES → Fixed-Point Iteration  (can be very fast)
          └── NO  → Do you have f'(x)?
                    ├── YES → Newton–Raphson
                    └── NO  → Secant or Modified Secant
```

> **When in doubt — use the Hybrid approach:** bracket first to isolate the root, then refine with Newton–Raphson or Secant.

---

## Output Plots Explained

| Figure File | What It Shows |
|---|---|
| `P*_function.png` | Plot of f(x) with root marked — confirms the problem is well-posed |
| `P*_convergence.png` | Approximate relative error (%) vs. iteration — shows convergence speed |
| `P*_xhistory.png` | Root estimate vs. iteration — shows how each method homes in on the root |
| `P*_abserror.png` | Absolute error vs. iteration — confirms convergence order |
| `AllProblems_iterations.png` | Grouped bar chart of iteration counts across all methods and problems |
| `AllProblems_finalerror.png` | Final absolute error achieved by each method (log scale) |
| `AllProblems_efficiency.png` | Colour-coded efficiency map — brighter = faster + more accurate |
| `AllProblems_order.png` | Log-log error plot — slope of each line confirms convergence order |

---

## Common Issues & Fixes

| Symptom | Likely Cause | Fix |
|---|---|---|
| Fixed-Point diverges | `\|g'(x)\| > 1` near the root | Try a different rearrangement or switch to Secant |
| Newton–Raphson diverges | Poor initial guess or `f'(x) ≈ 0` | Run a few Bisection steps first (Hybrid approach) |
| False Position stagnates | One bracket endpoint stays fixed | Function is strongly concave/convex — switch to Bisection |
| Wrong root returned | Initial guess too far from target root | Plot f(x) first and narrow the bracket manually |
| No figures saved | Wrong working directory in MATLAB | Set working directory to repo root before running |

---

> *The methods implemented here form the computational backbone of modern mechanical engineering — from crash simulations to pipe networks to structural dynamics. Understanding when and why each one works is what separates a good engineer from a great one.*
