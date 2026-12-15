# Holin Kinetic Modeling

**Mechanistic modeling of membrane-protein activation and stochastic lysis timing**

This repository is intended to contain reusable Python code for exploring a simplified, two-state model of holin activation and the timing of cell lysis. It focuses on ordinary differential equations (ODEs), event-time survival analysis, parameter estimation, and numerical validation.

> **Sharing boundary:** This is a code-only, public-facing version of a research workflow. Experimental measurements, unpublished fitted parameters, laboratory results, and research data supplied by collaborators are **not included**. Any examples intended for public release must use synthetic or otherwise authorized data. Sharing the underlying code and model description should also be authorized by the relevant research collaborators before publication.

## Scientific model

The simplified model tracks two states:

- `M(t)`: membrane-associated holin monomers
- `A(t)`: an activated/assembled holin state

Their dynamics are represented by

\[
\frac{dM}{dt} = s - k_{\mathrm{off}}M - k_{\mathrm{ass}}M + k_{\mathrm{diss}}A,
\]

\[
\frac{dA}{dt} = k_{\mathrm{ass}}M - k_{\mathrm{diss}}A.
\]

Here, `s` is the effective input rate; `k_off` describes monomer loss from the modeled membrane pool; `k_ass` and `k_diss` describe forward and reverse transitions between states.

To connect the kinetic states with an event-time distribution, the model uses a time-dependent lysis hazard

\[
h(t) = k_{\mathrm{lys}} A(t),
\qquad
S(t) = \exp\left[-\int_0^t h(u)\,du\right],
\]

where `S(t)` is the probability of remaining unlysed at time `t`. The corresponding lysis-time density is `f(t) = h(t) S(t)`. Under appropriate tail behavior, the mean lysis time is `E[T] = ∫₀^∞ S(t) dt`.

**Interpretation:** This is a deliberately reduced, phenomenological model. The active state should not be interpreted as a specific experimentally verified oligomeric structure. The equations do not establish a unique molecular mechanism by themselves.

## Intended functionality

The code in this repository is intended to support:

- Numerical integration of the coupled ODE system using `scipy.integrate.solve_ivp`.
- Calculation of hazard, survival probability, and lysis-time distributions.
- Parameter estimation and calibration against **synthetic or authorized** observations.
- Sensitivity and identifiability analyses of model parameters.
- Reproducible plots and numerical tests.

## Repository layout

The following is a **suggested** layout; create or rename modules to match the actual implementation.

```text
holin-kinetic-modeling/
├── README.md
├── requirements.txt
├── .gitignore
├── src/
│   ├── holin_ode.py             # ODE right-hand side and numerical solution
│   ├── survival_model.py        # Hazard and survival calculations
│   └── parameter_estimation.py  # Calibration and optimization
├── examples/
│   └── synthetic_example.py     # Demonstration using generated data only
└── tests/
    └── test_model.py            # Numerical and behavioral checks
```

## Setup

Use Python 3.10 or later.

```bash
python -m venv .venv
```

Activate the virtual environment:

```bash
# macOS / Linux
source .venv/bin/activate

# Windows PowerShell
.venv\Scripts\Activate.ps1
```

Install the core dependencies:

```bash
python -m pip install -r requirements.txt
```

The repository's executable example and test commands should be added once those scripts have been reviewed and committed. The directory layout above is a proposal, not a claim that these files already exist.

## Reproducibility and numerical checks

Before reporting results, verify the following:

1. The computed state trajectories remain nonnegative for physically meaningful inputs and initial conditions.
2. The survival curve starts at one and is nonincreasing.
3. The lysis-time density is nonnegative and integrates to approximately one over a sufficiently long simulation window.
4. Mean lysis time computed from survival agrees with that computed from the event-time density when the numerical horizon captures the distribution's tail.
5. Parameter-estimation results are checked for sensitivity to initial guesses, bounds, and possible parameter non-identifiability.

## Data and research boundaries

**No experimental data are distributed here.** Do not commit laboratory spreadsheets, raw mutation measurements, collaborator-provided sequences or structural files, internal manuscripts, fitted experimental parameters, research notebooks containing real outputs, or private credentials.

A `.gitignore` file helps prevent accidental new additions, but it does **not** protect files already tracked or stored in Git history. Create a fresh repository with a fresh history, and review every committed file and displayed notebook output before connecting it to an external coding assistant. A collaborator's approval may still be necessary for releasing the code or mechanistic description.

## Status

Research-oriented codebase under active development. The repository is **not** a validated predictive model, and it should not be used to infer experimental outcomes without independent validation.

## License and attribution

No license is granted by this README. Add an open-source license only after verifying the ownership and redistribution rights for all included code. Attribute collaborators and source publications as appropriate and with their approval.
