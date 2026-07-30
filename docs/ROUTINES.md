# Routine map

## High-level call path

```text
ELMT24
├── INP24          element and micromorphic input
├── SHAP24         interpolation and quadrature
├── GEOM24         strain-displacement operators
├── DEFG24         deformation-gradient update
├── MODL24
│   └── FBMATN     nonlinear material dispatcher
│       └── FBSET  Set-Hill strain material framework
│           └── FBKINAD
│               ├── FBKINAD_COM
│               ├── FBKINAD_STRE
│               ├── FBKINAD_ITE
│               ├── FBKINAD_RES
│               └── history, tensor, and output helpers
├── MICRO24        micromorphic force and tangent terms
├── PLOA24         element residual
├── SMAT24         element stiffness
└── COND24         enhanced-mode condensation
```

This diagram summarizes the intended model path. `FBMATN` and `FBSET` also
contain dispatch branches for many other models from the larger host codebase.
Those additional models are not part of this repository.

## `elmt24.f`

`ELMT24` is a geometrically nonlinear three-dimensional brick element with a
micromorphic scalar field. Its header documents:

- standard eight-node `Q1` and enhanced `Q1/E4` variants;
- Lagrangian and Eulerian formulation switches;
- numerical integration controls;
- mechanical and micromorphic degrees of freedom; and
- element residual, tangent, output, and condensation operations.

The file contains the element driver and its principal element-level helper
routines, including `MODL24`, `SHAP24`, `GEOM24`, `DEFG24`, `PLOA24`,
`SMAT24`, `COND24`, `INP24`, `SPLIT24`, and `MICRO24`.

## `fbkinad.f`

`FBKINAD` is the material routine for the coupled viscoplastic-damage model.
The source includes:

- parsing of 37 material parameters;
- initialization and update of history variables;
- stress invariants and tension-compression weighting;
- deviatoric and volumetric damage degradation functions;
- Arrhenius-type plastic and damage multipliers;
- a coupled local residual for viscoplasticity and damage;
- active-set and Newton solution utilities;
- consistent tangent contributions; and
- FEAP plot-variable registration.

The main numerical routines are `FBKINAD_COM`, `FBKINAD_STRE`,
`FBKINAD_ITE`, and `FBKINAD_RES`.

## `fbset.f`

`FBSET` supplies the Set-Hill strain framework used to express the finite
strain material response in a spectral tensor basis. It performs the
eigenvalue/eigenprojector operations, tensor-basis transformations, and
material dispatch. The gradient-damage model is selected in the branch that
calls `FBKINAD`.

## `fbmatn.f`

`FBMATN` is a host-level dispatcher for geometrically nonlinear material
models. It connects the element routine to `FBSET` and many other material
models from the original FEAP environment. Most of those other models are
external dependencies and are not included here.

## State and coupling quantities

The code exchanges:

- stress and material tangent arrays;
- current and previous deformation measures;
- local material history arrays;
- micromorphic force terms;
- mechanical-to-micromorphic and micromorphic-to-mechanical tangent blocks;
- time increment, temperature, and energy outputs; and
- plot variables such as equivalent plastic strain and damage.

Array dimensions and Voigt ordering follow the conventions of the host FEAP
implementation. They should not be changed without checking every caller.
