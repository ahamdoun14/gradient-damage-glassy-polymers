# Gradient-Damage Model for Amorphous Glassy Polymers

FEAP/Fortran research implementation accompanying:

> A. Hamdoun, R. Mahnken, and R. Ostwald, “A gradient-damage model for
> amorphous glassy polymers: Consistent formulation of viscoplasticity and
> damage evolution in a micromorphic framework,” *European Journal of
> Mechanics / A Solids*, vol. 119, article 106137, 2026.
> <https://doi.org/10.1016/j.euromechsol.2026.106137>

## Overview

The implementation couples:

- finite-strain viscoplasticity for amorphous glassy polymers;
- time-dependent damage evolution using Arrhenius-type multipliers;
- separate volumetric and deviatoric degradation;
- tension-compression asymmetry through stress-mode weighting;
- micromorphic gradient regularization with an internal length scale;
- a coupled local Newton iteration and consistent algorithmic tangents; and
- a three-dimensional micromorphic brick element for FEAP.

The formulation is intended to reduce pathological mesh sensitivity during
damage localization while retaining a thermodynamically consistent treatment
of viscoplasticity and damage.

## Repository contents

| Path | Purpose |
| --- | --- |
| `src/feap/elmt24.f` | Geometrically nonlinear 3D brick element with micromorphic degrees of freedom |
| `src/feap/fbkinad.f` | Glassy-polymer viscoplastic-damage driver, local update, residuals, Jacobians, history variables, and output variables |
| `src/feap/fbset.f` | Set-Hill strain framework and dispatch to the glassy-polymer material routine |
| `src/feap/fbmatn.f` | Geometrically nonlinear material-model dispatcher used by the element |
| `docs/ROUTINES.md` | Code architecture and call relationships |
| `docs/BUILDING.md` | FEAP integration requirements and current limitations |
| `references/hamdoun2026.bib` | BibTeX citation for the associated article |

## Important: source snapshot, not a standalone program

These files are an extension to an existing FEAP codebase. They do not form a
complete, independently compilable solver. In particular, the source uses
FEAP include files and framework routines that are not distributed here.
Compilation therefore requires access to the compatible host FEAP
installation and any local extensions on which these routines depend.

The uploaded project snapshot also does not contain the meshes, FEAP input
decks, experimental data, or post-processing scripts used for the published
examples. Consequently, the figures in the article cannot yet be reproduced
from this repository alone.

See [docs/BUILDING.md](docs/BUILDING.md) before attempting integration.

## Model and algorithm

At each material point, the constitutive update advances the viscoplastic and
damage state using backward Euler time integration. The coupled nonlinear
local problem is solved by Newton iteration. At the finite-element level,
displacement and micromorphic damage fields are solved through the linearized
momentum and micromorphic balance equations.

The main numerical flow is:

1. `ELMT24` evaluates element kinematics, residuals, and tangent blocks.
2. `MODL24` calls the nonlinear material interface `FBMATN`.
3. `FBMATN` selects the Set-Hill material framework `FBSET`.
4. `FBSET` dispatches to `FBKINAD` for the gradient-damage glassy-polymer
   model.
5. `FBKINAD` updates the local variables, stress, coupling terms, and
   algorithmic tangent.
6. `MICRO24` supplies the micromorphic residual and stiffness contributions.

The exact model-selection values and input layout must match the host FEAP
version. Refer to the comments in `INP24`, `FBSET_IN`, and `FBKINAD_IN`.

## Getting started

1. Use a compatible FEAP source tree and fixed-form Fortran compiler.
2. Copy or link the files in `src/feap/` into the corresponding local FEAP
   source directories.
3. Verify that all include files and external routines listed in
   [docs/BUILDING.md](docs/BUILDING.md) are available.
4. Register `ELMT24` and the material dispatch path according to the local
   FEAP user-element/material conventions.
5. Compile with the same fixed-form and legacy-language options used by the
   host FEAP build.
6. Validate first against a single-element homogeneous test before running a
   structural localization example.

## Verification status

- The four supplied source files are preserved without substantive edits.
- File hashes are recorded in `SOURCE_MANIFEST.sha256`.
- Repository structure and documentation have been added.
- No compilation or numerical regression test is currently possible from the
  supplied subset because host-framework dependencies and example inputs are
  missing.

## Citation

If this implementation contributes to your work, cite the associated article.
Citation metadata is available in [`CITATION.cff`](CITATION.cff) and
[`references/hamdoun2026.bib`](references/hamdoun2026.bib).

## License and article PDF

No open-source license is granted by this repository snapshot. See
[`NOTICE.md`](NOTICE.md).

The publisher-formatted PDF is intentionally not committed. Use the DOI above
to access the article. Add a manuscript or publisher PDF only after confirming
the applicable redistribution terms.
