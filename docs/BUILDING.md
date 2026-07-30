# FEAP integration and build notes

## Current status

The repository contains four supplied fixed-form Fortran source files. It is
not a complete FEAP distribution, and no standalone executable or library can
be built from these files alone.

## Required include files

The element and material interfaces reference at least the following FEAP
include files:

- `bdata.inc`
- `h.inc`
- `hdata.inc`
- `iofile.inc`
- `plotf`
- `prlod.inc`

These files must come from the compatible host FEAP source tree.

## External routines

The dispatch files reference many routines from the larger host codebase.
Examples include:

- FEAP utilities for quadrature, zeroing, tensor operations, and matrix
  inversion;
- host element/material interfaces;
- push-forward and pull-back tensor transformations; and
- material models unrelated to the gradient-damage path.

Because `fbmatn.f` and `fbset.f` are broad dispatchers, a linker may require
additional objects even when only one model path is used. The exact set
depends on how the host project compiles and links dispatch units.

## Compiler considerations

The files use legacy fixed-form Fortran conventions, including:

- continuation in column 6;
- implicit typing;
- `COMMON` blocks;
- computed `GOTO`;
- assumed-size arrays; and
- framework include files.

Use the fixed-form and legacy-compatibility options already configured by the
host FEAP build. Do not run an automatic free-form conversion without a
numerical regression suite.

## Recommended validation sequence

1. Compile the unmodified source within the original compatible FEAP tree.
2. Run a material-point or one-element homogeneous tension test.
3. Verify stress, equivalent plastic strain, damage, and iteration counts.
4. Repeat under compression to check suppression of tensile damage.
5. Compare a structural test with at least three mesh densities.
6. Confirm force-displacement convergence and localization-width objectivity.
7. Only then refactor interfaces or modernize the Fortran.

## Missing reproducibility assets

The following assets would be needed for a reproducible release:

- FEAP input decks for the homogeneous and structural examples;
- meshes and boundary-condition definitions;
- calibrated material-parameter files;
- reference force-displacement and field-output data;
- compiler and FEAP version information;
- build commands or makefile fragments; and
- numerical tolerances for regression tests.

Until those assets are added, the repository should be described as a source
snapshot of the research implementation.
