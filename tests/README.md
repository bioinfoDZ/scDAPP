# Tests for the comparison code

These files live on the `DE_upgrades` branch only. They are removed when it is merged into `dev`.

- `testthat/`: checks on small simulated data with known answers. Run with `devtools::test()`, or
  one file with `devtools::test(filter = "directions")`.
- `compare/`: runs the pipeline and the modules with two versions of the package and compares every
  table. Needs the local data in `tests/private/`, which is never committed.
