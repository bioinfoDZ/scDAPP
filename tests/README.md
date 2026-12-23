# Tests for the comparison code

These files live on the `DE_upgrades` branch only. They are removed when it is merged into `dev`.

- `testthat/`: checks on small simulated data with known answers. Run all of them side by side with
  `bash tests/run_tests.sh`, or with `devtools::test()`. For
  one file, `bash tests/run_tests.sh view`.
- `compare/`: runs the pipeline and the modules with two versions of the package and compares every
  table. Needs the local data in `tests/private/`, which is never committed.
