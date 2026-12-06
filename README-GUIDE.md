# qspforge guide

[Back to README](README.md)

Notes for developers and maintainers.

## Bundled numerical library

qspforge includes [SUNDIALS](https://github.com/LLNL/sundials) 7.9.0
(BSD 3-Clause) in `src/vendor/sundials/`. The vendored copy is pinned and carries
one recorded patch (`tools/sundials-patches/`, replacing `sprintf`, which
R CMD check forbids); see `src/vendor/sundials/VERSION`. `tools/update-sundials.R`
re-applies the patches. To update it:

1. Revise the specification (`docs/design/README.md`, Q-09 / D-194 / D-195).
2. Download the official release tarball from
   <https://github.com/LLNL/sundials/releases>.
3. Update `sundials_version` and `expected_sha256` in
   `tools/update-sundials.R`, then run, from the package root:

   ```sh
   Rscript tools/update-sundials.R path/to/sundials-X.Y.Z.tar.gz
   ```

4. Update `src/sundials-config/sundials/sundials_config.h` if the release
   changes its configuration template.
5. Re-run the full test suite, including all reference tests.

After adding or removing any `.c`/`.cpp` file under `src/`, regenerate the
build file list with `Rscript tools/gen-makevars.R`.
