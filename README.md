# kmc-rs

Rust translation of KMC, targeting faithful output compatibility with the upstream C++ implementation.

## Upstream Source

- Project: KMC, a disk-based k-mer counter and k-mer database toolkit.
- Upstream repository: https://github.com/refresh-bio/KMC
- Translated checkout: `KMC/`
- Upstream git hash: `00f126469e43762632edd33b9235be1777c8b1d2`
- Upstream version constants in this checkout: KMC `3.2.4`, date `2024-02-09`.

## Translation Approach

This crate is being translated with an audit-friendly layout. Each original function reported by `code-complexity-comparator` has a Rust counterpart with a doc comment pointing to the original function and source location. Original classes and structs have Rust counterparts so behavior can be compared function by function.

Translation work proceeds bottom-up using CCC order files, keeping a one-original-function to one-Rust-function correspondence wherever possible. Template-heavy C++ should generally become Rust generics rather than macro expansion or duplicated hand ports.

Helper functions introduced only for Rust convenience should be treated as suspicious until proven necessary, because they make audit and output-equivalence checking harder.

## CCC Workflow

Audit reports are maintained with `code-complexity-comparator` from:

`/data/henriksson/github/claude/code-complexity-comparator`

Generated and maintained audit files:

- `ccc_mapping.toml`: explicit Rust-to-C++ function mapping for translated functions.
- `*.order.csv`: bottom-up order files for the analyzed C++ components.
- `*.cpp.json`: source reports for the analyzed C++ components.

Typical commands:

```sh
cargo check
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs analyze src -l rust --recurse -o rust.json
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs missing rust.json kmc_core.cpp.json --mapping ccc_mapping.toml
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs order KMC/kmc_core -l cpp --recurse -o kmc_core.order.csv
```

## Testing Priority

The test suite prioritizes real FASTQ/FASTA/KMC/KFF-style fixtures where practical. The upstream repository includes CLI tests under `KMC/tests/kmc_CLI/`; those should continue to be supplemented with real sequencing data fixtures for compatibility checks as executable behavior broadens.

## License

KMC's README states: "KMC software distributed under GNU GPL 3 licence." No standalone upstream top-level `LICENSE` file is present in this checkout. This crate therefore declares `GPL-3.0-only`; verify the exact upstream licensing terms before redistribution.

The upstream pybind11 license file present at `KMC/py_kmc_api/libs/pybind11/LICENSE` was copied to `licenses/pybind11-LICENSE`.

## Citation

Please cite the upstream KMC publications when using this translation:

- Marek Kokot, Maciej Dlugosz, Sebastian Deorowicz. KMC 3: counting and manipulating k-mer statistics. Bioinformatics 33(17), 2017, 2759-2761. https://doi.org/10.1093/bioinformatics/btx304
- Sebastian Deorowicz, Marek Kokot, Szymon Grabowski, Agnieszka Debudaj-Grabysz. KMC 2: fast and resource-frugal k-mer counting. Bioinformatics 31(10), 2015, 1569-1576. https://doi.org/10.1093/bioinformatics/btv022
- Sebastian Deorowicz, Agnieszka Debudaj-Grabysz, Szymon Grabowski. Disk-based k-mer counting on a PC. BMC Bioinformatics 14, 160, 2013. https://doi.org/10.1186/1471-2105-14-160
