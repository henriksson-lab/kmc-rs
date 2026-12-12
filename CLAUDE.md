# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this crate is

`kmc-rs` is a faithful Rust translation of upstream KMC (a disk-based k-mer counter, https://github.com/refresh-bio/KMC, version 3.2.4 / 2024-02-09, git hash `00f126469e43762632edd33b9235be1777c8b1d2`). The upstream C++ source lives at `KMC/` in this checkout and is the ground truth — Rust code is judged against it.

The goal is **output compatibility with upstream KMC**, not idiomatic Rust. This shapes nearly every decision in the codebase.

## Audit-friendly translation rules

The translation is **bottom-up** and **1:1**. Each upstream C++ function/class/struct has a Rust counterpart, named and structured so a reviewer can compare them side-by-side.

- Rust modules mirror upstream components: `kmc_api`, `kmc_cli`, `kmc_core`, `kmc_dump`, `kmc_dump_sample`, `kmc_tools`, `nthash`, `py_kmc_api`. Everything lives in flat `src/<component>.rs` files — do not split a component into submodules.
- Each translated item carries `#[doc = "Original class/struct/function: <Name> (<KMC/...path...>:<line>)"]` linking back to the upstream source. Preserve these when editing; add one when porting a new item.
- Naming convention: Rust names are snake_case derivations of the upstream identifier (e.g. `CKMCFile` → `ckmcfile`, `CKMCFile::ReadNextKmer` → `ckmcfile_read_next_kmer`). Free functions for methods take the receiver as a `&mut` first arg. C++ overloads get a numeric or hash suffix (e.g. `..._f5d4a8a1`, `capplication_core_1`). `#![allow(non_camel_case_types)]` and `#![allow(non_snake_case)]` are intentional in every module — keep them.
- Template-heavy C++ should become Rust generics (or `const` generics), **not** macro expansion or hand-duplicated copies.
- **Helper functions invented for Rust convenience are suspicious.** They make output-equivalence audits harder. Avoid introducing them unless necessary; if you must, justify it against the upstream behavior.
- Don't refactor or "clean up" translated code. Closeness to upstream beats idiomatic Rust.

## CCC (code-complexity-comparator) workflow

Translation progress is tracked using the `ccc-rs` tool from `/data/henriksson/github/claude/code-complexity-comparator/` (a separate repo). Its artifacts live at the crate root:

- `*.cpp.json` — per-component reports for the upstream C++ source.
- `*.order.csv` — bottom-up translation order (leaf functions first). Translate in this order.
- `rust.json` — current Rust-side report. Regenerate after porting work.
- `ccc_mapping.toml` — explicit Rust ↔ C++ name+path mapping table. Add a `[[entries]]` block for any Rust item whose name doesn't trivially derive from the C++ name (overload-suffixed, template instantiation, helper-renamed, etc.) so CCC can match them.

Typical commands:

```sh
cargo check
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs analyze src -l rust --recurse -o rust.json
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs missing rust.json kmc_core.cpp.json --mapping ccc_mapping.toml
/data/henriksson/github/claude/code-complexity-comparator/target/release/ccc-rs order KMC/kmc_core -l cpp --recurse -o kmc_core.order.csv
```

Use `ccc-rs missing` to find what still needs porting for a given component.

## Build, test, lint

```sh
cargo check          # primary feedback loop while porting
cargo build
cargo test           # unit tests live alongside translated code via #[cfg(test)]
cargo test <name>    # run a single test by name substring
```

The crate is a library (`[lib] name = "kmc_rs"`). There are no binaries yet — CLI entry points (`kmc_cli`, `kmc_dump`, `kmc_tools`, …) are translated as library modules awaiting wiring.

## Testing approach

Prefer real FASTQ/FASTA/KMC/KFF fixtures over synthetic input — output equivalence with upstream is the bar. Upstream CLI tests live at `KMC/tests/kmc_CLI/` and `KMC/tests/py_kmc_api/`; supplement them with real sequencing-data fixtures as executable behavior comes online.

## Licensing

The crate is `GPL-3.0-only` to match upstream (KMC's README states GPL-3, though upstream has no top-level `LICENSE` file in this checkout — verify before redistribution). Bundled third-party license texts (e.g. pybind11) live in `licenses/`.
