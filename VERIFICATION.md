# Verification

## 2027-01-01 upstream review

Reviewed all eleven commits from `00f1264` through `142b343`. The two runtime
changes cover BAM and database size validation (`066b027`) and consolidation
of the x86 RADULS implementation (`629ae80`). The port retains runtime CPU
detection. The remaining commits cover community files, the GPL text
(copied from upstream), C++ build settings and CI.

The last two of eleven review rounds found no remaining medium or high
severity defects on supported inputs. The Linux release suite passed 194
unit tests and 9 CLI tests. Clippy passed on all targets and features. The
Python extension listed and queried the same two records in a small fixture.
A temporary Shovill 0.1.1 checkout compiled with this library and its CLI
enabled. Cross-compilation checks cover
Windows MSVC, macOS on Intel and Apple Silicon, 32-bit Linux, and the
WebAssembly library. See [benchmarks](README.md#benchmarking) for full
database comparisons and sorted output checks.

## Testing and translation audit

```sh
cargo test --locked --features cli
```

To audit against the pinned source, clone KMC into `KMC/` and run the [CCC inventory script](scripts/ccc_inventory.py). It inventories headers and writes the source-file map, dependency order, and translation coverage. Historical reports and the explicit mapping live in [analysis/ccc](analysis/ccc).

```sh
git clone --no-checkout https://github.com/refresh-bio/KMC.git KMC
git -C KMC checkout --detach 142b343d0d9e73802c971390cb76c04c4722780f

reports=$(mktemp -d)
python3 scripts/ccc_inventory.py --ccc /path/to/ccc-rs --out "$reports"
```

To verify semantic compatibility, compare databases from the same input and options.

```sh
target/release/kmc_tools -t8 -hp compare cpp-counts rust-counts
```
