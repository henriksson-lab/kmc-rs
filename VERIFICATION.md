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

## 2027-01-01 performance checks

For the speed comparison with `3e4849f`, the release suite passed 198 unit
tests and 9 CLI tests. The default library suite passed 164 tests. These
include comparisons against a run-length reference for packed reservations,
a generic reader for seven-byte records, and exact dump formatting across
the one-byte counter boundary. Clippy and the cross-target checks above
also passed.

The [benchmark](README.md#benchmarking) uses the same regenerated fixtures
as `3e4849f`. For reproducibility, reset MT19937-64 to 20261213 for each
template size. Each template byte is the low two bits of a draw, indexed
in ACGT order. Use the following draw order for each 150-base record.

1. Choose the starting offset modulo (template size in bytes − 150). The
   low bit of the next draw selects the reverse complement when set.
2. If the next draw is divisible by 5, draw the replacement base modulo 4,
   then its position modulo 150. A replacement can equal the original.
3. If the next draw is divisible by 100, set the position from one further
   draw modulo 150 to N.

Use a zero-based `@r%09d` identifier, a bare plus line, 150 quality
characters I and LF line endings. Split after every 2.5 million records.
The 5M fixture consists of the first two files of the 10M fixture.

Time the two implementations sequentially with the same CPU affinity.
Use separate scratch directories for concurrent reference jobs. Compare
the resulting databases outside the timed interval. For sorted dumps,
compare both complete output streams with `cmp` using the same input database.
