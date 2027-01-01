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

The [benchmark](README.md#benchmarking) uses regenerated synthetic fixtures.
For reproducibility, reset MT19937-64 to 20261213 for each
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

## 2027-01-01 disk buffers and sorted merge workers

We compared release builds against [abeeea0](https://github.com/henriksson-lab/kmc-rs/commit/abeeea0)
on the shared Linux host using the 10M fixture above. Commands used eight
threads, CPUs 16–35 and alternating run order. We measured wall time,
user plus system CPU time and peak RSS with GNU time. The
[follow-up table](https://github.com/henriksson-lab/kmc-rs/blob/d21252d/README.md#disk-buffers-and-sorted-merge-workers) gives
the median of each metric across runs of each build.

For counting, we first isolated the disk buffer change in three pairs
per k. We repeated three pairs per k with the combined build. The README
reports all six pairs per k. Other compilation jobs overlapped some
early runs on this shared host. The direction of the CPU change at k=21
reversed between sets, so treat timing differences cautiously.

| k | Changes | Wall (s) | CPU (s) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: |
| 21 | Disk buffers | 15.69 → 15.82 | 99.24 → 114.75 | 7.59 → 7.06 |
| 21 | Combined | 20.74 → 18.01 | 134.46 → 128.24 | 7.78 → 7.05 |
| 31 | Disk buffers | 11.47 → 12.01 | 75.60 → 85.25 | 8.53 → 7.70 |
| 31 | Combined | 11.60 → 10.66 | 76.50 → 75.62 | 8.63 → 7.62 |

All twelve databases matched their paired baseline with `kmc_tools compare`.
The updated build used less peak memory in every pair.

For sorted dumps, both builds read the same baseline database. We timed
writes to /dev/null and separately checked the complete streams with
`cmp` at both k values. Both matched byte for byte. A separate
`strace -f -c -e clone,clone3` run at k=31 recorded 630 successful thread
creations before worker reuse and nine after. At k=21 the pool was faster
in all four pairs (1.69–1.87 versus 1.97–2.03 seconds). At k=31 we
extended four pairs to twelve because wall times varied widely. The pool
was faster in six pairs and the median paired difference was zero
(2.08–4.88 versus 2.14–4.40 seconds).
The [direct C++ comparison](#direct-comparison-with-kmc-324) below
includes the larger 20M and 50M fixtures.

The release CLI suite passed 200 unit and nine integration tests. The
debug library suite passed 166 tests. New cases cover small disk budgets,
RAM-only mode, repeated merge batches and synchronous fallback. Formatting,
Clippy with all targets and features and the cross-target checks above
passed. A separate Shovill checkout compiled with the updated library.

## Direct comparison with KMC 3.2.4

The [README tables](README.md#benchmarking) summarize these wall times
in seconds for Rust `d21252d` and C++ `142b343` on 2027-01-01. Read each
column left to right in pair order. Rust ran first in pairs 1 and 3 of
the k=21 count and in pair 2 of every other workload.

| Workload | Rust (s) | C++ (s) |
| --- | --- | --- |
| count-21 | 12.99, 14.83, 14.92 | 14.65, 15.48, 17.14 |
| count-31 | 10.00, 13.35, 12.78 | 11.55, 11.74, 11.92 |
| dump-5 | 2.23, 2.35, 2.32 | 2.86, 2.77, 2.96 |
| dump-10 | 1.96, 2.63, 2.36 | 3.06, 3.07, 4.63 |
| dump-20 | 10.90, 9.00, 10.70 | 15.42, 12.87, 11.08 |
| dump-50 | 31.39, 28.45, 32.37 | 36.96, 31.21, 33.23 |

We used `cargo build --locked --release --features cli` and the upstream
Makefile with GCC 11.4. The [fixture generation steps](#2027-01-01-performance-checks)
above use 64 MiB for the 5M and 10M inputs, 256 MiB for 20M and 640 MiB
for 50M. The count used the 10M fixture at both k values. Dump labels
give the number of input reads in millions.

Run these commands for each build with its binary directory in `bin`,
a separate output prefix in `out` and the same C++ database prefix in
`db` for both dumps. Set `k` to 21 or 31. The four paths in `list10` are
one per line. GNU time reports elapsed, user and system seconds followed
by peak RSS in KiB. Input generation and comparisons are outside timing.

```sh
work=$(mktemp -d)
taskset -c 16-35 /usr/bin/time -f '%e %U %S %M' "$bin/kmc" -k"$k" -ci2 -cs255 -t8 -m8 -hp -fq @list10 "$out" "$work"
taskset -c 16-35 /usr/bin/time -f '%e %U %S %M' "$bin/kmc_tools" -t8 -hp transform "$db" dump -s /dev/null
```
