# kmc-rs

Rust port of [KMC](https://github.com/refresh-bio/KMC), a disk-based k-mer counter and database toolkit. Based on KMC 3.2.4 at [commit `142b343`](https://github.com/refresh-bio/KMC/tree/142b343d0d9e73802c971390cb76c04c4722780f).

* 2027-01-01 — Reduced peak memory during disk counting and reused sorted merge workers. See the [paired measurements](#disk-buffers-and-sorted-merge-workers).
* 2027-01-01 — Restored fixed-width radix buffering and packed merge optimizations. Updated the counting and sorted dump [benchmarks](#benchmarking).
* 2027-01-01 — 0.2.0 tracks KMC `142b343`, fixes chunked homopolymer counting and filter boundaries, and adds fallible listing and count APIs. Database and output errors now propagate to callers.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Project status

This is an experimental, LLM-assisted translation that targets the behavior of the pinned C++ release. That includes output-affecting quirks that matter for reproducing results. Use the upstream release as a reference when validating a workflow and report issues with the Rust port in this repository.

The counter accepts FASTA, FASTQ, gzip-compressed text inputs, BAM, and KMC databases. It writes KMC and KFF and can estimate k-mer histograms. `kmc_tools` supports database inspection, transforms, comparison, set operations, expressions, and read filtering. The CLIs use Clap and accept upstream compact switches such as `-k31` and `-ci2`.

### Translation gaps

- The [counting pipeline function map](analysis/ccc/counting-pipeline.md) tracks which translations the counter executes. It records the remaining differences in strict-mode worker lifetime and BAM input handling.
- The [tools function map](analysis/ccc/tools-pipeline.md) records how the `kmc_tools` workers and operations map to KMC, including differences in bundle representation and queue scheduling.
- Most `kmc_tools` operations require counters of at most four bytes. KMC1 info and filtering accept up to eight bytes. Use the listing API for exact wide counts.
- KMC2 bin order can vary between implementations. Compare k-mers and their counts when verifying database equivalence.

### Differences from upstream

Rust preserves compressed runs across reader chunks in experimental `-hc` mode.
See the [upstream findings](UPSTREAM_BUGS.md) and [intentional differences](DEVIATIONS.md).

## Building

```sh
cargo build --locked --release --features cli --bins
```

Cargo builds `kmc`, `kmc_tools`, `kmc_dump`, and `kmc_dump_sample` in `target/release/`. The crate also exposes the `kmc_rs` library.

### Python extension

On Linux, build and import with the same Python installation.

```sh
PYO3_BUILD_EXTENSION_MODULE=1 PYO3_PYTHON="$(command -v python3)" \
  cargo rustc --locked --release --lib --features python --crate-type cdylib
cp target/release/libkmc_rs.so "target/release/py_kmc_api$(python3-config --extension-suffix)"
PYTHONPATH="$PWD/target/release" python3 -c 'import py_kmc_api'
```

## Usage

```sh
workdir=$(mktemp -d)
target/release/kmc -k31 -ci2 -t8 -fq reads.fastq counts "$workdir"
target/release/kmc_tools transform counts dump -s counts.tsv
target/release/kmc_dump counts counts-in-bin-order.tsv
```

The counter writes `counts.kmc_pre` and `counts.kmc_suf`. Pass the database prefix `counts` to the companion tools. Use `-okff` with `kmc` to write a KFF database.

### Library usage

List the k-mers and counts in a database through the translated KMC API.

```rust,no_run
use kmc_rs::kmc_api::{
    ckmer_api_ckmer_api, ckmer_api_to_string, ckmcfile_ckmcfile, ckmcfile_close,
    ckmcfile_kmer_length, ckmcfile_open_for_listing, ckmcfile_try_read_next_kmer,
};

let mut db = ckmcfile_ckmcfile();
assert!(ckmcfile_open_for_listing(&mut db, "counts"));
let mut kmer = ckmer_api_ckmer_api(ckmcfile_kmer_length(&db));
let mut count = 0;
while ckmcfile_try_read_next_kmer(&mut db, &mut kmer, &mut count)? {
    println!("{}\t{count}", ckmer_api_to_string(&kmer));
}
ckmcfile_close(&mut db);
# Ok::<(), std::io::Error>(())
```

For exact wide counts use the 64-bit listing API above. Lookup functions
that return 32-bit counts saturate at `u32::MAX`. Use `ckmcfile_try_kmer_count`
to distinguish an interrupted scan from an empty result.

## Verification

[Tests, upstream comparisons, and translation audit](VERIFICATION.md)

## Benchmarking

### Disk buffers and sorted merge workers

We compared the changes with [abeeea0](https://github.com/henriksson-lab/kmc-rs/commit/abeeea0)
on the 10M fixture below. Each cell shows the baseline and updated medians
on the same shared host with eight threads.

| Operation | k | Pairs | Wall (s) | CPU (s) | Peak RSS (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Count | 21 | 6 | 17.08 → 15.97 | 112.42 → 114.87 | 7.67 → 7.05 |
| Count | 31 | 6 | 11.54 → 11.08 | 76.05 → 77.77 | 8.59 → 7.64 |
| Sorted dump | 21 | 4 | 2.00 → 1.81 | 8.40 → 7.92 | 0.59 → 0.59 |
| Sorted dump | 31 | 12 | 3.26 → 3.06 | 9.17 → 9.27 | 0.76 → 0.76 |

Disk counting now flushes smaller batches so it can reuse memory earlier.
RAM-only buffering is unchanged. Sorted readers reuse a private
`rayon-core` pool. At k=31 thread starts fell from 630 to nine, though
only six of twelve dumps finished sooner. See the
[verification notes](VERIFICATION.md#2027-01-01-disk-buffers-and-sorted-merge-workers)
for variability and output checks.

### Earlier comparison with C++

The following measurements cover the Rust build at `abeeea0` before the
buffer and worker changes. On 2027-01-01 we compared release builds on a shared Xeon Gold 6138 Linux
host with eight workers. CPU time includes user and system time. Ranges
show the fastest and slowest runs, and RSS is the maximum across runs.

We regenerated the synthetic fixtures because the original generator and
files were unavailable. The new generator uses MT19937-64 seeded with
`20261213` to sample 150-base reads in either orientation, attempting one
random substitution on 20% of reads and inserting an ambiguous base on 1%.
The 5M and 10M inputs use the same 64 MiB template. The 20M and 50M inputs
use 256 MiB and 640 MiB templates respectively. Record counts differ from
the [earlier measurements](https://github.com/henriksson-lab/kmc-rs/blob/8ffcbdb/README.md#benchmarking).

### Counting

We timed the complete count including writes on 10 million reads in four
FASTQ files (3.16 GB). Each k used three paired runs with the same CPU
affinity and alternating run order. All six Rust databases matched their
C++ counterparts with `kmc_tools compare`. The [previous Rust build](https://github.com/henriksson-lab/kmc-rs/blob/3e4849f/README.md#counting)
took 18.60 s at k=21 and 14.71 s at k=31 in single runs. Shared host
load varies, so compare implementations within each set of runs.

```sh
workdir=$(mktemp -d)
/usr/bin/time -v target/release/kmc -k31 -t8 -m8 -ci2 -cs255 -hp -fq @inputs.list counts "$workdir"
```

| k | Build | Median wall (s) | Wall range (s) | Median CPU (s) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| 21 | Rust | 16.93 | 16.42–20.56 | 110.43 | 7.84 |
| 21 | C++ | 16.62 | 16.20–19.42 | 109.34 | 6.79 |
| 31 | Rust | 12.50 | 11.98–12.50 | 81.18 | 8.64 |
| 31 | C++ | 12.77 | 12.57–13.54 | 83.16 | 7.48 |

The median wall times were within 2.2% at both k values. Rust used
1.05–1.16 GiB more peak memory. See the [counting pipeline notes](analysis/ccc/counting-pipeline.md#performance-review-against-kmc-142b343-2027-01-01)
for the radix and small-sort changes.

### KMC2 sorted dump

Both tools sorted and formatted every row in the same C++ k=31 database.
Timed output went to `/dev/null`. Separate byte comparisons of the complete
sorted streams matched at all four sizes.

```sh
/usr/bin/time -v target/release/kmc_tools -t8 -hp transform counts dump -s /dev/null
```

| Reads / records | Build | Wall (s) | CPU (s) | Peak RSS (GiB) |
| --- | --- | ---: | ---: | ---: |
| 5M / 67,022,661 | Rust | 2.48–2.50 | 8.44–8.90 | 0.76 |
| 5M / 67,022,661 | C++ | 3.20–3.24 | 8.52–8.58 | 1.23 |
| 10M / 67,222,424 | Rust | 2.30 | 9.02 | 0.77 |
| 10M / 67,222,424 | C++ | 3.15 | 8.45 | 1.24 |
| 20M / 268,089,229 | Rust | 8.43–9.18 | 35.59–36.68 | 1.20 |
| 20M / 268,089,229 | C++ | 9.51–10.19 | 30.33–31.37 | 1.67 |
| 50M / 670,225,439 | Rust | 18.92–19.81 | 84.36–86.65 | 1.24 |
| 50M / 670,225,439 | C++ | 22.39–23.33 | 73.58–76.34 | 1.72 |

The 5M and 20M tests used two alternating pairs each, 10M used one pair and
50M used three. The larger fixtures use seven-byte records. The smaller
ones use eight-byte records. Rust finished sooner and used less peak
memory at every size. At 50M it used more CPU time across workers.
See the [merge implementation notes](analysis/ccc/tools-pipeline.md).

| 50M pair | First build | Rust wall (s) | C++ wall (s) |
| ---: | --- | ---: | ---: |
| 1 | C++ | 19.81 | 22.39 |
| 2 | Rust | 18.92 | 23.33 |
| 3 | C++ | 19.28 | 22.39 |

Earlier six-thread runs measured the packed merge before the bin groups were
balanced by record count.

| KMC2 database | Rust wall time | C++ wall time | Rust peak RSS | C++ peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 4,702,688 records, k=17 | 0.33–0.37 s | 0.52–0.59 s | 59 MiB | 203 MiB |
| 67,164,165 records from 5 million reads, k=31 | 4.49–4.75 s | 3.83–4.54 s | 673 MiB | 1,235 MiB |

## Citation

Please cite the upstream KMC publications when using the port.

- Kokot, Dlugosz, and Deorowicz. *KMC 3: counting and manipulating k-mer statistics*. Bioinformatics 33(17), 2017. [DOI](https://doi.org/10.1093/bioinformatics/btx304)
- Deorowicz, Kokot, Grabowski, and Debudaj-Grabysz. *KMC 2: fast and resource-frugal k-mer counting*. Bioinformatics 31(10), 2015. [DOI](https://doi.org/10.1093/bioinformatics/btv022)
- Deorowicz, Debudaj-Grabysz, and Kokot. *Disk-based k-mer counting on a PC*. BMC Bioinformatics 14, 2013. [DOI](https://doi.org/10.1186/1471-2105-14-160)

## License

[GNU GPL v3](LICENSE). The upstream pybind11 license text is preserved in [licenses/](licenses/).
