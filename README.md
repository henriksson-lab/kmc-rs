# kmc-rs

Rust port of [KMC](https://github.com/refresh-bio/KMC), a disk-based k-mer counter and database toolkit. Based on KMC 3.2.4 at [commit `142b343`](https://github.com/refresh-bio/KMC/tree/142b343d0d9e73802c971390cb76c04c4722780f).

* 2027-01-01 — [Benchmarked both release builds](#benchmarking) after restoring fixed-width radix buffering, reducing disk buffering and reusing sorted merge workers.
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

On 2027-01-01 we compared [Rust `d21252d`](https://github.com/henriksson-lab/kmc-rs/commit/d21252d)
with [KMC 3.2.4 C++ `142b343`](https://github.com/refresh-bio/KMC/tree/142b343d0d9e73802c971390cb76c04c4722780f)
on a shared Intel Xeon Gold 6138 Linux host. Both release builds used eight
threads and the same CPU affinity. We ran each workload three times per
build, alternating which ran first.

Tables show medians. **Speedup** is C++ wall time divided by Rust wall
time, so values above 1× favor Rust. CPU time sums user and system time
across threads. RSS is the median of each run’s peak resident memory.
See [individual timings and commands](VERIFICATION.md#direct-comparison-with-kmc-324).

### Counting

Both builds counted 10 million synthetic 150-base reads from four FASTQ
files (3.16 GB), including database writes. All six database pairs
matched with `kmc_tools compare`.

| k | Rust wall (s) | C++ wall (s) | Speedup | CPU (s), Rust / C++ | RSS (GiB), Rust / C++ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 21 | 14.83 | 15.48 | 1.04× | 103.15 / 103.19 | 7.08 / 6.81 |
| 31 | 12.78 | 11.74 | 0.92× | 74.83 / 78.59 | 7.70 / 7.45 |

Rust finished sooner in all three k=21 pairs and one of three k=31 pairs.
It used about 0.25 GiB more peak memory at both k values. With three
pairs on a shared host, small timing differences may vary between runs.

### KMC2 sorted dump

Both tools read the same C++ k=31 database at each size, sorted and
formatted every record, and wrote to `/dev/null`. We separately compared
the complete output streams with `cmp`. All four matched byte for byte.

| Reads | Records | Rust wall (s) | C++ wall (s) | Speedup | CPU (s), Rust / C++ | RSS (GiB), Rust / C++ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5M | 67,022,661 | 2.32 | 2.86 | 1.23× | 9.06 / 7.92 | 0.76 / 1.23 |
| 10M | 67,222,424 | 2.36 | 3.07 | 1.30× | 8.36 / 8.21 | 0.76 / 1.23 |
| 20M | 268,089,229 | 10.70 | 12.87 | 1.20× | 32.84 / 35.45 | 1.19 / 1.67 |
| 50M | 670,225,439 | 31.39 | 33.23 | 1.06× | 83.80 / 86.42 | 1.23 / 1.72 |

Rust finished sooner in all 12 pairs and used less peak memory at every
size. Its median CPU time was higher on the two smaller databases and
lower on the two larger ones.

## Citation

Please cite the upstream KMC publications when using the port.

- Kokot, Dlugosz, and Deorowicz. *KMC 3: counting and manipulating k-mer statistics*. Bioinformatics 33(17), 2017. [DOI](https://doi.org/10.1093/bioinformatics/btx304)
- Deorowicz, Kokot, Grabowski, and Debudaj-Grabysz. *KMC 2: fast and resource-frugal k-mer counting*. Bioinformatics 31(10), 2015. [DOI](https://doi.org/10.1093/bioinformatics/btv022)
- Deorowicz, Debudaj-Grabysz, and Kokot. *Disk-based k-mer counting on a PC*. BMC Bioinformatics 14, 2013. [DOI](https://doi.org/10.1186/1471-2105-14-160)

## License

[GNU GPL v3](LICENSE). The upstream pybind11 license text is preserved in [licenses/](licenses/).
