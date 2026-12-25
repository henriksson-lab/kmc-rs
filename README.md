# kmc-rs

Rust port of [KMC](https://github.com/refresh-bio/KMC), a disk-based k-mer counter and database toolkit. Based on KMC 3.2.4 at [commit `00f1264`](https://github.com/refresh-bio/KMC/tree/00f126469e43762632edd33b9235be1777c8b1d2).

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
- KMC2 bin order can vary between implementations. Compare k-mers and their counts when verifying database equivalence.

### Known upstream bug

The experimental homopolymer compression mode (`-hc`) can miss k-mers when a homopolymer spans a reader chunk. We reproduced the bug in both the Rust port and pinned C++ KMC 3.2.4. The [counting pipeline notes](analysis/ccc/counting-pipeline.md) describe the input and flags.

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
    ckmcfile_kmer_length, ckmcfile_open_for_listing, ckmcfile_read_next_kmer,
};

let mut db = ckmcfile_ckmcfile();
assert!(ckmcfile_open_for_listing(&mut db, "counts"));
let mut kmer = ckmer_api_ckmer_api(ckmcfile_kmer_length(&db));
let mut count = 0;
while ckmcfile_read_next_kmer(&mut db, &mut kmer, &mut count) {
    println!("{}\t{count}", ckmer_api_to_string(&kmer));
}
ckmcfile_close(&mut db);
```

## Verification

[Tests, upstream comparisons, and translation audit](VERIFICATION.md)

## Benchmarking

Benchmark results describe a particular input and machine. The runs below used
release builds on a shared Linux host with a 20-core Intel Xeon Gold 6138 and
40 logical CPUs.

### Counting

Measure the complete count, including database writes.

A local scale test uses 10 million synthetic 150-base reads in four FASTQ files
(3.17 GB total), sampled in both orientations from a seeded 64 MiB DNA template
with simulated substitutions and ambiguous bases. Use the first two files for
5-million-read development runs and all four for scale checks. Both counters use
`-t8 -m8 -ci2 -cs255 -fq` and write KMC databases.

```sh
workdir=$(mktemp -d)
/usr/bin/time -v target/release/kmc -k31 -t8 -m8 -ci2 -cs255 -hp -fq @inputs.list counts "$workdir"
```

The `k=21` and `k=31` database comparisons exercise roughly 1.30 billion and
1.20 billion k-mer occurrences respectively. Use full database comparisons to
validate results alongside the timing measurements.

### KMC2 sorted dump

These runs compare release builds of Rust and pinned C++ on the same KMC2
database. Timings include sorting and formatting every row. The timed commands
write to `/dev/null`, and the complete output is compared separately.

```sh
/usr/bin/time -v target/release/kmc_tools -t8 -hp transform counts dump -s /dev/null
```

The inputs are synthetic 150-base reads sampled in both orientations, with
simulated substitutions and ambiguous bases. The generator uses seed
`20261213`. The 5- and 10-million-read fixtures share a 64 MiB DNA template. The
20-million-read fixture uses a 256 MiB template and the 50-million-read fixture
uses a 640 MiB template. Pinned KMC counts the fixtures with
`-k31 -ci2 -cs255 -t8 -m8 -fq`.

| Reads | Distinct k-mers in the database | Rust wall time | C++ wall time | Rust peak RSS | C++ peak RSS |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 million | 67,164,165 | 11.19–11.70 s | 17.37–20.38 s | 0.76 GiB | 1.24 GiB |
| 10 million | 68,087,459 | 17.10 s | 12.25 s | 0.77 GiB | 1.25 GiB |
| 20 million | 268,672,029 | 52.15–54.71 s | 62.93–63.55 s | 1.19 GiB | 1.67 GiB |
| 50 million | 671,691,608 | 31.44–59.92 s | 37.52–74.13 s | 1.23 GiB | 1.72 GiB |

The 5- and 20-million-read workloads each used two alternating runs on a shared
host. The 10-million-read workload used one paired run. All three complete
sorted dumps matched by SHA-256.

The 50-million-read runs used a database with a 4.70 GB suffix file. Wall times
varied across the three pairs on the shared host. The complete sorted dumps
matched byte for byte.

| 50-million-read pair | First implementation | Rust wall time | C++ wall time |
| ---: | --- | ---: | ---: |
| 1 | C++ | 59.92 s | 74.13 s |
| 2 | Rust | 55.60 s | 37.52 s |
| 3 | C++ | 31.44 s | 48.71 s |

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
