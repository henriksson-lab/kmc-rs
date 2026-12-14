# Tools pipeline function mapping

This map records active `kmc_tools` paths audited against KMC `00f126469e43762632edd33b9235be1777c8b1d2`. The Rust functions are in [src/kmc_tools.rs](../../src/kmc_tools.rs).

| C++ function | Rust function executing the corresponding step |
| --- | --- |
| `main`, `CParametersParser::Parse`, `CTools::Process` | `main`, `cparameters_parser_parse`, `process` |
| `CApplication<1>::Process` | `process_a3798a96` |
| `CKMC1DbReader::NextBundle`, `CSuffBuffReader::operator()`, `CKMC1DbReader::fill_suffix`, `CKMC1DbReader::fill_bundle` | `ckmc1_db_reader_cbf37d2f_next_bundle`, `csuff_buff_reader_run`, `ckmc1_db_reader_cbf37d2f_fill_suffix`, `ckmc1_db_reader_cbf37d2f_fill_bundle` |
| `CKMC1DbWriter::Process`, `MultiOptputAddResultPart`, `MultiOptputFinish` | `ckmc1_db_writer_process`, the mapped bundle methods, and bounded preparation and suffix writing workers |
| `CKMC2DbReaderSorted` constructor and `NextBundle` | `ckmc2_db_reader_sorted_e1db15ba_ckmc2_db_reader_sorted`, `ckmc2_db_reader_sorted_e1db15ba_next_bundle` |
| `CKFFDbReaderSorted` constructor and `NextBundle` | `ckffdb_reader_sorted_1bce5562_ckffdb_reader_sorted`, `ckffdb_reader_sorted_1bce5562_next_bundle` |
| `CSufBinReader::operator()`, `CSectionBlockReader::operator()` | `csuf_bin_reader_operator`, `csection_block_reader_operator`, with owned read requests to `sorted_block_reader` |
| `CMergerChild::operator()`, `CKmerPQ::Process`, `CSectionMergerChild::operator()` | `cmerger_child_operator` and the packed child worker both use `ckmer_pq_process`. KFF uses `csection_merger_child_operator` |
| `CMergerParent::operator()`, `CSectionMergerParent::operator()` | Shared `cmerger_parent_2a3a2c06_operator`, with two-input, multi-input, and subthread paths |
| `CTools::filter`, `CWFastqReader`, `CWFastqFilter`, `CWFastqWriter` | `filter` starts bounded reader, filter, and writer workers using shared read-only database access |
| `CSimpleOperation::Process` and `process_impl` | `csimple_operation_process`, `csimple_operation_process_with_notifiers` |
| `CParametersParser::GetExpressionRoot`, `CParser::GetExpressionRoot` | `cparameters_parser_get_expression_root`, `cparser_get_expression_root` |
| `CKFFDbWriter::ProcessBundleData`, `CPercentProgress::display` | `ckffdb_writer_process_bundle_data`, `cpercent_progress_display` |

Parallel sorted KMC2 readers keep `CKmer` values packed through the child queues and parent merge. Sorted dumps write those packed records through the translated dump writer. Set operations and mixed database transforms decode at the existing string bundle boundary. KFF uses packed words in the child heaps and strings between stages.

A single block worker per reader serves owned file requests. Children refill bounded queues while the parent consumes preceding bundles. The packed dump runs the parent on a worker so writing overlaps merging. The Rust queues use smaller bundles than the C++ multi-subthread path and retain their logical capacity when buffers are recycled.

On large KMC2 inputs, the reader uses the cumulative record counts in the prefix table to balance contiguous groups of bins. The pinned C++ reader assigns each worker approximately the same number of bins. On the 20-million-read fixture, that division gives two of the four child workers over 99% of the records. The balanced split keeps the groups contiguous in the suffix file and leaves the parent merge responsible for global order.

The initial packed-merge benchmarks used `kmc_tools -t6 -hp transform <db> dump -s /dev/null`. Output was compared separately.

| KMC2 database | Rust wall time | C++ wall time | Rust peak RSS | C++ peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 4,702,688 records, k=17 | 0.33–0.37 s | 0.52–0.59 s | 59 MiB | 203 MiB |
| 67,164,165 records from 5 million reads, k=31 | 4.49–4.75 s | 3.83–4.54 s | 673 MiB | 1,235 MiB |

The scale benchmark uses `kmc_tools -t8 -hp transform <db> dump -s /dev/null` with release builds on a shared host. The 5- and 10-million-read fixtures share a 64 MiB template. The 20-million-read fixture contains 150-base synthetic FASTQ reads sampled from a seeded 256 MiB template. Pinned KMC counted it with `-k31 -ci2 -cs255 -t8 -m8 -fq`.

| Reads | Distinct k-mers in the database | Rust wall time | C++ wall time | Rust peak RSS | C++ peak RSS |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 million | 67,164,165 | 11.19–11.70 s | 17.37–20.38 s | 0.76 GiB | 1.24 GiB |
| 10 million | 68,087,459 | 17.10 s | 12.25 s | 0.77 GiB | 1.25 GiB |
| 20 million | 268,672,029 | 52.15–54.71 s | 62.93–63.55 s | 1.19 GiB | 1.67 GiB |

The 5- and 20-million-read workloads each used two alternating runs. The 10-million-read workload used one paired run.

The readers validate database geometry before building worker state. KMC2 offsets must run monotonically from zero to the reported record count. KFF operations require raw sections with one k-mer per block. The C++ index reader labels minimizer sections as raw even though its record readers cannot decode them. Rust preserves their section type so the database loader can reject them. The histogram writer uses sparse buckets for large cutoffs and streams the output, including the row for the maximum 32-bit counter.

To regenerate the structural inventory, run `python3 scripts/ccc_inventory.py --ccc /path/to/ccc-rs --out /tmp/kmc-tools-ccc kmc_tools` with the pinned C++ checkout in `KMC/`. Review the active call paths alongside the CCC report and database comparisons.
