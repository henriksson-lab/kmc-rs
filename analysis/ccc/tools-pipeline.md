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

In the 2027-01-01 review against KMC `142b343`, the child heap in `CKmerPQ::Process` compared only packed keys. Rust now does the same. The parent workers keep each input's current key in the heap as in `CMergerParentSubthread`. The reader specializes the seven- and eight-byte layouts with one-byte counters. It pads a final short word locally to keep reads inside the buffer. The dump writer caches tab-delimited suffixes for counts through 255.

A single block worker per reader serves owned file requests. Children refill bounded queues while the parent consumes preceding bundles. The packed dump runs the parent on a worker so writing overlaps merging. The C++ parent starts its merge threads once in `CMergerParent::ProcessWithSubthreads` and feeds them through task queues. The Rust reader reuses both child and parent workers. The parent creates a private Rayon pool on its first parallel batch. The caller merges one partition, with at most one worker for each remaining partition. The scope joins all work before the reader recycles the borrowed slices. If worker creation fails, the caller merges all partitions synchronously. The Rust queues use smaller bundles than the C++ multi-subthread path and retain their logical capacity when buffers are recycled.

On large KMC2 inputs, the reader uses the cumulative record counts in the prefix table to balance contiguous groups of bins. The pinned C++ reader assigns each worker approximately the same number of bins. On the 20-million-read fixture, that division gives two of the four child workers over 99% of the records. The balanced split keeps the groups contiguous in the suffix file and leaves the parent merge responsible for global order.

See the [README benchmarks](../../README.md#kmc2-sorted-dump) for timing,
memory, and output comparisons.

The readers validate database geometry before building worker state. KMC2 offsets must run monotonically from zero to the reported record count. KFF operations require raw sections with one k-mer per block. The C++ index reader labels minimizer sections as raw even though its record readers cannot decode them. Rust preserves their section type so the database loader can reject them. The histogram writer uses sparse buckets for large cutoffs and streams the output, including the row for the maximum 32-bit counter.

To regenerate the structural inventory, run `python3 scripts/ccc_inventory.py --ccc /path/to/ccc-rs --out /tmp/kmc-tools-ccc kmc_tools` with the pinned C++ checkout in `KMC/`. Review the active call paths alongside the CCC report and database comparisons.
