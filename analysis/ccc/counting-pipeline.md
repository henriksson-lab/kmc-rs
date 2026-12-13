# Counting pipeline function mapping

This inventory records the active function boundaries audited in `kmc` in the pinned KMC source at `00f126469e43762632edd33b9235be1777c8b1d2`. The C++ files listed below are under `KMC/kmc_core/`. The Rust functions are in [src/kmc_core.rs](../../src/kmc_core.rs). `Original function` annotations let CCC resolve names used by Rust’s queue and generic adapters.

| C++ function | Rust function executing the corresponding step |
| --- | --- |
| `binary_reader.h` `CBinaryFilesReader::OpenFile`, `Process`, `ProcessKMC` | `cbinary_files_reader_open_file`, `cbinary_files_reader_process`, `cbinary_files_reader_process_kmc` |
| `binary_reader.h` `CBinaryFilesReader::ProcessBam`, `ProcessSingleBamFile`, `skipSingleBGZFBlock` | `cbinary_files_reader_process_bam`, `cbinary_files_reader_process_single_bam_file`, `cbinary_files_reader_skip_single_bgzf_block` |
| `queues.h` `CBamTaskManager::PopTask` and completion callbacks | `CBamTaskManager` dispatches BGZF decompression and ordered preparation through `cfastq_reader_process_bam_from_tasks` |
| `binary_reader.h` `CWBinaryFilesReader::operator()` | `cwbinary_files_reader_operator` |
| `queues.h` `CBinaryPackQueue::push`, `pop`, `peek_next_pack`, `mark_completed` | `cbinary_pack_queue_push`, `cbinary_pack_queue_pop`, `cbinary_pack_queue_peek_next_pack_with`, `cbinary_pack_queue_mark_completed` |
| `fastq_reader.cpp` `CFastqReaderDataSrc::SetQueue`, `pop_pack`, `init_stream`, `Read` | `cfastq_reader_data_src_set_queue`, `cfastq_reader_data_src_pop_pack`, `cfastq_reader_data_src_init_stream`, `cfastq_reader_data_src_read` |
| `fastq_reader.cpp` `CFastqReader::GetPartNew` | `cfastq_reader_get_part_new` |
| `fastq_reader.cpp` `CWFastqReader::operator()`, `CWStatsFastqReader::operator()` | `cwfastq_reader_operator_with_sink`, `cwstats_fastq_reader_operator_with_sink` |
| `splitter.cpp` `CWSplitter::operator()`, `CSplitter::Complete` | `cwsplitter_operator_from_queue`, `csplitter_complete` |
| `kb_collector.cpp` `CKmerBinCollector::PutExtendedKmer`, `Flush` | `ckmer_bin_collector_put_extended_kmer`, `ckmer_bin_collector_flush`, `ckmer_bin_collector_flush_part` |
| `queues.h` `CBinPartQueue::push`, `pop` | `cbin_part_queue_push_to_channel`, the receiver consumed by `ckmer_bin_storer_process_queue_from_parts` |
| `kb_storer.cpp` `CWKmerBinStorer` constructor and `operator()` | `cwkmer_bin_storer_try_construct`, `cwkmer_bin_storer_operator_from_queue` |
| `kb_storer.cpp` `CKmerBinStorer::OpenFiles`, `ProcessQueue`, `CheckBuffer`, `PutBinToTmpFile`, `ReleaseBuffer` | `ckmer_bin_storer_try_open_files`, `ckmer_bin_storer_process_queue_from_parts`, `ckmer_bin_storer_try_check_buffer`, `ckmer_bin_storer_try_put_bin_to_tmp_file`, `ckmer_bin_storer_try_release_buffer` |
| `queues.h` `CExpanderPackDesc::push` | `cexpander_pack_desc_push` |
| `kb_reader.h` `CWKmerBinReader::operator()`, `CKmerBinReader::ProcessBins` | `cwkmer_bin_reader_operator`, `ckmer_bin_reader_process_bins` |
| `queues.h` `CMemoryBins::init`, `extend` | `bin_sorting_budget::init`, `bin_sorting_reservation::extend` |
| `queues.h` `CBinDesc::init_sort`, `reset_reading`, `get_next_sort_bin`, `read` | `cbin_desc_init_sort`, `cbin_desc_reset_reading`, `cbin_desc_get_next_sort_bin`, `cbin_desc_read` |
| `queues.h` `CSortersManager` constructor, `GetNext`, `ReturnThreads` | `csorters_manager_csorters_manager`, `csorters_manager_get_next_from_channel`, `csorters_manager_return_threads` through the worker’s thread-credit guard |
| `kb_sorter.h` `CKmerBinSorter::ProcessBins`, `Expand`, `Sort`, `Compact` | `ckmer_bin_sorter_process_bins`, `ckmer_bin_sorter_expand`, `ckmer_bin_sorter_sort`, `ckmer_bin_sorter_compact` |
| `kb_sorter.h` `CKmerBinSorter::ExpandKxmersBoth`, `ExpandKxmerBothParallel` | `ckmer_bin_sorter_expand_kxmers_both`, `ckmer_bin_sorter_expand_kxmer_both_parallel` |
| `kb_sorter.h` `CExpanderPackQueue::Pop`, `CExpandThread::operator()`, `CKmerBinSorter::PreCompactKxmers` | `cexpander_pack_queue_pop`, `cexpand_thread_operator`, `ckmer_bin_sorter_pre_compact_kxmers` |
| `kxmer_set.h` `CKXmerSetMultiThreaded::Process`, `CSubArrayDescGenerator::GetNext`, `CKXmerMerger::Process` | `ckxmer_set_multi_threaded_process_packed`, `csub_array_desc_generator_output_bytes` and ordered task construction, `ckxmer_merger_process_packed` |
| `kmc.h` `CKMC::ProcessStage2_impl` ISA selection | `ckmc_stage2_sort_function` |
| `radix.h` `RadixSort::RadixSortMSD`, `raduls_impl.h` `RadulsSort::RADULS_RADIX_SORT_FUNNAME` | `radix_sort_msd_entry`, `raduls_radix_sort_entry` via the selected ISA entry |
| `small_sort.h` `CSmallSort::Adjust`, `Sort` | `csmall_sort_adjust_stage2` with width-specific calibration, `csmall_sort_sort` |
| `kb_completer.cpp` `CKmerBinCompleter::ProcessBinsFirstStage` | `ckmer_bin_completer_process_bins_first_stage_from_queue` |
| `bkb_reader.cpp` `CBigKmerBinReader::ProcessBigBin` | `cbig_kmer_bin_reader_process_stream` |
| `bkb_uncompactor.h` `CWBigKmerBinUncompactor::operator()` and `CBigKmerBinUncompactor::Uncompact` | `cwbig_kmer_bin_uncompactor_operator`, `cbig_kmer_bin_uncompactor_uncompact` |
| `bkb_sorter.h` `CBigKmerBinSorter::Process`, `Sort`, `PostProcessSort` | `cbig_kmer_bin_sorter_process`, `cbig_kmer_bin_sorter_sort`, `cbig_kmer_bin_sorter_post_process_sort` |
| `bkb_writer.cpp` `CBigKmerBinWriter::Process` | `cbig_kmer_bin_writer_process_stream` |
| `bkb_merger.h` `CBigKmerBinMerger::Process` | `cbig_kmer_bin_merger_process` and `cbig_kmer_bin_merger_process_final_bin` |
| `queues.h` `CBigBinKmerPartQueue::push`, `kb_completer.cpp` `CKmerBinCompleter::ProcessBinsSecondStage` | `cbig_bin_kmer_part_queue_push_stream`, `ckmer_bin_completer_process_bins_second_stage_from_queue` |

The live queue adapters use bounded Rust channels with sender-drop completion. The temporary-file adapter uses vectored writes for the same buffered bin parts. KMC’s sorter arena aliases aligned regions for input, radix scratch, counters, suffixes, and LUTs. Rust uses owned allocations and phased reservations. `CMemoryBins::prepare`, `parallel_memory_init`, and the contiguous placement and relocation rules in `init` and `extend` remain gaps in the function-level port.

Strict mode processes one oversized bin at a time and merges with a bounded fan-in of 32. The upstream multi-uncompactor handoff and concurrent oversized-bin merger scheduling are still open.

BAM processing preserves the Rust reader’s acceptance of streams without the conventional empty BGZF EOF marker. The pinned C++ reader requires that marker. Rust uses bounded buffer credits for BAM ownership. The original memory-pool calls and byte-progress callbacks are still open.

To regenerate the structural inventory from the pinned checkout, run `python3 scripts/ccc_inventory.py --ccc /path/to/ccc-rs --out /tmp/kmc-ccc kmc_core`. Treat `order.annotated.csv` as a symbol and dependency map. A fixture comparison or a CCC symbol match alone leaves function behavior unverified.
