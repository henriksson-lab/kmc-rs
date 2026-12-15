#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_core` from `kmc_core.cpp.json`.

use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::time::Instant;

use crate::kmc_api::{
    ckmcfile_ckmcfile, ckmcfile_close, ckmcfile_open_for_listing, ckmcfile_read_next_kmer,
    ckmer_api_ckmer_api, ckmer_api_to_string, cmmer_cmmer, cmmer_get, cmmer_insert,
    cmmer_insert_7a8d5ad9, cmmer_is_allowed, cmmer_operator_equal, cmmer_operator_less,
    cmmer_operator_less_equal, cmmer_set,
};
use flate2::bufread::GzDecoder;

pub const KMC_VER: &str = "3.2.4";
pub const KMC_DATE: &str = "2024-02-09";
pub const MIN_N_BINS: u32 = 64;
pub const MAX_N_BINS: u32 = 2000;
pub const MIN_K: u32 = 1;
pub const MAX_K: u32 = 256;
pub const MIN_MEM: u32 = 2;
pub const MIN_SF: u32 = 1;
pub const MAX_SF: u32 = 32;
pub const MIN_SL: u32 = 5;
pub const MAX_SL: u32 = 11;
pub const MIN_SP: u32 = 1;
pub const MAX_SP: u32 = 64;
pub const MIN_SR: u32 = 1;
pub const MAX_SR: u32 = 128;
pub const MIN_SMSO: u32 = 1;
pub const MAX_SMSO: u32 = 16;
pub const MIN_SMUN: u32 = 1;
pub const MAX_SMUN: u32 = 16;
pub const MIN_SMME: u32 = 1;
pub const MAX_SMME: u32 = 16;
pub const KMER_WORDS: u32 = (MAX_K + 31) / 32;

const MULTI_SHIFT: u32 = 27;
const MULTI_SEED: u64 = 0x90b4_5d39_fb6d_a1fa;
const SEED_A: u64 = 0x3c8b_fbb3_95c6_0474;
const SEED_C: u64 = 0x3193_c185_62a0_2b4c;
const SEED_G: u64 = 0x2032_3ed0_8257_2324;
const SEED_T: u64 = 0x2955_49f5_4be2_4456;
const SEED_N: u64 = 0;
const SEED_TAB: [u64; 256] = {
    let mut tab = [SEED_N; 256];
    tab[b'A' as usize] = SEED_A;
    tab[b'a' as usize] = SEED_A;
    tab[b'C' as usize] = SEED_C;
    tab[b'c' as usize] = SEED_C;
    tab[b'G' as usize] = SEED_G;
    tab[b'g' as usize] = SEED_G;
    tab[b'T' as usize] = SEED_T;
    tab[b't' as usize] = SEED_T;
    tab[b'U' as usize] = SEED_T;
    tab[b'u' as usize] = SEED_T;
    tab[1] = SEED_T;
    tab[3] = SEED_G;
    tab[4] = SEED_A;
    tab[5] = SEED_A;
    tab[7] = SEED_C;
    tab
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InputFileType {
    Fastq,
    Fasta,
    MultilineFasta,
    Bam,
    Kmc,
}

impl Default for InputFileType {
    fn default() -> Self {
        Self::Fastq
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FilePart {
    #[default]
    Begin,
    Middle,
    End,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CompressionType {
    #[default]
    Plain,
    Gzip,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ReadType {
    NormalRead,
    LongRead,
    #[default]
    Na,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum InputType {
    #[default]
    Fastq,
    Fasta,
    MultilineFasta,
    Kmc,
    Bam,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputFileType {
    Kmc,
    Kff,
}

impl Default for OutputFileType {
    fn default() -> Self {
        Self::Kmc
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EstimateHistogramCfg {
    DontEstimate,
    EstimateAndCountKmers,
    OnlyEstimate,
}

impl Default for EstimateHistogramCfg {
    fn default() -> Self {
        Self::DontEstimate
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CpuInfoImplState {
    pub sse: bool,
    pub sse2: bool,
    pub sse3: bool,
    pub sse4_1: bool,
    pub sse4_2: bool,
    pub avx: bool,
    pub avx2: bool,
    pub neon: bool,
    pub vendor: String,
    pub brand: String,
}

#[doc = "Original class: CBinaryFilesReader (KMC/kmc_core/binary_reader.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct cbinary_files_reader {}

#[doc = "Original class: CWBinaryFilesReader (KMC/kmc_core/binary_reader.h:513)"]
#[derive(Clone, Debug, Default)]
pub struct cwbinary_files_reader {}

#[doc = "Original class: CBigKmerBinMerger (KMC/kmc_core/bkb_merger.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_kmer_bin_merger {}

#[doc = "Original class: CWBigKmerBinMerger (KMC/kmc_core/bkb_merger.h:243)"]
#[derive(Clone, Debug, Default)]
pub struct cwbig_kmer_bin_merger {}

#[doc = "Original class: CBigKmerBinReader (KMC/kmc_core/bkb_reader.h:21)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_kmer_bin_reader {
    pub sm_mem_part_input_file: u64,
    pub kmer_len: u32,
    pub processed_big_bins: u64,
    pub destroyed: bool,
    pub big_bins: Vec<(i32, Vec<u8>, u64)>,
    pub emitted_parts: Vec<(i32, Vec<u8>)>,
    pub removed_size: u64,
    pub completed: bool,
}

#[doc = "Original class: CWBigKmerBinReader (KMC/kmc_core/bkb_reader.h:42)"]
#[derive(Clone, Debug, Default)]
pub struct cwbig_kmer_bin_reader {
    pub bkb_reader: Option<cbig_kmer_bin_reader>,
}

#[doc = "Original class: CBigKmerBinSorter (KMC/kmc_core/bkb_sorter.h:23)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_kmer_bin_sorter {}

#[doc = "Original class: CWBigKmerBinSorter (KMC/kmc_core/bkb_sorter.h:477)"]
#[derive(Clone, Debug, Default)]
pub struct cwbig_kmer_bin_sorter {}

#[doc = "Original class: CBigKmerBinUncompactor (KMC/kmc_core/bkb_uncompactor.h:23)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_kmer_bin_uncompactor {}

#[doc = "Original class: CWBigKmerBinUncompactor (KMC/kmc_core/bkb_uncompactor.h:603)"]
#[derive(Clone, Debug, Default)]
pub struct cwbig_kmer_bin_uncompactor {}

#[doc = "Original class: CBigKmerBinWriter (KMC/kmc_core/bkb_writer.h:19)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_kmer_bin_writer {
    pub bin_id: i32,
    pub sub_bin_id: i32,
    pub working_directory: String,
    pub processed: bool,
    pub pending_parts: Vec<(i32, i32, Vec<u8>, Vec<u64>, bool)>,
    pub written_files: Vec<(i32, i32, String, u64)>,
    pub completed_bins: Vec<i32>,
    pub disk_written: u64,
    pub completed: bool,
}

#[doc = "Original class: CWBigKmerBinWriter (KMC/kmc_core/bkb_writer.h:39)"]
#[derive(Clone, Debug, Default)]
pub struct cwbig_kmer_bin_writer {
    pub bkb_writer: cbig_kmer_bin_writer,
}

#[doc = "Original class: CCpuInfo (KMC/kmc_core/cpu_info.h:15)"]
#[derive(Clone, Debug, Default)]
pub struct ccpu_info {}

#[doc = "Original class: CThrowingOnCancelConditionVariable (KMC/kmc_core/critical_error_handler.h:9)"]
#[derive(Clone, Debug, Default)]
pub struct cthrowing_on_cancel_condition_variable {
    pub canceled: bool,
    pub notify_all_count: u64,
    pub notify_one_count: u64,
    pub registered: bool,
}

#[doc = "Original class: CCriticalErrorHandler (KMC/kmc_core/critical_error_handler.h:43)"]
#[derive(Clone, Debug, Default)]
pub struct ccritical_error_handler {
    pub observed_condition_variables: Vec<usize>,
    pub handled_errors: Vec<String>,
}

#[doc = "Original struct: CKMCQueues (KMC/kmc_core/develop.h:11)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcqueues {
    pub bd: cbin_desc,
}

#[doc = "Original struct: CKMCParams (KMC/kmc_core/develop.h:12)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcparams {
    pub max_x: u32,
    pub kmer_len: u32,
    pub cutoff_min: u32,
    pub cutoff_max: i64,
    pub counter_max: i64,
    pub lut_prefix_len: u32,
}

#[doc = "Original class: CThreadExceptionCollector (KMC/kmc_core/exception_aware_thread.h:8)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_exception_collector {
    pub collected_exceptions: Vec<String>,
}

#[doc = "Original class: CExceptionAwareThread (KMC/kmc_core/exception_aware_thread.h:36)"]
#[derive(Clone, Debug, Default)]
pub struct cexception_aware_thread {
    pub details: Option<details>,
    pub joined: bool,
}

#[doc = "Original struct: Details (KMC/kmc_core/exception_aware_thread.h:38)"]
#[derive(Clone, Debug, Default)]
pub struct details {
    pub fun_started: bool,
    pub fun_finished: bool,
    pub collected_exception: Option<String>,
    pub canceled: bool,
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::CThrowingOnCancelConditionVariable (KMC/kmc_core/critical_error_handler.h:82)"]
pub fn cthrowing_on_cancel_condition_variable_cthrowing_on_cancel_condition_variable(
    handler: &mut ccritical_error_handler,
) -> cthrowing_on_cancel_condition_variable {
    let cv = cthrowing_on_cancel_condition_variable {
        registered: true,
        ..cthrowing_on_cancel_condition_variable::default()
    };
    ccritical_error_handler_register_condition_variable(handler, &cv);
    cv
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::~CThrowingOnCancelConditionVariable (KMC/kmc_core/critical_error_handler.h:87)"]
pub fn cthrowing_on_cancel_condition_variable_destructor_cthrowing_on_cancel_condition_variable(
    cv: &mut cthrowing_on_cancel_condition_variable,
    handler: &mut ccritical_error_handler,
) {
    ccritical_error_handler_unregister_condition_variable(handler, cv);
    cv.registered = false;
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::wait (KMC/kmc_core/critical_error_handler.h:16)"]
pub fn cthrowing_on_cancel_condition_variable_wait(
    cv: &cthrowing_on_cancel_condition_variable,
    predicate_result: bool,
) -> Result<bool, cthread_cancellation_exception> {
    if cv.canceled {
        Err(cthread_cancellation_exception {})
    } else {
        Ok(predicate_result)
    }
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::notify_all (KMC/kmc_core/critical_error_handler.h:27)"]
pub fn cthrowing_on_cancel_condition_variable_notify_all(
    cv: &mut cthrowing_on_cancel_condition_variable,
) {
    cv.notify_all_count = cv.notify_all_count.wrapping_add(1);
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::notify_one (KMC/kmc_core/critical_error_handler.h:32)"]
pub fn cthrowing_on_cancel_condition_variable_notify_one(
    cv: &mut cthrowing_on_cancel_condition_variable,
) {
    cv.notify_one_count = cv.notify_one_count.wrapping_add(1);
}

#[doc = "Original function: CThrowingOnCancelConditionVariable::CancelAllThreads (KMC/kmc_core/critical_error_handler.h:37)"]
pub fn cthrowing_on_cancel_condition_variable_cancel_all_threads(
    cv: &mut cthrowing_on_cancel_condition_variable,
) {
    cv.canceled = true;
    cthrowing_on_cancel_condition_variable_notify_all(cv);
}

#[doc = "Original function: CCriticalErrorHandler::cancelAllThreads (KMC/kmc_core/critical_error_handler.h:49)"]
pub fn ccritical_error_handler_cancel_all_threads(handler: &mut ccritical_error_handler) {
    handler.observed_condition_variables.clear();
}

#[doc = "Original function: CCriticalErrorHandler::Inst (KMC/kmc_core/critical_error_handler.h:55)"]
pub fn ccritical_error_handler_inst() -> ccritical_error_handler {
    ccritical_error_handler::default()
}

#[doc = "Original function: CCriticalErrorHandler::RegisterConditionVariable (KMC/kmc_core/critical_error_handler.h:61)"]
pub fn ccritical_error_handler_register_condition_variable(
    handler: &mut ccritical_error_handler,
    cv: &cthrowing_on_cancel_condition_variable,
) {
    let addr = cv as *const _ as usize;
    if !handler.observed_condition_variables.contains(&addr) {
        handler.observed_condition_variables.push(addr);
    }
}

#[doc = "Original function: CCriticalErrorHandler::UnregisterConditionVariable (KMC/kmc_core/critical_error_handler.h:67)"]
pub fn ccritical_error_handler_unregister_condition_variable(
    handler: &mut ccritical_error_handler,
    cv: &cthrowing_on_cancel_condition_variable,
) {
    let addr = cv as *const _ as usize;
    handler
        .observed_condition_variables
        .retain(|observed| *observed != addr);
}

#[doc = "Original function: CCriticalErrorHandler::HandleCriticalError (KMC/kmc_core/critical_error_handler.h:73)"]
pub fn ccritical_error_handler_handle_critical_error(
    handler: &mut ccritical_error_handler,
    msg: &str,
) -> Result<(), String> {
    ccritical_error_handler_cancel_all_threads(handler);
    handler.handled_errors.push(msg.to_string());
    Err(msg.to_string())
}

#[doc = "Original function: CThreadExceptionCollector::Inst (KMC/kmc_core/exception_aware_thread.h:13)"]
pub fn cthread_exception_collector_inst() -> cthread_exception_collector {
    cthread_exception_collector::default()
}

#[doc = "Original function: CThreadExceptionCollector::CollectException (KMC/kmc_core/exception_aware_thread.h:19)"]
pub fn cthread_exception_collector_collect_exception(
    collector: &mut cthread_exception_collector,
    exc_ptr: String,
) {
    collector.collected_exceptions.push(exc_ptr);
}

#[doc = "Original function: CThreadExceptionCollector::RethrowIfAnyException (KMC/kmc_core/exception_aware_thread.h:25)"]
pub fn cthread_exception_collector_rethrow_if_any_exception(
    collector: &mut cthread_exception_collector,
) -> Result<(), String> {
    if collector.collected_exceptions.is_empty() {
        Ok(())
    } else {
        let first_exception = collector.collected_exceptions.remove(0);
        collector.collected_exceptions.clear();
        Err(first_exception)
    }
}

#[doc = "Original function: CExceptionAwareThread::Details::Details (KMC/kmc_core/exception_aware_thread.h:43)"]
pub fn details_details(result: Result<(), String>) -> details {
    match result {
        Ok(()) => details {
            fun_started: true,
            fun_finished: true,
            ..details::default()
        },
        Err(msg) if msg == "CThreadCancellationException" => details {
            fun_started: true,
            fun_finished: false,
            canceled: true,
            ..details::default()
        },
        Err(msg) => details {
            fun_started: true,
            fun_finished: false,
            collected_exception: Some(msg),
            ..details::default()
        },
    }
}

#[doc = "Original function: CExceptionAwareThread::CExceptionAwareThread (KMC/kmc_core/exception_aware_thread.h:67)"]
pub fn cexception_aware_thread_cexception_aware_thread() -> cexception_aware_thread {
    cexception_aware_thread::default()
}

#[doc = "Original function: CExceptionAwareThread::CExceptionAwareThread (KMC/kmc_core/exception_aware_thread.h:74)"]
pub fn cexception_aware_thread_cexception_aware_thread_f5d4a8a1(
    result: Result<(), String>,
    collector: &mut cthread_exception_collector,
) -> cexception_aware_thread {
    let details = details_details(result);
    if let Some(exc) = details.collected_exception.clone() {
        cthread_exception_collector_collect_exception(collector, exc);
    }
    cexception_aware_thread {
        details: Some(details),
        joined: false,
    }
}

#[doc = "Original function: CExceptionAwareThread::join (KMC/kmc_core/exception_aware_thread.h:80)"]
pub fn cexception_aware_thread_join(thread: &mut cexception_aware_thread) {
    thread.joined = true;
}

#[doc = "Original function: CExceptionAwareThread::~CExceptionAwareThread (KMC/kmc_core/exception_aware_thread.h:85)"]
pub fn cexception_aware_thread_destructor_cexception_aware_thread(
    thread: &mut cexception_aware_thread,
) {
    if thread.details.is_some() {
        cexception_aware_thread_join(thread);
    }
}

#[derive(Debug)]
enum cfastq_reader_stream {
    Plain(cbinary_raw_input),
    Gzip(Option<GzDecoder<cbinary_raw_input>>),
}

// The BufRead adapter gives flate2 the same ownership of an input pack that
// zlib's next_in has in CFastqReaderDataSrc. It never reads across FilePart::End.
#[derive(Debug, Default)]
struct cbinary_raw_input {
    queue: cbinary_pack_queue,
    buffer: Vec<u8>,
    size: usize,
    position: usize,
    compression_type: CompressionType,
    last_in_file: bool,
    queue_closed: bool,
}

impl Read for cbinary_raw_input {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        let bytes = self.fill_buf()?;
        let len = out.len().min(bytes.len());
        out[..len].copy_from_slice(&bytes[..len]);
        self.consume(len);
        Ok(len)
    }
}

impl BufRead for cbinary_raw_input {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.position == self.size
            && !self.last_in_file
            && !self.queue_closed
            && cfastq_reader_data_src_pop_pack(self)
        {}
        Ok(&self.buffer[self.position..self.size])
    }

    fn consume(&mut self, bytes: usize) {
        self.position += bytes;
    }
}

impl Drop for cbinary_raw_input {
    fn drop(&mut self) {
        self.queue.recycle(std::mem::take(&mut self.buffer));
    }
}

#[doc = "Original class: CFastqReaderDataSrc (KMC/kmc_core/fastq_reader.h:25)"]
#[derive(Debug, Default)]
pub struct cfastq_reader_data_src {
    queue: cbinary_pack_queue,
    pub in_progress: bool,
    pub end_reached: bool,
    stream: Option<cfastq_reader_stream>,
}

#[doc = "Original class: CFastqReader (KMC/kmc_core/fastq_reader.h:75)"]
#[derive(Debug, Default)]
pub struct cfastq_reader {
    pub input_file_name: String,
    pub file_type: InputType,
    pub kmer_len: i32,
    pub data_src: cfastq_reader_data_src,
    pub part_size: u64,
    pub part: Vec<u8>,
    pub part_filled: u64,
    pub long_read_in_progress: bool,
    pub contains_next_chromosome: bool,
    pub missing_eol_at_eof: u64,
    pub pushed_parts: Vec<(Vec<u8>, ReadType)>,
    pub bam_binary_parts_processed: u64,
    pub bam_splitter_parts_prepared: u64,
    pub bam_current_file_no: Option<u32>,
    bam_header: bam_header_reader,
    pub bam_prev_part_data: Vec<u8>,
    pub bam_prev_part_size: u64,
}

#[doc = "Original class: CWFastqReader (KMC/kmc_core/fastq_reader.h:151)"]
#[derive(Clone, Debug, Default)]
pub struct cwfastq_reader {
    pub part_size: u64,
    queue: cbinary_pack_queue,
    pub file_type: InputType,
    pub kmer_len: i32,
    pub pushed_parts: Vec<(Vec<u8>, ReadType)>,
    pub completed: bool,
}

#[doc = "Original class: CWStatsFastqReader (KMC/kmc_core/fastq_reader.h:178)"]
#[derive(Clone, Debug, Default)]
pub struct cwstats_fastq_reader {
    pub part_size: u64,
    queue: cbinary_pack_queue,
    pub file_type: InputType,
    pub kmer_len: i32,
    pub pushed_parts: Vec<(Vec<u8>, ReadType)>,
    pub completed: bool,
}

#[doc = "Original class: CRangeQueue (KMC/kmc_core/first_dispatch.h:26)"]
#[derive(Clone, Debug, Default)]
pub struct crange_queue {
    pub range_queue: Vec<(u64, u64, u32)>,
    pub cur_idx: u32,
    pub done: bool,
}

#[doc = "Original function: CRangeQueue::CRangeQueue (KMC/kmc_core/first_dispatch.h:34)"]
pub fn crange_queue_crange_queue(parts: u32, num_rec: u64) -> crange_queue {
    let mut range_queue = Vec::with_capacity(parts as usize);
    if parts == 0 {
        return crange_queue {
            done: true,
            ..crange_queue::default()
        };
    }
    let delta = num_rec / u64::from(parts);
    let smallest_fraction = 8;
    let start_size = delta / smallest_fraction;
    let step = (2 * smallest_fraction - 2) * delta / smallest_fraction / u64::from(parts);
    let mut cur_delta = start_size;
    let mut n1 = 0;
    for i in 0..parts {
        let mut n2 = n1 + cur_delta;
        cur_delta += step;
        if i == parts - 1 {
            n2 = num_rec;
        }
        range_queue.push((n1, n2, parts - i - 1));
        n1 = n2;
    }
    range_queue.reverse();
    crange_queue {
        range_queue,
        cur_idx: 0,
        done: false,
    }
}

#[doc = "Original function: CRangeQueue::get (KMC/kmc_core/first_dispatch.h:62)"]
pub fn crange_queue_get(
    queue: &mut crange_queue,
    n1: &mut u64,
    n2: &mut u64,
    part_id: &mut u32,
) -> bool {
    if queue.done {
        return false;
    }
    if let Some((next_n1, next_n2, next_part_id)) = queue.range_queue.get(queue.cur_idx as usize) {
        *n1 = *next_n1;
        *n2 = *next_n2;
        *part_id = *next_part_id;
        queue.cur_idx += 1;
        if queue.cur_idx as usize == queue.range_queue.len() {
            queue.done = true;
        }
        true
    } else {
        queue.done = true;
        false
    }
}

#[doc = "Original function: CRangeQueue::reset_indices (KMC/kmc_core/first_dispatch.h:88)"]
pub fn crange_queue_reset_indices(queue: &mut crange_queue) {
    queue.cur_idx = 0;
    queue.done = false;
}

#[doc = "Original struct: IntrCopy64 (KMC/kmc_core/intr_copy.h:51)"]
#[derive(Clone, Debug, Default)]
pub struct intr_copy64 {}

#[doc = "Original struct: IntrCopy128 (KMC/kmc_core/intr_copy.h:68)"]
#[derive(Clone, Debug, Default)]
pub struct intr_copy128 {}

#[doc = "Original struct: IntrCopy128 (KMC/kmc_core/intr_copy.h:81)"]
#[derive(Clone, Debug, Default)]
pub struct intr_copy128_b17ce980 {}

#[doc = "Original struct: IntrCopy128 (KMC/kmc_core/intr_copy.h:106)"]
#[derive(Clone, Debug, Default)]
pub struct intr_copy128_aa8bc777 {}

/// Byte-slice adapter for the public copy API.
pub fn intr_copy64fun(dest: &mut [u8], src: &[u8], size: u32) {
    let bytes = (size as usize).saturating_mul(8);
    let n = bytes.min(dest.len()).min(src.len());
    dest[..n].copy_from_slice(&src[..n]);
}

/// Byte-slice adapter for the public copy API.
pub fn intr_copy64_copy<const SIZE: usize>(dest: &mut [u8], src: &[u8]) {
    let bytes = SIZE.saturating_mul(8);
    let n = bytes.min(dest.len()).min(src.len());
    dest[..n].copy_from_slice(&src[..n]);
}

#[doc = "Original function: IntrCopy128::Copy (KMC/kmc_core/intr_copy.h:70)"]
pub fn intr_copy128_copy<const SIZE: usize, const MODE: usize>(
    _dest: &mut [u8],
    _src: &[u8],
    handler: &mut ccritical_error_handler,
) -> Result<(), String> {
    let _ = SIZE;
    let _ = MODE;
    ccritical_error_handler_handle_critical_error(handler, "IntrCopy error")
}

/// Byte-slice adapter for the public copy API.
pub fn intr_copy128_b17ce980_copy<const SIZE: usize>(dest: &mut [u8], src: &[u8]) {
    let bytes = SIZE.saturating_mul(16);
    let n = bytes.min(dest.len()).min(src.len());
    dest[..n].copy_from_slice(&src[..n]);
}

/// Byte-slice adapter for the public copy API.
pub fn intr_copy128_aa8bc777_copy<const SIZE: usize>(dest: &mut [u8], src: &[u8]) {
    let bytes = SIZE.saturating_mul(16);
    let n = bytes.min(dest.len()).min(src.len());
    dest[..n].copy_from_slice(&src[..n]);
}

type packed_kmer_bin_part = (u32, Vec<u8>, Vec<(u64, u64)>, u32, u32, u32);

#[derive(Debug)]
pub struct ckmc_bin_part_pool {
    free: std::sync::Mutex<Vec<Vec<u8>>>,
    part_size: usize,
    limit: usize,
}

impl ckmc_bin_part_pool {
    fn take(&self) -> Vec<u8> {
        self.free.lock().unwrap().pop().unwrap_or_default()
    }

    fn recycle(&self, part: Vec<u8>) {
        if part.capacity() == self.part_size {
            let mut free = self.free.lock().unwrap();
            if free.len() < self.limit {
                free.push(part);
            }
        }
    }
}

#[doc = "Original class: CKmerBinCollector (KMC/kmc_core/kb_collector.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_bin_collector {
    pub expander_parts: Vec<(u64, u64)>,
    pub prev_n_plus_x_recs: u64,
    pub prev_pos: u64,
    pub bin_no: u32,
    pub kmer_len: u32,
    pub buffer: Vec<u8>,
    pub pmm_bins: Option<std::sync::Arc<ckmc_bin_part_pool>>,
    pub bin_part_queue: Option<std::sync::mpsc::SyncSender<cbin_part_queue_entry>>,
    pub bd: Option<std::sync::Arc<std::sync::Mutex<cbin_desc>>>,
    pub queue_closed: bool,
    pub buffer_size: u32,
    pub buffer_pos: u32,
    pub super_kmer_no: u32,
    pub n_recs: u32,
    pub n_plus_x_recs: u32,
    pub n_super_kmers: u32,
    pub max_x: u32,
    pub kmer_bytes: u32,
    pub both_strands: bool,
    pub flushed_parts: Vec<packed_kmer_bin_part>,
}

type compacted_kmer_bin = (i32, Vec<u8>, Vec<(u64, u64)>, Vec<u8>, u64, u64, u64, u64);

#[doc = "Original class: CKmerBinCompleter (KMC/kmc_core/kb_completer.h:28)"]
#[derive(Debug, Default)]
pub struct ckmer_bin_completer {
    pub file_name: String,
    pub kmer_file_name: String,
    pub lut_file_name: String,
    pub n_unique: u64,
    pub n_cutoff_min: u64,
    pub n_cutoff_max: u64,
    pub n_total: u64,
    pub n_recs: u64,
    pub lut_pos: u32,
    pub sig_map_size: u32,
    pub sig_map: Vec<u32>,
    pub counter_size: u64,
    pub use_strict_mem: bool,
    pub lut_prefix_len: u32,
    pub kmer_t_size: u32,
    pub cutoff_min: u32,
    pub cutoff_max: u32,
    pub counter_max: u32,
    pub kmer_len: i32,
    pub signature_len: i32,
    pub both_strands: bool,
    pub without_output: bool,
    pub output_type: OutputType,
    pub s_mapper: csignature_mapper,
    pub ready_bins: Vec<compacted_kmer_bin>,
    pub strict_bins: Vec<(i32, Vec<u8>, Vec<u8>, u64, u64, u64, u64, bool)>,
    pub out_kmer: Vec<u8>,
    pub out_lut: Vec<u8>,
    out_files: Option<(std::io::BufWriter<File>, std::io::BufWriter<File>)>,
    bin_signatures: Vec<Vec<usize>>,
    pub kff_writer_path: Option<String>,
    pub kff_writer: Option<ckffwriter>,
    pub stage2_initialized: bool,
}

#[doc = "Original class: CWKmerBinCompleter (KMC/kmc_core/kb_completer.h:76)"]
#[derive(Debug, Default)]
pub struct cwkmer_bin_completer {
    pub kbc: Option<ckmer_bin_completer>,
}

impl Drop for ckmer_bin_completer {
    fn drop(&mut self) {
        if let Some(mut writer) = self.kff_writer.take() {
            let _ = ckffwriter_destructor_ckffwriter(&mut writer);
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum OutputType {
    #[default]
    KMC,
    KFF,
}

#[doc = "Original class: CSmallKCompleter (KMC/kmc_core/kb_completer.h:92)"]
#[derive(Clone, Debug, Default)]
pub struct csmall_kcompleter {
    pub n_unique: u64,
    pub n_cutoff_min: u64,
    pub n_cutoff_max: u64,
    pub lut_prefix_len: u32,
    pub cutoff_max: u64,
    pub counter_max: u64,
    pub cutoff_min: u32,
    pub kmer_len: u32,
    pub mem_tot_small_k_completer: i64,
    pub output_file_name: String,
    pub both_strands: bool,
    pub without_output: bool,
    pub output_type: OutputType,
    pub out_pre: Vec<u8>,
    pub out_suf: Vec<u8>,
    pub kff_writer_path: Option<String>,
}

#[doc = "Original class: CKmerBinReader (KMC/kmc_core/kb_reader.h:31)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_bin_reader {}

#[doc = "Original class: CWKmerBinReader (KMC/kmc_core/kb_reader.h:232)"]
#[derive(Clone, Debug, Default)]
pub struct cwkmer_bin_reader {}

#[doc = "Original class: CExpandThread (KMC/kmc_core/kb_sorter.h:37)"]
#[derive(Clone, Debug, Default)]
pub struct cexpand_thread {}

#[doc = "Original class: CKmerBinSorter (KMC/kmc_core/kb_sorter.h:42)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_bin_sorter {
    pub kmer_len: u32,
    pub max_x: u32,
    pub both_strands: bool,
    lut_prefix_len: u32,
    cutoff_min: u32,
    cutoff_max: u32,
    counter_max: u32,
    without_output: bool,
    output_type: OutputType,
    n_sorting_threads: u32,
    sort_function: radix_sort_function,
}

#[doc = "Original class: CExpanderPackQueue (KMC/kmc_core/kb_sorter.h:130)"]
#[derive(Clone, Debug, Default)]
pub struct cexpander_pack_queue {
    packs: std::collections::VecDeque<(u64, u64)>,
    input_start: u64,
    output_start: u64,
}

#[doc = "Original class: CExpandThread (KMC/kmc_core/kb_sorter.h:522)"]
#[derive(Clone, Debug, Default)]
pub struct cexpand_thread_238d52b3 {}

#[doc = "Original class: CWKmerBinSorter (KMC/kmc_core/kb_sorter.h:1298)"]
#[derive(Clone, Debug, Default)]
pub struct cwkmer_bin_sorter {}

#[doc = "Original class: CKmerBinStorer (KMC/kmc_core/kb_storer.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_bin_storer {
    pub total_size: u64,
    pub working_directory: String,
    pub n_bins: usize,
    pub buffer_size_bytes: u64,
    pub max_mem_buffer: u64,
    pub max_mem_single_package: u64,
    pub buf_sizes: Vec<u64>,
    pub max_buf_size: u64,
    pub max_buf_size_id: u32,
    pub buffer: Vec<Vec<Vec<u8>>>,
    pub opened_files: Vec<String>,
    pub input_queue: Vec<(u32, Vec<u8>)>,
    pub completed: bool,
    pub tmp_files_owner: std::sync::Arc<std::sync::Mutex<ctmp_files_owner>>,
    pub epd: cexpander_pack_desc,
    pub bd: Option<std::sync::Arc<std::sync::Mutex<cbin_desc>>>,
    pub pmm_bins: Option<std::sync::Arc<ckmc_bin_part_pool>>,
}

#[doc = "Original class: CWKmerBinStorer (KMC/kmc_core/kb_storer.h:76)"]
#[derive(Clone, Debug, Default)]
pub struct cwkmer_bin_storer {
    pub kbs: ckmer_bin_storer,
}

#[doc = "Original class: CKFFWriter (KMC/kmc_core/kff_writer.h:17)"]
#[derive(Debug, Default)]
pub struct ckffwriter {
    pub file: Option<File>,
    pub k: u64,
    pub counter_size: u64,
    pub min_count: u64,
    pub max_count: u64,
    pub index: Vec<i64>,
    pub cur_file_size: u64,
    pub section_part_state: section_part_state,
}

#[doc = "Original struct: SectionPartState (KMC/kmc_core/kff_writer.h:36)"]
#[derive(Clone, Debug, Default)]
pub struct section_part_state {
    pub where_to_store_nb_recs: u64,
    pub nb_recs: u64,
}

#[doc = "Original class: CKMC (KMC/kmc_core/kmc.h:52)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc {
    pub stage1_was_called: bool,
    pub selected_kmer_len: Option<u32>,
    pub last_stage1_results: stage1_results,
    pub small_k: Vec<cwsmall_ksplitter>,
    pub small_k_memory: i64,
    pub only_estimating_histogram: bool,
    pub both_strands: bool,
    pub verbose: bool,
    pub bin_storage: Option<std::sync::Arc<ckmc_bin_storage>>,
}

#[doc = "Original class: CApplication (KMC/kmc_core/kmc_runner.cpp:25)"]
#[derive(Clone, Debug, Default)]
pub struct capplication_core {
    pub app_1: Option<Box<capplication_core>>,
    pub kmc: Option<ckmc>,
    pub p_k: u32,
    pub is_selected: bool,
}

#[doc = "Original class: CApplication<1> (KMC/kmc_core/kmc_runner.cpp:63)"]
#[derive(Clone, Debug, Default)]
pub struct capplication_core_1 {
    pub kmc: Option<ckmc>,
    pub p_k: u32,
    pub is_selected: bool,
}

#[doc = "Original class: RunnerImpl (KMC/kmc_core/kmc_runner.cpp:405)"]
#[derive(Clone, Debug, Default)]
pub struct runner_impl {
    pub app: Option<capplication_core>,
    pub stage1_was_called: bool,
    pub selected_kmer_len: Option<u32>,
    pub last_stage1_results: stage1_results,
}

#[doc = "Original class: IPercentProgressObserver (KMC/kmc_core/kmc_runner.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct ipercent_progress_observer {}

#[doc = "Original class: IProgressObserver (KMC/kmc_core/kmc_runner.h:33)"]
#[derive(Clone, Debug, Default)]
pub struct iprogress_observer {}

#[doc = "Original class: ILogger (KMC/kmc_core/kmc_runner.h:42)"]
#[derive(Clone, Debug, Default)]
pub struct ilogger {}

#[doc = "Original class: CerrPercentProgressObserver (KMC/kmc_core/kmc_runner.h:49)"]
#[derive(Clone, Debug, Default)]
pub struct cerr_percent_progress_observer {
    pub label: String,
}

#[doc = "Original class: NullPercentProgressObserver (KMC/kmc_core/kmc_runner.h:57)"]
#[derive(Clone, Debug, Default)]
pub struct null_percent_progress_observer {}

#[doc = "Original class: CerrProgressObserver (KMC/kmc_core/kmc_runner.h:64)"]
#[derive(Clone, Debug, Default)]
pub struct cerr_progress_observer {}

#[doc = "Original class: NullProgressObserver (KMC/kmc_core/kmc_runner.h:72)"]
#[derive(Clone, Debug, Default)]
pub struct null_progress_observer {}

#[doc = "Original class: NullLogger (KMC/kmc_core/kmc_runner.h:80)"]
#[derive(Clone, Debug, Default)]
pub struct null_logger {}

#[doc = "Original class: CerrVerboseLogger (KMC/kmc_core/kmc_runner.h:85)"]
#[derive(Clone, Debug, Default)]
pub struct cerr_verbose_logger {}

#[doc = "Original class: CerrWarningLogger: (KMC/kmc_core/kmc_runner.h:90)"]
#[derive(Clone, Debug, Default)]
pub struct cerr_warning_logger {}

#[doc = "Original class: Stage1Params (KMC/kmc_core/kmc_runner.h:100)"]
#[derive(Clone, Debug)]
pub struct stage1_params {
    pub input_files: Vec<String>,
    pub tmp_path: String,
    pub kmer_len: u32,
    pub n_threads: u32,
    pub max_ram_gb: u32,
    pub signature_len: u32,
    pub homopolymer_compressed: bool,
    pub input_file_type: InputFileType,
    pub canonical_kmers: bool,
    pub ram_only_mode: bool,
    pub n_bins: u32,
    pub n_readers: u32,
    pub n_splitters: u32,
    pub estimate_histogram_cfg: EstimateHistogramCfg,
    pub develop_verbose: bool,
    pub verbose_logger_set: bool,
    pub percent_progress_observer_set: bool,
    pub warnings_logger_set: bool,
    pub progress_observer_set: bool,
}

impl Default for stage1_params {
    fn default() -> Self {
        Self {
            input_files: Vec::new(),
            tmp_path: ".".to_string(),
            kmer_len: 25,
            n_threads: std::thread::available_parallelism()
                .map(|n| n.get() as u32)
                .unwrap_or(1),
            max_ram_gb: 12,
            signature_len: 9,
            homopolymer_compressed: false,
            input_file_type: InputFileType::Fastq,
            canonical_kmers: true,
            ram_only_mode: false,
            n_bins: 512,
            n_readers: 0,
            n_splitters: 0,
            estimate_histogram_cfg: EstimateHistogramCfg::DontEstimate,
            develop_verbose: false,
            verbose_logger_set: false,
            percent_progress_observer_set: false,
            warnings_logger_set: false,
            progress_observer_set: false,
        }
    }
}

#[doc = "Original class: Stage2Params (KMC/kmc_core/kmc_runner.h:179)"]
#[derive(Clone, Debug)]
pub struct stage2_params {
    pub max_ram_gb: u32,
    pub n_threads: u32,
    pub strict_memory_mode: bool,
    pub cutoff_min: u64,
    pub counter_max: u64,
    pub cutoff_max: u64,
    pub output_file_name: String,
    pub output_file_type: OutputFileType,
    pub without_output: bool,
    pub strict_memory_nsorting_threads_per_sorters: u32,
    pub strict_memory_nuncompactors: u32,
    pub strict_memory_nmergers: u32,
}

impl Default for stage2_params {
    fn default() -> Self {
        Self {
            max_ram_gb: 12,
            n_threads: std::thread::available_parallelism()
                .map(|n| n.get() as u32)
                .unwrap_or(1),
            strict_memory_mode: false,
            cutoff_min: 2,
            counter_max: 255,
            cutoff_max: 1_000_000_000,
            output_file_name: String::new(),
            output_file_type: OutputFileType::Kmc,
            without_output: false,
            strict_memory_nsorting_threads_per_sorters: 0,
            strict_memory_nuncompactors: 0,
            strict_memory_nmergers: 0,
        }
    }
}

#[doc = "Original struct: Stage1Results (KMC/kmc_core/kmc_runner.h:223)"]
#[derive(Clone, Debug, Default)]
pub struct stage1_results {
    pub time: f64,
    pub n_seqences: u64,
    pub was_small_kopt_used: bool,
    pub n_total_super_kmers: u64,
    pub tmp_size: u64,
    pub estimated_histogram: Vec<u64>,
}

#[doc = "Original struct: Stage2Results (KMC/kmc_core/kmc_runner.h:233)"]
#[derive(Clone, Debug, Default)]
pub struct stage2_results {
    pub time: f64,
    pub time_strict_mem: f64,
    pub tmp_size_strict_memory: u64,
    pub max_disk_usage: u64,
    pub n_below_cutoff_min: u64,
    pub n_above_cutoff_max: u64,
    pub n_total_kmers: u64,
    pub n_unique_kmers: u64,
}

#[doc = "Original class: Runner (KMC/kmc_core/kmc_runner.h:246)"]
#[derive(Clone, Debug, Default)]
pub struct runner {
    pub p_impl: runner_impl,
}

#[doc = "Original class: RunnerImpl (KMC/kmc_core/kmc_runner.h:248)"]
#[derive(Clone, Debug, Default)]
pub struct runner_impl_fc758c89 {
    pub stage1_was_called: bool,
    pub selected_kmer_len: Option<u32>,
}

#[doc = "Original struct: CfgConsts (KMC/kmc_core/kmc_runner.h:257)"]
#[derive(Clone, Debug)]
pub struct cfg_consts {
    pub kmc_ver: String,
    pub kmc_date: String,
    pub min_k: u32,
    pub max_k: u32,
}

impl Default for cfg_consts {
    fn default() -> Self {
        Self {
            kmc_ver: KMC_VER.to_string(),
            kmc_date: KMC_DATE.to_string(),
            min_k: MIN_K,
            max_k: MAX_K,
        }
    }
}

#[doc = "Original struct: CKmer (KMC/kmc_core/kmer.h:22)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer {
    pub data: Vec<u64>,
    pub kmer_size: u32,
}

// CKmer<SIZE> uses inline words in the counting sorter. The runtime-sized
// record also implements these operations for the strict-memory path.
#[doc(hidden)]
pub trait bin_kmer: Clone + Send + Sync {
    fn zero(words: u32) -> Self;
    fn words(&self) -> &[u64];
    fn words_mut(&mut self) -> &mut [u64];

    fn scratch(words: u32) -> Self {
        Self::zero(words)
    }

    #[inline]
    fn scatter_to(&mut self, destination: &mut Self) {
        std::mem::swap(self, destination);
    }

    fn flat_words(_records: &mut [Self]) -> Option<&mut [u64]> {
        None
    }

    fn small_sort_insert<const GAP: usize>(records: &mut [Self], i: usize) {
        let mut j = i;
        while j >= GAP && records[i].compare(&records[j - GAP]).is_lt() {
            j -= GAP;
        }
        if GAP == 1 {
            records[j..=i].rotate_right(1);
        } else {
            let mut position = i;
            while position != j {
                records.swap(position, position - GAP);
                position -= GAP;
            }
        }
    }

    #[inline]
    fn set_2bits(&mut self, symbol: u64, bit: u32) {
        let word = &mut self.words_mut()[(bit / 64) as usize];
        *word = word.wrapping_add(symbol << (bit % 64));
    }

    #[inline]
    fn get_2bits(&self, bit: u32) -> u8 {
        ((self.words()[(bit / 64) as usize] >> (bit % 64)) & 3) as u8
    }

    #[inline]
    fn byte(&self, byte: u32) -> u8 {
        (self.words()[(byte / 8) as usize] >> (8 * (byte % 8))) as u8
    }

    #[inline]
    fn prefix(&self, bit: u32) -> u64 {
        let words = self.words();
        let index = (bit / 64) as usize;
        let shift = bit % 64;
        let high = if shift != 0 && index + 1 < words.len() {
            words[index + 1] << (64 - shift)
        } else {
            0
        };
        (words.get(index).copied().unwrap_or(0) >> shift) | high
    }

    #[inline]
    fn shl_insert(&mut self, symbol: u64) {
        let words = self.words_mut();
        for i in (1..words.len()).rev() {
            words[i] = (words[i] << 2) | (words[i - 1] >> 62);
        }
        words[0] = (words[0] << 2) | symbol;
    }

    #[inline]
    fn shr_insert(&mut self, symbol: u64, bit: u32) {
        let words = self.words_mut();
        for i in 0..words.len() - 1 {
            words[i] = (words[i] >> 2) | (words[i + 1] << 62);
        }
        *words.last_mut().unwrap() >>= 2;
        self.set_2bits(symbol, bit);
    }

    #[inline]
    fn mask(&mut self, mask: &Self) {
        for (word, &mask) in self.words_mut().iter_mut().zip(mask.words()) {
            *word &= mask;
        }
    }

    #[inline]
    fn set_n_1(&mut self, bits: u32) {
        for (index, word) in self.words_mut().iter_mut().enumerate() {
            let width = bits.saturating_sub(index as u32 * 64).min(64);
            *word = u64::MAX.checked_shr(64 - width).unwrap_or(0);
        }
    }

    #[inline]
    fn from_kxmer(&mut self, source: &Self, symbols: u32, mask: &Self) {
        let shift = 2 * symbols;
        let source = source.words();
        for (i, (word, &mask)) in self.words_mut().iter_mut().zip(mask.words()).enumerate() {
            let high = if shift != 0 && i + 1 < source.len() {
                source[i + 1] << (64 - shift)
            } else {
                0
            };
            *word = ((source[i] >> shift) | high) & mask;
        }
    }

    #[inline]
    fn compare(&self, other: &Self) -> std::cmp::Ordering {
        self.words().iter().rev().cmp(other.words().iter().rev())
    }
}

impl bin_kmer for ckmer {
    fn scratch(_words: u32) -> Self {
        Self::default()
    }

    fn byte(&self, byte: u32) -> u8 {
        ckmer_get_byte(self, byte)
    }

    fn zero(words: u32) -> Self {
        ckmer_ckmer(words)
    }

    fn words(&self) -> &[u64] {
        &self.data
    }

    fn words_mut(&mut self) -> &mut [u64] {
        &mut self.data
    }
}

impl<const WORDS: usize> bin_kmer for [u64; WORDS] {
    // Packed records are copied into radix scratch, as with CKmer<SIZE> in C++.
    #[inline]
    fn scatter_to(&mut self, destination: &mut Self) {
        *destination = *self;
    }

    fn flat_words(records: &mut [Self]) -> Option<&mut [u64]> {
        Some(records.as_flattened_mut())
    }

    #[inline]
    fn small_sort_insert<const GAP: usize>(records: &mut [Self], i: usize) {
        let value = records[i];
        let mut j = i;
        while j >= GAP && value.compare(&records[j - GAP]).is_lt() {
            records[j] = records[j - GAP];
            j -= GAP;
        }
        records[j] = value;
    }

    fn zero(words: u32) -> Self {
        debug_assert_eq!(WORDS, words as usize);
        [0; WORDS]
    }

    fn words(&self) -> &[u64] {
        self
    }

    fn words_mut(&mut self) -> &mut [u64] {
        self
    }
}

#[doc = "Original class: CKXmerSet (KMC/kmc_core/kxmer_set.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct ckxmer_set {
    pub kmer_len: u32,
}

#[doc = "Original struct: Range (KMC/kmc_core/kxmer_set.h:26)"]
#[derive(Clone, Debug, Default)]
pub struct range {
    pub value: bool,
}

#[doc = "Original struct: ParentFinder (KMC/kmc_core/kxmer_set.h:29)"]
#[derive(Clone, Debug, Default)]
pub struct parent_finder {}

#[doc = "Original struct: ParentFinder (KMC/kmc_core/kxmer_set.h:35)"]
#[derive(Clone, Debug, Default)]
pub struct parent_finder_86e58e6d {}

#[doc = "Original struct: ParentFinder (KMC/kmc_core/kxmer_set.h:60)"]
#[derive(Clone, Debug, Default)]
pub struct parent_finder_28d3c763 {}

#[doc = "Original struct: ParentFinder (KMC/kmc_core/kxmer_set.h:74)"]
#[derive(Clone, Debug, Default)]
pub struct parent_finder_1fd68675 {}

#[doc = "Original class: CKXmerSet (KMC/kmc_core/kxmer_set.h:83)"]
#[derive(Clone, Debug, Default)]
pub struct ckxmer_set_66a025fb<K = ckmer, B = Vec<K>> {
    pub data_desc: Vec<(u64, u64, u32)>,
    pub data: Vec<(K, u32)>,
    pub pos: u32,
    pub desc_pos: u32,
    pub mask: K,
    pub buffer: B,
}

#[doc = "Original struct: SubArrayDesc (KMC/kmc_core/kxmer_set.h:168)"]
#[derive(Clone, Debug, Default)]
pub struct sub_array_desc {
    pub start: u64,
    pub end: u64,
    pub shr: u32,
    pub counters_sum: u64,
}

#[doc = "Original class: CSubArrayDescGenerator (KMC/kmc_core/kxmer_set.h:176)"]
#[derive(Clone, Debug, Default)]
pub struct csub_array_desc_generator {
    pub kmer_len: u32,
    pub n_parts: u32,
    pub parts_left: u32,
    pub data: std::collections::VecDeque<Vec<sub_array_desc>>,
    pub out_start: u64,
    pub cutoff_min: u32,
    pub rec_len: u32,
    pub cumsum: Vec<u64>,
    pub kxmer_counters: Vec<u32>,
}

#[doc = "Original class: CLutUpdater (KMC/kmc_core/kxmer_set.h:317)"]
#[derive(Clone, Debug, Default)]
pub struct clut_updater {
    pub lut: Vec<u64>,
}

#[doc = "Original class: CKXmerMerger (KMC/kmc_core/kxmer_set.h:333)"]
#[derive(Clone, Debug, Default)]
pub struct ckxmer_merger {
    pub sub_array_descs: Vec<sub_array_desc>,
    pub sub_array_desc_generator: csub_array_desc_generator,
    pub lut_updater: clut_updater,
    pub n_total: u64,
    pub n_unique: u64,
    pub n_cutoff_min: u64,
    pub n_cutoff_max: u64,
    pub buffer: Vec<ckmer>,
    pub kxmer_counters: Vec<u32>,
    pub cutoff_min: u32,
    pub cutoff_max: u32,
    pub counter_max: u32,
    pub kmer_len: u32,
    pub kxmer_set: ckxmer_set_66a025fb,
    pub lut: Vec<u64>,
    pub counter_size: u32,
    pub lut_prefix_len: i32,
    pub out_buffer: Vec<u8>,
    pub without_output: bool,
    pub output_type: OutputType,
    pub packs: Vec<(u64, u64)>,
}

#[doc = "Original class: CKXmerSetMultiThreaded (KMC/kmc_core/kxmer_set.h:585)"]
#[derive(Clone, Debug, Default)]
pub struct ckxmer_set_multi_threaded {
    pub sub_array_descs: Vec<sub_array_desc>,
    pub buffer: Vec<ckmer>,
    pub kxmer_counters: Vec<u32>,
    pub n_kxmer_counters: u64,
    pub cutoff_min: u32,
    pub cutoff_max: u32,
    pub counter_max: u32,
    pub kmer_len: u32,
    pub lut_prefix_len: i32,
    pub lut: Vec<u64>,
    pub out_buffer: Vec<u8>,
    pub n_threads: u32,
    pub n_unique: u64,
    pub n_cutoff_min: u64,
    pub n_cutoff_max: u64,
    pub n_total: u64,
    pub output_packs_desc: Vec<(u64, u64)>,
}

#[doc = "Original class: CMemDiskFile (KMC/kmc_core/mem_disk_file.h:24)"]
#[derive(Debug, Default)]
pub struct cmem_disk_file {
    pub memory_mode: bool,
    pub file: Option<File>,
    pub container: Vec<Vec<u8>>,
    pub name: String,
    pub read_pos: usize,
}

#[doc = "Original struct: uint_ (KMC/kmc_core/meta_oper.h:17)"]
#[derive(Clone, Debug, Default)]
pub struct uint {}

#[doc = "Original struct: CKMCParams (KMC/kmc_core/params.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcparams_c3e382b0 {}

#[doc = "Original struct: CKMCQueues (KMC/kmc_core/params.h:130)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcqueues_ae09088c {}

#[doc = "Original class: CPercentProgress (KMC/kmc_core/percent_progress.h:15)"]
#[derive(Clone, Debug, Default)]
pub struct cpercent_progress {
    pub curr_val: u64,
    pub max_val: u64,
    pub curr_percent: i32,
    pub show_progress: bool,
    pub label: String,
    pub progress_events: Vec<i32>,
}

#[doc = "Original class: CBinaryPackQueue (KMC/kmc_core/queues.h:42)"]
#[derive(Clone, Debug, Default)]
pub struct cbinary_pack_queue {
    inner: std::sync::Arc<(
        std::sync::Mutex<cbinary_pack_queue_state>,
        std::sync::Condvar,
    )>,
}

#[derive(Debug, Default)]
struct cbinary_pack_queue_state {
    q: std::collections::VecDeque<(cbinary_pack_data, FilePart, CompressionType)>,
    completed: bool,
    stop: bool,
    part_size: usize,
    unallocated_parts: usize,
    free: Vec<Vec<u8>>,
}

#[derive(Debug)]
pub struct cbinary_pack_data {
    buffer: Vec<u8>,
    size: usize,
}

impl From<Vec<u8>> for cbinary_pack_data {
    fn from(buffer: Vec<u8>) -> Self {
        let size = buffer.len();
        Self { buffer, size }
    }
}

impl cbinary_pack_queue {
    fn with_raw_buffers(part_size: usize) -> Self {
        let queue = Self::default();
        {
            let mut state = queue.inner.0.lock().unwrap();
            state.part_size = part_size;
            state.unallocated_parts = 3;
        }
        queue
    }

    fn reserve(&self) -> Option<Vec<u8>> {
        let (lock, changed) = &*self.inner;
        let state = changed
            .wait_while(lock.lock().unwrap(), |state| {
                !state.stop && state.free.is_empty() && state.unallocated_parts == 0
            })
            .unwrap();
        let mut state = state;
        if state.stop {
            return None;
        }
        let size = state.part_size;
        let Some(mut buffer) = state.free.pop() else {
            state.unallocated_parts -= 1;
            drop(state);
            return Some(vec![0; size]);
        };
        drop(state);
        buffer.resize(size, 0);
        Some(buffer)
    }

    fn recycle(&self, buffer: Vec<u8>) {
        let (lock, changed) = &*self.inner;
        let mut state = lock.lock().unwrap();
        if state.part_size != 0 && buffer.capacity() != 0 && !state.stop {
            state.free.push(buffer);
            changed.notify_all();
        }
    }
}

impl From<Vec<(Vec<u8>, FilePart, CompressionType)>> for cbinary_pack_queue {
    fn from(packs: Vec<(Vec<u8>, FilePart, CompressionType)>) -> Self {
        let queue = Self::default();
        for (data, part, mode) in packs {
            cbinary_pack_queue_push(&queue, data, part, mode);
        }
        cbinary_pack_queue_mark_completed(&queue);
        queue
    }
}

#[doc = "Original class: CMissingEOL_at_EOF_counter (KMC/kmc_core/queues.h:115)"]
#[derive(Clone, Debug, Default)]
pub struct cmissing_eol_at_eof_counter {
    pub n_missing: u32,
}

#[doc = "Original class: CInputFilesQueue (KMC/kmc_core/queues.h:141)"]
#[derive(Clone, Debug, Default)]
pub struct cinput_files_queue {
    pub q: std::collections::VecDeque<String>,
    pub is_completed: bool,
}

#[doc = "Original class: CPartQueue (KMC/kmc_core/queues.h:191)"]
#[derive(Clone, Debug, Default)]
pub struct cpart_queue {
    pub q: std::collections::VecDeque<(Vec<u8>, ReadType)>,
    pub n_readers: i32,
}

#[doc = "Original class: CStatsPartQueue (KMC/kmc_core/queues.h:252)"]
#[derive(Clone, Debug, Default)]
pub struct cstats_part_queue {
    pub q: std::collections::VecDeque<(Vec<u8>, ReadType)>,
    pub n_readers: i32,
    pub bytes_to_read: i64,
}

#[doc = "Original class: CBinPartQueue (KMC/kmc_core/queues.h:314)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_part_queue {
    pub q: std::collections::VecDeque<(i32, Vec<u8>, u32, u32, Vec<(u64, u64)>)>,
    pub n_writers: i32,
}

type cbin_part_queue_entry = (i32, Vec<u8>, u32, u32, Vec<(u64, u64)>);

#[doc = "Original class: CExpanderPackDesc (KMC/kmc_core/queues.h:376)"]
#[derive(Clone, Debug, Default)]
pub struct cexpander_pack_desc {
    pub data: Vec<Vec<(u64, u64)>>,
}

#[doc = "Original function: CBinaryPackQueue::push (KMC/kmc_core/queues.h:51)"]
pub fn cbinary_pack_queue_push(
    queue: &cbinary_pack_queue,
    data: impl Into<cbinary_pack_data>,
    file_part: FilePart,
    mode: CompressionType,
) -> bool {
    let (lock, changed) = &*queue.inner;
    let mut state = lock.lock().unwrap();
    if state.stop {
        return false;
    }
    state.q.push_back((data.into(), file_part, mode));
    changed.notify_all();
    true
}

#[doc = "Original function: CBinaryPackQueue::mark_completed (KMC/kmc_core/queues.h:63)"]
pub fn cbinary_pack_queue_mark_completed(queue: &cbinary_pack_queue) {
    let (lock, changed) = &*queue.inner;
    lock.lock().unwrap().completed = true;
    changed.notify_all();
}

#[doc = "Original function: CBinaryPackQueue::pop (KMC/kmc_core/queues.h:69)"]
pub fn cbinary_pack_queue_pop(
    queue: &cbinary_pack_queue,
) -> Option<(Vec<u8>, u64, FilePart, CompressionType)> {
    let (lock, changed) = &*queue.inner;
    let mut state = changed
        .wait_while(lock.lock().unwrap(), |state| {
            state.part_size != 0 && state.q.is_empty() && !state.completed && !state.stop
        })
        .unwrap();
    state
        .q
        .pop_front()
        .map(|(data, part, mode)| (data.buffer, data.size as u64, part, mode))
}

#[doc = "Original function: CBinaryPackQueue::peek_next_pack (KMC/kmc_core/queues.h:86)"]
fn cbinary_pack_queue_peek_next_pack_with<T>(
    queue: &cbinary_pack_queue,
    inspect: impl FnOnce(&[u8], u64, bool) -> T,
) -> Option<T> {
    let (lock, changed) = &*queue.inner;
    let state = changed
        .wait_while(lock.lock().unwrap(), |state| {
            state.part_size != 0 && state.q.is_empty() && !state.completed && !state.stop
        })
        .unwrap();
    state.q.front().map(|(data, part, _mode)| {
        inspect(
            &data.buffer[..data.size],
            data.size as u64,
            *part != FilePart::End,
        )
    })
}

pub fn cbinary_pack_queue_peek_next_pack(
    queue: &cbinary_pack_queue,
) -> Option<(Vec<u8>, u64, bool)> {
    cbinary_pack_queue_peek_next_pack_with(queue, |data, size, more| (data.to_vec(), size, more))
}

#[doc = "Original function: CBinaryPackQueue::is_next_last (KMC/kmc_core/queues.h:96)"]
pub fn cbinary_pack_queue_is_next_last(queue: &cbinary_pack_queue) -> bool {
    !cbinary_pack_queue_peek_next_pack_with(queue, |_, _, not_last| not_last).unwrap_or(false)
}

#[doc = "Original function: CBinaryPackQueue::ignore_rest (KMC/kmc_core/queues.h:106)"]
pub fn cbinary_pack_queue_ignore_rest(queue: &cbinary_pack_queue) {
    let (lock, changed) = &*queue.inner;
    lock.lock().unwrap().stop = true;
    changed.notify_all();
}

#[doc = "Original function: CMissingEOL_at_EOF_counter::CMissingEOL_at_EOF_counter (KMC/kmc_core/queues.h:121)"]
pub fn cmissing_eol_at_eof_counter_cmissing_eol_at_eof_counter() -> cmissing_eol_at_eof_counter {
    let mut counter = cmissing_eol_at_eof_counter::default();
    cmissing_eol_at_eof_counter_reset(&mut counter);
    counter
}

#[doc = "Original function: CMissingEOL_at_EOF_counter::Reset (KMC/kmc_core/queues.h:125)"]
pub fn cmissing_eol_at_eof_counter_reset(counter: &mut cmissing_eol_at_eof_counter) {
    counter.n_missing = 0;
}

#[doc = "Original function: CMissingEOL_at_EOF_counter::RegisterMissingEOL (KMC/kmc_core/queues.h:129)"]
pub fn cmissing_eol_at_eof_counter_register_missing_eol(counter: &mut cmissing_eol_at_eof_counter) {
    counter.n_missing = counter.n_missing.wrapping_add(1);
}

#[doc = "Original function: CMissingEOL_at_EOF_counter::Get (KMC/kmc_core/queues.h:134)"]
pub fn cmissing_eol_at_eof_counter_get(counter: &cmissing_eol_at_eof_counter) -> u32 {
    counter.n_missing
}

#[doc = "Original function: CInputFilesQueue::GetCopy (KMC/kmc_core/queues.h:151)"]
pub fn cinput_files_queue_get_copy(
    queue: &cinput_files_queue,
) -> std::collections::VecDeque<String> {
    queue.q.clone()
}

#[doc = "Original function: CInputFilesQueue::CInputFilesQueue (KMC/kmc_core/queues.h:155)"]
pub fn cinput_files_queue_cinput_files_queue(file_names: &[String]) -> cinput_files_queue {
    cinput_files_queue {
        q: file_names.iter().cloned().collect(),
        is_completed: false,
    }
}

#[doc = "Original function: CInputFilesQueue::~CInputFilesQueue (KMC/kmc_core/queues.h:163)"]
pub fn cinput_files_queue_destructor_cinput_files_queue(_queue: cinput_files_queue) {}

#[doc = "Original function: CInputFilesQueue::empty (KMC/kmc_core/queues.h:165)"]
pub fn cinput_files_queue_empty(queue: &cinput_files_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CInputFilesQueue::completed (KMC/kmc_core/queues.h:169)"]
pub fn cinput_files_queue_completed(queue: &cinput_files_queue) -> bool {
    queue.q.is_empty() && queue.is_completed
}

#[doc = "Original function: CInputFilesQueue::mark_completed (KMC/kmc_core/queues.h:173)"]
pub fn cinput_files_queue_mark_completed(queue: &mut cinput_files_queue) {
    queue.is_completed = true;
}

#[doc = "Original function: CInputFilesQueue::pop (KMC/kmc_core/queues.h:177)"]
pub fn cinput_files_queue_pop(queue: &mut cinput_files_queue) -> Option<String> {
    queue.q.pop_front()
}

#[doc = "Original function: CPartQueue::CPartQueue (KMC/kmc_core/queues.h:202)"]
pub fn cpart_queue_cpart_queue(n_readers: i32) -> cpart_queue {
    cpart_queue {
        q: std::collections::VecDeque::new(),
        n_readers,
    }
}

#[doc = "Original function: CPartQueue::empty (KMC/kmc_core/queues.h:209)"]
pub fn cpart_queue_empty(queue: &cpart_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CPartQueue::completed (KMC/kmc_core/queues.h:214)"]
pub fn cpart_queue_completed(queue: &cpart_queue) -> bool {
    queue.q.is_empty() && queue.n_readers == 0
}

#[doc = "Original function: CPartQueue::mark_completed (KMC/kmc_core/queues.h:219)"]
pub fn cpart_queue_mark_completed(queue: &mut cpart_queue) {
    queue.n_readers -= 1;
}

#[doc = "Original function: CPartQueue::push (KMC/kmc_core/queues.h:225)"]
pub fn cpart_queue_push(queue: &mut cpart_queue, part: Vec<u8>, read_type: ReadType) {
    queue.q.push_back((part, read_type));
}

#[doc = "Original function: CPartQueue::pop (KMC/kmc_core/queues.h:235)"]
pub fn cpart_queue_pop(queue: &mut cpart_queue) -> Option<(Vec<u8>, u64, ReadType)> {
    queue.q.pop_front().map(|(part, read_type)| {
        let size = part.len() as u64;
        (part, size, read_type)
    })
}

#[doc = "Original function: CStatsPartQueue::CStatsPartQueue (KMC/kmc_core/queues.h:263)"]
pub fn cstats_part_queue_cstats_part_queue(
    n_readers: i32,
    bytes_to_read: i64,
) -> cstats_part_queue {
    cstats_part_queue {
        q: std::collections::VecDeque::new(),
        n_readers,
        bytes_to_read,
    }
}

#[doc = "Original function: CStatsPartQueue::mark_completed (KMC/kmc_core/queues.h:270)"]
pub fn cstats_part_queue_mark_completed(queue: &mut cstats_part_queue) {
    queue.n_readers -= 1;
}

#[doc = "Original function: CStatsPartQueue::completed (KMC/kmc_core/queues.h:276)"]
pub fn cstats_part_queue_completed(queue: &cstats_part_queue) -> bool {
    queue.q.is_empty() && queue.n_readers == 0
}

#[doc = "Original function: CStatsPartQueue::push (KMC/kmc_core/queues.h:281)"]
pub fn cstats_part_queue_push(
    queue: &mut cstats_part_queue,
    part: Vec<u8>,
    read_type: ReadType,
) -> bool {
    if queue.bytes_to_read <= 0 {
        return false;
    }
    queue.bytes_to_read -= part.len() as i64;
    queue.q.push_back((part, read_type));
    true
}

#[doc = "Original function: CStatsPartQueue::pop (KMC/kmc_core/queues.h:296)"]
pub fn cstats_part_queue_pop(queue: &mut cstats_part_queue) -> Option<(Vec<u8>, u64, ReadType)> {
    queue.q.pop_front().map(|(part, read_type)| {
        let size = part.len() as u64;
        (part, size, read_type)
    })
}

#[doc = "Original function: CBinPartQueue::CBinPartQueue (KMC/kmc_core/queues.h:329)"]
pub fn cbin_part_queue_cbin_part_queue(n_writers: i32) -> cbin_part_queue {
    cbin_part_queue {
        q: std::collections::VecDeque::new(),
        n_writers,
    }
}

#[doc = "Original function: CBinPartQueue::empty (KMC/kmc_core/queues.h:337)"]
pub fn cbin_part_queue_empty(queue: &cbin_part_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CBinPartQueue::completed (KMC/kmc_core/queues.h:338)"]
pub fn cbin_part_queue_completed(queue: &cbin_part_queue) -> bool {
    queue.q.is_empty() && queue.n_writers == 0
}

#[doc = "Original function: CBinPartQueue::mark_completed (KMC/kmc_core/queues.h:342)"]
pub fn cbin_part_queue_mark_completed(queue: &mut cbin_part_queue) {
    queue.n_writers -= 1;
}

#[doc = "Original function: CBinPartQueue::push (KMC/kmc_core/queues.h:348)"]
pub fn cbin_part_queue_push(
    queue: &mut cbin_part_queue,
    bin_id: i32,
    part: Vec<u8>,
    true_size: u32,
    alloc_size: u32,
    expander_parts: Vec<(u64, u64)>,
) {
    queue
        .q
        .push_back((bin_id, part, true_size, alloc_size, expander_parts));
}

#[doc = "Original function: CBinPartQueue::pop (KMC/kmc_core/queues.h:357)"]
pub fn cbin_part_queue_pop(
    queue: &mut cbin_part_queue,
) -> Option<(i32, Vec<u8>, u32, u32, Vec<(u64, u64)>)> {
    queue.q.pop_front()
}

fn cbin_part_queue_push_to_channel(
    queue: &std::sync::mpsc::SyncSender<cbin_part_queue_entry>,
    bin_id: i32,
    part: Vec<u8>,
    expander_parts: Vec<(u64, u64)>,
) -> bool {
    let true_size = part.len() as u32;
    let alloc_size = part.capacity() as u32;
    queue
        .send((bin_id, part, true_size, alloc_size, expander_parts))
        .is_ok()
}

#[doc = "Original function: CExpanderPackDesc::CExpanderPackDesc (KMC/kmc_core/queues.h:381)"]
pub fn cexpander_pack_desc_cexpander_pack_desc(n_bins: u32) -> cexpander_pack_desc {
    cexpander_pack_desc {
        data: vec![Vec::new(); n_bins as usize],
    }
}

#[doc = "Original function: CExpanderPackDesc::push (KMC/kmc_core/queues.h:385)"]
pub fn cexpander_pack_desc_push(
    desc: &mut cexpander_pack_desc,
    bin_id: u32,
    l: &mut Vec<(u64, u64)>,
) {
    if let Some(dst) = desc.data.get_mut(bin_id as usize) {
        dst.append(l);
    }
}

#[doc = "Original function: CExpanderPackDesc::pop (KMC/kmc_core/queues.h:390)"]
pub fn cexpander_pack_desc_pop(desc: &mut cexpander_pack_desc, bin_id: u32) -> Vec<(u64, u64)> {
    if let Some(src) = desc.data.get_mut(bin_id as usize) {
        std::mem::take(src)
    } else {
        Vec::new()
    }
}

#[doc = "Original function: CBinDesc::desc_t::desc_t (KMC/kmc_core/queues.h:408)"]
pub fn desc_t_desc_t(desc: String, file_present: bool) -> desc_t {
    desc_t {
        desc,
        file_present,
        ..desc_t::default()
    }
}

#[doc = "Original function: CBinDesc::CBinDesc (KMC/kmc_core/queues.h:432)"]
pub fn cbin_desc_cbin_desc(kmer_len: u32, n_bins: u32) -> cbin_desc {
    let mut m = std::collections::BTreeMap::new();
    for i in 0..n_bins {
        m.insert(i as i32, desc_t::default());
    }
    cbin_desc {
        kmer_len,
        m,
        bin_id: -1,
        random_bins: Vec::new(),
        sorted_bins: Vec::new(),
    }
}

#[doc = "Original function: CBinDesc::~CBinDesc (KMC/kmc_core/queues.h:440)"]
pub fn cbin_desc_destructor_cbin_desc(_desc: cbin_desc) {}

#[doc = "Original function: CBinDesc::reset_reading (KMC/kmc_core/queues.h:442)"]
pub fn cbin_desc_reset_reading(desc: &mut cbin_desc) {
    desc.bin_id = -1;
}

#[doc = "Original function: CBinDesc::empty (KMC/kmc_core/queues.h:447)"]
pub fn cbin_desc_empty(desc: &cbin_desc) -> bool {
    desc.m.is_empty()
}

#[doc = "Original function: CBinDesc::init_sort (KMC/kmc_core/queues.h:452)"]
pub fn cbin_desc_init_sort(desc: &mut cbin_desc, bin_sizes: &[(i32, i64)]) {
    desc.sorted_bins.reserve(bin_sizes.len());
    for (bin, _size) in bin_sizes {
        desc.sorted_bins.push(*bin);
    }
}

#[doc = "Original function: CBinDesc::get_req_size (KMC/kmc_core/queues.h:468)"]
pub fn cbin_desc_get_req_size(
    sorting_phases: u32,
    file_size: i64,
    kxmers_size: i64,
    out_buffer_size: i64,
    kxmer_counter_size: i64,
    lut_size: i64,
) -> u64 {
    let (part1_size, part2_size) = if sorting_phases % 2 == 0 {
        (
            kxmers_size + kxmer_counter_size,
            file_size.max(kxmers_size).max(out_buffer_size + lut_size),
        )
    } else {
        (
            (kxmers_size + kxmer_counter_size).max(file_size),
            kxmers_size.max(out_buffer_size + lut_size),
        )
    };
    (part1_size + part2_size) as u64
}

#[doc = "Original function: CBinDesc::round_up_to_alignment (KMC/kmc_core/queues.h:482)"]
pub fn cbin_desc_round_up_to_alignment(x: i64) -> i64 {
    const ALIGNMENT: i64 = 0x100;
    (x + ALIGNMENT - 1) / ALIGNMENT * ALIGNMENT
}

#[doc = "Original function: CBinDesc::get_n_rec_sum (KMC/kmc_core/queues.h:487)"]
pub fn cbin_desc_get_n_rec_sum(desc: &cbin_desc) -> u64 {
    desc.m.values().map(|entry| entry.n_rec).sum()
}

#[doc = "Original function: CBinDesc::get_sorted_req_sizes (KMC/kmc_core/queues.h:499)"]
pub fn cbin_desc_get_sorted_req_sizes(
    desc: &cbin_desc,
    max_x: u32,
    size_of_kmer_t: u64,
    cutoff_min: u32,
    cutoff_max: i64,
    counter_max: i64,
    lut_prefix_len: u32,
) -> Vec<(i32, i64)> {
    let mut bin_sizes = Vec::new();
    let counter_size = if counter_max == 1 {
        0u64
    } else {
        let byte_log = |x: i64| -> u64 {
            if x < (1 << 8) {
                1
            } else if x < (1 << 16) {
                2
            } else if x < (1 << 24) {
                3
            } else {
                4
            }
        };
        byte_log(cutoff_max).min(byte_log(counter_max))
    };
    for (bin, entry) in &desc.m {
        let size = entry.size as u64;
        let n_rec = entry.n_rec;
        let n_plus_x_recs = entry.n_plus_x_recs;
        let (input_kmer_size, kxmer_counter_size, kxmer_symbols) = if max_x != 0 {
            (
                n_plus_x_recs * size_of_kmer_t,
                n_plus_x_recs * std::mem::size_of::<u32>() as u64,
                desc.kmer_len + max_x + 1,
            )
        } else {
            (n_rec * size_of_kmer_t, 0, desc.kmer_len)
        };
        let max_out_recs = (n_rec + 1) / u64::from(cutoff_min.max(1));
        let kmer_symbols = desc.kmer_len.wrapping_sub(lut_prefix_len);
        let mut kmer_bytes = u64::from(kmer_symbols / 4);
        if lut_prefix_len == 0 {
            kmer_bytes = u64::from((kmer_symbols + 3) / 4);
        }
        let out_buffer_size = max_out_recs * (kmer_bytes + counter_size);
        let rec_len = (kxmer_symbols + 3) / 4;
        let lut_recs = if lut_prefix_len == 0 {
            0
        } else {
            1u64.wrapping_shl(lut_prefix_len.wrapping_mul(2))
        };
        let lut_size = lut_recs * std::mem::size_of::<u64>() as u64;
        let req_size = cbin_desc_get_req_size(
            rec_len,
            cbin_desc_round_up_to_alignment(size as i64),
            cbin_desc_round_up_to_alignment(input_kmer_size as i64),
            cbin_desc_round_up_to_alignment(out_buffer_size as i64),
            cbin_desc_round_up_to_alignment(kxmer_counter_size as i64),
            cbin_desc_round_up_to_alignment(lut_size as i64),
        );
        bin_sizes.push((*bin, req_size as i64));
    }
    bin_sizes.sort_by(|a, b| b.1.cmp(&a.1));
    bin_sizes
}

#[doc = "Original function: CBinDesc::get_next_sort_bin (KMC/kmc_core/queues.h:561)"]
pub fn cbin_desc_get_next_sort_bin(desc: &mut cbin_desc) -> i32 {
    desc.bin_id = if desc.bin_id == -1 {
        0
    } else {
        desc.bin_id + 1
    };
    if desc.bin_id as usize >= desc.m.len() {
        -1000
    } else {
        desc.sorted_bins
            .get(desc.bin_id as usize)
            .copied()
            .unwrap_or(-1000)
    }
}

#[doc = "Original function: CBinDesc::init_random (KMC/kmc_core/queues.h:562)"]
pub fn cbin_desc_init_random(desc: &mut cbin_desc) {
    let mut bin_sizes: Vec<(i32, i64)> = desc
        .m
        .iter()
        .map(|(bin, entry)| (*bin, entry.n_rec as i64))
        .collect();
    bin_sizes.sort_by(|a, b| b.1.cmp(&a.1));
    let no_sort_start = (0.6 * bin_sizes.len() as f64) as usize;
    let no_sort_end = (0.8 * bin_sizes.len() as f64) as usize;
    for (bin, _size) in bin_sizes.iter().take(no_sort_start) {
        desc.random_bins.push(*bin);
    }
    for (bin, _size) in bin_sizes.iter().skip(no_sort_end) {
        desc.random_bins.push(*bin);
    }
    desc.random_bins.reverse();
    for (bin, _size) in bin_sizes.iter().take(no_sort_end).skip(no_sort_start) {
        desc.random_bins.push(*bin);
    }
}

#[doc = "Original function: CBinDesc::get_next_random_bin (KMC/kmc_core/queues.h:599)"]
pub fn cbin_desc_get_next_random_bin(desc: &mut cbin_desc) -> i32 {
    desc.bin_id = if desc.bin_id == -1 {
        0
    } else {
        desc.bin_id + 1
    };
    if desc.bin_id as usize >= desc.m.len() {
        -1000
    } else {
        desc.random_bins
            .get(desc.bin_id as usize)
            .copied()
            .unwrap_or(-1000)
    }
}

#[doc = "Original function: CBinDesc::get_next_bin (KMC/kmc_core/queues.h:612)"]
pub fn cbin_desc_get_next_bin(desc: &mut cbin_desc) -> i32 {
    let next = if desc.bin_id == -1 {
        desc.m.keys().next().copied()
    } else if desc.m.contains_key(&desc.bin_id) {
        desc.m
            .range((desc.bin_id + 1)..)
            .next()
            .map(|(bin, _)| *bin)
    } else {
        None
    };
    desc.bin_id = next.unwrap_or(-1000);
    desc.bin_id
}

#[doc = "Original function: CBinDesc::insert (KMC/kmc_core/queues.h:633)"]
pub fn cbin_desc_insert(desc: &mut cbin_desc, bin_id: i32, file_present: bool, text: String) {
    if let Some(entry) = desc.m.get_mut(&bin_id) {
        *entry = desc_t_desc_t(text, file_present);
    }
}

#[doc = "Original function: CBinDesc::update (KMC/kmc_core/queues.h:643)"]
pub fn cbin_desc_update(
    desc: &mut cbin_desc,
    bin_id: i32,
    size: i64,
    n_rec: u64,
    n_plus_x_recs: u64,
    n_super_kmers: u64,
) {
    if let Some(entry) = desc.m.get_mut(&bin_id) {
        entry.size = entry.size.wrapping_add(size);
        entry.n_rec = entry.n_rec.wrapping_add(n_rec);
        entry.n_plus_x_recs = entry.n_plus_x_recs.wrapping_add(n_plus_x_recs);
        entry.n_super_kmers = entry.n_super_kmers.wrapping_add(n_super_kmers);
    }
}

#[doc = "Original function: CBinDesc::read (KMC/kmc_core/queues.h:654)"]
pub fn cbin_desc_read(desc: &cbin_desc, bin_id: i32) -> Option<(bool, String, u64, u64, u64)> {
    desc.m.get(&bin_id).map(|entry| {
        (
            entry.file_present,
            entry.desc.clone(),
            entry.size as u64,
            entry.n_rec,
            entry.n_plus_x_recs,
        )
    })
}

#[doc = "Original function: CBinDesc::read (KMC/kmc_core/queues.h:666)"]
pub fn cbin_desc_read_3d240a97(
    desc: &cbin_desc,
    bin_id: i32,
) -> Option<(bool, String, u64, u64, u64, u64)> {
    desc.m.get(&bin_id).map(|entry| {
        (
            entry.file_present,
            entry.desc.clone(),
            entry.size as u64,
            entry.n_rec,
            entry.n_plus_x_recs,
            entry.n_super_kmers,
        )
    })
}

#[doc = "Original function: CBinQueue::CBinQueue (KMC/kmc_core/queues.h:693)"]
pub fn cbin_queue_cbin_queue(n_writers: i32) -> cbin_queue {
    cbin_queue {
        q: std::collections::VecDeque::new(),
        n_writers,
    }
}

#[doc = "Original function: CBinQueue::empty (KMC/kmc_core/queues.h:699)"]
pub fn cbin_queue_empty(queue: &cbin_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CBinQueue::completed (KMC/kmc_core/queues.h:703)"]
pub fn cbin_queue_completed(queue: &cbin_queue) -> bool {
    queue.q.is_empty() && queue.n_writers == 0
}

#[doc = "Original function: CBinQueue::mark_completed (KMC/kmc_core/queues.h:707)"]
pub fn cbin_queue_mark_completed(queue: &mut cbin_queue) {
    queue.n_writers -= 1;
}

#[doc = "Original function: CBinQueue::push (KMC/kmc_core/queues.h:713)"]
pub fn cbin_queue_push(queue: &mut cbin_queue, bin_id: i32, part: Vec<u8>, size: u64, n_rec: u64) {
    queue.q.push_back((bin_id, part, size, n_rec));
}

#[doc = "Original function: CBinQueue::top_bin_id (KMC/kmc_core/queues.h:720)"]
pub fn cbin_queue_top_bin_id(queue: &cbin_queue) -> Option<i32> {
    queue
        .q
        .front()
        .map(|(bin_id, _part, _size, _n_rec)| *bin_id)
}

#[doc = "Original function: CBinQueue::pop (KMC/kmc_core/queues.h:726)"]
pub fn cbin_queue_pop(
    queue: &mut cbin_queue,
    allowed: &std::collections::BTreeSet<i32>,
) -> Option<(i32, Option<(Vec<u8>, u64, u64)>, bool)> {
    let (bin_id, _part, _size, _n_rec) = queue.q.front()?.clone();
    if !allowed.contains(&bin_id) {
        return Some((bin_id, None, false));
    }
    let (bin_id, part, size, n_rec) = queue.q.pop_front().unwrap();
    Some((bin_id, Some((part, size, n_rec)), true))
}

#[doc = "Original function: CBinQueue::pop_if_any (KMC/kmc_core/queues.h:749)"]
pub fn cbin_queue_pop_if_any(queue: &mut cbin_queue) -> Option<(i32, Vec<u8>, u64, u64)> {
    queue.q.pop_front()
}

#[doc = "Original function: CBinQueue::pop (KMC/kmc_core/queues.h:765)"]
pub fn cbin_queue_pop_5d58d05d(queue: &mut cbin_queue) -> Option<(i32, Vec<u8>, u64, u64)> {
    queue.q.pop_front()
}

#[doc = "Original function: CKmerQueue::CKmerQueue (KMC/kmc_core/queues.h:803)"]
pub fn ckmer_queue_ckmer_queue(n_bins: i32, n_writers: i32) -> ckmer_queue {
    ckmer_queue {
        l: std::collections::VecDeque::new(),
        n_bins,
        n_writers,
    }
}

#[doc = "Original function: CKmerQueue::~CKmerQueue (KMC/kmc_core/queues.h:811)"]
pub fn ckmer_queue_destructor_ckmer_queue(_queue: ckmer_queue) {}

#[doc = "Original function: CKmerQueue::empty (KMC/kmc_core/queues.h:814)"]
pub fn ckmer_queue_empty(queue: &ckmer_queue) -> bool {
    queue.l.is_empty() && queue.n_writers == 0
}

#[doc = "Original function: CKmerQueue::mark_completed (KMC/kmc_core/queues.h:818)"]
pub fn ckmer_queue_mark_completed(queue: &mut ckmer_queue) {
    queue.n_writers -= 1;
}

#[doc = "Original function: CKmerQueue::add_n_writers (KMC/kmc_core/queues.h:824)"]
pub fn ckmer_queue_add_n_writers(queue: &mut ckmer_queue, n: i32) {
    queue.n_writers += n;
}

#[doc = "Original function: CKmerQueue::push (KMC/kmc_core/queues.h:830)"]
pub fn ckmer_queue_push(
    queue: &mut ckmer_queue,
    bin_id: i32,
    data: Vec<u8>,
    data_packs: Vec<(u64, u64)>,
    lut: Vec<u8>,
    lut_size: u64,
    n_unique: u64,
    n_cutoff_min: u64,
    n_cutoff_max: u64,
    n_total: u64,
) {
    queue.l.push_back((
        bin_id,
        data,
        data_packs,
        lut,
        lut_size,
        n_unique,
        n_cutoff_min,
        n_cutoff_max,
        n_total,
    ));
}

#[doc = "Original function: CKmerQueue::pop (KMC/kmc_core/queues.h:835)"]
pub fn ckmer_queue_pop(
    queue: &mut ckmer_queue,
) -> Option<(
    i32,
    Vec<u8>,
    Vec<(u64, u64)>,
    Vec<u8>,
    u64,
    u64,
    u64,
    u64,
    u64,
)> {
    queue.l.pop_front()
}

#[doc = "Original function: CMemoryPool::CMemoryPool (KMC/kmc_core/queues.h:872)"]
pub fn cmemory_pool_cmemory_pool(total_size: i64, part_size: i64) -> cmemory_pool {
    let mut pool = cmemory_pool::default();
    cmemory_pool_prepare(&mut pool, total_size, part_size);
    pool
}

#[doc = "Original function: CMemoryPool::~CMemoryPool (KMC/kmc_core/queues.h:878)"]
pub fn cmemory_pool_destructor_cmemory_pool(pool: &mut cmemory_pool) {
    cmemory_pool_release(pool);
}

#[doc = "Original function: CMemoryPool::prepare (KMC/kmc_core/queues.h:882)"]
pub fn cmemory_pool_prepare(pool: &mut cmemory_pool, total_size: i64, part_size: i64) {
    cmemory_pool_release(pool);
    let raw_n_parts = if part_size > 0 {
        total_size / part_size
    } else {
        0
    };
    pool.n_parts_total = raw_n_parts.max(0);
    pool.part_size = if part_size > 0 {
        (part_size + 15) / 16 * 16
    } else {
        0
    };
    pool.n_parts_free = pool.n_parts_total;
    pool.total_size = pool.n_parts_total * pool.part_size;
    pool.parts = (0..pool.n_parts_total)
        .map(|_| vec![0u8; pool.part_size as usize])
        .collect();
    pool.stack = (0..pool.n_parts_total as u32).collect();
}

#[doc = "Original function: CMemoryPool::forget (KMC/kmc_core/queues.h:901)"]
pub fn cmemory_pool_forget(pool: &mut cmemory_pool) {
    pool.n_parts_free = pool.n_parts_total;
    pool.stack = (0..pool.n_parts_total as u32).collect();
}

#[doc = "Original function: CMemoryPool::release (KMC/kmc_core/queues.h:909)"]
pub fn cmemory_pool_release(pool: &mut cmemory_pool) {
    pool.parts.clear();
    pool.stack.clear();
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:921)"]
pub fn cmemory_pool_reserve(pool: &mut cmemory_pool) -> Option<u32> {
    let idx = pool.stack.pop()?;
    pool.n_parts_free -= 1;
    Some(idx)
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:929)"]
pub fn cmemory_pool_reserve_char(pool: &mut cmemory_pool) -> Option<u32> {
    cmemory_pool_reserve(pool)
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:937)"]
pub fn cmemory_pool_reserve_u32(pool: &mut cmemory_pool) -> Option<u32> {
    cmemory_pool_reserve(pool)
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:945)"]
pub fn cmemory_pool_reserve_u64(pool: &mut cmemory_pool) -> Option<u32> {
    cmemory_pool_reserve(pool)
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:953)"]
pub fn cmemory_pool_reserve_f64(pool: &mut cmemory_pool) -> Option<u32> {
    cmemory_pool_reserve(pool)
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_core/queues.h:961)"]
pub fn cmemory_pool_reserve_f32(pool: &mut cmemory_pool) -> Option<u32> {
    cmemory_pool_reserve(pool)
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:969)"]
pub fn cmemory_pool_free(pool: &mut cmemory_pool, part: u32) {
    pool.stack.push(part);
    pool.n_parts_free += 1;
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:977)"]
pub fn cmemory_pool_free_char(pool: &mut cmemory_pool, part: u32) {
    cmemory_pool_free(pool, part);
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:984)"]
pub fn cmemory_pool_free_u32(pool: &mut cmemory_pool, part: u32) {
    cmemory_pool_free(pool, part);
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:991)"]
pub fn cmemory_pool_free_u64(pool: &mut cmemory_pool, part: u32) {
    cmemory_pool_free(pool, part);
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:998)"]
pub fn cmemory_pool_free_f64(pool: &mut cmemory_pool, part: u32) {
    cmemory_pool_free(pool, part);
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_core/queues.h:1005)"]
pub fn cmemory_pool_free_f32(pool: &mut cmemory_pool, part: u32) {
    cmemory_pool_free(pool, part);
}

#[doc = "Original function: CMemoryPoolWithBamSupport::CMemoryPoolWithBamSupport (KMC/kmc_core/queues.h:1027)"]
pub fn cmemory_pool_with_bam_support_cmemory_pool_with_bam_support(
    total_size: i64,
    part_size: i64,
) -> cmemory_pool_with_bam_support {
    cmemory_pool_with_bam_support {
        base: cmemory_pool_cmemory_pool(total_size, part_size),
        bam_current_id: 0,
        finished_ids: std::collections::BTreeSet::new(),
    }
}

#[doc = "Original function: CMemoryPoolWithBamSupport::bam_notify_id_finished (KMC/kmc_core/queues.h:1032)"]
pub fn cmemory_pool_with_bam_support_bam_notify_id_finished(
    pool: &mut cmemory_pool_with_bam_support,
    id: u32,
) {
    pool.finished_ids.insert(id);
    while pool.finished_ids.remove(&pool.bam_current_id) {
        pool.bam_current_id += 1;
    }
}

#[doc = "Original function: CMemoryPoolWithBamSupport::bam_reserve_gunzip (KMC/kmc_core/queues.h:1045)"]
pub fn cmemory_pool_with_bam_support_bam_reserve_gunzip(
    pool: &mut cmemory_pool_with_bam_support,
    id: u32,
) -> Option<u32> {
    let required_free = if id == pool.bam_current_id { 1 } else { 2 };
    if pool.base.n_parts_free > required_free {
        cmemory_pool_reserve(&mut pool.base)
    } else {
        None
    }
}

#[doc = "Original function: CMemoryBins::CMemoryBins (KMC/kmc_core/queues.h:1082)"]
pub fn cmemory_bins_cmemory_bins(
    total_size: i64,
    n_bins: u32,
    use_strict_mem: bool,
    n_threads: u32,
) -> cmemory_bins {
    let mut bins = cmemory_bins {
        use_strict_mem,
        n_threads,
        ..cmemory_bins::default()
    };
    cmemory_bins_prepare(&mut bins, total_size, n_bins);
    bins
}

#[doc = "Original function: CMemoryBins::~CMemoryBins (KMC/kmc_core/queues.h:1090)"]
pub fn cmemory_bins_destructor_cmemory_bins(bins: &mut cmemory_bins) {
    cmemory_bins_release(bins);
}

#[doc = "Original function: CMemoryBins::GetTotalSize (KMC/kmc_core/queues.h:1094)"]
pub fn cmemory_bins_get_total_size(bins: &cmemory_bins) -> i64 {
    bins.total_size
}

#[doc = "Original function: CMemoryBins::round_up_to_alignment (KMC/kmc_core/queues.h:1099)"]
pub fn cmemory_bins_round_up_to_alignment(x: i64) -> i64 {
    const ALIGNMENT: i64 = 0x100;
    (x + ALIGNMENT - 1) / ALIGNMENT * ALIGNMENT
}

/// Compatibility helper for the queue-layout metadata.
pub fn cmemory_bins_parallel_memory_init(_bins: &mut cmemory_bins) {}

/// Compatibility helper for the queue-layout metadata.
pub fn cmemory_bins_prepare(bins: &mut cmemory_bins, total_size: i64, n_bins: u32) {
    cmemory_bins_release(bins);
    bins.n_bins = n_bins;
    bins.total_size = cmemory_bins_round_up_to_alignment(total_size - i64::from(n_bins) * 8 * 8);
    bins.free_size = bins.total_size;
    bins.map_reserved.clear();
    bins.map_reserved.insert(bins.total_size as u64, 0);
}

/// Compatibility helper for the queue-layout metadata.
pub fn cmemory_bins_release(bins: &mut cmemory_bins) {
    bins.map_reserved.clear();
}

#[doc = "Original function: CMemoryBins::log (KMC/kmc_core/queues.h:1147)"]
pub fn cmemory_bins_log(_bins: &cmemory_bins, _info: &str, _size: u64) {}

#[doc = "Original function: CTooLargeBinsQueue::CTooLargeBinsQueue (KMC/kmc_core/queues.h:1593)"]
pub fn ctoo_large_bins_queue_ctoo_large_bins_queue() -> ctoo_large_bins_queue {
    ctoo_large_bins_queue {
        curr: 0,
        ..ctoo_large_bins_queue::default()
    }
}

#[doc = "Original function: CTooLargeBinsQueue::~CTooLargeBinsQueue (KMC/kmc_core/queues.h:1598)"]
pub fn ctoo_large_bins_queue_destructor_ctoo_large_bins_queue(_queue: &mut ctoo_large_bins_queue) {}

#[doc = "Original function: CTooLargeBinsQueue::get_next (KMC/kmc_core/queues.h:1604)"]
pub fn ctoo_large_bins_queue_get_next(queue: &mut ctoo_large_bins_queue) -> Option<i32> {
    queue.q.pop_front()
}

#[doc = "Original function: CTooLargeBinsQueue::empty (KMC/kmc_core/queues.h:1612)"]
pub fn ctoo_large_bins_queue_empty(queue: &ctoo_large_bins_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CTooLargeBinsQueue::insert (KMC/kmc_core/queues.h:1616)"]
pub fn ctoo_large_bins_queue_insert(queue: &mut ctoo_large_bins_queue, bin_id: i32) {
    queue.q.push_back(bin_id);
}

#[doc = "Original function: CBigBinPartQueue::push (KMC/kmc_core/queues.h:1632)"]
pub fn cbig_bin_part_queue_push(
    queue: &mut cbig_bin_part_queue,
    bin_id: i32,
    data: Vec<u8>,
    size: u64,
) {
    queue.l.push_back((bin_id, data, size));
}

#[doc = "Original function: CBigBinPartQueue::pop (KMC/kmc_core/queues.h:1641)"]
pub fn cbig_bin_part_queue_pop(queue: &mut cbig_bin_part_queue) -> Option<(i32, Vec<u8>, u64)> {
    if queue.completed && queue.l.is_empty() {
        None
    } else {
        queue.l.pop_front()
    }
}

#[doc = "Original function: CBigBinPartQueue::mark_completed (KMC/kmc_core/queues.h:1656)"]
pub fn cbig_bin_part_queue_mark_completed(queue: &mut cbig_bin_part_queue) {
    queue.completed = true;
}

#[doc = "Original function: CBigBinKXmersQueue::CBigBinKXmersQueue (KMC/kmc_core/queues.h:1680)"]
pub fn cbig_bin_kxmers_queue_cbig_bin_kxmers_queue(n_writers: u32) -> cbig_bin_kxmers_queue {
    cbig_bin_kxmers_queue {
        n_writers,
        current_id: -1,
        ..cbig_bin_kxmers_queue::default()
    }
}

#[doc = "Original function: CBigBinKXmersQueue::push (KMC/kmc_core/queues.h:1687)"]
pub fn cbig_bin_kxmers_queue_push(
    queue: &mut cbig_bin_kxmers_queue,
    bin_id: i32,
    data: Vec<u8>,
    size: u64,
) {
    queue.n_waiters = queue.n_waiters.wrapping_add(1);
    if queue.current_id == -1 || queue.n_waiters == queue.n_writers {
        queue.current_id = bin_id;
    }
    queue.n_waiters = queue.n_waiters.wrapping_sub(1);
    queue.l.push_back((bin_id, data, size));
}

#[doc = "Original function: CBigBinKXmersQueue::pop (KMC/kmc_core/queues.h:1708)"]
pub fn cbig_bin_kxmers_queue_pop(queue: &mut cbig_bin_kxmers_queue) -> Option<(i32, Vec<u8>, u64)> {
    if queue.l.is_empty() && queue.n_writers == 0 {
        None
    } else {
        queue.l.pop_front()
    }
}

#[doc = "Original function: CBigBinKXmersQueue::mark_completed (KMC/kmc_core/queues.h:1722)"]
pub fn cbig_bin_kxmers_queue_mark_completed(queue: &mut cbig_bin_kxmers_queue) {
    queue.n_writers = queue.n_writers.wrapping_sub(1);
}

#[doc = "Original function: CBigBinKXmersQueue::~CBigBinKXmersQueue (KMC/kmc_core/queues.h:1730)"]
pub fn cbig_bin_kxmers_queue_destructor_cbig_bin_kxmers_queue(_queue: &mut cbig_bin_kxmers_queue) {}

#[doc = "Original function: CBigBinSortedPartQueue::CBigBinSortedPartQueue (KMC/kmc_core/queues.h:1745)"]
pub fn cbig_bin_sorted_part_queue_cbig_bin_sorted_part_queue(
    n_writers: u32,
) -> cbig_bin_sorted_part_queue {
    cbig_bin_sorted_part_queue {
        n_writers,
        ..cbig_bin_sorted_part_queue::default()
    }
}

#[doc = "Original function: CBigBinSortedPartQueue::push (KMC/kmc_core/queues.h:1750)"]
pub fn cbig_bin_sorted_part_queue_push(
    queue: &mut cbig_bin_sorted_part_queue,
    bin_id: i32,
    sub_bin_id: i32,
    suff_buff: Vec<u8>,
    suff_buff_size: u64,
    lut: Vec<u64>,
    lut_size: u64,
    last_one_in_sub_bin: bool,
) {
    queue.l.push_back((
        bin_id,
        sub_bin_id,
        suff_buff,
        suff_buff_size,
        lut,
        lut_size,
        last_one_in_sub_bin,
    ));
}

#[doc = "Original function: CBigBinSortedPartQueue::pop (KMC/kmc_core/queues.h:1758)"]
pub fn cbig_bin_sorted_part_queue_pop(
    queue: &mut cbig_bin_sorted_part_queue,
) -> Option<(i32, i32, Vec<u8>, u64, Vec<u64>, u64, bool)> {
    if queue.n_writers == 0 && queue.l.is_empty() {
        None
    } else {
        queue.l.pop_front()
    }
}

#[doc = "Original function: CBigBinSortedPartQueue::mark_completed (KMC/kmc_core/queues.h:1778)"]
pub fn cbig_bin_sorted_part_queue_mark_completed(queue: &mut cbig_bin_sorted_part_queue) {
    queue.n_writers = queue.n_writers.wrapping_sub(1);
}

#[doc = "Original function: CBigBinKmerPartQueue::CBigBinKmerPartQueue (KMC/kmc_core/queues.h:1797)"]
pub fn cbig_bin_kmer_part_queue_cbig_bin_kmer_part_queue(
    n_writers: u32,
) -> cbig_bin_kmer_part_queue {
    cbig_bin_kmer_part_queue {
        n_writers,
        allow_next: true,
        ..cbig_bin_kmer_part_queue::default()
    }
}

#[doc = "Original function: CBigBinKmerPartQueue::push (KMC/kmc_core/queues.h:1803)"]
pub fn cbig_bin_kmer_part_queue_push(
    queue: &mut cbig_bin_kmer_part_queue,
    bin_id: i32,
    suff_buff: Vec<u8>,
    suff_buff_size: u64,
    lut: Vec<u8>,
    lut_size: u64,
    n_unique: u64,
    n_cutoff_min: u64,
    n_cutoff_max: u64,
    n_total: u64,
    last_in_bin: bool,
) {
    if !queue.allow_next && queue.curr_id != bin_id {
        queue.pending.push_back((
            bin_id,
            suff_buff,
            suff_buff_size,
            lut,
            lut_size,
            n_unique,
            n_cutoff_min,
            n_cutoff_max,
            n_total,
            last_in_bin,
        ));
        return;
    }
    queue.allow_next = last_in_bin;
    queue.curr_id = bin_id;
    queue.l.push_back((
        bin_id,
        suff_buff,
        suff_buff_size,
        lut,
        lut_size,
        n_unique,
        n_cutoff_min,
        n_cutoff_max,
        n_total,
        last_in_bin,
    ));
    while queue.allow_next {
        let Some((
            bin_id,
            suff_buff,
            suff_buff_size,
            lut,
            lut_size,
            n_unique,
            n_cutoff_min,
            n_cutoff_max,
            n_total,
            last_in_bin,
        )) = queue.pending.pop_front()
        else {
            break;
        };
        queue.allow_next = last_in_bin;
        queue.curr_id = bin_id;
        queue.l.push_back((
            bin_id,
            suff_buff,
            suff_buff_size,
            lut,
            lut_size,
            n_unique,
            n_cutoff_min,
            n_cutoff_max,
            n_total,
            last_in_bin,
        ));
    }
}

#[doc = "Original function: CBigBinKmerPartQueue::pop (KMC/kmc_core/queues.h:1824)"]
pub fn cbig_bin_kmer_part_queue_pop(
    queue: &mut cbig_bin_kmer_part_queue,
) -> Option<(i32, Vec<u8>, u64, Vec<u8>, u64, u64, u64, u64, u64, bool)> {
    if queue.n_writers == 0 && queue.l.is_empty() {
        None
    } else {
        queue.l.pop_front()
    }
}

#[doc = "Original function: CBigBinKmerPartQueue::mark_completed (KMC/kmc_core/queues.h:1844)"]
pub fn cbig_bin_kmer_part_queue_mark_completed(queue: &mut cbig_bin_kmer_part_queue) {
    queue.n_writers = queue.n_writers.wrapping_sub(1);
}

#[doc = "Original function: CBigBinDesc::CBigBinDesc (KMC/kmc_core/queues.h:1862)"]
pub fn cbig_bin_desc_cbig_bin_desc() -> cbig_bin_desc {
    cbig_bin_desc {
        curr_id: -1,
        ..cbig_bin_desc::default()
    }
}

#[doc = "Original function: CBigBinDesc::push (KMC/kmc_core/queues.h:1866)"]
pub fn cbig_bin_desc_push(
    desc: &mut cbig_bin_desc,
    bin_id: i32,
    sub_bin_id: i32,
    lut_prefix_len: u32,
    n_kmers: u64,
    file: Option<usize>,
    file_name: String,
    file_size: u64,
) {
    let bin = desc.m.entry(bin_id).or_insert_with(|| {
        (
            -1,
            std::collections::BTreeMap::<i32, (u32, u64, Option<usize>, String, u64)>::new(),
        )
    });
    match bin.1.get_mut(&sub_bin_id) {
        Some(sub_bin) => {
            if lut_prefix_len != 0 {
                sub_bin.0 = lut_prefix_len;
            }
            sub_bin.1 = sub_bin.1.wrapping_add(n_kmers);
            if file.is_some() {
                sub_bin.2 = file;
                sub_bin.3 = file_name;
            }
            sub_bin.4 = sub_bin.4.wrapping_add(file_size);
        }
        None => {
            bin.1.insert(
                sub_bin_id,
                (lut_prefix_len, n_kmers, file, file_name, file_size),
            );
        }
    }
}

#[doc = "Original function: CBigBinDesc::get_n_sub_bins (KMC/kmc_core/queues.h:1898)"]
pub fn cbig_bin_desc_get_n_sub_bins(desc: &cbig_bin_desc, bin_id: i32) -> Option<u32> {
    desc.m
        .get(&bin_id)
        .map(|(_, sub_bins)| sub_bins.len() as u32)
}

#[doc = "Original function: CBigBinDesc::next_bin (KMC/kmc_core/queues.h:1909)"]
pub fn cbig_bin_desc_next_bin(desc: &mut cbig_bin_desc) -> Option<(i32, u32)> {
    if desc.m.is_empty() {
        return None;
    }

    let next = if desc.curr_id == -1 {
        desc.m.iter().next()
    } else {
        desc.m
            .range((
                std::ops::Bound::Excluded(desc.curr_id),
                std::ops::Bound::Unbounded,
            ))
            .next()
    };

    next.map(|(&bin_id, (_, sub_bins))| {
        desc.curr_id = bin_id;
        (bin_id, sub_bins.len() as u32)
    })
}

#[doc = "Original function: CBigBinDesc::reset_reading (KMC/kmc_core/queues.h:1934)"]
pub fn cbig_bin_desc_reset_reading(desc: &mut cbig_bin_desc) {
    desc.curr_id = -1;
    for (sub_bin_id, _) in desc.m.values_mut() {
        *sub_bin_id = -1;
    }
}

#[doc = "Original function: CBigBinDesc::next_sub_bin (KMC/kmc_core/queues.h:1941)"]
pub fn cbig_bin_desc_next_sub_bin(
    desc: &mut cbig_bin_desc,
    bin_id: i32,
) -> Option<(i32, u32, u64, Option<usize>, String, u64)> {
    let (curr_sub_bin_id, sub_bins) = desc.m.get_mut(&bin_id)?;
    let next = if *curr_sub_bin_id == -1 {
        sub_bins.iter().next()
    } else {
        sub_bins
            .range((
                std::ops::Bound::Excluded(*curr_sub_bin_id),
                std::ops::Bound::Unbounded,
            ))
            .next()
    };

    next.map(
        |(&sub_bin_id, &(lut_prefix_len, n_kmers, file, ref file_name, file_size))| {
            *curr_sub_bin_id = sub_bin_id;
            (
                sub_bin_id,
                lut_prefix_len,
                n_kmers,
                file,
                file_name.clone(),
                file_size,
            )
        },
    )
}

#[doc = "Original function: CCompletedBinsCollector::CCompletedBinsCollector (KMC/kmc_core/queues.h:1976)"]
pub fn ccompleted_bins_collector_ccompleted_bins_collector(
    n_writers: u32,
) -> ccompleted_bins_collector {
    ccompleted_bins_collector {
        n_writers,
        ..ccompleted_bins_collector::default()
    }
}

#[doc = "Original function: CCompletedBinsCollector::push (KMC/kmc_core/queues.h:1981)"]
pub fn ccompleted_bins_collector_push(collector: &mut ccompleted_bins_collector, bin_id: i32) {
    collector.l.push_back(bin_id);
}

#[doc = "Original function: CCompletedBinsCollector::pop (KMC/kmc_core/queues.h:1990)"]
pub fn ccompleted_bins_collector_pop(collector: &mut ccompleted_bins_collector) -> Option<i32> {
    if collector.n_writers == 0 && collector.l.is_empty() {
        None
    } else {
        collector.l.pop_front()
    }
}

#[doc = "Original function: CCompletedBinsCollector::mark_completed (KMC/kmc_core/queues.h:2004)"]
pub fn ccompleted_bins_collector_mark_completed(collector: &mut ccompleted_bins_collector) {
    collector.n_writers = collector.n_writers.wrapping_sub(1);
}

#[doc = "Original function: CDiskLogger::CDiskLogger (KMC/kmc_core/queues.h:2017)"]
pub fn cdisk_logger_cdisk_logger() -> cdisk_logger {
    cdisk_logger::default()
}

#[doc = "Original function: CDiskLogger::log_write (KMC/kmc_core/queues.h:2021)"]
pub fn cdisk_logger_log_write(logger: &mut cdisk_logger, size: u64) {
    logger.current = logger.current.wrapping_add(size);
    if logger.current > logger.max {
        logger.max = logger.current;
    }
}

#[doc = "Original function: CDiskLogger::log_remove (KMC/kmc_core/queues.h:2028)"]
pub fn cdisk_logger_log_remove(logger: &mut cdisk_logger, size: u64) {
    logger.current = logger.current.wrapping_sub(size);
}

#[doc = "Original function: CDiskLogger::get_max (KMC/kmc_core/queues.h:2033)"]
pub fn cdisk_logger_get_max(logger: &cdisk_logger) -> u64 {
    logger.max
}

#[doc = "Original function: CDiskLogger::get_current (KMC/kmc_core/queues.h:2038)"]
pub fn cdisk_logger_get_current(logger: &cdisk_logger) -> u64 {
    logger.current
}

#[doc = "Original function: CSortersManager::CSortersManager (KMC/kmc_core/queues.h:2057)"]
pub fn csorters_manager_csorters_manager(
    n_bins: u32,
    n_threads: u32,
    _bq: &cbin_queue,
    max_mem_size: i64,
    sorted_bins: &[(i32, i64)],
) -> csorters_manager {
    let mut manager = csorters_manager {
        free_threads: n_threads as i32,
        max_sorters: n_threads as i32,
        working_with_additional: 0,
        n_sorters: vec![0; n_bins as usize],
    };
    let mut curr_sorters = 1u32;
    let mut pos = 0usize;
    let max_sorters = manager.free_threads as u32;

    while curr_sorters < max_sorters {
        if pos >= sorted_bins.len() {
            break;
        }

        while pos < sorted_bins.len() {
            if (sorted_bins[pos].1 as f64) > (max_mem_size as f64) / 2.0 / (curr_sorters as f64) {
                let bin_id = sorted_bins[pos].0 as usize;
                if bin_id < manager.n_sorters.len() {
                    manager.n_sorters[bin_id] = curr_sorters as i32;
                }
                pos += 1;
            } else {
                break;
            }
        }

        curr_sorters *= 2;
    }

    for &(bin_id, _) in &sorted_bins[pos..] {
        let bin_id = bin_id as usize;
        if bin_id < manager.n_sorters.len() {
            manager.n_sorters[bin_id] = max_sorters as i32;
        }
    }

    manager
}

/// Compatibility adapter for callers that supply a local `cbin_queue`.
pub fn csorters_manager_get_next(
    manager: &mut csorters_manager,
    bq: &mut cbin_queue,
) -> Option<(i32, Vec<u8>, u64, u64, i32)> {
    let (bin_id, part, size, n_rec) = cbin_queue_pop_if_any(bq)?;
    let Some(n_threads) = csorters_manager_reserve_threads(manager, bin_id as usize) else {
        bq.q.push_front((bin_id, part, size, n_rec));
        return None;
    };
    Some((bin_id, part, size, n_rec, n_threads))
}

fn csorters_manager_reserve_threads(manager: &mut csorters_manager, bin_id: usize) -> Option<i32> {
    let n_sorters = manager.n_sorters[bin_id];
    let should_work_with_additional = manager.max_sorters % n_sorters;
    let mut n_threads = manager.max_sorters / n_sorters;
    if manager.working_with_additional < should_work_with_additional {
        n_threads += 1;
    }
    if manager.free_threads < n_threads {
        return None;
    }

    manager.free_threads -= n_threads;
    if manager.max_sorters / n_sorters < n_threads {
        manager.working_with_additional += 1;
    }
    Some(n_threads)
}

#[doc = "Original function: CSortersManager::ReturnThreads (KMC/kmc_core/queues.h:2127)"]
pub fn csorters_manager_return_threads(
    manager: &mut csorters_manager,
    n_threads: u32,
    bin_id: u32,
) {
    manager.free_threads += n_threads as i32;
    let n_sorters = manager.n_sorters[bin_id as usize];
    if manager.max_sorters / n_sorters < n_threads as i32 {
        manager.working_with_additional -= 1;
    }
}

#[doc = "Original function: CSortersManager::NotifyBQPush (KMC/kmc_core/queues.h:2139)"]
pub fn csorters_manager_notify_bqpush(_manager: &mut csorters_manager) {}

#[doc = "Original function: CSortersManager::NotifyQueueCompleted (KMC/kmc_core/queues.h:2144)"]
pub fn csorters_manager_notify_queue_completed(_manager: &mut csorters_manager) {}

#[doc = "Original function: CBamTaskManager::GunzippedQueue::Push (KMC/kmc_core/queues.h:2169)"]
pub fn gunzipped_queue_push(
    queue: &mut gunzipped_queue,
    data: Vec<u8>,
    size: u64,
    id: u32,
    file_no: u32,
) {
    queue
        .m
        .entry(id)
        .or_default()
        .push_back((data, size, id, file_no));
}

#[doc = "Original function: CBamTaskManager::GunzippedQueue::NotifyIdFinished (KMC/kmc_core/queues.h:2174)"]
pub fn gunzipped_queue_notify_id_finished(queue: &mut gunzipped_queue, id: u32) {
    queue.finished_ids.insert(id);
}

#[doc = "Original function: CBamTaskManager::GunzippedQueue::SetLastId (KMC/kmc_core/queues.h:2179)"]
pub fn gunzipped_queue_set_last_id(queue: &mut gunzipped_queue, value: u32) {
    queue.last_id = value;
}

#[doc = "Original function: CBamTaskManager::GunzippedQueue::GetNextPartState (KMC/kmc_core/queues.h:2185)"]
pub fn gunzipped_queue_get_next_part_state(
    queue: &mut gunzipped_queue,
) -> (
    gunzipped_queue_next_pack_state,
    Option<(Vec<u8>, u64, u32, u32)>,
) {
    loop {
        let q = queue.m.entry(queue.current_id).or_default();
        if let Some(part) = q.pop_front() {
            return (gunzipped_queue_next_pack_state::Success, Some(part));
        }

        if queue.finished_ids.remove(&queue.current_id) {
            queue.m.remove(&queue.current_id);
            queue.current_id += 1;
        } else if queue.last_id != u32::MAX && queue.current_id > queue.last_id {
            return (gunzipped_queue_next_pack_state::NoMorePacks, None);
        } else {
            return (gunzipped_queue_next_pack_state::NotYetPresent, None);
        }
    }
}

#[doc = "Original function: CBamTaskManager::GunzippedQueue::IgnoreRest (KMC/kmc_core/queues.h:2214)"]
pub fn gunzipped_queue_ignore_rest(queue: &mut gunzipped_queue, _pmm_fastq: &mut cmemory_pool) {
    queue.m.clear();
    queue.finished_ids.clear();
}

#[doc = "Original function: CBamTaskManager::PushBinaryPack (KMC/kmc_core/queues.h:2233)"]
pub fn cbam_task_manager_push_binary_pack(
    manager: &mut cbam_task_manager,
    data: Vec<u8>,
    size: u64,
    id: u32,
    file_no: u32,
) -> bool {
    if manager.ignore_rest {
        return false;
    }
    manager
        .bam_binary_part_queue
        .push_back((data, size, id, file_no));
    true
}

#[doc = "Original function: CBamTaskManager::NotifyBinaryReaderCompleted (KMC/kmc_core/queues.h:2245)"]
pub fn cbam_task_manager_notify_binary_reader_completed(
    manager: &mut cbam_task_manager,
    last_id: u32,
) {
    gunzipped_queue_set_last_id(&mut manager.gunzipped_queue, last_id);
    manager.binary_reader_completed = true;
}

#[doc = "Original function: CBamTaskManager::PushGunzippedPart (KMC/kmc_core/queues.h:2253)"]
pub fn cbam_task_manager_push_gunzipped_part(
    manager: &mut cbam_task_manager,
    data: Vec<u8>,
    size: u64,
    id: u32,
    file_no: u32,
) -> bool {
    if manager.ignore_rest {
        return false;
    }
    gunzipped_queue_push(&mut manager.gunzipped_queue, data, size, id, file_no);
    true
}

#[doc = "Original function: CBamTaskManager::NotifyIdFinished (KMC/kmc_core/queues.h:2265)"]
pub fn cbam_task_manager_notify_id_finished(manager: &mut cbam_task_manager, id: u32) {
    gunzipped_queue_notify_id_finished(&mut manager.gunzipped_queue, id);
}

#[doc = "Original function: CBamTaskManager::NotifySplitterPrepareTaskDone (KMC/kmc_core/queues.h:2273)"]
pub fn cbam_task_manager_notify_splitter_prepare_task_done(manager: &mut cbam_task_manager) {
    manager.splitters_preparer_is_working = false;
}

#[doc = "Original function: CBamTaskManager::TakeNextPrepareForSplitterTaskIfExists (KMC/kmc_core/queues.h:2280)"]
pub fn cbam_task_manager_take_next_prepare_for_splitter_task_if_exists(
    manager: &mut cbam_task_manager,
) -> Option<(Vec<u8>, u64, u32, u32)> {
    if manager.splitters_preparer_is_working {
        return None;
    }
    let (state, part) = gunzipped_queue_get_next_part_state(&mut manager.gunzipped_queue);
    if state == gunzipped_queue_next_pack_state::Success {
        manager.splitters_preparer_is_working = true;
        part
    } else {
        None
    }
}

#[doc = "Original function: CBamTaskManager::PopTask (KMC/kmc_core/queues.h:2293)"]
pub fn cbam_task_manager_pop_task(
    manager: &mut cbam_task_manager,
) -> Option<(cbam_task_manager_task_type, Vec<u8>, u64, u32, u32)> {
    if manager.ignore_rest {
        return None;
    }

    let mut state = gunzipped_queue_next_pack_state::NotYetPresent;
    if !manager.splitters_preparer_is_working {
        let (next_state, part) = gunzipped_queue_get_next_part_state(&mut manager.gunzipped_queue);
        state = next_state;
        if let Some((data, size, id, file_no)) = part {
            manager.splitters_preparer_is_working = true;
            return Some((
                cbam_task_manager_task_type::PrepareForSplitter,
                data,
                size,
                id,
                file_no,
            ));
        }
    }

    if let Some((data, size, id, file_no)) = manager.bam_binary_part_queue.pop_front() {
        return Some((cbam_task_manager_task_type::Gunzip, data, size, id, file_no));
    }

    if manager.binary_reader_completed && state == gunzipped_queue_next_pack_state::NoMorePacks {
        None
    } else {
        None
    }
}

#[doc = "Original function: CBamTaskManager::IgnoreRest (KMC/kmc_core/queues.h:2332)"]
pub fn cbam_task_manager_ignore_rest(
    manager: &mut cbam_task_manager,
    pmm_fastq: &mut cmemory_pool,
    _pmm_binary_file_reader: &mut cmemory_pool,
) {
    manager.ignore_rest = true;
    manager.bam_binary_part_queue.clear();
    gunzipped_queue_ignore_rest(&mut manager.gunzipped_queue, pmm_fastq);
}

// Locks and credits supply the blocking layer of CBamTaskManager. Its
// translated methods own the task order and completion state.
struct cbam_task_dispatcher {
    state: std::sync::Mutex<cbam_task_dispatcher_state>,
    changed: std::sync::Condvar,
    binary_limit: usize,
}

struct cbam_task_dispatcher_state {
    manager: cbam_task_manager,
    decoded_pool: cmemory_pool_with_bam_support,
    decoded_slots: std::collections::BTreeMap<u32, std::collections::VecDeque<u32>>,
    free_binary: Vec<Vec<u8>>,
}

impl cbam_task_dispatcher {
    fn new(workers: usize, part_size: u64) -> Self {
        let part_size = (part_size + (1 << 16)) as i64;
        let n_parts = (workers + 3) as i64;
        Self {
            state: std::sync::Mutex::new(cbam_task_dispatcher_state {
                manager: cbam_task_manager::default(),
                decoded_pool: cmemory_pool_with_bam_support_cmemory_pool_with_bam_support(
                    n_parts * part_size,
                    part_size,
                ),
                decoded_slots: std::collections::BTreeMap::new(),
                free_binary: Vec::new(),
            }),
            changed: std::sync::Condvar::new(),
            binary_limit: workers,
        }
    }

    fn push_binary_pack(&self, data: Vec<u8>, size: u64, id: u32, file_no: u32) -> bool {
        let mut state = self
            .changed
            .wait_while(self.state.lock().unwrap(), |state| {
                !state.manager.ignore_rest
                    && state.manager.bam_binary_part_queue.len() >= self.binary_limit
            })
            .unwrap();
        let pushed =
            cbam_task_manager_push_binary_pack(&mut state.manager, data, size, id, file_no);
        self.changed.notify_all();
        pushed
    }

    fn reserve_binary_part(&self, size: usize) -> Vec<u8> {
        let part = self.state.lock().unwrap().free_binary.pop();
        if let Some(mut part) = part {
            part.resize(size, 0);
            part
        } else {
            vec![0; size]
        }
    }

    fn free_binary_part(&self, part: Vec<u8>) {
        self.state.lock().unwrap().free_binary.push(part);
    }

    fn binary_reader_completed(&self, next_id: u32) {
        let mut state = self.state.lock().unwrap();
        cbam_task_manager_notify_binary_reader_completed(
            &mut state.manager,
            next_id.wrapping_sub(1),
        );
        self.changed.notify_all();
    }

    fn pop_task(
        &self,
    ) -> Option<(
        cbam_task_manager_task_type,
        Vec<u8>,
        u64,
        u32,
        u32,
        Option<u32>,
    )> {
        let mut state = self.state.lock().unwrap();
        loop {
            let previous_id = state.manager.gunzipped_queue.current_id;
            if let Some((kind, data, size, id, file_no)) =
                cbam_task_manager_pop_task(&mut state.manager)
            {
                let slot = (kind == cbam_task_manager_task_type::PrepareForSplitter)
                    .then(|| Self::pop_decoded_slot(&mut state, id));
                self.changed.notify_all();
                return Some((kind, data, size, id, file_no, slot));
            }
            let manager = &state.manager;
            let queue = &manager.gunzipped_queue;
            if manager.ignore_rest
                || (manager.binary_reader_completed
                    && !manager.splitters_preparer_is_working
                    && (queue.last_id == u32::MAX || queue.current_id > queue.last_id))
            {
                return None;
            }
            if queue.current_id != previous_id {
                self.changed.notify_all();
            }
            state = self.changed.wait(state).unwrap();
        }
    }

    fn reserve_gunzip_part(&self, id: u32) -> Option<(u32, Vec<u8>)> {
        let mut state = self.state.lock().unwrap();
        loop {
            if state.manager.ignore_rest {
                return None;
            }
            if let Some(slot) =
                cmemory_pool_with_bam_support_bam_reserve_gunzip(&mut state.decoded_pool, id)
            {
                return Some(Self::take_decoded_buffer(
                    &mut state.decoded_pool.base,
                    slot,
                ));
            }
            state = self.changed.wait(state).unwrap();
        }
    }

    fn reserve_prepare_part(&self) -> Option<(u32, Vec<u8>)> {
        let mut state = self.state.lock().unwrap();
        if state.manager.ignore_rest {
            return None;
        }
        let slot = cmemory_pool_reserve(&mut state.decoded_pool.base)
            .expect("BAM gunzip reserves a buffer for splitter preparation");
        Some(Self::take_decoded_buffer(
            &mut state.decoded_pool.base,
            slot,
        ))
    }

    fn take_decoded_buffer(pool: &mut cmemory_pool, slot: u32) -> (u32, Vec<u8>) {
        let mut part = std::mem::take(&mut pool.parts[slot as usize]);
        part.clear();
        (slot, part)
    }

    fn free_gunzip_part(&self, slot: u32, buffer: Vec<u8>) {
        let mut state = self.state.lock().unwrap();
        Self::return_decoded_buffer(&mut state.decoded_pool.base, slot, buffer);
        self.changed.notify_all();
    }

    fn return_decoded_buffer(pool: &mut cmemory_pool, slot: u32, mut buffer: Vec<u8>) {
        if buffer.capacity() > pool.part_size as usize {
            buffer = Vec::with_capacity(pool.part_size as usize);
        }
        pool.parts[slot as usize] = buffer;
        cmemory_pool_free(pool, slot);
    }

    fn push_gunzipped_part(&self, slot: u32, data: Vec<u8>, id: u32, file_no: u32) -> bool {
        let mut state = self.state.lock().unwrap();
        if state.manager.ignore_rest {
            Self::return_decoded_buffer(&mut state.decoded_pool.base, slot, data);
            return false;
        }
        let size = data.len() as u64;
        if !cbam_task_manager_push_gunzipped_part(&mut state.manager, data, size, id, file_no) {
            unreachable!("BAM task manager stop checked under lock");
        }
        state.decoded_slots.entry(id).or_default().push_back(slot);
        self.changed.notify_all();
        true
    }

    fn pop_decoded_slot(state: &mut cbam_task_dispatcher_state, id: u32) -> u32 {
        let entry = state
            .decoded_slots
            .get_mut(&id)
            .expect("decoded BAM part slot");
        let slot = entry.pop_front().expect("decoded BAM part slot");
        if entry.is_empty() {
            state.decoded_slots.remove(&id);
        }
        slot
    }

    fn take_next_prepare_for_splitter_task_if_exists(
        &self,
    ) -> Option<(Vec<u8>, u64, u32, u32, u32)> {
        let mut state = self.state.lock().unwrap();
        let (data, size, id, file_no) =
            cbam_task_manager_take_next_prepare_for_splitter_task_if_exists(&mut state.manager)?;
        let slot = Self::pop_decoded_slot(&mut state, id);
        Some((data, size, id, file_no, slot))
    }

    fn notify_id_finished(&self, id: u32) {
        let mut state = self.state.lock().unwrap();
        cbam_task_manager_notify_id_finished(&mut state.manager, id);
        cmemory_pool_with_bam_support_bam_notify_id_finished(&mut state.decoded_pool, id);
        self.changed.notify_all();
    }

    fn take_prepare_state(&self) -> ssplitter_prepare_state {
        std::mem::take(&mut self.state.lock().unwrap().manager.splitter_prepare_state)
    }

    fn notify_splitter_prepare_task_done(&self, mut prepare: ssplitter_prepare_state) {
        let mut state = self.state.lock().unwrap();
        if state.manager.ignore_rest {
            Self::free_prepare_buffer(&mut state.decoded_pool.base, &mut prepare);
        } else {
            state.manager.splitter_prepare_state = prepare;
        }
        cbam_task_manager_notify_splitter_prepare_task_done(&mut state.manager);
        self.changed.notify_all();
    }

    fn free_prepare_buffer(pool: &mut cmemory_pool, prepare: &mut ssplitter_prepare_state) {
        if let Some(slot) = prepare.prev_part_slot.take() {
            let buffer = prepare
                .prev_part_data
                .take()
                .expect("BAM record carry buffer");
            Self::return_decoded_buffer(pool, slot, buffer);
        }
    }

    fn ignore_rest(&self) {
        let mut lock = self.state.lock().unwrap();
        let state = &mut *lock;
        for (id, slots) in std::mem::take(&mut state.decoded_slots) {
            let parts = state
                .manager
                .gunzipped_queue
                .m
                .get_mut(&id)
                .expect("decoded BAM parts");
            for (slot, (data, ..)) in slots.into_iter().zip(parts) {
                Self::return_decoded_buffer(
                    &mut state.decoded_pool.base,
                    slot,
                    std::mem::take(data),
                );
            }
        }
        Self::free_prepare_buffer(
            &mut state.decoded_pool.base,
            &mut state.manager.splitter_prepare_state,
        );
        cbam_task_manager_ignore_rest(
            &mut state.manager,
            &mut state.decoded_pool.base,
            &mut cmemory_pool::default(),
        );
        self.changed.notify_all();
    }
}

#[doc = "Original function: CRadixMSDTaskskDesc::CRadixMSDTaskskDesc (KMC/kmc_core/radix.h:134)"]
pub fn cradix_msdtasksk_desc_cradix_msdtasksk_desc(
    kmers: Vec<u8>,
    tmp: Vec<u8>,
    n_recs: u64,
    byte: u32,
) -> cradix_msdtasksk_desc {
    cradix_msdtasksk_desc {
        kmers,
        tmp,
        n_recs,
        byte,
    }
}

#[doc = "Original function: CRadixMSDTaskskDesc::operator< (KMC/kmc_core/radix.h:138)"]
pub fn cradix_msdtasksk_desc_operator_less(
    task: &cradix_msdtasksk_desc,
    x: &cradix_msdtasksk_desc,
) -> bool {
    task.n_recs < x.n_recs
}

#[doc = "Original function: CRadixMSDTasksQueue::push (KMC/kmc_core/radix.h:155)"]
pub fn cradix_msdtasks_queue_push(
    queue: &mut cradix_msdtasks_queue,
    kmers: Vec<u8>,
    tmp: Vec<u8>,
    n: u64,
    byte: u32,
) {
    queue.tasks_in_progress = queue.tasks_in_progress.wrapping_add(1);
    queue
        .tasks
        .push(cradix_msdtasksk_desc_cradix_msdtasksk_desc(
            kmers, tmp, n, byte,
        ));
}

#[doc = "Original function: CRadixMSDTasksQueue::pop (KMC/kmc_core/radix.h:165)"]
pub fn cradix_msdtasks_queue_pop(
    queue: &mut cradix_msdtasks_queue,
) -> Option<(Vec<u8>, Vec<u8>, u64, u32)> {
    if queue.tasks_in_progress == 0 {
        return None;
    }
    let pos = queue
        .tasks
        .iter()
        .enumerate()
        .max_by_key(|(_, task)| task.n_recs)
        .map(|(pos, _)| pos)?;
    let task = queue.tasks.swap_remove(pos);
    Some((task.kmers, task.tmp, task.n_recs, task.byte))
}

#[doc = "Original function: CRadixMSDTasksQueue::notify_task_finished (KMC/kmc_core/radix.h:187)"]
pub fn cradix_msdtasks_queue_notify_task_finished(queue: &mut cradix_msdtasks_queue) {
    queue.tasks_in_progress = queue.tasks_in_progress.wrapping_sub(1);
}

#[doc = "Original function: CRadixMSDTaskskDesc::CRadixMSDTaskskDesc (KMC/kmc_core/raduls_impl.h:153)"]
pub fn cradix_msdtasksk_desc_6ff38802_cradix_msdtasksk_desc(
    kmers: Vec<u8>,
    tmp: Vec<u8>,
    n_recs: u64,
    byte: u32,
    is_narrow: bool,
) -> cradix_msdtasksk_desc_6ff38802 {
    cradix_msdtasksk_desc_6ff38802 {
        kmers,
        tmp,
        n_recs,
        byte,
        is_narrow,
    }
}

#[doc = "Original function: CRadixMSDTaskskDesc::operator< (KMC/kmc_core/raduls_impl.h:157)"]
pub fn cradix_msdtasksk_desc_6ff38802_operator_less(
    task: &cradix_msdtasksk_desc_6ff38802,
    x: &cradix_msdtasksk_desc_6ff38802,
) -> bool {
    task.n_recs < x.n_recs
}

#[doc = "Original function: CRadixMSDTasksQueue::push (KMC/kmc_core/raduls_impl.h:173)"]
pub fn cradix_msdtasks_queue_e4664fbb_push(
    queue: &mut cradix_msdtasks_queue_e4664fbb,
    kmers: Vec<u8>,
    tmp: Vec<u8>,
    n: u64,
    byte: u32,
    is_narrow: bool,
) {
    queue.tasks_in_progress = queue.tasks_in_progress.wrapping_add(1);
    queue
        .tasks
        .push(cradix_msdtasksk_desc_6ff38802_cradix_msdtasksk_desc(
            kmers, tmp, n, byte, is_narrow,
        ));
}

#[doc = "Original function: CRadixMSDTasksQueue::pop (KMC/kmc_core/raduls_impl.h:183)"]
pub fn cradix_msdtasks_queue_e4664fbb_pop(
    queue: &mut cradix_msdtasks_queue_e4664fbb,
) -> Option<(Vec<u8>, Vec<u8>, u64, u32, bool)> {
    if queue.tasks_in_progress == 0 {
        return None;
    }
    let pos = queue
        .tasks
        .iter()
        .enumerate()
        .max_by_key(|(_, task)| task.n_recs)
        .map(|(pos, _)| pos)?;
    let task = queue.tasks.swap_remove(pos);
    Some((task.kmers, task.tmp, task.n_recs, task.byte, task.is_narrow))
}

#[doc = "Original function: CRadixMSDTasksQueue::notify_task_finished (KMC/kmc_core/raduls_impl.h:203)"]
pub fn cradix_msdtasks_queue_e4664fbb_notify_task_finished(
    queue: &mut cradix_msdtasks_queue_e4664fbb,
) {
    queue.tasks_in_progress = queue.tasks_in_progress.wrapping_sub(1);
}

#[doc = "Original function: CKmer::CKmer (KMC/kmc_core/kmer.h:22)"]
pub fn ckmer_ckmer(size: u32) -> ckmer {
    ckmer {
        data: vec![0; size as usize],
        kmer_size: size,
    }
}

#[doc = "Original function: CKmer::set (KMC/kmc_core/kmer.h:66)"]
pub fn ckmer_set(kmer: &mut ckmer, x: &ckmer) {
    kmer.data.resize(x.data.len(), 0);
    kmer.data.copy_from_slice(&x.data);
    kmer.kmer_size = x.kmer_size;
}

#[doc = "Original function: CKmer::to_kxmer (KMC/kmc_core/kmer.h:80)"]
pub fn ckmer_to_kxmer(kmer: &ckmer, x_size: u32) -> ckmer {
    let mut x = ckmer_ckmer(x_size);
    if x_size > 0 {
        x.data[x_size as usize - 1] = 0;
    }
    for i in 0..kmer.data.len().min(x.data.len()) {
        x.data[i] = kmer.data[i];
    }
    x
}

#[doc = "Original function: CKmer::from_kxmer (KMC/kmc_core/kmer.h:94)"]
pub fn ckmer_from_kxmer(kmer: &mut ckmer, x: &ckmer, shr: u32, mask: &ckmer) {
    kmer.data.resize(mask.data.len(), 0);
    kmer.kmer_size = mask.kmer_size;
    if shr != 0 {
        let bit_shift = 2 * shr;
        for i in 0..mask.data.len().saturating_sub(1) {
            let right = x
                .data
                .get(i)
                .copied()
                .unwrap_or_default()
                .wrapping_shr(bit_shift);
            let left = x
                .data
                .get(i + 1)
                .copied()
                .unwrap_or_default()
                .wrapping_shl(64u32.wrapping_sub(bit_shift));
            kmer.data[i] = (right.wrapping_add(left)) & mask.data[i];
        }
        if let Some(last) = mask.data.len().checked_sub(1) {
            kmer.data[last] = x
                .data
                .get(last)
                .copied()
                .unwrap_or_default()
                .wrapping_shr(bit_shift)
                & mask.data[last];
        }
    } else {
        for i in 0..mask.data.len() {
            kmer.data[i] = x.data.get(i).copied().unwrap_or_default() & mask.data[i];
        }
    }
}

#[doc = "Original function: CKmer::mask (KMC/kmc_core/kmer.h:128)"]
pub fn ckmer_mask(kmer: &mut ckmer, x: &ckmer) {
    for i in 0..kmer.data.len().min(x.data.len()) {
        kmer.data[i] &= x.data[i];
    }
}

#[doc = "Original function: CKmer::end_mask (KMC/kmc_core/kmer.h:140)"]
pub fn ckmer_end_mask(kmer: &ckmer, mask: u32) -> u32 {
    kmer.data.first().copied().unwrap_or_default() as u32 & mask
}

#[doc = "Original function: CKmer::set_2bits (KMC/kmc_core/kmer.h:145)"]
pub fn ckmer_set_2bits(kmer: &mut ckmer, x: u64, p: u32) {
    let idx = (p >> 6) as usize;
    if idx >= kmer.data.len() {
        kmer.data.resize(idx + 1, 0);
    }
    kmer.data[idx] = kmer.data[idx].wrapping_add(x.wrapping_shl(p & 63));
}

#[doc = "Original function: CKmer::get_2bits (KMC/kmc_core/kmer.h:150)"]
pub fn ckmer_get_2bits(kmer: &ckmer, p: u32) -> u8 {
    ((kmer
        .data
        .get((p >> 6) as usize)
        .copied()
        .unwrap_or_default()
        .wrapping_shr(p & 63))
        & 3) as u8
}

#[doc = "Original function: CKmer::SHR_insert_2bits (KMC/kmc_core/kmer.h:155)"]
pub fn ckmer_shr_insert_2bits(kmer: &mut ckmer, x: u64, p: u32) {
    if kmer.data.is_empty() {
        return;
    }
    for i in 0..kmer.data.len().saturating_sub(1) {
        kmer.data[i] = (kmer.data[i] >> 2).wrapping_add(kmer.data[i + 1] << 62);
    }
    let last = kmer.data.len() - 1;
    kmer.data[last] >>= 2;
    ckmer_set_2bits(kmer, x, p);
}

#[doc = "Original function: CKmer::SHR (KMC/kmc_core/kmer.h:176)"]
pub fn ckmer_shr(kmer: &mut ckmer, p: u32) {
    if kmer.data.is_empty() || p == 0 {
        return;
    }
    let bit_shift = 2 * p;
    for i in 0..kmer.data.len().saturating_sub(1) {
        kmer.data[i] = kmer.data[i]
            .wrapping_shr(bit_shift)
            .wrapping_add(kmer.data[i + 1].wrapping_shl(64u32.wrapping_sub(bit_shift)));
    }
    let last = kmer.data.len() - 1;
    kmer.data[last] = kmer.data[last].wrapping_shr(bit_shift);
}

#[doc = "Original function: CKmer::SHL (KMC/kmc_core/kmer.h:193)"]
pub fn ckmer_shl(kmer: &mut ckmer, p: u32) {
    if kmer.data.is_empty() || p == 0 {
        return;
    }
    let bit_shift = 2 * p;
    for i in (1..kmer.data.len()).rev() {
        kmer.data[i] = kmer.data[i]
            .wrapping_shl(bit_shift)
            .wrapping_add(kmer.data[i - 1].wrapping_shr(64u32.wrapping_sub(bit_shift)));
    }
    kmer.data[0] = kmer.data[0].wrapping_shl(bit_shift);
}

#[doc = "Original function: CKmer::SHL_insert_2bits (KMC/kmc_core/kmer.h:211)"]
pub fn ckmer_shl_insert_2bits(kmer: &mut ckmer, x: u64) {
    if kmer.data.is_empty() {
        return;
    }
    for i in (1..kmer.data.len()).rev() {
        kmer.data[i] = (kmer.data[i] << 2).wrapping_add(kmer.data[i - 1] >> 62);
    }
    kmer.data[0] = (kmer.data[0] << 2).wrapping_add(x);
}

#[doc = "Original function: CKmer::get_byte (KMC/kmc_core/kmer.h:229)"]
pub fn ckmer_get_byte(kmer: &ckmer, p: u32) -> u8 {
    ((kmer
        .data
        .get((p >> 3) as usize)
        .copied()
        .unwrap_or_default()
        >> ((p << 3) & 63))
        & 0xff) as u8
}

#[doc = "Original function: CKmer::set_byte (KMC/kmc_core/kmer.h:235)"]
pub fn ckmer_set_byte(kmer: &mut ckmer, p: u32, x: u8) {
    let idx = (p >> 3) as usize;
    if idx >= kmer.data.len() {
        kmer.data.resize(idx + 1, 0);
    }
    kmer.data[idx] = kmer.data[idx].wrapping_add((x as u64).wrapping_shl((p & 7) << 3));
}

#[doc = "Original function: CKmer::set_bits (KMC/kmc_core/kmer.h:241)"]
pub fn ckmer_set_bits(kmer: &mut ckmer, p: u32, n: u32, x: u64) {
    let idx = (p >> 6) as usize;
    if idx >= kmer.data.len() {
        kmer.data.resize(idx + 1, 0);
    }
    kmer.data[idx] = kmer.data[idx].wrapping_add(x.wrapping_shl(p & 63));
    let end_idx = ((p + n - 1) >> 6) as usize;
    if idx != end_idx {
        if idx + 1 >= kmer.data.len() {
            kmer.data.resize(idx + 2, 0);
        }
        kmer.data[idx + 1] =
            kmer.data[idx + 1].wrapping_add(x.wrapping_shr(64u32.wrapping_sub(p & 63)));
    }
}

#[doc = "Original function: CKmer::operator== (KMC/kmc_core/kmer.h:250)"]
pub fn ckmer_operator_equal(kmer: &ckmer, x: &ckmer) -> bool {
    kmer.data == x.data
}

#[doc = "Original function: CKmer::operator< (KMC/kmc_core/kmer.h:259)"]
pub fn ckmer_operator_less(kmer: &ckmer, x: &ckmer) -> bool {
    for i in (0..kmer.data.len().min(x.data.len())).rev() {
        if kmer.data[i] < x.data[i] {
            return true;
        }
        if kmer.data[i] > x.data[i] {
            return false;
        }
    }
    false
}

#[doc = "Original function: CKmer::clear (KMC/kmc_core/kmer.h:269)"]
pub fn ckmer_clear(kmer: &mut ckmer) {
    for x in &mut kmer.data {
        *x = 0;
    }
}

#[doc = "Original function: CKmer::remove_suffix (KMC/kmc_core/kmer.h:281)"]
pub fn ckmer_remove_suffix(kmer: &ckmer, n: u32) -> u64 {
    let p = (n >> 6) as usize;
    let r = n & 63;
    if p + 1 >= kmer.data.len() {
        kmer.data
            .get(p)
            .copied()
            .unwrap_or_default()
            .wrapping_shr(r)
    } else {
        kmer.data[p + 1]
            .wrapping_shl(64u32.wrapping_sub(r))
            .wrapping_add(kmer.data[p].wrapping_shr(r))
    }
}

#[doc = "Original function: CKmer::set_n_1 (KMC/kmc_core/kmer.h:291)"]
pub fn ckmer_set_n_1(kmer: &mut ckmer, n: u32) {
    ckmer_clear(kmer);
    for i in 0..(n >> 6) {
        if let Some(word) = kmer.data.get_mut(i as usize) {
            *word = !0u64;
        }
    }
    let r = n & 63;
    if r != 0 {
        let idx = (n >> 6) as usize;
        if idx >= kmer.data.len() {
            kmer.data.resize(idx + 1, 0);
        }
        kmer.data[idx] = (1u64 << r) - 1;
    }
}

#[doc = "Original function: CKmer::set_n_01 (KMC/kmc_core/kmer.h:306)"]
pub fn ckmer_set_n_01(kmer: &mut ckmer, n: u32) {
    ckmer_clear(kmer);
    for i in 0..n {
        if i & 1 == 0 {
            let idx = (i >> 6) as usize;
            if idx >= kmer.data.len() {
                kmer.data.resize(idx + 1, 0);
            }
            kmer.data[idx] = kmer.data[idx].wrapping_add(1u64.wrapping_shl(i & 63));
        }
    }
}

#[doc = "Original function: CKmer::store (KMC/kmc_core/kmer.h:317)"]
pub fn ckmer_store(kmer: &ckmer, n: i32) -> Vec<u8> {
    let mut buffer = Vec::with_capacity(n.max(0) as usize);
    for i in (0..n).rev() {
        buffer.push(ckmer_get_byte(kmer, i as u32));
    }
    buffer
}

#[doc = "Original function: CKmer::store (KMC/kmc_core/kmer.h:324)"]
pub fn ckmer_store_03be8968(kmer: &ckmer, buffer: &mut Vec<u8>, p: i32, n: i32) {
    let mut out_pos = p.max(0) as usize;
    if buffer.len() < out_pos + n.max(0) as usize {
        buffer.resize(out_pos + n.max(0) as usize, 0);
    }
    for i in (0..n).rev() {
        buffer[out_pos] = ckmer_get_byte(kmer, i as u32);
        out_pos += 1;
    }
}

#[doc = "Original function: CKmer::load (KMC/kmc_core/kmer.h:331)"]
pub fn ckmer_load(kmer: &mut ckmer, buffer: &[u8], n: i32) {
    ckmer_clear(kmer);
    let mut pos = 0usize;
    for i in (0..n).rev() {
        if let Some(&b) = buffer.get(pos) {
            ckmer_set_byte(kmer, i as u32, b);
        }
        pos += 1;
    }
}

#[doc = "Original function: CKmer::get_symbol (KMC/kmc_core/kmer.h:339)"]
pub fn ckmer_get_symbol(kmer: &ckmer, p: i32) -> char {
    let x = ((kmer
        .data
        .get((p >> 5) as usize)
        .copied()
        .unwrap_or_default()
        >> (2 * (p & 31)))
        & 3) as u32;
    match x {
        0 => 'A',
        1 => 'C',
        2 => 'G',
        _ => 'T',
    }
}

#[doc = "Original function: CKmer::fill_T (KMC/kmc_core/kmer.h:353)"]
pub fn ckmer_fill_t(kmer: &mut ckmer) {
    for x in &mut kmer.data {
        *x = !0u64;
    }
}

#[doc = "Original function: CKmer::random_init (KMC/kmc_core/kmer.h:361)"]
pub fn ckmer_random_init(kmer: &mut ckmer, pos: u32, value: u64) {
    let pos = pos as usize;
    if pos >= kmer.data.len() {
        kmer.data.resize(pos + 1, 0);
    }
    kmer.data[pos] = value;
}

#[derive(Clone, Copy)]
enum csmall_sort_algorithm {
    Std,
    Insertion,
    HybridInsertion,
    Shell7,
    Shell8,
    Shell10,
}

const CSMALL_SORT_ALGORITHMS: [csmall_sort_algorithm; 6] = [
    csmall_sort_algorithm::Std,
    csmall_sort_algorithm::Insertion,
    csmall_sort_algorithm::HybridInsertion,
    csmall_sort_algorithm::Shell7,
    csmall_sort_algorithm::Shell8,
    csmall_sort_algorithm::Shell10,
];
const CSMALL_SORT_ARRAY_SIZE: usize = 20 << 10;
static CSMALL_SORTERS: [std::sync::OnceLock<Vec<csmall_sort_algorithm>>; 8] =
    [const { std::sync::OnceLock::new() }; 8];

impl csmall_sort_algorithm {
    fn function<K: bin_kmer>(self) -> fn(&mut [K]) {
        match self {
            Self::Std => csmall_sort_std_sort,
            Self::Insertion => csmall_sort_ins_sort_loop,
            Self::HybridInsertion => csmall_sort_ins_sort_hybrid,
            Self::Shell7 => csmall_sort_shell_sort_1_7,
            Self::Shell8 => csmall_sort_shell_sort_1_8,
            Self::Shell10 => csmall_sort_shell_sort_1_10,
        }
    }
}

/// The default-seeded std::mt19937_64 used by the upstream calibration.
struct mt19937_64 {
    state: [u64; 312],
    index: usize,
}

impl mt19937_64 {
    fn new() -> Self {
        let mut state = [5489u64; 312];
        for i in 1..state.len() {
            let x = state[i - 1];
            state[i] = (x ^ (x >> 62))
                .wrapping_mul(6364136223846793005)
                .wrapping_add(i as u64);
        }
        Self { state, index: 312 }
    }

    fn next(&mut self) -> u64 {
        if self.index == self.state.len() {
            for i in 0..self.state.len() {
                let low_mask = (1 << 31) - 1;
                let y = (self.state[i] & !low_mask) | (self.state[(i + 1) % 312] & low_mask);
                let twist = if y & 1 == 0 { 0 } else { 0xb5026f5aa96619e9 };
                self.state[i] = self.state[(i + 156) % 312] ^ (y >> 1) ^ twist;
            }
            self.index = 0;
        }
        let mut y = self.state[self.index];
        self.index += 1;
        y ^= (y >> 29) & 0x5555555555555555;
        y ^= (y << 17) & 0x71d67fffeda60000;
        y ^= (y << 37) & 0xfff7eee000000000;
        y ^ (y >> 43)
    }
}

#[doc = "Original function: CSmallSort::PrepareArray (KMC/kmc_core/small_sort.h:47)"]
fn csmall_sort_prepare_array<const WORDS: usize>() -> (Vec<[u64; WORDS]>, Vec<[u64; WORDS]>) {
    let mut random = mt19937_64::new();
    let original = (0..CSMALL_SORT_ARRAY_SIZE)
        .map(|_| std::array::from_fn(|_| random.next()))
        .collect();
    (vec![[0; WORDS]; CSMALL_SORT_ARRAY_SIZE], original)
}

#[doc = "Original function: CSmallSort::ReleaseArray (KMC/kmc_core/small_sort.h:62)"]
fn csmall_sort_release_array<const WORDS: usize>(arrays: (Vec<[u64; WORDS]>, Vec<[u64; WORDS]>)) {
    drop(arrays);
}

#[doc = "Original function: CSmallSort::EvaluateAlgorithms (KMC/kmc_core/small_sort.h:68)"]
fn csmall_sort_evaluate_algorithms<const WORDS: usize>(
    data: &mut [[u64; WORDS]],
    original: &[[u64; WORDS]],
    max_small_size: usize,
) -> Vec<[f64; CSMALL_SORT_ALGORITHMS.len()]> {
    let mut times = vec![[0.0; CSMALL_SORT_ALGORITHMS.len()]; max_small_size + 1];
    for (size, times) in times.iter_mut().enumerate().skip(1) {
        for (elapsed, algorithm) in times.iter_mut().zip(CSMALL_SORT_ALGORITHMS) {
            data.copy_from_slice(original);
            let sort = algorithm.function::<[u64; WORDS]>();
            let start = Instant::now();
            // Upstream excludes the final group when it ends exactly at ArraySize.
            let last = data.len() - 1;
            for part in data[..last].chunks_exact_mut(size) {
                sort(part);
            }
            *elapsed = start.elapsed().as_secs_f64() / (data.len() / size) as f64;
            std::hint::black_box(&*data);
        }
    }
    times
}

#[doc = "Original function: CSmallSort::SmoothTimes (KMC/kmc_core/small_sort.h:105)"]
fn csmall_sort_smooth_times(times: &mut [[f64; CSMALL_SORT_ALGORITHMS.len()]]) {
    for size in (1..times.len()).rev() {
        for algorithm in 0..CSMALL_SORT_ALGORITHMS.len() {
            times[size - 1][algorithm] = times[size - 1][algorithm].min(times[size][algorithm]);
        }
    }
}

#[doc = "Original function: CSmallSort::SelectBestSorters (KMC/kmc_core/small_sort.h:118)"]
fn csmall_sort_select_best_sorters(
    times: &[[f64; CSMALL_SORT_ALGORITHMS.len()]],
) -> Vec<csmall_sort_algorithm> {
    times
        .iter()
        .map(|times| {
            let mut best = 0;
            for index in 1..times.len() {
                if times[index] < times[best] {
                    best = index;
                }
            }
            CSMALL_SORT_ALGORITHMS[best]
        })
        .collect()
}

#[doc = "Original function: CSmallSort::Adjust (KMC/kmc_core/small_sort.h:154)"]
fn csmall_sort_adjust_width<const WORDS: usize>(max_small_size: usize) {
    CSMALL_SORTERS[WORDS - 1].get_or_init(|| {
        let mut arrays = csmall_sort_prepare_array::<WORDS>();
        let mut times = csmall_sort_evaluate_algorithms(&mut arrays.0, &arrays.1, max_small_size);
        csmall_sort_smooth_times(&mut times);
        let selected = csmall_sort_select_best_sorters(&times);
        csmall_sort_release_array(arrays);
        selected
    });
}

fn csmall_sort_adjust_stage2(words: u32) {
    match words {
        1 => csmall_sort_adjust_width::<1>(384),
        2 => csmall_sort_adjust_width::<2>(384),
        3 => csmall_sort_adjust_width::<3>(384),
        4 => csmall_sort_adjust_width::<4>(384),
        5 => csmall_sort_adjust_width::<5>(384),
        6 => csmall_sort_adjust_width::<6>(384),
        7 => csmall_sort_adjust_width::<7>(384),
        8 => csmall_sort_adjust_width::<8>(384),
        _ => unreachable!("invalid packed k-mer width"),
    }
}

#[doc = "Original function: CSmallSort::std_sort (KMC/kmc_core/small_sort.h:202)"]
fn csmall_sort_std_sort<K: bin_kmer>(records: &mut [K]) {
    records.sort_unstable_by(K::compare);
}

#[doc = "Original function: CSmallSort::ins_sort_loop (KMC/kmc_core/small_sort.h:208)"]
fn csmall_sort_ins_sort_loop<K: bin_kmer>(records: &mut [K]) {
    for i in 1..records.len() {
        K::small_sort_insert::<1>(records, i);
    }
}

#[doc = "Original function: CSmallSort::ins_sort_macro (KMC/kmc_core/small_sort.h:349)"]
fn csmall_sort_ins_sort_macro<K: bin_kmer>(records: &mut [K]) {
    debug_assert!(records.len() <= 8);
    macro_rules! insert {
        ($($i:literal),*) => {
            $(if records.len() > $i { K::small_sort_insert::<1>(records, $i); })*
        };
    }
    insert!(1, 2, 3, 4, 5, 6, 7);
}

#[doc = "Original function: CSmallSort::ins_sort_hybrid (KMC/kmc_core/small_sort.h:434)"]
fn csmall_sort_ins_sort_hybrid<K: bin_kmer>(records: &mut [K]) {
    let split = records.len().min(8);
    csmall_sort_ins_sort_macro(&mut records[..split]);
    for i in 8..records.len() {
        K::small_sort_insert::<1>(records, i);
    }
}

fn csmall_sort_shell_sort<K: bin_kmer, const GAP: usize>(records: &mut [K]) {
    for i in GAP..records.len() {
        K::small_sort_insert::<GAP>(records, i);
    }
    csmall_sort_ins_sort_loop(records);
}

#[doc = "Original function: CSmallSort::shell_sort_1_7 (KMC/kmc_core/small_sort.h:465)"]
fn csmall_sort_shell_sort_1_7<K: bin_kmer>(records: &mut [K]) {
    csmall_sort_shell_sort::<K, 7>(records);
}

#[doc = "Original function: CSmallSort::shell_sort_1_8 (KMC/kmc_core/small_sort.h:498)"]
fn csmall_sort_shell_sort_1_8<K: bin_kmer>(records: &mut [K]) {
    csmall_sort_shell_sort::<K, 8>(records);
}

#[doc = "Original function: CSmallSort::shell_sort_1_10 (KMC/kmc_core/small_sort.h:530)"]
fn csmall_sort_shell_sort_1_10<K: bin_kmer>(records: &mut [K]) {
    csmall_sort_shell_sort::<K, 10>(records);
}

#[doc = "Original function: CSmallSort::CSmallSort (KMC/kmc_core/small_sort.h:30)"]
pub fn csmall_sort_csmall_sort() -> csmall_sort {
    csmall_sort::default()
}

#[doc = "Original function: CSmallSort::~CSmallSort (KMC/kmc_core/small_sort.h:30)"]
pub fn csmall_sort_destructor_csmall_sort(_sorter: &mut csmall_sort) {}

/// Preserve the public Rust compatibility state for standalone small sorts.
pub fn csmall_sort_adjust(sorter: &mut csmall_sort, max_small_size: u32) {
    if sorter.adjusted {
        return;
    }
    sorter.max_small_size = max_small_size;
    sorter.adjusted = true;
}

#[doc = "Original function: CSmallSort::Sort (KMC/kmc_core/small_sort.h:175)"]
pub fn csmall_sort_sort<K: bin_kmer>(_sorter: &csmall_sort, ptr: &mut [K]) {
    let words = ptr.first().map_or(0, |kmer| kmer.words().len());
    let algorithm = words
        .checked_sub(1)
        .and_then(|index| CSMALL_SORTERS.get(index))
        .and_then(std::sync::OnceLock::get)
        .and_then(|sorters| sorters.get(ptr.len()))
        .copied()
        .unwrap_or(csmall_sort_algorithm::Std);
    algorithm.function::<K>()(ptr);
}

#[doc = "Original function: get_small_sort_threshold (KMC/kmc_core/radix.h:29)"]
fn get_small_sort_threshold(_word_count: usize) -> usize {
    // All upstream word sizes use the same threshold.
    384
}

#[doc = "Original function: SmallSortDispatch (KMC/kmc_core/radix.h:38)"]
fn small_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    csmall_sort_sort(&csmall_sort::default(), kmers);
}

#[doc = "Original function: ShellSortDispatch (KMC/kmc_core/radix.h:70)"]
pub fn shell_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    for i in 8..kmers.len() {
        let mut j = i;
        while j >= 8 && kmers[j].compare(&kmers[j - 8]).is_lt() {
            kmers.swap(j, j - 8);
            j -= 8;
        }
    }
    insertion_sort_dispatch(kmers);
}

#[doc = "Original function: InsertionSortDispatch (KMC/kmc_core/radix.h:102)"]
pub fn insertion_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    for i in 1..kmers.len() {
        let mut j = i;
        while j > 0 && kmers[j].compare(&kmers[j - 1]).is_lt() {
            kmers.swap(j, j - 1);
            j -= 1;
        }
    }
}

#[doc = "Original function: StdSortDispatch (KMC/kmc_core/radix.h:121)"]
pub fn std_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    csmall_sort_std_sort(kmers);
}

#[doc = "Original function: CRadixSorterMSD::CRadixSorterMSD (KMC/kmc_core/radix.h:449)"]
pub fn cradix_sorter_msd_cradix_sorter_msd(use_queue_min_recs: u64) -> cradix_sorter_msd {
    cradix_sorter_msd {
        use_queue_min_recs,
        processed_tasks: 0,
    }
}

// Compute the bucket boundaries and move each record to its stable position in the scratch
// buffer. A worker owns disjoint source and destination ranges during the scatter, including
// when several workers have records for the same bucket.
fn radix_msd_partition<K: bin_kmer, C: radix_counter>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    n_threads: usize,
) -> [usize; 257] {
    let count = |records: &[K]| radix_histogram::<K, C>(records, byte);
    let n_threads = n_threads.min(kmers.len().div_ceil(4096)).max(1);
    let mut bounds = [0; 257];
    if n_threads == 1 {
        let hist = count(kmers);
        for (i, n) in hist.into_iter().enumerate() {
            bounds[i + 1] = bounds[i] + n.index();
        }
        let mut positions = bounds;
        for kmer in kmers {
            let bucket = kmer.byte(byte) as usize;
            kmer.scatter_to(&mut tmp[positions[bucket]]);
            positions[bucket] += 1;
        }
        return bounds;
    }

    let per_thread = kmers.len().div_ceil(n_threads);
    let histos = std::thread::scope(|scope| {
        let workers: Vec<_> = kmers
            .chunks(per_thread)
            .map(|part| scope.spawn(move || count(part)))
            .collect();
        workers
            .into_iter()
            .map(|worker| worker.join().unwrap())
            .collect::<Vec<_>>()
    });
    let mut dests: Vec<_> = histos.iter().map(|_| Vec::with_capacity(256)).collect();
    let mut remaining = tmp;
    for bucket in 0..256 {
        let mut size = 0;
        for (hist, destination) in histos.iter().zip(&mut dests) {
            let (part, rest) = remaining.split_at_mut(hist[bucket].index());
            destination.push(part);
            remaining = rest;
            size += hist[bucket].index();
        }
        bounds[bucket + 1] = bounds[bucket] + size;
    }
    std::thread::scope(|scope| {
        for (source, mut destination) in kmers.chunks_mut(per_thread).zip(dests) {
            scope.spawn(move || {
                let mut positions = [0; 256];
                for kmer in source {
                    let bucket = kmer.byte(byte) as usize;
                    kmer.scatter_to(&mut destination[bucket][positions[bucket]]);
                    positions[bucket] += 1;
                }
            });
        }
    });
    bounds
}

// Both upstream CRadixMSDTaskskDesc templates differ only in metadata.
struct radix_msd_task<'a, K, M> {
    kmers: &'a mut [K],
    tmp: &'a mut [K],
    byte: u32,
    meta: M,
}

// CRadixMSDTaskskDesc::operator< (radix.h:138, raduls_impl.h:157).
impl<K, M> Ord for radix_msd_task<'_, K, M> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.kmers.len().cmp(&other.kmers.len())
    }
}

impl<K, M> PartialOrd for radix_msd_task<'_, K, M> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<K, M> PartialEq for radix_msd_task<'_, K, M> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl<K, M> Eq for radix_msd_task<'_, K, M> {}

struct radix_msd_queue_state<'a, K, M> {
    tasks: std::collections::BinaryHeap<radix_msd_task<'a, K, M>>,
    tasks_in_progress: usize,
}

// CRadixMSDTasksQueue (radix.h:147, raduls_impl.h:166), parameterized by
// the portable () or RADULS bool task metadata.
struct radix_msd_queue<'a, K, M> {
    state: std::sync::Mutex<radix_msd_queue_state<'a, K, M>>,
    ready: std::sync::Condvar,
}

impl<'a, K, M> radix_msd_queue<'a, K, M> {
    fn new() -> Self {
        Self {
            state: std::sync::Mutex::new(radix_msd_queue_state {
                tasks: std::collections::BinaryHeap::new(),
                tasks_in_progress: 0,
            }),
            ready: std::sync::Condvar::new(),
        }
    }

    fn push(&self, kmers: &'a mut [K], tmp: &'a mut [K], byte: u32, meta: M) {
        let mut state = self.state.lock().unwrap();
        state.tasks_in_progress += 1;
        state.tasks.push(radix_msd_task {
            kmers,
            tmp,
            byte,
            meta,
        });
        if state.tasks.len() == 1 {
            self.ready.notify_all();
        }
    }

    fn pop(&self) -> Option<radix_msd_task<'a, K, M>> {
        let state = self.state.lock().unwrap();
        let mut state = self
            .ready
            .wait_while(state, |state| {
                state.tasks.is_empty() && state.tasks_in_progress != 0
            })
            .unwrap();
        state.tasks.pop()
    }

    fn notify_task_finished(&self) {
        let mut state = self.state.lock().unwrap();
        state.tasks_in_progress -= 1;
        if state.tasks_in_progress == 0 {
            self.ready.notify_all();
        }
    }
}

// Keep waiting workers able to terminate if a Rust worker panics.
struct radix_msd_task_completion<'q, 'a, K, M>(&'q radix_msd_queue<'a, K, M>);

impl<K, M> Drop for radix_msd_task_completion<'_, '_, K, M> {
    fn drop(&mut self) {
        self.0.notify_task_finished();
    }
}

/// Sort a standalone bucket using the public Rust API.
pub fn cradix_sorter_msd_sort<K: bin_kmer>(
    sorter: &mut cradix_sorter_msd,
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
) {
    cradix_sorter_msd_sort_queued::<K, i64>(sorter, kmers, tmp, byte, None);
}

#[doc = "Original function: CRadixSorterMSD::Sort (KMC/kmc_core/radix.h:200)"]
fn cradix_sorter_msd_sort_queued<'a, K: bin_kmer, C: radix_counter>(
    sorter: &mut cradix_sorter_msd,
    kmers: &'a mut [K],
    tmp: &'a mut [K],
    byte: u32,
    queue: Option<&radix_msd_queue<'a, K, ()>>,
) {
    sorter.processed_tasks += 1;
    let words = kmers.first().map_or(0, |kmer| kmer.words().len());
    let bounds = if kmers.len().saturating_mul(words * 8) >= 1 << 17 {
        radix_staged_partition::<K, C>(kmers, tmp, byte, 1)
    } else {
        radix_msd_partition::<K, C>(kmers, tmp, byte, 1)
    };
    if byte == 0 {
        return;
    }
    let small_threshold =
        get_small_sort_threshold(tmp.first().map_or(0, |kmer| kmer.words().len()));
    let mut kmers_remaining = kmers;
    let mut tmp_remaining = tmp;
    for bucket in bounds.windows(2) {
        let n = bucket[1] - bucket[0];
        let (source, tmp_rest) = tmp_remaining.split_at_mut(n);
        let (dest, kmers_rest) = kmers_remaining.split_at_mut(n);
        kmers_remaining = kmers_rest;
        tmp_remaining = tmp_rest;
        if n == 0 {
            continue;
        }
        if n <= small_threshold {
            small_sort_dispatch(source);
            if byte % 2 != 0 {
                dest.swap_with_slice(source);
            }
        } else if let Some(queue) = queue.filter(|_| n as u64 >= sorter.use_queue_min_recs) {
            queue.push(source, dest, byte - 1, ());
        } else {
            cradix_sorter_msd_sort_queued::<K, C>(sorter, source, dest, byte - 1, queue);
        }
    }
}

#[doc = "Original function: CRadixSorterMSD::operator() (KMC/kmc_core/radix.h:455)"]
fn cradix_sorter_msd_run<'a, K: bin_kmer, C: radix_counter>(
    mut sorter: cradix_sorter_msd,
    queue: &radix_msd_queue<'a, K, ()>,
) {
    while let Some(task) = queue.pop() {
        let _task_finished = radix_msd_task_completion(queue);
        cradix_sorter_msd_sort_queued::<K, C>(
            &mut sorter,
            task.kmers,
            task.tmp,
            task.byte,
            Some(queue),
        );
    }
}

/// Consume the public compatibility queue of serialized one-word records.
pub fn cradix_sorter_msd_operator_call(
    sorter: &mut cradix_sorter_msd,
    tasks_queue: &mut cradix_msdtasks_queue,
) {
    while let Some((kmers, tmp, n_recs, byte)) = cradix_msdtasks_queue_pop(tasks_queue) {
        let mut kmers: Vec<ckmer> = kmers
            .chunks(8)
            .take(n_recs as usize)
            .map(|chunk| {
                let mut k = ckmer_ckmer(1);
                let mut word = [0u8; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                k.data[0] = u64::from_le_bytes(word);
                k
            })
            .collect();
        let mut tmp_kmers: Vec<ckmer> = tmp
            .chunks(8)
            .take(n_recs as usize)
            .map(|chunk| {
                let mut k = ckmer_ckmer(1);
                let mut word = [0u8; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                k.data[0] = u64::from_le_bytes(word);
                k
            })
            .collect();
        tmp_kmers.resize_with(kmers.len(), ckmer::default);
        cradix_sorter_msd_sort(sorter, &mut kmers, &mut tmp_kmers, byte);
        cradix_msdtasks_queue_notify_task_finished(tasks_queue);
    }
}

pub fn radix_sort_msd_impl<K: bin_kmer>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    n_threads: u32,
    is_first_level: bool,
    is_big_threshold: u64,
    n_total_recs: u64,
) {
    radix_sort_msd_counted::<K, i64>(
        kmers,
        tmp,
        byte,
        n_threads,
        is_first_level,
        is_big_threshold,
        n_total_recs,
    );
}

#[doc = "Original function: RadixSortMSD_impl (KMC/kmc_core/radix.h:470)"]
fn radix_sort_msd_counted<K: bin_kmer, C: radix_counter>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    n_threads: u32,
    is_first_level: bool,
    is_big_threshold: u64,
    n_total_recs: u64,
) {
    let n_recs = kmers.len();
    let small_threshold =
        get_small_sort_threshold(kmers.first().map_or(0, |kmer| kmer.words().len()));
    if n_recs <= small_threshold {
        small_sort_dispatch(kmers);
        if byte % 2 == 0 {
            tmp.swap_with_slice(kmers);
        }
        return;
    }

    let bounds = radix_staged_partition::<K, C>(kmers, tmp, byte, n_threads);
    if byte == 0 {
        return;
    }

    // The upstream workers consume the largest queued buckets first. Hold paired slices
    // together until assigning a bucket so swapping the buffers cannot alias sibling tasks.
    let mut big_bins = Vec::new();
    let tasks_queue = radix_msd_queue::new();
    let mut n_rec_in_big_bins = 0;
    let mut kmers_remaining = kmers;
    let mut tmp_remaining = tmp;
    for range in bounds.windows(2) {
        let n = range[1] - range[0];
        let (source, tmp_rest) = tmp_remaining.split_at_mut(n);
        let (dest, kmers_rest) = kmers_remaining.split_at_mut(n);
        tmp_remaining = tmp_rest;
        kmers_remaining = kmers_rest;
        if n == 0 {
            continue;
        }
        if n as u64 > is_big_threshold {
            if is_first_level {
                n_rec_in_big_bins += n;
                big_bins.push((source, dest));
            } else {
                radix_sort_msd_counted::<K, C>(
                    source,
                    dest,
                    byte - 1,
                    n_threads,
                    false,
                    is_big_threshold,
                    n_total_recs,
                );
            }
        } else {
            tasks_queue.push(source, dest, byte - 1, ());
        }
    }

    big_bins.sort_unstable_by_key(|(source, _)| std::cmp::Reverse(source.len()));
    let mut n_big_threads = 0;
    if n_rec_in_big_bins != 0 {
        n_big_threads = ((n_threads as f64 * n_rec_in_big_bins as f64 * 5.0
            / (4.0 * n_total_recs as f64))
            .ceil() as u32)
            .clamp(1, n_threads.max(1));
    }
    let n_small_threads = n_threads.saturating_sub(n_big_threads);
    let sort_small_bins = || {
        let sorter = cradix_sorter_msd_cradix_sorter_msd(n_recs as u64 / 4096);
        cradix_sorter_msd_run::<K, C>(sorter, &tasks_queue);
    };

    std::thread::scope(|scope| {
        for _ in 0..n_small_threads {
            scope.spawn(&sort_small_bins);
        }
        for (source, dest) in big_bins {
            radix_sort_msd_counted::<K, C>(
                source,
                dest,
                byte - 1,
                n_big_threads,
                false,
                is_big_threshold,
                n_total_recs,
            );
        }
        for _ in n_small_threads..n_threads {
            scope.spawn(&sort_small_bins);
        }
    });
}

/// Preserve the public Rust API, which reports the order in both slices.
pub fn radix_sort_msd(kmers: &mut [ckmer], tmp: &mut Vec<ckmer>, byte: u32, n_threads: u32) {
    tmp.resize_with(kmers.len(), ckmer::default);
    radix_sort_msd_entry(kmers, tmp, byte, n_threads);
    if byte % 2 == 0 {
        kmers.swap_with_slice(tmp);
    }
    tmp.clone_from_slice(kmers);
}

#[doc = "Original function: RadixSortMSD (KMC/kmc_core/radix.h:846)"]
fn radix_sort_msd_entry<K: bin_kmer>(kmers: &mut [K], tmp: &mut [K], byte: u32, n_threads: u32) {
    let n_threads = n_threads.max(1);
    let n_recs = kmers.len() as u64;
    let threshold = 2 * n_recs / u64::from(n_threads);
    if n_recs >= 1 << 31 {
        radix_sort_msd_counted::<K, i64>(kmers, tmp, byte, n_threads, true, threshold, n_recs);
    } else {
        radix_sort_msd_counted::<K, i32>(kmers, tmp, byte, n_threads, true, threshold, n_recs);
    }
}

/// Sort a bin in place using the portable radix sorter. `byte` is the highest packed byte.
pub fn radix_sort_msd_in_place(kmers: &mut [ckmer], byte: u32, n_threads: u32) {
    sort_bin_in_place(kmers, byte, n_threads, radix_sort_function::Portable);
}

#[allow(dead_code)] // NEON and the x86 variants are selected on different targets.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum radix_sort_function {
    #[default]
    Portable,
    Avx2,
    Avx,
    Sse41,
    Sse2,
    Neon,
}

impl radix_sort_function {
    fn sort<K: bin_kmer>(self, kmers: &mut [K], tmp: &mut [K], byte: u32, n_threads: u32) {
        match self {
            Self::Portable => radix_sort_msd_entry(kmers, tmp, byte, n_threads),
            // Stage 2 validates the host features and operating system context
            // before selecting these upstream SortFunction specializations.
            #[cfg(target_arch = "x86_64")]
            Self::Avx2 => unsafe { raduls_radix_sort_msd_avx2(kmers, tmp, byte, n_threads) },
            #[cfg(target_arch = "x86_64")]
            Self::Avx => unsafe { raduls_radix_sort_msd_avx(kmers, tmp, byte, n_threads) },
            #[cfg(target_arch = "x86_64")]
            Self::Sse41 => unsafe { raduls_radix_sort_msd_sse41(kmers, tmp, byte, n_threads) },
            #[cfg(target_arch = "x86_64")]
            Self::Sse2 => unsafe { raduls_radix_sort_msd_sse2(kmers, tmp, byte, n_threads) },
            #[cfg(target_arch = "aarch64")]
            Self::Neon => unsafe { raduls_radix_sort_msd_neon(kmers, tmp, byte, n_threads) },
            #[allow(unreachable_patterns)]
            _ => raduls_radix_sort_entry(kmers, tmp, byte, n_threads),
        }
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::Sort (KMC/kmc_core/kb_sorter.h:757)"]
fn ckmer_bin_sorter_sort_slices<'a, const WORDS: usize>(
    sorter: &ckmer_bin_sorter,
    input: &'a mut [[u64; WORDS]],
    scratch: &'a mut [[u64; WORDS]],
) -> &'a mut [[u64; WORDS]] {
    let symbols = sorter.kmer_len + sorter.max_x + u32::from(sorter.max_x != 0);
    let rec_len = symbols.div_ceil(4);
    let scratch = &mut scratch[..input.len()];
    sorter
        .sort_function
        .sort(input, scratch, rec_len - 1, sorter.n_sorting_threads);
    if rec_len % 2 == 0 {
        input
    } else {
        scratch
    }
}

// Upstream includes the same RADULS template in a distinct translation unit
// for each instruction set (raduls_impl.h:756–775).
macro_rules! raduls_isa_entry {
    ($name:ident, $feature:literal) => {
        #[target_feature(enable = $feature)]
        unsafe fn $name<K: bin_kmer>(kmers: &mut [K], tmp: &mut [K], byte: u32, n_threads: u32) {
            raduls_radix_sort_entry(kmers, tmp, byte, n_threads);
        }
    };
}

#[cfg(target_arch = "x86_64")]
raduls_isa_entry!(raduls_radix_sort_msd_avx2, "avx2");
#[cfg(target_arch = "x86_64")]
raduls_isa_entry!(raduls_radix_sort_msd_avx, "avx");
#[cfg(target_arch = "x86_64")]
raduls_isa_entry!(raduls_radix_sort_msd_sse41, "sse4.1");
#[cfg(target_arch = "x86_64")]
raduls_isa_entry!(raduls_radix_sort_msd_sse2, "sse2");
#[cfg(target_arch = "aarch64")]
raduls_isa_entry!(raduls_radix_sort_msd_neon, "neon");

#[cfg(test)]
#[test]
fn portable_radix_sorts_multiple_words_with_both_buffer_parities() {
    // The skewed high word drives recursion through a large bucket. The full-width
    // case distributes records across workers and exercises the parallel scatter.
    let mut state = 26101u64;
    for (byte, high_mask) in [(14, 31), (15, u64::MAX)] {
        let mut kmers: Vec<_> = (0..20_000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let low = state;
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let mut kmer = ckmer_ckmer(2);
                kmer.data[0] = low;
                kmer.data[1] = state & high_mask;
                kmer
            })
            .collect();
        let mut expected = kmers.clone();
        expected.sort_unstable_by(|a, b| a.data.iter().rev().cmp(b.data.iter().rev()));
        radix_sort_msd_in_place(&mut kmers, byte, 4);
        assert!(kmers.iter().zip(&expected).all(|(a, b)| a.data == b.data));
    }
}

#[doc = "Original function: get_insertion_sort_threshold (KMC/kmc_core/raduls_impl.h:41)"]
fn raduls_get_insertion_sort_threshold(words: usize) -> usize {
    [
        32, 32, 32, 25, 54, 42, 42, 32, 32, 32, 32, 32, 32, 32, 32, 32,
    ]
    .get(words)
    .copied()
    .unwrap_or(32)
}

#[doc = "Original function: get_shell_sort_threshold (KMC/kmc_core/raduls_impl.h:48)"]
fn raduls_get_shell_sort_threshold(words: usize) -> usize {
    [
        32, 180, 180, 256, 134, 165, 87, 103, 103, 103, 103, 103, 103, 103, 103, 103,
    ]
    .get(words)
    .copied()
    .unwrap_or(103)
}

#[doc = "Original function: get_std_sort_threshold (KMC/kmc_core/raduls_impl.h:55)"]
fn raduls_get_std_sort_threshold(_words: usize) -> usize {
    384
}

#[doc = "Original function: get_small_sort_threshold (KMC/kmc_core/raduls_impl.h:62)"]
fn raduls_get_small_sort_threshold(_words: usize) -> usize {
    384
}

#[doc = "Original function: get_wide_small_sort_threshold (KMC/kmc_core/raduls_impl.h:69)"]
fn raduls_get_wide_small_sort_threshold(_words: usize) -> usize {
    32
}

#[doc = "Original function: ShellSortDispatch (KMC/kmc_core/raduls_impl.h:78)"]
fn raduls_shell_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    shell_sort_dispatch(kmers);
}

#[doc = "Original function: InsertionSortDispatch (KMC/kmc_core/raduls_impl.h:109)"]
fn raduls_insertion_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    insertion_sort_dispatch(kmers);
}

#[doc = "Original function: StdSortDispatch (KMC/kmc_core/raduls_impl.h:128)"]
fn raduls_std_sort_dispatch<K: bin_kmer>(kmers: &mut [K]) {
    std_sort_dispatch(kmers);
}

#[doc = "Original function: SmallSortDispatch (KMC/kmc_core/raduls_impl.h:133)"]
fn raduls_small_sort_dispatch<K: bin_kmer>(kmers: &mut [K], words: usize) {
    if kmers.len() <= raduls_get_insertion_sort_threshold(words) {
        raduls_insertion_sort_dispatch(kmers);
    } else if kmers.len() <= raduls_get_shell_sort_threshold(words) {
        raduls_shell_sort_dispatch(kmers);
    } else if kmers.len() <= raduls_get_std_sort_threshold(words) {
        raduls_std_sort_dispatch(kmers);
    }
}

#[doc = "Original function: GetBufferWidth (KMC/kmc_core/defs.h:136)"]
fn raduls_get_buffer_width(words: usize) -> usize {
    const WIDTHS: [usize; 8] = [32, 16, 16, 8, 8, 4, 8, 4];
    const WIDE_WIDTHS: [usize; 8] = [8, 4, 8, 2, 8, 4, 8, 1];
    if words <= WIDTHS.len() {
        WIDTHS[words - 1]
    } else {
        WIDE_WIDTHS[(words - 1) % WIDE_WIDTHS.len()]
    }
}

#[doc = "Original function: IntrCopy64fun (KMC/kmc_core/intr_copy.h:35)"]
#[inline]
unsafe fn intr_copy64_words(dest: &mut [u64], src: &[u64]) {
    debug_assert_eq!(dest.len(), src.len());
    #[cfg(target_arch = "x86_64")]
    for (out, &word) in dest.iter_mut().zip(src) {
        // u64 destinations meet the stream store's alignment requirement.
        unsafe { std::arch::x86_64::_mm_stream_si64((out as *mut u64).cast(), word as i64) }
    }
    #[cfg(not(target_arch = "x86_64"))]
    dest.copy_from_slice(src);
}

#[doc = "Original function: IntrCopy64::Copy (KMC/kmc_core/intr_copy.h:53)"]
#[inline]
unsafe fn intr_copy64_copy_words(dest: &mut [u64], src: &[u64]) {
    // The full-block size is fixed per k-mer representation in the caller.
    unsafe { intr_copy64_words(dest, src) };
}

// The dispatcher checks 16-byte alignment, and each iteration reads and
// writes exactly two u64 words.
#[doc = "Original function: IntrCopy128::Copy (KMC/kmc_core/intr_copy.h:83)"]
#[inline]
unsafe fn intr_copy128_aligned_words(dest: &mut [u64], src: &[u64]) {
    debug_assert_eq!(dest.len(), src.len());
    debug_assert_eq!(dest.len() % 2, 0);
    debug_assert_eq!(dest.as_ptr().align_offset(16), 0);
    debug_assert_eq!(src.as_ptr().align_offset(16), 0);
    #[cfg(target_arch = "x86_64")]
    for (out, words) in dest.chunks_exact_mut(2).zip(src.chunks_exact(2)) {
        use std::arch::x86_64::{_mm_load_si128, _mm_stream_si128};
        unsafe {
            _mm_stream_si128(
                out.as_mut_ptr().cast(),
                _mm_load_si128(words.as_ptr().cast()),
            )
        }
    }
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    for (out, words) in dest.chunks_exact_mut(2).zip(src.chunks_exact(2)) {
        use std::arch::aarch64::{vld1q_u64, vst1q_u64};
        unsafe { vst1q_u64(out.as_mut_ptr(), vld1q_u64(words.as_ptr())) }
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_feature = "neon")
    )))]
    dest.copy_from_slice(src);
}

// Bucket slices may only have 8-byte alignment. The scatter and flush
// phases fence their streaming stores.
#[doc = "Original function: IntrCopy128::Copy (KMC/kmc_core/intr_copy.h:108)"]
#[inline]
unsafe fn intr_copy128_words(dest: &mut [u64], src: &[u64]) {
    if dest.as_ptr().align_offset(16) == 0 && src.as_ptr().align_offset(16) == 0 {
        unsafe { intr_copy128_aligned_words(dest, src) };
    } else {
        unsafe { intr_copy64_copy_words(dest, src) };
    }
}
// Fence before using the bucket tails and also if an assertion unwinds the scatter.
#[cfg(target_arch = "x86_64")]
struct raduls_store_fence;

#[cfg(target_arch = "x86_64")]
impl Drop for raduls_store_fence {
    fn drop(&mut self) {
        // SSE2 is available on x86-64.
        unsafe { std::arch::x86_64::_mm_sfence() }
    }
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct raduls_staging_words([u64; 8]);

thread_local! {
    static RADULS_STAGING: std::cell::RefCell<Vec<raduls_staging_words>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

trait radix_counter: Copy + Send + Sync + Default + std::ops::AddAssign {
    const ONE: Self;
    fn index(self) -> usize;
}

impl radix_counter for i32 {
    const ONE: Self = 1;
    fn index(self) -> usize {
        self as usize
    }
}

impl radix_counter for i64 {
    const ONE: Self = 1;
    fn index(self) -> usize {
        self as usize
    }
}

#[doc = "Original function: pierwsze_kolko_etap1 (KMC/kmc_core/first_dispatch.h:99)"]
fn raduls_first_dispatch_histogram<K: bin_kmer, C: radix_counter>(
    kmers: &[K],
    byte: u32,
) -> [C; 256] {
    radix_histogram::<K, C>(kmers, byte)
}

fn radix_histogram<K: bin_kmer, C: radix_counter>(kmers: &[K], byte: u32) -> [C; 256] {
    let mut hist = [C::default(); 256];
    let (remainder, groups) = kmers.split_at(kmers.len() % 4);
    for kmer in remainder {
        hist[kmer.byte(byte) as usize] += C::ONE;
    }
    for group in groups.chunks_exact(4) {
        hist[group[0].byte(byte) as usize] += C::ONE;
        hist[group[1].byte(byte) as usize] += C::ONE;
        hist[group[2].byte(byte) as usize] += C::ONE;
        hist[group[3].byte(byte) as usize] += C::ONE;
    }
    hist
}

#[doc = "Original function: pierwsze_kolko_etap2 (KMC/kmc_core/first_dispatch.h:187)"]
fn raduls_first_dispatch_scatter<K: bin_kmer, C: radix_counter>(
    kmers: &[K],
    buckets: &mut [radix_destination<'_>],
    byte: u32,
    words: usize,
) -> Vec<u64> {
    radix_staged_scatter::<K, C>(kmers, buckets, byte, words)
}

fn radix_staged_scatter<K: bin_kmer, C: radix_counter>(
    kmers: &[K],
    buckets: &mut [radix_destination<'_>],
    byte: u32,
    words: usize,
) -> Vec<u64> {
    let block_records = raduls_get_buffer_width(words);
    debug_assert!(block_records.is_power_of_two());
    let block_words = block_records * words;
    // Keep ownership local while scattering so the packed loop can be specialized.
    let mut aligned = RADULS_STAGING.take();
    let required = 256 * block_words;
    if aligned.len() < required / 8 {
        aligned.resize(required / 8, raduls_staging_words([0; 8]));
    }
    // Each repr(C, align(64)) element is exactly eight initialized u64s.
    // We only borrow the required prefix of this thread's aligned allocation.
    let staging =
        unsafe { std::slice::from_raw_parts_mut(aligned.as_mut_ptr().cast::<u64>(), required) };
    let mut offsets = [C::default(); 256];
    #[cfg(target_arch = "x86_64")]
    let stores = raduls_store_fence;
    let mut scatter = |kmer: &K| {
        let bucket = kmer.byte(byte) as usize;
        let offset = offsets[bucket].index();
        let block = &mut staging[bucket * block_words..(bucket + 1) * block_words];
        let dest = &mut buckets[bucket];
        let slot = ((dest.start + offset) & (block_records - 1)) * words;
        block[slot..slot + words].copy_from_slice(kmer.words());
        if slot + words == block_words {
            let end = (offset + 1) * words;
            let copied = end.min(block_words);
            // The upstream first write may include preceding tiles. The
            // Rust tile copies only its own initialized end of that block.
            let dest = &mut dest.words[end - copied..end];
            unsafe {
                if copied == block_words {
                    intr_copy128_words(dest, block);
                } else {
                    intr_copy64_words(dest, &block[block_words - copied..]);
                }
            }
        }
        offsets[bucket] += C::ONE;
    };
    let (remainder, groups) = kmers.split_at(kmers.len() % 4);
    for kmer in remainder {
        scatter(kmer);
    }
    for group in groups.chunks_exact(4) {
        scatter(&group[0]);
        scatter(&group[1]);
        scatter(&group[2]);
        scatter(&group[3]);
    }
    #[cfg(target_arch = "x86_64")]
    drop(stores);
    // Keep only records that still need to be written in stage 3. This lets
    // a worker reuse its aligned pool block for the other parts it claims.
    let tail_words = buckets
        .iter()
        .map(|bucket| bucket.tail_words(block_records, words))
        .sum();
    let mut tails = Vec::with_capacity(tail_words);
    for (i, bucket) in buckets.iter().enumerate() {
        let tail_words = bucket.tail_words(block_records, words);
        let tail_end = i * block_words + bucket.remainder_words(block_records, words);
        tails.extend_from_slice(&staging[tail_end - tail_words..tail_end]);
    }
    RADULS_STAGING.set(aligned);
    tails
}

#[doc = "Original function: pierwsze_kolko_etap3 (KMC/kmc_core/first_dispatch.h:362)"]
fn raduls_first_dispatch_flush(buckets: &mut [radix_destination<'_>], tails: &[u64], words: usize) {
    radix_staged_flush(buckets, tails, words);
}

fn radix_staged_flush(buckets: &mut [radix_destination<'_>], mut tails: &[u64], words: usize) {
    let block_records = raduls_get_buffer_width(words);
    #[cfg(target_arch = "x86_64")]
    let _stores = raduls_store_fence;
    for dest in buckets {
        let tail_words = dest.tail_words(block_records, words);
        let (tail, rest) = tails.split_at(tail_words);
        let offset = dest.words.len() - tail_words;
        unsafe { intr_copy64_words(&mut dest.words[offset..], tail) };
        tails = rest;
    }
    debug_assert!(tails.is_empty());
}

// Upstream histogram, scatter, and tail phases borrow one contiguous range
// per portable radix worker. Use disjoint bucket slices for the output phases.
fn radix_staged_partition<K: bin_kmer, C: radix_counter>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    threads: u32,
) -> [usize; 257] {
    let words = kmers.first().map_or(0, |kmer| kmer.words().len());
    if words == 0 || kmers.iter().any(|kmer| kmer.words().len() != words) {
        return radix_msd_partition::<K, C>(kmers, tmp, byte, threads as usize);
    }

    let threads = threads.max(1) as usize;
    let n = kmers.len();
    let per_thread = n / threads;
    let records: Vec<_> = (0..threads)
        .map(|index| {
            let begin = index * per_thread;
            let end = if index + 1 == threads {
                n
            } else {
                begin + per_thread
            };
            &kmers[begin..end]
        })
        .collect();
    let histos = if threads == 1 {
        vec![radix_histogram::<K, C>(records[0], byte)]
    } else {
        std::thread::scope(|scope| {
            let workers: Vec<_> = records
                .iter()
                .map(|&part| scope.spawn(move || radix_histogram::<K, C>(part, byte)))
                .collect();
            workers
                .into_iter()
                .map(|worker| worker.join().unwrap())
                .collect()
        })
    };

    let mut owned_words = Vec::new();
    let output = match K::flat_words(tmp) {
        Some(output) => output,
        None => {
            owned_words.resize(n * words, 0);
            &mut owned_words
        }
    };
    let (bounds, mut destinations) = radix_bucket_destinations(output, &histos, words);
    let tails = if threads == 1 {
        vec![radix_staged_scatter::<K, C>(
            records[0],
            &mut destinations[0],
            byte,
            words,
        )]
    } else {
        std::thread::scope(|scope| {
            let workers: Vec<_> = records
                .into_iter()
                .zip(&mut destinations)
                .map(|(part, dest)| {
                    scope.spawn(move || radix_staged_scatter::<K, C>(part, dest, byte, words))
                })
                .collect();
            workers
                .into_iter()
                .map(|worker| worker.join().unwrap())
                .collect()
        })
    };
    if threads == 1 {
        radix_staged_flush(&mut destinations[0], &tails[0], words);
    } else {
        std::thread::scope(|scope| {
            for (mut dest, tail) in destinations.into_iter().zip(tails) {
                scope.spawn(move || radix_staged_flush(&mut dest, &tail, words));
            }
        });
    }
    radix_unpack_destination(kmers, tmp, &owned_words, words);
    bounds
}

struct radix_destination<'a> {
    words: &'a mut [u64],
    start: usize,
}

impl radix_destination<'_> {
    fn remainder_words(&self, block_records: usize, words: usize) -> usize {
        ((self.start + self.words.len() / words) % block_records) * words
    }

    fn tail_words(&self, block_records: usize, words: usize) -> usize {
        self.remainder_words(block_records, words)
            .min(self.words.len())
    }
}

fn radix_bucket_destinations<'a, C: radix_counter>(
    mut output: &'a mut [u64],
    histos: &[[C; 256]],
    words: usize,
) -> ([usize; 257], Vec<Vec<radix_destination<'a>>>) {
    let mut bounds = [0; 257];
    let mut destinations: Vec<_> = histos.iter().map(|_| Vec::with_capacity(256)).collect();
    for bucket in 0..256 {
        let mut count = 0;
        for (hist, destination) in histos.iter().zip(&mut destinations) {
            let n = hist[bucket].index();
            let (part, rest) = output.split_at_mut(n * words);
            destination.push(radix_destination {
                words: part,
                start: bounds[bucket] + count,
            });
            output = rest;
            count += n;
        }
        bounds[bucket + 1] = bounds[bucket] + count;
    }
    (bounds, destinations)
}

fn radix_unpack_destination<K: bin_kmer>(
    kmers: &mut [K],
    tmp: &mut [K],
    owned_words: &[u64],
    words: usize,
) {
    // Rust compatibility records own their words. The packed sort can move
    // only those words and reuse each allocation without copying Vec headers.
    for ((kmer, dest), packed) in kmers
        .iter_mut()
        .zip(tmp)
        .zip(owned_words.chunks_exact(words))
    {
        std::mem::swap(kmer, dest);
        dest.words_mut().copy_from_slice(packed);
    }
}

// Each worker consumes independently sized parts through CRangeQueue::get.
// The scope joins before the caller resets the indices for the next phase.
fn raduls_range_phase(
    queue: &mut crange_queue,
    workers: u32,
    run: impl Fn(usize, usize, usize) + Sync,
) {
    let shared = std::sync::Mutex::new(queue);
    let worker = || {
        let (mut begin, mut end, mut part) = (0, 0, 0);
        loop {
            let has_part =
                crange_queue_get(&mut shared.lock().unwrap(), &mut begin, &mut end, &mut part);
            if !has_part {
                break;
            }
            run(begin as usize, end as usize, part as usize);
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..workers {
            scope.spawn(&worker);
        }
        worker();
    });
}

fn raduls_partition<K: bin_kmer, C: radix_counter>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    n_threads: u32,
) -> [usize; 257] {
    let words = kmers.first().map_or(0, |kmer| kmer.words().len());
    if words == 0 || kmers.iter().any(|kmer| kmer.words().len() != words) {
        return radix_msd_partition::<K, C>(kmers, tmp, byte, n_threads as usize);
    }

    let workers = n_threads.max(1);
    let partitions = 8 * workers;
    let mut queue = crange_queue_crange_queue(partitions, kmers.len() as u64);
    let histos: Vec<_> = (0..partitions)
        .map(|_| std::sync::Mutex::new([C::default(); 256]))
        .collect();
    let source = &*kmers;
    raduls_range_phase(&mut queue, workers, |begin, end, part| {
        *histos[part].lock().unwrap() =
            raduls_first_dispatch_histogram::<K, C>(&source[begin..end], byte);
    });
    let histos: Vec<_> = histos
        .into_iter()
        .map(|hist| hist.into_inner().unwrap())
        .collect();

    let mut owned_words = Vec::new();
    let output = match K::flat_words(tmp) {
        Some(words) => words,
        None => {
            owned_words.resize(kmers.len() * words, 0);
            &mut owned_words
        }
    };
    let (bounds, destinations) = radix_bucket_destinations(output, &histos, words);
    let destinations: Vec<_> = destinations
        .into_iter()
        .map(|bucket| std::sync::Mutex::new((bucket, Vec::new())))
        .collect();
    crange_queue_reset_indices(&mut queue);
    raduls_range_phase(&mut queue, workers, |begin, end, part| {
        if begin != end {
            let mut slot = destinations[part].lock().unwrap();
            slot.1 = raduls_first_dispatch_scatter::<K, C>(
                &source[begin..end],
                &mut slot.0,
                byte,
                words,
            );
        }
    });
    crange_queue_reset_indices(&mut queue);
    raduls_range_phase(&mut queue, workers, |begin, end, part| {
        if begin != end {
            let mut slot = destinations[part].lock().unwrap();
            let (buckets, tails) = &mut *slot;
            raduls_first_dispatch_flush(buckets, tails, words);
        }
    });
    drop(destinations);

    radix_unpack_destination(kmers, tmp, &owned_words, words);
    bounds
}

#[doc = "Original function: CRadixSorterMSD::CRadixSorterMSD (KMC/kmc_core/raduls_impl.h:523)"]
pub fn cradix_sorter_msd_883f229f_cradix_sorter_msd(
    use_queue_min_recs: u64,
) -> cradix_sorter_msd_883f229f {
    cradix_sorter_msd_883f229f {
        use_queue_min_recs,
        processed_tasks: 0,
    }
}

#[doc = "Original function: CRadixSorterMSD::Sort (KMC/kmc_core/raduls_impl.h:216)"]
fn raduls_sort_task<'a, K: bin_kmer, C: radix_counter>(
    sorter: &mut cradix_sorter_msd_883f229f,
    kmers: &'a mut [K],
    tmp: &'a mut [K],
    byte: u32,
    is_narrow: bool,
    queue: Option<&radix_msd_queue<'a, K, bool>>,
) {
    sorter.processed_tasks += 1;
    let n_recs = kmers.len();
    let words = kmers.first().map_or(0, |kmer| kmer.words().len());
    let bounds = if n_recs.saturating_mul(words * 8) >= 1 << 17 {
        radix_staged_partition::<K, C>(kmers, tmp, byte, 1)
    } else {
        radix_msd_partition::<K, C>(kmers, tmp, byte, 1)
    };
    if byte == 0 {
        return;
    }
    let narrow_threshold = raduls_get_small_sort_threshold(words);
    let wide_threshold = raduls_get_wide_small_sort_threshold(words);
    let mut kmers_remaining = kmers;
    let mut tmp_remaining = tmp;
    for bucket in bounds.windows(2) {
        let n = bucket[1] - bucket[0];
        let (source, tmp_rest) = tmp_remaining.split_at_mut(n);
        let (dest, kmers_rest) = kmers_remaining.split_at_mut(n);
        kmers_remaining = kmers_rest;
        tmp_remaining = tmp_rest;
        if n == 0 {
            continue;
        }
        if n <= wide_threshold || (is_narrow && n <= narrow_threshold) {
            raduls_small_sort_dispatch(source, words);
            if byte % 2 != 0 {
                dest.swap_with_slice(source);
            }
        } else if let Some(queue) = queue.filter(|_| n as u64 >= sorter.use_queue_min_recs) {
            queue.push(source, dest, byte - 1, n_recs < n.saturating_mul(16));
        } else {
            raduls_sort_task::<K, C>(
                sorter,
                source,
                dest,
                byte - 1,
                n_recs < n.saturating_mul(16),
                queue,
            );
        }
    }
}

pub fn cradix_sorter_msd_883f229f_sort(
    sorter: &mut cradix_sorter_msd_883f229f,
    kmers: &mut [ckmer],
    tmp: &mut Vec<ckmer>,
    byte: u32,
    is_narrow: bool,
) {
    tmp.resize_with(kmers.len(), ckmer::default);
    raduls_sort_task::<ckmer, i64>(sorter, kmers, tmp, byte, is_narrow, None);
    if byte % 2 == 0 {
        kmers.swap_with_slice(tmp);
    }
    tmp.clone_from_slice(kmers);
}

#[doc = "Original function: CRadixSorterMSD::operator() (KMC/kmc_core/raduls_impl.h:529)"]
fn raduls_sorter_msd_run<'a, K: bin_kmer, C: radix_counter>(
    mut sorter: cradix_sorter_msd_883f229f,
    queue: &radix_msd_queue<'a, K, bool>,
) {
    while let Some(task) = queue.pop() {
        let _task_finished = radix_msd_task_completion(queue);
        raduls_sort_task::<K, C>(
            &mut sorter,
            task.kmers,
            task.tmp,
            task.byte,
            task.meta,
            Some(queue),
        );
    }
}

/// Consume the public compatibility queue of serialized one-word records.
pub fn cradix_sorter_msd_883f229f_operator_call(
    sorter: &mut cradix_sorter_msd_883f229f,
    tasks_queue: &mut cradix_msdtasks_queue_e4664fbb,
) {
    while let Some((kmers, tmp, n_recs, byte, is_narrow)) =
        cradix_msdtasks_queue_e4664fbb_pop(tasks_queue)
    {
        let mut kmers: Vec<ckmer> = kmers
            .chunks(8)
            .take(n_recs as usize)
            .map(|chunk| {
                let mut k = ckmer_ckmer(1);
                let mut word = [0u8; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                k.data[0] = u64::from_le_bytes(word);
                k
            })
            .collect();
        let mut tmp_kmers: Vec<ckmer> = tmp
            .chunks(8)
            .take(n_recs as usize)
            .map(|chunk| {
                let mut k = ckmer_ckmer(1);
                let mut word = [0u8; 8];
                word[..chunk.len()].copy_from_slice(chunk);
                k.data[0] = u64::from_le_bytes(word);
                k
            })
            .collect();
        cradix_sorter_msd_883f229f_sort(sorter, &mut kmers, &mut tmp_kmers, byte, is_narrow);
        cradix_msdtasks_queue_e4664fbb_notify_task_finished(tasks_queue);
    }
}

#[doc = "Original function: RadixSortMSD_impl (KMC/kmc_core/raduls_impl.h:547)"]
fn raduls_sort_selected<K: bin_kmer, C: radix_counter>(
    kmers: &mut [K],
    tmp: &mut [K],
    byte: u32,
    n_threads: u32,
    is_first_level: bool,
    is_big_threshold: u64,
    n_total_recs: u64,
) {
    let n_recs = kmers.len();
    let words = kmers.first().map_or(0, |kmer| kmer.words().len());
    if n_recs <= raduls_get_small_sort_threshold(words) {
        raduls_small_sort_dispatch(kmers, words);
        if byte % 2 == 0 {
            tmp.swap_with_slice(kmers);
        }
        return;
    }

    let bounds = raduls_partition::<K, C>(kmers, tmp, byte, n_threads);
    if byte == 0 {
        return;
    }

    let mut big_bins = Vec::new();
    let tasks_queue = radix_msd_queue::new();
    let mut records_in_big_bins = 0;
    let mut kmers_remaining = kmers;
    let mut tmp_remaining = tmp;
    for (i, range) in bounds.windows(2).enumerate() {
        let n = range[1] - range[0];
        let (source, tmp_rest) = tmp_remaining.split_at_mut(n);
        let (dest, kmers_rest) = kmers_remaining.split_at_mut(n);
        tmp_remaining = tmp_rest;
        kmers_remaining = kmers_rest;
        if n == 0 {
            continue;
        }

        if n as u64 > is_big_threshold {
            if is_first_level {
                records_in_big_bins += n;
                big_bins.push((source, dest));
            } else {
                raduls_sort_selected::<K, C>(
                    source,
                    dest,
                    byte - 1,
                    n_threads,
                    false,
                    is_big_threshold,
                    n_total_recs,
                );
            }
        } else {
            let is_narrow = if i == 255 {
                n < n_recs.saturating_mul(16)
            } else {
                n_recs < n.saturating_mul(16)
            };
            tasks_queue.push(source, dest, byte - 1, is_narrow);
        }
    }

    big_bins.sort_unstable_by_key(|(source, _)| std::cmp::Reverse(source.len()));
    let big_threads = if records_in_big_bins == 0 {
        0
    } else {
        ((n_threads as f64 * records_in_big_bins as f64 * 5.0 / (4.0 * n_total_recs as f64)).ceil()
            as u32)
            .clamp(1, n_threads)
    };
    let small_threads = n_threads - big_threads;
    let sort_small_bins = || {
        let sorter = cradix_sorter_msd_883f229f_cradix_sorter_msd(n_recs as u64 / 4096);
        raduls_sorter_msd_run::<K, C>(sorter, &tasks_queue);
    };

    std::thread::scope(|scope| {
        for _ in 0..small_threads {
            scope.spawn(&sort_small_bins);
        }
        for (source, dest) in big_bins {
            raduls_sort_selected::<K, C>(
                source,
                dest,
                byte - 1,
                big_threads,
                false,
                is_big_threshold,
                n_total_recs,
            );
        }
        for _ in small_threads..n_threads {
            scope.spawn(&sort_small_bins);
        }
    });
}

pub fn radix_sort_msd_impl_2f4da4b0(
    kmers: &mut [ckmer],
    tmp: &mut Vec<ckmer>,
    byte: u32,
    n_threads: u32,
    is_first_level: bool,
    is_big_threshold: u64,
    n_total_recs: u64,
) {
    tmp.resize_with(kmers.len(), ckmer::default);
    raduls_sort_selected::<ckmer, i64>(
        kmers,
        tmp,
        byte,
        n_threads.max(1),
        is_first_level,
        is_big_threshold,
        n_total_recs,
    );
    if byte % 2 == 0 {
        kmers.swap_with_slice(tmp);
    }
    tmp.clone_from_slice(kmers);
}

/// Preserve the public Rust API, which reports the order in both slices.
pub fn raduls_radix_sort_funname(
    kmers: &mut [ckmer],
    tmp: &mut Vec<ckmer>,
    byte: u32,
    n_threads: u32,
) {
    tmp.resize_with(kmers.len(), ckmer::default);
    raduls_radix_sort_entry(kmers, tmp, byte, n_threads);
    if byte % 2 == 0 {
        kmers.swap_with_slice(tmp);
    }
    tmp.clone_from_slice(kmers);
}

#[doc = "Original function: RADULS_RADIX_SORT_FUNNAME (KMC/kmc_core/raduls_impl.h:770)"]
fn raduls_radix_sort_entry<K: bin_kmer>(kmers: &mut [K], tmp: &mut [K], byte: u32, n_threads: u32) {
    let n_recs = kmers.len() as u64;
    let n_threads = n_threads.max(1);
    let threshold = 2 * n_recs / (3 * u64::from(n_threads));
    if n_recs >= 1 << 31 {
        raduls_sort_selected::<K, i64>(kmers, tmp, byte, n_threads, true, threshold, n_recs);
    } else {
        raduls_sort_selected::<K, i32>(kmers, tmp, byte, n_threads, true, threshold, n_recs);
    }
}

/// Sort a counting bin through RADULS while keeping only the result in `kmers`.
pub fn raduls_radix_sort_in_place(kmers: &mut [ckmer], byte: u32, n_threads: u32) {
    sort_bin_in_place(kmers, byte, n_threads, radix_sort_function::Sse2);
}

fn sort_bin_in_place<K: bin_kmer>(
    kmers: &mut [K],
    byte: u32,
    n_threads: u32,
    sort_function: radix_sort_function,
) {
    let Some(first) = kmers.first() else {
        return;
    };
    let mut tmp = Vec::new();
    tmp.resize_with(kmers.len(), || K::scratch(first.words().len() as u32));
    sort_function.sort(kmers, &mut tmp, byte, n_threads);
    if byte % 2 == 0 {
        kmers.swap_with_slice(&mut tmp);
    }
}

#[cfg(test)]
#[test]
fn packed_sort_slices_preserves_buffer_addresses_and_inactive_records() {
    const ACTIVE: usize = 1025;
    const GUARD: [u64; 1] = [u64::MAX];
    let selected = ckmc_stage2_sort_function().unwrap();
    for sort_function in [radix_sort_function::Portable, selected] {
        for (kmer_len, max_x, rec_len) in [(28, 0, 7), (27, 4, 8)] {
            let sorter = ckmer_bin_sorter {
                kmer_len,
                max_x,
                n_sorting_threads: 2,
                sort_function,
                ..ckmer_bin_sorter::default()
            };
            let mut input = vec![GUARD; ACTIVE + 2];
            let mut scratch = vec![GUARD; ACTIVE + 3];
            let mut random = 26101u64;
            for record in &mut input[..ACTIVE] {
                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                *record = [random >> (8 * (8 - rec_len))];
            }
            let mut expected = input[..ACTIVE].to_vec();
            expected.sort_unstable();
            let sorted_ptr = if rec_len % 2 == 0 {
                input.as_ptr()
            } else {
                scratch.as_ptr()
            };

            let sorted = ckmer_bin_sorter_sort_slices(&sorter, &mut input[..ACTIVE], &mut scratch);
            assert_eq!(sorted.as_ptr(), sorted_ptr);
            assert_eq!(sorted, expected);
            assert_eq!(input[ACTIVE..], [GUARD; 2]);
            assert_eq!(scratch[ACTIVE..], [GUARD; 3]);
        }
    }
}

#[cfg(test)]
#[test]
fn packed_sort_reuses_scratch_and_moves_the_sorted_allocation() {
    let mut random = 26101u64;
    for sort_function in [radix_sort_function::Portable, radix_sort_function::Sse2] {
        let mut scratch = vec![[u64::MAX]; 6500];
        let scratch_ptr = scratch.as_ptr();
        for (byte, len) in [(7, 6200), (6, 4800), (7, 100)] {
            let mut kmers: Vec<_> = (0..len)
                .map(|_| {
                    random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                    [random >> (8 * (7 - byte))]
                })
                .collect();
            let input_ptr = kmers.as_ptr();
            let mut expected = kmers.clone();
            expected.sort_unstable();
            let sorter = ckmer_bin_sorter {
                kmer_len: 4 * (byte + 1),
                n_sorting_threads: 2,
                sort_function,
                ..ckmer_bin_sorter::default()
            };
            ckmer_bin_sorter_sort(&sorter, &mut kmers, &mut scratch);
            assert_eq!(kmers, expected);
            if byte == 6 {
                assert_eq!(scratch.as_ptr(), input_ptr);
                assert_eq!(kmers.as_ptr(), scratch_ptr);
                assert_eq!(kmers.len(), len);
            } else {
                assert_eq!(kmers.as_ptr(), input_ptr);
            }
        }
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
#[test]
fn raduls_stream_stores_keep_unaligned_edges_disjoint() {
    let source = raduls_staging_words([1, 2, 3, 4, 5, 6, 7, 8]);
    for len in [7, 8] {
        for offset in 0..8 {
            let mut destination = [u64::MAX; 16];
            let end = offset + len;
            let source = &source.0[..len];
            let stores = raduls_store_fence;
            unsafe {
                if len == 8 {
                    intr_copy128_words(&mut destination[offset..end], source);
                } else {
                    intr_copy64_words(&mut destination[offset..end], source);
                }
            }
            drop(stores);
            assert_eq!(&destination[offset..end], source);
            assert!(destination[..offset].iter().all(|word| *word == u64::MAX));
            assert!(destination[end..].iter().all(|word| *word == u64::MAX));
        }
    }
}

#[cfg(test)]
#[test]
fn csmall_sort_calibration_selects_working_kernels() {
    let mut random = mt19937_64::new();
    assert_eq!(random.next(), 14514284786278117030);
    assert_eq!(random.next(), 4620546740167642908);

    let original = [
        [4, 1],
        [1, 0],
        [4, 0],
        [1, 1],
        [0, 0],
        [3, 0],
        [2, 0],
        [6, 0],
        [5, 0],
    ];
    let mut expected = original;
    expected.sort_unstable_by(<[u64; 2]>::compare);
    for algorithm in CSMALL_SORT_ALGORITHMS {
        let mut actual = original;
        algorithm.function()(&mut actual);
        assert_eq!(actual, expected);
    }

    let mut scratch = original;
    let mut times = csmall_sort_evaluate_algorithms(&mut scratch, &original, 8);
    csmall_sort_smooth_times(&mut times);
    let algorithms = csmall_sort_select_best_sorters(&times);
    assert_eq!(algorithms.len(), 9);
    for (size, algorithm) in algorithms.into_iter().enumerate() {
        let mut actual = original[..size].to_vec();
        let mut expected = actual.clone();
        expected.sort_unstable_by(<[u64; 2]>::compare);
        algorithm.function()(&mut actual);
        assert_eq!(actual, expected);
    }
}

#[cfg(test)]
#[test]
fn raduls_sorts_buffered_partitions_and_preserves_scratch_order() {
    // All three cases require a first dispatch. The skewed 15-byte case also requires
    // recursively processing a large bucket with several shared leading bytes.
    for (words, byte, high_mask) in [(1, 0, 0xff), (2, 14, 0x1f), (2, 15, u64::MAX)] {
        let mut state = 26101u64;
        let mut kmers: Vec<_> = (0..20_000)
            .map(|_| {
                let mut kmer = ckmer_ckmer(words);
                for word in &mut kmer.data {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    *word = state;
                }
                *kmer.data.last_mut().unwrap() &= high_mask;
                kmer
            })
            .collect();

        let mut expected = kmers.clone();
        expected.sort_unstable_by(|a, b| a.data.iter().rev().cmp(b.data.iter().rev()));

        let mut in_place = kmers.clone();
        raduls_radix_sort_in_place(&mut in_place, byte, 4);
        for (sorted, expected) in in_place.iter().zip(&expected) {
            assert_eq!(sorted.data, expected.data);
        }

        let mut tmp = Vec::new();
        raduls_radix_sort_funname(&mut kmers, &mut tmp, byte, 4);
        for (sorted, expected) in kmers.iter().zip(&expected) {
            assert_eq!(sorted.data, expected.data);
        }
        for (sorted, expected) in tmp.iter().zip(&expected) {
            assert_eq!(sorted.data, expected.data);
        }
    }
}
#[doc = "Original function: InstantiateTempl::inst (KMC/kmc_core/raduls_impl.h:782)"]
pub fn instantiate_templ_inst(size: u32) -> instantiate_templ {
    let mut templ = instantiate_templ {
        size,
        instantiated_sizes: Vec::new(),
    };
    for s in (1..=size).rev() {
        templ.instantiated_sizes.push(s);
    }
    templ
}

#[doc = "Original function: InstantiateTempl::inst (KMC/kmc_core/raduls_impl.h:794)"]
pub fn instantiate_templ_97dd2d5a_inst() -> instantiate_templ_97dd2d5a {
    instantiate_templ_97dd2d5a {
        size: 0,
        instantiated_sizes: Vec::new(),
    }
}

#[doc = "Original function: ParentFinder::Execute (KMC/kmc_core/kxmer_set.h:31)"]
pub fn parent_finder_execute(ptr: &mut ckxmer_set_66a025fb, kmer: &ckmer, parent: u32) -> u32 {
    if parent as usize >= ptr.data.len() {
        return parent;
    }
    let mut best = parent;
    let left = parent * 2;
    let right = left + 1;
    if (left as usize) < ptr.data.len() && ckmer_operator_less(&ptr.data[left as usize].0, kmer) {
        best = left;
    }
    if (right as usize) < ptr.data.len()
        && ckmer_operator_less(&ptr.data[right as usize].0, kmer)
        && ((best as usize) >= ptr.data.len()
            || ckmer_operator_less(&ptr.data[right as usize].0, &ptr.data[best as usize].0))
    {
        best = right;
    }
    best
}

#[doc = "Original function: CKXmerSet::update_heap (KMC/kmc_core/kxmer_set.h:96)"]
#[inline]
pub fn ckxmer_set_66a025fb_update_heap<K: bin_kmer>(
    set: &mut ckxmer_set_66a025fb<K, impl AsRef<[K]>>,
) {
    if set.data.len() <= 1 {
        return;
    }

    let desc_id = set.data[1].1 as usize;
    let replacement = set
        .data_desc
        .get_mut(desc_id)
        .and_then(|(start, end, shift)| {
            *start += 1;
            if *start >= *end {
                return None;
            }
            let mut kmer = K::zero(set.mask.words().len() as u32);
            if let Some(source) = set.buffer.as_ref().get(*start as usize) {
                kmer.from_kxmer(source, *shift, &set.mask);
            }
            Some((kmer, desc_id as u32))
        });
    let replacement = replacement.unwrap_or_else(|| set.data.pop().unwrap());
    set.pos = set.data.len() as u32;
    if set.data.len() == 1 {
        return;
    }

    // Move the smaller child into the hole until the replacement belongs there.
    let mut parent = 1;
    while parent * 2 < set.data.len() {
        let left = parent * 2;
        let right = left + 1;
        let child =
            if right < set.data.len() && set.data[right].0.compare(&set.data[left].0).is_lt() {
                right
            } else {
                left
            };
        if !set.data[child].0.compare(&replacement.0).is_lt() {
            break;
        }
        let (parents, children) = set.data.split_at_mut(child);
        parents[parent].clone_from(&children[0]);
        parent = child;
    }
    set.data[parent] = replacement;
}

#[doc = "Original function: CKXmerSet::CKXmerSet (KMC/kmc_core/kxmer_set.h:119)"]
pub fn ckxmer_set_66a025fb_ckxmer_set(kmer_len: u32, kmer_size: u32) -> ckxmer_set_66a025fb {
    ckxmer_set_new(kmer_len, kmer_size)
}

fn ckxmer_set_new<K: bin_kmer>(kmer_len: u32, kmer_size: u32) -> ckxmer_set_66a025fb<K> {
    ckxmer_set_with_buffer(kmer_len, kmer_size, Vec::new())
}

fn ckxmer_set_with_buffer<K: bin_kmer, B: AsRef<[K]>>(
    kmer_len: u32,
    kmer_size: u32,
    buffer: B,
) -> ckxmer_set_66a025fb<K, B> {
    let mut mask = K::zero(kmer_size);
    mask.set_n_1(kmer_len * 2);
    ckxmer_set_66a025fb {
        data: vec![(K::zero(kmer_size), u32::MAX)],
        pos: 1,
        desc_pos: 0,
        mask,
        data_desc: Vec::new(),
        buffer,
    }
}

#[doc = "Original function: CKXmerSet::init_add (KMC/kmc_core/kxmer_set.h:127)"]
pub fn ckxmer_set_66a025fb_init_add<K: bin_kmer>(
    set: &mut ckxmer_set_66a025fb<K, impl AsRef<[K]>>,
    start_pos: u64,
    end_pos: u64,
    shr: u32,
) {
    set.data_desc.push((start_pos, end_pos, shr));
    let desc_id = set.desc_pos;
    let mut kmer = K::zero(set.mask.words().len() as u32);
    if let Some(src) = set.buffer.as_ref().get(start_pos as usize) {
        kmer.from_kxmer(src, shr, &set.mask);
    }
    set.data.push((kmer, desc_id));
    let mut child = set.data.len() - 1;
    while child > 1 && set.data[child].0.compare(&set.data[child / 2].0).is_lt() {
        set.data.swap(child, child / 2);
        child /= 2;
    }
    set.pos = set.data.len() as u32;
    set.desc_pos += 1;
}

#[doc = "Original function: CKXmerSet::set_buffer (KMC/kmc_core/kxmer_set.h:143)"]
pub fn ckxmer_set_66a025fb_set_buffer<K: bin_kmer>(
    set: &mut ckxmer_set_66a025fb<K>,
    buffer: Vec<K>,
) {
    set.buffer = buffer;
}

#[doc = "Original function: CKXmerSet::clear (KMC/kmc_core/kxmer_set.h:147)"]
pub fn ckxmer_set_66a025fb_clear(set: &mut ckxmer_set_66a025fb) {
    set.pos = 1;
    set.desc_pos = 0;
    set.data_desc.clear();
    set.data.clear();
    let mut sentinel = ckmer_ckmer(set.mask.kmer_size);
    ckmer_fill_t(&mut sentinel);
    set.data.push((sentinel, u32::MAX));
}

#[doc = "Original function: CKXmerSet::get_min (KMC/kmc_core/kxmer_set.h:158)"]
#[inline]
pub fn ckxmer_set_66a025fb_get_min<K: bin_kmer>(
    set: &mut ckxmer_set_66a025fb<K, impl AsRef<[K]>>,
) -> Option<(u64, K)> {
    if set.data.len() <= 1 {
        return None;
    }
    let kmer = set.data[1].0.clone();
    let desc_id = set.data[1].1 as usize;
    let pos = set.data_desc.get(desc_id)?.0;
    ckxmer_set_66a025fb_update_heap(set);
    Some((pos, kmer))
}

#[doc = "Original function: CSubArrayDescGenerator::CSubArrayDescGenerator (KMC/kmc_core/kxmer_set.h:190)"]
pub fn csub_array_desc_generator_csub_array_desc_generator(
    kmer_len: u32,
    n_parts: u32,
    sub_array_descs: Vec<sub_array_desc>,
    cutoff_min: u32,
    rec_len: u32,
    buffer: Vec<ckmer>,
    kxmer_counters: Vec<u32>,
) -> csub_array_desc_generator {
    let mut cumsum = Vec::with_capacity(kxmer_counters.len());
    let mut sum = 0u64;
    for &counter in &kxmer_counters {
        sum = sum.wrapping_add(u64::from(counter));
        cumsum.push(sum);
    }
    let sum_to = |end: usize| {
        if end == 0 {
            0
        } else {
            cumsum.get(end - 1).copied().unwrap_or(sum)
        }
    };
    let data = csub_array_desc_generator_partition(
        &buffer,
        sub_array_descs,
        kmer_len,
        n_parts.max(1) as usize,
        |start, end| sum_to(end).wrapping_sub(sum_to(start)),
    )
    .into();
    csub_array_desc_generator {
        kmer_len,
        n_parts,
        parts_left: n_parts,
        data,
        out_start: 0,
        cutoff_min,
        rec_len,
        cumsum,
        kxmer_counters,
    }
}

// CSubArrayDescGenerator partitions projected k-mers, so all copies of
// the same k-mer reach one merger even when they came from different shifts.
fn csub_array_desc_generator_partition<K: bin_kmer>(
    buffer: &[K],
    mut remaining: Vec<sub_array_desc>,
    kmer_len: u32,
    n_parts: usize,
    count_range: impl Fn(usize, usize) -> u64,
) -> Vec<Vec<sub_array_desc>> {
    let n_parts = n_parts.max(1);
    let Some((largest, range)) = remaining
        .iter()
        .enumerate()
        .filter(|(_, range)| range.start < range.end)
        .max_by_key(|(id, range)| (range.end - range.start, std::cmp::Reverse(*id)))
    else {
        return vec![Vec::new(); n_parts];
    };

    let size = buffer[range.start as usize].words().len() as u32;
    let mut mask = K::zero(size);
    mask.set_n_1(kmer_len * 2);
    let mut parts = Vec::with_capacity(n_parts);
    for parts_left in (2..=n_parts).rev() {
        let range = &remaining[largest];
        let pivot_index = range.start + (range.end - range.start) / parts_left as u64;
        let mut pivot = K::zero(size);
        pivot.from_kxmer(&buffer[pivot_index as usize], range.shr, &mask);

        let part = remaining
            .iter_mut()
            .map(|range| {
                let start = range.start as usize;
                let end = start
                    + buffer[start..range.end as usize].partition_point(|source| {
                        let mut key = K::zero(size);
                        key.from_kxmer(source, range.shr, &mask);
                        key.compare(&pivot).is_lt()
                    });
                range.start = end as u64;
                sub_array_desc {
                    start: start as u64,
                    end: end as u64,
                    shr: range.shr,
                    counters_sum: count_range(start, end),
                }
            })
            .collect();
        parts.push(part);
    }

    for range in &mut remaining {
        range.counters_sum = count_range(range.start as usize, range.end as usize);
    }
    parts.push(remaining);
    parts
}

#[doc = "Original function: CSubArrayDescGenerator::GetCumSum (KMC/kmc_core/kxmer_set.h:286)"]
pub fn csub_array_desc_generator_get_cum_sum(gen: &csub_array_desc_generator, pos: u64) -> u64 {
    if pos == 0 {
        0
    } else {
        gen.cumsum
            .get(pos.saturating_sub(1) as usize)
            .copied()
            .unwrap_or_else(|| gen.cumsum.last().copied().unwrap_or(0))
    }
}

#[doc = "Original function: CSubArrayDescGenerator::GetNext (KMC/kmc_core/kxmer_set.h:299)"]
pub fn csub_array_desc_generator_get_next(
    gen: &mut csub_array_desc_generator,
) -> Option<(Vec<sub_array_desc>, u64)> {
    let desc = gen.data.pop_front()?;
    let out_start = gen.out_start;
    let n_recs: u64 = desc.iter().map(|e| e.counters_sum).sum();
    gen.out_start = gen.out_start.wrapping_add(
        (n_recs / u64::from(gen.cutoff_min.max(1))).wrapping_mul(u64::from(gen.rec_len)),
    );
    Some((desc, out_start))
}

#[doc = "Original function: CLutUpdater::CLutUpdater (KMC/kmc_core/kxmer_set.h:322)"]
pub fn clut_updater_clut_updater(lut: Vec<u64>) -> clut_updater {
    clut_updater { lut }
}

#[doc = "Original function: CLutUpdater::UpdateLut (KMC/kmc_core/kxmer_set.h:325)"]
pub fn clut_updater_update_lut(updater: &mut clut_updater, prefix: u64, val: u64) {
    let prefix = prefix as usize;
    if prefix >= updater.lut.len() {
        updater.lut.resize(prefix + 1, 0);
    }
    updater.lut[prefix] = updater.lut[prefix].wrapping_add(val);
}

#[doc = "Original function: CKXmerMerger::GetStats (KMC/kmc_core/kxmer_set.h:363)"]
pub fn ckxmer_merger_get_stats(merger: &ckxmer_merger) -> (u64, u64, u64, u64) {
    (
        merger.n_unique,
        merger.n_cutoff_min,
        merger.n_cutoff_max,
        merger.n_total,
    )
}

#[doc = "Original function: CKXmerMerger::Process (KMC/kmc_core/kxmer_set.h:371)"]
pub fn ckxmer_merger_process(
    merger: &mut ckxmer_merger,
    desc: &mut [sub_array_desc],
    out_start: u64,
) {
    ckxmer_set_66a025fb_clear(&mut merger.kxmer_set);
    ckxmer_set_66a025fb_set_buffer(&mut merger.kxmer_set, merger.buffer.clone());

    let suffix_len_bits = if merger.lut_prefix_len <= 0 {
        0
    } else {
        merger
            .kmer_len
            .wrapping_sub(merger.lut_prefix_len as u32)
            .wrapping_mul(2)
    };
    let kmer_bytes = if merger.lut_prefix_len == 0 {
        (merger.kmer_len + 3) / 4
    } else {
        suffix_len_bits / 8
    };

    let mut last_prefix = 0u64;
    let mut first_prefix = if merger.lut_prefix_len <= 0 {
        0
    } else {
        1u64.wrapping_shl((merger.lut_prefix_len as u32).wrapping_mul(2))
    };
    for d in desc.iter() {
        if d.end > d.start {
            ckxmer_set_66a025fb_init_add(&mut merger.kxmer_set, d.start, d.end, d.shr);
            let mut candidate_min = ckmer_ckmer(merger.kxmer_set.mask.kmer_size);
            let mut candidate_max = ckmer_ckmer(merger.kxmer_set.mask.kmer_size);
            if let Some(src) = merger.buffer.get(d.start as usize) {
                ckmer_from_kxmer(&mut candidate_min, src, d.shr, &merger.kxmer_set.mask);
            }
            if let Some(src) = merger.buffer.get(d.end.saturating_sub(1) as usize) {
                ckmer_from_kxmer(&mut candidate_max, src, d.shr, &merger.kxmer_set.mask);
            }
            let min_prefix = ckmer_remove_suffix(&candidate_min, suffix_len_bits);
            let max_prefix = ckmer_remove_suffix(&candidate_max, suffix_len_bits);
            last_prefix = last_prefix.max(max_prefix);
            first_prefix = first_prefix.min(min_prefix);
        }
    }

    let mut out_pos = out_start as usize;
    let mut last_prefix_n_recs = 0u64;
    let mut first_prefix_n_recs = 0u64;
    let Some((mut counter_pos, mut kmer)) = ckxmer_set_66a025fb_get_min(&mut merger.kxmer_set)
    else {
        return;
    };
    let mut count = merger
        .kxmer_counters
        .get(counter_pos as usize)
        .copied()
        .unwrap_or_default();
    macro_rules! store_record {
        ($record_kmer:expr, $record_count:expr) => {{
            merger.n_total = merger.n_total.wrapping_add(u64::from($record_count));
            merger.n_unique = merger.n_unique.wrapping_add(1);
            if $record_count < merger.cutoff_min {
                merger.n_cutoff_min = merger.n_cutoff_min.wrapping_add(1);
            } else if $record_count > merger.cutoff_max {
                merger.n_cutoff_max = merger.n_cutoff_max.wrapping_add(1);
            } else {
                let bounded_count = $record_count.min(merger.counter_max);
                if !merger.without_output {
                    if merger.output_type == OutputType::KMC {
                        let prefix = ckmer_remove_suffix($record_kmer, suffix_len_bits);
                        if prefix == last_prefix {
                            last_prefix_n_recs = last_prefix_n_recs.wrapping_add(1);
                        } else if prefix == first_prefix {
                            first_prefix_n_recs = first_prefix_n_recs.wrapping_add(1);
                        } else {
                            if prefix as usize >= merger.lut.len() {
                                merger.lut.resize(prefix as usize + 1, 0);
                            }
                            merger.lut[prefix as usize] =
                                merger.lut[prefix as usize].wrapping_add(1);
                        }
                        for j in (0..kmer_bytes).rev() {
                            if out_pos >= merger.out_buffer.len() {
                                merger.out_buffer.resize(out_pos + 1, 0);
                            }
                            merger.out_buffer[out_pos] = ckmer_get_byte($record_kmer, j);
                            out_pos += 1;
                        }
                        for j in 0..merger.counter_size {
                            if out_pos >= merger.out_buffer.len() {
                                merger.out_buffer.resize(out_pos + 1, 0);
                            }
                            merger.out_buffer[out_pos] = ((bounded_count >> (j * 8)) & 0xff) as u8;
                            out_pos += 1;
                        }
                    } else if merger.output_type == OutputType::KFF {
                        for j in (0..kmer_bytes).rev() {
                            if out_pos >= merger.out_buffer.len() {
                                merger.out_buffer.resize(out_pos + 1, 0);
                            }
                            merger.out_buffer[out_pos] = ckmer_get_byte($record_kmer, j);
                            out_pos += 1;
                        }
                        for j in (0..merger.counter_size).rev() {
                            if out_pos >= merger.out_buffer.len() {
                                merger.out_buffer.resize(out_pos + 1, 0);
                            }
                            merger.out_buffer[out_pos] = ((bounded_count >> (j * 8)) & 0xff) as u8;
                            out_pos += 1;
                        }
                    }
                }
            }
        }};
    }

    while let Some((next_counter_pos, next_kmer)) =
        ckxmer_set_66a025fb_get_min(&mut merger.kxmer_set)
    {
        if ckmer_operator_equal(&kmer, &next_kmer) {
            count = count.wrapping_add(
                merger
                    .kxmer_counters
                    .get(next_counter_pos as usize)
                    .copied()
                    .unwrap_or_default(),
            );
        } else {
            store_record!(&kmer, count);
            counter_pos = next_counter_pos;
            count = merger
                .kxmer_counters
                .get(counter_pos as usize)
                .copied()
                .unwrap_or_default();
            kmer = next_kmer;
        }
    }

    store_record!(&kmer, count);

    if !merger.without_output {
        if merger.output_type == OutputType::KMC {
            merger.lut_updater.lut = merger.lut.clone();
            clut_updater_update_lut(&mut merger.lut_updater, last_prefix, last_prefix_n_recs);
            clut_updater_update_lut(&mut merger.lut_updater, first_prefix, first_prefix_n_recs);
            merger.lut = merger.lut_updater.lut.clone();
        }
        merger.packs.push((out_start, out_pos as u64));
    }
}

#[doc = "Original function: CKXmerMerger::CKXmerMerger (KMC/kmc_core/kxmer_set.h:530)"]
pub fn ckxmer_merger_ckxmer_merger(
    sub_array_descs: Vec<sub_array_desc>,
    sub_array_desc_generator: csub_array_desc_generator,
    lut_updater: clut_updater,
    buffer: Vec<ckmer>,
    kxmer_counters: Vec<u32>,
    cutoff_min: u32,
    cutoff_max: u32,
    counter_max: u32,
    kmer_len: u32,
    lut: Vec<u64>,
    counter_size: u32,
    lut_prefix_len: i32,
    out_buffer: Vec<u8>,
    without_output: bool,
    output_type: OutputType,
) -> ckxmer_merger {
    ckxmer_merger {
        sub_array_descs,
        sub_array_desc_generator,
        lut_updater,
        buffer,
        kxmer_counters,
        cutoff_min,
        cutoff_max,
        counter_max,
        kmer_len,
        kxmer_set: ckxmer_set_66a025fb_ckxmer_set(kmer_len, 1),
        lut,
        counter_size,
        lut_prefix_len,
        out_buffer,
        without_output,
        output_type,
        ..ckxmer_merger::default()
    }
}

#[doc = "Original function: CKXmerMerger::operator() (KMC/kmc_core/kxmer_set.h:571)"]
pub fn ckxmer_merger_operator_call(merger: &mut ckxmer_merger) {
    while let Some((mut desc, out_start)) =
        csub_array_desc_generator_get_next(&mut merger.sub_array_desc_generator)
    {
        ckxmer_merger_process(merger, &mut desc, out_start);
    }
}

#[doc = "Original function: CKXmerMerger::GetPacks (KMC/kmc_core/kxmer_set.h:581)"]
pub fn ckxmer_merger_get_packs(merger: &mut ckxmer_merger) -> &mut Vec<(u64, u64)> {
    &mut merger.packs
}

#[doc = "Original function: CKXmerSetMultiThreaded::CKXmerSetMultiThreaded (KMC/kmc_core/kxmer_set.h:606)"]
pub fn ckxmer_set_multi_threaded_ckxmer_set_multi_threaded(
    buffer: Vec<ckmer>,
    kxmer_counters: Vec<u32>,
    cutoff_min: u32,
    cutoff_max: u32,
    counter_max: u32,
    kmer_len: u32,
    lut_prefix_len: i32,
    lut: Vec<u64>,
    out_buffer: Vec<u8>,
    n_threads: u32,
) -> ckxmer_set_multi_threaded {
    let n_kxmer_counters = kxmer_counters.len() as u64;
    ckxmer_set_multi_threaded {
        buffer,
        kxmer_counters,
        n_kxmer_counters,
        cutoff_min,
        cutoff_max,
        counter_max,
        kmer_len,
        lut_prefix_len,
        lut,
        out_buffer,
        n_threads,
        ..ckxmer_set_multi_threaded::default()
    }
}

#[doc = "Original function: CKXmerSetMultiThreaded::InitAdd (KMC/kmc_core/kxmer_set.h:630)"]
pub fn ckxmer_set_multi_threaded_init_add(
    set: &mut ckxmer_set_multi_threaded,
    start: u64,
    end: u64,
    shr: u32,
) {
    set.sub_array_descs.push(sub_array_desc {
        start,
        end,
        shr,
        counters_sum: 0,
    });
}

#[doc = "Original function: CKXmerSetMultiThreaded::Process (KMC/kmc_core/kxmer_set.h:638)"]
pub fn ckxmer_set_multi_threaded_process(
    set: &mut ckxmer_set_multi_threaded,
    without_output: bool,
    output_type: OutputType,
) {
    let counter_size = if set.counter_max == 1 {
        0
    } else {
        ((64 - u64::from(set.cutoff_max.max(set.counter_max)).leading_zeros() + 7) / 8) as u32
    };
    let rec_len = set
        .kmer_len
        .wrapping_sub(set.lut_prefix_len as u32)
        .wrapping_div(4)
        .wrapping_add(counter_size);
    let generator = csub_array_desc_generator_csub_array_desc_generator(
        set.kmer_len,
        8 * set.n_threads.max(1),
        set.sub_array_descs.clone(),
        set.cutoff_min,
        rec_len,
        set.buffer.clone(),
        set.kxmer_counters.clone(),
    );
    let mut merger = ckxmer_merger_ckxmer_merger(
        set.sub_array_descs.clone(),
        generator,
        clut_updater_clut_updater(set.lut.clone()),
        set.buffer.clone(),
        set.kxmer_counters.clone(),
        set.cutoff_min,
        set.cutoff_max,
        set.counter_max,
        set.kmer_len,
        set.lut.clone(),
        counter_size,
        set.lut_prefix_len,
        set.out_buffer.clone(),
        without_output,
        output_type,
    );
    ckxmer_merger_operator_call(&mut merger);
    let (n_unique, n_cutoff_min, n_cutoff_max, n_total) = ckxmer_merger_get_stats(&merger);
    set.n_unique = set.n_unique.wrapping_add(n_unique);
    set.n_cutoff_min = set.n_cutoff_min.wrapping_add(n_cutoff_min);
    set.n_cutoff_max = set.n_cutoff_max.wrapping_add(n_cutoff_max);
    set.n_total = set.n_total.wrapping_add(n_total);
    set.output_packs_desc.extend(merger.packs);
    set.output_packs_desc.sort_by_key(|e| e.0);
    set.lut = merger.lut;
    set.out_buffer = merger.out_buffer;
}

#[doc = "Original function: CKXmerSetMultiThreaded::GetStats (KMC/kmc_core/kxmer_set.h:675)"]
pub fn ckxmer_set_multi_threaded_get_stats(
    set: &ckxmer_set_multi_threaded,
) -> (u64, u64, u64, u64) {
    (
        set.n_unique,
        set.n_cutoff_min,
        set.n_cutoff_max,
        set.n_total,
    )
}

#[doc = "Original function: CKXmerSetMultiThreaded::GetOutputPacksDesc (KMC/kmc_core/kxmer_set.h:683)"]
pub fn ckxmer_set_multi_threaded_get_output_packs_desc(
    set: &mut ckxmer_set_multi_threaded,
) -> &mut Vec<(u64, u64)> {
    &mut set.output_packs_desc
}

#[doc = "Original function: CPercentProgress::CPercentProgress (KMC/kmc_core/percent_progress.h:24)"]
pub fn cpercent_progress_cpercent_progress(
    label: String,
    show_progress: bool,
) -> cpercent_progress {
    cpercent_progress {
        curr_val: 0,
        max_val: 0,
        curr_percent: -1,
        show_progress,
        label,
        progress_events: Vec::new(),
    }
}

#[doc = "Original function: CPercentProgress::SetMaxVal (KMC/kmc_core/percent_progress.h:36)"]
pub fn cpercent_progress_set_max_val(progress: &mut cpercent_progress, max_val: u64) {
    progress.max_val = max_val;
}

#[doc = "Original function: CPercentProgress::NotifyProgress (KMC/kmc_core/percent_progress.h:41)"]
pub fn cpercent_progress_notify_progress(
    progress: &mut cpercent_progress,
    val: u64,
) -> Option<i32> {
    progress.curr_val = progress.curr_val.wrapping_add(val);
    let new_percent = if progress.max_val != 0 {
        (progress.curr_val.wrapping_mul(100) / progress.max_val) as i32
    } else {
        100
    };
    if new_percent > progress.curr_percent {
        progress.curr_percent = new_percent;
        if progress.show_progress {
            progress.progress_events.push(progress.curr_percent);
            return Some(progress.curr_percent);
        }
    }
    None
}

#[doc = "Original class: CBinDesc (KMC/kmc_core/queues.h:398)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_desc {
    pub kmer_len: u32,
    pub m: std::collections::BTreeMap<i32, desc_t>,
    pub bin_id: i32,
    pub random_bins: Vec<i32>,
    pub sorted_bins: Vec<i32>,
}

#[doc = "Original struct: desc_t (KMC/kmc_core/queues.h:400)"]
#[derive(Clone, Debug, Default)]
pub struct desc_t {
    pub desc: String,
    pub file_present: bool,
    pub size: i64,
    pub n_rec: u64,
    pub n_plus_x_recs: u64,
    pub n_super_kmers: u64,
}

#[doc = "Original class: CBinQueue (KMC/kmc_core/queues.h:682)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_queue {
    pub q: std::collections::VecDeque<(i32, Vec<u8>, u64, u64)>,
    pub n_writers: i32,
}

#[doc = "Original class: CKmerQueue (KMC/kmc_core/queues.h:786)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_queue {
    pub l: std::collections::VecDeque<(
        i32,
        Vec<u8>,
        Vec<(u64, u64)>,
        Vec<u8>,
        u64,
        u64,
        u64,
        u64,
        u64,
    )>,
    pub n_bins: i32,
    pub n_writers: i32,
}

#[doc = "Original class: CMemoryPool (KMC/kmc_core/queues.h:858)"]
#[derive(Clone, Debug, Default)]
pub struct cmemory_pool {
    pub total_size: i64,
    pub part_size: i64,
    pub n_parts_total: i64,
    pub n_parts_free: i64,
    pub parts: Vec<Vec<u8>>,
    pub stack: Vec<u32>,
}

#[doc = "Original class: CMemoryPoolWithBamSupport (KMC/kmc_core/queues.h:1021)"]
#[derive(Clone, Debug, Default)]
pub struct cmemory_pool_with_bam_support {
    pub base: cmemory_pool,
    pub bam_current_id: u32,
    pub finished_ids: std::collections::BTreeSet<u32>,
}

#[doc = "Original class: CMemoryBins (KMC/kmc_core/queues.h:1060)"]
#[derive(Clone, Debug, Default)]
pub struct cmemory_bins {
    pub total_size: i64,
    pub free_size: i64,
    pub n_bins: u32,
    pub use_strict_mem: bool,
    pub n_threads: u32,
    pub map_reserved: std::collections::BTreeMap<u64, u64>,
}

#[doc = "Original class: CTooLargeBinsQueue (KMC/kmc_core/queues.h:1587)"]
#[derive(Clone, Debug, Default)]
pub struct ctoo_large_bins_queue {
    pub q: std::collections::VecDeque<i32>,
    pub curr: u32,
}

#[doc = "Original class: CBigBinPartQueue (KMC/kmc_core/queues.h:1621)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_bin_part_queue {
    pub l: std::collections::VecDeque<(i32, Vec<u8>, u64)>,
    pub completed: bool,
}

#[doc = "Original class: CBigBinKXmersQueue (KMC/kmc_core/queues.h:1663)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_bin_kxmers_queue {
    pub l: std::collections::VecDeque<(i32, Vec<u8>, u64)>,
    pub n_writers: u32,
    pub n_waiters: u32,
    pub current_id: i32,
}

#[doc = "Original class: CBigBinSortedPartQueue (KMC/kmc_core/queues.h:1734)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_bin_sorted_part_queue {
    pub l: std::collections::VecDeque<(i32, i32, Vec<u8>, u64, Vec<u64>, u64, bool)>,
    pub n_writers: u32,
}

#[doc = "Original class: CBigBinKmerPartQueue (KMC/kmc_core/queues.h:1784)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_bin_kmer_part_queue {
    pub l: std::collections::VecDeque<(i32, Vec<u8>, u64, Vec<u8>, u64, u64, u64, u64, u64, bool)>,
    pub pending:
        std::collections::VecDeque<(i32, Vec<u8>, u64, Vec<u8>, u64, u64, u64, u64, u64, bool)>,
    pub n_writers: u32,
    pub curr_id: i32,
    pub allow_next: bool,
}

#[doc = "Original class: CBigBinDesc (KMC/kmc_core/queues.h:1852)"]
#[derive(Clone, Debug, Default)]
pub struct cbig_bin_desc {
    pub m: std::collections::BTreeMap<
        i32,
        (
            i32,
            std::collections::BTreeMap<i32, (u32, u64, Option<usize>, String, u64)>,
        ),
    >,
    pub curr_id: i32,
}

#[doc = "Original class: CCompletedBinsCollector (KMC/kmc_core/queues.h:1966)"]
#[derive(Clone, Debug, Default)]
pub struct ccompleted_bins_collector {
    pub l: std::collections::VecDeque<i32>,
    pub n_writers: u32,
}

#[doc = "Original class: CDiskLogger (KMC/kmc_core/queues.h:2010)"]
#[derive(Clone, Debug, Default)]
pub struct cdisk_logger {
    pub current: u64,
    pub max: u64,
}

#[doc = "Original class: CSortersManager (KMC/kmc_core/queues.h:2045)"]
#[derive(Clone, Debug, Default)]
pub struct csorters_manager {
    pub free_threads: i32,
    pub max_sorters: i32,
    pub working_with_additional: i32,
    pub n_sorters: Vec<i32>,
}

#[doc = "Original class: CBamTaskManager (KMC/kmc_core/queues.h:2148)"]
#[derive(Clone, Debug)]
pub struct cbam_task_manager {
    pub binary_reader_completed: bool,
    pub ignore_rest: bool,
    pub bam_binary_part_queue: std::collections::VecDeque<(Vec<u8>, u64, u32, u32)>,
    pub splitters_preparer_is_working: bool,
    pub gunzipped_queue: gunzipped_queue,
    pub splitter_prepare_state: ssplitter_prepare_state,
}

#[doc = "Original class: GunzippedQueue (KMC/kmc_core/queues.h:2160)"]
#[derive(Clone, Debug)]
pub struct gunzipped_queue {
    pub m: std::collections::BTreeMap<u32, std::collections::VecDeque<(Vec<u8>, u64, u32, u32)>>,
    pub current_id: u32,
    pub last_id: u32,
    pub finished_ids: std::collections::BTreeSet<u32>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum gunzipped_queue_next_pack_state {
    Success,
    NotYetPresent,
    NoMorePacks,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum cbam_task_manager_task_type {
    Gunzip,
    PrepareForSplitter,
}

#[doc = "Original struct: SSplitterPrepareState (KMC/kmc_core/queues.h:2351)"]
#[derive(Clone, Debug)]
pub struct ssplitter_prepare_state {
    pub current_file_no: u32,
    pub prev_part_data: Option<Vec<u8>>,
    pub prev_part_size: u64,
    prev_part_slot: Option<u32>,
    header: bam_header_reader,
}

impl Default for gunzipped_queue {
    fn default() -> Self {
        Self {
            m: std::collections::BTreeMap::new(),
            current_id: 0,
            last_id: u32::MAX,
            finished_ids: std::collections::BTreeSet::new(),
        }
    }
}

impl Default for ssplitter_prepare_state {
    fn default() -> Self {
        Self {
            current_file_no: u32::MAX,
            prev_part_data: None,
            prev_part_size: 0,
            prev_part_slot: None,
            header: bam_header_reader::default(),
        }
    }
}

impl Default for cbam_task_manager {
    fn default() -> Self {
        Self {
            binary_reader_completed: false,
            ignore_rest: false,
            bam_binary_part_queue: std::collections::VecDeque::new(),
            splitters_preparer_is_working: false,
            gunzipped_queue: gunzipped_queue::default(),
            splitter_prepare_state: ssplitter_prepare_state::default(),
        }
    }
}

#[doc = "Original struct: CRadixMSDTaskskDesc (KMC/kmc_core/radix.h:127)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_msdtasksk_desc {
    pub kmers: Vec<u8>,
    pub tmp: Vec<u8>,
    pub n_recs: u64,
    pub byte: u32,
}

#[doc = "Original class: CRadixMSDTasksQueue (KMC/kmc_core/radix.h:146)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_msdtasks_queue {
    pub tasks: Vec<cradix_msdtasksk_desc>,
    pub tasks_in_progress: u64,
}

#[doc = "Original class: CRadixSorterMSD (KMC/kmc_core/radix.h:194)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_sorter_msd {
    pub use_queue_min_recs: u64,
    pub processed_tasks: u64,
}

#[doc = "Original struct: CRadixMSDTaskskDesc (KMC/kmc_core/raduls_impl.h:145)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_msdtasksk_desc_6ff38802 {
    pub kmers: Vec<u8>,
    pub tmp: Vec<u8>,
    pub n_recs: u64,
    pub byte: u32,
    pub is_narrow: bool,
}

#[doc = "Original class: CRadixMSDTasksQueue (KMC/kmc_core/raduls_impl.h:165)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_msdtasks_queue_e4664fbb {
    pub tasks: Vec<cradix_msdtasksk_desc_6ff38802>,
    pub tasks_in_progress: u64,
}

#[doc = "Original class: CRadixSorterMSD (KMC/kmc_core/raduls_impl.h:210)"]
#[derive(Clone, Debug, Default)]
pub struct cradix_sorter_msd_883f229f {
    pub use_queue_min_recs: u64,
    pub processed_tasks: u64,
}

#[doc = "Original class: InstantiateTempl (KMC/kmc_core/raduls_impl.h:779)"]
#[derive(Clone, Debug, Default)]
pub struct instantiate_templ {
    pub size: u32,
    pub instantiated_sizes: Vec<u32>,
}

#[doc = "Original class: InstantiateTempl (KMC/kmc_core/raduls_impl.h:791)"]
#[derive(Clone, Debug, Default)]
pub struct instantiate_templ_97dd2d5a {
    pub size: u32,
    pub instantiated_sizes: Vec<u32>,
}

#[doc = "Original struct: CRev_byte (KMC/kmc_core/rev_byte.h:15)"]
#[derive(Clone, Debug)]
pub struct crev_byte {
    pub lut: [u8; 256],
}

impl Default for crev_byte {
    fn default() -> Self {
        Self { lut: [0; 256] }
    }
}

#[doc = "Original struct: _si (KMC/kmc_core/rev_byte.h:18)"]
#[derive(Clone, Debug, Default)]
pub struct si {
    pub initialized: bool,
}

const REVERSE_COMPLEMENT_BYTE: [u8; 256] = {
    let mut lut = [0; 256];
    let mut i = 0;
    while i < lut.len() {
        let byte = i as u8;
        lut[i] = !((byte << 6) | ((byte & 0x0c) << 2) | ((byte & 0x30) >> 2) | (byte >> 6));
        i += 1;
    }
    lut
};

#[doc = "Original function: CRev_byte::_si::_si (KMC/kmc_core/rev_byte.h:20)"]
pub fn si_si(rev_byte: &mut crev_byte) -> si {
    rev_byte.lut = REVERSE_COMPLEMENT_BYTE;
    si { initialized: true }
}

#[doc = "Original class: CSignatureMapper (KMC/kmc_core/s_mapper.h:22)"]
#[derive(Clone, Debug, Default)]
pub struct csignature_mapper {
    pub map_size: u32,
    pub signature_map: Vec<i32>,
    pub signature_len: u32,
    pub special_signature: u32,
    pub n_bins: u32,
}

#[doc = "Original class: Comp (KMC/kmc_core/s_mapper.h:35)"]
#[derive(Clone, Debug, Default)]
pub struct comp {
    pub signature_occurrences: Vec<u32>,
}

#[doc = "Original function: CSignatureMapper::Comp::Comp (KMC/kmc_core/s_mapper.h:40)"]
pub fn comp_comp(signature_occurrences: &[u32]) -> comp {
    comp {
        signature_occurrences: signature_occurrences.to_vec(),
    }
}

#[doc = "Original function: CSignatureMapper::Comp::operator() (KMC/kmc_core/s_mapper.h:41)"]
pub fn comp_operator_call(comp: &comp, i: u32, j: u32) -> bool {
    comp.signature_occurrences
        .get(i as usize)
        .copied()
        .unwrap_or_default()
        > comp
            .signature_occurrences
            .get(j as usize)
            .copied()
            .unwrap_or_default()
}

#[doc = "Original function: CSignatureMapper::InitKMC (KMC/kmc_core/s_mapper.h:48)"]
pub fn csignature_mapper_init_kmc(
    mapper: &mut csignature_mapper,
    raw_signature_map: &[i32],
) -> Result<(), String> {
    if raw_signature_map.len() != mapper.map_size as usize {
        return Err("Wrong signature map size".to_string());
    }
    let mut grouped: std::collections::BTreeMap<i32, Vec<u32>> = std::collections::BTreeMap::new();
    for (sig, val) in raw_signature_map.iter().copied().enumerate() {
        grouped.entry(val).or_default().push(sig as u32);
    }
    let mut bin_no = 0;
    for (_val, sigs) in grouped {
        let mut was_special = false;
        for sig in sigs {
            if sig == mapper.special_signature {
                was_special = true;
                mapper.signature_map[sig as usize] = mapper.n_bins.saturating_sub(1) as i32;
            } else if (sig as usize) < mapper.signature_map.len() {
                mapper.signature_map[sig as usize] = bin_no as i32;
            }
        }
        if !was_special {
            bin_no += 1;
        }
    }
    Ok(())
}

#[doc = "Original function: CSignatureMapper::Init (KMC/kmc_core/s_mapper.h:136)"]
pub fn csignature_mapper_init(mapper: &mut csignature_mapper, stats: &[u32]) {
    let mut sorted: Vec<u32> = (0..mapper.map_size).collect();
    let comp = comp_comp(stats);
    sorted.sort_by(|a, b| {
        if comp_operator_call(&comp, *a, *b) {
            std::cmp::Ordering::Less
        } else if comp_operator_call(&comp, *b, *a) {
            std::cmp::Ordering::Greater
        } else {
            a.cmp(b)
        }
    });

    let mut allowed_stats: std::collections::VecDeque<(u32, u64)> =
        std::collections::VecDeque::new();
    for sig in sorted {
        if cmmer_is_allowed(sig, mapper.signature_len) {
            allowed_stats.push_back((sig, u64::from(*stats.get(sig as usize).unwrap_or(&0))));
        }
    }

    let mut bin_no = 0u32;
    let mut sum = 0.0;
    for (_sig, count) in allowed_stats.iter_mut() {
        *count += 1000;
        sum += *count as f64;
    }
    if mapper.n_bins <= 1 {
        if (mapper.special_signature as usize) < mapper.signature_map.len() {
            mapper.signature_map[mapper.special_signature as usize] = 0;
        }
        return;
    }
    let mut mean = sum / f64::from(mapper.n_bins);
    let mut max_bin_size = 1.1 * mean;
    let mut n = mapper.n_bins - 1;
    let max_bins = mapper.n_bins - 1;
    while allowed_stats.len() > n as usize {
        let max = *allowed_stats.front().unwrap();
        if (max.1 as f64) > mean {
            mapper.signature_map[max.0 as usize] = bin_no as i32;
            bin_no += 1;
            sum -= max.1 as f64;
            mean = sum / f64::from(max_bins.wrapping_sub(bin_no));
            max_bin_size = 1.1 * mean;
            allowed_stats.pop_front();
            n = n.saturating_sub(1);
        } else {
            let mut group = Vec::new();
            let mut tmp_sum = 0.0;
            let mut idx = 0;
            while idx < allowed_stats.len() {
                if tmp_sum + allowed_stats.back().map(|v| v.1 as f64).unwrap_or(0.0) >= max_bin_size
                {
                    break;
                }
                if tmp_sum + (allowed_stats[idx].1 as f64) < max_bin_size {
                    let item = allowed_stats.remove(idx).unwrap();
                    tmp_sum += item.1 as f64;
                    group.push(item);
                } else {
                    idx += 1;
                }
            }
            for (sig, _count) in group {
                mapper.signature_map[sig as usize] = bin_no as i32;
            }
            n = n.saturating_sub(1);
            bin_no += 1;
            sum -= tmp_sum;
            mean = sum / f64::from(max_bins.wrapping_sub(bin_no));
            max_bin_size = 1.1 * mean;
        }
    }
    for (sig, _count) in allowed_stats {
        mapper.signature_map[sig as usize] = bin_no as i32;
        bin_no += 1;
    }
    mapper.signature_map[mapper.special_signature as usize] = bin_no as i32;
}

#[doc = "Original function: CSignatureMapper::CSignatureMapper (KMC/kmc_core/s_mapper.h:246)"]
pub fn csignature_mapper_csignature_mapper(signature_len: u32, n_bins: u32) -> csignature_mapper {
    let special_signature = 1u32.wrapping_shl(2u32.wrapping_mul(signature_len));
    let map_size = special_signature.wrapping_add(1);
    csignature_mapper {
        map_size,
        signature_map: vec![-1; map_size as usize],
        signature_len,
        special_signature,
        n_bins,
    }
}

#[doc = "Original function: CSignatureMapper::get_bin_id (KMC/kmc_core/s_mapper.h:262)"]
pub fn csignature_mapper_get_bin_id(mapper: &csignature_mapper, signature: u32) -> i32 {
    mapper
        .signature_map
        .get(signature as usize)
        .copied()
        .unwrap_or(-1)
}

#[doc = "Original function: CSignatureMapper::get_max_bin_no (KMC/kmc_core/s_mapper.h:267)"]
pub fn csignature_mapper_get_max_bin_no(mapper: &csignature_mapper) -> i32 {
    csignature_mapper_get_bin_id(mapper, mapper.special_signature)
}

#[doc = "Original function: CSignatureMapper::~CSignatureMapper (KMC/kmc_core/s_mapper.h:273)"]
pub fn csignature_mapper_destructor_csignature_mapper(mapper: &mut csignature_mapper) {
    mapper.signature_map.clear();
    mapper.map_size = 0;
}

#[doc = "Original struct: CSmallKBuf (KMC/kmc_core/small_k_buf.h:17)"]
#[derive(Clone, Debug, Default)]
pub struct csmall_kbuf {
    pub buf: Vec<u64>,
}

#[doc = "Original function: CSmallKBuf::Store (KMC/kmc_core/small_k_buf.h:20)"]
pub fn csmall_kbuf_store(
    small_k_buf: &csmall_kbuf,
    index: u64,
    out_buf: &mut [u8],
    buf_pos: &mut u32,
    counter_size: u64,
) {
    let counter = small_k_buf
        .buf
        .get(index as usize)
        .copied()
        .unwrap_or_default();
    for j in 0..counter_size {
        let pos = *buf_pos as usize;
        if pos < out_buf.len() {
            out_buf[pos] = ((counter >> (j * 8)) & 0xff) as u8;
        }
        *buf_pos += 1;
    }
}

#[doc = "Original class: CSmallSort (KMC/kmc_core/small_sort.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct csmall_sort {
    pub adjusted: bool,
    pub max_small_size: u32,
}

#[doc = "Original class: CSplitter (KMC/kmc_core/splitter.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct csplitter {
    pub total_kmers: u64,
    pub part: Vec<u8>,
    pub part_size: u64,
    pub part_pos: u64,
    pub bins: Vec<ckmer_bin_collector>,
    pub codes: Vec<i8>,
    pub file_type: InputType,
    pub both_strands: bool,
    pub curr_read_len: u32,
    pub kmer_len: u32,
    pub signature_len: u32,
    pub n_bins: u32,
    pub n_reads: u64,
    pub s_mapper: csignature_mapper,
    pub homopolymer_compressed: bool,
    pub mem_part_pmm_reads: u64,
    pub estimated_reads: Vec<Vec<i8>>,
    pub nt_hash_estimator: Option<crate::nthash::cnt_hash_estimator>,
    pub completed: bool,
}

#[doc = "Original class: CWSplitter (KMC/kmc_core/splitter.h:98)"]
#[derive(Clone, Debug, Default)]
pub struct cwsplitter {
    pub parts: Vec<(Vec<u8>, ReadType)>,
    pub spl: csplitter,
    pub n_reads: u64,
    pub completed: bool,
}

#[doc = "Original class: CWStatsSplitter (KMC/kmc_core/splitter.h:118)"]
#[derive(Clone, Debug, Default)]
pub struct cwstats_splitter {
    pub parts: Vec<(Vec<u8>, ReadType)>,
    pub spl: csplitter,
    pub stats: Vec<u32>,
    pub completed: bool,
}

#[doc = "Original class: CWSmallKSplitter (KMC/kmc_core/splitter.h:138)"]
#[derive(Clone, Debug, Default)]
pub struct cwsmall_ksplitter {
    pub parts: Vec<(Vec<u8>, ReadType)>,
    pub spl: csplitter,
    pub n_reads: u64,
    pub total_kmers: u64,
    pub small_k_buf: csmall_kbuf,
    pub completed: bool,
}

#[doc = "Original class: CWEstimateOnlySplitter (KMC/kmc_core/splitter.h:180)"]
#[derive(Clone, Debug, Default)]
pub struct cwestimate_only_splitter {
    pub parts: Vec<(Vec<u8>, ReadType)>,
    pub spl: csplitter,
    pub n_reads: u64,
    pub completed: bool,
}

#[doc = "Original class: CThreadCancellationException (KMC/kmc_core/thread_cancellation_exception.h:8)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_cancellation_exception {}

#[doc = "Original class: CStopWatch (KMC/kmc_core/timer.h:23)"]
#[derive(Clone, Debug, Default)]
pub struct cstop_watch {
    start: Option<Instant>,
    stop: Option<Instant>,
}

#[doc = "Original class: CThreadWatch (KMC/kmc_core/timer.h:42)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch {
    start: Option<Instant>,
    stop: Option<Instant>,
}

#[doc = "Original class: CStopWatch (KMC/kmc_core/timer.h:64)"]
#[derive(Clone, Debug, Default)]
pub struct cstop_watch_879b12ae {
    start: Option<Instant>,
    stop: Option<Instant>,
}

#[doc = "Original class: CThreadWatch (KMC/kmc_core/timer.h:79)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch_b3b5edf4 {
    start: Option<Instant>,
    stop: Option<Instant>,
}

#[doc = "Original class: CTmpFilesOwner (KMC/kmc_core/tmp_files_owner.h:17)"]
#[derive(Debug, Default)]
pub struct ctmp_files_owner {
    pub files: Vec<Option<cmem_disk_file>>,
    pub memory_mode: bool,
}

#[doc = "Original function: CTmpFilesOwner::CTmpFilesOwner (KMC/kmc_core/tmp_files_owner.h:22)"]
pub fn ctmp_files_owner_ctmp_files_owner(n_bins: u32, memory_mode: bool) -> ctmp_files_owner {
    ctmp_files_owner {
        files: (0..n_bins).map(|_| None).collect(),
        memory_mode,
    }
}

#[doc = "Original function: CTmpFilesOwner::CreateInstances (KMC/kmc_core/tmp_files_owner.h:29)"]
pub fn ctmp_files_owner_create_instances(owner: &mut ctmp_files_owner) {
    for file in &mut owner.files {
        *file = Some(cmem_disk_file_cmem_disk_file(owner.memory_mode));
    }
}

#[doc = "Original function: CTmpFilesOwner::Get (KMC/kmc_core/tmp_files_owner.h:35)"]
pub fn ctmp_files_owner_get(
    owner: &mut ctmp_files_owner,
    index: u32,
) -> Option<&mut cmem_disk_file> {
    owner.files.get_mut(index as usize)?.as_mut()
}

#[doc = "Original function: CTmpFilesOwner::Release (KMC/kmc_core/tmp_files_owner.h:40)"]
pub fn ctmp_files_owner_release(owner: &mut ctmp_files_owner) {
    owner.files.clear();
}

#[doc = "Original function: CFastqReader::CFastqReader (KMC/kmc_core/fastq_reader.cpp:26)"]
pub fn cfastq_reader_cfastq_reader(
    file_type: InputType,
    kmer_len: i32,
    queue: impl Into<cbinary_pack_queue>,
) -> cfastq_reader {
    let mut data_src = cfastq_reader_data_src::default();
    cfastq_reader_data_src_set_queue(&mut data_src, queue);
    cfastq_reader {
        file_type,
        kmer_len,
        data_src,
        part_size: 1 << 23,
        ..Default::default()
    }
}

#[doc = "Original function: CFastqReader::Init (KMC/kmc_core/fastq_reader.h:135)"]
fn cfastq_reader_init(reader: &mut cfastq_reader) {
    reader.part.clear();
    reader.part_filled = 0;
}

#[doc = "Original function: CFastqReader::IgnoreRest (KMC/kmc_core/fastq_reader.h:141)"]
fn cfastq_reader_ignore_rest(reader: &mut cfastq_reader) {
    cfastq_reader_data_src_ignore_rest(&mut reader.data_src);
}

#[doc = "Original function: CFastqReader::~CFastqReader (KMC/kmc_core/fastq_reader.cpp:54)"]
pub fn cfastq_reader_destructor_cfastq_reader(reader: &mut cfastq_reader) {
    reader.part.clear();
}

#[doc = "Original function: CFastqReader::SetPartSize (KMC/kmc_core/fastq_reader.cpp:62)"]
pub fn cfastq_reader_set_part_size(reader: &mut cfastq_reader, part_size: u64) -> bool {
    if !(1 << 20..=1 << 30).contains(&part_size) {
        return false;
    }
    reader.part_size = part_size;
    true
}

#[doc = "Original function: read_int32_t (KMC/kmc_core/bam_utils.h:16)"]
fn read_int32_t(data: &[u8], pos: &mut usize) -> Option<i32> {
    let value = i32::from_le_bytes(data.get(*pos..pos.checked_add(4)?)?.try_into().ok()?);
    *pos += 4;
    Some(value)
}

#[doc = "Original function: read_uint32_t (KMC/kmc_core/bam_utils.h:23)"]
fn read_uint32_t(data: &[u8], pos: &mut usize) -> Option<u32> {
    let value = u32::from_le_bytes(data.get(*pos..pos.checked_add(4)?)?.try_into().ok()?);
    *pos += 4;
    Some(value)
}

#[doc = "Original function: read_uint16_t (KMC/kmc_core/bam_utils.h:30)"]
fn read_uint16_t(data: &[u8], pos: &mut usize) -> Option<u16> {
    let value = u16::from_le_bytes(data.get(*pos..pos.checked_add(2)?)?.try_into().ok()?);
    *pos += 2;
    Some(value)
}

#[doc = "Original function: CFastqReader::ProcessBamBinaryPart (KMC/kmc_core/fastq_reader.cpp:72)"]
pub fn cfastq_reader_process_bam_binary_part(
    reader: &mut cfastq_reader,
    data: &[u8],
    id: u32,
    file_no: u32,
) -> Result<(), String> {
    let mut last_part = Vec::new();
    cfastq_reader_process_bam_binary_part_with_sink(reader, data, |reader, part, _| {
        cfastq_reader_prepare_part_for_splitter(reader, &part, id, file_no)?;
        last_part = part;
        Ok(true)
    })?;
    reader.part_filled = last_part.len() as u64;
    reader.part = last_part;
    Ok(())
}

fn cfastq_reader_process_bam_binary_part_with_sink(
    reader: &mut cfastq_reader,
    data: &[u8],
    mut emit: impl FnMut(&mut cfastq_reader, Vec<u8>, bool) -> Result<bool, String>,
) -> Result<bool, String> {
    reader.bam_binary_parts_processed += 1;
    reader.part.clear();
    reader.part_filled = 0;
    let mut inpos = 0usize;
    while inpos < data.len() {
        let bgzf_block_size = cbinary_files_reader_skip_single_bgzf_block(&data[inpos..])?;
        if inpos + bgzf_block_size > data.len() {
            return Err("Error: truncated BGZF block payload".to_string());
        }
        let crc_pos = inpos + bgzf_block_size - 8;
        let mut footer = crc_pos;
        let crc = read_uint32_t(data, &mut footer).ok_or("Error: truncated BGZF CRC")?;
        let isize = read_uint32_t(data, &mut footer).ok_or("Error: truncated BGZF ISIZE")? as usize;
        if isize > 65_536 {
            return Err("Error: BGZF ISIZE check error".to_string());
        }
        if reader.part_filled + isize as u64 > reader.part_size && reader.part_filled != 0 {
            let prepared = std::mem::take(&mut reader.part);
            reader.part_filled = 0;
            if !emit(reader, prepared, false)? {
                return Ok(false);
            }
        }
        let payload = &data[inpos + 18..crc_pos];
        let before_len = reader.part.len();
        reader.part.resize(before_len + isize + 1, 0);
        let mut decoder = flate2::Decompress::new(false);
        let status = decoder
            .decompress(
                payload,
                &mut reader.part[before_len..],
                flate2::FlushDecompress::Finish,
            )
            .map_err(|_| "Error: Some error in bam file decompression".to_string())?;
        if status != flate2::Status::StreamEnd || decoder.total_in() != payload.len() as u64 {
            return Err("Error: Some error in bam file decompression".to_string());
        }
        if decoder.total_out() != isize as u64 {
            return Err("Error: BGZF ISIZE check error".to_string());
        }
        reader.part.truncate(before_len + isize);
        let block_out = &reader.part[before_len..];
        let mut digest = flate2::Crc::new();
        digest.update(block_out);
        if digest.sum() != crc {
            return Err("Error: BGZF CRC check error. Input file may be corrupted".to_string());
        }
        reader.part_filled += isize as u64;
        inpos += bgzf_block_size;
    }
    if reader.part_filled != 0 {
        let prepared = std::mem::take(&mut reader.part);
        reader.part_filled = 0;
        return emit(reader, prepared, true);
    }
    Ok(true)
}

#[derive(Clone, Copy, Debug, Default)]
enum bam_header_field {
    #[default]
    Magic,
    TextLength,
    Text(usize),
    ReferenceCount,
    ReferenceNameLength(u32),
    Reference(usize, u32),
    Done,
}

#[derive(Clone, Debug, Default)]
struct bam_header_reader {
    field: bam_header_field,
    pending: [u8; 4],
    filled: usize,
}

impl bam_header_reader {
    fn finished(&self) -> bool {
        matches!(self.field, bam_header_field::Done)
    }

    fn consume<'a>(&mut self, mut data: &'a [u8]) -> Result<&'a [u8], String> {
        use bam_header_field::*;

        while !data.is_empty() && !self.finished() {
            match self.field {
                Text(remaining) | Reference(remaining, _) => {
                    let consumed = remaining.min(data.len());
                    data = &data[consumed..];
                    self.field = match self.field {
                        Text(_) if consumed == remaining => ReferenceCount,
                        Text(_) => Text(remaining - consumed),
                        Reference(_, n) if consumed < remaining => {
                            Reference(remaining - consumed, n)
                        }
                        Reference(_, 1) => Done,
                        Reference(_, n) => ReferenceNameLength(n - 1),
                        _ => unreachable!(),
                    };
                }
                field => {
                    let read = (4 - self.filled).min(data.len());
                    let end = self.filled + read;
                    self.pending[self.filled..end].copy_from_slice(&data[..read]);
                    self.filled = end;
                    data = &data[read..];
                    if self.filled != 4 {
                        break;
                    }
                    self.filled = 0;
                    if matches!(field, Magic) {
                        if self.pending != *b"BAM\x01" {
                            return Err("Error: BAM magic string missing".to_string());
                        }
                        self.field = TextLength;
                        continue;
                    }
                    let value = i32::from_le_bytes(self.pending);
                    if value < 0 {
                        return Err(
                            "Error: invalid BAM header length or reference count".to_string()
                        );
                    }
                    self.field = match field {
                        TextLength if value == 0 => ReferenceCount,
                        TextLength => Text(value as usize),
                        ReferenceCount if value == 0 => Done,
                        ReferenceCount => ReferenceNameLength(value as u32),
                        ReferenceNameLength(n) if value != 0 => Reference(value as usize + 4, n),
                        ReferenceNameLength(_) => {
                            return Err("Error: invalid BAM reference name length".to_string())
                        }
                        _ => unreachable!(),
                    };
                }
            }
        }
        Ok(data)
    }
}

#[doc = "Original function: CFastqReader::PreparePartForSplitter (KMC/kmc_core/fastq_reader.cpp:191)"]
pub fn cfastq_reader_prepare_part_for_splitter(
    reader: &mut cfastq_reader,
    data: &[u8],
    _id: u32,
    file_no: u32,
) -> Result<(), String> {
    cfastq_reader_prepare_part_for_splitter_with_carry(reader, data, file_no, || Some(Vec::new()))
}

fn cfastq_reader_prepare_part_for_splitter_with_carry(
    reader: &mut cfastq_reader,
    data: &[u8],
    file_no: u32,
    reserve_carry: impl FnOnce() -> Option<Vec<u8>>,
) -> Result<(), String> {
    reader.bam_splitter_parts_prepared += 1;
    if reader.bam_current_file_no != Some(file_no) {
        if reader.bam_current_file_no.is_some() && !reader.bam_header.finished() {
            return Err("Error: truncated BAM header".to_string());
        }
        if reader.bam_prev_part_size != 0 {
            return Err("Error: truncated BAM record".to_string());
        }
        reader.bam_current_file_no = Some(file_no);
        reader.bam_header = bam_header_reader::default();
    }
    let data = reader.bam_header.consume(data)?;
    if data.is_empty() {
        return Ok(());
    }
    let mut data = data.to_vec();
    let mut size = data.len();
    let mut bpos = 0usize;
    if reader.bam_prev_part_size != 0 {
        if reader.bam_prev_part_size < 4 {
            let missing_block_bytes = 4usize.saturating_sub(reader.bam_prev_part_size as usize);
            if missing_block_bytes > size {
                reader.bam_prev_part_data.extend_from_slice(&data);
                reader.bam_prev_part_size = reader.bam_prev_part_data.len() as u64;
                return Ok(());
            }
            reader
                .bam_prev_part_data
                .extend_from_slice(&data[..missing_block_bytes]);
            bpos += missing_block_bytes;
            reader.bam_prev_part_size = reader.bam_prev_part_data.len() as u64;
        }
        let mut prev_bpos = 0usize;
        let Some(prev_block_size) = read_int32_t(&reader.bam_prev_part_data, &mut prev_bpos) else {
            return Ok(());
        };
        let wanted = (prev_block_size.max(0) as usize).saturating_sub(
            reader
                .bam_prev_part_size
                .saturating_sub(4)
                .try_into()
                .unwrap_or(usize::MAX),
        );
        let to_copy = wanted.min(size.saturating_sub(bpos));
        reader
            .bam_prev_part_data
            .extend_from_slice(&data[bpos..bpos + to_copy]);
        reader.bam_prev_part_size = reader.bam_prev_part_data.len() as u64;
        bpos += to_copy;
        if to_copy != wanted {
            return Ok(());
        }
        reader
            .pushed_parts
            .push((reader.bam_prev_part_data.clone(), ReadType::Na));
        data.drain(0..bpos);
        size = data.len();
        bpos = 0;
        reader.bam_prev_part_data.clear();
        reader.bam_prev_part_size = 0;
    }
    loop {
        if bpos == size {
            reader.pushed_parts.push((data, ReadType::Na));
            break;
        }
        let mut span_multiple_bgzf_blocks = false;
        let block_start = bpos;
        if bpos + 4 > size {
            span_multiple_bgzf_blocks = true;
        } else {
            let Some(block_size) = read_int32_t(&data, &mut bpos) else {
                return Ok(());
            };
            if bpos + block_size.max(0) as usize > size {
                span_multiple_bgzf_blocks = true;
                bpos = block_start;
            }
            if !span_multiple_bgzf_blocks {
                bpos += block_size.max(0) as usize;
            }
        }
        if span_multiple_bgzf_blocks {
            if reader.bam_prev_part_data.capacity() == 0 {
                let Some(buffer) = reserve_carry() else {
                    return Ok(());
                };
                reader.bam_prev_part_data = buffer;
            }
            reader
                .bam_prev_part_data
                .extend_from_slice(&data[bpos..size]);
            reader.bam_prev_part_size = reader.bam_prev_part_data.len() as u64;
            reader
                .pushed_parts
                .push((data[..bpos].to_vec(), ReadType::Na));
            break;
        }
    }
    Ok(())
}

#[doc = "Original function: CFastqReader::ProcessBam (KMC/kmc_core/fastq_reader.cpp:366)"]
pub fn cfastq_reader_process_bam(reader: &mut cfastq_reader) -> Result<(), String> {
    while !cfastq_reader_data_src_finished(&reader.data_src) {
        let mut last_in_file = false;
        let mut first_in_file = false;
        let mut buff = vec![0; reader.part_size as usize];
        let read = cfastq_reader_data_src_read_a4fca284(
            &mut reader.data_src,
            &mut buff,
            reader.part_size,
            &mut last_in_file,
            &mut first_in_file,
        )?;
        if read == 0 {
            break;
        }
        cfastq_reader_process_bam_binary_part(reader, &buff[..read as usize], 0, 0)?;
    }
    if reader.bam_current_file_no.is_some() && !reader.bam_header.finished() {
        return Err("Error: truncated BAM header".to_string());
    }
    if reader.bam_prev_part_size != 0 {
        return Err("Error: truncated BAM record".to_string());
    }
    Ok(())
}

fn cfastq_reader_prepare_bam_task(
    reader: &mut cfastq_reader,
    tasks: &cbam_task_dispatcher,
    data: Vec<u8>,
    size: u64,
    file_no: u32,
    slot: u32,
    consume: &mut dyn FnMut(Vec<u8>, ReadType) -> Result<bool, String>,
) -> Result<bool, String> {
    let mut previous = tasks.take_prepare_state();
    if previous.current_file_no != file_no && previous.prev_part_size != 0 {
        tasks.free_gunzip_part(slot, data);
        if let Some(slot) = previous.prev_part_slot {
            tasks.free_gunzip_part(
                slot,
                previous.prev_part_data.expect("BAM record carry buffer"),
            );
        }
        return Err("Error: truncated BAM record".to_string());
    }
    reader.bam_current_file_no =
        (previous.current_file_no != u32::MAX).then_some(previous.current_file_no);
    reader.bam_header = previous.header;
    reader.bam_prev_part_data = previous.prev_part_data.take().unwrap_or_default();
    reader.bam_prev_part_size = previous.prev_part_size;
    let mut carry_slot = previous.prev_part_slot;
    let prepared = cfastq_reader_prepare_part_for_splitter_with_carry(
        reader,
        &data[..size as usize],
        file_no,
        || {
            let (slot, buffer) = tasks.reserve_prepare_part()?;
            carry_slot = Some(slot);
            Some(buffer)
        },
    );
    tasks.free_gunzip_part(slot, data);
    if let Err(error) = prepared {
        if let Some(slot) = carry_slot {
            tasks.free_gunzip_part(slot, std::mem::take(&mut reader.bam_prev_part_data));
        }
        return Err(error);
    }
    if reader.bam_prev_part_size == 0 {
        if let Some(slot) = carry_slot.take() {
            tasks.free_gunzip_part(slot, std::mem::take(&mut reader.bam_prev_part_data));
        }
    }

    let result = (|| {
        for (part, read_type) in reader.pushed_parts.drain(..) {
            if !consume(part, read_type)? {
                return Ok(false);
            }
        }
        Ok::<_, String>(true)
    })();
    if !matches!(result, Ok(true)) {
        tasks.ignore_rest();
    }
    tasks.notify_splitter_prepare_task_done(ssplitter_prepare_state {
        current_file_no: reader.bam_current_file_no.unwrap_or(u32::MAX),
        prev_part_data: Some(std::mem::take(&mut reader.bam_prev_part_data)),
        prev_part_size: reader.bam_prev_part_size,
        prev_part_slot: carry_slot,
        header: std::mem::take(&mut reader.bam_header),
    });
    result
}

#[doc = "Original function: CFastqReader::ProcessBam (KMC/kmc_core/fastq_reader.cpp:366)"]
fn cfastq_reader_process_bam_from_tasks(
    reader: &mut cfastq_reader,
    tasks: &cbam_task_dispatcher,
    consume: &mut dyn FnMut(Vec<u8>, ReadType) -> Result<bool, String>,
) -> Result<(), String> {
    use cbam_task_manager_task_type::{Gunzip, PrepareForSplitter};

    while let Some((task, data, size, id, file_no, slot)) = tasks.pop_task() {
        match task {
            Gunzip => {
                let Some((slot, buffer)) = tasks.reserve_gunzip_part(id) else {
                    tasks.free_binary_part(data);
                    return Ok(());
                };
                let mut reserved_slot = Some(slot);
                reader.part = buffer;
                let more = cfastq_reader_process_bam_binary_part_with_sink(
                    reader,
                    &data[..size as usize],
                    |reader, expanded, last_part| {
                        let slot = reserved_slot.take().expect("BAM gunzip buffer reserved");
                        if !tasks.push_gunzipped_part(slot, expanded, id, file_no) {
                            return Ok(false);
                        }
                        while let Some((part, size, _, part_file, slot)) =
                            tasks.take_next_prepare_for_splitter_task_if_exists()
                        {
                            if !cfastq_reader_prepare_bam_task(
                                reader, tasks, part, size, part_file, slot, consume,
                            )? {
                                return Ok(false);
                            }
                        }
                        if !last_part {
                            let Some((slot, buffer)) = tasks.reserve_gunzip_part(id) else {
                                return Ok(false);
                            };
                            reserved_slot = Some(slot);
                            reader.part = buffer;
                        }
                        Ok(true)
                    },
                );
                if let Some(slot) = reserved_slot {
                    tasks.free_gunzip_part(slot, std::mem::take(&mut reader.part));
                }
                tasks.free_binary_part(data);
                if !more? {
                    return Ok(());
                }
                tasks.notify_id_finished(id);
            }
            PrepareForSplitter => {
                if !cfastq_reader_prepare_bam_task(
                    reader,
                    tasks,
                    data,
                    size,
                    file_no,
                    slot.expect("BAM prepare task has a decoded buffer"),
                    consume,
                )? {
                    return Ok(());
                }
            }
        }
    }
    let state = tasks.state.lock().unwrap();
    if !state.manager.ignore_rest {
        let prepare = &state.manager.splitter_prepare_state;
        if prepare.current_file_no != u32::MAX && !prepare.header.finished() {
            return Err("Error: truncated BAM header".to_string());
        }
        if prepare.prev_part_size != 0 {
            return Err("Error: truncated BAM record".to_string());
        }
    }
    Ok(())
}

#[doc = "Original function: CFastqReader::GetPartFromMultilneFasta (KMC/kmc_core/fastq_reader.cpp:399)"]
pub fn cfastq_reader_get_part_from_multilne_fasta(
    reader: &mut cfastq_reader,
) -> Result<Option<Vec<u8>>, String> {
    if !reader.contains_next_chromosome && cfastq_reader_data_src_finished(&reader.data_src) {
        return Ok(None);
    }

    let mut buff = vec![0; reader.part_size as usize];
    let carry = reader.part.len().min(buff.len());
    buff[..carry].copy_from_slice(&reader.part[..carry]);
    let mut last_in_file = false;
    let mut first_in_file = false;
    let readed = cfastq_reader_data_src_read_a4fca284(
        &mut reader.data_src,
        &mut buff[reader.part_filled as usize..],
        (reader.part_size - 1) - reader.part_filled,
        &mut last_in_file,
        &mut first_in_file,
    )?;
    let mut total_filled = reader.part_filled + readed;
    if last_in_file {
        cfastq_reader_fix_eolif_needed(reader, &mut buff, &mut total_filled);
    }
    if first_in_file && total_filled != 0 && buff[0] != b'>' {
        return Err("Wrong input file".to_string());
    }

    let mut compact = Vec::with_capacity(total_filled as usize);
    let mut last_header_pos = 0usize;
    let mut i = 0usize;
    while i < total_filled as usize {
        while i < total_filled as usize && buff[i] == b'>' {
            let tmp = i;
            let mut pos = i as i64;
            let next_line = cfastq_reader_skip_next_eol(&buff, &mut pos, total_filled as i64);
            i = if next_line {
                pos as usize
            } else {
                total_filled as usize
            };
            compact.extend_from_slice(&buff[tmp..i]);
            last_header_pos = compact.len() - (i - tmp);
            if !next_line {
                break;
            }
        }
        if i < total_filled as usize && buff[i] != b'\n' && buff[i] != b'\r' {
            compact.push(buff[i]);
        }
        i += 1;
    }

    if compact.is_empty() {
        reader.part_filled = 0;
        reader.part.clear();
        return Ok(Some(Vec::new()));
    }

    let out;
    if last_header_pos == 0 {
        out = compact;
        reader.part_filled = (reader.kmer_len - 1).max(0) as u64;
        if out.len() < reader.part_filled as usize || last_in_file {
            reader.part_filled = 0;
            reader.part.clear();
        } else {
            reader.part = out[out.len() - reader.part_filled as usize..].to_vec();
        }
        reader.contains_next_chromosome = false;
    } else {
        out = compact[..last_header_pos].to_vec();
        reader.part = compact[last_header_pos..].to_vec();
        reader.part_filled = reader.part.len() as u64;
        reader.contains_next_chromosome = true;
    }
    Ok(Some(out))
}

#[doc = "Original function: CFastqReader::FixEOLIfNeeded (KMC/kmc_core/fastq_reader.cpp:471)"]
pub fn cfastq_reader_fix_eolif_needed(
    reader: &mut cfastq_reader,
    part: &mut Vec<u8>,
    size: &mut u64,
) {
    if *size == 0 {
        return;
    }
    let c = part[*size as usize - 1];
    if c != b'\n' && c != b'\r' {
        reader.missing_eol_at_eof = reader.missing_eol_at_eof.wrapping_add(1);
        if part.len() == *size as usize {
            part.push(b'\n');
        } else {
            part[*size as usize] = b'\n';
        }
        *size += 1;
    }
}

#[doc = "Original function: CFastqReader::GetNextSymbOfLongReadRecord (KMC/kmc_core/fastq_reader.cpp:485)"]
pub fn cfastq_reader_get_next_symb_of_long_read_record(
    reader: &mut cfastq_reader,
    p: &mut i64,
    size: &mut i64,
) -> Result<Option<u8>, String> {
    if *p == *size {
        let mut buff = vec![0; reader.part_size as usize];
        let mut last_in_file = false;
        let read = cfastq_reader_data_src_read(
            &mut reader.data_src,
            &mut buff,
            reader.part_size - 1,
            &mut last_in_file,
        )?;
        let mut read_size = read;
        if last_in_file {
            cfastq_reader_fix_eolif_needed(reader, &mut buff, &mut read_size);
        }
        reader.part = buff[..read_size as usize].to_vec();
        *size = read_size as i64;
        *p = 0;
        if *size == 0 {
            return Ok(None);
        }
    }
    let res = reader.part[*p as usize];
    *p += 1;
    Ok(Some(res))
}

#[doc = "Original function: CFastqReader::CleanUpAfterLongFastaRead (KMC/kmc_core/fastq_reader.cpp:501)"]
pub fn cfastq_reader_clean_up_after_long_fasta_read(
    reader: &mut cfastq_reader,
) -> Result<(), String> {
    let mut in_part = 0i64;
    let mut skip_pos = 0i64;
    while let Some(symb) =
        cfastq_reader_get_next_symb_of_long_read_record(reader, &mut skip_pos, &mut in_part)?
    {
        if symb != b'\n' && symb != b'\r' {
            if symb != b'>' {
                return Err("Wrong input file".to_string());
            }
            reader.part = reader.part[skip_pos as usize - 1..in_part as usize].to_vec();
            reader.part_filled = reader.part.len() as u64;
            return Ok(());
        }
    }
    reader.part_filled = 0;
    reader.part.clear();
    Ok(())
}

#[doc = "Original function: CFastqReader::CleanUpAfterLongFastqRead (KMC/kmc_core/fastq_reader.cpp:530)"]
pub fn cfastq_reader_clean_up_after_long_fastq_read(
    reader: &mut cfastq_reader,
    number_of_lines_to_skip: u32,
) -> Result<(), String> {
    cfastq_reader_clean_up_after_long_fastq_read_from_part(
        reader,
        &[],
        false,
        number_of_lines_to_skip,
    )
}

fn cfastq_reader_clean_up_after_long_fastq_read_from_part(
    reader: &mut cfastq_reader,
    part: &[u8],
    mut last_in_file: bool,
    mut lines_to_skip: u32,
) -> Result<(), String> {
    let mut in_line = false;
    let mut scan = |part: &[u8]| {
        for (pos, &symbol) in part.iter().enumerate() {
            if symbol == b'\n' || symbol == b'\r' {
                if in_line {
                    lines_to_skip -= 1;
                    in_line = false;
                }
            } else if lines_to_skip != 0 {
                in_line = true;
            } else if symbol == b'@' {
                return Ok(Some(pos));
            } else {
                return Err("Wrong input file".to_string());
            }
        }
        Ok(None)
    };

    reader.part.clear();
    if let Some(pos) = scan(part)? {
        reader.part.extend_from_slice(&part[pos..]);
    } else if !last_in_file {
        let mut buffer = vec![0; reader.part_size as usize];
        while !last_in_file {
            let mut size = cfastq_reader_data_src_read(
                &mut reader.data_src,
                &mut buffer,
                reader.part_size - 1,
                &mut last_in_file,
            )?;
            if size == 0 {
                break;
            }
            if last_in_file {
                cfastq_reader_fix_eolif_needed(reader, &mut buffer, &mut size);
            }
            let part = &buffer[..size as usize];
            if let Some(pos) = scan(part)? {
                reader.part.extend_from_slice(&part[pos..]);
                break;
            }
        }
    }
    reader.part_filled = reader.part.len() as u64;
    if lines_to_skip == 1 && in_line {
        // A full final buffer may report EOF on the next read, after the
        // quality line was scanned without a trailing line ending.
        reader.missing_eol_at_eof = reader.missing_eol_at_eof.wrapping_add(1);
        return Ok(());
    }
    if lines_to_skip != 0 {
        return Err("Truncated FASTQ record".to_string());
    }
    Ok(())
}

#[doc = "Original function: CFastqReader::GetPartNew (KMC/kmc_core/fastq_reader.cpp:577)"]
pub fn cfastq_reader_get_part_new(
    reader: &mut cfastq_reader,
) -> Result<Option<(Vec<u8>, ReadType)>, String> {
    if reader.file_type == InputType::MultilineFasta {
        return cfastq_reader_get_part_from_multilne_fasta(reader)
            .map(|part| part.map(|p| (p, ReadType::Na)));
    }
    if cfastq_reader_data_src_finished(&reader.data_src) {
        // Streaming I/O can discover EOF before we emit the records saved
        // after a long-read continuation in the final input block.
        if reader.part_filled == 0 {
            return Ok(None);
        }
        reader.part_filled = 0;
        return Ok(Some((
            std::mem::take(&mut reader.part),
            ReadType::NormalRead,
        )));
    }

    let mut buff = reader.part.clone();
    buff.resize(reader.part_size as usize, 0);
    let mut last_in_file = false;
    let readed = cfastq_reader_data_src_read(
        &mut reader.data_src,
        &mut buff[reader.part_filled as usize..],
        (reader.part_size - 1) - reader.part_filled,
        &mut last_in_file,
    )?;
    let mut total_filled = reader.part_filled + readed;
    if last_in_file {
        cfastq_reader_fix_eolif_needed(reader, &mut buff, &mut total_filled);
    }

    if (last_in_file || cfastq_reader_data_src_finished(&reader.data_src))
        && !reader.long_read_in_progress
    {
        reader.part.clear();
        reader.part_filled = 0;
        buff.truncate(total_filled as usize);
        return Ok(Some((buff, ReadType::NormalRead)));
    }
    if total_filled == 0 {
        return Ok(Some((Vec::new(), ReadType::NormalRead)));
    }

    let total = total_filled as usize;
    if matches!(reader.file_type, InputType::Fasta | InputType::Kmc) {
        if reader.long_read_in_progress {
            let mut pos = 0usize;
            while pos < total {
                if buff[pos] == b'\n' || buff[pos] == b'\r' {
                    reader.long_read_in_progress = false;
                    break;
                }
                pos += 1;
            }

            if !reader.long_read_in_progress {
                let emitted = pos;
                if pos == total {
                    cfastq_reader_clean_up_after_long_fasta_read(reader)?;
                } else {
                    while pos < total && (buff[pos] == b'\n' || buff[pos] == b'\r') {
                        pos += 1;
                    }
                    reader.part = buff[pos..total].to_vec();
                    reader.part_filled = reader.part.len() as u64;
                }
                buff.truncate(emitted);
                return Ok(Some((buff, ReadType::LongRead)));
            }

            let keep = (reader.kmer_len - 1).max(0) as usize;
            let start = total.saturating_sub(keep);
            reader.part = buff[start..total].to_vec();
            reader.part_filled = reader.part.len() as u64;
            buff.truncate(total);
            return Ok(Some((buff, ReadType::LongRead)));
        }

        let mut i = total_filled as i64 - 1;
        let mut line_start = [0i64; 4];
        let mut line_end = [0i64; 4];
        let mut readed_lines = 0usize;
        let mut success = false;
        let mut k = 0usize;
        while i >= 0 && readed_lines < 4 {
            let mut start = 0i64;
            let mut end = 0i64;
            cfastq_reader_get_full_line_from_end(&mut start, &mut end, &buff, &mut i);
            line_start[4 - readed_lines - 1] = start;
            line_end[4 - readed_lines - 1] = end;
            readed_lines += 1;

            if readed_lines >= 2 {
                k = 4 - readed_lines;
                if buff[line_start[k] as usize] == b'>' {
                    success = true;
                    break;
                }
            }
        }

        if !success {
            if readed_lines == 2 {
                return Err(
                    "some error while reading fasta file, please contact authors".to_string(),
                );
            }
            k = 4 - readed_lines;
            if line_start[k] != 0 {
                return Err(
                    "some error while reading fasta file, please contact authors".to_string(),
                );
            }
            if buff[0] != b'>' {
                return Err("Wrong input file".to_string());
            }
            if readed_lines == 1 {
                reader.long_read_in_progress = true;
                let keep = (reader.kmer_len - 1).max(0) as usize;
                let start = total.saturating_sub(keep);
                reader.part = buff[start..total].to_vec();
                reader.part_filled = reader.part.len() as u64;
                buff.truncate(total);
                return Ok(Some((buff, ReadType::LongRead)));
            }
            return Err("some error while reading fasta file, please contact authors".to_string());
        }

        let size = line_end[k + 1] as usize;
        reader.part = buff[size..total].to_vec();
        reader.part_filled = reader.part.len() as u64;
        buff.truncate(size);
        Ok(Some((buff, ReadType::NormalRead)))
    } else {
        if reader.long_read_in_progress {
            let mut pos = 0usize;
            while pos < total {
                if buff[pos] == b'\n' || buff[pos] == b'\r' {
                    reader.long_read_in_progress = false;
                    break;
                }
                pos += 1;
            }

            if !reader.long_read_in_progress {
                let emitted = pos;
                cfastq_reader_clean_up_after_long_fastq_read_from_part(
                    reader,
                    &buff[pos..total],
                    last_in_file,
                    2,
                )?;
                buff.truncate(emitted);
                return Ok(Some((buff, ReadType::LongRead)));
            }

            let keep = (reader.kmer_len - 1).max(0) as usize;
            let start = total.saturating_sub(keep);
            reader.part = buff[start..total].to_vec();
            reader.part_filled = reader.part.len() as u64;
            buff.truncate(total);
            return Ok(Some((buff, ReadType::LongRead)));
        }

        let mut i = total_filled as i64 - 1;
        let mut line_start = [0i64; 8];
        let mut line_end = [0i64; 8];
        let mut readed_lines = 0usize;
        let mut success = false;
        let mut k = 0usize;
        while i >= 0 && readed_lines < 8 {
            let mut start = 0i64;
            let mut end = 0i64;
            cfastq_reader_get_full_line_from_end(&mut start, &mut end, &buff, &mut i);
            line_start[8 - readed_lines - 1] = start;
            line_end[8 - readed_lines - 1] = end;
            readed_lines += 1;

            if readed_lines >= 4 {
                k = 8 - readed_lines;
                if buff[line_start[k] as usize] == b'@' && buff[line_start[k + 2] as usize] == b'+'
                {
                    let plus_next = line_start[k + 2] as usize + 1;
                    if plus_next < buff.len()
                        && (buff[plus_next] == b'\n' || buff[plus_next] == b'\r')
                    {
                        success = true;
                        break;
                    }
                    let header_len = line_start[k + 1] - line_start[k];
                    let plus_len = line_start[k + 3] - line_start[k + 2];
                    if header_len == plus_len {
                        let lhs_start = line_start[k] as usize + 1;
                        let rhs_start = line_start[k + 2] as usize + 1;
                        let len = plus_len as usize - 1;
                        if lhs_start + len <= buff.len()
                            && rhs_start + len <= buff.len()
                            && buff[lhs_start..lhs_start + len] == buff[rhs_start..rhs_start + len]
                        {
                            success = true;
                            break;
                        }
                    }
                }
            }
        }

        if !success {
            if readed_lines == 4 {
                return Err(
                    "some error while reading fastq file, please contact authors".to_string(),
                );
            }
            k = 8 - readed_lines;
            if line_start[k] != 0 {
                return Err(
                    "some error while reading fastq file, please contact authors".to_string(),
                );
            }
            if buff[0] != b'@' {
                return Err("Wrong input file".to_string());
            }
            if readed_lines == 1 {
                reader.long_read_in_progress = true;
                let keep = (reader.kmer_len - 1).max(0) as usize;
                let start = total.saturating_sub(keep);
                reader.part = buff[start..total].to_vec();
                reader.part_filled = reader.part.len() as u64;
                buff.truncate(total);
                return Ok(Some((buff, ReadType::LongRead)));
            }

            reader.long_read_in_progress = false;
            let size = line_end[k + 1] as usize;
            if !matches!(readed_lines, 2 | 3) {
                return Err(
                    "some error while reading fastq file, please contact authors".to_string(),
                );
            }
            cfastq_reader_clean_up_after_long_fastq_read_from_part(
                reader,
                &buff[size..total],
                last_in_file,
                2,
            )?;
            buff.truncate(size);
            return Ok(Some((buff, ReadType::LongRead)));
        }

        let size = line_end[k + 3] as usize;
        reader.part = buff[size..total].to_vec();
        reader.part_filled = reader.part.len() as u64;
        buff.truncate(size);
        Ok(Some((buff, ReadType::NormalRead)))
    }
}

#[doc = "Original function: CFastqReader::SkipNextEOL (KMC/kmc_core/fastq_reader.cpp:917)"]
pub fn cfastq_reader_skip_next_eol(part: &[u8], pos: &mut i64, size: i64) -> bool {
    let mut i = *pos;
    while i < size - 1 {
        let cur = part[i as usize];
        let next = part[i as usize + 1];
        if (cur == b'\n' || cur == b'\r') && !(next == b'\n' || next == b'\r') {
            break;
        }
        i += 1;
    }
    if i >= size - 1 {
        return false;
    }
    *pos = i + 1;
    true
}

#[doc = "Original function: CFastqReader::GetFullLineFromEnd (KMC/kmc_core/fastq_reader.cpp:932)"]
pub fn cfastq_reader_get_full_line_from_end(
    line_start: &mut i64,
    line_end: &mut i64,
    buff: &[u8],
    pos: &mut i64,
) {
    while *pos >= 0 && buff[*pos as usize] != b'\n' && buff[*pos as usize] != b'\r' {
        *pos -= 1;
    }
    *line_end = *pos + 1;
    if *pos >= 0 && (buff[*pos as usize] == b'\n' || buff[*pos as usize] == b'\r') {
        *pos -= 1;
        if *pos >= 0
            && buff[*pos as usize] != buff[*pos as usize + 1]
            && (buff[*pos as usize] == b'\n' || buff[*pos as usize] == b'\r')
        {
            *pos -= 1;
        }
    }
    while *pos >= 0 && buff[*pos as usize] != b'\n' && buff[*pos as usize] != b'\r' {
        *pos -= 1;
    }
    *line_start = *pos + 1;
}

#[doc = "Original function: CFastqReaderDataSrc::init_stream (KMC/kmc_core/fastq_reader.cpp:952)"]
fn cfastq_reader_data_src_init_stream(input: cbinary_raw_input) -> cfastq_reader_stream {
    match input.compression_type {
        CompressionType::Plain => cfastq_reader_stream::Plain(input),
        CompressionType::Gzip => cfastq_reader_stream::Gzip(Some(GzDecoder::new(input))),
    }
}

#[doc = "Original function: CFastqReaderDataSrc::pop_pack (KMC/kmc_core/fastq_reader.cpp:981)"]
fn cfastq_reader_data_src_pop_pack(input: &mut cbinary_raw_input) -> bool {
    input.queue.recycle(std::mem::take(&mut input.buffer));
    input.position = 0;
    input.size = 0;
    let Some((data, size, part, mode)) = cbinary_pack_queue_pop(&input.queue) else {
        input.queue_closed = true;
        return false;
    };
    input.compression_type = mode;
    input.buffer = data;
    input.size = size as usize;
    input.last_in_file = part == FilePart::End;
    !input.last_in_file
}

#[doc = "Original function: CFastqReaderDataSrc::SetQueue (KMC/kmc_core/fastq_reader.cpp:994)"]
pub fn cfastq_reader_data_src_set_queue(
    src: &mut cfastq_reader_data_src,
    queue: impl Into<cbinary_pack_queue>,
) {
    *src = cfastq_reader_data_src {
        queue: queue.into(),
        ..Default::default()
    };
}

#[doc = "Original function: CFastqReaderDataSrc::Finished (KMC/kmc_core/fastq_reader.cpp:1001)"]
pub fn cfastq_reader_data_src_finished(src: &cfastq_reader_data_src) -> bool {
    src.end_reached
}

#[doc = "Original function: CFastqReaderDataSrc::IgnoreRest (KMC/kmc_core/fastq_reader.h:45)"]
fn cfastq_reader_data_src_ignore_rest(src: &mut cfastq_reader_data_src) {
    src.stream = None;
    while let Some((data, _, _, _)) = cbinary_pack_queue_pop(&src.queue) {
        src.queue.recycle(data);
    }
    src.in_progress = false;
    src.end_reached = true;
}

#[doc = "Original function: CFastqReaderDataSrc::read (KMC/kmc_core/fastq_reader.cpp:1194)"]
pub fn cfastq_reader_data_src_read(
    src: &mut cfastq_reader_data_src,
    buff: &mut [u8],
    size: u64,
    last_in_file: &mut bool,
) -> Result<u64, String> {
    let mut first_in_file = false;
    cfastq_reader_data_src_read_a4fca284(src, buff, size, last_in_file, &mut first_in_file)
}

#[doc = "Original function: CFastqReaderDataSrc::read (KMC/kmc_core/fastq_reader.cpp:1007)"]
pub fn cfastq_reader_data_src_read_a4fca284(
    src: &mut cfastq_reader_data_src,
    buff: &mut [u8],
    size: u64,
    last_in_file: &mut bool,
    first_in_file: &mut bool,
) -> Result<u64, String> {
    *last_in_file = false;
    *first_in_file = false;
    if !src.in_progress {
        let mut input = cbinary_raw_input::default();
        input.queue = src.queue.clone();
        if !cfastq_reader_data_src_pop_pack(&mut input) {
            src.end_reached = input.queue_closed;
            *last_in_file = input.last_in_file;
            return Ok(0);
        }
        src.in_progress = true;
        *first_in_file = true;
        src.stream = Some(cfastq_reader_data_src_init_stream(input));
    }
    let size = (size as usize).min(buff.len());
    let mut read = 0;
    while read < size {
        let output = &mut buff[read..size];
        let n = match src.stream.as_mut().expect("active FASTQ stream") {
            cfastq_reader_stream::Plain(input) => {
                let read = input.read(output).map_err(|error| error.to_string())?;
                src.end_reached = input.queue_closed;
                read
            }
            cfastq_reader_stream::Gzip(decoder) => loop {
                let n = decoder
                    .as_mut()
                    .unwrap()
                    .read(output)
                    .map_err(|_| "Some error while reading gzip file".to_string())?;
                if n != 0 {
                    break n;
                }
                let mut input = decoder.take().unwrap().into_inner();
                let tail = input.fill_buf().map_err(|error| error.to_string())?;
                let next_member = match tail {
                    [] => false,
                    [first] => {
                        let first = *first;
                        let next = cbinary_pack_queue_peek_next_pack_with(
                            &input.queue,
                            |data, _, more| {
                                if more {
                                    data.first().copied()
                                } else {
                                    None
                                }
                            },
                        )
                        .flatten();
                        let Some(next) = next else {
                            return Err("Some error while reading gzip file".to_string());
                        };
                        [first, next] == [0x1f, 0x8b]
                    }
                    _ => tail.starts_with(&[0x1f, 0x8b]),
                };
                if next_member {
                    *decoder = Some(GzDecoder::new(input));
                } else {
                    // Ignore trailing data after the last valid gzip member.
                    while !input.last_in_file && !input.queue_closed {
                        cfastq_reader_data_src_pop_pack(&mut input);
                    }
                    src.end_reached = input.queue_closed;
                    break 0;
                }
            },
        };
        if n == 0 {
            *last_in_file = true;
            src.stream = None;
            src.in_progress = false;
            break;
        }
        read += n;
    }
    Ok(read as u64)
}

#[doc = "Original function: CWFastqReader::CWFastqReader (KMC/kmc_core/fastq_reader.cpp:1206)"]
pub fn cwfastq_reader_cwfastq_reader(
    part_size: u64,
    queue: impl Into<cbinary_pack_queue>,
    file_type: InputType,
    kmer_len: i32,
) -> cwfastq_reader {
    cwfastq_reader {
        part_size,
        queue: queue.into(),
        file_type,
        kmer_len,
        ..Default::default()
    }
}

#[doc = "Original function: CWFastqReader::~CWFastqReader (KMC/kmc_core/fastq_reader.cpp:1221)"]
pub fn cwfastq_reader_destructor_cwfastq_reader(_reader: &mut cwfastq_reader) {}

#[doc = "Original function: CWFastqReader::operator() (KMC/kmc_core/fastq_reader.cpp:1226)"]
pub fn cwfastq_reader_operator(reader: &mut cwfastq_reader) -> Result<(), String> {
    cwfastq_reader_operator_with_sink(reader, None, None).map(|_| ())
}

fn cwfastq_reader_operator_with_sink(
    reader: &mut cwfastq_reader,
    mut consume: Option<&mut dyn FnMut(Vec<u8>, ReadType) -> Result<bool, String>>,
    bam_tasks: Option<&cbam_task_dispatcher>,
) -> Result<u64, String> {
    let mut fqr =
        cfastq_reader_cfastq_reader(reader.file_type, reader.kmer_len, reader.queue.clone());
    cfastq_reader_set_part_size(&mut fqr, reader.part_size);
    if reader.file_type == InputType::Bam {
        if let Some(tasks) = bam_tasks {
            cfastq_reader_process_bam_from_tasks(&mut fqr, tasks, consume.unwrap())?;
        } else {
            cfastq_reader_process_bam(&mut fqr)?;
        }
    } else {
        cfastq_reader_init(&mut fqr);
        let result = (|| {
            while let Some((part, read_type)) = cfastq_reader_get_part_new(&mut fqr)? {
                if let Some(consume) = consume.as_mut() {
                    if !consume(part, read_type)? {
                        return Ok(false);
                    }
                } else {
                    reader.pushed_parts.push((part, read_type));
                }
            }
            Ok::<_, String>(true)
        })();
        if !matches!(result, Ok(true)) {
            cbinary_pack_queue_ignore_rest(&reader.queue);
            cfastq_reader_ignore_rest(&mut fqr);
        }
        result?;
    }
    reader.completed = true;
    Ok(fqr.missing_eol_at_eof)
}

#[doc = "Original function: CWStatsFastqReader::CWStatsFastqReader (KMC/kmc_core/fastq_reader.cpp:1252)"]
pub fn cwstats_fastq_reader_cwstats_fastq_reader(
    part_size: u64,
    queue: impl Into<cbinary_pack_queue>,
    file_type: InputType,
    kmer_len: i32,
) -> cwstats_fastq_reader {
    cwstats_fastq_reader {
        part_size,
        queue: queue.into(),
        file_type,
        kmer_len,
        ..Default::default()
    }
}

#[doc = "Original function: CWStatsFastqReader::~CWStatsFastqReader (KMC/kmc_core/fastq_reader.cpp:1269)"]
pub fn cwstats_fastq_reader_destructor_cwstats_fastq_reader(_reader: &mut cwstats_fastq_reader) {}

#[doc = "Original function: CWStatsFastqReader::operator() (KMC/kmc_core/fastq_reader.cpp:1274)"]
pub fn cwstats_fastq_reader_operator(reader: &mut cwstats_fastq_reader) -> Result<(), String> {
    cwstats_fastq_reader_operator_with_sink(reader, None, None).map(|_| ())
}

fn cwstats_fastq_reader_operator_with_sink(
    reader: &mut cwstats_fastq_reader,
    mut consume: Option<&mut dyn FnMut(Vec<u8>, ReadType) -> Result<bool, String>>,
    bam_tasks: Option<&cbam_task_dispatcher>,
) -> Result<u64, String> {
    let mut fqr =
        cfastq_reader_cfastq_reader(reader.file_type, reader.kmer_len, reader.queue.clone());
    cfastq_reader_set_part_size(&mut fqr, reader.part_size);
    if reader.file_type == InputType::Bam {
        if let Some(tasks) = bam_tasks {
            cfastq_reader_process_bam_from_tasks(&mut fqr, tasks, consume.unwrap())?;
        } else {
            cfastq_reader_process_bam(&mut fqr)?;
        }
    } else {
        cfastq_reader_init(&mut fqr);
        let result = (|| {
            while let Some((part, read_type)) = cfastq_reader_get_part_new(&mut fqr)? {
                if let Some(consume) = consume.as_mut() {
                    if !consume(part, read_type)? {
                        return Ok(false);
                    }
                } else {
                    reader.pushed_parts.push((part, read_type));
                }
            }
            Ok::<_, String>(true)
        })();
        if !matches!(result, Ok(true)) {
            cbinary_pack_queue_ignore_rest(&reader.queue);
            cfastq_reader_ignore_rest(&mut fqr);
        }
        result?;
    }
    reader.completed = true;
    Ok(fqr.missing_eol_at_eof)
}

#[doc = "Original function: map_log (KMC/kmc_core/develop.cpp:10)"]
pub fn map_log(signature_len: u32, map_size: u32, signature_map: &[i32]) -> String {
    let mut out = String::from("SIGNMATURE | ACGT | BIN NO\n");
    let symbols = [b'A', b'C', b'G', b'T'];
    for i in 0..map_size as usize {
        let mut acgt = vec![b'A'; signature_len as usize];
        for j in (0..signature_len).rev() {
            acgt[(signature_len - j - 1) as usize] = symbols[((i as u32 >> (2 * j)) & 3) as usize];
        }
        let acgt = String::from_utf8(acgt).unwrap_or_default();
        if signature_map.get(i).copied().unwrap_or(-1) >= 0 {
            out.push_str(&format!(
                "{i}\t\t{acgt}\t{}\n",
                signature_map.get(i).copied().unwrap_or(-1)
            ));
        } else {
            out.push_str(&format!("{i}\t\t{acgt}\tDISABLED_SIGNATURE\n"));
        }
    }
    out
}

#[doc = "Original function: save_bins_stats (KMC/kmc_core/develop.cpp:40)"]
pub fn save_bins_stats(
    queues: &mut ckmcqueues,
    params: &ckmcparams,
    kmer_size: u64,
    n_reads: u64,
    _signature_len: u32,
    map_size: u32,
    signature_map: &[i32],
) -> String {
    cbin_desc_reset_reading(&mut queues.bd);
    let mut out = String::from("bin_id;n_rec;n_super_kmers;size;2nd stage MEM;n_singatures\n");
    let mut sum_size = 0u64;
    let mut sum_n_rec = 0u64;
    let mut sum_n_plus_x_recs = 0u64;
    let mut sum_n_super_kmers = 0u64;

    loop {
        let bin_id = cbin_desc_get_next_sort_bin(&mut queues.bd);
        if bin_id < 0 {
            break;
        }
        let Some((_file, _name, size, n_rec, n_plus_x_recs, n_super_kmers)) =
            cbin_desc_read_3d240a97(&queues.bd, bin_id)
        else {
            continue;
        };

        let (input_kmer_size, kxmer_counter_size, kxmer_symbols) = if params.max_x != 0 {
            (
                n_plus_x_recs.wrapping_mul(kmer_size),
                n_plus_x_recs.wrapping_mul(std::mem::size_of::<u32>() as u64),
                params.kmer_len.wrapping_add(params.max_x).wrapping_add(1),
            )
        } else {
            (n_rec.wrapping_mul(kmer_size), 0, params.kmer_len)
        };
        let max_out_recs = (n_rec + 1) / u64::from(params.cutoff_min.max(1));

        let byte_log = |x: i64| -> u64 {
            if x < (1 << 8) {
                1
            } else if x < (1 << 16) {
                2
            } else if x < (1 << 24) {
                3
            } else {
                4
            }
        };
        let counter_size = if params.counter_max == 1 {
            0
        } else {
            byte_log(params.cutoff_max).min(byte_log(params.counter_max))
        };

        let kmer_symbols = params.kmer_len.wrapping_sub(params.lut_prefix_len);
        let kmer_bytes = kmer_symbols / 4;
        let out_buffer_size = max_out_recs.wrapping_mul(u64::from(kmer_bytes) + counter_size);

        let rec_len = (kxmer_symbols + 3) / 4;
        let lut_recs = 1u64.wrapping_shl(2u32.wrapping_mul(params.lut_prefix_len));
        let lut_size = lut_recs.wrapping_mul(std::mem::size_of::<u64>() as u64);

        let size = cbin_desc_round_up_to_alignment(size as i64) as u64;
        let input_kmer_size = cbin_desc_round_up_to_alignment(input_kmer_size as i64) as u64;
        let out_buffer_size = cbin_desc_round_up_to_alignment(out_buffer_size as i64) as u64;
        let kxmer_counter_size = cbin_desc_round_up_to_alignment(kxmer_counter_size as i64) as u64;
        let lut_size = cbin_desc_round_up_to_alignment(lut_size as i64) as u64;

        let (part1_size, part2_size) = if rec_len % 2 == 0 {
            (
                input_kmer_size.wrapping_add(kxmer_counter_size),
                size.max(input_kmer_size)
                    .max(out_buffer_size.wrapping_add(lut_size)),
            )
        } else {
            (
                input_kmer_size.wrapping_add(kxmer_counter_size).max(size),
                input_kmer_size.max(out_buffer_size.wrapping_add(lut_size)),
            )
        };
        let req_size = part1_size.wrapping_add(part2_size);

        let mut n_signatures = 0u64;
        for i in 0..map_size {
            if signature_map.get(i as usize).copied().unwrap_or(i32::MIN) == bin_id {
                n_signatures = n_signatures.wrapping_add(1);
            }
        }

        out.push_str(&format!(
            "{bin_id};{n_rec};{n_super_kmers};{size};{req_size};{n_signatures}\n"
        ));
        sum_size = sum_size.wrapping_add(size);
        sum_n_rec = sum_n_rec.wrapping_add(n_rec);
        sum_n_plus_x_recs = sum_n_plus_x_recs.wrapping_add(n_plus_x_recs);
        sum_n_super_kmers = sum_n_super_kmers.wrapping_add(n_super_kmers);
    }
    out.push_str(&format!(
        "SUMMARY;{sum_n_rec};{sum_n_super_kmers};{sum_size}\n"
    ));
    out.push_str(&format!("n_reads: {n_reads}\n"));
    let _ = sum_n_plus_x_recs;
    cbin_desc_reset_reading(&mut queues.bd);
    out
}

#[doc = "Original function: CSplitter::CSplitter (KMC/kmc_core/splitter.cpp:22)"]
pub fn csplitter_csplitter(
    file_type: InputType,
    both_strands: bool,
    kmer_len: u32,
    signature_len: u32,
    homopolymer_compressed: bool,
    mem_part_pmm_reads: u64,
) -> csplitter {
    let mut codes = vec![-1i8; 256];
    codes[b'A' as usize] = 0;
    codes[b'a' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'c' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'g' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes[b't' as usize] = 3;
    csplitter {
        codes,
        file_type,
        both_strands,
        kmer_len,
        signature_len,
        s_mapper: csignature_mapper_csignature_mapper(signature_len, 1),
        homopolymer_compressed,
        mem_part_pmm_reads,
        ..Default::default()
    }
}

#[doc = "Original function: CSplitter::InitBins (KMC/kmc_core/splitter.cpp:56)"]
pub fn csplitter_init_bins(splitter: &mut csplitter, n_bins: u32, buffer_size: u32) {
    splitter.n_bins = n_bins;
    splitter.s_mapper = csignature_mapper_csignature_mapper(splitter.signature_len, n_bins);
    let effective_bins = n_bins.max(1);
    for sig in 0..splitter.s_mapper.map_size {
        splitter.s_mapper.signature_map[sig as usize] = (sig % effective_bins) as i32;
    }
    if splitter.s_mapper.special_signature < splitter.s_mapper.map_size {
        splitter.s_mapper.signature_map[splitter.s_mapper.special_signature as usize] =
            effective_bins.saturating_sub(1) as i32;
    }
    splitter.bins = (0..n_bins)
        .map(|bin| {
            ckmer_bin_collector_ckmer_bin_collector(
                buffer_size,
                bin,
                splitter.kmer_len,
                0,
                splitter.both_strands,
            )
        })
        .collect();
}

#[doc = "Original function: CSplitter::GetSeqLongRead (KMC/kmc_core/splitter.cpp:70)"]
pub fn csplitter_get_seq_long_read(
    splitter: &mut csplitter,
    seq: &mut Vec<i8>,
    header_marker: u8,
) -> bool {
    seq.clear();
    if splitter.part_pos == 0 && splitter.part.first() == Some(&header_marker) {
        splitter.n_reads = splitter.n_reads.wrapping_add(1);
        while splitter.part_pos < splitter.part_size
            && splitter.part[splitter.part_pos as usize] != b'\n'
            && splitter.part[splitter.part_pos as usize] != b'\r'
        {
            splitter.part_pos += 1;
        }
    }
    while seq.len() < splitter.mem_part_pmm_reads as usize && splitter.part_pos < splitter.part_size
    {
        seq.push(splitter.codes[splitter.part[splitter.part_pos as usize] as usize]);
        splitter.part_pos += 1;
    }
    if splitter.part_pos < splitter.part_size {
        splitter.part_pos = splitter
            .part_pos
            .saturating_sub(splitter.kmer_len.saturating_sub(1) as u64);
    }
    true
}

fn csplitter_fastq_skip_line(part: &[u8], part_pos: &mut u64) -> bool {
    let remaining = &part[*part_pos as usize..];
    let length = if matches!(remaining.first(), Some(b'\n' | b'\r')) {
        1
    } else {
        memchr::memchr2(b'\n', b'\r', remaining).map_or(remaining.len(), |eol| eol + 1)
    };
    *part_pos += length as u64;
    *part_pos < part.len() as u64
}

#[cfg(test)]
#[test]
fn splitter_fastq_preserves_crlf_and_sequence_overlap() {
    let mut splitter = csplitter_csplitter(InputType::Fastq, true, 7, 5, false, 16);
    let sequence = &b"ACGTACGTACGTACGTACGTACGTACGTACGT"[..31];
    let mut part = b"@first\r\n".to_vec();
    part.extend_from_slice(sequence);
    part.extend_from_slice(b"\r\n+first\r\n");
    part.extend(std::iter::repeat_n(b'@', sequence.len()));
    part.extend_from_slice(b"\r\n@next\r\nTG\r\n+\r\n!!\r\n");
    splitter.part_size = part.len() as u64;
    splitter.part = part;

    let mut seq = Vec::new();
    for (start, end) in [(0, 16), (10, 26), (20, 31)] {
        assert!(csplitter_get_seq(
            &mut splitter,
            &mut seq,
            ReadType::NormalRead
        ));
        assert_eq!(splitter.n_reads, 1);
        assert!(seq
            .iter()
            .copied()
            .eq((start..end).map(|pos| (pos % 4) as i8)));
        assert_eq!(seq.len(), end - start);
    }

    assert!(csplitter_get_seq(
        &mut splitter,
        &mut seq,
        ReadType::NormalRead
    ));
    assert_eq!(seq, [3, 2]);
    assert_eq!(splitter.n_reads, 2);
    assert!(!csplitter_get_seq(
        &mut splitter,
        &mut seq,
        ReadType::NormalRead
    ));
}

#[cfg(test)]
#[test]
fn splitter_fastq_requires_the_separator_and_final_line_ending() {
    let mut splitter = csplitter_csplitter(InputType::Fastq, true, 7, 5, false, 64);
    let mut seq = Vec::new();
    for input in [
        b"@bad\nACGT\n-\n!!!!\n".as_slice(),
        b"@bad\r\nACGT\r\n+\r\n!!!!",
    ] {
        splitter.part = input.to_vec();
        splitter.part_pos = 0;
        splitter.part_size = input.len() as u64;
        splitter.curr_read_len = 0;
        assert!(!csplitter_get_seq(
            &mut splitter,
            &mut seq,
            ReadType::NormalRead
        ));
    }
}

#[doc = "Original function: CSplitter::GetSeq (KMC/kmc_core/splitter.cpp:92)"]
pub fn csplitter_get_seq(splitter: &mut csplitter, seq: &mut Vec<i8>, read_type: ReadType) -> bool {
    if splitter.part_pos >= splitter.part_size {
        return false;
    }
    seq.clear();
    match splitter.file_type {
        InputType::Fasta | InputType::Kmc => {
            if matches!(read_type, ReadType::LongRead) {
                return csplitter_get_seq_long_read(splitter, seq, b'>');
            }
            let mut c = 0u8;
            let mut pos = 0u32;
            if splitter.curr_read_len == 0 {
                c = splitter.part[splitter.part_pos as usize];
                splitter.part_pos += 1;
                if c != b'>' {
                    return false;
                }
                splitter.n_reads = splitter.n_reads.wrapping_add(1);

                while splitter.part_pos < splitter.part_size {
                    c = splitter.part[splitter.part_pos as usize];
                    splitter.part_pos += 1;
                    if c == b'\n' || c == b'\r' {
                        break;
                    }
                }
                if splitter.part_pos >= splitter.part_size {
                    return false;
                }

                c = splitter.part[splitter.part_pos as usize];
                splitter.part_pos += 1;
                if c >= 32 || c == splitter.part[splitter.part_pos.saturating_sub(2) as usize] {
                    splitter.part_pos = splitter.part_pos.saturating_sub(1);
                } else if splitter.part_pos >= splitter.part_size {
                    return false;
                }

                while splitter.part_pos < splitter.part_size
                    && pos < splitter.mem_part_pmm_reads as u32
                {
                    c = splitter.part[splitter.part_pos as usize];
                    splitter.part_pos += 1;
                    if c == b'\n' || c == b'\r' {
                        break;
                    }
                    seq.push(splitter.codes[c as usize]);
                    pos += 1;
                }

                if splitter.part_pos >= splitter.part_size {
                    return true;
                }
                splitter.curr_read_len = pos;
                if pos >= splitter.mem_part_pmm_reads as u32 {
                    splitter.part_pos = splitter
                        .part_pos
                        .saturating_sub(splitter.kmer_len.saturating_sub(1) as u64);
                    return true;
                }
            } else {
                while splitter.part_pos < splitter.part_size
                    && pos < splitter.mem_part_pmm_reads as u32
                {
                    c = splitter.part[splitter.part_pos as usize];
                    splitter.part_pos += 1;
                    if c == b'\n' || c == b'\r' {
                        break;
                    }
                    seq.push(splitter.codes[c as usize]);
                    pos += 1;
                }

                if splitter.part_pos >= splitter.part_size {
                    return true;
                }
                splitter.curr_read_len = splitter
                    .curr_read_len
                    .wrapping_add(pos.wrapping_sub(splitter.kmer_len).wrapping_add(1));
                if pos >= splitter.mem_part_pmm_reads as u32 {
                    splitter.part_pos = splitter
                        .part_pos
                        .saturating_sub(splitter.kmer_len.saturating_sub(1) as u64);
                    return true;
                }
            }

            splitter.curr_read_len = 0;
            if splitter.part_pos >= splitter.part_size {
                return true;
            }
            let tmp = splitter.part[splitter.part_pos as usize];
            splitter.part_pos += 1;
            if tmp != b'\n' && tmp != b'\r' {
                splitter.part_pos = splitter.part_pos.saturating_sub(1);
            } else if splitter.part_pos >= splitter.part_size {
                return true;
            }
            c == b'\n' || c == b'\r'
        }
        InputType::Fastq => {
            if matches!(read_type, ReadType::LongRead) {
                return csplitter_get_seq_long_read(splitter, seq, b'@');
            }
            let part = &splitter.part[..splitter.part_size as usize];
            let mut c;
            let is_continuation = splitter.curr_read_len != 0;
            if !is_continuation {
                c = part[splitter.part_pos as usize];
                splitter.part_pos += 1;
                if c != b'@' {
                    return false;
                }
                splitter.n_reads = splitter.n_reads.wrapping_add(1);

                if !csplitter_fastq_skip_line(part, &mut splitter.part_pos) {
                    return false;
                }

                c = part[splitter.part_pos as usize];
                splitter.part_pos += 1;
                if c >= 32 || c == part[splitter.part_pos.saturating_sub(2) as usize] {
                    splitter.part_pos = splitter.part_pos.saturating_sub(1);
                } else if splitter.part_pos >= splitter.part_size {
                    return false;
                }
            }

            let seq_limit = splitter.mem_part_pmm_reads as u32;
            let start = splitter.part_pos as usize;
            let window = &part[start..start + (seq_limit as usize).min(part.len() - start)];
            let eol = memchr::memchr2(b'\n', b'\r', window);
            let pos = eol.unwrap_or(window.len());
            seq.extend(
                window[..pos]
                    .iter()
                    .map(|&byte| splitter.codes[byte as usize]),
            );
            splitter.part_pos += pos as u64 + u64::from(eol.is_some());
            if splitter.part_pos >= splitter.part_size {
                return false;
            }
            let pos = pos as u32;
            if is_continuation {
                splitter.curr_read_len = splitter
                    .curr_read_len
                    .wrapping_add(pos.wrapping_sub(splitter.kmer_len).wrapping_add(1));
            } else {
                splitter.curr_read_len = pos;
            }
            if pos >= seq_limit {
                splitter.part_pos = splitter
                    .part_pos
                    .saturating_sub(splitter.kmer_len.saturating_sub(1) as u64);
                return true;
            }

            c = part[splitter.part_pos as usize];
            splitter.part_pos += 1;
            if c != b'\n' && c != b'\r' {
                splitter.part_pos = splitter.part_pos.saturating_sub(1);
            } else if splitter.part_pos >= splitter.part_size {
                return false;
            }

            c = part[splitter.part_pos as usize];
            splitter.part_pos += 1;
            if splitter.part_pos >= splitter.part_size || c != b'+' {
                return false;
            }
            if !csplitter_fastq_skip_line(part, &mut splitter.part_pos) {
                return false;
            }

            c = part[splitter.part_pos as usize];
            splitter.part_pos += 1;
            if c >= 32 || c == part[splitter.part_pos.saturating_sub(2) as usize] {
                splitter.part_pos = splitter.part_pos.saturating_sub(1);
            } else if splitter.part_pos >= splitter.part_size {
                return false;
            }

            splitter.part_pos = splitter
                .part_pos
                .saturating_add(splitter.curr_read_len as u64);
            splitter.curr_read_len = 0;

            if splitter.part_pos >= splitter.part_size {
                return false;
            }
            c = part[splitter.part_pos as usize];
            splitter.part_pos += 1;

            if splitter.part_pos >= splitter.part_size {
                return true;
            }
            let tmp = part[splitter.part_pos as usize];
            splitter.part_pos += 1;
            if tmp != b'\n' && tmp != b'\r' {
                splitter.part_pos = splitter.part_pos.saturating_sub(1);
            } else if splitter.part_pos >= splitter.part_size {
                return true;
            }
            c == b'\n' || c == b'\r'
        }
        InputType::MultilineFasta => {
            if splitter.part[splitter.part_pos as usize] == b'>' {
                splitter.n_reads = splitter.n_reads.wrapping_add(1);
                while splitter.part_pos < splitter.part_size
                    && splitter.part[splitter.part_pos as usize] != b'\n'
                    && splitter.part[splitter.part_pos as usize] != b'\r'
                {
                    splitter.part_pos += 1;
                }
                splitter.part_pos += 1;
                if splitter.part_pos < splitter.part_size
                    && (splitter.part[splitter.part_pos as usize] == b'\n'
                        || splitter.part[splitter.part_pos as usize] == b'\r')
                {
                    splitter.part_pos += 1;
                }
            }
            while splitter.part_pos < splitter.part_size
                && seq.len() < splitter.mem_part_pmm_reads as usize
                && splitter.part[splitter.part_pos as usize] != b'>'
            {
                let c = splitter.part[splitter.part_pos as usize];
                splitter.part_pos += 1;
                seq.push(splitter.codes[c as usize]);
            }
            if splitter.part_pos < splitter.part_size
                && splitter.part[splitter.part_pos as usize] != b'>'
            {
                splitter.part_pos = splitter
                    .part_pos
                    .saturating_sub(splitter.kmer_len.saturating_sub(1) as u64);
            }
            true
        }
        InputType::Bam => loop {
            if splitter.part_pos >= splitter.part_size {
                return false;
            }
            let mut cursor = splitter.part_pos as usize;
            let Some(block_size) = read_int32_t(&splitter.part, &mut cursor) else {
                return false;
            };
            let Some(record_end) = cursor
                .checked_add(block_size as usize)
                .filter(|&end| block_size >= 32 && end <= splitter.part.len())
            else {
                return false;
            };
            cursor += 8;
            let bin_mq_nl = read_uint32_t(&splitter.part, &mut cursor).unwrap();
            let l_read_name = bin_mq_nl & 255;
            let flag_nc = read_uint32_t(&splitter.part, &mut cursor).unwrap();
            let n_cigar_op = flag_nc & 65_535;
            let l_seq = read_int32_t(&splitter.part, &mut cursor).unwrap();
            if l_seq < 0 {
                return false;
            }
            let l_seq = l_seq as u32;
            let seq_pos = cursor + 12 + l_read_name as usize + 4 * n_cigar_op as usize;
            if seq_pos + l_seq.div_ceil(2) as usize > record_end {
                return false;
            }
            let flags = flag_nc >> 16;
            let exclude_read = ((flags >> 8) & 1) != 0 || ((flags >> 11) & 1) != 0;
            splitter.part_pos = seq_pos as u64;
            if !exclude_read {
                let is_rev_comp = ((flags >> 4) & 1) != 0;
                if !splitter.both_strands && is_rev_comp {
                    let rev_mapping = [-1, 3, 2, -1, 1, -1, -1, -1, 0, -1, -1, -1, -1, -1, -1, -1];
                    let n_bytes = l_seq / 2;
                    seq.resize(l_seq as usize, 0);
                    let mut pos_after = l_seq as usize;
                    for _ in 0..n_bytes {
                        let byte = splitter.part[splitter.part_pos as usize];
                        splitter.part_pos += 1;
                        pos_after -= 1;
                        seq[pos_after] = rev_mapping[(byte >> 4) as usize];
                        pos_after -= 1;
                        seq[pos_after] = rev_mapping[(byte & 15) as usize];
                    }
                    if (l_seq & 1) != 0 {
                        let byte = splitter.part[splitter.part_pos as usize];
                        splitter.part_pos += 1;
                        pos_after -= 1;
                        seq[pos_after] = rev_mapping[(byte >> 4) as usize];
                    }
                } else {
                    let mapping = [-1, 0, 1, -1, 2, -1, -1, -1, 3, -1, -1, -1, -1, -1, -1, -1];
                    let n_bytes = l_seq / 2;
                    for _ in 0..n_bytes {
                        let byte = splitter.part[splitter.part_pos as usize];
                        splitter.part_pos += 1;
                        seq.push(mapping[(byte >> 4) as usize]);
                        seq.push(mapping[(byte & 15) as usize]);
                    }
                    if (l_seq & 1) != 0 {
                        let byte = splitter.part[splitter.part_pos as usize];
                        splitter.part_pos += 1;
                        seq.push(mapping[(byte >> 4) as usize]);
                    }
                }
            }
            splitter.part_pos = record_end as u64;

            if !exclude_read {
                splitter.n_reads = splitter.n_reads.wrapping_add(1);
                return true;
            }
        },
    }
}

#[doc = "Original function: CSplitter::HomopolymerCompressSeq (KMC/kmc_core/splitter.cpp:424)"]
pub fn csplitter_homopolymer_compress_seq(seq: &mut Vec<i8>) {
    if seq.len() <= 1 {
        return;
    }
    let mut write_pos = 0usize;
    for read_pos in 1..seq.len() {
        if seq[read_pos] != seq[write_pos] {
            write_pos += 1;
            seq[write_pos] = seq[read_pos];
        }
    }
    seq.truncate(write_pos + 1);
}

#[doc = "Original function: CSplitter::CalcStats (KMC/kmc_core/splitter.cpp:439)"]
pub fn csplitter_calc_stats(
    splitter: &mut csplitter,
    part: &[u8],
    read_type: ReadType,
    stats: &mut [u32],
) {
    csplitter_set_part(splitter, part.to_vec());
    csplitter_calc_part_stats(splitter, read_type, stats);
}

fn csplitter_calc_part_stats(splitter: &mut csplitter, read_type: ReadType, stats: &mut [u32]) {
    let mut seq = Vec::new();
    let mut current_signature = cmmer_cmmer(splitter.signature_len);
    let mut end_mmer = cmmer_cmmer(splitter.signature_len);
    while csplitter_get_seq(splitter, &mut seq, read_type) {
        if splitter.homopolymer_compressed {
            csplitter_homopolymer_compress_seq(&mut seq);
        }
        let seq_size = seq.len() as u32;
        let mut i = 0u32;
        let mut len = 0u32;
        while i + splitter.kmer_len - 1 < seq_size {
            let mut contains_n = false;
            for _ in 0..splitter.signature_len {
                if seq[i as usize] < 0 {
                    contains_n = true;
                    break;
                }
                i += 1;
            }
            if contains_n {
                i += 1;
                continue;
            }

            len = splitter.signature_len;
            let mut signature_start_pos = i - splitter.signature_len;
            cmmer_insert_7a8d5ad9(
                &mut current_signature,
                csplitter_unsigned_symbols(&seq[signature_start_pos as usize..]),
            );
            cmmer_set(&mut end_mmer, &current_signature);

            while i < seq_size {
                if seq[i as usize] < 0 {
                    if len >= splitter.kmer_len {
                        if let Some(slot) = stats.get_mut(cmmer_get(&current_signature) as usize) {
                            *slot = slot.wrapping_add(
                                1u32.wrapping_add(len.wrapping_sub(splitter.kmer_len)),
                            );
                        }
                    }
                    len = 0;
                    i += 1;
                    break;
                }
                cmmer_insert(&mut end_mmer, seq[i as usize] as u8);
                if cmmer_operator_less(&end_mmer, &current_signature) {
                    if len >= splitter.kmer_len {
                        if let Some(slot) = stats.get_mut(cmmer_get(&current_signature) as usize) {
                            *slot = slot.wrapping_add(
                                1u32.wrapping_add(len.wrapping_sub(splitter.kmer_len)),
                            );
                        }
                        len = splitter.kmer_len - 1;
                    }
                    cmmer_set(&mut current_signature, &end_mmer);
                    signature_start_pos = i - splitter.signature_len + 1;
                } else if cmmer_operator_equal(&end_mmer, &current_signature) {
                    cmmer_set(&mut current_signature, &end_mmer);
                    signature_start_pos = i - splitter.signature_len + 1;
                } else if signature_start_pos + splitter.kmer_len - 1 < i {
                    if let Some(slot) = stats.get_mut(cmmer_get(&current_signature) as usize) {
                        *slot = slot
                            .wrapping_add(1u32.wrapping_add(len.wrapping_sub(splitter.kmer_len)));
                    }
                    len = splitter.kmer_len - 1;
                    signature_start_pos += 1;
                    cmmer_insert_7a8d5ad9(
                        &mut end_mmer,
                        csplitter_unsigned_symbols(&seq[signature_start_pos as usize..]),
                    );
                    cmmer_set(&mut current_signature, &end_mmer);
                    for j in signature_start_pos + splitter.signature_len..=i {
                        cmmer_insert(&mut end_mmer, seq[j as usize] as u8);
                        if cmmer_operator_less_equal(&end_mmer, &current_signature) {
                            cmmer_set(&mut current_signature, &end_mmer);
                            signature_start_pos = j - splitter.signature_len + 1;
                        }
                    }
                }
                len += 1;
                i += 1;
            }
        }
        if len >= splitter.kmer_len {
            if let Some(slot) = stats.get_mut(cmmer_get(&current_signature) as usize) {
                *slot = slot.wrapping_add(1u32.wrapping_add(len.wrapping_sub(splitter.kmer_len)));
            }
        }
    }
}

#[doc = "Original function: CSplitter::ProcessReadsOnlyEstimate (KMC/kmc_core/splitter.cpp:537)"]
pub fn csplitter_process_reads_only_estimate(
    splitter: &mut csplitter,
    part: &[u8],
    read_type: ReadType,
) -> bool {
    csplitter_set_part(splitter, part.to_vec());
    let mut seq = Vec::new();
    while csplitter_get_seq(splitter, &mut seq, read_type) {
        if let Some(estimator) = splitter.nt_hash_estimator.as_mut() {
            crate::nthash::cnt_hash_estimator_process(estimator, &seq, seq.len() as u32);
        } else {
            splitter.estimated_reads.push(seq.clone());
        }
    }
    true
}

#[doc = "Original function: CSplitter::ProcessReads (KMC/kmc_core/splitter.cpp:557)"]
pub fn csplitter_process_reads(splitter: &mut csplitter, part: &[u8], read_type: ReadType) -> bool {
    csplitter_set_part(splitter, part.to_vec());
    csplitter_process_part(splitter, read_type)
}

fn csplitter_set_part(splitter: &mut csplitter, part: Vec<u8>) {
    splitter.part_size = part.len() as u64;
    splitter.part = part;
    splitter.part_pos = 0;
}

fn csplitter_process_part(splitter: &mut csplitter, read_type: ReadType) -> bool {
    let mut seq = Vec::new();
    let mut current_signature = cmmer_cmmer(splitter.signature_len);
    let mut end_mmer = cmmer_cmmer(splitter.signature_len);
    while csplitter_get_seq(splitter, &mut seq, read_type) {
        if let Some(estimator) = splitter.nt_hash_estimator.as_mut() {
            crate::nthash::cnt_hash_estimator_process(estimator, &seq, seq.len() as u32);
        }
        if splitter.homopolymer_compressed {
            csplitter_homopolymer_compress_seq(&mut seq);
        }
        let seq_size = seq.len() as u32;
        let mut i = 0u32;
        let mut len = 0u32;
        while i + splitter.kmer_len - 1 < seq_size {
            let mut contains_n = false;
            for _ in 0..splitter.signature_len {
                if seq[i as usize] < 0 {
                    contains_n = true;
                    break;
                }
                i += 1;
            }
            if contains_n {
                i += 1;
                continue;
            }

            len = splitter.signature_len;
            let mut signature_start_pos = i - splitter.signature_len;
            cmmer_insert_7a8d5ad9(
                &mut current_signature,
                csplitter_unsigned_symbols(&seq[signature_start_pos as usize..]),
            );
            cmmer_set(&mut end_mmer, &current_signature);

            while i < seq_size {
                if seq[i as usize] < 0 {
                    if len >= splitter.kmer_len && !splitter.bins.is_empty() {
                        let bin_no = csignature_mapper_get_bin_id(
                            &splitter.s_mapper,
                            cmmer_get(&current_signature),
                        );
                        let bin_no = if bin_no >= 0 { bin_no as usize } else { 0 };
                        let start = (i - len) as usize;
                        let packed = csplitter_unsigned_symbols(&seq[start..i as usize]);
                        ckmer_bin_collector_put_extended_kmer(
                            &mut splitter.bins[bin_no],
                            packed,
                            len,
                        );
                        splitter.total_kmers = splitter.total_kmers.wrapping_add(
                            len.wrapping_sub(splitter.kmer_len).wrapping_add(1) as u64,
                        );
                    }
                    len = 0;
                    i += 1;
                    break;
                }

                cmmer_insert(&mut end_mmer, seq[i as usize] as u8);
                if cmmer_operator_less(&end_mmer, &current_signature) {
                    if len >= splitter.kmer_len && !splitter.bins.is_empty() {
                        let bin_no = csignature_mapper_get_bin_id(
                            &splitter.s_mapper,
                            cmmer_get(&current_signature),
                        );
                        let bin_no = if bin_no >= 0 { bin_no as usize } else { 0 };
                        let start = (i - len) as usize;
                        let packed = csplitter_unsigned_symbols(&seq[start..i as usize]);
                        ckmer_bin_collector_put_extended_kmer(
                            &mut splitter.bins[bin_no],
                            packed,
                            len,
                        );
                        splitter.total_kmers = splitter.total_kmers.wrapping_add(
                            len.wrapping_sub(splitter.kmer_len).wrapping_add(1) as u64,
                        );
                        len = splitter.kmer_len - 1;
                    }
                    cmmer_set(&mut current_signature, &end_mmer);
                    signature_start_pos = i - splitter.signature_len + 1;
                } else if cmmer_operator_equal(&end_mmer, &current_signature) {
                    cmmer_set(&mut current_signature, &end_mmer);
                    signature_start_pos = i - splitter.signature_len + 1;
                } else if signature_start_pos + splitter.kmer_len - 1 < i {
                    if !splitter.bins.is_empty() {
                        let bin_no = csignature_mapper_get_bin_id(
                            &splitter.s_mapper,
                            cmmer_get(&current_signature),
                        );
                        let bin_no = if bin_no >= 0 { bin_no as usize } else { 0 };
                        let start = (i - len) as usize;
                        let packed = csplitter_unsigned_symbols(&seq[start..i as usize]);
                        ckmer_bin_collector_put_extended_kmer(
                            &mut splitter.bins[bin_no],
                            packed,
                            len,
                        );
                        splitter.total_kmers = splitter.total_kmers.wrapping_add(
                            len.wrapping_sub(splitter.kmer_len).wrapping_add(1) as u64,
                        );
                    }
                    len = splitter.kmer_len - 1;
                    signature_start_pos += 1;
                    cmmer_insert_7a8d5ad9(
                        &mut end_mmer,
                        csplitter_unsigned_symbols(&seq[signature_start_pos as usize..]),
                    );
                    cmmer_set(&mut current_signature, &end_mmer);
                    for j in signature_start_pos + splitter.signature_len..=i {
                        cmmer_insert(&mut end_mmer, seq[j as usize] as u8);
                        if cmmer_operator_less_equal(&end_mmer, &current_signature) {
                            cmmer_set(&mut current_signature, &end_mmer);
                            signature_start_pos = j - splitter.signature_len + 1;
                        }
                    }
                }

                len += 1;
                if len == splitter.kmer_len + 255 {
                    if !splitter.bins.is_empty() {
                        let bin_no = csignature_mapper_get_bin_id(
                            &splitter.s_mapper,
                            cmmer_get(&current_signature),
                        );
                        let bin_no = if bin_no >= 0 { bin_no as usize } else { 0 };
                        let start = (i + 1 - len) as usize;
                        let packed = csplitter_unsigned_symbols(&seq[start..i as usize + 1]);
                        ckmer_bin_collector_put_extended_kmer(
                            &mut splitter.bins[bin_no],
                            packed,
                            len,
                        );
                        splitter.total_kmers = splitter.total_kmers.wrapping_add(
                            len.wrapping_sub(splitter.kmer_len).wrapping_add(1) as u64,
                        );
                    }
                    i = i.saturating_sub(splitter.kmer_len.saturating_sub(2));
                    len = 0;
                    break;
                }
                i += 1;
            }
        }

        if len >= splitter.kmer_len {
            if !splitter.bins.is_empty() {
                let bin_no =
                    csignature_mapper_get_bin_id(&splitter.s_mapper, cmmer_get(&current_signature));
                let bin_no = if bin_no >= 0 { bin_no as usize } else { 0 };
                let start = (i - len) as usize;
                let packed = csplitter_unsigned_symbols(&seq[start..i as usize]);
                ckmer_bin_collector_put_extended_kmer(&mut splitter.bins[bin_no], packed, len);
            }
            splitter.total_kmers = splitter
                .total_kmers
                .wrapping_add(len.wrapping_sub(splitter.kmer_len).wrapping_add(1) as u64);
        }
    }
    true
}

fn csplitter_unsigned_symbols(seq: &[i8]) -> &[u8] {
    // i8 and u8 have the same size and alignment and accept every bit pattern.
    unsafe { std::slice::from_raw_parts(seq.as_ptr().cast(), seq.len()) }
}

#[doc = "Original function: CSplitter::ProcessReadsSmallK (KMC/kmc_core/splitter.cpp:682)"]
pub fn csplitter_process_reads_small_k(
    splitter: &mut csplitter,
    part: &[u8],
    read_type: ReadType,
    small_k_buf: &mut csmall_kbuf,
) -> bool {
    csplitter_set_part(splitter, part.to_vec());
    csplitter_process_part_small_k(splitter, read_type, small_k_buf)
}

fn csplitter_process_part_small_k(
    splitter: &mut csplitter,
    read_type: ReadType,
    small_k_buf: &mut csmall_kbuf,
) -> bool {
    if splitter.both_strands {
        csplitter_count_small_k::<true>(splitter, read_type, small_k_buf);
    } else {
        csplitter_count_small_k::<false>(splitter, read_type, small_k_buf);
    }
    true
}

fn csplitter_count_small_k<const BOTH_STRANDS: bool>(
    splitter: &mut csplitter,
    read_type: ReadType,
    counts: &mut csmall_kbuf,
) {
    let k = splitter.kmer_len as usize;
    let mask = u64::MAX >> (64 - 2 * k);
    let reverse_shift = 2 * (k - 1);
    let mut seq = Vec::new();
    let mut total = 0u64;
    while csplitter_get_seq(splitter, &mut seq, read_type) {
        if splitter.homopolymer_compressed {
            csplitter_homopolymer_compress_seq(&mut seq);
        }
        if seq.len() < k {
            continue;
        }
        let (prefix, rest) = seq.split_at(k - 1);
        let mut forward = 0u64;
        let mut reverse = 0u64;
        let mut omit = 0;
        for (i, &symbol) in prefix.iter().enumerate() {
            if symbol < 0 {
                omit = i + 1;
            }
            let symbol = symbol.max(0) as u64;
            forward = (forward << 2) | symbol;
            if BOTH_STRANDS {
                reverse |= (3 - symbol) << (2 * (i + 1));
            }
        }
        for &symbol in rest {
            if symbol < 0 {
                omit = k;
            }
            let symbol = symbol.max(0) as u64;
            forward = ((forward << 2) | symbol) & mask;
            if BOTH_STRANDS {
                reverse = (reverse >> 2) | ((3 - symbol) << reverse_shift);
            }
            if omit != 0 {
                omit -= 1;
                continue;
            }
            let index = if BOTH_STRANDS {
                forward.min(reverse)
            } else {
                forward
            } as usize;
            if let Some(count) = counts.buf.get_mut(index) {
                *count = count.wrapping_add(1);
            } else {
                counts.buf.resize(index + 1, 0);
                counts.buf[index] = 1;
            }
            total += 1;
        }
    }
    splitter.total_kmers = splitter.total_kmers.wrapping_add(total);
}

#[doc = "Original function: CSplitter::Complete (KMC/kmc_core/splitter.cpp:809)"]
pub fn csplitter_complete(splitter: &mut csplitter) {
    for bin in &mut splitter.bins {
        if bin.buffer_pos != 0 {
            ckmer_bin_collector_flush(bin);
        }
    }
    splitter.completed = true;
}

#[doc = "Original function: CWSplitter::CWSplitter (KMC/kmc_core/splitter.cpp:821)"]
pub fn cwsplitter_cwsplitter(parts: Vec<(Vec<u8>, ReadType)>, spl: csplitter) -> cwsplitter {
    cwsplitter {
        parts,
        spl,
        ..Default::default()
    }
}

pub fn cwsplitter_operator(wrapper: &mut cwsplitter) {
    let parts = std::mem::take(&mut wrapper.parts);
    cwsplitter_operator_from_queue(wrapper, parts).expect("in-memory splitter flush");
}

#[doc = "Original function: CWSplitter::operator() (KMC/kmc_core/splitter.cpp:832)"]
fn cwsplitter_operator_from_queue(
    wrapper: &mut cwsplitter,
    parts: impl IntoIterator<Item = (Vec<u8>, ReadType)>,
) -> Result<(), String> {
    for (part, read_type) in parts {
        csplitter_set_part(&mut wrapper.spl, part);
        csplitter_process_part(&mut wrapper.spl, read_type);
        if wrapper.spl.bins.iter().any(|bin| bin.queue_closed) {
            return Err("KMC bin storer stopped".to_string());
        }
    }
    csplitter_complete(&mut wrapper.spl);
    if wrapper.spl.bins.iter().any(|bin| bin.queue_closed) {
        return Err("KMC bin storer stopped".to_string());
    }
    wrapper.n_reads = wrapper.spl.n_reads;
    wrapper.completed = true;
    Ok(())
}

#[doc = "Original function: CWSplitter::~CWSplitter (KMC/kmc_core/splitter.cpp:856)"]
pub fn cwsplitter_destructor_cwsplitter(_wrapper: &mut cwsplitter) {}

#[doc = "Original function: CWSplitter::GetTotal (KMC/kmc_core/splitter.cpp:862)"]
pub fn cwsplitter_get_total(wrapper: &cwsplitter) -> u64 {
    wrapper.n_reads
}

#[doc = "Original function: CWStatsSplitter::CWStatsSplitter (KMC/kmc_core/splitter.cpp:878)"]
pub fn cwstats_splitter_cwstats_splitter(
    parts: Vec<(Vec<u8>, ReadType)>,
    spl: csplitter,
) -> cwstats_splitter {
    let stats_len = 1usize
        .wrapping_shl(spl.signature_len.wrapping_mul(2))
        .wrapping_add(1);
    cwstats_splitter {
        parts,
        spl,
        stats: vec![0; stats_len],
        ..Default::default()
    }
}

#[doc = "Original function: CWStatsSplitter::~CWStatsSplitter (KMC/kmc_core/splitter.cpp:893)"]
pub fn cwstats_splitter_destructor_cwstats_splitter(_wrapper: &mut cwstats_splitter) {}

#[doc = "Original function: CWStatsSplitter::operator() (KMC/kmc_core/splitter.cpp:900)"]
pub fn cwstats_splitter_operator(wrapper: &mut cwstats_splitter) {
    let parts = std::mem::take(&mut wrapper.parts);
    cwstats_splitter_consume_parts(wrapper, parts);
}

fn cwstats_splitter_consume_parts(
    wrapper: &mut cwstats_splitter,
    parts: impl IntoIterator<Item = (Vec<u8>, ReadType)>,
) {
    for (part, read_type) in parts {
        csplitter_set_part(&mut wrapper.spl, part);
        csplitter_calc_part_stats(&mut wrapper.spl, read_type, &mut wrapper.stats);
    }
    wrapper.completed = true;
}

#[doc = "Original function: CWStatsSplitter::GetStats (KMC/kmc_core/splitter.cpp:920)"]
pub fn cwstats_splitter_get_stats(wrapper: &cwstats_splitter) -> Vec<u32> {
    wrapper.stats.clone()
}

#[doc = "Original function: CWSmallKSplitter<COUNTER_TYPE>::CWSmallKSplitter (KMC/kmc_core/splitter.cpp:935)"]
pub fn cwsmall_ksplitter_counter_type_cwsmall_ksplitter(
    parts: Vec<(Vec<u8>, ReadType)>,
    spl: csplitter,
) -> cwsmall_ksplitter {
    cwsmall_ksplitter {
        parts,
        spl,
        ..Default::default()
    }
}

#[doc = "Original function: CWSmallKSplitter<COUNTER_TYPE>::~CWSmallKSplitter (KMC/kmc_core/splitter.cpp:946)"]
pub fn cwsmall_ksplitter_counter_type_destructor_cwsmall_ksplitter(
    _wrapper: &mut cwsmall_ksplitter,
) {
}

#[doc = "Original function: CWSmallKSplitter<COUNTER_TYPE>::operator() (KMC/kmc_core/splitter.cpp:952)"]
pub fn cwsmall_ksplitter_counter_type_operator(wrapper: &mut cwsmall_ksplitter) {
    let parts = std::mem::take(&mut wrapper.parts);
    cwsmall_ksplitter_consume_parts(wrapper, parts);
}

fn cwsmall_ksplitter_consume_parts(
    wrapper: &mut cwsmall_ksplitter,
    parts: impl IntoIterator<Item = (Vec<u8>, ReadType)>,
) {
    for (part, read_type) in parts {
        csplitter_set_part(&mut wrapper.spl, part);
        csplitter_process_part_small_k(&mut wrapper.spl, read_type, &mut wrapper.small_k_buf);
    }
    wrapper.n_reads = wrapper.spl.n_reads;
    wrapper.total_kmers = wrapper.spl.total_kmers;
    wrapper.completed = true;
}

#[doc = "Original function: CWSmallKSplitter<COUNTER_TYPE>::GetTotal (KMC/kmc_core/splitter.cpp:978)"]
pub fn cwsmall_ksplitter_counter_type_get_total(wrapper: &cwsmall_ksplitter) -> (u64, u64) {
    (wrapper.n_reads, wrapper.total_kmers)
}

#[doc = "Original function: CWEstimateOnlySplitter::CWEstimateOnlySplitter (KMC/kmc_core/splitter.cpp:993)"]
pub fn cwestimate_only_splitter_cwestimate_only_splitter(
    parts: Vec<(Vec<u8>, ReadType)>,
    spl: csplitter,
) -> cwestimate_only_splitter {
    cwestimate_only_splitter {
        parts,
        spl,
        ..Default::default()
    }
}

#[doc = "Original function: CWEstimateOnlySplitter::operator() (KMC/kmc_core/splitter.cpp:1002)"]
pub fn cwestimate_only_splitter_operator(wrapper: &mut cwestimate_only_splitter) {
    let parts = std::mem::take(&mut wrapper.parts);
    cwestimate_only_splitter_consume_parts(wrapper, parts);
}

fn cwestimate_only_splitter_consume_parts(
    wrapper: &mut cwestimate_only_splitter,
    parts: impl IntoIterator<Item = (Vec<u8>, ReadType)>,
) {
    for (part, read_type) in parts {
        csplitter_process_reads_only_estimate(&mut wrapper.spl, &part, read_type);
    }
    wrapper.n_reads = wrapper.spl.n_reads;
    wrapper.completed = true;
}

#[doc = "Original function: CWEstimateOnlySplitter::~CWEstimateOnlySplitter (KMC/kmc_core/splitter.cpp:1024)"]
pub fn cwestimate_only_splitter_destructor_cwestimate_only_splitter(
    _wrapper: &mut cwestimate_only_splitter,
) {
}

#[doc = "Original function: CWEstimateOnlySplitter::GetTotal (KMC/kmc_core/splitter.cpp:1030)"]
pub fn cwestimate_only_splitter_get_total(wrapper: &cwestimate_only_splitter) -> u64 {
    wrapper.n_reads
}

#[doc = "Original function: CMemDiskFile::CMemDiskFile (KMC/kmc_core/mem_disk_file.cpp:18)"]
pub fn cmem_disk_file_cmem_disk_file(memory_mode: bool) -> cmem_disk_file {
    cmem_disk_file {
        memory_mode,
        ..cmem_disk_file::default()
    }
}

#[doc = "Original function: CMemDiskFile::Open (KMC/kmc_core/mem_disk_file.cpp:25)"]
pub fn cmem_disk_file_open(file: &mut cmem_disk_file, f_name: &str) -> Result<(), String> {
    if !file.memory_mode {
        let handle = File::options()
            .read(true)
            .write(true)
            .create(true)
            .truncate(true)
            .open(f_name)
            .map_err(|_| format!("Error: Cannot open temporary file {f_name}"))?;
        file.file = Some(handle);
    }
    file.name = f_name.to_string();
    file.read_pos = 0;
    Ok(())
}

#[doc = "Original function: CMemDiskFile::Rewind (KMC/kmc_core/mem_disk_file.cpp:47)"]
pub fn cmem_disk_file_rewind(file: &mut cmem_disk_file) -> Result<(), String> {
    if file.memory_mode {
        file.read_pos = 0;
    } else if let Some(handle) = &mut file.file {
        handle
            .seek(SeekFrom::Start(0))
            .map_err(|err| err.to_string())?;
    }
    Ok(())
}

#[doc = "Original function: CMemDiskFile::Close (KMC/kmc_core/mem_disk_file.cpp:60)"]
pub fn cmem_disk_file_close(file: &mut cmem_disk_file) -> i32 {
    if file.memory_mode {
        file.container.clear();
        file.read_pos = 0;
        0
    } else {
        file.file = None;
        0
    }
}

#[doc = "Original function: CMemDiskFile::Remove (KMC/kmc_core/mem_disk_file.cpp:84)"]
pub fn cmem_disk_file_remove(file: &cmem_disk_file) {
    if !file.memory_mode && !file.name.is_empty() {
        let _ = std::fs::remove_file(&file.name);
    }
}

#[doc = "Original function: CMemDiskFile::Read (KMC/kmc_core/mem_disk_file.cpp:90)"]
pub fn cmem_disk_file_read(
    file: &mut cmem_disk_file,
    ptr: &mut [u8],
    size: usize,
    count: usize,
) -> usize {
    let requested = size.saturating_mul(count);
    if file.memory_mode {
        let mut copied = 0;
        let mut total = 0;
        for chunk in &file.container {
            total += chunk.len();
            let n = chunk.len().min(ptr.len().saturating_sub(copied));
            if n != 0 {
                ptr[copied..copied + n].copy_from_slice(&chunk[..n]);
            }
            copied += n;
        }
        file.container.clear();
        file.read_pos = 0;
        total
    } else if let Some(handle) = &mut file.file {
        if size == 0 || count == 0 {
            return 0;
        }
        let requested = requested.min(ptr.len());
        handle.read(&mut ptr[..requested]).unwrap_or(0) / size
    } else {
        0
    }
}

#[doc = "Original function: CMemDiskFile::Write (KMC/kmc_core/mem_disk_file.cpp:111)"]
pub fn cmem_disk_file_write(
    file: &mut cmem_disk_file,
    ptr: &[u8],
    size: usize,
    count: usize,
) -> usize {
    let requested = size.saturating_mul(count).min(ptr.len());
    if file.memory_mode {
        file.container.push(ptr[..requested].to_vec());
        requested
    } else if let Some(handle) = &mut file.file {
        if size == 0 || count == 0 {
            return 0;
        }
        handle.write(&ptr[..requested]).unwrap_or(0) / size
    } else {
        0
    }
}

#[doc = "Original function: CMemDiskFile::~CMemDiskFile (KMC/kmc_core/mem_disk_file.cpp:127)"]
pub fn cmem_disk_file_destructor_cmem_disk_file(file: &mut cmem_disk_file) {
    cmem_disk_file_close(file);
    cmem_disk_file_remove(file);
}

#[doc = "Original function: rol1 (KMC/kmc_core/libs/ntHash/ntHash.hpp:350)"]
pub fn rol1(v: u64) -> u64 {
    v.rotate_left(1)
}

#[doc = "Original function: rolx (KMC/kmc_core/libs/ntHash/ntHash.hpp:355)"]
pub fn rolx(v: u64, x: u32) -> u64 {
    v.rotate_left(x)
}

#[doc = "Original function: ror1 (KMC/kmc_core/libs/ntHash/ntHash.hpp:360)"]
pub fn ror1(v: u64) -> u64 {
    v.rotate_right(1)
}

#[doc = "Original function: rol31 (KMC/kmc_core/libs/ntHash/ntHash.hpp:365)"]
pub fn rol31(v: u64, mut s: u32) -> u64 {
    s %= 31;
    ((v << s) | (v >> (31 - s))) & 0x7fff_ffff
}

#[doc = "Original function: rol33 (KMC/kmc_core/libs/ntHash/ntHash.hpp:371)"]
pub fn rol33(v: u64, mut s: u32) -> u64 {
    s %= 33;
    ((v << s) | (v >> (33 - s))) & 0x1_ffff_ffff
}

#[doc = "Original function: swapbits033 (KMC/kmc_core/libs/ntHash/ntHash.hpp:377)"]
pub fn swapbits033(v: u64) -> u64 {
    let x = (v ^ (v >> 33)) & 1;
    v ^ (x | (x << 33))
}

#[doc = "Original function: swapbits3263 (KMC/kmc_core/libs/ntHash/ntHash.hpp:383)"]
pub fn swapbits3263(v: u64) -> u64 {
    let x = ((v >> 32) ^ (v >> 63)) & 1;
    v ^ ((x << 32) | (x << 63))
}

#[doc = "Original function: swapxbits033 (KMC/kmc_core/libs/ntHash/ntHash.hpp:388)"]
pub fn swapxbits033(v: u64, x: u32) -> u64 {
    let mask = if x == 0 { 0 } else { u64::MAX >> (64 - x) };
    let y = (v ^ (v >> 33)) & mask;
    v ^ (y | (y << 33))
}

#[doc = "Original function: NTF64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:394)"]
pub fn ntf64(kmer_seq: &[u8], k: u32) -> u64 {
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = 0;
    let k = k as usize;
    for i in 0..k / 4 {
        h_val = swapxbits033(rolx(h_val, 4), 4);
        let curr_offset = 4 * i;
        h_val ^= ms_tab(kmer_seq[curr_offset], 3)
            ^ ms_tab(kmer_seq[curr_offset + 1], 2)
            ^ ms_tab(kmer_seq[curr_offset + 2], 1)
            ^ ms_tab(kmer_seq[curr_offset + 3], 0);
    }
    let remainder = k % 4;
    h_val = if remainder == 0 {
        let y = h_val ^ (h_val >> 33);
        h_val ^ (y | (y << 33))
    } else {
        swapxbits033(rolx(h_val, remainder as u32), remainder as u32)
    };
    if remainder == 3 {
        h_val ^=
            ms_tab(kmer_seq[k - 3], 2) ^ ms_tab(kmer_seq[k - 2], 1) ^ ms_tab(kmer_seq[k - 1], 0);
    } else if remainder == 2 {
        h_val ^= ms_tab(kmer_seq[k - 2], 1) ^ ms_tab(kmer_seq[k - 1], 0);
    } else if remainder == 1 {
        h_val ^= ms_tab(kmer_seq[k - 1], 0);
    }
    h_val
}

#[doc = "Original function: NTR64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:419)"]
pub fn ntr64(kmer_seq: &[u8], k: u32) -> u64 {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = 0;
    let k = k as usize;
    let remainder = k % 4;
    if remainder == 3 {
        h_val ^= ms_tab(kmer_seq[k - 1] & CP_OFF, 2)
            ^ ms_tab(kmer_seq[k - 2] & CP_OFF, 1)
            ^ ms_tab(kmer_seq[k - 3] & CP_OFF, 0);
    } else if remainder == 2 {
        h_val ^= ms_tab(kmer_seq[k - 1] & CP_OFF, 1) ^ ms_tab(kmer_seq[k - 2] & CP_OFF, 0);
    } else if remainder == 1 {
        h_val ^= ms_tab(kmer_seq[k - 1] & CP_OFF, 0);
    }
    for i in 0..k / 4 {
        h_val = swapxbits033(rolx(h_val, 4), 4);
        let curr_offset = 4 * (k / 4 - i) - 1;
        h_val ^= ms_tab(kmer_seq[curr_offset] & CP_OFF, 3)
            ^ ms_tab(kmer_seq[curr_offset - 1] & CP_OFF, 2)
            ^ ms_tab(kmer_seq[curr_offset - 2] & CP_OFF, 1)
            ^ ms_tab(kmer_seq[curr_offset - 3] & CP_OFF, 0);
    }
    h_val
}

#[doc = "Original function: NTF64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:442)"]
pub fn ntf64_5e26dc65(fh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = rol1(fh_val);
    h_val = swapbits033(h_val);
    h_val ^= SEED_TAB[(char_in) as usize];
    h_val ^= ms_tab(char_out, k);
    h_val
}

#[doc = "Original function: NTR64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:451)"]
pub fn ntr64_a09f6fc6(rh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = rh_val ^ ms_tab(char_in & CP_OFF, k);
    h_val ^= SEED_TAB[(char_out & CP_OFF) as usize];
    h_val = ror1(h_val);
    h_val = swapbits3263(h_val);
    h_val
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:460)"]
pub fn ntc64(kmer_seq: &[u8], k: u32) -> u64 {
    let fh_val = ntf64(kmer_seq, k);
    let rh_val = ntr64(kmer_seq, k);
    rh_val.min(fh_val)
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:468)"]
pub fn ntc64_11f7b5f3(kmer_seq: &[u8], k: u32, fh_val: &mut u64, rh_val: &mut u64) -> u64 {
    *fh_val = ntf64(kmer_seq, k);
    *rh_val = ntr64(kmer_seq, k);
    (*rh_val).min(*fh_val)
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:475)"]
pub fn ntc64_8c067bd0(
    char_out: u8,
    char_in: u8,
    k: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
) -> u64 {
    *fh_val = ntf64_5e26dc65(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_a09f6fc6(*rh_val, k, char_out, char_in);
    (*rh_val).min(*fh_val)
}

#[doc = "Original function: NTF64L (KMC/kmc_core/libs/ntHash/ntHash.hpp:482)"]
pub fn ntf64_l(rh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = rh_val ^ ms_tab(char_in, k);
    h_val ^= SEED_TAB[(char_out) as usize];
    h_val = ror1(h_val);
    h_val = swapbits3263(h_val);
    h_val
}

#[doc = "Original function: NTR64L (KMC/kmc_core/libs/ntHash/ntHash.hpp:491)"]
pub fn ntr64_l(fh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut h_val = rol1(fh_val);
    h_val = swapbits033(h_val);
    h_val ^= SEED_TAB[(char_in & CP_OFF) as usize];
    h_val ^= ms_tab(char_out & CP_OFF, k);
    h_val
}

#[doc = "Original function: NTC64L (KMC/kmc_core/libs/ntHash/ntHash.hpp:500)"]
pub fn ntc64_l(char_out: u8, char_in: u8, k: u32, fh_val: &mut u64, rh_val: &mut u64) -> u64 {
    *fh_val = ntf64_l(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_l(*rh_val, k, char_out, char_in);
    (*rh_val).min(*fh_val)
}

#[doc = "Original function: NTF64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:507)"]
pub fn ntf64_5a81c8dd(kmer_seq: &[u8], k: u32, seed: u32) -> u64 {
    let h_val = ntf64(kmer_seq, k);
    if seed == 0 {
        h_val
    } else {
        nte64(h_val, k, seed)
    }
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:516)"]
pub fn ntc64_0cf7cab2(kmer_seq: &[u8], k: u32, seed: u32) -> u64 {
    let h_val = ntc64(kmer_seq, k);
    if seed == 0 {
        h_val
    } else {
        nte64(h_val, k, seed)
    }
}

#[doc = "Original function: NTM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:525)"]
pub fn ntm64(kmer_seq: &[u8], k: u32, m: u32, h_val: &mut [u64]) {
    let b_val = ntf64(kmer_seq, k);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: NTE64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:537)"]
pub fn nte64(h_val: u64, k: u32, i: u32) -> u64 {
    let mut t_val = h_val;
    t_val = t_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
    t_val ^= t_val >> MULTI_SHIFT;
    t_val
}

#[doc = "Original function: NTM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:545)"]
pub fn ntm64_9012f426(char_out: u8, char_in: u8, k: u32, m: u32, h_val: &mut [u64]) {
    let b_val = ntf64_5e26dc65(h_val[0], k, char_out, char_in);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:557)"]
pub fn ntmc64(kmer_seq: &[u8], k: u32, m: u32, h_val: &mut [u64]) {
    let b_val = ntc64(kmer_seq, k);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:569)"]
pub fn ntmc64_aa8163b8(
    kmer_seq: &[u8],
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut [u64],
) {
    let b_val = ntc64_11f7b5f3(kmer_seq, k, fh_val, rh_val);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:581)"]
pub fn ntmc64_845f1c85(
    char_out: u8,
    char_in: u8,
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut [u64],
) {
    let b_val = ntc64_8c067bd0(char_out, char_in, k, fh_val, rh_val);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:597)"]
pub fn ntc64_4fc20c93(kmer_seq: &[u8], k: u32, h_val: &mut u64, loc_n: &mut u32) -> bool {
    const CP_OFF: u8 = 0x07;
    *h_val = 0;
    *loc_n = 0;
    let mut fh_val = 0;
    let mut rh_val = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        fh_val = rol1(fh_val);
        fh_val = swapbits033(fh_val);
        fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        rh_val = rol1(rh_val);
        rh_val = swapbits033(rh_val);
        rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    *h_val = rh_val.min(fh_val);
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:619)"]
pub fn ntmc64_e2c408f2(
    kmer_seq: &[u8],
    k: u32,
    m: u32,
    loc_n: &mut u32,
    h_val: &mut [u64],
) -> bool {
    const CP_OFF: u8 = 0x07;
    let b_val;
    let mut fh_val = 0;
    let mut rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        fh_val = rol1(fh_val);
        fh_val = swapbits033(fh_val);
        fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        rh_val = rol1(rh_val);
        rh_val = swapbits033(rh_val);
        rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    b_val = rh_val.min(fh_val);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
    true
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:646)"]
pub fn ntc64_d66ec8a1(
    kmer_seq: &[u8],
    k: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut u64,
    loc_n: &mut u32,
) -> bool {
    const CP_OFF: u8 = 0x07;
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        *fh_val = swapbits033(rol1(*fh_val)) ^ SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];
        *rh_val = swapbits033(rol1(*rh_val)) ^ SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    *h_val = (*rh_val).min(*fh_val);
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:667)"]
pub fn ntmc64_14105543(
    kmer_seq: &[u8],
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    loc_n: &mut u32,
    h_val: &mut [u64],
) -> bool {
    const CP_OFF: u8 = 0x07;
    *fh_val = 0;
    *rh_val = 0;
    let b_val;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        *fh_val = rol1(*fh_val);
        *fh_val = swapbits033(*fh_val);
        *fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        *rh_val = rol1(*rh_val);
        *rh_val = swapbits033(*rh_val);
        *rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    b_val = (*rh_val).min(*fh_val);
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:695)"]
pub fn ntmc64_b84772b9(
    kmer_seq: &[u8],
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    loc_n: &mut u32,
    h_val: &mut [u64],
    h_stn: &mut bool,
) -> bool {
    const CP_OFF: u8 = 0x07;
    *fh_val = 0;
    *rh_val = 0;
    let b_val;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        *fh_val = rol1(*fh_val);
        *fh_val = swapbits033(*fh_val);
        *fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        *rh_val = rol1(*rh_val);
        *rh_val = swapbits033(*rh_val);
        *rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    *h_stn = *rh_val < *fh_val;
    b_val = if *h_stn { *rh_val } else { *fh_val };
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:724)"]
pub fn ntmc64_e0204be9(
    char_out: u8,
    char_in: u8,
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut [u64],
    h_stn: &mut bool,
) {
    let b_val = ntc64_8c067bd0(char_out, char_in, k, fh_val, rh_val);
    *h_stn = *rh_val < *fh_val;
    h_val[0] = b_val;
    for i in 1..m as usize {
        let mut t_val = b_val.wrapping_mul((i as u64) ^ (k as u64).wrapping_mul(MULTI_SEED));
        t_val ^= t_val >> MULTI_SHIFT;
        h_val[i] = t_val;
    }
}

#[doc = "Original function: maskHash (KMC/kmc_core/libs/ntHash/ntHash.hpp:737)"]
pub fn mask_hash(
    fk_val: &mut u64,
    rk_val: &mut u64,
    seed_seq: &[u8],
    kmer_seq: &[u8],
    k: u32,
) -> u64 {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    let mut fs_val = *fk_val;
    let mut rs_val = *rk_val;
    for i in 0..k as usize {
        if seed_seq[i] != b'1' {
            fs_val ^= ms_tab(kmer_seq[i], k - 1 - i as u32);
            rs_val ^= ms_tab(kmer_seq[i] & CP_OFF, i as u32);
        }
    }
    rs_val.min(fs_val)
}

#[doc = "Original function: NTS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:750)"]
pub fn nts64(kmer_seq: &[u8], seed: &[bool], k: u32, h_val: &mut u64) -> u64 {
    *h_val = 0;
    let mut s_val = 0;
    for i in 0..k as usize {
        *h_val = swapbits033(rol1(*h_val));
        s_val = *h_val;
        *h_val ^= SEED_TAB[(kmer_seq[i]) as usize];
        if seed[i] {
            s_val = *h_val;
        }
    }
    s_val
}

#[doc = "Original function: NTS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:764)"]
pub fn nts64_9d87464f(
    kmer_seq: &[u8],
    seed: &[bool],
    char_out: u8,
    char_in: u8,
    k: u32,
    h_val: &mut u64,
) -> u64 {
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    *h_val = ntf64_5e26dc65(*h_val, k, char_out, char_in);
    let mut s_val = *h_val;
    for i in 0..k as usize {
        if !seed[i] {
            s_val ^= ms_tab(kmer_seq[i], k);
        }
    }
    s_val
}

#[doc = "Original function: NTMS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:775)"]
pub fn ntms64(
    kmer_seq: &[u8],
    seed_seq: &[Vec<u32>],
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    loc_n: &mut u32,
    h_val: &mut [u64],
    h_stn: &mut [bool],
) -> bool {
    const CP_OFF: u8 = 0x07;
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        *fh_val = rol1(*fh_val);
        *fh_val = swapbits033(*fh_val);
        *fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        *rh_val = rol1(*rh_val);
        *rh_val = swapbits033(*rh_val);
        *rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    for j in 0..m as usize {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in &seed_seq[j] {
            let idx = *i as usize;
            fs_val ^= ms_tab(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab(kmer_seq[idx] & CP_OFF, *i);
        }
        h_stn[j] = rs_val < fs_val;
        h_val[j] = if h_stn[j] { rs_val } else { fs_val };
    }
    true
}

#[doc = "Original function: NTMS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:805)"]
pub fn ntms64_899053a8(
    kmer_seq: &[u8],
    seed_seq: &[Vec<u32>],
    char_out: u8,
    char_in: u8,
    k: u32,
    m: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut [u64],
    h_stn: &mut [bool],
) {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    *fh_val = ntf64_5e26dc65(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_a09f6fc6(*rh_val, k, char_out, char_in);
    for j in 0..m as usize {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in &seed_seq[j] {
            let idx = *i as usize;
            fs_val ^= ms_tab(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab(kmer_seq[idx] & CP_OFF, *i);
        }
        h_stn[j] = rs_val < fs_val;
        h_val[j] = if h_stn[j] { rs_val } else { fs_val };
    }
}

#[doc = "Original function: NTMSM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:820)"]
pub fn ntmsm64(
    kmer_seq: &[u8],
    seed_seq: &[Vec<u32>],
    k: u32,
    m: u32,
    m2: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    loc_n: &mut u32,
    h_val: &mut [u64],
    h_stn: &mut [bool],
) -> bool {
    const CP_OFF: u8 = 0x07;
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == 0 {
            *loc_n = i as u32;
            return false;
        }
        *fh_val = rol1(*fh_val);
        *fh_val = swapbits033(*fh_val);
        *fh_val ^= SEED_TAB[(kmer_seq[k as usize - 1 - i]) as usize];

        *rh_val = rol1(*rh_val);
        *rh_val = swapbits033(*rh_val);
        *rh_val ^= SEED_TAB[(kmer_seq[i] & CP_OFF) as usize];
    }
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    for j in 0..m as usize {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in &seed_seq[j] {
            let idx = *i as usize;
            fs_val ^= ms_tab(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab(kmer_seq[idx] & CP_OFF, *i);
        }
        let offset = j * m2 as usize;
        h_stn[offset] = rs_val < fs_val;
        h_val[offset] = if h_stn[offset] { rs_val } else { fs_val };
        for j2 in 1..m2 as usize {
            h_stn[offset + j2] = h_stn[offset];
            h_val[offset + j2] = nte64(h_val[offset], k, j2 as u32);
        }
    }
    true
}

#[doc = "Original function: NTMSM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:858)"]
pub fn ntmsm64_08d25c67(
    kmer_seq: &[u8],
    seed_seq: &[Vec<u32>],
    char_out: u8,
    char_in: u8,
    k: u32,
    m: u32,
    m2: u32,
    fh_val: &mut u64,
    rh_val: &mut u64,
    h_val: &mut [u64],
    h_stn: &mut [bool],
) {
    const CP_OFF: u8 = 0x07;
    let ms_tab = |c: u8, n: u32| -> u64 {
        let mut h = SEED_TAB[c as usize];
        for _ in 0..n {
            h = rol1(h);
            h = swapbits033(h);
        }
        h
    };
    *fh_val = ntf64_5e26dc65(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_a09f6fc6(*rh_val, k, char_out, char_in);
    for j in 0..m as usize {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in &seed_seq[j] {
            let idx = *i as usize;
            fs_val ^= ms_tab(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab(kmer_seq[idx] & CP_OFF, *i);
        }
        let offset = j * m2 as usize;
        h_stn[offset] = rs_val < fs_val;
        h_val[offset] = if h_stn[offset] { rs_val } else { fs_val };
        for j2 in 1..m2 as usize {
            h_stn[offset + j2] = h_stn[offset];
            h_val[offset + j2] = nte64(h_val[offset], k, j2 as u32);
        }
    }
}

#[doc = "Original function: CpuInfoImpl (KMC/kmc_core/cpu_info.cpp:41)"]
pub fn cpu_info_impl() -> CpuInfoImplState {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let mut cpui = cpuid(0);
        let max_id = cpui[0];
        let mut data = Vec::new();
        for i in 0..=max_id {
            cpui = cpuid(i);
            data.push(cpui);
        }
        let mut state = CpuInfoImplState {
            vendor: {
                let mut vendor = [0u8; 0x20];
                vendor[0..4].copy_from_slice(&data[0][1].to_le_bytes());
                vendor[4..8].copy_from_slice(&data[0][3].to_le_bytes());
                vendor[8..12].copy_from_slice(&data[0][2].to_le_bytes());
                let nul = vendor.iter().position(|&b| b == 0).unwrap_or(vendor.len());
                String::from_utf8_lossy(&vendor[..nul]).to_string()
            },
            brand: get_brand(),
            ..CpuInfoImplState::default()
        };

        if max_id > 0 {
            let ecx = data[1][2] as u32;
            let edx = data[1][3] as u32;
            state.sse = (edx & (1 << 25)) != 0;
            state.sse2 = (edx & (1 << 26)) != 0;
            state.sse3 = (ecx & 1) != 0;
            state.sse4_1 = (ecx & (1 << 19)) != 0;
            state.sse4_2 = (ecx & (1 << 20)) != 0;
            state.avx = (ecx & (1 << 28)) != 0;
        }
        if max_id > 6 {
            let ebx = data[7][1] as u32;
            state.avx2 = (ebx & (1 << 5)) != 0;
        }
        state
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        CpuInfoImplState {
            neon: cfg!(target_arch = "aarch64"),
            ..CpuInfoImplState::default()
        }
    }
}

#[doc = "Original function: GetVendor (KMC/kmc_core/cpu_info.cpp:46)"]
pub fn get_vendor() -> String {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let cpui = cpuid(0);
        let mut bytes = Vec::with_capacity(12);
        bytes.extend_from_slice(&cpui[1].to_le_bytes());
        bytes.extend_from_slice(&cpui[3].to_le_bytes());
        bytes.extend_from_slice(&cpui[2].to_le_bytes());
        String::from_utf8_lossy(&bytes)
            .trim_end_matches('\0')
            .to_string()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        String::new()
    }
}

#[doc = "Original function: GetBrand (KMC/kmc_core/cpu_info.cpp:52)"]
pub fn get_brand() -> String {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let mut cpui = cpuid(0x8000_0000_u32 as i32);
        let max_extended = cpui[0];
        let mut brand = [0u8; 0x40];
        let mut extdata = Vec::new();
        for i in 0x8000_0000_u32 as i32..=max_extended {
            cpui = cpuid(i);
            extdata.push(cpui);
        }
        if (max_extended as u32) >= 0x8000_0004 {
            for (dst, src) in [(0, 2usize), (16, 3usize), (32, 4usize)] {
                for (offset, register) in extdata[src].iter().enumerate() {
                    let start = dst + offset * 4;
                    brand[start..start + 4].copy_from_slice(&register.to_le_bytes());
                }
            }
        }
        let nul = brand.iter().position(|&b| b == 0).unwrap_or(brand.len());
        String::from_utf8_lossy(&brand[..nul]).to_string()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        String::new()
    }
}

#[doc = "Original function: cpuid (KMC/kmc_core/cpu_info.cpp:58)"]
pub fn cpuid(function_id: i32) -> [i32; 4] {
    #[cfg(target_arch = "x86")]
    {
        let r = unsafe { core::arch::x86::__cpuid_count(function_id as u32, 0) };
        return [r.eax as i32, r.ebx as i32, r.ecx as i32, r.edx as i32];
    }
    #[cfg(target_arch = "x86_64")]
    {
        let r = core::arch::x86_64::__cpuid_count(function_id as u32, 0);
        return [r.eax as i32, r.ebx as i32, r.ecx as i32, r.edx as i32];
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        let _ = function_id;
        [0; 4]
    }
}

#[doc = "Original function: CpuInfoImpl (KMC/kmc_core/cpu_info.cpp:77)"]
pub fn cpu_info_impl_a8f6d2d6() -> CpuInfoImplState {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let mut cpui = cpuid(0);
        let max_id = cpui[0];
        let mut data = Vec::new();
        for i in 0..=max_id {
            cpui = cpuid(i);
            data.push(cpui);
        }
        let mut state = CpuInfoImplState {
            vendor: {
                let mut vendor = [0u8; 0x20];
                vendor[0..4].copy_from_slice(&data[0][1].to_le_bytes());
                vendor[4..8].copy_from_slice(&data[0][3].to_le_bytes());
                vendor[8..12].copy_from_slice(&data[0][2].to_le_bytes());
                let nul = vendor.iter().position(|&b| b == 0).unwrap_or(vendor.len());
                String::from_utf8_lossy(&vendor[..nul]).to_string()
            },
            brand: get_brand_d7f31fa6(),
            ..CpuInfoImplState::default()
        };

        if max_id > 0 {
            let ecx = data[1][2] as u32;
            let edx = data[1][3] as u32;
            state.sse = (edx & (1 << 25)) != 0;
            state.sse2 = (edx & (1 << 26)) != 0;
            state.sse3 = (ecx & 1) != 0;
            state.sse4_1 = (ecx & (1 << 19)) != 0;
            state.sse4_2 = (ecx & (1 << 20)) != 0;
            state.avx = (ecx & (1 << 28)) != 0;
        }
        if max_id > 6 {
            let ebx = data[7][1] as u32;
            state.avx2 = (ebx & (1 << 5)) != 0;
        }
        state
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        CpuInfoImplState {
            neon: cfg!(target_arch = "aarch64"),
            ..CpuInfoImplState::default()
        }
    }
}

#[doc = "Original function: GetVendor (KMC/kmc_core/cpu_info.cpp:114)"]
pub fn get_vendor_5e0caf00() -> String {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let cpui = cpuid(0);
        let mut bytes = Vec::with_capacity(12);
        bytes.extend_from_slice(&cpui[1].to_le_bytes());
        bytes.extend_from_slice(&cpui[3].to_le_bytes());
        bytes.extend_from_slice(&cpui[2].to_le_bytes());
        String::from_utf8_lossy(&bytes)
            .trim_end_matches('\0')
            .to_string()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        String::new()
    }
}

#[doc = "Original function: GetBrand (KMC/kmc_core/cpu_info.cpp:119)"]
pub fn get_brand_d7f31fa6() -> String {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        let mut cpui = cpuid(0x8000_0000_u32 as i32);
        let max_extended = cpui[0];
        let mut brand = [0u8; 0x40];
        let mut extdata = Vec::new();
        for i in 0x8000_0000_u32 as i32..=max_extended {
            cpui = cpuid(i);
            extdata.push(cpui);
        }
        if (max_extended as u32) >= 0x8000_0004 {
            for (dst, src) in [(0, 2usize), (16, 3usize), (32, 4usize)] {
                for (offset, register) in extdata[src].iter().enumerate() {
                    let start = dst + offset * 4;
                    brand[start..start + 4].copy_from_slice(&register.to_le_bytes());
                }
            }
        }
        let nul = brand.iter().position(|&b| b == 0).unwrap_or(brand.len());
        String::from_utf8_lossy(&brand[..nul]).to_string()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        String::new()
    }
}

#[doc = "Original function: CCpuInfo::GetVendor (KMC/kmc_core/cpu_info.cpp:149)"]
pub fn ccpu_info_get_vendor() -> String {
    get_vendor_5e0caf00()
}

#[doc = "Original function: CCpuInfo::GetBrand (KMC/kmc_core/cpu_info.cpp:154)"]
pub fn ccpu_info_get_brand() -> String {
    get_brand_d7f31fa6()
}

#[doc = "Original function: CCpuInfo::SSE_Enabled (KMC/kmc_core/cpu_info.cpp:160)"]
pub fn ccpu_info_sse_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().sse
}

#[doc = "Original function: CCpuInfo::SSE2_Enabled (KMC/kmc_core/cpu_info.cpp:161)"]
pub fn ccpu_info_sse2_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().sse2
}

#[doc = "Original function: CCpuInfo::SSE3_Enabled (KMC/kmc_core/cpu_info.cpp:162)"]
pub fn ccpu_info_sse3_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().sse3
}

#[doc = "Original function: CCpuInfo::SSE41_Enabled (KMC/kmc_core/cpu_info.cpp:163)"]
pub fn ccpu_info_sse41_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().sse4_1
}

#[doc = "Original function: CCpuInfo::SSE42_Enabled (KMC/kmc_core/cpu_info.cpp:164)"]
pub fn ccpu_info_sse42_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().sse4_2
}

#[doc = "Original function: CCpuInfo::AVX_Enabled (KMC/kmc_core/cpu_info.cpp:165)"]
pub fn ccpu_info_avx_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().avx
}

#[doc = "Original function: CCpuInfo::AVX2_Enabled (KMC/kmc_core/cpu_info.cpp:166)"]
pub fn ccpu_info_avx2_enabled() -> bool {
    cpu_info_impl_a8f6d2d6().avx2
}

#[doc = "Original function: CCpuInfo::NEON_Enabled (KMC/kmc_core/cpu_info.cpp:167)"]
pub fn ccpu_info_neon_enabled() -> bool {
    cfg!(target_arch = "aarch64")
}

#[doc = "Original function: CBigKmerBinWriter::CBigKmerBinWriter (KMC/kmc_core/bkb_writer.cpp:20)"]
pub fn cbig_kmer_bin_writer_cbig_kmer_bin_writer(
    working_directory: String,
) -> cbig_kmer_bin_writer {
    cbig_kmer_bin_writer {
        bin_id: -1,
        sub_bin_id: -1,
        working_directory,
        processed: false,
        pending_parts: Vec::new(),
        written_files: Vec::new(),
        completed_bins: Vec::new(),
        disk_written: 0,
        completed: false,
    }
}

#[doc = "Original function: CBigKmerBinWriter::Process (KMC/kmc_core/bkb_writer.cpp:32)"]
pub fn cbig_kmer_bin_writer_process(writer: &mut cbig_kmer_bin_writer) {
    let mut curr_bin_id = -1;
    let mut first_in_sub_bin = true;
    let mut file_size = 0u64;
    let mut file_name = String::new();
    let pending = std::mem::take(&mut writer.pending_parts);
    for (bin_id, sub_bin_id, suff_buff, lut, last_one_in_sub_bin) in pending {
        writer.bin_id = bin_id;
        writer.sub_bin_id = sub_bin_id;
        if curr_bin_id != bin_id {
            if curr_bin_id != -1 {
                writer.completed_bins.push(curr_bin_id);
            }
            curr_bin_id = bin_id;
        }
        if first_in_sub_bin {
            file_size = 0;
            file_name = cbig_kmer_bin_writer_get_name(writer);
            let _ = File::create(&file_name)
                .unwrap_or_else(|_| panic!("Error: can not open file : {file_name}"));
        }
        first_in_sub_bin = false;
        let suff_size = suff_buff.len() as u64;
        let lut_size = (lut.len() as u64).wrapping_mul(std::mem::size_of::<u64>() as u64);
        if suff_size != 0 || lut_size != 0 {
            let mut file = std::fs::OpenOptions::new()
                .append(true)
                .open(&file_name)
                .unwrap_or_else(|_| panic!("Error: can not open file : {file_name}"));
            if suff_size != 0 {
                file.write_all(&suff_buff)
                    .unwrap_or_else(|_| panic!("Error while writing to file : {file_name}"));
            }
            for value in &lut {
                file.write_all(&value.to_le_bytes())
                    .unwrap_or_else(|_| panic!("Error while writing to file : {file_name}"));
            }
        }
        file_size = file_size.wrapping_add(suff_size);
        file_size = file_size.wrapping_add(lut_size);
        writer.disk_written = writer.disk_written.wrapping_add(suff_size);
        writer.disk_written = writer.disk_written.wrapping_add(lut_size);
        if last_one_in_sub_bin {
            writer
                .written_files
                .push((bin_id, sub_bin_id, file_name.clone(), file_size));
            first_in_sub_bin = true;
        }
    }
    if curr_bin_id != -1 {
        writer.completed_bins.push(curr_bin_id);
    }
    writer.processed = true;
    writer.completed = true;
}

#[doc = "Original function: CBigKmerBinWriter::GetName (KMC/kmc_core/bkb_writer.cpp:105)"]
pub fn cbig_kmer_bin_writer_get_name(writer: &mut cbig_kmer_bin_writer) -> String {
    let mut s_tmp = writer.bin_id.to_string();
    while s_tmp.len() < 5 {
        s_tmp = format!("0{s_tmp}");
    }
    let mut s1 = writer.sub_bin_id.to_string();
    while s1.len() < 3 {
        s1 = format!("0{s1}");
    }
    if !writer.working_directory.ends_with('/') && !writer.working_directory.ends_with('\\') {
        writer.working_directory.push('/');
    }
    format!(
        "{}kmc_{}_{}_{}.bin",
        writer.working_directory, s_tmp, s1, s1
    )
}

#[doc = "Original function: CWBigKmerBinWriter::CWBigKmerBinWriter (KMC/kmc_core/bkb_writer.cpp:127)"]
pub fn cwbig_kmer_bin_writer_cwbig_kmer_bin_writer(
    writer: cbig_kmer_bin_writer,
) -> cwbig_kmer_bin_writer {
    cwbig_kmer_bin_writer { bkb_writer: writer }
}

#[doc = "Original function: CWBigKmerBinWriter::operator() (KMC/kmc_core/bkb_writer.cpp:134)"]
pub fn cwbig_kmer_bin_writer_operator(writer: &mut cwbig_kmer_bin_writer) {
    cbig_kmer_bin_writer_process(&mut writer.bkb_writer);
}

#[doc = "Original function: CStopWatch::LIToSecs (KMC/kmc_core/timer.cpp:21)"]
pub fn cstop_watch_lito_secs(ticks: f64, frequency: f64) -> f64 {
    ticks / frequency
}

#[doc = "Original function: CStopWatch::CStopWatch (KMC/kmc_core/timer.cpp:25)"]
pub fn cstop_watch_cstop_watch() -> cstop_watch {
    cstop_watch::default()
}

#[doc = "Original function: CStopWatch::startTimer (KMC/kmc_core/timer.cpp:31)"]
pub fn cstop_watch_start_timer(timer: &mut cstop_watch) {
    timer.start = Some(Instant::now());
}

#[doc = "Original function: CStopWatch::stopTimer (KMC/kmc_core/timer.cpp:35)"]
pub fn cstop_watch_stop_timer(timer: &mut cstop_watch) {
    timer.stop = Some(Instant::now());
}

#[doc = "Original function: CStopWatch::getElapsedTime (KMC/kmc_core/timer.cpp:40)"]
pub fn cstop_watch_get_elapsed_time(timer: &cstop_watch) -> f64 {
    match (timer.start, timer.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CThreadWatch::LIToSecs (KMC/kmc_core/timer.cpp:50)"]
pub fn cthread_watch_lito_secs(ticks: f64, frequency: f64) -> f64 {
    ticks / frequency
}

#[doc = "Original function: CThreadWatch::CThreadWatch (KMC/kmc_core/timer.cpp:56)"]
pub fn cthread_watch_cthread_watch() -> cthread_watch {
    cthread_watch::default()
}

#[doc = "Original function: CThreadWatch::startTimer (KMC/kmc_core/timer.cpp:67)"]
pub fn cthread_watch_start_timer(timer: &mut cthread_watch) {
    timer.start = Some(Instant::now());
}

#[doc = "Original function: CThreadWatch::stopTimer (KMC/kmc_core/timer.cpp:79)"]
pub fn cthread_watch_stop_timer(timer: &mut cthread_watch) {
    timer.stop = Some(Instant::now());
}

#[doc = "Original function: CThreadWatch::getElapsedTime (KMC/kmc_core/timer.cpp:91)"]
pub fn cthread_watch_get_elapsed_time(timer: &cthread_watch) -> f64 {
    match (timer.start, timer.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CStopWatch::CStopWatch (KMC/kmc_core/timer.cpp:108)"]
pub fn cstop_watch_cstop_watch_c738208b() -> cstop_watch_879b12ae {
    cstop_watch_879b12ae {
        start: None,
        stop: None,
    }
}

#[doc = "Original function: CStopWatch::startTimer (KMC/kmc_core/timer.cpp:111)"]
pub fn cstop_watch_start_timer_10c706a4(timer: &mut cstop_watch_879b12ae) {
    timer.start = Some(Instant::now());
}

#[doc = "Original function: CStopWatch::stopTimer (KMC/kmc_core/timer.cpp:115)"]
pub fn cstop_watch_stop_timer_b2a41530(timer: &mut cstop_watch_879b12ae) {
    timer.stop = Some(Instant::now());
}

#[doc = "Original function: CStopWatch::getElapsedTime (KMC/kmc_core/timer.cpp:119)"]
pub fn cstop_watch_get_elapsed_time_c63b2d13(timer: &cstop_watch_879b12ae) -> f64 {
    match (timer.start, timer.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CThreadWatch::CThreadWatch (KMC/kmc_core/timer.cpp:133)"]
pub fn cthread_watch_cthread_watch_b8058dde() -> cthread_watch_b3b5edf4 {
    cthread_watch_b3b5edf4::default()
}

#[doc = "Original function: CThreadWatch::startTimer (KMC/kmc_core/timer.cpp:138)"]
pub fn cthread_watch_start_timer_0f3fcf2e(timer: &mut cthread_watch_b3b5edf4) {
    timer.start = Some(Instant::now());
}

#[doc = "Original function: CThreadWatch::stopTimer (KMC/kmc_core/timer.cpp:147)"]
pub fn cthread_watch_stop_timer_4a44f4dd(timer: &mut cthread_watch_b3b5edf4) {
    timer.stop = Some(Instant::now());
}

#[doc = "Original function: CThreadWatch::getElapsedTime (KMC/kmc_core/timer.cpp:156)"]
pub fn cthread_watch_get_elapsed_time_5163aa85(timer: &cthread_watch_b3b5edf4) -> f64 {
    match (timer.start, timer.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CKmerBinStorer::CKmerBinStorer (KMC/kmc_core/kb_storer.cpp:24)"]
pub fn ckmer_bin_storer_ckmer_bin_storer(
    working_directory: String,
    n_bins: usize,
    max_mem_buffer: u64,
    max_mem_single_package: u64,
) -> ckmer_bin_storer {
    ckmer_bin_storer {
        working_directory,
        n_bins,
        max_mem_buffer,
        max_mem_single_package,
        buf_sizes: vec![0; n_bins],
        buffer: vec![Vec::new(); n_bins],
        tmp_files_owner: std::sync::Arc::new(std::sync::Mutex::new(
            ctmp_files_owner_ctmp_files_owner(n_bins as u32, false),
        )),
        epd: cexpander_pack_desc_cexpander_pack_desc(n_bins as u32),
        ..ckmer_bin_storer::default()
    }
}

#[doc = "Original function: CKmerBinStorer::~CKmerBinStorer (KMC/kmc_core/kb_storer.cpp:53)"]
pub fn ckmer_bin_storer_destructor_ckmer_bin_storer(storer: &mut ckmer_bin_storer) {
    ckmer_bin_storer_release(storer);
}

#[doc = "Original function: CKmerBinStorer::Release (KMC/kmc_core/kb_storer.cpp:60)"]
pub fn ckmer_bin_storer_release(storer: &mut ckmer_bin_storer) {
    storer.buffer.clear();
    storer.buf_sizes.clear();
    storer.buffer_size_bytes = 0;
    storer.max_buf_size = 0;
    storer.max_buf_size_id = 0;
}

pub fn ckmer_bin_storer_release_buffer(storer: &mut ckmer_bin_storer) {
    ckmer_bin_storer_try_release_buffer(storer).unwrap_or_else(|error| panic!("{error}"));
}

#[doc = "Original function: CKmerBinStorer::ReleaseBuffer (KMC/kmc_core/kb_storer.cpp:69)"]
fn ckmer_bin_storer_try_release_buffer(storer: &mut ckmer_bin_storer) -> Result<(), String> {
    for id in 0..storer.n_bins {
        if storer.buffer.get(id).is_some_and(|parts| !parts.is_empty()) {
            ckmer_bin_storer_try_put_bin_to_tmp_file(storer, id)?;
        }
    }
    storer.buffer.clear();
    Ok(())
}

#[doc = "Original function: CKmerBinStorer::GetName (KMC/kmc_core/kb_storer.cpp:80)"]
pub fn ckmer_bin_storer_get_name(storer: &mut ckmer_bin_storer, n: i32) -> String {
    let mut s_tmp = n.to_string();
    while s_tmp.len() < 5 {
        s_tmp = format!("0{s_tmp}");
    }
    if !storer.working_directory.ends_with('/') && !storer.working_directory.ends_with('\\') {
        storer.working_directory.push('/');
    }
    format!("{}kmc_{}.bin", storer.working_directory, s_tmp)
}

pub fn ckmer_bin_storer_check_buffer(storer: &mut ckmer_bin_storer) {
    ckmer_bin_storer_try_check_buffer(storer).unwrap_or_else(|error| panic!("{error}"));
}

#[doc = "Original function: CKmerBinStorer::CheckBuffer (KMC/kmc_core/kb_storer.cpp:93)"]
fn ckmer_bin_storer_try_check_buffer(storer: &mut ckmer_bin_storer) -> Result<(), String> {
    if let Some(id) = ckmer_bin_storer_bin_to_flush(storer) {
        ckmer_bin_storer_try_put_bin_to_tmp_file(storer, id)?;
        storer.buf_sizes[id] = 0;
        ckmer_bin_storer_find_largest_bin(storer);
    }
    Ok(())
}

fn ckmer_bin_storer_bin_to_flush(storer: &ckmer_bin_storer) -> Option<usize> {
    (storer.buffer_size_bytes >= storer.max_mem_buffer
        || storer.max_buf_size >= storer.max_mem_single_package)
        .then_some(storer.max_buf_size_id as usize)
}

fn ckmer_bin_storer_find_largest_bin(storer: &mut ckmer_bin_storer) {
    storer.max_buf_size = 0;
    storer.max_buf_size_id = 0;
    for (i, size) in storer.buf_sizes.iter().enumerate() {
        if *size > storer.max_buf_size {
            storer.max_buf_size = *size;
            storer.max_buf_size_id = i as u32;
        }
    }
}

fn ckmer_bin_storer_buffer_part(
    storer: &mut ckmer_bin_storer,
    idx: usize,
    part: Vec<u8>,
    bytes: u64,
) {
    storer.buffer[idx].push(part);
    let size = &mut storer.buf_sizes[idx];
    *size = size.wrapping_add(bytes);
    if *size > storer.max_buf_size {
        storer.max_buf_size = *size;
        storer.max_buf_size_id = idx as u32;
    }
    storer.buffer_size_bytes = storer.buffer_size_bytes.wrapping_add(bytes);
}

fn ckmer_bin_storer_write_parts(file: &mut impl Write, parts: &[Vec<u8>]) -> std::io::Result<()> {
    use std::io::{ErrorKind, IoSlice};

    const VECTORS_PER_WRITE: usize = 64;
    let mut vectors = [IoSlice::new(&[]); VECTORS_PER_WRITE];
    for batch in parts.chunks(VECTORS_PER_WRITE) {
        let mut count = 0;
        for part in batch.iter().filter(|part| !part.is_empty()) {
            vectors[count] = IoSlice::new(part);
            count += 1;
        }
        let mut remaining = &mut vectors[..count];
        while !remaining.is_empty() {
            match file.write_vectored(remaining) {
                Ok(0) => return Err(ErrorKind::WriteZero.into()),
                Ok(written) => IoSlice::advance_slices(&mut remaining, written),
                Err(error) if error.kind() == ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
    }
    Ok(())
}

fn cmem_disk_file_write_parts(file: &mut cmem_disk_file, parts: &[Vec<u8>]) -> Result<(), String> {
    if file.memory_mode {
        if file.container.is_empty() {
            file.container.push(Vec::new());
        }
        for part in parts {
            file.container[0].extend_from_slice(part);
        }
        return Ok(());
    }
    let write = |mut handle: &File| {
        ckmer_bin_storer_write_parts(&mut handle, parts)
            .map_err(|error| format!("{}: {error}", file.name))
    };
    if let Some(handle) = &file.file {
        write(handle)
    } else {
        // Bins beyond the process's descriptor limit keep their name and
        // open in append mode for each write.
        let handle = File::options()
            .append(true)
            .open(&file.name)
            .map_err(|error| format!("{}: {error}", file.name))?;
        write(&handle)
    }
}

pub fn ckmer_bin_storer_put_bin_to_tmp_file(storer: &mut ckmer_bin_storer, n: u32) {
    ckmer_bin_storer_try_put_bin_to_tmp_file(storer, n as usize)
        .unwrap_or_else(|error| panic!("{error}"));
}

#[doc = "Original function: CKmerBinStorer::PutBinToTmpFile (KMC/kmc_core/kb_storer.cpp:119)"]
fn ckmer_bin_storer_try_put_bin_to_tmp_file(
    storer: &mut ckmer_bin_storer,
    id: usize,
) -> Result<(), String> {
    let size = storer.buf_sizes.get(id).copied().unwrap_or(0);
    if size != 0 {
        let mut files = storer.tmp_files_owner.lock().unwrap();
        let file = ctmp_files_owner_get(&mut files, id as u32)
            .ok_or_else(|| format!("Missing temporary file for bin {id}"))?;
        let parts = &storer.buffer[id];
        cmem_disk_file_write_parts(file, parts)?;
        storer.total_size = storer
            .total_size
            .wrapping_add(parts.iter().map(|part| part.len() as u64).sum());
        storer.buffer_size_bytes = storer.buffer_size_bytes.wrapping_sub(size);
    }
    if let Some(parts) = storer.buffer.get_mut(id) {
        if let Some(pool) = &storer.pmm_bins {
            for part in parts.drain(..) {
                pool.recycle(part);
            }
        } else {
            parts.clear();
        }
    }
    Ok(())
}

pub fn ckmer_bin_storer_open_files(storer: &mut ckmer_bin_storer) -> bool {
    ckmer_bin_storer_try_open_files(storer).is_ok()
}

#[doc = "Original function: CKmerBinStorer::OpenFiles (KMC/kmc_core/kb_storer.cpp:154)"]
fn ckmer_bin_storer_try_open_files(storer: &mut ckmer_bin_storer) -> Result<(), String> {
    storer.buf_sizes = vec![0; storer.n_bins];
    storer.buffer = vec![Vec::new(); storer.n_bins];
    storer.opened_files.clear();
    let owner = std::sync::Arc::clone(&storer.tmp_files_owner);
    let mut files = owner.lock().unwrap();
    ctmp_files_owner_create_instances(&mut files);
    let mut keep_open = true;
    for id in 0..storer.n_bins {
        let name = ckmer_bin_storer_get_name(storer, id as i32);
        let file = ctmp_files_owner_get(&mut files, id as u32).unwrap();
        if let Err(error) = cmem_disk_file_open(file, &name) {
            if !keep_open || id == 0 {
                return Err(error);
            }
            keep_open = false;
            for file in files.files[..id].iter_mut().flatten() {
                cmem_disk_file_close(file);
            }
            let file = ctmp_files_owner_get(&mut files, id as u32).unwrap();
            cmem_disk_file_open(file, &name)?;
        }
        if !keep_open {
            let file = ctmp_files_owner_get(&mut files, id as u32).unwrap();
            cmem_disk_file_close(file);
        }
        storer.opened_files.push(name.clone());
        if let Some(desc) = &storer.bd {
            cbin_desc_insert(&mut desc.lock().unwrap(), id as i32, true, name);
        }
    }
    Ok(())
}

pub fn ckmer_bin_storer_process_queue(storer: &mut ckmer_bin_storer) {
    let queued = std::mem::take(&mut storer.input_queue);
    let parts = queued.into_iter().map(|(id, data)| {
        let size = data.len() as u32;
        (id as i32, data, size, size, Vec::new())
    });
    ckmer_bin_storer_process_queue_from_parts(storer, parts)
        .unwrap_or_else(|error| panic!("{error}"));
}

#[doc = "Original function: CKmerBinStorer::ProcessQueue (KMC/kmc_core/kb_storer.cpp:178)"]
fn ckmer_bin_storer_process_queue_from_parts(
    storer: &mut ckmer_bin_storer,
    parts: impl IntoIterator<Item = cbin_part_queue_entry>,
) -> Result<(), String> {
    for (bin_id, mut part, true_size, alloc_size, mut expander_parts) in parts {
        if bin_id as usize >= storer.n_bins {
            continue;
        }
        cexpander_pack_desc_push(&mut storer.epd, bin_id as u32, &mut expander_parts);
        part.truncate(true_size as usize);
        ckmer_bin_storer_buffer_part(storer, bin_id as usize, part, u64::from(alloc_size));
        ckmer_bin_storer_try_check_buffer(storer)?;
    }
    ckmer_bin_storer_try_release_buffer(storer)?;
    storer.completed = true;
    Ok(())
}

pub fn cwkmer_bin_storer_cwkmer_bin_storer(mut storer: ckmer_bin_storer) -> cwkmer_bin_storer {
    ckmer_bin_storer_open_files(&mut storer);
    cwkmer_bin_storer { kbs: storer }
}

#[doc = "Original function: CWKmerBinStorer::CWKmerBinStorer (KMC/kmc_core/kb_storer.cpp:222)"]
fn cwkmer_bin_storer_try_construct(
    mut storer: ckmer_bin_storer,
) -> Result<cwkmer_bin_storer, String> {
    ckmer_bin_storer_try_open_files(&mut storer)?;
    Ok(cwkmer_bin_storer { kbs: storer })
}

pub fn cwkmer_bin_storer_operator(storer: &mut cwkmer_bin_storer) {
    ckmer_bin_storer_process_queue(&mut storer.kbs);
}

#[doc = "Original function: CWKmerBinStorer::operator() (KMC/kmc_core/kb_storer.cpp:230)"]
fn cwkmer_bin_storer_operator_from_queue(
    storer: &mut cwkmer_bin_storer,
    parts: impl IntoIterator<Item = cbin_part_queue_entry>,
) -> Result<(), String> {
    ckmer_bin_storer_process_queue_from_parts(&mut storer.kbs, parts)
}

#[doc = "Original function: CApplication (KMC/kmc_core/kmc_runner.cpp:34)"]
pub fn capplication_a2f83d74(p_k: u32, size: u32) -> capplication_core {
    let is_selected = p_k <= size * 32 && p_k > (size - 1) * 32;
    capplication_core {
        app_1: if size > 1 {
            Some(Box::new(capplication_a2f83d74(p_k, size - 1)))
        } else {
            None
        },
        kmc: if is_selected {
            Some(ckmc::default())
        } else {
            None
        },
        p_k,
        is_selected,
    }
}

#[doc = "Original function: ProcessStage1 (KMC/kmc_core/kmc_runner.cpp:46)"]
pub fn process_stage1(
    app: &mut capplication_core,
    stage1_params: &stage1_params,
) -> Result<stage1_results, String> {
    if app.is_selected {
        let kmc = app
            .kmc
            .as_mut()
            .ok_or_else(|| "Running stage 1 failed".to_string())?;
        ckmc_process_stage1(kmc, stage1_params)
    } else if let Some(child) = app.app_1.as_deref_mut() {
        process_stage1(child, stage1_params)
    } else {
        Err("Running stage 1 failed".to_string())
    }
}

#[doc = "Original function: ProcessStage2 (KMC/kmc_core/kmc_runner.cpp:57)"]
pub fn process_stage2(
    app: &capplication_core,
    stage2_params: &stage2_params,
) -> Result<stage2_results, String> {
    if app.is_selected {
        let kmc = app
            .kmc
            .as_ref()
            .ok_or_else(|| "Running stage 2 failed".to_string())?;
        ckmc_process_stage2(kmc, stage2_params)
    } else if let Some(child) = app.app_1.as_deref() {
        process_stage2(child, stage2_params)
    } else {
        Err("Running stage 2 failed".to_string())
    }
}

#[doc = "Original function: CApplication (KMC/kmc_core/kmc_runner.cpp:78)"]
pub fn capplication_d03bb1aa(p_k: u32) -> capplication_core {
    let is_selected = p_k <= 32;
    capplication_core {
        app_1: None,
        kmc: if is_selected {
            Some(ckmc::default())
        } else {
            None
        },
        p_k,
        is_selected,
    }
}

#[doc = "Original function: ProcessStage1 (KMC/kmc_core/kmc_runner.cpp:87)"]
pub fn process_stage1_fdccd021(
    app: &mut capplication_core,
    stage1_params: &stage1_params,
) -> Result<stage1_results, String> {
    if app.is_selected {
        let kmc = app
            .kmc
            .as_mut()
            .ok_or_else(|| "Running stage 1 failed".to_string())?;
        ckmc_process_stage1(kmc, stage1_params)
    } else {
        Err("Running stage 1 failed".to_string())
    }
}

#[doc = "Original function: ProcessStage2 (KMC/kmc_core/kmc_runner.cpp:98)"]
pub fn process_stage2_d6a97e92(
    app: &capplication_core,
    stage2_params: &stage2_params,
) -> Result<stage2_results, String> {
    if app.is_selected {
        let kmc = app
            .kmc
            .as_ref()
            .ok_or_else(|| "Running stage 2 failed".to_string())?;
        ckmc_process_stage2(kmc, stage2_params)
    } else {
        Err("Running stage 2 failed".to_string())
    }
}

#[doc = "Original function: CerrPercentProgressObserver::SetLabel (KMC/kmc_core/kmc_runner.cpp:110)"]
pub fn cerr_percent_progress_observer_set_label(
    observer: &mut cerr_percent_progress_observer,
    label: String,
) {
    observer.label = label;
}

#[doc = "Original function: CerrPercentProgressObserver::ProgressChanged (KMC/kmc_core/kmc_runner.cpp:114)"]
pub fn cerr_percent_progress_observer_progress_changed(
    observer: &cerr_percent_progress_observer,
    new_value: i32,
) -> String {
    let mut out = format!("\r{}{}%", observer.label, new_value);
    if new_value == 100 {
        out.push('\n');
    }
    out
}

#[doc = "Original function: NullPercentProgressObserver::SetLabel (KMC/kmc_core/kmc_runner.cpp:122)"]
pub fn null_percent_progress_observer_set_label(
    _observer: &mut null_percent_progress_observer,
    _label: String,
) {
}

#[doc = "Original function: NullPercentProgressObserver::ProgressChanged (KMC/kmc_core/kmc_runner.cpp:127)"]
pub fn null_percent_progress_observer_progress_changed(
    _observer: &null_percent_progress_observer,
    _new_value: i32,
) {
}

#[doc = "Original function: CerrProgressObserver::Start (KMC/kmc_core/kmc_runner.cpp:132)"]
pub fn cerr_progress_observer_start(_observer: &mut cerr_progress_observer, _name: &str) {}

#[doc = "Original function: CerrProgressObserver::Step (KMC/kmc_core/kmc_runner.cpp:137)"]
pub fn cerr_progress_observer_step(_observer: &cerr_progress_observer) -> &'static str {
    "*"
}

#[doc = "Original function: CerrProgressObserver::End (KMC/kmc_core/kmc_runner.cpp:142)"]
pub fn cerr_progress_observer_end(_observer: &cerr_progress_observer) -> &'static str {
    "\n"
}

#[doc = "Original function: NullProgressObserver::Start (KMC/kmc_core/kmc_runner.cpp:147)"]
pub fn null_progress_observer_start(_observer: &mut null_progress_observer, _name: &str) {}

#[doc = "Original function: NullProgressObserver::Step (KMC/kmc_core/kmc_runner.cpp:152)"]
pub fn null_progress_observer_step(_observer: &null_progress_observer) {}

#[doc = "Original function: NullProgressObserver::End (KMC/kmc_core/kmc_runner.cpp:157)"]
pub fn null_progress_observer_end(_observer: &null_progress_observer) {}

#[doc = "Original function: NullLogger::Log (KMC/kmc_core/kmc_runner.cpp:164)"]
pub fn null_logger_log(_logger: &null_logger, _msg: &str) {}

#[doc = "Original function: CerrVerboseLogger::Log (KMC/kmc_core/kmc_runner.cpp:169)"]
pub fn cerr_verbose_logger_log(_logger: &cerr_verbose_logger, msg: &str) -> String {
    msg.to_string()
}

#[doc = "Original function: CerrWarningLogger::Log (KMC/kmc_core/kmc_runner.cpp:174)"]
pub fn cerr_warning_logger_log(_logger: &cerr_warning_logger, msg: &str) -> String {
    format!("Warning: {msg}\n")
}

#[doc = "Original function: Stage1Params::SetInputFiles (KMC/kmc_core/kmc_runner.cpp:179)"]
pub fn stage1_params_set_input_files(params: &mut stage1_params, input_files: Vec<String>) {
    params.input_files = input_files;
}

#[doc = "Original function: Stage1Params::SetTmpPath (KMC/kmc_core/kmc_runner.cpp:184)"]
pub fn stage1_params_set_tmp_path(params: &mut stage1_params, tmp_path: String) {
    params.tmp_path = tmp_path;
}

#[doc = "Original function: Stage1Params::SetKmerLen (KMC/kmc_core/kmc_runner.cpp:189)"]
pub fn stage1_params_set_kmer_len(params: &mut stage1_params, kmer_len: u32) -> Result<(), String> {
    if !(MIN_K..=MAX_K).contains(&kmer_len) {
        return Err(format!(
            "Wrong parameter: k must be from range <{MIN_K},{MAX_K}>"
        ));
    }
    params.kmer_len = kmer_len;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetNThreads (KMC/kmc_core/kmc_runner.cpp:200)"]
pub fn stage1_params_set_nthreads(params: &mut stage1_params, n_threads: u32) {
    params.n_threads = n_threads;
}

#[doc = "Original function: Stage1Params::SetMaxRamGB (KMC/kmc_core/kmc_runner.cpp:205)"]
pub fn stage1_params_set_max_ram_gb(
    params: &mut stage1_params,
    max_ram_gb: u32,
) -> Result<(), String> {
    if max_ram_gb < MIN_MEM {
        return Err(format!(
            "Wrong parameret: min memory must be at least {MIN_MEM}GB"
        ));
    }
    params.max_ram_gb = max_ram_gb;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetSignatureLen (KMC/kmc_core/kmc_runner.cpp:216)"]
pub fn stage1_params_set_signature_len(
    params: &mut stage1_params,
    signature_len: u32,
) -> Result<(), String> {
    if !(MIN_SL..=MAX_SL).contains(&signature_len) {
        return Err(format!(
            "Wrong parameter: p must be from range <{MIN_SL},{MAX_SL}>"
        ));
    }
    params.signature_len = signature_len;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetHomopolymerCompressed (KMC/kmc_core/kmc_runner.cpp:228)"]
pub fn stage1_params_set_homopolymer_compressed(
    params: &mut stage1_params,
    homopolymer_compressed: bool,
) {
    params.homopolymer_compressed = homopolymer_compressed;
}

#[doc = "Original function: Stage1Params::SetInputFileType (KMC/kmc_core/kmc_runner.cpp:233)"]
pub fn stage1_params_set_input_file_type(
    params: &mut stage1_params,
    input_file_type: InputFileType,
) {
    params.input_file_type = input_file_type;
}

#[doc = "Original function: Stage1Params::SetCanonicalKmers (KMC/kmc_core/kmc_runner.cpp:238)"]
pub fn stage1_params_set_canonical_kmers(params: &mut stage1_params, canonical_kmers: bool) {
    params.canonical_kmers = canonical_kmers;
}

#[doc = "Original function: Stage1Params::SetRamOnlyMode (KMC/kmc_core/kmc_runner.cpp:243)"]
pub fn stage1_params_set_ram_only_mode(params: &mut stage1_params, ram_only_mode: bool) {
    params.ram_only_mode = ram_only_mode;
}

#[doc = "Original function: Stage1Params::SetNBins (KMC/kmc_core/kmc_runner.cpp:248)"]
pub fn stage1_params_set_nbins(params: &mut stage1_params, n_bins: u32) -> Result<(), String> {
    if !(MIN_N_BINS..=MAX_N_BINS).contains(&n_bins) {
        return Err(format!(
            "Wrong parameter: number of bins must be in range <{MIN_N_BINS},{MAX_N_BINS}>"
        ));
    }
    params.n_bins = n_bins;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetNReaders (KMC/kmc_core/kmc_runner.cpp:259)"]
pub fn stage1_params_set_nreaders(
    params: &mut stage1_params,
    n_readers: u32,
) -> Result<(), String> {
    if !(MIN_SF..=MAX_SF).contains(&n_readers) {
        return Err(format!(
            "Wrong parameter: number of reading thread must be from range <{MIN_SF},{MAX_SF}>"
        ));
    }
    params.n_readers = n_readers;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetNSplitters (KMC/kmc_core/kmc_runner.cpp:270)"]
pub fn stage1_params_set_nsplitters(
    params: &mut stage1_params,
    n_splitters: u32,
) -> Result<(), String> {
    if !(MIN_SP..=MAX_SP).contains(&n_splitters) {
        return Err(format!(
            "Wrong parameter: number of splitting threads must be in range <{MIN_SP},{MAX_SP}>"
        ));
    }
    params.n_splitters = n_splitters;
    Ok(())
}

#[doc = "Original function: Stage1Params::SetVerboseLogger (KMC/kmc_core/kmc_runner.cpp:281)"]
pub fn stage1_params_set_verbose_logger(params: &mut stage1_params) {
    params.verbose_logger_set = true;
}

#[doc = "Original function: Stage1Params::SetPercentProgressObserver (KMC/kmc_core/kmc_runner.cpp:286)"]
pub fn stage1_params_set_percent_progress_observer(params: &mut stage1_params) {
    params.percent_progress_observer_set = true;
}

#[doc = "Original function: Stage1Params::SetWarningsLogger (KMC/kmc_core/kmc_runner.cpp:291)"]
pub fn stage1_params_set_warnings_logger(params: &mut stage1_params) {
    params.warnings_logger_set = true;
}

#[doc = "Original function: Stage1Params::SetEstimateHistogramCfg (KMC/kmc_core/kmc_runner.cpp:296)"]
pub fn stage1_params_set_estimate_histogram_cfg(
    params: &mut stage1_params,
    estimate_histogram_cfg: EstimateHistogramCfg,
) {
    params.estimate_histogram_cfg = estimate_histogram_cfg;
}

#[doc = "Original function: Stage1Params::SetProgressObserver (KMC/kmc_core/kmc_runner.cpp:301)"]
pub fn stage1_params_set_progress_observer(params: &mut stage1_params) {
    params.progress_observer_set = true;
}

#[doc = "Original function: Stage1Params::SetDevelopVerbose (KMC/kmc_core/kmc_runner.cpp:307)"]
pub fn stage1_params_set_develop_verbose(params: &mut stage1_params, develop_verbose: bool) {
    params.develop_verbose = develop_verbose;
}

#[doc = "Original function: Stage2Params::SetMaxRamGB (KMC/kmc_core/kmc_runner.cpp:313)"]
pub fn stage2_params_set_max_ram_gb(
    params: &mut stage2_params,
    max_ram_gb: u32,
) -> Result<(), String> {
    if max_ram_gb < MIN_MEM {
        return Err(format!(
            "Wrong parameret: min memory must be at least {MIN_MEM}GB\n"
        ));
    }
    params.max_ram_gb = max_ram_gb;
    Ok(())
}

#[doc = "Original function: Stage2Params::SetNThreads (KMC/kmc_core/kmc_runner.cpp:324)"]
pub fn stage2_params_set_nthreads(
    params: &mut stage2_params,
    n_threads: u32,
) -> Result<(), String> {
    if !(MIN_SR..=MAX_SR).contains(&n_threads) {
        return Err(format!(
            "Wrong parameter: number of threads for 2nd stage must be in range <{MIN_SR},{MAX_SR}>"
        ));
    }
    params.n_threads = n_threads;
    Ok(())
}

#[doc = "Original function: Stage2Params::SetStrictMemoryMode (KMC/kmc_core/kmc_runner.cpp:335)"]
pub fn stage2_params_set_strict_memory_mode(params: &mut stage2_params, strict_memory_mode: bool) {
    params.strict_memory_mode = strict_memory_mode;
}

#[doc = "Original function: Stage2Params::SetCutoffMin (KMC/kmc_core/kmc_runner.cpp:340)"]
pub fn stage2_params_set_cutoff_min(params: &mut stage2_params, cutoff_min: u64) {
    params.cutoff_min = cutoff_min;
}

#[doc = "Original function: Stage2Params::SetCounterMax (KMC/kmc_core/kmc_runner.cpp:345)"]
pub fn stage2_params_set_counter_max(params: &mut stage2_params, counter_max: u64) {
    params.counter_max = counter_max;
}

#[doc = "Original function: Stage2Params::SetCutoffMax (KMC/kmc_core/kmc_runner.cpp:350)"]
pub fn stage2_params_set_cutoff_max(params: &mut stage2_params, cutoff_max: u64) {
    params.cutoff_max = cutoff_max;
}

#[doc = "Original function: Stage2Params::SetOutputFileName (KMC/kmc_core/kmc_runner.cpp:355)"]
pub fn stage2_params_set_output_file_name(params: &mut stage2_params, output_file_name: String) {
    params.output_file_name = output_file_name;
}

#[doc = "Original function: Stage2Params::SetOutputFileType (KMC/kmc_core/kmc_runner.cpp:360)"]
pub fn stage2_params_set_output_file_type(
    params: &mut stage2_params,
    output_file_type: OutputFileType,
) {
    params.output_file_type = output_file_type;
}

#[doc = "Original function: Stage2Params::SetWithoutOutput (KMC/kmc_core/kmc_runner.cpp:365)"]
pub fn stage2_params_set_without_output(params: &mut stage2_params, without_output: bool) {
    params.without_output = without_output;
}

#[doc = "Original function: Stage2Params::SetStrictMemoryNSortingThreadsPerSorters (KMC/kmc_core/kmc_runner.cpp:370)"]
pub fn stage2_params_set_strict_memory_nsorting_threads_per_sorters(
    params: &mut stage2_params,
    strict_memory_nsorting_threads_per_sorters: u32,
) -> Result<(), String> {
    if !(MIN_SMSO..=MAX_SMSO).contains(&strict_memory_nsorting_threads_per_sorters) {
        return Err(format!(
            "Wrong parameter: number of sorting threads per sorter in strict memory mode must be in range <{MIN_SMSO},{MAX_SMSO}>"
        ));
    }
    params.strict_memory_nsorting_threads_per_sorters = strict_memory_nsorting_threads_per_sorters;
    Ok(())
}

#[doc = "Original function: Stage2Params::SetStrictMemoryNUncompactors (KMC/kmc_core/kmc_runner.cpp:382)"]
pub fn stage2_params_set_strict_memory_nuncompactors(
    params: &mut stage2_params,
    strict_memory_nuncompactors: u32,
) -> Result<(), String> {
    if !(MIN_SMUN..=MAX_SMUN).contains(&strict_memory_nuncompactors) {
        return Err(format!(
            "Wrong parameter: number of uncompactor threads in strict memory mode must be in range <{MIN_SMUN},{MAX_SMUN}>"
        ));
    }
    params.strict_memory_nuncompactors = strict_memory_nuncompactors;
    Ok(())
}

#[doc = "Original function: Stage2Params::SetStrictMemoryNMergers (KMC/kmc_core/kmc_runner.cpp:393)"]
pub fn stage2_params_set_strict_memory_nmergers(
    params: &mut stage2_params,
    strict_memory_nmergers: u32,
) -> Result<(), String> {
    if !(MIN_SMME..=MAX_SMME).contains(&strict_memory_nmergers) {
        return Err(format!(
            "Wrong parameter: number of merger threads in strict memory mode must be in range <{MIN_SMME},{MAX_SMME}>"
        ));
    }
    params.strict_memory_nmergers = strict_memory_nmergers;
    Ok(())
}

#[doc = "Original function: RunStage1 (KMC/kmc_core/kmc_runner.cpp:410)"]
pub fn run_stage1(
    runner_impl: &mut runner_impl,
    stage1_params: &stage1_params,
) -> Result<stage1_results, String> {
    runner_impl.stage1_was_called = false;
    runner_impl.selected_kmer_len = None;
    runner_impl.last_stage1_results = stage1_results::default();
    runner_impl.app = None;
    if !(MIN_K..=MAX_K).contains(&stage1_params.kmer_len) {
        return Err("Running stage 1 failed".to_string());
    }
    let mut app = capplication_a2f83d74(stage1_params.kmer_len, KMER_WORDS);
    let results = process_stage1(&mut app, stage1_params)?;
    runner_impl.app = Some(app);
    runner_impl.stage1_was_called = true;
    runner_impl.selected_kmer_len = Some(stage1_params.kmer_len);
    runner_impl.last_stage1_results = results.clone();
    Ok(results)
}

#[doc = "Original function: CKMC<SIZE>::SetThreads1Stage (KMC/kmc_core/kmc.h:234)"]
pub fn ckmc_set_threads_1_stage(params: &stage1_params) -> Result<(u32, u32), String> {
    let cores = params.n_threads.min(params.max_ram_gb.saturating_mul(64));
    let (readers, splitters) = if params.n_readers != 0 && params.n_splitters != 0 {
        (
            params.n_readers.clamp(1, 32),
            params.n_splitters.clamp(1, 32),
        )
    } else {
        let readers = if params.input_file_type == InputFileType::Bam {
            (cores / 2).max(1)
        } else {
            let gzipped = params.input_files.iter().any(|path| path.ends_with(".gz"));
            if gzipped {
                let sizes: Vec<_> = params
                    .input_files
                    .iter()
                    .map(|path| std::fs::metadata(path).map(|metadata| metadata.len()))
                    .collect::<Result<_, _>>()
                    .map_err(|error| error.to_string())?;
                let threshold = (sizes.iter().copied().max().unwrap_or(0) as f64 * 0.05) as u64;
                let allowed = sizes.into_iter().filter(|&size| size > threshold).count() as u32;
                allowed.min((cores / 2).max(1)).max(1)
            } else {
                1
            }
        };
        (readers, cores.saturating_sub(readers).max(1))
    };
    Ok((readers, splitters))
}

struct ckmc_stage1_layout {
    fastq_buffer_size: u64,
    bin_part_size: u32,
    splitters: usize,
    readers: u32,
    requested_splitters: u32,
    max_memory: u64,
    storer_memory: u64,
    bin_memory: u64,
    fastq_memory: u64,
    read_memory: u64,
    binary_reader_memory: u64,
}

pub struct ckmc_small_k_layout {
    readers: u32,
    splitters: u32,
    max_memory: i64,
    fastq_memory: i64,
    read_memory: i64,
    binary_reader_memory: i64,
}

fn ckmc_input_type_name(file_type: InputFileType) -> &'static str {
    match file_type {
        InputFileType::Fasta => "FASTA",
        InputFileType::Fastq => "FASTQ",
        InputFileType::MultilineFasta => "MULTI LINE FASTA",
        InputFileType::Bam => "BAM",
        InputFileType::Kmc => "KMC",
    }
}

#[doc = "Original function: CKMC<SIZE>::ShowSettingsStage1 (KMC/kmc_core/kmc.h:511)"]
fn ckmc_show_settings_stage1(params: &stage1_params, layout: &ckmc_stage1_layout) {
    if !params.verbose_logger_set {
        return;
    }
    const MB: u64 = 1_000_000;
    eprint!(
        concat!(
            "\n********** Used parameters for Stage 1 : **********\n",
            "No. of input files           : {}\n",
            "Output file name             : \n",
            "No. of working directories   : 1\n",
            "Input format                 : {}\n",
            "Output format                : KMC\n\n",
            "k-mer length                 : {}\n",
            "Max. k-mer length            : {}\n",
            "Signature length             : {}\n",
            "Both strands                 : {}\n",
            "RAM only mode                : {}\n",
            "\n******* Stage 1 configuration: *******\n\n",
            "No. of bins                  : {}\n",
            "Bin part size                : {}\n",
            "Input buffer size            : {}\n\n",
            "No. of readers               : {}\n",
            "No. of splitters             : {}\n\n",
            "Max. mem. size               : {:5}MB\n",
            "Max. mem. per storer         : {:5}MB\n",
            "Max. mem. for single package : {:5}MB\n\n",
            "Max. mem. for PMM (bin parts): {:5}MB\n",
            "Max. mem. for PMM (FASTQ)    : {:5}MB\n",
            "Max. mem. for PMM (reads)    : {:5}MB\n",
            "Max. mem. for PMM (b. reader): {:5}MB\n\n",
        ),
        params.input_files.len(),
        ckmc_input_type_name(params.input_file_type),
        params.kmer_len,
        MAX_K,
        params.signature_len,
        params.canonical_kmers,
        params.ram_only_mode,
        params.n_bins,
        layout.bin_part_size,
        layout.fastq_buffer_size,
        layout.readers,
        layout.requested_splitters,
        layout.max_memory / MB,
        layout.storer_memory / MB,
        2 * layout.storer_memory / u64::from(params.n_bins) / MB,
        layout.bin_memory / MB,
        layout.fastq_memory / MB,
        layout.read_memory / MB,
        layout.binary_reader_memory / MB
    );
}

#[doc = "Original function: CKMC<SIZE>::ShowSettingsSmallKOpt (KMC/kmc_core/kmc.h:608)"]
fn ckmc_show_settings_small_k_opt(params: &stage1_params, layout: &ckmc_small_k_layout) {
    if !params.verbose_logger_set {
        return;
    }
    const MB: i64 = 1_000_000;
    eprint!(
        concat!(
            "\nInfo: Small k optimization on!\n",
            "\n******* configuration for small k mode: *******\n",
            "No. of input files           : {}\n",
            "Output file name             : \n",
            "Input format                 : {}\n",
            "Output format                 : KMC\n\n",
            "k-mer length                 : {}\n",
            "Max. k-mer length            : {}\n",
            "Min. count threshold         : 0\n",
            "Max. count threshold         : 0\n",
            "Max. counter value           : 0\n",
            "Both strands                 : {}\n",
            "Input buffer size            : 33554432\n\n",
            "No. of readers               : {}\n",
            "No. of splitters             : {}\n\n",
            "Max. mem. size               : {:5}MB\n\n",
            "Max. mem. for PMM (FASTQ)    : {:5}MB\n",
            "Part. mem. for PMM (FASTQ)   : {:5}MB\n",
            "Max. mem. for PMM (reads)    : {:5}MB\n",
            "Part. mem. for PMM (reads)   : {:5}MB\n",
            "Max. mem. for PMM (b. reader): {:5}MB\n",
            "Part. mem. for PMM (b. reader): {:5}MB\n\n",
        ),
        params.input_files.len(),
        ckmc_input_type_name(params.input_file_type),
        params.kmer_len,
        MAX_K,
        params.canonical_kmers,
        layout.readers,
        layout.splitters,
        layout.max_memory / MB,
        layout.fastq_memory / MB,
        ((32 << 20) + (1 << 16)) / MB,
        layout.read_memory / MB,
        (((1 << 16) + 1) * 8) / MB,
        layout.binary_reader_memory / MB,
        (1 << 27) / MB
    );
}

#[doc = "Original function: CKMC<SIZE>::ShowSettingsStage2 (KMC/kmc_core/kmc.h:585)"]
fn ckmc_show_settings_stage2(params: &stage2_params, memory: u64, verbose: bool) {
    if verbose {
        eprint!(
            concat!(
                "\n********** Used parameters for Stage 2 : **********\n",
                "Min. count threshold         : {}\n",
                "Max. count threshold         : {}\n",
                "Max. counter value           : {}\n",
                "\n******* Stage 2 configuration: *******\n",
                "No. of threads               : {}\n\n",
                "Max. mem. for 2nd stage      : {:5}MB\n\n",
            ),
            params.cutoff_min,
            params.cutoff_max,
            params.counter_max,
            ckmc_set_threads_2_stage(params),
            memory / 1_000_000
        );
    }
}

// Reserve the reader buffers before calculating the remainder for the bin collectors.
fn ckmc_adjust_input_buffers(memory: u64, readers: u32, splitters: u32) -> (u64, u64, u64) {
    let mut fastq_buffer_size = 32u64 << 20;
    let fastq_bytes = loop {
        if fastq_buffer_size.is_power_of_two() {
            fastq_buffer_size = fastq_buffer_size / 2 + fastq_buffer_size / 4;
        } else {
            fastq_buffer_size &= fastq_buffer_size - 1;
        }
        let bytes =
            (fastq_buffer_size + (1 << 16)) * (u64::from(readers) + u64::from(splitters) + 96);
        if bytes <= (memory as f64 * 0.17) as u64 || fastq_buffer_size <= (1 << 20) {
            break bytes;
        }
    };
    let mut input_part = 1u64 << 28;
    let binary_bytes = loop {
        let bytes = input_part * u64::from(readers) * 3;
        if bytes <= (memory as f64 * 0.10) as u64 || input_part <= (1 << 23) {
            break bytes;
        }
        input_part = (input_part / 2 + input_part / 4).max(1 << 23);
    };
    (fastq_buffer_size.max(1 << 20), fastq_bytes, binary_bytes)
}

#[doc = "Original function: CKMC<SIZE>::AdjustMemoryLimitsForOnlyEstimate (KMC/kmc_core/kmc.h:383)"]
fn ckmc_adjust_memory_limits_for_only_estimate(
    params: &stage1_params,
) -> Result<(u64, u64), String> {
    let (readers, splitters) = ckmc_set_threads_1_stage(params)?;
    let memory = u64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000 - (1 << 30);
    let (fastq_buffer_size, _, binary_memory) =
        ckmc_adjust_input_buffers(memory, readers, splitters);
    Ok((fastq_buffer_size, binary_memory))
}

#[doc = "Original function: CKMC<SIZE>::AdjustMemoryLimits (KMC/kmc_core/kmc.h:427)"]
fn ckmc_adjust_memory_limits(params: &stage1_params) -> Result<ckmc_stage1_layout, String> {
    let (readers, splitters) = ckmc_set_threads_1_stage(params)?;
    let max_memory = u64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000;
    let memory = if params.estimate_histogram_cfg == EstimateHistogramCfg::EstimateAndCountKmers {
        max_memory - (1 << 30)
    } else {
        max_memory
    };
    let (fastq_buffer_size, fastq_memory, binary_reader_memory) =
        ckmc_adjust_input_buffers(memory, readers, splitters);
    let read_memory = ((1u64 << 16) + 1) * 8 * 2 * u64::from(splitters);
    let collector_memory =
        u64::from(splitters) * (1 << 16) * u64::from(params.kmer_len.div_ceil(32)) * 8;
    let memory_for_bins =
        memory.saturating_sub(fastq_memory + binary_reader_memory + read_memory + collector_memory);
    let max_mem_storer = if max_memory >= (16 << 30) {
        (memory_for_bins as f64 * 0.75) as u64
    } else {
        (memory_for_bins as f64 * 0.65) as u64
    };
    if max_mem_storer < (1 << 28) {
        return Err("Cannot adjust memory, please contact authors".to_string());
    }
    let required_bin_parts = u64::from(splitters) * u64::from(params.n_bins);
    let mut bin_part_size = 1 << 16;
    while (memory_for_bins - max_mem_storer) / u64::from(bin_part_size) < required_bin_parts {
        bin_part_size = bin_part_size / 2 + bin_part_size / 4;
        if bin_part_size < 1 + (params.kmer_len + 255).div_ceil(4) {
            return Err("Cannot reserve super-k-mer bin buffers".to_string());
        }
    }
    let per_splitter = u64::from(params.n_bins) * u64::from(bin_part_size) + fastq_buffer_size * 3;
    let worker_limit = (memory / (2 * per_splitter)).max(1) as usize;
    Ok(ckmc_stage1_layout {
        fastq_buffer_size,
        bin_part_size,
        splitters: (splitters as usize).min(worker_limit),
        readers,
        requested_splitters: splitters,
        max_memory,
        storer_memory: max_mem_storer,
        bin_memory: memory_for_bins,
        fastq_memory,
        read_memory,
        binary_reader_memory,
    })
}

#[doc = "Original function: CKMC<SIZE>::AdjustMemoryLimitsSmallK (KMC/kmc_core/kmc.h:677)"]
pub fn ckmc_adjust_memory_limits_small_k(
    params: &stage1_params,
) -> Result<Option<ckmc_small_k_layout>, String> {
    if params.kmer_len > 13 {
        return Ok(None);
    }

    let max_memory = i64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000;
    let (mut readers, mut splitters) = ckmc_set_threads_1_stage(params)?;

    let mut additional_buffers = 96;
    let read_part = ((1_i64 << 16) + 1) * 8;
    let small_k_part = (1_i64 << (2 * params.kmer_len)) * 8;
    loop {
        let fastq_memory = ((32_i64 << 20) + (1 << 16))
            * (i64::from(readers) + i64::from(splitters) + additional_buffers);
        let binary_reader_memory = (1_i64 << 27) * i64::from(readers) * 3;
        let remaining = max_memory - fastq_memory - binary_reader_memory;
        let min_reader_memory = i64::from(readers) * (16 << 20);
        if (read_part * 3 + small_k_part) * i64::from(splitters) + min_reader_memory < remaining {
            return Ok(Some(ckmc_small_k_layout {
                readers,
                splitters,
                max_memory,
                fastq_memory,
                read_memory: read_part * 3 * i64::from(splitters),
                binary_reader_memory,
            }));
        }
        if additional_buffers != 0 {
            additional_buffers = additional_buffers / 2 + additional_buffers / 4;
        } else if readers < splitters {
            splitters -= 1;
        } else {
            readers -= 1;
        }
        if readers == 0 || splitters == 0 {
            if params.kmer_len < params.signature_len {
                return Err("Internal error occurred during small k adjustment".to_string());
            }
            return Ok(None);
        }
    }
}

#[doc = "Original function: CBinaryFilesReader::ProcessKMC (KMC/kmc_core/binary_reader.h:238)"]
fn cbinary_files_reader_process_kmc(
    mut files: cinput_files_queue,
    queue: &cbinary_pack_queue,
    progress: &mut cbinary_reader_progress,
) -> Result<(), String> {
    cbinary_files_reader_notify_readed(progress, 0);
    while let Some(path) = cinput_files_queue_pop(&mut files) {
        let Some(mut part) = queue.reserve() else {
            return Ok(());
        };
        let mut kmc_file = ckmcfile_ckmcfile();
        if !ckmcfile_open_for_listing(&mut kmc_file, &path) {
            return Err(format!("Cannot open KMC database: {path}"));
        }
        let mut kmer = ckmer_api_ckmer_api(kmc_file.kmer_length);
        let rec_size = kmc_file.kmer_length as usize + 3;
        let part_size = part.len() / rec_size * rec_size;
        part.clear();
        let mut counter = 0;
        let mut file_part = FilePart::Begin;
        while ckmcfile_read_next_kmer(&mut kmc_file, &mut kmer, &mut counter) {
            part.extend_from_slice(b">\n");
            part.extend_from_slice(ckmer_api_to_string(&kmer).as_bytes());
            part.push(b'\n');
            if part.len() == part_size {
                cbinary_files_reader_notify_readed(progress, (part.len() / rec_size) as u64);
                if !cbinary_pack_queue_push(queue, part, file_part, CompressionType::Plain) {
                    ckmcfile_close(&mut kmc_file);
                    return Ok(());
                }
                let Some(buffer) = queue.reserve() else {
                    ckmcfile_close(&mut kmc_file);
                    return Ok(());
                };
                part = buffer;
                part.clear();
                file_part = FilePart::Middle;
            }
        }
        ckmcfile_close(&mut kmc_file);
        if part.is_empty() {
            queue.recycle(part);
        } else {
            cbinary_files_reader_notify_readed(progress, (part.len() / rec_size) as u64);
            if !cbinary_pack_queue_push(queue, part, file_part, CompressionType::Plain) {
                return Ok(());
            }
        }
    }
    cbinary_pack_queue_push(queue, Vec::new(), FilePart::End, CompressionType::Plain);
    Ok(())
}

impl From<InputFileType> for InputType {
    fn from(file_type: InputFileType) -> Self {
        match file_type {
            InputFileType::Fastq => Self::Fastq,
            InputFileType::Fasta => Self::Fasta,
            InputFileType::MultilineFasta => Self::MultilineFasta,
            InputFileType::Kmc => Self::Kmc,
            InputFileType::Bam => Self::Bam,
        }
    }
}

struct cbinary_reader_file {
    file: File,
    path: String,
    compression: CompressionType,
}

struct cbinary_reader_progress {
    progress: cpercent_progress,
    stderr: Option<cerr_percent_progress_observer>,
}

impl cbinary_reader_progress {
    fn new(total_size: u64, show_progress: bool, null_observer: bool) -> Self {
        let label = "Stage 1: ".to_string();
        let mut progress = cpercent_progress_cpercent_progress(label.clone(), show_progress);
        cpercent_progress_set_max_val(&mut progress, total_size);
        let stderr = if null_observer {
            null_percent_progress_observer_set_label(
                &mut null_percent_progress_observer::default(),
                label,
            );
            None
        } else {
            let mut observer = cerr_percent_progress_observer::default();
            cerr_percent_progress_observer_set_label(&mut observer, label);
            Some(observer)
        };
        Self { progress, stderr }
    }
}

#[doc = "Original function: CBinaryFilesReader::notify_readed (KMC/kmc_core/binary_reader.h:51)"]
fn cbinary_files_reader_notify_readed(progress: &mut cbinary_reader_progress, read: u64) {
    if let Some(percent) = cpercent_progress_notify_progress(&mut progress.progress, read) {
        if let Some(observer) = &progress.stderr {
            eprint!(
                "{}",
                cerr_percent_progress_observer_progress_changed(observer, percent)
            );
        } else {
            null_percent_progress_observer_progress_changed(
                &null_percent_progress_observer::default(),
                percent,
            );
        }
    }
}

#[doc = "Original function: CBinaryFilesReader::OpenFile (KMC/kmc_core/binary_reader.h:63)"]
fn cbinary_files_reader_open_file(path: String) -> Result<cbinary_reader_file, String> {
    let metadata = std::fs::metadata(&path).map_err(|error| format!("{path}: {error}"))?;
    if !metadata.is_file() {
        return Err(format!("{path} is not a file"));
    }
    let file = File::open(&path).map_err(|error| format!("{path}: {error}"))?;
    let compression = if path.ends_with(".gz") {
        CompressionType::Gzip
    } else {
        CompressionType::Plain
    };
    Ok(cbinary_reader_file {
        file,
        path,
        compression,
    })
}

fn cbinary_files_reader_read_chunk(
    input: &mut cbinary_reader_file,
    queue: &cbinary_pack_queue,
    part: FilePart,
    progress: &mut cbinary_reader_progress,
) -> Result<Option<usize>, String> {
    let Some(mut buffer) = queue.reserve() else {
        return Ok(None);
    };
    let bytes = loop {
        match input.file.read(&mut buffer) {
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
            result => break result.map_err(|error| format!("{}: {error}", input.path))?,
        }
    };
    cbinary_files_reader_notify_readed(progress, bytes as u64);
    if bytes == 0 && part == FilePart::Middle {
        queue.recycle(buffer);
    } else {
        let data = cbinary_pack_data {
            buffer,
            size: bytes,
        };
        if !cbinary_pack_queue_push(queue, data, part, input.compression) {
            return Ok(None);
        }
    }
    Ok(Some(bytes))
}

#[doc = "Original function: CBinaryFilesReader::Process (KMC/kmc_core/binary_reader.h:404)"]
fn cbinary_files_reader_process(
    mut files: cinput_files_queue,
    file_type: InputType,
    queues: &[cbinary_pack_queue],
    bam: Option<(&cbam_task_dispatcher, usize)>,
    progress: &mut cbinary_reader_progress,
) -> Result<(), String> {
    if file_type == InputType::Bam {
        let (tasks, part_size) = bam.expect("BAM binary reader has a task manager");
        return cbinary_files_reader_process_bam(files, part_size, tasks, progress);
    }
    if file_type == InputType::Kmc {
        if let Some(queue) = queues.first() {
            return cbinary_files_reader_process_kmc(files, queue, progress);
        }
        return Ok(());
    }
    cbinary_files_reader_notify_readed(progress, 0);
    let mut lanes = Vec::with_capacity(queues.len());
    for queue in queues {
        if let Some(path) = cinput_files_queue_pop(&mut files) {
            let mut input = cbinary_files_reader_open_file(path)?;
            if cbinary_files_reader_read_chunk(&mut input, queue, FilePart::Begin, progress)?
                .is_none()
            {
                return Ok(());
            }
            lanes.push(Some(input));
        } else {
            lanes.push(None);
            cbinary_pack_queue_mark_completed(queue);
        }
    }

    let mut remaining = lanes.iter().filter(|lane| lane.is_some()).count();
    while remaining != 0 {
        for (lane, queue) in lanes.iter_mut().zip(queues) {
            let Some(input) = lane.as_mut() else { continue };
            match cbinary_files_reader_read_chunk(input, queue, FilePart::Middle, progress)? {
                None => return Ok(()),
                Some(0) => {
                    if !cbinary_pack_queue_push(queue, Vec::new(), FilePart::End, input.compression)
                    {
                        return Ok(());
                    }
                    *lane = None;
                    if let Some(path) = cinput_files_queue_pop(&mut files) {
                        let mut input = cbinary_files_reader_open_file(path)?;
                        if cbinary_files_reader_read_chunk(
                            &mut input,
                            queue,
                            FilePart::Begin,
                            progress,
                        )?
                        .is_none()
                        {
                            return Ok(());
                        }
                        *lane = Some(input);
                    } else {
                        cbinary_pack_queue_mark_completed(queue);
                        remaining -= 1;
                    }
                }
                Some(_) => {}
            }
        }
    }
    Ok(())
}

#[doc = "Original function: CWBinaryFilesReader::operator() (KMC/kmc_core/binary_reader.h:531)"]
fn cwbinary_files_reader_operator(
    params: &stage1_params,
    queues: &[cbinary_pack_queue],
    bam: Option<(&cbam_task_dispatcher, usize)>,
    show_progress: bool,
) -> Result<(), String> {
    let files = cinput_files_queue_cinput_files_queue(&params.input_files);
    let result = (|| {
        let (total_size, _) = cbinary_files_reader_get_sizes(params)?;
        let mut progress = cbinary_reader_progress::new(
            total_size,
            show_progress,
            params.percent_progress_observer_set,
        );
        cbinary_files_reader_process(
            files,
            params.input_file_type.into(),
            queues,
            bam,
            &mut progress,
        )
    })();
    if result.is_err() {
        if let Some((tasks, _)) = bam {
            tasks.ignore_rest();
        }
    }
    for queue in queues {
        cbinary_pack_queue_mark_completed(queue);
    }
    result
}

#[doc = "Original function: CBinaryFilesReader::skipSingleBGZFBlock (KMC/kmc_core/binary_reader.h:79)"]
fn cbinary_files_reader_skip_single_bgzf_block(data: &[u8]) -> Result<usize, String> {
    let Some(header) = data.get(..18) else {
        return Err("Error: truncated BGZF block".to_string());
    };
    if header[..3] != [0x1f, 0x8b, 8] || header[3] & 4 == 0 || header[12..16] != [b'B', b'C', 2, 0]
    {
        return Err("Error: invalid BGZF block header".to_string());
    }
    let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
    if size < 26 {
        return Err("Error: invalid BGZF block size".to_string());
    }
    Ok(size)
}

#[doc = "Original function: CBinaryFilesReader::findLastBGZFBlockEnd (KMC/kmc_core/binary_reader.h:134)"]
fn cbinary_files_reader_find_last_bgzf_block_end(data: &[u8]) -> Result<usize, String> {
    let mut pos = 0;
    while data.len() - pos >= 18 {
        let size = cbinary_files_reader_skip_single_bgzf_block(&data[pos..])?;
        if size > data.len() - pos {
            break;
        }
        pos += size;
    }
    Ok(pos)
}

#[doc = "Original function: CBinaryFilesReader::ProcessSingleBamFile (KMC/kmc_core/binary_reader.h:148)"]
fn cbinary_files_reader_process_single_bam_file(
    path: String,
    file_no: u32,
    next_id: &mut u32,
    part_size: usize,
    tasks: &cbam_task_dispatcher,
    progress: &mut cbinary_reader_progress,
) -> Result<bool, String> {
    let mut input = cbinary_files_reader_open_file(path)?;
    let mut buffer = tasks.reserve_binary_part(part_size);
    let mut carry = 0;
    let mut tail = Vec::new();
    loop {
        let read = loop {
            match input.file.read(&mut buffer[carry..]) {
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                result => break result.map_err(|error| format!("{}: {error}", input.path))?,
            }
        };
        if read == 0 {
            break;
        }
        cbinary_files_reader_notify_readed(progress, read as u64);
        let filled = carry + read;
        let end = cbinary_files_reader_find_last_bgzf_block_end(&buffer[..filled])?;
        if end == 0 {
            if filled == buffer.len() {
                return Err("Error: BGZF block exceeds the raw buffer".to_string());
            }
            carry = filled;
            continue;
        }
        tail.clear();
        tail.extend_from_slice(&buffer[end..filled]);
        if !tasks.push_binary_pack(buffer, end as u64, *next_id, file_no) {
            return Ok(false);
        }
        *next_id += 1;
        buffer = tasks.reserve_binary_part(part_size);
        carry = tail.len();
        buffer[..carry].copy_from_slice(&tail);
    }
    if carry != 0 {
        return Err("Error: truncated BGZF block payload".to_string());
    }
    // Existing Rust inputs may omit the optional empty BGZF EOF block.
    // Preserve that behavior while passing the final (empty) pack to the manager.
    if !tasks.push_binary_pack(buffer, 0, *next_id, file_no) {
        return Ok(false);
    }
    *next_id += 1;
    Ok(true)
}

#[doc = "Original function: CBinaryFilesReader::ProcessBam (KMC/kmc_core/binary_reader.h:217)"]
fn cbinary_files_reader_process_bam(
    mut files: cinput_files_queue,
    part_size: usize,
    tasks: &cbam_task_dispatcher,
    progress: &mut cbinary_reader_progress,
) -> Result<(), String> {
    let mut file_no = 0;
    let mut next_id = 0;
    let result = (|| {
        while let Some(path) = cinput_files_queue_pop(&mut files) {
            if !cbinary_files_reader_process_single_bam_file(
                path,
                file_no,
                &mut next_id,
                part_size,
                tasks,
                progress,
            )? {
                break;
            }
            file_no += 1;
        }
        Ok(())
    })();
    tasks.binary_reader_completed(next_id);
    result
}

fn cbinary_files_readers_process(
    params: &stage1_params,
    file_type: InputType,
    part_size: u64,
    binary_memory: u64,
    readers: u32,
    input_limit: Option<u64>,
    parts: &std::sync::mpsc::SyncSender<(Vec<u8>, ReadType)>,
) -> Result<u64, String> {
    use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};

    let sampled = AtomicU64::new(0);
    let stopped = AtomicBool::new(false);
    let send_part = |part: Vec<u8>, kind| {
        if stopped.load(Relaxed) {
            return Ok(false);
        }
        if part.is_empty() {
            return Ok(true);
        }
        if let Some(limit) = input_limit {
            let bytes = part.len() as u64;
            if sampled
                .fetch_update(Relaxed, Relaxed, |read| {
                    (read < limit).then_some(read.saturating_add(bytes))
                })
                .is_err()
            {
                stopped.store(true, Relaxed);
                return Ok(false);
            }
        }
        let more = parts.send((part, kind)).is_ok();
        if !more {
            stopped.store(true, Relaxed);
        }
        Ok(more)
    };

    // The binary reader pool reserves three equally sized parts per reader.
    let binary_part_size = binary_memory / (3 * u64::from(readers));
    if file_type == InputType::Bam {
        let tasks = cbam_task_dispatcher::new(readers as usize, part_size);
        std::thread::scope(|scope| {
            let raw_worker = scope.spawn(|| {
                cwbinary_files_reader_operator(
                    params,
                    &[],
                    Some((&tasks, binary_part_size as usize)),
                    input_limit.is_none(),
                )
            });
            let jobs: Vec<_> = (0..readers)
                .map(|_| {
                    scope.spawn(|| {
                        struct BamWorkerGuard<'a>(Option<&'a cbam_task_dispatcher>);
                        impl Drop for BamWorkerGuard<'_> {
                            fn drop(&mut self) {
                                if let Some(tasks) = self.0 {
                                    tasks.ignore_rest();
                                }
                            }
                        }
                        let mut guard = BamWorkerGuard(Some(&tasks));
                        let mut forward = &send_part;
                        let parsed = if input_limit.is_some() {
                            let mut reader = cwstats_fastq_reader_cwstats_fastq_reader(
                                part_size,
                                Vec::new(),
                                file_type,
                                params.kmer_len as i32,
                            );
                            cwstats_fastq_reader_operator_with_sink(
                                &mut reader,
                                Some(&mut forward),
                                Some(&tasks),
                            )
                        } else {
                            let mut reader = cwfastq_reader_cwfastq_reader(
                                part_size,
                                Vec::new(),
                                file_type,
                                params.kmer_len as i32,
                            );
                            cwfastq_reader_operator_with_sink(
                                &mut reader,
                                Some(&mut forward),
                                Some(&tasks),
                            )
                        };
                        if parsed.is_ok() {
                            guard.0 = None;
                        }
                        parsed
                    })
                })
                .collect();
            let missing = jobs
                .into_iter()
                .map(|job| {
                    job.join()
                        .map_err(|_| "KMC BAM reader thread failed".to_string())
                        .and_then(|r| r)
                })
                .collect::<Vec<_>>()
                .into_iter()
                .sum::<Result<u64, _>>();
            raw_worker
                .join()
                .map_err(|_| "KMC raw BAM reader thread failed".to_string())??;
            missing
        })
    } else {
        let readers = if file_type == InputType::Kmc {
            1
        } else {
            readers
        };
        let readers = (readers as usize).min(params.input_files.len());
        let queues: Vec<_> = (0..readers)
            .map(|_| cbinary_pack_queue::with_raw_buffers(binary_part_size as usize))
            .collect();
        std::thread::scope(|scope| {
            let raw_worker = scope.spawn(|| {
                cwbinary_files_reader_operator(params, &queues, None, input_limit.is_none())
            });
            let jobs: Vec<_> = queues
                .iter()
                .map(|queue| {
                    scope.spawn(|| {
                        // A failed consumer must unblock the raw producer, even during unwinding.
                        struct ReaderGuard<'a>(&'a cbinary_pack_queue);
                        impl Drop for ReaderGuard<'_> {
                            fn drop(&mut self) {
                                cbinary_pack_queue_ignore_rest(self.0);
                            }
                        }
                        let _guard = ReaderGuard(queue);
                        let mut forward = &send_part;
                        let parsed = if input_limit.is_some() {
                            let mut reader = cwstats_fastq_reader_cwstats_fastq_reader(
                                part_size,
                                queue.clone(),
                                file_type,
                                params.kmer_len as i32,
                            );
                            cwstats_fastq_reader_operator_with_sink(
                                &mut reader,
                                Some(&mut forward),
                                None,
                            )
                        } else {
                            let mut reader = cwfastq_reader_cwfastq_reader(
                                part_size,
                                queue.clone(),
                                file_type,
                                params.kmer_len as i32,
                            );
                            cwfastq_reader_operator_with_sink(&mut reader, Some(&mut forward), None)
                        };
                        if stopped.load(Relaxed) {
                            // The consumer reached its limit or disconnected. Raw parts
                            // already in flight may end in the middle of a record.
                            Ok(parsed.unwrap_or(0))
                        } else {
                            parsed
                        }
                    })
                })
                .collect();
            let missing = jobs
                .into_iter()
                .map(|job| {
                    job.join()
                        .map_err(|_| "KMC FASTQ reader thread failed".to_string())
                        .and_then(|r| r)
                })
                .collect::<Vec<_>>()
                .into_iter()
                .sum::<Result<u64, _>>();
            raw_worker
                .join()
                .map_err(|_| "KMC raw input reader thread failed".to_string())??;
            missing
        })
    }
}

fn ckmc_split_input_parts<T: Send>(
    params: &stage1_params,
    file_type: InputType,
    part_size: u64,
    binary_memory: u64,
    readers: u32,
    splitters: u32,
    input_limit: Option<u64>,
    process: impl Fn(&mut dyn Iterator<Item = (Vec<u8>, ReadType)>) -> T + Sync,
) -> Result<(u64, Vec<T>), String> {
    use std::sync::{mpsc::sync_channel, Arc, Mutex};

    std::thread::scope(|scope| {
        let (part_tx, part_rx) = sync_channel(1);
        let part_rx = Arc::new(Mutex::new(part_rx));
        let mut jobs = Vec::new();
        for _ in 0..splitters {
            let part_rx = Arc::clone(&part_rx);
            let process = &process;
            jobs.push(scope.spawn(move || {
                let mut parts = std::iter::from_fn(|| part_rx.lock().ok()?.recv().ok());
                let first = parts.next()?;
                Some(process(&mut std::iter::once(first).chain(parts)))
            }));
        }
        drop(part_rx);
        let missing = cbinary_files_readers_process(
            params,
            file_type,
            part_size,
            binary_memory,
            readers,
            input_limit,
            &part_tx,
        );
        drop(part_tx);
        let mut counts = Vec::new();
        let mut worker_failed = false;
        for job in jobs {
            match job.join() {
                Ok(Some(value)) => counts.push(value),
                Ok(None) => {}
                Err(_) => worker_failed = true,
            }
        }
        if worker_failed {
            return Err("KMC splitting thread failed".to_string());
        }
        Ok((missing?, counts))
    })
}

#[doc = "Original function: CBinaryFilesReader::GetPredictedSize (KMC/kmc_core/binary_reader.h:399)"]
fn cbinary_files_reader_get_predicted_size(params: &stage1_params) -> Result<u64, String> {
    cbinary_files_reader_get_sizes(params).map(|(_, predicted)| predicted)
}

fn cbinary_files_reader_get_sizes(params: &stage1_params) -> Result<(u64, u64), String> {
    let mut total_size = 0;
    let mut predicted_size = 0;
    for path in &params.input_files {
        if params.input_file_type == InputFileType::Kmc {
            let mut file = ckmcfile_ckmcfile();
            if !ckmcfile_open_for_listing(&mut file, path) {
                return Err(format!("Cannot open KMC database: {path}"));
            }
            total_size += file.total_kmers;
            predicted_size = file.total_kmers;
            ckmcfile_close(&mut file);
        } else {
            let bytes = std::fs::metadata(path)
                .map_err(|error| format!("{path}: {error}"))?
                .len();
            total_size += bytes;
            predicted_size += if params.input_file_type == InputFileType::Bam {
                (bytes as f64 * 0.7) as u64
            } else if path.ends_with(".gz") {
                (bytes as f64 * 3.2) as u64
            } else {
                bytes
            };
        }
    }
    Ok((total_size, predicted_size))
}

#[doc = "Original function: CKMC<SIZE>::CheckAndReportMissingEOLs (KMC/kmc_core/kmc.h:754)"]
fn ckmc_check_and_report_missing_eols(n_missing: u64) {
    if n_missing != 0 {
        eprint!(
            "{}",
            cerr_warning_logger_log(
                &cerr_warning_logger::default(),
                &format!(
                    "in {n_missing} input file(s) there was not end of line character at EOF."
                ),
            )
        );
    }
}

#[doc = "Original function: CKMC<SIZE>::buildSignatureMapping (KMC/kmc_core/kmc.h:974)"]
pub fn ckmc_build_signature_mapping(
    params: &stage1_params,
    file_type: InputType,
    part_size: u64,
) -> Result<csignature_mapper, String> {
    let mut mapper = csignature_mapper_csignature_mapper(params.signature_len, params.n_bins);
    if file_type == InputType::Kmc {
        let path = params
            .input_files
            .first()
            .ok_or("Missing input KMC database")?;
        let mut file = ckmcfile_ckmcfile();
        if !ckmcfile_open_for_listing(&mut file, path) {
            return Err(format!("Cannot open KMC database: {path}"));
        }
        if file.kmc_version != 0x200 {
            return Err(
                "Only KMC 2 databases are supported as input for this counting path".to_string(),
            );
        }
        if file.signature_len != params.signature_len {
            return Err(format!(
                "Wrong signature length, should be the same as input KMC database: {}",
                file.signature_len
            ));
        }
        if let Some(prefixes) = &file.prefix_file_buffer_for_listing_mode {
            let bins = prefixes.whole_lut_size / u64::from(file.single_lut_size);
            if bins != u64::from(params.n_bins) {
                return Err(format!(
                    "Wrong number of bins, should be the same as input KMC database: {bins}"
                ));
            }
        }
        let raw_map: Vec<_> = file.signature_map.iter().map(|&bin| bin as i32).collect();
        csignature_mapper_init_kmc(&mut mapper, &raw_map)?;
        return Ok(mapper);
    }
    let predicted_size = cbinary_files_reader_get_predicted_size(params)?;
    let stats_size = (1u64 << 28).max(predicted_size / 100);
    let (readers, splitters) = ckmc_set_threads_1_stage(params)?;
    let memory = u64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000;
    let (_, fastq_memory, binary_memory) = ckmc_adjust_input_buffers(memory, readers, splitters);
    let stats_bytes = u64::from(mapper.map_size) * 4;
    let max_splitters = memory.saturating_sub(fastq_memory + binary_memory + 2 * stats_bytes)
        / (stats_bytes + part_size);
    let splitters = splitters.min(max_splitters.max(1) as u32);
    let (_, stats_per_splitter) = ckmc_split_input_parts(
        params,
        file_type,
        part_size,
        binary_memory,
        readers,
        splitters,
        Some(stats_size),
        |parts| {
            let splitter = csplitter_csplitter(
                file_type,
                params.canonical_kmers,
                params.kmer_len,
                params.signature_len,
                params.homopolymer_compressed,
                ((1 << 16) + 1) * 8,
            );
            let mut worker = cwstats_splitter_cwstats_splitter(Vec::new(), splitter);
            cwstats_splitter_consume_parts(&mut worker, parts);
            worker.stats
        },
    )?;
    let mut stats_per_splitter = stats_per_splitter.into_iter();
    let mut stats = stats_per_splitter
        .next()
        .unwrap_or_else(|| vec![0u32; mapper.map_size as usize]);
    for local in stats_per_splitter {
        for (total, count) in stats.iter_mut().zip(local) {
            *total = total.wrapping_add(count);
        }
    }
    csignature_mapper_init(&mut mapper, &stats);
    Ok(mapper)
}

#[derive(Debug)]
pub struct ckmc_bin_storage {
    mapper: csignature_mapper,
    bins: Vec<Vec<u8>>,
    expander_parts: Vec<Vec<(u64, u64)>>,
    tmp_dir: Option<std::path::PathBuf>,
    desc: cbin_desc,
    both_strands: bool,
    max_x: u32,
}

impl Drop for ckmc_bin_storage {
    fn drop(&mut self) {
        if let Some(dir) = &self.tmp_dir {
            for id in 0..self.bins.len() {
                let _ = std::fs::remove_file(dir.join(format!("kmc_{id:05}.bin")));
            }
            let _ = std::fs::remove_dir(dir);
        }
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::GetNextSymb (KMC/kmc_core/kb_sorter.h:239)"]
fn ckmer_bin_sorter_get_next_symb(data: &[u8], pos: &mut usize, byte_shift: &mut u32) -> u64 {
    let symb = (data[*pos] >> *byte_shift) & 3;
    if *byte_shift == 0 {
        *pos += 1;
        *byte_shift = 6;
    } else {
        *byte_shift -= 2;
    }
    u64::from(symb)
}

// The first k-mer starts at a byte boundary. Load it whole before
// advancing through the remaining symbols of this super-k-mer.
#[inline]
fn ckmer_bin_sorter_load_first<K: bin_kmer, const BOTH_STRANDS: bool>(
    data: &[u8],
    k: u32,
    mask: &K,
    pos: &mut usize,
) -> (K, K, u32) {
    let size = k.div_ceil(32);
    let mut forward = K::zero(size);
    let mut reverse = K::zero(size);
    let bytes = &data[*pos..*pos + k.div_ceil(4) as usize];
    for (i, &byte) in bytes.iter().enumerate() {
        forward.words_mut()[size as usize - 1 - i / 8] |= u64::from(byte) << (56 - 8 * (i % 8));
        if BOTH_STRANDS {
            reverse.words_mut()[i / 8] |=
                u64::from(REVERSE_COMPLEMENT_BYTE[byte as usize]) << (8 * (i % 8));
        }
    }

    let shift = size * 64 - k * 2;
    if shift != 0 {
        let words = forward.words_mut();
        for i in 0..words.len() - 1 {
            words[i] = (words[i] >> shift) | (words[i + 1] << (64 - shift));
        }
        *words.last_mut().unwrap() >>= shift;
    }
    if BOTH_STRANDS {
        reverse.mask(mask);
    }

    *pos += (k / 4) as usize;
    (forward, reverse, 6 - (k % 4) * 2)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ExpandKmersAll (KMC/kmc_core/kb_sorter.h:251)"]
fn ckmer_bin_sorter_expand_kmers_all_into<K: bin_kmer>(
    data: &[u8],
    k: u32,
    mut emit: impl FnMut(K),
) -> Result<(), String> {
    let size = k.div_ceil(32);
    let mut mask = K::zero(size);
    mask.set_n_1(k * 2);
    let mut pos = 0;
    while pos < data.len() {
        let additional = u32::from(data[pos]);
        pos += 1;
        if data.len() - pos < (k + additional).div_ceil(4) as usize {
            return Err("Truncated super-k-mer bin".to_string());
        }
        let (mut kmer, _, mut byte_shift) =
            ckmer_bin_sorter_load_first::<K, false>(data, k, &mask, &mut pos);
        emit(kmer.clone());
        for _ in 0..additional {
            let symbol = ckmer_bin_sorter_get_next_symb(data, &mut pos, &mut byte_shift);
            kmer.shl_insert(symbol);
            kmer.mask(&mask);
            emit(kmer.clone());
        }
        if byte_shift != 6 {
            pos += 1;
        }
    }
    Ok(())
}

fn ckmer_bin_sorter_expand_kmers_all<K: bin_kmer>(
    data: &[u8],
    k: u32,
    capacity: usize,
) -> Result<Vec<K>, String> {
    let mut records = Vec::with_capacity(capacity);
    ckmer_bin_sorter_expand_kmers_all_into(data, k, |record| records.push(record))?;
    Ok(records)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ExpandKmersBoth (KMC/kmc_core/kb_sorter.h:299)"]
fn ckmer_bin_sorter_expand_kmers_both_into<K: bin_kmer>(
    data: &[u8],
    k: u32,
    mut emit: impl FnMut(K),
) -> Result<(), String> {
    let size = k.div_ceil(32);
    let mut mask = K::zero(size);
    mask.set_n_1(k * 2);
    let mut pos = 0;
    while pos < data.len() {
        let additional = u32::from(data[pos]);
        pos += 1;
        if data.len() - pos < (k + additional).div_ceil(4) as usize {
            return Err("Truncated super-k-mer bin".to_string());
        }
        let (mut kmer, mut rev_kmer, mut byte_shift) =
            ckmer_bin_sorter_load_first::<K, true>(data, k, &mask, &mut pos);
        emit(if kmer.compare(&rev_kmer).is_lt() {
            kmer.clone()
        } else {
            rev_kmer.clone()
        });
        for _ in 0..additional {
            let symbol = ckmer_bin_sorter_get_next_symb(data, &mut pos, &mut byte_shift);
            kmer.shl_insert(symbol);
            kmer.mask(&mask);
            rev_kmer.shr_insert(3 - symbol, (k - 1) * 2);
            emit(if kmer.compare(&rev_kmer).is_lt() {
                kmer.clone()
            } else {
                rev_kmer.clone()
            });
        }
        if byte_shift != 6 {
            pos += 1;
        }
    }
    Ok(())
}

fn ckmer_bin_sorter_expand_kmers_both<K: bin_kmer>(
    data: &[u8],
    k: u32,
    capacity: usize,
) -> Result<Vec<K>, String> {
    let mut records = Vec::with_capacity(capacity);
    ckmer_bin_sorter_expand_kmers_both_into(data, k, |record| records.push(record))?;
    Ok(records)
}

#[doc = "Original function: calc_counter_size (KMC/kmc_core/defs.h:154)"]
pub fn calc_counter_size(cutoff_max: u64, counter_max: u64) -> u32 {
    if counter_max == 1 {
        return 0;
    }
    (u64::BITS - cutoff_max.min(counter_max).leading_zeros())
        .div_ceil(8)
        .clamp(1, 4)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ExpandKxmersAll (KMC/kmc_core/kb_sorter.h:640)"]
fn ckmer_bin_sorter_expand_kxmers_all_into<K: bin_kmer>(
    data: &[u8],
    k: u32,
    max_x: u32,
    mut emit: impl FnMut(K),
) -> Result<(), String> {
    let size = k.div_ceil(32);
    let mut mask = K::zero(size);
    mask.set_n_1(k * 2);
    let mut pos = 0;
    while pos < data.len() {
        let additional = u32::from(data[pos]);
        pos += 1;
        if data.len() - pos < (k + additional).div_ceil(4) as usize {
            return Err("Truncated super-k-mer bin".to_string());
        }
        let (mut kxmer, _, mut byte_shift) =
            ckmer_bin_sorter_load_first::<K, false>(data, k, &mask, &mut pos);
        let mut left = additional;
        loop {
            let x = max_x.min(left);
            for _ in 0..x {
                let symbol = ckmer_bin_sorter_get_next_symb(data, &mut pos, &mut byte_shift);
                kxmer.shl_insert(symbol);
            }
            left -= x;
            kxmer.set_2bits(u64::from(x), (k + max_x) * 2);
            emit(kxmer.clone());
            if left == 0 {
                break;
            }
            let symbol = ckmer_bin_sorter_get_next_symb(data, &mut pos, &mut byte_shift);
            kxmer.shl_insert(symbol);
            kxmer.mask(&mask);
            left -= 1;
        }
        if byte_shift != 6 {
            pos += 1;
        }
    }
    Ok(())
}

fn ckmer_bin_sorter_expand_kxmers_all<K: bin_kmer>(
    data: &[u8],
    k: u32,
    max_x: u32,
    capacity: usize,
) -> Result<Vec<K>, String> {
    let mut records = Vec::with_capacity(capacity);
    ckmer_bin_sorter_expand_kxmers_all_into(data, k, max_x, |record| records.push(record))?;
    Ok(records)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ExpandKxmerBothParallel (KMC/kmc_core/kb_sorter.h:371)"]
fn ckmer_bin_sorter_expand_kxmer_both_parallel_into<K: bin_kmer>(
    data: &[u8],
    k: u32,
    max_x: u32,
    mut emit: impl FnMut(K),
) -> Result<(), String> {
    let size = k.div_ceil(32);
    let mut mask = K::zero(size);
    mask.set_n_1(k * 2);
    let mut pos = 0;
    while pos < data.len() {
        let additional = u32::from(data[pos]);
        pos += 1;
        if data.len() - pos < (k + additional).div_ceil(4) as usize {
            return Err("Truncated super-k-mer bin".to_string());
        }
        let (mut kmer, mut rev, mut byte_shift) =
            ckmer_bin_sorter_load_first::<K, true>(data, k, &mask, &mut pos);
        let mut forward = kmer.compare(&rev).is_lt();
        let mut kxmer = if forward { kmer.clone() } else { rev.clone() };
        let mut x = 0;
        for _ in 0..additional {
            let symbol = ckmer_bin_sorter_get_next_symb(data, &mut pos, &mut byte_shift);
            kmer.shl_insert(symbol);
            kmer.mask(&mask);
            rev.shr_insert(3 - symbol, (k - 1) * 2);
            let next_forward = kmer.compare(&rev).is_lt();
            if forward == next_forward && x < max_x {
                if forward {
                    kxmer.shl_insert(symbol);
                } else {
                    kxmer.set_2bits(3 - symbol, (k + x) * 2);
                }
                x += 1;
            } else {
                kxmer.set_2bits(u64::from(x), (k + max_x) * 2);
                emit(kxmer);
                x = 0;
                forward = next_forward;
                kxmer = if forward { kmer.clone() } else { rev.clone() };
            }
        }
        kxmer.set_2bits(u64::from(x), (k + max_x) * 2);
        emit(kxmer);
        if byte_shift != 6 {
            pos += 1;
        }
    }
    Ok(())
}

fn ckmer_bin_sorter_expand_kxmer_both_parallel<K: bin_kmer>(
    data: &[u8],
    k: u32,
    max_x: u32,
    capacity: usize,
) -> Result<Vec<K>, String> {
    let mut records = Vec::with_capacity(capacity);
    ckmer_bin_sorter_expand_kxmer_both_parallel_into(data, k, max_x, |record| {
        records.push(record)
    })?;
    Ok(records)
}

#[doc = "Original function: CExpanderPackQueue::CExpanderPackQueue (KMC/kmc_core/kb_sorter.h:137)"]
fn cexpander_pack_queue_cexpander_pack_queue(packs: &[(u64, u64)]) -> cexpander_pack_queue {
    cexpander_pack_queue {
        packs: packs.iter().copied().collect(),
        ..Default::default()
    }
}

#[doc = "Original function: CExpanderPackQueue::Pop (KMC/kmc_core/kb_sorter.h:141)"]
fn cexpander_pack_queue_pop(
    queue: &mut cexpander_pack_queue,
) -> Option<(std::ops::Range<u64>, std::ops::Range<u64>)> {
    let (bytes, records) = queue.packs.pop_front()?;
    let input_start = queue.input_start;
    let output_start = queue.output_start;
    queue.input_start += bytes;
    queue.output_start += records;
    Some((
        input_start..queue.input_start,
        output_start..queue.output_start,
    ))
}

fn ckmer_bin_sorter_pre_compact_chunk<K, C>(kxmers: &mut [K], counts: &mut [C]) -> usize
where
    K: bin_kmer,
    C: Copy + From<u8> + std::ops::AddAssign,
{
    if kxmers.is_empty() {
        return 0;
    }
    let mut pos = 0;
    let mut count = C::from(1);
    for index in 1..kxmers.len() {
        if kxmers[pos].words() == kxmers[index].words() {
            count += C::from(1);
        } else {
            counts[pos] = count;
            pos += 1;
            count = C::from(1);
            if pos != index {
                let (dest, source) = kxmers.split_at_mut(index);
                source[0].scatter_to(&mut dest[pos]);
            }
        }
    }
    counts[pos] = count;
    pos + 1
}

fn ckmer_bin_sorter_move_precompacted_keys<K: bin_kmer>(
    keys: &mut [K],
    source: std::ops::Range<usize>,
    destination: usize,
) {
    let words = keys[source.start].words().len();
    if let Some(keys) = K::flat_words(keys) {
        keys.copy_within(
            source.start * words..source.end * words,
            destination * words,
        );
    } else {
        for (offset, source) in source.enumerate() {
            let (dest, records) = keys.split_at_mut(source);
            records[0].scatter_to(&mut dest[destination + offset]);
        }
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::PreCompactKxmers (KMC/kmc_core/kb_sorter.h:844)"]
fn ckmer_bin_sorter_pre_compact_kxmers_into<K, C>(
    kxmers: &mut [K],
    counters: &mut [C],
    threads: u32,
) -> usize
where
    K: bin_kmer,
    C: Copy + Send + From<u8> + std::ops::AddAssign,
{
    let workers = (threads.max(1) as usize).min(kxmers.len().max(1));
    if workers == 1 {
        ckmer_bin_sorter_pre_compact_chunk(kxmers, counters)
    } else {
        let chunk_size = kxmers.len() / workers;
        let sizes = std::thread::scope(|scope| {
            let (first, rest) = kxmers.split_at_mut(chunk_size);
            let (first_counts, rest_counts) = counters.split_at_mut(chunk_size);
            let (middle, last) = rest.split_at_mut(chunk_size * (workers - 2));
            let (middle_counts, last_counts) = rest_counts.split_at_mut(chunk_size * (workers - 2));
            let mut handles: Vec<_> = middle
                .chunks_mut(chunk_size)
                .zip(middle_counts.chunks_mut(chunk_size))
                .map(|(chunk, counts)| {
                    scope.spawn(move || ckmer_bin_sorter_pre_compact_chunk(chunk, counts))
                })
                .collect();
            handles
                .push(scope.spawn(move || ckmer_bin_sorter_pre_compact_chunk(last, last_counts)));
            let first_size = ckmer_bin_sorter_pre_compact_chunk(first, first_counts);
            let mut sizes = vec![first_size];
            sizes.extend(handles.into_iter().map(|handle| handle.join().unwrap()));
            sizes
        });

        let mut compacted = sizes[0];
        for (index, size) in sizes.into_iter().enumerate().skip(1) {
            let start = index * chunk_size;
            let end = start + size;
            let mut first = start;
            if first < end && kxmers[compacted - 1].words() == kxmers[first].words() {
                let count = counters[first];
                counters[compacted - 1] += count;
                first += 1;
            }
            if first == end {
                continue;
            }
            if compacted < first && end - first < 4096 {
                ckmer_bin_sorter_move_precompacted_keys(kxmers, first..end, compacted);
                counters.copy_within(first..end, compacted);
            } else if compacted < first {
                std::thread::scope(|scope| {
                    scope.spawn(|| {
                        ckmer_bin_sorter_move_precompacted_keys(kxmers, first..end, compacted)
                    });
                    counters.copy_within(first..end, compacted);
                });
            }
            compacted += end - first;
        }
        compacted
    }
}

fn ckmer_bin_sorter_pre_compact_kxmers<K, C>(kxmers: &mut Vec<K>, threads: u32) -> Vec<C>
where
    K: bin_kmer,
    C: Copy + Send + From<u8> + std::ops::AddAssign,
{
    let mut counters = vec![C::from(0); kxmers.len()];
    let compacted = ckmer_bin_sorter_pre_compact_kxmers_into(kxmers, &mut counters, threads);
    counters.truncate(compacted);
    kxmers.truncate(compacted);
    counters
}

enum ckxmer_counts<'a> {
    Narrow(Vec<u32>),
    Wide(Vec<u64>),
    ArenaNarrow(&'a [u32]),
    ArenaWide(&'a [u64]),
}

impl ckxmer_counts<'_> {
    #[inline]
    fn get(&self, index: usize) -> u64 {
        match self {
            Self::Narrow(values) => u64::from(values[index]),
            Self::Wide(values) => values[index],
            Self::ArenaNarrow(values) => u64::from(values[index]),
            Self::ArenaWide(values) => values[index],
        }
    }
}

#[cfg(test)]
mod kxmer_pack_tests {
    use super::*;

    #[test]
    fn canonical_expansion_preserves_pack_boundaries_and_exact_counts() {
        let k = 21u32;
        let mut data = Vec::new();
        let mut packs = Vec::new();
        for index in 0..24u32 {
            let additional = index * 7 % 33;
            let bytes = (k + additional).div_ceil(4);
            data.push(additional as u8);
            for offset in 0..bytes {
                data.push((index * 67 + offset * 21) as u8);
            }
            packs.push((u64::from(bytes) + 1, u64::from(additional + 1)));
        }
        let sorter = ckmer_bin_sorter {
            kmer_len: k,
            max_x: 3,
            both_strands: true,
            n_sorting_threads: 4,
            ..Default::default()
        };
        let mut serial =
            ckmer_bin_sorter_expand_kxmer_both_parallel::<[u64; 1]>(&data, k, 3, 0).unwrap();
        let capacity = packs.iter().map(|&(_, records)| records as usize).sum();
        let mut parallel = vec![[0]; capacity];
        let count =
            ckmer_bin_sorter_expand_kxmers_both_into_arena(&data, &sorter, &packs, &mut parallel)
                .unwrap();
        serial.sort_unstable();
        parallel[..count].sort_unstable();
        assert_eq!(&parallel[..count], serial);
        assert!(ckmer_bin_sorter_expand_kxmers_both_into_arena(
            &data,
            &sorter,
            &packs[..packs.len() - 1],
            &mut parallel
        )
        .is_err());
    }

    #[test]
    fn arena_expansion_moves_only_records_needed_to_fill_gaps() {
        let mut keys = [0, 0, 3, 4, 0, 6, 0, 8, 9];
        let mut regions = vec![(7, 2), (0, 0), (5, 1), (2, 2)];
        let valid = ckmer_bin_sorter_remove_expander_gaps(&mut keys, &mut regions);
        assert_eq!(valid, 5);
        assert_eq!(&keys[..valid], &[9, 8, 3, 4, 6]);
    }

    #[test]
    fn parallel_precompaction_merges_runs_across_workers() {
        let keys: Vec<_> = (0..32_000)
            .map(|index| {
                [if index < 13_000 {
                    1
                } else if index < 24_000 {
                    2
                } else {
                    3
                }]
            })
            .collect();
        let mut serial = keys.clone();
        let mut parallel = keys;
        let serial_counts = ckmer_bin_sorter_pre_compact_kxmers::<_, u64>(&mut serial, 1);
        let parallel_counts = ckmer_bin_sorter_pre_compact_kxmers::<_, u32>(&mut parallel, 4);

        assert_eq!(parallel, serial);
        assert_eq!(parallel, [[1], [2], [3]]);
        assert_eq!(serial_counts, [13_000, 11_000, 8_000]);
        assert_eq!(parallel_counts, [13_000, 11_000, 8_000]);
    }

    #[test]
    fn packed_parallel_kxmer_merge_preserves_partition_crossing_counts_and_output() {
        let k = 21;
        let max_x = 3;
        let mut keys = Vec::new();
        for index in 0..20_000u64 {
            let kmer = ((index % 4) << 40) | index;
            keys.extend(std::iter::repeat_n([kmer], (index % 7 + 1) as usize));
            keys.push([(1 << (2 * (k + max_x))) | (kmer << 2) | (index % 4)]);
        }
        keys.sort_unstable();
        let mut reference = std::collections::BTreeMap::<u64, u64>::new();
        let mask = (1 << (2 * k)) - 1;
        for &[key] in &keys {
            let extra = key >> (2 * (k + max_x));
            for shift in 0..=extra {
                *reference.entry((key >> (2 * shift)) & mask).or_default() += 1;
            }
        }
        let mut manager =
            csorters_manager_csorters_manager(1, 4, &cbin_queue_cbin_queue(0), 1_024, &[(0, 900)]);
        let threads = csorters_manager_reserve_threads(&mut manager, 0).unwrap();
        assert_eq!(threads, 4);

        fn output_bytes(bin: &compacted_kmer_bin) -> Vec<u8> {
            bin.2
                .iter()
                .flat_map(|&(from, to)| bin.1[from as usize..to as usize].iter().copied())
                .collect()
        }

        for (output_type, lut_prefix_len, without_output) in [
            (OutputType::KMC, 1, false),
            (OutputType::KFF, 0, false),
            (OutputType::KMC, 1, true),
        ] {
            let mut sorter = ckmer_bin_sorter {
                kmer_len: k,
                max_x,
                cutoff_min: 2,
                cutoff_max: 5,
                counter_max: 3,
                lut_prefix_len,
                without_output,
                output_type,
                n_sorting_threads: 1,
                ..Default::default()
            };
            let serial = ckmer_bin_sorter_compact_kxmers(0, keys.clone(), max_x, &sorter);
            sorter.n_sorting_threads = threads as u32;
            let mut compacted = keys.clone();
            let counters = ckmer_bin_sorter_kxmer_pre_compact(&mut compacted, threads as u32);
            let ranges = ckmer_bin_sorter_kxmer_subarrays(&compacted, k, max_x);
            let parallel = ckxmer_set_multi_threaded_process_packed(
                0, &compacted, &counters, &ranges, &sorter,
            )
            .expect("test data must enter parallel CKXmerSetMultiThreaded");
            let active = ckmer_bin_sorter_compact_kxmers(0, keys.clone(), max_x, &sorter);

            if without_output {
                assert!(parallel.1.is_empty());
                assert!(parallel.2.is_empty());
            } else {
                assert!(parallel.2.len() > 1);
                let suffix_bytes = if output_type == OutputType::KMC { 5 } else { 6 };
                let mut expected = Vec::new();
                for (&key, &count) in &reference {
                    if (2..=5).contains(&count) {
                        expected.extend_from_slice(&key.to_be_bytes()[8 - suffix_bytes..]);
                        expected.push(count.min(3) as u8);
                    }
                }
                assert_eq!(output_bytes(&parallel), expected);
            }
            assert_ne!(serial.5, 0);
            assert_ne!(serial.6, 0);
            assert_eq!(serial.4, reference.len() as u64);
            assert_eq!(
                serial.5,
                reference.values().filter(|&&count| count < 2).count() as u64
            );
            assert_eq!(
                serial.6,
                reference.values().filter(|&&count| count > 5).count() as u64
            );
            assert_eq!(serial.7, reference.values().sum::<u64>());
            assert_eq!(parallel, active);
            assert_eq!(output_bytes(&parallel), output_bytes(&serial));
            assert_eq!(parallel.3, serial.3);
            assert_eq!(
                (parallel.4, parallel.5, parallel.6, parallel.7),
                (serial.4, serial.5, serial.6, serial.7)
            );
        }
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::FindFirstSymbOccur (KMC/kmc_core/kb_sorter.h:783)"]
fn ckmer_bin_sorter_find_first_symb_occur<K: bin_kmer>(
    kxmers: &[K],
    start: usize,
    end: usize,
    offset: u32,
    symbol: u8,
) -> usize {
    start + kxmers[start..end].partition_point(|kmer| kmer.get_2bits(offset) < symbol)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::InitKXMerSet (KMC/kmc_core/kb_sorter.h:802)"]
#[doc = "Original function: CKmerBinSorter<SIZE>::InitKXMerSetMultithreaded (KMC/kmc_core/kb_sorter.h:823)"]
fn ckmer_bin_sorter_init_kxmer_set<K: bin_kmer>(
    buffer: &[K],
    ranges: &mut Vec<sub_array_desc>,
    start: usize,
    end: usize,
    k: u32,
    max_x: u32,
    offset: u32,
    depth: u32,
) {
    if start == end {
        return;
    }
    ranges.push(sub_array_desc {
        start: start as u64,
        end: end as u64,
        shr: max_x + 1 - offset,
        counters_sum: 0,
    });
    if depth <= 1 {
        return;
    }
    let bit_offset = (k + max_x - offset) * 2;
    let mut pos = start;
    for symbol in 1..=4 {
        let next = if symbol == 4 {
            end
        } else {
            ckmer_bin_sorter_find_first_symb_occur(buffer, pos, end, bit_offset, symbol)
        };
        ckmer_bin_sorter_init_kxmer_set(buffer, ranges, pos, next, k, max_x, offset + 1, depth - 1);
        pos = next;
    }
}

fn ckmer_bin_sorter_kxmer_subarrays<K: bin_kmer>(
    buffer: &[K],
    k: u32,
    max_x: u32,
) -> Vec<sub_array_desc> {
    let end = buffer.len();
    let mut ranges = Vec::new();
    let mut pos = 0;
    for x in 0..=max_x {
        let next = if x == max_x {
            end
        } else {
            ckmer_bin_sorter_find_first_symb_occur(buffer, pos, end, (k + max_x) * 2, (x + 1) as u8)
        };
        ckmer_bin_sorter_init_kxmer_set(
            buffer,
            &mut ranges,
            pos,
            next,
            k,
            max_x,
            max_x + 1 - x,
            x + 1,
        );
        pos = next;
    }
    ranges
}

fn ckmer_bin_sorter_kxmer_pre_compact<K: bin_kmer>(
    kxmers: &mut Vec<K>,
    threads: u32,
) -> ckxmer_counts<'static> {
    if kxmers.len() as u64 <= u64::from(u32::MAX) {
        ckxmer_counts::Narrow(ckmer_bin_sorter_pre_compact_kxmers(kxmers, threads))
    } else {
        ckxmer_counts::Wide(ckmer_bin_sorter_pre_compact_kxmers(kxmers, threads))
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::CompactKxmers (KMC/kmc_core/kb_sorter.h:937)"]
fn ckmer_bin_sorter_compact_kxmers<K: bin_kmer>(
    id: i32,
    mut kxmers: Vec<K>,
    max_x: u32,
    sorter: &ckmer_bin_sorter,
) -> compacted_kmer_bin {
    let counters = ckmer_bin_sorter_kxmer_pre_compact(&mut kxmers, sorter.n_sorting_threads);
    let ranges = ckmer_bin_sorter_kxmer_subarrays(&kxmers, sorter.kmer_len, max_x);
    if sorter.n_sorting_threads > 1 && !kxmers.is_empty() {
        if let Some(bin) =
            ckxmer_set_multi_threaded_process_packed(id, &kxmers, &counters, &ranges, sorter)
        {
            return bin;
        }
    }

    let runs = ckxmer_set_count_runs(kxmers, &ranges, sorter.kmer_len, move |i| counters.get(i));
    ckmer_bin_sorter_compact_counts::<K, _>(id, runs, sorter)
}

fn ckxmer_set_count_runs<K: bin_kmer, B: AsRef<[K]>>(
    buffer: B,
    ranges: &[sub_array_desc],
    k: u32,
    count_at: impl Fn(usize) -> u64,
) -> impl Iterator<Item = (K, u64)> {
    let mut set = ckxmer_set_with_buffer(k, k.div_ceil(32), buffer);
    for range in ranges {
        if range.start < range.end {
            ckxmer_set_66a025fb_init_add(&mut set, range.start, range.end, range.shr);
        }
    }
    let mut next = ckxmer_set_66a025fb_get_min(&mut set);
    std::iter::from_fn(move || {
        let (index, key) = next.take()?;
        let mut count = count_at(index as usize);
        while let Some((index, neighbor)) = ckxmer_set_66a025fb_get_min(&mut set) {
            if key.words() != neighbor.words() {
                next = Some((index, neighbor));
                break;
            }
            count += count_at(index as usize);
        }
        Some((key, count))
    })
}

#[derive(Clone, Copy)]
struct kmer_bin_output_layout {
    suffix_bits: u32,
    kmer_bytes: usize,
    counter_bytes: usize,
    output_type: OutputType,
}

impl kmer_bin_output_layout {
    fn new(sorter: &ckmer_bin_sorter) -> Self {
        let suffix_symbols = sorter.kmer_len - sorter.lut_prefix_len;
        Self {
            suffix_bits: 2 * suffix_symbols,
            kmer_bytes: suffix_symbols.div_ceil(4) as usize,
            counter_bytes: calc_counter_size(
                u64::from(sorter.cutoff_max),
                u64::from(sorter.counter_max),
            ) as usize,
            output_type: sorter.output_type,
        }
    }

    fn store<K: bin_kmer>(&self, kmer: &K, count: u64, mut write: impl FnMut(&[u8])) {
        let (words, tail) = (self.kmer_bytes / 8, self.kmer_bytes % 8);
        if tail != 0 {
            write(&kmer.words()[words].to_be_bytes()[8 - tail..]);
        }
        for &word in kmer.words()[..words].iter().rev() {
            write(&word.to_be_bytes());
        }
        if self.output_type == OutputType::KMC {
            write(&count.to_le_bytes()[..self.counter_bytes]);
        } else {
            write(&count.to_be_bytes()[8 - self.counter_bytes..]);
        }
    }
}

fn ckmer_bin_sorter_emit_compacted_counts<K: bin_kmer, B: std::borrow::Borrow<K>>(
    runs: impl IntoIterator<Item = (B, u64)>,
    sorter: &ckmer_bin_sorter,
    mut store: impl FnMut(&K, u64),
) -> [u64; 4] {
    let (mut unique, mut below, mut above, mut total) = (0, 0, 0, 0);
    for (kmer, count) in runs {
        unique += 1;
        total += count;
        if count < u64::from(sorter.cutoff_min) {
            below += 1;
        } else if count > u64::from(sorter.cutoff_max) {
            above += 1;
        } else if !sorter.without_output {
            store(kmer.borrow(), count.min(u64::from(sorter.counter_max)));
        }
    }
    [unique, below, above, total]
}

fn ckmer_bin_sorter_compact_counts<K: bin_kmer, B: std::borrow::Borrow<K>>(
    id: i32,
    runs: impl IntoIterator<Item = (B, u64)>,
    sorter: &ckmer_bin_sorter,
) -> compacted_kmer_bin {
    let layout = kmer_bin_output_layout::new(sorter);
    let mut data = Vec::new();
    let mut lut = if !sorter.without_output && sorter.output_type == OutputType::KMC {
        vec![0u64; 1usize << (2 * sorter.lut_prefix_len)]
    } else {
        Vec::new()
    };
    let [unique, below, above, total] =
        ckmer_bin_sorter_emit_compacted_counts(runs, sorter, |kmer: &K, count| {
            layout.store(kmer, count, |bytes| data.extend_from_slice(bytes));
            if sorter.output_type == OutputType::KMC {
                lut[kmer.prefix(layout.suffix_bits) as usize] += 1;
            }
        });
    let packs = vec![(0, data.len() as u64)];
    let lut = lut.into_iter().flat_map(u64::to_le_bytes).collect();
    (id, data, packs, lut, unique, below, above, total)
}

const COMPACT_CUMSUM_PART_SIZE: usize = 1 << 10;

#[doc = "Original function: CSubArrayDescGenerator::GetCumSum (KMC/kmc_core/kxmer_set.h:286)"]
fn csub_array_desc_generator_packed_sum(
    counters: &ckxmer_counts,
    checkpoints: &[u64],
    end: usize,
) -> u64 {
    let block = end / COMPACT_CUMSUM_PART_SIZE;
    checkpoints[block]
        + (block * COMPACT_CUMSUM_PART_SIZE..end)
            .map(|index| counters.get(index))
            .sum::<u64>()
}

#[doc = "Original function: CSubArrayDescGenerator::CSubArrayDescGenerator (KMC/kmc_core/kxmer_set.h:190)"]
fn csub_array_desc_generator_packed<K: bin_kmer>(
    buffer: &[K],
    counters: &ckxmer_counts,
    ranges: &[sub_array_desc],
    sorter: &ckmer_bin_sorter,
) -> Vec<Vec<sub_array_desc>> {
    let mut checkpoints = Vec::new();
    if !sorter.without_output {
        checkpoints.reserve_exact(buffer.len() / COMPACT_CUMSUM_PART_SIZE + 1);
        checkpoints.push(0);
        let mut sum = 0;
        for i in 0..buffer.len() {
            sum += counters.get(i);
            if (i + 1) % COMPACT_CUMSUM_PART_SIZE == 0 {
                checkpoints.push(sum);
            }
        }
    }
    csub_array_desc_generator_partition(
        buffer,
        ranges.to_vec(),
        sorter.kmer_len,
        8 * sorter.n_sorting_threads as usize,
        |start, end| {
            if checkpoints.is_empty() {
                0
            } else {
                csub_array_desc_generator_packed_sum(counters, &checkpoints, end)
                    - csub_array_desc_generator_packed_sum(counters, &checkpoints, start)
            }
        },
    )
}

#[doc = "Original function: CSubArrayDescGenerator::GetNext (KMC/kmc_core/kxmer_set.h:299)"]
fn csub_array_desc_generator_output_bytes(
    part: &[sub_array_desc],
    cutoff_min: u32,
    record_bytes: usize,
) -> Option<usize> {
    let records = part.iter().map(|range| range.counters_sum).sum::<u64>();
    let max_retained = records / u64::from(cutoff_min.max(1));
    usize::try_from(max_retained)
        .ok()?
        .checked_mul(record_bytes)
}

#[doc = "Original function: CKXmerMerger::Process (KMC/kmc_core/kxmer_set.h:371)"]
fn ckxmer_merger_process_packed<K: bin_kmer>(
    buffer: &[K],
    counters: &ckxmer_counts,
    ranges: &[sub_array_desc],
    sorter: &ckmer_bin_sorter,
    layout: kmer_bin_output_layout,
    lut: &[std::sync::atomic::AtomicU64],
    output: &mut [u8],
) -> (usize, [u64; 4]) {
    use std::sync::atomic::Ordering::Relaxed;

    let runs = ckxmer_set_count_runs(buffer, ranges, sorter.kmer_len, |i| counters.get(i));
    let mut written = 0;
    let mut prefix = 0;
    let mut prefix_count = 0;
    let stats = ckmer_bin_sorter_emit_compacted_counts(runs, sorter, |kmer: &K, count| {
        layout.store(kmer, count, |bytes| {
            output[written..written + bytes.len()].copy_from_slice(bytes);
            written += bytes.len();
        });
        if !lut.is_empty() {
            let next_prefix = kmer.prefix(layout.suffix_bits) as usize;
            if next_prefix != prefix && prefix_count != 0 {
                lut[prefix].fetch_add(prefix_count, Relaxed);
                prefix_count = 0;
            }
            prefix = next_prefix;
            prefix_count += 1;
        }
    });
    if prefix_count != 0 {
        lut[prefix].fetch_add(prefix_count, Relaxed);
    }
    (written, stats)
}

struct ckxmer_merge_parts {
    parts: Vec<Vec<sub_array_desc>>,
    sizes: Vec<usize>,
    allocated: usize,
}

fn ckxmer_set_multi_threaded_prepare<K: bin_kmer>(
    buffer: &[K],
    counters: &ckxmer_counts,
    ranges: &[sub_array_desc],
    sorter: &ckmer_bin_sorter,
) -> Option<ckxmer_merge_parts> {
    let parts = csub_array_desc_generator_packed(buffer, counters, ranges, sorter);
    let parts: Vec<_> = parts
        .into_iter()
        .filter(|part| part.iter().any(|range| range.start < range.end))
        .collect();
    if parts.len() < 2 {
        return None;
    }

    let layout = kmer_bin_output_layout::new(sorter);
    let record_bytes = layout.kmer_bytes + layout.counter_bytes;
    let part_sizes = parts
        .iter()
        .map(|part| csub_array_desc_generator_output_bytes(part, sorter.cutoff_min, record_bytes))
        .collect::<Option<Vec<_>>>()?;
    let allocated = part_sizes
        .iter()
        .try_fold(0usize, |sum, &size| sum.checked_add(size))?;
    Some(ckxmer_merge_parts {
        parts,
        sizes: part_sizes,
        allocated,
    })
}

#[doc = "Original function: CKXmerSetMultiThreaded::Process (KMC/kmc_core/kxmer_set.h:638)"]
fn ckxmer_set_multi_threaded_process_into<K: bin_kmer>(
    buffer: &[K],
    counters: &ckxmer_counts,
    sorter: &ckmer_bin_sorter,
    parts: ckxmer_merge_parts,
    data: &mut [u8],
    lut: &[std::sync::atomic::AtomicU64],
) -> (Vec<(u64, u64)>, [u64; 4]) {
    let ckxmer_merge_parts {
        parts,
        sizes: part_sizes,
        ..
    } = parts;
    let layout = kmer_bin_output_layout::new(sorter);
    let workers = (sorter.n_sorting_threads as usize).min(parts.len());
    let mut tasks = Vec::with_capacity(parts.len());
    let mut position = 0;
    let mut remaining = data;
    for (ranges, bytes) in parts.into_iter().zip(part_sizes) {
        let (output, rest) = remaining.split_at_mut(bytes);
        tasks.push((position, ranges, output));
        position += bytes;
        remaining = rest;
    }

    let tasks = std::sync::Mutex::new(tasks.into_iter());
    let merge = || {
        let mut packs = Vec::new();
        let mut totals = [0; 4];
        loop {
            let next = tasks.lock().unwrap().next();
            let Some((position, ranges, output)) = next else {
                break;
            };
            let (bytes, stats) = ckxmer_merger_process_packed(
                buffer, counters, &ranges, sorter, layout, lut, output,
            );
            for (total, count) in totals.iter_mut().zip(stats) {
                *total += count;
            }
            if bytes != 0 {
                packs.push((position as u64, (position + bytes) as u64));
            }
        }
        (packs, totals)
    };
    let (mut packs, [unique, below, above, total]) = std::thread::scope(|scope| {
        let workers: Vec<_> = (1..workers).map(|_| scope.spawn(&merge)).collect();
        let (mut packs, mut totals) = merge();
        for worker in workers {
            let (part_packs, part_totals) = worker.join().unwrap();
            packs.extend(part_packs);
            for (total, count) in totals.iter_mut().zip(part_totals) {
                *total += count;
            }
        }
        (packs, totals)
    });
    drop(tasks);

    packs.sort_unstable_by_key(|pack| pack.0);
    (packs, [unique, below, above, total])
}

fn ckxmer_set_multi_threaded_process_packed<K: bin_kmer>(
    id: i32,
    buffer: &[K],
    counters: &ckxmer_counts,
    ranges: &[sub_array_desc],
    sorter: &ckmer_bin_sorter,
) -> Option<compacted_kmer_bin> {
    let parts = ckxmer_set_multi_threaded_prepare(buffer, counters, ranges, sorter)?;
    let allocated = parts.allocated;
    let mut data = Vec::new();
    data.try_reserve_exact(allocated).ok()?;
    data.resize(allocated, 0);
    let lut = if !sorter.without_output && sorter.output_type == OutputType::KMC {
        (0..1usize << (2 * sorter.lut_prefix_len))
            .map(|_| std::sync::atomic::AtomicU64::new(0))
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };

    let (packs, [unique, below, above, total]) =
        ckxmer_set_multi_threaded_process_into(buffer, counters, sorter, parts, &mut data, &lut);
    let lut = lut
        .into_iter()
        .flat_map(|count| count.into_inner().to_le_bytes())
        .collect();
    Some((id, data, packs, lut, unique, below, above, total))
}

#[doc = "Original function: CKMC<SIZE>::ProcessSmallKOptimization_Stage1 (KMC/kmc_core/kmc.h:767)"]
pub fn ckmc_process_small_k_optimization_stage1(
    kmc: &mut ckmc,
    params: &stage1_params,
    layout: ckmc_small_k_layout,
) -> Result<stage1_results, String> {
    ckmc_show_settings_small_k_opt(params, &layout);
    if params.estimate_histogram_cfg != EstimateHistogramCfg::DontEstimate {
        return Err(
            "histogram estimation not supported when small k optimization is on".to_string(),
        );
    }
    let start = Instant::now();
    let file_type = params.input_file_type.into();
    let (missing, workers) = ckmc_split_input_parts(
        params,
        file_type,
        32 << 20,
        layout.binary_reader_memory as u64,
        layout.readers,
        layout.splitters,
        None,
        |parts| {
            let splitter = csplitter_csplitter(
                file_type,
                params.canonical_kmers,
                params.kmer_len,
                params.signature_len,
                params.homopolymer_compressed,
                ((1 << 16) + 1) * 8,
            );
            let mut worker = cwsmall_ksplitter_counter_type_cwsmall_ksplitter(Vec::new(), splitter);
            worker.small_k_buf.buf = vec![0; 1 << (2 * params.kmer_len)];
            cwsmall_ksplitter_consume_parts(&mut worker, parts);
            worker.spl.part = Vec::new();
            worker
        },
    )?;

    ckmc_check_and_report_missing_eols(missing);
    let n_seqences = workers
        .iter()
        .map(|worker| cwsmall_ksplitter_counter_type_get_total(worker).0)
        .sum();
    kmc.small_k = workers;
    kmc.small_k_memory = layout.fastq_memory;
    Ok(stage1_results {
        time: start.elapsed().as_secs_f64(),
        n_seqences,
        was_small_kopt_used: true,
        ..Default::default()
    })
}

#[doc = "Original function: CKMC<SIZE>::ProcessSmallKOptimization_Stage2 (KMC/kmc_core/kmc.h:865)"]
pub fn ckmc_process_small_k_optimization_stage2(
    kmc: &ckmc,
    params: &stage2_params,
) -> Result<stage2_results, String> {
    let start = Instant::now();
    let kmer_len = kmc.selected_kmer_len.unwrap_or(MIN_K);
    let empty = csmall_kbuf::default();
    let mut merged;
    let counts = match kmc.small_k.as_slice() {
        [] => &empty,
        [worker] => &worker.small_k_buf,
        [first, remaining @ ..] => {
            merged = first.small_k_buf.clone();
            for worker in remaining {
                let counts = &worker.small_k_buf.buf;
                if counts.len() > merged.buf.len() {
                    merged.buf.resize(counts.len(), 0);
                }
                for (total, count) in merged.buf.iter_mut().zip(counts) {
                    *total = total.wrapping_add(*count);
                }
            }
            &merged
        }
    };
    let max_count = if kmer_len > 9 {
        u64::from(u32::MAX)
    } else {
        u64::MAX
    };
    let cutoff_max = params.cutoff_max.min(max_count);
    let counter_max = params.counter_max.min(max_count);
    let cutoff_min = params.cutoff_min.min(u64::from(u32::MAX)) as u32;
    let n_kmers = counts.buf.iter().filter(|&&count| count != 0).count() as u64;
    let mut lut_prefix_len = 0;
    if params.output_file_type == OutputFileType::Kmc {
        let counter_size = u64::from(calc_counter_size(cutoff_max, counter_max));
        let mut best_mem_amount = 1u64 << 62;
        for prefix in 1..16 {
            let suffix_len = kmer_len.saturating_sub(prefix);
            if suffix_len % 4 != 0 {
                continue;
            }
            let suffix_memory = n_kmers * (u64::from(suffix_len / 4) + counter_size);
            let lut_memory = (1u64 << (2 * prefix)) * 8;
            if suffix_memory + lut_memory < best_mem_amount {
                lut_prefix_len = prefix;
                best_mem_amount = suffix_memory + lut_memory;
            }
        }
    }

    let mut completer = csmall_kcompleter_csmall_kcompleter(
        lut_prefix_len,
        cutoff_max,
        cutoff_min,
        counter_max,
        kmc.both_strands,
        kmer_len,
        params.without_output || params.output_file_name.is_empty(),
        kmc.small_k_memory,
        params.output_file_name.clone(),
        match params.output_file_type {
            OutputFileType::Kmc => OutputType::KMC,
            OutputFileType::Kff => OutputType::KFF,
        },
    );
    if !csmall_kcompleter_complete(&mut completer, counts)? {
        return Err(format!(
            "Cannot write database: {}",
            params.output_file_name
        ));
    }
    let (n_unique_kmers, n_below_cutoff_min, n_above_cutoff_max) =
        csmall_kcompleter_get_total(&completer);
    Ok(stage2_results {
        time: start.elapsed().as_secs_f64(),
        n_unique_kmers,
        n_below_cutoff_min,
        n_above_cutoff_max,
        n_total_kmers: kmc
            .small_k
            .iter()
            .map(|worker| cwsmall_ksplitter_counter_type_get_total(worker).1)
            .sum(),
        ..Default::default()
    })
}

#[doc = "Original function: CKMC<SIZE>::SetParamsStage1 (KMC/kmc_core/kmc.h:125)"]
fn ckmc_set_params_stage1(kmc: &mut ckmc, params: &stage1_params) -> Result<(), String> {
    kmc.stage1_was_called = false;
    kmc.selected_kmer_len = Some(params.kmer_len);
    kmc.small_k.clear();
    kmc.both_strands = params.canonical_kmers;
    kmc.bin_storage = None;
    kmc.only_estimating_histogram = false;
    kmc.verbose = params.verbose_logger_set;
    if !(MIN_K..=MAX_K).contains(&params.kmer_len) {
        return Err("Running stage 1 failed".to_string());
    }
    if params.estimate_histogram_cfg != EstimateHistogramCfg::DontEstimate
        && !params.canonical_kmers
    {
        return Err("k-mer histogram estimation possible only for canonical k-mers".to_string());
    }
    Ok(())
}

#[doc = "Original function: CKMC<SIZE>::ProcessStage1 (KMC/kmc_core/kmc.h:1804)"]
fn ckmc_process_stage1(kmc: &mut ckmc, params: &stage1_params) -> Result<stage1_results, String> {
    ckmc_process_stage1_impl(kmc, params)
}

#[doc = "Original function: CKMC<SIZE>::ProcessStage2 (KMC/kmc_core/kmc.h:1817)"]
fn ckmc_process_stage2(kmc: &ckmc, params: &stage2_params) -> Result<stage2_results, String> {
    ckmc_process_stage2_impl(kmc, params)
}

#[doc = "Original function: CKMC<SIZE>::ProcessStage1_impl (KMC/kmc_core/kmc.h:1206)"]
pub fn ckmc_process_stage1_impl(
    kmc: &mut ckmc,
    stage1_params: &stage1_params,
) -> Result<stage1_results, String> {
    ckmc_set_params_stage1(kmc, stage1_params)?;
    if stage1_params.estimate_histogram_cfg == EstimateHistogramCfg::OnlyEstimate {
        let results = ckmc_process_only_estimate_histogram(stage1_params)?;
        kmc.only_estimating_histogram = true;
        kmc.stage1_was_called = true;
        kmc.last_stage1_results = results.clone();
        return Ok(results);
    }
    let small_k_memory = ckmc_adjust_memory_limits_small_k(stage1_params)?;
    if let Some(small_k_memory) = small_k_memory {
        let results = ckmc_process_small_k_optimization_stage1(kmc, stage1_params, small_k_memory)?;
        kmc.stage1_was_called = true;
        kmc.last_stage1_results = results.clone();
        return Ok(results);
    }
    let start = Instant::now();
    let file_type = stage1_params.input_file_type.into();
    let layout = ckmc_adjust_memory_limits(stage1_params)?;
    ckmc_show_settings_stage1(stage1_params, &layout);
    let mapper = ckmc_build_signature_mapping(stage1_params, file_type, layout.fastq_buffer_size)?;
    let symbols_in_last_word = stage1_params.kmer_len % 32;
    let max_x = if symbols_in_last_word == 0 {
        0
    } else {
        (31 - symbols_in_last_word).min(3)
    };
    let mut storage = ckmc_bin_storage {
        mapper,
        bins: vec![Vec::new(); stage1_params.n_bins as usize],
        expander_parts: vec![Vec::new(); stage1_params.n_bins as usize],
        tmp_dir: None,
        desc: cbin_desc_cbin_desc(stage1_params.kmer_len, stage1_params.n_bins),
        both_strands: stage1_params.canonical_kmers,
        max_x,
    };
    if !stage1_params.ram_only_mode {
        static NEXT_RUN: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        loop {
            let id = NEXT_RUN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let path = std::path::Path::new(&stage1_params.tmp_path)
                .join(format!(".kmc-{}-{id}", std::process::id()));
            match std::fs::create_dir(&path) {
                Ok(()) => {
                    storage.tmp_dir = Some(path);
                    break;
                }
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(format!("{}: {error}", path.display())),
            }
        }
    }

    let mut results = stage1_results::default();
    let estimator_config =
        if stage1_params.estimate_histogram_cfg == EstimateHistogramCfg::EstimateAndCountKmers {
            let size = cbinary_files_reader_get_predicted_size(stage1_params)?;
            Some(if size < 50_000_000_000 { 7 } else { 11 })
        } else {
            None
        };
    use std::sync::{mpsc::sync_channel, Arc, Mutex};

    // Queue items own at most one collector buffer each. Reserve these bytes
    // and one in-flight part before assigning the rest to the disk storer.
    let bin_part_bytes = u64::from(layout.bin_part_size);
    let bin_queue_capacity = (layout.splitters * 8)
        .min((layout.storer_memory / (4 * bin_part_bytes)) as usize)
        .max(1);
    let part_pool = Arc::new(ckmc_bin_part_pool {
        free: Mutex::new(Vec::new()),
        part_size: layout.bin_part_size as usize,
        limit: bin_queue_capacity,
    });
    let disk_buffer_budget = layout.storer_memory
        - (bin_queue_capacity as u64 + part_pool.limit as u64 + 1) * bin_part_bytes;
    let working_directory = storage.tmp_dir.as_ref().map_or_else(
        || stage1_params.tmp_path.clone(),
        |path| path.to_string_lossy().into_owned(),
    );
    let mut storer = ckmer_bin_storer_ckmer_bin_storer(
        working_directory,
        stage1_params.n_bins as usize,
        disk_buffer_budget,
        (2 * disk_buffer_budget / u64::from(stage1_params.n_bins)).max(1),
    );
    let desc = Arc::new(Mutex::new(std::mem::take(&mut storage.desc)));
    storer.bd = Some(Arc::clone(&desc));
    storer.pmm_bins = Some(Arc::clone(&part_pool));
    storer.tmp_files_owner.lock().unwrap().memory_mode = stage1_params.ram_only_mode;
    let mut storer = cwkmer_bin_storer_try_construct(storer)?;
    let mapper = storage.mapper.clone();
    let (missing, workers) = std::thread::scope(|scope| {
        // The layout reserves input buffers beyond the reader and worker slots.
        let (part_tx, part_rx) = sync_channel(layout.readers as usize + 1);
        let part_rx = Arc::new(Mutex::new(part_rx));
        let (bin_tx, bin_rx) = sync_channel(bin_queue_capacity);
        let mut workers = Vec::with_capacity(layout.splitters);
        for _ in 0..layout.splitters {
            let part_rx = Arc::clone(&part_rx);
            let bin_tx = bin_tx.clone();
            let mapper = &mapper;
            let layout = &layout;
            let part_pool = &part_pool;
            let desc = &desc;
            workers.push(scope.spawn(move || {
                let mut parts = std::iter::from_fn(|| part_rx.lock().ok()?.recv().ok());
                let Some(first) = parts.next() else {
                    return Ok(None);
                };
                let mut splitter = csplitter_csplitter(
                    file_type,
                    stage1_params.canonical_kmers,
                    stage1_params.kmer_len,
                    stage1_params.signature_len,
                    stage1_params.homopolymer_compressed,
                    ((1 << 16) + 1) * 8,
                );
                splitter.nt_hash_estimator = estimator_config.map(|s| {
                    crate::nthash::cnt_hash_estimator_cnt_hash_estimator(
                        stage1_params.kmer_len,
                        s,
                        27,
                    )
                });
                csplitter_init_bins(&mut splitter, stage1_params.n_bins, layout.bin_part_size);
                splitter.s_mapper = mapper.clone();
                for bin in &mut splitter.bins {
                    bin.max_x = max_x;
                    bin.pmm_bins = Some(Arc::clone(part_pool));
                    bin.bin_part_queue = Some(bin_tx.clone());
                    bin.bd = Some(Arc::clone(desc));
                }
                let mut worker = cwsplitter_cwsplitter(Vec::new(), splitter);
                cwsplitter_operator_from_queue(&mut worker, std::iter::once(first).chain(parts))?;
                let reads = cwsplitter_get_total(&worker);
                Ok::<_, String>(Some((reads, worker.spl.nt_hash_estimator.take())))
            }));
        }
        drop(part_rx);
        drop(bin_tx);
        let reader = scope.spawn(move || {
            cbinary_files_readers_process(
                stage1_params,
                file_type,
                layout.fastq_buffer_size,
                layout.binary_reader_memory,
                layout.readers,
                None,
                &part_tx,
            )
        });

        let stored = cwkmer_bin_storer_operator_from_queue(&mut storer, bin_rx);
        let missing = reader
            .join()
            .map_err(|_| "KMC input reader thread failed".to_string());
        let workers: Vec<_> = workers
            .into_iter()
            .map(|worker| {
                worker
                    .join()
                    .map_err(|_| "KMC splitting thread failed".to_string())
                    .and_then(|r| r)
            })
            .collect();
        stored?;
        Ok::<_, String>((
            missing??,
            workers.into_iter().collect::<Result<Vec<_>, _>>()?,
        ))
    })?;
    let cwkmer_bin_storer { kbs: mut storer } = storer;
    storer.bd = None;
    storage.desc = Arc::try_unwrap(desc).unwrap().into_inner().unwrap();
    storage.expander_parts = storer.epd.data;
    let files = std::mem::take(&mut storer.tmp_files_owner.lock().unwrap().files);
    for (bin, file) in storage.bins.iter_mut().zip(files) {
        if let Some(mut file) = file {
            *bin = file.container.pop().unwrap_or_default();
        }
    }

    let mut combined_estimator = None;
    for (reads, estimator) in workers.into_iter().flatten() {
        results.n_seqences += reads;
        if let Some(worker_estimator) = estimator {
            if let Some(total) = &mut combined_estimator {
                crate::nthash::cnt_hash_estimator_merge(total, worker_estimator);
            } else {
                combined_estimator = Some(worker_estimator);
            }
        }
    }
    for bin in storage.desc.m.values() {
        results.tmp_size += bin.size as u64;
        results.n_total_super_kmers += bin.n_super_kmers;
    }
    let combined_estimator = combined_estimator.or_else(|| {
        estimator_config.map(|s| {
            crate::nthash::cnt_hash_estimator_cnt_hash_estimator(stage1_params.kmer_len, s, 27)
        })
    });
    if let Some(estimator) = combined_estimator {
        crate::nthash::cnt_hash_estimator_estimate_histogram(
            &estimator,
            &mut results.estimated_histogram,
        );
    }
    ckmc_check_and_report_missing_eols(missing);
    results.time = start.elapsed().as_secs_f64();
    kmc.bin_storage = Some(std::sync::Arc::new(storage));
    kmc.stage1_was_called = true;
    kmc.last_stage1_results = results.clone();
    Ok(results)
}

#[doc = "Original function: CKMC<SIZE>::ProcessOnlyEstimateHistogram (KMC/kmc_core/kmc.h:1079)"]
pub fn ckmc_process_only_estimate_histogram(
    params: &stage1_params,
) -> Result<stage1_results, String> {
    let start = Instant::now();
    let file_type = params.input_file_type.into();
    let predicted_size = cbinary_files_reader_get_predicted_size(params)?;
    let s = if predicted_size < 50_000_000_000 {
        7
    } else {
        11
    };
    let (part_size, binary_memory) = ckmc_adjust_memory_limits_for_only_estimate(params)?;
    let (readers, splitters) = ckmc_set_threads_1_stage(params)?;
    let (missing, counts) = ckmc_split_input_parts(
        params,
        file_type,
        part_size,
        binary_memory,
        readers,
        splitters,
        None,
        |parts| {
            let mut splitter = csplitter_csplitter(
                file_type,
                params.canonical_kmers,
                params.kmer_len,
                params.signature_len,
                params.homopolymer_compressed,
                ((1 << 16) + 1) * 8,
            );
            splitter.nt_hash_estimator = Some(
                crate::nthash::cnt_hash_estimator_cnt_hash_estimator(params.kmer_len, s, 27),
            );
            let mut worker =
                cwestimate_only_splitter_cwestimate_only_splitter(Vec::new(), splitter);
            cwestimate_only_splitter_consume_parts(&mut worker, parts);
            (
                cwestimate_only_splitter_get_total(&worker),
                worker.spl.nt_hash_estimator.take().unwrap(),
            )
        },
    )?;
    ckmc_check_and_report_missing_eols(missing);
    let mut estimated_histogram = Vec::new();
    let mut n_seqences = 0;
    let mut combined = None;
    for (reads, estimator) in counts {
        n_seqences += reads;
        if let Some(total) = &mut combined {
            crate::nthash::cnt_hash_estimator_merge(total, estimator);
        } else {
            combined = Some(estimator);
        }
    }
    let combined = combined.unwrap_or_else(|| {
        crate::nthash::cnt_hash_estimator_cnt_hash_estimator(params.kmer_len, s, 27)
    });
    crate::nthash::cnt_hash_estimator_estimate_histogram(&combined, &mut estimated_histogram);
    Ok(stage1_results {
        time: start.elapsed().as_secs_f64(),
        n_seqences,
        estimated_histogram,
        ..Default::default()
    })
}

#[doc = "Original function: RunStage2 (KMC/kmc_core/kmc_runner.cpp:420)"]
pub fn run_stage2(
    runner_impl: &runner_impl,
    stage2_params: &stage2_params,
) -> Result<stage2_results, String> {
    let app = runner_impl
        .app
        .as_ref()
        .ok_or_else(|| "Cannot run stage 2 when stage 1 was not run".to_string())?;
    process_stage2(app, stage2_params)
}

#[doc = "Original function: CKMC<SIZE>::SetParamsStage2 (KMC/kmc_core/kmc.h:189)"]
fn ckmc_set_params_stage2(kmer_len: u32, params: &stage2_params) -> stage2_params {
    let mut params = params.clone();
    if kmer_len > 9 {
        let max_count = u64::from(u32::MAX);
        if params.cutoff_max > max_count {
            eprintln!("Warning: for k > 9 maximum value of cutoff_max is {max_count}");
            params.cutoff_max = max_count;
        }
        if params.counter_max > max_count {
            eprintln!("Warning: for k > 9 maximum value of counter_max is {max_count}");
            params.counter_max = max_count;
        }
    }
    if params.counter_max == 1 {
        eprintln!("Warning: using counter_max == 1 will cause not storying counters in KMC output file, all counters will be assumed to be 1. This is experimental and is not currently supported in kmc_tools. Will be implemented soon.");
    }
    params
}

#[doc = "Original function: CKMC<SIZE>::SetThreads2Stage (KMC/kmc_core/kmc.h:297)"]
fn ckmc_set_threads_2_stage(params: &stage2_params) -> u32 {
    params.n_threads.max(1)
}

#[doc = "Original function: CKMC<SIZE>::SetThreadsStrictMemoryMode (KMC/kmc_core/kmc.h:302)"]
fn ckmc_set_threads_strict_memory_mode(params: &stage2_params) -> (u32, u32, u32) {
    let (sorting, uncompactors, mergers) = (
        params.strict_memory_nsorting_threads_per_sorters,
        params.strict_memory_nuncompactors.max(1),
        params.strict_memory_nmergers.max(1),
    );
    let sorting = if sorting == 0 {
        ckmc_set_threads_2_stage(params)
    } else {
        sorting
    };
    (sorting, uncompactors, mergers)
}

#[doc = "Original function: CKMC<SIZE>::AdjustMemoryLimitsStage2 (KMC/kmc_core/kmc.h:370)"]
fn ckmc_adjust_memory_limits_stage2(params: &stage2_params, words: u32) -> u64 {
    let widths = [0, 32, 16, 16, 8, 8, 4, 8, 4];
    let per_radix_buffer = (256 * widths[words as usize] + 256) * u64::from(words) * 8;
    let radix_buffers = per_radix_buffer * u64::from(ckmc_set_threads_2_stage(params)) * 8;
    let max_memory = u64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000;
    max_memory.saturating_sub(radix_buffers)
}

#[doc = "Original function: CKMC<SIZE>::AdjustMemoryLimitsStrictMemoryMode (KMC/kmc_core/kmc.h:318)"]
fn ckmc_adjust_memory_limits_strict_memory_mode(
    params: &stage2_params,
    uncompactors: u32,
    mergers: u32,
) -> Result<u64, String> {
    let max_memory = u64::from(params.max_ram_gb.clamp(MIN_MEM, 1024)) * 1_000_000_000;
    let input_and_expansion = (1u64 << 26) * (u64::from(uncompactors) + 1) * 2;
    let output_suffixes = (1u64 << 25) * 2;
    let output_lut = (1u64 << 24) * 8 * 2;
    let merger = (1u64 << 24) * (u64::from(mergers) + 1) * 2;
    let sub_bins = (1u64 << 24) * 3 * u64::from(mergers) * 2;
    max_memory
        .checked_sub(input_and_expansion + output_suffixes + output_lut + merger + sub_bins)
        .filter(|&memory| memory != 0)
        .ok_or_else(|| "Cannot adjust memory for oversized k-mer bins".to_string())
}

// SortFunction selection inside CKMC<SIZE>::ProcessStage2_impl (kmc.h:1521).
fn ckmc_stage2_sort_function() -> Result<radix_sort_function, String> {
    #[cfg(target_arch = "aarch64")]
    {
        Ok(radix_sort_function::Neon)
    }
    #[cfg(all(target_arch = "x86_64", not(target_vendor = "apple")))]
    {
        let is_xeon = ccpu_info_get_brand().to_ascii_lowercase().contains("xeon");
        let is_intel = ccpu_info_get_vendor() == "GenuineIntel";
        let avx = ccpu_info_avx_enabled() && std::arch::is_x86_feature_detected!("avx");
        if is_xeon || (is_intel && avx) {
            if ccpu_info_avx2_enabled() && std::arch::is_x86_feature_detected!("avx2") {
                Ok(radix_sort_function::Avx2)
            } else if avx {
                Ok(radix_sort_function::Avx)
            } else if ccpu_info_sse41_enabled() {
                Ok(radix_sort_function::Sse41)
            } else if ccpu_info_sse2_enabled() {
                Ok(radix_sort_function::Sse2)
            } else {
                Err("At least SSE2 must be supported".to_string())
            }
        } else {
            Ok(radix_sort_function::Portable)
        }
    }
    #[cfg(not(any(
        target_arch = "aarch64",
        all(target_arch = "x86_64", not(target_vendor = "apple"))
    )))]
    {
        Ok(radix_sort_function::Portable)
    }
}

#[doc = "Original function: CKMC<SIZE>::ProcessStage2_impl (KMC/kmc_core/kmc.h:1408)"]
pub fn ckmc_process_stage2_impl(
    kmc: &ckmc,
    stage2_params: &stage2_params,
) -> Result<stage2_results, String> {
    if !kmc.stage1_was_called {
        return Err("Cannot run stage 2 when stage 1 was not run".to_string());
    }
    let kmer_len = kmc.selected_kmer_len.unwrap_or(MIN_K);
    let params = ckmc_set_params_stage2(kmer_len, stage2_params);
    let stage2_params = &params;
    if kmc.only_estimating_histogram {
        return Ok(stage2_results::default());
    }
    if kmc.last_stage1_results.was_small_kopt_used {
        return ckmc_process_small_k_optimization_stage2(kmc, stage2_params);
    }
    let storage = kmc.bin_storage.as_ref().ok_or("Missing k-mer bins")?;
    let start = Instant::now();
    let cutoff_max = stage2_params.cutoff_max.min(u64::from(u32::MAX));
    let counter_max = stage2_params.counter_max.min(u64::from(u32::MAX));
    let cutoff_min = stage2_params.cutoff_min.min(u64::from(u32::MAX)) as u32;
    let mut lut_prefix_len = 0;
    if stage2_params.output_file_type == OutputFileType::Kmc {
        let histogram = &kmc.last_stage1_results.estimated_histogram;
        let estimated_unique = if histogram.is_empty() {
            4 * kmc.last_stage1_results.n_seqences
        } else {
            let from = (cutoff_min as usize).min(histogram.len());
            let to = ((cutoff_max + 1) as usize).min(histogram.len());
            histogram.get(from..to).unwrap_or_default().iter().sum()
        };
        let mut best_memory = 1u64 << 62;
        for prefix in 2..16 {
            if prefix > kmer_len || (kmer_len - prefix) % 4 != 0 {
                continue;
            }
            let suffix_memory = estimated_unique * u64::from(kmer_len - prefix) / 4;
            let lut_memory = u64::from(storage.mapper.n_bins) * (1u64 << (2 * prefix)) * 8;
            if suffix_memory + lut_memory < best_memory {
                lut_prefix_len = prefix;
                best_memory = suffix_memory + lut_memory;
            }
        }
    }
    let mut completer = ckmer_bin_completer_ckmer_bin_completer(
        stage2_params.output_file_name.clone(),
        kmer_len as i32,
        storage.mapper.signature_len as i32,
        cutoff_min,
        cutoff_max,
        counter_max,
        lut_prefix_len,
        storage.both_strands,
        stage2_params.without_output || stage2_params.output_file_name.is_empty(),
        false,
        kmer_len.div_ceil(32) * 8,
        match stage2_params.output_file_type {
            OutputFileType::Kmc => OutputType::KMC,
            OutputFileType::Kff => OutputType::KFF,
        },
    );
    completer.s_mapper = storage.mapper.clone();
    let threads = ckmc_set_threads_2_stage(stage2_params) as usize;
    let words = kmer_len.div_ceil(32);
    let memory_limit = ckmc_adjust_memory_limits_stage2(stage2_params, words);
    let sort_function = ckmc_stage2_sort_function()?;
    if matches!(
        sort_function,
        radix_sort_function::Portable | radix_sort_function::Neon
    ) {
        csmall_sort_adjust_stage2(words);
    }
    let mut sort_records = 0u64;
    for bin in storage.desc.m.values() {
        sort_records += if storage.max_x == 0 {
            bin.n_rec
        } else {
            bin.n_plus_x_recs
        };
    }
    let upstream_sort_memory = memory_limit.min(
        sort_records
            .saturating_mul(16 * u64::from(words))
            .max(16 << 20),
    );
    ckmc_show_settings_stage2(stage2_params, upstream_sort_memory, kmc.verbose);
    let memory_bins = cmemory_bins_cmemory_bins(
        upstream_sort_memory as i64,
        storage.mapper.n_bins,
        stage2_params.strict_memory_mode,
        threads as u32,
    );
    let pool_size = cmemory_bins_get_total_size(&memory_bins).max(0) as u64;
    let bins = cbin_desc_get_sorted_req_sizes(
        &storage.desc,
        storage.max_x,
        u64::from(words) * 8,
        cutoff_min,
        cutoff_max as i64,
        counter_max as i64,
        lut_prefix_len,
    );

    let mut oversized = ctoo_large_bins_queue_ctoo_large_bins_queue();
    let mut regular = Vec::new();
    let sizing_sorter = ckmer_bin_sorter_ckmer_bin_sorter(storage, &completer, 1, sort_function);
    for (id, req_size) in bins {
        let layout = cmemory_bins_layout::from_bin(&storage.desc.m[&id], &sizing_sorter);
        if stage2_params.strict_memory_mode && layout.total as u64 > pool_size {
            ctoo_large_bins_queue_insert(&mut oversized, id);
        } else {
            regular.push(bin_sorting_job {
                id: id as usize,
                layout,
                upstream_size: req_size,
            });
        }
    }
    ckmer_bin_sorters_process(
        storage,
        &regular,
        threads,
        pool_size as usize,
        sort_function,
        stage2_params.strict_memory_mode,
        &mut completer,
    )?;
    let stage2_time = start.elapsed().as_secs_f64();
    let strict_start = Instant::now();
    let mut tmp_size_strict_memory = 0;
    let mut max_strict_disk = 0;
    if !ctoo_large_bins_queue_empty(&oversized) {
        let (sorting_threads, uncompactors, mergers) =
            ckmc_set_threads_strict_memory_mode(stage2_params);
        let memory =
            ckmc_adjust_memory_limits_strict_memory_mode(stage2_params, uncompactors, mergers)?;
        (tmp_size_strict_memory, max_strict_disk) = ckmc_process_oversized_bins(
            storage,
            oversized,
            kmer_len,
            memory,
            sorting_threads,
            uncompactors,
            mergers,
            sort_function,
            &mut completer,
        )?;
    } else {
        ckmer_bin_completer_process_bins_second_stage(&mut completer)?;
    }
    let time_strict_mem = if stage2_params.strict_memory_mode {
        strict_start.elapsed().as_secs_f64()
    } else {
        0.0
    };
    if let Some(mut writer) = completer.kff_writer.take() {
        ckffwriter_destructor_ckffwriter(&mut writer)?;
    }
    let (n_unique_kmers, n_below_cutoff_min, n_above_cutoff_max, n_total_kmers) =
        ckmer_bin_completer_get_total(&completer);
    Ok(stage2_results {
        time: if stage2_params.strict_memory_mode {
            stage2_time
        } else {
            start.elapsed().as_secs_f64()
        },
        time_strict_mem,
        tmp_size_strict_memory,
        max_disk_usage: if storage.tmp_dir.is_some() {
            kmc.last_stage1_results.tmp_size + max_strict_disk
        } else {
            0
        },
        n_unique_kmers,
        n_below_cutoff_min,
        n_above_cutoff_max,
        n_total_kmers,
        ..Default::default()
    })
}

const MEMORY_BINS_ALIGNMENT: usize = 256;

#[derive(Clone, Copy, Debug)]
struct cmemory_bins_layout {
    file: usize,
    records: usize,
    keys: usize,
    counters: usize,
    suffixes: usize,
    lut: usize,
    second: usize,
    total: usize,
    even_passes: bool,
}

impl cmemory_bins_layout {
    fn new(
        file: usize,
        records: usize,
        keys: usize,
        counters: usize,
        suffixes: usize,
        lut: usize,
        passes: u32,
    ) -> Self {
        let align = |n: usize| n.div_ceil(MEMORY_BINS_ALIGNMENT) * MEMORY_BINS_ALIGNMENT;
        let (file_bytes, keys_bytes, counter_bytes, output_bytes) = (
            align(file),
            align(keys),
            align(counters),
            align(suffixes) + align(lut),
        );
        let even_passes = passes % 2 == 0;
        let first = keys_bytes + counter_bytes;
        let second = if even_passes {
            first
        } else {
            first.max(file_bytes)
        };
        let tail = if even_passes {
            file_bytes.max(keys_bytes).max(output_bytes)
        } else {
            keys_bytes.max(output_bytes)
        };
        Self {
            file,
            records,
            keys,
            counters,
            suffixes,
            lut,
            second,
            total: (second + tail).max(MEMORY_BINS_ALIGNMENT),
            even_passes,
        }
    }

    fn from_bin(entry: &desc_t, sorter: &ckmer_bin_sorter) -> Self {
        let k = sorter.kmer_len;
        let records = if sorter.max_x == 0 {
            entry.n_rec
        } else {
            entry.n_plus_x_recs
        } as usize;
        let keys = records * k.div_ceil(32) as usize * size_of::<u64>();
        let counters = if sorter.max_x == 0 {
            0
        } else {
            records
                * if records > u32::MAX as usize {
                    size_of::<u64>()
                } else {
                    size_of::<u32>()
                }
        };
        let output = kmer_bin_output_layout::new(sorter);
        let suffixes = ((entry.n_rec + 1) / u64::from(sorter.cutoff_min.max(1))) as usize
            * (output.kmer_bytes + output.counter_bytes);
        let lut = if sorter.output_type == OutputType::KMC {
            (1usize << (2 * sorter.lut_prefix_len)) * size_of::<u64>()
        } else {
            0
        };
        let passes = (k + sorter.max_x + u32::from(sorter.max_x != 0)).div_ceil(4);
        Self::new(
            entry.size as usize,
            records,
            keys,
            counters,
            suffixes,
            lut,
            passes,
        )
    }

    fn input_offset(self) -> usize {
        if self.even_passes {
            self.second
        } else {
            0
        }
    }

    fn counters_offset(self) -> usize {
        self.keys.div_ceil(MEMORY_BINS_ALIGNMENT) * MEMORY_BINS_ALIGNMENT
    }

    fn lut_offset(self) -> usize {
        self.second + self.suffixes.div_ceil(MEMORY_BINS_ALIGNMENT) * MEMORY_BINS_ALIGNMENT
    }
}

struct bin_sorting_job {
    id: usize,
    layout: cmemory_bins_layout,
    upstream_size: i64,
}

// The backing bytes are zero-initialized. A lease is the only mutable owner
// of its range; sorted keys can later share the range with the output reader.
struct cmemory_bins_allocation {
    raw: std::ptr::NonNull<u8>,
    ptr: std::ptr::NonNull<u8>,
    layout: std::alloc::Layout,
    bytes: usize,
}

// The pointer is owned by the allocation and accessed through exclusive
// range leases or under the allocator lock.
unsafe impl Send for cmemory_bins_allocation {}

impl cmemory_bins_allocation {
    #[doc = "Original function: CMemoryBins::prepare (KMC/kmc_core/queues.h:1117)"]
    fn prepare(bytes: usize, threads: u32) -> Result<Self, String> {
        let bytes = bytes.max(MEMORY_BINS_ALIGNMENT);
        let padded = bytes
            .checked_add(MEMORY_BINS_ALIGNMENT - 1)
            .ok_or("KMC bin allocation is too large")?;
        // Use the ordinary zeroed allocation path so large allocations can
        // use demand-zero pages. Align the usable address inside the block.
        let layout = std::alloc::Layout::from_size_align(padded, align_of::<usize>())
            .map_err(|error| error.to_string())?;
        let raw = std::ptr::NonNull::new(unsafe { std::alloc::alloc_zeroed(layout) })
            .ok_or_else(|| format!("Cannot allocate {} bytes for KMC bins", layout.size()))?;
        let offset = raw.as_ptr().align_offset(MEMORY_BINS_ALIGNMENT);
        let ptr = unsafe { std::ptr::NonNull::new_unchecked(raw.as_ptr().add(offset)) };
        let mut allocation = Self {
            raw,
            ptr,
            layout,
            bytes,
        };
        allocation.parallel_memory_init(threads);
        Ok(allocation)
    }

    #[doc = "Original function: CMemoryBins::parallel_memory_init (KMC/kmc_core/queues.h:1104)"]
    fn parallel_memory_init(&mut self, threads: u32) {
        let bytes = unsafe { std::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.bytes) };
        let stride = 1 << 20;
        let parts = bytes.len().div_ceil(stride).min(threads.max(1) as usize);
        let part_size = bytes.len().div_ceil(parts * stride) * stride;
        std::thread::scope(|scope| {
            let chunks = bytes.chunks_mut(part_size);
            let touch = |chunk: &mut [u8]| {
                for byte in chunk.iter_mut().step_by(stride) {
                    // Initial page placement must not be optimized away.
                    unsafe { std::ptr::write_volatile(byte, 0) };
                }
            };
            for chunk in chunks {
                scope.spawn(move || touch(chunk));
            }
        });
    }
}

impl Drop for cmemory_bins_allocation {
    #[doc = "Original function: CMemoryBins::release (KMC/kmc_core/queues.h:1135)"]
    fn drop(&mut self) {
        unsafe { std::alloc::dealloc(self.raw.as_ptr(), self.layout) };
    }
}

#[derive(Default)]
struct bin_sorting_budget_state {
    allocation: Option<cmemory_bins_allocation>,
    reserved: std::collections::BTreeMap<usize, usize>,
    cancelled: bool,
    sorters: Option<csorters_manager>,
}

impl bin_sorting_budget_state {
    fn first_fit(&self, len: usize) -> Option<usize> {
        let available = self.allocation.as_ref()?.bytes;
        let mut start = 0;
        for (&offset, &size) in &self.reserved {
            if len <= offset - start {
                return Some(start);
            }
            start = offset + size;
        }
        (len <= available - start).then_some(start)
    }
}

struct bin_sorting_budget {
    threads: u32,
    strict: bool,
    state: std::sync::Mutex<bin_sorting_budget_state>,
    changed: std::sync::Condvar,
    threads_changed: std::sync::Condvar,
}

impl bin_sorting_budget {
    #[doc = "Original function: CMemoryBins::init (KMC/kmc_core/queues.h:1258)"]
    fn init(
        &self,
        layout: cmemory_bins_layout,
    ) -> Result<Option<bin_sorting_reservation<'_>>, String> {
        let mut state = self.state.lock().unwrap();
        let file = (layout.file.div_ceil(MEMORY_BINS_ALIGNMENT) * MEMORY_BINS_ALIGNMENT)
            .max(MEMORY_BINS_ALIGNMENT);
        loop {
            if state.cancelled {
                return Ok(None);
            }
            let available = state.allocation.as_ref().unwrap().bytes;
            if layout.total > available && state.reserved.is_empty() && !self.strict {
                state.allocation = Some(cmemory_bins_allocation::prepare(
                    layout.total,
                    self.threads,
                )?);
            }
            let reservation = state
                .first_fit(layout.total)
                .map(|pos| (pos, layout.total, true))
                .or_else(|| state.first_fit(file).map(|pos| (pos, file, false)));
            if let Some((offset, bytes, full)) = reservation {
                state.reserved.insert(offset, bytes);
                let base = state.allocation.as_ref().unwrap().ptr;
                return Ok(Some(bin_sorting_reservation {
                    budget: self,
                    base,
                    offset,
                    bytes,
                    layout,
                    full,
                }));
            }
            state = self.changed.wait(state).unwrap();
        }
    }

    fn cancel(&self) {
        self.state.lock().unwrap().cancelled = true;
        self.changed.notify_all();
        self.threads_changed.notify_all();
    }

    fn claim_threads(&self, id: usize, default: u32) -> Option<bin_sorting_threads<'_>> {
        let mut state = self.state.lock().unwrap();
        loop {
            if state.cancelled {
                return None;
            }
            let Some(manager) = &mut state.sorters else {
                return Some(bin_sorting_threads {
                    budget: None,
                    id,
                    count: default,
                });
            };
            if let Some(count) = csorters_manager_reserve_threads(manager, id) {
                return Some(bin_sorting_threads {
                    budget: Some(self),
                    id,
                    count: count as u32,
                });
            }
            state = self.threads_changed.wait(state).unwrap();
        }
    }
}

struct bin_sorting_threads<'a> {
    budget: Option<&'a bin_sorting_budget>,
    id: usize,
    count: u32,
}

impl Drop for bin_sorting_threads<'_> {
    fn drop(&mut self) {
        if let Some(budget) = self.budget {
            let mut state = budget.state.lock().unwrap();
            csorters_manager_return_threads(
                state.sorters.as_mut().unwrap(),
                self.count,
                self.id as u32,
            );
            budget.threads_changed.notify_all();
        }
    }
}

struct bin_sorting_reservation<'a> {
    budget: &'a bin_sorting_budget,
    base: std::ptr::NonNull<u8>,
    offset: usize,
    bytes: usize,
    layout: cmemory_bins_layout,
    full: bool,
}

// Only this lease can access the reserved range. Relocation under the
// allocator lock is possible only while the reader holds the lease.
unsafe impl Send for bin_sorting_reservation<'_> {}

impl bin_sorting_reservation<'_> {
    #[doc = "Original function: CMemoryBins::extend (KMC/kmc_core/queues.h:1381)"]
    fn extend(&mut self) -> Result<bool, String> {
        if self.full {
            return Ok(true);
        }
        let mut state = self.budget.state.lock().unwrap();
        loop {
            if state.cancelled {
                return Ok(false);
            }
            let available = state.allocation.as_ref().unwrap().bytes;
            let next = state
                .reserved
                .range((
                    std::ops::Bound::Excluded(self.offset),
                    std::ops::Bound::Unbounded,
                ))
                .next()
                .map_or(available, |(&offset, _)| offset);
            let mut replacement = None;
            let position = if self.layout.total <= next - self.offset {
                Some(self.offset)
            } else if let Some(position) = state.first_fit(self.layout.total) {
                Some(position)
            } else if state.reserved.len() == 1 {
                if self.layout.total > available {
                    assert!(!self.budget.strict);
                    replacement = Some(cmemory_bins_allocation::prepare(
                        self.layout.total,
                        self.budget.threads,
                    )?);
                }
                Some(0)
            } else {
                None
            };
            if let Some(position) = position {
                let base = replacement
                    .as_ref()
                    .map_or(self.base, |allocation| allocation.ptr);
                // The old file is still in the file-only reservation. The
                // new range is disjoint from other leases and can overlap ours.
                unsafe {
                    std::ptr::copy(
                        self.base.as_ptr().add(self.offset),
                        base.as_ptr().add(position + self.layout.input_offset()),
                        self.layout.file,
                    );
                }
                if let Some(allocation) = replacement {
                    state.allocation = Some(allocation);
                }
                state.reserved.remove(&self.offset);
                state.reserved.insert(position, self.layout.total);
                self.offset = position;
                self.base = base;
                self.bytes = self.layout.total;
                self.full = true;
                return Ok(true);
            }
            state = self.budget.changed.wait(state).unwrap();
        }
    }

    #[doc = "Original function: CMemoryBins::reserve (KMC/kmc_core/queues.h:1538)"]
    fn reserve(&mut self) -> &mut [u8] {
        // The reservation is live and initialized. The lifetime of the
        // mutable slice prevents relocation or another view of this lease.
        unsafe { std::slice::from_raw_parts_mut(self.base.as_ptr().add(self.offset), self.bytes) }
    }

    fn file_mut(&mut self) -> &mut [u8] {
        let start = if self.full {
            self.layout.input_offset()
        } else {
            0
        };
        let end = start + self.layout.file;
        &mut self.reserve()[start..end]
    }
}

impl Drop for bin_sorting_reservation<'_> {
    #[doc = "Original function: CMemoryBins::free (KMC/kmc_core/queues.h:1556)"]
    fn drop(&mut self) {
        let mut state = self.budget.state.lock().unwrap();
        let size = state.reserved.remove(&self.offset);
        debug_assert_eq!(size, Some(self.bytes));
        self.budget.changed.notify_all();
    }
}

fn ckmer_bin_sorters_process(
    storage: &ckmc_bin_storage,
    bins: &[bin_sorting_job],
    threads: usize,
    pool_size: usize,
    sort_function: radix_sort_function,
    strict: bool,
    completer: &mut ckmer_bin_completer,
) -> Result<(), String> {
    use std::sync::{mpsc::channel, Arc, Mutex};

    let workers = threads.min(bins.len()).max(1);
    let internal_threads = 1;
    let sorter =
        ckmer_bin_sorter_ckmer_bin_sorter(storage, completer, internal_threads, sort_function);
    let sorters = (threads > 1)
        .then(|| {
            let sizes: Vec<_> = bins
                .iter()
                .map(|bin| (bin.id as i32, bin.upstream_size))
                .collect();
            let largest = sizes.first().map_or(0, |(_, size)| *size);
            let pool_size = if !strict {
                (pool_size as i64).max(largest)
            } else {
                pool_size as i64
            };
            csorters_manager_csorters_manager(
                storage.mapper.n_bins,
                threads as u32,
                &cbin_queue_cbin_queue(0),
                pool_size,
                &sizes,
            )
        })
        .filter(|manager| {
            manager
                .n_sorters
                .iter()
                .any(|&sorters| sorters != 0 && sorters < manager.max_sorters)
        });
    let budget = bin_sorting_budget {
        threads: threads as u32,
        strict,
        state: Mutex::new(bin_sorting_budget_state {
            allocation: Some(cmemory_bins_allocation::prepare(pool_size, threads as u32)?),
            sorters,
            ..Default::default()
        }),
        changed: std::sync::Condvar::new(),
        threads_changed: std::sync::Condvar::new(),
    };
    let budget = &budget;
    std::thread::scope(|scope| {
        let (job_tx, job_rx) = channel();
        let job_rx = Arc::new(Mutex::new(job_rx));
        let (completed_tx, completed_rx) = channel();
        let reader_output = completed_tx.clone();
        let reader = scope.spawn(move || {
            cwkmer_bin_reader_operator(storage, bins, budget, job_tx, reader_output)
        });

        let mut sorters = Vec::with_capacity(workers);
        for _ in 0..workers {
            let input = Arc::clone(&job_rx);
            let output = completed_tx.clone();
            let sorter = sorter.clone();
            sorters.push(scope.spawn(move || {
                ckmer_bin_sorter_process_bins(sorter, storage, budget, &input, &output)
            }));
        }
        drop(job_rx);
        drop(completed_tx);

        let result = ckmer_bin_completer_process_bins_first_stage_from_queue(
            completer,
            &completed_rx,
            true,
            ckmer_bin_completer_complete_arena_bin,
        );
        if result.is_err() {
            budget.cancel();
        }
        drop(completed_rx);
        let mut worker_failed = reader.join().is_err();
        for sorter in sorters {
            worker_failed |= sorter.join().is_err();
        }
        result?;
        if worker_failed {
            return Err("KMC stage 2 worker failed".to_string());
        }
        Ok(())
    })
}

#[doc = "Original function: CKmerBinSorter<SIZE>::CKmerBinSorter (KMC/kmc_core/kb_sorter.h:165)"]
fn ckmer_bin_sorter_ckmer_bin_sorter(
    storage: &ckmc_bin_storage,
    completer: &ckmer_bin_completer,
    n_sorting_threads: u32,
    sort_function: radix_sort_function,
) -> ckmer_bin_sorter {
    ckmer_bin_sorter {
        kmer_len: completer.kmer_len as u32,
        max_x: storage.max_x,
        both_strands: storage.both_strands,
        lut_prefix_len: completer.lut_prefix_len,
        cutoff_min: completer.cutoff_min,
        cutoff_max: completer.cutoff_max,
        counter_max: completer.counter_max,
        without_output: completer.without_output,
        output_type: completer.output_type,
        n_sorting_threads,
        sort_function,
    }
}

fn ckmer_bin_sorter_expand_slice<K: bin_kmer>(
    data: &[u8],
    sorter: &ckmer_bin_sorter,
    output: &mut [K],
) -> Result<usize, String> {
    let mut slots = output.iter_mut();
    let mut count = 0;
    let emit = |key| {
        if let Some(slot) = slots.next() {
            *slot = key;
        }
        count += 1;
    };
    let k = sorter.kmer_len;
    match (sorter.max_x, sorter.both_strands) {
        (0, false) => ckmer_bin_sorter_expand_kmers_all_into(data, k, emit),
        (0, true) => ckmer_bin_sorter_expand_kmers_both_into(data, k, emit),
        (x, false) => ckmer_bin_sorter_expand_kxmers_all_into(data, k, x, emit),
        (x, true) => ckmer_bin_sorter_expand_kxmer_both_parallel_into(data, k, x, emit),
    }?;
    if count > output.len() {
        return Err("Expanded k-mer bin exceeds its descriptor".to_string());
    }
    Ok(count)
}

#[doc = "Original function: CExpandThread<SIZE>::operator() (KMC/kmc_core/kb_sorter.h:538)"]
fn cexpand_thread_operator_from_arena<'a, K: bin_kmer + 'a>(
    tasks: &std::sync::Mutex<impl Iterator<Item = (usize, (usize, usize), &'a mut [K])>>,
    data: &[u8],
    sorter: &ckmer_bin_sorter,
) -> Result<Vec<(usize, usize)>, String> {
    let mut filled_regions = Vec::new();
    loop {
        let task = tasks.lock().unwrap().next();
        let Some((offset, (start, end), output)) = task else {
            break;
        };
        let written = ckmer_bin_sorter_expand_slice(&data[start..end], sorter, output)?;
        filled_regions.push((offset, written));
    }
    Ok(filled_regions)
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ExpandKxmersBoth (KMC/kmc_core/kb_sorter.h:562)"]
fn ckmer_bin_sorter_expand_kxmers_both_into_arena<K: bin_kmer + Copy>(
    data: &[u8],
    sorter: &ckmer_bin_sorter,
    packs: &[(u64, u64)],
    output: &mut [K],
) -> Result<usize, String> {
    let workers = (sorter.n_sorting_threads as usize).min(packs.len());
    if workers < 2 {
        return ckmer_bin_sorter_expand_slice(data, sorter, output);
    }

    let mut queue = cexpander_pack_queue_cexpander_pack_queue(packs);
    let mut unassigned = &mut *output;
    let mut tasks = Vec::with_capacity(packs.len());
    while let Some((input, records)) = cexpander_pack_queue_pop(&mut queue) {
        let count = (records.end - records.start) as usize;
        if input.end > data.len() as u64 || count > unassigned.len() {
            return Err("Expander pack exceeds bin size".to_string());
        }
        let (part, remainder) = unassigned.split_at_mut(count);
        unassigned = remainder;
        tasks.push((
            records.start as usize,
            (input.start as usize, input.end as usize),
            part,
        ));
    }
    if queue.input_start != data.len() as u64 {
        return Err("Expander packs do not cover the bin".to_string());
    }

    let tasks = std::sync::Mutex::new(tasks.into_iter());
    let mut filled = std::thread::scope(|scope| {
        let handles: Vec<_> = (1..workers)
            .map(|_| scope.spawn(|| cexpand_thread_operator_from_arena(&tasks, data, sorter)))
            .collect();
        let mut filled = cexpand_thread_operator_from_arena(&tasks, data, sorter)?;
        for worker in handles {
            filled.extend(worker.join().map_err(|_| "KMC expander thread failed")??);
        }
        Ok::<_, String>(filled)
    })?;
    drop(tasks);
    Ok(ckmer_bin_sorter_remove_expander_gaps(output, &mut filled))
}

fn ckmer_bin_sorter_remove_expander_gaps<K: Copy>(
    output: &mut [K],
    filled: &mut Vec<(usize, usize)>,
) -> usize {
    filled.retain(|&(_, count)| count != 0);
    filled.sort_unstable_by_key(|&(offset, _)| offset);
    let records = filled.iter().map(|&(_, count)| count).sum();
    let Some(&(last_start, last_count)) = filled.last() else {
        return 0;
    };
    let mut next = 0;
    let mut gap = 0;
    let mut previous = filled.len() - 1;
    let mut back = last_start + last_count;
    while gap < records {
        while let Some(&(offset, count)) = filled.get(next) {
            if gap < offset {
                break;
            }
            gap = gap.max(offset + count);
            next += 1;
        }
        if gap >= records {
            break;
        }
        while back == filled[previous].0 {
            previous -= 1;
            back = filled[previous].0 + filled[previous].1;
        }
        back -= 1;
        debug_assert!(back >= records);
        output[gap] = output[back];
        gap += 1;
    }
    records
}

#[doc = "Original function: CKmerBinSorter<SIZE>::Expand (KMC/kmc_core/kb_sorter.h:728)"]
fn ckmer_bin_sorter_expand_into_arena<K: bin_kmer + Copy>(
    sorter: &ckmer_bin_sorter,
    data: &[u8],
    packs: &[(u64, u64)],
    output: &mut [K],
) -> Result<usize, String> {
    if sorter.max_x != 0 && sorter.both_strands {
        ckmer_bin_sorter_expand_kxmers_both_into_arena(data, sorter, packs, output)
    } else {
        ckmer_bin_sorter_expand_slice(data, sorter, output)
    }
}

#[doc = "Original function: CKmerBinSorter<SIZE>::Sort (KMC/kmc_core/kb_sorter.h:757)"]
fn ckmer_bin_sorter_sort<const WORDS: usize>(
    sorter: &ckmer_bin_sorter,
    kmers: &mut Vec<[u64; WORDS]>,
    scratch: &mut Vec<[u64; WORDS]>,
) {
    let n_symbols = sorter.kmer_len + sorter.max_x + u32::from(sorter.max_x != 0);
    let byte = n_symbols.div_ceil(4) - 1;
    let n = kmers.len();
    if scratch.len() < n {
        scratch.reserve_exact(n - scratch.len());
        scratch.resize(n, [0; WORDS]);
    }
    sorter
        .sort_function
        .sort(kmers, &mut scratch[..n], byte, sorter.n_sorting_threads);
    // Keep ownership of the buffer containing the last pass, and preserve
    // the other allocation for the next bin on this worker.
    if byte % 2 == 0 {
        scratch.truncate(n);
        std::mem::swap(kmers, scratch);
    }
}

type bin_sorting_input<'a> = (usize, bin_sorting_reservation<'a>);
type bin_sorting_output<'a> =
    Result<(arena_compacted_kmer_bin, bin_sorting_reservation<'a>), String>;

#[doc = "Original function: CWKmerBinReader<SIZE>::operator() (KMC/kmc_core/kb_reader.h:250)"]
fn cwkmer_bin_reader_operator<'a>(
    storage: &'a ckmc_bin_storage,
    bins: &[bin_sorting_job],
    budget: &'a bin_sorting_budget,
    jobs: std::sync::mpsc::Sender<bin_sorting_input<'a>>,
    results: std::sync::mpsc::Sender<bin_sorting_output<'a>>,
) {
    if let Err(error) = ckmer_bin_reader_process_bins(storage, bins, budget, jobs) {
        let _ = results.send(Err(error));
        budget.cancel();
    }
}

#[doc = "Original function: CKmerBinReader<SIZE>::ProcessBins (KMC/kmc_core/kb_reader.h:104)"]
fn ckmer_bin_reader_process_bins<'a>(
    storage: &'a ckmc_bin_storage,
    bins: &[bin_sorting_job],
    budget: &'a bin_sorting_budget,
    jobs: std::sync::mpsc::Sender<bin_sorting_input<'a>>,
) -> Result<(), String> {
    let order: Vec<_> = bins
        .iter()
        .map(|bin| (bin.id as i32, bin.upstream_size))
        .collect();
    let mut desc = storage.desc.clone();
    desc.sorted_bins.clear();
    cbin_desc_init_sort(&mut desc, &order);
    cbin_desc_reset_reading(&mut desc);
    let mut by_id = vec![None; storage.mapper.n_bins as usize];
    for bin in bins {
        by_id[bin.id] = Some(bin);
    }
    loop {
        let id = cbin_desc_get_next_sort_bin(&mut desc);
        if id < 0 {
            break;
        }
        let bin = by_id[id as usize].unwrap();
        let Some(mut reservation) = budget.init(bin.layout)? else {
            break;
        };
        ckmer_bin_reader_read_bin(storage, bin.id, reservation.file_mut())?;
        if !reservation.extend()? || jobs.send((bin.id, reservation)).is_err() {
            break;
        }
    }
    Ok(())
}

fn ckmer_bin_reader_read_bin(
    storage: &ckmc_bin_storage,
    id: usize,
    dest: &mut [u8],
) -> Result<(), String> {
    if dest.is_empty() {
        return Ok(());
    }
    let (_, name, _, _, _) = cbin_desc_read(&storage.desc, id as i32)
        .ok_or_else(|| format!("Missing k-mer bin {id}"))?;
    if let Some(dir) = &storage.tmp_dir {
        let path = if name.is_empty() {
            dir.join(format!("kmc_{id:05}.bin"))
        } else {
            std::path::PathBuf::from(name)
        };
        let mut open = || -> std::io::Result<()> {
            let mut file = File::open(&path)?;
            if file.metadata()?.len() != dest.len() as u64 {
                return Err(std::io::Error::other("incorrect k-mer bin size"));
            }
            file.read_exact(dest)
        };
        open().map_err(|error| format!("{}: {error}", path.display()))?;
    } else {
        let source = &storage.bins[id];
        if source.len() != dest.len() {
            return Err(format!("Incorrect size for in-memory k-mer bin {id}"));
        }
        dest.copy_from_slice(source);
    }
    Ok(())
}

#[doc = "Original function: CSortersManager::GetNext (KMC/kmc_core/queues.h:2087)"]
fn csorters_manager_get_next_from_channel<'a, 'b>(
    budget: &'b bin_sorting_budget,
    input: &std::sync::Mutex<std::sync::mpsc::Receiver<bin_sorting_input<'a>>>,
    default_threads: u32,
) -> Option<(bin_sorting_input<'a>, bin_sorting_threads<'b>)> {
    let job = input.lock().unwrap().recv().ok()?;
    let threads = budget.claim_threads(job.0, default_threads)?;
    Some((job, threads))
}

#[doc = "Original function: CKmerBinSorter<SIZE>::ProcessBins (KMC/kmc_core/kb_sorter.h:210)"]
fn ckmer_bin_sorter_process_bins<'a>(
    mut sorter: ckmer_bin_sorter,
    storage: &ckmc_bin_storage,
    budget: &bin_sorting_budget,
    input: &std::sync::Mutex<std::sync::mpsc::Receiver<bin_sorting_input<'a>>>,
    output: &std::sync::mpsc::Sender<bin_sorting_output<'a>>,
) {
    let default_threads = sorter.n_sorting_threads;
    while let Some(((id, mut reservation), thread_credits)) =
        csorters_manager_get_next_from_channel(budget, input, default_threads)
    {
        sorter.n_sorting_threads = thread_credits.count;
        let result = ckmer_bin_sorter_process_bin(
            id,
            storage.expander_parts.get(id).map_or(&[], Vec::as_slice),
            &sorter,
            &mut reservation,
        );
        drop(thread_credits);
        match result {
            Ok(bin) => {
                if output.send(Ok((bin, reservation))).is_err() {
                    break;
                }
            }
            Err(error) => {
                let _ = output.send(Err(error));
                budget.cancel();
                break;
            }
        }
    }
}

struct arena_compacted_kmer_bin {
    id: i32,
    packs: Vec<(u64, u64)>,
    totals: [u64; 4],
}

// SAFETY: T must be an integer, an integer array, or AtomicU64. Every byte
// in the arena is initialized and all bit patterns of these types are valid.
unsafe fn cmemory_bins_integer_slice<T>(bytes: &mut [u8]) -> &mut [T] {
    let (prefix, items, tail) = unsafe { bytes.align_to_mut::<T>() };
    assert!(prefix.is_empty() && tail.is_empty());
    items
}

#[doc = "Original function: CKmerBinSorter<SIZE>::Compact (KMC/kmc_core/kb_sorter.h:1287)"]
fn ckmer_bin_sorter_compact_into_arena<K: bin_kmer>(
    sorter: &ckmer_bin_sorter,
    id: i32,
    keys: &mut [K],
    counters: &mut [u8],
    wide_counters: bool,
    suffixes: &mut [u8],
    lut: &mut [u8],
) -> Result<arena_compacted_kmer_bin, String> {
    let layout = kmer_bin_output_layout::new(sorter);
    let lut = unsafe { cmemory_bins_integer_slice::<std::sync::atomic::AtomicU64>(lut) };
    for count in lut.iter_mut() {
        *count.get_mut() = 0;
    }
    if sorter.max_x != 0 {
        let (keys, counters) = if wide_counters {
            let counters = unsafe { cmemory_bins_integer_slice::<u64>(counters) };
            let n =
                ckmer_bin_sorter_pre_compact_kxmers_into(keys, counters, sorter.n_sorting_threads);
            (&keys[..n], ckxmer_counts::ArenaWide(&counters[..n]))
        } else {
            let counters = unsafe { cmemory_bins_integer_slice::<u32>(counters) };
            let n =
                ckmer_bin_sorter_pre_compact_kxmers_into(keys, counters, sorter.n_sorting_threads);
            (&keys[..n], ckxmer_counts::ArenaNarrow(&counters[..n]))
        };
        let ranges = ckmer_bin_sorter_kxmer_subarrays(keys, sorter.kmer_len, sorter.max_x);
        if sorter.n_sorting_threads > 1 {
            if let Some(parts) = ckxmer_set_multi_threaded_prepare(keys, &counters, &ranges, sorter)
            {
                if parts.allocated <= suffixes.len() {
                    let (packs, totals) = ckxmer_set_multi_threaded_process_into(
                        keys, &counters, sorter, parts, suffixes, lut,
                    );
                    return Ok(arena_compacted_kmer_bin { id, packs, totals });
                }
            }
        }
        let runs = ckxmer_set_count_runs(keys, &ranges, sorter.kmer_len, |i| counters.get(i));
        ckmer_bin_sorter_write_arena_counts(id, runs, sorter, layout, suffixes, lut)
    } else {
        let runs = keys
            .chunk_by(|a, b| a.words() == b.words())
            .map(|run| (&run[0], run.len() as u64));
        ckmer_bin_sorter_write_arena_counts::<K, _>(id, runs, sorter, layout, suffixes, lut)
    }
}

fn ckmer_bin_sorter_write_arena_counts<K: bin_kmer, B: std::borrow::Borrow<K>>(
    id: i32,
    runs: impl IntoIterator<Item = (B, u64)>,
    sorter: &ckmer_bin_sorter,
    layout: kmer_bin_output_layout,
    suffixes: &mut [u8],
    lut: &mut [std::sync::atomic::AtomicU64],
) -> Result<arena_compacted_kmer_bin, String> {
    let mut offset = 0;
    let totals = ckmer_bin_sorter_emit_compacted_counts(runs, sorter, |key: &K, count| {
        layout.store(key, count, |bytes| {
            if let Some(dest) = suffixes.get_mut(offset..offset + bytes.len()) {
                dest.copy_from_slice(bytes);
            }
            offset += bytes.len();
        });
        if !lut.is_empty() {
            *lut[key.prefix(layout.suffix_bits) as usize].get_mut() += 1;
        }
    });
    if offset > suffixes.len() {
        return Err("Compacted k-mer bin exceeds its descriptor".to_string());
    }
    Ok(arena_compacted_kmer_bin {
        id,
        packs: vec![(0, offset as u64)],
        totals,
    })
}

fn ckmer_bin_sorter_process_bin(
    id: usize,
    packs: &[(u64, u64)],
    sorter: &ckmer_bin_sorter,
    reservation: &mut bin_sorting_reservation<'_>,
) -> Result<arena_compacted_kmer_bin, String> {
    macro_rules! packed {
        ($words:literal) => {
            ckmer_bin_sorter_process_packed::<$words>(sorter, id, packs, reservation)
        };
    }
    match sorter.kmer_len.div_ceil(32) {
        1 => packed!(1),
        2 => packed!(2),
        3 => packed!(3),
        4 => packed!(4),
        5 => packed!(5),
        6 => packed!(6),
        7 => packed!(7),
        8 => packed!(8),
        _ => Err("Invalid k-mer length".to_string()),
    }
}

fn ckmer_bin_sorter_process_packed<const WORDS: usize>(
    sorter: &ckmer_bin_sorter,
    id: usize,
    packs: &[(u64, u64)],
    reservation: &mut bin_sorting_reservation<'_>,
) -> Result<arena_compacted_kmer_bin, String> {
    let layout = reservation.layout;
    let (first, second) = reservation.reserve().split_at_mut(layout.second);
    let n = {
        let (input, scratch) = if layout.even_passes {
            (&mut *first, &mut *second)
        } else {
            (&mut *second, &mut *first)
        };
        let input =
            unsafe { cmemory_bins_integer_slice::<[u64; WORDS]>(&mut input[..layout.keys]) };
        let n = ckmer_bin_sorter_expand_into_arena(sorter, &scratch[..layout.file], packs, input)?;
        let scratch =
            unsafe { cmemory_bins_integer_slice::<[u64; WORDS]>(&mut scratch[..layout.keys]) };
        let _ = ckmer_bin_sorter_sort_slices(sorter, &mut input[..n], scratch);
        n
    };
    // Both parity layouts leave the sorted records and their counters in
    // the first region. After Sort the other region can store suffixes and LUT.
    let (keys, counters) = first.split_at_mut(layout.counters_offset());
    let keys = unsafe {
        cmemory_bins_integer_slice::<[u64; WORDS]>(&mut keys[..n * size_of::<[u64; WORDS]>()])
    };
    let (suffixes, lut) = second.split_at_mut(layout.lut_offset() - layout.second);
    let width = if layout.records > u32::MAX as usize {
        size_of::<u64>()
    } else {
        size_of::<u32>()
    };
    let counter_bytes = if sorter.max_x == 0 { 0 } else { n * width };
    debug_assert!(counter_bytes <= layout.counters);
    ckmer_bin_sorter_compact_into_arena(
        sorter,
        id as i32,
        keys,
        &mut counters[..counter_bytes],
        width == size_of::<u64>(),
        &mut suffixes[..layout.suffixes],
        &mut lut[..if sorter.without_output { 0 } else { layout.lut }],
    )
}

#[derive(Default)]
struct strict_sub_bin_disk_usage {
    bytes: u64,
    peak_bytes: u64,
}

struct csub_bin_files {
    directory: std::path::PathBuf,
    next_id: u64,
    bytes: u64,
    disk_usage: std::sync::Arc<std::sync::Mutex<strict_sub_bin_disk_usage>>,
}

impl Drop for csub_bin_files {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.directory);
        self.disk_usage.lock().unwrap().bytes -= self.bytes;
    }
}

impl csub_bin_files {
    fn create(&mut self) -> Result<(std::path::PathBuf, std::io::BufWriter<File>), String> {
        let path = self.directory.join(self.next_id.to_string());
        self.next_id += 1;
        let file = File::options()
            .write(true)
            .create_new(true)
            .open(&path)
            .map_err(|error| error.to_string())?;
        Ok((path, std::io::BufWriter::new(file)))
    }

    fn account(&mut self, size: u64) {
        self.bytes += size;
        let mut disk_usage = self.disk_usage.lock().unwrap();
        disk_usage.bytes += size;
        disk_usage.peak_bytes = disk_usage.peak_bytes.max(disk_usage.bytes);
    }

    fn retire(&mut self, desc: &csub_bin_desc) -> Result<(), String> {
        std::fs::remove_file(&desc.path)
            .map_err(|error| format!("{}: {error}", desc.path.display()))?;
        self.bytes -= desc.size;
        self.disk_usage.lock().unwrap().bytes -= desc.size;
        Ok(())
    }
}

struct csub_bin_desc {
    path: std::path::PathBuf,
    lut_prefix_len: u32,
    n_kmers: u64,
    size: u64,
}

#[doc = "Original class: CSubBin (KMC/kmc_core/bkb_subbin.h:18)"]
#[derive(Debug)]
pub struct csub_bin {
    suffix_file: BufReader<File>,
    lut_file: BufReader<File>,
    current_prefix: u32,
    lut_read_pos: u32,
    lut_size: u32,
    lut: Vec<u64>,
    in_current_prefix: u64,
    suffix_bytes: usize,
}

#[doc = "Original function: CSubBin<SIZE>::init (KMC/kmc_core/bkb_subbin.h:119)"]
fn csub_bin_init(desc: &csub_bin_desc, k: u32) -> Result<csub_bin, String> {
    let suffix_bytes = (k - desc.lut_prefix_len).div_ceil(4) as usize;
    let suffix_file = BufReader::new(File::open(&desc.path).map_err(|error| error.to_string())?);
    let mut lut_file = BufReader::new(File::open(&desc.path).map_err(|error| error.to_string())?);
    lut_file
        .seek(SeekFrom::Start(desc.n_kmers * (suffix_bytes as u64 + 4)))
        .map_err(|error| error.to_string())?;
    let mut sub_bin = csub_bin {
        suffix_file,
        lut_file,
        current_prefix: 0,
        lut_read_pos: 0,
        lut_size: 1 << (2 * desc.lut_prefix_len),
        lut: Vec::new(),
        in_current_prefix: 0,
        suffix_bytes,
    };
    csub_bin_read_next_lut_part(&mut sub_bin)?;
    Ok(sub_bin)
}

#[doc = "Original function: CSubBin<SIZE>::read_next_lut_part (KMC/kmc_core/bkb_subbin.h:45)"]
fn csub_bin_read_next_lut_part(bin: &mut csub_bin) -> Result<(), String> {
    let len = (bin.lut_size - bin.lut_read_pos).min(1 << 10);
    bin.lut.clear();
    for _ in 0..len {
        let mut count = [0; 8];
        bin.lut_file
            .read_exact(&mut count)
            .map_err(|error| error.to_string())?;
        bin.lut.push(u64::from_le_bytes(count));
    }
    bin.lut_read_pos += len;
    Ok(())
}

#[doc = "Original function: CSubBin<SIZE>::get_min (KMC/kmc_core/bkb_subbin.h:65)"]
fn csub_bin_get_min(
    bin: &mut csub_bin,
    mut key: Vec<u8>,
) -> Result<Option<(Vec<u8>, u64)>, String> {
    loop {
        if bin.current_prefix >= bin.lut_size {
            return Ok(None);
        }
        if bin.current_prefix >= bin.lut_read_pos {
            csub_bin_read_next_lut_part(bin)?;
        }
        let lut_pos = bin.current_prefix as usize + bin.lut.len() - bin.lut_read_pos as usize;
        if bin.in_current_prefix < bin.lut[lut_pos] {
            bin.in_current_prefix += 1;
            break;
        }
        bin.current_prefix += 1;
        bin.in_current_prefix = 0;
    }
    let split = key.len() - bin.suffix_bytes;
    key[..split].copy_from_slice(&bin.current_prefix.to_be_bytes()[4 - split..]);
    let mut count = [0; 4];
    bin.suffix_file
        .read_exact(&mut key[split..])
        .and_then(|_| bin.suffix_file.read_exact(&mut count))
        .map_err(|error| error.to_string())?;
    Ok(Some((key, u64::from(u32::from_le_bytes(count)))))
}

struct csub_bin_output {
    path: std::path::PathBuf,
    file: std::io::BufWriter<File>,
    lut: Vec<u64>,
    lut_prefix_len: u32,
    suffix_bytes: usize,
    n_kmers: u64,
}

fn cbig_kmer_bin_sorter_choose_lut_prefix(k: u32, estimated_kmers: u64) -> u32 {
    let mut lut_prefix_len = 0;
    let mut best = 1u64 << 62;
    for prefix in 2..13 {
        if prefix > k || (k - prefix) % 4 != 0 {
            continue;
        }
        let suffix_memory = u64::from((k - prefix) / 4 + 4) * estimated_kmers;
        let lut_memory = (1u64 << (2 * prefix)) * 8;
        if suffix_memory + lut_memory < best {
            best = suffix_memory + lut_memory;
            lut_prefix_len = prefix;
        }
    }
    lut_prefix_len
}

impl csub_bin_output {
    fn new(k: u32, estimated_kmers: u64, files: &mut csub_bin_files) -> Result<Self, String> {
        let lut_prefix_len = cbig_kmer_bin_sorter_choose_lut_prefix(k, estimated_kmers);
        let (path, file) = files.create()?;
        Ok(Self {
            path,
            file,
            lut: vec![0; 1usize << (2 * lut_prefix_len)],
            lut_prefix_len,
            suffix_bytes: (k - lut_prefix_len).div_ceil(4) as usize,
            n_kmers: 0,
        })
    }

    fn store(&mut self, key: &[u8], count: u64, files: &mut csub_bin_files) -> Result<(), String> {
        let split = key.len() - self.suffix_bytes;
        let prefix = key[..split]
            .iter()
            .fold(0usize, |n, &b| (n << 8) | usize::from(b));
        self.lut[prefix] += 1;
        self.n_kmers += 1;
        self.file
            .write_all(&key[split..])
            .and_then(|_| self.file.write_all(&(count as u32).to_le_bytes()))
            .map_err(|error| error.to_string())?;
        files.account(self.suffix_bytes as u64 + 4);
        Ok(())
    }

    fn finish(mut self, files: &mut csub_bin_files) -> Result<csub_bin_desc, String> {
        for &count in &self.lut {
            self.file
                .write_all(&count.to_le_bytes())
                .map_err(|error| error.to_string())?;
        }
        self.file.flush().map_err(|error| error.to_string())?;
        let lut_bytes = self.lut.len() as u64 * 8;
        let size = self.n_kmers * (self.suffix_bytes as u64 + 4) + lut_bytes;
        files.account(lut_bytes);
        Ok(csub_bin_desc {
            path: self.path,
            lut_prefix_len: self.lut_prefix_len,
            n_kmers: self.n_kmers,
            size,
        })
    }
}

#[doc = "Original function: CBigKmerBinUncompactor<SIZE>::Uncompact (KMC/kmc_core/bkb_uncompactor.h:580)"]
fn cbig_kmer_bin_uncompactor_uncompact<K: bin_kmer>(
    data: &[u8],
    k: u32,
    both_strands: bool,
    max_x: u32,
    capacity: usize,
) -> Result<Vec<K>, String> {
    if max_x != 0 && both_strands {
        ckmer_bin_sorter_expand_kxmer_both_parallel(data, k, max_x, capacity)
    } else if max_x != 0 {
        ckmer_bin_sorter_expand_kxmers_all(data, k, max_x, capacity)
    } else if both_strands {
        ckmer_bin_sorter_expand_kmers_both(data, k, capacity)
    } else {
        ckmer_bin_sorter_expand_kmers_all(data, k, capacity)
    }
}

#[doc = "Original function: CWBigKmerBinUncompactor<SIZE>::operator() (KMC/kmc_core/bkb_uncompactor.h:628)"]
fn cwbig_kmer_bin_uncompactor_operator<K: bin_kmer>(
    input: &std::sync::Mutex<std::sync::mpsc::Receiver<Vec<u8>>>,
    output: std::sync::mpsc::SyncSender<Vec<K>>,
    k: u32,
    both_strands: bool,
    max_x: u32,
    part_records: usize,
) -> Result<(), String> {
    loop {
        let packet = input.lock().unwrap().recv();
        let Ok(data) = packet else { break };
        let mut start = 0;
        let mut pos = 0;
        let mut records = 0;
        while pos < data.len() {
            let windows = 1 + usize::from(data[pos]);
            if records != 0 && records + windows > part_records {
                let kmers = cbig_kmer_bin_uncompactor_uncompact(
                    &data[start..pos],
                    k,
                    both_strands,
                    max_x,
                    records,
                )?;
                if !kmers.is_empty() && output.send(kmers).is_err() {
                    return Ok(());
                }
                start = pos;
                records = 0;
            }
            records += windows;
            pos += 1 + (k as usize + windows - 1).div_ceil(4);
        }
        if start != pos {
            let kmers = cbig_kmer_bin_uncompactor_uncompact(
                &data[start..pos],
                k,
                both_strands,
                max_x,
                records,
            )?;
            if !kmers.is_empty() && output.send(kmers).is_err() {
                return Ok(());
            }
        }
    }
    Ok(())
}

enum strict_sub_bin_part {
    Suffix(Vec<u8>),
    Lut {
        counts: Vec<u64>,
        prefix_len: u32,
        n_kmers: u64,
    },
}

#[doc = "Original function: CBigKmerBinSorter<SIZE>::PostProcessKmers (KMC/kmc_core/bkb_sorter.h:202)"]
fn cbig_kmer_bin_sorter_post_process_kmers<K: bin_kmer>(
    kmers: &[K],
    k: u32,
    part_bytes: usize,
    output: &std::sync::mpsc::SyncSender<strict_sub_bin_part>,
) -> Result<(), String> {
    let runs = kmers
        .chunk_by(|a, b| a.words() == b.words())
        .map(|run| (&run[0], run.len() as u64));
    cbig_kmer_bin_sorter_emit_parts::<K, _>(runs, kmers.len() as u64, k, part_bytes, output)
}

#[doc = "Original function: CBigKmerBinSorter<SIZE>::PostProcessKxmers (KMC/kmc_core/bkb_sorter.h:353)"]
fn cbig_kmer_bin_sorter_post_process_kxmers<K: bin_kmer>(
    kmers: &mut [K],
    spare: &mut [K],
    k: u32,
    max_x: u32,
    part_bytes: usize,
    output: &std::sync::mpsc::SyncSender<strict_sub_bin_part>,
) -> Result<(), String> {
    let records = kmers.len() as u64;
    let counts = K::flat_words(spare).ok_or("Strict sorter requires packed records")?;
    let (keys, counters) = if records > u64::from(u32::MAX) {
        let compacted = ckmer_bin_sorter_pre_compact_kxmers_into(kmers, counts, 1);
        (
            &kmers[..compacted],
            ckxmer_counts::ArenaWide(&counts[..compacted]),
        )
    } else {
        // The non-result radix array holds one or more u64s per record.
        // Every initialized word is also a valid pair of u32s.
        let counts = unsafe {
            std::slice::from_raw_parts_mut(counts.as_mut_ptr().cast::<u32>(), kmers.len())
        };
        let compacted = ckmer_bin_sorter_pre_compact_kxmers_into(kmers, counts, 1);
        (
            &kmers[..compacted],
            ckxmer_counts::ArenaNarrow(&counts[..compacted]),
        )
    };
    let ranges = ckmer_bin_sorter_kxmer_subarrays(keys, k, max_x);
    let runs = ckxmer_set_count_runs(keys, &ranges, k, |index| counters.get(index));
    cbig_kmer_bin_sorter_emit_parts::<K, _>(runs, records, k, part_bytes, output)
}

fn cbig_kmer_bin_sorter_emit_parts<K: bin_kmer, B: std::borrow::Borrow<K>>(
    runs: impl IntoIterator<Item = (B, u64)>,
    records: u64,
    k: u32,
    part_bytes: usize,
    output: &std::sync::mpsc::SyncSender<strict_sub_bin_part>,
) -> Result<(), String> {
    let prefix_len = cbig_kmer_bin_sorter_choose_lut_prefix(k, records);
    let suffix_symbols = k - prefix_len;
    let record = kmer_bin_output_layout {
        suffix_bits: 2 * suffix_symbols,
        kmer_bytes: suffix_symbols.div_ceil(4) as usize,
        counter_bytes: size_of::<u32>(),
        output_type: OutputType::KMC,
    };
    let record_bytes = record.kmer_bytes + record.counter_bytes;
    let part_bytes = (part_bytes / record_bytes).max(1) * record_bytes;
    let mut suffix = Vec::with_capacity(part_bytes);
    let mut counts = vec![0; 1usize << (2 * prefix_len)];
    let mut n_kmers = 0;
    for (key, count) in runs {
        let key = key.borrow();
        counts[key.prefix(record.suffix_bits) as usize] += 1;
        record.store(key, count as u32 as u64, |bytes| {
            suffix.extend_from_slice(bytes)
        });
        n_kmers += 1;
        if suffix.len() == part_bytes {
            let buffer = std::mem::replace(&mut suffix, Vec::with_capacity(part_bytes));
            output
                .send(strict_sub_bin_part::Suffix(buffer))
                .map_err(|_| "Strict bin writer stopped".to_string())?;
        }
    }
    if !suffix.is_empty() {
        output
            .send(strict_sub_bin_part::Suffix(suffix))
            .map_err(|_| "Strict bin writer stopped".to_string())?;
    }
    output
        .send(strict_sub_bin_part::Lut {
            counts,
            prefix_len,
            n_kmers,
        })
        .map_err(|_| "Strict bin writer stopped".to_string())
}

#[doc = "Original function: CBigKmerBinSorter<SIZE>::Sort (KMC/kmc_core/bkb_sorter.h:173)"]
fn cbig_kmer_bin_sorter_sort<K: bin_kmer>(
    kmers: &mut [K],
    scratch: &mut [K],
    k: u32,
    max_x: u32,
    sorting_threads: u32,
    sort_function: radix_sort_function,
) -> bool {
    let last_byte = (k + max_x + u32::from(max_x != 0)).div_ceil(4) - 1;
    sort_function.sort(kmers, scratch, last_byte, sorting_threads);
    last_byte % 2 == 0
}

#[doc = "Original function: CBigKmerBinSorter<SIZE>::PostProcessSort (KMC/kmc_core/bkb_sorter.h:464)"]
fn cbig_kmer_bin_sorter_post_process_sort<K: bin_kmer>(
    kmers: &mut [K],
    spare: &mut [K],
    k: u32,
    max_x: u32,
    part_bytes: usize,
    output: &std::sync::mpsc::SyncSender<strict_sub_bin_part>,
) -> Result<(), String> {
    if max_x == 0 {
        cbig_kmer_bin_sorter_post_process_kmers(kmers, k, part_bytes, output)
    } else {
        cbig_kmer_bin_sorter_post_process_kxmers(kmers, spare, k, max_x, part_bytes, output)
    }
}

#[doc = "Original function: CBigKmerBinSorter<SIZE>::Process (KMC/kmc_core/bkb_sorter.h:79)"]
fn cbig_kmer_bin_sorter_process<K: bin_kmer>(
    input: std::sync::mpsc::Receiver<Vec<K>>,
    output: std::sync::mpsc::SyncSender<strict_sub_bin_part>,
    k: u32,
    max_x: u32,
    chunk_records: usize,
    suffix_part_bytes: usize,
    sorting_threads: u32,
    sort_function: radix_sort_function,
) -> Result<(), String> {
    let mut kmers = Vec::new();
    let mut scratch = Vec::new();
    let mut flush = |kmers: &mut Vec<K>| {
        let records = kmers.len();
        if scratch.len() < records {
            scratch.reserve_exact(records - scratch.len());
            scratch.resize_with(records, || K::zero(k.div_ceil(32)));
        }
        let scratch = &mut scratch[..records];
        let result_in_scratch =
            cbig_kmer_bin_sorter_sort(kmers, scratch, k, max_x, sorting_threads, sort_function);
        let (sorted, spare) = if result_in_scratch {
            (scratch, kmers.as_mut_slice())
        } else {
            (kmers.as_mut_slice(), scratch)
        };
        cbig_kmer_bin_sorter_post_process_sort(
            sorted,
            spare,
            k,
            max_x,
            suffix_part_bytes,
            &output,
        )?;
        kmers.clear();
        Ok::<_, String>(())
    };
    for mut part in input {
        if !kmers.is_empty() && kmers.len() + part.len() >= chunk_records {
            flush(&mut kmers)?;
        }
        if kmers.capacity() == 0 {
            kmers = part;
        } else {
            let needed = kmers.len() + part.len();
            if needed > kmers.capacity() {
                kmers.reserve_exact(chunk_records.max(needed) - kmers.len());
            }
            kmers.append(&mut part);
        }
    }
    if !kmers.is_empty() {
        flush(&mut kmers)?;
    }
    Ok(())
}

#[doc = "Original function: CBigKmerBinWriter::Process (KMC/kmc_core/bkb_writer.cpp:32)"]
fn cbig_kmer_bin_writer_process_stream(
    input: std::sync::mpsc::Receiver<strict_sub_bin_part>,
    files: &mut csub_bin_files,
    k: u32,
) -> Result<Vec<csub_bin_desc>, String> {
    let mut output: Option<(std::path::PathBuf, std::io::BufWriter<File>, u64)> = None;
    let mut sub_bins = Vec::new();
    for part in input {
        match part {
            strict_sub_bin_part::Suffix(suffix) => {
                if output.is_none() {
                    let (path, file) = files.create()?;
                    output = Some((path, file, 0));
                }
                let (_, file, bytes) = output.as_mut().unwrap();
                file.write_all(&suffix).map_err(|error| error.to_string())?;
                *bytes += suffix.len() as u64;
                files.account(suffix.len() as u64);
            }
            strict_sub_bin_part::Lut {
                counts,
                prefix_len,
                n_kmers,
            } => {
                let (path, mut file, bytes) =
                    output.take().ok_or("Missing strict sub-bin suffixes")?;
                let record_size = u64::from((k - prefix_len).div_ceil(4)) + size_of::<u32>() as u64;
                if bytes != n_kmers * record_size {
                    return Err("Incorrect strict sub-bin suffix size".to_string());
                }
                for &count in &counts {
                    file.write_all(&count.to_le_bytes())
                        .map_err(|error| error.to_string())?;
                }
                file.flush().map_err(|error| error.to_string())?;
                let lut_bytes = counts.len() as u64 * size_of::<u64>() as u64;
                files.account(lut_bytes);
                sub_bins.push(csub_bin_desc {
                    path,
                    lut_prefix_len: prefix_len,
                    n_kmers,
                    size: bytes + lut_bytes,
                });
            }
        }
    }
    if output.is_some() {
        return Err("Incomplete strict sub-bin".to_string());
    }
    Ok(sub_bins)
}

fn ckmc_stream_oversized_bin<K: bin_kmer>(
    source: File,
    source_bytes: u64,
    k: u32,
    both_strands: bool,
    max_x: u32,
    memory: u64,
    sorting_threads: u32,
    uncompactors: u32,
    sort_function: radix_sort_function,
    files: &mut csub_bin_files,
    stopped: &std::sync::atomic::AtomicBool,
) -> Result<Vec<csub_bin_desc>, String> {
    use std::sync::atomic::Ordering;

    // The reader can hold its carry buffer and an outgoing chunk, in addition
    // to the packet held by each uncompactor. Keep these within the input pool.
    let input_part_bytes = (memory / 8).clamp(1 + u64::from(k + 255).div_ceil(4), 1 << 25) as usize;
    // Likewise, account for the next sorter buffer while its previous packet
    // is in flight and the writer is consuming an earlier packet.
    let suffix_part_bytes = (memory / 8).min(1 << 24) as usize;
    // The strict sorter divides its pool into equally sized packed arrays.
    let chunk_records = ((memory / 2) as usize / size_of::<K>()).max(1);
    let expanded_part_records = chunk_records.min((1 << 26) / size_of::<K>());

    std::thread::scope(|scope| {
        let (raw_tx, raw_rx) = std::sync::mpsc::sync_channel(0);
        let (expanded_tx, expanded_rx) = std::sync::mpsc::sync_channel(0);
        let (sorted_tx, sorted_rx) = std::sync::mpsc::sync_channel(0);
        let reader = scope.spawn(move || {
            let observed = cbig_kmer_bin_reader_process_stream(
                source.take(source_bytes.saturating_add(1)),
                k,
                input_part_bytes,
                |part| !stopped.load(Ordering::Relaxed) && raw_tx.send(part.to_vec()).is_ok(),
            )?;
            if observed.is_some_and(|size| size != source_bytes) {
                return Err("Incorrect strict bin size".to_string());
            }
            Ok(())
        });
        let raw_rx = std::sync::Arc::new(std::sync::Mutex::new(raw_rx));
        let uncompactor_workers: Vec<_> = (0..uncompactors)
            .map(|_| {
                let raw_rx = raw_rx.clone();
                let expanded_tx = expanded_tx.clone();
                scope.spawn(move || {
                    cwbig_kmer_bin_uncompactor_operator::<K>(
                        &raw_rx,
                        expanded_tx,
                        k,
                        both_strands,
                        max_x,
                        expanded_part_records,
                    )
                })
            })
            .collect();
        drop(raw_rx);
        drop(expanded_tx);
        let writer = scope.spawn(move || cbig_kmer_bin_writer_process_stream(sorted_rx, files, k));

        let sorted = cbig_kmer_bin_sorter_process::<K>(
            expanded_rx,
            sorted_tx,
            k,
            max_x,
            chunk_records,
            suffix_part_bytes,
            sorting_threads,
            sort_function,
        );
        let read = reader.join().map_err(|_| "Strict bin reader failed")?;
        read?;
        for worker in uncompactor_workers {
            worker
                .join()
                .map_err(|_| "Strict bin uncompactor failed")??;
        }
        let written = writer.join().map_err(|_| "Strict bin writer failed")??;
        sorted?;
        Ok(written)
    })
}

enum strict_sub_bin_merge_event<'a> {
    Kmer(&'a [u8], u64),
    Exhausted(&'a csub_bin_desc),
}

type strict_sub_bin_minimum = std::cmp::Reverse<(Vec<u8>, usize, u64)>;

struct strict_sub_bin_merge<'a> {
    sub_bins: &'a [csub_bin_desc],
    readers: Vec<Option<csub_bin>>,
    minimums: std::collections::BinaryHeap<strict_sub_bin_minimum>,
}

#[doc = "Original function: CBigKmerBinMerger<SIZE>::init (KMC/kmc_core/bkb_merger.h:79)"]
fn cbig_kmer_bin_merger_init<'a>(
    sub_bins: &'a [csub_bin_desc],
    k: u32,
    emit: &mut impl FnMut(strict_sub_bin_merge_event<'_>) -> Result<(), String>,
) -> Result<strict_sub_bin_merge<'a>, String> {
    let mut readers: Vec<_> = sub_bins
        .iter()
        .map(|desc| csub_bin_init(desc, k).map(Some))
        .collect::<Result<_, _>>()?;
    let key_bytes = k.div_ceil(4) as usize;
    let mut minimums = std::collections::BinaryHeap::new();
    for (id, reader) in readers.iter_mut().enumerate() {
        if let Some((key, count)) = csub_bin_get_min(reader.as_mut().unwrap(), vec![0; key_bytes])?
        {
            minimums.push(std::cmp::Reverse((key, id, count)));
        } else {
            drop(reader.take());
            emit(strict_sub_bin_merge_event::Exhausted(&sub_bins[id]))?;
        }
    }
    Ok(strict_sub_bin_merge {
        sub_bins,
        readers,
        minimums,
    })
}

#[doc = "Original function: CBigKmerBinMerger<SIZE>::get_min (KMC/kmc_core/bkb_merger.h:112)"]
fn cbig_kmer_bin_merger_get_min<'a>(
    merge: &mut strict_sub_bin_merge<'a>,
    kmer: &mut Vec<u8>,
) -> Result<Option<(u64, Option<&'a csub_bin_desc>)>, String> {
    let Some(std::cmp::Reverse((mut key, id, count))) = merge.minimums.pop() else {
        return Ok(None);
    };
    std::mem::swap(kmer, &mut key);
    let reader = &mut merge.readers[id];
    if let Some((next_key, next_count)) = csub_bin_get_min(reader.as_mut().unwrap(), key)? {
        merge
            .minimums
            .push(std::cmp::Reverse((next_key, id, next_count)));
        Ok(Some((count, None)))
    } else {
        // Close both buffered readers before unlinking, including on Windows.
        drop(reader.take());
        Ok(Some((count, Some(&merge.sub_bins[id]))))
    }
}

fn cbig_kmer_bin_merger_merge_runs(
    sub_bins: &[csub_bin_desc],
    k: u32,
    mut emit: impl FnMut(strict_sub_bin_merge_event<'_>) -> Result<(), String>,
) -> Result<(), String> {
    let mut merge = cbig_kmer_bin_merger_init(sub_bins, k, &mut emit)?;
    let mut key = vec![0; k.div_ceil(4) as usize];
    let mut previous_key = key.clone();
    let mut total = 0u64;
    while let Some((count, exhausted)) = cbig_kmer_bin_merger_get_min(&mut merge, &mut key)? {
        if key != previous_key {
            if total != 0 {
                emit(strict_sub_bin_merge_event::Kmer(&previous_key, total))?;
            }
            std::mem::swap(&mut previous_key, &mut key);
            total = 0;
        }
        total += count;
        if let Some(desc) = exhausted {
            emit(strict_sub_bin_merge_event::Exhausted(desc))?;
        }
    }
    if total != 0 {
        emit(strict_sub_bin_merge_event::Kmer(&previous_key, total))?;
    }
    Ok(())
}

#[derive(Default)]
struct strict_bin_part {
    bin_id: i32,
    suffix: Vec<u8>,
    lut: Vec<u8>,
    totals: [u64; 4],
    last_in_bin: bool,
}

struct strict_bin_part_sender {
    parts: std::sync::mpsc::SyncSender<Result<strict_bin_part, String>>,
    bin: std::sync::Mutex<()>,
}

#[doc = "Original function: CBigBinKmerPartQueue::push (KMC/kmc_core/queues.h:1803)"]
fn cbig_bin_kmer_part_queue_push_stream<'a>(
    output: &'a strict_bin_part_sender,
    part: strict_bin_part,
    bin: &mut Option<std::sync::MutexGuard<'a, ()>>,
) -> Result<(), String> {
    bin.get_or_insert_with(|| output.bin.lock().unwrap());
    let last = part.last_in_bin;
    let sent = output.parts.send(Ok(part));
    if last || sent.is_err() {
        bin.take();
    }
    sent.map_err(|_| "Strict bin completer stopped".to_string())
}

#[doc = "Original function: CBigBinKmerPartQueue::pop (KMC/kmc_core/queues.h:1824)"]
fn cbig_bin_kmer_part_queue_pop_stream(
    input: &std::sync::mpsc::Receiver<Result<strict_bin_part, String>>,
) -> Option<Result<strict_bin_part, String>> {
    input.recv().ok()
}

#[derive(Clone, Copy)]
struct strict_bin_output_config {
    cutoff_min: u32,
    cutoff_max: u32,
    counter_max: u32,
    lut_prefix_len: u32,
    counter_size: usize,
    output_type: OutputType,
    without_output: bool,
}

impl From<&ckmer_bin_completer> for strict_bin_output_config {
    fn from(completer: &ckmer_bin_completer) -> Self {
        Self {
            cutoff_min: completer.cutoff_min,
            cutoff_max: completer.cutoff_max,
            counter_max: completer.counter_max,
            lut_prefix_len: completer.lut_prefix_len,
            counter_size: completer.counter_size as usize,
            output_type: completer.output_type,
            without_output: completer.without_output,
        }
    }
}

const STRICT_OUTPUT_PART_BYTES: usize = 64 << 10;

#[derive(Default)]
struct strict_bin_lut_part {
    prefix: usize,
    count: u64,
    bytes: Vec<u8>,
}

impl strict_bin_lut_part {
    fn advance(
        &mut self,
        next: usize,
        bin_id: i32,
        emit: &mut impl FnMut(strict_bin_part) -> Result<(), String>,
    ) -> Result<(), String> {
        while self.prefix < next {
            self.bytes.extend_from_slice(&self.count.to_le_bytes());
            self.prefix += 1;
            self.count = 0;
            if self.bytes.len() == STRICT_OUTPUT_PART_BYTES {
                emit(strict_bin_part {
                    bin_id,
                    lut: std::mem::take(&mut self.bytes),
                    ..Default::default()
                })?;
            }
        }
        Ok(())
    }
}

fn cbig_kmer_bin_merger_process_final_bin(
    bin_id: i32,
    sub_bins: &[csub_bin_desc],
    k: u32,
    config: strict_bin_output_config,
    mut emit: impl FnMut(strict_bin_part) -> Result<(), String>,
    files: &mut csub_bin_files,
) -> Result<(), String> {
    let count_prefixes = config.output_type == OutputType::KMC && !config.without_output;
    let suffix_bytes = ((k - config.lut_prefix_len) / 4) as usize;
    let mut totals = [0; 4];
    let mut lut = strict_bin_lut_part::default();
    let mut suffix = Vec::new();
    cbig_kmer_bin_merger_merge_runs(sub_bins, k, |event| {
        let (key, count) = match event {
            strict_sub_bin_merge_event::Kmer(key, count) => (key, count),
            strict_sub_bin_merge_event::Exhausted(desc) => return files.retire(desc),
        };
        totals[0] += 1;
        totals[3] += count;
        if count < u64::from(config.cutoff_min) {
            totals[1] += 1;
        } else if count > u64::from(config.cutoff_max) {
            totals[2] += 1;
        } else if !config.without_output {
            let count = count.min(u64::from(config.counter_max));
            if count_prefixes {
                let split = key.len() - suffix_bytes;
                let prefix = key[..split]
                    .iter()
                    .fold(0usize, |n, &b| (n << 8) | usize::from(b));
                lut.advance(prefix, bin_id, &mut emit)?;
                lut.count += 1;
                suffix.extend_from_slice(&key[split..]);
                suffix.extend_from_slice(&count.to_le_bytes()[..config.counter_size]);
            } else {
                suffix.extend_from_slice(key);
                suffix.extend_from_slice(&count.to_be_bytes()[8 - config.counter_size..]);
            }
            if suffix.len() >= STRICT_OUTPUT_PART_BYTES {
                emit(strict_bin_part {
                    bin_id,
                    suffix: std::mem::take(&mut suffix),
                    ..Default::default()
                })?;
            }
        }
        Ok(())
    })?;
    if count_prefixes {
        lut.advance(1usize << (2 * config.lut_prefix_len), bin_id, &mut emit)?;
    }

    emit(strict_bin_part {
        bin_id,
        suffix,
        lut: lut.bytes,
        totals,
        last_in_bin: true,
    })
}

fn ckmc_process_oversized_bins(
    storage: &ckmc_bin_storage,
    mut bins: ctoo_large_bins_queue,
    k: u32,
    memory: u64,
    sorting_threads: u32,
    uncompactors: u32,
    mergers: u32,
    sort_function: radix_sort_function,
    completer: &mut ckmer_bin_completer,
) -> Result<(u64, u64), String> {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{mpsc, Arc, Mutex};

    let config = strict_bin_output_config::from(&*completer);
    ckmer_bin_completer_init_stage2(completer);
    let disk_usage = Arc::new(Mutex::new(strict_sub_bin_disk_usage::default()));
    let stopped = Arc::new(AtomicBool::new(false));
    let (parts, input) = mpsc::sync_channel(1);
    let output = Arc::new(strict_bin_part_sender {
        parts,
        bin: Mutex::new(()),
    });
    std::thread::scope(|scope| {
        let (ready, pending) = mpsc::sync_channel(0);
        let pending = Arc::new(Mutex::new(pending));
        let prepare = scope.spawn({
            let disk_usage = disk_usage.clone();
            let stopped = stopped.clone();
            let output = output.clone();
            move || {
                let result = (|| {
                    let mut initial_bytes = 0;
                    while let Some(id) = ctoo_large_bins_queue_get_next(&mut bins) {
                        if stopped.load(Ordering::Relaxed) {
                            break;
                        }
                        let bin = ckmc_process_oversized_bin(
                            storage,
                            id as usize,
                            k,
                            memory,
                            sorting_threads,
                            uncompactors,
                            sort_function,
                            disk_usage.clone(),
                            &stopped,
                        )?;
                        initial_bytes += bin.files.bytes;
                        if ccompleted_bins_collector_push_stream(&ready, bin).is_err() {
                            break;
                        }
                    }
                    Ok::<_, String>(initial_bytes)
                })();
                strict_bin_record_worker_error(&output, &stopped, &result);
                result
            }
        });
        let workers: Vec<_> = (0..mergers)
            .map(|_| {
                let stopped = stopped.clone();
                let output = output.clone();
                let pending = pending.clone();
                scope.spawn(move || {
                    let result =
                        cwbig_kmer_bin_merger_operator(&pending, k, config, &output, &stopped);
                    strict_bin_record_worker_error(&output, &stopped, &result);
                    result
                })
            })
            .collect();
        drop(pending);
        drop(output);

        let parts = std::iter::from_fn(|| cbig_bin_kmer_part_queue_pop_stream(&input));
        let written = ckmer_bin_completer_process_bins_second_stage_from_queue(completer, parts);
        if written.is_err() {
            stopped.store(true, Ordering::Relaxed);
        }
        drop(input);
        let prepared = prepare.join().map_err(|_| "Strict bin preparer failed")?;
        let merged = workers
            .into_iter()
            .try_for_each(|worker| worker.join().map_err(|_| "Strict bin merger failed")?);
        written?;
        let initial_bytes = prepared?;
        merged?;
        let disk_usage = disk_usage.lock().unwrap();
        debug_assert_eq!(disk_usage.bytes, 0);
        Ok((initial_bytes, disk_usage.peak_bytes))
    })
}

fn strict_bin_record_worker_error<T>(
    output: &strict_bin_part_sender,
    stopped: &std::sync::atomic::AtomicBool,
    result: &Result<T, String>,
) {
    let Err(error) = result else { return };
    if !stopped.swap(true, std::sync::atomic::Ordering::Relaxed) {
        let _ = output.parts.send(Err(error.clone()));
    }
}

struct strict_completed_bin {
    id: i32,
    files: csub_bin_files,
    sub_bins: Vec<csub_bin_desc>,
}

#[doc = "Original function: CCompletedBinsCollector::push (KMC/kmc_core/queues.h:1981)"]
fn ccompleted_bins_collector_push_stream(
    ready: &std::sync::mpsc::SyncSender<strict_completed_bin>,
    bin: strict_completed_bin,
) -> Result<(), std::sync::mpsc::SendError<strict_completed_bin>> {
    ready.send(bin)
}

#[doc = "Original function: CCompletedBinsCollector::pop (KMC/kmc_core/queues.h:1990)"]
fn ccompleted_bins_collector_pop_stream(
    pending: &std::sync::Mutex<std::sync::mpsc::Receiver<strict_completed_bin>>,
) -> Option<strict_completed_bin> {
    pending.lock().unwrap().recv().ok()
}

#[doc = "Original function: CWBigKmerBinMerger<SIZE>::operator() (KMC/kmc_core/bkb_merger.h:265)"]
fn cwbig_kmer_bin_merger_operator(
    pending: &std::sync::Mutex<std::sync::mpsc::Receiver<strict_completed_bin>>,
    k: u32,
    config: strict_bin_output_config,
    output: &strict_bin_part_sender,
    stopped: &std::sync::atomic::AtomicBool,
) -> Result<(), String> {
    cbig_kmer_bin_merger_process(pending, k, config, output, stopped)
}

#[doc = "Original function: CBigKmerBinMerger<SIZE>::Process (KMC/kmc_core/bkb_merger.h:132)"]
fn cbig_kmer_bin_merger_process(
    pending: &std::sync::Mutex<std::sync::mpsc::Receiver<strict_completed_bin>>,
    k: u32,
    config: strict_bin_output_config,
    output: &strict_bin_part_sender,
    stopped: &std::sync::atomic::AtomicBool,
) -> Result<(), String> {
    use std::sync::atomic::Ordering;
    while !stopped.load(Ordering::Relaxed) {
        let Some(bin) = ccompleted_bins_collector_pop_stream(pending) else {
            break;
        };
        if stopped.load(Ordering::Relaxed) {
            break;
        }
        let mut active_bin = None;
        cbig_kmer_bin_merger_process_completed_bin(bin, k, config, stopped, |part| {
            if stopped.load(Ordering::Relaxed) {
                return Err("Strict bin processing stopped".to_string());
            }
            cbig_bin_kmer_part_queue_push_stream(output, part, &mut active_bin)
        })?;
    }
    Ok(())
}

fn ckmc_process_oversized_bin(
    storage: &ckmc_bin_storage,
    id: usize,
    k: u32,
    memory: u64,
    sorting_threads: u32,
    uncompactors: u32,
    sort_function: radix_sort_function,
    disk_usage: std::sync::Arc<std::sync::Mutex<strict_sub_bin_disk_usage>>,
    stopped: &std::sync::atomic::AtomicBool,
) -> Result<strict_completed_bin, String> {
    let directory = storage
        .tmp_dir
        .as_ref()
        .ok_or("Strict memory mode requires disk-backed bins")?;
    let bin_path = directory.join(format!("kmc_{id:05}.bin"));
    let source =
        File::open(&bin_path).map_err(|error| format!("{}: {error}", bin_path.display()))?;

    static NEXT_SUB_BIN_DIR: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let sequence = NEXT_SUB_BIN_DIR.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let directory = directory.join(format!("sub-bins-{id}-{sequence}"));
    std::fs::create_dir(&directory).map_err(|error| error.to_string())?;
    let mut files = csub_bin_files {
        directory,
        next_id: 0,
        bytes: 0,
        disk_usage,
    };
    let source_bytes = storage.desc.m[&(id as i32)].size as u64;
    macro_rules! stream_bin {
        ($words:literal) => {
            ckmc_stream_oversized_bin::<[u64; $words]>(
                source,
                source_bytes,
                k,
                storage.both_strands,
                storage.max_x,
                memory,
                sorting_threads,
                uncompactors,
                sort_function,
                &mut files,
                stopped,
            )
        };
    }
    let sub_bins = match k.div_ceil(32) {
        1 => stream_bin!(1),
        2 => stream_bin!(2),
        3 => stream_bin!(3),
        4 => stream_bin!(4),
        5 => stream_bin!(5),
        6 => stream_bin!(6),
        7 => stream_bin!(7),
        8 => stream_bin!(8),
        _ => return Err("Invalid k-mer length".to_string()),
    }?;
    Ok(strict_completed_bin {
        id: id as i32,
        files,
        sub_bins,
    })
}

fn cbig_kmer_bin_merger_process_completed_bin(
    bin: strict_completed_bin,
    k: u32,
    config: strict_bin_output_config,
    stopped: &std::sync::atomic::AtomicBool,
    emit: impl FnMut(strict_bin_part) -> Result<(), String>,
) -> Result<(), String> {
    use std::sync::atomic::Ordering;

    let strict_completed_bin {
        id,
        mut files,
        mut sub_bins,
    } = bin;
    const MERGE_FAN_IN: usize = 32;
    while sub_bins.len() > MERGE_FAN_IN {
        let mut merged = Vec::new();
        for group in sub_bins.chunks(MERGE_FAN_IN) {
            if stopped.load(Ordering::Relaxed) {
                return Err("Strict bin processing stopped".to_string());
            }
            let estimated_kmers = group.iter().map(|bin| bin.n_kmers).sum();
            let mut writer = csub_bin_output::new(k, estimated_kmers, &mut files)?;
            cbig_kmer_bin_merger_merge_runs(group, k, |event| match event {
                strict_sub_bin_merge_event::Kmer(key, count) => {
                    writer.store(key, count, &mut files)
                }
                strict_sub_bin_merge_event::Exhausted(desc) => files.retire(desc),
            })?;
            merged.push(writer.finish(&mut files)?);
        }
        sub_bins = merged;
    }

    cbig_kmer_bin_merger_process_final_bin(id, &sub_bins, k, config, emit, &mut files)?;
    debug_assert_eq!(files.bytes, 0);
    Ok(())
}

#[doc = "Original function: Runner::Runner (KMC/kmc_core/kmc_runner.cpp:428)"]
pub fn runner_runner() -> runner {
    runner::default()
}

#[doc = "Original function: Runner::~Runner (KMC/kmc_core/kmc_runner.cpp:429)"]
pub fn runner_destructor_runner(_runner: runner) {}

#[doc = "Original function: Runner::RunStage1 (KMC/kmc_core/kmc_runner.cpp:432)"]
pub fn runner_run_stage1(
    runner: &mut runner,
    params: &stage1_params,
) -> Result<stage1_results, String> {
    run_stage1(&mut runner.p_impl, params)
}

#[doc = "Original function: Runner::RunStage2 (KMC/kmc_core/kmc_runner.cpp:437)"]
pub fn runner_run_stage2(
    runner: &runner,
    params: &stage2_params,
) -> Result<stage2_results, String> {
    run_stage2(&runner.p_impl, params)
}

#[doc = "Original function: CKFFWriter::CKFFWriter (KMC/kmc_core/kff_writer.cpp:7)"]
pub fn ckffwriter_ckffwriter(
    path: &str,
    canonical: u8,
    k: u64,
    counter_size: u64,
    min_count: u64,
    max_count: u64,
    encoding: u8,
) -> Result<ckffwriter, String> {
    let mut file = File::create(path).map_err(|_| format!("Cannot open file {path}"))?;
    let mut cur_file_size = 0u64;

    file.write_all(b"KFF").map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(3);

    file.write_all(&[1u8]).map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    file.write_all(&[0u8]).map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    file.write_all(&[encoding]).map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    let unique_kmers = 1u8;
    file.write_all(&[unique_kmers]).map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    file.write_all(&[canonical]).map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    let free_size = 0u32;
    file.write_all(&free_size.to_be_bytes())
        .map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(std::mem::size_of_val(&free_size) as u64);

    let mut index = Vec::new();
    index.push(cur_file_size as i64);

    file.write_all(b"v").map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(1);

    let pairs = [
        ("k", k),
        ("max", 1u64),
        ("data_size", counter_size),
        ("ordered", 1u64),
    ];
    let nb_vars = pairs.len() as u64;
    file.write_all(&nb_vars.to_be_bytes())
        .map_err(|e| e.to_string())?;
    cur_file_size = cur_file_size.wrapping_add(std::mem::size_of_val(&nb_vars) as u64);

    for (key, value) in pairs {
        file.write_all(key.as_bytes()).map_err(|e| e.to_string())?;
        file.write_all(&[0u8]).map_err(|e| e.to_string())?;
        cur_file_size = cur_file_size.wrapping_add(key.len() as u64 + 1);

        file.write_all(&value.to_be_bytes())
            .map_err(|e| e.to_string())?;
        cur_file_size = cur_file_size.wrapping_add(std::mem::size_of_val(&value) as u64);
    }

    Ok(ckffwriter {
        file: Some(file),
        k,
        counter_size,
        min_count,
        max_count,
        index,
        cur_file_size,
        section_part_state: section_part_state::default(),
    })
}

#[doc = "Original function: CKFFWriter::StoreWholeSection (KMC/kmc_core/kff_writer.cpp:72)"]
pub fn ckffwriter_store_whole_section(
    writer: &mut ckffwriter,
    data: &[u8],
    n_recs: u64,
) -> Result<(), String> {
    writer.index.push(writer.cur_file_size as i64);

    let file = writer
        .file
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    file.write_all(b"r").map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(1);

    file.write_all(&n_recs.to_be_bytes())
        .map_err(|e| e.to_string())?;
    writer.cur_file_size = writer
        .cur_file_size
        .wrapping_add(std::mem::size_of_val(&n_recs) as u64);

    let kmer_bytes = (writer.k + 3) / 4;
    let counter_bytes = writer.counter_size;
    let to_write = kmer_bytes.wrapping_add(counter_bytes).wrapping_mul(n_recs) as usize;
    if data.len() < to_write {
        return Err("not enough section data".to_string());
    }
    file.write_all(&data[..to_write])
        .map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(to_write as u64);
    Ok(())
}

#[doc = "Original function: CKFFWriter::InitSection (KMC/kmc_core/kff_writer.cpp:92)"]
pub fn ckffwriter_init_section(writer: &mut ckffwriter) -> Result<(), String> {
    writer.index.push(writer.cur_file_size as i64);

    let file = writer
        .file
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    file.write_all(b"r").map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(1);

    writer.section_part_state.nb_recs = 0;
    writer.section_part_state.where_to_store_nb_recs = writer.cur_file_size;

    let tmp = [0u8; std::mem::size_of::<u64>()];
    file.write_all(&tmp).map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(tmp.len() as u64);
    Ok(())
}

#[doc = "Original function: CKFFWriter::StoreSectionPart (KMC/kmc_core/kff_writer.cpp:110)"]
pub fn ckffwriter_store_section_part(
    writer: &mut ckffwriter,
    data: &[u8],
    n_recs: u64,
) -> Result<(), String> {
    let file = writer
        .file
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    let kmer_bytes = (writer.k + 3) / 4;
    let counter_bytes = writer.counter_size;
    let to_write = kmer_bytes.wrapping_add(counter_bytes).wrapping_mul(n_recs) as usize;
    if data.len() < to_write {
        return Err("not enough section data".to_string());
    }

    writer.section_part_state.nb_recs = writer.section_part_state.nb_recs.wrapping_add(n_recs);
    file.write_all(&data[..to_write])
        .map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(to_write as u64);
    Ok(())
}

#[doc = "Original function: CKFFWriter::FinishSection (KMC/kmc_core/kff_writer.cpp:120)"]
pub fn ckffwriter_finish_section(writer: &mut ckffwriter) -> Result<(), String> {
    let file = writer
        .file
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    file.seek(SeekFrom::Start(
        writer.section_part_state.where_to_store_nb_recs,
    ))
    .map_err(|e| e.to_string())?;
    file.write_all(&writer.section_part_state.nb_recs.to_be_bytes())
        .map_err(|e| e.to_string())?;
    file.seek(SeekFrom::End(0)).map_err(|e| e.to_string())?;
    Ok(())
}

#[doc = "Original function: CKFFWriter::storeIndexPair (KMC/kmc_core/kff_writer.cpp:129)"]
pub fn ckffwriter_store_index_pair(
    writer: &mut ckffwriter,
    section_type: &str,
    val: i64,
    tmp: &mut Vec<u8>,
) -> Result<(), String> {
    let file = writer
        .file
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    let section_byte = section_type
        .as_bytes()
        .first()
        .copied()
        .ok_or_else(|| "empty KFF index section type".to_string())?;
    file.write_all(&[section_byte]).map_err(|e| e.to_string())?;
    writer.cur_file_size = writer.cur_file_size.wrapping_add(1);
    tmp.clear();
    tmp.extend_from_slice(&val.to_be_bytes());
    file.write_all(tmp).map_err(|e| e.to_string())?;
    writer.cur_file_size = writer
        .cur_file_size
        .wrapping_add(std::mem::size_of_val(&val) as u64);
    Ok(())
}

#[doc = "Original function: CKFFWriter::~CKFFWriter (KMC/kmc_core/kff_writer.cpp:138)"]
pub fn ckffwriter_destructor_ckffwriter(writer: &mut ckffwriter) -> Result<(), String> {
    if writer.file.is_none() {
        return Ok(());
    }

    let nb_sections = writer.index.len() as u64 + 1;
    let mut index_size = 1u64;
    index_size = index_size.wrapping_add(std::mem::size_of::<u64>() as u64);
    index_size =
        index_size.wrapping_add(nb_sections.wrapping_mul(1 + std::mem::size_of::<i64>() as u64));
    index_size = index_size.wrapping_add(std::mem::size_of::<i64>() as u64);

    let index_start_pos = writer.cur_file_size;
    let index_end_pos = writer.cur_file_size.wrapping_add(index_size);

    {
        let file = writer.file.as_mut().unwrap();
        file.write_all(b"i").map_err(|e| e.to_string())?;
    }
    writer.cur_file_size = writer.cur_file_size.wrapping_add(1);

    {
        let file = writer.file.as_mut().unwrap();
        file.write_all(&nb_sections.to_be_bytes())
            .map_err(|e| e.to_string())?;
    }
    writer.cur_file_size = writer
        .cur_file_size
        .wrapping_add(std::mem::size_of_val(&nb_sections) as u64);

    let mut tmp = Vec::with_capacity(std::mem::size_of::<i64>());
    if let Some(first) = writer.index.first().copied() {
        ckffwriter_store_index_pair(writer, "v", first - index_end_pos as i64, &mut tmp)?;
    }
    let record_indexes: Vec<i64> = writer.index.iter().copied().skip(1).collect();
    for idx in record_indexes {
        ckffwriter_store_index_pair(writer, "r", idx - index_end_pos as i64, &mut tmp)?;
    }
    ckffwriter_store_index_pair(writer, "v", 0, &mut tmp)?;

    let next_index = 0i64;
    {
        let file = writer.file.as_mut().unwrap();
        file.write_all(&next_index.to_be_bytes())
            .map_err(|e| e.to_string())?;
    }
    writer.cur_file_size = writer
        .cur_file_size
        .wrapping_add(std::mem::size_of_val(&next_index) as u64);

    let mut footer = vec![
        ("first_index", index_start_pos),
        ("min_count", writer.min_count),
        ("max_count", writer.max_count),
        ("counter_size", writer.counter_size),
    ];

    let mut footer_size = 1u64;
    footer_size = footer_size.wrapping_add(std::mem::size_of::<u64>() as u64);
    for (key, value) in &footer {
        footer_size =
            footer_size.wrapping_add(key.len() as u64 + 1 + std::mem::size_of_val(value) as u64);
    }
    footer_size = footer_size
        .wrapping_add("footer_size".len() as u64 + 1 + std::mem::size_of::<u64>() as u64);
    footer.push(("footer_size", footer_size));

    {
        let file = writer.file.as_mut().unwrap();
        file.write_all(b"v").map_err(|e| e.to_string())?;
        let nb_vars = footer.len() as u64;
        file.write_all(&nb_vars.to_be_bytes())
            .map_err(|e| e.to_string())?;
        for (key, value) in footer {
            file.write_all(key.as_bytes()).map_err(|e| e.to_string())?;
            file.write_all(&[0u8]).map_err(|e| e.to_string())?;
            file.write_all(&value.to_be_bytes())
                .map_err(|e| e.to_string())?;
        }
        file.write_all(b"KFF").map_err(|e| e.to_string())?;
        file.flush().map_err(|e| e.to_string())?;
    }
    writer.file.take();
    Ok(())
}

#[doc = "Original function: CKmerBinCompleter::CKmerBinCompleter (KMC/kmc_core/kb_completer.cpp:28)"]
pub fn ckmer_bin_completer_ckmer_bin_completer(
    file_name: String,
    kmer_len: i32,
    signature_len: i32,
    cutoff_min: u32,
    cutoff_max: u64,
    counter_max: u64,
    lut_prefix_len: u32,
    both_strands: bool,
    without_output: bool,
    use_strict_mem: bool,
    kmer_t_size: u32,
    output_type: OutputType,
) -> ckmer_bin_completer {
    ckmer_bin_completer {
        kmer_file_name: format!("{file_name}.kmc_suf"),
        lut_file_name: format!("{file_name}.kmc_pre"),
        file_name,
        n_unique: 0,
        n_cutoff_min: 0,
        n_cutoff_max: 0,
        n_total: 0,
        n_recs: 0,
        lut_pos: 0,
        sig_map_size: 0,
        sig_map: Vec::new(),
        counter_size: 0,
        use_strict_mem,
        cutoff_min,
        cutoff_max: cutoff_max as u32,
        counter_max: counter_max as u32,
        lut_prefix_len,
        kmer_t_size,
        kmer_len,
        signature_len,
        both_strands,
        without_output,
        output_type,
        s_mapper: csignature_mapper_csignature_mapper(signature_len as u32, 1),
        ready_bins: Vec::new(),
        strict_bins: Vec::new(),
        out_kmer: Vec::new(),
        out_lut: Vec::new(),
        out_files: None,
        bin_signatures: Vec::new(),
        kff_writer_path: None,
        kff_writer: None,
        stage2_initialized: false,
    }
}

pub fn ckmer_bin_completer_process_bins_first_stage(
    completer: &mut ckmer_bin_completer,
) -> Result<(), String> {
    let ready = std::mem::take(&mut completer.ready_bins);
    ckmer_bin_completer_process_bins_first_stage_from_queue(
        completer,
        ready.into_iter().map(Ok),
        false,
        ckmer_bin_completer_complete_bin,
    )
}

#[doc = "Original function: CKmerBinCompleter::ProcessBinsFirstStage (KMC/kmc_core/kb_completer.cpp:59)"]
fn ckmer_bin_completer_process_bins_first_stage_from_queue<T>(
    completer: &mut ckmer_bin_completer,
    bins: impl IntoIterator<Item = Result<T, String>>,
    stream_kmc: bool,
    mut complete: impl FnMut(&mut ckmer_bin_completer, T) -> Result<(), String>,
) -> Result<(), String> {
    ckmer_bin_completer_begin_first_stage(completer, stream_kmc)?;
    for result in bins {
        complete(completer, result?)?;
    }
    Ok(())
}

fn ckmer_bin_completer_complete_arena_bin(
    completer: &mut ckmer_bin_completer,
    (bin, mut lease): (arena_compacted_kmer_bin, bin_sorting_reservation<'_>),
) -> Result<(), String> {
    let geometry = lease.layout;
    let bytes = lease.reserve();
    let data = &bytes[geometry.second..geometry.second + geometry.suffixes];
    let lut_start = geometry.lut_offset();
    let lut = bytes[lut_start..lut_start + geometry.lut]
        .chunks_exact(8)
        .map(|entry| u64::from_ne_bytes(entry.try_into().unwrap()));
    ckmer_bin_completer_complete_bin_parts(completer, bin.id, data, bin.packs, lut, bin.totals)
}

fn ckmer_bin_completer_begin_first_stage(
    completer: &mut ckmer_bin_completer,
    stream_kmc: bool,
) -> Result<(), String> {
    completer.counter_size = u64::from(calc_counter_size(
        u64::from(completer.cutoff_max),
        u64::from(completer.counter_max),
    ));

    if completer.output_type == OutputType::KMC {
        completer.sig_map_size = 1u32
            .wrapping_shl((completer.signature_len as u32).wrapping_mul(2))
            .wrapping_add(1);
        completer.sig_map = vec![0; completer.sig_map_size as usize];
        if completer.s_mapper.map_size != completer.sig_map_size {
            completer.s_mapper =
                csignature_mapper_csignature_mapper(completer.signature_len as u32, 1);
        }
        completer.bin_signatures = vec![Vec::new(); completer.s_mapper.n_bins as usize];
        for (signature, &bin) in completer.s_mapper.signature_map.iter().enumerate() {
            if let Some(signatures) = completer.bin_signatures.get_mut(bin as usize) {
                signatures.push(signature);
            }
        }
        completer.lut_pos = 0;
    }

    completer.n_recs = 0;
    completer.n_unique = 0;
    completer.n_cutoff_min = 0;
    completer.n_cutoff_max = 0;
    completer.n_total = 0;
    completer.out_kmer.clear();
    completer.out_lut.clear();

    if !completer.without_output {
        match completer.output_type {
            OutputType::KMC => {
                if stream_kmc {
                    let open = |path: &str| {
                        File::create(path)
                            .map(std::io::BufWriter::new)
                            .map_err(|error| format!("{path}: {error}"))
                    };
                    let mut suf = open(&completer.kmer_file_name)?;
                    let mut pre = open(&completer.lut_file_name)?;
                    suf.write_all(b"KMCS").map_err(|error| error.to_string())?;
                    pre.write_all(b"KMCP").map_err(|error| error.to_string())?;
                    completer.out_files = Some((suf, pre));
                } else {
                    completer.out_lut.extend_from_slice(b"KMCP");
                    completer.out_kmer.extend_from_slice(b"KMCS");
                }
            }
            OutputType::KFF => {
                let path = format!("{}.kff", completer.file_name);
                completer.kff_writer_path = Some(path.clone());
                completer.kff_writer = Some(ckffwriter_ckffwriter(
                    &path,
                    completer.both_strands as u8,
                    completer.kmer_len as u64,
                    completer.counter_size,
                    completer.cutoff_min as u64,
                    completer.cutoff_max as u64,
                    0b0001_1011,
                )?);
            }
        }
    }

    Ok(())
}

fn ckmer_bin_completer_complete_bin(
    completer: &mut ckmer_bin_completer,
    bin: compacted_kmer_bin,
) -> Result<(), String> {
    let (bin_id, data, data_packs, lut, n_unique, n_cutoff_min, n_cutoff_max, n_total) = bin;
    let lut = lut
        .chunks_exact(8)
        .map(|entry| u64::from_le_bytes(entry.try_into().unwrap()));
    ckmer_bin_completer_complete_bin_parts(
        completer,
        bin_id,
        &data,
        data_packs,
        lut,
        [n_unique, n_cutoff_min, n_cutoff_max, n_total],
    )
}

fn ckmer_bin_completer_complete_bin_parts(
    completer: &mut ckmer_bin_completer,
    bin_id: i32,
    data: &[u8],
    data_packs: Vec<(u64, u64)>,
    lut: impl Iterator<Item = u64>,
    [n_unique, n_cutoff_min, n_cutoff_max, n_total]: [u64; 4],
) -> Result<(), String> {
    if !completer.without_output {
        match completer.output_type {
            OutputType::KMC => {
                let suffix: &mut dyn Write = if let Some((suf, _)) = &mut completer.out_files {
                    if !completer.out_kmer.is_empty() {
                        suf.write_all(&completer.out_kmer)
                            .map_err(|error| error.to_string())?;
                        completer.out_kmer.clear();
                    }
                    suf
                } else {
                    &mut completer.out_kmer
                };
                for (from, to) in data_packs {
                    let from = from as usize;
                    let to = (to as usize).min(data.len());
                    if from < to {
                        suffix
                            .write_all(&data[from..to])
                            .map_err(|error| error.to_string())?;
                    }
                }
            }
            OutputType::KFF => {
                let rec_size =
                    ((completer.kmer_len as u64 + 3) / 4).wrapping_add(completer.counter_size);
                let writer = completer
                    .kff_writer
                    .as_mut()
                    .ok_or_else(|| "KFF writer is closed".to_string())?;
                for (from, to) in data_packs {
                    let from = from as usize;
                    let to = (to as usize).min(data.len());
                    if from < to {
                        ckffwriter_store_whole_section(
                            writer,
                            &data[from..to],
                            (to as u64).wrapping_sub(from as u64) / rec_size,
                        )?;
                    }
                }
            }
        }
    }

    if !completer.without_output && completer.output_type == OutputType::KMC {
        for x in lut {
            completer
                .out_lut
                .extend_from_slice(&completer.n_recs.to_le_bytes());
            completer.n_recs = completer.n_recs.wrapping_add(x);
        }
    }

    completer.n_unique = completer.n_unique.wrapping_add(n_unique);
    completer.n_cutoff_min = completer.n_cutoff_min.wrapping_add(n_cutoff_min);
    completer.n_cutoff_max = completer.n_cutoff_max.wrapping_add(n_cutoff_max);
    completer.n_total = completer.n_total.wrapping_add(n_total);

    if completer.output_type == OutputType::KMC {
        if let Some(signatures) = completer.bin_signatures.get(bin_id as usize) {
            for &signature in signatures {
                completer.sig_map[signature] = completer.lut_pos;
            }
        }
        completer.lut_pos = completer.lut_pos.wrapping_add(1);
    }
    if let Some((_, pre)) = &mut completer.out_files {
        pre.write_all(&completer.out_lut)
            .map_err(|error| error.to_string())?;
        completer.out_lut.clear();
    }
    Ok(())
}

pub fn ckmer_bin_completer_process_bins_second_stage(
    completer: &mut ckmer_bin_completer,
) -> Result<(), String> {
    let bins = if completer.use_strict_mem {
        std::mem::take(&mut completer.strict_bins)
    } else {
        Vec::new()
    };
    let parts = bins.into_iter().map(
        |(bin_id, suffix, lut, unique, below, above, total, last_in_bin)| {
            Ok(strict_bin_part {
                bin_id,
                suffix,
                lut,
                totals: [unique, below, above, total],
                last_in_bin,
            })
        },
    );
    ckmer_bin_completer_process_bins_second_stage_from_queue(completer, parts)
}

#[doc = "Original function: CKmerBinCompleter::ProcessBinsSecondStage (KMC/kmc_core/kb_completer.cpp:227)"]
fn ckmer_bin_completer_process_bins_second_stage_from_queue(
    completer: &mut ckmer_bin_completer,
    parts: impl IntoIterator<Item = Result<strict_bin_part, String>>,
) -> Result<(), String> {
    let mut current_bin = None;
    let mut kff_section_open = false;
    for part in parts {
        let part = part?;
        if current_bin.is_some_and(|id| id != part.bin_id) {
            return Err("Interleaved strict bin parts".to_string());
        }
        current_bin = Some(part.bin_id);
        if !completer.without_output && !part.suffix.is_empty() {
            if completer.output_type == OutputType::KFF {
                let writer = completer
                    .kff_writer
                    .as_mut()
                    .ok_or("KFF writer is closed")?;
                if !kff_section_open {
                    ckffwriter_init_section(writer)?;
                    kff_section_open = true;
                }
                let record_size = (writer.k as usize).div_ceil(4) + writer.counter_size as usize;
                if record_size == 0 || part.suffix.len() % record_size != 0 {
                    return Err("Invalid strict KFF record size".to_string());
                }
                ckffwriter_store_section_part(
                    writer,
                    &part.suffix,
                    (part.suffix.len() / record_size) as u64,
                )?;
            } else if let Some((suf, _)) = &mut completer.out_files {
                suf.write_all(&part.suffix)
                    .map_err(|error| error.to_string())?;
            } else {
                completer.out_kmer.extend_from_slice(&part.suffix);
            }
        }
        for chunk in part.lut.chunks_exact(8) {
            let count = u64::from_le_bytes(chunk.try_into().unwrap());
            if !completer.without_output {
                completer
                    .out_lut
                    .extend_from_slice(&completer.n_recs.to_le_bytes());
            }
            completer.n_recs = completer.n_recs.wrapping_add(count);
        }
        if let Some((_, pre)) = &mut completer.out_files {
            pre.write_all(&completer.out_lut)
                .map_err(|error| error.to_string())?;
            completer.out_lut.clear();
        }
        if part.last_in_bin {
            let [unique, below, above, total] = part.totals;
            completer.n_unique = completer.n_unique.wrapping_add(unique);
            completer.n_cutoff_min = completer.n_cutoff_min.wrapping_add(below);
            completer.n_cutoff_max = completer.n_cutoff_max.wrapping_add(above);
            completer.n_total = completer.n_total.wrapping_add(total);
            if completer.output_type == OutputType::KMC {
                if let Some(signatures) = completer.bin_signatures.get(part.bin_id as usize) {
                    for &signature in signatures {
                        completer.sig_map[signature] = completer.lut_pos;
                    }
                }
                completer.lut_pos = completer.lut_pos.wrapping_add(1);
            }
            if kff_section_open {
                ckffwriter_finish_section(completer.kff_writer.as_mut().unwrap())?;
                kff_section_open = false;
            }
            current_bin = None;
        }
    }
    if current_bin.is_some() {
        return Err("Incomplete strict bin output".to_string());
    }

    if !completer.without_output && completer.output_type == OutputType::KMC {
        completer.out_kmer.extend_from_slice(b"KMCS");
        completer
            .out_lut
            .extend_from_slice(&completer.n_recs.to_le_bytes());
        for val in &completer.sig_map {
            completer.out_lut.extend_from_slice(&val.to_le_bytes());
        }

        let mut offset = 0u32;
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.kmer_len as u64, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, 0, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.counter_size, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.lut_prefix_len as u64, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.signature_len as u64, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.cutoff_min as u64, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, completer.cutoff_max as u64, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(
            &mut completer.out_lut,
            completer
                .n_unique
                .wrapping_sub(completer.n_cutoff_min)
                .wrapping_sub(completer.n_cutoff_max),
            8,
        );
        offset = offset.wrapping_add(8);
        ckmer_bin_completer_store_uint(
            &mut completer.out_lut,
            if completer.both_strands { 0 } else { 1 },
            1,
        );
        offset = offset.wrapping_add(1);
        for _ in 0..27 {
            ckmer_bin_completer_store_uint(&mut completer.out_lut, 0, 1);
            offset = offset.wrapping_add(1);
        }
        ckmer_bin_completer_store_uint(&mut completer.out_lut, 0x200, 4);
        offset = offset.wrapping_add(4);
        ckmer_bin_completer_store_uint(&mut completer.out_lut, offset as u64, 4);
        completer.out_lut.extend_from_slice(b"KMCP");

        if let Some((mut suf, mut pre)) = completer.out_files.take() {
            suf.write_all(&completer.out_kmer)
                .and_then(|_| suf.flush())
                .map_err(|error| error.to_string())?;
            pre.write_all(&completer.out_lut)
                .and_then(|_| pre.flush())
                .map_err(|error| error.to_string())?;
        } else {
            let mut kmer_file =
                File::create(&completer.kmer_file_name).map_err(|err| err.to_string())?;
            let mut lut_file =
                File::create(&completer.lut_file_name).map_err(|err| err.to_string())?;
            kmer_file
                .write_all(&completer.out_kmer)
                .map_err(|err| err.to_string())?;
            lut_file
                .write_all(&completer.out_lut)
                .map_err(|err| err.to_string())?;
        }
    }
    if completer.output_type == OutputType::KMC {
        completer.sig_map.clear();
    }
    Ok(())
}

#[doc = "Original function: CKmerBinCompleter::GetTotal (KMC/kmc_core/kb_completer.cpp:330)"]
pub fn ckmer_bin_completer_get_total(completer: &ckmer_bin_completer) -> (u64, u64, u64, u64) {
    (
        completer.n_unique,
        completer.n_cutoff_min,
        completer.n_cutoff_max,
        completer.n_total,
    )
}

#[doc = "Original function: CKmerBinCompleter::store_uint (KMC/kmc_core/kb_completer.cpp:340)"]
pub fn ckmer_bin_completer_store_uint(out: &mut Vec<u8>, x: u64, size: u32) -> bool {
    for i in 0..size {
        out.push(((x >> (i * 8)) & 0xff) as u8);
    }
    true
}

#[doc = "Original function: CKmerBinCompleter::InitStage2 (KMC/kmc_core/kb_completer.cpp:350)"]
pub fn ckmer_bin_completer_init_stage2(completer: &mut ckmer_bin_completer) {
    completer.stage2_initialized = true;
}

#[doc = "Original function: CSmallKCompleter::CSmallKCompleter (KMC/kmc_core/kb_completer.h:123)"]
pub fn csmall_kcompleter_csmall_kcompleter(
    lut_prefix_len: u32,
    cutoff_max: u64,
    cutoff_min: u32,
    counter_max: u64,
    both_strands: bool,
    kmer_len: u32,
    without_output: bool,
    mem_tot_small_k_completer: i64,
    output_file_name: String,
    output_type: OutputType,
) -> csmall_kcompleter {
    csmall_kcompleter {
        lut_prefix_len,
        cutoff_max,
        cutoff_min,
        counter_max,
        both_strands,
        kmer_len,
        without_output,
        mem_tot_small_k_completer,
        output_file_name,
        output_type,
        ..Default::default()
    }
}

#[doc = "Original function: CSmallKCompleter::store_uint (KMC/kmc_core/kb_completer.h:140)"]
pub fn csmall_kcompleter_store_uint(out: &mut Vec<u8>, x: u64, size: u32) -> bool {
    for i in 0..size {
        out.push(((x >> (i * 8)) & 0xff) as u8);
    }
    true
}

#[doc = "Original function: CSmallKCompleter::CompleteKMCFormat (KMC/kmc_core/kb_completer.h:149)"]
pub fn csmall_kcompleter_complete_kmcformat(
    completer: &mut csmall_kcompleter,
    result: &csmall_kbuf,
) -> bool {
    let counter_size = if completer.counter_max == 1 {
        0
    } else {
        let byte_log = |x: u64| -> u64 {
            if x < (1 << 8) {
                1
            } else if x < (1 << 16) {
                2
            } else if x < (1 << 24) {
                3
            } else if x < (1u64 << 32) {
                4
            } else if x < (1u64 << 40) {
                5
            } else if x < (1u64 << 48) {
                6
            } else if x < (1u64 << 56) {
                7
            } else {
                8
            }
        };
        byte_log(completer.cutoff_max).min(byte_log(completer.counter_max))
    };
    let kmer_suf_bytes = (completer.kmer_len - completer.lut_prefix_len) / 4;
    if !completer.without_output {
        completer.out_pre.clear();
        completer.out_suf.clear();
        completer.out_pre.extend_from_slice(b"KMCP");
        completer.out_suf.extend_from_slice(b"KMCS");
    }

    let mut lut = Vec::<u64>::new();
    let mut prev_prefix = 0u64;
    let mut kmer_no = 0u64;
    if !completer.without_output {
        lut.push(0);
    }

    let limit = if completer.kmer_len >= 32 {
        result.buf.len() as u64
    } else {
        (1u64 << (2 * completer.kmer_len)).min(result.buf.len() as u64)
    };
    for kmer_data in 0..limit {
        if !completer.without_output {
            let prefix = kmer_data >> (2 * (completer.kmer_len - completer.lut_prefix_len));
            if prefix != prev_prefix {
                prev_prefix = prefix;
                lut.push(kmer_no);
            }
        }
        let count = result
            .buf
            .get(kmer_data as usize)
            .copied()
            .unwrap_or_default();
        if count != 0 {
            completer.n_unique = completer.n_unique.wrapping_add(1);
            if count < completer.cutoff_min as u64 {
                completer.n_cutoff_min = completer.n_cutoff_min.wrapping_add(1);
            } else if count > completer.cutoff_max {
                completer.n_cutoff_max = completer.n_cutoff_max.wrapping_add(1);
            } else {
                kmer_no = kmer_no.wrapping_add(1);
                if !completer.without_output {
                    for j in (0..kmer_suf_bytes).rev() {
                        completer
                            .out_suf
                            .push(((kmer_data >> (j * 8)) & 0xff) as u8);
                    }
                    let stored_count = count.min(completer.counter_max);
                    for j in 0..counter_size {
                        completer
                            .out_suf
                            .push(((stored_count >> (j * 8)) & 0xff) as u8);
                    }
                }
            }
        }
    }

    if !completer.without_output {
        lut.resize(1usize << (2 * completer.lut_prefix_len), kmer_no);
        for value in lut {
            completer.out_pre.extend_from_slice(&value.to_le_bytes());
        }
        let mut offset = 0u32;
        csmall_kcompleter_store_uint(&mut completer.out_pre, completer.kmer_len as u64, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, 0, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, counter_size, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, completer.lut_prefix_len as u64, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, completer.cutoff_min as u64, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, completer.cutoff_max, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(
            &mut completer.out_pre,
            completer
                .n_unique
                .wrapping_sub(completer.n_cutoff_min)
                .wrapping_sub(completer.n_cutoff_max),
            8,
        );
        offset = offset.wrapping_add(8);
        csmall_kcompleter_store_uint(
            &mut completer.out_pre,
            if completer.both_strands { 0 } else { 1 },
            1,
        );
        offset = offset.wrapping_add(1);
        for _ in 0..3 {
            csmall_kcompleter_store_uint(&mut completer.out_pre, 0, 1);
            offset = offset.wrapping_add(1);
        }
        csmall_kcompleter_store_uint(&mut completer.out_pre, completer.cutoff_max >> 32, 4);
        offset = offset.wrapping_add(4);
        for _ in 0..20 {
            csmall_kcompleter_store_uint(&mut completer.out_pre, 0, 1);
            offset = offset.wrapping_add(1);
        }
        csmall_kcompleter_store_uint(&mut completer.out_pre, 0, 4);
        offset = offset.wrapping_add(4);
        csmall_kcompleter_store_uint(&mut completer.out_pre, offset as u64, 4);
        completer.out_pre.extend_from_slice(b"KMCP");
        completer.out_suf.extend_from_slice(b"KMCS");

        let pre_file_name = format!("{}.kmc_pre", completer.output_file_name);
        let suf_file_name = format!("{}.kmc_suf", completer.output_file_name);
        let mut pre_file = match File::create(&pre_file_name) {
            Ok(file) => file,
            Err(_) => return false,
        };
        let mut suf_file = match File::create(&suf_file_name) {
            Ok(file) => file,
            Err(_) => return false,
        };
        if pre_file.write_all(&completer.out_pre).is_err() {
            return false;
        }
        if suf_file.write_all(&completer.out_suf).is_err() {
            return false;
        }
    }
    true
}

#[doc = "Original function: CSmallKCompleter::CompleteKFFFormat (KMC/kmc_core/kb_completer.h:311)"]
pub fn csmall_kcompleter_complete_kffformat(
    completer: &mut csmall_kcompleter,
    result: &csmall_kbuf,
) -> Result<bool, String> {
    let counter_size = if completer.counter_max == 1 {
        0
    } else {
        let byte_log = |x: u64| -> u64 {
            if x < (1 << 8) {
                1
            } else if x < (1 << 16) {
                2
            } else if x < (1 << 24) {
                3
            } else if x < (1u64 << 32) {
                4
            } else if x < (1u64 << 40) {
                5
            } else if x < (1u64 << 48) {
                6
            } else if x < (1u64 << 56) {
                7
            } else {
                8
            }
        };
        byte_log(completer.cutoff_max).min(byte_log(completer.counter_max))
    };

    let mut kff_writer = if !completer.without_output {
        let path = format!("{}.kff", completer.output_file_name);
        completer.kff_writer_path = Some(path.clone());
        let mut writer = ckffwriter_ckffwriter(
            &path,
            completer.both_strands as u8,
            completer.kmer_len as u64,
            counter_size,
            completer.cutoff_min as u64,
            completer.cutoff_max,
            0b0001_1011,
        )?;
        ckffwriter_init_section(&mut writer)?;
        Some(writer)
    } else {
        None
    };

    let kmer_bytes = (completer.kmer_len + 3) / 4;
    let rec_bytes = kmer_bytes as u64 + counter_size;
    let mut buff = Vec::new();
    let buff_size = if rec_bytes == 0 {
        0
    } else {
        (completer.mem_tot_small_k_completer.max(0) as u64 / rec_bytes) * rec_bytes
    };
    let limit = if completer.kmer_len >= 32 {
        result.buf.len() as u64
    } else {
        (1u64 << (2 * completer.kmer_len)).min(result.buf.len() as u64)
    };
    for kmer_data in 0..limit {
        let count = result
            .buf
            .get(kmer_data as usize)
            .copied()
            .unwrap_or_default();
        if count != 0 {
            completer.n_unique = completer.n_unique.wrapping_add(1);
            if count < completer.cutoff_min as u64 {
                completer.n_cutoff_min = completer.n_cutoff_min.wrapping_add(1);
            } else if count > completer.cutoff_max {
                completer.n_cutoff_max = completer.n_cutoff_max.wrapping_add(1);
            } else if !completer.without_output {
                let stored_count = count.min(completer.counter_max);
                for j in (0..kmer_bytes).rev() {
                    buff.push(((kmer_data >> (j * 8)) & 0xff) as u8);
                }
                for j in (0..counter_size).rev() {
                    buff.push(((stored_count >> (j * 8)) & 0xff) as u8);
                }
                if buff_size != 0 && buff.len() as u64 == buff_size {
                    if let Some(writer) = kff_writer.as_mut() {
                        ckffwriter_store_section_part(
                            writer,
                            &buff,
                            buff.len() as u64 / rec_bytes,
                        )?;
                    }
                    buff.clear();
                }
            }
        }
    }
    if let Some(mut writer) = kff_writer {
        if !buff.is_empty() {
            ckffwriter_store_section_part(&mut writer, &buff, buff.len() as u64 / rec_bytes)?;
        }
        ckffwriter_finish_section(&mut writer)?;
        ckffwriter_destructor_ckffwriter(&mut writer)?;
    }
    Ok(true)
}

#[doc = "Original function: CSmallKCompleter::Complete (KMC/kmc_core/kb_completer.h:380)"]
pub fn csmall_kcompleter_complete(
    completer: &mut csmall_kcompleter,
    result: &csmall_kbuf,
) -> Result<bool, String> {
    match completer.output_type {
        OutputType::KMC => Ok(csmall_kcompleter_complete_kmcformat(completer, result)),
        OutputType::KFF => csmall_kcompleter_complete_kffformat(completer, result),
    }
}

#[doc = "Original function: CSmallKCompleter::GetTotal (KMC/kmc_core/kb_completer.h:396)"]
pub fn csmall_kcompleter_get_total(completer: &csmall_kcompleter) -> (u64, u64, u64) {
    (
        completer.n_unique,
        completer.n_cutoff_min,
        completer.n_cutoff_max,
    )
}

#[doc = "Original function: CWKmerBinCompleter::CWKmerBinCompleter (KMC/kmc_core/kb_completer.cpp:363)"]
pub fn cwkmer_bin_completer_cwkmer_bin_completer(
    completer: ckmer_bin_completer,
) -> cwkmer_bin_completer {
    cwkmer_bin_completer {
        kbc: Some(completer),
    }
}

#[doc = "Original function: CWKmerBinCompleter::InitStage2 (KMC/kmc_core/kb_completer.cpp:368)"]
pub fn cwkmer_bin_completer_init_stage2(wrapper: &mut cwkmer_bin_completer) {
    if let Some(kbc) = wrapper.kbc.as_mut() {
        ckmer_bin_completer_init_stage2(kbc);
    }
}

#[doc = "Original function: CWKmerBinCompleter::operator() (KMC/kmc_core/kb_completer.cpp:375)"]
pub fn cwkmer_bin_completer_operator(
    wrapper: &mut cwkmer_bin_completer,
    first_stage: bool,
) -> Result<(), String> {
    if let Some(kbc) = wrapper.kbc.as_mut() {
        if first_stage {
            ckmer_bin_completer_process_bins_first_stage(kbc)
        } else {
            ckmer_bin_completer_process_bins_second_stage(kbc)
        }
    } else {
        Ok(())
    }
}

#[doc = "Original function: CWKmerBinCompleter::GetTotal (KMC/kmc_core/kb_completer.cpp:385)"]
pub fn cwkmer_bin_completer_get_total(wrapper: &cwkmer_bin_completer) -> (u64, u64, u64, u64) {
    wrapper
        .kbc
        .as_ref()
        .map(ckmer_bin_completer_get_total)
        .unwrap_or_default()
}

#[doc = "Original function: CKmerBinCollector::CKmerBinCollector (KMC/kmc_core/kb_collector.cpp:14)"]
pub fn ckmer_bin_collector_ckmer_bin_collector(
    buffer_size: u32,
    bin_no: u32,
    kmer_len: u32,
    max_x: u32,
    both_strands: bool,
) -> ckmer_bin_collector {
    ckmer_bin_collector {
        bin_no,
        kmer_len,
        buffer: Vec::new(),
        buffer_size,
        max_x,
        both_strands,
        kmer_bytes: (kmer_len + 3) / 4,
        ..Default::default()
    }
}

#[doc = "Original function: CKmerBinCollector::PutExtendedKmer (KMC/kmc_core/kb_collector.cpp:34)"]
pub fn ckmer_bin_collector_put_extended_kmer(
    collector: &mut ckmer_bin_collector,
    seq: &[u8],
    n: u32,
) {
    const MAX_SUPER_KMERS_EXPANDER_PACK: u32 = 1 << 12;
    if collector.super_kmer_no >= MAX_SUPER_KMERS_EXPANDER_PACK {
        collector.expander_parts.push((
            (collector.buffer_pos as u64).wrapping_sub(collector.prev_pos),
            (collector.n_plus_x_recs as u64).wrapping_sub(collector.prev_n_plus_x_recs),
        ));
        collector.prev_pos = collector.buffer_pos as u64;
        collector.prev_n_plus_x_recs = collector.n_plus_x_recs as u64;
        collector.super_kmer_no = 0;
    }

    let bytes = 1u32.wrapping_add(n.wrapping_add(3) / 4);
    if collector.buffer_pos.wrapping_add(bytes) > collector.buffer_size {
        ckmer_bin_collector_flush_part(collector, true);
        collector.buffer_pos = 0;
        collector.n_recs = 0;
        collector.n_super_kmers = 0;
        collector.n_plus_x_recs = 0;
    }

    if collector.buffer.is_empty() {
        if let Some(pool) = &collector.pmm_bins {
            collector.buffer = pool.take();
        }
        collector.buffer.resize(collector.buffer_size as usize, 0);
    }
    let begin = collector.buffer_pos as usize;
    let end = begin + bytes as usize;
    let output = &mut collector.buffer[begin..end];
    output[0] = n.wrapping_sub(collector.kmer_len) as u8;
    let symbols = &seq[..n as usize];
    let groups = symbols.chunks_exact(4);
    let tail = match groups.remainder() {
        &[a] => a << 6,
        &[a, b] => (a << 6) | (b << 4),
        &[a, b, c] => (a << 6) | (b << 4) | (c << 2),
        _ => 0,
    };
    for (byte, group) in output[1..].iter_mut().zip(groups) {
        *byte = (group[0] << 6) | (group[1] << 4) | (group[2] << 2) | group[3];
    }
    if n % 4 != 0 {
        *output.last_mut().unwrap() = tail;
    }
    collector.buffer_pos += bytes;

    collector.n_super_kmers = collector.n_super_kmers.wrapping_add(1);
    collector.n_recs = collector
        .n_recs
        .wrapping_add(n.wrapping_sub(collector.kmer_len).wrapping_add(1));
    if collector.max_x != 0 {
        if !collector.both_strands {
            collector.n_plus_x_recs = collector.n_plus_x_recs.wrapping_add(1u32.wrapping_add(
                n.wrapping_sub(collector.kmer_len) / collector.max_x.wrapping_add(1),
            ));
        } else if n >= collector.kmer_len && collector.kmer_len >= 4 {
            match collector.max_x {
                1 => ckmer_bin_collector_update_n_plus_x_recs::<2>(collector, symbols),
                2 => ckmer_bin_collector_update_n_plus_x_recs::<3>(collector, symbols),
                3 => ckmer_bin_collector_update_n_plus_x_recs::<4>(collector, symbols),
                _ => {}
            }
        }
    }
}

#[doc = "Original function: CKmerBinCollector::update_n_plus_x_recs (KMC/kmc_core/kb_collector.h:66)"]
fn ckmer_bin_collector_update_n_plus_x_recs<const DIVISOR: u32>(
    collector: &mut ckmer_bin_collector,
    seq: &[u8],
) {
    use std::cmp::Ordering::Equal;
    let k = collector.kmer_len as usize;
    let mut kmer = (seq[0] << 6) | (seq[1] << 4) | (seq[2] << 2) | seq[3];
    let mut rev = ((3 - seq[k - 1]) << 6)
        | ((3 - seq[k - 2]) << 4)
        | ((3 - seq[k - 3]) << 2)
        | (3 - seq[k - 4]);
    let mut x = 0u32;
    let mut state = kmer.cmp(&rev);
    let mut records = 1u32;
    for (&forward, &reverse) in seq[4..].iter().zip(&seq[k..]) {
        kmer = (kmer << 2) | forward;
        rev = (rev >> 2) | ((3 - reverse) << 6);
        let next = kmer.cmp(&rev);
        if state != next {
            records += 1 + x / DIVISOR;
            x = 0;
            state = next;
        } else if state == Equal {
            records += 1;
        } else {
            x += 1;
        }
    }
    collector.n_plus_x_recs = collector.n_plus_x_recs.wrapping_add(records + x / DIVISOR);
}

#[doc = "Original function: CKmerBinCollector::Flush (KMC/kmc_core/kb_collector.cpp:93)"]
pub fn ckmer_bin_collector_flush(collector: &mut ckmer_bin_collector) {
    ckmer_bin_collector_flush_part(collector, collector.pmm_bins.is_some());
}

fn ckmer_bin_collector_flush_part(collector: &mut ckmer_bin_collector, take_buffer: bool) {
    if collector.prev_pos < collector.buffer_pos as u64 {
        collector.expander_parts.push((
            (collector.buffer_pos as u64) - collector.prev_pos,
            (collector.n_plus_x_recs as u64).wrapping_sub(collector.prev_n_plus_x_recs),
        ));
    }
    collector.prev_pos = 0;
    collector.prev_n_plus_x_recs = 0;
    collector.super_kmer_no = 0;

    let data = if take_buffer {
        let mut buffer = std::mem::take(&mut collector.buffer);
        buffer.truncate(collector.buffer_pos as usize);
        buffer
    } else {
        collector.buffer[..collector.buffer_pos as usize].to_vec()
    };
    let expander_parts = std::mem::take(&mut collector.expander_parts);
    if let Some(queue) = &collector.bin_part_queue {
        let bytes = data.len();
        if !cbin_part_queue_push_to_channel(queue, collector.bin_no as i32, data, expander_parts) {
            collector.queue_closed = true;
            return;
        }
        if let Some(desc) = &collector.bd {
            cbin_desc_update(
                &mut desc.lock().unwrap(),
                collector.bin_no as i32,
                bytes as i64,
                u64::from(collector.n_recs),
                u64::from(collector.n_plus_x_recs),
                u64::from(collector.n_super_kmers),
            );
        }
    } else {
        collector.flushed_parts.push((
            collector.bin_no,
            data,
            expander_parts,
            collector.n_recs,
            collector.n_plus_x_recs,
            collector.n_super_kmers,
        ));
    }
}

#[doc = "Original function: CBigKmerBinReader::CBigKmerBinReader (KMC/kmc_core/bkb_reader.cpp:19)"]
pub fn cbig_kmer_bin_reader_cbig_kmer_bin_reader(
    sm_mem_part_input_file: u64,
    kmer_len: u32,
) -> cbig_kmer_bin_reader {
    cbig_kmer_bin_reader {
        sm_mem_part_input_file,
        kmer_len,
        ..Default::default()
    }
}

#[doc = "Original function: CBigKmerBinReader::ProcessBigBin (KMC/kmc_core/bkb_reader.cpp:33)"]
pub fn cbig_kmer_bin_reader_process_big_bin(reader: &mut cbig_kmer_bin_reader) {
    let big_bins = std::mem::take(&mut reader.big_bins);
    for (bin_id, file_data, size) in big_bins {
        let max_chunk = reader.sm_mem_part_input_file as usize;
        if max_chunk == 0 {
            reader.removed_size = reader.removed_size.wrapping_add(size);
            reader.processed_big_bins = reader.processed_big_bins.wrapping_add(1);
            continue;
        }
        let mut input_pos = 0usize;
        let mut carry = Vec::new();
        while input_pos < file_data.len() || !carry.is_empty() {
            let free = max_chunk.saturating_sub(carry.len());
            let take = if free == 0 {
                0
            } else {
                std::cmp::min(free, file_data.len().saturating_sub(input_pos))
            };
            if take != 0 {
                carry.extend_from_slice(&file_data[input_pos..input_pos + take]);
                input_pos += take;
            }
            let end_pos = cbig_kmer_bin_reader_complete_prefix(&carry, reader.kmer_len);
            if end_pos != 0 {
                reader
                    .emitted_parts
                    .push((bin_id, carry[..end_pos].to_vec()));
                carry.drain(..end_pos);
            } else if input_pos >= file_data.len() || carry.len() >= max_chunk {
                reader.emitted_parts.push((bin_id, carry.clone()));
                carry.clear();
            }
        }
        reader.removed_size = reader.removed_size.wrapping_add(size);
        reader.processed_big_bins = reader.processed_big_bins.wrapping_add(1);
    }
    reader.completed = true;
}

#[doc = "Original function: CBigKmerBinReader::ProcessBigBin (KMC/kmc_core/bkb_reader.cpp:33)"]
fn cbig_kmer_bin_reader_process_stream(
    mut source: impl Read,
    k: u32,
    part_bytes: usize,
    mut emit: impl FnMut(&[u8]) -> bool,
) -> Result<Option<u64>, String> {
    let mut buffer = vec![0u8; part_bytes];
    let mut carried = 0;
    let mut read = 0u64;
    loop {
        let added = match source.read(&mut buffer[carried..]) {
            Ok(added) => added,
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error.to_string()),
        };
        if added == 0 {
            return if carried == 0 {
                Ok(Some(read))
            } else {
                Err("Truncated super-k-mer bin".to_string())
            };
        }
        read += added as u64;
        let buffered = carried + added;
        let complete = cbig_kmer_bin_reader_complete_prefix(&buffer[..buffered], k);
        if complete != 0 && !emit(&buffer[..complete]) {
            return Ok(None);
        }
        buffer.copy_within(complete..buffered, 0);
        carried = buffered - complete;
        if carried == buffer.len() {
            return Err("Strict bin reader buffer is smaller than a super-k-mer".to_string());
        }
    }
}

fn cbig_kmer_bin_reader_complete_prefix(buffer: &[u8], k: u32) -> usize {
    let mut complete = 0;
    while complete < buffer.len() {
        let bytes = 1 + (k as usize + usize::from(buffer[complete])).div_ceil(4);
        if bytes > buffer.len() - complete {
            break;
        }
        complete += bytes;
    }
    complete
}

#[doc = "Original function: CBigKmerBinReader::~CBigKmerBinReader (KMC/kmc_core/bkb_reader.cpp:73)"]
pub fn cbig_kmer_bin_reader_destructor_cbig_kmer_bin_reader(reader: &mut cbig_kmer_bin_reader) {
    reader.destroyed = true;
}

#[doc = "Original function: CWBigKmerBinReader::CWBigKmerBinReader (KMC/kmc_core/bkb_reader.cpp:84)"]
pub fn cwbig_kmer_bin_reader_cwbig_kmer_bin_reader(
    reader: cbig_kmer_bin_reader,
) -> cwbig_kmer_bin_reader {
    cwbig_kmer_bin_reader {
        bkb_reader: Some(reader),
    }
}

#[doc = "Original function: CWBigKmerBinReader::operator() (KMC/kmc_core/bkb_reader.cpp:91)"]
pub fn cwbig_kmer_bin_reader_operator(wrapper: &mut cwbig_kmer_bin_reader) {
    if let Some(reader) = wrapper.bkb_reader.as_mut() {
        cbig_kmer_bin_reader_process_big_bin(reader);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    #[test]
    fn cpu_info_vendor_and_feature_wrappers_follow_cpuid_bits() {
        let vendor = get_vendor_5e0caf00();
        assert_eq!(vendor.len(), 12);
        assert_eq!(get_vendor(), vendor);
        assert_eq!(get_brand(), get_brand_d7f31fa6());
        assert_eq!(ccpu_info_get_vendor(), vendor);

        let state = cpu_info_impl_a8f6d2d6();
        assert_eq!(cpu_info_impl(), state);
        assert_eq!(state.sse, ccpu_info_sse_enabled());
        assert_eq!(state.sse2, ccpu_info_sse2_enabled());
        assert_eq!(state.sse3, ccpu_info_sse3_enabled());
        assert_eq!(state.sse4_1, ccpu_info_sse41_enabled());
        assert_eq!(state.sse4_2, ccpu_info_sse42_enabled());
        assert_eq!(state.avx, ccpu_info_avx_enabled());
        assert_eq!(state.avx2, ccpu_info_avx2_enabled());
        assert!(!ccpu_info_neon_enabled());

        let cpui = cpuid(1);
        let ecx = cpui[2] as u32;
        let edx = cpui[3] as u32;
        assert_eq!(ccpu_info_sse_enabled(), (edx & (1 << 25)) != 0);
        assert_eq!(ccpu_info_sse2_enabled(), (edx & (1 << 26)) != 0);
        assert_eq!(ccpu_info_sse3_enabled(), (ecx & 1) != 0);
    }

    #[cfg(target_arch = "aarch64")]
    #[test]
    fn neon_is_enabled_on_aarch64_like_upstream_constructor() {
        assert!(ccpu_info_neon_enabled());
        assert!(cpu_info_impl().neon);
    }

    #[test]
    fn non_windows_stopwatch_tracks_elapsed_wall_time() {
        let mut timer = cstop_watch_cstop_watch_c738208b();
        assert_eq!(cstop_watch_get_elapsed_time_c63b2d13(&timer), 0.0);
        cstop_watch_start_timer_10c706a4(&mut timer);
        std::thread::sleep(std::time::Duration::from_millis(1));
        cstop_watch_stop_timer_b2a41530(&mut timer);
        assert!(cstop_watch_get_elapsed_time_c63b2d13(&timer) >= 0.001);
    }

    #[test]
    fn runner_observers_and_loggers_match_stderr_text() {
        let mut percent = cerr_percent_progress_observer::default();
        cerr_percent_progress_observer_set_label(&mut percent, "Stage 1: ".to_string());
        assert_eq!(
            cerr_percent_progress_observer_progress_changed(&percent, 37),
            "\rStage 1: 37%"
        );
        assert_eq!(
            cerr_percent_progress_observer_progress_changed(&percent, 100),
            "\rStage 1: 100%\n"
        );

        let mut null_percent = null_percent_progress_observer::default();
        null_percent_progress_observer_set_label(&mut null_percent, "ignored".to_string());
        null_percent_progress_observer_progress_changed(&null_percent, 100);

        let mut progress = cerr_progress_observer::default();
        cerr_progress_observer_start(&mut progress, "name ignored by upstream");
        assert_eq!(cerr_progress_observer_step(&progress), "*");
        assert_eq!(cerr_progress_observer_end(&progress), "\n");

        let mut null_progress = null_progress_observer::default();
        null_progress_observer_start(&mut null_progress, "ignored");
        null_progress_observer_step(&null_progress);
        null_progress_observer_end(&null_progress);

        null_logger_log(&null_logger::default(), "ignored");
        assert_eq!(
            cerr_verbose_logger_log(&cerr_verbose_logger::default(), "abc"),
            "abc"
        );
        assert_eq!(
            cerr_warning_logger_log(&cerr_warning_logger::default(), "abc"),
            "Warning: abc\n"
        );
    }

    #[test]
    fn runner_shell_preserves_stage_order_contract_and_cfg_consts() {
        let cfg = cfg_consts::default();
        assert_eq!(cfg.kmc_ver, KMC_VER);
        assert_eq!(cfg.kmc_date, KMC_DATE);
        assert_eq!(cfg.min_k, MIN_K);
        assert_eq!(cfg.max_k, MAX_K);

        let mut runner = runner_runner();
        let stage2 = stage2_params::default();
        assert_eq!(
            runner_run_stage2(&runner, &stage2).unwrap_err(),
            "Cannot run stage 2 when stage 1 was not run"
        );

        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 31).unwrap();
        let stage1_result = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(stage1_result.n_total_super_kmers, 0);
        assert!(runner.p_impl.stage1_was_called);
        assert_eq!(runner.p_impl.selected_kmer_len, Some(31));

        let stage2_result = runner_run_stage2(&runner, &stage2).unwrap();
        assert_eq!(stage2_result.n_unique_kmers, 0);
        runner_destructor_runner(runner);
    }

    #[test]
    fn signature_sampling_admits_only_one_part_past_the_byte_limit() {
        let path =
            std::env::temp_dir().join(format!("kmc_signature_sample_{}.fq", std::process::id()));
        let record = b"@read\nACGTACGT\n+\n!!!!!!!!\n";
        std::fs::write(&path, record).unwrap();
        let params = stage1_params {
            input_files: vec![path.to_string_lossy().into_owned(); 3],
            kmer_len: 5,
            ..Default::default()
        };
        let (missing, parts) = ckmc_split_input_parts(
            &params,
            InputType::Fastq,
            1 << 20,
            9 << 20,
            3,
            3,
            Some(1),
            |parts| parts.map(|(part, _)| part).collect::<Vec<_>>(),
        )
        .unwrap();
        std::fs::remove_file(path).unwrap();
        assert_eq!(missing, 0);
        assert_eq!(
            parts.into_iter().flatten().collect::<Vec<_>>(),
            [record.to_vec()]
        );
    }

    fn make_bgzf(payload: &[u8]) -> Vec<u8> {
        let crc32 = |bytes: &[u8]| -> u32 {
            let mut crc = 0xffff_ffffu32;
            for b in bytes {
                crc ^= *b as u32;
                for _ in 0..8 {
                    let mask = 0u32.wrapping_sub(crc & 1);
                    crc = (crc >> 1) ^ (0xedb8_8320 & mask);
                }
            }
            !crc
        };
        let mut deflate = Vec::new();
        deflate.push(0x01);
        deflate.extend_from_slice(&(payload.len() as u16).to_le_bytes());
        deflate.extend_from_slice(&(!(payload.len() as u16)).to_le_bytes());
        deflate.extend_from_slice(payload);

        let bsize = (18 + deflate.len() + 8 - 1) as u16;
        let mut bgzf = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        bgzf.extend_from_slice(&bsize.to_le_bytes());
        bgzf.extend_from_slice(&deflate);
        bgzf.extend_from_slice(&crc32(payload).to_le_bytes());
        bgzf.extend_from_slice(&(payload.len() as u32).to_le_bytes());
        bgzf
    }

    #[test]
    fn bam_raw_packs_preserve_file_order_and_stop_the_task_pipeline() {
        let dir = std::env::temp_dir().join(format!("kmc_bam_tasks_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let mut files = Vec::new();
        let mut expected = Vec::new();
        let mut total_bytes = 0;
        for marker in [Some(0x11), None, Some(0x22)] {
            let path = dir.join(format!("{marker:?}.bam"));
            let mut raw = b"BAM\x01".to_vec();
            if let Some(marker) = marker {
                let text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
                raw.extend_from_slice(&(text.len() as i32).to_le_bytes());
                raw.extend_from_slice(text);
                raw.extend_from_slice(&1i32.to_le_bytes());
                raw.extend_from_slice(&5i32.to_le_bytes());
                raw.extend_from_slice(b"chr1\0");
                raw.extend_from_slice(&1000i32.to_le_bytes());
                let mut record = 32u32.to_le_bytes().to_vec();
                record.extend_from_slice(&[marker; 32]);
                raw.extend_from_slice(&record);
                expected.push(record);
            } else {
                raw.extend_from_slice(&[0; 8]);
            }
            let compressed: Vec<u8> = raw
                .chunks(13)
                .chain(std::iter::once(&[][..]))
                .flat_map(make_bgzf)
                .collect();
            total_bytes += compressed.len() as u64;
            std::fs::write(&path, compressed).unwrap();
            files.push(path.to_string_lossy().into_owned());
        }

        for stop in [false, true] {
            let tasks = cbam_task_dispatcher::new(2, 16);
            let actual = std::sync::Mutex::new(Vec::new());
            std::thread::scope(|scope| {
                let input_files = cinput_files_queue_cinput_files_queue(&files);
                let raw = scope.spawn(|| {
                    let mut progress = cbinary_reader_progress::new(total_bytes, true, true);
                    cbinary_files_reader_process_bam(input_files, 64, &tasks, &mut progress)?;
                    Ok::<_, String>(progress.progress)
                });
                let readers: Vec<_> = (0..2)
                    .map(|_| {
                        scope.spawn(|| {
                            let mut reader =
                                cfastq_reader_cfastq_reader(InputType::Bam, 5, Vec::new());
                            reader.part_size = 16;
                            cfastq_reader_process_bam_from_tasks(
                                &mut reader,
                                &tasks,
                                &mut |part, kind| {
                                    assert_eq!(kind, ReadType::Na);
                                    if !part.is_empty() {
                                        actual.lock().unwrap().push(part);
                                        return Ok(!stop);
                                    }
                                    Ok(true)
                                },
                            )
                        })
                    })
                    .collect();
                for reader in readers {
                    reader.join().unwrap().unwrap();
                }
                let progress = raw.join().unwrap().unwrap();
                if !stop {
                    assert_eq!(progress.curr_val, total_bytes);
                    assert_eq!(progress.progress_events.last(), Some(&100));
                }
            });
            let state = tasks.state.lock().unwrap();
            assert!(state.decoded_slots.is_empty());
            assert_eq!(
                state.decoded_pool.base.n_parts_free,
                state.decoded_pool.base.n_parts_total
            );
            assert_eq!(
                actual.into_inner().unwrap(),
                expected[..if stop { 1 } else { 2 }]
            );
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn bam_invalid_crc_cancels_the_active_reader() {
        let path = std::env::temp_dir().join(format!("kmc_bam_crc_{}.bam", std::process::id()));
        let mut bgzf = make_bgzf(b"BAM\x01\0\0\0\0\0\0\0\0");
        let crc_pos = bgzf.len() - 8;
        bgzf[crc_pos] ^= 1;
        std::fs::write(&path, bgzf).unwrap();
        let params = stage1_params {
            input_file_type: InputFileType::Bam,
            input_files: vec![path.to_string_lossy().into_owned()],
            percent_progress_observer_set: true,
            ..Default::default()
        };
        let (parts, _splitter) = std::sync::mpsc::sync_channel(1);
        let result = cbinary_files_readers_process(
            &params,
            InputType::Bam,
            1 << 20,
            6 << 20,
            2,
            None,
            &parts,
        );
        assert_eq!(
            result.unwrap_err(),
            "Error: BGZF CRC check error. Input file may be corrupted"
        );
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn bam_invalid_headers_fail_the_active_reader() {
        let path = std::env::temp_dir().join(format!("kmc_bam_header_{}.bam", std::process::id()));
        for (payload, expected) in [
            (
                b"BAD!\0\0\0\0".as_slice(),
                "Error: BAM magic string missing",
            ),
            (
                b"BAM\x01\x08\0\0\0@HD".as_slice(),
                "Error: truncated BAM header",
            ),
            (
                b"BAM\x01\xff\xff\xff\xff".as_slice(),
                "Error: invalid BAM header length or reference count",
            ),
        ] {
            std::fs::write(&path, make_bgzf(payload)).unwrap();
            let params = stage1_params {
                input_file_type: InputFileType::Bam,
                input_files: vec![path.to_string_lossy().into_owned()],
                percent_progress_observer_set: true,
                ..Default::default()
            };
            let (parts, _splitter) = std::sync::mpsc::sync_channel(1);
            let result = cbinary_files_readers_process(
                &params,
                InputType::Bam,
                1 << 20,
                6 << 20,
                2,
                None,
                &parts,
            );
            assert_eq!(result.unwrap_err(), expected);
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn runner_stage1_counts_real_fastq_fasta_and_gzip_inputs() {
        let dir = std::env::temp_dir().join(format!("kmc_core_runner_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fastq = dir.join("reads.fq");
        std::fs::write(&fastq, b"@r1\nACGTA\n+\n!!!!!\n@r2\nAC\n+\n!!\n").unwrap();
        let fasta = dir.join("reads.fa");
        std::fs::write(&fasta, b">s1\nACGTA\n>s2\nTTTT\n").unwrap();
        let multiline_fasta = dir.join("reads_multi.fa");
        std::fs::write(&multiline_fasta, b">s1\nACG\nTA\n>s2\nTTTT\n").unwrap();
        let malformed_fasta = dir.join("reads_malformed.fa");
        std::fs::write(&malformed_fasta, b">s1\nACG\nTA\n>s2\nTTTT\n").unwrap();
        let gz = dir.join("reads.fq.gz");
        {
            let file = std::fs::File::create(&gz).unwrap();
            let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::default());
            encoder.write_all(b"@g1\nAAAA\n+\n!!!!\n").unwrap();
            encoder.finish().unwrap();
        }
        let kmc = dir.join("reads_db");
        let mut pre = Vec::new();
        pre.extend_from_slice(b"KMCP");
        for value in [0u64, 1, 1, 1, 2] {
            pre.extend_from_slice(&value.to_le_bytes());
        }
        let mut header = Vec::new();
        header.extend_from_slice(&5u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&255u32.to_le_bytes());
        header.extend_from_slice(&1u64.to_le_bytes());
        header.push(0);
        header.extend_from_slice(&0u32.to_le_bytes());
        pre.extend_from_slice(&header);
        pre.extend_from_slice(&0u32.to_le_bytes());
        pre.push((header.len() + 4) as u8);
        pre.extend_from_slice(&[0, 0, 0]);
        pre.extend_from_slice(b"KMCP");
        std::fs::write(kmc.with_extension("kmc_pre"), &pre).unwrap();

        let mut suf = Vec::new();
        suf.extend_from_slice(b"KMCS");
        suf.push(0b0110_1100);
        suf.push(7);
        suf.extend_from_slice(b"KMCS");
        std::fs::write(kmc.with_extension("kmc_suf"), &suf).unwrap();

        let bam = dir.join("reads.bam");
        let mut bam_payload = Vec::new();
        bam_payload.extend_from_slice(b"BAM\x01");
        bam_payload.extend_from_slice(&0i32.to_le_bytes());
        bam_payload.extend_from_slice(&0i32.to_le_bytes());
        let l_seq = 5u32;
        let append_bam_record = |bam_payload: &mut Vec<u8>, flags: u16| {
            let block_size = 32u32 + 1 + l_seq.div_ceil(2) + l_seq;
            bam_payload.extend_from_slice(&block_size.to_le_bytes());
            bam_payload.extend_from_slice(&(-1i32).to_le_bytes());
            bam_payload.extend_from_slice(&(-1i32).to_le_bytes());
            bam_payload.push(1);
            bam_payload.push(0);
            bam_payload.extend_from_slice(&0u16.to_le_bytes());
            bam_payload.extend_from_slice(&0u16.to_le_bytes());
            bam_payload.extend_from_slice(&flags.to_le_bytes());
            bam_payload.extend_from_slice(&l_seq.to_le_bytes());
            bam_payload.extend_from_slice(&(-1i32).to_le_bytes());
            bam_payload.extend_from_slice(&(-1i32).to_le_bytes());
            bam_payload.extend_from_slice(&0i32.to_le_bytes());
            bam_payload.push(0);
            bam_payload.extend_from_slice(&[0x12, 0x48, 0x10]);
            bam_payload.extend_from_slice(&[30, 31, 32, 33, 34]);
        };
        append_bam_record(&mut bam_payload, 4);
        append_bam_record(&mut bam_payload, 1 << 8);
        std::fs::write(&bam, make_bgzf(&bam_payload)).unwrap();

        let mut runner = runner_runner();
        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 3).unwrap();
        stage1_params_set_input_files(&mut stage1, vec![fastq.to_string_lossy().to_string()]);
        let fastq_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(fastq_results.n_seqences, 2);
        assert_eq!(fastq_results.n_total_super_kmers, 0);
        let stage2_results = runner_run_stage2(&runner, &stage2_params::default()).unwrap();
        assert_eq!(stage2_results.n_total_kmers, 3);

        stage1_params_set_input_file_type(&mut stage1, InputFileType::Fasta);
        stage1_params_set_input_files(&mut stage1, vec![fasta.to_string_lossy().to_string()]);
        let fasta_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(fasta_results.n_seqences, 2);
        assert_eq!(fasta_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            5
        );

        stage1_params_set_input_file_type(&mut stage1, InputFileType::MultilineFasta);
        stage1_params_set_input_files(
            &mut stage1,
            vec![multiline_fasta.to_string_lossy().to_string()],
        );
        let multiline_fasta_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(multiline_fasta_results.n_seqences, 2);
        assert_eq!(multiline_fasta_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            5
        );

        stage1_params_set_input_file_type(&mut stage1, InputFileType::Fasta);
        stage1_params_set_input_files(
            &mut stage1,
            vec![malformed_fasta.to_string_lossy().to_string()],
        );
        let malformed_fasta_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(malformed_fasta_results.n_seqences, 1);
        assert_eq!(malformed_fasta_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            1
        );

        stage1_params_set_input_file_type(&mut stage1, InputFileType::Fastq);
        stage1_params_set_input_files(&mut stage1, vec![gz.to_string_lossy().to_string()]);
        let gz_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(gz_results.n_seqences, 1);
        assert_eq!(gz_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            2
        );

        stage1_params_set_estimate_histogram_cfg(
            &mut stage1,
            EstimateHistogramCfg::EstimateAndCountKmers,
        );
        stage1_params_set_input_files(&mut stage1, vec![fastq.to_string_lossy().to_string()]);
        let error = runner_run_stage1(&mut runner, &stage1).unwrap_err();
        assert!(
            error.contains("histogram estimation not supported when small k optimization is on")
        );

        stage1_params_set_estimate_histogram_cfg(&mut stage1, EstimateHistogramCfg::OnlyEstimate);
        let only_estimated_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert!(!only_estimated_results.estimated_histogram.is_empty());
        assert_eq!(only_estimated_results.n_seqences, 2);
        assert_eq!(only_estimated_results.n_total_super_kmers, 0);
        stage1_params_set_estimate_histogram_cfg(&mut stage1, EstimateHistogramCfg::DontEstimate);

        stage1_params_set_input_file_type(&mut stage1, InputFileType::Kmc);
        stage1_params_set_input_files(&mut stage1, vec![kmc.to_string_lossy().to_string()]);
        let kmc_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(kmc_results.n_seqences, 1);
        assert_eq!(kmc_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            3
        );

        stage1_params_set_input_file_type(&mut stage1, InputFileType::Bam);
        stage1_params_set_input_files(&mut stage1, vec![bam.to_string_lossy().to_string()]);
        let bam_results = runner_run_stage1(&mut runner, &stage1).unwrap();
        assert_eq!(bam_results.n_seqences, 1);
        assert_eq!(bam_results.n_total_super_kmers, 0);
        assert_eq!(
            runner_run_stage2(&runner, &stage2_params::default())
                .unwrap()
                .n_total_kmers,
            3
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn runner_stage1_rejects_histogram_estimation_for_noncanonical_kmers() {
        let dir = std::env::temp_dir().join(format!(
            "kmc_core_runner_hist_noncanon_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fastq = dir.join("reads.fq");
        std::fs::write(&fastq, b"@r1\nACGTA\n+\n!!!!!\n").unwrap();

        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 3).unwrap();
        stage1_params_set_input_files(&mut stage1, vec![fastq.to_string_lossy().to_string()]);
        stage1_params_set_canonical_kmers(&mut stage1, false);

        let mut runner = runner_runner();
        stage1_params_set_estimate_histogram_cfg(
            &mut stage1,
            EstimateHistogramCfg::EstimateAndCountKmers,
        );
        assert_eq!(
            runner_run_stage1(&mut runner, &stage1).unwrap_err(),
            "k-mer histogram estimation possible only for canonical k-mers"
        );

        stage1_params_set_estimate_histogram_cfg(&mut stage1, EstimateHistogramCfg::OnlyEstimate);
        assert_eq!(
            runner_run_stage1(&mut runner, &stage1).unwrap_err(),
            "k-mer histogram estimation possible only for canonical k-mers"
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn stage2_sorter_credits_are_released_and_cancel_waiters() {
        let sorters = csorters_manager_csorters_manager(
            3,
            8,
            &cbin_queue_cbin_queue(0),
            1_024,
            &[(0, 900), (1, 300), (2, 90)],
        );
        let budget = bin_sorting_budget {
            threads: 8,
            strict: false,
            state: std::sync::Mutex::new(bin_sorting_budget_state {
                sorters: Some(sorters),
                ..Default::default()
            }),
            changed: std::sync::Condvar::new(),
            threads_changed: std::sync::Condvar::new(),
        };
        let large = budget.claim_threads(0, 1).unwrap();
        assert_eq!(large.count, 8);
        {
            let mut state = budget.state.lock().unwrap();
            let manager = state.sorters.as_mut().unwrap();
            assert_eq!(csorters_manager_reserve_threads(manager, 1), None);
        }
        drop(large);

        let medium = budget.claim_threads(1, 1).unwrap();
        let small = budget.claim_threads(2, 1).unwrap();
        assert_eq!(medium.count, 4);
        assert_eq!(small.count, 1);
        assert_eq!(
            budget
                .state
                .lock()
                .unwrap()
                .sorters
                .as_ref()
                .unwrap()
                .free_threads,
            3
        );
        drop((medium, small));

        let large = budget.claim_threads(0, 1).unwrap();
        std::thread::scope(|scope| {
            let waiter = scope.spawn(|| budget.claim_threads(1, 1).is_none());
            budget.cancel();
            assert!(waiter.join().unwrap());
        });
        drop(large);
    }

    #[test]
    fn stage2_can_read_a_bin_before_its_full_reservation_fits() {
        let budget = bin_sorting_budget {
            threads: 2,
            strict: false,
            state: std::sync::Mutex::new(bin_sorting_budget_state {
                allocation: Some(cmemory_bins_allocation::prepare(1536, 2).unwrap()),
                ..Default::default()
            }),
            changed: std::sync::Condvar::new(),
            threads_changed: std::sync::Condvar::new(),
        };
        let layout = cmemory_bins_layout::new(9, 1, 8, 4, 8, 8, 8);
        let first = budget.init(layout).unwrap().unwrap();
        let mut next = budget.init(layout).unwrap().unwrap();
        assert_eq!(next.base.as_ptr().align_offset(MEMORY_BINS_ALIGNMENT), 0);
        assert_eq!(next.offset, 1024);
        assert_eq!(next.bytes, 256);
        next.file_mut().copy_from_slice(b"file-data");
        std::thread::scope(|scope| {
            let extend = scope.spawn(|| next.extend());
            drop(first);
            assert!(extend.join().unwrap().unwrap());
        });
        assert_eq!(next.offset, 0);
        assert_eq!(next.bytes, 1024);
        assert_eq!(next.file_mut(), b"file-data");
        assert_eq!(budget.state.lock().unwrap().reserved.len(), 1);
    }

    #[test]
    fn stage2_prefetch_reader_error_releases_queued_bins() {
        let dir = std::env::temp_dir().join(format!("kmc_stage2_prefetch_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let mut desc = cbin_desc_cbin_desc(31, 4);
        for id in 0..4 {
            cbin_desc_update(&mut desc, id, 9, 1, 1, 1);
        }
        let storage = ckmc_bin_storage {
            bins: vec![Vec::new(); 4],
            expander_parts: vec![Vec::new(); 4],
            tmp_dir: Some(dir.clone()),
            desc,
            mapper: csignature_mapper_csignature_mapper(5, 4),
            both_strands: true,
            max_x: 0,
        };
        for id in [0, 1, 3] {
            std::fs::write(dir.join(format!("kmc_{id:05}.bin")), [0u8; 9]).unwrap();
        }
        let mut completer = ckmer_bin_completer_ckmer_bin_completer(
            String::new(),
            31,
            5,
            1,
            255,
            255,
            3,
            true,
            true,
            false,
            8,
            OutputType::KMC,
        );
        completer.s_mapper = storage.mapper.clone();
        let bins: Vec<_> = (0..4)
            .map(|id| bin_sorting_job {
                id,
                layout: cmemory_bins_layout::new(9, 1, 8, 0, 0, 0, 8),
                upstream_size: 512,
            })
            .collect();
        let error = ckmer_bin_sorters_process(
            &storage,
            &bins,
            2,
            1024,
            radix_sort_function::Portable,
            false,
            &mut completer,
        )
        .unwrap_err();
        assert!(error.contains("kmc_00002.bin"), "{error}");

        std::fs::write(dir.join("kmc_00002.bin"), [0u8; 9]).unwrap();
        ckmer_bin_sorters_process(
            &storage,
            &bins,
            2,
            1024,
            radix_sort_function::Portable,
            false,
            &mut completer,
        )
        .unwrap();
        assert_eq!(ckmer_bin_completer_get_total(&completer), (4, 0, 0, 4));
    }

    #[test]
    fn oversized_bin_merges_counts_before_cutoffs_and_saturation() {
        for (k, output_type, without_output) in [
            (17u32, OutputType::KMC, false),
            (65, OutputType::KMC, false),
            (65, OutputType::KFF, false),
            (17, OutputType::KMC, true),
        ] {
            let dir = std::env::temp_dir().join(format!(
                "kmc_oversized_bin_{}_{k}_{output_type:?}_{without_output}",
                std::process::id()
            ));
            std::fs::create_dir_all(&dir).unwrap();
            let mut data = Vec::new();
            // The identical A key spans more than 32 sub-bins. The C key occurs once.
            let mut a = vec![0; 1 + (k + 1).div_ceil(4) as usize];
            a[0] = 1;
            for _ in 0..9_000 {
                data.extend_from_slice(&a);
            }
            let mut c = vec![0x55; 1 + k.div_ceil(4) as usize];
            c[0] = 0;
            *c.last_mut().unwrap() = 0x40;
            data.extend_from_slice(&c);
            std::fs::write(dir.join("kmc_00000.bin"), &data).unwrap();
            let two_bins = k == 65 && output_type == OutputType::KMC;
            let bin_count = if two_bins { 2 } else { 1 };
            let mut mapper = csignature_mapper_csignature_mapper(5, bin_count);
            mapper.signature_map.fill(0);
            let mut desc = cbin_desc_cbin_desc(k, bin_count);
            cbin_desc_update(&mut desc, 0, data.len() as i64, 18_001, 9_001, 9_001);
            if two_bins {
                let mut g = vec![0xaa; 1 + k.div_ceil(4) as usize];
                g[0] = 0;
                g[1] = 0x2a;
                *g.last_mut().unwrap() = 0x80;
                std::fs::write(dir.join("kmc_00001.bin"), &g).unwrap();
                cbin_desc_update(&mut desc, 1, g.len() as i64, 1, 1, 1);
                mapper.signature_map[1] = 1;
            }
            let storage = ckmc_bin_storage {
                bins: vec![Vec::new(); bin_count as usize],
                expander_parts: vec![Vec::new(); bin_count as usize],
                tmp_dir: Some(dir.clone()),
                desc,
                mapper,
                both_strands: true,
                max_x: 3,
            };
            let lut_prefix_len = match output_type {
                OutputType::KMC if k == 17 => 5,
                OutputType::KMC => 9,
                OutputType::KFF => 0,
            };
            let mut completer = ckmer_bin_completer_ckmer_bin_completer(
                dir.join("out").to_string_lossy().into_owned(),
                k as i32,
                5,
                2,
                20_000,
                255,
                lut_prefix_len,
                true,
                without_output,
                true,
                k.div_ceil(32) * 8,
                output_type,
            );
            completer.s_mapper = storage.mapper.clone();
            ckmer_bin_completer_begin_first_stage(&mut completer, false).unwrap();
            let mut oversized = ctoo_large_bins_queue_ctoo_large_bins_queue();
            ctoo_large_bins_queue_insert(&mut oversized, 0);
            if two_bins {
                ctoo_large_bins_queue_insert(&mut oversized, 1);
            }
            let (initial_bytes, peak) = ckmc_process_oversized_bins(
                &storage,
                oversized,
                k,
                4096,
                1,
                3,
                2,
                radix_sort_function::Portable,
                &mut completer,
            )
            .unwrap();
            assert!(initial_bytes > 0);
            assert!(peak > 0);
            if !two_bins {
                assert!(peak >= initial_bytes);
            }
            let extra = u64::from(two_bins);
            assert_eq!(
                ckmer_bin_completer_get_total(&completer),
                (2 + extra, 1 + extra, 0, 18_001 + extra)
            );
            if without_output {
                assert!(completer.out_kmer.is_empty());
                assert!(completer.out_lut.is_empty());
                assert!(!dir.join("out.kmc_suf").exists());
            } else if output_type == OutputType::KMC {
                let mut expected = b"KMCS".to_vec();
                expected.resize(expected.len() + ((k - lut_prefix_len) / 4) as usize, 0);
                expected.push(255);
                expected.extend_from_slice(b"KMCS");
                assert_eq!(completer.out_kmer, expected);
                let lut_bytes = 8 * (1usize << (2 * lut_prefix_len));
                let signature_map = 4 + lut_bytes * bin_count as usize + 8;
                let first_bin_lut = u32::from_le_bytes(
                    completer.out_lut[signature_map..signature_map + 4]
                        .try_into()
                        .unwrap(),
                );
                let start_of_prefix_lut = 4 + lut_bytes * first_bin_lut as usize;
                let end_of_prefix_lut = start_of_prefix_lut + lut_bytes;
                assert_eq!(
                    &completer.out_lut[start_of_prefix_lut..start_of_prefix_lut + 8],
                    &0u64.to_le_bytes()
                );
                assert_eq!(
                    &completer.out_lut[end_of_prefix_lut - 8..end_of_prefix_lut],
                    &1u64.to_le_bytes()
                );
                if two_bins {
                    let second_bin_lut = u32::from_le_bytes(
                        completer.out_lut[signature_map + 4..signature_map + 8]
                            .try_into()
                            .unwrap(),
                    );
                    assert_ne!(first_bin_lut, second_bin_lut);
                    assert_eq!(completer.lut_pos, 2);
                }
                std::fs::remove_file(dir.join("out.kmc_pre")).unwrap();
                std::fs::remove_file(dir.join("out.kmc_suf")).unwrap();
            } else {
                let mut writer = completer.kff_writer.take().unwrap();
                let record_count_pos = writer.section_part_state.where_to_store_nb_recs as usize;
                let raw_path = dir.join("out.kff");
                ckffwriter_destructor_ckffwriter(&mut writer).unwrap();
                let bytes = std::fs::read(&raw_path).unwrap();
                assert_eq!(
                    &bytes[record_count_pos..record_count_pos + 8],
                    &1u64.to_be_bytes()
                );
                let mut expected = vec![0; k.div_ceil(4) as usize];
                expected.push(255);
                assert_eq!(
                    &bytes[record_count_pos + 8..record_count_pos + 8 + expected.len()],
                    expected
                );
                std::fs::remove_file(raw_path).unwrap();
            }
            assert!(!std::fs::read_dir(&dir)
                .unwrap()
                .any(|entry| entry.unwrap().path().is_dir()));
            std::fs::remove_dir_all(dir).unwrap();
        }
    }

    #[test]
    fn oversized_bin_workers_cancel_on_reader_error() {
        let dir =
            std::env::temp_dir().join(format!("kmc_strict_reader_error_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let k = 17;
        let mut desc = cbin_desc_cbin_desc(k, 3);
        let mut bins = ctoo_large_bins_queue_ctoo_large_bins_queue();
        for id in 0..3 {
            let records = 512;
            let mut data = vec![0; records * 6];
            if id == 1 {
                data.pop();
            }
            std::fs::write(dir.join(format!("kmc_{id:05}.bin")), &data).unwrap();
            cbin_desc_update(
                &mut desc,
                id,
                data.len() as i64,
                records as u64,
                records as u64,
                records as u64,
            );
            ctoo_large_bins_queue_insert(&mut bins, id);
        }
        let storage = ckmc_bin_storage {
            bins: vec![Vec::new(); 3],
            expander_parts: vec![Vec::new(); 3],
            tmp_dir: Some(dir.clone()),
            desc,
            mapper: csignature_mapper_csignature_mapper(5, 3),
            both_strands: true,
            max_x: 0,
        };
        let mut completer = ckmer_bin_completer_ckmer_bin_completer(
            String::new(),
            k as i32,
            5,
            1,
            255,
            255,
            5,
            true,
            true,
            true,
            8,
            OutputType::KMC,
        );
        completer.s_mapper = storage.mapper.clone();
        ckmer_bin_completer_begin_first_stage(&mut completer, false).unwrap();
        let error = ckmc_process_oversized_bins(
            &storage,
            bins,
            k,
            4096,
            1,
            3,
            2,
            radix_sort_function::Portable,
            &mut completer,
        )
        .unwrap_err();
        assert_eq!(error, "Truncated super-k-mer bin");
        assert!(!std::fs::read_dir(&dir)
            .unwrap()
            .any(|entry| entry.unwrap().path().is_dir()));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn oversized_bin_queue_preserves_bin_order_and_final_totals() {
        let dir = std::env::temp_dir().join(format!("kmc_strict_parts_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let mut completer = ckmer_bin_completer_ckmer_bin_completer(
            dir.join("out").to_string_lossy().into_owned(),
            17,
            5,
            1,
            255,
            255,
            1,
            true,
            false,
            true,
            8,
            OutputType::KMC,
        );
        ckmer_bin_completer_begin_first_stage(&mut completer, true).unwrap();
        let lut = |counts: &[u64]| counts.iter().flat_map(|x| x.to_le_bytes()).collect();
        let first = vec![0, 0, 0, 1, 2];
        let second = vec![0, 0, 0, 2, 3];
        let third = vec![0, 0, 0, 0, 4];
        let parts = [
            strict_bin_part {
                bin_id: 1,
                suffix: first.clone(),
                lut: lut(&[2, 0]),
                totals: [999; 4],
                ..Default::default()
            },
            strict_bin_part {
                bin_id: 1,
                suffix: second.clone(),
                lut: lut(&[0, 0]),
                totals: [2, 0, 0, 5],
                last_in_bin: true,
            },
            strict_bin_part {
                bin_id: 0,
                suffix: third.clone(),
                lut: lut(&[0, 0, 0, 1]),
                totals: [1, 0, 0, 4],
                last_in_bin: true,
            },
        ];
        let suffix: Vec<_> = b"KMCS"
            .iter()
            .copied()
            .chain(first)
            .chain(second)
            .chain(third)
            .chain(b"KMCS".iter().copied())
            .collect();
        ckmer_bin_completer_process_bins_second_stage_from_queue(
            &mut completer,
            parts.into_iter().map(Ok),
        )
        .unwrap();
        assert_eq!(ckmer_bin_completer_get_total(&completer), (3, 0, 0, 9));
        assert_eq!(std::fs::read(dir.join("out.kmc_suf")).unwrap(), suffix);
        let prefix_file = std::fs::read(dir.join("out.kmc_pre")).unwrap();
        assert_eq!(
            &prefix_file[4..76],
            lut(&[0, 2, 2, 2, 2, 2, 2, 2, 3]).as_slice()
        );
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn oversized_bin_reader_carries_partial_records_and_rejects_truncation() {
        let bytes = [0, 9, 3, 1, 2];
        let mut parts = Vec::new();
        let size = cbig_kmer_bin_reader_process_stream(&bytes[..], 3, 4, |part| {
            parts.push(part.to_vec());
            true
        })
        .unwrap();
        assert_eq!(size, Some(5));
        assert_eq!(parts, [vec![0, 9], vec![3, 1, 2]]);

        let error = cbig_kmer_bin_reader_process_stream(&bytes[..4], 3, 4, |_| true).unwrap_err();
        assert_eq!(error, "Truncated super-k-mer bin");
    }

    #[test]
    fn runner_stage2_writes_kff_output_when_requested() {
        let dir =
            std::env::temp_dir().join(format!("kmc_core_runner_stage2_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fastq = dir.join("reads.fq");
        std::fs::write(&fastq, b"@r1\nACGTA\n+\n!!!!!\n").unwrap();

        let mut runner = runner_runner();
        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 3).unwrap();
        stage1_params_set_input_files(&mut stage1, vec![fastq.to_string_lossy().to_string()]);
        assert_eq!(
            runner_run_stage1(&mut runner, &stage1)
                .unwrap()
                .n_total_super_kmers,
            0
        );

        let kff_base = dir.join("out");
        let mut stage2 = stage2_params::default();
        stage2_params_set_output_file_type(&mut stage2, OutputFileType::Kff);
        stage2_params_set_output_file_name(&mut stage2, kff_base.to_string_lossy().to_string());
        let results = runner_run_stage2(&runner, &stage2).unwrap();
        assert_eq!(results.n_total_kmers, 3);

        let kff_bytes = std::fs::read(kff_base.with_extension("kff")).unwrap();
        assert_eq!(&kff_bytes[..3], b"KFF");
        assert_eq!(&kff_bytes[kff_bytes.len() - 3..], b"KFF");

        let skipped_base = dir.join("skipped");
        stage2_params_set_output_file_name(&mut stage2, skipped_base.to_string_lossy().to_string());
        stage2_params_set_without_output(&mut stage2, true);
        runner_run_stage2(&runner, &stage2).unwrap();
        assert!(!skipped_base.with_extension("kff").exists());

        runner_destructor_runner(runner);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn runner_stage2_clamps_kff_cutoff_max_for_kmers_longer_than_nine() {
        let dir = std::env::temp_dir().join(format!(
            "kmc_core_runner_stage2_clamp_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let fastq = dir.join("reads.fq");
        std::fs::write(&fastq, b"@r1\nACGTACGTAC\n+\n!!!!!!!!!!\n").unwrap();

        let mut runner = runner_runner();
        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 10).unwrap();
        stage1_params_set_input_files(&mut stage1, vec![fastq.to_string_lossy().to_string()]);
        runner_run_stage1(&mut runner, &stage1).unwrap();

        let kff_base = dir.join("out");
        let mut stage2 = stage2_params::default();
        stage2_params_set_output_file_type(&mut stage2, OutputFileType::Kff);
        stage2_params_set_output_file_name(&mut stage2, kff_base.to_string_lossy().to_string());
        stage2_params_set_cutoff_max(&mut stage2, u64::MAX);
        runner_run_stage2(&runner, &stage2).unwrap();

        let kff_bytes = std::fs::read(kff_base.with_extension("kff")).unwrap();
        let key_pos = kff_bytes
            .windows("max_count\0".len())
            .position(|window| window == b"max_count\0")
            .unwrap();
        let value_start = key_pos + "max_count\0".len();
        let max_count =
            u64::from_be_bytes(kff_bytes[value_start..value_start + 8].try_into().unwrap());
        assert_eq!(max_count, u32::MAX as u64);

        runner_destructor_runner(runner);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn stage_params_defaults_and_setters_match_runner_contract() {
        let mut stage1 = stage1_params::default();
        assert_eq!(stage1.tmp_path, ".");
        assert_eq!(stage1.kmer_len, 25);
        assert_eq!(stage1.max_ram_gb, 12);
        assert_eq!(stage1.signature_len, 9);
        assert_eq!(stage1.input_file_type, InputFileType::Fastq);
        assert!(stage1.canonical_kmers);
        assert_eq!(stage1.n_bins, 512);

        stage1_params_set_input_files(&mut stage1, vec!["a.fq".into(), "b.fq".into()]);
        stage1_params_set_tmp_path(&mut stage1, "tmp".into());
        stage1_params_set_kmer_len(&mut stage1, 31).unwrap();
        stage1_params_set_nthreads(&mut stage1, 8);
        stage1_params_set_max_ram_gb(&mut stage1, 16).unwrap();
        stage1_params_set_signature_len(&mut stage1, 10).unwrap();
        stage1_params_set_homopolymer_compressed(&mut stage1, true);
        stage1_params_set_input_file_type(&mut stage1, InputFileType::Fasta);
        stage1_params_set_canonical_kmers(&mut stage1, false);
        stage1_params_set_ram_only_mode(&mut stage1, true);
        stage1_params_set_nbins(&mut stage1, 128).unwrap();
        stage1_params_set_nreaders(&mut stage1, 2).unwrap();
        stage1_params_set_nsplitters(&mut stage1, 3).unwrap();
        stage1_params_set_estimate_histogram_cfg(
            &mut stage1,
            EstimateHistogramCfg::EstimateAndCountKmers,
        );
        stage1_params_set_develop_verbose(&mut stage1, true);
        stage1_params_set_verbose_logger(&mut stage1);
        stage1_params_set_percent_progress_observer(&mut stage1);
        stage1_params_set_warnings_logger(&mut stage1);
        stage1_params_set_progress_observer(&mut stage1);

        assert_eq!(stage1.input_files, ["a.fq", "b.fq"]);
        assert_eq!(stage1.tmp_path, "tmp");
        assert_eq!(stage1.kmer_len, 31);
        assert_eq!(stage1.n_threads, 8);
        assert_eq!(stage1.max_ram_gb, 16);
        assert_eq!(stage1.signature_len, 10);
        assert!(stage1.homopolymer_compressed);
        assert_eq!(stage1.input_file_type, InputFileType::Fasta);
        assert!(!stage1.canonical_kmers);
        assert!(stage1.ram_only_mode);
        assert_eq!(stage1.n_bins, 128);
        assert_eq!(stage1.n_readers, 2);
        assert_eq!(stage1.n_splitters, 3);
        assert_eq!(
            stage1.estimate_histogram_cfg,
            EstimateHistogramCfg::EstimateAndCountKmers
        );
        assert!(stage1.develop_verbose);
        assert!(stage1.verbose_logger_set);
        assert!(stage1.percent_progress_observer_set);
        assert!(stage1.warnings_logger_set);
        assert!(stage1.progress_observer_set);

        assert!(stage1_params_set_kmer_len(&mut stage1, 0).is_err());
        assert!(stage1_params_set_max_ram_gb(&mut stage1, 1).is_err());
        assert!(stage1_params_set_signature_len(&mut stage1, 12).is_err());
        assert!(stage1_params_set_nbins(&mut stage1, 63).is_err());
        assert!(stage1_params_set_nreaders(&mut stage1, 33).is_err());
        assert!(stage1_params_set_nsplitters(&mut stage1, 65).is_err());

        let mut stage2 = stage2_params::default();
        assert_eq!(stage2.max_ram_gb, 12);
        assert_eq!(stage2.cutoff_min, 2);
        assert_eq!(stage2.counter_max, 255);
        assert_eq!(stage2.cutoff_max, 1_000_000_000);
        assert_eq!(stage2.output_file_type, OutputFileType::Kmc);

        stage2_params_set_max_ram_gb(&mut stage2, 24).unwrap();
        stage2_params_set_nthreads(&mut stage2, 4).unwrap();
        stage2_params_set_strict_memory_mode(&mut stage2, true);
        stage2_params_set_cutoff_min(&mut stage2, 5);
        stage2_params_set_counter_max(&mut stage2, 100);
        stage2_params_set_cutoff_max(&mut stage2, 500);
        stage2_params_set_output_file_name(&mut stage2, "out".into());
        stage2_params_set_output_file_type(&mut stage2, OutputFileType::Kff);
        stage2_params_set_without_output(&mut stage2, true);
        stage2_params_set_strict_memory_nsorting_threads_per_sorters(&mut stage2, 2).unwrap();
        stage2_params_set_strict_memory_nuncompactors(&mut stage2, 3).unwrap();
        stage2_params_set_strict_memory_nmergers(&mut stage2, 4).unwrap();

        assert_eq!(stage2.max_ram_gb, 24);
        assert_eq!(stage2.n_threads, 4);
        assert!(stage2.strict_memory_mode);
        assert_eq!(stage2.cutoff_min, 5);
        assert_eq!(stage2.counter_max, 100);
        assert_eq!(stage2.cutoff_max, 500);
        assert_eq!(stage2.output_file_name, "out");
        assert_eq!(stage2.output_file_type, OutputFileType::Kff);
        assert!(stage2.without_output);
        assert_eq!(stage2.strict_memory_nsorting_threads_per_sorters, 2);
        assert_eq!(stage2.strict_memory_nuncompactors, 3);
        assert_eq!(stage2.strict_memory_nmergers, 4);

        assert!(stage2_params_set_max_ram_gb(&mut stage2, 1).is_err());
        assert!(stage2_params_set_nthreads(&mut stage2, 0).is_err());
        assert!(
            stage2_params_set_strict_memory_nsorting_threads_per_sorters(&mut stage2, 17).is_err()
        );
        assert!(stage2_params_set_strict_memory_nuncompactors(&mut stage2, 0).is_err());
        assert!(stage2_params_set_strict_memory_nmergers(&mut stage2, 17).is_err());
    }

    #[test]
    fn mem_disk_file_matches_memory_and_disk_mode_contracts() {
        let mut mem = cmem_disk_file_cmem_disk_file(true);
        cmem_disk_file_open(&mut mem, "ignored").unwrap();
        assert_eq!(cmem_disk_file_write(&mut mem, b"abc", 1, 3), 3);
        assert_eq!(cmem_disk_file_write(&mut mem, b"defg", 1, 4), 4);
        let mut out = [0u8; 8];
        assert_eq!(cmem_disk_file_read(&mut mem, &mut out, 1, 8), 7);
        assert_eq!(&out[..7], b"abcdefg");
        assert!(mem.container.is_empty());
        assert_eq!(cmem_disk_file_close(&mut mem), 0);

        let path = std::env::temp_dir().join(format!("kmc_mem_disk_{}.bin", std::process::id()));
        let mut disk = cmem_disk_file_cmem_disk_file(false);
        cmem_disk_file_open(&mut disk, path.to_str().unwrap()).unwrap();
        assert_eq!(cmem_disk_file_write(&mut disk, b"xyz123", 1, 6), 6);
        cmem_disk_file_rewind(&mut disk).unwrap();
        let mut read = [0u8; 6];
        assert_eq!(cmem_disk_file_read(&mut disk, &mut read, 1, 6), 6);
        assert_eq!(&read, b"xyz123");
        cmem_disk_file_destructor_cmem_disk_file(&mut disk);
        assert!(!path.exists());
    }

    #[test]
    fn mem_disk_file_matches_fread_fwrite_item_counts_and_memory_drain() {
        let mut mem = cmem_disk_file_cmem_disk_file(true);
        cmem_disk_file_open(&mut mem, "ignored").unwrap();
        assert_eq!(cmem_disk_file_write(&mut mem, b"abcdefgh", 2, 3), 6);
        assert_eq!(cmem_disk_file_write(&mut mem, b"ijk", 1, 3), 3);
        let mut short = [0u8; 4];
        assert_eq!(cmem_disk_file_read(&mut mem, &mut short, 1, 4), 9);
        assert_eq!(&short, b"abcd");
        let mut after_drain = [0u8; 8];
        assert_eq!(cmem_disk_file_read(&mut mem, &mut after_drain, 1, 8), 0);

        let path =
            std::env::temp_dir().join(format!("kmc_rs_mem_disk_items_{}.bin", std::process::id()));
        let mut disk = cmem_disk_file_cmem_disk_file(false);
        cmem_disk_file_open(&mut disk, path.to_str().unwrap()).unwrap();
        assert_eq!(cmem_disk_file_write(&mut disk, b"abcdef", 2, 3), 3);
        cmem_disk_file_rewind(&mut disk).unwrap();
        let mut out = [0u8; 6];
        assert_eq!(cmem_disk_file_read(&mut disk, &mut out, 2, 3), 3);
        assert_eq!(&out, b"abcdef");
        assert_eq!(cmem_disk_file_write(&mut disk, b"abcdef", 0, 3), 0);
        assert_eq!(cmem_disk_file_read(&mut disk, &mut out, 0, 3), 0);
        cmem_disk_file_destructor_cmem_disk_file(&mut disk);
        assert!(!path.exists());
    }

    #[test]
    fn timer_variants_track_elapsed_wall_time() {
        let mut timer = cstop_watch_cstop_watch();
        cstop_watch_start_timer(&mut timer);
        cstop_watch_stop_timer(&mut timer);
        assert!(cstop_watch_get_elapsed_time(&timer) >= 0.0);
        assert_eq!(cstop_watch_lito_secs(50.0, 10.0), 5.0);

        let mut thread_timer = cthread_watch_cthread_watch();
        cthread_watch_start_timer(&mut thread_timer);
        cthread_watch_stop_timer(&mut thread_timer);
        assert!(cthread_watch_get_elapsed_time(&thread_timer) >= 0.0);
        assert_eq!(cthread_watch_lito_secs(21.0, 7.0), 3.0);

        let mut posix_thread_timer = cthread_watch_cthread_watch_b8058dde();
        cthread_watch_start_timer_0f3fcf2e(&mut posix_thread_timer);
        cthread_watch_stop_timer_4a44f4dd(&mut posix_thread_timer);
        assert!(cthread_watch_get_elapsed_time_5163aa85(&posix_thread_timer) >= 0.0);
    }

    #[test]
    fn application_selection_shell_matches_kmer_word_ranges() {
        let file = std::env::temp_dir().join(format!("kmc_app_stage1_{}.fq", std::process::id()));
        std::fs::write(&file, b"@r1\nACGT\n+\n!!!!\n@r2\nAAAAA\n+\n#####\n").unwrap();

        let mut stage1 = stage1_params::default();
        stage1_params_set_kmer_len(&mut stage1, 3).unwrap();
        stage1_params_set_input_files(&mut stage1, vec![file.to_string_lossy().to_string()]);
        stage1_params_set_input_file_type(&mut stage1, InputFileType::Fastq);
        let stage2 = stage2_params::default();

        let mut app = capplication_a2f83d74(33, 2);
        assert!(app.is_selected);
        assert_eq!(
            process_stage2(&mut app, &stage2).unwrap_err(),
            "Cannot run stage 2 when stage 1 was not run"
        );
        let selected_results = process_stage1(&mut app, &stage1).unwrap();
        assert_eq!(selected_results.n_seqences, 2);
        assert_eq!(selected_results.n_total_super_kmers, 0);
        assert_eq!(process_stage2(&mut app, &stage2).unwrap().n_total_kmers, 5);

        let mut delegated = capplication_a2f83d74(17, 2);
        assert!(!delegated.is_selected);
        let delegated_results = process_stage1(&mut delegated, &stage1).unwrap();
        assert_eq!(delegated_results.n_total_super_kmers, 0);
        assert_eq!(
            process_stage2(&mut delegated, &stage2)
                .unwrap()
                .n_total_kmers,
            5
        );

        let mut base = capplication_d03bb1aa(32);
        assert!(base.is_selected);
        assert_eq!(
            process_stage1_fdccd021(&mut base, &stage1)
                .unwrap()
                .n_total_super_kmers,
            0
        );
        assert_eq!(
            process_stage2_d6a97e92(&mut base, &stage2)
                .unwrap()
                .n_total_kmers,
            5
        );

        let mut bad = capplication_d03bb1aa(33);
        assert_eq!(
            process_stage1_fdccd021(&mut bad, &stage1).unwrap_err(),
            "Running stage 1 failed"
        );

        std::fs::remove_file(file).unwrap();
    }

    #[test]
    fn stage1_disk_storer_batches_parts_and_preserves_bin_order() {
        let dir =
            std::env::temp_dir().join(format!("kmc_stage1_disk_storer_{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let storer = ckmer_bin_storer_ckmer_bin_storer(dir.to_string_lossy().into_owned(), 3, 9, 6);
        let mut storer = cwkmer_bin_storer_cwkmer_bin_storer(storer);
        let records = [
            (0, b"abc".as_slice(), 1),
            (1, b"xy", 2),
            (0, b"def", 3),
            (0, b"uvw", 4),
            (2, b"1234", 5),
            (0, b"xyz", 6),
        ];
        let parts = records.into_iter().map(|(id, data, count)| {
            let size = data.len() as u32;
            (
                id,
                data.to_vec(),
                size,
                size,
                vec![(u64::from(size), count)],
            )
        });
        cwkmer_bin_storer_operator_from_queue(&mut storer, parts).unwrap();
        assert_eq!(storer.kbs.buffer_size_bytes, 0);
        assert_eq!(storer.kbs.total_size, 18);
        assert_eq!(
            std::fs::read(dir.join("kmc_00000.bin")).unwrap(),
            b"abcdefuvwxyz"
        );
        assert_eq!(std::fs::read(dir.join("kmc_00001.bin")).unwrap(), b"xy");
        assert_eq!(std::fs::read(dir.join("kmc_00002.bin")).unwrap(), b"1234");
        assert_eq!(storer.kbs.epd.data[0], [(3, 1), (3, 3), (3, 4), (3, 6)]);
        drop(storer);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn stage1_bin_collectors_reuse_returned_parts() {
        let pool = std::sync::Arc::new(ckmc_bin_part_pool {
            free: std::sync::Mutex::new(Vec::new()),
            part_size: 16,
            limit: 1,
        });
        let sequence = [0, 1, 2, 3, 0, 1];
        let mut collector = ckmer_bin_collector_ckmer_bin_collector(16, 0, 4, 0, true);
        collector.pmm_bins = Some(pool.clone());
        ckmer_bin_collector_put_extended_kmer(&mut collector, &sequence, 6);
        let allocation = collector.buffer.as_ptr();
        ckmer_bin_collector_flush(&mut collector);
        let part = collector.flushed_parts.pop().unwrap().1;
        assert_eq!(part, [2, 0b0001_1011, 0b0001_0000]);
        pool.recycle(part);
        pool.recycle(vec![0; 16]);
        assert_eq!(pool.free.lock().unwrap().len(), 1);

        let mut next = ckmer_bin_collector_ckmer_bin_collector(16, 1, 4, 0, true);
        next.pmm_bins = Some(pool);
        ckmer_bin_collector_put_extended_kmer(&mut next, &sequence, 6);
        assert_eq!(next.buffer.as_ptr(), allocation);
    }

    #[test]
    fn bin_writer_and_storer_shells_preserve_names_and_dispatch() {
        let writer_dir =
            std::env::temp_dir().join(format!("kmc_big_bin_writer_{}", std::process::id()));
        std::fs::create_dir_all(&writer_dir).unwrap();
        let writer_work = writer_dir.to_string_lossy().into_owned();
        let writer_file_7 = writer_dir.join("kmc_00007_003_003.bin");
        let writer_file_8 = writer_dir.join("kmc_00008_001_001.bin");
        let mut writer = cbig_kmer_bin_writer_cbig_kmer_bin_writer(writer_work);
        writer.bin_id = 7;
        writer.sub_bin_id = 3;
        assert_eq!(
            std::path::Path::new(&cbig_kmer_bin_writer_get_name(&mut writer)),
            writer_file_7
        );
        writer.bin_id = -1;
        writer.sub_bin_id = -2;
        assert_eq!(
            std::path::Path::new(&cbig_kmer_bin_writer_get_name(&mut writer)),
            writer_dir.join("kmc_000-1_0-2_0-2.bin")
        );
        writer.bin_id = 7;
        writer.sub_bin_id = 3;
        assert_eq!(
            writer.working_directory,
            format!("{}/", writer_dir.to_string_lossy())
        );
        assert!(!writer.processed);
        writer
            .pending_parts
            .push((7, 3, b"abc".to_vec(), vec![1, 2], true));
        let mut wrapper = cwbig_kmer_bin_writer_cwbig_kmer_bin_writer(writer);
        cwbig_kmer_bin_writer_operator(&mut wrapper);
        assert!(wrapper.bkb_writer.processed);
        assert!(wrapper.bkb_writer.completed);
        assert_eq!(wrapper.bkb_writer.disk_written, 19);
        assert_eq!(wrapper.bkb_writer.written_files.len(), 1);
        let (bin, sub_bin, name, size) = &wrapper.bkb_writer.written_files[0];
        assert_eq!((*bin, *sub_bin, *size), (7, 3, 19));
        assert_eq!(std::path::Path::new(name), writer_file_7);
        assert_eq!(wrapper.bkb_writer.completed_bins, vec![7]);
        assert_eq!(
            std::fs::read(&writer_file_7).unwrap(),
            [b"abc".as_slice(), &1u64.to_le_bytes(), &2u64.to_le_bytes()].concat()
        );
        wrapper.bkb_writer.disk_written = u64::MAX;
        wrapper
            .bkb_writer
            .pending_parts
            .push((8, 1, b"x".to_vec(), Vec::new(), true));
        cbig_kmer_bin_writer_process(&mut wrapper.bkb_writer);
        assert_eq!(wrapper.bkb_writer.disk_written, 0);
        let (bin, sub_bin, name, size) = wrapper.bkb_writer.written_files.last().unwrap();
        assert_eq!((*bin, *sub_bin, *size), (8, 1, 1));
        assert_eq!(std::path::Path::new(name), writer_file_8);
        assert_eq!(std::fs::read(&writer_file_8).unwrap(), b"x");

        let storer_dir =
            std::env::temp_dir().join(format!("kmc_bin_storer_{}", std::process::id()));
        std::fs::create_dir_all(&storer_dir).unwrap();
        let storer_work = storer_dir.to_string_lossy().into_owned();
        let mut storer = ckmer_bin_storer_ckmer_bin_storer(storer_work.clone(), 2, 10, 10);
        assert!(ckmer_bin_storer_open_files(&mut storer));
        let storer_file0 = storer_dir.join("kmc_00000.bin");
        let storer_file1 = storer_dir.join("kmc_00001.bin");
        assert_eq!(
            storer
                .opened_files
                .iter()
                .map(std::path::Path::new)
                .collect::<Vec<_>>(),
            [storer_file0.as_path(), storer_file1.as_path()]
        );
        assert_eq!(
            std::path::Path::new(&ckmer_bin_storer_get_name(&mut storer, -1)),
            storer_dir.join("kmc_000-1.bin")
        );
        assert_eq!(std::fs::read(&storer_file0).unwrap(), b"");
        assert_eq!(std::fs::read(&storer_file1).unwrap(), b"");
        storer.buffer[0].push(b"abc".to_vec());
        storer.buf_sizes[0] = 3;
        storer.buffer_size_bytes = 3;
        storer.max_buf_size = 3;
        storer.max_buf_size_id = 0;
        ckmer_bin_storer_put_bin_to_tmp_file(&mut storer, 0);
        assert_eq!(storer.total_size, 3);
        assert!(storer.buffer[0].is_empty());
        assert_eq!(std::fs::read(&storer_file0).unwrap(), b"abc");
        storer.buffer[0].push(b"x".to_vec());
        storer.buf_sizes[0] = 1;
        storer.total_size = u64::MAX;
        storer.buffer_size_bytes = 0;
        ckmer_bin_storer_put_bin_to_tmp_file(&mut storer, 0);
        assert_eq!(storer.total_size, 0);
        assert_eq!(storer.buffer_size_bytes, u64::MAX);
        assert!(storer.buffer[0].is_empty());
        assert_eq!(std::fs::read(&storer_file0).unwrap(), b"abcx");

        storer.input_queue.push((1, b"12345".to_vec()));
        let mut wrapped = cwkmer_bin_storer_cwkmer_bin_storer(storer);
        cwkmer_bin_storer_operator(&mut wrapped);
        assert!(wrapped.kbs.buffer.is_empty());
        assert!(wrapped.kbs.completed);
        assert_eq!(wrapped.kbs.total_size, 5);
        assert_eq!(std::fs::read(&storer_file0).unwrap(), b"");
        assert_eq!(std::fs::read(&storer_file1).unwrap(), b"12345");

        let queued_dir =
            std::env::temp_dir().join(format!("kmc_bin_storer_queued_{}", std::process::id()));
        std::fs::create_dir_all(&queued_dir).unwrap();
        let queued_file = queued_dir.join("kmc_00000.bin");
        let mut queued =
            ckmer_bin_storer_ckmer_bin_storer(queued_dir.to_string_lossy().into_owned(), 1, 10, 10);
        assert!(ckmer_bin_storer_open_files(&mut queued));
        queued.buffer_size_bytes = u64::MAX;
        queued.input_queue.push((0, b"z".to_vec()));
        ckmer_bin_storer_process_queue(&mut queued);
        assert_eq!(queued.total_size, 1);
        assert_eq!(queued.buffer_size_bytes, u64::MAX);
        assert_eq!(std::fs::read(&queued_file).unwrap(), b"z");

        std::fs::remove_dir_all(storer_dir).unwrap();
        std::fs::remove_dir_all(queued_dir).unwrap();
        std::fs::remove_dir_all(writer_dir).unwrap();
    }

    #[test]
    fn develop_log_helpers_format_original_headers() {
        let log = map_log(2, 4, &[0, -1, 3, 4]);
        assert!(log.starts_with("SIGNMATURE | ACGT | BIN NO\n"));
        assert!(log.contains("0\t\tAA\t0\n"));
        assert!(log.contains("1\t\tAC\tDISABLED_SIGNATURE\n"));
        let mut queues = ckmcqueues {
            bd: cbin_desc_cbin_desc(2, 9),
        };
        cbin_desc_insert(&mut queues.bd, 0, false, "bin0".to_string());
        cbin_desc_update(&mut queues.bd, 0, 127, 5, 7, 3);
        cbin_desc_insert(&mut queues.bd, 1, false, "bin1".to_string());
        cbin_desc_update(&mut queues.bd, 1, 256, 9, 11, 4);
        cbin_desc_init_sort(&mut queues.bd, &[(1, 0), (0, 0)]);
        let params = ckmcparams {
            max_x: 0,
            kmer_len: 9,
            cutoff_min: 2,
            cutoff_max: 255,
            counter_max: 255,
            lut_prefix_len: 1,
        };
        assert_eq!(
            save_bins_stats(&mut queues, &params, 16, 123, 2, 4, &[0, 1, 1, -1]),
            "bin_id;n_rec;n_super_kmers;size;2nd stage MEM;n_singatures\n1;9;4;256;768;2\n0;5;3;256;768;1\nSUMMARY;14;7;512\nn_reads: 123\n"
        );
        assert_eq!(queues.bd.bin_id, -1);
    }

    #[test]
    fn bam_prepare_skips_header_and_carries_split_records() {
        let mut reader = cfastq_reader::default();
        let mut bam = Vec::new();
        bam.extend_from_slice(b"BAM\x01");
        bam.extend_from_slice(&0i32.to_le_bytes());
        bam.extend_from_slice(&0i32.to_le_bytes());
        bam.extend_from_slice(&3i32.to_le_bytes());
        bam.extend_from_slice(b"abc");
        bam.extend_from_slice(&5i32.to_le_bytes());
        bam.extend_from_slice(b"xy");

        cfastq_reader_prepare_part_for_splitter(&mut reader, &bam, 0, 11).unwrap();
        assert_eq!(reader.bam_current_file_no, Some(11));
        assert_eq!(
            reader.pushed_parts,
            vec![(b"\x03\0\0\0abc".to_vec(), ReadType::Na)]
        );
        assert_eq!(reader.bam_prev_part_size, 6);
        assert_eq!(reader.bam_prev_part_data, b"\x05\0\0\0xy");

        cfastq_reader_prepare_part_for_splitter(&mut reader, b"z12", 1, 11).unwrap();
        assert_eq!(
            reader.pushed_parts,
            vec![
                (b"\x03\0\0\0abc".to_vec(), ReadType::Na),
                (b"\x05\0\0\0xyz12".to_vec(), ReadType::Na),
                (Vec::new(), ReadType::Na),
            ]
        );
        assert_eq!(reader.bam_prev_part_size, 0);
        assert!(reader.bam_prev_part_data.is_empty());
    }

    #[test]
    fn bam_binary_part_inflates_stored_bgzf_and_prepares_records() {
        let crc32 = |bytes: &[u8]| -> u32 {
            let mut crc = 0xffff_ffffu32;
            for b in bytes {
                crc ^= *b as u32;
                for _ in 0..8 {
                    let mask = 0u32.wrapping_sub(crc & 1);
                    crc = (crc >> 1) ^ (0xedb8_8320 & mask);
                }
            }
            !crc
        };
        let mut bam = Vec::new();
        bam.extend_from_slice(b"BAM\x01");
        bam.extend_from_slice(&0i32.to_le_bytes());
        bam.extend_from_slice(&0i32.to_le_bytes());
        bam.extend_from_slice(&3i32.to_le_bytes());
        bam.extend_from_slice(b"abc");

        let mut deflate = Vec::new();
        deflate.push(0x01);
        deflate.extend_from_slice(&(bam.len() as u16).to_le_bytes());
        deflate.extend_from_slice(&(!(bam.len() as u16)).to_le_bytes());
        deflate.extend_from_slice(&bam);

        let bsize = (18 + deflate.len() + 8 - 1) as u16;
        let mut bgzf = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        bgzf.extend_from_slice(&bsize.to_le_bytes());
        bgzf.extend_from_slice(&deflate);
        bgzf.extend_from_slice(&crc32(&bam).to_le_bytes());
        bgzf.extend_from_slice(&(bam.len() as u32).to_le_bytes());

        let mut reader = cfastq_reader {
            part_size: 1 << 20,
            ..Default::default()
        };
        cfastq_reader_process_bam_binary_part(&mut reader, &bgzf, 0, 5).unwrap();
        assert_eq!(reader.bam_binary_parts_processed, 1);
        assert_eq!(reader.part, bam);
        assert_eq!(reader.part_filled, reader.part.len() as u64);
        assert_eq!(
            reader.pushed_parts,
            vec![(b"\x03\0\0\0abc".to_vec(), ReadType::Na)]
        );
    }

    #[test]
    fn kff_writer_emits_header_sections_index_and_footer() {
        let path = std::env::temp_dir().join(format!("kmc_kff_writer_{}.kff", std::process::id()));
        let mut writer =
            ckffwriter_ckffwriter(path.to_str().unwrap(), 1, 5, 1, 2, 9, 0b0001_1011).unwrap();
        assert_eq!(writer.cur_file_size, 77);
        assert_eq!(writer.index, [12]);

        ckffwriter_store_whole_section(&mut writer, &[0xaa, 0xbb, 0x03], 1).unwrap();
        assert_eq!(writer.index, [12, 77]);

        let wrap_path =
            std::env::temp_dir().join(format!("kmc_kff_writer_wrap_{}.kff", std::process::id()));
        let mut wrap_writer =
            ckffwriter_ckffwriter(wrap_path.to_str().unwrap(), 1, 5, 1, 2, 9, 0).unwrap();
        wrap_writer.cur_file_size = u64::MAX;
        ckffwriter_store_whole_section(&mut wrap_writer, &[0, 1, 2], 1).unwrap();
        assert_eq!(wrap_writer.cur_file_size, 11);
        wrap_writer.section_part_state.nb_recs = u64::MAX;
        ckffwriter_store_section_part(&mut wrap_writer, &[3, 4, 5], 1).unwrap();
        assert_eq!(wrap_writer.section_part_state.nb_recs, 0);
        ckffwriter_destructor_ckffwriter(&mut wrap_writer).unwrap();

        ckffwriter_init_section(&mut writer).unwrap();
        let nb_recs_offset = writer.section_part_state.where_to_store_nb_recs as usize;
        ckffwriter_store_section_part(&mut writer, &[0x10, 0x20, 0x01, 0x30, 0x40, 0x02], 2)
            .unwrap();
        ckffwriter_finish_section(&mut writer).unwrap();
        assert_eq!(writer.section_part_state.nb_recs, 2);

        ckffwriter_destructor_ckffwriter(&mut writer).unwrap();
        ckffwriter_destructor_ckffwriter(&mut writer).unwrap();

        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(&bytes[..3], b"KFF");
        assert_eq!(bytes[3], 1);
        assert_eq!(bytes[4], 0);
        assert_eq!(bytes[5], 0b0001_1011);
        assert_eq!(bytes[6], 1);
        assert_eq!(bytes[7], 1);
        assert_eq!(&bytes[8..12], &0u32.to_be_bytes());
        assert_eq!(bytes[12], b'v');
        assert_eq!(&bytes[13..21], &4u64.to_be_bytes());
        assert_eq!(bytes[77], b'r');
        assert_eq!(&bytes[78..86], &1u64.to_be_bytes());
        assert_eq!(&bytes[86..89], &[0xaa, 0xbb, 0x03]);
        assert_eq!(bytes[89], b'r');
        assert_eq!(
            &bytes[nb_recs_offset..nb_recs_offset + 8],
            &2u64.to_be_bytes()
        );
        assert!(bytes.windows(2).any(|w| w == b"i\0"));
        assert!(bytes
            .windows("first_index\0".len())
            .any(|w| w == b"first_index\0"));
        assert!(bytes
            .windows("footer_size\0".len())
            .any(|w| w == b"footer_size\0"));
        assert_eq!(&bytes[bytes.len() - 3..], b"KFF");

        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn kmer_bin_completer_shell_preserves_output_bookkeeping() {
        let completer_prefix =
            std::env::temp_dir().join(format!("kmc_bin_completer_{}", std::process::id()));
        let completer_pre_path = completer_prefix.with_extension("kmc_pre");
        let completer_suf_path = completer_prefix.with_extension("kmc_suf");
        let mut completer = ckmer_bin_completer_ckmer_bin_completer(
            completer_prefix.to_string_lossy().into_owned(),
            31,
            2,
            3,
            70_000,
            255,
            5,
            false,
            false,
            false,
            1,
            OutputType::KMC,
        );
        assert_eq!(
            completer.kmer_file_name,
            completer_suf_path.to_string_lossy()
        );
        assert_eq!(
            completer.lut_file_name,
            completer_pre_path.to_string_lossy()
        );
        completer.s_mapper = csignature_mapper_csignature_mapper(2, 2);
        completer.s_mapper.signature_map = vec![0, 1, 1, 0, 1];
        let mut lut = Vec::new();
        lut.extend_from_slice(&2u64.to_le_bytes());
        lut.extend_from_slice(&3u64.to_le_bytes());
        completer.ready_bins.push((
            1,
            b"abcdef".to_vec(),
            vec![(1, 4), (4, 6)],
            lut,
            10,
            2,
            1,
            20,
        ));

        ckmer_bin_completer_process_bins_first_stage(&mut completer).unwrap();
        assert_eq!(completer.counter_size, 1);
        assert_eq!(completer.sig_map_size, 17);
        assert_eq!(&completer.out_lut[..4], b"KMCP");
        assert_eq!(&completer.out_kmer[..4], b"KMCS");
        assert!(completer.out_kmer.ends_with(b"bcdef"));
        assert_eq!(
            &completer.out_lut[4..20],
            &[0u64.to_le_bytes(), 2u64.to_le_bytes()].concat()
        );
        assert_eq!(completer.n_recs, 5);
        assert_eq!(ckmer_bin_completer_get_total(&completer), (10, 2, 1, 20));
        assert_eq!(completer.sig_map[1], 0);
        assert_eq!(completer.sig_map[2], 0);
        assert_eq!(completer.lut_pos, 1);

        completer.n_recs = 11;
        completer.n_unique = 100;
        completer.n_cutoff_min = 7;
        completer.n_cutoff_max = 5;
        completer.n_total = 200;
        completer.sig_map[3] = 9;
        assert_eq!(ckmer_bin_completer_get_total(&completer), (100, 7, 5, 200));

        ckmer_bin_completer_process_bins_second_stage(&mut completer).unwrap();
        assert!(completer.out_kmer.ends_with(b"KMCS"));
        assert!(completer.out_lut.ends_with(b"KMCP"));
        assert!(completer.sig_map.is_empty());
        assert!(completer
            .out_lut
            .windows(4)
            .any(|w| w == 31u32.to_le_bytes()));
        assert!(completer
            .out_lut
            .windows(8)
            .any(|w| w == 88u64.to_le_bytes()));
        assert_eq!(
            std::fs::read(&completer_suf_path).unwrap(),
            completer.out_kmer
        );
        assert_eq!(
            std::fs::read(&completer_pre_path).unwrap(),
            completer.out_lut
        );
        std::fs::remove_file(&completer_suf_path).unwrap();
        std::fs::remove_file(&completer_pre_path).unwrap();

        let wrap_prefix =
            std::env::temp_dir().join(format!("kmc_wrap_completer_{}", std::process::id()));
        let wrap_pre_path = wrap_prefix.with_extension("kmc_pre");
        let wrap_suf_path = wrap_prefix.with_extension("kmc_suf");
        let mut wrap_completer = ckmer_bin_completer_ckmer_bin_completer(
            wrap_prefix.to_string_lossy().into_owned(),
            31,
            2,
            2,
            9,
            255,
            4,
            true,
            false,
            false,
            1,
            OutputType::KMC,
        );
        ckmer_bin_completer_process_bins_first_stage(&mut wrap_completer).unwrap();
        wrap_completer.n_unique = 0;
        wrap_completer.n_cutoff_min = 1;
        wrap_completer.n_cutoff_max = 1;
        ckmer_bin_completer_process_bins_second_stage(&mut wrap_completer).unwrap();
        assert!(wrap_completer
            .out_lut
            .windows(8)
            .any(|w| w == (u64::MAX - 1).to_le_bytes()));
        assert_eq!(
            std::fs::read(&wrap_suf_path).unwrap(),
            wrap_completer.out_kmer
        );
        assert_eq!(
            std::fs::read(&wrap_pre_path).unwrap(),
            wrap_completer.out_lut
        );
        std::fs::remove_file(wrap_suf_path).unwrap();
        std::fs::remove_file(wrap_pre_path).unwrap();

        let strict_prefix =
            std::env::temp_dir().join(format!("kmc_strict_completer_{}", std::process::id()));
        let strict_pre_path = strict_prefix.with_extension("kmc_pre");
        let strict_suf_path = strict_prefix.with_extension("kmc_suf");
        let mut strict = ckmer_bin_completer_ckmer_bin_completer(
            strict_prefix.to_string_lossy().into_owned(),
            31,
            2,
            1,
            255,
            255,
            4,
            true,
            false,
            true,
            1,
            OutputType::KMC,
        );
        strict.s_mapper = csignature_mapper_csignature_mapper(2, 2);
        strict.s_mapper.signature_map = vec![0, 1, 1, 0, 1];
        ckmer_bin_completer_process_bins_first_stage(&mut strict).unwrap();
        let mut strict_lut = Vec::new();
        strict_lut.extend_from_slice(&4u64.to_le_bytes());
        strict
            .strict_bins
            .push((1, b"xx".to_vec(), strict_lut, 6, 1, 2, 9, true));
        ckmer_bin_completer_process_bins_second_stage(&mut strict).unwrap();
        assert_eq!(strict.n_recs, 4);
        assert_eq!(ckmer_bin_completer_get_total(&strict), (6, 1, 2, 9));
        assert!(strict.out_kmer.windows(2).any(|w| w == b"xx"));
        assert!(strict.out_lut.windows(8).any(|w| w == 0u64.to_le_bytes()));
        assert_eq!(std::fs::read(&strict_suf_path).unwrap(), strict.out_kmer);
        assert_eq!(std::fs::read(&strict_pre_path).unwrap(), strict.out_lut);
        std::fs::remove_file(strict_suf_path).unwrap();
        std::fs::remove_file(strict_pre_path).unwrap();

        let mut bytes = Vec::new();
        assert!(ckmer_bin_completer_store_uint(&mut bytes, 0x0102_0304, 4));
        assert_eq!(bytes, [0x04, 0x03, 0x02, 0x01]);

        let small_buf = csmall_kbuf {
            buf: vec![0, 1, 2, 5, 300, 0, 0, 0, 7, 0, 0, 0, 0, 0, 0, 0],
        };
        let small_prefix =
            std::env::temp_dir().join(format!("kmc_small_kmc_{}", std::process::id()));
        let small_pre_path = small_prefix.with_extension("kmc_pre");
        let small_suf_path = small_prefix.with_extension("kmc_suf");
        let mut small = csmall_kcompleter_csmall_kcompleter(
            1,
            255,
            2,
            255,
            true,
            2,
            false,
            1024,
            small_prefix.to_string_lossy().into_owned(),
            OutputType::KMC,
        );
        assert!(csmall_kcompleter_complete(&mut small, &small_buf).unwrap());
        assert_eq!(csmall_kcompleter_get_total(&small), (5, 1, 1));
        assert_eq!(&small.out_pre[..4], b"KMCP");
        assert_eq!(&small.out_suf[..4], b"KMCS");
        assert!(small.out_pre.ends_with(b"KMCP"));
        assert!(small.out_suf.ends_with(b"KMCS"));
        assert!(small.out_suf.windows(2).any(|w| w == [2u8, 5u8]));
        assert_eq!(std::fs::read(&small_pre_path).unwrap(), small.out_pre);
        assert_eq!(std::fs::read(&small_suf_path).unwrap(), small.out_suf);
        std::fs::remove_file(small_pre_path).unwrap();
        std::fs::remove_file(small_suf_path).unwrap();

        let wide_small_buf = csmall_kbuf {
            buf: vec![0, 1u64 << 40, 0, 0],
        };
        let wide_small_prefix =
            std::env::temp_dir().join(format!("kmc_wide_small_kmc_{}", std::process::id()));
        let wide_small_pre_path = wide_small_prefix.with_extension("kmc_pre");
        let wide_small_suf_path = wide_small_prefix.with_extension("kmc_suf");
        let mut wide_small = csmall_kcompleter_csmall_kcompleter(
            1,
            1u64 << 40,
            1,
            1u64 << 40,
            true,
            1,
            false,
            1024,
            wide_small_prefix.to_string_lossy().into_owned(),
            OutputType::KMC,
        );
        assert!(csmall_kcompleter_complete(&mut wide_small, &wide_small_buf).unwrap());
        assert!(wide_small
            .out_pre
            .windows(4)
            .any(|w| w == 6u32.to_le_bytes()));
        assert!(wide_small
            .out_suf
            .windows(6)
            .any(|w| w == [0, 0, 0, 0, 0, 1]));
        assert_eq!(
            std::fs::read(&wide_small_pre_path).unwrap(),
            wide_small.out_pre
        );
        assert_eq!(
            std::fs::read(&wide_small_suf_path).unwrap(),
            wide_small.out_suf
        );
        std::fs::remove_file(wide_small_pre_path).unwrap();
        std::fs::remove_file(wide_small_suf_path).unwrap();

        let kff_prefix =
            std::env::temp_dir().join(format!("kmc_kff_completer_{}", std::process::id()));
        let kff_path = kff_prefix.with_extension("kff");
        let mut kff = ckmer_bin_completer_ckmer_bin_completer(
            kff_prefix.to_string_lossy().into_owned(),
            21,
            2,
            1,
            255,
            255,
            4,
            true,
            false,
            false,
            1,
            OutputType::KFF,
        );
        let rec_size = ((21 + 3) / 4 + 1) as usize;
        kff.ready_bins.push((
            0,
            vec![7; rec_size * 2],
            vec![(0, (rec_size * 2) as u64)],
            Vec::new(),
            2,
            0,
            0,
            2,
        ));
        let mut wrapper = cwkmer_bin_completer_cwkmer_bin_completer(kff);
        cwkmer_bin_completer_init_stage2(&mut wrapper);
        assert!(wrapper.kbc.as_ref().unwrap().stage2_initialized);
        cwkmer_bin_completer_operator(&mut wrapper, true).unwrap();
        assert_eq!(
            wrapper.kbc.as_ref().unwrap().kff_writer_path.as_deref(),
            Some(kff_path.to_str().unwrap())
        );
        assert_eq!(cwkmer_bin_completer_get_total(&wrapper), (2, 0, 0, 2));
        drop(wrapper);
        let kff_bytes = std::fs::read(&kff_path).unwrap();
        assert_eq!(&kff_bytes[..3], b"KFF");
        assert!(kff_bytes.windows(1).any(|w| w == b"r"));
        assert_eq!(&kff_bytes[kff_bytes.len() - 3..], b"KFF");
        std::fs::remove_file(kff_path).unwrap();

        let small_kff_prefix =
            std::env::temp_dir().join(format!("kmc_small_kff_{}", std::process::id()));
        let small_kff_path = small_kff_prefix.with_extension("kff");
        let mut small_kff = csmall_kcompleter_csmall_kcompleter(
            1,
            255,
            2,
            255,
            true,
            2,
            false,
            1024,
            small_kff_prefix.to_string_lossy().into_owned(),
            OutputType::KFF,
        );
        assert!(csmall_kcompleter_complete(&mut small_kff, &small_buf).unwrap());
        assert_eq!(csmall_kcompleter_get_total(&small_kff), (5, 1, 1));
        let small_kff_bytes = std::fs::read(&small_kff_path).unwrap();
        assert_eq!(&small_kff_bytes[..3], b"KFF");
        assert!(small_kff_bytes.windows(1).any(|w| w == b"r"));
        assert_eq!(&small_kff_bytes[small_kff_bytes.len() - 3..], b"KFF");
        std::fs::remove_file(small_kff_path).unwrap();

        let wide_kff_prefix =
            std::env::temp_dir().join(format!("kmc_small_wide_kff_{}", std::process::id()));
        let wide_kff_path = wide_kff_prefix.with_extension("kff");
        let mut wide_kff = csmall_kcompleter_csmall_kcompleter(
            1,
            1u64 << 40,
            1,
            1u64 << 40,
            true,
            1,
            false,
            1024,
            wide_kff_prefix.to_string_lossy().into_owned(),
            OutputType::KFF,
        );
        assert!(csmall_kcompleter_complete(&mut wide_kff, &wide_small_buf).unwrap());
        let wide_kff_bytes = std::fs::read(&wide_kff_path).unwrap();
        assert!(wide_kff_bytes
            .windows("counter_size\0".len() + 8)
            .any(|w| w.ends_with(&6u64.to_be_bytes())));
        assert!(wide_kff_bytes.windows(6).any(|w| w == [1, 0, 0, 0, 0, 0]));
        std::fs::remove_file(wide_kff_path).unwrap();
    }

    #[test]
    fn kmer_bin_completer_and_stats_splitter_wrap_signature_shift_sizes() {
        let mut completer = ckmer_bin_completer_ckmer_bin_completer(
            "db".to_string(),
            31,
            16,
            3,
            255,
            255,
            5,
            false,
            false,
            false,
            1,
            OutputType::KMC,
        );
        ckmer_bin_completer_process_bins_first_stage(&mut completer).unwrap();
        assert_eq!(completer.sig_map_size, 2);
        assert_eq!(completer.sig_map.len(), 2);

        let spl = csplitter_csplitter(InputType::Fasta, true, 31, 32, false, 1024);
        let wrapper = cwstats_splitter_cwstats_splitter(Vec::new(), spl);
        assert_eq!(wrapper.stats.len(), 2);
    }

    #[test]
    fn kmer_bin_collector_packs_extended_kmers_and_reader_wrapper_dispatches() {
        let mut collector = ckmer_bin_collector_ckmer_bin_collector(16, 4, 3, 1, false);
        ckmer_bin_collector_put_extended_kmer(&mut collector, &[0, 1, 2, 3, 0], 5);
        assert_eq!(collector.buffer_pos, 3);
        assert_eq!(&collector.buffer[..3], &[2, 0b0001_1011, 0]);
        assert_eq!(collector.n_recs, 3);
        assert_eq!(collector.n_plus_x_recs, 2);
        assert_eq!(collector.n_super_kmers, 1);
        assert_eq!(collector.super_kmer_no, 0);

        ckmer_bin_collector_flush(&mut collector);
        assert_eq!(collector.flushed_parts.len(), 1);
        assert_eq!(collector.flushed_parts[0].0, 4);
        assert_eq!(collector.flushed_parts[0].1, vec![2, 0b0001_1011, 0]);
        assert_eq!(collector.flushed_parts[0].2, vec![(3, 2)]);
        assert_eq!(collector.flushed_parts[0].3, 3);
        assert_eq!(collector.flushed_parts[0].4, 2);
        assert_eq!(collector.flushed_parts[0].5, 1);

        let mut wrap_collector = ckmer_bin_collector_ckmer_bin_collector(16, 5, 3, 1, false);
        wrap_collector.buffer_pos = 1;
        wrap_collector.prev_pos = 2;
        wrap_collector.super_kmer_no = 1 << 12;
        wrap_collector.prev_n_plus_x_recs = 1;
        wrap_collector.n_recs = u32::MAX;
        wrap_collector.n_plus_x_recs = u32::MAX;
        wrap_collector.n_super_kmers = u32::MAX;
        ckmer_bin_collector_put_extended_kmer(&mut wrap_collector, &[0, 1, 2], 3);
        assert_eq!(
            wrap_collector.expander_parts[0],
            (u64::MAX, u32::MAX as u64 - 1)
        );
        assert_eq!(wrap_collector.super_kmer_no, 0);
        assert_eq!(wrap_collector.n_recs, 0);
        assert_eq!(wrap_collector.n_plus_x_recs, 0);
        assert_eq!(wrap_collector.n_super_kmers, 0);

        let mut reader = cbig_kmer_bin_reader_cbig_kmer_bin_reader(1024, 31);
        assert_eq!(reader.sm_mem_part_input_file, 1024);
        assert_eq!(reader.kmer_len, 31);
        reader.big_bins.push((9, vec![0, 1, 2, 3], 4));
        cbig_kmer_bin_reader_process_big_bin(&mut reader);
        assert_eq!(reader.processed_big_bins, 1);
        assert_eq!(reader.removed_size, 4);
        assert_eq!(reader.emitted_parts, vec![(9, vec![0, 1, 2, 3])]);
        assert!(reader.completed);
        cbig_kmer_bin_reader_destructor_cbig_kmer_bin_reader(&mut reader);
        assert!(reader.destroyed);

        let mut wrap_reader = cbig_kmer_bin_reader_cbig_kmer_bin_reader(1024, 31);
        wrap_reader.removed_size = u64::MAX;
        wrap_reader.processed_big_bins = u64::MAX;
        wrap_reader.big_bins.push((10, vec![0, 1, 2, 3], 4));
        cbig_kmer_bin_reader_process_big_bin(&mut wrap_reader);
        assert_eq!(wrap_reader.removed_size, 3);
        assert_eq!(wrap_reader.processed_big_bins, 0);

        let mut chunked_reader = cbig_kmer_bin_reader_cbig_kmer_bin_reader(4, 3);
        chunked_reader.big_bins.push((11, vec![0, 9, 3, 1, 2], 5));
        cbig_kmer_bin_reader_process_big_bin(&mut chunked_reader);
        assert_eq!(
            chunked_reader.emitted_parts,
            vec![(11, vec![0, 9]), (11, vec![3, 1, 2])]
        );

        let mut wrapper = cwbig_kmer_bin_reader_cwbig_kmer_bin_reader(reader);
        cwbig_kmer_bin_reader_operator(&mut wrapper);
        assert_eq!(wrapper.bkb_reader.as_ref().unwrap().processed_big_bins, 1);
    }

    #[test]
    fn fastq_reader_data_src_plain_reads_packs_and_flags_file_boundaries() {
        let packs = vec![
            (b"abc".to_vec(), FilePart::Begin, CompressionType::Plain),
            (b"def".to_vec(), FilePart::Middle, CompressionType::Plain),
            (Vec::new(), FilePart::End, CompressionType::Plain),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 4];
        let mut last = false;
        let mut first = false;
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 4, &mut last, &mut first)
                .unwrap(),
            4
        );
        assert!(first);
        assert!(!last);
        assert_eq!(&out, b"abcd");

        let mut out2 = [0u8; 4];
        assert_eq!(
            cfastq_reader_data_src_read(&mut src, &mut out2, 4, &mut last).unwrap(),
            2
        );
        assert!(last);
        assert_eq!(&out2[..2], b"ef");
        assert!(!cfastq_reader_data_src_finished(&src));
        assert_eq!(
            cfastq_reader_data_src_read(&mut src, &mut out2, 4, &mut last).unwrap(),
            0
        );
        assert!(cfastq_reader_data_src_finished(&src));

        let packs = vec![
            (b"aa".to_vec(), FilePart::Begin, CompressionType::Plain),
            (Vec::new(), FilePart::End, CompressionType::Plain),
            (b"bb".to_vec(), FilePart::Begin, CompressionType::Plain),
            (Vec::new(), FilePart::End, CompressionType::Plain),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);
        let mut out = [0u8; 8];
        let mut last = false;
        let mut first = false;
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap(),
            2
        );
        assert!(first);
        assert!(last);
        assert_eq!(&out[..2], b"aa");
        assert!(!cfastq_reader_data_src_finished(&src));
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap(),
            2
        );
        assert!(first);
        assert!(last);
        assert_eq!(&out[..2], b"bb");
    }

    #[test]
    fn fastq_reader_data_src_gzip_reads_multimember_payload() {
        let mut first_member = Vec::new();
        {
            let mut enc =
                flate2::write::GzEncoder::new(&mut first_member, flate2::Compression::fast());
            enc.write_all(b"abc").unwrap();
            enc.finish().unwrap();
        }
        let mut second_member = Vec::new();
        {
            let mut enc =
                flate2::write::GzEncoder::new(&mut second_member, flate2::Compression::fast());
            enc.write_all(b"def").unwrap();
            enc.finish().unwrap();
        }
        let packs = vec![
            (first_member, FilePart::Begin, CompressionType::Gzip),
            (second_member, FilePart::Middle, CompressionType::Gzip),
            (Vec::new(), FilePart::End, CompressionType::Gzip),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 4];
        let mut last = false;
        let mut first = false;
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 4, &mut last, &mut first)
                .unwrap(),
            4
        );
        assert!(first);
        assert!(!last);
        assert_eq!(&out, b"abcd");

        let mut out2 = [0u8; 4];
        assert_eq!(
            cfastq_reader_data_src_read(&mut src, &mut out2, 4, &mut last).unwrap(),
            2
        );
        assert!(last);
        assert_eq!(&out2[..2], b"ef");
        assert!(!cfastq_reader_data_src_finished(&src));
        assert_eq!(
            cfastq_reader_data_src_read(&mut src, &mut out2, 4, &mut last).unwrap(),
            0
        );
        assert!(cfastq_reader_data_src_finished(&src));
    }

    #[test]
    fn raw_prefetch_recycles_buffers_and_stops_before_eof() {
        let path = std::env::temp_dir().join(format!("kmc_raw_prefetch_{}", std::process::id()));
        let data: Vec<u8> = (0..100).collect();
        std::fs::write(&path, &data).unwrap();
        let params = stage1_params {
            input_files: vec![path.to_string_lossy().into_owned()],
            ..Default::default()
        };
        let queue = cbinary_pack_queue::with_raw_buffers(10);
        std::thread::scope(|scope| {
            let raw = scope.spawn(|| {
                cwbinary_files_reader_operator(&params, std::slice::from_ref(&queue), None, false)
            });
            let mut reader = cfastq_reader_data_src::default();
            cfastq_reader_data_src_set_queue(&mut reader, queue.clone());
            let mut prefix = [0; 31];
            let mut last = false;
            assert_eq!(
                cfastq_reader_data_src_read(&mut reader, &mut prefix, 31, &mut last).unwrap(),
                31
            );
            assert!(!last);
            assert_eq!(&prefix, &data[..31]);
            cbinary_pack_queue_ignore_rest(&queue);
            cfastq_reader_data_src_ignore_rest(&mut reader);
            raw.join().unwrap().unwrap();
        });
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn fastq_reader_stream_gzip_checks_magic_across_refill() {
        let member = |payload: &[u8]| {
            let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            writer.write_all(payload).unwrap();
            writer.finish().unwrap()
        };
        let first = member(b"first");
        let second = member(b"last");
        let cases = [
            (second.as_slice(), Some(b"firstlast".as_slice())),
            (b"XY".as_slice(), Some(b"first".as_slice())),
            (b"X".as_slice(), None),
        ];
        for (tail, expected) in cases {
            let data = [first.as_slice(), tail].concat();
            let packs = data
                .chunks(first.len() + 1)
                .enumerate()
                .map(|(index, bytes)| {
                    let part = if index == 0 {
                        FilePart::Begin
                    } else {
                        FilePart::Middle
                    };
                    (bytes.to_vec(), part, CompressionType::Gzip)
                })
                .chain(std::iter::once((
                    Vec::new(),
                    FilePart::End,
                    CompressionType::Gzip,
                )))
                .collect::<Vec<_>>();
            let mut src = cfastq_reader_data_src::default();
            cfastq_reader_data_src_set_queue(&mut src, packs);
            let mut output = [0; 16];
            let mut last = false;
            let result = cfastq_reader_data_src_read(&mut src, &mut output, 16, &mut last);
            if let Some(expected) = expected {
                assert_eq!(&output[..result.unwrap() as usize], expected);
                assert!(last);
            } else {
                assert_eq!(result.unwrap_err(), "Some error while reading gzip file");
            }
        }
    }

    #[test]
    fn fastq_reader_data_src_gzip_ignores_trailing_garbage() {
        let mut member = Vec::new();
        {
            let mut enc = flate2::write::GzEncoder::new(&mut member, flate2::Compression::fast());
            enc.write_all(b"xy").unwrap();
            enc.finish().unwrap();
        }
        member.extend_from_slice(b"not another gzip member");
        let packs = vec![
            (member, FilePart::Begin, CompressionType::Gzip),
            (
                b"more ignored bytes".to_vec(),
                FilePart::Middle,
                CompressionType::Gzip,
            ),
            (Vec::new(), FilePart::End, CompressionType::Gzip),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 8];
        let mut last = false;
        let mut first = false;
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap(),
            2
        );
        assert!(first);
        assert!(last);
        assert_eq!(&out[..2], b"xy");
        assert!(!cfastq_reader_data_src_finished(&src));
        assert_eq!(
            cfastq_reader_data_src_read(&mut src, &mut out, 8, &mut last).unwrap(),
            0
        );
        assert!(cfastq_reader_data_src_finished(&src));
    }

    #[test]
    fn fastq_reader_data_src_gzip_rejects_initial_garbage() {
        let packs = vec![
            (b"not gzip".to_vec(), FilePart::Begin, CompressionType::Gzip),
            (Vec::new(), FilePart::End, CompressionType::Gzip),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 8];
        let mut last = false;
        let mut first = false;
        let err =
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap_err();
        assert_eq!(err, "Some error while reading gzip file");
        assert!(first);
        assert!(!last);
    }

    #[test]
    fn fastq_reader_data_src_gzip_accepts_empty_member_with_trailing_garbage() {
        let mut member = Vec::new();
        {
            let enc = flate2::write::GzEncoder::new(&mut member, flate2::Compression::fast());
            enc.finish().unwrap();
        }
        member.extend_from_slice(b"garbage");
        let packs = vec![
            (member, FilePart::Begin, CompressionType::Gzip),
            (Vec::new(), FilePart::End, CompressionType::Gzip),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 8];
        let mut last = false;
        let mut first = false;
        assert_eq!(
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap(),
            0
        );
        assert!(first);
        assert!(last);
        assert!(!cfastq_reader_data_src_finished(&src));
    }

    #[test]
    fn fastq_reader_data_src_gzip_rejects_one_byte_tail_after_member() {
        let mut member = Vec::new();
        {
            let mut enc = flate2::write::GzEncoder::new(&mut member, flate2::Compression::fast());
            enc.write_all(b"x").unwrap();
            enc.finish().unwrap();
        }
        member.push(0x1f);
        let packs = vec![
            (member, FilePart::Begin, CompressionType::Gzip),
            (Vec::new(), FilePart::End, CompressionType::Gzip),
        ];
        let mut src = cfastq_reader_data_src::default();
        cfastq_reader_data_src_set_queue(&mut src, packs);

        let mut out = [0u8; 8];
        let mut last = false;
        let mut first = false;
        let err =
            cfastq_reader_data_src_read_a4fca284(&mut src, &mut out, 8, &mut last, &mut first)
                .unwrap_err();
        assert_eq!(err, "Some error while reading gzip file");
        assert!(first);
        assert!(!last);
    }

    #[test]
    fn fastq_reader_keeps_a_record_after_the_last_long_read_part() {
        let sequence = "A".repeat(74);
        let quality = "I".repeat(74);
        let cases = [
            (
                InputType::Fasta,
                format!(">long\n{sequence}\n"),
                ">next\nAACCGGTT\n",
                2,
            ),
            (
                InputType::Fastq,
                format!("@long\n{sequence}\n+\n{quality}\n"),
                "@next\nAACCGGTT\n+\nIIIIIIII\n",
                2,
            ),
            (
                InputType::Fastq,
                format!("@long\r\n{sequence}\r\n+\r\n{quality}\r\n"),
                "@next\r\nAACCGGTT\r\n+\r\nIIIIIIII\r\n",
                2,
            ),
            (
                InputType::Fastq,
                format!(
                    "@long\r\n{}\r\n+\r\n{}\r\n",
                    &sequence[..40],
                    &quality[..40]
                ),
                "@next\r\nAACCGGTT\r\n+\r\nIIIIIIII\r\n",
                1,
            ),
        ];
        for (file_type, prefix, final_record, long_parts) in cases {
            let data = prefix + final_record;
            let packs = data
                .as_bytes()
                .chunks(11)
                .enumerate()
                .map(|(index, bytes)| {
                    let part = if index == 0 {
                        FilePart::Begin
                    } else {
                        FilePart::Middle
                    };
                    (bytes.to_vec(), part, CompressionType::Plain)
                })
                .chain(std::iter::once((
                    Vec::new(),
                    FilePart::End,
                    CompressionType::Plain,
                )))
                .collect::<Vec<_>>();
            let mut reader = cfastq_reader_cfastq_reader(file_type, 5, packs);
            reader.part_size = 64;
            for _ in 0..long_parts {
                let (_, read_type) = cfastq_reader_get_part_new(&mut reader).unwrap().unwrap();
                assert_eq!(read_type, ReadType::LongRead);
            }
            let (last, read_type) = cfastq_reader_get_part_new(&mut reader).unwrap().unwrap();
            assert_eq!(read_type, ReadType::NormalRead);
            assert_eq!(last, final_record.as_bytes());
            while let Some((part, _)) = cfastq_reader_get_part_new(&mut reader).unwrap() {
                assert!(part.is_empty());
            }
        }
    }

    #[test]
    fn fastq_long_read_cleanup_rejects_truncation_at_the_file_boundary() {
        let incomplete = format!("@long\r\n{}\r\n+\r\n", "A".repeat(74));
        let final_record = b"@next\r\nAACCGGTT\r\n+\r\nIIIIIIII\r\n";
        let packs = vec![
            (
                incomplete.into_bytes(),
                FilePart::Begin,
                CompressionType::Plain,
            ),
            (Vec::new(), FilePart::End, CompressionType::Plain),
            (
                final_record.to_vec(),
                FilePart::Begin,
                CompressionType::Plain,
            ),
            (Vec::new(), FilePart::End, CompressionType::Plain),
        ];
        let mut reader = cfastq_reader_cfastq_reader(InputType::Fastq, 5, packs);
        reader.part_size = 64;
        let (_, read_type) = cfastq_reader_get_part_new(&mut reader).unwrap().unwrap();
        assert_eq!(read_type, ReadType::LongRead);
        assert_eq!(
            cfastq_reader_get_part_new(&mut reader).unwrap_err(),
            "Truncated FASTQ record",
        );
        let (part, read_type) = cfastq_reader_get_part_new(&mut reader).unwrap().unwrap();
        assert_eq!(
            (part.as_slice(), read_type),
            (final_record.as_slice(), ReadType::NormalRead)
        );
    }

    #[test]
    fn fastq_long_read_cleanup_accepts_a_full_final_part_without_line_ending() {
        let sequence = "A".repeat(116);
        let quality = "I".repeat(116);
        let data = format!("@long\r\n{sequence}\r\n+\r\n{quality}");
        let packs = vec![
            (data.into_bytes(), FilePart::Begin, CompressionType::Plain),
            (Vec::new(), FilePart::End, CompressionType::Plain),
        ];
        let mut reader = cfastq_reader_cfastq_reader(InputType::Fastq, 5, packs);
        reader.part_size = 64;
        let mut long_parts = 0;
        while let Some((part, read_type)) = cfastq_reader_get_part_new(&mut reader).unwrap() {
            if !part.is_empty() {
                assert_eq!(read_type, ReadType::LongRead);
                long_parts += 1;
            }
        }
        assert_eq!(long_parts, 3);
        assert_eq!(reader.missing_eol_at_eof, 1);
    }

    #[test]
    fn fastq_reader_plain_paths_fix_eol_and_dispatch_wrappers() {
        let mut reader = cfastq_reader_cfastq_reader(
            InputType::Fastq,
            5,
            vec![
                (
                    b"@r1\nACGT\n+\n!!!!\n".to_vec(),
                    FilePart::Begin,
                    CompressionType::Plain,
                ),
                (
                    b"@r2\nTGCA\n+\n####".to_vec(),
                    FilePart::Middle,
                    CompressionType::Plain,
                ),
                (Vec::new(), FilePart::End, CompressionType::Plain),
            ],
        );
        assert!(!cfastq_reader_set_part_size(&mut reader, (1 << 20) - 1));
        assert!(cfastq_reader_set_part_size(&mut reader, 1 << 20));
        let (part, read_type) = cfastq_reader_get_part_new(&mut reader).unwrap().unwrap();
        assert_eq!(read_type, ReadType::NormalRead);
        assert!(part.starts_with(b"@r1\nACGT\n+\n!!!!\n"));
        assert!(part.ends_with(b"\n"));
        assert_eq!(reader.missing_eol_at_eof, 1);
        reader.missing_eol_at_eof = u64::MAX;
        let mut missing_eol_part = b"ACGT".to_vec();
        let mut missing_eol_size = missing_eol_part.len() as u64;
        cfastq_reader_fix_eolif_needed(&mut reader, &mut missing_eol_part, &mut missing_eol_size);
        assert_eq!(reader.missing_eol_at_eof, 0);

        let mut pos = 0;
        assert!(cfastq_reader_skip_next_eol(b">h\r\nAC", &mut pos, 5));
        assert_eq!(pos, 4);
        let mut line_start = 0;
        let mut line_end = 0;
        let mut end_pos = 7;
        cfastq_reader_get_full_line_from_end(
            &mut line_start,
            &mut line_end,
            b"aa\nbbb\nc",
            &mut end_pos,
        );
        assert_eq!((line_start, line_end), (3, 7));

        let mut multiline = cfastq_reader_cfastq_reader(
            InputType::MultilineFasta,
            3,
            vec![
                (
                    b">chr1\nAC\nGT\n>chr2\nTT\n".to_vec(),
                    FilePart::Begin,
                    CompressionType::Plain,
                ),
                (Vec::new(), FilePart::End, CompressionType::Plain),
            ],
        );
        let first = cfastq_reader_get_part_from_multilne_fasta(&mut multiline)
            .unwrap()
            .unwrap();
        assert_eq!(first, b">chr1\nACGT");
        assert!(multiline.contains_next_chromosome);

        let mut wrapper = cwfastq_reader_cwfastq_reader(
            1 << 20,
            vec![
                (
                    b">a\nAAAA\n".to_vec(),
                    FilePart::Begin,
                    CompressionType::Plain,
                ),
                (Vec::new(), FilePart::End, CompressionType::Plain),
            ],
            InputType::Fasta,
            4,
        );
        cwfastq_reader_operator(&mut wrapper).unwrap();
        assert!(wrapper.completed);
        assert_eq!(wrapper.pushed_parts.len(), 2);
        assert_eq!(wrapper.pushed_parts[0].1, ReadType::NormalRead);
        assert!(wrapper.pushed_parts[1].0.is_empty());

        let mut stats = cwstats_fastq_reader_cwstats_fastq_reader(
            1 << 20,
            vec![
                (
                    b"@s\nAA\n+\n!!\n".to_vec(),
                    FilePart::Begin,
                    CompressionType::Plain,
                ),
                (Vec::new(), FilePart::End, CompressionType::Plain),
            ],
            InputType::Fastq,
            3,
        );
        cwstats_fastq_reader_operator(&mut stats).unwrap();
        assert!(stats.completed);
        assert_eq!(stats.pushed_parts.len(), 2);
        assert!(stats.pushed_parts[1].0.is_empty());
    }

    #[test]
    fn splitter_extracts_sequences_counts_stats_and_wrapper_totals() {
        let mut splitter = csplitter_csplitter(InputType::Fastq, true, 3, 2, false, 1024);
        let part = b"@r1\nACGT\n+\n!!!!\n@r2\nAAN\n+\n###\n";
        splitter.part = part.to_vec();
        splitter.part_size = part.len() as u64;
        let mut seq = Vec::new();
        assert!(csplitter_get_seq(
            &mut splitter,
            &mut seq,
            ReadType::NormalRead
        ));
        assert_eq!(seq, vec![0, 1, 2, 3]);
        assert_eq!(splitter.n_reads, 1);
        assert!(csplitter_get_seq(
            &mut splitter,
            &mut seq,
            ReadType::NormalRead
        ));
        assert_eq!(seq, vec![0, 0, -1]);

        let mut wrap_reads = csplitter_csplitter(InputType::Fastq, true, 3, 2, false, 1024);
        wrap_reads.part = b"@w\nACG\n+\n!!!\n".to_vec();
        wrap_reads.part_size = wrap_reads.part.len() as u64;
        wrap_reads.n_reads = u64::MAX;
        assert!(csplitter_get_seq(
            &mut wrap_reads,
            &mut seq,
            ReadType::NormalRead
        ));
        assert_eq!(wrap_reads.n_reads, 0);

        let mut hpc = vec![0, 0, 1, 1, 1, 2, 2, 3];
        csplitter_homopolymer_compress_seq(&mut hpc);
        assert_eq!(hpc, vec![0, 1, 2, 3]);

        let mut expected_signature = cmmer_cmmer(5);
        for symb in [0, 1, 2, 3, 0] {
            cmmer_insert(&mut expected_signature, symb);
        }
        let mut end_signature = expected_signature.clone();
        cmmer_insert(&mut end_signature, 1);
        if cmmer_operator_less_equal(&end_signature, &expected_signature) {
            cmmer_set(&mut expected_signature, &end_signature);
        }
        let expected_signature = cmmer_get(&expected_signature) as usize;

        let mut stats_splitter = csplitter_csplitter(InputType::Fasta, true, 6, 5, false, 1024);
        let mut stats = vec![0; 1025];
        csplitter_calc_stats(
            &mut stats_splitter,
            b">a\nACGTAC\n",
            ReadType::NormalRead,
            &mut stats,
        );
        assert_eq!(stats[expected_signature], 1);
        assert_eq!(stats.iter().copied().sum::<u32>(), 1);

        let mut wrap_stats_splitter =
            csplitter_csplitter(InputType::Fasta, true, 6, 5, false, 1024);
        let mut wrap_stats = vec![0; 1025];
        wrap_stats[expected_signature] = u32::MAX;
        csplitter_calc_stats(
            &mut wrap_stats_splitter,
            b">a\nACGTAC\n",
            ReadType::NormalRead,
            &mut wrap_stats,
        );
        assert_eq!(wrap_stats[expected_signature], 0);

        let mut process_splitter = csplitter_csplitter(InputType::Fasta, true, 3, 2, false, 1024);
        csplitter_init_bins(&mut process_splitter, 2, 64);
        assert!(csplitter_process_reads(
            &mut process_splitter,
            b">a\nACGT\n",
            ReadType::NormalRead
        ));
        assert_eq!(process_splitter.total_kmers, 2);
        csplitter_complete(&mut process_splitter);
        assert!(process_splitter.completed);

        let mut wrap_process_splitter =
            csplitter_csplitter(InputType::Fasta, true, 3, 2, false, 1024);
        wrap_process_splitter.total_kmers = u64::MAX - 1;
        assert!(csplitter_process_reads(
            &mut wrap_process_splitter,
            b">a\nACGT\n",
            ReadType::NormalRead
        ));
        assert_eq!(wrap_process_splitter.total_kmers, 0);

        let mut wrap_small_splitter =
            csplitter_csplitter(InputType::Fasta, true, 3, 2, false, 1024);
        wrap_small_splitter.total_kmers = u64::MAX - 1;
        let mut small_k_buf = csmall_kbuf::default();
        assert!(csplitter_process_reads_small_k(
            &mut wrap_small_splitter,
            b">a\nACGT\n",
            ReadType::NormalRead,
            &mut small_k_buf
        ));
        assert_eq!(wrap_small_splitter.total_kmers, 0);
        assert_eq!(small_k_buf.buf[6], 2);

        let mut wrapper = cwsplitter_cwsplitter(
            vec![(b"@x\nACGT\n+\n!!!!\n".to_vec(), ReadType::NormalRead)],
            csplitter_csplitter(InputType::Fastq, true, 3, 2, false, 1024),
        );
        cwsplitter_operator(&mut wrapper);
        assert!(wrapper.completed);
        assert!(wrapper.parts.is_empty());
        assert_eq!(cwsplitter_get_total(&wrapper), 1);

        let mut stats_wrapper = cwstats_splitter_cwstats_splitter(
            vec![(b">s\nACGTAC\n".to_vec(), ReadType::NormalRead)],
            csplitter_csplitter(InputType::Fasta, true, 6, 5, false, 1024),
        );
        cwstats_splitter_operator(&mut stats_wrapper);
        assert!(stats_wrapper.parts.is_empty());
        assert_eq!(
            cwstats_splitter_get_stats(&stats_wrapper)[expected_signature],
            1
        );

        let mut small = cwsmall_ksplitter_counter_type_cwsmall_ksplitter(
            vec![(b">s\nACGT\n".to_vec(), ReadType::NormalRead)],
            csplitter_csplitter(InputType::Fasta, true, 3, 2, false, 1024),
        );
        cwsmall_ksplitter_counter_type_operator(&mut small);
        assert!(small.parts.is_empty());
        assert_eq!(cwsmall_ksplitter_counter_type_get_total(&small), (1, 2));
        assert_eq!(small.small_k_buf.buf[6], 2);

        let mut estimate = cwestimate_only_splitter_cwestimate_only_splitter(
            vec![(b">s\nACGT\n".to_vec(), ReadType::NormalRead)],
            csplitter_csplitter(InputType::Fasta, true, 3, 2, false, 1024),
        );
        cwestimate_only_splitter_operator(&mut estimate);
        assert!(estimate.parts.is_empty());
        assert_eq!(cwestimate_only_splitter_get_total(&estimate), 1);
        assert_eq!(estimate.spl.estimated_reads.len(), 1);

        let mut estimate_with_hash = csplitter_csplitter(InputType::Fastq, true, 3, 2, false, 1024);
        estimate_with_hash.nt_hash_estimator = Some(
            crate::nthash::cnt_hash_estimator_cnt_hash_estimator(3, 2, 5),
        );
        assert!(csplitter_process_reads_only_estimate(
            &mut estimate_with_hash,
            b"@x\nACGTA\n+\n!!!!!\n",
            ReadType::NormalRead
        ));
        let mut expected_estimator = crate::nthash::cnt_hash_estimator_cnt_hash_estimator(3, 2, 5);
        crate::nthash::cnt_hash_estimator_process(&mut expected_estimator, &[0, 1, 2, 3, 0], 5);
        assert_eq!(
            estimate_with_hash.nt_hash_estimator.unwrap().counters,
            expected_estimator.counters
        );

        let mut process_with_hash = csplitter_csplitter(InputType::Fastq, true, 3, 2, false, 1024);
        process_with_hash.nt_hash_estimator = Some(
            crate::nthash::cnt_hash_estimator_cnt_hash_estimator(3, 2, 5),
        );
        assert!(csplitter_process_reads(
            &mut process_with_hash,
            b"@x\nACGTA\n+\n!!!!!\n",
            ReadType::NormalRead
        ));
        let mut expected_process_estimator =
            crate::nthash::cnt_hash_estimator_cnt_hash_estimator(3, 2, 5);
        crate::nthash::cnt_hash_estimator_process(
            &mut expected_process_estimator,
            &[0, 1, 2, 3, 0],
            5,
        );
        assert_eq!(
            process_with_hash.nt_hash_estimator.unwrap().counters,
            expected_process_estimator.counters
        );
    }

    #[test]
    fn critical_error_exception_thread_and_tmp_owner_follow_header_contracts() {
        let mut handler = ccritical_error_handler_inst();
        let mut cv = cthrowing_on_cancel_condition_variable_cthrowing_on_cancel_condition_variable(
            &mut handler,
        );
        assert!(cv.registered);
        assert_eq!(handler.observed_condition_variables.len(), 1);
        assert_eq!(
            cthrowing_on_cancel_condition_variable_wait(&cv, true).unwrap(),
            true
        );
        cthrowing_on_cancel_condition_variable_notify_one(&mut cv);
        assert_eq!(cv.notify_one_count, 1);
        cv.notify_one_count = u64::MAX;
        cthrowing_on_cancel_condition_variable_notify_one(&mut cv);
        assert_eq!(cv.notify_one_count, 0);
        cthrowing_on_cancel_condition_variable_cancel_all_threads(&mut cv);
        assert!(cthrowing_on_cancel_condition_variable_wait(&cv, true).is_err());
        assert_eq!(cv.notify_all_count, 1);
        cv.notify_all_count = u64::MAX;
        cthrowing_on_cancel_condition_variable_notify_all(&mut cv);
        assert_eq!(cv.notify_all_count, 0);
        assert_eq!(
            ccritical_error_handler_handle_critical_error(&mut handler, "fatal").unwrap_err(),
            "fatal"
        );
        assert!(handler.observed_condition_variables.is_empty());
        assert_eq!(handler.handled_errors, vec!["fatal".to_string()]);
        cthrowing_on_cancel_condition_variable_destructor_cthrowing_on_cancel_condition_variable(
            &mut cv,
            &mut handler,
        );
        assert!(!cv.registered);

        let mut collector = cthread_exception_collector_inst();
        let mut ok_thread =
            cexception_aware_thread_cexception_aware_thread_f5d4a8a1(Ok(()), &mut collector);
        assert!(ok_thread.details.as_ref().unwrap().fun_finished);
        cexception_aware_thread_join(&mut ok_thread);
        assert!(ok_thread.joined);
        let cancel_thread = cexception_aware_thread_cexception_aware_thread_f5d4a8a1(
            Err("CThreadCancellationException".to_string()),
            &mut collector,
        );
        assert!(cancel_thread.details.as_ref().unwrap().canceled);
        let mut failing_thread = cexception_aware_thread_cexception_aware_thread_f5d4a8a1(
            Err("worker failed".to_string()),
            &mut collector,
        );
        assert_eq!(
            cthread_exception_collector_rethrow_if_any_exception(&mut collector).unwrap_err(),
            "worker failed"
        );
        assert!(collector.collected_exceptions.is_empty());
        cexception_aware_thread_destructor_cexception_aware_thread(&mut failing_thread);
        assert!(failing_thread.joined);

        let mut owner = ctmp_files_owner_ctmp_files_owner(2, true);
        assert_eq!(owner.files.len(), 2);
        ctmp_files_owner_create_instances(&mut owner);
        {
            let file = ctmp_files_owner_get(&mut owner, 1).unwrap();
            cmem_disk_file_open(file, "ignored").unwrap();
            assert_eq!(cmem_disk_file_write(file, b"abc", 1, 3), 3);
            cmem_disk_file_rewind(file).unwrap();
            let mut buf = [0u8; 3];
            assert_eq!(cmem_disk_file_read(file, &mut buf, 1, 3), 3);
            assert_eq!(&buf, b"abc");
        }
        assert!(ctmp_files_owner_get(&mut owner, 2).is_none());
        ctmp_files_owner_release(&mut owner);
        assert!(owner.files.is_empty());
    }

    #[test]
    fn intr_copy_wrappers_copy_expected_word_counts_and_error_on_base_template() {
        let src: Vec<u8> = (0..64).collect();
        let mut dest = vec![0u8; 64];
        intr_copy64fun(&mut dest, &src, 3);
        assert_eq!(&dest[..24], &src[..24]);
        assert!(dest[24..].iter().all(|b| *b == 0));

        dest.fill(0);
        intr_copy64_copy::<4>(&mut dest, &src);
        assert_eq!(&dest[..32], &src[..32]);
        assert!(dest[32..].iter().all(|b| *b == 0));

        dest.fill(0);
        intr_copy128_b17ce980_copy::<2>(&mut dest, &src);
        assert_eq!(&dest[..32], &src[..32]);

        dest.fill(0);
        intr_copy128_aa8bc777_copy::<3>(&mut dest, &src);
        assert_eq!(&dest[..48], &src[..48]);

        let mut handler = ccritical_error_handler_inst();
        assert_eq!(
            intr_copy128_copy::<1, 99>(&mut dest, &src, &mut handler).unwrap_err(),
            "IntrCopy error"
        );
        assert_eq!(handler.handled_errors, vec!["IntrCopy error".to_string()]);
    }

    #[test]
    fn range_queue_rev_byte_and_small_k_buf_match_header_algorithms() {
        let mut queue = crange_queue_crange_queue(4, 100);
        assert_eq!(
            queue.range_queue,
            vec![(39, 100, 0), (16, 39, 1), (3, 16, 2), (0, 3, 3)]
        );
        let mut seen = Vec::new();
        loop {
            let mut n1 = 0;
            let mut n2 = 0;
            let mut part_id = 0;
            if !crange_queue_get(&mut queue, &mut n1, &mut n2, &mut part_id) {
                break;
            }
            seen.push((n1, n2, part_id));
        }
        assert_eq!(seen, queue.range_queue);
        assert!(queue.done);
        crange_queue_reset_indices(&mut queue);
        assert!(!queue.done);
        let mut n1 = 0;
        let mut n2 = 0;
        let mut part_id = 0;
        assert!(crange_queue_get(&mut queue, &mut n1, &mut n2, &mut part_id));
        assert_eq!((n1, n2, part_id), (39, 100, 0));

        let empty = crange_queue_crange_queue(0, 10);
        assert!(empty.done);
        assert!(empty.range_queue.is_empty());

        let mut rev = crev_byte::default();
        let init = si_si(&mut rev);
        assert!(init.initialized);
        assert_eq!(rev.lut[0], 0xff);
        assert_eq!(rev.lut[0b0001_1011], 0b0001_1011);
        assert_eq!(rev.lut[0b1110_0100], 0b1110_0100);

        let small = csmall_kbuf {
            buf: vec![0, 0x12_34_56, 0xff],
        };
        let mut out = [0u8; 8];
        let mut pos = 1;
        csmall_kbuf_store(&small, 1, &mut out, &mut pos, 3);
        assert_eq!(pos, 4);
        assert_eq!(&out[..5], &[0, 0x56, 0x34, 0x12, 0]);
        csmall_kbuf_store(&small, 2, &mut out, &mut pos, 2);
        assert_eq!(&out[..6], &[0, 0x56, 0x34, 0x12, 0xff, 0x00]);
    }

    #[test]
    fn signature_mapper_constructor_kmc_map_and_stats_init_follow_source_ordering() {
        let comp = comp_comp(&[1, 9, 3]);
        assert!(comp_operator_call(&comp, 1, 2));
        assert!(!comp_operator_call(&comp, 0, 2));

        let mut mapper = csignature_mapper_csignature_mapper(2, 3);
        assert_eq!(mapper.map_size, 17);
        assert_eq!(mapper.special_signature, 16);
        let mut raw = vec![0; mapper.map_size as usize];
        raw[0] = 2;
        raw[1] = 1;
        raw[2] = 1;
        raw[16] = 1;
        csignature_mapper_init_kmc(&mut mapper, &raw).unwrap();
        assert_eq!(csignature_mapper_get_bin_id(&mapper, 1), 1);
        assert_eq!(csignature_mapper_get_bin_id(&mapper, 2), 1);
        assert_eq!(csignature_mapper_get_bin_id(&mapper, 0), 1);
        assert_eq!(csignature_mapper_get_max_bin_no(&mapper), 2);

        let mut mapper = csignature_mapper_csignature_mapper(3, 4);
        let mut stats = vec![1u32; mapper.map_size as usize];
        stats[1] = 500;
        stats[2] = 400;
        stats[5] = 300;
        csignature_mapper_init(&mut mapper, &stats);
        assert!(csignature_mapper_get_bin_id(&mapper, 1) >= 0);
        assert!(csignature_mapper_get_bin_id(&mapper, 2) >= 0);
        assert_eq!(
            csignature_mapper_get_bin_id(&mapper, mapper.special_signature),
            csignature_mapper_get_max_bin_no(&mapper)
        );
        csignature_mapper_destructor_csignature_mapper(&mut mapper);
        assert!(mapper.signature_map.is_empty());
        assert_eq!(mapper.map_size, 0);
    }

    #[test]
    fn signature_mapper_constructor_wraps_shift_like_uint32() {
        let mapper = csignature_mapper_csignature_mapper(16, 7);
        assert_eq!(mapper.signature_len, 16);
        assert_eq!(mapper.special_signature, 1);
        assert_eq!(mapper.map_size, 2);
        assert_eq!(mapper.signature_map, [-1, -1]);

        let mapper = csignature_mapper_csignature_mapper(32, 7);
        assert_eq!(mapper.special_signature, 1);
        assert_eq!(mapper.map_size, 2);
    }

    #[test]
    fn core_queue_primitives_preserve_fifo_completion_and_move_contracts() {
        let mut binary = cbinary_pack_queue::default();
        assert!(cbinary_pack_queue_push(
            &mut binary,
            b"abc".to_vec(),
            FilePart::Begin,
            CompressionType::Plain
        ));
        assert_eq!(
            cbinary_pack_queue_peek_next_pack(&binary),
            Some((b"abc".to_vec(), 3, true))
        );
        assert!(!cbinary_pack_queue_is_next_last(&binary));
        assert_eq!(
            cbinary_pack_queue_pop(&mut binary),
            Some((b"abc".to_vec(), 3, FilePart::Begin, CompressionType::Plain))
        );
        cbinary_pack_queue_mark_completed(&mut binary);
        assert!(cbinary_pack_queue_pop(&mut binary).is_none());
        cbinary_pack_queue_ignore_rest(&mut binary);
        assert!(!cbinary_pack_queue_push(
            &mut binary,
            b"x".to_vec(),
            FilePart::End,
            CompressionType::Gzip
        ));

        let mut missing = cmissing_eol_at_eof_counter_cmissing_eol_at_eof_counter();
        cmissing_eol_at_eof_counter_register_missing_eol(&mut missing);
        cmissing_eol_at_eof_counter_register_missing_eol(&mut missing);
        assert_eq!(cmissing_eol_at_eof_counter_get(&missing), 2);
        missing.n_missing = u32::MAX;
        cmissing_eol_at_eof_counter_register_missing_eol(&mut missing);
        assert_eq!(cmissing_eol_at_eof_counter_get(&missing), 0);
        cmissing_eol_at_eof_counter_reset(&mut missing);
        assert_eq!(cmissing_eol_at_eof_counter_get(&missing), 0);

        let names = vec!["a.fq".to_string(), "b.fq".to_string()];
        let mut input = cinput_files_queue_cinput_files_queue(&names);
        assert_eq!(cinput_files_queue_get_copy(&input).len(), 2);
        assert_eq!(cinput_files_queue_pop(&mut input), Some("a.fq".to_string()));
        assert!(!cinput_files_queue_completed(&input));
        assert_eq!(cinput_files_queue_pop(&mut input), Some("b.fq".to_string()));
        assert!(cinput_files_queue_empty(&input));
        cinput_files_queue_mark_completed(&mut input);
        assert!(cinput_files_queue_completed(&input));

        let mut parts = cpart_queue_cpart_queue(2);
        cpart_queue_push(&mut parts, b"read".to_vec(), ReadType::NormalRead);
        assert_eq!(
            cpart_queue_pop(&mut parts),
            Some((b"read".to_vec(), 4, ReadType::NormalRead))
        );
        cpart_queue_mark_completed(&mut parts);
        assert!(!cpart_queue_completed(&parts));
        cpart_queue_mark_completed(&mut parts);
        assert!(cpart_queue_completed(&parts));

        let mut stats = cstats_part_queue_cstats_part_queue(1, 5);
        assert!(cstats_part_queue_push(
            &mut stats,
            b"abc".to_vec(),
            ReadType::NormalRead
        ));
        assert_eq!(stats.bytes_to_read, 2);
        assert!(cstats_part_queue_push(
            &mut stats,
            b"def".to_vec(),
            ReadType::LongRead
        ));
        assert_eq!(stats.bytes_to_read, -1);
        assert!(!cstats_part_queue_push(
            &mut stats,
            b"z".to_vec(),
            ReadType::NormalRead
        ));
        assert_eq!(
            cstats_part_queue_pop(&mut stats),
            Some((b"abc".to_vec(), 3, ReadType::NormalRead))
        );
        cstats_part_queue_mark_completed(&mut stats);
        cstats_part_queue_pop(&mut stats);
        assert!(cstats_part_queue_completed(&stats));

        let mut bin_parts = cbin_part_queue_cbin_part_queue(1);
        cbin_part_queue_push(
            &mut bin_parts,
            7,
            b"bin".to_vec(),
            3,
            8,
            vec![(11, 2), (15, 4)],
        );
        assert_eq!(
            cbin_part_queue_pop(&mut bin_parts),
            Some((7, b"bin".to_vec(), 3, 8, vec![(11, 2), (15, 4)]))
        );
        cbin_part_queue_mark_completed(&mut bin_parts);
        assert!(cbin_part_queue_completed(&bin_parts));

        let mut expander = cexpander_pack_desc_cexpander_pack_desc(2);
        let mut ranges = vec![(10, 1), (20, 2)];
        cexpander_pack_desc_push(&mut expander, 1, &mut ranges);
        assert!(ranges.is_empty());
        assert_eq!(
            cexpander_pack_desc_pop(&mut expander, 1),
            vec![(10, 1), (20, 2)]
        );
        assert!(cexpander_pack_desc_pop(&mut expander, 1).is_empty());
    }

    #[test]
    fn bin_desc_tracks_stats_iteration_and_required_memory_ordering() {
        let mut desc = cbin_desc_cbin_desc(9, 4);
        assert!(!cbin_desc_empty(&desc));
        cbin_desc_insert(&mut desc, 1, true, "bin1".to_string());
        cbin_desc_update(&mut desc, 1, 123, 10, 12, 7);
        cbin_desc_update(&mut desc, 2, 2048, 40, 45, 20);
        assert_eq!(cbin_desc_get_n_rec_sum(&desc), 50);
        assert_eq!(
            cbin_desc_read(&desc, 1),
            Some((true, "bin1".to_string(), 123, 10, 12))
        );
        assert_eq!(
            cbin_desc_read_3d240a97(&desc, 1),
            Some((true, "bin1".to_string(), 123, 10, 12, 7))
        );

        assert_eq!(cbin_desc_round_up_to_alignment(257), 512);
        assert_eq!(cbin_desc_get_req_size(2, 100, 200, 50, 8, 16), 408);
        assert_eq!(cbin_desc_get_req_size(3, 100, 200, 50, 8, 16), 408);
        assert_eq!(
            cbin_desc_get_req_size(2, -20, -10, -5, 0, 0),
            (-15i64) as u64
        );

        cbin_desc_update(&mut desc, 3, -5, 0, 0, 0);
        assert_eq!(
            cbin_desc_read(&desc, 3),
            Some((false, String::new(), (-5i64) as u64, 0, 0))
        );
        cbin_desc_update(&mut desc, 3, i64::MIN, u64::MAX, u64::MAX, u64::MAX);
        cbin_desc_update(&mut desc, 3, i64::MIN, 2, 3, 4);
        assert_eq!(
            cbin_desc_read_3d240a97(&desc, 3),
            Some((false, String::new(), (-5i64) as u64, 1, 2, 3))
        );

        let req = cbin_desc_get_sorted_req_sizes(&desc, 2, 16, 1, 255, 255, 1);
        assert_eq!(req.len(), 4);
        assert!(req.windows(2).all(|w| w[0].1 >= w[1].1));
        let sorted_order: Vec<_> = req.iter().map(|(bin, _)| *bin).collect();

        let mut wrapped_desc = cbin_desc_cbin_desc(2, 1);
        cbin_desc_update(&mut wrapped_desc, 0, 0, 1, 0, 0);
        let wrapped_req = cbin_desc_get_sorted_req_sizes(&wrapped_desc, 0, 16, 1, 255, 255, 5);
        assert_eq!(wrapped_req, vec![(0, 2_147_492_096)]);
        let shifted_req = cbin_desc_get_sorted_req_sizes(&wrapped_desc, 32, 32, 1, 255, 255, 1);
        assert_eq!(shifted_req, vec![(0, 512)]);

        cbin_desc_init_sort(&mut desc, &req);
        cbin_desc_reset_reading(&mut desc);
        for expected in sorted_order {
            assert_eq!(cbin_desc_get_next_sort_bin(&mut desc), expected);
        }
        assert_eq!(cbin_desc_get_next_sort_bin(&mut desc), -1000);

        let first_sorted_bins = desc.sorted_bins.clone();
        cbin_desc_init_sort(&mut desc, &[(3, 1), (2, 1), (1, 1), (0, 1)]);
        assert_eq!(
            &desc.sorted_bins[..first_sorted_bins.len()],
            &first_sorted_bins
        );
        assert_eq!(desc.sorted_bins.len(), first_sorted_bins.len() + 4);

        cbin_desc_init_random(&mut desc);
        let mut random_bins = desc.random_bins.clone();
        random_bins.sort_unstable();
        assert_eq!(random_bins, vec![0, 1, 2, 3]);
        let first_random_bins = desc.random_bins.clone();
        cbin_desc_init_random(&mut desc);
        assert_eq!(
            &desc.random_bins[..first_random_bins.len()],
            &first_random_bins
        );
        assert_eq!(desc.random_bins.len(), first_random_bins.len() + 4);

        cbin_desc_reset_reading(&mut desc);
        assert_eq!(cbin_desc_get_next_bin(&mut desc), 0);
        assert_eq!(cbin_desc_get_next_bin(&mut desc), 1);
        assert_eq!(cbin_desc_get_next_bin(&mut desc), 2);
        assert_eq!(cbin_desc_get_next_bin(&mut desc), 3);
        assert_eq!(cbin_desc_get_next_bin(&mut desc), -1000);
        desc.bin_id = 99;
        assert_eq!(cbin_desc_get_next_bin(&mut desc), -1000);
    }

    #[test]
    fn bin_kmer_queues_and_memory_pools_preserve_core_contracts() {
        let mut bin_queue = cbin_queue_cbin_queue(1);
        cbin_queue_push(&mut bin_queue, 3, b"aaa".to_vec(), 3, 1);
        assert_eq!(cbin_queue_top_bin_id(&bin_queue), Some(3));
        let allowed = std::collections::BTreeSet::from([2]);
        assert_eq!(
            cbin_queue_pop(&mut bin_queue, &allowed),
            Some((3, None, false))
        );
        assert_eq!(cbin_queue_top_bin_id(&bin_queue), Some(3));
        let allowed = std::collections::BTreeSet::from([3]);
        assert_eq!(
            cbin_queue_pop(&mut bin_queue, &allowed),
            Some((3, Some((b"aaa".to_vec(), 3, 1)), true))
        );
        assert!(cbin_queue_empty(&bin_queue));
        cbin_queue_push(&mut bin_queue, 4, b"bbbb".to_vec(), 4, 2);
        assert_eq!(
            cbin_queue_pop_if_any(&mut bin_queue),
            Some((4, b"bbbb".to_vec(), 4, 2))
        );
        cbin_queue_mark_completed(&mut bin_queue);
        assert!(cbin_queue_completed(&bin_queue));

        let mut kmer_queue = ckmer_queue_ckmer_queue(8, 1);
        assert!(!ckmer_queue_empty(&kmer_queue));
        ckmer_queue_add_n_writers(&mut kmer_queue, 1);
        ckmer_queue_push(
            &mut kmer_queue,
            5,
            b"data".to_vec(),
            vec![(10, 2)],
            b"lut".to_vec(),
            3,
            11,
            1,
            2,
            14,
        );
        assert_eq!(
            ckmer_queue_pop(&mut kmer_queue),
            Some((
                5,
                b"data".to_vec(),
                vec![(10, 2)],
                b"lut".to_vec(),
                3,
                11,
                1,
                2,
                14,
            ))
        );
        ckmer_queue_mark_completed(&mut kmer_queue);
        assert!(!ckmer_queue_empty(&kmer_queue));
        ckmer_queue_mark_completed(&mut kmer_queue);
        assert!(ckmer_queue_empty(&kmer_queue));

        let mut pool = cmemory_pool_cmemory_pool(100, 24);
        assert_eq!(pool.n_parts_total, 4);
        assert_eq!(pool.part_size, 32);
        assert_eq!(pool.total_size, 128);
        let a = cmemory_pool_reserve(&mut pool).unwrap();
        let b = cmemory_pool_reserve_u32(&mut pool).unwrap();
        assert_eq!(pool.n_parts_free, 2);
        cmemory_pool_free(&mut pool, a);
        assert_eq!(pool.n_parts_free, 3);
        cmemory_pool_free_u32(&mut pool, b);
        assert_eq!(pool.n_parts_free, 4);
        cmemory_pool_free(&mut pool, a);
        cmemory_pool_free_u32(&mut pool, 99);
        assert_eq!(pool.n_parts_free, 6);
        assert_eq!(pool.stack.len(), 6);
        assert_eq!(cmemory_pool_reserve_char(&mut pool), Some(99));
        assert!(cmemory_pool_reserve_u64(&mut pool).is_some());
        assert!(cmemory_pool_reserve_f64(&mut pool).is_some());
        assert!(cmemory_pool_reserve_f32(&mut pool).is_some());
        assert!(cmemory_pool_reserve(&mut pool).is_some());
        assert!(cmemory_pool_reserve(&mut pool).is_some());
        assert!(cmemory_pool_reserve(&mut pool).is_none());
        cmemory_pool_forget(&mut pool);
        assert_eq!(pool.n_parts_free, pool.n_parts_total);
        cmemory_pool_release(&mut pool);
        assert_eq!(pool.total_size, 128);
        assert_eq!(pool.part_size, 32);
        assert_eq!(pool.n_parts_total, 4);
        assert_eq!(pool.n_parts_free, 4);
        assert!(pool.parts.is_empty());

        let mut bam_pool = cmemory_pool_with_bam_support_cmemory_pool_with_bam_support(128, 16);
        assert!(cmemory_pool_with_bam_support_bam_reserve_gunzip(&mut bam_pool, 0).is_some());
        assert!(cmemory_pool_with_bam_support_bam_reserve_gunzip(&mut bam_pool, 4).is_some());
        cmemory_pool_with_bam_support_bam_notify_id_finished(&mut bam_pool, 1);
        assert_eq!(bam_pool.bam_current_id, 0);
        cmemory_pool_with_bam_support_bam_notify_id_finished(&mut bam_pool, 0);
        assert_eq!(bam_pool.bam_current_id, 2);

        let mut bins = cmemory_bins_cmemory_bins(4096, 4, true, 2);
        assert_eq!(
            cmemory_bins_get_total_size(&bins),
            cmemory_bins_round_up_to_alignment(4096 - 4 * 64)
        );
        assert_eq!(bins.free_size, bins.total_size);
        assert_eq!(
            bins.map_reserved,
            std::collections::BTreeMap::from([(bins.total_size as u64, 0)])
        );
        cmemory_bins_parallel_memory_init(&mut bins);
        cmemory_bins_log(&bins, "ignored", 0);
        let total_before_release = cmemory_bins_get_total_size(&bins);
        let free_before_release = bins.free_size;
        cmemory_bins_release(&mut bins);
        assert_eq!(cmemory_bins_get_total_size(&bins), total_before_release);
        assert_eq!(bins.free_size, free_before_release);
        assert!(bins.map_reserved.is_empty());

        cmemory_bins_prepare(&mut bins, -1024, 1);
        assert_eq!(cmemory_bins_get_total_size(&bins), -768);
        assert_eq!(bins.free_size, -768);
        assert_eq!(
            bins.map_reserved,
            std::collections::BTreeMap::from([((-768i64) as u64, 0)])
        );
    }

    #[test]
    fn large_bin_queues_preserve_fifo_completion_and_grouping_state() {
        let mut too_large = ctoo_large_bins_queue_ctoo_large_bins_queue();
        assert!(ctoo_large_bins_queue_empty(&too_large));
        ctoo_large_bins_queue_insert(&mut too_large, 17);
        ctoo_large_bins_queue_insert(&mut too_large, 9);
        assert_eq!(ctoo_large_bins_queue_get_next(&mut too_large), Some(17));
        assert_eq!(ctoo_large_bins_queue_get_next(&mut too_large), Some(9));
        assert_eq!(ctoo_large_bins_queue_get_next(&mut too_large), None);
        ctoo_large_bins_queue_destructor_ctoo_large_bins_queue(&mut too_large);

        let mut part_queue = cbig_bin_part_queue::default();
        assert_eq!(cbig_bin_part_queue_pop(&mut part_queue), None);
        cbig_bin_part_queue_push(&mut part_queue, 2, b"part".to_vec(), 4);
        assert_eq!(
            cbig_bin_part_queue_pop(&mut part_queue),
            Some((2, b"part".to_vec(), 4))
        );
        cbig_bin_part_queue_mark_completed(&mut part_queue);
        assert_eq!(cbig_bin_part_queue_pop(&mut part_queue), None);

        let mut kxmers_queue = cbig_bin_kxmers_queue_cbig_bin_kxmers_queue(2);
        cbig_bin_kxmers_queue_push(&mut kxmers_queue, 3, b"kx1".to_vec(), 3);
        cbig_bin_kxmers_queue_push(&mut kxmers_queue, 3, b"kx2".to_vec(), 3);
        assert_eq!(kxmers_queue.current_id, 3);
        assert_eq!(
            cbig_bin_kxmers_queue_pop(&mut kxmers_queue),
            Some((3, b"kx1".to_vec(), 3))
        );
        cbig_bin_kxmers_queue_mark_completed(&mut kxmers_queue);
        assert_eq!(kxmers_queue.n_writers, 1);
        assert_eq!(
            cbig_bin_kxmers_queue_pop(&mut kxmers_queue),
            Some((3, b"kx2".to_vec(), 3))
        );
        cbig_bin_kxmers_queue_mark_completed(&mut kxmers_queue);
        assert_eq!(cbig_bin_kxmers_queue_pop(&mut kxmers_queue), None);
        cbig_bin_kxmers_queue_mark_completed(&mut kxmers_queue);
        assert_eq!(kxmers_queue.n_writers, u32::MAX);
        kxmers_queue.n_waiters = u32::MAX;
        cbig_bin_kxmers_queue_push(&mut kxmers_queue, 5, b"wrap".to_vec(), 4);
        assert_eq!(kxmers_queue.n_waiters, u32::MAX);
        cbig_bin_kxmers_queue_destructor_cbig_bin_kxmers_queue(&mut kxmers_queue);

        let mut sorted_queue = cbig_bin_sorted_part_queue_cbig_bin_sorted_part_queue(1);
        cbig_bin_sorted_part_queue_push(
            &mut sorted_queue,
            4,
            5,
            b"suff".to_vec(),
            4,
            vec![1, 2, 3],
            3,
            true,
        );
        assert_eq!(
            cbig_bin_sorted_part_queue_pop(&mut sorted_queue),
            Some((4, 5, b"suff".to_vec(), 4, vec![1, 2, 3], 3, true))
        );
        cbig_bin_sorted_part_queue_mark_completed(&mut sorted_queue);
        assert_eq!(cbig_bin_sorted_part_queue_pop(&mut sorted_queue), None);
        cbig_bin_sorted_part_queue_mark_completed(&mut sorted_queue);
        assert_eq!(sorted_queue.n_writers, u32::MAX);

        let mut kmer_queue = cbig_bin_kmer_part_queue_cbig_bin_kmer_part_queue(1);
        cbig_bin_kmer_part_queue_push(
            &mut kmer_queue,
            7,
            b"s1".to_vec(),
            2,
            b"l1".to_vec(),
            2,
            10,
            1,
            2,
            13,
            false,
        );
        assert_eq!(kmer_queue.curr_id, 7);
        assert!(!kmer_queue.allow_next);
        cbig_bin_kmer_part_queue_push(
            &mut kmer_queue,
            8,
            b"blocked".to_vec(),
            7,
            b"lb".to_vec(),
            2,
            30,
            5,
            6,
            41,
            true,
        );
        assert_eq!(kmer_queue.l.len(), 1);
        assert_eq!(kmer_queue.pending.len(), 1);
        cbig_bin_kmer_part_queue_push(
            &mut kmer_queue,
            7,
            b"s2".to_vec(),
            2,
            b"l2".to_vec(),
            2,
            20,
            3,
            4,
            27,
            true,
        );
        assert!(kmer_queue.allow_next);
        assert_eq!(kmer_queue.pending.len(), 0);
        assert_eq!(kmer_queue.l.len(), 3);
        assert_eq!(
            cbig_bin_kmer_part_queue_pop(&mut kmer_queue),
            Some((7, b"s1".to_vec(), 2, b"l1".to_vec(), 2, 10, 1, 2, 13, false,))
        );
        assert_eq!(
            cbig_bin_kmer_part_queue_pop(&mut kmer_queue),
            Some((7, b"s2".to_vec(), 2, b"l2".to_vec(), 2, 20, 3, 4, 27, true,))
        );
        assert_eq!(
            cbig_bin_kmer_part_queue_pop(&mut kmer_queue),
            Some((
                8,
                b"blocked".to_vec(),
                7,
                b"lb".to_vec(),
                2,
                30,
                5,
                6,
                41,
                true,
            ))
        );
        cbig_bin_kmer_part_queue_mark_completed(&mut kmer_queue);
        assert_eq!(cbig_bin_kmer_part_queue_pop(&mut kmer_queue), None);
        cbig_bin_kmer_part_queue_mark_completed(&mut kmer_queue);
        assert_eq!(kmer_queue.n_writers, u32::MAX);
    }

    #[test]
    fn big_bin_desc_merges_and_iterates_bins_like_ordered_maps() {
        let mut desc = cbig_bin_desc_cbig_bin_desc();
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), None);

        cbig_bin_desc_push(&mut desc, 8, 2, 5, 100, None, "a.tmp".to_string(), 11);
        cbig_bin_desc_push(&mut desc, 4, 1, 7, 200, Some(10), "b.tmp".to_string(), 13);
        cbig_bin_desc_push(&mut desc, 8, 2, 0, 3, None, "ignored.tmp".to_string(), 17);
        cbig_bin_desc_push(&mut desc, 8, 2, 9, 4, Some(22), "c.tmp".to_string(), 19);
        cbig_bin_desc_push(&mut desc, 8, 1, 6, 50, None, "d.tmp".to_string(), 23);
        cbig_bin_desc_push(
            &mut desc,
            7,
            1,
            1,
            u64::MAX,
            None,
            "wrap.tmp".to_string(),
            u64::MAX,
        );
        cbig_bin_desc_push(&mut desc, 7, 1, 0, 2, None, "wrap.tmp".to_string(), 3);

        assert_eq!(cbig_bin_desc_get_n_sub_bins(&desc, 8), Some(2));
        assert_eq!(cbig_bin_desc_get_n_sub_bins(&desc, 99), None);
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), Some((4, 1)));
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), Some((7, 1)));
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), Some((8, 2)));
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), None);

        assert_eq!(
            cbig_bin_desc_next_sub_bin(&mut desc, 8),
            Some((1, 6, 50, None, "d.tmp".to_string(), 23))
        );
        assert_eq!(
            cbig_bin_desc_next_sub_bin(&mut desc, 8),
            Some((2, 9, 107, Some(22), "c.tmp".to_string(), 47))
        );
        assert_eq!(
            cbig_bin_desc_next_sub_bin(&mut desc, 7),
            Some((1, 1, 1, None, "wrap.tmp".to_string(), 2))
        );
        assert_eq!(cbig_bin_desc_next_sub_bin(&mut desc, 8), None);

        cbig_bin_desc_reset_reading(&mut desc);
        assert_eq!(cbig_bin_desc_next_bin(&mut desc), Some((4, 1)));
        assert_eq!(
            cbig_bin_desc_next_sub_bin(&mut desc, 8),
            Some((1, 6, 50, None, "d.tmp".to_string(), 23))
        );
    }

    #[test]
    fn completed_bins_collector_and_disk_logger_preserve_counters() {
        let mut collector = ccompleted_bins_collector_ccompleted_bins_collector(2);
        assert_eq!(ccompleted_bins_collector_pop(&mut collector), None);
        ccompleted_bins_collector_push(&mut collector, 12);
        ccompleted_bins_collector_push(&mut collector, 4);
        assert_eq!(ccompleted_bins_collector_pop(&mut collector), Some(12));
        ccompleted_bins_collector_mark_completed(&mut collector);
        assert_eq!(collector.n_writers, 1);
        assert_eq!(ccompleted_bins_collector_pop(&mut collector), Some(4));
        assert_eq!(ccompleted_bins_collector_pop(&mut collector), None);
        ccompleted_bins_collector_mark_completed(&mut collector);
        assert_eq!(ccompleted_bins_collector_pop(&mut collector), None);
        ccompleted_bins_collector_mark_completed(&mut collector);
        assert_eq!(collector.n_writers, u32::MAX);

        let mut logger = cdisk_logger_cdisk_logger();
        assert_eq!(cdisk_logger_get_current(&logger), 0);
        assert_eq!(cdisk_logger_get_max(&logger), 0);
        cdisk_logger_log_write(&mut logger, 40);
        cdisk_logger_log_write(&mut logger, 2);
        assert_eq!(cdisk_logger_get_current(&logger), 42);
        assert_eq!(cdisk_logger_get_max(&logger), 42);
        cdisk_logger_log_remove(&mut logger, 10);
        assert_eq!(cdisk_logger_get_current(&logger), 32);
        assert_eq!(cdisk_logger_get_max(&logger), 42);
        cdisk_logger_log_write(&mut logger, u64::MAX);
        assert_eq!(cdisk_logger_get_current(&logger), 31);
        assert_eq!(cdisk_logger_get_max(&logger), 42);
        cdisk_logger_log_remove(&mut logger, 32);
        assert_eq!(cdisk_logger_get_current(&logger), u64::MAX);
    }

    #[test]
    fn sorters_manager_assigns_threads_from_sorted_bin_memory_thresholds() {
        let mut queue = cbin_queue_cbin_queue(1);
        let sorted_bins = vec![(0, 800), (1, 300), (2, 100)];
        let mut manager = csorters_manager_csorters_manager(3, 4, &queue, 1000, &sorted_bins);
        assert_eq!(manager.n_sorters, vec![1, 2, 4]);
        assert_eq!(manager.free_threads, 4);

        cbin_queue_push(&mut queue, 0, b"large".to_vec(), 5, 11);
        cbin_queue_push(&mut queue, 1, b"medium".to_vec(), 6, 13);
        cbin_queue_push(&mut queue, 2, b"small".to_vec(), 5, 17);

        assert_eq!(
            csorters_manager_get_next(&mut manager, &mut queue),
            Some((0, b"large".to_vec(), 5, 11, 4))
        );
        assert_eq!(manager.free_threads, 0);
        assert_eq!(csorters_manager_get_next(&mut manager, &mut queue), None);
        assert_eq!(cbin_queue_top_bin_id(&queue), Some(1));

        csorters_manager_return_threads(&mut manager, 4, 0);
        assert_eq!(manager.free_threads, 4);
        assert_eq!(
            csorters_manager_get_next(&mut manager, &mut queue),
            Some((1, b"medium".to_vec(), 6, 13, 2))
        );
        assert_eq!(manager.free_threads, 2);
        assert_eq!(
            csorters_manager_get_next(&mut manager, &mut queue),
            Some((2, b"small".to_vec(), 5, 17, 1))
        );
        assert_eq!(manager.free_threads, 1);
        csorters_manager_return_threads(&mut manager, 2, 1);
        csorters_manager_return_threads(&mut manager, 1, 2);
        assert_eq!(manager.free_threads, 4);
        csorters_manager_notify_bqpush(&mut manager);
        csorters_manager_notify_queue_completed(&mut manager);
        cbin_queue_mark_completed(&mut queue);
        assert_eq!(csorters_manager_get_next(&mut manager, &mut queue), None);
    }

    #[test]
    fn bam_task_manager_orders_gunzipped_parts_and_dispatches_tasks() {
        let mut gz = gunzipped_queue::default();
        assert_eq!(
            gunzipped_queue_get_next_part_state(&mut gz),
            (gunzipped_queue_next_pack_state::NotYetPresent, None)
        );
        gunzipped_queue_push(&mut gz, b"id1".to_vec(), 3, 1, 7);
        assert_eq!(
            gunzipped_queue_get_next_part_state(&mut gz),
            (gunzipped_queue_next_pack_state::NotYetPresent, None)
        );
        gunzipped_queue_push(&mut gz, b"id0".to_vec(), 3, 0, 7);
        assert_eq!(
            gunzipped_queue_get_next_part_state(&mut gz),
            (
                gunzipped_queue_next_pack_state::Success,
                Some((b"id0".to_vec(), 3, 0, 7))
            )
        );
        gunzipped_queue_notify_id_finished(&mut gz, 0);
        assert_eq!(
            gunzipped_queue_get_next_part_state(&mut gz),
            (
                gunzipped_queue_next_pack_state::Success,
                Some((b"id1".to_vec(), 3, 1, 7))
            )
        );
        gunzipped_queue_notify_id_finished(&mut gz, 1);
        gunzipped_queue_set_last_id(&mut gz, 1);
        assert_eq!(
            gunzipped_queue_get_next_part_state(&mut gz),
            (gunzipped_queue_next_pack_state::NoMorePacks, None)
        );

        let mut manager = cbam_task_manager::default();
        assert_eq!(manager.splitter_prepare_state.current_file_no, u32::MAX);
        assert!(cbam_task_manager_push_binary_pack(
            &mut manager,
            b"bin".to_vec(),
            3,
            0,
            2
        ));
        assert_eq!(
            cbam_task_manager_pop_task(&mut manager),
            Some((
                cbam_task_manager_task_type::Gunzip,
                b"bin".to_vec(),
                3,
                0,
                2
            ))
        );
        assert!(cbam_task_manager_push_gunzipped_part(
            &mut manager,
            b"prep".to_vec(),
            4,
            0,
            2
        ));
        assert_eq!(
            cbam_task_manager_pop_task(&mut manager),
            Some((
                cbam_task_manager_task_type::PrepareForSplitter,
                b"prep".to_vec(),
                4,
                0,
                2
            ))
        );
        assert!(manager.splitters_preparer_is_working);
        cbam_task_manager_notify_splitter_prepare_task_done(&mut manager);
        assert!(!manager.splitters_preparer_is_working);
        cbam_task_manager_notify_id_finished(&mut manager, 0);
        cbam_task_manager_notify_binary_reader_completed(&mut manager, 0);
        assert_eq!(cbam_task_manager_pop_task(&mut manager), None);

        assert!(cbam_task_manager_push_binary_pack(
            &mut manager,
            b"drop-bin".to_vec(),
            8,
            1,
            2
        ));
        assert!(cbam_task_manager_push_gunzipped_part(
            &mut manager,
            b"drop-gz".to_vec(),
            7,
            1,
            2
        ));
        let mut fastq_pool = cmemory_pool_cmemory_pool(64, 16);
        let mut binary_pool = cmemory_pool_cmemory_pool(64, 16);
        cbam_task_manager_ignore_rest(&mut manager, &mut fastq_pool, &mut binary_pool);
        assert!(manager.ignore_rest);
        assert!(manager.bam_binary_part_queue.is_empty());
        assert!(manager.gunzipped_queue.m.is_empty());
        assert!(!cbam_task_manager_push_binary_pack(
            &mut manager,
            b"late".to_vec(),
            4,
            2,
            2
        ));
        assert_eq!(cbam_task_manager_pop_task(&mut manager), None);
    }

    #[test]
    fn radix_task_queues_pop_largest_task_and_track_in_progress() {
        let small =
            cradix_msdtasksk_desc_cradix_msdtasksk_desc(b"small".to_vec(), b"tmp".to_vec(), 2, 1);
        let large =
            cradix_msdtasksk_desc_cradix_msdtasksk_desc(b"large".to_vec(), b"tmp".to_vec(), 9, 2);
        assert!(cradix_msdtasksk_desc_operator_less(&small, &large));

        let mut queue = cradix_msdtasks_queue::default();
        assert_eq!(cradix_msdtasks_queue_pop(&mut queue), None);
        cradix_msdtasks_queue_push(&mut queue, b"small".to_vec(), b"a".to_vec(), 2, 1);
        cradix_msdtasks_queue_push(&mut queue, b"large".to_vec(), b"b".to_vec(), 9, 2);
        assert_eq!(queue.tasks_in_progress, 2);
        assert_eq!(
            cradix_msdtasks_queue_pop(&mut queue),
            Some((b"large".to_vec(), b"b".to_vec(), 9, 2))
        );
        cradix_msdtasks_queue_notify_task_finished(&mut queue);
        assert_eq!(queue.tasks_in_progress, 1);
        assert_eq!(
            cradix_msdtasks_queue_pop(&mut queue),
            Some((b"small".to_vec(), b"a".to_vec(), 2, 1))
        );
        cradix_msdtasks_queue_notify_task_finished(&mut queue);
        assert_eq!(cradix_msdtasks_queue_pop(&mut queue), None);
        cradix_msdtasks_queue_notify_task_finished(&mut queue);
        assert_eq!(queue.tasks_in_progress, u64::MAX);
        cradix_msdtasks_queue_push(&mut queue, b"wrap".to_vec(), b"z".to_vec(), 1, 0);
        assert_eq!(queue.tasks_in_progress, 0);

        let narrow = cradix_msdtasksk_desc_6ff38802_cradix_msdtasksk_desc(
            b"narrow".to_vec(),
            b"tmp".to_vec(),
            4,
            3,
            true,
        );
        let wide = cradix_msdtasksk_desc_6ff38802_cradix_msdtasksk_desc(
            b"wide".to_vec(),
            b"tmp".to_vec(),
            7,
            4,
            false,
        );
        assert!(cradix_msdtasksk_desc_6ff38802_operator_less(&narrow, &wide));
        let mut queue2 = cradix_msdtasks_queue_e4664fbb::default();
        cradix_msdtasks_queue_e4664fbb_push(
            &mut queue2,
            b"narrow".to_vec(),
            b"n".to_vec(),
            4,
            3,
            true,
        );
        cradix_msdtasks_queue_e4664fbb_push(
            &mut queue2,
            b"wide".to_vec(),
            b"w".to_vec(),
            7,
            4,
            false,
        );
        assert_eq!(
            cradix_msdtasks_queue_e4664fbb_pop(&mut queue2),
            Some((b"wide".to_vec(), b"w".to_vec(), 7, 4, false))
        );
        cradix_msdtasks_queue_e4664fbb_notify_task_finished(&mut queue2);
        assert_eq!(queue2.tasks_in_progress, 1);
        assert_eq!(
            cradix_msdtasks_queue_e4664fbb_pop(&mut queue2),
            Some((b"narrow".to_vec(), b"n".to_vec(), 4, 3, true))
        );
        cradix_msdtasks_queue_e4664fbb_notify_task_finished(&mut queue2);
        cradix_msdtasks_queue_e4664fbb_notify_task_finished(&mut queue2);
        assert_eq!(queue2.tasks_in_progress, u64::MAX);
        cradix_msdtasks_queue_e4664fbb_push(
            &mut queue2,
            b"wrap".to_vec(),
            b"z".to_vec(),
            1,
            0,
            false,
        );
        assert_eq!(queue2.tasks_in_progress, 0);
    }

    #[test]
    fn ckmer_bit_operations_store_load_and_ordering_match_header_contracts() {
        let mut k = ckmer_ckmer(2);
        ckmer_set_2bits(&mut k, 3, 0);
        ckmer_set_2bits(&mut k, 2, 2);
        assert_eq!(ckmer_get_2bits(&k, 0), 3);
        assert_eq!(ckmer_get_2bits(&k, 2), 2);
        assert_eq!(ckmer_get_symbol(&k, 0), 'T');
        assert_eq!(ckmer_get_symbol(&k, 1), 'G');

        ckmer_set_byte(&mut k, 1, 0xab);
        assert_eq!(ckmer_get_byte(&k, 1), 0xab);
        let stored = ckmer_store(&k, 2);
        let mut loaded = ckmer_ckmer(2);
        ckmer_load(&mut loaded, &stored, 2);
        assert_eq!(ckmer_get_byte(&loaded, 1), ckmer_get_byte(&k, 1));
        assert_eq!(ckmer_get_byte(&loaded, 0), ckmer_get_byte(&k, 0));

        let mut mask = ckmer_ckmer(2);
        ckmer_set_n_1(&mut mask, 68);
        let mut from = ckmer_ckmer(2);
        ckmer_from_kxmer(&mut from, &k, 1, &mask);
        let mut copied = ckmer_ckmer(1);
        ckmer_set(&mut copied, &from);
        assert!(ckmer_operator_equal(&copied, &from));
        ckmer_mask(&mut copied, &mask);

        let suffix = ckmer_remove_suffix(&k, 4);
        assert_eq!(suffix, k.data[0] >> 4);
        let mut edge = ckmer_ckmer(3);
        edge.data[0] = 5;
        edge.data[1] = 7;
        edge.data[2] = 11;
        assert_eq!(ckmer_remove_suffix(&edge, 64), 18);
        assert_eq!(ckmer_remove_suffix(&edge, 128), 11);
        let mut shr_edge = edge.clone();
        ckmer_shr(&mut shr_edge, 32);
        assert_eq!(shr_edge.data, vec![12, 18, 11]);
        let mut shl_edge = edge.clone();
        ckmer_shl(&mut shl_edge, 32);
        assert_eq!(shl_edge.data, vec![5, 12, 18]);
        let mut bits_edge = ckmer_ckmer(3);
        ckmer_set_bits(&mut bits_edge, 64, 65, 9);
        assert_eq!(bits_edge.data, vec![0, 9, 9]);
        let mut from_edge = ckmer_ckmer(3);
        let mut edge_mask = ckmer_ckmer(3);
        ckmer_set_n_1(&mut edge_mask, 192);
        ckmer_from_kxmer(&mut from_edge, &edge, 32, &edge_mask);
        assert_eq!(from_edge.data, vec![12, 18, 11]);
        ckmer_set_n_01(&mut copied, 8);
        assert_eq!(copied.data[0] & 0xff, 0x55);
        ckmer_fill_t(&mut copied);
        assert_eq!(copied.data[0], !0u64);
        ckmer_clear(&mut copied);
        assert_eq!(copied.data[0], 0);
        ckmer_random_init(&mut copied, 1, 42);
        assert_eq!(copied.data[1], 42);

        let mut low = ckmer_ckmer(2);
        let mut high = ckmer_ckmer(2);
        ckmer_random_init(&mut low, 1, 1);
        ckmer_random_init(&mut high, 1, 2);
        assert!(ckmer_operator_less(&low, &high));
        let x = ckmer_to_kxmer(&low, 3);
        assert_eq!(x.data[0], low.data[0]);
        assert_eq!(x.data[2], 0);
    }

    #[test]
    fn small_sort_and_radix_sort_shells_order_ckmers() {
        let mut values = vec![ckmer_ckmer(1), ckmer_ckmer(1), ckmer_ckmer(1)];
        values[0].data[0] = 7;
        values[1].data[0] = 2;
        values[2].data[0] = 5;

        let mut sorter = csmall_sort_csmall_sort();
        csmall_sort_adjust(&mut sorter, 256);
        csmall_sort_sort(&sorter, &mut values);
        assert_eq!(
            values.iter().map(|k| k.data[0]).collect::<Vec<_>>(),
            vec![2, 5, 7]
        );

        values[0].data[0] = 9;
        values[1].data[0] = 1;
        values[2].data[0] = 4;
        let mut tmp = Vec::new();
        radix_sort_msd(&mut values, &mut tmp, 0, 2);
        assert_eq!(
            values.iter().map(|k| k.data[0]).collect::<Vec<_>>(),
            vec![1, 4, 9]
        );
        assert_eq!(
            tmp.iter().map(|k| k.data[0]).collect::<Vec<_>>(),
            vec![1, 4, 9]
        );

        values[0].data[0] = 6;
        values[1].data[0] = 3;
        values[2].data[0] = 8;
        raduls_radix_sort_funname(&mut values, &mut tmp, 0, 2);
        assert_eq!(
            values.iter().map(|k| k.data[0]).collect::<Vec<_>>(),
            vec![3, 6, 8]
        );

        let mut task_queue = cradix_msdtasks_queue::default();
        cradix_msdtasks_queue_push(
            &mut task_queue,
            3u64.to_le_bytes()
                .into_iter()
                .chain(1u64.to_le_bytes())
                .collect(),
            Vec::new(),
            2,
            0,
        );
        let mut radix_worker = cradix_sorter_msd_cradix_sorter_msd(1);
        cradix_sorter_msd_operator_call(&mut radix_worker, &mut task_queue);
        assert_eq!(radix_worker.processed_tasks, 1);
        assert_eq!(task_queue.tasks_in_progress, 0);

        let templ = instantiate_templ_inst(3);
        assert_eq!(templ.instantiated_sizes, vec![3, 2, 1]);
        assert!(instantiate_templ_97dd2d5a_inst()
            .instantiated_sizes
            .is_empty());
        csmall_sort_destructor_csmall_sort(&mut sorter);
    }

    #[test]
    fn kxmer_set_generator_and_lut_updater_preserve_merge_contracts() {
        let mut buffer = vec![
            ckmer_ckmer(1),
            ckmer_ckmer(1),
            ckmer_ckmer(1),
            ckmer_ckmer(1),
        ];
        buffer[0].data[0] = 5;
        buffer[1].data[0] = 7;
        buffer[2].data[0] = 1;
        buffer[3].data[0] = 9;

        let mut set = ckxmer_set_66a025fb_ckxmer_set(32, 1);
        ckxmer_set_66a025fb_set_buffer(&mut set, buffer.clone());
        ckxmer_set_66a025fb_clear(&mut set);
        ckxmer_set_66a025fb_init_add(&mut set, 0, 2, 0);
        ckxmer_set_66a025fb_init_add(&mut set, 2, 4, 0);

        let mut seen = Vec::new();
        while let Some((pos, kmer)) = ckxmer_set_66a025fb_get_min(&mut set) {
            seen.push((pos, kmer.data[0]));
        }
        assert_eq!(seen, vec![(2, 1), (0, 5), (1, 7), (3, 9)]);
        assert_eq!(parent_finder_execute(&mut set, &ckmer_ckmer(1), 1), 1);

        let descs = vec![
            sub_array_desc {
                start: 0,
                end: 2,
                shr: 0,
                counters_sum: 0,
            },
            sub_array_desc {
                start: 2,
                end: 4,
                shr: 0,
                counters_sum: 0,
            },
        ];
        let mut gen = csub_array_desc_generator_csub_array_desc_generator(
            32,
            2,
            descs,
            2,
            3,
            buffer.clone(),
            vec![1, 2, 3, 4],
        );
        assert_eq!(csub_array_desc_generator_get_cum_sum(&gen, 3), 6);
        let (part, out_start) = csub_array_desc_generator_get_next(&mut gen).unwrap();
        assert_eq!(out_start, 0);
        assert_eq!(
            part.iter().map(|d| d.counters_sum).collect::<Vec<_>>(),
            vec![1, 3]
        );
        let (part, out_start2) = csub_array_desc_generator_get_next(&mut gen).unwrap();
        assert_eq!(out_start2, 6);
        assert_eq!(
            part.iter().map(|d| d.counters_sum).collect::<Vec<_>>(),
            vec![2, 4]
        );
        assert!(csub_array_desc_generator_get_next(&mut gen).is_none());

        let mut wrap_buffer = vec![ckmer_ckmer(1), ckmer_ckmer(1)];
        wrap_buffer[1].data[0] = 1;
        let mut wrap_gen = csub_array_desc_generator_csub_array_desc_generator(
            32,
            2,
            vec![sub_array_desc {
                start: 0,
                end: 2,
                shr: 0,
                counters_sum: 0,
            }],
            1,
            u32::MAX,
            wrap_buffer,
            vec![u32::MAX, 2],
        );
        assert_eq!(
            csub_array_desc_generator_get_cum_sum(&wrap_gen, 2),
            4_294_967_297
        );
        let (wrap_part, wrap_out_start) =
            csub_array_desc_generator_get_next(&mut wrap_gen).unwrap();
        assert_eq!(wrap_out_start, 0);
        assert_eq!(wrap_part[0].counters_sum, u64::from(u32::MAX));
        let (wrap_part, wrap_out_start) =
            csub_array_desc_generator_get_next(&mut wrap_gen).unwrap();
        assert_eq!(
            wrap_out_start,
            u64::from(u32::MAX).wrapping_mul(u64::from(u32::MAX))
        );
        assert_eq!(wrap_part[0].counters_sum, 2);

        let mut updater = clut_updater_clut_updater(vec![0, 10]);
        clut_updater_update_lut(&mut updater, 1, 5);
        clut_updater_update_lut(&mut updater, 3, 7);
        assert_eq!(updater.lut, vec![0, 15, 0, 7]);
        updater.lut[1] = u64::MAX;
        clut_updater_update_lut(&mut updater, 1, 2);
        assert_eq!(updater.lut[1], 1);
    }

    #[test]
    fn kxmer_merger_and_multithreaded_wrapper_accumulate_stats_and_packs() {
        let mut buffer = vec![
            ckmer_ckmer(1),
            ckmer_ckmer(1),
            ckmer_ckmer(1),
            ckmer_ckmer(1),
        ];
        buffer[0].data[0] = 1;
        buffer[1].data[0] = 1;
        buffer[2].data[0] = 2;
        buffer[3].data[0] = 5;
        let counters = vec![2, 3, 1, 9];
        let descs = vec![sub_array_desc {
            start: 0,
            end: 4,
            shr: 0,
            counters_sum: 0,
        }];
        let generator = csub_array_desc_generator_csub_array_desc_generator(
            32,
            1,
            descs.clone(),
            1,
            9,
            buffer.clone(),
            counters.clone(),
        );
        let mut merger = ckxmer_merger_ckxmer_merger(
            descs.clone(),
            generator,
            clut_updater_clut_updater(vec![0; 8]),
            buffer.clone(),
            counters.clone(),
            2,
            5,
            4,
            32,
            vec![0; 8],
            1,
            0,
            Vec::new(),
            false,
            OutputType::KMC,
        );
        let mut direct_desc = descs.clone();
        ckxmer_merger_process(&mut merger, &mut direct_desc, 0);
        assert_eq!(ckxmer_merger_get_stats(&merger), (3, 1, 1, 15));
        assert_eq!(merger.lut[1], 1);
        assert_eq!(ckxmer_merger_get_packs(&mut merger).as_slice(), &[(0, 9)]);
        assert_eq!(&merger.out_buffer[..9], &[0, 0, 0, 0, 0, 0, 0, 1, 4]);

        let generator = csub_array_desc_generator_csub_array_desc_generator(
            32,
            1,
            descs.clone(),
            1,
            9,
            buffer.clone(),
            counters.clone(),
        );
        let mut merger2 = ckxmer_merger_ckxmer_merger(
            descs.clone(),
            generator,
            clut_updater_clut_updater(vec![0; 8]),
            buffer.clone(),
            counters.clone(),
            2,
            5,
            4,
            32,
            vec![0; 8],
            1,
            0,
            Vec::new(),
            true,
            OutputType::KMC,
        );
        ckxmer_merger_operator_call(&mut merger2);
        assert_eq!(ckxmer_merger_get_stats(&merger2), (3, 1, 1, 15));
        assert!(merger2.packs.is_empty());

        let wrap_counters = vec![u32::MAX, 2];
        let wrap_descs = vec![sub_array_desc {
            start: 0,
            end: 2,
            shr: 0,
            counters_sum: 0,
        }];
        let wrap_buffer = vec![ckmer_ckmer(1), ckmer_ckmer(1)];
        let wrap_generator = csub_array_desc_generator_csub_array_desc_generator(
            32,
            1,
            wrap_descs.clone(),
            1,
            1,
            wrap_buffer.clone(),
            wrap_counters.clone(),
        );
        let mut wrap_merger = ckxmer_merger_ckxmer_merger(
            wrap_descs.clone(),
            wrap_generator,
            clut_updater_clut_updater(vec![0; 8]),
            wrap_buffer,
            wrap_counters,
            2,
            5,
            4,
            32,
            vec![0; 8],
            1,
            0,
            Vec::new(),
            true,
            OutputType::KMC,
        );
        let mut wrap_direct_desc = wrap_descs.clone();
        ckxmer_merger_process(&mut wrap_merger, &mut wrap_direct_desc, 0);
        assert_eq!(ckxmer_merger_get_stats(&wrap_merger), (1, 1, 0, 1));

        let shifted_generator = csub_array_desc_generator_csub_array_desc_generator(
            32,
            32,
            Vec::new(),
            1,
            1,
            Vec::new(),
            vec![],
        );
        let mut shifted_merger = ckxmer_merger_ckxmer_merger(
            Vec::new(),
            shifted_generator,
            clut_updater_clut_updater(vec![]),
            Vec::new(),
            Vec::new(),
            1,
            1,
            1,
            32,
            Vec::new(),
            1,
            32,
            Vec::new(),
            true,
            OutputType::KMC,
        );
        ckxmer_merger_process(&mut shifted_merger, &mut [], 0);
        assert_eq!(ckxmer_merger_get_stats(&shifted_merger), (0, 0, 0, 0));

        let mut threaded = ckxmer_set_multi_threaded_ckxmer_set_multi_threaded(
            buffer,
            counters,
            2,
            5,
            4,
            32,
            0,
            vec![0; 8],
            Vec::new(),
            1,
        );
        ckxmer_set_multi_threaded_init_add(&mut threaded, 0, 4, 0);
        ckxmer_set_multi_threaded_process(&mut threaded, true, OutputType::KMC);
        assert_eq!(
            ckxmer_set_multi_threaded_get_stats(&threaded),
            (3, 1, 1, 15)
        );
        assert!(ckxmer_set_multi_threaded_get_output_packs_desc(&mut threaded).is_empty());

        let mut threaded = ckxmer_set_multi_threaded_ckxmer_set_multi_threaded(
            vec![ckmer_ckmer(1)],
            vec![1],
            2,
            5,
            4,
            32,
            0,
            vec![0; 8],
            Vec::new(),
            1,
        );
        threaded.n_unique = u64::MAX;
        threaded.n_cutoff_min = u64::MAX;
        threaded.n_total = u64::MAX;
        ckxmer_set_multi_threaded_init_add(&mut threaded, 0, 1, 0);
        ckxmer_set_multi_threaded_process(&mut threaded, true, OutputType::KMC);
        assert_eq!(ckxmer_set_multi_threaded_get_stats(&threaded), (0, 0, 0, 0));

        let mut single_counter_kmer = ckmer_ckmer(1);
        single_counter_kmer.data[0] = 0x12;
        let mut no_counter_output = ckxmer_set_multi_threaded_ckxmer_set_multi_threaded(
            vec![single_counter_kmer],
            vec![1],
            1,
            1,
            1,
            4,
            0,
            vec![0],
            Vec::new(),
            1,
        );
        ckxmer_set_multi_threaded_init_add(&mut no_counter_output, 0, 1, 0);
        ckxmer_set_multi_threaded_process(&mut no_counter_output, false, OutputType::KMC);
        assert_eq!(
            ckxmer_set_multi_threaded_get_output_packs_desc(&mut no_counter_output).as_slice(),
            &[(0, 1)]
        );
        assert_eq!(&no_counter_output.out_buffer[..1], &[0x12]);

        let mut oversized_prefix = ckxmer_set_multi_threaded_ckxmer_set_multi_threaded(
            vec![ckmer_ckmer(1)],
            vec![1],
            1,
            1,
            1,
            4,
            8,
            vec![0],
            Vec::new(),
            1,
        );
        ckxmer_set_multi_threaded_init_add(&mut oversized_prefix, 0, 1, 0);
        ckxmer_set_multi_threaded_process(&mut oversized_prefix, true, OutputType::KMC);
        assert_eq!(
            ckxmer_set_multi_threaded_get_stats(&oversized_prefix),
            (1, 0, 0, 1)
        );
    }

    #[test]
    fn percent_progress_tracks_thresholds_and_visibility() {
        let mut progress = cpercent_progress_cpercent_progress("stage".to_string(), true);
        assert_eq!(progress.label, "stage");
        assert_eq!(progress.curr_percent, -1);
        cpercent_progress_set_max_val(&mut progress, 10);
        assert_eq!(cpercent_progress_notify_progress(&mut progress, 0), Some(0));
        assert_eq!(
            cpercent_progress_notify_progress(&mut progress, 4),
            Some(40)
        );
        assert_eq!(
            cpercent_progress_notify_progress(&mut progress, 1),
            Some(50)
        );
        assert_eq!(progress.progress_events, vec![0, 40, 50]);

        let mut hidden = cpercent_progress_cpercent_progress("hidden".to_string(), false);
        assert_eq!(cpercent_progress_notify_progress(&mut hidden, 1), None);
        assert_eq!(hidden.curr_percent, 100);
        assert!(hidden.progress_events.is_empty());

        let mut wrap = cpercent_progress_cpercent_progress("wrap".to_string(), true);
        cpercent_progress_set_max_val(&mut wrap, 10);
        wrap.curr_val = u64::MAX;
        assert_eq!(cpercent_progress_notify_progress(&mut wrap, 2), Some(10));
        assert_eq!(wrap.curr_val, 1);
    }
}
