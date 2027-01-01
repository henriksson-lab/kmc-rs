#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_tools` from `kmc_tools.cpp.json`.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, VecDeque};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use crate::kmc_api::{
    ckmcfile, ckmcfile_ckmcfile, ckmcfile_get_counters_for_read,
    ckmcfile_get_counters_for_read_kmc1, ckmcfile_open_for_ra, ckmcfile_set_max_count,
    ckmcfile_set_min_count, cmmer_cmmer, cmmer_get, cmmer_insert, cmmer_operator_less, cmmer_set,
    KmcFileOpenMode,
};
use crate::kmc_core::{
    ckffwriter, ckffwriter_ckffwriter, ckffwriter_destructor_ckffwriter, ckffwriter_finish_section,
    ckffwriter_init_section, ckffwriter_store_section_part,
};

const KMC2_DB_READER_PREFIX_BUFF_BYTES: u64 = 1 << 24;
const KMC2_DB_READER_SUFFIX_BUFF_BYTES: u64 = 1 << 24;
const KMC2_BIN_BUFFER_BYTES: u32 = 1 << 21;
const KMC2_LARGE_DATABASE_KMERS: u64 = 1 << 24;
const KMC1_DB_READER_PREFIX_BUFF_BYTES: u64 = 1 << 24;
const KMC1_DB_READER_SUFFIX_BUFF_BYTES: u64 = 1 << 24;
const KMC1_DB_WRITER_PREFIX_BUFF_BYTES: u32 = 1 << 24;
const KMC1_DB_WRITER_SUFFIX_BUFF_BYTES: u32 = 1 << 24;
const SUFFIX_WRITE_QUEUE_CAPACITY: u32 = 10;
const KFF_DB_READER_BUFF_BYTES: u64 = 1 << 24;
const KFF_SECTION_BUFFER_BYTES: u32 = 1 << 21;
const SUFFIX_BUFF_EXTRA_BYTES: usize = 16;
const BUNDLE_CAPACITY: u32 = 1 << 12;
const PARALLEL_MERGE_BUNDLE_CAPACITY: u32 = 1 << 16;
const DUMP_BUF_SIZE: usize = 1 << 24;

macro_rules! c_atoi_i32 {
    ($value:expr) => {{
        let value = $value;
        let bytes = value.as_bytes();
        let mut pos = 0usize;
        while bytes.get(pos).is_some_and(u8::is_ascii_whitespace) {
            pos += 1;
        }
        let mut negative = false;
        if bytes.get(pos).is_some_and(|c| *c == b'+' || *c == b'-') {
            negative = bytes[pos] == b'-';
            pos += 1;
        }
        let mut any = false;
        let mut acc = 0u128;
        let limit = if negative {
            (i64::MAX as u128) + 1
        } else {
            i64::MAX as u128
        };
        while bytes.get(pos).is_some_and(u8::is_ascii_digit) {
            any = true;
            acc = acc
                .saturating_mul(10)
                .saturating_add((bytes[pos] - b'0') as u128)
                .min(limit);
            pos += 1;
        }
        if !any {
            0i32
        } else if negative {
            if acc == limit {
                i64::MIN as i32
            } else {
                (-(acc as i64)) as i32
            }
        } else {
            (acc as i64) as i32
        }
    }};
}

#[cfg(feature = "cli")]
macro_rules! c_atof_f32 {
    ($value:expr) => {{
        let value = $value;
        let bytes = value.as_bytes();
        let mut start = 0usize;
        while bytes.get(start).is_some_and(u8::is_ascii_whitespace) {
            start += 1;
        }
        let mut end = start;
        let mut saw_digit = false;
        if bytes.get(end).is_some_and(|c| *c == b'+' || *c == b'-') {
            end += 1;
        }
        while bytes.get(end).is_some_and(u8::is_ascii_digit) {
            saw_digit = true;
            end += 1;
        }
        if bytes.get(end) == Some(&b'.') {
            end += 1;
            while bytes.get(end).is_some_and(u8::is_ascii_digit) {
                saw_digit = true;
                end += 1;
            }
        }
        if saw_digit && bytes.get(end).is_some_and(|c| *c == b'e' || *c == b'E') {
            let exp_marker = end;
            end += 1;
            if bytes.get(end).is_some_and(|c| *c == b'+' || *c == b'-') {
                end += 1;
            }
            let exp_digits = end;
            while bytes.get(end).is_some_and(u8::is_ascii_digit) {
                end += 1;
            }
            if end == exp_digits {
                end = exp_marker;
            }
        }
        if saw_digit {
            value[start..end].parse::<f32>().unwrap_or(0.0)
        } else {
            0.0
        }
    }};
}

#[doc = "Original class: CBundle (KMC/kmc_tools/bundle.h:32)"]
#[derive(Clone, Debug, Default)]
pub struct cbundle {
    pub data: cbundle_data,
    pub finished: bool,
    pub ignored_rest: bool,
}

#[doc = "Original class: CInput (KMC/kmc_tools/bundle.h:37)"]
#[derive(Clone, Debug)]
#[expect(
    clippy::large_enum_variant,
    reason = "public by-value backend variants preserve the factory API and avoid extra allocation"
)]
pub enum cinput {
    Database(db_reader_factory_result),
    Union(cunion),
    Intersection(cintersection),
    KmersSubtract(ckmers_subtract),
    CountersSubtract(ccounters_subtract),
}

#[doc = "Original class: CSimpleOperation (KMC/kmc_tools/bundle.h:49)"]
#[derive(Clone, Debug, Default)]
pub struct csimple_operation {}

#[doc = "Original class: CKMC1DbReader (KMC/kmc_tools/bundle.h:50)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc1_db_reader {}

#[doc = "Original class: CMergerParent (KMC/kmc_tools/bundle.h:51)"]
#[derive(Clone, Debug, Default)]
pub struct cmerger_parent {}

#[doc = "Original class: CMergerParentSubthread (KMC/kmc_tools/bundle.h:52)"]
#[derive(Clone, Debug, Default)]
pub struct cmerger_parent_subthread {}

#[doc = "Original class: CSectionMergerParent (KMC/kmc_tools/bundle.h:53)"]
#[derive(Clone, Debug, Default)]
pub struct csection_merger_parent {}

#[doc = "Original class: CBundleData (KMC/kmc_tools/bundle.h:58)"]
#[derive(Clone, Debug, Default)]
pub struct cbundle_data<K = String> {
    pub kmers_with_counters: Vec<ckmer_with_counter<K>>,
    pub insert_pos: usize,
    pub get_pos: usize,
    pub size: usize,
}

#[doc = "Original struct: CKmerWithCounter (KMC/kmc_tools/bundle.h:60)"]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ckmer_with_counter<K = String> {
    pub kmer: K,
    pub counter: u32,
}

#[doc = "Original class: CBundle (KMC/kmc_tools/bundle.h:171)"]
#[derive(Clone, Debug, Default)]
pub struct cbundle_27145af4 {
    pub data: cbundle_data,
    pub input: Option<Box<cinput>>,
    pub finished: bool,
    pub ignored_rest: bool,
}

#[doc = "Original class: CDbWriter (KMC/kmc_tools/bundle.h:246)"]
#[derive(Clone, Debug, Default)]
pub struct cdb_writer {
    pub parts: Vec<Vec<(String, u32)>>,
    pub finished: bool,
}

#[doc = "Original class: COutputBundle (KMC/kmc_tools/bundle.h:248)"]
#[derive(Clone, Debug, Default)]
pub struct coutput_bundle {
    pub bundle: cbundle_27145af4,
    pub op_type: SimpleOpType,
    pub counter_op: CounterOpType,
    pub sent_parts: Vec<Vec<(String, u32)>>,
}

#[doc = "Original function: CBundleData::CBundleData (KMC/kmc_tools/bundle.h:67)"]
pub fn cbundle_data_cbundle_data(size: u32) -> cbundle_data {
    cbundle_data_with_capacity(size)
}

fn cbundle_data_with_capacity<K>(size: u32) -> cbundle_data<K> {
    cbundle_data {
        kmers_with_counters: Vec::with_capacity(size as usize),
        insert_pos: 0,
        get_pos: 0,
        size: size as usize,
    }
}

#[doc = "Original function: CBundleData::CBundleData (KMC/kmc_tools/bundle.h:71)"]
pub fn cbundle_data_cbundle_data_ea8d2f9f() -> cbundle_data {
    cbundle_data_cbundle_data(BUNDLE_CAPACITY)
}

#[doc = "Original function: CBundleData::~CBundleData (KMC/kmc_tools/bundle.h:75)"]
pub fn cbundle_data_destructor_cbundle_data(data: &mut cbundle_data) {
    data.kmers_with_counters.clear();
    data.insert_pos = 0;
    data.get_pos = 0;
}

#[doc = "Original function: CBundleData::TopKmer (KMC/kmc_tools/bundle.h:115)"]
pub fn cbundle_data_top_kmer(data: &cbundle_data) -> Option<&str> {
    data.kmers_with_counters
        .get(data.get_pos)
        .filter(|_| data.get_pos < data.insert_pos)
        .map(|item| item.kmer.as_str())
}

#[doc = "Original function: CBundleData::TopCounter (KMC/kmc_tools/bundle.h:120)"]
pub fn cbundle_data_top_counter(data: &cbundle_data) -> Option<u32> {
    data.kmers_with_counters
        .get(data.get_pos)
        .filter(|_| data.get_pos < data.insert_pos)
        .map(|item| item.counter)
}

#[doc = "Original function: CBundleData::Full (KMC/kmc_tools/bundle.h:125)"]
pub fn cbundle_data_full<K>(data: &cbundle_data<K>) -> bool {
    data.insert_pos >= data.size
}

#[doc = "Original function: CBundleData::Empty (KMC/kmc_tools/bundle.h:130)"]
pub fn cbundle_data_empty<K>(data: &cbundle_data<K>) -> bool {
    data.get_pos >= data.insert_pos
}

#[doc = "Original function: CBundleData::Insert (KMC/kmc_tools/bundle.h:135)"]
pub fn cbundle_data_insert(data: &mut cbundle_data, kmer: String, counter: u32) {
    if cbundle_data_full(data) {
        return;
    }
    *cbundle_data_insert_slot(data) = ckmer_with_counter { kmer, counter };
}

fn cbundle_data_insert_slot<K: Default>(data: &mut cbundle_data<K>) -> &mut ckmer_with_counter<K> {
    if data.insert_pos == data.kmers_with_counters.len() {
        data.kmers_with_counters.push(ckmer_with_counter::default());
    }
    let slot = &mut data.kmers_with_counters[data.insert_pos];
    data.insert_pos = data.insert_pos.wrapping_add(1);
    slot
}

#[doc = "Original function: CBundleData::Pop (KMC/kmc_tools/bundle.h:140)"]
pub fn cbundle_data_pop<K>(data: &mut cbundle_data<K>) {
    data.get_pos = data.get_pos.saturating_add(1).min(data.insert_pos);
}

#[doc = "Original function: CBundleData::Clear (KMC/kmc_tools/bundle.h:134)"]
pub fn cbundle_data_clear<K>(data: &mut cbundle_data<K>) {
    data.insert_pos = 0;
    data.get_pos = 0;
}

#[doc = "Original function: CBundleData::NRecLeft (KMC/kmc_tools/bundle.h:150)"]
pub fn cbundle_data_nrec_left(data: &cbundle_data) -> u32 {
    data.insert_pos.saturating_sub(data.get_pos) as u32
}

#[doc = "Original function: CBundle::CBundle (KMC/kmc_tools/bundle.h:174)"]
pub fn cbundle_cbundle(size: u32) -> cbundle_27145af4 {
    cbundle_27145af4 {
        data: cbundle_data_cbundle_data(size),
        input: None,
        finished: false,
        ignored_rest: false,
    }
}

#[doc = "Original function: CBundle::TopKmer (KMC/kmc_tools/bundle.h:185)"]
pub fn cbundle_top_kmer(bundle: &cbundle_27145af4) -> Option<&str> {
    cbundle_data_top_kmer(&bundle.data)
}

#[doc = "Original function: CBundle::TopCounter (KMC/kmc_tools/bundle.h:190)"]
pub fn cbundle_top_counter(bundle: &cbundle_27145af4) -> Option<u32> {
    cbundle_data_top_counter(&bundle.data)
}

#[doc = "Original function: CBundle::Full (KMC/kmc_tools/bundle.h:196)"]
pub fn cbundle_full(bundle: &cbundle_27145af4) -> bool {
    cbundle_data_full(&bundle.data)
}

#[doc = "Original function: CBundle::Insert (KMC/kmc_tools/bundle.h:200)"]
pub fn cbundle_insert(bundle: &mut cbundle_27145af4, kmer: String, counter: u32) {
    cbundle_data_insert(&mut bundle.data, kmer, counter);
}

#[doc = "Original function: CBundle::Pop (KMC/kmc_tools/bundle.h:204)"]
pub fn cbundle_pop(bundle: &mut cbundle_27145af4) {
    cbundle_data_pop(&mut bundle.data);
}

#[doc = "Original function: CBundle::~CBundle (KMC/kmc_tools/bundle.h:207)"]
pub fn cbundle_destructor_cbundle(bundle: &mut cbundle_27145af4) {
    cbundle_data_destructor_cbundle_data(&mut bundle.data);
    bundle.finished = true;
}

#[doc = "Original function: CBundle::Empty (KMC/kmc_tools/bundle.h:213)"]
pub fn cbundle_empty(bundle: &cbundle_27145af4) -> bool {
    cbundle_data_empty(&bundle.data)
}

#[doc = "Original function: CBundle::Data (KMC/kmc_tools/bundle.h:217)"]
pub fn cbundle_data(bundle: &mut cbundle_27145af4) -> &mut cbundle_data {
    &mut bundle.data
}

#[doc = "Original function: CBundle::Finished (KMC/kmc_tools/bundle.h:313)"]
pub fn cbundle_finished(bundle: &mut cbundle_27145af4, progress: &mut cpercent_progress) -> bool {
    if !bundle.finished && cbundle_data_empty(&bundle.data) {
        cbundle_data_clear(&mut bundle.data);
        if let Some(mut input) = bundle.input.take() {
            match input.as_mut() {
                cinput::Database(db_reader_factory_result::Kmc1(reader)) => {
                    ckmc1_db_reader_cbf37d2f_next_bundle(reader, bundle, progress);
                }
                cinput::Database(db_reader_factory_result::Kmc2(reader)) => {
                    ckmc2_db_reader_next_bundle(reader, bundle, progress);
                }
                cinput::Database(db_reader_factory_result::Kff(reader)) => {
                    ckffdb_reader_next_bundle(reader, bundle, progress);
                }
                cinput::Union(oper) => cunion_next_bundle(oper, bundle, progress),
                cinput::Intersection(oper) => cintersection_next_bundle(oper, bundle, progress),
                cinput::KmersSubtract(oper) => ckmers_subtract_next_bundle(oper, bundle, progress),
                cinput::CountersSubtract(oper) => {
                    ccounters_subtract_next_bundle(oper, bundle, progress);
                }
            }
            bundle.input = Some(input);
        }
        bundle.finished = cbundle_data_empty(&bundle.data);
    }
    bundle.finished
}

#[doc = "Original function: CBundle::IgnoreRest (KMC/kmc_tools/bundle.h:222)"]
pub fn cbundle_ignore_rest(bundle: &mut cbundle_27145af4) {
    if let Some(input) = bundle.input.as_deref_mut() {
        match input {
            cinput::Database(db_reader_factory_result::Kmc1(reader)) => {
                ckmc1_db_reader_cbf37d2f_ignore_rest(reader);
            }
            cinput::Database(db_reader_factory_result::Kmc2(reader)) => {
                ckmc2_db_reader_ignore_rest(reader);
            }
            cinput::Database(db_reader_factory_result::Kff(reader)) => {
                ckffdb_reader_ignore_rest(reader);
            }
            cinput::Union(oper) => c2_arg_oper_ignore_rest(&mut oper.base),
            cinput::Intersection(oper) => c2_arg_oper_ignore_rest(&mut oper.base),
            cinput::KmersSubtract(oper) => c2_arg_oper_ignore_rest(&mut oper.base),
            cinput::CountersSubtract(oper) => c2_arg_oper_ignore_rest(&mut oper.base),
        }
    }
    bundle.data.get_pos = bundle.data.insert_pos;
    bundle.finished = true;
    bundle.ignored_rest = true;
}

fn cbundle_read_error(bundle: &cbundle_27145af4) -> Option<String> {
    let operator = match bundle.input.as_deref()? {
        cinput::Database(reader) => return database_read_error(reader),
        cinput::Union(oper) => &oper.base,
        cinput::Intersection(oper) => &oper.base,
        cinput::KmersSubtract(oper) => &oper.base,
        cinput::CountersSubtract(oper) => &oper.base,
    };
    cbundle_read_error(&operator.input1).or_else(|| cbundle_read_error(&operator.input2))
}

#[doc = "Original function: CBundle::Size (KMC/kmc_tools/bundle.h:226)"]
pub fn cbundle_size(bundle: &cbundle_27145af4) -> u32 {
    bundle.data.insert_pos as u32
}

#[doc = "Original function: CBundle::NRecLeft (KMC/kmc_tools/bundle.h:233)"]
pub fn cbundle_nrec_left(bundle: &cbundle_27145af4) -> u32 {
    cbundle_data_nrec_left(&bundle.data)
}

#[doc = "Original function: COutputBundle::GetCounter (KMC/kmc_tools/bundle.h:257)"]
pub fn coutput_bundle_get_counter(output: &coutput_bundle, counter1: u32, counter2: u32) -> u32 {
    match output.counter_op {
        CounterOpType::Diff => counter1.saturating_sub(counter2),
        CounterOpType::Max => counter1.max(counter2),
        CounterOpType::Min => counter1.min(counter2),
        CounterOpType::Sum => counter1.saturating_add(counter2),
        CounterOpType::FromDb1 => counter1,
        CounterOpType::FromDb2 => counter2,
        CounterOpType::None => 0,
    }
}

#[doc = "Original function: COutputBundle::GetOpType (KMC/kmc_tools/bundle.h:278)"]
pub fn coutput_bundle_get_op_type(output: &coutput_bundle) -> SimpleOpType {
    output.op_type
}

#[doc = "Original function: COutputBundle::COutputBundle (KMC/kmc_tools/bundle.h:284)"]
pub fn coutput_bundle_coutput_bundle(
    op_type: SimpleOpType,
    counter_op: CounterOpType,
    size: u32,
) -> coutput_bundle {
    coutput_bundle {
        bundle: cbundle_cbundle(size),
        op_type,
        counter_op,
        sent_parts: Vec::new(),
    }
}

#[doc = "Original function: COutputBundle::InsertAndSendIfFull (KMC/kmc_tools/bundle.h:292)"]
pub fn coutput_bundle_insert_and_send_if_full(
    output: &mut coutput_bundle,
    kmer: String,
    counter: u32,
    writer: Option<&mut cdb_writer_0a2b36d3>,
) -> Result<(), String> {
    cbundle_insert(&mut output.bundle, kmer, counter);
    if cbundle_full(&output.bundle) {
        coutput_bundle_notify_finish(output, writer)?;
    }
    Ok(())
}

#[doc = "Original function: COutputBundle::NotifyFinish (KMC/kmc_tools/bundle.h:300)"]
pub fn coutput_bundle_notify_finish(
    output: &mut coutput_bundle,
    writer: Option<&mut cdb_writer_0a2b36d3>,
) -> Result<(), String> {
    if !cbundle_empty(&output.bundle) {
        if let Some(writer) = writer {
            cdb_writer_0a2b36d3_multi_optput_add_result_part_output_bundle(writer, output)?;
        } else {
            let part = output.bundle.data.kmers_with_counters[..output.bundle.data.insert_pos]
                .iter()
                .map(|item| (item.kmer.clone(), item.counter))
                .collect();
            output.sent_parts.push(part);
        }
        cbundle_data_clear(&mut output.bundle.data);
    }
    Ok(())
}

#[doc = "Original class: CKmerCheck (KMC/kmc_tools/check_kmer.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_check {
    pub header: ckmer_file_header,
    pub input_desc: cinput_desc,
    pub max_prefix: u64,
    pub record_size: u32,
    pub prefix_file: Option<Arc<Mutex<File>>>,
    pub suffix_file: Option<Arc<Mutex<File>>>,
}

#[doc = "Original class: CKmerCheckKFF (KMC/kmc_tools/check_kmer.h:248)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_check_kff {
    pub header: ckmer_file_header,
    pub input_desc: cinput_desc,
}

#[doc = "Original function: CKmerCheck::check_in_suffix_file (KMC/kmc_tools/check_kmer.h:32)"]
pub fn ckmer_check_check_in_suffix_file(
    checker: &ckmer_check,
    mut lower: u64,
    mut upper: u64,
    kmer_suffix: &[u8],
) -> Result<u32, String> {
    if checker.record_size > 68 || checker.header.counter_size > 4 {
        return Err("Error: invalid KMC record size".into());
    }
    let record_size = checker.record_size as usize;
    let suffix_size = record_size
        .checked_sub(checker.header.counter_size as usize)
        .filter(|&size| size == kmer_suffix.len())
        .ok_or("Error: invalid KMC record size")?;
    let cutoff = u64::from(checker.input_desc.cutoff_min)..=checker.input_desc.cutoff_max;
    let mut file = checker
        .suffix_file
        .as_ref()
        .ok_or("unexpected EOF")?
        .lock()
        .map_err(|_| "unexpected EOF")?;
    let mut record = vec![0; record_size];
    while lower < upper {
        let middle = lower + (upper - lower) / 2;
        let offset = middle
            .checked_mul(record_size as u64)
            .and_then(|offset| offset.checked_add(4))
            .ok_or("unexpected EOF")?;
        file.seek(SeekFrom::Start(offset))
            .map_err(|_| "unexpected EOF")?;
        file.read_exact(&mut record).map_err(|_| "unexpected EOF")?;
        match record[..suffix_size].cmp(kmer_suffix) {
            std::cmp::Ordering::Less => lower = middle + 1,
            std::cmp::Ordering::Greater => upper = middle,
            std::cmp::Ordering::Equal => {
                let counter = record[suffix_size..]
                    .iter()
                    .rev()
                    .fold(0u32, |acc, &byte| (acc << 8) | u32::from(byte));
                return Ok(if cutoff.contains(&u64::from(counter)) {
                    counter
                } else {
                    0
                });
            }
        }
    }
    Ok(0)
}

#[doc = "Original function: CKmerCheck::get_lower_upper (KMC/kmc_tools/check_kmer.h:86)"]
pub fn ckmer_check_get_lower_upper(
    checker: &ckmer_check,
    prefix: u64,
    kmer: &[u8],
) -> Result<(u64, u64), String> {
    let mut file = checker
        .prefix_file
        .as_ref()
        .ok_or("unexpected EOF")?
        .lock()
        .map_err(|_| "unexpected EOF")?;
    let mut pos = prefix
        .checked_mul(8)
        .and_then(|offset| offset.checked_add(4))
        .ok_or("unexpected EOF")?;
    if checker.header.kmer_file_type == KmerFileType::Kmc2 {
        let sig_len = checker.header.signature_len as usize;
        if sig_len > kmer.len() || sig_len > 11 {
            return Err("Error: invalid KMC2 signature length".to_string());
        }
        let mut cur_mmr = cmmer_cmmer(sig_len as u32);
        for &base in &kmer[..sig_len] {
            cmmer_insert(&mut cur_mmr, base);
        }
        let mut min_mmr = cur_mmr.clone();
        for &base in &kmer[sig_len..] {
            cmmer_insert(&mut cur_mmr, base);
            if cmmer_operator_less(&cur_mmr, &min_mmr) {
                cmmer_set(&mut min_mmr, &cur_mmr);
            }
        }
        let signature = u64::from(cmmer_get(&min_mmr));
        let map_size = 4 * (1u64.wrapping_shl(2 * sig_len as u32) + 1);
        let map_start = file
            .metadata()
            .map_err(|_| "unexpected EOF")?
            .len()
            .checked_sub(8 + u64::from(checker.header.header_offset) + map_size)
            .ok_or("unexpected EOF")?;
        file.seek(SeekFrom::Start(map_start + signature * 4))
            .map_err(|_| "unexpected EOF")?;
        let mut bin = [0; 4];
        file.read_exact(&mut bin).map_err(|_| "unexpected EOF")?;
        let prefix_array_size = checker
            .max_prefix
            .checked_add(1)
            .and_then(|n| n.checked_mul(8))
            .ok_or("unexpected EOF")?;
        pos = u64::from(u32::from_le_bytes(bin))
            .checked_mul(prefix_array_size)
            .and_then(|offset| pos.checked_add(offset))
            .ok_or("unexpected EOF")?;
    }
    file.seek(SeekFrom::Start(pos))
        .map_err(|_| "unexpected EOF")?;
    let mut lut_value = [0; 8];
    file.read_exact(&mut lut_value)
        .map_err(|_| "unexpected EOF")?;
    let lower = u64::from_le_bytes(lut_value);
    let upper =
        if checker.header.kmer_file_type == KmerFileType::Kmc1 && prefix == checker.max_prefix {
            checker.header.total_kmers
        } else {
            file.read_exact(&mut lut_value)
                .map_err(|_| "unexpected EOF")?;
            u64::from_le_bytes(lut_value)
        };
    Ok((lower, upper))
}

#[doc = "Original function: CKmerCheck::CKmerCheck (KMC/kmc_tools/check_kmer.h:143)"]
pub fn ckmer_check_ckmer_check(
    header: &ckmer_file_header,
    input_desc: &cinput_desc,
) -> Result<ckmer_check, String> {
    let max_prefix = 1u64
        .wrapping_shl(header.lut_prefix_len.wrapping_mul(2))
        .wrapping_sub(1);
    let record_size = header
        .kmer_len
        .wrapping_sub(header.lut_prefix_len)
        .wrapping_div(4)
        .wrapping_add(header.counter_size);
    let prefix_file = format!("{}.kmc_pre", input_desc.file_src);
    let suffix_file = format!("{}.kmc_suf", input_desc.file_src);
    let prefix_file = File::open(&prefix_file)
        .map_err(|_| format!("Error: cannot open file : {prefix_file}\n"))?;
    let suffix_file = File::open(&suffix_file)
        .map_err(|_| format!("Error: cannot open file : {suffix_file}\n"))?;
    Ok(ckmer_check {
        header: header.clone(),
        input_desc: input_desc.clone(),
        max_prefix,
        record_size,
        prefix_file: Some(Arc::new(Mutex::new(prefix_file))),
        suffix_file: Some(Arc::new(Mutex::new(suffix_file))),
    })
}

#[doc = "Original function: CKmerCheck::~CKmerCheck (KMC/kmc_tools/check_kmer.h:177)"]
pub fn ckmer_check_destructor_ckmer_check(_checker: ckmer_check) {}

#[doc = "Original function: CKmerCheck::CheckKmer (KMC/kmc_tools/check_kmer.h:183)"]
pub fn ckmer_check_check_kmer(checker: &ckmer_check, kmer: &str) -> Result<u32, String> {
    if kmer.len() != checker.header.kmer_len as usize {
        return Err("Error: invalid k-mer length\n".to_string());
    }
    let mut encoded = Vec::with_capacity(kmer.len());
    for base in kmer.bytes() {
        let code = match base.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return Err("Error: invalid k-mer format\n".to_string()),
        };
        encoded.push(code);
    }
    let prefix_len = checker.header.lut_prefix_len as usize;
    if prefix_len > encoded.len() || prefix_len > 32 {
        return Err("Error: invalid KMC prefix length".to_string());
    }
    let prefix = encoded[..prefix_len]
        .iter()
        .fold(0u64, |acc, &base| (acc << 2) | u64::from(base));
    let (lower, upper) = ckmer_check_get_lower_upper(checker, prefix, &encoded)?;
    let suffix: Vec<_> = encoded[prefix_len..]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|bases| bases.iter().fold(0u8, |acc, &base| (acc << 2) | base))
        .collect();
    ckmer_check_check_in_suffix_file(checker, lower, upper, &suffix)
}

#[doc = "Original function: CKmerCheck::CheckKmer (KMC/kmc_tools/check_kmer.h:193)"]
pub fn ckmer_check_check_kmer_0887559b(
    checker: &ckmer_check,
    config: &cconfig,
) -> Result<u32, String> {
    ckmer_check_check_kmer(checker, &config.check_params.kmer)
}

#[doc = "Original function: CKmerCheckKFF::check_in_file (KMC/kmc_tools/check_kmer.h:259)"]
pub fn ckmer_check_kff_check_in_file(
    checker: &ckmer_check_kff,
    kmer: &str,
) -> Result<Vec<u32>, String> {
    if kmer.len() != checker.header.kmer_len as usize {
        return Err("Error: invalid k-mer length\n".to_string());
    }
    if !kmer
        .bytes()
        .all(|c| matches!(c, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't'))
    {
        return Err("Error: invalid k-mer format\n".to_string());
    }
    let path = &checker.input_desc.file_src;
    let mut file = File::open(path)
        .or_else(|_| File::open(format!("{path}.kff")))
        .map_err(|_| format!("Error: cannot open file {path}\n"))?;
    let encoding = ckmer_file_header_get_encoding(&checker.header);
    let query_bits = |base: u8| {
        let shift = match base.to_ascii_uppercase() {
            b'A' => 6,
            b'C' => 4,
            b'G' => 2,
            _ => 0,
        };
        (encoding >> shift) & 3
    };
    let kmer_bytes = kmer.len().div_ceil(4);
    let padding = 4 * kmer_bytes - kmer.len();
    let mut query = vec![0u8; kmer_bytes];
    for (i, base) in kmer.bytes().enumerate() {
        let pos = i + padding;
        query[pos / 4] |= query_bits(base) << (6 - 2 * (pos % 4));
    }
    let cutoff = u64::from(checker.input_desc.cutoff_min)..=checker.input_desc.cutoff_max;
    let mut counters = Vec::new();
    for scope in &checker.header.kff_file_struct.scopes {
        if scope.data_size > 4 {
            return Err("Error: invalid KFF counter size".into());
        }
        let record_size = kmer_bytes + scope.data_size as usize;
        let mut record = vec![0; record_size];
        for section in &scope.data_sections {
            let mut lower = 0;
            let mut upper = section.nb_blocks;
            while lower < upper {
                let middle = lower + (upper - lower) / 2;
                let offset = middle
                    .checked_mul(record_size as u64)
                    .and_then(|offset| section.data_start_pos.checked_add(offset))
                    .ok_or("unexpected EOF")?;
                file.seek(SeekFrom::Start(offset))
                    .map_err(|_| "unexpected EOF")?;
                file.read_exact(&mut record).map_err(|_| "unexpected EOF")?;
                match record[..kmer_bytes].cmp(&query) {
                    std::cmp::Ordering::Less => lower = middle + 1,
                    std::cmp::Ordering::Greater => upper = middle,
                    std::cmp::Ordering::Equal => {
                        let counter = record[kmer_bytes..]
                            .iter()
                            .fold(0u32, |acc, &byte| (acc << 8) | u32::from(byte));
                        if cutoff.contains(&u64::from(counter)) {
                            counters.push(counter);
                        }
                        break;
                    }
                }
            }
        }
    }
    Ok(counters)
}

#[doc = "Original function: CKmerCheckKFF::CKmerCheckKFF (KMC/kmc_tools/check_kmer.h:312)"]
pub fn ckmer_check_kff_ckmer_check_kff(
    header: &ckmer_file_header,
    input_desc: &cinput_desc,
) -> ckmer_check_kff {
    ckmer_check_kff {
        header: header.clone(),
        input_desc: input_desc.clone(),
    }
}

#[doc = "Original function: CKmerCheckKFF::~CKmerCheckKFF (KMC/kmc_tools/check_kmer.h:330)"]
pub fn ckmer_check_kff_destructor_ckmer_check_kff(_checker: ckmer_check_kff) {}

#[doc = "Original function: CKmerCheckKFF::CheckKmer (KMC/kmc_tools/check_kmer.h:335)"]
pub fn ckmer_check_kff_check_kmer(
    checker: &ckmer_check_kff,
    config: &cconfig,
) -> Result<Vec<u32>, String> {
    ckmer_check_kff_check_in_file(checker, &config.check_params.kmer)
}

#[doc = "Original class: CCounterBuilder (KMC/kmc_tools/config.h:26)"]
#[derive(Clone, Debug, Default)]
pub struct ccounter_builder {}

impl ccounter_builder {
    #[doc = "Original function: CCounterBuilder::build_counter (KMC/kmc_tools/config.h:29)"]
    pub fn build_counter(
        counter: &mut u32,
        buffer: &[u8],
        pos: &mut usize,
        counter_bytes: u32,
        counter_mask: u32,
        little_endian: bool,
    ) {
        if counter_bytes == 0 {
            *counter = 1;
            return;
        }
        let mut bytes = [0u8; 4];
        let n = std::cmp::min(counter_bytes as usize, 4);
        bytes[..n].copy_from_slice(&buffer[*pos..*pos + n]);
        *counter = if little_endian {
            u32::from_le_bytes(bytes)
        } else {
            u32::from_be_bytes(bytes)
        };
        *counter &= counter_mask;
        *pos += counter_bytes as usize;
    }
}

#[doc = "Original struct: CDescBase (KMC/kmc_tools/config.h:44)"]
#[derive(Clone, Debug, Default)]
pub struct cdesc_base {
    pub file_src: String,
    pub cutoff_min: u32,
    pub cutoff_max: u64,
}

#[doc = "Original struct: CInputDesc (KMC/kmc_tools/config.h:59)"]
#[derive(Clone, Debug, Default)]
pub struct cinput_desc {
    pub file_src: String,
    pub cutoff_min: u32,
    pub cutoff_max: u64,
    pub threads: u32,
}

#[doc = "Original struct: COutputDesc (KMC/kmc_tools/config.h:73)"]
#[derive(Clone, Debug)]
pub struct coutput_desc {
    pub file_src: String,
    pub cutoff_min: u32,
    pub cutoff_max: u64,
    pub counter_max: u32,
    pub counter_value: u64,
    pub encoding: u8,
    pub output_type: OutputType,
}

impl Default for coutput_desc {
    fn default() -> Self {
        Self {
            file_src: String::new(),
            cutoff_min: 0,
            cutoff_max: 0,
            counter_max: 0,
            counter_value: 0,
            encoding: 0b0001_1011,
            output_type: OutputType::Kmc1,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputType {
    Kmc1,
    Kff1,
}

#[doc = "Original struct: CSimpleOutputDesc (KMC/kmc_tools/config.h:88)"]
#[derive(Clone, Debug)]
pub struct csimple_output_desc {
    pub file_src: String,
    pub cutoff_min: u32,
    pub cutoff_max: u64,
    pub counter_max: u32,
    pub counter_value: u64,
    pub encoding: u8,
    pub output_type: OutputType,
    pub op_type: SimpleOpType,
    pub counter_op: CounterOpType,
}

impl Default for csimple_output_desc {
    fn default() -> Self {
        Self {
            file_src: String::new(),
            cutoff_min: 0,
            cutoff_max: 0,
            counter_max: 0,
            counter_value: 0,
            encoding: 0b0001_1011,
            output_type: OutputType::Kmc1,
            op_type: SimpleOpType::Intersect,
            counter_op: CounterOpType::Min,
        }
    }
}

#[doc = "Original struct: CTransformOutputDesc (KMC/kmc_tools/config.h:114)"]
#[derive(Clone, Debug)]
pub struct ctransform_output_desc {
    pub file_src: String,
    pub cutoff_min: u32,
    pub cutoff_max: u64,
    pub counter_max: u32,
    pub counter_value: u64,
    pub encoding: u8,
    pub output_type: OutputType,
    pub op_type: TransformOpType,
    pub sorted_output: bool,
}

impl Default for ctransform_output_desc {
    fn default() -> Self {
        Self {
            file_src: String::new(),
            cutoff_min: 0,
            cutoff_max: 0,
            counter_max: 0,
            counter_value: 0,
            encoding: 0b0001_1011,
            output_type: OutputType::Kmc1,
            op_type: TransformOpType::Histogram,
            sorted_output: false,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum CounterOpType {
    Min,
    Max,
    Sum,
    Diff,
    FromDb1,
    FromDb2,
    #[default]
    None,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SimpleOpType {
    #[default]
    Intersect,
    Union,
    KmersSubtraction,
    CountersSubtraction,
    ReverseKmersSubtraction,
    ReverseCountersSubtraction,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TransformOpType {
    Histogram,
    Dump,
    Sort,
    Reduce,
    Compact,
    SetCounts,
}

#[doc = "Original struct: CFilteringParams (KMC/kmc_tools/config.h:123)"]
#[derive(Clone, Debug)]
pub struct cfiltering_params {
    pub n_readers: u32,
    pub n_filters: u32,
    pub fastq_buffer_size: i32,
    pub mem_part_pmm_fastq_reader: i64,
    pub mem_tot_pmm_fastq_reader: i64,
    pub mem_part_pmm_fastq_filter: i64,
    pub mem_tot_pmm_fastq_filter: i64,
    pub kmer_len: u32,
    pub gzip_buffer_size: u32,
    pub input_srcs: Vec<String>,
    pub use_float_value: bool,
    pub n_min_kmers: u32,
    pub n_max_kmers: u32,
    pub f_min_kmers: f32,
    pub f_max_kmers: f32,
    pub input_file_type: FilteringFileType,
    pub output_file_type: FilteringFileType,
    pub output_src: String,
    pub filter_mode: FilterMode,
}

impl Default for cfiltering_params {
    fn default() -> Self {
        Self {
            n_readers: 0,
            n_filters: 0,
            fastq_buffer_size: 0,
            mem_part_pmm_fastq_reader: 0,
            mem_tot_pmm_fastq_reader: 0,
            mem_part_pmm_fastq_filter: 0,
            mem_tot_pmm_fastq_filter: 0,
            kmer_len: 0,
            gzip_buffer_size: 64 << 20,
            input_srcs: Vec::new(),
            use_float_value: false,
            n_min_kmers: 2,
            n_max_kmers: 1_000_000_000,
            f_min_kmers: 0.0,
            f_max_kmers: 1.0,
            input_file_type: FilteringFileType::Fastq,
            output_file_type: FilteringFileType::Fastq,
            output_src: String::new(),
            filter_mode: FilterMode::Normal,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FilteringFileType {
    Fasta,
    #[default]
    Fastq,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FilterMode {
    #[default]
    Normal,
    Trim,
    HardMask,
}

#[doc = "Original struct: CCheckParams (KMC/kmc_tools/config.h:153)"]
#[derive(Clone, Debug, Default)]
pub struct ccheck_params {
    pub kmer: String,
}

#[doc = "Original class: CConfig (KMC/kmc_tools/config.h:162)"]
#[derive(Clone, Debug, Default)]
pub struct cconfig {
    pub avaiable_threads: u32,
    pub kmer_len: u32,
    pub mode: CConfigMode,
    pub verbose: bool,
    pub input_desc: Vec<cinput_desc>,
    pub headers: Vec<ckmer_file_header>,
    pub output_desc: coutput_desc,
    pub simple_output_desc: Vec<csimple_output_desc>,
    pub filtering_params: cfiltering_params,
    pub check_params: ccheck_params,
    pub transform_output_desc: Vec<ctransform_output_desc>,
    pub percent_progress: cpercent_progress,
    pub complex_tokens: Vec<Token>,
    pub complex_input: HashMap<String, u32>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CConfigMode {
    #[default]
    Undefined,
    Complex,
    Compare,
    Filter,
    SimpleSet,
    Transform,
    Info,
    Check,
}

#[doc = "Original function: CConfig::IsLittleEndian (KMC/kmc_tools/config.h:193)"]
pub fn cconfig_is_little_endian() -> bool {
    cfg!(target_endian = "little")
}

#[doc = "Original function: CConfig::IsSeparateThreadForMainProcessingNeeded (KMC/kmc_tools/config.h:199)"]
pub fn cconfig_is_separate_thread_for_main_processing_needed(config: &cconfig) -> bool {
    config.mode == CConfigMode::SimpleSet
        || config.mode == CConfigMode::Complex
        || config.mode == CConfigMode::Compare
}

#[doc = "Original function: CConfig::GetOperationName (KMC/kmc_tools/config.h:204)"]
pub fn cconfig_get_operation_name(config: &cconfig) -> String {
    match config.mode {
        CConfigMode::Undefined => "",
        CConfigMode::Complex => "complex",
        CConfigMode::Compare => "compare",
        CConfigMode::Filter => "filter",
        CConfigMode::SimpleSet => "simple",
        CConfigMode::Transform => "transform",
        CConfigMode::Check => "check",
        CConfigMode::Info => "",
    }
    .to_string()
}

#[doc = "Original class: CUsageDisplayer (KMC/kmc_tools/config.h:232)"]
#[derive(Clone, Debug, Default)]
pub struct cusage_displayer {
    pub name: String,
    pub is2_arg_oper: bool,
    pub is1_arg_oper: bool,
}

#[doc = "Original class: CGeneralUsageDisplayer (KMC/kmc_tools/config.h:268)"]
#[derive(Clone, Debug, Default)]
pub struct cgeneral_usage_displayer {
    pub base: cusage_displayer,
}

#[doc = "Original class: CSimpleOperationUsageDisplayer (KMC/kmc_tools/config.h:294)"]
#[derive(Clone, Debug, Default)]
pub struct csimple_operation_usage_displayer {
    pub base: cusage_displayer,
}

#[doc = "Original class: CTransformOperationUsageDisplayer (KMC/kmc_tools/config.h:338)"]
#[derive(Clone, Debug, Default)]
pub struct ctransform_operation_usage_displayer {
    pub base: cusage_displayer,
}

#[doc = "Original class: CComplexUsageDisplayer (KMC/kmc_tools/config.h:382)"]
#[derive(Clone, Debug, Default)]
pub struct ccomplex_usage_displayer {
    pub base: cusage_displayer,
}

#[doc = "Original class: CFilterUsageDisplayer (KMC/kmc_tools/config.h:432)"]
#[derive(Clone, Debug, Default)]
pub struct cfilter_usage_displayer {
    pub base: cusage_displayer,
}

#[doc = "Original class: CUsageDisplayerFactory (KMC/kmc_tools/config.h:462)"]
#[derive(Clone, Debug, Default)]
pub struct cusage_displayer_factory {
    pub mode: CConfigMode,
    pub selected: String,
}

#[doc = "Original function: CUsageDisplayer::CUsageDisplayer (KMC/kmc_tools/config.h:238)"]
pub fn cusage_displayer_cusage_displayer(name: &str) -> cusage_displayer {
    cusage_displayer {
        name: name.to_string(),
        is2_arg_oper: false,
        is1_arg_oper: false,
    }
}

#[doc = "Original function: CUsageDisplayer::Display2ArgGeneral (KMC/kmc_tools/config.h:239)"]
pub fn cusage_displayer_display2_arg_general(displayer: &cusage_displayer) -> String {
    format!(
        "The '{}' is two arguments' operation. General syntax:\n kmc_tools {} <input1 [input1_params]> <input2 [input2_params]> <output [output_params]>\n input1, input2 - paths to databases generated by KMC \n output\t\t  - path  to output database\n For each input there are additional parameters:\n  -ci<value> - exclude k-mers occurring less than <value> times \n  -cx<value> - exclude k-mers occurring more of than <value> times\n For output there are additional parameters:\n  -ci<value> - exclude k-mers occurring less than <value> times \n  -cx<value> - exclude k-mers occurring more of than <value> times\n  -cs<value> - maximal value of a counter\n",
        displayer.name, displayer.name
    )
}

#[doc = "Original function: CUsageDisplayer::Display1ArgGeneral (KMC/kmc_tools/config.h:253)"]
pub fn cusage_displayer_display1_arg_general(
    displayer: &cusage_displayer,
    output_params: bool,
) -> String {
    format!(
        " The '{}' is one argument operation. General syntax:\n kmc_tools {} <input> [input_params] <output> {}\n input - path to database generated by KMC \n For input there are additional parameters:\n  -ci<value> - exclude k-mers occurring less than <value> times \n  -cx<value> - exclude k-mers occurring more of than <value> times\n",
        displayer.name,
        displayer.name,
        if output_params { "[output_params]" } else { "" }
    )
}

#[doc = "Original function: CGeneralUsageDisplayer::CGeneralUsageDisplayer (KMC/kmc_tools/config.h:271)"]
pub fn cgeneral_usage_displayer_cgeneral_usage_displayer() -> cgeneral_usage_displayer {
    cgeneral_usage_displayer {
        base: cusage_displayer_cusage_displayer(""),
    }
}

#[doc = "Original function: CGeneralUsageDisplayer::Display (KMC/kmc_tools/config.h:274)"]
pub fn cgeneral_usage_displayer_display(_displayer: &cgeneral_usage_displayer) -> String {
    concat!(
        "kmc_tools ver. 3.2.4 (2024-02-09)\n",
        "Usage:\n kmc_tools [global parameters] <operation> [operation parameters]\n",
        "Available operations:\n",
        "  transform            - transforms single KMC's database\n",
        "  simple               - performs set operation on two KMC's databases\n",
        "  complex              - performs set operation on multiple KMC's databases\n",
        "  filter               - filter out reads with too small number of k-mers\n",
        " global parameters:\n",
        "  -t<value>            - total number of threads (default: no. of CPU cores)\n",
        "  -v                   - enable verbose mode (shows some information) (default: false)\n",
        "  -hp                  - hide percentage progress (default: false)\n",
        "Example:\n",
        "kmc_tools simple db1 -ci3 db2 -ci5 -cx300 union db1_union_db2 -ci10\n",
        "For detailed help of concrete operation type operation name without parameters:\n",
        "kmc_tools simple\n"
    )
    .to_string()
}

#[doc = "Original function: CSimpleOperationUsageDisplayer::CSimpleOperationUsageDisplayer (KMC/kmc_tools/config.h:297)"]
pub fn csimple_operation_usage_displayer_csimple_operation_usage_displayer(
) -> csimple_operation_usage_displayer {
    csimple_operation_usage_displayer {
        base: cusage_displayer_cusage_displayer("simple"),
    }
}

#[doc = "Original function: CSimpleOperationUsageDisplayer::Display (KMC/kmc_tools/config.h:298)"]
pub fn csimple_operation_usage_displayer_display(
    _displayer: &csimple_operation_usage_displayer,
) -> String {
    concat!(
        "simple operation performs set operation on two input KMC's databases\n",
        "General syntax:\n",
        "kmc_tools simple <input1 [input1_params]> <input2 [input2_params]> <oper1 output1 [output_params1]> [<oper2 output2 [output_params2]> ...]\n",
        "input1, input2                    - paths to databases generated by KMC\n",
        "oper1, oper2, ..., operN          - set operations to be performed on input1 and input2\n",
        "output1, output2, ..., outputN    - paths to output k-mer databases\n",
        " Available operations:\n",
        "  intersect                  - output database will contains only k-mers that are present in both input sets\n",
        "  union                      - output database will contains each k-mer present in any of input sets\n",
        "  kmers_subtract             - difference of input sets based on k-mers. \n",
        "                               Output database will contains only k-mers that are present in first input set but absent in the second one\n",
        "  counters_subtract          - difference of input sets based on k-mers and their counters (weaker version of kmers_subtract).\n",
        "                               Output database will contains all k-mers that are present in first input, \n",
        "                               beyond those for which counter operation will lead to remove (i.e. counter equal to 0 or negative number)\n",
        "  reverse_kmers_subtract     - same as kmers_subtract but treat input2 as first and input1 as second\n",
        "  reverse_counters_subtract  - same as counters_subtract but treat input2 as first and input1 as second\n",
        " For each input there are additional parameters:\n",
        "  -ci<value>  - exclude k-mers occurring less than <value> times \n",
        "  -cx<value>  - exclude k-mers occurring more of than <value> times\n",
        " For each output there are additional parameters:\n",
        "  -ci<value>  - exclude k-mers occurring less than <value> times \n",
        "  -cx<value>  - exclude k-mers occurring more of than <value> times\n",
        "  -cs<value>  - maximal value of a counter\n",
        "  -o<kmc|kff> - output in KMC or KFF format (default: kmc) \n",
        "  -oc<value>  - redefine counter calculation mode for equal k-mers\n",
        "    Available values : \n",
        "      min   - get lower value of a k-mer counter (default value for intersect operation)\n",
        "      max   - get upper value of a k-mer counter\n",
        "      sum   - get sum of counters from both databases\n",
        "      diff  - get difference between counters (default for counters_subtract operation)\n",
        "      left  - get counter from first database (input1)\n",
        "      right - get counter from second database (input2)\n",
        "Example:\n",
        "kmc_tools simple kmers1 -ci3 -cx70000 kmers2 union kmers1_kmers2_union -cs65536 -ocfirst intersect intersect_kmers1_kmers2 intersect intersect_max_kmers1_kmers2 -ocmax\n"
    )
    .to_string()
}

#[doc = "Original function: CTransformOperationUsageDisplayer::CTransformOperationUsageDisplayer (KMC/kmc_tools/config.h:341)"]
pub fn ctransform_operation_usage_displayer_ctransform_operation_usage_displayer(
) -> ctransform_operation_usage_displayer {
    ctransform_operation_usage_displayer {
        base: cusage_displayer_cusage_displayer("transform"),
    }
}

#[doc = "Original function: CTransformOperationUsageDisplayer::Display (KMC/kmc_tools/config.h:342)"]
pub fn ctransform_operation_usage_displayer_display(
    _displayer: &ctransform_operation_usage_displayer,
) -> String {
    concat!(
        "transform operation transforms single input database to output (text file or KMC database)\n",
        "General syntax:\n",
        "kmc_tools transform <input> [input_params] <oper1 [oper_params1] output1 [output_params1]> [<oper2 [oper_params2] output2 [output_params2]>...]\n",
        "input - path to database generated by KMC \n",
        "oper1, oper2, ..., operN          - transform operation name\n",
        "output1, output2, ..., outputN    - paths to output\n",
        " Available operations:\n",
        "  sort                       - converts database produced by KMC2.x to KMC1.x database format (which contains k-mers in sorted order)\n",
        "  reduce                     - exclude too rare and too frequent k-mers\n",
        "  compact                    - remove counters of k-mers\n",
        "  histogram                  - produce histogram of k-mers occurrences\n",
        "  dump                       - produce text dump of kmc database\n",
        "  set_counts <value>         - set all k-mer counts to specific value\n",
        " For input there are additional parameters:\n",
        "  -ci<value> - exclude k-mers occurring less than <value> times \n",
        "  -cx<value> - exclude k-mers occurring more of than <value> times\n",
        " For sort and reduce operations there are additional output_params:\n",
        "  -ci<value> - exclude k-mers occurring less than <value> times \n",
        "  -cx<value> - exclude k-mers occurring more of than <value> times\n",
        "  -cs<value> - maximal value of a counter\n",
        " For compact, reduce, set_counts and sort operations is an additional output_params:\n",
        "  -o<kmc|kff> - output in KMC or KFF format (default: kmc) \n",
        " For histogram operation there are additional output_params:\n",
        "  -ci<value> - minimum value of counter to be stored in the otput file\n",
        "  -cx<value> - maximum value of counter to be stored in the otput file\n",
        " For dump operation there are additional oper_params:\n",
        "  -s - sorted output\n",
        "Example:\n",
        "kmc_tools transform db reduce err_kmers -cx10 reduce valid_kmers -ci11 histogram histo.txt dump dump.txt\n"
    )
    .to_string()
}

#[doc = "Original function: CComplexUsageDisplayer::CComplexUsageDisplayer (KMC/kmc_tools/config.h:385)"]
pub fn ccomplex_usage_displayer_ccomplex_usage_displayer() -> ccomplex_usage_displayer {
    ccomplex_usage_displayer {
        base: cusage_displayer_cusage_displayer("complex"),
    }
}

#[doc = "Original function: CComplexUsageDisplayer::Display (KMC/kmc_tools/config.h:387)"]
pub fn ccomplex_usage_displayer_display(_displayer: &ccomplex_usage_displayer) -> String {
    concat!(
        "Complex operation allows one to define operations for more than 2 input k-mers sets. Command-line syntax:\n",
        "kmc_tools complex <operations_definition_file>\n",
        " operations_definition_file - path to file which define input sets and operations. It is text file with following syntax:\n",
        " ______________________________________________________________________________ \n",
        "|INPUT:                                                                        |\n",
        "|<input1>=<input1_db_path> [params]                                            |\n",
        "|<input2>=<input2_db_path> [params]                                            |\n",
        "|...                                                                           |\n",
        "|<inputN>=<inputN_db_path> [params]                                            |\n",
        "|OUTPUT:                                                                       |\n",
        "|<out_db>=<ref_input><oper[c_mode]><ref_input>[<oper[c_mode]><ref_input>[...]  |\n",
        "|[OUTPUT_PARAMS:                                                             __|\n",
        "|<output_params>]                                                           |  /\n",
        "|                                                                           | / \n",
        "|___________________________________________________________________________|/  \n",
        "input1, input2, ..., inputN - names of inputs used to define equation\n",
        "input1_db, input2_db_path, ..., inputN_db_path - paths to k-mers sets\n",
        "For each input there are additional parameters which can be set:\n",
        "  -ci<value> - exclude k-mers occurring less than <value> times \n",
        "  -cx<value> - exclude k-mers occurring more of than <value> times\n",
        "out_db_path - path to output database\n",
        "ref_input - one of input1, input2, ..., inputN\n",
        "oper - one of {*,-,~,+}, which refers to {intersect, kmers_subtract, counters_subtract, union}\n",
        "operator * has the highest priority. Other operators has equal priorities. Order of operations can be changed with parentheses\n",
        "for {*,~,+} it is possible to redefine counter calculation mode ([c_mode]). Available values: min, max, diff, sum, left, right (detailet description available in simple help message)\n",
        "output_params are:\n",
        "  -ci<value> - exclude k-mers occurring less than <value> times \n",
        "  -cx<value> - exclude k-mers occurring more of than <value> times\n",
        "  -cs<value> - maximal value of a counter\n",
        "Example:\n",
        " __________________________________________________________________ \n",
        "|INPUT:                                                            |\n",
        "|set1 = kmc_o1 -ci5                                                |\n",
        "|set2 = kmc_o2                                                     |\n",
        "|set3 = kmc_o3 -ci10 -cx100                                      __|\n",
        "|OUTPUT:                                                        |  /\n",
        "|result = (set3 + min set1) * right set2                        | / \n",
        "|_______________________________________________________________|/  \n"
    )
    .to_string()
}

#[doc = "Original function: CFilterUsageDisplayer::CFilterUsageDisplayer (KMC/kmc_tools/config.h:435)"]
pub fn cfilter_usage_displayer_cfilter_usage_displayer() -> cfilter_usage_displayer {
    cfilter_usage_displayer {
        base: cusage_displayer_cusage_displayer("filter"),
    }
}

#[doc = "Original function: CFilterUsageDisplayer::Display (KMC/kmc_tools/config.h:437)"]
pub fn cfilter_usage_displayer_display(displayer: &cfilter_usage_displayer) -> String {
    format!(
        " The '{}' is two arguments' operation. General syntax:\n kmc_tools {} [filter_params] <kmc_input_db> [kmc_input_db_params] <input_read_set> [input_read_set_params] <output_read_set> [output_read_set_params]\n filter_params:\n -t               - trim reads on first invalid k-mer instead of remove entirely\n -hm              - hard mask invalid k-mers in a read\n kmc_input_db     - path to database generated by KMC \n input_read_set   - path to input set of reads \n output_read_set  - path to output set of reads \n For k-mers' database there are additional parameters:\n  -ci<value> - exclude k-mers occurring less than <value> times \n  -cx<value> - exclude k-mers occurring more of than <value> times\n For input set of reads there are additional parameters:\n -ci<value> - remove reads containing less k-mers than value. It can be integer or floating number in range [0.0;1.0] (default: 2)\n -cx<value> - remove reads containing more k-mers than value. It can be integer or floating number in range [0.0;1.0] (default: 1e9)\n -f<a/q>    - input in FASTA format (-fa), FASTQ format (-fq); default: FASTQ\n For output set of reads there are additional parameters:\n -f<a/q>    - output in FASTA format (-fa), FASTQ format (-fq); default: same as input\nExample:\nkmc_tools filter kmc_db -ci3 input.fastq -ci0.5 -cx1.0 filtered.fastq\nkmc_tools filter kmc_db input.fastq -ci10 -cx100 filtered.fastq\n",
        displayer.base.name, displayer.base.name
    )
}

#[doc = "Original function: CUsageDisplayerFactory::CUsageDisplayerFactory (KMC/kmc_tools/config.h:466)"]
pub fn cusage_displayer_factory_cusage_displayer_factory(
    mode: CConfigMode,
) -> cusage_displayer_factory {
    let selected = match mode {
        CConfigMode::Complex => "complex",
        CConfigMode::Filter => "filter",
        CConfigMode::SimpleSet => "simple",
        CConfigMode::Transform => "transform",
        _ => "general",
    };
    cusage_displayer_factory {
        mode,
        selected: selected.to_string(),
    }
}

#[doc = "Original function: CUsageDisplayerFactory::GetUsageDisplayer (KMC/kmc_tools/config.h:493)"]
pub fn cusage_displayer_factory_get_usage_displayer(factory: &cusage_displayer_factory) -> String {
    match factory.selected.as_str() {
        "complex" => {
            ccomplex_usage_displayer_display(&ccomplex_usage_displayer_ccomplex_usage_displayer())
        }
        "filter" => {
            cfilter_usage_displayer_display(&cfilter_usage_displayer_cfilter_usage_displayer())
        }
        "simple" => csimple_operation_usage_displayer_display(
            &csimple_operation_usage_displayer_csimple_operation_usage_displayer(),
        ),
        "transform" => ctransform_operation_usage_displayer_display(
            &ctransform_operation_usage_displayer_ctransform_operation_usage_displayer(),
        ),
        _ => cgeneral_usage_displayer_display(&cgeneral_usage_displayer_cgeneral_usage_displayer()),
    }
}

#[doc = "Original class: CDbWriter (KMC/kmc_tools/db_writer.h:16)"]
#[derive(Debug, Default)]
#[expect(
    clippy::large_enum_variant,
    reason = "public by-value backend variants preserve the factory API and avoid extra allocation"
)]
pub enum cdb_writer_0a2b36d3 {
    #[default]
    Empty,
    Kmc1(ckmc1_db_writer),
    Kff(ckffdb_writer),
}

#[doc = "Original function: CDbWriter::Process (KMC/kmc_tools/db_writer.h:19)"]
pub fn cdb_writer_0a2b36d3_process(
    writer: &mut cdb_writer_0a2b36d3,
    bundle: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) -> Result<bool, String> {
    match writer {
        cdb_writer_0a2b36d3::Kmc1(writer) => ckmc1_db_writer_process(writer, bundle, progress),
        cdb_writer_0a2b36d3::Kff(writer) => ckffdb_writer_process(writer, bundle, progress),
        cdb_writer_0a2b36d3::Empty => {
            Err("CDbWriter::Process called without concrete writer".to_string())
        }
    }
}

#[doc = "Original function: CDbWriter::MultiOptputInit (KMC/kmc_tools/db_writer.h:20)"]
pub fn cdb_writer_0a2b36d3_multi_optput_init(
    writer: &mut cdb_writer_0a2b36d3,
) -> Result<(), String> {
    match writer {
        cdb_writer_0a2b36d3::Kmc1(writer) => ckmc1_db_writer_multi_optput_init(writer),
        cdb_writer_0a2b36d3::Kff(writer) => ckffdb_writer_multi_optput_init(writer),
        cdb_writer_0a2b36d3::Empty => {
            Err("CDbWriter::MultiOptputInit called without concrete writer".to_string())
        }
    }
}

#[doc = "Original function: CDbWriter::MultiOptputAddResultPart (KMC/kmc_tools/db_writer.h:21)"]
pub fn cdb_writer_0a2b36d3_multi_optput_add_result_part_output_bundle(
    writer: &mut cdb_writer_0a2b36d3,
    bundle: &mut coutput_bundle,
) -> Result<(), String> {
    match writer {
        cdb_writer_0a2b36d3::Kmc1(writer) => {
            ckmc1_db_writer_multi_optput_add_result_part_output_bundle(writer, bundle)
        }
        cdb_writer_0a2b36d3::Kff(writer) => {
            ckffdb_writer_multi_optput_add_result_part_output_bundle(writer, bundle)
        }
        cdb_writer_0a2b36d3::Empty => {
            Err("CDbWriter::MultiOptputAddResultPart called without concrete writer".to_string())
        }
    }
}

#[doc = "Original function: CDbWriter::MultiOptputAddResultPart (KMC/kmc_tools/db_writer.h:22)"]
pub fn cdb_writer_0a2b36d3_multi_optput_add_result_part_bundle(
    writer: &mut cdb_writer_0a2b36d3,
    bundle: &mut cbundle_27145af4,
) -> Result<(), String> {
    match writer {
        cdb_writer_0a2b36d3::Kmc1(writer) => {
            ckmc1_db_writer_multi_optput_add_result_part_bundle(writer, bundle)
        }
        cdb_writer_0a2b36d3::Kff(writer) => {
            ckffdb_writer_multi_optput_add_result_part_bundle(writer, bundle)
        }
        cdb_writer_0a2b36d3::Empty => {
            Err("CDbWriter::MultiOptputAddResultPart called without concrete writer".to_string())
        }
    }
}

#[doc = "Original function: CDbWriter::MultiOptputFinish (KMC/kmc_tools/db_writer.h:23)"]
pub fn cdb_writer_0a2b36d3_multi_optput_finish(
    writer: &mut cdb_writer_0a2b36d3,
) -> Result<(), String> {
    match writer {
        cdb_writer_0a2b36d3::Kmc1(writer) => ckmc1_db_writer_multi_optput_finish(writer),
        cdb_writer_0a2b36d3::Kff(writer) => ckffdb_writer_multi_optput_finish(writer),
        cdb_writer_0a2b36d3::Empty => {
            Err("CDbWriter::MultiOptputFinish called without concrete writer".to_string())
        }
    }
}

#[doc = "Original enum-like return: CInput<SIZE>* from db_reader_factory (KMC/kmc_tools/db_reader_factory.h:11)"]
#[derive(Clone, Debug)]
#[expect(
    clippy::large_enum_variant,
    reason = "public by-value backend variants preserve the factory API and avoid extra allocation"
)]
pub enum db_reader_factory_result {
    Kmc1(ckmc1_db_reader_cbf37d2f),
    Kmc2(ckmc2_db_reader),
    Kff(ckffdb_reader),
}

fn database_read_error(reader: &db_reader_factory_result) -> Option<String> {
    match reader {
        db_reader_factory_result::Kmc1(reader) => ckmc1_db_reader_error(reader).map(str::to_owned),
        db_reader_factory_result::Kmc2(reader) => reader
            .sorted
            .as_ref()
            .and_then(|sorted| sorted.source.suf_reader.worker.as_ref())
            .and_then(|worker| worker.error())
            .or_else(|| reader.sequential.as_ref()?.base.error.clone())
            .or_else(|| reader.counters_only.as_ref()?.base.error.clone()),
        db_reader_factory_result::Kff(reader) => reader
            .sorted
            .as_ref()
            .and_then(|sorted| sorted.source.block_reader.worker.as_ref())
            .and_then(|worker| worker.error())
            .or_else(|| reader.sequential.as_ref()?.error.clone()),
    }
}

#[doc = "Original function: db_reader_factory (KMC/kmc_tools/db_reader_factory.h:11)"]
pub fn db_reader_factory(
    header: &ckmer_file_header,
    input_desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
    kmer_db_open_mode: KmerDBOpenMode,
) -> Result<db_reader_factory_result, String> {
    match header.kmer_file_type {
        KmerFileType::Kmc1 => Ok(db_reader_factory_result::Kmc1(
            ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
                header,
                input_desc,
                percent_progress,
                kmer_db_open_mode,
            )?,
        )),
        KmerFileType::Kmc2 => Ok(db_reader_factory_result::Kmc2(
            ckmc2_db_reader_ckmc2_db_reader(
                header,
                input_desc,
                percent_progress,
                kmer_db_open_mode,
            )?,
        )),
        KmerFileType::Kff1 => Ok(db_reader_factory_result::Kff(ckffdb_reader_ckffdb_reader(
            header,
            input_desc,
            percent_progress,
            kmer_db_open_mode,
        )?)),
    }
}

#[doc = "Original function: db_writer_factory (KMC/kmc_tools/db_writer_factory.h:8)"]
pub fn db_writer_factory(
    output_desc: &coutput_desc,
    headers: &[ckmer_file_header],
) -> Result<cdb_writer_0a2b36d3, String> {
    let header = headers
        .first()
        .ok_or("Error: missing input database header")?;
    let both_strands = ckffdb_writer_canonical(headers);
    match output_desc.output_type {
        OutputType::Kmc1 => {
            let input_header = ckmer_file_header {
                lut_prefix_len: ckmc1_db_writer_calc_lut_prefix_len(headers),
                both_strands,
                ..header.clone()
            };
            Ok(cdb_writer_0a2b36d3::Kmc1(ckmc1_db_writer_ckmc1_db_writer(
                output_desc,
                &input_header,
            )))
        }
        OutputType::Kff1 => Ok(cdb_writer_0a2b36d3::Kff(ckffdb_writer_ckffdb_writer(
            output_desc,
            header.kmer_len,
            both_strands,
        )?)),
    }
}

#[doc = "Original class: CLoger (KMC/kmc_tools/develop.h:16)"]
#[derive(Clone, Debug, Default)]
pub struct cloger {
    pub operations: HashMap<String, HashMap<usize, Vec<f64>>>,
}

#[doc = "Original function: CLoger::GetLogger (KMC/kmc_tools/develop.h:21)"]
pub fn cloger_get_logger() -> cloger {
    cloger::default()
}

#[doc = "Original function: CLoger::add_to_operators_times (KMC/kmc_tools/develop.h:27)"]
pub fn cloger_add_to_operators_times(logger: &mut cloger, addr: usize, time: f64) {
    logger
        .operations
        .entry("operators_times".to_string())
        .or_default()
        .entry(addr)
        .or_default()
        .push(time);
}

#[doc = "Original function: CLoger::add_to_wait_for_inputdata (KMC/kmc_tools/develop.h:32)"]
pub fn cloger_add_to_wait_for_inputdata(logger: &mut cloger, addr: usize, time: f64) {
    logger
        .operations
        .entry("wait_for_input".to_string())
        .or_default()
        .entry(addr)
        .or_default()
        .push(time);
}

#[doc = "Original function: CLoger::log_operation (KMC/kmc_tools/develop.h:37)"]
pub fn cloger_log_operation(logger: &mut cloger, name: &str, addr: usize, time: f64) {
    logger
        .operations
        .entry(name.to_string())
        .or_default()
        .entry(addr)
        .or_default()
        .push(time);
}

#[doc = "Original function: CLoger::print_stats (KMC/kmc_tools/develop.h:42)"]
pub fn cloger_print_stats(logger: &cloger) -> String {
    let mut out = String::from("--operators_times--\n");
    let mut operations: Vec<_> = logger.operations.iter().collect();
    operations.sort_by(|a, b| a.0.cmp(b.0));
    for (name, by_addr) in operations {
        out.push_str("operation : -----------");
        out.push_str(name);
        out.push_str("-----------\n");
        let mut addrs: Vec<_> = by_addr.iter().collect();
        addrs.sort_by_key(|(addr, _)| *addr);
        for (addr, times) in addrs {
            out.push_str("operator at ");
            out.push_str(&addr.to_string());
            out.push('\n');
            let sum: f64 = times.iter().sum();
            out.push_str("time: ");
            out.push_str(&sum.to_string());
            out.push_str("\nmean: ");
            out.push_str(&(sum / times.len() as f64).to_string());
            out.push_str(", no of entries: ");
            out.push_str(&times.len().to_string());
            out.push('\n');
        }
    }
    out
}

#[doc = "Original class: CKMCDBForDump (KMC/kmc_tools/dump_writer.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcdbfor_dump {
    pub kmcdb: Option<db_reader_factory_result>,
    pub percent_progress: cpercent_progress,
    pub counter_size: u32,
}

#[doc = "Original function: CKMCDBForDump::CKMCDBForDump (KMC/kmc_tools/dump_writer.h:28)"]
pub fn ckmcdbfor_dump_ckmcdbfor_dump(
    header: &ckmer_file_header,
    input_desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
) -> Result<ckmcdbfor_dump, String> {
    Ok(ckmcdbfor_dump {
        kmcdb: Some(db_reader_factory(
            header,
            input_desc,
            percent_progress,
            KmerDBOpenMode::Sequential,
        )?),
        percent_progress: percent_progress.clone(),
        counter_size: header.counter_size,
    })
}

#[doc = "Original function: CKMCDBForDump::NextKmer (KMC/kmc_tools/dump_writer.h:30)"]
pub fn ckmcdbfor_dump_next_kmer(
    wrapper: &mut ckmcdbfor_dump,
    kmer: &mut String,
    counter: &mut u32,
) -> bool {
    match wrapper.kmcdb.as_mut() {
        Some(db_reader_factory_result::Kmc1(reader)) => {
            ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
                reader,
                kmer,
                counter,
                &mut wrapper.percent_progress,
            )
        }
        Some(db_reader_factory_result::Kmc2(reader)) => ckmc2_db_reader_next_kmer_sequential(
            reader,
            kmer,
            counter,
            &mut wrapper.percent_progress,
        ),
        Some(db_reader_factory_result::Kff(reader)) => {
            ckffdb_reader_next_kmer_sequential(reader, kmer, counter, &mut wrapper.percent_progress)
        }
        None => false,
    }
}

#[doc = "Original class: CKMCDBForDump (KMC/kmc_tools/dump_writer.h:39)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcdbfor_dump_4193fd4a {
    pub kmcdb: ckmc2_db_reader,
    pub bundle: cbundle_27145af4,
    pub percent_progress: cpercent_progress,
    pub counter_size: u32,
}

#[doc = "Original function: CKMCDBForDump::CKMCDBForDump (KMC/kmc_tools/dump_writer.h:44)"]
pub fn ckmcdbfor_dump_4193fd4a_ckmcdbfor_dump(
    header: &ckmer_file_header,
    input_desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
) -> Result<ckmcdbfor_dump_4193fd4a, String> {
    Ok(ckmcdbfor_dump_4193fd4a {
        kmcdb: ckmc2_db_reader_ckmc2_db_reader(
            header,
            input_desc,
            percent_progress,
            KmerDBOpenMode::Sorted,
        )?,
        bundle: cbundle_cbundle(4096),
        percent_progress: percent_progress.clone(),
        counter_size: header.counter_size,
    })
}

#[doc = "Original function: CKMCDBForDump::NextKmer (KMC/kmc_tools/dump_writer.h:48)"]
pub fn ckmcdbfor_dump_4193fd4a_next_kmer(
    wrapper: &mut ckmcdbfor_dump_4193fd4a,
    kmer: &mut String,
    counter: &mut u32,
) -> bool {
    if cbundle_empty(&wrapper.bundle) && !wrapper.kmcdb.finished {
        ckmc2_db_reader_next_bundle(
            &mut wrapper.kmcdb,
            &mut wrapper.bundle,
            &mut wrapper.percent_progress,
        );
    }
    if !cbundle_finished(&mut wrapper.bundle, &mut wrapper.percent_progress) {
        *kmer = cbundle_top_kmer(&wrapper.bundle)
            .unwrap_or_default()
            .to_string();
        *counter = cbundle_top_counter(&wrapper.bundle).unwrap_or_default();
        cbundle_pop(&mut wrapper.bundle);
        true
    } else {
        false
    }
}

#[doc = "Original class: CDumpWriterBase (KMC/kmc_tools/dump_writer.h:61)"]
#[derive(Debug, Default)]
pub struct cdump_writer_base {
    pub file_src: String,
    pub cutoff_max: u64,
    pub cutoff_min: u32,
    pub counter_max: u32,
    pub kmer_len: u32,
    pub kmer_bytes: u32,
    pub in_first_byte: u32,
    pub opt: dump_opt,
    pub buf: String,
    pub file: Option<File>,
    pub finished: bool,
}

#[doc = "Original struct: DumpOpt (KMC/kmc_tools/dump_writer.h:82)"]
#[derive(Clone, Debug, Default)]
pub struct dump_opt {
    pub opt_acgt: Vec<char>,
    pub encoding: u8,
}

#[doc = "Original class: CDumpWriter (KMC/kmc_tools/dump_writer.h:200)"]
#[derive(Debug, Default)]
pub struct cdump_writer {
    pub base: cdump_writer_base,
    pub kmcdb: ckmcdbfor_dump,
}

#[doc = "Original function: CDumpWriter::CDumpWriter (KMC/kmc_tools/dump_writer.h:205)"]
pub fn cdump_writer_cdump_writer(
    kmcdb: ckmcdbfor_dump,
    output_desc: &coutput_desc,
    header: &ckmer_file_header,
) -> cdump_writer {
    cdump_writer {
        base: cdump_writer_base_cdump_writer_base(
            output_desc.file_src.clone(),
            output_desc.cutoff_max,
            output_desc.cutoff_min,
            output_desc.counter_max,
            header.kmer_len,
            cdump_writer_base_get_encoding(header),
        ),
        kmcdb,
    }
}

#[doc = "Original function: CDumpWriter::Process (KMC/kmc_tools/dump_writer.h:212)"]
pub fn cdump_writer_process(writer: &mut cdump_writer) -> Result<bool, String> {
    let mut kmer = String::new();
    let mut counter = 0;
    cdump_writer_base_init(&mut writer.base)?;
    while ckmcdbfor_dump_next_kmer(&mut writer.kmcdb, &mut kmer, &mut counter) {
        cdump_writer_base_process_kmer(
            &mut writer.base,
            &kmer,
            counter,
            writer.kmcdb.counter_size,
        )?;
    }
    if let Some(error) = writer.kmcdb.kmcdb.as_ref().and_then(database_read_error) {
        return Err(error);
    }
    cdump_writer_base_finish(&mut writer.base)?;
    Ok(true)
}

#[doc = "Original class: CDumpWriterForTransform (KMC/kmc_tools/dump_writer.h:226)"]
#[derive(Debug, Default)]
pub struct cdump_writer_for_transform {
    pub base: cdump_writer_base,
}

#[doc = "Original function: CDumpWriterBase::DumpOpt::DumpOpt (KMC/kmc_tools/dump_writer.h:85)"]
pub fn dump_opt_dump_opt(encoding: u8) -> dump_opt {
    let mut codes = ['A'; 4];
    codes[((encoding >> 6) & 3) as usize] = 'A';
    codes[((encoding >> 4) & 3) as usize] = 'C';
    codes[((encoding >> 2) & 3) as usize] = 'G';
    codes[(encoding & 3) as usize] = 'T';
    let mut opt_acgt = Vec::with_capacity(1024);
    for kmer in 0u16..=255 {
        let kmer = kmer as u8;
        opt_acgt.push(codes[((kmer >> 6) & 3) as usize]);
        opt_acgt.push(codes[((kmer >> 4) & 3) as usize]);
        opt_acgt.push(codes[((kmer >> 2) & 3) as usize]);
        opt_acgt.push(codes[(kmer & 3) as usize]);
    }
    dump_opt { opt_acgt, encoding }
}

#[doc = "Original function: CDumpWriterBase::kmerToStr (KMC/kmc_tools/dump_writer.h:104)"]
pub fn cdump_writer_base_kmer_to_str(writer: &cdump_writer_base, kmer_bytes: &[u8]) -> String {
    if writer.kmer_bytes == 0
        || writer.kmer_bytes as usize > kmer_bytes.len()
        || writer.in_first_byte > 4
    {
        return String::new();
    }
    let mut kmer_str = String::new();
    let first_idx = writer.kmer_bytes.saturating_sub(1) as usize;
    let first = kmer_bytes.get(first_idx).copied().unwrap_or(0);
    let end = 4 * first as usize + 4;
    for base in end - writer.in_first_byte as usize..end {
        if let Some(ch) = writer.opt.opt_acgt.get(base) {
            kmer_str.push(*ch);
        }
    }
    for pos in (0..first_idx).rev() {
        let base = 4 * kmer_bytes[pos] as usize;
        for i in 0..4 {
            if let Some(ch) = writer.opt.opt_acgt.get(base + i) {
                kmer_str.push(*ch);
            }
        }
    }
    kmer_str
}

#[doc = "Original function: CDumpWriterBase::Init (KMC/kmc_tools/dump_writer.h:129)"]
pub fn cdump_writer_base_init(writer: &mut cdump_writer_base) -> Result<(), String> {
    let file = File::create(&writer.file_src)
        .map_err(|_| format!("Error: cannot open file: {}", writer.file_src))?;
    writer.file = Some(file);
    writer.buf.clear();
    writer.buf.reserve(DUMP_BUF_SIZE);
    writer.finished = false;
    Ok(())
}

#[doc = "Original function: CDumpWriterBase::ProcessKmer (KMC/kmc_tools/dump_writer.h:136)"]
pub fn cdump_writer_base_process_kmer(
    writer: &mut cdump_writer_base,
    kmer: &str,
    counter: u32,
    counter_size: u32,
) -> Result<(), String> {
    cdump_writer_base_process_record(writer, counter, counter_size, |writer| {
        if writer.opt.encoding == 0b0001_1011 {
            writer.buf.push_str(kmer);
        } else {
            writer.buf.extend(kmer.bytes().map(|base| {
                let code = match base {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    _ => 3,
                };
                writer.opt.opt_acgt[4 * code + 3]
            }));
        }
    })
}

// One-byte counters are common. Include the delimiters to append the
// complete suffix in a single copy without formatting or revalidating UTF-8.
fn small_count_rows() -> &'static [String; 256] {
    static ROWS: std::sync::OnceLock<[String; 256]> = std::sync::OnceLock::new();
    ROWS.get_or_init(|| std::array::from_fn(|i| format!("\t{i}\n")))
}

fn cdump_writer_base_process_record(
    writer: &mut cdump_writer_base,
    counter: u32,
    counter_size: u32,
    append_kmer: impl FnOnce(&mut cdump_writer_base),
) -> Result<(), String> {
    const OVERHEAD_SIZE: usize = 1000;
    if counter_size == 0 || (counter >= writer.cutoff_min && counter as u64 <= writer.cutoff_max) {
        let counter = counter.min(writer.counter_max);
        append_kmer(writer);
        if let Some(suffix) = small_count_rows().get(counter as usize) {
            writer.buf.push_str(suffix);
        } else {
            writer.buf.push('\t');
            let mut count_buf = [0; 20];
            let count_len =
                cnumeric_conversions::int2_pchar_into(u64::from(counter), &mut count_buf);
            writer
                .buf
                .push_str(std::str::from_utf8(&count_buf[..count_len]).unwrap());
            writer.buf.push('\n');
        }
        if writer.buf.len() + OVERHEAD_SIZE > DUMP_BUF_SIZE {
            writer
                .file
                .as_mut()
                .ok_or("Dump writer is closed")?
                .write_all(writer.buf.as_bytes())
                .map_err(|err| err.to_string())?;
            writer.buf.clear();
        }
    }
    Ok(())
}

#[doc = "Original function: CDumpWriterBase::Finish (KMC/kmc_tools/dump_writer.h:158)"]
pub fn cdump_writer_base_finish(writer: &mut cdump_writer_base) -> Result<(), String> {
    let mut file = writer.file.take().ok_or("Dump writer is closed")?;
    file.write_all(writer.buf.as_bytes())
        .map_err(|err| err.to_string())?;
    writer.buf.clear();
    writer.finished = true;
    Ok(())
}

#[doc = "Original function: CDumpWriterBase::get_encoding (KMC/kmc_tools/dump_writer.h:172)"]
pub fn cdump_writer_base_get_encoding(header: &ckmer_file_header) -> u8 {
    if header.kmer_file_type == KmerFileType::Kff1 {
        header.kff_file_struct.encoding
    } else {
        0b0001_1011
    }
}

#[doc = "Original function: CDumpWriterBase::CDumpWriterBase (KMC/kmc_tools/dump_writer.h:180)"]
pub fn cdump_writer_base_cdump_writer_base(
    file_src: String,
    cutoff_max: u64,
    cutoff_min: u32,
    counter_max: u32,
    kmer_len: u32,
    encoding: u8,
) -> cdump_writer_base {
    let kmer_bytes = kmer_len.div_ceil(4);
    let mut in_first_byte = kmer_len % 4;
    if in_first_byte == 0 {
        in_first_byte = 4;
    }
    cdump_writer_base {
        file_src,
        cutoff_max,
        cutoff_min,
        counter_max,
        kmer_len,
        kmer_bytes,
        in_first_byte,
        opt: dump_opt_dump_opt(encoding),
        buf: String::new(),
        file: None,
        finished: false,
    }
}

#[doc = "Original function: CDumpWriterForTransform::CDumpWriterForTransform (KMC/kmc_tools/dump_writer.h:229)"]
pub fn cdump_writer_for_transform_cdump_writer_for_transform(
    output_desc: &ctransform_output_desc,
    header: &ckmer_file_header,
) -> cdump_writer_for_transform {
    cdump_writer_for_transform {
        base: cdump_writer_base_cdump_writer_base(
            output_desc.file_src.clone(),
            output_desc.cutoff_max,
            output_desc.cutoff_min,
            output_desc.counter_max,
            header.kmer_len,
            cdump_writer_base_get_encoding(header),
        ),
    }
}

#[doc = "Original function: CDumpWriterForTransform::Init (KMC/kmc_tools/dump_writer.h:236)"]
pub fn cdump_writer_for_transform_init(
    writer: &mut cdump_writer_for_transform,
) -> Result<(), String> {
    cdump_writer_base_init(&mut writer.base)
}

#[doc = "Original function: CDumpWriterForTransform::PutKmer (KMC/kmc_tools/dump_writer.h:242)"]
pub fn cdump_writer_for_transform_put_kmer(
    writer: &mut cdump_writer_for_transform,
    kmer: &str,
    counter: u32,
    counter_size: u32,
) -> Result<(), String> {
    cdump_writer_base_process_kmer(&mut writer.base, kmer, counter, counter_size)
}

#[doc = "Original function: CDumpWriterForTransform::Finish (KMC/kmc_tools/dump_writer.h:246)"]
pub fn cdump_writer_for_transform_finish(
    writer: &mut cdump_writer_for_transform,
) -> Result<(), String> {
    cdump_writer_base_finish(&mut writer.base)
}

#[doc = "Original class: CExpressionNode (KMC/kmc_tools/expression_node.h:26)"]
#[derive(Clone, Debug, Default)]
pub struct cexpression_node {
    pub kind: ExpressionNodeKind,
    pub left: Option<Box<cexpression_node>>,
    pub right: Option<Box<cexpression_node>>,
    pub counter_op_type: CounterOpType,
    pub desc_pos: Option<u32>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExpressionNodeKind {
    #[default]
    Empty,
    Input,
    Union,
    KmersSubtract,
    CountersSubtract,
    Intersection,
}

#[doc = "Original class: COperNode (KMC/kmc_tools/expression_node.h:94)"]
#[derive(Clone, Debug, Default)]
pub struct coper_node {
    pub base: cexpression_node,
    pub counter_op_type: CounterOpType,
}

#[doc = "Original class: CUnionNode (KMC/kmc_tools/expression_node.h:112)"]
#[derive(Clone, Debug, Default)]
pub struct cunion_node {
    pub base: coper_node,
}

#[doc = "Original class: CKmersSubtractionNode (KMC/kmc_tools/expression_node.h:134)"]
#[derive(Clone, Debug, Default)]
pub struct ckmers_subtraction_node {
    pub base: coper_node,
}

#[doc = "Original class: CCountersSubtractionNode (KMC/kmc_tools/expression_node.h:153)"]
#[derive(Clone, Debug, Default)]
pub struct ccounters_subtraction_node {
    pub base: coper_node,
}

#[doc = "Original class: CIntersectionNode (KMC/kmc_tools/expression_node.h:174)"]
#[derive(Clone, Debug, Default)]
pub struct cintersection_node {
    pub base: coper_node,
}

#[doc = "Original class: CInputNode (KMC/kmc_tools/expression_node.h:196)"]
#[derive(Clone, Debug, Default)]
pub struct cinput_node {
    pub base: cexpression_node,
    pub desc_pos: u32,
}

#[doc = "Original function: CExpressionNode::CExpressionNode (KMC/kmc_tools/expression_node.h:31)"]
pub fn cexpression_node_cexpression_node() -> cexpression_node {
    cexpression_node::default()
}

#[doc = "Original function: CExpressionNode::GetLeftChild (KMC/kmc_tools/expression_node.h:36)"]
pub fn cexpression_node_get_left_child(node: &cexpression_node) -> Option<&cexpression_node> {
    node.left.as_deref()
}

#[doc = "Original function: CExpressionNode::GetRightChild (KMC/kmc_tools/expression_node.h:40)"]
pub fn cexpression_node_get_right_child(node: &cexpression_node) -> Option<&cexpression_node> {
    node.right.as_deref()
}

#[doc = "Original function: CExpressionNode::AddLeftChild (KMC/kmc_tools/expression_node.h:47)"]
pub fn cexpression_node_add_left_child(node: &mut cexpression_node, child: cexpression_node) {
    node.left = Some(Box::new(child));
}

#[doc = "Original function: CExpressionNode::AddRightChild (KMC/kmc_tools/expression_node.h:59)"]
pub fn cexpression_node_add_right_child(node: &mut cexpression_node, child: cexpression_node) {
    node.right = Some(Box::new(child));
}

#[doc = "Original function: CExpressionNode::~CExpressionNode (KMC/kmc_tools/expression_node.h:80)"]
pub fn cexpression_node_destructor_cexpression_node(_node: cexpression_node) {}

#[doc = "Original function: COperNode::COperNode (KMC/kmc_tools/expression_node.h:99)"]
pub fn coper_node_coper_node(counter_op_type: CounterOpType) -> coper_node {
    coper_node {
        base: cexpression_node {
            counter_op_type,
            ..cexpression_node::default()
        },
        counter_op_type,
    }
}

#[doc = "Original function: COperNode::SetCounterOpType (KMC/kmc_tools/expression_node.h:103)"]
pub fn coper_node_set_counter_op_type(node: &mut coper_node, counter_op_type: CounterOpType) {
    node.counter_op_type = counter_op_type;
    node.base.counter_op_type = counter_op_type;
}

#[doc = "Original function: CUnionNode::CUnionNode (KMC/kmc_tools/expression_node.h:116)"]
pub fn cunion_node_cunion_node() -> cunion_node {
    let mut base = coper_node_coper_node(CounterOpType::Sum);
    base.base.kind = ExpressionNodeKind::Union;
    cunion_node { base }
}

#[doc = "Original function: CUnionNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:118)"]
pub fn cunion_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    let left =
        cexpression_node_get_left_child(node).ok_or("Error: malformed complex expression")?;
    let right =
        cexpression_node_get_right_child(node).ok_or("Error: malformed complex expression")?;
    let input1 = cexpression_node_get_execution_root(left, config, progress)?;
    let input2 = cexpression_node_get_execution_root(right, config, progress)?;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    let operation = cunion_cunion(input1, input2, node.counter_op_type);
    bundle.input = Some(Box::new(cinput::Union(operation)));
    Ok(bundle)
}

#[doc = "Original function: CKmersSubtractionNode::CKmersSubtractionNode (KMC/kmc_tools/expression_node.h:138)"]
pub fn ckmers_subtraction_node_ckmers_subtraction_node() -> ckmers_subtraction_node {
    let mut base = coper_node_coper_node(CounterOpType::None);
    base.base.kind = ExpressionNodeKind::KmersSubtract;
    ckmers_subtraction_node { base }
}

#[doc = "Original function: CKmersSubtractionNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:140)"]
pub fn ckmers_subtraction_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    let left =
        cexpression_node_get_left_child(node).ok_or("Error: malformed complex expression")?;
    let right =
        cexpression_node_get_right_child(node).ok_or("Error: malformed complex expression")?;
    let input1 = cexpression_node_get_execution_root(left, config, progress)?;
    let input2 = cexpression_node_get_execution_root(right, config, progress)?;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    let operation = ckmers_subtract_ckmers_subtract(input1, input2);
    bundle.input = Some(Box::new(cinput::KmersSubtract(operation)));
    Ok(bundle)
}

#[doc = "Original function: CCountersSubtractionNode::CCountersSubtractionNode (KMC/kmc_tools/expression_node.h:157)"]
pub fn ccounters_subtraction_node_ccounters_subtraction_node() -> ccounters_subtraction_node {
    let mut base = coper_node_coper_node(CounterOpType::Diff);
    base.base.kind = ExpressionNodeKind::CountersSubtract;
    ccounters_subtraction_node { base }
}

#[doc = "Original function: CCountersSubtractionNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:160)"]
pub fn ccounters_subtraction_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    let left =
        cexpression_node_get_left_child(node).ok_or("Error: malformed complex expression")?;
    let right =
        cexpression_node_get_right_child(node).ok_or("Error: malformed complex expression")?;
    let input1 = cexpression_node_get_execution_root(left, config, progress)?;
    let input2 = cexpression_node_get_execution_root(right, config, progress)?;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    let operation = ccounters_subtract_ccounters_subtract(input1, input2, node.counter_op_type);
    bundle.input = Some(Box::new(cinput::CountersSubtract(operation)));
    Ok(bundle)
}

#[doc = "Original function: CIntersectionNode::CIntersectionNode (KMC/kmc_tools/expression_node.h:179)"]
pub fn cintersection_node_cintersection_node() -> cintersection_node {
    let mut base = coper_node_coper_node(CounterOpType::Min);
    base.base.kind = ExpressionNodeKind::Intersection;
    cintersection_node { base }
}

#[doc = "Original function: CIntersectionNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:181)"]
pub fn cintersection_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    let left =
        cexpression_node_get_left_child(node).ok_or("Error: malformed complex expression")?;
    let right =
        cexpression_node_get_right_child(node).ok_or("Error: malformed complex expression")?;
    let input1 = cexpression_node_get_execution_root(left, config, progress)?;
    let input2 = cexpression_node_get_execution_root(right, config, progress)?;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    let operation = cintersection_cintersection(input1, input2, node.counter_op_type);
    bundle.input = Some(Box::new(cinput::Intersection(operation)));
    Ok(bundle)
}

#[doc = "Original function: CInputNode::CInputNode (KMC/kmc_tools/expression_node.h:201)"]
pub fn cinput_node_cinput_node(desc_pos: u32) -> cinput_node {
    cinput_node {
        base: cexpression_node {
            kind: ExpressionNodeKind::Input,
            desc_pos: Some(desc_pos),
            ..cexpression_node::default()
        },
        desc_pos,
    }
}

#[doc = "Original function: CInputNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:203)"]
pub fn cinput_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    let pos = node
        .desc_pos
        .ok_or("Error: missing complex input descriptor")? as usize;
    let input = config
        .input_desc
        .get(pos)
        .ok_or("Error: missing complex input descriptor")?;
    let header = config
        .headers
        .get(pos)
        .ok_or("Error: missing complex input database header")?;
    let source = db_reader_factory(header, input, progress, KmerDBOpenMode::Sorted)?;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    bundle.input = Some(Box::new(cinput::Database(source)));
    Ok(bundle)
}

#[doc = "Original function: CExpressionNode::GetExecutionRoot (KMC/kmc_tools/expression_node.h:45)"]
pub fn cexpression_node_get_execution_root(
    node: &cexpression_node,
    config: &cconfig,
    progress: &mut cpercent_progress,
) -> Result<cbundle_27145af4, String> {
    match node.kind {
        ExpressionNodeKind::Input => cinput_node_get_execution_root(node, config, progress),
        ExpressionNodeKind::Union => cunion_node_get_execution_root(node, config, progress),
        ExpressionNodeKind::KmersSubtract => {
            ckmers_subtraction_node_get_execution_root(node, config, progress)
        }
        ExpressionNodeKind::CountersSubtract => {
            ccounters_subtraction_node_get_execution_root(node, config, progress)
        }
        ExpressionNodeKind::Intersection => {
            cintersection_node_get_execution_root(node, config, progress)
        }
        ExpressionNodeKind::Empty => Err("Error: malformed complex expression".to_string()),
    }
}

#[doc = "Original class: FastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:379)"]
#[derive(Clone, Debug, Default)]
pub struct fastq_to_fastq_helper {}

#[doc = "Original class: FastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:408)"]
#[derive(Clone, Debug, Default)]
pub struct fastq_to_fasta_helper {}

#[doc = "Original class: FastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:435)"]
#[derive(Clone, Debug, Default)]
pub struct fasta_to_fasta_helper {}

#[doc = "Original class: TrimFastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:462)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fastq_to_fastq_helper {}

#[doc = "Original class: TrimFastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:499)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fastq_to_fasta_helper {}

#[doc = "Original class: TrimFastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:533)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fasta_to_fasta_helper {}

#[doc = "Original class: HardMaskFastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:563)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fastq_to_fastq_helper {}

#[doc = "Original class: HardMaskFastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:597)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fastq_to_fasta_helper {}

#[doc = "Original class: HardMaskFastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:625)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fasta_to_fasta_helper {}

#[doc = "Original class: CFastqFilter (KMC/kmc_tools/fastq_filter.h:22)"]
#[derive(Clone, Debug, Default)]
pub struct cfastq_filter {
    pub mode: FilterMode,
    pub input_file_type: FilteringFileType,
    pub output_file_type: FilteringFileType,
    pub input_parts: Vec<Vec<u8>>,
    pub filtered_parts: Vec<Vec<u8>>,
    pub output_part_size: u64,
    pub input_part: Vec<u8>,
    pub input_part_size: u64,
    pub input_part_pos: u64,
    pub output_part: Vec<u8>,
    pub output_part_pos: u64,
    pub counters: Vec<u32>,
    pub read: String,
    pub seq_desc: seq_desc,
    pub trim_len: u32,
    pub use_float_value: bool,
    pub f_max_kmers: f32,
    pub f_min_kmers: f32,
    pub n_max_kmers: u32,
    pub n_min_kmers: u32,
    pub kmer_len: u32,
    pub kmc_api: Option<Arc<ckff_and_kmcrandom_access>>,
    pub counter_lookup: HashMap<String, Vec<u32>>,
    pub completed: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct seq_desc {
    pub read_header_start: u64,
    pub read_header_end: u64,
    pub read_start: u64,
    pub read_end: u64,
    pub quality_header_start: u64,
    pub quality_header_end: u64,
    pub quality_start: u64,
    pub quality_end: u64,
    pub end: u64,
}

#[doc = "Original class: FastqToFastqHelper (KMC/kmc_tools/fastq_filter.h:78)"]
#[derive(Clone, Debug, Default)]
pub struct fastq_to_fastq_helper_95174756 {}

#[doc = "Original class: FastqToFastaHelper (KMC/kmc_tools/fastq_filter.h:79)"]
#[derive(Clone, Debug, Default)]
pub struct fastq_to_fasta_helper_fb2451c6 {}

#[doc = "Original class: FastaToFastaHelper (KMC/kmc_tools/fastq_filter.h:80)"]
#[derive(Clone, Debug, Default)]
pub struct fasta_to_fasta_helper_11acb406 {}

#[doc = "Original class: TrimFastqToFastqHelper (KMC/kmc_tools/fastq_filter.h:82)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fastq_to_fastq_helper_21ecefd1 {}

#[doc = "Original class: TrimFastqToFastaHelper (KMC/kmc_tools/fastq_filter.h:83)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fastq_to_fasta_helper_efe0ce02 {}

#[doc = "Original class: TrimFastaToFastaHelper (KMC/kmc_tools/fastq_filter.h:84)"]
#[derive(Clone, Debug, Default)]
pub struct trim_fasta_to_fasta_helper_4eecbfa0 {}

#[doc = "Original class: HardMaskFastqToFastqHelper (KMC/kmc_tools/fastq_filter.h:86)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fastq_to_fastq_helper_ab476025 {}

#[doc = "Original class: HardMaskFastqToFastaHelper (KMC/kmc_tools/fastq_filter.h:87)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fastq_to_fasta_helper_a77c170c {}

#[doc = "Original class: HardMaskFastaToFastaHelper (KMC/kmc_tools/fastq_filter.h:88)"]
#[derive(Clone, Debug, Default)]
pub struct hard_mask_fasta_to_fasta_helper_e83d9e7d {}

#[doc = "Original class: CWFastqFilter (KMC/kmc_tools/fastq_filter.h:95)"]
#[derive(Clone, Debug, Default)]
pub struct cwfastq_filter {
    pub filter: Option<cfastq_filter>,
}

#[derive(Debug)]
enum FastqInput {
    Plain(BufReader<File>),
    Gzip(Box<flate2::read::MultiGzDecoder<BufReader<File>>>),
}

impl Read for FastqInput {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self {
            Self::Plain(file) => file.read(buf),
            Self::Gzip(file) => file.read(buf),
        }
    }
}

#[doc = "Original class: CFastqReader (KMC/kmc_tools/fastq_reader.h:28)"]
#[derive(Debug, Default)]
pub struct cfastq_reader {
    pub input_file_name: String,
    pub file_type: FilteringFileType,
    pub kmer_len: i32,
    pub mode: FastqReaderMode,
    pub part_size: u64,
    pub part: Vec<u8>,
    pub part_filled: u64,
    pub gzip_buffer_size: u32,
    pub opened: bool,
    pub cursor: usize,
    pub data: Vec<u8>,
    input: Option<FastqInput>,
    end_reached: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FastqReaderMode {
    #[default]
    Plain,
    Gzip,
}

#[doc = "Original class: CWFastqReader (KMC/kmc_tools/fastq_reader.h:70)"]
#[derive(Clone, Debug, Default)]
pub struct cwfastq_reader {
    pub file_name: String,
    pub part_size: u64,
    pub input_files: Vec<String>,
    pub file_type: FilteringFileType,
    pub gzip_buffer_size: u32,
    pub kmer_len: i32,
    pub parts: Vec<Vec<u8>>,
    pub errors: Vec<String>,
    pub completed: bool,
}

#[doc = "Original class: CFastqWriter (KMC/kmc_tools/fastq_writer.h:22)"]
#[derive(Clone, Debug, Default)]
pub struct cfastq_writer {
    pub output_src: String,
    pub filtered_parts: Vec<Vec<u8>>,
}

#[doc = "Original class: CWFastqWriter (KMC/kmc_tools/fastq_writer.h:35)"]
#[derive(Clone, Debug, Default)]
pub struct cwfastq_writer {
    pub writer: cfastq_writer,
}

#[doc = "Original class: CHistogramWriterBase (KMC/kmc_tools/histogram_writer.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct chistogram_writer_base {
    pub file_src: String,
    pub cutoff_max: u32,
    pub cutoff_min: u32,
    pub counters: Vec<u64>,
    sparse_counters: HashMap<u32, u64>,
    pub finished: bool,
}

#[doc = "Original class: CHistogramWriter (KMC/kmc_tools/histogram_writer.h:59)"]
#[derive(Clone, Debug, Default)]
pub struct chistogram_writer {}

#[doc = "Original class: CHistogramWriterForTransform (KMC/kmc_tools/histogram_writer.h:84)"]
#[derive(Clone, Debug, Default)]
pub struct chistogram_writer_for_transform {
    pub base: chistogram_writer_base,
}

#[doc = "Original function: CHistogramWriterBase::Init (KMC/kmc_tools/histogram_writer.h:28)"]
pub fn chistogram_writer_base_init(writer: &mut chistogram_writer_base) {
    writer.counters.clear();
    writer.sparse_counters.clear();
    // A large cutoff can include billions of empty buckets. Store only
    // the counters seen in that case.
    const MAX_DENSE_COUNTER: u32 = 1 << 20;
    if writer.cutoff_max <= MAX_DENSE_COUNTER {
        writer.counters.resize(writer.cutoff_max as usize + 1, 0);
    }
    writer.finished = false;
}

#[doc = "Original function: CHistogramWriterBase::ProcessCounter (KMC/kmc_tools/histogram_writer.h:33)"]
pub fn chistogram_writer_base_process_counter(writer: &mut chistogram_writer_base, counter: u32) {
    if counter >= writer.cutoff_min && counter <= writer.cutoff_max {
        let total = if writer.counters.is_empty() {
            writer.sparse_counters.entry(counter).or_default()
        } else {
            &mut writer.counters[counter as usize]
        };
        *total = total.wrapping_add(1);
    }
}

#[doc = "Original function: CHistogramWriterBase::Finish (KMC/kmc_tools/histogram_writer.h:37)"]
pub fn chistogram_writer_base_finish(writer: &mut chistogram_writer_base) -> Result<(), String> {
    let file = File::create(&writer.file_src)
        .map_err(|_| format!("Error: cannot open file: {}", writer.file_src))?;
    let mut file = BufWriter::new(file);
    for i in writer.cutoff_min..=writer.cutoff_max {
        let total = if writer.counters.is_empty() {
            writer.sparse_counters.get(&i).copied().unwrap_or_default()
        } else {
            writer.counters[i as usize]
        };
        writeln!(file, "{i}\t{total}").map_err(|error| error.to_string())?;
    }
    file.flush().map_err(|error| error.to_string())?;
    writer.finished = true;
    Ok(())
}

#[doc = "Original function: CHistogramWriterBase::CHistogramWriterBase (KMC/kmc_tools/histogram_writer.h:51)"]
pub fn chistogram_writer_base_chistogram_writer_base(
    file_src: String,
    cutoff_max: u32,
    cutoff_min: u32,
) -> chistogram_writer_base {
    chistogram_writer_base {
        file_src,
        cutoff_max,
        cutoff_min,
        counters: Vec::new(),
        sparse_counters: HashMap::new(),
        finished: false,
    }
}

#[doc = "Original function: CHistogramWriterForTransform::CHistogramWriterForTransform (KMC/kmc_tools/histogram_writer.h:87)"]
pub fn chistogram_writer_for_transform_chistogram_writer_for_transform(
    output_desc: &ctransform_output_desc,
) -> chistogram_writer_for_transform {
    chistogram_writer_for_transform {
        base: chistogram_writer_base_chistogram_writer_base(
            output_desc.file_src.clone(),
            output_desc.cutoff_max as u32,
            output_desc.cutoff_min,
        ),
    }
}

#[doc = "Original function: CHistogramWriterForTransform::Init (KMC/kmc_tools/histogram_writer.h:93)"]
pub fn chistogram_writer_for_transform_init(writer: &mut chistogram_writer_for_transform) {
    chistogram_writer_base_init(&mut writer.base);
}

#[doc = "Original function: CHistogramWriterForTransform::PutCounter (KMC/kmc_tools/histogram_writer.h:99)"]
pub fn chistogram_writer_for_transform_put_counter(
    writer: &mut chistogram_writer_for_transform,
    counter: u32,
) {
    chistogram_writer_base_process_counter(&mut writer.base, counter);
}

#[doc = "Original function: CHistogramWriterForTransform::Finish (KMC/kmc_tools/histogram_writer.h:103)"]
pub fn chistogram_writer_for_transform_finish(
    writer: &mut chistogram_writer_for_transform,
) -> Result<(), String> {
    chistogram_writer_base_finish(&mut writer.base)
}

#[doc = "Original class: CKFFDbReaderSorted (KMC/kmc_tools/kff_db_reader.h:19)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdb_reader_sorted {}

#[doc = "Original class: CKFFDbReaderSeq (KMC/kmc_tools/kff_db_reader.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdb_reader_seq {}

#[doc = "Original class: CKFFDbReader (KMC/kmc_tools/kff_db_reader.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdb_reader {
    pub progress_id: u32,
    pub open_mode: KmerDBOpenMode,
    pub sorted: Option<ckffdb_reader_sorted_1bce5562>,
    pub sequential: Option<ckffdb_reader_seq_fd3794b0>,
    pub finished: bool,
}

#[doc = "Original function: CKFFDbReader::CKFFDbReader (KMC/kmc_tools/kff_db_reader.h:31)"]
pub fn ckffdb_reader_ckffdb_reader(
    header: &ckmer_file_header,
    desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
    open_mode: KmerDBOpenMode,
) -> Result<ckffdb_reader, String> {
    let total_kmers = header
        .kff_file_struct
        .scopes
        .iter()
        .flat_map(|scope| scope.data_sections.iter())
        .map(|section| section.nb_blocks)
        .sum();
    let (progress_id, _) = cpercent_progress_register_item_06a9e63d(percent_progress, total_kmers);
    let mut reader = ckffdb_reader {
        progress_id,
        open_mode,
        ..ckffdb_reader::default()
    };
    match open_mode {
        KmerDBOpenMode::Sorted => {
            reader.sorted = Some(ckffdb_reader_sorted_1bce5562_ckffdb_reader_sorted(
                header, desc,
            )?);
        }
        KmerDBOpenMode::Sequential | KmerDBOpenMode::CountersOnly => {
            reader.sequential = Some(ckffdb_reader_seq_fd3794b0_ckffdb_reader_seq(header, desc)?);
        }
    }
    Ok(reader)
}

#[doc = "Original function: CKFFDbReader::NextBundle (KMC/kmc_tools/kff_db_reader.h:55)"]
pub fn ckffdb_reader_next_bundle(
    reader: &mut ckffdb_reader,
    bundle: &mut cbundle_27145af4,
    percent_progress: &mut cpercent_progress,
) {
    if let Some(sorted) = &mut reader.sorted {
        ckffdb_reader_sorted_1bce5562_next_bundle(sorted, bundle, &mut reader.finished);
        cpercent_progress_update_item_d6753dff(
            percent_progress,
            reader.progress_id,
            cbundle_size(bundle),
        );
        if reader.finished {
            cpercent_progress_complete(percent_progress, reader.progress_id);
        }
    }
}

#[doc = "Original function: CKFFDbReader::IgnoreRest (KMC/kmc_tools/kff_db_reader.h:67)"]
pub fn ckffdb_reader_ignore_rest(reader: &mut ckffdb_reader) {
    if reader.finished {
        return;
    }
    if let Some(sorted) = &mut reader.sorted {
        ckffdb_reader_sorted_1bce5562_ignore_rest(sorted);
    }
    reader.finished = true;
}

#[doc = "Original function: CKFFDbReader::NextCounter (KMC/kmc_tools/kff_db_reader.h:75)"]
pub fn ckffdb_reader_next_counter(
    reader: &mut ckffdb_reader,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if let Some(seq) = &mut reader.sequential {
        if ckffdb_reader_seq_fd3794b0_next_counter(seq, counter) {
            cpercent_progress_update_item(percent_progress, reader.progress_id);
            return true;
        }
    }
    cpercent_progress_complete(percent_progress, reader.progress_id);
    false
}

#[doc = "Original function: CKFFDbReader::NextKmerSequential (KMC/kmc_tools/kff_db_reader.h:86)"]
pub fn ckffdb_reader_next_kmer_sequential(
    reader: &mut ckffdb_reader,
    kmer: &mut String,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if let Some(seq) = &mut reader.sequential {
        if ckffdb_reader_seq_fd3794b0_next_kmer_sequential(seq, kmer, counter) {
            cpercent_progress_update_item(percent_progress, reader.progress_id);
            return true;
        }
    }
    cpercent_progress_complete(percent_progress, reader.progress_id);
    false
}

#[doc = "Original function: CKFFDbReader::~CKFFDbReader (KMC/kmc_tools/kff_db_reader.h:97)"]
pub fn ckffdb_reader_destructor_ckffdb_reader(reader: &mut ckffdb_reader) {
    reader.sorted = None;
    reader.sequential = None;
    reader.finished = true;
}

#[doc = "Original class: CSection (KMC/kmc_tools/kff_db_reader.h:103)"]
#[derive(Clone, Debug, Default)]
pub struct csection {}

#[doc = "Original struct: CSectionBuff (KMC/kmc_tools/kff_db_reader.h:105)"]
#[derive(Clone, Debug, Default)]
pub struct csection_buff {
    pub buf: Vec<u8>,
    pub size: u32,
}

#[doc = "Original function: CSectionBuff::CSectionBuff (KMC/kmc_tools/kff_db_reader.h:110)"]
pub fn csection_buff_csection_buff() -> csection_buff {
    csection_buff::default()
}

#[doc = "Original function: CSectionBuff::CSectionBuff (KMC/kmc_tools/kff_db_reader.h:115)"]
pub fn csection_buff_csection_buff_21ef38ab(buf: Vec<u8>, size: u32) -> csection_buff {
    csection_buff { buf, size }
}

#[doc = "Original function: CSectionBuff::operator= (KMC/kmc_tools/kff_db_reader.h:120)"]
pub fn csection_buff_move_assign(dst: &mut csection_buff, rhs: &mut csection_buff) {
    if std::ptr::eq(dst, rhs) {
        return;
    }
    dst.buf = std::mem::take(&mut rhs.buf);
    dst.size = rhs.size;
    rhs.size = 0;
}

#[doc = "Original class: CSectionBuffProvider (KMC/kmc_tools/kff_db_reader.h:145)"]
#[derive(Clone, Debug, Default)]
pub struct csection_buff_provider {
    pub internal_bufs: Vec<csection_buff>,
    pub desc: Vec<(u64, u64, u32, bool)>,
    pub to_read: VecDeque<(u32, u64, u32)>,
    pub sections_left_to_read: u32,
    pub forced_to_finish: bool,
}

#[doc = "Original function: CSectionBuffProvider::init (KMC/kmc_tools/kff_db_reader.h:164)"]
pub fn csection_buff_provider_init(
    provider: &mut csection_buff_provider,
    sections: &mut [csection_0c82ce4e],
) {
    provider.internal_bufs.clear();
    provider.desc.clear();
    provider.to_read.clear();
    provider.forced_to_finish = false;
    provider.sections_left_to_read = sections.len() as u32;
    for section in sections.iter_mut() {
        let rec_size = csection_0c82ce4e_get_rec_size(section).max(1);
        let max_section_bytes = KFF_SECTION_BUFFER_BYTES / rec_size * rec_size;
        let n_kmers = csection_0c82ce4e_get_tot_kmers(section);
        let mem = n_kmers.min(u64::from(max_section_bytes / rec_size)) as u32 * rec_size;
        let start = csection_0c82ce4e_get_start_pos_in_file(section);
        let end = start.wrapping_add(n_kmers.wrapping_mul(u64::from(rec_size)));
        provider.desc.push((start, end, rec_size, true));
        provider.internal_bufs.push(csection_buff {
            buf: vec![0; mem as usize],
            size: mem,
        });
        csection_0c82ce4e_set_section_buff(
            section,
            csection_buff {
                buf: vec![0; mem as usize],
                size: mem,
            },
        );
    }
    for section_id in 0..provider.desc.len() {
        let (start, end, rec_size, _) = provider.desc[section_id];
        let kmers_left = end.wrapping_sub(start) / u64::from(rec_size);
        if kmers_left != 0 {
            let max_section_bytes = KFF_SECTION_BUFFER_BYTES / rec_size * rec_size;
            let kmers_to_read = kmers_left.min(u64::from(max_section_bytes / rec_size));
            let size = (kmers_to_read as u32).wrapping_mul(rec_size);
            provider.internal_bufs[section_id].size = size;
            provider.to_read.push_back((section_id as u32, start, size));
            provider.desc[section_id].0 = provider.desc[section_id]
                .0
                .wrapping_add(kmers_to_read.wrapping_mul(u64::from(rec_size)));
        } else {
            provider.sections_left_to_read = provider.sections_left_to_read.wrapping_sub(1);
        }
    }
}

#[doc = "Original function: CSectionBuffProvider::pop (KMC/kmc_tools/kff_db_reader.h:203)"]
pub fn csection_buff_provider_pop(
    provider: &mut csection_buff_provider,
    id: u32,
    section_buf: &mut csection_buff,
) -> bool {
    if provider.forced_to_finish || id as usize >= provider.internal_bufs.len() {
        return false;
    }
    std::mem::swap(section_buf, &mut provider.internal_bufs[id as usize]);
    provider.desc[id as usize].3 = true;
    let (start, end, rec_size, _) = provider.desc[id as usize];
    let kmers_left = end.wrapping_sub(start) / u64::from(rec_size);
    if kmers_left != 0 {
        let max_section_bytes = KFF_SECTION_BUFFER_BYTES / rec_size * rec_size;
        let kmers_to_read = kmers_left.min(u64::from(max_section_bytes / rec_size));
        let size = (kmers_to_read as u32).wrapping_mul(rec_size);
        provider.internal_bufs[id as usize].size = size;
        provider.to_read.push_back((id, start, size));
        provider.desc[id as usize].0 = provider.desc[id as usize]
            .0
            .wrapping_add(kmers_to_read.wrapping_mul(u64::from(rec_size)));
    } else {
        provider.sections_left_to_read = provider.sections_left_to_read.wrapping_sub(1);
    }
    true
}

#[doc = "Original function: CSectionBuffProvider::notify_section_filled (KMC/kmc_tools/kff_db_reader.h:244)"]
pub fn csection_buff_provider_notify_section_filled(
    provider: &mut csection_buff_provider,
    id: u32,
) {
    if let Some(desc) = provider.desc.get_mut(id as usize) {
        desc.3 = false;
    }
}

#[doc = "Original function: CSectionBuffProvider::get_next_to_read (KMC/kmc_tools/kff_db_reader.h:250)"]
pub fn csection_buff_provider_get_next_to_read(
    provider: &mut csection_buff_provider,
) -> Option<(u32, u64, u32)> {
    if provider.forced_to_finish {
        None
    } else {
        provider.to_read.pop_front()
    }
}

#[doc = "Original function: CSectionBuffProvider::force_to_finish (KMC/kmc_tools/kff_db_reader.h:261)"]
pub fn csection_buff_provider_force_to_finish(provider: &mut csection_buff_provider) {
    provider.forced_to_finish = true;
}

#[doc = "Original class: CSectionKmerPQ (KMC/kmc_tools/kff_db_reader.h:290)"]
#[derive(Clone, Debug, Default)]
pub struct csection_kmer_pq {}

#[doc = "Original class: CSection (KMC/kmc_tools/kff_db_reader.h:292)"]
#[derive(Clone, Debug, Default)]
pub struct csection_0c82ce4e {
    pub id: u32,
    pub section_buf: csection_buff,
    pub pos: u32,
    pub tot_kmers: u64,
    pub kmer_size: u64,
    pub kmer_bytes: u32,
    pub counter_bytes: u32,
    pub start_pos_in_file: u64,
    pub kmers_left: u64,
    pub cutoff_range: u32,
    pub cutoff_min: u32,
}

#[doc = "Original function: CSection::CSection (KMC/kmc_tools/kff_db_reader.h:345)"]
pub fn csection_0c82ce4e_csection(
    id: u32,
    tot_kmers: u64,
    kmer_bytes: u32,
    counter_bytes: u32,
    start_pos_in_file: u64,
    cutoff_range: u32,
    cutoff_min: u32,
) -> csection_0c82ce4e {
    csection_0c82ce4e {
        id,
        tot_kmers,
        kmer_size: u64::from(kmer_bytes).wrapping_mul(4),
        kmer_bytes,
        counter_bytes,
        start_pos_in_file,
        kmers_left: tot_kmers,
        cutoff_range,
        cutoff_min,
        ..csection_0c82ce4e::default()
    }
}

#[doc = "Original function: CSection::GetKmerBytes (KMC/kmc_tools/kff_db_reader.h:313)"]
pub fn csection_0c82ce4e_get_kmer_bytes(section: &csection_0c82ce4e) -> u32 {
    section.kmer_bytes
}

#[doc = "Original function: CSection::GetRecSize (KMC/kmc_tools/kff_db_reader.h:318)"]
pub fn csection_0c82ce4e_get_rec_size(section: &csection_0c82ce4e) -> u32 {
    section.kmer_bytes.wrapping_add(section.counter_bytes)
}

#[doc = "Original function: CSection::GetKmersLeft (KMC/kmc_tools/kff_db_reader.h:322)"]
pub fn csection_0c82ce4e_get_kmers_left(section: &csection_0c82ce4e) -> u64 {
    section.kmers_left
}

#[doc = "Original function: CSection::DecKmersLeft (KMC/kmc_tools/kff_db_reader.h:326)"]
pub fn csection_0c82ce4e_dec_kmers_left(section: &mut csection_0c82ce4e) {
    section.kmers_left = section.kmers_left.wrapping_sub(1);
}

#[doc = "Original function: CSection::GetStartPosInFile (KMC/kmc_tools/kff_db_reader.h:330)"]
pub fn csection_0c82ce4e_get_start_pos_in_file(section: &csection_0c82ce4e) -> u64 {
    section.start_pos_in_file
}

#[doc = "Original function: CSection::GetTotKmers (KMC/kmc_tools/kff_db_reader.h:335)"]
pub fn csection_0c82ce4e_get_tot_kmers(section: &csection_0c82ce4e) -> u64 {
    section.tot_kmers
}

#[doc = "Original function: CSection::ReloadIfNeeded (KMC/kmc_tools/kff_db_reader.h:340)"]
pub fn csection_0c82ce4e_reload_if_needed(
    section: &mut csection_0c82ce4e,
    provider: &mut csection_buff_provider,
) -> bool {
    if section.pos >= section.section_buf.size {
        csection_0c82ce4e_reload_section_buf(section, provider)
    } else {
        true
    }
}

#[doc = "Original function: CSection::GetNextRecord (KMC/kmc_tools/kff_db_reader.h:345)"]
pub fn csection_0c82ce4e_get_next_record(section: &mut csection_0c82ce4e) -> Option<&[u8]> {
    let rec_size = csection_0c82ce4e_get_rec_size(section) as usize;
    let start = section.pos as usize;
    let end = start + rec_size;
    if end > section.section_buf.buf.len() {
        None
    } else {
        section.pos += rec_size as u32;
        Some(&section.section_buf.buf[start..end])
    }
}

#[doc = "Original function: CSection::reload_section_buf (KMC/kmc_tools/kff_db_reader.h:367)"]
pub fn csection_0c82ce4e_reload_section_buf(
    section: &mut csection_0c82ce4e,
    provider: &mut csection_buff_provider,
) -> bool {
    let ok = csection_buff_provider_pop(provider, section.id, &mut section.section_buf);
    if ok {
        section.pos = 0;
    }
    ok
}

#[doc = "Original function: CSection::NextKmer (KMC/kmc_tools/kff_db_reader.h:372)"]
pub fn csection_0c82ce4e_next_kmer<const WORDS: usize>(
    section: &mut csection_0c82ce4e,
    source: Option<&mut csection_data_source>,
) -> Option<(ckmer<WORDS>, u32)> {
    let (pos, counter) = csection_next_record(section, source)?;
    let record = &section.section_buf.buf[pos..pos + section.kmer_bytes as usize];
    let prefix_len = (section.kmer_size % 4) as u32;
    let (prefix, suffix) = if prefix_len == 0 {
        (0, record)
    } else {
        let mask = (1u8 << (prefix_len * 2)) - 1;
        (u64::from(record[0] & mask), &record[1..])
    };
    Some((
        ckmer::from_prefix_and_suffix(prefix, prefix_len, suffix),
        counter,
    ))
}

fn csection_next_record(
    section: &mut csection_0c82ce4e,
    mut source: Option<&mut csection_data_source>,
) -> Option<(usize, u32)> {
    while section.kmers_left != 0 {
        if section.pos >= section.section_buf.size {
            let source = source.as_deref_mut()?;
            if !csection_block_reader_operator(&mut source.block_reader, &mut source.buf_provider)
                || !csection_0c82ce4e_reload_if_needed(section, &mut source.buf_provider)
            {
                return None;
            }
        }
        let pos = section.pos as usize;
        let kmer_bytes = section.kmer_bytes as usize;
        let counter_bytes = section.counter_bytes as usize;
        let record = csection_0c82ce4e_get_next_record(section)?;
        if record.len() < kmer_bytes + counter_bytes {
            return None;
        }
        let mut counter = 1u32;
        if counter_bytes != 0 {
            counter = 0;
            for byte in &record[kmer_bytes..kmer_bytes + counter_bytes] {
                counter = (counter << 8) | u32::from(*byte);
            }
        }
        section.kmers_left = section.kmers_left.wrapping_sub(1);
        if counter.wrapping_sub(section.cutoff_min) <= section.cutoff_range {
            return Some((pos, counter));
        }
    }
    None
}

#[doc = "Original function: CSection::set_section_buff (KMC/kmc_tools/kff_db_reader.h:405)"]
pub fn csection_0c82ce4e_set_section_buff(
    section: &mut csection_0c82ce4e,
    section_buff: csection_buff,
) {
    section.pos = section_buff.size;
    section.section_buf = section_buff;
}

#[doc = "Original class: CSectionMergerParent (KMC/kmc_tools/kff_db_reader.h:414)"]
#[derive(Clone, Debug, Default)]
pub struct csection_merger_parent_c1ed7f9d {
    pub parent: cmerger_parent_2a3a2c06,
}

#[doc = "Original function: CSectionMergerParent::CSectionMergerParent (KMC/kmc_tools/kff_db_reader.h:417)"]
pub fn csection_merger_parent_c1ed7f9d_csection_merger_parent(
    input_queues: Vec<ccircular_queue>,
    output_queue: ccircular_queue,
    n_subthreads: u32,
) -> csection_merger_parent_c1ed7f9d {
    csection_merger_parent_c1ed7f9d {
        parent: cmerger_parent_2a3a2c06_cmerger_parent(input_queues, output_queue, n_subthreads),
    }
}

#[doc = "Original function: CSectionMergerParent::operator() (KMC/kmc_tools/kff_db_reader.h:425)"]
pub fn csection_merger_parent_c1ed7f9d_operator(parent: &mut csection_merger_parent_c1ed7f9d) {
    cmerger_parent_2a3a2c06_operator(&mut parent.parent);
}

#[doc = "Original function: CSectionMergerParent::Process2Inputs (KMC/kmc_tools/kff_db_reader.h:542)"]
pub fn csection_merger_parent_c1ed7f9d_process2_inputs(
    parent: &mut csection_merger_parent_c1ed7f9d,
) {
    cmerger_parent_2a3a2c06_process2_inputs(&mut parent.parent);
}

#[doc = "Original function: CSectionMergerParent::ProcessMoreInputs (KMC/kmc_tools/kff_db_reader.h:704)"]
pub fn csection_merger_parent_c1ed7f9d_process_more_inputs(
    parent: &mut csection_merger_parent_c1ed7f9d,
) {
    cmerger_parent_2a3a2c06_process_more_inputs(&mut parent.parent);
}

#[doc = "Original function: CSectionMergerParent::ProcessWithSubthreads (KMC/kmc_tools/kff_db_reader.h:824)"]
pub fn csection_merger_parent_c1ed7f9d_process_with_subthreads(
    parent: &mut csection_merger_parent_c1ed7f9d,
) {
    cmerger_parent_2a3a2c06_process_with_subthreads(&mut parent.parent);
}

#[doc = "Original function: CSectionMergerParent::LastLowerPlus1 (KMC/kmc_tools/kff_db_reader.h:879)"]
pub fn csection_merger_parent_c1ed7f9d_last_lower_plus1(
    bundle: &cbundle_data,
    start: u32,
    end: u32,
    kmer: &str,
) -> u32 {
    cmerger_parent_2a3a2c06_last_lower_plus1(bundle, start, end, kmer)
}

#[derive(Debug)]
struct sorted_block_read {
    position: u64,
    bytes: u32,
    buffer: Vec<u8>,
    completed: std::sync::mpsc::Sender<(Vec<u8>, bool)>,
}

#[derive(Debug)]
struct sorted_block_reader {
    requests: Option<std::sync::mpsc::Sender<sorted_block_read>>,
    worker: Option<std::thread::JoinHandle<()>>,
    failed: std::sync::atomic::AtomicBool,
}

impl sorted_block_reader {
    fn new(file: Arc<Mutex<File>>) -> Result<Self, String> {
        let (requests, input) = std::sync::mpsc::channel::<sorted_block_read>();
        let worker = std::thread::Builder::new()
            .spawn(move || {
                for sorted_block_read {
                    position,
                    bytes,
                    mut buffer,
                    completed,
                } in input
                {
                    let ok = sorted_read_block(&file, position, bytes, &mut buffer);
                    let _ = completed.send((buffer, ok));
                }
            })
            .map_err(|error| format!("Error: cannot start database block reader: {error}"))?;
        Ok(Self {
            requests: Some(requests),
            worker: Some(worker),
            failed: std::sync::atomic::AtomicBool::new(false),
        })
    }

    fn read(&self, position: u64, bytes: u32, buffer: &mut Vec<u8>) -> bool {
        let (completed, result) = std::sync::mpsc::channel();
        let request = sorted_block_read {
            position,
            bytes,
            buffer: std::mem::take(buffer),
            completed,
        };
        if let Err(error) = self.requests.as_ref().unwrap().send(request) {
            *buffer = error.0.buffer;
            self.failed
                .store(true, std::sync::atomic::Ordering::Relaxed);
            return false;
        }
        let Ok((read, ok)) = result.recv() else {
            self.failed
                .store(true, std::sync::atomic::Ordering::Relaxed);
            return false;
        };
        *buffer = read;
        if !ok {
            self.failed
                .store(true, std::sync::atomic::Ordering::Relaxed);
        }
        ok
    }

    fn error(&self) -> Option<String> {
        self.failed
            .load(std::sync::atomic::Ordering::Relaxed)
            .then(|| "Error while reading database block".to_string())
    }
}

impl Drop for sorted_block_reader {
    fn drop(&mut self) {
        self.requests.take();
        if let Some(worker) = self.worker.take() {
            let _ = worker.join();
        }
    }
}

fn sorted_read_block(file: &Mutex<File>, position: u64, bytes: u32, buffer: &mut Vec<u8>) -> bool {
    let Ok(mut file) = file.lock() else {
        return false;
    };
    buffer.resize(bytes as usize, 0);
    file.seek(SeekFrom::Start(position)).is_ok() && file.read_exact(buffer).is_ok()
}

#[doc = "Original class: CSectionBlockReader (KMC/kmc_tools/kff_db_reader.h:894)"]
#[derive(Clone, Debug, Default)]
pub struct csection_block_reader {
    pub file: Option<Arc<Mutex<File>>>,
    worker: Option<Arc<sorted_block_reader>>,
}

#[derive(Clone, Debug, Default)]
pub struct csection_data_source {
    pub buf_provider: csection_buff_provider,
    pub block_reader: csection_block_reader,
}

#[doc = "Original function: CSectionBlockReader::CSectionBlockReader (KMC/kmc_tools/kff_db_reader.h:899)"]
pub fn csection_block_reader_csection_block_reader(file: File) -> csection_block_reader {
    csection_block_reader {
        file: Some(Arc::new(Mutex::new(file))),
        worker: None,
    }
}

#[doc = "Original function: CSectionBlockReader::operator() (KMC/kmc_tools/kff_db_reader.h:906)"]
pub fn csection_block_reader_operator(
    reader: &mut csection_block_reader,
    provider: &mut csection_buff_provider,
) -> bool {
    if provider.to_read.is_empty() {
        return true;
    }
    let Some(file) = &reader.file else {
        return false;
    };
    while let Some((id, file_pos, size)) = csection_buff_provider_get_next_to_read(provider) {
        let Some(internal) = provider.internal_bufs.get_mut(id as usize) else {
            return false;
        };
        let ok = if let Some(worker) = &reader.worker {
            worker.read(file_pos, size, &mut internal.buf)
        } else {
            sorted_read_block(file, file_pos, size, &mut internal.buf)
        };
        if !ok {
            return false;
        }
        internal.size = size;
        csection_buff_provider_notify_section_filled(provider, id);
    }
    true
}

#[doc = "Original class: CSectionKmerPQ (KMC/kmc_tools/kff_db_reader.h:929)"]
#[derive(Clone, Debug, Default)]
pub struct csection_kmer_pq_391a5b81<const WORDS: usize = 8> {
    pub elems: BinaryHeap<Reverse<(ckmer<WORDS>, usize, u32)>>,
    bundle: cbundle_data,
}

#[doc = "Original function: CSectionKmerPQ::CSectionKmerPQ (KMC/kmc_tools/kff_db_reader.h:937)"]
pub fn csection_kmer_pq_391a5b81_csection_kmer_pq<const WORDS: usize>(
    no_of_sections: u32,
) -> csection_kmer_pq_391a5b81<WORDS> {
    csection_kmer_pq_391a5b81 {
        elems: BinaryHeap::with_capacity(no_of_sections as usize),
        bundle: cbundle_data::default(),
    }
}

#[doc = "Original function: CSectionKmerPQ::reset (KMC/kmc_tools/kff_db_reader.h:953)"]
pub fn csection_kmer_pq_391a5b81_reset<const WORDS: usize>(
    pq: &mut csection_kmer_pq_391a5b81<WORDS>,
) {
    pq.elems.clear();
}

#[doc = "Original function: CSectionKmerPQ::init_add (KMC/kmc_tools/kff_db_reader.h:1074)"]
pub fn csection_kmer_pq_391a5b81_init_add<const WORDS: usize>(
    pq: &mut csection_kmer_pq_391a5b81<WORDS>,
    index: usize,
    section: &mut csection_0c82ce4e,
    source: Option<&mut csection_data_source>,
) {
    if let Some((kmer, counter)) = csection_0c82ce4e_next_kmer(section, source) {
        pq.elems.push(Reverse((kmer, index, counter)));
    }
}

#[doc = "Original function: CSectionKmerPQ::Process (KMC/kmc_tools/kff_db_reader.h:959)"]
pub fn csection_kmer_pq_391a5b81_process<const WORDS: usize>(
    pq: &mut csection_kmer_pq_391a5b81<WORDS>,
    sections: &mut [csection_0c82ce4e],
    output_queue: &mut ccircular_queue,
    mut source: Option<&mut csection_data_source>,
) {
    if output_queue.forced_to_finish || output_queue.buff.is_empty() {
        return;
    }
    let capacity = output_queue.buff[output_queue.end].size.max(1) as u32;
    let bundle = &mut pq.bundle;
    if bundle.size == 0 {
        *bundle = cbundle_data_cbundle_data(capacity);
    }
    while !output_queue.full && !pq.elems.is_empty() {
        while !cbundle_data_full(bundle) {
            let Some(mut top) = pq.elems.peek_mut() else {
                break;
            };
            let Reverse((kmer, index, counter)) = *top;
            let section = &mut sections[index];
            let item = cbundle_data_insert_slot(bundle);
            kmer.decode(section.kmer_size as usize, &mut item.kmer);
            item.counter = counter;
            if let Some((next, counter)) =
                csection_0c82ce4e_next_kmer(section, source.as_deref_mut())
            {
                *top = Reverse((next, index, counter));
            } else {
                std::collections::binary_heap::PeekMut::pop(top);
            }
        }
        ccircular_queue_push(output_queue, bundle);
        if bundle.size == 0 {
            *bundle = cbundle_data_cbundle_data(capacity);
        }
    }
    if pq.elems.is_empty() {
        ccircular_queue_mark_completed(output_queue);
    }
}

#[doc = "Original class: CSectionMergerChild (KMC/kmc_tools/kff_db_reader.h:1090)"]
#[derive(Clone, Debug, Default)]
pub struct csection_merger_child {
    pub sections: Vec<csection_0c82ce4e>,
    pub output_queue: ccircular_queue,
    pub kmers_pq: Option<csection_kmer_pq_391a5b81>,
    short_kmers_pq: Option<csection_kmer_pq_391a5b81<1>>,
}

#[doc = "Original function: CSectionMergerChild::CSectionMergerChild (KMC/kmc_tools/kff_db_reader.h:1097)"]
pub fn csection_merger_child_csection_merger_child(
    sections: Vec<csection_0c82ce4e>,
    output_queue: ccircular_queue,
) -> csection_merger_child {
    csection_merger_child {
        sections,
        output_queue,
        kmers_pq: None,
        short_kmers_pq: None,
    }
}

#[doc = "Original function: CSectionMergerChild::operator() (KMC/kmc_tools/kff_db_reader.h:1100)"]
pub fn csection_merger_child_operator(
    child: &mut csection_merger_child,
    source: Option<&mut csection_data_source>,
) {
    let short = child
        .sections
        .first()
        .is_some_and(|section| section.kmer_size <= 32);
    if short {
        section_merger_child_fill_output(
            &mut child.short_kmers_pq,
            &mut child.sections,
            &mut child.output_queue,
            source,
        );
    } else {
        section_merger_child_fill_output(
            &mut child.kmers_pq,
            &mut child.sections,
            &mut child.output_queue,
            source,
        );
    }
}

fn section_merger_child_fill_output<const WORDS: usize>(
    kmers_pq: &mut Option<csection_kmer_pq_391a5b81<WORDS>>,
    sections: &mut [csection_0c82ce4e],
    output_queue: &mut ccircular_queue,
    mut source: Option<&mut csection_data_source>,
) {
    let kmers_pq = kmers_pq.get_or_insert_with(|| {
        let mut pq = csection_kmer_pq_391a5b81_csection_kmer_pq(sections.len() as u32);
        for (index, section) in sections.iter_mut().enumerate() {
            csection_kmer_pq_391a5b81_init_add(&mut pq, index, section, source.as_deref_mut());
        }
        pq
    });
    csection_kmer_pq_391a5b81_process(kmers_pq, sections, output_queue, source);
}

fn sorted_reader_threads(threads: u32) -> (usize, u32) {
    let children = match threads {
        0..=2 => return (1, 0),
        3 => 2,
        4..=5 => 3,
        6..=8 => 4,
        9..=10 => 5,
        11..=13 => 6,
        14..=16 => 7,
        _ => (threads - 17) / 5 + 8,
    };
    (children as usize, threads - children)
}

fn sorted_reader_groups<T>(records: Vec<T>, groups: usize) -> impl Iterator<Item = Vec<T>> {
    let per_group = records.len() / groups;
    let mut records = records.into_iter();
    (0..groups).map(move |group| {
        let count = if group + 1 == groups {
            records.len()
        } else {
            per_group
        };
        records.by_ref().take(count).collect()
    })
}

fn sorted_kmc2_reader_groups(bins: Vec<cbin_a5ba23e0>, groups: usize) -> Vec<Vec<cbin_a5ba23e0>> {
    let mut group_ends = Vec::with_capacity(groups);
    let total = bins.last().map_or(0, |bin| bin.kmer_number_end);
    let mut start = 0;
    for group in 1..groups {
        let target = (u128::from(total) * group as u128 / groups as u128) as u64;
        // Leave at least one bin per later group, even when one bin holds
        // more than a group's share of the records.
        let last = bins.len() - (groups - group) - 1;
        let before_target = bins[start..=last].partition_point(|bin| bin.kmer_number_end < target);
        let mut end = (start + before_target).min(last);
        if end > start
            && target.abs_diff(bins[end - 1].kmer_number_end)
                <= target.abs_diff(bins[end].kmer_number_end)
        {
            end -= 1;
        }
        start = end + 1;
        group_ends.push(start);
    }
    group_ends.push(bins.len());

    let mut bins = bins.into_iter();
    let mut taken = 0;
    group_ends
        .into_iter()
        .map(|end| {
            let size = end - taken;
            taken = end;
            bins.by_ref().take(size).collect()
        })
        .collect()
}

#[derive(Debug)]
struct sorted_merge_work<C, K> {
    child: C,
    queue: ccircular_queue<K>,
    completed: std::sync::mpsc::Sender<(C, ccircular_queue<K>)>,
}

#[derive(Debug)]
struct sorted_merge_workers<C, K> {
    parent_pool: merge_pool,
    jobs: Option<std::sync::mpsc::Sender<sorted_merge_work<C, K>>>,
    workers: Vec<std::thread::JoinHandle<()>>,
}

impl<C: Send + 'static, K: Send + 'static> sorted_merge_workers<C, K> {
    fn new(count: usize, run: fn(&mut C, &mut ccircular_queue<K>)) -> Result<Self, String> {
        let (jobs, input) = std::sync::mpsc::channel::<sorted_merge_work<C, K>>();
        let mut pool = Self {
            parent_pool: merge_pool::new(),
            jobs: Some(jobs),
            workers: Vec::with_capacity(count),
        };
        let input = Arc::new(Mutex::new(input));
        for _ in 0..count {
            let input = Arc::clone(&input);
            pool.workers.push(
                std::thread::Builder::new()
                    .spawn(move || loop {
                        let work = input.lock().unwrap().recv();
                        let Ok(sorted_merge_work {
                            mut child,
                            mut queue,
                            completed,
                        }) = work
                        else {
                            break;
                        };
                        run(&mut child, &mut queue);
                        let _ = completed.send((child, queue));
                    })
                    .map_err(|error| {
                        format!("Error: cannot start database merge worker: {error}")
                    })?,
            );
        }
        Ok(pool)
    }
}

impl<C, K> Drop for sorted_merge_workers<C, K> {
    fn drop(&mut self) {
        self.jobs.take();
        for worker in self.workers.drain(..) {
            let _ = worker.join();
        }
    }
}

#[derive(Debug)]
enum sorted_merge_refill<C, K> {
    Running(std::sync::mpsc::Receiver<(C, ccircular_queue<K>)>),
    Finished(Option<(C, ccircular_queue<K>)>),
}

impl<C, K> sorted_merge_refill<C, K> {
    fn finish(&mut self, wait: bool) {
        let Self::Running(result) = self else { return };
        let completed = if wait {
            result.recv().ok()
        } else {
            match result.try_recv() {
                Ok(completed) => Some(completed),
                Err(std::sync::mpsc::TryRecvError::Disconnected) => None,
                Err(std::sync::mpsc::TryRecvError::Empty) => return,
            }
        };
        *self = Self::Finished(completed);
    }
}

#[derive(Debug)]
struct sorted_merge<C, K = String> {
    workers: Arc<sorted_merge_workers<C, K>>,
    children: Vec<Option<C>>,
    parent: cmerger_parent_2a3a2c06<K>,
    spare: Vec<Option<ccircular_queue<K>>>,
    pending: Vec<Option<Mutex<sorted_merge_refill<C, K>>>>,
}

impl<C: Clone, K: Clone> Clone for sorted_merge<C, K> {
    fn clone(&self) -> Self {
        let pending = self
            .pending
            .iter()
            .map(|pending| {
                let mut pending = pending.as_ref()?.lock().unwrap();
                pending.finish(true);
                match &*pending {
                    sorted_merge_refill::Finished(result) => {
                        Some(Mutex::new(sorted_merge_refill::Finished(result.clone())))
                    }
                    sorted_merge_refill::Running(_) => unreachable!(),
                }
            })
            .collect();
        Self {
            workers: Arc::clone(&self.workers),
            children: self.children.clone(),
            parent: self.parent.clone(),
            spare: self.spare.clone(),
            pending,
        }
    }
}

impl<C: Send + 'static, K: Default + Clone + Ord + Send + Sync + 'static> sorted_merge<C, K> {
    fn new(
        children: Vec<C>,
        threads: u32,
        bundle_size: u32,
        run: fn(&mut C, &mut ccircular_queue<K>),
    ) -> Result<Self, String> {
        let count = children.len();
        let workers = Arc::new(sorted_merge_workers::new(count, run)?);
        let queues = (0..count)
            .map(|_| ccircular_queue_with_capacity(2, bundle_size))
            .collect();
        let parent = cmerger_parent_2a3a2c06_cmerger_parent(
            queues,
            ccircular_queue_with_capacity(2, bundle_size),
            threads,
        );
        Ok(Self {
            workers,
            children: children.into_iter().map(Some).collect(),
            parent,
            spare: (0..count)
                .map(|_| Some(ccircular_queue_with_capacity(2, bundle_size)))
                .collect(),
            pending: (0..count).map(|_| None).collect(),
        })
    }

    fn next_bundle(&mut self, data: &mut cbundle_data<K>) -> bool {
        self.collect_refills(false);
        self.start_refills();
        loop {
            if ccircular_queue_pop(&mut self.parent.output_queue, data) {
                return true;
            }
            if self.parent.n_subthreads > 1 {
                merge_with_pool(&mut self.parent, &self.workers.parent_pool);
            } else {
                cmerger_parent_2a3a2c06_operator(&mut self.parent);
            }
            self.start_refills();
            if ccircular_queue_pop(&mut self.parent.output_queue, data) {
                return true;
            }
            if self.parent.output_queue.is_completed || !self.collect_refills(true) {
                return false;
            }
            self.start_refills();
        }
    }

    fn start_refills(&mut self) {
        for (index, queue) in self.parent.input_queues.iter().enumerate() {
            if queue.is_completed {
                continue;
            }
            let Some(child) = self.children[index].take() else {
                continue;
            };
            let (completed, result) = std::sync::mpsc::channel();
            let work = sorted_merge_work {
                child,
                queue: self.spare[index].take().unwrap(),
                completed,
            };
            if self.workers.jobs.as_ref().unwrap().send(work).is_ok() {
                self.pending[index] = Some(Mutex::new(sorted_merge_refill::Running(result)));
            }
        }
    }

    fn collect_refills(&mut self, wait_for_input: bool) -> bool {
        let mut collected = false;
        for (index, pending) in self.pending.iter_mut().enumerate() {
            let queue = &mut self.parent.input_queues[index];
            if queue.full || queue.start != queue.end {
                continue;
            }
            let Some(result) = pending else { continue };
            let result = result.get_mut().unwrap();
            let needed = cbundle_data_empty(&self.parent.input_bundles[index]);
            result.finish(wait_for_input && needed);
            if let sorted_merge_refill::Finished(completed) = result {
                if let Some((child, queue)) = completed.take() {
                    self.children[index] = Some(child);
                    self.spare[index] = Some(std::mem::replace(
                        &mut self.parent.input_queues[index],
                        queue,
                    ));
                    collected = true;
                }
                *pending = None;
            }
        }
        collected
    }
}

#[doc = "Original class: CKFFDbReaderSorted (KMC/kmc_tools/kff_db_reader.h:1117)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdb_reader_sorted_1bce5562 {
    pub child: csection_merger_child,
    pub source: csection_data_source,
    pub finished: bool,
    merge: Option<sorted_merge<(csection_merger_child, csection_data_source)>>,
}

#[doc = "Original function: CKFFDbReaderSorted::CKFFDbReaderSorted (KMC/kmc_tools/kff_db_reader.h:1204)"]
pub fn ckffdb_reader_sorted_1bce5562_ckffdb_reader_sorted(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> Result<ckffdb_reader_sorted_1bce5562, String> {
    let file = File::open(&desc.file_src)
        .or_else(|_| File::open(format!("{}.kff", desc.file_src)))
        .map_err(|_| format!("Error: cannot open file {}", desc.file_src))?;
    let file_size = file.metadata().map_err(|err| err.to_string())?.len();
    let cutoff_range = desc
        .cutoff_max
        .min(u64::from(u32::MAX))
        .saturating_sub(u64::from(desc.cutoff_min)) as u32;
    let cutoff_min = desc.cutoff_min;
    let mut sections = Vec::new();
    let mut section_id = 0u32;
    for scope in &header.kff_file_struct.scopes {
        if scope.kmer_size == 0 || scope.kmer_size > 256 {
            return Err("Error: invalid KFF k-mer size".to_string());
        }
        for data_section in &scope.data_sections {
            let kmer_bytes = scope.kmer_size.div_ceil(4) as u32;
            let mut section = csection_0c82ce4e_csection(
                section_id,
                data_section.nb_blocks,
                kmer_bytes,
                scope.data_size as u32,
                data_section.data_start_pos,
                cutoff_range,
                cutoff_min,
            );
            let record_size = u64::from(csection_0c82ce4e_get_rec_size(&section));
            if record_size == 0 || record_size > u64::from(KFF_SECTION_BUFFER_BYTES) {
                return Err("Error: invalid KFF record size".to_string());
            }
            section
                .tot_kmers
                .checked_mul(record_size)
                .and_then(|size| section.start_pos_in_file.checked_add(size))
                .filter(|&end| end <= file_size)
                .ok_or("unexpected EOF")?;
            section.kmer_size = scope.kmer_size;
            sections.push(section);
            section_id = section_id.wrapping_add(1);
        }
    }
    let mut source = csection_data_source {
        buf_provider: csection_buff_provider::default(),
        block_reader: csection_block_reader_csection_block_reader(file),
    };
    source.block_reader.worker = Some(Arc::new(sorted_block_reader::new(Arc::clone(
        source.block_reader.file.as_ref().unwrap(),
    ))?));
    let (children, parent_threads) = sorted_reader_threads(desc.threads);
    let groups = children.min(sections.len());
    if groups > 1 {
        let mut children = Vec::with_capacity(groups);
        for mut group in sorted_reader_groups(sections, groups) {
            for (id, value) in group.iter_mut().enumerate() {
                value.id = id as u32;
            }
            let mut child_source = csection_data_source {
                block_reader: source.block_reader.clone(),
                ..Default::default()
            };
            csection_buff_provider_init(&mut child_source.buf_provider, &mut group);
            if !csection_block_reader_operator(
                &mut child_source.block_reader,
                &mut child_source.buf_provider,
            ) {
                return Err("unexpected EOF".to_string());
            }
            children.push((
                csection_merger_child_csection_merger_child(group, ccircular_queue::default()),
                child_source,
            ));
        }
        let bundle_size = if parent_threads > 1 {
            PARALLEL_MERGE_BUNDLE_CAPACITY
        } else {
            BUNDLE_CAPACITY
        };
        let merge = sorted_merge::new(
            children,
            parent_threads,
            bundle_size,
            |(child, source), queue| {
                std::mem::swap(&mut child.output_queue, queue);
                csection_merger_child_operator(child, Some(source));
                std::mem::swap(&mut child.output_queue, queue);
            },
        )?;
        return Ok(ckffdb_reader_sorted_1bce5562 {
            source,
            merge: Some(merge),
            ..Default::default()
        });
    }
    csection_buff_provider_init(&mut source.buf_provider, &mut sections);
    if !csection_block_reader_operator(&mut source.block_reader, &mut source.buf_provider) {
        return Err("unexpected EOF".to_string());
    }
    let mut child = csection_merger_child_csection_merger_child(
        sections,
        ccircular_queue_ccircular_queue(2, BUNDLE_CAPACITY),
    );
    if child.sections.len() != 1 {
        csection_merger_child_operator(&mut child, Some(&mut source));
    }
    Ok(ckffdb_reader_sorted_1bce5562 {
        child,
        source,
        finished: false,
        merge: None,
    })
}

#[doc = "Original function: CKFFDbReaderSorted::NextBundle (KMC/kmc_tools/kff_db_reader.h:1289)"]
pub fn ckffdb_reader_sorted_1bce5562_next_bundle(
    reader: &mut ckffdb_reader_sorted_1bce5562,
    bundle: &mut cbundle_27145af4,
    finished: &mut bool,
) {
    cbundle_data_clear(&mut bundle.data);
    if reader.finished {
        *finished = true;
        bundle.finished = true;
        return;
    }
    if let Some(merge) = &mut reader.merge {
        if !merge.next_bundle(&mut bundle.data) {
            reader.finished = true;
            *finished = true;
            bundle.finished = true;
        }
        return;
    }
    if let [section] = reader.child.sections.as_mut_slice() {
        let kmer_bytes = section.kmer_bytes as usize;
        let padding = kmer_bytes * 4 - section.kmer_size as usize;
        while !cbundle_data_full(&bundle.data) {
            let Some((pos, counter)) = csection_next_record(section, Some(&mut reader.source))
            else {
                reader.finished = true;
                break;
            };
            let item = cbundle_data_insert_slot(&mut bundle.data);
            item.kmer.clear();
            append_packed_bases(
                &mut item.kmer,
                &section.section_buf.buf[pos..pos + kmer_bytes],
                padding,
            );
            item.counter = counter;
        }
        if cbundle_data_empty(&bundle.data) {
            *finished = true;
            bundle.finished = true;
        }
        return;
    }
    if !reader.child.output_queue.is_completed {
        csection_merger_child_operator(&mut reader.child, Some(&mut reader.source));
    }
    if ccircular_queue_pop(&mut reader.child.output_queue, &mut bundle.data) {
        return;
    }
    if cbundle_data_empty(&bundle.data) {
        reader.finished = true;
        *finished = true;
        bundle.finished = true;
    }
}

#[doc = "Original function: CKFFDbReaderSorted::IgnoreRest (KMC/kmc_tools/kff_db_reader.h:1299)"]
pub fn ckffdb_reader_sorted_1bce5562_ignore_rest(reader: &mut ckffdb_reader_sorted_1bce5562) {
    reader.merge.take();
    ccircular_queue_force_finish(&mut reader.child.output_queue);
    csection_buff_provider_force_to_finish(&mut reader.source.buf_provider);
    reader.finished = true;
}

#[doc = "Original function: CKFFDbReaderSorted::~CKFFDbReaderSorted (KMC/kmc_tools/kff_db_reader.h:1197)"]
pub fn ckffdb_reader_sorted_1bce5562_destructor_ckffdb_reader_sorted(
    reader: &mut ckffdb_reader_sorted_1bce5562,
) {
    reader.child.output_queue.buff.clear();
    reader.child.sections.clear();
    reader.source.buf_provider.internal_bufs.clear();
    reader.source.block_reader.file = None;
    reader.finished = true;
}

#[doc = "Original class: CKFFDbReaderSeq (KMC/kmc_tools/kff_db_reader.h:1321)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdb_reader_seq_fd3794b0 {
    pub desc: cinput_desc,
    pub file: Option<Arc<Mutex<File>>>,
    pub buff: Vec<u8>,
    pub buff_bytes: u64,
    pub buff_pos: u64,
    pub internal_sections: Vec<csection_internal>,
    pub cur_section_id: u64,
    error: Option<String>,
}

#[doc = "Original struct: CSectionInternal (KMC/kmc_tools/kff_db_reader.h:1333)"]
#[derive(Clone, Debug, Default)]
pub struct csection_internal {
    pub kmer_bytes: u64,
    pub kmer_size: u64,
    pub counter_bytes: u64,
    pub kmers_left: u64,
    pub records_left: u64,
    pub pos_in_file: u64,
    pub started: bool,
}

#[doc = "Original function: CKFFDbReaderSeq::CKFFDbReaderSeq (KMC/kmc_tools/kff_db_reader.h:1434)"]
pub fn ckffdb_reader_seq_fd3794b0_ckffdb_reader_seq(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> Result<ckffdb_reader_seq_fd3794b0, String> {
    let file = File::open(&desc.file_src)
        .or_else(|_| File::open(format!("{}.kff", desc.file_src)))
        .map_err(|_| format!("Error: cannot open file {}", desc.file_src))?;
    let mut internal_sections = Vec::new();
    for scope in &header.kff_file_struct.scopes {
        for section in &scope.data_sections {
            let kmer_bytes = scope.kmer_size.div_ceil(4);
            internal_sections.push(csection_internal {
                kmer_bytes,
                kmer_size: scope.kmer_size,
                counter_bytes: scope.data_size,
                kmers_left: section.nb_blocks,
                records_left: section.nb_blocks,
                pos_in_file: section.data_start_pos,
                started: false,
            });
        }
    }
    Ok(ckffdb_reader_seq_fd3794b0 {
        desc: desc.clone(),
        file: Some(Arc::new(Mutex::new(file))),
        buff: Vec::new(),
        buff_bytes: 0,
        buff_pos: 0,
        internal_sections,
        cur_section_id: 0,
        error: None,
    })
}

#[doc = "Original function: CKFFDbReaderSeq::reload_buff (KMC/kmc_tools/kff_db_reader.h:1353)"]
pub fn ckffdb_reader_seq_fd3794b0_reload_buff(reader: &mut ckffdb_reader_seq_fd3794b0) -> bool {
    while (reader.cur_section_id as usize) < reader.internal_sections.len() {
        let section_id = reader.cur_section_id as usize;
        if reader.internal_sections[section_id].kmers_left == 0 {
            reader.cur_section_id = reader.cur_section_id.wrapping_add(1);
            continue;
        }
        if !reader.internal_sections[section_id].started {
            reader.internal_sections[section_id].started = true;
        }
        let rec_size = reader.internal_sections[section_id]
            .kmer_bytes
            .wrapping_add(reader.internal_sections[section_id].counter_bytes);
        if rec_size == 0 || rec_size > KFF_DB_READER_BUFF_BYTES {
            return false;
        }
        let max_rec_to_read = KFF_DB_READER_BUFF_BYTES / rec_size;
        let recs_left = reader.internal_sections[section_id].kmers_left;
        let buff_recs = max_rec_to_read.min(recs_left);
        let buff_bytes = buff_recs.wrapping_mul(rec_size);
        let start = reader.internal_sections[section_id].pos_in_file;
        let Some(file) = &reader.file else {
            return false;
        };
        let Ok(mut file) = file.lock() else {
            return false;
        };
        if file.seek(SeekFrom::Start(start)).is_err() {
            reader.error = Some("Error while seeking in KFF input".to_string());
            return false;
        }
        reader.buff.resize(buff_bytes as usize, 0);
        if file.read_exact(&mut reader.buff).is_err() {
            reader.error = Some("Error while reading KFF input".to_string());
            return false;
        }
        reader.internal_sections[section_id].pos_in_file = reader.internal_sections[section_id]
            .pos_in_file
            .wrapping_add(buff_bytes);
        reader.internal_sections[section_id].kmers_left = reader.internal_sections[section_id]
            .kmers_left
            .wrapping_sub(buff_recs);
        reader.internal_sections[section_id].records_left = reader.internal_sections[section_id]
            .records_left
            .wrapping_sub(buff_recs);
        reader.buff_bytes = buff_bytes;
        reader.buff_pos = 0;
        return true;
    }
    false
}

#[doc = "Original function: CKFFDbReaderSeq::NextKmerSequential (KMC/kmc_tools/kff_db_reader.h:1360)"]
pub fn ckffdb_reader_seq_fd3794b0_next_kmer_sequential(
    reader: &mut ckffdb_reader_seq_fd3794b0,
    kmer: &mut String,
    counter: &mut u32,
) -> bool {
    loop {
        if reader.buff_pos == reader.buff_bytes && !ckffdb_reader_seq_fd3794b0_reload_buff(reader) {
            return false;
        }
        let section_id = reader.cur_section_id as usize;
        if section_id >= reader.internal_sections.len() {
            return false;
        }
        let section = &reader.internal_sections[section_id];
        let record_pos = reader.buff_pos as usize;
        let kmer_bytes = section.kmer_bytes as usize;
        let counter_bytes = section.counter_bytes as usize;
        let rec_size = kmer_bytes + counter_bytes;
        if record_pos + rec_size > reader.buff.len() {
            return false;
        }
        let mut decoded_counter = 1u32;
        if counter_bytes != 0 {
            decoded_counter = 0;
            for byte in &reader.buff[record_pos + kmer_bytes..record_pos + rec_size] {
                decoded_counter = (decoded_counter << 8) | u32::from(*byte);
            }
        }
        reader.buff_pos = reader.buff_pos.wrapping_add(rec_size as u64);
        if decoded_counter >= reader.desc.cutoff_min
            && u64::from(decoded_counter) <= reader.desc.cutoff_max
        {
            let padding = kmer_bytes * 4 - section.kmer_size as usize;
            kmer.clear();
            append_packed_bases(
                kmer,
                &reader.buff[record_pos..record_pos + kmer_bytes],
                padding,
            );
            *counter = decoded_counter;
            return true;
        }
    }
}

#[doc = "Original function: CKFFDbReaderSeq::NextCounter (KMC/kmc_tools/kff_db_reader.h:1413)"]
pub fn ckffdb_reader_seq_fd3794b0_next_counter(
    reader: &mut ckffdb_reader_seq_fd3794b0,
    counter: &mut u32,
) -> bool {
    loop {
        if reader.buff_pos == reader.buff_bytes && !ckffdb_reader_seq_fd3794b0_reload_buff(reader) {
            return false;
        }
        let section_id = reader.cur_section_id as usize;
        if section_id >= reader.internal_sections.len() {
            return false;
        }
        let section = &reader.internal_sections[section_id];
        let record_pos = reader.buff_pos as usize;
        let kmer_bytes = section.kmer_bytes as usize;
        let counter_bytes = section.counter_bytes as usize;
        let rec_size = kmer_bytes + counter_bytes;
        if record_pos + rec_size > reader.buff.len() {
            return false;
        }
        let mut decoded_counter = 1u32;
        if counter_bytes != 0 {
            decoded_counter = 0;
            for byte in &reader.buff[record_pos + kmer_bytes..record_pos + rec_size] {
                decoded_counter = (decoded_counter << 8) | u32::from(*byte);
            }
        }
        reader.buff_pos = reader.buff_pos.wrapping_add(rec_size as u64);
        if decoded_counter >= reader.desc.cutoff_min
            && u64::from(decoded_counter) <= reader.desc.cutoff_max
        {
            *counter = decoded_counter;
            return true;
        }
    }
}

#[doc = "Original function: CKFFDbReaderSeq::~CKFFDbReaderSeq (KMC/kmc_tools/kff_db_reader.h:1459)"]
pub fn ckffdb_reader_seq_fd3794b0_destructor_ckffdb_reader_seq(
    reader: &mut ckffdb_reader_seq_fd3794b0,
) {
    reader.file = None;
    reader.buff.clear();
    reader.internal_sections.clear();
}

#[doc = "Original class: CKFFDbWriter (KMC/kmc_tools/kff_db_writer.h:20)"]
#[derive(Debug, Default)]
pub struct ckffdb_writer {
    pub counter_size: u64,
    pub kmer_bytes: u64,
    pub rec_bytes: u64,
    pub output_desc: coutput_desc,
    pub kff_writer: Option<ckffwriter>,
    pub buff: Vec<u8>,
    pub buff_size: u64,
    pub buff_pos: u64,
}

#[doc = "Original function: CKFFDbWriter::CKFFDbWriter (KMC/kmc_tools/kff_db_writer.h:73)"]
pub fn ckffdb_writer_ckffdb_writer(
    output_desc: &coutput_desc,
    kmer_len: u32,
    canonical: bool,
) -> Result<ckffdb_writer, String> {
    let max_value = u64::from(output_desc.counter_max).min(output_desc.cutoff_max);
    let counter_size = u64::from(
        (u64::BITS - max_value.leading_zeros())
            .div_ceil(8)
            .clamp(1, 4),
    );
    let kmer_bytes = u64::from(kmer_len.div_ceil(4));
    let rec_bytes = kmer_bytes + counter_size;
    let kff_writer = ckffwriter_ckffwriter(
        &format!("{}.kff", output_desc.file_src),
        canonical as u8,
        u64::from(kmer_len),
        counter_size,
        u64::from(output_desc.cutoff_min),
        output_desc.cutoff_max,
        output_desc.encoding,
    )?;
    Ok(ckffdb_writer {
        counter_size,
        kmer_bytes,
        rec_bytes,
        output_desc: output_desc.clone(),
        kff_writer: Some(kff_writer),
        buff: Vec::new(),
        buff_size: (1 << 24) / rec_bytes,
        buff_pos: 0,
    })
}

#[doc = "Original function: CKFFDbWriter::store_buff (KMC/kmc_tools/kff_db_writer.h:31)"]
pub fn ckffdb_writer_store_buff(writer: &mut ckffdb_writer) -> Result<(), String> {
    if writer.buff_pos != 0 {
        let kff = writer
            .kff_writer
            .as_mut()
            .ok_or_else(|| "KFF writer is closed".to_string())?;
        ckffwriter_store_section_part(kff, &writer.buff, writer.buff_pos)?;
        writer.buff.clear();
        writer.buff_pos = 0;
    }
    Ok(())
}

#[doc = "Original function: CKFFDbWriter::ProcessBundleData (KMC/kmc_tools/kff_db_writer.h:37)"]
pub fn ckffdb_writer_process_bundle_data(
    writer: &mut ckffdb_writer,
    bundle_data: &mut cbundle_data,
) -> Result<(), String> {
    while !cbundle_data_empty(bundle_data) {
        let kmer = cbundle_data_top_kmer(bundle_data).unwrap_or_default();
        let counter = cbundle_data_top_counter(bundle_data).unwrap_or_default();
        ckffdb_writer_add_kmer(writer, kmer, counter)?;
        cbundle_data_pop(bundle_data);
    }
    cbundle_data_clear(bundle_data);
    Ok(())
}

#[doc = "Original function: CKFFDbWriter::start (KMC/kmc_tools/kff_db_writer.h:47)"]
pub fn ckffdb_writer_start(writer: &mut ckffdb_writer) -> Result<(), String> {
    let kff = writer
        .kff_writer
        .as_mut()
        .ok_or_else(|| "KFF writer is closed".to_string())?;
    ckffwriter_init_section(kff)
}

#[doc = "Original function: CKFFDbWriter::finish (KMC/kmc_tools/kff_db_writer.h:52)"]
pub fn ckffdb_writer_finish(writer: &mut ckffdb_writer) -> Result<(), String> {
    ckffdb_writer_store_buff(writer)?;
    if let Some(kff) = writer.kff_writer.as_mut() {
        ckffwriter_finish_section(kff)?;
        ckffwriter_destructor_ckffwriter(kff)?;
    }
    Ok(())
}

#[doc = "Original function: CKFFDbWriter::canonical (KMC/kmc_tools/kff_db_writer.h:59)"]
pub fn ckffdb_writer_canonical(headers: &[ckmer_file_header]) -> bool {
    headers.iter().all(|header| header.both_strands)
}

#[doc = "Original function: CKFFDbWriter::~CKFFDbWriter (KMC/kmc_tools/kff_db_writer.h:93)"]
pub fn ckffdb_writer_destructor_ckffdb_writer(writer: &mut ckffdb_writer) -> Result<(), String> {
    if let Some(kff) = writer.kff_writer.as_mut() {
        ckffwriter_destructor_ckffwriter(kff)?;
    }
    writer.kff_writer = None;
    writer.buff.clear();
    Ok(())
}

#[doc = "Original function: CKFFDbWriter::add_kmer (KMC/kmc_tools/kff_db_writer.h:98)"]
pub fn ckffdb_writer_add_kmer(
    writer: &mut ckffdb_writer,
    kmer: &str,
    mut counter: u32,
) -> Result<(), String> {
    if writer.output_desc.counter_value != 0 {
        counter = writer.output_desc.counter_value as u32;
    } else {
        if counter < writer.output_desc.cutoff_min
            || u64::from(counter) > writer.output_desc.cutoff_max
        {
            return Ok(());
        }
        counter = counter.min(writer.output_desc.counter_max);
    }
    let kmer_bytes = writer.kmer_bytes as usize;
    let padding = (kmer_bytes * 4)
        .checked_sub(kmer.len())
        .ok_or("Error: invalid KFF k-mer length")?;
    let start = writer.buff.len();
    writer.buff.resize(start + kmer_bytes, 0);
    for (i, base) in kmer.bytes().enumerate() {
        let code = match base.to_ascii_uppercase() {
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 0,
        };
        let pos = i + padding;
        writer.buff[start + pos / 4] |= code << (6 - 2 * (pos % 4));
    }
    for j in (0..writer.counter_size).rev() {
        writer.buff.push(((counter >> (8 * j)) & 0xff) as u8);
    }
    writer.buff_pos = writer.buff_pos.wrapping_add(1);
    if writer.buff_pos == writer.buff_size {
        ckffdb_writer_store_buff(writer)?;
    }
    Ok(())
}

#[doc = "Original function: CKFFDbWriter::Process (KMC/kmc_tools/kff_db_writer.h:118)"]
pub fn ckffdb_writer_process(
    writer: &mut ckffdb_writer,
    bundle: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) -> Result<bool, String> {
    ckffdb_writer_start(writer)?;
    while !cbundle_finished(bundle, progress) {
        ckffdb_writer_process_bundle_data(writer, &mut bundle.data)?;
    }
    if let Some(error) = cbundle_read_error(bundle) {
        return Err(error);
    }
    ckffdb_writer_finish(writer)?;
    Ok(true)
}

#[doc = "Original function: CKFFDbWriter::MultiOptputInit (KMC/kmc_tools/kff_db_writer.h:127)"]
pub fn ckffdb_writer_multi_optput_init(writer: &mut ckffdb_writer) -> Result<(), String> {
    ckffdb_writer_start(writer)
}

#[doc = "Original function: CKFFDbWriter::MultiOptputAddResultPart (KMC/kmc_tools/kff_db_writer.h:132)"]
pub fn ckffdb_writer_multi_optput_add_result_part_output_bundle(
    writer: &mut ckffdb_writer,
    bundle: &mut coutput_bundle,
) -> Result<(), String> {
    ckffdb_writer_process_bundle_data(writer, &mut bundle.bundle.data)
}

#[doc = "Original function: CKFFDbWriter::MultiOptputAddResultPart (KMC/kmc_tools/kff_db_writer.h:137)"]
pub fn ckffdb_writer_multi_optput_add_result_part_bundle(
    writer: &mut ckffdb_writer,
    bundle: &mut cbundle_27145af4,
) -> Result<(), String> {
    ckffdb_writer_process_bundle_data(writer, &mut bundle.data)
}

#[doc = "Original function: CKFFDbWriter::MultiOptputFinish (KMC/kmc_tools/kff_db_writer.h:142)"]
pub fn ckffdb_writer_multi_optput_finish(writer: &mut ckffdb_writer) -> Result<(), String> {
    ckffdb_writer_finish(writer)
}

#[doc = "Original struct: CKFFIndexPair (KMC/kmc_tools/kff_info_reader.h:21)"]
#[derive(Clone, Debug, Default)]
pub struct ckffindex_pair {
    pub section_type: u8,
    pub section_pos: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum KFFDataSectionType {
    #[default]
    RAW,
    MINIMIZER,
}

#[doc = "Original struct: CKFFDataSection (KMC/kmc_tools/kff_info_reader.h:31)"]
#[derive(Clone, Debug, Default)]
pub struct ckffdata_section {
    pub type_: KFFDataSectionType,
    pub nb_blocks: u64,
    pub minimizer: Vec<u8>,
    pub data_start_pos: u64,
}

#[doc = "Original struct: CKFFVariables (KMC/kmc_tools/kff_info_reader.h:39)"]
#[derive(Clone, Debug)]
pub struct ckffvariables {
    pub kmer_size: u64,
    pub data_size: u64,
    pub minimizer_size: u64,
    pub max_in_block: u64,
    pub ordered: bool,
    pub data_sections: Vec<ckffdata_section>,
}

impl Default for ckffvariables {
    fn default() -> Self {
        Self {
            kmer_size: u64::MAX,
            data_size: u64::MAX,
            minimizer_size: u64::MAX,
            max_in_block: u64::MAX,
            ordered: false,
            data_sections: Vec::new(),
        }
    }
}

#[doc = "Original struct: CKFFFileStruct (KMC/kmc_tools/kff_info_reader.h:49)"]
#[derive(Clone, Debug, Default)]
pub struct ckfffile_struct {
    pub footer: HashMap<String, u64>,
    pub both_strands: bool,
    pub encoding: u8,
    pub all_unique: u8,
    pub scopes: Vec<ckffvariables>,
}

#[doc = "Original class: CKFFInfoReader (KMC/kmc_tools/kff_info_reader.h:58)"]
#[derive(Debug, Default)]
pub struct ckffinfo_reader {
    pub file: Option<BufReader<File>>,
    pub pos: u64,
    pub index: Vec<ckffindex_pair>,
    pub kff_file_struct: ckfffile_struct,
}

#[doc = "Original class: CParentSubthreadSynchronizer (KMC/kmc_tools/kff_kmc2_reader_utils.h:21)"]
#[derive(Clone, Debug, Default)]
pub struct cparent_subthread_synchronizer {
    pub n_tasks: u32,
}

#[doc = "Original struct: CParentSubthreadPartDesc (KMC/kmc_tools/kff_kmc2_reader_utils.h:56)"]
#[derive(Clone, Debug, Default)]
pub struct cparent_subthread_part_desc {
    pub start: u32,
    pub end: u32,
    pub part_end: u32,
}

#[doc = "Original struct: CParentSubthreadDesc (KMC/kmc_tools/kff_kmc2_reader_utils.h:70)"]
#[derive(Clone, Debug, Default)]
pub struct cparent_subthread_desc {
    pub inputs: Vec<cbundle_data>,
    pub out: cbundle_data,
    pub desc: Vec<cparent_subthread_part_desc>,
    pub o_start: u32,
}

#[doc = "Original class: CParentSubthreadDescQueue (KMC/kmc_tools/kff_kmc2_reader_utils.h:83)"]
#[derive(Clone, Debug, Default)]
pub struct cparent_subthread_desc_queue {
    pub empty: bool,
    pub completed: bool,
    pub desc: cparent_subthread_desc,
}

#[doc = "Original function: CParentSubthreadSynchronizer::decrement (KMC/kmc_tools/kff_kmc2_reader_utils.h:27)"]
pub fn cparent_subthread_synchronizer_decrement(syncer: &mut cparent_subthread_synchronizer) {
    syncer.n_tasks = syncer.n_tasks.saturating_sub(1);
}

#[doc = "Original function: CParentSubthreadSynchronizer::increment (KMC/kmc_tools/kff_kmc2_reader_utils.h:32)"]
pub fn cparent_subthread_synchronizer_increment(syncer: &mut cparent_subthread_synchronizer) {
    syncer.n_tasks = syncer.n_tasks.saturating_add(1);
}

#[doc = "Original function: CParentSubthreadSynchronizer::wait (KMC/kmc_tools/kff_kmc2_reader_utils.h:38)"]
pub fn cparent_subthread_synchronizer_wait(syncer: &cparent_subthread_synchronizer) -> bool {
    syncer.n_tasks == 0
}

#[doc = "Original function: CParentSubthreadSynchronizer::notify_task_finished (KMC/kmc_tools/kff_kmc2_reader_utils.h:44)"]
pub fn cparent_subthread_synchronizer_notify_task_finished(
    syncer: &mut cparent_subthread_synchronizer,
) -> bool {
    syncer.n_tasks = syncer.n_tasks.saturating_sub(1);
    syncer.n_tasks == 0
}

#[doc = "Original function: CParentSubthreadPartDesc::left (KMC/kmc_tools/kff_kmc2_reader_utils.h:60)"]
pub fn cparent_subthread_part_desc_left(desc: &cparent_subthread_part_desc) -> u32 {
    desc.end.saturating_sub(desc.part_end)
}

#[doc = "Original function: CParentSubthreadDescQueue::start (KMC/kmc_tools/kff_kmc2_reader_utils.h:91)"]
pub fn cparent_subthread_desc_queue_start(queue: &mut cparent_subthread_desc_queue) -> bool {
    if !queue.empty {
        return false;
    }
    queue.empty = false;
    true
}

#[doc = "Original function: CParentSubthreadDescQueue::pop (KMC/kmc_tools/kff_kmc2_reader_utils.h:99)"]
pub fn cparent_subthread_desc_queue_pop(
    queue: &mut cparent_subthread_desc_queue,
) -> Option<cparent_subthread_desc> {
    if queue.completed {
        return None;
    }
    if queue.empty {
        return None;
    }
    queue.empty = true;
    Some(queue.desc.clone())
}

#[doc = "Original function: CParentSubthreadDescQueue::mark_completed (KMC/kmc_tools/kff_kmc2_reader_utils.h:110)"]
pub fn cparent_subthread_desc_queue_mark_completed(queue: &mut cparent_subthread_desc_queue) {
    queue.completed = true;
}

#[doc = "Original class: CKffAndKMCRandomAccess (KMC/kmc_tools/kff_random_access.h:21)"]
#[derive(Clone, Debug)]
pub struct ckff_and_kmcrandom_access {
    pub suffix_bits: u32,
    pub counter_size: u32,
    pub need_to_encode_reads: bool,
    pub encode_reads_map: [u8; 256],
    pub kmc_file: ckmcfile,
}

impl Default for ckff_and_kmcrandom_access {
    fn default() -> Self {
        Self {
            suffix_bits: 0,
            counter_size: 0,
            need_to_encode_reads: false,
            encode_reads_map: [0; 256],
            kmc_file: ckmcfile_ckmcfile(),
        }
    }
}

#[doc = "Original function: CKffAndKMCRandomAccess::CalcLutPrefixLen (KMC/kmc_tools/kff_random_access.h:28)"]
pub fn ckff_and_kmcrandom_access_calc_lut_prefix_len(
    tot_kmers: u64,
    kmer_len: u32,
    counter_size: u32,
) -> u64 {
    let mut best_lut_prefix_len = 0;
    let mut best_mem_amount = 1u64 << 62;
    for lut_prefix_len in 1u64..16 {
        let suffix_len = (kmer_len as u64).saturating_sub(lut_prefix_len);
        if suffix_len % 4 != 0 {
            continue;
        }
        let suf_mem = tot_kmers.wrapping_mul(suffix_len / 4 + counter_size as u64);
        let lut_mem = (1u64 << (2 * lut_prefix_len)) * std::mem::size_of::<u64>() as u64;
        let mem_amount = suf_mem.wrapping_add(lut_mem);
        if mem_amount < best_mem_amount {
            best_lut_prefix_len = lut_prefix_len;
            best_mem_amount = mem_amount;
        }
    }
    best_lut_prefix_len
}

#[doc = "Original function: CKffAndKMCRandomAccess::Store (KMC/kmc_tools/kff_random_access.h:52)"]
pub fn ckff_and_kmcrandom_access_store(
    access: &ckff_and_kmcrandom_access,
    kmer: &str,
    counter: u32,
) -> (u64, Vec<u8>) {
    let suffix_bases = (access.suffix_bits / 2) as usize;
    let prefix_bases = kmer.len().saturating_sub(suffix_bases);
    let mut prefix = 0u64;
    for base in kmer.bytes().take(prefix_bases) {
        prefix = (prefix << 2)
            | match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 0,
            };
    }
    let mut rec = Vec::new();
    for chunk in kmer.as_bytes()[prefix_bases..].chunks(4) {
        let mut byte = 0u8;
        for i in 0..4 {
            let code = chunk.get(i).copied().map_or(0, |base| match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 0,
            });
            byte |= code << (6 - 2 * i);
        }
        rec.push(byte);
    }
    for byte in counter
        .to_le_bytes()
        .iter()
        .take(access.counter_size as usize)
    {
        rec.push(*byte);
    }
    (prefix, rec)
}

#[doc = "Original function: CKffAndKMCRandomAccess::OpenKFF (KMC/kmc_tools/kff_random_access.h:62)"]
pub fn ckff_and_kmcrandom_access_open_kff(
    destination: &mut ckff_and_kmcrandom_access,
    kmer_file_header: &ckmer_file_header,
    input_desc: &cinput_desc,
    progress: &mut cpercent_progress,
) -> Result<(), String> {
    let mut access = ckff_and_kmcrandom_access::default();
    let total_kmers = kmer_file_header
        .kff_file_struct
        .scopes
        .iter()
        .flat_map(|scope| &scope.data_sections)
        .map(|section| section.nb_blocks)
        .sum();
    let _ = writeln!(
        std::io::stderr().lock(),
        "Reading {total_kmers} k-mers from KFF file using {} threads",
        input_desc.threads
    );
    let kmer_length = kmer_file_header.kmer_len;
    let lut_prefix_length = ckff_and_kmcrandom_access_calc_lut_prefix_len(
        total_kmers,
        kmer_length,
        kmer_file_header.counter_size,
    ) as u32;
    let sufix_size = (kmer_length - lut_prefix_length) / 4;
    access.suffix_bits = sufix_size * 8;
    access.counter_size = kmer_file_header.counter_size;
    let mut bundle = cbundle_cbundle(BUNDLE_CAPACITY);
    bundle.input = Some(Box::new(cinput::Database(db_reader_factory(
        kmer_file_header,
        input_desc,
        progress,
        KmerDBOpenMode::Sorted,
    )?)));
    let mut prefix_file_buf = vec![0u64; (1usize << (2 * lut_prefix_length)) + 1];
    let mut sufix_file_buf = Vec::new();
    let mut stored_kmers = 0u64;
    while !cbundle_finished(&mut bundle, progress) {
        let kmer = cbundle_top_kmer(&bundle).unwrap();
        let counter = cbundle_top_counter(&bundle).unwrap();
        let (prefix, record) = ckff_and_kmcrandom_access_store(&access, kmer, counter);
        prefix_file_buf[prefix as usize] += 1;
        sufix_file_buf.extend(record);
        stored_kmers += 1;
        cbundle_pop(&mut bundle);
    }
    if let Some(error) = cbundle_read_error(&bundle) {
        return Err(error);
    }
    let mut sum = 0;
    for prefix in &mut prefix_file_buf {
        let count = *prefix;
        *prefix = sum;
        sum += count;
    }
    access.kmc_file = ckmcfile {
        is_opened: KmcFileOpenMode::OpenedForRa,
        both_strands: kmer_file_header.both_strands,
        kmer_length,
        total_kmers: stored_kmers,
        counter_size: access.counter_size,
        lut_prefix_length,
        prefix_file_buf,
        sufix_size,
        sufix_rec_size: sufix_size + access.counter_size,
        sufix_file_buf,
        min_count: kmer_file_header.min_count,
        max_count: kmer_file_header.max_count,
        original_min_count: kmer_file_header.min_count,
        original_max_count: kmer_file_header.max_count,
        ..ckmcfile::default()
    };
    let encoding = ckmer_file_header_get_encoding(kmer_file_header);
    access.need_to_encode_reads = encoding != 0b0001_1011;
    for (i, slot) in access.encode_reads_map.iter_mut().enumerate() {
        *slot = i as u8;
    }
    if access.need_to_encode_reads {
        let a_representation = (encoding >> 6) & 3;
        let c_representation = (encoding >> 4) & 3;
        let g_representation = (encoding >> 2) & 3;
        let t_representation = encoding & 3;
        let upper = b"ACGT";
        let lower = b"acgt";
        access.encode_reads_map[b'A' as usize] = upper[a_representation as usize];
        access.encode_reads_map[b'a' as usize] = lower[a_representation as usize];
        access.encode_reads_map[b'C' as usize] = upper[c_representation as usize];
        access.encode_reads_map[b'c' as usize] = lower[c_representation as usize];
        access.encode_reads_map[b'G' as usize] = upper[g_representation as usize];
        access.encode_reads_map[b'g' as usize] = lower[g_representation as usize];
        access.encode_reads_map[b'T' as usize] = upper[t_representation as usize];
        access.encode_reads_map[b't' as usize] = lower[t_representation as usize];
    }
    *destination = access;
    Ok(())
}

#[doc = "Original function: CKffAndKMCRandomAccess::GetCountersForRead (KMC/kmc_tools/kff_random_access.h:128)"]
pub fn ckff_and_kmcrandom_access_get_counters_for_read(
    access: &ckff_and_kmcrandom_access,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    if access.need_to_encode_reads {
        let encode = |base: u8| {
            if base.is_ascii() {
                char::from(access.encode_reads_map[usize::from(base)])
            } else {
                'N'
            }
        };
        let encoded_read: String = read.bytes().map(encode).collect();
        let file = &access.kmc_file;
        if !file.both_strands {
            return ckmcfile_get_counters_for_read(file, &encoded_read, counters);
        }
        // KFF encodings can assign non-complementary bit patterns to A/T and
        // C/G. Probe both orientations in the encoded KMC1 table, complementing
        // DNA before encoding. A canonical entry counts only once.
        if !ckmcfile_get_counters_for_read_kmc1(file, &encoded_read, counters) {
            return false;
        }
        let reverse: String = read
            .bytes()
            .rev()
            .map(|base| {
                encode(match base.to_ascii_uppercase() {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => b'N',
                })
            })
            .collect();
        let mut reverse_counts = Vec::new();
        if !ckmcfile_get_counters_for_read_kmc1(file, &reverse, &mut reverse_counts) {
            return false;
        }
        for (count, other) in counters.iter_mut().zip(reverse_counts.into_iter().rev()) {
            if *count == 0 {
                *count = other;
            }
        }
        return true;
    }
    ckmcfile_get_counters_for_read(&access.kmc_file, read, counters)
}

#[doc = "Original function: CKffAndKMCRandomAccess::OpenKMC (KMC/kmc_tools/kff_random_access.h:140)"]
pub fn ckff_and_kmcrandom_access_open_kmc(
    access: &mut ckff_and_kmcrandom_access,
    file_name: &str,
) -> bool {
    if !ckmcfile_open_for_ra(&mut access.kmc_file, file_name) {
        return false;
    }
    access.need_to_encode_reads = false;
    access.encode_reads_map = [0; 256];
    access.suffix_bits = access.kmc_file.sufix_size * 8;
    access.counter_size = access.kmc_file.counter_size;
    true
}

#[doc = "Original function: CKffAndKMCRandomAccess::SetMinCount (KMC/kmc_tools/kff_random_access.h:145)"]
pub fn ckff_and_kmcrandom_access_set_min_count(
    access: &mut ckff_and_kmcrandom_access,
    x: u32,
) -> bool {
    ckmcfile_set_min_count(&mut access.kmc_file, x)
}

#[doc = "Original function: CKffAndKMCRandomAccess::SetMaxCount (KMC/kmc_tools/kff_random_access.h:150)"]
pub fn ckff_and_kmcrandom_access_set_max_count(
    access: &mut ckff_and_kmcrandom_access,
    x: u32,
) -> bool {
    ckmcfile_set_max_count(&mut access.kmc_file, x)
}

#[doc = "Original class: CSuffBufQueue (KMC/kmc_tools/kmc1_db_reader.h:28)"]
#[derive(Clone, Debug, Default)]
pub struct csuff_buf_queue {
    pub data: VecDeque<(Vec<u8>, u64)>,
    pub free_buffers: Vec<Vec<u8>>,
    pub capacity: usize,
    pub buff_size: u64,
    pub is_completed: bool,
    pub forced_to_finish: bool,
}

#[doc = "Original function: CSuffBufQueue::CSuffBufQueue (KMC/kmc_tools/kmc1_db_reader.h:42)"]
pub fn csuff_buf_queue_csuff_buf_queue(n_recs: u32, buff_size: u64) -> csuff_buf_queue {
    csuff_buf_queue {
        data: VecDeque::with_capacity(n_recs as usize),
        free_buffers: Vec::new(),
        capacity: n_recs as usize,
        buff_size,
        is_completed: false,
        forced_to_finish: false,
    }
}

#[doc = "Original function: CSuffBufQueue::pop (KMC/kmc_tools/kmc1_db_reader.h:57)"]
pub fn csuff_buf_queue_pop(queue: &mut csuff_buf_queue, suffix_buff: &mut Vec<u8>) -> Option<u64> {
    if queue.forced_to_finish {
        return None;
    }
    if queue.is_completed && queue.data.is_empty() {
        return None;
    }
    if let Some((mut stored_buff, size)) = queue.data.pop_front() {
        std::mem::swap(suffix_buff, &mut stored_buff);
        queue.free_buffers.push(stored_buff);
        Some(size)
    } else {
        None
    }
}

fn resize_suffix_buffer(buffer: &mut Vec<u8>, size: u64) -> bool {
    let Some(capacity) = usize::try_from(size)
        .ok()
        .and_then(|n| n.checked_add(SUFFIX_BUFF_EXTRA_BYTES))
    else {
        return false;
    };
    if buffer
        .try_reserve_exact(capacity.saturating_sub(buffer.len()))
        .is_err()
    {
        return false;
    }
    buffer.resize(capacity, 0);
    true
}

#[doc = "Original function: CSuffBufQueue::push (KMC/kmc_tools/kmc1_db_reader.h:78)"]
pub fn csuff_buf_queue_push(
    queue: &mut csuff_buf_queue,
    suffix_buff: &mut Vec<u8>,
    size: u64,
) -> bool {
    if queue.forced_to_finish || queue.data.len() >= queue.capacity {
        return false;
    }
    let mut stored_buff = queue.free_buffers.pop().unwrap_or_default();
    if size > suffix_buff.len() as u64 || !resize_suffix_buffer(&mut stored_buff, queue.buff_size) {
        return false;
    }
    std::mem::swap(&mut stored_buff, suffix_buff);
    queue.data.push_back((stored_buff, size));
    true
}

#[doc = "Original function: CSuffBufQueue::mark_completed (KMC/kmc_tools/kmc1_db_reader.h:100)"]
pub fn csuff_buf_queue_mark_completed(queue: &mut csuff_buf_queue) {
    queue.is_completed = true;
}

#[doc = "Original function: CSuffBufQueue::force_finish (KMC/kmc_tools/kmc1_db_reader.h:107)"]
pub fn csuff_buf_queue_force_finish(queue: &mut csuff_buf_queue) {
    queue.forced_to_finish = true;
}

#[doc = "Original class: CSuffBuffReader (KMC/kmc_tools/kmc1_db_reader.h:118)"]
#[derive(Clone, Debug, Default)]
pub struct csuff_buff_reader {
    pub suffix_left_to_read: u64,
    pub suffix_buf_size: u64,
    pub suff_buff: Vec<u8>,
    pub suffix_file_name: String,
    pub suffix_file_pos: u64,
}

#[doc = "Original function: CSuffBuffReader::CSuffBuffReader (KMC/kmc_tools/kmc1_db_reader.h:127)"]
pub fn csuff_buff_reader_csuff_buff_reader(
    suffix_left_to_read: u64,
    suffix_buff_size: u64,
    suffix_file_name: &str,
) -> csuff_buff_reader {
    let mut suff_buff = Vec::new();
    // The constructor is infallible. Report an unrepresentable size on read.
    resize_suffix_buffer(&mut suff_buff, suffix_buff_size.min(suffix_left_to_read));
    csuff_buff_reader {
        suffix_left_to_read,
        suffix_buf_size: suffix_buff_size,
        suff_buff,
        suffix_file_name: suffix_file_name.to_string(),
        suffix_file_pos: 0,
    }
}

/// Run the raw suffix reader against a standalone queue.
pub fn csuff_buff_reader_operator(
    reader: &mut csuff_buff_reader,
    suffix_file: &mut (impl Read + Seek),
    suff_buff_queue: &mut csuff_buf_queue,
) -> Result<(), String> {
    while !suff_buff_queue.forced_to_finish && suff_buff_queue.data.len() < suff_buff_queue.capacity
    {
        let size = csuff_buff_reader_read(reader, suffix_file)?;
        if size == 0 {
            break;
        }
        if !csuff_buf_queue_push(suff_buff_queue, &mut reader.suff_buff, size) {
            return Err("Error: invalid KMC1 read queue buffer".into());
        }
    }
    if reader.suffix_left_to_read == 0 || suff_buff_queue.forced_to_finish {
        csuff_buf_queue_mark_completed(suff_buff_queue);
    }
    Ok(())
}

fn csuff_buff_reader_read(
    reader: &mut csuff_buff_reader,
    file: &mut (impl Read + Seek),
) -> Result<u64, String> {
    let size = reader.suffix_left_to_read.min(reader.suffix_buf_size);
    if size == 0 && reader.suffix_left_to_read != 0 {
        return Err("Error: zero KMC1 read buffer".into());
    }
    if size != 0 {
        if size > reader.suff_buff.len() as u64
            && !resize_suffix_buffer(&mut reader.suff_buff, size)
        {
            return Err("Error: invalid KMC1 suffix buffer".into());
        }
        let error = || {
            format!(
                "Error: some error while reading {}\n",
                reader.suffix_file_name
            )
        };
        file.seek(SeekFrom::Start(reader.suffix_file_pos))
            .map_err(|_| error())?;
        file.read_exact(&mut reader.suff_buff[..size as usize])
            .map_err(|_| error())?;
        reader.suffix_file_pos = reader.suffix_file_pos.checked_add(size).ok_or_else(error)?;
        reader.suffix_left_to_read -= size;
    }
    Ok(size)
}

#[derive(Debug)]
struct kmc1_read_queue_receiver<T, R> {
    queue: std::sync::mpsc::Receiver<T>,
    recycle: std::sync::mpsc::SyncSender<R>,
}

struct kmc1_read_queue_sender<T, R> {
    queue: std::sync::mpsc::SyncSender<T>,
    recycled: std::sync::mpsc::Receiver<R>,
}

fn kmc1_read_queue<T, R>() -> (kmc1_read_queue_sender<T, R>, kmc1_read_queue_receiver<T, R>) {
    let (send, receive) = std::sync::mpsc::sync_channel(4);
    let (recycle, recycled) = std::sync::mpsc::sync_channel(4);
    (
        kmc1_read_queue_sender {
            queue: send,
            recycled,
        },
        kmc1_read_queue_receiver {
            queue: receive,
            recycle,
        },
    )
}

// Worker-side channels belong to one pipeline. A reader clone restarts from
// the checkpoint stored outside this slot instead of sharing the stream.
#[derive(Debug)]
struct kmc1_read_worker_input<T, R>(Option<kmc1_read_queue_receiver<T, R>>);

impl<T, R> Default for kmc1_read_worker_input<T, R> {
    fn default() -> Self {
        Self(None)
    }
}

impl<T, R> Clone for kmc1_read_worker_input<T, R> {
    fn clone(&self) -> Self {
        Self::default()
    }
}

#[derive(Debug, Default)]
struct kmc1_read_workers {
    output: Option<kmc1_read_queue_receiver<(cbundle_data, kmc1_read_cursor), cbundle_data>>,
    threads: Vec<std::thread::JoinHandle<()>>,
    cancel: Arc<std::sync::atomic::AtomicBool>,
    failure: Arc<Mutex<Option<String>>>,
}

impl Clone for kmc1_read_workers {
    fn clone(&self) -> Self {
        Self::default()
    }
}

impl Drop for kmc1_read_workers {
    fn drop(&mut self) {
        self.cancel.store(true, Ordering::Relaxed);
        // Disconnecting the consumer releases a blocked builder, then the
        // suffix decoder and raw suffix reader as each upstream receiver drops.
        self.output.take();
        for thread in self.threads.drain(..).rev() {
            if thread.join().is_err() {
                self.failure
                    .lock()
                    .unwrap()
                    .get_or_insert_with(|| "Error: KMC1 reader worker failed\n".to_owned());
            }
        }
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct kmc1_read_cursor {
    suffix_number: u64,
    total_kmers_left: u64,
    current_prefix: u64,
    kmers_left_for_current_prefix: u64,
    prefix_buff_pos: u64,
    prefix_file_pos: u64,
    prefix_left_to_read: u64,
    prefix_entries: usize,
}

impl kmc1_read_cursor {
    fn from_reader(reader: &ckmc1_db_reader_cbf37d2f) -> Self {
        Self {
            suffix_number: reader.suffix_number,
            total_kmers_left: reader.total_kmers_left,
            current_prefix: reader.current_prefix,
            kmers_left_for_current_prefix: reader.kmers_left_for_current_prefix,
            prefix_buff_pos: reader.prefix_buff_pos,
            prefix_file_pos: reader.prefix_file_pos,
            prefix_left_to_read: reader.prefix_left_to_read,
            prefix_entries: reader.prefix_buff.len().saturating_sub(1),
        }
    }

    fn update_reader(self, reader: &mut ckmc1_db_reader_cbf37d2f) {
        reader.suffix_number = self.suffix_number;
        reader.total_kmers_left = self.total_kmers_left;
        reader.current_prefix = self.current_prefix;
        reader.kmers_left_for_current_prefix = self.kmers_left_for_current_prefix;
        reader.prefix_buff_pos = self.prefix_buff_pos;
        reader.prefix_file_pos = self.prefix_file_pos;
        reader.prefix_left_to_read = self.prefix_left_to_read;
        let chunk = reader.suffix_buff_size / u64::from(reader.record_size).max(1);
        reader.suffix_buff_pos = if chunk == 0 {
            0
        } else {
            self.suffix_number
                .div_ceil(chunk)
                .saturating_mul(chunk)
                .min(reader.total_kmers)
                .saturating_sub(self.suffix_number)
        };
        reader.streaming_cursor = Some(self);
    }
}

#[doc = "Original class: CKMC1DbReader (KMC/kmc_tools/kmc1_db_reader.h:170)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc1_db_reader_cbf37d2f {
    pub header: ckmer_file_header,
    pub counter_size: u32,
    pub total_kmers: u64,
    pub desc: cinput_desc,
    pub open_mode: KmerDBOpenMode,
    pub progress_id: u32,
    pub kmers_left_for_current_prefix: u64,
    pub total_kmers_left: u64,
    pub record_size: u32,
    pub suffix_bytes: u32,
    pub kmer_bytes: u32,
    pub prefix_bytes: u32,
    pub prefix_buff_size: u64,
    pub suffix_buff_size: u64,
    pub prefix_buff_pos: u64,
    pub suffix_buff_pos: u64,
    pub prefix_left_to_read: u64,
    pub suffix_number: u64,
    pub prefix_buff: Vec<u64>,
    pub suffix_buff: Vec<u8>,
    pub prefix_file: Option<Arc<Mutex<BufReader<File>>>>,
    pub suffix_file: Option<Arc<Mutex<File>>>,
    pub prefix_file_pos: u64,
    pub suff_buff_reader: csuff_buff_reader,
    pub suff_buff_queue: csuff_buf_queue,
    pub suffix_record_pos: usize,
    pub current_prefix: u64,
    pub suffix_bundle_get: cbundle_data,
    pub suffix_bundle_insert: cbundle_data,
    pub bundle_data: cbundle_data,
    pub sequential_pos: usize,
    pub counter_pos: usize,
    pub bundle_pos: usize,
    pub finished: bool,
    pub ignored_rest: bool,
    pub prefix_file_name: String,
    pub suffix_file_name: String,
    raw_input: kmc1_read_worker_input<(Vec<u8>, u64), Vec<u8>>,
    suffix_input: kmc1_read_worker_input<cbundle_data, cbundle_data>,
    workers: kmc1_read_workers,
    streaming_cursor: Option<kmc1_read_cursor>,
    cancel_building: Option<Arc<std::sync::atomic::AtomicBool>>,
    worker_failure: Option<Arc<Mutex<Option<String>>>>,
    failure: Option<String>,
}

pub fn ckmc1_db_reader_error(reader: &ckmc1_db_reader_cbf37d2f) -> Option<&str> {
    reader.failure.as_deref()
}

fn ckmc1_db_reader_record_error(reader: &mut ckmc1_db_reader_cbf37d2f, error: String) {
    if let Some(failure) = &reader.worker_failure {
        failure.lock().unwrap().get_or_insert(error);
    } else {
        reader.failure.get_or_insert(error);
    }
}

fn ckmc1_db_reader_join_workers(reader: &mut ckmc1_db_reader_cbf37d2f) {
    let workers = std::mem::take(&mut reader.workers);
    let failure = workers.failure.clone();
    drop(workers);
    let error = failure.lock().unwrap().take();
    if let Some(error) = error {
        ckmc1_db_reader_record_error(reader, error);
    }
}

#[doc = "Original function: CKMC1DbReader::CKMC1DbReader (KMC/kmc_tools/kmc1_db_reader.h:317)"]
pub fn ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
    header: &ckmer_file_header,
    desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
    open_mode: KmerDBOpenMode,
) -> Result<ckmc1_db_reader_cbf37d2f, String> {
    let (progress_id, _) =
        cpercent_progress_register_item_06a9e63d(percent_progress, header.total_kmers);
    let mut reader = ckmc1_db_reader_cbf37d2f {
        header: header.clone(),
        counter_size: header.counter_size,
        total_kmers: header.total_kmers,
        desc: desc.clone(),
        open_mode,
        progress_id,
        suffix_bundle_get: cbundle_data_cbundle_data(BUNDLE_CAPACITY),
        suffix_bundle_insert: cbundle_data_cbundle_data(BUNDLE_CAPACITY),
        bundle_data: cbundle_data_cbundle_data(BUNDLE_CAPACITY),
        prefix_file_name: format!("{}.kmc_pre", desc.file_src),
        suffix_file_name: format!("{}.kmc_suf", desc.file_src),
        ..ckmc1_db_reader_cbf37d2f::default()
    };

    let suffix_bases = header
        .kmer_len
        .checked_sub(header.lut_prefix_len)
        .filter(|&len| len % 4 == 0)
        .ok_or("Error: invalid KMC1 suffix length")?;
    reader.suffix_bytes = suffix_bases / 4;
    reader.record_size = reader
        .suffix_bytes
        .checked_add(header.counter_size)
        .filter(|&size| size != 0 || header.total_kmers == 0)
        .ok_or("Error: invalid KMC1 record size")?;
    reader.suffix_buff_size = KMC1_DB_READER_SUFFIX_BUFF_BYTES
        / u64::from(reader.record_size).max(1)
        * u64::from(reader.record_size).max(1);
    reader.prefix_buff_size = KMC1_DB_READER_PREFIX_BUFF_BYTES / 8;
    let suffix_left_to_read = header
        .total_kmers
        .checked_mul(u64::from(reader.record_size))
        .ok_or("Error: invalid KMC1 record count")?;
    if suffix_left_to_read < reader.suffix_buff_size {
        reader.suffix_buff_size = suffix_left_to_read;
    }
    reader.prefix_left_to_read = if header.lut_prefix_len >= 32 {
        u64::MAX
    } else {
        (1u64 << (header.lut_prefix_len * 2)) - 1
    };
    if reader.prefix_left_to_read < reader.prefix_buff_size {
        reader.prefix_buff_size = reader.prefix_left_to_read;
    }
    reader.prefix_bytes = header.lut_prefix_len.div_ceil(4);
    reader.kmer_bytes = reader.prefix_bytes + reader.suffix_bytes;
    reader.suff_buff_reader = csuff_buff_reader_csuff_buff_reader(
        suffix_left_to_read,
        reader.suffix_buff_size,
        &reader.suffix_file_name,
    );
    reader.suff_buff_reader.suffix_file_pos = 4;
    reader.suff_buff_queue = csuff_buf_queue_csuff_buf_queue(4, reader.suffix_buff_size);
    ckmc1_db_reader_cbf37d2f_open_files(&mut reader)?;
    ckmc1_db_reader_cbf37d2f_allocate_buffers(&mut reader);
    ckmc1_db_reader_cbf37d2f_reload_pref_buff(&mut reader)?;
    // Validate and expose the first block here. The file worker handles
    // subsequent blocks while the caller consumes completed bundles.
    reader.suff_buff_queue.capacity = 1;
    ckmc1_db_reader_cbf37d2f_reload_suf_buff(&mut reader)?;
    reader.suff_buff_queue.capacity = 4;
    if header.lut_prefix_len == 0 {
        reader.kmers_left_for_current_prefix = header.total_kmers;
    }
    reader.total_kmers_left = header.total_kmers;
    reader.suffix_number = 0;

    Ok(reader)
}

fn ckmc1_read_prefix_values(file: &mut impl Read, values: &mut [u64]) -> std::io::Result<()> {
    // Every byte pattern is valid in a u64, and the slice covers initialized
    // storage exclusively borrowed from the prefix buffer.
    let bytes = unsafe {
        std::slice::from_raw_parts_mut(
            values.as_mut_ptr().cast::<u8>(),
            std::mem::size_of_val(values),
        )
    };
    file.read_exact(bytes)?;
    for value in values {
        *value = u64::from_le(*value);
    }
    Ok(())
}

fn ckmc1_db_reader_restore_cursor(
    reader: &mut ckmc1_db_reader_cbf37d2f,
    cursor: kmc1_read_cursor,
) -> Result<(), String> {
    let error = || {
        format!(
            "Error: some error while reading {}\n",
            reader.prefix_file_name
        )
    };
    reader
        .prefix_buff
        .resize(cursor.prefix_entries + 1, reader.total_kmers);
    if cursor.prefix_entries != 0 {
        let mut file = reader
            .prefix_file
            .as_ref()
            .ok_or_else(error)?
            .lock()
            .map_err(|_| error())?;
        file.seek(SeekFrom::Start(
            cursor.prefix_file_pos - (cursor.prefix_entries as u64) * 8,
        ))
        .map_err(|_| error())?;
        ckmc1_read_prefix_values(&mut *file, &mut reader.prefix_buff[..cursor.prefix_entries])
            .map_err(|_| error())?;
    }
    reader.prefix_buff[cursor.prefix_entries] = reader.total_kmers;
    reader.suff_buff_reader = csuff_buff_reader_csuff_buff_reader(
        cursor.total_kmers_left * u64::from(reader.record_size),
        reader.suffix_buff_size,
        &reader.suffix_file_name,
    );
    reader.suff_buff_reader.suffix_file_pos =
        4 + cursor.suffix_number * u64::from(reader.record_size);
    reader.suffix_buff_pos = 0;
    Ok(())
}

fn ckmc1_db_reader_start_workers(reader: &mut ckmc1_db_reader_cbf37d2f) -> Result<(), String> {
    if let Some(cursor) = reader.streaming_cursor {
        ckmc1_db_reader_restore_cursor(reader, cursor)?;
    }
    let prefix = std::mem::take(&mut reader.prefix_buff);
    let raw = std::mem::take(&mut reader.suff_buff_reader);
    let pending = std::mem::take(&mut reader.suff_buff_queue).data;
    let suffix = std::mem::take(&mut reader.suffix_buff);
    let decoded = std::mem::take(&mut reader.suffix_bundle_insert);
    let decoded_get = std::mem::take(&mut reader.suffix_bundle_get);
    let mut suffix_builder = reader.clone();
    suffix_builder.suffix_buff = suffix;
    suffix_builder.suffix_bundle_insert = cbundle_data_cbundle_data(BUNDLE_CAPACITY);
    let mut builder = reader.clone();
    builder.prefix_buff = prefix;
    builder.suffix_bundle_get = decoded_get;
    builder.suffix_bundle_insert = decoded;
    builder.bundle_data = cbundle_data_cbundle_data(BUNDLE_CAPACITY);

    let (raw_out, raw_in) = kmc1_read_queue();
    let (suffix_out, suffix_in) = kmc1_read_queue();
    let (bundle_out, bundle_in) = kmc1_read_queue();
    suffix_builder.raw_input.0 = Some(raw_in);
    builder.suffix_input.0 = Some(suffix_in);
    builder.cancel_building = Some(reader.workers.cancel.clone());
    builder.worker_failure = Some(reader.workers.failure.clone());
    let file = reader
        .suffix_file
        .clone()
        .ok_or_else(|| format!("Error: cannot open file: {}\n", reader.suffix_file_name))?;
    let cancel = reader.workers.cancel.clone();
    let failure = reader.workers.failure.clone();
    let raw_thread = std::thread::Builder::new()
        .spawn(move || {
            csuff_buff_reader_run(raw, file, pending, raw_out, cancel, failure);
        })
        .map_err(|e| format!("Error starting KMC1 reader: {e}"))?;
    let suffix_thread = std::thread::Builder::new()
        .spawn(move || {
            while ckmc1_db_reader_cbf37d2f_fill_suffix(&mut suffix_builder) {
                let mut next = suffix_out
                    .recycled
                    .try_recv()
                    .unwrap_or_else(|_| cbundle_data_cbundle_data(BUNDLE_CAPACITY));
                next.size = BUNDLE_CAPACITY as usize;
                let part = std::mem::replace(&mut suffix_builder.suffix_bundle_insert, next);
                if suffix_out.queue.send(part).is_err() {
                    break;
                }
            }
        })
        .map_err(|e| format!("Error starting KMC1 reader: {e}"))?;
    let building_thread = std::thread::Builder::new()
        .spawn(move || loop {
            let have_records = ckmc1_db_reader_cbf37d2f_fill_bundle(&mut builder);
            let cursor = kmc1_read_cursor::from_reader(&builder);
            let mut next = bundle_out
                .recycled
                .try_recv()
                .unwrap_or_else(|_| cbundle_data_cbundle_data(BUNDLE_CAPACITY));
            next.size = BUNDLE_CAPACITY as usize;
            let part = std::mem::replace(&mut builder.bundle_data, next);
            if bundle_out.queue.send((part, cursor)).is_err() || !have_records {
                break;
            }
        })
        .map_err(|e| format!("Error starting KMC1 reader: {e}"))?;
    reader.workers.output = Some(bundle_in);
    reader.workers.threads = vec![raw_thread, suffix_thread, building_thread];
    Ok(())
}

#[doc = "Original function: CSuffBuffReader::operator() (KMC/kmc_tools/kmc1_db_reader.h:142)"]
fn csuff_buff_reader_run(
    mut reader: csuff_buff_reader,
    file: Arc<Mutex<File>>,
    pending: VecDeque<(Vec<u8>, u64)>,
    output: kmc1_read_queue_sender<(Vec<u8>, u64), Vec<u8>>,
    cancel: Arc<std::sync::atomic::AtomicBool>,
    failure: Arc<Mutex<Option<String>>>,
) {
    for data in pending {
        if output.queue.send(data).is_err() {
            return;
        }
    }
    while !cancel.load(Ordering::Relaxed) {
        let read = file
            .lock()
            .map_err(|_| {
                format!(
                    "Error: some error while reading {}\n",
                    reader.suffix_file_name
                )
            })
            .and_then(|mut file| csuff_buff_reader_read(&mut reader, &mut *file));
        match read {
            Ok(0) => break,
            Ok(size) => {
                let mut next = Vec::new();
                if reader.suffix_left_to_read != 0 {
                    next = output.recycled.try_recv().unwrap_or_default();
                    next.resize(reader.suffix_buf_size as usize + SUFFIX_BUFF_EXTRA_BYTES, 0);
                }
                let data = std::mem::replace(&mut reader.suff_buff, next);
                if output.queue.send((data, size)).is_err() {
                    break;
                }
            }
            Err(error) => {
                failure.lock().unwrap().get_or_insert(error);
                break;
            }
        }
    }
}

fn ckmc1_db_reader_pop_bundle(reader: &mut ckmc1_db_reader_cbf37d2f) -> bool {
    if reader.workers.output.is_none() {
        if let Err(error) = ckmc1_db_reader_start_workers(reader) {
            ckmc1_db_reader_record_error(reader, error);
            reader.finished = true;
            return false;
        }
    }
    let Some(output) = &reader.workers.output else {
        return false;
    };
    cbundle_data_clear(&mut reader.bundle_data);
    let _ = output
        .recycle
        .try_send(std::mem::take(&mut reader.bundle_data));
    if let Ok((bundle, cursor)) = output.queue.recv() {
        reader.bundle_data = bundle;
        cursor.update_reader(reader);
        if !cbundle_data_empty(&reader.bundle_data) {
            return true;
        }
    }
    ckmc1_db_reader_join_workers(reader);
    reader.finished = true;
    false
}

#[doc = "Original function: CKMC1DbReader::NextBundle (KMC/kmc_tools/kmc1_db_reader.h:175)"]
pub fn ckmc1_db_reader_cbf37d2f_next_bundle(
    reader: &mut ckmc1_db_reader_cbf37d2f,
    bundle: &mut cbundle_27145af4,
    percent_progress: &mut cpercent_progress,
) {
    if reader.finished || reader.ignored_rest {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        bundle.finished = true;
        return;
    }
    cbundle_data_clear(&mut bundle.data);
    while !cbundle_data_full(&bundle.data) {
        if cbundle_data_empty(&reader.bundle_data) && !ckmc1_db_reader_pop_bundle(reader) {
            break;
        }
        if cbundle_data_empty(&reader.bundle_data) {
            break;
        }
        if cbundle_data_empty(&bundle.data)
            && reader.bundle_data.get_pos == 0
            && reader.bundle_data.size == bundle.data.size
        {
            std::mem::swap(&mut reader.bundle_data, &mut bundle.data);
            break;
        }
        let item = &mut reader.bundle_data.kmers_with_counters[reader.bundle_data.get_pos];
        std::mem::swap(item, cbundle_data_insert_slot(&mut bundle.data));
        reader.bundle_data.get_pos = reader.bundle_data.get_pos.wrapping_add(1);
    }
    cpercent_progress_update_item_d6753dff(
        percent_progress,
        reader.progress_id,
        bundle.data.insert_pos as u32,
    );
    if cbundle_data_empty(&bundle.data) {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        reader.finished = true;
        bundle.finished = true;
    }
}

#[doc = "Original function: CKMC1DbReader::IgnoreRest (KMC/kmc_tools/kmc1_db_reader.h:191)"]
pub fn ckmc1_db_reader_cbf37d2f_ignore_rest(reader: &mut ckmc1_db_reader_cbf37d2f) {
    if reader.finished {
        return;
    }
    csuff_buf_queue_force_finish(&mut reader.suff_buff_queue);
    ckmc1_db_reader_join_workers(reader);
    reader.ignored_rest = true;
    reader.finished = true;
    reader.total_kmers_left = 0;
    reader.bundle_data.get_pos = reader.bundle_data.insert_pos;
    reader.suffix_bundle_get.get_pos = reader.suffix_bundle_get.insert_pos;
    reader.suffix_bundle_insert.get_pos = reader.suffix_bundle_insert.insert_pos;
}

#[doc = "Original function: CKMC1DbReader::~CKMC1DbReader (KMC/kmc_tools/kmc1_db_reader.h:203)"]
pub fn ckmc1_db_reader_cbf37d2f_destructor_ckmc1_db_reader(reader: &mut ckmc1_db_reader_cbf37d2f) {
    ckmc1_db_reader_join_workers(reader);
    reader.prefix_buff.clear();
    reader.suffix_buff.clear();
    reader.prefix_file = None;
    reader.suffix_file = None;
    reader.suff_buff_queue = csuff_buf_queue::default();
    reader.suff_buff_reader = csuff_buff_reader::default();
    reader.finished = true;
}

#[doc = "Original function: CKMC1DbReader::NextKmerSequential (KMC/kmc_tools/kmc1_db_reader.h:216)"]
pub fn ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
    reader: &mut ckmc1_db_reader_cbf37d2f,
    kmer: &mut String,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if reader.finished || reader.ignored_rest {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        reader.finished = true;
        return false;
    }
    if cbundle_data_empty(&reader.bundle_data) && !ckmc1_db_reader_pop_bundle(reader) {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        reader.finished = true;
        return false;
    }
    let item = &mut reader.bundle_data.kmers_with_counters[reader.bundle_data.get_pos];
    std::mem::swap(kmer, &mut item.kmer);
    *counter = item.counter;
    reader.bundle_data.get_pos = reader.bundle_data.get_pos.wrapping_add(1);
    reader.sequential_pos += 1;
    cpercent_progress_update_item(percent_progress, reader.progress_id);
    true
}

#[doc = "Original function: CKMC1DbReader::NextCounter (KMC/kmc_tools/kmc1_db_reader.h:394)"]
pub fn ckmc1_db_reader_cbf37d2f_next_counter(
    reader: &mut ckmc1_db_reader_cbf37d2f,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if reader.finished || reader.ignored_rest {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        reader.finished = true;
        return false;
    }
    if cbundle_data_empty(&reader.bundle_data) && !ckmc1_db_reader_pop_bundle(reader) {
        cpercent_progress_complete(percent_progress, reader.progress_id);
        reader.finished = true;
        return false;
    }
    *counter = reader.bundle_data.kmers_with_counters[reader.bundle_data.get_pos].counter;
    reader.bundle_data.get_pos = reader.bundle_data.get_pos.wrapping_add(1);
    reader.counter_pos += 1;
    cpercent_progress_update_item(percent_progress, reader.progress_id);
    true
}

#[doc = "Original function: CKMC1DbReader::open_files (KMC/kmc_tools/kmc1_db_reader.h:456)"]
pub fn ckmc1_db_reader_cbf37d2f_open_files(
    reader: &mut ckmc1_db_reader_cbf37d2f,
) -> Result<(), String> {
    let suffix_path = &reader.suffix_file_name;
    let mut suffix =
        File::open(suffix_path).map_err(|_| format!("Error: cannot open file: {suffix_path}\n"))?;
    let mut marker = [0; 4];
    if suffix.read_exact(&mut marker).is_err() || marker != *b"KMCS" {
        return Err(format!(
            "Error: wrong start marker in file: {suffix_path}\n"
        ));
    }
    let payload_end = suffix
        .seek(SeekFrom::End(-4))
        .map_err(|_| format!("Error: wrong end marker in file: {suffix_path}\n"))?;
    if payload_end < 4 || suffix.read_exact(&mut marker).is_err() || marker != *b"KMCS" {
        return Err(format!("Error: wrong end marker in file: {suffix_path}\n"));
    }
    if reader.suff_buff_reader.suffix_left_to_read > payload_end - 4 {
        return Err(format!("Error: some error while reading {suffix_path}\n"));
    }

    let prefix_path = &reader.prefix_file_name;
    let mut prefix =
        File::open(prefix_path).map_err(|_| format!("Error: cannot open file: {prefix_path}\n"))?;
    if prefix.read_exact(&mut marker).is_err() || marker != *b"KMCP" {
        return Err(format!(
            "Error: wrong start marker in file: {prefix_path}\n"
        ));
    }
    let mut first_offset = [0; 8];
    if prefix.read_exact(&mut first_offset).is_err() || u64::from_le_bytes(first_offset) != 0 {
        return Err(format!("Error: invalid prefix offsets in {prefix_path}\n"));
    }
    let file_size = prefix.metadata().map_err(|err| err.to_string())?.len();
    if file_size < 12 || reader.prefix_left_to_read > (file_size - 12) / 8 {
        return Err(format!("Error: some error while reading {prefix_path}\n"));
    }
    reader.suffix_file = Some(Arc::new(Mutex::new(suffix)));
    reader.prefix_file = Some(Arc::new(Mutex::new(BufReader::new(prefix))));
    reader.prefix_file_pos = 12;
    Ok(())
}

#[doc = "Original function: CKMC1DbReader::allocate_buffers (KMC/kmc_tools/kmc1_db_reader.h:301)"]
pub fn ckmc1_db_reader_cbf37d2f_allocate_buffers(reader: &mut ckmc1_db_reader_cbf37d2f) {
    reader.suffix_buff = vec![0; reader.suffix_buff_size as usize + SUFFIX_BUFF_EXTRA_BYTES];
    reader.prefix_buff = vec![0; reader.prefix_buff_size as usize];
}

#[doc = "Original function: CKMC1DbReader::reload_pref_buff (KMC/kmc_tools/kmc1_db_reader.h:419)"]
pub fn ckmc1_db_reader_cbf37d2f_reload_pref_buff(
    reader: &mut ckmc1_db_reader_cbf37d2f,
) -> Result<(), String> {
    let to_read = reader.prefix_left_to_read.min(reader.prefix_buff_size) as usize;
    reader.prefix_buff_pos = 0;
    reader
        .prefix_buff
        .resize(to_read + 1, reader.header.total_kmers);
    if to_read != 0 {
        let error = || {
            format!(
                "Error: some error while reading {}\n",
                reader.prefix_file_name
            )
        };
        let mut file = reader
            .prefix_file
            .as_ref()
            .ok_or_else(error)?
            .lock()
            .map_err(|_| error())?;
        file.seek(SeekFrom::Start(reader.prefix_file_pos))
            .map_err(|_| error())?;
        ckmc1_read_prefix_values(&mut *file, &mut reader.prefix_buff[..to_read])
            .map_err(|_| error())?;
        let offsets = &reader.prefix_buff[..to_read];
        if offsets
            .last()
            .is_some_and(|&last| last > reader.total_kmers)
            || offsets.windows(2).any(|pair| pair[0] > pair[1])
        {
            return Err(format!(
                "Error: invalid prefix offsets in {}\n",
                reader.prefix_file_name
            ));
        }
        reader.prefix_left_to_read -= to_read as u64;
        reader.prefix_file_pos += (to_read as u64) * 8;
        reader.kmers_left_for_current_prefix = reader.prefix_buff[0];
    }
    reader.prefix_buff[to_read] = reader.header.total_kmers;
    Ok(())
}

#[doc = "Original function: CKMC1DbReader::reload_suf_buff (KMC/kmc_tools/kmc1_db_reader.h:443)"]
pub fn ckmc1_db_reader_cbf37d2f_reload_suf_buff(
    reader: &mut ckmc1_db_reader_cbf37d2f,
) -> Result<bool, String> {
    reader.suffix_buff_pos = 0;
    if let Some(input) = &reader.raw_input.0 {
        let _ = input
            .recycle
            .try_send(std::mem::take(&mut reader.suffix_buff));
        if let Ok((buffer, size)) = input.queue.recv() {
            reader.suffix_buff = buffer;
            reader.suffix_record_pos = 0;
            reader.suffix_buff_pos = size / u64::from(reader.record_size);
            return Ok(true);
        }
        return Ok(false);
    }
    if reader.suff_buff_queue.data.is_empty() && !reader.suff_buff_queue.is_completed {
        let error = || {
            format!(
                "Error: some error while reading {}\n",
                reader.suffix_file_name
            )
        };
        let mut file = reader
            .suffix_file
            .as_ref()
            .ok_or_else(error)?
            .lock()
            .map_err(|_| error())?;
        csuff_buff_reader_operator(
            &mut reader.suff_buff_reader,
            &mut *file,
            &mut reader.suff_buff_queue,
        )?;
    }
    let Some(size) = csuff_buf_queue_pop(&mut reader.suff_buff_queue, &mut reader.suffix_buff)
    else {
        return Ok(false);
    };
    reader.suffix_record_pos = 0;
    reader.suffix_buff_pos = size / u64::from(reader.record_size);
    Ok(true)
}

#[doc = "Original function: CKMC1DbReader::fill_suffix (KMC/kmc_tools/kmc1_db_reader.h:517)"]
pub fn ckmc1_db_reader_cbf37d2f_fill_suffix(reader: &mut ckmc1_db_reader_cbf37d2f) -> bool {
    let record_size = reader.record_size as usize;
    let suffix_bytes = reader.suffix_bytes as usize;
    let counter_bytes = reader.counter_size as usize;
    if record_size == 0 || suffix_bytes + counter_bytes > record_size {
        return false;
    }
    let little_endian = cconfig_is_little_endian();
    let counter_mask = if reader.counter_size >= 4 {
        u32::MAX
    } else {
        ((1u64 << (reader.counter_size << 3)) - 1) as u32
    };

    while !cbundle_data_full(&reader.suffix_bundle_insert) {
        if reader.suffix_buff_pos == 0 {
            match ckmc1_db_reader_cbf37d2f_reload_suf_buff(reader) {
                Ok(true) => {}
                Ok(false) => break,
                Err(error) => {
                    ckmc1_db_reader_record_error(reader, error);
                    break;
                }
            }
        }
        if reader.suffix_buff_pos == 0 {
            break;
        }
        let local_record = reader.suffix_record_pos;
        if local_record + record_size > reader.suffix_buff.len() {
            break;
        }

        let mut counter_start = local_record + suffix_bytes;
        let mut counter = 0u32;
        ccounter_builder::build_counter(
            &mut counter,
            &reader.suffix_buff,
            &mut counter_start,
            reader.counter_size,
            counter_mask,
            little_endian,
        );
        let item = cbundle_data_insert_slot(&mut reader.suffix_bundle_insert);
        item.kmer.clear();
        append_packed_bases(
            &mut item.kmer,
            &reader.suffix_buff[local_record..local_record + suffix_bytes],
            0,
        );
        item.counter = counter;
        reader.suffix_record_pos = reader.suffix_record_pos.saturating_add(record_size);
        reader.suffix_buff_pos = reader.suffix_buff_pos.saturating_sub(1);
    }
    !cbundle_data_empty(&reader.suffix_bundle_insert)
}

#[doc = "Original function: CKMC1DbReader::fill_bundle (KMC/kmc_tools/kmc1_db_reader.h:569)"]
pub fn ckmc1_db_reader_cbf37d2f_fill_bundle(reader: &mut ckmc1_db_reader_cbf37d2f) -> bool {
    let cutoff_min = reader.desc.cutoff_min;
    let cutoff_max = reader.desc.cutoff_max;
    let cutoff_range = cutoff_max.wrapping_sub(cutoff_min as u64);
    let prefix_len = reader.header.lut_prefix_len as usize;
    let mut decoded_prefix = String::with_capacity(prefix_len);
    let mut decoded_prefix_id = None;
    let cancel = reader.cancel_building.clone();
    let cancelled = || {
        cancel
            .as_ref()
            .is_some_and(|flag| flag.load(Ordering::Relaxed))
    };
    let final_prefix = 1u64
        .checked_shl((prefix_len * 2) as u32)
        .unwrap_or(0)
        .wrapping_sub(1);

    while !cbundle_data_full(&reader.bundle_data) && reader.total_kmers_left != 0 && !cancelled() {
        while reader.kmers_left_for_current_prefix == 0 {
            if cancelled() {
                return !cbundle_data_empty(&reader.bundle_data);
            }
            if reader.current_prefix == final_prefix {
                let error = format!(
                    "Error: invalid prefix offsets in {}\n",
                    reader.prefix_file_name
                );
                ckmc1_db_reader_record_error(reader, error);
                return !cbundle_data_empty(&reader.bundle_data);
            }
            reader.current_prefix = reader.current_prefix.wrapping_add(1);
            let tmp = reader
                .prefix_buff
                .get(reader.prefix_buff_pos as usize)
                .copied()
                .unwrap_or(reader.header.total_kmers);
            reader.prefix_buff_pos = reader.prefix_buff_pos.wrapping_add(1);
            if reader.prefix_buff_pos >= reader.prefix_buff_size {
                if let Err(error) = ckmc1_db_reader_cbf37d2f_reload_pref_buff(reader) {
                    ckmc1_db_reader_record_error(reader, error);
                    reader.total_kmers_left = 0;
                    return !cbundle_data_empty(&reader.bundle_data);
                }
            }
            let next = reader
                .prefix_buff
                .get(reader.prefix_buff_pos as usize)
                .copied()
                .unwrap_or(reader.header.total_kmers);
            let Some(remaining) = next.checked_sub(tmp) else {
                let error = format!(
                    "Error: invalid prefix offsets in {}\n",
                    reader.prefix_file_name
                );
                ckmc1_db_reader_record_error(reader, error);
                return !cbundle_data_empty(&reader.bundle_data);
            };
            reader.kmers_left_for_current_prefix = remaining;
        }

        if cbundle_data_empty(&reader.suffix_bundle_get) {
            if cbundle_data_empty(&reader.suffix_bundle_insert) {
                if let Some(input) = &reader.suffix_input.0 {
                    cbundle_data_clear(&mut reader.suffix_bundle_get);
                    let _ = input
                        .recycle
                        .try_send(std::mem::take(&mut reader.suffix_bundle_get));
                    let Ok(part) = input.queue.recv() else { break };
                    reader.suffix_bundle_get = part;
                } else if ckmc1_db_reader_cbf37d2f_fill_suffix(reader) {
                    std::mem::swap(
                        &mut reader.suffix_bundle_get,
                        &mut reader.suffix_bundle_insert,
                    );
                    cbundle_data_clear(&mut reader.suffix_bundle_insert);
                } else {
                    break;
                }
            } else {
                std::mem::swap(
                    &mut reader.suffix_bundle_get,
                    &mut reader.suffix_bundle_insert,
                );
                cbundle_data_clear(&mut reader.suffix_bundle_insert);
            }
        }
        if cbundle_data_empty(&reader.suffix_bundle_get) {
            break;
        }

        let item = &reader.suffix_bundle_get.kmers_with_counters[reader.suffix_bundle_get.get_pos];
        reader.suffix_bundle_get.get_pos = reader.suffix_bundle_get.get_pos.wrapping_add(1);
        reader.kmers_left_for_current_prefix =
            reader.kmers_left_for_current_prefix.saturating_sub(1);
        reader.total_kmers_left = reader.total_kmers_left.saturating_sub(1);
        reader.suffix_number = reader.suffix_number.wrapping_add(1);

        if item.counter.wrapping_sub(cutoff_min) as u64 <= cutoff_range {
            if decoded_prefix_id != Some(reader.current_prefix) {
                let bytes = reader.current_prefix.to_be_bytes();
                let prefix_bytes = prefix_len.div_ceil(4);
                decoded_prefix.clear();
                append_packed_bases(
                    &mut decoded_prefix,
                    &bytes[bytes.len() - prefix_bytes..],
                    prefix_bytes * 4 - prefix_len,
                );
                decoded_prefix_id = Some(reader.current_prefix);
            }
            let out = cbundle_data_insert_slot(&mut reader.bundle_data);
            out.kmer.clear();
            out.kmer.push_str(&decoded_prefix);
            out.kmer.push_str(&item.kmer);
            out.counter = item.counter;
        }
    }
    !cbundle_data_empty(&reader.bundle_data)
}

#[derive(Debug)]
struct kmc1_output_file {
    destination: PathBuf,
    temporary: Option<PathBuf>,
    file: Option<BufWriter<File>>,
}

// These writers publish by renaming a sibling temporary file. Replacing
// a FIFO, socket or device would destroy the destination instead of writing to it.
fn replacement_destination(path: &std::path::Path) -> std::io::Result<PathBuf> {
    use std::io::{Error, ErrorKind};
    match std::fs::symlink_metadata(path) {
        Ok(_) => {
            let path = path.canonicalize()?;
            if !path.is_file() {
                return Err(Error::new(
                    ErrorKind::InvalidInput,
                    format!("expected regular output file: {}", path.display()),
                ));
            }
            Ok(path)
        }
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(path.to_owned()),
        Err(e) => Err(e),
    }
}

impl kmc1_output_file {
    fn create(destination: PathBuf) -> std::io::Result<Self> {
        static NEXT_FILE: AtomicU64 = AtomicU64::new(0);
        // Keep the old database readable until a transform has consumed its input.
        let destination = replacement_destination(&destination)?;
        let parent = destination
            .parent()
            .unwrap_or_else(|| std::path::Path::new("."));
        loop {
            let id = NEXT_FILE.fetch_add(1, Ordering::Relaxed);
            let temporary = parent.join(format!(".kmc-tools-{}-{id}", std::process::id()));
            match File::options()
                .write(true)
                .create_new(true)
                .open(&temporary)
            {
                Ok(file) => {
                    return Ok(Self {
                        destination,
                        temporary: Some(temporary),
                        file: Some(BufWriter::new(file)),
                    })
                }
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(error),
            }
        }
    }

    fn close(&mut self) -> std::io::Result<()> {
        self.flush()?;
        self.file = None;
        Ok(())
    }

    fn publish(&mut self) -> std::io::Result<()> {
        let temporary = self
            .temporary
            .as_ref()
            .ok_or(std::io::ErrorKind::NotFound)?;
        std::fs::rename(temporary, &self.destination)?;
        self.temporary = None;
        Ok(())
    }
}

impl Write for kmc1_output_file {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.file
            .as_mut()
            .ok_or(std::io::ErrorKind::BrokenPipe)?
            .write(data)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.file
            .as_mut()
            .ok_or(std::io::ErrorKind::BrokenPipe)?
            .flush()
    }
}

impl Drop for kmc1_output_file {
    fn drop(&mut self) {
        self.file = None;
        if let Some(temporary) = self.temporary.take() {
            let _ = std::fs::remove_file(temporary);
        }
    }
}

#[doc = "Original class: CKMC1SuffixFileWriter (KMC/kmc_tools/kmc1_db_writer.h:25)"]
#[derive(Debug)]
pub struct ckmc1_suffix_file_writer<W: Write> {
    pub output: W,
}

#[doc = "Original function: CKMC1SuffixFileWriter::CKMC1SuffixFileWriter (KMC/kmc_tools/kmc1_db_writer.h:28)"]
pub fn ckmc1_suffix_file_writer_ckmc1_suffix_file_writer<W: Write>(
    output: W,
) -> ckmc1_suffix_file_writer<W> {
    ckmc1_suffix_file_writer { output }
}

/// Run the suffix sink against a standalone queue.
pub fn ckmc1_suffix_file_writer_operator(
    writer: &mut ckmc1_suffix_file_writer<impl Write>,
    input_queue: &mut csuf_write_queue,
) -> Result<(), String> {
    ckmc1_suffix_file_writer_run(writer, || csuf_write_queue_pop(input_queue), drop)
}

#[doc = "Original function: CKMC1SuffixFileWriter::operator() (KMC/kmc_tools/kmc1_db_writer.h:33)"]
fn ckmc1_suffix_file_writer_run(
    writer: &mut ckmc1_suffix_file_writer<impl Write>,
    mut next: impl FnMut() -> Option<(Vec<u8>, u32)>,
    mut recycle: impl FnMut(Vec<u8>),
) -> Result<(), String> {
    while let Some((mut buffer, size)) = next() {
        let data = buffer
            .get(..size as usize)
            .ok_or("Error: invalid KMC1 suffix buffer size")?;
        writer
            .output
            .write_all(data)
            .map_err(|err| format!("Error while writing to kmc_suf file: {err}"))?;
        buffer.clear();
        recycle(buffer);
    }
    Ok(())
}

#[derive(Debug)]
struct kmc1_suffix_write_worker {
    sender: Option<std::sync::mpsc::SyncSender<(Vec<u8>, u32)>>,
    recycled: std::sync::mpsc::Receiver<Vec<u8>>,
    thread: Option<std::thread::JoinHandle<Result<kmc1_output_file, String>>>,
}

impl kmc1_suffix_write_worker {
    fn new(output: kmc1_output_file) -> Result<Self, String> {
        let (sender, receiver) =
            std::sync::mpsc::sync_channel::<(Vec<u8>, u32)>(SUFFIX_WRITE_QUEUE_CAPACITY as usize);
        let (recycle, recycled) = std::sync::mpsc::sync_channel::<Vec<u8>>(2);
        let thread = std::thread::Builder::new()
            .name("kmc1-suffix-writer".to_owned())
            .spawn(move || {
                let mut writer = ckmc1_suffix_file_writer_ckmc1_suffix_file_writer(output);
                ckmc1_suffix_file_writer_run(
                    &mut writer,
                    || receiver.recv().ok(),
                    |buffer| {
                        let _ = recycle.try_send(buffer);
                    },
                )?;
                Ok(writer.output)
            })
            .map_err(|err| format!("Error starting KMC1 suffix writer: {err}"))?;
        Ok(Self {
            sender: Some(sender),
            recycled,
            thread: Some(thread),
        })
    }

    fn finish(&mut self) -> Result<kmc1_output_file, String> {
        self.sender.take();
        self.thread
            .take()
            .ok_or("KMC1 suffix writer is closed")?
            .join()
            .map_err(|_| "KMC1 suffix writer failed".to_owned())?
    }
}

impl Drop for kmc1_suffix_write_worker {
    fn drop(&mut self) {
        if self.thread.is_some() {
            let _ = self.finish();
        }
    }
}

#[derive(Debug)]
struct kmc1_write_preparer {
    pending: Option<std::sync::mpsc::SyncSender<cbundle_data>>,
    recycled: std::sync::mpsc::Receiver<cbundle_data>,
    thread: Option<std::thread::JoinHandle<Result<ckmc1_db_writer, String>>>,
}

impl kmc1_write_preparer {
    fn new(mut writer: ckmc1_db_writer) -> Result<Self, String> {
        let (pending, bundles) = std::sync::mpsc::sync_channel::<cbundle_data>(4);
        let (recycle, recycled) = std::sync::mpsc::sync_channel(4);
        let thread = std::thread::Builder::new()
            .name("kmc1-output-preparer".to_owned())
            .spawn(move || {
                while let Ok(mut data) = bundles.recv() {
                    for item in &data.kmers_with_counters[data.get_pos..data.insert_pos] {
                        ckmc1_db_writer_add_kmer(&mut writer, &item.kmer, item.counter)?;
                    }
                    cbundle_data_clear(&mut data);
                    let _ = recycle.try_send(data);
                }
                Ok(writer)
            })
            .map_err(|error| format!("Error starting KMC1 output preparer: {error}"))?;
        Ok(Self {
            pending: Some(pending),
            recycled,
            thread: Some(thread),
        })
    }

    fn send(&mut self, data: &mut cbundle_data) -> Result<(), String> {
        if cbundle_data_empty(data) {
            cbundle_data_clear(data);
            return Ok(());
        }
        let mut next = self
            .recycled
            .try_recv()
            .unwrap_or_else(|_| cbundle_data_cbundle_data(data.size as u32));
        next.size = data.size;
        if self
            .pending
            .as_ref()
            .ok_or("KMC1 output preparer is closed")?
            .send(std::mem::replace(data, next))
            .is_err()
        {
            self.join()?;
            return Err("Error while queuing a KMC1 output bundle".to_owned());
        }
        Ok(())
    }

    fn join(&mut self) -> Result<ckmc1_db_writer, String> {
        self.pending.take();
        self.thread
            .take()
            .ok_or("KMC1 output preparer is closed")?
            .join()
            .map_err(|_| "KMC1 output preparer failed".to_owned())?
    }
}

impl Drop for kmc1_write_preparer {
    fn drop(&mut self) {
        if self.thread.is_some() {
            // The returned writer still owns unpublished temporary files.
            let _ = self.join();
        }
    }
}

#[doc = "Original class: CKMC1DbWriter (KMC/kmc_tools/kmc1_db_writer.h:55)"]
#[derive(Debug, Default)]
pub struct ckmc1_db_writer {
    pub header: ckmer_file_header,
    pub output_desc: coutput_desc,
    pub lut_prefix_len: u32,
    pub current_prefix: u32,
    pub counter_size: u32,
    pub pre_buff: Vec<u64>,
    pub suf_buff: Vec<u8>,
    pub added_kmers: u64,
    pub suffix_rec_bytes: u32,
    pub suf_pos: u32,
    pub pre_pos: u32,
    pub pre_buff_size: u32,
    pub suf_buff_size: u32,
    pub suf_buf_queue: csuf_write_queue,
    pub started: bool,
    prefix_out: Option<kmc1_output_file>,
    suffix_writer: Option<kmc1_suffix_write_worker>,
    preparer: Option<kmc1_write_preparer>,
}

#[doc = "Original function: CKMC1DbWriter::CKMC1DbWriter (KMC/kmc_tools/kmc1_db_writer.h:113)"]
pub fn ckmc1_db_writer_ckmc1_db_writer(
    output_desc: &coutput_desc,
    header: &ckmer_file_header,
) -> ckmc1_db_writer {
    let max_value = if output_desc.counter_value != 0 {
        output_desc.counter_value
    } else {
        u64::from(output_desc.counter_max).min(output_desc.cutoff_max)
    };
    let counter_size = (u64::BITS - max_value.leading_zeros())
        .div_ceil(8)
        .clamp(1, 4);
    let mut writer = ckmc1_db_writer {
        header: header.clone(),
        output_desc: output_desc.clone(),
        lut_prefix_len: header.lut_prefix_len,
        counter_size,
        ..ckmc1_db_writer::default()
    };
    if writer.lut_prefix_len == 0 {
        writer.lut_prefix_len = ckmc1_db_writer_calc_lut_prefix_len(std::slice::from_ref(header));
    }
    writer.suffix_rec_bytes = ((header.kmer_len.wrapping_sub(writer.lut_prefix_len)) / 4)
        .wrapping_add(writer.counter_size);
    writer.pre_buff_size = KMC1_DB_WRITER_PREFIX_BUFF_BYTES / 8;
    writer.suf_buff_size = KMC1_DB_WRITER_SUFFIX_BUFF_BYTES / writer.suffix_rec_bytes.max(1);
    writer
}

#[doc = "Original function: CKMC1DbWriter::Process (KMC/kmc_tools/kmc1_db_writer.h:178)"]
pub fn ckmc1_db_writer_process(
    writer: &mut ckmc1_db_writer,
    bundle: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) -> Result<bool, String> {
    ckmc1_db_writer_multi_optput_init(writer)?;
    while !cbundle_finished(bundle, progress) {
        ckmc1_db_writer_multi_optput_add_result_part_bundle(writer, bundle)?;
    }
    if let Some(error) = cbundle_read_error(bundle) {
        return Err(error);
    }
    ckmc1_db_writer_multi_optput_finish(writer)?;
    Ok(true)
}

#[doc = "Original function: CKMC1DbWriter::MultiOptputInit (KMC/kmc_tools/kmc1_db_writer.h:229)"]
pub fn ckmc1_db_writer_multi_optput_init(writer: &mut ckmc1_db_writer) -> Result<(), String> {
    if writer.started {
        return Ok(());
    }
    ckmc1_db_writer_open_outputs(writer)?;
    let active = std::mem::take(writer);
    writer.header = active.header.clone();
    writer.output_desc = active.output_desc.clone();
    writer.lut_prefix_len = active.lut_prefix_len;
    writer.counter_size = active.counter_size;
    writer.suffix_rec_bytes = active.suffix_rec_bytes;
    writer.pre_buff_size = active.pre_buff_size;
    writer.suf_buff_size = active.suf_buff_size;
    writer.preparer = Some(kmc1_write_preparer::new(active)?);
    writer.started = true;
    Ok(())
}

fn ckmc1_db_writer_open_outputs(writer: &mut ckmc1_db_writer) -> Result<(), String> {
    let output_prefix = &writer.output_desc.file_src;
    let prefix_file = format!("{output_prefix}.kmc_pre");
    let suffix_file = format!("{output_prefix}.kmc_suf");
    let mut prefix = kmc1_output_file::create(PathBuf::from(&prefix_file))
        .map_err(|err| format!("Error: cannot open file : {prefix_file}: {err}"))?;
    let mut suffix = kmc1_output_file::create(PathBuf::from(&suffix_file))
        .map_err(|err| format!("Error: cannot open file : {suffix_file}: {err}"))?;
    ckmc1_db_writer_start_writing(&mut prefix, &mut suffix)?;
    writer.suffix_writer = Some(kmc1_suffix_write_worker::new(suffix)?);
    writer.prefix_out = Some(prefix);
    writer.pre_buff.clear();
    writer.pre_buff.push(0);
    writer.suf_buff.clear();
    writer.current_prefix = 0;
    writer.added_kmers = 0;
    writer.suf_pos = 0;
    writer.pre_pos = 1;
    csuf_write_queue_init(
        &mut writer.suf_buf_queue,
        writer.suf_buff_size * writer.suffix_rec_bytes,
        SUFFIX_WRITE_QUEUE_CAPACITY,
    );
    writer.started = true;
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::MultiOptputAddResultPart (KMC/kmc_tools/kmc1_db_writer.h:251)"]
pub fn ckmc1_db_writer_multi_optput_add_result_part_output_bundle(
    writer: &mut ckmc1_db_writer,
    bundle: &mut coutput_bundle,
) -> Result<(), String> {
    if let Some(preparer) = &mut writer.preparer {
        return preparer.send(&mut bundle.bundle.data);
    }
    while !cbundle_data_empty(&bundle.bundle.data) {
        let kmer = cbundle_data_top_kmer(&bundle.bundle.data).unwrap_or_default();
        let counter = cbundle_data_top_counter(&bundle.bundle.data).unwrap_or_default();
        ckmc1_db_writer_add_kmer(writer, kmer, counter)?;
        cbundle_data_pop(&mut bundle.bundle.data);
    }
    cbundle_data_clear(&mut bundle.bundle.data);
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::MultiOptputAddResultPart (KMC/kmc_tools/kmc1_db_writer.h:256)"]
pub fn ckmc1_db_writer_multi_optput_add_result_part_bundle(
    writer: &mut ckmc1_db_writer,
    bundle: &mut cbundle_27145af4,
) -> Result<(), String> {
    if let Some(preparer) = &mut writer.preparer {
        return preparer.send(&mut bundle.data);
    }
    while !cbundle_empty(bundle) {
        let kmer = cbundle_top_kmer(bundle).unwrap_or_default();
        let counter = cbundle_top_counter(bundle).unwrap_or_default();
        ckmc1_db_writer_add_kmer(writer, kmer, counter)?;
        cbundle_pop(bundle);
    }
    cbundle_data_clear(&mut bundle.data);
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::MultiOptputFinish (KMC/kmc_tools/kmc1_db_writer.h:261)"]
pub fn ckmc1_db_writer_multi_optput_finish(writer: &mut ckmc1_db_writer) -> Result<(), String> {
    ckmc1_db_writer_finish_writing(writer)
}

#[doc = "Original function: CKMC1DbWriter::write_header_part (KMC/kmc_tools/kmc1_db_writer.h:282)"]
pub fn ckmc1_db_writer_write_header_part<T: Into<u64> + Copy>(data: T, out: &mut Vec<u8>) {
    let value = data.into();
    for i in 0..std::mem::size_of::<T>() {
        out.push(((value >> (i << 3)) & 0xff) as u8);
    }
}

#[doc = "Original function: CKMC1DbWriter::start_writing (KMC/kmc_tools/kmc1_db_writer.h:296)"]
pub fn ckmc1_db_writer_start_writing(
    prefix_out: &mut impl Write,
    suffix_out: &mut impl Write,
) -> Result<(), String> {
    prefix_out
        .write_all(b"KMCP")
        .map_err(|err| format!("Error while writing starting KMCP marker: {err}"))?;
    suffix_out
        .write_all(b"KMCS")
        .map_err(|err| format!("Error while writing starting KMCS marker: {err}"))
}

#[doc = "Original function: CKMC1DbWriter::finish_writing (KMC/kmc_tools/kmc1_db_writer.h:311)"]
pub fn ckmc1_db_writer_finish_writing(writer: &mut ckmc1_db_writer) -> Result<(), String> {
    if !writer.started {
        ckmc1_db_writer_open_outputs(writer)?;
    }
    if let Some(mut preparer) = writer.preparer.take() {
        *writer = preparer.join()?;
    }
    let kmer_len = writer.header.kmer_len;
    let lut_prefix_len = writer.lut_prefix_len.min(kmer_len);
    let max_prefix = 1u32.wrapping_shl(lut_prefix_len.wrapping_mul(2));
    let prefix = writer
        .prefix_out
        .as_mut()
        .ok_or("KMC1 prefix writer is closed")?;
    while writer.current_prefix < max_prefix.wrapping_sub(1) {
        writer.pre_buff.push(writer.added_kmers);
        writer.pre_pos += 1;
        writer.current_prefix += 1;
        if writer.pre_pos == writer.pre_buff_size {
            ckmc1_db_writer_store_pre_buf(&mut writer.pre_buff, &mut writer.pre_pos, prefix)?;
        }
    }
    ckmc1_db_writer_store_pre_buf(&mut writer.pre_buff, &mut writer.pre_pos, prefix)?;
    let max_count = writer.output_desc.cutoff_max;
    let min_count = writer.output_desc.cutoff_min;
    let mut header_bytes = Vec::new();
    ckmc1_db_writer_write_header_part(kmer_len, &mut header_bytes);
    ckmc1_db_writer_write_header_part(writer.header.mode, &mut header_bytes);
    ckmc1_db_writer_write_header_part(writer.counter_size, &mut header_bytes);
    ckmc1_db_writer_write_header_part(lut_prefix_len, &mut header_bytes);
    ckmc1_db_writer_write_header_part(min_count, &mut header_bytes);
    ckmc1_db_writer_write_header_part(max_count as u32, &mut header_bytes);
    ckmc1_db_writer_write_header_part(writer.added_kmers, &mut header_bytes);
    header_bytes.push(u8::from(!writer.header.both_strands));
    header_bytes.extend_from_slice(&[0; 3]);
    ckmc1_db_writer_write_header_part((max_count >> 32) as u32, &mut header_bytes);
    header_bytes.extend_from_slice(&[0; 24]);
    ckmc1_db_writer_write_header_part(64u32, &mut header_bytes);
    header_bytes.extend_from_slice(b"KMCP");
    prefix
        .write_all(&header_bytes)
        .map_err(|err| err.to_string())?;
    prefix.close().map_err(|err| err.to_string())?;

    ckmc1_db_writer_send_suf_buf_to_queue(writer)?;
    csuf_write_queue_mark_completed(&mut writer.suf_buf_queue);
    let mut suffix = writer
        .suffix_writer
        .as_mut()
        .ok_or("KMC1 suffix writer is closed")?
        .finish()?;
    suffix.write_all(b"KMCS").map_err(|err| err.to_string())?;
    suffix.close().map_err(|err| err.to_string())?;

    // Publish the header after the suffix and leave both files closed.
    suffix.publish().map_err(|err| err.to_string())?;
    writer
        .prefix_out
        .as_mut()
        .ok_or("KMC1 prefix writer is closed")?
        .publish()
        .map_err(|err| err.to_string())?;
    writer.prefix_out = None;
    writer.suffix_writer = None;
    writer.started = false;
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::add_kmer (KMC/kmc_tools/kmc1_db_writer.h:375)"]
pub fn ckmc1_db_writer_add_kmer(
    writer: &mut ckmc1_db_writer,
    kmer: &str,
    mut counter: u32,
) -> Result<(), String> {
    if let Some(preparer) = &mut writer.preparer {
        let mut part = cbundle_data_cbundle_data(1);
        cbundle_data_insert(&mut part, kmer.to_owned(), counter);
        return preparer.send(&mut part);
    }
    if writer.output_desc.counter_value != 0 {
        counter = writer.output_desc.counter_value as u32;
    } else {
        if counter < writer.output_desc.cutoff_min
            || u64::from(counter) > writer.output_desc.cutoff_max
        {
            return Ok(());
        }
        if counter > writer.output_desc.counter_max {
            counter = writer.output_desc.counter_max;
        }
    }
    let mut kmer_prefix = 0u32;
    for base in kmer.bytes().take(writer.lut_prefix_len as usize) {
        let code = match base {
            b'A' | b'a' => 0u32,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 0,
        };
        kmer_prefix = (kmer_prefix << 2) | code;
    }
    while writer.current_prefix < kmer_prefix {
        writer.pre_buff.push(writer.added_kmers);
        writer.current_prefix = writer.current_prefix.wrapping_add(1);
        writer.pre_pos += 1;
        if writer.pre_pos == writer.pre_buff_size {
            let prefix = writer
                .prefix_out
                .as_mut()
                .ok_or("KMC1 prefix writer is closed")?;
            ckmc1_db_writer_store_pre_buf(&mut writer.pre_buff, &mut writer.pre_pos, prefix)?;
        }
    }
    let suffix = &kmer.as_bytes()[writer.lut_prefix_len.min(kmer.len() as u32) as usize..];
    for chunk in suffix.chunks(4) {
        let mut byte = 0u8;
        for i in 0..4 {
            let code = chunk.get(i).copied().map_or(0, |base| match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 0,
            });
            byte |= code << (6 - 2 * i);
        }
        writer.suf_buff.push(byte);
    }
    for b in 0..writer.counter_size {
        writer.suf_buff.push(((counter >> (8 * b)) & 0xff) as u8);
    }
    writer.suf_pos = writer.suf_pos.wrapping_add(1);
    if writer.suf_pos == writer.suf_buff_size {
        ckmc1_db_writer_send_suf_buf_to_queue(writer)?;
    }
    writer.added_kmers = writer.added_kmers.wrapping_add(1);
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::store_pre_buf (KMC/kmc_tools/kmc1_db_writer.h:407)"]
pub fn ckmc1_db_writer_store_pre_buf(
    pre_buff: &mut Vec<u64>,
    pre_pos: &mut u32,
    prefix_out: &mut impl Write,
) -> Result<(), String> {
    for entry in pre_buff.iter().take(*pre_pos as usize) {
        prefix_out
            .write_all(&entry.to_le_bytes())
            .map_err(|err| format!("Error while writing to kmc_pre file: {err}"))?;
    }
    pre_buff.clear();
    *pre_pos = 0;
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::send_suf_buf_to_queue (KMC/kmc_tools/kmc1_db_writer.h:418)"]
pub fn ckmc1_db_writer_send_suf_buf_to_queue(writer: &mut ckmc1_db_writer) -> Result<(), String> {
    if writer.suf_pos == 0 {
        return Ok(());
    }
    let size = writer.suffix_rec_bytes.wrapping_mul(writer.suf_pos);
    if let Some(worker) = writer.suffix_writer.as_mut() {
        let next = worker
            .recycled
            .try_recv()
            .unwrap_or_else(|_| Vec::with_capacity(writer.suf_buf_queue.buf_size as usize));
        let buffer = std::mem::replace(&mut writer.suf_buff, next);
        let sent = worker
            .sender
            .as_ref()
            .ok_or("KMC1 suffix writer is closed")?
            .send((buffer, size));
        if sent.is_err() {
            worker.finish()?;
            return Err("Error while queuing KMC1 suffixes".to_owned());
        }
        writer.suf_pos = 0;
        return Ok(());
    }
    if !csuf_write_queue_push(&mut writer.suf_buf_queue, &mut writer.suf_buff, size) {
        return Err("Error while queuing KMC1 suffixes".to_string());
    }
    writer.suf_pos = 0;
    Ok(())
}

#[doc = "Original function: CKMC1DbWriter::calc_lut_prefix_len (KMC/kmc_tools/kmc1_db_writer.h:425)"]
pub fn ckmc1_db_writer_calc_lut_prefix_len(headers: &[ckmer_file_header]) -> u32 {
    let mut best_lut_prefix_len_inputs = Vec::with_capacity(headers.len());
    for header in headers {
        let mut best_lut_prefix_len = 0;
        let mut best_mem_amount = 1u64 << 62;
        for lut_prefix_len in 1u32..16 {
            let suffix_len = header.kmer_len.wrapping_sub(lut_prefix_len);
            if suffix_len % 4 != 0 {
                continue;
            }
            let suf_mem = header.total_kmers.wrapping_mul(u64::from(suffix_len)) / 4;
            let lut_mem = (1u64 << (2 * lut_prefix_len)) * std::mem::size_of::<u64>() as u64;
            let mem_amount = suf_mem.wrapping_add(lut_mem);
            if mem_amount < best_mem_amount {
                best_lut_prefix_len = lut_prefix_len;
                best_mem_amount = mem_amount;
            }
        }
        best_lut_prefix_len_inputs.push(best_lut_prefix_len);
    }
    best_lut_prefix_len_inputs.into_iter().max().unwrap_or(0)
}
#[doc = "Original class: CKMC2DbReaderSorted (KMC/kmc_tools/kmc2_db_reader.h:29)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc2_db_reader_sorted {}

#[doc = "Original class: CBin (KMC/kmc_tools/kmc2_db_reader.h:31)"]
#[derive(Clone, Debug, Default)]
pub struct cbin {}

#[doc = "Original struct: CBinBuff (KMC/kmc_tools/kmc2_db_reader.h:35)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_buff {
    pub buf: Vec<u8>,
    pub size: u32,
}

#[doc = "Original function: CBinBuff::CBinBuff (KMC/kmc_tools/kmc2_db_reader.h:39)"]
pub fn cbin_buff_cbin_buff() -> cbin_buff {
    cbin_buff::default()
}

#[doc = "Original function: CBinBuff::CBinBuff (KMC/kmc_tools/kmc2_db_reader.h:45)"]
pub fn cbin_buff_cbin_buff_0e3dfc89(buf: Vec<u8>, size: u32) -> cbin_buff {
    cbin_buff { buf, size }
}

#[doc = "Original function: CBinBuff::operator= (KMC/kmc_tools/kmc2_db_reader.h:53)"]
pub fn cbin_buff_move_assign(dst: &mut cbin_buff, rhs: &mut cbin_buff) {
    if std::ptr::eq(dst, rhs) {
        return;
    }
    dst.buf = std::mem::take(&mut rhs.buf);
    dst.size = rhs.size;
    rhs.size = 0;
}

#[doc = "Original class: CBinBufProvider (KMC/kmc_tools/kmc2_db_reader.h:82)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_buf_provider {
    pub internal_bufs: Vec<cbin_buff>,
    pub desc: Vec<(u64, u64, bool)>,
    pub to_read: VecDeque<(u32, u64, u32)>,
    pub bins_left_to_read: u32,
    pub max_bin_bytes: u32,
    pub rec_size: u32,
    pub forced_to_finish: bool,
}

#[doc = "Original function: CBinBufProvider::init (KMC/kmc_tools/kmc2_db_reader.h:283)"]
pub fn cbin_buf_provider_init(provider: &mut cbin_buf_provider, bins: &mut [cbin_a5ba23e0]) {
    provider.internal_bufs.clear();
    provider.desc.clear();
    provider.to_read.clear();
    provider.forced_to_finish = false;
    provider.rec_size = bins.first().map(cbin_a5ba23e0_get_record_size).unwrap_or(1);
    if provider.rec_size == 0 || provider.rec_size > KMC2_BIN_BUFFER_BYTES {
        provider.forced_to_finish = true;
        provider.bins_left_to_read = 0;
        return;
    }
    provider.max_bin_bytes =
        KMC2_BIN_BUFFER_BYTES / provider.rec_size.max(1) * provider.rec_size.max(1);
    provider.bins_left_to_read = bins.len() as u32;

    for bin in bins.iter_mut() {
        let start = cbin_a5ba23e0_get_kmer_number_start(bin);
        let end = cbin_a5ba23e0_get_kmer_number_end(bin);
        let max_records = u64::from(provider.max_bin_bytes / provider.rec_size.max(1));
        let mem = end.wrapping_sub(start).min(max_records) as u32 * provider.rec_size;
        provider.internal_bufs.push(cbin_buff {
            buf: vec![0; mem as usize],
            size: mem,
        });
        provider.desc.push((start, end, true));
        cbin_a5ba23e0_set_bin_buff(
            bin,
            cbin_buff {
                buf: vec![0; mem as usize],
                size: mem,
            },
        );
    }

    for bin_id in 0..provider.desc.len() {
        let (current, end, _) = provider.desc[bin_id];
        let kmers_left = end.wrapping_sub(current);
        if kmers_left != 0 {
            let kmers_to_read =
                kmers_left.min(u64::from(provider.max_bin_bytes / provider.rec_size));
            let size = (kmers_to_read as u32).wrapping_mul(provider.rec_size);
            provider.internal_bufs[bin_id].size = size;
            provider.to_read.push_back((
                bin_id as u32,
                4u64.wrapping_add(current.wrapping_mul(u64::from(provider.rec_size))),
                size,
            ));
            provider.desc[bin_id].0 = provider.desc[bin_id].0.wrapping_add(kmers_to_read);
        } else {
            provider.bins_left_to_read = provider.bins_left_to_read.saturating_sub(1);
        }
    }
}

#[doc = "Original function: CBinBufProvider::pop (KMC/kmc_tools/kmc2_db_reader.h:106)"]
pub fn cbin_buf_provider_pop(
    provider: &mut cbin_buf_provider,
    bin_id: u32,
    bin_buf: &mut cbin_buff,
) -> bool {
    if provider.forced_to_finish || bin_id as usize >= provider.internal_bufs.len() {
        return false;
    }
    std::mem::swap(bin_buf, &mut provider.internal_bufs[bin_id as usize]);
    provider.desc[bin_id as usize].2 = true;
    let (current, end, _) = provider.desc[bin_id as usize];
    let kmers_left = end.wrapping_sub(current);
    if kmers_left != 0 {
        let kmers_to_read = kmers_left.min(u64::from(provider.max_bin_bytes / provider.rec_size));
        let size = (kmers_to_read as u32).wrapping_mul(provider.rec_size);
        provider.internal_bufs[bin_id as usize].size = size;
        provider.to_read.push_back((
            bin_id,
            4u64.wrapping_add(current.wrapping_mul(u64::from(provider.rec_size))),
            size,
        ));
        provider.desc[bin_id as usize].0 =
            provider.desc[bin_id as usize].0.wrapping_add(kmers_to_read);
    } else {
        provider.bins_left_to_read = provider.bins_left_to_read.saturating_sub(1);
    }
    true
}

#[doc = "Original function: CBinBufProvider::notify_bin_filled (KMC/kmc_tools/kmc2_db_reader.h:133)"]
pub fn cbin_buf_provider_notify_bin_filled(provider: &mut cbin_buf_provider, bin_id: u32) {
    if let Some(desc) = provider.desc.get_mut(bin_id as usize) {
        desc.2 = false;
    }
}

#[doc = "Original function: CBinBufProvider::get_next_to_read (KMC/kmc_tools/kmc2_db_reader.h:140)"]
pub fn cbin_buf_provider_get_next_to_read(
    provider: &mut cbin_buf_provider,
) -> Option<(u32, u64, u32)> {
    if provider.forced_to_finish {
        None
    } else {
        provider.to_read.pop_front()
    }
}

#[doc = "Original function: CBinBufProvider::force_to_finish (KMC/kmc_tools/kmc2_db_reader.h:151)"]
pub fn cbin_buf_provider_force_to_finish(provider: &mut cbin_buf_provider) {
    provider.forced_to_finish = true;
}

#[doc = "Original class: CSufBinReader (KMC/kmc_tools/kmc2_db_reader.h:167)"]
#[derive(Clone, Debug, Default)]
pub struct csuf_bin_reader {
    pub file: Option<Arc<Mutex<File>>>,
    worker: Option<Arc<sorted_block_reader>>,
}

#[derive(Clone, Debug, Default)]
pub struct cbin_data_source {
    pub buf_provider: cbin_buf_provider,
    pub suf_reader: csuf_bin_reader,
}

#[doc = "Original function: CSufBinReader::CSufBinReader (KMC/kmc_tools/kmc2_db_reader.h:172)"]
pub fn csuf_bin_reader_csuf_bin_reader(file: File) -> csuf_bin_reader {
    csuf_bin_reader {
        file: Some(Arc::new(Mutex::new(file))),
        worker: None,
    }
}

#[doc = "Original function: CSufBinReader::operator() (KMC/kmc_tools/kmc2_db_reader.h:178)"]
pub fn csuf_bin_reader_operator(
    reader: &mut csuf_bin_reader,
    provider: &mut cbin_buf_provider,
) -> bool {
    if provider.to_read.is_empty() {
        return true;
    }
    let Some(file) = &reader.file else {
        return false;
    };
    while let Some((bin_id, file_pos, size)) = cbin_buf_provider_get_next_to_read(provider) {
        let Some(internal) = provider.internal_bufs.get_mut(bin_id as usize) else {
            return false;
        };
        let ok = if let Some(worker) = &reader.worker {
            worker.read(file_pos, size, &mut internal.buf)
        } else {
            sorted_read_block(file, file_pos, size, &mut internal.buf)
        };
        if !ok {
            return false;
        }
        internal.size = size;
        cbin_buf_provider_notify_bin_filled(provider, bin_id);
    }
    true
}

#[doc = "Original class: CKmerPQ (KMC/kmc_tools/kmc2_db_reader.h:198)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_pq {}

#[doc = "Original class: CBin (KMC/kmc_tools/kmc2_db_reader.h:199)"]
#[derive(Clone, Debug, Default)]
pub struct cbin_a5ba23e0 {
    pub bin_id: u32,
    pub lut: Vec<u64>,
    pub pos: u32,
    pub bin_buff: cbin_buff,
    pub kmer_number_start: u64,
    pub kmer_number_end: u64,
    pub kmers_left: u64,
    pub kmers_left_for_current_prefix: u64,
    pub prefix_pos: u64,
    pub lut_prefix_len: u32,
    pub suffix_bytes: u32,
    pub counter_size: u32,
    pub cutoff_min: u32,
    pub cutoff_range: u64,
    pub record_size: u32,
}

#[doc = "Original function: CBin::CBin (KMC/kmc_tools/kmc2_db_reader.h:554)"]
pub fn cbin_a5ba23e0_cbin(bin_id: u32, lut: &[u64], record_size: u32) -> cbin_a5ba23e0 {
    let kmer_number_start = *lut.first().unwrap_or(&0);
    let kmer_number_end = *lut.last().unwrap_or(&kmer_number_start);
    cbin_a5ba23e0 {
        bin_id,
        lut: lut.to_vec(),
        kmer_number_start,
        kmer_number_end,
        kmers_left: kmer_number_end.wrapping_sub(kmer_number_start),
        kmers_left_for_current_prefix: lut
            .get(1)
            .copied()
            .unwrap_or(kmer_number_start)
            .wrapping_sub(kmer_number_start),
        record_size,
        ..cbin_a5ba23e0::default()
    }
}

pub fn cbin_a5ba23e0_next_kmer<const WORDS: usize>(
    bin: &mut cbin_a5ba23e0,
    source: Option<&mut cbin_data_source>,
) -> Option<(ckmer<WORDS>, u32)> {
    cbin_next_kmer::<WORDS, 0>(bin, source)
}

#[doc = "Original function: CBin::NextKmer (KMC/kmc_tools/kmc2_db_reader.h:586)"]
#[inline(always)]
fn cbin_next_kmer<const WORDS: usize, const RECORD_BYTES: usize>(
    bin: &mut cbin_a5ba23e0,
    mut source: Option<&mut cbin_data_source>,
) -> Option<(ckmer<WORDS>, u32)> {
    while bin.kmers_left != 0 {
        if bin.pos >= bin.bin_buff.size {
            let source = source.as_deref_mut()?;
            if !csuf_bin_reader_operator(&mut source.suf_reader, &mut source.buf_provider)
                || !cbin_a5ba23e0_reload_suf_buf(bin, &mut source.buf_provider)
            {
                return None;
            }
        }
        while bin.kmers_left_for_current_prefix == 0 {
            bin.prefix_pos = bin.prefix_pos.wrapping_add(1);
            let prefix = bin.prefix_pos as usize;
            let entries = bin.lut.get(prefix..prefix + 2)?;
            bin.kmers_left_for_current_prefix = entries[1].wrapping_sub(entries[0]);
        }
        if RECORD_BYTES != 0 {
            // CKmer::load_fast reads a whole word. Zero-pad only the final
            // short record instead of reading beyond the buffer.
            let bytes = bin.bin_buff.buf.get(bin.pos as usize..)?;
            let word = if let Some(full) = bytes.first_chunk::<8>() {
                u64::from_be_bytes(*full)
            } else {
                let mut padded = [0; 8];
                padded[..RECORD_BYTES].copy_from_slice(bytes.get(..RECORD_BYTES)?);
                u64::from_be_bytes(padded)
            };
            let counter = u32::from((word >> ((8 - RECORD_BYTES) * 8)) as u8);
            bin.pos += RECORD_BYTES as u32;
            bin.kmers_left -= 1;
            bin.kmers_left_for_current_prefix -= 1;
            if counter.wrapping_sub(bin.cutoff_min) as u64 <= bin.cutoff_range {
                let kmer = ckmer::from_kmc2_word(
                    bin.prefix_pos,
                    bin.lut_prefix_len,
                    word,
                    RECORD_BYTES - 1,
                );
                return Some((kmer, counter));
            }
            continue;
        }
        let record_pos = bin.pos as usize;
        let record_size = bin.record_size as usize;
        let suffix_bytes = bin.suffix_bytes as usize;
        let counter_bytes = bin.counter_size as usize;
        if record_size == 0 || record_pos + record_size > bin.bin_buff.buf.len() {
            return None;
        }
        let record = &bin.bin_buff.buf[record_pos..];
        let word = if WORDS == 1 && suffix_bytes < 8 && counter_bytes == 1 && record.len() >= 8 {
            Some(u64::from_be_bytes(record[..8].try_into().unwrap()))
        } else {
            None
        };
        let counter = if let Some(word) = word {
            u32::from((word >> (56 - suffix_bytes * 8)) as u8)
        } else {
            match &record[suffix_bytes..suffix_bytes + counter_bytes] {
                [] => 1,
                &[a] => u32::from(a),
                &[a, b] => u32::from(u16::from_le_bytes([a, b])),
                &[a, b, c] => u32::from_le_bytes([a, b, c, 0]),
                &[a, b, c, d] => u32::from_le_bytes([a, b, c, d]),
                bytes => {
                    let mut counter = 0u32;
                    for &byte in bytes.iter().rev() {
                        counter = (counter << 8) | u32::from(byte);
                    }
                    counter
                }
            }
        };
        bin.pos = bin.pos.wrapping_add(bin.record_size);
        bin.kmers_left = bin.kmers_left.wrapping_sub(1);
        bin.kmers_left_for_current_prefix = bin.kmers_left_for_current_prefix.wrapping_sub(1);
        if bin.counter_size == 0 || counter.wrapping_sub(bin.cutoff_min) as u64 <= bin.cutoff_range
        {
            let kmer = if let Some(word) = word {
                ckmer::from_kmc2_word(bin.prefix_pos, bin.lut_prefix_len, word, suffix_bytes)
            } else {
                ckmer::from_kmc2_record(bin.prefix_pos, bin.lut_prefix_len, record, suffix_bytes)
            };
            return Some((kmer, counter));
        }
    }
    None
}

#[doc = "Original function: CBin::get_kmer_number_start (KMC/kmc_tools/kmc2_db_reader.h:207)"]
pub fn cbin_a5ba23e0_get_kmer_number_start(bin: &cbin_a5ba23e0) -> u64 {
    bin.kmer_number_start
}

#[doc = "Original function: CBin::get_kmers_left (KMC/kmc_tools/kmc2_db_reader.h:212)"]
pub fn cbin_a5ba23e0_get_kmers_left(bin: &cbin_a5ba23e0) -> u64 {
    bin.kmers_left
}

#[doc = "Original function: CBin::get_kmer_number_end (KMC/kmc_tools/kmc2_db_reader.h:217)"]
pub fn cbin_a5ba23e0_get_kmer_number_end(bin: &cbin_a5ba23e0) -> u64 {
    bin.kmer_number_end
}

#[doc = "Original function: CBin::get_record_size (KMC/kmc_tools/kmc2_db_reader.h:222)"]
pub fn cbin_a5ba23e0_get_record_size(bin: &cbin_a5ba23e0) -> u32 {
    bin.record_size
}

#[doc = "Original function: CBin::set_bin_buff (KMC/kmc_tools/kmc2_db_reader.h:227)"]
pub fn cbin_a5ba23e0_set_bin_buff(bin: &mut cbin_a5ba23e0, bin_buff: cbin_buff) {
    bin.pos = bin_buff.size;
    bin.bin_buff = bin_buff;
}

#[doc = "Original function: CBin::reload_suf_buf (KMC/kmc_tools/kmc2_db_reader.h:621)"]
pub fn cbin_a5ba23e0_reload_suf_buf(
    bin: &mut cbin_a5ba23e0,
    provider: &mut cbin_buf_provider,
) -> bool {
    let ok = cbin_buf_provider_pop(provider, bin.bin_id, &mut bin.bin_buff);
    if ok {
        bin.pos = 0;
    }
    ok
}

#[doc = "Original class: CKmerPQ (KMC/kmc_tools/kmc2_db_reader.h:340)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_pq_154a011b<const WORDS: usize = 8, K = String> {
    pub elems: BinaryHeap<Reverse<(ckmer<WORDS>, u32, u32)>>,
    bundle: cbundle_data<K>,
}

#[doc = "Original function: CKmerPQ::CKmerPQ (KMC/kmc_tools/kmc2_db_reader.h:640)"]
pub fn ckmer_pq_154a011b_ckmer_pq<const WORDS: usize>(no_of_bins: u32) -> ckmer_pq_154a011b<WORDS> {
    ckmer_pq_with_capacity(no_of_bins)
}

fn ckmer_pq_with_capacity<const WORDS: usize, K: Default>(
    no_of_bins: u32,
) -> ckmer_pq_154a011b<WORDS, K> {
    ckmer_pq_154a011b {
        elems: BinaryHeap::with_capacity(no_of_bins as usize),
        bundle: cbundle_data::default(),
    }
}

#[doc = "Original function: CKmerPQ::reset (KMC/kmc_tools/kmc2_db_reader.h:656)"]
pub fn ckmer_pq_154a011b_reset<const WORDS: usize>(pq: &mut ckmer_pq_154a011b<WORDS>) {
    pq.elems.clear();
}

#[doc = "Original function: CKmerPQ::init_add (KMC/kmc_tools/kmc2_db_reader.h:767)"]
pub fn ckmer_pq_154a011b_init_add<const WORDS: usize, K>(
    pq: &mut ckmer_pq_154a011b<WORDS, K>,
    index: usize,
    bin: &mut cbin_a5ba23e0,
    source: Option<&mut cbin_data_source>,
) {
    if let Some((kmer, counter)) = cbin_a5ba23e0_next_kmer(bin, source) {
        pq.elems.push(Reverse((kmer, index as u32, counter)));
    }
}

pub fn ckmer_pq_154a011b_process<const WORDS: usize>(
    pq: &mut ckmer_pq_154a011b<WORDS>,
    bins: &mut [cbin_a5ba23e0],
    output_queue: &mut ccircular_queue,
    source: Option<&mut cbin_data_source>,
) {
    ckmer_pq_process::<WORDS, _, 0>(pq, bins, output_queue, source, |kmer, bin, output| {
        kmer.decode((bin.lut_prefix_len + bin.suffix_bytes * 4) as usize, output);
    });
}

#[doc = "Original function: CKmerPQ::Process (KMC/kmc_tools/kmc2_db_reader.h:657)"]
fn ckmer_pq_process<const WORDS: usize, K: Default, const RECORD_BYTES: usize>(
    pq: &mut ckmer_pq_154a011b<WORDS, K>,
    bins: &mut [cbin_a5ba23e0],
    output_queue: &mut ccircular_queue<K>,
    mut source: Option<&mut cbin_data_source>,
    store: impl Fn(ckmer<WORDS>, &cbin_a5ba23e0, &mut K),
) {
    if output_queue.forced_to_finish || output_queue.buff.is_empty() {
        return;
    }
    let capacity = output_queue.buff[output_queue.end].size.max(1) as u32;
    let bundle = &mut pq.bundle;
    if bundle.size == 0 {
        *bundle = cbundle_data_with_capacity(capacity);
    }
    let key = |Reverse((key, _, _)): Reverse<(ckmer<WORDS>, u32, u32)>| key;
    let mut heap = std::mem::take(&mut pq.elems).into_vec();
    while !output_queue.full && !heap.is_empty() {
        while !cbundle_data_full(bundle) {
            let Some(&Reverse((kmer, index, counter))) = heap.first() else {
                break;
            };
            let bin = &mut bins[index as usize];
            let item = cbundle_data_insert_slot(bundle);
            store(kmer, bin, &mut item.kmer);
            item.counter = counter;
            let next = if let Some((next, counter)) =
                cbin_next_kmer::<WORDS, RECORD_BYTES>(bin, source.as_deref_mut())
            {
                Reverse((next, index, counter))
            } else {
                let last = heap.pop().unwrap();
                if heap.is_empty() {
                    break;
                }
                last
            };
            let mut parent = 0;
            while 2 * parent + 1 < heap.len() {
                let left = 2 * parent + 1;
                let right = left + 1;
                // KMC2 stores a key in exactly one bin. Like CKmerPQ, compare
                // only the packed key, never the bin id or counter.
                let lower = if right < heap.len() {
                    left + usize::from(key(heap[right]) < key(heap[left]))
                } else {
                    left
                };
                if key(heap[lower]) >= key(next) {
                    break;
                }
                heap[parent] = heap[lower];
                parent = lower;
            }
            heap[parent] = next;
        }
        ccircular_queue_push(output_queue, bundle);
        if bundle.size == 0 {
            *bundle = cbundle_data_with_capacity(capacity);
        }
    }
    if heap.is_empty() {
        ccircular_queue_mark_completed(output_queue);
    }
    pq.elems = BinaryHeap::from(heap);
}

#[doc = "Original class: CMergerParent (KMC/kmc_tools/kmc2_db_reader.h:361)"]
#[derive(Clone, Debug, Default)]
pub struct cmerger_parent_2a3a2c06<K = String> {
    pub input_queues: Vec<ccircular_queue<K>>,
    pub output_queue: ccircular_queue<K>,
    pub input_bundles: Vec<cbundle_data<K>>,
    pub output_bundle: cbundle_data<K>,
    pub n_subthreads: u32,
}

#[doc = "Original function: CMergerParent::CMergerParent (KMC/kmc_tools/kmc2_db_reader.h:794)"]
pub fn cmerger_parent_2a3a2c06_cmerger_parent<K: Default + Clone>(
    input_queues: Vec<ccircular_queue<K>>,
    output_queue: ccircular_queue<K>,
    n_subthreads: u32,
) -> cmerger_parent_2a3a2c06<K> {
    let input_bundles = vec![cbundle_data::default(); input_queues.len()];
    let output_size = output_queue
        .buff
        .first()
        .map_or(BUNDLE_CAPACITY, |b| b.size as u32);
    cmerger_parent_2a3a2c06 {
        input_queues,
        output_queue,
        input_bundles,
        output_bundle: cbundle_data_with_capacity(output_size.max(1)),
        n_subthreads,
    }
}

#[doc = "Original function: CMergerParent::operator() (KMC/kmc_tools/kmc2_db_reader.h:807)"]
pub fn cmerger_parent_2a3a2c06_operator<K: Default + Ord + Send>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
) {
    if parent.n_subthreads > 1 {
        cmerger_parent_2a3a2c06_process_with_subthreads(parent);
    } else if parent.input_queues.len() == 2 {
        cmerger_parent_2a3a2c06_process2_inputs(parent);
    } else {
        cmerger_parent_2a3a2c06_process_more_inputs(parent);
    }
}

#[doc = "Original function: CMergerParent::Process2Inputs (KMC/kmc_tools/kmc2_db_reader.h:923)"]
pub fn cmerger_parent_2a3a2c06_process2_inputs<K: Default + Ord>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
) {
    cmerger_parent_process(parent, |inputs, active| {
        if active.len() == 1 || merger_input_top(&inputs[0]) < merger_input_top(&inputs[1]) {
            active[0]
        } else {
            active[1]
        }
    });
}

#[doc = "Original function: CMergerParent::ProcessMoreInputs (KMC/kmc_tools/kmc2_db_reader.h:1090)"]
pub fn cmerger_parent_2a3a2c06_process_more_inputs<K: Default + Ord>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
) {
    cmerger_parent_process(parent, |inputs, active| {
        let lower = |left, right| {
            if merger_input_top(&inputs[right]) < merger_input_top(&inputs[left]) {
                right
            } else {
                left
            }
        };
        match *active {
            [first] => first,
            [first, second] => lower(first, second),
            [first, second, third] => lower(lower(first, second), third),
            [first, second, third, fourth] => lower(lower(first, second), lower(third, fourth)),
            _ => active[1..].iter().copied().fold(active[0], lower),
        }
    });
}

fn merger_input_top<K>(input: &cbundle_data<K>) -> &K {
    &input.kmers_with_counters[input.get_pos].kmer
}

fn cmerger_parent_process<K: Default>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
    first_input: impl Fn(&[cbundle_data<K>], &[usize]) -> usize,
) {
    if parent.output_queue.buff.is_empty() {
        return;
    }
    let mut active = Vec::with_capacity(parent.input_bundles.len());
    while !parent.output_queue.full && !parent.output_queue.forced_to_finish {
        if cbundle_data_full(&parent.output_bundle) {
            ccircular_queue_push(&mut parent.output_queue, &mut parent.output_bundle);
            continue;
        }
        if !merger_refill_inputs(parent) {
            return;
        }
        active.clear();
        active.extend(
            parent
                .input_bundles
                .iter()
                .enumerate()
                .filter_map(|(index, input)| (!cbundle_data_empty(input)).then_some(index)),
        );
        if active.is_empty() {
            if !cbundle_data_empty(&parent.output_bundle) {
                ccircular_queue_push(&mut parent.output_queue, &mut parent.output_bundle);
            }
            ccircular_queue_mark_completed(&mut parent.output_queue);
            return;
        }
        while !cbundle_data_full(&parent.output_bundle) {
            let next = first_input(&parent.input_bundles, &active);
            let input = &mut parent.input_bundles[next];
            std::mem::swap(
                &mut input.kmers_with_counters[input.get_pos],
                cbundle_data_insert_slot(&mut parent.output_bundle),
            );
            cbundle_data_pop(input);
            if cbundle_data_empty(input) {
                break;
            }
        }
    }
}

fn merger_refill_inputs<K>(parent: &mut cmerger_parent_2a3a2c06<K>) -> bool {
    for (input, queue) in parent
        .input_bundles
        .iter_mut()
        .zip(&mut parent.input_queues)
    {
        while cbundle_data_empty(input) {
            if !ccircular_queue_pop(queue, input) {
                if !queue.is_completed && !queue.forced_to_finish {
                    return false;
                }
                break;
            }
        }
    }
    true
}

#[doc = "Original function: CMergerParent::ProcessWithSubthreads (KMC/kmc_tools/kmc2_db_reader.h:1210)"]
pub fn cmerger_parent_2a3a2c06_process_with_subthreads<K: Default + Ord + Send>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
) {
    merge_with_pool(parent, &merge_pool::new());
}

// Owned by the reader, independent of the global Rayon pool. Defer thread
// creation until the first batch large enough to partition.
type merge_pool = std::sync::OnceLock<Option<rayon_core::ThreadPool>>;

fn merge_with_pool<K: Default + Ord + Send>(
    parent: &mut cmerger_parent_2a3a2c06<K>,
    pool: &merge_pool,
) {
    if parent.output_queue.buff.is_empty() {
        return;
    }
    while !parent.output_queue.full && !parent.output_queue.forced_to_finish {
        if !cbundle_data_empty(&parent.output_bundle) {
            ccircular_queue_push(&mut parent.output_queue, &mut parent.output_bundle);
            continue;
        }
        if !merger_refill_inputs(parent) {
            return;
        }
        let inputs = &parent.input_bundles;
        let active: Vec<usize> = (0..inputs.len())
            .filter(|&id| !cbundle_data_empty(&inputs[id]))
            .collect();
        if active.is_empty() {
            ccircular_queue_mark_completed(&mut parent.output_queue);
            return;
        }
        let n_threads = (parent.n_subthreads as usize).min(active.len());
        if n_threads < 2 || parent.output_bundle.size < n_threads * active.len() {
            cmerger_parent_2a3a2c06_process_more_inputs(parent);
            return;
        }
        let mut positions: Vec<usize> = inputs.iter().map(|input| input.get_pos).collect();
        let mut parts = Vec::with_capacity(n_threads);
        let mut total = 0;
        for remaining_threads in (1..=n_threads).rev() {
            // Each worker receives sorted runs ending at the least tentative run tail.
            let limit = (parent.output_bundle.size - total) / active.len() / remaining_threads;
            let runs: Vec<_> = active
                .iter()
                .map(|&id| {
                    let start = positions[id];
                    let end = (start + limit).min(inputs[id].insert_pos);
                    (id, start..end)
                })
                .collect();
            if runs.iter().any(|(_, range)| range.is_empty()) {
                break;
            }
            let (pivot, _) = runs
                .iter()
                .map(|(id, range)| (&inputs[*id].kmers_with_counters[range.end - 1].kmer, *id))
                .min()
                .unwrap();
            let mut size = 0;
            let runs: Vec<_> = runs
                .into_iter()
                .map(|(id, range)| {
                    let end = cmerger_parent_last_lower_plus1(
                        &inputs[id],
                        range.start as u32,
                        range.end as u32,
                        pivot,
                    ) as usize;
                    positions[id] = end;
                    size += end - range.start;
                    (id, range.start..end)
                })
                .collect();
            total += size;
            parts.push((runs, size));
        }
        if total < BUNDLE_CAPACITY as usize {
            cmerger_parent_2a3a2c06_process_more_inputs(parent);
            return;
        }
        let out = &mut parent.output_bundle;
        if out.kmers_with_counters.len() < total {
            out.kmers_with_counters
                .resize_with(total, ckmer_with_counter::default);
        }
        let mut unassigned: Vec<_> = parent
            .input_bundles
            .iter_mut()
            .map(|input| &mut input.kmers_with_counters[input.get_pos..input.insert_pos])
            .collect();
        let mut output = &mut out.kmers_with_counters[..total];
        let mut workers = Vec::with_capacity(parts.len());
        for (runs, size) in parts {
            let (part, remaining) = output.split_at_mut(size);
            output = remaining;
            let mut slices = Vec::with_capacity(runs.len());
            for (id, range) in runs {
                if !range.is_empty() {
                    let (run, rest) = std::mem::take(&mut unassigned[id]).split_at_mut(range.len());
                    unassigned[id] = rest;
                    slices.push(run);
                }
            }
            workers.push((slices, part));
        }
        let pool = (workers.len() > 1).then(|| {
            pool.get_or_init(|| {
                rayon_core::ThreadPoolBuilder::new()
                    .num_threads(n_threads - 1)
                    .build()
                    .ok()
            })
        });
        if let Some(Some(pool)) = pool {
            // The caller handles one partition. The scope joins the rest
            // before any input or output buffer can be refilled.
            let (last, part) = workers.pop().unwrap();
            pool.in_place_scope(|scope| {
                for (runs, dest) in workers {
                    scope.spawn(move |_| cmerger_parent_subthread_merge(runs, dest));
                }
                cmerger_parent_subthread_merge(last, part);
            });
        } else {
            for (runs, dest) in workers {
                cmerger_parent_subthread_merge(runs, dest);
            }
        }
        drop(unassigned);
        for (input, pos) in parent.input_bundles.iter_mut().zip(positions) {
            input.get_pos = pos;
        }
        out.insert_pos = total;
    }
}

#[doc = "Original function: CMergerParentSubthread::operator() (KMC/kmc_tools/kmc2_db_reader.h:842)"]
fn cmerger_parent_subthread_merge<K: Default + Ord>(
    mut inputs: Vec<&mut [ckmer_with_counter<K>]>,
    output: &mut [ckmer_with_counter<K>],
) {
    // Keep each current key in the heap as in CMergerParentSubthread.
    // The input index breaks ties and the counter travels with the key.
    let inputs_count = inputs.len();
    let mut take_head = |id: usize| {
        let (entry, rest) = std::mem::take(&mut inputs[id]).split_first_mut()?;
        inputs[id] = rest;
        Some((std::mem::take(&mut entry.kmer), id, entry.counter))
    };
    let mut heap = Vec::with_capacity(output.len().min(inputs_count));
    for id in 0..inputs_count {
        if let Some(head) = take_head(id) {
            heap.push(head);
        }
    }
    heap.sort_unstable();
    for out in output {
        let id = heap[0].1;
        let (kmer, _, counter) = match take_head(id) {
            Some(next) => std::mem::replace(&mut heap[0], next),
            None => heap.swap_remove(0),
        };
        *out = ckmer_with_counter { kmer, counter };
        let mut parent = 0;
        while 2 * parent + 1 < heap.len() {
            let left = 2 * parent + 1;
            let right = left + 1;
            let lower = if right < heap.len() && heap[right] < heap[left] {
                right
            } else {
                left
            };
            if heap[lower] >= heap[parent] {
                break;
            }
            heap.swap(lower, parent);
            parent = lower;
        }
    }
}

pub fn cmerger_parent_2a3a2c06_last_lower_plus1(
    bundle: &cbundle_data,
    start: u32,
    end: u32,
    kmer: &str,
) -> u32 {
    cmerger_parent_last_lower_plus1(bundle, start, end, kmer)
}

#[doc = "Original function: CMergerParent::LastLowerPlus1 (KMC/kmc_tools/kmc2_db_reader.h:1364)"]
fn cmerger_parent_last_lower_plus1<K: Ord + ?Sized, T: std::borrow::Borrow<K>>(
    bundle: &cbundle_data<T>,
    start: u32,
    end: u32,
    kmer: &K,
) -> u32 {
    let start = start as usize;
    let end = end.min(bundle.insert_pos as u32) as usize;
    if start >= end {
        return start as u32;
    }
    let offset =
        bundle.kmers_with_counters[start..end].partition_point(|item| item.kmer.borrow() <= kmer);
    (start + offset) as u32
}

#[doc = "Original class: CMergerChild (KMC/kmc_tools/kmc2_db_reader.h:385)"]
#[derive(Clone, Debug, Default)]
pub struct cmerger_child {
    pub bins: Vec<cbin_a5ba23e0>,
    pub output_queue: ccircular_queue,
    pub kmers_pq: Option<ckmer_pq_154a011b>,
    short_kmers_pq: Option<ckmer_pq_154a011b<1>>,
}

#[doc = "Original function: CMergerChild::CMergerChild (KMC/kmc_tools/kmc2_db_reader.h:1381)"]
pub fn cmerger_child_cmerger_child(
    bins: Vec<cbin_a5ba23e0>,
    output_queue: ccircular_queue,
) -> cmerger_child {
    cmerger_child {
        bins,
        output_queue,
        kmers_pq: None,
        short_kmers_pq: None,
    }
}

#[doc = "Original function: CMergerChild::operator() (KMC/kmc_tools/kmc2_db_reader.h:1392)"]
pub fn cmerger_child_operator(child: &mut cmerger_child, source: Option<&mut cbin_data_source>) {
    let short = child
        .bins
        .first()
        .is_some_and(|bin| bin.lut_prefix_len + bin.suffix_bytes * 4 <= 32);
    if short {
        cmerger_child_fill_output(
            &mut child.short_kmers_pq,
            &mut child.bins,
            &mut child.output_queue,
            source,
        );
    } else {
        cmerger_child_fill_output(
            &mut child.kmers_pq,
            &mut child.bins,
            &mut child.output_queue,
            source,
        );
    }
}

fn cmerger_child_fill_output<const WORDS: usize>(
    kmers_pq: &mut Option<ckmer_pq_154a011b<WORDS>>,
    bins: &mut [cbin_a5ba23e0],
    output_queue: &mut ccircular_queue,
    mut source: Option<&mut cbin_data_source>,
) {
    let kmers_pq = cmerger_child_init_pq(kmers_pq, bins, source.as_deref_mut());
    ckmer_pq_154a011b_process(kmers_pq, bins, output_queue, source);
}

fn cmerger_child_init_pq<'a, const WORDS: usize, K: Default>(
    kmers_pq: &'a mut Option<ckmer_pq_154a011b<WORDS, K>>,
    bins: &mut [cbin_a5ba23e0],
    mut source: Option<&mut cbin_data_source>,
) -> &'a mut ckmer_pq_154a011b<WORDS, K> {
    kmers_pq.get_or_insert_with(|| {
        let mut pq = ckmer_pq_with_capacity(bins.len() as u32);
        for (index, bin) in bins.iter_mut().enumerate() {
            ckmer_pq_154a011b_init_add(&mut pq, index, bin, source.as_deref_mut());
        }
        pq
    })
}

#[derive(Clone, Debug)]
struct kmc2_packed_child<const WORDS: usize> {
    bins: Vec<cbin_a5ba23e0>,
    source: cbin_data_source,
    pq: Option<ckmer_pq_154a011b<WORDS, ckmer<WORDS>>>,
}

#[derive(Clone, Debug)]
struct kmc2_packed_merge<const WORDS: usize> {
    merge: sorted_merge<kmc2_packed_child<WORDS>, ckmer<WORDS>>,
    output: cbundle_data<ckmer<WORDS>>,
    kmer_len: usize,
}

impl<const WORDS: usize> kmc2_packed_merge<WORDS> {
    fn new(
        groups: Vec<(Vec<cbin_a5ba23e0>, cbin_data_source)>,
        parent_threads: u32,
        kmer_len: u32,
        total_kmers: u64,
    ) -> Result<Self, String> {
        let children = groups
            .into_iter()
            .map(|(bins, source)| kmc2_packed_child {
                bins,
                source,
                pq: None,
            })
            .collect();
        let bundle_size = match (total_kmers >= KMC2_LARGE_DATABASE_KMERS, parent_threads > 1) {
            (true, true) => 1 << 19,
            (true, false) | (false, true) => 1 << 17,
            (false, false) => 1 << 14,
        };
        let merge = sorted_merge::new(children, parent_threads, bundle_size, |child, queue| {
            let pq = cmerger_child_init_pq(&mut child.pq, &mut child.bins, Some(&mut child.source));
            let store = |kmer, _: &cbin_a5ba23e0, out: &mut ckmer<WORDS>| *out = kmer;
            let width = child
                .bins
                .first()
                .filter(|bin| WORDS == 1 && bin.counter_size == 1)
                .map_or(0, |bin| bin.record_size);
            let process = match width {
                7 => ckmer_pq_process::<WORDS, _, 7>,
                8 => ckmer_pq_process::<WORDS, _, 8>,
                _ => ckmer_pq_process::<WORDS, _, 0>,
            };
            process(pq, &mut child.bins, queue, Some(&mut child.source), store);
        })?;
        Ok(Self {
            merge,
            output: cbundle_data_with_capacity(bundle_size),
            kmer_len: kmer_len as usize,
        })
    }

    fn next_bundle(&mut self, data: &mut cbundle_data) -> bool {
        if !self.merge.next_bundle(&mut self.output) {
            return false;
        }
        data.size = data.size.max(self.output.insert_pos);
        for item in &self.output.kmers_with_counters[..self.output.insert_pos] {
            let dest = cbundle_data_insert_slot(data);
            item.kmer.decode(self.kmer_len, &mut dest.kmer);
            dest.counter = item.counter;
        }
        true
    }
}

#[derive(Clone, Debug)]
enum kmc2_sorted_merge {
    Short(kmc2_packed_merge<1>),
    Wide(kmc2_packed_merge<8>),
}

#[doc = "Original class: CKMC2DbReaderSorted (KMC/kmc_tools/kmc2_db_reader.h:400)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc2_db_reader_sorted_e1db15ba {
    pub child: cmerger_child,
    pub source: cbin_data_source,
    pub finished: bool,
    merge: Option<kmc2_sorted_merge>,
}

#[doc = "Original function: CKMC2DbReaderSorted::CKMC2DbReaderSorted (KMC/kmc_tools/kmc2_db_reader.h:1410)"]
pub fn ckmc2_db_reader_sorted_e1db15ba_ckmc2_db_reader_sorted(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> Result<ckmc2_db_reader_sorted_e1db15ba, String> {
    let pre_file_name = format!("{}.kmc_pre", desc.file_src);
    let mut pre_file = File::open(&pre_file_name).map_err(|_| {
        format!("Error: cannot open kmc2 prefix file to read LUTS: {pre_file_name}")
    })?;
    let mut marker = [0; 4];
    if pre_file.read_exact(&mut marker).is_err()
        || marker != *b"KMCP"
        || !pre_file.seek(SeekFrom::End(-4)).is_ok_and(|pos| pos >= 4)
        || pre_file.read_exact(&mut marker).is_err()
        || marker != *b"KMCP"
    {
        return Err(format!("Error: wrong marker in file: {pre_file_name}"));
    }
    let pre_size = pre_file.metadata().map_err(|err| err.to_string())?.len();
    let lut_size = 1usize.wrapping_shl(header.lut_prefix_len.wrapping_mul(2));
    let lut_error = "Some error occured while reading LUTS from kmc2 prefix file";
    (lut_size as u64)
        .checked_mul(u64::from(header.no_of_bins))
        .and_then(|recs| recs.checked_add(1))
        .and_then(|recs| recs.checked_mul(8))
        .filter(|&bytes| bytes <= pre_size - 8)
        .ok_or(lut_error)?;
    pre_file.seek(SeekFrom::Start(4)).map_err(|_| lut_error)?;
    let mut prefix = BufReader::new(pre_file);

    let suffix_file_name = format!("{}.kmc_suf", desc.file_src);
    let mut suffix = File::open(&suffix_file_name)
        .map_err(|_| format!("Error: cannot open kmc2 suffix file: {suffix_file_name}"))?;
    if suffix.read_exact(&mut marker).is_err()
        || marker != *b"KMCS"
        || !suffix.seek(SeekFrom::End(-4)).is_ok_and(|pos| pos >= 4)
        || suffix.read_exact(&mut marker).is_err()
        || marker != *b"KMCS"
    {
        return Err(format!("Error: wrong marker in file: {suffix_file_name}"));
    }
    let suffix_payload_end = suffix.metadata().map_err(|err| err.to_string())?.len() - 4;
    let suffix_bytes = (header.kmer_len.wrapping_sub(header.lut_prefix_len)) / 4;
    let record_size = suffix_bytes.wrapping_add(header.counter_size);
    if record_size == 0 || record_size > KMC2_BIN_BUFFER_BYTES {
        return Err("Error: invalid KMC2 record size".to_string());
    }
    if header.total_kmers.checked_mul(u64::from(record_size)) != Some(suffix_payload_end - 4) {
        return Err("Error: inconsistent KMC2 suffix length".to_string());
    }
    let cutoff_range = desc
        .cutoff_max
        .min(u64::from(u32::MAX))
        .saturating_sub(u64::from(desc.cutoff_min));
    let mut bins = Vec::with_capacity(header.no_of_bins as usize);
    let mut lut = Vec::with_capacity(lut_size + 1);
    let mut lut_bytes = [0; 8];
    prefix.read_exact(&mut lut_bytes).map_err(|_| lut_error)?;
    let invalid_lut = "Error: inconsistent offsets in KMC2 prefix table";
    if u64::from_le_bytes(lut_bytes) != 0 {
        return Err(invalid_lut.to_string());
    }
    for bin_id in 0..header.no_of_bins {
        lut.clear();
        let mut previous = u64::from_le_bytes(lut_bytes);
        lut.push(previous);
        for _ in 0..lut_size {
            prefix.read_exact(&mut lut_bytes).map_err(|_| lut_error)?;
            let offset = u64::from_le_bytes(lut_bytes);
            if offset < previous || offset > header.total_kmers {
                return Err(invalid_lut.to_string());
            }
            lut.push(offset);
            previous = offset;
        }
        let mut bin = cbin_a5ba23e0_cbin(bin_id, &lut, record_size);
        bin.lut_prefix_len = header.lut_prefix_len;
        bin.suffix_bytes = suffix_bytes;
        bin.counter_size = header.counter_size;
        bin.cutoff_min = desc.cutoff_min;
        bin.cutoff_range = cutoff_range;
        bins.push(bin);
    }
    if u64::from_le_bytes(lut_bytes) != header.total_kmers {
        return Err(invalid_lut.to_string());
    }
    let mut source = cbin_data_source {
        buf_provider: cbin_buf_provider::default(),
        suf_reader: csuf_bin_reader_csuf_bin_reader(suffix),
    };
    source.suf_reader.worker = Some(Arc::new(sorted_block_reader::new(Arc::clone(
        source.suf_reader.file.as_ref().unwrap(),
    ))?));
    let (children, parent_threads) = sorted_reader_threads(desc.threads);
    let groups = children.min(bins.len());
    if groups > 1 {
        let mut children = Vec::with_capacity(groups);
        let bin_groups = if header.total_kmers >= KMC2_LARGE_DATABASE_KMERS {
            sorted_kmc2_reader_groups(bins, groups)
        } else {
            sorted_reader_groups(bins, groups).collect()
        };
        for mut group in bin_groups {
            for (id, value) in group.iter_mut().enumerate() {
                value.bin_id = id as u32;
            }
            let mut child_source = cbin_data_source {
                suf_reader: source.suf_reader.clone(),
                ..Default::default()
            };
            cbin_buf_provider_init(&mut child_source.buf_provider, &mut group);
            children.push((group, child_source));
        }
        let merge = if header.kmer_len <= 32 {
            kmc2_sorted_merge::Short(kmc2_packed_merge::new(
                children,
                parent_threads,
                header.kmer_len,
                header.total_kmers,
            )?)
        } else {
            kmc2_sorted_merge::Wide(kmc2_packed_merge::new(
                children,
                parent_threads,
                header.kmer_len,
                header.total_kmers,
            )?)
        };
        return Ok(ckmc2_db_reader_sorted_e1db15ba {
            source,
            merge: Some(merge),
            ..Default::default()
        });
    }
    cbin_buf_provider_init(&mut source.buf_provider, &mut bins);
    if !csuf_bin_reader_operator(&mut source.suf_reader, &mut source.buf_provider) {
        return Err("Error while reading suffix file".to_string());
    }
    let mut child =
        cmerger_child_cmerger_child(bins, ccircular_queue_ccircular_queue(2, BUNDLE_CAPACITY));
    cmerger_child_operator(&mut child, Some(&mut source));
    Ok(ckmc2_db_reader_sorted_e1db15ba {
        child,
        source,
        finished: false,
        merge: None,
    })
}

#[doc = "Original function: CKMC2DbReaderSorted::NextBundle (KMC/kmc_tools/kmc2_db_reader.h:1545)"]
pub fn ckmc2_db_reader_sorted_e1db15ba_next_bundle(
    reader: &mut ckmc2_db_reader_sorted_e1db15ba,
    bundle: &mut cbundle_27145af4,
    finished: &mut bool,
) {
    cbundle_data_clear(&mut bundle.data);
    if reader.finished {
        *finished = true;
        bundle.finished = true;
        return;
    }
    if let Some(merge) = &mut reader.merge {
        let have_bundle = match merge {
            kmc2_sorted_merge::Short(merge) => merge.next_bundle(&mut bundle.data),
            kmc2_sorted_merge::Wide(merge) => merge.next_bundle(&mut bundle.data),
        };
        if !have_bundle {
            reader.finished = true;
            *finished = true;
            bundle.finished = true;
        }
        return;
    }
    if !reader.child.output_queue.is_completed {
        cmerger_child_operator(&mut reader.child, Some(&mut reader.source));
    }
    if ccircular_queue_pop(&mut reader.child.output_queue, &mut bundle.data) {
        return;
    }
    if cbundle_data_empty(&bundle.data) {
        reader.finished = true;
        *finished = true;
        bundle.finished = true;
    }
}

#[doc = "Original function: CKMC2DbReaderSorted::IgnoreRest (KMC/kmc_tools/kmc2_db_reader.h:1573)"]
pub fn ckmc2_db_reader_sorted_e1db15ba_ignore_rest(reader: &mut ckmc2_db_reader_sorted_e1db15ba) {
    reader.merge.take();
    ccircular_queue_force_finish(&mut reader.child.output_queue);
    cbin_buf_provider_force_to_finish(&mut reader.source.buf_provider);
    reader.finished = true;
}

#[doc = "Original function: CKMC2DbReaderSorted::~CKMC2DbReaderSorted (KMC/kmc_tools/kmc2_db_reader.h:1603)"]
pub fn ckmc2_db_reader_sorted_e1db15ba_destructor_ckmc2_db_reader_sorted(
    reader: &mut ckmc2_db_reader_sorted_e1db15ba,
) {
    reader.child.output_queue.buff.clear();
    reader.child.bins.clear();
    reader.source.buf_provider.internal_bufs.clear();
    reader.source.suf_reader.file = None;
    reader.finished = true;
}

#[doc = "Original class: CKCM2DbReaderSeqCounter_Base (KMC/kmc_tools/kmc2_db_reader.h:450)"]
#[derive(Clone, Debug, Default)]
pub struct ckcm2_db_reader_seq_counter_base {
    pub header: ckmer_file_header,
    pub desc: cinput_desc,
    pub suffix_bytes: u32,
    pub record_size: u32,
    pub suffix_buff_size: u64,
    pub suffix_buff_pos: u64,
    pub suffix_left_to_read: u64,
    pub prefix_buff_size: u64,
    pub prefix_buff_pos: u64,
    pub prefix_left_to_read: u64,
    pub suffix_number: u64,
    pub kmer_bytes: u32,
    pub prefix_bytes: u32,
    pub suffix_buff: Vec<u8>,
    pub suffix_file: Option<Arc<Mutex<File>>>,
    pub suffix_file_name: String,
    error: Option<String>,
}

#[doc = "Original function: CKCM2DbReaderSeqCounter_Base::CKCM2DbReaderSeqCounter_Base (KMC/kmc_tools/kmc2_db_reader.h:1619)"]
pub fn ckcm2_db_reader_seq_counter_base_ckcm2_db_reader_seq_counter_base(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> ckcm2_db_reader_seq_counter_base {
    let suffix_bytes = (header.kmer_len.wrapping_sub(header.lut_prefix_len)) / 4;
    let record_size = suffix_bytes.wrapping_add(header.counter_size);
    let mut suffix_buff_size =
        KMC2_DB_READER_SUFFIX_BUFF_BYTES / u64::from(record_size).max(1) * u64::from(record_size);
    let suffix_left_to_read = header.total_kmers.wrapping_mul(u64::from(record_size));
    if suffix_left_to_read < suffix_buff_size {
        suffix_buff_size = suffix_left_to_read;
    }
    let prefix_bytes = (header.lut_prefix_len.wrapping_add(3)) / 4;
    let kmer_bytes = prefix_bytes.wrapping_add(suffix_bytes);
    ckcm2_db_reader_seq_counter_base {
        header: header.clone(),
        desc: desc.clone(),
        suffix_bytes,
        record_size,
        suffix_buff_size,
        suffix_left_to_read,
        prefix_bytes,
        kmer_bytes,
        suffix_file_name: format!("{}.kmc_suf", desc.file_src),
        ..ckcm2_db_reader_seq_counter_base::default()
    }
}

#[doc = "Original function: CKCM2DbReaderSeqCounter_Base::open_files (KMC/kmc_tools/kmc2_db_reader.h:1651)"]
pub fn ckcm2_db_reader_seq_counter_base_open_files(
    base: &mut ckcm2_db_reader_seq_counter_base,
) -> Result<(), String> {
    let path = &base.suffix_file_name;
    let mut file = File::open(path).map_err(|_| format!("Error: cannot open file: {path}\n"))?;
    let mut marker = [0; 4];
    if file.read_exact(&mut marker).is_err() || marker != *b"KMCS" {
        return Err(format!("Error: wrong start marker in file: {path}\n"));
    }
    let payload_end = file
        .seek(SeekFrom::End(-4))
        .map_err(|_| format!("Error: wrong end marker in file: {path}\n"))?;
    if payload_end < 4 || file.read_exact(&mut marker).is_err() || marker != *b"KMCS" {
        return Err(format!("Error: wrong end marker in file: {path}\n"));
    }
    let expected_bytes = base
        .header
        .total_kmers
        .checked_mul(u64::from(base.record_size));
    if base.record_size == 0 || expected_bytes != Some(payload_end - 4) {
        return Err(format!("Error: some error while reading {path}\n"));
    }
    base.suffix_file = Some(Arc::new(Mutex::new(file)));
    Ok(())
}

#[doc = "Original function: CKCM2DbReaderSeqCounter_Base::reload_suf_buff (KMC/kmc_tools/kmc2_db_reader.h:1697)"]
pub fn ckcm2_db_reader_seq_counter_base_reload_suf_buff(
    base: &mut ckcm2_db_reader_seq_counter_base,
) -> Result<bool, String> {
    let to_read = base.suffix_left_to_read.min(base.suffix_buff_size);
    if to_read == 0 {
        return Ok(false);
    }
    let error = || {
        format!(
            "Error: some error while reading {}\n",
            base.suffix_file_name
        )
    };
    let already_read = base
        .header
        .total_kmers
        .wrapping_mul(u64::from(base.record_size))
        .saturating_sub(base.suffix_left_to_read);
    let mut file = base
        .suffix_file
        .as_ref()
        .ok_or_else(error)?
        .lock()
        .map_err(|_| error())?;
    file.seek(SeekFrom::Start(4 + already_read))
        .map_err(|_| error())?;
    let to_read_usize = to_read as usize;
    base.suffix_buff
        .resize(to_read_usize + std::mem::size_of::<u64>(), 0);
    file.read_exact(&mut base.suffix_buff[..to_read_usize])
        .map_err(|_| error())?;
    base.suffix_buff_pos = 0;
    base.suffix_left_to_read -= to_read;
    Ok(true)
}

#[doc = "Original class: CKMC2DbReaderSequential (KMC/kmc_tools/kmc2_db_reader.h:484)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc2_db_reader_sequential {
    pub base: ckcm2_db_reader_seq_counter_base,
    pub pos: usize,
    pub signle_bin_size: u32,
    pub map_size: u32,
    pub map_size_bytes: u32,
    pub no_of_bins: u32,
    pub prefix_file_name: String,
    pub current_prefix_index: u64,
    pub prefix_mask: u64,
    pub prefix_buff: Vec<u64>,
    pub prefix_file: Option<Arc<Mutex<BufReader<File>>>>,
    last_prefix_offset: u64,
}

#[doc = "Original function: CKMC2DbReaderSequential::CKMC2DbReaderSequential (KMC/kmc_tools/kmc2_db_reader.h:1717)"]
pub fn ckmc2_db_reader_sequential_ckmc2_db_reader_sequential(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> Result<ckmc2_db_reader_sequential, String> {
    let mut base = ckcm2_db_reader_seq_counter_base_ckcm2_db_reader_seq_counter_base(header, desc);
    ckcm2_db_reader_seq_counter_base_open_files(&mut base)?;
    let prefix_file_name = format!("{}.kmc_pre", desc.file_src);
    let prefix_file = File::open(&prefix_file_name)
        .map_err(|_| format!("Error: cannot open file: {prefix_file_name}\n"))?;
    let mut prefix_file = BufReader::new(prefix_file);
    let mut first_offset = [0; 8];
    prefix_file
        .seek(SeekFrom::Start(4))
        .and_then(|_| prefix_file.read_exact(&mut first_offset))
        .map_err(|_| format!("Error while reading {prefix_file_name}"))?;
    if u64::from_le_bytes(first_offset) != 0 {
        return Err("Error: inconsistent offsets in KMC2 prefix table".to_string());
    }
    let mut reader = ckmc2_db_reader_sequential {
        base,
        pos: 0,
        signle_bin_size: 1u32.wrapping_shl(header.lut_prefix_len.wrapping_mul(2)),
        map_size: 1u32
            .wrapping_shl(header.signature_len.wrapping_mul(2))
            .wrapping_add(1),
        map_size_bytes: 1u32
            .wrapping_shl(header.signature_len.wrapping_mul(2))
            .wrapping_add(1)
            .wrapping_mul(4),
        no_of_bins: header.no_of_bins,
        prefix_file_name,
        current_prefix_index: 0,
        prefix_mask: 1u64
            .wrapping_shl(header.lut_prefix_len.wrapping_mul(2))
            .wrapping_sub(1),
        prefix_buff: Vec::new(),
        prefix_file: Some(Arc::new(Mutex::new(prefix_file))),
        last_prefix_offset: 0,
    };
    reader.base.prefix_buff_size = KMC2_DB_READER_PREFIX_BUFF_BYTES / 8;
    reader.base.suffix_left_to_read = header
        .total_kmers
        .wrapping_mul(u64::from(reader.base.record_size));
    if reader.base.suffix_left_to_read < reader.base.suffix_buff_size {
        reader.base.suffix_buff_size = reader.base.suffix_left_to_read;
    }
    reader.base.prefix_left_to_read = (1u64.wrapping_shl(header.lut_prefix_len.wrapping_mul(2)))
        .wrapping_mul(u64::from(reader.no_of_bins));
    if reader.base.prefix_left_to_read < reader.base.prefix_buff_size {
        reader.base.prefix_buff_size = reader.base.prefix_left_to_read;
    }
    ckmc2_db_reader_sequential_allocate_buffers(&mut reader);
    ckmc2_db_reader_sequential_reload_pref_buff(&mut reader)?;
    ckcm2_db_reader_seq_counter_base_reload_suf_buff(&mut reader.base)?;
    reader.current_prefix_index = 0;
    reader.base.suffix_number = 0;
    Ok(reader)
}

#[doc = "Original function: CKMC2DbReaderSequential::NextKmerSequential (KMC/kmc_tools/kmc2_db_reader.h:1769)"]
pub fn ckmc2_db_reader_sequential_next_kmer_sequential(
    reader: &mut ckmc2_db_reader_sequential,
    kmer: &mut String,
    counter: &mut u32,
) -> bool {
    while reader.base.suffix_number < reader.base.header.total_kmers {
        while reader
            .prefix_buff
            .get(reader.base.prefix_buff_pos as usize)
            .copied()
            .unwrap_or(reader.base.header.total_kmers)
            <= reader.base.suffix_number
        {
            reader.current_prefix_index = reader.current_prefix_index.wrapping_add(1);
            reader.base.prefix_buff_pos = reader.base.prefix_buff_pos.wrapping_add(1);
            if reader.base.prefix_buff_pos >= reader.base.prefix_buff_size {
                if let Err(error) = ckmc2_db_reader_sequential_reload_pref_buff(reader) {
                    reader.base.error = Some(error);
                    return false;
                }
            }
        }
        let record_pos = reader.base.suffix_buff_pos as usize;
        let suffix_bytes = reader.base.suffix_bytes as usize;
        let counter_bytes = reader.base.header.counter_size as usize;
        let record_size = reader.base.record_size as usize;
        if record_pos + record_size > reader.base.suffix_buff.len() {
            return false;
        }

        let current_prefix = reader.current_prefix_index & reader.prefix_mask;
        let mut decoded = String::with_capacity(reader.base.header.kmer_len as usize);
        for pos in 0..reader.base.header.lut_prefix_len {
            let shift = 2 * (reader.base.header.lut_prefix_len - pos - 1);
            let two_bits = ((current_prefix >> shift) & 3) as u8;
            decoded.push(match two_bits {
                0 => 'A',
                1 => 'C',
                2 => 'G',
                _ => 'T',
            });
        }
        for base_idx in 0..(suffix_bytes * 4) {
            let byte = reader.base.suffix_buff[record_pos + base_idx / 4];
            let two_bits = (byte >> (6 - 2 * (base_idx % 4))) & 3;
            decoded.push(match two_bits {
                0 => 'A',
                1 => 'C',
                2 => 'G',
                _ => 'T',
            });
        }

        let mut decoded_counter = 1u32;
        if counter_bytes != 0 {
            decoded_counter = 0;
            let counter_start = record_pos + suffix_bytes;
            for i in (0..counter_bytes).rev() {
                decoded_counter <<= 8;
                decoded_counter += reader.base.suffix_buff[counter_start + i] as u32;
            }
        }
        reader.pos += 1;
        reader.base.suffix_number = reader.base.suffix_number.wrapping_add(1);
        reader.base.suffix_buff_pos = reader
            .base
            .suffix_buff_pos
            .wrapping_add(u64::from(reader.base.record_size));
        if reader.base.suffix_buff_pos >= reader.base.suffix_buff_size {
            if let Err(error) = ckcm2_db_reader_seq_counter_base_reload_suf_buff(&mut reader.base) {
                reader.base.error = Some(error);
                return false;
            }
        }
        if reader.base.header.counter_size == 0
            || (decoded_counter >= reader.base.desc.cutoff_min
                && u64::from(decoded_counter) <= reader.base.desc.cutoff_max)
        {
            *kmer = decoded;
            *counter = decoded_counter;
            return true;
        }
    }
    false
}

#[doc = "Original function: CKMC2DbReaderSequential::~CKMC2DbReaderSequential (KMC/kmc_tools/kmc2_db_reader.h:1818)"]
pub fn ckmc2_db_reader_sequential_destructor_ckmc2_db_reader_sequential(
    reader: &mut ckmc2_db_reader_sequential,
) {
    reader.prefix_buff.clear();
    reader.prefix_file = None;
    reader.base.suffix_buff.clear();
    reader.base.suffix_file = None;
}

#[doc = "Original function: CKMC2DbReaderSequential::allocate_buffers (KMC/kmc_tools/kmc2_db_reader.h:1830)"]
pub fn ckmc2_db_reader_sequential_allocate_buffers(reader: &mut ckmc2_db_reader_sequential) {
    reader.base.suffix_buff =
        vec![0; reader.base.suffix_buff_size as usize + std::mem::size_of::<u64>()];
    reader.prefix_buff = vec![0; reader.base.prefix_buff_size as usize];
}

#[doc = "Original function: CKMC2DbReaderSequential::reload_pref_buff (KMC/kmc_tools/kmc2_db_reader.h:1837)"]
pub fn ckmc2_db_reader_sequential_reload_pref_buff(
    reader: &mut ckmc2_db_reader_sequential,
) -> Result<(), String> {
    let to_read = reader
        .base
        .prefix_left_to_read
        .min(reader.base.prefix_buff_size);
    reader.base.prefix_buff_pos = 0;
    let already_read = (1u64.wrapping_shl(reader.base.header.lut_prefix_len.wrapping_mul(2)))
        .wrapping_mul(u64::from(reader.no_of_bins))
        .saturating_sub(reader.base.prefix_left_to_read);
    if to_read != 0 {
        let error = || {
            format!(
                "Error: some error while reading {}\n",
                reader.prefix_file_name
            )
        };
        let mut file = reader
            .prefix_file
            .as_ref()
            .ok_or_else(error)?
            .lock()
            .map_err(|_| error())?;
        let offset = already_read
            .checked_mul(8)
            .and_then(|pos| pos.checked_add(12))
            .ok_or_else(error)?;
        file.seek(SeekFrom::Start(offset)).map_err(|_| error())?;
        let mut bytes = [0; 8];
        for value in &mut reader.prefix_buff[..to_read as usize] {
            file.read_exact(&mut bytes).map_err(|_| error())?;
            *value = u64::from_le_bytes(bytes);
            if *value < reader.last_prefix_offset || *value > reader.base.header.total_kmers {
                return Err("Error: inconsistent offsets in KMC2 prefix table".to_string());
            }
            reader.last_prefix_offset = *value;
        }
        reader.base.prefix_left_to_read -= to_read;
        if reader.base.prefix_left_to_read == 0
            && reader.last_prefix_offset != reader.base.header.total_kmers
        {
            return Err("Error: inconsistent offsets in KMC2 prefix table".to_string());
        }
    }
    if to_read < reader.base.prefix_buff_size {
        reader.prefix_buff[to_read as usize] = reader.base.header.total_kmers;
    }
    Ok(())
}

#[doc = "Original class: CKMC2DbReaderCountersOnly (KMC/kmc_tools/kmc2_db_reader.h:509)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc2_db_reader_counters_only {
    pub base: ckcm2_db_reader_seq_counter_base,
    pub pos: usize,
}

#[doc = "Original function: CKMC2DbReaderCountersOnly::CKMC2DbReaderCountersOnly (KMC/kmc_tools/kmc2_db_reader.h:1861)"]
pub fn ckmc2_db_reader_counters_only_ckmc2_db_reader_counters_only(
    header: &ckmer_file_header,
    desc: &cinput_desc,
) -> Result<ckmc2_db_reader_counters_only, String> {
    let mut base = ckcm2_db_reader_seq_counter_base_ckcm2_db_reader_seq_counter_base(header, desc);
    ckcm2_db_reader_seq_counter_base_open_files(&mut base)?;
    let mut reader = ckmc2_db_reader_counters_only { base, pos: 0 };
    ckmc2_db_reader_counters_only_allocate_buffers(&mut reader);
    ckcm2_db_reader_seq_counter_base_reload_suf_buff(&mut reader.base)?;
    reader.base.suffix_number = 0;
    Ok(reader)
}

#[doc = "Original function: CKMC2DbReaderCountersOnly::NextCounter (KMC/kmc_tools/kmc2_db_reader.h:1875)"]
pub fn ckmc2_db_reader_counters_only_next_counter(
    reader: &mut ckmc2_db_reader_counters_only,
    counter: &mut u32,
) -> bool {
    while reader.base.suffix_number < reader.base.header.total_kmers {
        let record_pos = reader.base.suffix_buff_pos as usize;
        let suffix_bytes = reader.base.suffix_bytes as usize;
        let counter_bytes = reader.base.header.counter_size as usize;
        let record_size = reader.base.record_size as usize;
        if record_pos + record_size > reader.base.suffix_buff.len() {
            return false;
        }
        let counter_start = record_pos + suffix_bytes;
        let mut decoded_counter = 0u32;
        for i in (0..counter_bytes).rev() {
            decoded_counter <<= 8;
            decoded_counter += reader.base.suffix_buff[counter_start + i] as u32;
        }
        reader.pos += 1;
        reader.base.suffix_number = reader.base.suffix_number.wrapping_add(1);
        reader.base.suffix_buff_pos = reader
            .base
            .suffix_buff_pos
            .wrapping_add(u64::from(reader.base.record_size));
        if reader.base.suffix_buff_pos >= reader.base.suffix_buff_size {
            if let Err(error) = ckcm2_db_reader_seq_counter_base_reload_suf_buff(&mut reader.base) {
                reader.base.error = Some(error);
                return false;
            }
        }
        if reader.base.header.counter_size == 0
            || (decoded_counter >= reader.base.desc.cutoff_min
                && u64::from(decoded_counter) <= reader.base.desc.cutoff_max)
        {
            *counter = if reader.base.header.counter_size == 0 {
                1
            } else {
                decoded_counter
            };
            return true;
        }
    }
    false
}

#[doc = "Original function: CKMC2DbReaderCountersOnly::allocate_buffers (KMC/kmc_tools/kmc2_db_reader.h:1907)"]
pub fn ckmc2_db_reader_counters_only_allocate_buffers(_reader: &mut ckmc2_db_reader_counters_only) {
    _reader.base.suffix_buff = vec![0; _reader.base.suffix_buff_size as usize];
}

#[doc = "Original class: CKMC2DbReader (KMC/kmc_tools/kmc2_db_reader.h:523)"]
#[derive(Clone, Debug, Default)]
pub struct ckmc2_db_reader {
    pub progress_id: u32,
    pub open_mode: KmerDBOpenMode,
    pub sorted: Option<ckmc2_db_reader_sorted_e1db15ba>,
    pub sequential: Option<ckmc2_db_reader_sequential>,
    pub counters_only: Option<ckmc2_db_reader_counters_only>,
    pub finished: bool,
}

#[doc = "Original function: CKMC2DbReader::CKMC2DbReader (KMC/kmc_tools/kmc2_db_reader.h:1921)"]
pub fn ckmc2_db_reader_ckmc2_db_reader(
    header: &ckmer_file_header,
    desc: &cinput_desc,
    percent_progress: &mut cpercent_progress,
    open_mode: KmerDBOpenMode,
) -> Result<ckmc2_db_reader, String> {
    let (progress_id, _) =
        cpercent_progress_register_item_06a9e63d(percent_progress, header.total_kmers);
    let mut reader = ckmc2_db_reader {
        progress_id,
        open_mode,
        ..ckmc2_db_reader::default()
    };
    match open_mode {
        KmerDBOpenMode::Sorted => {
            reader.sorted = Some(ckmc2_db_reader_sorted_e1db15ba_ckmc2_db_reader_sorted(
                header, desc,
            )?);
        }
        KmerDBOpenMode::Sequential => {
            reader.sequential = Some(ckmc2_db_reader_sequential_ckmc2_db_reader_sequential(
                header, desc,
            )?);
        }
        KmerDBOpenMode::CountersOnly => {
            reader.counters_only = Some(
                ckmc2_db_reader_counters_only_ckmc2_db_reader_counters_only(header, desc)?,
            );
        }
    }
    Ok(reader)
}

#[doc = "Original function: CKMC2DbReader::NextBundle (KMC/kmc_tools/kmc2_db_reader.h:1947)"]
pub fn ckmc2_db_reader_next_bundle(
    reader: &mut ckmc2_db_reader,
    bundle: &mut cbundle_27145af4,
    percent_progress: &mut cpercent_progress,
) {
    if let Some(sorted) = &mut reader.sorted {
        ckmc2_db_reader_sorted_e1db15ba_next_bundle(sorted, bundle, &mut reader.finished);
        cpercent_progress_update_item_d6753dff(
            percent_progress,
            reader.progress_id,
            cbundle_size(bundle),
        );
        if reader.finished {
            cpercent_progress_complete(percent_progress, reader.progress_id);
        }
    }
}

#[doc = "Original function: CKMC2DbReader::IgnoreRest (KMC/kmc_tools/kmc2_db_reader.h:1958)"]
pub fn ckmc2_db_reader_ignore_rest(reader: &mut ckmc2_db_reader) {
    if reader.finished {
        return;
    }
    if let Some(sorted) = &mut reader.sorted {
        ckmc2_db_reader_sorted_e1db15ba_ignore_rest(sorted);
    }
    reader.finished = true;
}

#[doc = "Original function: CKMC2DbReader::NextKmerSequential (KMC/kmc_tools/kmc2_db_reader.h:1967)"]
pub fn ckmc2_db_reader_next_kmer_sequential(
    reader: &mut ckmc2_db_reader,
    kmer: &mut String,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if let Some(sequential) = &mut reader.sequential {
        if ckmc2_db_reader_sequential_next_kmer_sequential(sequential, kmer, counter) {
            cpercent_progress_update_item(percent_progress, reader.progress_id);
            return true;
        }
    }
    cpercent_progress_complete(percent_progress, reader.progress_id);
    false
}

#[doc = "Original function: CKMC2DbReader::NextCounter (KMC/kmc_tools/kmc2_db_reader.h:1979)"]
pub fn ckmc2_db_reader_next_counter(
    reader: &mut ckmc2_db_reader,
    counter: &mut u32,
    percent_progress: &mut cpercent_progress,
) -> bool {
    if let Some(counters_only) = &mut reader.counters_only {
        if ckmc2_db_reader_counters_only_next_counter(counters_only, counter) {
            cpercent_progress_update_item(percent_progress, reader.progress_id);
            return true;
        }
    }
    cpercent_progress_complete(percent_progress, reader.progress_id);
    false
}

#[doc = "Original class: CMergerParentSubthread (KMC/kmc_tools/kmc2_db_reader.h:830)"]
#[derive(Clone, Debug, Default)]
pub struct cmerger_parent_subthread_b843958b {}

#[doc = "Original class: CTools (KMC/kmc_tools/kmc_tools.cpp:35)"]
#[derive(Clone, Debug, Default)]
pub struct ctools {}

#[doc = "Original class: CApplication (KMC/kmc_tools/kmc_tools.cpp:556)"]
#[derive(Clone, Debug, Default)]
pub struct capplication {
    pub app_1: Option<Box<capplication>>,
    pub tools: Option<ctools>,
    pub config: cconfig,
    pub is_selected: bool,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum KmerDBOpenMode {
    #[default]
    Sequential,
    Sorted,
    CountersOnly,
}

#[doc = "Original struct: CKmer (KMC/kmc_tools/kmer.h:23)"]
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ckmer<const WORDS: usize = 8> {
    // Store the most significant bases first so word comparison follows k-mer order.
    words: [u64; WORDS],
}

impl<const WORDS: usize> Default for ckmer<WORDS> {
    fn default() -> Self {
        Self { words: [0; WORDS] }
    }
}

impl<const WORDS: usize> ckmer<WORDS> {
    #[inline]
    fn from_kmc2_record(prefix: u64, prefix_len: u32, record: &[u8], suffix_len: usize) -> Self {
        if WORDS == 1 && (1..=8).contains(&suffix_len) && record.len() >= 8 {
            let word = u64::from_be_bytes(record[..8].try_into().unwrap());
            return Self::from_kmc2_word(prefix, prefix_len, word, suffix_len);
        }
        Self::from_prefix_and_suffix(prefix, prefix_len, &record[..suffix_len])
    }

    #[inline]
    fn from_kmc2_word(prefix: u64, prefix_len: u32, word: u64, suffix_len: usize) -> Self {
        // Clear the counter and any bytes from the next record as in
        // CKmer::load_fast, then insert the prefix before the suffix.
        let prefix_bits = prefix_len * 2;
        let prefix = prefix.checked_shl(64 - prefix_bits).unwrap_or(0);
        let suffix_mask = u64::MAX
            .checked_shl((64 - suffix_len * 8) as u32)
            .unwrap_or(0);
        let mut kmer = Self::default();
        kmer.words[0] = prefix | ((word & suffix_mask) >> prefix_bits);
        kmer
    }

    fn from_prefix_and_suffix(prefix: u64, prefix_len: u32, suffix: &[u8]) -> Self {
        let mut kmer = Self::default();
        let prefix_bits = prefix_len * 2;
        if prefix_bits != 0 {
            kmer.words[0] = prefix << (64 - prefix_bits);
        }
        let offset = prefix_bits as usize / 64;
        let shift = prefix_bits % 64;
        for (index, chunk) in suffix.chunks(8).enumerate() {
            let mut bytes = [0; 8];
            bytes[..chunk.len()].copy_from_slice(chunk);
            let word = u64::from_be_bytes(bytes);
            let index = offset + index;
            kmer.words[index] |= word >> shift;
            if shift != 0 && index + 1 < kmer.words.len() {
                kmer.words[index + 1] = word << (64 - shift);
            }
        }
        kmer
    }

    fn decode(&self, len: usize, kmer: &mut String) {
        kmer.clear();
        kmer.reserve(len);
        self.append(len, kmer);
    }

    fn append(&self, len: usize, kmer: &mut String) {
        if WORDS == 1 && len <= 32 {
            let packed_bytes = len.div_ceil(4);
            let bytes = self.words[0].to_be_bytes();
            kmer.reserve(packed_bytes * 4);
            // Write directly to spare capacity, as in kmerToStr. Each table
            // entry is four ASCII bases, including the last partial group.
            unsafe {
                let buffer = kmer.as_mut_vec();
                let start = buffer.len();
                let spare = buffer.as_mut_ptr().add(start);
                for (index, &byte) in bytes[..packed_bytes].iter().enumerate() {
                    let bases = PACKED_DNA_BYTES.as_ptr().add(usize::from(byte) * 4);
                    std::ptr::copy_nonoverlapping(bases, spare.add(index * 4), 4);
                }
                buffer.set_len(start + len);
            }
            return;
        }
        let end = kmer.len() + len;
        let mut bytes_left = len.div_ceil(4);
        for word in self.words {
            let count = bytes_left.min(8);
            append_packed_bases(kmer, &word.to_be_bytes()[..count], 0);
            bytes_left -= count;
            if bytes_left == 0 {
                break;
            }
        }
        kmer.truncate(end);
    }
}

const PACKED_DNA_BYTES: [u8; 256 * 4] = {
    let mut table = [0; 256 * 4];
    let mut index = 0;
    while index < table.len() {
        let shift = 6 - 2 * (index % 4);
        table[index] = b"ACGT"[((index / 4) >> shift) & 3];
        index += 1;
    }
    table
};

const PACKED_DNA: &str = match std::str::from_utf8(&PACKED_DNA_BYTES) {
    Ok(table) => table,
    Err(_) => panic!("invalid packed DNA alphabet"),
};

fn append_packed_bases(kmer: &mut String, bytes: &[u8], mut padding: usize) {
    for &byte in bytes {
        let start = usize::from(byte) * 4;
        kmer.push_str(&PACKED_DNA[start + padding..start + 4]);
        padding = 0;
    }
}

#[doc = "Original struct: CKmerFileHeader (KMC/kmc_tools/kmer_file_header.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct ckmer_file_header {
    pub kmer_len: u32,
    pub mode: u32,
    pub counter_size: u32,
    pub lut_prefix_len: u32,
    pub signature_len: u32,
    pub min_count: u32,
    pub max_count: u64,
    pub total_kmers: u64,
    pub both_strands: bool,
    pub db_version: u32,
    pub header_offset: u32,
    pub no_of_bins: u32,
    pub kmer_file_type: KmerFileType,
    pub encoding: u8,
    pub kff_file_struct: ckfffile_struct,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum KmerFileType {
    #[default]
    Kmc1,
    Kmc2,
    Kff1,
}

#[doc = "Original struct: uint_ (KMC/kmc_tools/meta_oper.h:17)"]
#[derive(Clone, Debug, Default)]
pub struct uint {}

#[doc = "Original class: CNumericConversions (KMC/kmc_tools/nc_utils.h:17)"]
#[derive(Clone, Debug, Default)]
pub struct cnumeric_conversions {}

#[doc = "Original struct: _si (KMC/kmc_tools/nc_utils.h:21)"]
#[derive(Clone, Debug, Default)]
pub struct si {}

impl cnumeric_conversions {
    #[doc = "Original function: CNumericConversions::NDigits (KMC/kmc_tools/nc_utils.h:41)"]
    pub fn n_digits(val: u64) -> usize {
        if val >= 10000 {
            5
        } else if val >= 1000 {
            4
        } else if val >= 100 {
            3
        } else if val >= 10 {
            2
        } else {
            1
        }
    }

    #[doc = "Original function: CNumericConversions::Int2PChar (KMC/kmc_tools/nc_utils.h:54)"]
    pub fn int2_pchar(val: u64) -> String {
        let mut bytes = [0; 20];
        let len = Self::int2_pchar_into(val, &mut bytes);
        std::str::from_utf8(&bytes[..len]).unwrap().to_owned()
    }

    fn int2_pchar_into(val: u64, out: &mut [u8]) -> usize {
        crate::kmc_dump::cnumeric_conversions::int2_pchar_into(val, out)
    }

    #[doc = "Original function: CNumericConversions::Double2PChar (KMC/kmc_tools/nc_utils.h:98)"]
    pub fn double2_pchar(mut val: f64, prec: usize) -> String {
        let pow10 = 10_i32.pow(prec as u32) as f64;
        val += 0.5 / pow10;
        let int_part = val.trunc() as u32;
        let mut fract_part = val.fract();
        let mut out = int_part.to_string();
        out.push('.');
        for _ in 0..prec {
            fract_part *= 10.0;
            out.push(char::from(b'0' + ((fract_part as u32) % 10) as u8));
        }
        out
    }
}

#[doc = "Original class: C2ArgOper (KMC/kmc_tools/operations.h:30)"]
#[derive(Clone, Debug, Default)]
pub struct c2_arg_oper {
    pub input1: cbundle_27145af4,
    pub input2: cbundle_27145af4,
    pub counter_op_type: CounterOpType,
    pub finished: bool,
    pub ignored_rest: bool,
}

#[doc = "Original class: CUnion (KMC/kmc_tools/operations.h:85)"]
#[derive(Clone, Debug, Default)]
pub struct cunion {
    pub base: c2_arg_oper,
}

#[doc = "Original class: CIntersection (KMC/kmc_tools/operations.h:133)"]
#[derive(Clone, Debug, Default)]
pub struct cintersection {
    pub base: c2_arg_oper,
}

#[doc = "Original class: CKmersSubtract (KMC/kmc_tools/operations.h:168)"]
#[derive(Clone, Debug, Default)]
pub struct ckmers_subtract {
    pub base: c2_arg_oper,
}

#[doc = "Original class: CCountersSubtract (KMC/kmc_tools/operations.h:215)"]
#[derive(Clone, Debug, Default)]
pub struct ccounters_subtract {
    pub base: c2_arg_oper,
}

#[doc = "Original class: CComparer (KMC/kmc_tools/operations.h:258)"]
#[derive(Clone, Debug, Default)]
pub struct ccomparer {
    pub input1: cbundle_27145af4,
    pub input2: cbundle_27145af4,
}

#[doc = "Original function: C2ArgOper::C2ArgOper (KMC/kmc_tools/operations.h:36)"]
pub fn c2_arg_oper_c2_arg_oper(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
    counter_op_type: CounterOpType,
) -> c2_arg_oper {
    c2_arg_oper {
        input1,
        input2,
        counter_op_type,
        ..Default::default()
    }
}

#[doc = "Original function: C2ArgOper::EqualsToOuputBundle (KMC/kmc_tools/operations.h:41)"]
pub fn c2_arg_oper_equals_to_ouput_bundle(oper: &c2_arg_oper, output: &mut cbundle_27145af4) {
    let (Some(kmer), Some(counter1), Some(counter2)) = (
        cbundle_top_kmer(&oper.input1),
        cbundle_top_counter(&oper.input1),
        cbundle_top_counter(&oper.input2),
    ) else {
        return;
    };
    let counter = match oper.counter_op_type {
        CounterOpType::Min => counter1.min(counter2),
        CounterOpType::Max => counter1.max(counter2),
        CounterOpType::Sum => counter1.saturating_add(counter2),
        CounterOpType::Diff if counter1 > counter2 => counter1 - counter2,
        CounterOpType::FromDb1 => counter1,
        CounterOpType::FromDb2 => counter2,
        CounterOpType::None | CounterOpType::Diff => return,
    };
    cbundle_insert(output, kmer.to_owned(), counter);
}

#[doc = "Original function: C2ArgOper::IgnoreRest (KMC/kmc_tools/operations.h:68)"]
pub fn c2_arg_oper_ignore_rest(oper: &mut c2_arg_oper) {
    cbundle_ignore_rest(&mut oper.input1);
    cbundle_ignore_rest(&mut oper.input2);
    oper.finished = true;
    oper.ignored_rest = true;
}

#[doc = "Original function: C2ArgOper::~C2ArgOper (KMC/kmc_tools/operations.h:75)"]
pub fn c2_arg_oper_destructor_c2_arg_oper(oper: c2_arg_oper) {
    drop(oper);
}

#[doc = "Original function: CUnion::CUnion (KMC/kmc_tools/operations.h:88)"]
pub fn cunion_cunion(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
    counter_op_type: CounterOpType,
) -> cunion {
    cunion {
        base: c2_arg_oper_c2_arg_oper(input1, input2, counter_op_type),
    }
}

#[doc = "Original function: CUnion::NextBundle (KMC/kmc_tools/operations.h:91)"]
pub fn cunion_next_bundle(
    union: &mut cunion,
    output: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) {
    use std::cmp::Ordering::*;
    let oper = &mut union.base;
    while !cbundle_finished(&mut oper.input1, progress)
        && !cbundle_finished(&mut oper.input2, progress)
    {
        if cbundle_full(output) {
            return;
        }
        let kmer1 = cbundle_top_kmer(&oper.input1).unwrap();
        let kmer2 = cbundle_top_kmer(&oper.input2).unwrap();
        match kmer1.cmp(kmer2) {
            Equal => {
                c2_arg_oper_equals_to_ouput_bundle(oper, output);
                cbundle_pop(&mut oper.input1);
                cbundle_pop(&mut oper.input2);
            }
            Less => {
                let counter = cbundle_top_counter(&oper.input1).unwrap();
                cbundle_insert(output, kmer1.to_owned(), counter);
                cbundle_pop(&mut oper.input1);
            }
            Greater => {
                let counter = cbundle_top_counter(&oper.input2).unwrap();
                cbundle_insert(output, kmer2.to_owned(), counter);
                cbundle_pop(&mut oper.input2);
            }
        }
    }
    let input = if cbundle_finished(&mut oper.input1, progress) {
        &mut oper.input2
    } else {
        &mut oper.input1
    };
    while !cbundle_finished(input, progress) {
        if cbundle_full(output) {
            return;
        }
        let kmer = cbundle_top_kmer(input).unwrap().to_owned();
        let counter = cbundle_top_counter(input).unwrap();
        cbundle_insert(output, kmer, counter);
        cbundle_pop(input);
    }
    oper.finished = true;
}

#[doc = "Original function: CIntersection::CIntersection (KMC/kmc_tools/operations.h:136)"]
pub fn cintersection_cintersection(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
    counter_op_type: CounterOpType,
) -> cintersection {
    cintersection {
        base: c2_arg_oper_c2_arg_oper(input1, input2, counter_op_type),
    }
}

#[doc = "Original function: CIntersection::NextBundle (KMC/kmc_tools/operations.h:139)"]
pub fn cintersection_next_bundle(
    intersection: &mut cintersection,
    output: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) {
    use std::cmp::Ordering::*;
    let oper = &mut intersection.base;
    while !cbundle_finished(&mut oper.input1, progress)
        && !cbundle_finished(&mut oper.input2, progress)
    {
        let kmer1 = cbundle_top_kmer(&oper.input1).unwrap();
        let kmer2 = cbundle_top_kmer(&oper.input2).unwrap();
        match kmer1.cmp(kmer2) {
            Equal => {
                c2_arg_oper_equals_to_ouput_bundle(oper, output);
                cbundle_pop(&mut oper.input1);
                cbundle_pop(&mut oper.input2);
                if cbundle_full(output) {
                    return;
                }
            }
            Less => cbundle_pop(&mut oper.input1),
            Greater => cbundle_pop(&mut oper.input2),
        }
    }
    c2_arg_oper_ignore_rest(oper);
}

#[doc = "Original function: CKmersSubtract::CKmersSubtract (KMC/kmc_tools/operations.h:171)"]
pub fn ckmers_subtract_ckmers_subtract(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
) -> ckmers_subtract {
    ckmers_subtract {
        base: c2_arg_oper_c2_arg_oper(input1, input2, CounterOpType::None),
    }
}

#[doc = "Original function: CKmersSubtract::NextBundle (KMC/kmc_tools/operations.h:174)"]
pub fn ckmers_subtract_next_bundle(
    subtract: &mut ckmers_subtract,
    output: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) {
    use std::cmp::Ordering::*;
    let oper = &mut subtract.base;
    while !cbundle_finished(&mut oper.input1, progress)
        && !cbundle_finished(&mut oper.input2, progress)
    {
        let kmer1 = cbundle_top_kmer(&oper.input1).unwrap();
        let kmer2 = cbundle_top_kmer(&oper.input2).unwrap();
        match kmer2.cmp(kmer1) {
            Less => cbundle_pop(&mut oper.input2),
            Equal => {
                cbundle_pop(&mut oper.input1);
                cbundle_pop(&mut oper.input2);
            }
            Greater => {
                let counter = cbundle_top_counter(&oper.input1).unwrap();
                cbundle_insert(output, kmer1.to_owned(), counter);
                cbundle_pop(&mut oper.input1);
                if cbundle_full(output) {
                    return;
                }
            }
        }
    }
    cbundle_ignore_rest(&mut oper.input2);
    while !cbundle_finished(&mut oper.input1, progress) {
        if cbundle_full(output) {
            return;
        }
        let kmer = cbundle_top_kmer(&oper.input1).unwrap().to_owned();
        let counter = cbundle_top_counter(&oper.input1).unwrap();
        cbundle_insert(output, kmer, counter);
        cbundle_pop(&mut oper.input1);
    }
    oper.finished = true;
}

#[doc = "Original function: CCountersSubtract::CCountersSubtract (KMC/kmc_tools/operations.h:218)"]
pub fn ccounters_subtract_ccounters_subtract(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
    counter_op_type: CounterOpType,
) -> ccounters_subtract {
    ccounters_subtract {
        base: c2_arg_oper_c2_arg_oper(input1, input2, counter_op_type),
    }
}

#[doc = "Original function: CCountersSubtract::NextBundle (KMC/kmc_tools/operations.h:221)"]
pub fn ccounters_subtract_next_bundle(
    subtract: &mut ccounters_subtract,
    output: &mut cbundle_27145af4,
    progress: &mut cpercent_progress,
) {
    use std::cmp::Ordering::*;
    let oper = &mut subtract.base;
    while !cbundle_finished(&mut oper.input1, progress)
        && !cbundle_finished(&mut oper.input2, progress)
    {
        let kmer1 = cbundle_top_kmer(&oper.input1).unwrap();
        let kmer2 = cbundle_top_kmer(&oper.input2).unwrap();
        match kmer2.cmp(kmer1) {
            Less => cbundle_pop(&mut oper.input2),
            Equal => {
                c2_arg_oper_equals_to_ouput_bundle(oper, output);
                cbundle_pop(&mut oper.input1);
                cbundle_pop(&mut oper.input2);
                if cbundle_full(output) {
                    return;
                }
            }
            Greater => {
                let counter = cbundle_top_counter(&oper.input1).unwrap();
                cbundle_insert(output, kmer1.to_owned(), counter);
                cbundle_pop(&mut oper.input1);
                if cbundle_full(output) {
                    return;
                }
            }
        }
    }
    cbundle_ignore_rest(&mut oper.input2);
    while !cbundle_finished(&mut oper.input1, progress) {
        if cbundle_full(output) {
            return;
        }
        let kmer = cbundle_top_kmer(&oper.input1).unwrap().to_owned();
        let counter = cbundle_top_counter(&oper.input1).unwrap();
        cbundle_insert(output, kmer, counter);
        cbundle_pop(&mut oper.input1);
    }
    oper.finished = true;
}

#[doc = "Original function: CComparer::CComparer (KMC/kmc_tools/operations.h:262)"]
pub fn ccomparer_ccomparer(input1: cbundle_27145af4, input2: cbundle_27145af4) -> ccomparer {
    ccomparer { input1, input2 }
}

#[doc = "Original function: CComparer::Equals (KMC/kmc_tools/operations.h:267)"]
pub fn ccomparer_equals(comparer: &mut ccomparer, progress: &mut cpercent_progress) -> bool {
    while !cbundle_finished(&mut comparer.input1, progress)
        && !cbundle_finished(&mut comparer.input2, progress)
    {
        if cbundle_top_counter(&comparer.input1) != cbundle_top_counter(&comparer.input2)
            || cbundle_top_kmer(&comparer.input1) != cbundle_top_kmer(&comparer.input2)
        {
            cbundle_ignore_rest(&mut comparer.input1);
            cbundle_ignore_rest(&mut comparer.input2);
            return false;
        }
        cbundle_pop(&mut comparer.input1);
        cbundle_pop(&mut comparer.input2);
    }
    if !cbundle_finished(&mut comparer.input1, progress)
        || !cbundle_finished(&mut comparer.input2, progress)
    {
        let _ = writeln!(std::io::stdout().lock(), "one of input is not finished");
        cbundle_ignore_rest(&mut comparer.input1);
        cbundle_ignore_rest(&mut comparer.input2);
        return false;
    }
    true
}

#[doc = "Original class: CSimpleOperation (KMC/kmc_tools/operations.h:298)"]
#[derive(Debug)]
pub struct csimple_operation_e3c67154 {
    pub input1: cbundle_27145af4,
    pub input2: cbundle_27145af4,
    pub outputs: Vec<coutput_bundle>,
    pub outputs_for_equals: Vec<usize>,
    pub outputs_for_1st_lower: Vec<usize>,
    pub outputs_for_2nd_lower: Vec<usize>,
}

#[doc = "Original function: CSimpleOperation::CSimpleOperation (KMC/kmc_tools/operations.h:309)"]
pub fn csimple_operation_csimple_operation(
    input1: cbundle_27145af4,
    input2: cbundle_27145af4,
    outputs: Vec<coutput_bundle>,
) -> csimple_operation_e3c67154 {
    use SimpleOpType::*;
    let mut operation = csimple_operation_e3c67154 {
        input1,
        input2,
        outputs,
        outputs_for_equals: Vec::new(),
        outputs_for_1st_lower: Vec::new(),
        outputs_for_2nd_lower: Vec::new(),
    };
    for (i, output) in operation.outputs.iter().enumerate() {
        let op_type = coutput_bundle_get_op_type(output);
        if matches!(
            op_type,
            Intersect | Union | CountersSubtraction | ReverseCountersSubtraction
        ) {
            operation.outputs_for_equals.push(i);
        }
        if matches!(op_type, Union | KmersSubtraction | CountersSubtraction) {
            operation.outputs_for_1st_lower.push(i);
        }
        if matches!(
            op_type,
            Union | ReverseKmersSubtraction | ReverseCountersSubtraction
        ) {
            operation.outputs_for_2nd_lower.push(i);
        }
    }
    operation
}

#[doc = "Original struct: CEqNotifier (KMC/kmc_tools/operations.h:330)"]
#[derive(Clone, Debug, Default)]
pub struct ceq_notifier {}

#[doc = "Original function: CEqNotifier::Notify (KMC/kmc_tools/operations.h:332)"]
pub fn ceq_notifier_notify(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    kmer: &str,
    counter1: u32,
    counter2: u32,
) -> Result<(), String> {
    for &i in &operation.outputs_for_equals {
        let output = &mut operation.outputs[i];
        let counter = if output.op_type == SimpleOpType::ReverseCountersSubtraction {
            coutput_bundle_get_counter(output, counter2, counter1)
        } else {
            coutput_bundle_get_counter(output, counter1, counter2)
        };
        coutput_bundle_insert_and_send_if_full(
            output,
            kmer.to_owned(),
            counter,
            Some(&mut writers[i]),
        )?;
    }
    Ok(())
}

#[doc = "Original struct: CEqNotifierEmpty (KMC/kmc_tools/operations.h:345)"]
#[derive(Clone, Debug, Default)]
pub struct ceq_notifier_empty {}

#[doc = "Original struct: C1stLowerNotifier (KMC/kmc_tools/operations.h:350)"]
#[derive(Clone, Debug, Default)]
pub struct c1st_lower_notifier {}

#[doc = "Original function: C1stLowerNotifier::Notify (KMC/kmc_tools/operations.h:352)"]
pub fn c1st_lower_notifier_notify(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    kmer: &str,
    counter: u32,
) -> Result<(), String> {
    for &i in &operation.outputs_for_1st_lower {
        coutput_bundle_insert_and_send_if_full(
            &mut operation.outputs[i],
            kmer.to_owned(),
            counter,
            Some(&mut writers[i]),
        )?;
    }
    Ok(())
}

#[doc = "Original struct: CLowerNotifierEmpty (KMC/kmc_tools/operations.h:358)"]
#[derive(Clone, Debug, Default)]
pub struct clower_notifier_empty {}

#[doc = "Original struct: C2ndLowerNotifier (KMC/kmc_tools/operations.h:363)"]
#[derive(Clone, Debug, Default)]
pub struct c2nd_lower_notifier {}

#[doc = "Original function: C2ndLowerNotifier::Notify (KMC/kmc_tools/operations.h:365)"]
pub fn c2nd_lower_notifier_notify(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    kmer: &str,
    counter: u32,
) -> Result<(), String> {
    for &i in &operation.outputs_for_2nd_lower {
        coutput_bundle_insert_and_send_if_full(
            &mut operation.outputs[i],
            kmer.to_owned(),
            counter,
            Some(&mut writers[i]),
        )?;
    }
    Ok(())
}

#[doc = "Original function: CSimpleOperation::process_impl (KMC/kmc_tools/operations.h:373)"]
pub fn csimple_operation_process_impl(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    progress: &mut cpercent_progress,
) -> Result<(), String> {
    csimple_operation_process_with_notifiers::<true, true, true>(operation, writers, progress)
}

fn csimple_operation_process_with_notifiers<
    const EQ: bool,
    const FIRST: bool,
    const SECOND: bool,
>(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    progress: &mut cpercent_progress,
) -> Result<(), String> {
    use std::cmp::Ordering::*;
    while !cbundle_finished(&mut operation.input1, progress)
        && !cbundle_finished(&mut operation.input2, progress)
    {
        let kmer1 = cbundle_top_kmer(&operation.input1).unwrap();
        let kmer2 = cbundle_top_kmer(&operation.input2).unwrap();
        let counter1 = cbundle_top_counter(&operation.input1).unwrap();
        let counter2 = cbundle_top_counter(&operation.input2).unwrap();
        match kmer1.cmp(kmer2) {
            Equal => {
                if EQ {
                    let kmer = kmer1.to_owned();
                    ceq_notifier_notify(operation, writers, &kmer, counter1, counter2)?;
                }
                cbundle_pop(&mut operation.input1);
                cbundle_pop(&mut operation.input2);
            }
            Less => {
                if FIRST {
                    let kmer = kmer1.to_owned();
                    c1st_lower_notifier_notify(operation, writers, &kmer, counter1)?;
                }
                cbundle_pop(&mut operation.input1);
            }
            Greater => {
                if SECOND {
                    let kmer = kmer2.to_owned();
                    c2nd_lower_notifier_notify(operation, writers, &kmer, counter2)?;
                }
                cbundle_pop(&mut operation.input2);
            }
        }
    }
    Ok(())
}

#[doc = "Original function: CSimpleOperation::Process (KMC/kmc_tools/operations.h:493)"]
pub fn csimple_operation_process(
    operation: &mut csimple_operation_e3c67154,
    writers: &mut [cdb_writer_0a2b36d3],
    progress: &mut cpercent_progress,
) -> Result<(), String> {
    let active = (
        !operation.outputs_for_equals.is_empty(),
        !operation.outputs_for_1st_lower.is_empty(),
        !operation.outputs_for_2nd_lower.is_empty(),
    );
    let dispatch = match active {
        (false, false, false) => csimple_operation_process_with_notifiers::<false, false, false>,
        (false, false, true) => csimple_operation_process_with_notifiers::<false, false, true>,
        (false, true, false) => csimple_operation_process_with_notifiers::<false, true, false>,
        (false, true, true) => csimple_operation_process_with_notifiers::<false, true, true>,
        (true, false, false) => csimple_operation_process_with_notifiers::<true, false, false>,
        (true, false, true) => csimple_operation_process_with_notifiers::<true, false, true>,
        (true, true, false) => csimple_operation_process_with_notifiers::<true, true, false>,
        (true, true, true) => csimple_operation_process_with_notifiers::<true, true, true>,
    };
    dispatch(operation, writers, progress)?;
    if operation.outputs_for_1st_lower.is_empty() {
        cbundle_ignore_rest(&mut operation.input1);
    } else {
        while !cbundle_finished(&mut operation.input1, progress) {
            let kmer = cbundle_top_kmer(&operation.input1).unwrap().to_owned();
            let counter = cbundle_top_counter(&operation.input1).unwrap();
            c1st_lower_notifier_notify(operation, writers, &kmer, counter)?;
            cbundle_pop(&mut operation.input1);
        }
    }
    if operation.outputs_for_2nd_lower.is_empty() {
        cbundle_ignore_rest(&mut operation.input2);
    } else {
        while !cbundle_finished(&mut operation.input2, progress) {
            let kmer = cbundle_top_kmer(&operation.input2).unwrap().to_owned();
            let counter = cbundle_top_counter(&operation.input2).unwrap();
            c2nd_lower_notifier_notify(operation, writers, &kmer, counter)?;
            cbundle_pop(&mut operation.input2);
        }
    }
    if let Some(error) =
        cbundle_read_error(&operation.input1).or_else(|| cbundle_read_error(&operation.input2))
    {
        return Err(error);
    }
    for (output, writer) in operation.outputs.iter_mut().zip(writers) {
        coutput_bundle_notify_finish(output, Some(writer))?;
    }
    Ok(())
}

#[doc = "Original class: COutputParser (KMC/kmc_tools/output_parser.h:35)"]
#[derive(Clone, Debug, Default)]
pub struct coutput_parser {
    pub tokens: Vec<Token>,
    pub input: HashMap<String, u32>,
    pub curr_token: Token,
    pub pos: usize,
}

#[doc = "Original class: CParametersParser (KMC/kmc_tools/parameters_parser.h:17)"]
#[derive(Clone, Debug, Default)]
pub struct cparameters_parser {
    pub argc: usize,
    pub argv: Vec<String>,
    pub pos: usize,
    pub config: cconfig,
    pub warnings: Vec<String>,
    pub print_usage_on_error: bool,
}

#[doc = "Original class: CParser (KMC/kmc_tools/parser.h:28)"]
#[derive(Clone, Debug, Default)]
pub struct cparser {
    pub lines: Vec<String>,
    pub line_pos: usize,
    pub line_no: u32,
    pub input: HashMap<String, u32>,
    pub config: cconfig,
    pub tokenizer: ctokenizer,
    pub tokens: Vec<Token>,
}

#[doc = "Original class: CPercentProgress (KMC/kmc_tools/percent_progress.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct cpercent_progress {
    pub ignore_rest: bool,
    pub hide_progress: bool,
    pub items: Vec<cdisplay_item>,
    emit_stderr: bool,
}

#[doc = "Original struct: CDisplayItem (KMC/kmc_tools/percent_progress.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct cdisplay_item {
    pub name: String,
    pub cur_val: u64,
    pub max_val: u64,
    pub cur_percent: u32,
    pub to_next_update: u32,
    pub to_next_update_pattern: u32,
}

#[doc = "Original class: CSufWriteQueue (KMC/kmc_tools/queues.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct csuf_write_queue {
    pub buf_size: u32,
    pub max_inside: u32,
    pub content: VecDeque<(Vec<u8>, u32)>,
    pub n_writers: u32,
}

#[doc = "Original class: CCircularQueue (KMC/kmc_tools/queues.h:88)"]
#[derive(Clone, Debug, Default)]
pub struct ccircular_queue<K = String> {
    pub buff: Vec<cbundle_data<K>>,
    pub full: bool,
    pub is_completed: bool,
    pub start: usize,
    pub end: usize,
    pub forced_to_finish: bool,
}

#[doc = "Original class: CInputFilesQueue (KMC/kmc_tools/queues.h:175)"]
#[derive(Clone, Debug, Default)]
pub struct cinput_files_queue {
    pub q: VecDeque<String>,
}

#[doc = "Original class: CMemoryPool (KMC/kmc_tools/queues.h:205)"]
#[derive(Clone, Debug, Default)]
pub struct cmemory_pool {
    pub total_size: i64,
    pub part_size: i64,
    pub n_parts_total: i64,
    pub n_parts_free: i64,
    pub parts: Vec<Vec<u8>>,
    pub stack: Vec<u32>,
}

#[doc = "Original class: CPartQueue (KMC/kmc_tools/queues.h:342)"]
#[derive(Clone, Debug, Default)]
pub struct cpart_queue {
    pub q: VecDeque<(Vec<u8>, u64)>,
    pub is_completed: bool,
    pub n_readers: i32,
}

#[doc = "Original struct: CFilteringQueues (KMC/kmc_tools/queues.h:399)"]
#[derive(Clone, Debug, Default)]
pub struct cfiltering_queues {
    pub input_files_queue: cinput_files_queue,
    pub input_part_queue: cpart_queue,
    pub filtered_part_queue: cpart_queue,
    pub pmm_fastq_reader: cmemory_pool,
    pub pmm_fastq_filter: cmemory_pool,
}

#[doc = "Original function: CSufWriteQueue::init (KMC/kmc_tools/queues.h:38)"]
pub fn csuf_write_queue_init(queue: &mut csuf_write_queue, buf_size: u32, max_inside: u32) {
    queue.buf_size = buf_size;
    queue.max_inside = max_inside;
    queue.n_writers = 1;
    queue.content.clear();
}

#[doc = "Original function: CSufWriteQueue::push (KMC/kmc_tools/queues.h:45)"]
pub fn csuf_write_queue_push(queue: &mut csuf_write_queue, buf: &mut Vec<u8>, size: u32) -> bool {
    if queue.content.len() >= queue.max_inside as usize {
        return false;
    }
    let old = std::mem::replace(buf, Vec::with_capacity(queue.buf_size as usize));
    queue.content.push_back((old, size));
    true
}

#[doc = "Original function: CSufWriteQueue::pop (KMC/kmc_tools/queues.h:58)"]
pub fn csuf_write_queue_pop(queue: &mut csuf_write_queue) -> Option<(Vec<u8>, u32)> {
    if queue.n_writers == 0 && queue.content.is_empty() {
        return None;
    }
    queue.content.pop_front()
}

#[doc = "Original function: CSufWriteQueue::mark_completed (KMC/kmc_tools/queues.h:78)"]
pub fn csuf_write_queue_mark_completed(queue: &mut csuf_write_queue) {
    queue.n_writers = queue.n_writers.saturating_sub(1);
}

#[doc = "Original function: CCircularQueue::CCircularQueue (KMC/kmc_tools/queues.h:100)"]
pub fn ccircular_queue_ccircular_queue(size: i32, bundle_size: u32) -> ccircular_queue {
    ccircular_queue_with_capacity(size, bundle_size)
}

fn ccircular_queue_with_capacity<K>(size: i32, bundle_size: u32) -> ccircular_queue<K> {
    let size = size.max(0) as usize;
    let mut buff = Vec::with_capacity(size);
    for _ in 0..size {
        buff.push(cbundle_data_with_capacity(bundle_size));
    }
    ccircular_queue {
        buff,
        full: false,
        is_completed: false,
        start: 0,
        end: 0,
        forced_to_finish: false,
    }
}

#[doc = "Original function: CCircularQueue::CCircularQueue (KMC/kmc_tools/queues.h:109)"]
pub fn ccircular_queue_ccircular_queue_3ddc813b(size: i32) -> ccircular_queue {
    let size = size.max(0) as usize;
    ccircular_queue {
        buff: vec![cbundle_data::default(); size],
        full: false,
        is_completed: false,
        start: 0,
        end: 0,
        forced_to_finish: false,
    }
}

#[doc = "Original function: CCircularQueue::push (KMC/kmc_tools/queues.h:114)"]
pub fn ccircular_queue_push<K>(
    queue: &mut ccircular_queue<K>,
    bundle_data: &mut cbundle_data<K>,
) -> bool {
    if queue.forced_to_finish || queue.full || queue.buff.is_empty() {
        return false;
    }
    let capacity = bundle_data.size;
    std::mem::swap(&mut queue.buff[queue.end], bundle_data);
    bundle_data.size = capacity;
    cbundle_data_clear(bundle_data);
    queue.end = queue.end.wrapping_add(1) % queue.buff.len();
    if queue.end == queue.start {
        queue.full = true;
    }
    true
}

#[doc = "Original function: CCircularQueue::pop (KMC/kmc_tools/queues.h:137)"]
pub fn ccircular_queue_pop<K>(
    queue: &mut ccircular_queue<K>,
    bundle_data: &mut cbundle_data<K>,
) -> bool {
    if queue.forced_to_finish {
        return false;
    }
    if queue.is_completed && !queue.full && queue.start == queue.end {
        return false;
    }
    if !queue.full && queue.start == queue.end {
        return false;
    }
    std::mem::swap(&mut queue.buff[queue.start], bundle_data);
    queue.buff[queue.start].size = bundle_data.size;
    cbundle_data_clear(&mut queue.buff[queue.start]);
    queue.start = queue.start.wrapping_add(1) % queue.buff.len();
    queue.full = false;
    true
}

#[doc = "Original function: CCircularQueue::mark_completed (KMC/kmc_tools/queues.h:158)"]
pub fn ccircular_queue_mark_completed<K>(queue: &mut ccircular_queue<K>) {
    queue.is_completed = true;
}

#[doc = "Original function: CCircularQueue::force_finish (KMC/kmc_tools/queues.h:171)"]
pub fn ccircular_queue_force_finish<K>(queue: &mut ccircular_queue<K>) {
    queue.forced_to_finish = true;
}

#[doc = "Original function: CInputFilesQueue::CInputFilesQueue (KMC/kmc_tools/queues.h:184)"]
pub fn cinput_files_queue_cinput_files_queue(file_names: &[String]) -> cinput_files_queue {
    cinput_files_queue {
        q: file_names.iter().cloned().collect(),
    }
}

#[doc = "Original function: CInputFilesQueue::pop (KMC/kmc_tools/queues.h:192)"]
pub fn cinput_files_queue_pop(queue: &mut cinput_files_queue) -> Option<String> {
    queue.q.pop_front()
}

#[doc = "Original function: CMemoryPool::CMemoryPool (KMC/kmc_tools/queues.h:219)"]
pub fn cmemory_pool_cmemory_pool(total_size: i64, part_size: i64) -> cmemory_pool {
    let mut pool = cmemory_pool::default();
    cmemory_pool_prepare(&mut pool, total_size, part_size);
    pool
}

#[doc = "Original function: CMemoryPool::~CMemoryPool (KMC/kmc_tools/queues.h:224)"]
pub fn cmemory_pool_destructor_cmemory_pool(pool: &mut cmemory_pool) {
    cmemory_pool_release(pool);
}

#[doc = "Original function: CMemoryPool::prepare (KMC/kmc_tools/queues.h:228)"]
pub fn cmemory_pool_prepare(pool: &mut cmemory_pool, total_size: i64, part_size: i64) {
    cmemory_pool_release(pool);
    if part_size <= 0 {
        return;
    }
    pool.n_parts_total = total_size / part_size;
    pool.part_size = ((part_size + 15) / 16) * 16;
    pool.n_parts_free = pool.n_parts_total;
    pool.total_size = pool.n_parts_total * pool.part_size;
    pool.parts = (0..pool.n_parts_total)
        .map(|_| vec![0; pool.part_size as usize])
        .collect();
    pool.stack = (0..pool.n_parts_total as u32).collect();
}

#[doc = "Original function: CMemoryPool::release (KMC/kmc_tools/queues.h:246)"]
pub fn cmemory_pool_release(pool: &mut cmemory_pool) {
    pool.parts.clear();
    pool.stack.clear();
}

#[doc = "Original function: CMemoryPool::reserve (KMC/kmc_tools/queues.h:259)"]
pub fn cmemory_pool_reserve(pool: &mut cmemory_pool) -> Option<u32> {
    let idx = pool.stack.pop()?;
    pool.n_parts_free -= 1;
    Some(idx)
}

#[doc = "Original function: CMemoryPool::free (KMC/kmc_tools/queues.h:309)"]
pub fn cmemory_pool_free(pool: &mut cmemory_pool, part: u32) {
    pool.stack.push(part);
    pool.n_parts_free += 1;
}

#[doc = "Original function: CPartQueue::CPartQueue (KMC/kmc_tools/queues.h:353)"]
pub fn cpart_queue_cpart_queue(n_readers: i32) -> cpart_queue {
    cpart_queue {
        q: VecDeque::new(),
        is_completed: false,
        n_readers,
    }
}

#[doc = "Original function: CPartQueue::~CPartQueue (KMC/kmc_tools/queues.h:358)"]
pub fn cpart_queue_destructor_cpart_queue(_queue: cpart_queue) {}

#[doc = "Original function: CPartQueue::empty (KMC/kmc_tools/queues.h:360)"]
pub fn cpart_queue_empty(queue: &cpart_queue) -> bool {
    queue.q.is_empty()
}

#[doc = "Original function: CPartQueue::completed (KMC/kmc_tools/queues.h:364)"]
pub fn cpart_queue_completed(queue: &cpart_queue) -> bool {
    queue.q.is_empty() && queue.n_readers == 0
}

#[doc = "Original function: CPartQueue::mark_completed (KMC/kmc_tools/queues.h:369)"]
pub fn cpart_queue_mark_completed(queue: &mut cpart_queue) {
    queue.n_readers -= 1;
}

#[doc = "Original function: CPartQueue::push (KMC/kmc_tools/queues.h:375)"]
pub fn cpart_queue_push(queue: &mut cpart_queue, part: Vec<u8>, size: u64) {
    queue.q.push_back((part, size));
}

#[doc = "Original function: CPartQueue::pop (KMC/kmc_tools/queues.h:384)"]
pub fn cpart_queue_pop(queue: &mut cpart_queue) -> Option<(Vec<u8>, u64)> {
    if queue.q.is_empty() {
        return None;
    }
    queue.q.pop_front()
}

#[doc = "Original class: CThreadWatchImpl (KMC/kmc_tools/thread_watch.cpp:27)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch_impl {
    pub start: Option<Instant>,
    pub stop: Option<Instant>,
}

#[doc = "Original class: CThreadWatchImpl (KMC/kmc_tools/thread_watch.h:16)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch_impl_9ecfcb8e {
    pub start: Option<Instant>,
    pub stop: Option<Instant>,
}

#[doc = "Original class: CThreadWatch (KMC/kmc_tools/thread_watch.h:19)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch {
    pub pimpl: cthread_watch_impl,
}

#[doc = "Original class: CThreadWatch (KMC/kmc_tools/thread_watch.h:37)"]
#[derive(Clone, Debug, Default)]
pub struct cthread_watch_0bf0ab04 {
    pub start: Option<Instant>,
    pub stop: Option<Instant>,
}

#[doc = "Original class: CTimer (KMC/kmc_tools/timer.h:15)"]
#[derive(Clone, Debug, Default)]
pub struct ctimer {}

#[doc = "Original class: CTokenizer (KMC/kmc_tools/tokenizer.h:27)"]
#[derive(Clone, Debug, Default)]
pub struct ctokenizer {
    pub token_patterns: Vec<(String, TokenType)>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TokenType {
    #[default]
    Terminator,
    Variable,
    PlusOper,
    StrictMinusOper,
    CounterMinusOper,
    MulOper,
    ParenthesisOpen,
    ParenthesisClose,
    DiffModifier,
    SumModifier,
    MinModifier,
    MaxModifier,
    LeftModifier,
    RightModifier,
}

pub type Token = (String, TokenType);

#[doc = "Original function: CFastqReader::CFastqReader (KMC/kmc_tools/fastq_reader.cpp:27)"]
pub fn cfastq_reader_cfastq_reader(
    file_type: FilteringFileType,
    gzip_buffer_size: u32,
    kmer_len: i32,
) -> cfastq_reader {
    cfastq_reader {
        input_file_name: String::new(),
        file_type,
        kmer_len,
        mode: FastqReaderMode::Plain,
        part_size: 1 << 23,
        part: Vec::new(),
        part_filled: 0,
        gzip_buffer_size,
        opened: false,
        cursor: 0,
        data: Vec::new(),
        input: None,
        end_reached: false,
    }
}

#[doc = "Original function: CFastqReader::~CFastqReader (KMC/kmc_tools/fastq_reader.cpp:49)"]
pub fn cfastq_reader_destructor_cfastq_reader(reader: &mut cfastq_reader) {
    reader.opened = false;
    reader.input = None;
    reader.part.clear();
    reader.data.clear();
}

#[doc = "Original function: CFastqReader::SetNames (KMC/kmc_tools/fastq_reader.cpp:68)"]
pub fn cfastq_reader_set_names(reader: &mut cfastq_reader, input_file_name: String) -> bool {
    reader.input_file_name = input_file_name;
    if reader.input_file_name.len() > 3 && reader.input_file_name.ends_with(".gz") {
        reader.mode = FastqReaderMode::Gzip;
    } else {
        reader.mode = FastqReaderMode::Plain;
    }
    true
}

#[doc = "Original function: CFastqReader::SetPartSize (KMC/kmc_tools/fastq_reader.cpp:83)"]
pub fn cfastq_reader_set_part_size(reader: &mut cfastq_reader, part_size: u64) -> bool {
    if reader.opened {
        return false;
    }
    if !(1 << 20..=1 << 30).contains(&part_size) {
        return false;
    }
    reader.part_size = part_size;
    true
}

#[doc = "Original function: CFastqReader::OpenFiles (KMC/kmc_tools/fastq_reader.cpp:98)"]
pub fn cfastq_reader_open_files(reader: &mut cfastq_reader) -> bool {
    if reader.opened {
        return false;
    }
    let Ok(file) = File::open(&reader.input_file_name) else {
        return false;
    };
    reader.data.clear();
    reader.part.clear();
    reader.end_reached = false;
    let input = BufReader::new(file);
    reader.input = Some(match reader.mode {
        FastqReaderMode::Plain => FastqInput::Plain(input),
        FastqReaderMode::Gzip => {
            FastqInput::Gzip(Box::new(flate2::read::MultiGzDecoder::new(input)))
        }
    });
    reader.cursor = 0;
    reader.part_filled = 0;
    reader.opened = true;
    true
}

#[doc = "Original function: CFastqReader::GetPart (KMC/kmc_tools/fastq_reader.cpp:127)"]
pub fn cfastq_reader_get_part(reader: &mut cfastq_reader) -> Result<Option<Vec<u8>>, String> {
    if !reader.opened || cfastq_reader_is_eof(reader) {
        return Ok(None);
    }
    let total = if let Some(input) = &mut reader.input {
        let target = reader.part_size as usize;
        let mut filled = reader.part.len();
        reader.part.resize(target, 0);
        while filled < target {
            let count = input.read(&mut reader.part[filled..]).map_err(|error| {
                format!(
                    "Error: Cannot read file {}: {error}\n",
                    reader.input_file_name
                )
            })?;
            if count == 0 {
                reader.end_reached = true;
                break;
            }
            filled += count;
        }
        reader.part.truncate(filled);
        // Keep CRLF together at a block boundary. If this is a bare CR,
        // leave the extra byte in the carry buffer for the next record.
        if filled == target && reader.part.last() == Some(&b'\r') {
            let mut next = [0];
            if input.read(&mut next).map_err(|error| {
                format!(
                    "Error: Cannot read file {}: {error}\n",
                    reader.input_file_name
                )
            })? == 0
            {
                reader.end_reached = true;
            } else {
                reader.part.push(next[0]);
            }
        }
        &reader.part[..]
    } else {
        let end = reader
            .data
            .len()
            .min(reader.cursor.saturating_add(reader.part_size as usize));
        let split_crlf = end > reader.cursor
            && reader.data[end - 1] == b'\r'
            && reader.data.get(end) == Some(&b'\n');
        &reader.data[reader.cursor..end + usize::from(split_crlf)]
    };
    if total.is_empty() {
        return Ok(None);
    }

    let cut = if reader.file_type == FilteringFileType::Fasta {
        let mut i = total.len() as i64 - 1;
        let mut line_start = [0i64; 4];
        let mut line_end = [0i64; 4];
        let mut readed_lines = 0usize;
        let mut success = false;
        let mut k = 0usize;
        while i >= 0 && readed_lines < 4 {
            let mut start = 0;
            let mut end_line = 0;
            cfastq_reader_get_full_line_from_end(&mut start, &mut end_line, total, &mut i);
            line_start[4 - readed_lines - 1] = start;
            line_end[4 - readed_lines - 1] = end_line;
            readed_lines += 1;
            if readed_lines >= 2 {
                k = 4 - readed_lines;
                if total[line_start[k] as usize] == b'>' {
                    success = true;
                    break;
                }
            }
        }
        if !success {
            return Err("Error: Wrong input file!\n".to_string());
        }
        line_end[k + 1] as usize
    } else {
        let mut i = total.len() as i64 - 1;
        let mut line_start = [0i64; 8];
        let mut line_end = [0i64; 8];
        let mut readed_lines = 0usize;
        let mut success = false;
        let mut k = 0usize;
        while i >= 0 && readed_lines < 8 {
            let mut start = 0;
            let mut end_line = 0;
            cfastq_reader_get_full_line_from_end(&mut start, &mut end_line, total, &mut i);
            line_start[8 - readed_lines - 1] = start;
            line_end[8 - readed_lines - 1] = end_line;
            readed_lines += 1;
            if readed_lines >= 4 {
                k = 8 - readed_lines;
                if total[line_start[k] as usize] == b'@'
                    && total[line_start[k + 2] as usize] == b'+'
                {
                    let plus_name_start = line_start[k + 2] as usize + 1;
                    let plus_name_empty = total
                        .get(plus_name_start)
                        .is_some_and(|c| *c == b'\n' || *c == b'\r');
                    let same_name_len =
                        line_start[k + 1] - line_start[k] == line_start[k + 3] - line_start[k + 2];
                    let same_name_cmp_len = line_start[k + 3] - line_start[k + 2] - 1;
                    let same_name = same_name_len
                        && same_name_cmp_len >= 0
                        && total[line_start[k] as usize + 1
                            ..line_start[k] as usize + 1 + same_name_cmp_len as usize]
                            == total[plus_name_start..plus_name_start + same_name_cmp_len as usize];
                    if plus_name_empty || same_name {
                        success = true;
                        break;
                    }
                }
            }
        }
        if !success {
            return Err("Error: Wrong input file!\n".to_string());
        }
        line_end[k + 3] as usize
    };

    if cut == 0 {
        return Err("Error: Wrong input file!\n".to_string());
    }
    let out = total[..cut].to_vec();
    if reader.input.is_some() {
        let length = reader.part.len() - cut;
        reader.part.copy_within(cut.., 0);
        reader.part.truncate(length);
        reader.part_filled = length as u64;
    } else {
        reader.cursor += cut;
    }
    Ok(Some(out))
}

#[doc = "Original function: CFastqReader::SkipNextEOL (KMC/kmc_tools/fastq_reader.cpp:250)"]
pub fn cfastq_reader_skip_next_eol(part: &[u8], pos: &mut i64, max_pos: i64) -> bool {
    if *pos < 0 || max_pos < 2 || max_pos as u64 > part.len() as u64 {
        return false;
    }
    let mut i = *pos;
    while i < max_pos - 2 {
        let c = part[i as usize];
        let next = part[i as usize + 1];
        if (c == b'\n' || c == b'\r') && !(next == b'\n' || next == b'\r') {
            break;
        }
        i += 1;
    }
    if i >= max_pos - 2 {
        return false;
    }
    *pos = i + 1;
    true
}

#[doc = "Original function: CFastqReader::GetFullLineFromEnd (KMC/kmc_tools/fastq_reader.cpp:265)"]
pub fn cfastq_reader_get_full_line_from_end(
    line_start: &mut i64,
    line_end: &mut i64,
    buff: &[u8],
    pos: &mut i64,
) {
    *pos = (*pos).clamp(-1, buff.len() as i64 - 1);
    while *pos >= 0 && buff[*pos as usize] != b'\n' && buff[*pos as usize] != b'\r' {
        *pos -= 1;
    }
    *line_end = *pos + 1;
    while *pos >= 0 && (buff[*pos as usize] == b'\n' || buff[*pos as usize] == b'\r') {
        *pos -= 1;
    }
    while *pos >= 0 && buff[*pos as usize] != b'\n' && buff[*pos as usize] != b'\r' {
        *pos -= 1;
    }
    *line_start = *pos + 1;
}

#[doc = "Original function: CFastqReader::IsEof (KMC/kmc_tools/fastq_reader.cpp:278)"]
pub fn cfastq_reader_is_eof(reader: &cfastq_reader) -> bool {
    if !reader.opened {
        return true;
    }
    if reader.input.is_some() {
        reader.end_reached && reader.part.is_empty()
    } else {
        reader.cursor >= reader.data.len()
    }
}

#[doc = "Original function: CWFastqReader::CWFastqReader (KMC/kmc_tools/fastq_reader.cpp:292)"]
pub fn cwfastq_reader_cwfastq_reader(params: &cfiltering_params) -> cwfastq_reader {
    cwfastq_reader_with_input_files(params, params.input_srcs.clone())
}

fn cwfastq_reader_with_input_files(
    params: &cfiltering_params,
    input_files: Vec<String>,
) -> cwfastq_reader {
    cwfastq_reader {
        file_name: String::new(),
        part_size: params.fastq_buffer_size as u64,
        input_files,
        file_type: params.input_file_type,
        gzip_buffer_size: params.gzip_buffer_size,
        kmer_len: params.kmer_len as i32,
        parts: Vec::new(),
        errors: Vec::new(),
        completed: false,
    }
}

#[doc = "Original function: CWFastqReader::~CWFastqReader (KMC/kmc_tools/fastq_reader.cpp:308)"]
pub fn cwfastq_reader_destructor_cwfastq_reader(_reader: cwfastq_reader) {}

#[doc = "Original function: CWFastqReader::operator() (KMC/kmc_tools/fastq_reader.cpp:313)"]
pub fn cwfastq_reader_operator(reader: &mut cwfastq_reader) -> Result<(), String> {
    let mut parts = std::mem::take(&mut reader.parts);
    let mut files = cinput_files_queue_cinput_files_queue(&reader.input_files);
    let result = cwfastq_reader_consume_parts(
        reader,
        || cinput_files_queue_pop(&mut files),
        |part| {
            parts.push(part);
            Ok(())
        },
    );
    reader.parts = parts;
    result
}

fn cwfastq_reader_consume_parts(
    reader: &mut cwfastq_reader,
    mut next_file: impl FnMut() -> Option<String>,
    mut consume: impl FnMut(Vec<u8>) -> Result<(), String>,
) -> Result<(), String> {
    while let Some(file_name) = next_file() {
        reader.file_name = file_name.clone();
        let mut fqr =
            cfastq_reader_cfastq_reader(reader.file_type, reader.gzip_buffer_size, reader.kmer_len);
        cfastq_reader_set_names(&mut fqr, file_name.clone());
        cfastq_reader_set_part_size(&mut fqr, reader.part_size);
        if cfastq_reader_open_files(&mut fqr) {
            while let Some(part) = cfastq_reader_get_part(&mut fqr)? {
                consume(part)?;
            }
        } else {
            reader
                .errors
                .push(format!("Error: Cannot open file {file_name}\n"));
        }
        cfastq_reader_destructor_cfastq_reader(&mut fqr);
    }
    reader.completed = true;
    Ok(())
}

#[doc = "Original function: CThreadWatchImpl::LIToSecs (KMC/kmc_tools/thread_watch.cpp:39)"]
pub fn cthread_watch_impl_lito_secs(value: i64, frequency: i64) -> f64 {
    value as f64 / frequency as f64
}

#[doc = "Original function: CThreadWatchImpl::CThreadWatchImpl (KMC/kmc_tools/thread_watch.cpp:45)"]
pub fn cthread_watch_impl_cthread_watch_impl() -> cthread_watch_impl {
    cthread_watch_impl::default()
}

#[doc = "Original function: CThreadWatchImpl::StartTimer (KMC/kmc_tools/thread_watch.cpp:56)"]
pub fn cthread_watch_impl_start_timer(watch: &mut cthread_watch_impl) {
    watch.start = Some(Instant::now());
    watch.stop = None;
}

#[doc = "Original function: CThreadWatchImpl::StopTimer (KMC/kmc_tools/thread_watch.cpp:68)"]
pub fn cthread_watch_impl_stop_timer(watch: &mut cthread_watch_impl) {
    watch.stop = Some(Instant::now());
}

#[doc = "Original function: CThreadWatchImpl::GetElapsedTime (KMC/kmc_tools/thread_watch.cpp:80)"]
pub fn cthread_watch_impl_get_elapsed_time(watch: &cthread_watch_impl) -> f64 {
    match (watch.start, watch.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CThreadWatch::CThreadWatch (KMC/kmc_tools/thread_watch.cpp:95)"]
pub fn cthread_watch_cthread_watch() -> cthread_watch {
    cthread_watch {
        pimpl: cthread_watch_impl_cthread_watch_impl(),
    }
}

#[doc = "Original function: CThreadWatch::StartTimer (KMC/kmc_tools/thread_watch.cpp:99)"]
pub fn cthread_watch_start_timer(watch: &mut cthread_watch) {
    cthread_watch_impl_start_timer(&mut watch.pimpl);
}

#[doc = "Original function: CThreadWatch::StopTimer (KMC/kmc_tools/thread_watch.cpp:103)"]
pub fn cthread_watch_stop_timer(watch: &mut cthread_watch) {
    cthread_watch_impl_stop_timer(&mut watch.pimpl);
}

#[doc = "Original function: CThreadWatch::GetElapsedTime (KMC/kmc_tools/thread_watch.cpp:107)"]
pub fn cthread_watch_get_elapsed_time(watch: &cthread_watch) -> f64 {
    cthread_watch_impl_get_elapsed_time(&watch.pimpl)
}

#[doc = "Original function: CThreadWatch::~CThreadWatch (KMC/kmc_tools/thread_watch.cpp:111)"]
pub fn cthread_watch_destructor_cthread_watch(_watch: cthread_watch) {}

#[doc = "Original function: CThreadWatch::CThreadWatch (KMC/kmc_tools/thread_watch.cpp:128)"]
pub fn cthread_watch_cthread_watch_3b02c36e() -> cthread_watch_0bf0ab04 {
    cthread_watch_0bf0ab04::default()
}

#[doc = "Original function: CThreadWatch::StartTimer (KMC/kmc_tools/thread_watch.cpp:133)"]
pub fn cthread_watch_start_timer_bb5ee708(watch: &mut cthread_watch_0bf0ab04) {
    watch.start = Some(Instant::now());
    watch.stop = None;
}

#[doc = "Original function: CThreadWatch::StopTimer (KMC/kmc_tools/thread_watch.cpp:142)"]
pub fn cthread_watch_stop_timer_6ac8156b(watch: &mut cthread_watch_0bf0ab04) {
    watch.stop = Some(Instant::now());
}

#[doc = "Original function: CThreadWatch::GetElapsedTime (KMC/kmc_tools/thread_watch.cpp:151)"]
pub fn cthread_watch_get_elapsed_time_b3a9d551(watch: &cthread_watch_0bf0ab04) -> f64 {
    match (watch.start, watch.stop) {
        (Some(start), Some(stop)) => stop.duration_since(start).as_secs_f64(),
        _ => 0.0,
    }
}

#[doc = "Original function: CFastqWriter::CFastqWriter (KMC/kmc_tools/fastq_writer.cpp:19)"]
pub fn cfastq_writer_cfastq_writer(
    output_src: String,
    filtered_parts: Vec<Vec<u8>>,
) -> cfastq_writer {
    cfastq_writer {
        output_src,
        filtered_parts,
    }
}

#[doc = "Original function: CFastqWriter::Process (KMC/kmc_tools/fastq_writer.cpp:29)"]
pub fn cfastq_writer_process(writer: &mut cfastq_writer) -> Result<(), String> {
    let mut out = std::fs::File::create(&writer.output_src)
        .map_err(|_| format!("cannot open file :{}", writer.output_src))?;
    cfastq_writer_write_parts(&mut out, &writer.filtered_parts, &writer.output_src)?;
    writer.filtered_parts.clear();
    Ok(())
}

fn cfastq_writer_write_parts(
    out: &mut impl Write,
    parts: impl IntoIterator<Item = impl AsRef<[u8]>>,
    path: &str,
) -> Result<(), String> {
    for part in parts {
        out.write_all(part.as_ref())
            .map_err(|_| format!("Error while writing to {path}\n"))?;
    }
    Ok(())
}

#[doc = "Original function: CWFastqWriter::CWFastqWriter (KMC/kmc_tools/fastq_writer.cpp:54)"]
pub fn cwfastq_writer_cwfastq_writer(writer: cfastq_writer) -> cwfastq_writer {
    cwfastq_writer { writer }
}

#[doc = "Original function: CWFastqWriter::operator() (KMC/kmc_tools/fastq_writer.cpp:63)"]
pub fn cwfastq_writer_operator(writer: &mut cwfastq_writer) -> Result<(), String> {
    cfastq_writer_process(&mut writer.writer)
}

#[doc = "Original function: CKmerFileHeader::CKmerFileHeader (KMC/kmc_tools/kmer_file_header.cpp:20)"]
pub fn ckmer_file_header_ckmer_file_header(file_name: &str) -> Result<ckmer_file_header, String> {
    let mut fname = file_name.to_string();
    if ckmer_file_header_is_kff_file(&mut fname) {
        let mut header = ckmer_file_header {
            kmer_file_type: KmerFileType::Kff1,
            ..ckmer_file_header::default()
        };
        ckmer_file_header_read_from_kff_file(&mut header, &fname)?;
        return Ok(header);
    }

    let pre_name = format!("{file_name}.kmc_pre");
    let mut file =
        File::open(&pre_name).map_err(|_| format!("Error: Cannot open file {pre_name}\n"))?;
    let mut marker = [0; 4];
    file.read_exact(&mut marker)
        .map_err(|_| format!("Error while reading start marker in {pre_name}\n"))?;
    if marker != *b"KMCP" {
        return Err(format!("Error: wrong start marker in {pre_name}\n"));
    }
    let marker_start = file
        .seek(SeekFrom::End(-4))
        .map_err(|_| format!("Error while reading end marker in {pre_name}\n"))?;
    file.read_exact(&mut marker)
        .map_err(|_| format!("Error while reading end marker in {pre_name}\n"))?;
    if marker != *b"KMCP" {
        return Err(format!("Error: wrong end marker in {pre_name}\n"));
    }
    let file_size = marker_start + 4;
    let end_error = || format!("Error while reading end marker in {pre_name}\n");
    file.seek(SeekFrom::End(-12)).map_err(|_| end_error())?;
    let mut word = [0; 4];
    file.read_exact(&mut word).map_err(|_| end_error())?;
    let db_version = u32::from_le_bytes(word);
    file.read_exact(&mut word).map_err(|_| end_error())?;
    let header_offset = u32::from_le_bytes(word);
    let kmer_file_type = if db_version == 0x200 {
        KmerFileType::Kmc2
    } else {
        KmerFileType::Kmc1
    };
    let start_error = || format!("Error while reading start marker in {pre_name}\n");
    let header_start = file_size
        .checked_sub(u64::from(header_offset) + 8)
        .ok_or_else(start_error)?;
    // KMC2 has only a low 32-bit cutoff. Compact KMC1 headers omit the
    // three padding bytes between the strand flag and the high cutoff word.
    let fields = match (kmer_file_type, header_offset) {
        (KmerFileType::Kmc2, 41..) => 37,
        (KmerFileType::Kmc1, 41) => 37,
        (KmerFileType::Kmc1, 44..) => 40,
        (KmerFileType::Kmc1, 37..) => 33,
        _ => return Err(start_error()),
    };
    let mut header_bytes = [0; 40];
    file.seek(SeekFrom::Start(header_start))
        .map_err(|_| start_error())?;
    file.read_exact(&mut header_bytes[..fields])
        .map_err(|_| start_error())?;
    let data = &header_bytes[..fields];
    let mut p = 0;
    let read_u32 = |p: &mut usize| -> Result<u32, String> {
        let end = *p + 4;
        let bytes = data
            .get(*p..end)
            .ok_or_else(|| format!("Error while reading start marker in {pre_name}\n"))?;
        *p = end;
        Ok(u32::from_le_bytes(bytes.try_into().unwrap()))
    };
    let read_u64 = |p: &mut usize| -> Result<u64, String> {
        let end = *p + 8;
        let bytes = data
            .get(*p..end)
            .ok_or_else(|| format!("Error while reading start marker in {pre_name}\n"))?;
        *p = end;
        Ok(u64::from_le_bytes(bytes.try_into().unwrap()))
    };
    let read_u8 = |p: &mut usize| -> Result<u8, String> {
        let byte = *data
            .get(*p)
            .ok_or_else(|| format!("Error while reading start marker in {pre_name}\n"))?;
        *p += 1;
        Ok(byte)
    };

    let kmer_len = read_u32(&mut p)?;
    let mode = read_u32(&mut p)?;
    let counter_size = read_u32(&mut p)?;
    let lut_prefix_len = read_u32(&mut p)?;
    let signature_len = if kmer_file_type == KmerFileType::Kmc2 {
        read_u32(&mut p)?
    } else {
        0
    };
    let min_count = read_u32(&mut p)?;
    let max_count_lo = read_u32(&mut p)?;
    let total_kmers = read_u64(&mut p)?;
    let both_s_tmp = read_u8(&mut p)?;
    let both_strands = !(both_s_tmp == 1);
    let max_count_hi = if kmer_file_type == KmerFileType::Kmc1 && fields >= 37 {
        p = fields - 4;
        read_u32(&mut p)?
    } else {
        0
    };
    let max_count = ((max_count_hi as u64) << 32) + max_count_lo as u64;

    let mut no_of_bins = 0;
    if kmer_file_type == KmerFileType::Kmc2 {
        let invalid_layout = || format!("Error: invalid KMC2 prefix layout in {pre_name}");
        let suffix_len = kmer_len
            .checked_sub(lut_prefix_len)
            .ok_or_else(invalid_layout)?;
        if !(1..=256).contains(&kmer_len)
            || counter_size > 4
            || suffix_len % 4 != 0
            || lut_prefix_len > 15
            || signature_len > kmer_len
            || signature_len > 15
        {
            return Err(invalid_layout());
        }
        let single_lut_size = (1u64 << (lut_prefix_len * 2)) * 8;
        let map_size = ((1u64 << (signature_len * 2)) + 1) * 4;
        let lut_bytes = header_start
            .checked_sub(12 + map_size)
            .ok_or_else(invalid_layout)?;
        if lut_bytes % single_lut_size != 0 {
            return Err(invalid_layout());
        }
        no_of_bins = u32::try_from(lut_bytes / single_lut_size).map_err(|_| invalid_layout())?;
        if no_of_bins == 0 {
            return Err(invalid_layout());
        }
    }

    Ok(ckmer_file_header {
        kmer_len,
        mode,
        counter_size,
        lut_prefix_len,
        signature_len,
        min_count,
        max_count,
        total_kmers,
        both_strands,
        db_version,
        header_offset,
        no_of_bins,
        kmer_file_type,
        encoding: 0b0001_1011,
        kff_file_struct: ckfffile_struct::default(),
    })
}

#[doc = "Original function: CKmerFileHeader::is_kff_file (KMC/kmc_tools/kmer_file_header.cpp:104)"]
pub fn ckmer_file_header_is_kff_file(fname: &mut String) -> bool {
    let path = if std::path::Path::new(fname).exists() {
        fname.clone()
    } else {
        let with_ext = format!("{fname}.kff");
        if std::path::Path::new(&with_ext).exists() {
            *fname = with_ext.clone();
            with_ext
        } else {
            return false;
        }
    };
    let Ok(mut file) = File::open(&path) else {
        return false;
    };
    let mut marker = [0; 3];
    file.read_exact(&mut marker).is_ok()
        && marker == *b"KFF"
        && file.seek(SeekFrom::End(-3)).is_ok_and(|pos| pos >= 3)
        && file.read_exact(&mut marker).is_ok()
        && marker == *b"KFF"
}

#[doc = "Original function: CKmerFileHeader::read_from_kff_file (KMC/kmc_tools/kmer_file_header.cpp:128)"]
pub fn ckmer_file_header_read_from_kff_file(
    header: &mut ckmer_file_header,
    fname: &str,
) -> Result<(), String> {
    let kff_reader = ckffinfo_reader_ckffinfo_reader(fname)?;
    header.kff_file_struct = kff_reader.kff_file_struct;
    header.counter_size = 0;
    if header.kff_file_struct.scopes.is_empty() {
        return Err(
            "Error: no not-empty scope was found in KFF file. Make sure KFF file is fully indexed\n"
                .to_string(),
        );
    }

    let mut k_values = Vec::new();
    for scope in &header.kff_file_struct.scopes {
        k_values.push(scope.kmer_size);
        if !scope.ordered {
            return Err("Error: kmc_tools requires all KFF sections to be ordered\n".to_string());
        }
        if scope
            .data_sections
            .iter()
            .any(|section| section.type_ != KFFDataSectionType::RAW)
        {
            return Err("Error: currently kmc_tools supports only raw KFF sections\n".to_string());
        }
        if scope.max_in_block != 1 || !(1..=256).contains(&scope.kmer_size) || scope.data_size > 4 {
            return Err(
                "Error: kmc_tools requires one k-mer per KFF block, k in 1..=256, and up to four counter bytes\n"
                    .to_string(),
            );
        }
        header.counter_size = header.counter_size.max(scope.data_size as u32);
    }
    k_values.sort_unstable();
    k_values.dedup();

    header.min_count = header
        .kff_file_struct
        .footer
        .get("min_count")
        .copied()
        .unwrap_or(1) as u32;
    header.max_count = header
        .kff_file_struct
        .footer
        .get("max_count")
        .copied()
        .unwrap_or(u32::MAX as u64);
    header.both_strands = header.kff_file_struct.both_strands;
    header.encoding = header.kff_file_struct.encoding;

    if k_values.len() == 1 {
        header.kmer_len = k_values[0] as u32;
        Ok(())
    } else {
        Err(format!(
            "Error: only KFF files with single k value are supported. This file contains following k values: {}\n",
            k_values
                .iter()
                .map(|value| value.to_string())
                .collect::<Vec<_>>()
                .join(" ")
        ))
    }
}

#[doc = "Original function: CKmerFileHeader::GetEncoding (KMC/kmc_tools/kmer_file_header.h:63)"]
pub fn ckmer_file_header_get_encoding(header: &ckmer_file_header) -> u8 {
    match header.kmer_file_type {
        KmerFileType::Kmc1 | KmerFileType::Kmc2 => 0b0001_1011,
        KmerFileType::Kff1 => header.encoding,
    }
}

#[doc = "Original function: CParser::CParser (KMC/kmc_tools/parser.cpp:20)"]
pub fn cparser_cparser(src: &str) -> Result<cparser, String> {
    let content =
        std::fs::read_to_string(src).map_err(|_| format!("Error: cannot open file: {src}\n"))?;
    Ok(cparser {
        lines: content.lines().map(str::to_string).collect(),
        line_pos: 0,
        line_no: 0,
        input: HashMap::new(),
        config: cconfig::default(),
        tokenizer: ctokenizer_ctokenizer(),
        tokens: Vec::new(),
    })
}

#[doc = "Original function: CParser::ParseInputs (KMC/kmc_tools/parser.cpp:40)"]
pub fn cparser_parse_inputs(parser: &mut cparser) -> Result<(), String> {
    let mut line;
    loop {
        line = cparser_next_line(parser).ok_or_else(|| "Error: 'INPUT:' missing\n".to_string())?;
        if line.contains("INPUT:") {
            break;
        }
    }

    line =
        cparser_next_line(parser).ok_or_else(|| "Error: None input was defined\n".to_string())?;
    if line.contains("OUTPUT:") {
        return Err("Error: None input was defined\n".to_string());
    }

    loop {
        cparser_parse_input_line(parser, &line)?;
        line = cparser_next_line(parser).ok_or_else(|| "Error: 'OUTPUT:' missing\n".to_string())?;
        if line.contains("OUTPUT:") {
            break;
        }
    }
    Ok(())
}

#[doc = "Original function: CParser::ParseOutput (KMC/kmc_tools/parser.cpp:73)"]
pub fn cparser_parse_output(parser: &mut cparser) -> Result<Vec<String>, String> {
    let mut warnings = Vec::new();
    let mut line =
        cparser_next_line(parser).ok_or_else(|| "Error: None output was defined\n".to_string())?;
    if line.contains("OUTPUT_PARAMS:") {
        return Err("Error: None output was defined\n".to_string());
    }

    cparser_parse_output_line(parser, &line)?;

    while let Some(next) = cparser_next_line(parser) {
        line = next;
        if line.contains("OUTPUT_PARAMS:") {
            if let Some(warning) = cparser_parse_otuput_params_line(parser)? {
                warnings.push(warning);
            }
            break;
        }
    }
    Ok(warnings)
}

#[doc = "Original function: CParser::parseInputLine (KMC/kmc_tools/parser.cpp:99)"]
pub fn cparser_parse_input_line(parser: &mut cparser, line: &str) -> Result<(), String> {
    let trimmed_start = line.trim_start();
    let Some(eq_pos) = trimmed_start.find('=') else {
        return Err(format!(
            "Error: wrong line format, line: {}\n",
            parser.line_no
        ));
    };
    let name = trimmed_start[..eq_pos].trim();
    if !name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '+' || c == '-')
    {
        return Err(format!(
            "Error: wrong line format, line: {}\n",
            parser.line_no
        ));
    }
    let rest = trimmed_start[eq_pos + 1..].trim();

    if parser.input.contains_key(name) {
        return Err(format!(
            "Error: Name redefinition({name}) line: {}\n",
            parser.line_no
        ));
    }
    if ctokenizer_get_keywords()
        .iter()
        .any(|keyword| keyword == name)
    {
        return Err(format!(
            "Error: `{name}` is not valid name, line: {}\n",
            parser.line_no
        ));
    }

    let mut parts = rest.split_whitespace();
    let file_src = parts.next().ok_or_else(|| {
        format!(
            "Error: file name for {name} was not specified, line: {}\n",
            parser.line_no
        )
    })?;
    let mut desc = cinput_desc {
        file_src: file_src.to_string(),
        ..cinput_desc::default()
    };
    for param in parts {
        if let Some(value) = param.strip_prefix("-ci") {
            desc.cutoff_min = c_atoi_i32!(value) as u32;
        } else if let Some(value) = param.strip_prefix("-cx") {
            desc.cutoff_max = c_atoi_i32!(value) as u64;
        } else {
            return Err(format!(
                "Error: Unknow parameter {param} for variable {name}, line: {}\n",
                parser.line_no
            ));
        }
    }
    parser.config.input_desc.push(desc);
    parser.input.insert(
        name.to_string(),
        (parser.config.input_desc.len() - 1) as u32,
    );
    Ok(())
}

#[doc = "Original function: CParser::parseOutputLine (KMC/kmc_tools/parser.cpp:160)"]
pub fn cparser_parse_output_line(parser: &mut cparser, line: &str) -> Result<(), String> {
    let trimmed_start = line.trim_start();
    let Some(eq_pos) = trimmed_start.rfind('=') else {
        return Err(format!(
            "Error: wrong line format, line: {}\n",
            parser.line_no
        ));
    };
    parser.config.output_desc.file_src = trimmed_start[..eq_pos].trim_end().to_string();
    if parser.config.output_desc.file_src.is_empty() {
        return Err(format!(
            "Error: wrong line format, line: {} (output file name is not specified)\n",
            parser.line_no
        ));
    }
    parser.tokens = ctokenizer_tokenize(&parser.tokenizer, &trimmed_start[eq_pos + 1..])?;
    Ok(())
}

#[doc = "Original function: CParser::parseOtuputParamsLine (KMC/kmc_tools/parser.cpp:193)"]
pub fn cparser_parse_otuput_params_line(parser: &mut cparser) -> Result<Option<String>, String> {
    let Some(line) = cparser_next_line(parser) else {
        return Ok(Some(
            "Warning: OUTPUT_PARAMS exists, but no parameters are defined\n".to_string(),
        ));
    };
    for param in line.split_whitespace() {
        if let Some(value) = param.strip_prefix("-ci") {
            parser.config.output_desc.cutoff_min = c_atoi_i32!(value) as u32;
        } else if let Some(value) = param.strip_prefix("-cx") {
            parser.config.output_desc.cutoff_max = c_atoi_i32!(value) as u64;
        } else if let Some(value) = param.strip_prefix("-cs") {
            parser.config.output_desc.counter_max = c_atoi_i32!(value) as u32;
        } else if let Some(value) = param.strip_prefix("-o") {
            if value.starts_with("kff") {
                parser.config.output_desc.output_type = OutputType::Kff1;
            } else if value.starts_with("kmc") {
                parser.config.output_desc.output_type = OutputType::Kmc1;
            } else {
                return Err(format!("Error: Unknown output type: {value}\n"));
            }
        } else {
            return Err(format!(
                "Error: Unknow parameter {param} for variable {param}, line: {}\n",
                parser.line_no
            ));
        }
    }
    Ok(None)
}

#[doc = "Original function: CParser::nextLine (KMC/kmc_tools/parser.cpp:242)"]
pub fn cparser_next_line(parser: &mut cparser) -> Option<String> {
    while parser.line_pos < parser.lines.len() {
        let line = parser.lines[parser.line_pos].clone();
        parser.line_pos += 1;
        parser.line_no += 1;
        if !line.trim().is_empty() {
            return Some(line);
        }
    }
    None
}

#[doc = "Original function: CTokenizer::CTokenizer (KMC/kmc_tools/tokenizer.cpp:17)"]
pub fn ctokenizer_ctokenizer() -> ctokenizer {
    ctokenizer {
        token_patterns: vec![
            ("(".to_string(), TokenType::ParenthesisOpen),
            (")".to_string(), TokenType::ParenthesisClose),
            ("-".to_string(), TokenType::StrictMinusOper),
            ("~".to_string(), TokenType::CounterMinusOper),
            ("+".to_string(), TokenType::PlusOper),
            ("*".to_string(), TokenType::MulOper),
            ("min".to_string(), TokenType::MinModifier),
            ("max".to_string(), TokenType::MaxModifier),
            ("diff".to_string(), TokenType::DiffModifier),
            ("sum".to_string(), TokenType::SumModifier),
            ("left".to_string(), TokenType::LeftModifier),
            ("right".to_string(), TokenType::RightModifier),
            ("\\w*".to_string(), TokenType::Variable),
        ],
    }
}

#[doc = "Original function: CTokenizer::GetKeywords (KMC/kmc_tools/tokenizer.cpp:44)"]
pub fn ctokenizer_get_keywords() -> Vec<String> {
    vec![
        "diff".to_string(),
        "left".to_string(),
        "max".to_string(),
        "min".to_string(),
        "right".to_string(),
        "sum".to_string(),
    ]
}

#[doc = "Original function: CTokenizer::Tokenize (KMC/kmc_tools/tokenizer.cpp:50)"]
pub fn ctokenizer_tokenize(tokenizer: &ctokenizer, expression: &str) -> Result<Vec<Token>, String> {
    let mut expression = expression.to_string();
    let mut tokens = Vec::new();
    ctokenizer_left_trim_string(&mut expression, 0);
    while !expression.is_empty() {
        let mut valid_token = false;
        for (pattern, token_type) in &tokenizer.token_patterns {
            let token_len = if pattern == "\\w*" {
                expression
                    .bytes()
                    .take_while(|c| c.is_ascii_alphanumeric() || *c == b'_')
                    .count()
            } else if expression.starts_with(pattern) {
                pattern.len()
            } else {
                0
            };
            if token_len != 0 {
                tokens.push((expression[..token_len].to_string(), *token_type));
                ctokenizer_left_trim_string(&mut expression, token_len);
                valid_token = true;
                break;
            }
        }
        if !valid_token {
            return Err(format!("Error: wrong output format near : {expression}\n"));
        }
    }
    Ok(tokens)
}

#[doc = "Original function: CTokenizer::leftTrimString (KMC/kmc_tools/tokenizer.cpp:83)"]
pub fn ctokenizer_left_trim_string(str_: &mut String, start_pos: usize) {
    if !str_.is_char_boundary(start_pos) {
        return;
    }
    let next_pos = str_[start_pos..]
        .find(|c: char| !" \t\r\n\u{000b}\u{000c}".contains(c))
        .map(|pos| pos + start_pos)
        .unwrap_or(str_.len());
    str_.drain(..next_pos);
}

#[doc = "Original function: COutputParser::COutputParser (KMC/kmc_tools/output_parser.h:49)"]
pub fn coutput_parser_coutput_parser(
    tokens: Vec<Token>,
    input: HashMap<String, u32>,
) -> coutput_parser {
    let curr_token = tokens
        .first()
        .cloned()
        .unwrap_or_else(|| ("".to_string(), TokenType::Terminator));
    coutput_parser {
        tokens,
        input,
        curr_token,
        pos: 0,
    }
}

#[doc = "Original function: COutputParser::Parse (KMC/kmc_tools/output_parser.h:64)"]
pub fn coutput_parser_parse(parser: &mut coutput_parser) -> Result<cexpression_node, String> {
    // Complex expressions create recursive execution plans. Bound nesting
    // and chain length before constructing a tree that cannot be traversed safely.
    if parser
        .tokens
        .iter()
        .filter(|(_, kind)| matches!(kind, TokenType::Variable | TokenType::ParenthesisOpen))
        .count()
        > 128
    {
        return Err("Error: complex expression exceeds 128 operands and groups".into());
    }
    let res = coutput_parser_expr(parser)?;
    if parser.curr_token.1 != TokenType::Terminator {
        return Err(format!("Error: wrong symbol :{}", parser.curr_token.0));
    }
    Ok(res)
}

#[doc = "Original function: COutputParser::nextToken (KMC/kmc_tools/output_parser.h:84)"]
pub fn coutput_parser_next_token(parser: &mut coutput_parser) {
    parser.pos += 1;
    if parser.pos >= parser.tokens.len() {
        parser.curr_token = ("".to_string(), TokenType::Terminator);
    } else {
        parser.curr_token = parser.tokens[parser.pos].clone();
    }
}

#[doc = "Original function: COutputParser::argument (KMC/kmc_tools/output_parser.h:94)"]
pub fn coutput_parser_argument(parser: &mut coutput_parser) -> Result<cexpression_node, String> {
    if parser.curr_token.1 == TokenType::Variable {
        let variable = parser.curr_token.0.clone();
        let Some(desc_pos) = parser.input.get(&variable).copied() else {
            return Err(format!("Error: variable {variable} was not defined"));
        };
        let res = cinput_node_cinput_node(desc_pos).base;
        coutput_parser_next_token(parser);
        return Ok(res);
    }
    if parser.curr_token.1 == TokenType::ParenthesisOpen {
        coutput_parser_next_token(parser);
        let res = coutput_parser_expr(parser)?;
        if parser.curr_token.1 != TokenType::ParenthesisClose {
            return Err(format!(
                "Error: close  parenthesis expected, but {} found",
                parser.curr_token.0
            ));
        }
        coutput_parser_next_token(parser);
        return Ok(res);
    }
    Err(format!("Error: wrong symbol :{}", parser.curr_token.0))
}

#[doc = "Original function: COutputParser::term_op (KMC/kmc_tools/output_parser.h:125)"]
pub fn coutput_parser_term_op(
    parser: &mut coutput_parser,
    left: cexpression_node,
) -> Result<cexpression_node, String> {
    if parser.curr_token.1 == TokenType::MulOper {
        let mut node = cintersection_node_cintersection_node().base.base;
        cexpression_node_add_left_child(&mut node, left);
        coutput_parser_next_token(parser);
        coutput_parser_modifier(parser, &mut node);
        let right = coutput_parser_argument(parser)?;
        cexpression_node_add_right_child(&mut node, right);
        return coutput_parser_term_op(parser, node);
    }
    Ok(left)
}

#[doc = "Original function: COutputParser::term (KMC/kmc_tools/output_parser.h:139)"]
pub fn coutput_parser_term(parser: &mut coutput_parser) -> Result<cexpression_node, String> {
    let left = coutput_parser_argument(parser)?;
    coutput_parser_term_op(parser, left)
}

#[doc = "Original function: COutputParser::modifier (KMC/kmc_tools/output_parser.h:146)"]
pub fn coutput_parser_modifier(parser: &mut coutput_parser, exp: &mut cexpression_node) {
    let counter_op_type = match parser.curr_token.1 {
        TokenType::DiffModifier => Some(CounterOpType::Diff),
        TokenType::LeftModifier => Some(CounterOpType::FromDb1),
        TokenType::MaxModifier => Some(CounterOpType::Max),
        TokenType::MinModifier => Some(CounterOpType::Min),
        TokenType::RightModifier => Some(CounterOpType::FromDb2),
        TokenType::SumModifier => Some(CounterOpType::Sum),
        _ => None,
    };
    if let Some(counter_op_type) = counter_op_type {
        exp.counter_op_type = counter_op_type;
        coutput_parser_next_token(parser);
    }
}

#[doc = "Original function: COutputParser::sum_op (KMC/kmc_tools/output_parser.h:180)"]
pub fn coutput_parser_sum_op(
    parser: &mut coutput_parser,
    left: cexpression_node,
) -> Result<cexpression_node, String> {
    if matches!(
        parser.curr_token.1,
        TokenType::PlusOper | TokenType::StrictMinusOper | TokenType::CounterMinusOper
    ) {
        let token_type = parser.curr_token.1;
        let mut node = match token_type {
            TokenType::PlusOper => cunion_node_cunion_node().base.base,
            TokenType::StrictMinusOper => {
                ckmers_subtraction_node_ckmers_subtraction_node().base.base
            }
            TokenType::CounterMinusOper => {
                ccounters_subtraction_node_ccounters_subtraction_node()
                    .base
                    .base
            }
            _ => cexpression_node::default(),
        };
        cexpression_node_add_left_child(&mut node, left);
        let modifier_allowed = token_type != TokenType::StrictMinusOper;
        coutput_parser_next_token(parser);
        if modifier_allowed {
            coutput_parser_modifier(parser, &mut node);
        }
        let right = coutput_parser_term(parser)?;
        cexpression_node_add_right_child(&mut node, right);
        return coutput_parser_sum_op(parser, node);
    }
    Ok(left)
}

#[doc = "Original function: COutputParser::expr (KMC/kmc_tools/output_parser.h:204)"]
pub fn coutput_parser_expr(parser: &mut coutput_parser) -> Result<cexpression_node, String> {
    let left = coutput_parser_term(parser)?;
    coutput_parser_sum_op(parser, left)
}

#[doc = "Original function: CParametersParser::replace_zero (KMC/kmc_tools/parameters_parser.cpp:16)"]
pub fn cparameters_parser_replace_zero(
    val: u32,
    param_name: &str,
    value_to_set_if_zero: u32,
) -> (u32, String) {
    if val == 0 {
        (
            value_to_set_if_zero,
            format!(
                "Warning: min value for {param_name} is {value_to_set_if_zero}. Your value will be converted to {value_to_set_if_zero}\n"
            ),
        )
    } else {
        (val, String::new())
    }
}

#[doc = "Original function: CParametersParser::parse_int_or_float (KMC/kmc_tools/parameters_parser.cpp:27)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_parse_int_or_float(
    parser: &mut cparameters_parser,
    force_float: &mut bool,
    force_int: &mut bool,
    float_value: &mut f32,
    int_val: &mut u32,
    param_name: &str,
) -> Result<(), String> {
    const OPTIONS: crate::kmc_cli::CompactOptions = &[
        ("-ci", crate::kmc_cli::CompactOption::Text),
        ("-cx", crate::kmc_cli::CompactOption::Text),
    ];
    let Some((_, crate::kmc_cli::CompactValue::Text(value))) =
        cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS)
    else {
        return Err(format!(
            "Error: wrong value for fastq input parameter: {param_name}\n"
        ));
    };
    let value = value.as_str();
    if value.contains('.') {
        *float_value = c_atof_f32!(value);
        parser.pos += 1;
        if *float_value > 1.0 || *float_value < 0.0 {
            return Err(format!(
                "Error: wrong value for fastq input parameter: {param_name}\n"
            ));
        }
        if *force_int {
            return Err(
                "Error: both -ci, -cx must be specified as real number [0;1] or as integer \n"
                    .to_string(),
            );
        }
        *force_float = true;
        parser.config.filtering_params.use_float_value = true;
    } else {
        *int_val = c_atoi_i32!(value) as u32;
        parser.pos += 1;
        if *force_float {
            return Err(
                "Error: both -ci, -cx must be specified as real number [0;1] or as integer \n"
                    .to_string(),
            );
        }
        *force_int = true;
        parser.config.filtering_params.use_float_value = false;
    }
    Ok(())
}

// Database and file operands carry their own compact option groups.
#[cfg(feature = "cli")]
fn cparameters_parser_compact_option(
    argv: &[String],
    position: usize,
    options: crate::kmc_cli::CompactOptions,
) -> Option<(&'static str, crate::kmc_cli::CompactValue)> {
    let token = argv.get(position)?;
    let arguments = [String::new(), token.clone()];
    let matches = crate::kmc_cli::parse_compact_args("kmc_tools", &arguments, options, &[]).ok()?;
    crate::kmc_cli::ordered_compact_options(&matches, options)
        .into_iter()
        .next()
        .map(|(spelling, value)| (spelling, value.clone()))
}

#[doc = "Original function: CParametersParser::parse_global_params (KMC/kmc_tools/parameters_parser.cpp:58)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_parse_global_params(
    parser: &mut cparameters_parser,
) -> Result<(), String> {
    parser.config.avaiable_threads = std::thread::available_parallelism()
        .map(|n| n.get() as u32)
        .unwrap_or(1);

    while parser.pos < parser.argc
        && parser
            .argv
            .get(parser.pos)
            .map(|arg| arg.starts_with('-'))
            .unwrap_or(false)
    {
        use crate::kmc_cli::{CompactOption, CompactValue};
        const OPTIONS: crate::kmc_cli::CompactOptions = &[
            ("-t", CompactOption::Int),
            ("-v", CompactOption::PrefixSwitch),
            ("-hp", CompactOption::PrefixSwitch),
        ];
        let arg = &parser.argv[parser.pos];
        match cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS) {
            Some(("-t", CompactValue::Int(threads))) if arg.len() > 2 => {
                parser.config.avaiable_threads = threads as u32;
            }
            Some(("-t", _)) => return Err("Error: -t require value\n".to_string()),
            Some(("-v", _)) => parser.config.verbose = true,
            Some(("-hp", _)) => parser.config.percent_progress.hide_progress = true,
            _ => return Err(format!("Error: unknown global option {arg}\n")),
        }
        parser.pos += 1;
    }
    Ok(())
}

#[doc = "Original function: CParametersParser::read_input_fastq_desc (KMC/kmc_tools/parameters_parser.cpp:94)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_input_fastq_desc(
    parser: &mut cparameters_parser,
) -> Result<(), String> {
    if parser.pos >= parser.argc {
        return Err("Error: Input fastq files(s) missed\n".to_string());
    }
    let arg = &parser.argv[parser.pos];
    if arg.starts_with('-') {
        return Err(format!(
            "Error: Input fastq file(s) required, but {arg} found\n"
        ));
    }
    let input_file_name = parser.argv[parser.pos].clone();
    parser.pos += 1;
    if !input_file_name.starts_with('@') {
        parser
            .config
            .filtering_params
            .input_srcs
            .push(input_file_name);
    } else {
        let list_path = &input_file_name[1..];
        let content = std::fs::read_to_string(list_path)
            .map_err(|_| format!("Error: No {list_path} file\n"))?;
        for line in content.lines() {
            if !line.is_empty() {
                parser
                    .config
                    .filtering_params
                    .input_srcs
                    .push(line.to_string());
            }
        }
    }

    let mut force_float = false;
    let mut force_int = false;
    use crate::kmc_cli::{CompactOption, CompactValue};
    const OPTIONS: crate::kmc_cli::CompactOptions = &[
        ("-ci", CompactOption::Text),
        ("-cx", CompactOption::Text),
        ("-f", CompactOption::Text),
    ];
    for _ in 0..3 {
        if parser.pos >= parser.argc || !parser.argv[parser.pos].starts_with('-') {
            break;
        }
        let option = cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS);
        if matches!(&option, Some(("-ci", _))) {
            let mut f_min = parser.config.filtering_params.f_min_kmers;
            let mut n_min = parser.config.filtering_params.n_min_kmers;
            cparameters_parser_parse_int_or_float(
                parser,
                &mut force_float,
                &mut force_int,
                &mut f_min,
                &mut n_min,
                "-ci",
            )?;
            parser.config.filtering_params.f_min_kmers = f_min;
            parser.config.filtering_params.n_min_kmers = n_min;
        } else if matches!(&option, Some(("-cx", _))) {
            let mut f_max = parser.config.filtering_params.f_max_kmers;
            let mut n_max = parser.config.filtering_params.n_max_kmers;
            cparameters_parser_parse_int_or_float(
                parser,
                &mut force_float,
                &mut force_int,
                &mut f_max,
                &mut n_max,
                "-cx",
            )?;
            parser.config.filtering_params.f_max_kmers = f_max;
            parser.config.filtering_params.n_max_kmers = n_max;
        } else if let Some(("-f", CompactValue::Text(format))) = option {
            let file_type = match format.as_bytes().first() {
                Some(b'a') => FilteringFileType::Fasta,
                Some(b'q') => FilteringFileType::Fastq,
                _ => {
                    return Err(format!(
                        "Error: unknow parameter {}\n",
                        parser.argv[parser.pos]
                    ))
                }
            };
            parser.config.filtering_params.input_file_type = file_type;
            parser.pos += 1;
        } else {
            break;
        }
    }
    parser.config.filtering_params.output_file_type =
        parser.config.filtering_params.input_file_type;
    Ok(())
}

#[doc = "Original function: CParametersParser::read_output_fastq_desc (KMC/kmc_tools/parameters_parser.cpp:162)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_output_fastq_desc(
    parser: &mut cparameters_parser,
) -> Result<(), String> {
    if parser.pos >= parser.argc {
        return Err("Error: Output fastq source missed\n".to_string());
    }
    let arg = &parser.argv[parser.pos];
    if arg.starts_with('-') {
        return Err(format!(
            "Error: Output fastq source required, but {arg}found\n"
        ));
    }
    parser.config.filtering_params.output_src = parser.argv[parser.pos].clone();
    parser.pos += 1;

    while parser.pos < parser.argc && parser.argv[parser.pos].starts_with('-') {
        let arg = &parser.argv[parser.pos];
        use crate::kmc_cli::{CompactOption, CompactValue};
        const OPTIONS: crate::kmc_cli::CompactOptions = &[("-f", CompactOption::Text)];
        if let Some(("-f", CompactValue::Text(format))) =
            cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS)
        {
            parser.config.filtering_params.output_file_type = match format.as_bytes().first() {
                Some(b'q') => FilteringFileType::Fastq,
                Some(b'a') => FilteringFileType::Fasta,
                _ => return Err(format!("Error: unknown parameter {arg}\n")),
            };
            if parser.config.filtering_params.input_file_type == FilteringFileType::Fasta
                && parser.config.filtering_params.output_file_type == FilteringFileType::Fastq
            {
                return Err(
                    "Error: cannot set -fq for output when -fa is set for input\n".to_string(),
                );
            }
        } else {
            return Err(format!("Error: Unknown parameter: {arg}\n"));
        }
        parser.pos += 1;
    }
    Ok(())
}

#[doc = "Original function: CParametersParser::read_filter_params (KMC/kmc_tools/parameters_parser.cpp:208)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_filter_params(parser: &mut cparameters_parser) -> Vec<String> {
    let mut warnings = Vec::new();
    while parser.pos < parser.argc && parser.argv[parser.pos].starts_with('-') {
        let arg = &parser.argv[parser.pos];
        use crate::kmc_cli::CompactOption;
        const OPTIONS: crate::kmc_cli::CompactOptions = &[
            ("-t", CompactOption::PrefixSwitch),
            ("-hm", CompactOption::PrefixSwitch),
        ];
        match cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS) {
            Some(("-t", _)) => parser.config.filtering_params.filter_mode = FilterMode::Trim,
            Some(("-hm", _)) => parser.config.filtering_params.filter_mode = FilterMode::HardMask,
            _ => warnings.push(format!(
                "Warning: Unknow parameter for filter operation: {arg}\n"
            )),
        }
        parser.pos += 1;
    }
    warnings
}

#[doc = "Original function: CParametersParser::read_check_params (KMC/kmc_tools/parameters_parser.cpp:228)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_check_params(parser: &mut cparameters_parser) -> Result<(), String> {
    if parser.pos >= parser.argc {
        return Err("Error: check operation require k-mer to check\n".to_string());
    }
    parser.config.check_params.kmer = parser.argv[parser.pos].clone();
    parser.pos += 1;
    Ok(())
}

#[doc = "Original function: CParametersParser::read_input_desc (KMC/kmc_tools/parameters_parser.cpp:238)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_input_desc(
    parser: &mut cparameters_parser,
) -> Result<Vec<String>, String> {
    if parser.pos >= parser.argc {
        return Err("Error: Input database source missed\n".to_string());
    }
    let arg = &parser.argv[parser.pos];
    if arg.starts_with('-') {
        return Err(format!(
            "Error: Input database source required, but {arg}found\n"
        ));
    }
    parser.config.input_desc.push(cinput_desc {
        file_src: parser.argv[parser.pos].clone(),
        ..cinput_desc::default()
    });
    parser.pos += 1;

    let mut warnings = Vec::new();
    for _ in 0..2 {
        if parser.pos >= parser.argc || !parser.argv[parser.pos].starts_with('-') {
            break;
        }
        use crate::kmc_cli::{CompactOption, CompactValue};
        const OPTIONS: crate::kmc_cli::CompactOptions =
            &[("-ci", CompactOption::Int), ("-cx", CompactOption::Long)];
        let (option, parsed) =
            match cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS) {
                Some(("-ci", CompactValue::Int(value))) => ("-ci", value),
                Some(("-cx", CompactValue::Long(value)))
                    if parser.config.mode == CConfigMode::Filter && value > i64::from(u32::MAX) =>
                {
                    parser.config.input_desc.last_mut().unwrap().cutoff_max = value as u64;
                    parser.pos += 1;
                    continue;
                }
                Some(("-cx", CompactValue::Long(value))) => ("-cx", value as i32),
                _ => {
                    return Err(format!(
                        "Error: Unknow parameter: {}",
                        parser.argv[parser.pos]
                    ))
                }
            };
        let (value, warning) = cparameters_parser_replace_zero(parsed as u32, option, 1);
        let desc = parser.config.input_desc.last_mut().unwrap();
        if option == "-ci" {
            desc.cutoff_min = value;
        } else {
            desc.cutoff_max = u64::from(value);
        }
        if !warning.is_empty() {
            warnings.push(warning);
        }
        parser.pos += 1;
    }
    Ok(warnings)
}

#[doc = "Original function: CParametersParser::read_output_for_transform (KMC/kmc_tools/parameters_parser.cpp:272)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_output_for_transform(
    parser: &mut cparameters_parser,
) -> Result<bool, String> {
    if parser.pos >= parser.argc {
        return Ok(false);
    }

    let mut counter_value = 0u64;
    let op_type = match parser.argv[parser.pos].as_str() {
        "sort" => TransformOpType::Sort,
        "reduce" => TransformOpType::Reduce,
        "compact" => TransformOpType::Compact,
        "histogram" => TransformOpType::Histogram,
        "dump" => TransformOpType::Dump,
        "set_counts" => {
            parser.pos += 1;
            if parser.pos >= parser.argc {
                parser.print_usage_on_error = true;
                return Err("Error: set_counts operation requires count value\n".to_string());
            }
            let arg = &parser.argv[parser.pos];
            if arg.starts_with('-') {
                return Err(format!("Error: Count value expected, but {arg} found\n"));
            }
            let bytes = arg.as_bytes();
            let mut start = 0usize;
            while bytes.get(start).is_some_and(u8::is_ascii_whitespace) {
                start += 1;
            }
            let mut negative = false;
            if bytes.get(start) == Some(&b'+') {
                start += 1;
            } else if bytes.get(start) == Some(&b'-') {
                negative = true;
                start += 1;
            }
            let digits_start = start;
            while bytes.get(start).is_some_and(u8::is_ascii_digit) {
                start += 1;
            }
            if start == digits_start || start != bytes.len() {
                return Err(format!("Error: Count value expected, but {arg} found\n"));
            }
            counter_value = arg[digits_start..start].parse::<u64>().unwrap_or(u64::MAX);
            if negative && counter_value != 0 {
                counter_value = counter_value.wrapping_neg();
            }
            if counter_value > u32::MAX as u64 {
                return Err(format!(
                    "Error: currenlty kmc_tools supports counter values up to {}\n",
                    u32::MAX
                ));
            }
            TransformOpType::SetCounts
        }
        _ => {
            parser.print_usage_on_error = true;
            return Err(format!(
                "Error: unknown operation: {}\n",
                parser.argv[parser.pos]
            ));
        }
    };

    parser
        .config
        .transform_output_desc
        .push(ctransform_output_desc {
            op_type,
            ..ctransform_output_desc::default()
        });
    parser.pos += 1;

    while parser.pos < parser.argc {
        let arg = &parser.argv[parser.pos];
        if !arg.starts_with('-') {
            break;
        }
        if cparameters_parser_compact_option(
            &parser.argv,
            parser.pos,
            &[("-s", crate::kmc_cli::CompactOption::ExactSwitch)],
        )
        .is_some()
        {
            if parser.config.transform_output_desc.last().unwrap().op_type == TransformOpType::Dump
            {
                parser
                    .config
                    .transform_output_desc
                    .last_mut()
                    .unwrap()
                    .sorted_output = true;
            } else {
                parser.print_usage_on_error = true;
                return Err("Error: -s parameter allowed only for dump operation\n".to_string());
            }
        } else {
            return Err(format!("Error: unknown operation parameter: {arg}\n"));
        }
        parser.pos += 1;
    }

    if parser.pos >= parser.argc {
        return Err("Error: Output database path missed\n".to_string());
    }
    let arg = &parser.argv[parser.pos];
    if arg.starts_with('-') {
        return Err(format!(
            "Error: Output database path required, but {arg} found\n"
        ));
    }
    parser
        .config
        .transform_output_desc
        .last_mut()
        .unwrap()
        .file_src = arg.clone();
    parser.pos += 1;

    if op_type == TransformOpType::SetCounts {
        parser
            .config
            .transform_output_desc
            .last_mut()
            .unwrap()
            .counter_value = counter_value;
    }

    use crate::kmc_cli::{CompactOption, CompactValue};
    const OPTIONS: crate::kmc_cli::CompactOptions = &[
        ("-ci", CompactOption::Int),
        ("-cx", CompactOption::Int),
        ("-cs", CompactOption::Int),
        ("-o", CompactOption::Text),
    ];
    while parser.pos < parser.argc && parser.argv[parser.pos].starts_with('-') {
        let desc = parser.config.transform_output_desc.last_mut().unwrap();
        match cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS) {
            Some((option, CompactValue::Int(parsed))) => {
                let (value, warning) = cparameters_parser_replace_zero(parsed as u32, option, 1);
                match option {
                    "-ci" => desc.cutoff_min = value,
                    "-cx" => desc.cutoff_max = u64::from(value),
                    "-cs" => desc.counter_max = value,
                    _ => unreachable!("transform option schema"),
                }
                if !warning.is_empty() {
                    parser.warnings.push(warning);
                }
            }
            Some(("-o", CompactValue::Text(value))) => {
                if !matches!(
                    op_type,
                    TransformOpType::Compact
                        | TransformOpType::Reduce
                        | TransformOpType::SetCounts
                        | TransformOpType::Sort
                ) {
                    parser.print_usage_on_error = true;
                    return Err("Error: -o parameter allowed only for compact, reduce, set_counts and sort operations\n".to_string());
                }
                desc.output_type = cparameters_parser_db_output_type(&value).inspect_err(|_| {
                    parser.print_usage_on_error = true;
                })?;
            }
            _ => {
                parser.print_usage_on_error = true;
                return Err(format!(
                    "Error: Unknown parameter: {}",
                    parser.argv[parser.pos]
                ));
            }
        }
        parser.pos += 1;
    }

    if op_type == TransformOpType::Compact {
        let desc = parser.config.transform_output_desc.last_mut().unwrap();
        if desc.counter_max != 0 {
            parser.warnings.push(
                "Warning: -cs can not be specified for compact operation, value specified will be ignored\n"
                    .to_string(),
            );
        }
        desc.counter_max = 1;
    }
    if op_type == TransformOpType::SetCounts {
        let desc = parser.config.transform_output_desc.last_mut().unwrap();
        if desc.counter_max != 0 || desc.cutoff_max != 0 || desc.cutoff_min != 0 {
            parser.warnings.push(
                "Warning: -cs, -cx, -ci cannot be specified for set_counts operation, values will be ignored\n"
                    .to_string(),
            );
        }
        desc.counter_max = u32::MAX;
        desc.cutoff_max = u32::MAX as u64;
        desc.cutoff_min = 1;
    }
    Ok(true)
}

fn cparameters_parser_db_output_type(value: &str) -> Result<OutputType, String> {
    if value.starts_with("kff") {
        Ok(OutputType::Kff1)
    } else if value.starts_with("kmc") {
        Ok(OutputType::Kmc1)
    } else {
        Err("Error: Unknown output type\n".to_string())
    }
}

#[doc = "Original function: CParametersParser::read_output_desc_for_simple (KMC/kmc_tools/parameters_parser.cpp:455)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_read_output_desc_for_simple(
    parser: &mut cparameters_parser,
) -> Result<bool, String> {
    if parser.pos >= parser.argc {
        return Ok(false);
    }
    let op_type = match parser.argv[parser.pos].as_str() {
        "intersect" => SimpleOpType::Intersect,
        "kmers_subtract" => SimpleOpType::KmersSubtraction,
        "counters_subtract" => SimpleOpType::CountersSubtraction,
        "union" => SimpleOpType::Union,
        "reverse_kmers_subtract" => SimpleOpType::ReverseKmersSubtraction,
        "reverse_counters_subtract" => SimpleOpType::ReverseCountersSubtraction,
        _ => {
            parser.print_usage_on_error = true;
            return Err(format!(
                "Error: unknown operation: {}\n",
                parser.argv[parser.pos]
            ));
        }
    };
    parser.pos += 1;
    if parser.pos >= parser.argc {
        return Err("Error: Output database path missed\n".to_string());
    }
    let arg = &parser.argv[parser.pos];
    if arg.starts_with('-') {
        return Err(format!(
            "Error: Output database path required, but {arg} found\n"
        ));
    }
    let counter_op = match op_type {
        SimpleOpType::Intersect => CounterOpType::Min,
        SimpleOpType::Union => CounterOpType::Sum,
        SimpleOpType::KmersSubtraction
        | SimpleOpType::CountersSubtraction
        | SimpleOpType::ReverseKmersSubtraction
        | SimpleOpType::ReverseCountersSubtraction => CounterOpType::Diff,
    };
    parser.config.simple_output_desc.push(csimple_output_desc {
        op_type,
        counter_op,
        file_src: arg.clone(),
        ..csimple_output_desc::default()
    });
    parser.pos += 1;

    use crate::kmc_cli::{CompactOption, CompactValue};
    const OPTIONS: crate::kmc_cli::CompactOptions = &[
        ("-ci", CompactOption::Int),
        ("-cx", CompactOption::Int),
        ("-cs", CompactOption::Int),
        ("-oc", CompactOption::Text),
        ("-o", CompactOption::Text),
    ];
    while parser.pos < parser.argc && parser.argv[parser.pos].starts_with('-') {
        let desc = parser.config.simple_output_desc.last_mut().unwrap();
        match cparameters_parser_compact_option(&parser.argv, parser.pos, OPTIONS) {
            Some((option, CompactValue::Int(parsed))) => {
                let (value, warning) = cparameters_parser_replace_zero(parsed as u32, option, 1);
                match option {
                    "-ci" => desc.cutoff_min = value,
                    "-cx" => desc.cutoff_max = u64::from(value),
                    "-cs" => desc.counter_max = value,
                    _ => unreachable!("simple option schema"),
                }
                if !warning.is_empty() {
                    parser.warnings.push(warning);
                }
            }
            Some(("-oc", CompactValue::Text(mode))) => {
                if matches!(
                    op_type,
                    SimpleOpType::KmersSubtraction | SimpleOpType::ReverseKmersSubtraction
                ) {
                    return Err("Error: -oc not allowed for kmers_subtract and reverse_kmers_subtract as it doesn't make sense (equal k-mers form both input will not be present in output)\n".to_string());
                }
                desc.counter_op = match mode.as_str() {
                    "min" => CounterOpType::Min,
                    "max" => CounterOpType::Max,
                    "sum" => CounterOpType::Sum,
                    "diff" => CounterOpType::Diff,
                    "left" => CounterOpType::FromDb1,
                    "right" => CounterOpType::FromDb2,
                    _ => return Err(format!("Error: unknown counter calculation mode: {mode}. Allowed values: min, max, sum, diff, left, right\n")),
                };
            }
            Some(("-o", CompactValue::Text(value))) => {
                desc.output_type = cparameters_parser_db_output_type(&value).inspect_err(|_| {
                    parser.print_usage_on_error = true;
                })?;
            }
            _ => {
                parser.print_usage_on_error = true;
                return Err(format!(
                    "Error: Unknow parameter: {}",
                    parser.argv[parser.pos]
                ));
            }
        }
        parser.pos += 1;
    }
    Ok(true)
}

#[doc = "Original function: CParametersParser::Usage (KMC/kmc_tools/parameters_parser.cpp:587)"]
pub fn cparameters_parser_usage(parser: &cparameters_parser) -> String {
    let factory = cusage_displayer_factory_cusage_displayer_factory(parser.config.mode);
    cusage_displayer_factory_get_usage_displayer(&factory)
}

#[doc = "Original function: CParametersParser::CParametersParser (KMC/kmc_tools/parameters_parser.cpp:593)"]
pub fn cparameters_parser_cparameters_parser(argv: Vec<String>) -> cparameters_parser {
    cparameters_parser {
        argc: argv.len(),
        argv,
        pos: 0,
        config: cconfig::default(),
        warnings: Vec::new(),
        print_usage_on_error: false,
    }
}

#[doc = "Original function: CParametersParser::Parse (KMC/kmc_tools/parameters_parser.cpp:603)"]
#[cfg(feature = "cli")]
pub fn cparameters_parser_parse(parser: &mut cparameters_parser) -> Result<(), String> {
    parser.print_usage_on_error = false;
    if parser.argc < 2 {
        return Err(cparameters_parser_usage(parser));
    }
    parser.pos = 1;
    cparameters_parser_parse_global_params(parser)?;
    if parser.pos >= parser.argc {
        return Err(cparameters_parser_usage(parser));
    }

    let mode_arg = &parser.argv[parser.pos];
    let matches = clap::Command::new("kmc_tools")
        .no_binary_name(true)
        .disable_help_flag(true)
        .disable_help_subcommand(true)
        .subcommands(
            [
                "complex",
                "transform",
                "simple",
                "compare",
                "filter",
                "info",
                "check",
            ]
            .map(clap::Command::new),
        )
        .try_get_matches_from([mode_arg])
        .map_err(|_| {
            parser.print_usage_on_error = true;
            format!("Error: Unknow mode: {mode_arg}\n")
        })?;
    parser.config.mode = match matches.subcommand_name() {
        Some("complex") => CConfigMode::Complex,
        Some("transform") => CConfigMode::Transform,
        Some("simple") => CConfigMode::SimpleSet,
        Some("compare") => CConfigMode::Compare,
        Some("filter") => CConfigMode::Filter,
        Some("info") => CConfigMode::Info,
        Some("check") => CConfigMode::Check,
        _ => {
            parser.print_usage_on_error = true;
            return Err(format!("Error: Unknow mode: {mode_arg}\n"));
        }
    };

    if parser.argc == 2 {
        return Err(cparameters_parser_usage(parser));
    }

    parser.pos += 1;
    if parser.config.mode == CConfigMode::Filter {
        let warnings = cparameters_parser_read_filter_params(parser);
        parser.warnings.extend(warnings);
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        let reads_position = parser.pos;
        cparameters_parser_read_input_fastq_desc(parser)?;
        cparameters_parser_read_output_fastq_desc(parser)?;
        if let Some(list) = parser.argv[reads_position].strip_prefix('@') {
            use std::path::Path;
            let output = &parser.config.filtering_params.output_src;
            crate::kmc_api::check_output_paths(&[Path::new(list)], &[Path::new(output)])
                .map_err(|e| format!("Error: {e}\n"))?;
        }
        if parser.config.filtering_params.use_float_value
            && parser.config.filtering_params.filter_mode != FilterMode::Normal
        {
            return Err(
                "Error: trim (-t) and soft mask (-hm) are not compatibile with float values of cut off (-ci -cx)\n"
                    .to_string(),
            );
        }
    } else if parser.config.mode == CConfigMode::Info {
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
    } else if parser.config.mode == CConfigMode::Check {
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        cparameters_parser_read_check_params(parser)?;
    } else if parser.config.mode == CConfigMode::Compare {
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
    } else if parser.config.mode == CConfigMode::Transform {
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        while cparameters_parser_read_output_for_transform(parser)? {}
        if parser.config.transform_output_desc.is_empty() {
            parser.print_usage_on_error = true;
            return Err("Error: output missed\n".to_string());
        }
    } else if parser.config.mode == CConfigMode::SimpleSet {
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        let warnings = cparameters_parser_read_input_desc(parser)?;
        parser.warnings.extend(warnings);
        while cparameters_parser_read_output_desc_for_simple(parser)? {}
        if parser.config.simple_output_desc.is_empty() {
            parser.print_usage_on_error = true;
            return Err("Error: output missed\n".to_string());
        }
    } else if parser.config.mode == CConfigMode::Complex {
        if parser.pos >= parser.argc {
            return Err(cparameters_parser_usage(parser));
        }
        if parser.argv[parser.pos].starts_with('-') {
            return Err(format!(
                "Error: operations description file expected but {} found\n",
                parser.argv[parser.pos]
            ));
        }
        let mut complex_parser = cparser_cparser(&parser.argv[parser.pos])?;
        cparser_parse_inputs(&mut complex_parser)?;
        for warning in cparser_parse_output(&mut complex_parser)? {
            parser.warnings.push(warning);
        }
        parser.config.input_desc = complex_parser.config.input_desc;
        parser.config.output_desc = complex_parser.config.output_desc;
        parser.config.complex_tokens = complex_parser.tokens;
        parser.config.complex_input = complex_parser.input;
        parser.pos += 1;
    }
    Ok(())
}

#[doc = "Original function: CParametersParser::get_min_cutoff_min (KMC/kmc_tools/parameters_parser.cpp:716)"]
pub fn cparameters_parser_get_min_cutoff_min(parser: &cparameters_parser) -> u32 {
    let mut min_cutoff_min = parser.config.input_desc[0].cutoff_min;
    for input in &parser.config.input_desc {
        if input.cutoff_min < min_cutoff_min {
            min_cutoff_min = input.cutoff_min;
        }
    }
    min_cutoff_min
}

#[doc = "Original function: CParametersParser::get_max_cutoff_max (KMC/kmc_tools/parameters_parser.cpp:727)"]
pub fn cparameters_parser_get_max_cutoff_max(parser: &cparameters_parser) -> u64 {
    let mut max_cutoff_max = parser.config.input_desc[0].cutoff_max;
    for input in &parser.config.input_desc {
        if input.cutoff_max > max_cutoff_max {
            max_cutoff_max = input.cutoff_max;
        }
    }
    max_cutoff_max
}

#[doc = "Original function: CParametersParser::get_max_counter_max (KMC/kmc_tools/parameters_parser.cpp:738)"]
pub fn cparameters_parser_get_max_counter_max(parser: &cparameters_parser) -> u32 {
    let mut max_counter_max = parser.config.headers[0].counter_size;
    for header in &parser.config.headers {
        if header.counter_size > max_counter_max {
            max_counter_max = header.counter_size;
        }
    }
    let mut max_counter_max = ((1u64.wrapping_shl(max_counter_max << 3)).wrapping_sub(1)) as u32;
    if max_counter_max == 0 {
        max_counter_max = 1;
    }
    max_counter_max
}

#[doc = "Original function: CParametersParser::validate_input_dbs (KMC/kmc_tools/parameters_parser.cpp:752)"]
pub fn cparameters_parser_validate_input_dbs(
    parser: &mut cparameters_parser,
) -> Result<bool, String> {
    if parser.config.headers.is_empty() {
        for input in &parser.config.input_desc {
            parser
                .config
                .headers
                .push(ckmer_file_header_ckmer_file_header(&input.file_src)?);
        }
    }
    if parser.config.headers.is_empty() {
        return Ok(true);
    }

    if parser.config.input_desc.len() != parser.config.headers.len() {
        return Err("Error: missing database descriptor or header".into());
    }
    let kmer_len = parser.config.headers[0].kmer_len;
    let mode = parser.config.headers[0].mode;
    if mode == 1 {
        parser
            .warnings
            .push("Error: quality counters are not supported in kmc tools\n".to_string());
        return Ok(false);
    }
    let encoding = ckmer_file_header_get_encoding(&parser.config.headers[0]);

    for i in 1..parser.config.headers.len() {
        let h = &parser.config.headers[i];
        if h.mode != mode {
            parser
                .warnings
                .push("Error: quality/direct based counters conflict!\n".to_string());
            return Ok(false);
        }
        if h.kmer_len != kmer_len {
            parser.warnings.push(format!(
                "Database {} contains {}-mers, but database {} contains {}-mers\n",
                parser.config.input_desc[0].file_src,
                kmer_len,
                parser.config.input_desc[i].file_src,
                h.kmer_len
            ));
            return Ok(false);
        }
        if ckmer_file_header_get_encoding(h) != encoding {
            parser
                .warnings
                .push("Error: different k-mers encodings across input databases\n".to_string());
            return Ok(false);
        }
    }

    for header in &parser.config.headers {
        if header.counter_size == 0 {
            return Err("Error: kmc_tools currently does not support k-mer sets without counters. It will be implemented soon. If needed faster please contact authors or post an issue at https://github.com/refresh-bio/KMC/issues.\n".to_string());
        }
    }

    for header in &parser.config.headers {
        // Filter uses the KMC API, which checks full-width counts before
        // saturating to the per-read u32 counters. Other readers unpack u32.
        let max_width = if header.kmer_file_type == KmerFileType::Kmc1
            && matches!(parser.config.mode, CConfigMode::Filter | CConfigMode::Info)
        {
            8
        } else {
            4
        };
        if !(1..=256).contains(&header.kmer_len)
            || header.counter_size > max_width
            || header.lut_prefix_len > header.kmer_len
            || header.lut_prefix_len >= 32
        {
            return Err("Error: invalid database header".into());
        }
    }
    parser.config.kmer_len = kmer_len;

    if encoding != 0b0001_1011 {
        let mut was_output_format_overridden = false;
        if parser.config.mode == CConfigMode::Complex {
            parser.config.output_desc.encoding = encoding;
            if parser.config.output_desc.output_type == OutputType::Kmc1 {
                was_output_format_overridden = true;
                parser.config.output_desc.output_type = OutputType::Kff1;
            }
        }
        for desc in &mut parser.config.simple_output_desc {
            desc.encoding = encoding;
            if desc.output_type == OutputType::Kmc1 {
                was_output_format_overridden = true;
                desc.output_type = OutputType::Kff1;
            }
        }
        for desc in &mut parser.config.transform_output_desc {
            desc.encoding = encoding;
            if desc.op_type == TransformOpType::Dump || desc.op_type == TransformOpType::Histogram {
                continue;
            }
            if desc.output_type == OutputType::Kmc1 {
                was_output_format_overridden = true;
                desc.output_type = OutputType::Kff1;
            }
        }
        if was_output_format_overridden {
            parser.warnings.push("Warning: only A -> 0, C -> 1, G -> 2, T -> 3 encoding is supported by KMC format. Because different encoding was used for input database(s) KKF file format is enforced for each output\n".to_string());
        }
    }

    for i in 0..parser.config.input_desc.len() {
        if parser.config.input_desc[i].cutoff_min == 0 {
            parser.config.input_desc[i].cutoff_min = parser.config.headers[i].min_count;
        }
        if parser.config.input_desc[i].cutoff_max == 0 {
            parser.config.input_desc[i].cutoff_max = parser.config.headers[i].max_count;
        }
    }

    if parser.config.mode == CConfigMode::SimpleSet {
        let min_cutoff_min = cparameters_parser_get_min_cutoff_min(parser);
        let max_cutoff_max = cparameters_parser_get_max_cutoff_max(parser);
        let max_counter_max = cparameters_parser_get_max_counter_max(parser);
        for desc in &mut parser.config.simple_output_desc {
            if desc.cutoff_min == 0 {
                desc.cutoff_min = min_cutoff_min;
            }
            if desc.cutoff_max == 0 {
                desc.cutoff_max = max_cutoff_max;
            }
            if desc.counter_max == 0 {
                desc.counter_max = max_counter_max;
            }
        }
    } else if parser.config.mode == CConfigMode::Transform {
        let min_cutoff_min = cparameters_parser_get_min_cutoff_min(parser);
        let max_cutoff_max = cparameters_parser_get_max_cutoff_max(parser);
        let max_counter_max = cparameters_parser_get_max_counter_max(parser);
        for desc in &mut parser.config.transform_output_desc {
            if desc.op_type == TransformOpType::SetCounts {
                continue;
            }
            if desc.cutoff_min == 0 {
                desc.cutoff_min = min_cutoff_min;
            }
            if desc.cutoff_max == 0 {
                if desc.op_type == TransformOpType::Histogram {
                    let counter_limit = 1u64
                        .wrapping_shl(parser.config.headers[0].counter_size.wrapping_mul(8))
                        .wrapping_sub(1) as u32;
                    desc.cutoff_max = std::cmp::min(
                        parser.config.headers[0].max_count,
                        std::cmp::min(10_000, counter_limit) as u64,
                    );
                } else {
                    desc.cutoff_max = max_cutoff_max;
                }
            }
            if desc.counter_max == 0 {
                desc.counter_max = max_counter_max;
            }
        }
    } else if parser.config.mode == CConfigMode::Complex {
        if parser.config.output_desc.cutoff_min == 0 {
            let min_cutoff_min = cparameters_parser_get_min_cutoff_min(parser);
            parser.config.output_desc.cutoff_min = min_cutoff_min;
            if parser.config.verbose {
                parser.warnings.push(format!(
                    "Warning: -ci was not specified for output. It will be set to {min_cutoff_min}\n"
                ));
            }
        }
        if parser.config.output_desc.cutoff_max == 0 {
            let max_cutoff_max = cparameters_parser_get_max_cutoff_max(parser);
            parser.config.output_desc.cutoff_max = max_cutoff_max;
            if parser.config.verbose {
                parser.warnings.push(format!(
                    "Warning: -cx was not specified for output. It will be set to {max_cutoff_max}\n"
                ));
            }
        }
        if parser.config.output_desc.counter_max == 0 {
            let max_counter_max = cparameters_parser_get_max_counter_max(parser);
            parser.config.output_desc.counter_max = max_counter_max;
            if parser.config.verbose {
                parser.warnings.push(format!(
                    "Warning: -cs was not specified for output. It will be set to {max_counter_max}\n"
                ));
            }
        }
    }
    Ok(true)
}

#[doc = "Original function: CParametersParser::SetThreads (KMC/kmc_tools/parameters_parser.cpp:920)"]
pub fn cparameters_parser_set_threads(parser: &mut cparameters_parser) {
    let mut threads_left = parser.config.avaiable_threads.clamp(1, 1024);
    let mut kmc2_or_kff_desc = Vec::new();

    if cconfig_is_separate_thread_for_main_processing_needed(&parser.config) {
        threads_left = std::cmp::max(1, threads_left.saturating_sub(1));
    }

    for (i, header) in parser
        .config
        .headers
        .iter()
        .take(parser.config.input_desc.len())
        .enumerate()
    {
        if header.kmer_file_type == KmerFileType::Kmc2
            || header.kmer_file_type == KmerFileType::Kff1
        {
            kmc2_or_kff_desc.push(i);
        } else if threads_left > 2 {
            threads_left -= 2;
        } else {
            threads_left = 1;
        }
    }

    if !kmc2_or_kff_desc.is_empty() {
        let per_signle_kmc2_input = std::cmp::max(1, threads_left / kmc2_or_kff_desc.len() as u32);
        let per_last_kmc2_input = std::cmp::max(
            1,
            threads_left
                .wrapping_add(kmc2_or_kff_desc.len() as u32)
                .wrapping_sub(1)
                / kmc2_or_kff_desc.len() as u32,
        );

        for idx in kmc2_or_kff_desc
            .iter()
            .take(kmc2_or_kff_desc.len().saturating_sub(1))
        {
            parser.config.input_desc[*idx].threads = per_signle_kmc2_input;
        }
        let last = *kmc2_or_kff_desc.last().unwrap();
        parser.config.input_desc[last].threads = per_last_kmc2_input;
    }
}

#[doc = "Original function: CFastqFilter::CFastqFilter (KMC/kmc_tools/fastq_filter.cpp:21)"]
pub fn cfastq_filter_cfastq_filter(
    params: &cfiltering_params,
    input_parts: Vec<Vec<u8>>,
    counter_lookup: HashMap<String, Vec<u32>>,
) -> cfastq_filter {
    cfastq_filter {
        mode: params.filter_mode,
        input_file_type: params.input_file_type,
        output_file_type: params.output_file_type,
        input_parts,
        filtered_parts: Vec::new(),
        output_part_size: params.mem_part_pmm_fastq_reader as u64,
        input_part: Vec::new(),
        input_part_size: 0,
        input_part_pos: 0,
        output_part: Vec::new(),
        output_part_pos: 0,
        counters: Vec::new(),
        read: String::new(),
        seq_desc: seq_desc::default(),
        trim_len: 0,
        use_float_value: params.use_float_value,
        f_max_kmers: params.f_max_kmers,
        f_min_kmers: params.f_min_kmers,
        n_max_kmers: params.n_max_kmers,
        n_min_kmers: params.n_min_kmers,
        kmer_len: params.kmer_len,
        kmc_api: None,
        counter_lookup,
        completed: false,
    }
}

#[doc = "Original function: CWFastqFilter::CWFastqFilter (KMC/kmc_tools/fastq_filter.cpp:41)"]
pub fn cwfastq_filter_cwfastq_filter(filter: cfastq_filter) -> cwfastq_filter {
    cwfastq_filter {
        filter: Some(filter),
    }
}

#[doc = "Original function: CFastqFilter::Process (KMC/kmc_tools/fastq_filter.cpp:52)"]
pub fn cfastq_filter_process(filter: &mut cfastq_filter) -> Result<(), String> {
    cfastq_filter_dispatch(filter, cfastq_filter_process_impl)
}

#[doc = "Original function: CFastqFilter::Process (KMC/kmc_tools/fastq_filter.cpp:52)"]
fn cfastq_filter_dispatch(
    filter: &mut cfastq_filter,
    process: impl FnOnce(&mut cfastq_filter) -> Result<(), String>,
) -> Result<(), String> {
    if filter.mode == FilterMode::Trim {
        if filter.input_file_type == FilteringFileType::Fasta
            && filter.output_file_type == FilteringFileType::Fastq
        {
            return Err("Error: this file type is not supported by filter operation\n".to_string());
        }
        process(filter)
    } else if filter.mode == FilterMode::HardMask {
        if filter.input_file_type == FilteringFileType::Fasta
            && filter.output_file_type == FilteringFileType::Fastq
        {
            return Ok(());
        }
        process(filter)
    } else if (filter.input_file_type == FilteringFileType::Fastq
        && filter.output_file_type == FilteringFileType::Fastq)
        || (filter.input_file_type == FilteringFileType::Fastq
            && filter.output_file_type == FilteringFileType::Fasta)
        || (filter.input_file_type == FilteringFileType::Fasta
            && filter.output_file_type == FilteringFileType::Fasta)
    {
        process(filter)
    } else {
        Err("Error: this file type is not supported by filter operation\n".to_string())
    }
}

#[doc = "Original function: CFastqFilter::ProcessImpl (KMC/kmc_tools/fastq_filter.cpp:343)"]
pub fn cfastq_filter_process_impl(filter: &mut cfastq_filter) -> Result<(), String> {
    let parts = std::mem::take(&mut filter.input_parts);
    let mut filtered_parts = Vec::new();
    let result = cfastq_filter_process_impl_stream(filter, parts, |part| {
        filtered_parts.push(part);
        Ok(())
    });
    filter.filtered_parts = filtered_parts;
    result
}

#[doc = "Original function: CFastqFilter::ProcessImpl (KMC/kmc_tools/fastq_filter.cpp:343)"]
fn cfastq_filter_process_impl_stream(
    filter: &mut cfastq_filter,
    parts: impl IntoIterator<Item = Vec<u8>>,
    mut send: impl FnMut(Vec<u8>) -> Result<(), String>,
) -> Result<(), String> {
    filter.output_part.clear();
    filter.output_part_pos = 0;

    for part in parts {
        filter.input_part = part;
        filter.input_part_size = filter.input_part.len() as u64;
        filter.input_part_pos = 0;
        while filter.input_part_pos < filter.input_part_size {
            let has_seq = match (filter.mode, filter.input_file_type, filter.output_file_type) {
                (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                    next_seq(filter)
                }
                (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                    next_seq_74135cbb(filter)
                }
                (FilterMode::Normal, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                    next_seq_7eb828c5(filter)
                }
                (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                    next_seq_0a4133d7(filter)
                }
                (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                    next_seq_aed5782c(filter)
                }
                (FilterMode::Trim, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                    next_seq_a1197dfa(filter)
                }
                (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                    next_seq_eee0eb3c(filter)
                }
                (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                    next_seq_f469171f(filter)
                }
                (FilterMode::HardMask, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                    next_seq_452029c0(filter)
                }
                _ => {
                    return Err(
                        "Error: this file type is not supported by filter operation\n".to_string(),
                    )
                }
            };
            if !has_seq {
                return Err("Error: malformed FASTA or FASTQ record".to_owned());
            }

            let (passes, required_size): (bool, u64) =
                match (filter.mode, filter.input_file_type, filter.output_file_type) {
                    (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        (filter_read(filter), get_req_size(filter))
                    }
                    (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        (filter_read_d88737de(filter), get_req_size_cbc867d2(filter))
                    }
                    (FilterMode::Normal, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        (filter_read_4fcbe21b(filter), get_req_size_bb897d00(filter))
                    }
                    (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        (filter_read_b9f03d38(filter), get_req_size_5c1b02ae(filter))
                    }
                    (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        (filter_read_698edbda(filter), get_req_size_20d77d5b(filter))
                    }
                    (FilterMode::Trim, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        (filter_read_6390e730(filter), get_req_size_64797e9c(filter))
                    }
                    (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        (filter_read_e8c2ca24(filter), get_req_size_2e5c77eb(filter))
                    }
                    (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        (filter_read_2d899040(filter), get_req_size_03508d83(filter))
                    }
                    (FilterMode::HardMask, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        (filter_read_8a864bcf(filter), get_req_size_9cf944ba(filter))
                    }
                    _ => {
                        return Err(
                            "Error: this file type is not supported by filter operation\n"
                                .to_string(),
                        )
                    }
                };

            if passes {
                if filter.output_part_pos + required_size > filter.output_part_size {
                    send(std::mem::take(&mut filter.output_part))?;
                    filter.output_part_pos = 0;
                }
                match (filter.mode, filter.input_file_type, filter.output_file_type) {
                    (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        send_to_out_buf(filter)
                    }
                    (FilterMode::Normal, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        send_to_out_buf_6824673c(filter)
                    }
                    (FilterMode::Normal, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        send_to_out_buf_85e06033(filter)
                    }
                    (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        send_to_out_buf_6bbcb823(filter)
                    }
                    (FilterMode::Trim, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        send_to_out_buf_dc59c274(filter)
                    }
                    (FilterMode::Trim, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        send_to_out_buf_7504d90d(filter)
                    }
                    (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fastq) => {
                        send_to_out_buf_65c8109b(filter)
                    }
                    (FilterMode::HardMask, FilteringFileType::Fastq, FilteringFileType::Fasta) => {
                        send_to_out_buf_491ab386(filter)
                    }
                    (FilterMode::HardMask, FilteringFileType::Fasta, FilteringFileType::Fasta) => {
                        send_to_out_buf_c8e59f27(filter)
                    }
                    _ => {
                        return Err(
                            "Error: this file type is not supported by filter operation\n"
                                .to_string(),
                        )
                    }
                }
            }
        }
    }
    filter.output_part_pos = filter.output_part.len() as u64;
    send(std::mem::take(&mut filter.output_part))?;
    filter.completed = true;
    Ok(())
}

#[doc = "Original function: CWFastqFilter::operator() (KMC/kmc_tools/fastq_filter.cpp:96)"]
pub fn cwfastq_filter_operator(filter: &mut cwfastq_filter) -> Result<(), String> {
    if let Some(filter) = &mut filter.filter {
        cfastq_filter_process(filter)
    } else {
        Ok(())
    }
}

#[doc = "Original function: CFastqFilter::FilterRead (KMC/kmc_tools/fastq_filter.cpp:106)"]
pub fn cfastq_filter_filter_read(filter: &mut cfastq_filter) -> bool {
    let read_len = (filter.seq_desc.read_end - filter.seq_desc.read_start) as u32;
    filter.read = String::from_utf8_lossy(
        &filter.input_part[filter.seq_desc.read_start as usize..filter.seq_desc.read_end as usize],
    )
    .to_string();
    if let Some(api) = filter.kmc_api.as_deref() {
        ckff_and_kmcrandom_access_get_counters_for_read(api, &filter.read, &mut filter.counters);
    } else {
        filter.counters = filter
            .counter_lookup
            .get(&filter.read)
            .cloned()
            .unwrap_or_default();
    }
    if filter.counters.is_empty() && read_len >= filter.kmer_len {
        filter
            .counters
            .resize((read_len - filter.kmer_len + 1) as usize, 0);
    }
    let valid_kmers = filter
        .counters
        .iter()
        .filter(|counter| **counter != 0)
        .count() as u32;

    if filter.use_float_value {
        if read_len < filter.kmer_len {
            return filter.f_min_kmers == 0.0;
        }
        let denom = (read_len - filter.kmer_len).saturating_add(1);
        let min = (filter.f_min_kmers * denom as f32) as u32;
        let max = (filter.f_max_kmers * denom as f32) as u32;
        valid_kmers >= min && valid_kmers <= max
    } else {
        valid_kmers >= filter.n_min_kmers && valid_kmers <= filter.n_max_kmers
    }
}

#[doc = "Original function: CFastqFilter::FilterReadTrim (KMC/kmc_tools/fastq_filter.cpp:134)"]
pub fn cfastq_filter_filter_read_trim(filter: &mut cfastq_filter) -> bool {
    let read_len = (filter.seq_desc.read_end - filter.seq_desc.read_start) as u32;
    filter.read = String::from_utf8_lossy(
        &filter.input_part[filter.seq_desc.read_start as usize..filter.seq_desc.read_end as usize],
    )
    .to_string();
    if let Some(api) = filter.kmc_api.as_deref() {
        ckff_and_kmcrandom_access_get_counters_for_read(api, &filter.read, &mut filter.counters);
    } else {
        filter.counters = filter
            .counter_lookup
            .get(&filter.read)
            .cloned()
            .unwrap_or_default();
    }
    if filter.counters.is_empty() && read_len >= filter.kmer_len {
        filter
            .counters
            .resize((read_len - filter.kmer_len + 1) as usize, 0);
    }
    if filter.counters.is_empty()
        || read_len < filter.kmer_len
        || filter.counters[0] < filter.n_min_kmers
    {
        return false;
    }
    filter.trim_len = filter.kmer_len;
    for i in 1..filter
        .counters
        .len()
        .min((read_len - filter.kmer_len) as usize + 1)
    {
        if filter.counters[i] < filter.n_min_kmers {
            break;
        }
        filter.trim_len += 1;
    }
    true
}

#[doc = "Original function: CFastqFilter::HardMask (KMC/kmc_tools/fastq_filter.cpp:153)"]
pub fn cfastq_filter_hard_mask(filter: &mut cfastq_filter) {
    let read_len = (filter.seq_desc.read_end - filter.seq_desc.read_start) as u32;
    filter.read = String::from_utf8_lossy(
        &filter.input_part[filter.seq_desc.read_start as usize..filter.seq_desc.read_end as usize],
    )
    .to_string();
    if let Some(api) = filter.kmc_api.as_deref() {
        ckff_and_kmcrandom_access_get_counters_for_read(api, &filter.read, &mut filter.counters);
    } else {
        filter.counters = filter
            .counter_lookup
            .get(&filter.read)
            .cloned()
            .unwrap_or_default();
    }
    if filter.counters.is_empty() && read_len >= filter.kmer_len {
        filter
            .counters
            .resize((read_len - filter.kmer_len + 1) as usize, 0);
    }
    let read_in = filter.input_part
        [filter.seq_desc.read_start as usize..filter.seq_desc.read_end as usize]
        .to_vec();
    let mut read_in_pos = 0u32;
    for (counter_pos, counter) in filter.counters.iter().enumerate() {
        if *counter < filter.n_min_kmers {
            while read_in_pos < counter_pos as u32 + filter.kmer_len && read_in_pos < read_len {
                filter.output_part.push(b'N');
                filter.output_part_pos += 1;
                read_in_pos += 1;
            }
        } else if read_in_pos <= counter_pos as u32 && read_in_pos < read_len {
            filter.output_part.push(read_in[read_in_pos as usize]);
            filter.output_part_pos += 1;
            read_in_pos += 1;
        }
    }
    while read_in_pos < read_len {
        filter.output_part.push(read_in[read_in_pos as usize]);
        filter.output_part_pos += 1;
        read_in_pos += 1;
    }
    filter.output_part.push(b'\n');
    filter.output_part_pos += 1;
}

#[doc = "Original function: CFastqFilter::NextSeqFasta (KMC/kmc_tools/fastq_filter.cpp:179)"]
pub fn cfastq_filter_next_seq_fasta(filter: &mut cfastq_filter) -> bool {
    if filter.input_part_size > filter.input_part.len() as u64
        || filter.input_part_pos >= filter.input_part_size
    {
        return false;
    }
    let mut c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c != b'>' {
        return false;
    }
    filter.seq_desc.read_header_start = filter.input_part_pos - 1;
    while filter.input_part_pos < filter.input_part_size {
        c = filter.input_part[filter.input_part_pos as usize];
        filter.input_part_pos += 1;
        if c < 32 && c != b'\t' {
            break;
        }
    }
    filter.seq_desc.read_header_end = filter.input_part_pos - 1;
    if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c >= 32 {
        filter.input_part_pos -= 1;
    } else if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    filter.seq_desc.read_start = filter.input_part_pos;
    while filter.input_part_pos < filter.input_part_size {
        c = filter.input_part[filter.input_part_pos as usize];
        filter.input_part_pos += 1;
        if c < 32 {
            break;
        }
    }
    filter.seq_desc.read_end = filter.input_part_pos - 1;
    filter.seq_desc.end = filter.input_part_pos;
    if filter.input_part_pos >= filter.input_part_size {
        return true;
    }
    filter.seq_desc.end += 1;
    if filter.input_part[filter.input_part_pos as usize] >= 32 {
        filter.seq_desc.end -= 1;
    } else {
        filter.input_part_pos += 1;
        if filter.input_part_pos >= filter.input_part_size {
            return true;
        }
    }
    c == b'\n' || c == b'\r'
}

#[doc = "Original function: CFastqFilter::NextSeqFastq (KMC/kmc_tools/fastq_filter.cpp:237)"]
pub fn cfastq_filter_next_seq_fastq(filter: &mut cfastq_filter) -> bool {
    if filter.input_part_size > filter.input_part.len() as u64
        || filter.input_part_pos >= filter.input_part_size
    {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c != b'@' {
        return false;
    }
    filter.seq_desc.read_header_start = filter.input_part_pos - 1;
    while filter.input_part_pos < filter.input_part_size {
        let c = filter.input_part[filter.input_part_pos as usize];
        filter.input_part_pos += 1;
        if c < 32 && c != b'\t' {
            break;
        }
    }
    filter.seq_desc.read_header_end = filter.input_part_pos - 1;
    if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c >= 32 {
        filter.input_part_pos -= 1;
    } else if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    filter.seq_desc.read_start = filter.input_part_pos;
    while filter.input_part_pos < filter.input_part_size {
        let c = filter.input_part[filter.input_part_pos as usize];
        filter.input_part_pos += 1;
        if c < 32 {
            break;
        }
    }
    filter.seq_desc.read_end = filter.input_part_pos - 1;
    if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c >= 32 {
        filter.input_part_pos -= 1;
    } else if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if filter.input_part_pos >= filter.input_part_size || c != b'+' {
        return false;
    }
    filter.seq_desc.quality_header_start = filter.input_part_pos - 1;
    while filter.input_part_pos < filter.input_part_size {
        let c = filter.input_part[filter.input_part_pos as usize];
        filter.input_part_pos += 1;
        if c < 32 && c != b'\t' {
            break;
        }
    }
    filter.seq_desc.quality_header_end = filter.input_part_pos - 1;
    if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if c >= 32 {
        filter.input_part_pos -= 1;
    } else if filter.input_part_pos >= filter.input_part_size {
        return false;
    }
    filter.seq_desc.quality_start = filter.input_part_pos;
    filter.input_part_pos += filter.seq_desc.read_end - filter.seq_desc.read_start;
    // A CRLF ending must not supply a missing quality character.
    if filter.input_part_pos >= filter.input_part_size
        || filter.input_part[filter.seq_desc.quality_start as usize..filter.input_part_pos as usize]
            .iter()
            .any(|&byte| !(33..=126).contains(&byte))
    {
        return false;
    }
    let c = filter.input_part[filter.input_part_pos as usize];
    filter.input_part_pos += 1;
    if !matches!(c, b'\n' | b'\r') {
        return false;
    }
    filter.seq_desc.quality_end = filter.input_part_pos - 1;
    filter.seq_desc.end = filter.input_part_pos;
    if filter.input_part_pos >= filter.input_part_size {
        return true;
    }
    filter.seq_desc.end += 1;
    if filter.input_part[filter.input_part_pos as usize] >= 32 {
        filter.seq_desc.end -= 1;
    } else {
        filter.input_part_pos += 1;
        if filter.input_part_pos >= filter.input_part_size {
            return true;
        }
    }
    c == b'\n' || c == b'\r'
}

#[doc = "Original function: FastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:383)"]
pub fn fastq_to_fastq_helper_165e06af(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:384)"]
pub fn get_req_size(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .quality_header_start
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.seq_desc.end)
        .wrapping_sub(filter.seq_desc.quality_header_end)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:388)"]
pub fn send_to_out_buf(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_header_start as usize
            ..filter.seq_desc.quality_header_start as usize + 1],
    );
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.quality_header_end as usize..filter.seq_desc.end as usize],
    );
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:396)"]
pub fn next_seq(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:401)"]
pub fn filter_read(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read(filter)
}

#[doc = "Original function: FastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:412)"]
pub fn fastq_to_fasta_helper_cf75665e(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:413)"]
pub fn get_req_size_cbc867d2(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .quality_header_start
        .wrapping_sub(filter.seq_desc.read_header_start)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:417)"]
pub fn send_to_out_buf_6824673c(filter: &mut cfastq_filter) {
    if (filter.seq_desc.read_header_start as usize) < filter.input_part.len() {
        filter.input_part[filter.seq_desc.read_header_start as usize] = b'>';
    }
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_header_start as usize
            ..filter.seq_desc.quality_header_start as usize],
    );
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:423)"]
pub fn next_seq_74135cbb(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:428)"]
pub fn filter_read_d88737de(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read(filter)
}

#[doc = "Original function: FastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:439)"]
pub fn fasta_to_fasta_helper_0a2775a6(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:440)"]
pub fn get_req_size_bb897d00(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .end
        .wrapping_sub(filter.seq_desc.read_header_start)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:445)"]
pub fn send_to_out_buf_85e06033(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.end as usize],
    );
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:450)"]
pub fn next_seq_7eb828c5(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fasta(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:455)"]
pub fn filter_read_4fcbe21b(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read(filter)
}

#[doc = "Original function: TrimFastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:466)"]
pub fn trim_fastq_to_fastq_helper_5c17cab1(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:467)"]
pub fn get_req_size_5c1b02ae(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.trim_len as u64)
        .wrapping_add(3)
        .wrapping_add(filter.trim_len as u64)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:471)"]
pub fn send_to_out_buf_6bbcb823(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_start as usize
            ..filter.seq_desc.read_start as usize + filter.trim_len as usize],
    );
    filter.output_part.extend_from_slice(b"\n+\n");
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.quality_start as usize
            ..filter.seq_desc.quality_start as usize + filter.trim_len as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:486)"]
pub fn next_seq_0a4133d7(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:491)"]
pub fn filter_read_b9f03d38(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read_trim(filter)
}

#[doc = "Original function: TrimFastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:503)"]
pub fn trim_fastq_to_fasta_helper_9f8c90a1(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:504)"]
pub fn get_req_size_20d77d5b(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.trim_len as u64)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:508)"]
pub fn send_to_out_buf_dc59c274(filter: &mut cfastq_filter) {
    filter.output_part.push(b'>');
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_header_start as usize + 1
            ..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_start as usize
            ..filter.seq_desc.read_start as usize + filter.trim_len as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:519)"]
pub fn next_seq_aed5782c(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:524)"]
pub fn filter_read_698edbda(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read_trim(filter)
}

#[doc = "Original function: TrimFastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:537)"]
pub fn trim_fasta_to_fasta_helper_3b2db6e0(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:538)"]
pub fn get_req_size_64797e9c(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.trim_len as u64)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:542)"]
pub fn send_to_out_buf_7504d90d(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part.extend_from_slice(
        &filter.input_part[filter.seq_desc.read_start as usize
            ..filter.seq_desc.read_start as usize + filter.trim_len as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:552)"]
pub fn next_seq_a1197dfa(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fasta(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:557)"]
pub fn filter_read_6390e730(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_filter_read_trim(filter)
}

#[doc = "Original function: HardMaskFastqToFastqHelper (KMC/kmc_tools/fastq_filter.cpp:567)"]
pub fn hard_mask_fastq_to_fastq_helper_29cf30ad(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:568)"]
pub fn get_req_size_2e5c77eb(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.seq_desc.read_end)
        .wrapping_sub(filter.seq_desc.read_start)
        .wrapping_add(1)
        .wrapping_add(2)
        .wrapping_add(filter.seq_desc.quality_end)
        .wrapping_sub(filter.seq_desc.quality_start)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:575)"]
pub fn send_to_out_buf_65c8109b(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    cfastq_filter_hard_mask(filter);
    filter.output_part.extend_from_slice(b"+\n");
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.quality_start as usize..filter.seq_desc.quality_end as usize],
    );
    filter.output_part.push(b'\n');
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:587)"]
pub fn next_seq_eee0eb3c(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:591)"]
pub fn filter_read_e8c2ca24(_filter: &mut cfastq_filter) -> bool {
    true
}

#[doc = "Original function: HardMaskFastqToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:601)"]
pub fn hard_mask_fastq_to_fasta_helper_837524e9(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:602)"]
pub fn get_req_size_03508d83(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.seq_desc.read_end)
        .wrapping_sub(filter.seq_desc.read_start)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:607)"]
pub fn send_to_out_buf_491ab386(filter: &mut cfastq_filter) {
    if (filter.seq_desc.read_header_start as usize) < filter.input_part.len() {
        filter.input_part[filter.seq_desc.read_header_start as usize] = b'>';
    }
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    cfastq_filter_hard_mask(filter);
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:615)"]
pub fn next_seq_f469171f(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fastq(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:619)"]
pub fn filter_read_2d899040(_filter: &mut cfastq_filter) -> bool {
    true
}

#[doc = "Original function: HardMaskFastaToFastaHelper (KMC/kmc_tools/fastq_filter.cpp:629)"]
pub fn hard_mask_fasta_to_fasta_helper_b6edfeb4(_filter: &mut cfastq_filter) {}

#[doc = "Original function: GetReqSize (KMC/kmc_tools/fastq_filter.cpp:630)"]
pub fn get_req_size_9cf944ba(filter: &cfastq_filter) -> u64 {
    filter
        .seq_desc
        .read_header_end
        .wrapping_sub(filter.seq_desc.read_header_start)
        .wrapping_add(1)
        .wrapping_add(filter.seq_desc.read_end)
        .wrapping_sub(filter.seq_desc.read_start)
        .wrapping_add(1)
}

#[doc = "Original function: SendToOutBuf (KMC/kmc_tools/fastq_filter.cpp:635)"]
pub fn send_to_out_buf_c8e59f27(filter: &mut cfastq_filter) {
    filter.output_part.extend_from_slice(
        &filter.input_part
            [filter.seq_desc.read_header_start as usize..filter.seq_desc.read_header_end as usize],
    );
    filter.output_part.push(b'\n');
    cfastq_filter_hard_mask(filter);
    filter.output_part_pos = filter.output_part.len() as u64;
}

#[doc = "Original function: NextSeq (KMC/kmc_tools/fastq_filter.cpp:642)"]
pub fn next_seq_452029c0(filter: &mut cfastq_filter) -> bool {
    cfastq_filter_next_seq_fasta(filter)
}

#[doc = "Original function: FilterRead (KMC/kmc_tools/fastq_filter.cpp:646)"]
pub fn filter_read_8a864bcf(_filter: &mut cfastq_filter) -> bool {
    true
}

impl ckffinfo_reader {
    fn seek_to(&mut self, pos: u64) -> Result<(), String> {
        self.file
            .as_mut()
            .ok_or("unexpected EOF")?
            .seek(SeekFrom::Start(pos))
            .map_err(|_| "unexpected EOF")?;
        self.pos = pos;
        Ok(())
    }

    fn read_into(&mut self, buf: &mut [u8]) -> Result<(), String> {
        self.file
            .as_mut()
            .ok_or("unexpected EOF")?
            .read_exact(buf)
            .map_err(|_| "unexpected EOF")?;
        self.pos += buf.len() as u64;
        Ok(())
    }

    fn read_fixed<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut buf = [0; N];
        self.read_into(&mut buf)?;
        Ok(buf)
    }
}

#[doc = "Original function: CKFFInfoReader::ReadVarName (KMC/kmc_tools/kff_info_reader.cpp:11)"]
pub fn ckffinfo_reader_read_var_name(reader: &mut ckffinfo_reader) -> Result<String, String> {
    let mut res = Vec::new();
    loop {
        let [c] = reader.read_fixed()?;
        if c == 0 {
            return Ok(String::from_utf8_lossy(&res).into_owned());
        }
        res.push(c);
    }
}

#[doc = "Original function: CKFFInfoReader::CKFFInfoReader (KMC/kmc_tools/kff_info_reader.cpp:26)"]
pub fn ckffinfo_reader_ckffinfo_reader(path: &str) -> Result<ckffinfo_reader, String> {
    let file = File::open(path).map_err(|_| format!("Error: cannot open file {path}"))?;
    let file_size = file.metadata().map_err(|err| err.to_string())?.len();
    let mut reader = ckffinfo_reader {
        file: Some(BufReader::new(file)),
        ..ckffinfo_reader::default()
    };
    if reader.read_fixed::<3>().ok().as_ref() != Some(b"KFF") {
        return Err(format!(
            "Error: missing KFF marker at the begining of file {path}"
        ));
    }
    reader.seek_to(file_size - 3)?;
    if reader.read_fixed::<3>()? != *b"KFF" {
        return Err(format!(
            "Error: missing KFF marker at the end of file {path}"
        ));
    }

    let mut first_index = u64::MAX;
    let mut footer_start = file_size - 3;
    if file_size >= 23 {
        reader.seek_to(file_size - 23)?;
        if reader.read_fixed::<12>()? == *b"footer_size\0" {
            let footer_size = u64::from_be_bytes(reader.read_fixed()?);
            footer_start = footer_start
                .checked_sub(footer_size)
                .ok_or("unexpected EOF")?;
            reader.seek_to(footer_start)?;
            if reader.read_fixed::<1>()? != *b"v" {
                return Err(format!(
                    "Error: footer should start as 'v' section, file {path}"
                ));
            }
            let nb_vars = u64::from_be_bytes(reader.read_fixed()?);
            for _ in 0..nb_vars {
                let name = ckffinfo_reader_read_var_name(&mut reader)?;
                let val = u64::from_be_bytes(reader.read_fixed()?);
                if name == "first_index" {
                    first_index = val;
                }
                reader.kff_file_struct.footer.insert(name, val);
            }
        }
    }

    reader.seek_to(3)?;
    let [_, _, encoding, all_unique, canonical] = reader.read_fixed()?;
    reader.kff_file_struct.encoding = encoding;
    reader.kff_file_struct.all_unique = all_unique;
    if all_unique == 0 {
        return Err(format!(
            "Error: only unique k-mers in KFF file are supported, file {path}"
        ));
    }
    reader.kff_file_struct.both_strands = canonical != 0;
    let free_size = u32::from_be_bytes(reader.read_fixed()?);
    let first_section = reader.pos + u64::from(free_size);
    reader.seek_to(first_section)?;
    if first_section < file_size && reader.read_fixed::<1>()? == *b"i" {
        if first_index != u64::MAX && first_index != first_section {
            return Err(format!("Error: footer defines 'first_index' but there is also an index as first section and the positions are inconsistent, file {path}"));
        }
        first_index = first_section;
    }
    if first_index == u64::MAX {
        return Err(format!(
            "Error: no first_index in the footer and first section is not an index, file: {path}"
        ));
    }

    let mut seen_index_offsets = std::collections::HashSet::new();
    while first_index != 0 {
        if first_index >= file_size || !seen_index_offsets.insert(first_index) {
            return Err("Error: missing index".to_string());
        }
        reader.seek_to(first_index)?;
        if reader.read_fixed::<1>()? != *b"i" {
            return Err("Error: missing index".to_string());
        }
        let nb_vars = u64::from_be_bytes(reader.read_fixed()?);
        let this_index_end = nb_vars
            .checked_mul(9)
            .and_then(|size| reader.pos.checked_add(size))
            .and_then(|end| end.checked_add(8))
            .filter(|&end| end <= file_size)
            .ok_or("unexpected EOF")?;
        for _ in 0..nb_vars {
            let [section_type] = reader.read_fixed()?;
            let rel_pos = i64::from_be_bytes(reader.read_fixed()?);
            let section_pos = this_index_end
                .checked_add_signed(rel_pos)
                .ok_or("Error: KFF index is inconsistent with file content")?;
            reader.index.push(ckffindex_pair {
                section_type,
                section_pos,
            });
        }
        first_index = u64::from_be_bytes(reader.read_fixed()?);
    }

    reader.index.sort_by_key(|entry| entry.section_pos);
    for entry in reader.index.clone() {
        reader.seek_to(entry.section_pos)?;
        if reader.read_fixed::<1>().ok() != Some([entry.section_type]) {
            return Err("Error: KFF index is inconsistent with file content".to_string());
        }
    }

    let mut boundaries: Vec<_> = seen_index_offsets.into_iter().collect();
    boundaries.extend(reader.index.iter().map(|entry| entry.section_pos));
    boundaries.push(footer_start);
    boundaries.sort_unstable();
    for entry in reader.index.clone() {
        reader.seek_to(entry.section_pos + 1)?;
        match entry.section_type {
            b'i' => {}
            b'v' => ckffinfo_reader_read_variable_section(&mut reader)?,
            b'r' => {
                ckffinfo_reader_read_raw_section(&mut reader)?;
                let scope = reader.kff_file_struct.scopes.last().unwrap();
                if scope.max_in_block == 1 {
                    let section = scope.data_sections.last().unwrap();
                    let boundary = boundaries
                        .get(boundaries.partition_point(|&pos| pos <= entry.section_pos))
                        .copied()
                        .ok_or("unexpected EOF")?;
                    scope
                        .kmer_size
                        .div_ceil(4)
                        .checked_add(scope.data_size)
                        .and_then(|record_size| record_size.checked_mul(section.nb_blocks))
                        .and_then(|bytes| section.data_start_pos.checked_add(bytes))
                        .filter(|&end| end <= boundary)
                        .ok_or("Error: truncated KFF raw section")?;
                }
            }
            b'm' => ckffinfo_reader_read_minimizer_section(&mut reader)?,
            kind => {
                return Err(format!(
                    "Error: unsupported section type ({}), file {path}",
                    kind as char
                ))
            }
        }
    }
    if reader
        .kff_file_struct
        .scopes
        .last()
        .is_some_and(|scope| scope.data_sections.is_empty())
    {
        reader.kff_file_struct.scopes.pop();
    }
    Ok(reader)
}

#[doc = "Original function: CKFFInfoReader::ReadVariableSection (KMC/kmc_tools/kff_info_reader.cpp:204)"]
pub fn ckffinfo_reader_read_variable_section(reader: &mut ckffinfo_reader) -> Result<(), String> {
    let nb_vars = u64::from_be_bytes(reader.read_fixed()?);
    let mut section = ckffvariables::default();
    for _ in 0..nb_vars {
        let var_name = ckffinfo_reader_read_var_name(reader)?;
        let val = u64::from_be_bytes(reader.read_fixed()?);
        match var_name.as_str() {
            "k" => section.kmer_size = val,
            "max" => section.max_in_block = val,
            "data_size" => section.data_size = val,
            "m" => section.minimizer_size = val,
            "ordered" => section.ordered = val != 0,
            _ => {}
        }
    }
    if reader
        .kff_file_struct
        .scopes
        .last()
        .is_some_and(|scope| scope.data_sections.is_empty())
    {
        reader.kff_file_struct.scopes.pop();
    }
    reader.kff_file_struct.scopes.push(section);
    Ok(())
}

#[doc = "Original function: CKFFInfoReader::ReadRawSection (KMC/kmc_tools/kff_info_reader.cpp:236)"]
pub fn ckffinfo_reader_read_raw_section(reader: &mut ckffinfo_reader) -> Result<(), String> {
    let scope = reader
        .kff_file_struct
        .scopes
        .last()
        .ok_or_else(|| "Error: raw section declared without variable section".to_string())?;
    if scope.kmer_size == u64::MAX {
        return Err("Error: `k` variable was not defined for raw section".to_string());
    }
    if scope.max_in_block == u64::MAX {
        return Err("Error: `max` variable was not defined for raw section".to_string());
    }
    if scope.data_size == u64::MAX {
        return Err("Error: `data_size` variable was not defined for raw section".to_string());
    }
    let nb_blocks = u64::from_be_bytes(reader.read_fixed()?);
    reader
        .kff_file_struct
        .scopes
        .last_mut()
        .unwrap()
        .data_sections
        .push(ckffdata_section {
            type_: KFFDataSectionType::RAW,
            nb_blocks,
            minimizer: Vec::new(),
            data_start_pos: reader.pos,
        });
    Ok(())
}

#[doc = "Original function: CKFFInfoReader::ReadMinimizerSection (KMC/kmc_tools/kff_info_reader.cpp:264)"]
pub fn ckffinfo_reader_read_minimizer_section(reader: &mut ckffinfo_reader) -> Result<(), String> {
    let scope =
        reader.kff_file_struct.scopes.last().ok_or_else(|| {
            "Error: minimizer section declared without variable section".to_string()
        })?;
    if scope.kmer_size == u64::MAX {
        return Err("Error: `k` variable was not defined for minimizer section".to_string());
    }
    if scope.max_in_block == u64::MAX {
        return Err("Error: `max` variable was not defined for minimizer section".to_string());
    }
    if scope.data_size == u64::MAX {
        return Err(
            "Error: `data_size` variable was not defined for minimizer section".to_string(),
        );
    }
    if scope.minimizer_size == u64::MAX {
        return Err("Error: `m` variable was not defined for minimizer section".to_string());
    }
    let minimizer_bytes =
        usize::try_from(scope.minimizer_size.div_ceil(4)).map_err(|_| "unexpected EOF")?;
    let file_size = reader
        .file
        .as_ref()
        .ok_or("unexpected EOF")?
        .get_ref()
        .metadata()
        .map_err(|_| "unexpected EOF")?
        .len();
    let remaining = file_size.saturating_sub(reader.pos);
    if (minimizer_bytes as u64).saturating_add(8) > remaining {
        return Err("unexpected EOF".to_string());
    }
    let mut minimizer = Vec::new();
    minimizer
        .try_reserve_exact(minimizer_bytes)
        .map_err(|_| "unexpected EOF")?;
    minimizer.resize(minimizer_bytes, 0);
    reader.read_into(&mut minimizer)?;
    let nb_blocks = u64::from_be_bytes(reader.read_fixed()?);
    reader
        .kff_file_struct
        .scopes
        .last_mut()
        .unwrap()
        .data_sections
        .push(ckffdata_section {
            type_: KFFDataSectionType::MINIMIZER,
            nb_blocks,
            minimizer,
            data_start_pos: reader.pos,
        });
    Ok(())
}

#[doc = "Original function: CKFFInfoReader::~CKFFInfoReader (KMC/kmc_tools/kff_info_reader.cpp:300)"]
pub fn ckffinfo_reader_destructor_ckffinfo_reader(_reader: ckffinfo_reader) {}

fn dump_kmc2_packed_bundles<const WORDS: usize>(
    reader: &mut kmc2_packed_merge<WORDS>,
    dumps: &mut [cdump_writer_for_transform],
    histograms: &mut [chistogram_writer_for_transform],
    counter_size: u32,
    progress: &mut cpercent_progress,
    progress_id: u32,
) -> Result<(), String> {
    let kmer_len = reader.kmer_len;
    let bundle_size = reader.output.size as u32;
    let mut output = std::mem::take(&mut reader.output);
    let merge = &mut reader.merge;
    let (send_bundle, bundles) = std::sync::mpsc::sync_channel(2);
    let (recycle_bundle, recycled) = std::sync::mpsc::sync_channel(2);
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .spawn_scoped(scope, move || {
                while merge.next_bundle(&mut output) {
                    if send_bundle.send(output).is_err() {
                        return;
                    }
                    output = recycled
                        .try_recv()
                        .unwrap_or_else(|_| cbundle_data_with_capacity(bundle_size));
                }
            })
            .map_err(|error| format!("Error: cannot start database merge parent: {error}"))?;

        for bundle in bundles {
            cpercent_progress_update_item_d6753dff(progress, progress_id, bundle.insert_pos as u32);
            for item in &bundle.kmers_with_counters[..bundle.insert_pos] {
                for histogram in &mut *histograms {
                    chistogram_writer_for_transform_put_counter(histogram, item.counter);
                }
                for dump in &mut *dumps {
                    cdump_writer_base_process_record(
                        &mut dump.base,
                        item.counter,
                        counter_size,
                        |writer| {
                            item.kmer.append(kmer_len, &mut writer.buf);
                        },
                    )?;
                }
            }
            let _ = recycle_bundle.try_send(bundle);
        }
        cpercent_progress_complete(progress, progress_id);
        Ok(())
    })
}

#[doc = "Original function: ProcessTransformOper (KMC/kmc_tools/kmc_tools.cpp:41)"]
pub fn process_transform_oper(config: &cconfig, open_mode: KmerDBOpenMode) -> Result<(), String> {
    let input = config
        .input_desc
        .first()
        .ok_or_else(|| "Error: missing input database descriptor".to_string())?;
    let header = config
        .headers
        .first()
        .ok_or_else(|| "Error: missing input database header".to_string())?;
    let mut percent_progress = config.percent_progress.clone();
    let mut db = db_reader_factory(header, input, &mut percent_progress, open_mode)?;
    let mut dump_writers: Vec<cdump_writer_for_transform> = Vec::new();
    let mut histogram_writers: Vec<chistogram_writer_for_transform> = Vec::new();
    let mut db_writers: Vec<cdb_writer_0a2b36d3> = Vec::new();
    let mut db_bundles: Vec<cbundle_27145af4> = Vec::new();
    for desc in &config.transform_output_desc {
        match desc.op_type {
            TransformOpType::Dump => {
                let mut writer =
                    cdump_writer_for_transform_cdump_writer_for_transform(desc, header);
                cdump_writer_for_transform_init(&mut writer)?;
                dump_writers.push(writer);
            }
            TransformOpType::Histogram => {
                let mut writer =
                    chistogram_writer_for_transform_chistogram_writer_for_transform(desc);
                chistogram_writer_for_transform_init(&mut writer);
                histogram_writers.push(writer);
            }
            TransformOpType::Compact
            | TransformOpType::Reduce
            | TransformOpType::Sort
            | TransformOpType::SetCounts => {
                let output_desc = coutput_desc {
                    file_src: desc.file_src.clone(),
                    cutoff_min: desc.cutoff_min,
                    cutoff_max: desc.cutoff_max,
                    counter_max: desc.counter_max,
                    counter_value: desc.counter_value,
                    encoding: desc.encoding,
                    output_type: desc.output_type,
                };
                let mut writer = db_writer_factory(&output_desc, &config.headers)?;
                cdb_writer_0a2b36d3_multi_optput_init(&mut writer)?;
                db_writers.push(writer);
                db_bundles.push(cbundle_cbundle(256));
            }
        }
    }

    if open_mode == KmerDBOpenMode::CountersOnly {
        let mut counter = 0u32;
        loop {
            let have_counter = match &mut db {
                db_reader_factory_result::Kmc1(reader) => ckmc1_db_reader_cbf37d2f_next_counter(
                    reader,
                    &mut counter,
                    &mut percent_progress,
                ),
                db_reader_factory_result::Kmc2(reader) => {
                    ckmc2_db_reader_next_counter(reader, &mut counter, &mut percent_progress)
                }
                db_reader_factory_result::Kff(reader) => {
                    ckffdb_reader_next_counter(reader, &mut counter, &mut percent_progress)
                }
            };
            if !have_counter {
                break;
            }
            for writer in &mut histogram_writers {
                chistogram_writer_for_transform_put_counter(writer, counter);
            }
        }
    } else if open_mode == KmerDBOpenMode::Sequential {
        let mut kmer = String::new();
        let mut counter = 0u32;
        loop {
            let have_kmer = match &mut db {
                db_reader_factory_result::Kmc1(reader) => {
                    ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
                        reader,
                        &mut kmer,
                        &mut counter,
                        &mut percent_progress,
                    )
                }
                db_reader_factory_result::Kmc2(reader) => ckmc2_db_reader_next_kmer_sequential(
                    reader,
                    &mut kmer,
                    &mut counter,
                    &mut percent_progress,
                ),
                db_reader_factory_result::Kff(reader) => ckffdb_reader_next_kmer_sequential(
                    reader,
                    &mut kmer,
                    &mut counter,
                    &mut percent_progress,
                ),
            };
            if !have_kmer {
                break;
            }
            for writer in &mut histogram_writers {
                chistogram_writer_for_transform_put_counter(writer, counter);
            }
            for writer in &mut dump_writers {
                cdump_writer_for_transform_put_kmer(writer, &kmer, counter, header.counter_size)?;
            }
        }
    } else {
        let packed = match &mut db {
            db_reader_factory_result::Kmc2(reader) if db_writers.is_empty() => reader
                .sorted
                .as_mut()
                .and_then(|sorted| sorted.merge.as_mut())
                .map(|merge| (merge, reader.progress_id)),
            _ => None,
        };
        if let Some((merge, progress_id)) = packed {
            match merge {
                kmc2_sorted_merge::Short(merge) => dump_kmc2_packed_bundles(
                    merge,
                    &mut dump_writers,
                    &mut histogram_writers,
                    header.counter_size,
                    &mut percent_progress,
                    progress_id,
                ),
                kmc2_sorted_merge::Wide(merge) => dump_kmc2_packed_bundles(
                    merge,
                    &mut dump_writers,
                    &mut histogram_writers,
                    header.counter_size,
                    &mut percent_progress,
                    progress_id,
                ),
            }?;
        } else {
            let mut tmp_bundle = cbundle_cbundle(4096);
            loop {
                match &mut db {
                    db_reader_factory_result::Kmc1(reader) => ckmc1_db_reader_cbf37d2f_next_bundle(
                        reader,
                        &mut tmp_bundle,
                        &mut percent_progress,
                    ),
                    db_reader_factory_result::Kmc2(reader) => {
                        ckmc2_db_reader_next_bundle(reader, &mut tmp_bundle, &mut percent_progress)
                    }
                    db_reader_factory_result::Kff(reader) => {
                        ckffdb_reader_next_bundle(reader, &mut tmp_bundle, &mut percent_progress)
                    }
                }
                if cbundle_empty(&tmp_bundle) {
                    break;
                }
                while !cbundle_empty(&tmp_bundle) {
                    let kmer = cbundle_top_kmer(&tmp_bundle).unwrap_or_default();
                    let counter = cbundle_top_counter(&tmp_bundle).unwrap_or_default();
                    for writer in &mut histogram_writers {
                        chistogram_writer_for_transform_put_counter(writer, counter);
                    }
                    for writer in &mut dump_writers {
                        cdump_writer_for_transform_put_kmer(
                            writer,
                            kmer,
                            counter,
                            header.counter_size,
                        )?;
                    }
                    for i in 0..db_bundles.len() {
                        cbundle_insert(&mut db_bundles[i], kmer.to_owned(), counter);
                        if cbundle_full(&db_bundles[i]) {
                            cdb_writer_0a2b36d3_multi_optput_add_result_part_bundle(
                                &mut db_writers[i],
                                &mut db_bundles[i],
                            )?;
                        }
                    }
                    cbundle_pop(&mut tmp_bundle);
                }
            }
        }
    }

    if let Some(error) = database_read_error(&db) {
        return Err(error);
    }
    for mut writer in dump_writers {
        cdump_writer_for_transform_finish(&mut writer)?;
    }
    for mut writer in histogram_writers {
        chistogram_writer_for_transform_finish(&mut writer)?;
    }
    for (mut writer, mut bundle) in db_writers.into_iter().zip(db_bundles) {
        if !cbundle_empty(&bundle) {
            cdb_writer_0a2b36d3_multi_optput_add_result_part_bundle(&mut writer, &mut bundle)?;
        }
        cdb_writer_0a2b36d3_multi_optput_finish(&mut writer)?;
    }
    Ok(())
}

#[doc = "Original function: info (KMC/kmc_tools/kmc_tools.cpp:139)"]
pub fn info(config: &cconfig) -> Result<String, String> {
    let header = config
        .headers
        .first()
        .ok_or_else(|| "Error: missing input database header".to_string())?;
    if header.kmer_file_type == KmerFileType::Kff1 {
        let mut out = format!(
            "This is KFF file, summary:\ncanonical         :  {}\nall k-mers unique :  {}\n",
            if header.kff_file_struct.both_strands {
                "yes"
            } else {
                "no"
            },
            if header.kff_file_struct.all_unique != 0 {
                "yes"
            } else {
                "no"
            }
        );
        out.push_str("symbols encoding:\n");
        out.push_str(&format!(
            "\tA: {}\n\tC: {}\n\tG: {}\n\tT: {}\n",
            (header.kff_file_struct.encoding >> 6) & 3,
            (header.kff_file_struct.encoding >> 4) & 3,
            (header.kff_file_struct.encoding >> 2) & 3,
            header.kff_file_struct.encoding & 3
        ));
        for scope in &header.kff_file_struct.scopes {
            out.push_str(&format!("k             :  {}\n", scope.kmer_size));
            out.push_str(&format!("data_size     :  {}\n", scope.data_size));
            out.push_str(&format!("max           :  {}\n", scope.max_in_block));
            if scope.minimizer_size != u64::MAX {
                out.push_str(&format!("m             :  {}\n", scope.minimizer_size));
            }
            let _ = writeln!(std::io::stderr().lock(), "footer values:");
            let mut footer_values: Vec<_> = header.kff_file_struct.footer.iter().collect();
            footer_values.sort_unstable_by_key(|&(key, _)| key);
            for (key, value) in footer_values {
                let _ = writeln!(std::io::stderr().lock(), "\t{key}      :  {value}");
            }
            out.push_str("Data sections:\n");
            let mut tot_nb_blocks = 0u64;
            for section in &scope.data_sections {
                let type_ = match section.type_ {
                    KFFDataSectionType::RAW => "raw",
                    KFFDataSectionType::MINIMIZER => "minimizer",
                };
                out.push_str(&format!("\ttype            :  {}\n", type_));
                out.push_str(&format!(
                    "\tdata_start      :  {}\n",
                    section.data_start_pos
                ));
                out.push_str(&format!("\tnb_blocks       :  {}\n", section.nb_blocks));
                tot_nb_blocks = tot_nb_blocks.wrapping_add(section.nb_blocks);
                out.push_str("\tminimizer (HEX) :  ");
                for x in &section.minimizer {
                    out.push_str(&format!("{:x} ", x));
                }
                out.push('\n');
            }
            out.push_str(&format!("tot_nb_blocks :  {}\n", tot_nb_blocks));
        }
        return Ok(out);
    }
    Ok(format!(
        "k                 :  {}\ntotal k-mers      :  {}\ncutoff max        :  {}\ncutoff min        :  {}\ncounter size      :  {} bytes\nmode              :  {}\nboth strands      :  {}\ndatabase format   :  {}\nsignature length  :  {}\nnumber of bins    :  {}\nlut_prefix_len    :  {}\n",
        header.kmer_len,
        header.total_kmers,
        header.max_count,
        header.min_count,
        header.counter_size,
        if header.mode != 0 { "quality-aware counters" } else { "occurrence counters" },
        if header.both_strands { "yes" } else { "no" },
        if header.kmer_file_type == KmerFileType::Kmc2 { "KMC2.x" } else { "KMC1.x" },
        header.signature_len,
        header.no_of_bins,
        header.lut_prefix_len
    ))
}

#[doc = "Original function: filter (KMC/kmc_tools/kmc_tools.cpp:226)"]
pub fn filter(config: &mut cconfig) -> Result<bool, String> {
    let filtering_params = &mut config.filtering_params;
    let mut avaiable_threads = config.avaiable_threads.clamp(1, 1024) as i32;
    filtering_params.n_readers = std::cmp::max(1, avaiable_threads / 2) as u32;
    let mut gz_bz2 = false;
    let mut file_sizes = Vec::new();
    for path in &filtering_params.input_srcs {
        if path.ends_with(".gz") || path.ends_with(".bz2") {
            gz_bz2 = true;
        }
        let metadata =
            std::fs::metadata(path).map_err(|_| format!("Error: cannot open file: {path}"))?;
        file_sizes.push(metadata.len());
    }
    if gz_bz2 {
        file_sizes.sort_by(|a, b| b.cmp(a));
        let file_size_threshold = file_sizes.first().copied().unwrap_or(0).saturating_mul(5) / 100;
        let n_allowed_files = file_sizes
            .iter()
            .filter(|size| **size > file_size_threshold)
            .count() as i32;
        filtering_params.n_readers =
            n_allowed_files.clamp(1, std::cmp::max(1, avaiable_threads / 2)) as u32;
    } else {
        filtering_params.n_readers = 1;
    }
    avaiable_threads -= filtering_params.n_readers as i32;
    filtering_params.n_filters = std::cmp::max(1, avaiable_threads) as u32;
    filtering_params.fastq_buffer_size = 1 << 25;
    filtering_params.mem_part_pmm_fastq_reader =
        filtering_params.fastq_buffer_size as i64 + (1 << 16);
    filtering_params.mem_tot_pmm_fastq_reader =
        filtering_params.mem_part_pmm_fastq_reader * (filtering_params.n_readers as i64 + 48);
    filtering_params.mem_part_pmm_fastq_filter = filtering_params.mem_part_pmm_fastq_reader;
    filtering_params.mem_tot_pmm_fastq_filter =
        filtering_params.mem_part_pmm_fastq_filter * (filtering_params.n_filters as i64 + 48);
    if let Some(header) = config.headers.first() {
        filtering_params.kmer_len = header.kmer_len;
    }
    if config.headers.is_empty()
        || config.input_desc.is_empty()
        || filtering_params.output_src.is_empty()
    {
        return Ok(true);
    }
    let filtering_params_snapshot = filtering_params.clone();
    let header = config
        .headers
        .first()
        .ok_or_else(|| "Error: missing input database header".to_string())?;
    let input_desc = config
        .input_desc
        .first()
        .ok_or_else(|| "Error: missing input database descriptor".to_string())?;
    let mut kmc_api = ckff_and_kmcrandom_access::default();
    if header.kmer_file_type == KmerFileType::Kff1 {
        ckff_and_kmcrandom_access_open_kff(
            &mut kmc_api,
            header,
            input_desc,
            &mut config.percent_progress,
        )?;
    } else if !ckff_and_kmcrandom_access_open_kmc(&mut kmc_api, &input_desc.file_src) {
        return Err(format!(
            "Error: cannot open: {} by KMC API\n",
            input_desc.file_src
        ));
    }
    // Intersect both bounds together. The public setters reject disjoint
    // ranges individually, leaving the old limits active. An empty intersection
    // instead matches no counters, while still allowing reads with zero hits.
    let file = &mut kmc_api.kmc_file;
    file.min_count = file.min_count.max(input_desc.cutoff_min);
    if input_desc.cutoff_max != 0 {
        file.max_count = file.max_count.min(input_desc.cutoff_max);
    }

    let output_path = &filtering_params_snapshot.output_src;
    let destination =
        replacement_destination(std::path::Path::new(output_path)).map_err(|e| e.to_string())?;
    // Keep an input readable when the caller uses its path for the output.
    // Publish the replacement only when every file has been read successfully.
    let directory = destination
        .parent()
        .unwrap_or_else(|| std::path::Path::new("."));
    let (temporary, file) = {
        static NEXT_FILTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        loop {
            let number = NEXT_FILTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let name = directory.join(format!(".kmc-filter-{}-{number}", std::process::id()));
            match File::options().write(true).create_new(true).open(&name) {
                Ok(file) => break (name, file),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(_) => return Err(format!("cannot open file :{output_path}")),
            }
        }
    };
    let result = filter_run_workers(&filtering_params_snapshot, kmc_api, file);
    let result = result.and_then(|_| {
        std::fs::rename(&temporary, destination)
            .map_err(|_| format!("cannot open file :{output_path}"))
    });
    if result.is_err() {
        let _ = std::fs::remove_file(temporary);
    }
    result?;

    Ok(true)
}

fn filter_run_workers(
    params: &cfiltering_params,
    kmc_api: ckff_and_kmcrandom_access,
    file: File,
) -> Result<(), String> {
    use std::sync::mpsc::sync_channel;

    let files = Mutex::new(cinput_files_queue_cinput_files_queue(&params.input_srcs));
    let error = Mutex::new(None);
    let kmc_api = Arc::new(kmc_api);
    // Senders release a part to a waiting consumer before producing another.
    // Dropping the last sender is CPartQueue::mark_completed for the channel.
    let (input_parts, part_reader) = sync_channel(0);
    let part_reader = Arc::new(Mutex::new(part_reader));
    let (filtered_parts, part_writer) = sync_channel(0);
    std::thread::scope(|scope| -> Result<(), String> {
        let error = &error;
        std::thread::Builder::new()
            .spawn_scoped(scope, move || {
                let result = cwfastq_writer_operator_stream(file, &part_writer, &params.output_src);
                filter_record_worker_error(error, result);
            })
            .map_err(|error| format!("Error: cannot start filter writer: {error}"))?;

        for _ in 0..params.n_filters {
            let input = Arc::clone(&part_reader);
            let output = filtered_parts.clone();
            let api = Arc::clone(&kmc_api);
            std::thread::Builder::new()
                .spawn_scoped(scope, move || {
                    let result =
                        cwfastq_filter_operator_stream(params, api, &input, &output, error);
                    filter_record_worker_error(error, result);
                })
                .map_err(|error| format!("Error: cannot start filter worker: {error}"))?;
        }
        drop(part_reader);
        drop(filtered_parts);

        // A set of empty compressed files has zero qualifying files in the
        // sizing heuristic. Read it once so format and I/O checks still run.
        for _ in 0..params.n_readers.max(1) {
            let files = &files;
            let output = input_parts.clone();
            std::thread::Builder::new()
                .spawn_scoped(scope, move || {
                    let result = cwfastq_reader_operator_stream(params, files, &output, error);
                    filter_record_worker_error(error, result);
                })
                .map_err(|error| format!("Error: cannot start filter reader: {error}"))?;
        }
        drop(input_parts);
        Ok(())
    })?;
    match error.into_inner().unwrap() {
        Some(error) => Err(error),
        None => Ok(()),
    }
}

fn filter_record_worker_error(error: &Mutex<Option<String>>, result: Result<(), String>) {
    if let Err(message) = result {
        error.lock().unwrap().get_or_insert(message);
    }
}

#[doc = "Original function: CWFastqReader::operator() (KMC/kmc_tools/fastq_reader.cpp:313)"]
fn cwfastq_reader_operator_stream(
    params: &cfiltering_params,
    files: &Mutex<cinput_files_queue>,
    output: &std::sync::mpsc::SyncSender<Vec<u8>>,
    error: &Mutex<Option<String>>,
) -> Result<(), String> {
    let mut reader = cwfastq_reader_with_input_files(params, Vec::new());
    cwfastq_reader_consume_parts(
        &mut reader,
        || {
            if error.lock().unwrap().is_some() {
                return None;
            }
            cinput_files_queue_pop(&mut files.lock().unwrap())
        },
        |part| {
            if error.lock().unwrap().is_some() {
                return Err("Filter stopped".to_string());
            }
            cpart_queue_push_stream(output, part)
        },
    )?;
    if reader.errors.is_empty() {
        Ok(())
    } else {
        Err(reader.errors.join(""))
    }
}

#[doc = "Original function: CWFastqFilter::operator() (KMC/kmc_tools/fastq_filter.cpp:96)"]
fn cwfastq_filter_operator_stream(
    params: &cfiltering_params,
    api: Arc<ckff_and_kmcrandom_access>,
    input: &Mutex<std::sync::mpsc::Receiver<Vec<u8>>>,
    output: &std::sync::mpsc::SyncSender<Vec<u8>>,
    error: &Mutex<Option<String>>,
) -> Result<(), String> {
    let mut filter = cfastq_filter_cfastq_filter(params, Vec::new(), HashMap::new());
    filter.kmc_api = Some(api);
    let mut parts = std::iter::from_fn(|| {
        if error.lock().unwrap().is_some() {
            return None;
        }
        cpart_queue_pop_stream(&input.lock().unwrap())
    })
    .peekable();
    if parts.peek().is_none() {
        return Ok(());
    }
    cfastq_filter_dispatch(&mut filter, |filter| {
        cfastq_filter_process_impl_stream(filter, &mut parts, |part| {
            cpart_queue_push_stream(output, part)
        })
    })?;
    // The HardMask FASTA-to-FASTQ dispatch is a no-op for direct callers.
    parts.for_each(drop);
    Ok(())
}

#[doc = "Original function: CWFastqWriter::operator() (KMC/kmc_tools/fastq_writer.cpp:63)"]
fn cwfastq_writer_operator_stream(
    file: File,
    input: &std::sync::mpsc::Receiver<Vec<u8>>,
    path: &str,
) -> Result<(), String> {
    cfastq_writer_process_stream(file, input, path)
}

#[doc = "Original function: CFastqWriter::Process (KMC/kmc_tools/fastq_writer.cpp:29)"]
fn cfastq_writer_process_stream(
    file: File,
    input: &std::sync::mpsc::Receiver<Vec<u8>>,
    path: &str,
) -> Result<(), String> {
    let mut output = BufWriter::new(file);
    let parts = std::iter::from_fn(|| cpart_queue_pop_stream(input));
    cfastq_writer_write_parts(&mut output, parts, path)?;
    output
        .flush()
        .map_err(|_| format!("Error while writing to {path}\n"))
}

#[doc = "Original function: CPartQueue::push (KMC/kmc_tools/queues.h:375)"]
fn cpart_queue_push_stream(
    queue: &std::sync::mpsc::SyncSender<Vec<u8>>,
    part: Vec<u8>,
) -> Result<(), String> {
    queue.send(part).map_err(|_| "Filter stopped".to_string())
}

#[doc = "Original function: CPartQueue::pop (KMC/kmc_tools/queues.h:384)"]
fn cpart_queue_pop_stream(queue: &std::sync::mpsc::Receiver<Vec<u8>>) -> Option<Vec<u8>> {
    queue.recv().ok()
}

#[doc = "Original function: simple_set (KMC/kmc_tools/kmc_tools.cpp:345)"]
pub fn simple_set(config: &cconfig) -> Result<bool, String> {
    if config.input_desc.len() < 2 || config.headers.len() < 2 {
        return Err("Error: simple operation requires two input databases".to_string());
    }
    if config.simple_output_desc.is_empty() {
        return Err("Error: missing simple operation output descriptor".to_string());
    }
    let mut progress = config.percent_progress.clone();
    let mut input1 = cbundle_cbundle(BUNDLE_CAPACITY);
    let mut input2 = cbundle_cbundle(BUNDLE_CAPACITY);
    for (i, input) in [&mut input1, &mut input2].into_iter().enumerate() {
        input.input = Some(Box::new(cinput::Database(db_reader_factory(
            &config.headers[i],
            &config.input_desc[i],
            &mut progress,
            KmerDBOpenMode::Sorted,
        )?)));
    }

    let mut writers = Vec::new();
    let mut output_bundles = Vec::new();
    for desc in &config.simple_output_desc {
        let output_desc = coutput_desc {
            file_src: desc.file_src.clone(),
            cutoff_min: desc.cutoff_min,
            cutoff_max: desc.cutoff_max,
            counter_max: desc.counter_max,
            counter_value: desc.counter_value,
            encoding: desc.encoding,
            output_type: desc.output_type,
        };
        let mut writer = db_writer_factory(&output_desc, &config.headers)?;
        cdb_writer_0a2b36d3_multi_optput_init(&mut writer)?;
        writers.push(writer);
        output_bundles.push(coutput_bundle_coutput_bundle(
            desc.op_type,
            desc.counter_op,
            BUNDLE_CAPACITY,
        ));
    }
    let mut operation = csimple_operation_csimple_operation(input1, input2, output_bundles);
    csimple_operation_process(&mut operation, &mut writers, &mut progress)?;
    for writer in &mut writers {
        cdb_writer_0a2b36d3_multi_optput_finish(writer)?;
    }
    Ok(true)
}

#[doc = "Original function: complex (KMC/kmc_tools/kmc_tools.cpp:380)"]
pub fn complex(config: &cconfig) -> Result<bool, String> {
    let expression_root = cparameters_parser_get_expression_root(config)?;
    let mut progress = config.percent_progress.clone();
    let mut bundle = cexpression_node_get_execution_root(&expression_root, config, &mut progress)?;
    cexpression_node_destructor_cexpression_node(expression_root);
    let mut writer = db_writer_factory(&config.output_desc, &config.headers)?;
    cdb_writer_0a2b36d3_process(&mut writer, &mut bundle, &mut progress)?;
    Ok(true)
}

#[doc = "Original function: CParametersParser::GetExpressionRoot (KMC/kmc_tools/parameters_parser.h:54)"]
fn cparameters_parser_get_expression_root(config: &cconfig) -> Result<cexpression_node, String> {
    cparser_get_expression_root(&config.complex_tokens, &config.complex_input)
}

#[doc = "Original function: CParser::GetExpressionRoot (KMC/kmc_tools/parser.h:57)"]
fn cparser_get_expression_root(
    tokens: &[Token],
    input: &HashMap<String, u32>,
) -> Result<cexpression_node, String> {
    let mut parser = coutput_parser_coutput_parser(tokens.to_vec(), input.clone());
    coutput_parser_parse(&mut parser)
}

#[doc = "Original function: check (KMC/kmc_tools/kmc_tools.cpp:392)"]
pub fn check(config: &cconfig) -> Result<bool, String> {
    let header = config
        .headers
        .first()
        .ok_or_else(|| "Error: missing input database header".to_string())?;
    let input = config
        .input_desc
        .first()
        .ok_or_else(|| "Error: missing input database descriptor".to_string())?;
    let kmer = &config.check_params.kmer;
    if kmer.len() != header.kmer_len as usize {
        return Err("Error: invalid k-mer length\n".to_string());
    }
    if !kmer
        .bytes()
        .all(|c| matches!(c, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't'))
    {
        return Err("Error: invalid k-mer format\n".to_string());
    }

    match header.kmer_file_type {
        KmerFileType::Kmc1 | KmerFileType::Kmc2 => {
            let checker = ckmer_check_ckmer_check(header, input)?;
            let counter = ckmer_check_check_kmer_0887559b(&checker, config)?;
            writeln!(std::io::stdout().lock(), "{counter}").map_err(|e| e.to_string())?;
            Ok(true)
        }
        KmerFileType::Kff1 => {
            let checker = ckmer_check_kff_ckmer_check_kff(header, input);
            let counters = ckmer_check_kff_check_kmer(&checker, config)?;
            for counter in counters {
                writeln!(std::io::stdout().lock(), "{counter}").map_err(|e| e.to_string())?;
            }
            Ok(true)
        }
    }
}

#[doc = "Original function: compare branch of CTools::Process (KMC/kmc_tools/kmc_tools.cpp:504)"]
pub fn compare(config: &cconfig) -> Result<bool, String> {
    if config.input_desc.len() < 2 || config.headers.len() < 2 {
        return Err("Error: compare operation requires two input databases".to_string());
    }
    let mut progress = config.percent_progress.clone();
    let mut input1 = cbundle_cbundle(BUNDLE_CAPACITY);
    let mut input2 = cbundle_cbundle(BUNDLE_CAPACITY);
    for (i, input) in [&mut input1, &mut input2].into_iter().enumerate() {
        input.input = Some(Box::new(cinput::Database(db_reader_factory(
            &config.headers[i],
            &config.input_desc[i],
            &mut progress,
            KmerDBOpenMode::Sorted,
        )?)));
    }
    let mut comparer = ccomparer_ccomparer(input1, input2);
    let res = ccomparer_equals(&mut comparer, &mut progress);
    if let Some(error) =
        cbundle_read_error(&comparer.input1).or_else(|| cbundle_read_error(&comparer.input2))
    {
        return Err(error);
    }
    if res {
        writeln!(std::io::stdout().lock(), "DB Equals").map_err(|e| e.to_string())?;
    } else {
        writeln!(std::io::stdout().lock(), "DB Differs").map_err(|e| e.to_string())?;
    }
    Ok(res)
}

#[doc = "Original function: transform (KMC/kmc_tools/kmc_tools.cpp:415)"]
pub fn transform(config: &mut cconfig) -> Result<Option<KmerDBOpenMode>, String> {
    if config
        .headers
        .first()
        .is_some_and(|header| header.kmer_file_type == KmerFileType::Kmc1)
    {
        config.transform_output_desc.retain(|desc| {
            let keep = desc.op_type != TransformOpType::Sort;
            if !keep {
                let _ = writeln!(std::io::stderr().lock(),
                    "Warning: input database is already sorted. Each sort operation will be omitted"
                );
            }
            keep
        });
    }
    if config.transform_output_desc.is_empty() {
        return Ok(None);
    }
    let mut kmers_needed = false;
    let mut sort_needed = false;
    for desc in &config.transform_output_desc {
        match desc.op_type {
            TransformOpType::Reduce
            | TransformOpType::Compact
            | TransformOpType::Sort
            | TransformOpType::SetCounts => {
                kmers_needed = true;
                sort_needed = true;
                break;
            }
            TransformOpType::Dump => {
                kmers_needed = true;
                sort_needed |= desc.sorted_output;
            }
            TransformOpType::Histogram => {}
        }
    }
    let open_mode = if !kmers_needed {
        KmerDBOpenMode::CountersOnly
    } else if sort_needed {
        KmerDBOpenMode::Sorted
    } else {
        KmerDBOpenMode::Sequential
    };
    process_transform_oper(config, open_mode)?;
    Ok(Some(open_mode))
}

#[doc = "Original function: CTools (KMC/kmc_tools/kmc_tools.cpp:488)"]
pub fn ctools_fe61baa0(parser: &cparameters_parser) -> cconfig {
    parser.config.clone()
}

#[doc = "Original function: Process (KMC/kmc_tools/kmc_tools.cpp:493)"]
pub fn process(config: &mut cconfig) -> Result<bool, String> {
    match config.mode {
        CConfigMode::Filter => filter(config),
        CConfigMode::Info => {
            std::io::stdout()
                .lock()
                .write_all(info(config)?.as_bytes())
                .map_err(|e| e.to_string())?;
            Ok(true)
        }
        CConfigMode::Compare => compare(config),
        CConfigMode::Transform => transform(config).map(|mode| mode.is_some()),
        CConfigMode::SimpleSet => simple_set(config),
        CConfigMode::Check => check(config),
        CConfigMode::Complex => complex(config),
        CConfigMode::Undefined => Err("Error: unknown mode\n".to_string()),
    }
}

#[doc = "Original function: CApplication (KMC/kmc_tools/kmc_tools.cpp:564)"]
pub fn capplication_e0bab320(config: cconfig, size: u32) -> capplication {
    let size = size.clamp(1, 8);
    if size == 1 {
        return capplication_2aea5b41(config);
    }
    let is_selected = config.kmer_len <= size * 32 && config.kmer_len > (size - 1) * 32;
    capplication {
        app_1: if size > 1 {
            Some(Box::new(capplication_e0bab320(config.clone(), size - 1)))
        } else {
            None
        },
        tools: if is_selected {
            Some(ctools::default())
        } else {
            None
        },
        config,
        is_selected,
    }
}

#[doc = "Original function: ~CApplication (KMC/kmc_tools/kmc_tools.cpp:580)"]
pub fn destructor_capplication(_app: capplication) {}

#[doc = "Original function: Process (KMC/kmc_tools/kmc_tools.cpp:587)"]
pub fn process_1004c22d(app: &mut capplication) -> Result<bool, String> {
    if app.app_1.is_none() {
        return process_a3798a96(app);
    }
    if app.is_selected {
        process(&mut app.config)
    } else if let Some(child) = app.app_1.as_deref_mut() {
        process_1004c22d(child)
    } else {
        Ok(false)
    }
}

#[doc = "Original function: Process (KMC/kmc_tools/kmc_tools.cpp:596)"]
pub fn process_a3798a96(app: &mut capplication) -> Result<bool, String> {
    if app.is_selected {
        process(&mut app.config)
    } else if let Some(child) = app.app_1.as_deref_mut() {
        process_a3798a96(child)
    } else {
        Ok(false)
    }
}

#[doc = "Original function: CApplication (KMC/kmc_tools/kmc_tools.cpp:603)"]
pub fn capplication_2aea5b41(config: cconfig) -> capplication {
    let is_selected = config.kmer_len <= 32;
    capplication {
        app_1: None,
        tools: if is_selected {
            Some(ctools::default())
        } else {
            None
        },
        config,
        is_selected,
    }
}

#[doc = "Original function: help_or_version (KMC/kmc_tools/kmc_tools.cpp:629)"]
pub fn help_or_version(argv: &[String]) -> bool {
    for arg in argv.iter().skip(1) {
        if arg == "--version" || arg == "--help" {
            return true;
        }
    }
    false
}

#[cfg(feature = "cli")]
fn check_tool_outputs(parser: &cparameters_parser) -> std::io::Result<()> {
    use std::path::Path;
    let config = &parser.config;
    let mut outputs = Vec::new();
    fn database(paths: &mut Vec<String>, name: &str, format: OutputType) {
        match format {
            OutputType::Kmc1 => {
                paths.extend([format!("{name}.kmc_pre"), format!("{name}.kmc_suf")])
            }
            OutputType::Kff1 => paths.push(format!("{name}.kff")),
        }
    }
    for out in &config.transform_output_desc {
        match out.op_type {
            TransformOpType::Histogram | TransformOpType::Dump => {
                outputs.push(out.file_src.clone())
            }
            TransformOpType::Sort
                if config
                    .headers
                    .first()
                    .is_some_and(|h| h.kmer_file_type == KmerFileType::Kmc1) => {}
            _ => database(&mut outputs, &out.file_src, out.output_type),
        }
    }
    for out in &config.simple_output_desc {
        database(&mut outputs, &out.file_src, out.output_type);
    }
    let mut inputs = Vec::new();
    if config.mode == CConfigMode::Complex {
        if let Some(path) = parser.argv.get(parser.pos.saturating_sub(1)) {
            inputs.push(path.clone());
        }
        database(
            &mut outputs,
            &config.output_desc.file_src,
            config.output_desc.output_type,
        );
    }
    if config.mode == CConfigMode::Filter {
        // Filter replaces a read file atomically, but must never replace its database.
        outputs.push(config.filtering_params.output_src.clone());
    }
    if outputs.is_empty() {
        return Ok(());
    }
    for (desc, header) in config.input_desc.iter().zip(&config.headers) {
        let path = &desc.file_src;
        if header.kmer_file_type == KmerFileType::Kff1 {
            inputs.push(if Path::new(path).exists() {
                path.clone()
            } else {
                format!("{path}.kff")
            });
        } else {
            database(&mut inputs, path, OutputType::Kmc1);
        }
    }
    crate::kmc_api::check_output_paths(
        &inputs.iter().map(Path::new).collect::<Vec<_>>(),
        &outputs.iter().map(Path::new).collect::<Vec<_>>(),
    )
}

#[doc = "Original function: main (KMC/kmc_tools/kmc_tools.cpp:641)"]
#[cfg(feature = "cli")]
pub fn main(argv: &[String]) -> i32 {
    if argv.len() <= 1 || help_or_version(argv) {
        let usage =
            cgeneral_usage_displayer_display(&cgeneral_usage_displayer_cgeneral_usage_displayer());
        return i32::from(
            std::io::stdout()
                .lock()
                .write_all(usage.as_bytes())
                .is_err(),
        );
    }
    let mut parser = cparameters_parser_cparameters_parser(argv.to_vec());
    let parse_result = cparameters_parser_parse(&mut parser);
    for warning in parser.warnings.drain(..) {
        let _ = write!(std::io::stderr().lock(), "{warning}");
    }
    if let Err(error) = parse_result {
        let usage = cparameters_parser_usage(&parser);
        if error == usage {
            let _ = write!(std::io::stdout().lock(), "{usage}");
        } else {
            let _ = write!(std::io::stderr().lock(), "{error}");
            if parser.print_usage_on_error {
                let _ = write!(std::io::stdout().lock(), "{usage}");
            }
        }
        return 1;
    }
    let validation_result = cparameters_parser_validate_input_dbs(&mut parser);
    for warning in parser.warnings.drain(..) {
        let _ = write!(std::io::stderr().lock(), "{warning}");
    }
    let valid = match validation_result {
        Ok(valid) => valid,
        Err(error) => {
            let _ = write!(std::io::stderr().lock(), "{error}");
            return 1;
        }
    };
    if valid {
        if !(1..=1024).contains(&parser.config.avaiable_threads) {
            let _ = writeln!(
                std::io::stderr().lock(),
                "Error: threads must be in 1..=1024"
            );
            return 1;
        }
        if let Err(error) = check_tool_outputs(&parser) {
            let _ = writeln!(std::io::stderr().lock(), "Error: {error}");
            return 1;
        }
        cparameters_parser_set_threads(&mut parser);
        parser.config.percent_progress.emit_stderr = true;
        let mode = parser.config.mode;
        const KMER_WORDS: u32 = 256 / 32;
        let mut app = capplication_e0bab320(ctools_fe61baa0(&parser), KMER_WORDS);
        match process_1004c22d(&mut app) {
            Ok(true) => 0,
            Ok(false) if mode == CConfigMode::Compare => 1,
            Ok(false) => 0,
            Err(error) => {
                let _ = write!(std::io::stderr().lock(), "{error}");
                1
            }
        }
    } else {
        1
    }
}

#[doc = "Original function: CPercentProgress::RegisterItem (KMC/kmc_tools/percent_progress.cpp:22)"]
pub fn cpercent_progress_register_item(
    progress: &mut cpercent_progress,
    name: String,
    max_value: u64,
) -> u32 {
    progress
        .items
        .push(cpercent_progress_cdisplay_item_cdisplay_item(
            name, max_value,
        ));
    (progress.items.len() - 1) as u32
}

#[doc = "Original function: CPercentProgress::RegisterItem (KMC/kmc_tools/percent_progress.cpp:29)"]
pub fn cpercent_progress_register_item_06a9e63d(
    progress: &mut cpercent_progress,
    max_value: u64,
) -> (u32, String) {
    let name = format!("in{}", progress.items.len() + 1);
    progress
        .items
        .push(cpercent_progress_cdisplay_item_cdisplay_item(
            name, max_value,
        ));
    let display = cpercent_progress_display(progress);
    ((progress.items.len() - 1) as u32, display)
}

#[doc = "Original function: CPercentProgress::UpdateItem (KMC/kmc_tools/percent_progress.cpp:37)"]
pub fn cpercent_progress_update_item(progress: &mut cpercent_progress, id: u32) -> String {
    let mut offset = None;
    {
        let Some(item) = progress.items.get_mut(id as usize) else {
            return String::new();
        };
        item.to_next_update = item.to_next_update.wrapping_sub(1);
        if item.to_next_update == 0 {
            item.to_next_update = item.to_next_update_pattern;
            offset = Some(item.to_next_update_pattern);
        }
    }
    if let Some(offset) = offset {
        cpercent_progress_update_item_d6753dff(progress, id, offset)
    } else {
        String::new()
    }
}

#[doc = "Original function: CPercentProgress::UpdateItem (KMC/kmc_tools/percent_progress.cpp:48)"]
pub fn cpercent_progress_update_item_d6753dff(
    progress: &mut cpercent_progress,
    id: u32,
    offset: u32,
) -> String {
    let Some(item) = progress.items.get_mut(id as usize) else {
        return String::new();
    };
    item.cur_val = item.cur_val.wrapping_add(offset as u64);
    let prev = item.cur_percent;
    item.cur_percent = (u128::from(item.cur_val) * 100)
        .checked_div(u128::from(item.max_val))
        .unwrap_or(100)
        .min(100) as u32;
    if prev != item.cur_percent {
        cpercent_progress_display(progress)
    } else {
        String::new()
    }
}

#[doc = "Original function: CPercentProgress::Complete (KMC/kmc_tools/percent_progress.cpp:61)"]
pub fn cpercent_progress_complete(progress: &mut cpercent_progress, id: u32) -> String {
    let Some(item) = progress.items.get_mut(id as usize) else {
        return String::new();
    };
    if item.cur_percent != 100 {
        item.cur_percent = 100;
        cpercent_progress_display(progress)
    } else {
        String::new()
    }
}

#[doc = "Original function: CPercentProgress::display (KMC/kmc_tools/percent_progress.cpp:75)"]
pub fn cpercent_progress_display(progress: &mut cpercent_progress) -> String {
    if progress.hide_progress || progress.ignore_rest {
        return String::new();
    }
    let mut out = "\r".to_string();
    let mut finished = true;
    for item in &progress.items {
        out.push_str(&format!("{}: {}% ", item.name, item.cur_percent));
        if item.cur_percent != 100 {
            finished = false;
        }
    }
    if finished {
        out.push('\n');
        progress.ignore_rest = true;
    }
    if progress.emit_stderr {
        let mut stderr = std::io::stderr().lock();
        let _ = stderr
            .write_all(out.as_bytes())
            .and_then(|_| stderr.flush());
    }
    out
}

#[doc = "Original function: CPercentProgress::CDisplayItem::CDisplayItem (KMC/kmc_tools/percent_progress.cpp:97)"]
pub fn cpercent_progress_cdisplay_item_cdisplay_item(name: String, max_val: u64) -> cdisplay_item {
    let to_next_update_pattern = (max_val / 100).clamp(1, u64::from(u32::MAX)) as u32;
    cdisplay_item {
        name,
        cur_val: 0,
        max_val,
        cur_percent: 0,
        to_next_update: to_next_update_pattern,
        to_next_update_pattern,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmc_api::{ckmcfile_open_for_listing, ckmcfile_read_next_kmer, ckmer_api_ckmer_api};

    #[test]
    fn seven_byte_records_match_generic_reads_at_buffer_end() {
        let mut bin = cbin_a5ba23e0_cbin(0, &[0, 0, 3], 7);
        bin.lut_prefix_len = 7;
        bin.suffix_bytes = 6;
        bin.counter_size = 1;
        bin.cutoff_min = 2;
        bin.cutoff_range = 253;
        bin.bin_buff = cbin_buff {
            buf: vec![
                0, 1, 2, 3, 4, 5, 1, 10, 11, 12, 13, 14, 15, 2, 20, 21, 22, 23, 24, 25, 255,
            ],
            size: 21,
        };
        let mut generic = bin.clone();
        for count in [Some(2), Some(255), None] {
            let item = cbin_next_kmer::<1, 7>(&mut bin, None);
            assert_eq!(item, cbin_next_kmer::<1, 0>(&mut generic, None));
            assert_eq!(item.map(|(_, n)| n), count);
        }
    }

    #[test]
    fn parent_merge_preserves_counters_on_ties_and_exhaustion() {
        let item = |kmer: &str, counter| ckmer_with_counter {
            kmer: kmer.to_owned(),
            counter,
        };
        let mut a = [item("A", 1), item("B", 2), item("D", 3)];
        let mut b = [item("A", 4), item("C", 5)];
        let mut c = [item("B", 6)];
        let mut output = vec![ckmer_with_counter::default(); 6];
        cmerger_parent_subthread_merge(vec![&mut a, &mut [], &mut b, &mut c], &mut output);
        assert_eq!(
            output,
            [
                item("A", 1),
                item("A", 4),
                item("B", 2),
                item("B", 6),
                item("C", 5),
                item("D", 3)
            ]
        );
    }

    #[test]
    fn dump_count_suffixes_include_both_delimiters() {
        let mut writer = cdump_writer_base {
            cutoff_max: u64::MAX,
            counter_max: u32::MAX,
            ..Default::default()
        };
        for count in (0..=256).chain([100_000, u32::MAX]) {
            writer.buf.clear();
            cdump_writer_base_process_record(&mut writer, count, 4, |w| w.buf.push('A')).unwrap();
            assert_eq!(writer.buf, format!("A\t{count}\n"));
        }
    }

    fn write_small_kmc1_fixture(prefix: &std::path::Path) {
        std::fs::create_dir_all(prefix.parent().unwrap()).unwrap();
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
        std::fs::write(prefix.with_extension("kmc_pre"), &pre).unwrap();

        let mut suf = Vec::new();
        suf.extend_from_slice(b"KMCS");
        suf.push(0b0110_1100);
        suf.push(7);
        suf.extend_from_slice(b"KMCS");
        std::fs::write(prefix.with_extension("kmc_suf"), &suf).unwrap();
    }

    fn remove_small_kmc1_fixture(prefix: &std::path::Path) {
        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();
    }

    fn write_small_kmc2_fixture(prefix: &std::path::Path) {
        std::fs::create_dir_all(prefix.parent().unwrap()).unwrap();
        let mut pre = Vec::new();
        pre.extend_from_slice(b"KMCP");
        for value in [0u64, 1, 1, 1, 1] {
            pre.extend_from_slice(&value.to_le_bytes());
        }
        for value in [0u32, 0, 0, 0, 0] {
            pre.extend_from_slice(&value.to_le_bytes());
        }
        let mut header = Vec::new();
        header.extend_from_slice(&5u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&255u32.to_le_bytes());
        header.extend_from_slice(&1u64.to_le_bytes());
        header.push(0);
        pre.extend_from_slice(&header);
        pre.extend_from_slice(&0x200u32.to_le_bytes());
        pre.push((header.len() + 4) as u8);
        pre.extend_from_slice(&[0, 0, 0]);
        pre.extend_from_slice(b"KMCP");
        std::fs::write(prefix.with_extension("kmc_pre"), &pre).unwrap();

        let mut suf = Vec::new();
        suf.extend_from_slice(b"KMCS");
        suf.push(0b0110_1100);
        suf.push(7);
        suf.extend_from_slice(b"KMCS");
        std::fs::write(prefix.with_extension("kmc_suf"), &suf).unwrap();
    }

    fn remove_small_kmc2_fixture(prefix: &std::path::Path) {
        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();
    }

    #[test]
    fn suffix_queue_can_recycle_smaller_buffers() {
        let mut queue = csuff_buf_queue_csuff_buf_queue(2, 1);
        let mut reader = csuff_buff_reader_csuff_buff_reader(64, 32, "tiny");
        let mut input = std::io::Cursor::new([42; 64]);
        csuff_buff_reader_operator(&mut reader, &mut input, &mut queue).unwrap();
        let mut chunk = Vec::new();
        for _ in 0..2 {
            assert_eq!(csuff_buf_queue_pop(&mut queue, &mut chunk), Some(32));
            assert_eq!(&chunk[..32], &[42; 32]);
        }
    }

    #[test]
    fn filter_does_not_ignore_malformed_records_before_a_valid_tail() {
        let params = cfiltering_params {
            kmer_len: 4,
            input_file_type: FilteringFileType::Fastq,
            output_file_type: FilteringFileType::Fastq,
            ..Default::default()
        };
        let mut filter = cfastq_filter_cfastq_filter(
            &params,
            vec![b"@bad\nACGT\n?\n!!!!\n@good\nACGT\n+\n!!!!\n".to_vec()],
            HashMap::new(),
        );
        assert!(cfastq_filter_process(&mut filter).is_err());
    }

    #[test]
    fn filter_reader_keeps_crlf_together_across_blocks() {
        let path = std::env::temp_dir().join(format!("kmc_filter_crlf_{}.fq", std::process::id()));
        for (kind, record) in [
            (FilteringFileType::Fastq, &b"@r\r\nAC\r\n+\r\n!!\r\n"[..]),
            (FilteringFileType::Fasta, &b">r\r\nAC\r\n"[..]),
        ] {
            let data = record.repeat(2);
            std::fs::write(&path, &data).unwrap();
            for streamed in [false, true] {
                let mut reader = cfastq_reader_cfastq_reader(kind, 0, 2);
                reader.part_size = (record.len() - 1) as u64;
                if streamed {
                    cfastq_reader_set_names(&mut reader, path.to_string_lossy().into_owned());
                    assert!(cfastq_reader_open_files(&mut reader));
                } else {
                    reader.data.clone_from(&data);
                    reader.opened = true;
                }
                for _ in 0..2 {
                    assert_eq!(
                        cfastq_reader_get_part(&mut reader).unwrap().unwrap(),
                        record
                    );
                }
                assert!(cfastq_reader_get_part(&mut reader).unwrap().is_none());
            }
        }
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn filter_handles_tabbed_headers_and_checks_crlf_quality_length() {
        let params = cfiltering_params {
            kmer_len: 4,
            ..Default::default()
        };
        let mut filter = cfastq_filter_cfastq_filter(&params, Vec::new(), HashMap::new());
        filter.input_part = b">id\tdesc\nACGT\n".to_vec();
        filter.input_part_size = filter.input_part.len() as u64;
        assert!(cfastq_filter_next_seq_fasta(&mut filter));
        assert_eq!(filter.seq_desc.read_start, 9);
        for (quality, valid) in [("!!!!", true), ("!!!", false)] {
            filter.input_part =
                format!("@id\tdesc\r\nACGT\r\n+id\tdesc\r\n{quality}\r\n").into_bytes();
            filter.input_part_size = filter.input_part.len() as u64;
            filter.input_part_pos = 0;
            assert_eq!(cfastq_filter_next_seq_fastq(&mut filter), valid);
        }
    }

    #[cfg(unix)]
    #[test]
    fn replacement_writers_reject_nonregular_files() {
        use std::os::unix::net::UnixListener;
        let socket = std::env::temp_dir().join(format!("kmc-tools-socket-{}", std::process::id()));
        let _listener = UnixListener::bind(&socket).unwrap();
        assert!(replacement_destination(&socket).is_err());
        assert!(kmc1_output_file::create(socket.clone()).is_err());
        std::fs::remove_file(socket).unwrap();
    }

    #[test]
    fn windows_thread_watch_shell_tracks_elapsed_time() {
        assert_eq!(cthread_watch_impl_lito_secs(50, 10), 5.0);

        let mut impl_watch = cthread_watch_impl_cthread_watch_impl();
        assert_eq!(cthread_watch_impl_get_elapsed_time(&impl_watch), 0.0);
        cthread_watch_impl_start_timer(&mut impl_watch);
        std::thread::sleep(std::time::Duration::from_millis(1));
        cthread_watch_impl_stop_timer(&mut impl_watch);
        assert!(cthread_watch_impl_get_elapsed_time(&impl_watch) >= 0.001);

        let mut watch = cthread_watch_cthread_watch();
        assert_eq!(cthread_watch_get_elapsed_time(&watch), 0.0);
        cthread_watch_start_timer(&mut watch);
        std::thread::sleep(std::time::Duration::from_millis(1));
        cthread_watch_stop_timer(&mut watch);
        assert!(cthread_watch_get_elapsed_time(&watch) >= 0.001);
        cthread_watch_destructor_cthread_watch(watch);
    }

    #[test]
    fn non_windows_thread_watch_shell_tracks_elapsed_time() {
        let mut watch = cthread_watch_cthread_watch_3b02c36e();
        assert_eq!(cthread_watch_get_elapsed_time_b3a9d551(&watch), 0.0);
        cthread_watch_start_timer_bb5ee708(&mut watch);
        std::thread::sleep(std::time::Duration::from_millis(1));
        cthread_watch_stop_timer_6ac8156b(&mut watch);
        assert!(cthread_watch_get_elapsed_time_b3a9d551(&watch) >= 0.001);
    }

    #[cfg(feature = "cli")]
    #[test]
    fn help_or_version_and_main_match_initial_cli_gate() {
        assert!(!help_or_version(&["kmc_tools".to_string()]));
        assert!(help_or_version(&[
            "kmc_tools".to_string(),
            "--help".to_string()
        ]));
        assert!(help_or_version(&[
            "kmc_tools".to_string(),
            "info".to_string(),
            "--version".to_string()
        ]));
        assert_eq!(main(&["kmc_tools".to_string()]), 0);
        assert_eq!(main(&["kmc_tools".to_string(), "--help".to_string()]), 0);
        assert_eq!(main(&["kmc_tools".to_string(), "info".to_string()]), 1);
    }

    #[test]
    fn application_wrapper_delegates_by_kmer_word_range() {
        let mut cfg = cconfig {
            kmer_len: 17,
            mode: CConfigMode::Undefined,
            ..cconfig::default()
        };
        let mut app = capplication_e0bab320(cfg.clone(), 2);
        assert!(!app.is_selected);
        assert!(app.tools.is_none());
        assert!(app.app_1.as_ref().unwrap().is_selected);
        assert!(app.app_1.as_ref().unwrap().tools.is_some());
        assert_eq!(
            process_1004c22d(&mut app).unwrap_err(),
            "Error: unknown mode\n"
        );

        cfg.kmer_len = 33;
        let app = capplication_e0bab320(cfg.clone(), 2);
        assert!(app.is_selected);
        assert!(app.tools.is_some());
        assert!(!app.app_1.as_ref().unwrap().is_selected);

        let mut base = capplication_2aea5b41(cconfig {
            kmer_len: 33,
            mode: CConfigMode::Undefined,
            ..cconfig::default()
        });
        assert!(!base.is_selected);
        assert!(base.tools.is_none());
        assert!(!process_a3798a96(&mut base).unwrap());
    }

    #[test]
    fn tokenizer_matches_operator_keyword_and_variable_order() {
        let tokenizer = ctokenizer_ctokenizer();
        assert_eq!(tokenizer.token_patterns.len(), 13);
        assert_eq!(
            ctokenizer_get_keywords(),
            ["diff", "left", "max", "min", "right", "sum"]
        );

        let tokens = ctokenizer_tokenize(&tokenizer, " (A + min) * right-db ~ diff_1 ").unwrap();
        assert_eq!(
            tokens,
            vec![
                ("(".to_string(), TokenType::ParenthesisOpen),
                ("A".to_string(), TokenType::Variable),
                ("+".to_string(), TokenType::PlusOper),
                ("min".to_string(), TokenType::MinModifier),
                (")".to_string(), TokenType::ParenthesisClose),
                ("*".to_string(), TokenType::MulOper),
                ("right".to_string(), TokenType::RightModifier),
                ("-".to_string(), TokenType::StrictMinusOper),
                ("db".to_string(), TokenType::Variable),
                ("~".to_string(), TokenType::CounterMinusOper),
                ("diff".to_string(), TokenType::DiffModifier),
                ("_1".to_string(), TokenType::Variable),
            ]
        );
        assert_eq!(
            ctokenizer_tokenize(&tokenizer, "minA max_counter").unwrap(),
            vec![
                ("min".to_string(), TokenType::MinModifier),
                ("A".to_string(), TokenType::Variable),
                ("max".to_string(), TokenType::MaxModifier),
                ("_counter".to_string(), TokenType::Variable),
            ]
        );

        let mut text = " \t\nvalue".to_string();
        ctokenizer_left_trim_string(&mut text, 0);
        assert_eq!(text, "value");
        ctokenizer_left_trim_string(&mut text, 2);
        assert_eq!(text, "lue");
    }

    #[test]
    fn output_parser_builds_expression_tree_with_precedence_and_modifiers() {
        let tokenizer = ctokenizer_ctokenizer();
        let tokens = ctokenizer_tokenize(&tokenizer, "A + max B * right (C ~ diff D)").unwrap();
        let mut input = HashMap::new();
        input.insert("A".to_string(), 0);
        input.insert("B".to_string(), 1);
        input.insert("C".to_string(), 2);
        input.insert("D".to_string(), 3);
        let mut parser = coutput_parser_coutput_parser(tokens, input);
        let root = coutput_parser_parse(&mut parser).unwrap();

        assert_eq!(root.kind, ExpressionNodeKind::Union);
        assert_eq!(root.counter_op_type, CounterOpType::Max);
        assert_eq!(
            cexpression_node_get_left_child(&root).unwrap().desc_pos,
            Some(0)
        );
        let right = cexpression_node_get_right_child(&root).unwrap();
        assert_eq!(right.kind, ExpressionNodeKind::Intersection);
        assert_eq!(right.counter_op_type, CounterOpType::FromDb2);
        assert_eq!(
            cexpression_node_get_left_child(right).unwrap().desc_pos,
            Some(1)
        );
        let nested = cexpression_node_get_right_child(right).unwrap();
        assert_eq!(nested.kind, ExpressionNodeKind::CountersSubtract);
        assert_eq!(nested.counter_op_type, CounterOpType::Diff);
        assert_eq!(
            cexpression_node_get_left_child(nested).unwrap().desc_pos,
            Some(2)
        );
        assert_eq!(
            cexpression_node_get_right_child(nested).unwrap().desc_pos,
            Some(3)
        );
    }

    #[test]
    fn output_parser_reports_original_expression_errors() {
        let tokenizer = ctokenizer_ctokenizer();
        let mut input = HashMap::new();
        input.insert("A".to_string(), 0);

        let tokens = ctokenizer_tokenize(&tokenizer, "A + Missing").unwrap();
        let mut parser = coutput_parser_coutput_parser(tokens, input.clone());
        assert_eq!(
            coutput_parser_parse(&mut parser).unwrap_err(),
            "Error: variable Missing was not defined"
        );

        let tokens = ctokenizer_tokenize(&tokenizer, "(A + A").unwrap();
        let mut parser = coutput_parser_coutput_parser(tokens, input);
        assert_eq!(
            coutput_parser_parse(&mut parser).unwrap_err(),
            "Error: close  parenthesis expected, but  found"
        );
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_complex_mode_reads_description_and_expression_tree() {
        let file = std::env::temp_dir().join(format!(
            "kmc_tools_complex_parse_{}.txt",
            std::process::id()
        ));
        std::fs::write(
            &file,
            "INPUT:\nA = db_a -ci+2tail\nB = db_b -cx30tail\nOUTPUT:\nout = A + max B\nOUTPUT_PARAMS:\n-ci3tail -cs+255tail\n",
        )
        .unwrap();

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "complex".to_string(),
            file.to_string_lossy().to_string(),
        ]);
        cparameters_parser_parse(&mut parser).unwrap();
        assert_eq!(parser.config.mode, CConfigMode::Complex);
        assert_eq!(parser.config.input_desc.len(), 2);
        assert_eq!(parser.config.input_desc[0].file_src, "db_a");
        assert_eq!(parser.config.input_desc[0].cutoff_min, 2);
        assert_eq!(parser.config.input_desc[1].file_src, "db_b");
        assert_eq!(parser.config.input_desc[1].cutoff_max, 30);
        assert_eq!(parser.config.output_desc.file_src, "out");
        assert_eq!(parser.config.output_desc.cutoff_min, 3);
        assert_eq!(parser.config.output_desc.counter_max, 255);
        assert_eq!(parser.config.complex_input["A"], 0);
        assert_eq!(parser.config.complex_input["B"], 1);

        let mut out_parser = coutput_parser_coutput_parser(
            parser.config.complex_tokens.clone(),
            parser.config.complex_input.clone(),
        );
        let root = coutput_parser_parse(&mut out_parser).unwrap();
        assert_eq!(root.kind, ExpressionNodeKind::Union);
        assert_eq!(root.counter_op_type, CounterOpType::Max);

        std::fs::remove_file(file).unwrap();
    }

    #[test]
    fn percent_progress_tracks_items_and_display_text() {
        let item = cpercent_progress_cdisplay_item_cdisplay_item("reads".to_string(), 250);
        assert_eq!(item.to_next_update_pattern, 2);
        assert_eq!(item.to_next_update, 2);

        let mut progress = cpercent_progress::default();
        let id = cpercent_progress_register_item(&mut progress, "reads".to_string(), 10);
        assert_eq!(id, 0);
        assert_eq!(
            cpercent_progress_update_item_d6753dff(&mut progress, id, 3),
            "\rreads: 30% "
        );
        assert_eq!(progress.items[id as usize].cur_percent, 30);
        assert_eq!(
            cpercent_progress_complete(&mut progress, id),
            "\rreads: 100% \n"
        );
        assert!(progress.ignore_rest);
        assert_eq!(cpercent_progress_display(&mut progress), "");

        let mut auto_progress = cpercent_progress::default();
        let (auto_id, display) = cpercent_progress_register_item_06a9e63d(&mut auto_progress, 0);
        assert_eq!(auto_id, 0);
        assert_eq!(display, "\rin1: 0% ");
        assert_eq!(
            cpercent_progress_update_item(&mut auto_progress, auto_id),
            "\rin1: 100% \n"
        );

        let mut wrap_progress = cpercent_progress::default();
        wrap_progress.items.push(cdisplay_item {
            name: "wrap".to_string(),
            max_val: 10,
            cur_val: u64::MAX - 1,
            to_next_update: 0,
            to_next_update_pattern: 7,
            ..cdisplay_item::default()
        });
        assert_eq!(cpercent_progress_update_item(&mut wrap_progress, 0), "");
        assert_eq!(wrap_progress.items[0].to_next_update, u32::MAX);
        assert_eq!(
            cpercent_progress_update_item_d6753dff(&mut wrap_progress, 0, 5),
            "\rwrap: 30% "
        );
        assert_eq!(wrap_progress.items[0].cur_val, 3);

        let mut hidden = cpercent_progress {
            hide_progress: true,
            ..cpercent_progress::default()
        };
        cpercent_progress_register_item(&mut hidden, "hidden".to_string(), 1);
        assert_eq!(cpercent_progress_display(&mut hidden), "");
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_numeric_helpers_match_cpp_contract() {
        assert_eq!(
            cparameters_parser_replace_zero(0, "-ci", 1),
            (
                1,
                "Warning: min value for -ci is 1. Your value will be converted to 1\n".to_string()
            )
        );
        assert_eq!(
            cparameters_parser_replace_zero(7, "-ci", 1),
            (7, String::new())
        );

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci0.25".to_string(),
            "-cx0.75".to_string(),
        ]);
        parser.pos = 1;
        let mut force_float = false;
        let mut force_int = false;
        let mut float_value = 0.0;
        let mut int_value = 0;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert!(force_float);
        assert!(!force_int);
        assert_eq!(float_value, 0.25);
        assert_eq!(int_value, 0);
        assert!(parser.config.filtering_params.use_float_value);
        assert_eq!(parser.pos, 2);

        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-cx",
        )
        .unwrap();
        assert_eq!(float_value, 0.75);

        let mut mixed = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-cx9".to_string(),
        ]);
        mixed.pos = 1;
        let err = cparameters_parser_parse_int_or_float(
            &mut mixed,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-cx",
        )
        .unwrap_err();
        assert_eq!(
            err,
            "Error: both -ci, -cx must be specified as real number [0;1] or as integer \n"
        );

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci9".to_string(),
        ]);
        parser.pos = 1;
        let mut force_float = false;
        let mut force_int = false;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert!(!force_float);
        assert!(force_int);
        assert_eq!(int_value, 9);
        assert!(!parser.config.filtering_params.use_float_value);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci+12tail".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(int_value, 12);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci \t+13tail".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(int_value, 13);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci-1tail".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(int_value, u32::MAX);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci999999999999999999999999".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(int_value, u32::MAX);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci0.5tail".to_string(),
        ]);
        parser.pos = 1;
        let mut force_float = false;
        let mut force_int = false;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(float_value, 0.5);

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-ci \t.25tail".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_int_or_float(
            &mut parser,
            &mut force_float,
            &mut force_int,
            &mut float_value,
            &mut int_value,
            "-ci",
        )
        .unwrap();
        assert_eq!(float_value, 0.25);
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_global_and_aggregate_helpers_match_cpp_contract() {
        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-t8threads".to_string(),
            "-v".to_string(),
            "-hp".to_string(),
            "info".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_parse_global_params(&mut parser).unwrap();
        assert_eq!(parser.config.avaiable_threads, 8);
        assert!(parser.config.verbose);
        assert!(parser.config.percent_progress.hide_progress);
        assert_eq!(parser.pos, 4);

        let mut signed = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-t-1tail".to_string(),
            "info".to_string(),
        ]);
        signed.pos = 1;
        cparameters_parser_parse_global_params(&mut signed).unwrap();
        assert_eq!(signed.config.avaiable_threads, u32::MAX);
        assert_eq!(signed.pos, 2);

        let mut overflow = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-t999999999999999999999999".to_string(),
            "info".to_string(),
        ]);
        overflow.pos = 1;
        cparameters_parser_parse_global_params(&mut overflow).unwrap();
        assert_eq!(overflow.config.avaiable_threads, u32::MAX);
        assert_eq!(overflow.pos, 2);

        let mut spaced = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-t \t+6tail".to_string(),
            "info".to_string(),
        ]);
        spaced.pos = 1;
        cparameters_parser_parse_global_params(&mut spaced).unwrap();
        assert_eq!(spaced.config.avaiable_threads, 6);
        assert_eq!(spaced.pos, 2);

        let mut bad =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string(), "-x".to_string()]);
        bad.pos = 1;
        assert_eq!(
            cparameters_parser_parse_global_params(&mut bad).unwrap_err(),
            "Error: unknown global option -x\n"
        );

        parser.config.input_desc = vec![
            cinput_desc {
                cutoff_min: 7,
                cutoff_max: 12,
                ..cinput_desc::default()
            },
            cinput_desc {
                cutoff_min: 3,
                cutoff_max: 70,
                ..cinput_desc::default()
            },
        ];
        parser.config.headers = vec![
            ckmer_file_header {
                counter_size: 1,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                counter_size: 2,
                ..ckmer_file_header::default()
            },
        ];
        assert_eq!(cparameters_parser_get_min_cutoff_min(&parser), 3);
        assert_eq!(cparameters_parser_get_max_cutoff_max(&parser), 70);
        assert_eq!(cparameters_parser_get_max_counter_max(&parser), 65_535);
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_reads_filter_input_output_and_check_descriptors() {
        let list =
            std::env::temp_dir().join(format!("kmc_tools_inputs_{}.lst", std::process::id()));
        std::fs::write(&list, "a.fq\n\nb.fq\n").unwrap();

        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            format!("@{}", list.display()),
            "-ci0.2".to_string(),
            "-cx0.8".to_string(),
            "-fa".to_string(),
            "out.fa".to_string(),
            "-fa".to_string(),
        ]);
        parser.pos = 1;
        cparameters_parser_read_input_fastq_desc(&mut parser).unwrap();
        assert_eq!(parser.config.filtering_params.input_srcs, ["a.fq", "b.fq"]);
        assert_eq!(parser.config.filtering_params.f_min_kmers, 0.2);
        assert_eq!(parser.config.filtering_params.f_max_kmers, 0.8);
        assert_eq!(
            parser.config.filtering_params.input_file_type,
            FilteringFileType::Fasta
        );
        assert_eq!(
            parser.config.filtering_params.output_file_type,
            FilteringFileType::Fasta
        );

        cparameters_parser_read_output_fastq_desc(&mut parser).unwrap();
        assert_eq!(parser.config.filtering_params.output_src, "out.fa");
        assert_eq!(
            parser.config.filtering_params.output_file_type,
            FilteringFileType::Fasta
        );

        let mut filter_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-hm".to_string(),
            "-unknown".to_string(),
        ]);
        filter_parser.pos = 1;
        let warnings = cparameters_parser_read_filter_params(&mut filter_parser);
        assert_eq!(
            filter_parser.config.filtering_params.filter_mode,
            FilterMode::HardMask
        );
        assert_eq!(
            warnings,
            ["Warning: Unknow parameter for filter operation: -unknown\n"]
        );
        std::fs::remove_file(list).unwrap();

        let mut bad_output = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "out.fq".to_string(),
            "-fq".to_string(),
        ]);
        bad_output.pos = 1;
        bad_output.config.filtering_params.input_file_type = FilteringFileType::Fasta;
        assert_eq!(
            cparameters_parser_read_output_fastq_desc(&mut bad_output).unwrap_err(),
            "Error: cannot set -fq for output when -fa is set for input\n"
        );

        let mut check = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "ACGT".to_string(),
        ]);
        check.pos = 1;
        cparameters_parser_read_check_params(&mut check).unwrap();
        assert_eq!(check.config.check_params.kmer, "ACGT");
        assert_eq!(check.pos, 2);
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_reads_input_database_descriptors() {
        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "db".to_string(),
            "-ci0".to_string(),
            "-cx+5tail".to_string(),
            "-ci3".to_string(),
            "next".to_string(),
        ]);
        parser.pos = 1;

        let warnings = cparameters_parser_read_input_desc(&mut parser).unwrap();
        assert_eq!(parser.config.input_desc.len(), 1);
        assert_eq!(parser.config.input_desc[0].file_src, "db");
        assert_eq!(parser.config.input_desc[0].cutoff_min, 1);
        assert_eq!(parser.config.input_desc[0].cutoff_max, 5);
        assert_eq!(
            warnings,
            ["Warning: min value for -ci is 1. Your value will be converted to 1\n"]
        );
        assert_eq!(parser.pos, 4);

        let mut spaced = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "db".to_string(),
            "-ci \t+6tail".to_string(),
            "-cx \t+7tail".to_string(),
        ]);
        spaced.pos = 1;
        cparameters_parser_read_input_desc(&mut spaced).unwrap();
        assert_eq!(spaced.config.input_desc[0].cutoff_min, 6);
        assert_eq!(spaced.config.input_desc[0].cutoff_max, 7);

        let mut overflow = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "db".to_string(),
            "-ci999999999999999999999999".to_string(),
            "-cx999999999999999999999999".to_string(),
        ]);
        overflow.pos = 1;
        cparameters_parser_read_input_desc(&mut overflow).unwrap();
        assert_eq!(overflow.config.input_desc[0].cutoff_min, u32::MAX);
        assert_eq!(overflow.config.input_desc[0].cutoff_max, u32::MAX as u64);

        let mut missing = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        missing.pos = 1;
        assert_eq!(
            cparameters_parser_read_input_desc(&mut missing).unwrap_err(),
            "Error: Input database source missed\n"
        );
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_parse_handles_completed_lightweight_modes() {
        let mut info_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "info".to_string(),
            "db".to_string(),
            "-ci2".to_string(),
        ]);
        cparameters_parser_parse(&mut info_parser).unwrap();
        assert_eq!(info_parser.config.mode, CConfigMode::Info);
        assert_eq!(info_parser.config.input_desc[0].file_src, "db");
        assert_eq!(info_parser.config.input_desc[0].cutoff_min, 2);

        let mut warning_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "info".to_string(),
            "db".to_string(),
            "-ci0".to_string(),
        ]);
        cparameters_parser_parse(&mut warning_parser).unwrap();
        assert_eq!(
            warning_parser.warnings,
            ["Warning: min value for -ci is 1. Your value will be converted to 1\n"]
        );

        let mut filter_warning_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "filter".to_string(),
            "-unknown".to_string(),
            "db".to_string(),
            "reads.fq".to_string(),
            "out.fq".to_string(),
        ]);
        cparameters_parser_parse(&mut filter_warning_parser).unwrap();
        assert_eq!(
            filter_warning_parser.warnings,
            ["Warning: Unknow parameter for filter operation: -unknown\n"]
        );

        let mut check_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "-v".to_string(),
            "check".to_string(),
            "db".to_string(),
            "ACGT".to_string(),
        ]);
        cparameters_parser_parse(&mut check_parser).unwrap();
        assert!(check_parser.config.verbose);
        assert_eq!(check_parser.config.mode, CConfigMode::Check);
        assert_eq!(check_parser.config.check_params.kmer, "ACGT");

        let mut compare_parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "compare".to_string(),
            "db1".to_string(),
            "db2".to_string(),
        ]);
        cparameters_parser_parse(&mut compare_parser).unwrap();
        assert_eq!(compare_parser.config.mode, CConfigMode::Compare);
        assert_eq!(compare_parser.config.input_desc.len(), 2);

        let mut bad_mode =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string(), "wat".to_string()]);
        assert_eq!(
            cparameters_parser_parse(&mut bad_mode).unwrap_err(),
            "Error: Unknow mode: wat\n"
        );

        let mut missing_arg = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        assert!(cparameters_parser_parse(&mut missing_arg)
            .unwrap_err()
            .starts_with("kmc_tools ver. 3.2.4"));
    }

    #[test]
    fn usage_displayer_factory_selects_operation_usage_text() {
        let general = cusage_displayer_factory_get_usage_displayer(
            &cusage_displayer_factory_cusage_displayer_factory(CConfigMode::Undefined),
        );
        assert!(general.starts_with("kmc_tools ver. 3.2.4 (2024-02-09)\n"));
        assert!(general.contains("Available operations:\n"));
        assert_eq!(
            general,
            cparameters_parser_usage(&cparameters_parser {
                config: cconfig {
                    mode: CConfigMode::Compare,
                    ..cconfig::default()
                },
                ..cparameters_parser::default()
            })
        );

        let simple = cusage_displayer_factory_get_usage_displayer(
            &cusage_displayer_factory_cusage_displayer_factory(CConfigMode::SimpleSet),
        );
        assert!(simple.contains("simple operation performs set operation"));
        assert!(simple.contains("reverse_counters_subtract"));

        let transform = cusage_displayer_factory_get_usage_displayer(
            &cusage_displayer_factory_cusage_displayer_factory(CConfigMode::Transform),
        );
        assert!(transform.contains("transform operation transforms single input database"));
        assert!(transform.contains("set_counts <value>"));

        let complex = cusage_displayer_factory_get_usage_displayer(
            &cusage_displayer_factory_cusage_displayer_factory(CConfigMode::Complex),
        );
        assert!(complex.contains("operator * has the highest priority"));

        let filter = cusage_displayer_factory_get_usage_displayer(
            &cusage_displayer_factory_cusage_displayer_factory(CConfigMode::Filter),
        );
        assert!(filter.contains("kmc_tools filter"));
        assert!(filter.contains("-hm"));
        assert!(filter.contains("For k-mers' database there are additional parameters"));
        assert!(filter.contains("-f<a/q>    - output in FASTA format"));

        let two_arg =
            cusage_displayer_display2_arg_general(&cusage_displayer_cusage_displayer("compare"));
        assert!(two_arg.contains("kmc_tools compare"));

        let one_arg = cusage_displayer_display1_arg_general(
            &cusage_displayer_cusage_displayer("transform"),
            true,
        );
        assert!(one_arg.contains("[output_params]"));
    }

    #[test]
    fn develop_logger_groups_operation_times_and_prints_stats() {
        let mut logger = cloger_get_logger();
        cloger_add_to_operators_times(&mut logger, 10, 1.5);
        cloger_add_to_operators_times(&mut logger, 10, 2.5);
        cloger_add_to_wait_for_inputdata(&mut logger, 20, 4.0);
        cloger_log_operation(&mut logger, "Process", 30, 6.0);
        assert_eq!(logger.operations["operators_times"][&10], vec![1.5, 2.5]);
        assert_eq!(logger.operations["wait_for_input"][&20], vec![4.0]);
        assert_eq!(logger.operations["Process"][&30], vec![6.0]);

        let stats = cloger_print_stats(&logger);
        assert!(stats.starts_with("--operators_times--\n"));
        assert!(stats.contains("operation : -----------operators_times-----------\n"));
        assert!(stats.contains("operator at 10\n"));
        assert!(stats.contains("time: 4\nmean: 2, no of entries: 2\n"));
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_reads_transform_output_descriptors() {
        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "dump".to_string(),
            "-s".to_string(),
            "dump.txt".to_string(),
            "compact".to_string(),
            "compact_db".to_string(),
            "-cs9".to_string(),
            "-okff".to_string(),
            "set_counts".to_string(),
            "+42".to_string(),
            "set_db".to_string(),
            "-ci5".to_string(),
        ]);
        parser.pos = 1;
        assert!(cparameters_parser_read_output_for_transform(&mut parser).unwrap());
        assert_eq!(
            parser.config.transform_output_desc[0].op_type,
            TransformOpType::Dump
        );
        assert!(parser.config.transform_output_desc[0].sorted_output);
        assert_eq!(parser.config.transform_output_desc[0].file_src, "dump.txt");

        assert!(cparameters_parser_read_output_for_transform(&mut parser).unwrap());
        let compact = &parser.config.transform_output_desc[1];
        assert_eq!(compact.op_type, TransformOpType::Compact);
        assert_eq!(compact.file_src, "compact_db");
        assert_eq!(compact.counter_max, 1);
        assert_eq!(compact.output_type, OutputType::Kff1);
        assert_eq!(
            parser.warnings[0],
            "Warning: -cs can not be specified for compact operation, value specified will be ignored\n"
        );

        assert!(cparameters_parser_read_output_for_transform(&mut parser).unwrap());
        let set_counts = &parser.config.transform_output_desc[2];
        assert_eq!(set_counts.op_type, TransformOpType::SetCounts);
        assert_eq!(set_counts.counter_value, 42);
        assert_eq!(set_counts.counter_max, u32::MAX);
        assert_eq!(set_counts.cutoff_max, u32::MAX as u64);
        assert_eq!(set_counts.cutoff_min, 1);
        assert_eq!(
            parser.warnings[1],
            "Warning: -cs, -cx, -ci cannot be specified for set_counts operation, values will be ignored\n"
        );
        assert!(!cparameters_parser_read_output_for_transform(&mut parser).unwrap());

        let mut spaced = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "sort".to_string(),
            "sorted_db".to_string(),
            "-ci \t+6tail".to_string(),
            "-cx \t+7tail".to_string(),
            "-cs \t+8tail".to_string(),
        ]);
        spaced.pos = 1;
        assert!(cparameters_parser_read_output_for_transform(&mut spaced).unwrap());
        let sorted = &spaced.config.transform_output_desc[0];
        assert_eq!(sorted.cutoff_min, 6);
        assert_eq!(sorted.cutoff_max, 7);
        assert_eq!(sorted.counter_max, 8);

        let mut overflow_filters = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "sort".to_string(),
            "sorted_db".to_string(),
            "-ci999999999999999999999999".to_string(),
            "-cx999999999999999999999999".to_string(),
            "-cs999999999999999999999999".to_string(),
        ]);
        overflow_filters.pos = 1;
        assert!(cparameters_parser_read_output_for_transform(&mut overflow_filters).unwrap());
        let sorted = &overflow_filters.config.transform_output_desc[0];
        assert_eq!(sorted.cutoff_min, u32::MAX);
        assert_eq!(sorted.cutoff_max, u32::MAX as u64);
        assert_eq!(sorted.counter_max, u32::MAX);

        let mut bad = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "histogram".to_string(),
            "-okff".to_string(),
            "hist.txt".to_string(),
        ]);
        bad.pos = 1;
        assert_eq!(
            cparameters_parser_read_output_for_transform(&mut bad).unwrap_err(),
            "Error: unknown operation parameter: -okff\n"
        );

        let mut bad_sort_flag = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "dump".to_string(),
            "-sorted".to_string(),
            "dump.txt".to_string(),
        ]);
        bad_sort_flag.pos = 1;
        assert_eq!(
            cparameters_parser_read_output_for_transform(&mut bad_sort_flag).unwrap_err(),
            "Error: unknown operation parameter: -sorted\n"
        );

        let mut overflow = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "set_counts".to_string(),
            "999999999999999999999999999999999999999".to_string(),
            "out".to_string(),
        ]);
        overflow.pos = 1;
        assert_eq!(
            cparameters_parser_read_output_for_transform(&mut overflow).unwrap_err(),
            format!(
                "Error: currenlty kmc_tools supports counter values up to {}\n",
                u32::MAX
            )
        );

        let mut spaced_count = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "set_counts".to_string(),
            " \t+42".to_string(),
            "set_db".to_string(),
        ]);
        spaced_count.pos = 1;
        assert!(cparameters_parser_read_output_for_transform(&mut spaced_count).unwrap());
        assert_eq!(
            spaced_count.config.transform_output_desc[0].counter_value,
            42
        );

        let mut spaced_negative = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "set_counts".to_string(),
            " \t-1".to_string(),
            "set_db".to_string(),
        ]);
        spaced_negative.pos = 1;
        assert_eq!(
            cparameters_parser_read_output_for_transform(&mut spaced_negative).unwrap_err(),
            format!(
                "Error: currenlty kmc_tools supports counter values up to {}\n",
                u32::MAX
            )
        );
    }

    #[cfg(feature = "cli")]
    #[test]
    fn parameters_parser_reads_simple_output_descriptors_and_parse_modes() {
        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "union".to_string(),
            "union_db".to_string(),
            "-ci0".to_string(),
            "-cx+10tail".to_string(),
            "-cs255".to_string(),
            "-ocmax".to_string(),
            "-okff".to_string(),
            "-cx11".to_string(),
            "intersect".to_string(),
            "intersect_db".to_string(),
        ]);
        parser.pos = 1;
        assert!(cparameters_parser_read_output_desc_for_simple(&mut parser).unwrap());
        let union = &parser.config.simple_output_desc[0];
        assert_eq!(union.op_type, SimpleOpType::Union);
        assert_eq!(union.counter_op, CounterOpType::Max);
        assert_eq!(union.file_src, "union_db");
        assert_eq!(union.cutoff_min, 1);
        assert_eq!(union.cutoff_max, 11);
        assert_eq!(union.counter_max, 255);
        assert_eq!(union.output_type, OutputType::Kff1);
        assert_eq!(
            parser.warnings[0],
            "Warning: min value for -ci is 1. Your value will be converted to 1\n"
        );

        let mut spaced = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "union".to_string(),
            "union_db".to_string(),
            "-ci \t+6tail".to_string(),
            "-cx \t+7tail".to_string(),
            "-cs \t+8tail".to_string(),
        ]);
        spaced.pos = 1;
        assert!(cparameters_parser_read_output_desc_for_simple(&mut spaced).unwrap());
        let spaced_union = &spaced.config.simple_output_desc[0];
        assert_eq!(spaced_union.cutoff_min, 6);
        assert_eq!(spaced_union.cutoff_max, 7);
        assert_eq!(spaced_union.counter_max, 8);

        let mut overflow = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "union".to_string(),
            "union_db".to_string(),
            "-ci999999999999999999999999".to_string(),
            "-cx999999999999999999999999".to_string(),
            "-cs999999999999999999999999".to_string(),
        ]);
        overflow.pos = 1;
        assert!(cparameters_parser_read_output_desc_for_simple(&mut overflow).unwrap());
        let union = &overflow.config.simple_output_desc[0];
        assert_eq!(union.cutoff_min, u32::MAX);
        assert_eq!(union.cutoff_max, u32::MAX as u64);
        assert_eq!(union.counter_max, u32::MAX);

        assert!(cparameters_parser_read_output_desc_for_simple(&mut parser).unwrap());
        assert_eq!(
            parser.config.simple_output_desc[1].counter_op,
            CounterOpType::Min
        );
        assert!(!cparameters_parser_read_output_desc_for_simple(&mut parser).unwrap());

        let mut bad = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "kmers_subtract".to_string(),
            "out".to_string(),
            "-ocsum".to_string(),
        ]);
        bad.pos = 1;
        assert_eq!(
            cparameters_parser_read_output_desc_for_simple(&mut bad).unwrap_err(),
            "Error: -oc not allowed for kmers_subtract and reverse_kmers_subtract as it doesn't make sense (equal k-mers form both input will not be present in output)\n"
        );

        let mut simple = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "simple".to_string(),
            "db1".to_string(),
            "db2".to_string(),
            "union".to_string(),
            "out".to_string(),
        ]);
        cparameters_parser_parse(&mut simple).unwrap();
        assert_eq!(simple.config.mode, CConfigMode::SimpleSet);
        assert_eq!(simple.config.input_desc.len(), 2);
        assert_eq!(simple.config.simple_output_desc.len(), 1);

        let mut transform = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".to_string(),
            "transform".to_string(),
            "db".to_string(),
            "sort".to_string(),
            "sorted".to_string(),
            "-okmc".to_string(),
        ]);
        cparameters_parser_parse(&mut transform).unwrap();
        assert_eq!(transform.config.mode, CConfigMode::Transform);
        assert_eq!(transform.config.transform_output_desc.len(), 1);
        assert_eq!(
            transform.config.transform_output_desc[0].op_type,
            TransformOpType::Sort
        );
    }

    #[test]
    fn config_methods_and_set_threads_match_cpp_distribution() {
        assert!(cconfig_is_little_endian());

        let mut config = cconfig {
            mode: CConfigMode::SimpleSet,
            ..cconfig::default()
        };
        assert!(cconfig_is_separate_thread_for_main_processing_needed(
            &config
        ));
        assert_eq!(cconfig_get_operation_name(&config), "simple");
        config.mode = CConfigMode::Info;
        assert!(!cconfig_is_separate_thread_for_main_processing_needed(
            &config
        ));
        assert_eq!(cconfig_get_operation_name(&config), "");

        let mut parser = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        parser.config.mode = CConfigMode::Compare;
        parser.config.avaiable_threads = 9;
        parser.config.input_desc = vec![
            cinput_desc::default(),
            cinput_desc::default(),
            cinput_desc::default(),
        ];
        parser.config.headers = vec![
            ckmer_file_header {
                kmer_file_type: KmerFileType::Kmc1,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_file_type: KmerFileType::Kmc2,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_file_type: KmerFileType::Kff1,
                ..ckmer_file_header::default()
            },
        ];

        cparameters_parser_set_threads(&mut parser);
        assert_eq!(parser.config.input_desc[0].threads, 0);
        assert_eq!(parser.config.input_desc[1].threads, 3);
        assert_eq!(parser.config.input_desc[2].threads, 3);

        let mut zero_threads = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        zero_threads.config.mode = CConfigMode::SimpleSet;
        zero_threads.config.avaiable_threads = 0;
        zero_threads.config.input_desc = vec![cinput_desc::default()];
        zero_threads.config.headers = vec![ckmer_file_header {
            kmer_file_type: KmerFileType::Kmc2,
            ..ckmer_file_header::default()
        }];
        cparameters_parser_set_threads(&mut zero_threads);
        assert_eq!(zero_threads.config.input_desc[0].threads, 1);
    }

    #[test]
    fn compact_headers_keep_cutoffs_separate_from_version_and_size() {
        let dir = std::env::temp_dir().join(format!("kmc_compact_headers_{}", std::process::id()));
        let db = dir.join("fixture");
        write_small_kmc2_fixture(&db);
        let header = ckmer_file_header_ckmer_file_header(db.to_str().unwrap()).unwrap();
        assert_eq!(header.header_offset, 41);
        assert_eq!(header.max_count, 255);
        write_small_kmc1_fixture(&db);
        let pre = db.with_extension("kmc_pre");
        let mut data = std::fs::read(&pre).unwrap();
        let start = data.len() - 8 - 41;
        data[start + 33..start + 37].copy_from_slice(&2u32.to_le_bytes());
        std::fs::write(&pre, data).unwrap();
        let header = ckmer_file_header_ckmer_file_header(db.to_str().unwrap()).unwrap();
        assert_eq!(header.max_count, (2u64 << 32) + 255);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[cfg(feature = "cli")]
    #[test]
    fn filter_preserves_wide_kmc1_counts_and_maximum() {
        let dir = std::env::temp_dir().join(format!("kmc_wide_filter_{}", std::process::id()));
        let db = dir.join("fixture");
        write_small_kmc1_fixture(&db);
        let pre = db.with_extension("kmc_pre");
        let mut data = std::fs::read(&pre).unwrap();
        let start = data.len() - 8 - 41;
        data[start + 8..start + 12].copy_from_slice(&8u32.to_le_bytes());
        data[start + 33..start + 37].copy_from_slice(&1u32.to_le_bytes());
        std::fs::write(&pre, data).unwrap();
        let mut suf = b"KMCS".to_vec();
        suf.push(0b0110_1100);
        suf.extend_from_slice(&(1u64 << 32).to_le_bytes());
        suf.extend_from_slice(b"KMCS");
        std::fs::write(db.with_extension("kmc_suf"), suf).unwrap();
        let reads = dir.join("reads.fa");
        let output = dir.join("filtered.fa");
        std::fs::write(
            &reads,
            b">r
ACGTA
",
        )
        .unwrap();
        let mut parser = cparameters_parser_cparameters_parser(vec![
            "kmc_tools".into(),
            "filter".into(),
            db.to_string_lossy().into_owned(),
            "-cx4294967296".into(),
            reads.to_string_lossy().into_owned(),
            "-fa".into(),
            "-ci1".into(),
            output.to_string_lossy().into_owned(),
        ]);
        cparameters_parser_parse(&mut parser).unwrap();
        assert!(cparameters_parser_validate_input_dbs(&mut parser).unwrap());
        assert_eq!(parser.config.input_desc[0].cutoff_max, 1u64 << 32);
        assert!(filter(&mut parser.config).unwrap());
        assert_eq!(
            std::fs::read(&output).unwrap(),
            b">r
ACGTA
"
        );
        parser.config.input_desc[0].cutoff_max -= 1;
        assert!(filter(&mut parser.config).unwrap());
        assert!(std::fs::read(&output).unwrap().is_empty());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn kmer_file_header_reads_kmc_pre_and_detects_kff_marker() {
        fn push_u32(buf: &mut Vec<u8>, val: u32) {
            buf.extend_from_slice(&val.to_le_bytes());
        }

        let prefix = std::env::temp_dir().join(format!("kmc_header_{}", std::process::id()));
        let mut data = Vec::new();
        data.extend_from_slice(b"KMCP");
        push_u32(&mut data, 31);
        push_u32(&mut data, 0);
        push_u32(&mut data, 2);
        push_u32(&mut data, 5);
        push_u32(&mut data, 3);
        push_u32(&mut data, 100);
        data.extend_from_slice(&((1u64 << 32) + 12345).to_le_bytes());
        data.push(0);
        data.extend_from_slice(&[0, 0, 0]);
        push_u32(&mut data, 1);
        let header_offset = data.len() as u32;
        push_u32(&mut data, 0x100);
        push_u32(&mut data, header_offset);
        data.extend_from_slice(b"KMCP");
        std::fs::write(prefix.with_extension("kmc_pre"), &data).unwrap();

        let header = ckmer_file_header_ckmer_file_header(prefix.to_str().unwrap()).unwrap();
        assert_eq!(header.kmer_file_type, KmerFileType::Kmc1);
        assert_eq!(header.kmer_len, 31);
        assert_eq!(header.counter_size, 2);
        assert_eq!(header.lut_prefix_len, 5);
        assert_eq!(header.min_count, 3);
        assert_eq!(header.max_count, (1u64 << 32) + 100);
        assert_eq!(header.total_kmers, (1u64 << 32) + 12345);
        assert!(header.both_strands);
        assert_eq!(header.encoding, 0b0001_1011);
        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();

        let prefix = std::env::temp_dir().join(format!("kmc_header_kmc2_{}", std::process::id()));
        let mut data = Vec::new();
        data.extend_from_slice(b"KMCP");
        push_u32(&mut data, 32);
        push_u32(&mut data, 0);
        push_u32(&mut data, 1);
        push_u32(&mut data, 32);
        push_u32(&mut data, 32);
        push_u32(&mut data, 1);
        push_u32(&mut data, 255);
        data.extend_from_slice(&123u64.to_le_bytes());
        data.push(0);
        data.extend_from_slice(&[0, 0, 0]);
        push_u32(&mut data, 0);
        let header_offset = data.len() as u32;
        push_u32(&mut data, 0x200);
        push_u32(&mut data, header_offset);
        data.extend_from_slice(b"KMCP");
        std::fs::write(prefix.with_extension("kmc_pre"), &data).unwrap();

        assert!(
            ckmer_file_header_ckmer_file_header(prefix.to_str().unwrap())
                .unwrap_err()
                .contains("invalid KMC2 prefix layout")
        );
        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();

        let kff = std::env::temp_dir().join(format!("kmc_header_{}.kff", std::process::id()));
        std::fs::write(&kff, b"KFFpayloadKFF").unwrap();
        let mut fname = kff.with_extension("").to_string_lossy().to_string();
        assert!(ckmer_file_header_is_kff_file(&mut fname));
        assert!(fname.ends_with(".kff"));
        std::fs::remove_file(kff).unwrap();

        let missing_prefix =
            std::env::temp_dir().join(format!("kmc_header_missing_{}", std::process::id()));
        assert_eq!(
            ckmer_file_header_ckmer_file_header(missing_prefix.to_str().unwrap()).unwrap_err(),
            format!(
                "Error: Cannot open file {}.kmc_pre\n",
                missing_prefix.to_string_lossy()
            )
        );

        let bad_prefix =
            std::env::temp_dir().join(format!("kmc_header_bad_{}", std::process::id()));
        std::fs::write(bad_prefix.with_extension("kmc_pre"), b"BAD!payloadKMCP").unwrap();
        assert_eq!(
            ckmer_file_header_ckmer_file_header(bad_prefix.to_str().unwrap()).unwrap_err(),
            format!(
                "Error: wrong start marker in {}.kmc_pre\n",
                bad_prefix.to_string_lossy()
            )
        );
        std::fs::remove_file(bad_prefix.with_extension("kmc_pre")).unwrap();

        let short_end_prefix =
            std::env::temp_dir().join(format!("kmc_header_short_end_{}", std::process::id()));
        std::fs::write(short_end_prefix.with_extension("kmc_pre"), b"KMCPxxx").unwrap();
        assert_eq!(
            ckmer_file_header_ckmer_file_header(short_end_prefix.to_str().unwrap()).unwrap_err(),
            format!(
                "Error: wrong end marker in {}.kmc_pre\n",
                short_end_prefix.to_string_lossy()
            )
        );
        std::fs::remove_file(short_end_prefix.with_extension("kmc_pre")).unwrap();
    }

    #[test]
    fn kff_info_reader_parses_indexed_variable_and_raw_sections() {
        fn push_be_u64(buf: &mut Vec<u8>, val: u64) {
            buf.extend_from_slice(&val.to_be_bytes());
        }

        fn push_be_i64(buf: &mut Vec<u8>, val: i64) {
            buf.extend_from_slice(&val.to_be_bytes());
        }

        let path = std::env::temp_dir().join(format!("kmc_info_{}.kff", std::process::id()));
        let mut data = Vec::new();
        data.extend_from_slice(b"KFF");
        data.extend_from_slice(&[1, 0, 0, 1, 0]);
        data.extend_from_slice(&0u32.to_be_bytes());

        data.push(b'i');
        push_be_u64(&mut data, 2);
        data.push(b'v');
        push_be_i64(&mut data, 0);
        data.push(b'r');
        push_be_i64(&mut data, 65);
        push_be_u64(&mut data, 0);

        data.push(b'v');
        push_be_u64(&mut data, 4);
        data.extend_from_slice(b"k\0");
        push_be_u64(&mut data, 5);
        data.extend_from_slice(b"max\0");
        push_be_u64(&mut data, 1);
        data.extend_from_slice(b"data_size\0");
        push_be_u64(&mut data, 2);
        data.extend_from_slice(b"ordered\0");
        push_be_u64(&mut data, 1);

        data.push(b'r');
        push_be_u64(&mut data, 7);
        data.extend_from_slice(&[0; 7 * 4]);
        data.extend_from_slice(b"KFF");
        std::fs::write(&path, &data).unwrap();

        let reader = ckffinfo_reader_ckffinfo_reader(path.to_str().unwrap()).unwrap();
        assert_eq!(reader.index.len(), 2);
        assert_eq!(reader.kff_file_struct.scopes.len(), 1);
        let scope = &reader.kff_file_struct.scopes[0];
        assert_eq!(scope.kmer_size, 5);
        assert_eq!(scope.max_in_block, 1);
        assert_eq!(scope.data_size, 2);
        assert!(scope.ordered);
        assert_eq!(scope.data_sections.len(), 1);
        assert_eq!(scope.data_sections[0].type_, KFFDataSectionType::RAW);
        assert_eq!(scope.data_sections[0].nb_blocks, 7);

        let header = ckmer_file_header_ckmer_file_header(path.to_str().unwrap()).unwrap();
        assert_eq!(header.kmer_file_type, KmerFileType::Kff1);
        assert_eq!(header.kmer_len, 5);
        assert_eq!(header.counter_size, 2);
        assert_eq!(header.min_count, 1);
        assert_eq!(header.max_count, u32::MAX as u64);

        let payload = scope.data_sections[0].data_start_pos as usize;
        data.remove(payload);
        std::fs::write(&path, &data).unwrap();
        assert_eq!(
            ckmer_file_header_ckmer_file_header(path.to_str().unwrap()).unwrap_err(),
            "Error: truncated KFF raw section"
        );

        let short_path = path.with_file_name(format!("kmc_info_short_{}.kff", std::process::id()));
        std::fs::write(&short_path, b"KFFx").unwrap();
        assert_eq!(
            ckffinfo_reader_ckffinfo_reader(short_path.to_str().unwrap()).unwrap_err(),
            format!(
                "Error: missing KFF marker at the end of file {}",
                short_path.to_str().unwrap()
            )
        );
        std::fs::remove_file(short_path).unwrap();

        let minimizer_path = path.with_extension("minimizer");
        let mut minimizer_data = vec![0xab, 0x02];
        minimizer_data.extend_from_slice(&3u64.to_be_bytes());
        std::fs::write(&minimizer_path, minimizer_data).unwrap();
        let mut minimizer_reader = ckffinfo_reader {
            file: Some(BufReader::new(File::open(&minimizer_path).unwrap())),
            kff_file_struct: ckfffile_struct {
                scopes: vec![ckffvariables {
                    kmer_size: 5,
                    max_in_block: 8,
                    data_size: 2,
                    minimizer_size: 5,
                    ordered: true,
                    data_sections: Vec::new(),
                }],
                ..ckfffile_struct::default()
            },
            ..ckffinfo_reader::default()
        };
        ckffinfo_reader_read_minimizer_section(&mut minimizer_reader).unwrap();
        let section = &minimizer_reader.kff_file_struct.scopes[0].data_sections[0];
        assert_eq!(section.type_, KFFDataSectionType::MINIMIZER);
        assert_eq!(section.minimizer, vec![0xab, 0x02]);
        assert_eq!(section.nb_blocks, 3);
        drop(minimizer_reader);
        std::fs::remove_file(minimizer_path).unwrap();

        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn fastq_reader_reads_plain_files_and_line_utilities_match_cpp() {
        let file = std::env::temp_dir().join(format!("kmc_fastq_{}.fq", std::process::id()));
        std::fs::write(&file, b"@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n").unwrap();

        let mut reader = cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        assert_eq!(reader.part_size, 1 << 23);
        assert!(cfastq_reader_set_names(
            &mut reader,
            file.to_string_lossy().to_string()
        ));
        assert_eq!(reader.mode, FastqReaderMode::Plain);
        assert!(!cfastq_reader_set_part_size(&mut reader, 1 << 19));
        assert!(cfastq_reader_set_part_size(&mut reader, 1 << 20));
        assert!(cfastq_reader_open_files(&mut reader));
        assert!(!cfastq_reader_set_part_size(&mut reader, 1 << 20));

        let part = cfastq_reader_get_part(&mut reader).unwrap().unwrap();
        assert_eq!(part, b"@r1\nACGT\n+\n!!!!\n@r2\nTGCA\n+\n####\n");
        assert!(cfastq_reader_get_part(&mut reader).unwrap().is_none());
        assert!(cfastq_reader_is_eof(&reader));
        cfastq_reader_destructor_cfastq_reader(&mut reader);
        std::fs::remove_file(&file).unwrap();

        let gz_file = std::env::temp_dir().join(format!("kmc_fastq_{}.fq.gz", std::process::id()));
        let gz_out = std::fs::File::create(&gz_file).unwrap();
        let mut encoder = flate2::write::GzEncoder::new(gz_out, flate2::Compression::default());
        std::io::Write::write_all(&mut encoder, b"@gz\nAAAA\n+\nIIII\n").unwrap();
        encoder.finish().unwrap();

        let mut gz_reader = cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        cfastq_reader_set_names(&mut gz_reader, gz_file.to_string_lossy().to_string());
        assert_eq!(gz_reader.mode, FastqReaderMode::Gzip);
        assert!(cfastq_reader_open_files(&mut gz_reader));
        assert_eq!(
            cfastq_reader_get_part(&mut gz_reader).unwrap().unwrap(),
            b"@gz\nAAAA\n+\nIIII\n"
        );
        assert!(cfastq_reader_get_part(&mut gz_reader).unwrap().is_none());
        cfastq_reader_destructor_cfastq_reader(&mut gz_reader);
        std::fs::remove_file(gz_file).unwrap();

        let mut named_plus_reader =
            cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        named_plus_reader.opened = true;
        named_plus_reader.part_size = 20;
        named_plus_reader.data = b"@r1\nAC\n+r1\n!!\n@r2\nGT\n+r2\n##\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut named_plus_reader)
                .unwrap()
                .unwrap(),
            b"@r1\nAC\n+r1\n!!\n"
        );

        let streaming_file = file.with_extension("stream.fq");
        std::fs::write(&streaming_file, &named_plus_reader.data).unwrap();
        let mut streaming = cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        cfastq_reader_set_names(
            &mut streaming,
            streaming_file.to_string_lossy().into_owned(),
        );
        streaming.part_size = 20;
        assert!(cfastq_reader_open_files(&mut streaming));
        assert_eq!(
            cfastq_reader_get_part(&mut streaming).unwrap().unwrap(),
            b"@r1\nAC\n+r1\n!!\n"
        );
        assert_eq!(
            cfastq_reader_get_part(&mut streaming).unwrap().unwrap(),
            b"@r2\nGT\n+r2\n##\n"
        );
        assert!(cfastq_reader_get_part(&mut streaming).unwrap().is_none());
        cfastq_reader_destructor_cfastq_reader(&mut streaming);
        std::fs::remove_file(streaming_file).unwrap();

        let mut mixed_eol_named_plus_reader =
            cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        mixed_eol_named_plus_reader.opened = true;
        mixed_eol_named_plus_reader.part_size = 1 << 20;
        mixed_eol_named_plus_reader.data = b"@r1\nAC\n+r1\r!!\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut mixed_eol_named_plus_reader).unwrap_err(),
            "Error: Wrong input file!\n"
        );

        let mut bad_named_plus_reader =
            cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        bad_named_plus_reader.opened = true;
        bad_named_plus_reader.part_size = 20;
        bad_named_plus_reader.data = b"@r1\nAC\n+other\n!!\n@r2\nGT\n+r2\n##\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut bad_named_plus_reader).unwrap_err(),
            "Error: Wrong input file!\n"
        );

        let mut bad_final_fastq =
            cfastq_reader_cfastq_reader(FilteringFileType::Fastq, 64 << 20, 21);
        bad_final_fastq.opened = true;
        bad_final_fastq.part_size = 1 << 20;
        bad_final_fastq.data = b"@r1\nAC\n+\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut bad_final_fastq).unwrap_err(),
            "Error: Wrong input file!\n"
        );

        let mut bad_final_fasta =
            cfastq_reader_cfastq_reader(FilteringFileType::Fasta, 64 << 20, 21);
        bad_final_fasta.opened = true;
        bad_final_fasta.part_size = 1 << 20;
        bad_final_fasta.data = b"ACGT\nTGCA\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut bad_final_fasta).unwrap_err(),
            "Error: Wrong input file!\n"
        );

        let mut fasta_reader = cfastq_reader_cfastq_reader(FilteringFileType::Fasta, 64 << 20, 21);
        fasta_reader.opened = true;
        fasta_reader.part_size = 12;
        fasta_reader.data = b">r1\nAC\n>r2\nGT\n".to_vec();
        assert_eq!(
            cfastq_reader_get_part(&mut fasta_reader).unwrap().unwrap(),
            b">r1\nAC\n"
        );
        assert_eq!(
            cfastq_reader_get_part(&mut fasta_reader).unwrap().unwrap(),
            b">r2\nGT\n"
        );
        assert!(cfastq_reader_get_part(&mut fasta_reader).unwrap().is_none());

        let mut start = 1;
        let mut end = 2;
        let mut at = 0;
        cfastq_reader_get_full_line_from_end(&mut start, &mut end, b"", &mut at);
        assert_eq!((start, end, at), (0, 0, -1));
        assert!(!cfastq_reader_skip_next_eol(b"abc", &mut at, 3));
        assert!(!cfastq_reader_skip_next_eol(b"abc", &mut 0, 10));
        let buf = b"abc\r\n\nsecond\nthird";
        let mut pos = 0;
        assert!(cfastq_reader_skip_next_eol(buf, &mut pos, buf.len() as i64));
        assert_eq!(pos, 6);

        let mut line_start = 0;
        let mut line_end = 0;
        let mut pos = buf.len() as i64 - 1;
        cfastq_reader_get_full_line_from_end(&mut line_start, &mut line_end, buf, &mut pos);
        assert_eq!((line_start, line_end), (6, 13));
    }

    #[test]
    fn fastq_writer_process_writes_all_parts_and_wrapper_delegates() {
        let file = std::env::temp_dir().join(format!("kmc_fastq_writer_{}.fq", std::process::id()));
        let mut writer = cfastq_writer_cfastq_writer(
            file.to_string_lossy().to_string(),
            vec![b"abc".to_vec(), b"def\n".to_vec()],
        );
        cfastq_writer_process(&mut writer).unwrap();
        assert_eq!(std::fs::read(&file).unwrap(), b"abcdef\n");
        assert!(writer.filtered_parts.is_empty());

        let mut wrapper = cwfastq_writer_cwfastq_writer(cfastq_writer_cfastq_writer(
            file.to_string_lossy().to_string(),
            vec![b"xyz".to_vec()],
        ));
        cwfastq_writer_operator(&mut wrapper).unwrap();
        assert_eq!(std::fs::read(&file).unwrap(), b"xyz");
        std::fs::remove_file(file).unwrap();
    }

    #[test]
    fn cwfastq_reader_operator_reads_each_input_and_marks_completed() {
        let file = std::env::temp_dir().join(format!("kmc_cwfastq_{}.fq", std::process::id()));
        let gz_file =
            std::env::temp_dir().join(format!("kmc_cwfastq_{}.fq.gz", std::process::id()));
        std::fs::write(&file, b"@r\nAC\n+\n!!\n").unwrap();
        let gz_out = std::fs::File::create(&gz_file).unwrap();
        let mut encoder = flate2::write::GzEncoder::new(gz_out, flate2::Compression::default());
        std::io::Write::write_all(&mut encoder, b"@g\nGT\n+\n##\n").unwrap();
        encoder.finish().unwrap();
        let params = cfiltering_params {
            input_srcs: vec![
                file.to_string_lossy().to_string(),
                gz_file.to_string_lossy().to_string(),
                "missing.fq".to_string(),
            ],
            input_file_type: FilteringFileType::Fastq,
            fastq_buffer_size: 1 << 20,
            kmer_len: 2,
            ..cfiltering_params::default()
        };
        let mut reader = cwfastq_reader_cwfastq_reader(&params);
        cwfastq_reader_operator(&mut reader).unwrap();
        assert!(reader.completed);
        assert_eq!(
            reader.parts,
            vec![b"@r\nAC\n+\n!!\n".to_vec(), b"@g\nGT\n+\n##\n".to_vec()]
        );
        assert_eq!(reader.errors, ["Error: Cannot open file missing.fq\n"]);
        cwfastq_reader_destructor_cwfastq_reader(reader);
        std::fs::remove_file(file).unwrap();
        std::fs::remove_file(gz_file).unwrap();
    }

    #[test]
    fn fastq_filter_parses_records_filters_trims_and_hard_masks() {
        let mut counters = HashMap::new();
        counters.insert("ACGTAC".to_string(), vec![1, 0, 2]);
        let params = cfiltering_params {
            kmer_len: 4,
            n_min_kmers: 1,
            n_max_kmers: 2,
            ..cfiltering_params::default()
        };
        let mut filter = cfastq_filter_cfastq_filter(&params, Vec::new(), counters);
        filter.input_part = b"@r1\nACGTAC\n+\n!!!!!!\n".to_vec();
        filter.input_part_size = filter.input_part.len() as u64;
        assert!(cfastq_filter_next_seq_fastq(&mut filter));
        assert_eq!(
            filter.seq_desc,
            seq_desc {
                read_header_start: 0,
                read_header_end: 3,
                read_start: 4,
                read_end: 10,
                quality_header_start: 11,
                quality_header_end: 12,
                quality_start: 13,
                quality_end: 19,
                end: 20,
            }
        );
        assert!(cfastq_filter_filter_read(&mut filter));
        assert_eq!(filter.read, "ACGTAC");
        assert!(cfastq_filter_filter_read_trim(&mut filter));
        assert_eq!(filter.trim_len, 4);
        assert_eq!(get_req_size(&filter), 20);
        assert_eq!(get_req_size_cbc867d2(&filter), 11);
        assert_eq!(get_req_size_bb897d00(&filter), 20);
        assert_eq!(get_req_size_5c1b02ae(&filter), 16);
        assert_eq!(get_req_size_20d77d5b(&filter), 9);
        assert_eq!(get_req_size_64797e9c(&filter), 9);
        assert_eq!(get_req_size_2e5c77eb(&filter), 20);
        assert_eq!(get_req_size_03508d83(&filter), 11);
        assert_eq!(get_req_size_9cf944ba(&filter), 11);

        let mut wrap_size_filter = filter.clone();
        wrap_size_filter.seq_desc.quality_header_start = 2;
        wrap_size_filter.seq_desc.read_header_start = 10;
        assert_eq!(get_req_size_cbc867d2(&wrap_size_filter), u64::MAX - 7);

        filter.output_part.clear();
        filter.output_part_pos = 0;
        cfastq_filter_hard_mask(&mut filter);
        assert_eq!(filter.output_part, b"ANNNNC\n");

        let mut float_filter = filter.clone();
        float_filter.use_float_value = true;
        float_filter.f_min_kmers = 0.5;
        float_filter.f_max_kmers = 1.0;
        assert!(cfastq_filter_filter_read(&mut float_filter));
        float_filter.f_min_kmers = 1.0;
        assert!(!cfastq_filter_filter_read(&mut float_filter));

        let mut short_float = cfastq_filter_cfastq_filter(
            &cfiltering_params {
                kmer_len: 4,
                use_float_value: true,
                f_min_kmers: 0.0000001,
                f_max_kmers: 1.0,
                ..cfiltering_params::default()
            },
            Vec::new(),
            HashMap::new(),
        );
        short_float.input_part = b"@s\nAC\n+\n!!\n".to_vec();
        short_float.input_part_size = short_float.input_part.len() as u64;
        assert!(cfastq_filter_next_seq_fastq(&mut short_float));
        assert!(!cfastq_filter_filter_read(&mut short_float));

        let mut long_trim = filter.clone();
        long_trim
            .counter_lookup
            .insert("ACGTAC".to_string(), vec![1; 5]);
        assert!(cfastq_filter_filter_read_trim(&mut long_trim));
        assert_eq!(long_trim.trim_len, 6);

        let mut fasta = cfastq_filter_cfastq_filter(&params, Vec::new(), HashMap::new());
        fasta.input_part = b">r1\nACGT\n".to_vec();
        fasta.input_part_size = fasta.input_part.len() as u64;
        assert!(cfastq_filter_next_seq_fasta(&mut fasta));
        assert_eq!(fasta.seq_desc.read_header_start, 0);
        assert_eq!(fasta.seq_desc.read_start, 4);
        assert_eq!(fasta.seq_desc.read_end, 8);

        let mut bad_fasta = cfastq_filter_cfastq_filter(&params, Vec::new(), HashMap::new());
        bad_fasta.input_part = b">r1\nACGT\x1f>r2\nTTTT\n".to_vec();
        bad_fasta.input_part_size = bad_fasta.input_part.len() as u64;
        assert!(!cfastq_filter_next_seq_fasta(&mut bad_fasta));

        let mut eof_fasta = cfastq_filter_cfastq_filter(&params, Vec::new(), HashMap::new());
        eof_fasta.input_part = b">r1\nACGT\x1f".to_vec();
        eof_fasta.input_part_size = eof_fasta.input_part.len() as u64;
        assert!(cfastq_filter_next_seq_fasta(&mut eof_fasta));
    }

    #[test]
    fn fastq_filter_process_dispatches_normal_trim_and_hard_mask_modes() {
        let mut counters = HashMap::new();
        counters.insert("ACGTAC".to_string(), vec![1, 1, 0]);
        counters.insert("TTTT".to_string(), vec![0]);

        let params = cfiltering_params {
            input_file_type: FilteringFileType::Fastq,
            output_file_type: FilteringFileType::Fasta,
            kmer_len: 4,
            n_min_kmers: 1,
            n_max_kmers: 3,
            mem_part_pmm_fastq_reader: 1 << 20,
            ..cfiltering_params::default()
        };
        let mut filter = cfastq_filter_cfastq_filter(
            &params,
            vec![b"@r1\nACGTAC\n+\n!!!!!!\n@r2\nTTTT\n+\n####\n".to_vec()],
            counters.clone(),
        );
        cfastq_filter_process(&mut filter).unwrap();
        assert!(filter.completed);
        assert!(filter.input_parts.is_empty());
        assert_eq!(filter.filtered_parts, vec![b">r1\nACGTAC\n".to_vec()]);
        assert_eq!(filter.input_part.first().copied(), Some(b'>'));

        let mut trim_params = params.clone();
        trim_params.filter_mode = FilterMode::Trim;
        trim_params.output_file_type = FilteringFileType::Fastq;
        let mut trim = cfastq_filter_cfastq_filter(
            &trim_params,
            vec![b"@r1\nACGTAC\n+\n!!!!!!\n".to_vec()],
            counters.clone(),
        );
        cfastq_filter_process(&mut trim).unwrap();
        assert_eq!(
            trim.filtered_parts,
            vec![b"@r1\nACGTA\n+\n!!!!!\n".to_vec()]
        );

        let mut mask_params = params.clone();
        mask_params.filter_mode = FilterMode::HardMask;
        mask_params.output_file_type = FilteringFileType::Fasta;
        let mask = cfastq_filter_cfastq_filter(
            &mask_params,
            vec![b"@r1\nACGTAC\n+\n!!!!!!\n".to_vec()],
            counters,
        );
        let mut wrapper = cwfastq_filter_cwfastq_filter(mask);
        cwfastq_filter_operator(&mut wrapper).unwrap();
        assert_eq!(
            wrapper.filter.as_ref().unwrap().filtered_parts,
            vec![b">r1\nACNNNN\n".to_vec()]
        );
        assert_eq!(
            wrapper.filter.as_ref().unwrap().input_part.first().copied(),
            Some(b'>')
        );

        let missing_mask = cfastq_filter_cfastq_filter(
            &mask_params,
            vec![b"@r2\nTTTTTT\n+\n######\n".to_vec()],
            HashMap::new(),
        );
        let mut wrapper = cwfastq_filter_cwfastq_filter(missing_mask);
        cwfastq_filter_operator(&mut wrapper).unwrap();
        assert_eq!(
            wrapper.filter.as_ref().unwrap().filtered_parts,
            vec![b">r2\nNNNNNN\n".to_vec()]
        );

        let mut zero_trim_params = trim_params.clone();
        zero_trim_params.n_min_kmers = 0;
        let mut zero_trim = cfastq_filter_cfastq_filter(
            &zero_trim_params,
            vec![b"@r3\nGGGG\n+\n!!!!\n".to_vec()],
            HashMap::new(),
        );
        cfastq_filter_process(&mut zero_trim).unwrap();
        assert_eq!(
            zero_trim.filtered_parts,
            vec![b"@r3\nGGGG\n+\n!!!!\n".to_vec()]
        );

        let mut unsupported_mask_params = params.clone();
        unsupported_mask_params.filter_mode = FilterMode::HardMask;
        unsupported_mask_params.input_file_type = FilteringFileType::Fasta;
        unsupported_mask_params.output_file_type = FilteringFileType::Fastq;
        let mut unsupported_mask = cfastq_filter_cfastq_filter(
            &unsupported_mask_params,
            vec![b">r\nACGT\n".to_vec()],
            HashMap::new(),
        );
        cfastq_filter_process(&mut unsupported_mask).unwrap();
        assert!(!unsupported_mask.completed);
        assert!(unsupported_mask.filtered_parts.is_empty());
    }

    #[test]
    fn fastq_filter_process_splits_output_parts_on_part_size() {
        let mut counters = HashMap::new();
        counters.insert("AC".to_string(), vec![1]);
        counters.insert("GT".to_string(), vec![1]);
        let params = cfiltering_params {
            input_file_type: FilteringFileType::Fastq,
            output_file_type: FilteringFileType::Fasta,
            kmer_len: 2,
            n_min_kmers: 1,
            n_max_kmers: 2,
            mem_part_pmm_fastq_reader: 10,
            ..cfiltering_params::default()
        };
        let mut filter = cfastq_filter_cfastq_filter(
            &params,
            vec![b"@r1\nAC\n+\n!!\n@r2\nGT\n+\n##\n".to_vec()],
            counters,
        );
        cfastq_filter_process(&mut filter).unwrap();
        assert_eq!(
            filter.filtered_parts,
            vec![b">r1\nAC\n".to_vec(), b">r2\nGT\n".to_vec()]
        );

        let mut oversized_counters = HashMap::new();
        oversized_counters.insert("ACGT".to_string(), vec![1, 1, 1]);
        let oversized_params = cfiltering_params {
            input_file_type: FilteringFileType::Fastq,
            output_file_type: FilteringFileType::Fasta,
            kmer_len: 2,
            n_min_kmers: 1,
            n_max_kmers: 3,
            mem_part_pmm_fastq_reader: 4,
            ..cfiltering_params::default()
        };
        let mut oversized = cfastq_filter_cfastq_filter(
            &oversized_params,
            vec![b"@r\nACGT\n+\n!!!!\n".to_vec()],
            oversized_counters,
        );
        cfastq_filter_process(&mut oversized).unwrap();
        assert_eq!(
            oversized.filtered_parts,
            vec![Vec::new(), b">r\nACGT\n".to_vec()]
        );
    }

    #[test]
    fn counter_builder_build_counter_matches_mask_and_advance_contract() {
        let buffer = [0x34, 0x12, 0xaa, 0xbb, 0xcc];
        let mut pos = 0;
        let mut counter = 0;
        ccounter_builder::build_counter(&mut counter, &buffer, &mut pos, 2, 0xffff, true);
        assert_eq!(counter, 0x1234);
        assert_eq!(pos, 2);

        ccounter_builder::build_counter(&mut counter, &buffer, &mut pos, 0, 0, true);
        assert_eq!(counter, 1);
        assert_eq!(pos, 2);

        let mut pos = 0;
        ccounter_builder::build_counter(
            &mut counter,
            &[0x12, 0x34, 0, 0],
            &mut pos,
            2,
            0xffff,
            false,
        );
        assert_eq!(counter, 0);
        assert_eq!(pos, 2);
    }

    #[test]
    fn two_arg_operations_match_sorted_bundle_contracts() {
        let left = vec![
            ("AAA".to_string(), 5),
            ("CCC".to_string(), 7),
            ("TTT".to_string(), 11),
        ];
        let right = vec![
            ("CCC".to_string(), 3),
            ("GGG".to_string(), 13),
            ("TTT".to_string(), 17),
        ];

        let bundle_from_records = |records: Vec<(String, u32)>| {
            let mut bundle = cbundle_cbundle(records.len() as u32);
            for (kmer, counter) in records {
                cbundle_insert(&mut bundle, kmer, counter);
            }
            bundle
        };
        let collect = |input: cinput| {
            let mut bundle = cbundle_cbundle(2);
            bundle.input = Some(Box::new(input));
            let mut progress = cpercent_progress::default();
            let mut out = Vec::new();
            while !cbundle_finished(&mut bundle, &mut progress) {
                out.push((
                    cbundle_top_kmer(&bundle).unwrap().to_owned(),
                    cbundle_top_counter(&bundle).unwrap(),
                ));
                cbundle_pop(&mut bundle);
            }
            (out, bundle)
        };
        let left = bundle_from_records(left);
        let right = bundle_from_records(right);

        let union = cunion_cunion(left.clone(), right.clone(), CounterOpType::Sum);
        let (out, bundle) = collect(cinput::Union(union));
        assert_eq!(
            out,
            vec![
                ("AAA".to_string(), 5),
                ("CCC".to_string(), 10),
                ("GGG".to_string(), 13),
                ("TTT".to_string(), 28),
            ]
        );
        assert!(
            matches!(bundle.input.as_deref(), Some(cinput::Union(union)) if union.base.finished)
        );

        let intersection =
            cintersection_cintersection(left.clone(), right.clone(), CounterOpType::Min);
        let (out, bundle) = collect(cinput::Intersection(intersection));
        assert_eq!(out, vec![("CCC".to_string(), 3), ("TTT".to_string(), 11)]);
        assert!(
            matches!(bundle.input.as_deref(), Some(cinput::Intersection(intersection)) if intersection.base.ignored_rest)
        );

        let ksub = ckmers_subtract_ckmers_subtract(left.clone(), right.clone());
        let (out, _) = collect(cinput::KmersSubtract(ksub));
        assert_eq!(out, vec![("AAA".to_string(), 5)]);

        let csub =
            ccounters_subtract_ccounters_subtract(left.clone(), right.clone(), CounterOpType::Diff);
        let (out, _) = collect(cinput::CountersSubtract(csub));
        assert_eq!(out, vec![("AAA".to_string(), 5), ("CCC".to_string(), 4)]);

        let mut progress = cpercent_progress::default();
        let mut comparer = ccomparer_ccomparer(left.clone(), left.clone());
        assert!(ccomparer_equals(&mut comparer, &mut progress));
        let mut comparer = ccomparer_ccomparer(left, right);
        assert!(!ccomparer_equals(&mut comparer, &mut progress));
    }

    #[test]
    fn bundle_data_and_output_bundle_match_buffer_contracts() {
        let mut data = cbundle_data_cbundle_data(2);
        assert!(cbundle_data_empty(&data));
        cbundle_data_insert(&mut data, "AAA".to_string(), 3);
        cbundle_data_insert(&mut data, "CCC".to_string(), 5);
        cbundle_data_insert(&mut data, "GGG".to_string(), 7);
        assert!(cbundle_data_full(&data));
        assert_eq!(cbundle_data_top_kmer(&data), Some("AAA"));
        assert_eq!(cbundle_data_top_counter(&data), Some(3));
        assert_eq!(cbundle_data_nrec_left(&data), 2);
        cbundle_data_pop(&mut data);
        assert_eq!(cbundle_data_top_kmer(&data), Some("CCC"));
        assert_eq!(cbundle_data_nrec_left(&data), 1);
        cbundle_data_pop(&mut data);
        cbundle_data_pop(&mut data);
        assert_eq!(data.get_pos, 2);
        assert_eq!(cbundle_data_nrec_left(&data), 0);
        cbundle_data_clear(&mut data);
        assert!(cbundle_data_empty(&data));
        assert_eq!(cbundle_data_top_kmer(&data), None);
        assert_eq!(cbundle_data_top_counter(&data), None);

        let mut bundle = cbundle_cbundle(2);
        cbundle_insert(&mut bundle, "AAA".to_string(), 1);
        assert_eq!(cbundle_top_kmer(&bundle), Some("AAA"));
        assert_eq!(cbundle_top_counter(&bundle), Some(1));
        assert_eq!(cbundle_size(&bundle), 1);
        assert_eq!(cbundle_nrec_left(&bundle), 1);
        cbundle_ignore_rest(&mut bundle);
        assert!(cbundle_finished(
            &mut bundle,
            &mut cpercent_progress::default()
        ));
        assert!(bundle.ignored_rest);

        let mut output = coutput_bundle_coutput_bundle(SimpleOpType::Union, CounterOpType::Diff, 2);
        assert_eq!(coutput_bundle_get_counter(&output, 9, 4), 5);
        assert_eq!(coutput_bundle_get_counter(&output, 3, 4), 0);
        assert_eq!(coutput_bundle_get_op_type(&output), SimpleOpType::Union);
        output.counter_op = CounterOpType::Sum;
        assert_eq!(coutput_bundle_get_counter(&output, u32::MAX, 2), u32::MAX);
        output.counter_op = CounterOpType::Diff;
        coutput_bundle_insert_and_send_if_full(&mut output, "AAA".to_string(), 1, None).unwrap();
        assert!(output.sent_parts.is_empty());
        coutput_bundle_insert_and_send_if_full(&mut output, "CCC".to_string(), 2, None).unwrap();
        assert_eq!(
            output.sent_parts,
            vec![vec![("AAA".to_string(), 1), ("CCC".to_string(), 2)]]
        );
        coutput_bundle_insert_and_send_if_full(&mut output, "GGG".to_string(), 3, None).unwrap();
        coutput_bundle_notify_finish(&mut output, None).unwrap();
        assert_eq!(
            output.sent_parts,
            vec![
                vec![("AAA".to_string(), 1), ("CCC".to_string(), 2)],
                vec![("GGG".to_string(), 3)],
            ]
        );
    }

    #[test]
    fn translated_queues_preserve_push_pop_completion_contracts() {
        let mut suf = csuf_write_queue::default();
        csuf_write_queue_init(&mut suf, 4, 1);
        let mut first = vec![1, 2, 3];
        assert!(csuf_write_queue_push(&mut suf, &mut first, 3));
        assert!(first.is_empty());
        assert!(first.capacity() >= 4);
        let mut blocked = vec![9];
        assert!(!csuf_write_queue_push(&mut suf, &mut blocked, 1));
        assert_eq!(csuf_write_queue_pop(&mut suf), Some((vec![1, 2, 3], 3)));
        csuf_write_queue_mark_completed(&mut suf);
        assert_eq!(csuf_write_queue_pop(&mut suf), None);
        csuf_write_queue_mark_completed(&mut suf);
        assert_eq!(suf.n_writers, 0);

        let mut suff_buf_q = csuff_buf_queue_csuff_buf_queue(1, 4);
        let mut suffix_buff = vec![4, 5, 6, 7];
        assert!(csuff_buf_queue_push(&mut suff_buf_q, &mut suffix_buff, 4));
        assert_eq!(suffix_buff, vec![0; 20]);
        let mut suffix_out = Vec::new();
        assert_eq!(
            csuff_buf_queue_pop(&mut suff_buf_q, &mut suffix_out),
            Some(4)
        );
        assert_eq!(suffix_out, vec![4, 5, 6, 7]);
        csuff_buf_queue_mark_completed(&mut suff_buf_q);
        assert_eq!(csuff_buf_queue_pop(&mut suff_buf_q, &mut suffix_out), None);
        csuff_buf_queue_force_finish(&mut suff_buf_q);
        assert!(!csuff_buf_queue_push(&mut suff_buf_q, &mut suffix_out, 4));

        let mut suff_buf_q = csuff_buf_queue_csuff_buf_queue(1, 3);
        let mut suff_reader = csuff_buff_reader_csuff_buff_reader(5, 3, "tiny.kmc_suf");
        let mut bytes = std::io::Cursor::new(b"abcde");
        csuff_buff_reader_operator(&mut suff_reader, &mut bytes, &mut suff_buf_q).unwrap();
        assert!(!suff_buf_q.is_completed);
        let mut chunk = Vec::new();
        assert_eq!(csuff_buf_queue_pop(&mut suff_buf_q, &mut chunk), Some(3));
        assert_eq!(&chunk[..3], b"abc");
        csuff_buff_reader_operator(&mut suff_reader, &mut bytes, &mut suff_buf_q).unwrap();
        assert!(suff_buf_q.is_completed);
        assert_eq!(csuff_buf_queue_pop(&mut suff_buf_q, &mut chunk), Some(2));
        assert_eq!(&chunk[..2], b"de");
        assert_eq!(csuff_buf_queue_pop(&mut suff_buf_q, &mut chunk), None);

        let mut suffix_write_q = csuf_write_queue::default();
        csuf_write_queue_init(&mut suffix_write_q, 8, 2);
        let mut write_chunk = b"suffix".to_vec();
        assert!(csuf_write_queue_push(
            &mut suffix_write_q,
            &mut write_chunk,
            6
        ));
        csuf_write_queue_mark_completed(&mut suffix_write_q);
        let mut suffix_writer = ckmc1_suffix_file_writer_ckmc1_suffix_file_writer(Vec::new());
        ckmc1_suffix_file_writer_operator(&mut suffix_writer, &mut suffix_write_q).unwrap();
        assert_eq!(suffix_writer.output, b"suffix");

        let mut circ = ccircular_queue_ccircular_queue(2, 2);
        let mut one = cbundle_data_cbundle_data(2);
        cbundle_data_insert(&mut one, "AAA".to_string(), 1);
        assert!(ccircular_queue_push(&mut circ, &mut one));
        assert!(cbundle_data_empty(&one));
        let mut two = cbundle_data_cbundle_data(2);
        cbundle_data_insert(&mut two, "CCC".to_string(), 2);
        assert!(ccircular_queue_push(&mut circ, &mut two));
        assert!(circ.full);
        let mut out = cbundle_data::default();
        assert!(ccircular_queue_pop(&mut circ, &mut out));
        assert_eq!(cbundle_data_top_kmer(&out), Some("AAA"));
        assert!(!circ.full);
        out.get_pos = usize::MAX;
        cbundle_data_pop(&mut out);
        assert_eq!(out.get_pos, out.insert_pos);
        cbundle_data_insert(&mut one, "GGG".to_string(), 3);
        assert!(ccircular_queue_push(&mut circ, &mut one));
        assert_eq!(one.size, 2);
        ccircular_queue_mark_completed(&mut circ);
        assert!(ccircular_queue_pop(&mut circ, &mut out));
        assert_eq!(cbundle_data_top_kmer(&out), Some("CCC"));
        assert!(ccircular_queue_pop(&mut circ, &mut out));
        assert_eq!(cbundle_data_top_kmer(&out), Some("GGG"));
        assert!(!ccircular_queue_pop(&mut circ, &mut out));
        ccircular_queue_force_finish(&mut circ);
        assert!(!ccircular_queue_push(&mut circ, &mut out));

        let mut input_q =
            cinput_files_queue_cinput_files_queue(&["a.fq".to_string(), "b.fq".to_string()]);
        assert_eq!(
            cinput_files_queue_pop(&mut input_q),
            Some("a.fq".to_string())
        );
        assert_eq!(
            cinput_files_queue_pop(&mut input_q),
            Some("b.fq".to_string())
        );
        assert_eq!(cinput_files_queue_pop(&mut input_q), None);

        let mut pool = cmemory_pool_cmemory_pool(100, 24);
        assert_eq!(pool.n_parts_total, 4);
        assert_eq!(pool.part_size, 32);
        let first_part = cmemory_pool_reserve(&mut pool).unwrap();
        let second_part = cmemory_pool_reserve(&mut pool).unwrap();
        assert_eq!(pool.n_parts_free, 2);
        cmemory_pool_free(&mut pool, second_part);
        assert_eq!(cmemory_pool_reserve(&mut pool), Some(second_part));
        cmemory_pool_free(&mut pool, first_part);
        cmemory_pool_free(&mut pool, second_part);
        cmemory_pool_free(&mut pool, first_part);
        cmemory_pool_free(&mut pool, 99);
        assert_eq!(pool.n_parts_free, 6);
        assert_eq!(pool.stack.len(), 6);
        assert_eq!(cmemory_pool_reserve(&mut pool), Some(99));
        cmemory_pool_destructor_cmemory_pool(&mut pool);
        assert_eq!(pool.total_size, 128);
        assert_eq!(pool.part_size, 32);
        assert_eq!(pool.n_parts_total, 4);
        assert_eq!(pool.n_parts_free, 5);
        assert!(pool.parts.is_empty());

        let mut parts = cpart_queue_cpart_queue(2);
        assert!(cpart_queue_empty(&parts));
        cpart_queue_push(&mut parts, vec![1, 2], 2);
        assert!(!cpart_queue_empty(&parts));
        assert_eq!(cpart_queue_pop(&mut parts), Some((vec![1, 2], 2)));
        cpart_queue_mark_completed(&mut parts);
        assert!(!cpart_queue_completed(&parts));
        cpart_queue_mark_completed(&mut parts);
        assert!(cpart_queue_completed(&parts));
        assert!(!parts.is_completed);

        let queues = cfiltering_queues {
            input_files_queue: input_q,
            input_part_queue: parts.clone(),
            filtered_part_queue: cpart_queue_cpart_queue(0),
            pmm_fastq_reader: cmemory_pool_cmemory_pool(64, 16),
            pmm_fastq_filter: cmemory_pool_cmemory_pool(64, 16),
        };
        assert!(cpart_queue_completed(&queues.input_part_queue));
        assert_eq!(queues.pmm_fastq_reader.n_parts_total, 4);

        let mut syncer = cparent_subthread_synchronizer::default();
        assert!(cparent_subthread_synchronizer_wait(&syncer));
        cparent_subthread_synchronizer_increment(&mut syncer);
        cparent_subthread_synchronizer_increment(&mut syncer);
        assert!(!cparent_subthread_synchronizer_wait(&syncer));
        cparent_subthread_synchronizer_decrement(&mut syncer);
        assert!(cparent_subthread_synchronizer_notify_task_finished(
            &mut syncer
        ));
        assert!(cparent_subthread_synchronizer_wait(&syncer));
        cparent_subthread_synchronizer_decrement(&mut syncer);
        assert_eq!(syncer.n_tasks, 0);
        cparent_subthread_synchronizer_increment(&mut syncer);
        assert_eq!(syncer.n_tasks, 1);
        cparent_subthread_synchronizer_decrement(&mut syncer);
        assert!(cparent_subthread_synchronizer_notify_task_finished(
            &mut syncer
        ));
        assert_eq!(syncer.n_tasks, 0);

        let part_desc = cparent_subthread_part_desc {
            start: 2,
            end: 10,
            part_end: 4,
        };
        assert_eq!(cparent_subthread_part_desc_left(&part_desc), 6);
        let mut desc_queue = cparent_subthread_desc_queue {
            empty: true,
            completed: false,
            desc: cparent_subthread_desc {
                inputs: vec![cbundle_data_cbundle_data(1)],
                out: cbundle_data_cbundle_data(2),
                desc: vec![part_desc],
                o_start: 7,
            },
        };
        assert!(cparent_subthread_desc_queue_start(&mut desc_queue));
        assert!(!cparent_subthread_desc_queue_start(&mut desc_queue));
        let popped = cparent_subthread_desc_queue_pop(&mut desc_queue).unwrap();
        assert_eq!(popped.o_start, 7);
        assert!(cparent_subthread_desc_queue_pop(&mut desc_queue).is_none());
        cparent_subthread_desc_queue_mark_completed(&mut desc_queue);
        assert!(cparent_subthread_desc_queue_pop(&mut desc_queue).is_none());
    }

    #[test]
    fn validate_input_dbs_fills_defaults_and_enforces_encoding() {
        let mut parser = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        parser.config.mode = CConfigMode::SimpleSet;
        parser.config.input_desc = vec![
            cinput_desc::default(),
            cinput_desc {
                cutoff_min: 9,
                ..cinput_desc::default()
            },
        ];
        parser.config.headers = vec![
            ckmer_file_header {
                kmer_len: 31,
                counter_size: 1,
                min_count: 2,
                max_count: 100,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_len: 31,
                counter_size: 2,
                min_count: 3,
                max_count: 200,
                ..ckmer_file_header::default()
            },
        ];
        parser.config.simple_output_desc = vec![csimple_output_desc::default()];
        assert!(cparameters_parser_validate_input_dbs(&mut parser).unwrap());
        assert_eq!(parser.config.kmer_len, 31);
        assert_eq!(parser.config.input_desc[0].cutoff_min, 2);
        assert_eq!(parser.config.input_desc[0].cutoff_max, 100);
        assert_eq!(parser.config.input_desc[1].cutoff_min, 9);
        assert_eq!(parser.config.input_desc[1].cutoff_max, 200);
        assert_eq!(parser.config.simple_output_desc[0].cutoff_min, 2);
        assert_eq!(parser.config.simple_output_desc[0].cutoff_max, 200);
        assert_eq!(parser.config.simple_output_desc[0].counter_max, 65_535);

        let mut transform = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        transform.config.mode = CConfigMode::Transform;
        transform.config.input_desc = vec![cinput_desc::default()];
        transform.config.headers = vec![ckmer_file_header {
            kmer_len: 21,
            counter_size: 1,
            min_count: 4,
            max_count: 50_000,
            ..ckmer_file_header::default()
        }];
        transform.config.transform_output_desc = vec![ctransform_output_desc {
            op_type: TransformOpType::Histogram,
            ..ctransform_output_desc::default()
        }];
        assert!(cparameters_parser_validate_input_dbs(&mut transform).unwrap());
        assert_eq!(transform.config.transform_output_desc[0].cutoff_min, 4);
        assert_eq!(transform.config.transform_output_desc[0].cutoff_max, 255);
        assert_eq!(transform.config.transform_output_desc[0].counter_max, 255);

        let mut wrap_transform =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        wrap_transform.config.mode = CConfigMode::Transform;
        wrap_transform.config.input_desc = vec![cinput_desc::default()];
        wrap_transform.config.headers = vec![ckmer_file_header {
            kmer_len: 21,
            counter_size: u32::MAX,
            min_count: 1,
            max_count: 50_000,
            ..ckmer_file_header::default()
        }];
        wrap_transform.config.transform_output_desc = vec![ctransform_output_desc {
            op_type: TransformOpType::Histogram,
            ..ctransform_output_desc::default()
        }];
        assert!(cparameters_parser_validate_input_dbs(&mut wrap_transform).is_err());
        wrap_transform.config.headers[0].counter_size = 4;
        assert!(cparameters_parser_validate_input_dbs(&mut wrap_transform).unwrap());
        assert_eq!(
            wrap_transform.config.transform_output_desc[0].cutoff_max,
            10_000
        );

        let mut kff = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        kff.config.mode = CConfigMode::SimpleSet;
        kff.config.input_desc = vec![cinput_desc::default()];
        kff.config.headers = vec![ckmer_file_header {
            kmer_len: 15,
            counter_size: 1,
            min_count: 1,
            max_count: 10,
            kmer_file_type: KmerFileType::Kff1,
            encoding: 0,
            ..ckmer_file_header::default()
        }];
        kff.config.simple_output_desc = vec![csimple_output_desc::default()];
        assert!(cparameters_parser_validate_input_dbs(&mut kff).unwrap());
        assert_eq!(
            kff.config.simple_output_desc[0].output_type,
            OutputType::Kff1
        );
        assert_eq!(kff.config.simple_output_desc[0].encoding, 0);
        assert_eq!(
            kff.warnings[0],
            "Warning: only A -> 0, C -> 1, G -> 2, T -> 3 encoding is supported by KMC format. Because different encoding was used for input database(s) KKF file format is enforced for each output\n"
        );

        let mut conflict = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        conflict.config.input_desc = vec![cinput_desc::default()];
        conflict.config.headers = vec![ckmer_file_header {
            mode: 1,
            counter_size: 1,
            ..ckmer_file_header::default()
        }];
        assert!(!cparameters_parser_validate_input_dbs(&mut conflict).unwrap());
        assert_eq!(
            conflict.warnings[0],
            "Error: quality counters are not supported in kmc tools\n"
        );

        let mut mode_conflict =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        mode_conflict.config.input_desc = vec![
            cinput_desc {
                file_src: "db1".to_string(),
                ..cinput_desc::default()
            },
            cinput_desc {
                file_src: "db2".to_string(),
                ..cinput_desc::default()
            },
        ];
        mode_conflict.config.headers = vec![
            ckmer_file_header {
                kmer_len: 31,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_len: 31,
                mode: 1,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
        ];
        assert!(!cparameters_parser_validate_input_dbs(&mut mode_conflict).unwrap());
        assert_eq!(
            mode_conflict.warnings[0],
            "Error: quality/direct based counters conflict!\n"
        );

        let mut k_len_conflict =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        k_len_conflict.config.input_desc = vec![
            cinput_desc {
                file_src: "db1".to_string(),
                ..cinput_desc::default()
            },
            cinput_desc {
                file_src: "db2".to_string(),
                ..cinput_desc::default()
            },
        ];
        k_len_conflict.config.headers = vec![
            ckmer_file_header {
                kmer_len: 31,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_len: 27,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
        ];
        assert!(!cparameters_parser_validate_input_dbs(&mut k_len_conflict).unwrap());
        assert_eq!(
            k_len_conflict.warnings[0],
            "Database db1 contains 31-mers, but database db2 contains 27-mers\n"
        );

        let mut encoding_conflict =
            cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        encoding_conflict.config.input_desc = vec![cinput_desc::default(), cinput_desc::default()];
        encoding_conflict.config.headers = vec![
            ckmer_file_header {
                counter_size: 1,
                kmer_file_type: KmerFileType::Kff1,
                encoding: 0b0001_1011,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                counter_size: 1,
                kmer_file_type: KmerFileType::Kff1,
                encoding: 0,
                ..ckmer_file_header::default()
            },
        ];
        assert!(!cparameters_parser_validate_input_dbs(&mut encoding_conflict).unwrap());
        assert_eq!(
            encoding_conflict.warnings[0],
            "Error: different k-mers encodings across input databases\n"
        );

        let mut no_counters = cparameters_parser_cparameters_parser(vec!["kmc_tools".to_string()]);
        no_counters.config.input_desc = vec![cinput_desc::default()];
        no_counters.config.headers = vec![ckmer_file_header::default()];
        assert_eq!(
            cparameters_parser_validate_input_dbs(&mut no_counters).unwrap_err(),
            "Error: kmc_tools currently does not support k-mer sets without counters. It will be implemented soon. If needed faster please contact authors or post an issue at https://github.com/refresh-bio/KMC/issues.\n"
        );
    }

    #[test]
    fn dump_and_histogram_transform_writers_match_original_filtering_contract() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_writer_contract_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let dump_path = dir.join("dump.txt");
        let hist_path = dir.join("hist.txt");
        let header = ckmer_file_header {
            kmer_len: 4,
            counter_size: 1,
            kmer_file_type: KmerFileType::Kmc1,
            ..ckmer_file_header::default()
        };
        let dump_desc = ctransform_output_desc {
            file_src: dump_path.to_string_lossy().to_string(),
            cutoff_min: 2,
            cutoff_max: 5,
            counter_max: 3,
            op_type: TransformOpType::Dump,
            ..ctransform_output_desc::default()
        };
        let mut dump = cdump_writer_for_transform_cdump_writer_for_transform(&dump_desc, &header);
        cdump_writer_for_transform_init(&mut dump).unwrap();
        assert_eq!(
            cdump_writer_base_kmer_to_str(&dump.base, &[0b0001_1011]),
            "ACGT"
        );
        cdump_writer_for_transform_put_kmer(&mut dump, "AAAA", 1, header.counter_size).unwrap();
        cdump_writer_for_transform_put_kmer(&mut dump, "CCCC", 4, header.counter_size).unwrap();
        cdump_writer_for_transform_put_kmer(&mut dump, "GGGG", 9, header.counter_size).unwrap();
        cdump_writer_for_transform_finish(&mut dump).unwrap();
        assert_eq!(std::fs::read_to_string(&dump_path).unwrap(), "CCCC\t3\n");

        let hist_desc = ctransform_output_desc {
            file_src: hist_path.to_string_lossy().to_string(),
            cutoff_min: 2,
            cutoff_max: 4,
            op_type: TransformOpType::Histogram,
            ..ctransform_output_desc::default()
        };
        let mut hist = chistogram_writer_for_transform_chistogram_writer_for_transform(&hist_desc);
        chistogram_writer_for_transform_init(&mut hist);
        for counter in [1, 2, 2, 4, 9] {
            chistogram_writer_for_transform_put_counter(&mut hist, counter);
        }
        hist.base.counters[2] = u64::MAX;
        chistogram_writer_for_transform_put_counter(&mut hist, 2);
        assert_eq!(hist.base.counters[2], 0);
        hist.base.counters[2] = 2;
        chistogram_writer_for_transform_finish(&mut hist).unwrap();
        assert_eq!(
            std::fs::read_to_string(&hist_path).unwrap(),
            "2\t2\n3\t0\n4\t1\n"
        );

        let wrap_hist_desc = ctransform_output_desc {
            file_src: hist_path.to_string_lossy().to_string(),
            cutoff_min: u32::MAX,
            cutoff_max: u64::from(u32::MAX),
            op_type: TransformOpType::Histogram,
            ..ctransform_output_desc::default()
        };
        let mut wrap_hist =
            chistogram_writer_for_transform_chistogram_writer_for_transform(&wrap_hist_desc);
        chistogram_writer_for_transform_init(&mut wrap_hist);
        assert!(wrap_hist.base.counters.is_empty());
        chistogram_writer_for_transform_put_counter(&mut wrap_hist, u32::MAX);
        chistogram_writer_for_transform_finish(&mut wrap_hist).unwrap();
        assert_eq!(
            std::fs::read_to_string(&hist_path).unwrap(),
            "4294967295\t1\n"
        );

        std::fs::remove_file(dump_path).unwrap();
        std::fs::remove_file(hist_path).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmer_check_wrappers_use_translated_kmc_api_and_validate_query() {
        let dir = std::env::temp_dir().join(format!("kmc_tools_check_{}", std::process::id()));
        let prefix = dir.join("tiny");
        write_small_kmc1_fixture(&prefix);
        let header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            min_count: 1,
            max_count: 255,
            total_kmers: 1,
            both_strands: true,
            kmer_file_type: KmerFileType::Kmc1,
            ..ckmer_file_header::default()
        };
        let input = cinput_desc {
            file_src: prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            ..cinput_desc::default()
        };
        let checker = ckmer_check_ckmer_check(&header, &input).unwrap();
        assert_eq!(checker.max_prefix, 3);
        assert_eq!(checker.record_size, 2);
        let wrapped_checker = ckmer_check_ckmer_check(
            &ckmer_file_header {
                kmer_len: 2,
                lut_prefix_len: 5,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
            &input,
        )
        .unwrap();
        assert_eq!(wrapped_checker.record_size, 1_073_741_824);
        let shifted_checker = ckmer_check_ckmer_check(
            &ckmer_file_header {
                kmer_len: 32,
                lut_prefix_len: 32,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
            &input,
        )
        .unwrap();
        assert_eq!(shifted_checker.max_prefix, 0);
        assert_eq!(shifted_checker.record_size, 1);
        assert_eq!(
            ckmer_check_get_lower_upper(&checker, 0, &[0, 1, 2, 3, 0]).unwrap(),
            (0, 1)
        );
        assert_eq!(ckmer_check_check_kmer(&checker, "ACGTA").unwrap(), 7);
        let mut exact = checker.clone();
        exact.input_desc.cutoff_min = 7;
        exact.input_desc.cutoff_max = 7;
        assert_eq!(ckmer_check_check_kmer(&exact, "ACGTA").unwrap(), 7);
        exact.input_desc.cutoff_max = 6;
        assert_eq!(ckmer_check_check_kmer(&exact, "ACGTA").unwrap(), 0);
        assert_eq!(ckmer_check_check_kmer(&checker, "AAAAA").unwrap(), 0);
        assert_eq!(
            ckmer_check_check_kmer(&checker, "ACNTT").unwrap_err(),
            "Error: invalid k-mer format\n"
        );
        assert_eq!(
            ckmer_check_check_kmer(&checker, "ACGT").unwrap_err(),
            "Error: invalid k-mer length\n"
        );

        let config = cconfig {
            check_params: ccheck_params {
                kmer: "ACGTA".to_string(),
            },
            ..cconfig::default()
        };
        assert_eq!(
            ckmer_check_check_kmer_0887559b(&checker, &config).unwrap(),
            7
        );

        let kff_checker = ckmer_check_kff_ckmer_check_kff(
            &ckmer_file_header {
                kmer_len: 5,
                kmer_file_type: KmerFileType::Kff1,
                ..header
            },
            &input,
        );
        assert_eq!(
            ckmer_check_kff_check_kmer(&kff_checker, &config).unwrap_err(),
            format!("Error: cannot open file {}\n", input.file_src)
        );

        remove_small_kmc1_fixture(&prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn canonical_kff_complements_dna_before_remapping() {
        let prefix =
            std::env::temp_dir().join(format!("kmc_kff_complement_{}", std::process::id()));
        let output = coutput_desc {
            file_src: prefix.to_string_lossy().into_owned(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            encoding: 0b00_01_11_10,
            ..Default::default()
        };
        let mut writer = ckffdb_writer_ckffdb_writer(&output, 5, true).unwrap();
        let mut bundle = cbundle_cbundle(1);
        cbundle_insert(&mut bundle, "AAAAA".to_owned(), 3);
        let mut progress = cpercent_progress::default();
        ckffdb_writer_process(&mut writer, &mut bundle, &mut progress).unwrap();
        let path = prefix.with_extension("kff");
        let desc = cinput_desc {
            file_src: path.to_string_lossy().into_owned(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let header = ckmer_file_header_ckmer_file_header(&desc.file_src).unwrap();
        let mut access = ckff_and_kmcrandom_access::default();
        ckff_and_kmcrandom_access_open_kff(&mut access, &header, &desc, &mut progress).unwrap();
        let mut counters = Vec::new();
        assert!(ckff_and_kmcrandom_access_get_counters_for_read(
            &access,
            "AAAAANtttttC",
            &mut counters
        ));
        assert_eq!(counters, [3, 0, 0, 0, 0, 0, 3, 0]);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn kff_and_kmc_random_access_wraps_kmc_api_and_read_encoding() {
        assert_eq!(ckff_and_kmcrandom_access_calc_lut_prefix_len(10, 5, 1), 1);
        assert_eq!(
            ckff_and_kmcrandom_access_calc_lut_prefix_len(u64::MAX, 5, 1),
            1
        );

        let dir = std::env::temp_dir().join(format!("kmc_tools_ra_{}", std::process::id()));
        let prefix = dir.join("tiny");
        write_small_kmc1_fixture(&prefix);
        let mut access = ckff_and_kmcrandom_access::default();
        assert!(ckff_and_kmcrandom_access_open_kmc(
            &mut access,
            &prefix.to_string_lossy()
        ));
        assert!(ckff_and_kmcrandom_access_set_min_count(&mut access, 1));
        assert!(ckff_and_kmcrandom_access_set_max_count(&mut access, 255));
        let mut counters = Vec::new();
        assert!(ckff_and_kmcrandom_access_get_counters_for_read(
            &access,
            "ACGTA",
            &mut counters
        ));
        assert_eq!(counters, vec![7]);

        let kff_prefix = dir.join("encoded");
        let output_desc = coutput_desc {
            file_src: kff_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            encoding: 0b01_00_11_10,
            ..coutput_desc::default()
        };
        let mut writer = ckffdb_writer_ckffdb_writer(&output_desc, 5, false).unwrap();
        let mut bundle = cbundle_cbundle(1);
        cbundle_insert(&mut bundle, "CATGC".to_string(), 3);
        ckffdb_writer_process(&mut writer, &mut bundle, &mut cpercent_progress::default()).unwrap();
        let kff_path = kff_prefix.with_extension("kff");
        let kff_path = kff_path.to_str().unwrap();
        let header = ckmer_file_header_ckmer_file_header(kff_path).unwrap();
        let desc = cinput_desc {
            file_src: kff_path.to_owned(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        ckff_and_kmcrandom_access_open_kff(&mut access, &header, &desc, &mut progress).unwrap();
        assert!(access.need_to_encode_reads);
        assert_eq!(access.encode_reads_map[b'A' as usize], b'C');
        assert_eq!(access.encode_reads_map[b'C' as usize], b'A');
        assert_eq!(access.encode_reads_map[b'G' as usize], b'T');
        assert_eq!(access.encode_reads_map[b'T' as usize], b'G');
        let (prefix_code, stored) = ckff_and_kmcrandom_access_store(&access, "ACGTA", 3);
        assert_eq!(prefix_code, 0);
        assert_eq!(stored, vec![0b0110_1100, 3]);
        assert!(ckff_and_kmcrandom_access_get_counters_for_read(
            &access,
            "ACGTA",
            &mut counters,
        ));
        assert_eq!(counters, vec![3]);
        assert!(!ckff_and_kmcrandom_access_open_kmc(
            &mut access,
            &dir.join("missing").to_string_lossy()
        ));
        assert!(access.need_to_encode_reads);
        assert!(ckff_and_kmcrandom_access_open_kmc(
            &mut access,
            &prefix.to_string_lossy()
        ));
        assert!(!access.need_to_encode_reads);
        assert!(ckff_and_kmcrandom_access_get_counters_for_read(
            &access,
            "ACGTA",
            &mut counters
        ));
        assert_eq!(counters, vec![7]);
        std::fs::remove_file(kff_path).unwrap();

        remove_small_kmc1_fixture(&prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc1_writer_leaf_functions_emit_little_endian_buffers_and_lut_choice() {
        let mut prefix_out = Vec::new();
        let mut suffix_out = Vec::new();
        ckmc1_db_writer_start_writing(&mut prefix_out, &mut suffix_out).unwrap();
        assert_eq!(prefix_out, b"KMCP");
        assert_eq!(suffix_out, b"KMCS");

        ckmc1_db_writer_write_header_part(0x1234u16, &mut prefix_out);
        assert!(prefix_out.ends_with(&[0x34, 0x12]));

        let mut writer = ckmc1_db_writer {
            pre_buff: vec![0, 7, 9],
            pre_pos: 3,
            suffix_rec_bytes: 2,
            suf_pos: 2,
            suf_buff: vec![1, 2, 3, 4],
            ..ckmc1_db_writer::default()
        };
        ckmc1_db_writer_store_pre_buf(&mut writer.pre_buff, &mut writer.pre_pos, &mut prefix_out)
            .unwrap();
        assert_eq!(writer.pre_pos, 0);
        assert!(prefix_out.ends_with(&9u64.to_le_bytes()));

        csuf_write_queue_init(&mut writer.suf_buf_queue, 4, 1);
        ckmc1_db_writer_send_suf_buf_to_queue(&mut writer).unwrap();
        assert_eq!(writer.suf_pos, 0);
        assert_eq!(
            csuf_write_queue_pop(&mut writer.suf_buf_queue),
            Some((vec![1, 2, 3, 4], 4))
        );

        writer.suffix_rec_bytes = u32::MAX;
        writer.suf_pos = 2;
        writer.suf_buff = vec![9, 8, 7];
        csuf_write_queue_init(&mut writer.suf_buf_queue, 3, 1);
        ckmc1_db_writer_send_suf_buf_to_queue(&mut writer).unwrap();
        assert_eq!(
            csuf_write_queue_pop(&mut writer.suf_buf_queue),
            Some((vec![9, 8, 7], u32::MAX - 1))
        );

        writer.output_desc.cutoff_min = 0;
        writer.output_desc.cutoff_max = u64::MAX;
        writer.output_desc.counter_max = u32::MAX;
        writer.added_kmers = u64::MAX;
        ckmc1_db_writer_add_kmer(&mut writer, "AAAAA", 1).unwrap();
        assert_eq!(writer.added_kmers, 0);

        let headers = vec![
            ckmer_file_header {
                kmer_len: 5,
                total_kmers: 10,
                ..ckmer_file_header::default()
            },
            ckmer_file_header {
                kmer_len: 9,
                total_kmers: 1_000,
                ..ckmer_file_header::default()
            },
        ];
        assert_eq!(ckmc1_db_writer_calc_lut_prefix_len(&headers), 1);
        assert_eq!(
            ckmc1_db_writer_calc_lut_prefix_len(&[ckmer_file_header {
                kmer_len: 0,
                total_kmers: 0,
                ..ckmer_file_header::default()
            }]),
            4
        );
        assert_eq!(
            ckmc1_db_writer_calc_lut_prefix_len(&[ckmer_file_header {
                kmer_len: 5,
                total_kmers: u64::MAX,
                ..ckmer_file_header::default()
            }]),
            5
        );

        let wrapped_writer = ckmc1_db_writer_ckmc1_db_writer(
            &coutput_desc {
                counter_max: 1,
                cutoff_max: 1,
                ..coutput_desc::default()
            },
            &ckmer_file_header {
                kmer_len: 2,
                lut_prefix_len: 5,
                ..ckmer_file_header::default()
            },
        );
        assert_eq!(wrapped_writer.suffix_rec_bytes, 1_073_741_824);
        let min_byte_log_writer = ckmc1_db_writer_ckmc1_db_writer(
            &coutput_desc {
                counter_max: 255,
                cutoff_max: u64::MAX,
                ..coutput_desc::default()
            },
            &ckmer_file_header {
                kmer_len: 5,
                lut_prefix_len: 1,
                ..ckmer_file_header::default()
            },
        );
        assert_eq!(min_byte_log_writer.counter_size, 1);

        let dir = std::env::temp_dir().join(format!("kmc1_writer_wrap_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out_prefix = dir.join("empty");
        let mut writer = ckmc1_db_writer_ckmc1_db_writer(
            &coutput_desc {
                file_src: out_prefix.to_string_lossy().to_string(),
                cutoff_max: u64::MAX,
                counter_max: u32::MAX,
                ..coutput_desc::default()
            },
            &ckmer_file_header {
                kmer_len: 32,
                lut_prefix_len: 32,
                counter_size: 1,
                ..ckmer_file_header::default()
            },
        );
        writer.lut_prefix_len = 32;
        ckmc1_db_writer_finish_writing(&mut writer).unwrap();
        let pre = std::fs::read(out_prefix.with_extension("kmc_pre")).unwrap();
        assert_eq!(&pre[..4], b"KMCP");
        assert_eq!(&pre[4..12], &[0; 8]);
        std::fs::remove_file(out_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(out_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc1_db_reader_uses_real_kmc_fixture_for_bundle_sequential_and_counter_modes() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_kmc1_reader_{}", std::process::id()));
        let prefix = dir.join("tiny");
        write_small_kmc1_fixture(&prefix);
        let header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            total_kmers: 1,
            ..ckmer_file_header::default()
        };
        let desc = cinput_desc {
            file_src: prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            ..cinput_desc::default()
        };

        let mut progress = cpercent_progress::default();
        let mut reader = ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        assert_eq!(reader.counter_size, 1);
        assert_eq!(reader.total_kmers, 1);
        assert_eq!(reader.suffix_bytes, 1);
        assert_eq!(reader.record_size, 2);
        assert_eq!(reader.prefix_bytes, 1);
        assert_eq!(reader.kmer_bytes, 2);
        assert_eq!(reader.prefix_buff_size, 3);
        assert_eq!(reader.suffix_buff_size, 2);
        assert_eq!(reader.prefix_left_to_read, 0);
        assert_eq!(reader.kmers_left_for_current_prefix, 1);
        assert_eq!(&reader.prefix_buff[..3], &[1, 1, 1]);
        assert_eq!(&reader.suffix_buff[..2], &[0b0110_1100, 7]);
        assert_eq!(reader.suffix_buff_pos, 1);
        assert_eq!(reader.suff_buff_reader.suffix_file_pos, 6);
        assert_eq!(reader.suffix_record_pos, 0);
        assert_eq!(reader.suffix_number, 0);
        assert_eq!(reader.total_kmers_left, 1);
        assert!(reader.prefix_file.is_some());
        assert!(reader.suffix_file.is_some());

        let mut bundle = cbundle_cbundle(2);
        ckmc1_db_reader_cbf37d2f_next_bundle(&mut reader, &mut bundle, &mut progress);
        assert_eq!(cbundle_data_top_kmer(&bundle.data), Some("ACGTA"));
        assert_eq!(cbundle_data_top_counter(&bundle.data), Some(7));
        assert_eq!(reader.suffix_number, 1);
        assert_eq!(reader.suffix_buff_pos, 0);
        assert_eq!(reader.total_kmers_left, 0);
        ckmc1_db_reader_cbf37d2f_next_bundle(&mut reader, &mut bundle, &mut progress);
        assert!(reader.finished);
        assert!(bundle.finished);

        let mut progress = cpercent_progress::default();
        let mut reader = ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        let mut kmer = String::new();
        let mut counter = 0;
        assert!(ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
            &mut reader,
            &mut kmer,
            &mut counter,
            &mut progress
        ));
        assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
        assert_eq!(reader.suffix_number, 1);
        assert_eq!(reader.suffix_buff_pos, 0);
        assert!(!ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
            &mut reader,
            &mut kmer,
            &mut counter,
            &mut progress
        ));

        let mut progress = cpercent_progress::default();
        let mut counter_reader = ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::CountersOnly,
        )
        .unwrap();
        assert!(ckmc1_db_reader_cbf37d2f_next_counter(
            &mut counter_reader,
            &mut counter,
            &mut progress
        ));
        assert_eq!(counter, 7);
        assert_eq!(counter_reader.suffix_number, 1);
        assert_eq!(counter_reader.suffix_buff_pos, 0);

        let mut progress = cpercent_progress::default();
        let mut raw_reader = ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        assert!(ckmc1_db_reader_cbf37d2f_fill_suffix(&mut raw_reader));
        assert_eq!(
            raw_reader.suffix_bundle_insert.kmers_with_counters,
            vec![ckmer_with_counter {
                kmer: "CGTA".to_string(),
                counter: 7
            }]
        );
        assert_eq!(raw_reader.suffix_buff_pos, 0);
        assert_eq!(raw_reader.suffix_record_pos, 2);
        assert!(ckmc1_db_reader_cbf37d2f_fill_bundle(&mut raw_reader));
        assert_eq!(
            raw_reader.bundle_data.kmers_with_counters,
            vec![ckmer_with_counter {
                kmer: "ACGTA".to_string(),
                counter: 7
            }]
        );
        assert_eq!(raw_reader.total_kmers_left, 0);

        ckmc1_db_reader_cbf37d2f_ignore_rest(&mut counter_reader);
        assert!(!ckmc1_db_reader_cbf37d2f_next_counter(
            &mut counter_reader,
            &mut counter,
            &mut progress
        ));
        ckmc1_db_reader_cbf37d2f_destructor_ckmc1_db_reader(&mut counter_reader);
        assert!(counter_reader.prefix_buff.is_empty());
        assert!(counter_reader.suffix_buff.is_empty());

        let mut prefix_file = File::options()
            .write(true)
            .open(prefix.with_extension("kmc_pre"))
            .unwrap();
        prefix_file.seek(SeekFrom::Start(12)).unwrap();
        for offset in [0u64, 0, 1] {
            prefix_file.write_all(&offset.to_le_bytes()).unwrap();
        }
        drop(prefix_file);
        let mut reader = ckmc1_db_reader_cbf37d2f_ckmc1_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        reader.prefix_buff_size = 1;
        reader.prefix_left_to_read = 3;
        reader.prefix_file_pos = 12;
        ckmc1_db_reader_cbf37d2f_reload_pref_buff(&mut reader).unwrap();
        assert!(ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
            &mut reader,
            &mut kmer,
            &mut counter,
            &mut progress,
        ));
        assert_eq!((kmer.as_str(), counter), ("GCGTA", 7));
        assert_eq!(reader.prefix_file_pos, 36);

        remove_small_kmc1_fixture(&prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc1_db_writer_process_and_multioutput_write_readable_kmc1_database() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_kmc1_writer_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out_prefix = dir.join("writer_out");
        let header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            total_kmers: 1,
            ..ckmer_file_header::default()
        };
        let output_desc = coutput_desc {
            file_src: out_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            ..coutput_desc::default()
        };
        let mut bundle = cbundle_cbundle(2);
        cbundle_insert(&mut bundle, "ACGTA".to_string(), 250);
        cbundle_insert(&mut bundle, "TTTTT".to_string(), 0);
        let mut writer = ckmc1_db_writer_ckmc1_db_writer(&output_desc, &header);
        assert!(ckmc1_db_writer_process(
            &mut writer,
            &mut bundle,
            &mut cpercent_progress::default()
        )
        .unwrap());
        assert_eq!(writer.added_kmers, 1);

        let mut kmc_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut kmc_file,
            &out_prefix.to_string_lossy()
        ));
        let mut kmer = ckmer_api_ckmer_api(kmc_file.kmer_length);
        let mut counter = 0;
        assert!(ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut kmer,
            &mut counter
        ));
        assert_eq!((kmer.symbols.as_str(), counter), ("ACGTA", 250));
        assert!(!ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut kmer,
            &mut counter
        ));

        let multi_prefix = dir.join("writer_multi");
        let mut multi_desc = output_desc.clone();
        multi_desc.file_src = multi_prefix.to_string_lossy().to_string();
        multi_desc.counter_value = 11;
        let mut writer = ckmc1_db_writer_ckmc1_db_writer(&multi_desc, &header);
        writer.pre_buff_size = 2;
        writer.suf_buff_size = 1;
        ckmc1_db_writer_multi_optput_init(&mut writer).unwrap();
        let mut part = cbundle_cbundle(2);
        cbundle_insert(&mut part, "ACGTA".to_string(), 7);
        ckmc1_db_writer_multi_optput_add_result_part_bundle(&mut writer, &mut part).unwrap();
        ckmc1_db_writer_multi_optput_finish(&mut writer).unwrap();

        let mut kmc_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut kmc_file,
            &multi_prefix.to_string_lossy()
        ));
        assert!(ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut kmer,
            &mut counter
        ));
        assert_eq!((kmer.symbols.as_str(), counter), ("ACGTA", 11));

        std::fs::remove_file(out_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(out_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(multi_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(multi_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc2_reader_variants_use_translated_kmc_api_on_kmc2_fixture() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_kmc2_reader_{}", std::process::id()));
        let prefix = dir.join("tiny2");
        write_small_kmc2_fixture(&prefix);
        let header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            signature_len: 1,
            total_kmers: 1,
            no_of_bins: 1,
            kmer_file_type: KmerFileType::Kmc2,
            ..ckmer_file_header::default()
        };
        let desc = cinput_desc {
            file_src: prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let wrapped_base = ckcm2_db_reader_seq_counter_base_ckcm2_db_reader_seq_counter_base(
            &ckmer_file_header {
                kmer_len: 2,
                lut_prefix_len: 5,
                counter_size: 1,
                total_kmers: 2,
                ..ckmer_file_header::default()
            },
            &desc,
        );
        assert_eq!(wrapped_base.suffix_bytes, 1_073_741_823);
        assert_eq!(wrapped_base.record_size, 1_073_741_824);
        assert_eq!(wrapped_base.suffix_left_to_read, 2_147_483_648);
        let wrapped_base = ckcm2_db_reader_seq_counter_base_ckcm2_db_reader_seq_counter_base(
            &ckmer_file_header {
                kmer_len: 4,
                counter_size: u32::MAX,
                total_kmers: u64::MAX,
                ..ckmer_file_header::default()
            },
            &desc,
        );
        assert_eq!(wrapped_base.record_size, 0);
        assert_eq!(wrapped_base.suffix_left_to_read, 0);

        let mut progress = cpercent_progress::default();
        let mut sequential = ckmc2_db_reader_ckmc2_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        let sequential_state = sequential.sequential.as_ref().unwrap();
        assert_eq!(sequential_state.base.suffix_buff_size, 2);
        assert_eq!(sequential_state.base.suffix_buff_pos, 0);
        assert_eq!(sequential_state.base.suffix_left_to_read, 0);
        assert_eq!(sequential_state.base.prefix_buff_size, 4);
        assert_eq!(sequential_state.base.prefix_buff_pos, 0);
        assert_eq!(sequential_state.base.prefix_left_to_read, 0);
        assert_eq!(sequential_state.base.prefix_bytes, 1);
        assert_eq!(sequential_state.base.kmer_bytes, 2);
        assert_eq!(&sequential_state.base.suffix_buff[..2], &[0b0110_1100, 7]);
        assert_eq!(&sequential_state.prefix_buff[..4], &[1, 1, 1, 1]);
        let mut kmer = String::new();
        let mut counter = 0;
        assert!(ckmc2_db_reader_next_kmer_sequential(
            &mut sequential,
            &mut kmer,
            &mut counter,
            &mut progress
        ));
        assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
        let sequential_state = sequential.sequential.as_ref().unwrap();
        assert_eq!(sequential_state.base.suffix_number, 1);
        assert_eq!(sequential_state.base.suffix_buff_pos, 2);
        assert!(!ckmc2_db_reader_next_kmer_sequential(
            &mut sequential,
            &mut kmer,
            &mut counter,
            &mut progress
        ));

        let mut progress = cpercent_progress::default();
        let mut counters = ckmc2_db_reader_ckmc2_db_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::CountersOnly,
        )
        .unwrap();
        let counters_state = counters.counters_only.as_ref().unwrap();
        assert_eq!(counters_state.base.suffix_buff_size, 2);
        assert_eq!(&counters_state.base.suffix_buff[..2], &[0b0110_1100, 7]);
        assert_eq!(counters_state.base.suffix_left_to_read, 0);
        assert!(ckmc2_db_reader_next_counter(
            &mut counters,
            &mut counter,
            &mut progress
        ));
        assert_eq!(counter, 7);
        let counters_state = counters.counters_only.as_ref().unwrap();
        assert_eq!(counters_state.base.suffix_number, 1);
        assert_eq!(counters_state.base.suffix_buff_pos, 2);
        assert!(!ckmc2_db_reader_next_counter(
            &mut counters,
            &mut counter,
            &mut progress
        ));

        let mut progress = cpercent_progress::default();
        let mut sorted =
            ckmc2_db_reader_ckmc2_db_reader(&header, &desc, &mut progress, KmerDBOpenMode::Sorted)
                .unwrap();
        let mut bundle = cbundle_cbundle(4);
        ckmc2_db_reader_next_bundle(&mut sorted, &mut bundle, &mut progress);
        assert_eq!(cbundle_data_top_kmer(&bundle.data), Some("ACGTA"));
        assert_eq!(cbundle_data_top_counter(&bundle.data), Some(7));
        ckmc2_db_reader_ignore_rest(&mut sorted);
        assert!(sorted.finished);

        remove_small_kmc2_fixture(&prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc2_reader_groups_balance_records_with_empty_bins_at_the_end() {
        let offsets = [0, 28, 53, 76, 100, 100, 100, 100, 100];
        let bins = offsets
            .windows(2)
            .enumerate()
            .map(|(index, bounds)| cbin_a5ba23e0_cbin(index as u32, bounds, 8))
            .collect();
        let groups = sorted_kmc2_reader_groups(bins, 4);
        let weights: Vec<u64> = groups
            .iter()
            .map(|group| group.iter().map(|bin| bin.kmers_left).sum())
            .collect();
        assert_eq!(weights, [28, 25, 23, 24]);
        assert_eq!(
            groups
                .iter()
                .flatten()
                .map(|bin| bin.bin_id)
                .collect::<Vec<_>>(),
            (0..8).collect::<Vec<_>>()
        );
    }

    #[test]
    fn sorted_merge_clones_while_children_refill() {
        fn refill(
            input: &mut std::iter::StepBy<std::ops::Range<u32>>,
            queue: &mut ccircular_queue<u32>,
        ) {
            let mut bundle = cbundle_data_with_capacity(8);
            while !queue.full {
                while !cbundle_data_full(&bundle) {
                    if let Some(kmer) = input.next() {
                        cbundle_data_insert_slot(&mut bundle).kmer = kmer;
                    } else {
                        if !cbundle_data_empty(&bundle) {
                            ccircular_queue_push(queue, &mut bundle);
                        }
                        ccircular_queue_mark_completed(queue);
                        return;
                    }
                }
                ccircular_queue_push(queue, &mut bundle);
            }
        }

        fn drain(
            mut merge: sorted_merge<std::iter::StepBy<std::ops::Range<u32>>, u32>,
        ) -> Vec<u32> {
            let mut bundle = cbundle_data::default();
            let mut values = Vec::new();
            while merge.next_bundle(&mut bundle) {
                values.extend(
                    bundle.kmers_with_counters[..bundle.insert_pos]
                        .iter()
                        .map(|item| item.kmer),
                );
            }
            values
        }

        let mut merge =
            sorted_merge::new(vec![(0..128).step_by(2), (1..128).step_by(2)], 1, 8, refill)
                .unwrap();
        let mut bundle = cbundle_data::default();
        let mut prefix = Vec::new();
        while !merge.pending.iter().any(Option::is_some) {
            assert!(merge.next_bundle(&mut bundle));
            prefix.extend(
                bundle.kmers_with_counters[..bundle.insert_pos]
                    .iter()
                    .map(|item| item.kmer),
            );
        }
        let cloned = merge.clone();
        let remaining: Vec<_> = (prefix.len() as u32..128).collect();
        assert_eq!(drain(merge), remaining);
        assert_eq!(drain(cloned), remaining);
    }

    #[test]
    fn kmc2_bin_provider_and_priority_queue_preserve_move_and_order_contracts() {
        let mut buff = cbin_buff_cbin_buff_0e3dfc89(vec![1, 2, 3], 3);
        let mut moved = cbin_buff_cbin_buff();
        cbin_buff_move_assign(&mut moved, &mut buff);
        assert_eq!(moved.buf, vec![1, 2, 3]);
        assert_eq!(moved.size, 3);
        assert!(buff.buf.is_empty());
        assert_eq!(buff.size, 0);

        let reverse_bin = cbin_a5ba23e0_cbin(8, &[9, 4], 2);
        assert_eq!(reverse_bin.kmers_left, u64::MAX - 4);
        let zero_record_bin = cbin_a5ba23e0_cbin(8, &[0, 1], 0);
        assert_eq!(cbin_a5ba23e0_get_record_size(&zero_record_bin), 0);
        let mut invalid = cbin_buf_provider::default();
        cbin_buf_provider_init(&mut invalid, &mut [zero_record_bin]);
        assert!(invalid.forced_to_finish);

        let mut bins = vec![
            cbin_a5ba23e0_cbin(0, &[0, 1], 2),
            cbin_a5ba23e0_cbin(1, &[1, 3], 2),
        ];
        let mut provider = cbin_buf_provider::default();
        cbin_buf_provider_init(&mut provider, &mut bins);
        assert_eq!(provider.bins_left_to_read, 2);
        let mut empty_provider = cbin_buf_provider::default();
        cbin_buf_provider_init(
            &mut empty_provider,
            &mut [cbin_a5ba23e0_cbin(9, &[5, 5], 2)],
        );
        assert_eq!(empty_provider.bins_left_to_read, 0);
        let mut empty_buf = cbin_buff_cbin_buff();
        assert!(cbin_buf_provider_pop(
            &mut empty_provider,
            0,
            &mut empty_buf
        ));
        assert_eq!(empty_provider.bins_left_to_read, 0);
        let mut wrap_bins = [cbin_a5ba23e0_cbin(5, &[u64::MAX - 1, 1], 2)];
        let mut wrap_provider = cbin_buf_provider::default();
        cbin_buf_provider_init(&mut wrap_provider, &mut wrap_bins);
        assert_eq!(
            cbin_buf_provider_get_next_to_read(&mut wrap_provider),
            Some((0, 0, 6))
        );
        assert_eq!(wrap_provider.desc[0].0, 1);
        assert_eq!(
            cbin_buf_provider_get_next_to_read(&mut provider),
            Some((0, 4, 2))
        );
        cbin_buf_provider_notify_bin_filled(&mut provider, 0);
        assert!(!provider.desc[0].2);
        assert!(cbin_a5ba23e0_reload_suf_buf(&mut bins[0], &mut provider));
        cbin_buf_provider_force_to_finish(&mut provider);
        assert!(cbin_buf_provider_get_next_to_read(&mut provider).is_none());
        let mut underflow_bin = cbin_a5ba23e0_cbin(3, &[7, 7], 2);
        underflow_bin.kmers_left = underflow_bin.kmers_left.wrapping_sub(1);
        assert_eq!(underflow_bin.kmers_left, u64::MAX);
        let mut raw_bin = cbin_a5ba23e0_cbin(3, &[0, 1], 2);
        raw_bin.lut_prefix_len = 0;
        raw_bin.suffix_bytes = 1;
        raw_bin.counter_size = 1;
        raw_bin.cutoff_min = 1;
        raw_bin.cutoff_range = 255;
        raw_bin.bin_buff = cbin_buff {
            buf: vec![0x55, 1],
            size: 2,
        };
        raw_bin.pos = 0;
        let (packed, counter) = cbin_a5ba23e0_next_kmer::<1>(&mut raw_bin, None).unwrap();
        let mut decoded = String::new();
        packed.decode(4, &mut decoded);
        assert_eq!((decoded.as_str(), counter), ("CCCC", 1));
        assert_eq!(raw_bin.kmers_left, 0);

        let mut offsets = vec![1; 65];
        offsets[..7].fill(0);
        let mut word_bin = cbin_a5ba23e0_cbin(0, &offsets, 8);
        word_bin.lut_prefix_len = 3;
        word_bin.suffix_bytes = 7;
        word_bin.counter_size = 1;
        word_bin.cutoff_min = 2;
        word_bin.cutoff_range = 5;
        word_bin.bin_buff = cbin_buff {
            buf: vec![0x1b, 0x55, 0x00, 0xff, 0x63, 0x3c, 0xf0, 7],
            size: 8,
        };
        let expected = cbin_a5ba23e0_next_kmer::<1>(&mut word_bin.clone(), None);
        assert_eq!(expected.as_ref().map(|(_, count)| *count), Some(7));
        assert_eq!(cbin_next_kmer::<1, 8>(&mut word_bin, None), expected);
        assert_eq!(word_bin.kmers_left, 0);

        let mut raw_bins = vec![
            cbin_a5ba23e0_cbin(0, &[0, 1], 2),
            cbin_a5ba23e0_cbin(1, &[0, 1], 2),
        ];
        raw_bins[0].lut_prefix_len = 0;
        raw_bins[0].suffix_bytes = 1;
        raw_bins[0].counter_size = 1;
        raw_bins[0].cutoff_min = 1;
        raw_bins[0].cutoff_range = 255;
        raw_bins[0].bin_buff = cbin_buff {
            buf: vec![0x55, 3],
            size: 2,
        };
        raw_bins[0].pos = 0;
        raw_bins[1].lut_prefix_len = 0;
        raw_bins[1].suffix_bytes = 1;
        raw_bins[1].counter_size = 1;
        raw_bins[1].cutoff_min = 1;
        raw_bins[1].cutoff_range = 255;
        raw_bins[1].bin_buff = cbin_buff {
            buf: vec![0, 1],
            size: 2,
        };
        raw_bins[1].pos = 0;
        let mut pq = ckmer_pq_154a011b_ckmer_pq::<1>(2);
        ckmer_pq_154a011b_init_add(&mut pq, 0, &mut raw_bins[0], None);
        ckmer_pq_154a011b_init_add(&mut pq, 1, &mut raw_bins[1], None);
        assert_eq!(pq.elems.peek(), Some(&Reverse((ckmer::default(), 1, 1))));
        let mut out = ccircular_queue_ccircular_queue(2, 4);
        ckmer_pq_154a011b_process(&mut pq, &mut raw_bins, &mut out, None);
        let mut bundle = cbundle_data_cbundle_data(4);
        assert!(ccircular_queue_pop(&mut out, &mut bundle));
        assert_eq!(cbundle_data_top_kmer(&bundle), Some("AAAA"));
        cbundle_data_pop(&mut bundle);
        assert_eq!(cbundle_data_top_kmer(&bundle), Some("CCCC"));
    }

    #[test]
    fn merger_parent_resumes_after_backpressure_and_waits_for_each_input() {
        let queues = vec![ccircular_queue_ccircular_queue(1, 2); 2];
        let output = ccircular_queue_ccircular_queue(1, 1);
        let mut parent = cmerger_parent_2a3a2c06_cmerger_parent(queues, output, 1);
        let mut left = cbundle_data_cbundle_data(2);
        cbundle_data_insert(&mut left, "AAA".to_owned(), 1);
        cbundle_data_insert(&mut left, "TTT".to_owned(), 4);
        assert!(ccircular_queue_push(&mut parent.input_queues[0], &mut left));
        ccircular_queue_mark_completed(&mut parent.input_queues[0]);

        cmerger_parent_2a3a2c06_operator(&mut parent);
        let mut result = cbundle_data_cbundle_data(1);
        assert!(!ccircular_queue_pop(&mut parent.output_queue, &mut result));
        assert!(!parent.output_queue.is_completed);

        let mut right = cbundle_data_cbundle_data(2);
        cbundle_data_insert(&mut right, "CCC".to_owned(), 2);
        cbundle_data_insert(&mut right, "GGG".to_owned(), 3);
        assert!(ccircular_queue_push(
            &mut parent.input_queues[1],
            &mut right
        ));
        ccircular_queue_mark_completed(&mut parent.input_queues[1]);

        for (kmer, counter) in [("AAA", 1), ("CCC", 2), ("GGG", 3), ("TTT", 4)] {
            cmerger_parent_2a3a2c06_operator(&mut parent);
            assert!(ccircular_queue_pop(&mut parent.output_queue, &mut result));
            assert_eq!(cbundle_data_top_kmer(&result), Some(kmer));
            assert_eq!(cbundle_data_top_counter(&result), Some(counter));
        }
        cmerger_parent_2a3a2c06_operator(&mut parent);
        assert!(parent.output_queue.is_completed);
        assert!(!ccircular_queue_pop(&mut parent.output_queue, &mut result));
    }

    #[test]
    fn parent_pool_handles_multiple_batches_and_synchronous_fallback() {
        const SIZE: u32 = BUNDLE_CAPACITY * 2;
        for fallback in [false, true] {
            let pool = merge_pool::new();
            if fallback {
                pool.set(None).unwrap();
            }
            let mut queues = Vec::new();
            for id in 0..2 {
                let mut queue = ccircular_queue_with_capacity(2, SIZE);
                for batch in 0..2 {
                    let mut bundle = cbundle_data_with_capacity(SIZE);
                    for i in 0..SIZE {
                        let key = (batch * SIZE + i) * 2 + id;
                        *cbundle_data_insert_slot(&mut bundle) = ckmer_with_counter {
                            kmer: key,
                            counter: key + 1,
                        };
                    }
                    assert!(ccircular_queue_push(&mut queue, &mut bundle));
                }
                ccircular_queue_mark_completed(&mut queue);
                queues.push(queue);
            }
            let mut parent = cmerger_parent_2a3a2c06_cmerger_parent(
                queues,
                ccircular_queue_with_capacity(1, SIZE),
                2,
            );
            let mut result = cbundle_data_with_capacity(SIZE);
            let mut next = 0;
            while !parent.output_queue.is_completed {
                merge_with_pool(&mut parent, &pool);
                if ccircular_queue_pop(&mut parent.output_queue, &mut result) {
                    for item in &result.kmers_with_counters[..result.insert_pos] {
                        assert_eq!((item.kmer, item.counter), (next, next + 1));
                        next += 1;
                    }
                } else {
                    assert!(parent.output_queue.is_completed);
                }
            }
            assert_eq!(next, SIZE * 4);
            assert!(pool.get().is_some());
        }
    }

    #[test]
    fn merger_parent_workers_emit_ordered_partitions_across_input_refills() {
        let mut queues = Vec::new();
        for records in [
            ["AAA", "CCA", "GAA"],
            ["AAC", "CCT", "TTT"],
            ["ACT", "CTC", "TTC"],
        ] {
            let mut queue = ccircular_queue_ccircular_queue(2, 2);
            let mut bundle = cbundle_data_cbundle_data(2);
            cbundle_data_insert(&mut bundle, records[0].to_owned(), 1);
            cbundle_data_insert(&mut bundle, records[1].to_owned(), 1);
            assert!(ccircular_queue_push(&mut queue, &mut bundle));
            cbundle_data_insert(&mut bundle, records[2].to_owned(), 1);
            assert!(ccircular_queue_push(&mut queue, &mut bundle));
            ccircular_queue_mark_completed(&mut queue);
            queues.push(queue);
        }
        let output = ccircular_queue_ccircular_queue(1, 8);
        let mut parent = cmerger_parent_2a3a2c06_cmerger_parent(queues, output, 2);
        let mut result = cbundle_data_cbundle_data(8);
        let mut observed = Vec::new();
        while !parent.output_queue.is_completed {
            cmerger_parent_2a3a2c06_operator(&mut parent);
            if ccircular_queue_pop(&mut parent.output_queue, &mut result) {
                observed.extend(
                    result.kmers_with_counters[..result.insert_pos]
                        .iter()
                        .map(|item| item.kmer.clone()),
                );
            }
        }
        assert_eq!(
            observed,
            ["AAA", "AAC", "ACT", "CCA", "CCT", "CTC", "GAA", "TTC", "TTT"]
        );
    }

    #[test]
    fn kmc2_merger_parent_and_child_merge_sorted_bundles() {
        let mut q1 = ccircular_queue_ccircular_queue(2, 4);
        let mut b1 = cbundle_data_cbundle_data(4);
        cbundle_data_insert(&mut b1, "AAA".to_string(), 1);
        cbundle_data_insert(&mut b1, "GGG".to_string(), 7);
        assert!(ccircular_queue_push(&mut q1, &mut b1));
        ccircular_queue_mark_completed(&mut q1);

        let mut q2 = ccircular_queue_ccircular_queue(2, 4);
        let mut b2 = cbundle_data_cbundle_data(4);
        cbundle_data_insert(&mut b2, "CCC".to_string(), 3);
        cbundle_data_insert(&mut b2, "TTT".to_string(), 9);
        assert!(ccircular_queue_push(&mut q2, &mut b2));
        ccircular_queue_mark_completed(&mut q2);

        let output = ccircular_queue_ccircular_queue(4, 8);
        let mut parent = cmerger_parent_2a3a2c06_cmerger_parent(vec![q1, q2], output, 1);
        cmerger_parent_2a3a2c06_operator(&mut parent);
        let mut out = cbundle_data_cbundle_data(8);
        assert!(ccircular_queue_pop(&mut parent.output_queue, &mut out));
        let mut merged = Vec::new();
        while !cbundle_data_empty(&out) {
            merged.push((
                cbundle_data_top_kmer(&out).unwrap().to_string(),
                cbundle_data_top_counter(&out).unwrap(),
            ));
            cbundle_data_pop(&mut out);
        }
        assert_eq!(
            merged,
            vec![
                ("AAA".to_string(), 1),
                ("CCC".to_string(), 3),
                ("GGG".to_string(), 7),
                ("TTT".to_string(), 9),
            ]
        );
        assert_eq!(
            cmerger_parent_2a3a2c06_last_lower_plus1(&out, 0, 4, "GGG"),
            3
        );

        let mut bin1 = cbin_a5ba23e0_cbin(0, &[0, 1], 2);
        bin1.lut_prefix_len = 0;
        bin1.suffix_bytes = 1;
        bin1.counter_size = 1;
        bin1.cutoff_min = 1;
        bin1.cutoff_range = 255;
        bin1.bin_buff = cbin_buff {
            buf: vec![0xaa, 7],
            size: 2,
        };
        bin1.pos = 0;
        let mut bin2 = cbin_a5ba23e0_cbin(1, &[0, 1], 2);
        bin2.lut_prefix_len = 0;
        bin2.suffix_bytes = 1;
        bin2.counter_size = 1;
        bin2.cutoff_min = 1;
        bin2.cutoff_range = 255;
        bin2.bin_buff = cbin_buff {
            buf: vec![0, 1],
            size: 2,
        };
        bin2.pos = 0;
        let mut child =
            cmerger_child_cmerger_child(vec![bin1, bin2], ccircular_queue_ccircular_queue(1, 1));
        cmerger_child_operator(&mut child, None);
        let mut child_out = cbundle_data_cbundle_data(1);
        assert!(ccircular_queue_pop(&mut child.output_queue, &mut child_out));
        assert_eq!(cbundle_data_top_kmer(&child_out), Some("AAAA"));
        assert!(!child.output_queue.is_completed);
        cmerger_child_operator(&mut child, None);
        assert!(ccircular_queue_pop(&mut child.output_queue, &mut child_out));
        assert_eq!(cbundle_data_top_kmer(&child_out), Some("GGGG"));
        assert!(child.output_queue.is_completed);
    }

    #[test]
    fn kff_db_writer_and_reader_roundtrip_indexed_raw_sections() {
        let dir = std::env::temp_dir().join(format!("kmc_tools_kff_db_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out_prefix = dir.join("out");
        let output_desc = coutput_desc {
            file_src: out_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            output_type: OutputType::Kff1,
            ..coutput_desc::default()
        };
        let mut writer = ckffdb_writer_ckffdb_writer(&output_desc, 5, true).unwrap();
        writer.buff_size = 1; // Exercise the buffer flush during add_kmer.

        let mut wide_cutoff_desc = output_desc.clone();
        wide_cutoff_desc.file_src = dir.join("wide_cutoff").to_string_lossy().to_string();
        wide_cutoff_desc.cutoff_max = u64::MAX;
        wide_cutoff_desc.counter_max = 255;
        let mut wide_cutoff_writer =
            ckffdb_writer_ckffdb_writer(&wide_cutoff_desc, 5, true).unwrap();
        assert_eq!(wide_cutoff_writer.counter_size, 1);
        ckffdb_writer_destructor_ckffdb_writer(&mut wide_cutoff_writer).unwrap();
        std::fs::remove_file(dir.join("wide_cutoff.kff")).unwrap();

        let mut bundle = cbundle_cbundle(4);
        cbundle_insert(&mut bundle, "ACGTA".to_string(), 7);
        cbundle_insert(&mut bundle, "TTTTT".to_string(), 300);
        assert!(
            ckffdb_writer_process(&mut writer, &mut bundle, &mut cpercent_progress::default())
                .unwrap()
        );
        writer.buff_pos = u64::MAX;
        ckffdb_writer_add_kmer(&mut writer, "CCCCC", 8).unwrap();
        assert_eq!(writer.buff_pos, 0);

        let kff_path = out_prefix.with_extension("kff");
        let header = ckmer_file_header_ckmer_file_header(kff_path.to_str().unwrap()).unwrap();
        assert_eq!(header.kmer_file_type, KmerFileType::Kff1);
        assert_eq!(header.kmer_len, 5);
        assert_eq!(header.counter_size, 1);
        let kff_data = std::fs::read(&kff_path).unwrap();
        let start = header.kff_file_struct.scopes[0].data_sections[0].data_start_pos as usize;
        assert_eq!(&kff_data[start..start + 3], &[0x00, 0x6c, 7]);
        let info_text = info(&cconfig {
            headers: vec![header.clone()],
            ..cconfig::default()
        })
        .unwrap();
        assert!(info_text.contains("symbols encoding:\n\tA: 0\n\tC: 1\n\tG: 2\n\tT: 3\n"));
        assert!(info_text.contains("Data sections:\n\ttype            :  raw\n"));
        assert!(info_text.contains("tot_nb_blocks :  1\n"));
        assert!(info_text.contains("Data sections:\n"));
        let desc = cinput_desc {
            file_src: kff_path.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut kff_checker = ckmer_check_kff_ckmer_check_kff(&header, &desc);
        kff_checker.input_desc.cutoff_min = 7;
        kff_checker.input_desc.cutoff_max = 7;
        let check_cfg = cconfig {
            check_params: ccheck_params {
                kmer: "ACGTA".to_string(),
            },
            ..cconfig::default()
        };
        assert_eq!(
            ckmer_check_kff_check_kmer(&kff_checker, &check_cfg).unwrap(),
            vec![7]
        );

        let mut progress = cpercent_progress::default();
        let mut reader =
            ckffdb_reader_ckffdb_reader(&header, &desc, &mut progress, KmerDBOpenMode::Sequential)
                .unwrap();
        let mut kmer = String::new();
        let mut counter = 0;
        assert!(ckffdb_reader_next_kmer_sequential(
            &mut reader,
            &mut kmer,
            &mut counter,
            &mut progress
        ));
        assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
        assert!(!ckffdb_reader_next_kmer_sequential(
            &mut reader,
            &mut kmer,
            &mut counter,
            &mut progress
        ));

        let mut progress = cpercent_progress::default();
        let mut reader = ckffdb_reader_ckffdb_reader(
            &header,
            &desc,
            &mut progress,
            KmerDBOpenMode::CountersOnly,
        )
        .unwrap();
        assert!(ckffdb_reader_next_counter(
            &mut reader,
            &mut counter,
            &mut progress
        ));
        assert_eq!(counter, 7);

        let mut progress = cpercent_progress::default();
        let mut reader =
            ckffdb_reader_ckffdb_reader(&header, &desc, &mut progress, KmerDBOpenMode::Sorted)
                .unwrap();
        let mut sorted_bundle = cbundle_cbundle(4);
        ckffdb_reader_next_bundle(&mut reader, &mut sorted_bundle, &mut progress);
        assert_eq!(cbundle_data_top_kmer(&sorted_bundle.data), Some("ACGTA"));
        assert_eq!(cbundle_data_top_counter(&sorted_bundle.data), Some(7));
        ckffdb_reader_ignore_rest(&mut reader);
        assert!(reader.finished);

        let dump_path = dir.join("from_kff_dump.txt");
        let compact_path = dir.join("from_kff_compact");
        let mut transform_cfg = cconfig {
            mode: CConfigMode::Transform,
            headers: vec![header.clone()],
            input_desc: vec![desc.clone()],
            transform_output_desc: vec![
                ctransform_output_desc {
                    file_src: dump_path.to_string_lossy().to_string(),
                    op_type: TransformOpType::Dump,
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 255,
                    ..ctransform_output_desc::default()
                },
                ctransform_output_desc {
                    file_src: compact_path.to_string_lossy().to_string(),
                    op_type: TransformOpType::Compact,
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 1,
                    output_type: OutputType::Kmc1,
                    ..ctransform_output_desc::default()
                },
            ],
            ..cconfig::default()
        };
        assert_eq!(
            transform(&mut transform_cfg).unwrap(),
            Some(KmerDBOpenMode::Sorted)
        );
        assert_eq!(std::fs::read_to_string(&dump_path).unwrap(), "ACGTA\t7\n");
        let mut compact_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut compact_file,
            &compact_path.to_string_lossy()
        ));
        let mut compact_kmer = ckmer_api_ckmer_api(compact_file.kmer_length);
        let mut compact_counter = 0;
        assert!(ckmcfile_read_next_kmer(
            &mut compact_file,
            &mut compact_kmer,
            &mut compact_counter
        ));
        assert_eq!(
            (compact_kmer.symbols.as_str(), compact_counter),
            ("ACGTA", 1)
        );
        assert!(!ckmcfile_read_next_kmer(
            &mut compact_file,
            &mut compact_kmer,
            &mut compact_counter
        ));

        let mut synthetic_header = header.clone();
        synthetic_header.kff_file_struct.scopes[0].minimizer_size = 5;
        synthetic_header.kff_file_struct.scopes[0]
            .data_sections
            .push(ckffdata_section {
                type_: KFFDataSectionType::MINIMIZER,
                nb_blocks: 3,
                minimizer: vec![0xab, 0x02],
                data_start_pos: 123,
            });
        let synthetic_info = info(&cconfig {
            headers: vec![synthetic_header],
            ..cconfig::default()
        })
        .unwrap();
        assert!(synthetic_info.contains("m             :  5\n"));
        assert!(synthetic_info.contains("\ttype            :  minimizer\n"));
        assert!(synthetic_info.contains("\tminimizer (HEX) :  ab 2 \n"));
        assert!(synthetic_info.contains("tot_nb_blocks :  4\n"));

        ckffdb_reader_destructor_ckffdb_reader(&mut reader);
        std::fs::remove_file(dump_path).unwrap();
        std::fs::remove_file(compact_path.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(compact_path.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(kff_path).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kff_section_buffers_priority_queue_and_merger_preserve_ordering() {
        let mut buff = csection_buff_csection_buff_21ef38ab(vec![1, 2], 2);
        let mut moved = csection_buff_csection_buff();
        csection_buff_move_assign(&mut moved, &mut buff);
        assert_eq!(moved.buf, vec![1, 2]);
        assert_eq!(buff.size, 0);

        let mut sections = vec![
            csection_0c82ce4e_csection(0, 1, 2, 1, 12, 255, 1),
            csection_0c82ce4e_csection(1, 2, 2, 1, 24, 255, 1),
        ];
        let mut provider = csection_buff_provider::default();
        csection_buff_provider_init(&mut provider, &mut sections);
        assert_eq!(provider.sections_left_to_read, 2);
        let mut empty_provider = csection_buff_provider::default();
        csection_buff_provider_init(
            &mut empty_provider,
            &mut [csection_0c82ce4e_csection(7, 0, 2, 1, 42, 255, 1)],
        );
        assert_eq!(empty_provider.sections_left_to_read, 0);
        let mut empty_section_buf = csection_buff_csection_buff();
        assert!(csection_buff_provider_pop(
            &mut empty_provider,
            0,
            &mut empty_section_buf
        ));
        assert_eq!(empty_provider.sections_left_to_read, u32::MAX);
        let mut wrap_sections = [csection_0c82ce4e_csection(9, 2, 1, 1, u64::MAX - 1, 255, 1)];
        let mut wrap_provider = csection_buff_provider::default();
        csection_buff_provider_init(&mut wrap_provider, &mut wrap_sections);
        assert_eq!(
            csection_0c82ce4e_get_rec_size(&csection_0c82ce4e_csection(
                10,
                0,
                u32::MAX,
                1,
                0,
                255,
                1,
            )),
            0
        );
        assert_eq!(
            csection_buff_provider_get_next_to_read(&mut wrap_provider),
            Some((0, u64::MAX - 1, 4))
        );
        assert_eq!(wrap_provider.desc[0].0, 2);
        assert_eq!(
            csection_buff_provider_get_next_to_read(&mut provider),
            Some((0, 12, 3))
        );
        csection_buff_provider_notify_section_filled(&mut provider, 0);
        assert!(!provider.desc[0].3);
        csection_buff_provider_force_to_finish(&mut provider);
        assert!(csection_buff_provider_get_next_to_read(&mut provider).is_none());
        let mut underflow_section = csection_0c82ce4e_csection(8, 0, 2, 1, 0, 255, 1);
        csection_0c82ce4e_dec_kmers_left(&mut underflow_section);
        assert_eq!(underflow_section.kmers_left, u64::MAX);
        let mut raw_section = csection_0c82ce4e_csection(8, 1, 1, 1, 0, 255, 1);
        raw_section.kmer_size = 3;
        raw_section.section_buf = csection_buff {
            buf: vec![0x3f, 9],
            size: 2,
        };
        raw_section.pos = 0;
        let (packed, counter) = csection_0c82ce4e_next_kmer::<1>(&mut raw_section, None).unwrap();
        let mut decoded = String::new();
        packed.decode(3, &mut decoded);
        assert_eq!((decoded.as_str(), counter), ("TTT", 9));
        assert_eq!(raw_section.kmers_left, 0);

        let mut raw_sections = vec![
            csection_0c82ce4e_csection(0, 1, 1, 1, 0, 255, 1),
            csection_0c82ce4e_csection(1, 1, 1, 1, 0, 255, 1),
        ];
        raw_sections[0].kmer_size = 3;
        raw_sections[0].section_buf = csection_buff {
            buf: vec![0x15, 3],
            size: 2,
        };
        raw_sections[1].kmer_size = 3;
        raw_sections[1].section_buf = csection_buff {
            buf: vec![0, 1],
            size: 2,
        };
        let mut pq = csection_kmer_pq_391a5b81_csection_kmer_pq::<1>(2);
        csection_kmer_pq_391a5b81_init_add(&mut pq, 0, &mut raw_sections[0], None);
        csection_kmer_pq_391a5b81_init_add(&mut pq, 1, &mut raw_sections[1], None);
        assert_eq!(pq.elems.peek(), Some(&Reverse((ckmer::default(), 1, 1))));
        let mut out = ccircular_queue_ccircular_queue(2, 4);
        csection_kmer_pq_391a5b81_process(&mut pq, &mut raw_sections, &mut out, None);
        let mut bundle = cbundle_data_cbundle_data(4);
        assert!(ccircular_queue_pop(&mut out, &mut bundle));
        assert_eq!(cbundle_data_top_kmer(&bundle), Some("AAA"));
        cbundle_data_pop(&mut bundle);
        assert_eq!(cbundle_data_top_kmer(&bundle), Some("CCC"));

        let mut section1 = csection_0c82ce4e_csection(0, 1, 1, 1, 0, 255, 1);
        section1.kmer_size = 3;
        section1.section_buf = csection_buff {
            buf: vec![0x2a, 7],
            size: 2,
        };
        let mut section2 = csection_0c82ce4e_csection(1, 1, 1, 1, 0, 255, 1);
        section2.kmer_size = 3;
        section2.section_buf = csection_buff {
            buf: vec![0, 1],
            size: 2,
        };
        let mut child = csection_merger_child_csection_merger_child(
            vec![section1, section2],
            ccircular_queue_ccircular_queue(2, 4),
        );
        csection_merger_child_operator(&mut child, None);
        let mut child_out = cbundle_data_cbundle_data(4);
        assert!(ccircular_queue_pop(&mut child.output_queue, &mut child_out));
        assert_eq!(cbundle_data_top_kmer(&child_out), Some("AAA"));
    }

    #[test]
    fn filter_sets_reader_counts_from_compressed_file_sizes_like_original() {
        let dir = std::env::temp_dir().join(format!("kmc_tools_filter_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let plain1 = dir.join("plain1.fq");
        let plain2 = dir.join("plain2.fq");
        let gz1 = dir.join("reads1.fq.gz");
        let gz2 = dir.join("reads2.fq.gz");
        let gz3 = dir.join("reads3.fq.gz");
        std::fs::write(&plain1, vec![b'A'; 100]).unwrap();
        std::fs::write(&plain2, vec![b'C'; 50]).unwrap();
        std::fs::write(&gz1, vec![b'G'; 100]).unwrap();
        std::fs::write(&gz2, vec![b'T'; 50]).unwrap();
        std::fs::write(&gz3, vec![b'A'; 1]).unwrap();

        let header = ckmer_file_header {
            kmer_len: 31,
            ..ckmer_file_header::default()
        };
        let mut plain_cfg = cconfig {
            avaiable_threads: 8,
            headers: vec![header.clone()],
            filtering_params: cfiltering_params {
                input_srcs: vec![
                    plain1.to_string_lossy().to_string(),
                    plain2.to_string_lossy().to_string(),
                ],
                ..cfiltering_params::default()
            },
            ..cconfig::default()
        };
        assert!(filter(&mut plain_cfg).unwrap());
        assert_eq!(plain_cfg.filtering_params.n_readers, 1);
        assert_eq!(plain_cfg.filtering_params.n_filters, 7);
        assert_eq!(plain_cfg.filtering_params.kmer_len, 31);

        let mut gz_cfg = cconfig {
            avaiable_threads: 8,
            headers: vec![header],
            filtering_params: cfiltering_params {
                input_srcs: vec![
                    gz1.to_string_lossy().to_string(),
                    gz2.to_string_lossy().to_string(),
                    gz3.to_string_lossy().to_string(),
                ],
                ..cfiltering_params::default()
            },
            ..cconfig::default()
        };
        assert!(filter(&mut gz_cfg).unwrap());
        assert_eq!(gz_cfg.filtering_params.n_readers, 2);
        assert_eq!(gz_cfg.filtering_params.n_filters, 6);
        assert_eq!(
            gz_cfg.filtering_params.mem_tot_pmm_fastq_reader,
            gz_cfg.filtering_params.mem_part_pmm_fastq_reader * 50
        );

        for path in [plain1, plain2, gz1, gz2, gz3] {
            std::fs::remove_file(path).unwrap();
        }
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn filter_workers_share_queries_and_preserve_input_on_reader_failure() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_filter_workers_{}", std::process::id()));
        let db = dir.join("tiny");
        write_small_kmc1_fixture(&db);
        let reads: Vec<_> = (0..2)
            .map(|id| {
                let path = dir.join(format!("reads{id}.fq.gz"));
                let mut gzip = flate2::write::GzEncoder::new(
                    File::create(&path).unwrap(),
                    flate2::Compression::fast(),
                );
                write!(
                    gzip,
                    "@keep{id}\nACGTA\n+\n!!!!!\n@drop{id}\nTTTTT\n+\n#####\n"
                )
                .unwrap();
                gzip.finish().unwrap();
                path.to_string_lossy().into_owned()
            })
            .collect();
        let output = dir.join("filtered.fa");
        let db_path = db.to_string_lossy().into_owned();
        let mut config = cconfig {
            avaiable_threads: 4,
            headers: vec![ckmer_file_header_ckmer_file_header(&db_path).unwrap()],
            input_desc: vec![cinput_desc {
                file_src: db_path,
                cutoff_min: 1,
                cutoff_max: 255,
                ..cinput_desc::default()
            }],
            filtering_params: cfiltering_params {
                input_srcs: reads.clone(),
                output_src: output.to_string_lossy().into_owned(),
                input_file_type: FilteringFileType::Fastq,
                output_file_type: FilteringFileType::Fasta,
                n_min_kmers: 1,
                n_max_kmers: 1,
                ..cfiltering_params::default()
            },
            ..cconfig::default()
        };
        assert!(filter(&mut config).unwrap());
        assert_eq!(config.filtering_params.n_readers, 2);
        assert_eq!(config.filtering_params.n_filters, 2);
        let output = std::fs::read_to_string(output).unwrap();
        let mut records: Vec<_> = output.split_terminator('>').skip(1).collect();
        records.sort_unstable();
        assert_eq!(records, ["keep0\nACGTA\n", "keep1\nACGTA\n"]);

        config.input_desc[0].cutoff_min = 256;
        config.input_desc[0].cutoff_max = 500;
        assert!(filter(&mut config).unwrap());
        assert!(std::fs::read(&config.filtering_params.output_src)
            .unwrap()
            .is_empty());
        config.input_desc[0].cutoff_min = 1;
        config.input_desc[0].cutoff_max = 255;

        let original = std::fs::read(&reads[0]).unwrap();
        std::fs::write(&reads[1], b"not a gzip stream").unwrap();
        config.filtering_params.output_src = reads[0].clone();
        let error = filter(&mut config).unwrap_err();
        assert!(error.contains("Cannot read file"), "{error}");
        assert_eq!(std::fs::read(&reads[0]).unwrap(), original);
        assert!(std::fs::read_dir(&dir).unwrap().all(|entry| {
            !entry
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(".kmc-filter-")
        }));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[cfg(feature = "cli")]
    #[test]
    fn tool_process_check_transform_and_simple_set_use_translated_kmc_api() {
        let dir = std::env::temp_dir().join(format!("kmc_tools_kmc_api_{}", std::process::id()));
        let prefix = dir.join("tiny");
        write_small_kmc1_fixture(&prefix);

        let header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            min_count: 1,
            max_count: 255,
            total_kmers: 1,
            both_strands: true,
            kmer_file_type: KmerFileType::Kmc1,
            ..ckmer_file_header::default()
        };
        let input = cinput_desc {
            file_src: prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            ..cinput_desc::default()
        };

        let mut check_cfg = cconfig {
            mode: CConfigMode::Check,
            headers: vec![header.clone()],
            input_desc: vec![input.clone()],
            check_params: ccheck_params {
                kmer: "ACGTA".to_string(),
            },
            ..cconfig::default()
        };
        assert!(process(&mut check_cfg).unwrap());
        check_cfg.check_params.kmer = "ACNTT".to_string();
        assert_eq!(
            check(&check_cfg).unwrap_err(),
            "Error: invalid k-mer format\n"
        );

        let filter_input = dir.join("reads.fq");
        let filter_output = dir.join("filtered.fa");
        std::fs::write(
            &filter_input,
            b"@r1\nACGTA\n+\n!!!!!\n@r2\nTTTTT\n+\n#####\n",
        )
        .unwrap();
        let mut filter_cfg = cconfig {
            mode: CConfigMode::Filter,
            avaiable_threads: 4,
            headers: vec![header.clone()],
            input_desc: vec![input.clone()],
            filtering_params: cfiltering_params {
                input_srcs: vec![filter_input.to_string_lossy().to_string()],
                output_src: filter_output.to_string_lossy().to_string(),
                input_file_type: FilteringFileType::Fastq,
                output_file_type: FilteringFileType::Fasta,
                n_min_kmers: 1,
                n_max_kmers: 1,
                ..cfiltering_params::default()
            },
            ..cconfig::default()
        };
        assert!(filter(&mut filter_cfg).unwrap());
        assert_eq!(std::fs::read(&filter_output).unwrap(), b">r1\nACGTA\n");

        let dump = dir.join("dump.txt");
        let hist = dir.join("hist.txt");
        let compact = dir.join("compact");
        let set_counts = dir.join("set_counts");
        let transform_kff = dir.join("transform_kff");
        let mut transform_cfg = cconfig {
            mode: CConfigMode::Transform,
            headers: vec![header.clone()],
            input_desc: vec![input.clone()],
            transform_output_desc: vec![
                ctransform_output_desc {
                    file_src: dump.to_string_lossy().to_string(),
                    op_type: TransformOpType::Dump,
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 255,
                    ..ctransform_output_desc::default()
                },
                ctransform_output_desc {
                    file_src: hist.to_string_lossy().to_string(),
                    op_type: TransformOpType::Histogram,
                    cutoff_min: 7,
                    cutoff_max: 7,
                    ..ctransform_output_desc::default()
                },
                ctransform_output_desc {
                    file_src: compact.to_string_lossy().to_string(),
                    op_type: TransformOpType::Compact,
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 1,
                    output_type: OutputType::Kmc1,
                    ..ctransform_output_desc::default()
                },
                ctransform_output_desc {
                    file_src: set_counts.to_string_lossy().to_string(),
                    op_type: TransformOpType::SetCounts,
                    cutoff_min: 1,
                    cutoff_max: u32::MAX as u64,
                    counter_max: u32::MAX,
                    counter_value: 11,
                    output_type: OutputType::Kmc1,
                    ..ctransform_output_desc::default()
                },
                ctransform_output_desc {
                    file_src: transform_kff.to_string_lossy().to_string(),
                    op_type: TransformOpType::Reduce,
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 5,
                    output_type: OutputType::Kff1,
                    ..ctransform_output_desc::default()
                },
            ],
            ..cconfig::default()
        };
        assert_eq!(
            transform(&mut transform_cfg).unwrap(),
            Some(KmerDBOpenMode::Sorted)
        );
        assert_eq!(std::fs::read_to_string(&dump).unwrap(), "ACGTA\t7\n");
        assert_eq!(std::fs::read_to_string(&hist).unwrap(), "7\t1\n");
        for (path, expected_counter) in [(&compact, 1), (&set_counts, 11)] {
            let mut kmc_file = ckmcfile_ckmcfile();
            assert!(ckmcfile_open_for_listing(
                &mut kmc_file,
                &path.to_string_lossy()
            ));
            let mut kmer = ckmer_api_ckmer_api(kmc_file.kmer_length);
            let mut counter = 0;
            assert!(ckmcfile_read_next_kmer(
                &mut kmc_file,
                &mut kmer,
                &mut counter
            ));
            assert_eq!(kmer.symbols, "ACGTA");
            assert_eq!(counter, expected_counter);
            assert!(!ckmcfile_read_next_kmer(
                &mut kmc_file,
                &mut kmer,
                &mut counter
            ));
        }
        let transform_kff_path = transform_kff.with_extension("kff");
        let transform_kff_header =
            ckmer_file_header_ckmer_file_header(transform_kff_path.to_str().unwrap()).unwrap();
        assert_eq!(transform_kff_header.kmer_file_type, KmerFileType::Kff1);
        let transform_kff_desc = cinput_desc {
            file_src: transform_kff_path.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut transform_kff_progress = cpercent_progress::default();
        let mut transform_kff_reader = ckffdb_reader_ckffdb_reader(
            &transform_kff_header,
            &transform_kff_desc,
            &mut transform_kff_progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        let mut transform_kff_kmer = String::new();
        let mut transform_kff_counter = 0;
        assert!(ckffdb_reader_next_kmer_sequential(
            &mut transform_kff_reader,
            &mut transform_kff_kmer,
            &mut transform_kff_counter,
            &mut transform_kff_progress
        ));
        assert_eq!(
            (transform_kff_kmer.as_str(), transform_kff_counter),
            ("ACGTA", 5)
        );
        assert!(!ckffdb_reader_next_kmer_sequential(
            &mut transform_kff_reader,
            &mut transform_kff_kmer,
            &mut transform_kff_counter,
            &mut transform_kff_progress
        ));

        let mut kmc1_sort_only = cconfig {
            headers: vec![ckmer_file_header {
                kmer_file_type: KmerFileType::Kmc1,
                ..header.clone()
            }],
            transform_output_desc: vec![ctransform_output_desc {
                op_type: TransformOpType::Sort,
                ..ctransform_output_desc::default()
            }],
            ..cconfig::default()
        };
        assert_eq!(transform(&mut kmc1_sort_only).unwrap(), None);
        assert!(kmc1_sort_only.transform_output_desc.is_empty());

        let mut compare_equal_cfg = cconfig {
            mode: CConfigMode::Compare,
            headers: vec![header.clone(), header.clone()],
            input_desc: vec![input.clone(), input.clone()],
            ..cconfig::default()
        };
        assert!(process(&mut compare_equal_cfg).unwrap());
        let mut compare_diff_cfg = cconfig {
            mode: CConfigMode::Compare,
            headers: vec![header.clone(), header.clone()],
            input_desc: vec![
                input.clone(),
                cinput_desc {
                    file_src: compact.to_string_lossy().to_string(),
                    cutoff_min: 1,
                    cutoff_max: 255,
                    ..cinput_desc::default()
                },
            ],
            ..cconfig::default()
        };
        assert!(!process(&mut compare_diff_cfg).unwrap());
        assert_eq!(
            main(&[
                "kmc_tools".to_string(),
                "compare".to_string(),
                prefix.to_string_lossy().to_string(),
                prefix.to_string_lossy().to_string(),
            ]),
            0
        );
        assert_eq!(
            main(&[
                "kmc_tools".to_string(),
                "compare".to_string(),
                prefix.to_string_lossy().to_string(),
                compact.to_string_lossy().to_string(),
            ]),
            1
        );

        let simple_cfg = cconfig {
            headers: vec![header.clone(), header.clone()],
            input_desc: vec![input.clone(), input.clone()],
            simple_output_desc: vec![
                csimple_output_desc {
                    file_src: dir.join("simple_intersect").to_string_lossy().to_string(),
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 255,
                    output_type: OutputType::Kmc1,
                    op_type: SimpleOpType::Intersect,
                    counter_op: CounterOpType::Min,
                    ..csimple_output_desc::default()
                },
                csimple_output_desc {
                    file_src: dir.join("simple_union_kff").to_string_lossy().to_string(),
                    cutoff_min: 1,
                    cutoff_max: 255,
                    counter_max: 255,
                    output_type: OutputType::Kff1,
                    op_type: SimpleOpType::Union,
                    counter_op: CounterOpType::Max,
                    ..csimple_output_desc::default()
                },
            ],
            ..cconfig::default()
        };
        assert!(simple_set(&simple_cfg).unwrap());
        let mut kmc_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut kmc_file,
            &simple_cfg.simple_output_desc[0].file_src
        ));
        let mut kmer = ckmer_api_ckmer_api(kmc_file.kmer_length);
        let mut counter = 0;
        assert!(ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut kmer,
            &mut counter
        ));
        assert_eq!((kmer.symbols.as_str(), counter), ("ACGTA", 7));
        assert!(!ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut kmer,
            &mut counter
        ));
        let simple_kff_path =
            std::path::Path::new(&simple_cfg.simple_output_desc[1].file_src).with_extension("kff");
        let simple_kff_header =
            ckmer_file_header_ckmer_file_header(simple_kff_path.to_str().unwrap()).unwrap();
        assert_eq!(simple_kff_header.kmer_file_type, KmerFileType::Kff1);
        let simple_kff_desc = cinput_desc {
            file_src: simple_kff_path.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        let mut simple_kff_reader = ckffdb_reader_ckffdb_reader(
            &simple_kff_header,
            &simple_kff_desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap();
        let mut simple_kff_kmer = String::new();
        let mut simple_kff_counter = 0;
        assert!(ckffdb_reader_next_kmer_sequential(
            &mut simple_kff_reader,
            &mut simple_kff_kmer,
            &mut simple_kff_counter,
            &mut progress
        ));
        assert_eq!((simple_kff_kmer.as_str(), simple_kff_counter), ("ACGTA", 7));
        assert!(!ckffdb_reader_next_kmer_sequential(
            &mut simple_kff_reader,
            &mut simple_kff_kmer,
            &mut simple_kff_counter,
            &mut progress
        ));

        let complex_output = dir.join("complex_union");
        let tokenizer = ctokenizer_ctokenizer();
        let mut complex_input = HashMap::new();
        complex_input.insert("A".to_string(), 0);
        complex_input.insert("B".to_string(), 1);
        let complex_cfg = cconfig {
            mode: CConfigMode::Complex,
            headers: vec![header.clone(), header],
            input_desc: vec![input.clone(), input],
            output_desc: coutput_desc {
                file_src: complex_output.to_string_lossy().to_string(),
                cutoff_min: 1,
                cutoff_max: 255,
                counter_max: 255,
                output_type: OutputType::Kmc1,
                ..coutput_desc::default()
            },
            complex_tokens: ctokenizer_tokenize(&tokenizer, "A + max B").unwrap(),
            complex_input,
            ..cconfig::default()
        };
        assert!(complex(&complex_cfg).unwrap());
        let mut complex_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut complex_file,
            &complex_cfg.output_desc.file_src
        ));
        let mut complex_kmer = ckmer_api_ckmer_api(complex_file.kmer_length);
        let mut complex_counter = 0;
        assert!(ckmcfile_read_next_kmer(
            &mut complex_file,
            &mut complex_kmer,
            &mut complex_counter
        ));
        assert_eq!(
            (complex_kmer.symbols.as_str(), complex_counter),
            ("ACGTA", 7)
        );
        assert!(!ckmcfile_read_next_kmer(
            &mut complex_file,
            &mut complex_kmer,
            &mut complex_counter
        ));

        std::fs::remove_file(filter_input).unwrap();
        std::fs::remove_file(filter_output).unwrap();
        std::fs::remove_file(dump).unwrap();
        std::fs::remove_file(hist).unwrap();
        std::fs::remove_file(compact.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(compact.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(set_counts.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(set_counts.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(transform_kff_path).unwrap();
        std::fs::remove_file(format!(
            "{}.kmc_pre",
            simple_cfg.simple_output_desc[0].file_src
        ))
        .unwrap();
        std::fs::remove_file(format!(
            "{}.kmc_suf",
            simple_cfg.simple_output_desc[0].file_src
        ))
        .unwrap();
        std::fs::remove_file(simple_kff_path).unwrap();
        std::fs::remove_file(complex_output.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(complex_output.with_extension("kmc_suf")).unwrap();
        remove_small_kmc1_fixture(&prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn db_reader_and_writer_factories_dispatch_concrete_backends() {
        let dir = std::env::temp_dir().join(format!("kmc_tools_factories_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        let kmc1_prefix = dir.join("tiny1");
        write_small_kmc1_fixture(&kmc1_prefix);
        let kmc1_header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            total_kmers: 1,
            kmer_file_type: KmerFileType::Kmc1,
            both_strands: true,
            ..ckmer_file_header::default()
        };
        let kmc1_desc = cinput_desc {
            file_src: kmc1_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        let mut kmer = String::new();
        let mut counter = 0;
        match db_reader_factory(
            &kmc1_header,
            &kmc1_desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap()
        {
            db_reader_factory_result::Kmc1(mut reader) => {
                assert!(ckmc1_db_reader_cbf37d2f_next_kmer_sequential(
                    &mut reader,
                    &mut kmer,
                    &mut counter,
                    &mut progress
                ));
                assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
            }
            _ => panic!("db_reader_factory selected wrong backend for KMC1"),
        }

        let kmc2_prefix = dir.join("tiny2");
        write_small_kmc2_fixture(&kmc2_prefix);
        let kmc2_header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            signature_len: 1,
            total_kmers: 1,
            no_of_bins: 1,
            kmer_file_type: KmerFileType::Kmc2,
            both_strands: true,
            ..ckmer_file_header::default()
        };
        let kmc2_desc = cinput_desc {
            file_src: kmc2_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        match db_reader_factory(
            &kmc2_header,
            &kmc2_desc,
            &mut progress,
            KmerDBOpenMode::CountersOnly,
        )
        .unwrap()
        {
            db_reader_factory_result::Kmc2(mut reader) => {
                assert!(ckmc2_db_reader_next_counter(
                    &mut reader,
                    &mut counter,
                    &mut progress
                ));
                assert_eq!(counter, 7);
            }
            _ => panic!("db_reader_factory selected wrong backend for KMC2"),
        }

        let writer_kmc1_prefix = dir.join("writer_kmc1");
        let output_desc = coutput_desc {
            file_src: writer_kmc1_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            output_type: OutputType::Kmc1,
            ..coutput_desc::default()
        };
        let mut writer =
            db_writer_factory(&output_desc, std::slice::from_ref(&kmc1_header)).unwrap();
        let mut bundle = cbundle_cbundle(2);
        cbundle_insert(&mut bundle, "ACGTA".to_string(), 9);
        assert!(cdb_writer_0a2b36d3_process(
            &mut writer,
            &mut bundle,
            &mut cpercent_progress::default()
        )
        .unwrap());
        let mut kmc_file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut kmc_file,
            &writer_kmc1_prefix.to_string_lossy()
        ));
        let mut api_kmer = ckmer_api_ckmer_api(kmc_file.kmer_length);
        assert!(ckmcfile_read_next_kmer(
            &mut kmc_file,
            &mut api_kmer,
            &mut counter
        ));
        assert_eq!((api_kmer.symbols.as_str(), counter), ("ACGTA", 9));

        let writer_kff_prefix = dir.join("writer_kff");
        let output_desc = coutput_desc {
            file_src: writer_kff_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            output_type: OutputType::Kff1,
            ..coutput_desc::default()
        };
        let mut writer =
            db_writer_factory(&output_desc, std::slice::from_ref(&kmc1_header)).unwrap();
        let mut bundle = cbundle_cbundle(2);
        cbundle_insert(&mut bundle, "ACGTA".to_string(), 11);
        assert!(cdb_writer_0a2b36d3_process(
            &mut writer,
            &mut bundle,
            &mut cpercent_progress::default()
        )
        .unwrap());
        let kff_path = writer_kff_prefix.with_extension("kff");
        let kff_header = ckmer_file_header_ckmer_file_header(kff_path.to_str().unwrap()).unwrap();
        let kff_desc = cinput_desc {
            file_src: kff_path.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        match db_reader_factory(
            &kff_header,
            &kff_desc,
            &mut progress,
            KmerDBOpenMode::Sequential,
        )
        .unwrap()
        {
            db_reader_factory_result::Kff(mut reader) => {
                assert!(ckffdb_reader_next_kmer_sequential(
                    &mut reader,
                    &mut kmer,
                    &mut counter,
                    &mut progress
                ));
                assert_eq!((kmer.as_str(), counter), ("ACGTA", 11));
            }
            _ => panic!("db_reader_factory selected wrong backend for KFF"),
        }

        remove_small_kmc1_fixture(&kmc1_prefix);
        remove_small_kmc2_fixture(&kmc2_prefix);
        std::fs::remove_file(writer_kmc1_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(writer_kmc1_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(kff_path).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn dump_wrappers_stream_real_database_records() {
        let dir =
            std::env::temp_dir().join(format!("kmc_tools_dump_wrappers_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        let kmc1_prefix = dir.join("tiny1");
        write_small_kmc1_fixture(&kmc1_prefix);
        let kmc1_header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            total_kmers: 1,
            kmer_file_type: KmerFileType::Kmc1,
            ..ckmer_file_header::default()
        };
        let kmc1_desc = cinput_desc {
            file_src: kmc1_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        let mut dump_db =
            ckmcdbfor_dump_ckmcdbfor_dump(&kmc1_header, &kmc1_desc, &mut progress).unwrap();
        let mut kmer = String::new();
        let mut counter = 0;
        assert!(ckmcdbfor_dump_next_kmer(
            &mut dump_db,
            &mut kmer,
            &mut counter
        ));
        assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
        assert!(!ckmcdbfor_dump_next_kmer(
            &mut dump_db,
            &mut kmer,
            &mut counter
        ));

        let dump_path = dir.join("out.dump");
        let output_desc = coutput_desc {
            file_src: dump_path.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            counter_max: 255,
            ..coutput_desc::default()
        };
        let mut progress = cpercent_progress::default();
        let dump_db =
            ckmcdbfor_dump_ckmcdbfor_dump(&kmc1_header, &kmc1_desc, &mut progress).unwrap();
        let mut writer = cdump_writer_cdump_writer(dump_db, &output_desc, &kmc1_header);
        assert!(cdump_writer_process(&mut writer).unwrap());
        assert_eq!(std::fs::read_to_string(&dump_path).unwrap(), "ACGTA\t7\n");

        let kmc2_prefix = dir.join("tiny2");
        write_small_kmc2_fixture(&kmc2_prefix);
        let kmc2_header = ckmer_file_header {
            kmer_len: 5,
            counter_size: 1,
            lut_prefix_len: 1,
            signature_len: 1,
            total_kmers: 1,
            no_of_bins: 1,
            kmer_file_type: KmerFileType::Kmc2,
            ..ckmer_file_header::default()
        };
        let kmc2_desc = cinput_desc {
            file_src: kmc2_prefix.to_string_lossy().to_string(),
            cutoff_min: 1,
            cutoff_max: 255,
            threads: 1,
        };
        let mut progress = cpercent_progress::default();
        let mut sorted_dump_db =
            ckmcdbfor_dump_4193fd4a_ckmcdbfor_dump(&kmc2_header, &kmc2_desc, &mut progress)
                .unwrap();
        assert!(ckmcdbfor_dump_4193fd4a_next_kmer(
            &mut sorted_dump_db,
            &mut kmer,
            &mut counter
        ));
        assert_eq!((kmer.as_str(), counter), ("ACGTA", 7));
        assert!(!ckmcdbfor_dump_4193fd4a_next_kmer(
            &mut sorted_dump_db,
            &mut kmer,
            &mut counter
        ));

        std::fs::remove_file(dump_path).unwrap();
        remove_small_kmc1_fixture(&kmc1_prefix);
        remove_small_kmc2_fixture(&kmc2_prefix);
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn cparser_reads_complex_input_output_and_params() {
        let file =
            std::env::temp_dir().join(format!("kmc_tools_complex_{}.txt", std::process::id()));
        std::fs::write(
            &file,
            "\n# ignored header\nINPUT:\nA = db_a -ci2 -cx10\nB = db_b\n\nOUTPUT:\nout_db   = A + B\nOUTPUT_PARAMS:\n-ci3 -cx20 -cs255 -okff\n",
        )
        .unwrap();

        let mut parser = cparser_cparser(file.to_str().unwrap()).unwrap();
        cparser_parse_inputs(&mut parser).unwrap();
        assert_eq!(parser.config.input_desc.len(), 2);
        assert_eq!(parser.config.input_desc[0].file_src, "db_a");
        assert_eq!(parser.config.input_desc[0].cutoff_min, 2);
        assert_eq!(parser.config.input_desc[0].cutoff_max, 10);
        assert_eq!(parser.input["A"], 0);
        assert_eq!(parser.input["B"], 1);

        let warnings = cparser_parse_output(&mut parser).unwrap();
        assert!(warnings.is_empty());
        assert_eq!(parser.config.output_desc.file_src, "out_db");
        assert_eq!(parser.config.output_desc.cutoff_min, 3);
        assert_eq!(parser.config.output_desc.cutoff_max, 20);
        assert_eq!(parser.config.output_desc.counter_max, 255);
        assert_eq!(parser.config.output_desc.output_type, OutputType::Kff1);
        assert_eq!(
            parser.tokens,
            vec![
                ("A".to_string(), TokenType::Variable),
                ("+".to_string(), TokenType::PlusOper),
                ("B".to_string(), TokenType::Variable),
            ]
        );
        cparser_parse_output_line(&mut parser, "out=name = A").unwrap();
        assert_eq!(parser.config.output_desc.file_src, "out=name");
        assert_eq!(parser.tokens, vec![("A".to_string(), TokenType::Variable)]);
        std::fs::remove_file(file).unwrap();

        let file = std::env::temp_dir().join(format!(
            "kmc_tools_complex_overflow_{}.txt",
            std::process::id()
        ));
        std::fs::write(
            &file,
            "INPUT:\nA = db_a -ci999999999999999999999999 -cx999999999999999999999999\nOUTPUT:\nout_db = A\nOUTPUT_PARAMS:\n-ci999999999999999999999999 -cx999999999999999999999999 -cs999999999999999999999999\n",
        )
        .unwrap();
        let mut parser = cparser_cparser(file.to_str().unwrap()).unwrap();
        cparser_parse_inputs(&mut parser).unwrap();
        assert_eq!(parser.config.input_desc[0].cutoff_min, u32::MAX);
        assert_eq!(parser.config.input_desc[0].cutoff_max, u64::MAX);
        cparser_parse_output(&mut parser).unwrap();
        assert_eq!(parser.config.output_desc.cutoff_min, u32::MAX);
        assert_eq!(parser.config.output_desc.cutoff_max, u64::MAX);
        assert_eq!(parser.config.output_desc.counter_max, u32::MAX);
        std::fs::remove_file(file).unwrap();
    }

    #[test]
    fn cparser_reports_original_line_errors() {
        let file =
            std::env::temp_dir().join(format!("kmc_tools_bad_complex_{}.txt", std::process::id()));
        std::fs::write(&file, "INPUT:\nmin = db\nOUTPUT:\nout = min\n").unwrap();
        let mut parser = cparser_cparser(file.to_str().unwrap()).unwrap();
        assert_eq!(
            cparser_parse_inputs(&mut parser).unwrap_err(),
            "Error: `min` is not valid name, line: 2\n"
        );
        std::fs::remove_file(&file).unwrap();

        let mut parser = cparser {
            line_no: 7,
            ..Default::default()
        };
        assert_eq!(
            cparser_parse_input_line(&mut parser, "A db").unwrap_err(),
            "Error: wrong line format, line: 7\n"
        );
        assert_eq!(
            cparser_parse_output_line(&mut parser, "out db").unwrap_err(),
            "Error: wrong line format, line: 7\n"
        );
        assert_eq!(
            cparser_parse_otuput_params_line(&mut parser).unwrap(),
            Some("Warning: OUTPUT_PARAMS exists, but no parameters are defined\n".to_string())
        );

        let mut missing = cparser {
            lines: vec!["A = db".to_string()],
            ..cparser::default()
        };
        assert_eq!(
            cparser_parse_inputs(&mut missing).unwrap_err(),
            "Error: 'INPUT:' missing\n"
        );

        let mut no_input = cparser {
            lines: vec!["INPUT:".to_string(), "OUTPUT:".to_string()],
            ..cparser::default()
        };
        assert_eq!(
            cparser_parse_inputs(&mut no_input).unwrap_err(),
            "Error: None input was defined\n"
        );

        let mut no_output_marker = cparser {
            lines: vec!["INPUT:".to_string(), "A = db".to_string()],
            ..cparser::default()
        };
        assert_eq!(
            cparser_parse_inputs(&mut no_output_marker).unwrap_err(),
            "Error: 'OUTPUT:' missing\n"
        );

        let mut no_output = cparser {
            lines: vec!["OUTPUT_PARAMS:".to_string()],
            ..cparser::default()
        };
        assert_eq!(
            cparser_parse_output(&mut no_output).unwrap_err(),
            "Error: None output was defined\n"
        );

        let var_path = std::env::temp_dir().join(format!("kmc_kff_var_{}", std::process::id()));
        std::fs::write(&var_path, [0xff, 0]).unwrap();
        let mut reader = ckffinfo_reader {
            file: Some(BufReader::new(File::open(&var_path).unwrap())),
            ..ckffinfo_reader::default()
        };
        assert_eq!(
            ckffinfo_reader_read_var_name(&mut reader).unwrap(),
            "\u{fffd}"
        );
        drop(reader);
        std::fs::remove_file(var_path).unwrap();
    }
}
