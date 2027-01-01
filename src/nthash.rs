#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `nthash` from `nthash.cpp.json`.
//!
//! The C++ entry points take explicit lengths alongside slices. Inconsistent
//! lengths or out-of-range seed positions yield false, zero or no writes,
//! according to the return type. Multi-hash output buffers must hold m
//! entries, or m * m2 entries for the multi-seed multi-hash routines.

use std::collections::HashMap;

const MULTI_SHIFT: u32 = 27;
const MULTI_SEED: u64 = 0x90b4_5d39_fb6d_a1fa;
const CP_OFF: u8 = 0x07;
const SEED_A: u64 = 0x3c8b_fbb3_95c6_0474;
const SEED_C: u64 = 0x3193_c185_62a0_2b4c;
const SEED_G: u64 = 0x2032_3ed0_8257_2324;
const SEED_T: u64 = 0x2955_49f5_4be2_4456;
const SEED_N: u64 = 0;
const M_SEED_TAB: [u64; 256] = {
    let mut tab = [SEED_N; 256];
    tab[0] = SEED_A;
    tab[1] = SEED_C;
    tab[2] = SEED_G;
    tab[3] = SEED_T;
    tab
};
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

#[doc = "Original class: cyclic_buffer (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:17)"]
#[derive(Clone, Debug)]
pub struct cyclic_buffer<T: Clone + Default = u8> {
    pub buf: Vec<T>,
    pub size: usize,
    pub size_m1: usize,
    pub no_elements: usize,
    pub idx_start: usize,
    pub idx_end: usize,
}

#[doc = "Original class: CntHashEstimator (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:97)"]
#[doc = "Collection drop frees the counters released by CntHashEstimator::~CntHashEstimator (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:357)."]
#[derive(Clone, Debug)]
pub struct cnt_hash_estimator {
    pub k: u32,
    pub s: u32,
    pub r: u32,
    pub insert_mask: u64,
    pub accept_mask0: u64,
    pub accept_mask1: u64,
    pub counters: [Vec<u32>; 2],
    pub sparse_counters: [HashMap<u64, u32>; 2],
    pub counters_size: u32,
    pub max_occ_value: u32,
    p_ms_tab: [u64; 256],
    p_ms_tab_seed_tab: [[u64; 4]; 4],
}

impl<T: Clone + Default> Default for cyclic_buffer<T> {
    fn default() -> Self {
        Self {
            buf: Vec::new(),
            size: 0,
            size_m1: 0,
            no_elements: 0,
            idx_start: 0,
            idx_end: 0,
        }
    }
}

impl Default for cnt_hash_estimator {
    fn default() -> Self {
        cnt_hash_estimator_cnt_hash_estimator(0, 11, 27)
    }
}

#[doc = "Original function: cyclic_buffer::cyclic_buffer (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:35)"]
pub fn cyclic_buffer_cyclic_buffer<T: Clone + Default>(size: usize) -> cyclic_buffer<T> {
    let mut result = cyclic_buffer::default();
    cyclic_buffer_resize_impl(&mut result, size);
    result
}

#[doc = "Original function: cyclic_buffer::resize (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:40)"]
pub fn cyclic_buffer_resize<T: Clone + Default>(buffer: &mut cyclic_buffer<T>, size: usize) {
    cyclic_buffer_resize_impl(buffer, size);
}

#[doc = "Original function: cyclic_buffer::_resize (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:26)"]
fn cyclic_buffer_resize_impl<T: Clone + Default>(buffer: &mut cyclic_buffer<T>, size: usize) {
    buffer.size = size;
    buffer.size_m1 = size.wrapping_sub(1);
    buffer.buf.resize(size, T::default());
    cyclic_buffer_clear(buffer);
}

#[doc = "Original function: cyclic_buffer::push (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:45)"]
pub fn cyclic_buffer_push<T: Clone + Default>(buffer: &mut cyclic_buffer<T>, x: T) {
    if buffer.size == 0 || buffer.idx_end >= buffer.buf.len() || cyclic_buffer_full(buffer) {
        return;
    }
    buffer.buf[buffer.idx_end] = x;
    buffer.idx_end = buffer.idx_end.wrapping_add(1);
    if buffer.idx_end == buffer.size {
        buffer.idx_end = 0;
    }
    buffer.no_elements = buffer.no_elements.saturating_add(1);
}

#[doc = "Original function: cyclic_buffer::pop (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:59)"]
pub fn cyclic_buffer_pop<T: Clone + Default>(buffer: &mut cyclic_buffer<T>, x: &mut T) {
    if buffer.no_elements == 0 || buffer.size == 0 || buffer.idx_start >= buffer.buf.len() {
        return;
    }
    *x = buffer.buf[buffer.idx_start].clone();
    buffer.idx_start = buffer.idx_start.wrapping_add(1);
    if buffer.idx_start == buffer.size {
        buffer.idx_start = 0;
    }
    buffer.no_elements -= 1;
}

#[doc = "Original function: cyclic_buffer::clear (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:74)"]
pub fn cyclic_buffer_clear<T: Clone + Default>(buffer: &mut cyclic_buffer<T>) {
    buffer.idx_start = 0;
    buffer.idx_end = 0;
    buffer.no_elements = 0;
}

#[doc = "Original function: cyclic_buffer::count (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:81)"]
pub fn cyclic_buffer_count<T: Clone + Default>(buffer: &cyclic_buffer<T>) -> usize {
    buffer.no_elements
}

#[doc = "Original function: cyclic_buffer::full (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:86)"]
pub fn cyclic_buffer_full<T: Clone + Default>(buffer: &cyclic_buffer<T>) -> bool {
    buffer.no_elements >= buffer.size
}

#[doc = "Original function: cyclic_buffer::almost_full (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:91)"]
pub fn cyclic_buffer_almost_full<T: Clone + Default>(buffer: &cyclic_buffer<T>) -> bool {
    buffer.no_elements == buffer.size_m1
}

#[doc = "Original function: CntHashEstimator::CntHashEstimator (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:331)"]
pub fn cnt_hash_estimator_cnt_hash_estimator(k: u32, s: u32, r: u32) -> cnt_hash_estimator {
    let counters_size = if r >= usize::BITS {
        usize::MAX
    } else {
        1usize << r
    };
    let counters_size = counters_size.min(u32::MAX as usize);
    let use_sparse = counters_size > (1usize << 20);
    let insert_mask = if r == 0 {
        0
    } else if r >= 64 {
        u64::MAX
    } else {
        u64::MAX >> (64 - r)
    };
    let mut p_ms_tab = [0; 256];
    for (i, &seed) in M_SEED_TAB.iter().enumerate() {
        p_ms_tab[i] = (rol31(seed >> 33, k % 31) << 33) | rol33(seed & 0x1_ffff_ffff, k % 33);
    }
    let mut p_ms_tab_seed_tab = [[0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            p_ms_tab_seed_tab[i][j] = p_ms_tab[i] ^ M_SEED_TAB[j];
        }
    }

    cnt_hash_estimator {
        k,
        s,
        r,
        insert_mask,
        accept_mask0: 1,
        accept_mask1: if s == 0 {
            0
        } else if s >= 65 {
            u64::MAX
        } else {
            (1u64 << (s - 1)) - 1
        },
        counters: if use_sparse {
            [Vec::new(), Vec::new()]
        } else {
            [vec![0; counters_size], vec![0; counters_size]]
        },
        sparse_counters: [HashMap::new(), HashMap::new()],
        counters_size: counters_size as u32,
        max_occ_value: 65_536,
        p_ms_tab,
        p_ms_tab_seed_tab,
    }
}

#[doc = "Original function: CntHashEstimator::M_ror1 (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:239)"]
fn cnt_hash_estimator_m_ror1(v: u64) -> u64 {
    v.rotate_right(1)
}

#[doc = "Original function: CntHashEstimator::M_rol1 (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:246)"]
fn cnt_hash_estimator_m_rol1(v: u64) -> u64 {
    v.rotate_left(1)
}

#[doc = "Original function: CntHashEstimator::M_NTF64 (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:253)"]
fn cnt_hash_estimator_m_ntf64(
    estimator: &cnt_hash_estimator,
    fh_val: u64,
    char_out: u8,
    char_in: u8,
) -> u64 {
    let h_val = cnt_hash_estimator_m_rol1(fh_val);
    let h_val = swapbits033(h_val);
    h_val ^ estimator.p_ms_tab_seed_tab[char_out as usize][char_in as usize]
}

#[doc = "Original function: CntHashEstimator::M_NTF64_N (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:264)"]
fn cnt_hash_estimator_m_ntf64_n(fh_val: u64, char_in: u8) -> u64 {
    let h_val = cnt_hash_estimator_m_rol1(fh_val);
    let h_val = swapbits033(h_val);
    h_val ^ M_SEED_TAB[char_in as usize]
}

#[doc = "Original function: CntHashEstimator::M_NTR64 (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:273)"]
fn cnt_hash_estimator_m_ntr64(
    estimator: &cnt_hash_estimator,
    rh_val: u64,
    char_out: u8,
    char_in: u8,
) -> u64 {
    let h_val =
        rh_val ^ estimator.p_ms_tab_seed_tab[(3 - char_in) as usize][(3 - char_out) as usize];
    let h_val = ror1(h_val);
    swapbits3263(h_val)
}

#[doc = "Original function: CntHashEstimator::M_NTR64_N (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:284)"]
fn cnt_hash_estimator_m_ntr64_n(estimator: &cnt_hash_estimator, rh_val: u64, char_in: u8) -> u64 {
    let h_val = rh_val ^ estimator.p_ms_tab[(3 - char_in) as usize];
    let h_val = cnt_hash_estimator_m_ror1(h_val);
    swapbits3263(h_val)
}

#[doc = "Original function: CntHashEstimator::M_NTC64 (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:292)"]
fn cnt_hash_estimator_m_ntc64(
    estimator: &cnt_hash_estimator,
    char_out: u8,
    char_in: u8,
    fh_val: &mut u64,
    rh_val: &mut u64,
) -> u64 {
    *fh_val = cnt_hash_estimator_m_ntf64(estimator, *fh_val, char_out, char_in);
    *rh_val = cnt_hash_estimator_m_ntr64(estimator, *rh_val, char_out, char_in);
    (*fh_val).min(*rh_val)
}

#[doc = "Original function: CntHashEstimator::M_NTC64_N (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:299)"]
fn cnt_hash_estimator_m_ntc64_n(
    estimator: &cnt_hash_estimator,
    char_in: u8,
    fh_val: &mut u64,
    rh_val: &mut u64,
) -> u64 {
    *fh_val = cnt_hash_estimator_m_ntf64_n(*fh_val, char_in);
    *rh_val = cnt_hash_estimator_m_ntr64_n(estimator, *rh_val, char_in);
    (*fh_val).min(*rh_val)
}

#[doc = "Original function: CntHashEstimator::try_insert (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:306)"]
pub fn cnt_hash_estimator_try_insert(estimator: &mut cnt_hash_estimator, x: u64) {
    let mut pref = if estimator.s >= 63 {
        x
    } else {
        x >> (63 - estimator.s)
    };
    if pref == estimator.accept_mask0 {
        cnt_hash_estimator_insert(estimator, 0, x & estimator.insert_mask);
    }
    pref >>= 1;
    if pref == estimator.accept_mask1 {
        cnt_hash_estimator_insert(estimator, 1, x & estimator.insert_mask);
    }
}

#[doc = "Original function: CntHashEstimator::insert (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:319)"]
pub fn cnt_hash_estimator_insert(estimator: &mut cnt_hash_estimator, typ: u32, x: u64) {
    let typ = typ as usize;
    let idx = x as usize;
    if typ < estimator.counters.len() && idx < estimator.counters[typ].len() {
        estimator.counters[typ][idx] = estimator.counters[typ][idx].saturating_add(1);
    } else if typ < estimator.sparse_counters.len() {
        let count = estimator.sparse_counters[typ].entry(x).or_default();
        *count = count.saturating_add(1);
    }
}

#[doc = "Original function: CntHashEstimator::Process (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:364)"]
pub fn cnt_hash_estimator_process(estimator: &mut cnt_hash_estimator, str_: &[i8], len: u32) {
    if len < estimator.k || estimator.k == 0 || len as usize > str_.len() {
        return;
    }

    let mut c_buf = cyclic_buffer_cyclic_buffer::<u8>(estimator.k as usize);
    let mut fh_val = 0u64;
    let mut rh_val = 0u64;

    for &c in str_.iter().take(len as usize) {
        let c_in = c as u8;
        if c_in > 3 {
            cyclic_buffer_clear(&mut c_buf);
            fh_val = 0;
            rh_val = 0;
            continue;
        }

        if cyclic_buffer_full(&c_buf) {
            let mut c_out = 0;
            cyclic_buffer_pop(&mut c_buf, &mut c_out);

            let h_val =
                cnt_hash_estimator_m_ntc64(estimator, c_out, c_in, &mut fh_val, &mut rh_val);
            cnt_hash_estimator_try_insert(estimator, h_val);
        } else {
            let h_val = cnt_hash_estimator_m_ntc64_n(estimator, c_in, &mut fh_val, &mut rh_val);
            if cyclic_buffer_almost_full(&c_buf) {
                cnt_hash_estimator_try_insert(estimator, h_val);
            }
        }

        cyclic_buffer_push(&mut c_buf, c_in);
    }
}

// Each counting worker uses the same sampling scheme. Reduce its counters
// into the histogram estimator once the splitters finish.
pub(crate) fn cnt_hash_estimator_merge(total: &mut cnt_hash_estimator, worker: cnt_hash_estimator) {
    debug_assert_eq!((total.k, total.r, total.s), (worker.k, worker.r, worker.s));
    for (counts, contribution) in total.counters.iter_mut().zip(worker.counters) {
        for (sum, count) in counts.iter_mut().zip(contribution) {
            *sum = sum.saturating_add(count);
        }
    }
    for (counts, contribution) in total.sparse_counters.iter_mut().zip(worker.sparse_counters) {
        for (key, count) in contribution {
            let value = counts.entry(key).or_default();
            *value = value.saturating_add(count);
        }
    }
}

#[doc = "Original function: CntHashEstimator::EstimateHistogram (KMC/kmc_core/libs/ntHash/ntHashWrapper.h:409)"]
pub fn cnt_hash_estimator_estimate_histogram(
    estimator: &cnt_hash_estimator,
    v_histogram: &mut Vec<u64>,
) {
    let max_occ0 = estimator.counters[0]
        .iter()
        .copied()
        .chain(estimator.sparse_counters[0].values().copied())
        .max()
        .unwrap_or(0);
    let max_occ1 = estimator.counters[1]
        .iter()
        .copied()
        .chain(estimator.sparse_counters[1].values().copied())
        .max()
        .unwrap_or(0);
    let max_occ = max_occ0
        .max(max_occ1)
        .max(2)
        .min(estimator.max_occ_value.min(65_536)) as usize;

    let mut v_hist0 = vec![0u32; max_occ + 1];
    let mut v_hist1 = vec![0u32; max_occ + 1];

    if estimator.counters[0].is_empty() && estimator.counters[1].is_empty() {
        v_hist0[0] = (estimator.counters_size as usize)
            .saturating_sub(estimator.sparse_counters[0].len()) as u32;
        v_hist1[0] = (estimator.counters_size as usize)
            .saturating_sub(estimator.sparse_counters[1].len()) as u32;
        for &counter in estimator.sparse_counters[0].values() {
            let idx = counter.min(max_occ as u32) as usize;
            v_hist0[idx] = v_hist0[idx].wrapping_add(1);
        }
        for &counter in estimator.sparse_counters[1].values() {
            let idx = counter.min(max_occ as u32) as usize;
            v_hist1[idx] = v_hist1[idx].wrapping_add(1);
        }
    } else {
        for &counter in &estimator.counters[0] {
            let idx = counter.min(max_occ as u32) as usize;
            v_hist0[idx] = v_hist0[idx].wrapping_add(1);
        }
        for &counter in &estimator.counters[1] {
            let idx = counter.min(max_occ as u32) as usize;
            v_hist1[idx] = v_hist1[idx].wrapping_add(1);
        }
    }

    let mut v_mean = vec![0.0; max_occ + 1];
    for i in 0..=max_occ {
        v_mean[i] = (f64::from(v_hist0[i]) + f64::from(v_hist1[i])) / 2.0;
    }

    let c_log2 = 2.0f64.ln();
    let log_v_mean0 = v_mean[0].ln();
    let scale = if estimator.s.saturating_add(estimator.r) >= 64 {
        (u64::MAX as f64) + 1.0
    } else {
        (1u64 << (estimator.s + estimator.r)) as f64
    };
    let f0_mean = ((estimator.r as f64 * c_log2 - log_v_mean0) * scale) as i64;

    v_histogram.clear();
    v_histogram.resize(max_occ + 1, 0);

    let denominator = v_mean[0] * (log_v_mean0 - estimator.r as f64 * c_log2);
    if max_occ == 0 || denominator == 0.0 || !denominator.is_finite() {
        return;
    }

    let mut v_hist = vec![0.0; max_occ + 1];
    v_hist[1] = -v_mean[1] / denominator;
    for i in 2..=max_occ {
        let mut sum = 0.0;
        for j in 1..i {
            sum += j as f64 * v_mean[i - j] * v_hist[j];
        }
        v_hist[i] = -v_mean[i] / denominator - sum / (i as f64 * v_mean[0]);
    }

    for i in 1..=max_occ {
        v_histogram[i] = (v_hist[i] * f0_mean as f64).abs() as u64;
    }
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
    let mask = u64::MAX.checked_shr(64u32.saturating_sub(x)).unwrap_or(0);
    let y = (v ^ (v >> 33)) & mask;
    v ^ (y | (y << 33))
}

macro_rules! ms_tab {
    ($c:expr, $n:expr) => {{
        let h = SEED_TAB[$c as usize];
        let shift = $n;
        (rol31(h >> 33, shift) << 33) | rol33(h & 0x1_ffff_ffff, shift)
    }};
}

#[doc = "Original function: NTF64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:394)"]
pub fn ntf64(kmer_seq: &[u8], k: u32) -> u64 {
    if k as usize > kmer_seq.len() {
        return 0;
    }
    let mut h_val = 0;
    let k = k as usize;
    for i in 0..k / 4 {
        h_val = swapxbits033(rolx(h_val, 4), 4);
        let curr_offset = 4 * i;
        h_val ^= ms_tab!(kmer_seq[curr_offset], 3)
            ^ ms_tab!(kmer_seq[curr_offset + 1], 2)
            ^ ms_tab!(kmer_seq[curr_offset + 2], 1)
            ^ SEED_TAB[(kmer_seq[curr_offset + 3]) as usize];
    }
    let remainder = k % 4;
    if remainder != 0 {
        h_val = swapxbits033(rolx(h_val, remainder as u32), remainder as u32);
    }
    if remainder == 3 {
        h_val ^= ms_tab!(kmer_seq[k - 3], 2)
            ^ ms_tab!(kmer_seq[k - 2], 1)
            ^ SEED_TAB[(kmer_seq[k - 1]) as usize];
    } else if remainder == 2 {
        h_val ^= ms_tab!(kmer_seq[k - 2], 1) ^ SEED_TAB[(kmer_seq[k - 1]) as usize];
    } else if remainder == 1 {
        h_val ^= SEED_TAB[(kmer_seq[k - 1]) as usize];
    }
    h_val
}

#[doc = "Original function: NTR64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:419)"]
pub fn ntr64(kmer_seq: &[u8], k: u32) -> u64 {
    if k as usize > kmer_seq.len() {
        return 0;
    }
    let mut h_val = 0;
    let k = k as usize;
    let remainder = k % 4;
    if remainder == 3 {
        h_val ^= ms_tab!(kmer_seq[k - 1] & CP_OFF, 2)
            ^ ms_tab!(kmer_seq[k - 2] & CP_OFF, 1)
            ^ SEED_TAB[(kmer_seq[k - 3] & CP_OFF) as usize];
    } else if remainder == 2 {
        h_val ^=
            ms_tab!(kmer_seq[k - 1] & CP_OFF, 1) ^ SEED_TAB[(kmer_seq[k - 2] & CP_OFF) as usize];
    } else if remainder == 1 {
        h_val ^= SEED_TAB[(kmer_seq[k - 1] & CP_OFF) as usize];
    }
    for i in 0..k / 4 {
        h_val = swapxbits033(rolx(h_val, 4), 4);
        let curr_offset = 4 * (k / 4 - i) - 1;
        h_val ^= ms_tab!(kmer_seq[curr_offset] & CP_OFF, 3)
            ^ ms_tab!(kmer_seq[curr_offset - 1] & CP_OFF, 2)
            ^ ms_tab!(kmer_seq[curr_offset - 2] & CP_OFF, 1)
            ^ SEED_TAB[(kmer_seq[curr_offset - 3] & CP_OFF) as usize];
    }
    h_val
}

#[doc = "Original function: NTF64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:442)"]
pub fn ntf64_5e26dc65(fh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    let mut h_val = rol1(fh_val);
    h_val = swapbits033(h_val);
    h_val ^= SEED_TAB[(char_in) as usize];
    h_val ^= ms_tab!(char_out, k);
    h_val
}

#[doc = "Original function: NTR64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:451)"]
pub fn ntr64_a09f6fc6(rh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    let mut h_val = rh_val ^ ms_tab!(char_in & CP_OFF, k);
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
    if k as usize > kmer_seq.len() {
        return 0;
    }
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
    let mut h_val = rh_val ^ ms_tab!(char_in, k);
    h_val ^= SEED_TAB[(char_out) as usize];
    h_val = ror1(h_val);
    h_val = swapbits3263(h_val);
    h_val
}

#[doc = "Original function: NTR64L (KMC/kmc_core/libs/ntHash/ntHash.hpp:491)"]
pub fn ntr64_l(fh_val: u64, k: u32, char_out: u8, char_in: u8) -> u64 {
    let mut h_val = rol1(fh_val);
    h_val = swapbits033(h_val);
    h_val ^= SEED_TAB[(char_in & CP_OFF) as usize];
    h_val ^= ms_tab!(char_out & CP_OFF, k);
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

fn write_hashes(base: u64, k: u32, hashes: &mut [u64]) {
    hashes[0] = base;
    for (i, hash) in hashes.iter_mut().enumerate().skip(1) {
        *hash = nte64(base, k, i as u32);
    }
}

fn valid_seeds(
    seeds: &[Vec<u32>],
    k: u32,
    m: u32,
    width: u32,
    hashes: &[u64],
    strands: &[bool],
) -> bool {
    let count = u64::from(m) * u64::from(width);
    m != 0
        && width != 0
        && count <= hashes.len().min(strands.len()) as u64
        && seeds
            .get(..m as usize)
            .is_some_and(|active| active.iter().flatten().all(|&index| index < k))
}

#[doc = "Original function: NTM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:525)"]
pub fn ntm64(kmer_seq: &[u8], k: u32, m: u32, h_val: &mut [u64]) {
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntf64(kmer_seq, k);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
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
    if m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntf64_5e26dc65(h_val[0], k, char_out, char_in);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:557)"]
pub fn ntmc64(kmer_seq: &[u8], k: u32, m: u32, h_val: &mut [u64]) {
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntc64(kmer_seq, k);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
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
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntc64_11f7b5f3(kmer_seq, k, fh_val, rh_val);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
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
    if m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntc64_8c067bd0(char_out, char_in, k, fh_val, rh_val);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
}

#[doc = "Original function: NTC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:597)"]
pub fn ntc64_4fc20c93(kmer_seq: &[u8], k: u32, h_val: &mut u64, loc_n: &mut u32) -> bool {
    if k as usize > kmer_seq.len() {
        return false;
    }
    *h_val = 0;
    *loc_n = 0;
    let mut fh_val = 0;
    let mut rh_val = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return false;
    }
    let mut fh_val = 0;
    let mut rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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
    let b_val = rh_val.min(fh_val);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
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
    if k as usize > kmer_seq.len() {
        return false;
    }
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return false;
    }
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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
    let b_val = (*rh_val).min(*fh_val);
    write_hashes(b_val, k, &mut h_val[..m as usize]);
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:695)"]
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if k as usize > kmer_seq.len() || m == 0 || m as usize > h_val.len() {
        return false;
    }
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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
    let b_val = if *h_stn { *rh_val } else { *fh_val };
    write_hashes(b_val, k, &mut h_val[..m as usize]);
    true
}

#[doc = "Original function: NTMC64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:724)"]
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if m == 0 || m as usize > h_val.len() {
        return;
    }
    let b_val = ntc64_8c067bd0(char_out, char_in, k, fh_val, rh_val);
    *h_stn = *rh_val < *fh_val;
    write_hashes(b_val, k, &mut h_val[..m as usize]);
}

#[doc = "Original function: maskHash (KMC/kmc_core/libs/ntHash/ntHash.hpp:737)"]
pub fn mask_hash(
    fk_val: &mut u64,
    rk_val: &mut u64,
    seed_seq: &[u8],
    kmer_seq: &[u8],
    k: u32,
) -> u64 {
    if k as usize > kmer_seq.len() || k as usize > seed_seq.len() {
        return 0;
    }
    let mut fs_val = *fk_val;
    let mut rs_val = *rk_val;
    for i in 0..k as usize {
        if seed_seq[i] != b'1' {
            fs_val ^= ms_tab!(kmer_seq[i], k - 1 - i as u32);
            rs_val ^= ms_tab!(kmer_seq[i] & CP_OFF, i as u32);
        }
    }
    rs_val.min(fs_val)
}

#[doc = "Original function: NTS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:750)"]
pub fn nts64(kmer_seq: &[u8], seed: &[bool], k: u32, h_val: &mut u64) -> u64 {
    if k as usize > kmer_seq.len() || k as usize > seed.len() {
        return 0;
    }
    *h_val = 0;
    let mut s_val = 0;
    for (&base, &included) in kmer_seq.iter().zip(seed).take(k as usize) {
        let code = SEED_TAB[base as usize];
        *h_val = swapbits033(rol1(*h_val)) ^ code;
        s_val = swapbits033(rol1(s_val));
        if included {
            s_val ^= code;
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
    if k as usize > kmer_seq.len() || k as usize > seed.len() {
        return 0;
    }
    *h_val = ntf64_5e26dc65(*h_val, k, char_out, char_in);
    let mut s_val = *h_val;
    for i in 0..k as usize {
        if !seed[i] {
            s_val ^= ms_tab!(kmer_seq[i], k - 1 - i as u32);
        }
    }
    s_val
}

#[doc = "Original function: NTMS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:775)"]
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if k as usize > kmer_seq.len() || !valid_seeds(seed_seq, k, m, 1, h_val, h_stn) {
        return false;
    }
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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

    for (j, positions) in seed_seq.iter().take(m as usize).enumerate() {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in positions {
            let idx = *i as usize;
            fs_val ^= ms_tab!(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab!(kmer_seq[idx] & CP_OFF, *i);
        }
        h_stn[j] = rs_val < fs_val;
        h_val[j] = if h_stn[j] { rs_val } else { fs_val };
    }
    true
}

#[doc = "Original function: NTMS64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:805)"]
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if k as usize > kmer_seq.len() || !valid_seeds(seed_seq, k, m, 1, h_val, h_stn) {
        return;
    }
    *fh_val = ntf64_5e26dc65(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_a09f6fc6(*rh_val, k, char_out, char_in);
    for (j, positions) in seed_seq.iter().take(m as usize).enumerate() {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in positions {
            let idx = *i as usize;
            fs_val ^= ms_tab!(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab!(kmer_seq[idx] & CP_OFF, *i);
        }
        h_stn[j] = rs_val < fs_val;
        h_val[j] = if h_stn[j] { rs_val } else { fs_val };
    }
}

#[doc = "Original function: NTMSM64 (KMC/kmc_core/libs/ntHash/ntHash.hpp:820)"]
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if k as usize > kmer_seq.len() || !valid_seeds(seed_seq, k, m, m2, h_val, h_stn) {
        return false;
    }
    *fh_val = 0;
    *rh_val = 0;
    *loc_n = 0;
    for i in (0..k as usize).rev() {
        if SEED_TAB[(kmer_seq[i]) as usize] == SEED_N {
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

    for (j, positions) in seed_seq.iter().take(m as usize).enumerate() {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in positions {
            let idx = *i as usize;
            fs_val ^= ms_tab!(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab!(kmer_seq[idx] & CP_OFF, *i);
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
#[allow(clippy::too_many_arguments)] // Preserve the upstream function signature.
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
    if k as usize > kmer_seq.len() || !valid_seeds(seed_seq, k, m, m2, h_val, h_stn) {
        return;
    }
    *fh_val = ntf64_5e26dc65(*fh_val, k, char_out, char_in);
    *rh_val = ntr64_a09f6fc6(*rh_val, k, char_out, char_in);
    for (j, positions) in seed_seq.iter().take(m as usize).enumerate() {
        let mut fs_val = *fh_val;
        let mut rs_val = *rh_val;
        for i in positions {
            let idx = *i as usize;
            fs_val ^= ms_tab!(kmer_seq[idx], k - 1 - *i);
            rs_val ^= ms_tab!(kmer_seq[idx] & CP_OFF, *i);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bit_rotation_and_swap_primitives_match_cpp_probe() {
        let v = 0x1234_5678_9abc_def0;

        assert_eq!(rol1(v), 0x2468_acf1_3579_bde0);
        assert_eq!(rolx(v, 0), 0x1234_5678_9abc_def0);
        assert_eq!(rolx(v, 4), 0x2345_6789_abcd_ef01);
        assert_eq!(ror1(v), 0x091a_2b3c_4d5e_6f78);
        assert_eq!(rol31(v, 5), 0x5f9f_de26);
        assert_eq!(rol33(v, 7), 0x1df7_ffe26);
        assert_eq!(swapbits033(v), 0x1234_5678_9abc_def0);
        assert_eq!(swapbits3263(v), 0x1234_5678_9abc_def0);
        assert_eq!(swapxbits033(v, 0), 0x1234_5678_9abc_def0);
        assert_eq!(swapxbits033(v, 4), 0x1234_5660_9abc_defc);
        assert_eq!(nte64(v, 31, 7), 0x9be6_1133_888f_eeee);
    }

    #[test]
    fn kmc_core_duplicate_primitives_match_nthash_module() {
        let values = [0, 1, 0x1234_5678_9abc_def0, u64::MAX];
        for v in values {
            assert_eq!(crate::kmc_core::rol1(v), rol1(v));
            assert_eq!(crate::kmc_core::rolx(v, 4), rolx(v, 4));
            assert_eq!(crate::kmc_core::ror1(v), ror1(v));
            assert_eq!(crate::kmc_core::rol31(v, 5), rol31(v, 5));
            assert_eq!(crate::kmc_core::rol33(v, 7), rol33(v, 7));
            assert_eq!(crate::kmc_core::swapbits033(v), swapbits033(v));
            assert_eq!(crate::kmc_core::swapbits3263(v), swapbits3263(v));
            assert_eq!(crate::kmc_core::swapxbits033(v, 4), swapxbits033(v, 4));
            assert_eq!(crate::kmc_core::nte64(v, 31, 7), nte64(v, 31, 7));
        }

        let seqs: [&[u8]; 4] = [b"ACGTACGT", b"acgtuACG", b"\x04\x07\x03\x01", b"ACGTNN"];
        for seq in seqs {
            let k = seq.len() as u32;
            assert_eq!(crate::kmc_core::ntf64(seq, k), ntf64(seq, k));
            assert_eq!(crate::kmc_core::ntr64(seq, k), ntr64(seq, k));

            let mut kmc_h = 1;
            let mut kmc_loc_n = u32::MAX;
            let mut nth_h = 1;
            let mut nth_loc_n = u32::MAX;
            assert_eq!(
                crate::kmc_core::ntc64_4fc20c93(seq, k, &mut kmc_h, &mut kmc_loc_n),
                ntc64_4fc20c93(seq, k, &mut nth_h, &mut nth_loc_n)
            );
            assert_eq!(kmc_h, nth_h);
            assert_eq!(kmc_loc_n, nth_loc_n);
        }
    }

    #[test]
    fn cyclic_buffer_matches_original_ring_contract() {
        let mut buf = cyclic_buffer_cyclic_buffer::<u8>(3);
        assert_eq!(cyclic_buffer_count(&buf), 0);
        assert!(!cyclic_buffer_full(&buf));
        assert!(!cyclic_buffer_almost_full(&buf));

        cyclic_buffer_push(&mut buf, 10);
        cyclic_buffer_push(&mut buf, 11);
        assert_eq!(cyclic_buffer_count(&buf), 2);
        assert!(cyclic_buffer_almost_full(&buf));

        cyclic_buffer_push(&mut buf, 12);
        assert!(cyclic_buffer_full(&buf));

        let mut x = 0;
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 10);
        cyclic_buffer_push(&mut buf, 13);
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 11);
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 12);
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 13);
        assert_eq!(cyclic_buffer_count(&buf), 0);

        cyclic_buffer_push(&mut buf, 21);
        cyclic_buffer_clear(&mut buf);
        assert_eq!(cyclic_buffer_count(&buf), 0);
        cyclic_buffer_resize(&mut buf, 2);
        cyclic_buffer_push(&mut buf, 31);
        cyclic_buffer_push(&mut buf, 32);
        assert!(cyclic_buffer_full(&buf));
        cyclic_buffer_push(&mut buf, 33);
        assert!(cyclic_buffer_full(&buf));
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 31);
        cyclic_buffer_pop(&mut buf, &mut x);
        assert_eq!(x, 32);

        cyclic_buffer_resize(&mut buf, 0);
        assert_eq!(buf.size_m1, usize::MAX);
        assert!(cyclic_buffer_full(&buf));
        assert!(!cyclic_buffer_almost_full(&buf));
    }

    #[test]
    fn cnt_hash_estimator_insert_masks_and_histogram_are_stateful() {
        let default_estimator = cnt_hash_estimator::default();
        assert_eq!(default_estimator.k, 0);
        assert_eq!(default_estimator.s, 11);
        assert_eq!(default_estimator.r, 27);
        assert!(default_estimator.counters[0].is_empty());
        assert_eq!(default_estimator.counters_size, 1 << 27);

        let mut estimator = cnt_hash_estimator_cnt_hash_estimator(3, 2, 4);

        cnt_hash_estimator_try_insert(&mut estimator, (1u64 << 61) | 5);
        assert_eq!(estimator.counters[0][5], 1);

        cnt_hash_estimator_try_insert(&mut estimator, (3u64 << 61) | 7);
        assert_eq!(estimator.counters[1][7], 1);

        cnt_hash_estimator_insert(&mut estimator, 0, 5);
        assert_eq!(estimator.counters[0][5], 2);

        estimator.counters[0][5] = u32::MAX;
        cnt_hash_estimator_insert(&mut estimator, 0, 5);
        assert_eq!(estimator.counters[0][5], u32::MAX);
        estimator.counters[0][5] = 2;

        let mut histogram = Vec::new();
        cnt_hash_estimator_estimate_histogram(&estimator, &mut histogram);
        assert!(histogram.len() >= 3);

        let mut sparse = cnt_hash_estimator_cnt_hash_estimator(3, 7, 27);
        assert!(sparse.counters[0].is_empty());
        cnt_hash_estimator_insert(&mut sparse, 0, 5);
        cnt_hash_estimator_insert(&mut sparse, 0, 5);
        cnt_hash_estimator_insert(&mut sparse, 1, 7);
        assert_eq!(sparse.sparse_counters[0][&5], 2);
        assert_eq!(sparse.sparse_counters[1][&7], 1);
        cnt_hash_estimator_estimate_histogram(&sparse, &mut histogram);
        assert!(histogram.len() >= 3);
    }

    #[test]
    fn cnt_hash_estimator_process_scans_numeric_reads_and_resets_on_n() {
        let mut estimator = cnt_hash_estimator_cnt_hash_estimator(4, 0, 6);
        let read = [0i8, 1, 2, 3, 0, -1, 0, 1, 2, 3];
        cnt_hash_estimator_process(&mut estimator, &read, read.len() as u32);

        let total: u32 = estimator
            .counters
            .iter()
            .flat_map(|counter| counter.iter())
            .sum();
        assert!(total > 0);
    }

    #[test]
    fn direct_and_rolling_values_agree_across_word_and_tetramer_boundaries() {
        let seq = b"ATAGCTCAAGTGTTGAC".repeat(17);
        for k in 1..=265 {
            let n = k as usize;
            let seed: Vec<_> = (0..n).map(|i| i % 3 == 1).collect();
            let mut forward = 0;
            let mut reverse = 0;
            let mut canonical = 0;
            let mut loc = 0;
            assert!(ntc64_d66ec8a1(
                &seq,
                k,
                &mut forward,
                &mut reverse,
                &mut canonical,
                &mut loc
            ));
            assert_eq!(ntf64(&seq, k), forward);
            assert_eq!(ntr64(&seq, k), reverse);
            let mut raw = 0;
            nts64(&seq, &seed, k, &mut raw);
            assert_eq!(raw, forward);
            let spaced = nts64_9d87464f(&seq[1..], &seed, seq[0], seq[n], k, &mut raw);
            let mut fresh = 0;
            assert_eq!(spaced, nts64(&seq[1..], &seed, k, &mut fresh));
            assert_eq!(raw, fresh);
            assert_eq!(
                ntc64_8c067bd0(seq[0], seq[n], k, &mut forward, &mut reverse),
                ntc64(&seq[1..], k)
            );
            assert_eq!(forward, ntf64(&seq[1..], k));
            assert_eq!(reverse, ntr64(&seq[1..], k));
        }
    }

    #[test]
    fn invalid_lengths_do_not_partially_update_hashes() {
        let mut dst = [41, 42];
        ntm64(b"AC", 3, 2, &mut dst);
        ntmc64(b"AC", 2, 3, &mut dst);
        ntm64_9012f426(b'A', b'C', 2, 0, &mut []);
        assert_eq!(ntf64(b"AC", 3), 0);
        let (mut fh, mut rh, mut loc) = (7, 9, 0);
        assert!(!ntms64(
            b"AC",
            &[vec![2]],
            2,
            1,
            &mut fh,
            &mut rh,
            &mut loc,
            &mut dst,
            &mut [false]
        ));
        assert!(!ntmsm64(
            b"AC",
            &[vec![1]],
            2,
            1,
            0,
            &mut fh,
            &mut rh,
            &mut loc,
            &mut dst,
            &mut []
        ));
        assert_eq!((dst, fh, rh), ([41, 42], 7, 9));
    }

    #[test]
    fn sparse_merge_does_not_wrap_or_drop_a_saturated_counter() {
        let mut total = cnt_hash_estimator_cnt_hash_estimator(4, 2, 27);
        let mut worker = total.clone();
        total.sparse_counters[1].insert(3, u32::MAX - 1);
        worker.sparse_counters[1].insert(3, 2);
        cnt_hash_estimator_merge(&mut total, worker);
        cnt_hash_estimator_insert(&mut total, 1, 3);
        assert_eq!(total.sparse_counters[1][&3], u32::MAX);
    }

    #[test]
    fn nthash_base_sliding_multi_and_spaced_seed() {
        let seq = b"ACGTACGTNN";
        let k = 8;
        assert_eq!(ntf64(seq, k), 17960094454085076001);
        assert_eq!(ntr64(seq, k), 17960094454085076001);

        let mut fh = 0;
        let mut rh = 0;
        assert_eq!(
            ntc64_11f7b5f3(seq, k, &mut fh, &mut rh),
            17960094454085076001
        );
        assert_eq!(fh, 17960094454085076001);
        assert_eq!(rh, 17960094454085076001);
        assert_eq!(
            ntc64_8c067bd0(b'A', b'C', k, &mut fh, &mut rh),
            ntc64(b"CGTACGTC", k)
        );
        assert_eq!(fh, ntf64(b"CGTACGTC", k));
        assert_eq!(rh, 17377778547086234139);

        let mut vals = [0; 6];
        ntm64(seq, k, 4, &mut vals);
        assert_eq!(
            &vals[..4],
            [
                17960094454085076001,
                nte64(17960094454085076001, k, 1),
                nte64(17960094454085076001, k, 2),
                nte64(17960094454085076001, k, 3)
            ]
        );
        ntmc64_aa8163b8(seq, k, 4, &mut fh, &mut rh, &mut vals);
        assert_eq!(
            &vals[..4],
            [
                17960094454085076001,
                nte64(17960094454085076001, k, 1),
                nte64(17960094454085076001, k, 2),
                nte64(17960094454085076001, k, 3)
            ]
        );

        let mut h = 0;
        let mut loc_n = 0;
        assert!(!ntc64_4fc20c93(seq, 10, &mut h, &mut loc_n));
        assert_eq!(h, 0);
        assert_eq!(loc_n, 9);

        let seed = [true, false, true, true, false, true, false, true];
        let mut spaced_h = 0;
        assert_eq!(nts64(seq, &seed, k, &mut spaced_h), ntf64(b"ANGTNCNT", k));
        assert_eq!(spaced_h, 17960094454085076001);

        let seed_seq = vec![vec![1, 4, 6], vec![0, 2, 5]];
        let mut strands = [false; 6];
        assert!(ntms64(
            seq,
            &seed_seq,
            k,
            2,
            &mut fh,
            &mut rh,
            &mut loc_n,
            &mut vals,
            &mut strands
        ));
        assert_eq!(vals[0], 4176195390688785123);
        assert!(!strands[0]);
        assert_eq!(vals[1], 1180654844482079181);
        assert!(strands[1]);
    }
}
