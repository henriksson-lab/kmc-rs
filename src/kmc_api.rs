#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_api` from `kmc_api.cpp.json`.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex, OnceLock};

/// Check existing file identities as well as future destinations reached
/// through different spellings or symlinked parent directories.
pub(crate) fn check_output_paths(
    inputs: &[&std::path::Path],
    outputs: &[&std::path::Path],
) -> std::io::Result<()> {
    use std::{collections::HashSet, path::Path};
    let mut existing = HashSet::new();
    let mut future = HashSet::new();
    for (index, &path) in inputs.iter().chain(outputs).enumerate() {
        let writing = index >= inputs.len();
        let duplicate = match path.metadata() {
            Ok(meta) => {
                if writing && meta.is_dir() {
                    return Err(io::Error::new(
                        io::ErrorKind::IsADirectory,
                        path.display().to_string(),
                    ));
                }
                #[cfg(unix)]
                let id = {
                    use std::os::unix::fs::MetadataExt;
                    (meta.dev(), meta.ino())
                };
                #[cfg(not(unix))]
                let id = same_file::Handle::from_path(path)?;
                !existing.insert(id)
            }
            Err(err) if writing && err.kind() == io::ErrorKind::NotFound => {
                // Refuse dangling symlinks, including links pointing at an
                // as-yet nonexistent second output.
                if path.symlink_metadata().is_ok() {
                    return Err(err);
                }
                let parent = path
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or(Path::new("."));
                let name = path.file_name().ok_or(err)?;
                let target = parent.canonicalize()?.join(name);
                #[cfg(windows)]
                let target = target.to_string_lossy().to_lowercase();
                !future.insert(target)
            }
            Err(err) => return Err(err),
        };
        if duplicate && writing {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("conflicting output path {}", path.display()),
            ));
        }
    }
    Ok(())
}
#[doc = "Original struct: CKMCFileInfo (KMC/kmc_api/kmc_file.h:21)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcfile_info {
    pub kmer_length: u32,
    pub mode: u32,
    pub counter_size: u32,
    pub lut_prefix_length: u32,
    pub signature_len: u32,
    pub min_count: u32,
    pub max_count: u64,
    pub both_strands: bool,
    pub total_kmers: u64,
}

#[doc = "Original class: CKMCFile (KMC/kmc_api/kmc_file.h:34)"]
#[derive(Clone, Debug, Default)]
pub struct ckmcfile {
    pub is_opened: KmcFileOpenMode,
    pub end_of_file: bool,
    pub pre_path: String,
    pub suf_path: String,
    pub file_pre: Option<Arc<Mutex<File>>>,
    pub file_suf: Option<Arc<Mutex<File>>>,
    pub pre_data: Vec<u8>,
    pub suffix_data: Vec<u8>,
    pub sufix_file_buf: Vec<u8>,
    pub suf_file_left_to_read: u64,
    pub suffix_file_total_to_read: u64,
    pub index_in_partial_buf: u64,
    pub sufix_number: u64,
    pub prefix_file_buf: Vec<u64>,
    pub prefix_listing_pos: usize,
    pub prefix_file_buffer_for_listing_mode: Option<cprefix_file_buffer_for_listing_mode>,
    pub prefix_mask: u64,
    pub single_lut_size: u32,
    pub signature_map: Vec<u32>,
    pub kmer_length: u32,
    pub mode: u32,
    pub counter_size: u32,
    pub lut_prefix_length: u32,
    pub signature_len: u32,
    pub min_count: u32,
    pub max_count: u64,
    pub total_kmers: u64,
    pub both_strands: bool,
    pub kmc_version: u32,
    pub sufix_size: u32,
    pub sufix_rec_size: u32,
    pub original_min_count: u32,
    pub original_max_count: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum KmcFileOpenMode {
    #[default]
    Closed,
    OpenedForRa,
    OpenedForListing,
}

#[doc = "Original class: CPrefixFileBufferForListingMode (KMC/kmc_api/kmc_file.h:36)"]
#[derive(Clone, Debug, Default)]
pub struct cprefix_file_buffer_for_listing_mode {
    pub buff_capacity: u64,
    pub buff: Vec<u64>,
    pub source: Vec<u64>,
    pub file: Option<Arc<Mutex<File>>>,
    pub whole_lut_size: u64,
    pub read_failed: bool,
    pub buff_pos_in_file: u64,
    pub buff_size: u64,
    pub pos_in_buf: u64,
    pub left_to_read: u64,
    pub prefix_mask: u64,
    pub is_kmc1: bool,
    pub total_kmers: u64,
}

#[doc = "Original function: CKMCFile::CPrefixFileBufferForListingMode::reload (KMC/kmc_api/kmc_file.h:49)"]
pub fn cprefix_file_buffer_for_listing_mode_reload(
    buffer: &mut cprefix_file_buffer_for_listing_mode,
) {
    if buffer.left_to_read == 0 {
        return;
    }
    buffer.buff_pos_in_file = buffer.buff_pos_in_file.wrapping_add(buffer.buff_size);
    buffer.buff_size = buffer.buff_capacity.min(buffer.left_to_read).min(1 << 22);
    let start = buffer.buff_pos_in_file as usize;
    let end = start.saturating_add(buffer.buff_size as usize);
    buffer.buff.clear();
    if let Some(file) = &buffer.file {
        let mut bytes = vec![0; buffer.buff_size as usize * 8];
        let read = file.lock().ok().is_some_and(|mut file| {
            file.seek(SeekFrom::Start(
                12u64.saturating_add(buffer.buff_pos_in_file.saturating_mul(8)),
            ))
            .is_ok()
                && file.read_exact(&mut bytes).is_ok()
        });
        if !read {
            buffer.buff_size = 0;
            buffer.left_to_read = 0;
            buffer.pos_in_buf = 0;
            buffer.read_failed = true;
            return;
        }
        buffer.buff.extend(
            bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|chunk| u64::from_le_bytes(*chunk)),
        );
    } else {
        buffer
            .buff
            .extend_from_slice(buffer.source.get(start..end).unwrap_or(&[]));
        buffer.buff.resize(buffer.buff_size as usize, 0);
    }
    if buffer.is_kmc1 && buffer.buff_size == buffer.left_to_read && buffer.buff_size != 0 {
        let last = buffer.buff_size as usize - 1;
        buffer.buff[last] = buffer.total_kmers;
    }
    buffer.left_to_read = buffer.left_to_read.wrapping_sub(buffer.buff_size);
    buffer.pos_in_buf = 0;
}

#[doc = "Original function: CKMCFile::CPrefixFileBufferForListingMode::CPrefixFileBufferForListingMode (KMC/kmc_api/kmc_file.h:64)"]
pub fn cprefix_file_buffer_for_listing_mode_cprefix_file_buffer_for_listing_mode(
    source_after_lut0: Vec<u64>,
    whole_lut_size: u64,
    lut_prefix_len: u64,
    is_kmc1: bool,
    total_kmers: u64,
) -> cprefix_file_buffer_for_listing_mode {
    cprefix_file_buffer_for_listing_mode {
        buff_capacity: 1 << 22,
        buff: Vec::new(),
        source: source_after_lut0,
        file: None,
        whole_lut_size,
        read_failed: false,
        buff_pos_in_file: 0,
        buff_size: 0,
        pos_in_buf: 0,
        left_to_read: whole_lut_size,
        prefix_mask: 1u64
            .wrapping_shl(lut_prefix_len.wrapping_mul(2) as u32)
            .wrapping_sub(1),
        is_kmc1,
        total_kmers,
    }
}

#[doc = "Original function: CKMCFile::CPrefixFileBufferForListingMode::GetPrefix (KMC/kmc_api/kmc_file.h:77)"]
pub fn cprefix_file_buffer_for_listing_mode_get_prefix(
    buffer: &mut cprefix_file_buffer_for_listing_mode,
    suffix_number: u64,
) -> u64 {
    loop {
        if buffer.pos_in_buf >= buffer.buff_size {
            cprefix_file_buffer_for_listing_mode_reload(buffer);
        }
        if buffer.pos_in_buf >= buffer.buff_size {
            break;
        }
        let Some(&next) = buffer.buff.get(buffer.pos_in_buf as usize) else {
            buffer.read_failed = true;
            break;
        };
        if suffix_number != next {
            break;
        }
        buffer.pos_in_buf = buffer.pos_in_buf.wrapping_add(1);
    }
    buffer.buff_pos_in_file.wrapping_add(buffer.pos_in_buf) & buffer.prefix_mask
}

#[doc = "Original function: CKMCFile::CPrefixFileBufferForListingMode::~CPrefixFileBufferForListingMode (KMC/kmc_api/kmc_file.h:92)"]
pub fn cprefix_file_buffer_for_listing_mode_destructor_cprefix_file_buffer_for_listing_mode(
    buffer: &mut cprefix_file_buffer_for_listing_mode,
) {
    buffer.buff.clear();
    buffer.source.clear();
    buffer.file = None;
    buffer.buff_pos_in_file = 0;
    buffer.buff_size = 0;
    buffer.pos_in_buf = 0;
    buffer.left_to_read = 0;
    buffer.read_failed = false;
}

#[doc = "Original class: CKmerAPI (KMC/kmc_api/kmer_api.h:23)"]
#[doc = "Vec drop frees the packed words released by CKmerAPI::~CKmerAPI (KMC/kmc_api/kmer_api.h:310)."]
#[derive(Debug, Default)]
pub struct ckmer_api {
    pub kmer_length: u32,
    pub byte_alignment: u32,
    pub no_of_rows: u32,
    pub kmer_data: Vec<u64>,
    pub symbols: String,
}

fn valid_layout(kmer: &ckmer_api) -> bool {
    kmer.byte_alignment == (4 - kmer.kmer_length % 4) % 4
        && kmer.no_of_rows == kmer.kmer_length.div_ceil(32)
        && kmer.kmer_data.len() == kmer.no_of_rows as usize
}

impl Clone for ckmer_api {
    #[doc = "Original function: CKmerAPI::CKmerAPI (KMC/kmc_api/kmer_api.h:319)"]
    fn clone(&self) -> Self {
        Self {
            kmer_length: self.kmer_length,
            byte_alignment: self.byte_alignment,
            no_of_rows: self.no_of_rows,
            kmer_data: self.kmer_data.clone(),
            symbols: self.symbols.clone(),
        }
    }
}

const CKMER_NUM_CODES: [i8; 256] = ckmer_api_si_si();

#[doc = "Original function: CKmerAPI::_si::_si (KMC/kmc_api/kmer_api.h:267)"]
const fn ckmer_api_si_si() -> [i8; 256] {
    let mut codes = [-1; 256];
    codes[b'A' as usize] = 0;
    codes[b'a' as usize] = 0;
    codes[b'C' as usize] = 1;
    codes[b'c' as usize] = 1;
    codes[b'G' as usize] = 2;
    codes[b'g' as usize] = 2;
    codes[b'T' as usize] = 3;
    codes[b't' as usize] = 3;
    codes
}

#[doc = "Original class: CMmer (KMC/kmc_api/mmer.h:25)"]
#[derive(Clone, Debug, Default)]
pub struct cmmer {
    pub len: u32,
    pub mask: u32,
    pub str_: u32,
    pub current_val: u32,
    pub norm_kind: u32,
    pub norm: &'static [u32],
}

#[doc = "Original function: CMmer::_si::_si (KMC/kmc_api/mmer.h:93)"]
fn cmmer_si_si(len: u32) -> &'static [u32] {
    static NORM: [OnceLock<Vec<u32>>; 7] = [const { OnceLock::new() }; 7];
    NORM[(len - 5) as usize].get_or_init(|| cmmer_si_init_norm(len))
}

#[doc = "Original function: CMmer::CMmer (KMC/kmc_api/mmer.cpp:26)"]
pub fn cmmer_cmmer(len: u32) -> cmmer {
    let norm_kind = match len {
        5..=11 => len,
        _ => 0,
    };
    let norm = if norm_kind != 0 {
        cmmer_si_si(norm_kind)
    } else {
        &[]
    };
    cmmer {
        len,
        mask: 1u32.wrapping_shl(len.wrapping_mul(2)).wrapping_sub(1),
        str_: 0,
        current_val: 0,
        norm_kind,
        norm,
    }
}

#[doc = "Original function: CMmer::is_allowed (KMC/kmc_api/mmer.h:40)"]
pub fn cmmer_is_allowed(mut mmer: u32, len: u32) -> bool {
    if (mmer & 0x3f) == 0x3f {
        return false;
    }
    if (mmer & 0x3f) == 0x3b {
        return false;
    }
    if (mmer & 0x3c) == 0x3c {
        return false;
    }

    for _ in 0..len.wrapping_sub(3) {
        if (mmer & 0xf) == 0 {
            return false;
        }
        mmer >>= 2;
    }

    if mmer == 0 {
        return false;
    }
    if mmer == 0x04 {
        return false;
    }
    if (mmer & 0xf) == 0 {
        return false;
    }

    true
}

#[doc = "Original function: CMmer::_si::get_rev (KMC/kmc_api/mmer.h:68)"]
pub fn cmmer_si_get_rev(mut mmer: u32, len: u32) -> u32 {
    if len > 16 {
        return 0;
    }
    let mut rev = 0u32;
    let mut shift = len.wrapping_mul(2).wrapping_sub(2);
    for _ in 0..len {
        rev = rev.wrapping_add((3u32.wrapping_sub(mmer & 3)).wrapping_shl(shift));
        mmer >>= 2;
        shift = shift.wrapping_sub(2);
    }
    rev
}

#[doc = "Original function: CMmer::_si::init_norm (KMC/kmc_api/mmer.h:81)"]
pub fn cmmer_si_init_norm(len: u32) -> Vec<u32> {
    if len > 11 {
        return Vec::new();
    }
    let special = 1u32.wrapping_shl(len.wrapping_mul(2));
    let mut norm = vec![0u32; special as usize];
    for i in 0..special {
        let rev = cmmer_si_get_rev(i, len);
        let str_val = if cmmer_is_allowed(i, len) { i } else { special };
        let rev_val = if cmmer_is_allowed(rev, len) {
            rev
        } else {
            special
        };
        norm[i as usize] = str_val.min(rev_val);
    }
    norm
}

#[doc = "Original function: CMmer::insert (KMC/kmc_api/mmer.h:121)"]
#[inline]
pub fn cmmer_insert(mmer: &mut cmmer, symb: u8) {
    mmer.str_ = mmer.str_.wrapping_shl(2);
    mmer.str_ = mmer.str_.wrapping_add(u32::from(symb));
    mmer.str_ &= mmer.mask;
    if let Some(&normalized) = mmer.norm.get(mmer.str_ as usize) {
        mmer.current_val = normalized;
    } else {
        let special = 1u32.wrapping_shl(mmer.len.wrapping_mul(2));
        let rev = cmmer_si_get_rev(mmer.str_, mmer.len);
        let str_val = if cmmer_is_allowed(mmer.str_, mmer.len) {
            mmer.str_
        } else {
            special
        };
        let rev_val = if cmmer_is_allowed(rev, mmer.len) {
            rev
        } else {
            special
        };
        mmer.current_val = str_val.min(rev_val);
    }
}

#[doc = "Original function: CMmer::get (KMC/kmc_api/mmer.h:131)"]
#[inline]
pub fn cmmer_get(mmer: &cmmer) -> u32 {
    mmer.current_val
}

#[doc = "Original function: CMmer::operator== (KMC/kmc_api/mmer.h:137)"]
#[inline]
pub fn cmmer_operator_equal(mmer: &cmmer, x: &cmmer) -> bool {
    mmer.current_val == x.current_val
}

#[doc = "Original function: CMmer::operator< (KMC/kmc_api/mmer.h:143)"]
#[inline]
pub fn cmmer_operator_less(mmer: &cmmer, x: &cmmer) -> bool {
    mmer.current_val < x.current_val
}

#[doc = "Original function: CMmer::clear (KMC/kmc_api/mmer.h:149)"]
pub fn cmmer_clear(mmer: &mut cmmer) {
    mmer.str_ = 0;
}

#[doc = "Original function: CMmer::operator<= (KMC/kmc_api/mmer.h:155)"]
#[inline]
pub fn cmmer_operator_less_equal(mmer: &cmmer, x: &cmmer) -> bool {
    mmer.current_val <= x.current_val
}

#[doc = "Original function: CMmer::set (KMC/kmc_api/mmer.h:161)"]
#[inline]
pub fn cmmer_set(mmer: &mut cmmer, x: &cmmer) {
    mmer.str_ = x.str_;
    mmer.current_val = x.current_val;
}

#[doc = "Original function: CMmer::insert (KMC/kmc_api/mmer.h:168)"]
#[inline]
pub fn cmmer_insert_7a8d5ad9(mmer: &mut cmmer, seq: &[u8]) {
    if seq.len() < mmer.len as usize {
        return;
    }
    match mmer.len {
        5 => {
            mmer.str_ = (u32::from(seq[0]) << 8)
                + (u32::from(seq[1]) << 6)
                + (u32::from(seq[2]) << 4)
                + (u32::from(seq[3]) << 2)
                + u32::from(seq[4]);
        }
        6 => {
            mmer.str_ = (u32::from(seq[0]) << 10)
                + (u32::from(seq[1]) << 8)
                + (u32::from(seq[2]) << 6)
                + (u32::from(seq[3]) << 4)
                + (u32::from(seq[4]) << 2)
                + u32::from(seq[5]);
        }
        7 => {
            mmer.str_ = (u32::from(seq[0]) << 12)
                + (u32::from(seq[1]) << 10)
                + (u32::from(seq[2]) << 8)
                + (u32::from(seq[3]) << 6)
                + (u32::from(seq[4]) << 4)
                + (u32::from(seq[5]) << 2)
                + u32::from(seq[6]);
        }
        8 => {
            mmer.str_ = (u32::from(seq[0]) << 14)
                + (u32::from(seq[1]) << 12)
                + (u32::from(seq[2]) << 10)
                + (u32::from(seq[3]) << 8)
                + (u32::from(seq[4]) << 6)
                + (u32::from(seq[5]) << 4)
                + (u32::from(seq[6]) << 2)
                + u32::from(seq[7]);
        }
        9 => {
            mmer.str_ = (u32::from(seq[0]) << 16)
                + (u32::from(seq[1]) << 14)
                + (u32::from(seq[2]) << 12)
                + (u32::from(seq[3]) << 10)
                + (u32::from(seq[4]) << 8)
                + (u32::from(seq[5]) << 6)
                + (u32::from(seq[6]) << 4)
                + (u32::from(seq[7]) << 2)
                + u32::from(seq[8]);
        }
        10 => {
            mmer.str_ = (u32::from(seq[0]) << 18)
                + (u32::from(seq[1]) << 16)
                + (u32::from(seq[2]) << 14)
                + (u32::from(seq[3]) << 12)
                + (u32::from(seq[4]) << 10)
                + (u32::from(seq[5]) << 8)
                + (u32::from(seq[6]) << 6)
                + (u32::from(seq[7]) << 4)
                + (u32::from(seq[8]) << 2)
                + u32::from(seq[9]);
        }
        11 => {
            mmer.str_ = (u32::from(seq[0]) << 20)
                + (u32::from(seq[1]) << 18)
                + (u32::from(seq[2]) << 16)
                + (u32::from(seq[3]) << 14)
                + (u32::from(seq[4]) << 12)
                + (u32::from(seq[5]) << 10)
                + (u32::from(seq[6]) << 8)
                + (u32::from(seq[7]) << 6)
                + (u32::from(seq[8]) << 4)
                + (u32::from(seq[9]) << 2)
                + u32::from(seq[10]);
        }
        _ => {
            mmer.str_ = seq
                .iter()
                .take(mmer.len as usize)
                .fold(0u32, |value, &symbol| {
                    (value << 2).wrapping_add(u32::from(symbol)) & mmer.mask
                });
        }
    }

    if let Some(&normalized) = mmer.norm.get(mmer.str_ as usize) {
        mmer.current_val = normalized;
    } else {
        let special = 1u32.wrapping_shl(mmer.len.wrapping_mul(2));
        let rev = cmmer_si_get_rev(mmer.str_, mmer.len);
        let str_val = if cmmer_is_allowed(mmer.str_, mmer.len) {
            mmer.str_
        } else {
            special
        };
        let rev_val = if cmmer_is_allowed(rev, mmer.len) {
            rev
        } else {
            special
        };
        mmer.current_val = str_val.min(rev_val);
    }
}

#[doc = "Original function: CKmerAPI::CKmerAPI (KMC/kmc_api/kmer_api.h:284)"]
pub fn ckmer_api_ckmer_api(length: u32) -> ckmer_api {
    let byte_alignment = (4 - length % 4) % 4;
    let no_of_rows = length.div_ceil(32);
    ckmer_api {
        kmer_length: length,
        byte_alignment,
        no_of_rows,
        kmer_data: vec![0; no_of_rows as usize],
        symbols: String::new(),
    }
}

#[doc = "Original function: CKmerAPI::clear (KMC/kmc_api/kmer_api.h:39)"]
pub fn ckmer_api_clear(kmer: &mut ckmer_api) {
    kmer.kmer_data.fill(0);
    kmer.symbols.clear();
}

#[doc = "Original function: CKmerAPI::insert2bits (KMC/kmc_api/kmer_api.h:45)"]
pub fn ckmer_api_insert2bits(kmer: &mut ckmer_api, pos: u32, val: u8) {
    let idx = pos.wrapping_add(kmer.byte_alignment) >> 5;
    let Some(word) = kmer.kmer_data.get_mut(idx as usize) else {
        return;
    };
    let shift = 62u32.wrapping_sub(((pos.wrapping_add(kmer.byte_alignment)) & 31) * 2);
    *word = word.wrapping_add(u64::from(val).wrapping_shl(shift));
}

#[doc = "Original function: CKmerAPI::extract2bits (KMC/kmc_api/kmer_api.h:50)"]
pub fn ckmer_api_extract2bits(kmer: &ckmer_api, pos: u32) -> u8 {
    let idx = pos.wrapping_add(kmer.byte_alignment) >> 5;
    let Some(word) = kmer.kmer_data.get(idx as usize) else {
        return 0;
    };
    let shift = 62u32.wrapping_sub(((pos.wrapping_add(kmer.byte_alignment)) & 31) * 2);
    word.wrapping_shr(shift) as u8 & 3
}

#[doc = "Original function: CKmerAPI::SHL_insert2bits (KMC/kmc_api/kmer_api.h:55)"]
pub fn ckmer_api_shl_insert2bits(kmer: &mut ckmer_api, val: u8) {
    if !valid_layout(kmer) || kmer.kmer_data.is_empty() {
        return;
    }
    kmer.kmer_data[0] = kmer.kmer_data[0].wrapping_shl(2);
    if kmer.byte_alignment != 0 {
        let align_bits = kmer.byte_alignment.wrapping_mul(2);
        let mask = !((1u64.wrapping_shl(align_bits).wrapping_sub(1)).wrapping_shl(64 - align_bits));
        kmer.kmer_data[0] &= mask;
    }
    for i in 1..kmer.no_of_rows as usize {
        let carry = kmer.kmer_data[i].wrapping_shr(62);
        kmer.kmer_data[i - 1] = kmer.kmer_data[i - 1].wrapping_add(carry);
        kmer.kmer_data[i] = kmer.kmer_data[i].wrapping_shl(2);
    }
    let last = kmer.no_of_rows as usize - 1;
    let shift = 62u32.wrapping_sub(
        ((kmer
            .kmer_length
            .wrapping_sub(1)
            .wrapping_add(kmer.byte_alignment))
            & 31)
            * 2,
    );
    kmer.kmer_data[last] = kmer.kmer_data[last].wrapping_add(u64::from(val).wrapping_shl(shift));
}

#[doc = "Original function: CKmerAPI::SHR_insert2bits (KMC/kmc_api/kmer_api.h:72)"]
pub fn ckmer_api_shr_insert2bits(kmer: &mut ckmer_api, val: u8) {
    if !valid_layout(kmer) || kmer.kmer_data.is_empty() {
        return;
    }
    for i in (1..kmer.no_of_rows as usize).rev() {
        kmer.kmer_data[i] = kmer.kmer_data[i].wrapping_shr(2);
        kmer.kmer_data[i] = kmer.kmer_data[i].wrapping_add(kmer.kmer_data[i - 1].wrapping_shl(62));
    }
    kmer.kmer_data[0] = kmer.kmer_data[0].wrapping_shr(2);
    let last = kmer.no_of_rows as usize - 1;
    let used_symbols_in_last = kmer
        .kmer_length
        .wrapping_add(kmer.byte_alignment)
        .wrapping_sub(kmer.no_of_rows.wrapping_sub(1).wrapping_mul(32));
    let falling_bits = (32u32.wrapping_sub(used_symbols_in_last)).wrapping_mul(2);
    if falling_bits < 64 {
        kmer.kmer_data[last] &= !(1u64.wrapping_shl(falling_bits).wrapping_sub(1));
    }
    kmer.kmer_data[0] = kmer.kmer_data[0]
        .wrapping_add((u64::from(val).wrapping_shl(62)).wrapping_shr(kmer.byte_alignment * 2));
}

#[doc = "Original function: CKmerAPI::from_binary (KMC/kmc_api/kmer_api.h:85)"]
pub fn ckmer_api_from_binary(kmer: &mut ckmer_api, input: &[u8]) {
    ckmer_api_clear(kmer);
    for i in 0..kmer.kmer_length {
        ckmer_api_insert2bits(kmer, i, input.get(i as usize).copied().unwrap_or(0));
    }
}

#[doc = "Original function: CKmerAPI::from_binary_rev (KMC/kmc_api/kmer_api.h:93)"]
pub fn ckmer_api_from_binary_rev(kmer: &mut ckmer_api, input: &[u8]) {
    ckmer_api_clear(kmer);
    for i in 0..kmer.kmer_length {
        let rev_pos = kmer.kmer_length.wrapping_sub(i).wrapping_sub(1);
        ckmer_api_insert2bits(
            kmer,
            i,
            3u8.wrapping_sub(input.get(rev_pos as usize).copied().unwrap_or(0)),
        );
    }
}

#[doc = "Original function: CKmerAPI::to_string_impl (KMC/kmc_api/kmer_api.h:102)"]
pub fn ckmer_api_to_string_impl(kmer: &ckmer_api, mut write: impl FnMut(char)) {
    let mut temp_byte_alignment = kmer.byte_alignment;
    let mut cur_string_size = 0u32;
    for row_counter in 0..kmer.no_of_rows as usize {
        let word = kmer.kmer_data.get(row_counter).copied().unwrap_or(0);
        for byte_idx in (0..8).rev() {
            let byte = (word >> (byte_idx * 8)) as u8;
            for (slot, shift) in [6u8, 4, 2, 0].into_iter().enumerate() {
                if cur_string_size == kmer.kmer_length {
                    return;
                }
                if slot < 3 && cur_string_size == 0 && temp_byte_alignment != 0 {
                    temp_byte_alignment = temp_byte_alignment.wrapping_sub(1);
                } else {
                    let c = (byte >> shift) & 3;
                    write(['A', 'C', 'G', 'T'][c as usize]);
                    cur_string_size = cur_string_size.wrapping_add(1);
                }
            }
        }
    }
}

#[doc = "Original function: CKmerAPI::from_string_impl (KMC/kmc_api/kmer_api.h:157)"]
pub fn ckmer_api_from_string_impl(kmer: &mut ckmer_api, iter: &[u8], len: u32) -> bool {
    let Some(iter) = iter.get(..len as usize) else {
        return false;
    };
    if iter.iter().any(|&b| CKMER_NUM_CODES[b as usize] < 0) {
        return false;
    }
    if kmer.kmer_length != len || !valid_layout(kmer) {
        *kmer = ckmer_api_ckmer_api(len);
    } else {
        kmer.kmer_data.fill(0);
    }
    for (i, base) in iter.iter().copied().take(len as usize).enumerate() {
        let c_binary = CKMER_NUM_CODES[base as usize];
        if c_binary < 0 {
            return false;
        }
        let c_binary = c_binary as u64;
        let pos = (i as u32).wrapping_add(kmer.byte_alignment);
        let row = (pos >> 5) as usize;
        let current_pos = (pos & 31).wrapping_mul(2);
        if let Some(word) = kmer.kmer_data.get_mut(row) {
            *word |= c_binary << (62 - current_pos);
        }
    }
    kmer.symbols = String::from_utf8_lossy(iter).to_string();
    true
}

#[doc = "Original function: CKmerAPI::operator= (KMC/kmc_api/kmer_api.h:335)"]
pub fn ckmer_api_operator_assign(kmer: &mut ckmer_api, other: &ckmer_api) -> ckmer_api {
    kmer.clone_from(other);
    kmer.clone()
}

#[doc = "Original function: CKmerAPI::operator== (KMC/kmc_api/kmer_api.h:358)"]
pub fn ckmer_api_operator_equal(kmer: &ckmer_api, other: &ckmer_api) -> bool {
    if other.kmer_length != kmer.kmer_length {
        return false;
    }
    for i in 0..kmer.no_of_rows as usize {
        if other.kmer_data.get(i).copied().unwrap_or(0)
            != kmer.kmer_data.get(i).copied().unwrap_or(0)
        {
            return false;
        }
    }
    true
}

#[doc = "Original function: CKmerAPI::operator< (KMC/kmc_api/kmer_api.h:374)"]
pub fn ckmer_api_operator_less(kmer: &ckmer_api, other: &ckmer_api) -> bool {
    if other.kmer_length != kmer.kmer_length {
        return false;
    }
    for i in 0..kmer.no_of_rows as usize {
        let lhs = other.kmer_data.get(i).copied().unwrap_or(0);
        let rhs = kmer.kmer_data.get(i).copied().unwrap_or(0);
        if lhs > rhs {
            return true;
        } else if lhs < rhs {
            return false;
        }
    }
    false
}

#[doc = "Original function: CKmerAPI::get_asci_symbol (KMC/kmc_api/kmer_api.h:395)"]
pub fn ckmer_api_get_asci_symbol(kmer: &ckmer_api, pos: u32) -> char {
    if pos >= kmer.kmer_length {
        return '\0';
    }
    ['A', 'C', 'G', 'T'][ckmer_api_extract2bits(kmer, pos) as usize]
}

#[doc = "Original function: CKmerAPI::get_num_symbol (KMC/kmc_api/kmer_api.h:415)"]
pub fn ckmer_api_get_num_symbol(kmer: &ckmer_api, pos: u32) -> u8 {
    if pos >= kmer.kmer_length {
        return 0;
    }
    ckmer_api_extract2bits(kmer, pos)
}

#[doc = "Original function: CKmerAPI::to_string (KMC/kmc_api/kmer_api.h:434)"]
pub fn ckmer_api_to_string(kmer: &ckmer_api) -> String {
    let mut string_kmer = String::with_capacity(kmer.kmer_length as usize);
    ckmer_api_to_string_impl(kmer, |symbol| string_kmer.push(symbol));
    string_kmer
}

#[doc = "Original function: CKmerAPI::to_string (KMC/kmc_api/kmer_api.h:445)"]
pub fn ckmer_api_to_string_2d1564fd(kmer: &ckmer_api, out: &mut [u8]) {
    if !valid_layout(kmer) {
        out.fill(0);
        return;
    }
    const SYMBOLS: [[u8; 4]; 256] = {
        let bases = *b"ACGT";
        let mut table = [[0; 4]; 256];
        let mut i = 0;
        while i < table.len() {
            table[i] = [
                bases[i >> 6],
                bases[(i >> 4) & 3],
                bases[(i >> 2) & 3],
                bases[i & 3],
            ];
            i += 1;
        }
        table
    };

    let (mut output, terminator) = out.split_at_mut((kmer.kmer_length as usize).min(out.len()));
    let mut alignment = kmer.byte_alignment as usize;
    for row in 0..kmer.no_of_rows as usize {
        let word = kmer.kmer_data.get(row).copied().unwrap_or(0);
        for byte in word.to_be_bytes() {
            if output.is_empty() {
                break;
            }
            let symbols = &SYMBOLS[byte as usize][alignment..];
            let (dest, rest) = output.split_at_mut(symbols.len().min(output.len()));
            dest.copy_from_slice(&symbols[..dest.len()]);
            output = rest;
            alignment = 0;
        }
    }
    if let Some(byte) = terminator.first_mut() {
        *byte = 0;
    }
}

#[doc = "Original function: CKmerAPI::to_long (KMC/kmc_api/kmer_api.h:452)"]
pub fn ckmer_api_to_long(kmer: &ckmer_api, out: &mut Vec<u64>) {
    if !valid_layout(kmer) {
        out.clear();
        return;
    }
    out.resize(kmer.no_of_rows as usize, 0);
    if kmer.no_of_rows == 0 {
        return;
    }
    let offset = 62u32.wrapping_sub(
        (kmer
            .kmer_length
            .wrapping_sub(1)
            .wrapping_add(kmer.byte_alignment)
            & 31)
            .wrapping_mul(2),
    );
    if offset != 0 {
        for i in (1..kmer.no_of_rows as usize).rev() {
            out[i] = kmer.kmer_data[i] >> offset;
            out[i] = out[i].wrapping_add(kmer.kmer_data[i - 1].wrapping_shl(64 - offset));
        }
        out[0] = kmer.kmer_data[0] >> offset;
    } else {
        for i in (0..kmer.no_of_rows as usize).rev() {
            out[i] = kmer.kmer_data[i];
        }
    }
}

#[doc = "Original function: CKmerAPI::to_string (KMC/kmc_api/kmer_api.h:476)"]
pub fn ckmer_api_to_string_c1523c5d(kmer: &ckmer_api, out: &mut String) {
    out.clear();
    out.reserve(kmer.kmer_length as usize);
    ckmer_api_to_string_impl(kmer, |symbol| out.push(symbol));
}

#[doc = "Original function: CKmerAPI::from_string (KMC/kmc_api/kmer_api.h:487)"]
pub fn ckmer_api_from_string(kmer: &mut ckmer_api, kmer_string: &str) -> bool {
    let mut len = 0;
    for c in kmer_string.bytes().take_while(|&c| c != 0) {
        if CKMER_NUM_CODES[c as usize] == -1 {
            return false;
        }
        len += 1;
    }
    ckmer_api_from_string_impl(kmer, &kmer_string.as_bytes()[..len], len as u32)
}

#[doc = "Original function: CKmerAPI::from_string (KMC/kmc_api/kmer_api.h:503)"]
pub fn ckmer_api_from_string_c434b81d(kmer: &mut ckmer_api, kmer_string: &str) -> bool {
    for c in kmer_string.bytes() {
        if CKMER_NUM_CODES[c as usize] == -1 {
            return false;
        }
    }
    ckmer_api_from_string_impl(kmer, kmer_string.as_bytes(), kmer_string.len() as u32)
}

#[doc = "Original function: CKmerAPI::reverse (KMC/kmc_api/kmer_api.h:516)"]
pub fn ckmer_api_reverse(kmer: &mut ckmer_api) -> bool {
    if !valid_layout(kmer) || kmer.kmer_data.is_empty() {
        return false;
    }

    const REV_COMP_BYTES_LUT: [u8; 256] = {
        let mut table = [0; 256];
        let mut i = 0u16;
        while i < 256 {
            let b = i as u8;
            table[i as usize] = !((b << 6) | ((b & 12) << 2) | ((b & 48) >> 2) | (b >> 6));
            i += 1;
        }
        table
    };

    let rows = kmer.no_of_rows as usize;
    let alignment = 2 * kmer.byte_alignment;
    let size_in_bytes = kmer.kmer_length.div_ceil(4) as usize - 8 * (rows - 1);

    if rows == 1 {
        kmer.kmer_data[0] <<= alignment;
    } else {
        if size_in_bytes != 8 {
            let padding = 64 - 8 * size_in_bytes as u32;
            for row in (1..rows).rev() {
                let word = (kmer.kmer_data[row] >> (padding - alignment))
                    | (kmer.kmer_data[row - 1] << (64 - padding + alignment));
                let mut bytes = word.to_le_bytes();
                bytes.reverse();
                for byte in &mut bytes {
                    *byte = REV_COMP_BYTES_LUT[*byte as usize];
                }
                kmer.kmer_data[row] = u64::from_le_bytes(bytes);
            }
            kmer.kmer_data[0] >>= padding - alignment;
            kmer.kmer_data[0] <<= padding;
        } else {
            let mut to_less_sign_row = 0;
            for row in (1..rows).rev() {
                let from_less_sign_row = to_less_sign_row;
                if alignment != 0 {
                    to_less_sign_row = kmer.kmer_data[row] >> (64 - alignment);
                }
                let word = (kmer.kmer_data[row] << alignment) | from_less_sign_row;
                let mut bytes = word.to_le_bytes();
                bytes.reverse();
                for byte in &mut bytes {
                    *byte = REV_COMP_BYTES_LUT[*byte as usize];
                }
                kmer.kmer_data[row] = u64::from_le_bytes(bytes);
            }
            kmer.kmer_data[0] <<= alignment;
            kmer.kmer_data[0] |= to_less_sign_row;
        }
    }

    let mut bytes = kmer.kmer_data[0].to_le_bytes();
    let used = &mut bytes[8 - size_in_bytes..];
    used.reverse();
    for byte in used {
        *byte = REV_COMP_BYTES_LUT[*byte as usize];
    }
    kmer.kmer_data[0] = u64::from_le_bytes(bytes);
    kmer.kmer_data.reverse();
    kmer.kmer_data[0] &= u64::MAX >> alignment;
    kmer.symbols = ckmer_api_to_string(kmer);

    true
}

#[doc = "Original function: CKmerAPI::get_signature (KMC/kmc_api/kmer_api.h:654)"]
pub fn ckmer_api_get_signature(kmer: &ckmer_api, sig_len: u32) -> u32 {
    if sig_len > 16 {
        return 0;
    }
    let mut cur_mmr = cmmer_cmmer(sig_len);
    for i in 0..sig_len {
        let symb = ckmer_api_get_num_symbol(kmer, i);
        cmmer_insert(&mut cur_mmr, symb);
    }
    let mut min_mmr = cur_mmr.clone();
    for i in sig_len..kmer.kmer_length {
        let symb = ckmer_api_get_num_symbol(kmer, i);
        cmmer_insert(&mut cur_mmr, symb);
        if cmmer_operator_less(&cur_mmr, &min_mmr) {
            min_mmr = cur_mmr.clone();
        }
    }
    cmmer_get(&min_mmr)
}

#[doc = "Original function: CKMCFile::OpenForRA (KMC/kmc_api/kmc_file.cpp:25)"]
pub fn ckmcfile_open_for_ra(file: &mut ckmcfile, file_name: &str) -> bool {
    if file.file_pre.is_some() || file.file_suf.is_some() || !file.pre_data.is_empty() {
        return false;
    }
    let Some((mut opened, suf)) = ckmcfile_prepare_open(file_name, KmcFileOpenMode::OpenedForRa)
    else {
        return false;
    };
    let suf_size = opened.suffix_file_total_to_read;
    let Ok(suf_len) = usize::try_from(suf_size) else {
        return false;
    };
    let mut suffix = Vec::new();
    if suffix.try_reserve_exact(suf_len).is_err() {
        return false;
    }
    if suf.take(suf_size).read_to_end(&mut suffix).is_err() || suffix.len() != suf_len {
        return false;
    }
    opened.sufix_file_buf = suffix;
    opened.is_opened = KmcFileOpenMode::OpenedForRa;
    *file = opened;
    true
}

#[doc = "Original function: CKMCFile::OpenForListing (KMC/kmc_api/kmc_file.cpp:61)"]
pub fn ckmcfile_open_for_listing(file: &mut ckmcfile, file_name: &str) -> bool {
    if file.is_opened != KmcFileOpenMode::Closed
        || file.file_pre.is_some()
        || file.file_suf.is_some()
        || !file.pre_data.is_empty()
        || !file.suffix_data.is_empty()
    {
        return false;
    }
    let Some((mut opened, suf)) =
        ckmcfile_prepare_open(file_name, KmcFileOpenMode::OpenedForListing)
    else {
        return false;
    };
    opened.file_suf = Some(Arc::new(Mutex::new(suf)));
    opened.suf_file_left_to_read = opened.suffix_file_total_to_read;
    if !ckmcfile_reload_sufix_file_buf(&mut opened) {
        return false;
    }
    opened.is_opened = KmcFileOpenMode::OpenedForListing;
    opened.end_of_file = opened.total_kmers == 0;
    *file = opened;
    true
}

fn ckmcfile_prepare_open(file_name: &str, open_mode: KmcFileOpenMode) -> Option<(ckmcfile, File)> {
    let pre_path = format!("{file_name}.kmc_pre");
    let suf_path = format!("{file_name}.kmc_suf");
    let (pre, size) = ckmcfile_open_asingle_file(&pre_path, b"KMCP")?;
    let mut opened = ckmcfile {
        pre_path,
        suf_path,
        file_pre: Some(Arc::new(Mutex::new(pre))),
        ..ckmcfile::default()
    };
    if !ckmcfile_read_params_from_prefix_file_buf(&mut opened, size, open_mode) {
        return None;
    }
    let (suf, suf_size) = ckmcfile_open_asingle_file(&opened.suf_path, b"KMCS")?;
    let expected_size = opened
        .total_kmers
        .checked_mul(u64::from(opened.sufix_rec_size))?;
    if suf_size != expected_size {
        return None;
    }
    opened.suffix_file_total_to_read = suf_size;
    Some((opened, suf))
}

#[doc = "Original function: CKMCFile::CKMCFile (KMC/kmc_api/kmc_file.cpp:102)"]
pub fn ckmcfile_ckmcfile() -> ckmcfile {
    ckmcfile::default()
}

#[doc = "Original function: CKMCFile::~CKMCFile (KMC/kmc_api/kmc_file.cpp:115)"]
pub fn ckmcfile_destructor_ckmcfile(file: &mut ckmcfile) {
    if file.is_opened != KmcFileOpenMode::Closed {
        let _ = ckmcfile_close(file);
    }
    file.pre_path.clear();
    file.suf_path.clear();
    file.file_pre = None;
    file.file_suf = None;
    file.pre_data.clear();
    file.suffix_data.clear();
    file.prefix_file_buf.clear();
    file.prefix_file_buffer_for_listing_mode = None;
    file.sufix_file_buf.clear();
    file.signature_map.clear();
    file.suf_file_left_to_read = 0;
    file.suffix_file_total_to_read = 0;
    file.index_in_partial_buf = 0;
    file.sufix_number = 0;
    file.prefix_listing_pos = 0;
    file.end_of_file = false;
}

#[doc = "Original function: CKMCFile::OpenASingleFile (KMC/kmc_api/kmc_file.cpp:133)"]
pub fn ckmcfile_open_asingle_file(file_name: &str, marker: &[u8; 4]) -> Option<(File, u64)> {
    let mut file = File::open(file_name).ok()?;
    let payload_size = file.seek(SeekFrom::End(0)).ok()?.checked_sub(8)?;
    let mut file_marker = [0; 4];
    file.seek(SeekFrom::End(-4)).ok()?;
    file.read_exact(&mut file_marker).ok()?;
    if &file_marker != marker {
        return None;
    }
    file.rewind().ok()?;
    file.read_exact(&mut file_marker).ok()?;
    if &file_marker != marker {
        return None;
    }
    Some((file, payload_size))
}

#[doc = "Original function: CKMCFile::ReadParamsFrom_prefix_file_buf (KMC/kmc_api/kmc_file.cpp:178)"]
pub fn ckmcfile_read_params_from_prefix_file_buf(
    file: &mut ckmcfile,
    mut size: u64,
    open_mode: KmcFileOpenMode,
) -> bool {
    let on_disk = file.file_pre.is_some();
    let file_len = if on_disk {
        size.saturating_add(8)
    } else {
        file.pre_data.len() as u64
    };
    let read = |pos: u64, buffer: &mut [u8]| -> bool {
        if let Some(pre) = &file.file_pre {
            pre.lock().ok().is_some_and(|mut pre| {
                pre.seek(SeekFrom::Start(pos)).is_ok() && pre.read_exact(buffer).is_ok()
            })
        } else if let Some(data) = file
            .pre_data
            .get(pos as usize..)
            .and_then(|rest| rest.get(..buffer.len()))
        {
            buffer.copy_from_slice(data);
            true
        } else {
            false
        }
    };
    if file_len < 20 {
        return false;
    }
    let mut marker = [0; 4];
    if !read(0, &mut marker)
        || &marker != b"KMCP"
        || !read(file_len - 4, &mut marker)
        || &marker != b"KMCP"
    {
        return false;
    }
    let read_u32 = |pos| -> Option<u32> {
        let mut bytes = [0; 4];
        read(pos, &mut bytes).then(|| u32::from_le_bytes(bytes))
    };
    let read_u64 = |pos| -> Option<u64> {
        let mut bytes = [0; 8];
        read(pos, &mut bytes).then(|| u64::from_le_bytes(bytes))
    };
    let read_byte = |pos| -> Option<u8> {
        let mut byte = [0];
        read(pos, &mut byte).then_some(byte[0])
    };

    let Some(kmc_version) = read_u32(file_len - 12) else {
        return false;
    };
    file.kmc_version = kmc_version;
    if kmc_version != 0 && kmc_version != 0x200 {
        return false;
    }

    let header_offset = if on_disk {
        read_u32(file_len - 8).map(u64::from)
    } else {
        read_byte(file_len - 8).map(u64::from)
    };
    let Some(header_offset) = header_offset else {
        return false;
    };
    size = size.saturating_sub(4);
    let Some(header_start) = file_len.checked_sub(header_offset + 8) else {
        return false;
    };
    if on_disk && (header_start < 4 || header_offset < if kmc_version == 0x200 { 40 } else { 36 }) {
        return false;
    }

    let (Some(kmer_length), Some(mode), Some(counter_size), Some(lut_prefix_length)) = (
        read_u32(header_start),
        read_u32(header_start + 4),
        read_u32(header_start + 8),
        read_u32(header_start + 12),
    ) else {
        return false;
    };
    file.kmer_length = kmer_length;
    file.mode = mode;
    if file.mode != 0 {
        return false;
    }
    file.counter_size = counter_size;
    file.lut_prefix_length = lut_prefix_length;
    if on_disk
        && (kmer_length == 0
            || kmer_length > 256
            || counter_size > 8
            || lut_prefix_length > 31
            || !kmer_length
                .checked_sub(lut_prefix_length)
                .is_some_and(|len| len % 4 == 0))
    {
        return false;
    }

    if kmc_version == 0x200 {
        let (Some(signature_len), Some(min_count), Some(max_count), Some(total_kmers)) = (
            read_u32(header_start + 16),
            read_u32(header_start + 20),
            read_u32(header_start + 24),
            read_u64(header_start + 28),
        ) else {
            return false;
        };
        if on_disk && (signature_len > kmer_length || signature_len > 15 || lut_prefix_length > 15)
        {
            return false;
        }
        file.signature_len = signature_len;
        file.min_count = min_count;
        file.original_min_count = file.min_count;
        file.max_count = u64::from(max_count);
        file.original_max_count = file.max_count;
        file.total_kmers = total_kmers;
        file.both_strands = read_byte(header_start + 36).unwrap_or(1) == 0;

        let signature_map_size = 1usize
            .wrapping_shl(file.signature_len.wrapping_mul(2))
            .wrapping_add(1);
        let Some(signature_map_bytes) = signature_map_size.checked_mul(4) else {
            return false;
        };
        if signature_map_bytes as u64 > file_len {
            return false;
        }
        file.single_lut_size = 1u32.wrapping_shl(file.lut_prefix_length.wrapping_mul(2));
        let lut_area_size = if on_disk {
            let Some(bytes) = header_start
                .checked_sub(signature_map_bytes as u64)
                .and_then(|start| start.checked_sub(12))
            else {
                return false;
            };
            if bytes % (8 * u64::from(file.single_lut_size)) != 0
                || (bytes == 0 && total_kmers != 0)
            {
                return false;
            }
            bytes
        } else {
            size.saturating_sub(signature_map_bytes as u64 + header_offset + 8)
        };
        if lut_area_size % 8 != 0 {
            return false;
        }
        let sig_start = 4 + lut_area_size + 8;
        let Some(mut signature_bytes) = ckmcfile_allocate_bytes(signature_map_bytes) else {
            return false;
        };
        if !read(sig_start, &mut signature_bytes) {
            return false;
        }
        file.signature_map = signature_bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|chunk| u32::from_le_bytes(*chunk))
            .collect();

        let last_data_index = lut_area_size / 8;
        if open_mode == KmcFileOpenMode::OpenedForListing {
            let mut in_memory = Vec::new();
            if file.file_pre.is_none() {
                let mut lut_bytes = vec![0; lut_area_size as usize];
                if read(12, &mut lut_bytes) {
                    in_memory = lut_bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|chunk| u64::from_le_bytes(*chunk))
                        .collect();
                }
            }
            let mut buffer =
                cprefix_file_buffer_for_listing_mode_cprefix_file_buffer_for_listing_mode(
                    in_memory,
                    last_data_index,
                    file.lut_prefix_length as u64,
                    false,
                    file.total_kmers,
                );
            buffer.file = file.file_pre.clone();
            file.prefix_file_buffer_for_listing_mode = Some(buffer);
            file.prefix_file_buf.clear();
        } else {
            let Ok(length) = usize::try_from(lut_area_size + 8) else {
                return false;
            };
            let Some(mut lut_bytes) = ckmcfile_allocate_bytes(length) else {
                return false;
            };
            if !read(4, &mut lut_bytes) {
                return false;
            }
            file.prefix_file_buf = lut_bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|chunk| u64::from_le_bytes(*chunk))
                .collect();
            file.prefix_file_buf[last_data_index as usize] = file.total_kmers.wrapping_add(1);
        }
    } else {
        let (Some(min_count), Some(max_count_lo), Some(total_kmers)) = (
            read_u32(header_start + 16),
            read_u32(header_start + 20),
            read_u64(header_start + 24),
        ) else {
            return false;
        };
        file.signature_len = 0;
        file.min_count = min_count;
        file.original_min_count = file.min_count;
        file.total_kmers = total_kmers;
        file.both_strands = read_byte(header_start + 32).unwrap_or(1) == 0;
        // Standard KMC1 headers pad the strand flag to four bytes. Compact
        // 41-byte headers omit the padding and end with the version word.
        let max_count_hi = match header_offset {
            41 => read_u32(header_start + 33),
            44.. => read_u32(header_start + 36),
            _ => None,
        }
        .unwrap_or(0);
        file.max_count = max_count_lo as u64 + ((max_count_hi as u64) << 32);
        file.original_max_count = file.max_count;
        let prefix_shift = file.lut_prefix_length.wrapping_mul(2);
        let prefix_file_buf_size = if on_disk {
            let Some(entries) = 1usize
                .checked_shl(prefix_shift)
                .and_then(|n| n.checked_add(1))
            else {
                return false;
            };
            entries
        } else {
            1usize.wrapping_shl(prefix_shift).wrapping_add(1)
        };
        let last_data_index = prefix_file_buf_size.wrapping_sub(1);
        if on_disk && (last_data_index as u64 > (header_start - 4) / 8) {
            return false;
        }
        if open_mode == KmcFileOpenMode::OpenedForListing {
            let mut in_memory = Vec::new();
            if file.file_pre.is_none() && last_data_index as u64 <= file_len / 8 {
                let mut lut_bytes = vec![0; last_data_index * 8];
                if read(12, &mut lut_bytes) {
                    in_memory = lut_bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|chunk| u64::from_le_bytes(*chunk))
                        .collect();
                }
            }
            let mut buffer =
                cprefix_file_buffer_for_listing_mode_cprefix_file_buffer_for_listing_mode(
                    in_memory,
                    last_data_index as u64,
                    file.lut_prefix_length as u64,
                    true,
                    file.total_kmers,
                );
            buffer.file = file.file_pre.clone();
            file.prefix_file_buffer_for_listing_mode = Some(buffer);
            file.prefix_file_buf.clear();
        } else {
            if prefix_file_buf_size as u64 > file_len / 8 {
                return false;
            }
            let Some(length) = prefix_file_buf_size.checked_mul(8) else {
                return false;
            };
            let Some(mut lut_bytes) = ckmcfile_allocate_bytes(length) else {
                return false;
            };
            if !read(4, &mut lut_bytes) {
                return false;
            }
            file.prefix_file_buf = lut_bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|chunk| u64::from_le_bytes(*chunk))
                .collect();
            file.prefix_file_buf[last_data_index] = file.total_kmers.wrapping_add(1);
        }
    }

    file.prefix_mask = 1u64
        .wrapping_shl(file.lut_prefix_length.wrapping_mul(2))
        .wrapping_sub(1);
    file.sufix_size = file.kmer_length.wrapping_sub(file.lut_prefix_length) / 4;
    file.sufix_rec_size = file.sufix_size.wrapping_add(file.counter_size);
    file.prefix_listing_pos = 1;
    if open_mode == KmcFileOpenMode::OpenedForRa {
        file.file_pre = None;
        file.pre_data.clear();
    }
    true
}

fn ckmcfile_allocate_bytes(length: usize) -> Option<Vec<u8>> {
    let mut buffer = Vec::new();
    buffer.try_reserve_exact(length).ok()?;
    buffer.resize(length, 0);
    Some(buffer)
}

// A zero result means absence to callers of GetCountersForRead. Clamp
// after filtering in u64 so large counts cannot wrap to zero.
fn narrow_count(count: u64) -> u32 {
    u32::try_from(count).unwrap_or(u32::MAX)
}

#[doc = "Original function: CKMCFile::CheckKmer (KMC/kmc_api/kmc_file.cpp:333)"]
/// Saturates at u32::MAX. Use [ckmcfile_check_kmer_1fb8c5b3] for the full count.
pub fn ckmcfile_check_kmer(file: &ckmcfile, kmer: &ckmer_api, count: &mut u32) -> bool {
    if kmer.kmer_length != file.kmer_length
        || file.kmer_length == 0
        || (kmer.byte_alignment > 3
            || (!kmer.kmer_data.is_empty() && kmer.byte_alignment != 0 && !valid_layout(kmer)))
    {
        return false;
    }
    if file.is_opened != KmcFileOpenMode::OpenedForRa || file.end_of_file {
        return false;
    }

    let symbols = kmer.symbols.to_ascii_uppercase();
    let build_from_symbols = kmer.kmer_data.is_empty();
    if build_from_symbols && symbols.len() != file.kmer_length as usize {
        return false;
    }
    let byte_alignment = if kmer.byte_alignment != 0 {
        kmer.byte_alignment
    } else if !file.kmer_length.is_multiple_of(4) {
        4 - file.kmer_length % 4
    } else {
        0
    };
    let aligned_kmer_length = file.kmer_length.wrapping_add(byte_alignment);
    let no_of_rows = if !aligned_kmer_length.is_multiple_of(32) {
        aligned_kmer_length / 32 + 1
    } else {
        aligned_kmer_length / 32
    };
    let mut packed = if build_from_symbols {
        let mut data = Vec::new();
        let mut row = 0u64;
        for (i, base) in symbols.bytes().enumerate() {
            let code = match base {
                b'A' => 0u64,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    return false;
                }
            };
            let pos = (i as u32).wrapping_add(byte_alignment);
            if pos != 0 && pos % 32 == 0 {
                data.push(row);
                row = 0;
            }
            let bit_pos = ((pos % 32) * 2) as u64;
            row |= code << (62 - bit_pos);
        }
        if no_of_rows != 0 {
            data.push(row);
            data.resize(no_of_rows as usize, 0);
        }
        data
    } else {
        kmer.kmer_data.clone()
    };
    if packed.is_empty() {
        packed.push(0);
    }

    let pattern_offset = 64u32
        .saturating_sub(file.lut_prefix_length.wrapping_mul(2))
        .saturating_sub(byte_alignment.wrapping_mul(2));
    let pattern_prefix_value = packed[0].checked_shr(pattern_offset).unwrap_or(0);
    if (pattern_prefix_value as usize).saturating_add(1) >= file.prefix_file_buf.len() {
        return false;
    }
    let search_kmer = ckmer_api {
        kmer_length: file.kmer_length,
        byte_alignment,
        no_of_rows,
        kmer_data: packed,
        symbols,
    };

    let (index_start, index_stop) = if file.kmc_version == 0x200 {
        let signature = ckmer_api_get_signature(&search_kmer, file.signature_len) as usize;
        let bin_start_pos = (file.signature_map.get(signature).copied().unwrap_or(0) as usize)
            .saturating_mul(file.single_lut_size as usize);
        let start_idx = bin_start_pos.saturating_add(pattern_prefix_value as usize);
        if start_idx.saturating_add(1) >= file.prefix_file_buf.len() {
            return false;
        }
        (
            file.prefix_file_buf[start_idx] as i64,
            file.prefix_file_buf[start_idx + 1].wrapping_sub(1) as i64,
        )
    } else if file.kmc_version == 0 {
        (
            file.prefix_file_buf[pattern_prefix_value as usize] as i64,
            file.prefix_file_buf[pattern_prefix_value as usize + 1].wrapping_sub(1) as i64,
        )
    } else {
        (0, 0)
    };
    let mut count64 = 0u64;
    let res = ckmcfile_binary_search(file, index_start, index_stop, &search_kmer, &mut count64, 0);
    *count = narrow_count(count64);
    res
}

#[doc = "Original function: CKMCFile::CheckKmer (KMC/kmc_api/kmc_file.cpp:377)"]
pub fn ckmcfile_check_kmer_1fb8c5b3(file: &ckmcfile, kmer: &ckmer_api, count: &mut u64) -> bool {
    if kmer.kmer_length != file.kmer_length
        || file.kmer_length == 0
        || (kmer.byte_alignment > 3
            || (!kmer.kmer_data.is_empty() && kmer.byte_alignment != 0 && !valid_layout(kmer)))
    {
        return false;
    }
    if file.is_opened != KmcFileOpenMode::OpenedForRa || file.end_of_file {
        return false;
    }

    let symbols = kmer.symbols.to_ascii_uppercase();
    let build_from_symbols = kmer.kmer_data.is_empty();
    if build_from_symbols && symbols.len() != file.kmer_length as usize {
        return false;
    }
    let byte_alignment = if kmer.byte_alignment != 0 {
        kmer.byte_alignment
    } else if !file.kmer_length.is_multiple_of(4) {
        4 - file.kmer_length % 4
    } else {
        0
    };
    let aligned_kmer_length = file.kmer_length.wrapping_add(byte_alignment);
    let no_of_rows = if !aligned_kmer_length.is_multiple_of(32) {
        aligned_kmer_length / 32 + 1
    } else {
        aligned_kmer_length / 32
    };
    let mut packed = if build_from_symbols {
        let mut data = Vec::new();
        let mut row = 0u64;
        for (i, base) in symbols.bytes().enumerate() {
            let code = match base {
                b'A' => 0u64,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    return false;
                }
            };
            let pos = (i as u32).wrapping_add(byte_alignment);
            if pos != 0 && pos % 32 == 0 {
                data.push(row);
                row = 0;
            }
            let bit_pos = ((pos % 32) * 2) as u64;
            row |= code << (62 - bit_pos);
        }
        if no_of_rows != 0 {
            data.push(row);
            data.resize(no_of_rows as usize, 0);
        }
        data
    } else {
        kmer.kmer_data.clone()
    };
    if packed.is_empty() {
        packed.push(0);
    }

    let pattern_offset = 64u32
        .saturating_sub(file.lut_prefix_length.wrapping_mul(2))
        .saturating_sub(byte_alignment.wrapping_mul(2));
    let pattern_prefix_value = packed[0].checked_shr(pattern_offset).unwrap_or(0);
    if (pattern_prefix_value as usize).saturating_add(1) >= file.prefix_file_buf.len() {
        return false;
    }
    let search_kmer = ckmer_api {
        kmer_length: file.kmer_length,
        byte_alignment,
        no_of_rows,
        kmer_data: packed,
        symbols,
    };

    let (index_start, index_stop) = if file.kmc_version == 0x200 {
        let signature = ckmer_api_get_signature(&search_kmer, file.signature_len) as usize;
        let bin_start_pos = (file.signature_map.get(signature).copied().unwrap_or(0) as usize)
            .saturating_mul(file.single_lut_size as usize);
        let start_idx = bin_start_pos.saturating_add(pattern_prefix_value as usize);
        if start_idx.saturating_add(1) >= file.prefix_file_buf.len() {
            return false;
        }
        (
            file.prefix_file_buf[start_idx] as i64,
            file.prefix_file_buf[start_idx + 1].wrapping_sub(1) as i64,
        )
    } else if file.kmc_version == 0 {
        (
            file.prefix_file_buf[pattern_prefix_value as usize] as i64,
            file.prefix_file_buf[pattern_prefix_value as usize + 1].wrapping_sub(1) as i64,
        )
    } else {
        (0, 0)
    };
    ckmcfile_binary_search(file, index_start, index_stop, &search_kmer, count, 0)
}

#[doc = "Original function: CKMCFile::Eof (KMC/kmc_api/kmc_file.cpp:416)"]
/// An interrupted listing is not a successful end of file.
pub fn ckmcfile_eof(file: &ckmcfile) -> bool {
    file.end_of_file && file.sufix_number == file.total_kmers
}

#[doc = "Original function: CKMCFile::IsKMC2 (KMC/kmc_api/kmc_file.h:177)"]
pub fn ckmcfile_is_kmc2(file: &ckmcfile) -> bool {
    file.kmc_version == 0x200
}

#[doc = "Original function: CKMCFile::ReadNextKmer (KMC/kmc_api/kmc_file.cpp:427)"]
/// Saturates at u32::MAX. Use [ckmcfile_try_read_next_kmer] for the full count.
pub fn ckmcfile_read_next_kmer(file: &mut ckmcfile, kmer: &mut ckmer_api, count: &mut u32) -> bool {
    let mut wide = u64::from(*count);
    let found = ckmcfile_try_read_next_kmer(file, kmer, &mut wide).unwrap_or(false);
    *count = narrow_count(wide);
    found
}

#[doc = "Original function: CKMCFile::ReadNextKmer (KMC/kmc_api/kmc_file.cpp:507)"]
pub fn ckmcfile_read_next_kmer_88daf4e6(
    file: &mut ckmcfile,
    kmer: &mut ckmer_api,
    count: &mut u64,
) -> bool {
    ckmcfile_try_read_next_kmer(file, kmer, count).unwrap_or(false)
}

/// Reads a full-width counter. A short read is an error, even if it happens
/// while skipping records outside the selected count range.
pub fn ckmcfile_try_read_next_kmer(
    file: &mut ckmcfile,
    kmer: &mut ckmer_api,
    count: &mut u64,
) -> io::Result<bool> {
    ckmcfile_read_next_listing_record::<true>(file, kmer, count)
}

fn incomplete_listing() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "incomplete KMC database listing",
    )
}

pub(crate) fn ckmcfile_read_next_listing_record<const MATERIALIZE_SYMBOLS: bool>(
    file: &mut ckmcfile,
    kmer: &mut ckmer_api,
    count: &mut u64,
) -> io::Result<bool> {
    if file.is_opened != KmcFileOpenMode::OpenedForListing {
        Ok(false)
    } else {
        if file.counter_size > 8 {
            return Err(incomplete_listing());
        }
        if file.kmer_length != kmer.kmer_length || !valid_layout(kmer) {
            *kmer = ckmer_api_ckmer_api(file.kmer_length);
        }
        loop {
            if file.end_of_file {
                return if ckmcfile_eof(file) {
                    Ok(false)
                } else {
                    Err(incomplete_listing())
                };
            }
            let prefix = if let Some(buffer) = file.prefix_file_buffer_for_listing_mode.as_mut() {
                let prefix =
                    cprefix_file_buffer_for_listing_mode_get_prefix(buffer, file.sufix_number);
                if buffer.read_failed {
                    file.end_of_file = true;
                    return Err(incomplete_listing());
                }
                prefix
            } else {
                while file.prefix_listing_pos < file.prefix_file_buf.len()
                    && file.sufix_number == file.prefix_file_buf[file.prefix_listing_pos]
                {
                    file.prefix_listing_pos = file.prefix_listing_pos.wrapping_add(1);
                }
                if file.prefix_listing_pos != 0 {
                    (file.prefix_listing_pos as u64 - 1) & file.prefix_mask
                } else {
                    0
                }
            };

            let mut off = 64u32
                .wrapping_sub(file.lut_prefix_length.wrapping_mul(2))
                .wrapping_sub(kmer.byte_alignment.wrapping_mul(2));
            if let Some(first_word) = kmer.kmer_data.get_mut(0) {
                *first_word = prefix.wrapping_shl(off);
            }
            for word in kmer.kmer_data.iter_mut().skip(1) {
                *word = 0;
            }

            let mut row_index = 0usize;
            off = off.wrapping_sub(8);
            for _ in 0..file.sufix_size {
                if file.index_in_partial_buf as usize >= file.sufix_file_buf.len() {
                    ckmcfile_reload_sufix_file_buf(file);
                }
                if file.index_in_partial_buf as usize >= file.sufix_file_buf.len() {
                    *count = 0;
                    file.end_of_file = true;
                    return Err(incomplete_listing());
                }
                let byte = file.sufix_file_buf[file.index_in_partial_buf as usize];
                file.index_in_partial_buf = file.index_in_partial_buf.wrapping_add(1);
                if let Some(word) = kmer.kmer_data.get_mut(row_index) {
                    *word |= (byte as u64).wrapping_shl(off);
                } else {
                    *count = 0;
                    file.end_of_file = true;
                    return Err(incomplete_listing());
                }
                if off == 0 {
                    off = 56;
                    row_index = row_index.wrapping_add(1);
                } else {
                    off = off.wrapping_sub(8);
                }
            }

            let mut c = 1u64;
            if file.counter_size != 0 {
                c = 0;
                for b in 0..file.counter_size {
                    if file.index_in_partial_buf as usize >= file.sufix_file_buf.len() {
                        ckmcfile_reload_sufix_file_buf(file);
                    }
                    if file.index_in_partial_buf as usize >= file.sufix_file_buf.len() {
                        *count = 0;
                        file.end_of_file = true;
                        return Err(incomplete_listing());
                    }
                    let byte = file.sufix_file_buf[file.index_in_partial_buf as usize] as u64;
                    file.index_in_partial_buf = file.index_in_partial_buf.wrapping_add(1);
                    c |= byte.wrapping_shl(8u32.wrapping_mul(b));
                }
            }
            file.sufix_number = file.sufix_number.wrapping_add(1);
            if file.sufix_number == file.total_kmers {
                file.end_of_file = true;
            }

            if MATERIALIZE_SYMBOLS {
                kmer.symbols = ckmer_api_to_string(kmer);
            }

            *count = c;
            if file.counter_size == 0 || (c >= file.min_count as u64 && c <= file.max_count) {
                return Ok(true);
            }
        }
    }
}

#[doc = "Original function: CKMCFile::Reload_sufix_file_buf (KMC/kmc_api/kmc_file.cpp:583)"]
pub fn ckmcfile_reload_sufix_file_buf(file: &mut ckmcfile) -> bool {
    let already_read = file
        .suffix_file_total_to_read
        .saturating_sub(file.suf_file_left_to_read);
    let to_read = file.suf_file_left_to_read.min(1 << 25) as usize;
    file.sufix_file_buf.clear();
    file.index_in_partial_buf = 0;

    if to_read != 0 {
        if let Some(file_suf) = &file.file_suf {
            let Ok(mut file_suf) = file_suf.lock() else {
                return false;
            };
            file.sufix_file_buf.resize(to_read, 0);
            if file_suf
                .seek(SeekFrom::Start(4u64.saturating_add(already_read)))
                .is_err()
                || file_suf.read_exact(&mut file.sufix_file_buf).is_err()
            {
                file.sufix_file_buf.clear();
                return false;
            }
        } else {
            let start = already_read as usize;
            let end = start.saturating_add(to_read).min(file.suffix_data.len());
            file.sufix_file_buf
                .extend_from_slice(file.suffix_data.get(start..end).unwrap_or(&[]));
        }
    }

    file.suf_file_left_to_read -= file.sufix_file_buf.len() as u64;
    true
}

#[doc = "Original function: CKMCFile::Close (KMC/kmc_api/kmc_file.cpp:600)"]
pub fn ckmcfile_close(file: &mut ckmcfile) -> bool {
    if file.is_opened != KmcFileOpenMode::Closed {
        file.is_opened = KmcFileOpenMode::Closed;
        file.end_of_file = false;
        file.pre_path.clear();
        file.suf_path.clear();
        file.file_pre = None;
        file.file_suf = None;
        file.pre_data.clear();
        file.suffix_data.clear();
        file.sufix_file_buf.clear();
        file.prefix_file_buf.clear();
        file.prefix_file_buffer_for_listing_mode = None;
        file.signature_map.clear();
        file.suf_file_left_to_read = 0;
        file.suffix_file_total_to_read = 0;
        file.index_in_partial_buf = 0;
        file.sufix_number = 0;
        file.prefix_listing_pos = 1;
        true
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::RestartListing (KMC/kmc_api/kmc_file.cpp:633)"]
pub fn ckmcfile_restart_listing(file: &mut ckmcfile) -> bool {
    if file.is_opened == KmcFileOpenMode::OpenedForListing {
        file.suf_file_left_to_read = file.suffix_file_total_to_read;
        file.sufix_number = 0;
        if !ckmcfile_reload_sufix_file_buf(file) {
            file.end_of_file = true;
            return false;
        }
        file.index_in_partial_buf = 0;
        file.prefix_listing_pos = 1;
        if let Some(buffer) = file.prefix_file_buffer_for_listing_mode.as_mut() {
            buffer.buff.clear();
            buffer.buff_pos_in_file = 0;
            buffer.buff_size = 0;
            buffer.pos_in_buf = 0;
            buffer.left_to_read = buffer.whole_lut_size;
            buffer.read_failed = false;
        }
        file.end_of_file = file.total_kmers == 0;
        true
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::SetMinCount (KMC/kmc_api/kmc_file.cpp:664)"]
pub fn ckmcfile_set_min_count(file: &mut ckmcfile, x: u32) -> bool {
    if file.original_min_count <= x && x as u64 <= file.max_count {
        file.min_count = x;
        true
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::GetMinCount (KMC/kmc_api/kmc_file.cpp:679)"]
pub fn ckmcfile_get_min_count(file: &ckmcfile) -> u32 {
    file.min_count
}

#[doc = "Original function: CKMCFile::SetMaxCount (KMC/kmc_api/kmc_file.cpp:689)"]
pub fn ckmcfile_set_max_count(file: &mut ckmcfile, x: u32) -> bool {
    if file.original_max_count >= x as u64 && x >= file.min_count {
        file.max_count = x as u64;
        true
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::GetMaxCount (KMC/kmc_api/kmc_file.cpp:705)"]
pub fn ckmcfile_get_max_count(file: &ckmcfile) -> u64 {
    file.max_count
}

#[doc = "Original function: CKMCFile::GetBothStrands (KMC/kmc_api/kmc_file.cpp:714)"]
pub fn ckmcfile_get_both_strands(file: &ckmcfile) -> bool {
    file.both_strands
}

#[doc = "Original function: CKMCFile::ResetMinMaxCounts (KMC/kmc_api/kmc_file.cpp:724)"]
pub fn ckmcfile_reset_min_max_counts(file: &mut ckmcfile) {
    file.min_count = file.original_min_count;
    file.max_count = file.original_max_count;
}

#[doc = "Original function: CKMCFile::KmerLength (KMC/kmc_api/kmc_file.cpp:734)"]
pub fn ckmcfile_kmer_length(file: &ckmcfile) -> u32 {
    file.kmer_length
}

#[doc = "Original function: CKMCFile::IsKmer (KMC/kmc_api/kmc_file.cpp:744)"]
pub fn ckmcfile_is_kmer(file: &ckmcfile, kmer: &ckmer_api) -> bool {
    let mut count = 0;
    ckmcfile_check_kmer(file, kmer, &mut count)
}

#[doc = "Original function: CKMCFile::KmerCount (KMC/kmc_api/kmc_file.cpp:757)"]
/// Returns zero on failure. Use [ckmcfile_try_kmer_count] to detect I/O errors.
pub fn ckmcfile_kmer_count(file: &mut ckmcfile) -> u64 {
    ckmcfile_try_kmer_count(file).unwrap_or(0)
}

/// Counts matching records and checks that a filtered listing can be rewound.
pub fn ckmcfile_try_kmer_count(file: &mut ckmcfile) -> io::Result<u64> {
    if file.is_opened == KmcFileOpenMode::Closed {
        Ok(0)
    } else if file.min_count == file.original_min_count && file.max_count == file.original_max_count
    {
        Ok(file.total_kmers)
    } else if file.is_opened == KmcFileOpenMode::OpenedForRa {
        let mut aux_kmer_count = 0u64;
        let rec_size = file.sufix_rec_size as usize;
        let suffix_size = file.sufix_size as usize;
        let counter_size = file.counter_size as usize;
        for i in 0..file.total_kmers as usize {
            let rec_start = i.saturating_mul(rec_size);
            let counter_start = rec_start.saturating_add(suffix_size);
            if counter_start > file.sufix_file_buf.len() {
                return Err(incomplete_listing());
            }
            let Some(bytes) = file.sufix_file_buf[counter_start..].get(..counter_size) else {
                return Err(incomplete_listing());
            };
            if bytes.len() > 8 {
                return Err(incomplete_listing());
            }
            let mut raw = [0; 8];
            raw[..counter_size].copy_from_slice(bytes);
            let count = u64::from_le_bytes(raw);
            if counter_size == 0 || (count >= u64::from(file.min_count) && count <= file.max_count)
            {
                aux_kmer_count = aux_kmer_count.wrapping_add(1);
            }
        }
        Ok(aux_kmer_count)
    } else {
        if !ckmcfile_restart_listing(file) {
            return Err(incomplete_listing());
        }
        let mut kmer = ckmer_api_ckmer_api(file.kmer_length);
        let mut count = 0;
        let mut total = 0;
        while ckmcfile_read_next_listing_record::<false>(file, &mut kmer, &mut count)? {
            total += 1;
        }
        if !ckmcfile_restart_listing(file) {
            return Err(incomplete_listing());
        }
        Ok(total)
    }
}

pub type KmcInfoFields = (u32, u32, u32, u32, u32, u32, u64, u64);

#[doc = "Original function: CKMCFile::Info (KMC/kmc_api/kmc_file.cpp:824)"]
pub fn ckmcfile_info_c766f25d(file: &ckmcfile) -> Option<KmcInfoFields> {
    if file.is_opened == KmcFileOpenMode::Closed {
        None
    } else {
        Some((
            file.kmer_length,
            file.mode,
            file.counter_size,
            file.lut_prefix_length,
            if file.kmc_version == 0x200 {
                file.signature_len
            } else {
                0
            },
            file.min_count,
            file.max_count,
            file.total_kmers,
        ))
    }
}

#[doc = "Original function: CKMCFile::Info (KMC/kmc_api/kmc_file.cpp:845)"]
pub fn ckmcfile_info_6c4f9571(file: &ckmcfile, info: &mut ckmcfile_info) -> bool {
    if let Some((
        kmer_length,
        mode,
        counter_size,
        lut_prefix_length,
        signature_len,
        min_count,
        max_count,
        total_kmers,
    )) = ckmcfile_info_c766f25d(file)
    {
        info.kmer_length = kmer_length;
        info.mode = mode;
        info.counter_size = counter_size;
        info.lut_prefix_length = lut_prefix_length;
        info.signature_len = signature_len;
        info.min_count = min_count;
        info.max_count = max_count;
        info.total_kmers = total_kmers;
        info.both_strands = file.both_strands;
        true
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::GetCountersForRead (KMC/kmc_api/kmc_file.cpp:873)"]
/// Counts above u32::MAX saturate at u32::MAX.
pub fn ckmcfile_get_counters_for_read(
    file: &ckmcfile,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    if file.is_opened != KmcFileOpenMode::OpenedForRa {
        false
    } else if read.len() < file.kmer_length as usize {
        counters.clear();
        false
    } else if file.kmc_version == 0x200 {
        if file.both_strands {
            ckmcfile_get_counters_for_read_kmc2_both_strands(file, read, counters)
        } else {
            ckmcfile_get_counters_for_read_kmc2(file, read, counters)
        }
    } else if file.kmc_version == 0 {
        if file.both_strands {
            ckmcfile_get_counters_for_read_kmc1_both_strands(file, read, counters)
        } else {
            ckmcfile_get_counters_for_read_kmc1(file, read, counters)
        }
    } else {
        false
    }
}

#[doc = "Original function: CKMCFile::count_for_kmer_kmc1 (KMC/kmc_api/kmc_file.cpp:905)"]
pub fn ckmcfile_count_for_kmer_kmc1(file: &ckmcfile, kmer: &ckmer_api) -> u32 {
    if kmer.kmer_length != file.kmer_length
        || file.kmer_length == 0
        || (kmer.byte_alignment > 3
            || (!kmer.kmer_data.is_empty() && kmer.byte_alignment != 0 && !valid_layout(kmer)))
    {
        return 0;
    }
    let byte_alignment = if kmer.byte_alignment != 0 {
        kmer.byte_alignment
    } else if !file.kmer_length.is_multiple_of(4) {
        4 - file.kmer_length % 4
    } else {
        0
    };
    let mut query = kmer.clone();
    if query.kmer_data.is_empty() {
        let symbols = query.symbols.to_ascii_uppercase();
        let aligned_kmer_length = file.kmer_length.wrapping_add(byte_alignment);
        let no_of_rows = if !aligned_kmer_length.is_multiple_of(32) {
            aligned_kmer_length / 32 + 1
        } else {
            aligned_kmer_length / 32
        };
        let mut data = Vec::new();
        let mut row = 0u64;
        for (i, base) in symbols.bytes().enumerate() {
            let code = match base {
                b'A' => 0u64,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return 0,
            };
            let pos = (i as u32).wrapping_add(byte_alignment);
            if pos != 0 && pos % 32 == 0 {
                data.push(row);
                row = 0;
            }
            let bit_pos = ((pos % 32) * 2) as u64;
            row |= code << (62 - bit_pos);
        }
        if no_of_rows != 0 {
            data.push(row);
            data.resize(no_of_rows as usize, 0);
        }
        query.kmer_data = data;
        query.symbols = symbols;
        query.byte_alignment = byte_alignment;
        query.no_of_rows = no_of_rows;
        query.kmer_length = file.kmer_length;
    }
    let Some(first_word) = query.kmer_data.first().copied() else {
        return 0;
    };
    let pattern_offset = 64u32
        .saturating_sub(file.lut_prefix_length.wrapping_mul(2))
        .saturating_sub(query.byte_alignment.wrapping_mul(2));
    let pattern_prefix_value = first_word.checked_shr(pattern_offset).unwrap_or(0);
    if (pattern_prefix_value as usize).saturating_add(1) >= file.prefix_file_buf.len() {
        return 0;
    }
    let index_start = file.prefix_file_buf[pattern_prefix_value as usize] as i64;
    let index_stop = file.prefix_file_buf[pattern_prefix_value as usize + 1].wrapping_sub(1) as i64;
    let mut counter = 0u64;
    if ckmcfile_binary_search(
        file,
        index_start,
        index_stop,
        &query,
        &mut counter,
        pattern_offset,
    ) {
        narrow_count(counter)
    } else {
        0
    }
}

#[doc = "Original function: CKMCFile::count_for_kmer_kmc2 (KMC/kmc_api/kmc_file.cpp:930)"]
pub fn ckmcfile_count_for_kmer_kmc2(file: &ckmcfile, kmer: &ckmer_api, bin_start_pos: u32) -> u32 {
    if kmer.kmer_length != file.kmer_length
        || file.kmer_length == 0
        || (kmer.byte_alignment > 3
            || (!kmer.kmer_data.is_empty() && kmer.byte_alignment != 0 && !valid_layout(kmer)))
    {
        return 0;
    }
    let byte_alignment = if kmer.byte_alignment != 0 {
        kmer.byte_alignment
    } else if !file.kmer_length.is_multiple_of(4) {
        4 - file.kmer_length % 4
    } else {
        0
    };
    let mut query = kmer.clone();
    if query.kmer_data.is_empty() {
        let symbols = query.symbols.to_ascii_uppercase();
        let aligned_kmer_length = file.kmer_length.wrapping_add(byte_alignment);
        let no_of_rows = if !aligned_kmer_length.is_multiple_of(32) {
            aligned_kmer_length / 32 + 1
        } else {
            aligned_kmer_length / 32
        };
        let mut data = Vec::new();
        let mut row = 0u64;
        for (i, base) in symbols.bytes().enumerate() {
            let code = match base {
                b'A' => 0u64,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return 0,
            };
            let pos = (i as u32).wrapping_add(byte_alignment);
            if pos != 0 && pos % 32 == 0 {
                data.push(row);
                row = 0;
            }
            let bit_pos = ((pos % 32) * 2) as u64;
            row |= code << (62 - bit_pos);
        }
        if no_of_rows != 0 {
            data.push(row);
            data.resize(no_of_rows as usize, 0);
        }
        query.kmer_data = data;
        query.symbols = symbols;
        query.byte_alignment = byte_alignment;
        query.no_of_rows = no_of_rows;
        query.kmer_length = file.kmer_length;
    }
    let Some(first_word) = query.kmer_data.first().copied() else {
        return 0;
    };
    let pattern_offset = 64u32
        .saturating_sub(file.lut_prefix_length.wrapping_mul(2))
        .saturating_sub(query.byte_alignment.wrapping_mul(2));
    let pattern_prefix_value = first_word.checked_shr(pattern_offset).unwrap_or(0);
    let start_idx = (bin_start_pos as usize).saturating_add(pattern_prefix_value as usize);
    if start_idx.saturating_add(1) >= file.prefix_file_buf.len() {
        return 0;
    }
    let index_start = file.prefix_file_buf[start_idx] as i64;
    let index_stop = file.prefix_file_buf[start_idx + 1].wrapping_sub(1) as i64;
    let mut counter = 0u64;
    if ckmcfile_binary_search(
        file,
        index_start,
        index_stop,
        &query,
        &mut counter,
        pattern_offset,
    ) {
        narrow_count(counter)
    } else {
        0
    }
}

#[doc = "Original function: CKMCFile::GetCountersForRead_kmc1_both_strands (KMC/kmc_api/kmc_file.cpp:954)"]
pub fn ckmcfile_get_counters_for_read_kmc1_both_strands(
    file: &ckmcfile,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    let k = file.kmer_length as usize;
    if k == 0 || read.len() < k {
        counters.clear();
        return false;
    }
    counters.resize(read.len() - k + 1, 0);
    let bytes = read.as_bytes();
    let num_code = |c: u8| -> Option<u8> {
        match c {
            b'A' | b'a' => Some(0),
            b'C' | b'c' => Some(1),
            b'G' | b'g' => Some(2),
            b'T' | b't' => Some(3),
            _ => None,
        }
    };
    let mut i = 0usize;
    let mut pos = 0u32;
    let mut rev_pos = file.kmer_length.wrapping_sub(1);
    let mut counters_pos = 0usize;
    let mut kmer = ckmer_api_ckmer_api(file.kmer_length);
    let mut kmer_rev = ckmer_api_ckmer_api(file.kmer_length);

    while i + k - 1 < bytes.len() {
        let mut contains_n = false;
        while i < bytes.len() && pos < file.kmer_length {
            let Some(code) = num_code(bytes[i]) else {
                pos = 0;
                rev_pos = file.kmer_length.wrapping_sub(1);
                ckmer_api_clear(&mut kmer);
                ckmer_api_clear(&mut kmer_rev);
                i += 1;
                let wrong_kmers = (i - counters_pos).min(counters.len() - counters_pos);
                for c in &mut counters[counters_pos..counters_pos + wrong_kmers] {
                    *c = 0;
                }
                counters_pos += wrong_kmers;
                contains_n = true;
                break;
            };
            ckmer_api_insert2bits(&mut kmer_rev, rev_pos, 3u8.wrapping_sub(code));
            rev_pos = rev_pos.wrapping_sub(1);
            ckmer_api_insert2bits(&mut kmer, pos, code);
            pos = pos.wrapping_add(1);
            i += 1;
        }
        if contains_n {
            continue;
        }
        if pos == file.kmer_length {
            if counters_pos < counters.len() {
                counters[counters_pos] = if ckmer_api_operator_less(&kmer, &kmer_rev) {
                    ckmcfile_count_for_kmer_kmc1(file, &kmer)
                } else {
                    ckmcfile_count_for_kmer_kmc1(file, &kmer_rev)
                };
                counters_pos += 1;
            }
        } else {
            break;
        }

        while i < bytes.len() {
            let Some(code) = num_code(bytes[i]) else {
                pos = 0;
                break;
            };
            ckmer_api_shr_insert2bits(&mut kmer_rev, 3u8.wrapping_sub(code));
            ckmer_api_shl_insert2bits(&mut kmer, code);
            i += 1;
            if counters_pos < counters.len() {
                counters[counters_pos] = if ckmer_api_operator_less(&kmer, &kmer_rev) {
                    ckmcfile_count_for_kmer_kmc1(file, &kmer)
                } else {
                    ckmcfile_count_for_kmer_kmc1(file, &kmer_rev)
                };
                counters_pos += 1;
            }
        }
    }
    if counters_pos < counters.len() {
        for c in &mut counters[counters_pos..] {
            *c = 0;
        }
    }
    true
}

#[doc = "Original function: CKMCFile::GetCountersForRead_kmc1 (KMC/kmc_api/kmc_file.cpp:1032)"]
pub fn ckmcfile_get_counters_for_read_kmc1(
    file: &ckmcfile,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    let k = file.kmer_length as usize;
    if k == 0 || read.len() < k {
        counters.clear();
        return false;
    }
    counters.resize(read.len() - k + 1, 0);
    let bytes = read.as_bytes();
    let num_code = |c: u8| -> Option<u8> {
        match c {
            b'A' | b'a' => Some(0),
            b'C' | b'c' => Some(1),
            b'G' | b'g' => Some(2),
            b'T' | b't' => Some(3),
            _ => None,
        }
    };
    let mut i = 0usize;
    let mut pos = 0u32;
    let mut counters_pos = 0usize;
    let mut kmer = ckmer_api_ckmer_api(file.kmer_length);

    while i + k - 1 < bytes.len() {
        let mut contains_n = false;
        while i < bytes.len() && pos < file.kmer_length {
            let Some(code) = num_code(bytes[i]) else {
                pos = 0;
                ckmer_api_clear(&mut kmer);
                i += 1;
                let wrong_kmers = (i - counters_pos).min(counters.len() - counters_pos);
                for c in &mut counters[counters_pos..counters_pos + wrong_kmers] {
                    *c = 0;
                }
                counters_pos += wrong_kmers;
                contains_n = true;
                break;
            };
            ckmer_api_insert2bits(&mut kmer, pos, code);
            pos = pos.wrapping_add(1);
            i += 1;
        }
        if contains_n {
            continue;
        }
        if pos == file.kmer_length {
            if counters_pos < counters.len() {
                counters[counters_pos] = ckmcfile_count_for_kmer_kmc1(file, &kmer);
                counters_pos += 1;
            }
        } else {
            break;
        }

        while i < bytes.len() {
            let Some(code) = num_code(bytes[i]) else {
                pos = 0;
                break;
            };
            ckmer_api_shl_insert2bits(&mut kmer, code);
            i += 1;
            if counters_pos < counters.len() {
                counters[counters_pos] = ckmcfile_count_for_kmer_kmc1(file, &kmer);
                counters_pos += 1;
            }
        }
    }
    if counters_pos < counters.len() {
        for c in &mut counters[counters_pos..] {
            *c = 0;
        }
    }
    true
}

#[doc = "Original function: CKMCFile::GetSuperKmers (KMC/kmc_api/kmc_file.cpp:1096)"]
pub fn ckmcfile_get_super_kmers(
    file: &ckmcfile,
    transformed_read: &[u8],
    super_kmers: &mut Vec<(u32, u32, u32)>,
) {
    let read: Vec<u8> = transformed_read
        .iter()
        .map(|c| match *c {
            0..=3 => *c,
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 0xff,
        })
        .collect();
    let kmer_length = file.kmer_length as usize;
    let signature_len = file.signature_len as usize;
    if read.len() < kmer_length
        || signature_len == 0
        || signature_len > kmer_length
        || signature_len > 15
    {
        return;
    }
    let mut i = 0usize;
    let mut len = 0usize;
    let mut signature_start_pos: usize;
    let mut current_signature = cmmer_cmmer(file.signature_len);
    let mut end_mmer = cmmer_cmmer(file.signature_len);

    while i + kmer_length - 1 < read.len() {
        let mut contains_n = false;
        for _ in 0..signature_len {
            if read[i] > 3 {
                contains_n = true;
                break;
            }
            i += 1;
        }
        if contains_n {
            i += 1;
            continue;
        }
        len = signature_len;
        signature_start_pos = i - signature_len;
        cmmer_insert_7a8d5ad9(&mut current_signature, &read[signature_start_pos..]);
        cmmer_set(&mut end_mmer, &current_signature);

        while i < read.len() {
            if read[i] > 3 {
                if len >= kmer_length {
                    let mapped = file
                        .signature_map
                        .get(cmmer_get(&current_signature) as usize)
                        .copied()
                        .unwrap_or(0);
                    super_kmers.push(((i - len) as u32, len as u32, mapped));
                }
                len = 0;
                i += 1;
                break;
            }
            cmmer_insert(&mut end_mmer, read[i]);
            if cmmer_operator_less(&end_mmer, &current_signature) {
                if len >= kmer_length {
                    let mapped = file
                        .signature_map
                        .get(cmmer_get(&current_signature) as usize)
                        .copied()
                        .unwrap_or(0);
                    super_kmers.push(((i - len) as u32, len as u32, mapped));
                    len = kmer_length - 1;
                }
                cmmer_set(&mut current_signature, &end_mmer);
                signature_start_pos = i - signature_len + 1;
            } else if cmmer_operator_equal(&end_mmer, &current_signature) {
                cmmer_set(&mut current_signature, &end_mmer);
                signature_start_pos = i - signature_len + 1;
            } else if signature_start_pos + kmer_length - 1 < i {
                let mapped = file
                    .signature_map
                    .get(cmmer_get(&current_signature) as usize)
                    .copied()
                    .unwrap_or(0);
                super_kmers.push(((i - len) as u32, len as u32, mapped));
                len = kmer_length - 1;
                signature_start_pos += 1;
                cmmer_insert_7a8d5ad9(&mut end_mmer, &read[signature_start_pos..]);
                cmmer_set(&mut current_signature, &end_mmer);
                for (j, &symbol) in read
                    .iter()
                    .enumerate()
                    .take(i + 1)
                    .skip(signature_start_pos + signature_len)
                {
                    cmmer_insert(&mut end_mmer, symbol);
                    if cmmer_operator_less_equal(&end_mmer, &current_signature) {
                        cmmer_set(&mut current_signature, &end_mmer);
                        signature_start_pos = j - signature_len + 1;
                    }
                }
            }
            len += 1;
            i += 1;
        }
    }
    if len >= kmer_length {
        let mapped = file
            .signature_map
            .get(cmmer_get(&current_signature) as usize)
            .copied()
            .unwrap_or(0);
        super_kmers.push(((i - len) as u32, len as u32, mapped));
    }
}

#[doc = "Original function: CKMCFile::GetCountersForRead_kmc2_both_strands (KMC/kmc_api/kmc_file.cpp:1185)"]
pub fn ckmcfile_get_counters_for_read_kmc2_both_strands(
    file: &ckmcfile,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    let k = file.kmer_length as usize;
    if k == 0 || read.len() < k {
        counters.clear();
        return false;
    }
    counters.resize(read.len() - k + 1, 0);
    let transformed_read: Vec<u8> = read
        .bytes()
        .map(|c| match c {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 0xff,
        })
        .collect();
    let mut super_kmers = Vec::new();
    ckmcfile_get_super_kmers(file, &transformed_read, &mut super_kmers);
    let mut counters_pos = 0usize;
    if super_kmers.is_empty() {
        counters.fill(0);
        return true;
    }

    let mut kmer = ckmer_api_ckmer_api(file.kmer_length);
    let mut rev_kmer = ckmer_api_ckmer_api(file.kmer_length);
    let mut last_end = 0usize;

    if super_kmers[0].0 > 0 {
        let wrong = super_kmers[0].0 as usize;
        let end = wrong.min(counters.len());
        counters[..end].fill(0);
        last_end = wrong;
        counters_pos = wrong;
    }
    for (start, len, signature_bin) in super_kmers {
        let start = start as usize;
        let len = len as usize;
        if last_end < start {
            let gap = start - last_end;
            let wrong = k + gap - 1;
            let end = (counters_pos + wrong).min(counters.len());
            if counters_pos < end {
                counters[counters_pos..end].fill(0);
            }
            counters_pos += wrong;
        }
        last_end = start + len;

        ckmer_api_from_binary(&mut kmer, &transformed_read[start..]);
        ckmer_api_from_binary_rev(&mut rev_kmer, &transformed_read[start..]);

        let bin_start_pos = signature_bin.wrapping_mul(file.single_lut_size);
        if counters_pos < counters.len() {
            counters[counters_pos] = if ckmer_api_operator_less(&kmer, &rev_kmer) {
                ckmcfile_count_for_kmer_kmc2(file, &kmer, bin_start_pos)
            } else {
                ckmcfile_count_for_kmer_kmc2(file, &rev_kmer, bin_start_pos)
            };
            counters_pos += 1;
        }
        for &symbol in &transformed_read[start + k..start + len] {
            ckmer_api_shl_insert2bits(&mut kmer, symbol);
            ckmer_api_shr_insert2bits(&mut rev_kmer, 3u8.wrapping_sub(symbol));
            if counters_pos < counters.len() {
                counters[counters_pos] = if ckmer_api_operator_less(&kmer, &rev_kmer) {
                    ckmcfile_count_for_kmer_kmc2(file, &kmer, bin_start_pos)
                } else {
                    ckmcfile_count_for_kmer_kmc2(file, &rev_kmer, bin_start_pos)
                };
                counters_pos += 1;
            }
        }
    }
    if counters_pos < counters.len() {
        counters[counters_pos..].fill(0);
    }
    true
}

#[doc = "Original function: CKMCFile::GetCountersForRead_kmc2 (KMC/kmc_api/kmc_file.cpp:1257)"]
pub fn ckmcfile_get_counters_for_read_kmc2(
    file: &ckmcfile,
    read: &str,
    counters: &mut Vec<u32>,
) -> bool {
    let k = file.kmer_length as usize;
    if k == 0 || read.len() < k {
        counters.clear();
        return false;
    }
    counters.resize(read.len() - k + 1, 0);
    let transformed_read: Vec<u8> = read
        .bytes()
        .map(|c| match c {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 0xff,
        })
        .collect();
    let mut super_kmers = Vec::new();
    ckmcfile_get_super_kmers(file, &transformed_read, &mut super_kmers);
    let mut counters_pos = 0usize;
    if super_kmers.is_empty() {
        counters.fill(0);
        return true;
    }

    let mut kmer = ckmer_api_ckmer_api(file.kmer_length);
    let mut last_end = 0usize;

    if super_kmers[0].0 > 0 {
        let wrong = super_kmers[0].0 as usize;
        let end = wrong.min(counters.len());
        counters[..end].fill(0);
        last_end = wrong;
        counters_pos = wrong;
    }
    for (start, len, signature_bin) in super_kmers {
        let start = start as usize;
        let len = len as usize;
        if last_end < start {
            let gap = start - last_end;
            let wrong = k + gap - 1;
            let end = (counters_pos + wrong).min(counters.len());
            if counters_pos < end {
                counters[counters_pos..end].fill(0);
            }
            counters_pos += wrong;
        }
        last_end = start + len;

        ckmer_api_from_binary(&mut kmer, &transformed_read[start..]);
        let bin_start_pos = signature_bin.wrapping_mul(file.single_lut_size);
        if counters_pos < counters.len() {
            counters[counters_pos] = ckmcfile_count_for_kmer_kmc2(file, &kmer, bin_start_pos);
            counters_pos += 1;
        }
        for &symbol in &transformed_read[start + k..start + len] {
            ckmer_api_shl_insert2bits(&mut kmer, symbol);
            if counters_pos < counters.len() {
                counters[counters_pos] = ckmcfile_count_for_kmer_kmc2(file, &kmer, bin_start_pos);
                counters_pos += 1;
            }
        }
    }
    if counters_pos < counters.len() {
        counters[counters_pos..].fill(0);
    }
    true
}

#[doc = "Original function: CKMCFile::BinarySearch (KMC/kmc_api/kmc_file.cpp:1321)"]
pub fn ckmcfile_binary_search(
    file: &ckmcfile,
    mut index_start: i64,
    mut index_stop: i64,
    kmer: &ckmer_api,
    counter: &mut u64,
    _pattern_offset: u32,
) -> bool {
    if index_start < 0
        || file.total_kmers == 0
        || file.counter_size > 8
        || file.sufix_size.checked_add(file.counter_size) != Some(file.sufix_rec_size)
    {
        return false;
    }
    index_stop = index_stop.min(i64::try_from(file.total_kmers - 1).unwrap_or(i64::MAX));
    while index_start <= index_stop {
        let mid_index = index_start + (index_stop - index_start) / 2;
        let Some(rec) = usize::try_from(mid_index)
            .ok()
            .and_then(|i| i.checked_mul(file.sufix_rec_size as usize))
            .and_then(|start| file.sufix_file_buf.get(start..))
            .and_then(|data| data.get(..file.sufix_rec_size as usize))
        else {
            return false;
        };
        let mut pattern_offset = file
            .lut_prefix_length
            .wrapping_add(kmer.byte_alignment)
            .wrapping_mul(2);
        let mut row_index = 0usize;
        let mut pattern = 0u64;
        let mut sufix = 0u64;
        for &byte in &rec[..file.sufix_size as usize] {
            pattern = kmer.kmer_data.get(row_index).copied().unwrap_or(0);
            pattern = pattern.wrapping_shl(pattern_offset) & 0xff00_0000_0000_0000;
            sufix = u64::from(byte) << 56;
            if pattern != sufix {
                break;
            }
            pattern_offset = pattern_offset.wrapping_add(8);
            if pattern_offset == 64 {
                pattern_offset = 0;
                row_index += 1;
            }
        }
        if pattern == sufix {
            if file.counter_size == 0 {
                *counter = 1;
            } else {
                let mut value = 0u64;
                for b in 0..file.counter_size as usize {
                    value |=
                        u64::from(rec[file.sufix_size as usize + b]).wrapping_shl((8 * b) as u32);
                }
                *counter = value;
            }
            return file.counter_size == 0
                || (*counter >= file.min_count as u64 && *counter <= file.max_count);
        }
        if sufix < pattern {
            index_start = mid_index + 1;
        } else {
            index_stop = mid_index - 1;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_fixture_dir(name: &str) -> std::path::PathBuf {
        let parent = std::env::temp_dir();
        for id in 0u64.. {
            let dir = parent.join(format!("{name}_{}_{id}", std::process::id()));
            match std::fs::create_dir(&dir) {
                Ok(()) => return dir,
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(error) => panic!("{}: {error}", dir.display()),
            }
        }
        unreachable!("fixture directory IDs exhausted")
    }

    #[test]
    fn short_buffers_and_mismatched_queries_are_handled() {
        let mut mmer = cmmer_cmmer(5);
        cmmer_insert_7a8d5ad9(&mut mmer, &[0, 1]);
        assert_eq!(mmer.str_, 0);
        let mut query = ckmer_api_ckmer_api(4);
        assert!(ckmer_api_from_string(&mut query, "TTTT"));
        assert!(!ckmer_api_from_string_impl(&mut query, b"A", 4));
        let mut short = [0; 2];
        ckmer_api_to_string_2d1564fd(&query, &mut short);
        assert_eq!(&short, b"TT");
        let ra = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmer_length: 4,
            prefix_file_buf: vec![0, 2],
            total_kmers: 1,
            sufix_size: 1,
            counter_size: 1,
            sufix_rec_size: 2,
            sufix_file_buf: vec![255, 7],
            max_count: 255,
            ..Default::default()
        };
        let mut count = 0;
        assert!(ckmcfile_check_kmer(&ra, &query, &mut count));
        assert_eq!(count, 7);
        assert!(ckmer_api_from_string(&mut query, "TTTTA"));
        assert!(!ckmcfile_check_kmer(&ra, &query, &mut count));
        let mut counters = vec![7];
        assert!(!ckmcfile_get_counters_for_read_kmc1(
            &ra,
            "A",
            &mut counters
        ));
        assert!(counters.is_empty());
    }
    #[test]
    fn short_listing_does_not_report_partial_counts_or_eof() {
        let mut file = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForListing,
            kmer_length: 4,
            total_kmers: 2,
            sufix_size: 1,
            counter_size: 1,
            sufix_rec_size: 2,
            suffix_data: vec![0, 7, 255],
            suffix_file_total_to_read: 4,
            min_count: 2,
            max_count: 255,
            ..Default::default()
        };
        assert_eq!(
            ckmcfile_try_kmer_count(&mut file).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        assert_eq!(ckmcfile_kmer_count(&mut file), 0);
        assert!(ckmcfile_restart_listing(&mut file));
        let mut kmer = ckmer_api_ckmer_api(4);
        let mut count = 0;
        assert!(ckmcfile_try_read_next_kmer(&mut file, &mut kmer, &mut count).unwrap());
        assert_eq!(count, 7);
        assert!(ckmcfile_try_read_next_kmer(&mut file, &mut kmer, &mut count).is_err());
        assert!(!ckmcfile_eof(&file));
        assert!(ckmcfile_try_read_next_kmer(&mut file, &mut kmer, &mut count).is_err());
        file.suffix_data.push(8);
        assert_eq!(ckmcfile_try_kmer_count(&mut file).unwrap(), 2);
        file.min_count = 9;
        assert!(!ckmcfile_try_read_next_kmer(&mut file, &mut kmer, &mut count).unwrap());
        assert!(ckmcfile_eof(&file));
    }

    #[test]
    fn filtered_listing_counts_only_returned_records() {
        let mut listing = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForListing,
            kmer_length: 4,
            total_kmers: 2,
            sufix_size: 1,
            counter_size: 1,
            sufix_rec_size: 2,
            suffix_data: vec![0, 1, 255, 7],
            suffix_file_total_to_read: 4,
            min_count: 2,
            max_count: 255,
            ..Default::default()
        };
        assert_eq!(ckmcfile_kmer_count(&mut listing), 1);
        let mut query = ckmer_api_ckmer_api(0);
        let mut count = 0;
        assert!(ckmcfile_read_next_kmer(
            &mut listing,
            &mut query,
            &mut count
        ));
        assert_eq!(query.symbols, "TTTT");
        assert_eq!(count, 7);
    }

    #[test]
    fn kmc_file_accessors_and_min_max_lifecycle_match_cpp_shell() {
        let mut file = ckmcfile_ckmcfile();
        assert_eq!(file.is_opened, KmcFileOpenMode::Closed);
        assert!(!ckmcfile_close(&mut file));
        assert_eq!(ckmcfile_kmer_count(&mut file), 0);

        file.is_opened = KmcFileOpenMode::OpenedForListing;
        file.kmer_length = 31;
        file.mode = 0;
        file.counter_size = 2;
        file.lut_prefix_length = 5;
        file.signature_len = 9;
        file.kmc_version = 0x200;
        file.min_count = 2;
        file.max_count = 100;
        file.original_min_count = 2;
        file.original_max_count = 100;
        file.total_kmers = 1234;
        file.both_strands = true;

        assert!(ckmcfile_is_kmc2(&file));
        file.kmc_version = 0;
        assert!(!ckmcfile_is_kmc2(&file));
        file.kmc_version = 0x200;
        assert!(ckmcfile_restart_listing(&mut file));
        assert!(!ckmcfile_eof(&file));
        assert!(ckmcfile_set_min_count(&mut file, 5));
        assert!(!ckmcfile_set_min_count(&mut file, 1));
        assert_eq!(ckmcfile_get_min_count(&file), 5);
        assert!(ckmcfile_set_max_count(&mut file, 20));
        assert!(!ckmcfile_set_max_count(&mut file, 4));
        assert_eq!(ckmcfile_get_max_count(&file), 20);
        assert_eq!(ckmcfile_kmer_count(&mut file), 0);

        ckmcfile_reset_min_max_counts(&mut file);
        assert_eq!(ckmcfile_kmer_count(&mut file), 1234);
        assert_eq!(ckmcfile_kmer_length(&file), 31);
        assert!(ckmcfile_get_both_strands(&file));

        let mut info = ckmcfile_info::default();
        assert!(ckmcfile_info_6c4f9571(&file, &mut info));
        assert_eq!(info.kmer_length, 31);
        assert_eq!(info.signature_len, 9);
        assert_eq!(info.max_count, 100);
        assert_eq!(info.total_kmers, 1234);

        assert!(ckmcfile_close(&mut file));
        assert!(!ckmcfile_info_6c4f9571(&file, &mut info));
    }

    #[test]
    fn prefix_file_buffer_for_listing_mode_reloads_and_tracks_prefixes() {
        let mut kmc1 = cprefix_file_buffer_for_listing_mode_cprefix_file_buffer_for_listing_mode(
            vec![0, 2, 2, 5],
            4,
            2,
            true,
            7,
        );
        kmc1.buff_capacity = 2;
        assert_eq!(
            cprefix_file_buffer_for_listing_mode_get_prefix(&mut kmc1, 0),
            1
        );
        assert_eq!(kmc1.buff_pos_in_file, 0);
        assert_eq!(
            cprefix_file_buffer_for_listing_mode_get_prefix(&mut kmc1, 2),
            3
        );
        assert_eq!(kmc1.buff_pos_in_file, 2);
        assert_eq!(kmc1.buff, vec![2, 7]);
        assert_eq!(
            cprefix_file_buffer_for_listing_mode_get_prefix(&mut kmc1, 8),
            3
        );

        cprefix_file_buffer_for_listing_mode_destructor_cprefix_file_buffer_for_listing_mode(
            &mut kmc1,
        );
        assert!(kmc1.buff.is_empty());
        assert!(kmc1.source.is_empty());
        assert_eq!(kmc1.left_to_read, 0);
    }

    #[test]
    fn cmmer_constructor_preserves_len() {
        let mmer = cmmer_cmmer(7);
        assert_eq!(mmer.len, 7);
        assert_eq!(mmer.mask, (1u32 << 14) - 1);
        assert_eq!(mmer.str_, 0);
        assert_eq!(mmer.current_val, 0);
        assert_eq!(mmer.norm_kind, 7);

        let unsupported = cmmer_cmmer(17);
        assert_eq!(unsupported.len, 17);
        assert_eq!(unsupported.norm_kind, 0);
    }

    #[test]
    fn cmmer_inline_methods_follow_mmer_header_rules() {
        assert!(!cmmer_is_allowed(0x3f, 5));
        assert!(!cmmer_is_allowed(0x3b, 5));
        assert!(!cmmer_is_allowed(0x3c, 5));
        assert!(!cmmer_is_allowed(0, 5));
        assert_eq!(cmmer_si_get_rev(0b00_01_10_11_00, 5), 0b11_00_01_10_11);

        let norm5 = cmmer_si_init_norm(5);
        let mmer_value = 0b00_01_10_11_00;
        let rev = cmmer_si_get_rev(mmer_value, 5);
        let expected = if cmmer_is_allowed(mmer_value, 5) {
            mmer_value
        } else {
            1 << 10
        }
        .min(if cmmer_is_allowed(rev, 5) {
            rev
        } else {
            1 << 10
        });
        assert_eq!(norm5[mmer_value as usize], expected);

        let mut mmer = cmmer_cmmer(5);
        for symb in [0, 1, 2, 3, 0] {
            cmmer_insert(&mut mmer, symb);
        }
        assert_eq!(mmer.str_, mmer_value);
        assert_eq!(cmmer_get(&mmer), expected);

        let mut from_seq = cmmer_cmmer(5);
        cmmer_insert_7a8d5ad9(&mut from_seq, &[0, 1, 2, 3, 0]);
        assert!(cmmer_operator_equal(&mmer, &from_seq));
        assert!(cmmer_operator_less_equal(&mmer, &from_seq));

        cmmer_clear(&mut from_seq);
        assert_eq!(from_seq.str_, 0);
        assert_eq!(from_seq.current_val, expected);
        cmmer_set(&mut from_seq, &mmer);
        assert_eq!(from_seq.str_, mmer.str_);
        assert_eq!(from_seq.current_val, mmer.current_val);

        let mut larger = cmmer_cmmer(5);
        cmmer_insert_7a8d5ad9(&mut larger, &[1, 2, 3, 0, 1]);
        assert_eq!(
            cmmer_operator_less(&mmer, &larger),
            mmer.current_val < larger.current_val
        );
    }

    #[test]
    fn ckmer_api_inline_methods_pack_convert_reverse_and_signature() {
        let mut kmer = ckmer_api_ckmer_api(5);
        assert_eq!(kmer.kmer_length, 5);
        assert_eq!(kmer.byte_alignment, 3);
        assert_eq!(kmer.no_of_rows, 1);
        assert_eq!(kmer.kmer_data, [0]);

        assert!(ckmer_api_from_string(&mut kmer, "ACGTA"));
        for (pos, expected) in [0, 1, 2, 3, 0].into_iter().enumerate() {
            assert_eq!(ckmer_api_extract2bits(&kmer, pos as u32), expected);
        }
        let mut from_binary = ckmer_api_ckmer_api(5);
        ckmer_api_from_binary(&mut from_binary, &[0, 1, 2, 3, 0]);
        assert!(ckmer_api_operator_equal(&from_binary, &kmer));
        let mut from_binary_rev = ckmer_api_ckmer_api(5);
        ckmer_api_from_binary_rev(&mut from_binary_rev, &[0, 1, 2, 3, 0]);
        assert_eq!(ckmer_api_to_string(&from_binary_rev), "TACGT");

        let mut shifted_left = from_binary.clone();
        ckmer_api_shl_insert2bits(&mut shifted_left, 1);
        assert_eq!(ckmer_api_to_string(&shifted_left), "CGTAC");
        let mut shifted_right = from_binary.clone();
        ckmer_api_shr_insert2bits(&mut shifted_right, 3);
        assert_eq!(ckmer_api_to_string(&shifted_right), "TACGT");
        ckmer_api_clear(&mut shifted_right);
        assert_eq!(shifted_right.kmer_data, vec![0]);
        assert!(shifted_right.symbols.is_empty());

        assert_eq!(ckmer_api_to_string(&kmer), "ACGTA");
        let mut out_string = String::new();
        let mut out_chars = [0xff; 6];
        ckmer_api_to_string_2d1564fd(&kmer, &mut out_chars);
        assert_eq!(&out_chars, b"ACGTA\0");
        ckmer_api_to_string_c1523c5d(&kmer, &mut out_string);
        assert_eq!(out_string, "ACGTA");
        assert_eq!(ckmer_api_get_asci_symbol(&kmer, 0), 'A');
        assert_eq!(ckmer_api_get_asci_symbol(&kmer, 4), 'A');
        assert_eq!(ckmer_api_get_asci_symbol(&kmer, 5), '\0');
        assert_eq!(ckmer_api_get_num_symbol(&kmer, 0), 0);
        assert_eq!(ckmer_api_get_num_symbol(&kmer, 1), 1);
        assert_eq!(ckmer_api_get_num_symbol(&kmer, 2), 2);
        assert_eq!(ckmer_api_get_num_symbol(&kmer, 3), 3);
        assert_eq!(ckmer_api_get_num_symbol(&kmer, 9), 0);

        let mut long = Vec::new();
        ckmer_api_to_long(&kmer, &mut long);
        assert_eq!(long.len(), 1);
        assert_eq!(long[0] & 0x3ff, 0b00_01_10_11_00);

        let signature = ckmer_api_get_signature(&kmer, 5);
        let mut expected_mmer = cmmer_cmmer(5);
        cmmer_insert_7a8d5ad9(&mut expected_mmer, &[0, 1, 2, 3, 0]);
        assert_eq!(signature, cmmer_get(&expected_mmer));

        let before_invalid = kmer.clone();
        assert!(!ckmer_api_from_string(&mut kmer, "ACNT"));
        assert!(ckmer_api_operator_equal(&kmer, &before_invalid));

        let mut truncated = ckmer_api_ckmer_api(0);
        assert!(ckmer_api_from_string(&mut truncated, "ACG\0T"));
        assert_eq!(ckmer_api_to_string(&truncated), "ACG");
        assert!(!ckmer_api_from_string_c434b81d(&mut truncated, "ACG\0T"));

        assert!(ckmer_api_reverse(&mut kmer));
        assert_eq!(ckmer_api_to_string(&kmer), "TACGT");
        assert_eq!(kmer.symbols, "TACGT");

        let mut assigned = ckmer_api_ckmer_api(0);
        let assigned_ret = ckmer_api_operator_assign(&mut assigned, &kmer);
        assert!(ckmer_api_operator_equal(&assigned, &kmer));
        assert!(ckmer_api_operator_equal(&assigned_ret, &kmer));

        let mut smaller = ckmer_api_ckmer_api(5);
        assert!(ckmer_api_from_string(&mut smaller, "AAAAA"));
        assert_eq!(
            ckmer_api_operator_less(&assigned, &smaller),
            smaller.kmer_data[0] > assigned.kmer_data[0]
        );

        let mut empty = ckmer_api_ckmer_api(0);
        assert!(!ckmer_api_reverse(&mut empty));
    }

    #[test]
    fn kmc_file_prefix_reader_wraps_total_kmers_sentinel_like_uint64() {
        let mut pre = Vec::new();
        pre.extend_from_slice(b"KMCP");
        pre.extend_from_slice(&0u64.to_le_bytes());
        pre.extend_from_slice(&0u64.to_le_bytes());

        let mut header = Vec::new();
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&255u32.to_le_bytes());
        header.extend_from_slice(&u64::MAX.to_le_bytes());
        header.push(0);
        header.extend_from_slice(&0u32.to_le_bytes());
        pre.extend_from_slice(&header);
        pre.extend_from_slice(&0u32.to_le_bytes());
        pre.push((header.len() + 4) as u8);
        pre.extend_from_slice(&[0, 0, 0]);
        pre.extend_from_slice(b"KMCP");

        let mut file = ckmcfile_ckmcfile();
        file.pre_data = pre.clone();
        assert!(ckmcfile_read_params_from_prefix_file_buf(
            &mut file,
            pre.len() as u64,
            KmcFileOpenMode::OpenedForRa
        ));
        assert_eq!(file.total_kmers, u64::MAX);
        assert_eq!(file.prefix_file_buf, vec![0, 0]);
    }

    #[test]
    fn kmc_file_prefix_reader_wraps_header_shift_fields_like_cpp_unsigned() {
        let mut kmc2 = Vec::new();
        kmc2.extend_from_slice(b"KMCP");
        kmc2.extend_from_slice(&0u64.to_le_bytes());
        kmc2.extend_from_slice(&0u64.to_le_bytes());
        let mut header = Vec::new();
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&32u32.to_le_bytes());
        header.extend_from_slice(&32u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&255u32.to_le_bytes());
        header.extend_from_slice(&0u64.to_le_bytes());
        header.push(0);
        header.extend_from_slice(&0u32.to_le_bytes());
        kmc2.extend_from_slice(&header);
        kmc2.extend_from_slice(&0x200u32.to_le_bytes());
        kmc2.push((header.len() + 4) as u8);
        kmc2.extend_from_slice(&[0, 0, 0]);
        kmc2.extend_from_slice(b"KMCP");

        let mut file = ckmcfile_ckmcfile();
        file.pre_data = kmc2.clone();
        assert!(ckmcfile_read_params_from_prefix_file_buf(
            &mut file,
            kmc2.len() as u64,
            KmcFileOpenMode::OpenedForListing
        ));
        assert_eq!(file.signature_map.len(), 2);
        assert_eq!(file.single_lut_size, 1);
        assert!(file.prefix_file_buf.is_empty());
        assert_eq!(file.prefix_mask, 0);
        assert_eq!(file.sufix_size, 1_073_741_816);

        let mut kmc2_mode_error = kmc2.clone();
        kmc2_mode_error[4 + 16 + 4] = 1;
        let mut file = ckmcfile_ckmcfile();
        file.pre_data = kmc2_mode_error.clone();
        assert!(!ckmcfile_read_params_from_prefix_file_buf(
            &mut file,
            kmc2_mode_error.len() as u64,
            KmcFileOpenMode::OpenedForListing
        ));
        assert_eq!(file.mode, 1);

        let mut kmc1 = Vec::new();
        kmc1.extend_from_slice(b"KMCP");
        kmc1.extend_from_slice(&0u64.to_le_bytes());
        kmc1.extend_from_slice(&0u64.to_le_bytes());
        let mut header = Vec::new();
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&0u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&32u32.to_le_bytes());
        header.extend_from_slice(&1u32.to_le_bytes());
        header.extend_from_slice(&255u32.to_le_bytes());
        header.extend_from_slice(&0u64.to_le_bytes());
        header.push(0);
        header.extend_from_slice(&0u32.to_le_bytes());
        kmc1.extend_from_slice(&header);
        kmc1.extend_from_slice(&0u32.to_le_bytes());
        kmc1.push((header.len() + 4) as u8);
        kmc1.extend_from_slice(&[0, 0, 0]);
        kmc1.extend_from_slice(b"KMCP");

        let mut file = ckmcfile_ckmcfile();
        file.pre_data = kmc1.clone();
        assert!(ckmcfile_read_params_from_prefix_file_buf(
            &mut file,
            kmc1.len() as u64,
            KmcFileOpenMode::OpenedForListing
        ));
        assert!(file.prefix_file_buf.is_empty());
        assert_eq!(file.prefix_mask, 0);
        assert_eq!(file.sufix_size, 1_073_741_816);

        let mut kmc1_mode_error = kmc1.clone();
        kmc1_mode_error[4 + 16 + 4] = 1;
        let mut file = ckmcfile_ckmcfile();
        file.pre_data = kmc1_mode_error.clone();
        assert!(!ckmcfile_read_params_from_prefix_file_buf(
            &mut file,
            kmc1_mode_error.len() as u64,
            KmcFileOpenMode::OpenedForListing
        ));
        assert_eq!(file.mode, 1);

        let dir = create_fixture_dir("kmc_api_bad_mode");
        let prefix = dir.join("db");
        std::fs::write(prefix.with_extension("kmc_pre"), &kmc1_mode_error).unwrap();
        std::fs::write(prefix.with_extension("kmc_suf"), b"KMCSKMCS").unwrap();
        let mut opened = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_listing(
            &mut opened,
            prefix.to_str().unwrap()
        ));
        assert_eq!(opened.mode, 0);
        assert_eq!(opened.is_opened, KmcFileOpenMode::Closed);
        assert!(opened.file_pre.is_none());
        let mut opened_ra = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_ra(
            &mut opened_ra,
            prefix.to_str().unwrap()
        ));
        assert_eq!(opened_ra.mode, 0);
        assert_eq!(opened_ra.is_opened, KmcFileOpenMode::Closed);
        assert!(opened_ra.file_pre.is_none());
        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();

        let invalid_prefix = dir.join("invalid_version");
        let mut invalid_version = kmc1.clone();
        let version_pos = invalid_version.len() - 12;
        invalid_version[version_pos..version_pos + 4].copy_from_slice(&123u32.to_le_bytes());
        std::fs::write(invalid_prefix.with_extension("kmc_pre"), &invalid_version).unwrap();
        std::fs::write(invalid_prefix.with_extension("kmc_suf"), b"KMCSKMCS").unwrap();
        let mut invalid_opened = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_ra(
            &mut invalid_opened,
            invalid_prefix.to_str().unwrap()
        ));
        assert_eq!(invalid_opened.kmc_version, 0);
        assert_eq!(invalid_opened.is_opened, KmcFileOpenMode::Closed);
        std::fs::remove_file(invalid_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(invalid_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc_file_prefix_stop_subtracts_before_signed_cast_like_cpp() {
        let mut file = ckmcfile_ckmcfile();
        file.is_opened = KmcFileOpenMode::OpenedForRa;
        file.kmer_length = 1;
        file.lut_prefix_length = 1;
        file.prefix_file_buf = vec![0, 1u64 << 63, 0, 1u64 << 63];
        file.total_kmers = 0;

        let query = ckmer_api {
            kmer_length: 1,
            byte_alignment: 0,
            no_of_rows: 1,
            kmer_data: vec![0],
            symbols: String::new(),
        };
        let mut count = 1;
        assert!(!ckmcfile_check_kmer(&file, &query, &mut count));
        assert_eq!(count, 0);
        assert_eq!(ckmcfile_count_for_kmer_kmc1(&file, &query), 0);
        assert_eq!(ckmcfile_count_for_kmer_kmc2(&file, &query, 2), 0);

        let out_of_lut = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmer_length: 1,
            lut_prefix_length: 1,
            prefix_file_buf: vec![0],
            ..Default::default()
        };
        let mut preserved32 = 77u32;
        assert!(!ckmcfile_check_kmer(&out_of_lut, &query, &mut preserved32));
        assert_eq!(preserved32, 77);
        let mut preserved64 = 88u64;
        assert!(!ckmcfile_check_kmer_1fb8c5b3(
            &out_of_lut,
            &query,
            &mut preserved64
        ));
        assert_eq!(preserved64, 88);

        let invalid_version = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmc_version: 123,
            kmer_length: 1,
            lut_prefix_length: 0,
            prefix_file_buf: vec![99, 99],
            total_kmers: 1,
            counter_size: 0,
            sufix_size: 0,
            sufix_rec_size: 0,
            sufix_file_buf: Vec::new(),
            ..Default::default()
        };
        let mut invalid_count32 = 77u32;
        assert!(ckmcfile_check_kmer(
            &invalid_version,
            &query,
            &mut invalid_count32
        ));
        assert_eq!(invalid_count32, 1);
        let mut invalid_count64 = 88u64;
        assert!(ckmcfile_check_kmer_1fb8c5b3(
            &invalid_version,
            &query,
            &mut invalid_count64
        ));
        assert_eq!(invalid_count64, 1);

        let mut malformed = ckmcfile_ckmcfile();
        malformed.is_opened = KmcFileOpenMode::OpenedForRa;
        malformed.kmer_length = 1;
        malformed.lut_prefix_length = u32::MAX;
        malformed.prefix_file_buf = vec![0, 0];
        malformed.prefix_mask = 0;
        malformed.sufix_rec_size = 1;
        malformed.sufix_size = 1;
        malformed.sufix_file_buf = vec![0];
        let malformed_query = ckmer_api {
            kmer_length: 1,
            byte_alignment: u32::MAX,
            no_of_rows: 1,
            kmer_data: vec![0],
            symbols: String::new(),
        };
        assert_eq!(
            ckmcfile_count_for_kmer_kmc1(&malformed, &malformed_query),
            0
        );
        let malformed_symbol_query = ckmer_api {
            kmer_length: 1,
            byte_alignment: u32::MAX,
            no_of_rows: 0,
            kmer_data: Vec::new(),
            symbols: "A".to_string(),
        };
        assert_eq!(
            ckmcfile_count_for_kmer_kmc1(&malformed, &malformed_symbol_query),
            0
        );
        let mode_agnostic = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForListing,
            kmer_length: 1,
            lut_prefix_length: 1,
            prefix_file_buf: vec![0, 1, 0, 1],
            total_kmers: 1,
            counter_size: 0,
            sufix_size: 0,
            sufix_rec_size: 0,
            max_count: u64::MAX,
            ..Default::default()
        };
        let mut one_base = ckmer_api_ckmer_api(1);
        assert!(ckmer_api_from_string(&mut one_base, "A"));
        assert_eq!(ckmcfile_count_for_kmer_kmc1(&mode_agnostic, &one_base), 1);
        assert_eq!(
            ckmcfile_count_for_kmer_kmc2(&mode_agnostic, &one_base, 2),
            1
        );
        let mut malformed_counter = 1u64;
        assert!(!ckmcfile_binary_search(
            &malformed,
            0,
            0,
            &malformed_query,
            &mut malformed_counter,
            0
        ));
        assert_eq!(malformed_counter, 1);
    }

    #[test]
    fn kmc2_file_rejects_bad_geometry_and_preserves_a_previous_ra_open() {
        let dir = create_fixture_dir("kmc_api_kmc2");
        let db = dir.join("db");
        let mut pre = b"KMCP".to_vec();
        for value in [0u64, 1, 1, 1, 1] {
            pre.extend_from_slice(&value.to_le_bytes());
        }
        pre.extend_from_slice(&[0; 20]);
        let header_start = pre.len();
        for value in [5u32, 0, 1, 1, 1, 1, 255] {
            pre.extend_from_slice(&value.to_le_bytes());
        }
        pre.extend_from_slice(&1u64.to_le_bytes());
        pre.push(0);
        pre.extend_from_slice(&0x200u32.to_le_bytes());
        let header_size = (pre.len() - header_start) as u32;
        pre.extend_from_slice(&header_size.to_le_bytes());
        pre.extend_from_slice(b"KMCP");
        std::fs::write(db.with_extension("kmc_pre"), &pre).unwrap();
        std::fs::write(db.with_extension("kmc_suf"), b"KMCSlKMCS").unwrap();

        let mut file = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_ra(&mut file, db.to_str().unwrap()));
        let mut kmer = ckmer_api_ckmer_api(5);
        assert!(ckmer_api_from_string(&mut kmer, "ACGTA"));
        let mut count = 0;
        assert!(ckmcfile_check_kmer(&file, &kmer, &mut count));
        assert_eq!(count, 7);
        let mut listing = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut listing,
            db.to_str().unwrap()
        ));
        assert!(ckmcfile_read_next_kmer(&mut listing, &mut kmer, &mut count));
        assert_eq!(ckmer_api_to_string(&kmer), "ACGTA");
        assert!(ckmcfile_close(&mut listing));

        for (field, invalid) in [(12, 6u32), (16, 6), (8, 9)] {
            let mut corrupted = pre.clone();
            let start = header_start + field;
            corrupted[start..start + 4].copy_from_slice(&invalid.to_le_bytes());
            std::fs::write(db.with_extension("kmc_pre"), corrupted).unwrap();
            assert!(!ckmcfile_open_for_listing(
                &mut listing,
                db.to_str().unwrap()
            ));
            assert!(!ckmcfile_open_for_ra(&mut file, db.to_str().unwrap()));
            assert!(ckmcfile_check_kmer(&file, &kmer, &mut count));
            assert_eq!(count, 7);
        }

        pre[header_start + 8..header_start + 12].fill(0);
        std::fs::write(db.with_extension("kmc_pre"), pre).unwrap();
        std::fs::write(db.with_extension("kmc_suf"), b"KMCSlKMCS").unwrap();
        assert!(ckmcfile_open_for_listing(
            &mut listing,
            db.to_str().unwrap()
        ));
        assert!(ckmcfile_read_next_kmer(&mut listing, &mut kmer, &mut count));
        assert_eq!(count, 1);
        assert!(ckmcfile_close(&mut listing));
        assert!(ckmcfile_close(&mut file));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn narrow_results_saturate_without_changing_full_width_counts() {
        let counts = [1u64 << 32, (1u64 << 40) + 3];
        let mut records = Vec::new();
        for (suffix, count) in [0u8, 1].into_iter().zip(counts) {
            records.push(suffix);
            records.extend_from_slice(&count.to_le_bytes());
        }
        let mut db = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmer_length: 5,
            lut_prefix_length: 1,
            total_kmers: 2,
            counter_size: 8,
            sufix_size: 1,
            sufix_rec_size: 9,
            max_count: u64::MAX,
            original_max_count: u64::MAX,
            prefix_file_buf: vec![0, 2, 2, 2, 2],
            sufix_file_buf: records,
            ..Default::default()
        };
        let mut query = ckmer_api_ckmer_api(5);
        let mut wide = 0;
        let mut narrow = 0;
        for (bases, expected) in ["AAAAA", "AAAAC"].into_iter().zip(counts) {
            assert!(ckmer_api_from_string(&mut query, bases));
            assert!(ckmcfile_check_kmer(&db, &query, &mut narrow));
            assert_eq!(narrow, u32::MAX);
            assert!(ckmcfile_check_kmer_1fb8c5b3(&db, &query, &mut wide));
            assert_eq!(wide, expected);
        }
        let mut read_counts = Vec::new();
        for version in [0, 0x200] {
            db.kmc_version = version;
            db.signature_len = 5;
            db.single_lut_size = 4;
            db.signature_map = vec![0; 1025];
            assert!(ckmcfile_get_counters_for_read(
                &db,
                "AAAAAC",
                &mut read_counts
            ));
            assert_eq!(read_counts, [u32::MAX, u32::MAX]);
            assert!(ckmcfile_set_max_count(&mut db, u32::MAX));
            assert!(ckmcfile_get_counters_for_read(
                &db,
                "AAAAAC",
                &mut read_counts
            ));
            assert_eq!(read_counts, [0, 0]);
            ckmcfile_reset_min_max_counts(&mut db);
        }
        db.is_opened = KmcFileOpenMode::OpenedForListing;
        db.prefix_listing_pos = 1;
        db.prefix_mask = 3;
        let mut full_db = db.clone();
        for expected in counts {
            assert!(ckmcfile_read_next_kmer(&mut db, &mut query, &mut narrow));
            assert_eq!(narrow, u32::MAX);
            assert!(ckmcfile_try_read_next_kmer(&mut full_db, &mut query, &mut wide).unwrap());
            assert_eq!(wide, expected);
        }
    }

    #[test]
    fn kmc1_wide_cutoffs_round_trip_through_both_writers() {
        use crate::{kmc_core as core, kmc_tools as tools};
        let dir = create_fixture_dir("kmc_wide_cutoff");
        let cutoff = (1u64 << 40) + 3;
        let dense = dir.join("dense");
        let mut completer = core::csmall_kcompleter_csmall_kcompleter(
            1,
            cutoff,
            1,
            cutoff,
            false,
            1,
            false,
            1024,
            dense.to_str().unwrap().to_owned(),
            core::OutputType::KMC,
        );
        let counts = core::csmall_kbuf {
            buf: vec![0, cutoff, 0, 0],
        };
        assert!(core::csmall_kcompleter_complete_kmcformat(
            &mut completer,
            &counts
        ));

        let transformed = dir.join("transformed");
        let desc = tools::coutput_desc {
            file_src: transformed.to_str().unwrap().to_owned(),
            cutoff_min: 1,
            cutoff_max: cutoff,
            counter_max: 255,
            ..Default::default()
        };
        let header = tools::ckmer_file_header {
            kmer_len: 1,
            lut_prefix_len: 1,
            counter_size: 1,
            total_kmers: 1,
            ..Default::default()
        };
        let mut writer = tools::ckmc1_db_writer_ckmc1_db_writer(&desc, &header);
        let mut bundle = tools::cbundle_cbundle(1);
        tools::cbundle_insert(&mut bundle, "C".to_owned(), 7);
        assert!(tools::ckmc1_db_writer_process(
            &mut writer,
            &mut bundle,
            &mut tools::cpercent_progress::default()
        )
        .unwrap());

        for (prefix, expected_count) in [(dense, cutoff), (transformed, 7)] {
            let path = prefix.to_str().unwrap();
            let header = tools::ckmer_file_header_ckmer_file_header(path).unwrap();
            assert_eq!(header.max_count, cutoff);
            let mut file = ckmcfile_ckmcfile();
            assert!(ckmcfile_open_for_listing(&mut file, path));
            assert_eq!(ckmcfile_get_max_count(&file), cutoff);
            let mut kmer = ckmer_api_ckmer_api(1);
            let mut count = 0;
            assert!(ckmcfile_try_read_next_kmer(&mut file, &mut kmer, &mut count).unwrap());
            assert_eq!(kmer.symbols, "C");
            assert_eq!(count, expected_count);
            assert!(ckmcfile_close(&mut file));
            assert!(ckmcfile_open_for_ra(&mut file, path));
            assert_eq!(ckmcfile_get_max_count(&file), cutoff);
            count = 0;
            assert!(ckmcfile_check_kmer_1fb8c5b3(&file, &kmer, &mut count));
            assert_eq!(count, expected_count);
            assert!(ckmcfile_close(&mut file));
            std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
            std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();
        }
        std::fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn kmc_file_reads_small_kmc1_fixture_for_listing_and_ra() {
        let dir = create_fixture_dir("kmc_api_fixture");
        let prefix = dir.join("tiny");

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

        let missing_listing_prefix = dir.join("missing_listing_suffix");
        std::fs::write(missing_listing_prefix.with_extension("kmc_pre"), &pre).unwrap();
        let mut missing_listing = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_listing(
            &mut missing_listing,
            missing_listing_prefix.to_str().unwrap()
        ));
        std::fs::write(missing_listing_prefix.with_extension("kmc_suf"), &suf).unwrap();
        assert!(ckmcfile_open_for_listing(
            &mut missing_listing,
            missing_listing_prefix.to_str().unwrap()
        ));
        assert!(ckmcfile_close(&mut missing_listing));

        let missing_ra_prefix = dir.join("missing_ra_suffix");
        std::fs::write(missing_ra_prefix.with_extension("kmc_pre"), &pre).unwrap();
        let mut missing_ra = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_ra(
            &mut missing_ra,
            missing_ra_prefix.to_str().unwrap()
        ));
        std::fs::write(missing_ra_prefix.with_extension("kmc_suf"), &suf).unwrap();
        assert!(ckmcfile_open_for_ra(
            &mut missing_ra,
            missing_ra_prefix.to_str().unwrap()
        ));
        assert!(ckmcfile_close(&mut missing_ra));

        let truncated = [&suf[..5], &suf[6..]].concat();
        std::fs::write(prefix.with_extension("kmc_suf"), truncated).unwrap();
        let mut retry = ckmcfile_ckmcfile();
        assert!(!ckmcfile_open_for_listing(
            &mut retry,
            prefix.to_str().unwrap()
        ));
        assert!(!ckmcfile_open_for_ra(&mut retry, prefix.to_str().unwrap()));
        assert!(retry.file_pre.is_none());
        assert!(retry.file_suf.is_none());
        assert_eq!(retry.is_opened, KmcFileOpenMode::Closed);
        std::fs::write(prefix.with_extension("kmc_suf"), &suf).unwrap();
        assert!(ckmcfile_open_for_listing(
            &mut retry,
            prefix.to_str().unwrap()
        ));
        assert!(ckmcfile_close(&mut retry));

        let mut listing = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_listing(
            &mut listing,
            prefix.to_str().unwrap()
        ));
        assert_eq!(listing.kmer_length, 5);
        assert!(listing.pre_data.is_empty());
        assert!(listing.suffix_data.is_empty());
        assert!(listing
            .prefix_file_buffer_for_listing_mode
            .as_ref()
            .unwrap()
            .source
            .is_empty());
        assert_eq!(listing.counter_size, 1);
        assert_eq!(listing.lut_prefix_length, 1);
        assert_eq!(listing.total_kmers, 1);
        assert!(listing.both_strands);

        let mut kmer = ckmer_api_ckmer_api(listing.kmer_length);
        let mut count = 0u32;
        assert!(ckmcfile_read_next_kmer(&mut listing, &mut kmer, &mut count));
        assert_eq!(kmer.symbols, "ACGTA");
        assert_eq!(count, 7);
        assert!(ckmcfile_eof(&listing));
        assert!(!ckmcfile_read_next_kmer(
            &mut listing,
            &mut kmer,
            &mut count
        ));
        assert_eq!(count, 7);
        let mut wrong_mode = ckmcfile_ckmcfile();
        wrong_mode.is_opened = KmcFileOpenMode::OpenedForRa;
        let mut preserved = 123u32;
        assert!(!ckmcfile_read_next_kmer(
            &mut wrong_mode,
            &mut kmer,
            &mut preserved
        ));
        assert_eq!(preserved, 123);
        let mut wrong_check_mode = ckmcfile_ckmcfile();
        wrong_check_mode.is_opened = KmcFileOpenMode::OpenedForListing;
        let mut preserved_check = 321u32;
        assert!(!ckmcfile_check_kmer(
            &wrong_check_mode,
            &kmer,
            &mut preserved_check
        ));
        assert_eq!(preserved_check, 321);

        assert!(ckmcfile_restart_listing(&mut listing));
        let mut kmer64 = ckmer_api_ckmer_api(listing.kmer_length);
        let mut count64 = 0u64;
        assert!(ckmcfile_read_next_kmer_88daf4e6(
            &mut listing,
            &mut kmer64,
            &mut count64
        ));
        assert_eq!(count64, 7);
        assert_eq!(ckmer_api_to_string(&kmer64), "ACGTA");
        assert!(!ckmcfile_read_next_kmer_88daf4e6(
            &mut listing,
            &mut kmer64,
            &mut count64
        ));
        assert_eq!(count64, 7);
        assert!(ckmcfile_set_min_count(&mut listing, 8));
        assert_eq!(ckmcfile_kmer_count(&mut listing), 0);
        assert!(!ckmcfile_eof(&listing));
        assert!(ckmcfile_set_min_count(&mut listing, 1));
        assert!(ckmcfile_read_next_kmer_88daf4e6(
            &mut listing,
            &mut kmer64,
            &mut count64
        ));
        assert_eq!(count64, 7);
        let mut preserved64 = 123u64;
        assert!(!ckmcfile_read_next_kmer_88daf4e6(
            &mut wrong_mode,
            &mut kmer64,
            &mut preserved64
        ));
        assert_eq!(preserved64, 123);
        let mut preserved_check64 = 321u64;
        assert!(!ckmcfile_check_kmer_1fb8c5b3(
            &wrong_check_mode,
            &kmer,
            &mut preserved_check64
        ));
        assert_eq!(preserved_check64, 321);

        let mut multi_row_listing = ckmcfile_ckmcfile();
        multi_row_listing.is_opened = KmcFileOpenMode::OpenedForListing;
        multi_row_listing.kmer_length = 33;
        multi_row_listing.lut_prefix_length = 1;
        multi_row_listing.sufix_size = 8;
        multi_row_listing.counter_size = 0;
        multi_row_listing.total_kmers = 1;
        multi_row_listing.max_count = u64::MAX;
        multi_row_listing.sufix_file_buf = vec![0; 8];
        let mut multi_row_kmer = ckmer_api_ckmer_api(33);
        multi_row_kmer.kmer_data[1] = u64::MAX;
        assert!(ckmcfile_read_next_kmer(
            &mut multi_row_listing,
            &mut multi_row_kmer,
            &mut count
        ));
        assert_eq!(multi_row_kmer.kmer_data[1], 0);

        let mut multi_row_listing64 = multi_row_listing.clone();
        multi_row_listing64.sufix_number = 0;
        multi_row_listing64.index_in_partial_buf = 0;
        multi_row_listing64.end_of_file = false;
        let mut multi_row_kmer64 = ckmer_api_ckmer_api(33);
        multi_row_kmer64.kmer_data[1] = u64::MAX;
        assert!(ckmcfile_read_next_kmer_88daf4e6(
            &mut multi_row_listing64,
            &mut multi_row_kmer64,
            &mut count64
        ));
        assert_eq!(multi_row_kmer64.kmer_data[1], 0);

        let mut wrap_listing = ckmcfile_ckmcfile();
        wrap_listing.is_opened = KmcFileOpenMode::OpenedForListing;
        wrap_listing.kmer_length = 1;
        wrap_listing.sufix_size = 1;
        wrap_listing.counter_size = 0;
        wrap_listing.total_kmers = 0;
        wrap_listing.sufix_file_buf = vec![0];
        wrap_listing.sufix_number = u64::MAX;
        wrap_listing.prefix_mask = 0;
        let mut wrap_kmer = ckmer_api_ckmer_api(wrap_listing.kmer_length);
        assert!(ckmcfile_read_next_kmer(
            &mut wrap_listing,
            &mut wrap_kmer,
            &mut count
        ));
        assert_eq!(wrap_listing.sufix_number, 0);
        assert_eq!(wrap_listing.index_in_partial_buf, 1);
        assert!(wrap_listing.end_of_file);

        let mut wrap_counter_listing = ckmcfile_ckmcfile();
        wrap_counter_listing.is_opened = KmcFileOpenMode::OpenedForListing;
        wrap_counter_listing.kmer_length = 1;
        wrap_counter_listing.sufix_size = 0;
        wrap_counter_listing.counter_size = 5;
        wrap_counter_listing.total_kmers = 1;
        wrap_counter_listing.max_count = u64::MAX;
        wrap_counter_listing.sufix_file_buf = vec![1, 2, 3, 4, 5];
        let mut wrap_counter_kmer = ckmer_api_ckmer_api(wrap_counter_listing.kmer_length);
        assert!(ckmcfile_read_next_kmer(
            &mut wrap_counter_listing,
            &mut wrap_counter_kmer,
            &mut count
        ));
        assert_eq!(count, u32::MAX);

        let mut wide_counter_listing = ckmcfile_ckmcfile();
        wide_counter_listing.is_opened = KmcFileOpenMode::OpenedForListing;
        wide_counter_listing.kmer_length = 1;
        wide_counter_listing.sufix_size = 0;
        wide_counter_listing.counter_size = 5;
        wide_counter_listing.total_kmers = 1;
        wide_counter_listing.max_count = u64::MAX;
        wide_counter_listing.sufix_file_buf = vec![1, 2, 3, 4, 5];
        let mut count64 = 0u64;
        let mut wide_counter_kmer = ckmer_api_ckmer_api(wide_counter_listing.kmer_length);
        assert!(ckmcfile_read_next_kmer_88daf4e6(
            &mut wide_counter_listing,
            &mut wide_counter_kmer,
            &mut count64
        ));
        assert_eq!(count64, 0x05_0403_0201);

        let wide_ra = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmer_length: 1,
            counter_size: 5,
            lut_prefix_length: 0,
            min_count: 0,
            max_count: u64::MAX,
            total_kmers: 1,
            sufix_size: 0,
            sufix_rec_size: 5,
            prefix_file_buf: vec![0, 1],
            sufix_file_buf: vec![1, 2, 3, 4, 5],
            ..Default::default()
        };
        let wide_query = ckmer_api {
            kmer_length: 1,
            byte_alignment: 3,
            no_of_rows: 1,
            kmer_data: Vec::new(),
            symbols: "A".to_string(),
        };
        assert!(ckmcfile_check_kmer_1fb8c5b3(
            &wide_ra,
            &wide_query,
            &mut count64
        ));
        assert_eq!(count64, 0x05_0403_0201);
        let mut filtered_wide_ra = wide_ra.clone();
        filtered_wide_ra.min_count = 0x0403_0202;
        filtered_wide_ra.original_min_count = 0;
        assert_eq!(ckmcfile_kmer_count(&mut filtered_wide_ra), 1);
        filtered_wide_ra.min_count = 0x0403_0206;
        assert_eq!(ckmcfile_kmer_count(&mut filtered_wide_ra), 1);
        filtered_wide_ra.max_count = u64::from(u32::MAX);
        assert_eq!(ckmcfile_kmer_count(&mut filtered_wide_ra), 0);

        let mut zero_counter_ra = ckmcfile {
            is_opened: KmcFileOpenMode::OpenedForRa,
            kmer_length: 1,
            counter_size: 0,
            min_count: 2,
            original_min_count: 0,
            max_count: 2,
            original_max_count: 1,
            total_kmers: 2,
            sufix_size: 1,
            sufix_rec_size: 1,
            sufix_file_buf: vec![0, 0],
            ..Default::default()
        };
        assert_eq!(ckmcfile_kmer_count(&mut zero_counter_ra), 2);

        let mut dispatch_file = zero_counter_ra.clone();
        dispatch_file.total_kmers = 1;
        dispatch_file.kmc_version = 0x200;
        dispatch_file.signature_len = 0;
        let mut dispatch_counters = vec![99];
        let mut wrong_mode_dispatch = dispatch_file.clone();
        wrong_mode_dispatch.is_opened = KmcFileOpenMode::OpenedForListing;
        assert!(!ckmcfile_get_counters_for_read(
            &wrong_mode_dispatch,
            "A",
            &mut dispatch_counters
        ));
        assert_eq!(dispatch_counters, vec![99]);
        assert!(!ckmcfile_get_counters_for_read(
            &dispatch_file,
            "",
            &mut dispatch_counters
        ));
        assert!(dispatch_counters.is_empty());
        dispatch_counters = vec![99];
        assert!(ckmcfile_get_counters_for_read(
            &dispatch_file,
            "A",
            &mut dispatch_counters
        ));
        assert_eq!(dispatch_counters, vec![0]);
        dispatch_file.kmc_version = 123;
        dispatch_counters = vec![99];
        assert!(!ckmcfile_get_counters_for_read(
            &dispatch_file,
            "A",
            &mut dispatch_counters
        ));
        assert_eq!(dispatch_counters, vec![99]);

        let mut ra = ckmcfile_ckmcfile();
        assert!(ckmcfile_open_for_ra(&mut ra, prefix.to_str().unwrap()));
        assert!(ckmcfile_open_for_ra(&mut ra, prefix.to_str().unwrap()));
        let mut query = ckmer_api {
            kmer_length: 5,
            byte_alignment: 3,
            no_of_rows: 1,
            kmer_data: Vec::new(),
            symbols: "ACGTA".to_string(),
        };
        assert!(ckmcfile_check_kmer(&ra, &query, &mut count));
        assert_eq!(count, 7);
        let mut packed_query = ckmer_api_ckmer_api(5);
        assert!(ckmer_api_from_string(&mut packed_query, "ACGTA"));
        packed_query.symbols.clear();
        assert!(ckmcfile_check_kmer(&ra, &packed_query, &mut count));
        assert_eq!(count, 7);
        assert!(ckmcfile_check_kmer_1fb8c5b3(
            &ra,
            &packed_query,
            &mut count64
        ));
        assert_eq!(count64, 7);
        assert_eq!(ckmcfile_count_for_kmer_kmc1(&ra, &query), 7);
        assert_eq!(ckmcfile_kmer_count(&mut ra), 1);
        assert!(ckmcfile_set_min_count(&mut ra, 8));
        count = 123;
        assert!(!ckmcfile_check_kmer(&ra, &query, &mut count));
        assert_eq!(count, 7);
        assert_eq!(ckmcfile_kmer_count(&mut ra), 0);

        let mut counters = Vec::new();
        assert!(ckmcfile_get_counters_for_read(&ra, "ACGTAA", &mut counters));
        assert_eq!(counters, vec![0, 0]);
        ckmcfile_reset_min_max_counts(&mut ra);
        assert!(ckmcfile_get_counters_for_read(&ra, "ACGTAA", &mut counters));
        assert_eq!(counters, vec![7, 0]);
        assert!(ckmcfile_get_counters_for_read(&ra, "TACGT", &mut counters));
        assert_eq!(counters, vec![7]);
        assert!(ckmcfile_get_counters_for_read(&ra, "ACNTA", &mut counters));
        assert_eq!(counters, vec![0]);
        query.symbols = "AAAAA".to_string();
        assert!(!ckmcfile_check_kmer(&ra, &query, &mut count));
        assert_eq!(count, 0);
        let mut missing64 = 55u64;
        assert!(!ckmcfile_check_kmer_1fb8c5b3(&ra, &query, &mut missing64));
        assert_eq!(missing64, 55);

        let mut super_kmers = Vec::new();
        ra.signature_len = 5;
        ra.signature_map = vec![0; 1 << 10];
        ckmcfile_get_super_kmers(&ra, b"ACGTAA", &mut super_kmers);
        assert_eq!(super_kmers, vec![(0, 5, 0), (1, 5, 0)]);
        ckmcfile_get_super_kmers(&ra, b"ACNTAACGTA", &mut super_kmers);
        assert_eq!(
            super_kmers,
            vec![(0, 5, 0), (1, 5, 0), (3, 5, 0), (4, 5, 0), (5, 5, 0)]
        );

        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(missing_listing_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(missing_listing_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(missing_ra_prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(missing_ra_prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }
}
