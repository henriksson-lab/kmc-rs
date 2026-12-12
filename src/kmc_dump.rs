#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_dump` from `kmc_dump.cpp.json`.

use crate::kmc_api;

pub const KMC_VER: &str = "3.2.4";
pub const KMC_DATE: &str = "2024-02-09";

#[doc = "Original class: CNumericConversions (KMC/kmc_dump/nc_utils.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct cnumeric_conversions {}

#[doc = "Original struct: _si (KMC/kmc_dump/nc_utils.h:24)"]
#[derive(Clone, Debug, Default)]
pub struct si {}

impl cnumeric_conversions {
    #[doc = "Original function: CNumericConversions::NDigits (KMC/kmc_dump/nc_utils.h:44)"]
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

    #[doc = "Original function: CNumericConversions::Int2PChar (KMC/kmc_dump/nc_utils.h:57)"]
    pub fn int2_pchar(val: u64) -> String {
        val.to_string()
    }

    #[doc = "Original function: CNumericConversions::Double2PChar (KMC/kmc_dump/nc_utils.h:101)"]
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

#[doc = "Original function: help_or_version (KMC/kmc_dump/kmc_dump.cpp:24)"]
pub fn help_or_version(argv: &[String]) -> bool {
    for arg in argv.iter().skip(1) {
        if arg == "--version" || arg == "--help" {
            return true;
        }
    }
    false
}

#[doc = "Original function: main (KMC/kmc_dump/kmc_dump.cpp:36)"]
pub fn main(argv: &[String]) -> i32 {
    if argv.len() == 1 || help_or_version(argv) {
        print!("{}", print_info());
        return 0;
    }

    if argv.len() < 3 {
        print!("{}", print_info());
        return 1;
    }

    let mut i = 1;
    let mut min_count_to_set = 0u32;
    let mut max_count_to_set = 0u32;
    while i < argv.len() {
        let arg = &argv[i];
        if arg.starts_with('-') {
            if arg.starts_with("-ci") {
                let value = &arg[3..];
                let bytes = value.as_bytes();
                let mut start = 0usize;
                while bytes.get(start).is_some_and(u8::is_ascii_whitespace) {
                    start += 1;
                }
                let mut end = start;
                if bytes.get(end).is_some_and(|c| *c == b'+' || *c == b'-') {
                    end += 1;
                }
                while bytes.get(end).is_some_and(u8::is_ascii_digit) {
                    end += 1;
                }
                min_count_to_set =
                    if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                        0
                    } else {
                        value[start..end].parse::<i64>().unwrap_or(0) as u32
                    };
            } else if arg.starts_with("-cx") {
                let value = &arg[3..];
                let bytes = value.as_bytes();
                let mut start = 0usize;
                while bytes.get(start).is_some_and(u8::is_ascii_whitespace) {
                    start += 1;
                }
                let mut end = start;
                if bytes.get(end).is_some_and(|c| *c == b'+' || *c == b'-') {
                    end += 1;
                }
                while bytes.get(end).is_some_and(u8::is_ascii_digit) {
                    end += 1;
                }
                max_count_to_set =
                    if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                        0
                    } else {
                        value[start..end].parse::<i64>().unwrap_or(0) as u32
                    };
            }
            i += 1;
        } else {
            break;
        }
    }

    if argv.len() - i < 2 {
        print!("{}", print_info());
        return 1;
    }

    let input_file_name = &argv[i];
    let output_file_name = &argv[i + 1];
    let mut out = match std::fs::File::create(output_file_name) {
        Ok(file) => file,
        Err(_) => {
            print!("{}", print_info());
            return 1;
        }
    };

    let mut kmer_data_base = kmc_api::ckmcfile_ckmcfile();
    if !kmc_api::ckmcfile_open_for_listing(&mut kmer_data_base, input_file_name) {
        print!("{}", print_info());
        return 1;
    }
    let Some((kmer_length, _, _, _, _, _, _, _)) = kmc_api::ckmcfile_info_c766f25d(&kmer_data_base)
    else {
        return 1;
    };
    if min_count_to_set != 0
        && !kmc_api::ckmcfile_set_min_count(&mut kmer_data_base, min_count_to_set)
    {
        return 1;
    }
    if max_count_to_set != 0
        && !kmc_api::ckmcfile_set_max_count(&mut kmer_data_base, max_count_to_set)
    {
        return 1;
    }

    let mut kmer_object = kmc_api::ckmer_api {
        kmer_length,
        byte_alignment: if kmer_length % 4 != 0 {
            4 - kmer_length % 4
        } else {
            0
        },
        ..Default::default()
    };
    let aligned_kmer_length = kmer_object
        .kmer_length
        .wrapping_add(kmer_object.byte_alignment);
    kmer_object.no_of_rows = if aligned_kmer_length % 32 != 0 {
        aligned_kmer_length / 32 + 1
    } else {
        aligned_kmer_length / 32
    };
    kmer_object
        .kmer_data
        .resize(kmer_object.no_of_rows as usize, 0);
    let mut counter = 0u64;
    while kmc_api::ckmcfile_read_next_kmer_88daf4e6(
        &mut kmer_data_base,
        &mut kmer_object,
        &mut counter,
    ) {
        use std::io::Write;
        if writeln!(out, "{}\t{}", kmer_object.symbols, counter).is_err() {
            return 1;
        }
    }
    let _ = kmc_api::ckmcfile_close(&mut kmer_data_base);
    0
}

#[doc = "Original function: print_info (KMC/kmc_dump/kmc_dump.cpp:146)"]
pub fn print_info() -> String {
    format!(
        "KMC dump ver. {KMC_VER} ({KMC_DATE})\n\
\n\
Usage:\n\
kmc_dump [options] <kmc_database> <output_file>\n\
Parameters:\n\
<kmc_database> - kmer_counter's output\n\
Options:\n\
-ci<value> - exclude k-mers occurring less than <value> times\n\
-cx<value> - exclude k-mers occurring more of than <value> times\n"
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn help_or_version_scans_arguments_after_program_name() {
        assert!(!help_or_version(&["kmc_dump".to_string()]));
        assert!(help_or_version(&[
            "kmc_dump".to_string(),
            "--help".to_string()
        ]));
        assert!(help_or_version(&[
            "kmc_dump".to_string(),
            "-ci2".to_string(),
            "--version".to_string()
        ]));
    }

    #[test]
    fn print_info_matches_upstream_text() {
        assert_eq!(
            print_info(),
            "KMC dump ver. 3.2.4 (2024-02-09)\n\
\n\
Usage:\n\
kmc_dump [options] <kmc_database> <output_file>\n\
Parameters:\n\
<kmc_database> - kmer_counter's output\n\
Options:\n\
-ci<value> - exclude k-mers occurring less than <value> times\n\
-cx<value> - exclude k-mers occurring more of than <value> times\n"
        );
    }

    #[test]
    fn numeric_conversions_match_decimal_output_shape() {
        assert_eq!(cnumeric_conversions::n_digits(0), 1);
        assert_eq!(cnumeric_conversions::n_digits(9), 1);
        assert_eq!(cnumeric_conversions::n_digits(10), 2);
        assert_eq!(cnumeric_conversions::n_digits(99999), 5);

        assert_eq!(cnumeric_conversions::int2_pchar(0), "0");
        assert_eq!(cnumeric_conversions::int2_pchar(12345), "12345");
        assert_eq!(
            cnumeric_conversions::int2_pchar(18_446_744_073_709_551_615),
            "18446744073709551615"
        );

        assert_eq!(cnumeric_conversions::double2_pchar(12.345, 2), "12.35");
        assert_eq!(cnumeric_conversions::double2_pchar(0.004, 2), "0.00");
    }

    #[test]
    fn main_matches_initial_argument_gate() {
        assert_eq!(main(&["kmc_dump".to_string()]), 0);
        assert_eq!(main(&["kmc_dump".to_string(), "--version".to_string()]), 0);
        assert_eq!(main(&["kmc_dump".to_string(), "-ci2".to_string()]), 1);
        assert_eq!(
            main(&[
                "kmc_dump".to_string(),
                "-ci2".to_string(),
                "-cx9".to_string(),
                "db".to_string(),
                "out".to_string()
            ]),
            1
        );
    }

    #[test]
    fn main_lists_kmc_database_to_output_file() {
        let dir = std::env::temp_dir().join(format!("kmc_dump_fixture_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let prefix = dir.join("tiny");
        let out = dir.join("out.txt");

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
        std::fs::write(prefix.with_extension("kmc_pre"), pre).unwrap();

        let mut suf = Vec::new();
        suf.extend_from_slice(b"KMCS");
        suf.push(0b0110_1100);
        suf.push(7);
        suf.extend_from_slice(b"KMCS");
        std::fs::write(prefix.with_extension("kmc_suf"), suf).unwrap();

        assert_eq!(
            main(&[
                "kmc_dump".to_string(),
                prefix.to_str().unwrap().to_string(),
                out.to_str().unwrap().to_string(),
            ]),
            0
        );
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "ACGTA\t7\n");

        let out_filtered = dir.join("out_filtered.txt");
        assert_eq!(
            main(&[
                "kmc_dump".to_string(),
                "-ci \t+8tail".to_string(),
                prefix.to_str().unwrap().to_string(),
                out_filtered.to_str().unwrap().to_string(),
            ]),
            0
        );
        assert_eq!(std::fs::read_to_string(&out_filtered).unwrap(), "");

        std::fs::remove_file(prefix.with_extension("kmc_pre")).unwrap();
        std::fs::remove_file(prefix.with_extension("kmc_suf")).unwrap();
        std::fs::remove_file(out).unwrap();
        std::fs::remove_file(out_filtered).unwrap();
        std::fs::remove_dir(dir).unwrap();
    }
}
