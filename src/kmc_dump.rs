#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_dump` from `kmc_dump.cpp.json`.

#[cfg(feature = "cli")]
use std::io::{BufWriter, Write};

#[cfg(feature = "cli")]
use crate::kmc_api;
#[cfg(feature = "cli")]
use crate::kmc_cli::{parse_compact_args, CompactOption, CompactOptions, CompactValue};

pub const KMC_VER: &str = "3.2.4";
pub const KMC_DATE: &str = "2024-02-09";

#[doc = "Original class: CNumericConversions (KMC/kmc_dump/nc_utils.h:20)"]
#[derive(Clone, Debug, Default)]
pub struct cnumeric_conversions {}

#[doc = "Original struct: CNumericConversions::_si (KMC/kmc_dump/nc_utils.h:24)"]
#[derive(Clone, Debug)]
pub struct si {
    digits: Vec<[u8; 5]>,
    pow_of_10: [f64; 30],
}

impl Default for si {
    fn default() -> Self {
        Self::new()
    }
}

impl si {
    #[doc = "Original function: CNumericConversions::_si::_si (KMC/kmc_dump/nc_utils.h:25)"]
    fn new() -> Self {
        let digits = (0..100_000)
            .map(|mut value| {
                let mut digits = [0; 5];
                for digit in digits.iter_mut().rev() {
                    *digit = b'0' + (value % 10) as u8;
                    value /= 10;
                }
                digits
            })
            .collect();
        let mut pow_of_10 = [1.0; 30];
        for i in 1..pow_of_10.len() {
            pow_of_10[i] = pow_of_10[i - 1] * 10.0;
        }
        Self { digits, pow_of_10 }
    }

    fn get() -> &'static Self {
        static TABLES: std::sync::OnceLock<si> = std::sync::OnceLock::new();
        TABLES.get_or_init(si::new)
    }
}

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

    pub fn int2_pchar(val: u64) -> String {
        let mut bytes = [0; 20];
        let len = Self::int2_pchar_into(val, &mut bytes);
        std::str::from_utf8(&bytes[..len]).unwrap().to_owned()
    }

    #[doc = "Original function: CNumericConversions::Int2PChar (KMC/kmc_dump/nc_utils.h:57)"]
    pub(crate) fn int2_pchar_into(mut val: u64, out: &mut [u8]) -> usize {
        const GROUP_BASE: u64 = 100_000;
        let table = &si::get().digits;
        if val < GROUP_BASE {
            let digits = Self::n_digits(val);
            out[..digits].copy_from_slice(&table[val as usize][5 - digits..]);
            return digits;
        }

        let mut groups = [0; 3];
        let mut group_count = 0;
        while val >= GROUP_BASE {
            groups[group_count] = (val % GROUP_BASE) as usize;
            group_count += 1;
            val /= GROUP_BASE;
        }
        let leading = Self::n_digits(val);
        out[..leading].copy_from_slice(&table[val as usize][5 - leading..]);
        let mut end = leading;
        for &group in groups[..group_count].iter().rev() {
            out[end..end + 5].copy_from_slice(&table[group]);
            end += 5;
        }
        end
    }

    #[doc = "Original function: CNumericConversions::Double2PChar (KMC/kmc_dump/nc_utils.h:101)"]
    pub fn double2_pchar(mut val: f64, prec: usize) -> String {
        let pow10 = si::get()
            .pow_of_10
            .get(prec)
            .copied()
            .unwrap_or_else(|| 10f64.powf(prec as f64));
        val += 0.5 / pow10;
        let int_part = val.trunc() as u32;
        let mut fract_part = val.fract();
        let mut out = Self::int2_pchar(u64::from(int_part));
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

pub(crate) struct DumpArguments {
    pub input_file_name: String,
    pub output_file_name: String,
    pub min_count_to_set: u32,
    pub max_count_to_set: u32,
}

#[cfg(feature = "cli")]
pub(crate) fn parse_dump_args(argv: &[String]) -> Option<DumpArguments> {
    const OPTIONS: CompactOptions = &[("-ci", CompactOption::Int), ("-cx", CompactOption::Int)];
    let matches = parse_compact_args("kmc_dump", argv, OPTIONS, &["input", "output"]).ok()?;
    let count = |name| match matches
        .get_many::<CompactValue>(name)
        .and_then(|mut values| values.next_back())
    {
        Some(CompactValue::Int(value)) => *value as u32,
        _ => 0,
    };
    Some(DumpArguments {
        input_file_name: matches.get_one::<String>("input")?.clone(),
        output_file_name: matches.get_one::<String>("output")?.clone(),
        min_count_to_set: count("ci"),
        max_count_to_set: count("cx"),
    })
}

#[doc = "Original function: main (KMC/kmc_dump/kmc_dump.cpp:36)"]
#[cfg(feature = "cli")]
pub fn main(argv: &[String]) -> i32 {
    if argv.len() == 1 || help_or_version(argv) {
        return i32::from(
            std::io::stdout()
                .lock()
                .write_all(print_info().as_bytes())
                .is_err(),
        );
    }

    let Some(DumpArguments {
        input_file_name,
        output_file_name,
        min_count_to_set,
        max_count_to_set,
    }) = parse_dump_args(argv)
    else {
        let _ = std::io::stdout().lock().write_all(print_info().as_bytes());
        return 1;
    };

    let mut kmer_data_base = kmc_api::ckmcfile_ckmcfile();
    if !kmc_api::ckmcfile_open_for_listing(&mut kmer_data_base, &input_file_name) {
        let _ = std::io::stdout().lock().write_all(print_info().as_bytes());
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

    use std::path::Path;
    if kmc_api::check_output_paths(
        &[
            Path::new(&kmer_data_base.pre_path),
            Path::new(&kmer_data_base.suf_path),
        ],
        &[Path::new(&output_file_name)],
    )
    .is_err()
    {
        return 1;
    }
    let mut out = match std::fs::File::create(output_file_name) {
        Ok(file) => BufWriter::with_capacity(1 << 24, file),
        Err(_) => {
            let _ = std::io::stdout().lock().write_all(print_info().as_bytes());
            return 1;
        }
    };

    let mut kmer_object = kmc_api::ckmer_api_ckmer_api(kmer_length);
    let mut line = [0u8; 1024];
    let mut counter = 0u64;
    let kmer_length = kmer_length as usize;
    loop {
        match kmc_api::ckmcfile_read_next_listing_record::<false>(
            &mut kmer_data_base,
            &mut kmer_object,
            &mut counter,
        ) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => return 1,
        }
        kmc_api::ckmer_api_to_string_2d1564fd(&kmer_object, &mut line);
        line[kmer_length] = b'\t';
        let count_pos = kmer_length + 1;
        let end =
            count_pos + cnumeric_conversions::int2_pchar_into(counter, &mut line[count_pos..]);
        line[end] = b'\n';
        if out.write_all(&line[..=end]).is_err() {
            return 1;
        }
    }
    if out.flush().is_err() {
        return 1;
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

    #[cfg(feature = "cli")]
    #[test]
    fn compact_dump_cutoffs_keep_the_last_occurrence_before_paths() {
        let argv = [
            "kmc_dump",
            "-unrecognized",
            "-ci5",
            "-cx4294967299suffix",
            "-ci",
            "database",
            "-output",
            "-ci100",
        ]
        .map(str::to_string);
        let args = parse_dump_args(&argv).unwrap();
        assert_eq!(args.input_file_name, "database");
        assert_eq!(args.output_file_name, "-output");
        assert_eq!(args.min_count_to_set, 0);
        assert_eq!(args.max_count_to_set, 3);
    }

    #[cfg(feature = "cli")]
    #[test]
    fn main_matches_initial_argument_gate() {
        assert_eq!(main(&["kmc_dump".to_string()]), 0);
        assert_eq!(main(&["kmc_dump".to_string(), "--version".to_string()]), 0);
        assert_eq!(main(&["kmc_dump".to_string(), "-ci2".to_string()]), 1);
        let out = std::env::temp_dir().join(format!("kmc_dump_invalid_{}", std::process::id()));
        std::fs::write(&out, b"sentinel").unwrap();
        assert_eq!(
            main(&[
                "kmc_dump".to_string(),
                "-ci2".to_string(),
                "-cx9".to_string(),
                "db".to_string(),
                out.to_string_lossy().to_string()
            ]),
            1
        );
        assert_eq!(std::fs::read(&out).unwrap(), b"sentinel");
        std::fs::remove_file(out).unwrap();
    }

    #[cfg(feature = "cli")]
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

        let alias = dir.join("alias");
        let suffix = prefix.with_extension("kmc_suf");
        let original = std::fs::read(&suffix).unwrap();
        std::fs::hard_link(&suffix, &alias).unwrap();
        assert_eq!(
            main(&[
                "kmc_dump".into(),
                prefix.display().to_string(),
                alias.display().to_string()
            ]),
            1
        );
        assert_eq!(std::fs::read(&suffix).unwrap(), original);
        std::fs::remove_file(alias).unwrap();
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
