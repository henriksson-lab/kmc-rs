#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `kmc_cli` from `kmc_cli.cpp.json`.

use crate::kmc_core::{
    runner_run_stage1, runner_run_stage2, runner_runner, stage1_params,
    stage1_params_set_canonical_kmers, stage1_params_set_estimate_histogram_cfg,
    stage1_params_set_homopolymer_compressed, stage1_params_set_input_file_type,
    stage1_params_set_input_files, stage1_params_set_kmer_len, stage1_params_set_max_ram_gb,
    stage1_params_set_nbins, stage1_params_set_nreaders, stage1_params_set_nsplitters,
    stage1_params_set_nthreads, stage1_params_set_percent_progress_observer,
    stage1_params_set_progress_observer, stage1_params_set_ram_only_mode,
    stage1_params_set_signature_len, stage1_params_set_tmp_path, stage1_params_set_verbose_logger,
    stage1_results, stage2_params, stage2_params_set_counter_max, stage2_params_set_cutoff_max,
    stage2_params_set_cutoff_min, stage2_params_set_max_ram_gb, stage2_params_set_nthreads,
    stage2_params_set_output_file_name, stage2_params_set_output_file_type,
    stage2_params_set_strict_memory_mode, stage2_params_set_strict_memory_nmergers,
    stage2_params_set_strict_memory_nsorting_threads_per_sorters,
    stage2_params_set_strict_memory_nuncompactors, stage2_params_set_without_output,
    stage2_results, EstimateHistogramCfg, InputFileType, OutputFileType,
};
use std::fs::{remove_file, File};
use std::io::{self, BufRead, Write};
use std::path::Path;

#[doc = "Original struct: CLIParams (KMC/kmc_CLI/kmc.cpp:11)"]
#[derive(Clone, Debug, Default)]
pub struct cliparams {
    pub json_summary_file_name: String,
    pub estimated_histogram_file_name: String,
    pub warnings: Vec<String>,
    pub errors: Vec<String>,
}

#[doc = "Original struct: Params (KMC/kmc_CLI/kmc.cpp:17)"]
#[derive(Clone, Debug, Default)]
pub struct params {
    pub stage1_params: stage1_params,
    pub stage2_params: stage2_params,
    pub cli_params: cliparams,
}

#[doc = "Original function: usage (KMC/kmc_CLI/kmc.cpp:25)"]
pub fn usage() -> String {
    concat!(
        "K-Mer Counter (KMC) ver. 3.2.4 (2024-02-09)\n",
        "Usage:\n kmc [options] <input_file_name> <output_file_name> <working_directory>\n",
        " kmc [options] <@input_file_names> <output_file_name> <working_directory>\n",
        "Parameters:\n",
        "  input_file_name - single file in specified (-f switch) format (gziped or not)\n",
        "  @input_file_names - file name with list of input files in specified (-f switch) format (gziped or not)\n",
        "Options:\n",
        "  -v - verbose mode (shows all parameter settings); default: false\n",
        "  -k<len> - k-mer length (k from 1 to 256; default: 25)\n",
        "  -m<size> - max amount of RAM in GB (from 1 to 1024); default: 12\n",
        "  -sm - use strict memory mode (memory limit from -m<n> switch will not be exceeded)\n",
        "  -hc - count homopolymer compressed k-mers (approximate and experimental)\n",
        "  -p<par> - signature length (5, 6, 7, 8, 9, 10, 11); default: 9\n",
        "  -f<a/q/m/bam/kmc> - input in FASTA format (-fa), FASTQ format (-fq), multi FASTA (-fm) or BAM (-fbam) or KMC (-fkmc); default: FASTQ\n",
        "  -ci<value> - exclude k-mers occurring less than <value> times (default: 2)\n",
        "  -cs<value> - maximal value of a counter (default: 255)\n",
        "  -cx<value> - exclude k-mers occurring more of than <value> times (default: 1e9)\n",
        "  -b - turn off transformation of k-mers into canonical form\n",
        "  -r - turn on RAM-only mode \n",
        "  -n<value> - number of bins \n",
        "  -t<value> - total number of threads (default: no. of CPU cores)\n",
        "  -sf<value> - number of FASTQ reading threads\n",
        "  -sp<value> - number of splitting threads\n",
        "  -sr<value> - number of threads for 2nd stage\n",
        "  -j<file_name> - file name with execution summary in JSON format\n",
        "  -w - without output\n",
        "  -o<kmc/kff> - output in KMC of KFF format; default: KMC\n",
        "  -hp - hide percentage progress (default: false)\n",
        "  -e - only estimate histogram of k-mers occurrences instead of exact k-mer counting\n",
        "  --opt-out-size - optimize output database size (may increase running time)\n",
        "Example:\n",
        "kmc -k27 -m24 NA19238.fastq NA.res /data/kmc_tmp_dir/\n",
        "kmc -k27 -m24 @files.lst NA.res /data/kmc_tmp_dir/\n"
    )
    .to_string()
}

#[doc = "Original function: help_or_version (KMC/kmc_CLI/kmc.cpp:64)"]
pub fn help_or_version(argv: &[String]) -> bool {
    for arg in argv.iter().skip(1) {
        if arg == "--version" || arg == "--help" {
            return true;
        }
    }
    false
}

#[doc = "Original function: CanCreateFile (KMC/kmc_CLI/kmc.cpp:76)"]
pub fn can_create_file(path: &str) -> bool {
    match File::create(path) {
        Ok(_) => {
            let _ = remove_file(path);
            true
        }
        Err(_) => false,
    }
}

#[doc = "Original function: CanCreateFileInPath (KMC/kmc_CLI/kmc.cpp:86)"]
pub fn can_create_file_in_path(path: &str) -> bool {
    let file_name = if path.ends_with('\\') || path.ends_with('/') {
        format!("{path}kmc_test.bin")
    } else {
        format!("{path}/kmc_test.bin")
    };
    can_create_file(&file_name)
}

#[doc = "Original function: parse_parameters (KMC/kmc_CLI/kmc.cpp:96)"]
pub fn parse_parameters(argv: &[String], params: &mut params) -> Result<bool, String> {
    let argc = argv.len();
    let mut i = 1;
    let mut was_sm = false;
    let mut was_r = false;
    let mut was_e = false;
    let mut was_opt_out_size = false;

    if argc < 4 {
        return Ok(false);
    }

    while i < argc {
        let arg = &argv[i];
        if !arg.starts_with('-') {
            break;
        }

        if arg.starts_with("-t") {
            let value = &arg[2..];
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
            let n_threads =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_nthreads(&mut params.stage1_params, n_threads);
            stage2_params_set_nthreads(&mut params.stage2_params, n_threads)?;
        } else if arg.starts_with("-k") {
            let value = &arg[2..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_kmer_len(&mut params.stage1_params, parsed)?;
        } else if arg.starts_with("-m") {
            let value = &arg[2..];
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
            let tmp = if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                0
            } else {
                value[start..end].parse::<i64>().unwrap_or(0) as u32
            };
            stage1_params_set_max_ram_gb(&mut params.stage1_params, tmp)?;
            stage2_params_set_max_ram_gb(&mut params.stage2_params, tmp)?;
        } else if arg.starts_with("-ci") {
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u64
                };
            stage2_params_set_cutoff_min(&mut params.stage2_params, parsed);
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    match value[start..end].parse::<i64>() {
                        Ok(parsed) => parsed as u64,
                        Err(_) if bytes[start] == b'-' => i64::MIN as u64,
                        Err(_) => i64::MAX as u64,
                    }
                };
            stage2_params_set_cutoff_max(&mut params.stage2_params, parsed);
        } else if arg.starts_with("-cs") {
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    match value[start..end].parse::<i64>() {
                        Ok(parsed) => parsed as u64,
                        Err(_) if bytes[start] == b'-' => i64::MIN as u64,
                        Err(_) => i64::MAX as u64,
                    }
                };
            stage2_params_set_counter_max(&mut params.stage2_params, parsed);
        } else if arg.starts_with("-p") {
            let value = &arg[2..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_signature_len(&mut params.stage1_params, parsed)?;
        } else if arg.starts_with("-o") {
            if arg[2..].starts_with("kff") {
                stage2_params_set_output_file_type(&mut params.stage2_params, OutputFileType::Kff);
            } else if arg[2..].starts_with("kmc") {
                stage2_params_set_output_file_type(&mut params.stage2_params, OutputFileType::Kmc);
            } else {
                return Err(format!(
                    "Error: unsupported output type: {arg} (use -okff or -okmc)\n"
                ));
            }
        } else if arg.starts_with("-fa") {
            stage1_params_set_input_file_type(&mut params.stage1_params, InputFileType::Fasta);
        } else if arg.starts_with("-fq") {
            stage1_params_set_input_file_type(&mut params.stage1_params, InputFileType::Fastq);
        } else if arg.starts_with("-fm") {
            stage1_params_set_input_file_type(
                &mut params.stage1_params,
                InputFileType::MultilineFasta,
            );
        } else if arg.starts_with("-fbam") {
            stage1_params_set_input_file_type(&mut params.stage1_params, InputFileType::Bam);
        } else if arg.starts_with("-fkmc") {
            stage1_params_set_input_file_type(&mut params.stage1_params, InputFileType::Kmc);
        } else if arg.starts_with("-v") {
            stage1_params_set_verbose_logger(&mut params.stage1_params);
        } else if arg.starts_with("-sm") && arg.len() == 3 {
            was_sm = true;
            stage2_params_set_strict_memory_mode(&mut params.stage2_params, true);
        } else if arg.starts_with("-hp") && arg.len() == 3 {
            stage1_params_set_percent_progress_observer(&mut params.stage1_params);
            stage1_params_set_progress_observer(&mut params.stage1_params);
        } else if arg.starts_with("-hc") && arg.len() == 3 {
            stage1_params_set_homopolymer_compressed(&mut params.stage1_params, true);
        } else if arg.starts_with("-r") {
            stage1_params_set_ram_only_mode(&mut params.stage1_params, true);
            was_r = true;
        } else if arg.starts_with("-b") {
            stage1_params_set_canonical_kmers(&mut params.stage1_params, false);
        } else if arg.starts_with("-sf") {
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_nreaders(&mut params.stage1_params, parsed)?;
        } else if arg.starts_with("-sp") {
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_nsplitters(&mut params.stage1_params, parsed)?;
        } else if arg.starts_with("-sr") {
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage2_params_set_nthreads(&mut params.stage2_params, parsed)?;
        } else if arg.starts_with("-n") {
            let value = &arg[2..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage1_params_set_nbins(&mut params.stage1_params, parsed)?;
        } else if arg.starts_with("-j") {
            params.cli_params.json_summary_file_name = arg[2..].to_string();
            if params.cli_params.json_summary_file_name.is_empty() {
                params.cli_params.warnings.push(
                    "Warning: file name for json summary file missed (-j switch)\n".to_string(),
                );
            }
        } else if arg.starts_with("-e") {
            was_e = true;
            stage1_params_set_estimate_histogram_cfg(
                &mut params.stage1_params,
                EstimateHistogramCfg::OnlyEstimate,
            );
        } else if arg == "--opt-out-size" {
            was_opt_out_size = true;
            if params.stage1_params.estimate_histogram_cfg != EstimateHistogramCfg::OnlyEstimate {
                stage1_params_set_estimate_histogram_cfg(
                    &mut params.stage1_params,
                    EstimateHistogramCfg::EstimateAndCountKmers,
                );
            }
        } else if arg.starts_with("-w") {
            stage2_params_set_without_output(&mut params.stage2_params, true);
        }

        if arg.starts_with("-smso") {
            let value = &arg[5..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage2_params_set_strict_memory_nsorting_threads_per_sorters(
                &mut params.stage2_params,
                parsed,
            )?;
        }
        if arg.starts_with("-smun") {
            let value = &arg[5..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage2_params_set_strict_memory_nuncompactors(&mut params.stage2_params, parsed)?;
        }
        if arg.starts_with("-smme") {
            let value = &arg[5..];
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
            let parsed =
                if end == start || (end == start + 1 && matches!(bytes[start], b'+' | b'-')) {
                    0
                } else {
                    value[start..end].parse::<i64>().unwrap_or(0) as u32
                };
            stage2_params_set_strict_memory_nmergers(&mut params.stage2_params, parsed)?;
        }

        i += 1;
    }

    if argc - i < 3 {
        return Ok(false);
    }

    let input_file_name = argv[i].clone();
    i += 1;
    if params.stage1_params.estimate_histogram_cfg == EstimateHistogramCfg::OnlyEstimate {
        params.cli_params.estimated_histogram_file_name = argv[i].clone();
    } else {
        stage2_params_set_output_file_name(&mut params.stage2_params, argv[i].clone());
    }
    i += 1;
    stage1_params_set_tmp_path(&mut params.stage1_params, argv[i].clone());

    let mut input_file_names = Vec::new();
    if !input_file_name.starts_with('@') {
        input_file_names.push(input_file_name);
    } else {
        let list_file_name = &input_file_name[1..];
        let file = match File::open(list_file_name) {
            Ok(file) => file,
            Err(_) => {
                params
                    .cli_params
                    .errors
                    .push(format!("Error: No {list_file_name} file\n"));
                return Ok(false);
            }
        };
        for line in io::BufReader::new(file).lines() {
            let line = line.map_err(|err| err.to_string())?;
            if !line.is_empty() {
                input_file_names.push(line);
            }
        }
        if input_file_names.len() > 1 {
            let mut mt = [0u32; 624];
            mt[0] = 5489;
            for idx in 1..mt.len() {
                mt[idx] = 1812433253u32
                    .wrapping_mul(mt[idx - 1] ^ (mt[idx - 1] >> 30))
                    .wrapping_add(idx as u32);
            }
            let mut mt_idx = mt.len();
            let mut next_u32 = || -> u32 {
                if mt_idx >= mt.len() {
                    for kk in 0..mt.len() {
                        let y = (mt[kk] & 0x8000_0000) | (mt[(kk + 1) % mt.len()] & 0x7fff_ffff);
                        mt[kk] = mt[(kk + 397) % mt.len()]
                            ^ (y >> 1)
                            ^ if (y & 1) != 0 { 0x9908_b0df } else { 0 };
                    }
                    mt_idx = 0;
                }
                let mut y = mt[mt_idx];
                mt_idx += 1;
                y ^= y >> 11;
                y ^= (y << 7) & 0x9d2c_5680;
                y ^= (y << 15) & 0xefc6_0000;
                y ^= y >> 18;
                y
            };
            let mut uniform = |a: u64, b: u64| -> u64 {
                let range = (b - a + 1) as u32;
                let mut product = u64::from(next_u32()) * u64::from(range);
                let mut low = product as u32;
                if low < range {
                    let threshold = 0u32.wrapping_sub(range) % range;
                    while low < threshold {
                        product = u64::from(next_u32()) * u64::from(range);
                        low = product as u32;
                    }
                }
                a + (product >> 32)
            };
            let urange = input_file_names.len() as u64;
            if u64::from(u32::MAX) / urange >= urange {
                let mut idx = 1usize;
                if (urange % 2) == 0 {
                    let pos = uniform(0, 1) as usize;
                    input_file_names.swap(idx, pos);
                    idx += 1;
                }
                while idx != input_file_names.len() {
                    let swap_range = idx as u64 + 1;
                    let x = uniform(0, swap_range * (swap_range + 1) - 1);
                    input_file_names.swap(idx, (x / (swap_range + 1)) as usize);
                    idx += 1;
                    input_file_names.swap(idx, (x % (swap_range + 1)) as usize);
                    idx += 1;
                }
            } else {
                for idx in 1..input_file_names.len() {
                    let pos = uniform(0, idx as u64) as usize;
                    input_file_names.swap(idx, pos);
                }
            }
        }
    }
    stage1_params_set_input_files(&mut params.stage1_params, input_file_names);

    if was_e && was_opt_out_size {
        params
            .cli_params
            .warnings
            .push("Warning: --opt-out-size is ignored because -e was used\n".to_string());
    }
    if was_sm && was_r {
        params
            .cli_params
            .errors
            .push("Error: -sm can not be used with -r\n".to_string());
        return Ok(false);
    }

    if !params.stage2_params.without_output {
        let pre_file_name = format!("{}.kmc_pre", params.stage2_params.output_file_name);
        let suff_file_name = format!("{}.kmc_suf", params.stage2_params.output_file_name);
        if !can_create_file(&pre_file_name) {
            params
                .cli_params
                .errors
                .push(format!("Error: Cannot create file: {pre_file_name}\n"));
            return Ok(false);
        }
        if !can_create_file(&suff_file_name) {
            params
                .cli_params
                .errors
                .push(format!("Error: Cannot create file: {suff_file_name}\n"));
            return Ok(false);
        }
    }
    if !can_create_file_in_path(&params.stage1_params.tmp_path) {
        params.cli_params.errors.push(format!(
            "Error: Cannot create file in specified working directory: {}\n",
            params.stage1_params.tmp_path
        ));
        return Ok(false);
    }

    Ok(true)
}

#[doc = "Original function: save_estimated_histogram (KMC/kmc_CLI/kmc.cpp:308)"]
pub fn save_estimated_histogram(
    file_name: &str,
    estimated_histogram: &[u64],
) -> io::Result<Option<String>> {
    if file_name.is_empty() {
        return Ok(None);
    }

    let mut out = match File::create(Path::new(file_name)) {
        Ok(out) => out,
        Err(_) => {
            return Ok(Some(format!(
                "Warning: Cannot open file {file_name} to store estimated histogram"
            )));
        }
    };
    for i in 1..estimated_histogram.len() {
        let _ = writeln!(out, "{}\t{}", i, estimated_histogram[i]);
    }
    Ok(None)
}

#[doc = "Original function: save_stats_in_json_file (KMC/kmc_CLI/kmc.cpp:323)"]
pub fn save_stats_in_json_file(
    params: &params,
    stage1_results: &stage1_results,
    stage2_results: &stage2_results,
) -> io::Result<Option<String>> {
    if params.cli_params.json_summary_file_name.is_empty() {
        return Ok(None);
    }

    let mut stats = match File::create(&params.cli_params.json_summary_file_name) {
        Ok(stats) => stats,
        Err(_) => {
            return Ok(Some(format!(
                "Warning: Cannot open file {} to store summary of execution in JSON format",
                params.cli_params.json_summary_file_name
            )));
        }
    };
    let time1 = stage1_results.time;
    let time2 = stage2_results.time;
    let time3 = stage2_results.time_strict_mem;
    let display_strict_mem_stats =
        params.stage2_params.strict_memory_mode && stage1_results.was_small_kopt_used;

    writeln!(stats, "{{")?;
    writeln!(stats, "\t\"1st_stage\": \"{time1}s\",")?;
    writeln!(stats, "\t\"2nd_stage\": \"{time2}s\",")?;
    if display_strict_mem_stats {
        writeln!(stats, "\t\"3rd_stage\": \"{time3}s\",")?;
        writeln!(stats, "\t\"Total\": \"{}s\",", time1 + time2 + time3)?;
    } else {
        writeln!(stats, "\t\"Total\": \"{}s\",", time1 + time2)?;
    }

    if display_strict_mem_stats {
        writeln!(
            stats,
            "\t\"Tmp_size\": \"{}MB\",",
            stage1_results.tmp_size / 1_000_000
        )?;
        writeln!(
            stats,
            "\t\"Tmp_size_strict_memory\": \"{}MB\",",
            stage2_results.tmp_size_strict_memory / 1_000_000
        )?;
        writeln!(
            stats,
            "\t\"Tmp_total\": \"{}MB\",",
            stage2_results.max_disk_usage / 1_000_000
        )?;
    } else {
        writeln!(
            stats,
            "\t\"Tmp_size\": \"{}MB\",",
            stage1_results.tmp_size / 1_000_000
        )?;
    }

    writeln!(stats, "\t\"Stats\": {{")?;
    writeln!(
        stats,
        "\t\t\"#k-mers_below_min_threshold\": {},",
        stage2_results.n_below_cutoff_min
    )?;
    writeln!(
        stats,
        "\t\t\"#k-mers_above_max_threshold\": {},",
        stage2_results.n_above_cutoff_max
    )?;
    writeln!(
        stats,
        "\t\t\"#Unique_k-mers\": {},",
        stage2_results.n_unique_kmers
    )?;
    writeln!(
        stats,
        "\t\t\"#Unique_counted_k-mers\": {},",
        stage2_results
            .n_unique_kmers
            .wrapping_sub(stage2_results.n_below_cutoff_min)
            .wrapping_sub(stage2_results.n_above_cutoff_max)
    )?;
    writeln!(
        stats,
        "\t\t\"#Total no. of k-mers\": {},",
        stage2_results.n_total_kmers
    )?;
    if params.stage1_params.input_file_type != InputFileType::MultilineFasta {
        writeln!(
            stats,
            "\t\t\"#Total_reads\": {},",
            stage1_results.n_seqences
        )?;
    } else {
        writeln!(
            stats,
            "\t\t\"#Total_sequences\": {},",
            stage1_results.n_seqences
        )?;
    }
    writeln!(
        stats,
        "\t\t\"#Total_super-k-mers\": {}",
        stage1_results.n_total_super_kmers
    )?;
    writeln!(stats, "\t}}")?;
    writeln!(stats, "}}")?;
    Ok(None)
}

#[doc = "Original function: print_summary (KMC/kmc_CLI/kmc.cpp:382)"]
pub fn print_summary(
    params: &params,
    stage1_results: &stage1_results,
    stage2_results: &stage2_results,
) -> String {
    let mut out = String::new();
    out.push_str(&format!("1st stage: {}s\n", stage1_results.time));
    out.push_str(&format!("2nd stage: {}s\n", stage2_results.time));

    let display_strict_mem_stats =
        params.stage2_params.strict_memory_mode && !stage1_results.was_small_kopt_used;
    if display_strict_mem_stats {
        out.push_str(&format!("3rd stage: {}s\n", stage2_results.time_strict_mem));
        out.push_str(&format!(
            "Total    : {}s\n",
            stage1_results.time + stage2_results.time + stage2_results.time_strict_mem
        ));
    } else {
        out.push_str(&format!(
            "Total    : {}s\n",
            stage1_results.time + stage2_results.time
        ));
    }

    if display_strict_mem_stats {
        out.push_str(&format!(
            "Tmp size : {}MB\n",
            stage1_results.tmp_size / 1_000_000
        ));
        out.push_str(&format!(
            "Tmp size strict memory : {}MB\n",
            stage2_results.tmp_size_strict_memory / 1_000_000
        ));
        out.push_str(&format!(
            "Tmp total: {}MB\n",
            stage2_results.max_disk_usage / 1_000_000
        ));
    } else {
        out.push_str(&format!(
            "Tmp size : {}MB\n",
            stage1_results.tmp_size / 1_000_000
        ));
    }

    out.push_str("\nStats:\n");
    out.push_str(&format!(
        "   No. of k-mers below min. threshold : {:>12}\n",
        stage2_results.n_below_cutoff_min
    ));
    out.push_str(&format!(
        "   No. of k-mers above max. threshold : {:>12}\n",
        stage2_results.n_above_cutoff_max
    ));
    out.push_str(&format!(
        "   No. of unique k-mers               : {:>12}\n",
        stage2_results.n_unique_kmers
    ));
    out.push_str(&format!(
        "   No. of unique counted k-mers       : {:>12}\n",
        stage2_results
            .n_unique_kmers
            .wrapping_sub(stage2_results.n_below_cutoff_min)
            .wrapping_sub(stage2_results.n_above_cutoff_max)
    ));
    out.push_str(&format!(
        "   Total no. of k-mers                : {:>12}\n",
        stage2_results.n_total_kmers
    ));
    if params.stage1_params.input_file_type != InputFileType::MultilineFasta {
        out.push_str(&format!(
            "   Total no. of reads                 : {:>12}\n",
            stage1_results.n_seqences
        ));
    } else {
        out.push_str(&format!(
            "   Total no. of sequences             : {:>12}\n",
            stage1_results.n_seqences
        ));
    }
    out.push_str(&format!(
        "   Total no. of super-k-mers          : {:>12}\n",
        stage1_results.n_total_super_kmers
    ));
    out
}

#[doc = "Original function: main (KMC/kmc_CLI/kmc.cpp:424)"]
pub fn main(argv: &[String]) -> i32 {
    if argv.len() == 1 || help_or_version(argv) {
        print!("{}", usage());
        return 0;
    }

    let mut params = params::default();
    match parse_parameters(argv, &mut params) {
        Ok(false) => {
            for warning in &params.cli_params.warnings {
                eprint!("{warning}");
            }
            for error in &params.cli_params.errors {
                eprint!("{error}");
            }
            print!("{}", usage());
            0
        }
        Ok(true) => {
            for warning in &params.cli_params.warnings {
                eprint!("{warning}");
            }
            let mut runner = runner_runner();
            let stage1_results = match runner_run_stage1(&mut runner, &params.stage1_params) {
                Ok(results) => results,
                Err(_) => return 1,
            };
            if let Ok(Some(warning)) = save_estimated_histogram(
                &params.cli_params.estimated_histogram_file_name,
                &stage1_results.estimated_histogram,
            ) {
                eprint!("{warning}");
            }
            let stage2_results = match runner_run_stage2(&runner, &params.stage2_params) {
                Ok(results) => results,
                Err(_) => return 1,
            };
            print!(
                "{}",
                print_summary(&params, &stage1_results, &stage2_results)
            );
            if let Ok(Some(warning)) =
                save_stats_in_json_file(&params, &stage1_results, &stage2_results)
            {
                eprint!("{warning}");
            }
            0
        }
        Err(err) => {
            eprint!("{err}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn help_or_version_matches_original_argument_scan() {
        assert!(!help_or_version(&["kmc".to_string()]));
        assert!(help_or_version(&[
            "kmc".to_string(),
            "-k21".to_string(),
            "--help".to_string()
        ]));
        assert!(help_or_version(&[
            "kmc".to_string(),
            "--version".to_string(),
            "input.fq".to_string()
        ]));
        assert!(!help_or_version(&[
            "kmc".to_string(),
            "version".to_string(),
            "help".to_string()
        ]));
    }

    #[test]
    fn usage_matches_key_upstream_lines() {
        let text = usage();
        assert!(text.starts_with("K-Mer Counter (KMC) ver. 3.2.4 (2024-02-09)\nUsage:\n"));
        assert!(text.contains("  -k<len> - k-mer length (k from 1 to 256; default: 25)\n"));
        assert!(text.contains("  -o<kmc/kff> - output in KMC of KFF format; default: KMC\n"));
        assert!(text.ends_with(
            "kmc -k27 -m24 NA19238.fastq NA.res /data/kmc_tmp_dir/\n\
kmc -k27 -m24 @files.lst NA.res /data/kmc_tmp_dir/\n"
        ));
    }

    #[test]
    fn file_creation_checks_create_and_remove_probe_files() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_cli_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        let file = dir.join("probe.bin");
        assert!(can_create_file(file.to_str().unwrap()));
        assert!(!file.exists());

        assert!(can_create_file_in_path(dir.to_str().unwrap()));
        assert!(!dir.join("kmc_test.bin").exists());

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn save_estimated_histogram_skips_zero_bucket() {
        let file =
            std::env::temp_dir().join(format!("kmc_rs_histogram_{}.txt", std::process::id()));

        assert_eq!(
            save_estimated_histogram(file.to_str().unwrap(), &[99, 4, 0, 7]).unwrap(),
            None
        );
        let content = std::fs::read_to_string(&file).unwrap();
        assert_eq!(content, "1\t4\n2\t0\n3\t7\n");
        std::fs::remove_file(file).unwrap();

        assert_eq!(save_estimated_histogram("", &[1, 2, 3]).unwrap(), None);
    }

    #[test]
    fn save_estimated_histogram_reports_open_warning() {
        let dir = std::env::temp_dir().join(format!(
            "kmc_rs_histogram_open_warning_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();

        assert_eq!(
            save_estimated_histogram(dir.to_str().unwrap(), &[99, 4]).unwrap(),
            Some(format!(
                "Warning: Cannot open file {} to store estimated histogram",
                dir.to_string_lossy()
            ))
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_sets_counting_mode_fields() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_parse_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("out");
        let argv = vec![
            "kmc".to_string(),
            "-k \t+31tail".to_string(),
            "-m \t+16tail".to_string(),
            "-t \t4tail".to_string(),
            "-ci \t+3tail".to_string(),
            "-cx \t99tail".to_string(),
            "-cs \t7tail".to_string(),
            "-p \t10tail".to_string(),
            "-fa".to_string(),
            "-v".to_string(),
            "-hp".to_string(),
            "-b".to_string(),
            "-r".to_string(),
            "-n \t128tail".to_string(),
            "-sf \t+2tail".to_string(),
            "-sp \t3tail".to_string(),
            "-sr \t5tail".to_string(),
            "-jsummary.json".to_string(),
            "input.fq".to_string(),
            out.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];

        let mut parsed = params::default();
        assert!(parse_parameters(&argv, &mut parsed).unwrap());
        assert_eq!(parsed.stage1_params.input_files, ["input.fq"]);
        assert_eq!(parsed.stage1_params.tmp_path, dir.to_str().unwrap());
        assert_eq!(parsed.stage1_params.kmer_len, 31);
        assert_eq!(parsed.stage1_params.max_ram_gb, 16);
        assert_eq!(parsed.stage1_params.n_threads, 4);
        assert_eq!(parsed.stage1_params.signature_len, 10);
        assert_eq!(
            parsed.stage1_params.input_file_type,
            crate::kmc_core::InputFileType::Fasta
        );
        assert!(!parsed.stage1_params.canonical_kmers);
        assert!(parsed.stage1_params.verbose_logger_set);
        assert!(parsed.stage1_params.percent_progress_observer_set);
        assert!(parsed.stage1_params.progress_observer_set);
        assert!(parsed.stage1_params.ram_only_mode);
        assert_eq!(parsed.stage1_params.n_bins, 128);
        assert_eq!(parsed.stage1_params.n_readers, 2);
        assert_eq!(parsed.stage1_params.n_splitters, 3);
        assert_eq!(parsed.stage2_params.cutoff_min, 3);
        assert_eq!(parsed.stage2_params.cutoff_max, 99);
        assert_eq!(parsed.stage2_params.counter_max, 7);
        assert_eq!(parsed.stage2_params.n_threads, 5);
        assert_eq!(parsed.stage2_params.output_file_name, out.to_str().unwrap());
        assert_eq!(parsed.cli_params.json_summary_file_name, "summary.json");
        assert_eq!(parsed.cli_params.estimated_histogram_file_name, "");

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_vl_matches_non_develop_build_verbose_option() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_parse_vl_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("out");
        let argv = vec![
            "kmc".to_string(),
            "-vl".to_string(),
            "input.fq".to_string(),
            out.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];

        let mut parsed = params::default();
        assert!(parse_parameters(&argv, &mut parsed).unwrap());
        assert!(parsed.stage1_params.verbose_logger_set);
        assert!(!parsed.stage1_params.develop_verbose);

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_strict_memory_numeric_options_match_atoi_prefixes() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_parse_strict_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("out");
        let argv = vec![
            "kmc".to_string(),
            "-sm".to_string(),
            "-smso \t+2tail".to_string(),
            "-smun \t3tail".to_string(),
            "-smme \t4tail".to_string(),
            "input.fq".to_string(),
            out.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];

        let mut parsed = params::default();
        assert!(parse_parameters(&argv, &mut parsed).unwrap());
        assert!(parsed.stage2_params.strict_memory_mode);
        assert_eq!(
            parsed
                .stage2_params
                .strict_memory_nsorting_threads_per_sorters,
            2
        );
        assert_eq!(parsed.stage2_params.strict_memory_nuncompactors, 3);
        assert_eq!(parsed.stage2_params.strict_memory_nmergers, 4);

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_atoll_overflow_saturates_for_cutoff_and_counter() {
        let dir = std::env::temp_dir().join(format!(
            "kmc_rs_parse_atoll_overflow_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("out");
        let argv = vec![
            "kmc".to_string(),
            "-cx999999999999999999999999999999tail".to_string(),
            "-cs-999999999999999999999999999999tail".to_string(),
            "input.fq".to_string(),
            out.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];

        let mut parsed = params::default();
        assert!(parse_parameters(&argv, &mut parsed).unwrap());
        assert_eq!(parsed.stage2_params.cutoff_max, i64::MAX as u64);
        assert_eq!(parsed.stage2_params.counter_max, i64::MIN as u64);

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_handles_estimate_mode_and_input_list() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_parse_list_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let list = dir.join("inputs.lst");
        std::fs::write(&list, "a.fq\n\nb.fq\nc.fq\nd.fq\ne.fq\n").unwrap();
        let hist = dir.join("hist.txt");

        let argv = vec![
            "kmc".to_string(),
            "-e".to_string(),
            "--opt-out-size".to_string(),
            "-w".to_string(),
            format!("@{}", list.to_str().unwrap()),
            hist.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];

        let mut parsed = params::default();
        assert!(parse_parameters(&argv, &mut parsed).unwrap());
        assert_eq!(
            parsed.stage1_params.estimate_histogram_cfg,
            crate::kmc_core::EstimateHistogramCfg::OnlyEstimate
        );
        assert_eq!(
            parsed.stage1_params.input_files,
            ["d.fq", "c.fq", "e.fq", "a.fq", "b.fq"]
        );
        assert_eq!(
            parsed.cli_params.estimated_histogram_file_name,
            hist.to_str().unwrap()
        );
        assert_eq!(parsed.stage2_params.output_file_name, "");
        assert!(parsed.stage2_params.without_output);
        assert_eq!(
            parsed.cli_params.warnings,
            ["Warning: --opt-out-size is ignored because -e was used\n"]
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn parse_parameters_rejects_missing_args_and_strict_memory_ram_only_conflict() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_parse_reject_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("out");

        let mut parsed = params::default();
        assert!(!parse_parameters(&["kmc".to_string()], &mut parsed).unwrap());

        let argv = vec![
            "kmc".to_string(),
            "-sm".to_string(),
            "-r".to_string(),
            "input.fq".to_string(),
            out.to_str().unwrap().to_string(),
            dir.to_str().unwrap().to_string(),
        ];
        assert!(!parse_parameters(&argv, &mut parsed).unwrap());
        assert_eq!(
            parsed.cli_params.errors,
            ["Error: -sm can not be used with -r\n"]
        );

        let mut missing_list = params::default();
        let missing_list_path = dir.join("missing.lst");
        let argv = vec![
            "kmc".to_string(),
            "-w".to_string(),
            format!("@{}", missing_list_path.to_string_lossy()),
            out.to_string_lossy().to_string(),
            dir.to_string_lossy().to_string(),
        ];
        assert!(!parse_parameters(&argv, &mut missing_list).unwrap());
        assert_eq!(
            missing_list.cli_params.errors,
            [format!(
                "Error: No {} file\n",
                missing_list_path.to_string_lossy()
            )]
        );

        let mut empty_json = params::default();
        let argv = vec![
            "kmc".to_string(),
            "-j".to_string(),
            "-w".to_string(),
            "input.fq".to_string(),
            out.to_string_lossy().to_string(),
            dir.to_string_lossy().to_string(),
        ];
        assert!(parse_parameters(&argv, &mut empty_json).unwrap());
        assert_eq!(
            empty_json.cli_params.warnings,
            ["Warning: file name for json summary file missed (-j switch)\n"]
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn save_stats_and_print_summary_match_upstream_fields() {
        let dir = std::env::temp_dir().join(format!("kmc_rs_stats_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stats_file = dir.join("summary.json");

        let mut p = params::default();
        p.cli_params.json_summary_file_name = stats_file.to_str().unwrap().to_string();
        p.stage2_params.strict_memory_mode = true;

        let s1 = stage1_results {
            time: 1.5,
            n_seqences: 42,
            was_small_kopt_used: false,
            n_total_super_kmers: 9,
            tmp_size: 2_500_000,
            estimated_histogram: Vec::new(),
        };
        let s2 = stage2_results {
            time: 2.25,
            time_strict_mem: 3.0,
            tmp_size_strict_memory: 4_000_000,
            max_disk_usage: 7_000_000,
            n_below_cutoff_min: 2,
            n_above_cutoff_max: 3,
            n_total_kmers: 100,
            n_unique_kmers: 50,
        };

        assert_eq!(save_stats_in_json_file(&p, &s1, &s2).unwrap(), None);
        let json = std::fs::read_to_string(&stats_file).unwrap();
        assert!(json.contains("\t\"1st_stage\": \"1.5s\","));
        assert!(json.contains("\t\"2nd_stage\": \"2.25s\","));
        assert!(json.contains("\t\"Total\": \"3.75s\","));
        assert!(json.contains("\t\"Tmp_size\": \"2MB\","));
        assert!(json.contains("\t\t\"#Unique_counted_k-mers\": 45,"));
        assert!(json.contains("\t\t\"#Total_reads\": 42,"));

        let summary = print_summary(&p, &s1, &s2);
        assert!(summary.contains("1st stage: 1.5s\n"));
        assert!(summary.contains("2nd stage: 2.25s\n"));
        assert!(summary.contains("3rd stage: 3s\n"));
        assert!(summary.contains("Total    : 6.75s\n"));
        assert!(summary.contains("Tmp size strict memory : 4MB\n"));
        assert!(summary.contains("   No. of unique counted k-mers       :           45\n"));
        assert!(summary.contains("   Total no. of reads                 :           42\n"));

        p.stage1_params.input_file_type = crate::kmc_core::InputFileType::MultilineFasta;
        let summary = print_summary(&p, &s1, &s2);
        assert!(summary.contains("   Total no. of sequences             :           42\n"));

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn save_stats_skips_empty_summary_file_name() {
        let p = params::default();
        assert_eq!(
            save_stats_in_json_file(&p, &stage1_results::default(), &stage2_results::default())
                .unwrap(),
            None
        );
    }

    #[test]
    fn save_stats_reports_open_warning() {
        let dir =
            std::env::temp_dir().join(format!("kmc_rs_stats_open_warning_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut p = params::default();
        p.cli_params.json_summary_file_name = dir.to_string_lossy().to_string();

        assert_eq!(
            save_stats_in_json_file(&p, &stage1_results::default(), &stage2_results::default())
                .unwrap(),
            Some(format!(
                "Warning: Cannot open file {} to store summary of execution in JSON format",
                dir.to_string_lossy()
            ))
        );

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn main_matches_initial_gate_and_runner_shell() {
        assert_eq!(main(&["kmc".to_string()]), 0);
        assert_eq!(
            main(&[
                "kmc".to_string(),
                "--help".to_string(),
                "ignored".to_string()
            ]),
            0
        );

        let dir = std::env::temp_dir().join(format!("kmc_rs_main_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("reads.fq");
        std::fs::write(&input, b"@r1\nACGT\n+\n!!!!\n").unwrap();
        let out = dir.join("out");
        assert_eq!(
            main(&[
                "kmc".to_string(),
                "-k21".to_string(),
                input.to_string_lossy().to_string(),
                out.to_string_lossy().to_string(),
                dir.to_string_lossy().to_string(),
            ]),
            0
        );
        assert_eq!(
            main(&[
                "kmc".to_string(),
                "-k999".to_string(),
                input.to_string_lossy().to_string(),
                out.to_string_lossy().to_string(),
                dir.to_string_lossy().to_string(),
            ]),
            1
        );
        std::fs::remove_dir_all(dir).unwrap();
    }
}
