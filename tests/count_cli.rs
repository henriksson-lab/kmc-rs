use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

struct TestDirectory(PathBuf);

impl TestDirectory {
    fn new() -> Self {
        let timestamp = SystemTime::now().duration_since(UNIX_EPOCH).unwrap();
        let path = std::env::temp_dir().join(format!(
            "kmc-count-test-{}-{}",
            std::process::id(),
            timestamp.as_nanos()
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for TestDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(binary: &str, args: &[&str], directory: &Path) -> String {
    let output = Command::new(binary)
        .args(args)
        .current_dir(directory)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{binary} {args:?} exited with {}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn count_and_dump(k: u32, format: &str, input: &str) -> (String, String) {
    let directory = TestDirectory::new();
    let directory_path = &directory.0;
    fs::write(directory_path.join("input"), input).unwrap();
    let summary = run(
        env!("CARGO_BIN_EXE_kmc"),
        &[&format!("-k{k}"), "-ci1", "-t2", format, "input", "db", "."],
        directory_path,
    );
    run(
        env!("CARGO_BIN_EXE_kmc_dump"),
        &["db", "counts.txt"],
        directory_path,
    );
    let counts = fs::read_to_string(directory_path.join("counts.txt")).unwrap();
    (summary, counts)
}

#[test]
fn counts_the_upstream_issue_180_palindrome() {
    // KMC/tests/kmc_CLI/data/issue-180/{input.fa,pattern.dump}.
    let (summary, counts) = count_and_dump(5, "-fm", ">palindrome\nAACTGACATGTCAGTT\n");
    assert_eq!(
        counts,
        "AACTG\t2\nACATG\t2\nACTGA\t2\nATGTC\t2\nCTGAC\t2\nTGACA\t2\n"
    );
    assert!(summary.lines().any(|line| {
        line.strip_prefix("   Total no. of k-mers")
            .is_some_and(|stat| stat.split_whitespace().last() == Some("12"))
    }));
}

#[test]
fn counts_canonical_17_mers_across_regular_bins() {
    let input = concat!(
        "@read1\nACGTTGCAAGTCCGTAGAT\n+\nIIIIIIIIIIIIIIIIIII\n",
        "@read2\nATCTACGGACTTGCAACGT\n+\nIIIIIIIIIIIIIIIIIII\n",
        "@read3\nACGTTGCAAGTCCGTAGANCCCCCAGTTAACGGGTTA\n+\n",
        "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n",
    );
    let (summary, counts) = count_and_dump(17, "-fq", input);
    let mut records: Vec<_> = counts.lines().collect();
    records.sort_unstable();
    // Enumerated the valid 17-base windows and took the smaller strand for each.
    assert_eq!(
        records,
        [
            "AACCCGTTAACTGGGGG\t1",
            "ACGTTGCAAGTCCGTAG\t3",
            "ATCTACGGACTTGCAAC\t2",
            "CCCCAGTTAACGGGTTA\t1",
            "CGTTGCAAGTCCGTAGA\t3",
        ]
    );
    assert!(summary.lines().any(|line| {
        line.strip_prefix("   Total no. of k-mers")
            .is_some_and(|stat| stat.split_whitespace().last() == Some("10"))
    }));
}

#[test]
fn prints_a_warning_before_a_later_option_error() {
    let output = Command::new(env!("CARGO_BIN_EXE_kmc"))
        .args(["-j", "-k0", "input.fq", "db", "."])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    assert_eq!(
        output.stderr,
        b"Warning: file name for json summary file missed (-j switch)\n\
          Error: Wrong parameter: k must be from range <1,256>\n"
    );
}

#[test]
fn parallel_readers_merge_counts_across_input_files() {
    let directory = TestDirectory::new();
    let path = &directory.0;
    let read = "@r\nACGTTGCAAGTCCGTAGA\n+\nIIIIIIIIIIIIIIIIII\n";
    for input in ["one.fq", "two.fq", "three.fq", "four.fq"] {
        fs::write(path.join(input), read).unwrap();
    }
    fs::write(
        path.join("reads.txt"),
        "one.fq\ntwo.fq\nthree.fq\nfour.fq\n",
    )
    .unwrap();

    for (k, expected) in [
        (5, "AACGT\t4\nAAGTC\t4\nACGGA\t4\nACTTG\t4\nAGTCC\t4\nCAACG\t4\nCCGTA\t4\nCGGAC\t4\nCGTAG\t4\nCTTGC\t4\nGCAAC\t4\nGTAGA\t4\nTGCAA\t8\n"),
        (17, "ACGTTGCAAGTCCGTAG\t4\nCGTTGCAAGTCCGTAGA\t4\n"),
    ] {
        run(
            env!("CARGO_BIN_EXE_kmc"),
            &[&format!("-k{k}"), "-ci1", "-t4", "-sf2", "-sp2", "@reads.txt", "db", "."],
            path,
        );
        run(
            env!("CARGO_BIN_EXE_kmc_tools"),
            &["-hp", "transform", "db", "dump", "-s", "counts.txt"],
            path,
        );
        assert_eq!(fs::read_to_string(path.join("counts.txt")).unwrap(), expected);
    }
}

#[test]
fn tools_prints_operation_usage_for_an_incompatible_flag() {
    let output = Command::new(env!("CARGO_BIN_EXE_kmc_tools"))
        .args(["transform", "db", "histogram", "-s", "counts.txt"])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(
        output.stderr,
        b"Error: -s parameter allowed only for dump operation\n",
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("kmc_tools transform <input>"));
}

#[test]
fn tools_merges_sorted_kmc2_and_kff_inputs_across_workers() {
    let directory = TestDirectory::new();
    let mut random = 17u64;
    let mut input = String::new();
    for read in 0..1024 {
        input.push_str(&format!(">read-{read}\n"));
        for _ in 0..100 {
            random ^= random << 13;
            random ^= random >> 7;
            random ^= random << 17;
            input.push(char::from(b"ACGT"[(random & 3) as usize]));
        }
        input.push('\n');
    }
    fs::write(directory.0.join("reads.fa"), input).unwrap();
    let counter = env!("CARGO_BIN_EXE_kmc");
    let tools = env!("CARGO_BIN_EXE_kmc_tools");
    run(
        counter,
        &["-k17", "-t2", "-ci1", "-hp", "-fa", "reads.fa", "kmc2", "."],
        &directory.0,
    );
    run(
        counter,
        &[
            "-k17", "-t2", "-ci1", "-hp", "-fa", "-okff", "reads.fa", "reads", ".",
        ],
        &directory.0,
    );

    for input in ["kmc2", "reads.kff"] {
        run(
            tools,
            &["-t1", "-hp", "transform", input, "dump", "-s", "serial.tsv"],
            &directory.0,
        );
        let serial = fs::read(directory.0.join("serial.tsv")).unwrap();
        assert!(serial.iter().filter(|&&byte| byte == b'\n').count() > 65_536);
        for threads in ["-t3", "-t6"] {
            run(
                tools,
                &[
                    threads,
                    "-hp",
                    "transform",
                    input,
                    "dump",
                    "-s",
                    "parallel.tsv",
                ],
                &directory.0,
            );
            assert_eq!(fs::read(directory.0.join("parallel.tsv")).unwrap(), serial);
        }
    }

    assert_eq!(
        run(
            tools,
            &["-t6", "-hp", "compare", "kmc2", "reads.kff"],
            &directory.0
        ),
        "DB Equals\n"
    );

    fs::write(
        directory.0.join("other.fa"),
        format!(">other\n{}\n", "A".repeat(100)),
    )
    .unwrap();
    run(
        counter,
        &[
            "-k17", "-t2", "-ci1", "-hp", "-fa", "other.fa", "other", ".",
        ],
        &directory.0,
    );
    let compared = Command::new(tools)
        .args(["-t8", "-hp", "compare", "kmc2", "other"])
        .current_dir(&directory.0)
        .output()
        .unwrap();
    assert_eq!(compared.status.code(), Some(1));
    assert_eq!(compared.stdout, b"DB Differs\n");

    let prefix = directory.0.join("kmc2.kmc_pre");
    let mut bytes = fs::read(&prefix).unwrap();
    let header_size =
        u32::from_le_bytes(bytes[bytes.len() - 8..bytes.len() - 4].try_into().unwrap());
    let header = bytes.len() - 8 - header_size as usize;
    let signature = u32::from_le_bytes(bytes[header + 16..header + 20].try_into().unwrap());
    let lut_end = header - ((1 << (signature * 2)) + 1) * 4;
    let bad_offset = (12..lut_end - 8)
        .step_by(8)
        .find(|&offset| bytes[offset..offset + 8] == bytes[offset + 8..offset + 16])
        .unwrap();
    let offset = u64::from_le_bytes(bytes[bad_offset..bad_offset + 8].try_into().unwrap());
    bytes[bad_offset..bad_offset + 8].copy_from_slice(&(offset + 1).to_le_bytes());
    fs::write(prefix, bytes).unwrap();
    for sorted in [None, Some("-s")] {
        let malformed = Command::new(tools)
            .args(["-t6", "-hp", "transform", "kmc2", "dump"])
            .args(sorted)
            .arg("malformed.tsv")
            .current_dir(&directory.0)
            .output()
            .unwrap();
        assert_eq!(malformed.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&malformed.stderr).contains("inconsistent offsets"));
    }
}

#[test]
fn rejected_jobs_leave_existing_files_intact() {
    let directory = TestDirectory::new();
    let dir = &directory.0;
    let kmc = env!("CARGO_BIN_EXE_kmc");
    for name in ["db.kmc_pre", "db.kmc_suf", "kmc_test.bin", "input.fa"] {
        fs::write(dir.join(name), ">example\nACGT\n").unwrap();
    }
    for args in [
        vec!["-fa", "missing.fa", "db", "."],
        vec!["-fa", "@missing.list", "db", "."],
        vec!["-fa", "-jinput.fa", "input.fa", "db", "."],
        vec!["-fa", "-e", "input.fa", "input.fa", "."],
        vec!["-fa", "-jdb.kmc_pre", "input.fa", "db", "."],
    ] {
        let result = Command::new(kmc)
            .args(&args)
            .current_dir(dir)
            .output()
            .unwrap();
        assert!(!result.status.success(), "{args:?}");
    }
    for name in ["db.kmc_pre", "db.kmc_suf", "kmc_test.bin", "input.fa"] {
        assert_eq!(fs::read(dir.join(name)).unwrap(), b">example\nACGT\n");
    }
}

#[test]
fn tools_reject_output_collisions_and_incompatible_databases() {
    let directory = TestDirectory::new();
    let dir = &directory.0;
    fs::write(dir.join("in.fa"), ">example\nACGTACGT\n").unwrap();
    for (length, db) in [("-k4", "db4"), ("-k5", "db5")] {
        run(
            env!("CARGO_BIN_EXE_kmc"),
            &[length, "-ci1", "-t1", "-fa", "in.fa", db, "."],
            dir,
        );
    }
    fs::write(dir.join("reads.lst"), "in.fa\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kmc_tools"))
        .args(["filter", "db4", "@reads.lst", "-fa", "reads.lst", "-fa"])
        .current_dir(dir)
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&result.stderr).contains("conflicting output path"));
    assert_eq!(fs::read(dir.join("reads.lst")).unwrap(), b"in.fa\n");
    #[cfg(unix)]
    run(
        env!("CARGO_BIN_EXE_kmc_tools"),
        &["-hp", "transform", "db4", "dump", "/dev/null"],
        dir,
    );
    let before = fs::read(dir.join("db4.kmc_suf")).unwrap();
    for args in [
        vec!["transform", "db4", "dump", "db4.kmc_suf"],
        vec!["transform", "db4", "dump", "out", "histogram", "./out"],
        vec!["compare", "db4", "db5"],
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_kmc_tools"))
            .args(&args)
            .current_dir(dir)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(1), "{args:?}");
    }
    assert_eq!(fs::read(dir.join("db4.kmc_suf")).unwrap(), before);
    assert!(!dir.join("out").exists());
}

#[cfg(unix)]
#[test]
fn invalid_os_arguments_are_reported_without_panicking() {
    use std::os::unix::ffi::OsStrExt;
    for binary in [
        env!("CARGO_BIN_EXE_kmc"),
        env!("CARGO_BIN_EXE_kmc_tools"),
        env!("CARGO_BIN_EXE_kmc_dump"),
        env!("CARGO_BIN_EXE_kmc_dump_sample"),
    ] {
        let result = Command::new(binary)
            .arg(std::ffi::OsStr::from_bytes(&[0xff]))
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&result.stderr).contains("UTF-8"));
    }
}
