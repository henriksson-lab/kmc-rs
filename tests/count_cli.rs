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
