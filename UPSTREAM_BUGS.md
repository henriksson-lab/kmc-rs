# Upstream bugs

- Format: 1
- Upstream: KMC 3.2.4, commit 142b343d0d9e73802c971390cb76c04c4722780f
- Audited: 2027-01-01, 11 rounds
- Not covered: third-party compression libraries, operating system internals and upstream build scripts

### KMC-B001: Homopolymer compression loses counts across chunks
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/fastq_reader.cpp:474,680,747,813,886 and kmc_core/splitter.cpp:84,145,169,230,251,321
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The raw overlap can represent fewer than k−1 runs. Rust carries compressed runs across parts and avoids cutting them at the internal sequence window.

### KMC-B002: Histogram reads bypass homopolymer compression
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/splitter.cpp:548,577–580
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The estimator consumes uncompressed reads even when counting compressed sequences. Both Rust estimation paths compress first.

### KMC-B003: Multiple database size estimates omit earlier inputs
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/binary_reader.h:374
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Each database replaces the running size estimate used to select histogram sampling. Rust accumulates all sizes.

### KMC-B004: In-memory reads disregard buffer capacity
- Type: memory
- Effect: memory-write
- Trigger: api
- Input: option
- Severity: medium
- Security: possible
- Evidence: read
- Location: kmc_core/mem_disk_file.cpp:90–102
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The memory branch copies the entire container irrespective of the requested extent. Rust limits the copy to the supplied slice and requested extent and retains unread bytes. This is a source review finding only.

### KMC-B005: Output probes alter existing files
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_CLI/kmc.cpp:76–92,282–303
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Opening names for writing and deleting them during validation can destroy existing files even when the job does not produce those outputs. Rust avoids destructive probes.

### KMC-B006: Parameter failures return success
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_CLI/kmc.cpp:434–438
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The driver returns zero for some parameter failures, including an unavailable input list. Rust reports failure.

### KMC-B007: Requested reports can fail silently
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_CLI/kmc.cpp:308–333,441–445
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Statistics and histogram output errors can go unnoticed. Rust checks creation, writes and flushes.

### KMC-B008: Strict-memory totals omit the third stage
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_CLI/kmc.cpp:340,393
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The JSON summary tests the wrong strict-memory setting. Rust includes stage three when enabled.

### KMC-B009: Database validation failure returns success
- Type: error-handling
- Effect: false-success
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/kmc_tools.cpp:655–667
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The tool returns zero on failed validation. Rust returns a failing status.

### KMC-B010: Upper count boundary is excluded
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/check_kmer.h:48,79,268,299
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The lookup rejects counters equal to the selected maximum. Rust uses the inclusive upper bound for KMC and KFF.

### KMC-B011: Wide cutoff truncation
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/check_kmer.h:48,268, kmc_tools/kff_db_reader.h:1218 and kmc_tools/kmc_tools.cpp:308
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Narrowing a wide upper bound can discard matches. Rust retains or clamps the bound to the representable range.

### KMC-B012: Lookup below the first key can underflow
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/check_kmer.h:57–70,279–290
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Subtracting one from a zero unsigned midpoint wraps. The Rust lookup uses half-open ranges.

### KMC-B013: Counter addition wraps before applying the maximum
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/bundle.h:267–268 and kmc_tools/operations.h:50–51
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Rust saturates sums before applying the counter limit.

### KMC-B014: Filter accepts short records at positive fractional thresholds
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/fastq_filter.cpp:119–120
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

A read of length k−1 has no windows. The Rust filter rejects it when the requested fraction is positive.

### KMC-B015: Filter treats parse failure as end of input
- Type: error-handling
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/fastq_filter.cpp:343–375
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

A failed read can silently discard subsequent records. Rust propagates parsing errors.

### KMC-B016: Dump destinations can overwrite database input
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_dump/kmc_dump.cpp:83,95 and kmc_dump_sample/kmc_dump_sample.cpp:80,92
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Both commands truncate the output before opening the database. Rust validates the database and checks file identity before writing.

### KMC-B017: Dump write errors go unreported
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_dump/kmc_dump.cpp:134,137 and kmc_dump_sample/kmc_dump_sample.cpp:124,126
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Both dump programs can report success despite a failed write or close. Rust checks output errors.

### KMC-B018: Filtered listing counts a stale record
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_api/kmc_file.cpp:809–811
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The count loop uses a previous value when ReadNextKmer fails. Rust counts successful records only.

### KMC-B019: Wide counters shift a 32-bit value too far
- Type: portability
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_api/kmc_file.cpp:494,792
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Decoding counters of five or more bytes can shift past the operand width. Rust assembles the counter in a wide integer.

### KMC-B020: Zero-byte prefix involves a full-width shift
- Type: portability
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_api/kmc_file.cpp:353,397
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

When k is divisible by four an empty prefix can cause a shift by 64. Rust handles zero directly.

### KMC-B021: ntHash shifts by a word for an empty remainder
- Type: portability
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHash.hpp:356,389,404–405
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The final shift can be 64 when k is divisible by four. Rust preserves the finished hash in this case.

### KMC-B022: Long input wraps ntHash offsets
- Type: integer
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHash.hpp:399,434
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Eight-bit offsets wrap beyond 255. Rust uses full slice indices.

### KMC-B023: Spaced seed masking loses earlier decisions
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHash.hpp:750–770
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The masking loop overwrites earlier updates and uses a constant rotation. Rust applies all masked positions with their own rotation.

### KMC-B024: Histogram counters wrap
- Type: integer
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHashWrapper.h:319–325
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

A 32-bit counter can wrap to zero. Rust saturates the counter.

### KMC-B025: Bucket averaging overflows before conversion
- Type: integer
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHashWrapper.h:427
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Two large bucket counts can overflow before division. Rust converts before adding.

### KMC-B026: Invalid ring operations change the element count
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/libs/ntHash/ntHashWrapper.h:45–70
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Removing from an empty ring or inserting into a full one changes the stored count. Rust leaves the ring unchanged.

### KMC-B027: CRLF can hide a short quality line
- Type: validation
- Effect: wrong-result
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/fastq_filter.cpp:313–326
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The filter can count a carriage return as the final quality. Rust checks the actual quality length.

### KMC-B028: Tabs in filter headers end a record early
- Type: validation
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/fastq_filter.cpp:195–201,251–257
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Tab-separated descriptions are valid in input headers. Rust ends those lines at CR or LF.

### KMC-B029: Python string conversion assumes writable storage
- Type: memory
- Effect: memory-write
- Trigger: api
- Input: option
- Severity: medium
- Security: possible
- Evidence: read
- Location: py_kmc_api/py_kmc_api.cpp:62 and kmc_api/kmer_api.h:445–448
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The Python binding passes a converted string to an output routine that assumes sufficient writable storage. Rust returns an owned string and never writes through the compatibility overload. Source review only.

### KMC-B030: Filter can silently ignore count limits
- Type: error-handling
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/kmc_tools.cpp:307–308
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

When a setter rejects a requested bound the filter keeps the original database limit. Rust accounts for the intersection of requested and stored counts.

### KMC-B031: Filter can split a CRLF terminator across input chunks
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/fastq_reader.cpp:237–243,265–274
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The next chunk can start with a stray newline after a record ending in a carriage return. Rust treats the pair as one line ending.

### KMC-B032: Stage 2 narrows the minimum cutoff
- Type: integer
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/kmc_runner.h:212, kmc_core/kmc.h:195, kmc_core/params.h:84 and kmc_core/kb_completer.h:98,129,236,274,340
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The 64-bit API minimum is narrowed before filtering. The KMC header has only four bytes for this field. Rust rejects unrepresentable minima before counting.

### KMC-B033: Canonical lookup can miss KFF entries
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/kff_random_access.h:143–152
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Remapping symbols before applying KMC's standard complement rule changes reverse complements for some KFF encodings. Rust accounts for the database encoding on both strands.

### KMC-B034: Reopening a KMC database retains the previous KFF encoding
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_tools/kff_random_access.h:155–158
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

A reused random-access reader can apply the previous KFF symbol mapping to a KMC database. Rust clears the mapping after a successful KMC open.

### KMC-B035: KMC1 reader decodes the high cutoff word from padding
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_api/kmc_file.cpp:299 and kmc_core/kb_completer.h:279–285
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The KMC1 writer pads the strand flag to four bytes. Reading the upper cutoff immediately after the flag can inflate or truncate the reported maximum. Rust reads the field at byte 36.

### KMC-B036: Narrow lookups wrap large counts to zero
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: database
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_api/kmc_file.cpp:374,930,954
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

Converting a large count to 32 bits can report a present key as absent. Rust caps narrow results at the largest 32-bit unsigned count. Full-width lookups and listings preserve the stored value.

### KMC-B037: Database input ignores listing open failure
- Type: error-handling
- Effect: false-success
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: kmc_core/binary_reader.h:248–262
- Upstream: found in 142b343d0d9e; latest checked: 142b343d0d9e (2027-01-01); reported: unknown
- Port: fixed

The binary reader proceeds to metadata and iteration even if opening a listing failed. A database that becomes unavailable after initial inspection can be skipped. Rust reports the database path on open and iteration errors.
