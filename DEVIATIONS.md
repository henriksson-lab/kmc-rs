# Intentional deviations

- Format: 1
- Upstream: KMC 3.2.4, commit 142b343d0d9e73802c971390cb76c04c4722780f
- Audited: 2027-01-01, 11 rounds
- Not covered: third-party compression libraries, operating system internals and upstream build scripts

### KMC-D001: Parallel ordering
- Reason: determinism
- Output: order
- Upstream: Worker scheduling can change KMC2 bin order.
- Here: The Rust workers also use a different queue implementation. Compare sorted listings or use database comparison.

### KMC-D002: BAM framing
- Reason: portability
- Output: none
- Upstream: Requires an empty terminal BGZF block and limits some headers and records to one part.
- Here: Accepts a missing terminal marker and reassembles split headers and records with bounds checks.

### KMC-D003: Worker and expression limits
- Reason: safety
- Output: none
- Upstream: Resource requirements depend on user-supplied counts and expression depth.
- Here: Rejects requests for more than 1024 workers and bounds complex tool expressions at 128 operands or nested groups.

### KMC-D004: Strict memory workers
- Reason: performance
- Output: none
- Upstream: C++ uses a dedicated pool and queue lifecycle.
- Here: Rust scopes the workers and uses owned buffers. See the counting pipeline notes.

### KMC-D005: Malformed API requests
- Reason: api
- Output: none
- Upstream: Low-level functions accept raw pointers and lengths.
- Here: Rust uses bounded slices. Invalid calls return errors, false or zero where the public signature permits.

### KMC-D006: CLI diagnostics
- Reason: portability
- Output: formatting
- Upstream: Hand-written argument parsing and native status messages.
- Here: Clap handles the Rust executables. Error details and progress messages can differ.

### KMC-D007: Compact test headers
- Reason: portability
- Output: numeric
- Upstream: The tools reader assumes a padded strand flag followed by a high cutoff word.
- Here: The Rust readers also recognize compact fixture headers. They interpret an unpadded KMC1 high word at offset 33 and omit an absent KMC2 high word.

### KMC-D008: Width of tool counters
- Reason: precision
- Output: none
- Upstream: The tools parser accepts positive counter widths even for operations that use 32-bit storage.
- Here: KMC1 info and filtering support counters up to eight bytes. Tool operations that store counts in 32 bits reject widths over four bytes to prevent silent truncation. For full-width listing use the database API.
