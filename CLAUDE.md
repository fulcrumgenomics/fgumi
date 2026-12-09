# CLAUDE.md

## Project Overview

fgumi is a high-performance Rust CLI tool for UMI (Unique Molecular Identifier) processing in sequencing data. It provides extraction, grouping, correction, and consensus calling functionality.

## Build and Test Commands

```bash
# Build
cargo build --release

# Run all tests (recommended - uses nextest)
cargo ci-test

# Run tests with test-utils feature
cargo t

# Check formatting
cargo ci-fmt

# Run linting
cargo ci-lint

# Run all CI checks
cargo ci-test && cargo ci-fmt && cargo ci-lint

# Run a single test
cargo nextest run test_name

# Run benchmarks
cargo bench
```

## Features

- `compare` - Enable compare subcommand (developer tools)
- `simulate` - Enable simulate command for test data generation
- `profile-adjacency` - Enable profiling output for adjacency UMI assigner
- `cram` - Opt-in CRAM input and output through a vendored, patched htslib (`crates/fgumi-htslib`); off by default, and compiling it requires a C toolchain. The reference is `fgumi --reference <fa>` (before the subcommand) or the subcommand's own `--ref`/`-r` (the two must agree), else `FGUMI_REFERENCE`, else htslib's own lookup (`REF_PATH`/`REF_CACHE`, plus `@SQ UR:` for input); output with no reference is written reference-free. A CRAM round trip is not lossless at the record level (regenerated `MD`/`NM`, reordered aux tags, no MAPQ/CIGAR on unmapped records), and CRAM output bytes differ run to run, so tests compare decoded records. User-facing detail is in `docs/src/index.md` ("CRAM Support").
- `aligner-bwa-mem3` - Opt-in in-process bwa-mem3 aligner for `runall` (`--aligner::preset bwa-mem3-inproc`); off by default, and compiling it requires a C++17 toolchain (see `Cargo.toml`'s `bwa-mem3-rs` dependency)

Build with features: `cargo build --release --features compare,simulate`

## Code Architecture

- `src/main.rs` - CLI entry point; clap `Subcommand` enum routing to each command's `Command::execute`
- `src/lib/` - the `fgumi_lib` library crate
  - `commands/` - one module per subcommand (extract, correct, fastq, zipper, sort, merge, group, dedup, simplex, duplex, codec, filter, realign, clip, duplex-metrics, simplex-metrics, review, downsample, copy-umi, retag, runall; compare and simulate are feature-gated); `command.rs` holds the `Command` trait
  - `pipeline/` - command pipelines built on the typed-step runtime: `chains/` (chain builder, per-command chains in `chains/commands/`) and `steps/` (source, parse, group, align, sort, bgzf, sink, ...)
  - `consensus/`, `umi/`, `sam/` - thin re-exports of the `fgumi-consensus`, `fgumi-umi` and `fgumi-sam` crates
  - `termination.rs` - signal handling (see below)
- `crates/` - workspace crates (each has a crate-level `//!` doc)
  - `fgumi-pipeline-core` - typed-step pipeline runtime: steps, queues, reorder, scheduler, fused single-thread driver
  - `fgumi-pipeline-io` - BAM pipeline I/O steps, including the sort's phase-1 front, spill and merge steps (`src/sort/`)
  - `fgumi-sort` - sort engine components: keys, radix sorts, arenas, spill format, merge driver
  - `fgumi-bam-io`, `fgumi-bgzf`, `fgumi-raw-bam` - BAM I/O factories, BGZF blocks, raw byte-level BAM records
  - `fgumi-consensus`, `fgumi-umi`, `fgumi-sam` - consensus callers, UMI assigners, SAM/BAM record utilities and clipping
  - `fgumi-dna`, `fgumi-tag`, `fgumi-metrics`, `fgumi-fmt` - 2-bit DNA, validated SAM tags, metric types and TSV writer, formatting
  - `fgumi-simd-fastq` - SIMD FASTQ lexer and parser
  - `fgumi-htslib` - vendored htslib CRAM codec (feature `cram`)
  - `fgumi-cli-common`, `fgumi-cli-macros` - shared CLI types and the option re-exposure proc macro
  - `xtask` - doc generation and repo checks (`cargo ci-tag-literals`, `cargo ci-publish-order`)
- `tests/integration/` - integration tests; `benches/` - criterion benchmarks; `docs/` - developer docs and the mdBook user guide (`docs/src/`)

The sort's invariants are listed in the crate docs of `fgumi-sort` (`crates/fgumi-sort/src/lib.rs`) and of `fgumi-pipeline-io`'s sort module (`crates/fgumi-pipeline-io/src/sort/mod.rs`).

## Development Practices

### Pre-commit Hooks
Install with `./scripts/install-hooks.sh`. Runs `cargo ci-fmt`, `cargo ci-lint`,
`cargo ci-tag-literals`, and `cargo ci-publish-order` before commits.

To include tests: `FGUMI_PRECOMMIT_TEST=1 git commit`

### Commit Messages
Use conventional commits format: `<type>[(scope)][!]: <description>`

Types: `feat`, `fix`, `build`, `chore`, `ci`, `config`, `docs`, `example`, `perf`, `refactor`, `style`, `test`

### Changelog

Do not edit `CHANGELOG.md` (or any crate's `CHANGELOG.md`) in a PR. release-plz generates
the changelogs from conventional commit messages via git-cliff (`cliff.toml`) when it opens
the release PR. Hand-written `[Unreleased]` entries conflict across concurrent PRs and are
duplicated below the generated section at release.

The squash-commit subject is the changelog line, so write it for users; commit bodies are not
rendered. For a breaking change, add a `!` after the type/scope and end the message with a
one-paragraph `BREAKING CHANGE:` footer; its text is rendered under the entry as the
migration note. Do not start a wrapped footer line with a token followed by `:` or ` #`
(e.g. `` `Foo::bar` `` or `--x::y`): git-cliff parses it as a new footer and truncates the note.

### Branch Naming
`<issue-number>/<user>/<type>-<description>` (e.g., `42/jdidion/fix-fibonacci-calculation`)

### Testing
- Unit tests alongside source in `src/` and each crate's `src/`
- Integration tests in `tests/integration/`
- `criterion` for benchmarks in `benches/`

### Profiling
Start with `tricorder`, then the in-tree sort phase timer (`RUST_LOG=info FGUMI_PIPELINE_STATS=1 fgumi sort ...`), then `perf` on Linux. See "Profiling" in `docs/DEVELOPING.md`, including the macOS `samply` pitfalls.

## Rust Version

Minimum supported and pinned build version: 1.95.0 (edition 2024).

fgumi supports exactly the Rust it is developed and tested on: `rust-version`
in `Cargo.toml` (the published MSRV) is kept identical to the `channel` in
`rust-toolchain.toml`, and CI's `msrv-lockstep` job fails if they drift. When
raising the toolchain, bump `rust-version` in the same change and adopt any
idioms the newer compiler unlocks (e.g. let-chains) rather than suppressing the
clippy lints that flag them.

## Signal Handling

`main` calls `fgumi_lib::termination::install()`, which turns SIGINT, SIGTERM
and SIGHUP into cancellation (`src/lib/termination.rs`; user-facing behaviour
in `docs/src/guide/troubleshooting.md`). Two rules keep it working:

- Scope rule. Code that creates state needing cleanup on interruption (a
  spawned process, temp directories, a staged output) opens a
  `termination::scope()` before creating it, declared so it drops after
  that state, and attaches a cancel target (`Scope::on_cancel`) or polls
  `termination::check()`. `build_for`/`build_merge` (attaching the pipeline's
  `CancelHandle`), `StagedSortOutput`, `merge` and `review` do. With no scope
  open, a signal kills fgumi at once, as it would without the handler. Call
  `termination::check()?` before creating (truncating) or publishing a
  user-visible output while a scope is open (the chain build does so before
  `add_sink` and the rejects files; staged outputs before `persist`), and end
  a scope once nothing it covers needs cleanup, so a later signal is not
  accepted for work that will never notice it.
- Signal-thread invariant. After accepting a request the `fgumi-signal`
  thread only sleeps, reads signal-hook's pipe, takes the coordinator's leaf
  mutex and stores atomics: no logging, joins or cancel targets (those run on
  a one-shot thread), so a blocked stderr or wedged worker cannot disable the
  second-signal and watchdog escape hatches.

## Unsafe Code

Every workspace crate root is `#![deny(unsafe_code)]` except `fgumi-htslib`
(the CRAM FFI crate, whose invariants are in its crate docs). A new `unsafe`
site needs a targeted `#[allow(unsafe_code)]` and a `// SAFETY:` comment
stating an invariant that actually holds, and must be approved in review.
List the existing sites with `rg 'allow\(unsafe_code\)'`.

The optional `aligner-bwa-mem3` feature links `bwa-mem3-sys`/`bwa-mem3-rs`,
which carry their own `unsafe` outside this workspace; fgumi's crates add none
for it.
