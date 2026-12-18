# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.2.0 - 12-18-2026

### Added

* Added `Outcome::into_alignment`, which places an alignment outcome on
  stranded genomic coordinates by advancing each origin by its input range
  start in strand traversal order, and the typed `PlacementError` it returns.
* Derived `Hash` for `Alignment`, `Cigar`, `Step`, `Scoring`, and `Outcome`.

### Changed

* Simplified the crate and `algorithm` documentation examples to place
  outcomes with `Outcome::into_alignment`.

* Rewrote the crate documentation to lead with what the crate offers, with
  examples that compute a local alignment and place it on genomic
  coordinates, align nucleotides directly, and walk a negative-strand CIGAR
  step by step
  ([#29](https://github.com/stjude-rust-labs/omics/pull/29)).
* Updated the nucleotide alignment example to use `dna::Sequence`.

### Crate Updates

- `omics-coordinate`: bumped to v0.6.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.6.0))
- `omics-molecule`: bumped to v0.4.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-molecule-v0.4.0))

## 0.1.0 - 11-15-2026

### Added

* Added exact-parity SIMD dispatch for byte-slice global and local affine-gap
  alignment with Apple Silicon NEON and Linux `x86_64` AVX2 wavefront kernels.
  Dispatch logs the selected backend (`debug`, once per process) and each
  call's lane width and scalar fallbacks (`trace`) through `tracing`.
* Added the initial version of the `omics-alignment` crate, including a complete
  checked CIGAR model with `OperationKind`, `Operation`, and `Cigar` types supporting
  `FromStr`, `Display`, and aggregate length validation
  ([#18](https://github.com/stjude-rust-labs/omics/pull/18)).
* Added `Alignment`, which eagerly validates that a starting reference coordinate,
  a starting query coordinate, and a `Cigar` form a traversal that stays within
  representable bounds; `Alignment::steps` yields one `Step` per CIGAR operation
  losslessly, and `Step::is_aligned` supports filtering to aligned operations
  (`M`, `=`, `X`) without discarding operation boundaries
  ([#18](https://github.com/stjude-rust-labs/omics/pull/18)).
* Added generic global and local affine-gap alignment with deterministic canonical
  CIGAR output using `=`, `X`, `I`, and `D`, plus returned half-open local input
  ranges that place each result on the original sequences
  ([#19](https://github.com/stjude-rust-labs/omics/pull/19)).

### Changed

* Raised the minimum supported Rust version to `1.87`
  ([#22](https://github.com/stjude-rust-labs/omics/pull/22)).
* Moved to the Rust 2024 edition and updated dependencies
  ([#23](https://github.com/stjude-rust-labs/omics/pull/23)).
