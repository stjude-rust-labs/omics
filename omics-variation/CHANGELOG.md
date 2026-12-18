# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.5.0 - 12-18-2026

### Added

* `Breakend::try_new` and the MNV, insertion, deletion, and delins `try_new`
  constructors now accept an existing `Contig`, `Coordinate`, or `Sequence` as
  well as values that convert into them, such as `"seq0"`, `"seq0:+:100"`, and
  `"AT"`. `small::KindError` gains a `From<Infallible>` implementation to
  support this
  ([#26](https://github.com/stjude-rust-labs/omics/pull/26)).
* Added a copy-number tier with strandless regions stored as ascending
  interbase `Span`s, typed absolute `Count` observations, required reference
  `Ploidy` on every `Variant`, canonical `contig:start-end(i):copies/ploidy`
  serialization, reference-relative `Change` classification, and strict
  base-2 and base-10 logarithmic conversions
  ([#20](https://github.com/stjude-rust-labs/omics/pull/20)).
* `small::Variant`, `small::Alteration`, `small::Kind`, `small::VariantInterval`,
  the five typed small variants (`snv`, `mnv`, `insertion`, `deletion`, and
  `delins`), `structural::Kind`, `structural::Locality`, and `structural::Join`
  now derive `Hash`.
* `small::Error`, `small::AlterationError`, `small::KindError`,
  `structural::ParseError`, `structural::adjacency::ParseError`, and
  `structural::breakend::ParseError` now implement `PartialEq` and `Eq`. `small::snv::Error<N>` and
  `small::snv::ParseError<N>` implement them when `<N as FromStr>::Err` does,
  so `Nucleotide` gains no new bounds.

### Changed

* **Breaking:** the crate is now organized into three symmetrical tiers:
  `small`, `structural`, and `copy_number`. Each tier exposes its own
  `Variant` and `Error`.
  * The small-variant `Variant`, `VariantInterval`, and `Error` moved from the
    crate root into `small`. The alteration-specific error formerly named
    `small::Error` is now `small::AlterationError`.
  * `structural::StructuralVariant` is now `structural::Variant`.
  * The crate root re-exports only `SmallVariant`, `StructuralVariant`,
    `CopyNumberVariant`, and `AlleleTokenError`. The `variant` alias for
    `small` and the root re-exports of `Variant`, `VariantInterval`, `Error`,
    `snv`, `mnv`, `insertion`, `deletion`, `delins`, `StructuralKind`, `Join`,
    and `Locality` were removed. Use the paths under `small` and `structural`
    instead.
* **Breaking:** small-variant alleles and adjacency insertions now go through
  one shared allele token codec. `.` still denotes an empty allele or
  insertion and blank fields are still rejected, but the reference, alternate,
  and insertion parse errors now carry the new `AlleleTokenError` instead of
  `omics_molecule::sequence::ParseError`. Build an empty allele with
  `Sequence::empty()` rather than parsing `"."`.

### Crate Updates

- `omics-core`: bumped to v0.2.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-core-v0.2.0))
- `omics-coordinate`: bumped to v0.6.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.6.0))
- `omics-molecule`: bumped to v0.4.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-molecule-v0.4.0))

## 0.4.0 - 11-15-2026

### Added

* Added the `MNV`, insertion, deletion, and delins small-variant kinds
  alongside the existing SNV, backed by a shared `Alteration` core and a new
  `Kind` classification. The top-level `Variant` now parses and dispatches to
  each kind and exposes a parsimony `normalize` method. Each kind exposes a
  `try_new` taking string-like inputs and a `TryFrom<(Coordinate, Alteration)>`
  conversion for pre-built alleles
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* Added `reference_interval` and `alternate_interval` APIs for variant kinds
  whose reference and alternate alleles occupy different coordinate systems or
  spans. `SNV` and `MNV` variants use a single `interval` method because the
  reference and alternate spans are identical
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* Added Criterion benchmarks for qualified variant parsing, rejected
  coordinate-system qualifiers, display, normalization, and interval queries
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* Added a structural-variant tier under the `structural` module, modeling
  oriented `Breakend`s, single novel `Adjacency` junctions carrying an optional
  non-templated insertion, and a `StructuralVariant` event whose `Kind`
  (deletion, insertion, tandem duplication, inversion, translocation, breakend,
  or complex) is derived from breakend geometry rather than stored. The tier
  parses and serializes a compact crate-local string format and ships Criterion
  benchmarks ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).

### Changed

* Raised the minimum supported Rust version to `1.87`
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16),
  [#22](https://github.com/stjude-rust-labs/omics/pull/22)).
* Moved to the Rust 2024 edition and updated dependencies
  ([#23](https://github.com/stjude-rust-labs/omics/pull/23)).
* Moved the small-variant tier into a `small` module. The previous paths remain
  available through re-exports, including `omics_variation::variant`
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).
* Gave the structural `Kind::Translocation` a `Join` payload alongside its
  `Locality`, so a co-linear fusion is distinguished from a fold-back
  (inverted) one, including across contigs
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).
* **Breaking:** renamed the `Variant::SingleNucleotideVariation` enum variant to
  `Variant::Snv` for consistency with the new kind variants (`Mnv`,
  `Insertion`, `Deletion`, `Delins`)
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* **Breaking:** reworked the top-level `Error`: removed `Error::ParseError` in
  favor of `InvalidFormat`, `Coordinate`, `ReferenceSequence`,
  `AlternateSequence`, `Alteration`, `Kind`, and `NormalizeOverflow` variants
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* **Breaking:** replaced `snv::Error::Relation` with `snv::Error::Alteration`
  now that SNVs are built on the shared `Alteration` core
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* **Breaking:** required serialized variant positions to include `(b)` for base
  coordinates or `(i)` for interbase coordinates. `SNV`, `MNV`, deletion, and
  delins records accept only `(b)`, while insertion records accept only `(i)`
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).

### Crate Updates

- `omics-coordinate`: bumped to v0.4.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.4.0))
- `omics-coordinate`: bumped to v0.5.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.5.0))
- `omics-molecule`: bumped to v0.3.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-molecule-v0.3.0))

## 0.3.0 - 03-19-2026

### Changed

* Used `thiserror` for better error messages and improved existing error
  messages ([#5](https://github.com/stjude-rust-labs/omics/pull/5)).

### Crate Updates

- `omics-coordinate`: bumped to v0.3.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.3.0))
- `omics-molecule`: bumped to v0.2.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-molecule-v0.2.0))

## 0.2.0 - 01-03-2025

### Crate Updates

- `omics-coordinate`: bumped to v0.2.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-coordinate-v0.2.0))

## 0.1.0 - 10-09-2024

### Added

- Added the initial version of `omics-variation` crate.
