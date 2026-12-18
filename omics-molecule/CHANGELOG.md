# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.4.0 - 12-18-2026

### Added

* Added `Sequence::empty`, and implemented `AsRef<[N]>`, `From<Vec<N>>`, and
  owned and borrowed `IntoIterator` for `Sequence<N>`. `Sequence` is now also
  re-exported at the crate root.
* Derived `PartialEq` and `Eq` for the DNA and RNA nucleotide `Error` and
  `ParseError` types, `sequence::ParseError`, `relation::Error`, and
  `substitution::Error`. Derived `Clone`, `Copy`, and `Hash` for `Relation`,
  `Substitution`, `compound::Kind`, and `substitution::Kind`.

### Changed

* **Breaking:** removed `dna::Molecule`, `rna::Molecule`, `dna::Error`, and
  `rna::Error`. Use the new `dna::Sequence` and `rna::Sequence` aliases for
  `Sequence<dna::Nucleotide>` and `Sequence<rna::Nucleotide>` instead.
* **Breaking:** `gc_content` now lives on `dna::Sequence` and `rna::Sequence`
  and returns `Option<f32>`, which is `None` for an empty sequence instead of
  `NaN`.
* **Breaking:** `Sequence` now parses from and displays as its plain
  nucleotide characters. The empty string parses as the empty sequence, an
  empty sequence displays as the empty string, and `.` is rejected as an
  invalid nucleotide. `sequence::ParseError::EmptyToken` was removed. Variant
  strings in `omics-variation` still write an empty allele as `.`.

* Expanded the crate documentation with an overview of the `compound`,
  `polymer`, and `sequence` modules and runnable examples, and fixed a broken
  intra-doc link on `Relation::into_nucleotides`
  ([#29](https://github.com/stjude-rust-labs/omics/pull/29)).

### Crate Updates

- `omics-core`: bumped to v0.2.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-core-v0.2.0))

## 0.3.0 - 11-15-2026

### Added

* Added a generic `Sequence<N>` allele type, the generic sibling of the
  concrete `dna::Molecule` / `rna::Molecule`, with `FromStr` and `TryFrom<&str>`
  parsing (a lone `.` denotes the empty allele)
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* Added a `Complement` trait giving the Watson-Crick complement of the DNA and
  RNA nucleotides, and a `Sequence::reverse_complement` method built on it
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).

### Changed

* Raised the minimum supported Rust version to `1.87`
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16),
  [#22](https://github.com/stjude-rust-labs/omics/pull/22)).
* Moved to the Rust 2024 edition and updated dependencies
  ([#23](https://github.com/stjude-rust-labs/omics/pull/23)).
* **Breaking:** added `Hash` to the `Nucleotide` supertrait bounds, and derived
  `Hash` for the DNA and RNA nucleotides and for `Sequence`
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).

## 0.2.0 - 03-19-2026

### Changed

* Used `thiserror` for better error messages and improved existing error
  messages ([#5](https://github.com/stjude-rust-labs/omics/pull/5)).

## 0.1.0 - 10-09-2024

### Added

* Added the initial version of `omics-molecule` crate.
