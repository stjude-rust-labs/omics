# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.2.0 - 12-18-2026

### Changed

* Renamed `VARIANT_SEPARATOR` to `FIELD_SEPARATOR` and `MISSING_NUCLEOTIDE` to
  `MISSING_TOKEN`.
* Raised the minimum supported Rust version to `1.87`
  ([#22](https://github.com/stjude-rust-labs/omics/pull/22)).
* Moved to the Rust 2024 edition and updated dependencies
  ([#23](https://github.com/stjude-rust-labs/omics/pull/23)).
* Expanded the crate documentation to explain the shared string conventions
  and added a runnable example
  ([#29](https://github.com/stjude-rust-labs/omics/pull/29)).

## 0.1.0 - 10-09-2024

### Added

* Added the initial version of `omics-core` crate.
