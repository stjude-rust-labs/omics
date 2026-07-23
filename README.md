<p align="center">
  <h1 align="center">
   <code>omics</code>
  </h1>

  <p align="center">
    <a href="https://github.com/stjude-rust-labs/omics/actions/workflows/CI.yml" target="_blank">
      <img alt="CI: Status" src="https://github.com/stjude-rust-labs/omics/actions/workflows/CI.yml/badge.svg" />
    </a>
    <a href="https://crates.io/crates/omics" target="_blank">
      <img alt="crates.io version" src="https://img.shields.io/crates/v/omics">
    </a>
    <img alt="crates.io downloads" src="https://img.shields.io/crates/d/omics">
    <a href="https://github.com/stjude-rust-labs/omics/blob/main/LICENSE-APACHE" target="_blank">
      <img alt="License: Apache 2.0" src="https://img.shields.io/badge/license-Apache 2.0-blue.svg" />
    </a>
    <a href="https://github.com/stjude-rust-labs/omics/blob/main/LICENSE-MIT" target="_blank">
      <img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue.svg" />
    </a>
  </p>

  <p align="center">
    Foundations for the Rust omics ecosystem.
    <br />
    <a href="https://docs.rs/omics"><strong>Explore the docs »</strong></a>
    <br />
    <br />
    <a href="https://github.com/stjude-rust-labs/omics/issues/new?assignees=&title=Descriptive%20Title&labels=enhancement">Request Feature</a>
    ·
    <a href="https://github.com/stjude-rust-labs/omics/issues/new?assignees=&title=Descriptive%20Title&labels=bug">Report Bug</a>
    ·
    ⭐ Consider starring the repo! ⭐
    <br />

  </p>
</p>

> [!WARNING]
>
> **Project Status**: 🔴 Incubating 🔴
>
> This crate is incubating and is not ready to be depended on—either in terms of
> correctness or stability. Certainly this is true for production, though we
> welcome anyone developing a tool to try out some of the more mature crates and
> give feeback. Just beware that the crate may change out from under you, may
> not be feature complete soon (or ever), or anything in-between.

## 🎨 Features

The `omics` crate provides foundational data structures for working with omics data. The
following features are included and are top-level goals of the project.

- **Coordinate systems (`omics::coordinate`)**. Provides multiple genomic coordinate
  systems including both a 0-based, half-open coordinate system (also known as the
  _interbase_ coordinate system) and 1-based, fully-closed coordinate system (also known
  as the _in-base_ or just _base_ coordinate system), plus typed positions, localized
  coordinates, context-free spans, and localized intervals.
- **Sequence alignments (`omics::alignment`).** Validated pairwise alignments with
  deterministic global and local affine-gap alignment over generic symbol slices,
  plus lossless per-operation traversal via `Alignment::steps`; callers can select
  aligned operations with `Step::is_aligned`. No dependency on SAM records, BAM,
  PAF, or chainfile libraries.
- **Biologically relevant molecules (`omics::molecule`).** Representations of molecules
  relevant in omics including smaller compounds (e.g., nucleotides) and larger
  polymers (e.g., DNA, RNA).
- **Variation (`omics::variation`).** Facilities for expressing small sequence
  variants, strandless copy-number variants over half-open regions with typed
  absolute counts and required reference ploidy as part of variant identity,
  and adjacency-defined structural variants. Copy-number canonical strings use
  `copies/ploidy`. Base-2 and base-10 count and variant conversions require a
  nonzero typed ploidy and reject ratios that do not reconstruct an integral
  absolute count. Small variants include single nucleotide variants (SNVs),
  multi-nucleotide variants (MNVs), insertions, deletions, and
  deletion-insertions (delins).

## 🖥️ Development

To bootstrap a development environment, please use the following commands.

```bash
# Clone the repository
git clone git@github.com:stjude-rust-labs/omics.git
cd omics

# Build the crate in release mode
cargo build --release

# List out the examples
cargo run --release --example
```

## 🚧️ Tests

Before submitting any pull requests, please make sure the code passes the following checks (from the
root directory).

```bash
# Run the project's tests.
cargo test --all-features

# Run the tests for the examples.
cargo test --examples --all-features

# Ensure the project doesn't have any linting warnings.
cargo clippy --all-features

# Ensure the project passes `cargo fmt`.
cargo fmt --check

# Ensure the docs build.
cargo doc
```

## 🤝 Contributing

Contributions, issues and feature requests are welcome! Feel free to check [issues
page](https://github.com/stjude-rust-labs/omics/issues).

## 📝 License

This project is licensed as either [Apache 2.0][license-apache] or
[MIT][license-mit] at your discretion. Additionally, please see [the
disclaimer](https://github.com/stjude-rust-labs#disclaimer) that applies to all
crates and command line tools made available by St. Jude Rust Labs.

Copyright © 2024-Present [St. Jude Children's Research Hospital](https://github.com/stjude).

[license-apache]: https://github.com/stjude-rust-labs/omics/blob/main/LICENSE-APACHE
[license-mit]: https://github.com/stjude-rust-labs/omics/blob/main/LICENSE-MIT
