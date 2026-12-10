//! Pairwise sequence alignment, from raw sequences to genomic coordinates.
//!
//! `omics-alignment` computes optimal alignments between two sequences, places
//! them on stranded genomic coordinates, and lets you walk the result one
//! operation at a time with the exact reference and query interval that each
//! operation covers.
//!
//! * **Align anything comparable.** The global and local affine-gap aligners
//!   accept any slice whose elements implement [`Eq`]. Bytes, DNA nucleotides,
//!   amino acids, and your own symbol types all work.
//! * **Fast on bytes.** For byte slices, [`algorithm::simd::global`] and
//!   [`algorithm::simd::local`] run SIMD kernels, NEON on macOS `aarch64` and
//!   AVX2 on Linux `x86_64` processors that support it. They return the same
//!   score, CIGAR, and input ranges as the scalar aligners, and use the scalar
//!   code on other targets or when a score bound does not fit a SIMD lane.
//! * **Reproducible.** Ties between equally good alignments are broken by a
//!   fixed, documented policy. The same inputs always give the same alignment,
//!   whichever backend runs.
//! * **Strand aware.** The reference and the query each carry their own contig
//!   and strand. Walking an alignment follows each strand's direction, so a
//!   query on the negative strand moves toward lower positions.
//! * **Checked once, then infallible.** Building an [`Alignment`] checks up
//!   front that no operation moves a coordinate past the smallest or largest
//!   representable position. Walking it afterward cannot fail. The check does
//!   not know contig lengths, so it does not catch an alignment that runs off
//!   the end of a real sequence.
//! * **Lossless.** [`Alignment::steps`] yields one [`Step`] for every CIGAR
//!   operation, including clips and padding, so nothing in the CIGAR is lost.
//!
//! # From sequences to coordinates
//!
//! This example finds the best local alignment between a reference and a
//! read, places it on the genome, and walks it.
//!
//! ```
//! use omics_alignment::Alignment;
//! use omics_alignment::algorithm::Scoring;
//! use omics_alignment::algorithm::local;
//! use omics_coordinate::interbase::Coordinate;
//! use omics_coordinate::position::Number;
//!
//! // Match +2, mismatch -3, open a gap -2, extend a gap -1.
//! let scoring = Scoring::try_new(2, -3, -2, -1)?;
//!
//! let reference = b"GGACGTTT";
//! let read = b"TTACGA";
//! let outcome = local(reference, read, scoring)?.ok_or("no positive local alignment")?;
//!
//! assert_eq!(outcome.score(), 6);
//! assert_eq!(outcome.cigar().to_string(), "3=");
//! assert_eq!(outcome.reference_range(), &(2..5));
//! assert_eq!(outcome.query_range(), &(2..5));
//!
//! // The reference sequence starts at interbase position 1000 on `chr1`, and
//! // the read starts at position 0. Move each start to where the local
//! // alignment begins.
//! let mut reference_start = "chr1:+:1000".parse::<Coordinate>()?;
//! let mut read_start = "read1:+:0".parse::<Coordinate>()?;
//! let reference_offset = Number::try_from(outcome.reference_range().start)?;
//! let read_offset = Number::try_from(outcome.query_range().start)?;
//! if !reference_start.move_forward(reference_offset) || !read_start.move_forward(read_offset) {
//!     return Err("the alignment starts past the largest position".into());
//! }
//!
//! let alignment = Alignment::try_new(reference_start, read_start, outcome.cigar().clone())?;
//! assert_eq!(alignment.reference_end().to_string(), "chr1:+:1005");
//!
//! let step = alignment.steps().next().unwrap();
//! assert_eq!(step.reference().unwrap().to_string(), "chr1:+:1002-1005");
//! assert_eq!(step.query().unwrap().to_string(), "read1:+:2-5");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Aligning other symbol types
//!
//! The aligners are generic, so the same functions align nucleotides from
//! `omics-molecule` (or any other [`Eq`] type) without converting to bytes.
//! [`global`](algorithm::global) aligns both inputs end to end.
//!
//! ```
//! use omics_alignment::algorithm::Scoring;
//! use omics_alignment::algorithm::global;
//! use omics_molecule::polymer::dna;
//!
//! let reference = "ACGTACGT".parse::<dna::Molecule>()?.into_inner();
//! let query = "ACGACGT".parse::<dna::Molecule>()?.into_inner();
//!
//! let scoring = Scoring::try_new(2, -3, -2, -1)?;
//! let outcome = global(&reference, &query, scoring)?;
//! assert_eq!(outcome.cigar().to_string(), "3=1D4=");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Byte slices can go through [`algorithm::simd::global`] and
//! [`algorithm::simd::local`] instead, which take the same arguments and use a
//! SIMD backend when one applies.
//!
//! # Walking an existing CIGAR
//!
//! Alignments from other tools work too. Parse the CIGAR, give the start of
//! each sequence, and walk the steps. Here the query sits on the negative
//! strand, so its intervals run from position 5 down to 0.
//!
//! ```
//! use omics_alignment::Alignment;
//! use omics_alignment::cigar::Cigar;
//! use omics_coordinate::interbase::Coordinate;
//!
//! let reference_start = "ref:+:0".parse::<Coordinate>()?;
//! let query_start = "query:-:5".parse::<Coordinate>()?;
//! let cigar = "3M1I1M".parse::<Cigar>()?;
//! let alignment = Alignment::try_new(reference_start, query_start, cigar)?;
//!
//! let steps = alignment
//!     .steps()
//!     .map(|step| {
//!         (
//!             step.operation().to_string(),
//!             step.reference().map(|interval| interval.to_string()),
//!             step.query().map(|interval| interval.to_string()),
//!         )
//!     })
//!     .collect::<Vec<_>>();
//!
//! assert_eq!(
//!     steps,
//!     [
//!         (
//!             "3M".into(),
//!             Some("ref:+:0-3".into()),
//!             Some("query:-:5-2".into())
//!         ),
//!         ("1I".into(), None, Some("query:-:2-1".into())),
//!         (
//!             "1M".into(),
//!             Some("ref:+:3-4".into()),
//!             Some("query:-:1-0".into())
//!         ),
//!     ]
//! );
//!
//! // Keep only the operations that pair reference and query symbols.
//! assert_eq!(
//!     alignment.steps().filter(|step| step.is_aligned()).count(),
//!     2
//! );
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # How operations move each sequence
//!
//! Each CIGAR operation advances the reference, the query, both, or neither.
//! A step has an interval only for the sequences that its operation advances.
//!
//! | Operation                         | Reference | Query |
//! | --------------------------------- | --------- | ----- |
//! | `M`, `=`, `X` (aligned)           | yes       | yes   |
//! | `I` (insertion), `S` (soft clip)  | no        | yes   |
//! | `D` (deletion), `N` (skip)        | yes       | no    |
//! | `H` (hard clip), `P` (padding)    | no        | no    |
//!
//! The aligners in [`algorithm`] emit only `=`, `X`, `I`, and `D`, and merge
//! adjacent identical operations into one run. See [`cigar::OperationKind`]
//! for the details of each operation and [`algorithm`] for scoring, the
//! tie-breaking policy, and SIMD dispatch.

pub use alignment::Alignment;
pub use step::Step;

/// Deterministic global and local affine-gap alignment over generic symbol
/// slices.
pub mod algorithm;

/// Validated pairwise alignments with lossless per-operation traversal.
pub mod alignment;

/// The CIGAR model for representing pairwise sequence alignments.
pub mod cigar;

/// Individual lossless alignment steps.
pub mod step;
