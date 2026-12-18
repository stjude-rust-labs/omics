//! Foundations for omics analysis in Rust.
//!
//! `omics` is the umbrella crate for the Rust omics ecosystem. It gathers a
//! family of focused component crates behind one dependency. Each component
//! is re-exported as a module of this crate and is switched on by a Cargo
//! feature of the same name. No component is enabled by default, so you only
//! compile what you use.
//!
//! <div class="warning">
//!
//! This project is incubating. Its APIs are not yet stable and may change
//! between releases, so it is not ready for production use.
//!
//! </div>
//!
//! # Getting started
//!
//! Add `omics` to your project and enable the components you need.
//!
//! ```bash
//! cargo add omics --features coordinate,variation
//! ```
//!
//! Each enabled component then appears as a module of this crate. For
//! example, the `coordinate` feature exposes [`omics::coordinate`].
//!
//! # Features
//!
//! | Feature      | Module                | Also enables             |
//! | ------------ | --------------------- | ------------------------ |
//! | `coordinate` | [`omics::coordinate`] |                          |
//! | `molecule`   | [`omics::molecule`]   |                          |
//! | `variation`  | [`omics::variation`]  | `coordinate`, `molecule` |
//! | `alignment`  | [`omics::alignment`]  | `coordinate`             |
//! | `core`       | [`omics::core`]       |                          |
//!
//! A component that builds on another component turns that feature on for
//! you. Variants are described with coordinates and nucleotides, so
//! `variation` enables `coordinate` and `molecule`. Alignments are placed with
//! coordinates, so `alignment` enables `coordinate`.
//!
//! One more feature changes behavior rather than adding a module. The
//! `position-u64` feature widens [`position::Number`] from `u32` to `u64`. Turn
//! it on when a single contig can be longer than `u32::MAX` positions. It
//! applies to every enabled component that uses positions. It does not expose
//! any module by itself, so pair it with `coordinate` or a component that
//! enables `coordinate`. The documentation on docs.rs is built with every
//! feature enabled, so it shows `u64` positions.
//!
//! # Components
//!
//! Every module of this crate is the full public API of one component crate.
//! For example, [`omics::coordinate`] is the `omics-coordinate` crate. The
//! examples inside a module's documentation are written against the component
//! crate, so they import from paths such as `omics_coordinate::Coordinate`.
//! Through this crate, the same item is `omics::coordinate::Coordinate`.
//!
//! You can also depend on a component crate directly. The types are the same
//! either way.
//!
//! ## Coordinates
//!
//! [`omics::coordinate`] describes locations on a molecule. A position is an
//! offset in one coordinate system. A coordinate adds a contig and a strand to
//! a position. A span is the geometry between two positions, and an interval
//! adds a contig and a strand to a span.
//!
//! Two coordinate systems are supported. The interbase system counts the
//! boundaries between nucleotides, starting at zero. It is closely related to
//! 0-based, half-open coordinates. The in-base system counts the nucleotides
//! themselves, starting at one. It is closely related to 1-based, fully-closed
//! coordinates. The system is part of each type, so the compiler stops you
//! from mixing them. See the [coordinate documentation][positions] for a full
//! explanation of both systems.
//!
//! ```
//! # #[cfg(feature = "coordinate")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use omics::coordinate::Interval;
//! use omics::coordinate::Span;
//! use omics::coordinate::interbase::Coordinate;
//! use omics::coordinate::system::Base;
//! use omics::coordinate::system::Interbase;
//!
//! // A coordinate on the positive strand of `seq0`.
//! let coordinate = "seq0:+:10".parse::<Coordinate>()?;
//! assert_eq!(coordinate.contig().as_str(), "seq0");
//!
//! // On the negative strand, an interval runs from the higher position down to
//! // the lower one.
//! let interval = Interval::<Interbase>::try_new("seq0", "-", (20, 10))?;
//! assert_eq!(interval.to_string(), "seq0:-:20-10");
//!
//! // Spans convert between coordinate systems. In-base `1..=1000` covers the
//! // same nucleotides as interbase `0..1000`.
//! let base = Span::<Base>::try_new(1, 1000)?;
//! assert_eq!(
//!     base.into_equivalent_interbase(),
//!     Span::<Interbase>::try_new(0, 1000)?
//! );
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "coordinate"))]
//! # fn main() {}
//! ```
//!
//! ## Molecules
//!
//! [`omics::molecule`] models the molecules that omics data describes. It
//! provides DNA and RNA nucleotides, the relationships between them (such as
//! complements and transcription), and generic nucleotide sequences, with
//! `dna::Sequence` and `rna::Sequence` aliases for DNA and RNA.
//!
//! ```
//! # #[cfg(feature = "molecule")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use omics::molecule::Sequence;
//! use omics::molecule::compound::Complement;
//! use omics::molecule::polymer::dna;
//!
//! let molecule = "ACGT".parse::<dna::Sequence>()?;
//! assert_eq!(molecule.gc_content(), Some(0.5));
//!
//! assert_eq!(dna::Nucleotide::A.complement(), dna::Nucleotide::T);
//!
//! let sequence = "AACG".parse::<Sequence<dna::Nucleotide>>()?;
//! assert_eq!(sequence.reverse_complement().to_string(), "CGTT");
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "molecule"))]
//! # fn main() {}
//! ```
//!
//! ## Variation
//!
//! [`omics::variation`] describes differences from a reference. It covers
//! small variants (SNVs, MNVs, insertions, deletions, and deletion-insertions),
//! structural variants built from breakend adjacencies, and copy-number
//! variants, in the `small`, `structural`, and `copy_number` modules. Small
//! variants are generic over the nucleotide type, so the same
//! types work for DNA and RNA.
//!
//! ```
//! # #[cfg(feature = "variation")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use omics::molecule::polymer::dna;
//! use omics::variation::CopyNumberVariant;
//! use omics::variation::SmallVariant;
//! use omics::variation::copy_number;
//! use omics::variation::small::Kind;
//!
//! // A single nucleotide variant at in-base position 100.
//! let snv = "seq0:+:100(b):A:C".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(snv.kind(), Kind::Snv);
//!
//! // An insertion of `AT` at interbase position 100.
//! let insertion = "seq0:+:100(i):.:AT".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(insertion.kind(), Kind::Insertion);
//!
//! // Three copies of interbase span 100 to 200 in a diploid genome.
//! let gain = "seq0:100-200(i):3/2".parse::<CopyNumberVariant>()?;
//! assert_eq!(gain.change(), copy_number::Change::Gain);
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "variation"))]
//! # fn main() {}
//! ```
//!
//! ## Alignment
//!
//! [`omics::alignment`] computes pairwise alignments and places them on
//! genomic coordinates. The global and local affine-gap aligners in
//! [`algorithm`] accept any slice of comparable symbols and break ties the
//! same way every time. The `algorithm::simd` module offers byte-slice versions
//! that use NEON or AVX2 kernels where available and return the same alignments
//! as the scalar aligners. An alignment pairs a stranded reference start and
//! query start with a CIGAR. Building it checks that every operation stays
//! within representable positions, and it can then be walked one operation at a
//! time with the interval that each operation covers on each sequence.
//!
//! ```
//! # #[cfg(feature = "alignment")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use omics::alignment::Alignment;
//! use omics::alignment::algorithm;
//! use omics::alignment::algorithm::Scoring;
//! use omics::coordinate::interbase::Coordinate;
//!
//! // Align a read to a reference from end to end.
//! let scoring = Scoring::try_new(2, -3, -2, -1)?;
//! let outcome = algorithm::global(b"ACGTACGT", b"ACGACGT", scoring)?;
//! assert_eq!(outcome.cigar().to_string(), "3=1D4=");
//!
//! // Place the alignment on the genome.
//! let reference_start = "chr1:+:1000".parse::<Coordinate>()?;
//! let read_start = "read1:+:0".parse::<Coordinate>()?;
//! let alignment = Alignment::try_new(reference_start, read_start, outcome.cigar().clone())?;
//!
//! // The deletion covers one reference base and no read bases.
//! let deletion = alignment.steps().nth(1).unwrap();
//! assert_eq!(
//!     deletion.reference().unwrap().to_string(),
//!     "chr1:+:1003-1004"
//! );
//! assert!(deletion.query().is_none());
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "alignment"))]
//! # fn main() {}
//! ```
//!
//! ## Core
//!
//! [`omics::core`] holds the string-format constants that several components
//! share, such as the field separator in coordinate and variant strings. Most
//! users do not need to enable it.
// Each link to a component resolves to the local module when that component
// is enabled. Otherwise it falls back to the matching page on docs.rs, which
// is built with every component enabled. The empty `doc` entry separates the
// definitions from the last paragraph above.
#![cfg_attr(
    feature = "alignment",
    doc = "",
    doc = "[`omics::alignment`]: crate::alignment",
    doc = "[`algorithm`]: crate::alignment::algorithm"
)]
#![cfg_attr(
    not(feature = "alignment"),
    doc = "",
    doc = concat!("[`omics::alignment`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/alignment/"),
    doc = concat!("[`algorithm`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/alignment/algorithm/")
)]
#![cfg_attr(
    feature = "coordinate",
    doc = "[`omics::coordinate`]: crate::coordinate",
    doc = "[`position::Number`]: crate::coordinate::position::Number",
    doc = "[positions]: crate::coordinate#positions"
)]
#![cfg_attr(
    not(feature = "coordinate"),
    doc = concat!("[`omics::coordinate`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/coordinate/"),
    doc = concat!("[`position::Number`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/coordinate/position/type.Number.html"),
    doc = concat!("[positions]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/coordinate/#positions")
)]
#![cfg_attr(feature = "core", doc = "[`omics::core`]: crate::core")]
#![cfg_attr(
    not(feature = "core"),
    doc = concat!("[`omics::core`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/core/")
)]
#![cfg_attr(feature = "molecule", doc = "[`omics::molecule`]: crate::molecule")]
#![cfg_attr(
    not(feature = "molecule"),
    doc = concat!("[`omics::molecule`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/molecule/")
)]
#![cfg_attr(feature = "variation", doc = "[`omics::variation`]: crate::variation")]
#![cfg_attr(
    not(feature = "variation"),
    doc = concat!("[`omics::variation`]: https://docs.rs/omics/", env!("CARGO_PKG_VERSION"), "/omics/variation/")
)]
#![cfg_attr(docsrs, feature(doc_cfg))]

#[cfg(feature = "alignment")]
#[doc(inline)]
pub use omics_alignment as alignment;
#[cfg(feature = "coordinate")]
#[doc(inline)]
pub use omics_coordinate as coordinate;
#[cfg(feature = "core")]
#[doc(inline)]
pub use omics_core as core;
#[cfg(feature = "molecule")]
#[doc(inline)]
pub use omics_molecule as molecule;
#[cfg(feature = "variation")]
#[doc(inline)]
pub use omics_variation as variation;
