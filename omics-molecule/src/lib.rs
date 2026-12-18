//! Molecules relevant to omics, such as nucleotides, DNA, and RNA.
//!
//! The crate is organized in three modules, from single units up to chains of
//! them.
//!
//! * The [`compound`] module describes single units. DNA and RNA nucleotides
//!   implement the [`Nucleotide`](compound::Nucleotide) trait, which reports
//!   whether a nucleotide is a purine or a pyrimidine. Further traits relate
//!   nucleotides to each other. [`Complement`](compound::Complement) gives the
//!   base-pairing partner. [`Analogous`](compound::nucleotide::Analogous) gives
//!   the same base in the other molecule, so DNA `T` becomes RNA `U`.
//!   [`Transcribe`](compound::nucleotide::Transcribe) reads a DNA nucleotide as
//!   the template strand and gives the RNA nucleotide that pairs with it, so
//!   DNA `T` becomes RNA `A`. A [`Relation`](compound::nucleotide::Relation)
//!   compares a reference nucleotide with an alternate one.
//! * The [`polymer`] module describes concrete molecules. It has one module
//!   each for [`dna`](polymer::dna) and [`rna`](polymer::rna), and each holds
//!   that molecule's `Nucleotide` type and a `Sequence` alias for a run of
//!   those nucleotides.
//! * The [`sequence`] module provides [`Sequence`], an ordered run of any
//!   nucleotide type. A sequence parses from and displays as its nucleotide
//!   characters, so the empty sequence is the empty string.
//!
//! # Examples
//!
//! Parse a DNA sequence and inspect it.
//!
//! ```
//! use omics_molecule::polymer::dna;
//!
//! let sequence = "ACGT".parse::<dna::Sequence>()?;
//! assert_eq!(sequence.len(), 4);
//! assert_eq!(sequence.gc_content(), Some(0.5));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Relate nucleotides to each other.
//!
//! ```
//! use omics_molecule::compound::Complement;
//! use omics_molecule::compound::Kind;
//! use omics_molecule::compound::Nucleotide;
//! use omics_molecule::compound::nucleotide::Analogous;
//! use omics_molecule::compound::nucleotide::Transcribe;
//! use omics_molecule::polymer::dna;
//! use omics_molecule::polymer::rna;
//!
//! assert_eq!(dna::Nucleotide::A.kind(), Kind::Purine);
//! assert_eq!(dna::Nucleotide::A.complement(), dna::Nucleotide::T);
//!
//! // The same base in RNA.
//! let analogous: rna::Nucleotide = dna::Nucleotide::T.analogous();
//! assert_eq!(analogous, rna::Nucleotide::U);
//!
//! // The RNA base transcribed from a template-strand DNA base.
//! let transcribed: rna::Nucleotide = dna::Nucleotide::T.transcribe();
//! assert_eq!(transcribed, rna::Nucleotide::A);
//! ```
//!
//! Work with generic sequences, including the empty sequence.
//!
//! ```
//! use omics_molecule::Sequence;
//! use omics_molecule::polymer::dna;
//!
//! let sequence = "AACG".parse::<Sequence<dna::Nucleotide>>()?;
//! assert_eq!(sequence.reverse_complement().to_string(), "CGTT");
//!
//! let empty = "".parse::<dna::Sequence>()?;
//! assert_eq!(empty, dna::Sequence::empty());
//! assert_eq!(empty.gc_content(), None);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub mod compound;
pub mod polymer;
pub mod sequence;

pub use sequence::Sequence;
