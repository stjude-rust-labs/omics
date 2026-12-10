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
//!   that molecule's `Nucleotide` and `Molecule` types.
//! * The [`sequence`] module provides [`Sequence`](sequence::Sequence), an
//!   ordered run of any nucleotide type. Variants use it for their alleles. An
//!   empty sequence is a valid allele and is written as `.`.
//!
//! # Examples
//!
//! Parse a DNA molecule and inspect it.
//!
//! ```
//! use omics_molecule::polymer::dna;
//!
//! let molecule = "ACGT".parse::<dna::Molecule>()?;
//! assert_eq!(molecule.inner().len(), 4);
//! assert_eq!(molecule.gc_content(), 0.5);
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
//! Work with generic sequences, including the empty allele.
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_molecule::sequence::Sequence;
//!
//! let sequence = "AACG".parse::<Sequence<dna::Nucleotide>>()?;
//! assert_eq!(sequence.reverse_complement().to_string(), "CGTT");
//!
//! let empty = ".".parse::<Sequence<dna::Nucleotide>>()?;
//! assert!(empty.is_empty());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub mod compound;
pub mod polymer;
pub mod sequence;
