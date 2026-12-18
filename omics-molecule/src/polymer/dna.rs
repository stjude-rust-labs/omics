//! Deoxyribonucleic Acid.

mod nucleotide;

pub use nucleotide::Nucleotide;

/// A sequence of DNA [`Nucleotide`]s.
///
/// # Examples
///
/// ```
/// use omics_molecule::polymer::dna;
///
/// let sequence = "ACGT".parse::<dna::Sequence>()?;
/// assert_eq!(sequence.len(), 4);
/// assert_eq!(sequence.gc_content(), Some(0.5));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub type Sequence = crate::sequence::Sequence<Nucleotide>;
