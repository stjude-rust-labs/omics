//! Ribonucleic Acid.

mod nucleotide;

pub use nucleotide::Nucleotide;

/// A sequence of RNA [`Nucleotide`]s.
///
/// # Examples
///
/// ```
/// use omics_molecule::polymer::rna;
///
/// let sequence = "ACGU".parse::<rna::Sequence>()?;
/// assert_eq!(sequence.len(), 4);
/// assert_eq!(sequence.gc_content(), Some(0.5));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub type Sequence = crate::sequence::Sequence<Nucleotide>;
