//! Generic nucleotide sequences.
//!
//! A [`Sequence`] is an ordered run of [`Nucleotide`]s. The [`dna::Sequence`]
//! and [`rna::Sequence`] aliases name the DNA and RNA forms.
//!
//! A [`Sequence`] parses from and displays as its nucleotide characters, so an
//! empty sequence is written as the empty string. Formats that need a visible
//! token for an empty sequence, such as variant alleles, handle that encoding
//! themselves.

use std::str::FromStr;

use thiserror::Error;

use crate::compound::Nucleotide;
use crate::polymer::dna;
use crate::polymer::rna;

/// An error encountered while parsing a [`Sequence`].
#[derive(Error, Debug, Clone, PartialEq, Eq)]
pub enum ParseError {
    /// A nucleotide within the token could not be parsed.
    #[error("invalid nucleotide in sequence: `{0}`")]
    Nucleotide(String),
}

/// An ordered run of [`Nucleotide`]s.
///
/// An empty [`Sequence`] is valid.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Sequence<N: Nucleotide>(Vec<N>);

impl<N: Nucleotide> Sequence<N> {
    /// Creates a new [`Sequence`] from a [`Vec`] of nucleotides.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let seq = Sequence::new(vec![Nucleotide::A, Nucleotide::C]);
    /// assert_eq!(seq.len(), 2);
    /// ```
    pub fn new(inner: Vec<N>) -> Self {
        Self(inner)
    }

    /// Creates an empty [`Sequence`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    ///
    /// let seq = dna::Sequence::empty();
    /// assert!(seq.is_empty());
    /// assert_eq!(seq.to_string(), "");
    /// ```
    pub const fn empty() -> Self {
        Self(Vec::new())
    }

    /// Gets the nucleotides of this [`Sequence`] as a slice.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let seq = Sequence::new(vec![Nucleotide::A]);
    /// assert_eq!(seq.inner(), &[Nucleotide::A]);
    /// ```
    pub fn inner(&self) -> &[N] {
        &self.0
    }

    /// Consumes `self` and returns the inner [`Vec`] of nucleotides.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let seq = Sequence::new(vec![Nucleotide::A]);
    /// assert_eq!(seq.into_inner(), vec![Nucleotide::A]);
    /// ```
    pub fn into_inner(self) -> Vec<N> {
        self.0
    }

    /// Gets the number of nucleotides in this [`Sequence`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let seq = Sequence::new(vec![Nucleotide::A, Nucleotide::C]);
    /// assert_eq!(seq.len(), 2);
    /// ```
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Returns whether this [`Sequence`] has no nucleotides.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let seq = Sequence::<Nucleotide>::new(vec![]);
    /// assert!(seq.is_empty());
    /// ```
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Counts the leading nucleotides shared with `other`.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let a = "AAT".parse::<Sequence<Nucleotide>>()?;
    /// let b = "AAC".parse::<Sequence<Nucleotide>>()?;
    /// assert_eq!(a.shared_prefix_len(&b), 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn shared_prefix_len(&self, other: &Sequence<N>) -> usize {
        self.0
            .iter()
            .zip(other.0.iter())
            .take_while(|(a, b)| a == b)
            .count()
    }

    /// Counts the trailing nucleotides shared with `other`, excluding any
    /// already counted as a shared prefix (so prefix + suffix never exceeds the
    /// shorter length).
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let a = "ATG".parse::<Sequence<Nucleotide>>()?;
    /// let b = "ACG".parse::<Sequence<Nucleotide>>()?;
    /// assert_eq!(a.shared_suffix_len(&b), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn shared_suffix_len(&self, other: &Sequence<N>) -> usize {
        let prefix = self.shared_prefix_len(other);
        let max = std::cmp::min(self.0.len(), other.0.len()) - prefix;
        self.0
            .iter()
            .rev()
            .zip(other.0.iter().rev())
            .take(max)
            .take_while(|(a, b)| a == b)
            .count()
    }

    /// Gets the fraction of nucleotides for which `is_gc` holds, or [`None`]
    /// when this [`Sequence`] is empty.
    fn gc_fraction(&self, is_gc: impl Fn(&N) -> bool) -> Option<f32> {
        if self.is_empty() {
            return None;
        }

        let count = self.0.iter().filter(|n| is_gc(n)).count();
        Some(count as f32 / self.0.len() as f32)
    }
}

impl<N: Nucleotide + crate::compound::Complement> Sequence<N> {
    /// Gets the reverse complement of this [`Sequence`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_molecule::sequence::Sequence;
    ///
    /// let sequence = "ATGC".parse::<Sequence<Nucleotide>>()?;
    /// assert_eq!(sequence.reverse_complement().to_string(), "GCAT");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reverse_complement(&self) -> Sequence<N> {
        Sequence::new(self.0.iter().rev().map(|base| base.complement()).collect())
    }
}

impl Sequence<dna::Nucleotide> {
    /// Gets the GC content of this [`Sequence`], or [`None`] when it is empty.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    ///
    /// let seq = "ACGT".parse::<dna::Sequence>()?;
    /// assert_eq!(seq.gc_content(), Some(0.5));
    /// assert_eq!(dna::Sequence::empty().gc_content(), None);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gc_content(&self) -> Option<f32> {
        self.gc_fraction(|n| matches!(n, dna::Nucleotide::C | dna::Nucleotide::G))
    }
}

impl Sequence<rna::Nucleotide> {
    /// Gets the GC content of this [`Sequence`], or [`None`] when it is empty.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::rna;
    ///
    /// let seq = "ACGU".parse::<rna::Sequence>()?;
    /// assert_eq!(seq.gc_content(), Some(0.5));
    /// assert_eq!(rna::Sequence::empty().gc_content(), None);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gc_content(&self) -> Option<f32> {
        self.gc_fraction(|n| matches!(n, rna::Nucleotide::C | rna::Nucleotide::G))
    }
}

impl<N: Nucleotide> AsRef<[N]> for Sequence<N> {
    fn as_ref(&self) -> &[N] {
        &self.0
    }
}

impl<N: Nucleotide> From<Vec<N>> for Sequence<N> {
    fn from(inner: Vec<N>) -> Self {
        Self(inner)
    }
}

impl<N: Nucleotide> IntoIterator for Sequence<N> {
    type IntoIter = std::vec::IntoIter<N>;
    type Item = N;

    fn into_iter(self) -> Self::IntoIter {
        self.0.into_iter()
    }
}

impl<'a, N: Nucleotide> IntoIterator for &'a Sequence<N> {
    type IntoIter = std::slice::Iter<'a, N>;
    type Item = &'a N;

    fn into_iter(self) -> Self::IntoIter {
        self.0.iter()
    }
}

impl<N: Nucleotide> FromStr for Sequence<N> {
    type Err = ParseError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let mut nucleotides = Vec::with_capacity(s.len());
        let mut buf = [0u8; 4];

        for c in s.chars() {
            let token = c.encode_utf8(&mut buf);
            let nucleotide = token
                .parse::<N>()
                .map_err(|_| ParseError::Nucleotide(token.to_owned()))?;
            nucleotides.push(nucleotide);
        }

        Ok(Self(nucleotides))
    }
}

impl<N: Nucleotide> TryFrom<&str> for Sequence<N> {
    type Error = ParseError;

    fn try_from(s: &str) -> Result<Self, Self::Error> {
        s.parse()
    }
}

impl<N: Nucleotide> std::fmt::Display for Sequence<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for nucleotide in &self.0 {
            write!(f, "{nucleotide}")?;
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;

    #[test]
    fn it_parses_and_displays_a_multibase_sequence() -> Result<(), Box<dyn std::error::Error>> {
        let seq = "ACGT".parse::<dna::Sequence>()?;
        assert_eq!(seq.len(), 4);
        assert!(!seq.is_empty());
        assert_eq!(seq.to_string(), "ACGT");
        Ok(())
    }

    #[test]
    fn it_parses_and_displays_the_empty_sequence() -> Result<(), Box<dyn std::error::Error>> {
        let seq = "".parse::<dna::Sequence>()?;
        assert!(seq.is_empty());
        assert_eq!(seq, dna::Sequence::empty());
        assert_eq!(seq.to_string(), "");
        Ok(())
    }

    #[test]
    fn it_rejects_the_missing_token() {
        let err = ".".parse::<dna::Sequence>().unwrap_err();
        assert_eq!(err, ParseError::Nucleotide(String::from(".")));
    }

    #[test]
    fn it_rejects_an_invalid_nucleotide() {
        let err = "AQ".parse::<dna::Sequence>().unwrap_err();
        assert_eq!(err, ParseError::Nucleotide(String::from("Q")));
        assert_eq!(err.to_string(), "invalid nucleotide in sequence: `Q`");

        let err = "ACGT".parse::<rna::Sequence>().unwrap_err();
        assert_eq!(err, ParseError::Nucleotide(String::from("T")));

        let err = "Aé".parse::<dna::Sequence>().unwrap_err();
        assert_eq!(err, ParseError::Nucleotide(String::from("é")));
    }

    #[test]
    fn it_computes_gc_content() -> Result<(), Box<dyn std::error::Error>> {
        assert_eq!("ACGT".parse::<dna::Sequence>()?.gc_content(), Some(0.5));
        assert_eq!("ACGU".parse::<rna::Sequence>()?.gc_content(), Some(0.5));
        assert_eq!(dna::Sequence::empty().gc_content(), None);
        assert_eq!(rna::Sequence::empty().gc_content(), None);
        Ok(())
    }

    #[test]
    fn it_exposes_nucleotides_as_a_slice_and_iterators() -> Result<(), Box<dyn std::error::Error>> {
        use dna::Nucleotide::*;

        let seq = "ACG".parse::<dna::Sequence>()?;
        let slice: &[dna::Nucleotide] = seq.as_ref();
        assert_eq!(slice, &[A, C, G]);

        let borrowed = (&seq).into_iter().copied().collect::<Vec<_>>();
        assert_eq!(borrowed, vec![A, C, G]);

        let owned = seq.clone().into_iter().collect::<Vec<_>>();
        assert_eq!(owned, vec![A, C, G]);

        assert_eq!(dna::Sequence::from(vec![A, C, G]), seq);
        Ok(())
    }

    #[test]
    fn it_supports_clone_eq_and_hash() -> Result<(), Box<dyn std::error::Error>> {
        let seq = "ACGT".parse::<dna::Sequence>()?;
        let mut set = HashSet::new();
        set.insert(seq.clone());
        assert!(set.contains(&seq));
        assert!(!set.contains(&dna::Sequence::empty()));
        Ok(())
    }

    #[test]
    fn it_computes_shared_prefix_and_suffix() -> Result<(), Box<dyn std::error::Error>> {
        let a = "AATG".parse::<dna::Sequence>()?;
        let b = "AACG".parse::<dna::Sequence>()?;
        assert_eq!(a.shared_prefix_len(&b), 2); // "AA"
        assert_eq!(a.shared_suffix_len(&b), 1); // "G"
        Ok(())
    }

    #[test]
    fn it_reverse_complements_a_dna_sequence() {
        let seq = dna::Sequence::from_str("ATGC").unwrap();
        assert_eq!(seq.reverse_complement().to_string(), "GCAT");
    }

    #[test]
    fn it_reverse_complements_an_empty_sequence() {
        assert!(dna::Sequence::empty().reverse_complement().is_empty());
    }

    #[test]
    fn shared_prefix_and_suffix_do_not_overlap_count() -> Result<(), Box<dyn std::error::Error>> {
        // Identical single base: prefix counts it, suffix must not
        // double-count.
        let a = "A".parse::<dna::Sequence>()?;
        let b = "A".parse::<dna::Sequence>()?;
        assert_eq!(a.shared_prefix_len(&b), 1);
        assert_eq!(a.shared_suffix_len(&b), 0);
        Ok(())
    }
}
