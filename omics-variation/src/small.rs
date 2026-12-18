//! The small-variant tier.
//!
//! Every small variant is a reference allele and an alternate allele anchored
//! at a coordinate. [`Variant`] parses, dispatches, and normalizes across every
//! small-variant [`Kind`], and [`enum@Error`] reports failures at that level.
//! [`Alteration`] is the shared core carrying the two alleles
//! and classifying them into a [`Kind`]. The typed modules in this namespace
//! add the coordinate type and kind-specific invariants.
//!
//! [`Alteration`] stores allele sequence only. It does not store a coordinate,
//! and it does not remember whether the alleles came from a string or from
//! typed construction. This keeps classification deterministic: the same
//! `reference` and `alternate` always produce the same [`Kind`].
//!
//! ```
//! use omics_molecule::polymer::dna::Nucleotide;
//! use omics_variation::small::Alteration;
//! use omics_variation::small::Kind;
//!
//! let alteration = Alteration::<Nucleotide>::try_new("AT".parse()?, "G".parse()?)?;
//! assert_eq!(alteration.kind(), Kind::Delins);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Use [`Alteration`] when code needs to reason about alleles independent of a
//! locus. Use [`snv::Variant`], [`mnv::Variant`], [`insertion::Variant`],
//! [`deletion::Variant`], or [`delins::Variant`] when code needs a fully
//! anchored variant with span accessors.

use std::str::FromStr;

use omics_coordinate::Coordinate;
use omics_coordinate::Interval;
use omics_coordinate::Strand;
use omics_coordinate::position::Number;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;
use omics_core::FIELD_SEPARATOR;
use omics_molecule::compound::Nucleotide;
use omics_molecule::sequence::Sequence;
use thiserror::Error;

use crate::AlleleTokenError;

pub mod deletion;
pub mod delins;
pub mod insertion;
pub mod mnv;
pub mod snv;

/// The classification of a small variant, derived from its alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kind {
    /// A single-base substitution.
    Snv,
    /// A same-length substitution of two or more bases.
    Mnv,
    /// Bases inserted where none existed (empty reference).
    Insertion,
    /// Bases removed (empty alternate).
    Deletion,
    /// A combined deletion and insertion of differing lengths.
    Delins,
}

/// Builds a base interval from a start coordinate and allele length.
pub(crate) fn base_interval(start: &Coordinate<Base>, len: usize) -> Option<Interval<Base>> {
    let span = Number::try_from(len.checked_sub(1)?).ok()?;
    let end = start.clone().into_move_forward(span)?;
    Interval::try_from((start.clone(), end)).ok()
}

/// Builds a zero-width interbase interval at a boundary coordinate.
pub(crate) fn interbase_interval(coordinate: &Coordinate<Interbase>) -> Interval<Interbase> {
    Interval::try_from((coordinate.clone(), coordinate.clone()))
        .expect("invariant: equal endpoints share context and form a stationary span")
}

/// Builds a zero-width interbase interval immediately before a base coordinate.
pub(crate) fn interbase_interval_before_base(coordinate: &Coordinate<Base>) -> Interval<Interbase> {
    let boundary = coordinate
        .clone()
        .nudge_backward()
        .expect("invariant: every valid base coordinate has a preceding interbase boundary");
    interbase_interval(&boundary)
}

/// An error related to an [`Alteration`].
#[derive(Error, Debug, PartialEq, Eq)]
pub enum AlterationError {
    /// Both alleles were empty, which is not a variant.
    #[error("cannot create an alteration with two empty alleles")]
    BothEmpty,

    /// The reference and alternate alleles were identical.
    #[error("reference and alternate alleles are both `{0}`")]
    Identical(String),
}

/// An error raised when constructing a typed variant.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum KindError {
    /// The alteration classified as a different kind than the target type.
    #[error("wrong alteration kind; expected {expected:?}, found {found:?}")]
    WrongKind {
        /// The kind the target type requires.
        expected: Kind,
        /// The kind the alteration actually is.
        found: Kind,
    },

    /// The variant's span cannot be represented (allele length or end
    /// coordinate overflows the position bounds).
    #[error("variant span overflows the coordinate position bounds")]
    SpanOverflow,

    /// The raw alleles could not form a valid alteration.
    #[error(transparent)]
    Alteration(#[from] AlterationError),

    /// The coordinate could not be parsed.
    #[error(transparent)]
    Coordinate(#[from] omics_coordinate::coordinate::Error),

    /// An allele could not be parsed.
    #[error(transparent)]
    Sequence(#[from] omics_molecule::sequence::ParseError),
}

impl From<std::convert::Infallible> for KindError {
    fn from(value: std::convert::Infallible) -> Self {
        match value {}
    }
}

/// The reference and alternate alleles of a small variant.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Alteration<N: Nucleotide> {
    /// The reference allele (empty for an insertion).
    reference: Sequence<N>,

    /// The alternate allele (empty for a deletion).
    alternate: Sequence<N>,
}

impl<N: Nucleotide> Alteration<N> {
    /// Attempts to create a new [`Alteration`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    ///
    /// let alteration = Alteration::<Nucleotide>::try_new("A".parse()?, "C".parse()?)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_new(
        reference: Sequence<N>,
        alternate: Sequence<N>,
    ) -> Result<Self, AlterationError> {
        if reference.is_empty() && alternate.is_empty() {
            return Err(AlterationError::BothEmpty);
        }

        if reference == alternate {
            return Err(AlterationError::Identical(reference.to_string()));
        }

        Ok(Self {
            reference,
            alternate,
        })
    }

    /// Gets the reference allele.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    ///
    /// let alteration = Alteration::<Nucleotide>::try_new("A".parse()?, "C".parse()?)?;
    /// assert_eq!(alteration.reference().to_string(), "A");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reference(&self) -> &Sequence<N> {
        &self.reference
    }

    /// Gets the alternate allele.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    ///
    /// let alteration = Alteration::<Nucleotide>::try_new("A".parse()?, "C".parse()?)?;
    /// assert_eq!(alteration.alternate().to_string(), "C");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn alternate(&self) -> &Sequence<N> {
        &self.alternate
    }

    /// Classifies this [`Alteration`] into a [`Kind`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    /// use omics_variation::small::Kind;
    ///
    /// let alteration = Alteration::<Nucleotide>::try_new("A".parse()?, "C".parse()?)?;
    /// assert_eq!(alteration.kind(), Kind::Snv);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn kind(&self) -> Kind {
        match (self.reference.len(), self.alternate.len()) {
            (0, _) => Kind::Insertion,
            (_, 0) => Kind::Deletion,
            (1, 1) => Kind::Snv,
            (x, y) if x == y => Kind::Mnv,
            _ => Kind::Delins,
        }
    }

    /// Trims shared prefix and suffix bases, returning the trimmed prefix
    /// length and the trimmed [`Alteration`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    ///
    /// let alteration = Alteration::<Nucleotide>::try_new("AAT".parse()?, "AAG".parse()?)?;
    /// let (prefix, trimmed) = alteration.trimmed();
    /// assert_eq!(prefix, 2);
    /// assert_eq!(trimmed.reference().to_string(), "T");
    /// assert_eq!(trimmed.alternate().to_string(), "G");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn trimmed(&self) -> (usize, Alteration<N>) {
        let prefix = self.reference.shared_prefix_len(&self.alternate);
        let suffix = self.reference.shared_suffix_len(&self.alternate);

        let trim = |seq: &Sequence<N>| {
            let inner = seq.inner();
            Sequence::new(inner[prefix..inner.len() - suffix].to_vec())
        };

        let reference = trim(&self.reference);
        let alternate = trim(&self.alternate);

        // SAFETY: the original alteration was valid (not both-empty, not
        // identical). Trimming the common prefix/suffix from two non-identical
        // sequences leaves at least one differing base, so the result cannot be
        // both-empty or identical.
        (
            prefix,
            Alteration {
                reference,
                alternate,
            },
        )
    }
}

/// An error related to a small [`Variant`].
#[derive(Error, Debug, PartialEq, Eq)]
pub enum Error {
    /// The variant string had the wrong number of `:`-separated parts.
    #[error("invalid variant format: `{0}`")]
    InvalidFormat(String),

    /// The coordinate portion failed to parse.
    #[error(transparent)]
    Coordinate(#[from] omics_coordinate::coordinate::Error),

    /// The coordinate system qualifier was missing or invalid.
    #[error(
        "position `{position}` must end with `(b)` for a base coordinate or `(i)` for an \
         interbase coordinate"
    )]
    CoordinateSystemQualifier {
        /// The unqualified or incorrectly qualified position token.
        position: String,
    },

    /// The coordinate system qualifier does not match the variant kind.
    #[error("wrong coordinate system for {kind}; expected {expected}; found {found}")]
    CoordinateSystem {
        /// The variant kind.
        kind: &'static str,

        /// The expected coordinate system qualifier.
        expected: &'static str,

        /// The coordinate system qualifier found in the variant string.
        found: &'static str,
    },

    /// The reference allele failed to parse.
    #[error("reference allele parse error: {0}")]
    ReferenceSequence(AlleleTokenError),

    /// The alternate allele failed to parse.
    #[error("alternate allele parse error: {0}")]
    AlternateSequence(AlleleTokenError),

    /// The alleles did not form a valid alteration (both-empty or identical).
    #[error(transparent)]
    Alteration(#[from] AlterationError),

    /// A typed kind could not be constructed from a classified alteration.
    #[error(transparent)]
    Kind(#[from] KindError),

    /// A coordinate shift during normalization overflowed the position bounds.
    #[error("normalization overflowed the coordinate position")]
    NormalizeOverflow,
}

/// An interval associated with a variant allele.
///
/// Use the enum arms to preserve whether an allele interval sits on bases or
/// between bases. Callers that inspect reference coverage usually want
/// [`Variant::reference_interval`]. Callers that inspect the replacement
/// sequence usually want [`Variant::alternate_interval`].
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum VariantInterval {
    /// A base interval.
    Base(omics_coordinate::Interval<Base>),

    /// An interbase interval.
    Interbase(omics_coordinate::Interval<Interbase>),
}

/// A coordinate-system qualifier parsed from a serialized variant position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PositionQualifier {
    /// A base coordinate qualifier.
    Base,

    /// An interbase coordinate qualifier.
    Interbase,
}

impl PositionQualifier {
    /// Gets the required coordinate-system qualifier for a variant kind.
    pub(crate) fn for_kind(kind: Kind) -> Self {
        match kind {
            Kind::Insertion => Self::Interbase,
            Kind::Snv | Kind::Mnv | Kind::Deletion | Kind::Delins => Self::Base,
        }
    }

    /// Gets the serialized suffix for this qualifier.
    pub(crate) fn suffix(self) -> &'static str {
        match self {
            Self::Base => "(b)",
            Self::Interbase => "(i)",
        }
    }

    /// Gets a human-readable description for error messages.
    pub(crate) fn description(self) -> &'static str {
        match self {
            Self::Base => "`(b)`",
            Self::Interbase => "`(i)`",
        }
    }
}

/// Gets a human-readable variant kind name for error messages.
fn kind_name(kind: Kind) -> &'static str {
    match kind {
        Kind::Snv => "snv",
        Kind::Mnv => "mnv",
        Kind::Insertion => "insertion",
        Kind::Deletion => "deletion",
        Kind::Delins => "delins",
    }
}

/// Splits a serialized position token into its numeric value and qualifier.
pub(crate) fn split_qualified_position(position: &str) -> Option<(&str, PositionQualifier)> {
    position
        .strip_suffix(PositionQualifier::Base.suffix())
        .map(|position| (position, PositionQualifier::Base))
        .or_else(|| {
            position
                .strip_suffix(PositionQualifier::Interbase.suffix())
                .map(|position| (position, PositionQualifier::Interbase))
        })
}

/// Formats a numeric position with its coordinate-system qualifier.
pub(crate) fn qualified_position(position: Number, qualifier: PositionQualifier) -> String {
    format!("{position}{}", qualifier.suffix())
}

/// A small genomic variant.
///
/// `PartialEq` compares the stored (as-given) form literally: two spellings of
/// the same variant (for example `seq0:+:100(b):AT:AG` and `seq0:+:101(b):T:G`)
/// are **not** equal unless they are first put through
/// [`normalize`](Self::normalize).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Variant<N: Nucleotide> {
    /// A single nucleotide variant.
    Snv(snv::Variant<N>),
    /// A multi-nucleotide variant.
    Mnv(mnv::Variant<N>),
    /// An insertion.
    Insertion(insertion::Variant<N>),
    /// A deletion.
    Deletion(deletion::Variant<N>),
    /// A combined deletion-insertion.
    Delins(delins::Variant<N>),
}

impl<N: Nucleotide> Variant<N> {
    /// Gets the [`Kind`] of this variant.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::Kind;
    /// use omics_variation::small::Variant;
    ///
    /// let variant = "seq0:+:100(b):A:C".parse::<Variant<dna::Nucleotide>>()?;
    /// assert_eq!(variant.kind(), Kind::Snv);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn kind(&self) -> Kind {
        match self {
            Variant::Snv(_) => Kind::Snv,
            Variant::Mnv(_) => Kind::Mnv,
            Variant::Insertion(_) => Kind::Insertion,
            Variant::Deletion(_) => Kind::Deletion,
            Variant::Delins(_) => Kind::Delins,
        }
    }

    /// Gets the interval spanned by the reference allele.
    ///
    /// Insertions return a zero-width interbase interval because their
    /// reference allele is empty. All other variant kinds return a base
    /// interval because they consume one or more reference bases.
    ///
    /// Use this method for reference-facing questions such as overlap against a
    /// reference annotation, determining which reference bases are consumed, or
    /// deciding whether a variant intersects a reference interval.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::Variant;
    /// use omics_variation::small::VariantInterval;
    ///
    /// let variant = "seq0:+:100(i):.:AT".parse::<Variant<dna::Nucleotide>>()?;
    /// assert!(matches!(
    ///     variant.reference_interval(),
    ///     VariantInterval::Interbase(_)
    /// ));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reference_interval(&self) -> VariantInterval {
        match self {
            Variant::Snv(variant) => VariantInterval::Base(variant.interval()),
            Variant::Mnv(variant) => VariantInterval::Base(variant.interval()),
            Variant::Insertion(variant) => VariantInterval::Interbase(variant.reference_interval()),
            Variant::Deletion(variant) => VariantInterval::Base(variant.reference_interval()),
            Variant::Delins(variant) => VariantInterval::Base(variant.reference_interval()),
        }
    }

    /// Gets the interval spanned by the alternate allele.
    ///
    /// Deletions return a zero-width interbase interval because their
    /// alternate allele is empty. Insertions and delins return local alternate
    /// base intervals when that span can be represented.
    ///
    /// Use this method for allele-facing questions such as the local span of an
    /// inserted or replacement sequence. Do not use it as a query-genome
    /// coordinate after applying multiple variants; this crate does not track
    /// cumulative coordinate shifts.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::Variant;
    /// use omics_variation::small::VariantInterval;
    ///
    /// let variant = "seq0:+:100(b):AT:.".parse::<Variant<dna::Nucleotide>>()?;
    /// assert!(matches!(
    ///     variant.alternate_interval(),
    ///     Some(VariantInterval::Interbase(_))
    /// ));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn alternate_interval(&self) -> Option<VariantInterval> {
        match self {
            Variant::Snv(variant) => Some(VariantInterval::Base(variant.interval())),
            Variant::Mnv(variant) => Some(VariantInterval::Base(variant.interval())),
            Variant::Insertion(variant) => variant.alternate_interval().map(VariantInterval::Base),
            Variant::Deletion(variant) => {
                Some(VariantInterval::Interbase(variant.alternate_interval()))
            }
            Variant::Delins(variant) => variant.alternate_interval().map(VariantInterval::Base),
        }
    }

    /// Returns a normalized copy: shared prefix/suffix bases trimmed and the
    /// coordinate adjusted. May reclassify (for example an MNV collapsing to an
    /// SNV, or a delins to an insertion or deletion).
    ///
    /// Trimming is parsimony only; left-alignment through repeats requires a
    /// reference sequence and is not performed. Insertions have an empty
    /// reference, so nothing can trim and they are returned unchanged.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::Variant;
    ///
    /// let variant = "seq0:+:100(b):AT:AG".parse::<Variant<dna::Nucleotide>>()?;
    /// assert_eq!(variant.normalize()?.to_string(), "seq0:+:101(b):T:G");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn normalize(&self) -> Result<Variant<N>, Error> {
        // Only the four base-coordinate kinds can trim; insertions cannot.
        let (start, alteration) = match self {
            Variant::Insertion(_) => return Ok(self.clone()),
            Variant::Snv(v) => (v.coordinate().clone(), v.alteration().clone()),
            Variant::Mnv(v) => (v.coordinate().clone(), v.alteration().clone()),
            Variant::Deletion(v) => (v.coordinate().clone(), v.alteration().clone()),
            Variant::Delins(v) => (v.coordinate().clone(), v.alteration().clone()),
        };

        let (prefix, trimmed) = alteration.trimmed();
        let prefix = omics_coordinate::position::Number::try_from(prefix)
            .map_err(|_| Error::NormalizeOverflow)?;

        Ok(match trimmed.kind() {
            Kind::Insertion => {
                // Collapse-to-insertion: the boundary is one interbase step
                // back from the base start, then forward by the trimmed prefix.
                let boundary = start
                    .nudge_backward()
                    .ok_or(Error::NormalizeOverflow)?
                    .into_move_forward(prefix)
                    .ok_or(Error::NormalizeOverflow)?;
                Variant::Insertion(insertion::Variant::try_from((boundary, trimmed))?)
            }
            Kind::Snv => {
                let c = start
                    .into_move_forward(prefix)
                    .ok_or(Error::NormalizeOverflow)?;
                Variant::Snv(snv::Variant::try_from((c, trimmed))?)
            }
            Kind::Mnv => {
                let c = start
                    .into_move_forward(prefix)
                    .ok_or(Error::NormalizeOverflow)?;
                Variant::Mnv(mnv::Variant::try_from((c, trimmed))?)
            }
            Kind::Deletion => {
                let c = start
                    .into_move_forward(prefix)
                    .ok_or(Error::NormalizeOverflow)?;
                Variant::Deletion(deletion::Variant::try_from((c, trimmed))?)
            }
            Kind::Delins => {
                let c = start
                    .into_move_forward(prefix)
                    .ok_or(Error::NormalizeOverflow)?;
                Variant::Delins(delins::Variant::try_from((c, trimmed))?)
            }
        })
    }
}

impl<N: Nucleotide> FromStr for Variant<N> {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let parts = s.split(FIELD_SEPARATOR).collect::<Vec<_>>();
        let (contig, strand, position, reference, alternate) = match parts.as_slice() {
            [c, p, r, a] => (*c, Strand::Positive.to_string(), *p, *r, *a),
            [c, st, p, r, a] => (*c, (*st).to_string(), *p, *r, *a),
            _ => return Err(Error::InvalidFormat(s.to_owned())),
        };

        let (position, found_qualifier) =
            split_qualified_position(position).ok_or_else(|| Error::CoordinateSystemQualifier {
                position: position.to_owned(),
            })?;

        let reference = crate::allele::parse_token(reference).map_err(Error::ReferenceSequence)?;
        let alternate = crate::allele::parse_token(alternate).map_err(Error::AlternateSequence)?;
        let alteration = Alteration::try_new(reference, alternate)?;
        let kind = alteration.kind();
        let expected_qualifier = PositionQualifier::for_kind(kind);

        if found_qualifier != expected_qualifier {
            return Err(Error::CoordinateSystem {
                kind: kind_name(kind),
                expected: expected_qualifier.description(),
                found: found_qualifier.description(),
            });
        }

        let coord = [contig, strand.as_str(), position].join(FIELD_SEPARATOR);

        Ok(match kind {
            Kind::Insertion => {
                let coordinate = coord.parse::<Coordinate<Interbase>>()?;
                Variant::Insertion(insertion::Variant::try_from((coordinate, alteration))?)
            }
            Kind::Snv => {
                let coordinate = coord.parse::<Coordinate<Base>>()?;
                Variant::Snv(snv::Variant::try_from((coordinate, alteration))?)
            }
            Kind::Mnv => {
                let coordinate = coord.parse::<Coordinate<Base>>()?;
                Variant::Mnv(mnv::Variant::try_from((coordinate, alteration))?)
            }
            Kind::Deletion => {
                let coordinate = coord.parse::<Coordinate<Base>>()?;
                Variant::Deletion(deletion::Variant::try_from((coordinate, alteration))?)
            }
            Kind::Delins => {
                let coordinate = coord.parse::<Coordinate<Base>>()?;
                Variant::Delins(delins::Variant::try_from((coordinate, alteration))?)
            }
        })
    }
}

impl<N: Nucleotide> std::fmt::Display for Variant<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // The coordinate types differ (insertion is interbase), so read the
        // display primitives per arm rather than unifying the coordinate type.
        let (contig, strand, position, qualifier, alteration) = match self {
            Variant::Snv(v) => (
                v.coordinate().contig(),
                v.coordinate().strand(),
                v.coordinate().position().get(),
                PositionQualifier::Base,
                v.alteration(),
            ),
            Variant::Mnv(v) => (
                v.coordinate().contig(),
                v.coordinate().strand(),
                v.coordinate().position().get(),
                PositionQualifier::Base,
                v.alteration(),
            ),
            Variant::Deletion(v) => (
                v.coordinate().contig(),
                v.coordinate().strand(),
                v.coordinate().position().get(),
                PositionQualifier::Base,
                v.alteration(),
            ),
            Variant::Delins(v) => (
                v.coordinate().contig(),
                v.coordinate().strand(),
                v.coordinate().position().get(),
                PositionQualifier::Base,
                v.alteration(),
            ),
            Variant::Insertion(v) => (
                v.coordinate().contig(),
                v.coordinate().strand(),
                v.coordinate().position().get(),
                PositionQualifier::Interbase,
                v.alteration(),
            ),
        };
        let position = qualified_position(position, qualifier);

        write!(
            f,
            "{contig}{sep}{strand}{sep}{position}{sep}{}{sep}{}",
            crate::allele::format_token(alteration.reference()),
            crate::allele::format_token(alteration.alternate()),
            sep = FIELD_SEPARATOR,
        )
    }
}

#[cfg(test)]
mod tests {
    use omics_coordinate::Strand;
    use omics_molecule::polymer::dna;

    use super::*;

    fn alt(reference: &str, alternate: &str) -> Alteration<dna::Nucleotide> {
        Alteration::try_new(reference.parse().unwrap(), alternate.parse().unwrap()).unwrap()
    }

    #[test]
    fn it_classifies_every_kind() {
        assert_eq!(alt("A", "C").kind(), Kind::Snv);
        assert_eq!(alt("AT", "GC").kind(), Kind::Mnv);
        assert_eq!(alt("", "AT").kind(), Kind::Insertion);
        assert_eq!(alt("AT", "").kind(), Kind::Deletion);
        assert_eq!(alt("AT", "G").kind(), Kind::Delins);
    }

    #[test]
    fn it_rejects_both_empty() {
        let err = Alteration::<dna::Nucleotide>::try_new(Sequence::empty(), Sequence::empty())
            .unwrap_err();
        assert!(matches!(err, AlterationError::BothEmpty));
    }

    #[test]
    fn it_rejects_identical_alleles() {
        let err =
            Alteration::<dna::Nucleotide>::try_new("AT".parse().unwrap(), "AT".parse().unwrap())
                .unwrap_err();
        assert!(matches!(err, AlterationError::Identical(_)));
    }

    #[test]
    fn it_trims_shared_flanks() {
        // AAT>AAG  ->  prefix 2, T>G
        let (prefix, trimmed) = alt("AAT", "AAG").trimmed();
        assert_eq!(prefix, 2);
        assert_eq!(trimmed.reference().to_string(), "T");
        assert_eq!(trimmed.alternate().to_string(), "G");

        // ATG>ACG  ->  prefix 1, T>C (suffix G trimmed)
        let (prefix, trimmed) = alt("ATG", "ACG").trimmed();
        assert_eq!(prefix, 1);
        assert_eq!(trimmed.reference().to_string(), "T");
        assert_eq!(trimmed.alternate().to_string(), "C");

        // Nothing shared: unchanged.
        let (prefix, trimmed) = alt("A", "C").trimmed();
        assert_eq!(prefix, 0);
        assert_eq!(trimmed.reference().to_string(), "A");
        assert_eq!(trimmed.alternate().to_string(), "C");
    }

    #[test]
    fn it_parses_and_classifies_all_small_variants() -> Result<(), Box<dyn std::error::Error>> {
        assert_eq!(
            "seq0:+:100(b):A:C"
                .parse::<Variant<dna::Nucleotide>>()?
                .kind(),
            Kind::Snv
        );
        assert_eq!(
            "seq0:+:100(b):AT:GC"
                .parse::<Variant<dna::Nucleotide>>()?
                .kind(),
            Kind::Mnv
        );
        assert_eq!(
            "seq0:+:100(i):.:AT"
                .parse::<Variant<dna::Nucleotide>>()?
                .kind(),
            Kind::Insertion
        );
        assert_eq!(
            "seq0:+:100(b):AT:."
                .parse::<Variant<dna::Nucleotide>>()?
                .kind(),
            Kind::Deletion
        );
        assert_eq!(
            "seq0:+:100(b):AT:G"
                .parse::<Variant<dna::Nucleotide>>()?
                .kind(),
            Kind::Delins
        );
        Ok(())
    }

    #[test]
    fn it_defaults_missing_strand_to_positive() -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:100(b):A:C".parse::<Variant<dna::Nucleotide>>()?;
        match variant {
            Variant::Snv(snv) => assert_eq!(snv.coordinate().strand(), Strand::Positive),
            _ => panic!("expected SNV"),
        }
        Ok(())
    }

    #[test]
    fn display_round_trips_with_explicit_strand() -> Result<(), Box<dyn std::error::Error>> {
        for input in [
            "seq0:+:100(b):A:C",
            "seq0:+:100(b):AT:GC",
            "seq0:+:100(i):.:AT",
            "seq0:+:100(b):AT:.",
            "seq0:+:100(b):AT:G",
            "seq0:-:100(b):A:C",
            "seq0:-:100(b):AT:GC",
            "seq0:-:100(i):.:AT",
            "seq0:-:100(b):AT:.",
            "seq0:-:100(b):AT:G",
        ] {
            let variant = input.parse::<Variant<dna::Nucleotide>>()?;
            assert_eq!(variant.to_string(), input);
        }
        // Missing strand canonicalizes to explicit `+`.
        let variant = "seq0:100(b):A:C".parse::<Variant<dna::Nucleotide>>()?;
        assert_eq!(variant.to_string(), "seq0:+:100(b):A:C");

        let variant = "seq0:100(i):.:AT".parse::<Variant<dna::Nucleotide>>()?;
        assert_eq!(variant.to_string(), "seq0:+:100(i):.:AT");
        Ok(())
    }

    #[test]
    fn it_rejects_missing_coordinate_system_qualifiers() {
        let err = "seq0:+:100:A:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(
            err,
            Error::CoordinateSystemQualifier { ref position } if position == "100"
        ));
        assert_eq!(
            err.to_string(),
            "position `100` must end with `(b)` for a base coordinate or `(i)` for an interbase \
             coordinate"
        );
    }

    #[test]
    fn it_rejects_coordinate_system_mismatches() {
        for input in [
            "seq0:+:100(i):A:C",
            "seq0:+:100(i):AT:GC",
            "seq0:+:100(b):.:AT",
            "seq0:+:100(i):AT:.",
            "seq0:+:100(i):AT:G",
        ] {
            assert!(matches!(
                input.parse::<Variant<dna::Nucleotide>>().unwrap_err(),
                Error::CoordinateSystem { .. }
            ));
        }

        let err = "seq0:+:100(i):A:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert_eq!(
            err.to_string(),
            "wrong coordinate system for snv; expected `(b)`; found `(i)`"
        );
    }

    #[test]
    fn it_reports_reference_and_alternate_intervals() {
        // SAFETY: this canonical insertion parses successfully.
        let insertion = "seq0:+:100(i):.:AT"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        assert!(matches!(
            insertion.reference_interval(),
            VariantInterval::Interbase(_)
        ));
        // SAFETY: insertions always expose an alternate interval.
        match insertion.alternate_interval().unwrap() {
            VariantInterval::Base(interval) => {
                assert_eq!(interval.start().position().get(), 101);
                assert_eq!(interval.end().position().get(), 102);
            }
            VariantInterval::Interbase(_) => panic!("expected base alternate interval"),
        }

        // SAFETY: this canonical deletion parses successfully.
        let deletion = "seq0:+:100(b):AT:."
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        assert!(matches!(
            deletion.reference_interval(),
            VariantInterval::Base(_)
        ));
        // SAFETY: deletions always expose an alternate interval.
        match deletion.alternate_interval().unwrap() {
            VariantInterval::Interbase(interval) => {
                assert_eq!(interval.start().position().get(), 99);
                assert_eq!(interval.end().position().get(), 99);
            }
            VariantInterval::Base(_) => panic!("expected interbase alternate interval"),
        }
    }

    #[test]
    fn it_rejects_both_empty_alleles() {
        let err = "seq0:+:100(b):.:."
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(err, Error::Alteration(AlterationError::BothEmpty)));
    }

    #[test]
    fn it_rejects_blank_allele_tokens() {
        let err = "seq0:+:100(i)::AT"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(
            err,
            Error::ReferenceSequence(AlleleTokenError::Empty)
        ));

        let err = "seq0:+:100(b):AT:"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(
            err,
            Error::AlternateSequence(AlleleTokenError::Empty)
        ));
        assert_eq!(
            err.to_string(),
            "alternate allele parse error: empty allele token (use `.` for an empty allele)"
        );
    }

    #[test]
    fn it_rejects_invalid_allele_tokens() {
        let err = "seq0:+:100(b):A.:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(
            err,
            Error::ReferenceSequence(AlleleTokenError::Sequence(_))
        ));
    }

    #[test]
    fn it_rejects_wrong_part_counts() {
        assert!(matches!(
            "seq0:100(b):A"
                .parse::<Variant<dna::Nucleotide>>()
                .unwrap_err(),
            Error::InvalidFormat(_)
        ));
    }

    fn normalized(input: &str) -> String {
        // SAFETY: this helper only receives canonical small-variant strings.
        let variant = input.parse::<Variant<dna::Nucleotide>>().unwrap();
        // SAFETY: these test inputs normalize without overflowing coordinates.
        variant.normalize().unwrap().to_string()
    }

    #[test]
    fn it_normalizes_mnv_to_snv() {
        assert_eq!(normalized("seq0:+:100(b):AT:AG"), "seq0:+:101(b):T:G");
    }

    #[test]
    fn it_normalizes_on_the_negative_strand() {
        // Trimming the shared prefix `A` moves the coordinate in the strand's
        // forward direction, which is downward on the negative strand.
        assert_eq!(normalized("seq0:-:100(b):AT:AG"), "seq0:-:99(b):T:G");
    }

    #[test]
    fn it_collapses_to_an_insertion_at_the_correct_boundary() {
        // `A:AT` at base 100 inserts `T` after base 100 -> interbase 100.
        // SAFETY: this canonical delins parses successfully.
        let variant = "seq0:+:100(b):A:AT"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        // SAFETY: this test case normalizes without overflowing coordinates.
        let normalized = variant.normalize().unwrap();
        assert_eq!(normalized.kind(), Kind::Insertion);
        assert_eq!(normalized.to_string(), "seq0:+:100(i):.:T");

        // `A:TA` at base 100 inserts `T` before base 100 -> interbase 99.
        assert_eq!(
            normalized_kind_and_string("seq0:+:100(b):A:TA"),
            (Kind::Insertion, "seq0:+:99(i):.:T".to_string())
        );
    }

    #[test]
    fn it_collapses_delins_to_a_deletion() {
        // SAFETY: this canonical delins parses successfully.
        let variant = "seq0:+:100(b):ATG:AG"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        // SAFETY: this test case normalizes without overflowing coordinates.
        let normalized = variant.normalize().unwrap();
        assert_eq!(normalized.kind(), Kind::Deletion);
        assert_eq!(normalized.to_string(), "seq0:+:101(b):T:.");
    }

    #[test]
    fn it_passes_insertions_through_unchanged() {
        assert_eq!(normalized("seq0:+:100(i):.:AT"), "seq0:+:100(i):.:AT");
    }

    fn normalized_kind_and_string(input: &str) -> (Kind, String) {
        // SAFETY: this helper only receives canonical small-variant strings.
        let variant = input.parse::<Variant<dna::Nucleotide>>().unwrap();
        // SAFETY: these test inputs normalize without overflowing coordinates.
        let normalized = variant.normalize().unwrap();
        (normalized.kind(), normalized.to_string())
    }

    #[test]
    fn it_collapses_to_an_insertion_on_the_negative_strand() {
        // Trimming moves in the strand's forward direction (downward on `-`).
        assert_eq!(
            normalized_kind_and_string("seq0:-:100(b):A:AT"),
            (Kind::Insertion, "seq0:-:99(i):.:T".to_string())
        );
        assert_eq!(
            normalized_kind_and_string("seq0:-:100(b):A:TA"),
            (Kind::Insertion, "seq0:-:100(i):.:T".to_string())
        );
    }

    #[test]
    fn it_parses_a_direct_interbase_insertion_at_zero() -> Result<(), Box<dyn std::error::Error>> {
        // Interbase 0 (start of contig) is a valid insertion anchor.
        let variant = "seq0:+:0(i):.:AT".parse::<Variant<dna::Nucleotide>>()?;
        assert_eq!(variant.kind(), Kind::Insertion);
        assert_eq!(variant.to_string(), "seq0:+:0(i):.:AT");
        Ok(())
    }

    #[test]
    fn it_rejects_a_negative_strand_span_underflow() {
        // A two-base MNV at base 1 on the negative strand would need base 0.
        let err = "seq0:-:1(b):AT:GC"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();
        assert!(matches!(err, Error::Kind(KindError::SpanOverflow)));
    }

    #[test]
    fn it_round_trips_every_kind_on_the_negative_strand() -> Result<(), Box<dyn std::error::Error>>
    {
        for input in [
            "seq0:-:100(b):A:C",
            "seq0:-:100(b):AT:GC",
            "seq0:-:100(i):.:AT",
            "seq0:-:100(b):AT:.",
            "seq0:-:100(b):AT:G",
        ] {
            let variant = input.parse::<Variant<dna::Nucleotide>>()?;
            assert_eq!(variant.to_string(), input);
        }
        Ok(())
    }

    fn hash_of<T: std::hash::Hash>(value: &T) -> u64 {
        use std::hash::Hasher;
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        value.hash(&mut hasher);
        hasher.finish()
    }

    #[test]
    fn equal_small_values_hash_equally() {
        use std::collections::HashSet;

        // SAFETY: these canonical small variants parse successfully.
        let a = "seq0:+:100(b):AT:G"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        // SAFETY: as above.
        let b = "seq0:100(b):AT:G"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        // SAFETY: as above.
        let c = "seq0:+:100(b):A:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap();
        assert_eq!(a, b);
        assert_eq!(hash_of(&a), hash_of(&b));
        assert_eq!(HashSet::from([a.clone(), b.clone(), c.clone()]).len(), 2);

        assert_eq!(alt("AT", "G"), alt("AT", "G"));
        assert_eq!(hash_of(&alt("AT", "G")), hash_of(&alt("AT", "G")));
        assert_eq!(
            HashSet::from([alt("AT", "G"), alt("AT", "G"), alt("A", "C")]).len(),
            2
        );

        assert_eq!(
            hash_of(&a.reference_interval()),
            hash_of(&b.reference_interval())
        );
        assert_eq!(
            HashSet::from([
                a.reference_interval(),
                b.reference_interval(),
                c.reference_interval(),
            ])
            .len(),
            2
        );

        assert_eq!(hash_of(&a.kind()), hash_of(&Kind::Delins));
        assert_eq!(
            HashSet::from([Kind::Snv, Kind::Snv, Kind::Mnv, Kind::Insertion]).len(),
            3
        );
    }

    #[test]
    fn small_errors_are_comparable() {
        use omics_molecule::polymer::rna;

        let dna = |input: &str| input.parse::<Variant<dna::Nucleotide>>().unwrap_err();
        let rna = |input: &str| input.parse::<Variant<rna::Nucleotide>>().unwrap_err();

        assert_eq!(
            dna("seq0:+:100(b):.:."),
            Error::Alteration(AlterationError::BothEmpty)
        );
        assert_eq!(
            rna("seq0:+:100(b):.:."),
            Error::Alteration(AlterationError::BothEmpty)
        );
        assert_eq!(
            dna("seq0:+:100(i)::AT"),
            Error::ReferenceSequence(AlleleTokenError::Empty)
        );
        assert_eq!(
            rna("seq0:+:100(b):AU:"),
            Error::AlternateSequence(AlleleTokenError::Empty)
        );
        assert_eq!(
            dna("seq0:-:1(b):AT:GC"),
            Error::Kind(KindError::SpanOverflow)
        );
        assert_ne!(dna("seq0:+:100(b):.:."), rna("seq0:+:100(i):A:C"));
        assert_eq!(dna("seq0:+:100(i):A:C"), rna("seq0:+:100(i):A:C"));
    }
}
