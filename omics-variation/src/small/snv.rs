//! Single nucleotide variations.

use std::str::FromStr;

use omics_coordinate::Coordinate;
use omics_coordinate::Interval;
use omics_coordinate::Strand;
use omics_coordinate::coordinate;
use omics_coordinate::system::Base;
use omics_core::FIELD_SEPARATOR;
use omics_molecule::compound::Nucleotide;
use omics_molecule::sequence::Sequence;
use thiserror::Error;

use crate::small::Alteration;
use crate::small::Kind;
use crate::small::KindError;
use crate::small::PositionQualifier;
use crate::small::base_interval;
use crate::small::qualified_position;
use crate::small::split_qualified_position;

/// A parse error related to a [`Variant`].
#[derive(Error, Debug)]
pub enum ParseError<N: Nucleotide>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display,
{
    /// An invalid format was encountered when parsing a [`Variant`].
    #[error("invalid format: {0}")]
    InvalidFormat(String),

    /// An issue occurred when parsing the coordinate of the [`Variant`].
    #[error(transparent)]
    CoordinateError(#[from] coordinate::Error),

    /// The coordinate system qualifier was missing or invalid.
    #[error("position `{position}` must end with `(b)` for a base coordinate")]
    CoordinateSystemQualifier {
        /// The unqualified or incorrectly qualified position token.
        position: String,
    },

    /// An issue occurred when parsing the reference nucleotide of the
    /// [`Variant`].
    #[error("reference nucleotide error: {0}")]
    ReferenceNucleotide(<N as FromStr>::Err),

    /// An issue occurred when parsing the alternate nucleotide of the
    /// [`Variant`].
    #[error("alternate nucleotide error: {0}")]
    AlternateNucleotide(<N as FromStr>::Err),
}

/// An error related to a [`Variant`].
#[derive(Error, Debug)]
pub enum Error<N: Nucleotide>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display,
{
    /// Attempted to create a [`Variant`] with identical reference and
    /// alternate nucleotides.
    #[error("identical nucleotides for snv: {0}")]
    Identical(N),

    /// Unsuccessfully attempted to parse a [`Variant`] from a string.
    #[error(transparent)]
    Parse(#[from] ParseError<N>),

    /// The alleles did not form a valid alteration.
    #[error(transparent)]
    Alteration(crate::small::AlterationError),
}

impl<N: Nucleotide> PartialEq for ParseError<N>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::InvalidFormat(a), Self::InvalidFormat(b)) => a == b,
            (Self::CoordinateError(a), Self::CoordinateError(b)) => a == b,
            (
                Self::CoordinateSystemQualifier { position: a },
                Self::CoordinateSystemQualifier { position: b },
            ) => a == b,
            (Self::ReferenceNucleotide(a), Self::ReferenceNucleotide(b)) => a == b,
            (Self::AlternateNucleotide(a), Self::AlternateNucleotide(b)) => a == b,
            _ => false,
        }
    }
}

impl<N: Nucleotide> Eq for ParseError<N> where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display + Eq
{
}

impl<N: Nucleotide> PartialEq for Error<N>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display + PartialEq,
{
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Identical(a), Self::Identical(b)) => a == b,
            (Self::Parse(a), Self::Parse(b)) => a == b,
            (Self::Alteration(a), Self::Alteration(b)) => a == b,
            _ => false,
        }
    }
}

impl<N: Nucleotide> Eq for Error<N> where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display + Eq
{
}

/// A single nucleotide variant.
///
/// Serialized `SNV` strings use base coordinates with the `(b)` qualifier.
/// Interbase coordinates with `(i)` are rejected because an `SNV` substitutes
/// one existing base.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Variant<N: Nucleotide> {
    /// The coordinate of the substituted base.
    coordinate: Coordinate<Base>,

    /// Reference and alternate alleles, each exactly one base.
    ///
    /// Construction guarantees `kind()` is [`Kind::Snv`].
    alteration: Alteration<N>,
}

impl<N: Nucleotide> Variant<N>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display,
{
    /// Attempts to create a new [`Variant`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::base::Coordinate;
    /// use omics_coordinate::system::Base;
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = Variant::<dna::Nucleotide>::try_new(
    ///     "seq0:+:1".parse::<Coordinate>()?,
    ///     dna::Nucleotide::A,
    ///     dna::Nucleotide::T,
    /// )?;
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_new(
        coordinate: impl Into<Coordinate<Base>>,
        reference_nucleotide: impl Into<N>,
        alternate_nucleotide: impl Into<N>,
    ) -> Result<Self, Error<N>> {
        let coordinate = coordinate.into();
        let reference_nucleotide = reference_nucleotide.into();
        let alternate_nucleotide = alternate_nucleotide.into();

        let alteration = Alteration::try_new(
            Sequence::new(vec![reference_nucleotide]),
            Sequence::new(vec![alternate_nucleotide]),
        )
        .map_err(|err| match err {
            crate::small::AlterationError::Identical(_) => Error::Identical(reference_nucleotide),
            other => Error::Alteration(other),
        })?;

        Ok(Self {
            coordinate,
            alteration,
        })
    }
}

impl<N: Nucleotide> Variant<N> {
    /// Gets the [`Coordinate`] for this [`Variant`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Strand;
    /// use omics_coordinate::base::Coordinate;
    /// use omics_coordinate::system::Base;
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = "seq0:+:1(b):A:T".parse::<Variant<dna::Nucleotide>>()?;
    ///
    /// assert_eq!(variant.coordinate().contig().as_str(), "seq0");
    /// assert_eq!(variant.coordinate().strand(), Strand::Positive);
    /// assert_eq!(variant.coordinate().position().get(), 1);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn coordinate(&self) -> &Coordinate<Base> {
        &self.coordinate
    }

    /// Gets the reference nucleotide as a [`Nucleotide`] from the [`Variant`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = "seq0:+:1(b):A:T".parse::<Variant<dna::Nucleotide>>()?;
    /// assert_eq!(variant.reference(), dna::Nucleotide::A);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn reference(&self) -> N {
        // SAFETY: a single nucleotide variant always has exactly one reference
        // base.
        self.alteration.reference().inner()[0]
    }

    /// Gets the alternate nucleotide as a [`Nucleotide`] from the [`Variant`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = "seq0:+:1(b):A:T".parse::<Variant<dna::Nucleotide>>()?;
    /// assert_eq!(variant.alternate(), dna::Nucleotide::T);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn alternate(&self) -> N {
        // SAFETY: a single nucleotide variant always has exactly one alternate
        // base.
        self.alteration.alternate().inner()[0]
    }

    /// Gets the interval spanned by the variant.
    ///
    /// An `SNV` has the same interval for the reference and alternate alleles
    /// because it substitutes one existing base with one alternate base.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = "seq0:+:1(b):A:C".parse::<Variant<dna::Nucleotide>>()?;
    /// let interval = variant.interval();
    /// assert_eq!(interval.start().position().get(), 1);
    /// assert_eq!(interval.end().position().get(), 1);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn interval(&self) -> Interval<Base> {
        // SAFETY: an SNV reference allele always has exactly one base.
        base_interval(&self.coordinate, self.alteration.reference().len()).unwrap()
    }

    /// Gets the underlying [`Alteration`] carrying both alleles.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_molecule::polymer::dna;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let variant = "seq0:+:1(b):A:C".parse::<Variant<dna::Nucleotide>>()?;
    /// assert_eq!(variant.alteration().reference().to_string(), "A");
    /// assert_eq!(variant.alteration().alternate().to_string(), "C");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn alteration(&self) -> &Alteration<N> {
        &self.alteration
    }
}

impl<N: Nucleotide> TryFrom<(Coordinate<Base>, Alteration<N>)> for Variant<N> {
    type Error = KindError;

    /// Builds a single nucleotide [`Variant`] from a base [`Coordinate`] and a
    /// classified single-base [`Alteration`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Coordinate;
    /// use omics_coordinate::system::Base;
    /// use omics_molecule::polymer::dna::Nucleotide;
    /// use omics_variation::small::Alteration;
    /// use omics_variation::small::snv::Variant;
    ///
    /// let coordinate = "seq0:+:1".parse::<Coordinate<Base>>()?;
    /// let alteration = Alteration::<Nucleotide>::try_new("A".parse()?, "C".parse()?)?;
    /// let variant = Variant::try_from((coordinate, alteration))?;
    /// assert_eq!(variant.reference(), Nucleotide::A);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(
        (coordinate, alteration): (Coordinate<Base>, Alteration<N>),
    ) -> Result<Self, Self::Error> {
        let found = alteration.kind();
        if found != Kind::Snv {
            return Err(KindError::WrongKind {
                expected: Kind::Snv,
                found,
            });
        }

        Ok(Self {
            coordinate,
            alteration,
        })
    }
}

impl<N: Nucleotide> std::str::FromStr for Variant<N>
where
    <N as FromStr>::Err: std::fmt::Debug + std::fmt::Display,
{
    type Err = Error<N>;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let parts = s.split(FIELD_SEPARATOR).collect::<Vec<_>>();
        let num_parts = parts.len();

        if num_parts != 4 && num_parts != 5 {
            return Err(Error::Parse(ParseError::InvalidFormat(s.to_owned())));
        }

        let mut parts = parts.into_iter();

        let (contig, strand, position) = match num_parts {
            4 => {
                // SAFETY: we just ensured that the number of parts is four.
                // Since we have not taken any items from the iterator, these
                // two items will always unwrap.
                let contig = parts.next().unwrap();
                let position = parts.next().unwrap();
                (contig, Strand::Positive.to_string(), position)
            }
            5 => {
                // SAFETY: we just ensured that the number of parts is five.
                // Since we have not taken any items from the iterator, these
                // three items will always unwrap.
                let contig = parts.next().unwrap();
                let strand = parts.next().unwrap();
                let position = parts.next().unwrap();
                (contig, strand.to_string(), position)
            }
            // SAFETY: we ensured above that the number of parts must be either
            // four or five.
            _ => unreachable!(),
        };
        let (position, qualifier) = split_qualified_position(position).ok_or_else(|| {
            Error::Parse(ParseError::CoordinateSystemQualifier {
                position: position.to_owned(),
            })
        })?;

        if qualifier != PositionQualifier::Base {
            return Err(Error::Parse(ParseError::CoordinateSystemQualifier {
                position: format!("{position}{}", qualifier.suffix()),
            }));
        }
        let coordinate = [contig, strand.as_str(), position].join(FIELD_SEPARATOR);

        let coordinate = match coordinate.parse::<Coordinate<Base>>() {
            Ok(coordinate) => coordinate,
            Err(err) => return Err(Error::Parse(ParseError::CoordinateError(err))),
        };

        // SAFETY: in all cases above, we leave two items in the iterator. Since
        // we have not taken any items yet, this will always unwrap.
        let reference_nucleotide = parts
            .next()
            .unwrap()
            .parse::<N>()
            .map_err(|err| Error::Parse(ParseError::ReferenceNucleotide(err)))?;

        // SAFETY: in all cases above, we leave two items in the iterator. Since
        // we have only taken one item so far, this will always unwrap.
        let alternate_nucleotide = parts
            .next()
            .unwrap()
            .parse::<N>()
            .map_err(|err| Error::Parse(ParseError::AlternateNucleotide(err)))?;

        Self::try_new(coordinate, reference_nucleotide, alternate_nucleotide)
    }
}

impl<N: Nucleotide> std::fmt::Display for Variant<N> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let coordinate = [
            self.coordinate().contig().to_string(),
            self.coordinate().strand().to_string(),
            qualified_position(self.coordinate().position().get(), PositionQualifier::Base),
        ]
        .join(FIELD_SEPARATOR);

        let parts = [
            coordinate.as_str(),
            &self.reference().to_string(),
            &self.alternate().to_string(),
        ];

        write!(f, "{}", parts.join(FIELD_SEPARATOR))
    }
}

#[cfg(test)]
mod tests {
    use omics_coordinate::Strand;
    use omics_molecule::polymer::dna;
    use omics_molecule::polymer::rna;

    use super::*;

    #[test]
    fn it_creates_a_variant_in_a_dna_context() -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:+:1(b):A:C".parse::<Variant<dna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Positive);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), dna::Nucleotide::A);
        assert_eq!(variant.alternate(), dna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_creates_a_variant_in_a_rna_context() -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:+:1(b):U:C".parse::<Variant<rna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Positive);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), rna::Nucleotide::U);
        assert_eq!(variant.alternate(), rna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_creates_a_variant_on_the_negative_strand_in_a_dna_context()
    -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:-:1(b):A:C".parse::<Variant<dna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Negative);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), dna::Nucleotide::A);
        assert_eq!(variant.alternate(), dna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_creates_a_variant_on_the_negative_strand_in_a_rna_context()
    -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:-:1(b):U:C".parse::<Variant<rna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Negative);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), rna::Nucleotide::U);
        assert_eq!(variant.alternate(), rna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_creates_a_variant_with_no_specified_strand_in_a_dna_context()
    -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:1(b):A:C".parse::<Variant<dna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Positive);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), dna::Nucleotide::A);
        assert_eq!(variant.alternate(), dna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_creates_a_variant_with_no_specified_strand_in_a_rna_context()
    -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:1(b):U:C".parse::<Variant<rna::Nucleotide>>()?;

        assert_eq!(variant.coordinate().contig().as_str(), "seq0");
        assert_eq!(variant.coordinate().strand(), Strand::Positive);
        assert_eq!(variant.coordinate().position().get(), 1);
        assert_eq!(variant.reference(), rna::Nucleotide::U);
        assert_eq!(variant.alternate(), rna::Nucleotide::C);

        Ok(())
    }

    #[test]
    fn it_fails_when_creating_a_variant_with_identical_nucleotides() {
        let err = "seq0:+:1(b):A:A"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(err.to_string(), "identical nucleotides for snv: A");
    }

    #[test]
    fn it_fails_when_attempting_to_represent_an_insertion() {
        let err = "seq0:+:1(b):.:A"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(
            err.to_string(),
            "reference nucleotide error: invalid nucleotide `.`"
        );
    }

    #[test]
    fn it_fails_when_attempting_to_represent_a_deletion() {
        let err = "seq0:+:1(b):A:."
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(
            err.to_string(),
            "alternate nucleotide error: invalid nucleotide `.`"
        );
    }

    #[test]
    fn it_fails_when_attempting_to_represent_an_empty_pair() {
        let err = "seq0:+:1(b):.:."
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(
            err.to_string(),
            "reference nucleotide error: invalid nucleotide `.`"
        );
    }

    #[test]
    fn it_fails_without_a_base_coordinate_system_qualifier() {
        let err = "seq0:+:1:A:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(
            err.to_string(),
            "position `1` must end with `(b)` for a base coordinate"
        );
    }

    #[test]
    fn it_fails_with_an_interbase_coordinate_system_qualifier() {
        let err = "seq0:+:1(i):A:C"
            .parse::<Variant<dna::Nucleotide>>()
            .unwrap_err();

        assert_eq!(
            err.to_string(),
            "position `1(i)` must end with `(b)` for a base coordinate"
        );
    }

    #[test]
    fn snv_errors_are_comparable() {
        let parse = |input: &str| input.parse::<Variant<dna::Nucleotide>>().unwrap_err();

        assert_eq!(
            parse("seq0:+:1(b):A:A"),
            Error::Identical(dna::Nucleotide::A)
        );
        assert_eq!(
            parse("seq0:+:1:A:C"),
            Error::Parse(ParseError::CoordinateSystemQualifier {
                position: String::from("1"),
            })
        );
        assert_eq!(parse("seq0:+:1(b):.:C"), parse("seq0:+:1(b):.:C"));
        assert_ne!(parse("seq0:+:1(b):.:C"), parse("seq0:+:1(b):A:."));
        assert_ne!(
            parse("seq0:+:1(b):A:A"),
            Error::Identical(dna::Nucleotide::C)
        );

        let rna = "seq0:+:1(b):U:U"
            .parse::<Variant<rna::Nucleotide>>()
            .unwrap_err();
        assert_eq!(rna, Error::Identical(rna::Nucleotide::U));
    }

    /// A nucleotide whose parse error deliberately implements neither
    /// `PartialEq` nor `Eq`.
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    enum Glyph {
        X,
        Y,
    }

    #[derive(Debug)]
    struct GlyphError(String);

    impl std::fmt::Display for GlyphError {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            write!(f, "invalid glyph `{}`", self.0)
        }
    }

    impl std::fmt::Display for Glyph {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            match self {
                Glyph::X => f.write_str("X"),
                Glyph::Y => f.write_str("Y"),
            }
        }
    }

    impl FromStr for Glyph {
        type Err = GlyphError;

        fn from_str(s: &str) -> Result<Self, Self::Err> {
            match s {
                "X" => Ok(Glyph::X),
                "Y" => Ok(Glyph::Y),
                other => Err(GlyphError(other.to_owned())),
            }
        }
    }

    impl Nucleotide for Glyph {
        fn kind(&self) -> omics_molecule::compound::Kind {
            omics_molecule::compound::Kind::Purine
        }
    }

    #[test]
    fn it_supports_nucleotides_with_non_comparable_parse_errors()
    -> Result<(), Box<dyn std::error::Error>> {
        let variant = "seq0:+:1(b):X:Y".parse::<Variant<Glyph>>()?;
        assert_eq!(variant.reference(), Glyph::X);
        assert_eq!(variant.alternate(), Glyph::Y);
        assert_eq!(variant.to_string(), "seq0:+:1(b):X:Y");

        let coordinate = "seq0:+:1".parse::<Coordinate<Base>>()?;
        assert_eq!(Variant::try_new(coordinate, Glyph::X, Glyph::Y)?, variant);

        let err = "seq0:+:1(b):Z:Y".parse::<Variant<Glyph>>().unwrap_err();
        assert!(matches!(
            err,
            Error::Parse(ParseError::ReferenceNucleotide(GlyphError(ref glyph))) if glyph == "Z"
        ));
        assert_eq!(
            err.to_string(),
            "reference nucleotide error: invalid glyph `Z`"
        );

        Ok(())
    }
}
