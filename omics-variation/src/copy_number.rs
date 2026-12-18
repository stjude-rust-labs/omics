//! Copy-number variants.

use std::cmp::Ordering;
use std::convert::Infallible;
use std::fmt;
use std::num::NonZeroU32;
use std::str::FromStr;

use omics_coordinate::Contig;
use omics_coordinate::Span;
use omics_coordinate::contig;
use omics_coordinate::span;
use omics_coordinate::span::Direction;
use omics_coordinate::system::Interbase;
use omics_core::FIELD_SEPARATOR;
use thiserror::Error;

/// The copy-number change relative to the reference ploidy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Change {
    /// The observed copy number is below the reference ploidy.
    Loss,
    /// The observed copy number matches the reference ploidy.
    Reference,
    /// The observed copy number is above the reference ploidy.
    Gain,
}

/// An absolute copy count.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Count(u32);

impl Count {
    /// Creates a copy count from a raw integer value.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    ///
    /// let count = Count::new(3);
    /// assert_eq!(count.get(), 3);
    /// ```
    pub const fn new(count: u32) -> Self {
        Self(count)
    }

    /// Gets the raw copy count.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    ///
    /// assert_eq!(Count::new(0).get(), 0);
    /// assert_eq!(Count::new(3).get(), 3);
    /// ```
    pub const fn get(self) -> u32 {
        self.0
    }

    /// Attempts to construct a count from a base-2 logarithmic ratio.
    ///
    /// This is the exact inverse of [`Count::log2`]. The ratio must map
    /// back to an integral count within floating-point tolerance, so a measured
    /// ratio such as `0.58` at diploid ploidy is rejected rather than
    /// rounded to the nearest count. Negative infinity maps to zero copies.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::LogarithmicError;
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// let count = Count::new(3);
    /// let log2 = count.log2(Ploidy::DIPLOID);
    /// assert_eq!(Count::try_from_log2(log2, Ploidy::DIPLOID)?, count);
    ///
    /// assert_eq!(
    ///     Count::try_from_log2(0.58, Ploidy::DIPLOID),
    ///     Err(LogarithmicError::NonIntegral)
    /// );
    /// assert_eq!(
    ///     Count::try_from_log2(f64::NEG_INFINITY, Ploidy::DIPLOID)?,
    ///     Count::new(0)
    /// );
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_from_log2(value: f64, ploidy: Ploidy) -> Result<Self, LogarithmicError> {
        Self::try_from_logarithmic(value, ploidy, LogarithmicBase::Two)
    }

    /// Attempts to construct a count from a base-10 logarithmic ratio.
    ///
    /// This is the exact inverse of [`Count::log10`]. The ratio must map
    /// back to an integral count within floating-point tolerance, so a measured
    /// ratio such as `0.17` at diploid ploidy is rejected rather than
    /// rounded to the nearest count. Negative infinity maps to zero copies.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::LogarithmicError;
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// let count = Count::new(3);
    /// let log10 = count.log10(Ploidy::DIPLOID);
    /// assert_eq!(Count::try_from_log10(log10, Ploidy::DIPLOID)?, count);
    ///
    /// assert_eq!(
    ///     Count::try_from_log10(0.17, Ploidy::DIPLOID),
    ///     Err(LogarithmicError::NonIntegral)
    /// );
    /// assert_eq!(
    ///     Count::try_from_log10(f64::NEG_INFINITY, Ploidy::DIPLOID)?,
    ///     Count::new(0)
    /// );
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_from_log10(value: f64, ploidy: Ploidy) -> Result<Self, LogarithmicError> {
        Self::try_from_logarithmic(value, ploidy, LogarithmicBase::Ten)
    }

    /// Gets the base-2 logarithmic ratio relative to the ploidy baseline.
    ///
    /// A count of zero returns negative infinity.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// assert_eq!(Count::new(4).log2(Ploidy::DIPLOID), 1.0);
    /// assert_eq!(Count::new(2).log2(Ploidy::DIPLOID), 0.0);
    /// assert_eq!(Count::new(0).log2(Ploidy::DIPLOID), f64::NEG_INFINITY);
    /// ```
    pub fn log2(self, ploidy: Ploidy) -> f64 {
        let ratio = f64::from(self.get()) / f64::from(ploidy.get());
        ratio.log2()
    }

    /// Gets the base-10 logarithmic ratio relative to the ploidy baseline.
    ///
    /// A count of zero returns negative infinity.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// assert_eq!(Count::new(20).log10(Ploidy::DIPLOID), 1.0);
    /// assert_eq!(Count::new(2).log10(Ploidy::DIPLOID), 0.0);
    /// assert_eq!(Count::new(0).log10(Ploidy::DIPLOID), f64::NEG_INFINITY);
    /// ```
    pub fn log10(self, ploidy: Ploidy) -> f64 {
        let ratio = f64::from(self.get()) / f64::from(ploidy.get());
        ratio.log10()
    }

    /// Converts a logarithmic ratio at the given base into an absolute count.
    fn try_from_logarithmic(
        value: f64,
        ploidy: Ploidy,
        base: LogarithmicBase,
    ) -> Result<Self, LogarithmicError> {
        if value.is_nan() {
            return Err(LogarithmicError::NotANumber);
        }

        if value == f64::NEG_INFINITY {
            return Ok(Self::new(0));
        }

        if value == f64::INFINITY {
            return Err(LogarithmicError::PositiveInfinity);
        }

        let rounded = (f64::from(ploidy.get()) * base.powf(value)).round();
        if rounded == 0.0 {
            return Err(LogarithmicError::Underflow);
        }

        if rounded > f64::from(u32::MAX) {
            return Err(LogarithmicError::Overflow);
        }

        // Compare in logarithmic space so that the rounding error in `value`,
        // which grows with its magnitude, does not reject an integral count.
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "rounded is an exact integer in 1.0..=u32::MAX as f64"
        )]
        let count = Self::new(rounded as u32);
        let expected = match base {
            LogarithmicBase::Two => count.log2(ploidy),
            LogarithmicBase::Ten => count.log10(ploidy),
        };

        let tolerance = 8.0 * f64::EPSILON * value.abs().max(1.0);
        if (expected - value).abs() > tolerance {
            return Err(LogarithmicError::NonIntegral);
        }

        Ok(count)
    }
}

/// A positive baseline ploidy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Ploidy(NonZeroU32);

impl Ploidy {
    /// The diploid baseline.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// assert_eq!(Ploidy::DIPLOID.get(), 2);
    /// ```
    pub const DIPLOID: Self = Self(NonZeroU32::new(2).unwrap());
    /// The haploid baseline.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// assert_eq!(Ploidy::HAPLOID.get(), 1);
    /// ```
    pub const HAPLOID: Self = Self(NonZeroU32::MIN);

    /// Attempts to create a ploidy from a raw integer value.
    ///
    /// A ploidy of zero returns [`PloidyError::Zero`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::PloidyError;
    ///
    /// assert_eq!(Ploidy::try_new(2)?, Ploidy::DIPLOID);
    /// assert_eq!(Ploidy::try_new(0), Err(PloidyError::Zero));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub const fn try_new(value: u32) -> Result<Self, PloidyError> {
        match NonZeroU32::new(value) {
            Some(value) => Ok(Self(value)),
            None => Err(PloidyError::Zero),
        }
    }

    /// Gets the raw ploidy value.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// assert_eq!(Ploidy::HAPLOID.get(), 1);
    /// assert_eq!(Ploidy::try_new(4)?.get(), 4);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub const fn get(self) -> u32 {
        self.0.get()
    }
}

/// An error related to ploidy construction.
#[derive(Error, Debug, Clone, Copy, PartialEq, Eq)]
pub enum PloidyError {
    /// The ploidy was zero.
    #[error("ploidy cannot be zero")]
    Zero,
}

impl TryFrom<u32> for Ploidy {
    type Error = PloidyError;

    /// Attempts to create a ploidy from a raw integer value.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    ///
    /// let ploidy = Ploidy::try_from(3)?;
    /// assert_eq!(ploidy.get(), 3);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(value: u32) -> Result<Self, Self::Error> {
        Self::try_new(value)
    }
}

/// An error related to logarithmic conversion.
#[derive(Error, Debug, Clone, Copy, PartialEq, Eq)]
pub enum LogarithmicError {
    /// The logarithmic value was not a number.
    #[error("logarithmic copy-number value cannot be `nan`")]
    NotANumber,

    /// The logarithmic value was positive infinity.
    #[error("logarithmic copy-number value cannot be positive infinity")]
    PositiveInfinity,

    /// The logarithmic value underflowed below one copy.
    #[error("logarithmic copy-number value underflowed below one copy")]
    Underflow,

    /// The logarithmic value overflowed the supported count range.
    #[error("logarithmic copy-number value overflowed the `u32` count range")]
    Overflow,

    /// The logarithmic value did not map to an integral count.
    #[error("logarithmic copy-number value did not map to an integral count")]
    NonIntegral,
}

/// An error related to logarithmic variant construction.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum LogarithmicVariantError {
    /// The logarithmic copy count was invalid.
    #[error(transparent)]
    Logarithmic(#[from] LogarithmicError),

    /// The variant interval was invalid.
    #[error(transparent)]
    Variant(#[from] Error),
}

/// A logarithmic base used for copy-number conversion.
#[derive(Debug, Clone, Copy)]
enum LogarithmicBase {
    /// Base 2 ratios.
    Two,
    /// Base 10 ratios.
    Ten,
}

impl LogarithmicBase {
    /// Raises the selected base to the provided exponent.
    fn powf(self, value: f64) -> f64 {
        match self {
            Self::Two => 2.0_f64.powf(value),
            Self::Ten => 10.0_f64.powf(value),
        }
    }
}

/// An error related to a copy-number variant.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum Error {
    /// The contig failed to parse.
    #[error(transparent)]
    Contig(#[from] contig::Error),

    /// The `(start, end)` pair did not form an interbase span.
    ///
    /// Interbase spans accept every pair of positions, so no supported input
    /// produces this error today.
    #[error(transparent)]
    Span(#[from] span::Error),

    /// The span is stationary, so the region is empty.
    #[error("copy-number region cannot be empty")]
    EmptyRegion,

    /// The span is descending, so the region end precedes the start.
    #[error("copy-number region end must be greater than start")]
    ReversedRegion,
}

/// An error related to parsing a copy-number variant.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum ParseError {
    /// The variant did not match the canonical copy-number form.
    #[error("invalid copy-number format: `{0}`")]
    Format(String),

    /// The position range did not end with the interbase qualifier.
    #[error("copy-number range `{region}` must end with `(i)` for an interbase coordinate")]
    Qualifier {
        /// The offending range token.
        region: String,
    },

    /// The region did not parse as an interbase span.
    #[error("invalid copy-number span: `{region}`")]
    Span {
        /// The offending region token.
        region: String,

        /// The underlying span error.
        #[source]
        source: span::Error,
    },

    /// The contig failed to parse.
    #[error(transparent)]
    Contig(#[from] contig::Error),

    /// The copy count failed to parse.
    #[error("invalid copy-number count: `{copies}`")]
    Copies {
        /// The offending count token.
        copies: String,
    },

    /// The ploidy failed to parse as a positive integer.
    #[error("invalid copy-number ploidy: `{ploidy}`")]
    Ploidy {
        /// The offending ploidy token.
        ploidy: String,
    },

    /// The ploidy was zero.
    #[error("copy-number ploidy cannot be zero")]
    ZeroPloidy,

    /// The span is stationary, so the region is empty.
    #[error("copy-number region cannot be empty")]
    EmptyRegion,

    /// The span is descending, so the region end precedes the start.
    #[error("copy-number region end must be greater than start")]
    ReversedRegion,
}

impl From<Infallible> for Error {
    fn from(value: Infallible) -> Self {
        match value {}
    }
}

/// A strandless, half-open copy-number variant.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Variant {
    /// The contig containing the affected region.
    contig: Contig,
    /// The ascending interbase span of the affected region.
    span: Span<Interbase>,
    /// The observed copy count over the region.
    count: Count,
    /// The reference ploidy for the region.
    ploidy: Ploidy,
}

impl Variant {
    /// Attempts to create a new copy-number variant.
    ///
    /// The `contig` is a [`Contig`] or a name such as `"seq0"`.
    ///
    /// The `span` is a [`Span<Interbase>`](Span) or a `(start, end)` pair of
    /// interbase positions, and it must be ascending. A stationary span returns
    /// [`Error::EmptyRegion`], and a descending span returns
    /// [`Error::ReversedRegion`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Contig;
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::Variant;
    ///
    /// let span = Span::<Interbase>::try_new(100, 200)?;
    /// let variant = Variant::try_new("seq0", span, 3, Ploidy::DIPLOID)?;
    ///
    /// assert_eq!(variant.span(), span);
    /// assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
    ///
    /// // A `(start, end)` pair is read as interbase positions.
    /// let pair = Variant::try_new("seq0", (100, 200), 3, Ploidy::DIPLOID)?;
    /// assert_eq!(pair, variant);
    ///
    /// // An existing contig can be passed directly.
    /// let contig = Contig::try_new("seq0")?;
    /// let typed = Variant::try_new(contig, span, 3, Ploidy::DIPLOID)?;
    /// assert_eq!(typed, variant);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// Coordinates from 1-based, closed sources such as SEG files or a VCF
    /// `POS` and `END` describe an in-base span. Convert that span with
    /// [`Span::into_equivalent_interbase`] rather than passing its numbers to
    /// an interbase span directly.
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::Variant;
    ///
    /// // A segment over bases 101 through 200 in 1-based, closed coordinates.
    /// let span = Span::<Base>::try_new(101, 200)?.into_equivalent_interbase();
    /// let variant = Variant::try_new("seq0", span, 3, Ploidy::DIPLOID)?;
    ///
    /// assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_new<C, S>(contig: C, span: S, copies: u32, ploidy: Ploidy) -> Result<Self, Error>
    where
        C: TryInto<Contig>,
        S: TryInto<Span<Interbase>>,
        Error: From<C::Error> + From<S::Error>,
    {
        let contig = contig.try_into()?;
        let span = span.try_into()?;

        match span.direction() {
            Direction::Ascending => {}
            Direction::Stationary => return Err(Error::EmptyRegion),
            Direction::Descending => return Err(Error::ReversedRegion),
        }

        Ok(Self {
            contig,
            span,
            count: Count::new(copies),
            ploidy,
        })
    }

    /// Attempts to create a copy-number variant from a base-2 logarithmic
    /// ratio.
    ///
    /// The ratio is converted with [`Count::try_from_log2`], so it must map
    /// exactly to an integral count. The `span` follows the same rules as in
    /// [`Variant::try_new`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::Variant;
    ///
    /// let log2 = Count::new(3).log2(Ploidy::DIPLOID);
    /// let variant = Variant::try_from_log2("seq0", (100, 200), log2, Ploidy::DIPLOID)?;
    ///
    /// assert_eq!(variant.count(), Count::new(3));
    /// assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_from_log2<C, S>(
        contig: C,
        span: S,
        value: f64,
        ploidy: Ploidy,
    ) -> Result<Self, LogarithmicVariantError>
    where
        C: TryInto<Contig>,
        S: TryInto<Span<Interbase>>,
        Error: From<C::Error> + From<S::Error>,
    {
        let count = Count::try_from_log2(value, ploidy)?;
        Ok(Self::try_from_count(contig, span, count, ploidy)?)
    }

    /// Attempts to create a copy-number variant from a base-10 logarithmic
    /// ratio.
    ///
    /// The ratio is converted with [`Count::try_from_log10`], so it must map
    /// exactly to an integral count. The `span` follows the same rules as in
    /// [`Variant::try_new`].
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Count;
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::Variant;
    ///
    /// let log10 = Count::new(3).log10(Ploidy::DIPLOID);
    /// let variant = Variant::try_from_log10("seq0", (100, 200), log10, Ploidy::DIPLOID)?;
    ///
    /// assert_eq!(variant.count(), Count::new(3));
    /// assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_from_log10<C, S>(
        contig: C,
        span: S,
        value: f64,
        ploidy: Ploidy,
    ) -> Result<Self, LogarithmicVariantError>
    where
        C: TryInto<Contig>,
        S: TryInto<Span<Interbase>>,
        Error: From<C::Error> + From<S::Error>,
    {
        let count = Count::try_from_log10(value, ploidy)?;
        Ok(Self::try_from_count(contig, span, count, ploidy)?)
    }

    /// Attempts to create a new copy-number variant from a validated count.
    fn try_from_count<C, S>(contig: C, span: S, count: Count, ploidy: Ploidy) -> Result<Self, Error>
    where
        C: TryInto<Contig>,
        S: TryInto<Span<Interbase>>,
        Error: From<C::Error> + From<S::Error>,
    {
        Self::try_new(contig, span, count.get(), ploidy)
    }

    /// Gets the contig this variant sits on.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.contig().as_str(), "seq0");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn contig(&self) -> &Contig {
        &self.contig
    }

    /// Gets the interbase span of the affected region.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_coordinate::Span;
    /// # use omics_coordinate::system::Interbase;
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.span(), Span::<Interbase>::try_new(100, 200)?);
    /// assert_eq!(variant.span().count_entities(), 100);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn span(&self) -> Span<Interbase> {
        self.span
    }

    /// Gets the number of copies.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_variation::copy_number::Count;
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.count(), Count::new(3));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn count(&self) -> Count {
        self.count
    }

    /// Gets the reference ploidy.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_variation::copy_number::Ploidy;
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.ploidy(), Ploidy::DIPLOID);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn ploidy(&self) -> Ploidy {
        self.ploidy
    }

    /// Classifies the variant against its stored reference ploidy.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Change;
    /// use omics_variation::copy_number::Variant;
    ///
    /// let loss = "seq0:100-200(i):1/2".parse::<Variant>()?;
    /// let reference = "seq0:100-200(i):2/2".parse::<Variant>()?;
    /// let gain = "seq0:100-200(i):3/2".parse::<Variant>()?;
    ///
    /// assert_eq!(loss.change(), Change::Loss);
    /// assert_eq!(reference.change(), Change::Reference);
    /// assert_eq!(gain.change(), Change::Gain);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn change(&self) -> Change {
        match self.count.get().cmp(&self.ploidy.get()) {
            Ordering::Less => Change::Loss,
            Ordering::Equal => Change::Reference,
            Ordering::Greater => Change::Gain,
        }
    }

    /// Gets the base-2 logarithmic ratio relative to the reference ploidy.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):4/2".parse::<Variant>()?;
    /// assert_eq!(variant.log2(), 1.0);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn log2(&self) -> f64 {
        self.count.log2(self.ploidy)
    }

    /// Gets the base-10 logarithmic ratio relative to the reference ploidy.
    ///
    /// # Examples
    ///
    /// ```
    /// # use omics_variation::copy_number::Variant;
    /// let variant = "seq0:100-200(i):20/2".parse::<Variant>()?;
    /// assert_eq!(variant.log10(), 1.0);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn log10(&self) -> f64 {
        self.count.log10(self.ploidy)
    }
}

impl FromStr for Variant {
    type Err = ParseError;

    /// Parses a variant from its canonical `contig:start-end(i):copies/ploidy`
    /// form.
    ///
    /// Fields parse from the right, so contigs may contain the `:` separator.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Variant;
    ///
    /// let variant = "chr1:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.contig().as_str(), "chr1");
    /// assert_eq!(variant.count().get(), 3);
    ///
    /// let variant = "GL000195.1:100-200(i):3/2".parse::<Variant>()?;
    /// assert_eq!(variant.contig().as_str(), "GL000195.1");
    /// assert!("assembly:chr1:100-200(i):3/2".parse::<Variant>().is_err());
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        let Some((contig_and_range, copies_and_ploidy)) = value.rsplit_once(FIELD_SEPARATOR) else {
            return Err(ParseError::Format(value.to_string()));
        };
        let Some((contig, range)) = contig_and_range.rsplit_once(FIELD_SEPARATOR) else {
            return Err(ParseError::Format(value.to_string()));
        };
        let Some((copies, ploidy)) = copies_and_ploidy.split_once('/') else {
            return Err(ParseError::Format(value.to_string()));
        };

        if copies.is_empty() || ploidy.is_empty() || ploidy.contains('/') {
            return Err(ParseError::Format(value.to_string()));
        }

        let region = range
            .strip_suffix("(i)")
            .ok_or_else(|| ParseError::Qualifier {
                region: range.to_string(),
            })?;

        let span = region
            .parse::<Span<Interbase>>()
            .map_err(|source| ParseError::Span {
                region: region.to_string(),
                source,
            })?;

        let copies = copies.parse::<u32>().map_err(|_| ParseError::Copies {
            copies: copies.to_string(),
        })?;
        let ploidy = ploidy.parse::<u32>().map_err(|_| ParseError::Ploidy {
            ploidy: ploidy.to_string(),
        })?;
        let ploidy = Ploidy::try_new(ploidy).map_err(|_| ParseError::ZeroPloidy)?;

        Variant::try_new(contig, span, copies, ploidy).map_err(|err| match err {
            Error::Contig(err) => ParseError::Contig(err),
            Error::Span(source) => ParseError::Span {
                region: region.to_string(),
                source,
            },
            Error::EmptyRegion => ParseError::EmptyRegion,
            Error::ReversedRegion => ParseError::ReversedRegion,
        })
    }
}

impl fmt::Display for Variant {
    /// Formats the variant in its canonical
    /// `contig:start-end(i):copies/ploidy` form.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_variation::copy_number::Ploidy;
    /// use omics_variation::copy_number::Variant;
    ///
    /// let variant = Variant::try_new("seq0", (100, 200), 3, Ploidy::DIPLOID)?;
    /// assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{contig}{sep}{span}(i){sep}{copies}/{ploidy}",
            contig = self.contig,
            span = self.span,
            copies = self.count.get(),
            ploidy = self.ploidy.get(),
            sep = FIELD_SEPARATOR,
        )
    }
}
