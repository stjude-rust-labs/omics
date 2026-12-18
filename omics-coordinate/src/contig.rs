//! Contiguous molecules.

use std::convert::Infallible;
use std::sync::Arc;

use omics_core::FIELD_SEPARATOR;
use thiserror::Error;

////////////////////////////////////////////////////////////////////////////////////////
// Errors
////////////////////////////////////////////////////////////////////////////////////////

/// An error related to a contig.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum Error {
    /// An empty contig name was provided.
    #[error("contig name cannot be empty")]
    Empty,

    /// A contig name contained a reserved serialization delimiter.
    #[error("contig name `{value}` cannot contain reserved delimiter `{character}`")]
    InvalidCharacter {
        /// The rejected contig name.
        value: String,
        /// The reserved delimiter character found in `value`.
        character: char,
    },
}

impl From<Infallible> for Error {
    fn from(value: Infallible) -> Self {
        match value {}
    }
}

/// A [`Result`](std::result::Result) with an [`Error`](enum@Error).
pub type Result<T> = std::result::Result<T, Error>;

////////////////////////////////////////////////////////////////////////////////////////
// Contig
////////////////////////////////////////////////////////////////////////////////////////

/// A named, contiguous molecule within a genome.
///
/// Internally, a contig wraps an `Arc<str>`, making `clone` operations
/// `O(1)` (an atomic reference count increment rather than a heap
/// allocation).
///
/// Notably, the internal representation of [`Contig`] may change in the future
/// (though the interface to this type will remain stable with respect to
/// [semantic versioning](https://semver.org/)).
///
/// For a more in-depth discussion on this, please see [this section of the
/// docs](crate#contigs).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Contig(Arc<str>);

impl Contig {
    /// Attempts to create a new contig.
    ///
    /// Returns an error if the contig name is empty or contains a reserved
    /// serialization delimiter: [`omics_core::FIELD_SEPARATOR`] (`':'`, which
    /// also forbids `"::"`) or `';'`.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Contig;
    ///
    /// let contig = Contig::try_new("chr1")?;
    /// assert_eq!(contig.as_str(), "chr1");
    ///
    /// // Empty contig names and reserved delimiters are rejected
    /// assert!(Contig::try_new("").is_err());
    /// assert!(Contig::try_new("chr1:1").is_err());
    /// assert!(Contig::try_new("chr1;chr2").is_err());
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_new(value: impl Into<String>) -> Result<Self> {
        let s: String = value.into();
        if s.is_empty() {
            return Err(Error::Empty);
        }
        if let Some(character) = s
            .chars()
            .find(|&ch| FIELD_SEPARATOR.contains(ch) || ch == ';')
        {
            return Err(Error::InvalidCharacter {
                value: s,
                character,
            });
        }
        Ok(Self(Arc::from(s)))
    }

    /// Creates a new contig without validating its name.
    ///
    /// This function is safe to call, but the caller is responsible for the
    /// non-empty and delimiter-free invariants that [`Contig::try_new`]
    /// enforces (no [`omics_core::FIELD_SEPARATOR`] / `':'`, `"::"`, or `';'`).
    /// An empty name or one containing reserved delimiters can serialize
    /// coordinates, intervals, and variants to strings such as `:+:1` that
    /// cannot be parsed back. Use [`Contig::try_new`] for untrusted input.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Contig;
    ///
    /// let contig = Contig::new_unchecked("chr1");
    /// assert_eq!(contig.as_str(), "chr1");
    /// ```
    pub fn new_unchecked(value: impl Into<String>) -> Self {
        Self(Arc::from(value.into()))
    }

    /// Returns a reference to the contig name as a string slice.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

////////////////////////////////////////////////////////////////////////////////////////
// Trait implementations
////////////////////////////////////////////////////////////////////////////////////////

impl std::fmt::Display for Contig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::str::FromStr for Contig {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self> {
        Self::try_new(s)
    }
}

impl TryFrom<&str> for Contig {
    type Error = Error;

    fn try_from(value: &str) -> Result<Self> {
        Self::try_new(value)
    }
}

impl TryFrom<String> for Contig {
    type Error = Error;

    fn try_from(value: String) -> Result<Self> {
        Self::try_new(value)
    }
}

impl std::ops::Deref for Contig {
    type Target = str;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn try_new_valid() {
        for name in ["chr1", "seq0", "X", "GL000195.1", "HLA-A", "chr1_random"] {
            let contig = Contig::try_new(name).expect("valid contig name");
            assert_eq!(contig.as_str(), name);
        }
    }

    #[test]
    fn try_new_empty() {
        let err = Contig::try_new("").expect_err("empty contig name should fail");
        assert_eq!(err, Error::Empty);
        assert_eq!(err.to_string(), "contig name cannot be empty");
    }

    #[test]
    fn try_new_invalid_delimiter() {
        for (value, character) in [("chr1:1", ':'), ("a::b", ':'), ("chr1;chr2", ';')] {
            let err = Contig::try_new(value).expect_err("delimiter in contig name should fail");
            assert_eq!(
                err,
                Error::InvalidCharacter {
                    value: value.to_owned(),
                    character,
                }
            );
            assert_eq!(
                err.to_string(),
                format!("contig name `{value}` cannot contain reserved delimiter `{character}`")
            );
        }
    }

    #[test]
    fn round_trip_valid_special_contigs() -> std::result::Result<(), Box<dyn std::error::Error>> {
        use crate::Coordinate;
        use crate::Interval;
        use crate::system::Base;
        use crate::system::Interbase;

        for name in ["GL000195.1", "HLA-A", "chr1_random"] {
            let coord_i = Coordinate::<Interbase>::try_new(name, "+", 10)?;
            assert_eq!(
                coord_i.to_string().parse::<Coordinate<Interbase>>()?,
                coord_i
            );

            let coord_b = Coordinate::<Base>::try_new(name, "-", 10)?;
            assert_eq!(coord_b.to_string().parse::<Coordinate<Base>>()?, coord_b);

            let interval_i = Interval::<Interbase>::try_new(name, "+", (10, 20))?;
            assert_eq!(
                interval_i.to_string().parse::<Interval<Interbase>>()?,
                interval_i
            );

            let interval_b = Interval::<Base>::try_new(name, "-", (20, 10))?;
            assert_eq!(
                interval_b.to_string().parse::<Interval<Base>>()?,
                interval_b
            );
        }

        Ok(())
    }

    #[test]
    fn new_unchecked() {
        let contig = Contig::new_unchecked("chr1");
        assert_eq!(contig.as_str(), "chr1");

        // new_unchecked allows empty strings (though not recommended)
        let contig = Contig::new_unchecked("");
        assert_eq!(contig.as_str(), "");
    }

    #[test]
    fn clone_is_shallow() {
        let a = Contig::new_unchecked("chr1");
        let b = a.clone();
        assert_eq!(a, b);
        // Both point to the same underlying `str`.
        assert!(std::ptr::eq(a.as_str(), b.as_str()));
    }

    #[test]
    fn parse() {
        let contig = "chr1".parse::<Contig>().expect("contig to parse");
        assert_eq!(contig.as_str(), "chr1");
    }

    #[test]
    fn parse_empty() {
        let err = "".parse::<Contig>().expect_err("empty string should fail");
        assert_eq!(err, Error::Empty);
    }

    #[test]
    fn try_from_str() {
        let contig = Contig::try_from("chr1").expect("valid contig");
        assert_eq!(contig.as_str(), "chr1");

        let err = Contig::try_from("").expect_err("empty should fail");
        assert_eq!(err, Error::Empty);
    }

    #[test]
    fn try_from_string() {
        let contig = Contig::try_from(String::from("chr1")).expect("valid contig");
        assert_eq!(contig.as_str(), "chr1");

        let err = Contig::try_from(String::from("")).expect_err("empty should fail");
        assert_eq!(err, Error::Empty);
    }
}
