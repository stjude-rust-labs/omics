//! The allele token codec shared by the variant string formats.
//!
//! A plain [`Sequence`] parses from and displays as its nucleotide characters,
//! so the empty sequence is the empty string. Variant strings instead write an
//! empty allele or insertion as [`MISSING_TOKEN`] and reject a blank field.
//! Small variants and structural adjacencies both route their sequence fields
//! through this module so the encoding is defined once.

use std::fmt;

use omics_core::MISSING_TOKEN;
use omics_molecule::compound::Nucleotide;
use omics_molecule::sequence;
use omics_molecule::sequence::Sequence;
use thiserror::Error;

/// An error encountered while parsing an allele token in a variant string.
#[derive(Error, Debug, Clone, PartialEq, Eq)]
pub enum AlleleTokenError {
    /// The token was blank. Use `.` for an empty allele.
    #[error("empty allele token (use `{MISSING_TOKEN}` for an empty allele)")]
    Empty,

    /// The token was not a valid nucleotide sequence.
    #[error(transparent)]
    Sequence(#[from] sequence::ParseError),
}

/// Parses an allele token, mapping [`MISSING_TOKEN`] to the empty sequence.
pub(crate) fn parse_token<N: Nucleotide>(token: &str) -> Result<Sequence<N>, AlleleTokenError> {
    match token {
        "" => Err(AlleleTokenError::Empty),
        MISSING_TOKEN => Ok(Sequence::empty()),
        token => Ok(token.parse()?),
    }
}

/// Formats a sequence as an allele token, writing [`MISSING_TOKEN`] when it is
/// empty.
pub(crate) fn format_token<N: Nucleotide>(sequence: &Sequence<N>) -> Token<'_, N> {
    Token(sequence)
}

/// A [`Display`](fmt::Display) adapter that writes a [`Sequence`] as an allele
/// token.
pub(crate) struct Token<'a, N: Nucleotide>(&'a Sequence<N>);

impl<N: Nucleotide> fmt::Display for Token<'_, N> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.is_empty() {
            f.write_str(MISSING_TOKEN)
        } else {
            write!(f, "{}", self.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use omics_molecule::polymer::dna;

    use super::*;

    #[test]
    fn it_parses_tokens() {
        assert_eq!(
            parse_token::<dna::Nucleotide>("."),
            Ok(dna::Sequence::empty())
        );
        assert_eq!(
            parse_token::<dna::Nucleotide>("AT"),
            Ok("AT".parse::<dna::Sequence>().unwrap())
        );
        assert_eq!(
            parse_token::<dna::Nucleotide>(""),
            Err(AlleleTokenError::Empty)
        );
        assert!(matches!(
            parse_token::<dna::Nucleotide>("A."),
            Err(AlleleTokenError::Sequence(_))
        ));
    }

    #[test]
    fn it_formats_tokens() {
        assert_eq!(format_token(&dna::Sequence::empty()).to_string(), ".");
        assert_eq!(
            format_token(&"AT".parse::<dna::Sequence>().unwrap()).to_string(),
            "AT"
        );
    }
}
