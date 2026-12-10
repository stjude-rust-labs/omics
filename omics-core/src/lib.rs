//! Shared conventions for the `omics` family of crates.
//!
//! Several component crates read and write values as compact strings, such
//! as the coordinate `seq0:+:10` or the insertion `seq0:+:100(i):.:AT`. This
//! crate defines the pieces of that text format that are shared between
//! crates, so the crates that use them parse and print them the same way.
//!
//! * [`VARIANT_SEPARATOR`] separates the fields of these strings.
//!   `omics-coordinate` uses it for coordinates and intervals, `omics-molecule`
//!   uses it for nucleotide relations, and `omics-variation` uses it for
//!   variants.
//! * [`MISSING_NUCLEOTIDE`] stands for an empty allele, such as the missing
//!   reference side of an insertion. `omics-molecule` uses it for sequences and
//!   nucleotide relations, and variants inherit it through those types.
//!
//! Most users do not need this crate directly, because the crates above
//! already use these values when they parse and display their types.
//!
//! # Examples
//!
//! ```
//! use omics_core::MISSING_NUCLEOTIDE;
//! use omics_core::VARIANT_SEPARATOR;
//!
//! let fields = "seq0:+:100(i):.:AT"
//!     .split(VARIANT_SEPARATOR)
//!     .collect::<Vec<_>>();
//!
//! assert_eq!(fields, ["seq0", "+", "100(i)", ".", "AT"]);
//! assert_eq!(fields[3], MISSING_NUCLEOTIDE);
//! ```

/// The separator character between elements within a variant.
pub const VARIANT_SEPARATOR: &str = ":";

/// The character representing a missing nucleotide.
pub const MISSING_NUCLEOTIDE: &str = ".";
