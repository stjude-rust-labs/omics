//! Shared conventions for the `omics` family of crates.
//!
//! Several component crates read and write values as compact strings, such
//! as the coordinate `seq0:+:10` or the insertion `seq0:+:100(i):.:AT`. This
//! crate defines the pieces of that text format that are shared between
//! crates, so the crates that use them parse and print them the same way.
//!
//! * [`FIELD_SEPARATOR`] separates the fields of these strings.
//!   `omics-coordinate` uses it for coordinates and intervals, `omics-molecule`
//!   uses it for nucleotide relations, and `omics-variation` uses it for
//!   variants, breakends, and copy-number variants.
//! * [`MISSING_TOKEN`] fills a field that has no value, such as the empty
//!   reference allele of an insertion. `omics-molecule` uses it for the missing
//!   side of a nucleotide relation, and `omics-variation` uses it for empty
//!   allele fields. A plain `Sequence` does not use it: an empty sequence
//!   displays and parses as the empty string (`""`).
//!
//! Most users do not need this crate directly, because the crates above
//! already use these values when they parse and display their types.
//!
//! # Examples
//!
//! ```
//! use omics_core::FIELD_SEPARATOR;
//! use omics_core::MISSING_TOKEN;
//!
//! let fields = "seq0:+:100(i):.:AT"
//!     .split(FIELD_SEPARATOR)
//!     .collect::<Vec<_>>();
//!
//! assert_eq!(fields, ["seq0", "+", "100(i)", ".", "AT"]);
//! assert_eq!(fields[3], MISSING_TOKEN);
//! ```

/// The separator between the fields of a compact string, such as the
/// coordinate `seq0:+:10`.
pub const FIELD_SEPARATOR: &str = ":";

/// The token that fills a field with no value, such as the empty reference
/// allele of the insertion `seq0:+:100(i):.:AT`.
pub const MISSING_TOKEN: &str = ".";
