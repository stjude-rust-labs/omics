//! Genomic coordinate systems.
//!
//! The [`System`] trait is sealed. The only coordinate systems are [`Base`]
//! and [`Interbase`], so generic code can rely on `S: System` alone to build
//! and use positions, coordinates, spans, and intervals.

pub mod base;
pub mod interbase;

use std::fmt::Debug;
use std::fmt::Display;
use std::hash::Hash;

pub use base::Base;
pub use interbase::Interbase;

/// Hooks for the behavior that differs between coordinate systems.
///
/// The trait is public inside a private module, so other crates cannot name
/// or implement it, which seals [`System`]. Generic code can still reach a
/// supertrait's items through an `S: System` bound, so every hook method takes
/// a [`Token`](sealed::Token) that only this crate can construct. Every item
/// also has an `__omics` prefix so it cannot collide with the items of a
/// downstream trait, such as a `name()` function, in an `S: System` context.
mod sealed {
    use crate::Position;
    use crate::Span;
    use crate::position::Number;
    use crate::system::Base;

    /// A value that only this crate can construct.
    ///
    /// Requiring it keeps the [`Sealed`] hook methods callable only from
    /// within this crate.
    #[derive(Clone, Copy, Debug)]
    pub struct Token;

    /// The sealed supertrait of [`System`](super::System).
    pub trait Sealed {
        /// The name of the coordinate system used in error messages.
        const __OMICS_SYSTEM_NAME: &'static str;

        /// The smallest valid position value in this coordinate system.
        const __OMICS_MIN_POSITION: Number;

        /// Returns whether the span contains the in-base entity at the given
        /// position.
        fn __omics_span_contains_entity(
            _: Token,
            span: &Span<Self>,
            position: &Position<Base>,
        ) -> bool
        where
            Self: super::System;

        /// Counts the entities contained in the span.
        fn __omics_span_count_entities(_: Token, span: &Span<Self>) -> Number
        where
            Self: super::System;

        /// Returns whether the span contains no entities.
        fn __omics_span_is_empty(_: Token, span: &Span<Self>) -> bool
        where
            Self: super::System;
    }
}

pub(crate) use sealed::Token;

/// A coordinate system.
///
/// This trait is sealed and implemented only by [`Base`] and [`Interbase`].
pub trait System:
    sealed::Sealed + Copy + Clone + Default + Debug + Display + Eq + Ord + Hash
{
}
