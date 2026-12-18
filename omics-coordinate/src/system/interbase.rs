//! The interbase coordinate system.

use super::sealed::Sealed;
use super::sealed::Token;
use crate::Position;
use crate::Span;
use crate::position;
use crate::position::Number;
use crate::span::Direction;
use crate::system::Base;
use crate::system::System;

////////////////////////////////////////////////////////////////////////////////////////
// Assertions
////////////////////////////////////////////////////////////////////////////////////////

const _: () = {
    use std::mem::size_of;

    // This should never take up any space.
    assert!(size_of::<Interbase>() == 0);
};

////////////////////////////////////////////////////////////////////////////////////////
// Interbase coordinate system
////////////////////////////////////////////////////////////////////////////////////////

/// The interbase coordinate system.
///
/// This coordinate system is also known as the "0-based, half-open" coordinate
/// system.
#[derive(Copy, Clone, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Interbase;

impl Interbase {
    /// A static string representing the name of the interbase coordinate
    /// system.
    pub const NAME: &str = "interbase coordinate system";
}

impl System for Interbase {}

impl Sealed for Interbase {
    fn name(_: Token) -> &'static str {
        Interbase::NAME
    }

    fn try_new_position(_: Token, value: Number) -> Result<Position<Interbase>, position::Error> {
        Ok(Position::<Interbase>::new(value))
    }

    fn span_contains_entity(_: Token, span: &Span<Interbase>, position: &Position<Base>) -> bool {
        let (start, end, entity) = (span.start().get(), span.end().get(), position.get());

        match span.direction() {
            Direction::Ascending => start < entity && entity <= end,
            Direction::Stationary => false,
            Direction::Descending => end < entity && entity <= start,
        }
    }

    fn span_count_entities(_: Token, span: &Span<Interbase>) -> Number {
        span.start().distance_unchecked(span.end())
    }

    fn span_is_empty(_: Token, span: &Span<Interbase>) -> bool {
        span.start() == span.end()
    }
}

impl std::fmt::Display for Interbase {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", Self::NAME)
    }
}
