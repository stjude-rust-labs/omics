//! The base coordinate system.

use super::sealed::Sealed;
use super::sealed::Token;
use crate::Position;
use crate::Span;
use crate::position::Number;
use crate::system::System;

////////////////////////////////////////////////////////////////////////////////////////
// Assertions
////////////////////////////////////////////////////////////////////////////////////////

const _: () = {
    use std::mem::size_of;

    // This should never take up any space.
    assert!(size_of::<Base>() == 0);
};

////////////////////////////////////////////////////////////////////////////////////////
// Base coordinate system
////////////////////////////////////////////////////////////////////////////////////////

/// The base coordinate system.
///
/// This coordinate system is also known as the "1-based, fully-closed"
/// coordinate system.
#[derive(Copy, Clone, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Base;

impl Base {
    /// A static string representing the name of the base coordinate system.
    pub const NAME: &str = "base coordinate system";
}

impl System for Base {}

impl Sealed for Base {
    const __OMICS_MIN_POSITION: Number = 1;
    const __OMICS_SYSTEM_NAME: &'static str = Base::NAME;

    fn __omics_span_contains_entity(
        _: Token,
        span: &Span<Base>,
        position: &Position<Base>,
    ) -> bool {
        span.contains_position(position)
    }

    fn __omics_span_count_entities(_: Token, span: &Span<Base>) -> Number {
        span.start().distance_unchecked(span.end()) + 1
    }

    fn __omics_span_is_empty(_: Token, _: &Span<Base>) -> bool {
        false
    }
}

impl std::fmt::Display for Base {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", Self::NAME)
    }
}
