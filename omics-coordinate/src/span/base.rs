//! Base spans.

use crate::Position;
use crate::position::Number;
use crate::span::Direction;
use crate::system::Base;
use crate::system::Interbase;

/// A base span.
pub type Span = crate::Span<Base>;

impl Span {
    /// Consumes `self` and returns the equivalent interbase span.
    ///
    /// An ascending in-base span from `start` to `end` becomes the interbase
    /// span from `start - 1` to `end`. A descending span becomes the interbase
    /// span from `start` to `end - 1`, which matches how a negative-strand
    /// [`Interval`](crate::Interval) converts. A stationary span holds one
    /// entity but has no direction of its own, so it converts as ascending.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let ascending = Span::<Base>::try_new(1, 1000)?;
    /// assert_eq!(
    ///     ascending.into_equivalent_interbase(),
    ///     Span::<Interbase>::try_new(0, 1000)?
    /// );
    ///
    /// let descending = Span::<Base>::try_new(1000, 1)?;
    /// assert_eq!(
    ///     descending.into_equivalent_interbase(),
    ///     Span::<Interbase>::try_new(1000, 0)?
    /// );
    ///
    /// let stationary = Span::<Base>::try_new(5, 5)?;
    /// assert_eq!(
    ///     stationary.into_equivalent_interbase(),
    ///     Span::<Interbase>::try_new(4, 5)?
    /// );
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn into_equivalent_interbase(self) -> crate::Span<Interbase> {
        let direction = self.direction();
        let (start, end) = self.into_positions();
        let (start, end) = (start.get(), end.get());

        // In-base positions start at one, so neither subtraction can underflow.
        let (start, end) = match direction {
            Direction::Ascending | Direction::Stationary => (start - 1, end),
            Direction::Descending => (start, end - 1),
        };

        crate::Span::from((
            Position::<Interbase>::new(start),
            Position::<Interbase>::new(end),
        ))
    }
}

impl super::r#trait::Span<Base> for Span {
    fn contains_entity(&self, position: &Position<Base>) -> bool {
        self.contains_position(position)
    }

    fn count_entities(&self) -> Number {
        self.start().distance_unchecked(self.end()) + 1
    }

    fn is_empty(&self) -> bool {
        false
    }
}
