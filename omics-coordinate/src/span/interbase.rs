//! Interbase spans.

use crate::Position;
use crate::position::Number;
use crate::span::Direction;
use crate::system::Base;
use crate::system::Interbase;

/// An interbase span.
pub type Span = crate::Span<Interbase>;

impl Span {
    /// Consumes `self` and returns the equivalent in-base span.
    ///
    /// An ascending interbase span from `start` to `end` becomes the in-base
    /// span from `start + 1` to `end`. A descending span becomes the in-base
    /// span from `start` to `end + 1`, which matches how a negative-strand
    /// [`Interval`](crate::Interval) converts. Returns [`None`] when this span
    /// is stationary, because it contains no entities.
    ///
    /// A descending span that holds one entity converts to a stationary in-base
    /// span, and a stationary in-base span converts back as ascending, so that
    /// one case does not round-trip.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let ascending = Span::<Interbase>::try_new(0, 1000)?;
    /// assert_eq!(
    ///     ascending.into_equivalent_base(),
    ///     Some(Span::<Base>::try_new(1, 1000)?)
    /// );
    ///
    /// let descending = Span::<Interbase>::try_new(1000, 0)?;
    /// assert_eq!(
    ///     descending.into_equivalent_base(),
    ///     Some(Span::<Base>::try_new(1000, 1)?)
    /// );
    ///
    /// let stationary = Span::<Interbase>::try_new(5, 5)?;
    /// assert_eq!(stationary.into_equivalent_base(), None);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn into_equivalent_base(self) -> Option<crate::Span<Base>> {
        let direction = self.direction();
        let (start, end) = self.into_positions();
        let (start, end) = (start.get(), end.get());

        // The smaller endpoint of a non-stationary span is below the larger
        // one, so neither addition can overflow.
        let (start, end) = match direction {
            Direction::Ascending => (start + 1, end),
            Direction::Stationary => return None,
            Direction::Descending => (start, end + 1),
        };

        // SAFETY: both endpoints are now at least one, so they are valid
        // in-base positions.
        Some(crate::Span::<Base>::try_new(start, end).unwrap())
    }
}

impl super::r#trait::Span<Interbase> for Span {
    fn contains_entity(&self, position: &Position<Base>) -> bool {
        match self.direction() {
            Direction::Ascending => {
                self.start().get() < position.get() && position.get() <= self.end().get()
            }
            Direction::Stationary => false,
            Direction::Descending => {
                self.end().get() < position.get() && position.get() <= self.start().get()
            }
        }
    }

    fn count_entities(&self) -> Number {
        self.start().distance_unchecked(self.end())
    }

    fn is_empty(&self) -> bool {
        self.start() == self.end()
    }
}
