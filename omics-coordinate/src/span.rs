//! Span values.

use std::cmp::Ordering;
use std::cmp::max;
use std::cmp::min;
use std::fmt;
use std::str::FromStr;

use thiserror::Error;

use crate::Position;
use crate::System;
use crate::position;
use crate::position::Number;
use crate::system::Base;
use crate::system::Interbase;

pub mod base;
pub mod interbase;

/// The separator between a span start and end position.
const SPAN_SEPARATOR: &str = "-";

const _: () = {
    /// A function to ensure that types are `Copy`.
    const fn is_copy<T: Copy>() {}

    // Spans hold two positions, so they should be as cheap to pass around.
    is_copy::<Span<Interbase>>();
    is_copy::<Span<Base>>();
};

/// A direction along a coordinate system.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Direction {
    /// The end lies after the start.
    Ascending,

    /// The endpoints are equal.
    Stationary,

    /// The end lies before the start.
    Descending,
}

impl Direction {
    /// Returns whether two directions can be clamped together.
    pub(crate) fn is_compatible(self, other: Self) -> bool {
        self == other || self == Self::Stationary || other == Self::Stationary
    }
}

impl fmt::Display for Direction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let value = match self {
            Self::Ascending => "ascending",
            Self::Stationary => "stationary",
            Self::Descending => "descending",
        };

        f.write_str(value)
    }
}

/// An error from clamping one span by another.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum ClampError {
    /// The spans move in incompatible directions.
    #[error(
        "direction mismatch between spans `{original_start}-{original_end}` and \
         `{operand_start}-{operand_end}`; directions are `{original_direction}` and \
         `{operand_direction}`"
    )]
    DirectionMismatch {
        /// The start position of the original span.
        original_start: Number,

        /// The end position of the original span.
        original_end: Number,

        /// The direction of the original span.
        original_direction: Direction,

        /// The start position of the operand span.
        operand_start: Number,

        /// The end position of the operand span.
        operand_end: Number,

        /// The direction of the operand span.
        operand_direction: Direction,
    },

    /// The spans do not overlap.
    #[error("disjoint spans `{original_start}-{original_end}` and `{operand_start}-{operand_end}`")]
    Disjoint {
        /// The start position of the original span.
        original_start: Number,

        /// The end position of the original span.
        original_end: Number,

        /// The start position of the operand span.
        operand_start: Number,

        /// The end position of the operand span.
        operand_end: Number,
    },
}

/// A result with a span clamping error.
pub type ClampResult<T> = std::result::Result<T, ClampError>;

/// A parsing error related to a span.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum ParseError {
    /// The string does not have the `start-end` shape.
    #[error("invalid span format: {value}")]
    Format {
        /// The value that was attempted to be parsed.
        value: String,
    },
}

/// A [`Result`](std::result::Result) with a [`ParseError`].
pub type ParseResult<T> = std::result::Result<T, ParseError>;

/// An error related to a span.
#[derive(Error, Debug, PartialEq, Eq)]
pub enum Error {
    /// A parse error.
    #[error("parse error: {0}")]
    Parse(#[from] ParseError),

    /// The start position is invalid.
    #[error("invalid span start position: {0}")]
    Start(#[source] position::Error),

    /// The end position is invalid.
    #[error("invalid span end position: {0}")]
    End(#[source] position::Error),
}

/// A [`Result`](std::result::Result) with an [`Error`](enum@Error).
pub type Result<T> = std::result::Result<T, Error>;

/// Traits related to a span.
///
/// These traits carry the behavior that differs between coordinate systems.
/// They are public so that generic code over `S: System` can name them in
/// bounds.
pub mod r#trait {
    use super::*;

    /// Trait for creating positions from numeric values within coordinate
    /// systems.
    pub trait PositionForSpan<S: System> {
        /// Creates a new position from a numeric value.
        fn try_new_position(value: Number) -> std::result::Result<Position<S>, position::Error>;
    }

    /// Trait for coordinate span operations.
    pub trait Span<S: System> {
        /// Tests whether this span contains an entity at the given position.
        fn contains_entity(&self, position: &Position<Base>) -> bool;

        /// Returns the count of entities in this span.
        fn count_entities(&self) -> Number;

        /// Tests whether this span contains no entities.
        fn is_empty(&self) -> bool;
    }
}

impl r#trait::PositionForSpan<Base> for Position<Base> {
    fn try_new_position(value: Number) -> std::result::Result<Position<Base>, position::Error> {
        Position::<Base>::try_new(value)
    }
}

impl r#trait::PositionForSpan<Interbase> for Position<Interbase> {
    fn try_new_position(
        value: Number,
    ) -> std::result::Result<Position<Interbase>, position::Error> {
        Ok(Position::<Interbase>::new(value))
    }
}

/// Directed geometry between two positions in one coordinate system.
///
/// A span keeps its endpoints in the order they were given and derives its
/// [`Direction`] by comparing them. It carries no contig or strand. Attach
/// those with [`Interval`](crate::Interval) when the genomic context is known.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Span<S: System> {
    /// The start position of this span.
    start: Position<S>,
    /// The end position of this span.
    end: Position<S>,
}

impl<S: System> Span<S>
where
    Position<S>: r#trait::PositionForSpan<S>,
{
    /// Creates a span from start and end numbers.
    ///
    /// The endpoints may be in any order. Equal endpoints form a stationary
    /// span.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Start`] or [`Error::End`] when an endpoint is not a
    /// valid position in the coordinate system, such as `0` for in-base
    /// positions.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::span::Error;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(0, 10)?;
    /// assert_eq!(span.to_string(), "0-10");
    ///
    /// // In-base positions start at one.
    /// assert!(matches!(Span::<Base>::try_new(0, 10), Err(Error::Start(_))));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_new(start: Number, end: Number) -> Result<Self> {
        let start = <Position<S> as r#trait::PositionForSpan<S>>::try_new_position(start)
            .map_err(Error::Start)?;
        let end = <Position<S> as r#trait::PositionForSpan<S>>::try_new_position(end)
            .map_err(Error::End)?;

        Ok(Self { start, end })
    }
}

impl<S: System> Span<S>
where
    Position<S>: position::r#trait::Position<S>,
{
    /// Returns the start position.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// assert_eq!(span.start().get(), 20);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn start(&self) -> &Position<S> {
        &self.start
    }

    /// Returns the end position.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// assert_eq!(span.end().get(), 10);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn end(&self) -> &Position<S> {
        &self.end
    }

    /// Consumes the span and returns its start and end positions.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let (start, end) = Span::<Interbase>::try_new(20, 10)?.into_positions();
    /// assert_eq!((start.get(), end.get()), (20, 10));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn into_positions(self) -> (Position<S>, Position<S>) {
        (self.start, self.end)
    }

    /// Returns the direction from the start to the end.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::span::Direction;
    /// use omics_coordinate::system::Interbase;
    ///
    /// assert_eq!(
    ///     Span::<Interbase>::try_new(10, 20)?.direction(),
    ///     Direction::Ascending
    /// );
    /// assert_eq!(
    ///     Span::<Interbase>::try_new(10, 10)?.direction(),
    ///     Direction::Stationary
    /// );
    /// assert_eq!(
    ///     Span::<Interbase>::try_new(20, 10)?.direction(),
    ///     Direction::Descending
    /// );
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn direction(&self) -> Direction {
        match self.start.cmp(&self.end) {
            Ordering::Less => Direction::Ascending,
            Ordering::Equal => Direction::Stationary,
            Ordering::Greater => Direction::Descending,
        }
    }

    /// Returns the span with its start and end swapped.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(10, 20)?;
    /// assert_eq!(span.reversed(), Span::<Interbase>::try_new(20, 10)?);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use = "this method returns a new span"]
    pub fn reversed(self) -> Self {
        let (start, end) = self.into_positions();

        Self {
            start: end,
            end: start,
        }
    }

    /// Returns whether the span contains the given position.
    ///
    /// Both endpoints are included in either direction. A stationary span
    /// contains only its single position.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Position;
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// assert!(span.contains_position(&Position::new(10)));
    /// assert!(span.contains_position(&Position::new(20)));
    /// assert!(!span.contains_position(&Position::new(21)));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn contains_position(&self, position: &Position<S>) -> bool {
        match self.direction() {
            Direction::Ascending => self.start <= *position && *position <= self.end,
            Direction::Stationary => self.start == *position,
            Direction::Descending => self.end <= *position && *position <= self.start,
        }
    }

    /// Returns how far a position lies from the start of the span.
    ///
    /// The offset is measured in the span's direction of travel, so it is
    /// never negative. Returns [`None`] when the span does not contain the
    /// position.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Position;
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// assert_eq!(span.position_offset(&Position::new(18)), Some(2));
    /// assert_eq!(span.position_offset(&Position::new(9)), None);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn position_offset(&self, position: &Position<S>) -> Option<Number> {
        self.contains_position(position)
            .then(|| self.start.distance_unchecked(position))
    }

    /// Returns the position at an offset from the start of the span.
    ///
    /// The offset is applied in the span's direction of travel. Returns
    /// [`None`] when the resulting position falls outside the span or the
    /// coordinate system.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Position;
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// assert_eq!(span.position_at_offset(2), Some(Position::new(18)));
    /// assert_eq!(span.position_at_offset(11), None);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn position_at_offset(&self, offset: Number) -> Option<Position<S>> {
        let position = match self.direction() {
            Direction::Ascending => self.start.checked_add(offset)?,
            Direction::Stationary if offset == 0 => self.start.clone(),
            Direction::Stationary => return None,
            Direction::Descending => self.start.checked_sub(offset)?,
        };

        self.contains_position(&position).then_some(position)
    }

    /// Clamps this span to the overlap with another span.
    ///
    /// A stationary span is compatible with spans in either direction. The
    /// result runs in the direction of `self`, except that an overlap of a
    /// single position is stationary. This happens when the operand is
    /// stationary or when the spans only touch at one endpoint.
    ///
    /// # Errors
    ///
    /// Returns [`ClampError::DirectionMismatch`] when one span ascends and the
    /// other descends, and [`ClampError::Disjoint`] when the spans do not
    /// overlap.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_new(20, 10)?;
    /// let operand = Span::<Interbase>::try_new(18, 5)?;
    /// assert_eq!(span.clamp(operand)?, Span::<Interbase>::try_new(18, 10)?);
    ///
    /// let ascending = Span::<Interbase>::try_new(10, 20)?;
    /// assert!(span.clamp(ascending).is_err());
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use = "this method returns a new span"]
    pub fn clamp(self, operand: Self) -> ClampResult<Self> {
        let original_direction = self.direction();
        let operand_direction = operand.direction();
        let original_start = self.start.get();
        let original_end = self.end.get();
        let operand_start = operand.start.get();
        let operand_end = operand.end.get();

        if !original_direction.is_compatible(operand_direction) {
            return Err(ClampError::DirectionMismatch {
                original_start,
                original_end,
                original_direction,
                operand_start,
                operand_end,
                operand_direction,
            });
        }

        let lower = max(
            min(self.start.clone(), self.end.clone()),
            min(operand.start.clone(), operand.end.clone()),
        );
        let upper = min(max(self.start, self.end), max(operand.start, operand.end));

        if lower > upper {
            return Err(ClampError::Disjoint {
                original_start,
                original_end,
                operand_start,
                operand_end,
            });
        }

        Ok(match original_direction {
            Direction::Ascending => Self::from((lower, upper)),
            Direction::Stationary => Self::from((lower, upper)),
            Direction::Descending => Self::from((upper, lower)),
        })
    }
}

impl<S: System> Span<S>
where
    Span<S>: r#trait::Span<S>,
    Position<S>: position::r#trait::Position<S>,
{
    /// Returns whether the span contains the in-base entity at the given
    /// position.
    ///
    /// In-base spans contain every entity from the start to the end,
    /// inclusive. Interbase spans contain the entities between their
    /// boundaries, so an ascending interbase span `start-end` contains the
    /// entities after `start` through `end`, and a stationary interbase span
    /// contains none.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Position;
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let base = Span::<Base>::try_new(10, 20)?;
    /// assert!(base.contains_entity(&Position::<Base>::try_new(10)?));
    ///
    /// let interbase = Span::<Interbase>::try_new(10, 20)?;
    /// assert!(!interbase.contains_entity(&Position::<Base>::try_new(10)?));
    /// assert!(interbase.contains_entity(&Position::<Base>::try_new(11)?));
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn contains_entity(&self, position: &Position<Base>) -> bool {
        <Self as r#trait::Span<S>>::contains_entity(self, position)
    }

    /// Counts the entities contained in the span.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// assert_eq!(Span::<Base>::try_new(10, 20)?.count_entities(), 11);
    /// assert_eq!(Span::<Interbase>::try_new(20, 10)?.count_entities(), 10);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn count_entities(&self) -> Number {
        <Self as r#trait::Span<S>>::count_entities(self)
    }

    /// Returns whether the span contains no entities.
    ///
    /// Only stationary interbase spans are empty. They mark a boundary
    /// between entities, such as the site of an insertion. In-base spans
    /// always contain at least one entity.
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Base;
    /// use omics_coordinate::system::Interbase;
    ///
    /// assert!(Span::<Interbase>::try_new(10, 10)?.is_empty());
    /// assert!(!Span::<Base>::try_new(10, 10)?.is_empty());
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn is_empty(&self) -> bool {
        <Self as r#trait::Span<S>>::is_empty(self)
    }
}

impl<S: System> TryFrom<(Number, Number)> for Span<S>
where
    Position<S>: r#trait::PositionForSpan<S>,
{
    type Error = Error;

    /// Creates a span from a `(start, end)` pair of numbers.
    ///
    /// This is the conversion that lets [`Interval::try_new`] accept a pair
    /// directly.
    ///
    /// [`Interval::try_new`]: crate::Interval::try_new
    ///
    /// # Examples
    ///
    /// ```
    /// use omics_coordinate::Span;
    /// use omics_coordinate::system::Interbase;
    ///
    /// let span = Span::<Interbase>::try_from((20, 10))?;
    /// assert_eq!(span, Span::<Interbase>::try_new(20, 10)?);
    ///
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from((start, end): (Number, Number)) -> Result<Self> {
        Self::try_new(start, end)
    }
}

impl<S: System> From<(Position<S>, Position<S>)> for Span<S> {
    fn from((start, end): (Position<S>, Position<S>)) -> Self {
        Self { start, end }
    }
}

impl<S: System> fmt::Display for Span<S>
where
    Position<S>: position::r#trait::Position<S>,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}-{}", self.start, self.end)
    }
}

impl<S: System> FromStr for Span<S>
where
    Position<S>: position::r#trait::Position<S>,
{
    type Err = Error;

    fn from_str(s: &str) -> Result<Self> {
        let (start, end) = s
            .split_once(SPAN_SEPARATOR)
            .filter(|(_, end)| !end.contains(SPAN_SEPARATOR))
            .ok_or_else(|| ParseError::Format {
                value: s.to_owned(),
            })?;

        let start = start.parse::<Position<S>>().map_err(Error::Start)?;
        let end = end.parse::<Position<S>>().map_err(Error::End)?;

        Ok(Self { start, end })
    }
}
