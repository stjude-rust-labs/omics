//! Tests for generic code that is bounded only by `S: System`.

use std::collections::HashSet;
use std::hash::BuildHasher;
use std::hash::Hash;
use std::hash::RandomState;
use std::num::NonZero;

use omics_coordinate::Contig;
use omics_coordinate::Coordinate;
use omics_coordinate::Interval;
use omics_coordinate::Position;
use omics_coordinate::Span;
use omics_coordinate::Strand;
use omics_coordinate::System;
use omics_coordinate::position::Number;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;

/// The result type for these tests.
type Result = std::result::Result<(), Box<dyn std::error::Error>>;

/// Returns whether two values hash to the same value with one hasher.
fn same_hash<T: Hash>(a: &T, b: &T) -> bool {
    let state = RandomState::new();
    state.hash_one(a) == state.hash_one(b)
}

/// Builds, parses, displays, hashes, and moves positions for any system.
fn exercise_position<S: System>() -> Result {
    let parsed = "10".parse::<Position<S>>()?;
    let nonzero = Position::<S>::from(NonZero::new(10 as Number).unwrap());
    assert_eq!(parsed, nonzero);
    assert!(same_hash(&parsed, &nonzero));
    assert_eq!(parsed.to_string(), "10");
    assert_eq!(format!("{parsed:#}"), format!("10 ({})", S::default()));

    assert_eq!(parsed.checked_add(5).map(|p| p.get()), Some(15));
    assert_eq!(parsed.checked_sub(5).map(|p| p.get()), Some(5));
    assert!(parsed.checked_add(Number::MAX).is_none());

    let max = Number::MAX.to_string().parse::<Position<S>>()?;
    assert!(max.checked_add(1).is_none());
    assert_eq!(max.checked_add(0), Some(max));

    assert!("a".parse::<Position<S>>().is_err());

    Ok(())
}

/// Builds and moves coordinates for any system.
fn exercise_coordinate<S: System>() -> Result {
    let coordinate = Coordinate::<S>::try_new("seq0", "+", 10)?;
    let typed = Coordinate::<S>::try_new(Contig::try_new("seq0")?, Strand::Positive, 10)?;
    let parsed = "seq0:+:10".parse::<Coordinate<S>>()?;
    let built = Coordinate::new(
        Contig::try_new("seq0")?,
        Strand::Positive,
        *parsed.position(),
    );

    assert_eq!(coordinate, typed);
    assert_eq!(coordinate, parsed);
    assert_eq!(coordinate, built);
    assert!(same_hash(&coordinate, &parsed));
    assert_eq!(coordinate.to_string(), "seq0:+:10");
    assert_eq!(
        format!("{coordinate:#}"),
        format!("seq0:+:10 ({})", S::default())
    );

    let moved = coordinate.clone().into_move_forward(5).unwrap();
    assert_eq!(moved.position().get(), 15);
    let moved = moved.swap_strand().into_move_forward(5).unwrap();
    assert_eq!(moved.position().get(), 10);

    let mut max = Coordinate::<S>::try_new("seq0", "+", Number::MAX)?;
    assert!(!max.move_forward(1));
    assert!(max.move_backward(1));
    assert_eq!(max.position().get(), Number::MAX - 1);

    Ok(())
}

/// Builds, clamps, and queries spans for any system.
fn exercise_span<S: System>() -> Result {
    let span = Span::<S>::try_new(10, 20)?;
    assert_eq!(span, "10-20".parse::<Span<S>>()?);
    assert_eq!(span, Span::<S>::try_from((10, 20))?);
    assert!(same_hash(&span, &"10-20".parse::<Span<S>>()?));
    assert_eq!(span.to_string(), "10-20");

    let clamped = span.clamp(Span::<S>::try_new(15, 30)?)?;
    assert_eq!(clamped, Span::<S>::try_new(15, 20)?);

    let position = "12".parse::<Position<S>>()?;
    assert!(span.contains_position(&position));
    assert_eq!(span.position_offset(&position), Some(2));
    assert_eq!(span.position_at_offset(2), Some(position));
    assert!(!span.is_empty());
    assert!(span.count_entities() >= 10);
    assert!(span.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!span.contains_entity(&Position::<Base>::try_new(21)?));

    Ok(())
}

/// Builds, parses, clamps, and queries intervals for any system.
fn exercise_interval<S: System>() -> Result {
    let interval = Interval::<S>::try_new("seq0", "+", (10, 20))?;
    let typed = Interval::try_new(
        Contig::try_new("seq0")?,
        Strand::Positive,
        Span::<S>::try_new(10, 20)?,
    )?;
    let parsed = "seq0:+:10-20".parse::<Interval<S>>()?;

    assert_eq!(interval, typed);
    assert_eq!(interval, parsed);
    assert!(same_hash(&interval, &parsed));
    assert_eq!(interval.to_string(), "seq0:+:10-20");

    let coordinate = Coordinate::<S>::try_new("seq0", "+", 15)?;
    assert!(interval.contains_coordinate(&coordinate));
    assert_eq!(interval.coordinate_offset(&coordinate), Some(5));
    assert_eq!(interval.coordinate_at_offset(5), Some(coordinate));
    assert_eq!(interval.count_entities(), interval.span().count_entities());
    assert!(interval.contains_entity(&Coordinate::<Base>::try_new("seq0", "+", 20)?));
    assert!(!interval.contains_entity(&Coordinate::<Base>::try_new("seq0", "-", 20)?));
    assert!(!interval.contains_entity(&Coordinate::<Base>::try_new("seq1", "+", 20)?));

    let clamped = interval
        .clone()
        .clamp(Interval::<S>::try_new("seq0", "+", (15, 30))?)?;
    assert_eq!(clamped.to_string(), "seq0:+:15-20");

    let reversed = interval.reverse_complement();
    assert_eq!(reversed.to_string(), "seq0:-:20-10");

    Ok(())
}

#[test]
fn generic_code_needs_only_a_system_bound() -> Result {
    exercise_position::<Base>()?;
    exercise_position::<Interbase>()?;
    exercise_coordinate::<Base>()?;
    exercise_coordinate::<Interbase>()?;
    exercise_span::<Base>()?;
    exercise_span::<Interbase>()?;
    exercise_interval::<Base>()?;
    exercise_interval::<Interbase>()?;

    Ok(())
}

/// Builds a position from a number with only an `S: System` bound.
fn try_new_position<S: System>(value: Number) -> Option<Number> {
    Position::<S>::try_new(value)
        .ok()
        .map(|position| position.get())
}

#[test]
fn try_new_needs_only_a_system_bound() {
    assert_eq!(try_new_position::<Base>(0), None);
    assert_eq!(try_new_position::<Base>(1), Some(1));
    assert_eq!(try_new_position::<Interbase>(0), Some(0));
    assert_eq!(try_new_position::<Interbase>(1), Some(1));
}

/// A downstream trait whose item names could collide with sealed hooks.
trait Named {
    /// Returns the name of the implementor.
    fn name() -> &'static str;

    /// Returns whether the implementor is empty.
    fn is_empty() -> bool {
        false
    }
}

impl Named for Base {
    fn name() -> &'static str {
        "base"
    }
}

impl Named for Interbase {
    fn name() -> &'static str {
        "interbase"
    }
}

/// Calls the downstream trait's items alongside a `System` bound.
fn call_named<S: System + Named>() -> (&'static str, bool) {
    (S::name(), S::is_empty())
}

#[test]
fn downstream_trait_items_do_not_collide_with_system() {
    assert_eq!(call_named::<Base>(), ("base", false));
    assert_eq!(call_named::<Interbase>(), ("interbase", false));
}

#[test]
fn hash_agrees_with_eq() -> Result {
    let strands = HashSet::from([Strand::Positive, Strand::Negative, Strand::Positive]);
    assert_eq!(strands.len(), 2);

    let a = Coordinate::<Base>::try_new("seq0", "+", 1)?;
    let b = "seq0:+:1".parse::<Coordinate<Base>>()?;
    let c = Coordinate::<Base>::try_new("seq0", "-", 1)?;
    let coordinates = HashSet::from([a.clone(), b, c]);
    assert_eq!(coordinates.len(), 2);
    assert!(coordinates.contains(&a));

    let interval = Interval::<Interbase>::try_new("seq0", "+", (10, 20))?;
    let same = "seq0:+:10-20".parse::<Interval<Interbase>>()?;
    let other = Interval::<Interbase>::try_new("seq0", "+", (10, 21))?;
    let intervals = HashSet::from([interval.clone(), same, other]);
    assert_eq!(intervals.len(), 2);

    let copy = interval.clone();
    let starts = HashSet::from([interval.start(), copy.start()]);
    assert_eq!(starts.len(), 1);
    assert!(starts.contains(&copy.start()));
    assert!(!starts.contains(&interval.end()));
    assert!(same_hash(&interval.start(), &copy.start()));

    Ok(())
}

#[test]
fn stationary_spans_differ_by_system() -> Result {
    let base = Span::<Base>::try_new(5, 5)?;
    assert!(!base.is_empty());
    assert_eq!(base.count_entities(), 1);
    assert!(base.contains_entity(&Position::<Base>::try_new(5)?));

    let interbase = Span::<Interbase>::try_new(5, 5)?;
    assert!(interbase.is_empty());
    assert_eq!(interbase.count_entities(), 0);
    assert!(!interbase.contains_entity(&Position::<Base>::try_new(5)?));
    assert!(!interbase.contains_entity(&Position::<Base>::try_new(6)?));

    Ok(())
}

#[test]
fn descending_spans_count_and_contain_entities() -> Result {
    let base = Span::<Base>::try_new(20, 10)?;
    assert_eq!(base.count_entities(), 11);
    assert!(base.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(base.contains_entity(&Position::<Base>::try_new(20)?));

    let interbase = Span::<Interbase>::try_new(20, 10)?;
    assert_eq!(interbase.count_entities(), 10);
    assert!(!interbase.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(interbase.contains_entity(&Position::<Base>::try_new(11)?));
    assert!(interbase.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!interbase.contains_entity(&Position::<Base>::try_new(21)?));

    Ok(())
}

#[test]
fn alternate_display_names_the_system() -> Result {
    let base = Position::<Base>::try_new(1)?;
    assert_eq!(format!("{base:#}"), "1 (base coordinate system)");

    let interbase = Position::<Interbase>::new(0);
    assert_eq!(format!("{interbase:#}"), "0 (interbase coordinate system)");

    let coordinate = Coordinate::<Base>::try_new("seq0", "-", 1)?;
    assert_eq!(
        format!("{coordinate:#}"),
        "seq0:-:1 (base coordinate system)"
    );

    assert_eq!(format!("{base:?}"), "Position { system: Base, value: 1 }");

    Ok(())
}

#[test]
fn boundaries_at_zero_one_and_max() -> Result {
    let zero = Position::<Interbase>::new(0);
    assert!(zero.checked_sub(1).is_none());
    assert_eq!(zero.checked_add(1).map(|p| p.get()), Some(1));

    let one = Position::<Interbase>::new(1);
    assert_eq!(one.checked_sub(1), Some(zero));

    assert!(Position::<Base>::try_new(0).is_err());
    assert!("0".parse::<Position<Base>>().is_err());
    let one = Position::<Base>::try_new(1)?;
    assert!(one.checked_sub(1).is_none());

    let max = Position::<Base>::try_new(Number::MAX)?;
    assert!(max.checked_add(1).is_none());
    assert_eq!(max.checked_sub(Number::MAX - 1), Some(one));

    let mut coordinate = Coordinate::<Base>::try_new("seq0", "-", 1)?;
    assert!(!coordinate.move_forward(1));
    assert!(coordinate.move_backward(Number::MAX - 1));
    assert_eq!(coordinate.position().get(), Number::MAX);
    assert!(!coordinate.move_backward(1));

    let mut coordinate = Coordinate::<Interbase>::try_new("seq0", "+", 0)?;
    assert!(!coordinate.move_backward(1));
    assert!(coordinate.move_forward(Number::MAX));
    assert!(!coordinate.move_forward(1));

    Ok(())
}
