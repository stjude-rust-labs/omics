#![expect(missing_docs, reason = "integration tests do not need crate docs")]

use omics_coordinate::Contig;
use omics_coordinate::Coordinate;
use omics_coordinate::Interval;
use omics_coordinate::Position;
use omics_coordinate::Span;
use omics_coordinate::Strand;
use omics_coordinate::System;
use omics_coordinate::interval;
use omics_coordinate::position;
use omics_coordinate::position::Number;
use omics_coordinate::span;
use omics_coordinate::span::ClampError;
use omics_coordinate::span::Direction;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;

#[test]
fn preserves_all_endpoint_directions() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let stationary = Span::<Interbase>::try_new(10, 10)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert_eq!(ascending.direction(), Direction::Ascending);
    assert_eq!(stationary.direction(), Direction::Stationary);
    assert_eq!(descending.direction(), Direction::Descending);
    assert_eq!(descending.reversed(), ascending);

    Ok(())
}

#[test]
fn keeps_coordinate_system_semantics() -> Result<(), Box<dyn std::error::Error>> {
    let base = Span::<Base>::try_new(10, 10)?;
    let interbase = Span::<Interbase>::try_new(10, 10)?;

    assert!(!base.is_empty());
    assert_eq!(base.count_entities(), 1);
    assert!(interbase.is_empty());
    assert_eq!(interbase.count_entities(), 0);
    assert!(Span::<Base>::try_new(0, 1).is_err());

    Ok(())
}

#[test]
fn parses_and_displays_directed_spans() -> Result<(), Box<dyn std::error::Error>> {
    let span = "20-10".parse::<Span<Interbase>>()?;

    assert_eq!(span.direction(), Direction::Descending);
    assert_eq!(span.to_string(), "20-10");

    Ok(())
}

#[test]
fn converts_from_typed_positions() {
    let start = Position::<Interbase>::new(20);
    let end = Position::<Interbase>::new(10);
    let span = Span::from((start, end));

    assert_eq!(span.into_positions(), (start, end));
}

#[test]
fn contains_positions_in_both_directions() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert!(ascending.contains_position(&Position::<Interbase>::new(10)));
    assert!(ascending.contains_position(&Position::<Interbase>::new(15)));
    assert!(ascending.contains_position(&Position::<Interbase>::new(20)));
    assert!(!ascending.contains_position(&Position::<Interbase>::new(9)));
    assert!(!ascending.contains_position(&Position::<Interbase>::new(21)));

    assert!(descending.contains_position(&Position::<Interbase>::new(20)));
    assert!(descending.contains_position(&Position::<Interbase>::new(15)));
    assert!(descending.contains_position(&Position::<Interbase>::new(10)));
    assert!(!descending.contains_position(&Position::<Interbase>::new(9)));
    assert!(!descending.contains_position(&Position::<Interbase>::new(21)));

    Ok(())
}

#[test]
fn contains_entities_with_base_semantics() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Base>::try_new(10, 20)?;
    let descending = Span::<Base>::try_new(20, 10)?;

    assert!(!ascending.contains_entity(&Position::<Base>::try_new(9)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(15)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!ascending.contains_entity(&Position::<Base>::try_new(21)?));

    assert!(!descending.contains_entity(&Position::<Base>::try_new(9)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(15)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!descending.contains_entity(&Position::<Base>::try_new(21)?));

    Ok(())
}

#[test]
fn contains_entities_with_interbase_traversal_semantics() -> Result<(), Box<dyn std::error::Error>>
{
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let stationary = Span::<Interbase>::try_new(10, 10)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert!(!ascending.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(11)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(15)?));
    assert!(ascending.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!ascending.contains_entity(&Position::<Base>::try_new(21)?));

    assert!(!stationary.contains_entity(&Position::<Base>::try_new(10)?));

    assert!(!descending.contains_entity(&Position::<Base>::try_new(10)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(11)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(15)?));
    assert!(descending.contains_entity(&Position::<Base>::try_new(20)?));
    assert!(!descending.contains_entity(&Position::<Base>::try_new(21)?));

    Ok(())
}

#[test]
fn exposes_system_aliases() -> Result<(), Box<dyn std::error::Error>> {
    let base = omics_coordinate::span::base::Span::try_new(10, 12)?;
    let interbase = omics_coordinate::span::interbase::Span::try_new(10, 12)?;

    assert_eq!(base.start().get(), 10);
    assert_eq!(interbase.end().get(), 12);

    Ok(())
}

#[test]
fn resolves_offsets_in_traversal_direction() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert_eq!(ascending.position_offset(&Position::new(15)), Some(5));
    assert_eq!(descending.position_offset(&Position::new(15)), Some(5));
    assert_eq!(ascending.position_offset(&Position::new(9)), None);
    assert_eq!(descending.position_offset(&Position::new(21)), None);
    assert_eq!(ascending.position_at_offset(5), Some(Position::new(15)));
    assert_eq!(descending.position_at_offset(5), Some(Position::new(15)));
    assert_eq!(descending.position_at_offset(11), None);

    Ok(())
}

#[test]
fn clamps_same_direction_overlaps() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let ascending_operand = Span::<Interbase>::try_new(15, 25)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;
    let descending_operand = Span::<Interbase>::try_new(18, 8)?;

    assert_eq!(
        ascending.clamp(ascending_operand)?,
        Span::<Interbase>::try_new(15, 20)?
    );
    assert_eq!(
        descending.clamp(descending_operand)?,
        Span::<Interbase>::try_new(18, 10)?
    );

    Ok(())
}

#[test]
fn clamps_stationary_spans_against_either_direction() -> Result<(), Box<dyn std::error::Error>> {
    let point = Span::<Interbase>::try_new(15, 15)?;
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert_eq!(point.clamp(ascending)?, point);
    assert_eq!(point.clamp(descending)?, point);

    Ok(())
}

#[test]
fn clamps_when_operand_is_stationary() -> Result<(), Box<dyn std::error::Error>> {
    let point = Span::<Interbase>::try_new(15, 15)?;
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert_eq!(ascending.clamp(point)?, point);
    assert_eq!(descending.clamp(point)?, point);

    Ok(())
}

#[test]
fn rejects_disjoint_spans() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let operand = Span::<Interbase>::try_new(21, 30)?;

    assert_eq!(
        ascending.clamp(operand).unwrap_err(),
        ClampError::Disjoint {
            original_start: 10,
            original_end: 20,
            operand_start: 21,
            operand_end: 30,
        }
    );

    Ok(())
}

#[test]
fn rejects_incompatible_directions() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    assert_eq!(
        ascending.clamp(descending).unwrap_err(),
        ClampError::DirectionMismatch {
            original_start: 10,
            original_end: 20,
            original_direction: Direction::Ascending,
            operand_start: 20,
            operand_end: 10,
            operand_direction: Direction::Descending,
        }
    );
    assert_eq!(
        descending.clamp(ascending).unwrap_err(),
        ClampError::DirectionMismatch {
            original_start: 20,
            original_end: 10,
            original_direction: Direction::Descending,
            operand_start: 10,
            operand_end: 20,
            operand_direction: Direction::Ascending,
        }
    );

    Ok(())
}

#[test]
fn localizes_spans_with_compatible_strands() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Interbase>::try_new(10, 20)?;
    let positive = Interval::<Interbase>::try_new("seq0", "+", (10, 20))?;

    assert_eq!(positive.contig().as_str(), "seq0");
    assert_eq!(positive.strand(), Strand::Positive);
    assert_eq!(positive.span(), &ascending);

    let negative = Interval::<Interbase>::try_new("seq0", "-", (20, 10))?;

    assert_eq!(negative.strand(), Strand::Negative);
    assert_eq!(negative.span(), &ascending.reversed());

    Ok(())
}

#[test]
fn rejects_direction_and_strand_mismatches() -> Result<(), Box<dyn std::error::Error>> {
    assert_eq!(
        Interval::<Interbase>::try_new("seq0", "-", (10, 20)).unwrap_err(),
        interval::Error::DirectionMismatch {
            start: 10,
            end: 20,
            strand: Strand::Negative,
            direction: Direction::Ascending,
        }
    );
    assert_eq!(
        Interval::<Interbase>::try_new("seq0", "+", (20, 10)).unwrap_err(),
        interval::Error::DirectionMismatch {
            start: 20,
            end: 10,
            strand: Strand::Positive,
            direction: Direction::Descending,
        }
    );

    Ok(())
}

#[test]
fn accepts_stationary_spans_on_both_strands() -> Result<(), Box<dyn std::error::Error>> {
    let span = Span::<Interbase>::try_new(10, 10)?;
    let positive = Interval::<Interbase>::try_new("seq0", "+", (10, 10))?;
    let negative = Interval::<Interbase>::try_new("seq0", "-", (10, 10))?;

    assert_eq!(positive.span(), &span);
    assert_eq!(negative.span(), &span);

    Ok(())
}

#[test]
fn converts_coordinate_pairs() -> Result<(), Box<dyn std::error::Error>> {
    let start = Coordinate::<Interbase>::try_new("seq0", "+", 10)?;
    let end = Coordinate::<Interbase>::try_new("seq0", "+", 20)?;
    let interval = Interval::try_from((start, end))?;

    assert_eq!(interval.span().to_string(), "10-20");

    Ok(())
}

#[test]
fn rejects_coordinate_pairs_with_mismatched_context() -> Result<(), Box<dyn std::error::Error>> {
    let start = Coordinate::<Interbase>::try_new("seq0", "+", 10)?;
    let other_contig = Coordinate::<Interbase>::try_new("seq1", "+", 20)?;
    let other_strand = Coordinate::<Interbase>::try_new("seq0", "-", 10)?;

    assert!(matches!(
        Interval::try_from((start.clone(), other_contig)),
        Err(interval::Error::Nonsensical(
            interval::NonsensicalError::MismatchedContigs { .. }
        ))
    ));
    assert!(matches!(
        Interval::try_from((start, other_strand)),
        Err(interval::Error::Nonsensical(
            interval::NonsensicalError::MismatchedStrands { .. }
        ))
    ));

    Ok(())
}

#[test]
fn consumes_interval_into_span() -> Result<(), Box<dyn std::error::Error>> {
    let span = Span::<Interbase>::try_new(10, 20)?;
    let interval = Interval::<Interbase>::try_new("seq0", "+", (10, 20))?;

    assert_eq!(interval.into_span(), span);

    Ok(())
}

#[test]
fn interval_strings_round_trip_with_colon_contigs() -> Result<(), Box<dyn std::error::Error>> {
    for value in ["seq0:+:10-20", "assembly:chr:1:-:20-10"] {
        let interval = value.parse::<Interval<Interbase>>()?;

        assert_eq!(interval.to_string(), value);
        assert_eq!(
            interval.to_string().parse::<Interval<Interbase>>()?,
            interval
        );
    }

    Ok(())
}

#[test]
fn delegates_geometry_to_spans() -> Result<(), Box<dyn std::error::Error>> {
    let span = Span::<Interbase>::try_new(10, 20)?;
    let interval = Interval::<Interbase>::try_new("seq0", "+", (10, 20))?;
    let coordinate = Coordinate::<Interbase>::try_new("seq0", "+", 15)?;
    let entity = Position::<Base>::try_new(15)?;

    assert_eq!(
        interval.contains_coordinate(&coordinate),
        span.contains_position(coordinate.position())
    );
    assert_eq!(
        interval.contains_entity(&Coordinate::try_new("seq0", "+", 15)?),
        span.contains_entity(&entity)
    );
    assert_eq!(interval.count_entities(), span.count_entities());
    assert_eq!(
        interval.coordinate_offset(&coordinate),
        span.position_offset(coordinate.position())
    );
    assert_eq!(
        interval
            .coordinate_at_offset(5)
            .map(|coordinate| coordinate.into_position()),
        span.position_at_offset(5)
    );

    let operand_span = Span::<Interbase>::try_new(15, 25)?;
    let operand = Interval::<Interbase>::try_new("seq0", "+", (15, 25))?;
    let clamped = interval.clone().clamp(operand)?;

    assert_eq!(clamped.span(), &span.clamp(operand_span)?);

    let reversed = interval.reverse_complement();
    assert_eq!(reversed.strand(), Strand::Negative);
    assert_eq!(reversed.span(), &span.reversed());

    Ok(())
}

#[test]
fn reports_span_parse_errors() {
    assert!(matches!(
        "".parse::<Span<Interbase>>(),
        Err(span::Error::Parse(span::ParseError::Format { .. }))
    ));
    assert!(matches!(
        "1-2-3".parse::<Span<Interbase>>(),
        Err(span::Error::Parse(span::ParseError::Format { .. }))
    ));
    assert!(matches!(
        "a-1".parse::<Span<Interbase>>(),
        Err(span::Error::Start(_))
    ));
    assert!(matches!(
        "1-a".parse::<Span<Interbase>>(),
        Err(span::Error::End(_))
    ));
    assert!(matches!(
        "0-1".parse::<Span<Base>>(),
        Err(span::Error::Start(_))
    ));
    assert!(matches!(
        "1-0".parse::<Span<Base>>(),
        Err(span::Error::End(_))
    ));
}

#[test]
fn reports_span_construction_errors() {
    assert!(matches!(
        Span::<Base>::try_new(0, 1),
        Err(span::Error::Start(_))
    ));
    assert!(matches!(
        Span::<Base>::try_new(1, 0),
        Err(span::Error::End(_))
    ));
}

#[test]
fn span_error_messages_include_the_cause() {
    let error = Span::<Base>::try_new(1, 0).unwrap_err();
    let cause = Position::<Base>::try_new(0).unwrap_err();

    assert_eq!(
        error.to_string(),
        format!("invalid span end position: {cause}")
    );
}

#[test]
fn span_errors_convert_into_interval_errors() {
    fn build(start: Number, end: Number) -> interval::Result<Interval<Base>> {
        let span = Span::<Base>::try_new(start, end)?;
        Interval::try_from_parts(Contig::try_new("seq0")?, Strand::Positive, span)
    }

    assert!(build(1, 10).is_ok());
    assert!(matches!(
        build(0, 10),
        Err(interval::Error::Span(span::Error::Start(_)))
    ));
}

#[test]
fn rejects_invalid_interval_context() -> Result<(), Box<dyn std::error::Error>> {
    assert!(matches!(
        Interval::<Interbase>::try_new("", "+", (10, 20)),
        Err(interval::Error::Contig(_))
    ));
    assert!(matches!(
        Interval::<Interbase>::try_new("seq0", "x", (10, 20)),
        Err(interval::Error::Strand(_))
    ));

    Ok(())
}

#[test]
fn direction_mismatch_messages_name_the_span() -> Result<(), Box<dyn std::error::Error>> {
    let error = "seq0:+:20-10".parse::<Interval<Interbase>>().unwrap_err();

    assert_eq!(
        error.to_string(),
        "span `20-10` has direction `descending`, which is incompatible with strand `+`"
    );

    Ok(())
}

#[test]
fn handles_offsets_at_system_bounds() -> Result<(), Box<dyn std::error::Error>> {
    let to_max = Span::<Interbase>::try_new(Number::MAX - 1, Number::MAX)?;
    assert_eq!(
        to_max.position_at_offset(1),
        Some(Position::new(Number::MAX))
    );
    assert_eq!(to_max.position_at_offset(2), None);
    assert_eq!(to_max.position_at_offset(Number::MAX), None);

    let to_first_base = Span::<Base>::try_new(2, 1)?;
    assert_eq!(
        to_first_base.position_at_offset(1),
        Some(Position::<Base>::try_new(1)?)
    );
    assert_eq!(to_first_base.position_at_offset(2), None);

    let point = Span::<Interbase>::try_new(10, 10)?;
    assert_eq!(point.position_offset(&Position::new(10)), Some(0));
    assert_eq!(point.position_offset(&Position::new(11)), None);
    assert_eq!(point.position_at_offset(0), Some(Position::new(10)));
    assert_eq!(point.position_at_offset(1), None);

    Ok(())
}

#[test]
fn clamps_base_spans() -> Result<(), Box<dyn std::error::Error>> {
    let ascending = Span::<Base>::try_new(10, 20)?;
    let descending = Span::<Base>::try_new(20, 10)?;
    let point = Span::<Base>::try_new(20, 20)?;

    assert_eq!(
        ascending.clamp(Span::<Base>::try_new(15, 25)?)?,
        Span::<Base>::try_new(15, 20)?
    );
    assert_eq!(
        descending.clamp(Span::<Base>::try_new(25, 15)?)?,
        Span::<Base>::try_new(20, 15)?
    );

    // Base spans that share an endpoint overlap at that entity.
    let touching = ascending.clamp(Span::<Base>::try_new(20, 30)?)?;
    assert_eq!(touching, point);
    assert_eq!(touching.count_entities(), 1);

    assert_eq!(point.clamp(descending)?, point);
    assert!(matches!(
        ascending.clamp(Span::<Base>::try_new(21, 30)?),
        Err(ClampError::Disjoint { .. })
    ));

    Ok(())
}

#[test]
fn intervals_share_the_contig_allocation() -> Result<(), Box<dyn std::error::Error>> {
    let start = Coordinate::<Interbase>::try_new("seq0", "+", 10)?;
    let end = Coordinate::new(
        start.contig().clone(),
        start.strand(),
        Position::<Interbase>::new(20),
    );
    let contig = start.contig().clone();

    let interval = Interval::try_from((start, end))?;
    assert!(std::ptr::eq(interval.contig().as_str(), contig.as_str()));

    let from_parts = Interval::try_from_parts(contig.clone(), Strand::Positive, *interval.span())?;
    assert!(std::ptr::eq(from_parts.contig().as_str(), contig.as_str()));

    let base = interval.into_equivalent_base().unwrap();
    assert!(std::ptr::eq(base.contig().as_str(), contig.as_str()));

    let interbase = base.into_equivalent_interbase();
    assert!(std::ptr::eq(interbase.contig().as_str(), contig.as_str()));

    Ok(())
}

#[test]
fn builds_intervals_from_typed_parts() -> Result<(), Box<dyn std::error::Error>> {
    let contig = Contig::try_new("seq0")?;
    let descending = Span::<Interbase>::try_new(20, 10)?;

    let interval = Interval::try_from_parts(contig.clone(), Strand::Negative, descending)?;
    assert_eq!(interval.to_string(), "seq0:-:20-10");

    assert_eq!(
        Interval::try_from_parts(contig, Strand::Positive, descending).unwrap_err(),
        interval::Error::DirectionMismatch {
            start: 20,
            end: 10,
            strand: Strand::Positive,
            direction: Direction::Descending,
        }
    );

    Ok(())
}

/// Counts entities through the public span traits, which generic code must be
/// able to name.
fn count_generic<S: System>(span: &Span<S>) -> Number
where
    Span<S>: span::r#trait::Span<S>,
    Position<S>: position::r#trait::Position<S>,
{
    span.count_entities()
}

/// Builds a span through the public span traits from generic code.
fn build_generic<S: System>(start: Number, end: Number) -> span::Result<Span<S>>
where
    Position<S>: span::r#trait::PositionForSpan<S>,
{
    Span::<S>::try_new(start, end)
}

#[test]
fn supports_generic_code_over_systems() -> Result<(), Box<dyn std::error::Error>> {
    assert_eq!(count_generic(&build_generic::<Base>(10, 20)?), 11);
    assert_eq!(count_generic(&build_generic::<Interbase>(10, 20)?), 10);

    Ok(())
}

#[test]
fn builds_intervals_from_number_pairs() -> Result<(), Box<dyn std::error::Error>> {
    let interbase = Interval::<Interbase>::try_new("seq0", "-", (20, 10))?;
    assert_eq!(interbase.to_string(), "seq0:-:20-10");
    assert_eq!(interbase.span(), &Span::<Interbase>::try_new(20, 10)?);

    let base = Interval::<Base>::try_new("seq0", "+", (1, 10))?;
    assert_eq!(base.count_entities(), 10);

    // The system alias lets the pair form skip the type parameter.
    let aliased = omics_coordinate::interval::interbase::Interval::try_new("seq0", "-", (20, 10))?;
    assert_eq!(aliased, interbase);

    Ok(())
}

#[test]
fn rejects_invalid_number_pairs() {
    assert!(matches!(
        Interval::<Base>::try_new("seq0", "+", (0, 10)),
        Err(interval::Error::Span(span::Error::Start(_)))
    ));
    assert!(matches!(
        Interval::<Base>::try_new("seq0", "-", (10, 0)),
        Err(interval::Error::Span(span::Error::End(_)))
    ));
}

#[test]
fn converts_number_pairs_into_spans() -> Result<(), Box<dyn std::error::Error>> {
    let span: Span<Interbase> = (20, 10).try_into()?;
    assert_eq!(span, Span::<Interbase>::try_new(20, 10)?);

    assert!(matches!(
        Span::<Base>::try_from((0, 10)),
        Err(span::Error::Start(_))
    ));

    Ok(())
}
