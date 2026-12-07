#![expect(missing_docs, reason = "integration tests do not need crate docs")]

use omics_coordinate::Span;
use omics_coordinate::position::Number;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;
use omics_variation::CopyNumberChange;
use omics_variation::CopyNumberCount;
use omics_variation::CopyNumberPloidy;
use omics_variation::CopyNumberVariant;
use omics_variation::copy_number::Change;
use omics_variation::copy_number::Count;
use omics_variation::copy_number::Error;
use omics_variation::copy_number::LogarithmicError;
use omics_variation::copy_number::LogarithmicVariantError;
use omics_variation::copy_number::ParseError;
use omics_variation::copy_number::Ploidy;
use omics_variation::copy_number::PloidyError;
use omics_variation::copy_number::Variant;

/// Builds an interbase span for a test region.
fn span(start: Number, end: Number) -> Span<Interbase> {
    // SAFETY: interbase spans accept every start and end position.
    Span::try_new(start, end).unwrap()
}

#[test]
fn imports_top_level_copy_number_aliases() {
    let reference =
        CopyNumberVariant::try_new("seq0", span(100, 200), 2, CopyNumberPloidy::DIPLOID);
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and reference ploidy where the count equals the stored ploidy.
    let reference = reference.unwrap();
    let variant = CopyNumberVariant::try_new("seq0", span(100, 200), 3, CopyNumberPloidy::DIPLOID);
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and ploidy.
    let variant = variant.unwrap();
    let count = variant.count();
    let log2 = variant.log2();
    let log10 = variant.log10();
    let parsed = "seq0:100-200(i):3/2".parse::<CopyNumberVariant>();
    // SAFETY: the canonical top-level alias form contains a valid region,
    // count, and reference ploidy.
    let parsed = parsed.unwrap();

    assert_eq!(count, CopyNumberCount::new(3));
    assert_eq!(reference.count().get(), reference.ploidy().get());
    assert_eq!(reference.change(), CopyNumberChange::Reference);
    assert_eq!(variant.ploidy(), CopyNumberPloidy::DIPLOID);
    let count_from_log2 = CopyNumberCount::try_from_log2(log2, CopyNumberPloidy::DIPLOID);
    // SAFETY: `log2(3 / 2)` round-trips to the original typed copy-number
    // count.
    let count_from_log2 = count_from_log2.unwrap();
    let count_from_log10 = CopyNumberCount::try_from_log10(log10, CopyNumberPloidy::DIPLOID);
    // SAFETY: `log10(3 / 2)` round-trips to the original typed copy-number
    // count.
    let count_from_log10 = count_from_log10.unwrap();
    let variant_from_log2 =
        CopyNumberVariant::try_from_log2("seq0", span(100, 200), log2, CopyNumberPloidy::DIPLOID);
    // SAFETY: `log2(3 / 2)` round-trips to the original top-level copy-number
    // variant.
    let variant_from_log2 = variant_from_log2.unwrap();
    let variant_from_log10 =
        CopyNumberVariant::try_from_log10("seq0", span(100, 200), log10, CopyNumberPloidy::DIPLOID);
    // SAFETY: `log10(3 / 2)` round-trips to the original top-level copy-number
    // variant.
    let variant_from_log10 = variant_from_log10.unwrap();

    assert_eq!(count_from_log2, count);
    assert_eq!(count_from_log10, count);
    assert_eq!(variant.change(), CopyNumberChange::Gain);
    assert_eq!(parsed, variant);
    assert_eq!(variant_from_log2, variant);
    assert_eq!(variant_from_log10, variant);
    assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
}

#[test]
fn constructs_count_and_ploidy_values() {
    assert_eq!(Count::new(3).get(), 3);
    assert_eq!(Ploidy::HAPLOID.get(), 1);
    assert_eq!(Ploidy::DIPLOID.get(), 2);
    // SAFETY: `4` is a valid nonzero ploidy.
    assert_eq!(Ploidy::try_new(4).unwrap().get(), 4);
    // SAFETY: `4` is a valid nonzero ploidy.
    assert_eq!(Ploidy::try_from(4).unwrap().get(), 4);
    assert_eq!(Ploidy::try_new(0), Err(PloidyError::Zero));
    assert_eq!(Ploidy::try_from(0), Err(PloidyError::Zero));
}

#[test]
fn converts_exact_counts_to_and_from_logarithmic_ratios() {
    let count = Count::new(3);
    let log2 = (1.5_f64).log2();
    let log10 = (1.5_f64).log10();

    // SAFETY: `log2(3 / 2)` maps exactly back to three copies at diploid
    // ploidy.
    let from_log2 = Count::try_from_log2(log2, Ploidy::DIPLOID).unwrap();
    // SAFETY: `log10(3 / 2)` maps exactly back to three copies at diploid
    // ploidy.
    let from_log10 = Count::try_from_log10(log10, Ploidy::DIPLOID).unwrap();

    assert_eq!(from_log2, count);
    assert_eq!(from_log10, count);
    assert!((count.log2(Ploidy::DIPLOID) - log2).abs() < f64::EPSILON);
    assert!((count.log10(Ploidy::DIPLOID) - log10).abs() < f64::EPSILON);
}

#[test]
fn stores_reference_ploidy_and_derives_change() {
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and diploid ploidy.
    let variant = Variant::try_new("seq0", span(100, 200), 3, Ploidy::DIPLOID).unwrap();

    assert_eq!(variant.contig().as_str(), "seq0");
    assert_eq!(variant.span(), span(100, 200));
    assert_eq!(variant.span().start().get(), 100);
    assert_eq!(variant.span().end().get(), 200);
    assert_eq!(variant.count(), Count::new(3));
    assert_eq!(variant.ploidy(), Ploidy::DIPLOID);
    assert_eq!(variant.change(), Change::Gain);
    assert_eq!(variant.log2(), Count::new(3).log2(Ploidy::DIPLOID));
    assert_eq!(variant.log10(), Count::new(3).log10(Ploidy::DIPLOID));
}

#[test]
fn constructs_variants_from_exact_logarithmic_ratios() {
    let diploid_log2 =
        Variant::try_from_log2("seq0", span(100, 200), (1.5_f64).log2(), Ploidy::DIPLOID);
    // SAFETY: `log2(3 / 2)` must reconstruct three copies at diploid ploidy.
    let diploid_log2 = diploid_log2.unwrap();
    let haploid_log10 = Variant::try_from_log10("seq0", span(300, 400), 0.0, Ploidy::HAPLOID);
    // SAFETY: `log10(1 / 1)` must reconstruct one copy at haploid ploidy.
    let haploid_log10 = haploid_log10.unwrap();
    // SAFETY: `4` is a valid nonzero ploidy.
    let tetraploid = Ploidy::try_new(4).unwrap();
    let tetraploid_log2 =
        Variant::try_from_log2("seq0", span(500, 600), (1.5_f64).log2(), tetraploid);
    // SAFETY: `log2(6 / 4)` must reconstruct six copies while preserving
    // tetraploid identity.
    let tetraploid_log2 = tetraploid_log2.unwrap();

    assert_eq!(diploid_log2.count(), Count::new(3));
    assert_eq!(diploid_log2.ploidy(), Ploidy::DIPLOID);
    assert_eq!(diploid_log2.change(), Change::Gain);
    assert_eq!(haploid_log10.count(), Count::new(1));
    assert_eq!(haploid_log10.ploidy(), Ploidy::HAPLOID);
    assert_eq!(haploid_log10.change(), Change::Reference);
    assert_eq!(tetraploid_log2.count(), Count::new(6));
    assert_eq!(tetraploid_log2.ploidy(), tetraploid);
    assert_eq!(tetraploid_log2.change(), Change::Gain);
}

#[test]
fn constructs_logarithmic_variants_for_complete_copy_loss() {
    let zero_from_log2 =
        Variant::try_from_log2("seq0", span(100, 200), f64::NEG_INFINITY, Ploidy::DIPLOID);
    // SAFETY: negative infinity is defined to map to zero copies.
    let zero_from_log2 = zero_from_log2.unwrap();
    let zero_from_log10 =
        Variant::try_from_log10("seq0", span(300, 400), f64::NEG_INFINITY, Ploidy::DIPLOID);
    // SAFETY: negative infinity is defined to map to zero copies.
    let zero_from_log10 = zero_from_log10.unwrap();

    assert_eq!(zero_from_log2.count(), Count::new(0));
    assert_eq!(zero_from_log2.ploidy(), Ploidy::DIPLOID);
    assert_eq!(zero_from_log2.change(), Change::Loss);
    assert_eq!(zero_from_log10.count(), Count::new(0));
    assert_eq!(zero_from_log10.ploidy(), Ploidy::DIPLOID);
    assert_eq!(zero_from_log10.change(), Change::Loss);
}

#[test]
fn rejects_non_integral_logarithmic_variant_counts() {
    let from_log2 =
        Variant::try_from_log2("seq0", span(100, 200), (1.25_f64).log2(), Ploidy::DIPLOID);
    let from_log10 =
        Variant::try_from_log10("seq0", span(100, 200), (1.25_f64).log10(), Ploidy::DIPLOID);

    assert_eq!(
        from_log2,
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::NonIntegral,
        ))
    );
    assert_eq!(
        from_log10,
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::NonIntegral,
        ))
    );
}

#[test]
fn rejects_overflow_and_underflow_in_logarithmic_variant_construction() {
    let overflow = Variant::try_from_log2(
        "seq0",
        span(100, 200),
        ((f64::from(u32::MAX) + 1.0) / 2.0).log2(),
        Ploidy::DIPLOID,
    );
    let underflow = Variant::try_from_log10(
        "seq0",
        span(100, 200),
        (5e-301_f64).log10(),
        Ploidy::DIPLOID,
    );

    assert_eq!(
        overflow,
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::Overflow,
        ))
    );
    assert_eq!(
        underflow,
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::Underflow,
        ))
    );
}

#[test]
fn rejects_invalid_contigs_in_logarithmic_variant_construction() {
    let err = Variant::try_from_log2("", span(100, 200), (1.5_f64).log2(), Ploidy::DIPLOID);

    assert!(matches!(
        err,
        Err(LogarithmicVariantError::Variant(Error::Contig(_)))
    ));
}

#[test]
fn reference_ploidy_participates_in_identity() {
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and diploid ploidy.
    let diploid = Variant::try_new("seq0", span(100, 200), 3, Ploidy::DIPLOID).unwrap();
    // SAFETY: `3` is a valid nonzero ploidy.
    let triploid_ploidy = Ploidy::try_new(3).unwrap();
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and triploid ploidy.
    let triploid = Variant::try_new("seq0", span(100, 200), 3, triploid_ploidy).unwrap();

    assert_ne!(diploid, triploid);
}

#[test]
fn round_trips_a_non_diploid_variant_through_the_canonical_form() {
    // SAFETY: `4` is a valid nonzero ploidy.
    let tetraploid = Ploidy::try_new(4).unwrap();
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and tetraploid ploidy.
    let variant = Variant::try_new("seq0", span(100, 200), 3, tetraploid).unwrap();
    let rendered = variant.to_string();

    assert_eq!(rendered, "seq0:100-200(i):3/4");
    // SAFETY: parsing a displayed valid variant should reconstruct the original
    // value.
    let reparsed = rendered.parse::<Variant>().unwrap();

    assert_eq!(reparsed, variant);
}

#[test]
fn classifies_loss_reference_gain_and_complete_loss() {
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and diploid ploidy.
    let loss = Variant::try_new("seq0", span(100, 200), 1, Ploidy::DIPLOID).unwrap();
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and diploid ploidy.
    let reference = Variant::try_new("seq0", span(100, 200), 2, Ploidy::DIPLOID).unwrap();
    // SAFETY: the constructor is expected to accept this valid contig, span,
    // and diploid ploidy.
    let gain = Variant::try_new("seq0", span(100, 200), 3, Ploidy::DIPLOID).unwrap();
    // SAFETY: the constructor is expected to accept a complete copy loss with a
    // valid diploid ploidy.
    let complete_loss = Variant::try_new("seq0", span(100, 200), 0, Ploidy::DIPLOID).unwrap();

    assert_eq!(loss.change(), Change::Loss);
    assert_eq!(reference.change(), Change::Reference);
    assert_eq!(gain.change(), Change::Gain);
    assert_eq!(complete_loss.count(), Count::new(0));
    assert_eq!(complete_loss.change(), Change::Loss);
}

#[test]
fn accepts_spans_converted_from_base_coordinates() -> Result<(), Box<dyn std::error::Error>> {
    let segment = Span::<Base>::try_new(101, 200)?.into_equivalent_interbase();
    let single_base = Span::<Base>::try_new(150, 150)?.into_equivalent_interbase();

    assert_eq!(
        Variant::try_new("seq0", segment, 3, Ploidy::DIPLOID)?,
        Variant::try_new("seq0", span(100, 200), 3, Ploidy::DIPLOID)?
    );
    assert_eq!(
        Variant::try_new("seq0", single_base, 1, Ploidy::DIPLOID)?.to_string(),
        "seq0:149-150(i):1/2"
    );

    Ok(())
}

#[test]
fn accepts_interbase_pairs_and_spans_interchangeably() -> Result<(), Box<dyn std::error::Error>> {
    let log2 = Count::new(3).log2(Ploidy::DIPLOID);
    let log10 = Count::new(3).log10(Ploidy::DIPLOID);
    let expected = Variant::try_new("seq0", span(100, 200), 3, Ploidy::DIPLOID)?;

    assert_eq!(
        Variant::try_new("seq0", (100, 200), 3, Ploidy::DIPLOID)?,
        expected
    );
    assert_eq!(
        Variant::try_from_log2("seq0", (100, 200), log2, Ploidy::DIPLOID)?,
        expected
    );
    assert_eq!(
        Variant::try_from_log10("seq0", (100, 200), log10, Ploidy::DIPLOID)?,
        expected
    );

    Ok(())
}

#[test]
fn rejects_empty_and_reversed_pairs() {
    assert_eq!(
        Variant::try_new("seq0", (100, 100), 2, Ploidy::DIPLOID),
        Err(Error::EmptyRegion)
    );
    assert_eq!(
        Variant::try_new("seq0", (200, 100), 2, Ploidy::DIPLOID),
        Err(Error::ReversedRegion)
    );
    assert_eq!(
        Variant::try_from_log2("seq0", (200, 100), 1.0, Ploidy::DIPLOID),
        Err(LogarithmicVariantError::Variant(Error::ReversedRegion))
    );
}

#[test]
fn rejects_empty_and_reversed_regions() {
    assert!(matches!(
        Variant::try_new("seq0", span(100, 100), 2, Ploidy::DIPLOID),
        Err(Error::EmptyRegion)
    ));
    assert!(matches!(
        Variant::try_new("seq0", span(200, 100), 2, Ploidy::DIPLOID),
        Err(Error::ReversedRegion)
    ));
}

#[test]
fn parses_and_displays_the_canonical_form() {
    // SAFETY: the parser is expected to accept the canonical copy-number form.
    let variant = "seq0:100-200(i):3/2".parse::<Variant>().unwrap();
    assert_eq!(variant.ploidy(), Ploidy::DIPLOID);
    assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
}

#[test]
fn round_trips_a_variant_whose_contig_contains_separators() {
    // SAFETY: the constructor is expected to accept this non-empty contig,
    // span, and diploid ploidy.
    let variant = Variant::try_new("assembly:chr:1", span(100, 200), 3, Ploidy::DIPLOID).unwrap();
    let rendered = variant.to_string();

    assert_eq!(rendered, "assembly:chr:1:100-200(i):3/2");
    // SAFETY: parsing a displayed valid variant should reconstruct the original
    // value.
    let reparsed = rendered.parse::<Variant>().unwrap();

    assert_eq!(reparsed, variant);
}

#[test]
fn rejects_a_missing_interbase_qualifier() {
    let err = "seq0:100-200:3/2".parse::<Variant>().unwrap_err();
    assert!(matches!(err, ParseError::Qualifier { .. }));
}

#[test]
fn rejects_a_malformed_span() {
    let err = "seq0:100200(i):3/2".parse::<Variant>().unwrap_err();
    assert!(matches!(err, ParseError::Span { region, .. } if region == "100200"));
}

#[test]
fn rejects_a_span_with_an_invalid_position() {
    let start = "seq0:abc-200(i):3/2".parse::<Variant>().unwrap_err();
    let end = "seq0:100-(i):3/2".parse::<Variant>().unwrap_err();
    let extra = "seq0:100-200-300(i):3/2".parse::<Variant>().unwrap_err();

    assert!(matches!(start, ParseError::Span { region, .. } if region == "abc-200"));
    assert!(matches!(end, ParseError::Span { region, .. } if region == "100-"));
    assert!(matches!(extra, ParseError::Span { region, .. } if region == "100-200-300"));
}

#[test]
fn rejects_a_non_integral_count() {
    let err = "seq0:100-200(i):3.5/2".parse::<Variant>().unwrap_err();
    assert!(matches!(err, ParseError::Copies { .. }));
}

#[test]
fn rejects_a_count_only_copy_number_string() {
    let err = "seq0:100-200(i):3".parse::<Variant>().unwrap_err();

    assert_eq!(err, ParseError::Format("seq0:100-200(i):3".to_string()));
}

#[test]
fn rejects_an_invalid_ploidy() {
    let err = "seq0:100-200(i):3/not-a-number"
        .parse::<Variant>()
        .unwrap_err();

    assert!(matches!(err, ParseError::Ploidy { .. }));
}

#[test]
fn rejects_a_zero_ploidy() {
    let err = "seq0:100-200(i):3/0".parse::<Variant>().unwrap_err();

    assert_eq!(err, ParseError::ZeroPloidy);
}

#[test]
fn rejects_invalid_logarithmic_values() {
    assert_eq!(
        Count::try_from_log2(f64::NAN, Ploidy::DIPLOID),
        Err(LogarithmicError::NotANumber)
    );
    assert_eq!(
        Count::try_from_log10(f64::INFINITY, Ploidy::DIPLOID),
        Err(LogarithmicError::PositiveInfinity)
    );
    assert_eq!(
        Count::try_from_log2(-1076.0, Ploidy::DIPLOID),
        Err(LogarithmicError::Underflow)
    );
    assert_eq!(
        Count::try_from_log2(((f64::from(u32::MAX) + 1.0) / 2.0).log2(), Ploidy::DIPLOID),
        Err(LogarithmicError::Overflow)
    );
    assert_eq!(
        Count::try_from_log2((1.25_f64).log2(), Ploidy::DIPLOID),
        Err(LogarithmicError::NonIntegral)
    );
}

#[test]
fn accepts_a_maximum_count_log2_round_trip_within_tolerance() {
    let max_count = Count::new(u32::MAX);
    let log2 = max_count.log2(Ploidy::DIPLOID);

    // SAFETY: a logarithmic round trip from a valid maximum count must
    // reconstruct the same count.
    let round_trip = Count::try_from_log2(log2, Ploidy::DIPLOID).unwrap();

    assert_eq!(round_trip, max_count);
}

#[test]
fn accepts_large_count_log10_round_trips() {
    for count in [100_000_001, 200_000_002, u32::MAX] {
        let count = Count::new(count);

        for ploidy in [Ploidy::HAPLOID, Ploidy::DIPLOID] {
            let log10 = count.log10(ploidy);
            assert_eq!(Count::try_from_log10(log10, ploidy), Ok(count));
        }
    }
}

#[test]
fn round_trips_every_small_count_across_ploidies() {
    // Reconstructing a count from its logarithm lands slightly above the true
    // count for some values and slightly below it for others, so this sweep
    // fails if the conversion floors, truncates, or takes the ceiling instead
    // of rounding to the nearest count.
    for ploidy in 1..=8 {
        // SAFETY: every ploidy in this range is nonzero.
        let ploidy = Ploidy::try_new(ploidy).unwrap();

        for count in 0..=10_000 {
            let count = Count::new(count);
            let log2 = count.log2(ploidy);
            let log10 = count.log10(ploidy);

            assert_eq!(Count::try_from_log2(log2, ploidy), Ok(count));
            assert_eq!(Count::try_from_log10(log10, ploidy), Ok(count));
        }
    }
}

#[test]
fn rejects_measured_logarithmic_ratios() {
    // These measured ratios sit near three copies at diploid ploidy but are not
    // the logarithm of any count, so they are rejected rather than rounded.
    assert_eq!(
        Count::try_from_log2(0.58, Ploidy::DIPLOID),
        Err(LogarithmicError::NonIntegral)
    );
    assert_eq!(
        Count::try_from_log10(0.17, Ploidy::DIPLOID),
        Err(LogarithmicError::NonIntegral)
    );
    assert_eq!(
        Variant::try_from_log2("seq0", span(100, 200), 0.58, Ploidy::DIPLOID),
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::NonIntegral,
        ))
    );
    assert_eq!(
        Variant::try_from_log10("seq0", span(100, 200), 0.17, Ploidy::DIPLOID),
        Err(LogarithmicVariantError::Logarithmic(
            LogarithmicError::NonIntegral,
        ))
    );
}

#[test]
fn rejects_counts_halfway_between_integers() {
    for copies in [1.5_f64, 2.5, 3.5] {
        let ratio = copies / 2.0;

        assert_eq!(
            Count::try_from_log2(ratio.log2(), Ploidy::DIPLOID),
            Err(LogarithmicError::NonIntegral)
        );
        assert_eq!(
            Count::try_from_log10(ratio.log10(), Ploidy::DIPLOID),
            Err(LogarithmicError::NonIntegral)
        );
    }
}

#[test]
fn distinguishes_fractional_counts_below_and_above_one_copy() {
    // A fractional count that rounds to zero copies is an underflow, while one
    // that rounds to a positive count is non-integral.
    let below_one = 0.3_f64 / 2.0;
    let above_one = 1.3_f64 / 2.0;

    assert_eq!(
        Count::try_from_log2(below_one.log2(), Ploidy::DIPLOID),
        Err(LogarithmicError::Underflow)
    );
    assert_eq!(
        Count::try_from_log10(below_one.log10(), Ploidy::DIPLOID),
        Err(LogarithmicError::Underflow)
    );
    assert_eq!(
        Count::try_from_log2(above_one.log2(), Ploidy::DIPLOID),
        Err(LogarithmicError::NonIntegral)
    );
    assert_eq!(
        Count::try_from_log10(above_one.log10(), Ploidy::DIPLOID),
        Err(LogarithmicError::NonIntegral)
    );
}

#[test]
fn accepts_negative_infinity_and_tolerant_rounding() {
    // SAFETY: negative infinity is defined to round-trip to zero copies.
    let zero_from_log2 = Count::try_from_log2(f64::NEG_INFINITY, Ploidy::DIPLOID).unwrap();
    // SAFETY: negative infinity is defined to round-trip to zero copies.
    let zero_from_log10 = Count::try_from_log10(f64::NEG_INFINITY, Ploidy::DIPLOID).unwrap();
    let within_tolerance = ((3.0 + 12.0 * f64::EPSILON) / 2.0).log2();

    // SAFETY: this logarithmic ratio stays within the integral tolerance.
    let tolerated = Count::try_from_log2(within_tolerance, Ploidy::DIPLOID).unwrap();

    assert_eq!(zero_from_log2, Count::new(0));
    assert_eq!(zero_from_log10, Count::new(0));
    assert_eq!(tolerated, Count::new(3));
    assert!(Count::new(0).log2(Ploidy::DIPLOID).is_infinite());
    assert!(Count::new(0).log2(Ploidy::DIPLOID).is_sign_negative());
    assert!(Count::new(0).log10(Ploidy::DIPLOID).is_infinite());
    assert!(Count::new(0).log10(Ploidy::DIPLOID).is_sign_negative());
}

#[test]
fn rejects_finite_inputs_that_round_to_zero() {
    let tiny_log2 = (5e-301_f64).log2();

    assert_eq!(
        Count::try_from_log2(tiny_log2, Ploidy::DIPLOID),
        Err(LogarithmicError::Underflow)
    );
}

#[test]
fn maps_an_invalid_contig_to_the_dedicated_parse_error() {
    let err = ":100-200(i):3/2".parse::<Variant>().unwrap_err();

    assert!(matches!(err, ParseError::Contig(_)));
}

#[test]
fn maps_an_empty_region_to_the_dedicated_parse_error() {
    let err = "seq0:100-100(i):3/2".parse::<Variant>().unwrap_err();

    assert_eq!(err, ParseError::EmptyRegion);
}

#[test]
fn maps_a_reversed_region_to_the_dedicated_parse_error() {
    let err = "seq0:200-100(i):3/2".parse::<Variant>().unwrap_err();

    assert_eq!(err, ParseError::ReversedRegion);
}
