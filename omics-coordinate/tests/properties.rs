//! Deterministic property-based integration tests for `omics-coordinate`.

use std::fmt::Debug;
use std::fmt::Display;
use std::hash::BuildHasher;
use std::hash::Hash;
use std::hash::RandomState;
use std::str::FromStr;

use omics_coordinate::Coordinate;
use omics_coordinate::Interval;
use omics_coordinate::Position;
use omics_coordinate::Span;
use omics_coordinate::Strand;
use omics_coordinate::System;
use omics_coordinate::position::Number;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;

/// Number of deterministic cases generated per property test.
const CASES: usize = 600;

/// Sample contig names exercising alphanumeric and punctuation characters.
const CONTIGS: &[&str] = &[
    "chr1",
    "chrX",
    "seq0",
    "NC_000001.11",
    "contig-alpha",
    "scaffold_42",
    "GL000195.1",
    "HLA-A",
    "chr1_random",
    "1",
];

/// A minimal deterministic SplitMix64 pseudo-random number generator.
struct SplitMix64 {
    /// Current generator state.
    state: u64,
}

impl SplitMix64 {
    /// Creates a new generator initialized with `seed`.
    const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Returns the next pseudo-random `u64`.
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Returns a pseudo-random integer in `0..upper`.
    fn range(&mut self, upper: u64) -> u64 {
        self.next_u64() % upper
    }

    /// Returns a pseudo-random `usize` in `0..upper`.
    fn range_usize(&mut self, upper: usize) -> usize {
        let bound = u64::try_from(upper).unwrap();
        usize::try_from(self.range(bound)).unwrap()
    }

    /// Returns a pseudo-random [`Number`] in `0..upper`.
    fn range_number(&mut self, upper: u64) -> Number {
        Number::try_from(self.range(upper)).unwrap()
    }

    /// Returns a pseudo-random [`Number`].
    fn next_number(&mut self) -> Number {
        let raw = self.next_u64();
        Number::try_from(raw).unwrap_or_else(|_| {
            let [a, b, c, d, ..] = raw.to_le_bytes();
            Number::from(u32::from_le_bytes([a, b, c, d]))
        })
    }

    /// Selects an element from non-empty `items`.
    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.range_usize(items.len())]
    }

    /// Returns a pseudo-random boolean.
    fn next_bool(&mut self) -> bool {
        (self.next_u64() & 1) == 1
    }

    /// Selects a contig name from [`CONTIGS`].
    fn contig(&mut self) -> &'static str {
        self.pick(CONTIGS)
    }

    /// Selects either [`Strand::Positive`] or [`Strand::Negative`].
    fn strand(&mut self) -> Strand {
        if self.next_bool() {
            Strand::Positive
        } else {
            Strand::Negative
        }
    }

    /// Generates a coordinate position covering boundaries, small, mid-range,
    /// and near-`Number::MAX` values.
    fn position_number(&mut self, min: Number) -> Number {
        let max = Number::MAX;
        match self.range(6) {
            0 => min,
            1 => min.saturating_add(1),
            2 => max - self.range_number(16),
            3 => (max / 2).saturating_sub(self.range_number(1024)),
            4 => min.saturating_add(self.range_number(10_000)),
            _ => self.next_number().max(min),
        }
    }

    /// Generates a pair `(start, end)` consistent with `strand` (ascending or
    /// stationary on `+`; descending or stationary on `-`).
    fn directed_pair(&mut self, min: Number, strand: Strand) -> (Number, Number) {
        let a = self.position_number(min);
        let b = if self.range(10) == 0 {
            a
        } else {
            self.position_number(min)
        };
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        match strand {
            Strand::Positive => (lo, hi),
            Strand::Negative => (hi, lo),
        }
    }
}

/// Checks `Display` -> `FromStr` round-trip and `Eq`/`Hash` agreement.
fn assert_round_trip_and_hash<T>(value: &T, seed: u64, case: usize, label: &str)
where
    T: Debug + Display + Eq + FromStr + Hash,
    T::Err: Debug,
{
    let rendered = value.to_string();
    let reparsed = rendered.parse::<T>().unwrap_or_else(|err| {
        panic!(
            "{label} parse failed (seed={seed:#X}, case={case}, value={value:?}, \
             rendered={rendered:?}): {err:?}"
        )
    });
    assert_eq!(
        &reparsed, value,
        "{label} round-trip mismatch (seed={seed:#X}, case={case}, rendered={rendered:?})"
    );
    assert_eq!(
        reparsed.to_string(),
        rendered,
        "{label} display mismatch after round-trip (seed={seed:#X}, case={case})"
    );

    let state = RandomState::new();
    assert_eq!(
        state.hash_one(&reparsed),
        state.hash_one(value),
        "{label} hash mismatch for equal values (seed={seed:#X}, case={case}, value={value:?})"
    );
}

/// Exercises `Position`, `Coordinate`, `Span`, and `Interval` for one system.
fn check_system<S: System>(seed: u64, min: Number, label: &str) {
    let mut rng = SplitMix64::new(seed);

    for case in 0..CASES {
        let p_raw = rng.position_number(min);
        let position = Position::<S>::try_new(p_raw).unwrap_or_else(|err| {
            panic!(
                "{label} Position::try_new failed (seed={seed:#X}, case={case}, raw={p_raw}): \
                 {err:?}"
            )
        });
        assert_round_trip_and_hash(&position, seed, case, &format!("{label} Position"));

        let contig = rng.contig();
        let strand = rng.strand();
        let coordinate = Coordinate::<S>::try_new(contig, strand, p_raw).unwrap_or_else(|err| {
            panic!(
                "{label} Coordinate::try_new failed (seed={seed:#X}, case={case}, \
                 contig={contig:?}, strand={strand}, raw={p_raw}): {err:?}"
            )
        });
        assert_round_trip_and_hash(&coordinate, seed, case, &format!("{label} Coordinate"));

        let span_start = rng.position_number(min);
        let span_end = if rng.range(10) == 0 {
            span_start
        } else {
            rng.position_number(min)
        };
        let span = Span::<S>::try_new(span_start, span_end).unwrap_or_else(|err| {
            panic!(
                "{label} Span::try_new failed (seed={seed:#X}, case={case}, start={span_start}, \
                 end={span_end}): {err:?}"
            )
        });
        assert_round_trip_and_hash(&span, seed, case, &format!("{label} Span"));

        let interval_contig = rng.contig();
        let interval_strand = rng.strand();
        let interval_pair = rng.directed_pair(min, interval_strand);
        let interval = Interval::<S>::try_new(interval_contig, interval_strand, interval_pair)
            .unwrap_or_else(|err| {
                panic!(
                    "{label} Interval::try_new failed (seed={seed:#X}, case={case}, \
                     contig={interval_contig:?}, strand={interval_strand}, \
                     pair={interval_pair:?}): {err:?}"
                )
            });
        assert_round_trip_and_hash(&interval, seed, case, &format!("{label} Interval"));
    }
}

#[test]
fn base_types_round_trip_and_hash_consistently() {
    check_system::<Base>(0xC00D_BA5E_0000_0001, 1, "Base");
}

#[test]
fn interbase_types_round_trip_and_hash_consistently() {
    check_system::<Interbase>(0xC00D_1A7E_0000_0002, 0, "Interbase");
}

#[test]
fn explicit_boundary_values_round_trip_and_hash_consistently() {
    const SEED: u64 = 0xC00D_B0AD_0000_0003;
    let base_values = [1, 2, Number::MAX / 2, Number::MAX - 1, Number::MAX];
    let interbase_values = [0, 1, 2, Number::MAX / 2, Number::MAX - 1, Number::MAX];

    for (case, &v) in base_values.iter().enumerate() {
        let pos = Position::<Base>::try_new(v).unwrap();
        assert_round_trip_and_hash(&pos, SEED, case, "Base boundary Position");
        for strand in [Strand::Positive, Strand::Negative] {
            let coord = Coordinate::<Base>::try_new("chr1", strand, v).unwrap();
            assert_round_trip_and_hash(&coord, SEED, case, "Base boundary Coordinate");
            let interval = Interval::<Base>::try_new("chr1", strand, (v, v)).unwrap();
            assert_round_trip_and_hash(&interval, SEED, case, "Base boundary Interval");
        }
        let span = Span::<Base>::try_new(v, v).unwrap();
        assert_round_trip_and_hash(&span, SEED, case, "Base boundary Span");
    }

    for (case, &v) in interbase_values.iter().enumerate() {
        let pos = Position::<Interbase>::try_new(v).unwrap();
        assert_round_trip_and_hash(&pos, SEED, case, "Interbase boundary Position");
        for strand in [Strand::Positive, Strand::Negative] {
            let coord = Coordinate::<Interbase>::try_new("chr1", strand, v).unwrap();
            assert_round_trip_and_hash(&coord, SEED, case, "Interbase boundary Coordinate");
            let interval = Interval::<Interbase>::try_new("chr1", strand, (v, v)).unwrap();
            assert_round_trip_and_hash(&interval, SEED, case, "Interbase boundary Interval");
        }
        let span = Span::<Interbase>::try_new(v, v).unwrap();
        assert_round_trip_and_hash(&span, SEED, case, "Interbase boundary Span");
    }
}
