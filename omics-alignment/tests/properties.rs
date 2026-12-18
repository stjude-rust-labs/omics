//! Deterministic property-based integration tests for `omics-alignment`.

use std::mem::discriminant;

use omics_alignment::algorithm::Error;
use omics_alignment::algorithm::Outcome;
use omics_alignment::algorithm::Score;
use omics_alignment::algorithm::Scoring;
use omics_alignment::algorithm::global;
use omics_alignment::algorithm::local;
use omics_alignment::algorithm::simd;
use omics_alignment::cigar::Cigar;
use omics_alignment::cigar::Operation;
use omics_alignment::cigar::OperationKind;
use omics_coordinate::Strand;
use omics_coordinate::interbase::Coordinate;
use omics_coordinate::position::Number;

/// Number of deterministic cases generated per property test.
const CASES: usize = 360;

/// Small DNA alphabet used to create frequent matches and ties.
const DNA_ALPHABET: &[u8] = b"ACGT";

/// Tiny binary alphabet used to stress tie-breaking and long runs.
const BINARY_ALPHABET: &[u8] = b"AB";

/// Non-clipping CIGAR operation kinds legal anywhere in a CIGAR.
const INTERIOR_KINDS: &[OperationKind] = &[
    OperationKind::Match,
    OperationKind::Insertion,
    OperationKind::Deletion,
    OperationKind::ReferenceSkip,
    OperationKind::Padding,
    OperationKind::SequenceMatch,
    OperationKind::SequenceMismatch,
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

    /// Returns a pseudo-random `u8`.
    fn next_u8(&mut self) -> u8 {
        self.next_u64().to_le_bytes()[0]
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

    /// Generates a random byte sequence drawn from either a binary, DNA, or
    /// full-byte alphabet with lengths spanning empty, short, and multi-vector.
    fn sequence(&mut self, len: usize, alphabet_mode: u64) -> Vec<u8> {
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            let byte = match alphabet_mode {
                0 => self.pick(BINARY_ALPHABET),
                1 => self.pick(DNA_ALPHABET),
                _ => self.next_u8(),
            };
            out.push(byte);
        }
        out
    }

    /// Generates a sequence length covering empty, short, and multi-vector
    /// sizes up to 80 bytes.
    fn seq_len(&mut self) -> usize {
        match self.range(5) {
            0 => 0,
            1 => 1 + self.range_usize(8),
            2 => 9 + self.range_usize(24),
            3 => 33 + self.range_usize(32),
            _ => 65 + self.range_usize(16),
        }
    }

    /// Generates a valid [`Cigar`] with SAM-legal clipping placement.
    fn cigar(&mut self) -> Cigar {
        let mut ops: Vec<Operation> = Vec::new();
        let mut ref_used: Number = 0;
        let mut query_used: Number = 0;

        let mut push_op = |rng: &mut Self, kind: OperationKind| {
            let max_len = match rng.range(4) {
                0 => 1,
                1 => 20,
                2 => 10_000,
                _ => 1_000_000,
            };
            let mut len = 1 + rng.next_number() % max_len;
            if kind.consumes_reference() {
                let remaining = Number::MAX - ref_used;
                if remaining == 0 {
                    return;
                }
                len = len.min(remaining);
                ref_used += len;
            }
            if kind.consumes_query() {
                let remaining = Number::MAX - query_used;
                if remaining == 0 {
                    return;
                }
                len = len.min(remaining);
                query_used += len;
            }
            ops.push(Operation::try_new(kind, len).unwrap());
        };

        let mut has_leading = false;
        if self.range(3) == 0 {
            push_op(self, OperationKind::HardClip);
            has_leading = true;
        }
        if self.range(3) == 0 {
            push_op(self, OperationKind::SoftClip);
            has_leading = true;
        }

        let interior_count = if has_leading {
            self.range_usize(8)
        } else {
            1 + self.range_usize(8)
        };
        for _ in 0..interior_count {
            let kind = self.pick(INTERIOR_KINDS);
            push_op(self, kind);
        }

        if self.range(3) == 0 {
            push_op(self, OperationKind::SoftClip);
        }
        if self.range(3) == 0 {
            push_op(self, OperationKind::HardClip);
        }

        if ops.is_empty() {
            ops.push(Operation::try_new(OperationKind::Match, 1).unwrap());
        }

        Cigar::try_new(ops).unwrap()
    }

    /// Generates valid [`Scoring`] covering `i16`-lane, `i32`-lane, and
    /// scalar-fallback score bounds.
    fn scoring_for_tier(&mut self, tier: u64) -> Scoring {
        match tier {
            // Fits i16 lanes (bound <= 32_767 even for lengths 80 + 80 = 160).
            0 => {
                let m = 1 + self.range(16) as Score;
                let x = -(self.range(16) as Score);
                let o = -(self.range(16) as Score);
                let e = -(self.range(16) as Score);
                Scoring::try_new(m, x, o, e).unwrap()
            }
            // Forces i32 lanes (bound > i16::MAX and <= i32::MAX).
            1 => {
                let m = 1_000 + self.range(50_000) as Score;
                let x = -(1_000 + self.range(50_000) as Score);
                let o = -(1_000 + self.range(50_000) as Score);
                let e = -(self.range(50_000) as Score);
                Scoring::try_new(m, x, o, e).unwrap()
            }
            // Forces scalar fallback (large scores exceeding i32::MAX).
            _ => match self.range(4) {
                0 => Scoring::try_new(1, -1, Score::MIN, -1).unwrap(),
                1 => Scoring::try_new(Score::MAX / 4, -1, -1, -1).unwrap(),
                2 => {
                    let big = (i32::MAX as Score) + 1 + self.range(10_000) as Score;
                    Scoring::try_new(big, -big, -big, -big).unwrap()
                }
                _ => {
                    let big = (i32::MAX as Score) / 2 + 5_000 + self.range(10_000) as Score;
                    Scoring::try_new(big, -(big / 2), -big, -1).unwrap()
                }
            },
        }
    }

    /// Computes the checked full-path magnitude bound matching
    /// `wavefront::score_bound`.
    fn score_bound(ref_len: usize, query_len: usize, scoring: Scoring) -> Option<u64> {
        let steps = u64::try_from(ref_len.checked_add(query_len)?).ok()?;
        let mag = [
            scoring.match_score().unsigned_abs(),
            scoring.mismatch_score().unsigned_abs(),
            scoring.gap_open_score().unsigned_abs(),
            scoring.gap_extend_score().unsigned_abs(),
        ]
        .into_iter()
        .max()
        .unwrap_or(0);
        steps.checked_mul(mag)
    }
}

/// Asserts that two alignment results match on either `Ok` value or `Err`
/// discriminant and message.
fn assert_same_result<T: Eq + std::fmt::Debug>(
    mode: &str,
    seed: u64,
    case: usize,
    actual: Result<T, Error>,
    expected: Result<T, Error>,
) {
    match (actual, expected) {
        (Ok(a), Ok(e)) => assert_eq!(
            a, e,
            "{mode} SIMD result differs from scalar (seed={seed:#X}, case={case})"
        ),
        (Err(a), Err(e)) => {
            assert_eq!(
                discriminant(&a),
                discriminant(&e),
                "{mode} error variant differs (seed={seed:#X}, case={case}): simd={a:?}, \
                 scalar={e:?}"
            );
            assert_eq!(
                a.to_string(),
                e.to_string(),
                "{mode} error message differs (seed={seed:#X}, case={case})"
            );
        }
        (a, e) => {
            panic!("{mode} Ok/Err mismatch (seed={seed:#X}, case={case}): simd={a:?}, scalar={e:?}")
        }
    }
}

/// Verifies step counts, consumed axis lengths, and end coordinates of
/// `Outcome::into_alignment`.
fn assert_alignment_invariants(
    outcome: Outcome,
    reference_origin: Coordinate,
    query_origin: Coordinate,
    seed: u64,
    case: usize,
    label: &str,
) {
    let cigar = outcome.cigar().clone();
    let ref_range = outcome.reference_range().clone();
    let query_range = outcome.query_range().clone();

    let expected_ref_start = reference_origin
        .clone()
        .into_move_forward(Number::try_from(ref_range.start).unwrap())
        .unwrap();
    let expected_query_start = query_origin
        .clone()
        .into_move_forward(Number::try_from(query_range.start).unwrap())
        .unwrap();
    let expected_ref_end = reference_origin
        .clone()
        .into_move_forward(Number::try_from(ref_range.end).unwrap())
        .unwrap();
    let expected_query_end = query_origin
        .clone()
        .into_move_forward(Number::try_from(query_range.end).unwrap())
        .unwrap();

    let alignment = outcome
        .into_alignment(reference_origin, query_origin)
        .unwrap_or_else(|err| {
            panic!("{label} into_alignment failed (seed={seed:#X}, case={case}): {err:?}")
        });

    assert_eq!(
        alignment.cigar(),
        &cigar,
        "{label} CIGAR mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        alignment.reference_start(),
        &expected_ref_start,
        "{label} reference_start mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        alignment.query_start(),
        &expected_query_start,
        "{label} query_start mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        alignment.reference_end(),
        &expected_ref_end,
        "{label} reference_end mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        alignment.query_end(),
        &expected_query_end,
        "{label} query_end mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        usize::try_from(alignment.reference_length()).unwrap(),
        ref_range.len(),
        "{label} reference_length != reference_range.len() (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        usize::try_from(alignment.query_length()).unwrap(),
        query_range.len(),
        "{label} query_length != query_range.len() (seed={seed:#X}, case={case})"
    );

    let steps: Vec<_> = alignment.steps().collect();
    assert_eq!(
        steps.len(),
        cigar.operations().len(),
        "{label} step count != CIGAR operation count (seed={seed:#X}, case={case})"
    );

    let mut ref_steps_len: Number = 0;
    let mut query_steps_len: Number = 0;
    let mut ref_cursor = expected_ref_start.clone();
    let mut query_cursor = expected_query_start.clone();

    for (index, (step, op)) in steps.iter().zip(cigar.iter()).enumerate() {
        assert_eq!(
            step.operation(),
            *op,
            "{label} step {index} op mismatch (seed={seed:#X}, case={case})"
        );

        match step.reference() {
            Some(interval) => {
                assert!(
                    op.kind().consumes_reference(),
                    "{label} step {index} unexpectedly has reference interval (seed={seed:#X}, \
                     case={case})"
                );
                let (start, end) = interval.clone().into_coordinates();
                assert_eq!(start, ref_cursor);
                let next = ref_cursor.clone().into_move_forward(op.length()).unwrap();
                assert_eq!(end, next);
                ref_cursor = next;
                ref_steps_len += op.length();
            }
            None => assert!(
                !op.kind().consumes_reference(),
                "{label} step {index} missing reference interval (seed={seed:#X}, case={case})"
            ),
        }

        match step.query() {
            Some(interval) => {
                assert!(
                    op.kind().consumes_query(),
                    "{label} step {index} unexpectedly has query interval (seed={seed:#X}, \
                     case={case})"
                );
                let (start, end) = interval.clone().into_coordinates();
                assert_eq!(start, query_cursor);
                let next = query_cursor.clone().into_move_forward(op.length()).unwrap();
                assert_eq!(end, next);
                query_cursor = next;
                query_steps_len += op.length();
            }
            None => assert!(
                !op.kind().consumes_query(),
                "{label} step {index} missing query interval (seed={seed:#X}, case={case})"
            ),
        }
    }

    assert_eq!(
        ref_steps_len,
        cigar.reference_length(),
        "{label} summed reference step lengths mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        query_steps_len,
        cigar.query_length(),
        "{label} summed query step lengths mismatch (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        &ref_cursor,
        alignment.reference_end(),
        "{label} reference cursor did not reach reference_end (seed={seed:#X}, case={case})"
    );
    assert_eq!(
        &query_cursor,
        alignment.query_end(),
        "{label} query cursor did not reach query_end (seed={seed:#X}, case={case})"
    );
}

#[test]
fn cigar_round_trips_through_display_and_from_str() {
    const SEED: u64 = 0xA119_C16A_0000_0001;
    let mut rng = SplitMix64::new(SEED);

    for case in 0..CASES {
        let cigar = rng.cigar();
        let rendered = cigar.to_string();
        let reparsed = rendered.parse::<Cigar>().unwrap_or_else(|err| {
            panic!(
                "Cigar parse failed (seed={SEED:#X}, case={case}, rendered={rendered:?}): {err:?}"
            )
        });

        assert_eq!(
            reparsed, cigar,
            "Cigar round-trip mismatch (seed={SEED:#X}, case={case}, rendered={rendered:?})"
        );
        assert_eq!(
            reparsed.reference_length(),
            cigar.reference_length(),
            "Cigar reference_length mismatch (seed={SEED:#X}, case={case})"
        );
        assert_eq!(
            reparsed.query_length(),
            cigar.query_length(),
            "Cigar query_length mismatch (seed={SEED:#X}, case={case})"
        );
    }
}

#[test]
fn simd_matches_scalar_for_global_and_local_alignment() {
    const SEED: u64 = 0xA119_51AD_0000_0002;
    let mut rng = SplitMix64::new(SEED);
    let mut saw_i16 = false;
    let mut saw_i32 = false;
    let mut saw_scalar = false;

    for case in 0..CASES {
        let tier = (case as u64) % 3;
        let alphabet_mode = (case as u64 / 3) % 3;
        let (ref_len, query_len) = match case {
            0 => (0, 0),
            1 => (0, 17),
            2 => (19, 0),
            _ => (rng.seq_len(), rng.seq_len()),
        };

        let reference = rng.sequence(ref_len, alphabet_mode);
        let query = rng.sequence(query_len, alphabet_mode);
        let scoring = rng.scoring_for_tier(tier);

        match SplitMix64::score_bound(reference.len(), query.len(), scoring) {
            Some(bound) if bound <= i16::MAX as u64 => saw_i16 = true,
            Some(bound) if bound <= i32::MAX as u64 => saw_i32 = true,
            _ => saw_scalar = true,
        }

        assert_same_result(
            "global",
            SEED,
            case,
            simd::global(&reference, &query, scoring),
            global(&reference, &query, scoring),
        );
        assert_same_result(
            "local",
            SEED,
            case,
            simd::local(&reference, &query, scoring),
            local(&reference, &query, scoring),
        );
    }

    assert!(
        saw_i16 && saw_i32 && saw_scalar,
        "expected i16 ({saw_i16}), i32 ({saw_i32}), and scalar ({saw_scalar}) bounds to be covered"
    );
}

#[test]
fn outcome_into_alignment_invariants_hold_on_mixed_strands() {
    const SEED: u64 = 0xA119_A119_0000_0003;
    let mut rng = SplitMix64::new(SEED);
    let strands = [
        (Strand::Positive, Strand::Positive),
        (Strand::Positive, Strand::Negative),
        (Strand::Negative, Strand::Positive),
        (Strand::Negative, Strand::Negative),
    ];

    for case in 0..CASES {
        let alphabet_mode = (case as u64) % 2;
        let ref_len = rng.seq_len();
        let query_len = rng.seq_len();
        let (ref_len, query_len) = if ref_len == 0 && query_len == 0 {
            (1, 0)
        } else {
            (ref_len, query_len)
        };

        let reference = rng.sequence(ref_len, alphabet_mode);
        let query = rng.sequence(query_len, alphabet_mode);
        let scoring = rng.scoring_for_tier(0);
        let (ref_strand, query_strand) = strands[case % strands.len()];

        let make_origin = |contig: &str, strand: Strand, len: usize, rng: &mut SplitMix64| {
            let needed = Number::try_from(len).unwrap();
            let pos = match strand {
                Strand::Positive => {
                    let max_start = Number::MAX - needed;
                    if rng.range(5) == 0 {
                        0
                    } else if rng.range(5) == 0 {
                        max_start
                    } else {
                        rng.next_number() % (max_start.saturating_add(1).max(1))
                    }
                }
                Strand::Negative => {
                    let spare = Number::MAX - needed;
                    if rng.range(5) == 0 {
                        needed
                    } else if rng.range(5) == 0 {
                        Number::MAX
                    } else {
                        needed + (rng.next_number() % (spare.saturating_add(1).max(1)))
                    }
                }
            };
            Coordinate::try_new(contig, strand, pos).unwrap()
        };

        let ref_origin = make_origin("ref0", ref_strand, reference.len(), &mut rng);
        let query_origin = make_origin("qry0", query_strand, query.len(), &mut rng);

        let global_outcome = global(&reference, &query, scoring).unwrap();
        assert_alignment_invariants(
            global_outcome,
            ref_origin.clone(),
            query_origin.clone(),
            SEED,
            case,
            "global",
        );

        if let Some(local_outcome) = local(&reference, &query, scoring).unwrap() {
            assert_alignment_invariants(
                local_outcome,
                ref_origin,
                query_origin,
                SEED,
                case,
                "local",
            );
        }
    }
}
