//! Deterministic property-based integration tests for `omics-variation`.

use omics_coordinate::Coordinate;
use omics_coordinate::Span;
use omics_coordinate::Strand;
use omics_coordinate::position::Number;
use omics_coordinate::system::Base;
use omics_coordinate::system::Interbase;
use omics_molecule::polymer::dna;
use omics_variation::CopyNumberVariant;
use omics_variation::SmallVariant;
use omics_variation::StructuralVariant;
use omics_variation::copy_number::Count;
use omics_variation::copy_number::Ploidy;
use omics_variation::small;
use omics_variation::small::Alteration;
use omics_variation::structural::adjacency::Adjacency;
use omics_variation::structural::breakend::Breakend;
use omics_variation::structural::orientation::Orientation;

/// Number of deterministic cases generated per property test.
const CASES: usize = 600;

/// Contig names without field separators (`:`) for small and structural
/// variants.
const SIMPLE_CONTIGS: &[&str] = &["chr1", "chr2", "chrX", "seq0", "NC_000001.11", "contig-a"];

/// Contig names valid for copy-number variants.
const CNV_CONTIGS: &[&str] = &[
    "chr1",
    "chrX",
    "seq0",
    "NC_000001.11",
    "GL000195.1",
    "HLA-A",
    "chr1_random",
    "contig-a",
];

/// DNA bases used when building random alleles and insertions.
const BASES: &[u8] = b"ACGT";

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

    /// Returns a pseudo-random `u32`.
    fn next_u32(&mut self) -> u32 {
        let [a, b, c, d, ..] = self.next_u64().to_le_bytes();
        u32::from_le_bytes([a, b, c, d])
    }

    /// Returns a pseudo-random `u32` in `0..upper`.
    fn range_u32(&mut self, upper: u32) -> u32 {
        u32::try_from(self.range(u64::from(upper))).unwrap()
    }

    /// Returns a pseudo-random [`Number`].
    fn next_number(&mut self) -> Number {
        let raw = self.next_u64();
        Number::try_from(raw).unwrap_or_else(|_| {
            let [a, b, c, d, ..] = raw.to_le_bytes();
            Number::from(u32::from_le_bytes([a, b, c, d]))
        })
    }

    /// Returns a pseudo-random [`Number`] in `0..upper`.
    fn range_number(&mut self, upper: u64) -> Number {
        Number::try_from(self.range(upper)).unwrap()
    }

    /// Selects an element from non-empty `items`.
    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.range_usize(items.len())]
    }

    /// Returns a pseudo-random boolean.
    fn next_bool(&mut self) -> bool {
        (self.next_u64() & 1) == 1
    }

    /// Selects a simple contig name without `:`.
    fn simple_contig(&mut self) -> &'static str {
        self.pick(SIMPLE_CONTIGS)
    }

    /// Selects a contig name valid for copy-number variants.
    fn cnv_contig(&mut self) -> &'static str {
        self.pick(CNV_CONTIGS)
    }

    /// Selects either [`Strand::Positive`] or [`Strand::Negative`].
    fn strand(&mut self) -> Strand {
        if self.next_bool() {
            Strand::Positive
        } else {
            Strand::Negative
        }
    }

    /// Selects a breakend orientation.
    fn orientation(&mut self) -> Orientation {
        if self.next_bool() {
            Orientation::LowerFlank
        } else {
            Orientation::HigherFlank
        }
    }

    /// Generates a random DNA string of length `len`.
    fn dna_string(&mut self, len: usize) -> String {
        let mut s = String::with_capacity(len);
        for _ in 0..len {
            let b = self.pick(BASES);
            s.push(b as char);
        }
        s
    }

    /// Parses a DNA sequence string, returning `Sequence::empty()` when empty.
    fn dna_sequence(&mut self, len: usize) -> dna::Sequence {
        if len == 0 {
            dna::Sequence::empty()
        } else {
            self.dna_string(len).parse().unwrap()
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

    /// Generates a base position with room for an allele of length `max_len`
    /// without overflowing the variant span on either strand.
    fn base_position_for_allele(&mut self, strand: Strand, max_len: usize) -> Number {
        let offset = Number::try_from(max_len.saturating_sub(1)).unwrap();
        match self.range(6) {
            0 => {
                if strand == Strand::Positive {
                    1
                } else {
                    1 + offset
                }
            }
            1 => {
                if strand == Strand::Positive {
                    Number::MAX - offset
                } else {
                    Number::MAX
                }
            }
            _ => {
                let raw = self.position_number(1);
                if strand == Strand::Positive {
                    raw.min(Number::MAX - offset)
                } else {
                    raw.max(1 + offset)
                }
            }
        }
    }

    /// Generates a random `SmallVariant<dna::Nucleotide>` covering all five
    /// kinds, optionally padded with shared prefix and/or suffix bases.
    fn small_variant(
        &mut self,
        kind_index: u64,
        pad_flanks: bool,
    ) -> SmallVariant<dna::Nucleotide> {
        let contig = self.simple_contig();
        let strand = self.strand();

        let (mut r, mut a) = match kind_index {
            // SNV
            0 => {
                let r = self.dna_string(1);
                let mut a = self.dna_string(1);
                while a == r {
                    a = self.dna_string(1);
                }
                (r, a)
            }
            // MNV
            1 => {
                let len = 2 + self.range_usize(5);
                let r = self.dna_string(len);
                let mut a = self.dna_string(len);
                while a == r {
                    a = self.dna_string(len);
                }
                (r, a)
            }
            // Insertion
            2 => {
                let len = 1 + self.range_usize(6);
                (String::new(), self.dna_string(len))
            }
            // Deletion
            3 => {
                let len = 1 + self.range_usize(6);
                (self.dna_string(len), String::new())
            }
            // Delins
            _ => {
                let r_len = 1 + self.range_usize(5);
                let mut a_len = 1 + self.range_usize(5);
                if a_len == r_len {
                    a_len += 1;
                }
                (self.dna_string(r_len), self.dna_string(a_len))
            }
        };

        if pad_flanks && kind_index != 2 {
            let prefix_len = self.range_usize(4);
            let suffix_len = self.range_usize(4);
            let prefix = self.dna_string(prefix_len);
            let suffix = self.dna_string(suffix_len);
            r = format!("{prefix}{r}{suffix}");
            a = format!("{prefix}{a}{suffix}");
        }

        let ref_seq: dna::Sequence = if r.is_empty() {
            dna::Sequence::empty()
        } else {
            r.parse().unwrap()
        };
        let alt_seq: dna::Sequence = if a.is_empty() {
            dna::Sequence::empty()
        } else {
            a.parse().unwrap()
        };
        let alteration = Alteration::try_new(ref_seq, alt_seq).unwrap();

        match alteration.kind() {
            small::Kind::Insertion => {
                let pos = self.position_number(0);
                let coord = Coordinate::<Interbase>::try_new(contig, strand, pos).unwrap();
                SmallVariant::Insertion(
                    small::insertion::Variant::try_from((coord, alteration)).unwrap(),
                )
            }
            kind => {
                let max_len = r.len().max(a.len());
                let pos = self.base_position_for_allele(strand, max_len);
                let coord = Coordinate::<Base>::try_new(contig, strand, pos).unwrap();
                match kind {
                    small::Kind::Snv => SmallVariant::Snv(
                        small::snv::Variant::try_from((coord, alteration)).unwrap(),
                    ),
                    small::Kind::Mnv => SmallVariant::Mnv(
                        small::mnv::Variant::try_from((coord, alteration)).unwrap(),
                    ),
                    small::Kind::Deletion => SmallVariant::Deletion(
                        small::deletion::Variant::try_from((coord, alteration)).unwrap(),
                    ),
                    small::Kind::Delins => SmallVariant::Delins(
                        small::delins::Variant::try_from((coord, alteration)).unwrap(),
                    ),
                    small::Kind::Insertion => unreachable!(),
                }
            }
        }
    }

    /// Generates a valid `Adjacency<dna::Nucleotide>` (paired or single-ended,
    /// with or without a non-templated insertion).
    fn adjacency(&mut self) -> Adjacency<dna::Nucleotide> {
        let insertion_len = if self.next_bool() {
            0
        } else {
            1 + self.range_usize(8)
        };
        let insertion = self.dna_sequence(insertion_len);

        if self.range(4) == 0 {
            let bnd = Breakend::try_new(
                self.simple_contig(),
                self.orientation(),
                self.position_number(0),
            )
            .unwrap();
            return Adjacency::new_single(bnd, insertion);
        }

        loop {
            let c1 = self.simple_contig();
            let o1 = self.orientation();
            let p1 = self.position_number(0);
            let c2 = if self.next_bool() {
                c1
            } else {
                self.simple_contig()
            };
            let o2 = self.orientation();
            let p2 = self.position_number(0);

            let x = Breakend::try_new(c1, o1, p1).unwrap();
            let y = Breakend::try_new(c2, o2, p2).unwrap();
            if let Ok(adj) = Adjacency::try_new_paired(x, y, insertion.clone()) {
                return adj;
            }
        }
    }
}

#[test]
fn small_variants_round_trip_all_kinds() {
    const SEED: u64 = 0x5A11_0000_0000_0001;
    let mut rng = SplitMix64::new(SEED);
    let mut seen_kinds = [false; 5];

    for case in 0..CASES {
        let kind_index = (case as u64) % 5;
        let pad_flanks = rng.next_bool();
        let variant = rng.small_variant(kind_index, pad_flanks);

        match variant.kind() {
            small::Kind::Snv => seen_kinds[0] = true,
            small::Kind::Mnv => seen_kinds[1] = true,
            small::Kind::Insertion => seen_kinds[2] = true,
            small::Kind::Deletion => seen_kinds[3] = true,
            small::Kind::Delins => seen_kinds[4] = true,
        }

        let rendered = variant.to_string();
        let reparsed = rendered
            .parse::<SmallVariant<dna::Nucleotide>>()
            .unwrap_or_else(|err| {
                panic!(
                    "SmallVariant parse failed (seed={SEED:#X}, case={case}, variant={variant:?}, \
                     rendered={rendered:?}): {err:?}"
                )
            });

        assert_eq!(
            reparsed, variant,
            "SmallVariant round-trip mismatch (seed={SEED:#X}, case={case}, rendered={rendered:?})"
        );
    }

    assert!(
        seen_kinds.into_iter().all(|seen| seen),
        "all 5 SmallVariant kinds must be covered: {seen_kinds:?}"
    );
}

#[test]
fn small_variant_normalize_is_idempotent_and_round_trips() {
    const SEED: u64 = 0x5A11_0000_0000_0002;
    let mut rng = SplitMix64::new(SEED);
    let mut normalized_count = 0usize;

    for case in 0..CASES {
        let kind_index = (case as u64) % 5;
        let variant = rng.small_variant(kind_index, true);

        let n1 = match variant.normalize() {
            Ok(normalized) => normalized,
            Err(small::Error::NormalizeOverflow) => continue,
            Err(err) => {
                panic!(
                    "unexpected normalize error (seed={SEED:#X}, case={case}, variant={variant}): \
                     {err:?}"
                );
            }
        };

        let n2 = n1.normalize().unwrap_or_else(|err| {
            panic!(
                "second normalize failed (seed={SEED:#X}, case={case}, variant={variant}, \
                 n1={n1}): {err:?}"
            )
        });

        assert_eq!(
            n1, n2,
            "normalize is not idempotent (seed={SEED:#X}, case={case}, variant={variant}, \
             n1={n1}, n2={n2})"
        );

        let rendered = n1.to_string();
        let reparsed = rendered
            .parse::<SmallVariant<dna::Nucleotide>>()
            .unwrap_or_else(|err| {
                panic!(
                    "normalized SmallVariant parse failed (seed={SEED:#X}, case={case}, n1={n1}, \
                     rendered={rendered:?}): {err:?}"
                )
            });

        assert_eq!(
            reparsed, n1,
            "normalized SmallVariant round-trip mismatch (seed={SEED:#X}, case={case}, \
             rendered={rendered:?})"
        );

        normalized_count += 1;
    }

    assert!(
        normalized_count >= 500,
        "expected at least 500 normalized cases, got {normalized_count}"
    );
}

#[test]
fn structural_variants_round_trip() {
    const SEED: u64 = 0x5700_0000_0000_0003;
    let mut rng = SplitMix64::new(SEED);
    let mut saw_paired = false;
    let mut saw_single = false;
    let mut saw_empty_ins = false;
    let mut saw_non_empty_ins = false;

    for case in 0..CASES {
        let count = 1 + rng.range_usize(3);
        let mut adjacencies = Vec::with_capacity(count);
        for _ in 0..count {
            let adj = rng.adjacency();
            match &adj {
                Adjacency::Paired(p) => {
                    saw_paired = true;
                    if p.insertion().is_empty() {
                        saw_empty_ins = true;
                    } else {
                        saw_non_empty_ins = true;
                    }
                }
                Adjacency::Single(s) => {
                    saw_single = true;
                    if s.insertion().is_empty() {
                        saw_empty_ins = true;
                    } else {
                        saw_non_empty_ins = true;
                    }
                }
            }
            adjacencies.push(adj);
        }

        let variant = StructuralVariant::try_new(adjacencies).unwrap_or_else(|err| {
            panic!("StructuralVariant::try_new failed (seed={SEED:#X}, case={case}): {err:?}")
        });
        let rendered = variant.to_string();
        let reparsed = rendered
            .parse::<StructuralVariant<dna::Nucleotide>>()
            .unwrap_or_else(|err| {
                panic!(
                    "StructuralVariant parse failed (seed={SEED:#X}, case={case}, \
                     rendered={rendered:?}): {err:?}"
                )
            });

        assert_eq!(
            reparsed, variant,
            "StructuralVariant round-trip mismatch (seed={SEED:#X}, case={case}, \
             rendered={rendered:?})"
        );
    }

    assert!(saw_paired && saw_single && saw_empty_ins && saw_non_empty_ins);
}

#[test]
fn copy_number_variants_round_trip() {
    const SEED: u64 = 0xC091_0000_0000_0004;
    let mut rng = SplitMix64::new(SEED);

    for case in 0..CASES {
        let contig = rng.cnv_contig();
        let a = rng.position_number(0);
        let b = rng.position_number(0);
        let (start, end) = if a == b {
            if a == Number::MAX {
                (a - 1, a)
            } else {
                (a, a + 1)
            }
        } else if a < b {
            (a, b)
        } else {
            (b, a)
        };
        let span = Span::<Interbase>::try_new(start, end).unwrap();

        let count_raw = match rng.range(5) {
            0 => 0,
            1 => u32::MAX,
            2 => rng.range_u32(100),
            _ => rng.next_u32(),
        };
        let ploidy_raw = match rng.range(4) {
            0 => 1 + rng.range_u32(100),
            1 => u32::MAX - rng.range_u32(16),
            _ => rng.next_u32().max(1),
        };
        let ploidy = Ploidy::try_new(ploidy_raw).unwrap();

        let variant =
            CopyNumberVariant::try_new(contig, span, count_raw, ploidy).unwrap_or_else(|err| {
                panic!(
                    "CopyNumberVariant::try_new failed (seed={SEED:#X}, case={case}, \
                     contig={contig:?}, span={span}, count={count_raw}, ploidy={ploidy_raw}): \
                     {err:?}"
                )
            });
        let rendered = variant.to_string();
        let reparsed = rendered.parse::<CopyNumberVariant>().unwrap_or_else(|err| {
            panic!(
                "CopyNumberVariant parse failed (seed={SEED:#X}, case={case}, \
                 rendered={rendered:?}): {err:?}"
            )
        });

        assert_eq!(
            reparsed, variant,
            "CopyNumberVariant round-trip mismatch (seed={SEED:#X}, case={case}, \
             rendered={rendered:?})"
        );
    }
}

#[test]
fn copy_number_count_log_conversions_round_trip() {
    const SEED: u64 = 0x1060_0000_0000_0005;
    let edge_counts: [u32; 7] = [0, 1, 2, 100, 1_000_000, u32::MAX - 1, u32::MAX];
    let high_ploidies: [u32; 6] = [101, 256, 1_000, 65_535, 1_000_000, u32::MAX];

    let mut case = 0usize;
    for ploidy_raw in (1..=100).chain(high_ploidies) {
        let ploidy = Ploidy::try_new(ploidy_raw).unwrap();
        for &count_raw in &edge_counts {
            let count = Count::new(count_raw);
            let log2 = count.log2(ploidy);
            let log10 = count.log10(ploidy);

            assert_eq!(
                Count::try_from_log2(log2, ploidy),
                Ok(count),
                "edge log2 round-trip failed (seed={SEED:#X}, case={case}, count={count_raw}, \
                 ploidy={ploidy_raw}, log2={log2:?})"
            );
            assert_eq!(
                Count::try_from_log10(log10, ploidy),
                Ok(count),
                "edge log10 round-trip failed (seed={SEED:#X}, case={case}, count={count_raw}, \
                 ploidy={ploidy_raw}, log10={log10:?})"
            );
            case += 1;
        }
    }

    let mut rng = SplitMix64::new(SEED);
    for rand_case in 0..CASES {
        let count_raw = match rng.range(6) {
            0 => rng.pick(&edge_counts),
            1 => rng.range_u32(1_000),
            2 => rng.range_u32(1_000_000),
            _ => rng.next_u32(),
        };
        let ploidy_raw = match rng.range(3) {
            0 => 1 + rng.range_u32(100),
            1 => 101 + rng.range_u32(100_000),
            _ => rng.next_u32().max(1),
        };
        let count = Count::new(count_raw);
        let ploidy = Ploidy::try_new(ploidy_raw).unwrap();

        let log2 = count.log2(ploidy);
        let log10 = count.log10(ploidy);

        assert_eq!(
            Count::try_from_log2(log2, ploidy),
            Ok(count),
            "random log2 round-trip failed (seed={SEED:#X}, case={rand_case}, count={count_raw}, \
             ploidy={ploidy_raw}, log2={log2:?})"
        );
        assert_eq!(
            Count::try_from_log10(log10, ploidy),
            Ok(count),
            "random log10 round-trip failed (seed={SEED:#X}, case={rand_case}, count={count_raw}, \
             ploidy={ploidy_raw}, log10={log10:?})"
        );
    }
}
