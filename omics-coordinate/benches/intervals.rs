//! Benchmarks for intervals.
#![allow(missing_docs)]

use criterion::criterion_group;
use criterion::criterion_main;

////////////////////////////////////////////////////////////////////////////////////////
// Interbase intervals
////////////////////////////////////////////////////////////////////////////////////////

pub mod interbase {

    use std::hint::black_box;

    use criterion::BatchSize;
    use criterion::Criterion;
    use omics_coordinate::Coordinate;
    use omics_coordinate::Interval;
    use omics_coordinate::Span;
    use omics_coordinate::Strand;
    use omics_coordinate::system::Base;
    use omics_coordinate::system::Interbase;

    /// Benchmarks interval construction from raw coordinate parts.
    fn from_raw_coordinates() {
        // SAFETY: the benchmark inputs form a valid interbase coordinate.
        let start =
            Coordinate::<Interbase>::try_new(black_box("seq0"), black_box("+"), black_box(10))
                .unwrap();
        // SAFETY: the benchmark inputs form a valid interbase coordinate.
        let end =
            Coordinate::<Interbase>::try_new(black_box("seq0"), black_box("+"), black_box(20))
                .unwrap();
        // SAFETY: the endpoints share metadata and form a positively sized
        // interval.
        black_box(Interval::try_from((start, end)).unwrap());
    }

    pub fn benches(c: &mut Criterion) {
        c.bench_function("intervals::interbase::from_raw_coordinates", |b| {
            b.iter(from_raw_coordinates)
        });

        // SAFETY: the benchmark inputs form a valid interbase coordinate.
        let start = Coordinate::<Interbase>::try_new("seq0", "+", 10).unwrap();
        // SAFETY: the benchmark inputs form a valid interbase coordinate.
        let end = Coordinate::<Interbase>::try_new("seq0", "+", 20).unwrap();

        c.bench_function("intervals::interbase::try_new_prepared", |b| {
            b.iter_batched(
                || (start.clone(), end.clone()),
                |(start, end)| {
                    // SAFETY: the prepared endpoints form a valid interval.
                    black_box(Interval::try_from((start, end)).unwrap())
                },
                BatchSize::SmallInput,
            )
        });

        // SAFETY: the benchmark endpoints form a valid interbase span.
        let span = Span::<Interbase>::try_new(10, 20).unwrap();

        c.bench_function("intervals::interbase::try_new_with_pair", |b| {
            b.iter(|| {
                // SAFETY: the positive strand accepts ascending spans.
                black_box(
                    Interval::<Interbase>::try_new(
                        black_box("seq0"),
                        black_box("+"),
                        black_box((10, 20)),
                    )
                    .unwrap(),
                )
            })
        });

        c.bench_function("intervals::interbase::try_from_parts_prepared", |b| {
            b.iter_batched(
                || start.contig().clone(),
                |contig| {
                    // SAFETY: the positive strand accepts ascending spans.
                    black_box(
                        Interval::try_from_parts(
                            contig,
                            black_box(Strand::Positive),
                            black_box(span),
                        )
                        .unwrap(),
                    )
                },
                BatchSize::SmallInput,
            )
        });

        // SAFETY: the positive strand accepts ascending spans.
        let interval = Interval::<Interbase>::try_new("seq0", "+", (10, 20)).unwrap();
        // SAFETY: the positive strand accepts ascending spans.
        let operand = Interval::<Interbase>::try_new("seq0", "+", (15, 25)).unwrap();
        // SAFETY: the benchmark inputs form a valid in-base coordinate.
        let entity = Coordinate::<Base>::try_new("seq0", "+", 15).unwrap();
        // SAFETY: the benchmark inputs form a valid interbase coordinate.
        let coordinate = Coordinate::<Interbase>::try_new("seq0", "+", 15).unwrap();

        c.bench_function("intervals::interbase::contains_coordinate", |b| {
            b.iter(|| black_box(black_box(&interval).contains_coordinate(black_box(&coordinate))))
        });
        c.bench_function("intervals::interbase::contains_entity", |b| {
            b.iter(|| black_box(black_box(&interval).contains_entity(black_box(&entity))))
        });
        c.bench_function("intervals::interbase::count_entities", |b| {
            b.iter(|| black_box(black_box(&interval).count_entities()))
        });
        c.bench_function("intervals::interbase::coordinate_offset", |b| {
            b.iter(|| black_box(black_box(&interval).coordinate_offset(black_box(&coordinate))))
        });
        c.bench_function("intervals::interbase::coordinate_at_offset", |b| {
            b.iter(|| black_box(black_box(&interval).coordinate_at_offset(black_box(5))))
        });
        c.bench_function("intervals::interbase::clamp", |b| {
            b.iter_batched(
                || (interval.clone(), operand.clone()),
                |(interval, operand)| {
                    // SAFETY: the prepared intervals share context and overlap.
                    black_box(interval.clamp(operand).unwrap())
                },
                BatchSize::SmallInput,
            )
        });
    }
}

////////////////////////////////////////////////////////////////////////////////////////
// Registration
////////////////////////////////////////////////////////////////////////////////////////

criterion_group!(benches, interbase::benches);
criterion_main!(benches);
