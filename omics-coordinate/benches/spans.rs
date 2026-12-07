//! Benchmarks for spans.
#![allow(missing_docs)]

use criterion::criterion_group;
use criterion::criterion_main;

////////////////////////////////////////////////////////////////////////////////////////
// Interbase spans
////////////////////////////////////////////////////////////////////////////////////////

pub mod interbase {
    use std::hint::black_box;

    use criterion::Criterion;
    use omics_coordinate::Position;
    use omics_coordinate::Span;
    use omics_coordinate::position::Number;
    use omics_coordinate::system::Interbase;

    /// Returns an interbase span from its endpoints for benchmarking.
    fn span(start: Number, end: Number) -> Span<Interbase> {
        // SAFETY: every number is a valid interbase position.
        Span::<Interbase>::try_new(start, end).unwrap()
    }

    /// Benchmarks span construction from raw position numbers.
    fn try_new() {
        // SAFETY: every number is a valid interbase position.
        black_box(Span::<Interbase>::try_new(black_box(10), black_box(20)).unwrap());
    }

    /// Benchmarks span parsing.
    fn parse() {
        // SAFETY: the benchmark input is a valid interbase span string.
        black_box(black_box("20-10").parse::<Span<Interbase>>().unwrap());
    }

    pub fn benches(c: &mut Criterion) {
        let ascending = span(10, 20);
        let descending = span(20, 10);
        let descending_operand = span(18, 8);
        let empty = span(10, 10);
        let position = Position::<Interbase>::new(15);

        c.bench_function("spans::interbase::try_new", |b| b.iter(try_new));
        c.bench_function("spans::interbase::parse", |b| b.iter(parse));
        c.bench_function("spans::interbase::display", |b| {
            b.iter(|| black_box(black_box(&descending).to_string()))
        });
        c.bench_function("spans::interbase::direction", |b| {
            b.iter(|| black_box(black_box(&descending).direction()))
        });
        c.bench_function("spans::interbase::is_empty", |b| {
            b.iter(|| black_box(black_box(&empty).is_empty()))
        });
        c.bench_function("spans::interbase::contains_position", |b| {
            b.iter(|| black_box(black_box(&ascending).contains_position(black_box(&position))))
        });
        c.bench_function("spans::interbase::position_offset", |b| {
            b.iter(|| black_box(black_box(&descending).position_offset(black_box(&position))))
        });
        c.bench_function("spans::interbase::position_at_offset", |b| {
            b.iter(|| black_box(black_box(&descending).position_at_offset(black_box(5))))
        });
        c.bench_function("spans::interbase::reversed", |b| {
            b.iter(|| black_box(black_box(descending).reversed()))
        });
        c.bench_function("spans::interbase::clamp", |b| {
            b.iter(|| {
                // SAFETY: the spans overlap and move in the same direction.
                black_box(
                    black_box(descending)
                        .clamp(black_box(descending_operand))
                        .unwrap(),
                )
            })
        });
    }
}

////////////////////////////////////////////////////////////////////////////////////////
// Registration
////////////////////////////////////////////////////////////////////////////////////////

criterion_group!(benches, interbase::benches);
criterion_main!(benches);
