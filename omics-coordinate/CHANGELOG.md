# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 0.6.0 - 12-18-2026

### Added

* Added `Span<S>` and `span::Direction` for context-free directed geometry
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added system-specific span emptiness and entity-count semantics, including
  empty interbase spans for boundary events
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added `TryFrom<(Number, Number)>` for `Span<S>` so a `(start, end)` pair
  converts into a span
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added coordinate-pair `TryFrom` support for `Interval<S>` so localized
  endpoints still compose through `TryInto`
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added `Interval::span` and `Interval::into_span`
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added the `interval::Error::Contig` and `interval::Error::Span` variants
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Added `Span::into_equivalent_interbase` for in-base spans and
  `Span::into_equivalent_base` for interbase spans, matching the `Interval`
  conversions and treating a descending span like the negative strand
  ([#24](https://github.com/stjude-rust-labs/omics/pull/24)).
* `Interval::try_new` now accepts an existing `Contig`, `Strand`, or `Span<S>`
  as well as values that convert into them, such as `"seq0"`, `"+"`, and
  `(start, end)` pairs. `interval::Error` gains a `From<Infallible>`
  implementation to support this
  ([#25](https://github.com/stjude-rust-labs/omics/pull/25)).
* `Coordinate::try_new` now accepts an existing `Contig` or `Strand` as well
  as values that convert into them, such as `"seq0"` and `"+"`.
  `coordinate::Error` and `contig::Error` gain `From<Infallible>`
  implementations to support this
  ([#26](https://github.com/stjude-rust-labs/omics/pull/26)).
* Added `Position::<S>::try_new` for every coordinate system, so generic
  code bounded only by `S: System` can build a checked position from a
  `Number`. It replaces the in-base-only `Position::<Base>::try_new` and
  remains a `const fn`.
* Derived `Hash` for `Strand`, `Coordinate`, `CoordinateRef`, and `Interval`.

### Changed

* `Interval` now stores its geometry as a `Span<S>`
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* `Interval::try_new` now takes a contig, a strand, and a `(start, end)` pair,
  as in `Interval::<Interbase>::try_new("seq0", "-", (20, 10))`. This breaks
  callers that passed two coordinates. Use `Interval::try_from((start, end))`
  for coordinates
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Removed `NonsensicalError::NegativelySized`, added
  `Error::DirectionMismatch`, and now report invalid strand and span direction
  combinations with the typed direction error. The error names the span's
  endpoints. Code that matched `Error::Nonsensical(_)` to catch reversed
  endpoints must now match `Error::DirectionMismatch` instead
  ([#21](https://github.com/stjude-rust-labs/omics/pull/21)).
* Sealed the `System` trait and removed the `position::r#trait`,
  `coordinate::r#trait`, `span::r#trait`, and `interval::r#trait` modules.
  Generic code over `Position<S>`, `Coordinate<S>`, `Span<S>`, and
  `Interval<S>` now needs only an `S: System` bound. Remove any bounds that
  named the deleted traits. `System` now also requires `Copy`, `Eq`, `Ord`,
  and `Hash`, and other crates can no longer implement it. The sealed
  supertrait's hidden items use `__omics` prefixes, so they do not collide
  with a downstream trait's items, such as `name()`, under an
  `S: System + Trait` bound.
* `Position<S>` now stores its coordinate system as a `PhantomData<S>`
  marker, and `Coordinate<S>` no longer stores a separate system field. The
  `Debug` output of `Coordinate` no longer includes a `system` field.
* `Contig::try_new` now rejects names containing the reserved serialization
  delimiters `omics_core::FIELD_SEPARATOR` (`':'`, which also forbids `"::"`)
  or `';'`, returning `contig::Error::InvalidCharacter { value, character }`.
  This supersedes the `0.5.0` behavior of preserving colons in contig names
  when parsing coordinates and intervals so validated contigs round-trip
  cleanly across `Coordinate`, `Interval`, `SmallVariant`, `Breakend`,
  `StructuralVariant`, and `CopyNumberVariant`.

### Crate Updates

- `omics-core`: bumped to v0.2.0
  ([release](https://github.com/stjude-rust-labs/omics/releases/tag/omics-core-v0.2.0))

## 0.5.0 - 11-15-2026

### Added

* Added a `TryFrom<&str>` conversion for `Coordinate`, mirroring the existing
  `FromStr` so coordinates compose with `TryInto`-based constructors
  ([#15](https://github.com/stjude-rust-labs/omics/pull/15)).
* Derived `Hash` for `Position`, `Base`, and `Interbase`
  ([#16](https://github.com/stjude-rust-labs/omics/pull/16)).
* Added `CoordinateRef` for allocation-free access to interval endpoints.

### Changed

* Raised the minimum supported Rust version to `1.87`
  ([#22](https://github.com/stjude-rust-labs/omics/pull/22)).
* Moved to the Rust 2024 edition and updated dependencies
  ([#23](https://github.com/stjude-rust-labs/omics/pull/23)).
* Compacted `Interval` storage so each interval stores its contig and strand
  once.
* Changed `Interval<Interbase>::into_equivalent_base()` to return `Option`.
  Zero-width interbase intervals return `None`.

### Fixed

* Return `ClampError::Disjoint` instead of panicking when clamping disjoint
  intervals.
* Preserve colons in contig names when parsing coordinates and intervals.

## 0.4.0 - 03-19-2026

### Changed

- Replaced `String` with `Arc<str>` inside `Contig`, making `clone`
  operations `O(1)` (atomic refcount increment instead of heap copy)
  ([#8](https://github.com/stjude-rust-labs/omics/pull/8)).
- `Deref` target changed from `String` to `str`
  ([#8](https://github.com/stjude-rust-labs/omics/pull/8)).
- Removed `into_inner()` from `Contig`—use `.to_string()` or `&str`
  via `Deref` instead
  ([#8](https://github.com/stjude-rust-labs/omics/pull/8)).

### Added

- Added explicit `as_str()` method on `Contig`
  ([#8](https://github.com/stjude-rust-labs/omics/pull/8)).

## 0.3.0 - 03-19-2026

### Added

- Added in-place `move_forward(&mut self)` and `move_backward(&mut self)`
  methods to `Coordinate` that modify the position without cloning
  ([#7](https://github.com/stjude-rust-labs/omics/pull/7)).

### Revise

- Renamed consuming `move_forward(self)` and `move_backward(self)` to
  `into_move_forward` and `into_move_backward` respectively
  ([#7](https://github.com/stjude-rust-labs/omics/pull/7)).
- Fixed unnecessary `self.contig.clone()` in consuming move methods, which
  already own `self`
  ([#7](https://github.com/stjude-rust-labs/omics/pull/7)).

## 0.2.0 - 01-03-2025

### Added

- An initial set of benchmarks for some of the foundation data elements
  ([#3](https://github.com/stjude-rust-labs/omics/pull/3)).

### Revise

- This crate was completely reworked. See the pull request for more details
  ([#3](https://github.com/stjude-rust-labs/omics/pull/3)).
- Implemented `From<String>` for `Contig`
  ([#4](https://github.com/stjude-rust-labs/omics/pull/4)).
- Added the `into_start()`, `into_end()`, and `coordinate_at_offset()` methods
  for `Interval` ([#4](https://github.com/stjude-rust-labs/omics/pull/4)).
- Added the `into_equivalent_base()` and `into_equivalent_interbase()` methods
  for interbase and base intervals respectively
  ([#4](https://github.com/stjude-rust-labs/omics/pull/4)).

## 0.1.0 - 10-09-2024

### Added

- Added the initial version of `omics-coordinate` crate.
