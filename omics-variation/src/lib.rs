//! Small, structural, and copy-number variants.
//!
//! `omics-variation` organizes genomic variation into three tiers. Each tier
//! is a module with its own `Variant` type and `Error` type.
//!
//! | Tier | Module | Variant | Root re-export |
//! | --- | --- | --- | --- |
//! | Small | [`small`] | [`small::Variant`] | [`SmallVariant`] |
//! | Structural | [`structural`] | [`structural::Variant`] | [`StructuralVariant`] |
//! | Copy number | [`copy_number`] | [`copy_number::Variant`] | [`CopyNumberVariant`] |
//!
//! The [`small`] module represents genomic changes that can be written as a
//! reference allele and an alternate allele at one locus. This covers single
//! nucleotide variants (`SNV`s), multi-nucleotide variants (`MNV`s),
//! insertions, deletions, and deletion-insertions (`delins`). A
//! [`SmallVariant`] is generic over the nucleotide type, so the same
//! representation works for DNA and RNA alleles from `omics-molecule`.
//!
//! The [`structural`] module models breakends, novel adjacencies, and
//! structural-variant events such as large deletions, large insertions,
//! inversions, tandem duplications, and translocations. A
//! [`StructuralVariant`] derives its [`structural::Kind`] from breakend
//! geometry rather than storing it.
//!
//! The [`copy_number`] module models strandless copy-number observations over
//! ascending interbase [`Span`](omics_coordinate::Span)s with typed absolute
//! counts and required reference ploidy as part of variant identity. Unlike
//! [`structural`], a copy-number variant records an observed count over an
//! interval, carries the reference ploidy that interprets that count, and does
//! not encode a breakpoint adjacency.
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_variation::SmallVariant;
//! use omics_variation::small::Kind;
//!
//! let variant = "seq0:+:100(b):A:C".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(variant.kind(), Kind::Snv);
//! assert_eq!(variant.to_string(), "seq0:+:100(b):A:C");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_variation::StructuralVariant;
//! use omics_variation::structural::Kind;
//! use omics_variation::structural::adjacency::Adjacency;
//! use omics_variation::structural::breakend::Breakend;
//! use omics_variation::structural::orientation::Orientation;
//!
//! let a = Breakend::try_new("seq0", Orientation::LowerFlank, 100)?;
//! let b = Breakend::try_new("seq0", Orientation::HigherFlank, 200)?;
//! let adjacency = Adjacency::<dna::Nucleotide>::try_new_paired(a, b, dna::Sequence::empty())?;
//! let variant = StructuralVariant::try_new(vec![adjacency])?;
//! assert_eq!(variant.kind(), Kind::Deletion);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ```
//! use omics_coordinate::Span;
//! use omics_coordinate::system::Interbase;
//! use omics_variation::copy_number::Change;
//! use omics_variation::copy_number::Ploidy;
//! use omics_variation::copy_number::Variant;
//!
//! let span = Span::<Interbase>::try_new(100, 200)?;
//!
//! let reference = Variant::try_new("seq0", span, 2, Ploidy::DIPLOID)?;
//! assert_eq!(reference.count().get(), reference.ploidy().get());
//! assert_eq!(reference.change(), Change::Reference);
//!
//! let variant = Variant::try_new("seq0", span, 3, Ploidy::DIPLOID)?;
//! assert_eq!(variant.change(), Change::Gain);
//!
//! let log2 = variant.log2();
//! let log10 = variant.log10();
//!
//! assert_eq!(
//!     Variant::try_from_log2("seq0", span, log2, Ploidy::DIPLOID)?,
//!     variant
//! );
//! assert_eq!(
//!     Variant::try_from_log10("seq0", span, log10, Ploidy::DIPLOID)?,
//!     variant
//! );
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ```
//! use omics_variation::copy_number::Variant;
//!
//! let variant = "seq0:100-200(i):3/2".parse::<Variant>()?;
//! assert_eq!(variant.count().get(), 3);
//! assert_eq!(variant.to_string(), "seq0:100-200(i):3/2");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! ```
//! use omics_variation::copy_number::Count;
//! use omics_variation::copy_number::Ploidy;
//!
//! let count = Count::new(3);
//! let log2 = count.log2(Ploidy::DIPLOID);
//!
//! assert_eq!(Count::try_from_log2(log2, Ploidy::DIPLOID)?, count);
//! # Ok::<(), omics_variation::copy_number::LogarithmicError>(())
//! ```
//!
//! # Variant strings
//!
//! The crate uses a compact, crate-local string format.
//!
//! ```text
//! contig:[strand:]position(system):reference:alternate
//! ```
//!
//! The `strand` field is optional when parsing and defaults to `+`.
//! Serialization always emits the explicit strand. The `position` field must
//! end in `(b)` for base coordinates or `(i)` for interbase coordinates. The
//! `reference` and `alternate` fields are nucleotide sequences; `.` denotes an
//! empty allele. This format is intentionally not [VCF], `SPDI`, or [HGVS].
//! Those formats carry additional metadata and normalization rules that belong
//! in dedicated adapters.
//!
//! | Kind | Example | Meaning |
//! | --- | --- | --- |
//! | [`small::Kind::Snv`] | `seq0:+:100(b):A:C` | substitute `A` with `C` at base `100` |
//! | [`small::Kind::Mnv`] | `seq0:+:100(b):AT:GC` | substitute `AT` with `GC` starting at base `100` |
//! | [`small::Kind::Insertion`] | `seq0:+:100(i):.:AT` | insert `AT` at interbase boundary `100` |
//! | [`small::Kind::Deletion`] | `seq0:+:100(b):AT:.` | delete `AT` starting at base `100` |
//! | [`small::Kind::Delins`] | `seq0:+:100(b):AT:G` | replace `AT` with `G` starting at base `100` |
//!
//! Parsing classifies a variant from its allele lengths. Identical
//! `reference` and `alternate` alleles are rejected because they do not
//! describe variation, and `.:.` is rejected because it changes nothing.
//! `SNV`, `MNV`, deletion, and `delins` records require `(b)` because their
//! position identifies an existing base. Insertion records require `(i)`
//! because their position identifies the boundary between bases. The opposite
//! qualifier is rejected for each kind.
//! Use [`SmallVariant::reference_interval`] when comparing a variant to a
//! reference genome or asking which reference bases are consumed. Use
//! [`SmallVariant::alternate_interval`] when asking about the local span of the
//! sequence introduced by the alternate allele. `SNV` and `MNV` variants use a
//! single interval because their reference and alternate alleles occupy the
//! same bases. The alternate interval is not a full query-genome coordinate;
//! downstream variants can shift global query coordinates.
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_variation::SmallVariant;
//! use omics_variation::small::Kind;
//!
//! let insertion = "seq0:+:100(i):.:AT".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(insertion.kind(), Kind::Insertion);
//!
//! let deletion = "seq0:100(b):AT:.".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(deletion.kind(), Kind::Deletion);
//! assert_eq!(deletion.to_string(), "seq0:+:100(b):AT:.");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Coordinates and spans
//!
//! `SNV`, `MNV`, deletion, and `delins` variants occupy bases, so their typed
//! variants use `Coordinate<Base>` and expose `Interval<Base>` spans.
//! Insertions occur between bases, so [`small::insertion::Variant`] uses
//! `Coordinate<Interbase>` and exposes a zero-width `Interval<Interbase>` with
//! [`small::insertion::Variant::interbase_interval`].
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_variation::SmallVariant;
//!
//! let variant = "seq0:+:100(i):.:AT".parse::<SmallVariant<dna::Nucleotide>>()?;
//! let SmallVariant::Insertion(insertion) = variant else {
//!     // SAFETY: an empty reference allele always classifies as an insertion.
//!     unreachable!();
//! };
//!
//! let interval = insertion.interbase_interval();
//! assert_eq!(interval.start().position().get(), 100);
//! assert_eq!(interval.end().position().get(), 100);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Normalization and equality
//!
//! Variants preserve the alleles as written. [`PartialEq`] therefore compares
//! the literal stored form, not biological equivalence. Use
//! [`SmallVariant::normalize`] when you need a parsimonious representation. The
//! normalization implemented here trims shared prefix and suffix bases and
//! moves the coordinate forward in the molecule's strand-aware direction. It
//! does not left-align through repeats because that requires a reference
//! sequence.
//!
//! ```
//! use omics_molecule::polymer::dna;
//! use omics_variation::SmallVariant;
//!
//! let variant = "seq0:+:100(b):AT:AG".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(variant.normalize()?.to_string(), "seq0:+:101(b):T:G");
//!
//! let variant = "seq0:-:100(b):AT:AG".parse::<SmallVariant<dna::Nucleotide>>()?;
//! assert_eq!(variant.normalize()?.to_string(), "seq0:-:99(b):T:G");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Typed variants
//!
//! Use the [`SmallVariant`] enum when parsing or dispatching across all
//! supported small variants. Use the modules under [`small`] when a caller
//! already knows the expected kind and wants kind-specific accessors.
//!
//! ```
//! use omics_molecule::polymer::dna::Nucleotide;
//! use omics_variation::small::deletion;
//!
//! let variant = deletion::Variant::<Nucleotide>::try_new("seq0:+:100", "AT")?;
//!
//! assert_eq!(variant.reference().to_string(), "AT");
//! assert_eq!(variant.interval().end().position().get(), 101);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [VCF]: https://samtools.github.io/hts-specs/VCFv4.5.pdf
//! [HGVS]: https://hgvs-nomenclature.org/stable/

mod allele;
pub mod copy_number;
pub mod small;
pub mod structural;

pub use allele::Error as AlleleTokenError;
pub use copy_number::Variant as CopyNumberVariant;
pub use small::Variant as SmallVariant;
pub use structural::Variant as StructuralVariant;
