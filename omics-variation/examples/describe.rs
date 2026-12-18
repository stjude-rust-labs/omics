//! Attempts to describe a 1-based variant.
//!
//! # Examples
//!
//! * A single-nucleotide variation: `cargo run --example variation_describe
//!   chr1:+:1(b):A:T`

use std::env;

use omics_molecule::polymer::dna;
use omics_variation::SmallVariant;

fn main() -> anyhow::Result<()> {
    let variant = env::args().nth(1).expect("missing variant");

    let variant = variant.parse::<SmallVariant<dna::Nucleotide>>()?;
    println!("{variant:#?}");

    Ok(())
}
