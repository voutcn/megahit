pub mod kmer;
pub mod sequence;

pub use kmer::Kmer;
pub use sequence::PackedSequence;

pub const MAX_K: usize = 255;
pub const PACKAGE_VERSION: &str = "r20261126";
