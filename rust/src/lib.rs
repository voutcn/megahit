pub mod io;
pub mod iterate;
pub mod kmer;
pub mod kmer_counter;
pub mod read_lib;
pub mod read_to_sdbg;
pub mod sdbg;
pub mod seq_to_sdbg;
pub mod sequence;

pub use kmer::Kmer;
pub use sequence::PackedSequence;

pub const MAX_K: usize = 255;
pub const PACKAGE_VERSION: &str = "r20261126";
