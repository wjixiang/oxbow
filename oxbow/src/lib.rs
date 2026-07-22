//! # oxbow
//!
//! **`oxbow`** reads genomic data formats 🧬 as Apache Arrow 🏹.
//!
//! With the oxbow Rust library, you can serialize native formats into [Arrow IPC](https://arrow.apache.org/docs/python/ipc.html)
//! , stream larger-than-memory files as Arrow [RecordBatches](https://docs.rs/arrow/latest/arrow/record_batch/struct.RecordBatch.html)
//! with zero-copy over FFI, and more!
//!
//! ⚠️ The Rust API is under active development and is not yet stable. The API may change in future releases.
//!
//! [Source on GitHub](https://github.com/wjixiang/oxbow).
//!
//!
//! ## Features
//!
//! - 🚀 Supports commonly used file formats from the [htslib/GA4GH](https://www.htslib.org/) and the
//!   [UCSC](https://genome.ucsc.edu/FAQ/FAQformat.html) ecosystems.
//! - 🔍 Support for compression, indexing, column projection, and genomic range querying.
//! - 🔧 Support for nested fields and complex, typed schemas (e.g., SAM tags,
//!   VCF `INFO` and `FORMAT` fields, AutoSql, etc.).
//!
//!
//! ## Async scanning
//!
//! In addition to the synchronous [`arrow::record_batch::RecordBatchReader`] scanners,
//! several formats implement the [`AsyncScanner`](crate::async_scanner::AsyncScanner) trait,
//! which streams `RecordBatch`es via a `futures::Stream` driven by a tokio runtime. The async
//! `scan` reads records from a `tokio::io::AsyncBufRead` source (a raw BGZF stream for BAM/BCF)
//! and supports a batch size and row limit:
//!
//! - FASTA, FASTQ, GFF, SAM, BAM, BCF (and VCF).
//!
//! The VCF async surface goes further and fully aligns with the sync scanner: in addition to
//! the trait `scan`, [`variant::scanner::vcf::Scanner`](crate::variant::scanner::vcf::Scanner)
//! exposes `scan_async_query` (TBI/CSI region queries driven by tokio + `noodles_tabix`),
//! `scan_async_byte_ranges`, and `scan_async_virtual_ranges`.
//!
//! GTF, BED, CRAM, BigWig, and BigBed do not yet have async support (no record-level async
//! reader is exposed by their upstream crates).
//!
//!
//! ## Scanners
//!
//! The main interface to read files are the scanners. Each scanner is a parser for a specific
//! format and provides scanning methods that return an iterator implementing the
//! [`arrow::record_batch::RecordBatchReader`] trait.
//!
//! ### Sequence formats
//!
//! - [`fasta`](crate::sequence::FastaScanner): Scan FASTA files as Arrow RecordBatches.
//! - [`fastq`](crate::sequence::FastqScanner): Scan FASTQ files as Arrow RecordBatches.
//!
//! ### Alignment formats
//! - [`sam`](crate::alignment::SamScanner): Scan SAM files as Arrow RecordBatches.
//! - [`bam`](crate::alignment::BamScanner): Scan BAM files as Arrow RecordBatches.
//! - [`cram`](crate::alignment::CramScanner): Scan CRAM files as Arrow RecordBatches.
//!
//! ### Variant formats
//! - [`vcf`](crate::variant::VcfScanner): Scan VCF files as Arrow RecordBatches.
//! - [`bcf`](crate::variant::BcfScanner): Scan BCF files as Arrow RecordBatches.
//!
//! ### Interval feature formats
//! - [`bed`](crate::bed::BedScanner): Scan BED files as Arrow RecordBatches.
//! - [`gtf`](crate::gxf::GtfScanner): Scan GXF files as Arrow RecordBatches.
//! - [`gff`](crate::gxf::GffScanner): Scan GFF files as Arrow RecordBatches.
//!
//! ### UCSC Big Binary Indexed (BBI) formats
//! - [`bigbed`](crate::bbi::BigBedScanner): Scan BigBed files as Arrow RecordBatches.
//! - [`bigwig`](crate::bbi::BigWigScanner): Scan BigWig files as Arrow RecordBatches.
//! - [`BBI zoom`](crate::bbi::BBIZoomScanner): Scan zoom level summary statistics from
//!   BigWig/BigBed as Arrow RecordBatches.
//!
//!
//! ## License
//!
//! Licensed under MIT or Apache-2.0.
//!
/// The version of the oxbow core library.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub mod alignment;
pub mod async_scanner;
pub mod batch;
pub mod bbi;
pub mod bed;
pub mod coords;
pub mod error;
pub mod gxf;
pub mod sequence;
pub mod util;
pub mod variant;

pub use coords::{CoordSystem, Region};
pub use error::{OxbowError, Result};

#[derive(Debug, Clone, Default)]
pub enum Select {
    /// Select specific items explicitly
    Some(Vec<String>),
    /// Omit (explicitly empty)
    Omit,
    /// Select all items (wildcard)
    #[default]
    All,
}
