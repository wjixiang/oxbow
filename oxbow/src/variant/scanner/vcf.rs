use std::io::{BufRead, Seek};
use std::pin::Pin;

use arrow::array::RecordBatchReader;
use arrow::datatypes::Schema;
use futures::{stream, Stream, StreamExt};
use noodles::bgzf::VirtualPosition;
use noodles::core::region::Interval;
use noodles::csi::BinningIndex;
use tokio::io::{AsyncBufRead, AsyncRead, AsyncSeek, AsyncSeekExt};

use crate::async_scanner::AsyncScanner;
use crate::batch::{Push, RecordBatchBuilder};
use crate::util::query::{BgzfChunkReader, ByteRangeReader};
use crate::variant::model::{BatchBuilder, GenotypeBy, Model};
use crate::variant::scanner::batch_iterator::{BatchIterator, QueryBatchIterator};
use crate::{CoordSystem, OxbowError, Region, Result, Select};

/// A VCF scanner.
///
/// Schema parameters (fields, info fields, genotype fields, samples, genotype_by)
/// are declared at construction time. Scan methods accept only column projection,
/// batch size, and limit.
///
/// # Examples
///
/// ```no_run
/// use oxbow::variant::scanner::vcf::Scanner;
/// use oxbow::Select;
/// use std::fs::File;
/// use std::io::BufReader;
///
/// let inner = File::open("sample.vcf").map(BufReader::new).unwrap();
/// let mut fmt_reader = noodles::vcf::io::Reader::new(inner);
/// let header = fmt_reader.read_header().unwrap();
///
/// use oxbow::CoordSystem;
/// let scanner = Scanner::new(header, Select::All, Select::All, Select::All, None, Select::All, None, CoordSystem::OneClosed).unwrap();
/// let batches = scanner.scan(fmt_reader, None, None, Some(1000));
/// ```
pub struct Scanner {
    header: noodles::vcf::Header,
    model: Model,
}

impl Scanner {
    /// Creates a VCF scanner from a VCF header and schema parameters.
    ///
    /// - `header`: the VCF header, used for schema inference and validation.
    /// - `fields`: standard SAM field selection.
    /// - `info_fields`: INFO field selection.
    /// - `genotype_fields`: FORMAT field selection.
    /// - `genotype_by`: how to group genotype fields and samples.
    /// - `samples`: sample selection for genotype fields.
    /// - `samples_nested`: whether to nest sample-genotype columns under a single samples column.
    /// - `coord_system`: output coordinate system for position columns.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        header: noodles::vcf::Header,
        fields: Select,
        info_fields: Select,
        genotype_fields: Select,
        genotype_by: Option<GenotypeBy>,
        samples: Select,
        samples_nested: Option<bool>,
        coord_system: CoordSystem,
    ) -> crate::Result<Self> {
        let model = Model::from_header(
            &header,
            fields,
            info_fields,
            genotype_fields,
            genotype_by,
            samples,
            samples_nested,
            coord_system,
        )?;
        Ok(Self { header, model })
    }

    /// Creates a VCF scanner from a [`Model`].
    pub fn with_model(header: noodles::vcf::Header, model: Model) -> Self {
        Self { header, model }
    }

    /// Returns a reference to the [`Model`].
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// Returns a reference to the VCF header.
    pub fn header(&self) -> &noodles::vcf::Header {
        &self.header
    }

    /// Returns the reference sequence names.
    pub fn chrom_names(&self) -> Vec<String> {
        self.header
            .contigs()
            .iter()
            .map(|(name, _)| name.to_string())
            .collect()
    }

    /// Returns the reference sequence names and lengths.
    pub fn chrom_sizes(&self) -> Vec<(String, u32)> {
        self.header
            .contigs()
            .iter()
            .map(|(name, r)| (name.to_string(), r.length().unwrap_or(0) as u32))
            .collect()
    }

    /// Returns the fixed field names.
    pub fn field_names(&self) -> Vec<String> {
        self.model.field_names()
    }

    /// Returns the INFO field names from the header.
    pub fn info_field_names(&self) -> Vec<String> {
        self.header.infos().iter().map(|(k, _)| k.clone()).collect()
    }

    /// Returns the INFO field definitions from the header.
    pub fn info_field_defs(&self) -> Vec<(String, String, String)> {
        use noodles::vcf::header::record::value::map::info::Number;
        self.header
            .infos()
            .iter()
            .map(|(k, def)| {
                let n = match def.number() {
                    Number::Count(n) => n.to_string(),
                    Number::AlternateBases => "A".to_string(),
                    Number::ReferenceAlternateBases => "R".to_string(),
                    Number::Samples => "G".to_string(),
                    Number::Unknown => ".".to_string(),
                };
                let ty = def.ty().to_string();
                (k.clone(), n, ty)
            })
            .collect()
    }

    /// Returns the FORMAT field names from the header.
    pub fn genotype_field_names(&self) -> Vec<String> {
        self.header
            .formats()
            .iter()
            .map(|(k, _)| k.clone())
            .collect()
    }

    /// Returns the FORMAT field definitions from the header.
    pub fn genotype_field_defs(&self) -> Vec<(String, String, String)> {
        use noodles::vcf::header::record::value::map::format::Number;
        self.header
            .formats()
            .iter()
            .map(|(k, def)| {
                let n = match def.number() {
                    Number::Count(n) => n.to_string(),
                    Number::AlternateBases => "A".to_string(),
                    Number::ReferenceAlternateBases => "R".to_string(),
                    Number::Samples => "G".to_string(),
                    Number::LocalAlternateBases => "LA".to_string(),
                    Number::LocalReferenceAlternateBases => "LR".to_string(),
                    Number::LocalSamples => "LG".to_string(),
                    Number::Ploidy => "P".to_string(),
                    Number::BaseModifications => "M".to_string(),
                    Number::Unknown => ".".to_string(),
                };
                let ty = def.ty().to_string();
                (k.clone(), n, ty)
            })
            .collect()
    }

    /// Returns the sample names from the header.
    pub fn sample_names(&self) -> Vec<String> {
        self.header.sample_names().iter().cloned().collect()
    }

    /// Returns the Arrow schema.
    pub fn schema(&self) -> &Schema {
        self.model.schema()
    }

    /// Builds a BatchBuilder applying column projection.
    fn build_batch_builder(
        &self,
        columns: Option<Vec<String>>,
        capacity: usize,
    ) -> crate::Result<BatchBuilder> {
        match columns {
            None => BatchBuilder::from_model(&self.model, self.header.clone(), capacity),
            Some(cols) => {
                let projected = self.model.project(&cols)?;
                BatchBuilder::from_model(&projected, self.header.clone(), capacity)
            }
        }
    }
}

impl Scanner {
    /// Returns an iterator yielding record batches.
    pub fn scan<R: BufRead>(
        &self,
        fmt_reader: noodles::vcf::io::Reader<R>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;
        let batch_iter = BatchIterator::new(fmt_reader, batch_builder, batch_size, limit);
        Ok(batch_iter)
    }

    /// Returns an iterator yielding record batches satisfying a genomic range query.
    pub fn scan_query<R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek>(
        &self,
        fmt_reader: noodles::vcf::io::Reader<R>,
        region: Region,
        index: impl BinningIndex,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let region = region.to_noodles()?;
        let reference_sequence_name = region.name().to_string();
        let interval = region.interval();

        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let reference_sequence_id =
            resolve_chrom_id(&self.header, &index, &reference_sequence_name)?;
        let chunks = index.query(reference_sequence_id, interval)?;
        let chunks = chunks.into_iter().map(|c| (c.start(), c.end())).collect();
        let bgzf_reader = fmt_reader.into_inner();
        let query_reader = BgzfChunkReader::new(bgzf_reader, chunks);
        let fmt_reader = noodles::vcf::io::Reader::new(query_reader);
        let batch_iter = QueryBatchIterator::new(
            fmt_reader,
            self.header.clone(),
            reference_sequence_name,
            interval,
            batch_builder,
            batch_size,
            limit,
        );
        Ok(batch_iter)
    }

    /// Returns an iterator yielding record batches from specified byte ranges.
    pub fn scan_byte_ranges<R: BufRead + Seek>(
        &self,
        fmt_reader: noodles::vcf::io::Reader<R>,
        byte_ranges: Vec<(u64, u64)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let inner_reader = fmt_reader.into_inner();
        let range_reader = ByteRangeReader::new(inner_reader, byte_ranges);
        let fmt_reader = noodles::vcf::io::Reader::new(range_reader);
        let batch_iter = BatchIterator::new(fmt_reader, batch_builder, batch_size, limit);
        Ok(batch_iter)
    }

    /// Returns an iterator yielding record batches from specified virtual position ranges.
    pub fn scan_virtual_ranges<R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek>(
        &self,
        fmt_reader: noodles::vcf::io::Reader<R>,
        vpos_ranges: Vec<(VirtualPosition, VirtualPosition)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let bgzf_reader = fmt_reader.into_inner();
        let range_reader = BgzfChunkReader::new(bgzf_reader, vpos_ranges);
        let fmt_reader = noodles::vcf::io::Reader::new(range_reader);
        let batch_iter = BatchIterator::new(fmt_reader, batch_builder, batch_size, limit);
        Ok(batch_iter)
    }
}

impl AsyncScanner for Scanner {
    fn scan<R: AsyncBufRead + Unpin + Send + 'static>(
        &self,
        reader: R,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> Pin<Box<dyn Stream<Item = Result<arrow_array::RecordBatch>> + Send>> {
        let batch_size = batch_size.unwrap_or(1024);
        let vcf_reader = noodles::vcf::r#async::io::Reader::new(reader);
        let total: usize = 0;
        let batch_builder = BatchBuilder::from_model(&self.model, self.header.clone(), batch_size)
            .expect("BatchBuilder construction should not fail");

        // The header is embedded at the start of a VCF stream. The scanner already holds the
        // header (constructed via `Scanner::new`), so we skip over the embedded header on the
        // first iteration before reading records.
        let started = false;
        let stream = stream::try_unfold(
            (vcf_reader, total, batch_builder, batch_size, limit, started),
            |(mut vcf_reader, mut total, mut batch_builder, batch_size, limit, mut started)| async move {
                if !started {
                    vcf_reader.read_header().await?;
                    started = true;
                }

                let mut count = 0;
                let mut record = noodles::vcf::Record::default();

                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    match vcf_reader.read_record(&mut record).await {
                        Ok(0) => break,
                        Ok(_) => {
                            batch_builder.push(&record)?;
                            count += 1;
                            total += 1;
                        }
                        Err(e) => return Err(e.into()),
                    }
                }

                if count == 0 {
                    Ok(None)
                } else {
                    let batch = batch_builder.finish()?;
                    Ok(Some((
                        batch,
                        (vcf_reader, total, batch_builder, batch_size, limit, started),
                    )))
                }
            },
        )
        .boxed();

        stream
    }
}

impl Scanner {
    /// Returns an async stream yielding record batches that intersect a genomic range query
    /// resolved against a tabix (`.tbi`) or CSI (`.csi`) index.
    ///
    /// This is the async counterpart of [`Scanner::scan_query`]. The input reader must back a
    /// raw BGZF-compressed VCF stream (e.g. a `tokio::fs::File` opened on `sample.vcf.gz`),
    /// since the index stores BGZF virtual positions.
    pub fn scan_async_query<R>(
        &self,
        fmt_reader: R,
        region: Region,
        index: &impl BinningIndex,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<Pin<Box<dyn Stream<Item = Result<arrow_array::RecordBatch>> + Send>>>
    where
        R: AsyncRead + AsyncSeek + Unpin + Send + 'static,
    {
        let noodles_region = region.to_noodles()?;
        let reference_sequence_name = noodles_region.name().to_string();
        let interval = noodles_region.interval();

        // The index is the canonical source for region -> chunk resolution. The noodles async
        // `Reader::query` does this internally; we resolve here so the chunks can sit alongside
        // the bgzf reader in the unfold state without self-referential borrows.
        let index_header = index
            .header()
            .ok_or_else(|| OxbowError::not_found("Index header"))?;
        let reference_sequence_id = index_header
            .reference_sequence_names()
            .get_index_of(reference_sequence_name.as_bytes())
            .ok_or_else(|| {
                OxbowError::invalid_input(format!(
                    "Reference sequence '{}' not found in index header.",
                    reference_sequence_name
                ))
            })?;
        let chunks = index.query(reference_sequence_id, interval)?;

        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let total: usize = 0;
        let chunk_idx: usize = 0;
        // The header is read lazily on the first iteration so the caller can buffer construction
        // outside the stream state. The reader here wraps the raw BGZF stream.
        let bgzf_reader = noodles::bgzf::r#async::io::Reader::new(fmt_reader);
        let vcf_reader = noodles::vcf::r#async::io::Reader::new(bgzf_reader);
        let header = self.header.clone();
        let stream = stream::try_unfold(
            (
                vcf_reader,
                header,
                chunks,
                chunk_idx,
                reference_sequence_name,
                interval,
                total,
                batch_builder,
                batch_size,
                limit,
                false, /* started */
            ),
            |(
                mut vcf_reader,
                header,
                chunks,
                mut chunk_idx,
                reference_sequence_name,
                interval,
                mut total,
                mut batch_builder,
                batch_size,
                limit,
                mut started,
            )| async move {
                if !started {
                    vcf_reader.read_header().await?;
                    started = true;
                }
                if chunk_idx >= chunks.len() {
                    return Ok::<Option<(arrow_array::RecordBatch, _)>, crate::OxbowError>(None);
                }

                let chunk = chunks[chunk_idx];
                vcf_reader.get_mut().seek(chunk.start()).await?;

                let mut count = 0;
                let mut record = noodles::vcf::Record::default();
                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    match vcf_reader.read_record(&mut record).await {
                        Ok(0) => {
                            chunk_idx = chunks.len();
                            break;
                        }
                        Ok(_) => {
                            // Region intersection filtering (mirrors noodles' `intersects`
                            // helper, which is `pub(crate)` in the upstream crate).
                            if intersects(&header, &record, &reference_sequence_name, interval)? {
                                batch_builder.push(&record)?;
                                count += 1;
                                total += 1;
                            }
                            let pos = vcf_reader.get_mut().virtual_position();
                            if pos >= chunk.end() {
                                chunk_idx += 1;
                                break;
                            }
                        }
                        Err(e) => return Err(e.into()),
                    }
                }

                if count == 0 && chunk_idx >= chunks.len() {
                    Ok(None)
                } else {
                    let batch = batch_builder.finish()?;
                    Ok(Some((
                        batch,
                        (
                            vcf_reader,
                            header,
                            chunks,
                            chunk_idx,
                            reference_sequence_name,
                            interval,
                            total,
                            batch_builder,
                            batch_size,
                            limit,
                            started,
                        ),
                    )))
                }
            },
        )
        .boxed();
        Ok(stream)
    }

    /// Returns an async stream yielding record batches from specified file byte ranges.
    ///
    /// This is the async counterpart of [`Scanner::scan_byte_ranges`]. The input reader must be
    /// seekable; each byte range `[start, end)` is read sequentially.
    pub fn scan_async_byte_ranges<R>(
        &self,
        fmt_reader: R,
        byte_ranges: Vec<(u64, u64)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<Pin<Box<dyn Stream<Item = Result<arrow_array::RecordBatch>> + Send>>>
    where
        R: AsyncRead + AsyncSeek + Unpin + Send + 'static,
    {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        // Wrap once in a `BufReader` so we can both seek and do line-buffered reading for VCF
        // record parsing. The buffer is invalidated on every seek via `BufReader::seek`.
        let buf_reader = tokio::io::BufReader::new(fmt_reader);
        let total: usize = 0;
        let mut byte_ranges = byte_ranges;
        // Sort ranges by start so iteration is well-defined.
        byte_ranges.sort_by_key(|(s, _)| *s);
        let stream = stream::try_unfold(
            (
                buf_reader,
                byte_ranges,
                0usize, /* range_idx */
                total,
                batch_builder,
                batch_size,
                limit,
            ),
            |(
                mut buf_reader,
                byte_ranges,
                mut range_idx,
                mut total,
                mut batch_builder,
                batch_size,
                limit,
            )| async move {
                if range_idx >= byte_ranges.len() {
                    return Ok::<Option<(arrow_array::RecordBatch, _)>, crate::OxbowError>(None);
                }
                let (start, end) = byte_ranges[range_idx];
                // Position at the start of the current range. Tokio's `BufReader::seek`
                // invalidates the internal buffer so the next read pulls from `start`.
                buf_reader.seek(std::io::SeekFrom::Start(start)).await?;
                let range_len = end.saturating_sub(start);

                let mut count = 0;
                let mut record = noodles::vcf::Record::default();
                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    // Borrow the BufReader as `&mut` for the VCF reader; the borrow is dropped
                    // after each `read_record` so we can call `seek`/`stream_position` later.
                    let mut vcf_reader =
                        noodles::vcf::r#async::io::Reader::new(&mut buf_reader);
                    match vcf_reader.read_record(&mut record).await {
                        Ok(0) => {
                            range_idx = byte_ranges.len();
                            break;
                        }
                        Ok(_) => {
                            batch_builder.push(&record)?;
                            count += 1;
                            total += 1;
                        }
                        Err(e) => return Err(e.into()),
                    }
                    let pos = buf_reader.stream_position().await?;
                    if pos >= end || pos - start >= range_len {
                        range_idx += 1;
                        break;
                    }
                }

                if count == 0 && range_idx >= byte_ranges.len() {
                    Ok(None)
                } else {
                    let batch = batch_builder.finish()?;
                    Ok(Some((
                        batch,
                        (
                            buf_reader,
                            byte_ranges,
                            range_idx,
                            total,
                            batch_builder,
                            batch_size,
                            limit,
                        ),
                    )))
                }
            },
        )
        .boxed();
        Ok(stream)
    }

    /// Returns an async stream yielding record batches from specified virtual position ranges.
    ///
    /// This is the async counterpart of [`Scanner::scan_virtual_ranges`]. Like the sync
    /// version, the caller is responsible for positioning the reader at the start of records
    /// (typically by reading the VCF header first); the virtual position ranges refer to those
    /// post-header positions.
    pub fn scan_async_virtual_ranges<R>(
        &self,
        fmt_reader: R,
        vpos_ranges: Vec<(VirtualPosition, VirtualPosition)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<Pin<Box<dyn Stream<Item = Result<arrow_array::RecordBatch>> + Send>>>
    where
        R: AsyncRead + AsyncSeek + Unpin + Send + 'static,
    {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let bgzf_reader = noodles::bgzf::r#async::io::Reader::new(fmt_reader);
        let vcf_reader = noodles::vcf::r#async::io::Reader::new(bgzf_reader);
        let total: usize = 0;
        let mut vpos_ranges = vpos_ranges;
        vpos_ranges.sort_by_key(|(s, _)| *s);
        let stream = stream::try_unfold(
            (vcf_reader, vpos_ranges, 0usize, total, batch_builder, batch_size, limit),
            |(mut vcf_reader, vpos_ranges, mut range_idx, mut total, mut batch_builder, batch_size, limit)| async move {
                if range_idx >= vpos_ranges.len() {
                    return Ok::<Option<(arrow_array::RecordBatch, _)>, crate::OxbowError>(None);
                }
                let (start, end) = vpos_ranges[range_idx];
                vcf_reader.get_mut().seek(start).await?;

                let mut count = 0;
                let mut record = noodles::vcf::Record::default();
                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    match vcf_reader.read_record(&mut record).await {
                        Ok(0) => {
                            range_idx = vpos_ranges.len();
                            break;
                        }
                        Ok(_) => {
                            batch_builder.push(&record)?;
                            count += 1;
                            total += 1;
                        }
                        Err(e) => return Err(e.into()),
                    }
                    let pos = vcf_reader.get_mut().virtual_position();
                    if pos >= end {
                        range_idx += 1;
                        break;
                    }
                }

                if count == 0 && range_idx >= vpos_ranges.len() {
                    Ok(None)
                } else {
                    let batch = batch_builder.finish()?;
                    Ok(Some((
                        batch,
                        (vcf_reader, vpos_ranges, range_idx, total, batch_builder, batch_size, limit),
                    )))
                }
            },
        )
        .boxed();
        Ok(stream)
    }
}

/// Region intersection check for VCF records.
///
/// Mirrors `noodles_vcf::io::reader::query::intersects` (which is `pub(crate)` upstream).
/// Returns `Ok(true)` when the record overlaps `interval` on the same reference sequence as
/// `reference_sequence_name`.
fn intersects(
    header: &noodles::vcf::Header,
    record: &noodles::vcf::Record,
    reference_sequence_name: &str,
    interval: Interval,
) -> crate::Result<bool> {
    use noodles::vcf::variant::Record as _;

    if record.reference_sequence_name().as_bytes() != reference_sequence_name.as_bytes() {
        return Ok(false);
    }

    if interval.start().is_none() && interval.end().is_none() {
        return Ok(true);
    }

    let start = match record.variant_start().transpose()? {
        Some(s) => s,
        None => return Ok(false),
    };

    let end = record.variant_end(header)?;
    let record_interval = Interval::from(start..=end);
    Ok(record_interval.intersects(interval))
}

fn resolve_chrom_id(
    header: &noodles::vcf::Header,
    index: &impl BinningIndex,
    chrom: &str,
) -> crate::Result<usize> {
    // For VCF, first try the index file's header, then try the source file's header.
    let id = index
        .header()
        .and_then(|index_header| {
            index_header
                .reference_sequence_names()
                .get_index_of(chrom.as_bytes())
        })
        .or_else(|| header.contigs().get_index_of(chrom));

    id.ok_or_else(|| {
        OxbowError::invalid_input(format!(
            "Reference sequence '{}' not found in Index header or VCF header.",
            chrom
        ))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::variant::model::ModelBuilder;
    use futures::StreamExt;
    use noodles::vcf::header::record::value::map::{Contig, Info, Map};
    use noodles::vcf::Header;
    use tokio::io::BufReader as AsyncBufReader;

    fn create_test_scanner() -> Scanner {
        let header = Header::builder()
            .add_contig("sq0", Map::<Contig>::new())
            .add_info("DP", Map::<Info>::from("DP"))
            .add_sample_name("sample1")
            .build();
        let model = ModelBuilder::new(header.clone())
            .genotype_fields(Select::Omit)
            .samples(Select::Omit)
            .build()
            .unwrap();
        Scanner::with_model(header, model)
    }

    #[tokio::test]
    async fn test_async_scan_streams_batches() {
        // A full VCF stream, including the embedded header, which the async scanner must skip.
        let data = "\
##fileformat=VCFv4.3
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1
sq0\t1\t.\tA\tT\t.\tPASS\tDP=30\tGT\t0/1
sq0\t2\t.\tC\tG\t.\tPASS\tDP=50\tGT\t1/1
sq0\t3\t.\tG\tA\t.\tPASS\tDP=10\tGT\t0/0
";
        let reader = AsyncBufReader::new(data.as_bytes());
        let scanner = create_test_scanner();
        let mut stream = <Scanner as AsyncScanner>::scan(&scanner, reader, Some(2), None);

        let batch = stream.next().await.expect("expected first batch").unwrap();
        assert_eq!(batch.num_rows(), 2);

        let batch = stream.next().await.expect("expected second batch").unwrap();
        assert_eq!(batch.num_rows(), 1);

        assert!(stream.next().await.is_none());
    }

    fn read_fixture_header() -> noodles::vcf::Header {
        let file = std::io::BufReader::new(std::fs::File::open("../fixtures/sample.vcf").unwrap());
        let mut fmt_reader = noodles::vcf::io::Reader::new(file);
        fmt_reader.read_header().unwrap()
    }

    #[tokio::test]
    async fn test_async_scan_query_with_tabix() {
        let header = read_fixture_header();
        let scanner = Scanner::with_model(
            header,
            crate::variant::model::ModelBuilder::new(read_fixture_header())
                .genotype_fields(Select::Omit)
                .samples(Select::Omit)
                .build()
                .unwrap(),
        );

        // `sample.vcf.gz.tbi` covers chr10..X; the tail of the file has records on `X`. A
        // narrow query window over chr `X` is reliably non-empty.
        let index = noodles::tabix::r#async::fs::read("../fixtures/sample.vcf.gz.tbi")
            .await
            .unwrap();
        let region: Region = "X:1-200000000".parse().unwrap();

        let file = tokio::fs::File::open("../fixtures/sample.vcf.gz").await.unwrap();
        let mut stream = scanner
            .scan_async_query(file, region, &index, None, Some(1024), None)
            .unwrap();

        let mut total = 0usize;
        while let Some(batch) = stream.next().await {
            let batch = batch.expect("batch should not error");
            assert!(batch.num_rows() > 0);
            total += batch.num_rows();
        }
        assert!(total > 0, "expected at least one record in X");
    }

    #[tokio::test]
    async fn test_async_scan_query_rejects_missing_region() {
        let header = read_fixture_header();
        let model = crate::variant::model::ModelBuilder::new(read_fixture_header())
            .genotype_fields(Select::Omit)
            .samples(Select::Omit)
            .build()
            .unwrap();
        let scanner = Scanner::with_model(header, model);

        let index = noodles::tabix::r#async::fs::read("../fixtures/sample.vcf.gz.tbi")
            .await
            .unwrap();
        let region: Region = "does_not_exist:1-100".parse().unwrap();
        let file = tokio::fs::File::open("../fixtures/sample.vcf.gz").await.unwrap();

        let result = scanner.scan_async_query(file, region, &index, None, Some(1024), None);
        assert!(result.is_err(), "expected error for unknown reference sequence");
    }

    #[tokio::test]
    async fn test_async_scan_byte_ranges() {
        // Headerless VCF record lines — the scanner is positioned at records by the caller, as
        // the async counterpart to the sync `scan_byte_ranges` which also doesn't read a header.
        let data = b"sq0\t1\t.\tA\tT\t.\tPASS\t.\n\
sq0\t2\t.\tC\tG\t.\tPASS\t.\n\
sq0\t3\t.\tG\tA\t.\tPASS\t.\n";
        let path = std::env::temp_dir().join("oxbow_async_byte_ranges.vcf");
        std::fs::write(&path, data).unwrap();

        let header = Header::builder()
            .add_contig("sq0", Map::<Contig>::new())
            .build();
        let model = ModelBuilder::new(header.clone())
            .genotype_fields(Select::Omit)
            .samples(Select::Omit)
            .build()
            .unwrap();
        let scanner = Scanner::with_model(header, model);

        // byte ranges cover the full file; the scanner yields exactly the three records.
        let byte_ranges = vec![(0, data.len() as u64)];
        let file = tokio::fs::File::open(&path).await.unwrap();
        let mut stream = scanner
            .scan_async_byte_ranges(file, byte_ranges, None, Some(1024), None)
            .unwrap();

        let mut total = 0usize;
        while let Some(batch) = stream.next().await {
            total += batch.expect("batch should not error").num_rows();
        }
        assert_eq!(total, 3);
        std::fs::remove_file(&path).ok();
    }

    #[tokio::test]
    async fn test_async_scan_virtual_ranges() {
        let header = read_fixture_header();
        let model = ModelBuilder::new(read_fixture_header())
            .genotype_fields(Select::Omit)
            .samples(Select::Omit)
            .build()
            .unwrap();
        let scanner = Scanner::with_model(header, model);

        // Read the embedded VCF header synchronously to learn the post-header BGZF virtual
        // position; that becomes the starting point for our virtual ranges (consistent with the
        // sync `scan_virtual_ranges` contract where the caller positions past the header).
        let bgzf_file = std::fs::File::open("../fixtures/sample.vcf.gz").unwrap();
        let mut bgzf_reader = noodles::bgzf::io::Reader::new(bgzf_file);
        let mut vcf_reader = noodles::vcf::io::Reader::new(&mut bgzf_reader);
        let _ = vcf_reader.read_header().unwrap();
        let post_header_vpos = bgzf_reader.virtual_position();
        let end = VirtualPosition::from(u64::MAX);

        let file = tokio::fs::File::open("../fixtures/sample.vcf.gz").await.unwrap();
        let mut stream = scanner
            .scan_async_virtual_ranges(file, vec![(post_header_vpos, end)], None, Some(1024), None)
            .unwrap();

        let mut total = 0usize;
        while let Some(batch) = stream.next().await {
            total += batch.expect("batch should not error").num_rows();
        }
        assert!(total > 0, "expected records from full-file scan");
    }
}
