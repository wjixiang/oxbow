use std::io::{BufRead, Seek};
use std::pin::Pin;

use arrow::array::RecordBatchReader;
use arrow::datatypes::Schema;
use futures::{stream, Stream, StreamExt};
use noodles::bgzf::VirtualPosition;
use noodles::csi::binning_index;
use noodles::csi::BinningIndex;
use tokio::io::AsyncBufRead;

use crate::async_scanner::AsyncScanner;
use crate::batch::{Push as _, RecordBatchBuilder as _};
use crate::gxf::model::attribute::AttributeScanner;
use crate::gxf::model::attribute::Push as _;
use crate::gxf::model::BatchBuilder;
use crate::gxf::model::Model;
use crate::gxf::scanner::batch_iterator::{BatchIterator, QueryBatchIterator};
use crate::util::query::{BgzfChunkReader, ByteRangeReader};
use crate::{CoordSystem, OxbowError, Region, Result, Select};

/// A GFF scanner.
///
/// Schema parameters (fields, attribute definitions) are declared at
/// construction time. Scan methods accept only column projection,
/// batch size, and limit.
///
/// # Examples
///
/// ```no_run
/// use oxbow::gxf::scanner::gff::Scanner;
/// use oxbow::Select;
/// use std::fs::File;
/// use std::io::BufReader;
///
/// let inner = File::open("sample.gff").map(BufReader::new).unwrap();
/// let mut fmt_reader = noodles::gff::io::Reader::new(inner);
///
/// let attr_defs = Scanner::attribute_defs(&mut fmt_reader, Some(1000)).unwrap();
/// use oxbow::CoordSystem;
/// let scanner = Scanner::new(None, Select::All, Some(attr_defs), CoordSystem::OneClosed).unwrap();
/// let batches = scanner.scan(fmt_reader, None, None, Some(1000));
/// ```
pub struct Scanner {
    header: Option<binning_index::index::Header>,
    model: Model,
}

impl Scanner {
    /// Creates a GFF scanner from schema parameters.
    ///
    /// - `fields`: standard GXF field selection. `All` → all 8 standard fields.
    /// - `attr_defs`: `None` → no attributes column. `Some(vec![])` → empty struct.
    /// - `coord_system`: output coordinate system for position columns.
    pub fn new(
        header: Option<binning_index::index::Header>,
        fields: Select,
        attr_defs: Option<Vec<(String, String)>>,
        coord_system: CoordSystem,
    ) -> crate::Result<Self> {
        let model = Model::new(fields, attr_defs, coord_system)?;
        Ok(Self { header, model })
    }

    /// Creates a GFF scanner from a [`Model`].
    pub fn with_model(header: Option<binning_index::index::Header>, model: Model) -> Self {
        Self { header, model }
    }

    /// Returns a reference to the [`Model`].
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// Returns the index header if one was provided.
    pub fn header(&self) -> Option<&binning_index::index::Header> {
        self.header.as_ref()
    }

    /// Returns the reference sequence names if an index header was provided.
    pub fn chrom_names(&self) -> crate::Result<Vec<String>> {
        if let Some(header) = &self.header {
            Ok(header
                .reference_sequence_names()
                .iter()
                .map(|name| name.to_string())
                .collect())
        } else {
            Err(OxbowError::not_found("Index header not found."))
        }
    }

    /// Returns the fixed field names.
    pub fn field_names(&self) -> Vec<String> {
        self.model.field_names()
    }

    /// Returns the Arrow schema.
    pub fn schema(&self) -> &Schema {
        self.model.schema()
    }

    /// Builds a BatchBuilder applying column projection.
    ///
    /// Returns an error if any requested column is not in the declared schema.
    fn build_batch_builder(
        &self,
        columns: Option<Vec<String>>,
        capacity: usize,
    ) -> crate::Result<BatchBuilder> {
        match columns {
            None => BatchBuilder::from_model(&self.model, capacity),
            Some(cols) => {
                let projected = self.model.project(&cols)?;
                BatchBuilder::from_model(&projected, capacity)
            }
        }
    }
}

impl Scanner {
    /// Discovers attribute definitions by scanning over records.
    ///
    /// The scan will begin at the current position of the reader and will
    /// move the cursor to the end of the last record scanned.
    pub fn attribute_defs<R: BufRead>(
        fmt_reader: &mut noodles::gff::io::Reader<R>,
        scan_rows: Option<usize>,
    ) -> crate::Result<Vec<(String, String)>> {
        let lines = fmt_reader.lines();
        let mut attr_scanner = AttributeScanner::new();
        match scan_rows {
            None => {
                for line in lines {
                    match line {
                        Ok(line) => match line.as_record() {
                            Some(result) => attr_scanner.push(result?),
                            None => continue,
                        },
                        Err(e) => eprintln!("Failed to read line: {}", e),
                    }
                }
            }
            Some(n) => {
                for line in lines.take(n) {
                    match line {
                        Ok(line) => match line.as_record() {
                            Some(result) => attr_scanner.push(result?),
                            None => continue,
                        },
                        Err(e) => eprintln!("Failed to read line: {}", e),
                    }
                }
            }
        }
        Ok(attr_scanner.collect())
    }

    /// Returns an iterator yielding record batches.
    pub fn scan<R: BufRead>(
        &self,
        fmt_reader: noodles::gff::io::Reader<R>,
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
        fmt_reader: noodles::gff::io::Reader<R>,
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

        let Some(header) = index.header() else {
            return Err(OxbowError::not_found("Index header not found."));
        };
        let reference_sequence_id = super::resolve_chrom_id(header, &reference_sequence_name)?;
        let chunks = index.query(reference_sequence_id, interval)?;
        let chunks = chunks.into_iter().map(|c| (c.start(), c.end())).collect();
        let bgzf_reader = fmt_reader.into_inner();
        let query_reader = BgzfChunkReader::new(bgzf_reader, chunks);
        let fmt_reader = noodles::gff::io::Reader::new(query_reader);
        let batch_iter = QueryBatchIterator::new(
            fmt_reader,
            header.clone(),
            reference_sequence_id,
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
        fmt_reader: noodles::gff::io::Reader<R>,
        byte_ranges: Vec<(u64, u64)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let inner_reader = fmt_reader.into_inner();
        let range_reader = ByteRangeReader::new(inner_reader, byte_ranges);
        let fmt_reader = noodles::gff::io::Reader::new(range_reader);
        let batch_iter = BatchIterator::new(fmt_reader, batch_builder, batch_size, limit);
        Ok(batch_iter)
    }

    /// Returns an iterator yielding record batches from specified virtual position ranges.
    pub fn scan_virtual_ranges<R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek>(
        &self,
        fmt_reader: noodles::gff::io::Reader<R>,
        vpos_ranges: Vec<(VirtualPosition, VirtualPosition)>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;

        let bgzf_reader = fmt_reader.into_inner();
        let range_reader = BgzfChunkReader::new(bgzf_reader, vpos_ranges);
        let fmt_reader = noodles::gff::io::Reader::new(range_reader);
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
        let gff_reader = noodles::gff::r#async::io::Reader::new(reader);
        let total: usize = 0;
        let batch_builder =
            BatchBuilder::from_model(&self.model, batch_size).expect("BatchBuilder construction should not fail");

        let stream = stream::try_unfold(
            (gff_reader, total, batch_builder, batch_size, limit),
            |(mut gff_reader, mut total, mut batch_builder, batch_size, limit)| async move {
                let mut count = 0;
                let mut line = noodles::gff::Line::default();

                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    match gff_reader.read_line(&mut line).await {
                        Ok(0) => break,
                        Ok(_) => match line.as_record() {
                            Some(Ok(record)) => {
                                batch_builder.push(&record)?;
                                count += 1;
                                total += 1;
                            }
                            Some(Err(e)) => return Err(e.into()),
                            None => continue,
                        },
                        Err(e) => return Err(e.into()),
                    }
                }

                if count == 0 {
                    Ok(None)
                } else {
                    let batch = batch_builder.finish()?;
                    Ok(Some((batch, (gff_reader, total, batch_builder, batch_size, limit))))
                }
            },
        )
        .boxed();

        stream
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use futures::StreamExt;
    use tokio::io::BufReader as AsyncBufReader;

    #[tokio::test]
    async fn test_async_scan_streams_batches() {
        let data = "\
sq0\tTOOL\tgene\t1\t100\t.\t+\t.\tID=gene0
sq0\tTOOL\tmRNA\t10\t90\t.\t+\t.\tID=mrna0
sq0\tTOOL\texon\t10\t40\t.\t+\t.\tID=exon0
";
        let reader = AsyncBufReader::new(data.as_bytes());
        let scanner = Scanner::new(None, Select::All, None, CoordSystem::OneClosed).unwrap();
        let mut stream = <Scanner as AsyncScanner>::scan(&scanner, reader, Some(2), None);

        let batch = stream.next().await.expect("expected first batch").unwrap();
        assert_eq!(batch.num_rows(), 2);

        let batch = stream.next().await.expect("expected second batch").unwrap();
        assert_eq!(batch.num_rows(), 1);

        assert!(stream.next().await.is_none());
    }
}
