use std::io::{BufRead, Seek};
use std::pin::Pin;

use arrow::array::RecordBatchReader;
use arrow::datatypes::Schema;
use futures::{stream, Stream, StreamExt};
use noodles::fasta::record::{Definition, Sequence};
use tokio::io::AsyncBufRead;

use crate::async_scanner::AsyncScanner;
use crate::batch::{Push as _, RecordBatchBuilder as _};
use crate::sequence::model::BatchBuilder;
use crate::sequence::model::Model;
use crate::sequence::scanner::batch_iterator::{BatchIterator, QueryBatchIterator};
use crate::{CoordSystem, Region, Result, Select};

/// A FASTA scanner.
///
/// Schema parameters (fields) are declared at construction time. Scan methods
/// accept only column projection, batch size, and limit.
///
/// # Examples
///
/// ```no_run
/// use oxbow::sequence::scanner::fasta::Scanner;
/// use oxbow::{CoordSystem, Region, Select};
/// use std::fs::File;
/// use std::io::BufReader;
///
/// let inner = File::open("sample.fa").map(BufReader::new).unwrap();
/// let fmt_reader = noodles::fasta::io::Reader::new(inner);
/// let index = noodles::fasta::fai::fs::read("sample.fa.fai").unwrap();
///
/// let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
/// let regions = vec!["chr1:1-1000", "chr1:1001-2000"];
/// let regions: Vec<Region> = regions.iter().map(|s| s.parse().unwrap()).collect();
/// let batches = scanner.scan_query(fmt_reader, regions, index, None, Some(2));
/// ```
pub struct Scanner {
    model: Model,
}

impl Scanner {
    /// Creates a FASTA scanner from schema parameters.
    ///
    /// - `fields`: `All` → `["name", "description", "sequence"]`.
    /// - `coord_system`: coordinate system for query region interpretation.
    pub fn new(fields: Select, coord_system: CoordSystem) -> crate::Result<Self> {
        let model = Model::new_fasta(fields, coord_system)?;
        Ok(Self { model })
    }

    /// Creates a FASTA scanner from a [`Model`].
    pub fn with_model(model: Model) -> Self {
        Self { model }
    }

    /// Returns a reference to the [`Model`].
    pub fn model(&self) -> &Model {
        &self.model
    }

    /// Returns the field names.
    pub fn field_names(&self) -> Vec<String> {
        self.model.field_names()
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
            None => BatchBuilder::from_model(&self.model, capacity),
            Some(cols) => {
                let projected = self.model.project(&cols)?;
                BatchBuilder::from_model(&projected, capacity)
            }
        }
    }
}

impl Scanner {
    /// Returns an iterator yielding record batches.
    ///
    /// # Note
    /// Since reference sequences are often large, the default batch size is
    /// set to 1.
    pub fn scan<R: BufRead>(
        &self,
        fmt_reader: noodles::fasta::io::Reader<R>,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
        limit: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1);
        let batch_builder = self.build_batch_builder(columns, batch_size)?;
        let batch_iter = BatchIterator::new(fmt_reader, batch_builder, batch_size, limit);
        Ok(batch_iter)
    }

    /// Fetches sequence slice records from a FASTA file by genomic range.
    ///
    /// To read from a BGZF-compressed FASTA file, use `R`: [`noodles::bgzf::IndexedReader`].
    pub fn scan_query<R: BufRead + Seek>(
        &self,
        fmt_reader: noodles::fasta::io::Reader<R>,
        regions: Vec<Region>,
        index: noodles::fasta::fai::Index,
        columns: Option<Vec<String>>,
        batch_size: Option<usize>,
    ) -> crate::Result<impl RecordBatchReader> {
        let batch_size = batch_size.unwrap_or(1024);
        let regions: Vec<noodles::core::Region> = regions
            .iter()
            .map(|r| r.to_noodles())
            .collect::<crate::Result<Vec<_>>>()?;
        let batch_builder = self.build_batch_builder(columns, batch_size)?;
        let batch_iter =
            QueryBatchIterator::new(fmt_reader, index, regions, batch_builder, batch_size);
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
        // Reference sequences are often large, so default to one record per batch
        // (matching the synchronous scanner).
        let batch_size = batch_size.unwrap_or(1);
        let fasta_reader = noodles::fasta::r#async::io::Reader::new(reader);
        let total: usize = 0;
        let batch_builder =
            BatchBuilder::from_model(&self.model, batch_size).expect("BatchBuilder construction should not fail");

        let stream = stream::try_unfold(
            (fasta_reader, total, batch_builder, batch_size, limit),
            |(mut fasta_reader, mut total, mut batch_builder, batch_size, limit)| async move {
                let mut count = 0;
                let mut definition_buf = String::new();
                let mut sequence_buf = Vec::new();

                while count < batch_size && total < limit.unwrap_or(usize::MAX) {
                    definition_buf.clear();
                    let definition = match fasta_reader.read_definition(&mut definition_buf).await {
                        Ok(0) => break,
                        Ok(_) => match definition_buf.parse::<Definition>() {
                            Ok(def) => def,
                            Err(e) => {
                                return Err(crate::OxbowError::invalid_data(e.to_string()))
                            }
                        },
                        Err(e) => return Err(e.into()),
                    };

                    sequence_buf.clear();
                    match fasta_reader.read_sequence(&mut sequence_buf).await {
                        Ok(_) => {
                            let record =
                                noodles::fasta::Record::new(definition, Sequence::from(sequence_buf.clone()));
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
                    Ok(Some((batch, (fasta_reader, total, batch_builder, batch_size, limit))))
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
    use noodles::fasta::fai;
    use std::io::BufReader;
    use tokio::io::BufReader as AsyncBufReader;

    #[test]
    fn test_scanner_default() {
        let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
        assert_eq!(
            scanner.field_names(),
            vec!["name", "description", "sequence"]
        );
    }

    #[test]
    fn test_scanner_schema() {
        let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
        assert_eq!(scanner.schema().fields().len(), 3);
        let scanner = Scanner::new(
            Select::Some(vec!["name".to_string(), "sequence".to_string()]),
            CoordSystem::OneClosed,
        )
        .unwrap();
        assert_eq!(scanner.schema().fields().len(), 2);
    }

    #[test]
    fn test_scanner_scan() {
        let data = b">seq1\nACGTACGTACGT\n>seq2\nTGCATGCATGCA\n>seq3\nGATTACAGATTACA\n";
        let file = std::io::Cursor::new(data);
        let reader = BufReader::new(file);
        let fmt_reader = noodles::fasta::io::Reader::new(reader);

        let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
        let mut batch_iter = scanner.scan(fmt_reader, None, Some(2), Some(10)).unwrap();

        let batch = batch_iter.next().unwrap().unwrap();
        assert_eq!(batch.num_rows(), 2);
        let batch = batch_iter.next().unwrap().unwrap();
        assert_eq!(batch.num_rows(), 1);
        assert!(batch_iter.next().is_none());
    }

    #[test]
    fn test_scanner_scan_query() {
        let data = b">seq1\nACGTACGTACGT\n>seq2\nTGCATGCATGCA\n>seq3\nGATTACAGATTACA\n";
        let file = std::io::Cursor::new(data);
        let reader = BufReader::new(file);
        let fmt_reader = noodles::fasta::io::Reader::new(reader);
        let index = fai::Index::from(vec![
            fai::Record::new("seq1", 12, 0, 13, 13),
            fai::Record::new("seq2", 12, 12, 13, 13),
            fai::Record::new("seq3", 12, 24, 13, 13),
        ]);

        let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
        let regions = ["seq1:1-4", "seq2:1-4", "seq3:1-4"];
        let regions: Vec<crate::Region> = regions.iter().map(|s| s.parse().unwrap()).collect();
        let mut batch_iter = scanner
            .scan_query(fmt_reader, regions, index, None, Some(2))
            .unwrap();

        let batch = batch_iter.next().unwrap().unwrap();
        assert_eq!(batch.num_rows(), 2);
        let batch = batch_iter.next().unwrap().unwrap();
        assert_eq!(batch.num_rows(), 1);
        assert!(batch_iter.next().is_none());
    }

    #[tokio::test]
    async fn test_async_scan_streams_batches() {
        let data = b">seq1\nACGTACGTACGT\n>seq2\nTGCATGCATGCA\n>seq3\nGATTACAGATTACA\n";
        let reader = AsyncBufReader::new(&data[..]);

        let scanner = Scanner::new(Select::All, CoordSystem::OneClosed).unwrap();
        let mut stream = <Scanner as AsyncScanner>::scan(&scanner, reader, Some(2), None);

        let batch = stream.next().await.expect("expected first batch").unwrap();
        assert_eq!(batch.num_rows(), 2);

        let batch = stream.next().await.expect("expected second batch").unwrap();
        assert_eq!(batch.num_rows(), 1);

        assert!(stream.next().await.is_none());
    }
}
