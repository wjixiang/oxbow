use arrow_array::RecordBatchReader;
use noodles::bgzf;
use oxbow::variant::VcfScanner;

#[test]
fn replicate_schema_confliction() {
    let test_vcf_file = std::fs::File::open("fixtures/opengwas_gwas_sumstat_sample.vcf.gz")
        .map(bgzf::io::Reader::new)
        .unwrap();
    let mut fmt_reader = noodles::vcf::io::Reader::new(test_vcf_file);
    let header = fmt_reader.read_header().unwrap();
    let scanner = VcfScanner::new(
        header,
        oxbow::Select::All,
        oxbow::Select::All,
        oxbow::Select::All,
        None,
        oxbow::Select::All,
        None,
        oxbow::CoordSystem::OneClosed,
    )
    .unwrap();

    let scan_schema = scanner.schema();
    let mut batches = scanner.scan(fmt_reader, None, None, Some(1000)).unwrap();
    let batch_schema = batches.schema();
    let record = batches.next().unwrap().unwrap();
    let record_schema = record.schema();

    assert!(scan_schema == batch_schema.as_ref());
    assert!(scan_schema == record_schema.as_ref());
}
