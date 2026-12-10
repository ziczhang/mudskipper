use std::fs;
use std::io::Write;

use mudskipper::position;
use mudskipper::query_bam_records::BAMQueryRecordReader;
use rust_htslib::bam::record::Aux;

fn integer_aux_value(aux: Aux) -> i64 {
    match aux {
        Aux::I8(v) => v as i64,
        Aux::U8(v) => v as i64,
        Aux::I16(v) => v as i64,
        Aux::U16(v) => v as i64,
        Aux::I32(v) => v as i64,
        Aux::U32(v) => v as i64,
        _ => panic!("unexpected integer tag type"),
    }
}

#[test]
fn test_missing_mate() {
    // setup the input BAM file
    let input_bam_filename1 = "tests/missing_mate.sam".to_string();
    let input_bam_filename2 = "tests/missing_mate2.sam".to_string();
    let input_bam_filename3 = "tests/missing_mate3.sam".to_string();
    // setup the BAM query record reader
    let mut bqr1 = BAMQueryRecordReader::new(&input_bam_filename1, Some(1));
    assert_eq!(bqr1.get_next_query_records().is_err(), false);
    let mut bqr2 = BAMQueryRecordReader::new(&input_bam_filename2, Some(1));
    assert_eq!(bqr2.get_next_query_records().is_err(), false);
    let mut bqr3 = BAMQueryRecordReader::new(&input_bam_filename3, Some(1));
    assert_eq!(bqr3.get_next_query_records().is_err(), false);
}

#[test]
fn test_name_order() {
    // setup the input BAM file
    let input_bam_filename = "tests/not_name_sorted.sam".to_string();
    // setup the BAM query record reader
    let mut bqr = BAMQueryRecordReader::new(&input_bam_filename, Some(1));
    assert_eq!(bqr.get_next_query_records().is_err(), false);

    // run shuffle
    // bam file is name sorted after shuffle
    position::depositionify_bam(&input_bam_filename, &"tests/name_sorted.bam", 8 * 1024 * 1024, 1);
    let sorted_bam_filename = "tests/name_sorted.bam".to_string();
    let mut bqr = BAMQueryRecordReader::new(&sorted_bam_filename, Some(1));
    assert_eq!(bqr.get_next_query_records().is_ok(), true);
    // remove the name sorted file
    fs::remove_file(sorted_bam_filename).unwrap();
}

#[test]
fn test_pair_records_by_hi_and_mate_fields() {
    let mut sam_file = tempfile::Builder::new().suffix(".sam").tempfile().unwrap();
    let seq = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
    let qual = "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF";
    writeln!(sam_file, "@HD\tVN:1.6\tSO:queryname").unwrap();
    writeln!(sam_file, "@SQ\tSN:chr1\tLN:2000").unwrap();
    writeln!(sam_file, "q1\t99\tchr1\t100\t255\t50M\t=\t200\t150\t{}\t{}\tHI:i:1", seq, qual).unwrap();
    writeln!(sam_file, "q1\t355\tchr1\t1000\t255\t50M\t=\t1100\t150\t{}\t{}\tHI:i:2", seq, qual).unwrap();
    writeln!(sam_file, "q1\t147\tchr1\t200\t255\t50M\t=\t100\t-150\t{}\t{}\tHI:i:1", seq, qual).unwrap();
    writeln!(sam_file, "q1\t403\tchr1\t1100\t255\t50M\t=\t1000\t-150\t{}\t{}\tHI:i:2", seq, qual).unwrap();

    let sam_file_name = sam_file.path().to_str().unwrap().to_string();
    let mut bqr = BAMQueryRecordReader::new(&sam_file_name, Some(1));
    let query_records = bqr.get_next_query_records().unwrap().unwrap();

    assert_eq!(query_records.len(), 2);
    for qrecord in query_records.iter() {
        assert!(qrecord.is_paired());
        assert_eq!(qrecord.get_first().len(), 1);
        assert_eq!(qrecord.get_second().len(), 1);
        assert_ne!(
            qrecord.get_first()[0].is_first_in_template(),
            qrecord.get_second()[0].is_first_in_template()
        );
        assert_ne!(
            qrecord.get_first()[0].is_last_in_template(),
            qrecord.get_second()[0].is_last_in_template()
        );
        let first_hi = integer_aux_value(qrecord.get_first()[0].aux(b"HI").unwrap());
        let second_hi = integer_aux_value(qrecord.get_second()[0].aux(b"HI").unwrap());
        assert_eq!(first_hi, second_hi);
        assert_eq!(qrecord.get_first()[0].mpos(), qrecord.get_second()[0].pos());
        assert_eq!(qrecord.get_second()[0].mpos(), qrecord.get_first()[0].pos());
    }
}
