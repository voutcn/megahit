use megahit::sequence::{FastxReader, FastxRecord, parse_fastx};
use std::io::{BufReader, Cursor};

#[test]
fn fastx_reader_streams_records_from_small_bufread_chunks() {
    let input = b">alpha description\r\nACG\r\nTN\r\n@beta comment\nAC\nGT\n+\nII\nII\n>gamma\nA\n";
    let buffered = BufReader::with_capacity(1, Cursor::new(input));
    let mut reader = FastxReader::new(buffered);

    let first = reader.next_record().unwrap().unwrap();
    assert_eq!(first.name, b"alpha");
    assert_eq!(first.comment, b"description");
    assert_eq!(first.sequence, b"ACGTN");
    let second = reader.next_record().unwrap().unwrap();
    assert_eq!(second.name, b"beta");
    assert_eq!(second.comment, b"comment");
    assert_eq!(second.sequence, b"ACGT");
    let third = reader.next_record().unwrap().unwrap();
    assert_eq!(third.name, b"gamma");
    assert_eq!(third.comment, b"");
    assert_eq!(third.sequence, b"A");
    assert!(reader.next_record().unwrap().is_none());

    assert_eq!(parse_fastx(input).unwrap(), vec![first, second, third]);
}

#[test]
fn reused_fastx_record_buffers_match_fresh_records() {
    let input = b">alpha description\r\nACG\r\nTN\r\n@beta comment\nAC\nGT\n+\nII\nII\n>gamma\nA\n";
    let expected = parse_fastx(input).unwrap();
    let mut reader = FastxReader::new(Cursor::new(input));
    let mut record = FastxRecord {
        name: Vec::new(),
        comment: Vec::new(),
        sequence: Vec::new(),
    };
    let mut actual = Vec::new();
    let mut sequence_capacity = 0;
    while reader.next_record_into(&mut record).unwrap() {
        assert!(record.sequence.capacity() >= sequence_capacity);
        sequence_capacity = record.sequence.capacity();
        actual.push(record.clone());
    }
    assert_eq!(actual, expected);
    assert!(!reader.next_record_into(&mut record).unwrap());
}
