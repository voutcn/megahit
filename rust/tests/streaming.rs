use megahit::sequence::{FastxReader, parse_fastx};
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
