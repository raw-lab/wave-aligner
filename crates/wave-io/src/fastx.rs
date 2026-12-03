//! Streaming FASTA / FASTQ reader.
//!
//! Auto-detects gzip (magic `1f 8b`) and transparently inflates with the
//! pure-Rust `flate2` backend, then auto-detects FASTA (`>`) vs FASTQ (`@`).
//! Records are yielded one at a time so arbitrarily large files stream in
//! constant memory.

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

/// A sequence record. `qual` is present only for FASTQ.
#[derive(Clone, Debug)]
pub struct Record {
    pub id: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

impl Record {
    /// The read name without any description after the first whitespace.
    pub fn name(&self) -> &str {
        self.id.split_ascii_whitespace().next().unwrap_or(&self.id)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Format {
    Fasta,
    Fastq,
}

pub struct FastxReader {
    inner: BufReader<Box<dyn Read>>,
    format: Format,
    /// One-line lookahead buffer (the next header line for FASTA).
    pending: Option<String>,
    line: String,
}

/// Open a file, transparently inflating gzip (detected by its magic bytes).
pub fn open_maybe_gz(path: &Path) -> io::Result<Box<dyn Read>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    // Re-create a reader positioned at the start: chain the bytes we peeked back
    // in front of the file.
    use std::io::Seek;
    f.seek(io::SeekFrom::Start(0))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(MultiGzDecoder::new(f)))
    } else {
        Ok(Box::new(f))
    }
}

impl FastxReader {
    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let reader = open_maybe_gz(path.as_ref())?;
        Self::from_reader(Box::new(reader))
    }

    pub fn from_reader(reader: Box<dyn Read>) -> io::Result<Self> {
        let mut inner = BufReader::with_capacity(1 << 16, reader);
        // Find the first non-empty line to detect format.
        let mut first = String::new();
        loop {
            first.clear();
            let n = inner.read_line(&mut first)?;
            if n == 0 {
                // empty file — default to FASTA, will simply yield nothing
                return Ok(FastxReader { inner, format: Format::Fasta, pending: None, line: String::new() });
            }
            if !first.trim().is_empty() {
                break;
            }
        }
        let format = match first.as_bytes()[0] {
            b'>' => Format::Fasta,
            b'@' => Format::Fastq,
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("not FASTA/FASTQ (first char {:?})", other as char),
                ))
            }
        };
        let pending = Some(first.trim_end().to_string());
        Ok(FastxReader { inner, format, pending, line: String::new() })
    }

    fn read_line_trim(&mut self) -> io::Result<Option<String>> {
        self.line.clear();
        let n = self.inner.read_line(&mut self.line)?;
        if n == 0 {
            Ok(None)
        } else {
            Ok(Some(self.line.trim_end().to_string()))
        }
    }

    fn next_fasta(&mut self) -> io::Result<Option<Record>> {
        let header = match self.pending.take() {
            Some(h) => h,
            None => match self.read_line_trim()? {
                Some(h) if !h.is_empty() => h,
                _ => return Ok(None),
            },
        };
        if !header.starts_with('>') {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "expected FASTA header"));
        }
        let id = header[1..].to_string();
        let mut seq = Vec::new();
        loop {
            match self.read_line_trim()? {
                None => break,
                Some(l) if l.starts_with('>') => {
                    self.pending = Some(l);
                    break;
                }
                Some(l) => seq.extend_from_slice(l.as_bytes()),
            }
        }
        Ok(Some(Record { id, seq, qual: None }))
    }

    fn next_fastq(&mut self) -> io::Result<Option<Record>> {
        let header = match self.pending.take() {
            Some(h) => h,
            None => match self.read_line_trim()? {
                Some(h) if !h.is_empty() => h,
                _ => return Ok(None),
            },
        };
        if !header.starts_with('@') {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "expected FASTQ header"));
        }
        let id = header[1..].to_string();
        let seq = self
            .read_line_trim()?
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "FASTQ truncated (seq)"))?;
        let plus = self
            .read_line_trim()?
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "FASTQ truncated (+)"))?;
        if !plus.starts_with('+') {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "malformed FASTQ separator"));
        }
        let qual = self
            .read_line_trim()?
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "FASTQ truncated (qual)"))?;
        if qual.len() != seq.len() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "FASTQ qual/seq length mismatch"));
        }
        Ok(Some(Record { id, seq: seq.into_bytes(), qual: Some(qual.into_bytes()) }))
    }
}

impl Iterator for FastxReader {
    type Item = io::Result<Record>;
    fn next(&mut self) -> Option<Self::Item> {
        let r = match self.format {
            Format::Fasta => self.next_fasta(),
            Format::Fastq => self.next_fastq(),
        };
        match r {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// Read every record into memory (convenience for references / small inputs).
pub fn read_all<P: AsRef<Path>>(path: P) -> io::Result<Vec<Record>> {
    FastxReader::from_path(path)?.collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn parses_multiline_fasta() {
        let data = b">seq1 desc here\nACGT\nACGT\n>seq2\nTTTT\n";
        let recs: Vec<Record> = FastxReader::from_reader(Box::new(Cursor::new(&data[..])))
            .unwrap()
            .map(|r| r.unwrap())
            .collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].name(), "seq1");
        assert_eq!(recs[0].seq, b"ACGTACGT");
        assert_eq!(recs[1].seq, b"TTTT");
        assert!(recs[0].qual.is_none());
    }

    #[test]
    fn parses_fastq() {
        let data = b"@r1\nACGTA\n+\nIIIII\n@r2\nTTGGC\n+\n!!!!!\n";
        let recs: Vec<Record> = FastxReader::from_reader(Box::new(Cursor::new(&data[..])))
            .unwrap()
            .map(|r| r.unwrap())
            .collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].seq, b"ACGTA");
        assert_eq!(recs[0].qual.as_deref(), Some(&b"IIIII"[..]));
        assert_eq!(recs[1].name(), "r2");
    }

    #[test]
    fn rejects_length_mismatch() {
        let data = b"@r1\nACGTA\n+\nIII\n";
        let mut it = FastxReader::from_reader(Box::new(Cursor::new(&data[..]))).unwrap();
        assert!(it.next().unwrap().is_err());
    }
}
