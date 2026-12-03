//! Hand-rolled BGZF + BAM binary writer.
//!
//! BAM is BGZF-compressed: a series of standard gzip members, each carrying an
//! extra `BC` subfield with the block size so the stream supports random
//! access. We emit those blocks ourselves (pure-Rust DEFLATE via `flate2`'s
//! `miniz_oxide` backend) and encode the BAM binary records by hand, so the
//! crate needs no `htslib`/`noodles` dependency.
//!
//! Layout produced:
//! `BAM\1` magic → header text → reference dictionary → alignment records,
//! all funnelled through [`BgzfWriter`], terminated by the 28-byte BGZF EOF
//! marker.

use std::io::{self, Write};

use wave_core::align::{AlnHit, ReadAlignment};
use wave_core::cigar::{self, CigarOp};
use wave_core::seq::revcomp;

pub use crate::sam::RefSeq;

// ---------------------------------------------------------------------------
// CRC32 (IEEE) — table built at compile time, no external dependency.
// ---------------------------------------------------------------------------

const fn crc32_table() -> [u32; 256] {
    let mut table = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
            k += 1;
        }
        table[i] = c;
        i += 1;
    }
    table
}
static CRC32_TABLE: [u32; 256] = crc32_table();

fn crc32(data: &[u8]) -> u32 {
    let mut crc = 0xffff_ffffu32;
    for &b in data {
        crc = CRC32_TABLE[((crc ^ b as u32) & 0xff) as usize] ^ (crc >> 8);
    }
    !crc
}

// ---------------------------------------------------------------------------
// BGZF writer
// ---------------------------------------------------------------------------

/// Max uncompressed payload per BGZF block (htslib default, guarantees the
/// compressed block stays under the 64 KiB BSIZE limit even when incompressible).
const BGZF_CHUNK: usize = 0xff00;

/// The canonical 28-byte empty BGZF block that marks end-of-file.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn write_bgzf_block<W: Write>(w: &mut W, chunk: &[u8]) -> io::Result<()> {
    use flate2::write::DeflateEncoder;
    use flate2::Compression;

    let mut enc = DeflateEncoder::new(Vec::new(), Compression::new(6));
    enc.write_all(chunk)?;
    let cdata = enc.finish()?;

    let block_size = 18 + cdata.len() + 8;
    debug_assert!(block_size <= 0x1_0000, "BGZF block exceeds 64 KiB");
    let bsize = (block_size - 1) as u16;

    // gzip header with FEXTRA carrying the BGZF "BC" subfield.
    w.write_all(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff])?;
    w.write_all(&6u16.to_le_bytes())?; // XLEN
    w.write_all(&[b'B', b'C'])?;
    w.write_all(&2u16.to_le_bytes())?; // SLEN
    w.write_all(&bsize.to_le_bytes())?;
    w.write_all(&cdata)?;
    w.write_all(&crc32(chunk).to_le_bytes())?;
    w.write_all(&(chunk.len() as u32).to_le_bytes())?; // ISIZE
    Ok(())
}

/// A `Write` sink that frames bytes into BGZF blocks. Call [`BgzfWriter::finish`]
/// to flush the tail block and append the EOF marker.
pub struct BgzfWriter<W: Write> {
    inner: W,
    buf: Vec<u8>,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(inner: W) -> Self {
        Self { inner, buf: Vec::with_capacity(BGZF_CHUNK) }
    }

    fn flush_full(&mut self) -> io::Result<()> {
        while self.buf.len() >= BGZF_CHUNK {
            let chunk: Vec<u8> = self.buf.drain(..BGZF_CHUNK).collect();
            write_bgzf_block(&mut self.inner, &chunk)?;
        }
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<W> {
        if !self.buf.is_empty() {
            let chunk = std::mem::take(&mut self.buf);
            write_bgzf_block(&mut self.inner, &chunk)?;
        }
        self.inner.write_all(&BGZF_EOF)?;
        self.inner.flush()?;
        Ok(self.inner)
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.buf.extend_from_slice(data);
        self.flush_full()?;
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// BAM encoding helpers
// ---------------------------------------------------------------------------

pub(crate) fn cigar_code(op: u8) -> u32 {
    match op {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        b'X' => 8,
        _ => 0,
    }
}

pub(crate) fn seq_nibble(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'=' => 0,
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15, // 'N' and anything unrecognised
    }
}

/// BAI binning scheme (`reg2bin` from the SAM spec).
pub(crate) fn reg2bin(beg: i32, end: i32) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        // ((1 << 3) - 1) / 7 in the SAM specification's reg2bin, i.e. 1
        return (1 + (beg >> 26)) as u16;
    }
    0
}

const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_SECONDARY: u16 = 0x100;

/// Streaming BAM writer over a [`BgzfWriter`].
pub struct BamWriter<W: Write> {
    bgzf: BgzfWriter<W>,
    eqx: bool,
}

impl<W: Write> BamWriter<W> {
    /// Create a writer and emit the BAM magic, header text, and reference
    /// dictionary. `header_text` is the SAM-format header (see
    /// [`crate::sam::write_header`]).
    pub fn new(inner: W, refs: &[RefSeq], header_text: &str, eqx: bool) -> io::Result<Self> {
        let mut bgzf = BgzfWriter::new(inner);
        bgzf.write_all(b"BAM\x01")?;
        let text = header_text.as_bytes();
        bgzf.write_all(&(text.len() as i32).to_le_bytes())?;
        bgzf.write_all(text)?;
        bgzf.write_all(&(refs.len() as i32).to_le_bytes())?;
        for r in refs {
            let name = r.name.as_bytes();
            bgzf.write_all(&((name.len() + 1) as i32).to_le_bytes())?;
            bgzf.write_all(name)?;
            bgzf.write_all(&[0u8])?;
            bgzf.write_all(&(r.len as i32).to_le_bytes())?;
        }
        Ok(Self { bgzf, eqx })
    }

    fn cigar_for(&self, cig: &[CigarOp]) -> Vec<CigarOp> {
        if self.eqx {
            cig.to_vec()
        } else {
            cigar::to_m(cig)
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn write_record(
        &mut self,
        qname: &str,
        refid: i32,
        pos: i32,
        mapq: u8,
        flag: u16,
        cigar: &[CigarOp],
        seq: &[u8],         // reference-oriented bases ("" allowed -> l_seq 0)
        qual_phred: &[u8],  // reference-oriented Phred scores, len == seq.len()
        tags: bool,
        nm: i32,
        as_score: i32,
    ) -> io::Result<()> {
        let qbytes = qname.as_bytes();
        let l_read_name = qbytes.len() + 1; // includes NUL
        let n_cigar = cigar.len();
        let l_seq = seq.len();

        let mut body: Vec<u8> = Vec::with_capacity(32 + l_read_name + 4 * n_cigar + l_seq);
        body.extend_from_slice(&refid.to_le_bytes());
        body.extend_from_slice(&pos.to_le_bytes());
        body.push(l_read_name as u8);
        body.push(mapq);
        let bin = if pos < 0 {
            4680
        } else {
            let end = pos + cigar::ref_len(cigar) as i32;
            reg2bin(pos, end.max(pos + 1))
        };
        body.extend_from_slice(&bin.to_le_bytes());
        body.extend_from_slice(&(n_cigar as u16).to_le_bytes());
        body.extend_from_slice(&flag.to_le_bytes());
        body.extend_from_slice(&(l_seq as i32).to_le_bytes());
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_refID
        body.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
        body.extend_from_slice(&0i32.to_le_bytes()); // tlen
        body.extend_from_slice(qbytes);
        body.push(0); // NUL terminator
        for c in cigar {
            let enc = (c.len << 4) | cigar_code(c.op);
            body.extend_from_slice(&enc.to_le_bytes());
        }
        // 4-bit packed sequence, high nibble first.
        let mut i = 0;
        while i < l_seq {
            let hi = seq_nibble(seq[i]);
            let lo = if i + 1 < l_seq { seq_nibble(seq[i + 1]) } else { 0 };
            body.push((hi << 4) | lo);
            i += 2;
        }
        // Qualities (raw Phred; 0xff means "unavailable").
        body.extend_from_slice(qual_phred);
        if tags {
            body.extend_from_slice(b"NMi");
            body.extend_from_slice(&nm.to_le_bytes());
            body.extend_from_slice(b"ASi");
            body.extend_from_slice(&as_score.to_le_bytes());
        }

        self.bgzf.write_all(&(body.len() as i32).to_le_bytes())?;
        self.bgzf.write_all(&body)?;
        Ok(())
    }

    /// Write pre-encoded BAM records (each already prefixed with its
    /// `block_size`), e.g. produced in worker threads by [`crate::rec`].
    pub fn write_raw(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.bgzf.write_all(bytes)
    }

    /// Encode all records for one read.
    pub fn write_read(
        &mut self,
        qname: &str,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: Option<&Vec<u8>>,
        _refs: &[RefSeq],
    ) -> io::Result<()> {
        match (aln.mapped, &aln.primary) {
            (true, Some(primary)) => {
                self.write_aligned(qname, primary, seq, qual, true)?;
                for sec in &aln.secondaries {
                    // Secondary records elide SEQ/QUAL (l_seq = 0), as samtools does.
                    self.write_aligned(qname, sec, seq, qual, false)?;
                }
                Ok(())
            }
            _ => {
                // Unmapped: refID/pos -1, forward-oriented SEQ/QUAL, no CIGAR.
                let qp = phred(qual, seq.len(), false);
                self.write_record(
                    qname,
                    -1,
                    -1,
                    0,
                    FLAG_UNMAPPED,
                    &[],
                    seq,
                    &qp,
                    false,
                    0,
                    0,
                )
            }
        }
    }

    fn write_aligned(
        &mut self,
        qname: &str,
        hit: &AlnHit,
        seq: &[u8],
        qual: Option<&Vec<u8>>,
        write_seq: bool,
    ) -> io::Result<()> {
        let mut flag = 0u16;
        if hit.strand_rc {
            flag |= FLAG_REVERSE;
        }
        if hit.secondary {
            flag |= FLAG_SECONDARY;
        }
        let cig = self.cigar_for(&hit.cigar);

        let (seq_oriented, qual_oriented): (Vec<u8>, Vec<u8>) = if !write_seq {
            (Vec::new(), Vec::new())
        } else if hit.strand_rc {
            (revcomp(seq), phred(qual, seq.len(), true))
        } else {
            (seq.to_vec(), phred(qual, seq.len(), false))
        };

        self.write_record(
            qname,
            hit.contig as i32,
            hit.pos as i32,
            hit.mapq,
            flag,
            &cig,
            &seq_oriented,
            &qual_oriented,
            true,
            hit.nm as i32,
            hit.score,
        )
    }

    /// Flush the final block and write the BGZF EOF marker.
    pub fn finish(self) -> io::Result<W> {
        self.bgzf.finish()
    }
}

/// Convert FASTQ ASCII qualities to raw Phred scores (BAM stores Phred, not
/// `+33`). Returns `0xff`-filled bytes when no qualities are present. When
/// `reverse` is set the per-base order is reversed (reverse-strand records).
fn phred(qual: Option<&Vec<u8>>, len: usize, reverse: bool) -> Vec<u8> {
    match qual {
        Some(q) if !q.is_empty() => {
            let mut v: Vec<u8> = q.iter().map(|&c| c.saturating_sub(33)).collect();
            if reverse {
                v.reverse();
            }
            v
        }
        _ => vec![0xff; len],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;
    use wave_core::cigar::CigarOp;

    fn refs() -> Vec<RefSeq> {
        vec![
            RefSeq { name: "chr1".into(), len: 1000 },
            RefSeq { name: "chr2".into(), len: 500 },
        ]
    }

    /// Decompress a BGZF stream back to raw BAM bytes.
    fn inflate(bgzf: &[u8]) -> Vec<u8> {
        let mut dec = MultiGzDecoder::new(bgzf);
        let mut out = Vec::new();
        dec.read_to_end(&mut out).unwrap();
        out
    }

    struct Reader<'a> {
        b: &'a [u8],
        p: usize,
    }
    impl<'a> Reader<'a> {
        fn i32(&mut self) -> i32 {
            let v = i32::from_le_bytes(self.b[self.p..self.p + 4].try_into().unwrap());
            self.p += 4;
            v
        }
        fn u32(&mut self) -> u32 {
            let v = u32::from_le_bytes(self.b[self.p..self.p + 4].try_into().unwrap());
            self.p += 4;
            v
        }
        fn u16(&mut self) -> u16 {
            let v = u16::from_le_bytes(self.b[self.p..self.p + 2].try_into().unwrap());
            self.p += 2;
            v
        }
        fn u8(&mut self) -> u8 {
            let v = self.b[self.p];
            self.p += 1;
            v
        }
        fn take(&mut self, n: usize) -> &'a [u8] {
            let s = &self.b[self.p..self.p + n];
            self.p += n;
            s
        }
    }

    #[test]
    fn bgzf_roundtrips_and_has_eof() {
        let mut out = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut out);
            w.write_all(b"hello world, this is a bgzf test payload").unwrap();
            w.finish().unwrap();
        }
        // EOF marker present at the tail.
        assert!(out.ends_with(&BGZF_EOF));
        let raw = inflate(&out);
        assert_eq!(&raw, b"hello world, this is a bgzf test payload");
    }

    #[test]
    fn bam_header_and_record_parse() {
        let mut out = Vec::new();
        let refs = refs();
        let header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n";
        {
            let mut w = BamWriter::new(&mut out, &refs, header, false).unwrap();
            let aln = ReadAlignment {
                mapped: true,
                primary: Some(AlnHit {
                    contig: 1,
                    pos: 99,
                    strand_rc: false,
                    mapq: 60,
                    cigar: vec![CigarOp::new(b'=', 5)],
                    nm: 1,
                    score: 7,
                    cost: 0,
                    secondary: false,
                }),
                secondaries: vec![],
            };
            w.write_read("readA", &aln, b"ACGTA", Some(&b"IIIII".to_vec()), &refs)
                .unwrap();
            w.finish().unwrap();
        }
        let raw = inflate(&out);
        let mut r = Reader { b: &raw, p: 0 };
        assert_eq!(r.take(4), b"BAM\x01");
        let l_text = r.i32() as usize;
        let _text = r.take(l_text);
        let n_ref = r.i32();
        assert_eq!(n_ref, 2);
        for expect in ["chr1", "chr2"] {
            let l_name = r.i32() as usize;
            let name = r.take(l_name);
            assert_eq!(&name[..l_name - 1], expect.as_bytes());
            assert_eq!(name[l_name - 1], 0); // NUL
            let _l_ref = r.i32();
        }
        // One alignment record.
        let block_size = r.i32() as usize;
        let end = r.p + block_size;
        let refid = r.i32();
        let pos = r.i32();
        let l_read_name = r.u8() as usize;
        let mapq = r.u8();
        let _bin = r.u16();
        let n_cigar = r.u16() as usize;
        let flag = r.u16();
        let l_seq = r.i32() as usize;
        let _next_refid = r.i32();
        let _next_pos = r.i32();
        let _tlen = r.i32();
        let name = r.take(l_read_name);
        assert_eq!(&name[..l_read_name - 1], b"readA");
        assert_eq!(refid, 1);
        assert_eq!(pos, 99);
        assert_eq!(mapq, 60);
        assert_eq!(flag, 0);
        assert_eq!(n_cigar, 1);
        let cig = r.u32();
        assert_eq!(cig >> 4, 5); // length 5
        assert_eq!(cig & 0xf, 0); // 'M' (to_m collapsed '=')
        assert_eq!(l_seq, 5);
        let packed = r.take((l_seq + 1) / 2);
        // ACGTA -> nibbles 1,2,4,8,1 -> bytes 0x12 0x48 0x10
        assert_eq!(packed, &[0x12, 0x48, 0x10]);
        let qual = r.take(l_seq);
        assert_eq!(qual, &[40, 40, 40, 40, 40]); // 'I'(73) - 33
        // Tags: NM:i:1, AS:i:7
        let mut saw_nm = false;
        let mut saw_as = false;
        while r.p < end {
            let tag = [r.u8(), r.u8()];
            let ty = r.u8();
            assert_eq!(ty, b'i');
            let val = r.i32();
            if &tag == b"NM" {
                assert_eq!(val, 1);
                saw_nm = true;
            } else if &tag == b"AS" {
                assert_eq!(val, 7);
                saw_as = true;
            }
        }
        assert!(saw_nm && saw_as);
    }

    #[test]
    fn reverse_strand_seq_is_revcomp() {
        let mut out = Vec::new();
        let refs = refs();
        let header = "@HD\tVN:1.6\n";
        {
            let mut w = BamWriter::new(&mut out, &refs, header, false).unwrap();
            let aln = ReadAlignment {
                mapped: true,
                primary: Some(AlnHit {
                    contig: 0,
                    pos: 0,
                    strand_rc: true,
                    mapq: 30,
                    cigar: vec![CigarOp::new(b'=', 4)],
                    nm: 0,
                    score: 8,
                    cost: 0,
                    secondary: false,
                }),
                secondaries: vec![],
            };
            // forward AAAC -> revcomp GTTT
            w.write_read("r", &aln, b"AAAC", Some(&b"2345".to_vec()), &refs)
                .unwrap();
            w.finish().unwrap();
        }
        let raw = inflate(&out);
        let mut r = Reader { b: &raw, p: 0 };
        assert_eq!(r.take(4), b"BAM\x01");
        let l_text = r.i32() as usize;
        r.take(l_text);
        let n_ref = r.i32();
        for _ in 0..n_ref {
            let l_name = r.i32() as usize;
            r.take(l_name);
            r.i32();
        }
        let _block = r.i32();
        let _refid = r.i32();
        let _pos = r.i32();
        let l_read_name = r.u8() as usize;
        let _mapq = r.u8();
        let _bin = r.u16();
        let _n_cigar = r.u16();
        let _flag = r.u16();
        let l_seq = r.i32() as usize;
        r.i32();
        r.i32();
        r.i32();
        r.take(l_read_name);
        r.u32(); // cigar
        let packed = r.take((l_seq + 1) / 2);
        // GTTT -> nibbles 4,8,8,8 -> 0x48 0x88
        assert_eq!(packed, &[0x48, 0x88]);
        let qual = r.take(l_seq);
        // forward qual 2345 (ascii) -> phred -1,2,3,4 reversed -> 4,3,2,-1? careful:
        // '2'=50-33=17, '3'=18, '4'=19, '5'=20; forward [17,18,19,20] reversed [20,19,18,17]
        assert_eq!(qual, &[20, 19, 18, 17]);
    }
}
