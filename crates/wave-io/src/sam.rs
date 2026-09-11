//! SAM text output.
//!
//! Emits a spec-compliant SAM stream: an `@HD`/`@SQ`/`@PG` header followed by
//! one alignment line per reported hit. Reverse-strand records are written
//! reference-oriented (SEQ reverse-complemented, QUAL reversed) as required by
//! the SAM specification.

use std::io::{self, Write};

use wave_core::align::{AlnHit, ReadAlignment};
use wave_core::cigar::{self, CigarOp};
use wave_core::seq::revcomp;

/// Minimal reference description needed for the `@SQ` lines and `RNAME` fields.
#[derive(Clone, Debug)]
pub struct RefSeq {
    pub name: String,
    pub len: usize,
}

// SAM FLAG bits we use.
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_REVERSE: u16 = 0x10;
const FLAG_SECONDARY: u16 = 0x100;

/// Write the SAM header. `cl` is the command line recorded in `@PG`.
pub fn write_header<W: Write>(w: &mut W, refs: &[RefSeq], cl: &str) -> io::Result<()> {
    writeln!(w, "@HD\tVN:1.6\tSO:unsorted")?;
    for r in refs {
        writeln!(w, "@SQ\tSN:{}\tLN:{}", r.name, r.len)?;
    }
    writeln!(
        w,
        "@PG\tID:wave\tPN:wave\tVN:{}\tCL:{}",
        env!("CARGO_PKG_VERSION"),
        cl
    )?;
    Ok(())
}

fn cigar_string(cig: &[CigarOp], eqx: bool) -> String {
    if eqx {
        cigar::to_string(cig)
    } else {
        cigar::to_string(&cigar::to_m(cig))
    }
}

fn qual_str(qual: Option<&Vec<u8>>, len: usize, reverse: bool) -> Vec<u8> {
    match qual {
        Some(q) if !q.is_empty() => {
            if reverse {
                let mut v = q.clone();
                v.reverse();
                v
            } else {
                q.clone()
            }
        }
        // No qualities (FASTA input) -> "*".
        _ => {
            let _ = len;
            vec![b'*']
        }
    }
}

/// Write one alignment line.
///
/// `seq`/`qual` are the read as it appears in the input file (forward
/// orientation). For reverse-strand hits the emitted SEQ/QUAL are
/// reverse-complemented/reversed. `primary_seq` controls whether the full
/// sequence is written (primary) or elided as `*` (secondary), matching common
/// tool behaviour.
#[allow(clippy::too_many_arguments)]
fn write_hit<W: Write>(
    w: &mut W,
    qname: &str,
    hit: &AlnHit,
    seq: &[u8],
    qual: Option<&Vec<u8>>,
    refs: &[RefSeq],
    eqx: bool,
    write_seq: bool,
) -> io::Result<()> {
    let mut flag = 0u16;
    if hit.strand_rc {
        flag |= FLAG_REVERSE;
    }
    if hit.secondary {
        flag |= FLAG_SECONDARY;
    }
    let rname = &refs[hit.contig].name;
    let pos1 = hit.pos + 1; // SAM is 1-based.
    let cig = cigar_string(&hit.cigar, eqx);

    let (seq_field, qual_field): (Vec<u8>, Vec<u8>) = if !write_seq {
        (vec![b'*'], vec![b'*'])
    } else if hit.strand_rc {
        (revcomp(seq), qual_str(qual, seq.len(), true))
    } else {
        (seq.to_vec(), qual_str(qual, seq.len(), false))
    };

    w.write_all(qname.as_bytes())?;
    write!(
        w,
        "\t{}\t{}\t{}\t{}\t{}\t*\t0\t0\t",
        flag, rname, pos1, hit.mapq, cig
    )?;
    w.write_all(&seq_field)?;
    w.write_all(b"\t")?;
    w.write_all(&qual_field)?;
    // Optional tags: edit distance and alignment score.
    write!(w, "\tNM:i:{}\tAS:i:{}", hit.nm, hit.score)?;
    w.write_all(b"\n")?;
    Ok(())
}

/// Write all lines for one read (primary + any secondaries, or a single
/// unmapped record).
pub fn write_read<W: Write>(
    w: &mut W,
    qname: &str,
    aln: &ReadAlignment,
    seq: &[u8],
    qual: Option<&Vec<u8>>,
    refs: &[RefSeq],
    eqx: bool,
) -> io::Result<()> {
    match (aln.mapped, &aln.primary) {
        (true, Some(primary)) => {
            write_hit(w, qname, primary, seq, qual, refs, eqx, true)?;
            for sec in &aln.secondaries {
                write_hit(w, qname, sec, seq, qual, refs, eqx, false)?;
            }
            Ok(())
        }
        _ => {
            // Unmapped: FLAG 0x4, RNAME *, POS 0, MAPQ 0, CIGAR *.
            w.write_all(qname.as_bytes())?;
            write!(w, "\t{}\t*\t0\t0\t*\t*\t0\t0\t", FLAG_UNMAPPED)?;
            w.write_all(seq)?;
            w.write_all(b"\t")?;
            w.write_all(&qual_str(qual, seq.len(), false))?;
            w.write_all(b"\n")?;
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::cigar::CigarOp;

    fn refs() -> Vec<RefSeq> {
        vec![
            RefSeq { name: "chr1".into(), len: 1000 },
            RefSeq { name: "chr2".into(), len: 500 },
        ]
    }

    #[test]
    fn header_has_sq_per_contig() {
        let mut out = Vec::new();
        write_header(&mut out, &refs(), "wave align").unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("@HD\tVN:1.6"));
        assert!(s.contains("@SQ\tSN:chr1\tLN:1000"));
        assert!(s.contains("@SQ\tSN:chr2\tLN:500"));
        assert!(s.contains("@PG\tID:wave"));
    }

    #[test]
    fn forward_record_fields() {
        let mut out = Vec::new();
        let aln = ReadAlignment {
            mapped: true,
            primary: Some(AlnHit {
                contig: 0,
                pos: 99, // 0-based -> POS 100
                strand_rc: false,
                mapq: 60,
                cigar: vec![CigarOp::new(b'=', 5)],
                nm: 0,
                score: 10,
                cost: 0,
                secondary: false,
            }),
            secondaries: vec![],
        };
        write_read(&mut out, "r1", &aln, b"ACGTA", Some(&b"IIIII".to_vec()), &refs(), false).unwrap();
        let s = String::from_utf8(out).unwrap();
        let cols: Vec<&str> = s.trim().split('\t').collect();
        assert_eq!(cols[0], "r1");
        assert_eq!(cols[1], "0"); // flag forward
        assert_eq!(cols[2], "chr1");
        assert_eq!(cols[3], "100");
        assert_eq!(cols[4], "60");
        assert_eq!(cols[5], "5M"); // to_m collapses '=' to M
        assert_eq!(cols[9], "ACGTA");
        assert_eq!(cols[10], "IIIII");
        assert!(s.contains("NM:i:0"));
        assert!(s.contains("AS:i:10"));
    }

    #[test]
    fn reverse_record_is_reference_oriented() {
        let mut out = Vec::new();
        let aln = ReadAlignment {
            mapped: true,
            primary: Some(AlnHit {
                contig: 1,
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
        // forward read AAAC -> revcomp GTTT; qual 1234 -> reversed 4321
        write_read(&mut out, "r2", &aln, b"AAAC", Some(&b"1234".to_vec()), &refs(), false).unwrap();
        let s = String::from_utf8(out).unwrap();
        let cols: Vec<&str> = s.trim().split('\t').collect();
        assert_eq!(cols[1], "16"); // 0x10 reverse
        assert_eq!(cols[2], "chr2");
        assert_eq!(cols[9], "GTTT");
        assert_eq!(cols[10], "4321");
    }

    #[test]
    fn unmapped_record() {
        let mut out = Vec::new();
        let aln = ReadAlignment { mapped: false, primary: None, secondaries: vec![] };
        write_read(&mut out, "r3", &aln, b"ACGT", None, &refs(), false).unwrap();
        let s = String::from_utf8(out).unwrap();
        let cols: Vec<&str> = s.trim().split('\t').collect();
        assert_eq!(cols[1], "4"); // unmapped
        assert_eq!(cols[2], "*");
        assert_eq!(cols[3], "0");
        assert_eq!(cols[5], "*");
        assert_eq!(cols[9], "ACGT");
        assert_eq!(cols[10], "*"); // no qual from FASTA
    }

    #[test]
    fn secondary_seq_elided() {
        let mut out = Vec::new();
        let aln = ReadAlignment {
            mapped: true,
            primary: Some(AlnHit {
                contig: 0, pos: 10, strand_rc: false, mapq: 20,
                cigar: vec![CigarOp::new(b'=', 4)], nm: 0, score: 8, cost: 0, secondary: false,
            }),
            secondaries: vec![AlnHit {
                contig: 0, pos: 200, strand_rc: false, mapq: 0,
                cigar: vec![CigarOp::new(b'=', 4)], nm: 0, score: 8, cost: 0, secondary: true,
            }],
        };
        write_read(&mut out, "r4", &aln, b"ACGT", Some(&b"IIII".to_vec()), &refs(), false).unwrap();
        let lines: Vec<&str> = s_lines(&out);
        assert_eq!(lines.len(), 2);
        let sec: Vec<&str> = lines[1].split('\t').collect();
        assert_eq!(sec[1], "256"); // secondary flag
        assert_eq!(sec[9], "*"); // SEQ elided
        assert_eq!(sec[10], "*"); // QUAL elided
    }

    fn s_lines(out: &[u8]) -> Vec<&str> {
        std::str::from_utf8(out).unwrap().trim().split('\n').collect()
    }
}
