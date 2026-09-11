//! Feature counting.
//!
//! Two modes, both fed by the primary alignment of each mapped read:
//! - **contig-level** (always available): a tally of primary alignments per
//!   reference sequence, written as a two-column TSV.
//! - **interval-level** (optional): when a GFF3 or BED annotation is supplied,
//!   each read is assigned to every feature its aligned span overlaps. Overlap
//!   resolution is interval-tree free (features are sorted per contig and
//!   scanned), which is adequate for the modest feature counts typical of
//!   microbial / viral references.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};
use std::path::Path;

use wave_core::align::ReadAlignment;
use wave_core::cigar;

use crate::sam::RefSeq;

/// Per-contig primary-alignment counter.
#[derive(Clone, Debug, Default)]
pub struct ContigCounts {
    counts: HashMap<usize, u64>,
    assigned: u64,
    unmapped: u64,
}

impl ContigCounts {
    pub fn new() -> Self {
        Self::default()
    }

    /// Tally one read by its primary placement.
    pub fn add(&mut self, aln: &ReadAlignment) {
        match (aln.mapped, &aln.primary) {
            (true, Some(p)) => {
                *self.counts.entry(p.contig).or_insert(0) += 1;
                self.assigned += 1;
            }
            _ => self.unmapped += 1,
        }
    }

    pub fn assigned(&self) -> u64 {
        self.assigned
    }
    pub fn unmapped(&self) -> u64 {
        self.unmapped
    }

    /// Write a `contig\tcount` TSV (header line, then one row per reference in
    /// dictionary order, then a trailing `__unmapped` row).
    pub fn write_tsv<W: Write>(&self, w: &mut W, refs: &[RefSeq]) -> io::Result<()> {
        writeln!(w, "contig\tcount")?;
        for (i, r) in refs.iter().enumerate() {
            writeln!(w, "{}\t{}", r.name, self.counts.get(&i).copied().unwrap_or(0))?;
        }
        writeln!(w, "__unmapped\t{}", self.unmapped)?;
        Ok(())
    }
}

/// A named annotation interval. `start`/`end` are 0-based half-open in
/// reference coordinates.
#[derive(Clone, Debug)]
pub struct Feature {
    pub contig: String,
    pub start: usize,
    pub end: usize,
    pub id: String,
}

/// Parse a BED file (0-based, half-open). Uses columns 1–3 and, if present,
/// column 4 as the feature name.
pub fn parse_bed<P: AsRef<Path>>(path: P) -> io::Result<Vec<Feature>> {
    let f = std::fs::File::open(path)?;
    let mut out = Vec::new();
    for line in io::BufReader::new(f).lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") || line.starts_with("browser") {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let start: usize = cols[1].parse().map_err(invalid)?;
        let end: usize = cols[2].parse().map_err(invalid)?;
        let id = cols
            .get(3)
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("{}:{}-{}", cols[0], start, end));
        out.push(Feature { contig: cols[0].to_string(), start, end, id });
    }
    Ok(out)
}

/// Parse a GFF3 file (1-based, inclusive — converted to 0-based half-open).
/// The feature `id` is taken from the `ID=` attribute, else `Name=`, else a
/// positional fallback. The feature `type` (column 3) is not filtered here;
/// callers wanting only e.g. `gene` rows should pre-filter.
pub fn parse_gff3<P: AsRef<Path>>(path: P) -> io::Result<Vec<Feature>> {
    let f = std::fs::File::open(path)?;
    let mut out = Vec::new();
    for line in io::BufReader::new(f).lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 9 {
            continue;
        }
        let start1: usize = cols[3].parse().map_err(invalid)?;
        let end1: usize = cols[4].parse().map_err(invalid)?;
        if start1 == 0 || end1 < start1 {
            continue;
        }
        let attrs = cols[8];
        let id = attr(attrs, "ID")
            .or_else(|| attr(attrs, "Name"))
            .unwrap_or_else(|| format!("{}:{}-{}", cols[0], start1, end1));
        out.push(Feature {
            contig: cols[0].to_string(),
            start: start1 - 1, // 1-based inclusive -> 0-based half-open
            end: end1,
            id,
        });
    }
    Ok(out)
}

fn attr(attrs: &str, key: &str) -> Option<String> {
    for kv in attrs.split(';') {
        let kv = kv.trim();
        if let Some(rest) = kv.strip_prefix(key) {
            if let Some(v) = rest.strip_prefix('=') {
                return Some(v.to_string());
            }
        }
    }
    None
}

fn invalid<E: std::fmt::Display>(e: E) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

/// Interval-level counter. Features are grouped by contig name and sorted by
/// start for an efficient overlap scan.
pub struct FeatureCounts {
    by_contig: HashMap<String, Vec<usize>>, // contig -> feature indices (start-sorted)
    features: Vec<Feature>,
    counts: Vec<u64>,
    ambiguous: u64,
    no_feature: u64,
}

impl FeatureCounts {
    pub fn new(mut features: Vec<Feature>) -> Self {
        let mut by_contig: HashMap<String, Vec<usize>> = HashMap::new();
        // Stable index order, then sort each contig's list by start.
        for (i, f) in features.iter().enumerate() {
            by_contig.entry(f.contig.clone()).or_default().push(i);
        }
        for idxs in by_contig.values_mut() {
            idxs.sort_by_key(|&i| features[i].start);
        }
        let n = features.len();
        features.shrink_to_fit();
        Self {
            by_contig,
            features,
            counts: vec![0; n],
            ambiguous: 0,
            no_feature: 0,
        }
    }

    /// Assign one read to all features its primary aligned span overlaps.
    /// A read overlapping multiple features increments each (union mode) and is
    /// also tracked in the `ambiguous` tally; a read overlapping none is counted
    /// as `no_feature`.
    pub fn add(&mut self, aln: &ReadAlignment, refs: &[RefSeq]) {
        let p = match (aln.mapped, &aln.primary) {
            (true, Some(p)) => p,
            _ => {
                self.no_feature += 1;
                return;
            }
        };
        let rstart = p.pos;
        let rend = p.pos + cigar::ref_len(&p.cigar);
        let cname = &refs[p.contig].name;
        let mut hits = 0u64;
        if let Some(idxs) = self.by_contig.get(cname) {
            for &i in idxs {
                let f = &self.features[i];
                if f.start >= rend {
                    break; // sorted by start; no further overlap possible
                }
                if rstart < f.end && f.start < rend {
                    self.counts[i] += 1;
                    hits += 1;
                }
            }
        }
        match hits {
            0 => self.no_feature += 1,
            1 => {}
            _ => self.ambiguous += 1,
        }
    }

    /// Write a `feature\tcount` TSV plus trailing summary rows.
    pub fn write_tsv<W: Write>(&self, w: &mut W) -> io::Result<()> {
        writeln!(w, "feature\tcount")?;
        for (f, c) in self.features.iter().zip(&self.counts) {
            writeln!(w, "{}\t{}", f.id, c)?;
        }
        writeln!(w, "__no_feature\t{}", self.no_feature)?;
        writeln!(w, "__ambiguous\t{}", self.ambiguous)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::align::AlnHit;
    use wave_core::cigar::CigarOp;

    fn refs() -> Vec<RefSeq> {
        vec![
            RefSeq { name: "chr1".into(), len: 1000 },
            RefSeq { name: "chr2".into(), len: 500 },
        ]
    }

    fn mapped(contig: usize, pos: usize, len: u32) -> ReadAlignment {
        ReadAlignment {
            mapped: true,
            primary: Some(AlnHit {
                contig,
                pos,
                strand_rc: false,
                mapq: 60,
                cigar: vec![CigarOp::new(b'=', len)],
                nm: 0,
                score: len as i32 * 2,
                cost: 0,
                secondary: false,
            }),
            secondaries: vec![],
        }
    }

    #[test]
    fn contig_counts_tally() {
        let mut c = ContigCounts::new();
        c.add(&mapped(0, 10, 50));
        c.add(&mapped(0, 80, 50));
        c.add(&mapped(1, 5, 50));
        c.add(&ReadAlignment { mapped: false, primary: None, secondaries: vec![] });
        let mut out = Vec::new();
        c.write_tsv(&mut out, &refs()).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("chr1\t2"));
        assert!(s.contains("chr2\t1"));
        assert!(s.contains("__unmapped\t1"));
        assert_eq!(c.assigned(), 3);
        assert_eq!(c.unmapped(), 1);
    }

    #[test]
    fn bed_overlap_assignment() {
        let feats = vec![
            Feature { contig: "chr1".into(), start: 0, end: 100, id: "geneA".into() },
            Feature { contig: "chr1".into(), start: 200, end: 300, id: "geneB".into() },
            Feature { contig: "chr2".into(), start: 0, end: 50, id: "geneC".into() },
        ];
        let mut fc = FeatureCounts::new(feats);
        fc.add(&mapped(0, 10, 50), &refs()); // overlaps geneA
        fc.add(&mapped(0, 250, 10), &refs()); // overlaps geneB
        fc.add(&mapped(0, 150, 10), &refs()); // overlaps nothing (gap)
        fc.add(&mapped(1, 0, 10), &refs()); // overlaps geneC
        let mut out = Vec::new();
        fc.write_tsv(&mut out).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("geneA\t1"));
        assert!(s.contains("geneB\t1"));
        assert!(s.contains("geneC\t1"));
        assert!(s.contains("__no_feature\t1"));
    }

    #[test]
    fn read_spanning_two_features_is_ambiguous() {
        let feats = vec![
            Feature { contig: "chr1".into(), start: 0, end: 100, id: "f1".into() },
            Feature { contig: "chr1".into(), start: 90, end: 200, id: "f2".into() },
        ];
        let mut fc = FeatureCounts::new(feats);
        fc.add(&mapped(0, 80, 30), &refs()); // 80..110 overlaps both
        let mut out = Vec::new();
        fc.write_tsv(&mut out).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("f1\t1"));
        assert!(s.contains("f2\t1"));
        assert!(s.contains("__ambiguous\t1"));
    }

    #[test]
    fn gff3_attr_parsing() {
        // 1-based inclusive 1..100 -> 0-based 0..100
        let line = "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=gene0001;Name=dnaA\n";
        let tmp = std::env::temp_dir().join("wave_test.gff3");
        std::fs::write(&tmp, line).unwrap();
        let feats = parse_gff3(&tmp).unwrap();
        std::fs::remove_file(&tmp).ok();
        assert_eq!(feats.len(), 1);
        assert_eq!(feats[0].id, "gene0001");
        assert_eq!(feats[0].start, 0);
        assert_eq!(feats[0].end, 100);
    }
}
