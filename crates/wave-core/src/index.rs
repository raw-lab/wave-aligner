//! Reference index: tile every contig into overlapping windows, embed each
//! window's informative seeds into an HDC hypervector, and build an LSH index
//! over those hypervectors. The same windowing is applied to reads at query
//! time, so a read tile and the reference window it came from map to nearby
//! hypervectors and collide in the LSH tables.
//!
//! Genome, metagenome, metatranscriptome and pangenome references are all just
//! multi-FASTA inputs here — each record becomes one or more contigs and is
//! tiled identically; nothing in the index is organism-specific.
//!
//! The whole structure persists to a `.wavx` file as plain little-endian bytes
//! (no `serde`): params, contig table, concatenated sequence, per-window loci,
//! and the serialised ANN block.

use crate::ann::{AnnIndex, AnnParams};
use crate::hdc::Embedder;
use crate::seed::{select_seeds, SeedParams};

const MAGIC: &[u8; 4] = b"WAVX";
const VERSION: u32 = 1;

/// Index construction parameters.
#[derive(Clone, Copy, Debug)]
pub struct IndexParams {
    /// Reference window length (bp).
    pub window: usize,
    /// Window step (bp). `step < window` gives overlap so a read straddling a
    /// boundary still lands fully inside some window.
    pub step: usize,
    pub seed: SeedParams,
    pub ann: AnnParams,
    /// HDC projection seed.
    pub embed_seed: u64,
}

impl Default for IndexParams {
    fn default() -> Self {
        IndexParams {
            window: 256,
            step: 128,
            seed: SeedParams::default(),
            ann: AnnParams::default(),
            embed_seed: 0xA11C_E5_DA7A_5EED,
        }
    }
}

/// One reference sequence.
#[derive(Clone, Debug)]
pub struct RefContig {
    pub name: String,
    pub len: usize,
    /// Start offset of this contig inside the concatenated `seq` buffer.
    pub offset: usize,
}

/// A built reference index.
pub struct WaveIndex {
    pub params: IndexParams,
    /// Concatenated uppercased reference bases of every contig.
    pub seq: Vec<u8>,
    pub contigs: Vec<RefContig>,
    /// Per-window contig id.
    pub win_contig: Vec<u32>,
    /// Per-window start offset *within its contig*.
    pub win_start: Vec<u32>,
    pub ann: AnnIndex,
    pub embedder: Embedder,
}

/// Window start offsets covering `[0, len)` with the given window/step, always
/// including a final window flush with the end so trailing bases are indexed.
pub fn window_starts(len: usize, window: usize, step: usize) -> Vec<usize> {
    let mut v = Vec::new();
    if len == 0 {
        return v;
    }
    if len <= window {
        v.push(0);
        return v;
    }
    let mut s = 0usize;
    while s + window < len {
        v.push(s);
        s += step;
    }
    v.push(len - window); // flush-right window
    v.dedup();
    v
}

impl WaveIndex {
    /// Build an index from `(name, sequence)` records. Sequences are uppercased;
    /// any non-ACGT base is left in place and simply breaks k-mers during
    /// seeding (so `N` runs contribute no seeds, as intended).
    pub fn build(records: Vec<(String, Vec<u8>)>, params: IndexParams) -> Self {
        let mut seq: Vec<u8> = Vec::new();
        let mut contigs: Vec<RefContig> = Vec::new();
        for (name, mut bases) in records {
            bases.make_ascii_uppercase();
            let offset = seq.len();
            let len = bases.len();
            seq.extend_from_slice(&bases);
            contigs.push(RefContig { name, len, offset });
        }

        let embedder = Embedder::new(params.ann.dim, params.embed_seed);
        let mut win_contig: Vec<u32> = Vec::new();
        let mut win_start: Vec<u32> = Vec::new();
        let mut vecs = Vec::new();
        let mut acc = Vec::new();

        for (cid, c) in contigs.iter().enumerate() {
            let cseq = &seq[c.offset..c.offset + c.len];
            for ws in window_starts(c.len, params.window, params.step) {
                let we = (ws + params.window).min(c.len);
                let seeds = select_seeds(&cseq[ws..we], &params.seed);
                // Windows with no informative seeds still get an (all-zero-ish)
                // vector so window ids stay dense and aligned with metadata;
                // they simply won't be good ANN matches.
                let codes: Vec<u64> = seeds.iter().map(|s| s.canon).collect();
                let mut hv = crate::hdc::HyperVec::zeros(params.ann.dim);
                embedder.embed_into(&codes, &mut acc, &mut hv);
                vecs.push(hv);
                win_contig.push(cid as u32);
                win_start.push(ws as u32);
            }
        }

        let ann = AnnIndex::build(params.ann, &vecs);
        WaveIndex { params, seq, contigs, win_contig, win_start, ann, embedder }
    }

    #[inline]
    pub fn n_windows(&self) -> usize {
        self.win_contig.len()
    }

    /// `(contig_id, start_within_contig)` for window `id`.
    #[inline]
    pub fn window_locus(&self, id: usize) -> (usize, usize) {
        (self.win_contig[id] as usize, self.win_start[id] as usize)
    }

    /// Bases of contig `cid`.
    #[inline]
    pub fn contig_seq(&self, cid: usize) -> &[u8] {
        let c = &self.contigs[cid];
        &self.seq[c.offset..c.offset + c.len]
    }

    // ---- serialization ----------------------------------------------------

    pub fn to_bytes(&self) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(MAGIC);
        b.extend_from_slice(&VERSION.to_le_bytes());
        let p = &self.params;
        for v in [p.window as u64, p.step as u64, p.seed.k as u64, p.seed.s as u64] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.extend_from_slice(&p.seed.entropy_min.to_le_bytes());
        b.extend_from_slice(&p.embed_seed.to_le_bytes());

        b.extend_from_slice(&(self.contigs.len() as u64).to_le_bytes());
        for c in &self.contigs {
            b.extend_from_slice(&(c.name.len() as u64).to_le_bytes());
            b.extend_from_slice(c.name.as_bytes());
            b.extend_from_slice(&(c.len as u64).to_le_bytes());
            b.extend_from_slice(&(c.offset as u64).to_le_bytes());
        }

        b.extend_from_slice(&(self.seq.len() as u64).to_le_bytes());
        b.extend_from_slice(&self.seq);

        b.extend_from_slice(&(self.win_contig.len() as u64).to_le_bytes());
        for &w in &self.win_contig {
            b.extend_from_slice(&w.to_le_bytes());
        }
        for &w in &self.win_start {
            b.extend_from_slice(&w.to_le_bytes());
        }

        self.ann.write_into(&mut b);
        b
    }

    pub fn from_bytes(bytes: &[u8]) -> std::io::Result<Self> {
        use std::io::{Error, ErrorKind};
        let err = || Error::new(ErrorKind::InvalidData, "corrupt .wavx");
        if bytes.len() < 8 || &bytes[..4] != MAGIC {
            return Err(err());
        }
        let ver = u32::from_le_bytes(bytes[4..8].try_into().unwrap());
        if ver != VERSION {
            return Err(Error::new(ErrorKind::InvalidData, "unsupported .wavx version"));
        }
        let mut o = 8;
        let rd_u64 = |o: &mut usize| -> std::io::Result<u64> {
            if *o + 8 > bytes.len() {
                return Err(Error::new(ErrorKind::InvalidData, "truncated"));
            }
            let v = u64::from_le_bytes(bytes[*o..*o + 8].try_into().unwrap());
            *o += 8;
            Ok(v)
        };
        let window = rd_u64(&mut o)? as usize;
        let step = rd_u64(&mut o)? as usize;
        let k = rd_u64(&mut o)? as usize;
        let s = rd_u64(&mut o)? as usize;
        if o + 4 > bytes.len() {
            return Err(err());
        }
        let entropy_min = f32::from_le_bytes(bytes[o..o + 4].try_into().unwrap());
        o += 4;
        let embed_seed = rd_u64(&mut o)?;

        let ncontig = rd_u64(&mut o)? as usize;
        let mut contigs = Vec::with_capacity(ncontig);
        for _ in 0..ncontig {
            let nl = rd_u64(&mut o)? as usize;
            if o + nl > bytes.len() {
                return Err(err());
            }
            let name = String::from_utf8_lossy(&bytes[o..o + nl]).into_owned();
            o += nl;
            let len = rd_u64(&mut o)? as usize;
            let offset = rd_u64(&mut o)? as usize;
            contigs.push(RefContig { name, len, offset });
        }

        let seqlen = rd_u64(&mut o)? as usize;
        if o + seqlen > bytes.len() {
            return Err(err());
        }
        let seq = bytes[o..o + seqlen].to_vec();
        o += seqlen;

        let nwin = rd_u64(&mut o)? as usize;
        if o + nwin * 8 > bytes.len() {
            return Err(err());
        }
        let mut win_contig = Vec::with_capacity(nwin);
        for _ in 0..nwin {
            win_contig.push(u32::from_le_bytes(bytes[o..o + 4].try_into().unwrap()));
            o += 4;
        }
        let mut win_start = Vec::with_capacity(nwin);
        for _ in 0..nwin {
            win_start.push(u32::from_le_bytes(bytes[o..o + 4].try_into().unwrap()));
            o += 4;
        }

        let (ann, _consumed) = AnnIndex::read_from(&bytes[o..])?;
        let params = IndexParams {
            window,
            step,
            seed: SeedParams { k, s, entropy_min },
            ann: ann.params,
            embed_seed,
        };
        let embedder = Embedder::new(params.ann.dim, params.embed_seed);
        Ok(WaveIndex { params, seq, contigs, win_contig, win_start, ann, embedder })
    }

    pub fn save(&self, path: &str) -> std::io::Result<()> {
        std::fs::write(path, self.to_bytes())
    }

    pub fn load(path: &str) -> std::io::Result<Self> {
        let bytes = std::fs::read(path)?;
        Self::from_bytes(&bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth(len: usize, seed: u64) -> Vec<u8> {
        let mut z = seed;
        (0..len)
            .map(|_| {
                z = z.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(z >> 33) as usize & 3]
            })
            .collect()
    }

    #[test]
    fn window_starts_cover_end() {
        assert_eq!(window_starts(100, 256, 128), vec![0]);
        let w = window_starts(600, 256, 128);
        assert_eq!(*w.first().unwrap(), 0);
        assert_eq!(*w.last().unwrap(), 600 - 256);
        // monotonic
        assert!(w.windows(2).all(|p| p[0] < p[1]));
    }

    #[test]
    fn build_and_roundtrip() {
        let recs = vec![
            ("chr1".to_string(), synth(1000, 1)),
            ("plasmid".to_string(), synth(400, 99)),
        ];
        let idx = WaveIndex::build(recs, IndexParams::default());
        assert!(idx.n_windows() > 0);
        let bytes = idx.to_bytes();
        let idx2 = WaveIndex::from_bytes(&bytes).unwrap();
        assert_eq!(idx2.contigs.len(), 2);
        assert_eq!(idx2.contigs[0].name, "chr1");
        assert_eq!(idx2.n_windows(), idx.n_windows());
        assert_eq!(idx2.seq, idx.seq);

        // A query vector returns identical ANN results before/after round-trip.
        let q = idx.embedder.embed(&[123u64, 456, 789]);
        assert_eq!(idx.ann.query(&q, 5), idx2.ann.query(&q, 5));
    }
}
