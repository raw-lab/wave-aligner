//! Reference index: extract canonical **(w, k) minimizers** from every contig
//! and store them in a compact flat hash index. The same minimizers are computed
//! from reads at query time, so exact seeds line up at base resolution and are
//! robust to clustered errors and foreign (chimeric/adapter) sequence.
//!
//! Genome, metagenome, metatranscriptome and pangenome references are all just
//! multi-FASTA inputs here — each record becomes one or more contigs and is
//! seeded identically; nothing in the index is organism-specific.
//!
//! The whole structure persists to a `.wavx` file as plain little-endian bytes
//! (no `serde`): params, contig table, concatenated sequence, and the minimizer
//! index.

use crate::ann::AnnParams;
use crate::minimizer::{minimizers, MinIndex, Minimizer, MinimizerParams};
use crate::seed::SeedParams;

const MAGIC: &[u8; 4] = b"WAVX";
const VERSION: u32 = 3;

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
    /// Minimizer seeding parameters (the seeding actually used by the aligner).
    pub minimizer: MinimizerParams,
}

impl Default for IndexParams {
    fn default() -> Self {
        IndexParams {
            window: 256,
            step: 128,
            seed: SeedParams::default(),
            ann: AnnParams::default(),
            embed_seed: 0xA11C_E5_DA7A_5EED,
            minimizer: MinimizerParams::default(),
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
    /// Reference bases packed 2 bits each (4 bases/byte, A=0 C=1 G=2 T=3). Any
    /// non-ACGT byte is stored as code 0 here and recorded in `exceptions`, so
    /// unpack restores it exactly. Quarters the resident reference (10→2.5 MB per
    /// 10 Mb, ~750 MB on a 3 Gb genome) with no effect on seeding or alignment.
    packed: Vec<u8>,
    /// Total unpacked reference length (bases).
    seq_len: usize,
    /// Sorted, non-overlapping non-ACGT runs `(start, end, byte)` (global coords).
    exceptions: Vec<(u32, u32, u8)>,
    pub contigs: Vec<RefContig>,
    /// Canonical minimizer index over the reference (the seeding structure).
    pub minimizers: MinIndex,
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[inline]
fn base_code(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Pack ASCII bases into 2-bit codes; non-ACGT become code 0 and are recorded as
/// maximal `(start,end,byte)` runs (so `N`-runs cost one entry, not one per base).
fn pack_seq(seq: &[u8]) -> (Vec<u8>, Vec<(u32, u32, u8)>) {
    let mut packed = vec![0u8; seq.len().div_ceil(4)];
    let mut exc: Vec<(u32, u32, u8)> = Vec::new();
    let mut i = 0usize;
    while i < seq.len() {
        let b = seq[i];
        match base_code(b) {
            Some(code) => {
                packed[i >> 2] |= code << ((i & 3) << 1);
                i += 1;
            }
            None => {
                let start = i;
                while i < seq.len() && seq[i] == b {
                    i += 1;
                }
                exc.push((start as u32, i as u32, b));
            }
        }
    }
    (packed, exc)
}

/// Unpack global bases `[g0, g1)` into `buf`, restoring non-ACGT exceptions.
fn unpack_into(packed: &[u8], exc: &[(u32, u32, u8)], g0: usize, g1: usize, buf: &mut Vec<u8>) {
    buf.clear();
    buf.reserve(g1 - g0);
    for i in g0..g1 {
        let code = (packed[i >> 2] >> ((i & 3) << 1)) & 3;
        buf.push(BASES[code as usize]);
    }
    // Patch any exception runs overlapping the region (exc is sorted by start).
    let mut j = exc.partition_point(|&(_, e, _)| (e as usize) <= g0);
    while j < exc.len() {
        let (xs, xe, byte) = exc[j];
        if xs as usize >= g1 {
            break;
        }
        let a = (xs as usize).max(g0);
        let b = (xe as usize).min(g1);
        for p in a..b {
            buf[p - g0] = byte;
        }
        j += 1;
    }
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

        let mut entries: Vec<(u32, Minimizer)> = Vec::new();
        let mp = params.minimizer;
        for (cid, c) in contigs.iter().enumerate() {
            let cseq = &seq[c.offset..c.offset + c.len];
            for m in minimizers(cseq, mp.k, mp.w) {
                entries.push((cid as u32, m));
            }
        }
        let minimizers = MinIndex::build(mp, entries);
        // Minimizers are extracted from the raw bases; only now pack the copy we
        // keep resident so the aligner reads a quarter-size reference.
        let seq_len = seq.len();
        let (packed, exceptions) = pack_seq(&seq);
        WaveIndex { params, packed, seq_len, exceptions, contigs, minimizers }
    }

    #[inline]
    pub fn n_minimizers(&self) -> usize {
        self.minimizers.n_positions()
    }

    /// Unpack contig-local bases `[start, end)` of contig `cid` into `buf`.
    #[inline]
    pub fn contig_region(&self, cid: usize, start: usize, end: usize, buf: &mut Vec<u8>) {
        let c = &self.contigs[cid];
        unpack_into(&self.packed, &self.exceptions, c.offset + start, c.offset + end, buf);
    }

    /// Full unpacked reference (all contigs concatenated). Allocates; used by
    /// tests and any caller needing the whole sequence at once.
    pub fn full_seq(&self) -> Vec<u8> {
        let mut v = Vec::new();
        unpack_into(&self.packed, &self.exceptions, 0, self.seq_len, &mut v);
        v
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

        b.extend_from_slice(&(self.seq_len as u64).to_le_bytes());
        b.extend_from_slice(&(self.packed.len() as u64).to_le_bytes());
        b.extend_from_slice(&self.packed);
        b.extend_from_slice(&(self.exceptions.len() as u64).to_le_bytes());
        for &(s, e, byte) in &self.exceptions {
            b.extend_from_slice(&s.to_le_bytes());
            b.extend_from_slice(&e.to_le_bytes());
            b.push(byte);
        }

        b.extend_from_slice(&(self.params.minimizer.k as u64).to_le_bytes());
        b.extend_from_slice(&(self.params.minimizer.w as u64).to_le_bytes());
        self.minimizers.write_into(&mut b);
        b
    }

    pub fn from_bytes(bytes: &[u8]) -> std::io::Result<Self> {
        Self::from_reader(&mut std::io::Cursor::new(bytes))
    }

    /// Stream the index from a reader. Only the final structures are allocated —
    /// the serialized bytes are consumed incrementally, so peak resident memory is
    /// the index itself rather than the index *plus* a whole-file buffer. `load`
    /// wraps this in a `BufReader` to amortise the syscalls.
    pub fn from_reader<R: std::io::Read>(r: &mut R) -> std::io::Result<Self> {
        use std::io::{Error, ErrorKind, Read};
        fn rd_u64<R: Read>(r: &mut R) -> std::io::Result<u64> {
            let mut b = [0u8; 8];
            r.read_exact(&mut b)?;
            Ok(u64::from_le_bytes(b))
        }
        fn rd_u32<R: Read>(r: &mut R) -> std::io::Result<u32> {
            let mut b = [0u8; 4];
            r.read_exact(&mut b)?;
            Ok(u32::from_le_bytes(b))
        }
        let err = || Error::new(ErrorKind::InvalidData, "corrupt .wavx");
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(err());
        }
        if rd_u32(r)? != VERSION {
            return Err(Error::new(ErrorKind::InvalidData, "unsupported .wavx version"));
        }
        let window = rd_u64(r)? as usize;
        let step = rd_u64(r)? as usize;
        let k = rd_u64(r)? as usize;
        let s = rd_u64(r)? as usize;
        let entropy_min = f32::from_bits(rd_u32(r)?);
        let embed_seed = rd_u64(r)?;

        let ncontig = rd_u64(r)? as usize;
        let mut contigs = Vec::with_capacity(ncontig);
        for _ in 0..ncontig {
            let nl = rd_u64(r)? as usize;
            let mut nbuf = vec![0u8; nl];
            r.read_exact(&mut nbuf)?;
            let name = String::from_utf8_lossy(&nbuf).into_owned();
            let len = rd_u64(r)? as usize;
            let offset = rd_u64(r)? as usize;
            contigs.push(RefContig { name, len, offset });
        }

        let seq_len = rd_u64(r)? as usize;
        let plen = rd_u64(r)? as usize;
        let mut packed = vec![0u8; plen];
        r.read_exact(&mut packed)?;
        let nexc = rd_u64(r)? as usize;
        let mut exceptions = Vec::with_capacity(nexc);
        for _ in 0..nexc {
            let s = rd_u32(r)?;
            let e = rd_u32(r)?;
            let mut bb = [0u8; 1];
            r.read_exact(&mut bb)?;
            exceptions.push((s, e, bb[0]));
        }

        let _mk = rd_u64(r)? as usize;
        let _mw = rd_u64(r)? as usize;
        let minimizers = MinIndex::read_from(r)?;
        let params = IndexParams {
            window,
            step,
            seed: SeedParams { k, s, entropy_min },
            ann: AnnParams::default(),
            embed_seed,
            minimizer: MinimizerParams { k: minimizers.params.k, w: minimizers.params.w },
        };
        Ok(WaveIndex { params, packed, seq_len, exceptions, contigs, minimizers })
    }

    pub fn save(&self, path: &str) -> std::io::Result<()> {
        std::fs::write(path, self.to_bytes())
    }

    pub fn load(path: &str) -> std::io::Result<Self> {
        let f = std::fs::File::open(path)?;
        let mut r = std::io::BufReader::with_capacity(1 << 20, f);
        Self::from_reader(&mut r)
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
        assert!(idx.n_minimizers() > 0);
        let bytes = idx.to_bytes();
        let idx2 = WaveIndex::from_bytes(&bytes).unwrap();
        assert_eq!(idx2.contigs.len(), 2);
        assert_eq!(idx2.contigs[0].name, "chr1");
        assert_eq!(idx2.n_minimizers(), idx.n_minimizers());
        assert_eq!(idx2.minimizers.len(), idx.minimizers.len());
        assert_eq!(idx2.full_seq(), idx.full_seq());

        // A reference minimizer is found at the same locus after round-trip.
        let full = idx.full_seq();
        let mins = crate::minimizer::minimizers(&full[..1000], idx.params.minimizer.k, idx.params.minimizer.w);
        let h = mins[0].hash;
        assert_eq!(idx.minimizers.get(h), idx2.minimizers.get(h));
    }

    #[test]
    fn packing_round_trips_with_n_runs() {
        // Reference containing N-runs and lowercase (uppercased on build) to ensure
        // 2-bit packing + exception restoration reproduces the bases exactly.
        let r = b"ACGTNNNNACGTacgtNNTTTTGGGGnNnACGT".to_vec();
        let idx = WaveIndex::build(
            vec![("c".to_string(), r.clone())],
            IndexParams::default(),
        );
        let mut up = r.clone();
        up.make_ascii_uppercase();
        assert_eq!(idx.full_seq(), up);
        // Region unpack matches the corresponding slice for every window.
        let mut buf = Vec::new();
        for s in 0..up.len() {
            for e in s..=up.len() {
                idx.contig_region(0, s, e, &mut buf);
                assert_eq!(&buf[..], &up[s..e], "region [{s},{e})");
            }
        }
    }
}
