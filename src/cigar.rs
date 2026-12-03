//! CIGAR representation and helpers.

/// A run-length CIGAR operation. Internal alignment uses `=`/`X`; these collapse
/// to `M` for SAM output unless the `--eqx` mode is requested.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CigarOp {
    pub op: u8, // b'M' b'I' b'D' b'N' b'S' b'=' b'X'
    pub len: u32,
}

impl CigarOp {
    pub fn new(op: u8, len: u32) -> Self {
        CigarOp { op, len }
    }
}

/// Append an op to a run-length vector, merging with the last if identical.
pub fn push_op(v: &mut Vec<CigarOp>, op: u8, len: u32) {
    if len == 0 {
        return;
    }
    if let Some(last) = v.last_mut() {
        if last.op == op {
            last.len += len;
            return;
        }
    }
    v.push(CigarOp::new(op, len));
}

/// Number of query (read) bases consumed by a CIGAR.
pub fn query_len(cig: &[CigarOp]) -> usize {
    cig.iter()
        .filter(|c| matches!(c.op, b'M' | b'I' | b'S' | b'=' | b'X'))
        .map(|c| c.len as usize)
        .sum()
}

/// Number of reference bases consumed by a CIGAR.
pub fn ref_len(cig: &[CigarOp]) -> usize {
    cig.iter()
        .filter(|c| matches!(c.op, b'M' | b'D' | b'N' | b'=' | b'X'))
        .map(|c| c.len as usize)
        .sum()
}

/// Collapse `=`/`X` into `M` (the standard SAM short form).
pub fn to_m(cig: &[CigarOp]) -> Vec<CigarOp> {
    let mut out = Vec::with_capacity(cig.len());
    for c in cig {
        let op = match c.op {
            b'=' | b'X' => b'M',
            other => other,
        };
        push_op(&mut out, op, c.len);
    }
    out
}

/// Format a CIGAR as a SAM string, e.g. `10M2I5M`.
pub fn to_string(cig: &[CigarOp]) -> String {
    if cig.is_empty() {
        return "*".to_string();
    }
    let mut s = String::new();
    for c in cig {
        s.push_str(&c.len.to_string());
        s.push(c.op as char);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lengths_and_format() {
        let c = vec![
            CigarOp::new(b'=', 5),
            CigarOp::new(b'X', 1),
            CigarOp::new(b'I', 2),
            CigarOp::new(b'=', 4),
            CigarOp::new(b'D', 3),
        ];
        assert_eq!(query_len(&c), 5 + 1 + 2 + 4);
        assert_eq!(ref_len(&c), 5 + 1 + 4 + 3);
        let m = to_m(&c);
        assert_eq!(to_string(&m), "6M2I4M3D");
    }

    #[test]
    fn push_merges() {
        let mut v = Vec::new();
        push_op(&mut v, b'M', 3);
        push_op(&mut v, b'M', 2);
        push_op(&mut v, b'I', 0); // dropped
        push_op(&mut v, b'D', 1);
        assert_eq!(v, vec![CigarOp::new(b'M', 5), CigarOp::new(b'D', 1)]);
    }
}
