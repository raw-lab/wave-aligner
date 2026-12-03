#!/usr/bin/env python3
"""cmp_sam.py NAME V21 V22DP V22WFA CHECKEDWFA -> one JSON line.
dp_identical: V22DP == V21 excluding @PG lines.
wfa: records compared field by field with V21 (QNAME..TLEN, AS); counts of
records whose CIGAR / NM / other tags differ. checked: CHECKEDWFA == V22WFA."""
import sys, json, hashlib
name, a, b, c, d = sys.argv[1:6]
def body(p):
    h = hashlib.md5()
    for l in open(p, 'rb'):
        if not l.startswith(b'@PG'):
            h.update(l)
    return h.hexdigest()
def recs(p):
    for l in open(p):
        if l[0] != '@':
            yield l.rstrip('\n').split('\t')
out = {"set": name, "dp_identical": body(a) == body(b), "checked_identical": body(c) == body(d)}
n = dcore = dcig = dnm = dother = 0
for x, y in zip(recs(a), recs(c)):
    n += 1
    tx = {t[:2]: t for t in x[11:]}; ty = {t[:2]: t for t in y[11:]}
    if x[:5] + x[6:9] != y[:5] + y[6:9] or tx.get('AS') != ty.get('AS'):
        dcore += 1
    if x[5] != y[5]:
        dcig += 1
    if tx.get('NM') != ty.get('NM'):
        dnm += 1
    if {k: v for k, v in tx.items() if k not in ('NM', 'MD', 'cs', 'de')} != {k: v for k, v in ty.items() if k not in ('NM', 'MD', 'cs', 'de')}:
        dother += 1
out.update(records=n, wfa_core_diff=dcore, wfa_cigar_diff=dcig, wfa_nm_diff=dnm, wfa_other_tag_diff=dother)
nb = sum(1 for _ in recs(c))
out["wfa_record_count_equal"] = (nb == n)
print(json.dumps(out), flush=True)
