# v1.3 package copy — original: research/erfad-6bt/arg403/msa_analysis.py (logic unchanged; only this path note added).
# Run from a working directory that contains:
#   af3/msas/fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_a.a3m — ERFAD chain-a unpaired MSA from the J1 AF3 ZIP
#   arg403/struct_utils.py — copy or symlink this package's scripts/arg403/ as ./arg403
# Output: per-position conservation, Arg403 (mature 377) amino-acid distribution and MI partners to stdout,
#         and arg403/msa_arg403_summary.json (a copy of which is shipped at results/arg403/msa_arg403_summary.json).
# Note: the printed 'identity' includes gaps (Arg403 2,188/5,991 = 36.52 %); the manuscript's non-gap
#       figure is 2,188/2,196 = 99.64 % (gap 3,795/5,991 = 63.35 %).
import sys, json, numpy as np, collections
sys.path.insert(0, 'arg403')

p = 'af3/msas/fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_a.a3m'
seqs = {}
name = None
for line in open(p):
    line = line.rstrip('\n')
    if line.startswith('>'):
        name = line[1:]
        seqs[name] = []
    else:
        seqs[name].append(line.strip())
raw = {k: ''.join(v) for k, v in seqs.items()}
items = list(raw.items())
qname, qraw = items[0]
q = qraw.upper()
match = []
for k, s in items:
    m = ''.join(c for c in s if c.isupper() or c == '-')
    match.append((k, m))
L = len(q)
print('n seqs', len(match), 'query len', L)
bad = [(k, len(m)) for k, m in match if len(m) != L]
print('bad length', len(bad), bad[:3])
M = np.array([list(m) for k, m in match[1:]])  # exclude query
names = [k for k, m in match[1:]]
N = M.shape[0]
print('N homologs', N)
AA = 'ACDEFGHIKLMNPQRSTVWY'
pos_map = {u: u - 26 for u in [44, 48, 61, 69, 72, 74, 75, 76, 80, 95, 98, 100, 101, 102, 125, 227, 260, 377, 398, 399, 400, 402, 403, 404, 407, 444, 448]}
# residues in mature numbering directly
mature_pos = [61,69,72,74,75,76,80,95,98,100,101,102,125,227,260,374,376,377,378,399,418,422,444,448]
print('\nPosition conservation (mature numbering; UniProt = +26):')
for p1 in sorted(mature_pos):
    col = M[:, p1 - 1]
    n_gap = int((col == '-').sum())
    cnt = collections.Counter(col)
    top = cnt.most_common(6)
    ident = sum(1 for c in col if c == q[p1 - 1]) / N
    print(f"  pos {p1} (UniProt {p1+26}, query {q[p1-1]}): identity {100*ident:.1f}% gap {100*n_gap/N:.2f}% top {top}")

# exact distribution at Arg403
p1 = 377
col = M[:, p1 - 1]
cnt = collections.Counter(col)
print('\nArg403 (mature 377) AA distribution over %d homologs:' % N)
for aa, n in cnt.most_common():
    print(f"  {aa}: {n} ({100*n/N:.2f}%)")
# counts excluding gaps
non_gap = [c for c in col if c != '-']
cnt2 = collections.Counter(non_gap)
print('non-gap:', len(non_gap), [(aa, n, round(100*n/len(non_gap),2)) for aa, n in cnt2.most_common(10)])

# First 2000 subset (as previous report may have used)
for nsub in [2000]:
    sub = M[:nsub, p1 - 1]
    print(f'first {nsub}: identity {100*np.mean(sub==q[p1-1]):.2f}%, counts', collections.Counter(sub).most_common(5))

# joint distribution 377 vs 72 (Asp98) / 75 / 76 / others
for p2 in [72, 74, 75, 76, 69, 95, 378, 374]:
    c = M[:, p2 - 1]
    ident2 = np.mean(c == q[p2 - 1])
    # joint
    joint = collections.Counter(zip(col, c))
    # sequences where 377 != R
    alt = [(a, b) for (a, b), n in joint.items() if a != 'R']
    alt_n = sum(n for (a, b), n in joint.items() if a != 'R')
    print(f"\n377 vs {p2} (query {q[p2-1]}, identity {100*ident2:.1f}%):")
    print('  top joint:', joint.most_common(8))
    print('  377!=R count', alt_n, 'their %s distribution:' % q[p2-1], collections.Counter(b for a, b in zip(col, c) if a != 'R').most_common(8))

# Mutual information / coevolution scan for position 377
def entropy(cnt, n):
    return -sum((v/n) * np.log(v/n) for v in cnt.values() if v > 0)

def mi_cols(a, b):
    n = len(a)
    ca = collections.Counter(a); cb = collections.Counter(b); cj = collections.Counter(zip(a, b))
    return entropy(ca, n) + entropy(cb, n) - entropy(cj, n)

colvar = M[:, p1 - 1]
mis = []
for j in range(L):
    if j == p1 - 1: continue
    if len(set(M[:, j])) < 2: continue
    mis.append((mi_cols(colvar, M[:, j]), j + 1, q[j]))
mis.sort(reverse=True)
print('\nTop MI partners of position 377 (mature numbering):')
for v, j, aa in mis[:25]:
    print(f"  pos {j} (UniProt {j+26}, {aa}): MI {v:.4f}")
# where does 72 rank?
rank = [i for i, (v, j, aa) in enumerate(mis) if j == 72]
print('position 72 MI rank', rank[0] + 1 if rank else None, 'of', len(mis))
# Try covariance (binary: R vs not, D vs not) and DCA-like direct coupling? simple MI enough.
# Pairwise identity stats across sequences
rows_non_gap = np.array([sum(1 for c in row if c == '-') for row in M])
print('\nGap fraction per sequence: mean %.3f, median %.3f, max %.3f' % (rows_non_gap.mean()/L, np.median(rows_non_gap)/L, rows_non_gap.max()/L))
# Save summary
summary = {
 'n_sequences_total': len(match), 'n_homologs_analyzed': int(N), 'query_len': L,
 'arg403_identity_pct': float(100*np.mean(colvar==q[p1-1])),
 'arg403_counts': dict(cnt),
 'first2000_arg403_identity_pct': float(100*np.mean(M[:2000, p1-1]==q[p1-1])),
 'top_mi_partners_377': [{'mature_pos': j, 'uniprot': j+26, 'query_aa': aa, 'MI': float(v)} for v,j,aa in mis[:25]],
}
json.dump(summary, open('arg403/msa_arg403_summary.json', 'w'), indent=2)
