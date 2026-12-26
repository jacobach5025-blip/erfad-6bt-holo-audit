# v1.3 package copy — original: research/erfad-6bt/arg403/align_darh.py (logic unchanged; only this path note added).
# Run from a working directory that contains:
#   sim/Q8IWF2.pdb          — AlphaFold DB v6 model of Q8IWF2 (ERFAD, full-length 1–684)
#   sim/A0A166ZN72.pdb      — AlphaFold DB model of DarH (A0A166ZN72)
#   arg403/struct_utils.py  — copy or symlink this package's scripts/arg403/ as ./arg403
# Output: BLOSUM62 affine-gap global alignment ERFAD–DarH, % identity, and the ERFAD→DarH residue map
#         (reproduces the sequence-anchor mapping quoted in MANUSCRIPT.md §2.6/§3.5).
import sys, json, numpy as np
sys.path.insert(0, 'arg403')
from struct_utils import *

# Standard BLOSUM62
AA = 'ARNDCQEGHILKMFPSTWYV'
B62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
B62 = {}
rows = [r.split() for r in B62_ROWS.strip().split('\n')]
for i, a in enumerate(AA):
    for j, b in enumerate(AA):
        B62[(a, b)] = int(rows[i][j])


def score(a, b):
    return B62.get((a, b), -4 if a != b else 4)


def needleman_wunsch(s1, s2, gap_open=-11, gap_extend=-1):
    """Affine-gap global alignment. Returns aligned strings."""
    n, m = len(s1), len(s2)
    NEG = -10**9
    M = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    X = np.full((n + 1, m + 1), NEG, dtype=np.int32)  # gap in s2 (consume s1)
    Y = np.full((n + 1, m + 1), NEG, dtype=np.int32)  # gap in s1 (consume s2)
    M[0, 0] = 0
    for i in range(1, n + 1):
        X[i, 0] = gap_open + (i - 1) * gap_extend
    for j in range(1, m + 1):
        Y[0, j] = gap_open + (j - 1) * gap_extend
    for i in range(1, n + 1):
        ai = s1[i - 1]
        for j in range(1, m + 1):
            bj = s2[j - 1]
            sc = score(ai, bj)
            M[i, j] = max(M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]) + sc
            X[i, j] = max(M[i - 1, j] + gap_open, X[i - 1, j] + gap_extend, Y[i - 1, j] + gap_open)
            Y[i, j] = max(M[i, j - 1] + gap_open, Y[i, j - 1] + gap_extend, X[i, j - 1] + gap_open)
    # traceback
    state = int(np.argmax([M[n, m], X[n, m], Y[n, m]]))
    i, j = n, m
    a1, a2 = [], []
    while i > 0 or j > 0:
        if i == 0:  # only Y possible
            a1.append('-'); a2.append(s2[j - 1]); j -= 1
            state = 2
            continue
        if j == 0:  # only X possible
            a1.append(s1[i - 1]); a2.append('-'); i -= 1
            state = 1
            continue
        if state == 0:  # M
            a1.append(s1[i - 1]); a2.append(s2[j - 1])
            prev = [M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1]]
            state = int(np.argmax(prev)); i -= 1; j -= 1
        elif state == 1:  # X consume s1, gap s2
            a1.append(s1[i - 1]); a2.append('-')
            prev = [M[i - 1, j] + gap_open, X[i - 1, j] + gap_extend, Y[i - 1, j] + gap_open]
            state = int(np.argmax(prev)); i -= 1
        else:
            a1.append('-'); a2.append(s2[j - 1])
            prev = [M[i, j - 1] + gap_open, Y[i, j - 1] + gap_extend, X[i, j - 1] + gap_open]
            state = int(np.argmax(prev)); j -= 1
    return ''.join(a1[::-1]), ''.join(a2[::-1])


if __name__ == '__main__':
    erfad = sequence(parse_pdb_atoms('sim/Q8IWF2.pdb'), 'A')  # 1-684 UniProt
    darh = sequence(parse_pdb_atoms('sim/A0A166ZN72.pdb'), 'A')
    a1, a2 = needleman_wunsch(erfad, darh)
    print('alignment lengths', len(a1), len(a2))
    # map position
    i1 = i2 = 0
    mapping = {}
    for c1, c2 in zip(a1, a2):
        if c1 != '-': i1 += 1
        if c2 != '-': i2 += 1
        if c1 != '-' and c2 != '-':
            mapping[i1] = (i2, c1, c2)
    ident = sum(1 for c1, c2 in zip(a1, a2) if c1 != '-' and c2 != '-' and c1 == c2)
    aligned = sum(1 for c1, c2 in zip(a1, a2) if c1 != '-' and c2 != '-')
    print(f'identity {ident}/{aligned} = {100*ident/aligned:.1f}%')
    for pos in [61, 95, 98, 100, 101, 102, 398, 399, 400, 402, 403, 404, 125, 260, 227, 444, 448]:
        print('ERFAD', pos, erfad[pos - 1], '-> DarH', mapping.get(pos))
    # print local alignment around Arg403
    # find column of ERFAD 403
    i1 = 0
    cols = []
    for idx, (c1, c2) in enumerate(zip(a1, a2)):
        if c1 != '-': i1 += 1
        cols.append((idx, i1, c1, c2))
    col403 = [idx for idx, i, c1, c2 in cols if i == 403 and c1 != '-'][0]
    print('local alignment around ERFAD 380-420:')
    print(a1[col403 - 40:col403 + 40])
    print(a2[col403 - 40:col403 + 40])
