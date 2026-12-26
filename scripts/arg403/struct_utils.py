# v1.3 package copy — original: research/erfad-6bt/arg403/struct_utils.py (logic unchanged).
# Pure-Python/NumPy helpers used by the v1.2 Arg403 3D analysis: mmCIF/PDB parsing, Shrake–Rupley SASA,
# Kabsch superposition and sequence helpers. No file paths of its own; imported by align_darh.py and msa_analysis.py.
"""Minimal structure parsing / geometry utilities for #292 Arg403 deep dive.
No BioPython/gemmi dependency available; pure Python + numpy.
"""
import shlex
import math
import numpy as np

AA3to1 = {
    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
    'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
    'THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','SEC':'U','PYL':'O'
}
VDW = {'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'H':1.20,'F':1.47,'CL':1.75,
       'BR':1.85,'I':1.98,'SE':1.90,'FE':1.80,'ZN':1.39,'MG':1.73}
POLAR_ELEMENTS = {'N','O','S'}  # S included as weak polar (Met/Cys)


def parse_cif_atoms(path, model=None):
    lines = open(path).read().splitlines()
    atoms = []
    i = 0
    n = len(lines)
    while i < n:
        if lines[i].strip() == 'loop_':
            j = i + 1
            keys = []
            while j < n and lines[j].strip().startswith('_'):
                keys.append(lines[j].strip())
                j += 1
            if keys and keys[0].startswith('_atom_site.'):
                cols = keys
                k = j
                while k < n:
                    s = lines[k].strip()
                    if s == '#' or s.startswith('loop_') or s.startswith('data_') or s.startswith('_'):
                        break
                    if s:
                        parts = shlex.split(s)
                        if len(parts) == len(cols):
                            d = dict(zip(cols, parts))
                            atoms.append({
                                'group': d.get('_atom_site.group_PDB'),
                                'name': d.get('_atom_site.label_atom_id'),
                                'altloc': d.get('_atom_site.label_alt_id', '.'),
                                'resname': d.get('_atom_site.label_comp_id'),
                                'chain': d.get('_atom_site.auth_asym_id'),
                                'entity': d.get('_atom_site.label_entity_id'),
                                'resid': int(d.get('_atom_site.auth_seq_id')),
                                'label_seq': d.get('_atom_site.label_seq_id'),
                                'x': float(d.get('_atom_site.Cartn_x')),
                                'y': float(d.get('_atom_site.Cartn_y')),
                                'z': float(d.get('_atom_site.Cartn_z')),
                                'occ': float(d.get('_atom_site.occupancy', 1.0)),
                                'b': float(d.get('_atom_site.B_iso_or_equiv', 0.0)),
                                'element': (d.get('_atom_site.type_symbol') or '').upper(),
                                'model': int(d.get('_atom_site.pdbx_PDB_model_num', 1)),
                            })
                    k += 1
                i = k
                continue
            i = j
            continue
        i += 1
    if model is not None:
        atoms = [a for a in atoms if a['model'] == model]
    return atoms


def parse_pdb_atoms(path):
    atoms = []
    for line in open(path):
        if line.startswith(('ATOM  ', 'HETATM')):
            name = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip() or 'A'
            resid = int(line[22:26])
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            occ = float(line[54:60] or 1.0)
            b = float(line[60:66] or 0.0)
            element = line[76:78].strip().upper()
            if not element:
                element = ''.join(c for c in name if c.isalpha())[:1].upper()
            atoms.append({
                'group': line[:6].strip(), 'name': name, 'altloc': line[16].strip() or '.',
                'resname': resname, 'chain': chain, 'resid': resid,
                'x': x, 'y': y, 'z': z, 'occ': occ, 'b': b, 'element': element,
                'model': 1
            })
    return atoms


def coords(arr):
    return np.array([[a['x'], a['y'], a['z']] for a in arr], dtype=float)


def group_by_res(atoms):
    """dict (chain,resid) -> list of atoms (preserves insertion code absent)."""
    out = {}
    for a in atoms:
        key = (a['chain'], a['resid'])
        out.setdefault(key, []).append(a)
    return out


def residue_map(atoms, chain):
    m = {}
    for a in atoms:
        if a['chain'] == chain and a['group'] == 'ATOM':
            m[(a['resid'])] = a['resname']
    return m


def sequence(atoms, chain):
    m = residue_map(atoms, chain)
    return ''.join(AA3to1.get(m[k], 'X') for k in sorted(m))


def kabsch(P, Q):
    """Rotate/translate P to Q (N x 3). Returns R, t, rmsd."""
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    Pr = Pc @ R.T
    rmsd = math.sqrt(((Pr - Qc) ** 2).sum() / len(P))
    t = Q.mean(axis=0) - P.mean(axis=0) @ R.T
    return R, t, rmsd


def apply_transform(X, R, t):
    return X @ R.T + t


def dist(a, b):
    return float(np.linalg.norm(np.array([a['x'] - b['x'], a['y'] - b['y'], a['z'] - b['z']])))


def atom_xyz(a):
    return np.array([a['x'], a['y'], a['z']], dtype=float)


def pairwise_min(res_atoms1, res_atoms2):
    best = None
    for a in res_atoms1:
        for b in res_atoms2:
            d = dist(a, b)
            if best is None or d < best[0]:
                best = (d, a, b)
    return best


def shrake_rupley_sasa(atoms, probe=1.4, n_points=92, selected=None):
    """Return dict index -> SASA (A^2). Uses a Fibonacci sphere."""
    # fibonacci sphere
    i = np.arange(n_points) + 0.5
    phi = np.arccos(1 - 2 * i / n_points)
    theta = np.pi * (1 + 5 ** 0.5) * i
    pts = np.stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)
    X = coords(atoms)
    radii = np.array([VDW.get(a['element'], 1.7) + probe for a in atoms])
    if selected is None:
        selected = list(range(len(atoms)))
    # cell-list neighbor search (avoids N^2 memory)
    maxr = float(radii.max() * 2.0 + 0.01)
    cells = {}
    for idx, p in enumerate(X):
        key = tuple(np.floor(p / maxr).astype(int))
        cells.setdefault(key, []).append(idx)
    sasa = {}
    for i in selected:
        key = tuple(np.floor(X[i] / maxr).astype(int))
        neigh = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in cells.get((key[0] + dx, key[1] + dy, key[2] + dz), ()):
                        if j == i: continue
                        if np.linalg.norm(X[i] - X[j]) < radii[i] + radii[j]:
                            neigh.append(j)
        neigh = np.array(neigh, dtype=int)
        pts_i = X[i] + pts * radii[i]
        mask = np.ones(n_points, dtype=bool)
        if len(neigh):
            # chunk to save memory
            for j in neigh:
                dd = np.sqrt(((pts_i - X[j]) ** 2).sum(1))
                mask &= dd >= radii[j]
                if not mask.any():
                    break
        sasa[i] = mask.sum() / n_points * 4 * np.pi * radii[i] ** 2
    return sasa


def classify_polar(a):
    n = a['name']
    el = a['element']
    if el in ('N', 'O'):
        return True
    if el == 'S' and a['resname'] in ('CYS', 'MET'):
        return not (a['resname'] == 'MET' and n in ('CE',))  # keep SG, SD as weak polar
    return False


def is_charged(resname, name):
    if resname == 'ASP' and name in ('OD1', 'OD2'): return -1
    if resname == 'GLU' and name in ('OE1', 'OE2'): return -1
    if resname == 'LYS' and name == 'NZ': return +1
    if resname == 'ARG' and name in ('NE', 'NH1', 'NH2'): return +1
    if resname == 'HIS' and name in ('ND1', 'NE2'): return +0.5
    return 0


def is_aromatic_ring_atom(resname, name):
    if resname in ('PHE', 'TYR', 'TRP', 'HIS') and name[0] in ('C', 'N') and name not in ('CA', 'C', 'CB') :
        return True
    if resname == 'TRP' and name in ('CD2', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2', 'NE1'):
        return True
    return False
