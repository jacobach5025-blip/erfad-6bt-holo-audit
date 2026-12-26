#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
analyze_af3_suite.py
====================
Reproducibility suite for the ERFAD (FOXRED2) / ERp90 (TXNDC16) / FAD / NADPH
AlphaFold 3 holo-complex audit of Claude Conjecture #292
("Human ERFAD, a flavoprotein known for its role in protein degradation,
  may also brominate tryptophan").

What it recomputes from the raw AlphaFold Server output (mmCIF + summary
confidences JSON + unpaired A3M MSAs):

  1. Model confidence (overall ipTM / pTM / ranking score, chain-pair ipTM and
     PAE_min) for four AlphaFold Server jobs (model 0, plus per-model ranges):
       - full 5-chain complex  ERFAD + ERp90 + NPB-29 + FAD + NADPH   (run 1)
       - full 5-chain complex  replicate                             (run 2)
       - holo 6-mer            ERFAD + NPB(6-mer) + FAD + NADPH
       - no-NADPH control      ERFAD + NPB(6-mer) + FAD
  2. Active-site geometry: FAD(N5)-NADPH(C4N), FAD(C4a)-NADPH(C4N),
     Glu227/Asn223 contacts, the Ile79(CD1)-Phe398(CE1) gate, disulfides,
     chamber-residue distances, GWAS-variant distances.
  3. ERFAD-ERp90 interface (<= 4.5 A): residue counts, closest ERp90 residue
     to FAD-C4a, distances of the three TXNDC16 GWAS substitutions, and the
     interfacial salt-bridge map (discovered + annotated with conservation).
  4. Deep-MSA conservation (first N=2,000 records of the AF3 unpaired MSA,
     including the query; gap-normalised per-position identity), conserved
     neighbour ("hotspot") counts (C-alpha <= 10 A, neighbour identity >= 80 %).
  5. Holo pocket scan around FAD-C4a (grid cavity search with a Bondi-vdW
     clearance criterion), carbon-wall fraction and a formal-charge Coulomb
     proxy, plus straight-line escape-path ray casting (Fibonacci 200 dirs).

Version history
---------------
v1.1 (2026-12-26) -- fix of the escape-ray self-collision bug: in v1.0 the
ray test started from the FAD-C4a atom while the FAD ligand itself was still
part of the collision set, so every direction was blocked at s = 0
(clearance = -1.70 A) and the reported "0 / 200 from FAD-C4a" was an artefact
of self-collision.  ray_escape() now takes an optional exclude_mask and the
FAD-C4a origin is tested with the FAD ligand excluded from the collision set
(origin clearance 2.03 A to the nearest non-FAD atom).  The v1.0 self-inclusive
value is kept in the output only as a documented invalid artefact.  The valid
from_catalytic_cavity_center result (start point in free space, clearance
1.83 A) is unchanged.

Numbering convention
--------------------
All residue numbers reported are UNIPROT FULL-LENGTH numbers
(ERFAD = Q8IWF2, 684 aa; ERp90 = Q9P2K2, 825 aa).
AlphaFold Server was given the mature ectodomains (ERFAD 658 aa = Q8IWF2
27-684; ERp90 798 aa = Q9P2K2 28-825), so the mmCIF auth_seq_id of the ERFAD
chain equals full-length minus 26, and that of the ERp90 chain equals
full-length minus 27.  The script detects the two offsets from chain lengths.

Usage
-----
  python3 scripts/analyze_af3_suite.py \
      --run5    /path/to/af3        \
      --run5b   /path/to/af3_run2   \
      --holo6   /path/to/af3_6mer   \
      --nondp   /path/to/af3_nondp  \
      --msa-erfad /path/to/..._unpaired_msa_chains_a.a3m \
      --msa-erp90 /path/to/..._unpaired_msa_chains_b.a3m \
      --apo-pdb   /path/to/Q8IWF2.pdb \
      --out results/verified_numbers.json \
      --md  results/verified_numbers.md

Only Python 3.9+ and numpy are required.  No AlphaFold Server output is
redistributed in this repository; point the arguments at your own download
from alphafoldserver.com (see terms_of_use.md / NOTICE.md).

AlphaFold Server Output Terms of Use:
This information is subject to AlphaFold Server Output Terms of Use found at
https://alphafoldserver.com/output-terms
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import sys
from collections import defaultdict

import numpy as np

# --------------------------------------------------------------------------
# Constants (UniProt, human)
# --------------------------------------------------------------------------
ERFAD_FULL_LEN = 684      # Q8IWF2
ERP90_FULL_LEN = 825      # Q9P2K2
ERFAD_MATURE_LEN = 658    # Q8IWF2 27-684  -> offset 26
ERP90_MATURE_LEN = 798    # Q9P2K2 28-825  -> offset 27
NUCLEOPHILE_OFFSET = {"ERFAD": ERFAD_FULL_LEN - ERFAD_MATURE_LEN,
                      "ERP90": ERP90_FULL_LEN - ERP90_MATURE_LEN}

# Bondi van der Waals radii (A) for heavy atoms present in AF3 output
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}

# Formal-charge Coulomb proxy (e / A): partial charges on ionisable atoms only
CHARGE_SCHEME = {
    ("ARG", "NH1"): 0.5, ("ARG", "NH2"): 0.5,
    ("LYS", "NZ"): 1.0,
    ("ASP", "OD1"): -0.5, ("ASP", "OD2"): -0.5,
    ("GLU", "OE1"): -0.5, ("GLU", "OE2"): -0.5,
    ("HIS", "ND1"): 0.25, ("HIS", "NE2"): 0.25,
}

INDOLE = {"NE1", "CD1", "CE2", "CG", "CD2", "CE3", "CZ2", "CZ3", "CH2"}

# Focal residues (UniProt full-length numbering)
CHAMBER_RESIDUES = [79, 80, 99, 100, 223, 227, 260, 341, 400, 403, 398]
CATALYTIC_8 = [79, 80, 99, 100, 223, 227, 260, 400]
NPB_PATCH_10 = [242, 270, 278, 279, 280, 281, 298, 326, 327, 328]
RELAY = [403, 98, 101, 102, 402, 404, 100, 400]
ERP90_HOTSPOT = [134, 173, 174, 177, 178, 180, 189]
GWAS_ERP90 = [180, 186, 564]
GWAS_ERFAD = [336, 177]


# --------------------------------------------------------------------------
# mmCIF / JSON parsing
# --------------------------------------------------------------------------
def parse_mmcif(path):
    """Minimal mmCIF atom_site parser -> dict of numpy arrays + metadata."""
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                p = line.split()
                atoms.append((
                    p[0],                                  # group (ATOM/HETATM)
                    p[2],                                  # element symbol
                    p[3].strip('"'),                       # atom name
                    p[5],                                  # residue name (comp)
                    p[6],                                  # label_asym_id (chain)
                    int(p[15]) if p[15].lstrip("-").isdigit() else None,  # auth_seq_id
                    float(p[10]), float(p[11]), float(p[12]),  # xyz
                    float(p[14]),                          # pLDDT (B-factor column)
                ))
    if not atoms:
        raise ValueError("no atoms parsed from %s" % path)
    d = {
        "group": np.array([a[0] for a in atoms]),
        "elem": np.array([a[1] for a in atoms]),
        "atom": np.array([a[2] for a in atoms]),
        "comp": np.array([a[3] for a in atoms]),
        "chain": np.array([a[4] for a in atoms]),
        "seqid": np.array([a[5] if a[5] is not None else -999 for a in atoms], dtype=int),
        "xyz": np.array([[a[6], a[7], a[8]] for a in atoms], dtype=float),
        "plddt": np.array([a[9] for a in atoms], dtype=float),
        "n_atoms": len(atoms),
    }
    return d


def residue_key(atom):
    return (atom["comp"], atom["chain"], int(atom["seqid"]))


def find_run_files(directory):
    """Locate *_model_{i}.cif and *_summary_confidences_{i}.json in a run dir."""
    out = {}
    for i in range(5):
        cifs = sorted(glob.glob(os.path.join(directory, "*_model_%d.cif" % i)))
        confs = sorted(glob.glob(os.path.join(directory, "*_summary_confidences_%d.json" % i)))
        if cifs and confs:
            out[i] = (cifs[0], confs[0])
    if 0 not in out:
        raise SystemExit("No *_model_0.cif / *_summary_confidences_0.json in %s" % directory)
    return out


# --------------------------------------------------------------------------
# Distance helpers
# --------------------------------------------------------------------------
def dist(a, b):
    return float(np.linalg.norm(np.asarray(a) - np.asarray(b)))


def min_dist(pts_a, pts_b):
    pts_a = np.asarray(pts_a, dtype=float).reshape(-1, 3)
    pts_b = np.asarray(pts_b, dtype=float).reshape(-1, 3)
    d = np.linalg.norm(pts_a[:, None, :] - pts_b[None, :, :], axis=2)
    return float(d.min())


class Structure:
    """Thin helper over a parsed mmCIF with ERFAD/ERp90 full-length numbering."""

    def __init__(self, cif_path):
        self.atoms = parse_mmcif(cif_path)
        a = self.atoms
        self.chains = sorted(set(a["chain"].tolist()))
        self.chain_len = {}
        self.role = {}
        for ch in self.chains:
            m = a["chain"] == ch
            comps = set(a["comp"][m].tolist())
            res = set(zip(a["comp"][m].tolist(), a["seqid"][m].tolist()))
            self.chain_len[ch] = len(res)
            if "FAD" in comps and len(res) == 1:
                self.role[ch] = "FAD"
            elif "NDP" in comps and len(res) == 1:
                self.role[ch] = "NDP"
            elif len(res) >= 500:
                if len(res) == ERFAD_MATURE_LEN:
                    self.role[ch] = "ERFAD"
                    self.erfad_chain = ch
                elif len(res) == ERP90_MATURE_LEN:
                    self.role[ch] = "ERP90"
                    self.erp90_chain = ch
                else:
                    self.role[ch] = "PROTEIN"
            else:
                self.role[ch] = "PEPTIDE"
                self.peptide_chain = ch
        self.offset = {}
        for ch, role in self.role.items():
            if role == "ERFAD":
                self.offset[ch] = NUCLEOPHILE_OFFSET["ERFAD"]
            elif role == "ERP90":
                self.offset[ch] = NUCLEOPHILE_OFFSET["ERP90"]
        self.erfad_chain = getattr(self, "erfad_chain", None)
        self.erp90_chain = getattr(self, "erp90_chain", None)
        self.peptide_chain = getattr(self, "peptide_chain", None)

    # --- selection helpers ------------------------------------------------
    def residues(self, chain=None, role=None):
        a = self.atoms
        if chain is None and role is not None:
            for ch, r in self.role.items():
                if r == role:
                    chain = ch
                    break
        m = a["chain"] == chain
        keys = {}
        for i in np.where(m)[0]:
            keys.setdefault((a["comp"][i], int(a["seqid"][i])), []).append(int(i))
        return keys

    def res_idx(self, chain, seq_full):
        """Atom indices of a residue given in full-length numbering (protein chains)."""
        a = self.atoms
        cif_num = seq_full - self.offset.get(chain, 0)
        return np.where((a["chain"] == chain) & (a["seqid"] == cif_num))[0]

    def res_xyz(self, chain, seq_full, atom_name=None):
        idx = self.res_idx(chain, seq_full)
        if atom_name is not None:
            idx = idx[self.atoms["atom"][idx] == atom_name]
        return self.atoms["xyz"][idx]

    def ligand(self, comp):
        a = self.atoms
        return np.where(a["comp"] == comp)[0]


def named_atom(st, chain, seq_full, atom_name):
    idx = st.res_idx(chain, seq_full)
    idx = idx[st.atoms["atom"][idx] == atom_name]
    if len(idx) == 0:
        return None
    return st.atoms["xyz"][idx[0]]


# --------------------------------------------------------------------------
# 1. Confidence summary
# --------------------------------------------------------------------------
def pair_value(sc, c1, c2, key):
    ids = sc["chain_ids"]
    i, j = ids.index(c1), ids.index(c2)
    return sc[key][i][j]


def confidence_block(run_dir):
    files = find_run_files(run_dir)
    out = {"models": {}}
    for i, (cif, conf) in files.items():
        sc = json.load(open(conf))
        st = Structure(cif)
        pairs = {}
        for (c1, c2) in [("ERFAD", "FAD"), ("ERFAD", "NDP"), ("ERFAD", "ERP90"),
                         ("FAD", "NDP"), ("ERFAD", "PEPTIDE"), ("ERP90", "FAD")]:
            ch1 = getattr(st, c1.lower() + "_chain", None) if c1 != "FAD" and c1 != "NDP" else None
            if c1 in ("FAD", "NDP"):
                ch1 = next((c for c, r in st.role.items() if r == c1), None)
            if c2 in ("FAD", "NDP"):
                ch2 = next((c for c, r in st.role.items() if r == c2), None)
            else:
                ch2 = getattr(st, c2.lower() + "_chain", None)
            if ch1 is None or ch2 is None or ch1 not in sc["chain_ids"] or ch2 not in sc["chain_ids"]:
                continue
            pairs["%s-%s" % (c1, c2)] = {
                "iptm": pair_value(sc, ch1, ch2, "chain_pair_iptm"),
                "pae_min": min(pair_value(sc, ch1, ch2, "chain_pair_pae_min"),
                               pair_value(sc, ch2, ch1, "chain_pair_pae_min")),
                "pae_min_directed": [pair_value(sc, ch1, ch2, "chain_pair_pae_min"),
                                     pair_value(sc, ch2, ch1, "chain_pair_pae_min")],
            }
        geom = geometry_block(st)
        out["models"][i] = {
            "overall": {k: sc.get(k) for k in ("iptm", "ptm", "ranking_score",
                                                "has_clash", "fraction_disordered")},
            "chain_ids": sc["chain_ids"],
            "chain_iptm": sc.get("chain_iptm"),
            "chain_ptm": sc.get("chain_ptm"),
            "roles": st.role,
            "pairs": pairs,
            "geometry": geom,
        }
    return out


# --------------------------------------------------------------------------
# 2. Geometry
# --------------------------------------------------------------------------
def geometry_block(st):
    a = st.atoms
    out = {}
    fad = st.ligand("FAD")
    ndp = st.ligand("NDP")
    if len(fad) == 0:
        return out
    c4x = a["xyz"][fad[a["atom"][fad] == "C4X"][0]]
    n5 = a["xyz"][fad[a["atom"][fad] == "N5"][0]]
    out["plddt_FAD_C4a"] = float(a["plddt"][fad[a["atom"][fad] == "C4X"][0]])
    out["FAD_C4a_xyz"] = [round(float(x), 3) for x in c4x]

    e = st.erfad_chain
    # gate
    cd1 = named_atom(st, e, 79, "CD1")
    ce1 = named_atom(st, e, 398, "CE1")
    if cd1 is not None and ce1 is not None:
        out["gate_I79_CD1_F398_CE1"] = round(dist(cd1, ce1), 2)
    out["I79_to_C4a"] = round(min_dist(st.res_xyz(e, 79), c4x), 2) if len(st.res_idx(e, 79)) else None
    out["F398_to_C4a"] = round(min_dist(st.res_xyz(e, 398), c4x), 2) if len(st.res_idx(e, 398)) else None

    if len(ndp):
        c4n_i = ndp[a["atom"][ndp] == "C4N"][0]
        c4n = a["xyz"][c4n_i]
        out["plddt_NDP_C4N"] = float(a["plddt"][c4n_i])
        out["FAD_N5_to_NDP_C4N"] = round(dist(n5, c4n), 2)
        out["FAD_C4a_to_NDP_C4N"] = round(dist(c4x, c4n), 2)
        out["E227_to_NDP_C4N"] = round(min_dist(st.res_xyz(e, 227), c4n), 2)
        out["N223_to_NDP_C4N"] = round(min_dist(st.res_xyz(e, 223), c4n), 2)
        out["I336_to_NDP_C4N"] = round(min_dist(st.res_xyz(e, 336), c4n), 2)

    # disulfides (SG-SG)
    for a1, b1, tag in [(34, 175, "C34_C175"), (601, 615, "C601_C615")]:
        x = st.res_xyz(e, a1, "SG")
        y = st.res_xyz(e, b1, "SG")
        if len(x) and len(y):
            out["disulfide_" + tag] = round(dist(x[0], y[0]), 2)
    if st.erp90_chain is not None:
        p = st.erp90_chain
        for a1, b1, tag in [(84, 93, "C84_C93"), (216, 226, "C216_C226"), (449, 456, "C449_C456")]:
            x = st.res_xyz(p, a1, "SG")
            y = st.res_xyz(p, b1, "SG")
            if len(x) and len(y):
                out["ERp90_disulfide_" + tag] = round(dist(x[0], y[0]), 2)

    # chamber residues -> FAD-C4a
    chamber = {}
    for r in CHAMBER_RESIDUES:
        if len(st.res_idx(e, r)):
            chamber[str(r)] = round(min_dist(st.res_xyz(e, r), c4x), 2)
    out["chamber_to_C4a"] = chamber

    # GWAS loci
    gwas = {}
    for r in GWAS_ERFAD:
        idx = st.res_idx(e, r)
        if len(idx):
            gwas[str(r)] = {"to_C4a": round(min_dist(st.res_xyz(e, r), c4x), 2)}
            if len(ndp):
                gwas[str(r)]["to_NDP_C4N"] = round(min_dist(st.res_xyz(e, r), c4n), 2)
    out["ERFAD_gwas"] = gwas

    # peptide W1
    if st.peptide_chain is not None:
        pc = st.peptide_chain
        comp, seq = a["comp"], a["seqid"]
        w1 = np.where((a["chain"] == pc) & (seq == seq[a["chain"] == pc].min()))[0]
        names = a["atom"][w1]
        indole = w1[np.isin(names, list(INDOLE))]
        if len(indole):
            out["peptide_length"] = int(len(set(seq[a["chain"] == pc].tolist())))
            out["peptide_W1_indole_to_C4a"] = round(min_dist(a["xyz"][indole], c4x), 2)
            out["peptide_W1_all_to_C4a"] = round(min_dist(a["xyz"][w1], c4x), 2)
    return out


# --------------------------------------------------------------------------
# 3. Interface (ERFAD vs ERp90)
# --------------------------------------------------------------------------
def interface_block(st, id_erfad=None, id_erp90=None):
    a = st.atoms
    e, p = st.erfad_chain, st.erp90_chain
    if p is None:
        return {}
    idx_e = np.where(a["chain"] == e)[0]
    idx_p = np.where(a["chain"] == p)[0]
    xe, xp = a["xyz"][idx_e], a["xyz"][idx_p]
    # residue-level contact map <= 4.5 A using a cell list on the ERp90 side
    cell = 5.0
    grid = defaultdict(list)
    for j in range(len(idx_p)):
        key = tuple(np.floor(xp[j] / cell).astype(int))
        grid[key].append(j)
    contact_e, contact_p = set(), set()
    cutoff = 4.5
    for i in range(len(idx_e)):
        ci = tuple(np.floor(xe[i] / cell).astype(int))
        found = False
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in grid.get((ci[0] + dx, ci[1] + dy, ci[2] + dz), ()):
                        if np.linalg.norm(xe[i] - xp[j]) <= cutoff:
                            contact_e.add((a["comp"][idx_e[i]], int(a["seqid"][idx_e[i]])))
                            contact_p.add((a["comp"][idx_p[j]], int(a["seqid"][idx_p[j]])))
                            found = True
                            if found:
                                pass
    out = {
        "cutoff_A": cutoff,
        "n_ERFAD_residues": len(contact_e),
        "n_ERp90_residues": len(contact_p),
    }
    # closest ERp90 atom to FAD-C4a
    fad = st.ligand("FAD")
    c4x = a["xyz"][fad[a["atom"][fad] == "C4X"][0]]
    d = np.linalg.norm(xp - c4x, axis=1)
    j = int(d.argmin())
    out["ERp90_closest_to_C4a"] = {
        "residue": "%s%d" % (a["comp"][idx_p[j]], int(a["seqid"][idx_p[j]]) + st.offset[p]),
        "atom": str(a["atom"][idx_p[j]]),
        "distance": round(float(d[j]), 2),
    }
    # GWAS ERp90 variants
    g = {}
    for r in GWAS_ERP90:
        idx = st.res_idx(p, r)
        if not len(idx):
            continue
        dres = np.linalg.norm(xe[:, None, :] - a["xyz"][idx][None, :, :], axis=2)
        flat = int(dres.argmin())
        i_e, i_p = divmod(flat, dres.shape[1])
        g[str(r)] = {
            "to_C4a": round(min_dist(a["xyz"][idx], c4x), 2),
            "nearest_ERFAD_residue": "%s%d" % (a["comp"][idx_e[i_e]],
                                               int(a["seqid"][idx_e[i_e]]) + st.offset[e]),
            "nearest_ERFAD_distance": round(float(dres.min()), 2),
        }
        if id_erp90 is not None:
            g[str(r)]["conservation_pct"] = round(100 * id_erp90[r - 1 - st.offset[p]], 1)
    out["ERp90_gwas"] = g

    # ---------- interfacial salt bridges (charged side-chain pairs <= 4.0 A)
    pos = {"ARG", "LYS"}
    neg = {"ASP", "GLU"}
    atom_charge_idx = []
    for j in range(len(idx_p)):
        q = CHARGE_SCHEME.get((a["comp"][idx_p[j]], a["atom"][idx_p[j]]), 0.0)
        if q != 0:
            atom_charge_idx.append((j, q))
    charged_e = np.where(np.isin(a["comp"][idx_e], list(pos | neg)))[0]
    charged_e_atoms = np.where(np.isin(a["comp"][idx_e], list(pos | neg)))[0]
    # brute-force but only between charged atoms
    qe = np.array([CHARGE_SCHEME.get((a["comp"][idx_e[i]], a["atom"][idx_e[i]]), 0.0)
                   for i in range(len(idx_e))])
    qp = np.array([CHARGE_SCHEME.get((a["comp"][idx_p[j]], a["atom"][idx_p[j]]), 0.0)
                   for j in range(len(idx_p))])
    sel_e = np.where(qe != 0)[0]
    sel_p = np.where(qp != 0)[0]
    if len(sel_e) and len(sel_p):
        dmat = np.linalg.norm(xe[sel_e][:, None, :] - xp[sel_p][None, :, :], axis=2)
        sb = {}
        for ii in range(len(sel_e)):
            for jj in range(len(sel_p)):
                if qe[sel_e[ii]] * qp[sel_p[jj]] >= 0:
                    continue
                dd = float(dmat[ii, jj])
                if dd <= 4.0:
                    re_ = (a["comp"][idx_e[sel_e[ii]]], int(a["seqid"][idx_e[sel_e[ii]]]) + st.offset[e])
                    rp = (a["comp"][idx_p[sel_p[jj]]], int(a["seqid"][idx_p[sel_p[jj]]]) + st.offset[p])
                    k = (re_, rp)
                    if k not in sb or dd < sb[k]["distance"]:
                        sb[k] = {
                            "ERFAD": "%s%d" % re_,
                            "ERp90": "%s%d" % rp,
                            "atom_pair": "%s-%s" % (a["atom"][idx_e[sel_e[ii]]], a["atom"][idx_p[sel_p[jj]]]),
                            "distance": round(dd, 2),
                        }
        rows = sorted(sb.values(), key=lambda r: r["distance"])
        for r in rows:
            if id_erfad is not None:
                n = int(re.search(r"(\d+)$", r["ERFAD"]).group(1))
                r["ERFAD_conservation_pct"] = round(100 * id_erfad[n - 1 - st.offset[e]], 1)
            if id_erp90 is not None:
                n = int(re.search(r"(\d+)$", r["ERp90"]).group(1))
                r["ERp90_conservation_pct"] = round(100 * id_erp90[n - 1 - st.offset[p]], 1)
        out["salt_bridges_le4A"] = rows
    return out


# --------------------------------------------------------------------------
# 4. Deep-MSA conservation
# --------------------------------------------------------------------------
def read_a3m(path, n_records):
    seqs, cur = [], None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur is not None:
                    seqs.append(cur)
                cur = ""
                if len(seqs) >= n_records:
                    break
            elif cur is not None:
                cur += line
        if cur is not None and len(seqs) < n_records and cur:
            seqs.append(cur)
    return seqs[:n_records]


def strip_insertions(seq):
    return "".join(c for c in seq if c.isupper() or c == "-")


def conservation_profile(a3m_path, n_records=2000):
    """Gap-normalised per-position identity vs the query (first record)."""
    seqs = read_a3m(a3m_path, n_records)
    query = strip_insertions(seqs[0])
    rows = [strip_insertions(s) for s in seqs]
    L = len(query)
    ident, gap = [], []
    for i in range(L):
        col = [r[i] for r in rows if len(r) > i]
        non = [c for c in col if c != "-"]
        gap.append(1.0 - len(non) / max(1, len(col)))
        ident.append(sum(1 for c in non if c == query[i]) / max(1, len(non)))
    return query, np.array(ident), np.array(gap), len(rows)


def conserved_neighbour_counts(st, chain, ident, offset, cutoff=10.0, thr=0.80):
    a = st.atoms
    ca = {}
    for i in np.where((a["chain"] == chain) & (a["atom"] == "CA"))[0]:
        ca[int(a["seqid"][i])] = a["xyz"][i]
    nums = sorted(ca)
    coords = np.array([ca[n] for n in nums])
    dmat = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
    counts = {}
    for ii, n in enumerate(nums):
        full = n + offset
        if full - 1 >= len(ident):
            continue
        k = 0
        for jj, m in enumerate(nums):
            if ii == jj or dmat[ii, jj] > cutoff:
                continue
            if (m - 1) < len(ident) and ident[m - 1] >= thr:
                k += 1
        counts[full] = k
    return counts


def conservation_block(msa_erfad, msa_erp90, st, n_records=2000):
    out = {}
    qA, idA, gA, nA = conservation_profile(msa_erfad, n_records)
    qB, idB, gB, nB = conservation_profile(msa_erp90, n_records)
    oA = st.offset[st.erfad_chain]
    oB = st.offset[st.erp90_chain]

    def pct(arr, i):
        return round(100 * float(arr[i]), 1)

    out["ERFAD"] = {
        "n_records": nA, "length": len(qA),
        "mean_identity_pct": round(100 * float(idA.mean()), 1),
        "median_identity_pct": round(100 * float(np.median(idA)), 1),
    }
    out["ERp90"] = {
        "n_records": nB, "length": len(qB),
        "mean_identity_pct": round(100 * float(idB.mean()), 1),
        "median_identity_pct": round(100 * float(np.median(idB)), 1),
    }

    def block(seq, ident, gap, off, residues):
        rows = []
        for r in residues:
            i = r - 1 - off
            rows.append({"residue": r, "identity_pct": pct(ident, i), "gap_pct": round(100 * float(gap[i]), 0)})
        return rows

    cat = block(qA, idA, gA, oA, CATALYTIC_8)
    patch = block(qA, idA, gA, oA, NPB_PATCH_10)
    out["ERFAD"]["catalytic_8"] = cat
    out["ERFAD"]["catalytic_8_mean_pct"] = round(float(np.mean([c["identity_pct"] for c in cat])), 1)
    out["ERFAD"]["npb_patch_10"] = patch
    out["ERFAD"]["npb_patch_10_mean_pct"] = round(float(np.mean([c["identity_pct"] for c in patch])), 1)
    out["ERFAD"]["relay_axis"] = block(qA, idA, gA, oA, RELAY)
    out["ERFAD"]["interface_residues"] = block(qA, idA, gA, oA, [582, 583, 556, 353, 590, 610, 547, 622])
    out["ERp90"]["hotspot_cluster"] = block(qB, idB, gB, oB, ERP90_HOTSPOT)
    out["ERp90"]["gwas_variants"] = block(qB, idB, gB, oB, GWAS_ERP90)
    out["ERp90"]["salt_bridge_partners"] = block(qB, idB, gB, oB, [373, 753, 96, 740, 738, 454])

    # conserved-neighbour hotspot counts
    cnA = conserved_neighbour_counts(st, st.erfad_chain, idA, oA)
    cnB = conserved_neighbour_counts(st, st.erp90_chain, idB, oB)
    out["ERFAD"]["conserved_neighbour_counts"] = {str(r): cnA.get(r) for r in [403, 98, 101, 102, 402, 404, 399, 40]}
    out["ERp90"]["conserved_neighbour_counts"] = {str(r): cnB.get(r) for r in ERP90_HOTSPOT + [636, 130]}
    rankedB = sorted([(cnB.get(f, 0), f) for f in cnB if idB[f - 1 - oB] >= 0.80], reverse=True)[:10]
    out["ERp90"]["top_conserved_hotspots"] = [
        {"residue": f, "identity_pct": pct(idB, f - 1 - oB), "conserved_neighbours": c} for c, f in rankedB]
    rankedA = sorted([(cnA.get(f, 0), f) for f in cnA if idA[f - 1 - oA] >= 0.80], reverse=True)[:10]
    out["ERFAD"]["top_conserved_hotspots"] = [
        {"residue": f, "identity_pct": pct(idA, f - 1 - oA), "conserved_neighbours": c} for c, f in rankedA]
    return out, idA, idB


# --------------------------------------------------------------------------
# 5. Pocket scan, cavity metrics, escape rays
# --------------------------------------------------------------------------
def vdw_radii(st, keep_mask):
    return np.array([VDW.get(e, 1.70) for e in st.atoms["elem"][keep_mask]])


def pocket_scan(st, grid_step=0.25, clearance_min=1.65, cluster_radius=2.0,
                wall_cutoff=4.5, charge_cutoff=15.0, n_report=8):
    """Grid cavity search round FAD-C4a (holo state, peptide chain excluded)."""
    a = st.atoms
    keep = (a["chain"] != (st.peptide_chain or "")) if st.peptide_chain else np.ones(len(a["atom"]), bool)
    xyz = a["xyz"][keep]
    elem = a["elem"][keep]
    comp = a["comp"][keep]
    atom = a["atom"][keep]
    seqid = a["seqid"][keep]
    chain = a["chain"][keep]
    rad = np.array([VDW.get(e, 1.70) for e in elem])
    fad_idx = np.where(comp == "FAD")[0]
    c4a_i = fad_idx[atom[fad_idx] == "C4X"][0]
    c4x = xyz[c4a_i]

    near = np.linalg.norm(xyz - c4x, axis=1) < 14.0
    xyz_n, rad_n = xyz[near], rad[near]

    # ---- grid scan ------------------------------------------------------
    axis = np.arange(-10.0, 10.0001, grid_step)
    gx, gy, gz = np.meshgrid(axis, axis, axis, indexing="ij")
    pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)
    dc = np.linalg.norm(pts, axis=1)
    sel = (dc >= 3.0) & (dc <= 10.0)
    pts, dc = pts[sel], dc[sel]
    # chunked clearance evaluation
    clr = np.empty(len(pts))
    for s in range(0, len(pts), 4000):
        p = pts[s:s + 4000] + c4x
        d = np.linalg.norm(p[:, None, :] - xyz_n[None, :, :], axis=2) - rad_n[None, :]
        clr[s:s + 4000] = d.min(axis=1)
    keep_pts = clr >= clearance_min
    pts_k, dc_k, clr_k = pts[keep_pts], dc[keep_pts], clr[keep_pts]
    order = np.argsort(-clr_k)
    clusters = []      # list of dict(center=abs xyz, pts=indices)
    assigned = np.zeros(len(pts_k), bool)
    for oi in order:
        if assigned[oi]:
            continue
        center = pts_k[oi] + c4x
        member = (~assigned) & (np.linalg.norm(pts_k + c4x - center, axis=1) <= cluster_radius)
        assigned |= member
        clusters.append({"center": center, "members": np.where(member)[0]})

    # ---- free-atom charge list for Coulomb proxy ------------------------
    q = np.array([CHARGE_SCHEME.get((c, an), 0.0) for c, an in zip(comp, atom)])

    cavities = []
    for ci, c in enumerate(clusters[:n_report]):
        mem = c["members"]
        best = mem[np.argmax(clr_k[mem])]
        rep = pts_k[best] + c4x
        dd = np.linalg.norm(xyz - rep, axis=1)
        wall = dd <= wall_cutoff
        wall_res = []
        for i in np.where(wall)[0]:
            if comp[i] in ("FAD", "NDP"):
                nm = str(comp[i])
            else:
                nm = "%s%d" % (comp[i], int(seqid[i]) + st.offset.get(chain[i], 0))
            if nm not in wall_res:
                wall_res.append(nm)
        cwall = float(np.mean(elem[wall] == "C")) if wall.sum() else float("nan")
        qsel = dd <= charge_cutoff
        es = float(np.sum(q[qsel] / dd[qsel])) if qsel.sum() else 0.0
        cavities.append({
            "rank": ci + 1,
            "clearance_A": round(float(clr_k[best]), 2),
            "dist_to_FAD_C4a_A": round(float(np.linalg.norm(rep - c4x)), 2),
            "center_offset_from_C4a": [round(float(x), 2) for x in (rep - c4x)],
            "n_grid_points": int(len(mem)),
            "wall_atoms": int(wall.sum()),
            "carbon_wall_pct": round(100 * cwall, 1),
            "electrostatic_proxy_e_per_A": round(es, 3),
            "wall_residues": wall_res,
        })

    # ---- straight-line escape rays (Fibonacci 200 directions) ------------
    def fib_dirs(n=200):
        ga = math.pi * (3 - math.sqrt(5))
        out = []
        for i in range(n):
            y = 1 - 2 * (i + 0.5) / n
            r = math.sqrt(1 - y * y)
            th = ga * i
            out.append(np.array([r * math.cos(th), y, r * math.sin(th)]))
        return out

    dirs = fib_dirs(200)
    steps = np.arange(0.0, 20.0001, 0.25)

    def ray_escape(origin, exclude_mask=None, excluded_label="none"):
        """Straight-line escape test from `origin` (Fibonacci 200 dirs).

        v1.1: `exclude_mask` (boolean over the pocket-scan atoms, True = ignore)
        removes atoms from the collision set.  Without it a ray started exactly
        on a ligand atom (FAD-C4a) collides with its own atom at s = 0
        (clearance -1.70 A) and is wrongly reported as blocked in all 200
        directions.  `origin_clearance_A` is the clearance of the start point
        against the atoms that are actually tested, so a ray test is only
        meaningful when it is >= 1.2 A (the per-sample escape criterion).
        """
        if exclude_mask is None:
            exyz, erad = xyz, rad
        else:
            sel = ~np.asarray(exclude_mask, dtype=bool)
            exyz, erad = xyz[sel], rad[sel]
        start_clearance = float(np.min(np.linalg.norm(exyz - origin, axis=1) - erad))
        escapes, reach = 0, []
        for d in dirs:
            ok, last = True, 0.0
            for s in steps:
                p = origin + d * s
                if float(np.min(np.linalg.norm(exyz - p, axis=1) - erad)) >= 1.2:
                    last = s
                else:
                    ok = False
                    break
            escapes += int(ok)
            reach.append(last)
        return {"escaped": int(escapes), "n_dirs": 200,
                "origin_clearance_A": round(start_clearance, 2),
                "excluded_atoms": excluded_label,
                "median_free_reach_A": round(float(np.median(reach)), 2),
                "max_free_reach_A": round(float(np.max(reach)), 2)}

    # the "catalytic chamber" is the reported cavity closest to FAD-C4a
    chamber = min(cavities, key=lambda c: c["dist_to_FAD_C4a_A"]) if cavities else None
    fad_mask = comp == "FAD"            # FAD ligand atoms of the collision set
    rays = {}
    # v1.1: the FAD-C4a origin IS a FAD atom, so the FAD ligand itself is
    # excluded from the collision set (nearest non-FAD atom: NDP N7N, 2.03 A).
    rays["from_FAD_C4a"] = ray_escape(c4x, exclude_mask=fad_mask,
                                       excluded_label="FAD ligand atoms")
    if chamber is not None:
        origin = c4x + np.array(chamber["center_offset_from_C4a"])
        # start point is in free space (clearance 1.83 A): no exclusion needed
        rays["from_catalytic_cavity_center"] = ray_escape(
            origin, excluded_label="none (origin in free space)")
    # v1.0 legacy value, kept only to document the self-collision artefact:
    # the origin atom is in the collision set, clearance at s = 0 is -1.70 A.
    rays["from_FAD_C4a_self_collision_INVALID_v1.0"] = ray_escape(
        c4x, excluded_label="none (INVALID: origin atom in collision set)")
    return {"parameters": {"grid_step_A": grid_step, "clearance_min_A": clearance_min,
                           "cluster_radius_A": cluster_radius, "wall_cutoff_A": wall_cutoff,
                           "charge_cutoff_A": charge_cutoff,
                           "vdw_radii": VDW, "charge_scheme": "formal charges on ionisable atoms",
                           "escape_ray_clearance_criterion_A": 1.2,
                           "escape_ray_version": "v1.1 (FAD ligand excluded for the FAD-C4a origin)"},
            "cavities": cavities,
            "catalytic_chamber_rank": chamber["rank"] if chamber else None,
            "escape_rays": rays}


# --------------------------------------------------------------------------
# Apo gate
# --------------------------------------------------------------------------
def apo_gate_distance(pdb_path):
    coords = {}
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                name = line[12:16].strip()
                res = line[17:20].strip()
                seq = int(line[22:26])
                if (seq, name) in [(79, "CD1"), (398, "CE1")]:
                    coords[(seq, name)] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if len(coords) == 2:
        return round(dist(coords[(79, "CD1")], coords[(398, "CE1")]), 2)
    return None


# --------------------------------------------------------------------------
# Aggregation and reporting
# --------------------------------------------------------------------------
def per_model_range(run_block, path):
    vals = []
    for m, mb in run_block["models"].items():
        v = mb
        for k in path:
            v = v.get(k) if isinstance(v, dict) else None
        if v is not None:
            vals.append(v)
    if not vals:
        return None
    return [min(vals), max(vals)]


def summarise_run(run):
    m0 = run["models"][0]
    s = {
        "overall_model0": m0["overall"],
        "pairs_model0": m0["pairs"],
    }
    rng = {}
    for key in ["gate_I79_CD1_F398_CE1", "FAD_N5_to_NDP_C4N", "FAD_C4a_to_NDP_C4N",
                "E227_to_NDP_C4N", "peptide_W1_indole_to_C4a"]:
        r = per_model_range(run, ["geometry", key])
        if r:
            rng[key] = [round(r[0], 2), round(r[1], 2)]
    s["geometry_ranges_models_0_4"] = rng
    s["overall_iptm_range"] = per_model_range(run, ["overall", "iptm"])
    return s


def build_report(args):
    report = {"inputs": {k: getattr(args, k) for k in
                         ["run5", "run5b", "holo6", "nondp", "msa_erfad", "msa_erp90", "apo_pdb"]}}
    runs = {}
    for name, d in [("full5_run1", args.run5), ("full5_run2", args.run5b),
                    ("holo6", args.holo6), ("nondp", args.nondp)]:
        if d:
            runs[name] = confidence_block(d)
    report["runs"] = {k: summarise_run(v) for k, v in runs.items()}

    holo6 = runs.get("holo6")
    run5 = runs.get("full5_run1")

    # conservation
    if args.msa_erfad and args.msa_erp90 and run5 is not None:
        cif0 = find_run_files(args.run5)[0][0]
        st = Structure(cif0)
        cons, idA, idB = conservation_block(args.msa_erfad, args.msa_erp90, st, args.n_msa)
        report["conservation"] = cons
        report["interface"] = interface_block(st, idA, idB)
    else:
        cons, idA, idB = None, None, None

    if args.apo_pdb and os.path.exists(args.apo_pdb):
        report["apo_gate_I79_CD1_F398_CE1"] = apo_gate_distance(args.apo_pdb)

    if holo6 is not None:
        cif6 = find_run_files(args.holo6)[0][0]
        st6 = Structure(cif6)
        report["pocket_scan_holo6"] = pocket_scan(
            st6, grid_step=args.cavity_grid, clearance_min=args.cavity_threshold)
    return report


def md_report(rep):
    L = []
    A = L.append
    A("# Verified numbers (auto-generated by scripts/analyze_af3_suite.py)\n")
    A("All residue numbers are UniProt full-length (ERFAD Q8IWF2; ERp90 Q9P2K2).\n")
    A("## 1. AlphaFold 3 runs — model 0\n")
    A("| Run | overall ipTM | pTM | ranking | ipTM range (m0–4) |")
    A("| --- | --- | --- | --- | --- |")
    for k, r in rep["runs"].items():
        o = r["overall_model0"]
        A("| %s | %.2f | %.2f | %.2f | %s |" % (
            k, o["iptm"], o["ptm"], o["ranking_score"],
            "%.2f–%.2f" % tuple(r["overall_iptm_range"]) if r.get("overall_iptm_range") else "–"))
    A("")
    A("### chain-pair ipTM (PAE_min, Å)\n")
    keys = ["ERFAD-FAD", "ERFAD-NDP", "ERFAD-ERP90", "FAD-NDP", "ERFAD-PEPTIDE"]
    head = "| Run | " + " | ".join(keys) + " |"
    A(head)
    A("|" + " --- |" * (len(keys) + 1))
    for k, r in rep["runs"].items():
        cells = []
        for kk in keys:
            p = r["pairs_model0"].get(kk)
            cells.append("%.2f (%.2f)" % (p["iptm"], p["pae_min"]) if p else "–")
        A("| %s | %s |" % (k, " | ".join(cells)))
    A("")
    A("## 2. Geometry (model 0)\n")
    A("| Run | N5–C4N | C4a–C4N | E227–C4N | gate | I79–C4a | F398–C4a | W1(indole)–C4a | gate range m0–4 |")
    A("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for k, r in rep["runs"].items():
        g = r.get("geometry_model0", {})
        A("| %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            k, g.get("FAD_N5_to_NDP_C4N", "–"), g.get("FAD_C4a_to_NDP_C4N", "–"),
            g.get("E227_to_NDP_C4N", "–"), g.get("gate_I79_CD1_F398_CE1", "–"),
            g.get("I79_to_C4a", "–"), g.get("F398_to_C4a", "–"),
            g.get("peptide_W1_indole_to_C4a", "–"),
            r.get("geometry_ranges_models_0_4", {}).get("gate_I79_CD1_F398_CE1", "–")))
    if "apo_gate_I79_CD1_F398_CE1" in rep:
        A("\nApo AFDB Q8IWF2 gate I79(CD1)–F398(CE1): **%s Å**\n" % rep["apo_gate_I79_CD1_F398_CE1"])
    if "interface" in rep:
        it = rep["interface"]
        A("## 3. ERFAD–ERp90 interface (run 1, model 0)\n")
        A("- Contact residues ≤ %.1f Å: ERFAD **%d** ↔ ERp90 **%d**" % (
            it["cutoff_A"], it["n_ERFAD_residues"], it["n_ERp90_residues"]))
        c = it["ERp90_closest_to_C4a"]
        A("- Closest ERp90 atom to FAD-C4a: **%s %s, %.2f Å**" % (c["residue"], c["atom"], c["distance"]))
        for k, v in it.get("ERp90_gwas", {}).items():
            A("- ERp90 %s: %.2f Å from FAD-C4a; nearest ERFAD residue %s at %.2f Å; conservation %.1f %%" % (
                k, v["to_C4a"], v["nearest_ERFAD_residue"], v["nearest_ERFAD_distance"],
                v.get("conservation_pct", float("nan"))))
        A("\n### Interfacial salt bridges (charged side-chain atoms ≤ 4.0 Å)\n")
        A("| ERFAD | ERp90 | atom pair | d (Å) | ERFAD cons. % | ERp90 cons. % |")
        A("| --- | --- | --- | --- | --- | --- |")
        for r in it.get("salt_bridges_le4A", []):
            A("| %s | %s | %s | %.2f | %.1f | %.1f |" % (
                r["ERFAD"], r["ERp90"], r["atom_pair"], r["distance"],
                r.get("ERFAD_conservation_pct", float("nan")), r.get("ERp90_conservation_pct", float("nan"))))
        A("")
    if "conservation" in rep:
        cs = rep["conservation"]
        A("## 4. Deep-MSA conservation (n = %d records incl. query)\n" % cs["ERFAD"]["n_records"])
        A("- ERFAD: mean %.1f %%, median %.1f %% | catalytic-8 mean %.1f %% | NPB-patch-10 mean %.1f %%" % (
            cs["ERFAD"]["mean_identity_pct"], cs["ERFAD"]["median_identity_pct"],
            cs["ERFAD"]["catalytic_8_mean_pct"], cs["ERFAD"]["npb_patch_10_mean_pct"]))
        A("- ERp90: mean %.1f %%, median %.1f %%\n" % (
            cs["ERp90"]["mean_identity_pct"], cs["ERp90"]["median_identity_pct"]))
        A("| ERFAD set | residues (identity %) |")
        A("| --- | --- |")
        for k in ("catalytic_8", "npb_patch_10", "relay_axis", "interface_residues"):
            A("| %s | %s |" % (k, ", ".join("%d (%.1f)" % (x["residue"], x["identity_pct"]) for x in cs["ERFAD"][k])))
        for k in ("hotspot_cluster", "gwas_variants", "salt_bridge_partners"):
            A("| ERp90 %s | %s |" % (k, ", ".join("%d (%.1f)" % (x["residue"], x["identity_pct"]) for x in cs["ERp90"][k])))
        A("")
        A("Top conserved hotspots (residue identity ≥ 80 %; conserved Cα neighbours within 10 Å, neighbour identity ≥ 80 %):")
        A("")
        A("- ERFAD: " + ", ".join("%d (%.1f%%, %d)" % (x["residue"], x["identity_pct"], x["conserved_neighbours"]) for x in cs["ERFAD"]["top_conserved_hotspots"][:6]))
        A("- ERp90: " + ", ".join("%d (%.1f%%, %d)" % (x["residue"], x["identity_pct"], x["conserved_neighbours"]) for x in cs["ERp90"]["top_conserved_hotspots"][:6]))
        A("")
    if "pocket_scan_holo6" in rep:
        ps = rep["pocket_scan_holo6"]
        A("## 5. Holo pocket scan (holo 6-mer, peptide excluded)\n")
        A("| rank | clearance (Å) | dist. to FAD-C4a (Å) | grid pts | C wall % | Σq/r (e/Å) | wall residues |")
        A("| --- | --- | --- | --- | --- | --- | --- |")
        for c in ps["cavities"]:
            A("| %d | %.2f | %.2f | %d | %.1f | %+.3f | %s |" % (
                c["rank"], c["clearance_A"], c["dist_to_FAD_C4a_A"], c["n_grid_points"],
                c["carbon_wall_pct"], c["electrostatic_proxy_e_per_A"], ", ".join(c["wall_residues"])))
        A("")
        A("Catalytic chamber = rank %s (cavity closest to FAD-C4a)." % ps.get("catalytic_chamber_rank"))
        for k, v in ps["escape_rays"].items():
            A("- Straight-line escape rays %s: **%d / %d** directions escape; median free reach %.2f Å (max %.2f Å); "
              "origin clearance %.2f Å; excluded atoms: %s" % (
                k, v["escaped"], v["n_dirs"], v["median_free_reach_A"], v["max_free_reach_A"],
                v.get("origin_clearance_A", float("nan")), v.get("excluded_atoms", "–")))
        A("")
        A("**v1.1 note.** In v1.0 the from_FAD_C4a ray test kept the FAD ligand in the collision set, so the "
          "origin atom collided with itself at s = 0 (clearance -1.70 Å < 1.2 Å) and the 0/200 result was a "
          "self-collision artefact (kept above only as `from_FAD_C4a_self_collision_INVALID_v1.0`). "
          "In v1.1 the FAD ligand atoms are excluded for the FAD-C4a origin; the valid "
          "`from_catalytic_cavity_center` test (origin in free space, clearance 1.83 Å) is unchanged. "
          "Because the scan is a static holo structure, a blocked straight ray only means that no straight-line "
          "path exists; curved tunnels and dynamics (gate opening) are not excluded.")
        A("")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--run5", help="dir with fold_erfad_erp90_fad_ndp_npb29_model_*.cif (run 1)")
    ap.add_argument("--run5b", help="replicate dir (run 2)")
    ap.add_argument("--holo6", help="dir with fold_erfad_fad_ndp_npb6mer_model_*.cif")
    ap.add_argument("--nondp", help="dir with fold_erfad_fad_npb6mer_nondp_model_*.cif")
    ap.add_argument("--msa-erfad", help="unpaired MSA a3m for ERFAD (chain a)")
    ap.add_argument("--msa-erp90", help="unpaired MSA a3m for ERp90 (chain b)")
    ap.add_argument("--apo-pdb", help="AlphaFold DB apo model of Q8IWF2 (PDB)")
    ap.add_argument("--n-msa", type=int, default=2000)
    ap.add_argument("--cavity-grid", type=float, default=0.25)
    ap.add_argument("--cavity-threshold", type=float, default=1.65)
    ap.add_argument("--out", default=None, help="write full JSON report here")
    ap.add_argument("--md", default=None, help="write markdown summary here")
    ap.add_argument("--print-geometry", action="store_true")
    args = ap.parse_args()

    rep = build_report(args)
    # attach the full model-0 geometry to the run summary for the markdown table
    for name, d in [("full5_run1", args.run5), ("full5_run2", args.run5b),
                    ("holo6", args.holo6), ("nondp", args.nondp)]:
        if d and name in rep["runs"]:
            cif0 = find_run_files(d)[0][0]
            rep["runs"][name]["geometry_model0"] = geometry_block(Structure(cif0))

    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as fh:
            json.dump(rep, fh, indent=1, ensure_ascii=False)
    md = md_report(rep)
    if args.md:
        os.makedirs(os.path.dirname(os.path.abspath(args.md)), exist_ok=True)
        with open(args.md, "w") as fh:
            fh.write(md)
    print(md)
    if args.print_geometry and "pocket_scan_holo6" in rep:
        print(json.dumps(rep["pocket_scan_holo6"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
