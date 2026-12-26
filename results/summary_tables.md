# Summary tables — ERFAD–6BT holo audit (v1.1, 2026-12-26 · 업데이트: 2026-12-26 11:00 KST)

All residue numbers are **UniProt full-length** (ERFAD `Q8IWF2`, 684 aa; ERp90 `Q9P2K2`, 825 aa).
Every value below is reproduced by `scripts/analyze_af3_suite.py`; see `results/verified_numbers.json` for the full record.
Model 0 is shown; ranges are over models 0–4.

**v1.1 changes.** Author degree corrected to Ph.D.; escape-ray self-collision bug fixed (FAD ligand excluded for the
FAD-C4a origin — corrected values in Table 6); NADPH gate-opening hypothesis downgraded to a static-model null result
(Table 3 note); straight-ray limitation stated explicitly.

## Table 1. AlphaFold Server jobs

| Job | Input JSON | Seed | Components | Overall ipTM (range) | pTM | ranking |
| --- | --- | --- | --- | --- | --- | --- |
| J1 full 5-chain, run 1 | `01_erfad_erp90_fad_ndp_npb29.json` | 1356536054 | ERFAD 658 aa · ERp90 798 aa · NPB 25–53 · FAD · NADPH | 0.78 (0.76–0.78) | 0.69 | 0.82 |
| J1′ full 5-chain, run 2 | as J1 (new seed) | 1672360623 | same | 0.75 (0.74–0.75) | 0.67 | 0.80 |
| J2 holo 6-mer | `02_erfad_fad_ndp_npb6mer.json` | 2058680146 | ERFAD · NPB 6-mer `WYKPAA` · FAD · NADPH | 0.94 (0.93–0.94) | 0.88 | 0.97 |
| J3 no-NADPH | `03_erfad_fad_npb6mer_nondp.json` | 60651066 | ERFAD · NPB 6-mer `WYKPAA` · FAD | 0.91 (0.91–0.92) | 0.84 | 0.95 |

## Table 2. Chain-pair ipTM (PAE_min, Å) — model 0

| Job | ERFAD–FAD | ERFAD–NADPH | ERFAD–ERp90 | FAD–NADPH | ERFAD–peptide |
| --- | --- | --- | --- | --- | --- |
| J1 run 1 | 0.91 (1.57) | 0.88 (2.11) | 0.79 (1.83) | 0.69 (2.07) | 0.16 (23.66) |
| J1′ run 2 | 0.88 (2.03) | 0.85 (2.89) | 0.77 (1.95) | 0.61 (2.67) | 0.14 (23.68) |
| J2 holo 6-mer | 0.98 (0.93) | 0.97 (1.12) | — | 0.82 (1.32) | 0.51 (11.03) |
| J3 no-NADPH | 0.98 (0.88) | — | — | — | 0.38 (16.48) |

PAE_min is the smaller of the two directed chain-pair PAE minima (both directions are in `verified_numbers.json`).

## Table 3. Active-site geometry (Å), model 0

| Measurement | J1 run 1 | J1′ run 2 | J2 holo 6-mer | J3 no-NADPH | Apo AFDB Q8IWF2 |
| --- | --- | --- | --- | --- | --- |
| FAD(N5) – NADPH(C4N) | 4.91 | 5.03 | 4.95 | — | — |
| FAD(C4a, `C4X`) – NADPH(C4N) | 6.12 | 6.25 | 6.13 | — | — |
| Glu227 – NADPH(C4N) | 2.71 | 2.80 | 2.96 | — | — |
| Asn223 – NADPH(C4N) | 3.83 | 3.99 | 3.92 | — | — |
| **Ile79(CD1) – Phe398(CE1) gate** | **4.06** | 4.33 | 4.71 | 4.31 | **5.59** |
| gate range (models 0–4) | 4.06–4.50 | 4.03–4.57 | 3.93–4.71 | 4.30–4.48 | — |
| Ile79 – FAD-C4a | 4.32 | 4.30 | 4.74 | 4.36 | — |
| Phe398 – FAD-C4a | 4.84 | 4.98 | 4.82 | 4.78 | — |
| Cys34–Cys175 (SG–SG) | 1.89 | 1.89 | 1.90 | 1.85 | — |
| Cys601–Cys615 (SG–SG) | 1.98 | 2.01 | 2.00 | 1.89 | — |
| ERp90 Cys84–Cys93 / Cys216–Cys226 / Cys449–Cys456 | 1.91 / 2.03 / 1.93 | — | — | — | — |
| FAD pLDDT (C4a) / NADPH C4N pLDDT | 91.8 / 83.6 | 87.2 / 75.3 | 98.2 / 92.9 | 96.7 / — | — |
| Trp1(indole) of peptide – FAD-C4a | 58.08 | 51.19 | 36.94 | 26.33 | — |
| Trp1(indole) range (models 0–4) | 31.63–76.79 | 33.83–55.80 | 31.13–36.94 | 26.33–37.52 | — |

Chamber residues → FAD-C4a (J1, Å): Ser80 5.02 · Asn100 7.03 · Trp99 7.77 · Arg260 8.01 · His400 8.22 · Trp341 9.37 · Arg403 12.74.
ERFAD GWAS loci → FAD-C4a / NADPH(C4N) (J1, Å): Ile336 17.59 / 12.07 · Val177 26.18 / 30.79.

**NADPH and the gate (v1.1).** The gate ranges of the NADPH-bound J2 (**3.93–4.71 Å**) and the NADPH-free J3
(4.30–4.48 Å) overlap, and model 0 is slightly tighter in J3 (4.31 Å) than in J2 (4.71 Å). The static AF3 models
therefore show **no gate-opening difference attributable to NADPH**; gate opening and dynamic substrate entry are
hypotheses to be tested by MD/experiment, not conclusions of this analysis.

## Table 4. ERFAD–ERp90 interface (J1 run 1, model 0)

- Contact residues ≤ 4.5 Å: **ERFAD 86 ↔ ERp90 95**
- Closest ERp90 atom to FAD-C4a: **Asp454 OD2, 25.38 Å** (Asp454 identity 32.6 %, gap 13.4 %)
- ERp90 GWAS variants: **Ala180 18.75 Å** (nearest ERFAD Phe547; 94.1 %) · **Thr186 27.90 Å** (Phe547; 17.6 %) · **Asp564 34.30 Å** (Met622; 49.2 %)

### Interfacial salt bridges (charged atoms ≤ 4.0 Å)

| ERFAD (identity %) | ERp90 (identity %) | Atom pair | d (Å) |
| --- | --- | --- | --- |
| Arg582 (61.8 %) | Asp373 (91.4 %) | NH2–OD1 | 2.52 |
| Arg583 (46.8 %) | Asp373 (91.4 %) | NH2–OD1 | 3.43 |
| Arg556 (51.9 %) | Asp753 (69.4 %) | NH2–OD2 | 2.48 |
| Arg353 (53.5 %) | Glu96 (68.3 %) | NH2–OE2 | 3.58 |
| Asp590 (20.3 %) | Lys740 (50.8 %) | OD2–NZ | 2.54 |
| Lys610 (47.4 %) | Glu738 (30.3 %) | NZ–OE1 | 2.64 |
| Arg501 (13.9 %) | Glu207 (19.2 %) | NH2–OE2 | 2.79 |
| His634 (72.4 %) | Asp383 (54.1 %) | NE2–OD1 | 3.09 |
| His551 (15.0 %) | Glu199 (27.5 %) | NE2–OE1 | 3.90 |

## Table 5. Deep-MSA conservation (first 2,000 records incl. query; gap-normalised identity)

- **ERFAD** (658 aa): mean **48.9 %**, median 44.1 % · mean gap 40.4 %
- **ERp90** (798 aa): mean 47.9 %, median 46.1 %

| Set | Residues — identity % |
| --- | --- |
| ERFAD catalytic-8 (**mean 94.6 %**) | Arg260 99.1 · Glu227 98.4 · Ser80 96.5 · Asn223 96.4 · Trp99 95.9 · Asn100 95.4 · His400 87.9 · Ile79 87.5 |
| ERFAD Arg403 relay axis | Arg403 99.9 · Asp98 98.7 · Ser101 96.2 · Leu102 95.5 · Phe402 93.2 · Tyr404 92.8 · Asn100 95.4 · His400 87.9 |
| ERFAD NPB-6-mer patch (**mean 42.6 %**) | Tyr270 94.9 · Leu279 71.4 · Val298 59.5 · Phe326 55.0 · Leu278 41.6 · Glu280 40.2 · Ala327 27.4 · Leu242 16.2 · Met328 13.5 · Ser281 6.7 |
| ERFAD interface residues | Arg582 61.8 · Arg583 46.8 · Arg556 51.9 · Arg353 53.5 · Lys610 47.4 · Asp590 20.3 · Met622 19.9 · Phe547 18.3 |
| ERp90 hotspot cluster | Phe189 98.8 · His173 97.4 · Arg174 97.2 · Glu178 96.9 · Leu134 96.0 · **Ala180 94.1** · Met177 89.5 |
| ERp90 GWAS variants | **Ala180 94.1** (gap 71.0 %) · Asp564 49.2 (73.2 %) · Thr186 17.6 (72.1 %) |
| ERp90 salt-bridge partners | Asp373 91.4 · Asp753 69.4 · Glu96 68.3 · Lys740 50.8 · Glu738 30.3 · Asp454 32.6 |

**Conserved-neighbour counts** (Cα ≤ 10 Å, neighbour identity ≥ 80 %, residue itself ≥ 80 %):
ERFAD — residue 40: 22 (97.1 %), **Arg403: 19 (99.9 %)**, residue 399: 19 (85.3 %), Asn100: 19 (95.4 %), His400: 17 (87.9 %), residue 39: 17 (99.9 %), Phe398: 16 (94.1 %), Asn223: 16 (96.4 %), Ile79: 16 (87.5 %), residue 44: 16 (96.2 %).
ERp90 — **Met177: 14 (89.5 %)** (rank 1 of ERp90), residue 636: 11 (98.2 %), Glu178: 11 (96.9 %), Arg174: 11 (97.2 %), residue 130: 11 (95.3 %), residue 126: 11 (81.0 %), His173: 10 (97.4 %), Ala180: 10 (94.1 %), Phe189: 8 (98.8 %), Leu134: 8 (96.0 %).
Distance of cluster members to Ala180: Met177 3.28 Å · Glu178 3.35 Å · Phe189 3.60 Å · Leu134 3.91 Å.

## Table 6. Holo pocket scan (J2 holo 6-mer, peptide chain removed) and escape rays

Parameters: Bondi vdW radii (C 1.70, N 1.55, O 1.52, S 1.80, P 1.80 Å); grid step 0.25 Å; clearance ≥ 1.65 Å; cluster radius 2.0 Å; wall ≤ 4.5 Å; Coulomb proxy Σq/r within 15 Å, formal charges.

| Rank | Clearance (Å) | Dist. to FAD-C4a (Å) | Grid pts | Carbon wall (%) | Σq/r (e/Å) | Wall residues |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 2.00 | 7.79 | 143 | 90.9 | +0.230 | Leu184, Trp341, Thr384, FAD, NADPH |
| 2 | 1.98 | 8.57 | 219 | 75.0 | +0.292 | Leu184, Tyr364, Thr384, His387, NADPH |
| 3 | 1.94 | 9.97 | 34 | 50.0 | +0.400 | Tyr255, Lys363, Tyr364, Tyr391, NADPH |
| 4 | 1.92 | 7.71 | 32 | 78.6 | +0.191 | Phe68, Leu184, Thr384, FAD |
| 5 | 1.87 | 9.39 | 59 | 66.7 | +0.127 | Lys77, Glu227, Asn263, NADPH |
| **6 (catalytic chamber)** | **1.83** | **5.31** | 24 | **76.5** | **+0.372** | **Ile79, Ser80, Trp99, Val256, Arg260, Phe398, His400, FAD** |
| 7 | 1.70 | 6.66 | 10 | 69.2 | +0.234 | Thr384, Gly397, Phe398, FAD, NADPH |
| 8 | 1.68 | 8.30 | 1 | 56.2 | +0.099 | Phe68, Gly183, Leu184, FAD |

**Escape rays** (Fibonacci 200 directions; clearance ≥ 1.2 Å; 0–20 Å sampled every 0.25 Å; v1.1):

| Origin | Escaped / 200 | Median free reach (Å) | Max free reach (Å) | Origin clearance (Å) | Collision set |
| --- | --- | --- | --- | --- | --- |
| Catalytic chamber centre (rank 6) | **0 / 200** | 0.75 | 2.50 | 1.83 | all heavy atoms (ERFAD + FAD + NADPH) |
| FAD-C4a (v1.1) | **0 / 200** | 2.25 | 11.25 | 2.03 | FAD ligand atoms excluded |
| FAD-C4a (v1.0 — INVALID) | 0 / 200 | 0.00 | 0.00 | −1.70 | all heavy atoms incl. the origin atom |

> **v1.1 fix.** In v1.0 the FAD-C4a ray test kept the FAD ligand in the collision set, so the origin atom collided with
> itself at s = 0 (clearance −1.70 Å < 1.2 Å) and the 0 Å free reach was a self-collision artefact (retained in
> `verified_numbers.json` only as `from_FAD_C4a_self_collision_INVALID_v1.0`). In v1.1 the FAD ligand atoms are excluded
> for this origin (nearest non-FAD atom: NADPH N7N, 2.03 Å) and the origin clearance is reported with every result. The
> chamber-centre test (origin in free space, clearance 1.83 Å) is valid and unchanged.
>
> **Limitation.** A blocked straight ray shows only that no straight-line path exists in the static holo structure; it
> does not exclude curved tunnels or dynamic opening of the Ile79–Phe398 gate.
