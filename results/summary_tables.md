# Summary tables — ERFAD–6BT holo audit (v1.4, 2026-12-30 · 업데이트: 2026-12-30 22:35 KST)

All residue numbers are **UniProt full-length** (ERFAD `Q8IWF2`, 684 aa; ERp90 `Q9P2K2`, 825 aa).
Every value in Tables 1–6 is reproduced by `scripts/analyze_af3_suite.py`; see `results/verified_numbers.json` for the full record.
Tables 7–9 (v1.2, Arg403) come from the separate Python/NumPy Arg403 3D anatomy analysis described in MANUSCRIPT.md §2.6
(Shrake–Rupley SASA, contact/H-bond graph, DarH superposition, full 5,992-record MSA; code shipped in `scripts/arg403/`,
check data in `results/arg403/`); `verified_numbers.json` is unchanged
from v1.1 (its key `relay_axis` keeps the v1.1 name and the MSA identity values, which remain valid).
Table 10 (v1.3, ERO1A–TXNDC16 LD) comes from `scripts/check_ero1a_ld.py` → `results/ero1a_ld.json` (Ensembl REST, GRCh38, 1000 Genomes Phase 3).
Model 0 is shown; ranges are over models 0–4.

**v1.4 changes (errata / reframing; no number changed).** (1) `rs141268117-G` = **p.Thr186Pro** (not p.Thr186Ser; the VEP parser now matches the GWAS effect allele — `scripts/check_ero1a_ld.py`, regression test `scripts/test_check_ero1a_ld_vep.py` 9/9; `results/ero1a_ld.json` regenerated; Table 10). (2) Pocket scan stated as a balanced null result: in this static AF3 holo model, no straight-line escape path at 1.2 Å clearance was observed (median reach 0.75 Å, max 2.50 Å); neither a sealed catalytic chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone; CAVER/MOLE deferred (Table 6). (3) NPB 6-mer patch conservation descriptive only — mean 42.640 %, SD 28.037 %, 95 % CI 22.584–62.696 %, t = −0.7061 vs 48.9 % (df 9, p = 0.4980), spatially adjacent residues; "false-positive rejection" wording removed (Table 5). (4) `modelSeeds` JSON-type note (inputs 01–03 strings, 04–05 integers; files unchanged; Table 1). (5) Title revised to "a gated flavin-adjacent pocket with no straight-line escape path".

**v1.3 changes.** ERO1A `rs145600547` vs TXNDC16 `rs117463339` (p.Ala180Gly) and two rarer TXNDC16 variants: GRCh38
coordinates, 1000 Genomes Phase 3 pairwise LD (EUR/ALL/EAS primary; AFR/AMR/SAS context) — Table 10. No v1.0–v1.2 value
changed. `inputs/04_af3_arg403_mutants.json` now states `"modelSeeds": [2058680146]` in every job; new
`inputs/05_af3_erp90_a180g.json` (ERp90 Ala180→Gly, mature index 152, `"modelSeeds": [1356536054]`) — both prepared, not run.

**v1.2 changes.** Arg403 is re-interpreted from a "relay axis" (v1.1) to a **buried polar loop staple**: SASA 0.0 Å²; five
H-bonds; no Arg403–Asp98 salt bridge; the proposed relay chain is broken at three sites; DarH/OroF/FMO comparison; full-MSA
statistics; gnomAD v4 / ClinVar variants; hypothesis verdict (Tables 7–9). Figures 2–3 retain the v1.1 word "relay" in their
artwork labels — the plotted identity values are unchanged and valid; only the interpretation is corrected.

**v1.1 changes (retained).** Author degree corrected to Ph.D.; escape-ray self-collision bug fixed (FAD ligand excluded for the
FAD-C4a origin — corrected values in Table 6); NADPH gate-opening hypothesis downgraded to a static-model null result
(Table 3 note); straight-ray limitation stated explicitly.

## Table 1. AlphaFold Server jobs

| Job | Input JSON | Seed | Components | Overall ipTM (range) | pTM | ranking |
| --- | --- | --- | --- | --- | --- | --- |
| J1 full 5-chain, run 1 | `01_erfad_erp90_fad_ndp_npb29.json` | 1356536054 | ERFAD 658 aa · ERp90 798 aa · NPB 25–53 · FAD · NADPH | 0.78 (0.76–0.78) | 0.69 | 0.82 |
| J1′ full 5-chain, run 2 | as J1 (new seed) | 1672360623 | same | 0.75 (0.74–0.75) | 0.67 | 0.80 |
| J2 holo 6-mer | `02_erfad_fad_ndp_npb6mer.json` | 2058680146 | ERFAD · NPB 6-mer `WYKPAA` · FAD · NADPH | 0.94 (0.93–0.94) | 0.88 | 0.97 |
| J3 no-NADPH | `03_erfad_fad_npb6mer_nondp.json` | 60651066 | ERFAD · NPB 6-mer `WYKPAA` · FAD | 0.91 (0.91–0.92) | 0.84 | 0.95 |
| J4 R403A/K/Q/E — **prepared, not run** | `04_af3_arg403_mutants.json` (4 jobs) | 2058680146 | ERFAD R403A/K/Q/E · NPB 6-mer `WYKPAA` · FAD · NADPH | — | — | — |
| J5 ERp90 A180G — **prepared, not run** | `05_af3_erp90_a180g.json` (1 job) | 1356536054 | ERFAD · ERp90 A180G · NPB 25–53 · FAD · NADPH | — | — | — |

**`modelSeeds` JSON-type note (v1.4).** `inputs/01`–`03` store `"modelSeeds"` as a list of strings (`["1356536054"]` etc.), `inputs/04`–`05` as integers (`[2058680146]`, `[1356536054]`); the seed values are identical and the files are left byte-identical (reproducibility hashes preserved).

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
| ERFAD Arg403 set (v1.1 "relay axis"; reinterpreted as a staple in v1.2) — first 2,000 records | Arg403 99.9 · Asp98 98.7 · Ser101 96.2 · Leu102 95.5 · Phe402 93.2 · Tyr404 92.8 · Asn100 95.4 · His400 87.9 |
| ERFAD Arg403 set — **full 5,992-record MSA, non-gap identity** (v1.2) | Arg403 **99.64 %** (2,188/2,196; gap 63.35 %) · Asp98 79.7 · Ser101 76.2 · Leu102 77.0 · Phe402 92.2 · Tyr404 91.0 · Asn100 70.8 · His400 88.0 |
| ERFAD Arg403 — local-complete (both loops gap-free, n = 1,224) | Arg403 **100 %** R · Asp98 **100 %** D · Asn100 98.4 · Ser101 97.9 · Leu102 97.1 · His400 88.7 · Phe402 94.9 · Tyr404 94.6 |
| ERFAD NPB-6-mer patch (**mean 42.6 %**) | Tyr270 94.9 · Leu279 71.4 · Val298 59.5 · Phe326 55.0 · Leu278 41.6 · Glu280 40.2 · Ala327 27.4 · Leu242 16.2 · Met328 13.5 · Ser281 6.7 |
| ERFAD interface residues | Arg582 61.8 · Arg583 46.8 · Arg556 51.9 · Arg353 53.5 · Lys610 47.4 · Asp590 20.3 · Met622 19.9 · Phe547 18.3 |
| ERp90 hotspot cluster | Phe189 98.8 · His173 97.4 · Arg174 97.2 · Glu178 96.9 · Leu134 96.0 · **Ala180 94.1** · Met177 89.5 |
| ERp90 GWAS variants | **Ala180 94.1** (gap 71.0 %) · Asp564 49.2 (73.2 %) · Thr186 17.6 (72.1 %) |
| ERp90 salt-bridge partners | Asp373 91.4 · Asp753 69.4 · Glu96 68.3 · Lys740 50.8 · Glu738 30.3 · Asp454 32.6 |

**v1.4 note on the NPB-6-mer patch.** Mean 42.640 %, sample SD 28.037 %, 95 % CI 22.584–62.696 %; one-sample t-test against the ERFAD global mean 48.9 %: t = −0.7061, df 9, two-sided p = 0.4980. The ten residues are spatially adjacent (non-independent sample). Descriptive only — conservation alone cannot reject the patch as a false positive. The catalytic core (8 residues, 94.6 %) vs overall 48.9 % remains clearly separated.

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
| **6 (cavity closest to FAD-C4a)** | **1.83** | **5.31** | 24 | **76.5** | **+0.372** | **Ile79, Ser80, Trp99, Val256, Arg260, Phe398, His400, FAD** |
| 7 | 1.70 | 6.66 | 10 | 69.2 | +0.234 | Thr384, Gly397, Phe398, FAD, NADPH |
| 8 | 1.68 | 8.30 | 1 | 56.2 | +0.099 | Phe68, Gly183, Leu184, FAD |

**Escape rays** (Fibonacci 200 directions; clearance ≥ 1.2 Å; 0–20 Å sampled every 0.25 Å; v1.1):

| Origin | Escaped / 200 | Median free reach (Å) | Max free reach (Å) | Origin clearance (Å) | Collision set |
| --- | --- | --- | --- | --- | --- |
| Rank-6 cavity centre (closest to FAD-C4a) | **0 / 200** | 0.75 | 2.50 | 1.83 | all heavy atoms (ERFAD + FAD + NADPH) |
| FAD-C4a (v1.1) | **0 / 200** | 2.25 | 11.25 | 2.03 | FAD ligand atoms excluded |
| FAD-C4a (v1.0 — INVALID) | 0 / 200 | 0.00 | 0.00 | −1.70 | all heavy atoms incl. the origin atom |

> **v1.1 fix.** In v1.0 the FAD-C4a ray test kept the FAD ligand in the collision set, so the origin atom collided with
> itself at s = 0 (clearance −1.70 Å < 1.2 Å) and the 0 Å free reach was a self-collision artefact (retained in
> `verified_numbers.json` only as `from_FAD_C4a_self_collision_INVALID_v1.0`). In v1.1 the FAD ligand atoms are excluded
> for this origin (nearest non-FAD atom: NADPH N7N, 2.03 Å) and the origin clearance is reported with every result. The
> chamber-centre test (origin in free space, clearance 1.83 Å) is valid and unchanged.
>
> **Limitation (v1.4, balanced).** In this static AF3 holo model, no straight-line escape path at 1.2 Å clearance was observed (median reach 0.75 Å, max 2.50 Å); neither a sealed catalytic chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone. Straight-line rays are not curved-tunnel detection (CAVER/MOLE analyses are deferred to future work) and do not test dynamic opening of the Ile79–Phe398 gate. The rank-6 cluster holds 24 grid points at 0.25 Å spacing (≈ 0.38 Å³ of free-centre space); the grid-cluster count is not a cavity volume, and the maximum Coulomb proxy (+0.400) is at rank 3.

## Table 7. Arg403 buried polar loop staple — side-chain (CB–NH2) contacts ≤ 4.5 Å, model 0 (v1.2)

Numbering: UniProt full-length Arg403 = mature/AF3 CIF residue 377 (AF3 models and the AF3 MSA use mature numbering;
the AlphaFold DB Q8IWF2 model uses full-length 403).

**Burial / environment (J1 holo, model 0):** SASA **0.0 Å²** (whole residue and side chain; J2 0.0, apo 0.0; chain alone 0.0);
heavy atoms within 6/8/10 Å = **41 / 112 / 211** (J2 41/112/206; apo 43/110/209); 26-direction 4–10 Å shell: min/median/max
5/16.5/22, 0 empty directions; Arg403–FAD-C4a **12.74 Å** (J2 12.62; nearest FAD atom O2 8.97 Å); Arg403–NADPH 14.10 Å;
Arg403–ERp90 12.49 Å.

**Candidate H-bond** = donor–acceptor heavy-atom distance ≤ 3.5 Å in hydrogen-free AF3 coordinates; donor–H–acceptor angles were NOT verified (no hydrogens).

| Partner | J1 holo (Å) | J2 holo (Å) | Apo AFDB (Å) | Atom pair (J1) | Character |
| --- | ---: | ---: | ---: | --- | --- |
| **Leu95 O** | **2.57** | **2.70** | **2.73** | NH2–O | candidate H-bond (short), backbone carbonyl O |
| **Asp98 O** | **2.86** | **2.89** | **2.86** | NH1–O | candidate H-bond (short), backbone carbonyl O (not OD1/OD2) |
| **Ser101 O** | **2.81** | **2.77** | **2.79** | NH1–O | candidate H-bond (short), backbone carbonyl O |
| **Tyr404 OH** | **2.83** | **2.84** | **2.82** | NH2–OH | candidate H-bond (short), side-chain phenol OH |
| **His400 O** | **3.48** | **3.52** | 4.12 | NE–O | candidate H-bond, **borderline distance**, backbone carbonyl O |
| Ile399 | 3.27 | 3.23 | 3.23 | CG–O | hydrophobic/backbone packing |
| Gln44 | 3.55 | 3.48 | 3.51 | CB–OE1 | weak van der Waals (C–O) |
| Phe402 | 3.74 | 3.74 | 3.76 | CB–C | adjacent-residue packing |
| Leu103 | 4.00 | 4.01 | 3.87 | CD–CD2 | hydrophobic packing |
| Gln448 | 4.11 | 4.02 | 4.91 | NH2–NE2 | weak/long polar contact |
| Gly401 | 4.44 | 4.41 | 4.60 | CG–O | weak/adjacent loop |
| Asn100 | 4.48 | 4.39 | 4.43 | NH1–N | weak (backbone N) |

Key negatives: Arg403 NH1–Asp98 OD1 **4.27 Å**, NH1–OD2 **5.07 Å** (J1) → **no Arg403–Asp98 salt bridge**; Asp98 OD2–Ser101 OG
**2.44 Å** (J1; 2.52 J2; 2.56 apo); Asp98 OD1–Asn100 N 2.94 Å; partner polar-contact graph (N/O ≤ 3.5 Å) = 15 atoms / 12 residues
(Glu92–Leu95/Asp98/Trp99/Ser101–Arg403–Tyr404–Ser444/Gly445–Gln448–His400), no FAD polar atom reached; direct FAD side-chain
short polar contacts only from Glu60, Arg61, Ser67, Ser80. π–cation: Tyr404 ring min 3.20 Å, centroid–CZ 4.87 Å, 33° (weak packing);
His400 5.48 Å; Trp99 5.57 Å; Phe402 >7 Å.

## Table 8. Step-by-step check of the v1.1 "relay" chain — minimum heavy-atom distance, model 0 (v1.2)

| Step | J1 holo (Å) | J2 holo (Å) | Apo (Å) | Atom pair (J1) | Verdict |
| --- | ---: | ---: | ---: | --- | --- |
| Arg403 → Asp98 | 2.86 | 2.89 | 2.86 | NH1–O (backbone) | candidate H-bond to backbone carbonyl only; **not a salt bridge** |
| Asp98 → Ser101 | 2.44 | 2.52 | 2.56 | OD2–OG | short side-chain polar contact (candidate H-bond; AF3 geometry caution) |
| Ser101 → Leu102 | 1.33 | 1.34 | 1.33 | C–N | covalent peptide bond only (CB–CB 5.61 Å) |
| Leu102 → Phe402 | 4.68 | 4.79 | 5.02 | CD2–CE2 | weak van der Waals; no atom pair ≤ 4.2 Å |
| Phe402 → Tyr404 | 3.15 | 3.15 | 3.15 | C–N across Arg403 backbone | **not π-stacking** (ring min 8.03, centroid 9.90, 59.7°; CB–CB 7.25) |
| Tyr404 → Asn100 | **8.62** | 8.55 | 8.85 | OH–N | **BROKEN** (side chains 10.86) |
| Asn100 → His400 | **4.90** | 4.93 | 5.36 | N–CB | **BROKEN** (side-chain OD1–ND1 7.13) |
| His400 → FAD-C4a | **8.22** | 8.23 | — | ND1–C4X | **BROKEN** (closest FAD atom O2 4.95) |
| Arg403 → FAD-C4a | 12.74 | 12.62 | — | — | no direct contact |
| Asn100 → FAD-C4a (reference) | 7.03 | 7.08 | — | OD1–C4X | Asn100 reaches the flavin vicinity via Ser80 OG (2.46 Å), not via His400 |

Gaps are identical across models 0–4 and four AF3 builds (Tyr404–Asn100 8.55–8.72 Å; His400–C4a 8.03–8.32 Å;
Arg403 NH1–Asp98 O 2.83–2.91 Å; Asp98 OD2–Ser101 OG 2.41–2.53 Å; Arg403–FAD C4a 12.59–12.80 Å).

## Table 9. Arg403 hypothesis verdict and comparative / human-variant summary (v1.2)

| Hypothesis | Supporting evidence | Counter-evidence / weakness | Verdict |
| --- | --- | --- | --- |
| ① Simple structural stabilization (buried polar staple / loop–loop clamp) | SASA 0.0 Å², 41 heavy atoms ≤ 6 Å, no open direction; 5 short polar contacts (candidate H-bonds) link loop 95–102 to loop 398–404 and 444–448; no holo/apo switch; DarH Arg347 buried with the same contact distances; OroF R386/D93 preserved; full-MSA non-gap 99.64 % R (local-complete 100 % R/D); 12.7 Å from FAD-C4a, 12.5 Å from ERp90 | R403Q exists in humans; ΔΔG not calculated; donor–H–acceptor angles not verified (no hydrogens); His400 O 3.48 Å borderline; functional role of the 398–404 pocket-wall loop cannot be excluded | **Most likely (high)** — primary role |
| ②a Direct **proton** relay (Arg403 → FAD-C4a) | Arg403 sits in a conserved cluster; buried +1 charge 9.8–13 Å from the flavin; loop 398–404 near the pocket | Path broken at 3 sites (Tyr404–Asn100 8.6 Å; Asn100–His400 side chain 7.1 Å; His400–C4a 8.2 Å); Phe402–Tyr404 not π-stacked; polar network never reaches FAD (FAD-proximal residues Glu60/Arg61/Ser67/Ser80); water/dynamic pathways unverified | **Very low** — a contiguous proton relay is implausible with three breaks; water-mediated paths untested |
| ②b Direct **electron** relay (tunnelling through the packed core) | Buried +1 charge 9.8–13 Å from the flavin; long-range electrostatic/redox tuning conceivable | No experimental or quantum-chemical evidence; no π-stacked conduit (Phe402–Tyr404 not stacked); same three gaps apply | **Insufficient evidence** — electron tunnelling cannot be formally excluded on distance alone, but no positive evidence exists; untested |
| ③ Substrate/halide selectivity | Loop 398–404 contributes pocket-lining Phe398/Ile399/His400; Arg403–His400 O/Tyr404 OH could fix this loop; buried + charge ~9.8 Å outside the pocket | Arg403 buried (not exposed to the pocket); 12.5 Å from ERp90, 12.7 Å from FAD-C4a; no direct substrate/halide contact; Asp98 side chain irrelevant | **Low/indirect** — at most a second-order consequence of ① |

**Comparative (v1.2):**

- **DarH** (`A0A166ZN72`, AlphaFold model; 505 aa): ERFAD–DarH Cα superposition 341 pairs, RMSD 1.45 Å (sequence-anchored Kabsch);
  ERFAD Arg403 ↔ **DarH Arg347** (Cα 0.88 Å; motif IHGFRY → VHGIRHN), SASA 0.0 Å²; DarH Arg347 staple: Leu69 O 2.86, Asp72 O 2.92,
  Ser75 O 2.85, His344 O 3.68 Å, His348 NE2 3.14 Å (replacing Tyr404 OH); NH1–Asp72 OD1 4.34 Å (no salt bridge).
  Other equivalents: Asp98↔Asp72 (0.31 Å), His400↔His344 (0.54 Å), Phe402↔Ile346 (1.29 Å), Tyr404↔His348 (0.87 Å),
  Ser101↔Ser75 (0.41 Å), Leu102↔Leu76 (0.42 Å), Leu95↔Leu69 (0.41 Å).
- **OroF** (`YHI42577.1`, 621 aa): **R386** (IHGFRY, 382–387) and **D93** (RHDWNS, 91–96) — sequence-anchor mapping only;
  3D [not verified]. Global NW alignment 178/429 = 41.5 % (paper: 43 % identity, AF3 TM-score 0.85).
- **Canonical FMO** (motif-level contrast): 2GV8, 2XLR, 4A9W, 4USR — no `IHGFRY` / `RHDWNS` loop motif (4A9W/4USR have `GFR`
  but not the loop); no formal 3D superposition performed. **Sample of four structures only — not generalisable to the whole FMO family.**
- **RELAY list caveat:** `RELAY = [403, 98, 101, 102, 402, 404, 100, 400]` in `scripts/analyze_af3_suite.py` (JSON key `relay_axis`)
  was a pre-specified residue list for tabulating conservation only; the script never tested 3D continuity, contacts or distances
  along the chain. 99.9 % (v1.1 script, first n = 2,000 records, gap-normalised non-gap) and 99.64 % (v1.2 full MSA, 2,188/2,196
  non-gap, gap 63.35 %) use different denominators and must not be conflated.
- **Pfam**: Q8IWF2 PF13738 (35–276) + PF32047 (427–589); Arg403 lies in the unannotated linker 277–426.
- **Full MSA (5,991 homologues + query = 5,992 records):** Arg403 column gap 63.35 %; non-gap 2,196; R 2,188 = **99.64 %**
  (first 2,000 subset: 1,477/1,479 = 99.86 %); column identity incl. gap 36.5 %; local-complete (n = 1,224) 100 % R / 100 % D;
  jointly non-gap (n = 1,396): R–D 1,395 (99.93 %), R–N 1; the 8 non-R Arg403 sequences all have a gap at Asp98;
  MI top partners 376, 378, 375, 379, 374, 373, 372 (local neighbours); Asp98 rank 402/657.
- **Human variants (gnomAD v4, GRCh38, MANE `ENST00000397224.9`; queried 2026-12-26 KST):** R403Q (c.1208G>A, rs371086793,
  `22-36501249-C-T`) 24/1,613,828 (AF ≈ 1.49×10⁻⁵; 0 homozygotes); R403* (c.1207C>T, rs969345802, `22-36501250-G-A`)
  26/1,613,878; R403G (c.1207C>G) 1/1,613,878; D98N (c.292G>A, rs956169950) 3/1,614,218; R403A/K/E and D98E 0.
  ClinVar FOXRED2 152 records: no R403 or D98 item (pathogenic entries are 22q CNVs); ClinVar `p.Arg377Gln` (c.1130G>A) is a
  different Arg — not this site. Gene constraint: pLI 1.10×10⁻⁶, LOEUF 0.819, oe_lof 0.610, oe_mis 0.905 → LoF-tolerant.
  UniProt natural variants 71, 179, 308, 374, 637 — none at 403/98. Literature (Europe PMC, 2026-12-26): 0 relevant hits for
  FOXRED2/ERFAD Arg403/Asp98; COSMIC and patent databases [unverified].
- **Substitution proxies (static geometry, not ΔΔG):** R403A — all five polar contacts lost (fold/loop control); R403K — +1 kept,
  one methylene shorter (Asp98 O 3.25 Å, Tyr404 OH 3.31 Å at best); R403Q — natural human variant, polar but uncharged,
  charge-versus-H-bond control; R403E — buried negative charge (most destabilising control).
  AF3 job requests: `inputs/04_af3_arg403_mutants.json` (R403A/K/Q/E; prepared, not yet run).

## Table 10. ERO1A rs145600547 vs TXNDC16 variants — GRCh38 coordinates and 1000 Genomes Phase 3 pairwise LD (v1.3)

Source: Ensembl REST (`/variation/human/{rsid}`, `/vep/human/id/{rsid}`, `/ld/human/pairwise/rs145600547/{rsid}`), GRCh38,
1000GENOMES:phase_3; queried 2026-12-26 KST; reproduced by `scripts/check_ero1a_ld.py` → `results/ero1a_ld.json`.

| Variant | Gene / consequence | GRCh38 location | MAF (1000G) | Distance from rs145600547 (bp) | EUR D′ / r² | ALL D′ / r² | EAS D′ / r² |
| --- | --- | --- | ---: | ---: | :---: | :---: | :---: |
| **rs145600547** | ERO1A intron_variant (`ENSG00000197930`; indel CTCT/CT, minor allele CT) | 14:52,648,633–52,648,636 | 0.0249 | — | — | — | — |
| **rs117463339** | TXNDC16 missense p.Ala180Gly (`ENSG00000087301`) | 14:52,514,946 | n/r | **133,687** | **0.960 / 0.721** | 0.915 / 0.480 | 0.741 / 0.098 |
| rs141268117 | TXNDC16 missense p.Thr186Pro | 14:52,514,929 | 0.0012 | 133,704 | n/e | n/e | n/e |
| rs61744423 | TXNDC16 missense p.Asp564Gly | 14:52,457,102 | 0.0090 | 191,531 | n/e | n/e | n/e |

- Context populations, rs145600547 vs rs117463339: **AFR** D′ 0.874, r² 0.678 · **AMR** D′ 1.000, r² 0.495 · **SAS** D′ 0.885, r² 0.448.
- n/e = no 1000G Phase 3 LD estimate returned by Ensembl (empty list; `null` in JSON). n/r = MAF not reported in the Ensembl variation record (EAF ≈ 0.03 in GCKD/METSIM: Schlosser 2023; Yin 2022).
- Raw values: EUR r² 0.720858, D′ 0.959957; ALL r² 0.479698, D′ 0.914856; EAS r² 0.098069, D′ 0.741097.
- **Reading:** strong LD in Europeans (r² 0.72, not 1.0) and near-independence in East Asians (r² 0.10) → the ERO1A H₂O₂
  hypothesis (Sekula et al. 2020) is most parsimoniously an LD shadow of TXNDC16 Ala180Gly in European cohorts; conditional
  regression on both variants is still required to exclude an independent ERO1A effect; EAS cohorts can separate the loci.
