# AlphaFold 3 modelling of a closed, NADPH-bound ERFAD–ERp90 holo complex: a gated, cation-lined halide chamber and a conserved ARG403 relay axis at Conjecture #292

**Author:** Gilboda (@gilboda1), Ph.D.
**Version:** 1.1 · 2026-12-26
**업데이트: 2026-12-26 11:00 KST**
**Repository:** `erfad-6bt-holo-audit` (GitHub) · archived on Zenodo (DOI deposited on release)
**Licence:** code MIT · manuscript, tables and figures CC BY 4.0
**Status:** computational preprint — not peer reviewed; no wet-lab data are reported here

> **AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at <https://alphafoldserver.com/output-terms>. See also the full text in [`terms_of_use.md`](terms_of_use.md) and [`NOTICE.md`](NOTICE.md).

---

## Abstract

**Background.** Claude Conjecture #292 (Version 1, 17 December 2026) proposes that the human endoplasmic-reticulum flavoprotein **ERFAD** (`FOXRED2`, UniProt `Q8IWF2`) together with its thioredoxin-fold partner **ERp90** (`TXNDC16`, UniProt `Q9P2K2`) may catalyse C-6 bromination of tryptophan, the source of circulating 6-bromotryptophan (6-BT). The genetic anchor is strong — a rare-variant burden in `FOXRED2` lowers plasma 6-BT by 0.77 SD (P ≈ 1.2 × 10⁻¹⁶, n = 4,709) and three `TXNDC16` missense variants lower it by 0.51–1.18 SD per allele (n = 6,136) — but no enzymatic turnover has ever been demonstrated. A first structural audit (Rodrigues, 23 December 2026, Zenodo `10.5281/zenodo.25575661`) used static AlphaFold DB monomers to map the catalytic chamber and the GWAS substitutions. It did not model an explicit **holo complex with NADPH and ERp90**, nor did it test whether the active site is gated, how ERp90 engages ERFAD, or which ERFAD/ERp90 surface is under the strongest evolutionary selection.

**Results.** We ran four AlphaFold Server (AF3) jobs: (i, ii) the full five-chain assembly ERFAD + ERp90 + NPB(25–53) + FAD + NADPH, in two independent runs with different seeds; (iii) the holo six-mer ERFAD + NPB(6-mer) + FAD + NADPH; and (iv) the same assembly without NADPH. In the holo jobs the ERFAD–FAD and ERFAD–NADPH pairs reach near-crystal confidence (pair ipTM 0.98 / 0.97 in the holo six-mer; 0.91 / 0.88 in the full complex), and the **Ile79(CD1)–Phe398(CE1) gate closes from 5.59 Å in the apo AlphaFold DB model to 4.06 Å in the full complex (holo six-mer 4.71 Å; 4.30–4.48 Å without NADPH)**. FAD(N5)–NADPH(C4N) is 4.91 Å (4.82–4.95 Å across models) and the catalytic glutamate Glu227 contacts NADPH(C4N) at 2.71 Å. ERp90 forms a large interface (86 ERFAD ↔ 95 ERp90 residues within 4.5 Å; ERFAD–ERp90 pair ipTM 0.79, reproduced at 0.77 in run 2) but **builds no part of the active site**: its closest atom to FAD-C4a is Asp454(OD2) at 25.38 Å, and the three 6-BT GWAS substitutions sit 18.75 Å (Ala180 → Phe547), 27.90 Å (Thr186) and 34.30 Å (Asp564 → Met622) from the nearest ERFAD surface. Deep-MSA conservation (first 2,000 records of the AF3 unpaired MSA) separates the catalytic core (eight residues, mean 94.6 %) from the non-conserved surface patch on which AF3 placed the NPB 6-mer (ten residues, mean 42.6 %; global mean 48.9 %) — rejecting that patch as a primary substrate site (a false-positive filter). ERFAD **Arg403 (99.9 % identity, 19 conserved Cα neighbours within 10 Å)** heads a continuous, hyper-conserved relay chain toward the flavin (Arg403 → Asp98 98.7 % → Ser101 96.2 % → Leu102 95.5 % → Phe402 93.2 % → Tyr404 92.8 % → Asn100 → His400 → FAD-C4a). In ERp90, the strongest conserved hotspot cluster (His173 97.4 %, Arg174 97.2 %, Met177 89.5 % [14 conserved neighbours], Glu178 96.9 %, **Ala180 94.1 % — rs117463339**, Phe189 98.8 %, Leu134 96.0 %) surrounds the Ala180 substitution, and neither catalytic CXXC motif of thioredoxin is present. Finally, a grid scan of the holo six-mer finds the catalytic chamber 5.31 Å from FAD-C4a (clearance 1.83 Å, carbon wall 76.5 %, formal-charge Coulomb proxy +0.372 e Å⁻¹) and it is **sealed to straight-line paths: 0 of 200 escape rays (Fibonacci sphere) reach solvent** with a 1.2 Å clearance from the chamber centre (median free reach 0.75 Å, maximum 2.5 Å), and likewise 0/200 from FAD-C4a once the FAD ligand itself is excluded from the collision set (v1.1; origin clearance 2.03 Å, median free reach 2.25 Å, maximum 11.25 Å). The static NADPH-bound (J2) and NADPH-free (J3) models show no gate-opening difference (gate ranges 3.93–4.71 Å vs 4.30–4.48 Å).

**Conclusion.** AF3 models a closed, NADPH-bound ERFAD active site with no straight-line tunnel from the catalytic chamber to solvent, and positions ERp90 as a structural/regulatory partner rather than a catalytic subunit. Whether the Ile79–Phe398 gate opens dynamically to admit Br⁻/Trp — and whether NADPH occupancy modulates it — remains a hypothesis for MD and experiment; the straight-line ray test on a static model does not exclude curved tunnels or dynamic opening. The conserved Arg403 relay axis, the single strongest interface anchor ERp90 Asp373 (91.4 %) against ERFAD Arg582/Arg583, and the Ala180 hotspot cluster define three directly testable mutagenesis targets. All numbers are recomputed by a single script (`scripts/analyze_af3_suite.py`).

**Keywords:** ERFAD, FOXRED2, ERp90, TXNDC16, 6-bromotryptophan, AlphaFold 3, flavin-containing monooxygenase, halogenase, Conjecture #292, deep MSA conservation, catalytic chamber

---

### Document information

| Item | Value |
| --- | --- |
| Title | AlphaFold 3 modelling of a closed, NADPH-bound ERFAD–ERp90 holo complex: a gated, cation-lined halide chamber and a conserved ARG403 relay axis at Conjecture #292 |
| Author · version | Gilboda (@gilboda1), Ph.D. · v1.1 |
| Data date | 2026-12-26 (KST) — AlphaFold Server outputs (4 jobs × 5 models), AlphaFold DB v6 Q8IWF2 |
| **업데이트** | **업데이트: 2026-12-26 11:00 KST** |
| Status | computational preprint — not peer reviewed; no wet-lab data |

**Version history**

| Version | Date · update | Changes |
| --- | --- | --- |
| v1.0 | 2026-12-26 | First release: four AF3 jobs (models 0–4), deep MSA (n = 2,000), interface/salt-bridge map, cavity scan and escape-ray test. |
| v1.1 | 업데이트: 2026-12-26 11:00 KST | (1) Author degree corrected to Ph.D.; (2) escape-ray self-collision bug fixed — `ray_escape(origin, exclude_mask)` now excludes the FAD ligand atoms for the FAD-C4a origin (origin clearance 2.03 Å): 0/200 rays escape, median free reach 2.25 Å, longest 11.25 Å; the v1.0 value (0 Å reach) is retained only as a documented invalid artefact, and the valid chamber-centre result (0/200; median 0.75 Å, max 2.50 Å; origin clearance 1.83 Å) is unchanged; (3) the NADPH gate-opening hypothesis is downgraded to a static-model null result (J2 3.93–4.71 Å vs J3 4.30–4.48 Å), to be tested by MD/experiment; (4) the limitation that straight rays say nothing about curved tunnels or dynamic gate opening is stated explicitly. |

---

## 1. Introduction

Endogenous 6-bromotryptophan (6-BT) circulates in human blood and its lower concentration predicts progression of chronic kidney disease (Tin et al., 2018). Mammalian bromination has historically been attributed to heme peroxidases (myeloperoxidase, eosinophil peroxidase, peroxidasin) that generate diffusible hypobromous acid, even though neuropeptide B (NPB) purified from bovine hypothalamus carries a regiospecific C-6 bromination on its N-terminal tryptophan (Fujii et al., 2002; Tanaka et al., 2003).

Claude Conjecture #292 (Version 1, 17 December 2026) proposes that human **ERFAD** (*endoplasmic reticulum flavoprotein associated with degradation*, `FOXRED2`, `Q8IWF2`; Riemer et al., 2009) and its co-immunoprecipitating thioredoxin-domain partner **ERp90** (`TXNDC16`, `Q9P2K2`; Riemer et al., 2011) constitute a human flavin-dependent tryptophan brominase. Four lines of evidence support the conjecture: (1) human genetic associations — rare `FOXRED2` protein-altering variants lower plasma 6-BT by 0.774 SD (P = 1.18 × 10⁻¹⁶; n = 4,709; Scherer et al., 2025) and three `TXNDC16` missense variants (Ala180Gly `rs117463339`, Thr186Ser `rs141268117`, Asp564Gly `rs61744423`) lower it by −1.05, −1.18 and −0.51 SD per allele (n = 6,136; Yin et al., 2022), whereas peroxidase genes show little or no effect; (2) two `PF13738` relatives are biochemically validated brominases — sponge **OroF** (pyrrole dibrominase; Kim et al., 2026) and bacterial **DarH** (darobactin tryptophan C5-brominase; Böhringer et al., 2023), neither of which produces chlorinated product with KCl alone; (3) both genes are strongly enriched in the brominated-dye gland of the sea snail *Dicathais orbita*; and (4) serum bromotryptophan persists in germ-free mice.

A first independent structural audit (Rodrigues, 2026-12-23; Zenodo `10.5281/zenodo.25575661`) established, from AlphaFold DB monomer models and Foldseek searches, that human ERFAD and DarH share a 1.22 Å Cα core fold (TM-score 0.879), that 14 chamber residues within 8 Å of FAD-C4a are clade-enriched, and that `Ile336Met` and `Val177Ile` map onto a buried core and an unannotated ER disulfide (Cys34–Cys175) respectively. That audit deliberately used static monomers: it did not model NADPH in the ERFAD pocket, did not model the ERFAD–ERp90 heterodimer in one coordinate frame, and did not test whether the active site is accessible in the holo state.

Here we ask three follow-up questions with **AlphaFold Server (AF3)** models of the assembled holo complex:

1. Does AF3 reproduce a chemically competent holo active site when NADPH, FAD, ERp90 and an N-terminally tryptophanyl peptide are modelled together, and how reproducible is it across seeds?
2. What is the geometric and evolutionary role of ERp90 — does it contribute to the catalytic site, and where do the three 6-BT-associated `TXNDC16` substitutions lie?
3. Is the holo active site open to solvent, and which surface residues form the most conserved route between the protein exterior and the flavin?

---

## 2. Methods

### 2.1 AlphaFold Server jobs

Four jobs were submitted to AlphaFold Server (<https://alphafoldserver.com>) as JSON job files (included verbatim in [`inputs/`](inputs/)); chains were built from the mature ectodomain sequences present in the AlphaFold Server job requests:

| Job | File | Seed | Chain A | Chain B | Chain C | Ligands |
| --- | --- | --- | --- | --- | --- | --- |
| J1 full 5-chain (run 1) | `01_erfad_erp90_fad_ndp_npb29.json` | 1356536054 | ERFAD 658 aa (`Q8IWF2` 27–684) | ERp90 798 aa (`Q9P2K2` 28–825) | NPB 25–53 (29 aa) | FAD (`CCD_FAD`), NADPH (`CCD_NDP`) |
| J1′ replicate (run 2) | same sequence, seed 1672360623 | 1672360623 | ERFAD | ERp90 | NPB 25–53 | FAD, NADPH |
| J2 holo 6-mer | `02_erfad_fad_ndp_npb6mer.json` | 2058680146 | ERFAD | NPB 6-mer `WYKPAA` | — | FAD, NADPH |
| J3 no-NADPH control | `03_erfad_fad_npb6mer_nondp.json` | 60651066 | ERFAD | NPB 6-mer `WYKPAA` | — | FAD |
| Apo reference | AlphaFold DB v6 model of `Q8IWF2` | — | ERFAD (684 aa) | — | — | — |

Each AF3 job returns five models (0–4) with a `summary_confidences` JSON (overall ipTM, pTM, ranking score, per-chain and chain-pair ipTM, and chain-pair minimum PAE) and mmCIF coordinates in which the B-factor column stores per-atom pLDDT.

**Residue numbering.** Throughout this paper residue numbers follow the UniProt full-length sequences (`Q8IWF2`, 684 aa; `Q9P2K2`, 825 aa). Because AF3 was given the mature sequences (ERFAD 27–684; ERp90 28–825), the mmCIF author residue number of the ERFAD chain equals the full-length number minus 26 and that of the ERp90 chain equals the full-length number minus 27; the script derives both offsets from chain length.

### 2.2 Confidence metrics and geometric measurements

Overall and chain-pair ipTM and the minimum PAE between chain pairs were read from `summary_confidences_*.json`. For chain-pair values the reported PAE_min is the smaller of the two directed entries (i→j, j→i); both directed values are stored in `results/verified_numbers.json`. Reported interatomic distances are minimum heavy-atom distances between the named atoms or residues. Model 0 is reported in the main text; ranges over models 0–4 are given where informative.

The **gate distance** is defined as the distance between Ile79 CD1 and Phe398 CE1. The **apo** value (5.59 Å) is measured on the AlphaFold DB v6 model of `Q8IWF2` (`AF-Q8IWF2-F1-model_v6`), which uses full-length numbering directly. FAD C4a is the isoalloxazine C4a atom (mmCIF label `C4X` under the CCD `FAD` chemical component); NADPH nicotinamide C4n is `C4N` (`NDP`).

### 2.3 Interface and salt-bridge analysis

ERFAD–ERp90 contact residues are defined at 4.5 Å minimum heavy-atom distance (run 1, model 0). Interfacial salt bridges are charged methyl-/guanidinium-/carboxylate-group pairs (Arg NH1/NH2, Lys NZ, Asp OD1/OD2, Glu OE1/OE2, His ND1/NE2) with at least one atom pair within 4.0 Å across the interface; all such pairs are reported with their minimum distance and the conservation of both residues.

### 2.4 Deep-MSA conservation and conserved-neighbour hotspots

The AF3 unpaired MSAs of ERFAD (chain a) and ERp90 (chain b) were used as delivered by AlphaFold Server. The first **n = 2,000 records including the query** were analysed. For each alignment column the per-position identity is the fraction of non-gap residues that match the query (gap-normalised identity); the gap fraction is reported separately. "Conserved-neighbour count" (hotspot score) of a residue is the number of residues whose Cα lies within 10.0 Å whose own per-position identity is ≥ 80 % (residues with identity < 80 % are not scored).

### 2.5 Holo pocket scan, Coulomb proxy and escape-ray test

The holo six-mer (J2, model 0) was analysed after deleting the NPB 6-mer chain, leaving ERFAD + FAD + NADPH. Heavy atoms were assigned Bondi van der Waals radii (C 1.70, N 1.55, O 1.52, S 1.80, P 1.80 Å). The **clearance** of a point is min over atoms (distance − vdW radius). A cubic grid (step 0.25 Å) was scanned within 3–10 Å of FAD-C4a; grid points with clearance ≥ 1.65 Å were clustered greedily by descending clearance with a 2.0 Å cluster radius. For each cluster the representative point is its highest-clearance grid point; its **wall** is the set of heavy atoms within 4.5 Å (carbon-wall % = fraction of carbon atoms), its **electrostatic proxy** is Σ qᵢ/rᵢ over atoms within 15 Å with formal charges (+1 on Arg NH1/NH2 split 0.5/0.5 and on Lys NZ; −1 on Asp/Glu carboxylate oxygens split 0.5/0.5; +0.25 on His ND1/NE2), without dielectric screening.

**Escape-ray test.** From the catalytic chamber centre (and from FAD-C4a itself), rays were cast in 200 Fibonacci-sphere directions and sampled every 0.25 Å out to 20 Å. A direction "escapes" only if every sampled point has clearance ≥ 1.2 Å. The free reach is the distance to the first blocked sample. **v1.1 correction of the FAD-C4a origin.** The chamber-centre origin lies in free space (clearance 1.83 Å ≥ 1.2 Å) and is tested against every heavy atom of ERFAD + FAD + NADPH. The FAD-C4a origin is itself a FAD atom, so for this origin the FAD ligand atoms are excluded from the collision set (`ray_escape(origin, exclude_mask=FAD)`); the start point then has a clearance of 2.03 Å to the nearest non-FAD atom (NADPH N7N). Without this exclusion the origin atom collides with itself at s = 0 (clearance −1.70 Å < 1.2 Å) and every direction is blocked at once — the v1.0 "0/200, free reach 0 Å from FAD-C4a" was this self-collision artefact and is kept in the results only as a documented invalid record. The origin clearance is reported alongside every ray result so that a ray test is accepted only when its start point is itself free space (≥ 1.2 Å). A blocked straight ray demonstrates the absence of a straight-line path in the static holo structure only; curved tunnels and dynamic gate opening are not tested.

### 2.6 Software and data statement

All arithmetic is performed by [`scripts/analyze_af3_suite.py`](scripts/analyze_af3_suite.py) (Python ≥ 3.9, NumPy only) on the raw AF3 outputs. **No docking or molecular-mechanics software was used** — in particular no AutoDock, Glide or similar automated ligand-binding predictor, consistent with the AlphaFold Server Output Terms of Use (use restriction 2). No molecular dynamics was run; the pocket scan is a static geometric analysis. AlphaFold Server output coordinates are not redistributed in this repository; the repository ships the input job JSONs, the analysis script, the derived tables and the figures.

---

## 3. Results

### 3.1 Four AF3 jobs converge on a closed holo ERFAD active site

Table 2 summarises the four jobs. The holo six-mer (J2) gives the highest confidence: overall ipTM 0.94, pTM 0.88, ranking score 0.97, with chain-pair ipTM **0.98 (PAE_min 0.93 Å) for ERFAD–FAD** and **0.97 (1.12 Å) for ERFAD–NADPH** — the ligand is placed with near-experimental displacement error. In the full five-chain complex (J1) the ERFAD–FAD (0.91, 1.57 Å) and ERFAD–NADPH (0.88, 2.11 Å) pairs remain at high confidence, and ERFAD–ERp90 reaches 0.79 (PAE_min 1.83 Å). The replicate run with a different seed (J1′) reproduces every value within 0.02–0.03 ipTM (ERFAD–FAD 0.88; ERFAD–NADPH 0.85; ERFAD–ERp90 0.77).

The 29-residue peptide NPB(25–53) is **not docked** in either J1 run: its chain-pair ipTM is 0.16 (PAE_min 23.66 Å) and its Trp1 indole is 58.08 Å from FAD-C4a in model 0. The 6-mer `WYKPAA` (J2) is also not docked (pair ipTM 0.51, PAE_min 11.03 Å; Trp1 indole 31–37 Å from FAD-C4a across models 0–4). Shortening the peptide does not improve its position; as shown in §3.5, the holo pocket admits no straight-line path to solvent, which is consistent with AF3's failure to place a substrate inside it (curved tunnels or gate opening are not probed by that static ray scan).

**Table 2. AlphaFold 3 confidence across the four jobs (model 0; models 0–4 range for overall ipTM).**

| Job | overall ipTM | pTM | ranking | ERFAD–FAD | ERFAD–NADPH | ERFAD–ERp90 | FAD–NADPH | ERFAD–peptide |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| J1 full 5-chain, run 1 | 0.78 (0.76–0.78) | 0.69 | 0.82 | 0.91 (1.57 Å) | 0.88 (2.11 Å) | 0.79 (1.83 Å) | 0.69 (2.07 Å) | 0.16 (23.66 Å) |
| J1′ full 5-chain, run 2 | 0.75 (0.74–0.75) | 0.67 | 0.80 | 0.88 (2.03 Å) | 0.85 (2.89 Å) | 0.77 (1.95 Å) | 0.61 (2.67 Å) | 0.14 (23.68 Å) |
| J2 holo 6-mer | 0.94 (0.93–0.94) | 0.88 | 0.97 | 0.98 (0.93 Å) | 0.97 (1.12 Å) | — | 0.82 (1.32 Å) | 0.51 (11.03 Å) |
| J3 no-NADPH | 0.91 (0.91–0.92) | 0.84 | 0.95 | 0.98 (0.88 Å) | — | — | — | 0.38 (16.48 Å) |

Values are chain-pair ipTM with minimum inter-chain PAE in parentheses (the smaller of the two directed PAE_min entries).

### 3.2 Active-site geometry: a closed Ile79–Phe398 gate, FAD–NADPH at 4.9 Å, and Glu227 in contact with NADPH

Across all jobs the cofactor geometry is stable (Table 3, Figure 1B):

- **FAD(N5) – NADPH(C4N)** is 4.91 Å in J1 (4.67–4.91 Å over models 0–4), 5.03 Å in J1′ and 4.95 Å in J2 (4.82–4.95 Å) — the flavin and nicotinamide rings face each other at the classic hydride-transfer separation (FAD C4a – NADPH C4N 6.12 / 6.25 / 6.13 Å). FAD pLDDT in the pocket is 91.8 (J1) and 98.2 (J2).
- **Glu227 – NADPH(C4N)** is 2.71 Å in J1 (2.80 Å in J1′, 2.96 Å in J2) and Asn223 – C4N is 3.83 / 3.99 / 3.92 Å: the catalytic glutamate sits directly on the nicotinamide face.
- The **Ile79(CD1) – Phe398(CE1) gate** is 4.06 Å in J1 (range 4.06–4.50 Å over models 0–4), 4.33 Å in J1′ (4.03–4.57 Å), 4.71 Å in J2 (3.93–4.71 Å) and 4.30–4.48 Å without NADPH (J3; model 0 4.31 Å). In the apo AlphaFold DB model the same atoms are **5.59 Å** apart. Ile79 and Phe398 also flank the flavin: Ile79 – FAD-C4a 4.32 Å and Phe398 – FAD-C4a 4.84 Å (J1). **The static AF3 models show no gate-opening difference attributable to NADPH**: the NADPH-bound J2 and NADPH-free J3 ranges overlap (3.93–4.71 Å vs 4.30–4.48 Å) and model 0 is even slightly tighter in J3 (4.31 Å) than in J2 (4.71 Å). Every holo job is narrower than apo (5.59 Å), so the closure is present with and without NADPH.
- The two ERFAD disulfides close cleanly: **Cys34–Cys175 1.89 Å** and **Cys601–Cys615 1.98 Å** (J1); the three ERp90 thioredoxin-family disulfides are 1.91 Å (Cys84–Cys93), 2.03 Å (Cys216–Cys226) and 1.93 Å (Cys449–Cys456).
- Chamber residues line the flavin: Ser80 5.02 Å, Asn100 7.03 Å, Trp99 7.77 Å, Arg260 8.01 Å, His400 8.22 Å, Trp341 9.37 Å, Arg403 12.74 Å from FAD-C4a (J1); the GWAS residues are further out — Ile336 17.59 Å from FAD-C4a and 12.07 Å from NADPH C4N, Val177 26.18 Å.

**Table 3. Key distances (Å), model 0.**

| Measurement | J1 full 5-chain | J1′ run 2 | J2 holo 6-mer | J3 no-NADPH | Apo AFDB |
| --- | --- | --- | --- | --- | --- |
| FAD(N5) – NADPH(C4N) | 4.91 | 5.03 | 4.95 | — | — |
| FAD(C4a) – NADPH(C4N) | 6.12 | 6.25 | 6.13 | — | — |
| Glu227 – NADPH(C4N) | 2.71 | 2.80 | 2.96 | — | — |
| Asn223 – NADPH(C4N) | 3.83 | 3.99 | 3.92 | — | — |
| **Ile79(CD1) – Phe398(CE1) gate** | **4.06** | 4.33 | 4.71 | 4.31 | **5.59** |
| gate range, models 0–4 | 4.06–4.50 | 4.03–4.57 | 3.93–4.71 | 4.30–4.48 | — |
| Ile79 – FAD-C4a | 4.32 | 4.30 | 4.74 | 4.36 | — |
| Phe398 – FAD-C4a | 4.84 | 4.98 | 4.82 | 4.78 | — |
| Cys34–Cys175 (SG–SG) | 1.89 | 1.89 | 1.90 | 1.85 | — |
| Cys601–Cys615 (SG–SG) | 1.98 | 2.01 | 2.00 | 1.89 | — |
| Trp1(indole) of peptide – FAD-C4a | 58.08 | 51.19 | 36.94 | 26.33 | — |

### 3.3 ERFAD–ERp90 interface: a large heterodimer whose surface is far from the flavin

In J1 the ERFAD–ERp90 interface buries **86 ERFAD residues against 95 ERp90 residues** (≤ 4.5 Å heavy-atom contact). Yet ERp90 contributes nothing to the catalytic site: its closest atom to FAD-C4a is **Asp454(OD2) at 25.38 Å**. The three 6-BT-associated `TXNDC16` substitutions likewise map to the ERp90 surface facing ERFAD, not to the flavin site (Table 4): **Ala180 is 18.75 Å** from its nearest ERFAD residue (Phe547), Thr186 **27.90 Å** (Phe547) and Asp564 **34.30 Å** (Met622).

The interfacial salt-bridge map contains six charged pairs within 4.0 Å (Table 4). The most strongly conserved anchor is the two-pronged **ERp90 Asp373 (91.4 % identity) – ERFAD Arg582 (61.8 %) / Arg583 (46.8 %)**, at 2.52 Å and 3.43 Å; further conserved pairs are Arg556 (51.9 %) – Asp753 (69.4 %) at 2.48 Å and Arg353 (53.5 %) – Glu96 (68.3 %) at 3.58 Å. Pairs involving poorly conserved ERFAD residues (Asp590 20.3 % – Lys740 50.8 %, 2.54 Å; Lys610 47.4 % – Glu738 30.3 %, 2.64 Å) are likely peripheral. The conserved ERFAD interface residues themselves are moderately variable (Arg582 61.8 %, Arg583 46.8 %, Arg353 53.5 %, Arg556 51.9 %), whereas Phe547 (18.3 %) and Met622 (19.9 %) — the ERFAD residues nearest the `TXNDC16` variants — are not conserved at all.

**Table 4. ERFAD–ERp90 interface (run 1, model 0): conservation and salt bridges.**

| ERFAD residue (identity %) | ERp90 residue (identity %) | Atom pair | d (Å) |
| --- | --- | --- | --- |
| **Arg582 (61.8 %)** | **Asp373 (91.4 %)** | NH2–OD1 | **2.52** |
| **Arg583 (46.8 %)** | **Asp373 (91.4 %)** | NH2–OD1 | **3.43** |
| Arg556 (51.9 %) | Asp753 (69.4 %) | NH2–OD2 | 2.48 |
| Arg353 (53.5 %) | Glu96 (68.3 %) | NH2–OE2 | 3.58 |
| Asp590 (20.3 %) | Lys740 (50.8 %) | OD2–NZ | 2.54 |
| Lys610 (47.4 %) | Glu738 (30.3 %) | NZ–OE1 | 2.64 |

Additional charged pairs ≤ 4.0 Å: ERFAD Arg501 (13.9 %) – ERp90 Glu207 (19.2 %), 2.79 Å; His634 (72.4 %) – Asp383 (54.1 %), 3.09 Å; His551 (15.0 %) – Glu199 (27.5 %), 3.90 Å.

| ERp90 variant (6-BT GWAS) | Conservation | Distance to FAD-C4a (Å) | Nearest ERFAD residue | Distance (Å) |
| --- | --- | --- | --- | --- |
| Ala180 (rs117463339, β = −1.05 SD) | 94.1 % | 49.46 | Phe547 | **18.75** |
| Thr186 (rs141268117, β = −1.18 SD) | 17.6 % | 56.22 | Phe547 | 27.90 |
| Asp564 (rs61744423, β = −0.51 SD) | 49.2 % | 79.18 | Met622 | 34.30 |
| Asp454 (closest ERp90 atom to FAD-C4a) | 32.6 % | 25.38 (OD2) | — | — |

### 3.4 Deep-MSA conservation: catalytic core 94.6 %, NPB-6-mer patch 42.6 %, and a hyper-conserved Arg403 relay

The AlphaFold Server unpaired MSA for ERFAD contains 5,992 records; analysis of the first 2,000 records (including the query) gives a global mean per-position identity of **48.9 %** (median 44.1 %) with a mean gap fraction of 40.4 % (Figure 2B).

**The NPB-6-mer patch is not conserved (false-positive rejection).** AF3 placed the `WYKPAA` peptide on an exposed hydrophobic patch (Leu242, Tyr270, Leu278, Leu279, Glu280, Ser281, Val298, Phe326, Ala327, Met328). The ten patch residues average **42.6 % identity (range 6.7–94.9 %)**, below the global mean: Glu280 40.2 %, Ser281 6.7 %, Met328 13.5 %, Leu242 16.2 %, Ala327 27.4 %, Leu278 41.6 %, Phe326 55.0 %, Val298 59.5 %, Leu279 71.4 %. Only Tyr270 (94.9 %) is conserved, apparently as a structural anchor. This patch is therefore **not** a conserved substrate-entry site — the repeated placement of the peptide there reflects an accessible hydrophobic surface, not a binding pocket.

**The catalytic core is hyper-conserved.** The eight catalytic residues average **94.6 % (range 87.5–99.1 %)**: Arg260 99.1 %, Glu227 98.4 %, Ser80 96.5 %, Asn223 96.4 %, Trp99 95.9 %, Asn100 95.4 %, His400 87.9 %, Ile79 87.5 %.

**The Arg403 relay axis.** Outside the 12 Å shell of FAD-C4a, **Arg403 (99.9 % identity; 19 conserved Cα neighbours within 10 Å)** tops the ERFAD conserved-neighbour ranking and initiates a continuous conserved chain descending to the flavin: **Arg403 (99.9 %) → Asp98 (98.7 %) → Ser101 (96.2 %) → Leu102 (95.5 %) → Phe402 (93.2 %) → Tyr404 (92.8 %) → Asn100 (95.4 %) → His400 (87.9 %) → FAD-C4a**. (The highest conserved-neighbour scores in the whole protein belong to the N-terminal helix cluster around residues 40 and 39 — 97.1 % and 99.9 % identity, 22 and 17 neighbours — which lies in the FAD-binding Rossmann element, not on the relay.) Arg403 itself sits 12.7 Å from FAD-C4a and 12.5 Å from ERp90, at the surface-to-chamber boundary. It is the most attractive candidate for a proton/halide relay spine linking the protein exterior to the catalytic chamber.

**ERp90: an Ala180-centred conserved hotspot cluster and no catalytic CXXC.** ERp90 is metazoan-specific: its per-position identity is low overall (mean 47.9 % across 2,000 records) because the alignment is dominated by sequences with large gaps (three `TXNDC16` GWAS positions have 71–73 % gaps; Asp454 has only 13 % gaps — a bacterial core that is poorly conserved, 32.6 %). In the conserved-neighbour scan (identity ≥ 80 %, Cα ≤ 10 Å) the top-scoring ERp90 residue is **Met177 (14 conserved neighbours, 89.5 %)**, surrounded by a tight cluster of hyper-conserved residues: His173 97.4 %, Arg174 97.2 %, Glu178 96.9 %, **Ala180 94.1 %** (rs117463339), Phe189 98.8 % and Leu134 96.0 % — with Met177, Glu178, Phe189 and Leu134 all 3.28–3.91 Å from Ala180. Neither canonical thioredoxin catalytic motif (CXXC) is present; the three ERp90 disulfides are Cys84–Cys93, Cys216–Cys226 and Cys449–Cys456, spaced 7–10 residues apart and structurally non-catalytic. Among the three GWAS substitutions, only **Ala180 (94.1 %)** is strongly conserved (Thr186 17.6 %, Asp564 49.2 %), marking it as the functional site of the cluster.

### 3.5 The holo pocket admits no straight-line path to solvent; the catalytic chamber is a cation-lined, carbon-walled cavity

A grid scan of the holo six-mer (ERFAD + FAD + NADPH, peptide removed) within 3–10 Å of FAD-C4a finds eight cavities with clearance ≥ 1.65 Å (Table 5, Figure 4A). The cavities split into two families: a cavity running past Leu184/Trp341/Thr384 toward Trp341 (rank 1, clearance 2.00 Å, 7.79 Å from C4a, carbon wall 90.9 %) and a pocket toward Tyr364/His387/NDP (rank 2, 1.98 Å), and — closest to the flavin — the **catalytic chamber at 5.31 Å from FAD-C4a (rank 6, clearance 1.83 Å)**, whose wall is built of exactly the catalytic residues: **Ile79, Ser80, Trp99, Val256, Arg260, Phe398, His400 and FAD**. Its wall is 76.5 % carbon and it carries the highest formal-charge Coulomb proxy among the flavin-proximal cavities (+0.372 e Å⁻¹; 15 Å cutoff), i.e. a hydrophobic-walled, electropositive cavity that is well suited to a dehydrated halide ion.

**The holo active site admits no straight-line path to solvent.** Of 200 straight-line rays cast from the catalytic chamber centre, **none (0/200)** reaches the solvent at 20 Å with a 1.2 Å clearance; the median free reach is 0.75 Å and the longest 2.5 Å (Figure 4B). The same test from the FAD-C4a atom, with the FAD ligand itself excluded from the collision set (v1.1; origin clearance 2.03 Å, §2.5), still gives **0/200** escaping directions, with a median free reach of 2.25 Å and a longest free reach of 11.25 Å (the v1.0 value of 0 Å free reach was a self-collision artefact and is superseded; see Methods §2.5). In other words, in the static NADPH-bound holo model there is no straight line-of-sight tunnel from the flavin to the exterior. This is consistent with — but does not prove — entry through a conformational opening such as the Ile79–Phe398 gate (closed at 4.06 Å in this structure, 5.59 Å apo), and it is consistent with AF3 repeatedly placing the NPB peptide outside the protein. Because the ray test is geometric and static, it neither detects curved tunnels nor reports on gate dynamics; those require MD or experiment. We also note that the gate is equally closed without NADPH (J3 4.30–4.48 Å; §3.2).

**Table 5. Holo pocket scan of the holo six-mer (peptide removed); grid 0.25 Å, clearance ≥ 1.65 Å.**

| Rank | Clearance (Å) | Distance to FAD-C4a (Å) | Grid pts | Carbon wall (%) | Σq/r (e Å⁻¹) | Wall residues |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 2.00 | 7.79 | 143 | 90.9 | +0.230 | Leu184, Trp341, Thr384, FAD, NDP |
| 2 | 1.98 | 8.57 | 219 | 75.0 | +0.292 | Leu184, Tyr364, Thr384, His387, NDP |
| 3 | 1.94 | 9.97 | 34 | 50.0 | +0.400 | Tyr255, Lys363, Tyr364, Tyr391, NDP |
| 4 | 1.92 | 7.71 | 32 | 78.6 | +0.191 | Phe68, Leu184, Thr384, FAD |
| 5 | 1.87 | 9.39 | 59 | 66.7 | +0.127 | Lys77, Glu227, Asn263, NDP |
| **6** | **1.83** | **5.31** | 24 | **76.5** | **+0.372** | **Ile79, Ser80, Trp99, Val256, Arg260, Phe398, His400, FAD** |
| 7 | 1.70 | 6.66 | 10 | 69.2 | +0.234 | Thr384, Gly397, Phe398, FAD, NDP |
| 8 | 1.68 | 8.30 | 1 | 56.2 | +0.099 | Phe68, Gly183, Leu184, FAD |

Rank 6 is the "catalytic chamber" (the cavity closest to FAD-C4a). Escape rays (200 Fibonacci directions; clearance ≥ 1.2 Å out to 20 Å): from the chamber centre 0/200 (median free reach 0.75 Å, max 2.50 Å; origin clearance 1.83 Å); from FAD-C4a, FAD ligand excluded (v1.1) 0/200 (median free reach 2.25 Å, max 11.25 Å; origin clearance 2.03 Å). The v1.0 from-FAD-C4a value (0/200, 0 Å reach, origin clearance −1.70 Å) was a self-collision artefact and is retained only as an invalid record in `verified_numbers.json`.

---

## 4. Discussion

**A closed holo ground state; gate dynamics remain a hypothesis.** The central finding is a negative one: when FAD and NADPH are both bound, AF3 builds a catalytic chamber with no straight-line escape path to solvent (0/200 rays from the chamber centre; 0/200 from FAD-C4a with the FAD ligand excluded, v1.1) and a narrow Ile79(CD1)–Phe398(CE1) gate (4.06 Å in the full complex against 5.59 Å in the apo AlphaFold DB model), with Ile79 and Phe398 also pressing on the flavin (4.32 and 4.84 Å from FAD-C4a). The closure is not NADPH-specific: the NADPH-bound J2 and NADPH-free J3 gate ranges overlap (3.93–4.71 Å vs 4.30–4.48 Å), and model 0 is even slightly tighter without NADPH (4.31 Å) than with it (4.71 Å). In these static AF3 models, therefore, **no gate-opening difference is observed between the presence and absence of NADPH**. We treat the idea that NADP⁺ release opens the gate for Br⁻/substrate entry as a hypothesis to be tested by MD and experiment, not as an inference from these models. A hypothetical cycle — NADPH binds and hydride transfer to FAD occurs (FAD(N5)–NADPH(C4N) 4.91 Å; Glu227 2.71 Å from C4N); NADP⁺ leaves; the gate opens transiently to admit Br⁻ and the tryptophan substrate (or peptide) into the positively charged chamber; bromination consumes the C4a-hydroxyflavin; product leaves — is consistent with the earlier observation that rigid NA(D)PH clashes with the closed gate (Rodrigues, 2026-12-23) and with the slow (~60 min) turnover of DarH (Böhringer et al., 2023), but the static models cannot establish it. Curved tunnels and breathing motions that the straight-line test does not sample are likewise not excluded.

**The chamber electrostatics fit a halide.** The catalytic chamber is 76.5 % carbon-walled yet the most electropositive of the flavin-proximal cavities in our formal-charge proxy (+0.372 e Å⁻¹), thanks to Arg260, Arg403 and His400, plus Lys77/Arg260 neighbours. Halide selectivity itself (Br⁻ over Cl⁻, required because physiological Cl⁻ exceeds Br⁻ by >1,000-fold) cannot be decided by this proxy: it depends on the protonation of His400, on the hydrogen-bond geometry around the C4a-hydroperoxide, and on the Tyr270/Trp341 wall. Those are explicit targets for the next computational step (MD with polarisable/charged halides) and for kinetics.

**ERp90 is a structural/regulatory partner, not a subunit of the active site.** The complex interface is large (86 × 95 residues) and reproducible (ipTM 0.79 / 0.77 across seeds), but ERp90 stays >25 Å from the flavin. Its most conserved feature is not the interface itself but the His173–Arg174–Met177–Glu178–Ala180–Phe189 cluster, hit squarely by the strongest 6-BT GWAS substitution Ala180Gly (94.1 % conserved, 3.3–3.9 Å contacts). Two non-exclusive readings are consistent with the data: (i) the cluster is the folding nucleus of ERp90's metazoan-specific domain 1, so Ala180Gly destabilises ERp90 and secondarily depletes ERFAD; or (ii) the cluster is a binding site for ERFAD's C-terminal tail or for the substrate peptide. Either way, the **ERp90 Asp373 (91.4 %) – ERFAD Arg582/Arg583** salt bridge is the single strongest conserved anchor of the heterodimer and gives a clean experimental test: ERp90 D373R, or ERFAD R582E/R583E, should dissociate the complex in co-IP.

**The Arg403 relay axis is the best candidate for surface-to-flavin coupling.** Arg403 is the most conserved residue in ERFAD (99.9 % over 2,000 homologues, 19 conserved neighbours) outside the flavin shell and heads a contiguous conserved path Arg403 → Asp98 → Ser101 → Leu102 → Phe402 → Tyr404 → Asn100 → His400 → FAD-C4a. A salt-bridge/H-bond relay from the surface to His400 and the flavin would be ideally placed to couple proton uptake or halide delivery to the chamber, and it offers an obvious loss-of-function mutant (R403A/R403E) for a reconstitution assay.

**Relation to the earlier structural audit.** Rodrigues (2026-12-23) mapped the catalytic chamber on AlphaFold DB monomers and the GWAS variants on each protein separately. The present work adds: an explicit NADPH-bound holo complex; the gated holo state and its closure; ERFAD–ERp90 complex geometry, interface size and salt-bridge map; the position of all three `TXNDC16` variants in the complex frame; deep-MSA (n = 2,000) conservation of every site of interest from the AF3 MSA; rejection of the AF3 peptide-contact patch as non-conserved; identification of the ERp90 Ala180 hotspot cluster and of the Arg403 relay; and a reproducible, dependency-light script that recomputes every number in this preprint. The two studies agree where they overlap (24–25 Å separation of ERp90 from the flavin in the complex, the catalytic residues lining the chamber, the burial of Ile336 and Val177).

**Proposed experiments.** (1) Recombinant ERFAD ± ERp90 in HEK293 (needed for the two disulfides and N143 glycosylation), with NADPH, KBr (KCl as negative control, KI as comparator), and mature-N-terminal-Trp peptides (NPB > NPW > POMC/NPP) for ≥ 60 min; read out by targeted LC-MS/MS against 5-/6-/7-BT standards. (2) Mutants testing the model: gate (I79A, F398A, I79A/F398A), chamber (H400A, E227Q, R260A, R403A), relay (D98A, S101A), and interface (ERp90 D373R; ERFAD R582E/R583E). (3) For ERp90: A180V/A180D and the Ala180-cluster mutants (M177A, E178A) to separate folding from complex formation.

---

## 5. Limitations

1. **Predictions, not structures.** AlphaFold 3 models are hypotheses. The holo six-mer ipTM (0.94) and ligand PAE (0.93 Å) are high, but no experimental holo structure of ERFAD exists; the gate position, the 4.9 Å FAD–NADPH spacing and the ERp90 interface must be treated as predictions.
2. **Static coordinates.** The cavity scan and escape-ray test sample one rigid model; curved tunnels, breathing motions and gate dynamics are not captured. A blocked straight ray means only that no straight-line path exists in the static holo structure — it does not exclude curved tunnels or dynamic opening of the Ile79–Phe398 gate, and it does not address whether NADPH modulates gate opening (no such difference is observed in these static models: J2 3.93–4.71 Å vs J3 4.30–4.48 Å). The electrostatic proxy uses formal charges without dielectric screening and is meaningful only for ranking cavities.
3. **The cavity convention matters.** Clearance values depend on the vdW radii and grid; an independent re-analysis may rank the cavities slightly differently (the catalytic chamber is rank 6 by clearance in our convention but is unambiguously the closest cavity to FAD-C4a and has the canonical chamber wall).
4. **Conservation is from the AF3 MSA.** Per-position identity from the first 2,000 unpaired MSA records is not phylogenetically weighted and includes many gap-rich sequences; values agree with Foldseek-based clade conservation in direction but not in absolute scale.
5. **Peptide docking failed.** AF3 did not dock NPB or the 6-mer into the active site (expected when no straight-line exit is detected), so this work says nothing about substrate binding pose; only that the externally contacted surface is non-conserved.
6. **No wet-lab validation.** No kinetic, binding or cellular data are reported here.

---

## 6. Data and Code Availability

All inputs, derived tables and scripts are in this repository (archived on Zenodo with a DOI on release):

| Path | Content |
| --- | --- |
| `inputs/01_erfad_erp90_fad_ndp_npb29.json` | AF3 job JSON: full 5-chain complex (ERFAD, ERp90, NPB 25–53, FAD, NADPH) |
| `inputs/02_erfad_fad_ndp_npb6mer.json` | AF3 job JSON: holo six-mer (ERFAD, NPB `WYKPAA`, FAD, NADPH) |
| `inputs/03_erfad_fad_npb6mer_nondp.json` | AF3 job JSON: no-NADPH control (ERFAD, NPB `WYKPAA`, FAD) |
| `scripts/analyze_af3_suite.py` | single reproducibility script — all numbers in this preprint |
| `scripts/make_figures.py` | regenerates Figures 1–4 |
| `results/verified_numbers.json` | machine-readable output of the analysis script |
| `results/verified_numbers.md` | human-readable summary tables from the same run |
| `results/summary_tables.md` | curated tables (this preprint + repository) |
| `figures/fig1…fig4` | Figures 1–4 (PNG, 220 dpi) |
| `terms_of_use.md`, `NOTICE.md`, `LICENSE`, `LICENSE-DATA`, `CITATION.cff` | legal and citation files |

**Reproduction.**

```bash
pip install -r requirements.txt
python3 scripts/analyze_af3_suite.py \
  --run5  <dir with fold_erfad_erp90_fad_ndp_npb29_model_*.cif> \
  --run5b <dir with the replicate run> \
  --holo6 <dir with fold_erfad_fad_ndp_npb6mer_model_*.cif> \
  --nondp <dir with fold_erfad_fad_npb6mer_nondp_model_*.cif> \
  --msa-erfad <..._unpaired_msa_chains_a.a3m> \
  --msa-erp90 <..._unpaired_msa_chains_b.a3m> \
  --apo-pdb <AF-Q8IWF2-F1-model_v6.pdb> \
  --out results/verified_numbers.json --md results/verified_numbers.md
python3 scripts/make_figures.py --msa-erfad <...a.a3m> --holo6 <holo6 dir>
```

Raw AlphaFold Server outputs (mmCIF, confidences JSON, A3M, ZIP) are **not** redistributed here; they are regenerated by submitting the input JSONs to AlphaFold Server.

**AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at <https://alphafoldserver.com/output-terms>. The models analysed here are AlphaFold Server Output / Derivatives, used for non-commercial research and open-source publication only, not for automated protein–ligand interaction prediction (no Glide, AutoDock or similar was used), not for training structure-prediction models, and not for clinical decisions. See `NOTICE.md` and `terms_of_use.md` (full text).

---

## 7. References

1. Anthropic. Claude Conjectures — Conjecture #292, "Human ERFAD, a flavoprotein known for its role in protein degradation, may also brominate tryptophan." Version 1, 17 December 2026. <https://conjectures.claude.com/genome-gazing/292>
2. Rodrigues LF. Independent 3D structural, evolutionary, and secretome audit of human ERFAD (FOXRED2) and ERp90 (TXNDC16) as a candidate tryptophan 6-brominase. Zenodo, 23 December 2026. DOI [10.5281/zenodo.25575661](https://doi.org/10.5281/zenodo.25575661); <https://github.com/birnayt/erfad-structural-audit>
3. Scherer N, Fässler D, Borisov O, et al. *Nature Genetics* 2025;57(1):193–205. doi:10.1038/s41588-024-01965-7; PMID 39747595. — GCKD exome-wide rare-variant burden: FOXRED2 – 6-bromotryptophan, β = −0.774 SD, P = 1.18 × 10⁻¹⁶, n = 4,709.
4. Yin X, Chan LS, Bose D, et al. *Nature Communications* 2022;13:1644. doi:10.1038/s41467-022-29143-5; PMID 35347128. — METSIM plasma metabolome GWAS (n = 6,136 Finnish men): FOXRED2 Ile336Met and three TXNDC16 missense variants.
5. Tin A, Nadkarni G, Evans AM, et al. *Journal of the American Society of Nephrology* 2018;29(7):1939–1947. doi:10.1681/ASN.2017101064; PMID 29777021. — Plasma 6-bromotryptophan and CKD progression (AASK, BioMe).
6. Kim JG, Lin Z, Agarwal V, Schmidt EW. *Journal of the American Chemical Society* 2026;148(2):2580–2589. doi:10.1021/jacs.5c18350; PMID 41506867; PMC12833800. — Sponge OroF, an ERFAD-like pyrrole dibrominase (KBr active, KCl gives no chlorination).
7. Böhringer N, Kramer JC, de la Mora E, et al. *Cell Chemical Biology* 2023;30(8):943–952.e7. doi:10.1016/j.chembiol.2023.06.011; PMID 37451267; PMC12665833. — DarH, a flavin-dependent darobactin tryptophan C5-brominase (KBr/KI active, KCl/KF inactive; turnover ~60 min).
8. Riemer J, Appenzeller-Herzog C, Johansson L, et al. *PNAS* 2009;106(35):14831–14836. doi:10.1073/pnas.0900742106; PMID 19706418. — ERFAD identification (ERAD, ribophorin 332, SEL1L/OS-9/ERdj5).
9. Riemer J, Hansen HG, Appenzeller-Herzog C, Johansson L, Ellgaard L. *PLoS ONE* 2011;6(2):e17037. doi:10.1371/journal.pone.0017037; PMID 21359175. — ERp90: five thioredoxin-like domains, no CXXC motif, co-immunoprecipitates with ERFAD.
10. Hunter FW, Jaiswal JK, Hurley DG, et al. *Biochemical Pharmacology* 2014;89(2):224–235. doi:10.1016/j.bcp.2014.03.001; PMID 24632291. — FOXRED2 as a hypoxia-activated prodrug reductase in HEK293 cells.
11. Fujii R, Yoshida H, Fukusumi S, et al. *Journal of Biological Chemistry* 2002;277(37):34010–34016. doi:10.1074/jbc.M205883200; PMID 12118011. — Bovine hypothalamic NPB, 29 aa, N-terminal tryptophan C-6-brominated.
12. Tanaka H, Yoshida T, Miyamoto N, et al. *PNAS* 2003;100(10):6251–6256. doi:10.1073/pnas.0837789100; PMID 12719537. — NPB/NPW receptors GPR7/GPR8.
13. Hysi PG, et al. *Metabolites* 2022. PMID 35050183. — GWAS GCST90102849, reported trait "5-bromotryptophan levels" (Metabolon COMP 53242, distinct from 6-BT COMP 62503).
14. Schlosser P, Scherer N, Grundner-Culemann F, et al. *Nature Genetics* 2023;55(6):995–1008. doi:10.1038/s41588-023-01409-8; PMID 37277652. — GCKD paired plasma/urine metabolome GWAS; TXNDC16 common missense signals.
15. Bovo S, Bolner M, Schiavo G, et al. *Scientific Reports* 2026. doi:10.1038/s41598-026-68614-3. — Italian Duroc pig plasma metabolome GWAS: TXN2/FOXRED2 region – 6-bromotryptophan.
16. Cruz LC, Habibovic A, Dempsey B, et al. *Redox Biology* 2024;71:103102. doi:10.1016/j.redox.2024.103102; PMID 38430684. — Peroxidasin/HOBr-mediated extracellular-matrix bromination.
17. Phintha A, et al. 2020. PMC7948982. — Halide kinetics of the flavin-dependent tryptophan halogenase Thal (Br⁻/Cl⁻ specificity ≈ 2.7-fold).
18. Abramson J, Adler J, Dunger J, et al. *Nature* 2024;630:493–500. doi:10.1038/s41586-024-07487-w. — AlphaFold 3.
19. Jumper J, Evans R, Pritzel A, et al. *Nature* 2021;596:583–589. doi:10.1038/s41586-021-03819-2. — AlphaFold.

---

## Appendix — AlphaFold Server Terms Notice

This information is subject to AlphaFold Server Output Terms of Use found at <https://alphafoldserver.com/output-terms>.

- The structure models analysed in this preprint are outputs of AlphaFold Server (Google DeepMind / Isomorphic Labs) and are provided strictly as-is, for non-commercial research use, without warranty of any kind.
- Output/Derivatives were **not** used on behalf of a commercial organisation, **not** in connection with automated protein–ligand or protein–peptide binding/interaction prediction (no Glide, AutoDock or similar), **not** to train machine-learning models for biomolecular structure prediction, and not for clinical or diagnostic decisions.
- Modifications made to the Output: none to the coordinates; we computed distances, residue contacts, conservation from the provider-supplied MSA, a van der Waals clearance grid and straight-line ray casts.
- Full text of the terms: [`terms_of_use.md`](terms_of_use.md). Compliance notice: [`NOTICE.md`](NOTICE.md).
