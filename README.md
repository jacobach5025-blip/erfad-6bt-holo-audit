# ERFAD–6BT holo audit — AlphaFold 3 modelling of the ERFAD–ERp90–FAD–NADPH complex at Claude Conjecture #292

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25646247.svg)](https://doi.org/10.5281/zenodo.25646247)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0007--7658--6561-A6CE39.svg)](https://orcid.org/0009-0007-7658-6561)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](requirements.txt)

> **AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at
> <https://alphafoldserver.com/output-terms>.
> Full text: [`terms_of_use.md`](terms_of_use.md) · compliance notice: [`NOTICE.md`](NOTICE.md).

An open-science, reproducible computational audit of **Claude Conjecture #292** — *"Human ERFAD, a flavoprotein known
for its role in protein degradation, may also brominate tryptophan"* — built on four **AlphaFold Server** jobs of the
assembled **ERFAD (`FOXRED2`, Q8IWF2) + ERp90 (`TXNDC16`, Q9P2K2) + FAD + NADPH** holo complex.

**Author:** Gilboda (@gilboda1), Ph.D. · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561) · **Version 1.4 · 2026-12-30** · **업데이트: 2026-12-30 22:35 KST** · **Status:** computational preprint (not peer reviewed; no wet-lab data)

**DOI (v1.3):** [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247) · **Concept DOI (all versions):** [`10.5281/zenodo.25646246`](https://doi.org/10.5281/zenodo.25646246) · **Zenodo record:** <https://zenodo.org/records/25646247>

> **v1.2 correction (업데이트: 2026-12-26 11:50 KST).** v1.1 described the hyper-conserved ERFAD **Arg403** as the head of a surface-to-flavin "relay axis". A v1.2 3D re-analysis shows that Arg403 is a **fully buried core residue (SASA 0.0 Å²)** forming a **buried polar loop staple** (five short polar contacts — candidate H-bonds: Leu95 O 2.57, Asp98 O 2.86, Ser101 O 2.81, Tyr404 OH 2.83, His400 O 3.48 Å borderline; no hydrogens in AF3 coordinates, so donor–H–acceptor angles are unverified), **not a salt bridge** (Arg403 NH1–Asp98 backbone O 2.86 Å; OD1 4.27 Å, OD2 5.07 Å; Asp98 OD2–Ser101 OG 2.44 Å) and **not a relay** (the proposed chain is broken at three sites: Tyr404–Asn100 8.62 Å; Asn100–His400 side chain 7.13 Å; His400–FAD-C4a 8.22 Å; Phe402–Tyr404 not π-stacking, centroid 9.90 Å, 59.7°). All v1.0/v1.1 numbers unrelated to this interpretation (confidence, gate, interface, pocket scan, escape-ray fix, NADPH gate null result) are unchanged. See MANUSCRIPT.md §3.5 and §4.4, and `results/summary_tables.md` Tables 7–9 (Tables 6–8 of the Korean edition).

> **v1.3 update (업데이트: 2026-12-26 12:22 KST).** Four additions; **no v1.0–v1.2 number changes**. (1) **ERO1A vs TXNDC16 linkage-disequilibrium (LD) re-check** — live Ensembl REST query (GRCh38, 1000 Genomes Phase 3; `scripts/check_ero1a_ld.py` → `results/ero1a_ld.json`): ERO1A `rs145600547` (14:52,648,633–52,648,636) lies **133,687 bp (133.7 kb)** from TXNDC16 `rs117463339` p.Ala180Gly (14:52,514,946) and is in strong LD in Europeans (**EUR D′ 0.960, r² 0.721**; ALL 0.915 / 0.480) but nearly independent in East Asians (**EAS D′ 0.741, r² 0.098**). The ERO1A H₂O₂ hypothesis (Sekula et al., 2020) is therefore most parsimoniously an **LD shadow** of TXNDC16 Ala180Gly in European cohorts; conditional regression is still required, and EAS cohorts can separate the two loci (MANUSCRIPT.md §2.8, §3.7, Table 9). (2) **Arg403 analysis code and check data** shipped in the package: `scripts/arg403/{struct_utils,align_darh,msa_analysis}.py` (logic unchanged; header path notes only) and `results/arg403/{arg403_summary.json,msa_arg403_summary.json,arg403_contacts_all.csv}`. (3) **AF3 mutant inputs completed**: `inputs/04_af3_arg403_mutants.json` now states the J2 seed `"modelSeeds": [2058680146]` in all four jobs; the new `inputs/05_af3_erp90_a180g.json` is the full J1 five-chain assembly with ERp90 **Ala180→Gly** (mature index 152; 173–187 `HRAVMEAAFVYGTTY` → `HRAVMEAGFVYGTTY`) and `"modelSeeds": [1356536054]` (prepared, not yet run). (4) `MANUSCRIPT.md`, `README.md`, `CITATION.cff`, `results/summary_tables.md` and `MANUSCRIPT_KO.pdf` synchronised to v1.3.

> **v1.4 errata / reframing (업데이트: 2026-12-30 22:35 KST).** Correction build on v1.3; **no numerical result changed** (all 55 numeric fields of `results/ero1a_ld.json` identical before/after; conclusion statements in errata rows 2–3 were corrected — see table below). (1) **Nomenclature root-cause fix:** `scripts/check_ero1a_ld.py` picked the *first* VEP missense consequence without matching the GWAS effect allele, which turned `rs141268117-G` into p.Thr186Ser; fixed to select the effect allele (`effect_allele` in `VARIANTS`; regression test `scripts/test_check_ero1a_ld_vep.py`, 9/9) → **p.Thr186Pro**; `results/ero1a_ld.json` regenerated (Ensembl REST, 2026-12-30). (2) **Pocket scan reframed — balanced null result:** *"In this static AF3 holo model, no straight-line escape path at 1.2 Å clearance was observed (median reach 0.75 Å, max 2.50 Å); neither a sealed catalytic chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone."* Straight-line rays ≠ curved-tunnel detection (CAVER/MOLE deferred). (3) **NPB 6-mer patch conservation reported descriptively:** mean 42.640 %, SD 28.037 %, 95 % CI 22.584–62.696 %, one-sample t = −0.7061 vs 48.9 % (df 9, two-sided p = 0.4980); the 10 residues are spatially adjacent (non-independent sample); the "false-positive rejection" wording is removed. (4) **`modelSeeds` type note:** inputs/01–03 store `"modelSeeds"` as strings, 04–05 as integers (files left unchanged). (5) **Title revised** to "… a gated flavin-adjacent pocket with no straight-line escape path …". See MANUSCRIPT.md "Errata and version history v1.4".

**Errata v1.4 — 전 → 후 값 · 결론 변경 여부 (없음 / 있음).** Correction build on v1.3 (2026-12-26). No numerical value changed: an exact field-by-field comparison of `results/ero1a_ld.json` v1.3 → v1.4 shows 55 numeric leaves in each and **0 numeric values changed** (all coordinates, MAF, 133,687 bp distance and LD r²/D′ identical). Conclusion statements in rows 2–3 were corrected (flagged 있음).

| # | Item | 전 → 후 값 (v1.3 → v1.4) | 결론 변경 여부 (없음 / 있음) | Basis |
|---|---|---|---|---|
| 1 | `rs141268117-G` nomenclature (VEP effect-allele parser root cause) | p.Thr186Ser (T/S) → **p.Thr186Pro** (T/P; Aca→Cca). `results/ero1a_ld.json` before → after: **55 numeric leaves, 0 changed**; changed leaves are only `meta.title`/`generated_at`, rs141268117 `role`/`amino_acids`/`aa_change.hgvs_p`/`aa_change.alt`, and added `effect_allele`/`variant_allele` metadata for 4 variants | 없음 (published numerical result unchanged; nomenclature label only) | **Ensembl release 116 · MANE Select `ENST00000281741.9` (GRCh38.p14; NM_020784.3) · executed 2026-12-30** (live Ensembl VEP). G → T/P (Aca→Cca); the separate A allele (gnomAD exome 3 alleles, 2.1×10⁻⁶) is p.Thr186Ser (T/S). Fix in `scripts/check_ero1a_ld.py`; regression test `scripts/test_check_ero1a_ld_vep.py` 9/9 (also rs7155490-T → p.Glu486Lys, not p.Glu486Ter); Paper 3 §3.2 Table 1. |
| 2 | Pocket scan / escape rays | "sealed to straight-line paths", "catalytic chamber" → **balanced null result:** "In this static AF3 holo model, no straight-line escape path at 1.2 Å clearance was observed (median reach 0.75 Å, max 2.50 Å); neither a sealed catalytic chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone." Straight-line rays are not curved-tunnel detection (CAVER/MOLE deferred). Rank-6 cluster: clearance 1.83 Å, 24 grid points (0.25 Å step), +0.372 e Å⁻¹ (max +0.400 at rank 3) | **있음** (over-claimed sealed chamber withdrawn → balanced null result) | `results/verified_numbers.json → pocket_scan_holo6` (catalytic_chamber_rank 6; escape_rays 0/200, median 0.75, max 2.50). |
| 3 | NPB 6-mer patch conservation | "false-positive rejection" wording → **descriptive only:** **n = 10 residues**, mean 42.640 %, sample SD 28.037 %, 95 % CI 22.584–62.696 %, one-sample **t = −0.7061**, **df = 9**, two-sided **p = 0.4980** vs 48.9 %; residues spatially adjacent (non-independent sample) → cannot reject the patch as a false positive on conservation alone. Catalytic core 94.6 % vs overall 48.9 % unchanged. **Note: n = 10 and df = 9 belong to this 10-residue conservation t-test and are separate from the 0/200 straight-line escape-ray directions (200 Fibonacci directions, pocket scan) — df is not 200.** | **있음** (false-positive rejection withdrawn → descriptive) | Recomputed from the 10 residues in `results/verified_numbers.json` (`npb_patch_10`) with SciPy. |
| 4 | `modelSeeds` JSON type | mixed (undocumented) → documented note (§2.1): inputs/01–03 strings, 04–05 integers; files left byte-identical | 없음 | `inputs/*.json`. |
| 5 | Title | "… a gated, cation-lined halide chamber …" → "… a gated flavin-adjacent pocket with no straight-line escape path …" | 없음 (제목 문구 개정; 실질 결론 변화는 2행에 기재) | Reframing of item 2. |

---

## Key findings (5)

1. **A closed holo active site.** In the holo six-mer (ERFAD + FAD + NADPH, peptide removed) ERFAD–FAD and ERFAD–NADPH
   pair ipTM are **0.98 / 0.97** (PAE_min 0.93 / 1.12 Å); FAD(N5)–NADPH(C4N) is **4.91 Å** (4.82–4.95 Å across models) and the
   catalytic glutamate **Glu227 contacts NADPH(C4N) at 2.71 Å**. The **Ile79(CD1)–Phe398(CE1) gate closes from 5.59 Å (apo
   AlphaFold DB model) to 4.06 Å** in the full five-chain complex (4.71 Å holo six-mer; 4.30–4.48 Å without NADPH). The
   NADPH-bound (J2, 3.93–4.71 Å) and NADPH-free (J3, 4.30–4.48 Å) model ranges overlap and model 0 is even slightly tighter
   without NADPH (4.31 vs 4.71 Å): **the static models show no gate-opening difference attributable to NADPH**.
2. **ERp90 builds no part of the active site.** The ERFAD–ERp90 interface is large (**86 ↔ 95 residues within 4.5 Å**; pair ipTM 0.79,
   replicated at 0.77), but the closest ERp90 atom to FAD-C4a is **Asp454(OD2) at 25.38 Å**. The three 6-BT GWAS substitutions sit
   18.75 Å (Ala180 → Phe547), 27.90 Å (Thr186) and 34.30 Å (Asp564 → Met622) from the nearest ERFAD surface. Strongest conserved
   anchor: **ERp90 Asp373 (91.4 %) – ERFAD Arg582/Arg583 (61.8 / 46.8 %)** at 2.52 / 3.43 Å.
3. **Deep MSA: the catalytic core is hyper-conserved, the NPB 6-mer patch is not.** The eight catalytic residues average **94.6 %** identity (n = 2,000 records)
   versus **42.6 %** for the surface patch on which AF3 repeatedly places the NPB 6-mer (global mean 48.9 %). **Descriptive only:** the ten patch
   residues are spatially adjacent (a non-independent sample); mean 42.640 %, SD 28.037 %, 95 % CI 22.584–62.696 %, one-sample t = −0.7061 against the
   global mean 48.9 % (df 9, two-sided p = 0.4980) — conservation alone cannot reject the patch as a false positive. **Arg403 is hyper-conserved** (99.9 %, 19 conserved Cα neighbours; 99.64 % non-gap, 2,188/2,196, gap 63.35 % in the
   full 5,991-homologue MSA) — but in 3D it is a **buried polar loop staple, not a relay** (v1.2): SASA 0.0 Å², 41 heavy atoms within
   6 Å, 12.74 Å from FAD-C4a, 14.10 Å from NADPH, 12.49 Å from ERp90; five short polar contacts (candidate H-bonds — no hydrogens in AF3 coordinates, so
   donor–H–acceptor angles are unverified; His400 O 3.48 Å is borderline) — Leu95 O 2.57, Asp98 O 2.86, Ser101 O 2.81,
   Tyr404 OH 2.83, His400 O 3.48 Å — clamp the 95–102 loop to the 398–404 loop (Phe398/Ile399/His400 pocket wall) and 444–448; no
   Arg403–Asp98 salt bridge (backbone carbonyl O 2.86 Å; OD1 4.27 Å, OD2 5.07 Å); the v1.1 relay chain is broken at three sites
   (Tyr404–Asn100 8.62 Å; Asn100–His400 side chain 7.13 Å / min 4.90 Å; His400–FAD-C4a 8.22 Å / FAD O2 4.95 Å). The staple is
   conserved in DarH (Arg347, Cα 0.88 Å, buried, same contact distances) and, by sequence anchors only, in OroF (R386/D93); four
   canonical FMO structures (2GV8/2XLR/4A9W/4USR) lack the loop motif (a sample of four only — not generalisable to the whole family). Human variants are rare only: gnomAD v4 R403Q 24/1,613,828 (rs371086793),
   R403* 26 alleles, R403G 1 allele; ClinVar R403/D98 0 records; FOXRED2 LoF-tolerant (pLI 1.1×10⁻⁶, LOEUF 0.819). Verdict:
   loop stabilization **high**; direct **proton** relay **very low** (three breaks); direct **electron** relay **insufficient
   evidence** (tunnelling is not formally excluded by distance alone, but there are no experimental or quantum-chemical data);
   substrate/halide selectivity **low/indirect**.
   In ERp90, the strongest hotspot cluster
   (His173 97.4 %, Arg174 97.2 %, Met177 89.5 %, Glu178 96.9 %, **Ala180 94.1 % = rs117463339**, Phe189 98.8 %, Leu134 96.0 %)
   surrounds the Ala180 GWAS site; no thioredoxin CXXC motif is present.
4. **Pocket scan — negative/null result, stated in balanced terms.** A grid cavity scan of the holo six-mer finds the cavity closest to FAD-C4a at **5.31 Å**
   (rank 6 by clearance; clearance 1.83 Å; 24 grid points at 0.25 Å step; carbon wall 76.5 %, formal-charge Coulomb proxy **+0.372 e Å⁻¹**
   versus the maximum +0.400 at rank 3; wall = Ile79, Ser80, Trp99, Val256, Arg260, Phe398, His400, FAD). **In this static AF3 holo model, no
   straight-line escape path at 1.2 Å clearance was observed (median reach 0.75 Å, max 2.50 Å)** from that cavity centre (0/200 Fibonacci
   directions), and likewise 0/200 from FAD-C4a with the FAD ligand itself excluded (v1.1 fix; origin clearance 2.03 Å, median free reach 2.25 Å,
   max 11.25 Å). **Neither a sealed catalytic chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone**
   (a tryptophan side chain occupies ~120–140 Å³; its indole ring is ≈ 3.4 Å thick and ≈ 9 Å long). Straight-line rays are not curved-tunnel
   detection — CAVER/MOLE analyses are deferred to future work — and dynamic opening of the Ile79–Phe398 gate is not tested here; in these
   static models no NADPH-dependent gate-opening difference is observed (J2 3.93–4.71 Å vs J3 4.30–4.48 Å).
5. **The ERO1A 6-BT locus is most likely an LD shadow of TXNDC16 Ala180Gly in Europeans (v1.3).** ERO1A `rs145600547`
   (intron_variant, MAF 0.0249, 14:52,648,633–52,648,636) is 133,687 bp (133.7 kb) from TXNDC16 `rs117463339` p.Ala180Gly
   (14:52,514,946); 1000 Genomes Phase 3 LD is strong in Europeans (D′ 0.960, r² 0.721; ALL 0.915 / 0.480) but nearly zero in
   East Asians (D′ 0.741, r² 0.098; AFR 0.874 / 0.678, AMR 1.000 / 0.495, SAS 0.885 / 0.448). No LD estimate exists for
   rs141268117 (p.Thr186Pro, 133,704 bp) or rs61744423 (p.Asp564Gly, 191,531 bp) — null. Conditional regression on both
   variants (GCKD/ARIC) is still needed to exclude an independent ERO1A effect; EAS cohorts can separate the signals.

### Changes in v1.4 (업데이트: 2026-12-30 22:35 KST)

- **Nomenclature root-cause fix (v1.4):** `scripts/check_ero1a_ld.py` now matches the VEP transcript consequence to the stated GWAS effect allele
  (`VARIANTS[...]["effect_allele"]`; `parse_vep(..., prefer_allele=...)`). The v1.3 parser took the first missense consequence, which gave
  `rs141268117-G` = p.Thr186Ser (the ultra-rare A allele); corrected to **p.Thr186Pro**. `results/ero1a_ld.json` regenerated (Ensembl REST,
  2026-12-30). New regression test `scripts/test_check_ero1a_ld_vep.py` (9/9): rs141268117-G → p.Thr186Pro, rs7155490-T → p.Glu486Lys
  (not p.Thr186Ser / p.Glu486Ter).
- **Pocket-scan framing (v1.4):** balanced null result — in this static AF3 holo model, no straight-line escape path at 1.2 Å clearance was
  observed (median reach 0.75 Å, max 2.50 Å; 0/200 from the rank-6 cavity closest to FAD-C4a, clearance 1.83 Å, 24 grid points at 0.25 Å step);
  neither a sealed chamber nor absence of a substrate-sized cavity can be concluded from straight-line rays alone; CAVER/MOLE curved-tunnel
  detection is deferred to future work.
- **NPB 6-mer patch conservation (v1.4):** descriptive only — mean 42.640 %, SD 28.037 %, 95 % CI 22.584–62.696 %, one-sample t = −0.7061
  vs the 48.9 % global mean (df 9, two-sided p = 0.4980); residues spatially adjacent (non-independent sample); "false-positive rejection"
  wording removed. The catalytic core (8 residues, 94.6 %) vs overall 48.9 % remains clearly separated.
- **Metadata note (v1.4):** `inputs/01–03` store `"modelSeeds"` as strings (`["1356536054"]`), `inputs/04–05` as integers (`[1356536054]`);
  functionally equivalent, files left byte-identical to preserve hashes.
- **Title (v1.4):** "a gated, cation-lined halide chamber" → "a gated flavin-adjacent pocket with no straight-line escape path".

### Changes in v1.3 (업데이트: 2026-12-26 12:22 KST)

- **New LD script and results:** `scripts/check_ero1a_ld.py` (standard library only; re-calls Ensembl REST `/variation`, `/vep`
  and `/ld/human/pairwise/...?population_name=1000GENOMES:phase_3:{POP}`) → `results/ero1a_ld.json` (coordinates, consequences,
  amino-acid changes, distances, r² / D′ for EUR, ALL, EAS primary + AFR, AMR, SAS context).
- **New manuscript sections:** §2.8 (LD methods), §3.7 + Table 9 (LD results), discussion paragraph, limitation 8, refs 27–29
  (Sekula 2020; 1000 Genomes Phase 3; Ensembl REST).
- **Arg403 code/data copied into the package (v1.3):** `scripts/arg403/struct_utils.py`, `align_darh.py`, `msa_analysis.py`;
  `results/arg403/arg403_summary.json`, `msa_arg403_summary.json`, `arg403_contacts_all.csv`. Logic unchanged — only header
  path notes were added (the scripts expect the AF3 working folders `af3/msas/..._chains_a.a3m`, `sim/Q8IWF2.pdb`,
  `sim/A0A166ZN72.pdb`, and a copy/symlink of `scripts/arg403/` as `./arg403`).
- **AF3 inputs:** `inputs/04_af3_arg403_mutants.json` — `"modelSeeds": [2058680146]` (the J2 seed) added to all four jobs;
  **new** `inputs/05_af3_erp90_a180g.json` — single job, J1 five-chain composition, ERp90 Ala180→Gly at mature index 152
  (0-based; UniProt 180 − 27 − 1), `"modelSeeds": [1356536054]`. Substitution verified: residues 173–187
  `HRAVMEAAFVYGTTY` → `HRAVMEAGFVYGTTY`; 165–195 `VRAIGIPEHRAVMEAAFVYGTTYQFVLTTEI` → `VRAIGIPEHRAVMEAGFVYGTTYQFVLTTEI`
  (797/798 residues identical to input 01).

### Changes in v1.2 (업데이트: 2026-12-26 11:50 KST)

- **Arg403 interpretation corrected** from a "relay axis" to a **buried polar loop staple** (see the correction notice above; MANUSCRIPT.md
  §3.4–§3.5, §4.2, §4.4, §4.5; Tables 6–8 in the manuscript and in the Korean edition, Tables 7–9 in `results/summary_tables.md`).
- **New Methods §2.6** documents the Arg403 3D anatomy (contacts, Shrake–Rupley SASA, H-bond graph, holo/apo and model checks),
  the DarH superposition (sequence-anchored Kabsch, 341 Cα, RMSD 1.45 Å), the full 5,992-record MSA statistics and the gnomAD v4 /
  ClinVar / Europe PMC queries (2026-12-26 KST); COSMIC and patents `[unverified]`.
- **New hypothesis verdict table** (structure/loop-staple high; direct proton relay very low, three breaks; direct electron relay
  insufficient evidence; selectivity low/indirect) and a static-geometry R403A/K/Q/E substitution proxy.
- **Denominator and wording notes:** `99.9 %` is the v1.1 script figure (first n = 2,000 MSA records, gap-normalised non-gap);
  `99.64 %` is the v1.2 full-MSA figure (2,188/2,196 non-gap, gap 63.35 %). The `RELAY = [403, 98, 101, 102, 402, 404, 100, 400]`
  list in `scripts/analyze_af3_suite.py` was a pre-specified conservation list, **not** a 3D-continuity test.
- **New AF3 mutant job file** `inputs/04_af3_arg403_mutants.json` (four job objects: R403A, R403K, R403Q, R403E; holo six-mer
  composition) — prepared, not yet run. Wet-lab order: fold/expression/FAD binding first, then R403Q/R403K activity and HDX-MS.
- **Unchanged:** `figures/*`, `scripts/analyze_af3_suite.py`, `results/verified_numbers.json` (the JSON key `relay_axis` keeps its v1.1
  name; its MSA identity values stay valid). Figure 2 (`Relay403` … row labels) and Figure 3 (`ARG403 relay axis` panel title) keep
  the v1.1 wording in the artwork; the Korean edition captions footnote this explicitly.

### Changes in v1.1 (업데이트: 2026-12-26 11:00 KST)

- **Author degree** corrected to Ph.D. (the v1.0 degree label was an error).
- **Escape-ray self-collision bug fixed** in `scripts/analyze_af3_suite.py`: `ray_escape(origin, exclude_mask)` now removes the FAD ligand
  atoms from the collision set for the FAD-C4a origin (the origin is itself a FAD atom, so v1.0 collided with it at s = 0, clearance
  −1.70 Å, and reported 0 Å free reach in every direction). Corrected FAD-C4a result: **0/200 escaping, median free reach 2.25 Å,
  max 11.25 Å** (origin clearance 2.03 Å). The chamber-centre result (0/200; median 0.75 Å, max 2.50 Å; origin clearance 1.83 Å) is
  unchanged and valid. The v1.0 value is kept in `results/verified_numbers.json` only as `from_FAD_C4a_self_collision_INVALID_v1.0`.
- **NADPH gate hypothesis downgraded** to a static-model null result: J2 (NADPH) 3.93–4.71 Å vs J3 (no NADPH) 4.30–4.48 Å
  (model 0: 4.71 vs 4.31 Å). Gate opening and dynamic substrate entry are hypotheses to be tested by MD/experiment.
- **Limitation made explicit**: a blocked straight ray only shows the absence of a straight-line path in the static holo structure;
  curved tunnels and dynamic gate opening are not excluded.

All numbers are recomputed from the raw AlphaFold Server output by one script — [`scripts/analyze_af3_suite.py`](scripts/analyze_af3_suite.py)
— and stored in [`results/verified_numbers.json`](results/verified_numbers.json) (human-readable copy:
[`results/verified_numbers.md`](results/verified_numbers.md), curated tables: [`results/summary_tables.md`](results/summary_tables.md)).

---

## Repository contents

| Path | Content |
| --- | --- |
| [`MANUSCRIPT.md`](MANUSCRIPT.md) | English preprint (Abstract, Introduction, Methods, Results, Discussion, Limitations, Data & Code Availability, References, AF3 Terms Notice) |
| [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf) | Korean research-paper edition v1.3 (20 pages, A4, 4 figures, 12 tables, `업데이트: 2026-12-26 12:22 KST` on cover/header/footer/version history) |
| [`inputs/01_erfad_erp90_fad_ndp_npb29.json`](inputs/01_erfad_erp90_fad_ndp_npb29.json) | AlphaFold Server job JSON — ERFAD + ERp90 + NPB(25–53) + FAD + NADPH (run 1; seed 1356536054) |
| [`inputs/02_erfad_fad_ndp_npb6mer.json`](inputs/02_erfad_fad_ndp_npb6mer.json) | AlphaFold Server job JSON — ERFAD + NPB 6-mer (`WYKPAA`) + FAD + NADPH (seed 2058680146) |
| [`inputs/03_erfad_fad_npb6mer_nondp.json`](inputs/03_erfad_fad_npb6mer_nondp.json) | AlphaFold Server job JSON — ERFAD + NPB 6-mer + FAD, **no NADPH** (seed 60651066) |
| [`inputs/04_af3_arg403_mutants.json`](inputs/04_af3_arg403_mutants.json) | AlphaFold Server job JSON **array** (4 jobs, v1.2; v1.3 adds `"modelSeeds": [2058680146]` = J2 seed to every job): ERFAD R403A / R403K / R403Q / R403E + NPB 6-mer + FAD + NADPH — prepared, not yet run |
| [`inputs/05_af3_erp90_a180g.json`](inputs/05_af3_erp90_a180g.json) | AlphaFold Server job JSON (v1.3, single job): J1 five-chain assembly with ERp90 **Ala180→Gly** (mature index 152) + `"modelSeeds": [1356536054]` — prepared, not yet run |
| [`scripts/analyze_af3_suite.py`](scripts/analyze_af3_suite.py) | Single reproducibility script — recalculates every v1.1 number in the manuscript |
| [`scripts/make_figures.py`](scripts/make_figures.py) | Regenerates Figures 1–4 from the verified JSON (+ MSA / holo CIF for two panels) |
| [`scripts/check_ero1a_ld.py`](scripts/check_ero1a_ld.py) | v1.3 — re-queries Ensembl REST (GRCh38, 1000 Genomes Phase 3) for the ERO1A rs145600547 / TXNDC16 LD check → `results/ero1a_ld.json` (stdlib only); **v1.4** — VEP consequence matched to the GWAS effect allele |
| [`scripts/test_check_ero1a_ld_vep.py`](scripts/test_check_ero1a_ld_vep.py) | v1.4 — regression test: rs141268117-G → p.Thr186Pro, rs7155490-T → p.Glu486Lys (not Thr186Ser / Glu486Ter); 9/9 passed |
| [`scripts/arg403/`](scripts/arg403) | v1.3 — Arg403 3D anatomy code: `struct_utils.py`, `align_darh.py`, `msa_analysis.py` (logic unchanged from the v1.2 analysis; header path notes only) |
| [`results/ero1a_ld.json`](results/ero1a_ld.json) | v1.3 — GRCh38 coordinates, consequences, distances and pairwise LD (EUR / ALL / EAS primary; AFR / AMR / SAS context) |
| [`results/arg403/`](results/arg403) | v1.3 — Arg403 check data: `arg403_summary.json`, `msa_arg403_summary.json`, `arg403_contacts_all.csv` (270 contact rows + header) |
| [`results/verified_numbers.json`](results/verified_numbers.json) | Machine-readable results of the script (confidences, geometry, interface, conservation, cavities, rays) |
| [`results/verified_numbers.md`](results/verified_numbers.md) | Markdown summary emitted by the same script run |
| [`results/summary_tables.md`](results/summary_tables.md) | Curated result tables (Tables 1–10 incl. v1.3 LD) |
| [`figures/`](figures) | `fig1_af3_runs_comparison.png`, `fig2_conservation.png`, `fig3_interface_relay.png`, `fig4_pocket_escape.png` (Figure 2 and 3 labels retain the v1.1 word "relay"; values unchanged, interpretation corrected in v1.2) |
| [`terms_of_use.md`](terms_of_use.md) | AlphaFold Server Output Terms of Use (verbatim) |
| [`NOTICE.md`](NOTICE.md) | Compliance notice (AF3 terms clause 4) and attribution |
| [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE), [`LICENSE-DATA`](LICENSE-DATA) | Citation metadata and licences |

**Not included on purpose** (see [`.gitignore`](.gitignore)): AlphaFold Server output ZIPs, mmCIF coordinates, A3M MSAs,
templates and full-data JSONs — they are regenerated from `inputs/` via <https://alphafoldserver.com> and are not
redistributed here.

---

## Reproducing the numbers

```bash
pip install -r requirements.txt          # numpy only

# --run5   : folder with fold_erfad_erp90_fad_ndp_npb29_model_{0..4}.cif + summary_confidences (seed 1356536054)
# --run5b  : replicate run folder (seed 1672360623)
# --holo6  : folder with fold_erfad_fad_ndp_npb6mer_model_*.cif
# --nondp  : folder with fold_erfad_fad_npb6mer_nondp_model_*.cif
python3 scripts/analyze_af3_suite.py \
  --run5  path/to/af3 \
  --run5b path/to/af3_run2 \
  --holo6 path/to/af3_6mer \
  --nondp path/to/af3_nondp \
  --msa-erfad path/to/..._unpaired_msa_chains_a.a3m \
  --msa-erp90 path/to/..._unpaired_msa_chains_b.a3m \
  --apo-pdb   path/to/AF-Q8IWF2-F1-model_v6.pdb \
  --out results/verified_numbers.json --md results/verified_numbers.md

python3 scripts/make_figures.py --msa-erfad path/to/..._a.a3m --holo6 path/to/af3_6mer

# v1.3 — ERO1A rs145600547 vs TXNDC16 LD, from a live Ensembl REST query (runs as-is; stdlib only)
python3 scripts/check_ero1a_ld.py --out results/ero1a_ld.json

# v1.4 — VEP effect-allele regression test (no network needed)
python3 scripts/test_check_ero1a_ld_vep.py

# v1.3 — Arg403 3D anatomy (run from a working dir holding the AF3 folders named in each script header;
#        copy or symlink scripts/arg403/ as ./arg403)
python3 scripts/arg403/msa_analysis.py     # needs af3/msas/fold_erfad_erp90_fad_ndp_npb29_unpaired_msa_chains_a.a3m
python3 scripts/arg403/align_darh.py      # needs sim/Q8IWF2.pdb and sim/A0A166ZN72.pdb
```

How to obtain the AF3 outputs: submit the job JSON files in `inputs/` (01–03 = the four reported jobs; 04 and 05 = prepared
mutant jobs, not yet run) to the AlphaFold Server web UI (each returns
five models, `*_summary_confidences_*.json` and `*_model_*.cif`, plus `msas/*.a3m` in the ZIP). The apo gate reference
(5.59 Å) is measured on the AlphaFold DB v6 model of `Q8IWF2` (`AF-Q8IWF2-F1-model_v6.pdb`).

**Numbering convention.** All residue numbers in this repository are UniProt full-length numbers (ERFAD `Q8IWF2` 684 aa,
ERp90 `Q9P2K2` 825 aa). AF3 was given the mature sequences (ERFAD 27–684, ERp90 28–825), so mmCIF author residue numbers
are offset by −26 (ERFAD) and −27 (ERp90); the script derives both offsets from chain length.

**Software statement.** Python 3.9+, NumPy only. **No docking or molecular-mechanics program was used** (no AutoDock,
Glide, etc.) and no MD was run — consistent with the AlphaFold Server Output Terms of Use (use restriction 2).

---

## Prior work and how this differs

| | **Rodrigues (2026-12-23)** — *Structural, evolutionary and secretome audit* | **This repository (2026-12-26)** |
| --- | --- | --- |
| Identifier | Zenodo [`10.5281/zenodo.25575661`](https://doi.org/10.5281/zenodo.25575661) · [github.com/birnayt/erfad-structural-audit](https://github.com/birnayt/erfad-structural-audit) | Zenodo [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247) (v1.3) · [github.com/jacobach5025-blip/erfad-6bt-holo-audit](https://github.com/jacobach5025-blip/erfad-6bt-holo-audit) |
| Structures | AlphaFold DB v6 **monomers** (ERFAD, ERp90, DarH) + PDB crystals; Foldseek AFDB50/PDB100 | **AlphaFold Server co-folding** of the **holo complex** ERFAD + ERp90 + FAD + NADPH (+ NPB peptide), two runs + no-NADPH control |
| Active site | Foldseek conservation of 14 chamber residues; 155 Å³ chamber; rigid L-Trp fit; `Ile336Met`, `Val177Ile`, disulfides | **NADPH-bound holo geometry** (FAD(N5)–NADPH 4.91 Å, Glu227–C4N 2.71 Å), **narrowed gate** (Ile79–Phe398 5.59 → 4.06 Å), **no straight-line exit** (0/200 escape rays from the chamber centre and from FAD-C4a with FAD excluded), carbon-wall / Coulomb ranking of 8 cavities |
| ERp90 | Not complexed; Domain-1 discussion of Ala180/Thr186 | **ERFAD–ERp90 interface in one coordinate frame** (86 ↔ 95 residues), **ERp90 is 25.38 Å from FAD-C4a**, **six interfacial salt bridges** (anchor Asp373–Arg582/Arg583), **Ala180 hotspot cluster**, CXXC absence verified |
| Conservation | Foldseek structural homolog clade statistics (Fisher tests) | **Deep-MSA per-position identity** (AF3 MSA, n = 2,000 and full 5,992): catalytic-8 94.6 % vs **NPB-patch 42.6 % (low-conservation; descriptive, t = −0.7061, p = 0.4980 vs 48.9 %)**; **Arg403 — buried polar loop staple (v1.2; 99.64 % non-gap R)**, not a relay |
| Reproducibility | `verify_numbers.py`, figures | One NumPy script recomputing all manuscript numbers from raw AF3 output; results: `results/verified_numbers.json` |

Where the two studies overlap they agree: no ERp90 atom near the flavin in complex, the canonical chamber residues lining
the FAD pocket, and the burial of `Ile336`/`Val177`.

---

## Citation

```bibtex
@misc{gilboda2026erfad6btholo,
  author       = {Gilboda (@gilboda1)},
  title        = {AlphaFold 3 modelling of a closed, NADPH-bound ERFAD--ERp90 holo complex:
                  a gated flavin-adjacent pocket with no straight-line escape path and a buried Arg403 polar loop staple at Conjecture #292},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.3},
  doi          = {10.5281/zenodo.25646247}
}
```

Version DOI (v1.3): [`10.5281/zenodo.25646247`](https://doi.org/10.5281/zenodo.25646247) · Concept DOI (all versions): [`10.5281/zenodo.25646246`](https://doi.org/10.5281/zenodo.25646246) · Zenodo record: <https://zenodo.org/records/25646247>

**Author ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)

See [`CITATION.cff`](CITATION.cff) for the machine-readable record.

## Licence

- **Code** (`scripts/`): MIT — see [`LICENSE`](LICENSE).
- **Manuscript, tables, derived results and figures**: CC BY 4.0 — see [`LICENSE-DATA`](LICENSE-DATA).
- **AlphaFold Server output / derivatives**: governed by the [AlphaFold Server Output Terms of Use](https://alphafoldserver.com/output-terms)
  (see [`terms_of_use.md`](terms_of_use.md), [`NOTICE.md`](NOTICE.md)). Not for commercial use, automated ligand-binding
  prediction, model training, or clinical decisions.

---

## 국문 요약

> 본 저장소는 Anthropic **Claude Conjecture #292**("인간 ERFAD는 단백질 분해 관여 플라보단백질이지만 트립토판을 브롬화할 수도 있다")를
> 위해 **AlphaFold Server**로 ERFAD(`FOXRED2`)·ERp90(`TXNDC16`)·FAD·NADPH **holo 복합체**를 4회 모델링하고, 그 원시 출력에서
> 모든 수치를 단일 스크립트로 재계산한 **오픈사이언스 패키지**입니다(2026-12-26, v1.3, Gilboda @gilboda1, 약학박사 · ORCID 0009-0007-7658-6561 · **업데이트: 2026-12-26 19:10 KST**).
> **v1.2 정정:** v1.1의 "ARG403 릴레이 축" 해석을 **매몰형 극성 루프 스테이플**로 바로잡았습니다(Arg403 SASA 0.0 Å², FAD-C4a 12.74 Å, 후보 H-bond 5개, 염교 불성립, 릴레이 경로 3곳 단절).
> **v1.3 추가:** ERO1A `rs145600547`(14:52,648,633–52,648,636)은 TXNDC16 `rs117463339` p.Ala180Gly(14:52,514,946)와 **133,687 bp(133.7 kb)** 떨어져 있고, 1000G Phase 3 LD는 유럽인 **D′ 0.960 · r² 0.721**(ALL 0.915 · 0.480)로 강하지만 동아시아인 **D′ 0.741 · r² 0.098**로 거의 독립입니다 — Sekula 2020의 ERO1A H₂O₂ 가설은 유럽 코호트에서 **TXNDC16 Ala180Gly의 LD 그림자**일 가능성이 가장 크며(조건부 회귀 필요), EAS 코호트에서 두 신호를 분리 검증할 수 있습니다. Arg403 분석 코드·검산 데이터 동봉, `inputs/04`에 `modelSeeds: [2058680146]` 명시, `inputs/05_af3_erp90_a180g.json`(ERp90 Ala180→Gly, seed 1356536054) 신규 추가.

**핵심 결과 4줄**

1. **닫힌 holo 활성부위** — holo 6-mer에서 ERFAD–FAD/NADPH pair ipTM **0.98/0.97**, FAD(N5)–NADPH(C4N) **4.91 Å**,
   Glu227–NADPH(C4N) **2.71 Å**; 게이트 **Ile79–Phe398이 apo 5.59 Å → 풀복합체 4.06 Å**로 좁아짐. 정적 AF3 모델에서는
   NADPH 유무에 따른 게이트 개방 차이가 관측되지 않음(J2 3.93–4.71 Å vs J3 4.30–4.48 Å, model 0은 오히려 J3가 4.31 Å로 더 좁음).
2. **ERp90은 활성부위를 구성하지 않음** — 인터페이스 **ERFAD 86 ↔ ERp90 95잔기**(≤4.5 Å), ERp90의 FAD-C4a 최근접 원자는
   **Asp454 OD2 25.38 Å**; GWAS 변이 3종 거리 **Ala180 18.75 Å · Thr186 27.90 Å · Asp564 34.30 Å**; 핵심 염교 **ERp90 Asp373(91.4 %)
   ↔ ERFAD Arg582/Arg583** 2.52/3.43 Å.
3. **Deep MSA 보존도** — 촉매 8잔기 평균 **94.6 %** vs NPB 6-mer가 얹힌 표면 패치 **42.6 %**(전체 평균 48.9 %). 패치 10잔기는 **서술적 관찰**: 평균 42.640 %, SD 28.037 %, 95% CI 22.584–62.696 %, 일표본 t=−0.7061(전체 평균 48.9 % 대비, df 9, 양측 p=0.4980). 10잔기가 공간적으로 인접해 독립 표본이 아니며 보존도만으로 패치를 거짓 양성으로 기각할 수 없다(v1.4: "거짓 양성 기각" 문구 제거);
   **Arg403**(2,000개 부분집합 99.9 %; 전체 5,991개 상동체 non-gap **99.64 %**, 2,188/2,196, gap 63.35 %)은 고보존이지만 3D에서는 **매몰형 극성 루프 스테이플**(v1.2):
   SASA 0.0 Å², 6 Å 내 중원자 41개, FAD-C4a 12.74 Å · NADPH 14.10 Å · ERp90 12.49 Å; 5개의 짧은 극성 접촉(후보 H-bond — AF3에 수소 원자가 없어 각도 미검증; His400 O 3.48 Å 경계선)(Leu95 O 2.57 · Asp98 O 2.86 · Ser101 O 2.81 ·
   Tyr404 OH 2.83 · His400 O 3.48 Å)로 95–102 루프를 398–404 루프(할라이드 포켓 벽 Phe398·Ile399·His400 포함)와 444–448에 고정.
   `Arg403–Asp98 염교` 불성립(백본 카보닐 O 2.86 Å; 곁사슬 OD1 4.27 Å · OD2 5.07 Å; Asp98 OD2–Ser101 OG 2.44 Å); 제시된 릴레이 경로는
   **3곳 단절**(Tyr404–Asn100 8.62 Å · Asn100–His400 곁사슬 7.13 Å/최소 4.90 Å · His400–FAD-C4a 8.22 Å/FAD O2 4.95 Å; Phe402–Tyr404 π-stacking 아님, centroid 9.90 Å).
   DarH Arg347(Cα 0.88 Å, 매몰, 동일 접촉 거리)·OroF R386/D93(서열 앵커만)에 보존, canonical FMO 표본 4종(2GV8·2XLR·4A9W·4USR)에는 해당 루프 모티프 없음(전체 계열 일반화 불가).
   인간 변이는 gnomAD v4 **R403Q 24/1,613,828**(rs371086793) · R403* 26 · R403G 1, ClinVar R403/D98 0건, FOXRED2 LoF-tolerant(pLI 1.1×10⁻⁶, LOEUF 0.819).
   가설 판정: ① 구조 안정화 **높음** ②a 직접 양성자 릴레이 **매우 낮음**(3곳 단절) ②b 직접 전자 릴레이 **근거 부족**(터널링은 거리만으로 완전 기각 불가·실험/양자계산 근거 없음) ③ 기질/할라이드 선택성 **낮음/간접**.
   ERp90 최상위 보존 핫스팟 클러스터
   His173·Arg174·Met177·Glu178·**Ala180(94.1 %, rs117463339)**·Phe189·Leu134, CXXC 모티프 부재.
4. **Holo 포켓 — 음성(널) 결과, 균형 잡힌 서술** — FAD-C4a에 가장 가까운 공동은 **5.31 Å**(clearance 순위 6위, 여유 반경 1.83 Å, 0.25 Å 격자 24점, 탄소벽 76.5 %, 정전기 프록시 **+0.372 e/Å**, 최대 +0.400은 3위,
   벽 잔기 Ile79·Ser80·Trp99·Val256·Arg260·Phe398·His400·FAD). **정적 AF3 holo 모델에서 1.2 Å 여유의 직선 탈출 경로가 관측되지 않았다(중앙 도달 0.75 Å, 최대 2.50 Å)** — 0/200 방향,
   FAD-C4a에서도 FAD 원자를 제외하면 0/200(중앙 2.25 Å, 최대 11.25 Å; v1.1 수정). **직선 광선만으로는 밀폐된 촉매 챔버도, 기질 크기 공동의 부재도 결론지을 수 없다**(트립토판 곁사슬 ≈120–140 Å³, 인돌 고리 ≈3.4 × 9 Å)
   — 직선 광선은 곡선 터널 검출이 아니며(CAVER/MOLE 분석은 향후 과제), Ile79–Phe398 게이트의 동적 개방은 검증하지 않는다(v1.4).
5. **ERO1A 신호는 유럽인에서 TXNDC16 Ala180Gly의 LD 그림자** — ERO1A `rs145600547`(intron_variant, MAF 0.0249,
   14:52,648,633–52,648,636)과 TXNDC16 `rs117463339` p.Ala180Gly(14:52,514,946)의 거리는 **133,687 bp(133.7 kb)**;
   1000G Phase 3 LD **EUR D′ 0.960 · r² 0.721**, ALL 0.915 · 0.480, **EAS D′ 0.741 · r² 0.098**(AFR 0.874 · 0.678,
   AMR 1.000 · 0.495, SAS 0.885 · 0.448). rs141268117(p.Thr186Pro, 133,704 bp)·rs61744423(p.Asp564Gly, 191,531 bp)는
   LD 추정값 없음(null). 조건부 회귀 전에는 ERO1A 독립 효과를 0으로 둘 수 없고, EAS 코호트가 분리 검증 인구다(v1.3).

**재현 방법**: `python3 scripts/analyze_af3_suite.py --run5 … --run5b … --holo6 … --nondp … --msa-erfad … --msa-erp90 … --apo-pdb …`
(**AutoDock·Glide 등 자동 도킹 툴은 사용하지 않았음**). 원본 AF3 대용량 출력(ZIP·mmCIF·A3M)은 재배포하지 않으며
`inputs/`의 JSON 3종으로 AlphaFold Server에서 재생성합니다.

**AF3 약관 고지**: "This information is subject to AlphaFold Server Output Terms of Use found at
alphafoldserver.com/output-terms" — 비상업 연구·오픈소스 공개 목적에 한정, 자동 리간드 결합 예측·모델 학습·임상 판단에 사용 금지.
전문은 [`terms_of_use.md`](terms_of_use.md) 및 [`NOTICE.md`](NOTICE.md) 참조.
