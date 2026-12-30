# NOTICE — AlphaFold Server Output Terms of Use compliance and attribution

**Version 1.4 · 업데이트: 2026-12-30 21:05 KST**

> **v1.4 note (2026-12-30 21:05 KST).** Errata/reframing build: `scripts/check_ero1a_ld.py` now matches the VEP consequence to the GWAS effect allele (rs141268117-G = p.Thr186Pro; regression test `scripts/test_check_ero1a_ld_vep.py`); pocket-scan and NPB-conservation wording balanced; `modelSeeds` JSON-type note; title revised. No number changed.

## 1. AlphaFold Server Output Terms of Use (clause 4 notice)

**This information is subject to AlphaFold Server Output Terms of Use found at
[alphafoldserver.com/output-terms](https://alphafoldserver.com/output-terms).**

This repository contains **derived information** (distances, residue contacts, conservation values, cavity and ray
statistics, figures) computed from structure predictions produced by **AlphaFold Server** (Google DeepMind /
Isomorphic Labs). The full text of the AlphaFold Server Output Terms of Use is reproduced verbatim in
[`terms_of_use.md`](terms_of_use.md).

### Statement of modifications

No modification was made to the AlphaFold Server output coordinates themselves, and the raw output files (mmCIF, A3M,
templates, ZIP archives) are **not redistributed** in this repository. What we computed from the Output:

- pairwise atom/residue distances, residue-contact lists, salt-bridge geometry;
- per-position sequence identity from the provider-supplied unpaired MSA (first 2,000 records, v1.1; full 5,992 records, v1.2);
- v1.2: solvent accessibility (Shrake–Rupley SASA) of Arg403, Arg403 contact/H-bond graphs, and a Cα superposition of the
  AlphaFold DB ERFAD and DarH models;
- a van der Waals clearance grid (cavity search) and straight-line (ray-cast) clearance checks (v1.1: for the ray test
  started on the FAD C4a atom, the FAD ligand atoms themselves are excluded from the collision set; the v1.0
  self-inclusive value is kept only as a documented invalid record);
- summaries, tables and figures derived from the above.

### Use restrictions acknowledged

In accordance with the Use restrictions of the Terms, the Output and Derivatives analysed here were **not** used or
shared:

1. on behalf of a commercial organisation or in connection with commercial activities (this is a non-commercial,
   open-source scientific release);
2. in connection with any **automated system that predicts the binding or interaction of a protein with ligands or
   peptides** — in particular, **no Glide, AutoDock or similar docking software was used** (our geometric clearance
   grid and ray casts are not a binding/interaction predictor and do no docking);
3. to train machine-learning models or related technology for biomolecular structure prediction;
4. without this conspicuous notice (this file);
5. to misinform, misrepresent or mislead — the models are predictions provided strictly as-is and without warranty;
6. for dangerous, illegal or malicious activities.

AlphaFold Server, Output and Derivatives are for theoretical modelling only; they are not intended, validated, or
approved for clinical use. Nothing in this repository is medical advice.

## 2. Attribution

- **AlphaFold Server** — Google DeepMind and Isomorphic Labs (<https://alphafoldserver.com>).
- **AlphaFold 3** — Abramson J, Adler J, Dunger J, et al. *Nature* 630:493–500 (2024), doi:10.1038/s41586-024-07487-w.
- **UniProt** entries `Q8IWF2` (FOXRED2 / ERFAD) and `Q9P2K2` (TXNDC16 / ERp90); also `A0A166ZN72` (DarH) and
  `YHI42577.1` (OroF) for the v1.2 comparison.
- **gnomAD v4** (Broad Institute), **NCBI ClinVar**, **Ensembl** and **Europe PMC** — queried 2026-12-26 (KST) for the human
  variant and literature statements; **RCSB PDB** entries 2GV8, 2XLR, 4A9W, 4USR (canonical FMO structures).
- **AlphaFold Protein Structure Database** — `Q8IWF2` v6 and `A0A166ZN72` (DarH).
- **Prior structural audit** — Lucas Farias Rodrigues, *Independent 3D structural, evolutionary, and secretome audit of
  human ERFAD (FOXRED2) and ERp90 (TXNDC16) as a candidate tryptophan 6-brominase*, Zenodo
  [`10.5281/zenodo.25575661`](https://doi.org/10.5281/zenodo.25575661) (23 Dec 2026),
  <https://github.com/birnayt/erfad-structural-audit>. This work builds on and differs from that audit as described in
  the README ("Prior work and how this differs") and in the manuscript.
- **Conjecture** — Claude Conjectures #292 (Version 1, 17 Dec 2026), <https://conjectures.claude.com/genome-gazing/292>.

## 3. Licences

- Code (`scripts/`): MIT Licence — [`LICENSE`](LICENSE).
- Manuscript, derived results, tables and figures: Creative Commons Attribution 4.0 International — [`LICENSE-DATA`](LICENSE-DATA).
- The AlphaFold Server Output remains subject to the AlphaFold Server Output Terms of Use; nothing in this
  repository's licences grants rights beyond those Terms.
