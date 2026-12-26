# ERFAD–6BT holo audit — AlphaFold 3 modelling of the ERFAD–ERp90–FAD–NADPH complex at Claude Conjecture #292

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXXXX)
[![License: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/data%20%26%20manuscript-CC%20BY%204.0-lightgrey.svg)](LICENSE-DATA)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](requirements.txt)

> **AlphaFold Server Output Terms of Use.** This information is subject to AlphaFold Server Output Terms of Use found at
> <https://alphafoldserver.com/output-terms>.
> Full text: [`terms_of_use.md`](terms_of_use.md) · compliance notice: [`NOTICE.md`](NOTICE.md).

An open-science, reproducible computational audit of **Claude Conjecture #292** — *"Human ERFAD, a flavoprotein known
for its role in protein degradation, may also brominate tryptophan"* — built on four **AlphaFold Server** jobs of the
assembled **ERFAD (`FOXRED2`, Q8IWF2) + ERp90 (`TXNDC16`, Q9P2K2) + FAD + NADPH** holo complex.

**Author:** Gilboda (@gilboda1), Ph.D. · **Version 1.1 · 2026-12-26** · **업데이트: 2026-12-26 11:00 KST** · **Status:** computational preprint (not peer reviewed; no wet-lab data)

---

## Key findings (4)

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
3. **Deep MSA separates signal from artefact.** The eight catalytic residues average **94.6 %** identity (n = 2,000 records) versus
   **42.6 %** for the surface patch on which AF3 repeatedly places the NPB 6-mer (global mean 48.9 %) → that patch is not a
   substrate site. **Arg403 (99.9 %, 19 conserved Cα neighbours)** heads a hyper-conserved relay to the flavin
   (403 → 98 → 101 → 102 → 402 → 404 → 100 → 400 → FAD-C4a). In ERp90, the strongest hotspot cluster
   (His173 97.4 %, Arg174 97.2 %, Met177 89.5 %, Glu178 96.9 %, **Ala180 94.1 % = rs117463339**, Phe189 98.8 %, Leu134 96.0 %)
   surrounds the Ala180 GWAS site; no thioredoxin CXXC motif is present.
4. **The holo pocket has no straight-line route to solvent.** A grid cavity scan of the holo six-mer finds the **catalytic chamber 5.31 Å from FAD-C4a**
   (clearance 1.83 Å, carbon wall 76.5 %, formal-charge Coulomb proxy **+0.372 e Å⁻¹**, wall = Ile79, Ser80, Trp99, Val256,
   Arg260, Phe398, His400, FAD) and **0 / 200 straight-line escape rays reach solvent** from the chamber centre (Fibonacci 200 directions;
   clearance ≥ 1.2 Å; median free reach 0.75 Å, max 2.50 Å; origin clearance 1.83 Å), and likewise **0 / 200 from FAD-C4a with the
   FAD ligand itself excluded** from the collision set (v1.1 fix; origin clearance 2.03 Å, median free reach 2.25 Å, max 11.25 Å).
   No straight-line tunnel exists in the static holo model; **curved tunnels and dynamic opening of the Ile79–Phe398 gate are not
   excluded** and remain hypotheses for MD/experiment — in these static models no NADPH-dependent gate-opening difference is
   observed (J2 3.93–4.71 Å vs J3 4.30–4.48 Å).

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
| [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf) | Korean research-paper edition v1.1 (13 pages, A4, 4 figures, 8 tables, `업데이트: 2026-12-26 11:00 KST` on cover/header/footer/version history) |
| [`inputs/01_erfad_erp90_fad_ndp_npb29.json`](inputs/01_erfad_erp90_fad_ndp_npb29.json) | AlphaFold Server job JSON — ERFAD + ERp90 + NPB(25–53) + FAD + NADPH (run 1; seed 1356536054) |
| [`inputs/02_erfad_fad_ndp_npb6mer.json`](inputs/02_erfad_fad_ndp_npb6mer.json) | AlphaFold Server job JSON — ERFAD + NPB 6-mer (`WYKPAA`) + FAD + NADPH (seed 2058680146) |
| [`inputs/03_erfad_fad_npb6mer_nondp.json`](inputs/03_erfad_fad_npb6mer_nondp.json) | AlphaFold Server job JSON — ERFAD + NPB 6-mer + FAD, **no NADPH** (seed 60651066) |
| [`scripts/analyze_af3_suite.py`](scripts/analyze_af3_suite.py) | Single reproducibility script — recalculates every number in the manuscript |
| [`scripts/make_figures.py`](scripts/make_figures.py) | Regenerates Figures 1–4 from the verified JSON (+ MSA / holo CIF for two panels) |
| [`results/verified_numbers.json`](results/verified_numbers.json) | Machine-readable results of the script (confidences, geometry, interface, conservation, cavities, rays) |
| [`results/verified_numbers.md`](results/verified_numbers.md) | Markdown summary emitted by the same script run |
| [`results/summary_tables.md`](results/summary_tables.md) | Curated result tables |
| [`figures/`](figures) | `fig1_af3_runs_comparison.png`, `fig2_conservation.png`, `fig3_interface_relay.png`, `fig4_pocket_escape.png` |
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
```

How to obtain the AF3 outputs: submit the three JSON files in `inputs/` to the AlphaFold Server web UI (each returns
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
| Identifier | Zenodo [`10.5281/zenodo.25575661`](https://doi.org/10.5281/zenodo.25575661) · [github.com/birnayt/erfad-structural-audit](https://github.com/birnayt/erfad-structural-audit) | this repository (Zenodo DOI on release) |
| Structures | AlphaFold DB v6 **monomers** (ERFAD, ERp90, DarH) + PDB crystals; Foldseek AFDB50/PDB100 | **AlphaFold Server co-folding** of the **holo complex** ERFAD + ERp90 + FAD + NADPH (+ NPB peptide), two runs + no-NADPH control |
| Active site | Foldseek conservation of 14 chamber residues; 155 Å³ chamber; rigid L-Trp fit; `Ile336Met`, `Val177Ile`, disulfides | **NADPH-bound holo geometry** (FAD(N5)–NADPH 4.91 Å, Glu227–C4N 2.71 Å), **narrowed gate** (Ile79–Phe398 5.59 → 4.06 Å), **no straight-line exit** (0/200 escape rays from the chamber centre and from FAD-C4a with FAD excluded), carbon-wall / Coulomb ranking of 8 cavities |
| ERp90 | Not complexed; Domain-1 discussion of Ala180/Thr186 | **ERFAD–ERp90 interface in one coordinate frame** (86 ↔ 95 residues), **ERp90 is 25.38 Å from FAD-C4a**, **six interfacial salt bridges** (anchor Asp373–Arg582/Arg583), **Ala180 hotspot cluster**, CXXC absence verified |
| Conservation | Foldseek structural homolog clade statistics (Fisher tests) | **Deep-MSA per-position identity** (AF3 MSA, n = 2,000): catalytic-8 94.6 % vs **NPB-patch 42.6 % (false-positive filter)**; **Arg403 relay axis** (99.9 %) |
| Reproducibility | `verify_numbers.py`, figures | One NumPy script recomputing all manuscript numbers from raw AF3 output; results: `results/verified_numbers.json` |

Where the two studies overlap they agree: no ERp90 atom near the flavin in complex, the canonical chamber residues lining
the FAD pocket, and the burial of `Ile336`/`Val177`.

---

## Citation

```bibtex
@misc{gilboda2026erfad6btholo,
  author       = {Gilboda (@gilboda1)},
  title        = {AlphaFold 3 modelling of a closed, NADPH-bound ERFAD--ERp90 holo complex:
                  a gated, cation-lined halide chamber and a conserved ARG403 relay axis at Conjecture #292},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {1.1},
  doi          = {10.5281/zenodo.XXXXXXXXX}
}
```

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
> 모든 수치를 단일 스크립트로 재계산한 **오픈사이언스 패키지**입니다(2026-12-26, v1.1, Gilboda @gilboda1, 약학박사 · **업데이트: 2026-12-26 11:00 KST**).

**핵심 결과 4줄**

1. **닫힌 holo 활성부위** — holo 6-mer에서 ERFAD–FAD/NADPH pair ipTM **0.98/0.97**, FAD(N5)–NADPH(C4N) **4.91 Å**,
   Glu227–NADPH(C4N) **2.71 Å**; 게이트 **Ile79–Phe398이 apo 5.59 Å → 풀복합체 4.06 Å**로 좁아짐. 정적 AF3 모델에서는
   NADPH 유무에 따른 게이트 개방 차이가 관측되지 않음(J2 3.93–4.71 Å vs J3 4.30–4.48 Å, model 0은 오히려 J3가 4.31 Å로 더 좁음).
2. **ERp90은 활성부위를 구성하지 않음** — 인터페이스 **ERFAD 86 ↔ ERp90 95잔기**(≤4.5 Å), ERp90의 FAD-C4a 최근접 원자는
   **Asp454 OD2 25.38 Å**; GWAS 변이 3종 거리 **Ala180 18.75 Å · Thr186 27.90 Å · Asp564 34.30 Å**; 핵심 염교 **ERp90 Asp373(91.4 %)
   ↔ ERFAD Arg582/Arg583** 2.52/3.43 Å.
3. **Deep MSA 보존도** — 촉매 8잔기 평균 **94.6 %** vs NPB 6-mer가 얹힌 표면 패치 **42.6 %**(전체 평균 48.9 %) → 패치는 기질 자리가 아님(거짓 양성 기각);
   **Arg403(99.9 %, 고보존 이웃 19개)** 릴레이 축(403→98→101→102→402→404→100→400→FAD-C4a); ERp90 최상위 보존 핫스팟 클러스터
   His173·Arg174·Met177·Glu178·**Ala180(94.1 %, rs117463339)**·Phe189·Leu134, CXXC 모티프 부재.
4. **Holo 포켓은 직선 경로가 차단됨** — 촉매 챔버는 FAD-C4a에서 **5.31 Å**(여유 반경 1.83 Å, 탄소벽 76.5 %, 정전기 프록시 **+0.372 e/Å**,
   벽 잔기 Ile79·Ser80·Trp99·Val256·Arg260·Phe398·His400·FAD); 챔버 중심에서 직선 탈출 경로 **0/200**(중앙 자유 도달 0.75 Å, 최대 2.50 Å),
   FAD-C4a에서도 FAD 원자를 제외하면 **0/200**(중앙 2.25 Å, 최대 11.25 Å; v1.1 수정). 정적 holo 모델에 직선 통로가 없다는 뜻이며,
   **곡선형 터널이나 Ile79–Phe398 게이트의 동적 개방은 배제하지 않는다** — 게이트 개폐와 동적 기질 진입은 MD·실험으로
   검증할 가설이다.

**재현 방법**: `python3 scripts/analyze_af3_suite.py --run5 … --run5b … --holo6 … --nondp … --msa-erfad … --msa-erp90 … --apo-pdb …`
(**AutoDock·Glide 등 자동 도킹 툴은 사용하지 않았음**). 원본 AF3 대용량 출력(ZIP·mmCIF·A3M)은 재배포하지 않으며
`inputs/`의 JSON 3종으로 AlphaFold Server에서 재생성합니다.

**AF3 약관 고지**: "This information is subject to AlphaFold Server Output Terms of Use found at
alphafoldserver.com/output-terms" — 비상업 연구·오픈소스 공개 목적에 한정, 자동 리간드 결합 예측·모델 학습·임상 판단에 사용 금지.
전문은 [`terms_of_use.md`](terms_of_use.md) 및 [`NOTICE.md`](NOTICE.md) 참조.
