#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""#292 v1.3 — ERO1A rs145600547 vs TXNDC16 (ERp90) variant linkage-disequilibrium check.

Context
-------
Sekula et al. (Sci Rep 2020;10:10018, PMC7308283) reported the ERO1A intronic indel
rs145600547 as the strongest genetic determinant of urine 6-bromotryptophan (GCKD) and
also associated with serum 6-bromotryptophan (ARIC), speculating that ERO1A supplies
H2O2 for tryptophan bromination.  Schlosser et al. (Nat Genet 2023;55:995-1008,
PMC10260405) reported the TXNDC16 (ERp90) missense variant rs117463339 (p.Ala180Gly)
as the lead plasma 6-bromotryptophan signal in the same GCKD cohort (P = 1.7e-58).
On GRCh38 the two variants lie ~134 kb apart on 14q22.  This script re-queries the
Ensembl REST API (GRCh38, 1000 Genomes Phase 3 reference panel) directly, so the
coordinate, consequence and pairwise-LD numbers quoted in the manuscript can be
reproduced from scratch.

What it fetches (all live Ensembl REST calls, no credentials):
  * /variation/human/{rsid}            -> GRCh38 mapping, alleles, consequence, MAF
  * /vep/human/id/{rsid}               -> gene symbol, protein position, amino-acid change
  * /ld/human/pairwise/{rs1}/{rs2}     -> 1000GENOMES:phase_3 r2 and D' per population
                                          (EUR, ALL, EAS primary; AFR, AMR, SAS context)

Output
------
JSON (default results/ero1a_ld.json) + a human-readable stdout table.

Usage
-----
    python3 scripts/check_ero1a_ld.py --out results/ero1a_ld.json

Standard library only (Python >= 3.9, urllib).  Requires network access to
https://rest.ensembl.org.  If a call fails after retries, the corresponding field is
stored as null with an explicit status string (it never crashes the run).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ENSEMBL = "https://rest.ensembl.org"

# Primary population: GCKD / ARIC discovery cohorts are of European ancestry.
# EAS is the population in which the two variants are (nearly) genetically separable.
PRIMARY_POPS = ["EUR", "ALL", "EAS"]
CONTEXT_POPS = ["AFR", "AMR", "SAS"]
ALL_POPS = PRIMARY_POPS + CONTEXT_POPS
POP_LABEL = {
    "EUR": "1000GENOMES:phase_3:EUR",
    "ALL": "1000GENOMES:phase_3:ALL",
    "EAS": "1000GENOMES:phase_3:EAS",
    "AFR": "1000GENOMES:phase_3:AFR",
    "AMR": "1000GENOMES:phase_3:AMR",
    "SAS": "1000GENOMES:phase_3:SAS",
}

# Index variant = ERO1A (Sekula 2020); partner variants = TXNDC16 / ERp90 (Yin 2022, Schlosser 2023).
INDEX_VARIANT = "rs145600547"
VARIANTS = {
    "rs145600547": {
        "role": "ERO1A intronic indel — urine 6-BT lead (Sekula 2020, GCKD) / serum (ARIC)",
        "expected_gene": "ERO1A",
        "effect_allele": "CT",
    },
    "rs117463339": {
        "role": "TXNDC16 (ERp90) p.Ala180Gly — plasma 6-BT lead (Schlosser 2023, GCKD; Yin 2022, METSIM)",
        "expected_gene": "TXNDC16",
        "effect_allele": "C",
    },
    "rs141268117": {
        "role": "TXNDC16 (ERp90) p.Thr186Pro (6-BT effect allele G) — METSIM 6-BT variant (Yin 2022)",
        "expected_gene": "TXNDC16",
        "effect_allele": "G",
    },
    "rs61744423": {
        "role": "TXNDC16 (ERp90) p.Asp564Gly — METSIM 6-BT variant (Yin 2022), second GCKD signal (Schlosser 2023)",
        "expected_gene": "TXNDC16",
        "effect_allele": "C",
    },
}
PARTNERS = [v for v in VARIANTS if v != INDEX_VARIANT]

AA1TO3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
    "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
    "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}


# ----------------------------------------------------------------------------- HTTP
def _get_json(path: str, params: dict | None = None, attempts: int = 4, timeout: int = 40):
    """GET an Ensembl REST path and return (parsed_json, error_or_None)."""
    query = {"content-type": "application/json"}
    if params:
        query.update(params)
    url = f"{ENSEMBL}{path}?{urllib.parse.urlencode(query, safe=':')}"
    last_err = None
    for k in range(attempts):
        req = urllib.request.Request(
            url,
            headers={"Accept": "application/json", "User-Agent": "erfad6bt-holo-audit/1.3 (LD re-check)"},
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read().decode("utf-8")
            time.sleep(0.25)  # stay well under the Ensembl rate limit (15 req/s)
            return json.loads(body), None, url
        except urllib.error.HTTPError as e:
            last_err = f"HTTP {e.code}: {e.reason}"
            if e.code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (k + 1))
                continue
            return None, last_err, url
        except Exception as e:  # network hiccup
            last_err = f"{type(e).__name__}: {e}"
            time.sleep(1.5 * (k + 1))
    return None, last_err, url


# ----------------------------------------------------------------------------- parses
def parse_variation(d: dict) -> dict:
    """Reduce an Ensembl /variation record to the fields used in the manuscript."""
    m = (d.get("mappings") or [{}])[0]
    return {
        "name": d.get("name"),
        "assembly_name": m.get("assembly_name"),
        "chromosome": m.get("seq_region_name"),
        "start": m.get("start"),
        "end": m.get("end"),
        "location": m.get("location"),
        "allele_string": m.get("allele_string"),
        "ancestral_allele": m.get("ancestral_allele"),
        "var_class": d.get("var_class"),
        "most_severe_consequence": d.get("most_severe_consequence"),
        "minor_allele": d.get("minor_allele"),
        "MAF": d.get("MAF"),
    }


def parse_vep(d: list, prefer_allele: str | None = None) -> dict:
    """Pick the leading coding consequence from an Ensembl VEP record.

    v1.4 fix (2026-12-30): Ensembl VEP returns one `transcript_consequences` entry per
    alternate allele, in arbitrary order (e.g. for rs141268117 the ultra-rare A allele
    T/S = p.Thr186Ser comes first, the 6-BT effect allele G T/P = p.Thr186Pro second;
    for rs7155490 the stop-gained A allele E/* comes before the common T allele E/K).
    The v1.3 parser took the first missense entry without matching the GWAS effect
    allele, which is how `p.Thr186Ser` entered results/ero1a_ld.json.  `prefer_allele`
    selects the consequence whose `variant_allele` equals the stated effect allele.
    """
    if not isinstance(d, list) or not d:
        return {"status": "no_vep_record"}
    r = d[0]
    out = {
        "most_severe_consequence": r.get("most_severe_consequence"),
        "assembly_name": r.get("assembly_name"),
        "gene_symbol": None,
        "gene_id": None,
        "transcript_id": None,
        "consequence_terms": None,
        "amino_acids": None,
        "protein_start": None,
        "variant_allele": None,
    }
    tcs = r.get("transcript_consequences") or []

    def _is_coding(tc: dict) -> bool:
        terms = tc.get("consequence_terms") or []
        return bool(tc.get("amino_acids")) and ("missense_variant" in terms or "synonymous_variant" in terms)

    pick = None
    # 1) coding consequence on the stated effect allele (any amino-acid consequence:
    #    missense, synonymous, stop_gained, inframe indel ...)
    if prefer_allele:
        pa = str(prefer_allele).upper()
        for tc in tcs:
            if tc.get("amino_acids") and str(tc.get("variant_allele", "")).upper() == pa:
                pick = tc
                break
    # 2) any coding consequence (kept only as a fallback for non-coding effect alleles)
    if pick is None:
        for tc in tcs:
            if _is_coding(tc):
                pick = tc
                break
    if pick is None and tcs:
        pick = tcs[0]
    if pick:
        out.update({
            "gene_symbol": pick.get("gene_symbol"),
            "gene_id": pick.get("gene_id"),
            "transcript_id": pick.get("transcript_id"),
            "consequence_terms": pick.get("consequence_terms"),
            "amino_acids": pick.get("amino_acids"),
            "protein_start": pick.get("protein_start"),
            "variant_allele": pick.get("variant_allele"),
        })
    return out


def aa_change_label(amino_acids: str | None, protein_start: int | None) -> dict | None:
    """'A/G' + 180 -> {'ref': 'A', 'alt': 'G', 'hgvs_p': 'p.Ala180Gly', 'alt_aa': ...}."""
    if not amino_acids or "/" not in amino_acids or protein_start is None:
        return None
    ref, alts = amino_acids.split("/", 1)
    ref3 = AA1TO3.get(ref, ref)
    alt_list = []
    for alt in alts:
        alt_list.append(f"p.{ref3}{protein_start}{AA1TO3.get(alt, alt)}")
    return {
        "ref": ref,
        "alt": alts,
        "protein_position": protein_start,
        "hgvs_p": alt_list[0] if len(alt_list) == 1 else alt_list,
    }


# ----------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description="ERO1A rs145600547 vs TXNDC16 LD check (Ensembl REST, GRCh38, 1000G phase 3)")
    ap.add_argument("--out", default="results/ero1a_ld.json", help="output JSON path")
    ap.add_argument("--populations", default=",".join(ALL_POPS),
                    help="comma-separated 1000G phase-3 population codes (default: EUR,ALL,EAS,AFR,AMR,SAS)")
    ap.add_argument("--timestamp", default=None, help="override generated_at string (default: now, KST)")
    args = ap.parse_args()

    pops = [p.strip().upper() for p in args.populations.split(",") if p.strip()]
    now_kst = args.timestamp or _dt.datetime.now(_dt.timezone(_dt.timedelta(hours=9))).strftime("%Y-%m-%d %H:%M KST")

    out = {
        "meta": {
            "title": "#292 v1.4 — ERO1A rs145600547 vs TXNDC16 (ERp90) variant LD (Ensembl REST)",
            "generated_at": now_kst,
            "source": "Ensembl REST API — https://rest.ensembl.org",
            "assembly": "GRCh38",
            "ld_reference_panel": "1000GENOMES:phase_3",
            "endpoints": [
                "/variation/human/{rsid}",
                "/vep/human/id/{rsid}",
                "/ld/human/pairwise/{rs1}/{rs2}?population_name=1000GENOMES:phase_3:{POP}",
            ],
            "script": "scripts/check_ero1a_ld.py",
            "populations_primary": [p for p in pops if p in PRIMARY_POPS],
            "populations_context": [p for p in pops if p in CONTEXT_POPS],
            "caveat": (
                "LD estimates are from the 1000 Genomes Phase 3 reference panel (GRCh38). "
                "Strong LD in Europeans does not by itself prove that the ERO1A signal is non-causal: "
                "conditional regression on both variants in the GCKD/ARIC data is required to test for an "
                "independent ERO1A effect. EAS (r2 ~ 0.1) is the population in which the two variants can be separated."
            ),
        },
        "variants": {},
        "distances_bp": {},
        "ld": {},
        "errors": [],
    }

    # ---- 1. variant annotations -------------------------------------------------
    for rsid, info in VARIANTS.items():
        var, err, url = _get_json(f"/variation/human/{rsid}")
        rec = {"role": info["role"], "expected_gene": info["expected_gene"]}
        if var is None:
            rec["status"] = f"error: {err}"
            out["errors"].append({"query": url, "error": err})
        else:
            rec.update(parse_variation(var))
            rec["source_url"] = url
        vep, verr, vurl = _get_json(f"/vep/human/id/{rsid}")
        if vep is None:
            rec["vep"] = {"status": f"error: {verr}"}
            out["errors"].append({"query": vurl, "error": verr})
        else:
            v = parse_vep(vep, prefer_allele=info.get("effect_allele"))
            v["aa_change"] = aa_change_label(v.get("amino_acids"), v.get("protein_start"))
            v["effect_allele"] = info.get("effect_allele")
            rec["vep"] = v
            rec["source_url_vep"] = vurl
        out["variants"][rsid] = rec

    # ---- 2. physical distances --------------------------------------------------
    idx = out["variants"].get(INDEX_VARIANT, {})
    if idx.get("start") is not None:
        for p in PARTNERS:
            pv = out["variants"].get(p, {})
            if pv.get("start") is not None:
                d = abs(int(idx["start"]) - int(pv["start"]))
                out["distances_bp"][f"{INDEX_VARIANT}_to_{p}"] = d
                out["distances_bp"][f"{INDEX_VARIANT}_to_{p}_kb"] = round(d / 1000.0, 3)

    # ---- 3. pairwise LD ---------------------------------------------------------
    for p in PARTNERS:
        pair_key = f"{INDEX_VARIANT}_vs_{p}"
        pair = {}
        for pop in pops:
            d, err, url = _get_json(
                f"/ld/human/pairwise/{INDEX_VARIANT}/{p}",
                {"population_name": POP_LABEL[pop]},
            )
            if d is None:
                pair[pop] = {"status": f"error: {err}", "r2": None, "d_prime": None}
                out["errors"].append({"query": url, "error": err})
                continue
            if not isinstance(d, list) or len(d) == 0:
                pair[pop] = {
                    "status": "no_ld_data (Ensembl returned an empty list — variant too rare/not polymorphic in this panel)",
                    "r2": None,
                    "d_prime": None,
                }
                continue
            row = d[0]
            try:
                r2 = float(row.get("r2"))
                dp = float(row.get("d_prime"))
            except (TypeError, ValueError):
                pair[pop] = {"status": "unparseable", "raw": row}
                continue
            pair[pop] = {
                "r2": round(r2, 6),
                "d_prime": round(dp, 6),
                "r2_3dp": round(r2, 3),
                "d_prime_3dp": round(dp, 3),
                "population_name": row.get("population_name", POP_LABEL[pop]),
                "source_url": url,
            }
        out["ld"][pair_key] = pair

    # ---- 4. headline block (the numbers quoted in the manuscript) ---------------
    main_pair = out["ld"].get(f"{INDEX_VARIANT}_vs_rs117463339", {})
    headline = {
        "index_variant": INDEX_VARIANT,
        "index_variant_location_GRCh38": out["variants"].get(INDEX_VARIANT, {}).get("location"),
        "partner_variant": "rs117463339",
        "partner_location_GRCh38": out["variants"].get("rs117463339", {}).get("location"),
        "distance_bp": out["distances_bp"].get("rs145600547_to_rs117463339"),
        "distance_kb": out["distances_bp"].get("rs145600547_to_rs117463339_kb"),
    }
    for pop in ("EUR", "ALL", "EAS"):
        if pop in main_pair and main_pair[pop].get("r2") is not None:
            headline[pop] = {
                "r2": main_pair[pop]["r2_3dp"],
                "D_prime": main_pair[pop]["d_prime_3dp"],
            }
        else:
            headline[pop] = None
    out["headline"] = headline

    # ---- 5. save -----------------------------------------------------------------
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2)
        fh.write("\n")

    # ---- 6. stdout summary -------------------------------------------------------
    print(f"[check_ero1a_ld] Ensembl REST (GRCh38) — {now_kst} -> {args.out}")
    print("\nVariants:")
    for rsid, rec in out["variants"].items():
        v = rec.get("vep", {})
        aa = v.get("aa_change") or {}
        print(f"  {rsid:12s} {rec.get('location', '?'):22s} {rec.get('most_severe_consequence', '?'):18s} "
              f"gene={v.get('gene_symbol')} ({v.get('gene_id')}) "
              f"aa={aa.get('hgvs_p', '-')} class={rec.get('var_class')} "
              f"MAF={rec.get('MAF')} allele_string={rec.get('allele_string')}")
    print("\nDistances (bp):")
    for k, v in out["distances_bp"].items():
        if k.endswith("_kb"):
            continue
        print(f"  {k}: {v:,} bp ({out['distances_bp'].get(k + '_kb')} kb)")
    print("\nPairwise LD (1000 Genomes phase 3):")
    for pair_key, pair in out["ld"].items():
        print(f"  {pair_key}")
        for pop in pops:
            r = pair.get(pop) or {}
            if r.get("r2") is not None:
                print(f"    {pop:4s} r2={r['r2_3dp']:.3f}  D'={r['d_prime_3dp']:.3f}")
            else:
                st = r.get("status", "no data")
                print(f"    {pop:4s} — {st.split(' (')[0]}")
    print("\nHeadline (rs145600547 vs rs117463339):")
    print(f"  distance = {headline['distance_bp']} bp ({headline['distance_kb']} kb)")
    for pop in ("EUR", "ALL", "EAS"):
        h = headline.get(pop)
        if h:
            print(f"  {pop:4s} D'={h['D_prime']:.3f}  r2={h['r2']:.3f}")
    if out["errors"]:
        print(f"\n{len(out['errors'])} call(s) recorded errors — stored as null in JSON.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
