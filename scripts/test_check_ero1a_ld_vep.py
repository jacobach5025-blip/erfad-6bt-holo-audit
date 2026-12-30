#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regression test for the multiallelic-VEP allele-selection bug in check_ero1a_ld.py (fixed in v1.4).

Bug (v1.3): Ensembl VEP returns one `transcript_consequences` entry per alternate allele, in
arbitrary order.  `parse_vep()` took the first missense/synonymous entry without matching the
GWAS effect allele, so for rs141268117 it picked the ultra-rare A allele (T/S = p.Thr186Ser)
instead of the 6-BT effect allele G (T/P = p.Thr186Pro); the same pattern would turn the
common rs7155490-T (E/K = p.Glu486Lys) into the ultra-rare A-allele stop-gain (E/* = p.Glu486Ter).

Fix (v1.4, 2026-12-30): `parse_vep(d, prefer_allele=...)` selects the coding consequence whose
`variant_allele` equals the GWAS effect allele; `VARIANTS[...]["effect_allele"]` supplies it.

Run:  python3 scripts/test_check_ero1a_ld_vep.py
"""
from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import check_ero1a_ld as m  # noqa: E402

# Minimal fixtures — exact transcript_consequences entries returned by Ensembl VEP (GRCh38)
# (queried 2026-12-30) for the canonical TXNDC16 transcript ENST00000281741.  Note the order:
# the ultra-rare A allele is listed first in both records.
RS141268117_VEP = [{
    "most_severe_consequence": "missense_variant",
    "assembly_name": "GRCh38",
    "transcript_consequences": [
        {"transcript_id": "ENST00000281741", "variant_allele": "A",
         "consequence_terms": ["missense_variant"], "amino_acids": "T/S", "codons": "Aca/Tca",
         "protein_start": 186, "protein_end": 186, "gene_symbol": "TXNDC16", "gene_id": "ENSG00000087301"},
        {"transcript_id": "ENST00000281741", "variant_allele": "G",
         "consequence_terms": ["missense_variant"], "amino_acids": "T/P", "codons": "Aca/Cca",
         "protein_start": 186, "protein_end": 186, "gene_symbol": "TXNDC16", "gene_id": "ENSG00000087301"},
    ],
}]

RS7155490_VEP = [{
    "most_severe_consequence": "stop_gained",
    "assembly_name": "GRCh38",
    "transcript_consequences": [
        {"transcript_id": "ENST00000281741", "variant_allele": "A",
         "consequence_terms": ["stop_gained"], "amino_acids": "E/*", "codons": "Gaa/Taa",
         "protein_start": 486, "protein_end": 486, "gene_symbol": "TXNDC16", "gene_id": "ENSG00000087301"},
        {"transcript_id": "ENST00000281741", "variant_allele": "T",
         "consequence_terms": ["missense_variant"], "amino_acids": "E/K", "codons": "Gaa/Aaa",
         "protein_start": 486, "protein_end": 486, "gene_symbol": "TXNDC16", "gene_id": "ENSG00000087301"},
    ],
}]


def hgvs(vep: list, prefer: str | None) -> str | None:
    v = m.parse_vep(vep, prefer_allele=prefer)
    aa = m.aa_change_label(v.get("amino_acids"), v.get("protein_start"))
    return aa["hgvs_p"] if aa else None


def main() -> int:
    checks = []
    # 1. 6-BT effect allele G -> p.Thr186Pro (NOT p.Thr186Ser)
    checks.append(("rs141268117 G -> p.Thr186Pro", hgvs(RS141268117_VEP, "G"), "p.Thr186Pro"))
    # 2. common allele T -> p.Glu486Lys (NOT p.Glu486Ter)
    checks.append(("rs7155490 T -> p.Glu486Lys", hgvs(RS7155490_VEP, "T"), "p.Glu486Lys"))
    # 3. ultra-rare A alleles (explained in the errata, not the GWAS effect alleles)
    checks.append(("rs141268117 A -> p.Thr186Ser", hgvs(RS141268117_VEP, "A"), "p.Thr186Ser"))
    checks.append(("rs7155490 A -> p.Glu486* (stop_gained)", hgvs(RS7155490_VEP, "A"), "p.Glu486*"))
    # 4. without prefer_allele the old first-missense pick reproduces the v1.3 bug (documents it)
    checks.append(("legacy no-allele pick is Thr186Ser (the old bug)", hgvs(RS141268117_VEP, None), "p.Thr186Ser"))

    # 5. the variant table carries the correct effect alleles
    checks.append(("VARIANTS rs141268117 effect_allele", m.VARIANTS["rs141268117"]["effect_allele"], "G"))
    checks.append(("VARIANTS rs117463339 effect_allele", m.VARIANTS["rs117463339"]["effect_allele"], "C"))
    checks.append(("VARIANTS rs61744423 effect_allele", m.VARIANTS["rs61744423"]["effect_allele"], "C"))
    checks.append(("VARIANTS rs145600547 effect_allele", m.VARIANTS["rs145600547"]["effect_allele"], "CT"))

    fails = 0
    for name, got, exp in checks:
        ok = got == exp
        fails += 0 if ok else 1
        print(("PASS" if ok else "FAIL"), "|", name, "| got:", got, "| expected:", exp)
    print(f"\n{len(checks) - fails}/{len(checks)} passed")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
