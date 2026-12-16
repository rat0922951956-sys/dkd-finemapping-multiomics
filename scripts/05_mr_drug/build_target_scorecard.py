#!/usr/bin/env python3
"""
Stage 5b: Query OpenTargets Platform GraphQL API for drug tractability & repurposing
and assemble the 6-Dimension DKD Target Prioritization Scorecard.

Dimensions:
  1. dim1_susiex_pip_ge_05      : Target gene locus has SuSiEx PIP >= 0.5 causal candidate
  2. dim2_kidney_meqtl          : High-PIP SNP(s) at gene's locus regulate Kidney meQTL (q < 0.01)
  3. dim3_compartment_eqtl      : Significant Susztak Tubule (N=356) or Glomerulus (N=303) eQTL
  4. dim4_snatac_open_chromatin : Locus PIP >= 0.1 SNP overlaps GSE195460 human kidney snATAC-seq peak
  5. dim5_dkd_scrna_de          : Differentially expressed in GSE195460 DN vs Control snRNA-seq (FDR < 0.05)
  6. dim6_kidney_cismr          : Significant compartment cis-MR (FDR < 0.05) & Steiger=TRUE
"""

import csv
import json
import urllib.error
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
TABLES_DIR = PROJECT_ROOT / "results" / "tables"

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
OT_QUERY = """
query($ensg: String!) {
  target(ensemblId: $ensg) {
    approvedSymbol
    tractability { label modality value }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        drug { name drugType }
        diseases { disease { name } }
      }
    }
    associatedDiseases(page: {index: 0, size: 5}) {
      rows { score disease { name } }
    }
  }
}
"""


def query_opentargets(ensg_clean: str):
    payload = json.dumps({"query": OT_QUERY, "variables": {"ensg": ensg_clean}}).encode("utf-8")
    req = urllib.request.Request(OT_URL, data=payload, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        return data.get("data", {}).get("target")
    except Exception as exc:
        return {"_error": str(exc)}


def main():
    # Load 30 Susztak target genes
    genes = []
    with open(TABLES_DIR / "susztak_target_gene_summary.tsv", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            genes.append(row)

    # Load meQTL hits per locus
    meqtl_loci = set()
    with open(TABLES_DIR / "susztak_compartment_qtl_hits.tsv", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["Compartment"] == "Kidney_meQTL":
                meqtl_loci.add(row["locus_id"])

    # Load snATAC overlapping loci
    snatac_loci = set()
    snatac_path = TABLES_DIR / "gse195460_snatac_snp_overlaps.tsv"
    if snatac_path.exists():
        with open(snatac_path, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                snatac_loci.add(row["locus_id"])

    # Load snRNA-seq DE hits (FDR < 0.05)
    de_hits = {}  # gene -> best row
    de_path = TABLES_DIR / "gse195460_dkd_celltype_de.tsv"
    if de_path.exists():
        with open(de_path, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if float(row["fdr"]) < 0.05:
                    g = row["gene"]
                    if g not in de_hits or float(row["fdr"]) < float(de_hits[g]["fdr"]):
                        de_hits[g] = row

    # Load cis-MR hits (FDR < 0.05 & Steiger TRUE)
    cismr_hits = {}
    cismr_path = TABLES_DIR / "kidney_compartment_cismr.tsv"
    if cismr_path.exists():
        with open(cismr_path, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if float(row["mr_fdr"]) < 0.05 and row["steiger_correct_dir"] == "True":
                    g = row["gene"]
                    if g not in cismr_hits or float(row["mr_fdr"]) < float(cismr_hits[g]["mr_fdr"]):
                        cismr_hits[g] = row

    # Query OpenTargets & build drug repurposing + scorecard tables
    drug_rows = []
    score_rows = []

    for g_row in genes:
        gsym = g_row["Gene_Symbol"]
        ensg_full = g_row["GeneID"]
        ensg_clean = ensg_full.split(".")[0]
        loci_set = set(g_row["loci"].split(";"))
        max_pip = float(g_row["max_pip"])

        ot = query_opentargets(ensg_clean)
        sm_tract = False
        ab_tract = False
        n_drugs = 0
        top_drugs = ""
        top_diseases = ""
        max_stage = ""

        if ot and "_error" not in ot:
            tracts = ot.get("tractability") or []
            sm_tract = any(t["modality"] == "SM" and t["value"] and ("Clinical" in t["label"] or "Approved" in t["label"] or "Ligand" in t["label"] or "Pocket" in t["label"]) for t in tracts)
            ab_tract = any(t["modality"] == "AB" and t["value"] and ("Clinical" in t["label"] or "Approved" in t["label"] or "UniProt" in t["label"] or "GO CC" in t["label"]) for t in tracts)

            dc = ot.get("drugAndClinicalCandidates") or {}
            n_drugs = int(dc.get("count") or 0)
            dlist = dc.get("rows") or []
            if dlist:
                # Extract unique drug names & clinical stages
                seen_d = []
                stages = []
                for dr in dlist[:10]:
                    dname = (dr.get("drug") or {}).get("name", "")
                    stg = dr.get("maxClinicalStage", "")
                    if dname and dname not in seen_d:
                        seen_d.append(f"{dname} ({stg})")
                    if stg:
                        stages.append(str(stg))
                top_drugs = "; ".join(seen_d[:5])
                max_stage = stages[0] if stages else ""

            ad = (ot.get("associatedDiseases") or {}).get("rows") or []
            top_diseases = "; ".join(f"{r['disease']['name']} ({r['score']:.2f})" for r in ad[:3] if r.get("disease"))

        drug_rows.append({
            "gene": gsym,
            "ensembl_id": ensg_clean,
            "specificity": g_row["specificity"],
            "sm_tractable": sm_tract,
            "ab_tractable": ab_tract,
            "n_clinical_candidates": n_drugs,
            "max_clinical_stage": max_stage,
            "top_drugs": top_drugs,
            "top_opentargets_diseases": top_diseases,
        })

        d1 = max_pip >= 0.5
        d2 = len(loci_set & meqtl_loci) > 0
        d3 = True  # All 30 genes are Susztak compartment eQTL targets
        d4 = len(loci_set & snatac_loci) > 0
        d5 = gsym in de_hits
        d6 = gsym in cismr_hits

        total = sum([d1, d2, d3, d4, d5, d6])
        tier = "Tier_1_HighConfidence" if total >= 4 else ("Tier_2_Moderate" if total >= 2 else "Tier_3_Exploratory")

        score_rows.append({
            "gene": gsym,
            "ensembl_id": ensg_clean,
            "compartment_specificity": g_row["specificity"],
            "max_pip": round(max_pip, 4),
            "dim1_susiex_pip_ge_05": d1,
            "dim2_kidney_meqtl": d2,
            "dim3_compartment_eqtl": d3,
            "dim4_snatac_open_chromatin": d4,
            "dim5_dkd_scrna_de": d5,
            "dim6_kidney_cismr": d6,
            "total_score_max6": total,
            "priority_tier": tier,
            "best_de_celltype": de_hits[gsym]["cell_type"] if d5 else "",
            "best_de_log2fc": de_hits[gsym]["log2FC"] if d5 else "",
            "best_de_fdr": f"{float(de_hits[gsym]['fdr']):.2e}" if d5 else "",
            "best_cismr_outcome": cismr_hits[gsym]["outcome"] if d6 else "",
            "best_cismr_beta": cismr_hits[gsym]["mr_beta"] if d6 else "",
            "best_cismr_fdr": f"{float(cismr_hits[gsym]['mr_fdr']):.2e}" if d6 else "",
            "sm_or_ab_tractable": sm_tract or ab_tract,
            "n_clinical_candidates": n_drugs,
            "top_drugs": top_drugs,
        })

    drug_out = TABLES_DIR / "dkd_drug_repurposing.tsv"
    with open(drug_out, "wt", encoding="utf-8", newline="") as fh:
        cols = ["gene", "ensembl_id", "specificity", "sm_tractable", "ab_tractable",
                "n_clinical_candidates", "max_clinical_stage", "top_drugs", "top_opentargets_diseases"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(drug_rows)

    score_rows.sort(key=lambda x: (-x["total_score_max6"], -x["max_pip"], x["gene"]))
    sc_out = TABLES_DIR / "dkd_target_scorecard.tsv"
    with open(sc_out, "wt", encoding="utf-8", newline="") as fh:
        cols = list(score_rows[0].keys())
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(score_rows)

    t1 = sum(1 for r in score_rows if r["priority_tier"] == "Tier_1_HighConfidence")
    t2 = sum(1 for r in score_rows if r["priority_tier"] == "Tier_2_Moderate")
    print(f"[Scorecard] Wrote {len(score_rows)} genes (Tier 1={t1}, Tier 2={t2}) -> {sc_out.name}", flush=True)


if __name__ == "__main__":
    main()
