#!/usr/bin/env python3
"""Query Open Targets Platform GraphQL API v4 and ChEMBL REST API (/mechanism.json)
for all 71 unique candidate glioma genes in the 144-locus discovery scan.
"""
import json
import os
import ssl
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
IN_CSV = REPO_ROOT / "data" / "glioma" / "cjci_input_144.csv"
OUT_DIR = REPO_ROOT / "outputs" / "glioma_application"
OUT_DIR.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "cjci-tps/1.0.0 (Academic Research)"}
CTX = ssl.create_default_context()
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"


def post_gql(query: str, variables: dict | None = None, retries: int = 3) -> dict:
    payload = {"query": query}
    if variables:
        payload["variables"] = variables
    data = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                OT_URL, data=data, headers={**UA, "Content-Type": "application/json"}
            )
            with urllib.request.urlopen(req, timeout=30, context=CTX) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as he:
            body = he.read().decode("utf-8", errors="replace")
            try:
                parsed = json.loads(body)
                if "errors" in parsed:
                    return parsed
            except Exception:
                pass
            if attempt == retries - 1:
                raise RuntimeError(f"HTTP {he.code}: {body[:300]}") from he
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    return {}


def get_json(url: str, retries: int = 3) -> dict:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=30, context=CTX) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    return {}


# 1. Extract ALL 71 unique (symbol, ensembl_id) pairs
df_in = pd.read_csv(IN_CSV)
unique_genes = sorted(df_in["gene"].unique())
gene_pairs = []
for g in unique_genes:
    if "_ENSG" in g:
        sym, ens = g.rsplit("_", 1)
    else:
        sym, ens = g, ""
    gene_pairs.append((g, sym, ens))

print(f"[Druggability] Loaded {len(gene_pairs)} unique genes from {IN_CSV.name}")

# 2. Batch query OpenTargets Platform v4 (targets(ensemblIds: [...]))
#    Batching 20 genes per request is fast, polite, and clean.
OT_QUERY = """
query TargetsBatch($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    biotype
    targetClass { label }
    proteinIds { id source }
    tractability { label modality value }
    drugAndClinicalCandidates {
      count
      rows {
        drug {
          id
          name
          isApproved
        }
      }
    }
  }
}
"""

# Fallback query in case schema field names differ slightly across OT releases
OT_QUERY_FALLBACK = """
query TargetsBatchFallback($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    biotype
    targetClass { label }
    proteinIds { id source }
    tractability { label modality value }
    drugAndClinicalCandidates {
      count
      rows {
        drug {
          id
          name
        }
      }
    }
  }
}
"""

ot_records = {}
batch_size = 20
all_ens = [ens for _, _, ens in gene_pairs if ens]

use_fallback = False
for start in range(0, len(all_ens), batch_size):
    batch = all_ens[start : start + batch_size]
    q = OT_QUERY_FALLBACK if use_fallback else OT_QUERY
    res = post_gql(q, {"ids": batch})
    if "errors" in res and not use_fallback:
        print(f"  [OpenTargets] Switching to fallback schema: {res['errors'][0].get('message','')}")
        use_fallback = True
        res = post_gql(OT_QUERY_FALLBACK, {"ids": batch})
    if "errors" in res:
        print(f"  [OpenTargets] WARN batch {start}: {res['errors']}")
    for t in (res.get("data", {}).get("targets") or []):
        if t and t.get("id"):
            ot_records[t["id"]] = t
    time.sleep(0.3)

print(f"[Druggability] OpenTargets returned metadata for {len(ot_records)}/{len(all_ens)} Ensembl IDs")

# Parse OpenTargets broad-spectrum tractability + drugs for all 71 genes
# Modality codes in OpenTargets: SM (Small Molecule), AB (Antibody), PR (PROTAC), OC (Other Clinical)
# Per project design decision #4: broad-spectrum druggability across modalities (do not isolate CAR-T).
ot_rows = []
uniprot_map = {}

for raw_gene, sym, ens in gene_pairs:
    t = ot_records.get(ens, {})
    approved_sym = t.get("approvedSymbol") or sym
    biotype = t.get("biotype") or ""
    tclasses = [x.get("label") for x in (t.get("targetClass") or []) if x.get("label")]
    tracts = t.get("tractability") or []

    # Collect positive tractability flags across all modalities (broad-spectrum)
    def has_tract(labels, modalities=None):
        for tr in tracts:
            if not tr.get("value"):
                continue
            if tr.get("label") in labels:
                if modalities is None or tr.get("modality") in modalities:
                    return True
        return False

    tract_approved = has_tract({"Approved Drug"})
    tract_adv_clin = has_tract({"Advanced Clinical"})
    tract_phase1 = has_tract({"Phase 1 Clinical"})
    tract_sm_struct = has_tract({"Structure with Ligand"}, {"SM"})
    tract_sm_pocket = has_tract({"High-Quality Pocket", "Med-Quality Pocket"}, {"SM"})
    tract_sm_family = has_tract({"Druggable Family"}, {"SM"})
    tract_ab_accessible = has_tract(
        {"UniProt loc high conf", "GO CC high conf", "UniProt loc med conf", "UniProt SigP or TMHMM"},
        {"AB"},
    )
    tract_pr_lit = has_tract({"Literature", "UniProt Ubiquitination"}, {"PR"})

    # Broad-spectrum tractability summary
    pos_tracts = [f"{tr['modality']}:{tr['label']}" for tr in tracts if tr.get("value")]

    dacc = t.get("drugAndClinicalCandidates") or {}
    drug_count = int(dacc.get("count") or 0)
    rows_d = dacc.get("rows") or []
    drug_names = []
    approved_drug_names = []
    for r in rows_d:
        d = r.get("drug") or {}
        nm = d.get("name")
        if nm and nm not in drug_names:
            drug_names.append(nm)
        if d.get("isApproved") and nm and nm not in approved_drug_names:
            approved_drug_names.append(nm)

    # Extract reviewed SwissProt UniProt accessions for ChEMBL lookup
    pids = [
        p["id"]
        for p in (t.get("proteinIds") or [])
        if p.get("source") in ("uniprot_swissprot", "uniprot")
    ]
    if pids:
        uniprot_map[sym] = pids[0]

    # Broad-spectrum druggability indicator:
    #   has_drug = approved or any clinical candidate (SM/AB/PR/OC)
    #   druggable = druggable family OR structure with ligand OR high-quality pocket OR AB-accessible
    has_drug = 1.0 if (tract_approved or tract_adv_clin or tract_phase1 or drug_count > 0) else 0.0
    # Strict paper formula (exact match to §4.6: druggable family or ligand structure)
    druggable_strict = 1.0 if (tract_sm_family or tract_sm_struct or tract_sm_pocket) else 0.0
    # Broad-spectrum including antibody surface accessibility
    druggable_broad = 1.0 if (druggable_strict > 0 or tract_ab_accessible) else 0.0

    drugg_score_strict = 0.6 * has_drug + 0.4 * druggable_strict
    drugg_score_broad = 0.6 * has_drug + 0.4 * druggable_broad

    # Finer tiered score (0 to 1) for sensitivity / nuance:
    #   Approved drug: 1.0 | Advanced clinical: 0.85 | Phase 1: 0.70 |
    #   Structure w/ ligand or High-Q pocket: 0.45 | Druggable family / AB surface: 0.30 | None: 0.0
    if tract_approved or len(approved_drug_names) > 0:
        drugg_score_tiered = 1.0
    elif tract_adv_clin:
        drugg_score_tiered = 0.85
    elif tract_phase1 or drug_count > 0:
        drugg_score_tiered = 0.70
    elif tract_sm_struct or tract_sm_pocket:
        drugg_score_tiered = 0.45
    elif tract_sm_family or tract_ab_accessible:
        drugg_score_tiered = 0.30
    else:
        drugg_score_tiered = 0.0

    ot_rows.append(
        {
            "gene_raw": raw_gene,
            "gene": sym,
            "ensembl": ens,
            "approved_symbol": approved_sym,
            "biotype": biotype,
            "uniprot": pids[0] if pids else "",
            "target_class": "; ".join(tclasses),
            "tract_approved": tract_approved,
            "tract_adv_clinical": tract_adv_clin,
            "tract_phase1": tract_phase1,
            "tract_sm_struct_ligand": tract_sm_struct,
            "tract_sm_pocket": tract_sm_pocket,
            "tract_sm_family": tract_sm_family,
            "tract_ab_accessible": tract_ab_accessible,
            "tract_pr_supported": tract_pr_lit,
            "clinical_drug_count": drug_count,
            "approved_drug_count": len(approved_drug_names),
            "top_drugs": "; ".join(drug_names[:8]),
            "positive_tractability_buckets": "; ".join(pos_tracts),
            "drugg_score_strict": drugg_score_strict,
            "drugg_score_broad": drugg_score_broad,
            "drugg_score_tiered": drugg_score_tiered,
        }
    )

df_ot = pd.DataFrame(ot_rows)
ot_csv = OUT_DIR / "druggability_opentargets_all71.csv"
df_ot.to_csv(ot_csv, index=False)
print(f"[Druggability] Saved OpenTargets all-71 druggability -> {ot_csv}")

# 3. Query ChEMBL properly via /target.json (by UniProt accession) + /mechanism.json
print(f"[Druggability] Querying ChEMBL curated mechanisms for {len(uniprot_map)} protein-coding targets...")
chembl_rows = []
for row in ot_rows:
    sym = row["gene"]
    up = row["uniprot"]
    if not up:
        chembl_rows.append(
            {
                "gene": sym,
                "uniprot": "",
                "chembl_target_id": "",
                "n_mechanisms": 0,
                "n_unique_drugs": 0,
                "mechanism_examples": "",
            }
        )
        continue
    try:
        t_url = (
            f"{CHEMBL_BASE}/target.json?target_components__accession={urllib.parse.quote(up)}"
            f"&target_type=SINGLE%20PROTEIN&format=json&limit=5"
        )
        tj = get_json(t_url)
        targets = tj.get("targets") or []
        if not targets:
            chembl_rows.append(
                {
                    "gene": sym,
                    "uniprot": up,
                    "chembl_target_id": "",
                    "n_mechanisms": 0,
                    "n_unique_drugs": 0,
                    "mechanism_examples": "",
                }
            )
            continue
        tid = targets[0]["target_chembl_id"]
        m_url = f"{CHEMBL_BASE}/mechanism.json?target_chembl_id={urllib.parse.quote(tid)}&format=json&limit=200"
        mj = get_json(m_url)
        mechs = mj.get("mechanisms") or []
        mols = sorted({m.get("molecule_chembl_id") for m in mechs if m.get("molecule_chembl_id")})
        descs = sorted({m.get("mechanism_of_action") for m in mechs if m.get("mechanism_of_action")})
        chembl_rows.append(
            {
                "gene": sym,
                "uniprot": up,
                "chembl_target_id": tid,
                "n_mechanisms": len(mechs),
                "n_unique_drugs": len(mols),
                "mechanism_examples": "; ".join(descs[:4]),
            }
        )
    except Exception as exc:
        print(f"  [ChEMBL] WARN {sym} ({up}): {exc}")
        chembl_rows.append(
            {
                "gene": sym,
                "uniprot": up,
                "chembl_target_id": "",
                "n_mechanisms": -1,
                "n_unique_drugs": -1,
                "mechanism_examples": f"ERR:{exc}",
            }
        )
    time.sleep(0.15)

df_ch = pd.DataFrame(chembl_rows)
ch_csv = OUT_DIR / "druggability_chembl_mechanisms_all71.csv"
df_ch.to_csv(ch_csv, index=False)
print(f"[Druggability] Saved ChEMBL curated mechanisms -> {ch_csv}")

# Print diagnostic summary
print("\n=== Druggability Summary (All 71 Genes) ===")
print(f"Approved drug targets: {(df_ot['tract_approved']).sum()}")
print(f"Clinical candidates (count > 0): {(df_ot['clinical_drug_count'] > 0).sum()}")
print(f"Strict drugg_score > 0: {(df_ot['drugg_score_strict'] > 0).sum()}/71")
print(f"Broad  drugg_score > 0: {(df_ot['drugg_score_broad'] > 0).sum()}/71")
print(f"ChEMBL curated mechanisms > 0: {(df_ch['n_mechanisms'] > 0).sum()}/71")

print("\nGenes with clinical/approved drugs or strict druggability > 0:")
cols = ["gene", "biotype", "tract_approved", "clinical_drug_count", "tract_sm_struct_ligand",
        "tract_sm_family", "tract_ab_accessible", "drugg_score_strict", "drugg_score_broad", "top_drugs"]
sub = df_ot[(df_ot["drugg_score_strict"] > 0) | (df_ot["clinical_drug_count"] > 0)].sort_values(
    ["drugg_score_strict", "clinical_drug_count"], ascending=False
)
print(sub[cols].to_string(index=False))
print("\n[Druggability] DONE.")
