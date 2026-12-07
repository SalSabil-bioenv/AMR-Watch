#!/usr/bin/env python3
import io
import time
import xml.etree.ElementTree as ET
import requests
import pandas as pd

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
QUERY = '"Klebsiella pneumoniae"[Organism] AND antibiogram[filter]'

# Sample across multiple submission epochs to avoid a single MDR BioProject
bs_uids = []
for offset in [0, 1500, 4000, 8000]:
    r = requests.get(
        f"{BASE}/esearch.fcgi",
        params={"db": "biosample", "term": QUERY, "retstart": offset, "retmax": 100, "retmode": "json"},
        timeout=30,
    ).json()
    bs_uids.extend(r["esearchresult"]["idlist"])
    time.sleep(0.35)

bs_uids = list(dict.fromkeys(bs_uids))
print(f"[1] BioSample UIDs sampled across epochs: {len(bs_uids)}")

# Parse BioSample XML in batches of 100
low_res = []
for i in range(0, len(bs_uids), 100):
    xml_text = requests.post(
        f"{BASE}/efetch.fcgi",
        data={"db": "biosample", "id": ",".join(bs_uids[i:i+100]), "retmode": "xml"},
        timeout=60,
    ).text
    root = ET.fromstring(xml_text)
    for bs in root.findall(".//BioSample"):
        acc = bs.attrib.get("accession", "")
        uid = bs.attrib.get("id", "")
        attrs = {
            (a.attrib.get("harmonized_name") or a.attrib.get("attribute_name", "")): (a.text or "").strip()
            for a in bs.findall(".//Attribute")
        }
        r_drugs, s_drugs = set(), set()
        for tbl in bs.findall(".//Table"):
            for row in tbl.findall(".//Body/Row"):
                cells = [(c.text or "").strip().lower() for c in row.findall("Cell")]
                if len(cells) >= 2:
                    if "resistant" in cells[1] or cells[1] == "r":
                        r_drugs.add(cells[0])
                    elif "susceptible" in cells[1] or cells[1] == "s":
                        s_drugs.add(cells[0])

        # Wild-type K. pneumoniae is intrinsically ampicillin-resistant (chromosomal blaSHV)
        if len(r_drugs) <= 3 and len(s_drugs) >= 8:
            low_res.append({
                "uid": uid,
                "BioSample": acc,
                "country": attrs.get("geo_loc_name", "NA").split(":")[0],
                "source": attrs.get("isolation_source", "NA"),
                "year": attrs.get("collection_date", "NA")[:4],
                "R_drugs": len(r_drugs),
                "S_drugs": len(s_drugs),
                "R_list": ",".join(sorted(r_drugs)) or "none",
            })
    time.sleep(0.35)

meta_df = pd.DataFrame(low_res)
print(f"[2] Low-resistance BioSamples (R<=3, S>=8): {len(meta_df)}")
if meta_df.empty:
    raise SystemExit("No low-resistance BioSamples found in sampled windows.")

# Link BioSample UIDs -> SRA UIDs via elink
link_json = requests.post(
    f"{BASE}/elink.fcgi",
    data={"dbfrom": "biosample", "db": "sra", "id": ",".join(meta_df["uid"].tolist()[:80]), "retmode": "json"},
    timeout=45,
).json()

sra_uids = []
for ls in link_json.get("linksets", []):
    for db in ls.get("linksetdbs", []):
        if db.get("linkname") == "biosample_sra":
            sra_uids.extend(db.get("links", []))

print(f"[3] Linked SRA UIDs: {len(sra_uids)}")
if not sra_uids:
    raise SystemExit("No linked SRA runs found.")

# Fetch SRA RunInfo and apply hardware-safe filters
r = requests.post(
    f"{BASE}/efetch.fcgi",
    data={"db": "sra", "id": ",".join(sra_uids[:150]), "rettype": "runinfo", "retmode": "text"},
    timeout=60,
)
r.raise_for_status()
sra = pd.read_csv(io.StringIO(r.text))
sra["size_MB"] = pd.to_numeric(sra["size_MB"], errors="coerce")
sra["avgLength"] = pd.to_numeric(sra["avgLength"], errors="coerce")

compact = sra[
    (sra["Platform"] == "ILLUMINA")
    & (sra["LibraryLayout"] == "PAIRED")
    & (sra["LibraryStrategy"] == "WGS")
    & (sra["size_MB"].between(50, 350))
    & (sra["avgLength"] >= 200)
].drop_duplicates(subset=["BioSample"])

out = compact[["Run", "BioSample", "BioProject", "size_MB", "avgLength"]].merge(
    meta_df.drop(columns=["uid"]), on="BioSample", how="inner"
).sort_values(["R_drugs", "size_MB"])

print(f"[4] Hardware-safe paired-end Illumina candidates: {len(out)}\n")
print(out.head(15).to_string(index=False))
out.to_csv("results/low_res_candidates.tsv", sep="\t", index=False)
