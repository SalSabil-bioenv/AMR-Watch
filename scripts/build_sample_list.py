#!/usr/bin/env python3
import io, os, time
import xml.etree.ElementTree as ET
import requests, pandas as pd

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
QUERY = '"Klebsiella pneumoniae"[Organism] AND antibiogram[filter]'

# 1. Load already-verified low-resistance hits
low_df = pd.read_csv("results/low_res_candidates.tsv", sep="\t")
known_bs = set(low_df["BioSample"])

# 2. Query exact index size and sweep valid mid-range windows
meta_count = int(requests.get(
    f"{BASE}/esearch.fcgi",
    params={"db": "biosample", "term": QUERY, "retmax": 0, "retmode": "json"},
    timeout=30,
).json()["esearchresult"]["count"])
print(f"Total K. pneumoniae antibiogram BioSamples: {meta_count}")

offsets = [o for o in [250, 550, 850, 1150] if o < meta_count]
bs_uids = []
for off in offsets:
    r = requests.get(
        f"{BASE}/esearch.fcgi",
        params={"db": "biosample", "term": QUERY, "retstart": off, "retmax": 100, "retmode": "json"},
        timeout=30,
    ).json()
    bs_uids.extend(r["esearchresult"]["idlist"])
    time.sleep(0.35)

extra_rows = []
for i in range(0, len(bs_uids), 100):
    xml_text = requests.post(
        f"{BASE}/efetch.fcgi",
        data={"db": "biosample", "id": ",".join(bs_uids[i:i+100]), "retmode": "xml"},
        timeout=60,
    ).text
    root = ET.fromstring(xml_text)
    for bs in root.findall(".//BioSample"):
        acc = bs.attrib.get("accession", "")
        if acc in known_bs:
            continue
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
        if len(r_drugs) <= 3 and len(s_drugs) >= 8:
            extra_rows.append({
                "uid": bs.attrib.get("id", ""),
                "BioSample": acc,
                "country": attrs.get("geo_loc_name", "NA").split(":")[0],
                "source": attrs.get("isolation_source", "NA"),
                "year": attrs.get("collection_date", "NA")[:4],
                "R_drugs": len(r_drugs),
                "S_drugs": len(s_drugs),
                "R_list": ",".join(sorted(r_drugs)) or "none",
            })
    time.sleep(0.35)

if extra_rows:
    edf = pd.DataFrame(extra_rows)
    link_json = requests.post(
        f"{BASE}/elink.fcgi",
        data={"dbfrom": "biosample", "db": "sra", "id": ",".join(edf["uid"].tolist()[:60]), "retmode": "json"},
        timeout=45,
    ).json()
    sra_uids = [
        uid for ls in link_json.get("linksets", [])
        for db in ls.get("linksetdbs", [])
        if db.get("linkname") == "biosample_sra"
        for uid in db.get("links", [])
    ]
    if sra_uids:
        r = requests.post(
            f"{BASE}/efetch.fcgi",
            data={"db": "sra", "id": ",".join(sra_uids[:100]), "rettype": "runinfo", "retmode": "text"},
            timeout=60,
        )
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
        merged = compact[["Run", "BioSample", "BioProject", "size_MB", "avgLength"]].merge(
            edf.drop(columns=["uid"]), on="BioSample", how="inner"
        )
        low_df = pd.concat([low_df, merged], ignore_index=True).drop_duplicates(subset=["Run"])

low_df = low_df.sort_values(["R_drugs", "size_MB"]).head(4).copy()
low_df["resistance_phenotype"] = low_df["R_drugs"].apply(
    lambda x: "susceptible" if int(x) <= 1 else "non-MDR"
)

# 3. Geographically diverse verified MDR/CRKP pool (PRJNA1322038)
mdr_pool = pd.DataFrame([
    {"Run": "SRR35795936", "source": "hospital", "country": "Egypt",   "year": 2022, "resistance_phenotype": "carbapenem-resistant", "size_MB": 123},
    {"Run": "SRR35795654", "source": "hospital", "country": "Ukraine", "year": 2019, "resistance_phenotype": "carbapenem-resistant", "size_MB": 193},
    {"Run": "SRR35795653", "source": "hospital", "country": "Brazil",  "year": 2019, "resistance_phenotype": "MDR",                  "size_MB": 204},
    {"Run": "SRR35795659", "source": "hospital", "country": "Georgia", "year": 2019, "resistance_phenotype": "MDR",                  "size_MB": 215},
    {"Run": "SRR35795655", "source": "hospital", "country": "Serbia",  "year": 2019, "resistance_phenotype": "carbapenem-resistant", "size_MB": 219},
    {"Run": "SRR35795921", "source": "hospital", "country": "Zambia",  "year": 2022, "resistance_phenotype": "MDR",                  "size_MB": 220},
    {"Run": "SRR35795662", "source": "hospital", "country": "Ecuador", "year": 2019, "resistance_phenotype": "carbapenem-resistant", "size_MB": 232},
    {"Run": "SRR35795931", "source": "hospital", "country": "Nigeria", "year": 2022, "resistance_phenotype": "carbapenem-resistant", "size_MB": 321},
])

n_mdr = 10 - len(low_df)
cohort = pd.concat([
    low_df[["Run", "source", "country", "year", "resistance_phenotype", "size_MB"]],
    mdr_pool.head(n_mdr),
], ignore_index=True)

cohort.insert(1, "isolate_id", [f"KP{i:02d}" for i in range(1, len(cohort) + 1)])
cohort = cohort.rename(columns={"Run": "SRR_accession"})

os.makedirs("data/metadata", exist_ok=True)
cohort.drop(columns=["size_MB"]).to_csv("data/metadata/sample_list.tsv", sep="\t", index=False)

print(f"\n=== Finalized Cohort ({len(low_df)} Non-MDR/Susceptible vs {n_mdr} MDR/CRKP) ===")
print(cohort.to_string(index=False))
print(f"\nTotal raw SRA footprint: {cohort['size_MB'].sum()} MB ({cohort['size_MB'].sum()/1024:.2f} GB)")
print("Saved: data/metadata/sample_list.tsv")
