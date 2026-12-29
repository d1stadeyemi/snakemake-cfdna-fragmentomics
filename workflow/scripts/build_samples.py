"""Write config/samples.tsv from the FinaleDB API. Run once: ./run.sh samples

The sheet is committed, so the pipeline itself never depends on the API. Uses
the standard library only.
"""
import csv
import json
import re
import sys
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API = "http://finaledb.research.cchmc.org/api/v1/seqrun"
S3 = "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org"
SHEET = Path(__file__).resolve().parents[2] / "config" / "samples.tsv"
COLUMNS = ("sample_id", "donor_id", "finaledb_id", "study", "condition", "cancer_type",
           "library_prep", "assembly", "file_format", "expected_fragments",
           "expected_fragments_hg19", "file_bytes", "source_url")

# Library chemistry as stated in the main text of Snyder et al. 2016, which
# does not mention IH03. The other samples of that study are shallow.
SNYDER = {"BH01": "double_stranded", "IH01": "double_stranded", "IH02": "single_stranded",
          "IH03": "unknown", "IC15": "single_stranded", "IC17": "single_stranded",
          "IC20": "single_stranded", "IC35": "single_stranded", "IC37": "single_stranded"}


def query(**params):
    url = f"{API}?{urllib.parse.urlencode({'limit': 2000, **params})}"
    with urllib.request.urlopen(url, timeout=300) as response:
        data = json.load(response)
    if data["total"] != len(data["results"]):
        sys.exit(f"{url}: got {len(data['results'])} of {data['total']} entries")
    return data["results"]


def remote_size(url):
    request = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(request, timeout=120) as response:
        return int(response.headers["Content-Length"])


def to_row(entry, study, library):
    sample, counts = entry["sample"], entry.get("fragNum") or {}
    keys = [a["key"] for a in entry["analysis"]["hg38"] if a["key"].endswith(".frag.tsv.bgz")]
    if len(keys) != 1 or not counts.get("hg38"):
        return None
    disease = sample["disease"].lower()
    healthy = disease == "healthy"
    return {
        "donor_id": re.sub(r"[^A-Za-z0-9_-]", "_", sample["name"]),
        "finaledb_id": f"EE{entry['id']}", "study": study,
        "condition": "healthy" if healthy else "cancer",
        "cancer_type": "none" if healthy else disease.removesuffix(" cancer").replace(" ", "_"),
        "library_prep": library, "assembly": "GRCh38", "file_format": "finaledb_frag",
        "expected_fragments": counts["hg38"], "expected_fragments_hg19": counts.get("hg19") or "NA",
        "source_url": f"{S3}/{keys[0]}",
    }


def main():
    # Publication 1 is Snyder et al. 2016 and 8 is Cristiano et al. 2019.
    # Some entries have no sample record, so their disease is unknown.
    first, second = query(publication=1), query(publication=8)
    anonymous = [f"EE{e['id']}" for e in first + second if not e.get("sample")]
    snyder = [e for e in first if e.get("sample") and e["sample"]["name"] in SNYDER]
    missing = set(SNYDER) - {e["sample"]["name"] for e in snyder}
    if missing:
        sys.exit(f"not found in FinaleDB: {sorted(missing)}")
    cristiano = [e for e in second
                 if e.get("sample") and e["sample"]["disease"] in ("Healthy", "Breast cancer")
                 and e["sample"]["tissue"] == "blood plasma" and e["assay"] == "WGS"]
    if not cristiano:
        sys.exit("no entries for Cristiano et al. 2019: has the API changed?")

    rows, skipped = [], []
    for entries, study in ((snyder, "snyder2016"), (cristiano, "cristiano2019")):
        for e in entries:
            library = SNYDER.get(e["sample"]["name"], "unknown") if study == "snyder2016" else "double_stranded"
            row = to_row(e, study, library)
            rows.append(row) if row else skipped.append(f"EE{e['id']}")

    # A donor sequenced twice keeps one donor_id but gets distinct sample_ids.
    repeats = Counter(r["donor_id"] for r in rows)
    for r in rows:
        r["sample_id"] = r["donor_id"] if repeats[r["donor_id"]] == 1 else f"{r['donor_id']}_{r['finaledb_id']}"
    with ThreadPoolExecutor(8) as pool:
        for r, size in zip(rows, pool.map(remote_size, [r["source_url"] for r in rows])):
            r["file_bytes"] = size
    rows.sort(key=lambda r: (r["study"] != "snyder2016", r["condition"] != "healthy", r["sample_id"]))

    with open(SHEET, "w", newline="") as fh:
        writer = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} samples to {SHEET}")
    for (study, cancer), n in sorted(Counter((r["study"], r["cancer_type"]) for r in rows).items()):
        print(f"  {study:14} {cancer:12} {n}")
    print(f"  total download {sum(r['file_bytes'] for r in rows) / 1e9:.1f} GB")
    print(f"  donors with more than one sample: {sum(n > 1 for n in repeats.values())}")
    print(f"  left out (no sample record): {len(anonymous)} {anonymous[:10]}")
    print(f"  skipped (no single GRCh38 fragment file or count): {len(skipped)} {skipped[:10]}")


if __name__ == "__main__":
    main()
