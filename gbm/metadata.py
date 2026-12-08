"""Sample metadata from the public GDC API.

File names alone don't say which patient a sample came from. Patient IDs are
needed so that cross-validation never puts samples of one patient in both the
training and the test fold. Barcodes also give the tissue source site (TSS)
and sequencing plate, which are checked as possible batch effects.

    python -m gbm.metadata          # writes metadata/samples.tsv

Only the public file names are sent to api.gdc.cancer.gov.
"""

from __future__ import annotations

import json
import urllib.request

import pandas as pd

from .config import METADATA_FILE
from .data import discover_samples

GDC_FILES_ENDPOINT = "https://api.gdc.cancer.gov/files"
FIELDS = [
    "file_id", "file_name",
    "cases.submitter_id",
    "cases.samples.submitter_id", "cases.samples.sample_type",
    "cases.samples.portions.analytes.aliquots.submitter_id",
    "cases.demographic.sex_at_birth",
    "cases.diagnoses.age_at_diagnosis",
]
COLUMNS = ["file_name", "file_id", "patient", "sample_barcode", "aliquot_barcode", "gdc_sample_type",
           "tss", "plate", "sex", "age_at_diagnosis_years"]


def _first(items, *keys):
    for item in items or []:
        cur = item
        for k in keys:
            cur = cur.get(k) if isinstance(cur, dict) else None
            if isinstance(cur, list):
                cur = cur[0] if cur else None
        if cur is not None:
            return cur
    return None


def fetch_gdc_metadata(file_names: list[str], timeout: int = 60) -> pd.DataFrame:
    rows = []
    for start in range(0, len(file_names), 200):
        chunk = file_names[start:start + 200]
        query = {"filters": {"op": "in", "content": {"field": "file_name", "value": chunk}},
                 "fields": ",".join(FIELDS), "format": "JSON", "size": str(len(chunk))}
        req = urllib.request.Request(GDC_FILES_ENDPOINT, data=json.dumps(query).encode(),
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            hits = json.load(resp)["data"]["hits"]
        for h in hits:
            case = (h.get("cases") or [{}])[0]
            sample = (case.get("samples") or [{}])[0]
            aliquot = _first(sample.get("portions"), "analytes", "aliquots", "submitter_id") or ""
            parts = aliquot.split("-")
            age_days = _first(case.get("diagnoses"), "age_at_diagnosis")
            rows.append({
                "file_name": h["file_name"], "file_id": h["file_id"],
                "patient": case.get("submitter_id"),
                "sample_barcode": sample.get("submitter_id"),
                "aliquot_barcode": aliquot,
                "gdc_sample_type": sample.get("sample_type"),
                "tss": parts[1] if len(parts) > 1 else None,
                "plate": parts[5] if len(parts) > 5 else None,
                "sex": (case.get("demographic") or {}).get("sex_at_birth"),
                "age_at_diagnosis_years": round(age_days / 365.25, 1) if age_days else None,
            })
    return pd.DataFrame(rows, columns=COLUMNS)


def load_metadata() -> pd.DataFrame | None:
    if not METADATA_FILE.exists():
        return None
    return pd.read_csv(METADATA_FILE, sep="\t", dtype={"tss": str, "plate": str})


def main() -> None:
    samples = discover_samples()
    print(f"Querying GDC for {len(samples)} files…")
    meta = fetch_gdc_metadata(samples["file_name"].tolist())
    METADATA_FILE.parent.mkdir(parents=True, exist_ok=True)
    meta.to_csv(METADATA_FILE, sep="\t", index=False)
    merged = samples.merge(meta, on="file_name", how="left")
    missing = merged["patient"].isna().sum()
    mismatch = (merged["gdc_sample_type"].notna() & (merged["gdc_sample_type"] != merged["group"])).sum()
    per_patient = merged.groupby("patient").size()
    print(f"Wrote {METADATA_FILE} ({len(meta)} rows)")
    print(f"  patients: {merged['patient'].nunique()}, with >1 sample: {(per_patient > 1).sum()}")
    print(f"  files without GDC match: {missing}; folder vs GDC sample-type mismatches: {mismatch}")


if __name__ == "__main__":
    main()
