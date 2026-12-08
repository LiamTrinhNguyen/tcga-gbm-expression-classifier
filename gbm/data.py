"""Find, read and cache the GDC STAR gene-count files.

Each file gives, per gene, raw counts and TPM, plus four STAR summary rows
(N_unmapped, N_multimapping, N_noFeature, N_ambiguous) used for sequencing QC.
Only protein-coding genes are kept. Parsed files are cached with their SHA-256 so
results can be tied to exact input bytes.
"""

from __future__ import annotations

import hashlib
import io
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

from .config import CACHE_DIR, DATA_DIR, Config

FILE_SUFFIX = ".rna_seq.augmented_star_gene_counts.tsv"
CACHE_FILE = CACHE_DIR / "parsed_files.pkl"
CACHE_VERSION = 2


def discover_samples(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """One row per TSV file: sample_id (file UUID), group (folder name), file_name, path, size, mtime."""
    rows = []
    if data_dir.exists():
        for group_dir in sorted(p for p in data_dir.iterdir() if p.is_dir()):
            for path in sorted(group_dir.glob(f"*{FILE_SUFFIX}")):
                st = path.stat()
                rows.append({"sample_id": path.name.removesuffix(FILE_SUFFIX), "group": group_dir.name,
                             "file_name": path.name, "path": str(path), "size": st.st_size, "mtime": st.st_mtime})
    return pd.DataFrame(rows, columns=["sample_id", "group", "file_name", "path", "size", "mtime"])


def dataset_signature(samples: pd.DataFrame) -> str:
    """Changes when a file is added, removed or rewritten (used by the dashboard's watcher)."""
    h = hashlib.sha1()
    for row in zip(samples["path"], samples["size"], samples["mtime"]):
        h.update(repr(row).encode())
    return h.hexdigest()[:16]


def parse_file(path: str | Path, cfg: Config) -> dict:
    raw = Path(path).read_bytes()
    df = pd.read_csv(io.BytesIO(raw), sep="\t", comment="#",
                     usecols=["gene_id", "gene_name", "gene_type", cfg.count_column, cfg.value_column])
    is_star = df["gene_id"].str.startswith("N_")
    star = df[is_star].set_index("gene_id")[cfg.count_column]
    genes = df[~is_star]
    assigned = float(genes[cfg.count_column].sum())
    total = assigned + float(star.sum())
    pc = genes[genes["gene_type"] == "protein_coding"]
    return {
        "sha256": hashlib.sha256(raw).hexdigest(),
        "gene_ids": pc["gene_id"].to_numpy(),
        "gene_names": pc["gene_name"].to_numpy(),
        "tpm": pc[cfg.value_column].to_numpy(np.float32),
        "counts": pc[cfg.count_column].to_numpy(np.int64),
        "qc": {
            "total_reads": total,
            "assigned_reads": assigned,
            "assigned_fraction": assigned / total if total else 0.0,
            "unmapped_fraction": float(star.get("N_unmapped", 0)) / total if total else 0.0,
            "multimapping_fraction": float(star.get("N_multimapping", 0)) / total if total else 0.0,
            "no_feature_fraction": float(star.get("N_noFeature", 0)) / total if total else 0.0,
            "genes_detected": int((pc[cfg.count_column] >= 10).sum()),
        },
    }


def load_expression(samples: pd.DataFrame, cfg: Config, emit, use_cache: bool = True):
    """Return tpm, counts (samples x protein-coding genes), gene names, per-file QC and SHA-256."""
    cache = {"version": CACHE_VERSION, "genes": None, "names": None, "files": {}}
    if use_cache and CACHE_FILE.exists():
        try:
            with open(CACHE_FILE, "rb") as fh:
                loaded = pickle.load(fh)
            if loaded.get("version") == CACHE_VERSION:
                cache = loaded
        except Exception:
            pass

    tpm, counts, qc, sha = {}, {}, {}, {}
    n = len(samples)
    for i, row in enumerate(samples.itertuples(index=False), start=1):
        key = (row.size, row.mtime)
        hit = cache["files"].get(row.path)
        if hit is not None and hit["key"] == key:
            parsed, source = hit, "cache"
        else:
            parsed = parse_file(row.path, cfg)
            if cache["genes"] is None:
                cache["genes"], cache["names"] = parsed["gene_ids"], parsed["gene_names"]
            if not np.array_equal(parsed["gene_ids"], cache["genes"]):
                raise ValueError(f"{row.file_name}: gene list differs from the other files (different GENCODE version?)")
            parsed = {"key": key, "sha256": parsed["sha256"], "tpm": parsed["tpm"],
                      "counts": parsed["counts"], "qc": parsed["qc"]}
            cache["files"][row.path] = parsed
            source = "disk"
        tpm[row.sample_id], counts[row.sample_id] = parsed["tpm"], parsed["counts"]
        qc[row.sample_id], sha[row.sample_id] = parsed["qc"], parsed["sha256"]
        emit("progress", stage="load", done=i, total=n, message=f"{row.group}: {row.sample_id[:8]} ({source})")

    if not tpm:
        raise RuntimeError(f"No '*{FILE_SUFFIX}' files found under {DATA_DIR}")

    live = set(samples["path"])
    cache["files"] = {k: v for k, v in cache["files"].items() if k in live}
    CACHE_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(CACHE_FILE, "wb") as fh:
        pickle.dump(cache, fh)

    genes = cache["genes"]
    return (pd.DataFrame(tpm, index=genes).T,
            pd.DataFrame(counts, index=genes).T,
            pd.Series(cache["names"], index=genes, name="gene_name"),
            pd.DataFrame(qc).T,
            pd.Series(sha, name="sha256"))
