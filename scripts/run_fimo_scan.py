"""
FIMO-based motif scanning against JASPAR matrices.

Deterministic pipeline: sequence → FIMO scan → p-value filter → same-family
deduplication → sorted motif hit table. No motif hits are invented; every
hit traces back to a JASPAR PWM and a statistical threshold.

Example CLI usage:

  # Scan a CSV of sequences
  python scripts/run_fimo_scan.py \\
      --sequences-file input.csv \\
      --meme-file ./jaspar_matrices/jaspar2026_vertebrates.meme \\
      --transfac-file ./jaspar_matrices/jaspar2026_vertebrates.transfac \\
      --output-file motif_hits.json

  # Scan a single sequence directly
  python scripts/run_fimo_scan.py \\
      --sequence GCTAGGCAGTGCAGCTGTCAG... \\
      --meme-file ./jaspar_matrices/jaspar2026_vertebrates.meme \\
      --output-file motif_hits.json

  # Scan a FASTA file with custom threshold
  python scripts/run_fimo_scan.py \\
      --sequences-file seqs.fa \\
      --meme-file data.meme --transfac-file data.transfac \\
      --pvalue-threshold 1e-4 --output-file hits.json

  # Self-check (no pymemesuite needed — validates I/O formats only)
  python scripts/run_fimo_scan.py --selfcheck
"""

import argparse
import json
import os
import re
import sys
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

try:
    from tqdm import tqdm
except ImportError:
    def tqdm(it, **kw):
        return it

try:
    from pymemesuite.common import MotifFile, Sequence
    from pymemesuite.fimo import FIMO

    PYMEMESUITE_AVAILABLE = True
except ImportError:
    PYMEMESUITE_AVAILABLE = False


@dataclass
class MotifHit:
    """A single motif hit record with TF metadata."""
    matrix_id: str
    name: str
    tf_family: str
    tf_class: str
    start: int
    end: int
    strand: str
    score: float
    pvalue: float

    @property
    def family_key(self) -> str:
        return re.sub(r"\d+", "", self.name.split(".")[0]) or self.name

    def overlaps(self, other: "MotifHit", window: int = 10) -> bool:
        return not (self.end + window < other.start or self.start > other.end + window)


# ---------------------------------------------------------------------------
# TRANSFAC metadata parser
# ---------------------------------------------------------------------------

def parse_transfac(path: str) -> Dict[str, dict]:
    """
    Parse a JASPAR TRANSFAC file into {matrix_id: {name, tf_family, tf_class}}.

    If path is None, returns an empty dict (TF metadata will fall back to
    MEME header names / 'Unknown').
    """
    if path is None or not os.path.isfile(path):
        return {}

    info: Dict[str, dict] = {}
    cur: dict = {}

    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("AC"):
                cur = {"matrix_id": line.split()[1]}
            elif line.startswith("ID"):
                parts = line.split()
                if len(parts) >= 2:
                    full_id = parts[1]
                    cur["name"] = full_id.split(".")[-1] if "." in full_id else full_id
            elif line.startswith("CC tf_family:"):
                cur["tf_family"] = line.replace("CC tf_family:", "").strip()
            elif line.startswith("CC tf_class:"):
                cur["tf_class"] = line.replace("CC tf_class:", "").strip()
            elif line == "//":
                if "matrix_id" in cur:
                    mid = cur["matrix_id"]
                    info[mid] = {
                        "name": cur.get("name", mid),
                        "tf_family": cur.get("tf_family", "Unknown"),
                        "tf_class": cur.get("tf_class", "Unknown"),
                    }
                cur = {}
    return info


# ---------------------------------------------------------------------------
# Input loaders
# ---------------------------------------------------------------------------

def load_sequences_csv(path: str) -> List[dict]:
    """Load sequences from CSV. Auto-detects column names."""
    df = pd.read_csv(path)
    col_map = {}
    for c in df.columns:
        cl = c.lower()
        if cl in ("seq_id", "seqid", "id", "name"):
            col_map["seq_id"] = c
        elif cl in ("sequence", "seq", "dna"):
            col_map["sequence"] = c

    if "sequence" not in col_map:
        raise ValueError(
            f"Cannot find a sequence column in {path}. "
            f"Columns: {list(df.columns)}. "
            f"Expected one of: sequence, seq, dna"
        )

    records = []
    for i, row in df.iterrows():
        sid = str(row[col_map["seq_id"]]) if "seq_id" in col_map else str(i)
        records.append({"seq_id": sid, "sequence": str(row[col_map["sequence"]]).upper()})
    return records


def load_sequences_fasta(path: str) -> List[dict]:
    """Load sequences from FASTA format."""
    records = []
    sid, seq_parts = None, []

    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if sid is not None:
                    records.append({"seq_id": sid, "sequence": "".join(seq_parts).upper()})
                sid = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)

    if sid is not None:
        records.append({"seq_id": sid, "sequence": "".join(seq_parts).upper()})
    return records


def load_sequences(path: str) -> List[dict]:
    """Auto-detect format (FASTA or CSV) and load sequences."""
    ext = Path(path).suffix.lower()
    if ext in (".fa", ".fasta", ".fna"):
        return load_sequences_fasta(path)
    return load_sequences_csv(path)


def make_single_sequence_record(seq_str: str, seq_id: str = "cli_seq_0") -> List[dict]:
    """Wrap a single CLI-provided sequence string into a record list."""
    return [{"seq_id": seq_id, "sequence": seq_str.upper().strip()}]


# ---------------------------------------------------------------------------
# FIMO scanning
# ---------------------------------------------------------------------------

def read_meme(meme_file: str):
    """Read motifs and background from a MEME-format file."""
    motifs = []
    mf = MotifFile(meme_file)
    while True:
        m = mf.read()
        if m is None:
            break
        motifs.append(m)
    return motifs, mf.background


def fimo_scan(
    sequences: List[dict],
    meme_file: str,
    threshold: float = 0.001,
) -> pd.DataFrame:
    """Run FIMO on all sequences, return raw hit dataframe."""
    if not PYMEMESUITE_AVAILABLE:
        raise RuntimeError(
            "pymemesuite is required for FIMO scanning. "
            "Install with: pip install pymemesuite"
        )

    motifs, bg = read_meme(meme_file)
    print(f"Loaded {len(motifs)} motifs from {meme_file}")

    seq_objects = [
        Sequence(rec["sequence"], name=rec["seq_id"].encode())
        for rec in sequences
    ]

    d: Dict[str, list] = defaultdict(list)
    fimo = FIMO(both_strands=True, threshold=threshold)

    for motif in tqdm(motifs, desc="FIMO scan"):
        matches = fimo.score_motif(motif, seq_objects, bg).matched_elements
        for m in matches:
            d["matrix_id"].append(motif.name.decode())
            d["seq_id"].append(m.source.accession.decode())
            d["strand"].append(m.strand)
            d["score"].append(float(m.score))
            d["pvalue"].append(float(m.pvalue))
            d["qvalue"].append(float(m.qvalue))
            if m.strand == "-":
                d["start"].append(int(m.stop))
                d["end"].append(int(m.start))
            else:
                d["start"].append(int(m.start))
                d["end"].append(int(m.stop))

    return pd.DataFrame(d)


# ---------------------------------------------------------------------------
# Filtering & deduplication
# ---------------------------------------------------------------------------

def filter_and_deduplicate(
    hits_df: pd.DataFrame,
    motif_info: Dict[str, dict],
    seq_id: str,
    pvalue_threshold: float = 5e-5,
    overlap_window: int = 10,
    max_motifs: int = 15,
) -> List[MotifHit]:
    """
    Filter by p-value, annotate with TF metadata, deduplicate overlapping
    same-family hits (keep highest score), and cap at max_motifs.
    """
    sub = hits_df[hits_df["seq_id"] == seq_id].copy()
    if sub.empty:
        return []

    sub = sub[sub["pvalue"] < pvalue_threshold]
    if sub.empty:
        return []

    parsed: List[MotifHit] = []
    for _, row in sub.iterrows():
        mid_base = row["matrix_id"].rsplit(".", 1)[0]
        meta = motif_info.get(mid_base, {
            "name": mid_base.split(".")[-1],
            "tf_family": "Unknown",
            "tf_class": "Unknown",
        })
        parsed.append(MotifHit(
            matrix_id=mid_base,
            name=meta["name"],
            tf_family=meta["tf_family"],
            tf_class=meta["tf_class"],
            start=int(row["start"]),
            end=int(row["end"]),
            strand=row["strand"],
            score=float(row["score"]),
            pvalue=float(row["pvalue"]),
        ))

    parsed.sort(key=lambda h: h.start)

    deduped: List[MotifHit] = []
    skip = set()
    for i, hit in enumerate(parsed):
        if i in skip:
            continue
        cluster = [hit]
        for j in range(i + 1, len(parsed)):
            if j in skip:
                continue
            other = parsed[j]
            if hit.overlaps(other, overlap_window) and hit.family_key == other.family_key:
                cluster.append(other)
                skip.add(j)
        deduped.append(max(cluster, key=lambda h: h.score))

    deduped.sort(key=lambda h: h.score, reverse=True)
    return deduped[:max_motifs]


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def run_fimo_scan(
    sequences: List[dict],
    meme_file: str,
    transfac_file: str = None,
    output_file: str = "./motif_hits.json",
    pvalue_threshold: float = 5e-5,
) -> dict:
    """
    Full pipeline: sequences → FIMO scan → filter → deduplicate → save.

    Returns a dict mapping seq_id to a record with motif_hits list.
    """
    print(f"Input: {len(sequences)} sequences")

    motif_info = parse_transfac(transfac_file)
    if motif_info:
        print(f"Parsed {len(motif_info)} motif metadata entries from {transfac_file}")
    else:
        print("No TRANSFAC metadata — TF family info will show as 'Unknown'")

    raw_hits = fimo_scan(sequences, meme_file, threshold=max(pvalue_threshold * 20, 0.001))
    print(f"Raw FIMO hits: {len(raw_hits)}")

    results = {}
    for rec in sequences:
        sid = rec["seq_id"]
        hits = filter_and_deduplicate(
            raw_hits, motif_info, sid,
            pvalue_threshold=pvalue_threshold,
        )
        results[sid] = {
            "seq_id": sid,
            "sequence": rec["sequence"],
            "motif_hits": [asdict(h) for h in hits],
            "motif_count": len(hits),
        }

    os.makedirs(os.path.dirname(os.path.abspath(output_file)) or ".", exist_ok=True)
    with open(output_file, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {len(results)} sequence records to {output_file}")

    return results


# ---------------------------------------------------------------------------
# Self-check (no pymemesuite needed)
# ---------------------------------------------------------------------------

def selfcheck() -> bool:
    """
    Validate I/O format logic with a synthetic example.
    Tests CSV/FASTA loading, filtering, and dedup on a mock dataframe.
    """
    import tempfile

    print("=== selfcheck: run_fimo_scan.py ===")
    ok = True

    # 1. CSV loader
    csv_content = "seq_id,sequence\ntest_0,ATGCGATCGATCG\ntest_1,GCTAGCTAGCTAGC\n"
    with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
        f.write(csv_content)
        csv_path = f.name
    try:
        recs = load_sequences_csv(csv_path)
        assert len(recs) == 2, f"Expected 2 records, got {len(recs)}"
        assert recs[0]["seq_id"] == "test_0"
        print("  ✓ CSV loader: 2 records loaded")
    except Exception as e:
        print(f"  ✗ CSV loader: {e}")
        ok = False
    finally:
        os.unlink(csv_path)

    # 2. FASTA loader
    fasta_content = ">seq_a\nATGCGATCGATCG\n>seq_b\nGCTAGCTAGCTA\n"
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as f:
        f.write(fasta_content)
        fasta_path = f.name
    try:
        recs = load_sequences_fasta(fasta_path)
        assert len(recs) == 2
        assert recs[1]["seq_id"] == "seq_b"
        print("  ✓ FASTA loader: 2 records loaded")
    except Exception as e:
        print(f"  ✗ FASTA loader: {e}")
        ok = False
    finally:
        os.unlink(fasta_path)

    # 3. Single-sequence wrapper
    recs = make_single_sequence_record("ATGCATGC")
    assert len(recs) == 1 and recs[0]["sequence"] == "ATGCATGC"
    print("  ✓ Single-sequence wrapper")

    # 4. Filter/dedup on mock data
    mock_df = pd.DataFrame({
        "seq_id": ["s0", "s0", "s0"],
        "matrix_id": ["MA0035.1", "MA0036.1", "MA0035.2"],
        "strand": ["+", "-", "+"],
        "score": [14.0, 10.0, 12.0],
        "pvalue": [1e-6, 2e-5, 3e-6],
        "start": [10, 50, 12],
        "end": [20, 60, 22],
    })
    mock_info = {
        "MA0035": {"name": "GATA1", "tf_family": "GATA", "tf_class": "C4 ZF"},
        "MA0036": {"name": "GATA2", "tf_family": "GATA", "tf_class": "C4 ZF"},
    }
    deduped = filter_and_deduplicate(mock_df, mock_info, "s0", pvalue_threshold=5e-5)
    assert len(deduped) >= 1, f"Expected >=1 deduplicated hits, got {len(deduped)}"
    assert deduped[0].name == "GATA1" and deduped[0].score == 14.0, "Highest score GATA should win"
    print(f"  ✓ Filter/dedup: {len(deduped)} hits after dedup (GATA1 wins overlap)")

    # 5. pymemesuite availability
    if PYMEMESUITE_AVAILABLE:
        print("  ✓ pymemesuite: available")
    else:
        print("  ⚠ pymemesuite: NOT installed (FIMO scan will fail; lite mode still works)")

    print(f"=== selfcheck: {'PASS' if ok else 'FAIL'} ===")
    return ok


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Run FIMO motif scanning against JASPAR matrices.",
        epilog=(
            "Examples:\n"
            "  %(prog)s --sequences-file input.csv --meme-file data.meme --transfac-file data.transfac\n"
            "  %(prog)s --sequence ATGCGATCGATCG... --meme-file data.meme\n"
            "  %(prog)s --selfcheck\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    input_group = parser.add_mutually_exclusive_group()
    input_group.add_argument(
        "--sequences-file",
        help="Input CSV (columns: seq_id, sequence) or FASTA file",
    )
    input_group.add_argument(
        "--sequence",
        help="A single DNA sequence string (for quick analysis)",
    )
    input_group.add_argument(
        "--selfcheck", action="store_true",
        help="Run self-check (no external files needed) and exit",
    )
    parser.add_argument("--meme-file", help="JASPAR MEME motif file")
    parser.add_argument("--transfac-file", default=None, help="JASPAR TRANSFAC metadata file (optional)")
    parser.add_argument("--output-file", default="./motif_hits.json", help="Output JSON path")
    parser.add_argument("--pvalue-threshold", type=float, default=5e-5, help="P-value cutoff (default: 5e-5)")
    parser.add_argument("--seq-id", default="cli_seq_0", help="Seq ID for --sequence mode (default: cli_seq_0)")
    args = parser.parse_args()

    if args.selfcheck:
        ok = selfcheck()
        sys.exit(0 if ok else 1)

    if args.sequences_file:
        sequences = load_sequences(args.sequences_file)
    elif args.sequence:
        sequences = make_single_sequence_record(args.sequence, seq_id=args.seq_id)
    else:
        parser.error("One of --sequences-file, --sequence, or --selfcheck is required")

    if not args.meme_file:
        parser.error("--meme-file is required for scanning")

    run_fimo_scan(
        sequences=sequences,
        meme_file=args.meme_file,
        transfac_file=args.transfac_file,
        output_file=args.output_file,
        pvalue_threshold=args.pvalue_threshold,
    )


if __name__ == "__main__":
    main()
