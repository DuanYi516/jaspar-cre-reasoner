"""
Build a Regulatory Context Card (RCC) from motif hits + sequence.

RCC(S, c) = [M(S), G(S), T(S), c, S]
  M(S) — motif evidence table (from FIMO)
  G(S) — sequence statistics (GC content, length, CpG observed/expected)
  T(S) — grammar heuristics (co-occurrence, clustering, spacing, composites)
  c    — experimental context (cell type, assay)
  S    — raw DNA sequence

All fields are computed deterministically. Grammar heuristics are rule-based
and explicitly inspectable — they do not claim causal status.

Example CLI usage:

  # Full mode: from run_fimo_scan.py output
  python scripts/build_rcc.py \\
      --motif-hits-file motif_hits.json \\
      --cell-type K562 \\
      --output-file rcc_output.json

  # Lite mode: from a user-provided lite-input JSON
  python scripts/build_rcc.py \\
      --motif-hits-file lite_input.json \\
      --lite \\
      --cell-type K562 \\
      --output-file rcc_output.json

  # Self-check
  python scripts/build_rcc.py --selfcheck
"""

import argparse
import json
import os
import sys
from collections import Counter, defaultdict
from typing import Any, Dict, List, Tuple


# ---------------------------------------------------------------------------
# Cell-type biological priors (used for grammar heuristic evaluation)
# ---------------------------------------------------------------------------

CELL_TYPE_PRIORS = {
    "K562": {
        "lineage": "Erythroid/Megakaryocytic (CML)",
        "key_drivers": ["GATA1", "TAL1", "KLF1", "FLI1", "RUNX1"],
        "synergistic_pairs": [
            {"tf_a": "GATA1", "tf_b": "TAL1", "spacing_range": (9, 40),
             "description": "TAL1 E-box upstream of GATA motif, recruits LDB1/LMO2"},
            {"tf_a": "GATA1", "tf_b": "KLF1", "spacing_range": (5, 50),
             "description": "Cooperative erythroid enhancer activation"},
        ],
        "driver_families": ["GATA", "bHLH", "Krueppel-like", "ETS", "Runt"],
    },
    "HepG2": {
        "lineage": "Hepatocellular carcinoma",
        "key_drivers": ["HNF4A", "FOXA1", "FOXA2", "CEBPA", "HNF1A", "ONECUT1"],
        "synergistic_pairs": [
            {"tf_a": "FOXA1", "tf_b": "HNF4A", "spacing_range": (5, 60),
             "description": "FOXA pioneers chromatin, HNF4A binds adjacent"},
            {"tf_a": "CEBPA", "tf_b": "HNF4A", "spacing_range": (5, 50),
             "description": "Cross-family synergy for liver enhancers"},
        ],
        "driver_families": ["Forkhead", "Nuclear receptor", "bZIP", "Homeobox"],
    },
    "SK-N-SH": {
        "lineage": "Neuroblastoma (neural crest)",
        "key_drivers": ["PHOX2B", "HAND2", "GATA3", "ISL1", "ASCL1"],
        "synergistic_pairs": [
            {"tf_a": "HAND2", "tf_b": "PHOX2B", "spacing_range": (5, 60),
             "description": "bHLH E-box paired with Homeodomain for CRC"},
            {"tf_a": "ASCL1", "tf_b": "ISL1", "spacing_range": (5, 50),
             "description": "Neural lineage super-enhancer cooperativity"},
        ],
        "driver_families": ["bHLH", "Homeobox", "GATA", "LIM-Homeobox"],
    },
}


# ---------------------------------------------------------------------------
# G(S): Sequence statistics
# ---------------------------------------------------------------------------

def compute_sequence_stats(sequence: str) -> Dict[str, Any]:
    """Compute GC content, CpG O/E ratio, and nucleotide counts."""
    seq = sequence.upper()
    length = len(seq)
    if length == 0:
        return {"length": 0, "gc_content": 0.0, "cpg_observed_expected": 0.0}

    counts = Counter(seq)
    gc = (counts.get("G", 0) + counts.get("C", 0)) / length
    g_freq = counts.get("G", 0) / length
    c_freq = counts.get("C", 0) / length

    cpg_count = sum(1 for i in range(length - 1) if seq[i:i + 2] == "CG")
    expected_cpg = g_freq * c_freq * length
    cpg_oe = cpg_count / expected_cpg if expected_cpg > 0 else 0.0

    return {
        "length": length,
        "gc_content": round(gc, 4),
        "gc_interpretation": _interpret_gc(gc),
        "cpg_observed_expected": round(cpg_oe, 3),
        "nucleotide_counts": {b: counts.get(b, 0) for b in "ACGT"},
    }


def _interpret_gc(gc: float) -> str:
    if gc > 0.55:
        return "High GC (>0.55): correlates with open chromatin and DNase I hypersensitivity in active enhancers/promoters"
    elif gc > 0.45:
        return "Moderate GC (0.45-0.55): typical genomic range, neutral chromatin signal"
    else:
        return "Low GC (<0.45): may indicate AT-rich regulatory region or closed chromatin"


# ---------------------------------------------------------------------------
# T(S): Grammar heuristics
# ---------------------------------------------------------------------------

def compute_grammar_tags(
    motif_hits: List[dict],
    cell_type: str,
) -> Dict[str, Any]:
    """
    Derive grammar tags from motif configurations. Rule-based, not learned.

    Tags produced:
      - family_cooccurrence: which TF families appear and their counts
      - driver_coverage: fraction of cell-type driver TFs found
      - motif_clusters: groups of motifs within 50 bp of each other
      - synergy_candidates: pairs matching known synergistic spacing rules
      - composite_elements: tightly spaced (<15 bp) heterotypic motif pairs
      - density_score: motifs per 100 bp
    """
    if not motif_hits:
        return {
            "family_cooccurrence": {},
            "driver_coverage": 0.0,
            "drivers_found": [],
            "drivers_missing": [],
            "motif_clusters": [],
            "synergy_candidates": [],
            "composite_elements": [],
            "density_score": 0.0,
        }

    priors = CELL_TYPE_PRIORS.get(cell_type, CELL_TYPE_PRIORS["K562"])

    # Family co-occurrence
    family_counts: Dict[str, int] = defaultdict(int)
    for h in motif_hits:
        family_counts[h.get("tf_family", "Unknown")] += 1

    # Driver coverage
    hit_names = {h["name"].upper() for h in motif_hits}
    hit_families = {h.get("tf_family", "").upper() for h in motif_hits}
    drivers = priors["key_drivers"]
    found = [d for d in drivers if d.upper() in hit_names or any(
        d.upper() in fam for fam in hit_families
    )]
    missing = [d for d in drivers if d not in found]

    # Motif clusters: group motifs whose starts are within 50 bp
    sorted_hits = sorted(motif_hits, key=lambda h: h["start"])
    clusters: List[List[str]] = []
    current_cluster: List[str] = []
    cluster_anchor = 0

    for h in sorted_hits:
        if not current_cluster:
            current_cluster = [h["name"]]
            cluster_anchor = h["start"]
        elif h["start"] - cluster_anchor <= 50:
            current_cluster.append(h["name"])
        else:
            if len(current_cluster) >= 2:
                clusters.append(current_cluster)
            current_cluster = [h["name"]]
            cluster_anchor = h["start"]
    if len(current_cluster) >= 2:
        clusters.append(current_cluster)

    # Synergy candidates
    synergy_candidates = []
    for pair_def in priors.get("synergistic_pairs", []):
        tf_a, tf_b = pair_def["tf_a"].upper(), pair_def["tf_b"].upper()
        lo, hi = pair_def["spacing_range"]
        for ha in motif_hits:
            for hb in motif_hits:
                if ha is hb:
                    continue
                na, nb = ha["name"].upper(), hb["name"].upper()
                if (tf_a in na and tf_b in nb) or (tf_b in na and tf_a in nb):
                    dist = abs(ha["start"] - hb["start"])
                    if lo <= dist <= hi:
                        synergy_candidates.append({
                            "tf_a": ha["name"],
                            "tf_b": hb["name"],
                            "distance_bp": dist,
                            "expected_range": f"{lo}-{hi} bp",
                            "mechanism": pair_def["description"],
                        })

    # Composite elements: heterotypic pairs within 15 bp
    composites = []
    for i, ha in enumerate(sorted_hits):
        for hb in sorted_hits[i + 1:]:
            if ha.get("tf_family") != hb.get("tf_family"):
                dist = abs(hb["start"] - ha["end"])
                if 0 <= dist <= 15:
                    composites.append({
                        "motif_a": ha["name"],
                        "motif_b": hb["name"],
                        "gap_bp": dist,
                    })

    # Density
    if sorted_hits:
        span = max(h["end"] for h in sorted_hits) - min(h["start"] for h in sorted_hits)
        density = len(motif_hits) / (span / 100.0) if span > 0 else 0.0
    else:
        density = 0.0

    return {
        "family_cooccurrence": dict(family_counts),
        "driver_coverage": round(len(found) / len(drivers), 3) if drivers else 0.0,
        "drivers_found": found,
        "drivers_missing": missing,
        "motif_clusters": clusters,
        "synergy_candidates": synergy_candidates,
        "composite_elements": composites,
        "density_score": round(density, 2),
    }


# ---------------------------------------------------------------------------
# M(S): Motif evidence formatting
# ---------------------------------------------------------------------------

def format_motif_table(motif_hits: List[dict]) -> str:
    """Human-readable motif evidence table for the RCC prompt."""
    if not motif_hits:
        return "No significant motifs identified."

    sorted_hits = sorted(motif_hits, key=lambda h: h["score"], reverse=True)
    lines = []
    for i, h in enumerate(sorted_hits, 1):
        lines.append(
            f"{i}. {h['name']} (Family: {h['tf_family']}, "
            f"Score: {h['score']:.2f}, Strand: {h['strand']}, "
            f"Pos: {h['start']}-{h['end']})"
        )
    return "\n".join(lines)


def format_grammar_summary(tags: Dict[str, Any]) -> str:
    """Human-readable grammar heuristic summary for the RCC prompt."""
    parts = []

    dc = tags.get("driver_coverage", 0)
    found = tags.get("drivers_found", [])
    missing = tags.get("drivers_missing", [])
    parts.append(f"Driver TF coverage: {dc:.0%} ({', '.join(found) if found else 'none'}"
                 f"{'; missing: ' + ', '.join(missing) if missing else ''})")

    fam = tags.get("family_cooccurrence", {})
    if fam:
        fam_str = ", ".join(f"{k} ×{v}" for k, v in sorted(fam.items(), key=lambda x: -x[1]))
        parts.append(f"TF family co-occurrence: {fam_str}")

    clusters = tags.get("motif_clusters", [])
    if clusters:
        for ci, cl in enumerate(clusters, 1):
            parts.append(f"Cluster {ci}: [{', '.join(cl)}]")

    syn = tags.get("synergy_candidates", [])
    if syn:
        for s in syn:
            parts.append(
                f"Synergy: {s['tf_a']}–{s['tf_b']} at {s['distance_bp']} bp "
                f"(expected {s['expected_range']}; {s['mechanism']})"
            )

    comp = tags.get("composite_elements", [])
    if comp:
        for c in comp:
            parts.append(f"Composite: {c['motif_a']}–{c['motif_b']} gap={c['gap_bp']} bp")

    density = tags.get("density_score", 0)
    parts.append(f"Motif density: {density:.1f} per 100 bp")

    return "\n".join(parts)


# ---------------------------------------------------------------------------
# RCC assembly
# ---------------------------------------------------------------------------

def build_rcc(
    seq_id: str,
    sequence: str,
    motif_hits: List[dict],
    cell_type: str = "K562",
) -> Dict[str, Any]:
    """
    Assemble a complete Regulatory Context Card.

    Returns structured data including a pre-rendered rcc_prompt string.
    """
    stats = compute_sequence_stats(sequence)
    grammar = compute_grammar_tags(motif_hits, cell_type)
    priors = CELL_TYPE_PRIORS.get(cell_type, CELL_TYPE_PRIORS["K562"])

    rcc_data = {
        "seq_id": seq_id,
        "cell_type": cell_type,
        "cell_lineage": priors["lineage"],
        "motif_evidence": motif_hits,
        "sequence_stats": stats,
        "grammar_tags": grammar,
        "sequence": sequence,
    }

    rcc_data["rcc_prompt"] = _assemble_prompt(rcc_data)
    return rcc_data


def _assemble_prompt(rcc: Dict[str, Any]) -> str:
    """Render the RCC into the fixed-schema prompt text consumed by the LLM."""
    stats = rcc["sequence_stats"]
    grammar = rcc["grammar_tags"]
    motifs = rcc["motif_evidence"]
    cell = rcc["cell_type"]

    return (
        f"Context:\n"
        f"- Cell Type: {cell} ({rcc['cell_lineage']})\n"
        f"- GC Content: {stats['gc_content']:.3f} — {stats['gc_interpretation']}\n"
        f"- Sequence Length: {stats['length']} bp\n"
        f"- CpG O/E Ratio: {stats['cpg_observed_expected']:.3f}\n"
        f"\n"
        f"Identified Motifs:\n"
        f"{format_motif_table(motifs)}\n"
        f"\n"
        f"Grammar Analysis:\n"
        f"{format_grammar_summary(grammar)}\n"
        f"\n"
        f"DNA Sequence:\n"
        f"{rcc['sequence']} (Total Length: {stats['length']})"
    )


# ---------------------------------------------------------------------------
# Batch processing (full + lite modes)
# ---------------------------------------------------------------------------

def build_rcc_from_scan_output(
    scan_output_file: str,
    cell_type: str = "K562",
    output_file: str = "./rcc_output.json",
) -> Dict[str, Any]:
    """
    Full mode: read motif scan JSON (from run_fimo_scan.py) → build RCC for
    every sequence.
    """
    with open(scan_output_file) as f:
        scan_data = json.load(f)

    results = {}
    for sid, record in scan_data.items():
        rcc = build_rcc(
            seq_id=sid,
            sequence=record["sequence"],
            motif_hits=record["motif_hits"],
            cell_type=cell_type,
        )
        results[sid] = rcc

    _write_json(results, output_file)
    print(f"Built {len(results)} RCCs → {output_file}")
    return results


def build_rcc_from_lite_input(
    lite_input_file: str,
    cell_type: str = "K562",
    output_file: str = "./rcc_output.json",
) -> Dict[str, Any]:
    """
    Lite mode: user provides JSON with {seq_id, sequence, motif_hits} directly,
    or a dict of such records keyed by seq_id.
    """
    with open(lite_input_file) as f:
        data = json.load(f)

    if isinstance(data, dict) and "seq_id" in data:
        records = {data["seq_id"]: data}
    elif isinstance(data, list):
        records = {r["seq_id"]: r for r in data}
    elif isinstance(data, dict):
        first_val = next(iter(data.values()))
        if isinstance(first_val, dict) and "motif_hits" in first_val:
            records = data
        else:
            records = {data.get("seq_id", "unknown"): data}
    else:
        raise ValueError(f"Unsupported lite input format in {lite_input_file}")

    results = {}
    for sid, record in records.items():
        rcc = build_rcc(
            seq_id=sid,
            sequence=record["sequence"],
            motif_hits=record["motif_hits"],
            cell_type=cell_type,
        )
        results[sid] = rcc

    _write_json(results, output_file)
    print(f"Built {len(results)} RCCs (lite mode) → {output_file}")
    return results


def _write_json(obj: Any, path: str) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)


# ---------------------------------------------------------------------------
# Self-check
# ---------------------------------------------------------------------------

def selfcheck() -> bool:
    """Validate RCC assembly logic with a synthetic example."""
    print("=== selfcheck: build_rcc.py ===")
    ok = True

    # GC stats
    stats = compute_sequence_stats("GGCCGGCC")
    assert stats["gc_content"] == 1.0, f"Expected GC=1.0, got {stats['gc_content']}"
    assert stats["length"] == 8
    print(f"  ✓ GC content: {stats['gc_content']} for all-GC sequence")

    stats2 = compute_sequence_stats("AATTAATT")
    assert stats2["gc_content"] == 0.0
    print(f"  ✓ GC content: {stats2['gc_content']} for all-AT sequence")

    # Grammar tags with K562 priors
    toy_hits = [
        {"name": "GATA1", "tf_family": "GATA", "tf_class": "C4 ZF",
         "start": 10, "end": 20, "strand": "+", "score": 14.0, "pvalue": 1e-6},
        {"name": "TAL1", "tf_family": "bHLH", "tf_class": "bHLH",
         "start": 30, "end": 42, "strand": "+", "score": 12.0, "pvalue": 5e-6},
        {"name": "SP1", "tf_family": "Krueppel-like", "tf_class": "C2H2 ZF",
         "start": 100, "end": 112, "strand": "-", "score": 9.0, "pvalue": 3e-5},
    ]
    tags = compute_grammar_tags(toy_hits, "K562")

    assert tags["driver_coverage"] > 0, "Expected non-zero driver coverage"
    print(f"  ✓ Driver coverage: {tags['driver_coverage']:.0%} "
          f"(found: {tags['drivers_found']})")

    assert "GATA" in tags["family_cooccurrence"]
    print(f"  ✓ Family co-occurrence: {tags['family_cooccurrence']}")

    assert len(tags["motif_clusters"]) >= 1, "GATA1+TAL1 should cluster"
    print(f"  ✓ Motif clusters: {tags['motif_clusters']}")

    assert len(tags["synergy_candidates"]) >= 1, "GATA1-TAL1 at 20 bp should match"
    syn = tags["synergy_candidates"][0]
    print(f"  ✓ Synergy: {syn['tf_a']}–{syn['tf_b']} at {syn['distance_bp']} bp")

    # Full RCC assembly
    seq = "GCTAGGCAGTGCAGCTGTCAGATGCAATCGGATCAGTCTAGGCTAGATCGCGATAGCTAGCG" * 3
    rcc = build_rcc("test_0", seq, toy_hits, cell_type="K562")

    assert "rcc_prompt" in rcc and len(rcc["rcc_prompt"]) > 100
    assert rcc["sequence_stats"]["gc_content"] > 0
    assert rcc["cell_type"] == "K562"
    print(f"  ✓ RCC assembled: {len(rcc['rcc_prompt'])} chars, "
          f"GC={rcc['sequence_stats']['gc_content']}")

    print(f"=== selfcheck: {'PASS' if ok else 'FAIL'} ===")
    return ok


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Build Regulatory Context Cards from motif hit data.",
        epilog=(
            "Examples:\n"
            "  %(prog)s --motif-hits-file motif_hits.json --cell-type K562\n"
            "  %(prog)s --motif-hits-file lite_input.json --lite --cell-type K562\n"
            "  %(prog)s --selfcheck\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--motif-hits-file",
        help="JSON from run_fimo_scan.py (full mode) or user-provided lite input",
    )
    parser.add_argument(
        "--lite", action="store_true",
        help="Treat input as lite-mode JSON ({seq_id, sequence, motif_hits})",
    )
    parser.add_argument(
        "--cell-type", default="K562", choices=["K562", "HepG2", "SK-N-SH"],
        help="Target cell type (default: K562)",
    )
    parser.add_argument(
        "--output-file", default="./rcc_output.json",
        help="Output RCC JSON path",
    )
    parser.add_argument(
        "--selfcheck", action="store_true",
        help="Run self-check and exit",
    )
    args = parser.parse_args()

    if args.selfcheck:
        ok = selfcheck()
        sys.exit(0 if ok else 1)

    if not args.motif_hits_file:
        parser.error("--motif-hits-file is required (or use --selfcheck)")

    if args.lite:
        build_rcc_from_lite_input(
            lite_input_file=args.motif_hits_file,
            cell_type=args.cell_type,
            output_file=args.output_file,
        )
    else:
        build_rcc_from_scan_output(
            scan_output_file=args.motif_hits_file,
            cell_type=args.cell_type,
            output_file=args.output_file,
        )


if __name__ == "__main__":
    main()
