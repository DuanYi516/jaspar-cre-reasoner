# Output Schema Reference

This document defines the data schemas used at each stage of the
JASPAR CRE Reasoner pipeline.

---

## 1. Motif Hit Record

Produced by `scripts/run_fimo_scan.py`. Each hit traces back to a JASPAR PWM.

```json
{
  "matrix_id": "MA0035",
  "name": "GATA1",
  "tf_family": "GATA",
  "tf_class": "C4 zinc finger-type",
  "start": 42,
  "end": 52,
  "strand": "+",
  "score": 14.23,
  "pvalue": 1.2e-6
}
```

| Field       | Type   | Description                                     |
|-------------|--------|-------------------------------------------------|
| `matrix_id` | string | JASPAR matrix accession (without version suffix) |
| `name`      | string | TF name from TRANSFAC metadata                   |
| `tf_family` | string | TF family classification                          |
| `tf_class`  | string | TF structural class                               |
| `start`     | int    | 0-based start position in sequence                |
| `end`       | int    | 0-based end position (exclusive)                  |
| `strand`    | string | "+" or "-"                                        |
| `score`     | float  | FIMO log-likelihood ratio score                   |
| `pvalue`    | float  | FIMO p-value (must be < 5×10⁻⁵ after filtering)  |

---

## 2. Regulatory Context Card (RCC)

Produced by `scripts/build_rcc.py`. This is the core structured input format.

```json
{
  "seq_id": "seq_001",
  "cell_type": "K562",
  "cell_lineage": "Erythroid/Megakaryocytic (CML)",
  "motif_evidence": [ /* list of Motif Hit Records */ ],
  "sequence_stats": {
    "length": 200,
    "gc_content": 0.5850,
    "gc_interpretation": "High GC (>0.55): correlates with open chromatin ...",
    "cpg_observed_expected": 0.72,
    "nucleotide_counts": {"A": 38, "C": 55, "G": 62, "T": 45}
  },
  "grammar_tags": {
    "family_cooccurrence": {"GATA": 2, "bHLH": 1, "ETS": 1},
    "driver_coverage": 0.600,
    "drivers_found": ["GATA1", "TAL1", "FLI1"],
    "drivers_missing": ["KLF1", "RUNX1"],
    "motif_clusters": [["GATA1", "TAL1", "FLI1"]],
    "synergy_candidates": [
      {
        "tf_a": "GATA1",
        "tf_b": "TAL1",
        "distance_bp": 22,
        "expected_range": "9-40 bp",
        "mechanism": "TAL1 E-box upstream of GATA motif, recruits LDB1/LMO2"
      }
    ],
    "composite_elements": [],
    "density_score": 5.2
  },
  "sequence": "ATGCGATC...200bp...",
  "rcc_prompt": "Context:\n- Cell Type: K562 ..."
}
```

### Top-Level Fields

| Field              | Type   | Description                                   |
|--------------------|--------|-----------------------------------------------|
| `seq_id`           | string | Unique sequence identifier                     |
| `cell_type`        | string | One of: K562, HepG2, SK-N-SH                  |
| `cell_lineage`     | string | Human-readable lineage description              |
| `motif_evidence`   | array  | List of Motif Hit Records                       |
| `sequence_stats`   | object | G(S) — sequence statistics                      |
| `grammar_tags`     | object | T(S) — grammar heuristic tags                   |
| `sequence`         | string | Raw DNA sequence S                              |
| `rcc_prompt`       | string | Pre-assembled prompt text for the LLM           |

### Grammar Tags Fields

| Field                  | Type   | Description                                    |
|------------------------|--------|------------------------------------------------|
| `family_cooccurrence`  | object | {family_name: count} for all motif families    |
| `driver_coverage`      | float  | Fraction of cell-type drivers found (0.0–1.0)  |
| `drivers_found`        | array  | Driver TF names present in motif evidence       |
| `drivers_missing`      | array  | Driver TF names absent from motif evidence      |
| `motif_clusters`       | array  | Groups of motif names co-located within 50 bp   |
| `synergy_candidates`   | array  | Pairs matching known synergistic spacing rules   |
| `composite_elements`   | array  | Heterotypic pairs with gap ≤ 15 bp              |
| `density_score`        | float  | Motif hits per 100 bp of spanned region          |

---

## 3. RCC Prompt Text Format

The `rcc_prompt` field renders the RCC into a fixed-schema text block:

```
Context:
- Cell Type: K562 (Erythroid/Megakaryocytic (CML))
- GC Content: 0.585 — High GC (>0.55): correlates with open chromatin ...
- Sequence Length: 200 bp
- CpG O/E Ratio: 0.720

Identified Motifs:
1. GATA1 (Family: GATA, Score: 14.23, Strand: +, Pos: 42-52)
2. TAL1 (Family: bHLH, Score: 12.87, Strand: +, Pos: 20-30)
3. FLI1 (Family: ETS, Score: 11.45, Strand: -, Pos: 105-118)
...

Grammar Analysis:
Driver TF coverage: 60% (GATA1, TAL1, FLI1; missing: KLF1, RUNX1)
TF family co-occurrence: GATA ×2, bHLH ×1, ETS ×1
Cluster 1: [GATA1, TAL1]
Synergy: GATA1–TAL1 at 22 bp (expected 9-40 bp; TAL1 E-box upstream ...)
Motif density: 5.2 per 100 bp

DNA Sequence:
ATGCGATC... (Total Length: 200)
```

---

## 4. LLM Reasoning Output Format

The LLM generates a structured reasoning trace followed by a conclusion:

```
<think>
Step 1: GC content is 0.585 (>0.55), indicating open chromatin and strong
        enhancer potential in K562.
Step 2: Key driver motifs identified — GATA1 (score 14.23, pos 42-52) and
        TAL1 (score 12.87, pos 20-30) are both high-confidence hits.
Step 3: TF family analysis — GATA and bHLH families are represented,
        matching the canonical K562 erythroid enhancer TF complement.
Step 4: GATA1–TAL1 spacing is 22 bp (within 9–40 bp window), consistent
        with LDB1/LMO2 complex recruitment architecture.
Step 5: FLI1 (ETS family) at pos 105 provides additional megakaryocytic
        lineage activation potential.
Step 6: Integrating evidence — high GC, canonical GATA1-TAL1 grammar,
        and ETS co-factor suggest strong regulatory competence.
Step 7: Missing KLF1 and RUNX1 partially limit maximal activation. Net
        assessment: moderate-to-high activity.
</think>

### Conclusion:
Expression Level: 2 — Moderate
Functional K562 enhancer with GATA1-TAL1 cooperative grammar and ETS
support, moderated by incomplete driver TF coverage.
```

---

## 5. Validated Output JSON

Produced by `scripts/format_reasoning_output.py`:

```json
{
  "seq_id": "seq_001",
  "cell_type": "K562",
  "rcc_prompt": "Context:\n- Cell Type: K562 ...",
  "reasoning": {
    "raw_text": "<think>\nStep 1: ...\n</think>\n\n### Conclusion: ...",
    "think_content": "Step 1: ...\nStep 2: ...",
    "steps": [
      {"step_number": 1, "content": "GC content is 0.585 ..."},
      {"step_number": 2, "content": "Key driver motifs ..."}
    ],
    "conclusion": "Expression Level: 2 — Moderate\n..."
  },
  "prediction": {
    "expression_level": 2,
    "expression_label": "Moderate"
  },
  "validation": {
    "valid": true,
    "checks": {
      "think_block": {"pass": true, "message": "ok"},
      "steps": {"pass": true, "message": "ok", "count": 7},
      "conclusion": {"pass": true, "message": "ok"},
      "motif_coverage": {"pass": true, "message": "86% of RCC motifs cited"}
    },
    "motif_coverage": {
      "coverage": 0.857,
      "cited": ["GATA1", "TAL1", "FLI1", "GATA2", "SP1", "ELF1"],
      "uncited": ["ZNF263"]
    }
  }
}
```

### Validation Checks

| Check            | Pass Condition                                  |
|------------------|-------------------------------------------------|
| `think_block`    | `<think>...</think>` block present and parseable |
| `steps`          | 5–7 sequentially numbered steps                  |
| `conclusion`     | Contains `Expression Level: N` with N in 0–3     |
| `motif_coverage` | ≥ 50% of RCC motif names referenced in reasoning |
