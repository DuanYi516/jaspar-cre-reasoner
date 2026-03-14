# Input/Output Examples

This document provides concrete input/output pairs for both operating modes
of the JASPAR CRE Reasoner. All motif hits shown below are realistic values
consistent with JASPAR 2026 PWM statistics for K562 enhancers.

---

## Example 1: Full Mode (K562 — Moderate Activity)

### Input: Raw Sequence

```
seq_id: example_k562_001
cell_type: K562
sequence: GCTAGGCAGTGCAGCTGTCAGGATAAACCTGTCAGATGGCACTGATAACTGCTGCTATCGATGCAATCGGATCAGTCTAGGCTAGATCGCGATAGCTAGCGGCATCGATATCGCTAGCGATCGATCGCAATCGATCGATATCAGCTGGATCGCATAGCTAGATCGATCGCTAGCGATGCATCGGATCAATCGATCGATCG
```

### Intermediate: Motif Hits (from `run_fimo_scan.py`)

```json
[
  {
    "matrix_id": "MA0035",
    "name": "GATA1",
    "tf_family": "GATA",
    "tf_class": "C4 zinc finger-type",
    "start": 24,
    "end": 34,
    "strand": "+",
    "score": 13.87,
    "pvalue": 2.1e-6
  },
  {
    "matrix_id": "MA0140",
    "name": "TAL1::GATA1",
    "tf_family": "bHLH",
    "tf_class": "Basic helix-loop-helix",
    "start": 5,
    "end": 18,
    "strand": "+",
    "score": 11.42,
    "pvalue": 8.7e-6
  },
  {
    "matrix_id": "MA0028",
    "name": "ELK1",
    "tf_family": "ETS",
    "tf_class": "Winged helix-turn-helix",
    "start": 88,
    "end": 98,
    "strand": "-",
    "score": 10.56,
    "pvalue": 1.5e-5
  },
  {
    "matrix_id": "MA0079",
    "name": "SP1",
    "tf_family": "Krueppel-like",
    "tf_class": "C2H2 zinc finger",
    "start": 142,
    "end": 153,
    "strand": "+",
    "score": 9.88,
    "pvalue": 3.2e-5
  },
  {
    "matrix_id": "MA0516",
    "name": "SP2",
    "tf_family": "Krueppel-like",
    "tf_class": "C2H2 zinc finger",
    "start": 145,
    "end": 156,
    "strand": "+",
    "score": 8.12,
    "pvalue": 4.8e-5
  }
]
```

Note: SP1 and SP2 overlap (positions 142–156) and share the Krueppel-like
family. After deduplication, only SP1 (higher score) is retained.

### Intermediate: RCC Prompt (from `build_rcc.py`)

```
Context:
- Cell Type: K562 (Erythroid/Megakaryocytic (CML))
- GC Content: 0.470 — Moderate GC (0.45-0.55): typical genomic range, neutral chromatin signal
- Sequence Length: 200 bp
- CpG O/E Ratio: 0.512

Identified Motifs:
1. GATA1 (Family: GATA, Score: 13.87, Strand: +, Pos: 24-34)
2. TAL1::GATA1 (Family: bHLH, Score: 11.42, Strand: +, Pos: 5-18)
3. ELK1 (Family: ETS, Score: 10.56, Strand: -, Pos: 88-98)
4. SP1 (Family: Krueppel-like, Score: 9.88, Strand: +, Pos: 142-153)

Grammar Analysis:
Driver TF coverage: 40% (GATA1, TAL1; missing: KLF1, FLI1, RUNX1)
TF family co-occurrence: GATA ×1, bHLH ×1, ETS ×1, Krueppel-like ×1
Cluster 1: [TAL1::GATA1, GATA1]
Synergy: GATA1–TAL1::GATA1 at 19 bp (expected 9-40 bp; TAL1 E-box upstream of GATA motif, recruits LDB1/LMO2)
Motif density: 2.7 per 100 bp

DNA Sequence:
GCTAGGCAGTGCAG...200bp... (Total Length: 200)
```

### Output: LLM Reasoning

```
<think>
Step 1: GC content is 0.470 (moderate range, 0.45–0.55). This does not strongly
suggest open chromatin in K562, indicating neither a strong accessibility advantage
nor a silencing signal. The CpG O/E ratio of 0.512 is below the CpG island
threshold, consistent with an enhancer rather than promoter-proximal region.

Step 2: Two key erythroid driver motifs are identified — GATA1 (score 13.87 at
pos 24–34, + strand) is a high-confidence hit for the master erythroid regulator.
TAL1::GATA1 (score 11.42 at pos 5–18, + strand) represents the TAL1/GATA1
heterodimer binding site.

Step 3: TF family analysis shows GATA, bHLH, ETS, and Krueppel-like families
are represented (4 distinct families). Driver coverage is 40% — GATA1 and TAL1
are present, but KLF1, FLI1, and RUNX1 are missing. The absence of KLF1
(erythroid-specific) limits full erythroid enhancer potential.

Step 4: GATA1 and TAL1::GATA1 are spaced at 19 bp (within the 9–40 bp canonical
window), consistent with LDB1/LMO2 complex recruitment architecture. This is the
strongest grammar signal. ELK1 (ETS) at position 88 is isolated from the
GATA-TAL1 cluster, providing independent but non-synergistic activation.

Step 5: The GATA1–TAL1 synergistic pair is validated with 19 bp spacing. No other
known synergistic pairs (e.g., GATA1–KLF1) are present. SP1 at position 142
provides a general transcriptional activation signal but lacks erythroid
specificity.

Step 6: Positive factors: canonical GATA1–TAL1 grammar (19 bp), multi-family
representation (4 families), and strong individual motif scores. Negative factors:
moderate GC (no strong accessibility signal), only 40% driver coverage, and low
motif density (2.7/100 bp).

Step 7: The canonical GATA1-TAL1 cooperativity is the dominant driver, supported
by ancillary ETS and Krueppel-like motifs. However, missing core drivers (KLF1,
FLI1, RUNX1) and neutral chromatin context limit maximal activation. Net
prediction: moderate activity.
</think>

### Conclusion:
Expression Level: 2 — Moderate
Functional K562 enhancer driven by canonical GATA1–TAL1 cooperative grammar
(19 bp spacing) with ETS and SP1 support. Incomplete driver coverage (40%)
and moderate GC content limit activity below the highly active threshold.
```

---

## Example 2: Lite Mode Input Format

In lite mode, the user provides pre-computed motif hits directly instead
of raw sequences. The minimum required input:

```json
{
  "seq_id": "user_seq_lite_001",
  "sequence": "ATGCGATCGATCG...200bp...",
  "motif_hits": [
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
    },
    {
      "matrix_id": "MA0002",
      "name": "RUNX1",
      "tf_family": "Runt",
      "tf_class": "Runt domain",
      "start": 110,
      "end": 122,
      "strand": "+",
      "score": 10.15,
      "pvalue": 2.8e-5
    }
  ]
}
```

This is fed directly to `build_rcc.py` (skipping `fetch_jaspar.py` and
`run_fimo_scan.py`). The output follows the same RCC and reasoning schema
as full mode.

---

## Example 3: Inactive Sequence (K562 — Level 0)

### Input Motif Hits

```json
[
  {
    "matrix_id": "MA0079",
    "name": "SP1",
    "tf_family": "Krueppel-like",
    "tf_class": "C2H2 zinc finger",
    "start": 80,
    "end": 91,
    "strand": "+",
    "score": 7.12,
    "pvalue": 4.5e-5
  }
]
```

### Expected Reasoning Summary

```
<think>
Step 1: GC content is 0.385 (low, <0.45), suggesting possible closed chromatin
or AT-rich regulatory desert in K562.
Step 2: Only one motif hit — SP1 (score 7.12) — a general transcription factor
with no erythroid specificity.
Step 3: No erythroid driver TF families (GATA, bHLH, Runt, ETS) detected.
Driver coverage is 0%.
Step 4: No motif clusters, synergy candidates, or composite elements. Single
isolated motif provides no grammar signal.
Step 5: No known synergistic pairs present. SP1 alone cannot drive K562-specific
enhancer activity.
Step 6: All signals point to an inactive or non-functional regulatory region in
K562 context. Low GC, absent drivers, no cooperativity.
Step 7: Predicted inactive.
</think>

### Conclusion:
Expression Level: 0 — Inactive
No erythroid driver TFs detected. Single generic SP1 motif insufficient for
K562 enhancer activity. Low GC content suggests closed chromatin.
```
