# JASPAR CRE Reasoner

Known-motif cis-regulatory element reasoning using the R³LM framework:
**JASPAR motif evidence → GC/statistics → grammar heuristics → RCC-style
structured context → LLM reasoning**.

This skill transforms raw DNA sequences into Regulatory Context Cards (RCC)
via deterministic bioinformatics preprocessing, then generates mechanistic
chain-of-thought reasoning traces that predict enhancer expression levels
on a 0–3 discrete scale.

## Key Design Principles

- **No invented motif hits.** All motif evidence comes from FIMO scanning
  against JASPAR 2026 position weight matrices with a statistical threshold
  (p < 5×10⁻⁵). The LLM reasons over verified evidence only.
- **Deterministic preprocessing.** GC content, CpG O/E, motif deduplication,
  grammar heuristics (clustering, spacing, composite elements) are computed
  by scripts — not by prompt-only logic.
- **Auditable schema.** The RCC format is fixed and versioned, ensuring every
  sample shares the same field structure for comparability.
- **Known-motif reasoning only.** This skill does not perform de novo motif
  discovery; it leverages established JASPAR TF catalogues.

## Supported Cell Types

| Cell Type | Lineage                           | Key Drivers                        |
|-----------|-----------------------------------|------------------------------------|
| **K562**  | Erythroid/Megakaryocytic (CML)    | GATA1, TAL1, KLF1, FLI1, RUNX1    |
| HepG2     | Hepatocellular carcinoma          | HNF4A, FOXA1/2, CEBPA, HNF1A      |
| SK-N-SH   | Neuroblastoma (neural crest)      | PHOX2B, HAND2, GATA3, ISL1, ASCL1 |

K562 is the first-class supported cell type.

## Operating Modes

### Full Mode

Sequence → FIMO scan → RCC → LLM reasoning → validated output.

```bash
# 1. Prepare JASPAR matrices (bundled MEME, or download if TRANSFAC needed)
python scripts/fetch_jaspar.py --output-dir ./jaspar_matrices --use-bundled

# 2. Scan sequences for motif hits (CSV, FASTA, or single sequence)
python scripts/run_fimo_scan.py \
  --sequences-file input.csv \
  --meme-file ./jaspar_matrices/jaspar2026_vertebrates.meme \
  --output-file motif_hits.json

# 3. Build Regulatory Context Cards
python scripts/build_rcc.py \
  --motif-hits-file motif_hits.json \
  --cell-type K562 \
  --output-file rcc_output.json

# 4. (LLM reasoning happens via the agent — see agents/openai.yaml)

# 5a. Convert reasoning JSON → <think> training format
python scripts/format_reasoning_output.py \
  --mode convert \
  --reasoning-json reasoning_raw.json \
  --rcc-file rcc_output.json \
  --output-file training_output.json

# 5b. Or validate existing <think>-format text
python scripts/format_reasoning_output.py \
  --mode validate \
  --reasoning-text reasoning.txt \
  --rcc-file rcc_output.json \
  --output-file validated.json
```

### Lite Mode

User provides pre-computed motif hits → RCC → LLM reasoning.
Skip steps 1–2 and use `--lite` flag in step 3:

```bash
python scripts/build_rcc.py \
  --motif-hits-file lite_input.json \
  --lite --cell-type K562 \
  --output-file rcc_output.json
```

See `references/input_examples.md` for the lite input format.

## File Structure

```
jaspar-cre-reasoner/
├── SKILL.md                          # Skill definition (agent instructions)
├── README.md                         # This file
├── requirements.txt                  # Python dependencies
├── agents/
│   └── openai.yaml                   # Agent configuration
├── data/
│   └── jaspar2026_combined.meme      # Bundled JASPAR 2026 MEME (2489 motifs)
├── scripts/
│   ├── fetch_jaspar.py               # JASPAR matrix downloader / offline prep
│   ├── run_fimo_scan.py              # FIMO motif scanning + dedup
│   ├── build_rcc.py                  # RCC assembly + grammar heuristics
│   └── format_reasoning_output.py    # Output conversion & validation
├── tests/
│   ├── toy_sequences.csv             # 2-sequence CSV fixture
│   ├── toy_sequences.fa              # 2-sequence FASTA fixture
│   ├── toy_lite_input.json           # Pre-computed motif hits (lite mode)
│   └── toy_reasoning.json            # Mock reasoning JSON for conversion test
└── references/
    ├── biology_priors.md             # Cell-type TF priors & grammar rules
    ├── output_schema.md              # RCC + reasoning output schemas
    └── input_examples.md             # Example input/output pairs
```

## Input Formats

### CSV (for `run_fimo_scan.py`)

```csv
seq_id,sequence
seq_001,GCTAGGCAGTGCAGCTGTCAG...
seq_002,ATCGATCGATCGATATCGCTA...
```

Column names are flexible: `seq_id`/`seqid`/`id`/`name` and
`sequence`/`seq`/`dna` are all recognized.

### FASTA

```
>seq_001
GCTAGGCAGTGCAGCTGTCAG...
>seq_002
ATCGATCGATCGATATCGCTA...
```

### Lite Mode JSON

```json
{
  "seq_id": "my_seq",
  "sequence": "ATGCGATCGATCG...",
  "motif_hits": [
    {"matrix_id": "MA0035", "name": "GATA1", "tf_family": "GATA", ...}
  ]
}
```

## Dependencies

Core requirements:

- Python ≥ 3.9
- `pandas`
- `tqdm`
- `pymemesuite` (for FIMO scanning in full mode)

See `requirements.txt` for exact packages.

## Expression Level Scale

| Level | Label          | Description                                   |
|-------|----------------|-----------------------------------------------|
| 0     | Inactive       | Silenced; no significant TF recruitment       |
| 1     | Low            | Weak enhancer; partial motif evidence         |
| 2     | Moderate       | Functional enhancer; coherent motif grammar   |
| 3     | Highly Active  | Strong enhancer; synergistic TF cooperativity |

## Local Validation Notes

Validated on 2026-03-14 in conda environment `reglm-2-5` (Python 3.10.19)
with pandas 2.3.3, pymemesuite 0.1.0a4, tqdm 4.67.3.

### Test results

| Test                              | Result | Notes                                    |
|-----------------------------------|--------|------------------------------------------|
| `fetch_jaspar.py --help`          | PASS   |                                          |
| `run_fimo_scan.py --help`         | PASS   |                                          |
| `build_rcc.py --help`             | PASS   |                                          |
| `format_reasoning_output.py --help` | PASS |                                          |
| `run_fimo_scan.py --selfcheck`    | PASS   | CSV, FASTA, single-seq, filter/dedup OK  |
| `build_rcc.py --selfcheck`        | PASS   | GC, grammar, synergy, clustering OK      |
| `format_reasoning_output.py --selfcheck` | PASS | Convert, validate, reject-bad all OK |
| `fetch_jaspar.py --use-bundled`   | PASS   | 2489 motifs from bundled MEME            |
| `fetch_jaspar.py --selfcheck`     | PASS   | MEME validated, TRANSFAC optional         |
| Lite path: lite input → RCC → convert → validate | PASS | Expression level 2, 75% motif coverage |
| Full path: bundled MEME → FIMO CSV scan | PASS | 16388 raw hits → 12+15 filtered hits   |
| Full path: FIMO FASTA scan        | PASS   | 7840 raw hits                            |
| Full path: single `--sequence`    | PASS   | 851 raw hits → 12 filtered hits          |
| Full path: FIMO → build_rcc       | PASS   | 2 RCCs with grammar tags                 |

### Known limitations and assumptions

1. **TRANSFAC metadata optional.** The bundled `data/jaspar2026_combined.meme`
   does not include TF family/class annotations. Without a TRANSFAC file,
   motif names fall back to MEME header IDs (e.g., `"1"`, `"2"`) and
   `tf_family` shows `"Unknown"`. To get proper TF annotations, provide a
   TRANSFAC file via `--transfac-file` or `fetch_jaspar.py --transfac-file`.

2. **pymemesuite required for full mode.** The FIMO scan in full mode depends
   on `pymemesuite`. Lite mode (pre-computed motif hits) works without it.

3. **No hardcoded paths.** All file paths are passed via CLI arguments.

4. **Expression level in toy test.** The toy reasoning JSON is synthetic and
   deterministic — it does not call any LLM. Real reasoning requires the
   agent (see `agents/openai.yaml`).

### Reproduce the tests

All commands assume you are in the `jaspar-cre-reasoner/` directory with
the `reglm-2-5` conda environment activated:

```bash
conda activate reglm-2-5

# 1. Self-checks (no external files needed)
python scripts/run_fimo_scan.py --selfcheck
python scripts/build_rcc.py --selfcheck
python scripts/format_reasoning_output.py --selfcheck

# 2. Prepare bundled JASPAR matrices
python scripts/fetch_jaspar.py --output-dir tests/jaspar_matrices --use-bundled
python scripts/fetch_jaspar.py --output-dir tests/jaspar_matrices --selfcheck

# 3. Full path: FIMO scan (CSV input)
python scripts/run_fimo_scan.py \
  --sequences-file tests/toy_sequences.csv \
  --meme-file tests/jaspar_matrices/jaspar2026_vertebrates.meme \
  --output-file tests/output_fimo_hits.json

# 4. Full path: FIMO scan (FASTA input)
python scripts/run_fimo_scan.py \
  --sequences-file tests/toy_sequences.fa \
  --meme-file tests/jaspar_matrices/jaspar2026_vertebrates.meme \
  --output-file tests/output_fimo_fasta.json

# 5. Full path: single sequence
python scripts/run_fimo_scan.py \
  --sequence GCTAGGCAGTGCAGCTGTCAGGATAAACCTGTCAGATGGCACTGATAACTGCTGCTATCGATGCAATCGGATCAGTCTAGGCTAGATCGCGATAGCTAGCGGCATCGATATCGCTAGCGATCGATCGCAATCGATCGATATCAGCTGGATCGCATAGCTAGATCGATCGCTAGCGATGCATCGGATCAATCGATCGATCG \
  --seq-id single_test \
  --meme-file tests/jaspar_matrices/jaspar2026_vertebrates.meme \
  --output-file tests/output_fimo_single.json

# 6. Full path: build RCC from FIMO output
python scripts/build_rcc.py \
  --motif-hits-file tests/output_fimo_hits.json \
  --cell-type K562 \
  --output-file tests/output_rcc_full.json

# 7. Lite path: build RCC from pre-computed hits
python scripts/build_rcc.py \
  --motif-hits-file tests/toy_lite_input.json \
  --lite --cell-type K562 \
  --output-file tests/output_rcc_lite.json

# 8. Convert reasoning JSON → <think> format
python scripts/format_reasoning_output.py \
  --mode convert \
  --reasoning-json tests/toy_reasoning.json \
  --rcc-file tests/output_rcc_lite.json \
  --seq-id toy_lite_001 \
  --output-file tests/output_converted.json

# 9. Extract text and validate
python -c "
import json
with open('tests/output_converted.json') as f:
    d = json.load(f)
with open('tests/output_converted_text.txt', 'w') as f:
    f.write(d['formatted_text'])
"
python scripts/format_reasoning_output.py \
  --mode validate \
  --reasoning-text tests/output_converted_text.txt \
  --rcc-file tests/output_rcc_lite.json \
  --seq-id toy_lite_001 \
  --output-file tests/output_validated.json
```

## References

- R³LM: Reasoning Regression Reward Language Model for interpretable
  regulatory DNA activity prediction.
- JASPAR 2026: The open-access database of transcription factor binding
  profiles (https://jaspar.elixir.no/).
- FIMO: Find Individual Motif Occurrences, from the MEME Suite
  (https://meme-suite.org/meme/tools/fimo).
