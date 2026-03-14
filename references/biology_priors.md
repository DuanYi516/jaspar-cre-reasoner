# Cell-Type Biological Priors for CRE Reasoning

This document contains the biological prior knowledge injected into RCC
construction and LLM reasoning. These priors are derived from published
literature and the JASPAR/TRANSFAC TF annotation databases.

---

## Supported Cell Types

| Cell Type | Lineage                           | Key TF Drivers                          | Status       |
|-----------|-----------------------------------|-----------------------------------------|--------------|
| K562      | Erythroid / Megakaryocytic (CML)  | GATA1, TAL1, KLF1, FLI1, RUNX1         | First-class  |
| HepG2     | Hepatocellular carcinoma          | HNF4A, FOXA1/2, CEBPA, HNF1A, ONECUT1  | Supported    |
| SK-N-SH   | Neuroblastoma (neural crest)      | PHOX2B, HAND2, GATA3, ISL1, ASCL1      | Supported    |

---

## K562 (First-Class Supported)

**Lineage:** Chronic Myelogenous Leukemia — Erythroid/Megakaryocytic

### Key Transcription Factor Drivers

| TF      | Family             | Role                                          |
|---------|--------------------|-----------------------------------------------|
| GATA1   | GATA (C4 zinc finger) | Master erythroid regulator; activates globin genes |
| TAL1    | bHLH               | E-box binding; cooperates with GATA1 via LDB1/LMO2 |
| KLF1    | Krueppel-like (C2H2 ZF) | Erythroid-specific activator; beta-globin locus |
| FLI1    | ETS                 | Megakaryocyte differentiation; dual role        |
| RUNX1   | Runt                | Hematopoietic stem cell → erythroid commitment  |

### Known Cooperative Grammar

- **GATA1–TAL1 complex:** TAL1 binds an E-box motif located ~9–40 bp upstream
  of a GATA motif. This spacing recruits the LDB1/LMO2 bridging complex,
  producing high enhancer activity. Disruption of either motif or spacing
  outside the 9–40 bp window significantly reduces activity.
- **GATA1–KLF1 co-binding:** GATA1 and KLF1 frequently co-occupy enhancers in
  erythroid cells, with spacing typically 5–50 bp. Their co-presence is a
  strong indicator of erythroid-specific enhancer identity.
- **ETS family role:** FLI1 and other ETS factors (e.g., ERG) mark
  megakaryocytic enhancers. In K562 (erythroid/megakaryocytic dual potential),
  ETS motifs can either activate or modulate depending on partner TFs.

### Chromatin Context

- GC content > 0.55 strongly correlates with DNase I hypersensitive sites and
  open chromatin in K562.
- H3K4me1 and H3K27ac marks at GATA1-occupied sites indicate active enhancers.
- CpG O/E ratio > 0.6 in enhancer regions suggests potential CpG island
  proximity or demethylation.

---

## HepG2

**Lineage:** Hepatocellular carcinoma (liver)

### Key Transcription Factor Drivers

| TF       | Family          | Role                                          |
|----------|-----------------|-----------------------------------------------|
| HNF4A    | Nuclear receptor | Master hepatocyte regulator; binds DR1 elements |
| FOXA1/2  | Forkhead         | Pioneer factor; opens nucleosomal DNA           |
| CEBPA    | bZIP             | Liver-enriched; cooperates with HNF4A           |
| HNF1A    | Homeobox (POU)   | Hepatocyte nuclear factor; metabolic genes       |
| ONECUT1  | CUT-Homeobox     | Also known as HNF6; bile duct / hepatocyte dual |

### Known Cooperative Grammar

- **FOXA pioneer model:** FOXA1/2 bind nucleosomal DNA to open chromatin,
  enabling HNF4A and CEBPA to access adjacent motifs. The canonical grammar
  places FOXA motifs 5–60 bp from HNF4A/CEBPA sites.
- **Cross-family synergy:** Nuclear receptors (HNF4A) + Forkhead (FOXA) + bZIP
  (CEBPA) represents the triple-factor liver enhancer signature. Finding all
  three families in one CRE strongly predicts high activity in HepG2.
- **HNF1A–HNF4A regulatory loop:** Both factors regulate each other's
  expression. Co-presence in a CRE suggests auto-regulatory enhancer logic.

### Chromatin Context

- Same GC > 0.55 rule applies for open chromatin association.
- Liver enhancers frequently show bimodal activity — either strongly active or
  silenced — driven by the all-or-none nature of pioneer factor engagement.

---

## SK-N-SH

**Lineage:** Neuroblastoma (neural crest–derived)

### Key Transcription Factor Drivers

| TF      | Family          | Role                                          |
|---------|-----------------|-----------------------------------------------|
| PHOX2B  | Homeobox (Paired) | Neural crest / sympathetic lineage master TF  |
| HAND2   | bHLH             | Sympathetic nervous system development          |
| GATA3   | GATA             | Neural crest specification; early lineage choice |
| ISL1    | LIM-Homeobox     | Motor neuron / sympathetic neuron identity       |
| ASCL1   | bHLH             | Proneural factor; neuronal differentiation       |

### Known Cooperative Grammar

- **bHLH–Homeobox CRC:** HAND2/ASCL1 bind E-box motifs paired with PHOX2B/ISL1
  homeodomain motifs. This bHLH + Homeobox grammar maintains the Core
  Regulatory Circuitry (CRC) of the adrenergic neuronal lineage.
- **Super-enhancer occupancy:** PHOX2B and HAND2 co-occupy super-enhancers
  that define neuroblastoma cell identity. Dense clustering of their motifs
  (≥3 within 100 bp) is a strong predictor of high activity.

### Chromatin Context

- GC > 0.55 correlates with open chromatin as in other cell types.
- Neural enhancers may show lower overall GC compared to liver enhancers,
  reflecting differences in regulatory architecture.

---

## Expression Level Scale (All Cell Types)

| Level | Label          | Biological Interpretation                              |
|-------|----------------|--------------------------------------------------------|
| 0     | Inactive       | Silenced region; closed chromatin or repressive marks  |
| 1     | Low            | Weak enhancer; partial motif complement or mismatch    |
| 2     | Moderate       | Functional enhancer; coherent grammar, some drivers    |
| 3     | Highly Active  | Strong enhancer; full driver complement + synergy      |

---

## GC Content Interpretation Rules

These rules apply uniformly across cell types and are used as Step 1 in
the reasoning protocol:

| GC Range  | Interpretation                                              |
|-----------|-------------------------------------------------------------|
| > 0.55    | High — correlates with open chromatin / DNase HS sites       |
| 0.45–0.55 | Moderate — neutral chromatin signal, typical genomic range   |
| < 0.45    | Low — may indicate AT-rich regulatory region or compaction   |

---

## Grammar Heuristic Rules

The following rule-based heuristics are computed in `scripts/build_rcc.py`
and exposed as grammar tags T(S) in the RCC:

1. **Family co-occurrence:** Count distinct TF families represented in the
   motif hit table. Multi-family representation suggests combinatorial
   regulation.

2. **Driver coverage:** Fraction of cell-type key driver TFs found among
   motif hits. Higher coverage → stronger regulatory signal.

3. **Motif clustering:** Groups of ≥2 motifs whose start positions are
   within 50 bp. Clusters indicate potential regulatory modules.

4. **Synergy candidates:** Motif pairs matching known synergistic spacing
   rules (cell-type-specific, see tables above).

5. **Composite elements:** Heterotypic motif pairs with gap ≤ 15 bp,
   suggesting direct composite regulatory elements.

6. **Motif density:** Number of filtered motif hits per 100 bp of sequence
   span. Higher density correlates with enhancer activity.
