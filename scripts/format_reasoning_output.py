"""
Format and validate CRE reasoning output.

Two primary functions:
  1. CONVERT: Take structured reasoning JSON (with reasoning_steps array and
     conclusion) and render it into the training-style <think>...</think> +
     ### Conclusion format.
  2. VALIDATE: Take raw <think> text and check schema compliance (think block,
     step count, motif citation coverage, expression level).

Example CLI usage:

  # Convert reasoning JSON → <think> format
  python scripts/format_reasoning_output.py \\
      --mode convert \\
      --reasoning-json reasoning_raw.json \\
      --rcc-file rcc_output.json \\
      --output-file training_output.json

  # Validate existing <think>-format text
  python scripts/format_reasoning_output.py \\
      --mode validate \\
      --reasoning-text reasoning.txt \\
      --rcc-file rcc_output.json \\
      --output-file validated.json

  # Self-check
  python scripts/format_reasoning_output.py --selfcheck
"""

import argparse
import json
import os
import re
import sys
from typing import Any, Dict, List, Optional, Tuple


EXPRESSION_LABELS = {
    0: "Inactive",
    1: "Low",
    2: "Moderate",
    3: "Highly Active",
}

RE_THINK_BLOCK = re.compile(r"<think>(.*?)</think>", re.DOTALL)
RE_STEP = re.compile(r"Step\s+(\d+)\s*:\s*(.+?)(?=Step\s+\d+\s*:|$)", re.DOTALL)
RE_EXPRESSION_LEVEL = re.compile(r"Expression\s+Level\s*:\s*(\d)", re.IGNORECASE)
RE_CONCLUSION = re.compile(r"###?\s*Conclusion\s*:?\s*(.*)", re.DOTALL | re.IGNORECASE)


# =========================================================================
# CONVERT: reasoning JSON → <think> training format
# =========================================================================

def convert_reasoning_json_to_think(
    reasoning_data: Dict[str, Any],
    rcc_data: Dict[str, Any] = None,
) -> Dict[str, Any]:
    """
    Convert a structured reasoning JSON (Claude-style output with
    reasoning.reasoning_steps and reasoning.conclusion) into the
    <think>Step 1:...Step N:</think> + ### Conclusion format used for
    R³LM training.

    Accepts two JSON structures:
      A) {"reasoning": {"reasoning_steps": [...], "conclusion": "..."}, ...}
      B) {"reasoning_steps": [...], "conclusion": "...", ...}

    Returns a dict with 'formatted_text', 'message' (chat-style),
    and 'expression_level'.
    """
    reasoning = reasoning_data.get("reasoning", reasoning_data)
    steps = reasoning.get("reasoning_steps", [])
    conclusion = reasoning.get("conclusion", "")
    labels = reasoning.get("labels", {})

    # Build <think> block
    think_lines = ["<think>"]
    for i, step in enumerate(steps, 1):
        if isinstance(step, str):
            clean = step.split(":", 1)[-1].strip() if ":" in step else step
            think_lines.append(f"Step {i}: {clean}")
        elif isinstance(step, dict):
            content = step.get("content", step.get("text", str(step)))
            think_lines.append(f"Step {i}: {content}")
    think_lines.append("</think>")

    # Append conclusion
    conclusion_text = conclusion.strip()
    level = _extract_level_from_conclusion(conclusion_text)
    if level is not None and f"Expression Level" not in conclusion_text:
        conclusion_text = (
            f"Expression Level: {level} — {EXPRESSION_LABELS.get(level, 'Unknown')}\n"
            + conclusion_text
        )

    formatted = "\n".join(think_lines) + f"\n\n### Conclusion:\n{conclusion_text}"

    # Build chat message format (for SFT training)
    system_content = (
        "You are a computational regulatory genomics expert specializing in "
        f"{rcc_data.get('cell_type', 'K562') if rcc_data else 'K562'} cell line biology.\n"
        "Your task is to analyze the provided DNA sequence features and transcription "
        "factor (TF) motifs to predict the gene expression level (0-3).\n"
        "Provide a step-by-step reasoning chain explaining the biological mechanism."
    )

    rcc_prompt = ""
    if rcc_data:
        rcc_prompt = rcc_data.get("rcc_prompt", "")

    message = [
        {"role": "system", "content": system_content},
        {"role": "user", "content": rcc_prompt},
        {"role": "assistant", "content": formatted},
    ]

    return {
        "formatted_text": formatted,
        "message": message,
        "expression_level": level,
        "expression_label": EXPRESSION_LABELS.get(level) if level is not None else None,
    }


def _extract_level_from_conclusion(text: str) -> Optional[int]:
    """Try to extract expression level (0-3) from conclusion text."""
    m = RE_EXPRESSION_LEVEL.search(text)
    if m:
        return int(m.group(1))
    for level in range(4):
        if EXPRESSION_LABELS[level].lower() in text.lower():
            return level
    for level in range(4):
        if str(level) in text and any(
            kw in text.lower() for kw in ("level", "expression", "score", "activity")
        ):
            return level
    return None


# =========================================================================
# VALIDATE: <think>-format text → parsed + validated output
# =========================================================================

def validate_think_block(text: str) -> Tuple[bool, str, Optional[str]]:
    """Check for a well-formed <think>...</think> block."""
    match = RE_THINK_BLOCK.search(text)
    if match is None:
        return False, "Missing <think>...</think> block", None
    return True, "ok", match.group(1).strip()


def validate_steps(think_content: str) -> Tuple[bool, str, List[dict]]:
    """Extract and validate numbered reasoning steps (expect 5–7)."""
    steps = []
    for m in RE_STEP.finditer(think_content):
        steps.append({
            "step_number": int(m.group(1)),
            "content": m.group(2).strip(),
        })

    if len(steps) < 5:
        return False, f"Too few reasoning steps ({len(steps)}; need 5–7)", steps
    if len(steps) > 7:
        return False, f"Too many reasoning steps ({len(steps)}; need 5–7)", steps

    expected = list(range(1, len(steps) + 1))
    actual = [s["step_number"] for s in steps]
    if actual != expected:
        return False, f"Step numbering is non-sequential: {actual}", steps

    return True, "ok", steps


def validate_conclusion(text: str) -> Tuple[bool, str, Optional[int], Optional[str]]:
    """Check for a conclusion section with an expression level."""
    conclusion_match = RE_CONCLUSION.search(text)
    if conclusion_match is None:
        level_match = RE_EXPRESSION_LEVEL.search(text)
        if level_match is None:
            return False, "No conclusion or expression level found", None, None
        level = int(level_match.group(1))
        if level not in EXPRESSION_LABELS:
            return False, f"Expression level {level} out of range (0–3)", None, None
        return True, "ok (inline level only)", level, ""

    conclusion_text = conclusion_match.group(1).strip()
    level_match = RE_EXPRESSION_LEVEL.search(conclusion_text)
    if level_match is None:
        level_match = RE_EXPRESSION_LEVEL.search(text)
    if level_match is None:
        return False, "Conclusion found but no expression level", None, conclusion_text

    level = int(level_match.group(1))
    if level not in EXPRESSION_LABELS:
        return False, f"Expression level {level} out of range (0–3)", None, conclusion_text

    return True, "ok", level, conclusion_text


def compute_motif_coverage(
    rcc_motifs: List[dict],
    reasoning_text: str,
) -> Dict[str, Any]:
    """Fraction of RCC motif names referenced in the reasoning text."""
    if not rcc_motifs:
        return {"coverage": 1.0, "cited": [], "uncited": []}

    text_upper = reasoning_text.upper()
    cited, uncited = [], []
    for m in rcc_motifs:
        name = m.get("name", "")
        if name.upper() in text_upper:
            cited.append(name)
        else:
            uncited.append(name)

    total = len(cited) + len(uncited)
    return {
        "coverage": round(len(cited) / total, 3) if total else 1.0,
        "cited": cited,
        "uncited": uncited,
    }


def validate_reasoning(
    reasoning_text: str,
    rcc_data: Dict[str, Any],
) -> Dict[str, Any]:
    """Run all validation checks on <think>-format reasoning text."""
    report: Dict[str, Any] = {"valid": True, "checks": {}}

    ok, msg, think_content = validate_think_block(reasoning_text)
    report["checks"]["think_block"] = {"pass": ok, "message": msg}
    if not ok:
        report["valid"] = False
        report["think_content"] = None
        report["steps"] = []
        report["expression_level"] = None
        report["conclusion_text"] = None
        report["motif_coverage"] = {"coverage": 0.0}
        return report

    report["think_content"] = think_content

    ok, msg, steps = validate_steps(think_content)
    report["checks"]["steps"] = {"pass": ok, "message": msg, "count": len(steps)}
    report["steps"] = steps
    if not ok:
        report["valid"] = False

    ok, msg, level, conclusion = validate_conclusion(reasoning_text)
    report["checks"]["conclusion"] = {"pass": ok, "message": msg}
    report["expression_level"] = level
    report["expression_label"] = EXPRESSION_LABELS.get(level, "Unknown") if level is not None else None
    report["conclusion_text"] = conclusion
    if not ok:
        report["valid"] = False

    rcc_motifs = rcc_data.get("motif_evidence", [])
    coverage = compute_motif_coverage(rcc_motifs, reasoning_text)
    report["motif_coverage"] = coverage
    report["checks"]["motif_coverage"] = {
        "pass": coverage["coverage"] >= 0.5,
        "message": f"{coverage['coverage']:.0%} of RCC motifs cited",
    }

    return report


def format_validated_output(
    rcc_data: Dict[str, Any],
    reasoning_text: str,
    report: Dict[str, Any],
) -> Dict[str, Any]:
    """Assemble the final validated output JSON."""
    return {
        "seq_id": rcc_data.get("seq_id"),
        "cell_type": rcc_data.get("cell_type"),
        "rcc_prompt": rcc_data.get("rcc_prompt"),
        "reasoning": {
            "raw_text": reasoning_text,
            "think_content": report.get("think_content"),
            "steps": report.get("steps", []),
            "conclusion": report.get("conclusion_text"),
        },
        "prediction": {
            "expression_level": report.get("expression_level"),
            "expression_label": report.get("expression_label"),
        },
        "validation": {
            "valid": report["valid"],
            "checks": report["checks"],
            "motif_coverage": report["motif_coverage"],
        },
    }


# =========================================================================
# Self-check
# =========================================================================

def selfcheck() -> bool:
    """Test both convert and validate paths with synthetic data."""
    print("=== selfcheck: format_reasoning_output.py ===")
    ok = True

    # --- Test convert ---
    reasoning_json = {
        "reasoning": {
            "reasoning_steps": [
                "Step 1: GC content is 0.58, high, indicating open chromatin",
                "Step 2: GATA1 (score 14.2) is the top driver motif",
                "Step 3: GATA and bHLH families present — erythroid signature",
                "Step 4: GATA1-TAL1 spacing is 22 bp (within 9-40 bp window)",
                "Step 5: No additional synergistic pairs found",
                "Step 6: Strong driver coverage with canonical grammar",
                "Step 7: Predicted moderate activity",
            ],
            "conclusion": "Expression Level: 2 — Moderate. GATA1-TAL1 cooperative grammar.",
            "labels": {"tfs": ["GATA1", "TAL1"]},
        }
    }
    rcc_mock = {
        "cell_type": "K562",
        "rcc_prompt": "Context:\n- Cell Type: K562 ...",
        "motif_evidence": [
            {"name": "GATA1", "tf_family": "GATA", "score": 14.2,
             "start": 10, "end": 20, "strand": "+", "pvalue": 1e-6},
            {"name": "TAL1", "tf_family": "bHLH", "score": 12.0,
             "start": 32, "end": 44, "strand": "+", "pvalue": 5e-6},
        ],
    }

    converted = convert_reasoning_json_to_think(reasoning_json, rcc_mock)
    assert "<think>" in converted["formatted_text"]
    assert "</think>" in converted["formatted_text"]
    assert "### Conclusion:" in converted["formatted_text"]
    assert converted["expression_level"] == 2
    assert len(converted["message"]) == 3
    print(f"  ✓ Convert: {len(converted['formatted_text'])} chars, "
          f"level={converted['expression_level']}")

    # --- Test validate on the converted output ---
    report = validate_reasoning(converted["formatted_text"], rcc_mock)
    assert report["valid"], f"Validation failed: {report['checks']}"
    assert report["expression_level"] == 2
    assert report["motif_coverage"]["coverage"] >= 0.5
    print(f"  ✓ Validate: valid={report['valid']}, "
          f"steps={report['checks']['steps']['count']}, "
          f"coverage={report['motif_coverage']['coverage']:.0%}")

    # --- Test validate failure (too few steps) ---
    bad_text = "<think>\nStep 1: only one step\n</think>\n### Conclusion:\nExpression Level: 1"
    bad_report = validate_reasoning(bad_text, rcc_mock)
    assert not bad_report["valid"]
    print(f"  ✓ Bad input rejected: {bad_report['checks']['steps']['message']}")

    # --- Test convert with flat structure ---
    flat_json = {
        "reasoning_steps": ["GC high", "GATA1 found", "TAL1 found",
                            "Spacing ok", "Synergy", "Integrate", "Level 2"],
        "conclusion": "Expression Level: 2 — Moderate",
    }
    flat_out = convert_reasoning_json_to_think(flat_json)
    assert flat_out["expression_level"] == 2
    print(f"  ✓ Flat JSON convert: level={flat_out['expression_level']}")

    print(f"=== selfcheck: {'PASS' if ok else 'FAIL'} ===")
    return ok


# =========================================================================
# CLI
# =========================================================================

def _load_rcc(path: str, seq_id: str = None) -> Dict[str, Any]:
    """Load a single RCC record from a file (may contain multiple records)."""
    with open(path) as f:
        data = json.load(f)

    if seq_id and seq_id in data:
        return data[seq_id]
    if isinstance(data, dict) and "seq_id" in data:
        return data
    if isinstance(data, dict):
        first_key = next(iter(data))
        print(f"No --seq-id given; using first entry: {first_key}")
        return data[first_key]
    raise ValueError(f"Cannot determine RCC record in {path}")


def main():
    parser = argparse.ArgumentParser(
        description="Convert or validate CRE reasoning output.",
        epilog=(
            "Examples:\n"
            "  %(prog)s --mode convert --reasoning-json raw.json --rcc-file rcc.json\n"
            "  %(prog)s --mode validate --reasoning-text output.txt --rcc-file rcc.json\n"
            "  %(prog)s --selfcheck\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--mode", choices=["convert", "validate"],
        help="'convert': JSON→<think> format; 'validate': check <think> text",
    )
    parser.add_argument("--reasoning-json", help="Input reasoning JSON (for convert mode)")
    parser.add_argument("--reasoning-text", help="Input <think> text or .txt file (for validate mode)")
    parser.add_argument("--rcc-file", help="Path to RCC JSON")
    parser.add_argument("--seq-id", default=None, help="Specific seq_id if RCC has multiple records")
    parser.add_argument("--output-file", default="./reasoning_output.json", help="Output JSON path")
    parser.add_argument("--selfcheck", action="store_true", help="Run self-check and exit")
    args = parser.parse_args()

    if args.selfcheck:
        ok = selfcheck()
        sys.exit(0 if ok else 1)

    if not args.mode:
        parser.error("--mode is required (convert or validate), or use --selfcheck")

    rcc_data = {}
    if args.rcc_file:
        rcc_data = _load_rcc(args.rcc_file, args.seq_id)

    os.makedirs(os.path.dirname(os.path.abspath(args.output_file)) or ".", exist_ok=True)

    if args.mode == "convert":
        if not args.reasoning_json:
            parser.error("--reasoning-json is required in convert mode")
        with open(args.reasoning_json) as f:
            reasoning_data = json.load(f)
        result = convert_reasoning_json_to_think(reasoning_data, rcc_data)
        with open(args.output_file, "w") as f:
            json.dump(result, f, indent=2)
        print(f"[convert] → {args.output_file} (level={result['expression_level']})")

    elif args.mode == "validate":
        if not args.reasoning_text:
            parser.error("--reasoning-text is required in validate mode")
        if os.path.isfile(args.reasoning_text):
            with open(args.reasoning_text) as f:
                text = f.read()
        else:
            text = args.reasoning_text

        report = validate_reasoning(text, rcc_data)
        output = format_validated_output(rcc_data, text, report)
        with open(args.output_file, "w") as f:
            json.dump(output, f, indent=2)

        status = "PASS" if report["valid"] else "FAIL"
        print(f"[{status}] Validation → {args.output_file}")
        for name, check in report["checks"].items():
            flag = "✓" if check["pass"] else "✗"
            print(f"  {flag} {name}: {check['message']}")

        if not report["valid"]:
            sys.exit(1)


if __name__ == "__main__":
    main()
