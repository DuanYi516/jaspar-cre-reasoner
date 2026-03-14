"""
Fetch or prepare local JASPAR motif resources.

Supports three modes:
  1. Download from JASPAR 2026 API (default, requires internet)
  2. Use user-provided local MEME/TRANSFAC files (--meme-file / --transfac-file)
  3. Use the bundled MEME file shipped with this project (data/jaspar2026_combined.meme)

Example CLI usage:

  # Download fresh from JASPAR (internet required)
  python scripts/fetch_jaspar.py --output-dir ./jaspar_matrices

  # Offline: point to existing local files
  python scripts/fetch_jaspar.py --output-dir ./jaspar_matrices \\
      --meme-file /path/to/my.meme --transfac-file /path/to/my.transfac

  # Use bundled MEME (no TRANSFAC metadata — names from MEME headers only)
  python scripts/fetch_jaspar.py --output-dir ./jaspar_matrices --use-bundled

  # Self-check: validate an existing output directory
  python scripts/fetch_jaspar.py --output-dir ./jaspar_matrices --selfcheck
"""

import argparse
import hashlib
import os
import shutil
import sys
import urllib.request
from pathlib import Path

JASPAR_DOWNLOAD_URLS = {
    "meme": (
        "https://jaspar.elixir.no/download/data/2026/CORE/"
        "JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt"
    ),
    "transfac": (
        "https://jaspar.elixir.no/download/data/2026/CORE/"
        "JASPAR2026_CORE_vertebrates_non-redundant_pfms_transfac.txt"
    ),
}

EXPECTED_FILES = {
    "meme": "jaspar2026_vertebrates.meme",
    "transfac": "jaspar2026_vertebrates.transfac",
}

BUNDLED_MEME = Path(__file__).resolve().parent.parent / "data" / "jaspar2026_combined.meme"


def sha256_file(path: str) -> str:
    """Compute SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def count_meme_motifs(path: str) -> int:
    """Return the number of MOTIF entries in a MEME-format file."""
    count = 0
    with open(path) as f:
        for line in f:
            if line.startswith("MOTIF"):
                count += 1
    return count


def count_transfac_blocks(path: str) -> int:
    """Return the number of // delimiters in a TRANSFAC-format file."""
    count = 0
    with open(path) as f:
        for line in f:
            if line.strip() == "//":
                count += 1
    return count


def _download(url: str, dest: str, desc: str) -> None:
    if os.path.exists(dest):
        size_mb = os.path.getsize(dest) / (1024 * 1024)
        print(f"[cache hit] {desc}: {dest} ({size_mb:.1f} MB)")
        return

    print(f"[download]  {desc}: {url}")
    try:
        urllib.request.urlretrieve(url, dest)
        size_mb = os.path.getsize(dest) / (1024 * 1024)
        print(f"[ok]        saved {dest} ({size_mb:.1f} MB)")
    except Exception as e:
        print(f"[error]     failed to download {desc}: {e}", file=sys.stderr)
        raise


def fetch_jaspar(
    output_dir: str = "./jaspar_matrices",
    meme_file: str = None,
    transfac_file: str = None,
    use_bundled: bool = False,
) -> dict:
    """
    Prepare JASPAR motif matrix files in output_dir.

    Priority:
      1. If meme_file/transfac_file given → copy/symlink them into output_dir.
      2. If --use-bundled → copy data/jaspar2026_combined.meme.
      3. Otherwise → download from JASPAR website (cached).

    Returns dict with 'meme' and optionally 'transfac' paths + motif counts.
    """
    os.makedirs(output_dir, exist_ok=True)
    results = {}

    # --- MEME file ---
    meme_dest = os.path.join(output_dir, EXPECTED_FILES["meme"])

    if meme_file:
        if not os.path.isfile(meme_file):
            raise FileNotFoundError(f"User-provided MEME file not found: {meme_file}")
        shutil.copy2(meme_file, meme_dest)
        print(f"[local]     copied MEME: {meme_file} → {meme_dest}")
    elif use_bundled:
        if not BUNDLED_MEME.is_file():
            raise FileNotFoundError(
                f"Bundled MEME file not found at {BUNDLED_MEME}. "
                "Re-clone the repository or provide --meme-file."
            )
        shutil.copy2(str(BUNDLED_MEME), meme_dest)
        print(f"[bundled]   copied MEME: {BUNDLED_MEME} → {meme_dest}")
    else:
        _download(JASPAR_DOWNLOAD_URLS["meme"], meme_dest, "JASPAR 2026 MEME")

    n_meme = count_meme_motifs(meme_dest)
    print(f"[validate]  {n_meme} motifs in MEME file")
    results["meme"] = meme_dest
    results["meme_count"] = n_meme

    # --- TRANSFAC file (optional — not available in bundled mode) ---
    transfac_dest = os.path.join(output_dir, EXPECTED_FILES["transfac"])

    if transfac_file:
        if not os.path.isfile(transfac_file):
            raise FileNotFoundError(f"User-provided TRANSFAC file not found: {transfac_file}")
        shutil.copy2(transfac_file, transfac_dest)
        print(f"[local]     copied TRANSFAC: {transfac_file} → {transfac_dest}")
        n_tf = count_transfac_blocks(transfac_dest)
        print(f"[validate]  {n_tf} motif blocks in TRANSFAC file")
        results["transfac"] = transfac_dest
        results["transfac_count"] = n_tf
    elif use_bundled:
        print("[info]      no TRANSFAC in bundled mode — TF family metadata "
              "will fall back to MEME headers / 'Unknown'")
        results["transfac"] = None
        results["transfac_count"] = 0
    else:
        _download(JASPAR_DOWNLOAD_URLS["transfac"], transfac_dest, "JASPAR 2026 TRANSFAC")
        n_tf = count_transfac_blocks(transfac_dest)
        print(f"[validate]  {n_tf} motif blocks in TRANSFAC file")
        results["transfac"] = transfac_dest
        results["transfac_count"] = n_tf

    # --- Checksums ---
    checksum_path = os.path.join(output_dir, "checksums.txt")
    with open(checksum_path, "w") as f:
        for key in ("meme", "transfac"):
            p = results.get(key)
            if p and os.path.isfile(p):
                h = sha256_file(p)
                f.write(f"{h}  {os.path.basename(p)}\n")
                results[f"{key}_sha256"] = h
    print(f"[done]      checksums → {checksum_path}")
    return results


def selfcheck(output_dir: str) -> bool:
    """Verify that output_dir contains valid MEME (and optionally TRANSFAC) files."""
    ok = True
    meme_path = os.path.join(output_dir, EXPECTED_FILES["meme"])
    if os.path.isfile(meme_path):
        n = count_meme_motifs(meme_path)
        print(f"[selfcheck] MEME: {meme_path} — {n} motifs ({'OK' if n > 0 else 'EMPTY'})")
        if n == 0:
            ok = False
    else:
        print(f"[selfcheck] MEME: MISSING ({meme_path})")
        ok = False

    transfac_path = os.path.join(output_dir, EXPECTED_FILES["transfac"])
    if os.path.isfile(transfac_path):
        n = count_transfac_blocks(transfac_path)
        print(f"[selfcheck] TRANSFAC: {transfac_path} — {n} blocks ({'OK' if n > 0 else 'EMPTY'})")
        if n == 0:
            ok = False
    else:
        print(f"[selfcheck] TRANSFAC: not present (optional in bundled mode)")

    print(f"[selfcheck] {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    parser = argparse.ArgumentParser(
        description="Fetch or prepare local JASPAR 2026 motif resources.",
        epilog=(
            "Examples:\n"
            "  %(prog)s --output-dir ./jaspar_matrices\n"
            "  %(prog)s --output-dir ./jm --meme-file /data/my.meme --transfac-file /data/my.transfac\n"
            "  %(prog)s --output-dir ./jm --use-bundled\n"
            "  %(prog)s --output-dir ./jm --selfcheck\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--output-dir", default="./jaspar_matrices",
        help="Directory to store matrix files (default: ./jaspar_matrices)",
    )
    parser.add_argument(
        "--meme-file", default=None,
        help="Path to a local MEME-format motif file (offline mode)",
    )
    parser.add_argument(
        "--transfac-file", default=None,
        help="Path to a local TRANSFAC-format metadata file (offline mode)",
    )
    parser.add_argument(
        "--use-bundled", action="store_true",
        help="Use the MEME file bundled with this project (data/jaspar2026_combined.meme)",
    )
    parser.add_argument(
        "--selfcheck", action="store_true",
        help="Validate existing files in output-dir and exit",
    )
    args = parser.parse_args()

    if args.selfcheck:
        ok = selfcheck(args.output_dir)
        sys.exit(0 if ok else 1)

    results = fetch_jaspar(
        output_dir=args.output_dir,
        meme_file=args.meme_file,
        transfac_file=args.transfac_file,
        use_bundled=args.use_bundled,
    )

    print(f"\nFiles ready:")
    print(f"  MEME:     {results['meme']} ({results['meme_count']} motifs)")
    if results.get("transfac"):
        print(f"  TRANSFAC: {results['transfac']} ({results['transfac_count']} blocks)")
    else:
        print(f"  TRANSFAC: (not available)")


if __name__ == "__main__":
    main()
