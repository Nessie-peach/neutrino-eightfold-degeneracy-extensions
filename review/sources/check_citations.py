import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REVIEW_DIR = ROOT.parent
ARTICLE = REVIEW_DIR / "neutrino-oscillation-status-2026-12.md"
MANIFEST = ROOT / "manifest.json"
OUTPUT = REVIEW_DIR / "results" / "citation_audit.json"

KEY_RE = re.compile(r"^(NF7|NF6|B26|JUNO26|ATM26|T2KNOvA25|Dolan26|DUNE25|BMV02)\b")
CITATION_RE = re.compile(r"\[((?:NF7|NF6|B26|JUNO26|ATM26|T2KNOvA25|Dolan26|DUNE25|BMV02)\b[^\]]*)\]")
PAGE_RE = re.compile(r"(?<![\w])p\.\s*(\d+)(?:\s*[–−-]\s*(\d+))?")


def pdf_page_count(path):
    result = subprocess.run(["pdfinfo", str(path)], capture_output=True, text=True, check=True)
    for line in result.stdout.splitlines():
        if line.startswith("Pages:"):
            return int(line.split()[1])
    raise RuntimeError(f"pdfinfo did not report a page count for {path}")


def main():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    key_to_pages = {}
    manifest_mismatches = []
    for entry in manifest["sources"]:
        pdf_path = ROOT / entry["local_pdf"]
        if not pdf_path.is_file():
            raise FileNotFoundError(f"missing source PDF: {pdf_path}; run fetch_sources.sh first")
        actual_pages = pdf_page_count(pdf_path)
        if actual_pages != entry["pages"]:
            manifest_mismatches.append({
                "key": entry["key"],
                "local_pdf": entry["local_pdf"],
                "manifest_pages": entry["pages"],
                "pdfinfo_pages": actual_pages,
            })
        key_to_pages[entry["key"]] = actual_pages
    text = ARTICLE.read_text(encoding="utf-8")

    citations = []
    for match in CITATION_RE.finditer(text):
        segment = match.group(1)
        current_key = None
        for part in segment.split(";"):
            part = part.strip()
            key_match = KEY_RE.match(part)
            if key_match:
                current_key = key_match.group(1)
            if current_key is None:
                continue
            for page_match in PAGE_RE.finditer(part):
                start = int(page_match.group(1))
                end = int(page_match.group(2)) if page_match.group(2) else start
                if end < start:
                    start, end = end, start
                citations.append({
                    "ref": current_key,
                    "pages": [start, end],
                    "raw": match.group(0),
                    "position": match.start(),
                })

    out_of_range = []
    per_ref = {key: {"citation_instances": 0, "page_refs": 0, "pages_used": set()} for key in key_to_pages}
    for item in citations:
        info = per_ref[item["ref"]]
        info["citation_instances"] += 1
        start, end = item["pages"]
        info["page_refs"] += end - start + 1
        info["pages_used"].update(range(start, end + 1))
        max_page = key_to_pages[item["ref"]]
        if start < 1 or end > max_page:
            out_of_range.append({
                "ref": item["ref"],
                "pages": [start, end],
                "pdf_pages": max_page,
                "raw": item["raw"],
                "offset": item["position"],
            })

    summary = {
        "article": ARTICLE.name,
        "manifest_sources": len(key_to_pages),
        "page_counts_source": "pdfinfo",
        "manifest_page_mismatches": manifest_mismatches,
        "citation_instances": len(citations),
        "total_page_refs": sum(item["page_refs"] for item in per_ref.values()),
        "out_of_range_count": len(out_of_range),
        "out_of_range": out_of_range,
        "per_reference": {
            key: {
                "pdf_pages": key_to_pages[key],
                "citation_instances": info["citation_instances"],
                "page_refs": info["page_refs"],
                "min_page_used": min(info["pages_used"]) if info["pages_used"] else None,
                "max_page_used": max(info["pages_used"]) if info["pages_used"] else None,
                "unique_pages_used": len(info["pages_used"]),
            }
            for key, info in per_ref.items()
        },
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print(f"citations parsed: {len(citations)} instances, {summary['total_page_refs']} page refs")
    for key, info in summary["per_reference"].items():
        print(
            f"  {key:11s} pdf_pages={info['pdf_pages']:3d} "
            f"instances={info['citation_instances']:3d} page_refs={info['page_refs']:3d} "
            f"range={info['min_page_used']}..{info['max_page_used']}"
        )
    if manifest_mismatches:
        print("MANIFEST PAGE COUNT MISMATCHES:")
        for item in manifest_mismatches:
            print(item)
        sys.exit(1)
    if out_of_range:
        print("OUT OF RANGE CITATIONS:")
        for item in out_of_range:
            print(item)
        sys.exit(1)
    print("all cited pages within source PDF page counts (verified by pdfinfo)")


if __name__ == "__main__":
    main()
