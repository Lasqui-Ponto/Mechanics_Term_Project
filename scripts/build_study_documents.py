"""Compile all four study documents from committed inputs, without a scan.

Requires latexmk, XeLaTeX, pdfinfo, and the fonts selected by the Korean TeX
sources.  Only the Python standard library is used.  Each document is built in
a fresh temporary directory, so existing tracked PDFs and auxiliary files
cannot make the check pass without compilation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
DOCUMENTS = (
    "thin_shell_report",
    "thin_shell_report_ko",
    "thin_shell_presentation",
    "thin_shell_presentation_ko",
)
REQUIRED_TOOLS = ("latexmk", "xelatex", "pdfinfo")


def run_command(command: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True,
                          encoding="utf-8", errors="replace", timeout=180,
                          check=False)


def final_log_issues(log: str) -> list[str]:
    """Inspect the final TeX pass, not transient first-pass console warnings."""
    patterns = (
        r"LaTeX Warning:[^\n]*undefined[^\n]*",
        r"Missing character:[^\n]*",
        r"LaTeX Font Warning:[^\n]*undefined[^\n]*",
    )
    return [match.group(0).strip() for pattern in patterns
            for match in re.finditer(pattern, log)]


def build_documents(study_dir: Path, output_dir: Path) -> dict:
    study_dir, output_dir = study_dir.resolve(), output_dir.resolve()
    pdf_dir, log_dir = output_dir / "pdfs", output_dir / "logs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "scope": "Compile committed TeX, numeric TeX inputs, and figures; no numerical scan or figure generation",
        "numerical_scan_executed": False,
        "github_sha": os.environ.get("GITHUB_SHA"),
        "documents": [],
    }
    for stem in DOCUMENTS:
        source = study_dir / f"{stem}.tex"
        destination = pdf_dir / f"{stem}.pdf"
        # Remove only this helper's previous output, never a tracked source PDF.
        destination.unlink(missing_ok=True)
        record = {"source": source.name, "status": "failed"}
        report["documents"].append(record)
        if not source.is_file():
            record["error"] = f"missing source: {source.name}"
            continue
        record["source_sha256"] = hashlib.sha256(source.read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory(prefix=f"{stem}-", dir=output_dir) as work:
            work_dir = Path(work)
            command = ["latexmk", "-xelatex", "-g", "-interaction=nonstopmode",
                       "-halt-on-error", "-file-line-error", "-no-shell-escape",
                       f"-outdir={work_dir.as_posix()}", source.name]
            try:
                result = run_command(command, study_dir)
                (log_dir / f"{stem}.console.log").write_text(result.stdout, encoding="utf-8")
                log_file = work_dir / f"{stem}.log"
                if log_file.exists():
                    shutil.copy2(log_file, log_dir / log_file.name)
                if result.returncode:
                    raise ValueError(f"latexmk exited with status {result.returncode}; see compiler logs")
                if not log_file.is_file():
                    raise ValueError("compiler did not produce a final TeX log")
                issues = final_log_issues(log_file.read_text(encoding="utf-8", errors="replace"))
                if issues:
                    record["log_issues"] = issues
                    raise ValueError("final TeX pass has undefined references or missing glyphs/fonts")
                built_pdf = work_dir / f"{stem}.pdf"
                if not built_pdf.is_file() or built_pdf.stat().st_size == 0:
                    raise ValueError("compiler did not produce a nonempty PDF")
                info = run_command(["pdfinfo", str(built_pdf)], study_dir)
                (log_dir / f"{stem}.pdfinfo.txt").write_text(info.stdout, encoding="utf-8")
                pages = re.search(r"^Pages:\s+(\d+)\s*$", info.stdout, re.MULTILINE)
                if info.returncode or not pages or int(pages[1]) == 0:
                    raise ValueError("pdfinfo could not verify a PDF with at least one page")
                shutil.copy2(built_pdf, destination)
                record.update(status="passed", pages=int(pages[1]),
                              pdf_sha256=hashlib.sha256(built_pdf.read_bytes()).hexdigest())
            except (OSError, ValueError, subprocess.TimeoutExpired) as error:
                record["error"] = str(error)
                if isinstance(error, subprocess.TimeoutExpired):
                    output = error.stdout or ""
                    if isinstance(output, bytes):
                        output = output.decode("utf-8", errors="replace")
                    (log_dir / f"{stem}.console.log").write_text(output, encoding="utf-8")
        print(f"{stem}: {record['status']}" +
              (f" ({record['pages']} pages)" if record["status"] == "passed"
               else f" - {record['error']}"), flush=True)
    report["success"] = all(item["status"] == "passed" for item in report["documents"])
    (output_dir / "build-report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "output/ci/study-documents")
    args = parser.parse_args()
    missing = [name for name in REQUIRED_TOOLS if shutil.which(name) is None]
    if missing:
        parser.error("required tools not found on PATH: " + ", ".join(missing))
    report = build_documents(ROOT / "Thin_Shell_Study", args.output_dir)
    print(f"Build report: {args.output_dir.resolve() / 'build-report.json'}", flush=True)
    return 0 if report["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
