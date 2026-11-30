"""Fast failure-path tests for document CI; no TeX installation is required."""

from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from scripts.build_study_documents import DOCUMENTS, build_documents, final_log_issues


class DocumentBuildTests(unittest.TestCase):
    def test_final_log_checks_unresolved_references_and_missing_glyphs(self):
        log = ("LaTeX Warning: Reference `missing' on page 1 undefined on input line 3.\n"
               "Missing character: There is no 한 in font LatinModern!\n")
        self.assertEqual(len(final_log_issues(log)), 2)

    def test_normal_layout_warning_does_not_claim_compilation_failed(self):
        self.assertEqual(final_log_issues("Underfull \\hbox (badness 1000)\n"), [])

    def exercise_build(self, fail_first=False, final_warning=False):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            study, output = root / "study", root / "output"
            study.mkdir()
            for stem in DOCUMENTS:
                (study / f"{stem}.tex").write_text("test source", encoding="utf-8")
                # A tracked PDF must not be used or overwritten by the check.
                (study / f"{stem}.pdf").write_bytes(b"old tracked PDF")
            (output / "pdfs").mkdir(parents=True)
            (output / "pdfs" / f"{DOCUMENTS[0]}.pdf").write_bytes(b"stale output")
            commands = []

            def fake_run(command, cwd):
                commands.append(command)
                # Windows runners may expose TEMP via an 8.3 path alias.
                self.assertTrue(cwd.samefile(study))
                if command[0] == "pdfinfo":
                    return subprocess.CompletedProcess(command, 0, "Pages: 9\n")
                self.assertEqual(command[0], "latexmk")
                self.assertIn("-xelatex", command)
                self.assertIn("-g", command)
                build = Path(next(arg.removeprefix("-outdir=") for arg in command if arg.startswith("-outdir=")))
                stem = Path(command[-1]).stem
                if stem == DOCUMENTS[0] and fail_first:
                    return subprocess.CompletedProcess(command, 1, "missing figure\n")
                (build / f"{stem}.pdf").write_bytes(b"new compiled PDF")
                log = ("LaTeX Warning: There were undefined references.\n"
                       if final_warning else "Final pass completed.\n")
                (build / f"{stem}.log").write_text(log, encoding="utf-8")
                return subprocess.CompletedProcess(command, 0, "first-pass warnings may be resolved\n")

            with patch("scripts.build_study_documents.run_command", side_effect=fake_run):
                report = build_documents(study, output)
            self.assertEqual(sum(cmd[0] == "latexmk" for cmd in commands), 4)
            self.assertFalse(report["numerical_scan_executed"])
            self.assertTrue((output / "build-report.json").is_file())
            for stem in DOCUMENTS:
                self.assertEqual((study / f"{stem}.pdf").read_bytes(), b"old tracked PDF")
            if fail_first or final_warning:
                self.assertFalse(report["success"])
                self.assertFalse((output / "pdfs" / f"{DOCUMENTS[0]}.pdf").exists())
            else:
                self.assertTrue(report["success"])
                self.assertTrue(all(item["pages"] == 9 for item in report["documents"]))
            return report

    def test_builds_all_documents_without_reusing_tracked_pdfs(self):
        self.exercise_build()

    def test_compilation_failure_does_not_leave_a_stale_passing_pdf(self):
        report = self.exercise_build(fail_first=True)
        self.assertEqual([item["status"] for item in report["documents"]],
                         ["failed", "passed", "passed", "passed"])

    def test_zero_exit_status_with_unresolved_references_is_rejected(self):
        self.exercise_build(final_warning=True)


if __name__ == "__main__":
    unittest.main()
