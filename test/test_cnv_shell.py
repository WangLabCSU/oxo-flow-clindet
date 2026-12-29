#!/usr/bin/env python3
"""Executed shell tests for Control-FREEC fail-closed/fallback/plot rules."""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402

STUB_FREEC = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_FREEC_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
mode = os.environ.get("STUB_FREEC_MODE", "success_data")
pair_dir = os.environ["STUB_OUT_DIR"]
pair = os.environ["STUB_PAIR"]
os.makedirs(pair_dir, exist_ok=True)
ratio = os.path.join(pair_dir, pair + "-T.bam_ratio.txt")
info = os.path.join(pair_dir, pair + "-T.bam_info.txt")
cnvs = os.path.join(pair_dir, pair + "-T.bam_CNVs")
RATIO_H = "chromosome\tstart\tend\tratio\tMedianRatio\tCopyNumber\tBAF\tGenotype\tUncertainty\tWilcoxonRankSumTestPvalue\tKolmogorovSmirnovPvalue\n"
RATIO_BASE = "chr21\t1\t100\t1.0\t1.0\t2\t0.5\tAA\t0.01\t0.5\t0.5\n"
CNV_H = "Chromosome\tStart\tEnd\tCopy_Number\tStatus\tGenotype\tUncertainty\tWilcoxonRankSumTestPvalue\tKolmogorovSmirnovPvalue\n"
if mode == "fail_segv":
    sys.stderr.write("Segmentation fault (core dumped)\n"); sys.exit(1)
if mode == "fail_em":
    sys.stderr.write("Error in EM => unable to calculate normalized profile\n"); sys.exit(1)
if mode == "fail_missing":
    sys.exit(0)
if mode == "fail_partial":
    open(ratio, "w").write(RATIO_H); sys.exit(1)
if mode == "success_zero":
    open(ratio, "w").write(RATIO_H + RATIO_BASE)
    open(info, "w").write("min_depth_per_bin=100\n")
    open(cnvs, "w").write(CNV_H)
    sys.exit(0)
if mode == "success_empty_cnvs":
    open(ratio, "w").write(RATIO_H + RATIO_BASE)
    open(info, "w").write("min_depth_per_bin=100\n")
    open(cnvs, "w").write("")
    sys.exit(0)
if mode == "fail_degenerate_ratio":
    # Live Control-FREEC 11.6b mini-fixture shape: a 6-column ratio with one
    # -1/-1 window and a 0-byte CNVs file, exit status 0.
    open(ratio, "w").write(
        "Chromosome\tStart\tRatio\tMedianRatio\tCopyNumber\tGene\n"
        "21\t601\t1\t-1\t-1\t21:600-850\n")
    open(info, "w").write("Program_Version\tv11.6\nWindow\t0\n")
    open(cnvs, "w").write("")
    sys.exit(0)
if mode == "fail_bad_cnvs":
    open(ratio, "w").write(RATIO_H)
    open(info, "w").write("min_depth_per_bin=100\n")
    open(cnvs, "w").write("not-a-header\nchr21\t1\t100\t2\n")
    sys.exit(0)
if mode == "fail_bad_ratio_header":
    open(ratio, "w").write("chromosome\tstart\tfoo\tbar\nchr21\t1\t2\t3\n")
    open(info, "w").write("min_depth_per_bin=100\n")
    open(cnvs, "w").write("")
    sys.exit(0)
open(ratio, "w").write(RATIO_H + "chr21\t1\t100\t1.0\t1.0\t2\t0.5\tAA\t0.01\t0.5\t0.5\n")
open(info, "w").write("min_depth_per_bin=100\n")
open(cnvs, "w").write(CNV_H + "chr21\t1\t100\t2\tneutral\tAA\t0.01\t0.5\t0.5\n")
sys.exit(0)
'''

STUB_RSCRIPT = r'''#!/usr/bin/env python3
import os, sys
log = os.environ.get("STUB_R_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(sys.argv[1:]) + "\n")
if os.environ.get("STUB_R_FAIL") == "1":
    if os.environ.get("STUB_R_PARTIAL") == "1":
        png = os.environ["STUB_R_PLOT"]
        open(png, "w").write("partial-png\n")
        open(png[:-4] + ".log2.png", "w").write("partial-log2\n")
    sys.stderr.write("Rscript forced failure\n"); sys.exit(1)
open(os.environ["STUB_R_PLOT"], "w").write("png-bytes\n")
'''


class FreecRuleTests(unittest.TestCase):
    CALL_RULE = "freec_call_paired"
    PLOT_RULE = "plot_freec"
    CNV_SUBDIR = "paired"

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-freec-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "freec", STUB_FREEC)
        rule_harness.write_stub(self.stub, "Rscript", STUB_RSCRIPT)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.pair = "mini"
        self.pair_dir = (self.out / self.genome /
                         ("results/cnv/%s/freec" % self.CNV_SUBDIR) / self.pair)
        self.outputs = [
            self.pair_dir / (self.pair + "-T.bam_ratio.txt"),
            self.pair_dir / (self.pair + "-T.bam_info.txt"),
            self.pair_dir / (self.pair + "-T.bam_CNVs"),
        ]
        self.note = self.pair_dir / ".freec_fallback_note"
        self.ini = self.tmp / "config.ini"
        self.ini.write_text("[general]\noutputDir = %s\n" % self.pair_dir)
        self.rules = rule_harness.rule_map()

    def _run_freec(self, mode, fallback=False):
        shell, _ = rule_harness.render_rule(
            self.rules, self.CALL_RULE,
            config={"output_dir": str(self.out),
                    "genome_version": self.genome,
                    "cnv_fixture_fallback": fallback},
            pair_id=self.pair,
            inputs={0: str(self.ini)},
            outputs=[str(p) for p in self.outputs],
        )
        return rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_FREEC_MODE": mode,
                       "STUB_OUT_DIR": str(self.pair_dir),
                       "STUB_PAIR": self.pair},
        )

    def test_success_and_legitimate_zero_calls_are_explicit(self):
        proc = self._run_freec("success_data")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(all(p.exists() for p in self.outputs))
        self.assertIn("chr21\t1\t100\t2", self.outputs[2].read_text())
        self.assertFalse(self.note.exists())
        # A real header-only CNV output is a legitimate zero-call success:
        # accepted, with no fixture-fallback note.
        proc_zero = self._run_freec("success_zero")
        self.assertEqual(proc_zero.returncode, 0, proc_zero.stderr)
        self.assertEqual(len(self.outputs[2].read_text().splitlines()), 1)
        self.assertFalse(self.note.exists())
        # Real Control-FREEC writes a 0-byte CNVs file when no CNVs are called;
        # that is a legitimate zero-call success, not a failure.
        proc_empty = self._run_freec("success_empty_cnvs")
        self.assertEqual(proc_empty.returncode, 0, proc_empty.stderr)
        self.assertTrue(all(p.exists() for p in self.outputs))
        self.assertEqual(self.outputs[2].stat().st_size, 0)
        self.assertEqual(self.outputs[2].read_bytes(), b"")
        self.assertFalse(self.note.exists())
        # A subsequent non-empty call replaces the empty CNVs file normally.
        proc_after = self._run_freec("success_data")
        self.assertEqual(proc_after.returncode, 0, proc_after.stderr)
        self.assertIn("chr21\t1\t100\t2", self.outputs[2].read_text())
        self.assertFalse(self.note.exists())

    def test_degenerate_ratio_output_fails_closed_or_explicit_fallback(self):
        for p in self.outputs:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("stale\n")
        proc_off = self._run_freec("fail_degenerate_ratio", fallback=False)
        self.assertNotEqual(proc_off.returncode, 0)
        for p in self.outputs:
            self.assertFalse(p.exists())
        self.assertFalse(self.note.exists())
        self.assertIn("degenerate ratio output", proc_off.stderr)
        # Explicit cnv_fixture_fallback=true turns the documented degenerate
        # mini-fixture output into explicit stub provenance, never silent green.
        proc_on = self._run_freec("fail_degenerate_ratio", fallback=True)
        self.assertEqual(proc_on.returncode, 0, proc_on.stderr)
        for p in self.outputs:
            self.assertTrue(p.exists())
        self.assertTrue(self.note.exists())
        self.assertIn("status=fixture_fallback", self.note.read_text())
        self.assertIn("error=degenerate-mini-fixture", self.note.read_text())
        # A later real success clears the stale fallback note.
        proc_ok = self._run_freec("success_data", fallback=True)
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        self.assertFalse(self.note.exists())

    def test_real_failures_fail_closed_and_clear_stale_outputs(self):
        for p in self.outputs:
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("stale\n")
        for mode in ("fail_segv", "fail_partial", "fail_missing",
                     "fail_bad_cnvs", "fail_bad_ratio_header"):
            with self.subTest(mode=mode):
                for p in self.outputs:
                    p.write_text("stale\n")
                proc = self._run_freec(mode, fallback=True)
                self.assertNotEqual(proc.returncode, 0)
                for p in self.outputs:
                    self.assertFalse(p.exists())
                self.assertFalse(self.note.exists())

    def test_fixture_fallback_requires_flag_and_known_signature(self):
        # Known EM error without explicit flag fails closed.
        proc = self._run_freec("fail_em", fallback=False)
        self.assertNotEqual(proc.returncode, 0)
        for p in self.outputs:
            self.assertFalse(p.exists())
        self.assertFalse(self.note.exists())
        # Flag enabled + known signature writes explicit stub outputs + note.
        proc_ok = self._run_freec("fail_em", fallback=True)
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        for p in self.outputs:
            self.assertTrue(p.exists())
        self.assertTrue(self.note.exists())
        self.assertIn("status=fixture_fallback", self.note.read_text())
        self.assertIn("error=known-error-signature", self.note.read_text())
        # Unknown real error remains fail-closed even with flag enabled.
        proc_bad = self._run_freec("fail_segv", fallback=True)
        self.assertNotEqual(proc_bad.returncode, 0)
        for p in self.outputs:
            self.assertFalse(p.exists())
        self.assertFalse(self.note.exists())
        # A later successful rerun removes the stale fallback note.
        proc_rerun = self._run_freec("fail_em", fallback=True)
        self.assertEqual(proc_rerun.returncode, 0, proc_rerun.stderr)
        self.assertTrue(self.note.exists())
        proc_success = self._run_freec("success_data", fallback=True)
        self.assertEqual(proc_success.returncode, 0, proc_success.stderr)
        self.assertFalse(self.note.exists())
        self.assertIn("chr21\t1\t100\t2", self.outputs[2].read_text())

    def test_plot_freec_fallback_real_path_and_stale_cleanup(self):
        ratio = self.outputs[0]
        cnv = self.outputs[2]
        ratio.parent.mkdir(parents=True, exist_ok=True)
        ratio.write_text("ratio\n")
        cnv.write_text("cnv\n")
        png = self.tmp / "plot.png"
        shell, _ = rule_harness.render_rule(
            self.rules, self.PLOT_RULE,
            config={"output_dir": str(self.out), "genome_version": self.genome},
            pair_id=self.pair,
            inputs={"ratio": str(ratio), "cnv": str(cnv)},
            outputs=[str(png)],
        )
        # Fallback note drives stub plot only when well-formed.
        self.note.write_text("status=fixture_fallback\n")
        log2_png = png.with_name(png.name[:-4] + ".log2.png")
        log2_png.write_text("stale-log2\n")
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("mini-fixture fallback plot", png.read_text())
        self.assertFalse(log2_png.exists())
        self.note.write_text("malformed\n")
        proc_bad = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertNotEqual(proc_bad.returncode, 0)
        # Real path: freec on PATH + makeGraph2.0.R found via its parent.
        self.note.unlink()
        (self.tmp / "share").mkdir()
        makegraph = self.tmp / "share/makeGraph2.0.R"
        makegraph.write_text("# stub plot script\n")
        log = self.tmp / "r.log"
        proc_real = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_R_PLOT": str(png), "STUB_R_LOG": str(log)},
        )
        self.assertEqual(proc_real.returncode, 0, proc_real.stderr)
        self.assertIn("png-bytes", png.read_text())
        self.assertIn(str(ratio), log.read_text())
        # Missing makeGraph2.0.R fails closed and removes stale png.
        makegraph.unlink()
        proc_missing = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertNotEqual(proc_missing.returncode, 0)
        self.assertFalse(png.exists())
        # A failing real makeGraph2.0.R invocation must not leave a partial or
        # stale png behind. The stub writes both the main partial PNG and its
        # .log2.png side output before exiting nonzero, so this executes the
        # rule's failure-cleanup branch rather than only the start-of-rule rm.
        makegraph.write_text("# stub plot script\n")
        png.write_text("stale-png\n")
        log2_png.write_text("stale-log2\n")
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_R_PLOT": str(png), "STUB_R_FAIL": "1",
                       "STUB_R_PARTIAL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertFalse(png.exists())
        self.assertFalse(log2_png.exists())



class UnpairedFreecRuleTests(FreecRuleTests):
    CALL_RULE = "freec_call_unpaired"
    PLOT_RULE = "plot_freec_unpaired"
    CNV_SUBDIR = "unpaired"

    def test_unpaired_outputs_live_under_tumor_only_directory(self):
        proc = self._run_freec("success_data")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(all("cnv/unpaired/freec" in str(p) and p.exists()
                            for p in self.outputs))
        self.assertIn("chr21\t1\t100\t2", self.outputs[2].read_text())


if __name__ == "__main__":
    unittest.main()
