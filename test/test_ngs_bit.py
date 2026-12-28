#!/usr/bin/env python3
"""Executed tests for the paired ngs-bits QC rule shells (issue #16).

Covers SampleGender (normal BAM only) and MappingQC (tumor/normal): exact
arguments, scratch isolation/cleanup, numeric output parsing, stale-output
replacement on rerun, fail-closed preflight/tool/malformed-output paths, and
that shared reference/BAM inputs are never written beside.
"""
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402


SAMPLING_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
out = args[args.index("-out") + 1] if "-out" in args else None
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({
            "tool": os.path.basename(sys.argv[0]),
            "args": args,
            "out": out,
            "out_parent": os.path.dirname(out) if out else None,
            "tmpdir": os.environ.get("TMPDIR"),
        }) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("%s forced failure\n" % os.path.basename(sys.argv[0]))
    sys.exit(1)
mode = os.environ.get("STUB_MODE", "ok")
if out:
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if mode == "empty":
        open(out, "w").close()
    elif mode == "header_only":
        open(out, "w").write("#file\tgender\treads_chry\treads_chrx\tratio_chry_chrx\n")
    elif mode == "malformed":
        open(out, "w").write("bad-header\tnot-a-gender-table\n")
    elif os.path.basename(sys.argv[0]) == "SampleGender":
        open(out, "w").write(
            "#file\tgender\treads_chry\treads_chrx\tratio_chry_chrx\n"
            + "%s\tmale\t%0.0f\t%0.0f\t%0.2f\n" % (
                args[args.index("-in") + 1],
                float(os.environ.get("STUB_CHRY", "4123")),
                float(os.environ.get("STUB_CHRX", "124")),
                float(os.environ.get("STUB_RATIO", "33.25")),
            )
        )
    else:
        open(out, "w").write(
            "trimmed base percentage: 0.00\n"
            "clipped base percentage: 1.50\n"
            "mapped read percentage: %s\n"
            "on-target read percentage: %s\n"
            "near-target read percentage: 72.62\n"
            "properly-paired read percentage: %s\n"
            "insert size: 247.71\n"
            "target region read depth: %s\n" % (
                os.environ.get("STUB_MAPPED", "98.75"),
                os.environ.get("STUB_ONTARGET", "65.48"),
                os.environ.get("STUB_PROPER", "95.24"),
                os.environ.get("STUB_DEPTH", "31.25"),
            )
        )
'''


class BaseNgsBitTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-ngsbit-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "SampleGender", SAMPLING_STUB)
        rule_harness.write_stub(self.stub, "MappingQC", SAMPLING_STUB)
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.ref_dir = self.tmp / "ref"
        self.ref_dir.mkdir()
        self.ref = self.ref_dir / "reference.fa"
        self.ref.write_text(">chr21\n" + "ACGT" * 100 + "\n")
        self.ref_fai = self.ref_dir / "reference.fa.fai"
        self.ref_fai.write_text("chr21\t400\t6\t60\t61\n")
        self.bed = self.tmp / "targets.bed"
        self.bed.write_text("chr21\t1\t400\n")
        self.bam_dir = self.tmp / "bams"
        self.bam_dir.mkdir()
        self.tumor_bam = self.bam_dir / "mini-T.bam"
        self.tumor_bai = self.bam_dir / "mini-T.bam.bai"
        self.normal_bam = self.bam_dir / "mini-NC.bam"
        self.normal_bai = self.bam_dir / "mini-NC.bam.bai"
        for p, data in [(self.tumor_bam, b"TUMOR-BAM"),
                        (self.tumor_bai, b"TUMOR-BAI"),
                        (self.normal_bam, b"NORMAL-BAM"),
                        (self.normal_bai, b"NORMAL-BAI")]:
            p.write_bytes(data)
        self.cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "reference": str(self.ref),
            "target_bed": str(self.bed),
        }

    def run_rule(self, name, inputs, outputs, config=None, pair_id="mini",
                 env=None):
        cfg = dict(self.cfg)
        if config:
            cfg.update(config)
        shell, _ = rule_harness.render_rule(
            self.rules, name, config=cfg, pair_id=pair_id,
            inputs=inputs, outputs=outputs,
        )
        vals = outputs.values() if isinstance(outputs, dict) else outputs
        for p in vals:
            Path(p).parent.mkdir(parents=True, exist_ok=True)
        return rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env)

    def _assert_scratch_clean(self, entry):
        parent = entry.get("out_parent")
        self.assertTrue(parent, entry)
        self.assertFalse(Path(parent).exists(),
                         "scratch dir leaked: %s" % parent)

    def _snapshot(self, directory):
        return {p.name: p.read_bytes() for p in sorted(Path(directory).iterdir())}


class SampleGenderTests(BaseNgsBitTest):
    def test_gender_success_numerics_args_rerun_and_cleanup(self):
        out = (self.out / self.genome /
               "results/qc/ngs_bit/mini-gender.tsv")
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale\n")
        args_log = self.tmp / "gender.jsonl"
        env = {"STUB_ARGS": str(args_log), "STUB_CHRY": "4123",
               "STUB_CHRX": "124", "STUB_RATIO": "33.25"}
        proc = self.run_rule("ngs_bit_sample_gender",
                             {"bam": str(self.normal_bam)}, [str(out)],
                             env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = out.read_text().splitlines()
        self.assertEqual(lines[0],
                         "#file\tgender\treads_chry\treads_chrx\tratio_chry_chrx")
        fields = lines[1].split("\t")
        self.assertEqual(fields[0], str(self.normal_bam))
        self.assertEqual(fields[1], "male")
        self.assertEqual(int(fields[2]), 4123)
        self.assertEqual(int(fields[3]), 124)
        self.assertAlmostEqual(float(fields[4]), 33.25, places=2)
        entry = json.loads(args_log.read_text().splitlines()[-1])
        self.assertEqual(entry["tool"], "SampleGender")
        self.assertEqual(entry["args"],
                         ["-in", str(self.normal_bam), "-method", "xy",
                          "-out", entry["out"]])
        # output is written to scratch, then published; scratch cleaned up
        self.assertNotEqual(entry["out"], str(out))
        self.assertEqual(Path(entry["out"]).parent.name,
                         "ngs_bit_sample_gender.mini." + Path(entry["out"]).parent.name.rsplit(".", 1)[1])
        self._assert_scratch_clean(entry)

        # rerun replaces stale output and cleans a second scratch dir
        out.write_text("stale-2\n")
        proc = self.run_rule("ngs_bit_sample_gender",
                             {"bam": str(self.normal_bam)}, [str(out)],
                             env=dict(env, STUB_RATIO="2.50"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertAlmostEqual(float(out.read_text().splitlines()[1].split("\t")[4]),
                               2.50, places=2)
        entry2 = json.loads(args_log.read_text().splitlines()[-1])
        self._assert_scratch_clean(entry2)
        self.assertEqual(self._snapshot(self.bam_dir), {
            "mini-NC.bam": b"NORMAL-BAM", "mini-NC.bam.bai": b"NORMAL-BAI",
            "mini-T.bam": b"TUMOR-BAM", "mini-T.bam.bai": b"TUMOR-BAI"})

    def test_gender_failure_and_malformed_outputs_fail_closed(self):
        out = (self.out / self.genome /
               "results/qc/ngs_bit/mini-gender.tsv")
        out.parent.mkdir(parents=True, exist_ok=True)
        args_log = self.tmp / "gender.jsonl"
        base = {"STUB_ARGS": str(args_log)}
        # tool failure: stale cleared, scratch cleaned, message surfaced
        out.write_text("stale\n")
        proc = self.run_rule("ngs_bit_sample_gender",
                             {"bam": str(self.normal_bam)}, [str(out)],
                             env=dict(base, STUB_FAIL="1"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("SampleGender forced failure", proc.stderr)
        self.assertFalse(out.exists())
        self._assert_scratch_clean(json.loads(args_log.read_text().splitlines()[-1]))
        # empty, header-only, malformed outputs fail closed with stale cleanup
        for mode in ("empty", "header_only", "malformed"):
            with self.subTest(mode=mode):
                out.write_text("stale\n")
                proc = self.run_rule("ngs_bit_sample_gender",
                                     {"bam": str(self.normal_bam)}, [str(out)],
                                     env=dict(base, STUB_MODE=mode))
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("empty or malformed gender TSV", proc.stderr)
                self.assertFalse(out.exists())
                self._assert_scratch_clean(
                    json.loads(args_log.read_text().splitlines()[-1]))


class MappingQCTests(BaseNgsBitTest):
    RULES = {
        "ngs_bit_mapping_tumor": (
            "T", "mini_T_mapqc.txt", "tumor", "mini-T"),
        "ngs_bit_mapping_normal": (
            "NC", "mini_NC_mapqc.txt", "normal", "mini-NC"),
    }

    def _inputs(self, bam, bai):
        return {
            "bam": str(bam), "bai": str(bai), "ref": str(self.ref),
            "ref_fai": str(self.ref_fai), "bed": str(self.bed),
        }

    def test_mapping_success_numerics_args_rerun_and_cleanup(self):
        for rule, (group, fname, kind, prefix) in self.RULES.items():
            with self.subTest(rule=rule):
                bam = self.tumor_bam if group == "T" else self.normal_bam
                bai = self.tumor_bai if group == "T" else self.normal_bai
                out = (self.out / self.genome / "results/qc/ngs_bit/paired/mini" /
                       fname)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text("stale\n")
                args_log = self.tmp / ("%s.jsonl" % rule)
                env = {"STUB_ARGS": str(args_log), "STUB_MAPPED": "98.75",
                       "STUB_ONTARGET": "65.48", "STUB_PROPER": "95.24",
                       "STUB_DEPTH": "31.25"}
                proc = self.run_rule(rule, self._inputs(bam, bai), [str(out)],
                                     env=env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                metrics = {}
                for line in out.read_text().splitlines():
                    m = re.match(r"^([^:]+):\s*(.+)$", line)
                    self.assertIsNotNone(m, line)
                    metrics[m.group(1)] = m.group(2)
                self.assertAlmostEqual(float(metrics["mapped read percentage"]),
                                       98.75, places=2)
                self.assertAlmostEqual(float(metrics["on-target read percentage"]),
                                       65.48, places=2)
                self.assertAlmostEqual(
                    float(metrics["properly-paired read percentage"]), 95.24,
                    places=2)
                self.assertAlmostEqual(float(metrics["target region read depth"]),
                                       31.25, places=2)
                entry = json.loads(args_log.read_text().splitlines()[-1])
                self.assertEqual(entry["tool"], "MappingQC")
                self.assertEqual(entry["args"],
                                 ["-in", str(bam), "-roi", str(self.bed),
                                  "-txt", "-ref", str(self.ref),
                                  "-out", entry["out"]])
                self.assertNotEqual(entry["out"], str(out))
                # TMPDIR is isolated to the rule scratch dir and removed
                self.assertEqual(entry["tmpdir"], entry["out_parent"])
                self.assertEqual(Path(entry["out"]).parent.name,
                                 "%s.mini.%s" % (
                                     rule,
                                     Path(entry["out"]).parent.name.rsplit(".", 1)[1]))
                self._assert_scratch_clean(entry)

                # rerun replaces stale and uses a new cleaned scratch dir
                out.write_text("stale-2\n")
                proc = self.run_rule(rule, self._inputs(bam, bai), [str(out)],
                                     env=dict(env, STUB_MAPPED="99.10"))
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("mapped read percentage: 99.10",
                              out.read_text())
                entry2 = json.loads(args_log.read_text().splitlines()[-1])
                self._assert_scratch_clean(entry2)
                self.assertNotEqual(entry2["out_parent"], entry["out_parent"])
        # shared reference/input directories were never written beside
        self.assertEqual(self._snapshot(self.ref_dir), {
            "reference.fa": self.ref.read_bytes(),
            "reference.fa.fai": self.ref_fai.read_bytes()})

    def test_mapping_preflight_missing_inputs_fail_closed(self):
        for rule, (group, fname, kind, prefix) in self.RULES.items():
            bam = self.tumor_bam if group == "T" else self.normal_bam
            bai = self.tumor_bai if group == "T" else self.normal_bai
            missing_cases = [
                ("bai", self.tmp / "missing.bai", "MappingQC BAM index missing"),
                ("ref_fai", self.tmp / "missing.fai",
                 "MappingQC reference index missing"),
                ("bed", self.tmp / "missing.bed", "MappingQC target BED missing"),
            ]
            for key, missing_path, needle in missing_cases:
                with self.subTest(rule=rule, missing=key):
                    out = (self.out / self.genome /
                           "results/qc/ngs_bit/paired/mini" / fname)
                    out.parent.mkdir(parents=True, exist_ok=True)
                    out.write_text("stale\n")
                    args_log = self.tmp / ("%s-%s.jsonl" % (rule, key))
                    inputs = self._inputs(bam, bai)
                    inputs[key] = str(missing_path)
                    proc = self.run_rule(rule, inputs, [str(out)],
                                         env={"STUB_ARGS": str(args_log)})
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn(needle, proc.stderr)
                    self.assertFalse(out.exists())
                    self.assertFalse(args_log.exists(),
                                     "tool must not run after failed preflight")

    def test_mapping_failure_and_malformed_outputs_fail_closed(self):
        for rule, (group, fname, kind, prefix) in self.RULES.items():
            bam = self.tumor_bam if group == "T" else self.normal_bam
            bai = self.tumor_bai if group == "T" else self.normal_bai
            out = (self.out / self.genome /
                   "results/qc/ngs_bit/paired/mini" / fname)
            out.parent.mkdir(parents=True, exist_ok=True)
            args_log = self.tmp / ("%s-err.jsonl" % rule)
            base = {"STUB_ARGS": str(args_log)}
            with self.subTest(rule=rule, mode="tool-failure"):
                out.write_text("stale\n")
                proc = self.run_rule(rule, self._inputs(bam, bai), [str(out)],
                                     env=dict(base, STUB_FAIL="1"))
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("MappingQC forced failure", proc.stderr)
                self.assertFalse(out.exists())
                self._assert_scratch_clean(
                    json.loads(args_log.read_text().splitlines()[-1]))
            for mode in ("empty", "header_only", "malformed"):
                with self.subTest(rule=rule, mode=mode):
                    out.write_text("stale\n")
                    proc = self.run_rule(rule, self._inputs(bam, bai),
                                         [str(out)],
                                         env=dict(base, STUB_MODE=mode))
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn("empty or malformed mapqc output", proc.stderr)
                    self.assertFalse(out.exists())
                    self._assert_scratch_clean(
                        json.loads(args_log.read_text().splitlines()[-1]))


if __name__ == "__main__":
    unittest.main()
