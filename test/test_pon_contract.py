#!/usr/bin/env python3
"""Executed tests for the Mutect2 PoN consumption contract.

The port deliberately does not build panels of normals (the upstream build
chain depends on the excluded FACETS family). A user-supplied, tabix-indexed
PoN VCF is the portable surface: `wes_pon`/`wgs_pon` (upstream per-genome
keys) with `pon` as the run-type-agnostic fallback. Every Mutect2 caller must
pass `--germline-resource` and pass `-pon` only when a PoN is configured;
configured PoNs must exist, be non-empty and carry a .tbi/.csi index.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402

GATK_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
tool = args[0] if args else ""
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("gatk forced failure\n"); sys.exit(1)
if "-O" in args:
    out = args[args.index("-O") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if os.environ.get("STUB_EMPTY") == "1":
        open(out, "w").write("")
    elif os.environ.get("STUB_HEADERLESS") == "1":
        open(out, "w").write("not-a-vcf\n")
    else:
        open(out, "w").write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
'''


class PonContractTests(unittest.TestCase):
    CASES = [
        # name, pon key, germline-resource source
        ("mutect2", "wes_pon", "cfg"),
        ("unpaired_mutect2_call", "wes_pon", "input"),
        ("mutect2_wgs", "wgs_pon", "cfg"),
        ("mutect2_call", "wes_pon", "cfg"),
    ]

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-pon-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "gatk", GATK_STUB)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.tum = self.make_input("in/T.bam")
        self.nc = self.make_input("in/NC.bam")
        self.ref = self.make_input("in/reference.fa", ">chr21\nACGT\n")
        self.bed = self.make_input("in/targets.bed", "chr21\t1\t4\n")
        self.germ = self.make_input("in/germline.vcf.gz", "germ\n")
        self.germ_tbi = self.make_input("in/germline.vcf.gz.tbi", "tbi\n")

    def make_input(self, rel, content="x\n"):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        return p

    def make_pon(self, name="pon.vcf.gz", indexed=True, content="##fileformat=VCFv4.2\n"):
        pon = self.make_input("in/" + name, content)
        if indexed:
            self.make_input("in/" + name + ".tbi", "tbi\n")
        return pon

    def run_case(self, name, pon_key, germ_source, *, cfg_extra=None,
                 env=None):
        log = self.tmp / ("gatk_%s.jsonl" % name)
        if log.exists():
            log.unlink()
        e = {"STUB_GATK_LOG": str(log)}
        if env:
            e.update(env)
        out = self.tmp / ("out_%s.vcf" % name)
        cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "mutect2_germline_vcf": str(self.germ),
            "target_bed": str(self.bed),
            pon_key: "",
            "pon": "",
        }
        if cfg_extra:
            cfg.update(cfg_extra)
        if name == "mutect2":
            inputs = {"Tum": str(self.tum), "NC": str(self.nc), "ref": str(self.ref)}
        elif name == "unpaired_mutect2_call":
            inputs = {"Tum": str(self.tum), "ref": str(self.ref),
                      "bed": str(self.bed), "germ_vcf": str(self.germ)}
        elif name == "mutect2_wgs":
            inputs = {"Tum": str(self.tum), "NC": str(self.nc), "ref": str(self.ref)}
        else:  # mutect2_call (RNA)
            inputs = {"Tum": str(self.tum), "ref": str(self.ref)}
        shell, _ = rule_harness.render_rule(
            self.rules, name, config=cfg, pair_id="mini",
            inputs=inputs, outputs=[str(out)],
        )
        out.parent.mkdir(parents=True, exist_ok=True)
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=e)
        entries = ([json.loads(x) for x in log.read_text().splitlines()]
                   if log.exists() else [])
        return proc, out, entries

    def test_no_pon_omits_flag_but_passes_germline_resource(self):
        for name, pon_key, germ_source in self.CASES:
            with self.subTest(rule=name):
                proc, out, entries = self.run_case(name, pon_key, germ_source)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(out.exists())
                self.assertEqual(len(entries), 1)
                args = entries[0]["args"]
                self.assertEqual(entries[0]["tool"], "Mutect2")
                self.assertNotIn("-pon", args)
                self.assertIn("--germline-resource", args)
                expected = (str(self.germ) if germ_source == "cfg"
                            else str(self.germ))
                self.assertEqual(
                    args[args.index("--germline-resource") + 1], expected)

    def test_global_pon_fallback_and_precedence(self):
        for name, pon_key, germ_source in self.CASES:
            with self.subTest(rule=name):
                global_pon = self.make_pon("global_%s.vcf.gz" % name)
                proc, out, entries = self.run_case(
                    name, pon_key, germ_source, cfg_extra={"pon": str(global_pon)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = entries[0]["args"]
                self.assertEqual(args[args.index("-pon") + 1], str(global_pon))
                # A per-run key overrides the global fallback.
                specific = self.make_pon("specific_%s.vcf.gz" % name)
                out.unlink()
                proc, out, entries = self.run_case(
                    name, pon_key, germ_source,
                    cfg_extra={pon_key: str(specific), "pon": str(global_pon)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = entries[0]["args"]
                self.assertEqual(args[args.index("-pon") + 1], str(specific))

    def test_csi_index_is_accepted(self):
        csi = self.make_input("in/csi_pon.vcf.gz", "##fileformat=VCFv4.2\n")
        self.make_input("in/csi_pon.vcf.gz.csi", "csi\n")
        for name, pon_key, germ_source in self.CASES:
            with self.subTest(rule=name):
                proc, out, entries = self.run_case(
                    name, pon_key, germ_source, cfg_extra={"pon": str(csi)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = entries[0]["args"]
                self.assertEqual(args[args.index("-pon") + 1], str(csi))

    def test_missing_empty_and_unindexed_pon_fail_fast_and_clear_stale(self):
        missing = self.tmp / "in/does-not-exist.vcf.gz"
        empty = self.make_pon("empty.vcf.gz", indexed=True, content="")
        no_index = self.make_pon("no_index.vcf.gz", indexed=False)
        for name, pon_key, germ_source in self.CASES:
            for label, pon in (("missing", missing), ("empty", empty),
                               ("unindexed", no_index)):
                with self.subTest(rule=name, case=label):
                    stale = self.tmp / ("out_%s.vcf" % name)
                    stale.parent.mkdir(parents=True, exist_ok=True)
                    stale.write_text("stale\n")
                    proc, out, entries = self.run_case(
                        name, pon_key, germ_source,
                        cfg_extra={"pon": str(pon)})
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertEqual(entries, [],
                                     "gatk must not run with a bad PoN")
                    self.assertFalse(out.exists(), "stale output must be cleared")
                    self.assertIn("PoN", proc.stderr)

    def test_tool_failure_and_bad_output_fail_closed(self):
        for name, pon_key, germ_source in self.CASES:
            with self.subTest(rule=name):
                stale = self.tmp / ("out_%s.vcf" % name)
                stale.parent.mkdir(parents=True, exist_ok=True)
                stale.write_text("stale\n")
                proc, out, entries = self.run_case(
                    name, pon_key, germ_source, env={"STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())
                self.assertEqual(len(entries), 1)
                for env in ({"STUB_EMPTY": "1"}, {"STUB_HEADERLESS": "1"}):
                    stale.write_text("stale\n")
                    proc, out, entries = self.run_case(
                        name, pon_key, germ_source, env=env)
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
