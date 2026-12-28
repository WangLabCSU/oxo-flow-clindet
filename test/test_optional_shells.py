#!/usr/bin/env python3
"""Executed tests for opt-in BQSR apply, Sequenza shells, and FreeC config."""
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


class BaseShellTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-optshell-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.input_ref_dir = self.tmp / "input_ref"
        self.input_ref_dir.mkdir()
        self.input_ref = self.input_ref_dir / "reference.fa"
        self.input_ref.write_text(">chr21\n" + "ACGT" * 100 + "\n")
        self.staged_ref = (self.out / self.genome /
                           "results/ref/reference/reference.fa")
        self.staged_ref.parent.mkdir(parents=True)
        self.staged_ref.write_text(self.input_ref.read_text())
        self.cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "reference": str(self.input_ref),
            "recal_bqsr": True,
            "cnv_enabled": True,
        }

    def make_input(self, rel, content="x\n"):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        return p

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


GATK_STUB = r'''#!/usr/bin/env python3
import json, os, re, sys
args = sys.argv[1:]
tool = args[0] if args else ""
opt = os.environ.get("_JAVA_OPTIONS", "")
m = re.search(r"-Djava\.io\.tmpdir=([^\s]+)", opt)
java_dir = m.group(1) if m else None
rec = {"tool": tool, "args": args, "java_dir": java_dir,
       "java_dir_exists": (os.path.isdir(java_dir) if java_dir else None)}
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
fail_tool = os.environ.get("STUB_FAIL_TOOL", "")
if os.environ.get("STUB_FAIL") == "1" or (fail_tool and tool == fail_tool):
    sys.stderr.write("gatk %s forced failure\n" % tool); sys.exit(1)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
if tool == "ApplyBQSR":
    out = val("-O")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "wb").write(os.environ.get("STUB_BAM_BYTES", "BQSR-BAM").encode())
elif tool == "BuildBamIndex":
    bam = val("-I")
    base = bam[:-4] if bam.endswith(".bam") else bam
    open(base + ".bai", "wb").write(b"BAI")
'''

SEQUENZA_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("sequenza-utils forced failure\n"); sys.exit(1)
if args and args[0] == "bam2seqz":
    out = args[args.index("--output") + 1]
elif args and args[0] == "seqz_binning":
    out = args[args.index("-o") + 1]
else:
    sys.stderr.write("unexpected sequenza-utils args: %r\n" % args); sys.exit(2)
os.makedirs(os.path.dirname(out), exist_ok=True)
if os.environ.get("STUB_EMPTY") == "1":
    open(out, "wb").write(b"")
else:
    open(out, "w").write(os.environ.get("STUB_CONTENT", "seqz-data\n"))
'''


class BqsrApplyTests(BaseShellTest):
    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "gatk", GATK_STUB)

    def test_apply_bqsr_tumor_normal_unpaired_staged_ref_and_cleanup(self):
        for name, suffix in [
            ("apply_base_quality_recalibration_tumor", "T"),
            ("apply_base_quality_recalibration_normal", "NC"),
            ("apply_base_quality_recalibration_tumor_unpaired", "T"),
        ]:
            with self.subTest(rule=name):
                bam = self.make_input("in/%s.bam" % suffix, "input-bam")
                grp = self.make_input("in/%s.grp" % suffix, "grp\n")
                out_bam = self.tmp / (name + ".bam")
                out_bai = Path(str(out_bam) + ".bai")
                log = self.tmp / (name + ".jsonl")
                inputs = {"bam": str(bam), "ref": str(self.staged_ref),
                          "recal_table": str(grp)}
                outputs = {"bam": str(out_bam), "bai": str(out_bai)}
                env = {"STUB_GATK_LOG": str(log), "STUB_BAM_BYTES": "fresh-1"}
                proc = self.run_rule(name, inputs, outputs, env=env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entries = [json.loads(x) for x in log.read_text().splitlines()]
                self.assertEqual([e["tool"] for e in entries],
                                 ["ApplyBQSR", "BuildBamIndex"])
                apply_args = entries[0]["args"]
                self.assertEqual(apply_args[apply_args.index("-R") + 1],
                                 str(self.staged_ref))
                self.assertEqual(apply_args[apply_args.index("--bqsr-recal-file") + 1],
                                 str(grp))
                self.assertEqual(apply_args[apply_args.index("-I") + 1], str(bam))
                self.assertTrue(entries[0]["java_dir_exists"])
                self.assertEqual(out_bam.read_bytes(), b"fresh-1")
                self.assertEqual(out_bai.read_bytes(), b"BAI")
                self.assertFalse(Path(entries[0]["java_dir"]).exists())
                # rerun overwrites stale outputs and replaces content
                out_bam.write_bytes(b"stale")
                out_bai.write_bytes(b"stale")
                proc = self.run_rule(name, inputs, outputs,
                                     env=dict(env, STUB_BAM_BYTES="fresh-2"))
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(out_bam.read_bytes(), b"fresh-2")
                self.assertEqual(out_bai.read_bytes(), b"BAI")
                # failure injection removes stale outputs and scratch
                out_bam.write_bytes(b"stale")
                out_bai.write_bytes(b"stale")
                proc = self.run_rule(name, inputs, outputs,
                                     env=dict(env, STUB_FAIL="1"))
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out_bam.exists() or out_bai.exists())
                # BuildBamIndex failure also fails closed
                out_bam.write_bytes(b"stale")
                out_bai.write_bytes(b"stale")
                proc = self.run_rule(name, inputs, outputs,
                                     env=dict(env, STUB_FAIL_TOOL="BuildBamIndex"))
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out_bai.exists())


class SequenzaShellTests(BaseShellTest):
    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "sequenza-utils", SEQUENZA_STUB)

    def test_sequenza_bam2seqz_staged_ref_rerun_and_failure_cleanup(self):
        tum = self.make_input("in/T.bam")
        nc = self.make_input("in/NC.bam")
        gc = self.make_input("in/gc.wig", "fixedStep chrom=chr21 start=1 step=1\n0.5\n")
        out = self.out / self.genome / "results/cnv/paired/sequenza/mini/mini.seqz.gz"
        log = self.tmp / "seqz.jsonl"
        inputs = {"Tum": str(tum), "NC": str(nc), "ref": str(self.staged_ref),
                  "gc": str(gc)}
        proc = self.run_rule("sequenza_bam2seqz", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_CONTENT": "seqz1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("--fasta") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("--normal") + 1], str(nc))
        self.assertEqual(args[args.index("--tumor") + 1], str(tum))
        self.assertEqual(args[args.index("-gc") + 1], str(gc))
        self.assertEqual(out.read_text(), "seqz1")
        out.write_text("stale\n")
        proc = self.run_rule("sequenza_bam2seqz", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_CONTENT": "seqz2"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_text(), "seqz2")
        out.write_text("stale\n")
        proc = self.run_rule("sequenza_bam2seqz", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        proc = self.run_rule("sequenza_bam2seqz", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_EMPTY": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("produced no output", proc.stderr)
        self.assertFalse(out.exists())

    def test_sequenza_seqz_binning_rerun_and_failure_cleanup(self):
        seqz = self.make_input("in/mini.seqz.gz", "seqz\n")
        out = self.out / self.genome / "results/cnv/paired/sequenza/mini/mini_bin50.seqz.gz"
        log = self.tmp / "binning.jsonl"
        inputs = {0: str(seqz)}
        proc = self.run_rule("sequenza_seqz_binning", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_CONTENT": "bin1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-w") + 1], "50")
        self.assertEqual(args[args.index("--seqz") + 1], str(seqz))
        self.assertEqual(out.read_text(), "bin1")
        out.write_text("stale\n")
        proc = self.run_rule("sequenza_seqz_binning", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_CONTENT": "bin2"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_text(), "bin2")
        out.write_text("stale\n")
        proc = self.run_rule("sequenza_seqz_binning", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        proc = self.run_rule("sequenza_seqz_binning", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_EMPTY": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


class FreecConfigTests(BaseShellTest):
    def freec_cfg(self):
        return {
            "freec_ini_template": str(ROOT / "scripts/config_exome.mini.ini"),
            "freec_chr_len_file": str(ROOT / "test/fixtures/cnv/freec_chrlen.txt"),
            "freec_chr_files": str(ROOT / "test/fixtures/cnv/freec_chr_fasta"),
            "freec_sambamba": "sambamba",
            "target_bed": str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed"),
            "threads": 10,
            "effective_threads": 10,
        }

    def test_freec_config_executes_with_staged_ref_input(self):
        tum = self.make_input("in/mini-T.bam", "bam")
        nc = self.make_input("in/mini-NC.bam", "bam")
        out = (self.out / self.genome /
               "results/cnv/paired/freec/mini/mini_config_freec.ini")
        inputs = {"Tum": str(tum), "NC": str(nc),
                  "ini_template": str(ROOT / "scripts/config_exome.mini.ini"),
                  "ref": str(self.staged_ref)}
        config = self.freec_cfg()
        proc = self.run_rule("freec_config", inputs, [str(out)], config=config)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        text = out.read_text()
        self.assertIn("mateFile = " + str(tum), text)
        self.assertIn("mateFile = " + str(nc), text)
        self.assertIn("captureRegions = " + config["target_bed"], text)
        self.assertIn("outputDir = " + str(out.parent), text)
        self.assertIn("SambambaThreads = 10", text)
        self.assertIn("maxThreads = 6", text)
        self.assertIn("[control]", text)
        self.assertIn("forceGCcontentNormalization = 0", text)

    def test_unpaired_freec_config_omits_control_and_sets_force_gc(self):
        tum = self.make_input("in/mini2-T.bam", "bam")
        config = self.freec_cfg()
        for run_type, expected_gc in (("wes", "1"),):
            with self.subTest(run_type=run_type):
                out = (self.out / self.genome /
                       "results/cnv/unpaired/freec/mini2/mini2_config_freec.ini")
                if out.exists():
                    out.unlink()
                inputs = {"Tum": str(tum),
                          "ini_template": str(ROOT / "scripts/config_exome.mini.ini"),
                          "ref": str(self.staged_ref)}
                proc = self.run_rule(
                    "unpair_freec_config", inputs, [str(out)],
                    config=dict(config, run_type=run_type), pair_id="mini2")
                self.assertEqual(proc.returncode, 0, proc.stderr)
                text = out.read_text()
                self.assertIn("mateFile = " + str(tum), text)
                self.assertNotIn("[control]", text)
                self.assertNotIn("mini-NC", text)
                self.assertIn("forceGCcontentNormalization = " + expected_gc, text)
                self.assertIn("captureRegions = " + config["target_bed"], text)
                self.assertIn("outputDir = " + str(out.parent), text)
                self.assertIn("SambambaThreads = 10", text)
                self.assertIn("maxThreads = 6", text)

    def test_unpaired_freec_config_failure_clears_stale_output(self):
        tum = self.make_input("in/mini2-T.bam", "bam")
        out = (self.out / self.genome /
               "results/cnv/unpaired/freec/mini2/mini2_config_freec.ini")
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale\n")
        inputs = {"Tum": str(tum),
                  "ini_template": str(self.tmp / "missing_template.ini"),
                  "ref": str(self.staged_ref)}
        proc = self.run_rule("unpair_freec_config", inputs, [str(out)],
                             config=self.freec_cfg(), pair_id="mini2")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())


STUB_RScript_WRITE = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(args) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("Rscript forced failure\n"); sys.exit(1)
out = None
if "--output" in args:
    i = args.index("--output")
    if i + 2 < len(args):
        out = args[i + 2]
elif "--param" in args:
    for i, a in enumerate(args):
        if a == "--param" and i + 2 < len(args) and args[i + 1] == "output_file":
            out = args[i + 2]
            break
if not out:
    sys.stderr.write("stub Rscript could not locate output path: %r\n" % args)
    sys.exit(2)
os.makedirs(os.path.dirname(out), exist_ok=True)
if os.environ.get("STUB_EMPTY") == "1":
    open(out, "w").write("")
else:
    open(out, "w").write(os.environ.get("STUB_CONTENT", "stub-output\n"))
'''


class MafMergeAndReportShellTests(BaseShellTest):
    MERGES = [
        ("merge_paired_maf", "results/maf/paired/mini/merge/mini.maf",
         "results/maf/paired/mini", 2),
        ("merge_unpaired_maf", "results/maf/unpaired/mini/merge/mini.maf",
         "results/maf/unpaired/mini", 2),
        ("merge_paired_germ_maf", "results/maf_germline/paired/mini/merge/mini.maf",
         "results/maf_germline/paired/mini", 2),
        ("merge_paired_germ_maf_no_caveman",
         "results/maf_germline/paired/mini/merge/mini.maf",
         "results/maf_germline/paired/mini", 1),
        ("merge_rna_maf", "results/mut/maf/mini/merge/mini.maf",
         "results/mut/maf/mini", 2),
    ]

    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "Rscript", STUB_RScript_WRITE)

    def test_maf_merge_shells_execute_with_stale_and_failure_checks(self):
        for i, (name, out_rel, dir_rel, ninputs) in enumerate(self.MERGES):
            with self.subTest(rule=name):
                mafs = [self.make_input("in/%s/%s.maf" % (name, j), "maf-%d\n" % j)
                        for j in range(ninputs)]
                inputs = {("maf%d" % (j + 1)): str(path)
                          for j, path in enumerate(mafs)}
                out = self.out / self.genome / out_rel
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text("stale\n")
                log = self.tmp / ("%s.jsonl" % name)
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(log),
                                          "STUB_CONTENT": "merged-%d\n" % i})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(out.read_text(), "merged-%d\n" % i)
                args = json.loads(log.read_text().splitlines()[-1])
                self.assertIn("scripts/merge_maf.R", args)
                pidx = args.index("--param")
                self.assertEqual(args[pidx + 1], "dir")
                self.assertEqual(args[pidx + 2],
                                 str(self.out / self.genome / dir_rel))
                for path in mafs:
                    self.assertIn(str(path), args)
                # rerun replaces stale; failure clears stale and fails closed
                out.write_text("stale-2\n")
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(log),
                                          "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("Rscript forced failure", proc.stderr)
                self.assertFalse(out.exists())

    def test_run_cancer_report_shell_executes_and_fails_closed(self):
        maf = self.make_input("in/somatic.maf", "maf\n")
        rmd = self.make_input("in/main.Rmd", "rmd\n")
        panel = self.make_input("in/somatic_panel.tsv", "panel\n")
        gender = self.make_input(
            "in/mini-gender.tsv",
            "#file\tgender\treads_chry\treads_chrx\tratio_chry_chrx\n"
            "mini-NC.bam\tmale\t4123\t124\t33.25\n")
        mapqc_t = self.make_input(
            "in/mini_T_mapqc.txt", "mapped read percentage: 98.75\n")
        mapqc_n = self.make_input(
            "in/mini_NC_mapqc.txt", "mapped read percentage: 99.10\n")
        out = (self.out / self.genome /
               "results/report/mini/mini_cancer_report.html")
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale\n")
        log = self.tmp / "report.jsonl"
        inputs = {"somatic_mut_maf": str(maf), "rmd_file": str(rmd),
                  "af_keygenes": str(panel),
                  "ngs_bit_sample_gender": str(gender),
                  "ngs_bit_mapqc_tumor": str(mapqc_t),
                  "ngs_bit_mapqc_normal": str(mapqc_n)}
        proc = self.run_rule("run_cancer_report", inputs, [str(out)],
                             env={"STUB_ARGS": str(log),
                                  "STUB_CONTENT": "<html>report</html>\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_text(), "<html>report</html>\n")
        args = json.loads(log.read_text().splitlines()[-1])
        self.assertIn("scripts/rmd.R", args)
        self.assertEqual(args[args.index("report_rmd") + 1], str(rmd))
        self.assertEqual(args[args.index("output_file") + 1], str(out))
        self.assertEqual(args[args.index("af_keygenes") + 1], str(panel))
        self.assertEqual(args[args.index("genome_version") + 1], "hg38_chr21")
        self.assertEqual(args[args.index("tumor_name") + 1], "mini")
        self.assertEqual(args[args.index("somatic_mut_maf") + 1], str(maf))
        self.assertEqual(args[args.index("ngs_bit_sample_gender") + 1],
                         str(gender))
        self.assertEqual(args[args.index("ngs_bit_mapqc_tumor") + 1],
                         str(mapqc_t))
        self.assertEqual(args[args.index("ngs_bit_mapqc_normal") + 1],
                         str(mapqc_n))
        # rerun replaces stale; failure and empty report fail closed
        out.write_text("stale-2\n")
        proc = self.run_rule("run_cancer_report", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        out.write_text("stale-3\n")
        proc = self.run_rule("run_cancer_report", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_EMPTY": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("produced no report", proc.stderr)
        self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
