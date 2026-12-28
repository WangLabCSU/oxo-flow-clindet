#!/usr/bin/env python3
"""Executed tests for the WGS paired LUMPY + SVTyper rule chain."""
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


EXTRACT_STUB = r'''#!/usr/bin/env python3
import json, os, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args}) + "\n")
fail = os.environ.get("STUB_FAIL_CMD", "")
if tool == "extractSplitReads_BwaMem":
    if fail == "extract":
        sys.stderr.write("forced extractSplitReads_BwaMem failure\n")
        sys.exit(1)
    data = sys.stdin.read()
    rows = [l for l in data.splitlines() if l.strip()]
    sys.stdout.write("split:" + ",".join(rows) + "\n")
    sys.exit(0)
# samtools stub
cmd = args[0]
if cmd == "view":
    if fail == "view":
        sys.stderr.write("forced samtools view failure\n")
        sys.exit(1)
    if "-F" in args:
        sys.stdout.write("discordant1\ndiscordant2\n")
    else:
        sys.stdout.write("split-input1\n")
elif cmd == "sort":
    if fail == "sort":
        sys.stderr.write("forced samtools sort failure\n")
        sys.exit(1)
    out = args[args.index("-o") + 1]
    data = sys.stdin.read()
    rows = [l for l in data.splitlines() if l.strip()]
    with open(out, "w") as fh:
        if os.environ.get("STUB_EMPTY") != "1":
            fh.write("marker=%s\n" % os.environ.get("STUB_MARKER", "fresh"))
            fh.write("count=%d\n" % len(rows))
            for r in rows:
                fh.write(r + "\n")
elif cmd == "index":
    if fail == "index":
        sys.stderr.write("forced samtools index failure\n")
        sys.exit(1)
    bam = args[-1]
    if os.environ.get("STUB_SKIP_BAI") != "1":
        with open(bam + ".bai", "w") as fh:
            fh.write("BAI:%s\n" % os.path.basename(bam))
else:
    sys.stderr.write("unexpected samtools subcommand %r\n" % cmd)
    sys.exit(2)
'''


LUMPYEXPRESS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "lumpyexpress", "args": args}) + "\n")
if args[0] == "--help":
    print("usage: lumpyexpress -B bam -S spl -D disc -T tmp -o out.vcf")
    sys.exit(0)
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("forced lumpyexpress failure\n")
    sys.exit(1)
out = args[args.index("-o") + 1]
tmp = args[args.index("-T") + 1]
os.makedirs(tmp, exist_ok=True)
with open(os.path.join(tmp, "scratch.tmp"), "w") as fh:
    fh.write("temporary\n")
marker = os.environ.get("STUB_MARKER", "fresh")
if os.environ.get("STUB_EMPTY") == "1":
    open(out, "w").write("")
elif os.environ.get("STUB_NOHEADER") == "1":
    open(out, "w").write("not a vcf\n" + marker + "\n")
else:
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmini_T\tmini_NC\n")
        fh.write("chr21\t100\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\t0/0\n")
        fh.write("chr21\t300\tsv2\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=400\tGT\t0/1\t0/0\n")
        fh.write("#marker=%s\n" % marker)
'''


SVTyper_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "svtyper", "args": args,
                             "TMPDIR": os.environ.get("TMPDIR", "")}) + "\n")
if args == ["--help"]:
    print("usage: svtyper -i in.vcf -B tum,norm -o out.vcf")
    sys.exit(0)
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("forced svtyper failure\n")
    sys.exit(1)
in_vcf = args[args.index("-i") + 1]
bams = args[args.index("-B") + 1]
out = args[args.index("-o") + 1]
if not os.path.isfile(in_vcf):
    sys.stderr.write("input vcf missing\n")
    sys.exit(1)
if len(bams.split(",")) != 2:
    sys.stderr.write("expected two BAMs\n")
    sys.exit(1)
marker = os.environ.get("STUB_MARKER", "fresh")
if os.environ.get("STUB_EMPTY") == "1":
    open(out, "w").write("")
elif os.environ.get("STUB_NOHEADER") == "1":
    open(out, "w").write("not a vcf\n" + marker + "\n")
else:
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        fh.write("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmini_T\tmini_NC\n")
        fh.write("chr21\t100\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT:GQ\t0/1:99\t0/0:99\n")
        fh.write("#marker=%s\n" % marker)
'''


class LumpyTestBase(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-lumpy-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.cfg = {"output_dir": str(self.out), "genome_version": self.genome}
        self.args_log = self.tmp / "args.jsonl"
        rule_harness.write_stub(self.stub, "extractSplitReads_BwaMem", EXTRACT_STUB)
        rule_harness.write_stub(self.stub, "samtools", EXTRACT_STUB)
        rule_harness.write_stub(self.stub, "lumpyexpress", LUMPYEXPRESS_STUB)
        rule_harness.write_stub(self.stub, "svtyper", SVTyper_STUB)

    def make_input(self, rel, content="x\n"):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        return p

    def run_rule(self, name, inputs, outputs, env=None, pair_id="mini"):
        shell, _ = rule_harness.render_rule(
            self.rules, name, config=self.cfg, pair_id=pair_id,
            inputs=inputs, outputs=outputs,
        )
        for p in outputs:
            Path(p).parent.mkdir(parents=True, exist_ok=True)
        return rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env)

    def entries(self):
        return [json.loads(l) for l in self.args_log.read_text().splitlines()]

    def tmp_scratch_dirs(self):
        tmpdir = self.tmp / "tmp"
        if not tmpdir.exists():
            return []
        return [p for p in tmpdir.iterdir() if p.name.startswith("extract_lumpy")]


class ExtractEvidenceTests(LumpyTestBase):
    def test_extract_success_args_numeric_content_and_scratch_cleanup(self):
        for variant, suffix in (("tumor", "T"), ("normal", "NC")):
            with self.subTest(variant=variant):
                if self.args_log.exists():
                    self.args_log.unlink()
                for p in (self.tmp / "tmp").glob("extract_lumpy*"):
                    shutil.rmtree(str(p), ignore_errors=True)
                bam = self.make_input("in/%s.bam" % variant, "bam-data\n")
                base = self.out / self.genome / (
                    "results/sv/paired/lumpy/mini/evidence/mini-%s" % suffix)
                outputs = [
                    str(base) + ".discordants.bam",
                    str(base) + ".discordants.bam.bai",
                    str(base) + ".splitters.bam",
                    str(base) + ".splitters.bam.bai",
                ]
                rule_name = "extract_lumpy_evidence_" + variant
                proc = self.run_rule(rule_name, {"bam": str(bam)}, outputs,
                                     env={"STUB_ARGS": str(self.args_log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                calls = self.entries()
                views = [c["args"] for c in calls
                         if c["tool"] == "samtools" and c["args"][0] == "view"]
                self.assertEqual(len(views), 2, calls)
                disc_view = next(v for v in views if "-F" in v)
                self.assertEqual(disc_view[disc_view.index("-F") + 1], "1294")
                self.assertEqual(disc_view[disc_view.index("-f") + 1], "1")
                self.assertIn(str(bam), disc_view)
                split_view = next(v for v in views if "-h" in v)
                self.assertIn(str(bam), split_view)
                extract = [c["args"] for c in calls
                           if c["tool"] == "extractSplitReads_BwaMem"]
                self.assertEqual(extract, [["-i", "stdin"]])
                sorts = [c["args"] for c in calls
                         if c["tool"] == "samtools" and c["args"][0] == "sort"]
                self.assertEqual(len(sorts), 2)
                for s in sorts:
                    out_path = s[s.index("-o") + 1]
                    sort_tmp = s[s.index("-T") + 1]
                    self.assertNotEqual(Path(out_path).parent, Path(outputs[0]).parent)
                    self.assertIn("extract_lumpy_evidence_%s.mini." % variant,
                                  Path(out_path).parent.name)
                    self.assertIn("extract_lumpy_evidence_%s.mini." % variant,
                                  sort_tmp)
                indexes = [c["args"] for c in calls
                           if c["tool"] == "samtools" and c["args"][0] == "index"]
                self.assertEqual(len(indexes), 2)
                for idx in indexes:
                    self.assertNotEqual(Path(idx[-1]).parent, Path(outputs[0]).parent)
                disc = Path(outputs[0]).read_text().splitlines()
                spl = Path(outputs[2]).read_text().splitlines()
                self.assertEqual(disc[0], "marker=fresh")
                self.assertEqual(disc[1], "count=2")
                self.assertEqual(disc[2:], ["discordant1", "discordant2"])
                self.assertEqual(spl[0], "marker=fresh")
                self.assertEqual(spl[1], "count=1")
                self.assertEqual(spl[2], "split:split-input1")
                self.assertEqual(Path(outputs[1]).read_text().strip(),
                                 "BAI:discordants.bam")
                self.assertEqual(Path(outputs[3]).read_text().strip(),
                                 "BAI:splitters.bam")
                self.assertEqual(self.tmp_scratch_dirs(), [])

    def test_extract_rerun_replaces_stale_and_failure_clears_outputs(self):
        for variant, suffix in (("tumor", "T"), ("normal", "NC")):
            with self.subTest(variant=variant):
                bam = self.make_input("in/%s.bam" % variant)
                base = self.out / self.genome / (
                    "results/sv/paired/lumpy/mini/evidence/mini-%s" % suffix)
                outputs = [
                    str(base) + ".discordants.bam",
                    str(base) + ".discordants.bam.bai",
                    str(base) + ".splitters.bam",
                    str(base) + ".splitters.bam.bai",
                ]
                rule_name = "extract_lumpy_evidence_" + variant
                env = {"STUB_ARGS": str(self.args_log)}
                for p in outputs:
                    Path(p).parent.mkdir(parents=True, exist_ok=True)
                    Path(p).write_text("stale\n")
                proc = self.run_rule(rule_name, {"bam": str(bam)}, outputs,
                                     env=dict(env, STUB_MARKER="fresh1"))
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(Path(outputs[0]).read_text().splitlines()[0],
                                 "marker=fresh1")
                for p in outputs:
                    Path(p).write_text("stale2\n")
                proc = self.run_rule(rule_name, {"bam": str(bam)}, outputs,
                                     env=dict(env, STUB_MARKER="fresh2"))
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(Path(outputs[0]).read_text().splitlines()[0],
                                 "marker=fresh2")
                for fail_cmd in ("view", "sort", "index", "extract"):
                    with self.subTest(fail=fail_cmd):
                        for p in outputs:
                            Path(p).write_text("stale3\n")
                        proc = self.run_rule(
                            rule_name, {"bam": str(bam)}, outputs,
                            env=dict(env, STUB_FAIL_CMD=fail_cmd))
                        self.assertNotEqual(proc.returncode, 0)
                        for p in outputs:
                            self.assertFalse(Path(p).exists(), p)
                        self.assertEqual(self.tmp_scratch_dirs(), [])

    def test_extract_fails_closed_on_empty_or_missing_index(self):
        bam = self.make_input("in/mini.bam")
        base = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/evidence/mini-T")
        outputs = [
            str(base) + ".discordants.bam",
            str(base) + ".discordants.bam.bai",
            str(base) + ".splitters.bam",
            str(base) + ".splitters.bam.bai",
        ]
        env = {"STUB_ARGS": str(self.args_log)}
        for p in outputs:
            Path(p).parent.mkdir(parents=True, exist_ok=True)
            Path(p).write_text("stale\n")
        proc = self.run_rule("extract_lumpy_evidence_tumor",
                             {"bam": str(bam)}, outputs,
                             env=dict(env, STUB_SKIP_BAI="1"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("incomplete evidence", proc.stderr)
        for p in outputs:
            self.assertFalse(Path(p).exists(), p)
        for p in outputs:
            Path(p).write_text("stale\n")
        proc = self.run_rule("extract_lumpy_evidence_tumor",
                             {"bam": str(bam)}, outputs,
                             env=dict(env, STUB_EMPTY="1"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("incomplete evidence", proc.stderr)
        for p in outputs:
            self.assertFalse(Path(p).exists(), p)


class LumpyCallTests(LumpyTestBase):
    def inputs(self):
        base = "in/"
        return {
            "Tum": str(self.make_input(base + "T.bam")),
            "NC": str(self.make_input(base + "NC.bam")),
            "tumour_discordants": str(self.make_input(base + "T.disc.bam")),
            "tumour_splitters": str(self.make_input(base + "T.spl.bam")),
            "normal_discordants": str(self.make_input(base + "NC.disc.bam")),
            "normal_splitters": str(self.make_input(base + "NC.spl.bam")),
        }

    def test_lumpyexpress_args_vcf_numeric_and_rerun(self):
        inputs = self.inputs()
        vcf = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/mini.lumpy.vcf")
        env = {"STUB_ARGS": str(self.args_log)}
        proc = self.run_rule("lumpy_call_paired", inputs, [str(vcf)], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.entries()[-1]["args"]
        self.assertEqual(args[args.index("-B") + 1],
                         "%s,%s" % (inputs["Tum"], inputs["NC"]))
        self.assertEqual(args[args.index("-S") + 1],
                         "%s,%s" % (inputs["tumour_splitters"],
                                    inputs["normal_splitters"]))
        self.assertEqual(args[args.index("-D") + 1],
                         "%s,%s" % (inputs["tumour_discordants"],
                                    inputs["normal_discordants"]))
        tmp = args[args.index("-T") + 1]
        out_arg = args[args.index("-o") + 1]
        self.assertIn("lumpy_call_paired.mini.", tmp)
        self.assertIn("lumpy_call_paired.mini.", out_arg)
        lines = vcf.read_text().splitlines()
        variants = [l for l in lines if not l.startswith("#")]
        self.assertEqual(len(variants), 2)
        self.assertEqual(variants[0].split("\t")[6], "PASS")
        self.assertEqual(variants[1].split("\t")[4], "<DUP>")
        self.assertIn("#marker=fresh", lines)
        self.assertFalse(Path(tmp).exists())
        self.assertEqual(self.tmp_scratch_dirs(), [])
        # rerun replaces stale content
        vcf.write_text("stale\n")
        proc = self.run_rule("lumpy_call_paired", inputs, [str(vcf)],
                             env=dict(env, STUB_MARKER="fresh2"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("#marker=fresh2", vcf.read_text().splitlines())

    def test_lumpyexpress_failure_empty_or_headerless_fails_closed(self):
        inputs = self.inputs()
        vcf = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/mini.lumpy.vcf")
        for label, extra, needle in (
                ("fail", {"STUB_FAIL": "1"}, "forced lumpyexpress failure"),
                ("empty", {"STUB_EMPTY": "1"}, "no valid VCF"),
                ("headerless", {"STUB_NOHEADER": "1"}, "no valid VCF")):
            with self.subTest(case=label):
                vcf.parent.mkdir(parents=True, exist_ok=True)
                vcf.write_text("stale\n")
                proc = self.run_rule("lumpy_call_paired", inputs, [str(vcf)],
                                     env=dict({"STUB_ARGS": str(self.args_log)},
                                              **extra))
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(needle, proc.stderr)
                self.assertFalse(vcf.exists())
                self.assertEqual(self.tmp_scratch_dirs(), [])


class SvtyperTests(LumpyTestBase):
    def inputs(self):
        base = "in/"
        return {
            "vcf": str(self.make_input(base + "mini.lumpy.vcf",
                                       "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")),
            "tumour_bam": str(self.make_input(base + "mini-T.bam")),
            "tumour_bai": str(self.make_input(base + "mini-T.bam.bai")),
            "normal_bam": str(self.make_input(base + "mini-NC.bam")),
            "normal_bai": str(self.make_input(base + "mini-NC.bam.bai")),
        }

    def test_svtyper_args_genotype_assertions_and_scratch_cleanup(self):
        inputs = self.inputs()
        vcf = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/mini.lumpy.svtyper.vcf")
        env = {"STUB_ARGS": str(self.args_log)}
        proc = self.run_rule("lumpy_svtyper_paired", inputs, [str(vcf)], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = self.entries()[-1]
        args = entry["args"]
        self.assertEqual(args[args.index("-i") + 1], inputs["vcf"])
        self.assertEqual(args[args.index("-B") + 1],
                         "%s,%s" % (inputs["tumour_bam"], inputs["normal_bam"]))
        out_arg = args[args.index("-o") + 1]
        self.assertIn("lumpy_svtyper_paired.mini.", out_arg)
        self.assertIn("lumpy_svtyper_paired.mini.", entry["TMPDIR"])
        self.assertFalse(Path(entry["TMPDIR"]).exists())
        lines = vcf.read_text().splitlines()
        variants = [l for l in lines if not l.startswith("#")]
        self.assertEqual(len(variants), 1)
        fields = variants[0].split("\t")
        self.assertEqual(fields[6], "PASS")
        self.assertEqual(fields[8], "GT:GQ")
        self.assertEqual(fields[9:], ["0/1:99", "0/0:99"])
        self.assertIn("#marker=fresh", lines)
        self.assertEqual(self.tmp_scratch_dirs(), [])
        # rerun replaces stale content
        vcf.write_text("stale\n")
        proc = self.run_rule("lumpy_svtyper_paired", inputs, [str(vcf)],
                             env=dict(env, STUB_MARKER="fresh2"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("#marker=fresh2", vcf.read_text().splitlines())

    def test_svtyper_zero_variant_input_publishes_header_only_vcf(self):
        inputs = self.inputs()
        vcf = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/mini.lumpy.svtyper.vcf")
        proc = self.run_rule(
            "lumpy_svtyper_paired", inputs, [str(vcf)],
            env={"STUB_ARGS": str(self.args_log), "STUB_EMPTY": "1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = vcf.read_text().splitlines()
        self.assertEqual([l for l in lines if not l.startswith("#")], [])
        self.assertIn("#CHROM", "\n".join(lines))
        self.assertIn("##fileformat=VCFv4.2", lines[0])
        self.assertEqual(self.tmp_scratch_dirs(), [])

    def test_svtyper_failure_empty_or_headerless_fails_closed(self):
        base_inputs = self.inputs()
        # non-empty input with a data record: empty/headerless svtyper output
        # must fail closed rather than silently dropping the variant.
        nonempty_vcf = self.make_input(
            "in/nonempty.lumpy.vcf",
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmini_T\tmini_NC\n"
            "chr21\t100\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL\tGT\t0/1\t0/0\n")
        inputs = dict(base_inputs, vcf=str(nonempty_vcf))
        vcf = self.out / self.genome / (
            "results/sv/paired/lumpy/mini/mini.lumpy.svtyper.vcf")
        for label, extra, needle in (
                ("fail", {"STUB_FAIL": "1"}, "forced svtyper failure"),
                ("empty", {"STUB_EMPTY": "1"}, "no valid VCF"),
                ("headerless", {"STUB_NOHEADER": "1"}, "no valid VCF")):
            with self.subTest(case=label):
                vcf.parent.mkdir(parents=True, exist_ok=True)
                vcf.write_text("stale\n")
                proc = self.run_rule(
                    "lumpy_svtyper_paired", inputs, [str(vcf)],
                    env=dict({"STUB_ARGS": str(self.args_log)}, **extra))
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(needle, proc.stderr)
                self.assertFalse(vcf.exists())
                self.assertEqual(self.tmp_scratch_dirs(), [])


if __name__ == "__main__":
    unittest.main()
