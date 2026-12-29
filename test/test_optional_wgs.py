#!/usr/bin/env python3
"""Executed tests for gated/optional WGS, SV and CaVEMan rule shells."""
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


def args_of(line):
    return json.loads(line)


class BaseRuleTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-optwgs-"))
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
        self.staged_fai = Path(str(self.staged_ref) + ".fai")
        self.staged_fai.write_text("chr21\t900\t7\t60\t61\nchrX\t20000\t928\t60\t61\n")
        self.cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "reference": str(self.input_ref),
            "target_bed": str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed"),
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

    def make_input(self, rel, content="x\n"):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        return p

    def snapshot(self, path):
        return {p.name: p.read_bytes() for p in sorted(Path(path).iterdir())}


CAVEMAN_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": os.path.basename(sys.argv[0]), "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("caveman forced failure\n"); sys.exit(1)
if os.path.basename(sys.argv[0]) == "caveman.pl":
    for p in json.loads(os.environ.get("STUB_CAVEMAN_OUTS", "[]")):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "wb").write(os.environ.get("STUB_CONTENT", "fresh").encode())
    if os.environ.get("STUB_SILENT") != "1":
        print("caveman.pl stub ok")
else:
    out = args[args.index("-o") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    # marker file so tests can distinguish rerun content
    marker = out + ".marker"
    open(marker, "w").write(os.environ.get("STUB_CONTENT", "fresh"))
'''


class CavemanTests(BaseRuleTest):
    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "caveman.pl", CAVEMAN_STUB)
        rule_harness.write_stub(self.stub, "cgpFlagCaVEMan.pl", CAVEMAN_STUB)
        flag = self.tmp / "flagcfg"
        (flag / self.genome).mkdir(parents=True)
        self.flag_cfg = flag
        (flag / self.genome / "flag.vcf.config.ini").write_text("[flag]\n")
        (flag / "flag.to.vcf.convert.ini").write_text("[convert]\n")
        self.cfg["flag_config_dir"] = str(flag)

    def test_cm_call_staged_fai_validation_and_stale_cleanup(self):
        base = self.out / self.genome / "results/vcf/paired/mini/caveman"
        muts = base / "mini_T_vs_mini_NC.muts.ids.vcf.gz"
        snps = base / "mini_T_vs_mini_NC.snps.ids.vcf.gz"
        log = self.out / self.genome / "logs/paired/caveman/caveman_mini.log"
        ig_dir = self.out / self.genome / "results/cnv/paired/mini"
        ig_dir.mkdir(parents=True)
        tum = self.make_input("in/T.bam")
        nc = self.make_input("in/NC.bam")
        tcnv = self.make_input("in/Tcnv.bed")
        nccnv = self.make_input("in/NCcnv.bed")
        inputs = {"Tum": str(tum), "NC": str(nc), "Tcnv": str(tcnv),
                  "NCcnv": str(nccnv), "ref_fai": str(self.staged_fai)}
        outputs = [str(muts), str(snps), str(log)]
        args_log = self.tmp / "caveman.jsonl"
        env = {"STUB_ARGS": str(args_log), "STUB_CAVEMAN_OUTS": json.dumps([str(muts), str(snps)]),
               "STUB_CONTENT": "fresh1"}
        proc = self.run_rule("CM_call", inputs, outputs, env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = args_of(args_log.read_text().splitlines()[-1])
        args = entry["args"]
        self.assertEqual(args[args.index("-reference") + 1], str(self.staged_fai))
        self.assertNotIn(str(self.input_ref) + ".fai", " ".join(args))
        ig = Path(args[args.index("-ignore-file") + 1])
        self.assertEqual(ig.read_text(), "chrZzz\t1\t100\n")
        self.assertEqual(muts.read_bytes(), b"fresh1")
        self.assertTrue(snps.exists() and log.exists())
        self.assertIn("caveman.pl stub ok", log.read_text())
        self.assertFalse((self.input_ref_dir / "reference.fa.fai").exists())
        self.assertEqual(self.snapshot(self.input_ref_dir),
                         {"reference.fa": self.input_ref.read_bytes()})
        # rerun replaces stale outputs and ignores stale log
        muts.write_bytes(b"stale"); snps.write_bytes(b"stale"); log.write_text("stale")
        proc = self.run_rule("CM_call", inputs, outputs,
                             env=dict(env, STUB_CONTENT="fresh2"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(muts.read_bytes(), b"fresh2")
        # failure injection clears stale outputs/log and fails closed
        muts.write_bytes(b"stale"); snps.write_bytes(b"stale"); log.write_text("stale")
        proc = self.run_rule("CM_call", inputs, outputs,
                             env=dict(env, STUB_FAIL="1"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("caveman forced failure", proc.stderr)
        self.assertFalse(muts.exists() or snps.exists() or log.exists())

    def test_cm_call_fail_closed_when_tool_creates_no_vcfs(self):
        base = self.out / self.genome / "results/vcf/paired/mini/caveman"
        muts = base / "mini_T_vs_mini_NC.muts.ids.vcf.gz"
        snps = base / "mini_T_vs_mini_NC.snps.ids.vcf.gz"
        log = self.out / self.genome / "logs/paired/caveman/caveman_mini.log"
        (self.out / self.genome / "results/cnv/paired/mini").mkdir(parents=True)
        inputs = {"Tum": str(self.make_input("in/T.bam")),
                  "NC": str(self.make_input("in/NC.bam")),
                  "Tcnv": str(self.make_input("in/Tcnv.bed")),
                  "NCcnv": str(self.make_input("in/NCcnv.bed")),
                  "ref_fai": str(self.staged_fai)}
        proc = self.run_rule("CM_call", inputs, [str(muts), str(snps), str(log)],
                             env={"STUB_CAVEMAN_OUTS": "[]"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("did not produce expected VCFs", proc.stderr)
        self.assertFalse(muts.exists() or snps.exists() or log.exists())

    def test_cm_call_fail_closed_when_tool_log_empty(self):
        base = self.out / self.genome / "results/vcf/paired/mini/caveman"
        muts = base / "mini_T_vs_mini_NC.muts.ids.vcf.gz"
        snps = base / "mini_T_vs_mini_NC.snps.ids.vcf.gz"
        log = self.out / self.genome / "logs/paired/caveman/caveman_mini.log"
        (self.out / self.genome / "results/cnv/paired/mini").mkdir(parents=True)
        log.parent.mkdir(parents=True, exist_ok=True)
        log.write_text("stale log\n")
        inputs = {"Tum": str(self.make_input("in/T.bam")),
                  "NC": str(self.make_input("in/NC.bam")),
                  "Tcnv": str(self.make_input("in/Tcnv.bed")),
                  "NCcnv": str(self.make_input("in/NCcnv.bed")),
                  "ref_fai": str(self.staged_fai)}
        proc = self.run_rule(
            "CM_call", inputs, [str(muts), str(snps), str(log)],
            env={"STUB_CAVEMAN_OUTS": json.dumps([str(muts), str(snps)]),
                 "STUB_SILENT": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("produced no log output", proc.stderr)
        self.assertFalse(log.exists())

    def test_cm_flag_staged_fai_and_stale_cleanup(self):
        out_vcf = self.out / self.genome / "results/vcf/paired/mini/caveman.vcf"
        cav_dir = self.out / self.genome / "results/vcf/paired/mini/caveman"
        cav_dir.mkdir(parents=True)
        vcf = cav_dir / "mini_T_vs_mini_NC.muts.ids.vcf.gz"
        vcf.write_bytes(b"vcf")
        cav_log = self.out / self.genome / "logs/paired/caveman/caveman_mini.log"
        cav_log.parent.mkdir(parents=True)
        cav_log.write_text("caveman log\n")
        tum = self.make_input("in/T.bam")
        nc = self.make_input("in/NC.bam")
        inputs = {"Tum": str(tum), "NC": str(nc), "log": str(cav_log),
                  "vcf": str(vcf), "ref_fai": str(self.staged_fai)}
        args_log = self.tmp / "cmflag.jsonl"
        proc = self.run_rule("CM_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log),
                                  "STUB_CONTENT": "flag1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = args_of(args_log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-ref") + 1], str(self.staged_fai))
        self.assertEqual(args[args.index("-o") + 1], str(out_vcf))
        self.assertEqual(args[args.index("-i") + 1], str(vcf))
        self.assertTrue(Path(args[args.index("-c") + 1]).exists())
        self.assertTrue(Path(args[args.index("-v") + 1]).exists())
        self.assertIn("#CHROM", out_vcf.read_text())
        self.assertTrue(Path(str(out_vcf) + ".marker").read_text() == "flag1")
        # rerun overwrites stale output
        out_vcf.write_text("stale\n"); Path(str(out_vcf) + ".marker").write_text("stale")
        proc = self.run_rule("CM_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log),
                                  "STUB_CONTENT": "flag2"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(str(out_vcf) + ".marker").read_text(), "flag2")
        # failure injection removes stale output
        out_vcf.write_text("stale\n")
        proc = self.run_rule("CM_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log),
                                  "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out_vcf.exists())


BCFFILTER_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bcftools", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("bcftools forced failure\n"); sys.exit(1)
if not args or args[0] != "filter":
    sys.stderr.write("unexpected bcftools args: %r\n" % args); sys.exit(2)
out = args[args.index("-o") + 1]
os.makedirs(os.path.dirname(out), exist_ok=True)
if os.environ.get("STUB_EMPTY") == "1":
    open(out, "w").write("")
elif os.environ.get("STUB_HEADERLESS") == "1":
    # non-empty VCF body with no #CHROM header line
    open(out, "w").write(
        "##fileformat=VCFv4.2\n"
        "chr21\t10\t.\tA\tG\t50\tLowDP\tDP=20\n")
else:
    open(out, "w").write(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr21\t10\t.\tA\tG\t50\tLowDP\tDP=20\n")
'''


class CavemanOutputAndGermFlagTests(BaseRuleTest):
    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "bcftools", BCFFILTER_STUB)

    def test_cm_cnv_creates_empty_beds_and_clears_stale_content(self):
        base = self.out / self.genome / "results/cnv/paired/mini"
        tbed = base / "mini_Tcnv.bed"
        nbed = base / "mini_NCcnv.bed"
        base.mkdir(parents=True)
        tbed.write_text("stale-tumor\n")
        nbed.write_text("stale-normal\n")
        proc = self.run_rule("CM_cnv", {}, [str(tbed), str(nbed)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(tbed.exists() and nbed.exists())
        self.assertEqual(tbed.read_bytes(), b"")
        self.assertEqual(nbed.read_bytes(), b"")

    def test_cm_germ_flag_filters_snps_with_stale_and_failure_checks(self):
        out_vcf = self.out / self.genome / "results/vcf_germline/paired/mini/caveman.vcf"
        snp = self.make_input("in/mini.snps.ids.vcf.gz", "snp-vcf")
        out_vcf.parent.mkdir(parents=True)
        out_vcf.write_text("stale\n")
        args_log = self.tmp / "cmgerm.jsonl"
        inputs = {"snp": str(snp)}
        proc = self.run_rule("CM_germ_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = args_of(args_log.read_text().splitlines()[-1])
        args = entry["args"]
        self.assertEqual(args[0], "filter")
        self.assertEqual(args[args.index("-e") + 1], "DP<=30")
        self.assertEqual(args[args.index("-s") + 1], "LowDP")
        self.assertEqual(args[args.index("--mode") + 1], "x")
        self.assertIn(str(snp), args)
        self.assertEqual(args[args.index("-o") + 1], str(out_vcf))
        self.assertIn("LowDP", out_vcf.read_text())
        # rerun replaces stale output
        out_vcf.write_text("stale-again\n")
        proc = self.run_rule("CM_germ_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale-again", out_vcf.read_text())
        self.assertIn("LowDP", out_vcf.read_text())
        # failure injection clears stale output and fails closed
        out_vcf.write_text("stale-fail\n")
        proc = self.run_rule("CM_germ_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("bcftools forced failure", proc.stderr)
        self.assertFalse(out_vcf.exists())
        # empty/headerless output is rejected
        out_vcf.write_text("stale-empty\n")
        proc = self.run_rule("CM_germ_flag", inputs, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log), "STUB_EMPTY": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("empty or headerless VCF", proc.stderr)
        self.assertFalse(out_vcf.exists())

    def test_cm_germ_flag_rejects_nonempty_headerless_vcf(self):
        """Executed T1 branch: a non-empty VCF lacking a #CHROM header must
        fail closed (not just the zero-byte injection case)."""
        out_vcf = self.out / self.genome / "results/vcf_germline/paired/mini/caveman.vcf"
        snp = self.make_input("in/mini.snps.ids.vcf.gz", "snp-vcf")
        out_vcf.parent.mkdir(parents=True)
        out_vcf.write_text("stale\n")
        args_log = self.tmp / "cmgerm-headerless.jsonl"
        proc = self.run_rule("CM_germ_flag", {"snp": str(snp)}, [str(out_vcf)],
                             env={"STUB_ARGS": str(args_log),
                                  "STUB_HEADERLESS": "1"})
        self.assertNotEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("empty or headerless VCF", proc.stderr)
        self.assertFalse(out_vcf.exists(),
                         "headerless output must be removed on refusal")
        entry = args_of(args_log.read_text().splitlines()[-1])
        self.assertEqual(entry["args"][0], "filter")


DELLY_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "delly", "args": args,
                             "output_exists": (os.path.exists(args[args.index("-o") + 1]) if "-o" in args else None)}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("delly forced failure\n"); sys.exit(1)
if os.environ.get("STUB_NO_OUTPUT") == "1":
    sys.exit(0)
if "-o" in args:
    out = args[args.index("-o") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "wb").write(b"BCFdata")
else:
    sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr21\t10\td1\tA\t<BND>\t.\tPASS\tSVTYPE=BND;CT=3to5;CHR2=chr21;POS2=30\n")
'''

SVABA_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "svaba", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("svaba forced failure\n"); sys.exit(1)
prefix = args[args.index("-a") + 1]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
for suffix in (".svaba.somatic.sv.vcf", ".svaba.somatic.indel.vcf",
               ".svaba.unfiltered.somatic.sv.vcf"):
    open(prefix + suffix, "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
'''

BCFTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bcftools", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("bcftools forced failure\n"); sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
sub = args[0] if args else ""
if sub == "query" and "-l" in args:
    samples = os.environ.get("STUB_BCF_SAMPLES", "mini_T\nmini_NC\n")
    sys.stdout.write(samples if samples.endswith("\n") else samples + "\n")
    sys.exit(0)
if sub == "index":
    inp = args[-1]
    open(inp + ".csi", "wb").write(b"CSI")
    sys.exit(0)
if sub in ("view", "filter"):
    out = opt("-o")
    if os.environ.get("STUB_BCF_NO_OUTPUT") == "1":
        sys.exit(0)
    data = os.environ.get(
        "STUB_BCF_CONTENT",
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr21\t10\td1\tA\tG\t50\tPASS\t.\n")
    if out:
        os.makedirs(os.path.dirname(out), exist_ok=True)
        open(out, "w").write(data)
    else:
        sys.stdout.write(data)
    sys.exit(0)
sys.stderr.write("unexpected bcftools args: %r\n" % args); sys.exit(2)
'''

SANSA_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "sansa", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("sansa forced failure\n"); sys.exit(1)
if os.environ.get("STUB_NO_OUTPUT") == "1":
    sys.exit(0)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
anno = opt("-a")
query = opt("-o")
if anno:
    os.makedirs(os.path.dirname(anno), exist_ok=True)
    open(anno, "wb").write(os.environ.get("STUB_SANSA_BCF", "BCFanno").encode())
if query:
    os.makedirs(os.path.dirname(query), exist_ok=True)
    open(query, "w").write(os.environ.get("STUB_SANSA_QUERY", "gene\tcount\nTP53\t3\n"))
'''

CYVCF2_STUB = r'''import os
class Record:
    def __init__(self, chrom, pos, ident, ref, alt, info):
        self.CHROM = chrom
        self.POS = pos
        self.ID = ident
        self.REF = ref
        self.ALT = list(alt)
        self.INFO = dict(info)
    def set_pos(self, p0):
        self.POS = p0 + 1

class VCF:
    def __init__(self, path):
        log = os.environ.get("STUB_CYVCF2_LOG")
        if log:
            with open(log, "a") as fh:
                fh.write(path + "\n")
        if os.environ.get("STUB_CYVCF2_FAIL") == "1":
            raise RuntimeError("cyvcf2 forced failure")
        self.records = []
        self.info_header = []
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                info = {}
                if f[7] and f[7] != ".":
                    for kv in f[7].split(";"):
                        if "=" in kv:
                            k, v = kv.split("=", 1)
                            if v.isdigit():
                                v = int(v)
                            info[k] = v
                        else:
                            info[kv] = True
                self.records.append(Record(f[0], int(f[1]), f[2], f[3],
                                           f[4].split(","), info))
    def __iter__(self):
        return iter(self.records)
    def add_info_to_header(self, d):
        self.info_header.append(d)

class Writer:
    def __init__(self, path, vcf):
        self.path = path
        self.header = list(vcf.info_header)
        self.lines = []
    def write_record(self, r):
        info = ";".join(
            "%s=%s" % (k, v) if not isinstance(v, bool) else k
            for k, v in r.INFO.items())
        self.lines.append("\t".join([r.CHROM, str(r.POS), r.ID, r.REF,
                                     ",".join(r.ALT), ".", "PASS", info or "."]))
    def close(self):
        with open(self.path, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            for h in self.header:
                fh.write("##INFO=<ID=%s,Description=\"%s\",Type=%s,Number=.>\n" %
                         (h.get("ID"), h.get("Description", ""), h.get("Type", "String")))
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            fh.write("\n".join(self.lines) + "\n")
'''


class WgsSvTests(BaseRuleTest):
    def setUp(self):
        super().setUp()
        rule_harness.write_stub(self.stub, "delly", DELLY_STUB)
        rule_harness.write_stub(self.stub, "svaba", SVABA_STUB)
        rule_harness.write_stub(self.stub, "bcftools", BCFTOOLS_STUB)
        rule_harness.write_stub(self.stub, "sansa", SANSA_STUB)
        rule_harness.write_stub(self.stub, "gatk", GATK_STUB)
        bam_t = self.make_input("in/T.bam")
        bam_n = self.make_input("in/NC.bam")
        self.bams = (bam_t, bam_n)

    def test_sv_delly_uses_staged_ref_rerun_and_failure_cleanup(self):
        out = self.out / self.genome / "results/sv/paired/DELLY/mini/SV_delly_mini.bcf"
        log = self.tmp / "delly.jsonl"
        inputs = {"Tum": str(self.bams[0]), "NC": str(self.bams[1]),
                  "ref": str(self.staged_ref)}
        proc = self.run_rule("SV_delly", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = args_of(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-g") + 1], str(self.staged_ref))
        self.assertEqual(out.read_bytes(), b"BCFdata")
        self.assertNotIn(str(self.input_ref), " ".join(args))
        out.write_bytes(b"stale")
        proc = self.run_rule("SV_delly", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_bytes(), b"BCFdata")
        out.write_bytes(b"stale")
        proc = self.run_rule("SV_delly", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_sv_delly_germ_uses_staged_ref_and_clears_stale(self):
        out = self.out / self.genome / "results/sv/paired/DELLY/mini/SV_delly_mini_germ.vcf"
        log = self.tmp / "dellyg.jsonl"
        inputs = {"NC": str(self.bams[1]), "ref": str(self.staged_ref)}
        proc = self.run_rule("SV_delly_germ", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = args_of(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-g") + 1], str(self.staged_ref))
        self.assertIn("SVTYPE=BND", out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("SV_delly_germ", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_delly2bnd_executes_real_script_and_fails_closed(self):
        vcf = self.make_input("in/filter.vcf",
                              "##fileformat=VCFv4.2\n"
                              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                              "chr21\t10\td1\tA\t<BND>\t.\tPASS\tSVTYPE=BND;CT=3to5;CHR2=chr21;POS2=30\n")
        out = self.out / self.genome / "results/sv/paired/DELLY/mini/SV_delly_mini_filter_bnd.vcf"
        log = self.tmp / "cyvcf2.log"
        # unique breakpoint bases verify the staged reference is the one read
        seq = ["A"] * 100
        seq[9] = "G"
        seq[29] = "T"
        self.staged_ref.write_text(">chr21\n" + "".join(seq) + "\n")
        (self.stub / "cyvcf2.py").write_text(CYVCF2_STUB)
        env = {"PYTHONPATH": str(self.stub), "STUB_CYVCF2_LOG": str(log)}
        inputs = {0: str(vcf), 1: str(self.staged_ref)}
        proc = self.run_rule("delly2bnd", inputs, [str(out)], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn(str(vcf), log.read_text())
        self.assertNotIn(str(self.input_ref), log.read_text())
        lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
        self.assertEqual(len(lines), 2, out.read_text())
        first = lines[0].split("\t")
        second = lines[1].split("\t")
        self.assertEqual(first[1], "10")
        self.assertEqual(first[2], "d1_2nd")
        self.assertEqual(first[4], "G[chr21:30[")
        self.assertEqual(second[1], "30")
        self.assertEqual(second[2], "d1_1st")
        self.assertEqual(second[3], "T")
        self.assertEqual(second[4], "]chr21:10]T")
        # failure injection clears stale output
        out.write_text("stale\n")
        proc = self.run_rule("delly2bnd", inputs, [str(out)],
                             env=dict(env, STUB_CYVCF2_FAIL="1"))
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_sv_svaba_staged_ref_and_failure_cleanup(self):
        prefix = self.out / self.genome / "results/sv/paired/svaba/mini/mini"
        outs = [str(prefix) + s for s in (
            ".svaba.somatic.sv.vcf", ".svaba.somatic.indel.vcf",
            ".svaba.unfiltered.somatic.sv.vcf")]
        db = self.make_input("in/dbsnp.vcf.gz")
        log = self.tmp / "svaba.jsonl"
        inputs = {"Tum": str(self.bams[0]), "NC": str(self.bams[1]),
                  "dbsnp_indel": str(db), "ref": str(self.staged_ref)}
        proc = self.run_rule("SV_svaba", inputs, outs,
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = args_of(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-G") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-a") + 1], str(prefix))
        for p in outs:
            self.assertTrue(Path(p).exists(), p)
        for p in outs:
            Path(p).write_text("stale\n")
        proc = self.run_rule("SV_svaba", inputs, outs,
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        for p in outs:
            self.assertFalse(Path(p).exists(), p)


    def test_sv_delly_sample_map_filter_and_vcf_chain(self):
        # SV_delly_sample_tsv: real sample names -> tumor/control map, stale
        # cleanup, malformed sample list fail-closed, failure injection.
        base = self.out / self.genome / "results/sv/paired/DELLY/mini"
        base.mkdir(parents=True, exist_ok=True)
        bcf = self.make_input("in/SV_delly_mini.bcf", "BCFdata")
        samples = base / "SV_delly_mini.samples.tsv"
        log = self.tmp / "bcftools_map.jsonl"
        proc = self.run_rule("SV_delly_sample_tsv", {0: str(bcf)},
                             [str(samples)],
                             env={"STUB_ARGS": str(log),
                                  "STUB_BCF_SAMPLES": "mini_T\nmini_NC\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(samples.read_text(),
                         "mini_T\ttumor\nmini_NC\tcontrol\n")
        self.assertFalse(Path(str(samples) + ".samples.tmp").exists())
        self.assertFalse(Path(str(samples) + ".tmp").exists())
        args = args_of(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[:3], ["query", "-l", str(bcf)])
        # rerun with stale output replaced by fresh tool result
        samples.write_text("stale\n")
        proc = self.run_rule("SV_delly_sample_tsv", {0: str(bcf)},
                             [str(samples)],
                             env={"STUB_ARGS": str(log),
                                  "STUB_BCF_SAMPLES": "A\nB\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(samples.read_text(), "A\ttumor\nB\tcontrol\n")
        # one-sample BCF fails closed and removes stale output
        samples.write_text("stale\n")
        proc = self.run_rule("SV_delly_sample_tsv", {0: str(bcf)},
                             [str(samples)],
                             env={"STUB_ARGS": str(log),
                                  "STUB_BCF_SAMPLES": "only_T\n"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(samples.exists())
        # missing input preflight (tool not invoked) and failure injection
        log.unlink()
        proc = self.run_rule("SV_delly_sample_tsv",
                             {0: str(self.tmp / "missing.bcf")},
                             [str(samples)], env={"STUB_ARGS": str(log)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(log.exists())
        samples.write_text("stale\n")
        proc = self.run_rule("SV_delly_sample_tsv", {0: str(bcf)},
                             [str(samples)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(samples.exists())

        # SV_delly_filter_somatic: flags, atomic temp output, stale/fail/empty.
        somatic = base / "SV_delly_mini_somatic.bcf"
        samples.write_text("mini_T\ttumor\nmini_NC\tcontrol\n")
        dlog = self.tmp / "delly_filter_somatic.jsonl"
        inputs = {"bcf": str(bcf), "samples": str(samples)}
        proc = self.run_rule("SV_delly_filter_somatic", inputs, [str(somatic)],
                             env={"STUB_ARGS": str(dlog)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(somatic.read_bytes(), b"BCFdata")
        entry = args_of(dlog.read_text().splitlines()[-1])
        args = entry["args"]
        self.assertEqual(args[:6],
                         ["filter", "-p", "-f", "somatic", "-a", "0.05"])
        self.assertEqual(args[args.index("-s") + 1], str(samples))
        self.assertEqual(args[-1], str(bcf))
        self.assertNotEqual(args[args.index("-o") + 1], str(somatic))
        self.assertFalse(Path(str(somatic) + ".tmp.bcf").exists())
        somatic.write_bytes(b"stale")
        proc = self.run_rule("SV_delly_filter_somatic", inputs, [str(somatic)],
                             env={"STUB_ARGS": str(dlog), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(somatic.exists())
        somatic.write_bytes(b"stale")
        proc = self.run_rule("SV_delly_filter_somatic", inputs, [str(somatic)],
                             env={"STUB_ARGS": str(dlog),
                                  "STUB_NO_OUTPUT": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(somatic.exists())
        # missing sample map fails before invoking delly
        dlog.unlink()
        proc = self.run_rule("SV_delly_filter_somatic",
                             {"bcf": str(bcf),
                              "samples": str(self.tmp / "missing.tsv")},
                             [str(somatic)], env={"STUB_ARGS": str(dlog)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(dlog.exists())
        # missing BCF fails before invoking delly and clears stale output
        somatic.write_bytes(b"stale")
        if dlog.exists():
            dlog.unlink()
        proc = self.run_rule("SV_delly_filter_somatic",
                             {"bcf": str(self.tmp / "missing.bcf"),
                              "samples": str(samples)},
                             [str(somatic)], env={"STUB_ARGS": str(dlog)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("input BCF missing", proc.stderr)
        self.assertFalse(dlog.exists())
        self.assertFalse(somatic.exists())

        # SV_delly_to_vcf: index + PASS view, VCF validation and cleanup.
        somatic.write_bytes(b"BCFdata")
        vcf = base / "SV_delly_mini_somatic.vcf"
        slog = self.tmp / "bcftools_to_vcf.jsonl"
        proc = self.run_rule("SV_delly_to_vcf", {0: str(somatic)},
                             [str(vcf)],
                             env={"STUB_ARGS": str(slog)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("#CHROM", vcf.read_text())
        entries = [args_of(x)["args"] for x in slog.read_text().splitlines()]
        self.assertEqual(entries[0], ["index", "-f", str(somatic)])
        self.assertEqual(entries[1][:4], ["view", "-f", "PASS", "-O"])
        self.assertIn("#CHROM", vcf.read_text())
        vcf.write_text("stale\n")
        proc = self.run_rule("SV_delly_to_vcf", {0: str(somatic)}, [str(vcf)],
                             env={"STUB_ARGS": str(slog),
                                  "STUB_BCF_CONTENT": "no-header\n"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(vcf.exists())
        vcf.write_text("stale\n")
        proc = self.run_rule("SV_delly_to_vcf", {0: str(somatic)}, [str(vcf)],
                             env={"STUB_ARGS": str(slog), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(vcf.exists())
        # missing input BCF fails before bcftools and clears stale output
        vcf.write_text("stale\n")
        slog.unlink()
        proc = self.run_rule("SV_delly_to_vcf",
                             {0: str(self.tmp / "missing.bcf")}, [str(vcf)],
                             env={"STUB_ARGS": str(slog)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("input BCF missing", proc.stderr)
        self.assertFalse(slog.exists())
        self.assertFalse(vcf.exists())

        # delly_filter: PASS filter, atomic output, header validation.
        vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        filt = base / "SV_delly_mini_filter.vcf"
        flog = self.tmp / "bcftools_filter.jsonl"
        proc = self.run_rule("delly_filter", {0: str(vcf)}, [str(filt)],
                             env={"STUB_ARGS": str(flog),
                                  "STUB_BCF_CONTENT":
                                  "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                                  "chr21\t10\td1\tA\tG\t50\tPASS\t.\n"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len([l for l in filt.read_text().splitlines()
                              if not l.startswith("#")]), 1)
        fargs = args_of(flog.read_text().splitlines()[-1])["args"]
        self.assertEqual(fargs[:3], ["filter", "-i", 'FILTER="PASS"'])
        self.assertEqual(fargs[-1], str(vcf))
        self.assertNotEqual(fargs[fargs.index("-o") + 1], str(filt))
        filt.write_text("stale\n")
        proc = self.run_rule("delly_filter", {0: str(vcf)}, [str(filt)],
                             env={"STUB_ARGS": str(flog),
                                  "STUB_BCF_CONTENT": ""})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(filt.exists())
        # headerless non-empty output fails closed and clears stale output
        filt.write_text("stale\n")
        proc = self.run_rule("delly_filter", {0: str(vcf)}, [str(filt)],
                             env={"STUB_ARGS": str(flog),
                                  "STUB_BCF_CONTENT": "no-header\n"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("empty or headerless VCF", proc.stderr)
        self.assertFalse(filt.exists())
        filt.write_text("stale\n")
        proc = self.run_rule("delly_filter", {0: str(vcf)}, [str(filt)],
                             env={"STUB_ARGS": str(flog), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(filt.exists())
        # missing input VCF fails before bcftools and clears stale output
        filt.write_text("stale\n")
        flog.unlink()
        proc = self.run_rule("delly_filter",
                             {0: str(self.tmp / "missing.vcf")}, [str(filt)],
                             env={"STUB_ARGS": str(flog)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("input VCF missing", proc.stderr)
        self.assertFalse(flog.exists())
        self.assertFalse(filt.exists())

    def test_sansa_annotation_gated_branches(self):
        # Both SV_sansa_anno_svaba and SV_sansa_annodelly: exact sansa args,
        # temp outputs moved atomically, stale cleanup, failure and silent
        # output fail-closed, missing input preflight without invocation.
        db = self.make_input("in/sansa.fa", ">chr21\nACGT\n")
        g = self.make_input("in/sansa.gene_model", "chr21\t0\t900\tG1\n")
        for idx, (name, vcf_src) in enumerate([
                ("SV_sansa_anno_svaba", "in/svaba.vcf"),
                ("SV_sansa_annodelly", "in/delly_filter.vcf")]):
            with self.subTest(rule=name):
                vcf = self.make_input(vcf_src,
                                      "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                                      "chr21\t10\td1\tA\t<BND>\t.\tPASS\tSVTYPE=BND\n")
                base = self.tmp / ("sansa_out%d" % idx)
                base.mkdir()
                bcf_out = base / "anno.bcf"
                q_out = base / "query.tsv.gz"
                bo = self.tmp / ("sansa_%d.jsonl" % idx)
                inputs = {"vcf": str(vcf), "db": str(db), "g": str(g)}
                cfg = {"sansa_call": "sansa", "sansa_db": str(db),
                       "sansa_g": str(g)}
                proc = self.run_rule(name, inputs,
                                     [str(bcf_out), str(q_out)],
                                     config=cfg, env={"STUB_ARGS": str(bo)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(bcf_out.read_bytes(), b"BCFanno")
                self.assertEqual(q_out.read_text(), "gene\tcount\nTP53\t3\n")
                entry = args_of(bo.read_text().splitlines()[-1])
                args = entry["args"]
                self.assertEqual(args[:5], ["annotate", "-i", "Name", "-g", str(g)])
                self.assertEqual(args[args.index("-t") + 1], "10000")
                self.assertEqual(args[-1], str(vcf))
                self.assertNotEqual(args[args.index("-a") + 1], str(bcf_out))
                self.assertNotEqual(args[args.index("-o") + 1], str(q_out))
                self.assertEqual(sorted(p.name for p in base.iterdir()),
                                 ["anno.bcf", "query.tsv.gz"])
                # stale outputs replaced on rerun; no temp leftovers
                bcf_out.write_bytes(b"stale")
                q_out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(bcf_out), str(q_out)],
                                     config=cfg,
                                     env={"STUB_ARGS": str(bo),
                                          "STUB_SANSA_BCF": "fresh",
                                          "STUB_SANSA_QUERY": "fresh\t1\n"})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(bcf_out.read_bytes(), b"fresh")
                self.assertEqual(q_out.read_text(), "fresh\t1\n")
                # failure clears stale outputs
                bcf_out.write_bytes(b"stale")
                q_out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(bcf_out), str(q_out)],
                                     config=cfg,
                                     env={"STUB_ARGS": str(bo), "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(bcf_out.exists() or q_out.exists())
                self.assertEqual([p.name for p in base.iterdir()], [])
                # silent tool output fails closed
                bcf_out.write_bytes(b"stale")
                q_out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(bcf_out), str(q_out)],
                                     config=cfg,
                                     env={"STUB_ARGS": str(bo),
                                          "STUB_NO_OUTPUT": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(bcf_out.exists() or q_out.exists())
                # missing inputs fail before sansa invocation
                bo.unlink()
                proc = self.run_rule(name,
                                     {"vcf": str(vcf), "db": str(db),
                                      "g": str(self.tmp / "missing.g")},
                                     [str(bcf_out), str(q_out)],
                                     config=cfg, env={"STUB_ARGS": str(bo)})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(bo.exists())

    def test_svanno_svaba_gated_branch(self):
        # SV_svanno_svaba: staged gatk scratch, exact args, header validation,
        # stale cleanup, failure and headerless output fail-closed, missing
        # GTF preflight.
        vcf = self.make_input("in/svaba2.vcf",
                              "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                              "chr21\t10\td1\tA\t<BND>\t.\tPASS\tSVTYPE=BND\n")
        gtf = self.make_input("in/protein_coding.gtf",
                              "chr21\tHAVANA\tgene\t1\t900\t.\t+\t.\tgene_id \"G1\";\n")
        out = self.out / self.genome / "results/sv/paired/svaba/mini/mini_SVAnnotate.vcf"
        out.parent.mkdir(parents=True, exist_ok=True)
        log = self.tmp / "svanno_gatk.jsonl"
        cfg = {"svanno_gtf": str(gtf)}
        inputs = {"vcf": str(vcf), "gtf": str(gtf)}
        proc = self.run_rule("SV_svanno_svaba", inputs, [str(out)],
                             config=cfg, env={"STUB_GATK_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = args_of(log.read_text().splitlines()[-1])
        self.assertEqual(entry["tool"], "SVAnnotate")
        args = entry["args"]
        self.assertEqual(args[args.index("-V") + 1], str(vcf))
        self.assertEqual(args[args.index("--protein-coding-gtf") + 1], str(gtf))
        tmp_out = args[args.index("-O") + 1]
        self.assertTrue(tmp_out.startswith(entry["java_dir"] + "/"), tmp_out)
        self.assertTrue(entry["java_dir_exists"])
        self.assertFalse(Path(entry["java_dir"]).exists())
        self.assertIn("#CHROM", out.read_text())
        # stale output replaced on rerun
        out.write_text("stale\n")
        proc = self.run_rule("SV_svanno_svaba", inputs, [str(out)],
                             config=cfg, env={"STUB_GATK_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("#CHROM", out.read_text())
        self.assertNotEqual(out.read_text(), "stale\n")
        # headerless tool output fails closed and clears stale
        out.write_text("stale\n")
        proc = self.run_rule("SV_svanno_svaba", inputs, [str(out)],
                             config=cfg,
                             env={"STUB_GATK_LOG": str(log),
                                  "STUB_GATK_HEADERLESS": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        # tool failure clears stale output
        out.write_text("stale\n")
        proc = self.run_rule("SV_svanno_svaba", inputs, [str(out)],
                             config=cfg,
                             env={"STUB_GATK_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        # missing GTF fails before gatk invocation
        log.unlink()
        proc = self.run_rule("SV_svanno_svaba",
                             {"vcf": str(vcf),
                              "gtf": str(self.tmp / "missing.gtf")},
                             [str(out)], config=cfg,
                             env={"STUB_GATK_LOG": str(log)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(log.exists())


GATK_STUB = r'''#!/usr/bin/env python3
import json, os, re, sys
args = sys.argv[1:]
tool = args[0] if args else ""
opt = os.environ.get("_JAVA_OPTIONS", "")
m = re.search(r"-Djava\.io\.tmpdir=([^\s]+)", opt)
java_dir = m.group(1) if m else None
rec = {"tool": tool, "args": args, "java_dir": java_dir,
       "java_dir_exists": (os.path.isdir(java_dir) if java_dir else None),
       "stale_exists": (os.path.exists(os.environ["STUB_STALE_OUT"])
                        if os.environ.get("STUB_STALE_OUT") else None)}
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("gatk forced failure\n"); sys.exit(1)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
if tool == "BuildBamIndex":
    bam = val("-I")
    base = bam[:-4] if bam.endswith(".bam") else bam
    os.makedirs(os.path.dirname(bam), exist_ok=True)
    open(base + ".bai", "wb").write(b"BAI")
else:
    out = val("-O")
    if out:
        os.makedirs(os.path.dirname(out), exist_ok=True)
        if out.endswith(".bam"):
            open(out, "wb").write(b"BAM")
        elif out.endswith(".vcf"):
            if os.environ.get("STUB_GATK_HEADERLESS") == "1":
                open(out, "w").write("not-a-vcf\n")
            else:
                open(out, "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        else:
            open(out, "w").write("table\n")
'''

PICARD_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "picard", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("picard forced failure\n"); sys.exit(1)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
for flag in ("-O", "-H"):
    out = val(flag)
    if out:
        os.makedirs(os.path.dirname(out), exist_ok=True)
        open(out, "w").write("metric\n")
'''

SAMTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_SAMTOOLS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("samtools forced failure\n"); sys.exit(1)
if args and args[0] == "mpileup":
    sys.stdout.write("chr21\t10\tA\t10\t....\n")
    sys.exit(0)
sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

CONFIG_TOOL_STUB = r'''#!/usr/bin/env python3
import json, os, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("config tool forced failure\n"); sys.exit(1)
run_dir = args[args.index("--runDir") + 1]
os.makedirs(run_dir, exist_ok=True)
wf = os.path.join(run_dir, "runWorkflow.py")
open(wf, "w").write("#!/usr/bin/env bash\necho \"stub runWorkflow ok\"\nexit 0\n")
os.chmod(wf, 0o755)
print("stub %s configured" % tool)
base = os.path.join(run_dir, "results", "variants")
os.makedirs(base, exist_ok=True)
if tool == "configManta.py":
    open(os.path.join(base, "candidateSmallIndels.vcf.gz"), "wb").write(b"manta\n")
    open(os.path.join(base, "somaticSV.vcf.gz"), "wb").write(b"sv\n")
elif tool == "configureStrelkaGermlineWorkflow.py":
    open(os.path.join(base, "variants.vcf.gz"), "wb").write(b"strelka\n")
elif tool == "configureStrelkaSomaticWorkflow.py":
    open(os.path.join(base, "somatic.snvs.vcf.gz"), "wb").write(b"snv\n")
    open(os.path.join(base, "somatic.indels.vcf.gz"), "wb").write(b"indel\n")
'''

VARDICT_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": os.path.basename(sys.argv[0]), "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("vardict forced failure\n"); sys.exit(1)
name = os.path.basename(sys.argv[0])
if name == "vardict-java":
    sys.stdout.write("chr21\t10\tA\tG\t10\t5\n")
elif name == "testsomatic.R":
    sys.stdout.write(sys.stdin.read())
elif name in ("var2vcf_paired.pl", "var2vcf_valid.pl"):
    sys.stdin.read()
    out = sys.stdout
    out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    out.write("chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=StrongSomatic;SSF=0.01\n")
'''


class WgsCallerTests(BaseRuleTest):
    def setUp(self):
        super().setUp()
        for name, body in [("gatk", GATK_STUB), ("picard", PICARD_STUB),
                           ("samtools", SAMTOOLS_STUB)]:
            rule_harness.write_stub(self.stub, name, body)
        self.bam_t = self.make_input("in/T.bam")
        self.bam_n = self.make_input("in/NC.bam")

    def _gatk(self, name, inputs, outputs, extra_cfg=None, env=None,
              stale=None, expect_tool=None):
        log = self.tmp / (name + ".jsonl")
        e = {"STUB_GATK_LOG": str(log)}
        if stale:
            e["STUB_STALE_OUT"] = str(stale)
        if env:
            e.update(env)
        cfg = {"mutect2_germline_vcf": str(self.make_input("in/germline.vcf.gz")),
               "wgs_pon": "", "target_bed": str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed")}
        if extra_cfg:
            cfg.update(extra_cfg)
        proc = self.run_rule(name, inputs, outputs, config=cfg, env=e)
        entries = [json.loads(x) for x in log.read_text().splitlines()] if log.exists() else []
        if expect_tool:
            self.assertTrue(entries, proc.stderr)
            self.assertEqual(entries[-1]["tool"], expect_tool)
        return proc, entries

    def test_wgs_caller_rules_use_staged_ref_and_clear_stale(self):
        wgs_bed = self.make_input("in/wgs_regions.bed", "chr21\t0\t900\n")
        exome_bed = str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed")
        cases = [
            ("mutect2_wgs", {"Tum": str(self.bam_t), "NC": str(self.bam_n),
                             "ref": str(self.staged_ref)}, "Mutect2"),
            ("call_variants_HaplotypeCaller_wgs",
             {"Tum": str(self.bam_t), "NC": str(self.bam_n), "ref": str(self.staged_ref)},
             "HaplotypeCaller"),
            ("M2_ST_wgs", {"Tum": str(self.bam_t), "af_vcf": str(self.make_input("in/af.vcf")),
                           "ref": str(self.staged_ref), "regions": str(wgs_bed)},
             "GetPileupSummaries"),
            ("M2_SNC_wgs", {"NC": str(self.bam_n), "af_vcf": str(self.make_input("in/af.vcf")),
                            "ref": str(self.staged_ref), "regions": str(wgs_bed)},
             "GetPileupSummaries"),
            ("M2_filter_wgs", {"ref": str(self.staged_ref),
                               "vcf": str(self.make_input("in/raw.vcf")),
                               "table": str(self.make_input("in/t.table")),
                               "seg": str(self.make_input("in/seg.table")),
                               "ctam": str(self.make_input("in/contam.table"))},
             "FilterMutectCalls"),
        ]
        for idx, (name, inputs, tool) in enumerate(cases):
            with self.subTest(rule=name):
                out = self.tmp / ("wgs_%d.out" % idx)
                if name == "mutect2_wgs":
                    outs = [str(out) + ".vcf"]
                else:
                    outs = [str(out) + (".vcf" if "filter" in name or "Haplotype" in name or name == "M2_filter_wgs" else ".table")]
                # align extension with rule expectations
                if name == "mutect2_wgs":
                    outs = [str(out) + ".vcf"]
                proc, entries = self._gatk(name, inputs, outs, stale=None,
                                           expect_tool=tool)
                # some tools above got placeholder config; run again after
                # creating stale to prove cleanup. First success already ran.
                self.assertEqual(proc.returncode, 0, name + ": " + proc.stderr)
                argv = " ".join(entries[-1]["args"])
                self.assertIn(str(self.staged_ref), argv, name)
                self.assertNotIn(str(self.input_ref), argv, name)
                if name in ("M2_ST_wgs", "M2_SNC_wgs"):
                    args = entries[-1]["args"]
                    self.assertEqual(args[args.index("-L") + 1], str(wgs_bed), name)
                    self.assertNotIn(exome_bed, argv, name)
                self.assertTrue(entries[-1]["java_dir_exists"], name)
                self.assertTrue(Path(outs[0]).exists(), name)
                # stale cleanup on rerun after successful tool
                Path(outs[0]).write_text("stale\n")
                proc2, entries2 = self._gatk(name, inputs, outs, stale=outs[0],
                                             expect_tool=tool)
                self.assertEqual(proc2.returncode, 0, name + ": " + proc2.stderr)
                self.assertFalse(entries2[-1]["stale_exists"], name)
                # failure injection: stale removed and no output published
                Path(outs[0]).write_text("stale\n")
                proc3, _ = self._gatk(name, inputs, outs, env={"STUB_FAIL": "1"})
                self.assertNotEqual(proc3.returncode, 0, name)
                self.assertFalse(Path(outs[0]).exists(), name)

    def test_mutect2_wgs_pon_branch(self):
        out = self.tmp / "pon.vcf"
        inputs = {"Tum": str(self.bam_t), "NC": str(self.bam_n),
                  "ref": str(self.staged_ref)}
        pon = self.make_input("in/pon.vcf")
        self.make_input("in/pon.vcf.tbi", "tbi\n")
        proc, entries = self._gatk("mutect2_wgs", inputs, [str(out)],
                                   extra_cfg={"wgs_pon": str(pon)},
                                   expect_tool="Mutect2")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = entries[-1]["args"]
        self.assertEqual(args[args.index("-pon") + 1], str(pon))
        self.assertEqual(args[args.index("-R") + 1], str(self.staged_ref))
        out.unlink()
        proc, entries = self._gatk("mutect2_wgs", inputs, [str(out)],
                                   extra_cfg={"wgs_pon": ""},
                                   expect_tool="Mutect2")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("-pon", entries[-1]["args"])

    def test_varscan2_mpileup_wgs_uses_staged_ref_and_clears_stale(self):
        out0 = self.tmp / "NC.mp"
        out1 = self.tmp / "T.mp"
        log = self.tmp / "samtools.jsonl"
        inputs = {"ref": str(self.staged_ref),
                  "normal": str(self.bam_n), "tumor": str(self.bam_t)}
        proc = self.run_rule("varscan2_mpileup_wgs", inputs, [str(out0), str(out1)],
                             env={"STUB_SAMTOOLS_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = [json.loads(x) for x in log.read_text().splitlines()]
        self.assertEqual(len(entries), 2)
        for e in entries:
            self.assertEqual(e["args"][e["args"].index("-f") + 1], str(self.staged_ref))
            self.assertNotIn(str(self.input_ref), " ".join(e["args"]))
        self.assertTrue(out0.exists() and out1.exists())
        out0.write_text("stale\n"); out1.write_text("stale\n")
        proc = self.run_rule("varscan2_mpileup_wgs", inputs, [str(out0), str(out1)],
                             env={"STUB_SAMTOOLS_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out0.exists() or out1.exists())

    def test_vardict_wgs_bed_wgs_from_staged_fai(self):
        out = self.tmp / "wgs.bed"
        proc = self.run_rule("vardict_wgs_bed_wgs",
                             {0: str(self.staged_fai)}, [str(out)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_text(),
                         "chr21\t0\t900\nchrX\t0\t20000\n")
        # failure injection clears stale output
        out.write_text("stale\n")
        proc = self.run_rule("vardict_wgs_bed_wgs",
                             {0: str(self.tmp / "missing.fai")}, [str(out)])
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_vardict_paired_mode_wgs_pipeline_and_failure_cleanup(self):
        for name in ("testsomatic.R", "var2vcf_paired.pl"):
            rule_harness.write_stub(self.stub, name, VARDICT_STUB)
        vardict_args = self.tmp / "vardict_args.jsonl"
        # vardict-java logs to STUB_ARGS and var2vcf logs there too; use one log
        for name in ("testsomatic.R", "var2vcf_paired.pl"):
            rule_harness.write_stub(self.stub, name,
                                    VARDICT_STUB.replace("STUB_ARGS", "STUB_ARGS"))
        # install vardict-java as separate stub sharing the same log
        (self.stub / "vardict-java").write_text(VARDICT_STUB)
        (self.stub / "vardict-java").chmod(0o755)
        out = self.tmp / "vardict_wgs.vcf"
        regions = self.make_input("in/regions.bed", "chr21\t0\t900\n")
        inputs = {"reference": str(self.staged_ref), "regions": str(regions),
                  "bam": str(self.bam_t), "normal": str(self.bam_n)}
        proc = self.run_rule("vardict_paired_mode_wgs", inputs, [str(out)],
                             env={"STUB_ARGS": str(vardict_args)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        log_text = vardict_args.read_text()
        self.assertIn(str(self.staged_ref), log_text)
        self.assertNotIn(str(self.input_ref), log_text)
        self.assertTrue(out.exists() and "#CHROM" in out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("vardict_paired_mode_wgs", inputs, [str(out)],
                             env={"STUB_ARGS": str(vardict_args),
                                  "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_wgs_picard_stats_use_staged_ref_and_clear_stale(self):
        for name, tool, exts in [
            ("picard_collect_wgs_tumor", "CollectWgsMetrics", [".txt"]),
            ("picard_collect_wgs_normal", "CollectWgsMetrics", [".txt"]),
            ("picard_flength_wgs_tumor", "picard", [".txt", ".pdf"]),
            ("picard_flength_wgs_normal", "picard", [".txt", ".pdf"]),
        ]:
            with self.subTest(rule=name):
                base = self.tmp / name
                outs = [str(base) + ext for ext in exts]
                inputs = {"bam": str(self.bam_t), "ref": str(self.staged_ref)}
                proc, entries = self._gatk(name, inputs, outs,
                                           expect_tool=tool)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                argv = " ".join(entries[-1]["args"])
                self.assertIn(str(self.staged_ref), argv)
                self.assertNotIn(str(self.input_ref), argv)
                for p in outs:
                    self.assertTrue(Path(p).exists(), p)
                for p in outs:
                    Path(p).write_text("stale\n")
                proc, entries = self._gatk(name, inputs, outs,
                                           expect_tool=tool)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for p in outs:
                    self.assertTrue(Path(p).exists(), p)
                    self.assertNotEqual(Path(p).read_text(), "stale\n")
                for p in outs:
                    Path(p).write_text("stale\n")
                proc, _ = self._gatk(name, inputs, outs, env={"STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                for p in outs:
                    self.assertFalse(Path(p).exists(), p)

    def test_wgs_manta_strelka_rules_use_staged_ref_and_clear_stale(self):
        for tool in ("configManta.py", "configureStrelkaGermlineWorkflow.py",
                     "configureStrelkaSomaticWorkflow.py"):
            rule_harness.write_stub(self.stub, tool, CONFIG_TOOL_STUB)
        cases = [
            ("call_config_strelka_wgs", "configManta.py", "Manta", 3),
            ("call_strelka_manta_wgs", "configureStrelkaGermlineWorkflow.py", "StrelkaManta", 2),
            ("call_strelka_somatic_manta_wgs", "configureStrelkaSomaticWorkflow.py",
             "StrelkaSomaticManta", 3),
        ]
        for idx, (name, tool, subdir, nout) in enumerate(cases):
            with self.subTest(rule=name):
                base = self.out / self.genome / "results/vcf/paired/mini" / subdir
                base.mkdir(parents=True, exist_ok=True)
                # stale runDir marker and stale log
                (base / "stale.extra").write_text("stale\n")
                outs = [str(self.tmp / ("manta_%d_%d" % (idx, i))) for i in range(nout)]
                args_log = self.tmp / ("manta_%d.jsonl" % idx)
                inputs = {"Tum": str(self.bam_t), "NC": str(self.bam_n),
                          "ref": str(self.staged_ref)}
                if "strelka" in name:
                    inputs["indelcd"] = str(self.make_input("in/indels.vcf.gz"))
                proc = self.run_rule(name, inputs, outs,
                                     env={"STUB_ARGS": str(args_log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entries = [json.loads(x) for x in args_log.read_text().splitlines()]
                self.assertEqual(entries[-1]["tool"], tool)
                argv = entries[-1]["args"]
                self.assertIn(str(self.staged_ref), argv)
                self.assertNotIn(str(self.input_ref), argv)
                self.assertFalse((base / "stale.extra").exists())
                log_path = Path(outs[-1])
                log_text = log_path.read_text()
                self.assertIn("configured", log_text)
                self.assertIn("stub runWorkflow ok", log_text)
                # stale log cleared before tool on failure
                stale_log = Path(outs[-1])
                stale_log.write_text("stale\n")
                proc = self.run_rule(name, inputs, outs,
                                     env={"STUB_ARGS": str(args_log),
                                          "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(stale_log.exists())


if __name__ == "__main__":
    unittest.main()
