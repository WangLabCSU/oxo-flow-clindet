#!/usr/bin/env python3
"""Executed tests for gated/optional RNA rules outside STAR/TRUST4."""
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


class BaseRnaRuleTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-optrna-"))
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
        self.target_bed = self.make_input("in/targets.bed", "chr21\t50\t150\n")
        self.cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "reference": str(self.input_ref),
            "target_bed": str(self.target_bed),
            "rna_gtf": str(ROOT / "test/fixtures/refs/annotations/mini_chr21.gtf"),
            "arriba_blacklist": str(self.make_input("in/blacklist.tsv", "chr1\t1\t2\tx\n")),
            "arriba_known_fusions": str(self.make_input("in/known.tsv", "chr21\tA\tB\n")),
            "arriba_protein_domains": str(self.make_input("in/domains.tsv", "chr21\t1\t2\td\n")),
            "isofox_mem_mb": 512,
            "sage_ref_genome_version": "hg38",
            "hmftools_ensembl_data_dir": str(self.make_input("in/ensembl/placeholder", "x\n")),
            "wes_pon": "",
            "mutect2_germline_vcf": str(self.make_input("in/germline.vcf.gz")),
            "vep_data": str(self.make_input("in/vep", "x\n")),
            "vep_species": "homo_sapiens",
            "ncbi_build": "GRCh38",
            "vep_cache_version": "114",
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
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("gatk forced failure\n"); sys.exit(1)
if "-O" in args:
    out = args[args.index("-O") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
'''

ARRIBA_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "arriba", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("arriba forced failure\n"); sys.exit(1)
out = args[args.index("-o") + 1]
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write("gene1\tgene2\tfusion\n")
'''

ISOFOX_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "isofox", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("isofox forced failure\n"); sys.exit(1)
sample = args[args.index("-sample") + 1]
out_dir = args[args.index("-output_dir") + 1]
os.makedirs(out_dir, exist_ok=True)
open(os.path.join(out_dir, sample + ".isf.fusions.csv"), "w").write("fusion,count\nF1,2\n")
open(os.path.join(out_dir, sample + ".isf.gene_data.csv"), "w").write("gene,count\nG1,5\n")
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
sub = args[0] if args else ""
value_flags = {"-f", "-m", "-e", "-o", "-i", "-T", "-s"}
pos = []
i = 1
while i < len(args):
    if args[i] in value_flags and i + 1 < len(args):
        i += 2
        continue
    if args[i].startswith("-"):
        i += 1
        continue
    pos.append(args[i]); i += 1
if sub in ("norm", "sort"):
    data = open(pos[-1], "rb").read()
else:
    data = open(pos[-1], "rb").read() if pos else sys.stdin.buffer.read()
if "-o" in args:
    out = args[args.index("-o") + 1]
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    open(out, "wb").write(data)
else:
    sys.stdout.buffer.write(data)
'''

LOFREQ_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
out = args[args.index("-o") + 1]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "lofreq", "args": args,
                             "stale_exists": os.path.exists(out)}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("lofreq forced failure\n"); sys.exit(1)
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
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
elif name == "teststrandbias.R":
    sys.stdout.write(sys.stdin.read())
elif name == "var2vcf_valid.pl":
    sys.stdin.read()
    sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "chr21\t10\t.\tA\tG\t50\tPASS\tDP=10\n")
'''

FREEBAYES_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "freebayes", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("freebayes forced failure\n"); sys.exit(1)
sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
'''

SAMTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "samtools", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("samtools forced failure\n"); sys.exit(1)
if args and args[0] == "mpileup":
    sys.stdout.write("chr21\t10\tA\t10\t....\n"); sys.exit(0)
sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

VARSCAN_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "varscan", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("varscan forced failure\n"); sys.exit(1)
if args and args[0] in ("mpileup2snp", "mpileup2indel"):
    sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    sys.exit(0)
sys.stderr.write("unexpected varscan args: %r\n" % args); sys.exit(2)
'''

VCF2MAF_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_VCF2MAF_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "vcf2maf.pl", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("vcf2maf forced failure\n"); sys.exit(1)
out = args[args.index("--output-maf") + 1]
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w").write("Hugo_Symbol\tChromosome\tStart_Position\nG1\tchr21\t10\n")
'''

REALPATH_STUB = r'''#!/usr/bin/env bash
echo "${1:-}"
'''


class RnaNonStarRuleTests(BaseRnaRuleTest):
    def setUp(self):
        super().setUp()
        for name, body in [
            ("gatk", GATK_STUB), ("arriba", ARRIBA_STUB),
            ("isofox", ISOFOX_STUB), ("bcftools", BCFTOOLS_STUB),
            ("lofreq", LOFREQ_STUB), ("vardict-java", VARDICT_STUB),
            ("teststrandbias.R", VARDICT_STUB),
            ("var2vcf_valid.pl", VARDICT_STUB),
            ("freebayes", FREEBAYES_STUB), ("samtools", SAMTOOLS_STUB),
            ("varscan", VARSCAN_STUB), ("vcf2maf.pl", VCF2MAF_STUB),
            ("realpath", REALPATH_STUB),
        ]:
            rule_harness.write_stub(self.stub, name, body)
        (self.stub / "vep").write_text("#!/usr/bin/env bash\nexit 0\n")
        (self.stub / "vep").chmod(0o755)
        self.bam = self.make_input("in/mini.bam", "bam")

    def test_arriba_fusion_staged_ref_rerun_and_failure_cleanup(self):
        out = self.tmp / "arriba.tsv"
        log = self.tmp / "arriba.jsonl"
        inputs = {"bam": str(self.bam), "stamp": str(self.make_input("in/star.log")),
                  "ref": str(self.staged_ref)}
        proc = self.run_rule("arriba_fusion", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-a") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-o") + 1], str(out))
        self.assertIn("fusion", out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("arriba_fusion", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("fusion", out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("arriba_fusion", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_isofox_call_staged_ref_and_stale_cleanup(self):
        isofox_dir = self.out / self.genome / "results/summary/isofox/mini"
        outs = [str(isofox_dir / "mini.isf.fusions.csv"),
                str(isofox_dir / "mini.isf.gene_data.csv")]
        log = self.tmp / "isofox.jsonl"
        inputs = {"bam": str(self.bam), "ref_genome": str(self.staged_ref)}
        proc = self.run_rule("isofox_call", inputs, outs,
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-ref_genome") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-sample") + 1], "mini")
        for p in outs:
            self.assertTrue(Path(p).exists(), p)
        self.assertIn("F1,2", Path(outs[0]).read_text())
        for p in outs:
            Path(p).write_text("stale\n")
        proc = self.run_rule("isofox_call", inputs, outs,
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        for p in outs:
            self.assertFalse(Path(p).exists(), p)

    def test_splitn_cigar_reads_staged_ref_and_scratch_cleanup(self):
        out = self.tmp / "split.bam"
        log = self.tmp / "gatk.jsonl"
        inputs = {"bam": str(self.bam), "ref": str(self.staged_ref)}
        proc = self.run_rule("SplitNCigarReads", inputs, [str(out)],
                             env={"STUB_GATK_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = json.loads(log.read_text().splitlines()[-1])
        self.assertEqual(entry["args"][entry["args"].index("-R") + 1], str(self.staged_ref))
        self.assertTrue(entry["java_dir_exists"])
        self.assertFalse(Path(entry["java_dir"]).exists(), "scratch dir leaked")
        out.write_text("stale\n")
        proc = self.run_rule("SplitNCigarReads", inputs, [str(out)],
                             env={"STUB_GATK_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

    def test_rna_haplotype_mutect2_and_filter_staged_ref(self):
        cases = [
            ("call_variants_HaplotypeCaller_rna",
             {"Tum": str(self.bam), "ref": str(self.staged_ref)}, "HaplotypeCaller"),
            ("mutect2_call", {"Tum": str(self.bam), "ref": str(self.staged_ref)},
             "Mutect2"),
            ("M2_filter_unpaired_rna",
             {"ref": str(self.staged_ref),
              "vcf": str(self.make_input("in/raw.vcf"))}, "FilterMutectCalls"),
        ]
        for idx, (name, inputs, tool) in enumerate(cases):
            with self.subTest(rule=name):
                out = self.tmp / ("rna_%d.vcf" % idx)
                log = self.tmp / ("rna_%d.jsonl" % idx)
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_GATK_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entry = json.loads(log.read_text().splitlines()[-1])
                self.assertEqual(entry["tool"], tool)
                self.assertEqual(entry["args"][entry["args"].index("-R") + 1],
                                 str(self.staged_ref))
                self.assertNotIn(str(self.input_ref), " ".join(entry["args"]))
                if tool != "FilterMutectCalls":
                    self.assertIn(str(self.target_bed), entry["args"])
                self.assertTrue(entry["java_dir_exists"])
                self.assertFalse(Path(entry["java_dir"]).exists())
                out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_GATK_LOG": str(log), "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())
        # mutect2_call PON branch on/off
        out = self.tmp / "mutect2_pon.vcf"
        pon = self.make_input("in/pon.vcf")
        self.make_input("in/pon.vcf.tbi", "tbi\n")
        for pon_val, expect in ((str(pon), True), ("", False)):
            with self.subTest(wes_pon=bool(pon_val)):
                log = self.tmp / "mutect2_pon.jsonl"
                proc = self.run_rule("mutect2_call",
                                     {"Tum": str(self.bam), "ref": str(self.staged_ref)},
                                     [str(out)],
                                     config={"wes_pon": pon_val},
                                     env={"STUB_GATK_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = json.loads(log.read_text().splitlines()[-1])["args"]
                if expect:
                    self.assertEqual(args[args.index("-pon") + 1], str(pon))
                else:
                    self.assertNotIn("-pon", args)

    def test_norm_filters_and_lofreq_rules(self):
        for name in ("norm_filter_HaplotypeCaller", "norm_filter_freebayes"):
            with self.subTest(rule=name):
                vcf = self.make_input("in/%s.vcf" % name,
                                      "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr21\t10\t.\tA\tG\t50\tPASS\t.\n")
                out = self.tmp / (name + ".out.vcf")
                log = self.tmp / (name + ".jsonl")
                inputs = {"vcf": str(vcf), "ref": str(self.staged_ref)}
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entries = [json.loads(x) for x in log.read_text().splitlines()]
                norm = [e for e in entries if e["args"][0] == "norm"][0]
                self.assertEqual(norm["args"][norm["args"].index("-f") + 1],
                                 str(self.staged_ref))
                self.assertIn("#CHROM", out.read_text())
                out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())

        # lofreq call + filter: stale output is removed before invocation
        out = self.tmp / "lofreq_raw.vcf"
        out.write_text("stale\n")
        log = self.tmp / "lofreq.jsonl"
        inputs = {"ref": str(self.staged_ref), "Tum": str(self.bam)}
        proc = self.run_rule("lofreq_call_up", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = json.loads(log.read_text().splitlines()[-1])
        self.assertEqual(entry["args"][entry["args"].index("-f") + 1],
                         str(self.staged_ref))
        self.assertFalse(entry["stale_exists"])
        out.write_text("stale\n")
        proc = self.run_rule("lofreq_call_up", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

        out2 = self.tmp / "lofreq.vcf"
        log2 = self.tmp / "lofreq_filter.jsonl"
        inputs2 = {"ref": str(self.staged_ref),
                   "vcf": str(self.make_input("in/lofreq_raw.vcf",
                                              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"))}
        proc = self.run_rule("lofreq_norm_filter", inputs2, [str(out2)],
                             env={"STUB_ARGS": str(log2)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("#CHROM", out2.read_text())
        out2.write_text("stale\n")
        proc = self.run_rule("lofreq_norm_filter", inputs2, [str(out2)],
                             env={"STUB_ARGS": str(log2), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out2.exists())

    def test_unpaired_rna_vardict_freebayes_and_varscan_calls(self):
        # VarDict single-mode pipeline
        out = self.tmp / "vardict_rna.vcf"
        log = self.tmp / "vardict_rna.jsonl"
        inputs = {"reference": str(self.staged_ref),
                  "regions": str(self.target_bed), "bam": str(self.bam)}
        proc = self.run_rule("unpaired_vardict_single_mode_rna", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn(str(self.staged_ref), log.read_text())
        self.assertIn("#CHROM", out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("unpaired_vardict_single_mode_rna", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

        # FreeBayes
        out = self.tmp / "freebayes_rna.vcf"
        log = self.tmp / "freebayes_rna.jsonl"
        inputs = {"ref": str(self.staged_ref), "bam": str(self.bam),
                  "regions": str(self.target_bed)}
        proc = self.run_rule("unpaired_freebayes_rna", inputs, [str(out)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-f") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-t") + 1], str(self.target_bed))
        self.assertIn("#CHROM", out.read_text())
        out.write_text("stale\n")
        proc = self.run_rule("unpaired_freebayes_rna", inputs, [str(out)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())

        # varscan2 mpileup + snp/indel calls
        mp = self.tmp / "tumor.mp"
        log = self.tmp / "samtools_rna.jsonl"
        inputs = {"regions": str(self.target_bed), "tumor": str(self.bam),
                  "ref": str(self.staged_ref)}
        proc = self.run_rule("varscan2_mpileup_unpaired_rna", inputs, [str(mp)],
                             env={"STUB_ARGS": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = json.loads(log.read_text().splitlines()[-1])["args"]
        self.assertEqual(args[args.index("-f") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-l") + 1], str(self.target_bed))
        self.assertTrue(mp.exists() and mp.stat().st_size > 0)
        mp.write_text("stale\n")
        proc = self.run_rule("varscan2_mpileup_unpaired_rna", inputs, [str(mp)],
                             env={"STUB_ARGS": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(mp.exists())

        for name, sub in (("varscan2_call_unpaired_snp_rna", "mpileup2snp"),
                          ("varscan2_call_unpaired_indel_rna", "mpileup2indel")):
            with self.subTest(rule=name):
                out = self.tmp / (name + ".vcf")
                qlog = self.tmp / (name + ".jsonl")
                inputs = {"ref": str(self.staged_ref),
                          "tumor": str(self.make_input("in/tumor.mp")),
                          "regions": str(self.target_bed)}
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(qlog)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = json.loads(qlog.read_text().splitlines()[-1])["args"]
                self.assertEqual(args[0], sub)
                self.assertIn("#CHROM", out.read_text())
                out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_ARGS": str(qlog), "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())

    def test_vcf2maf_rna_rules_use_staged_ref_and_fail_closed(self):
        names = (
            "vcf2maf_rna_HaplotypeCaller", "vcf2maf_rna_Mutect2",
            "vcf2maf_rna_vardict", "vcf2maf_rna_varscan2",
            "vcf2maf_rna_freebayes", "vcf2maf_rna_lofreq",
            "vcf2maf_HaplotypeCaller", "vcf2maf_Mutect2", "vcf2maf_vardict",
            "vcf2maf_varscan2", "vcf2maf_muse", "vcf2maf_germ_caveman",
            "vcf2maf_germ_strelkamanta",
            "vcf2maf_unpaired_HaplotypeCaller", "vcf2maf_unpaired_Mutect2",
            "vcf2maf_unpaired_freebayes", "vcf2maf_unpaired_lofreq",
            "vcf2maf_unpaired_strelka", "vcf2maf_unpaired_vardict",
            "vcf2maf_unpaired_varscan2",
        )
        for idx, name in enumerate(names):
            with self.subTest(rule=name):
                vcf = self.make_input("in/%d.vcf" % idx,
                                      "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                out = self.tmp / ("%d.maf" % idx)
                log = self.tmp / ("maf_%d.jsonl" % idx)
                inputs = {0: str(vcf), 1: str(self.staged_ref)}
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_VCF2MAF_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = json.loads(log.read_text().splitlines()[-1])["args"]
                self.assertEqual(args[args.index("--ref-fasta") + 1],
                                 str(self.staged_ref))
                self.assertEqual(args[args.index("--output-maf") + 1], str(out))
                self.assertEqual(args[args.index("--vep-path") + 1],
                                 str(self.stub))
                self.assertIn("G1\tchr21\t10", out.read_text())
                out.write_text("stale\n")
                proc = self.run_rule(name, inputs, [str(out)],
                                     env={"STUB_VCF2MAF_LOG": str(log),
                                          "STUB_FAIL": "1"})
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
