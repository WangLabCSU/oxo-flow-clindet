#!/usr/bin/env python3
"""Executed shell tests for shared reference/target-BED staging and MuSE."""
import copy
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import check_static  # noqa: E402
import rule_harness  # noqa: E402

REF_REL = "results/ref/reference"
BED_REL = "results/ref/target_bed"

STUB_SAMTOOLS = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
    sys.stderr.write("samtools: forced failure\n"); sys.exit(1)
if args and args[0] == "faidx":
    fasta = args[1]
    with open(fasta + ".fai", "w") as fh:
        fh.write("chr21\t900\t7\t60\t61\nchrX\t20000\t8\t60\t61\n")
    sys.exit(0)
if args and args[0] == "fixmate":
    sys.stdout.buffer.write(sys.stdin.buffer.read()); sys.exit(0)
if args and args[0] == "sort":
    out = args[args.index("-o") + 1] if "-o" in args else None
    data = sys.stdin.buffer.read()
    if out:
        open(out, "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
    sys.exit(0)
if args and args[0] == "index":
    open(args[1] + ".bai", "wb").write(b"idx"); sys.exit(0)
sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

STUB_BWA = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BWA_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_BWA_FAIL") == "1":
    sys.stderr.write("bwa: forced failure\n"); sys.exit(1)
if args and args[0] == "index":
    fasta = args[1]
    for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
        open(fasta + ext, "wb").write(b"idx-" + ext.encode())
    sys.exit(0)
if args and args[0] == "mem":
    sys.stdout.buffer.write(open(os.environ["STUB_BAM"], "rb").read())
    sys.exit(0)
sys.stderr.write("unexpected bwa args: %r\n" % args); sys.exit(2)
'''

STUB_BCFTOOLS = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BCFTOOLS_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_BCFTOOLS_FAIL") == "1":
    sys.stderr.write("bcftools: forced failure\n"); sys.exit(1)
sub = args[0] if args else ""
def opt_value(flag):
    return args[args.index(flag)+1] if flag in args else None
def positional():
    out = []
    i = 1
    value_flags = {"-T", "-e", "-i", "-f", "-o", "--header-lines", "-R", "-s"}
    while i < len(args):
        a = args[i]
        if a in value_flags:
            i += 2; continue
        if a.startswith("-"):
            i += 1; continue
        out.append(a); i += 1
    return out
if sub == "annotate":
    src = os.environ["STUB_BCFTOOLS_SRC"]
    out = opt_value("-o")
    data = open(src, "rb").read()
    header_file = opt_value("--header-lines")
    if header_file:
        extra = open(header_file, "rb").read()
        lines = data.splitlines(True)
        out_lines = []
        for line in lines:
            if line.startswith(b"#CHROM"):
                out_lines.append(extra)
            out_lines.append(line)
        data = b"".join(out_lines)
    if out:
        open(out, "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
    sys.exit(0)
if sub in ("norm", "view"):
    pos = positional()
    if pos:
        data = open(pos[0], "rb").read()
    else:
        data = sys.stdin.buffer.read()
    out = opt_value("-o")
    if out:
        open(out, "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
    sys.exit(0)
sys.stderr.write("unexpected bcftools args: %r\n" % args); sys.exit(2)
'''

STUB_BGZIP = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_BGZIP_FAIL") == "1":
    sys.stderr.write("bgzip forced failure\n"); sys.exit(1)
src = args[-1]
data = open(src, "rb").read()
if "-c" in args:
    sys.stdout.buffer.write(data)
else:
    open(src + ".gz", "wb").write(data)
'''

STUB_TABIX = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_TABIX_FAIL") == "1":
    sys.stderr.write("tabix forced failure\n"); sys.exit(1)
path = args[-1]
open(path + ".tbi", "wb").write(b"TBI:" + open(path, "rb").read()[:40])
'''

STUB_CONFIG_TOOL = r'''#!/usr/bin/env python3
import os, sys, json
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
run_dir = args[args.index("--runDir") + 1] if "--runDir" in args else ""
call_regions = args[args.index("--callRegions") + 1] if "--callRegions" in args else None
log = os.environ.get("STUB_ARGS")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args, "callRegions": call_regions}) + "\n")
if os.environ.get("STUB_FAIL") == "1" or os.environ.get("STUB_CONFIG_FAIL") == "1":
    sys.stdout.write("config-tool stdout diagnostic: %s\n" % tool)
    sys.stderr.write("config tool forced failure: %s\n" % tool)
    sys.exit(1)
os.makedirs(run_dir, exist_ok=True)
silent = os.environ.get("STUB_SILENT") == "1"
if silent:
    wf_script = "#!/usr/bin/env bash\nexit 0\n"
elif os.environ.get("STUB_RUNWORKFLOW_FAIL") == "1":
    wf_script = ("#!/usr/bin/env bash\n"
                 "echo \"runWorkflow stdout diagnostic\"\n"
                 "echo \"runWorkflow forced failure\" >&2\n"
                 "exit 1\n")
else:
    wf_script = "#!/usr/bin/env bash\necho \"stub runWorkflow ok\"\nexit 0\n"
wf = os.path.join(run_dir, "runWorkflow.py")
with open(wf, "w") as fh:
    fh.write(wf_script)
os.chmod(wf, 0o755)
if not silent:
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


def make_tiny_bam(path, contigs=("chr21",)):
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": c, "LN": 900} for c in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass


def snapshot_dir(path):
    snap = {}
    for p in sorted(Path(path).iterdir()):
        snap[p.name] = p.read_bytes() if p.is_file() else "<dir>"
    return snap


class ReferenceIndexTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-ref-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "samtools", STUB_SAMTOOLS)
        rule_harness.write_stub(self.stub, "bwa", STUB_BWA)
        rule_harness.write_stub(self.stub, "bcftools", STUB_BCFTOOLS)
        self.ref_dir = self.tmp / "input_ref"
        self.ref_dir.mkdir()
        self.ref = self.ref_dir / "reference.fasta"
        self.ref.write_text(">chr21\nACGTACGT\n")
        self.dict = self.ref_dir / "reference.dict"
        self.dict.write_text("@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:900\n")
        self.ref_snap = snapshot_dir(self.ref_dir)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.ref_out = self.out / self.genome / REF_REL
        self.rules = rule_harness.rule_map()

    def _render_ref(self, fail=False, outputs=None):
        outs = outputs or [
            str(self.ref_out / "reference.fa"),
            str(self.ref_out / "reference.fa.fai"),
            str(self.ref_out / "reference.dict"),
        ]
        shell, _ = rule_harness.render_rule(
            self.rules, "reference_index",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            inputs={"ref": str(self.ref), "dict": str(self.dict)},
            outputs=outs,
        )
        env = {"STUB_SAMTOOLS_FAIL": "1"} if fail else None
        return rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env), outs

    def test_reference_index_writes_only_under_output_from_fresh_ref(self):
        proc, outs = self._render_ref()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for p in outs:
            self.assertTrue(Path(p).exists(), p)
        self.assertTrue(Path(outs[0]).is_symlink())
        self.assertTrue(Path(outs[2]).is_symlink())
        self.assertIn("chr21\t900", Path(outs[1]).read_text())
        self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)
        self.assertFalse((self.ref_dir / "reference.fasta.fai").exists())

    def test_reference_index_failure_clears_stale_outputs(self):
        outs = [
            str(self.ref_out / "reference.fa"),
            str(self.ref_out / "reference.fa.fai"),
            str(self.ref_out / "reference.dict"),
        ]
        self.ref_out.mkdir(parents=True, exist_ok=True)
        for p in outs:
            Path(p).write_text("stale\n")
        proc, _ = self._render_ref(fail=True, outputs=outs)
        self.assertNotEqual(proc.returncode, 0)
        for p in outs:
            self.assertFalse(Path(p).exists())
        self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)

    def test_reference_index_missing_or_empty_input_fails_closed(self):
        outs = [
            str(self.ref_out / "reference.fa"),
            str(self.ref_out / "reference.fa.fai"),
            str(self.ref_out / "reference.dict"),
        ]
        self.ref_out.mkdir(parents=True, exist_ok=True)
        empty_dict = self.tmp / "empty.dict"
        empty_dict.write_text("")
        empty_ref = self.tmp / "empty.fa"
        empty_ref.write_text("")
        missing_ref = self.tmp / "missing.fa"
        missing_dict = self.tmp / "missing.dict"
        cases = (
            ("missing_ref", {"ref": str(missing_ref), "dict": str(self.dict)}),
            ("empty_ref", {"ref": str(empty_ref), "dict": str(self.dict)}),
            ("missing_dict", {"ref": str(self.ref), "dict": str(missing_dict)}),
            ("empty_dict", {"ref": str(self.ref), "dict": str(empty_dict)}),
        )
        for label, inputs in cases:
            with self.subTest(case=label):
                for p in outs:
                    Path(p).write_text("stale\n")
                shell, _ = rule_harness.render_rule(
                    self.rules, "reference_index",
                    config={"output_dir": str(self.out),
                            "genome_version": self.genome},
                    inputs=inputs, outputs=outs)
                proc = rule_harness.run_shell(shell, cwd=ROOT,
                                              stub_bin=self.stub)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("missing or empty input", proc.stderr)
                for p in outs:
                    self.assertFalse(os.path.lexists(p), p)
        self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)

    def test_bwa_index_and_map_rules_consume_staged_index(self):
        # Build staged reference through the real reference_index shell.
        proc, outs = self._render_ref()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        ref_staged, fai_staged = outs[0], outs[1]
        bwa_outs = [str(self.ref_out / ("reference.fa" + ext))
                    for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")]
        bwa_shell, _ = rule_harness.render_rule(
            self.rules, "reference_bwa_index",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            inputs={"fasta": ref_staged, "fai": fai_staged},
            outputs=bwa_outs,
        )
        shell = bwa_shell
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for p in bwa_outs:
            self.assertTrue(Path(p).exists(), p)
        self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)
        bam_src = self.tmp / "tiny.bam"
        make_tiny_bam(bam_src)
        bwa_log = self.tmp / "bwa.log"
        r1 = self.tmp / "R1.fq.gz"; r2 = self.tmp / "R2.fq.gz"
        r1.write_bytes(b"r1"); r2.write_bytes(b"r2")
        for rule_name in ("map_reads_tumor", "map_reads_normal",
                          "map_reads_tumor_unpaired"):
            with self.subTest(rule=rule_name):
                out_bam = self.tmp / ("mapped-%s.bam" % rule_name)
                out_bam.parent.mkdir(parents=True, exist_ok=True)
                shell, _ = rule_harness.render_rule(
                    self.rules, rule_name,
                    config={"output_dir": str(self.out),
                            "genome_version": self.genome},
                    pair_id="p1",
                    inputs={"R1": str(r1), "R2": str(r2),
                            "ref": ref_staged, "fai": fai_staged,
                            "bwt": bwa_outs[2]},
                    outputs=[str(out_bam)],
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_BAM": str(bam_src), "STUB_BWA_LOG": str(bwa_log)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(out_bam.exists() and out_bam.stat().st_size > 0)
                with pysam.AlignmentFile(str(out_bam), "rb") as bf:
                    sq = {c["SN"] for c in bf.header.to_dict().get("SQ", [])}
                self.assertIn("chrX", sq, "patch_bam_contigs must add staged ref contigs")
                self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)
                log_text = bwa_log.read_text()
                self.assertIn(ref_staged, log_text)
                bwa_line = log_text.strip().splitlines()[-1].split()
                self.assertIn("-M", bwa_line)
                self.assertIn("-R", bwa_line,
                              "bwa mem must pass the read group with a separate -R token")
                self.assertNotIn("-MR", bwa_line)
                # Failure injection removes stale output and preserves input ref.
                out_bam.write_bytes(b"stale-bam")
                proc_fail = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_BAM": str(bam_src), "STUB_BWA_FAIL": "1"},
                )
                self.assertNotEqual(proc_fail.returncode, 0)
                self.assertFalse(out_bam.exists())
                self.assertEqual(snapshot_dir(self.ref_dir), self.ref_snap)
        # Failure clears stale bwa index outputs.
        proc_fail = rule_harness.run_shell(
            bwa_shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_BWA_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        for p in bwa_outs:
            self.assertFalse(Path(p).exists())

    def test_vcf_norm_vardict_uses_staged_fai_and_fails_closed(self):
        src_vcf = self.tmp / "vardict.vcf"
        src_vcf.write_text(
            "##fileformat=VCFv4.2\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
        )
        proc, outs = self._render_ref()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        ref_out_dir = self.ref_dir
        out_vcf = self.tmp / "norm" / "vardict.vcf"
        out_vcf.parent.mkdir(parents=True, exist_ok=True)
        log = self.tmp / "bcftools.log"
        shell, _ = rule_harness.render_rule(
            self.rules, "vcf_norm_vardict",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            pair_id="p1",
            inputs={0: str(src_vcf), 1: outs[0], 2: outs[1]},
            outputs=[str(out_vcf)],
        )
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_BCFTOOLS_SRC": str(src_vcf),
                       "STUB_BCFTOOLS_LOG": str(log)},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("##contig=<ID=chr21,length=900>", out_vcf.read_text())
        log_text = log.read_text()
        self.assertIn("annotate --header-lines", log_text)
        self.assertIn("norm -f " + outs[0], log_text)
        self.assertEqual(snapshot_dir(ref_out_dir), self.ref_snap)
        # Failure injection clears stale output and keeps input untouched.
        out_vcf.write_text("stale\n")
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_BCFTOOLS_SRC": str(src_vcf),
                       "STUB_BCFTOOLS_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertFalse(out_vcf.exists())
        self.assertEqual(snapshot_dir(ref_out_dir), self.ref_snap)


class TargetBedAndStrelkaTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-bed-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        for name, body in [("bgzip", STUB_BGZIP), ("tabix", STUB_TABIX)]:
            rule_harness.write_stub(self.stub, name, body)
        for tool in ("configManta.py", "configureStrelkaGermlineWorkflow.py",
                     "configureStrelkaSomaticWorkflow.py"):
            rule_harness.write_stub(self.stub, tool, STUB_CONFIG_TOOL)
        self.bed_dir = self.tmp / "input_bed"
        self.bed_dir.mkdir()
        self.bed = self.bed_dir / "targets.bed"
        self.bed.write_text("chr21\t100\t500\nchr21\t600\t850\n")
        self.bed_snap = snapshot_dir(self.bed_dir)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.gz = self.out / self.genome / BED_REL / "target.bed.gz"
        self.tbi = self.out / self.genome / BED_REL / "target.bed.gz.tbi"

    def _render_bed(self, env=None):
        shell, _ = rule_harness.render_rule(
            self.rules, "target_bed_index",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            inputs={"bed": str(self.bed)},
            outputs=[str(self.gz), str(self.tbi)],
        )
        return rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env)

    def test_target_bed_index_once_and_failure_cleanup(self):
        proc = self._render_bed()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.gz.read_bytes(), self.bed.read_bytes())
        self.assertTrue(self.tbi.exists() and self.tbi.stat().st_size > 0)
        self.assertEqual(snapshot_dir(self.bed_dir), self.bed_snap)
        # Rerun replaces stale outputs, does not write beside the input BED.
        self.gz.write_bytes(b"stale")
        proc = self._render_bed()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.gz.read_bytes(), self.bed.read_bytes())
        self.assertEqual(snapshot_dir(self.bed_dir), self.bed_snap)
        # Failure injection: stale staged outputs removed, input untouched.
        proc = self._render_bed({"STUB_TABIX_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.gz.exists())
        self.assertFalse(self.tbi.exists())
        self.assertEqual(snapshot_dir(self.bed_dir), self.bed_snap)

    def test_all_manta_strelka_branches_read_only_shared_target(self):
        # Build staged gz/tbi once and make the directory read-only so any
        # per-pair write/delete would fail loudly.
        self.assertEqual(self._render_bed().returncode, 0)
        staged_dir = self.gz.parent
        os.chmod(str(self.gz), 0o444)
        os.chmod(str(self.tbi), 0o444)
        os.chmod(str(staged_dir), 0o555)
        self.addCleanup(os.chmod, str(staged_dir), 0o755)
        self.addCleanup(os.chmod, str(self.gz), 0o644)
        self.addCleanup(os.chmod, str(self.tbi), 0o644)
        staged_snap = {"target.bed.gz": self.gz.read_bytes(),
                       "target.bed.gz.tbi": self.tbi.read_bytes()}
        ref = self.tmp / "staged.fa"; ref.write_text(">chr21\nACGT\n")
        tum = self.tmp / "T.bam"; tum.write_bytes(b"bam")
        nc = self.tmp / "NC.bam"; nc.write_bytes(b"bam")
        indel = self.tmp / "indels.vcf.gz"; indel.write_bytes(b"indels")
        # Determine max output index used by each shell.
        cases = [
            ("call_config_strelka", "wes"),
            ("call_strelka_manta_germline", "wes"),
            ("call_strelka_somatic_manta", "wes"),
            ("unpaired_call_config_strelka", "wes"),
            ("unpaired_call_strelka_manta", "wes"),
            ("unpaired_call_config_strelka_rna", "rna"),
            ("unpaired_call_strelka_manta_rna", "rna"),
        ]
        for idx, (rule_name, rtype) in enumerate(cases):
            with self.subTest(rule=rule_name):
                shell_src = self.rules[rule_name]["shell"]
                max_out = max(int(n) for n in
                              __import__("re").findall(r"\{output\[(\d+)\]\}", shell_src))
                outs = []
                for i in range(max_out + 1):
                    p = self.tmp / ("rule%d_out%d" % (idx, i))
                    p.parent.mkdir(parents=True, exist_ok=True)
                    outs.append(str(p))
                args_log = self.tmp / ("args-%d.jsonl" % idx)
                config = {
                    "output_dir": str(self.out),
                    "genome_version": self.genome,
                    "run_type": rtype,
                }
                inputs = {
                    "Tum": str(tum), "NC": str(nc), "ref": str(ref),
                    "indelcd": str(indel), "regions_gz": str(self.gz),
                    "regions_tbi": str(self.tbi),
                }
                shell, _ = rule_harness.render_rule(
                    self.rules, rule_name, config=config, pair_id="mini",
                    inputs=inputs, outputs=outs,
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_ARGS": str(args_log)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entries = [json.loads(x) for x in args_log.read_text().splitlines()]
                self.assertTrue(entries)
                self.assertEqual(entries[-1]["callRegions"], str(self.gz))
                self.assertIn(str(ref), entries[-1]["args"])
                self.assertNotIn(str(self.bed), " ".join(entries[-1]["args"]))
                log_idx = int(re.search(r"LOG=\{output\[(\d+)\]\}", shell_src).group(1))
                log_path = Path(outs[log_idx])
                self.assertTrue(log_path.exists(), log_path)
                log_text = log_path.read_text()
                self.assertIn("stub runWorkflow ok", log_text)
                self.assertIn("configured", log_text)
        # Concurrent pairs consume the same read-only staged files safely.
        config = {"output_dir": str(self.out), "genome_version": self.genome,
                  "run_type": "wes"}
        inputs = {"Tum": str(tum), "NC": str(nc), "ref": str(ref),
                  "indelcd": str(indel), "regions_gz": str(self.gz),
                  "regions_tbi": str(self.tbi)}
        procs = []
        logs = []
        for pair in ("pairA", "pairB"):
            pdir = self.tmp / ("conc-" + pair)
            pdir.mkdir()
            outs = [str(pdir / "out0"), str(pdir / "out1")]
            # use actual declared path shapes under a fresh output_dir
            cfg = dict(config, output_dir=str(self.tmp / ("conc-out-" + pair)))
            shell, _ = rule_harness.render_rule(
                self.rules, "call_config_strelka", config=cfg, pair_id=pair,
                inputs=inputs, outputs=outs,
            )
            log = self.tmp / ("conc-%s.args" % pair)
            logs.append(log)
            procs.append((pair, rule_harness.popen_shell(
                shell, cwd=ROOT, stub_bin=self.stub,
                extra_env={"STUB_ARGS": str(log)},
            )))
        for pair, p in procs:
            out, err = p.communicate()
            self.assertEqual(p.returncode, 0, "%s: %s" % (pair, err))
        self.assertEqual({"target.bed.gz": self.gz.read_bytes(),
                          "target.bed.gz.tbi": self.tbi.read_bytes()}, staged_snap)
        self.assertEqual(snapshot_dir(self.bed_dir), self.bed_snap)


MANTA_STRELKA_RULES = [
    ("call_config_strelka", "wes", "configManta.py"),
    ("call_strelka_manta_germline", "wes", "configureStrelkaGermlineWorkflow.py"),
    ("call_strelka_somatic_manta", "wes", "configureStrelkaSomaticWorkflow.py"),
    ("unpaired_call_config_strelka", "wes", "configManta.py"),
    ("unpaired_call_strelka_manta", "wes", "configureStrelkaGermlineWorkflow.py"),
    ("unpaired_call_config_strelka_rna", "rna", "configManta.py"),
    ("unpaired_call_strelka_manta_rna", "rna", "configureStrelkaGermlineWorkflow.py"),
    ("call_config_strelka_wgs", "wgs", "configManta.py"),
    ("call_strelka_manta_wgs", "wgs", "configureStrelkaGermlineWorkflow.py"),
    ("call_strelka_somatic_manta_wgs", "wgs", "configureStrelkaSomaticWorkflow.py"),
]


class MantaStrelkaFailClosedTests(unittest.TestCase):
    """Executed fail-closed coverage for every Manta/Strelka config rule:
    real log capture (both stages), tool failure injection, runWorkflow
    failure propagation, silent-success empty-log rejection, stale cleanup,
    and mutations reverting the guards."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-logfc-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        for tool in ("configManta.py", "configureStrelkaGermlineWorkflow.py",
                     "configureStrelkaSomaticWorkflow.py"):
            rule_harness.write_stub(self.stub, tool, STUB_CONFIG_TOOL)
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.tum = self.tmp / "T.bam"
        self.tum.write_bytes(b"bam")
        self.nc = self.tmp / "NC.bam"
        self.nc.write_bytes(b"bam")
        self.ref = self.tmp / "ref.fa"
        self.ref.write_text(">chr21\nACGT\n")
        self.indel = self.tmp / "indels.vcf.gz"
        self.indel.write_bytes(b"indels")
        self.gz = self.tmp / "target.bed.gz"
        self.gz.write_bytes(b"bedgz")
        self.tbi = self.tmp / "target.bed.gz.tbi"
        self.tbi.write_bytes(b"bedtbi")

    def _render(self, rule_name, run_type, shell_src=None, pair_id="mini",
                output_dir=None):
        src = shell_src if shell_src is not None else self.rules[rule_name]["shell"]
        max_idx = max([int(n) for n in re.findall(r"\{output\[(\d+)\]\}", src)]
                      or [0])
        rule_dir = Path(tempfile.mkdtemp(prefix="case-%s-" % rule_name,
                                         dir=str(self.tmp)))
        outputs = [str(rule_dir / ("out%d" % i)) for i in range(max_idx + 1)]
        log_idx = int(re.search(r"LOG=\{output\[(\d+)\]\}", src).group(1))
        log_path = Path(outputs[log_idx])
        config = {"output_dir": str(self.out) if output_dir is None else output_dir,
                  "genome_version": self.genome,
                  "run_type": run_type}
        inputs = {"Tum": str(self.tum), "NC": str(self.nc), "ref": str(self.ref),
                  "indelcd": str(self.indel), "regions_gz": str(self.gz),
                  "regions_tbi": str(self.tbi)}
        rules = self.rules
        if shell_src is not None:
            rules = copy.deepcopy(self.rules)
            rules[rule_name]["shell"] = shell_src
        shell, _ = rule_harness.render_rule(
            rules, rule_name, config=config, pair_id=pair_id,
            inputs=inputs, outputs=outputs)
        m = re.search(r'(?m)^RUN_DIR="([^"]+)"$', shell)
        self.assertIsNotNone(m, "rule %s lacks guarded runDir cleanup" % rule_name)
        return shell, outputs, log_path, Path(m.group(1))

    def _run(self, rule_name, run_type, env=None, shell_src=None,
             pair_id="mini", output_dir=None):
        shell, outputs, log_path, run_dir = self._render(
            rule_name, run_type, shell_src, pair_id=pair_id,
            output_dir=output_dir)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text("stale-failed-log\n")
        run_dir.mkdir(parents=True, exist_ok=True)
        (run_dir / "stale.marker").write_text("stale\n")
        (run_dir / "runWorkflow.py").write_text("stale\n")
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env)
        return proc, outputs, log_path, run_dir

    def _masked_shell(self, rule_name):
        src = self.rules[rule_name]["shell"]
        m = re.search(
            r'(?ms)^if ! \{(?P<cmd>[^\n]+)\} >"\$LOG" 2>&1; then\n.*?^fi$',
            src)
        self.assertIsNotNone(m, rule_name)
        cmd = m.group("cmd").strip().rstrip(";")
        return (src[:m.start()] + "{ " + cmd + '; } >"$LOG" 2>&1 || true' +
                src[m.end():])

    def test_success_captures_real_config_and_runworkflow_logs(self):
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            with self.subTest(rule=rule_name):
                args_log = self.tmp / ("args-%s.jsonl" % rule_name)
                proc, outputs, log_path, run_dir = self._run(
                    rule_name, rtype, {"STUB_ARGS": str(args_log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(log_path.exists() and
                                log_path.stat().st_size > 0)
                log_text = log_path.read_text()
                self.assertNotIn("stale-failed-log", log_text)
                self.assertIn("stub %s configured" % tool, log_text)
                self.assertIn("stub runWorkflow ok", log_text)
                self.assertFalse((run_dir / "stale.marker").exists())
                entries = [json.loads(x) for x in
                           args_log.read_text().splitlines()]
                self.assertTrue(entries)
                self.assertEqual(entries[-1]["tool"], tool)
                self.assertTrue(
                    Path(entries[-1]["args"][
                        entries[-1]["args"].index("--runDir") + 1]).is_dir())

    def test_tool_and_runworkflow_failures_fail_closed_all_rules(self):
        cases = [
            ("config", {"STUB_FAIL": "1"},
             "config-tool stdout diagnostic",
             "config tool forced failure"),
            ("runWorkflow", {"STUB_RUNWORKFLOW_FAIL": "1"},
             "runWorkflow stdout diagnostic", "runWorkflow forced failure"),
        ]
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            for phase, env, stdout_marker, stderr_marker in cases:
                with self.subTest(rule=rule_name, phase=phase):
                    proc, outputs, log_path, run_dir = self._run(
                        rule_name, rtype, env)
                    self.assertNotEqual(proc.returncode, 0,
                                        "%s %s failure was masked" % (
                                            rule_name, phase))
                    self.assertIn("%s: %s" % (stdout_marker, tool)
                                  if phase == "config" else stdout_marker,
                                  proc.stderr)
                    self.assertIn("%s: %s" % (stderr_marker, tool)
                                  if phase == "config" else stderr_marker,
                                  proc.stderr)
                    self.assertFalse(log_path.exists(),
                                     "failed log must be removed")
                    self.assertFalse((run_dir / "stale.marker").exists())

    def test_silent_success_fails_closed_on_empty_log_all_rules(self):
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            with self.subTest(rule=rule_name):
                proc, outputs, log_path, run_dir = self._run(
                    rule_name, rtype, {"STUB_SILENT": "1"})
                self.assertNotEqual(proc.returncode, 0,
                                    "silent success published empty log")
                self.assertIn("produced no log output", proc.stderr)
                self.assertFalse(log_path.exists(),
                                 "empty failed log must be removed")
                self.assertFalse((run_dir / "stale.marker").exists())

    def test_dotdot_component_rundir_refused_without_deletion(self):
        """Executed refusal branches: a '..' path component in the runDir
        (from pair_id or output_dir) must fail closed before any deletion
        or tool invocation."""
        cases = [
            ("pair-dotdot", dict(pair_id="..")),
            ("pair-dotdot-name", dict(pair_id="../evil")),
            ("output-dotdot",
             dict(output_dir=str(self.tmp / "parent" / ".." / "out"))),
        ]
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            for label, kw in cases:
                with self.subTest(rule=rule_name, case=label):
                    args_log = self.tmp / (
                        "refuse-%s-%s.jsonl" % (rule_name, label))
                    proc, outputs, log_path, run_dir = self._run(
                        rule_name, rtype, {"STUB_ARGS": str(args_log)}, **kw)
                    self.assertNotEqual(
                        proc.returncode, 0,
                        "%s %s accepted a '..' runDir component" % (
                            rule_name, label))
                    self.assertIn(
                        "refusing to clear runDir containing a '..' path "
                        "component", proc.stderr)
                    # fail-closed: nothing deleted, nothing invoked
                    self.assertTrue((run_dir / "stale.marker").exists(),
                                    "refusal must not delete the runDir")
                    self.assertTrue((run_dir / "runWorkflow.py").exists())
                    self.assertEqual(log_path.read_text(), "stale-failed-log\n",
                                     "refusal must not touch the log target")
                    self.assertFalse(args_log.exists(),
                                     "config tool must not be invoked")

    def test_dotdot_substring_output_dir_runs_all_rules(self):
        """Executed accept path: '..' as a substring (not a path component)
        in output_dir must run the normal guarded cleanup + tools."""
        weird_out = self.tmp / "cohort..2026"
        weird_out.mkdir()
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            with self.subTest(rule=rule_name):
                args_log = self.tmp / ("accept-%s.jsonl" % rule_name)
                proc, outputs, log_path, run_dir = self._run(
                    rule_name, rtype, {"STUB_ARGS": str(args_log)},
                    output_dir=str(weird_out))
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("..", str(run_dir))
                self.assertNotIn("stale-failed-log", log_path.read_text())
                log_text = log_path.read_text()
                self.assertIn("stub %s configured" % tool, log_text)
                self.assertIn("stub runWorkflow ok", log_text)
                self.assertFalse((run_dir / "stale.marker").exists())

    def test_reverted_fail_closed_guards_are_rejected_and_masked(self):
        for rule_name, rtype, tool in MANTA_STRELKA_RULES:
            with self.subTest(rule=rule_name, mutation="masked_failure"):
                masked = self._masked_shell(rule_name)
                rules = copy.deepcopy(self.rules)
                rules[rule_name]["shell"] = masked
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    e.startswith(rule_name) for e in errs), errs)
                proc, outputs, log_path, run_dir = self._run(
                    rule_name, rtype, {"STUB_FAIL": "1"}, shell_src=masked)
                self.assertEqual(
                    proc.returncode, 0,
                    "masked mutant should hide the tool failure")
                self.assertTrue(log_path.exists(),
                                "masked mutant leaves the failed log behind")
            with self.subTest(rule=rule_name, mutation="empty_log_guard"):
                src = self.rules[rule_name]["shell"]
                line = re.search(r'(?m)^\[ -s "\$LOG" \] \|\| .*$', src)
                self.assertIsNotNone(line, rule_name)
                unguarded = src.replace(line.group(0), "")
                rules = copy.deepcopy(self.rules)
                rules[rule_name]["shell"] = unguarded
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    e.startswith(rule_name) for e in errs), errs)
                proc, outputs, log_path, run_dir = self._run(
                    rule_name, rtype, {"STUB_SILENT": "1"},
                    shell_src=unguarded)
                self.assertEqual(
                    proc.returncode, 0,
                    "unguarded mutant should accept silent success")
                self.assertTrue(log_path.exists(),
                                "unguarded mutant leaves the empty log behind")


class MuseRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-muse-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "bcftools", STUB_BCFTOOLS)
        self.rules = rule_harness.rule_map()
        self.vcf = self.tmp / "muse.vcf"
        self.vcf.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=chr21,length=900>\n"
            "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            "##FILTER=<ID=Tier5,Description=\"Tier5\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
            "chr21\t200\t.\tC\tT\t50\tTier5\t.\n"
        )
        self.ref = self.tmp / "ref.fa"; self.ref.write_text(">chr21\nACGT\n")
        self.bed = self.tmp / "target.bed"; self.bed.write_text("chr21\t1\t100\n")

    def test_vcf_norm_muse_wes_filters_by_target_wgs_does_not(self):
        for rtype, expect_T in (("wes", True), ("wgs", False)):
            with self.subTest(run_type=rtype):
                out = self.tmp / ("%s-muse.vcf" % rtype)
                out.parent.mkdir(parents=True, exist_ok=True)
                log = self.tmp / ("%s-bcftools.log" % rtype)
                shell, _ = rule_harness.render_rule(
                    self.rules, "vcf_norm_muse",
                    config={"run_type": rtype},
                    pair_id="mini",
                    inputs={0: str(self.vcf), 1: str(self.ref), 2: str(self.bed)},
                    outputs=[str(out)],
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_BCFTOOLS_SRC": str(self.vcf),
                               "STUB_BCFTOOLS_LOG": str(log)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(out.exists() and out.read_text().count("\n") >= 4)
                log_text = log.read_text()
                if expect_T:
                    self.assertIn("view -T " + str(self.bed), log_text)
                else:
                    self.assertNotIn(" -T ", log_text)
                # Failure injection clears stale output.
                out.write_text("stale\n")
                proc_fail = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_BCFTOOLS_SRC": str(self.vcf),
                               "STUB_BCFTOOLS_FAIL": "1"},
                )
                self.assertNotEqual(proc_fail.returncode, 0)
                self.assertFalse(out.exists())

    def test_muse_call_wes_and_wgs_invocations_execute(self):
        stub_muse = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_MUSE_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_MUSE_FAIL") == "1":
    sys.stderr.write("MuSE forced failure\n"); sys.exit(1)
if args and args[0] == "call":
    prefix = args[args.index("-O") + 1]
    open(prefix + ".MuSE.txt", "w").write("chr21\t10\tA\tG\n")
sys.exit(0)
'''
        rule_harness.write_stub(self.stub, "MuSE", stub_muse)
        for rule_name, rtype, expect_l in (("muse_call", "wes", False),
                                           ("muse_call_wgs", "wgs", False)):
            with self.subTest(rule=rule_name):
                out = self.tmp / ("out-%s" % rule_name)
                config_out = out / "config-out"
                (config_out / "hg38_chr21/results/vcf/paired/mini").mkdir(
                    parents=True, exist_ok=True)
                dest = config_out / "hg38_chr21/results/vcf/paired/mini/mini.MuSE.txt"
                log = self.tmp / ("muse-%s.log" % rule_name)
                inputs = {
                    "reference": str(self.ref),
                    "Tum": str(self.tmp / "T.bam"),
                    "NC": str(self.tmp / "NC.bam"),
                }
                config = {"run_type": rtype, "output_dir": str(config_out),
                          "genome_version": "hg38_chr21"}
                shell, _ = rule_harness.render_rule(
                    self.rules, rule_name, config=config, pair_id="mini",
                    inputs=inputs, outputs=[str(dest)],
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_MUSE_LOG": str(log)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                invoked = log.read_text()
                self.assertIn("call -f", invoked)
                self.assertNotIn(" -l ", invoked)
                self.assertEqual(expect_l, False)


class KnownSitesIndexTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-known-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "tabix", STUB_TABIX)
        rule_harness.write_stub(self.stub, "gatk", r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if "IndexFeatureFile" in args:
    sys.stderr.write("IndexFeatureFile must not be called\n"); sys.exit(9)
if "-O" in args:
    out = args[args.index("-O") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w").write("grp\n")
sys.exit(0)
''')
        self.ks_dir = self.tmp / "known_input"
        self.ks_dir.mkdir()
        self.ks1 = self.ks_dir / "known1.vcf.gz"; self.ks1.write_bytes(b"gz1data")
        self.ks2 = self.ks_dir / "known2.vcf.gz"; self.ks2.write_bytes(b"gz2data")
        self.snap = snapshot_dir(self.ks_dir)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        base = self.out / self.genome / "results/ref/known_sites"
        self.outputs = [
            base / "known_sites1.vcf.gz", base / "known_sites1.vcf.gz.tbi",
            base / "known_sites2.vcf.gz", base / "known_sites2.vcf.gz.tbi",
        ]

    def test_known_sites_staged_once_and_no_writes_beside_input(self):
        shell, _ = rule_harness.render_rule(
            self.rules, "known_sites_index",
            config={"output_dir": str(self.out),
                    "genome_version": self.genome},
            inputs={"known_1": str(self.ks1), "known_2": str(self.ks2)},
            outputs=[str(p) for p in self.outputs],
        )
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.outputs[0].is_symlink())
        self.assertTrue(self.outputs[2].is_symlink())
        self.assertTrue(self.outputs[1].exists() and self.outputs[3].exists())
        self.assertEqual(snapshot_dir(self.ks_dir), self.snap)
        self.assertFalse((self.ks_dir / "known1.vcf.gz.tbi").exists())
        # Failure clears stale outputs and keeps input untouched.
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_TABIX_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        for p in self.outputs:
            self.assertFalse(p.exists())
        self.assertEqual(snapshot_dir(self.ks_dir), self.snap)

    def test_known_sites_missing_or_empty_input_fails_closed(self):
        self.outputs[0].parent.mkdir(parents=True, exist_ok=True)
        empty = self.tmp / "empty.vcf.gz"
        empty.write_bytes(b"")
        empty2 = self.tmp / "empty2.vcf.gz"
        empty2.write_bytes(b"")
        missing1 = self.tmp / "missing1.vcf.gz"
        missing2 = self.tmp / "missing2.vcf.gz"
        cases = (
            ("missing_known_1", {"known_1": str(missing1),
                                 "known_2": str(self.ks2)}),
            ("empty_known_1", {"known_1": str(empty),
                               "known_2": str(self.ks2)}),
            ("missing_known_2", {"known_1": str(self.ks1),
                                 "known_2": str(missing2)}),
            ("empty_known_2", {"known_1": str(self.ks1),
                               "known_2": str(empty2)}),
        )
        for label, inputs in cases:
            with self.subTest(case=label):
                for p in self.outputs:
                    p.write_text("stale\n")
                shell, _ = rule_harness.render_rule(
                    self.rules, "known_sites_index",
                    config={"output_dir": str(self.out),
                            "genome_version": self.genome},
                    inputs=inputs,
                    outputs=[str(p) for p in self.outputs],
                )
                proc = rule_harness.run_shell(shell, cwd=ROOT,
                                              stub_bin=self.stub)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("missing or empty input", proc.stderr)
                for p in self.outputs:
                    self.assertFalse(os.path.lexists(str(p)), p)
        self.assertEqual(snapshot_dir(self.ks_dir), self.snap)

    def test_bqsr_rules_execute_using_staged_known_sites(self):
        shell, _ = rule_harness.render_rule(
            self.rules, "known_sites_index",
            config={"output_dir": str(self.out),
                    "genome_version": self.genome},
            inputs={"known_1": str(self.ks1), "known_2": str(self.ks2)},
            outputs=[str(p) for p in self.outputs],
        )
        self.assertEqual(rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub).returncode, 0)
        ref = self.tmp / "ref.fa"; ref.write_text(">chr21\nACGT\n")
        bam = self.tmp / "bam.bam"; bam.write_bytes(b"bam")
        cases = [
            ("recalibrate_base_qualities_tumor", "paired/mini-T"),
            ("recalibrate_base_qualities_normal", "paired/mini-NC"),
            ("recalibrate_base_qualities_tumor_unpaired", "unpaired/mini-T"),
        ]
        for rule_name, suffix in cases:
            with self.subTest(rule=rule_name):
                out_grp = (self.tmp / ("%s.grp" % rule_name))
                out_grp.parent.mkdir(parents=True, exist_ok=True)
                log = self.tmp / ("%s.gatk.log" % rule_name)
                shell, _ = rule_harness.render_rule(
                    self.rules, rule_name,
                    config={"output_dir": str(self.out),
                            "genome_version": self.genome,
                            "recal_bqsr": True},
                    pair_id="mini",
                    inputs={"bam": str(bam), "ref": str(ref),
                            "known_1": str(self.outputs[0]),
                            "known_2": str(self.outputs[2])},
                    outputs=[str(out_grp)],
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_GATK_LOG": str(log)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("BaseRecalibrator", log.read_text())
                self.assertIn(str(self.outputs[0]), log.read_text())
                self.assertIn(str(self.outputs[2]), log.read_text())
                self.assertNotIn("IndexFeatureFile", log.read_text())
                self.assertTrue(out_grp.exists())
                self.assertEqual(snapshot_dir(self.ks_dir), self.snap)


if __name__ == "__main__":
    unittest.main()
