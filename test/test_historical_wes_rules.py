#!/usr/bin/env python3
"""Executed offline coverage for the 47 historical/plan WES rule shells.

These are the 47 previously historical WES rules, now listed under
"Executed offline gated branches" in docs/gated_branch_audit.md. Every shell is rendered from the
real workflow rule text (check_static.parse_rules / rule_harness.render_rule)
and executed through rule_harness.run_shell in an isolated temporary
directory with minimal deterministic stubs for external tools (gatk,
samtools, fastp, bcftools, bgzip, tabix, varscan, vardict-java,
teststrandbias.R, testsomatic.R, var2vcf_*.pl, lofreq, freebayes, MuSE).
The two merge_caller_vcfs rules execute the real repo-local script through
scripts/smk.py with pysam and deterministic VCF fixtures.

For each rule the tests assert success, output existence/content (headers,
columns, numeric values, gzip streams), the key tool arguments that carry
the rule logic (matched normal vs tumor, filter expressions, merge flags,
forceGC/annotations, overwrite flags), stale/rerun behavior, scratch-dir
cleanup, and failure paths (missing input and/or stub nonzero). Rules
without an explicit clearing guard are documented honestly in the relevant
test docstring: a failed tool leaves a pre-existing stale output untouched
(but the shell exits nonzero); rules with guards that remove outputs or
scratch are asserted to do so.
"""
import copy
import gzip
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import check_static  # noqa: E402
import rule_harness  # noqa: E402

HISTORICAL_47 = [
    "M2_SNC", "M2_ST", "M2_contam", "M2_filter", "M2_filter_unpaired",
    "bam_flagstat_normal", "bam_flagstat_tumor", "bed_to_interval_list",
    "call_variants_HaplotypeCaller", "fastp_normal_sample",
    "fastp_tumor_sample_unpaired", "lofreq_somatic_unpaired",
    "make_region_bed_list", "mark_duplicates_normal",
    "mark_duplicates_tumor", "mark_duplicates_tumor_unpaired",
    "merge_paired_vcf", "merge_unpaired_vcf", "muse_sump",
    "picard_collect_wes_normal", "picard_collect_wes_tumor",
    "prep_multiqc_data", "prep_multiqc_data_tumor_only",
    "recal_link_normal", "recal_link_tumor", "recal_link_tumor_unpaired",
    "unpair_lofreq_filter", "unpaired_call_variants_HaplotypeCaller",
    "unpaired_filter_vardict", "unpaired_freebayes",
    "unpaired_strelka_filter", "unpaired_vardict_single_mode",
    "vardict_filter_somatic", "vardict_paired_mode", "varscan2_call",
    "varscan2_call_unpaired_indel", "varscan2_call_unpaired_snp",
    "varscan2_merge_somatic", "varscan2_merge_unpaired", "varscan2_mpileup",
    "varscan2_mpileup_unpaired", "varscan2_processSomatic",
    "varscan2_som_filter", "vcf_norm_HaplotypeCaller", "vcf_norm_Mutect2",
    "vcf_norm_germline_strelkamanta", "vcf_norm_varscan2",
]


def vcf_header(samples=(), extra=()):
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr21,length=900>",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FILTER=<ID=LowQual,Description="Low quality">',
        '##INFO=<ID=STATUS,Number=1,Type=String,Description="Status">',
        '##INFO=<ID=SSF,Number=1,Type=Float,Description="SSF">',
        '##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic">',
        '##INFO=<ID=SS,Number=1,Type=Integer,Description="Somatic status">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    ]
    lines.extend(extra)
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        cols += ["FORMAT"] + list(samples)
    lines.append("\t".join(cols))
    return "\n".join(lines) + "\n"


class HistoricalBase(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-hist-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.bed = self.make_file("in/targets.bed", "chr21\t1\t100\n")
        self.ref_dict = self.make_file(
            "in/reference.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:900\n")
        self.staged_ref = self.make_file(
            "out/%s/results/ref/reference/reference.fa" % self.genome,
            ">chr21\n" + "ACGT" * 100 + "\n")
        self.cfg = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "target_bed": str(self.bed),
            "reference": str(self.staged_ref),
            "reference_dict": str(self.ref_dict),
        }

    def make_file(self, rel, content="", binary=False):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        if binary:
            p.write_bytes(content)
        else:
            p.write_text(content)
        return p

    def o(self, rel):
        return str(self.out / self.genome / rel)

    def snapshot(self, path):
        p = Path(path)
        if p.is_file():
            return p.read_bytes()
        return {c.name: c.read_bytes() for c in sorted(p.iterdir())}

    def render(self, name, inputs=None, outputs=None, config=None,
               pair_id="mini", rules=None):
        cfg = dict(self.cfg)
        if config:
            cfg.update(config)
        use_rules = self.rules if rules is None else rules
        return rule_harness.render_rule(
            use_rules, name, config=cfg, pair_id=pair_id,
            inputs={} if inputs is None else inputs,
            outputs=[] if outputs is None else outputs)[0]

    def run_rule(self, name, inputs=None, outputs=None, config=None,
                 pair_id="mini", env=None, stub_bin=None, mkdir_outputs=True,
                 rules=None):
        shell = self.render(name, inputs=inputs, outputs=outputs,
                            config=config, pair_id=pair_id, rules=rules)
        vals = []
        if isinstance(outputs, dict):
            vals = list(outputs.values())
        elif outputs:
            vals = list(outputs)
        if mkdir_outputs:
            for p in vals:
                Path(p).parent.mkdir(parents=True, exist_ok=True)
        return rule_harness.run_shell(
            shell, cwd=ROOT,
            stub_bin=self.stub if stub_bin is None else stub_bin,
            extra_env=env)

    def read_jsonl(self, path):
        p = Path(path)
        if not p.exists():
            return []
        return [json.loads(x) for x in p.read_text().splitlines() if x.strip()]

    def vcf_positions(self, path):
        with pysam.VariantFile(str(path)) as vf:
            return [rec.pos for rec in vf]

    def write_stub(self, name, body):
        return rule_harness.write_stub(self.stub, name, body)


# ---------------------------------------------------------------------------
# Stubs (minimal deterministic stand-ins for external tools)
# ---------------------------------------------------------------------------

GATK_STUB = r'''#!/usr/bin/env python3
import json, os, re, sys
args = sys.argv[1:]
tool = args[0] if args else ""
def val(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default
def vals(flag):
    return [args[i + 1] for i, a in enumerate(args) if a == flag]
def fail(msg):
    sys.stderr.write(msg + "\n"); sys.exit(1)
def need_path(flag, p):
    if p is None or not os.path.exists(p):
        fail("gatk %s: missing input for %s: %r" % (tool, flag, p))
m = re.search(r"-Djava\.io\.tmpdir=([^\s]+)", os.environ.get("_JAVA_OPTIONS", ""))
java_dir = m.group(1) if m else None
rec = {"tool": tool, "args": args, "java_dir": java_dir,
       "java_dir_exists": bool(java_dir and os.path.isdir(java_dir))}
log = os.environ.get("STUB_GATK_LOG")
if log:
    with open(log, "a") as fh: fh.write(json.dumps(rec) + "\n")
fail_tool = os.environ.get("STUB_FAIL_TOOL", "")
if os.environ.get("STUB_FAIL") == "1" or (fail_tool and fail_tool == tool):
    fail("gatk %s forced failure" % tool)
def write(path, data):
    if not path: return
    d = os.path.dirname(path)
    if d: os.makedirs(d, exist_ok=True)
    with open(path, "w") as fh: fh.write(data)
if tool == "GetPileupSummaries":
    for flag in ("-R", "-I", "-V", "-L"): need_path(flag, val(flag))
    write(val("-O"), "contig\tposition\tref_count\talt_count\tother_alt_count\tallele_frequency\n"
                     "chr21\t10\t5\t5\t0\t0.5\n")
elif tool == "CalculateContamination":
    need_path("-I", val("-I"))
    if "-matched" in args: need_path("-matched", val("-matched"))
    write(val("-tumor-segmentation"), "contig\tstart\tend\tcontamination\nchr21\t1\t100\t0.02\n")
    write(val("-O"), "sample\tcontamination\terror\nmini_T\t0.02\t0.01\n")
elif tool == "FilterMutectCalls":
    for flag in ("-R", "-V", "--stats"): need_path(flag, val(flag))
    for flag in ("--contamination-table", "--tumor-segmentation"):
        if flag in args: need_path(flag, val(flag))
    write(val("-O"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
elif tool == "BedToIntervalList":
    for flag in ("--INPUT", "--SEQUENCE_DICTIONARY"): need_path(flag, val(flag))
    write(val("--OUTPUT"), "@HD\tVN:1.6\n@SQ\tSN:chr21\tLN:900\nchr21\t1\t100\t+\ttarget\n")
elif tool == "HaplotypeCaller":
    need_path("-R", val("-R"))
    ins = vals("-I")
    if len(ins) not in (1, 2):
        fail("gatk HaplotypeCaller: unexpected -I count: %r" % ins)
    for p in ins: need_path("-I", p)
    need_path("--intervals", val("--intervals"))
    write(val("-O"), "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
elif tool == "MarkDuplicates":
    need_path("-I", val("-I"))
    write(val("-O"), "DEDUP:" + os.environ.get("STUB_GATK_CONTENT", "fresh") + "\n")
    write(val("-M"), "## METRICS CLASS\nLIBRARY\tREAD_PAIRS_EXAMINED\tPERCENT_DUPLICATION\n"
                     "lib\t10\t0.1\n")
    if "--CREATE_INDEX" in args and val("--CREATE_INDEX") == "true":
        bam = val("-O")
        bai = bam[:-4] + ".bai" if bam.endswith(".bam") else bam + ".bai"
        write(bai, "BAI")
elif tool == "CollectHsMetrics":
    for flag in ("--INPUT", "--REFERENCE_SEQUENCE", "--BAIT_INTERVALS",
                 "--TARGET_INTERVALS"):
        need_path(flag, val(flag))
    write(val("--OUTPUT"), "BAIT_SET\tGENOME_SIZE\tMEAN_TARGET_COVERAGE\nx\t900\t42.5\n")
else:
    fail("unexpected gatk tool: %r" % tool)
'''

SAMTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_SAMTOOLS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": os.path.basename(sys.argv[0]), "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("samtools forced failure\n"); sys.exit(1)
sub = args[0] if args else ""
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
if sub == "flagstat":
    bam = args[-1]
    if not os.path.exists(bam):
        sys.stderr.write("samtools flagstat: missing input: %s\n" % bam); sys.exit(1)
    sys.stdout.write("100 + 0 in total (QC-passed reads + QC-failed reads)\n"
                     "90 + 0 mapped (90.00% : N/A)\n")
elif sub == "mpileup":
    bam = args[-1]
    for flag in ("-f", "-l"):
        p = opt(flag)
        if p is None or not os.path.exists(p):
            sys.stderr.write("samtools mpileup: missing %s: %r\n" % (flag, p)); sys.exit(1)
    if not os.path.exists(bam):
        sys.stderr.write("samtools mpileup: missing bam: %s\n" % bam); sys.exit(1)
    sys.stdout.write("chr21\t10\tA\t10\t....\nchr21\t20\tC\t8\t..\n")
else:
    sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

FASTP_STUB = r'''#!/usr/bin/env python3
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_FASTP_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "fastp", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("fastp forced failure\n"); sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
for flag in ("-i", "-I"):
    p = opt(flag)
    if p is None or not os.path.exists(p):
        sys.stderr.write("fastp: missing input %s: %r\n" % (flag, p)); sys.exit(1)
content = os.environ.get("STUB_FASTP_CONTENT", "fresh").encode()
def write(path, data):
    d = os.path.dirname(path)
    if d: os.makedirs(d, exist_ok=True)
    with open(path, "wb") as fh: fh.write(data)
for flag in ("-o", "-O"):
    write(opt(flag), gzip.compress(b"@r1\nACGT\n+\nIIII\n" + content + b"\n"))
write(opt("-h"), b"<html>fastp " + content + b"</html>\n")
write(opt("-j"), (b'{"summary":{"before_filtering":{"total_reads":100}},"tag":"'
                  + content + b'"}\n'))
'''

LOFREQ_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOFREQ_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "lofreq", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("lofreq forced failure\n"); sys.exit(1)
if not args or args[0] != "call-parallel":
    sys.stderr.write("unexpected lofreq args: %r\n" % args); sys.exit(2)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
out = opt("-o")
if out and os.path.exists(out):
    # Real lofreq refuses to overwrite on resume; the rule's rm -f must clear it.
    sys.stderr.write("lofreq: refusing to overwrite existing output %s\n" % out)
    sys.exit(3)
for flag in ("-f", "-l"):
    p = opt(flag)
    if p is None or not os.path.exists(p):
        sys.stderr.write("lofreq: missing %s: %r\n" % (flag, p)); sys.exit(1)
VALUE_FLAGS = {"--pp-threads", "-f", "-l", "-o"}
pos = []
i = 1
while i < len(args):
    a = args[i]
    if a in VALUE_FLAGS:
        i += 2; continue
    if a.startswith("-"):
        i += 1; continue
    pos.append(a); i += 1
if len(pos) != 1 or not os.path.exists(pos[0]):
    sys.stderr.write("lofreq: missing bam: %r\n" % pos); sys.exit(1)
if out:
    d = os.path.dirname(out)
    if d: os.makedirs(d, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr21,length=900>\n"
                 "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
'''

FREEBAYES_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_FREEBAYES_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "freebayes", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("freebayes forced failure\n"); sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
for flag in ("-f", "-t"):
    p = opt(flag)
    if p is None or not os.path.exists(p):
        sys.stderr.write("freebayes: missing %s: %r\n" % (flag, p)); sys.exit(1)
if not args[-1] or not os.path.exists(args[-1]):
    sys.stderr.write("freebayes: missing bam: %r\n" % args[-1]); sys.exit(1)
sys.stdout.write("##fileformat=VCFv4.2\n##contig=<ID=chr21,length=900>\n"
                 "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
'''

MUSE_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_MUSE_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "MuSE", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("MuSE forced failure\n"); sys.exit(1)
if not args or args[0] != "sump":
    sys.stderr.write("unexpected MuSE args: %r\n" % args); sys.exit(2)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
for flag in ("-I", "-D"):
    p = opt(flag)
    if p is None or not os.path.exists(p):
        sys.stderr.write("MuSE sump: missing %s: %r\n" % (flag, p)); sys.exit(1)
out = opt("-O")
if out:
    d = os.path.dirname(out)
    if d: os.makedirs(d, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr21,length=900>\n"
                 "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
'''

BCFTOOLS_HIST_STUB = r'''#!/usr/bin/env python3
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BCF_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bcftools", "args": args}) + "\n")
sub = args[0] if args else ""
fail_sub = os.environ.get("STUB_FAIL_SUB", "")
if os.environ.get("STUB_FAIL") == "1" or (fail_sub and fail_sub == sub):
    sys.stderr.write("bcftools %s forced failure\n" % sub); sys.exit(1)
VALUE_FLAGS = {"-f", "-i", "-o", "-O", "-s", "-r", "-R", "-T", "-e"}
def opt(flag, default=None):
    return args[args.index(flag) + 1] if flag in args else default
def positional():
    out = []
    i = 1
    while i < len(args):
        a = args[i]
        if a in VALUE_FLAGS:
            i += 2; continue
        if a.startswith("-"):
            i += 1; continue
        out.append(a); i += 1
    return out
def read_path(path):
    if not os.path.exists(path):
        sys.stderr.write("bcftools %s: missing input file: %s\n" % (sub, path))
        sys.exit(1)
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            return fh.read()
    with open(path) as fh:
        return fh.read()
def split_vcf(text):
    header, records = [], []
    for line in text.splitlines(True):
        if line.startswith("#"):
            header.append(line)
        elif line.strip():
            records.append(line)
    return header, records
def output_text(text):
    if os.environ.get("STUB_EMPTY") == "1":
        text = ""
    elif os.environ.get("STUB_HEADERLESS") == "1":
        _h, recs = split_vcf(text)
        text = "".join(recs)
    out = opt("-o")
    if out:
        d = os.path.dirname(out)
        if d: os.makedirs(d, exist_ok=True)
        with open(out, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)
if sub == "view":
    pos = positional()
    data = read_path(pos[0]) if pos else sys.stdin.read()
    header, records = split_vcf(data)
    filt_flag = opt("-f")
    if filt_flag is not None:
        records = [r for r in records if r.split("\t")[6] == filt_flag]
    expr = opt("-i")
    if expr is not None:
        keep = []
        for r in records:
            cols = r.rstrip("\n").split("\t")
            qual, filt = cols[5], cols[6]
            info = cols[7] if len(cols) > 7 else "."
            info_map = {}
            for kv in info.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1); info_map[k] = v
                elif kv:
                    info_map[kv] = "1"
            if expr == "QUAL >= 30":
                ok = float(qual) >= 30
            elif expr == 'FILTER="PASS"':
                ok = filt == "PASS"
            elif ('INFO/STATUS~"StrongSomatic"' in expr and
                  'INFO/SSF' in expr):
                status = info_map.get("STATUS", "")
                ssf = info_map.get("SSF")
                ok = (("StrongSomatic" in status) or
                      ("LikelySomatic" in status)) and filt == "PASS" and \
                     ssf is not None and float(ssf) <= 0.05
            else:
                sys.stderr.write("bcftools view: unsupported -i expr: %r\n" % expr)
                sys.exit(2)
            if ok:
                keep.append(r)
        records = keep
    output_text("".join(header + records))
elif sub == "norm":
    pos = positional()
    ref = opt("-f")
    if ref is None or not os.path.exists(ref):
        sys.stderr.write("bcftools norm: missing reference: %r\n" % ref); sys.exit(1)
    if not pos:
        sys.stderr.write("bcftools norm: missing input VCF\n"); sys.exit(2)
    sys.stdout.write(read_path(pos[0]))
elif sub == "concat":
    pos = positional()
    if not pos:
        sys.stderr.write("bcftools concat: missing inputs\n"); sys.exit(2)
    combined_header, records = None, []
    for p in pos:
        h, r = split_vcf(read_path(p))
        if combined_header is None:
            combined_header = h
        records.extend(r)
    sys.stdout.write("".join((combined_header or []) + records))
elif sub == "sort":
    h, r = split_vcf(sys.stdin.read())
    def key(line):
        cols = line.split("\t")
        try:
            return (cols[0], int(cols[1]))
        except Exception:
            return (cols[0] if cols else "", 0)
    sys.stdout.write("".join(h + sorted(r, key=key)))
elif sub == "reheader":
    sample_file = opt("-s")
    if sample_file is None or not os.path.exists(sample_file):
        sys.stderr.write("bcftools reheader: missing -s file: %r\n" % sample_file)
        sys.exit(1)
    mapping = {}
    with open(sample_file) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line: continue
            parts = line.split("\t")
            if len(parts) >= 2: mapping[parts[0]] = parts[1]
    lines = []
    for line in sys.stdin.read().splitlines(True):
        if line.startswith("#CHROM"):
            cols = line.rstrip("\n").split("\t")
            cols = [mapping.get(c, c) for c in cols]
            line = "\t".join(cols) + "\n"
        lines.append(line)
    output_text("".join(lines))
else:
    sys.stderr.write("unexpected bcftools subcommand: %r\n" % args); sys.exit(2)
'''

BGZIP_STUB = r'''#!/usr/bin/env python3
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BGZIP_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bgzip", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("bgzip forced failure\n"); sys.exit(1)
files = [a for a in args if not a.startswith("-")]
if len(files) != 1:
    sys.stderr.write("bgzip: unexpected args: %r\n" % args); sys.exit(2)
src = files[0]
if not os.path.exists(src):
    sys.stderr.write("bgzip: missing input: %s\n" % src); sys.exit(1)
dest = src + ".gz"
if os.path.exists(dest) and "-f" not in args:
    sys.stderr.write("bgzip: refusing to overwrite %s\n" % dest); sys.exit(3)
with gzip.open(dest, "wb") as fh:
    fh.write(open(src, "rb").read())
if "-k" not in args:
    os.remove(src)
'''

TABIX_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_TABIX_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "tabix", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("tabix forced failure\n"); sys.exit(1)
path = args[-1]
if not os.path.exists(path):
    sys.stderr.write("tabix: missing input: %s\n" % path); sys.exit(1)
with open(path + ".tbi", "wb") as fh:
    fh.write(b"TBI:" + open(path, "rb").read()[:32])
'''

VARSCAN_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_VARSCAN_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "varscan", "args": args}) + "\n")
sub = args[0] if args else ""
if (os.environ.get("STUB_FAIL") == "1" or
        os.environ.get("STUB_FAIL_SUB") == sub):
    sys.stderr.write("varscan %s forced failure\n" % sub); sys.exit(1)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
def need(p, label):
    if p is None or not os.path.exists(p):
        sys.stderr.write("varscan %s: missing input %s: %r\n" % (sub, label, p))
        sys.exit(1)
VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr21,length=900>\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic">\n'
    '##INFO=<ID=SS,Number=1,Type=Integer,Description="Somatic status">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)
def write_path(path, data):
    d = os.path.dirname(path)
    if d: os.makedirs(d, exist_ok=True)
    with open(path, "w") as fh: fh.write(data)
def records_of(path):
    return [l for l in open(path).read().splitlines()
            if l and not l.startswith("#")]
def info_map(line):
    cols = line.split("\t")
    if len(cols) < 8: return {}
    out = {}
    for kv in cols[7].split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); out[k] = v
        elif kv:
            out[kv] = "1"
    return out
if sub == "somatic":
    if len(args) < 3:
        sys.stderr.write("varscan somatic: missing positional args\n"); sys.exit(2)
    need(args[1], "normal"); need(args[2], "tumor")
    snp_out = val("--output-snp"); indel_out = val("--output-indel")
    if os.environ.get("STUB_VARSCAN_EMPTY") == "1":
        write_path(snp_out, VCF_HEADER); write_path(indel_out, VCF_HEADER)
    else:
        write_path(snp_out, VCF_HEADER +
                   "chr21\t10\t.\tA\tG\t.\tPASS\tSOMATIC;SS=3;DP=20\n")
        write_path(indel_out, VCF_HEADER +
                   "chr21\t25\t.\tATG\tA\t.\tPASS\tSOMATIC;SS=3;DP=18\n")
elif sub in ("mpileup2snp", "mpileup2indel"):
    if len(args) < 2:
        sys.stderr.write("varscan %s: missing input\n" % sub); sys.exit(2)
    need(args[1], "tumor")
    if os.environ.get("STUB_VARSCAN_EMPTY") != "1":
        line = ("chr21\t10\t.\tA\tG\t.\tPASS\tSOMATIC;SS=3;DP=20\n"
                if sub == "mpileup2snp" else
                "chr21\t25\t.\tATG\tA\t.\tPASS\tSOMATIC;SS=3;DP=18\n")
        sys.stdout.write(VCF_HEADER + line)
elif sub == "somaticFilter":
    if len(args) < 2:
        sys.stderr.write("varscan somaticFilter: missing input\n"); sys.exit(2)
    snp = args[1]; need(snp, "snp")
    indel = val("--indel-file"); out = val("--output-file")
    need(indel, "indel")
    indel_pos = {l.split("\t")[1] for l in records_of(indel)}
    kept = [l for l in records_of(snp) if l.split("\t")[1] not in indel_pos]
    write_path(out, VCF_HEADER + "".join(l + "\n" for l in kept))
elif sub == "processSomatic":
    if len(args) < 2:
        sys.stderr.write("varscan processSomatic: missing input\n"); sys.exit(2)
    inp = args[1]; need(inp, "input")
    base = inp[:-4] if inp.endswith(".vcf") else inp
    recs = records_of(inp)
    for suffix, ss in (("Somatic", "3"), ("LOH", "2"), ("Germline", "1")):
        selected = [l for l in recs if info_map(l).get("SS") == ss]
        hc = [l for l in selected if int(info_map(l).get("DP", "0")) >= 10]
        write_path(base + "." + suffix + ".vcf",
                   VCF_HEADER + "".join(l + "\n" for l in selected))
        write_path(base + "." + suffix + ".hc.vcf",
                   VCF_HEADER + "".join(l + "\n" for l in hc))
else:
    sys.stderr.write("unexpected varscan subcommand: %r\n" % args); sys.exit(2)
'''

VARDICT_STUB = r'''#!/usr/bin/env python3
import json, os, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
log = os.environ.get("STUB_VARDICT_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args}) + "\n")
if (os.environ.get("STUB_FAIL") == "1" or
        os.environ.get("STUB_FAIL_TOOL") == tool):
    sys.stderr.write("%s forced failure\n" % tool); sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
def need(p, label):
    if not p or not os.path.exists(p):
        sys.stderr.write("%s: missing %s: %r\n" % (tool, label, p)); sys.exit(1)
if tool == "vardict-java":
    need(opt("-G"), "-G ref")
    bams = opt("-b")
    if not bams:
        sys.stderr.write("vardict-java: missing -b\n"); sys.exit(2)
    for b in bams.split("|"):
        need(b, "-b bam")
    need(args[-1], "regions")
    names = opt("-N")
    if names is None:
        sys.stderr.write("vardict-java: missing -N\n"); sys.exit(2)
    if len(names.split("|")) != len(bams.split("|")):
        sys.stderr.write("vardict-java: sample/bam count mismatch\n"); sys.exit(2)
    if os.environ.get("STUB_VARDICT_NO_CALLS") == "1":
        sys.exit(0)
    sys.stdout.write("chr21\t10\tA\tG\t10\t5\t50\n")
elif tool in ("teststrandbias.R", "testsomatic.R"):
    data = sys.stdin.read()
    if os.environ.get("STUB_VARDICT_NO_CALLS") == "1":
        sys.exit(0)
    for line in data.splitlines():
        if line.strip():
            sys.stdout.write(line + "\tSB\n")
elif tool in ("var2vcf_paired.pl", "var2vcf_valid.pl"):
    names = opt("-N") or "SAMPLE"
    samples = names.split("|")
    data = sys.stdin.read()
    if os.environ.get("STUB_VARDICT_NO_CALLS") == "1" or not data.strip():
        sys.exit(0)
    header = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr21,length=900>",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ]
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                  + "\t".join(samples))
    recs = []
    for line in data.splitlines():
        if not line.strip():
            continue
        cols = line.split("\t")
        gt = "\t".join(["0/1"] + ["0/0"] * (len(samples) - 1))
        recs.append("\t".join([
            cols[0], cols[1], ".", cols[2], cols[3],
            cols[6] if len(cols) > 6 else "50", "PASS", ".", "GT"]) + "\t" + gt)
    if os.environ.get("STUB_VAR2VCF_EMPTY") == "1":
        text = ""
    elif os.environ.get("STUB_VAR2VCF_HEADERLESS") == "1":
        text = "".join(r + "\n" for r in recs)
    else:
        text = "\n".join(header + recs) + "\n"
    sys.stdout.write(text)
else:
    sys.stderr.write("unexpected vardict tool %r\n" % tool); sys.exit(2)
'''


class GatkWrapperTests(HistoricalBase):
    """The 13 GATK/scratch-wrapper rules: M2_SNC, M2_ST, M2_contam,
    M2_filter, M2_filter_unpaired, bed_to_interval_list,
    call_variants_HaplotypeCaller, unpaired_call_variants_HaplotypeCaller,
    mark_duplicates_normal/tumor/tumor_unpaired, picard_collect_wes_*."""

    def setUp(self):
        super().setUp()
        self.write_stub("gatk", GATK_STUB)
        self.bam_t = self.make_file("in/T.bam", "tumor-bam")
        self.bam_n = self.make_file("in/NC.bam", "normal-bam")

    def _run(self, rule, inputs, outputs, env=None, pair_id="mini"):
        log = self.tmp / (rule + ".gatk.jsonl")
        if log.exists():
            log.unlink()
        e = {"STUB_GATK_LOG": str(log)}
        if env:
            e.update(env)
        proc = self.run_rule(rule, inputs=inputs, outputs=outputs,
                             pair_id=pair_id, env=e)
        entries = self.read_jsonl(log)
        return proc, entries, log

    def _assert_scratch_cleanup(self, rule, entry, pair_id="mini"):
        self.assertTrue(entry["java_dir"], "%s did not set java tmpdir" % rule)
        self.assertTrue(entry["java_dir_exists"],
                        "%s scratch dir missing during tool call" % rule)
        self.assertFalse(Path(entry["java_dir"]).exists(),
                         "%s scratch dir left behind" % rule)
        tmp_root = self.tmp / "tmp"
        leftovers = list(tmp_root.glob("%s.%s.*" % (rule, pair_id)))
        self.assertEqual(leftovers, [], "%s left temp debris: %r" % (rule, leftovers))

    def _failure_and_missing(self, rule, inputs, missing_inputs, outputs,
                             extra_env=None):
        """Stub failure from a fresh dir leaves no output; a missing required
        input fails in the stub before any output is written. These shells
        have no explicit stale-output clearing, so pre-existing files are not
        touched on tool failure (documented; the exit code is nonzero)."""
        if isinstance(outputs, dict):
            fresh_out = {k: str(self.tmp / ("fail-%s-%s" % (rule, k)))
                         for k in outputs}
            miss_out = {k: str(self.tmp / ("miss-%s-%s" % (rule, k)))
                        for k in outputs}
        else:
            fresh_out = [str(self.tmp / ("fail-%s-%d" % (rule, i)))
                         for i in range(len(outputs))]
            miss_out = [str(self.tmp / ("miss-%s-%d" % (rule, i)))
                        for i in range(len(outputs))]
        proc, entries, _ = self._run(
            rule, inputs, fresh_out,
            env=dict({"STUB_FAIL": "1"}, **(extra_env or {})))
        self.assertNotEqual(proc.returncode, 0, rule)
        self.assertIn("forced failure", proc.stderr)
        if entries:
            self._assert_scratch_cleanup(rule, entries[-1])
        fresh_vals = fresh_out.values() if isinstance(fresh_out, dict) else fresh_out
        for p in fresh_vals:
            self.assertFalse(Path(p).exists(),
                             "%s published output on tool failure: %s" % (rule, p))
        proc_m, _, _ = self._run(rule, missing_inputs, miss_out)
        self.assertNotEqual(proc_m.returncode, 0, rule + " missing input")
        self.assertIn("missing input", proc_m.stderr)
        miss_vals = miss_out.values() if isinstance(miss_out, dict) else miss_out
        for p in miss_vals:
            self.assertFalse(Path(p).exists(), p)

    def test_m2_snc_and_m2_st_get_pileup_summaries(self):
        for rule, key, bam, suffix in (
                ("M2_SNC", "NC", self.bam_n, "NC"),
                ("M2_ST", "Tum", self.bam_t, "T")):
            with self.subTest(rule=rule):
                vcf = self.make_file("in/%s_mutect2.vcf" % rule,
                                     vcf_header() + "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
                out = self.o("results/recal/mini/mini-%s_pileupsummaries.table" % suffix)
                inputs = {key: str(bam), "vcf": str(vcf)}
                proc, entries, _ = self._run(rule, inputs, [out])
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entry = entries[-1]
                self.assertEqual(entry["tool"], "GetPileupSummaries")
                args = entry["args"]
                self.assertEqual(args[args.index("-R") + 1], str(self.staged_ref))
                self.assertEqual(args[args.index("-I") + 1], str(bam))
                self.assertEqual(args[args.index("-V") + 1], str(vcf))
                self.assertEqual(args[args.index("-L") + 1], str(self.bed))
                self.assertEqual(args[args.index("-O") + 1], out)
                self._assert_scratch_cleanup(rule, entry)
                text = Path(out).read_text()
                self.assertIn("allele_frequency", text)
                self.assertIn("chr21\t10\t5\t5\t0\t0.5", text)
                # rerun replaces stale content
                Path(out).write_text("stale\n")
                proc2, entries2, _ = self._run(rule, inputs, [out])
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertIn("allele_frequency", Path(out).read_text())
                self.assertNotIn("stale", Path(out).read_text())
                self._assert_scratch_cleanup(rule, entries2[-1])
                missing = dict(inputs, **{key: str(self.tmp / "missing.bam")})
                self._failure_and_missing(rule, inputs, missing, [out])

    def test_m2_contam_matched_normal_and_outputs(self):
        t = self.make_file("in/mini-T_pileupsummaries.table", "T\n")
        nc = self.make_file("in/mini-NC_pileupsummaries.table", "NC\n")
        seg = self.o("results/recal/contam/mini/mini_segments.table")
        ctam = self.o("results/recal/contam/mini/mini_calculatecontamination.table")
        inputs = {"T": str(t), "NC": str(nc)}
        proc, entries, _ = self._run("M2_contam", inputs, [seg, ctam])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = entries[-1]
        self.assertEqual(entry["tool"], "CalculateContamination")
        args = entry["args"]
        self.assertEqual(args[args.index("-I") + 1], str(t))
        self.assertEqual(args[args.index("-matched") + 1], str(nc),
                         "calculate contamination must pass -matched <normal>")
        self.assertEqual(args[args.index("-tumor-segmentation") + 1], seg)
        self.assertEqual(args[args.index("-O") + 1], ctam)
        self._assert_scratch_cleanup("M2_contam", entry)
        self.assertIn("contamination", Path(seg).read_text())
        self.assertIn("mini_T\t0.02\t0.01", Path(ctam).read_text())
        # rerun overwrites stale outputs
        Path(seg).write_text("stale\n"); Path(ctam).write_text("stale\n")
        proc2, entries2, _ = self._run("M2_contam", inputs, [seg, ctam])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("mini_T\t0.02\t0.01", Path(ctam).read_text())
        self.assertNotIn("stale", Path(seg).read_text())
        self._failure_and_missing(
            "M2_contam", inputs,
            {"T": str(t), "NC": str(self.tmp / "missing-NC.table")},
            [seg, ctam])

    def test_m2_filter_paired_stage_flags_and_missing_stats(self):
        vcf = self.make_file("in/Mutect2.vcf",
                             vcf_header() + "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
        stats = self.make_file("in/Mutect2.vcf.stats", "stats\n")
        ctam = self.make_file("in/contam.table", "contam\n")
        seg = self.make_file("in/segments.table", "seg\n")
        out = self.o("results/vcf/paired/mini/Mutect2_filter.vcf")
        inputs = {"Tum": str(self.bam_t), "NC": str(self.bam_n),
                  "ref": str(self.staged_ref), "bed": str(self.bed),
                  "vcf": str(vcf), "ctam": str(ctam), "seg": str(seg)}
        proc, entries, _ = self._run("M2_filter", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = entries[-1]
        self.assertEqual(entry["tool"], "FilterMutectCalls")
        args = entry["args"]
        self.assertEqual(args[args.index("-R") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-V") + 1], str(vcf))
        self.assertEqual(args[args.index("--contamination-table") + 1], str(ctam))
        self.assertEqual(args[args.index("--stats") + 1], str(vcf) + ".stats")
        self.assertEqual(args[args.index("--tumor-segmentation") + 1], str(seg))
        self.assertEqual(args[args.index("-O") + 1], out)
        self._assert_scratch_cleanup("M2_filter", entry)
        self.assertIn("FILTER", Path(out).read_text())
        self.assertIn("chr21\t10", Path(out).read_text())
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2, _, _ = self._run("M2_filter", inputs, [out])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("#CHROM", Path(out).read_text())
        # missing stats file fails in stub
        proc_m, _, _ = self._run(
            "M2_filter", dict(inputs, vcf=str(self.tmp / "no_such.vcf")),
            [str(self.tmp / "miss_M2_filter.vcf")])
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertIn("missing input", proc_m.stderr)
        proc_f, entries_f, _ = self._run(
            "M2_filter", inputs, [str(self.tmp / "fail_M2_filter.vcf")],
            env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self._assert_scratch_cleanup("M2_filter", entries_f[-1])

    def test_m2_filter_unpaired_has_no_contamination_flags(self):
        vcf = self.make_file("in/Mutect2_raw.vcf",
                             vcf_header() + "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
        self.make_file("in/Mutect2_raw.vcf.stats", "stats\n")
        out = self.o("results/vcf/unpaired/mini/Mutect2.vcf")
        inputs = {"ref": str(self.staged_ref), "vcf": str(vcf)}
        proc, entries, _ = self._run("M2_filter_unpaired", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = entries[-1]
        self.assertEqual(entry["tool"], "FilterMutectCalls")
        args = entry["args"]
        self.assertEqual(args[args.index("-R") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("-V") + 1], str(vcf))
        self.assertEqual(args[args.index("--stats") + 1], str(vcf) + ".stats")
        self.assertNotIn("--contamination-table", args)
        self.assertNotIn("--tumor-segmentation", args)
        self.assertEqual(args[args.index("-O") + 1], out)
        self._assert_scratch_cleanup("M2_filter_unpaired", entry)
        self.assertIn("#CHROM", Path(out).read_text())
        Path(out).write_text("stale\n")
        proc2, _, _ = self._run("M2_filter_unpaired", inputs, [out])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("#CHROM", Path(out).read_text())
        self._failure_and_missing(
            "M2_filter_unpaired", inputs,
            {"ref": str(self.staged_ref),
             "vcf": str(self.tmp / "missing_raw.vcf")},
            [out])

    def test_bed_to_interval_list_arguments_and_cleanup(self):
        out = self.o("picard/mini.interval_list")
        inputs = {"bed": str(self.bed), "dict": str(self.ref_dict)}
        proc, entries, _ = self._run("bed_to_interval_list", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = entries[-1]
        self.assertEqual(entry["tool"], "BedToIntervalList")
        args = entry["args"]
        self.assertEqual(args[args.index("--INPUT") + 1], str(self.bed))
        self.assertEqual(args[args.index("--SEQUENCE_DICTIONARY") + 1],
                         str(self.ref_dict))
        self.assertEqual(args[args.index("--SORT") + 1], "true")
        self.assertEqual(args[args.index("--OUTPUT") + 1], out)
        self._assert_scratch_cleanup("bed_to_interval_list", entry)
        text = Path(out).read_text()
        self.assertIn("@SQ\tSN:chr21\tLN:900", text)
        self.assertIn("chr21\t1\t100\t+\ttarget", text)
        Path(out).write_text("stale\n")
        proc2, _, _ = self._run("bed_to_interval_list", inputs, [out])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("@SQ\tSN:chr21", Path(out).read_text())
        self._failure_and_missing(
            "bed_to_interval_list", inputs,
            {"bed": str(self.bed), "dict": str(self.tmp / "missing.dict")},
            [out])

    def test_haplotype_caller_paired_and_unpaired_arguments(self):
        anns = ["--annotate-with-num-discovered-alleles", "UniqueAltReadCount",
                "ReferenceBases", "PossibleDeNovo", "Coverage",
                "DepthPerAlleleBySample", "DepthPerSampleHC",
                "StrandBiasBySample", "StrandOddsRatio"]
        # paired: tumor and normal both supplied in that order
        out_p = self.o("results/vcf/paired/mini/HaplotypeCaller.vcf")
        inputs_p = {"Tum": str(self.bam_t), "NC": str(self.bam_n),
                    "ref": str(self.staged_ref), "bed": str(self.bed)}
        proc, entries, _ = self._run(
            "call_variants_HaplotypeCaller", inputs_p, [out_p])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = entries[-1]
        self.assertEqual(entry["tool"], "HaplotypeCaller")
        args = entry["args"]
        self.assertEqual([args[i + 1] for i, a in enumerate(args) if a == "-I"],
                         [str(self.bam_t), str(self.bam_n)])
        self.assertEqual(args[args.index("-R") + 1], str(self.staged_ref))
        self.assertEqual(args[args.index("--intervals") + 1], str(self.bed))
        self.assertEqual(args[args.index("--native-pair-hmm-threads") + 1], "2")
        for ann in anns:
            self.assertIn(ann, args, "missing HaplotypeCaller annotation " + ann)
        self._assert_scratch_cleanup("call_variants_HaplotypeCaller", entry)
        self.assertIn("#CHROM", Path(out_p).read_text())
        Path(out_p).write_text("stale\n")
        proc2, _, _ = self._run(
            "call_variants_HaplotypeCaller", inputs_p, [out_p])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("chr21\t10", Path(out_p).read_text())
        # unpaired: single tumor -I only, same annotations
        out_u = self.o("results/vcf/unpaired/mini/HaplotypeCaller.vcf")
        inputs_u = {"Tum": str(self.bam_t), "ref": str(self.staged_ref),
                    "bed": str(self.bed)}
        proc, entries, _ = self._run(
            "unpaired_call_variants_HaplotypeCaller", inputs_u, [out_u])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry_u = entries[-1]
        args_u = entry_u["args"]
        self.assertEqual([args_u[i + 1] for i, a in enumerate(args_u)
                          if a == "-I"], [str(self.bam_t)])
        self.assertNotIn(str(self.bam_n), args_u)
        for ann in anns:
            self.assertIn(ann, args_u)
        self._assert_scratch_cleanup(
            "unpaired_call_variants_HaplotypeCaller", entry_u)
        self.assertIn("#CHROM", Path(out_u).read_text())
        Path(out_u).write_text("stale\n")
        proc2, _, _ = self._run(
            "unpaired_call_variants_HaplotypeCaller", inputs_u, [out_u])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("#CHROM", Path(out_u).read_text())
        self._failure_and_missing(
            "call_variants_HaplotypeCaller", inputs_p,
            {"Tum": str(self.bam_t), "NC": str(self.tmp / "missing-NC.bam"),
             "ref": str(self.staged_ref), "bed": str(self.bed)}, [out_p])
        self._failure_and_missing(
            "unpaired_call_variants_HaplotypeCaller", inputs_u,
            {"Tum": str(self.tmp / "missing-T.bam"), "ref": str(self.staged_ref),
             "bed": str(self.bed)}, [out_u])

    def test_mark_duplicates_three_rules_index_and_metrics(self):
        cases = [
            ("mark_duplicates_normal", "paired", "NC"),
            ("mark_duplicates_tumor", "paired", "T"),
            ("mark_duplicates_tumor_unpaired", "unpaired", "T"),
        ]
        for rule, kind, suffix in cases:
            with self.subTest(rule=rule):
                in_bam = self.make_file(
                    "in/mapped-%s-%s.sorted.bam" % (kind, suffix), "mapped\n")
                bam_out = self.o("results/dedup/%s/mini-%s.sorted.bam" % (kind, suffix))
                bai_out = self.o("results/dedup/%s/mini-%s.sorted.bai" % (kind, suffix))
                metrics = self.o("results/qc/dedup/%s/mini-%s.metrics.txt" % (kind, suffix))
                outputs = {"bam": bam_out, "bai": bai_out, "metrics": metrics}
                inputs = {0: str(in_bam)}
                proc, entries, _ = self._run(
                    rule, inputs, outputs,
                    env={"STUB_GATK_CONTENT": "fresh-1"})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entry = entries[-1]
                self.assertEqual(entry["tool"], "MarkDuplicates")
                args = entry["args"]
                self.assertEqual(args[args.index("--CREATE_INDEX") + 1], "true")
                self.assertEqual(args[args.index("--VALIDATION_STRINGENCY") + 1],
                                 "SILENT")
                self.assertEqual(args[args.index("-I") + 1], str(in_bam))
                self.assertEqual(args[args.index("-O") + 1], bam_out)
                self.assertEqual(args[args.index("-M") + 1], metrics)
                self._assert_scratch_cleanup(rule, entry)
                self.assertEqual(Path(bam_out).read_text(), "DEDUP:fresh-1\n")
                self.assertTrue(Path(bai_out).exists())
                self.assertEqual(Path(bai_out).read_text(), "BAI")
                mtext = Path(metrics).read_text()
                self.assertIn("PERCENT_DUPLICATION", mtext)
                self.assertIn("lib\t10\t0.1", mtext)
                # rerun replaces stale bam/metrics/index
                Path(bam_out).write_text("stale\n")
                Path(bai_out).write_text("stale\n")
                Path(metrics).write_text("stale\n")
                proc2, _, _ = self._run(
                    rule, inputs, outputs,
                    env={"STUB_GATK_CONTENT": "fresh-2"})
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertEqual(Path(bam_out).read_text(), "DEDUP:fresh-2\n")
                self.assertEqual(Path(metrics).read_text().count("0.1"), 1)
                self.assertEqual(Path(bai_out).read_text(), "BAI")
                self._failure_and_missing(
                    rule, inputs,
                    {0: str(self.tmp / "missing_input.sorted.bam")},
                    outputs)

    def test_picard_collect_wes_normal_and_tumor(self):
        intervals = self.make_file("picard/mini.interval_list",
                                   "@HD\tVN:1.6\nchr21\t1\t100\t+\ttarget\n")
        for rule, bam, suffix in (
                ("picard_collect_wes_normal", self.bam_n, "NC"),
                ("picard_collect_wes_tumor", self.bam_t, "T")):
            with self.subTest(rule=rule):
                out = self.o("results/stats/paired/wes_metrics/mini-%s.txt" % suffix)
                inputs = {"bam": str(bam), "reference": str(self.staged_ref),
                          "intervals": str(intervals)}
                proc, entries, _ = self._run(rule, inputs, [out])
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entry = entries[-1]
                self.assertEqual(entry["tool"], "CollectHsMetrics")
                args = entry["args"]
                self.assertEqual(args[args.index("--INPUT") + 1], str(bam))
                self.assertEqual(args[args.index("--OUTPUT") + 1], out)
                self.assertEqual(args[args.index("--REFERENCE_SEQUENCE") + 1],
                                 str(self.staged_ref))
                self.assertEqual(args[args.index("--BAIT_INTERVALS") + 1],
                                 str(intervals))
                self.assertEqual(args[args.index("--TARGET_INTERVALS") + 1],
                                 str(intervals))
                self._assert_scratch_cleanup(rule, entry)
                text = Path(out).read_text()
                self.assertIn("MEAN_TARGET_COVERAGE", text)
                self.assertIn("x\t900\t42.5", text)
                Path(out).write_text("stale\n")
                proc2, _, _ = self._run(rule, inputs, [out])
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertNotIn("stale", Path(out).read_text())
                self._failure_and_missing(
                    rule, inputs,
                    {"bam": str(bam), "reference": str(self.staged_ref),
                     "intervals": str(self.tmp / "missing.interval_list")},
                    [out])


class SimpleProcessTests(HistoricalBase):
    """Flagstat, fastp, lofreq, freebayes, MuSE, file-list, symlink rules."""

    def setUp(self):
        super().setUp()
        for name, body in (("samtools", SAMTOOLS_STUB),
                           ("fastp", FASTP_STUB),
                           ("lofreq", LOFREQ_STUB),
                           ("freebayes", FREEBAYES_STUB),
                           ("MuSE", MUSE_STUB)):
            self.write_stub(name, body)

    def test_bam_flagstat_normal_and_tumor(self):
        cases = [
            ("bam_flagstat_normal", "NC", "results/recal/paired/mini-NC.bam",
             "results/stats/paired/wgs_metrics/mini-NC.bam.flagstat"),
            ("bam_flagstat_tumor", "T", "results/dedup/paired/mini-T.sorted.bam",
             "results/stats/paired/wgs_metrics/mini-T.bam.flagstat"),
        ]
        for rule, suffix, in_rel, out_rel in cases:
            with self.subTest(rule=rule):
                bam = self.make_file("in/%s.bam" % suffix, "bam-%s\n" % suffix)
                out = self.o(out_rel)
                log = self.tmp / (rule + ".samtools.jsonl")
                proc = self.run_rule(
                    rule, inputs={0: str(bam)}, outputs=[out],
                    env={"STUB_SAMTOOLS_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entry = self.read_jsonl(log)[-1]
                self.assertEqual(entry["args"],
                                 ["flagstat", "-@", "2", str(bam)])
                text = Path(out).read_text()
                self.assertIn("100 + 0 in total", text)
                self.assertIn("90 + 0 mapped (90.00% : N/A)", text)
                # rerun replaces stale output
                Path(out).write_text("stale\n")
                proc2 = self.run_rule(
                    rule, inputs={0: str(bam)}, outputs=[out],
                    env={"STUB_SAMTOOLS_LOG": str(log)})
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertNotIn("stale", Path(out).read_text())
                # missing input fails in stub; shell redirect truncates stale
                # to an empty file (no stale content left looking valid).
                Path(out).write_text("stale\n")
                proc_m = self.run_rule(
                    rule, inputs={0: str(self.tmp / "missing.bam")},
                    outputs=[out], env={"STUB_SAMTOOLS_LOG": str(log)})
                self.assertNotEqual(proc_m.returncode, 0)
                self.assertEqual(Path(out).stat().st_size, 0)

    def test_fastp_normal_and_unpaired_tumor(self):
        cases = [
            ("fastp_normal_sample", "NC"),
            ("fastp_tumor_sample_unpaired", "T"),
        ]
        for rule, suffix in cases:
            with self.subTest(rule=rule):
                r1 = self.make_file("in/%s_R1.fq.gz" % suffix, "r1-" + suffix)
                r2 = self.make_file("in/%s_R2.fq.gz" % suffix, "r2-" + suffix)
                o1 = self.o("results/trimmed/mini-%s_R1.fastq.gz" % suffix)
                o2 = self.o("results/trimmed/mini-%s_R2.fastq.gz" % suffix)
                html = self.o("results/trimmed/fastp/mini-%s-fastp.html" % suffix)
                js = self.o("results/trimmed/fastp/mini-%s-fastp.json" % suffix)
                outputs = [o1, o2, html, js]
                log = self.tmp / (rule + ".fastp.jsonl")
                inputs = {"R1": str(r1), "R2": str(r2)}
                proc = self.run_rule(
                    rule, inputs=inputs, outputs=outputs,
                    env={"STUB_FASTP_LOG": str(log),
                         "STUB_FASTP_CONTENT": "fresh-1"})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = self.read_jsonl(log)[-1]["args"]
                expected = ["--thread", "2", "-i", str(r1), "-I", str(r2),
                            "-w", "8", "-Q", "-c", "-L", "-h", html, "-j", js,
                            "-o", o1, "-O", o2]
                self.assertEqual(args, expected)
                # outputs are gzip streams with parsed JSON/HTML
                for comp in (o1, o2):
                    with gzip.open(comp, "rt") as fh:
                        self.assertIn("@r1", fh.read())
                self.assertIn("<html>fastp fresh-1</html>", Path(html).read_text())
                self.assertEqual(json.loads(Path(js).read_text())["summary"]
                                 ["before_filtering"]["total_reads"], 100)
                # rerun replaces stale content
                Path(o1).write_bytes(b"stale")
                Path(js).write_text("stale")
                proc2 = self.run_rule(
                    rule, inputs=inputs, outputs=outputs,
                    env={"STUB_FASTP_LOG": str(log),
                         "STUB_FASTP_CONTENT": "fresh-2"})
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                with gzip.open(o1, "rt") as fh:
                    self.assertIn("fresh-2", fh.read())
                self.assertEqual(json.loads(Path(js).read_text())["tag"], "fresh-2")
                # missing input fails in stub, no fresh outputs published
                miss_outs = [str(self.tmp / ("miss_fastp_%d" % i))
                             for i in range(4)]
                proc_m = self.run_rule(
                    rule, inputs={"R1": str(r1), "R2": str(self.tmp / "missing.fq")},
                    outputs=miss_outs, env={"STUB_FASTP_LOG": str(log)})
                self.assertNotEqual(proc_m.returncode, 0)
                self.assertIn("missing input", proc_m.stderr)
                for p in miss_outs:
                    self.assertFalse(Path(p).exists())
                # stub failure also fails nonzero with no fresh outputs
                fail_outs = [str(self.tmp / ("fail_fastp_%d" % i))
                             for i in range(4)]
                proc_f = self.run_rule(
                    rule, inputs=inputs, outputs=fail_outs,
                    env={"STUB_FASTP_LOG": str(log), "STUB_FAIL": "1"})
                self.assertNotEqual(proc_f.returncode, 0)
                for p in fail_outs:
                    self.assertFalse(Path(p).exists())

    def test_lofreq_somatic_unpaired_clears_stale_and_arguments(self):
        bam = self.make_file("in/mini-T.bam", "bam")
        out = self.o("results/vcf/unpaired/mini/Lofreq/mini.lofreq.vcf")
        log = self.tmp / "lofreq.jsonl"
        inputs = {"reference": str(self.staged_ref), "regions": str(self.bed),
                  "Tum": str(bam)}
        ref_snap = self.snapshot(self.staged_ref)
        # pre-create stale output; lofreq stub refuses overwrite, so success
        # proves the shell's rm -f guard cleared it.
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text("stale\n")
        proc = self.run_rule("lofreq_somatic_unpaired", inputs=inputs,
                             outputs=[out], env={"STUB_LOFREQ_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, ["call-parallel", "--pp-threads", "2", "-f",
                                str(self.staged_ref), "-l", str(self.bed),
                                "-o", out, str(bam), "-s"])
        self.assertIn("#CHROM", Path(out).read_text())
        self.assertIn("chr21\t10", Path(out).read_text())
        self.assertEqual(self.snapshot(self.staged_ref), ref_snap)
        # rerun after failure: stale removed by rm -f, tool fails nonzero
        Path(out).write_text("stale\n")
        proc_f = self.run_rule(
            "lofreq_somatic_unpaired", inputs=inputs, outputs=[out],
            env={"STUB_LOFREQ_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(Path(out).exists(),
                         "rm -f must clear stale before a failing lofreq run")
        # missing input also fails with no stale output left
        Path(out).write_text("stale\n")
        proc_m = self.run_rule(
            "lofreq_somatic_unpaired",
            inputs=dict(inputs, Tum=str(self.tmp / "missing.bam")),
            outputs=[out], env={"STUB_LOFREQ_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(out).exists())

    def test_unpair_lofreq_filter_copies_verbatim(self):
        src = self.make_file("in/lofreq.vcf",
                             vcf_header() + "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
        out = self.o("results/vcf/unpaired/mini/lofreq.vcf")
        inputs = {"ref": str(self.staged_ref), "vcf": str(src)}
        proc = self.run_rule("unpair_lofreq_filter", inputs=inputs, outputs=[out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_bytes(), src.read_bytes())
        self.assertEqual(src.read_text().count("chr21\t10"), 1)
        # rerun replaces stale output
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("unpair_lofreq_filter", inputs=inputs, outputs=[out])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(Path(out).read_bytes(), src.read_bytes())
        # missing input: cp fails nonzero; fresh output is not created
        miss = str(self.tmp / "copied_missing.vcf")
        proc_m = self.run_rule(
            "unpair_lofreq_filter",
            inputs={"ref": str(self.staged_ref),
                    "vcf": str(self.tmp / "missing.vcf")},
            outputs=[miss])
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(miss).exists())

    def test_unpaired_freebayes_arguments_and_rerun(self):
        bam = self.make_file("in/mini-T.bam", "bam")
        bai = self.make_file("in/mini-T.bam.bai", "bai")
        out = self.o("results/vcf/unpaired/mini/freebayes.vcf")
        log = self.tmp / "freebayes.jsonl"
        inputs = {"ref": str(self.staged_ref), "bam": str(bam),
                  "bai": str(bai), "regions": str(self.bed)}
        proc = self.run_rule("unpaired_freebayes", inputs=inputs, outputs=[out],
                             env={"STUB_FREEBAYES_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, [
            "-f", str(self.staged_ref), "-t", str(self.bed),
            "--min-coverage", "10", "-C", "3", "--pooled-continuous", str(bam)])
        self.assertIn("#CHROM", Path(out).read_text())
        self.assertIn("chr21\t10", Path(out).read_text())
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("unpaired_freebayes", inputs=inputs, outputs=[out],
                              env={"STUB_FREEBAYES_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("chr21\t10", Path(out).read_text())
        self.assertNotIn("stale", Path(out).read_text())
        # missing input: stub fails; redirect truncates stale to empty
        Path(out).write_text("stale\n")
        proc_m = self.run_rule(
            "unpaired_freebayes",
            inputs=dict(inputs, bam=str(self.tmp / "missing.bam")),
            outputs=[out], env={"STUB_FREEBAYES_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertIn("missing", proc_m.stderr)
        self.assertEqual(Path(out).stat().st_size, 0)
        # stub failure also fails nonzero
        proc_f = self.run_rule(
            "unpaired_freebayes", inputs=inputs,
            outputs=[str(self.tmp / "fail_freebayes.vcf")],
            env={"STUB_FREEBAYES_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)

    def test_muse_sump_missing_guard_success_and_failure(self):
        # Guard branch: MuSE absent from a minimal PATH.
        minbin = self.tmp / "minbin"
        minbin.mkdir()
        os.symlink(shutil.which("bash"), str(minbin / "bash"))
        txt = self.make_file("in/mini.MuSE.txt", "chr21\t10\tA\tG\n")
        dbsnp = self.make_file("in/dbsnp.vcf.gz", b"gz", binary=True)
        out = self.o("results/vcf/paired/mini/muse.vcf")
        shell = self.render("muse_sump", inputs={0: str(txt)}, outputs=[out],
                            config={"dbsnp_gz": str(dbsnp)})
        proc_guard = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=None,
            extra_env={"PATH": str(minbin)})
        self.assertNotEqual(proc_guard.returncode, 0)
        self.assertIn("MuSE not found on PATH (expected from envs/muse.yaml)",
                      proc_guard.stderr)
        self.assertFalse(Path(out).exists())
        # Success with MuSE stub
        log = self.tmp / "muse.jsonl"
        inputs = {0: str(txt)}
        proc = self.run_rule("muse_sump", inputs=inputs, outputs=[out],
                             config={"dbsnp_gz": str(dbsnp)},
                             env={"STUB_MUSE_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, ["sump", "-I", str(txt), "-O", out, "-E",
                                "-n", "2", "-D", str(dbsnp)])
        self.assertIn("#CHROM", Path(out).read_text())
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("muse_sump", inputs=inputs, outputs=[out],
                              config={"dbsnp_gz": str(dbsnp)},
                              env={"STUB_MUSE_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        # stub failure nonzero, no fresh output
        fresh = str(self.tmp / "muse_fail.vcf")
        proc_f = self.run_rule(
            "muse_sump", inputs=inputs, outputs=[fresh],
            config={"dbsnp_gz": str(dbsnp)},
            env={"STUB_MUSE_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(Path(fresh).exists())
        # missing input fails in stub
        proc_m = self.run_rule(
            "muse_sump", inputs={0: str(self.tmp / "missing.MuSE.txt")},
            outputs=[str(self.tmp / "muse_miss.vcf")],
            config={"dbsnp_gz": str(dbsnp)},
            env={"STUB_MUSE_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)

    def test_prep_multiqc_data_paired_and_tumor_only(self):
        # paired: four QC files in declared order
        paths = {
            "fastp_tum": self.o("results/trimmed/fastp/mini-T-fastp.json"),
            "fastp_nc": self.o("results/trimmed/fastp/mini-NC-fastp.json"),
            "dedup_metrics": self.o("results/qc/dedup/paired/mini-T.metrics.txt"),
            "picard": self.o("results/stats/paired/wes_metrics/mini-T.txt"),
        }
        out = self.o("results/multiqc_data/mini/filelist.txt")
        proc = self.run_rule("prep_multiqc_data", inputs=paths, outputs=[out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_text().splitlines(), [
            paths["fastp_tum"], paths["fastp_nc"],
            paths["dedup_metrics"], paths["picard"]])
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("prep_multiqc_data", inputs=paths, outputs=[out])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        # failure path: missing output directory (shell does not check input
        # existence; printf itself fails when the output dir is absent)
        bad = str(self.tmp / "no_such_dir" / "filelist.txt")
        proc_f = self.run_rule("prep_multiqc_data", inputs=paths,
                               outputs=[bad], mkdir_outputs=False)
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(Path(bad).exists())
        # tumor-only: two unpaired QC files
        tpaths = {
            "fastp_tum": self.o("results/trimmed/fastp/mini-T-fastp.json"),
            "dedup_metrics": self.o(
                "results/qc/dedup/unpaired/mini-T.metrics.txt"),
        }
        tout = self.o("results/multiqc_data/mini/filelist.txt")
        proc3 = self.run_rule("prep_multiqc_data_tumor_only",
                              inputs=tpaths, outputs=[tout])
        self.assertEqual(proc3.returncode, 0, proc3.stderr)
        self.assertEqual(Path(tout).read_text().splitlines(), [
            tpaths["fastp_tum"], tpaths["dedup_metrics"]])
        Path(tout).write_text("stale\n")
        proc4 = self.run_rule("prep_multiqc_data_tumor_only",
                              inputs=tpaths, outputs=[tout])
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        self.assertNotIn("stale", Path(tout).read_text())
        proc5 = self.run_rule("prep_multiqc_data_tumor_only", inputs=tpaths,
                              outputs=[bad], mkdir_outputs=False)
        self.assertNotEqual(proc5.returncode, 0)

    def test_make_region_bed_list_nonempty_and_empty_fallback(self):
        hello = self.make_file("in/annotate_beds.tsv",
                               "name\tpath\nbedA\t/a.bed\nbedB\t/b.bed\n")
        out = self.o("results/bed_list.tsv")
        cfg = {"annotate_beds_file": str(hello)}
        proc = self.run_rule("make_region_bed_list", inputs={}, outputs=[out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_bytes(), hello.read_bytes())
        self.assertEqual(hello.read_text().count("bedB"), 1)
        # rerun replaces stale output
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("make_region_bed_list", inputs={}, outputs=[out],
                              config=cfg)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(Path(out).read_bytes(), hello.read_bytes())
        # empty annotate file -> explicit header-only fallback
        empty = self.make_file("in/annotate_empty.tsv", "")
        out2 = self.o("results/bed_list_empty.tsv")
        proc3 = self.run_rule("make_region_bed_list", inputs={}, outputs=[out2],
                              config={"annotate_beds_file": str(empty)})
        self.assertEqual(proc3.returncode, 0, proc3.stderr)
        self.assertEqual(Path(out2).read_bytes(), b"name\tpath\n")
        # missing annotate file also takes the header-only branch
        out3 = self.o("results/bed_list_missing.tsv")
        proc4 = self.run_rule(
            "make_region_bed_list", inputs={}, outputs=[out3],
            config={"annotate_beds_file": str(self.tmp / "absent.tsv")})
        self.assertEqual(proc4.returncode, 0, proc4.stderr)
        self.assertEqual(Path(out3).read_bytes(), b"name\tpath\n")
        # failure path: missing output directory
        bad = str(self.tmp / "no_such_dir" / "bed_list.tsv")
        proc_f = self.run_rule("make_region_bed_list", inputs={},
                               outputs=[bad], config=cfg, mkdir_outputs=False)
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(Path(bad).exists())

    def test_recal_link_symlinks_stale_relink_and_fail_closed_check(self):
        cases = [
            ("recal_link_normal", "paired", "NC"),
            ("recal_link_tumor", "paired", "T"),
            ("recal_link_tumor_unpaired", "unpaired", "T"),
        ]
        for rule, kind, suffix in cases:
            with self.subTest(rule=rule):
                bam = self.make_file(
                    "in/%s-mini-%s.sorted.bam" % (kind, suffix), "bam-" + suffix)
                bai = self.make_file(
                    "in/%s-mini-%s.sorted.bai" % (kind, suffix), "bai-" + suffix)
                out_bam = self.o("results/recal/%s/mini-%s.bam" % (kind, suffix))
                out_bai = self.o("results/recal/%s/mini-%s.bam.bai" % (kind, suffix))
                outputs = {"bam": out_bam, "bai": out_bai}
                inputs = {"bam": str(bam), "bai": str(bai)}
                # pre-existing stale regular file / symlink must be replaced
                Path(out_bam).parent.mkdir(parents=True, exist_ok=True)
                Path(out_bam).write_text("stale\n")
                os.symlink("/nonexistent/stale", out_bai)
                proc = self.run_rule(rule, inputs=inputs, outputs=outputs)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out_p, in_p in ((out_bam, bam), (out_bai, bai)):
                    self.assertTrue(os.path.islink(out_p), out_p)
                    self.assertEqual(Path(out_p).resolve(), Path(in_p).resolve())
                    self.assertEqual(Path(out_p).read_bytes(), in_p.read_bytes())
                # symlinks resolve to absolute input paths, input untouched
                self.assertTrue(os.readlink(out_bam).startswith("/"))
                self.assertEqual(bam.read_text(), "bam-" + suffix)
                self.assertEqual(bai.read_text(), "bai-" + suffix)
                # failure path: unwritable output directory -> ln fails nonzero
                ro_dir = self.tmp / ("ro-" + rule)
                ro_dir.mkdir()
                os.chmod(str(ro_dir), 0o555)
                try:
                    shell = self.render(
                        rule, inputs=inputs,
                        outputs={"bam": str(ro_dir / "out.bam"),
                                 "bai": str(ro_dir / "out.bai")})
                    proc_ro = rule_harness.run_shell(shell, cwd=ROOT,
                                                     stub_bin=self.stub)
                    self.assertNotEqual(proc_ro.returncode, 0)
                    self.assertFalse((ro_dir / "out.bam").exists())
                finally:
                    os.chmod(str(ro_dir), 0o755)
                # Missing/empty input must fail closed without publishing
                # outputs (GNU realpath resolves a missing final component,
                # so the rule shell must validate inputs itself).
                miss_bam = self.tmp / ("miss-%s.bam" % rule)
                miss_bai = self.tmp / ("miss-%s.bai" % rule)
                empty_bam = self.tmp / ("empty-%s.bam" % rule)
                empty_bam.write_text("")
                empty_bai = self.tmp / ("empty-%s.bai" % rule)
                empty_bai.write_text("")
                miss_cwd = self.tmp / ("miss-cwd-" + rule)
                miss_cwd.mkdir()
                m_bam = self.tmp / ("m-%s.bam" % rule)
                m_bai = self.tmp / ("m-%s.bai" % rule)
                valid_bam, valid_bai = inputs["bam"], inputs["bai"]
                for label, inputs_m in (
                    ("missing_bam", {"bam": str(miss_bam), "bai": valid_bai}),
                    ("empty_bam", {"bam": str(empty_bam), "bai": valid_bai}),
                    ("missing_bai", {"bam": valid_bam, "bai": str(miss_bai)}),
                    ("empty_bai", {"bam": valid_bam, "bai": str(empty_bai)}),
                ):
                    with self.subTest(rule=rule, input_case=label):
                        Path(m_bam).write_text("stale\n")
                        Path(m_bai).write_text("stale\n")
                        shell_m = self.render(
                            rule, inputs=inputs_m,
                            outputs={"bam": str(m_bam), "bai": str(m_bai)})
                        proc_m = rule_harness.run_shell(
                            shell_m, cwd=str(miss_cwd), stub_bin=self.stub)
                        self.assertNotEqual(proc_m.returncode, 0)
                        self.assertIn("missing or empty input", proc_m.stderr)
                        self.assertFalse(os.path.lexists(str(m_bam)))
                        self.assertFalse(os.path.lexists(str(m_bai)))


class BcftoolsVcfTests(HistoricalBase):
    """bcftools view/norm wrappers: unpaired filters, somatic filter,
    vcf_norm_HaplotypeCaller/Mutect2/germline_strelkamanta/varscan2."""

    def setUp(self):
        super().setUp()
        self.write_stub("bcftools", BCFTOOLS_HIST_STUB)

    def test_unpaired_filter_vardict_and_strelka_filter_pass_only(self):
        # unpaired_filter_vardict: explicit input/output, -f PASS
        vin = self.make_file(
            "out/%s/results/vcf/unpaired/mini/VarDict/mini.vardict.vcf"
            % self.genome,
            vcf_header() + "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
                          "chr21\t20\t.\tC\tT\t50\tLowQual\t.\n"
                          "chr21\t30\t.\tG\tA\t50\tPASS\t.\n")
        vout = self.o("results/vcf/unpaired/mini/vardict.vcf")
        log = self.tmp / "bcf_filter.jsonl"
        proc = self.run_rule(
            "unpaired_filter_vardict", inputs={0: str(vin)}, outputs=[vout],
            env={"STUB_BCF_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, ["view", "-f", "PASS", str(vin), "-Ov", "-o", vout])
        self.assertEqual(self.vcf_positions(vout), [10, 30])
        data_lines = [l for l in Path(vout).read_text().splitlines()
                      if l and not l.startswith("#")]
        self.assertEqual(len(data_lines), 2)
        self.assertTrue(all(l.split("\t")[6] == "PASS" for l in data_lines))
        # rerun replaces stale
        Path(vout).write_text("stale\n")
        proc2 = self.run_rule(
            "unpaired_filter_vardict", inputs={0: str(vin)}, outputs=[vout],
            env={"STUB_BCF_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(vout), [10, 30])
        # missing input fails in stub; no fresh output
        miss = str(self.tmp / "miss_vardict.vcf")
        proc_m = self.run_rule(
            "unpaired_filter_vardict",
            inputs={0: str(self.tmp / "missing_var.vcf")}, outputs=[miss],
            env={"STUB_BCF_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(miss).exists())
        # stub nonzero failure, no fresh output (no clearing guard)
        fresh_fail = str(self.tmp / "fail_vardict.vcf")
        proc_f = self.run_rule(
            "unpaired_filter_vardict", inputs={0: str(vin)},
            outputs=[fresh_fail],
            env={"STUB_BCF_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(Path(fresh_fail).exists())

        # unpaired_strelka_filter: hardcoded Strelka gz path from config
        gz = self.make_file(
            "out/%s/results/vcf/unpaired/mini/Strelka/results/variants/"
            "variants.vcf.gz" % self.genome,
            gzip.compress((vcf_header() +
                           "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
                           "chr21\t20\t.\tC\tT\t50\tLowQual\t.\n"
                           "chr21\t30\t.\tG\tA\t50\tPASS\t.\n").encode()),
            binary=True)
        log_path = self.make_file(
            "out/%s/results/vcf/unpaired/mini/mini-Strelka.log" % self.genome,
            "strelka log\n")
        sout = self.o("results/vcf/unpaired/mini/strelka.vcf")
        log2 = self.tmp / "bcf_strelka.jsonl"
        proc = self.run_rule(
            "unpaired_strelka_filter", inputs=[str(log_path)], outputs=[sout],
            env={"STUB_BCF_LOG": str(log2)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log2)[-1]["args"]
        self.assertEqual(args, ["view", "-f", "PASS", str(gz), "-Ov", "-o", sout])
        self.assertEqual(self.vcf_positions(sout), [10, 30])
        self.assertNotIn(str(log_path), " ".join(args),
                         "strelka filter must read the Strelka VCF, not the log")
        Path(sout).write_text("stale\n")
        proc2 = self.run_rule(
            "unpaired_strelka_filter", inputs=[str(log_path)], outputs=[sout],
            env={"STUB_BCF_LOG": str(log2)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(sout), [10, 30])
        # missing gz input fails in stub
        gz.unlink()
        proc_m = self.run_rule(
            "unpaired_strelka_filter", inputs=[str(log_path)],
            outputs=[str(self.tmp / "miss_strelka.vcf")],
            env={"STUB_BCF_LOG": str(log2)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse((self.tmp / "miss_strelka.vcf").exists())

    def test_vardict_filter_somatic_numeric_expression(self):
        vin = self.make_file(
            "out/%s/results/vcf/paired/mini/vardict_raw.vcf" % self.genome,
            vcf_header() +
            "chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=StrongSomatic;SSF=0.01\n"
            "chr21\t20\t.\tC\tT\t50\tPASS\tSTATUS=LikelySomatic;SSF=0.04\n"
            "chr21\t30\t.\tG\tA\t50\tPASS\tSTATUS=StrongSomatic;SSF=0.20\n"
            "chr21\t40\t.\tT\tC\t50\tLowQual\tSTATUS=StrongSomatic;SSF=0.01\n"
            "chr21\t50\t.\tA\tT\t50\tPASS\tSTATUS=Germline;SSF=0.01\n")
        vout = self.o("results/vcf/paired/mini/vardict.vcf")
        log = self.tmp / "bcf_somatic.jsonl"
        expr = ('(INFO/STATUS~"StrongSomatic" || INFO/STATUS~"LikelySomatic") '
                '&& FILTER="PASS" && INFO/SSF <= 0.05')
        proc = self.run_rule(
            "vardict_filter_somatic", inputs={0: str(vin)}, outputs=[vout],
            env={"STUB_BCF_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, ["view", "-i", expr, str(vin)])
        self.assertEqual(self.vcf_positions(vout), [10, 20])
        text = Path(vout).read_text()
        self.assertNotIn("chr21\t30", text)
        self.assertNotIn("chr21\t40", text)
        self.assertNotIn("chr21\t50", text)
        # rerun replaces stale
        Path(vout).write_text("stale\n")
        proc2 = self.run_rule(
            "vardict_filter_somatic", inputs={0: str(vin)}, outputs=[vout],
            env={"STUB_BCF_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(vout), [10, 20])
        # failure: stub nonzero, redirect truncates stale to empty
        Path(vout).write_text("stale\n")
        proc_f = self.run_rule(
            "vardict_filter_somatic", inputs={0: str(vin)}, outputs=[vout],
            env={"STUB_BCF_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertEqual(Path(vout).stat().st_size, 0)
        # missing input fails
        proc_m = self.run_rule(
            "vardict_filter_somatic",
            inputs={0: str(self.tmp / "missing_vardict.vcf")},
            outputs=[str(self.tmp / "miss_somatic.vcf")],
            env={"STUB_BCF_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)

    def test_vcf_norm_four_rules_expressions_records_and_guard(self):
        cases = [
            ("vcf_norm_HaplotypeCaller",
             "results/vcf/paired/mini/HaplotypeCaller.vcf",
             "results/vcf_norm/paired/mini/HaplotypeCaller.vcf",
             "QUAL >= 30", [10, 30]),
            ("vcf_norm_Mutect2",
             "results/vcf/paired/mini/Mutect2.vcf",
             "results/vcf_norm/paired/mini/Mutect2.vcf",
             'FILTER="PASS"', [10, 20]),
            ("vcf_norm_germline_strelkamanta",
             "results/vcf_germline/paired/mini/strelkamanta.vcf",
             "results/vcf_germline_norm/paired/mini/strelkamanta.vcf",
             'FILTER="PASS"', [10, 20]),
            ("vcf_norm_varscan2",
             "results/vcf/paired/mini/varscan2.vcf",
             "results/vcf_norm/paired/mini/varscan2.vcf",
             'FILTER="PASS"', [10, 20]),
        ]
        for rule, in_rel, out_rel, expr, expected in cases:
            with self.subTest(rule=rule):
                vin = self.make_file(
                    "out/%s/%s" % (self.genome, in_rel),
                    vcf_header() +
                    "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
                    "chr21\t20\t.\tC\tT\t10\tPASS\t.\n"
                    "chr21\t30\t.\tG\tA\t40\tLowQual\t.\n")
                vout = self.o(out_rel)
                log = self.tmp / (rule + ".bcf.jsonl")
                ref_snap = self.snapshot(self.staged_ref)
                proc = self.run_rule(
                    rule, inputs={0: str(vin), 1: str(self.staged_ref)},
                    outputs=[vout], env={"STUB_BCF_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                entries = self.read_jsonl(log)
                by_sub = {e["args"][0]: e["args"] for e in entries}
                self.assertEqual(set(by_sub), {"norm", "view"})
                norm_args = by_sub["norm"]
                self.assertEqual(norm_args[norm_args.index("-f") + 1],
                                 str(self.staged_ref))
                self.assertIn(str(vin), norm_args)
                self.assertIn("-Ou", norm_args)
                view_args = by_sub["view"]
                self.assertEqual(view_args[view_args.index("-i") + 1], expr)
                self.assertIn("-Ov", view_args)
                self.assertEqual(view_args[view_args.index("-o") + 1], vout)
                self.assertEqual(self.vcf_positions(vout), expected)
                self.assertEqual(self.snapshot(self.staged_ref), ref_snap)
                # rerun replaces stale output
                Path(vout).write_text("stale\n")
                proc2 = self.run_rule(
                    rule, inputs={0: str(vin), 1: str(self.staged_ref)},
                    outputs=[vout], env={"STUB_BCF_LOG": str(log)})
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertEqual(self.vcf_positions(vout), expected)
                # missing input fails in norm; view receives empty stream and
                # writes an empty file (never the stale VCF)
                Path(vout).write_text("stale\n")
                proc_m = self.run_rule(
                    rule,
                    inputs={0: str(self.tmp / "missing_in.vcf"),
                            1: str(self.staged_ref)},
                    outputs=[vout], env={"STUB_BCF_LOG": str(log)})
                self.assertNotEqual(proc_m.returncode, 0)
                text = Path(vout).read_text() if Path(vout).exists() else ""
                self.assertNotIn("#CHROM", text)
                self.assertNotIn("chr21\t10", text)
                # guard branch: empty output rejected with explicit error
                proc_e = self.run_rule(
                    rule, inputs={0: str(vin), 1: str(self.staged_ref)},
                    outputs=[vout],
                    env={"STUB_BCF_LOG": str(log), "STUB_EMPTY": "1"})
                self.assertNotEqual(proc_e.returncode, 0)
                self.assertIn("produced an empty or headerless VCF", proc_e.stderr)
                # guard branch: non-empty headerless output rejected
                proc_h = self.run_rule(
                    rule, inputs={0: str(vin), 1: str(self.staged_ref)},
                    outputs=[vout],
                    env={"STUB_BCF_LOG": str(log), "STUB_HEADERLESS": "1"})
                self.assertNotEqual(proc_h.returncode, 0)
                self.assertIn("produced an empty or headerless VCF", proc_h.stderr)
                self.assertNotIn("#CHROM",
                                 Path(vout).read_text() if Path(vout).exists()
                                 else "")


class VardictPipelineTests(HistoricalBase):
    """vardict-java | teststrandbias.R | var2vcf_* pipeline rules."""

    def setUp(self):
        super().setUp()
        for name in ("vardict-java", "teststrandbias.R", "testsomatic.R",
                     "var2vcf_valid.pl", "var2vcf_paired.pl"):
            self.write_stub(name, VARDICT_STUB)
        self.bam_t = self.make_file("in/mini-T.bam", "tumor-bam")
        self.bam_n = self.make_file("in/mini-NC.bam", "normal-bam")

    def test_unpaired_vardict_single_mode_arguments_and_guard(self):
        out = self.o("results/vcf/unpaired/mini/VarDict/mini.vardict.vcf")
        log = self.tmp / "vardict_single.jsonl"
        inputs = {"reference": str(self.staged_ref), "regions": str(self.bed),
                  "bam": str(self.bam_t)}
        proc = self.run_rule(
            "unpaired_vardict_single_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = self.read_jsonl(log)
        by_tool = {e["tool"]: e["args"] for e in entries}
        self.assertEqual(set(by_tool),
                         {"vardict-java", "teststrandbias.R",
                          "var2vcf_valid.pl"})
        self.assertEqual(by_tool["vardict-java"], [
            "-G", str(self.staged_ref), "-th", "2", "-c", "1", "-S", "2",
            "-E", "3", "-g", "4", "-N", "mini_T", "-b", str(self.bam_t),
            str(self.bed)])
        self.assertEqual(by_tool["teststrandbias.R"], [])
        self.assertEqual(by_tool["var2vcf_valid.pl"],
                         ["-A", "-N", "mini_T", "-E"])
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_T"])
            recs = list(vf)
            self.assertEqual([(r.chrom, r.pos, r.filter.keys()[0]) for r in recs],
                             [("chr21", 10, "PASS")])
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule(
            "unpaired_vardict_single_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual([r.pos for r in vf], [10])
        # missing input fails in vardict-java; redirect truncates stale
        Path(out).write_text("stale\n")
        proc_m = self.run_rule(
            "unpaired_vardict_single_mode",
            inputs=dict(inputs, bam=str(self.tmp / "missing.bam")),
            outputs=[out], env={"STUB_VARDICT_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertEqual(Path(out).stat().st_size, 0)
        # tool failure propagates through pipefail; output not stale
        Path(out).write_text("stale\n")
        proc_f = self.run_rule(
            "unpaired_vardict_single_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertEqual(Path(out).stat().st_size, 0)
        # guard branches: empty and headerless outputs fail closed
        proc_e = self.run_rule(
            "unpaired_vardict_single_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log), "STUB_VAR2VCF_EMPTY": "1"})
        self.assertNotEqual(proc_e.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_e.stderr)
        proc_h = self.run_rule(
            "unpaired_vardict_single_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log), "STUB_VAR2VCF_HEADERLESS": "1"})
        self.assertNotEqual(proc_h.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_h.stderr)
        self.assertNotIn("#CHROM", Path(out).read_text())

    def test_vardict_paired_mode_arguments_tumor_normal_and_guard(self):
        out = self.o("results/vcf/paired/mini/vardict_raw.vcf")
        log = self.tmp / "vardict_paired.jsonl"
        inputs = {"reference": str(self.staged_ref), "regions": str(self.bed),
                  "bam": str(self.bam_t), "normal": str(self.bam_n)}
        proc = self.run_rule(
            "vardict_paired_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = self.read_jsonl(log)
        by_tool = {e["tool"]: e["args"] for e in entries}
        self.assertEqual(set(by_tool),
                         {"vardict-java", "testsomatic.R",
                          "var2vcf_paired.pl"})
        self.assertEqual(by_tool["vardict-java"], [
            "-G", str(self.staged_ref), "-th", "2", "-c", "1", "-S", "2",
            "-E", "3", "-g", "4", "-f", "0.01", "-N", "mini_T|mini_NC",
            "-b", "%s|%s" % (self.bam_t, self.bam_n), str(self.bed)])
        self.assertEqual(by_tool["testsomatic.R"], [])
        self.assertEqual(by_tool["var2vcf_paired.pl"],
                         ["-N", "mini_T|mini_NC", "-f", "0.01"])
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_T", "mini_NC"])
            recs = list(vf)
            self.assertEqual([r.pos for r in recs], [10])
            self.assertEqual(str(recs[0].samples["mini_T"]["GT"]), "(0, 1)")
            self.assertEqual(recs[0].samples["mini_NC"]["GT"], (0, 0))
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule(
            "vardict_paired_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual([r.pos for r in vf], [10])
        # missing normal bam fails in vardict-java (paired requires both)
        Path(out).write_text("stale\n")
        proc_m = self.run_rule(
            "vardict_paired_mode",
            inputs=dict(inputs, normal=str(self.tmp / "missing_NC.bam")),
            outputs=[out], env={"STUB_VARDICT_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertEqual(Path(out).stat().st_size, 0)
        # teststrandbias failure propagates through pipefail
        Path(out).write_text("stale\n")
        proc_r = self.run_rule(
            "vardict_paired_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log),
                 "STUB_FAIL_TOOL": "testsomatic.R"})
        self.assertNotEqual(proc_r.returncode, 0)
        self.assertEqual(Path(out).stat().st_size, 0)
        # guard branches
        proc_e = self.run_rule(
            "vardict_paired_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log), "STUB_VAR2VCF_EMPTY": "1"})
        self.assertNotEqual(proc_e.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_e.stderr)
        proc_h = self.run_rule(
            "vardict_paired_mode", inputs=inputs, outputs=[out],
            env={"STUB_VARDICT_LOG": str(log), "STUB_VAR2VCF_HEADERLESS": "1"})
        self.assertNotEqual(proc_h.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_h.stderr)
        self.assertNotIn("#CHROM", Path(out).read_text())


class VarscanTests(HistoricalBase):
    """VarScan2 call/filter/merge/processSomatic rules."""

    def setUp(self):
        super().setUp()
        for name, body in (("samtools", SAMTOOLS_STUB),
                           ("varscan", VARSCAN_STUB),
                           ("bgzip", BGZIP_STUB),
                           ("tabix", TABIX_STUB),
                           ("bcftools", BCFTOOLS_HIST_STUB)):
            self.write_stub(name, body)
        self.bam_t = self.make_file("in/mini-T.bam", "tumor-bam")
        self.bam_n = self.make_file("in/mini-NC.bam", "normal-bam")

    def test_varscan2_call_paired_outputs_and_missing_input(self):
        normal = self.make_file("in/mini-NC.mp", "mpileup-NC\n")
        tumor = self.make_file("in/mini-T.mp", "mpileup-T\n")
        snp = self.o("results/vcf/paired/mini/varscan2.snp.vcf")
        indel = self.o("results/vcf/paired/mini/varscan2.indel.vcf")
        log = self.tmp / "varscan_call.jsonl"
        inputs = {"ref": str(self.staged_ref), "normal": str(normal),
                  "tumor": str(tumor), "regions": str(self.bed)}
        proc = self.run_rule("varscan2_call", inputs=inputs,
                             outputs=[snp, indel],
                             env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, [
            "somatic", str(normal), str(tumor),
            "--output-snp", snp, "--output-indel", indel,
            "--output-vcf", "1", "--strand-filter", "1"])
        self.assertEqual(self.vcf_positions(snp), [10])
        self.assertEqual(self.vcf_positions(indel), [25])
        self.assertIn("SS=3", Path(snp).read_text())
        # rerun replaces stale outputs
        Path(snp).write_text("stale\n"); Path(indel).write_text("stale\n")
        proc2 = self.run_rule("varscan2_call", inputs=inputs,
                              outputs=[snp, indel],
                              env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(snp), [10])
        self.assertEqual(self.vcf_positions(indel), [25])
        # missing normal mpileup fails in stub (fresh outputs absent)
        msnp = str(self.tmp / "miss_snp.vcf")
        mindel = str(self.tmp / "miss_indel.vcf")
        proc_m = self.run_rule(
            "varscan2_call",
            inputs=dict(inputs, normal=str(self.tmp / "missing-NC.mp")),
            outputs=[msnp, mindel], env={"STUB_VARSCAN_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertIn("missing input", proc_m.stderr)
        self.assertFalse(Path(msnp).exists() or Path(mindel).exists())
        # stub failure nonzero
        proc_f = self.run_rule(
            "varscan2_call", inputs=inputs,
            outputs=[str(self.tmp / "f_snp.vcf"),
                     str(self.tmp / "f_indel.vcf")],
            env={"STUB_VARSCAN_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)

    def test_varscan2_call_unpaired_snp_and_indel_stdout(self):
        cases = [
            ("varscan2_call_unpaired_snp", "mpileup2snp",
             "results/vcf/unpaired/mini/varscan/varscan2.snp.vcf", 10),
            ("varscan2_call_unpaired_indel", "mpileup2indel",
             "results/vcf/unpaired/mini/varscan/varscan2.indel.vcf", 25),
        ]
        for rule, sub, out_rel, pos in cases:
            with self.subTest(rule=rule):
                mp = self.make_file("in/mini-T.mp", "mpileup-T\n")
                out = self.o(out_rel)
                log = self.tmp / (rule + ".varscan.jsonl")
                inputs = {"tumor": str(mp)}
                proc = self.run_rule(
                    rule, inputs=inputs, outputs=[out],
                    env={"STUB_VARSCAN_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                args = self.read_jsonl(log)[-1]["args"]
                self.assertEqual(args, [sub, str(mp), "--output-vcf", "1"])
                self.assertEqual(self.vcf_positions(out), [pos])
                self.assertIn("SOMATIC", Path(out).read_text())
                # rerun replaces stale
                Path(out).write_text("stale\n")
                proc2 = self.run_rule(
                    rule, inputs=inputs, outputs=[out],
                    env={"STUB_VARSCAN_LOG": str(log)})
                self.assertEqual(proc2.returncode, 0, proc2.stderr)
                self.assertEqual(self.vcf_positions(out), [pos])
                # missing input fails; redirect truncates stale to empty
                Path(out).write_text("stale\n")
                proc_m = self.run_rule(
                    rule, inputs={"tumor": str(self.tmp / "missing.mp")},
                    outputs=[out], env={"STUB_VARSCAN_LOG": str(log)})
                self.assertNotEqual(proc_m.returncode, 0)
                self.assertEqual(Path(out).stat().st_size, 0)
                # stub failure: redirect truncates stale, rc nonzero
                Path(out).write_text("stale\n")
                proc_f = self.run_rule(
                    rule, inputs=inputs, outputs=[out],
                    env={"STUB_VARSCAN_LOG": str(log), "STUB_FAIL": "1"})
                self.assertNotEqual(proc_f.returncode, 0)
                self.assertEqual(Path(out).stat().st_size, 0)

    def test_varscan2_mpileup_paired_and_unpaired(self):
        # paired: normal then tumor separate mpileup files
        out_n = self.o("results/recal/paired/mini-NC.mp")
        out_t = self.o("results/recal/paired/mini-T.mp")
        log = self.tmp / "samtools_paired.jsonl"
        inputs = {"ref": str(self.staged_ref), "normal": str(self.bam_n),
                  "tumor": str(self.bam_t), "regions": str(self.bed)}
        ref_snap = self.snapshot(self.staged_ref)
        proc = self.run_rule("varscan2_mpileup", inputs=inputs,
                             outputs=[out_n, out_t],
                             env={"STUB_SAMTOOLS_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = self.read_jsonl(log)
        self.assertEqual(len(entries), 2)
        for entry, bam, out in ((entries[0], self.bam_n, out_n),
                                (entries[1], self.bam_t, out_t)):
            self.assertEqual(entry["args"], [
                "mpileup", "-q", "1", "-Q", "1", "-f", str(self.staged_ref),
                "-l", str(self.bed), str(bam)])
            text = Path(out).read_text()
            self.assertIn("chr21\t10\tA\t10\t....", text)
            self.assertIn("chr21\t20\tC\t8\t..", text)
        self.assertEqual(self.snapshot(self.staged_ref), ref_snap)
        # rerun replaces stale
        Path(out_n).write_text("stale\n"); Path(out_t).write_text("stale\n")
        proc2 = self.run_rule("varscan2_mpileup", inputs=inputs,
                              outputs=[out_n, out_t],
                              env={"STUB_SAMTOOLS_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("chr21\t10", Path(out_n).read_text())
        self.assertIn("chr21\t10", Path(out_t).read_text())
        # missing normal bam: first mpileup fails; out_n truncated to empty,
        # out_t not created (honest partial: no valid first output)
        Path(out_n).write_text("stale\n")
        Path(out_t).write_text("stale\n")
        proc_m = self.run_rule(
            "varscan2_mpileup",
            inputs=dict(inputs, normal=str(self.tmp / "missing.bam")),
            outputs=[out_n, out_t], env={"STUB_SAMTOOLS_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertEqual(Path(out_n).stat().st_size, 0)
        self.assertEqual(Path(out_t).read_text(), "stale\n")
        # stub failure nonzero
        proc_f = self.run_rule(
            "varscan2_mpileup", inputs=inputs,
            outputs=[str(self.tmp / "f_n.mp"), str(self.tmp / "f_t.mp")],
            env={"STUB_SAMTOOLS_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)

        # unpaired: single tumor mpileup
        uout = self.o("results/recal/unpaired/mini-T.mp")
        ulog = self.tmp / "samtools_unpaired.jsonl"
        uinputs = {"ref": str(self.staged_ref), "tumor": str(self.bam_t),
                   "regions": str(self.bed)}
        proc_u = self.run_rule("varscan2_mpileup_unpaired", inputs=uinputs,
                               outputs=[uout],
                               env={"STUB_SAMTOOLS_LOG": str(ulog)})
        self.assertEqual(proc_u.returncode, 0, proc_u.stderr)
        uargs = self.read_jsonl(ulog)[-1]["args"]
        self.assertEqual(uargs, [
            "mpileup", "-q", "1", "-Q", "1", "-f", str(self.staged_ref),
            "-l", str(self.bed), str(self.bam_t)])
        self.assertIn("chr21\t10\tA\t10", Path(uout).read_text())
        Path(uout).write_text("stale\n")
        proc_u2 = self.run_rule("varscan2_mpileup_unpaired", inputs=uinputs,
                                outputs=[uout],
                                env={"STUB_SAMTOOLS_LOG": str(ulog)})
        self.assertEqual(proc_u2.returncode, 0, proc_u2.stderr)
        self.assertIn("chr21\t10", Path(uout).read_text())
        Path(uout).write_text("stale\n")
        proc_um = self.run_rule(
            "varscan2_mpileup_unpaired",
            inputs=dict(uinputs, tumor=str(self.tmp / "missing.bam")),
            outputs=[uout], env={"STUB_SAMTOOLS_LOG": str(ulog)})
        self.assertNotEqual(proc_um.returncode, 0)
        self.assertEqual(Path(uout).stat().st_size, 0)

    def test_varscan2_processSomatic_classifies_snp_and_indel(self):
        base_in = "out/%s/results/vcf/paired/mini" % self.genome
        snp = self.make_file(
            base_in + "/varscan2.snp.vcf",
            vcf_header() +
            "chr21\t10\t.\tA\tG\t.\tPASS\tSOMATIC;SS=3;DP=20\n"
            "chr21\t20\t.\tC\tT\t.\tPASS\tSOMATIC;SS=2;DP=5\n"
            "chr21\t30\t.\tG\tA\t.\tPASS\tSOMATIC;SS=1;DP=20\n")
        indel = self.make_file(
            base_in + "/varscan2.indel.vcf",
            vcf_header() +
            "chr21\t25\t.\tATG\tA\t.\tPASS\tSOMATIC;SS=3;DP=18\n"
            "chr21\t35\t.\tC\tCT\t.\tPASS\tSOMATIC;SS=2;DP=8\n"
            "chr21\t45\t.\tGT\tG\t.\tPASS\tSOMATIC;SS=1;DP=4\n")
        snp_snap, indel_snap = snp.read_bytes(), indel.read_bytes()
        log = self.tmp / "varscan_proc.jsonl"
        proc = self.run_rule("varscan2_processSomatic",
                             inputs={0: str(snp), 1: str(indel)},
                             outputs=[], env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args_log = [e["args"] for e in self.read_jsonl(log)]
        self.assertEqual(args_log, [["processSomatic", str(snp)],
                                    ["processSomatic", str(indel)]])
        expected = {
            "varscan2.snp.Somatic.vcf": [10],
            "varscan2.snp.Somatic.hc.vcf": [10],
            "varscan2.snp.LOH.vcf": [20],
            "varscan2.snp.LOH.hc.vcf": [],
            "varscan2.snp.Germline.vcf": [30],
            "varscan2.snp.Germline.hc.vcf": [30],
            "varscan2.indel.Somatic.vcf": [25],
            "varscan2.indel.Somatic.hc.vcf": [25],
            "varscan2.indel.LOH.vcf": [35],
            "varscan2.indel.LOH.hc.vcf": [],
            "varscan2.indel.Germline.vcf": [45],
            "varscan2.indel.Germline.hc.vcf": [],
        }
        out_dir = self.out / self.genome / "results/vcf/paired/mini"
        for fname, positions in expected.items():
            p = out_dir / fname
            self.assertTrue(p.exists(), p)
            text = p.read_text()
            self.assertIn("#CHROM", text)
            found = [int(l.split("\t")[1]) for l in text.splitlines()
                     if l and not l.startswith("#")]
            self.assertEqual(found, positions, fname)
        self.assertEqual(snp.read_bytes(), snp_snap)
        self.assertEqual(indel.read_bytes(), indel_snap)
        # rerun replaces a stale derived output
        stale_target = out_dir / "varscan2.snp.Somatic.vcf"
        stale_target.write_text("stale\n")
        proc2 = self.run_rule("varscan2_processSomatic",
                              inputs={0: str(snp), 1: str(indel)},
                              outputs=[], env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertIn("#CHROM", stale_target.read_text())
        self.assertNotIn("stale", stale_target.read_text())
        # failure on second input: first succeeds, second fails nonzero
        # (honest partial: second derived set is absent)
        f_snp = self.make_file("in/fail_snp.vcf", snp.read_text())
        f_indel = self.make_file("in/fail_indel.vcf", indel.read_text())
        log_f = self.tmp / "varscan_proc_fail.jsonl"
        shell_f = self.render("varscan2_processSomatic",
                              inputs={0: str(f_snp), 1: str(f_indel)},
                              outputs=[])
        self.assertIsNotNone(shell_f)
        # inject failure only for the second invocation via a variant stub
        (self.stub / "varscan").write_text(
            VARSCAN_STUB.replace(
                'sub = args[0] if args else ""\n',
                'sub = args[0] if args else ""\n'
                'if sub == "processSomatic" and len(args) > 1 and '
                '"indel" in args[1]:\n'
                '    sys.stderr.write("varscan processSomatic forced '
                'second failure\\n"); sys.exit(1)\n'))
        proc_pf = rule_harness.run_shell(
            shell_f, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_VARSCAN_LOG": str(log_f)})
        self.assertNotEqual(proc_pf.returncode, 0)
        self.assertTrue((self.tmp / "in/fail_snp.Somatic.vcf").exists())
        self.assertFalse((self.tmp / "in/fail_indel.Somatic.vcf").exists())
        # restore baseline stub for other tests in this class
        self.write_stub("varscan", VARSCAN_STUB)

    def test_varscan2_som_filter_removes_indel_positions(self):
        snp = self.make_file(
            "in/varscan2.snp.Somatic.hc.vcf",
            vcf_header() +
            "chr21\t10\t.\tA\tG\t.\tPASS\tSOMATIC;SS=3;DP=20\n"
            "chr21\t20\t.\tC\tT\t.\tPASS\tSOMATIC;SS=3;DP=20\n")
        indel = self.make_file(
            "in/varscan2.indel.Somatic.hc.vcf",
            vcf_header() +
            "chr21\t20\t.\tATG\tA\t.\tPASS\tSOMATIC;SS=3;DP=20\n"
            "chr21\t30\t.\tG\tGA\t.\tPASS\tSOMATIC;SS=3;DP=20\n")
        out = self.o("results/vcf/paired/mini/varscan2.snp.Somatic.hc.filter.vcf")
        log = self.tmp / "varscan_somfilter.jsonl"
        inputs = {"indel": str(indel), "snp_som_hc": str(snp)}
        proc = self.run_rule("varscan2_som_filter", inputs=inputs,
                             outputs=[out],
                             env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertEqual(args, [
            "somaticFilter", str(snp), "--indel-file", str(indel),
            "--output-file", out])
        self.assertEqual(self.vcf_positions(out), [10])
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("varscan2_som_filter", inputs=inputs,
                              outputs=[out], env={"STUB_VARSCAN_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(out), [10])
        # missing indel fails in stub; fresh output absent
        miss = str(self.tmp / "miss_somfilter.vcf")
        proc_m = self.run_rule(
            "varscan2_som_filter",
            inputs={"indel": str(self.tmp / "missing_indel.vcf"),
                    "snp_som_hc": str(snp)},
            outputs=[miss], env={"STUB_VARSCAN_LOG": str(log)})
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertIn("missing input", proc_m.stderr)
        self.assertFalse(Path(miss).exists())
        # stub failure nonzero
        proc_f = self.run_rule(
            "varscan2_som_filter", inputs=inputs,
            outputs=[str(self.tmp / "fail_somfilter.vcf")],
            env={"STUB_VARSCAN_LOG": str(log), "STUB_FAIL": "1"})
        self.assertNotEqual(proc_f.returncode, 0)

    def test_varscan2_merge_somatic_gz_tabix_concat_sort(self):
        base = "out/%s/results/vcf/paired/mini" % self.genome
        snp = self.make_file(
            base + "/varscan2.snp.Somatic.hc.filter.vcf",
            vcf_header() + "chr21\t10\t.\tA\tG\t.\tPASS\tSOMATIC;SS=3;DP=20\n")
        indel = self.make_file(
            base + "/varscan2.indel.Somatic.hc.vcf",
            vcf_header() + "chr21\t25\t.\tATG\tA\t.\tPASS\tSOMATIC;SS=3;DP=18\n")
        snp_bytes, indel_bytes = snp.read_bytes(), indel.read_bytes()
        # stale gz/tbi files must be cleared by the shell (bgzip stub refuses
        # overwrite without -f), so success proves the rm -f guard.
        Path(str(snp) + ".gz").write_bytes(b"stale-gz")
        Path(str(snp) + ".gz.tbi").write_bytes(b"stale-tbi")
        Path(str(indel) + ".gz").write_bytes(b"stale-gz")
        Path(str(indel) + ".gz.tbi").write_bytes(b"stale-tbi")
        out = self.o("results/vcf/paired/mini/varscan2.vcf")
        blog = self.tmp / "merge_bcf.jsonl"
        bglog = self.tmp / "merge_bgzip.jsonl"
        tlog = self.tmp / "merge_tabix.jsonl"
        inputs = {"snp": str(snp), "indel": str(indel)}
        env = {"STUB_BCF_LOG": str(blog), "STUB_BGZIP_LOG": str(bglog),
               "STUB_TABIX_LOG": str(tlog)}
        proc = self.run_rule("varscan2_merge_somatic", inputs=inputs,
                             outputs=[out], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        # inputs preserved by bgzip -k
        self.assertEqual(snp.read_bytes(), snp_bytes)
        self.assertEqual(indel.read_bytes(), indel_bytes)
        for src, raw in ((snp, snp_bytes), (indel, indel_bytes)):
            gz = Path(str(src) + ".gz")
            self.assertTrue(gz.exists())
            self.assertEqual(gzip.decompress(gz.read_bytes()), raw)
            self.assertTrue(Path(str(src) + ".gz.tbi").exists())
        bg_args = [e["args"] for e in self.read_jsonl(bglog)]
        self.assertEqual(bg_args, [["-k", str(snp)], ["-k", str(indel)]])
        t_args = [e["args"] for e in self.read_jsonl(tlog)]
        self.assertEqual(t_args, [["-p", "vcf", str(snp) + ".gz"],
                                  ["-p", "vcf", str(indel) + ".gz"]])
        bcf_entries = self.read_jsonl(blog)
        by_sub = {e["args"][0]: e["args"] for e in bcf_entries}
        self.assertEqual(set(by_sub), {"concat", "sort", "view"})
        self.assertEqual(by_sub["concat"],
                         ["concat", "-a", str(snp) + ".gz", str(indel) + ".gz"])
        self.assertEqual(by_sub["sort"], ["sort", "-Ou"])
        self.assertEqual(by_sub["view"], ["view", "-o", out])
        self.assertEqual(self.vcf_positions(out), [10, 25])
        self.assertEqual(Path(out).read_text().count("#CHROM"), 1)
        # rerun (stale gz/tbi present) succeeds and replaces output
        Path(str(snp) + ".gz").write_bytes(b"stale-gz")
        Path(str(indel) + ".gz").write_bytes(b"stale-gz")
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("varscan2_merge_somatic", inputs=inputs,
                              outputs=[out], env=env)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(self.vcf_positions(out), [10, 25])
        self.assertNotIn("stale", Path(out).read_text())
        # failure in concat propagates through pipefail; no valid output
        Path(out).write_text("stale\n")
        proc_f = self.run_rule(
            "varscan2_merge_somatic", inputs=inputs, outputs=[out],
            env=dict(env, STUB_FAIL_SUB="concat"))
        self.assertNotEqual(proc_f.returncode, 0)
        text = Path(out).read_text() if Path(out).exists() else ""
        self.assertNotIn("#CHROM", text)
        # guard branches: empty and headerless final VCF rejected
        proc_e = self.run_rule(
            "varscan2_merge_somatic", inputs=inputs, outputs=[out],
            env=dict(env, STUB_EMPTY="1"))
        self.assertNotEqual(proc_e.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_e.stderr)
        proc_h = self.run_rule(
            "varscan2_merge_somatic", inputs=inputs, outputs=[out],
            env=dict(env, STUB_HEADERLESS="1"))
        self.assertNotEqual(proc_h.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_h.stderr)
        # missing input: bgzip fails because VCF absent; nonzero, no output
        snp.unlink()
        proc_m = self.run_rule(
            "varscan2_merge_somatic", inputs=inputs,
            outputs=[str(self.tmp / "miss_merge.vcf")], env=env)
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse((self.tmp / "miss_merge.vcf").exists())

    def test_varscan2_merge_unpaired_concat_reheader_sample_name(self):
        base = "out/%s/results/vcf/unpaired/mini/varscan" % self.genome
        hdr = vcf_header(samples=["Sample1"])
        snp = self.make_file(
            base + "/varscan2.snp.vcf",
            hdr + "chr21\t10\t.\tA\tG\t50\tPASS\tSOMATIC;SS=3;DP=20\tGT\t0/1\n")
        indel = self.make_file(
            base + "/varscan2.indel.vcf",
            hdr + "chr21\t25\t.\tATG\tA\t50\tPASS\tSOMATIC;SS=3;DP=18\tGT\t0/1\n")
        out = self.o("results/vcf/unpaired/mini/varscan2.vcf")
        sample_txt = self.o("results/vcf/unpaired/mini/varscan/sample_name.txt")
        Path(str(snp) + ".gz").write_bytes(b"stale-gz")
        Path(str(snp) + ".gz.tbi").write_bytes(b"stale-tbi")
        blog = self.tmp / "unpaired_bcf.jsonl"
        env = {"STUB_BCF_LOG": str(blog)}
        inputs = {"snp": str(snp), "indel": str(indel)}
        proc = self.run_rule("varscan2_merge_unpaired", inputs=inputs,
                             outputs=[out, sample_txt], env=env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(sample_txt).read_bytes(), b"Sample1\tmini_T\n")
        entries = self.read_jsonl(blog)
        by_sub = {e["args"][0]: e["args"] for e in entries}
        self.assertEqual(set(by_sub), {"concat", "view", "reheader"})
        self.assertEqual(by_sub["concat"],
                         ["concat", "-a", str(snp) + ".gz", str(indel) + ".gz"])
        self.assertEqual(by_sub["view"], ["view"])
        self.assertEqual(by_sub["reheader"],
                         ["reheader", "-s", sample_txt, "-o", out])
        text = Path(out).read_text()
        self.assertEqual(text.count("#CHROM"), 1)
        chrom_header = [l for l in text.splitlines() if l.startswith("#CHROM")][0]
        self.assertTrue(chrom_header.endswith("\tmini_T"),
                        "reheader must rename Sample1 to mini_T: %r" % chrom_header)
        self.assertNotIn("Sample1", chrom_header)
        self.assertEqual(self.vcf_positions(out), [10, 25])
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_T"])
        # rerun replaces stale sample_name/output and stale gz
        Path(sample_txt).write_text("stale\n")
        Path(out).write_text("stale\n")
        proc2 = self.run_rule("varscan2_merge_unpaired", inputs=inputs,
                              outputs=[out, sample_txt], env=env)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(Path(sample_txt).read_bytes(), b"Sample1\tmini_T\n")
        self.assertEqual(self.vcf_positions(out), [10, 25])
        # reheader failure propagates; no fresh valid output
        Path(out).write_text("stale\n")
        proc_f = self.run_rule(
            "varscan2_merge_unpaired", inputs=inputs, outputs=[out, sample_txt],
            env=dict(env, STUB_FAIL_SUB="reheader"))
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertNotIn("#CHROM", Path(out).read_text())
        # guard branches
        proc_e = self.run_rule(
            "varscan2_merge_unpaired", inputs=inputs, outputs=[out, sample_txt],
            env=dict(env, STUB_EMPTY="1"))
        self.assertNotEqual(proc_e.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_e.stderr)
        proc_h = self.run_rule(
            "varscan2_merge_unpaired", inputs=inputs, outputs=[out, sample_txt],
            env=dict(env, STUB_HEADERLESS="1"))
        self.assertNotEqual(proc_h.returncode, 0)
        self.assertIn("produced an empty or headerless VCF", proc_h.stderr)
        # missing indel input: bgzip fails; nonzero, fresh outputs absent
        indel.unlink()
        f_out = str(self.tmp / "miss_unpaired_merge.vcf")
        f_samp = str(self.tmp / "miss_unpaired_sample.txt")
        proc_m = self.run_rule(
            "varscan2_merge_unpaired", inputs=inputs, outputs=[f_out, f_samp],
            env=env)
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(f_out).exists())
        # honest partial: sample_name.txt is emitted before bgzip/tabix;
        # it is the fresh deterministic mapping, not a stale/VCF output
        self.assertEqual(Path(f_samp).read_bytes(), b"Sample1\tmini_T\n")


class MergeCallerVcfTests(HistoricalBase):
    """merge_paired_vcf / merge_unpaired_vcf through the real
    scripts/smk.py + scripts/merge_caller_vcfs.py with pysam fixtures."""

    def _write_input_vcf(self, rel, samples, records):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        header = pysam.VariantHeader()
        header.add_line("##contig=<ID=chr21,length=900>")
        header.add_line('##FILTER=<ID=PASS,Description="All filters passed">')
        header.add_line('##FILTER=<ID=LowQual,Description="Low quality">')
        header.add_line('##INFO=<ID=STATUS,Number=1,Type=String,'
                        'Description="Status">')
        header.add_line('##INFO=<ID=SSF,Number=1,Type=Float,'
                        'Description="SSF">')
        header.formats.add("GT", 1, "String", "Genotype")
        header.formats.add("AD", "R", "Integer", "Allelic depths")
        header.formats.add("DP", 1, "Integer", "Depth")
        for s in samples:
            header.add_sample(s)
        with pysam.VariantFile(str(p), "w", header=header) as vf:
            for r in records:
                rec = vf.new_record(
                    contig="chr21", start=r["pos"] - 1, stop=r["pos"],
                    alleles=(r["ref"], r["alt"]),
                    qual=r.get("qual", 50), filter=r.get("filter", "PASS"))
                rec.id = "."
                for k, v in r.get("info", {}).items():
                    rec.info[k] = v
                for s in samples:
                    sd = r["samples"][s]
                    if "GT" in sd:
                        rec.samples[s]["GT"] = sd["GT"]
                    if "AD" in sd:
                        rec.samples[s]["AD"] = sd["AD"]
                    if "DP" in sd:
                        rec.samples[s]["DP"] = sd["DP"]
                vf.write(rec)
        return p

    def test_merge_paired_vcf_uses_explicit_samples_and_merges_counts(self):
        mut = self._write_input_vcf(
            "out/%s/results/vcf_norm/paired/mini/Mutect2.vcf" % self.genome,
            ["mini_T", "mini_NC"],
            [{"pos": 10, "ref": "A", "alt": "G", "qual": 50,
              "samples": {
                  "mini_T": {"GT": (0, 1), "AD": (5, 5), "DP": 10},
                  "mini_NC": {"GT": (0, 0), "AD": (10, 0), "DP": 10}}}])
        vard = self._write_input_vcf(
            "out/%s/results/vcf_norm/paired/mini/VarDict.vcf" % self.genome,
            ["mini_NC", "mini_T"],
            [{"pos": 10, "ref": "A", "alt": "G", "qual": 40,
              "info": {"STATUS": "StrongSomatic", "SSF": 0.01},
              "samples": {
                  "mini_NC": {"GT": (0, 0), "AD": (9, 1), "DP": 10},
                  "mini_T": {"GT": (0, 1), "AD": (4, 6), "DP": 10}}},
             {"pos": 20, "ref": "C", "alt": "T", "qual": 30,
              "info": {"STATUS": "LikelySomatic", "SSF": 0.02},
              "samples": {
                  "mini_NC": {"GT": (0, 0), "AD": (10, 0), "DP": 10},
                  "mini_T": {"GT": (0, 1), "AD": (7, 3), "DP": 10}}}])
        out = self.o("results/vcf_norm/paired/mini/merge/mini.vcf")
        shell = self.render("merge_paired_vcf",
                            inputs=[str(mut), str(vard)], outputs=[out])
        self.assertIn("--param normal_sample mini_NC", shell)
        self.assertIn("--param tumor_sample mini_T", shell)
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(Path(out).exists() and Path(out).stat().st_size > 0)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_NC", "mini_T"])
            recs = list(vf)
        self.assertEqual([r.pos for r in recs], [10, 20])
        r10, r20 = recs
        self.assertEqual(tuple(sorted(r10.info["CALLERS"])),
                         ("Mutect2", "VarDict"))
        self.assertEqual(r10.info["NCALLERS"], 2)
        self.assertEqual(r10.info["TDP"], 10)
        self.assertAlmostEqual(r10.info["TVAF"], 0.6, places=6)
        self.assertEqual(r10.info["NDP"], 10)
        self.assertAlmostEqual(r10.info["NVAF"], 0.1, places=6)
        self.assertEqual(r10.samples["mini_T"]["AD"], (4, 6))
        self.assertEqual(r10.samples["mini_T"]["AD_ALT"], 6)
        self.assertEqual(r10.samples["mini_T"]["DP"], 10)
        self.assertEqual(r10.info["CONSENSUS_PASS"], "true")
        self.assertIn("Mutect2:PASS", r10.info["CALLER_FILTERS"])
        self.assertIn("VarDict:PASS", r10.info["CALLER_FILTERS"])
        self.assertEqual(tuple(r20.info["CALLERS"]), ("VarDict",))
        self.assertEqual(r20.info["NCALLERS"], 1)
        self.assertAlmostEqual(r20.info["TVAF"], 0.3, places=6)
        self.assertEqual(r20.info["NORMAL_SAMPLE"], "mini_NC")
        self.assertEqual(r20.info["TUMOR_SAMPLE"], "mini_T")
        # rerun replaces stale output; script also unlinks stale on failure
        Path(out).write_text("stale\n")
        proc2 = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual([r.pos for r in vf], [10, 20])
        # failure: missing input VCF -> nonzero and stale output cleared
        Path(out).write_text("stale\n")
        shell_m = self.render(
            "merge_paired_vcf",
            inputs=[str(self.tmp / "missing.vcf"), str(vard)], outputs=[out])
        proc_m = rule_harness.run_shell(shell_m, cwd=ROOT,
                                        stub_bin=self.stub)
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(out).exists(),
                         "stale merged VCF must be removed on failure")

    def test_merge_unpaired_vcf_single_sample_and_rejects_paired(self):
        hc = self._write_input_vcf(
            "out/%s/results/vcf/unpaired/mini/HaplotypeCaller.vcf" % self.genome,
            ["mini_T"],
            [{"pos": 10, "ref": "A", "alt": "G", "qual": 50,
              "samples": {"mini_T": {"GT": (0, 1), "AD": (6, 4), "DP": 10}}}])
        fb = self._write_input_vcf(
            "out/%s/results/vcf/unpaired/mini/freebayes.vcf" % self.genome,
            ["mini_T"],
            [{"pos": 10, "ref": "A", "alt": "G", "qual": 45,
              "samples": {"mini_T": {"GT": (0, 1), "AD": (7, 3), "DP": 10}}},
             {"pos": 20, "ref": "C", "alt": "T", "qual": 40,
              "samples": {"mini_T": {"GT": (0, 1), "AD": (8, 2), "DP": 10}}}])
        out = self.o("results/vcf/unpaired/mini/merge/mini.vcf")
        shell = self.render("merge_unpaired_vcf",
                            inputs=[str(hc), str(fb)], outputs=[out])
        self.assertIn("--param tumor_sample mini_T", shell)
        self.assertNotIn("--param normal_sample", shell)
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_T"])
            recs = list(vf)
        self.assertEqual([r.pos for r in recs], [10, 20])
        r10, r20 = recs
        self.assertEqual(tuple(sorted(r10.info["CALLERS"])),
                         ("HaplotypeCaller", "freebayes"))
        self.assertEqual(r10.info["NCALLERS"], 2)
        self.assertEqual(r10.info["TDP"], 10)
        self.assertAlmostEqual(r10.info["TVAF"], 0.4, places=6)
        self.assertEqual(r10.info["NORMAL_SAMPLE"], ".")
        self.assertEqual(r10.samples["mini_T"]["AD"], (6, 4))
        self.assertNotIn("NDP", r10.info.keys())
        self.assertEqual(tuple(r20.info["CALLERS"]), ("freebayes",))
        self.assertAlmostEqual(r20.info["TVAF"], 0.2, places=6)
        # rerun replaces stale
        Path(out).write_text("stale\n")
        proc2 = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual([r.pos for r in vf], [10, 20])
        # failure: paired two-sample VCF is rejected for tumor-only merge
        paired = self._write_input_vcf(
            "in/paired_for_unpaired.vcf", ["mini_T", "mini_NC"],
            [{"pos": 10, "ref": "A", "alt": "G", "qual": 50,
              "samples": {
                  "mini_T": {"GT": (0, 1), "AD": (5, 5), "DP": 10},
                  "mini_NC": {"GT": (0, 0), "AD": (10, 0), "DP": 10}}}])
        Path(out).write_text("stale\n")
        shell_bad = self.render(
            "merge_unpaired_vcf",
            inputs=[str(paired), str(fb)], outputs=[out])
        proc_bad = rule_harness.run_shell(shell_bad, cwd=ROOT,
                                          stub_bin=self.stub)
        self.assertNotEqual(proc_bad.returncode, 0)
        self.assertIn("tumor-only merge expects a single sample column",
                      proc_bad.stderr)
        self.assertFalse(Path(out).exists(),
                         "stale merged VCF must be removed on failure")
        # failure: missing input VCF -> nonzero, stale cleared
        Path(out).write_text("stale\n")
        shell_m = self.render(
            "merge_unpaired_vcf",
            inputs=[str(self.tmp / "missing.vcf"), str(fb)], outputs=[out])
        proc_m = rule_harness.run_shell(shell_m, cwd=ROOT,
                                        stub_bin=self.stub)
        self.assertNotEqual(proc_m.returncode, 0)
        self.assertFalse(Path(out).exists())


class HistoricalAuditContractTests(HistoricalBase):
    """Static contract: the 47 names in the audit doc match this suite and
    the current workflow rules."""

    def test_historical_list_matches_audit_doc_and_workflow_rules(self):
        audit = (ROOT / "docs/gated_branch_audit.md").read_text()
        section = audit.split(
            "**test_historical_wes_rules** (47):", 1)[1]
        section = section.split("\n\n", 1)[0]
        doc_names = re.findall(r"`([A-Za-z0-9_]+)`", section)
        self.assertEqual(len(doc_names), 47)
        self.assertEqual(set(doc_names), set(HISTORICAL_47))
        self.assertEqual(len(set(HISTORICAL_47)), 47)
        rules = self.rules
        for name in HISTORICAL_47:
            self.assertIn(name, rules, "missing rule in workflow: " + name)
            self.assertIn("when =", rules[name]["block"],
                          "historical rule lacks when gate: " + name)
        src = Path(__file__).read_text()
        for name in HISTORICAL_47:
            self.assertIn('"%s"' % name, src,
                          "suite lacks explicit reference to " + name)


class MutationSensitivityTests(HistoricalBase):
    """Mutation-style checks proving assertions fail if shell logic changes."""

    def test_mutating_lofreq_rm_f_guard_leaves_stale_output(self):
        self.write_stub("lofreq", LOFREQ_STUB)
        bam = self.make_file("in/mini-T.bam", "bam")
        out = self.o("results/vcf/unpaired/mini/Lofreq/mini.lofreq.vcf")
        inputs = {"reference": str(self.staged_ref), "regions": str(self.bed),
                  "Tum": str(bam)}
        rules = copy.deepcopy(self.rules)
        src = rules["lofreq_somatic_unpaired"]["shell"]
        mutant = src.replace("rm -f {output[0]} && ", "")
        self.assertNotEqual(src, mutant)
        rules["lofreq_somatic_unpaired"]["shell"] = mutant
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text("stale\n")
        proc = self.run_rule("lofreq_somatic_unpaired", inputs=inputs,
                             outputs=[out], rules=rules)
        self.assertNotEqual(proc.returncode, 0,
                            "mutant without rm -f should trip the overwrite guard")
        self.assertEqual(Path(out).read_text(), "stale\n",
                         "mutant leaves the stale output in place")
        proc_ok = self.run_rule("lofreq_somatic_unpaired", inputs=inputs,
                                outputs=[out])
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        self.assertIn("#CHROM", Path(out).read_text())

    def test_mutating_vcf_norm_expression_changes_numeric_result(self):
        self.write_stub("bcftools", BCFTOOLS_HIST_STUB)
        vin = self.make_file(
            "out/%s/results/vcf/paired/mini/Mutect2.vcf" % self.genome,
            vcf_header() +
            "chr21\t10\t.\tA\tG\t50\tPASS\t.\n"
            "chr21\t20\t.\tC\tT\t10\tPASS\t.\n"
            "chr21\t30\t.\tG\tA\t40\tLowQual\t.\n")
        vout = self.o("results/vcf_norm/paired/mini/Mutect2.vcf")
        inputs = {0: str(vin), 1: str(self.staged_ref)}
        rules = copy.deepcopy(self.rules)
        src = rules["vcf_norm_Mutect2"]["shell"]
        mutant = src.replace('\'FILTER="PASS"\'', "'QUAL >= 30'")
        self.assertNotEqual(src, mutant)
        rules["vcf_norm_Mutect2"]["shell"] = mutant
        log = self.tmp / "mut_norm.jsonl"
        proc = self.run_rule("vcf_norm_Mutect2", inputs=inputs, outputs=[vout],
                             env={"STUB_BCF_LOG": str(log)}, rules=rules)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.vcf_positions(vout), [10, 30],
                         "mutant expression keeps LowQual pos30")
        proc_ok = self.run_rule("vcf_norm_Mutect2", inputs=inputs,
                                outputs=[vout], env={"STUB_BCF_LOG": str(log)})
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        self.assertEqual(self.vcf_positions(vout), [10, 20])

    def test_mutating_vardict_paired_sample_order_is_detected(self):
        for name in ("vardict-java", "testsomatic.R", "var2vcf_paired.pl"):
            self.write_stub(name, VARDICT_STUB)
        bam_t = self.make_file("in/mini-T.bam", "T")
        bam_n = self.make_file("in/mini-NC.bam", "N")
        out = self.o("results/vcf/paired/mini/vardict_raw.vcf")
        inputs = {"reference": str(self.staged_ref), "regions": str(self.bed),
                  "bam": str(bam_t), "normal": str(bam_n)}
        rules = copy.deepcopy(self.rules)
        src = rules["vardict_paired_mode"]["shell"]
        mutant = src.replace("-N '{pair_id}_T|{pair_id}_NC'",
                             "-N '{pair_id}_NC|{pair_id}_T'")
        self.assertNotEqual(src, mutant)
        rules["vardict_paired_mode"]["shell"] = mutant
        log = self.tmp / "mut_vardict.jsonl"
        proc = self.run_rule("vardict_paired_mode", inputs=inputs,
                             outputs=[out],
                             env={"STUB_VARDICT_LOG": str(log)}, rules=rules)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        var2vcf_args = [e["args"] for e in self.read_jsonl(log)
                        if e["tool"] == "var2vcf_paired.pl"][-1]
        self.assertEqual(var2vcf_args[var2vcf_args.index("-N") + 1],
                         "mini_NC|mini_T")
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_NC", "mini_T"])
        proc_ok = self.run_rule("vardict_paired_mode", inputs=inputs,
                                outputs=[out],
                                env={"STUB_VARDICT_LOG": str(log)})
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_T", "mini_NC"])

    def test_mutating_fastp_flag_and_m2_contam_matched_detected(self):
        self.write_stub("fastp", FASTP_STUB)
        self.write_stub("gatk", GATK_STUB)
        r1 = self.make_file("in/NC_R1.fq.gz", "r1")
        r2 = self.make_file("in/NC_R2.fq.gz", "r2")
        outs = [str(self.tmp / ("fastp%d" % i)) for i in range(4)]
        rules = copy.deepcopy(self.rules)
        src = rules["fastp_normal_sample"]["shell"]
        mutant = src.replace(" -Q", "")
        self.assertNotEqual(src, mutant)
        rules["fastp_normal_sample"]["shell"] = mutant
        log = self.tmp / "mut_fastp.jsonl"
        proc = self.run_rule("fastp_normal_sample",
                             inputs={"R1": str(r1), "R2": str(r2)},
                             outputs=outs, env={"STUB_FASTP_LOG": str(log)},
                             rules=rules)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.read_jsonl(log)[-1]["args"]
        self.assertNotIn("-Q", args)
        self.assertNotEqual(args, ["--thread", "2", "-i", str(r1), "-I",
                                   str(r2), "-w", "8", "-Q", "-c", "-L",
                                   "-h", outs[2], "-j", outs[3],
                                   "-o", outs[0], "-O", outs[1]])
        # M2_contam matched mutation: point -matched at the tumor table
        t = self.make_file("in/mini-T_pileupsummaries.table", "T\n")
        nc = self.make_file("in/mini-NC_pileupsummaries.table", "NC\n")
        seg = str(self.tmp / "m_seg")
        ctam = str(self.tmp / "m_ctam")
        rules2 = copy.deepcopy(self.rules)
        src2 = rules2["M2_contam"]["shell"]
        mutant2 = src2.replace("-matched {input.NC}", "-matched {input.T}")
        self.assertNotEqual(src2, mutant2)
        rules2["M2_contam"]["shell"] = mutant2
        glog = self.tmp / "mut_gatk.jsonl"
        proc2 = self.run_rule("M2_contam", inputs={"T": str(t), "NC": str(nc)},
                              outputs=[seg, ctam],
                              env={"STUB_GATK_LOG": str(glog)}, rules=rules2)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        args2 = self.read_jsonl(glog)[-1]["args"]
        self.assertEqual(args2[args2.index("-matched") + 1], str(t))
        self.assertNotEqual(args2[args2.index("-matched") + 1], str(nc),
                            "normal matched argument assertion detects swap")


if __name__ == "__main__":
    unittest.main()
