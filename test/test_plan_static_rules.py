#!/usr/bin/env python3
"""Executed offline tests for the 21 rules formerly listed as plan+static.

Each test renders the real rule shell, runs it through rule_harness (so it
appears in the CLINDET_EXEC_LOG trace) with deterministic fixtures and
per-test stubbed external tools, and asserts arguments, output content,
rerun/stale behaviour and failure paths (missing input, tool failure,
empty/headerless output guards). No repo fixtures or real HOME are written.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402


GATK_STUB = r'''#!/usr/bin/env python3
import json, os, re, sys
args = sys.argv[1:]
tool = args[0] if args else ""
opt = os.environ.get("_JAVA_OPTIONS", "")
m = re.search(r"-Djava\.io\.tmpdir=([^\s]+)", opt)
java_dir = m.group(1) if m else None
rec = {"tool": "gatk", "args": args, "java_dir": java_dir,
       "java_dir_exists": bool(java_dir and os.path.isdir(java_dir))}
if java_dir and os.path.isdir(java_dir):
    open(os.path.join(java_dir, "scratch.tmp"), "w").write("scratch\n")
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("gatk forced failure\n"); sys.exit(1)
if tool == "CalculateContamination":
    def val(flag):
        return args[args.index(flag) + 1] if flag in args else None
    tumor, normal = val("-I"), val("-matched")
    seg, out = val("-tumor-segmentation"), val("-O")
    for p in (tumor, normal):
        if not p or not os.path.exists(p):
            sys.stderr.write("missing input: %r\n" % p); sys.exit(2)
    for p in (seg, out):
        if not p:
            sys.stderr.write("missing output path\n"); sys.exit(2)
        os.makedirs(os.path.dirname(p) or ".", exist_ok=True)
    open(seg, "w").write("contamination_segments\n")
    open(out, "w").write("sample\tcontamination\nerror_rate\t0.023\n")
    sys.exit(0)
sys.stderr.write("unexpected gatk args: %r\n" % args); sys.exit(2)
'''

SAMTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
rec = {"tool": "samtools", "args": args}
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("samtools forced failure\n"); sys.exit(1)
if args and args[0] == "sort":
    out = args[args.index("-o") + 1] if "-o" in args else None
    src = args[-1]
    if not os.path.exists(src):
        sys.stderr.write("missing input: %s\n" % src); sys.exit(2)
    data = open(src, "rb").read()
    if not out:
        sys.stderr.write("missing -o\n"); sys.exit(2)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    open(out, "wb").write(data + b"#sorted\n")
    sys.exit(0)
if args and args[0] == "index":
    target = args[1]
    if not os.path.exists(target):
        sys.stderr.write("missing index target: %s\n" % target); sys.exit(2)
    open(target + ".bai", "wb").write(b"BAI\n")
    sys.exit(0)
sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

DRAW_FUSIONS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "draw_fusions.R", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("draw_fusions.R forced failure\n"); sys.exit(1)
def opt(name):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return None
paths = [opt(n) for n in ("fusions", "alignments", "annotation",
                          "cytobands", "proteinDomains")]
for p in paths:
    if not p or not os.path.exists(p):
        sys.stderr.write("missing input: %r\n" % p); sys.exit(2)
out = opt("output")
if not out:
    sys.stderr.write("missing --output\n"); sys.exit(2)
os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
open(out, "w").write("%PDF-1.4\nfusions-drawn\n")
'''

RSEM_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "rsem-calculate-expression",
                             "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("rsem forced failure\n"); sys.exit(1)
if len(args) < 4:
    sys.stderr.write("too few args: %r\n" % args); sys.exit(2)
r1, r2, index, prefix = args[-4:]
for p in (r1, r2, index):
    if not p or not os.path.exists(p):
        sys.stderr.write("missing input: %r\n" % p); sys.exit(2)
for flag in ("--paired-end", "--star", "--star-output-genome-bam",
             "--star-gzipped-read-file", "--sort-bam-by-coordinate"):
    if flag not in args:
        sys.stderr.write("missing flag %s\n" % flag); sys.exit(2)
if "-p" not in args:
    sys.stderr.write("missing -p\n"); sys.exit(2)
os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
for suffix, body in (
        (".genes.results", "gene_id\tFPKM\nG1\t12.5\n"),
        (".isoforms.results", "transcript_id\tTPM\nT1\t7.5\n"),
        (".STAR.genome.bam", "genome-bam\n"),
        (".transcript.bam", "transcript-bam\n"),
        (".transcript.sorted.bam", "transcript-sorted-bam\n")):
    open(prefix + suffix, "w").write(body)
'''

KALLISTO_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "kallisto", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("kallisto forced failure\n"); sys.exit(1)
if not args or args[0] != "quant":
    sys.stderr.write("unexpected kalisto args: %r\n" % args); sys.exit(2)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
idx, outdir = val("-i"), val("-o")
value_flags = {"-i", "-o", "-t"}
pos = []
i = 1
while i < len(args):
    a = args[i]
    if a in value_flags:
        i += 2; continue
    if a.startswith("-"):
        i += 1; continue
    pos.append(a); i += 1
if len(pos) != 2:
    sys.stderr.write("unexpected positional reads: %r\n" % pos); sys.exit(2)
r1, r2 = pos
if not idx or not os.path.exists(idx):
    sys.stderr.write("missing index: %r\n" % idx); sys.exit(2)
for p in (r1, r2):
    if not os.path.exists(p):
        sys.stderr.write("missing reads: %r\n" % p); sys.exit(2)
if not outdir:
    sys.stderr.write("missing -o\n"); sys.exit(2)
os.makedirs(outdir, exist_ok=True)
open(os.path.join(outdir, "abundance.tsv"), "w").write(
    "target_id\tlength\teff_length\test_counts\ttpm\nTX1\t100\t80\t42\t10.5\n")
'''

SALMON_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "salmon", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("salmon forced failure\n"); sys.exit(1)
if not args or args[0] != "quant":
    sys.stderr.write("unexpected salmon args: %r\n" % args); sys.exit(2)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
idx, outdir = val("-i"), val("-o")
r1, r2 = val("-1"), val("-2")
if not idx or not os.path.exists(idx):
    sys.stderr.write("missing index: %r\n" % idx); sys.exit(2)
for p in (r1, r2):
    if not p or not os.path.exists(p):
        sys.stderr.write("missing reads: %r\n" % p); sys.exit(2)
if not outdir:
    sys.stderr.write("missing -o\n"); sys.exit(2)
os.makedirs(outdir, exist_ok=True)
open(os.path.join(outdir, "quant.sf"), "w").write(
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\nTX1\t100\t80\t10.5\t42\n")
'''

MUSE_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "MuSE", "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("MuSE forced failure\n"); sys.exit(1)
if not args or args[0] != "sump":
    sys.stderr.write("unexpected MuSE args: %r\n" % args); sys.exit(2)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
inp, out, dbsnp = val("-I"), val("-O"), val("-D")
for p in (inp, dbsnp):
    if not p or not os.path.exists(p):
        sys.stderr.write("missing input: %r\n" % p); sys.exit(2)
if "-E" not in args or not out:
    sys.stderr.write("missing -E/-O\n"); sys.exit(2)
os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
open(out, "w").write(
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr21\t10\t.\tA\tG\t50\tPASS\t.\n")
'''

BCFTOOLS_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
rec = {"tool": "bcftools", "args": args}
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("bcftools forced failure\n"); sys.exit(1)
sub = args[0] if args else ""
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
def positionals():
    value_flags = {"-f", "-m", "-e", "-i", "-o", "-T", "-s", "-O"}
    out = []
    i = 1
    while i < len(args):
        a = args[i]
        if a in value_flags:
            i += 2; continue
        if a.startswith("-"):
            i += 1; continue
        out.append(a); i += 1
    return out
def read_input():
    pos = positionals()
    if pos:
        p = pos[0]
        if not os.path.exists(p):
            sys.stderr.write("missing input: %s\n" % p); sys.exit(2)
        return open(p, "rb").read()
    return sys.stdin.buffer.read()
def write_out(data):
    out = opt("-o")
    if out:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        open(out, "wb").write(data)
    else:
        sys.stdout.buffer.write(data)
def parse_vcf(data):
    lines = data.decode("utf-8", "replace").splitlines()
    headers = [l for l in lines if l.startswith("#")]
    rows = [l for l in lines if l and not l.startswith("#")]
    return headers, rows
def filter_rows(rows, expr):
    kept = []
    for line in rows:
        cols = line.split("\t")
        if len(cols) < 8:
            kept.append(line); continue
        flt, alt = cols[6], cols[4]
        info = {}
        for kv in cols[7].split(";"):
            if "=" in kv:
                k, v = kv.split("=", 1)
                info[k] = v
        if 'INFO/DP>=20 && INFO/VD>=5 && INFO/SVTYPE="."' in expr:
            try:
                ok = (flt == "PASS" and int(info.get("DP", 0)) >= 20 and
                      int(info.get("VD", 0)) >= 5 and
                      info.get("SVTYPE", "") == "." and
                      not alt.startswith("<"))
            except ValueError:
                ok = False
        elif 'INFO/STATUS~"StrongSomatic"' in expr:
            status = info.get("STATUS", "")
            try:
                ssf = float(info.get("SSF", "nan"))
            except ValueError:
                ssf = 999.0
            ok = ((("StrongSomatic" in status) or ("LikelySomatic" in status)) and
                  flt == "PASS" and ssf <= 0.05)
        elif 'FILTER="PASS" || (FILTER="." && DP>30)' in expr:
            try:
                dp = int(info.get("DP", 0))
            except ValueError:
                dp = 0
            ok = (flt == "PASS") or (flt == "." and dp > 30)
        else:
            ok = True
        if ok:
            kept.append(line)
    return kept
if sub == "view":
    data = read_input()
    if os.environ.get("STUB_BCFTOOLS_EMPTY") == "1":
        data = b""
    elif os.environ.get("STUB_BCFTOOLS_HEADERLESS") == "1":
        headers, rows = parse_vcf(data)
        text = "\n".join(rows)
        data = (text + ("\n" if text else "")).encode()
    else:
        headers, rows = parse_vcf(data)
        expr = opt("-i")
        if expr:
            rows = filter_rows(rows, expr)
        filt = opt("-f")
        if filt is not None:
            rows = [l for l in rows
                    if len(l.split("\t")) >= 7 and l.split("\t")[6] == filt]
        text = "\n".join(headers + rows)
        data = (text + ("\n" if text else "")).encode()
    write_out(data)
elif sub == "norm":
    ref = opt("-f")
    if ref and not os.path.exists(ref):
        sys.stderr.write("missing ref: %s\n" % ref); sys.exit(2)
    write_out(read_input())
elif sub == "concat":
    pos = positionals()
    headers, rows = [], []
    for p in pos:
        if not os.path.exists(p):
            sys.stderr.write("missing input: %s\n" % p); sys.exit(2)
        h, r = parse_vcf(open(p, "rb").read())
        if not headers:
            headers = h
        rows.extend(r)
    text = "\n".join(headers + rows)
    write_out((text + ("\n" if text else "")).encode())
elif sub == "reheader":
    sample_file = opt("-s")
    if not sample_file or not os.path.exists(sample_file):
        sys.stderr.write("missing sample file: %r\n" % sample_file); sys.exit(2)
    data = read_input()
    headers, rows = parse_vcf(data)
    sample_lines = open(sample_file).read().strip().splitlines()
    if not sample_lines:
        sys.stderr.write("empty sample file\n"); sys.exit(2)
    new_names = [line.split("\t")[-1] for line in sample_lines]
    new_headers = []
    for h in headers:
        if h.startswith("#CHROM"):
            cols = h.split("\t")
            for i, name in enumerate(new_names):
                if 9 + i < len(cols):
                    cols[9 + i] = name
            h = "\t".join(cols)
        new_headers.append(h)
    text = "\n".join(new_headers + rows)
    write_out((text + ("\n" if text else "")).encode())
else:
    sys.stderr.write("unexpected bcftools args: %r\n" % args); sys.exit(2)
'''

BGZIP_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
src = [a for a in args if not a.startswith("-")][-1]
target = src + ".gz"
rec = {"tool": "bgzip", "args": args, "src": src, "target": target,
       "target_existed": os.path.exists(target)}
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("bgzip forced failure\n"); sys.exit(1)
if not os.path.exists(src):
    sys.stderr.write("missing input: %s\n" % src); sys.exit(2)
os.makedirs(os.path.dirname(target) or ".", exist_ok=True)
open(target, "wb").write(open(src, "rb").read())
'''

TABIX_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
target = args[-1]
rec = {"tool": "tabix", "args": args, "target": target,
       "target_exists": os.path.exists(target),
       "tbi_existed": os.path.exists(target + ".tbi")}
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("tabix forced failure\n"); sys.exit(1)
if not os.path.exists(target):
    sys.stderr.write("missing input: %s\n" % target); sys.exit(2)
open(target + ".tbi", "wb").write(b"TBI:" + open(target, "rb").read()[:40])
'''

VARSCAN_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
rec = {"tool": "varscan", "args": args}
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("varscan forced failure\n"); sys.exit(1)
fail_contains = os.environ.get("STUB_FAIL_CONTAINS", "")
if fail_contains and any(fail_contains in a for a in args):
    sys.stderr.write("varscan forced failure on %s\n" % fail_contains)
    sys.exit(1)
def opt(flag):
    return args[args.index(flag) + 1] if flag in args else None
sub = args[0] if args else ""
if sub == "somatic":
    normal, tumor = args[1], args[2]
    for p in (normal, tumor):
        if not os.path.exists(p):
            sys.stderr.write("missing input: %s\n" % p); sys.exit(2)
    snp, indel = opt("--output-snp"), opt("--output-indel")
    for path, pos, ref, alt in ((snp, "10", "A", "G"), (indel, "20", "AT", "A")):
        if not path:
            sys.stderr.write("missing output path\n"); sys.exit(2)
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        open(path, "w").write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr21\t%s\t.\t%s\t%s\t50\tPASS\tSTATUS=Somatic\n" % (pos, ref, alt))
    sys.exit(0)
if sub == "filter":
    src = args[1]
    if not os.path.exists(src):
        sys.stderr.write("missing input: %s\n" % src); sys.exit(2)
    ind = opt("--indel-file")
    if ind is not None and not os.path.exists(ind):
        sys.stderr.write("missing indel input: %s\n" % ind); sys.exit(2)
    out = opt("--output-file")
    if not out:
        sys.stderr.write("missing --output-file\n"); sys.exit(2)
    lines = open(src).read().splitlines()
    headers = [l for l in lines if l.startswith("#")]
    rows = [l for l in lines if l and not l.startswith("#")]
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    open(out, "w").write("\n".join(headers + rows[:1]) + "\n")
    sys.exit(0)
if sub == "processSomatic":
    src = args[1]
    if not os.path.exists(src):
        sys.stderr.write("missing input: %s\n" % src); sys.exit(2)
    prefix = src[:-4] if src.endswith(".vcf") else src
    for cat in ("Somatic", "Somatic.hc", "LOH", "LOH.hc",
                "Germline", "Germline.hc"):
        out = prefix + "." + cat + ".vcf"
        open(out, "w").write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr21\t10\t.\tA\tG\t50\tPASS\tCATEGORY=%s\n" % cat)
    sys.exit(0)
if sub == "somaticFilter":
    src = args[1]
    ind = opt("--indel-file")
    out = opt("--output-file")
    if not os.path.exists(src):
        sys.stderr.write("missing input: %s\n" % src); sys.exit(2)
    if ind is not None and not os.path.exists(ind):
        sys.stderr.write("missing indel input: %s\n" % ind); sys.exit(2)
    if not out:
        sys.stderr.write("missing --output-file\n"); sys.exit(2)
    lines = open(src).read().splitlines()
    headers = [l for l in lines if l.startswith("#")]
    rows = [l for l in lines if l and not l.startswith("#")]
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    open(out, "w").write("\n".join(headers + rows[:1]) + "\n")
    sys.exit(0)
sys.stderr.write("unexpected varscan args: %r\n" % args); sys.exit(2)
'''

VCF_HEADER = ("##fileformat=VCFv4.2\n"
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _vcf(*rows, header=VCF_HEADER):
    return header + "".join(r + "\n" for r in rows)


RSCRIPT = shutil.which("Rscript")


def _flag_packages():
    if not RSCRIPT:
        return False
    probe = subprocess.run(
        [RSCRIPT, "-e",
         'pkgs <- c("data.table","GenomicRanges","IRanges","rtracklayer","GenomeInfoDb"); '
         'cat(all(vapply(pkgs, function(p) requireNamespace(p, quietly=TRUE), logical(1))))'],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True)
    return probe.returncode == 0 and probe.stdout.strip().endswith("TRUE")


class PlanStaticRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-planstatic-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        self.stub_nomuse = self.tmp / "stub_nomuse"
        self.stub_nomuse.mkdir()
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.log = self.tmp / "calls.jsonl"
        for name, body in (
                ("gatk", GATK_STUB), ("samtools", SAMTOOLS_STUB),
                ("draw_fusions.R", DRAW_FUSIONS_STUB),
                ("rsem-calculate-expression", RSEM_STUB),
                ("kallisto", KALLISTO_STUB), ("salmon", SALMON_STUB),
                ("MuSE", MUSE_STUB), ("bcftools", BCFTOOLS_STUB),
                ("bgzip", BGZIP_STUB), ("tabix", TABIX_STUB),
                ("varscan", VARSCAN_STUB)):
            rule_harness.write_stub(self.stub, name, body)

    def make_input(self, rel, content="x\n"):
        p = self.tmp / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(content)
        return p

    def out_path(self, rel):
        return self.out / self.genome / rel

    def calls(self, tool=None, log=None):
        path = Path(log) if log else self.log
        if not path.exists():
            return []
        entries = [json.loads(line) for line in path.read_text().splitlines()
                   if line.strip()]
        if tool is not None:
            entries = [e for e in entries if e.get("tool") == tool]
        return entries

    def run_rule(self, name, inputs=None, outputs=None, config=None,
                 pair_id="mini", env=None, mkdir_outputs=True,
                 stub_bin=None):
        cfg = {"output_dir": str(self.out),
               "genome_version": self.genome}
        if config:
            cfg.update(config)
        shell, _ = rule_harness.render_rule(
            self.rules, name, config=cfg, pair_id=pair_id,
            inputs=inputs if inputs is not None else {},
            outputs=outputs if outputs is not None else [],
        )
        if mkdir_outputs and outputs:
            vals = outputs.values() if isinstance(outputs, dict) else outputs
            for p in vals:
                Path(p).parent.mkdir(parents=True, exist_ok=True)
        extra = {"STUB_LOG": str(self.log)}
        if env:
            extra.update(env)
        return rule_harness.run_shell(
            shell, cwd=ROOT,
            stub_bin=self.stub if stub_bin is None else stub_bin,
            extra_env=extra,
        )

    def test_M2_contam_wgs_arguments_scratch_rerun_and_failure(self):
        tumor = self.make_input("in/mini-T_pileupsummaries.table", "T\n")
        normal = self.make_input("in/mini-NC_pileupsummaries.table", "NC\n")
        seg = str(self.out_path("results/recal/mini/mini_segments.table"))
        con = str(self.out_path(
            "results/recal/mini/mini_calculatecontamination.table"))
        inputs = {"T": str(tumor), "NC": str(normal)}
        proc = self.run_rule("M2_contam_wgs", inputs, [seg, con])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = self.calls("gatk")
        self.assertEqual(len(entries), 1)
        entry = entries[-1]
        args = entry["args"]
        self.assertEqual(args[0], "CalculateContamination")
        self.assertEqual(args[args.index("-I") + 1], str(tumor))
        self.assertEqual(args[args.index("-matched") + 1], str(normal))
        self.assertEqual(args[args.index("-tumor-segmentation") + 1], seg)
        self.assertEqual(args[args.index("-O") + 1], con)
        self.assertTrue(entry["java_dir_exists"])
        self.assertFalse(Path(entry["java_dir"]).exists())
        self.assertEqual(Path(seg).read_text().strip(), "contamination_segments")
        self.assertIn("error_rate\t0.023", Path(con).read_text())

        # Rerun replaces stale outputs and still cleans per-rule scratch.
        Path(seg).write_text("stale\n")
        Path(con).write_text("stale\n")
        proc = self.run_rule("M2_contam_wgs", inputs, [seg, con])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(seg).read_text() + Path(con).read_text())
        self.assertIn("error_rate\t0.023", Path(con).read_text())
        last = self.calls("gatk")[-1]
        self.assertFalse(Path(last["java_dir"]).exists())

        # Missing input and tool failure both fail closed and clean scratch.
        proc = self.run_rule(
            "M2_contam_wgs",
            {"T": str(self.tmp / "missing.table"), "NC": str(normal)},
            [seg, con])
        self.assertNotEqual(proc.returncode, 0)
        last = self.calls("gatk")[-1]
        self.assertTrue(last["java_dir_exists"])
        self.assertFalse(Path(last["java_dir"]).exists())
        proc = self.run_rule("M2_contam_wgs", inputs, [seg, con],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        last = self.calls("gatk")[-1]
        self.assertTrue(last["java_dir_exists"])
        self.assertFalse(Path(last["java_dir"]).exists())

    def test_RSEM_sort_genome_sort_index_args_rerun_and_failure(self):
        bam = self.make_input("in/mini.STAR.genome.bam", "BAMDATA\n")
        out = str(self.out_path(
            "results/summary/RSEM/mini/mini.STAR.genome.sorted.bam"))
        cfg = {"threads": 2, "effective_memory_mb": 800}
        proc = self.run_rule("RSEM_sort_genome", {0: str(bam)}, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entries = self.calls("samtools")
        self.assertEqual(len(entries), 2)
        sort_args = entries[0]["args"]
        self.assertEqual(sort_args[0], "sort")
        self.assertEqual(sort_args[sort_args.index("-@") + 1], "2")
        self.assertEqual(sort_args[sort_args.index("-m") + 1], "100M")
        self.assertEqual(sort_args[sort_args.index("-o") + 1], out)
        self.assertEqual(sort_args[-1], str(bam))
        idx_args = entries[1]["args"]
        self.assertEqual(idx_args, ["index", out])
        self.assertEqual(Path(out).read_text(), "BAMDATA\n#sorted\n")
        self.assertTrue(Path(out + ".bai").exists())

        Path(out).write_text("stale\n")
        Path(out + ".bai").write_text("stale\n")
        proc = self.run_rule("RSEM_sort_genome", {0: str(bam)}, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_text(), "BAMDATA\n#sorted\n")
        self.assertNotIn("stale", Path(out + ".bai").read_text())

        proc = self.run_rule("RSEM_sort_genome",
                             {0: str(self.tmp / "missing.bam")}, [out],
                             config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("RSEM_sort_genome", {0: str(bam)}, [out],
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_arriba_draw_args_output_rerun_and_failure(self):
        tsv = self.make_input("in/fusion.tsv", "gene1\tgene2\n")
        bam = self.make_input("in/mini.bam", "bam\n")
        stamp = self.make_input("in/star.log", "log\n")
        cyto = self.make_input("in/cytobands.txt", "chr21\t1\t10\n")
        domains = self.make_input("in/domains.txt", "chr21\t1\t10\td\n")
        gtf = ROOT / "test/fixtures/refs/annotations/mini_chr21.gtf"
        out = str(self.out_path("results/fusion/mini_arriba_fusion.pdf"))
        cfg = {"rna_gtf": str(gtf), "arriba_cytobands": str(cyto),
               "arriba_protein_domains": str(domains)}
        inputs = {"bam": str(bam), "stamp": str(stamp), "tsv": str(tsv)}
        proc = self.run_rule("arriba_draw", inputs, [out], config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("draw_fusions.R")[-1]["args"]
        self.assertEqual(args, [
            "--fusions=" + str(tsv),
            "--alignments=" + str(bam),
            "--output=" + out,
            "--annotation=" + str(gtf),
            "--cytobands=" + str(cyto),
            "--proteinDomains=" + str(domains),
        ])
        self.assertIn("fusions-drawn", Path(out).read_text())

        Path(out).write_text("stale\n")
        proc = self.run_rule("arriba_draw", inputs, [out], config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertIn("fusions-drawn", Path(out).read_text())

        proc = self.run_rule(
            "arriba_draw",
            dict(inputs, tsv=str(self.tmp / "missing.tsv")),
            [out], config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("arriba_draw", inputs, [out], config=cfg,
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_cal_exp_RSEM_args_outputs_rerun_and_failure(self):
        r1 = self.make_input("in/R1.fq.gz", "r1\n")
        r2 = self.make_input("in/R2.fq.gz", "r2\n")
        index = self.tmp / "rsem_index"
        index.mkdir()
        (index / "index.marker").write_text("idx\n")
        prefix = self.out_path("results/summary/RSEM/mini/mini")
        outs = [str(prefix) + s for s in (
            ".genes.results", ".isoforms.results", ".STAR.genome.bam",
            ".transcript.bam", ".transcript.sorted.bam")]
        cfg = {"rsem_index": str(index), "threads": 2}
        proc = self.run_rule("cal_exp_RSEM",
                             {"R1": str(r1), "R2": str(r2)}, outs,
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("rsem-calculate-expression")[-1]["args"]
        for flag in ("--paired-end", "--star", "--star-output-genome-bam",
                     "--star-gzipped-read-file", "--sort-bam-by-coordinate"):
            self.assertIn(flag, args)
        self.assertEqual(args[args.index("-p") + 1], "2")
        self.assertEqual(args[-4:], [str(r1), str(r2), str(index),
                                     str(prefix)])
        for p in outs:
            self.assertTrue(Path(p).exists(), p)
        self.assertIn("G1\t12.5", Path(outs[0]).read_text())
        self.assertIn("T1\t7.5", Path(outs[1]).read_text())

        for p in outs:
            Path(p).write_text("stale\n")
        proc = self.run_rule("cal_exp_RSEM",
                             {"R1": str(r1), "R2": str(r2)}, outs,
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("G1\t12.5", Path(outs[0]).read_text())
        for p in outs:
            self.assertNotIn("stale", Path(p).read_text())

        proc = self.run_rule(
            "cal_exp_RSEM",
            {"R1": str(self.tmp / "missing.fq"), "R2": str(r2)},
            outs, config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("cal_exp_RSEM",
                             {"R1": str(r1), "R2": str(r2)}, outs,
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    @unittest.skipUnless(_flag_packages(),
                         "real R flag package closure not installed")
    def test_flag_mutation_pairead_maf_real_rscript_overlap_failure_rerun(self):
        maf = self.make_input(
            "in/mini.maf",
            "Chromosome\tStart_Position\tEnd_Position\tTumor_Sample_Barcode\n"
            "chr21\t100\t100\tmini-T\n"
            "chr21\t500\t500\tmini-T\n")
        bed = self.make_input("in/regions.bed", "chr21\t90\t110\ttarget1\n")
        beds = self.make_input(
            "in/beds.tsv", "name\tpath\ntarget\t%s\n" % bed)
        out = self.out_path("results/maf/paired/mini/anno/mini.maf")
        inputs = {"maf": str(maf), "bed_list": str(beds)}
        proc = self.run_rule("flag_mutation_pairead_maf", inputs, [str(out)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = out.read_text().splitlines()
        header = lines[0].split("\t")
        for col in ("in_target", "target_overlap_count",
                    "target_overlap_bases", "target_overlap_regions",
                    "bed_annotation_count", "bed_annotation_labels"):
            self.assertIn(col, header)
        rows = {}
        for line in lines[1:]:
            cols = line.split("\t")
            rows[cols[header.index("Start_Position")]] = dict(zip(header, cols))
        inside = rows["100"]
        outside = rows["500"]
        self.assertEqual(inside["in_target"], "TRUE")
        self.assertEqual(inside["target_overlap_count"], "1")
        self.assertEqual(inside["target_overlap_bases"], "1")
        self.assertEqual(inside["target_overlap_regions"], "21:91-110")
        self.assertEqual(inside["bed_annotation_count"], "1")
        self.assertEqual(inside["bed_annotation_labels"], "target")
        self.assertEqual(outside["in_target"], "FALSE")
        self.assertEqual(outside["target_overlap_count"], "0")
        self.assertEqual(outside["target_overlap_bases"], "0")
        self.assertEqual(outside["bed_annotation_count"], "0")
        self.assertEqual(outside["bed_annotation_labels"], "NONE")

        # Rerun overwrites stale output with fresh numeric annotation.
        out.write_text("stale\n")
        proc = self.run_rule("flag_mutation_pairead_maf", inputs, [str(out)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", out.read_text())
        self.assertIn("TRUE\t1\t1\t21:91-110", out.read_text())

        # Malformed BED list and missing MAF fail nonzero.
        bad_beds = self.make_input("in/bad_beds.tsv", "foo\tpath\nx\ty\n")
        proc = self.run_rule(
            "flag_mutation_pairead_maf",
            {"maf": str(maf), "bed_list": str(bad_beds)}, [str(out)])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule(
            "flag_mutation_pairead_maf",
            {"maf": str(self.tmp / "missing.maf"),
             "bed_list": str(beds)}, [str(out)])
        self.assertNotEqual(proc.returncode, 0)

    def test_kallisto_args_numeric_output_rerun_and_failure(self):
        r1 = self.make_input("in/R1.fq.gz", "r1\n")
        r2 = self.make_input("in/R2.fq.gz", "r2\n")
        index = self.make_input("in/kallisto.idx", "idx\n")
        outdir = self.out_path("results/summary/kallisto/mini")
        abundance = str(outdir / "abundance.tsv")
        cfg = {"kallisto_index": str(index), "threads": 2}
        proc = self.run_rule("kallisto",
                             {"R1": str(r1), "R2": str(r2)}, [abundance],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("kallisto")[-1]["args"]
        self.assertEqual(args[0], "quant")
        self.assertEqual(args[args.index("-i") + 1], str(index))
        self.assertEqual(args[args.index("-o") + 1], str(outdir))
        self.assertEqual(args[args.index("-t") + 1], "2")
        self.assertLess(args.index(str(r1)), args.index(str(r2)))
        self.assertTrue(Path(abundance).exists())
        rows = Path(abundance).read_text().splitlines()
        self.assertEqual(rows[0].split("\t")[0], "target_id")
        self.assertEqual(rows[1].split("\t")[3], "42")

        Path(abundance).write_text("stale\n")
        proc = self.run_rule("kallisto",
                             {"R1": str(r1), "R2": str(r2)}, [abundance],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(abundance).read_text())
        self.assertIn("\t42\t", Path(abundance).read_text())

        proc = self.run_rule(
            "kallisto",
            {"R1": str(self.tmp / "missing.fq"), "R2": str(r2)},
            [abundance], config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("kallisto",
                             {"R1": str(r1), "R2": str(r2)}, [abundance],
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_link_bam_symlinks_idempotent_rerun_and_failure(self):
        bam = self.make_input("in/mini.sorted.bam", "BAM\n")
        bai = self.make_input("in/mini.sorted.bam.bai", "BAI\n")
        out_bam = str(self.out_path("results/mut/dedup/mini.rmdep.bam"))
        out_bai = str(self.out_path("results/mut/dedup/mini.rmdep.bai"))
        outputs = {"bam": out_bam, "bai": out_bai}
        inputs = {"bam": str(bam), "bai": str(bai)}
        proc = self.run_rule("link_bam", inputs, outputs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(Path(out_bam).is_symlink())
        self.assertTrue(Path(out_bai).is_symlink())
        self.assertEqual(os.path.realpath(out_bam), os.path.realpath(str(bam)))
        self.assertEqual(os.path.realpath(out_bai), os.path.realpath(str(bai)))
        self.assertEqual(Path(out_bam).read_text(), "BAM\n")
        self.assertEqual(Path(out_bai).read_text(), "BAI\n")

        # Rerun is idempotent over stale symlink/file outputs.
        stale = self.make_input("in/stale.bam", "STALE\n")
        Path(out_bam).unlink()
        os.symlink(str(stale), out_bam)
        Path(out_bai).unlink()
        Path(out_bai).write_text("stale\n")
        proc = self.run_rule("link_bam", inputs, outputs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(os.path.realpath(out_bam), os.path.realpath(str(bam)))
        self.assertNotEqual(os.path.realpath(out_bam),
                            os.path.realpath(str(stale)))
        self.assertEqual(os.path.realpath(out_bai), os.path.realpath(str(bai)))
        self.assertNotIn("stale", Path(out_bai).read_text())

        # Failure: missing output directory makes ln fail closed.
        bad = {"bam": str(self.tmp / "no_dir/mini.rmdep.bam"),
               "bai": str(self.tmp / "no_dir/mini.rmdep.bai")}
        proc = self.run_rule("link_bam", inputs, bad, mkdir_outputs=False)
        self.assertNotEqual(proc.returncode, 0)

        # Missing/empty inputs fail closed and clear stale outputs.
        Path(out_bam).write_text("stale\n")
        Path(out_bai).write_text("stale\n")
        empty_bam = self.tmp / "empty.bam"
        empty_bam.write_text("")
        empty_bai = self.tmp / "empty.bam.bai"
        empty_bai.write_text("")
        for label, inputs_m in (
            ("missing_bam", {"bam": str(self.tmp / "missing.bam"),
                             "bai": str(bai)}),
            ("empty_bam", {"bam": str(empty_bam), "bai": str(bai)}),
            ("missing_bai", {"bam": str(bam),
                             "bai": str(self.tmp / "missing.bam.bai")}),
            ("empty_bai", {"bam": str(bam), "bai": str(empty_bai)}),
        ):
            with self.subTest(input_case=label):
                Path(out_bam).write_text("stale\n")
                Path(out_bai).write_text("stale\n")
                proc = self.run_rule("link_bam", inputs_m, outputs)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("missing or empty input", proc.stderr)
                self.assertFalse(os.path.lexists(out_bam))
                self.assertFalse(os.path.lexists(out_bai))

    def test_muse_sump_wgs_args_missing_binary_rerun_and_failure(self):
        inp = self.make_input("in/mini.MuSE.txt", "chr21\t10\tA\tG\n")
        dbsnp = self.make_input("in/dbsnp.vcf.gz", "dbsnp\n")
        out = str(self.out_path("results/vcf/paired/mini/muse.vcf"))
        cfg = {"dbsnp_gz": str(dbsnp), "threads": 2}
        proc = self.run_rule("muse_sump_wgs", {0: str(inp)}, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("MuSE")[-1]["args"]
        self.assertEqual(args[0], "sump")
        self.assertEqual(args[args.index("-I") + 1], str(inp))
        self.assertEqual(args[args.index("-O") + 1], out)
        self.assertIn("-E", args)
        self.assertEqual(args[args.index("-n") + 1], "2")
        self.assertEqual(args[args.index("-D") + 1], str(dbsnp))
        self.assertIn("#CHROM", Path(out).read_text())

        Path(out).write_text("stale\n")
        proc = self.run_rule("muse_sump_wgs", {0: str(inp)}, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertIn("#CHROM", Path(out).read_text())

        # Missing MuSE binary is rejected by the shell's explicit check.
        proc = self.run_rule("muse_sump_wgs", {0: str(inp)}, [out],
                             config=cfg, stub_bin=self.stub_nomuse,
                             env={"PATH": "%s:/bin:/usr/bin" %
                                  self.stub_nomuse})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("MuSE not found on PATH", proc.stderr)

        proc = self.run_rule(
            "muse_sump_wgs", {0: str(self.tmp / "missing.MuSE.txt")},
            [out], config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("muse_sump_wgs", {0: str(inp)}, [out],
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_prep_multiqc_data_wgs_filelist_rerun_and_failure(self):
        paths = [
            str(self.make_input("in/fastp/mini-T-fastp.json", "{}\n")),
            str(self.make_input("in/fastp/mini-NC-fastp.json", "{}\n")),
            str(self.make_input("in/qc/mini-T.metrics.txt", "metrics\n")),
            str(self.make_input("in/stats/mini-T.txt", "stats\n")),
        ]
        inputs = dict(zip(("fastp_tum", "fastp_nc", "dedup_metrics",
                           "picard"), paths))
        out = str(self.out_path(
            "results/multiqc_data/mini/filelist.txt"))
        proc = self.run_rule("prep_multiqc_data_wgs", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_text().splitlines(), paths)

        Path(out).write_text("stale\n")
        proc = self.run_rule("prep_multiqc_data_wgs", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(out).read_text().splitlines(), paths)
        self.assertNotIn("stale", Path(out).read_text())

        # Failure: missing output parent dir makes redirection fail.
        bad_out = str(self.tmp / "no_such_dir/filelist.txt")
        proc = self.run_rule("prep_multiqc_data_wgs", inputs, [bad_out],
                             mkdir_outputs=False)
        self.assertNotEqual(proc.returncode, 0)

    def test_salmon_args_numeric_output_rerun_and_failure(self):
        r1 = self.make_input("in/R1.fq.gz", "r1\n")
        r2 = self.make_input("in/R2.fq.gz", "r2\n")
        index = self.make_input("in/salmon.idx", "idx\n")
        outdir = self.out_path("results/summary/salmon/mini")
        quant = str(outdir / "quant.sf")
        cfg = {"salmon_index": str(index), "threads": 2}
        proc = self.run_rule("salmon",
                             {"R1": str(r1), "R2": str(r2)}, [quant],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("salmon")[-1]["args"]
        self.assertEqual(args[0], "quant")
        self.assertEqual(args[args.index("-i") + 1], str(index))
        self.assertEqual(args[args.index("-l") + 1], "A")
        self.assertEqual(args[args.index("-o") + 1], str(outdir))
        self.assertEqual(args[args.index("-1") + 1], str(r1))
        self.assertEqual(args[args.index("-2") + 1], str(r2))
        self.assertEqual(args[args.index("-p") + 1], "2")
        rows = Path(quant).read_text().splitlines()
        self.assertEqual(rows[0].split("\t")[0], "Name")
        self.assertEqual(rows[1].split("\t")[4], "42")

        Path(quant).write_text("stale\n")
        proc = self.run_rule("salmon",
                             {"R1": str(r1), "R2": str(r2)}, [quant],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(quant).read_text())
        self.assertIn("\t10.5\t42", Path(quant).read_text())

        proc = self.run_rule(
            "salmon",
            {"R1": str(self.tmp / "missing.fq"), "R2": str(r2)},
            [quant], config=cfg)
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("salmon",
                             {"R1": str(r1), "R2": str(r2)}, [quant],
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_unpaired_filter_vardict_rna_filter_numeric_rerun_and_failure(self):
        inp = self.make_input("in/vardict.vcf", _vcf(
            "chr21\t100\t.\tA\tG\t50\tPASS\tDP=30;VD=10;SVTYPE=.\tGT\t0/1",
            "chr21\t110\t.\tA\tG\t50\tPASS\tDP=10;VD=10;SVTYPE=.\tGT\t0/1",
            "chr21\t120\t.\tA\tG\t50\tPASS\tDP=30;VD=2;SVTYPE=.\tGT\t0/1",
            "chr21\t130\t.\tA\tG\t50\tPASS\tDP=30;VD=10;SVTYPE=DEL\tGT\t0/1",
            "chr21\t140\t.\tA\t<DEL>\t50\tPASS\tDP=30;VD=10;SVTYPE=.\tGT\t0/1",
            "chr21\t150\t.\tA\tG\t50\tLowQual\tDP=30;VD=10;SVTYPE=.\tGT\t0/1",
        ))
        out = str(self.out_path("results/mut/vcf/mini/vardict.vcf"))
        expr = ('FILTER="PASS" && INFO/DP>=20 && INFO/VD>=5 && '
                'INFO/SVTYPE="." && ALT!~"^<.*>$"')
        proc = self.run_rule("unpaired_filter_vardict_rna", {0: str(inp)},
                             [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("bcftools")[-1]["args"]
        self.assertEqual(args[0], "view")
        self.assertEqual(args[args.index("-i") + 1], expr)
        self.assertEqual(args[args.index("-o") + 1], out)
        self.assertIn("-Ov", args)
        self.assertIn(str(inp), args)
        rows = Path(out).read_text().splitlines()
        self.assertIn(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            rows)
        data = [r.split("\t") for r in rows if r and not r.startswith("#")]
        self.assertEqual([r[1] for r in data], ["100"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("unpaired_filter_vardict_rna", {0: str(inp)},
                             [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertEqual(
            [r.split("\t")[1] for r in Path(out).read_text().splitlines()
             if r and not r.startswith("#")], ["100"])

        proc = self.run_rule(
            "unpaired_filter_vardict_rna",
            {0: str(self.tmp / "missing.vcf")}, [out])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("unpaired_filter_vardict_rna", {0: str(inp)},
                             [out], env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_unpaired_strelka_filter_rna_pass_filter_rerun_and_failure(self):
        strelka_in = self.out_path(
            "results/mut/vcf/mini/Strelka/results/variants/variants.vcf.gz")
        strelka_in.parent.mkdir(parents=True, exist_ok=True)
        strelka_in.write_text(_vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tDP=30\tGT\t0/1",
            "chr21\t20\t.\tA\tG\t50\tLowQual\tDP=30\tGT\t0/1"))
        out = str(self.out_path("results/mut/vcf/mini/strelka.vcf"))
        proc = self.run_rule("unpaired_strelka_filter_rna", {}, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("bcftools")[-1]["args"]
        self.assertEqual(args[0], "view")
        self.assertEqual(args[args.index("-f") + 1], "PASS")
        self.assertEqual(args[args.index("-o") + 1], out)
        self.assertIn(str(strelka_in), args)
        rows = Path(out).read_text().splitlines()
        data = [r.split("\t") for r in rows if r and not r.startswith("#")]
        self.assertEqual([r[1] for r in data], ["10"])
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])

        Path(out).write_text("stale\n")
        proc = self.run_rule("unpaired_strelka_filter_rna", {}, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertEqual(
            [r.split("\t")[1] for r in Path(out).read_text().splitlines()
             if r and not r.startswith("#")], ["10"])

        proc = self.run_rule("unpaired_strelka_filter_rna", {}, [out],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        strelka_in.unlink()
        proc = self.run_rule("unpaired_strelka_filter_rna", {}, [out])
        self.assertNotEqual(proc.returncode, 0)

    def test_vardict_filter_somatic_wgs_filter_numeric_rerun_and_failure(self):
        inp = self.make_input("in/vardict_raw.vcf", _vcf(
            "chr21\t100\t.\tA\tG\t50\tPASS\tSTATUS=StrongSomatic;SSF=0.01\tGT\t0/1",
            "chr21\t110\t.\tA\tG\t50\tPASS\tSTATUS=LikelySomatic;SSF=0.05\tGT\t0/1",
            "chr21\t120\t.\tA\tG\t50\tPASS\tSTATUS=Germline;SSF=0.01\tGT\t0/1",
            "chr21\t130\t.\tA\tG\t50\tLowQual\tSTATUS=StrongSomatic;SSF=0.01\tGT\t0/1",
            "chr21\t140\t.\tA\tG\t50\tPASS\tSTATUS=StrongSomatic;SSF=0.2\tGT\t0/1",
        ))
        out = str(self.out_path("results/vcf/paired/mini/vardict.vcf"))
        expr = ('(INFO/STATUS~"StrongSomatic" || INFO/STATUS~"LikelySomatic") '
                '&& FILTER="PASS" && INFO/SSF <= 0.05')
        proc = self.run_rule("vardict_filter_somatic_wgs", {0: str(inp)},
                             [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("bcftools")[-1]["args"]
        self.assertEqual(args[0], "view")
        self.assertEqual(args[args.index("-i") + 1], expr)
        self.assertIn(str(inp), args)
        self.assertNotIn("-o", args)  # shell redirects stdout
        rows = Path(out).read_text().splitlines()
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])
        data = [r.split("\t") for r in rows if r and not r.startswith("#")]
        self.assertEqual([r[1] for r in data], ["100", "110"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("vardict_filter_somatic_wgs", {0: str(inp)},
                             [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertEqual(
            [r.split("\t")[1] for r in Path(out).read_text().splitlines()
             if r and not r.startswith("#")], ["100", "110"])

        proc = self.run_rule(
            "vardict_filter_somatic_wgs",
            {0: str(self.tmp / "missing.vcf")}, [out])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("vardict_filter_somatic_wgs", {0: str(inp)},
                             [out], env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_call_wgs_args_outputs_rerun_and_failure(self):
        normal = self.make_input("in/mini-NC.mp", "NC\n")
        tumor = self.make_input("in/mini-T.mp", "T\n")
        snp = str(self.out_path(
            "results/vcf/paired/mini/varscan2.snp.vcf"))
        indel = str(self.out_path(
            "results/vcf/paired/mini/varscan2.indel.vcf"))
        inputs = {"normal": str(normal), "tumor": str(tumor)}
        proc = self.run_rule("varscan2_call_wgs", inputs, [snp, indel])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("varscan")[-1]["args"]
        self.assertEqual(args, [
            "somatic", str(normal), str(tumor),
            "--output-snp", snp, "--output-indel", indel,
            "--output-vcf", "1", "--strand-filter", "1",
        ])
        self.assertIn("chr21\t10", Path(snp).read_text())
        self.assertIn("chr21\t20", Path(indel).read_text())
        for p in (snp, indel):
            self.assertIn("#CHROM", Path(p).read_text())

        for p in (snp, indel):
            Path(p).write_text("stale\n")
        proc = self.run_rule("varscan2_call_wgs", inputs, [snp, indel])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(snp).read_text() + Path(indel).read_text())
        self.assertIn("chr21\t10", Path(snp).read_text())

        proc = self.run_rule(
            "varscan2_call_wgs",
            {"normal": str(self.tmp / "missing.mp"), "tumor": str(tumor)},
            [snp, indel])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("varscan2_call_wgs", inputs, [snp, indel],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_filter_indel_args_output_rerun_and_failure(self):
        inp = self.make_input("in/varscan/varscan2.indel.vcf", _vcf(
            "chr21\t10\t.\tAT\tA\t50\tPASS\tDP=30\tGT\t0/1",
            "chr21\t20\t.\tAT\tA\t50\tLowQual\tDP=30\tGT\t0/1"))
        out = str(self.out_path(
            "results/mut/vcf/mini/varscan/varscan2.indel.filter.vcf"))
        proc = self.run_rule("varscan2_filter_indel", {0: str(inp)}, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("varscan")[-1]["args"]
        self.assertEqual(args, [
            "filter", str(inp), "--min-reads2", "4",
            "--min-var-freq", "0.15", "--p-value", "0.05",
            "--output-file", out,
        ])
        rows = Path(out).read_text().splitlines()
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])
        self.assertEqual([r for r in rows if r and not r.startswith("#")],
                         ["chr21\t10\t.\tAT\tA\t50\tPASS\tDP=30\tGT\t0/1"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("varscan2_filter_indel", {0: str(inp)}, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule(
            "varscan2_filter_indel",
            {0: str(self.tmp / "missing.vcf")}, [out])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("varscan2_filter_indel", {0: str(inp)}, [out],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_filter_snp_args_output_rerun_and_failure(self):
        snp = self.make_input("in/varscan/varscan2.snp.vcf", _vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tDP=30\tGT\t0/1",
            "chr21\t20\t.\tA\tT\t50\tLowQual\tDP=30\tGT\t0/1"))
        indel = self.make_input("in/varscan/varscan2.indel.vcf", _vcf(
            "chr21\t30\t.\tAT\tA\t50\tPASS\tDP=30\tGT\t0/1"))
        out = str(self.out_path(
            "results/mut/vcf/mini/varscan/varscan2.snp.filter.vcf"))
        inputs = {"snp": str(snp), "indel": str(indel)}
        proc = self.run_rule("varscan2_filter_snp", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("varscan")[-1]["args"]
        self.assertEqual(args, [
            "filter", str(snp), "--indel-file", str(indel),
            "--output-file", out,
        ])
        rows = Path(out).read_text().splitlines()
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])
        self.assertEqual([r for r in rows if r and not r.startswith("#")],
                         ["chr21\t10\t.\tA\tG\t50\tPASS\tDP=30\tGT\t0/1"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("varscan2_filter_snp", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule(
            "varscan2_filter_snp",
            {"snp": str(snp), "indel": str(self.tmp / "missing.indel.vcf")},
            [out])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("varscan2_filter_snp", inputs, [out],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_merge_somatic_wgs_concat_guards_rerun_failure(self):
        snp = self.make_input("in/varscan2.snp.Somatic.hc.filter.vcf", _vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=Somatic\tGT\t0/1",
            "chr21\t20\t.\tA\tT\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"))
        indel = self.make_input("in/varscan2.indel.Somatic.hc.vcf", _vcf(
            "chr21\t30\t.\tAT\tA\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"))
        snp_before = snp.read_bytes()
        indel_before = indel.read_bytes()
        out = str(self.out_path(
            "results/vcf/paired/mini/varscan2.vcf"))
        # Stale compressed/index files and stale output must be cleared.
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        for p in (snp, indel):
            Path(str(p) + ".gz").write_text("STALE-GZ\n")
            Path(str(p) + ".gz.tbi").write_text("STALE-TBI\n")
        Path(out).write_text("STALE-OUT\n")
        inputs = {"snp_som_hc_filter": str(snp),
                  "indel_som_hc": str(indel)}
        proc = self.run_rule("varscan2_merge_somatic_wgs", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        bgzip_calls = self.calls("bgzip")
        self.assertEqual(len(bgzip_calls), 2)
        for call in bgzip_calls:
            self.assertFalse(call["target_existed"], call)
        tabix_calls = self.calls("tabix")
        self.assertEqual(len(tabix_calls), 2)
        for call in tabix_calls:
            self.assertFalse(call["tbi_existed"], call)
            self.assertTrue(call["target_exists"], call)
        self.assertEqual(Path(str(snp) + ".gz").read_bytes(), snp_before)
        self.assertEqual(Path(str(indel) + ".gz").read_bytes(), indel_before)
        self.assertTrue(Path(str(snp) + ".gz.tbi").exists())
        self.assertTrue(Path(str(indel) + ".gz.tbi").exists())
        bcf = self.calls("bcftools")
        concat = [e for e in bcf if e["args"][0] == "concat"]
        view = [e for e in bcf if e["args"][0] == "view"]
        self.assertEqual(len(concat), 1)
        self.assertEqual(len(view), 1)
        self.assertIn("-a", concat[0]["args"])
        self.assertIn(str(snp) + ".gz", concat[0]["args"])
        self.assertIn(str(indel) + ".gz", concat[0]["args"])
        self.assertEqual(view[0]["args"][view[0]["args"].index("-o") + 1],
                         out)
        text = Path(out).read_text()
        self.assertIn("#CHROM", text)
        self.assertNotIn("STALE", text)
        data = [r for r in text.splitlines() if r and not r.startswith("#")]
        self.assertEqual(len(data), 3)
        for pos in ("\t10\t", "\t20\t", "\t30\t"):
            self.assertIn(pos, text)
        self.assertEqual(snp.read_bytes(), snp_before)
        self.assertEqual(indel.read_bytes(), indel_before)

        # Empty and headerless outputs fail closed with the rule's message.
        for env in ({"STUB_BCFTOOLS_EMPTY": "1"},
                    {"STUB_BCFTOOLS_HEADERLESS": "1"}):
            Path(out).write_text("stale\n")
            proc = self.run_rule("varscan2_merge_somatic_wgs", inputs, [out],
                                 env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn(
                "ERROR: varscan2_merge_somatic_wgs produced an empty or "
                "headerless VCF", proc.stderr)
            self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule("varscan2_merge_somatic_wgs", inputs, [out],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        indel.unlink()
        proc = self.run_rule("varscan2_merge_somatic_wgs", inputs, [out])
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_merge_unpaired_rna_reheader_guards_rerun_failure(self):
        snp = self.make_input("in/varscan/varscan2.snp.filter.vcf", _vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tDP=30\tGT\t0/1",
            "chr21\t20\t.\tA\tT\t50\tPASS\tDP=30\tGT\t0/1"))
        indel = self.make_input("in/varscan/varscan2.indel.filter.vcf", _vcf(
            "chr21\t30\t.\tAT\tA\t50\tPASS\tDP=30\tGT\t0/1"))
        out = str(self.out_path("results/mut/vcf/mini/varscan2.vcf"))
        name_change = str(self.out_path(
            "results/mut/vcf/mini/varscan/sample_name.txt"))
        outputs = {"vcf": out, "name_change": name_change}
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        for p in (snp, indel):
            Path(str(p) + ".gz").write_text("STALE-GZ\n")
            Path(str(p) + ".gz.tbi").write_text("STALE-TBI\n")
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(name_change).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text("STALE-OUT\n")
        Path(name_change).write_text("stale\n")
        inputs = {"snp": str(snp), "indel": str(indel)}
        proc = self.run_rule("varscan2_merge_unpaired_rna", inputs, outputs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(Path(name_change).read_text(), "Sample1\tmini\n")
        bgzip_calls = self.calls("bgzip")
        self.assertEqual(len(bgzip_calls), 2)
        for call in bgzip_calls:
            self.assertFalse(call["target_existed"], call)
        tabix_calls = self.calls("tabix")
        self.assertEqual(len(tabix_calls), 2)
        for call in tabix_calls:
            self.assertFalse(call["tbi_existed"], call)
        bcf = self.calls("bcftools")
        subs = [e["args"][0] for e in bcf]
        self.assertIn("concat", subs)
        self.assertIn("view", subs)
        self.assertIn("reheader", subs)
        reheader = [e for e in bcf if e["args"][0] == "reheader"][0]["args"]
        self.assertEqual(reheader, [
            "reheader", "-s", name_change, "-o", out])
        view = [e for e in bcf if e["args"][0] == "view"][0]["args"]
        self.assertEqual(view, ["view"])
        text = Path(out).read_text()
        chrom_lines = [l for l in text.splitlines() if l.startswith("#CHROM")]
        self.assertEqual(len(chrom_lines), 1)
        header = chrom_lines[0]
        self.assertTrue(header.endswith("\tmini"))
        self.assertNotIn("Sample1", header)
        self.assertIn("##fileformat=VCFv4.2", text)
        self.assertNotIn("STALE", text)
        data = [r for r in text.splitlines() if r and not r.startswith("#")]
        self.assertEqual(len(data), 3)
        for pos in ("\t10\t", "\t20\t", "\t30\t"):
            self.assertIn(pos, text)

        for env in ({"STUB_BCFTOOLS_EMPTY": "1"},
                    {"STUB_BCFTOOLS_HEADERLESS": "1"}):
            Path(out).write_text("stale\n")
            proc = self.run_rule("varscan2_merge_unpaired_rna", inputs,
                                 outputs, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn(
                "ERROR: varscan2_merge_unpaired_rna produced an empty or "
                "headerless VCF", proc.stderr)
            self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule("varscan2_merge_unpaired_rna", inputs, outputs,
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        indel.unlink()
        proc = self.run_rule("varscan2_merge_unpaired_rna", inputs, outputs)
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_processSomatic_wgs_outputs_rerun_and_failure(self):
        snp = self.out_path("results/vcf/paired/mini/varscan2.snp.vcf")
        indel = self.out_path("results/vcf/paired/mini/varscan2.indel.vcf")
        snp.parent.mkdir(parents=True, exist_ok=True)
        snp.write_text(_vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"))
        indel.write_text(_vcf(
            "chr21\t20\t.\tAT\tA\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"))
        categories = ("Somatic", "Somatic.hc", "LOH", "LOH.hc",
                      "Germline", "Germline.hc")
        outs = []
        for kind in ("snp", "indel"):
            for cat in categories:
                outs.append(str(self.out_path(
                    "results/vcf/paired/mini/varscan2.%s.%s.vcf" %
                    (kind, cat))))
        inputs = {0: str(snp), 1: str(indel)}
        proc = self.run_rule("varscan2_processSomatic_wgs", inputs, outs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        calls = self.calls("varscan")
        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[0]["args"], ["processSomatic", str(snp)])
        self.assertEqual(calls[1]["args"], ["processSomatic", str(indel)])
        for p in outs:
            self.assertTrue(Path(p).exists(), p)
            text = Path(p).read_text()
            self.assertIn("#CHROM", text)
            cat = Path(p).name[len("varscan2.snp."):-len(".vcf")]
            if cat not in categories:
                cat = Path(p).name[len("varscan2.indel."):-len(".vcf")]
            self.assertIn("CATEGORY=%s" % cat, text)

        for p in outs:
            Path(p).write_text("stale\n")
        proc = self.run_rule("varscan2_processSomatic_wgs", inputs, outs)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for p in outs:
            self.assertNotIn("stale", Path(p).read_text())
            self.assertIn("#CHROM", Path(p).read_text())

        proc = self.run_rule("varscan2_processSomatic_wgs", inputs, outs,
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        other_log = self.tmp / "varscan_indel_fail.jsonl"
        proc = self.run_rule(
            "varscan2_processSomatic_wgs", inputs, outs,
            env={"STUB_FAIL_CONTAINS": "indel",
                 "STUB_LOG": str(other_log)})
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(len(self.calls("varscan", log=other_log)), 2)
        proc = self.run_rule(
            "varscan2_processSomatic_wgs",
            {0: str(self.out_path(
                "results/vcf/paired/mini/missing.snp.vcf")),
             1: str(indel)}, outs)
        self.assertNotEqual(proc.returncode, 0)

    def test_varscan2_som_filter_wgs_args_output_rerun_and_failure(self):
        snp = self.make_input("in/varscan2.snp.Somatic.hc.vcf", _vcf(
            "chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=Somatic\tGT\t0/1",
            "chr21\t20\t.\tA\tT\t50\tLowQual\tSTATUS=Somatic\tGT\t0/1"))
        indel = self.make_input("in/varscan2.indel.vcf", _vcf(
            "chr21\t30\t.\tAT\tA\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"))
        out = str(self.out_path(
            "results/vcf/paired/mini/varscan2.snp.Somatic.hc.filter.vcf"))
        inputs = {"snp_som_hc": str(snp), "indel": str(indel)}
        proc = self.run_rule("varscan2_som_filter_wgs", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        args = self.calls("varscan")[-1]["args"]
        self.assertEqual(args, [
            "somaticFilter", str(snp), "--indel-file", str(indel),
            "--output-file", out,
        ])
        rows = Path(out).read_text().splitlines()
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])
        self.assertEqual([r for r in rows if r and not r.startswith("#")],
                         ["chr21\t10\t.\tA\tG\t50\tPASS\tSTATUS=Somatic\tGT\t0/1"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("varscan2_som_filter_wgs", inputs, [out])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule(
            "varscan2_som_filter_wgs",
            {"snp_som_hc": str(snp),
             "indel": str(self.tmp / "missing.indel.vcf")}, [out])
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule("varscan2_som_filter_wgs", inputs, [out],
                             env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)

    def test_vcf_norm_germline_caveman_staged_ref_filter_guards_failure(self):
        caveman = self.make_input("in/caveman.vcf", _vcf(
            "chr21\t100\t.\tA\tG\t50\tPASS\tDP=10\tGT\t0/1",
            "chr21\t200\t.\tA\tG\t50\t.\tDP=50\tGT\t0/1",
            "chr21\t300\t.\tA\tG\t50\t.\tDP=20\tGT\t0/1",
            "chr21\t400\t.\tA\tG\t50\tLowDP\tDP=100\tGT\t0/1"))
        staged_ref = self.out_path("results/ref/reference/reference.fa")
        staged_ref.parent.mkdir(parents=True, exist_ok=True)
        staged_ref.write_text(">chr21\nNNNNNNNNNN\n")
        input_ref = self.make_input("in/input_reference.fa", ">chr21\nACGT\n")
        out = str(self.out_path(
            "results/vcf_germline_norm/paired/mini/caveman.vcf"))
        inputs = {0: str(caveman), 1: str(staged_ref)}
        cfg = {"reference": str(input_ref)}
        expr = 'FILTER="PASS" || (FILTER="." && DP>30)'
        proc = self.run_rule("vcf_norm_germline_caveman", inputs, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        bcf = self.calls("bcftools")
        norm = [e for e in bcf if e["args"][0] == "norm"]
        view = [e for e in bcf if e["args"][0] == "view"]
        self.assertEqual(len(norm), 1)
        self.assertEqual(len(view), 1)
        norm_args = norm[0]["args"]
        self.assertEqual(norm_args[norm_args.index("-f") + 1],
                         str(staged_ref))
        self.assertNotIn(str(input_ref), " ".join(norm_args))
        self.assertIn("-Ou", norm_args)
        view_args = view[0]["args"]
        self.assertEqual(view_args[view_args.index("-i") + 1], expr)
        self.assertEqual(view_args[view_args.index("-o") + 1], out)
        self.assertIn("-Ov", view_args)
        rows = Path(out).read_text().splitlines()
        self.assertTrue(any(r.startswith("#CHROM") for r in rows), rows[:2])
        data = [r.split("\t") for r in rows if r and not r.startswith("#")]
        self.assertEqual([r[1] for r in data], ["100", "200"])

        Path(out).write_text("stale\n")
        proc = self.run_rule("vcf_norm_germline_caveman", inputs, [out],
                             config=cfg)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("stale", Path(out).read_text())
        self.assertEqual(
            [r.split("\t")[1] for r in Path(out).read_text().splitlines()
             if r and not r.startswith("#")], ["100", "200"])

        for env in ({"STUB_BCFTOOLS_EMPTY": "1"},
                    {"STUB_BCFTOOLS_HEADERLESS": "1"}):
            Path(out).write_text("stale\n")
            proc = self.run_rule("vcf_norm_germline_caveman", inputs, [out],
                                 config=cfg, env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn(
                "ERROR: vcf_norm_germline_caveman produced an empty or "
                "headerless VCF", proc.stderr)
            self.assertNotIn("stale", Path(out).read_text())

        proc = self.run_rule("vcf_norm_germline_caveman", inputs, [out],
                             config=cfg, env={"STUB_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        proc = self.run_rule(
            "vcf_norm_germline_caveman",
            {0: str(self.tmp / "missing.caveman.vcf"), 1: str(staged_ref)},
            [out], config=cfg)
        self.assertNotEqual(proc.returncode, 0)


if __name__ == "__main__":
    unittest.main()
