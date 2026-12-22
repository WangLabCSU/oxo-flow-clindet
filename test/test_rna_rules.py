#!/usr/bin/env python3
"""Executed shell tests for RNA shared STAR index, SJ filtering and TRUST4."""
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

STUB_STAR = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_STAR_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
chk = os.environ.get("STUB_STAR_CHECK_ABSENT")
if chk and os.path.exists(chk):
    sys.stderr.write("declared output existed before STAR ran: %s\n" % chk)
    sys.exit(9)
if os.environ.get("STUB_STAR_FAIL") == "1":
    sys.stdout.write("STAR stdout partial diagnostics\n")
    sys.stderr.write("STAR: forced failure\n"); sys.exit(1)
def val(flag):
    if flag in args:
        return args[args.index(flag) + 1]
    for a in args:
        if a.startswith(flag + "="):
            return a.split("=", 1)[1]
    return None
mode = val("--runMode")
gdir = val("--genomeDir")
prefix = val("--outFileNamePrefix") or ""
if not prefix.endswith("/"):
    prefix += "/"
if mode == "genomeGenerate":
    os.makedirs(gdir, exist_ok=True)
    open(os.path.join(gdir, "genomeParameters.txt"), "w").write("stub genome\n")
    open(os.path.join(gdir, "SA"), "w").write("stub SA\n")
    sys.exit(0)
if os.environ.get("STUB_STAR_SILENT") != "1":
    sys.stdout.write("STAR mapping stdout diagnostics\n")
    sys.stderr.write("STAR mapping stderr diagnostics\n")
os.makedirs(prefix, exist_ok=True)
open(prefix + "Log.out", "w").write("stub STAR mapping log\n")
open(prefix + "SJ.out.tab", "w").write(os.environ.get("STUB_SJ_TAB", ""))
bam = os.environ.get("STUB_BAM")
if bam:
    open(prefix + "Aligned.out.bam", "wb").write(open(bam, "rb").read())
else:
    open(prefix + "Aligned.out.bam", "wb").write(b"stub bam")
open(prefix + "Unmapped.out.mate1", "w").write("@r1\nA\n+\nI\n")
open(prefix + "Unmapped.out.mate2", "w").write("@r2\nA\n+\nI\n")
sys.exit(0)
'''

STUB_SAMTOOLS = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
chk = os.environ.get("STUB_SAMTOOLS_CHECK_ABSENT")
if chk and os.path.exists(chk):
    sys.stderr.write("declared output existed before samtools ran: %s\n" % chk)
    sys.exit(9)
if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
    sys.stdout.write("samtools stdout partial diagnostics\n")
    sys.stderr.write("samtools forced failure\n"); sys.exit(1)
def val(flag):
    return args[args.index(flag) + 1] if flag in args else None
def last_file():
    value_flags = {"-o", "-m", "-@"}
    out = []
    i = 0
    while i < len(args):
        if args[i] in value_flags:
            i += 2; continue
        if args[i].startswith("-"):
            i += 1; continue
        out.append(args[i]); i += 1
    return out[-1] if out else None
sub = args[0]
if os.environ.get("STUB_SAMTOOLS_SILENT") != "1":
    sys.stderr.write("samtools %s: stub diagnostics\n" % sub)
if sub == "sort":
    out = val("-o")
    src = last_file()
    data = open(src, "rb").read() if src and os.path.exists(src) else sys.stdin.buffer.read()
    open(out, "wb").write(data)
elif sub == "addreplacerg":
    out = val("-o"); src = last_file()
    open(out, "wb").write(open(src, "rb").read())
elif sub == "index":
    open(args[1] + ".bai", "wb").write(b"idx")
else:
    sys.stderr.write("unexpected samtools args: %r\n" % args); sys.exit(2)
'''

STUB_GIT = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_GIT_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_GIT_FAIL") == "1":
    sys.stderr.write("git: network unavailable\n"); sys.exit(1)
if args and args[0] == "clone":
    dest = args[-1]
    os.makedirs(os.path.join(dest, ".git"), exist_ok=True)
    open(os.path.join(dest, "hg38_bcrtcr.fa"), "w").write(">TR\nACGT\n")
    open(os.path.join(dest, "human_IMGT+C.fa"), "w").write(">IMGT\nACGT\n")
    sys.exit(0)
if len(args) >= 3 and args[0] == "-C":
    sub = args[2]
    if sub == "cat-file":
        commit = args[-1]
        if os.environ.get("STUB_BAD_COMMIT") == "1":
            sys.exit(1)
        sys.exit(0)
    if sub == "checkout":
        target = args[1]
        os.makedirs(target, exist_ok=True)
        open(os.path.join(target, "hg38_bcrtcr.fa"), "w").write(">TR\nACGT\n")
        open(os.path.join(target, "human_IMGT+C.fa"), "w").write(">IMGT\nACGT\n")
        sys.exit(0)
    if sub == "rev-parse":
        print(os.environ.get("STUB_HEAD", "54967e39f73f393b0c4cab460d45f7133a15518e"))
        sys.exit(0)
sys.stderr.write("unexpected git args: %r\n" % args); sys.exit(2)
'''

STUB_TRUST4 = r'''#!/usr/bin/env python3
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_TRUST4_LOG")
if log:
    with open(log, "a") as fh: fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_TRUST4_FAIL") == "1":
    sys.stderr.write("run-trust4 forced failure\n"); sys.exit(1)
prefix = args[args.index("-o") + 1]
open(prefix + "_report.tsv", "w").write("barcode\tchain\tcdr3\nA\tTRB\tCASSL\n")
'''


class StarRuleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-star-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "STAR", STUB_STAR)
        rule_harness.write_stub(self.stub, "samtools", STUB_SAMTOOLS)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.ref_dir = self.tmp / "input_ref"
        self.ref_dir.mkdir()
        self.ref = self.ref_dir / "reference.fa"
        self.ref.write_text(">chr21\n" + "ACGT" * 300 + "\n")
        self.fai = self.ref_dir / "reference.fa.fai"
        self.fai.write_text("chr21\t1200\t7\t60\t61\n")
        self.gtf = self.tmp / "mini.gtf"
        self.gtf.write_text('chr21\tstub\texon\t1\t100\t.\t+\t.\tgene_id "g1";\n')
        self.idx_dir = self.out / self.genome / "results/ref/STAR_index"
        self.marker = self.idx_dir / ".complete"

    def _render_index(self, env=None):
        shell, _ = rule_harness.render_rule(
            self.rules, "STAR_index",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            inputs={"ref": str(self.ref), "fai": str(self.fai), "gtf": str(self.gtf)},
            outputs=[str(self.marker)],
        )
        return rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env=env)

    def test_star_index_once_rerun_and_fail_closed(self):
        proc = self._render_index()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.marker.exists())
        self.assertTrue((self.idx_dir / "genomeParameters.txt").exists())
        self.assertEqual(sorted(p.name for p in self.ref_dir.iterdir()),
                         ["reference.fa", "reference.fa.fai"])
        # Rerun replaces a stale index directory completely.
        (self.idx_dir / "stale.extra").write_text("stale\n")
        proc = self._render_index()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertFalse((self.idx_dir / "stale.extra").exists())
        # Failure removes marker and never leaves a "done" stamp.
        proc = self._render_index({"STUB_STAR_FAIL": "1"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.marker.exists())

    def _make_index(self):
        self.idx_dir.mkdir(parents=True, exist_ok=True)
        (self.idx_dir / "genomeParameters.txt").write_text("stub\n")
        self.marker.write_text("ready\n")

    def test_star_1_pass_keeps_all_contigs_and_never_rebuilds_index(self):
        self._make_index()
        idx_snap = {p.name: p.read_bytes() for p in self.idx_dir.iterdir()}
        r1 = self.tmp / "R1.fq.gz"; r2 = self.tmp / "R2.fq.gz"
        r1.write_bytes(b"r1"); r2.write_bytes(b"r2")
        sj = "\n".join([
            "chr3\t100\t200\t1\t10\t0\t10\t0\t0",
            "chr1\t300\t400\t1\t5\t0\t5\t0\t0",
            "chrX\t500\t600\t1\t7\t0\t7\t0\t0",
            "chr2\t10\t20\t1\t0\t0\t1\t0\t0",
            "chr4\t30\t40\t1\t4\t1\t4\t0\t0",
            "chr5\t50\t60\t1\t4\t0\t0\t0\t0",
        ]) + "\n"
        log = self.tmp / "star.log"
        out_log = self.tmp / "p1" / "Log.out"
        out_sj = self.tmp / "p1" / "SJ.filt"
        out_log.parent.mkdir(parents=True)
        shell, _ = rule_harness.render_rule(
            self.rules, "STAR_1_pass",
            config={"output_dir": str(self.out), "genome_version": self.genome},
            pair_id="p1",
            inputs={"R1": str(r1), "R2": str(r2), "index": str(self.marker)},
            outputs=[str(out_log), str(out_sj)],
        )
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_SJ_TAB": sj, "STUB_STAR_LOG": str(log)},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        filt = out_sj.read_text().splitlines()
        self.assertEqual(len(filt), 3)
        self.assertTrue(any(line.startswith("chr3\t") for line in filt),
                        "novel chr3 junction must be retained")
        self.assertTrue(any(line.startswith("chr1\t") for line in filt))
        self.assertTrue(any(line.startswith("chrX\t") for line in filt))
        self.assertNotIn("genomeGenerate", log.read_text())
        self.assertEqual({p.name: p.read_bytes() for p in self.idx_dir.iterdir()},
                         idx_snap)
        # Missing index fails closed.
        (self.idx_dir / "genomeParameters.txt").unlink()
        proc_missing = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub, extra_env={"STUB_SJ_TAB": sj},
        )
        self.assertNotEqual(proc_missing.returncode, 0)
        self.assertFalse(out_log.exists())
        # Stale outputs cleared on failure.
        (self.idx_dir / "genomeParameters.txt").write_text("stub\n")
        out_log.write_text("stale\n"); out_sj.write_text("stale\n")
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_SJ_TAB": sj, "STUB_STAR_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertFalse(out_log.exists())
        self.assertFalse(out_sj.exists())

    def test_concurrent_pairs_share_star_index_read_only(self):
        self._make_index()
        idx_snap = {p.name: p.read_bytes() for p in self.idx_dir.iterdir()}
        r1 = self.tmp / "R1.fq.gz"; r2 = self.tmp / "R2.fq.gz"
        r1.write_bytes(b"r1"); r2.write_bytes(b"r2")
        procs = []
        for pair in ("pair1", "pair2"):
            d = self.tmp / pair
            d.mkdir()
            shell, _ = rule_harness.render_rule(
                self.rules, "STAR_1_pass",
                config={"output_dir": str(self.out),
                        "genome_version": self.genome},
                pair_id=pair,
                inputs={"R1": str(r1), "R2": str(r2), "index": str(self.marker)},
                outputs=[str(d / "Log.out"), str(d / "SJ.filt")],
            )
            env = rule_harness.base_env(self.stub, {"STUB_SJ_TAB": ""})
            procs.append(subprocess.Popen(
                ["bash", "-c", shell], cwd=str(ROOT), env=env,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                universal_newlines=True,
            ))
        for p in procs:
            _out, err = p.communicate()
            self.assertEqual(p.returncode, 0, err)
        self.assertEqual({p.name: p.read_bytes() for p in self.idx_dir.iterdir()},
                         idx_snap)

    def test_star_mapping_rules_execute_and_fail_closed(self):
        self._make_index()
        idx_snap = {p.name: p.read_bytes() for p in self.idx_dir.iterdir()}
        r1 = self.tmp / "R1.fq.gz"; r2 = self.tmp / "R2.fq.gz"
        r1.write_bytes(b"r1"); r2.write_bytes(b"r2")
        sj = self.tmp / "SJ.filt"; sj.write_text("chr21\t1\t2\t1\t1\t0\t1\n")
        pass1 = self.tmp / "pass1.log"; pass1.write_text("log\n")
        specs = {
            "STAR_arriba_map": ({"bam": None, "stamp": None, "um_fq1": None,
                                 "um_fq2": None}, {"R1": str(r1), "R2": str(r2),
                                 "index": str(self.marker), "sj_filt": str(sj)}),
            "STAR_mut_map": ({"bam": None, "unsort_bam": None, "bai": None},
                             {"R1": str(r1), "R2": str(r2), "index": str(self.marker),
                              "pass1": str(pass1)}),
            "STAR_isofox_map": ({"bam": None, "unsort_bam": None},
                                {"R1": str(r1), "R2": str(r2),
                                 "index": str(self.marker)}),
        }
        for rule_name, (out_keys, inputs) in specs.items():
            with self.subTest(rule=rule_name):
                d = self.tmp / ("map-" + rule_name)
                d.mkdir()
                outputs = {k: str(d / (k + ".out")) for k in out_keys}
                cfg_out = self.out
                shell, _ = rule_harness.render_rule(
                    self.rules, rule_name,
                    config={"output_dir": str(cfg_out),
                            "genome_version": self.genome,
                            "rna_gtf": str(self.gtf)},
                    pair_id="p1", inputs=inputs, outputs=outputs,
                )
                # Directories that the shell writes via config output paths.
                prefix_dir = (cfg_out / self.genome /
                              ("results/mapped/STAR/p1" if rule_name == "STAR_arriba_map"
                               else "results/mut/STAR/p1" if rule_name == "STAR_mut_map"
                               else "results/summary/isofox/p1"))
                prefix_dir.mkdir(parents=True, exist_ok=True)
                proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(Path(outputs["bam"]).exists())
                self.assertGreater(Path(outputs["bam"]).stat().st_size, 0)
                self.assertEqual({p.name: p.read_bytes()
                                  for p in self.idx_dir.iterdir()}, idx_snap)
                Path(outputs["bam"]).write_bytes(b"stale")
                proc_fail = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_STAR_FAIL": "1"},
                )
                self.assertNotEqual(proc_fail.returncode, 0)
                self.assertFalse(Path(outputs["bam"]).exists())

    def test_star_arriba_map_real_log_capture_failure_and_empty_branch(self):
        self._make_index()
        r1 = self.tmp / "R1.fq.gz"; r2 = self.tmp / "R2.fq.gz"
        r1.write_bytes(b"r1"); r2.write_bytes(b"r2")
        sj = self.tmp / "SJ.filt"
        sj.write_text("chr21\t1\t2\t1\t1\t0\t1\n")
        pair_dir = (self.out / self.genome /
                    "results/mapped/STAR/p1")
        pair_dir.mkdir(parents=True, exist_ok=True)
        outputs = {
            "bam": str(pair_dir / "p1.sorted.bam"),
            "stamp": str(pair_dir / "p1_star.log"),
            "um_fq1": str(pair_dir / "p1_unmapped_R1.fq"),
            "um_fq2": str(pair_dir / "p1_unmapped_R2.fq"),
        }
        stamp = Path(outputs["stamp"])
        shell, _ = rule_harness.render_rule(
            self.rules, "STAR_arriba_map",
            config={"output_dir": str(self.out), "genome_version": self.genome,
                    "rna_gtf": str(self.gtf)},
            pair_id="p1",
            inputs={"R1": str(r1), "R2": str(r2), "index": str(self.marker),
                    "sj_filt": str(sj)},
            outputs=outputs,
        )
        # Stale placeholder must be replaced by real tool output; the declared
        # log must not exist while STAR/samtools run (scratch + atomic publish).
        stamp.write_text("stale placeholder\n")
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_STAR_CHECK_ABSENT": str(stamp),
                       "STUB_SAMTOOLS_CHECK_ABSENT": str(stamp)},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(stamp.exists() and stamp.stat().st_size > 0)
        log_text = stamp.read_text()
        self.assertNotIn("stale placeholder", log_text)
        self.assertIn("STAR mapping stdout diagnostics", log_text)
        self.assertIn("STAR mapping stderr diagnostics", log_text)
        self.assertIn("samtools sort: stub diagnostics", log_text)
        self.assertIn("samtools index: stub diagnostics", log_text)
        self.assertTrue(Path(outputs["um_fq1"]).exists())
        self.assertTrue(Path(outputs["um_fq2"]).exists())
        self.assertIn("@r1", Path(outputs["um_fq1"]).read_text())
        self.assertIn("@r2", Path(outputs["um_fq2"]).read_text())
        # No scratch dir or atomic-publish temp file is left behind.
        self.assertFalse(list((self.tmp / "tmp").glob("STAR_arriba_map.*")))
        self.assertFalse(list(pair_dir.glob(".p1_star.log.*")))
        # STAR failure: nonzero, captured stdout+stderr printed, stale log and
        # all declared outputs removed.
        stamp.write_text("stale-log\n")
        Path(outputs["bam"]).write_bytes(b"stale-bam")
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_STAR_FAIL": "1"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("STAR stdout partial diagnostics", proc.stderr)
        self.assertIn("STAR: forced failure", proc.stderr)
        for key in outputs:
            self.assertFalse(Path(outputs[key]).exists(), key)
        # samtools failure after STAR succeeds: captured log printed and
        # outputs cleaned.
        stamp.write_text("stale-log\n")
        Path(outputs["bam"]).write_bytes(b"stale-bam")
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_SAMTOOLS_FAIL": "1"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("STAR mapping stdout diagnostics", proc.stderr)
        self.assertIn("samtools stdout partial diagnostics", proc.stderr)
        self.assertIn("samtools forced failure", proc.stderr)
        for key in outputs:
            self.assertFalse(Path(outputs[key]).exists(), key)
        # Silent tools (exit 0 with empty stdout+stderr) fail closed on the
        # empty-log branch instead of publishing an empty placeholder log.
        stamp.write_text("stale-log\n")
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_STAR_SILENT": "1",
                       "STUB_SAMTOOLS_SILENT": "1"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("produced no log output", proc.stderr)
        for key in outputs:
            self.assertFalse(Path(outputs[key]).exists(), key)
        self.assertFalse(list(pair_dir.glob(".p1_star.log.*")))


class Trust4Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-trust4-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        rule_harness.write_stub(self.stub, "git", STUB_GIT)
        rule_harness.write_stub(self.stub, "run-trust4", STUB_TRUST4)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.trust4_dir = self.tmp / "TRUST4"
        self.trust4_f = self.trust4_dir / "hg38_bcrtcr.fa"
        self.trust4_ref = self.trust4_dir / "human_IMGT+C.fa"
        self.stamp = self.out / self.genome / "results/ref/TRUST4.ready"
        self.config = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "trust4_dir": str(self.trust4_dir),
            "trust4_f": str(self.trust4_f),
            "trust4_ref": str(self.trust4_ref),
        }

    def _render_setup(self):
        shell, _ = rule_harness.render_rule(
            self.rules, "TRUST4_setup", config=self.config,
            outputs=[str(self.stamp)],
        )
        return shell

    def test_setup_prestaged_offline_skips_git(self):
        self.trust4_dir.mkdir(parents=True)
        self.trust4_f.write_text(">TR\nACGT\n")
        self.trust4_ref.write_text(">IMGT\nACGT\n")
        log = self.tmp / "git.log"
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_LOG": str(log), "STUB_GIT_FAIL": "1"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.stamp.exists())
        self.assertFalse(log.exists(), "pre-staged setup must not call git")

    def test_setup_clones_pinned_commit_once_and_fails_offline(self):
        log = self.tmp / "git.log"
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_LOG": str(log)},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.stamp.exists())
        self.assertTrue(self.trust4_f.exists())
        self.assertTrue(self.trust4_ref.exists())
        git_log = log.read_text()
        self.assertIn("clone --no-checkout https://github.com/liulab-dfci/TRUST4.git", git_log)
        self.assertIn("54967e39f73f393b0c4cab460d45f7133a15518e", git_log)
        self.assertIn("rev-parse HEAD", git_log)
        # Offline failure leaves no ready stamp or half-staged directory.
        shutil.rmtree(str(self.trust4_dir))
        if self.stamp.exists():
            self.stamp.unlink()
        proc_fail = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertIn("offline", proc_fail.stderr)
        self.assertFalse(self.stamp.exists())
        # Wrong pinned commit fails closed.
        proc_bad = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_BAD_COMMIT": "1"},
        )
        self.assertNotEqual(proc_bad.returncode, 0)
        self.assertFalse(self.stamp.exists())

    def test_setup_existing_nongit_and_wrong_head_fail_closed(self):
        # Non-git non-empty directory + missing references fails closed.
        self.trust4_dir.mkdir(parents=True)
        (self.trust4_dir / "not_a_checkout.txt").write_text("x\n")
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("exists but is not a git checkout", proc.stderr)
        self.assertFalse(self.stamp.exists())
        # Existing git checkout at the wrong HEAD fails after checkout.
        shutil.rmtree(str(self.trust4_dir))
        (self.trust4_dir / ".git").mkdir(parents=True)
        log = self.tmp / "git-wrong-head.log"
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_LOG": str(log), "STUB_HEAD": "deadbeef"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("expected pinned", proc.stderr)
        self.assertFalse(self.stamp.exists())
        # Stale marker is cleared even when setup fails.
        self.stamp.parent.mkdir(parents=True, exist_ok=True)
        self.stamp.write_text("stale\n")
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_LOG": str(log), "STUB_HEAD": "deadbeef"},
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.stamp.exists())
        # Existing checkout at the pinned HEAD succeeds after checkout.
        proc = rule_harness.run_shell(
            self._render_setup(), cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_GIT_LOG": str(log),
                       "STUB_HEAD": "54967e39f73f393b0c4cab460d45f7133a15518e"},
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.stamp.exists())

    def test_pair_rule_reads_setup_without_network_or_race(self):
        self.trust4_dir.mkdir(parents=True)
        self.trust4_f.write_text(">TR\nACGT\n")
        self.trust4_ref.write_text(">IMGT\nACGT\n")
        self.stamp.parent.mkdir(parents=True, exist_ok=True)
        self.stamp.write_text("ready\n")
        bam = self.tmp / "T.bam"; bam.write_bytes(b"bam")
        star = self.tmp / "star.log"; star.write_text("ok\n")
        for pair in ("mini", "mini2"):
            with self.subTest(pair=pair):
                out_dir = self.tmp / "ig"
                out_file = out_dir / (pair + "_report.tsv")
                out_dir.mkdir(parents=True, exist_ok=True)
                cfg = dict(self.config, output_dir=str(self.tmp / ("cfg-" + pair)))
                # shell writes prefix under config.output_dir; make dirs
                prefix_dir = (Path(cfg["output_dir"]) / self.genome /
                              "results/IG/TRUST4")
                prefix_dir.mkdir(parents=True, exist_ok=True)
                log = self.tmp / ("trust4-%s.log" % pair)
                shell, _ = rule_harness.render_rule(
                    self.rules, "TRUST4_TBCR", config=cfg, pair_id=pair,
                    inputs={"bam": str(bam), "stamp": str(star),
                            "setup": str(self.stamp)},
                    outputs=[str(prefix_dir / (pair + "_report.tsv"))],
                )
                self.assertNotIn("git clone", shell)
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_TRUST4_LOG": str(log),
                               "STUB_GIT_FAIL": "1"},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out_path = prefix_dir / (pair + "_report.tsv")
                self.assertTrue(out_path.exists() and out_path.stat().st_size > 0)
                self.assertIn("-f " + str(self.trust4_f), log.read_text())
                self.assertIn("--ref " + str(self.trust4_ref), log.read_text())
        # Failure injection clears stale output.
        prefix_dir = (Path(cfg["output_dir"]) / self.genome /
                      "results/IG/TRUST4")
        out_path = prefix_dir / "mini2_report.tsv"
        out_path.write_text("stale\n")
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_TRUST4_FAIL": "1"},
        )
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertFalse(out_path.exists())
        # Missing reference fails closed even with setup stamp/marker present.
        self.trust4_f.unlink()
        proc_missing = rule_harness.run_shell(
            shell, cwd=ROOT, stub_bin=self.stub,
        )
        self.assertNotEqual(proc_missing.returncode, 0)
        self.assertFalse(out_path.exists())


if __name__ == "__main__":
    unittest.main()
