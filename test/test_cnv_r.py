#!/usr/bin/env python3
"""Executed R tests for fail-closed CNV wrappers (ASCAT/Sequenza/ExomeDepth).

The real scripts run through scripts/smk.R with R_PROFILE_USER stubbing only
the heavy package functions at the external-tool boundary.
"""
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROFILE = ROOT / "test/r/cnv_stub_profile.R"
FIX = ROOT / "test/fixtures"
import sys  # noqa: E402
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402


def _working_rscript():
    candidates = []
    if os.environ.get("RSCRIPT"):
        candidates.append(os.environ["RSCRIPT"])
    candidates.append(str(Path(sys.executable).parent / "Rscript"))
    found = shutil.which("Rscript")
    if found:
        candidates.append(found)
    for candidate in candidates:
        if not candidate or not Path(candidate).exists():
            continue
        probe = subprocess.run(
            [candidate, "-e", "cat(1, '\\n')"], stdout=subprocess.PIPE,
            stderr=subprocess.PIPE, universal_newlines=True,
        )
        if probe.returncode == 0 and "1" in probe.stdout:
            return candidate
    return None


RSCRIPT = _working_rscript()


def _r_env(mode="success", capture=None):
    env = os.environ.copy()
    if RSCRIPT:
        env["PATH"] = str(Path(RSCRIPT).parent) + os.pathsep + env.get("PATH", "")
    env["R_PROFILE_USER"] = str(PROFILE)
    env["CNV_STUB_MODE"] = mode
    if capture:
        env["CNV_STUB_CAPTURE"] = str(capture)
    return env


def run_smk(script, args, mode="success", capture=None):
    env = _r_env(mode, capture)
    cmd = [RSCRIPT or "Rscript", str(ROOT / "scripts/smk.R"), "--script",
           str(ROOT / "scripts" / script)] + [str(a) for a in args]
    return subprocess.run(
        cmd, cwd=str(ROOT), env=env, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, universal_newlines=True,
    )


def ascat_args(tmp, out_rdata, gender="XX", chroms="21", fb="false",
               lociprefix=None, allelesprefix=None):
    return [
        "--input", "Tum", tmp / "T.bam",
        "--input", "NC", tmp / "NC.bam",
        "--param", "wd", tmp / "wd",
        "--param", "lociprefix",
        str(lociprefix if lociprefix is not None
            else (FIX / "cnv/ascat_loci").as_posix() + "/"),
        "--param", "allelesprefix",
        str(allelesprefix if allelesprefix is not None
            else (FIX / "cnv/ascat_alleles").as_posix() + "/"),
        "--param", "GCcontentfile", str(FIX / "cnv/ascat_gc.txt"),
        "--param", "replictimingfile", "",
        "--param", "gender", gender,
        "--param", "chroms", chroms,
        "--param", "fixture_fallback", fb,
        "--param", "sample_name", "mini",
        "--output", "rdata", out_rdata,
        "--wildcard", "genome_version", "hg38_chr21",
        "--threads", "2",
    ]


def seq_args(tmp, out_seg, fb="false"):
    return [
        "--input", "bin_seqz", tmp / "bin50.seqz.gz",
        "--param", "wd", tmp / "wd",
        "--param", "sample_id", "mini",
        "--param", "fixture_fallback", fb,
        "--output", "segment", out_seg,
    ]


def ed_args(tmp, rds, tsv, fb="false", use_target_bed="TRUE",
            genome_version="hg38_chr21"):
    return [
        "--input", "Tum", tmp / "T.bam",
        "--input", "NC", tmp / "NC.bam",
        "--input", "bed", FIX / "cnv/exomedepth_regions.bed",
        "--input", "ref", FIX / "refs/sequence/Homo_sapiens_assembly38_chr21.fasta",
        "--param", "wd", tmp / "wd",
        "--param", "sample_index", "mini",
        "--param", "use_target_bed", use_target_bed,
        "--param", "fixture_fallback", fb,
        "--output", "rds", rds,
        "--output", "tsv", tsv,
        "--wildcard", "genome_version", genome_version,
        "--threads", "2",
    ]


@unittest.skipUnless(RSCRIPT, "Rscript is required for CNV tests")
class CnvRTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-cnvr-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        (self.tmp / "wd").mkdir()

    def test_ascat_success_numeric_and_config_capture(self):
        cap = self.tmp / "capture.txt"
        rdata = self.tmp / "ascat.rdata"
        proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, gender="XY",
                                             chroms="1,21"), "success", cap)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(rdata.exists())
        self.assertFalse((self.tmp / "ascat.rdata.fixture_fallback").exists())
        cap_text = cap.read_text()
        self.assertIn("gender=XY", cap_text)
        self.assertIn("genome=hg38", cap_text)
        self.assertIn("chroms=1,21", cap_text)
        self.assertIn("lociprefix=" + (FIX / "cnv/ascat_loci").as_posix() + "/",
                      cap_text)
        self.assertIn("threads=2", cap_text)
        tsv = self.tmp / "pp.tsv"
        proc2 = run_smk("ascat_pp.R", ["--input", "rdata", rdata,
                                       "--output", "tsv", tsv], "success")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        lines = tsv.read_text().splitlines()
        self.assertEqual(lines[0], "ploidy\tpurity\tgoodnessOfFit")
        self.assertEqual(lines[1], "2.1\t0.75\t0.91")
        self.assertFalse((self.tmp / "pp.tsv.fixture_fallback").exists())

    def test_ascat_invalid_gender_or_chroms_fails_closed(self):
        for gender, chroms in [("ZZ", "21"), ("XX", "21,x"), ("XX", "21,21"),
                               ("XY", "X,X"), ("XX", "")]:
            with self.subTest(gender=gender, chroms=chroms):
                cap = self.tmp / ("cap-%s-%s.txt" % (gender, chroms.replace(",", "_")))
                rdata = self.tmp / "bad.rdata"
                proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, gender=gender,
                                                     chroms=chroms), "success", cap)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(rdata.exists())
                self.assertFalse(cap.exists(), "tool must not be invoked on invalid config")

    def test_ascat_accepts_x_chroms_and_upstream_file_prefix_layout(self):
        # Documented real setting includes X; mixed numeric/character vector.
        cap = self.tmp / "cap-x.txt"
        rdata = self.tmp / "x.rdata"
        proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, gender="XY",
                                             chroms="1,X"), "success", cap)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(rdata.exists())
        cap_text = cap.read_text()
        self.assertIn("gender=XY", cap_text)
        self.assertIn("chroms=1,X", cap_text)
        # Upstream file-prefix convention: .../G1000_loci_hg19_chr + 21.txt.
        pdir = self.tmp / "prefixes"
        pdir.mkdir()
        loci_prefix = pdir / "G1000_loci_hg19_chr"
        alleles_prefix = pdir / "G1000_alleles_hg19_chr"
        Path(str(loci_prefix) + "21.txt").write_text("chr21\t90\tlocus\n")
        Path(str(alleles_prefix) + "21.txt").write_text("chr21\t90\tlocus\tC\tT\n")
        cap2 = self.tmp / "cap-prefix.txt"
        rdata2 = self.tmp / "prefix.rdata"
        proc2 = run_smk(
            "ascat.R",
            ascat_args(self.tmp, rdata2, gender="XY", chroms="21",
                       lociprefix=str(loci_prefix),
                       allelesprefix=str(alleles_prefix)),
            "success", cap2,
        )
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertTrue(rdata2.exists())
        text2 = cap2.read_text()
        self.assertIn("lociprefix=" + str(loci_prefix), text2)
        self.assertIn("allelesprefix=" + str(alleles_prefix), text2)
        self.assertNotIn(str(loci_prefix) + "/", text2)
        # Invalid prefix (neither directory nor matching upstream file) fails closed.
        cap3 = self.tmp / "cap-badprefix.txt"
        rdata3 = self.tmp / "badprefix.rdata"
        proc3 = run_smk(
            "ascat.R",
            ascat_args(self.tmp, rdata3, chroms="21",
                       lociprefix=str(pdir / "missing_loci"),
                       allelesprefix=str(pdir / "missing_alleles")),
            "success", cap3,
        )
        self.assertNotEqual(proc3.returncode, 0)
        self.assertFalse(rdata3.exists())
        self.assertFalse(cap3.exists())

    def test_ascat_fail_closed_vs_explicit_fixture_fallback_and_rerun(self):
        rdata = self.tmp / "ascat.rdata"
        note = Path(str(rdata) + ".fixture_fallback")
        # Real crash with flag enabled must still fail.
        proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, fb="TRUE"), "fail_unknown")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(rdata.exists())
        self.assertFalse(note.exists())
        # Fixture signature without explicit flag fails closed too.
        proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, fb="false"), "fail_fixture")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(rdata.exists())
        # Explicit flag + documented fixture signature succeeds with note.
        proc = run_smk("ascat.R", ascat_args(self.tmp, rdata, fb="TRUE"), "fail_fixture")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(rdata.exists())
        self.assertTrue(note.exists())
        self.assertIn("status=fixture_fallback", note.read_text())
        # Live degenerate-mini-fixture signature observed on the bench host:
        # ASCAT's positional consistency check (all.equal on allele/tumour
        # position columns) must take the explicit fallback path, and still
        # fail closed when the flag is off.
        live_rdata = self.tmp / "ascat_live_fixture.rdata"
        live_note = Path(str(live_rdata) + ".fixture_fallback")
        proc_live_off = run_smk(
            "ascat.R", ascat_args(self.tmp, live_rdata, fb="false"),
            "fail_fixture_allele_positions")
        self.assertNotEqual(proc_live_off.returncode, 0)
        self.assertFalse(live_rdata.exists())
        self.assertFalse(live_note.exists())
        proc_live_on = run_smk(
            "ascat.R", ascat_args(self.tmp, live_rdata, fb="TRUE"),
            "fail_fixture_allele_positions")
        self.assertEqual(proc_live_on.returncode, 0, proc_live_on.stderr)
        self.assertTrue(live_rdata.exists())
        self.assertTrue(live_note.exists())
        self.assertIn("all.equal(allele_data", live_note.read_text())
        tsv = self.tmp / "pp.tsv"
        # Malformed fallback provenance status must be rejected by ascat_pp.
        good_note = note.read_text()
        note.write_text("tool=ASCAT\nstatus=wrong\n")
        proc_bad_note = run_smk("ascat_pp.R", ["--input", "rdata", rdata,
                                               "--output", "tsv", tsv], "success")
        self.assertNotEqual(proc_bad_note.returncode, 0)
        self.assertFalse(tsv.exists())
        note.write_text(good_note)
        proc_pp = run_smk("ascat_pp.R", ["--input", "rdata", rdata,
                                         "--output", "tsv", tsv], "success")
        self.assertEqual(proc_pp.returncode, 0, proc_pp.stderr)
        self.assertEqual(tsv.read_text().splitlines()[1], "NA\tNA\tNA")
        self.assertTrue((self.tmp / "pp.tsv.fixture_fallback").exists())
        # Later successful rerun clears the stale fallback note and sidecar.
        proc2 = run_smk("ascat.R", ascat_args(self.tmp, rdata, fb="TRUE"), "success")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertFalse(note.exists())
        proc_pp2 = run_smk("ascat_pp.R", ["--input", "rdata", rdata,
                                          "--output", "tsv", tsv], "success")
        self.assertEqual(proc_pp2.returncode, 0, proc_pp2.stderr)
        self.assertEqual(tsv.read_text().splitlines()[1], "2.1\t0.75\t0.91")
        self.assertFalse((self.tmp / "pp.tsv.fixture_fallback").exists())

    def test_ascat_pp_rejects_null_rdata_without_provenance_note(self):
        rdata = self.tmp / "null.rdata"
        code = (
            "ascat.bc <- NULL; ascat.output <- list(ploidy=NA_real_, "
            "purity=NA_real_, goodnessOfFit=NA_real_); QC <- NULL; "
            "save(ascat.bc, ascat.output, QC, file=%r)" % str(rdata)
        )
        mk = subprocess.run(["Rscript", "-e", code], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(mk.returncode, 0, mk.stderr)
        tsv = self.tmp / "pp.tsv"
        proc = run_smk("ascat_pp.R", ["--input", "rdata", rdata,
                                      "--output", "tsv", tsv], "success")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(tsv.exists())

    def test_sequenza_success_empty_fallback_unknown_and_rerun(self):
        out = self.tmp / "segments.txt"
        note = Path(str(out) + ".fixture_fallback")
        proc = run_smk("sequenza_call.R", seq_args(self.tmp, out), "success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = out.read_text().splitlines()
        self.assertEqual(lines[0].split("\t")[0], "chromosome")
        self.assertEqual(len(lines), 3)
        row = lines[1].split("\t")
        self.assertEqual(row[0], "chr21")
        self.assertEqual(row[1:4], ["100", "199", "1.25"])
        self.assertEqual(row[8], "10.5")
        self.assertFalse(note.exists())

        # Legitimate zero-segment success: header only, no fallback note.
        empty = self.tmp / "empty.txt"
        proc_e = run_smk("sequenza_call.R", seq_args(self.tmp, empty), "seq_empty")
        self.assertEqual(proc_e.returncode, 0, proc_e.stderr)
        self.assertEqual(len(empty.read_text().splitlines()), 1)
        self.assertFalse(Path(str(empty) + ".fixture_fallback").exists())

        # Fixture error: fail closed unless opted in.
        fx = self.tmp / "fx.txt"
        proc_f = run_smk("sequenza_call.R", seq_args(self.tmp, fx), "seq_fail_fixture")
        self.assertNotEqual(proc_f.returncode, 0)
        self.assertFalse(fx.exists())
        proc_f2 = run_smk("sequenza_call.R", seq_args(self.tmp, fx, fb="TRUE"),
                          "seq_fail_fixture")
        self.assertEqual(proc_f2.returncode, 0, proc_f2.stderr)
        self.assertEqual(len(fx.read_text().splitlines()), 1)
        self.assertTrue(Path(str(fx) + ".fixture_fallback").exists())
        # Unknown error with flag true still fails.
        unk = self.tmp / "unk.txt"
        proc_u = run_smk("sequenza_call.R", seq_args(self.tmp, unk, fb="TRUE"),
                         "seq_fail_unknown")
        self.assertNotEqual(proc_u.returncode, 0)
        self.assertFalse(unk.exists())
        # results failure / malformed columns / extract failure all fail closed.
        for mode in ("seq_results_fail", "seq_bad_cols", "seq_extract_fail"):
            with self.subTest(mode=mode):
                bad = self.tmp / (mode + ".txt")
                pr = run_smk("sequenza_call.R", seq_args(self.tmp, bad), mode)
                self.assertNotEqual(pr.returncode, 0)
                self.assertFalse(bad.exists())
        # Rerun success over fallback clears stale note and writes numeric rows.
        proc_ok = run_smk("sequenza_call.R", seq_args(self.tmp, fx, fb="TRUE"), "success")
        self.assertEqual(proc_ok.returncode, 0, proc_ok.stderr)
        self.assertFalse(Path(str(fx) + ".fixture_fallback").exists())
        self.assertEqual(len(fx.read_text().splitlines()), 3)

    def test_exomedepth_success_zero_fallback_annotation_and_rerun(self):
        rds = self.tmp / "ed.rds"
        tsv = self.tmp / "ed.tsv"
        proc = run_smk("exomedepth.R", ed_args(self.tmp, rds, tsv), "success")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        lines = tsv.read_text().splitlines()
        self.assertEqual(len(lines), 3)
        row = lines[1].split("\t")
        self.assertEqual(row[1], "chr21")
        self.assertEqual(row[2:5], ["50", "99", "duplication"])
        self.assertEqual(row[6], "1.63")
        self.assertEqual(row[13], "exon")
        self.assertFalse(Path(str(tsv) + ".fixture_fallback").exists())
        self.assertFalse(Path(str(tsv) + ".annotation_fixture_fallback").exists())

        # Legitimate zero calls: header-only + explicit zero_calls note.
        zrds = self.tmp / "zero.rds"
        ztsv = self.tmp / "zero.tsv"
        proc_z = run_smk("exomedepth.R", ed_args(self.tmp, zrds, ztsv), "ed_empty")
        self.assertEqual(proc_z.returncode, 0, proc_z.stderr)
        self.assertEqual(len(ztsv.read_text().splitlines()), 1)
        self.assertTrue(Path(str(ztsv) + ".zero_calls").exists())
        self.assertFalse(Path(str(ztsv) + ".fixture_fallback").exists())

        # Call failure: flag false/true+unknown fail; flag true+fixture succeeds.
        frds, ftsv = self.tmp / "fail.rds", self.tmp / "fail.tsv"
        for mode, fb in [("ed_fail_fixture", "false"),
                         ("ed_fail_fixture", "TRUE"),
                         ("ed_fail_unknown", "TRUE")]:
            if mode == "ed_fail_fixture" and fb == "TRUE":
                continue
            pr = run_smk("exomedepth.R", ed_args(self.tmp, frds, ftsv, fb=fb), mode)
            self.assertNotEqual(pr.returncode, 0)
            self.assertFalse(frds.exists())
            self.assertFalse(ftsv.exists())
        pr = run_smk("exomedepth.R", ed_args(self.tmp, frds, ftsv, fb="TRUE"),
                     "ed_fail_fixture")
        self.assertEqual(pr.returncode, 0, pr.stderr)
        self.assertEqual(len(ftsv.read_text().splitlines()), 1)
        self.assertTrue(Path(str(ftsv) + ".fixture_fallback").exists())
        self.assertTrue(Path(str(frds) + ".fixture_fallback").exists())

        # Annotation fallback: unannotated calls retained with explicit note;
        # without flag (or unknown error) fails closed.
        ards, atsv = self.tmp / "anno.rds", self.tmp / "anno.tsv"
        for mode, fb in [("ed_anno_fixture", "false"),
                         ("ed_anno_unknown", "TRUE")]:
            pr = run_smk("exomedepth.R", ed_args(self.tmp, ards, atsv, fb=fb), mode)
            self.assertNotEqual(pr.returncode, 0)
            self.assertFalse(atsv.exists())
        pr = run_smk("exomedepth.R", ed_args(self.tmp, ards, atsv, fb="TRUE"),
                     "ed_anno_fixture")
        self.assertEqual(pr.returncode, 0, pr.stderr)
        alines = atsv.read_text().splitlines()
        self.assertEqual(len(alines), 3)
        self.assertNotIn("exons.hg19", alines[0])
        self.assertTrue(Path(str(atsv) + ".annotation_fixture_fallback").exists())

        # Count failure fails closed before calling.
        crds, ctsv = self.tmp / "counts.rds", self.tmp / "counts.tsv"
        pr = run_smk("exomedepth.R", ed_args(self.tmp, crds, ctsv), "ed_counts_fail")
        self.assertNotEqual(pr.returncode, 0)
        self.assertFalse(ctsv.exists())

        # Rerun success clears all stale fallback/annotation notes.
        pr = run_smk("exomedepth.R", ed_args(self.tmp, frds, ftsv, fb="TRUE"),
                     "success")
        self.assertEqual(pr.returncode, 0, pr.stderr)
        self.assertFalse(Path(str(ftsv) + ".fixture_fallback").exists())
        self.assertEqual(len(ftsv.read_text().splitlines()), 3)
        pr = run_smk("exomedepth.R", ed_args(self.tmp, ards, atsv, fb="TRUE"),
                     "success")
        self.assertEqual(pr.returncode, 0, pr.stderr)
        self.assertFalse(Path(str(atsv) + ".annotation_fixture_fallback").exists())
        self.assertIn("exons.hg19", atsv.read_text().splitlines()[0])

    def test_exomedepth_exons_hg19_hg38_and_b37_branches(self):
        for genome, expected_include in (("hg38_chr21", "TRUE"), ("b37", "FALSE")):
            with self.subTest(genome=genome):
                rds = self.tmp / ("exons-%s.rds" % genome)
                tsv = self.tmp / ("exons-%s.tsv" % genome)
                cap = self.tmp / ("exons-%s.cap" % genome)
                proc = run_smk(
                    "exomedepth.R",
                    ed_args(self.tmp, rds, tsv, use_target_bed="FALSE",
                            genome_version=genome),
                    "success", capture=cap,
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                lines = tsv.read_text().splitlines()
                self.assertEqual(len(lines), 3)
                capture_text = cap.read_text()
                self.assertIn("ed_counts include_chr=%s chrom1=21 rows=10"
                              % expected_include, capture_text)


@unittest.skipUnless(RSCRIPT, "Rscript is required for CNV tests")
class CnvRuleShellTests(unittest.TestCase):
    """Executed rule-shell wiring for the opt-in cnv_enabled branches."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-cnvrule-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.out = self.tmp / "out"
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.base = {
            "output_dir": str(self.out),
            "genome_version": self.genome,
            "cnv_fixture_fallback": False,
            "exomedepth_use_target_bed": True,
            "ascat_gender": "XX",
            "ascat_chroms": "21",
            "ascat_loci_prefix": str(FIX / "cnv/ascat_loci") + "/",
            "ascat_alleles_prefix": str(FIX / "cnv/ascat_alleles") + "/",
            "ascat_gc_file": str(FIX / "cnv/ascat_gc.txt"),
            "ascat_rt_file": "",
        }

    def _env(self, mode="success"):
        return _r_env(mode)

    def test_sequenza_exomedepth_ascat_rule_shells_execute(self):
        # Sequenza rule shell (fallback true, fixture error).
        seg = (self.out / self.genome /
               "results/cnv/paired/sequenza/mini/mini_segments.txt")
        shell, _ = rule_harness.render_rule(
            self.rules, "sequenza_call",
            config=dict(self.base, cnv_fixture_fallback=True),
            pair_id="mini",
            inputs={0: str(self.tmp / "bin50.seqz.gz")},
            outputs=[str(seg)],
        )
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, extra_env=self._env("seq_fail_fixture"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(seg.read_text().splitlines()), 1)
        self.assertTrue(Path(str(seg) + ".fixture_fallback").exists())
        proc_fail = rule_harness.run_shell(
            shell, cwd=ROOT, extra_env=self._env("seq_fail_unknown"))
        self.assertNotEqual(proc_fail.returncode, 0)
        self.assertFalse(seg.exists())

        # ExomeDepth rule shell (success path).
        rds = (self.out / self.genome /
               "results/cnv/paired/exomedepth/mini/mini_exomedepth.rds")
        tsv = (self.out / self.genome /
               "results/cnv/paired/exomedepth/mini/mini_exomedepth.tsv")
        shell_ed, _ = rule_harness.render_rule(
            self.rules, "CNA_exomedepth", config=self.base, pair_id="mini",
            inputs={"Tum": str(self.tmp / "T.bam"), "NC": str(self.tmp / "NC.bam"),
                    "bed": str(FIX / "cnv/exomedepth_regions.bed"),
                    "ref": str(FIX / "refs/sequence/Homo_sapiens_assembly38_chr21.fasta")},
            outputs={"rds": str(rds), "tsv": str(tsv)},
        )
        proc = rule_harness.run_shell(
            shell_ed, cwd=ROOT, extra_env=self._env("success"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(len(tsv.read_text().splitlines()), 3)

        # ASCAT + extract rule shells (numeric output).
        rdata = (self.out / self.genome /
                 "results/cnv/paired/ascat/mini/mini_ASCAT.rdata")
        shell_as, _ = rule_harness.render_rule(
            self.rules, "CNA_ASCAT", config=self.base, pair_id="mini",
            inputs={"Tum": str(self.tmp / "T.bam"), "NC": str(self.tmp / "NC.bam")},
            outputs=[str(rdata)],
        )
        proc = rule_harness.run_shell(
            shell_as, cwd=ROOT, extra_env=self._env("success"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        pp = (self.out / self.genome /
              "results/cnv/paired/ascat/mini/mini_purity.ploidy.tsv")
        shell_pp, _ = rule_harness.render_rule(
            self.rules, "ASCAT_EXTRACT_PURITYPLOIDY", config=self.base,
            pair_id="mini", inputs={0: str(rdata)}, outputs=[str(pp)],
        )
        proc = rule_harness.run_shell(
            shell_pp, cwd=ROOT, extra_env=self._env("success"))
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(pp.read_text().splitlines()[1], "2.1\t0.75\t0.91")
        # Invalid ASCAT gender fails closed at the rule boundary.
        shell_bad, _ = rule_harness.render_rule(
            self.rules, "CNA_ASCAT", config=dict(self.base, ascat_gender="ZZ"),
            pair_id="mini",
            inputs={"Tum": str(self.tmp / "T.bam"), "NC": str(self.tmp / "NC.bam")},
            outputs=[str(self.tmp / "bad.rdata")],
        )
        proc = rule_harness.run_shell(
            shell_bad, cwd=ROOT, extra_env=self._env("success"))
        self.assertNotEqual(proc.returncode, 0)


if __name__ == "__main__":
    unittest.main()
