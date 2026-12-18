#!/usr/bin/env python3
"""Executed regression tests for merge_caller_vcfs.py and sample renaming."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parent.parent
FIX = ROOT / "test/fixtures/merge"
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402


def run_merge(files, params, out_path):
    out_path = Path(out_path)
    cmd = [
        sys.executable, str(ROOT / "scripts/smk.py"),
        "--script", str(ROOT / "scripts/merge_caller_vcfs.py"),
        "--input", "vcfs",
    ] + [str(f) for f in files]
    for key, value in params.items():
        cmd.extend(["--param", key, str(value)])
    cmd.extend(["--output", "merged_vcf", str(out_path)])
    proc = subprocess.run(
        cmd, cwd=str(ROOT), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return proc


def records_by_key(vcf_path):
    out = {}
    with pysam.VariantFile(str(vcf_path)) as vf:
        for rec in vf:
            key = (rec.chrom, rec.pos, rec.ref, tuple(rec.alts or ()))
            out[key] = rec.copy()
    return out


class MergeCallerVcfTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-merge-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)

    def test_multiallelic_split_provenance_and_numeric_merge(self):
        out = self.tmp / "merged.vcf"
        proc = run_merge(
            [FIX / "Mutect2.vcf", FIX / "vardict.vcf", FIX / "varscan2.vcf",
             FIX / "muse.vcf"],
            {"tumor_sample": "mini_T", "normal_sample": "mini_NC"}, out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(out.exists())
        recs = records_by_key(out)
        # Both ALT alleles of the multiallelic record are preserved, merged
        # with the matching biallelic caller allele.
        self.assertIn(("chr21", 500, "A", ("G",)), recs)
        self.assertIn(("chr21", 500, "A", ("T",)), recs)
        self.assertEqual(set(recs), {
            ("chr21", 500, "A", ("G",)),
            ("chr21", 500, "A", ("T",)),
            ("chr21", 700, "G", ("A",)),
            ("chr21", 800, "T", ("C",)),
            ("chr21", 900, "C", ("T",)),
            ("chr21", 1000, "A", ("C",)),
            ("chr21", 1100, "G", ("A",)),
        })

        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_NC", "mini_T"])

        g = recs[("chr21", 500, "A", ("G",))]
        self.assertEqual(g.info["NCALLERS"], 2)
        self.assertEqual(tuple(g.info["CALLERS"]), ("Mutect2", "vardict"))
        # varidct G allele has AD 8,12 / DP 20 -> VAF 0.6, beats Mutect 6/20.
        self.assertEqual(g.info["TDP"], 20)
        self.assertAlmostEqual(g.info["TVAF"], 0.6, places=6)
        self.assertEqual(g.info["NDP"], 20)
        self.assertAlmostEqual(g.info["NVAF"], 0.0, places=6)
        self.assertEqual(g.samples["mini_T"]["AD_ALT"], 12)
        self.assertEqual(tuple(g.samples["mini_T"]["AD"]), (8, 12))
        self.assertEqual(g.samples["mini_T"]["DP"], 20)
        self.assertEqual(g.samples["mini_T"]["GT"], (1, None))
        self.assertEqual(tuple(g.samples["mini_NC"]["AD"]), (20, 0))
        self.assertEqual(tuple(g.info["AC"]), (1,))
        self.assertIn(g.info["STR"], ("left", ("left",)))
        self.assertEqual(g.info["CONSENSUS_PASS"], "true")
        self.assertEqual(g.info["TUMOR_SAMPLE"], "mini_T")
        self.assertEqual(g.info["NORMAL_SAMPLE"], "mini_NC")
        self.assertIn("PASS", list(g.filter.keys()))

        t = recs[("chr21", 500, "A", ("T",))]
        self.assertEqual(t.info["NCALLERS"], 2)
        self.assertEqual(t.info["TDP"], 20)
        self.assertAlmostEqual(t.info["TVAF"], 0.2, places=6)
        self.assertEqual(t.samples["mini_T"]["AD_ALT"], 4)
        self.assertEqual(tuple(t.samples["mini_T"]["AD"]), (10, 4))
        self.assertEqual(t.samples["mini_T"]["GT"], (None, 1))
        self.assertEqual(tuple(t.info["AC"]), (2,))
        self.assertIn(t.info["STR"], ("right", ("right",)))
        self.assertAlmostEqual(t.info["NVAF"], 0.0, places=6)

        # Normal-first sample header (Mutect2) vs tumor-first (vardict):
        # selecting the same sample role produces identical VAFs.
        c900 = recs[("chr21", 900, "C", ("T",))]
        self.assertEqual(c900.info["NCALLERS"], 2)
        self.assertEqual(c900.info["TDP"], 20)
        self.assertAlmostEqual(c900.info["TVAF"], 1.0, places=6)
        self.assertEqual(tuple(c900.samples["mini_T"]["AD"]), (0, 20))
        self.assertEqual(c900.samples["mini_T"]["GT"], (1, 1))
        self.assertEqual(tuple(c900.samples["mini_NC"]["AD"]), (20, 0))

        # Alias sample columns TUMOR/NORMAL resolved to canonical names.
        c800 = recs[("chr21", 800, "T", ("C",))]
        self.assertEqual(c800.info["TDP"], 20)
        self.assertAlmostEqual(c800.info["TVAF"], 0.3, places=6)
        self.assertEqual(tuple(c800.samples["mini_T"]["AD"]), (14, 6))
        self.assertEqual(c800.info["NDP"], 30)
        self.assertEqual(tuple(c800.samples["mini_NC"]["AD"]), (30, 0))

        c1100 = recs[("chr21", 1100, "G", ("A",))]
        self.assertEqual(c1100.info["TDP"], 40)
        self.assertAlmostEqual(c1100.info["TVAF"], 0.25, places=6)
        self.assertEqual(tuple(c1100.samples["mini_T"]["AD"]), (30, 10))
        self.assertEqual(tuple(c1100.samples["mini_NC"]["AD"]), (40, 0))

        # Per-caller FILTER/QUAL provenance and non-consensus output.
        c700 = recs[("chr21", 700, "G", ("A",))]
        self.assertEqual(c700.info["CONSENSUS_PASS"], "false")
        self.assertIn("CALLER_FILTERED", list(c700.filter.keys()))
        self.assertIn("CALLER_FILTERS", list(c700.info.keys()))
        cf700 = c700.info["CALLER_FILTERS"]
        cf700 = cf700 if isinstance(cf700, tuple) else (cf700,)
        self.assertEqual(cf700, ("Mutect2:LowQual",))
        cq700 = c700.info["CALLER_QUALS"]
        cq700 = cq700 if isinstance(cq700, tuple) else (cq700,)
        self.assertEqual(cq700, ("Mutect2:80.0",))

    def test_alias_only_headers_do_not_guess_by_position(self):
        out = self.tmp / "alias.vcf"
        # varscan2: NORMAL,TUMOR; muse: TUMOR,NORMAL; both alias names, no
        # explicit hints. Output must map roles by name, not column order.
        proc = run_merge(
            [FIX / "muse.vcf", FIX / "varscan2.vcf"], {}, out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        recs = records_by_key(out)
        c800 = recs[("chr21", 800, "T", ("C",))]
        self.assertAlmostEqual(c800.info["TVAF"], 0.3, places=6)
        c1100 = recs[("chr21", 1100, "G", ("A",))]
        self.assertAlmostEqual(c1100.info["TVAF"], 0.25, places=6)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(set(vf.header.samples), {"NORMAL", "TUMOR"})

    def test_explicit_names_override_alias_headers(self):
        out = self.tmp / "canonical.vcf"
        proc = run_merge(
            [FIX / "varscan2.vcf"], {"tumor_sample": "mini_T",
                                     "normal_sample": "mini_NC"}, out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini_NC", "mini_T"])
            rec = next(iter(vf))
            self.assertAlmostEqual(rec.samples["mini_T"]["AD_ALT"] / rec.samples["mini_T"]["DP"], 0.3)
            self.assertEqual(rec.samples["mini_NC"]["AD_ALT"], 0)

    def test_ambiguous_header_fails_closed_and_clears_stale_output(self):
        out = self.tmp / "ambiguous.vcf"
        out.write_text("stale previous output\n")
        proc = run_merge([FIX / "ambiguous.vcf"], {}, out)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("cannot determine tumor/normal", proc.stderr)
        self.assertFalse(out.exists())

    def test_missing_explicit_sample_fails_closed(self):
        out = self.tmp / "missing-sample.vcf"
        proc = run_merge(
            [FIX / "Mutect2.vcf"], {"tumor_sample": "nope",
                                    "normal_sample": "mini_NC"}, out,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("configured tumor sample", proc.stderr)
        self.assertFalse(out.exists())
        # Tumor-only merge refuses an unannotated two-sample VCF.
        proc2 = run_merge([FIX / "ambiguous.vcf"], {"tumor_sample": "SAMPLE_A"}, out)
        self.assertNotEqual(proc2.returncode, 0)
        self.assertIn("tumor-only merge expects a single sample column", proc2.stderr)
        self.assertFalse(out.exists())

    def test_unpaired_site_only_and_single_sample(self):
        out = self.tmp / "unpaired.vcf"
        proc = run_merge(
            [FIX / "lofreq.vcf", FIX / "unpaired_single.vcf"],
            {"tumor_sample": "mini2_T"}, out,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        recs = records_by_key(out)
        self.assertIn(("chr21", 1200, "A", ("T",)), recs)
        self.assertIn(("chr21", 1300, "G", ("C",)), recs)
        with pysam.VariantFile(str(out)) as vf:
            self.assertEqual(list(vf.header.samples), ["mini2_T"])
        c1300 = recs[("chr21", 1300, "G", ("C",))]
        self.assertEqual(c1300.info["TDP"], 20)
        self.assertAlmostEqual(c1300.info["TVAF"], 0.25, places=6)
        self.assertEqual(tuple(c1300.samples["mini2_T"]["AD"]), (15, 5))

    def test_rerun_overwrites_stale_output_and_missing_input_fails(self):
        out = self.tmp / "rerun.vcf"
        out.write_text("stale\n")
        proc = run_merge([FIX / "muse.vcf"], {"tumor_sample": "TUMOR",
                                             "normal_sample": "NORMAL"}, out)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        first = out.read_text()
        self.assertIn("chr21\t1100", first)
        self.assertNotIn("stale", first)
        # Rerun with the same input must replace, not append.
        proc2 = run_merge([FIX / "muse.vcf"], {"tumor_sample": "TUMOR",
                                             "normal_sample": "NORMAL"}, out)
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(out.read_text(), first)
        # Missing input fails closed and leaves no stale destination.
        proc3 = run_merge([self.tmp / "missing.vcf"], {}, out)
        self.assertNotEqual(proc3.returncode, 0)
        self.assertFalse(out.exists())


class RenameVcfTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-rename-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)

    def _fixture_vcf(self):
        path = self.tmp / "in.vcf"
        path.write_text(
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=chr21,length=900>\n"
            "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"TUMOR NORMAL words\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"TUMOR allele freq\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
            "chr21\t123\t.\tA\tG\t42.5\tPASS\tNOTE=TUMOR_ANNOTATION;NORMAL_FLAG=1\tGT:AF\t0/1:0.25\t0/0:0.00\n"
        )
        return path

    def test_only_header_samples_renamed_body_untouched(self):
        src = self._fixture_vcf()
        out = self.tmp / "out.vcf"
        proc = subprocess.run(
            [sys.executable, str(ROOT / "scripts/rename_vcf_samples.py"),
             "--input", str(src), "--output", str(out),
             "--rename", "TUMOR=mini_T", "--rename", "NORMAL=mini_NC"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        in_lines = src.read_text().splitlines()
        out_lines = out.read_text().splitlines()
        self.assertEqual(out_lines[-1], in_lines[-1])
        self.assertIn("NOTE=TUMOR_ANNOTATION;NORMAL_FLAG=1", out_lines[-1])
        self.assertEqual(out_lines[-2],
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmini_T\tmini_NC")
        self.assertIn("Description=\"TUMOR NORMAL words\"", out.read_text())

    def test_failure_cases_leave_no_stale_output(self):
        src = self.tmp / "alias.vcf"
        src.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tTUMOR\n"
        )
        out = self.tmp / "bad.vcf"
        out.write_text("stale\n")
        proc = subprocess.run(
            [sys.executable, str(ROOT / "scripts/rename_vcf_samples.py"),
             "--input", str(src), "--output", str(out),
             "--rename", "TUMOR=mini_T", "--rename", "NORMAL=mini_NC"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        proc2 = subprocess.run(
            [sys.executable, str(ROOT / "scripts/rename_vcf_samples.py"),
             "--input", str(src), "--output", str(out),
             "--rename", "SAMPLE_X=mini_X"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
        )
        self.assertNotEqual(proc2.returncode, 0, "missing old sample column must fail")
        self.assertFalse(out.exists())

    def test_all_four_merge_rules_execute_header_only_rename(self):
        rules = rule_harness.rule_map()
        src = self._fixture_vcf()
        bcftools = (
            "#!/usr/bin/env python3\n"
            "import os, sys\n"
            "args = sys.argv[1:]\n"
            "if os.environ.get('STUB_BCFTOOLS_FAIL') == '1':\n"
            "    sys.stderr.write('bcftools failure\\n'); sys.exit(1)\n"
            "if args and args[0] == 'concat':\n"
            "    sys.stdout.buffer.write(open(os.environ['STUB_VCF'], 'rb').read())\n"
            "elif args and args[0] == 'sort':\n"
            "    out = args[args.index('-o') + 1]\n"
            "    open(out, 'wb').write(sys.stdin.buffer.read())\n"
            "else:\n"
            "    sys.stderr.write('unexpected bcftools args: %r\\n' % args); sys.exit(2)\n"
        )
        for name in ("merge_strelka_manta", "merge_strelka_somatic_manta",
                     "merge_strelka_manta_wgs", "merge_strelka_somatic_manta_wgs"):
            with self.subTest(rule=name):
                t = Path(tempfile.mkdtemp(prefix="clindet-renrule-", dir=str(self.tmp)))
                stub = t / "stub"
                stub.mkdir()
                rule_harness.write_stub(stub, "bcftools", bcftools)
                inp = t / "in.vcf"
                shutil.copy(str(src), str(inp))
                out = t / "out.vcf"
                out.parent.mkdir(parents=True, exist_ok=True)
                num_in = 2 if "somatic" in name else 1
                inputs = {i: str(inp) for i in range(num_in)}
                # shell uses {input[0]} and {input[1]}
                shell, _ = rule_harness.render_rule(
                    rules, name, pair_id="mini", inputs=inputs, outputs=[str(out)]
                )
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=stub,
                    extra_env={"STUB_VCF": str(src)},
                )
                self.assertEqual(proc.returncode, 0, proc.stderr)
                out_text = out.read_text()
                self.assertIn("\tmini_T\tmini_NC\n", out_text)
                self.assertIn("NOTE=TUMOR_ANNOTATION;NORMAL_FLAG=1", out_text)
                # failure injection: stale output removed, nonzero
                out.write_text("stale\n")
                proc2 = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=stub,
                    extra_env={"STUB_VCF": str(src), "STUB_BCFTOOLS_FAIL": "1"},
                )
                self.assertNotEqual(proc2.returncode, 0)
                self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
