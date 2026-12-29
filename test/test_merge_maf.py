#!/usr/bin/env python3
"""Real-Rscript tests for merge_maf.R through the real rule shells.

These execute scripts/smk.R + scripts/merge_maf.R (no stub Rscript) for all
five MAF merge rules: normal numeric merge, zero-variant/header-only inputs
(the live VEP-branch failure), rerun/stale cleanup, and fail-closed malformed
input behavior.
"""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402

MAF_HEADER = [
    "Chromosome", "Start_Position", "End_Position", "Reference_Allele",
    "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification",
    "all_effects", "FILTER", "AF", "gnomAD_AF", "t_depth", "t_alt_count",
    "n_depth", "n_alt_count", "Tumor_Sample_Barcode",
]


def maf_line(chrom, start, ref, alt, vtype, classification, effects,
             flt, af, gnomad, td, ta, nd, na, sample="mini_T", extra=None):
    vals = [
        chrom, str(start), str(start + len(ref) - 1), ref, alt, vtype,
        classification, effects, flt, str(af), str(gnomad), str(td),
        str(ta), str(nd), str(na), sample,
    ]
    if extra:
        vals.extend(extra)
    return "\t".join(vals)


class MafMergeRealRscriptTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-mergemaf-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.cfg = {"output_dir": str(self.out), "genome_version": self.genome}
        self.in_dir = self.tmp / "inputs"
        self.in_dir.mkdir()
        self.outputs = {
            "merge_paired_maf": (self.out / self.genome /
                                 "results/maf/paired/mini/merge/mini.maf"),
            "merge_unpaired_maf": (self.out / self.genome /
                                   "results/maf/unpaired/mini/merge/mini.maf"),
            "merge_paired_germ_maf": (self.out / self.genome /
                                      "results/maf_germline/paired/mini/merge/mini.maf"),
            "merge_paired_germ_maf_no_caveman": (self.out / self.genome /
                                                 "results/maf_germline/paired/mini/merge/mini.maf"),
            "merge_rna_maf": (self.out / self.genome /
                              "results/mut/maf/mini/merge/mini.maf"),
        }

    def write_maf(self, name, rows, header=MAF_HEADER,
                  comment="#version 2.4"):
        p = self.in_dir / name
        p.parent.mkdir(parents=True, exist_ok=True)
        text = ((comment + "\n") if comment else "") + "\t".join(header) + "\n"
        if rows:
            text += "\n".join(rows) + "\n"
        p.write_text(text)
        return p

    def run_rule(self, rule, mafs, extra_env=None):
        inputs = {("maf%d" % (i + 1)): str(p) for i, p in enumerate(mafs)}
        out = self.outputs[rule]
        shell, _ = rule_harness.render_rule(
            self.rules, rule, config=self.cfg, pair_id="mini",
            inputs=inputs, outputs=[str(out)],
        )
        out.parent.mkdir(parents=True, exist_ok=True)
        return rule_harness.run_shell(shell, cwd=ROOT, extra_env=extra_env)

    @staticmethod
    def read_tsv(path):
        lines = Path(path).read_text().splitlines()
        self_header = lines[0].split("\t") if lines else []
        rows = [l.split("\t") for l in lines[1:] if l]
        return self_header, rows

    def test_zero_row_header_only_inputs_publish_valid_union_maf(self):
        # Live VEP branch failure: all per-caller MAFs are header-only.
        header1 = MAF_HEADER
        header2 = MAF_HEADER + ["extra_caller_col"]
        maf1 = self.write_maf("paired/a.vcf.maf", [], header=header1)
        maf2 = self.write_maf("paired/b.vcf.maf", [], header=header2)
        out = self.outputs["merge_paired_maf"]
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale-merge-output\n")
        proc = self.run_rule("merge_paired_maf", [maf1, maf2])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        header, rows = self.read_tsv(out)
        self.assertEqual(rows, [])
        self.assertTrue(out.stat().st_size > 0)
        for col in ("Chromosome", "Start_Position", "End_Position",
                    "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Type",
                    "all_effects", "caller", "FILTER", "t_vaf", "n_vaf",
                    "Tumor_Sample_Barcode", "extra_caller_col"):
            self.assertIn(col, header, header)
        self.assertNotIn("stale-merge-output", out.read_text())
        # Deterministic rerun over existing header-only output.
        proc2 = self.run_rule("merge_paired_maf", [maf1, maf2])
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertEqual(out.read_text(), "\n".join(
            ["\t".join(header)] + ["\t".join(r) for r in rows]) + "\n")
        # Downstream split_maf_snp_indel accepts the header-only merged MAF.
        snp = (self.out / self.genome /
               "results/maf/paired/mini/split/mini.snp.maf")
        indel = (self.out / self.genome /
                 "results/maf/paired/mini/split/mini.indel.maf")
        split_shell, _ = rule_harness.render_rule(
            self.rules, "split_maf_snp_indel", config=self.cfg, pair_id="mini",
            inputs={"maf": str(out)}, outputs=[str(snp), str(indel)],
        )
        snp.parent.mkdir(parents=True, exist_ok=True)
        proc_split = rule_harness.run_shell(split_shell, cwd=ROOT)
        self.assertEqual(proc_split.returncode, 0, proc_split.stderr)
        self.assertTrue(snp.stat().st_size > 0)
        self.assertTrue(indel.stat().st_size > 0)
        self.assertEqual(snp.read_text().splitlines()[0].split("\t")[0],
                         "Chromosome")

    def test_all_five_merge_rules_zero_row_and_numeric_success(self):
        rows_a = [
            maf_line("chr21", 100, "A", "G", "SNP", "Missense_Mutation",
                     "missense_variant", "PASS", 0.05, 0.001, 100, 20, 100, 1),
            maf_line("chr21", 300, "C", "T", "SNP", "Silent",
                     "synonymous_variant", "PASS", 0.06, 0.002, 50, 3, 50, 0),
        ]
        rows_b = [
            maf_line("chr21", 100, "A", "G", "SNP", "Missense_Mutation",
                     "missense_variant", "PASS", 0.04, 0.001, 100, 30, 100, 2),
            maf_line("chr21", 500, "G", "A", "SNP", "Intron",
                     "intron_variant", "PASS", 0.05, 0.001, 100, 40, 100, 1),
        ]
        for i, (rule, _out) in enumerate(self.outputs.items()):
            with self.subTest(rule=rule):
                d = self.in_dir / ("%s-%d" % (rule, i))
                a = self.write_maf(d.name + "/a.vcf.maf", rows_a)
                b = self.write_maf(d.name + "/b.vcf.maf", rows_b)
                # zero-row path for this rule
                empty_a = self.write_maf(d.name + "-zero/a.vcf.maf", [])
                empty_b = self.write_maf(d.name + "-zero/b.vcf.maf", [])
                out = self.outputs[rule]
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_text("stale\n")
                proc_z = self.run_rule(rule, [empty_a, empty_b])
                self.assertEqual(proc_z.returncode, 0, proc_z.stderr)
                h_z, r_z = self.read_tsv(out)
                self.assertEqual(r_z, [])
                self.assertIn("Variant_Type", h_z)
                # normal numeric path
                proc = self.run_rule(rule, [a, b])
                self.assertEqual(proc.returncode, 0, proc.stderr)
                header, rows = self.read_tsv(out)
                self.assertEqual(len(rows), 2, rows)
                by_pos = {int(r[header.index("Start_Position")]): r
                          for r in rows}
                self.assertEqual(set(by_pos), {100, 300})
                row100 = by_pos[100]
                self.assertEqual(
                    row100[header.index("Tumor_Seq_Allele2")], "G")
                # duplicate at 100 resolved to the higher t_vaf (b: 0.30)
                self.assertAlmostEqual(
                    float(row100[header.index("t_vaf")]), 0.30, places=6)
                self.assertIn("b", row100[header.index("caller")])
                self.assertEqual(
                    row100[header.index("Tumor_Sample_Barcode")], "mini_T")
                self.assertNotIn("total", header)
                self.assertNotIn("stale", out.read_text())

    def test_malformed_or_missing_input_fails_closed_and_clears_stale(self):
        # Header-only input missing required downstream columns fails closed
        # rather than publishing an unusable header-only MAF.
        bad = self.write_maf(
            "bad/missing_chrom.vcf.maf", [],
            header=["Tumor_Sample_Barcode", "Bogus"])
        out = self.outputs["merge_paired_maf"]
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("stale\n")
        proc_bad = self.run_rule("merge_paired_maf", [bad])
        self.assertNotEqual(proc_bad.returncode, 0)
        self.assertFalse(out.exists())
        self.assertIn("missing required columns", proc_bad.stderr)
        # A non-empty MAF missing any column the merge script reads must fail
        # closed instead of filtering on a zero-length vector and silently
        # publishing a header-only "zero-variant" MAF.
        base_row = maf_line(
            "chr21", 100, "A", "G", "SNP", "Missense_Mutation",
            "missense_variant", "PASS", 0.05, 0.001, 100, 20, 100, 1)
        contract_cols = (
            "Chromosome", "Start_Position", "End_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification",
            "all_effects", "FILTER", "AF", "t_depth", "t_alt_count",
            "n_depth", "n_alt_count",
        )
        for col in contract_cols:
            with self.subTest(nonempty_missing=col):
                header = [c for c in MAF_HEADER if c != col]
                vals = [v for c, v in zip(MAF_HEADER, base_row.split("\t"))
                        if c != col]
                bad_row = self.write_maf(
                    "missing-col-%s/x.vcf.maf" % col, ["\t".join(vals)],
                    header=header)
                out.write_text("stale\n")
                proc_col = self.run_rule("merge_paired_maf", [bad_row])
                self.assertNotEqual(proc_col.returncode, 0, col)
                self.assertFalse(out.exists(), col)
                self.assertIn("missing required columns", proc_col.stderr)
                self.assertIn(col, proc_col.stderr)
        # Neither gnomAD_AF nor gnomADe_AF is also malformed/fail-closed.
        with self.subTest(nonempty_missing="gnomAD_AF|gnomADe_AF"):
            header = [c for c in MAF_HEADER if c != "gnomAD_AF"]
            vals = [v for c, v in zip(MAF_HEADER, base_row.split("\t"))
                    if c != "gnomAD_AF"]
            bad_g = self.write_maf(
                "missing-col-gnomad/x.vcf.maf", ["\t".join(vals)],
                header=header)
            out.write_text("stale\n")
            proc_g = self.run_rule("merge_paired_maf", [bad_g])
            self.assertNotEqual(proc_g.returncode, 0)
            self.assertFalse(out.exists())
            self.assertIn("missing required columns", proc_g.stderr)
            self.assertIn("gnomAD_AF|gnomADe_AF", proc_g.stderr)
        # VEP 114 replaces gnomAD_AF with gnomADe_AF; that alternative must
        # pass the contract and merge normally.
        with self.subTest(gnomad_alias="gnomADe_AF"):
            header = [("gnomADe_AF" if c == "gnomAD_AF" else c)
                      for c in MAF_HEADER]
            alias = self.write_maf(
                "gnomade-alias/x.vcf.maf", [base_row], header=header)
            out.write_text("stale\n")
            proc_alias = self.run_rule("merge_paired_maf", [alias])
            self.assertEqual(proc_alias.returncode, 0, proc_alias.stderr)
            h_alias, r_alias = self.read_tsv(out)
            self.assertEqual(len(r_alias), 1, r_alias)
            self.assertIn("gnomADe_AF", h_alias)
            self.assertNotIn("gnomAD_AF", h_alias)
        # Comment-only input (no column header) and an empty file both fail
        # closed instead of publishing an unusable or stale MAF.
        for name, text in (("comment-only.vcf.maf", "#version 2.4\n"),
                           ("empty.vcf.maf", "")):
            bad_hdr = self.in_dir / name
            bad_hdr.write_text(text)
            out.write_text("stale\n")
            proc_hdr = self.run_rule("merge_paired_maf", [bad_hdr])
            self.assertNotEqual(proc_hdr.returncode, 0, name)
            self.assertFalse(out.exists(), name)
        # Missing input file fails closed and clears any stale output.
        out.write_text("stale\n")
        missing = self.in_dir / "does-not-exist.vcf.maf"
        proc = self.run_rule("merge_paired_maf", [missing])
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(out.exists())
        self.assertIn("does-not-exist.vcf.maf", proc.stderr)


if __name__ == "__main__":
    unittest.main()
