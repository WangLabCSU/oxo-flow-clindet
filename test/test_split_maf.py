#!/usr/bin/env python3
"""Executed tests for split_maf_snp_indel (upstream common split_maf.R)."""
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import rule_harness  # noqa: E402


class SplitMafTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-splitmaf-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.out = self.tmp / "out"
        self.out.mkdir()
        self.genome = "hg38_chr21"
        self.rules = rule_harness.rule_map()
        self.cfg = {"output_dir": str(self.out), "genome_version": self.genome}
        self.in_dir = self.tmp / "inputs"
        self.in_dir.mkdir()
        self.maf = self.in_dir / "mini.maf"
        self.snp = (self.out / self.genome /
                    "results/maf/paired/mini/split/mini.snp.maf")
        self.indel = (self.out / self.genome /
                      "results/maf/paired/mini/split/mini.indel.maf")

    def run_rule(self, inputs, outputs, env=None):
        shell, _ = rule_harness.render_rule(
            self.rules, "split_maf_snp_indel", config=self.cfg, pair_id="mini",
            inputs=inputs, outputs=outputs,
        )
        for p in outputs:
            Path(p).parent.mkdir(parents=True, exist_ok=True)
        return rule_harness.run_shell(shell, cwd=ROOT, extra_env=env)

    @staticmethod
    def tsv_rows(path):
        lines = Path(path).read_text().splitlines()
        comments = [l for l in lines if l.startswith("#")]
        data = [l for l in lines if l and not l.startswith("#")]
        header = data[0].split("\t") if data else []
        rows = [l.split("\t") for l in data[1:]]
        return comments, header, rows

    def test_split_numeric_comments_rerun_and_zero_categories(self):
        self.maf.write_text(
            "#version 2.4\n"
            "#Hugo_Symbol\tChromosome\n"
            "Variant_Type\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "SNP\tchr21\t100\tmini_T\n"
            "SNP\tchr21\t200\tmini_T\n"
            "INS\tchr21\t300\tmini_T\n"
            "DEL\tchr21\t400\tmini_T\n"
            "DNP\tchr21\t500\tmini_T\n")
        self.snp.parent.mkdir(parents=True, exist_ok=True)
        self.snp.write_text("stale-snp\n")
        self.indel.write_text("stale-indel\n")
        proc = self.run_rule({"maf": str(self.maf)},
                             [str(self.snp), str(self.indel)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        snp_comments, snp_header, snp_rows = self.tsv_rows(self.snp)
        ind_comments, ind_header, ind_rows = self.tsv_rows(self.indel)
        self.assertEqual(snp_comments, ["#version 2.4", "#Hugo_Symbol\tChromosome"])
        self.assertEqual(ind_comments, ["#version 2.4", "#Hugo_Symbol\tChromosome"])
        self.assertEqual(snp_header,
                         ["Variant_Type", "Chromosome", "Start_Position",
                          "Tumor_Sample_Barcode"])
        self.assertEqual(ind_header, snp_header)
        self.assertEqual(len(snp_rows), 2)
        self.assertEqual(sorted(int(r[2]) for r in snp_rows), [100, 200])
        self.assertTrue(all(r[0] == "SNP" for r in snp_rows))
        self.assertEqual(len(ind_rows), 2)
        self.assertEqual(sorted(int(r[2]) for r in ind_rows), [300, 400])
        self.assertEqual(sorted(r[0] for r in ind_rows), ["DEL", "INS"])
        # DNP row is in neither split output
        self.assertNotIn("chr21\t500", self.snp.read_text())
        self.assertNotIn("chr21\t500", self.indel.read_text())

        # rerun replaces stale outputs with fresh content
        self.maf.write_text(
            "Variant_Type\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "SNP\tchr21\t700\tmini_T\n"
            "DEL\tchr21\t800\tmini_T\n")
        proc = self.run_rule({"maf": str(self.maf)},
                             [str(self.snp), str(self.indel)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        _, _, snp_rows = self.tsv_rows(self.snp)
        _, _, ind_rows = self.tsv_rows(self.indel)
        self.assertEqual([int(r[2]) for r in snp_rows], [700])
        self.assertEqual([int(r[2]) for r in ind_rows], [800])
        self.assertNotIn("stale", self.snp.read_text() + self.indel.read_text())

        # legitimate zero-category output still publishes header-only MAF
        self.maf.write_text(
            "Variant_Type\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "SNP\tchr21\t900\tmini_T\n")
        proc = self.run_rule({"maf": str(self.maf)},
                             [str(self.snp), str(self.indel)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        _, _, snp_rows = self.tsv_rows(self.snp)
        _, ind_header, ind_rows = self.tsv_rows(self.indel)
        self.assertEqual([int(r[2]) for r in snp_rows], [900])
        self.assertEqual(ind_header[0], "Variant_Type")
        self.assertEqual(ind_rows, [])
        self.assertTrue(self.indel.stat().st_size > 0)
        # input directory untouched
        self.assertEqual(sorted(p.name for p in self.in_dir.iterdir()),
                         ["mini.maf"])

    def test_split_without_comments_keeps_header(self):
        self.maf.write_text(
            "Variant_Type\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "SNP\tchr21\t10\tmini_T\n"
            "INS\tchr21\t20\tmini_T\n")
        proc = self.run_rule({"maf": str(self.maf)},
                             [str(self.snp), str(self.indel)])
        self.assertEqual(proc.returncode, 0, proc.stderr)
        snp_comments, snp_header, snp_rows = self.tsv_rows(self.snp)
        ind_comments, ind_header, ind_rows = self.tsv_rows(self.indel)
        self.assertEqual(snp_comments, [])
        self.assertEqual(ind_comments, [])
        self.assertEqual(snp_header[0], "Variant_Type")
        self.assertEqual(ind_header[0], "Variant_Type")
        self.assertEqual([int(r[2]) for r in snp_rows], [10])
        self.assertEqual([int(r[2]) for r in ind_rows], [20])

    def test_split_missing_or_empty_output_fails_closed(self):
        self.maf.write_text(
            "Variant_Type\tChromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "SNP\tchr21\t100\tmini_T\n")
        base_path = os.environ["PATH"]
        # Stub Rscript exits 0 without writing either output.
        missing_bin = self.tmp / "stub_missing"
        missing_bin.mkdir()
        stub = missing_bin / "Rscript"
        stub.write_text("#!/usr/bin/env bash\nexit 0\n")
        stub.chmod(0o755)
        self.snp.parent.mkdir(parents=True, exist_ok=True)
        self.snp.write_text("stale-snp\n")
        self.indel.write_text("stale-indel\n")
        proc = self.run_rule(
            {"maf": str(self.maf)}, [str(self.snp), str(self.indel)],
            env={"PATH": str(missing_bin) + os.pathsep + base_path})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("ERROR: split_maf_snp_indel produced no SNP/indel MAF",
                      proc.stderr)
        self.assertFalse(self.snp.exists())
        self.assertFalse(self.indel.exists())

        # Stub Rscript writes a non-empty SNP MAF but an empty indel MAF.
        partial_bin = self.tmp / "stub_partial"
        partial_bin.mkdir()
        stub = partial_bin / "Rscript"
        stub.write_text(
            "#!/usr/bin/env bash\n"
            "out_snp=\"\"; out_indel=\"\"; prev=\"\"\n"
            "for a in \"$@\"; do\n"
            "  case \"$prev\" in snp) out_snp=\"$a\";; indel) out_indel=\"$a\";; esac\n"
            "  prev=\"$a\"\n"
            "done\n"
            "printf 'header\\n' > \"$out_snp\"\n"
            ": > \"$out_indel\"\n"
            "exit 0\n")
        stub.chmod(0o755)
        self.snp.write_text("stale-snp\n")
        self.indel.write_text("stale-indel\n")
        proc = self.run_rule(
            {"maf": str(self.maf)}, [str(self.snp), str(self.indel)],
            env={"PATH": str(partial_bin) + os.pathsep + base_path})
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("ERROR: split_maf_snp_indel produced no SNP/indel MAF",
                      proc.stderr)
        self.assertFalse(self.snp.exists())
        self.assertFalse(self.indel.exists())

    def test_split_failures_clear_stale_and_fail_closed(self):
        # missing Variant_Type column
        self.maf.write_text(
            "Chromosome\tStart_Position\tTumor_Sample_Barcode\n"
            "chr21\t100\tmini_T\n")
        self.snp.parent.mkdir(parents=True, exist_ok=True)
        self.snp.write_text("stale-snp\n")
        self.indel.write_text("stale-indel\n")
        proc = self.run_rule({"maf": str(self.maf)},
                             [str(self.snp), str(self.indel)])
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("Variant_Type column not found", proc.stderr)
        self.assertFalse(self.snp.exists())
        self.assertFalse(self.indel.exists())
        # missing input file
        self.snp.write_text("stale-snp\n")
        self.indel.write_text("stale-indel\n")
        missing = self.in_dir / "missing.maf"
        proc = self.run_rule({"maf": str(missing)},
                             [str(self.snp), str(self.indel)])
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(self.snp.exists())
        self.assertFalse(self.indel.exists())


if __name__ == "__main__":
    unittest.main()
