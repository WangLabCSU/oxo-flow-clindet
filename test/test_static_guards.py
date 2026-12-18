#!/usr/bin/env python3
"""Mutation tests proving each audit static guard fails on regression."""
import copy
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import check_static  # noqa: E402


class StaticGuardMutationTests(unittest.TestCase):
    def setUp(self):
        self.rules = copy.deepcopy(check_static.parse_rules())

    def assert_caught(self, needle):
        errs = check_static.audit_guard_errors(self.rules)
        self.assertTrue(any(needle in e for e in errs),
                        "guard missed mutation %r; errors=%r" % (needle, errs))

    def test_baseline_rules_have_no_guard_errors(self):
        self.assertEqual(check_static.audit_guard_errors(self.rules), [])

    def test_lazy_bwa_index_is_caught(self):
        self.rules["map_reads_tumor"]["shell"] += "\nbwa index {config.reference}\n"
        self.assert_caught("map_reads_tumor lazily runs bwa index")

    def test_inline_target_bed_rewrite_is_caught(self):
        self.rules["call_config_strelka"]["shell"] = (
            "set -euo pipefail\n"
            "rm -f {input.bed}.gz\n"
            "bgzip -kc {input.bed} > {input.bed}.gz\n"
            "tabix -p bed {input.bed}.gz\n"
            "configManta.py --callRegions {input.bed}.gz\n"
        )
        self.assert_caught("call_config_strelka rewrites the shared target BED index")

    def test_global_sed_rename_is_caught(self):
        self.rules["merge_strelka_manta"]["shell"] = (
            'set -euo pipefail\nsed -i "s;TUMOR;x_T;" out.vcf\n'
        )
        self.assert_caught("merge_strelka_manta uses a global sed sample rename")

    def test_star_inline_index_rebuild_is_caught(self):
        self.rules["STAR_1_pass"]["shell"] = (
            "set -euo pipefail\n"
            "STAR --runMode genomeGenerate --genomeDir {config.star_index}\n"
            "echo ok\n"
        )
        self.assert_caught("STAR_1_pass must not rebuild the shared STAR index")

    def test_star_missing_index_dependency_is_caught(self):
        self.rules["STAR_arriba_map"]["block"] = (
            self.rules["STAR_arriba_map"]["block"].replace("STAR_index/.complete", "other")
        )
        self.assert_caught("STAR_arriba_map must depend on STAR_index completion marker")

    def test_trust4_pair_runtime_clone_is_caught(self):
        self.rules["TRUST4_TBCR"]["shell"] += "\ngit clone --no-checkout url dir\n"
        self.assert_caught("TRUST4_TBCR must not clone/checkout")

    def test_missing_merge_sample_params_is_caught(self):
        self.rules["merge_paired_vcf"]["shell"] = (
            "python3 scripts/smk.py --script scripts/merge_caller_vcfs.py ..."
        )
        self.assert_caught("merge_paired_vcf must pass explicit tumor_sample")

    def test_missing_muse_target_filter_is_caught(self):
        self.rules["vcf_norm_muse"]["shell"] = (
            "set -euo pipefail\n"
            "bcftools norm -f {input[1]} {input[0]} -Ou | "
            "bcftools view -e 'FILTER~\"Tier5\"' -Ov -o out\n"
        )
        self.assert_caught("vcf_norm_muse must restrict WES records with bcftools view -T")

    def test_missing_cnv_fixture_gate_is_caught(self):
        self.rules["CNA_ASCAT"]["shell"] = "Rscript scripts/smk.R --script scripts/ascat.R\n"
        self.assert_caught("CNA_ASCAT must pass explicit fixture_fallback")


if __name__ == "__main__":
    unittest.main()
