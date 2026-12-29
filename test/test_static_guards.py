#!/usr/bin/env python3
"""Mutation tests proving each audit static guard fails on regression."""
import copy
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import check_static  # noqa: E402
import check_exec_trace  # noqa: E402
import rule_harness  # noqa: E402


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

    def test_placeholder_tool_log_is_caught(self):
        log_rules = check_static.CONFIG_DIR_RULES | {"CM_call",
                                                      "STAR_arriba_map"}
        for name in sorted(log_rules):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = "set -euo pipefail\ntouch {output[0]}\n"
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s still creates a placeholder tool log output" % name) in e
                    for e in errs), errs)
        # Removing the non-empty log validation must also be caught for every
        # Manta/Strelka config rule and CM_call.
        for name in sorted(check_static.CONFIG_DIR_RULES | {"CM_call"}):
            with self.subTest(rule=name, mutation="non-empty-check"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    '[ -s "$LOG" ]', "true")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must capture real tool output" % name) in e
                    for e in errs), errs)

    def test_any_rule_touch_output_placeholder_is_caught(self):
        # The all-rules sweep rejects touch outputs outside the aggregator
        # .done markers and CM_cnv's documented empty CNV beds (e.g. RNA rules).
        for name in ("STAR_mut_map", "fastp_trim", "STAR_arriba_map"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = "set -euo pipefail\ntouch {output[0]}\n"
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s creates an empty placeholder output via touch" % name) in e or
                    ("%s still creates a placeholder tool log output" % name) in e
                    for e in errs), errs)

    def test_manta_masked_failure_mutation_is_caught(self):
        for name in sorted(check_static.CONFIG_DIR_RULES):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                m = re.search(
                    r'(?ms)^if ! \{(?P<cmd>[^\n]+)\} >"\$LOG" 2>&1; then\n'
                    r'.*?^fi$', src)
                self.assertIsNotNone(m, name)
                cmd = m.group("cmd").strip().rstrip(";")
                masked = (src[:m.start()] + "{ " + cmd +
                          '; } >"$LOG" 2>&1 || true' + src[m.end():])
                rules[name]["shell"] = masked
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must wrap config+runWorkflow" % name) in e or
                    ("%s must not mask tool failures" % name) in e
                    for e in errs), errs)

    def test_manta_empty_log_and_cleanup_mutations_are_caught(self):
        for name in sorted(check_static.CONFIG_DIR_RULES):
            with self.subTest(rule=name, mutation="empty-log-guard"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                line = re.search(r'(?m)^\[ -s "\$LOG" \] \|\| .*$', src)
                self.assertIsNotNone(line, name)
                rules[name]["shell"] = src.replace(line.group(0), "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must fail closed when the captured log is empty" % name)
                    in e for e in errs), errs)
            with self.subTest(rule=name, mutation="failure-cleanup"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                self.assertIn('    rm -f "$LOG"\n', src)
                rules[name]["shell"] = src.replace(
                    '    rm -f "$LOG"\n', "    :\n", 1)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must wrap config+runWorkflow" % name) in e or
                    ("%s must clear stale/failed/empty logs" % name) in e
                    for e in errs), errs)

    def test_rundir_dotdot_guard_rejects_components_accepts_substrings(self):
        """Execute the real guard case-statement against accept/reject path
        tables: whole '..' components are refused, '..' substrings and other
        dot names are accepted."""
        names = sorted(check_static.CONFIG_DIR_RULES)
        for name in names:
            with self.subTest(rule=name):
                src = self.rules[name]["shell"]
                line = re.search(
                    r'(?m)^case "\$RUN_DIR" in \.\.\|\.\./\*\|\*/\.\.\|'
                    r'\*/\.\./\*\) .*$', src)
                self.assertIsNotNone(line, name)
                self.assertIn(
                    check_static.RUN_DIR_DOTDOT_COMPONENT_GUARD,
                    line.group(0), name)
                script = ('RUN_DIR=$1\n' + line.group(0) + '\necho ACCEPT\n')
                reject = ["..", "../out", "/..", "/../x", "a/..", "a/../b",
                          "a/../", "/a/../b", "pair/../evil/Manta", "a//.."]
                accept = ["/scratch/run..1", "run..1", "a..b", "..foo",
                          "foo/..bar", "a/.../b", "a/.",
                          "/out/hg38_chr21/results/vcf/paired/mini/Manta",
                          "/scratch/weird..dir/hg38_chr21/results/vcf/"
                          "paired/mini/Manta"]
                for p in reject:
                    out = subprocess.run(
                        ["bash", "-c", script, "guardprobe", p],
                        capture_output=True, text=True)
                    self.assertNotEqual(out.returncode, 0,
                                        "%s: %r accepted" % (name, p))
                    self.assertNotIn("ACCEPT", out.stdout,
                                     "%s: %r accepted" % (name, p))
                for p in accept:
                    out = subprocess.run(
                        ["bash", "-c", script, "guardprobe", p],
                        capture_output=True, text=True)
                    self.assertEqual(out.returncode, 0,
                                     "%s: %r rejected: %s" % (
                                         name, p, out.stderr.strip()))
                    self.assertEqual(out.stdout.strip(), "ACCEPT",
                                     "%s: %r rejected" % (name, p))

    def test_manta_cleanup_safety_mutations_are_caught(self):
        for name in sorted(check_static.CONFIG_DIR_RULES):
            with self.subTest(rule=name, mutation="direct-rm"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                m = re.search(r'(?m)^RUN_DIR="([^"]+)"$', src)
                self.assertIsNotNone(m, name)
                safe_block = re.search(
                    r'(?ms)^RUN_DIR="[^"]+"\n'
                    r'case "\$RUN_DIR" in \*/results/.*?\n'
                    r'case "\$RUN_DIR" in \.\.\|\.\./\*\|\*/\.\.\|\*/\.\./\*\) .*?\n'
                    r'rm -rf -- "\$RUN_DIR"$', src)
                self.assertIsNotNone(safe_block, name)
                rules[name]["shell"] = src.replace(
                    safe_block.group(0), "rm -rf " + m.group(1))
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s lacks quoted RUN_DIR cleanup variable" % name) in e or
                    ("%s uses an unguarded literal rm -rf" % name) in e
                    for e in errs), errs)
            with self.subTest(rule=name, mutation="no-dotdot-guard"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                mutated = re.sub(
                    r'(?m)^case "\$RUN_DIR" in \.\.\|\.\./\*\|\*/\.\.\|\*/\.\./\*\) .*\n',
                    "", src)
                self.assertNotEqual(mutated, src, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s RUN_DIR guard does not reject '..' path components" % name) in e
                    for e in errs), errs)
            with self.subTest(rule=name, mutation="broad-substring-guard"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                guard_line = re.search(
                    r'(?m)^case "\$RUN_DIR" in \.\.\|\.\./\*\|\*/\.\.\|\*/\.\./\*\) .*\n',
                    src)
                self.assertIsNotNone(guard_line, name)
                broad = ('case "$RUN_DIR" in *..*) echo "broad substring guard" '
                         '>&2; exit 1 ;; esac\n')
                rules[name]["shell"] = src.replace(
                    guard_line.group(0), broad)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    "must not use the over-broad *..* substring" in e
                    for e in errs), errs)
            with self.subTest(rule=name, mutation="unquoted-rm"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                rules[name]["shell"] = src.replace(
                    'rm -rf -- "$RUN_DIR"', 'rm -rf $RUN_DIR')
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must clear its runDir via guarded" % name) in e
                    for e in errs), errs)

    def test_metadata_readme_and_output_tree_guards_catch_regressions(self):
        import json
        meta = json.loads((check_static.ROOT / "metadata.json").read_text())
        rules = copy.deepcopy(check_static.parse_rules())
        self.assertEqual(check_static.metadata_contract_errors(meta, rules), [])
        self.assertEqual(check_static.readme_contract_errors(rules), [])
        self.assertEqual(check_static.outputs_tree_errors(rules), [])

        bad_meta = copy.deepcopy(meta)
        bad_meta["description"] = bad_meta["description"].replace(
            "Default WES runs use skip_caveman=false",
            "Default WES runs use skip_caveman=true")
        errs = check_static.metadata_contract_errors(bad_meta, rules)
        self.assertTrue(any("default skip_caveman=false" in e for e in errs), errs)
        bad_meta = copy.deepcopy(meta)
        bad_meta["description"] += " bench tx-ubuntu"
        errs = check_static.metadata_contract_errors(bad_meta, rules)
        self.assertTrue(any("host/internal jargon" in e for e in errs), errs)
        bad_meta = copy.deepcopy(meta)
        bad_meta["installation"]["requirements"] = [
            r for r in bad_meta["installation"]["requirements"]
            if not ("conda" in r.lower() and "mamba" in r.lower()
                    and "PATH" in r)
        ]
        errs = check_static.metadata_contract_errors(bad_meta, rules)
        self.assertTrue(any("conda or mamba on PATH" in e for e in errs), errs)
        bad_rules = copy.deepcopy(rules)
        bad_rules["isofox_call"]["block"] = bad_rules["isofox_call"]["block"].replace(
            'memory = "36000M"', 'memory = "30000M"')
        errs = check_static.metadata_contract_errors(meta, bad_rules)
        self.assertTrue(any("headroom" in e for e in errs), errs)
        bad_meta = copy.deepcopy(meta)
        bad_meta["excluded"] = [
            e for e in bad_meta["excluded"] if "bicseq2_norm.sh" not in e]
        errs = check_static.metadata_contract_errors(bad_meta, rules)
        self.assertTrue(any("concrete BIC-seq2" in e for e in errs), errs)
        bad_meta = copy.deepcopy(meta)
        bad_meta["excluded"] = [
            e for e in bad_meta["excluded"] if "{outpur.output_dir}" not in e]
        errs = check_static.metadata_contract_errors(bad_meta, rules)
        self.assertTrue(any("concrete orange/bamMetrics" in e for e in errs), errs)
        self.assertEqual(check_static.excluded_docs_contract_errors(), [])
        import tempfile
        from unittest import mock
        with tempfile.TemporaryDirectory() as td:
            td_path = check_static.Path(td)
            (td_path / "docs").mkdir()
            (td_path / "docs/not_ported.md").write_text(
                (check_static.ROOT / "docs/not_ported.md").read_text().replace(
                    "esvee_v1.0-rc.5.jar", "esvee.jar"))
            (td_path / "docs/fidelity.md").write_text(
                (check_static.ROOT / "docs/fidelity.md").read_text())
            with mock.patch.object(check_static, "ROOT", td_path):
                errs = check_static.excluded_docs_contract_errors()
            self.assertTrue(any("concrete esvee" in e for e in errs), errs)
            (td_path / "docs/not_ported.md").write_text(
                (check_static.ROOT / "docs/not_ported.md").read_text())
            (td_path / "docs/fidelity.md").write_text(
                (check_static.ROOT / "docs/fidelity.md").read_text().replace(
                    "hmftools-pave", "container"))
            with mock.patch.object(check_static, "ROOT", td_path):
                errs = check_static.excluded_docs_contract_errors()
            self.assertTrue(any("concrete orange/bamMetrics" in e for e in errs), errs)
        errs = check_static.metadata_contract_errors(
            meta, rules, main_text=(check_static.ROOT / "main.oxoflow").read_text().replace(
                "skip_caveman = false", "skip_caveman = true"))
        self.assertTrue(any("skip_caveman = false" in e for e in errs), errs)

        readme = (check_static.ROOT / "README.md").read_text()
        bad_readme = readme.replace(
            "## Installation\n\n### Prerequisites: conda or mamba",
            "## Installation\n\n### Setup")
        errs = check_static.readme_contract_errors(rules, bad_readme)
        self.assertTrue(any("conda/mamba Prerequisites" in e for e in errs), errs)
        bad_readme = readme.replace("[Requirements](#3-requirements)",
                                    "[Requirements](#requirements)")
        errs = check_static.readme_contract_errors(rules, bad_readme)
        self.assertTrue(any("#requirements anchor" in e for e in errs), errs)
        bad_readme = readme.replace("`target_bed` (required by", "`target_bed` (WES) (required by")
        errs = check_static.readme_contract_errors(rules, bad_readme)
        self.assertTrue(any("scope target_bed to WES" in e for e in errs), errs)
        bad_readme = readme.replace("arriba_blacklist", "arriba_keys")
        errs = check_static.readme_contract_errors(rules, bad_readme)
        self.assertTrue(any("arriba_blacklist" in e for e in errs), errs)
        bad_readme = readme.replace(
            "│   ├── vcf_norm/paired/{pair_id}/*.vcf   # normalized somatic VCFs\n",
            "│   ├── vcf_norm/unpaired/{pair_id}/*.vcf # normalized tumor-only VCFs\n"
            "│   ├── vcf_norm/paired/{pair_id}/*.vcf   # normalized somatic VCFs\n")
        errs = check_static.outputs_tree_errors(rules, bad_readme)
        self.assertTrue(any("vcf_norm/unpaired" in e for e in errs), errs)
        bad_readme = readme.replace(
            "│   ├── maf/unpaired/{pair_id}/           # tumor-only MAF tail (VEP gate)\n",
            "│   ├── maf/unpaired/{pair_id}/           # tumor-only MAF tail (VEP gate)\n"
            "│   ├── maf/rna/{pair_id}/                # RNA MAF tail (VEP gate)\n")
        errs = check_static.outputs_tree_errors(rules, bad_readme)
        self.assertTrue(any("maf/rna" in e for e in errs), errs)
        # Strengthened expansion contract: every brace alternative needs a
        # producer. Reintroducing the old paired|unpaired x {T,NC} shorthand
        # documents a nonexistent unpaired -NC path and must be flagged even
        # though the -T sibling has one (the old any-expansion logic passed).
        bad_readme = readme.replace(
            "│   ├── mapped/unpaired/{pair_id}-T.sorted.bam"
            "    # tumor-only: no -NC mate\n",
            "│   ├── mapped/unpaired/{pair_id}-{T,NC}.sorted.bam\n")
        errs = check_static.outputs_tree_errors(rules, bad_readme)
        self.assertTrue(any(
            "mapped/unpaired/{pair_id}-NC.sorted.bam" in e for e in errs), errs)
        self.assertFalse(any(
            "mapped/unpaired/{pair_id}-T.sorted.bam" in e for e in errs), errs)

    def test_cm_call_fail_closed_mutations_are_caught(self):
        rules = copy.deepcopy(check_static.parse_rules())
        src = rules["CM_call"]["shell"]
        m = re.search(
            r'(?ms)^if ! caveman\.pl (?P<cmd>[^\n]+) >"\$LOG" 2>&1; then\n'
            r'.*?^fi$', src)
        self.assertIsNotNone(m)
        masked = (src[:m.start()] + "caveman.pl " + m.group("cmd").strip() +
                  ' >"$LOG" 2>&1 || true' + src[m.end():])
        rules["CM_call"]["shell"] = masked
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "CM_call must wrap caveman.pl" in e or
            "CM_call must not mask tool failures" in e for e in errs), errs)

    def test_star_arriba_map_log_guard_mutations_are_caught(self):
        base = copy.deepcopy(check_static.parse_rules())
        star = base["STAR_arriba_map"]["shell"]

        def mutate(needle, replacement, expected):
            rules = copy.deepcopy(base)
            self.assertIn(needle, rules["STAR_arriba_map"]["shell"])
            rules["STAR_arriba_map"]["shell"] = star.replace(
                needle, replacement)
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(expected in e for e in errs), errs)

        mutate('>"$LOG_TMP" 2>&1', '>/dev/null 2>&1',
               "STAR_arriba_map must run its tools in a fail-closed")
        mutate('[ -s "$LOG_TMP" ] ||', "true ||",
               "STAR_arriba_map must fail closed when the captured log is empty")
        mutate('mv -f "$PUB_TMP" "$LOG"', ":",
               "STAR_arriba_map must atomically publish")
        mutate('if [ -s "$LOG_TMP" ]; then cat "$LOG_TMP" >&2; fi', ":",
               "STAR_arriba_map must print captured diagnostics")
        mutate('[ -s "$LOG" ] ||', "true ||",
               "STAR_arriba_map must validate the published log is non-empty")
        rules = copy.deepcopy(base)
        rules["STAR_arriba_map"]["shell"] = star + "\ntrue || true\n"
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "STAR_arriba_map must not mask tool failures" in e for e in errs), errs)

    def test_bundled_bwa_mr_flag_is_caught(self):
        rules = copy.deepcopy(check_static.parse_rules())
        rules["map_reads_tumor"]["shell"] = rules["map_reads_tumor"]["shell"].replace(
            "-M -R", "-MR")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "map_reads_tumor must pass bwa -M and -R as separate flags" in e
            for e in errs), errs)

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

    def test_symlink_rules_fail_closed_input_guard_is_caught(self):
        for name in ("reference_index", "known_sites_index",
                     "recal_link_normal", "recal_link_tumor",
                     "recal_link_tumor_unpaired", "link_bam"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = re.sub(
                    r"^\[ -s \{input\.[^\n]+\n", "", rules[name]["shell"],
                    count=1, flags=re.M)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must fail closed on missing/empty inputs" % name) in e
                    for e in errs), errs)

    def test_symlink_rules_quoted_realpath_guard_is_caught(self):
        for name in ("reference_index", "known_sites_index",
                     "recal_link_normal", "recal_link_tumor",
                     "recal_link_tumor_unpaired", "link_bam"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    '"$(realpath', "$(realpath")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must quote realpath paths when linking" % name) in e
                    for e in errs), errs)

    def test_symlink_rules_output_postcheck_guard_is_caught(self):
        targets = {
            "reference_index": "[ -s {output[0]} ]",
            "known_sites_index": "[ -s {output[2]} ]",
            "recal_link_normal": "[ -s {output.bam} ]",
            "recal_link_tumor": "[ -s {output.bam} ]",
            "recal_link_tumor_unpaired": "[ -s {output.bam} ]",
            "link_bam": "[ -s {output.bam} ]",
        }
        for name, target in targets.items():
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                sh = rules[name]["shell"]
                mutated = sh.replace(target, target.replace("-s ", "-L ", 1))
                self.assertNotEqual(mutated, sh, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must verify linked/staged outputs are non-empty"
                     % name) in e for e in errs), errs)



    def test_lazy_samtools_faidx_is_caught(self):
        self.rules["map_reads_normal"]["shell"] += "\nsamtools faidx {config.reference}\n"
        self.assert_caught("map_reads_normal lazily runs samtools faidx")

    def test_all_consumer_reference_bypass_is_caught(self):
        for name in ("CM_call", "vardict_wgs_bed_wgs", "SV_delly",
                     "vcf2maf_rna_Mutect2", "apply_base_quality_recalibration_tumor"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "{config.output_dir}/{config.genome_version}/results/ref/reference/reference.fa",
                    "{config.reference}")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s references input config.reference" % name) in e
                    for e in errs), errs)

    def test_caveman_staged_fai_guard_is_caught(self):
        for name in ("CM_call", "CM_flag"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "{config.output_dir}/{config.genome_version}/results/ref/reference/reference.fa.fai",
                    "{config.reference}.fai")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must consume the staged reference .fai" % name) in e
                    for e in errs), errs)

    def test_target_bed_consumer_staged_inputs_are_required(self):
        for name in ("call_strelka_manta_germline", "unpaired_call_strelka_manta_rna"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "target.bed.gz", "inline.bed.gz")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must consume staged target_bed_index inputs" % name) in e
                    for e in errs), errs)

    def test_missing_staging_rules_are_caught(self):
        for name in ("reference_index", "reference_bwa_index", "target_bed_index",
                     "known_sites_index", "STAR_index"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                del rules[name]
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(("missing %s rule" % name) in e for e in errs), errs)

    def test_reference_index_publish_contract_is_caught(self):
        self.rules["reference_index"]["block"] = (
            self.rules["reference_index"]["block"].replace("reference.dict", "ref.dict"))
        self.assert_caught("reference_index must publish staged fasta/fai/dict")

    def test_map_reads_staged_reference_contract_is_caught(self):
        self.rules["map_reads_tumor"]["block"] = (
            self.rules["map_reads_tumor"]["block"].replace(
                "reference.fa.bwt", "other.bwt"))
        self.assert_caught("map_reads_tumor must consume the staged reference")

    def test_vcf_norm_vardict_lazy_faidx_is_caught(self):
        self.rules["vcf_norm_vardict"]["shell"] += "\nsamtools faidx {input[1]}\n"
        self.assert_caught("vcf_norm_vardict must read staged .fai without lazy faidx")

    def test_target_bed_index_publish_contract_is_caught(self):
        self.rules["target_bed_index"]["block"] = (
            self.rules["target_bed_index"]["block"].replace(
                "target.bed.gz.tbi", "target.tbi"))
        self.assert_caught("target_bed_index must publish staged gz/tbi")

    def test_known_sites_input_and_consumers_are_caught(self):
        rules = copy.deepcopy(check_static.parse_rules())
        rules["known_sites_index"]["block"] = rules["known_sites_index"]["block"].replace(
            "{config.known_sites1}", "{config.output_dir}/wrong.vcf.gz")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any("known_sites_index inputs must come from config.known_sites1/2" in e
                            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["recalibrate_base_qualities_tumor"]["block"] = (
            rules["recalibrate_base_qualities_tumor"]["block"].replace(
                "known_sites2.vcf.gz", "other.vcf.gz"))
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any("recalibrate_base_qualities_tumor must consume staged known-sites" in e
                            for e in errs), errs)

    def test_lazy_index_feature_file_is_caught(self):
        self.rules["recalibrate_base_qualities_tumor"]["shell"] += "\ngatk IndexFeatureFile -I x\n"
        self.assert_caught("lazily writes a known-sites index")

    def test_star_pass1_marker_dependency_is_caught(self):
        self.rules["STAR_1_pass"]["block"] = self.rules["STAR_1_pass"]["block"].replace(
            "STAR_index/.complete", "other")
        self.assert_caught("STAR_1_pass must depend on the STAR_index completion marker")

    def test_all_star_map_marker_dependencies_are_caught(self):
        for name in ("STAR_arriba_map", "STAR_mut_map", "STAR_isofox_map"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "STAR_index/.complete", "other")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must depend on STAR_index completion marker" % name) in e
                    for e in errs), errs)

    def test_star_sj_contig_regex_regression_is_caught(self):
        self.rules["STAR_1_pass"]["shell"] = self.rules["STAR_1_pass"]["shell"].replace(
            "$6==0 && $5>0 && $7>0", "$1~/(chr)?[1-2XY]/ && $6==0")
        self.assert_caught("STAR_1_pass still drops novel junctions")

    def test_missing_rename_helper_is_caught(self):
        for name in ("merge_strelka_manta", "merge_strelka_manta_wgs",
                     "merge_strelka_somatic_manta",
                     "merge_strelka_somatic_manta_wgs"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "rename_vcf_samples.py", "cp")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must use the header-only VCF sample rename helper" % name) in e
                    for e in errs), errs)

    def test_star_sj_predicate_change_is_caught(self):
        self.rules["STAR_1_pass"]["shell"] = self.rules["STAR_1_pass"]["shell"].replace(
            "$6==0 && $5>0 && $7>0", "$6==1")
        self.assert_caught("STAR_1_pass SJ filter predicate changed")

    def test_star_index_missing_genome_generate_is_caught(self):
        self.rules["STAR_index"]["shell"] = self.rules["STAR_index"]["shell"].replace(
            "genomeGenerate", "genomeGen")
        self.assert_caught("STAR_index rule must run genomeGenerate once")

    def test_strelka_rename_contracts_are_caught(self):
        cases = [
            ("merge_strelka_manta", "--expect-sample {pair_id}_NC",
             "merge_strelka_manta must expect the real WES germline sample"),
            ("merge_strelka_manta_wgs", "--optional-rename TUMOR={pair_id}_T",
             "merge_strelka_manta_wgs must map TUMOR/NORMAL when present"),
            ("merge_strelka_somatic_manta", "--rename NORMAL={pair_id}_NC",
             "merge_strelka_somatic_manta must rename somatic TUMOR/NORMAL explicitly"),
            ("merge_strelka_manta_wgs", "--expect-sample {pair_id}_T",
             "merge_strelka_manta_wgs must expect the real WGS germline samples"),
        ]
        for name, needle, expected in cases:
            with self.subTest(rule=name, needle=needle):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(needle, "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(expected in e for e in errs), errs)

    def test_missing_normal_sample_param_is_caught(self):
        self.rules["merge_paired_vcf"]["shell"] = (
            self.rules["merge_paired_vcf"]["shell"].replace("--param normal_sample", ""))
        self.assert_caught("merge_paired_vcf must pass explicit normal_sample")

    def test_muse_region_flag_is_caught(self):
        self.rules["muse_call"]["shell"] += " -l regions.bed"
        self.assert_caught("muse_call passes -l")

    def test_cnv_config_gates_are_caught(self):
        main = check_static.ROOT.joinpath("main.oxoflow").read_text()
        errs = check_static.audit_guard_errors(
            self.rules, main_text=main.replace("cnv_fixture_fallback = false",
                                               "cnv_fixture_fallback = true"))
        self.assertTrue(any("cnv_fixture_fallback must default to false" in e for e in errs), errs)
        errs = check_static.audit_guard_errors(
            self.rules, main_text=main.replace("ascat_chroms", "ascat_chr"))
        self.assertTrue(any("ASCAT gender/chroms must be explicit config" in e for e in errs), errs)

    def test_all_cnv_rules_fixture_gate_is_caught(self):
        for name in ("CNA_ASCAT", "CNA_exomedepth", "sequenza_call"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "fixture_fallback", "fixture_gate")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must pass explicit fixture_fallback" % name) in e
                    for e in errs), errs)

    def test_ascat_gender_param_is_caught(self):
        self.rules["CNA_ASCAT"]["shell"] = self.rules["CNA_ASCAT"]["shell"].replace(
            "--param gender {config.ascat_gender}", "")
        self.assert_caught("CNA_ASCAT must pass validated ascat_gender")

    def test_trust4_setup_and_pair_contracts_are_caught(self):
        pin = "54967e39f73f393b0c4cab460d45f7133a15518e"
        self.rules["TRUST4_setup"]["shell"] = self.rules["TRUST4_setup"]["shell"].replace(
            pin, "0" * 40)
        self.assert_caught("TRUST4_setup must pin commit")
        self.rules = copy.deepcopy(check_static.parse_rules())
        self.rules["TRUST4_TBCR"]["shell"] += "\ngit -C x checkout --detach HEAD\n"
        self.assert_caught("TRUST4_TBCR must not clone/checkout")
        self.rules = copy.deepcopy(check_static.parse_rules())
        self.rules["TRUST4_TBCR"]["block"] = self.rules["TRUST4_TBCR"]["block"].replace(
            "TRUST4.ready", "other")
        self.assert_caught("TRUST4_TBCR must depend on the one-time TRUST4_setup marker")

    def test_git_clone_elsewhere_is_caught(self):
        self.rules["CM_call"]["shell"] += "\ngit clone https://example.invalid/x y\n"
        self.assert_caught("CM_call contains git clone")

    def test_optional_rna_gates_are_caught(self):
        cases = [
            ("cal_exp_RSEM", "config.rsem_index != ''", "config.rsem_index"),
            ("RSEM_sort_genome", "config.rsem_index != ''", "config.rsem_index"),
            ("arriba_draw", "config.rsem_index != ''", "config.rsem_index"),
            ("kallisto", "config.kallisto_index != ''", "config.kallisto_index"),
            ("salmon", "config.salmon_index != ''", "config.salmon_index"),
            ("STAR_isofox_map", "config.hmftools_ensembl_data_dir != ''",
             "config.hmftools_ensembl_data_dir"),
            ("isofox_call", "config.hmftools_ensembl_data_dir != ''",
             "config.hmftools_ensembl_data_dir"),
            ("TRUST4_setup", "config.trust4_enabled", "config.trust4_enabled"),
            ("TRUST4_TBCR", "config.trust4_enabled", "config.trust4_enabled"),
        ]
        for name, gate, needle in cases:
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(gate, "true")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must gate on non-empty optional config" % name) in e
                    for e in errs), errs)

    def test_trust4_reference_nonempty_gate_is_caught(self):
        for name in ("TRUST4_setup", "TRUST4_TBCR"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    " && config.trust4_f != ''", "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must require non-empty trust4 references" % name) in e
                    for e in errs), errs)

    def test_global_fastq_paths_and_pair_reads_are_caught(self):
        self.rules["fastp_tumor_sample"]["block"] = (
            self.rules["fastp_tumor_sample"]["block"].replace(
                "{tumor_r1}", "{config.tumor_fastq_r1}"))
        self.assert_caught("fastp_tumor_sample must use per-pair reads token")
        rules = copy.deepcopy(check_static.parse_rules())
        rules["STAR_1_pass"]["block"] = rules["STAR_1_pass"]["block"].replace(
            "{rna_r1}", "reads_R1.fq.gz")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any("STAR_1_pass must use per-pair rna_r1/rna_r2" in e
                            for e in errs), errs)
        sheet = check_static.ROOT.joinpath("samplesheet.csv").read_text().replace(
            ",rna_r2", "")
        errs = check_static.audit_guard_errors(
            self.rules, files={"samplesheet.csv": sheet})
        self.assertTrue(any("samplesheet.csv must declare per-pair column rna_r2" in e
                            for e in errs), errs)
        main = check_static.ROOT.joinpath("main.oxoflow").read_text()
        errs = check_static.audit_guard_errors(
            self.rules, main_text=main + '\ntumor_fastq_r1 = "x"\n')
        self.assertTrue(any("main.oxoflow must not define global FASTQ" in e
                            for e in errs), errs)

    def test_wgs_exome_target_bed_regression_is_caught(self):
        for name in ("M2_ST_wgs", "M2_SNC_wgs"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "-L {input.regions}", "-L {config.target_bed}")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must pass -L {input.regions}" % name) in e for e in errs), errs)
                self.assertTrue(any(
                    ("%s must not restrict WGS GetPileupSummaries to the exome target BED" % name) in e
                    for e in errs), errs)
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "regions = \"{config.output_dir}/{config.genome_version}/results/vcf/paired/{config.genome_version}.bed\"\n", "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must declare the whole-genome regions BED input" % name) in e
                    for e in errs), errs)

    def test_single_instance_aggregation_guards_are_caught(self):
        for name in ("make_region_bed_list", "combined_multiqc_prep_multiqc_data",
                     "combined_multiqc", "vardict_wgs_bed_wgs"):
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    'when = "', 'when = "wildcard.control != \'\' && ', 1)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must be a single-instance rule" % name) in e
                    for e in errs), errs)
        for name in ("make_region_bed_list", "combined_multiqc_prep_multiqc_data",
                     "combined_multiqc"):
            with self.subTest(rule=name, part="pairs-list"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    " && config.pairs_list != []", "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must gate on a non-empty pairs list" % name) in e
                    for e in errs), errs)

    def test_merge_script_multiallelic_and_provenance_guards_are_caught(self):
        src = check_static.ROOT.joinpath("scripts/merge_caller_vcfs.py").read_text()
        errs = check_static.audit_guard_errors(
            self.rules, files={"scripts/merge_caller_vcfs.py": src + "\nlen(rec.alleles) < 3\n"})
        self.assertTrue(any("still drops multiallelic records" in e for e in errs), errs)
        errs = check_static.audit_guard_errors(
            self.rules, files={"scripts/merge_caller_vcfs.py": src.replace("CONSENSUS_PASS", "X")})
        self.assertTrue(any("must populate provenance INFO" in e for e in errs), errs)

    def test_wgs_sv_gated_branch_guards_are_caught(self):
        for name in ("SV_sansa_anno_svaba", "SV_sansa_annodelly"):
            with self.subTest(rule=name, part="gate"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    " && config.sansa_db != ''", "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must gate on paired WGS plus non-empty sansa_db/sansa_g" % name) in e
                    for e in errs), errs)
            with self.subTest(rule=name, part="stale"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "rm -f {output[0]} {output[1]} ", "")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must clear stale annotation outputs before sansa" % name) in e
                    for e in errs), errs)
            with self.subTest(rule=name, part="validation"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    '[ -s "$TMP_BCF" ] && [ -s "$TMP_QUERY" ]', "true")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must validate both outputs before atomic publish" % name) in e
                    for e in errs), errs)
            with self.subTest(rule=name, part="preflight"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "[ -s {input.g} ]", "true")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s lacks input preflight %s" % (name, "[ -s {input.g} ]")) in e
                    for e in errs), errs)
        with self.subTest(rule="SV_svanno_svaba", part="gate"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["SV_svanno_svaba"]["block"] = rules["SV_svanno_svaba"]["block"].replace(
                " && config.svanno_gtf != ''", "")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "SV_svanno_svaba must gate on paired WGS plus non-empty svanno_gtf" in e
                for e in errs), errs)
        with self.subTest(rule="SV_svanno_svaba", part="header"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["SV_svanno_svaba"]["shell"] = rules["SV_svanno_svaba"]["shell"].replace(
                " && grep -q '^#CHROM' \"$SCRATCH/SVAnnotate.vcf\"", "")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "SV_svanno_svaba must validate a non-empty VCF header before publish" in e
                for e in errs), errs)
        mutations = [
            ("SV_delly_sample_tsv", "-ge 2", "ge 2",
             "SV_delly_sample_tsv lacks SV rerun/fail-closed contract: -ge 2"),
            ("SV_delly_filter_somatic", '-o "$TMP_OUT"', '-o {output[0]}',
             'SV_delly_filter_somatic lacks SV rerun/fail-closed contract: -o "$TMP_OUT"'),
            ("SV_delly_to_vcf", "grep -q '^#CHROM'", "true",
             "SV_delly_to_vcf lacks SV rerun/fail-closed contract: grep -q '^#CHROM'"),
            ("delly_filter", "set -euo pipefail", "set -e",
             "delly_filter lacks SV rerun/fail-closed contract: set -euo pipefail"),
            ("SV_delly_filter_somatic", "[ -s {input.bcf} ]", "true",
             "SV_delly_filter_somatic lacks SV rerun/fail-closed contract: [ -s {input.bcf} ]"),
            ("SV_delly_to_vcf", "[ -s {input[0]} ]", "true",
             "SV_delly_to_vcf lacks SV rerun/fail-closed contract: [ -s {input[0]} ]"),
            ("delly_filter", "[ -s {input[0]} ]", "true",
             "delly_filter lacks SV rerun/fail-closed contract: [ -s {input[0]} ]"),
        ]
        for name, old, repl, expect in mutations:
            with self.subTest(rule=name):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(old, repl, 1)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(expect in e for e in errs), errs)

    def test_cnv_r_wrapper_gates_and_atomic_guards_are_caught(self):
        for rel in ("scripts/ascat.R", "scripts/sequenza_call.R", "scripts/exomedepth.R"):
            with self.subTest(script=rel):
                src = check_static.ROOT.joinpath(rel).read_text()
                errs = check_static.audit_guard_errors(
                    self.rules, files={rel: src.replace("fixture_fallback_allowed", "x")})
                self.assertTrue(any(
                    ("%s lacks explicit fixture-fallback gating" % rel) in e for e in errs), errs)
                errs = check_static.audit_guard_errors(
                    self.rules, files={rel: src.replace("atomic_save", "x")
                                      .replace("atomic_write", "x")})
                self.assertTrue(any(
                    ("%s lacks atomic output publication" % rel) in e for e in errs), errs)
    def test_pon_contract_mutations_are_caught(self):
        for name in ("mutect2", "unpaired_mutect2_call", "mutect2_wgs",
                     "mutect2_call"):
            with self.subTest(rule=name, mutation="drop-pon-fallback"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                rules[name]["shell"] = src.replace(
                    'PON_FILE="{config.pon}"', 'PON_FILE=""', 1)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any("must fall back to config.pon" in e
                                    for e in errs), errs)
            with self.subTest(rule=name, mutation="drop-index-check"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                mutated = re.sub(r'(?m)^.*\[ -f "\$PON_FILE\.tbi".*$\n', "", src)
                self.assertNotEqual(mutated, src, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any("must require a tabix/csi index" in e
                                    for e in errs), errs)
            with self.subTest(rule=name, mutation="drop-header-check"):
                rules = copy.deepcopy(check_static.parse_rules())
                src = rules[name]["shell"]
                mutated = re.sub(r"(?m)^.*grep -q '\^#CHROM'.*$", "", src)
                self.assertNotEqual(mutated, src, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any("must clear stale outputs and fail closed on headerless VCF" in e
                                    for e in errs), errs)

    def test_cnv_pair_gate_and_unpaired_freec_guards_are_caught(self):
        unpaired_rules = ("unpair_freec_config", "freec_call_unpaired",
                          "plot_freec_unpaired", "all_cnv_unpaired")
        for name in unpaired_rules:
            with self.subTest(rule=name, mutation="paired-gate"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "wildcard.control == ''", "wildcard.control != ''")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    "%s must gate on tumor-only WES wildcard.control == ''" % name in e
                    for e in errs), errs)
        paired = ("freec_config", "freec_call_paired", "plot_freec",
                  "sequenza_bam2seqz", "sequenza_seqz_binning", "sequenza_call",
                  "CNA_exomedepth", "CNA_ASCAT", "ASCAT_EXTRACT_PURITYPLOIDY")
        for name in paired:
            with self.subTest(rule=name, mutation="unpaired-gate"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "wildcard.control != ''", "wildcard.control == ''")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    "%s must gate on paired wildcard.control != ''" % name in e
                    for e in errs), errs)
        for name in unpaired_rules:
            with self.subTest(rule=name, mutation="wgs-ungated"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "config.run_type == 'wes'",
                    "(config.run_type == 'wes' || config.run_type == 'wgs')")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    "%s must gate on tumor-only WES" % name in e for e in errs), errs)
        with self.subTest(mutation="drop-forcegc-param"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["unpair_freec_config"]["shell"] = rules["unpair_freec_config"]["shell"].replace(
                "--param forceGCcontentNormalization 1", "")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any("unpair_freec_config must set forceGCcontentNormalization=1" in e
                                for e in errs), errs)
        with self.subTest(mutation="drop-control-removal"):
            src = check_static.ROOT.joinpath("scripts/config_freec.py").read_text()
            errs = check_static.audit_guard_errors(
                self.rules, files={"scripts/config_freec.py":
                                   src.replace("remove_section('control')", "pass")})
            self.assertTrue(any("config_freec.py must remove [control]" in e
                                for e in errs), errs)
        for name in ("freec_call_paired", "freec_call_unpaired"):
            with self.subTest(rule=name, mutation="reject-empty-cnvs"):
                rules = copy.deepcopy(check_static.parse_rules())
                sh = rules[name]["shell"]
                mutated = sh.replace(
                    "{ [ ! -s {output[2]} ] || grep -qim1 'chromosome' {output[2]}; }",
                    "grep -qim1 'chromosome' {output[2]}")
                self.assertNotEqual(mutated, sh, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must accept legitimate zero-byte CNVs" % name) in e
                    for e in errs), errs)
            for old, new in (
                    ('if (h == "medianratio") mr = i', 'if (h == "x") mr = i'),
                    ('if (!mr || !cn)', 'if (0)')):
                with self.subTest(rule=name, mutation=old):
                    rules = copy.deepcopy(check_static.parse_rules())
                    sh = rules[name]["shell"]
                    mutated = sh.replace(old, new)
                    self.assertNotEqual(mutated, sh, name)
                    rules[name]["shell"] = mutated
                    errs = check_static.audit_guard_errors(rules)
                    self.assertTrue(any(
                        ("%s must require a plottable ratio baseline" % name) in e
                        for e in errs), errs)
        for name in ("freec_call_paired", "freec_call_unpaired"):
            with self.subTest(rule=name, mutation="fallback-trigger-note"):
                rules = copy.deepcopy(check_static.parse_rules())
                sh = rules[name]["shell"]
                mutated = sh.replace("FB_ERROR=known-error-signature",
                                     "FB_ERROR=degenerate-mini-fixture")
                self.assertNotEqual(mutated, sh, name)
                rules[name]["shell"] = mutated
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must record the actual fixture-fallback trigger" % name) in e
                    for e in errs), errs)
        for name in ("plot_freec", "plot_freec_unpaired"):
            for mutation, old, new in (
                    ("plot-failure-guard",
                     'if ! Rscript "$MAKEGRAPH"', 'Rscript "$MAKEGRAPH"'),
                    ("plot-failure-cleanup",
                     'if ! Rscript "$MAKEGRAPH" {input.ratio}; then\n'
                     '        rm -f "$PLOT_PNG" "$LOG2_PNG"\n',
                     'if ! Rscript "$MAKEGRAPH" {input.ratio}; then\n')):
                with self.subTest(rule=name, mutation=mutation):
                    rules = copy.deepcopy(check_static.parse_rules())
                    sh = rules[name]["shell"]
                    mutated = sh.replace(old, new)
                    self.assertNotEqual(mutated, sh, name)
                    rules[name]["shell"] = mutated
                    errs = check_static.audit_guard_errors(rules)
                    self.assertTrue(any(
                        ("%s must remove partial/stale output when makeGraph2.0.R fails" % name) in e
                        for e in errs), errs)
        with self.subTest(mutation="freec-env-pin"):
            src = check_static.ROOT.joinpath("envs/freec.yaml").read_text()
            errs = check_static.audit_guard_errors(
                self.rules, files={"envs/freec.yaml":
                                   src.replace("11.6b=hde5307d_3",
                                               "11.6=hdbdd923_3")})
            self.assertTrue(any(
                "envs/freec.yaml must pin Control-FREEC 11.6b" in e
                for e in errs), errs)
        with self.subTest(mutation="ascat-live-signature"):
            src = check_static.ROOT.joinpath("scripts/ascat.R").read_text()
            errs = check_static.audit_guard_errors(
                self.rules, files={"scripts/ascat.R":
                                   src.replace('"all\\\\.equal\\\\(allele_data",',
                                               '"dropped-pattern",')})
            self.assertTrue(any(
                "scripts/ascat.R must recognize the live ASCAT allele/tumour position consistency fixture signature" in e
                for e in errs), errs)

    def test_lumpy_port_guards_are_caught(self):
        lumpy_rules = ("extract_lumpy_evidence_tumor",
                       "extract_lumpy_evidence_normal",
                       "lumpy_call_paired", "lumpy_svtyper_paired")
        for name in lumpy_rules:
            with self.subTest(rule=name, mutation="gate"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    "wildcard.control != ''", "wildcard.control == ''", 1)
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must gate on WGS paired runs" % name) in e for e in errs), errs)
            with self.subTest(rule=name, mutation="env"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["block"] = rules[name]["block"].replace(
                    'conda = "envs/lumpy.yaml"', 'conda = "envs/delly.yaml"')
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must use envs/lumpy.yaml" % name) in e for e in errs), errs)
            with self.subTest(rule=name, mutation="trap"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "trap 'rm -rf \"$SCRATCH\"' EXIT", "trap ':' EXIT")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s lacks scratch cleanup trap" % name) in e for e in errs), errs)
        for name in ("extract_lumpy_evidence_tumor",
                     "extract_lumpy_evidence_normal"):
            with self.subTest(rule=name, mutation="filter"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "-F 1294", "-F 4")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must extract LUMPY discordant evidence (-F 1294 -f 1)"
                     % name) in e for e in errs), errs)
            with self.subTest(rule=name, mutation="splitreads"):
                rules = copy.deepcopy(check_static.parse_rules())
                rules[name]["shell"] = rules[name]["shell"].replace(
                    "extractSplitReads_BwaMem -i stdin", "cat")
                errs = check_static.audit_guard_errors(rules)
                self.assertTrue(any(
                    ("%s must extract LUMPY split-read evidence" % name) in e
                    for e in errs), errs)
        with self.subTest(rule="lumpy_call_paired", mutation="args"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["lumpy_call_paired"]["shell"] = rules["lumpy_call_paired"]["shell"].replace(
                "-B {input.Tum},{input.NC}", "-B {input.Tum}")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "lumpy_call_paired must pass tumor and normal BAMs via -B" in e
                for e in errs), errs)
        with self.subTest(rule="lumpy_call_paired", mutation="scratch-temp"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["lumpy_call_paired"]["shell"] = rules["lumpy_call_paired"]["shell"].replace(
                '-T "$SCRATCH/lumpy_tmp"', "")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "lumpy_call_paired must keep lumpyexpress temp/output inside scratch" in e
                for e in errs), errs)
        with self.subTest(rule="lumpy_call_paired", mutation="vcf-header"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["lumpy_call_paired"]["shell"] = rules["lumpy_call_paired"]["shell"].replace(
                "grep -q '^#CHROM'", "true")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "lumpy_call_paired must validate the VCF header before publishing" in e
                for e in errs), errs)
        with self.subTest(rule="lumpy_svtyper_paired", mutation="zero-variant"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["lumpy_svtyper_paired"]["shell"] = (
                rules["lumpy_svtyper_paired"]["shell"].replace(
                    "! grep -q '^[^#]' {input.vcf}", "true"))
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "lumpy_svtyper_paired must validate the VCF header before publishing" in e
                for e in errs), errs)
        with self.subTest(rule="lumpy_svtyper_paired", mutation="upstream-bam-path"):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["lumpy_svtyper_paired"]["block"] = (
                rules["lumpy_svtyper_paired"]["block"].replace(
                    "results/recal/paired/{pair_id}-T.bam",
                    "results/alignment/paired/{pair_id}/{pair_id}-T.dedup.bam"))
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "lumpy_svtyper_paired must consume the port recal BAMs and indexes" in e
                for e in errs), errs)
            self.assertTrue(any(
                "lumpy_svtyper_paired must not use upstream's missing dedup BAM paths" in e
                for e in errs), errs)
        with self.subTest(rule="all_sv", mutation="all-sv"):
            main = check_static.ROOT.joinpath("main.oxoflow").read_text()
            mutated = main.replace(
                ',\n    { pattern = "{config.output_dir}/{config.genome_version}/results/sv/paired/lumpy/{pair_id}/{pair_id}.lumpy.svtyper.vcf", variables = {} }',
                "")
            self.assertNotEqual(mutated, main)
            errs = check_static.audit_guard_errors(self.rules, main_text=mutated)
            self.assertTrue(any(
                "all_sv must include the LUMPY SVTyper VCF" in e for e in errs), errs)

    def test_ngs_bit_port_guards_are_caught(self):
        gate = ("(config.run_type == 'wes' || config.run_type == 'wgs') "
                "&& wildcard.control != ''")
        # paired WES/WGS gate, exact env, scratch setup/trap, stale cleanup
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_sample_gender"]["block"] = rules[
            "ngs_bit_sample_gender"]["block"].replace(gate, "true")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_sample_gender must gate on paired WES/WGS" in e for e in errs),
            errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_tumor"]["block"] = rules[
            "ngs_bit_mapping_tumor"]["block"].replace(
                'conda = "envs/ngs_bit.yaml"', 'conda = "envs/clindet.yaml"')
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_tumor must use the exact-pin envs/ngs_bit.yaml" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_sample_gender"]["shell"] = rules[
            "ngs_bit_sample_gender"]["shell"].replace(
                'SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/ngs_bit_sample_gender.{pair_id}.XXXXXX") || exit 1',
                'SCRATCH="$TMPDIR"')
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_sample_gender lacks per-rule/per-pair scratch setup" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_normal"]["shell"] = rules[
            "ngs_bit_mapping_normal"]["shell"].replace(
                "trap 'rm -rf \"$SCRATCH\"' EXIT", ":")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_normal lacks scratch cleanup trap" in e for e in errs),
            errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_sample_gender"]["shell"] = rules[
            "ngs_bit_sample_gender"]["shell"].replace("rm -f {output[0]}", ":")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_sample_gender must clear stale output before running the tool"
            in e for e in errs), errs)

        # SampleGender normal-only input, exact args, header/data validation
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_sample_gender"]["block"] = rules[
            "ngs_bit_sample_gender"]["block"].replace(
                "{pair_id}-NC.bam", "{pair_id}-T.bam")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_sample_gender must consume only the paired normal BAM" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_sample_gender"]["shell"] = rules[
            "ngs_bit_sample_gender"]["shell"].replace(
                'SampleGender -in {input.bam} -method xy -out "$SCRATCH/gender.tsv"',
                'SampleGender -in {input.bam} -out "$SCRATCH/gender.tsv"')
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_sample_gender must run SampleGender -in <NC> -method xy" in e
            for e in errs), errs)
        for old, new in (("grep -q '^#file'", "true"),
                         ("grep -q '^[^#]'", "true")):
            rules = copy.deepcopy(check_static.parse_rules())
            rules["ngs_bit_sample_gender"]["shell"] = rules[
                "ngs_bit_sample_gender"]["shell"].replace(old, new)
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(
                "ngs_bit_sample_gender must validate header and data row" in e
                for e in errs), errs)

        # MappingQC paths, inputs, args, preflights, output validation
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_tumor"]["block"] = rules[
            "ngs_bit_mapping_tumor"]["block"].replace(
                "_T_mapqc.txt", "_tumor_mapqc.txt")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_tumor output path must match upstream" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_normal"]["block"] = rules[
            "ngs_bit_mapping_normal"]["block"].replace(
                "results/recal/paired/{pair_id}-NC.bam.bai",
                "results/alignment/paired/{pair_id}-NC.bam.bai")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_normal must declare the paired NC BAM index input" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_tumor"]["shell"] = rules[
            "ngs_bit_mapping_tumor"]["shell"].replace(
                "MappingQC -in {input.bam} -roi {input.bed} -txt -ref {input.ref} -out \"$SCRATCH/mapqc.txt\"",
                "MappingQC -in {input.bam} -roi {input.bed} -ref {input.ref} -out \"$SCRATCH/mapqc.txt\"")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_tumor must run MappingQC with the upstream flags" in e
            for e in errs), errs)
        for key, needle in (
            ("bai", "ngs_bit_mapping_tumor must preflight-check input.bai and fail closed"),
            ("ref_fai", "ngs_bit_mapping_normal must preflight-check input.ref_fai and fail closed"),
            ("bed", "ngs_bit_mapping_normal must preflight-check input.bed and fail closed"),
        ):
            rule = ("ngs_bit_mapping_tumor" if key == "bai"
                    else "ngs_bit_mapping_normal")
            rules = copy.deepcopy(check_static.parse_rules())
            rules[rule]["shell"] = rules[rule]["shell"].replace(
                "[ -s {input.%s} ]" % key, ":")
            errs = check_static.audit_guard_errors(rules)
            self.assertTrue(any(needle in e for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["ngs_bit_mapping_normal"]["shell"] = rules[
            "ngs_bit_mapping_normal"]["shell"].replace(
                "grep -q '^mapped read percentage:'", "true")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "ngs_bit_mapping_normal must validate MappingQC output metrics" in e
            for e in errs), errs)

        # report rule wires the QC inputs as --param values
        rules = copy.deepcopy(check_static.parse_rules())
        rules["run_cancer_report"]["block"] = rules[
            "run_cancer_report"]["block"].replace(
                "ngs_bit_sample_gender = \"{config.output_dir}/{config.genome_version}/results/qc/ngs_bit/{pair_id}-gender.tsv\",",
                "")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "run_cancer_report must declare ngs_bit_sample_gender input" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["run_cancer_report"]["shell"] = rules[
            "run_cancer_report"]["shell"].replace(
                "--param ngs_bit_mapqc_tumor {input.ngs_bit_mapqc_tumor}",
                "--param mapqc_tumor {input.ngs_bit_mapqc_tumor}")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "run_cancer_report must pass --param ngs_bit_mapqc_tumor" in e
            for e in errs), errs)

    def test_split_maf_guards_are_caught(self):
        gate = ("((config.run_type == 'wes' && wildcard.control != '') || "
                "(config.run_type == 'wgs' && wildcard.control != '')) "
                "&& (config.vep_cache_ready)")
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["block"] = rules[
            "split_maf_snp_indel"]["block"].replace(gate, "true")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must gate on paired WES/WGS + vep_cache_ready" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["block"] = rules[
            "split_maf_snp_indel"]["block"].replace(
                'conda = "envs/clindet.yaml"', 'conda = "envs/clindet_mut.yaml"')
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must use envs/clindet.yaml" in e for e in errs),
            errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["shell"] = rules[
            "split_maf_snp_indel"]["shell"].replace(
                "rm -f {output[0]} {output[1]}", ":", 1)
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must clear stale outputs before Rscript" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["shell"] = rules[
            "split_maf_snp_indel"]["shell"].replace(
                "scripts/split_maf.R", "scripts/merge_maf.R")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must invoke scripts/split_maf.R via smk.R" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["shell"] = rules[
            "split_maf_snp_indel"]["shell"].replace(
                "[ -s {output[0]} ] && [ -s {output[1]} ]", "true")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must fail closed when either MAF is empty" in e
            for e in errs), errs)
        rules = copy.deepcopy(check_static.parse_rules())
        rules["split_maf_snp_indel"]["shell"] = rules[
            "split_maf_snp_indel"]["shell"].replace("; exit 1; }", "; }")
        errs = check_static.audit_guard_errors(rules)
        self.assertTrue(any(
            "split_maf_snp_indel must exit nonzero on validation failure" in e
            for e in errs), errs)

    def test_merge_maf_zero_row_guard_is_caught(self):
        src = check_static.ROOT.joinpath("scripts/merge_maf.R").read_text()
        needle = ("scripts/merge_maf.R must publish a validated header-only "
                  "MAF for zero-row inputs")
        for old, new in (
                ("is.null(final.tmp) || nrow(final.tmp) == 0L", "TRUE"),
                ("required_merge_columns <- c(", "unused_columns <- c("),
                ("missing_columns", "unused_missing"),
                ("input MAF is missing required columns",
                 "input MAF has a problem")):
            mutated = src.replace(old, new)
            self.assertNotEqual(mutated, src, old)
            errs = check_static.audit_guard_errors(
                self.rules, files={"scripts/merge_maf.R": mutated})
            self.assertTrue(any(needle in e for e in errs), errs)
        for old, new in (
                ("skip = skip_lines", "skip = 0L"),
                ("first_data_line <- which(!is_comment)[1L]",
                 "first_data_line <- 1L")):
            mutated = src.replace(old, new)
            self.assertNotEqual(mutated, src, old)
            errs = check_static.audit_guard_errors(
                self.rules, files={"scripts/merge_maf.R": mutated})
            self.assertTrue(any(
                "scripts/merge_maf.R must skip leading # comment lines before fread" in e
                for e in errs), errs)
        errs = check_static.audit_guard_errors(
            self.rules, files={"scripts/merge_maf.R":
                               src.replace("library(stringr)",
                                           "library(tidyverse)\nlibrary(stringr)")})
        self.assertTrue(any(
            "scripts/merge_maf.R must not load unused tidyverse" in e
            for e in errs), errs)

    def test_gated_branch_audit_contract_is_caught(self):
        meta = json.loads(check_static.ROOT.joinpath("metadata.json").read_text())
        docs = check_static.ROOT.joinpath(
            "docs/gated_branch_audit.md").read_text()
        not_ported = check_static.ROOT.joinpath("docs/not_ported.md").read_text()
        fidelity = check_static.ROOT.joinpath("docs/fidelity.md").read_text()
        self.assertEqual(
            check_static.gated_audit_contract_errors(
                self.rules, meta, docs, not_ported, fidelity), [])

        def expect(errs, needle):
            self.assertTrue(any(needle in e for e in errs),
                            "missing %r in %r" % (needle, errs))

        # A gated rule omitted from the audit inventory is caught.
        with self.subTest(mutation="missing-gated-rule"):
            bad = docs.replace("`SV_delly`", "`SV_delly_REMOVED`")
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, bad, not_ported, fidelity),
                "missing gated rule inventory")
        # A missing audit section is caught.
        with self.subTest(mutation="missing-section"):
            bad = docs.replace("## Dry-run gate matrix", "## Dry-run notes", 1)
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, bad, not_ported, fidelity),
                "missing section: ## Dry-run gate matrix")
        # Documentation counts must agree with the manifest.
        with self.subTest(mutation="manifest-count-drift"):
            bad = docs.replace("**200 executed rules**",
                               "**199 executed rules**", 1)
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, bad, not_ported, fidelity),
                "counts must match manifest")
        with self.subTest(mutation="manifest-heading-count-drift"):
            bad = docs.replace("## Executed offline gated branches (198)",
                               "## Executed offline gated branches (197)", 1)
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, bad, not_ported, fidelity),
                "missing manifest-consistent heading")
        # A family token or upstream blocker removed from any doc is caught.
        with self.subTest(mutation="family-token-metadata"):
            bad_meta = copy.deepcopy(meta)
            bad_meta["excluded"] = [
                x for x in bad_meta["excluded"] if "conpair" not in x]
            expect(check_static.gated_audit_contract_errors(
                self.rules, bad_meta, docs, not_ported, fidelity),
                "metadata.json excluded must document excluded #9 family token conpair")
        with self.subTest(mutation="family-token-not-ported"):
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, docs, not_ported.replace("deepvariant", "x"),
                fidelity),
                "docs/not_ported.md must document excluded #9 family token deepvariant")
        with self.subTest(mutation="family-token-fidelity"):
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, docs, not_ported,
                fidelity.replace("igcaller", "x")),
                "docs/fidelity.md must document excluded #9 family token igcaller")
        with self.subTest(mutation="blocker-token"):
            bad = docs.replace("gridss2", "x")
            expect(check_static.gated_audit_contract_errors(
                self.rules, meta, bad, not_ported, fidelity),
                "must record upstream blocker gridss2")
        with self.subTest(mutation="excluded-rule-ported"):
            bad_rules = copy.deepcopy(self.rules)
            bad_rules["SV_gridss"] = copy.deepcopy(bad_rules["SV_delly"])
            expect(check_static.gated_audit_contract_errors(
                bad_rules, meta, docs, not_ported, fidelity),
                "excluded #9 upstream rule SV_gridss must not be ported")
        with self.subTest(mutation="sansa-not-applicable"):
            bad_meta = copy.deepcopy(meta)
            bad_meta["not_applicable"].append(
                "sansa-annotation (SV_sansa_*) + svaba svanno")
            expect(check_static.gated_audit_contract_errors(
                self.rules, bad_meta, docs, not_ported, fidelity),
                "metadata not_applicable must not list ported sansa/SVAnnotate rules")


class ManifestTraceContractTests(unittest.TestCase):
    """Mutation self-tests for the gated-coverage manifest and exec trace."""

    def setUp(self):
        self.rules = copy.deepcopy(check_static.parse_rules())
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())

    def assert_manifest_error(self, needle):
        errs = check_exec_trace.manifest_errors(self.rules, self.manifest)
        self.assertTrue(any(needle in e for e in errs),
                        "manifest guard missed %r; errors=%r" % (needle, errs))

    def test_manifest_baseline_and_stale_mutations_are_caught(self):
        self.assertEqual(check_exec_trace.manifest_errors(
            self.rules, self.manifest), [])

        # Missing parsed rule.
        m = copy.deepcopy(self.manifest)
        del m["rules"]["SV_delly"]
        m["counts"]["total"] -= 1
        m["counts"]["executed"] -= 1
        errs = check_exec_trace.manifest_errors(self.rules, m)
        self.assertTrue(any("manifest missing parsed rules: SV_delly" in e
                            for e in errs), errs)

        # Unknown rule.
        m = copy.deepcopy(self.manifest)
        m["rules"]["NOT_A_RULE"] = {"gate": "", "category": "historical",
                                    "tests": []}
        m["counts"]["total"] += 1
        m["counts"]["historical"] += 1
        self.manifest = m
        self.assert_manifest_error("manifest lists unknown rules: NOT_A_RULE")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())

        # Gate expression drift.
        m = copy.deepcopy(self.manifest)
        m["rules"]["SV_delly"]["gate"] = "true"
        self.manifest = m
        self.assert_manifest_error("manifest SV_delly gate mismatch")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())

        # Invalid category and count drift.
        m = copy.deepcopy(self.manifest)
        m["rules"]["SV_delly"]["category"] = "verified"
        self.manifest = m
        self.assert_manifest_error("invalid category")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        m = copy.deepcopy(self.manifest)
        m["counts"]["executed"] = 1
        self.manifest = m
        self.assert_manifest_error("manifest executed count 1 != actual 200")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())

        # Executed rule without tests; non-executed rule with tests; malformed
        # or absent test function/suite.
        m = copy.deepcopy(self.manifest)
        m["rules"]["SV_delly"]["tests"] = []
        self.manifest = m
        self.assert_manifest_error("executed rule SV_delly has no test refs")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        m = copy.deepcopy(self.manifest)
        m["rules"]["all"]["tests"] = [
            "test/test_plan_static_rules.py::test_M2_contam_wgs_arguments_scratch_rerun_and_failure"]
        self.manifest = m
        self.assert_manifest_error("non-executed rule all must not list test refs")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        for bad_ref, needle in (
                ("test/test_plan_static_rules.py::test_does_not_exist",
                 "references missing test function test_does_not_exist"),
                ("test/test_missing_suite.py::test_x",
                 "references missing suite test/test_missing_suite.py"),
                ("not_a_ref", "has malformed test ref")):
            m = copy.deepcopy(self.manifest)
            m["rules"]["SV_delly"]["tests"] = [bad_ref]
            self.manifest = m
            self.assert_manifest_error(needle)
            self.manifest = copy.deepcopy(check_exec_trace.load_manifest())

        # Excluded families: status, ported-rule leak, contract drift, missing.
        m = copy.deepcopy(self.manifest)
        m["excluded_families"][0]["status"] = "verified"
        self.manifest = m
        self.assert_manifest_error("must have status not_ported")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        m = copy.deepcopy(self.manifest)
        m["excluded_families"][0]["upstream_rules"].append("SV_delly")
        self.manifest = m
        self.assert_manifest_error("excluded upstream rule SV_delly is ported")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        m = copy.deepcopy(self.manifest)
        m["excluded_families"][0]["upstream_rules"] = ["paired_purple"]
        self.manifest = m
        self.assert_manifest_error("manifest excluded upstream rules differ")
        self.manifest = copy.deepcopy(check_exec_trace.load_manifest())
        m = copy.deepcopy(self.manifest)
        del m["excluded_families"]
        self.manifest = m
        self.assert_manifest_error("must list excluded_families")

    def _trace_text(self, manifest):
        lines = []
        for rule, entry in sorted(manifest["rules"].items()):
            if entry["category"] != "executed":
                continue
            for ref in entry["tests"]:
                suite, test = ref.split("::", 1)
                lines.append("%s\t%s\t%s" % (rule, suite[5:], test))
        return "\n".join(lines) + "\n"

    def test_trace_checker_passes_and_catches_missing_stale_unknown(self):
        tmp = Path(tempfile.mkdtemp(prefix="clindet-tracecheck-"))
        self.addCleanup(shutil.rmtree, str(tmp), True)
        log = tmp / "trace.log"
        log.write_text(self._trace_text(self.manifest))
        self.assertEqual(check_exec_trace.trace_errors(
            self.rules, self.manifest, str(log)), [])

        # Removing a manifest executed rule from the trace is caught.
        lines = [l for l in log.read_text().splitlines()
                 if not l.startswith("M2_contam_wgs\t")]
        log.write_text("\n".join(lines) + "\n")
        errs = check_exec_trace.trace_errors(
            self.rules, self.manifest, str(log))
        self.assertTrue(any(
            "executed manifest rules with no CLINDET_EXEC_LOG record: "
            "M2_contam_wgs" in e for e in errs), errs)

        # Missing log file, unknown rule, stale category, unlisted test and
        # malformed line are all caught.
        errs = check_exec_trace.trace_errors(
            self.rules, self.manifest, str(tmp / "missing.log"))
        self.assertTrue(any("exec trace log missing" in e for e in errs), errs)
        log.write_text(self._trace_text(self.manifest) +
                       "NOT_A_RULE\ttest_foo.py\ttest_bar\n"
                       "all\ttest_plan_static_rules.py\ttest_x\n"
                       "SV_delly\ttest_lumpy.py\ttest_unlisted\n"
                       "bad line\n")
        errs = check_exec_trace.trace_errors(
            self.rules, self.manifest, str(log))
        joined = "\n".join(errs)
        self.assertIn("exec trace contains unknown rule: NOT_A_RULE", joined)
        self.assertIn("manifest stale: rule all is recorded as executed",
                      joined)
        self.assertIn("trace records unlisted test(s) for SV_delly", joined)
        self.assertIn("exec trace line", joined)
        self.assertIn("malformed", joined)

    def test_harness_trace_requires_execution_not_render_only(self):
        tmp = Path(tempfile.mkdtemp(prefix="clindet-rendertrace-"))
        self.addCleanup(shutil.rmtree, str(tmp), True)
        out = tmp / "input" / "out" / "hg38_chr21/results/multiqc_data/mini/filelist.txt"
        out.parent.mkdir(parents=True)
        log = tmp / "exec.log"
        inputs = {}
        for key in ("fastp_tum", "fastp_nc", "dedup_metrics", "picard"):
            p = tmp / ("%s.txt" % key)
            p.write_text(key + "\n")
            inputs[key] = str(p)
        shell, _ = rule_harness.render_rule(
            self.rules, "prep_multiqc_data_wgs",
            config={"output_dir": str(tmp / "input" / "out"),
                    "genome_version": "hg38_chr21"},
            inputs=inputs, outputs=[str(out)])
        # Rendering alone must not record execution, even with a log path set.
        self.assertFalse(log.exists())
        proc = rule_harness.run_shell(
            shell, cwd=ROOT, extra_env={"CLINDET_EXEC_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(log.exists())
        records, errs = check_exec_trace.read_trace(log)
        self.assertEqual(errs, [])
        self.assertEqual(set(records), {"prep_multiqc_data_wgs"})
        self.assertEqual(
            records["prep_multiqc_data_wgs"],
            {"test/test_static_guards.py::"
             "test_harness_trace_requires_execution_not_render_only"})


if __name__ == "__main__":
    unittest.main()

