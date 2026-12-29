#!/usr/bin/env python3
"""Executed G1 scientific-audit regression/mutation tests for oxo-flow-clindet.

Covers:
- default RNA plan excludes optional empty-index stages, per-pair RNA reads,
  enablement via indexes/targets, and old ungated logic failing the plan guard
- WGS GetPileupSummaries whole-genome intervals (no exome target BED)
- single-instance multi-pair aggregation rules and tumor-only combined MultiQC
- per-pair FASTQ mapping and old global-read logic failing the guard
- explicit empty-BED annotation output (0/NONE) in flag_mutation_maf.R
- executed shell checks for M2_ST_wgs fail-closed intervals, FASTP per-pair
  reads and combined MultiQC filelist/report shells.
"""
import csv
import gzip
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
import rule_harness  # noqa: E402

ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")
RULE_RE = re.compile(r"^\s*\d+\.\s+([^\s\[]+)\s+\[(run|skip)(?::[^\]]*)?\]")


def oxo_binary():
    candidate = os.environ.get("OXO", "oxo-flow")
    if os.path.sep in candidate:
        return candidate if Path(candidate).is_file() else None
    return shutil.which(candidate)


OXO = oxo_binary()


def parse_plan(text):
    clean = ANSI_RE.sub("", text)
    instances = []
    cur = None
    for line in clean.splitlines():
        m = RULE_RE.match(line)
        if m:
            cur = {"name": m.group(1), "status": m.group(2), "lines": [line]}
            instances.append(cur)
        elif cur is not None:
            cur["lines"].append(line)
    for inst in instances:
        inst["block"] = "\n".join(inst["lines"])
    return instances


def matching(instances, base, exclude_prefix=None):
    out = []
    for inst in instances:
        name = inst["name"]
        if name == base or name.startswith(base + "_"):
            if exclude_prefix and name.startswith(exclude_prefix):
                continue
            out.append(inst)
    return out


def combined_main(instances):
    return [i for i in instances
            if i["name"] == "combined_multiqc" or
            (i["name"].startswith("combined_multiqc_") and
             not i["name"].startswith("combined_multiqc_prep"))]


def run_plan(cwd, args=()):
    env = os.environ.copy()
    env["NO_COLOR"] = "1"
    cmd = [OXO, "dry-run", "main.oxoflow"] + list(args)
    return subprocess.run(
        cmd, cwd=str(cwd), env=env, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, universal_newlines=True, timeout=180)


SHEET_HEADER = ("pair_id,experiment,control,experiment_type,tumor_r1,tumor_r2,"
                "normal_r1,normal_r2,rna_r1,rna_r2\n")


def sheet_row(pair_id, experiment, control, tumor_r1, tumor_r2,
              normal_r1="", normal_r2="", rna_r1="", rna_r2=""):
    return ",".join([pair_id, experiment, control, "wes", tumor_r1, tumor_r2,
                     normal_r1, normal_r2, rna_r1, rna_r2]) + "\n"


def ensure_sheet_reads(tree):
    """Create tiny gzip FASTQ placeholders for every reads/* path in the sheet.

    oxo-flow >= 0.38 fails dry-run closed on missing declared source inputs;
    the custom-cohort plan tests only exercise planning, so a deterministic
    tiny fixture per referenced read path is enough (mirrors the shipped
    fixture reads the default sheet uses).
    """
    sheet = tree / "samplesheet.csv"
    if not sheet.is_file():
        return
    with sheet.open(newline="") as fh:
        reader = csv.DictReader(fh)
        columns = [c for c in (reader.fieldnames or [])
                   if c in ("tumor_r1", "tumor_r2", "normal_r1", "normal_r2",
                            "rna_r1", "rna_r2")]
        for row in reader:
            for col in columns:
                rel = (row.get(col) or "").strip()
                if not rel:
                    continue
                path = tree / rel
                if path.exists():
                    continue
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(gzip.compress(b"@r1\nACGT\n+\nIIII\n"))


def copy_workflow_tree(tmp):
    """Copy the workflow plus every path a dry-run-validated temp tree needs.

    oxo-flow >= 0.38 validates declared conda env specs, script paths and
    fixture inputs relative to the workflow directory; copying only
    main/rules/samplesheet made plan/mutation dry-runs fail closed before
    their assertions (engine 0.36.1 did not check these).
    """
    dst = Path(tmp) / "repo"
    dst.mkdir()
    shutil.copy2(str(ROOT / "main.oxoflow"), str(dst / "main.oxoflow"))
    shutil.copy2(str(ROOT / "samplesheet.csv"), str(dst / "samplesheet.csv"))
    shutil.copytree(str(ROOT / "rules"), str(dst / "rules"))
    for name in ("envs", "scripts", "report"):
        src = ROOT / name
        if src.is_dir():
            shutil.copytree(str(src), str(dst / name))
    fixtures = ROOT / "test" / "fixtures"
    if fixtures.is_dir():
        (dst / "test").mkdir()
        shutil.copytree(str(fixtures), str(dst / "test" / "fixtures"))
    return dst


def assert_rna_optional_plan(test, instances):
    bases = ("cal_exp_RSEM", "RSEM_sort_genome", "kallisto", "salmon",
             "STAR_isofox_map", "isofox_call", "TRUST4_setup", "TRUST4_TBCR",
             "arriba_draw")
    for base in bases:
        hits = matching(instances, base)
        test.assertTrue(hits, "missing optional RNA rule %s in plan" % base)
        for inst in hits:
            test.assertEqual(inst["status"], "skip",
                             "%s scheduled by default RNA: %s" % (base, inst["lines"][0]))
    for base in ("fastp_trim", "STAR_1_pass", "STAR_arriba_map", "STAR_mut_map",
                 "arriba_fusion", "link_bam", "SplitNCigarReads", "mutect2_call"):
        hits = matching(instances, base)
        test.assertTrue(hits, "missing default RNA rule %s in plan" % base)
        test.assertTrue(any(i["status"] == "run" for i in hits),
                        "default RNA rule %s not scheduled: %r" % (
                            base, [i["lines"][0] for i in hits]))


def assert_wgs_intervals_plan(test, instances):
    for base in ("M2_ST_wgs", "M2_SNC_wgs"):
        hits = matching(instances, base)
        test.assertEqual(len(hits), 1, "expected one %s instance: %r" % (
            base, [i["name"] for i in hits]))
        test.assertEqual(hits[0]["status"], "run", base + " not scheduled")
        block = hits[0]["block"]
        test.assertIn("-L mini_test/hg38_chr21/results/vcf/paired/hg38_chr21.bed", block)
        test.assertNotIn("exome_target_hg38_chr21.bed", block,
                         base + " still uses the exome target BED")
    vdb = matching(instances, "vardict_wgs_bed_wgs")
    test.assertEqual(len(vdb), 1, "vardict_wgs_bed_wgs must be single-instance: %r" %
                     [i["name"] for i in vdb])


def assert_aggregation_plan(test, instances, pairs):
    for base in ("make_region_bed_list", "combined_multiqc_prep_multiqc_data"):
        hits = matching(instances, base)
        test.assertEqual(len(hits), 1, "%s must be single-instance: %r" % (
            base, [i["name"] for i in hits]))
        test.assertEqual(hits[0]["status"], "run", base + " not scheduled")
    cm = combined_main(instances)
    test.assertEqual(len(cm), 1, "combined_multiqc must be single-instance: %r" %
                     [i["name"] for i in cm])
    test.assertEqual(cm[0]["status"], "run", "combined_multiqc not scheduled")
    prep_cmd = matching(instances, "combined_multiqc_prep_multiqc_data")[0]["block"]
    for pair in pairs:
        test.assertIn("multiqc_data/%s/filelist.txt" % pair, prep_cmd)


def assert_per_pair_reads_plan(test, instances):
    mini = [i for i in matching(instances, "fastp_tumor_sample")
            if i["name"] == "fastp_tumor_sample_mini"]
    unpaired = [i for i in matching(instances, "fastp_tumor_sample_unpaired")
                if i["name"] == "fastp_tumor_sample_unpaired_mini2"]
    test.assertTrue(mini and unpaired)
    test.assertIn("mini-T_R1.fq.gz", mini[0]["block"])
    test.assertIn("mini2-T_R1.fq.gz", unpaired[0]["block"])
    test.assertNotIn("mini-T_R1.fq.gz", unpaired[0]["block"],
                     "mini2 unpaired still maps mini global reads")


@unittest.skipUnless(OXO, "oxo-flow binary (OXO / PATH) is required for plan tests")
class TreeCopyContractTests(unittest.TestCase):
    def test_copy_workflow_tree_carries_envs_scripts_fixtures(self):
        with tempfile.TemporaryDirectory(prefix="clindet-copy-") as tmp:
            tree = copy_workflow_tree(tmp)
            for rel in ("main.oxoflow", "samplesheet.csv", "rules", "envs",
                        "scripts", "report", "test/fixtures"):
                self.assertTrue((tree / rel).exists(), "temp tree missing " + rel)
            # Guard the 0.38 env-validation regression: the copied tree must
            # carry every env spec, not just the workflow entry/rule files.
            self.assertTrue(list((tree / "envs").glob("*.yaml")))


class PlanAuditTests(unittest.TestCase):
    def test_default_rna_plan_skips_optional_stages_and_uses_pair_reads(self):
        proc = run_plan(ROOT, ["--arg", "run_type=rna"])
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        assert_rna_optional_plan(self, insts)
        by_name = {i["name"]: i for i in insts}
        self.assertIn("mini-T_RNA_R1.fq.gz", by_name["fastp_trim_mini"]["block"])
        self.assertIn("mini2-T_RNA_R1.fq.gz", by_name["fastp_trim_mini2"]["block"])
        self.assertIn("mini2-T_RNA_R1.fq.gz", by_name["STAR_1_pass_mini2"]["block"])
        self.assertNotIn("mini-T_RNA_R1.fq.gz", by_name["STAR_1_pass_mini2"]["block"])
        self.assertNotIn("SCI-AGG-RACE", proc.stdout)

    def test_rna_optional_stages_enable_with_indexes_and_targets(self):
        args = [
            "--arg", "run_type=rna",
            "--arg", "rsem_index=/ref/rsem_idx",
            "--arg", "kallisto_index=/ref/kallisto_idx",
            "--arg", "salmon_index=/ref/salmon_idx",
            "--arg", "hmftools_ensembl_data_dir=/ref/ensembl",
            "--arg", "trust4_enabled=true",
        ]
        proc = run_plan(ROOT, args)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        for base in ("cal_exp_RSEM", "RSEM_sort_genome", "kallisto", "salmon",
                     "STAR_isofox_map", "isofox_call", "TRUST4_setup", "TRUST4_TBCR",
                     "arriba_draw"):
            hits = matching(insts, base)
            self.assertTrue(hits, base)
            self.assertTrue(all(i["status"] == "run" for i in hits),
                            "%s not enabled: %r" % (base, [i["lines"][0] for i in hits]))

    def test_default_wes_caveman_is_on_and_skip_caveman_gate_executes(self):
        proc = run_plan(ROOT)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        for base in ("CM_cnv", "CM_call", "CM_flag", "CM_germ_flag"):
            hits = matching(insts, base)
            self.assertTrue(hits, "%s missing from default WES plan" % base)
            self.assertTrue(all(i["status"] == "run" for i in hits),
                            "%s not scheduled by default: %r" % (
                                base, [i["lines"][0] for i in hits]))
        for base in ("merge_paired_maf", "merge_paired_germ_maf",
                     "merge_paired_germ_maf_no_caveman", "run_cancer_report"):
            self.assertFalse(any(i["status"] == "run" for i in matching(insts, base)),
                             "%s scheduled while vep_cache_ready=false" % base)
        proc_skip = run_plan(ROOT, ["--arg", "skip_caveman=true"])
        self.assertEqual(proc_skip.returncode, 0, proc_skip.stdout)
        insts_skip = parse_plan(proc_skip.stdout)
        for base in ("CM_cnv", "CM_call", "CM_flag", "CM_germ_flag",
                     "vcf_norm_germline_caveman", "vcf2maf_germ_caveman"):
            self.assertFalse(any(i["status"] == "run" for i in matching(insts_skip, base)),
                             "%s scheduled with skip_caveman=true" % base)
        for base in ("vcf_norm_germline_strelkamanta", "merge_strelka_manta"):
            self.assertTrue(any(i["status"] == "run" for i in matching(insts_skip, base)),
                            "%s missing with skip_caveman=true" % base)
        self.assertFalse(any("merge_paired_germ_maf" in i["name"] for i in insts_skip),
                         "germline MAF merge scheduled while vep_cache_ready=false")

    def test_vep_cache_ready_gate_executes_companion_branches(self):
        proc = run_plan(ROOT, ["--arg", "vep_cache_ready=true"])
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        for base in ("merge_paired_maf", "merge_paired_germ_maf",
                     "flag_mutation_pairead_maf", "run_cancer_report",
                     "vcf2maf_germ_caveman", "vcf2maf_germ_strelkamanta"):
            self.assertTrue(any(i["status"] == "run" for i in matching(insts, base)),
                            "%s missing with vep_cache_ready=true" % base)
        self.assertFalse(any("merge_paired_germ_maf_no_caveman" in i["name"] for i in insts),
                         "no-caveman companion scheduled while skip_caveman=false")
        proc_both = run_plan(ROOT, ["--arg", "vep_cache_ready=true",
                                    "--arg", "skip_caveman=true"])
        self.assertEqual(proc_both.returncode, 0, proc_both.stdout)
        insts_both = parse_plan(proc_both.stdout)
        for base in ("merge_paired_maf", "merge_paired_germ_maf_no_caveman",
                     "flag_mutation_pairead_maf", "run_cancer_report"):
            self.assertTrue(any(i["status"] == "run" for i in matching(insts_both, base)),
                            "%s missing with vep_cache_ready=true+skip_caveman=true" % base)
        self.assertFalse(any(i["name"] == "merge_paired_germ_maf_mini"
                             for i in insts_both),
                         "caveman germline MAF merge scheduled with skip_caveman=true")
        for base in ("CM_cnv", "CM_call", "CM_flag", "CM_germ_flag",
                     "vcf2maf_germ_caveman"):
            self.assertFalse(any(i["status"] == "run" for i in matching(insts_both, base)),
                             "%s scheduled with skip_caveman=true" % base)

    def test_absolute_output_dir_passes_shell_safety_all_run_types(self):
        with tempfile.TemporaryDirectory(prefix="clindet-abs-out-") as tmp:
            out_dir = os.path.join(tmp, "abs-output")
            for rtype in ("wes", "wgs", "rna"):
                with self.subTest(run_type=rtype):
                    proc = run_plan(ROOT, [
                        "--arg", "run_type=" + rtype,
                        "--arg", "output_dir=" + out_dir,
                        "--arg", "skip_caveman=true",
                    ])
                    self.assertEqual(proc.returncode, 0, proc.stdout[-2000:])
                    self.assertNotIn("E011", proc.stdout)
                    self.assertNotIn("dangerous recursive deletion", proc.stdout)
                    self.assertRegex(proc.stdout, r"would (execute|run:)")
            # VEP/MAF/case-report branch shells also pass with absolute output.
            proc_vep = run_plan(ROOT, [
                "--arg", "vep_cache_ready=true",
                "--arg", "output_dir=" + out_dir,
                "--arg", "skip_caveman=true",
            ])
            self.assertEqual(proc_vep.returncode, 0, proc_vep.stdout[-2000:])
            self.assertNotIn("E011", proc_vep.stdout)
            # README own-data example override shape (absolute output_dir,
            # fixture references overridden explicitly) also passes dry-run.
            fixtures = ROOT / "test/fixtures"
            refs = fixtures / "refs"
            proc = run_plan(ROOT, [
                "--arg", "run_type=wes",
                "--arg", "output_dir=" + out_dir,
                "--arg", "genome_version=hg38_chr21",
                "--arg", "reference=" + str(refs / "sequence/Homo_sapiens_assembly38_chr21.fasta"),
                "--arg", "reference_dict=" + str(refs / "sequence/Homo_sapiens_assembly38_chr21.dict"),
                "--arg", "target_bed=" + str(fixtures / "bed/exome_target_hg38_chr21.bed"),
                "--arg", "dbsnp=" + str(refs / "annotations/dbsnp_146.hg38_chr21.vcf.gz"),
                "--arg", "dbsnp_indel=" + str(refs / "annotations/Mills_and_1000G_gold_standard.indels.hg38_chr21.vcf.gz"),
                "--arg", "dbsnp_gz=" + str(refs / "annotations/dbsnp_146.hg38_chr21.vcf.gz"),
                "--arg", "mutect2_vcf=" + str(refs / "annotations/gnomAD.r2.1.1.GRCh38.PASS.AC.AF.only_chr21.vcf.gz"),
                "--arg", "mutect2_germline_vcf=" + str(refs / "annotations/gnomAD.r2.1.1.GRCh38.PASS.AC.AF.only_chr21.vcf.gz"),
                "--arg", "skip_caveman=true",
            ])
            self.assertEqual(proc.returncode, 0, proc.stdout[-2000:])
            self.assertNotIn("E011", proc.stdout)

    def test_old_ungated_rna_logic_fails_default_plan_guard(self):
        tmp = tempfile.mkdtemp(prefix="clindet-g1-rna-mut-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        for rel in ("rules/rna/10_mapping.oxoflow", "rules/rna/20_fusion.oxoflow",
                    "rules/rna/30_isofox.oxoflow"):
            p = tree / rel
            text = p.read_text()
            text = re.sub(r" && config\.(?:rsem_index|kallisto_index|salmon_index|hmftools_ensembl_data_dir) != ''", "", text)
            text = re.sub(r" && config\.trust4_enabled && config\.trust4_f != '' && config\.trust4_ref != ''", "", text)
            p.write_text(text)
        proc = run_plan(tree, ["--arg", "run_type=rna"])
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        with self.assertRaises(AssertionError):
            assert_rna_optional_plan(self, insts)

    def test_cnv_pair_level_gate_schedules_paired_and_tumor_only_work(self):
        # Default sheet: mini is paired, mini2 is tumor-only. Tumor-only
        # Control-FREEC is WES-only because the port has no WGS unpaired BAM
        # producers (scheduling it on WGS would block on missing inputs).
        for rtype in ("wes", "wgs"):
            with self.subTest(run_type=rtype):
                args = ["--arg", "cnv_enabled=true"]
                if rtype == "wgs":
                    args = ["--arg", "run_type=wgs"] + args
                proc = run_plan(ROOT, args)
                self.assertEqual(proc.returncode, 0, proc.stdout)
                insts = parse_plan(proc.stdout)
                names = {i["name"] for i in insts if i["status"] == "run"}
                for name in ("freec_config_mini", "freec_call_paired_mini",
                             "plot_freec_mini", "all_cnv_mini"):
                    self.assertIn(name, names)
                unpaired = ("unpair_freec_config_mini2",
                            "freec_call_unpaired_mini2",
                            "plot_freec_unpaired_mini2",
                            "all_cnv_unpaired_mini2")
                if rtype == "wes":
                    for name in unpaired:
                        self.assertIn(name, names)
                else:
                    for name in unpaired:
                        self.assertNotIn(name, names)
                    self.assertNotIn("workflow-level inputs missing", proc.stdout)
                for bad in ("unpair_freec_config_mini",
                            "freec_call_unpaired_mini",
                            "plot_freec_unpaired_mini",
                            "all_cnv_unpaired_mini",
                            "freec_config_mini2",
                            "freec_call_paired_mini2",
                            "plot_freec_mini2",
                            "all_cnv_mini2"):
                    self.assertNotIn(bad, names)
        proc_off = run_plan(ROOT)
        self.assertEqual(proc_off.returncode, 0, proc_off.stdout)
        names_off = {i["name"] for i in parse_plan(proc_off.stdout)
                     if i["status"] == "run"}
        self.assertFalse(any("freec" in n or n.startswith("all_cnv")
                             for n in names_off),
                         "CNV scheduled while cnv_enabled=false")

    def test_wgs_plan_uses_whole_genome_intervals(self):
        proc = run_plan(ROOT, ["--arg", "run_type=wgs"])
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        assert_wgs_intervals_plan(self, insts)
        self.assertNotIn("SCI-AGG-RACE", proc.stdout)

    def test_old_wgs_exome_bed_logic_fails_plan_guard(self):
        tmp = tempfile.mkdtemp(prefix="clindet-g1-wgs-mut-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        p = tree / "rules/91_wgs_callers.oxoflow"
        p.write_text(p.read_text().replace("-L {input.regions}", "-L {config.target_bed}"))
        proc = run_plan(tree, ["--arg", "run_type=wgs"])
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        with self.assertRaises(AssertionError):
            assert_wgs_intervals_plan(self, insts)

    def test_multipair_wes_wgs_aggregation_single_instance_and_no_race(self):
        tmp = tempfile.mkdtemp(prefix="clindet-g1-agg-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        (tree / "samplesheet.csv").write_text(
            SHEET_HEADER +
            sheet_row("pA", "pA-T", "pA-N", "reads/pA-T_R1.fq.gz", "reads/pA-T_R2.fq.gz",
                      "reads/pA-N_R1.fq.gz", "reads/pA-N_R2.fq.gz",
                      "reads/pA_R1.fq.gz", "reads/pA_R2.fq.gz") +
            sheet_row("pB", "pB-T", "pB-N", "reads/pB-T_R1.fq.gz", "reads/pB-T_R2.fq.gz",
                      "reads/pB-N_R1.fq.gz", "reads/pB-N_R2.fq.gz",
                      "reads/pB_R1.fq.gz", "reads/pB_R2.fq.gz"))
        ensure_sheet_reads(tree)
        proc = run_plan(tree)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        assert_aggregation_plan(self, insts, ["pA", "pB"])
        self.assertNotIn("SCI-AGG-RACE", proc.stdout)
        self.assertTrue(matching(insts, "prep_multiqc_data_pA")[0]["status"] == "run")
        self.assertTrue(matching(insts, "prep_multiqc_data_pB")[0]["status"] == "run")
        proc_wgs = run_plan(tree, ["--arg", "run_type=wgs"])
        self.assertEqual(proc_wgs.returncode, 0, proc_wgs.stdout)
        insts_wgs = parse_plan(proc_wgs.stdout)
        self.assertEqual(len(matching(insts_wgs, "vardict_wgs_bed_wgs")), 1)
        self.assertEqual(len(matching(insts_wgs, "combined_multiqc_prep_multiqc_data")), 1)
        self.assertEqual(len(combined_main(insts_wgs)), 1)
        self.assertNotIn("SCI-AGG-RACE", proc_wgs.stdout)

    def test_tumor_only_only_cohort_gets_combined_multiqc(self):
        tmp = tempfile.mkdtemp(prefix="clindet-g1-to-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        (tree / "samplesheet.csv").write_text(
            SHEET_HEADER +
            sheet_row("only", "only-T", "", "reads/only-T_R1.fq.gz", "reads/only-T_R2.fq.gz",
                      "", "", "reads/only_R1.fq.gz", "reads/only_R2.fq.gz"))
        ensure_sheet_reads(tree)
        proc = run_plan(tree)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        to_prep = matching(insts, "prep_multiqc_data_tumor_only")
        self.assertEqual(len(to_prep), 1)
        self.assertEqual(to_prep[0]["status"], "run")
        combined_main_inst = combined_main(insts)
        self.assertEqual(len(combined_main_inst), 1)
        self.assertEqual(combined_main_inst[0]["status"], "run",
                         "tumor-only cohort has no combined MultiQC")
        prep = matching(insts, "combined_multiqc_prep_multiqc_data")
        self.assertEqual(len(prep), 1)
        self.assertEqual(prep[0]["status"], "run")
        self.assertIn("multiqc_data/only/filelist.txt", prep[0]["block"])
        self.assertNotIn("SCI-AGG-RACE", proc.stdout)

    def test_old_aggregation_and_tumor_only_gates_fail_guards(self):
        tmp = tempfile.mkdtemp(prefix="clindet-g1-agg-mut-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        # old pair-wildcard gates for the four aggregators
        merge = tree / "rules/50_merge.oxoflow"
        merge.write_text(merge.read_text().replace(
            'when = "(config.run_type == \'wes\' || config.run_type == \'wgs\') && config.pairs_list != []"',
            'when = "(config.run_type == \'wes\' && wildcard.control != \'\') || (config.run_type == \'wgs\' && wildcard.control != \'\')"'))
        rep = tree / "rules/60_report.oxoflow"
        txt = rep.read_text()
        txt = txt.replace(
            'when = "(config.run_report && (config.run_type == \'wes\' || config.run_type == \'wgs\') && config.pairs_list != [])"',
            'when = "((config.run_type == \'wes\' && wildcard.control != \'\') || (config.run_type == \'wgs\' && wildcard.control != \'\')) && (config.run_report)"')
        rep.write_text(txt)
        wgs = tree / "rules/91_wgs_callers.oxoflow"
        wgs.write_text(wgs.read_text().replace(
            'name = "vardict_wgs_bed_wgs"\nwhen = "config.run_type == \'wgs\'"',
            'name = "vardict_wgs_bed_wgs"\nwhen = "config.run_type == \'wgs\' && wildcard.control != \'\'"'))
        (tree / "samplesheet.csv").write_text(
            SHEET_HEADER +
            sheet_row("pA", "pA-T", "pA-N", "reads/pA-T_R1.fq.gz", "reads/pA-T_R2.fq.gz",
                      "reads/pA-N_R1.fq.gz", "reads/pA-N_R2.fq.gz") +
            sheet_row("pB", "pB-T", "pB-N", "reads/pB-T_R1.fq.gz", "reads/pB-T_R2.fq.gz",
                      "reads/pB-N_R1.fq.gz", "reads/pB-N_R2.fq.gz"))
        ensure_sheet_reads(tree)
        proc = run_plan(tree)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        old_bad = ("SCI-AGG-RACE" in proc.stdout or
                   len(matching(insts, "make_region_bed_list")) != 1 or
                   any(i["status"] != "run"
                       for i in matching(insts, "make_region_bed_list") +
                       matching(insts, "combined_multiqc_prep_multiqc_data") +
                       combined_main(insts)))
        self.assertTrue(old_bad,
                        "old aggregation gates unexpectedly passed the single-instance guard")
        with self.assertRaises(AssertionError):
            assert_aggregation_plan(self, insts, ["pA", "pB"])
        # old paired-only combined gate misses tumor-only-only cohort
        rep.write_text(rep.read_text().replace(
            'when = "(config.run_report && (config.run_type == \'wes\' || config.run_type == \'wgs\') && config.pairs_list != [])"',
            'when = "((config.run_type == \'wes\' && wildcard.control != \'\') || (config.run_type == \'wgs\' && wildcard.control != \'\')) && (config.run_report)"'))
        (tree / "samplesheet.csv").write_text(
            SHEET_HEADER +
            sheet_row("only", "only-T", "", "reads/only-T_R1.fq.gz", "reads/only-T_R2.fq.gz"))
        ensure_sheet_reads(tree)
        proc2 = run_plan(tree)
        self.assertEqual(proc2.returncode, 0, proc2.stdout)
        insts2 = parse_plan(proc2.stdout)
        self.assertFalse(any(i["status"] == "run" for i in combined_main(insts2)),
                         "old paired-only gate unexpectedly scheduled combined MultiQC")

    def test_default_wes_and_rna_per_pair_reads_and_old_global_mutation(self):
        proc = run_plan(ROOT)
        self.assertEqual(proc.returncode, 0, proc.stdout)
        insts = parse_plan(proc.stdout)
        assert_per_pair_reads_plan(self, insts)
        tmp = tempfile.mkdtemp(prefix="clindet-g1-reads-mut-")
        self.addCleanup(shutil.rmtree, tmp, True)
        tree = copy_workflow_tree(tmp)
        # old global fixture reads (same literal path for every pair)
        for rel in ("rules/00_common.oxoflow", "rules/70_unpaired.oxoflow"):
            p = tree / rel
            txt = p.read_text()
            txt = txt.replace('{tumor_r1}', 'test/fixtures/reads/mini-T_R1.fq.gz')
            txt = txt.replace('{tumor_r2}', 'test/fixtures/reads/mini-T_R2.fq.gz')
            txt = txt.replace('{normal_r1}', 'test/fixtures/reads/mini-NC_R1.fq.gz')
            txt = txt.replace('{normal_r2}', 'test/fixtures/reads/mini-NC_R2.fq.gz')
            p.write_text(txt)
        proc_m = run_plan(tree)
        self.assertEqual(proc_m.returncode, 0, proc_m.stdout)
        insts_m = parse_plan(proc_m.stdout)
        with self.assertRaises(AssertionError):
            assert_per_pair_reads_plan(self, insts_m)


def _write_stub(stub, name, body):
    p = Path(stub) / name
    p.write_text(body)
    p.chmod(0o755)
    return p


GENERIC_STUB = r'''#!/usr/bin/env python3
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": os.path.basename(sys.argv[0]), "args": args}) + "\n")
if os.environ.get("STUB_FAIL") == "1":
    sys.stderr.write("forced failure\n"); sys.exit(1)
tool = os.path.basename(sys.argv[0])
if tool == "fastp":
    def val(flag):
        return args[args.index(flag) + 1]
    for flag in ("-o", "-O", "-h", "-j"):
        p = val(flag)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "wb").write(b"stub\n")
elif tool == "gatk":
    if "-O" in args:
        out = args[args.index("-O") + 1]
        os.makedirs(os.path.dirname(out), exist_ok=True)
        open(out, "w").write("pileup\n")
elif tool == "multiqc":
    out = args[args.index("--filename") + 1]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w").write("<html>multiqc</html>\n")
'''


class ExecutedAuditShellTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-g1-exec-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)
        self.stub = self.tmp / "stub"
        self.stub.mkdir()
        for name in ("fastp", "gatk", "multiqc"):
            _write_stub(self.stub, name, GENERIC_STUB)
        self.rules = rule_harness.rule_map()

    def _render(self, name, config=None, pair_id="mini", inputs=None,
                outputs=None, wildcards=None):
        cfg = {"output_dir": str(self.tmp / "out"),
               "genome_version": "hg38_chr21"}
        if config:
            cfg.update(config)
        shell, _ = rule_harness.render_rule(
            self.rules, name, config=cfg, pair_id=pair_id,
            inputs=inputs, outputs=outputs, wildcards=wildcards)
        vals = outputs.values() if isinstance(outputs, dict) else outputs
        for p in vals:
            Path(p).parent.mkdir(parents=True, exist_ok=True)
        return shell

    def test_fastp_tumor_and_rna_rules_use_distinct_per_pair_reads(self):
        log = self.tmp / "fastp.jsonl"
        for pair, suffix in (("pA", "A"), ("pB", "B")):
            r1 = self.tmp / ("in_%s_R1.fq.gz" % suffix)
            r2 = self.tmp / ("in_%s_R2.fq.gz" % suffix)
            r1.write_bytes(b"r1-%s\n" % suffix.encode())
            r2.write_bytes(b"r2-%s\n" % suffix.encode())
            for rule, w1, w2, inp_key in (
                    ("fastp_tumor_sample", "tumor_r1", "tumor_r2", "R1"),
                    ("fastp_trim", "rna_r1", "rna_r2", "R1")):
                out = self.tmp / ("out-%s-%s" % (rule, pair))
                outs = [str(out) + "-R1.fq.gz", str(out) + "-R2.fq.gz",
                        str(out) + ".html", str(out) + ".json"]
                shell = self._render(
                    rule, pair_id=pair,
                    inputs={"R1": str(r1), "R2": str(r2)},
                    outputs=outs,
                    wildcards={w1: str(r1), w2: str(r2)})
                proc = rule_harness.run_shell(
                    shell, cwd=ROOT, stub_bin=self.stub,
                    extra_env={"STUB_LOG": str(log)})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for p in outs:
                    self.assertTrue(Path(p).exists(), p)
        entries = [json.loads(x) for x in log.read_text().splitlines()]
        inputs = [" ".join(e["args"]) for e in entries]
        self.assertTrue(any("in_A_R1.fq.gz" in x for x in inputs))
        self.assertTrue(any("in_B_R1.fq.gz" in x for x in inputs))
        self.assertFalse(all("in_A_R1.fq.gz" in x for x in inputs if "fastp" in x))

    def test_m2_st_wgs_whole_genome_intervals_and_fail_closed(self):
        log = self.tmp / "gatk.jsonl"
        regions = self.tmp / "wgs_regions.bed"
        regions.write_text("chr21\t0\t900\n")
        out = self.tmp / "out.table"
        shell = self._render(
            "M2_ST_wgs", pair_id="mini",
            inputs={"Tum": str(self.tmp / "T.bam"),
                    "af_vcf": str(self.tmp / "af.vcf.gz"),
                    "ref": str(self.tmp / "ref.fa"),
                    "regions": str(regions)},
            outputs=[str(out)],
            config={"target_bed": str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed")})
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub,
                                      extra_env={"STUB_LOG": str(log)})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        entry = json.loads(log.read_text().splitlines()[-1])
        args = entry["args"]
        self.assertEqual(args[args.index("-L") + 1], str(regions))
        self.assertNotIn("exome_target_hg38_chr21.bed", " ".join(args))
        # missing whole-genome intervals fails closed before GATK
        log.unlink()
        out.unlink()
        shell_missing = self._render(
            "M2_ST_wgs", pair_id="mini",
            inputs={"Tum": str(self.tmp / "T.bam"),
                    "af_vcf": str(self.tmp / "af.vcf.gz"),
                    "ref": str(self.tmp / "ref.fa"),
                    "regions": str(self.tmp / "missing_wgs.bed")},
            outputs=[str(out)])
        proc2 = rule_harness.run_shell(shell_missing, cwd=ROOT, stub_bin=self.stub,
                                       extra_env={"STUB_LOG": str(log)})
        self.assertNotEqual(proc2.returncode, 0)
        self.assertIn("WGS whole-genome intervals BED missing", proc2.stderr)
        self.assertFalse(log.exists())
        self.assertFalse(out.exists())

    def test_combined_multiqc_prep_and_report_execute_over_both_pairs(self):
        f1 = self.tmp / "pA.txt"
        f2 = self.tmp / "pB.txt"
        f1.write_text("/x/pA.json\n/x/shared.txt\n")
        f2.write_text("/x/pB.json\n/x/shared.txt\n")
        out = self.tmp / "out/filelist.txt"
        shell = self._render(
            "combined_multiqc_prep_multiqc_data",
            inputs=[str(f1), str(f2)], outputs=[str(out)])
        proc = rule_harness.run_shell(shell, cwd=ROOT, stub_bin=self.stub)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(out.read_text().splitlines(),
                         ["/x/pA.json", "/x/pB.json", "/x/shared.txt"])
        # execute combined_multiqc shell with a stub multiqc
        log = self.tmp / "multiqc.jsonl"
        report = self.tmp / "out/multiqc_report.html"
        shell2 = self._render(
            "combined_multiqc", inputs={0: str(out)}, outputs=[str(report)])
        proc2 = rule_harness.run_shell(
            shell2, cwd=ROOT, stub_bin=self.stub,
            extra_env={"STUB_LOG": str(log)})
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        self.assertTrue(report.exists())
        entry = json.loads(log.read_text().splitlines()[-1])
        self.assertEqual(entry["tool"], "multiqc")
        self.assertIn(str(out), " ".join(entry["args"]))


RSCRIPT = shutil.which("Rscript")
FLAG_PROFILE = ROOT / "test/r/flag_stub_profile.R"


def _has_flag_packages():
    if not RSCRIPT:
        return False
    probe = subprocess.run(
        [RSCRIPT, "-e",
         'pkgs <- c("data.table","GenomicRanges","IRanges","rtracklayer","GenomeInfoDb"); '
         'cat(all(vapply(pkgs, function(p) requireNamespace(p, quietly=TRUE), logical(1))))'],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    return probe.returncode == 0 and probe.stdout.strip().endswith("TRUE")


@unittest.skipUnless(RSCRIPT, "Rscript is required")
class FlagMutationRnaTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="clindet-g1-flag-"))
        self.addCleanup(shutil.rmtree, str(self.tmp), True)

    def _run_flag(self, script, bed_text, profile=None):
        maf = self.tmp / "in.maf"
        maf.write_text("Chromosome\tStart_Position\tEnd_Position\tTumor_Sample_Barcode\n"
                       "chr21\t100\t100\tmini-T\n")
        beds = self.tmp / "beds.tsv"
        beds.write_text(bed_text)
        out = self.tmp / "out.maf"
        log = self.tmp / "out.log"
        env = os.environ.copy()
        if profile:
            env["R_PROFILE_USER"] = str(profile)
        cmd = [RSCRIPT, str(ROOT / "scripts/smk.R"), "--script", str(script),
               "--input", "maf", str(maf), "--input", "bed_list", str(beds),
               "--param", "genome_version", "hg38_chr21",
               "--param", "chr_col", "Chromosome",
               "--param", "start_col", "Start_Position",
               "--param", "end_col", "End_Position",
               "--param", "keep_chr_prefix", "FALSE",
               "--param", "ignore_strand", "TRUE",
               "--param", "max_region_labels", "10",
               "--output", "maf", str(out), "--log", "log", str(log)]
        proc = subprocess.run(cmd, cwd=str(ROOT), env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, timeout=120)
        return proc, out

    def test_empty_bed_list_writes_explicit_zero_and_NONE(self):
        proc, out = self._run_flag(ROOT / "scripts/flag_mutation_maf.R",
                                   "name\tpath\n", profile=FLAG_PROFILE)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = [line.split("\t") for line in out.read_text().splitlines()]
        self.assertEqual(rows[0][-2:], ["bed_annotation_count", "bed_annotation_labels"])
        self.assertEqual(rows[1][-2:], ["0", "NONE"])

    @unittest.skipUnless(_has_flag_packages(),
                         "real R GenomicRanges/data.table packages not installed")
    def test_old_empty_bed_logic_blank_output_and_mutation(self):
        # real packages: current script explicit zero/NONE
        proc, out = self._run_flag(ROOT / "scripts/flag_mutation_maf.R",
                                   "name\tpath\n")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = [line.split("\t") for line in out.read_text().splitlines()]
        self.assertEqual(rows[1][-2:], ["0", "NONE"])
        # mutated old script: remove the early empty-bed branch
        src = (ROOT / "scripts/flag_mutation_maf.R").read_text()
        start = src.index("  if (nrow(bed_list) == 0L) {")
        end = src.index("  maf_gr <- maf_to_granges(", start)
        old = src[:start] + src[end:]
        old_path = self.tmp / "old_flag.R"
        old_path.write_text(old)
        proc2, out2 = self._run_flag(old_path, "name\tpath\n")
        self.assertEqual(proc2.returncode, 0, proc2.stderr)
        rows2 = [line.split("\t") for line in out2.read_text().splitlines()]
        self.assertNotEqual(rows2[1][-2:], ["0", "NONE"],
                            "old empty-BED logic unexpectedly matched new explicit output")
        self.assertEqual(rows2[1][-2:], ["", ""])


if __name__ == "__main__":
    # verbosity=2 keeps every skip reason visible in CI logs (e.g. the
    # real-package gate below), so skipped coverage cannot hide silently.
    unittest.main(verbosity=2)
