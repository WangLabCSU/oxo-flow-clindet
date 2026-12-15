#!/usr/bin/env python3
"""Offline static assertions for the oxo-flow-clindet port (no engine needed).

Run directly (`python3 test/check_static.py`) or through test/run.sh.
Python >= 3.6 compatible (the host's system python3 is 3.6).
"""
from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parent.parent
ERRORS = []


def check(cond, msg):
    if not cond:
        ERRORS.append(msg)


def parse_rules():
    rules = {}
    for path in sorted(ROOT.rglob("*.oxoflow")):
        text = path.read_text()
        blocks = re.split(r"(?m)^\[\[rules\]\]\s*\n", text)[1:]
        for block in blocks:
            nm = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            if not nm:
                continue
            sm = re.search(r'(?ms)^shell\s*=\s*"""(.*?)"""', block)
            if not sm:
                sm = re.search(r'(?m)^shell\s*=\s*"([^"]*)"', block)
            name = nm.group(1)
            check(name not in rules, "duplicate rule name: " + name)
            rules[name] = {
                "file": str(path.relative_to(ROOT)),
                "block": block,
                "shell": sm.group(1) if sm else "",
            }
    return rules


def strip_quotes_and_comments(shell):
    lines = [l for l in shell.splitlines() if not l.lstrip().startswith("#")]
    s = "\n".join(lines)
    s = re.sub(r"'[^']*'", "", s)
    s = re.sub(r'"[^"]*"', "", s)
    return s


def main():
    meta = json.loads((ROOT / "metadata.json").read_text())
    rules = parse_rules()

    # ---- metadata.json schema / scope -------------------------------------
    check(len(rules) == 189, "expected 189 rule definitions, parsed %d" % len(rules))
    check("rating" not in meta,
          "metadata.json must not declare an effective rating (fleet derives it)")
    scope = meta.get("scope")
    check(isinstance(scope, list), "metadata scope must be a list of rule names")
    if isinstance(scope, list):
        check(len(scope) == len(rules),
              "metadata scope length %d != rule count %d" % (len(scope), len(rules)))
        check(meta.get("rule_count") == len(rules),
              "metadata rule_count %r != rule count %d" % (meta.get("rule_count"), len(rules)))
        check(len(scope) == len(set(scope)), "metadata scope has duplicates")
        check(set(scope) == set(rules),
              "metadata scope differs from rule names: missing=%s extra=%s" % (
                  sorted(set(rules) - set(scope))[:5], sorted(set(scope) - set(rules))[:5]))
        check(all(re.match(r"^[A-Za-z0-9_]+$", s) for s in scope),
              "metadata scope must contain rule names only, not prose")
        check(scope == sorted(scope), "metadata scope should be sorted")

    tools = meta.get("tools", [])
    for prefix, needle in [
        ("gatk4", "envs/gatk4.yaml"),
        ("vardict-java", "envs/vardict.yaml"),
        ("muse", "envs/muse.yaml"),
        ("caveman", "Singularity/Docker image"),
    ]:
        entry = next((t for t in tools if t.lower().startswith(prefix)), None)
        check(entry is not None and needle in entry,
              "metadata tools entry for %s should mention %s (got %r)" % (prefix, needle, entry))

    desc = meta.get("description", "")
    check("skip_caveman=true" in desc and "vep_cache_ready=false" in desc,
          "metadata description should state the bench gating boundary")
    check("legacy tx-ubuntu" in desc,
          "metadata description should qualify legacy WGS/RNA evidence")

    # ---- Java temp scratch (no shared /tmp) ------------------------------
    main_text = (ROOT / "main.oxoflow").read_text()
    check(not re.search(r"(?m)^java_temp_dir\s*=", main_text),
          "main.oxoflow must not configure a shared java_temp_dir")
    java_rules = []
    for name, r in rules.items():
        shell = r["shell"]
        check("java_temp_dir" not in shell and "java_temp_dir" not in r["block"],
              "%s still references java_temp_dir" % name)
        check("java.io.tmpdir=/tmp" not in shell,
              "%s passes shared /tmp as java.io.tmpdir" % name)
        residue = shell.replace("${TMPDIR:-/tmp}", "")
        check("/tmp" not in residue,
              "%s contains a literal /tmp path outside ${TMPDIR:-/tmp}" % name)
        if re.search(r"(?:^|\s|&&\s*)(?:gatk|picard)\s", strip_quotes_and_comments(shell)):
            java_rules.append(name)
            check(shell.startswith("set -euo pipefail"),
                  "%s (Java rule) lacks set -euo pipefail" % name)
            want = ('SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/%s.{pair_id}.XXXXXX") || exit 1' % name)
            check(want in shell, "%s lacks per-rule/per-sample scratch setup" % name)
            check("trap 'rm -rf \"$SCRATCH\"' EXIT" in shell,
                  "%s lacks scratch cleanup trap" % name)
            check('export _JAVA_OPTIONS="-Djava.io.tmpdir=$SCRATCH"' in shell,
                  "%s does not pass the scratch dir as java.io.tmpdir" % name)
    check(len(java_rules) >= 36,
          "expected at least 36 GATK/Picard Java rules, found %d" % len(java_rules))

    # ---- strict shells + masked-pipeline sweep ---------------------------
    # freec_call_paired (deliberate mini-fixture fallback) and plot_freec
    # (conditional fallback) are intentionally failure-tolerant and off the
    # default path; everything else with multiple commands or a real shell
    # pipeline must use strict mode so failures are not masked.
    exempt = {"freec_call_paired", "plot_freec"}
    for name, r in rules.items():
        shell = r["shell"]
        if not shell or name in exempt:
            continue
        body = strip_quotes_and_comments(shell)
        multi = "\n" in body.strip()
        pipeline = "|" in body
        chained = "&&" in body
        if multi or pipeline or chained:
            check("set -euo pipefail" in shell,
                  "%s: multi-command/pipeline shell lacks set -euo pipefail" % name)

    vcf_validated = [
        "vardict_paired_mode", "vardict_paired_mode_wgs",
        "unpaired_vardict_single_mode", "unpaired_vardict_single_mode_rna",
        "merge_strelka_manta", "merge_strelka_somatic_manta",
        "merge_strelka_manta_wgs", "merge_strelka_somatic_manta_wgs",
        "varscan2_merge_somatic", "varscan2_merge_somatic_wgs",
        "varscan2_merge_unpaired", "varscan2_merge_unpaired_rna",
        "norm_filter_freebayes", "norm_filter_HaplotypeCaller",
    ]
    vcf_validated += [n for n in rules if n.startswith("vcf_norm_")]
    for name in vcf_validated:
        r = rules.get(name)
        check(r is not None, "missing expected rule " + name)
        if not r:
            continue
        check("set -euo pipefail" in r["shell"],
              "%s lacks set -euo pipefail" % name)
        check("grep -q '^#CHROM'" in r["shell"],
              "%s lacks VCF output validation" % name)
    check("set -euo pipefail" in rules["combined_multiqc_prep_multiqc_data"]["shell"] and
          "[ -s {output[0]} ]" in rules["combined_multiqc_prep_multiqc_data"]["shell"],
          "combined_multiqc_prep_multiqc_data lacks strict mode/validation")

    # ---- varscan rerun guards + strict mode ------------------------------
    for name in ["varscan2_merge_somatic", "varscan2_merge_unpaired",
                 "varscan2_merge_somatic_wgs", "varscan2_merge_unpaired_rna"]:
        shell = rules[name]["shell"]
        check(shell.startswith("set -euo pipefail"),
              "%s lacks set -euo pipefail" % name)
        check("rm -f" in shell and "bgzip" in shell and
              shell.index("rm -f") < shell.index("bgzip"),
              "%s lacks the rm -f *.gz/.tbi guard before bgzip" % name)
        check("grep -q '^#CHROM'" in shell,
              "%s lacks VCF output validation" % name)

    # ---- TRUST4 pin + offline failure ------------------------------------
    trust4 = rules["TRUST4_TBCR"]
    ts = trust4["shell"]
    pin = "54967e39f73f393b0c4cab460d45f7133a15518e"
    check(pin in ts, "TRUST4_TBCR shell must pin commit " + pin)
    check('TRUST4_COMMIT="%s"' % pin in ts, "TRUST4_TBCR PIN variable mismatch")
    check("checkout --detach" in ts, "TRUST4_TBCR must check out the pinned commit")
    check("github.com/liulab-dfci/TRUST4.git" in ts, "TRUST4_TBCR clone URL changed")
    check("offline" in ts.lower() or "unavailable" in ts.lower(),
          "TRUST4_TBCR lacks an explicit offline/network failure message")
    check("set -euo pipefail" in ts, "TRUST4_TBCR lacks set -euo pipefail")

    # ---- STAR_1_pass real log contract -----------------------------------
    star = rules["STAR_1_pass"]["block"]
    check("_STARpass1/Log.out" in star,
          "STAR_1_pass must declare STAR's real pass1 Log.out output")
    check("{pair_id}_pass1.log" not in star,
          "STAR_1_pass still declares the empty pass1 placeholder")
    check("touch {output[0]}" not in rules["STAR_1_pass"]["shell"],
          "STAR_1_pass still touches the placeholder output")
    check("_STARpass1/Log.out" in rules["STAR_mut_map"]["block"],
          "STAR_mut_map pass1 edge must point at STAR's real Log.out")
    for name, r in rules.items():
        check("{pair_id}_pass1.log" not in r["block"],
              "%s still references the removed pass1 placeholder" % name)

    # ---- fixture size (no multi-MB committed references) -----------------
    big = ROOT / "test/fixtures/refs/annotations/1000G_phase1.snps.high_confidence.hg38_chr21.vcf.gz"
    check(not big.exists(), "unused 23 MB 1000G known-sites fixture must not be committed")
    max_fixture = 1024 * 1024
    for p in (ROOT / "test/fixtures").rglob("*"):
        if p.is_file():
            check(p.stat().st_size <= max_fixture,
                  "fixture exceeds 1 MB: %s (%d bytes)" % (p.relative_to(ROOT), p.stat().st_size))

    if ERRORS:
        for e in ERRORS:
            print("FAIL: " + e)
        return 1
    print("PASS: static checks (%d rules)" % len(rules))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
