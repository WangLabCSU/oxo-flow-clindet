#!/usr/bin/env python3
"""Validate the gated-coverage manifest and the CLINDET_EXEC_LOG trace.

The manifest (test/gated_coverage_manifest.json) is authoritative for every
rule parsed from rules/*.oxoflow: exact gate expression, category, and the
test suite/function(s) that execute it.  Rule shells are recorded only when a
rendered shell is actually launched by rule_harness.run_shell()/popen_shell()
into $CLINDET_EXEC_LOG; rendering text without executing it is not recorded.

Usage:
  CLINDET_EXEC_LOG=/tmp/exec.log python3 test/check_exec_trace.py
  python3 test/check_exec_trace.py --log /tmp/exec.log
"""
import argparse
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import check_static  # noqa: E402

MANIFEST_PATH = ROOT / "test/gated_coverage_manifest.json"
CATEGORIES = ("executed", "plan_static", "historical", "aggregator")
TEST_REF_RE = re.compile(r"^(test/test_[A-Za-z0-9_]+\.py)::(test_[A-Za-z0-9_]+)$")


def load_manifest(path=None):
    return json.loads(Path(path or MANIFEST_PATH).read_text())


def parse_rule_gates(rules):
    gates = {}
    for name, rule in rules.items():
        m = re.search(r'(?m)^when\s*=\s*"([^"]*)"', rule.get("block", ""))
        gates[name] = m.group(1) if m else ""
    return gates


def manifest_errors(rules=None, manifest=None, manifest_path=None):
    errs = []
    if rules is None:
        rules = check_static.parse_rules()
    if manifest is None:
        manifest = load_manifest(manifest_path)
    entries = manifest.get("rules")
    if not isinstance(entries, dict):
        return ["manifest must contain a 'rules' object"]
    parsed = set(rules)
    listed = set(entries)
    missing = sorted(parsed - listed)
    unknown = sorted(listed - parsed)
    if missing:
        errs.append("manifest missing parsed rules: %s" % ", ".join(missing[:10]))
    if unknown:
        errs.append("manifest lists unknown rules: %s" % ", ".join(unknown[:10]))

    gates = parse_rule_gates(rules)
    actual_counts = {"total": len(entries)}
    for cat in CATEGORIES:
        actual_counts[cat] = 0
    for name in sorted(parsed & listed):
        entry = entries[name]
        if not isinstance(entry, dict):
            errs.append("manifest entry for %s is not an object" % name)
            continue
        cat = entry.get("category")
        if cat not in CATEGORIES:
            errs.append("manifest %s has invalid category %r" % (name, cat))
        else:
            actual_counts[cat] += 1
        if entry.get("gate") != gates[name]:
            errs.append("manifest %s gate mismatch: manifest=%r parsed=%r" % (
                name, entry.get("gate"), gates[name]))
        tests = entry.get("tests")
        if not isinstance(tests, list) or not all(isinstance(t, str) for t in tests):
            errs.append("manifest %s tests must be a list of strings" % name)
            continue
        if len(tests) != len(set(tests)):
            errs.append("manifest %s has duplicate test refs" % name)
        if cat == "executed" and not tests:
            errs.append("manifest executed rule %s has no test refs" % name)
        if cat != "executed" and tests:
            errs.append("manifest non-executed rule %s must not list test refs" %
                        name)
        for ref in tests:
            m = TEST_REF_RE.match(ref)
            if not m:
                errs.append("manifest %s has malformed test ref %r" % (name, ref))
                continue
            suite_path, func = ROOT / m.group(1), m.group(2)
            if not suite_path.is_file():
                errs.append("manifest %s references missing suite %s" %
                            (name, m.group(1)))
                continue
            src = suite_path.read_text()
            if not re.search(r"(?m)^\s*def %s\s*\(" % re.escape(func), src):
                errs.append("manifest %s references missing test function %s in %s" %
                            (name, func, m.group(1)))

    counts = manifest.get("counts", {})
    if counts.get("total") != len(entries):
        errs.append("manifest total count %r != %d entries" % (
            counts.get("total"), len(entries)))
    for cat in CATEGORIES:
        if counts.get(cat) != actual_counts[cat]:
            errs.append("manifest %s count %r != actual %d" % (
                cat, counts.get(cat), actual_counts[cat]))

    # Excluded (not ported) families: documented machine-readably, never in
    # the parsed workflow.
    families = manifest.get("excluded_families")
    if not isinstance(families, list) or not families:
        errs.append("manifest must list excluded_families")
    else:
        seen = set()
        for fam in families:
            if not isinstance(fam, dict):
                errs.append("excluded family entry is not an object")
                continue
            if fam.get("status") != "not_ported":
                errs.append("excluded family %r must have status not_ported" %
                            fam.get("family"))
            upstream = fam.get("upstream_rules", [])
            if not isinstance(upstream, list) or not upstream:
                errs.append("excluded family %r has no upstream_rules" %
                            fam.get("family"))
                continue
            for rule_name in upstream:
                if rule_name in rules:
                    errs.append("excluded upstream rule %s is ported in rules" %
                                rule_name)
                if rule_name in seen:
                    errs.append("excluded upstream rule %s appears twice" %
                                rule_name)
                seen.add(rule_name)
        expected_excluded = set(check_static.GATED_AUDIT_ABSENT_UPSTREAM_RULES)
        if seen != expected_excluded:
            errs.append("manifest excluded upstream rules differ from audit "
                        "contract: missing=%s extra=%s" % (
                            sorted(expected_excluded - seen)[:8],
                            sorted(seen - expected_excluded)[:8]))
    return errs


def read_trace(path):
    records = {}
    errs = []
    p = Path(path)
    if not p.is_file():
        return records, ["exec trace log missing: %s" % path]
    for lineno, line in enumerate(p.read_text().splitlines(), 1):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) != 3:
            errs.append("exec trace line %d malformed: %r" % (lineno, line))
            continue
        rule, suite, test = parts
        if suite == "-" or test == "-":
            ref = None
        else:
            ref = "test/%s::%s" % (suite, test)
        records.setdefault(rule, set()).add(ref)
    return records, errs


def trace_errors(rules=None, manifest=None, log_path=None):
    errs = []
    if rules is None:
        rules = check_static.parse_rules()
    if manifest is None:
        manifest = load_manifest()
    if log_path is None:
        log_path = os.environ.get("CLINDET_EXEC_LOG")
    if not log_path:
        return ["CLINDET_EXEC_LOG is not set and --log was not supplied"]
    records, parse_errs = read_trace(log_path)
    errs.extend(parse_errs)
    entries = manifest.get("rules", {})
    executed = {name for name, e in entries.items()
                if e.get("category") == "executed"}
    for rule in sorted(records):
        if rule not in entries:
            errs.append("exec trace contains unknown rule: %s" % rule)
        elif entries[rule].get("category") != "executed":
            errs.append(
                "manifest stale: rule %s is recorded as executed but category=%s" %
                (rule, entries[rule].get("category")))
    missing = sorted(executed - set(records))
    if missing:
        errs.append("executed manifest rules with no CLINDET_EXEC_LOG record: %s" %
                    ", ".join(missing))
    for rule in sorted(executed & set(records)):
        expected = set(entries[rule].get("tests", []))
        observed = {ref for ref in records[rule] if ref is not None}
        extra = sorted(observed - expected)
        absent = sorted(expected - observed)
        if extra:
            errs.append("trace records unlisted test(s) for %s: %s" %
                        (rule, ", ".join(extra)))
        if absent:
            errs.append("manifest tests without trace record for %s: %s" %
                        (rule, ", ".join(absent)))
    return errs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default=str(MANIFEST_PATH))
    parser.add_argument("--log", default=None)
    args = parser.parse_args(argv)
    rules = check_static.parse_rules()
    manifest = load_manifest(args.manifest)
    errs = manifest_errors(rules, manifest)
    errs += trace_errors(rules, manifest, args.log)
    if errs:
        for e in errs:
            print("FAIL: " + e)
        return 1
    counts = manifest["counts"]
    executed = counts["executed"]
    print("PASS: manifest (%d rules: %d executed, %d historical, %d plan_static, "
          "%d aggregator) and exec trace (%d executed rules recorded)" % (
              counts["total"], executed, counts["historical"],
              counts["plan_static"], counts["aggregator"], executed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
