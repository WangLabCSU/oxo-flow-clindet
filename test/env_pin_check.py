#!/usr/bin/env python3
"""Offline environment-pin audit (Python 3.6+).

Every envs/*.yaml must be a complete linux-64 closure pinned to exact
channel::name=version=build entries matching test/env_pin_snapshot.json
(recorded from a conda dry-run solve of the declared channels). Ranges,
unpinned names, version-only pins, unknown channels, duplicates, and dropped
closure packages fail the audit.
"""
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(os.environ.get("CLINDET_ROOT", str(Path(__file__).resolve().parents[1])))
ENVS = ROOT / "envs"
MAIN = ROOT / "main.oxoflow"
SNAPSHOT = Path(__file__).resolve().parent / "env_pin_snapshot.json"

ALLOWED_CHANNELS = {"conda-forge", "bioconda", "umccr"}
PIN_RE = re.compile(
    r"^(?P<channel>[A-Za-z0-9_.\-]+)::(?P<name>[A-Za-z0-9_.\-]+)="
    r"(?P<version>[^=\s]+)=(?P<build>[^=\s]+)$")


def parse_env(text):
    name = None
    channels = []
    conda = []
    pip = []
    section = None
    pip_mode = False
    for raw in text.splitlines():
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip())
        if indent == 0:
            pip_mode = False
            if stripped.startswith("name:"):
                name = stripped.split(":", 1)[1].strip()
                section = None
            elif stripped == "channels:":
                section = "channels"
            elif stripped == "dependencies:":
                section = "dependencies"
            else:
                section = None
            continue
        if section == "channels" and stripped.startswith("- "):
            channels.append(stripped[2:].strip().strip("'\""))
        elif section == "dependencies" and stripped.startswith("- "):
            item = stripped[2:].strip().strip("'\"")
            if indent >= 6 or pip_mode:
                if item == "pip:":
                    pip_mode = True
                    continue
                pip.append(item)
            elif item == "pip:":
                pip_mode = True
            else:
                conda.append(item)
    return name, channels, conda, pip


def snapshot_environments():
    data = json.loads(SNAPSHOT.read_text(encoding="utf-8"))
    return data.get("environments", {})


def check_env_text(rel, text, expected_pins):
    errors = []
    name, channels, conda, pip = parse_env(text)
    if not name:
        errors.append("%s: missing name: field" % rel)
    if not channels:
        errors.append("%s: no channels declared" % rel)
    invalid_channels = [c for c in channels if c not in ALLOWED_CHANNELS]
    if invalid_channels:
        errors.append("%s: invalid channels %r" % (rel, invalid_channels))
    if pip:
        errors.append("%s: pip requirements are not covered by the exact conda closure: %r" %
                      (rel, pip[:5]))
    if not conda:
        errors.append("%s: no conda dependencies" % rel)
    pins = []
    names = {}
    for dep in conda:
        m = PIN_RE.match(dep)
        if not m:
            errors.append("%s: conda dependency is not an exact "
                          "channel::name=version=build pin: %r" % (rel, dep))
            continue
        channel = m.group("channel")
        pkg = m.group("name")
        if channel not in ALLOWED_CHANNELS:
            errors.append("%s: dependency uses unknown channel %r: %r" %
                          (rel, channel, dep))
        if channels and channel not in channels:
            errors.append("%s: dependency channel %r is not declared in channels %r" %
                          (rel, channel, channels))
        if pkg in names:
            errors.append("%s: duplicate dependency %s" % (rel, pkg))
        names[pkg] = dep
        pins.append(dep)
    if expected_pins is not None:
        got = set(pins)
        expected = set(expected_pins)
        missing = sorted(expected - got)
        extra = sorted(got - expected)
        if missing:
            errors.append("%s: missing %d closure pin(s), e.g. %r" %
                          (rel, len(missing), missing[:5]))
        if extra:
            errors.append("%s: unexpected pin(s) not in solve snapshot, e.g. %r" %
                          (rel, extra[:5]))
        if len(pins) != len(set(pins)):
            errors.append("%s: duplicate pin entries" % rel)
    return errors


def check_envs():
    errors = []
    snapshot = snapshot_environments()
    env_files = sorted(ENVS.glob("*.yaml"))
    if not env_files:
        return ["no envs/*.yaml files found"]
    stems = {p.stem for p in env_files}
    expected_envs = set(snapshot.keys())
    if expected_envs - stems:
        errors.append("env specs missing for snapshot envs: %r" %
                      sorted(expected_envs - stems))
    if stems - expected_envs:
        errors.append("env specs without a closure snapshot: %r" %
                      sorted(stems - expected_envs))
    main_text = MAIN.read_text(encoding="utf-8")
    referenced = set(re.findall(r'(?m)^\s*conda\s*=\s*"envs/([^"]+)\.yaml"\s*$',
                                main_text))
    if referenced - stems:
        errors.append("main.oxoflow references missing env specs: %r" %
                      sorted(referenced - stems))
    for path in env_files:
        rel = "envs/%s" % path.name
        errors.extend(check_env_text(
            rel, path.read_text(encoding="utf-8"), snapshot.get(path.stem)))
    return errors


def main():
    errors = check_envs()
    if errors:
        for e in errors:
            print("ENV-PIN FAIL:", e)
        return 1
    snap = snapshot_environments()
    print("  env-pin audit PASS (%d env specs, %d exact-build closure pins)" % (
        len(snap), sum(len(v) for v in snap.values())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
