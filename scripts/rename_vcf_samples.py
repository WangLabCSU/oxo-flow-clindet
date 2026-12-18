#!/usr/bin/env python3
"""Rename VCF sample columns safely, touching only the #CHROM header line.

A global sed over a VCF rewrites INFO/FORMAT annotation strings that merely
contain a sample-name word. This helper parses the header, maps exact sample
columns, validates the mapping/expected sample set, and streams all
metadata/record lines byte-for-byte to a temporary file before atomic
publication. Any failure leaves no stale output at the destination.

Modes:
  --rename OLD=NEW            strict rename; OLD must be present exactly once
  --optional-rename OLD=NEW   rename OLD when present; absent is allowed
  --expect-sample NAME        repeatable; final sample set must equal exactly
                              the listed names (fail closed on unexpected
                              headers, e.g. Strelka germline mini_NC)

Usage:
  python3 scripts/rename_vcf_samples.py --input in.vcf --output out.vcf \
      --rename TUMOR=mini_T --rename NORMAL=mini_NC
"""
import argparse
import os
import shutil
import sys
import tempfile


def _parse_items(items, flag):
    mapping = {}
    for item in items:
        if "=" not in item:
            raise ValueError("%s expects OLD=NEW, got %r" % (flag, item))
        old, new = item.split("=", 1)
        if not old or not new:
            raise ValueError("%s OLD and NEW must be non-empty: %r" % (flag, item))
        if any(ch in new for ch in "\t\r\n "):
            raise ValueError("invalid replacement sample name %r" % new)
        if old in mapping:
            raise ValueError("duplicate %s for old sample %r" % (flag, old))
        mapping[old] = new
    return mapping


def parse_renames(required_items, optional_items=None):
    required = _parse_items(required_items, "--rename")
    optional = _parse_items(optional_items or [], "--optional-rename")
    overlap = set(required) & set(optional)
    if overlap:
        raise ValueError("sample(s) given in both --rename and --optional-rename: %s"
                         % sorted(overlap))
    all_targets = list(required.values()) + list(optional.values())
    if len(set(all_targets)) != len(all_targets):
        raise ValueError("rename targets must be unique: %r" % (all_targets,))
    if not required and not optional:
        raise ValueError("at least one --rename or --optional-rename is required")
    return required, optional


def _process_chrom_header(line, required, optional, expected_samples, input_path):
    ending = b""
    body = line
    for suffix in (b"\r\n", b"\n", b"\r"):
        if body.endswith(suffix):
            ending = suffix
            body = body[:-len(suffix)]
            break
    fields = body.split(b"\t")
    if len(fields) < 9:
        raise ValueError("#CHROM line has fewer than 9 columns in %s" % input_path)
    sample_fields = fields[9:]
    if not sample_fields:
        raise ValueError("no sample columns present in %s" % input_path)
    names = [f.decode("utf-8") for f in sample_fields]
    if len(set(names)) != len(names):
        raise ValueError("duplicate sample columns in input header: %s" % names)
    new_names = list(names)

    for old, new in required.items():
        matches = [i for i, name in enumerate(new_names) if name == old]
        if len(matches) != 1:
            raise ValueError(
                "expected exactly one sample column %r in %s, found %s (header: %s)"
                % (old, input_path, matches, names)
            )
        new_names[matches[0]] = new
    for old, new in optional.items():
        matches = [i for i, name in enumerate(new_names) if name == old]
        if len(matches) > 1:
            raise ValueError(
                "optional rename %r matches multiple sample columns in %s: %s"
                % (old, input_path, names)
            )
        if len(matches) == 1:
            new_names[matches[0]] = new
    if len(set(new_names)) != len(new_names):
        raise ValueError("sample renaming creates duplicate columns: %s" % new_names)
    if expected_samples:
        expected = list(expected_samples)
        if set(new_names) != set(expected) or len(expected) != len(set(expected)):
            raise ValueError(
                "unexpected sample columns in %s: got %s, expected %s"
                % (input_path, new_names, expected)
            )
    fields[9:] = [n.encode("utf-8") for n in new_names]
    return b"\t".join(fields) + ending, names, new_names


def rename_vcf(input_path, output_path, required, optional, expected_samples):
    out_dir = os.path.dirname(os.path.abspath(output_path)) or "."
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(
        prefix="." + os.path.basename(output_path) + ".",
        suffix=".tmp",
        dir=out_dir,
    )
    before = after = None
    found = False
    try:
        with os.fdopen(fd, "wb") as out, open(input_path, "rb") as fin:
            for line in fin:
                if line.startswith(b"#CHROM"):
                    processed, before, after = _process_chrom_header(
                        line, required, optional, expected_samples, input_path
                    )
                    out.write(processed)
                    found = True
                    break
                out.write(line)
            if not found:
                raise ValueError("no #CHROM header line in %s" % input_path)
            # Stream the (potentially multi-GB) record body without buffering.
            shutil.copyfileobj(fin, out, length=1024 * 1024)
            out.flush()
            os.fsync(out.fileno())
        if os.path.getsize(tmp_path) == 0:
            raise ValueError("renamed VCF is empty")
        try:
            os.chmod(tmp_path, 0o644)
        except OSError:
            pass
        os.replace(tmp_path, output_path)
    finally:
        if os.path.exists(tmp_path):
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
    return before, after


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--rename", action="append", default=[])
    parser.add_argument("--optional-rename", action="append", default=[])
    parser.add_argument("--expect-sample", action="append", default=[])
    args = parser.parse_args(argv)
    try:
        required, optional = parse_renames(args.rename, args.optional_rename)
        before, after = rename_vcf(
            args.input, args.output, required, optional, args.expect_sample
        )
    except Exception as exc:
        # Make sure a destination from an earlier run cannot survive a failed
        # rename.
        try:
            if os.path.lexists(args.output):
                os.unlink(args.output)
        except OSError:
            pass
        sys.stderr.write("ERROR: rename_vcf_samples: %s\n" % exc)
        return 1
    sys.stderr.write(
        "rename_vcf_samples: %s -> %s\n" % (",".join(before), ",".join(after))
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
