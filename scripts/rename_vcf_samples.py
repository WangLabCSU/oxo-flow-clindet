#!/usr/bin/env python3
"""Rename VCF sample columns safely, touching only the #CHROM header line.

A global sed over a VCF rewrites INFO/FORMAT annotation strings that merely
contain a sample-name word. This helper parses the header, maps exact sample
columns, validates the mapping, and copies every metadata/record line
byte-for-byte. Output is published atomically; any failure leaves no stale
output at the destination.

Usage:
  python3 scripts/rename_vcf_samples.py --input in.vcf --output out.vcf \
      --rename TUMOR=mini_T --rename NORMAL=mini_NC
"""
import argparse
import os
import sys
import tempfile


def parse_renames(items):
    mapping = {}
    for item in items:
        if "=" not in item:
            raise ValueError("--rename expects OLD=NEW, got %r" % item)
        old, new = item.split("=", 1)
        if not old or not new:
            raise ValueError("--rename OLD and NEW must be non-empty: %r" % item)
        if any(ch in new for ch in "\t\r\n "):
            raise ValueError("invalid replacement sample name %r" % new)
        if old in mapping:
            raise ValueError("duplicate --rename for old sample %r" % old)
        mapping[old] = new
    if not mapping:
        raise ValueError("at least one --rename OLD=NEW is required")
    if len(set(mapping.values())) != len(mapping):
        raise ValueError("rename targets must be unique: %s" % mapping)
    return mapping


def rename_vcf(input_path, output_path, mapping):
    with open(input_path, "rb") as fh:
        raw = fh.read()
    lines = raw.splitlines(keepends=True)
    chrom_idx = None
    for i, line in enumerate(lines):
        if line.startswith(b"#CHROM"):
            if chrom_idx is not None:
                raise ValueError("multiple #CHROM header lines in %s" % input_path)
            chrom_idx = i
            break
    if chrom_idx is None:
        raise ValueError("no #CHROM header line in %s" % input_path)

    line = lines[chrom_idx]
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
    for old, new in mapping.items():
        matches = [i for i, name in enumerate(new_names) if name == old]
        if len(matches) != 1:
            raise ValueError(
                "expected exactly one sample column %r in %s, found %s (header: %s)"
                % (old, input_path, matches, names)
            )
        new_names[matches[0]] = new
    if len(set(new_names)) != len(new_names):
        raise ValueError("sample renaming creates duplicate columns: %s" % new_names)
    fields[9:] = [n.encode("utf-8") for n in new_names]
    lines[chrom_idx] = b"\t".join(fields) + ending

    out_dir = os.path.dirname(os.path.abspath(output_path)) or "."
    os.makedirs(out_dir, exist_ok=True)
    # Remove any stale destination first: a later failure must not leave an
    # old "successful" VCF behind on rerun.
    try:
        if os.path.lexists(output_path):
            os.unlink(output_path)
    except OSError:
        pass
    fd, tmp_path = tempfile.mkstemp(
        prefix="." + os.path.basename(output_path) + ".",
        suffix=".tmp",
        dir=out_dir,
    )
    try:
        with os.fdopen(fd, "wb") as out:
            out.writelines(lines)
            out.flush()
            os.fsync(out.fileno())
        if os.path.getsize(tmp_path) == 0:
            raise ValueError("renamed VCF is empty")
        os.replace(tmp_path, output_path)
    finally:
        if os.path.exists(tmp_path):
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
    return names, new_names


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--rename", action="append", default=[])
    args = parser.parse_args(argv)
    try:
        mapping = parse_renames(args.rename)
        before, after = rename_vcf(args.input, args.output, mapping)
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
