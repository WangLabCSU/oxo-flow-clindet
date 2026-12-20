#!/usr/bin/env python3
"""Mutation tests for test/env_pin_check.py (offline exact-closure audit)."""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "test"))
import env_pin_check  # noqa: E402


class EnvPinMutationTests(unittest.TestCase):
    def setUp(self):
        self.snapshot = env_pin_check.snapshot_environments()
        self.multiqc = (ROOT / "envs/multiqc.yaml").read_text()
        self.multiqc_pins = self.snapshot["multiqc"]

    def errors_for(self, rel, text, expected):
        return env_pin_check.check_env_text(rel, text, expected)

    def test_baseline_envs_pass(self):
        self.assertEqual(env_pin_check.check_envs(), [])

    def test_old_unpinned_multiqc_fails(self):
        text = self.multiqc.replace(
            next(line for line in self.multiqc.splitlines()
                 if "::multiqc=" in line),
            "  - bioconda::multiqc")
        errs = self.errors_for("envs/multiqc.yaml", text, self.multiqc_pins)
        self.assertTrue(any("not an exact" in e for e in errs), errs)
        self.assertTrue(any("missing" in e and "closure pin" in e for e in errs), errs)

    def test_old_range_and_unpinned_rsem_fail(self):
        text = (ROOT / "envs/rsem.yaml").read_text()
        text = text.replace(
            next(line for line in text.splitlines() if "::rsem=" in line),
            "  - rsem>=1.3.3")
        text = text.replace(
            next(line for line in text.splitlines() if "::kallisto=" in line),
            "  - kallisto")
        errs = self.errors_for("envs/rsem.yaml", text, self.snapshot["rsem"])
        self.assertTrue(any("rsem" in e and "not an exact" in e for e in errs), errs)
        self.assertTrue(any("kallisto" in e and "not an exact" in e for e in errs), errs)

    def test_version_without_build_fails(self):
        line = next(l for l in self.multiqc.splitlines() if "::multiqc=" in l)
        pkg = line.split("::", 1)[1].split("=", 1)[0]
        ver = line.split("=", 1)[1].split("=", 1)[0]
        text = self.multiqc.replace(line, "  - bioconda::%s=%s" % (pkg, ver))
        errs = self.errors_for("envs/multiqc.yaml", text, self.multiqc_pins)
        self.assertTrue(any("not an exact" in e for e in errs), errs)

    def test_old_strelka_unpinned_manta_tabix_fails(self):
        text = (ROOT / "envs/strelka.yaml").read_text()
        text = text.replace(
            next(line for line in text.splitlines() if "::manta=" in line), "  - manta")
        text = text.replace(
            next(line for line in text.splitlines() if "::tabix=" in line), "  - tabix")
        errs = self.errors_for("envs/strelka.yaml", text, self.snapshot["strelka"])
        self.assertTrue(any("manta" in e and "not an exact" in e for e in errs), errs)
        self.assertTrue(any("tabix" in e and "not an exact" in e for e in errs), errs)

    def test_direct_only_clindet_without_closure_fails(self):
        text = (ROOT / "envs/clindet.yaml").read_text()
        marker = "  # Full transitive closure (exact builds)"
        self.assertIn(marker, text)
        direct_only = text.split(marker)[0]
        errs = self.errors_for("envs/clindet.yaml", direct_only,
                               self.snapshot["clindet"])
        self.assertTrue(any("missing" in e and "closure pin" in e for e in errs), errs)

    def test_unknown_channel_and_duplicate_fail(self):
        first = next(l for l in self.multiqc.splitlines() if "::multiqc=" in l)
        text = self.multiqc.replace(first, first.replace("::", "::", 1).replace(
            "bioconda::", "defaults::", 1))
        errs = self.errors_for("envs/multiqc.yaml", text, self.multiqc_pins)
        self.assertTrue(any("unknown channel" in e for e in errs), errs)
        dup = self.multiqc.replace(first, first + "\n" + first, 1)
        errs = self.errors_for("envs/multiqc.yaml", dup, self.multiqc_pins)
        self.assertTrue(any("duplicate dependency" in e for e in errs), errs)


if __name__ == "__main__":
    unittest.main()
