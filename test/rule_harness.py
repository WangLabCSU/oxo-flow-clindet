#!/usr/bin/env python3
"""Small renderer/executor for oxo-flow rule shells in offline tests.

Substitutes the config/pair/input/output placeholders the workflow templates
use, runs the resulting shell under bash with a caller-supplied stub PATH,
and returns the completed process. Keeping this in one place lets audit tests
exercise the real rule shells (including failure injection and stale-output
reruns) without installing heavy bioinformatics environments.
"""
import hashlib
import inspect
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import check_static

ROOT = Path(__file__).resolve().parent.parent
TEST_DIR = Path(__file__).resolve().parent

# Rendered shell text -> rule name(s). A rule is recorded as executed only
# when the exact rendered shell is actually passed to run_shell()/popen_shell();
# rendering alone (static assertions on rendered text) never marks it.
_RENDERED_RULES = {}


def _shell_key(shell):
    return hashlib.sha256(shell.encode("utf-8")).hexdigest()


def _register_rendered(shell, name):
    _RENDERED_RULES.setdefault(_shell_key(shell), set()).add(name)


def _caller_test():
    """Find the unittest method on the stack (for trace provenance)."""
    frame = inspect.currentframe()
    try:
        while frame is not None:
            fname = os.path.abspath(frame.f_code.co_filename)
            base = os.path.basename(fname)
            if (os.path.dirname(fname) == str(TEST_DIR) and
                    base.startswith("test_") and base.endswith(".py")):
                func = frame.f_code.co_name
                if func.startswith("test_"):
                    return base, func
            frame = frame.f_back
    finally:
        del frame
    return "-", "-"


def record_shell_execution(shell, extra_env=None):
    """Append executed rendered rules to $CLINDET_EXEC_LOG (if set)."""
    names = _RENDERED_RULES.get(_shell_key(shell))
    if not names:
        return
    log = None
    if extra_env and extra_env.get("CLINDET_EXEC_LOG") is not None:
        log = str(extra_env["CLINDET_EXEC_LOG"])
    if log is None:
        log = os.environ.get("CLINDET_EXEC_LOG")
    if not log:
        return
    suite, test = _caller_test()
    with open(log, "a", encoding="utf-8") as fh:
        for name in sorted(names):
            fh.write("%s\t%s\t%s\n" % (name, suite, test))


def rule_map():
    return check_static.parse_rules()


def _replace_scalar(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (list, tuple)):
        return " ".join(str(v) for v in value)
    return str(value)


def render_rule(rules, name, config=None, pair_id="mini", inputs=None,
                outputs=None, wildcards=None):
    """Render a rule shell; returns (shell_text, config_used)."""
    if name not in rules:
        raise KeyError("unknown rule: %s" % name)
    cfg = {
        "run_type": "wes",
        "output_dir": "OUTPUT_DIR",
        "genome_version": "hg38_chr21",
        "reference": str(ROOT / "test/fixtures/refs/sequence/Homo_sapiens_assembly38_chr21.fasta"),
        "reference_dict": str(ROOT / "test/fixtures/refs/sequence/Homo_sapiens_assembly38_chr21.dict"),
        "target_bed": str(ROOT / "test/fixtures/bed/exome_target_hg38_chr21.bed"),
        "cnv_fixture_fallback": False,
        "pon": "",
        "wes_pon": "",
        "wgs_pon": "",
        "exomedepth_use_target_bed": True,
        "ascat_gender": "XX",
        "ascat_chroms": "21",
        "ascat_loci_prefix": str(ROOT / "test/fixtures/cnv/ascat_loci") + "/",
        "ascat_alleles_prefix": str(ROOT / "test/fixtures/cnv/ascat_alleles") + "/",
        "ascat_gc_file": str(ROOT / "test/fixtures/cnv/ascat_gc.txt"),
        "ascat_rt_file": "",
        "exomedepth_bed": str(ROOT / "test/fixtures/cnv/exomedepth_regions.bed"),
        "trust4_dir": "TRUST4_DIR",
        "trust4_f": "TRUST4_F",
        "trust4_ref": "TRUST4_REF",
        "rna_gtf": str(ROOT / "test/fixtures/refs/annotations/mini_chr21.gtf"),
        "rna_fastq_r1": "R1.fq.gz",
        "rna_fastq_r2": "R2.fq.gz",
        "tumor_fastq_r1": "T_R1.fq.gz",
        "tumor_fastq_r2": "T_R2.fq.gz",
        "normal_fastq_r1": "NC_R1.fq.gz",
        "normal_fastq_r2": "NC_R2.fq.gz",
        "threads": 2,
        "effective_threads": 2,
        "effective_memory_mb": 1000,
    }
    if config:
        cfg.update(config)
    if inputs is None:
        inputs = {}
    if outputs is None:
        outputs = {}
    wild = {"genome_version": cfg["genome_version"], "control": "NC",
            "pair_id": pair_id, "experiment": "T",
            "tumor_r1": "T_R1.fq.gz", "tumor_r2": "T_R2.fq.gz",
            "normal_r1": "NC_R1.fq.gz", "normal_r2": "NC_R2.fq.gz",
            "rna_r1": "R1.fq.gz", "rna_r2": "R2.fq.gz"}
    if wildcards:
        wild.update(wildcards)

    def resolve_input(key):
        if key not in inputs:
            raise KeyError("input %r not supplied for rule %s" % (key, name))
        return inputs[key]

    def resolve_output(key):
        if isinstance(outputs, (list, tuple)):
            return outputs[int(key)]
        return outputs[key]

    shell = rules[name]["shell"]

    def repl(match):
        key = match.group(0)
        if key in ("{threads}", "{effective_threads}"):
            return str(cfg.get("effective_threads", cfg["threads"]))
        if key == "{effective_memory_mb}":
            return str(cfg["effective_memory_mb"])
        if key == "{pair_id}":
            return pair_id
        if key == "{input}":
            vals = inputs.values() if isinstance(inputs, dict) else inputs
            return " ".join(str(v) for v in vals)
        m = re.match(r"^\{config\.([A-Za-z0-9_]+)\}$", key)
        if m:
            if m.group(1) not in cfg:
                raise KeyError("config %r not supplied for rule %s" % (m.group(1), name))
            return _replace_scalar(cfg[m.group(1)])
        m = re.match(r"^\{wildcard\.([A-Za-z0-9_]+)\}$", key)
        if m:
            return str(wild[m.group(1)])
        m = re.match(r"^\{([A-Za-z0-9_]+)\}$", key)
        if m and m.group(1) in wild:
            return str(wild[m.group(1)])
        m = re.match(r"^\{input\.([A-Za-z0-9_]+)\}$", key)
        if m:
            return str(resolve_input(m.group(1)))
        m = re.match(r"^\{input\[(\d+)\]\}$", key)
        if m:
            return str(resolve_input(int(m.group(1))))
        m = re.match(r"^\{output\.([A-Za-z0-9_]+)\}$", key)
        if m:
            return str(resolve_output(m.group(1)))
        m = re.match(r"^\{output\[(\d+)\]\}$", key)
        if m:
            return str(resolve_output(int(m.group(1))))
        return key

    rendered = re.sub(r"(?<!\$)\{[A-Za-z0-9_.\[\]]+\}", repl, shell)
    # The engine parses rule shells as TOML long strings, where \\t/\\n in
    # the source become \t/\n before bash sees them. Mirror that here.
    rendered = rendered.replace("\\\\", "\\")
    # output_dir often appears as a literal prefix in derived paths
    rendered = rendered.replace("OUTPUT_DIR", str(cfg["output_dir"]))
    leftover = re.findall(r"(?<!\$)\{[A-Za-z0-9_.\[\]]+\}", rendered)
    if leftover:
        raise AssertionError("unresolved placeholders for %s: %r" % (name, leftover))
    _register_rendered(rendered, name)
    return rendered, cfg


def write_stub(stub_bin, name, body):
    path = Path(stub_bin) / name
    path.write_text(body)
    path.chmod(0o755)
    return path


def base_env(stub_bin=None, extra=None):
    env = os.environ.copy()
    if stub_bin is not None:
        # Rule shells call `python3`; route it to the interpreter running the
        # tests (which has pysam etc.) unless a test supplied its own stub.
        py3 = Path(stub_bin) / "python3"
        if not py3.exists():
            py3.write_text(
                "#!/usr/bin/env bash\nexec %s \"$@\"\n" % shlex.quote(sys.executable)
            )
            py3.chmod(0o755)
        env["PATH"] = str(stub_bin) + os.pathsep + env.get("PATH", "")
        tmp = Path(stub_bin).parent / "tmp"
        tmp.mkdir(parents=True, exist_ok=True)
        env["TMPDIR"] = str(tmp)
    if extra:
        env.update({k: str(v) for k, v in extra.items()})
    return env


def run_shell(shell, cwd, stub_bin=None, extra_env=None, timeout=120):
    record_shell_execution(shell, extra_env)
    return subprocess.run(
        ["bash", "-c", shell],
        cwd=str(cwd),
        env=base_env(stub_bin, extra_env),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
        timeout=timeout,
    )


def popen_shell(shell, cwd, stub_bin=None, extra_env=None):
    """Async variant of run_shell for concurrency tests; records execution."""
    record_shell_execution(shell, extra_env)
    return subprocess.Popen(
        ["bash", "-c", shell],
        cwd=str(cwd),
        env=base_env(stub_bin, extra_env),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
