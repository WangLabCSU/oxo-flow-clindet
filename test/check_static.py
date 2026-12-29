#!/usr/bin/env python3
"""Offline static assertions for the oxo-flow-clindet port (no engine needed).

Run directly (`python3 test/check_static.py`) or through test/run.sh.
Python >= 3.6 compatible (the host's system python3 is 3.6).
"""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent.parent
ERRORS = []

# Rules that invoke config-only Manta/Strelka workflows (refuse an existing
# runDir containing runWorkflow.py; all must clear their own tool dir first).
CONFIG_DIR_RULES = {
    "call_config_strelka",
    "call_strelka_manta_germline",
    "call_strelka_somatic_manta",
    "call_config_strelka_wgs",
    "call_strelka_manta_wgs",
    "call_strelka_somatic_manta_wgs",
    "unpaired_call_config_strelka",
    "unpaired_call_strelka_manta",
    "unpaired_call_config_strelka_rna",
    "unpaired_call_strelka_manta_rna",
}
CONFIG_TOOLS = (
    "configManta.py",
    "configureStrelkaGermlineWorkflow.py",
    "configureStrelkaSomaticWorkflow.py",
)
# Refuses only whole '..' path components (leading/middle/trailing, POSIX case
# globs match '/' too), never '..' as a substring such as run..1 or a..b.
RUN_DIR_DOTDOT_COMPONENT_GUARD = \
    'case "$RUN_DIR" in ..|../*|*/..|*/../*)'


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


def rule_output_text(block):
    """Return the rule's `output = ...` assignment (multiline list/dict or
    single line), used to find rules that declare real log outputs."""
    lines = block.splitlines()
    for idx, line in enumerate(lines):
        if not re.match(r"^output\s*=", line):
            continue
        out = [line]
        if line.count("[") + line.count("{") <= line.count("]") + line.count("}"):
            return "\n".join(out)
        for nxt in lines[idx + 1:]:
            out.append(nxt)
            if nxt and not nxt[0].isspace():
                break
        return "\n".join(out)
    return ""


def strip_quotes_and_comments(shell):
    lines = [l for l in shell.splitlines() if not l.lstrip().startswith("#")]
    s = "\n".join(lines)
    s = re.sub(r"'[^']*'", "", s)
    s = re.sub(r'"[^"]*"', "", s)
    return s


CONFIG_STUB = r'''#!/usr/bin/env bash
set -euo pipefail
run_dir=""
prev=""
for arg in "$@"; do
  if [ "$prev" = "--runDir" ]; then run_dir="$arg"; fi
  prev="$arg"
done
if [ -z "$run_dir" ]; then echo "missing --runDir" >&2; exit 2; fi
if [ -e "$run_dir/runWorkflow.py" ]; then
  echo "error: Run directory already contains workflow script file '$run_dir/runWorkflow.py'. Each analysis must be configured in a separate directory." >&2
  exit 2
fi
mkdir -p "$run_dir"
printf '%s\n' '#!/usr/bin/env bash' 'echo "stub runWorkflow ok"' 'exit 0' > "$run_dir/runWorkflow.py"
chmod +x "$run_dir/runWorkflow.py"
printf '%s\n' "$(basename "$0")" > "$run_dir/configured"
echo "stub $(basename "$0") configured"
'''


def render_config_shell(shell, tmpdir, output_dir, pair_id):
    inputs_dir = tmpdir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir = tmpdir / "outputs"
    outputs_dir.mkdir(parents=True, exist_ok=True)

    def input_path(key):
        p = inputs_dir / (key + ".bin")
        if not p.exists():
            p.write_text("dummy\n")
        if key == "bed":
            gz = Path(str(p) + ".gz")
            tbi = Path(str(p) + ".gz.tbi")
            gz.write_text("dummy\n")
            tbi.write_text("dummy\n")
            os.utime(str(gz), (1000000000, 1000000000))
            os.utime(str(tbi), (1000000100, 1000000100))
        return str(p)

    mapping = {
        "{config.output_dir}": str(output_dir),
        "{config.genome_version}": "hg38_chr21",
        "{pair_id}": pair_id,
        "{effective_threads}": "2",
    }

    def repl(m):
        key = m.group(0)
        if key in mapping:
            return mapping[key]
        mi = re.match(r"^\{input\.([A-Za-z0-9_]+)\}$", key)
        if mi:
            return input_path(mi.group(1))
        mo = re.match(r"^\{output\[(\d+)\]\}$", key)
        if mo:
            return str(outputs_dir / ("out" + mo.group(1)))
        return key

    rendered = re.sub(r"\{[A-Za-z0-9_.\[\]]+\}", repl, shell)
    leftover = re.findall(r"\{[A-Za-z0-9_.\[\]]+\}", rendered)
    if leftover:
        raise AssertionError("unresolved placeholders: %r" % leftover)
    return rendered


def check_config_dir_cleanup_mock(rules):
    """Behavioral mock: pre-existing runDir/runWorkflow.py is cleared before
    configManta.py / configureStrelka*Workflow.py, and runWorkflow regenerates."""
    for name in sorted(CONFIG_DIR_RULES):
        r = rules.get(name)
        if not r:
            continue
        tmp = Path(tempfile.mkdtemp(prefix="clindet-cfgdir-"))
        try:
            work = tmp / "work"
            work.mkdir()
            out_dir = tmp / "out"
            out_dir.mkdir()
            rendered = render_config_shell(r["shell"], tmp, out_dir, "mini")
            m = re.search(r'(?m)^RUN_DIR="([^"]+)"$', rendered)
            if not m:
                check(False, "%s: mock could not locate guarded RUN_DIR" % name)
                continue
            run_dir = Path(m.group(1))
            run_dir.mkdir(parents=True, exist_ok=True)
            (run_dir / "runWorkflow.py").write_text("stale workflow\n")
            (run_dir / "stale.marker").write_text("stale\n")

            stub_bin = tmp / "stub_bin"
            stub_bin.mkdir()
            for tool in CONFIG_TOOLS:
                p = stub_bin / tool
                p.write_text(CONFIG_STUB)
                p.chmod(0o755)
            env = os.environ.copy()
            env["PATH"] = str(stub_bin) + ":" + env.get("PATH", "")
            proc = subprocess.run(
                ["bash", "-c", rendered], cwd=str(work), env=env,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                universal_newlines=True,
            )
            check(proc.returncode == 0,
                  "%s: stale-runDir mock failed (rc=%d): %s" % (
                      name, proc.returncode, proc.stderr.strip()[-400:]))
            check(not (run_dir / "stale.marker").exists(),
                  "%s: mock stale runDir was not cleared" % name)
            check((run_dir / "configured").exists(),
                  "%s: mock config tool was not invoked" % name)
            check((run_dir / "runWorkflow.py").exists(),
                  "%s: mock runWorkflow.py was not regenerated" % name)
            log_files = sorted((tmp / "outputs").glob("out*"))
            check(len(log_files) == 1,
                  "%s: expected the declared log output only, got %r" % (
                      name, [str(p) for p in log_files]))
            if log_files:
                log_text = log_files[0].read_text()
                check(log_text.strip() != "",
                      "%s: declared tool log is empty" % name)
                check("stub runWorkflow ok" in log_text,
                      "%s: declared log lacks runWorkflow diagnostics" % name)
        finally:
            shutil.rmtree(str(tmp), ignore_errors=True)


# Rules intentionally without an environment block: output aggregators,
# CM_cnv (touch only) and the two site-provided sansa wrapper rules.
NO_ENV_ALLOWED = {
    "all", "all_vcf", "all_cnv", "all_cnv_unpaired", "all_sv", "all_unpaired",
    "all_unpaired_maf", "CM_cnv", "SV_sansa_anno_svaba", "SV_sansa_annodelly",
}


def check_spec_ref(rel, lineno, key, spec):
    """Every environment spec reference must stay inside the repo and exist
    (venv is a runtime-created directory, so only reject escape / file-like
    missing paths for it)."""
    p = ROOT / spec
    try:
        resolved = p.resolve()
        root_res = ROOT.resolve()
    except OSError:
        resolved = p
        root_res = ROOT.resolve()
    inside = str(resolved).startswith(str(root_res) + os.sep)
    if key == "venv":
        if p.exists():
            ok = inside and p.is_dir()
        elif spec.endswith("/") or "." not in Path(spec).name:
            ok = inside
        else:
            ok = False
    else:
        ok = inside and p.is_file()
    check(ok, "%s:%d %s spec %r is missing or outside the repository" % (
        rel, lineno, key, spec))


def check_no_container_directives():
    """Every rule must use a repo-local conda/pixi env: no docker/singularity
    directive may remain in any *.oxoflow file (table form, inline table, or
    environment.docker-style key)."""
    container_re = re.compile(
        r'(?i)(?:^\s*|[{,]\s*|\benvironment\.)["\']?'
        r'(docker|singularity)["\']?\s*='
    )
    line_env_re = re.compile(
        r'^\s*(conda|mamba|pixi|venv|venv_requirements)\s*=\s*([\'"])(.*?)\2'
    )
    dotted_env_re = re.compile(
        r'^\s*environment\.(conda|mamba|pixi|venv|venv_requirements)\s*=\s*([\'"])(.*?)\2'
    )
    inline_env_re = re.compile(
        r'(?:^|,)\s*(conda|mamba|pixi|venv|venv_requirements)\s*=\s*([\'"])(.*?)\2'
    )
    inline_table_re = re.compile(r'(?s)\benvironment\s*=\s*\{([^}]*)\}')
    for path in sorted(ROOT.rglob("*.oxoflow")):
        rel = str(path.relative_to(ROOT))
        text = path.read_text()
        for lineno, raw in enumerate(text.splitlines(), 1):
            stripped = raw.strip()
            if not stripped or stripped.startswith("#"):
                continue
            m = container_re.search(raw)
            if m:
                check(False, "%s:%d declares a %s environment directive; "
                             "convert it to a repo-local conda/pixi spec" % (
                                 rel, lineno, m.group(1).lower()))
            for rx in (line_env_re, dotted_env_re):
                em = rx.match(raw)
                if em:
                    check_spec_ref(rel, lineno, em.group(1), em.group(3))
        for tm in inline_table_re.finditer(text):
            lineno = text.count("\n", 0, tm.start()) + 1
            for em in inline_env_re.finditer(tm.group(1)):
                check_spec_ref(rel, lineno, em.group(1), em.group(3))
        # Non-aggregator/computational rules must declare an env backend.
        blocks = re.split(r'(?m)^\[\[rules\]\]\s*\n', text)[1:]
        for block in blocks:
            nm = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            if not nm:
                continue
            name = nm.group(1)
            if name in NO_ENV_ALLOWED:
                continue
            has_env = bool(
                re.search(r'(?m)^\[rules\.environment\]\s*$', block)
                or re.search(r'(?m)^\s*environment\s*=\s*\{', block)
                or re.search(r'(?m)^\s*environment\.(conda|mamba|pixi|venv)\s*=', block)
            )
            has_backend = bool(
                re.search(r'\b(conda|mamba|pixi|venv)\s*=\s*["\']', block)
            )
            check(has_env and has_backend,
                  "%s: rule %s has no conda/pixi environment" % (rel, name))


def audit_guard_errors(rules, files=None, main_text=None):
    """Static guards for the audit fixes; returned as a list so tests
    can mutate rule dictionaries/files and prove each guard catches regressions.

    `files` optionally maps repo-relative paths to replacement contents, and
    `main_text` optionally replaces main.oxoflow, for mutation tests."""
    errs = []
    files = files or {}

    def need(cond, msg):
        if not cond:
            errs.append(msg)

    def text_of(rel):
        if rel in files:
            return files[rel]
        return (ROOT / rel).read_text()

    staged_ref = "{config.output_dir}/{config.genome_version}/results/ref/reference/reference.fa"
    staged_fai = staged_ref + ".fai"
    staged_gz = "{config.output_dir}/{config.genome_version}/results/ref/target_bed/target.bed.gz"
    staged_tbi = staged_gz + ".tbi"

    for name, r in rules.items():
        sh = r["shell"]
        block = r["block"]
        need("bwa index {config.reference}" not in sh,
             "%s lazily runs bwa index on the input reference" % name)
        need("samtools faidx {config.reference}" not in sh,
             "%s lazily runs samtools faidx on the input reference" % name)
        if name != "reference_index":
            need("{config.reference}" not in block,
                 "%s references input config.reference instead of staged reference" % name)
        need(not re.search(r"bgzip\s+-kc\s+\{input\.bed\}", sh),
             "%s rewrites the shared target BED index inline" % name)
        need(not re.search(r"sed\s+-i[^\n]*(TUMOR|NORMAL)", sh),
             "%s uses a global sed sample rename" % name)
        if "--callRegions" in sh:
            need("regions_gz" in block and staged_gz in block and "regions_tbi" in block,
                 "%s must consume staged target_bed_index inputs" % name)
            need("bgzip" not in sh and "tabix" not in sh and "rm -f {input.bed}" not in sh,
                 "%s still writes/deletes the shared target BED index" % name)
    for name in ("CM_call", "CM_flag"):
        b = rules.get(name, {}).get("block", "")
        need(staged_fai in b and "ref_fai" in b,
             "%s must consume the staged reference .fai" % name)

    for name in ("reference_index", "reference_bwa_index", "target_bed_index", "known_sites_index", "STAR_index"):
        need(name in rules, "missing %s rule" % name)
    if "reference_index" in rules:
        b = rules["reference_index"]["block"]
        need(staged_ref in b and staged_fai in b and "reference.dict" in b,
             "reference_index must publish staged fasta/fai/dict under output_dir")
    for name in ("map_reads_tumor", "map_reads_normal", "map_reads_tumor_unpaired"):
        b = rules.get(name, {}).get("block", "")
        need(staged_ref in b and staged_fai in b and staged_ref + ".bwt" in b,
             "%s must consume the staged reference + bwa index" % name)
        sh = rules.get(name, {}).get("shell", "")
        need("-M -R" in sh and "-MR" not in sh,
             "%s must pass bwa -M and -R as separate flags" % name)

    # ---- real tool-log capture + fail-closed contract (all declared .log) -
    # Sweep every rule whose declared outputs contain a .log path (including
    # the RNA STAR_arriba_map log), not just the Manta/Strelka config rules.
    declared_log_rules = {
        name for name, r in rules.items()
        if re.search(r'\.log["\']', rule_output_text(r["block"]))
    }
    expected_log_rules = CONFIG_DIR_RULES | {"CM_call", "STAR_arriba_map"}
    for name in sorted(declared_log_rules - expected_log_rules):
        need(False, "%s declares a .log output but is not covered by the "
                    "real-tool-log guard" % name)
    for name in sorted(declared_log_rules):
        r = rules.get(name)
        if not r:
            continue
        sh = r["shell"]
        need("touch {output" not in sh,
             "%s still creates a placeholder tool log output" % name)
        need(re.search(r'(?m)^\s*touch\s+', sh) is None,
             "%s must not touch its log output (must publish real tool output)" % name)
        need(re.search(r"LOG=\{output(?:\[[0-9]+\]|\.[A-Za-z0-9_]+)\}", sh) is not None
             and 'rm -f "$LOG"' in sh
             and re.search(r'>"\$LOG(?:_TMP)?" 2>&1', sh) is not None
             and re.search(r'\[\s*-s\s+"\$LOG(?:_TMP)?"\s*\]', sh) is not None,
             "%s must capture real tool output into the declared log and validate non-empty" % name)
        need(re.search(r"\|\|\s*(?:true|:)(?=\s|;|$)", sh) is None,
             "%s must not mask tool failures with || true" % name)
        log_index = re.search(r"LOG=\{output\[(\d+)\]\}", sh)
        if log_index:
            out_text = rule_output_text(r["block"])
            paths = re.findall(r'"([^"]+)"', out_text)
            idx = int(log_index.group(1))
            need(idx < len(paths) and paths[idx].endswith(".log"),
                 "%s LOG={output[%d]} does not point at its declared .log output" % (
                     name, idx))
    star_stamp_block = rules.get("STAR_arriba_map", {}).get("block", "")
    need(re.search(r'stamp\s*=\s*"[^"]*_star\.log"', star_stamp_block) is not None,
         "STAR_arriba_map stamp output must remain its _star.log file")
    # All-rules sweep: creating an output via touch is only allowed for
    # upstream aggregator .done sentinels and CM_cnv's empty CNV BEDs.
    touch_allowed = {"all", "all_vcf", "all_cnv", "all_cnv_unpaired", "all_sv",
                     "all_unpaired", "all_unpaired_maf", "CM_cnv"}
    for name, r in rules.items():
        if re.search(r"(?m)^\s*touch\s+\{output", r["shell"]):
            need(name in touch_allowed,
                 "%s creates an empty placeholder output via touch" % name)
    for name in sorted(CONFIG_DIR_RULES):
        r = rules.get(name)
        if not r:
            continue
        sh = r["shell"]
        fail = re.search(
            r'(?m)^if ! \{ (?P<cmd>[^\n]+) \} >"\$LOG" 2>&1; then\n'
            r'\s+cat "\$LOG" >&2\n'
            r'\s+rm -f "\$LOG"\n'
            r'\s+exit 1\n'
            r'fi$', sh)
        need(fail is not None,
             "%s must wrap config+runWorkflow in a fail-closed "
             "if ! { ... } >\"$LOG\" 2>&1 block" % name)
        if fail is not None:
            cmd = fail.group("cmd").strip()
            need("||" not in cmd and " && " in cmd and "runWorkflow.py" in cmd,
                 "%s must chain config && runWorkflow without failure masking" % name)
            need(re.search(r'runWorkflow\.py[^\n;]*-g 4\s*;?$', cmd) is not None,
                 "%s fail-closed command must end at runWorkflow.py (no trailing "
                 "masked command)" % name)
        need(re.search(r'\[\s*-s\s+"\$LOG"\s*\]\s*\|\|\s*\{[^}\n]*exit 1[^}\n]*\}', sh)
             is not None,
             "%s must fail closed when the captured log is empty" % name)
        need(sh.count('rm -f "$LOG"') >= 3,
             "%s must clear stale/failed/empty logs" % name)

    # ---- guarded Manta/Strelka runDir cleanup (absolute output_dir safe) ----
    for name in sorted(CONFIG_DIR_RULES):
        r = rules.get(name)
        if not r:
            continue
        shell = r["shell"]
        need(shell.startswith("set -euo pipefail"),
             "%s lacks set -euo pipefail" % name)
        run = re.search(r'(?m)^RUN_DIR="([^"]+)"$', shell)
        rd = re.search(r"--runDir (\S+)", shell)
        rm = re.search(r'(?m)^rm -rf -- "\$RUN_DIR"$', shell)
        need(run is not None,
             "%s lacks quoted RUN_DIR cleanup variable" % name)
        need(rm is not None,
             '%s must clear its runDir via guarded rm -rf -- "$RUN_DIR"' % name)
        need(re.search(r"rm -rf\s+\{config\.output_dir\}", shell) is None,
             "%s uses an unguarded literal rm -rf on output_dir" % name)
        need('case "$RUN_DIR" in */results/' in shell,
             "%s RUN_DIR is not restricted to the results tree" % name)
        need(RUN_DIR_DOTDOT_COMPONENT_GUARD in shell,
             "%s RUN_DIR guard does not reject '..' path components" % name)
        need('case "$RUN_DIR" in *..*)' not in shell,
             "%s RUN_DIR guard must not use the over-broad *..* substring "
             "match (it rejects legitimate '..'-substring paths)" % name)
        need(rd is not None, "%s lacks --runDir" % name)
        if run and rd:
            need(run.group(1) == rd.group(1),
                 "%s removes %r but configures --runDir %r" % (
                     name, run.group(1), rd.group(1)))
            need(run.group(1).startswith("{config.output_dir}/") and
                 "{pair_id}" in run.group(1),
                 "%s runDir operand is not pair-scoped under output_dir: %r" % (
                     name, run.group(1)))
            placeholders = set(re.findall(
                r"\{(config\.[a-z_]+|pair_id)\}", run.group(1)))
            need(placeholders <= {"config.output_dir", "config.genome_version", "pair_id"},
                 "%s runDir operand uses unexpected placeholders: %s" % (
                     name, sorted(placeholders)))
            tool_pos = min([shell.find(t) for t in CONFIG_TOOLS if t in shell] or [-1])
            rm_pos = shell.find('rm -rf -- "$RUN_DIR"')
            need(tool_pos > 0 and 0 <= rm_pos < tool_pos,
                 "%s must clear the stale runDir before invoking the config tool" % name)
            need(run.group(1) + "/runWorkflow.py" in shell,
                 "%s does not run runWorkflow.py from the cleaned runDir" % name)
    cm_sh = rules.get("CM_call", {}).get("shell", "")
    cm_fail = re.search(
        r'(?m)^if ! caveman\.pl (?P<cmd>[^\n]+) >"\$LOG" 2>&1; then\n'
        r'\s+cat "\$LOG" >&2\n'
        r'\s+rm -f "\$LOG"\n'
        r'\s+exit 1\n'
        r'fi$', cm_sh)
    need(cm_fail is not None,
         "CM_call must wrap caveman.pl in a fail-closed if ! ... >\"$LOG\" "
         "2>&1 block")
    if cm_fail is not None:
        cm_cmd = cm_fail.group("cmd").strip()
        need("||" not in cm_cmd and ";" not in cm_cmd and
             cm_cmd.endswith("-no-flagging"),
             "CM_call fail-closed caveman.pl command must not be masked/trailed")
    need(re.search(r'\[\s*-s\s+"\$LOG"\s*\]\s*\|\|\s*\{[^}\n]*exit 1[^}\n]*\}', cm_sh)
         is not None,
         "CM_call must fail closed when the captured log is empty")
    star_sh = rules.get("STAR_arriba_map", {}).get("shell", "")
    need("LOG={output.stamp}" in star_sh,
         "STAR_arriba_map must bind LOG to its declared stamp log")
    need('SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/STAR_arriba_map.{pair_id}.XXXXXX") || exit 1'
         in star_sh,
         "STAR_arriba_map must capture logs in a per-pair scratch dir")
    need('LOG_TMP="$SCRATCH/star_arriba_map.log"' in star_sh,
         "STAR_arriba_map must redirect tool output into a scratch log")
    need('trap \'rm -rf "$SCRATCH"' in star_sh and "EXIT" in star_sh,
         "STAR_arriba_map must clean its scratch dir on exit")
    star_chain = re.search(
        r'(?s)if ! \{(?P<chain>.*?)\} >"\$LOG_TMP" 2>&1; then', star_sh)
    need(star_chain is not None,
         "STAR_arriba_map must run its tools in a fail-closed redirected block")
    if star_chain is not None:
        chain = star_chain.group("chain")
        need("STAR --genomeDir" in chain and "samtools sort" in chain and
             "samtools index" in chain and "Aligned.out.bam" in chain and
             "Unmapped.out.mate1" in chain and "Unmapped.out.mate2" in chain and
             "||" not in chain and "&&" in chain,
             "STAR_arriba_map must chain STAR + samtools sort/index validation "
             "without failure masking")
    need(re.search(
        r'(?s)if ! \{.*?\} >"\$LOG_TMP" 2>&1; then\n'
        r'\s+if \[ -s "\$LOG_TMP" \]; then cat "\$LOG_TMP" >&2; fi\n'
        r'\s+rm -f [^\n]+\n'
        r'\s+rm -f "\$LOG"\n'
        r'\s+exit 1\nfi', star_sh) is not None,
        "STAR_arriba_map must print captured diagnostics, clean outputs and "
        "exit nonzero on failure")
    need('[ -s "$LOG_TMP" ] ||' in star_sh and
         re.search(r'\[ -s "\$LOG_TMP" \].*exit 1', star_sh) is not None,
         "STAR_arriba_map must fail closed when the captured log is empty")
    need('PUB_TMP=$(mktemp "$OUT_DIR/.{pair_id}_star.log.XXXXXX")' in star_sh and
         'cp "$LOG_TMP" "$PUB_TMP"' in star_sh and
         'mv -f "$PUB_TMP" "$LOG"' in star_sh,
         "STAR_arriba_map must atomically publish the non-empty captured log")
    need(re.search(r'\[ -s "\$LOG" \].*exit 1', star_sh) is not None,
         "STAR_arriba_map must validate the published log is non-empty")
    vn = rules.get("vcf_norm_vardict", {})
    need(staged_fai in vn.get("block", "") and "samtools faidx" not in vn.get("shell", ""),
         "vcf_norm_vardict must read staged .fai without lazy faidx")
    if "target_bed_index" in rules:
        b = rules["target_bed_index"]["block"]
        need(staged_gz in b and staged_tbi in b,
             "target_bed_index must publish staged gz/tbi under output_dir")
    known_prefix = "{config.output_dir}/{config.genome_version}/results/ref/known_sites/"
    known_idx_block = rules.get("known_sites_index", {}).get("block", "")
    need("{config.known_sites1}" in known_idx_block and
         "{config.known_sites2}" in known_idx_block,
         "known_sites_index inputs must come from config.known_sites1/2")
    # Symlink/realpath rules must validate inputs themselves: GNU realpath
    # resolves a missing final component and ln then succeeds with a dangling
    # link, so an unguarded shell can exit 0 without publishing a usable file.
    symlink_inputs = {
        "reference_index": ("{input.ref}", "{input.dict}"),
        "known_sites_index": ("{input.known_1}", "{input.known_2}"),
        "recal_link_normal": ("{input.bam}", "{input.bai}"),
        "recal_link_tumor": ("{input.bam}", "{input.bai}"),
        "recal_link_tumor_unpaired": ("{input.bam}", "{input.bai}"),
        "link_bam": ("{input.bam}", "{input.bai}"),
    }
    symlink_outputs = {
        "reference_index": ("{output[0]}", "{output[1]}", "{output[2]}"),
        "known_sites_index": ("{output[0]}", "{output[1]}", "{output[2]}",
                              "{output[3]}"),
        "recal_link_normal": ("{output.bam}", "{output.bai}"),
        "recal_link_tumor": ("{output.bam}", "{output.bai}"),
        "recal_link_tumor_unpaired": ("{output.bam}", "{output.bai}"),
        "link_bam": ("{output.bam}", "{output.bai}"),
    }
    for name, placeholders in symlink_inputs.items():
        sh = rules.get(name, {}).get("shell", "")
        need("missing or empty input" in sh and
             all(("[ -s %s ]" % p) in sh for p in placeholders),
             "%s must fail closed on missing/empty inputs before realpath" % name)
        need(re.search(r'ln -sf?n? "\$\(realpath ', sh) is not None and
             re.search(r'ln -sf?n? \$\(realpath ', sh) is None,
             "%s must quote realpath paths when linking" % name)
        need(all(("[ -s %s ]" % o) in sh for o in symlink_outputs[name]),
             "%s must verify linked/staged outputs are non-empty (follow symlinks)" % name)
    for name in ("recalibrate_base_qualities_tumor",
                 "recalibrate_base_qualities_normal",
                 "recalibrate_base_qualities_tumor_unpaired"):
        b = rules.get(name, {}).get("block", "")
        need(known_prefix + "known_sites1.vcf.gz" in b and
             known_prefix + "known_sites2.vcf.gz" in b,
             "%s must consume staged known-sites" % name)
    for name, r in rules.items():
        need("IndexFeatureFile" not in r["shell"] and "IndexFeatureFile" not in r["block"],
             "%s lazily writes a known-sites index beside its input" % name)
    star_block = rules.get("STAR_1_pass", {}).get("block", "")
    star_shell = rules.get("STAR_1_pass", {}).get("shell", "")
    need("genomeGenerate" not in star_shell and "rm -rf {config.star_index}" not in star_shell,
         "STAR_1_pass must not rebuild the shared STAR index")
    need("STAR_index/.complete" in star_block,
         "STAR_1_pass must depend on the STAR_index completion marker")
    for name in ("STAR_arriba_map", "STAR_mut_map", "STAR_isofox_map"):
        b = rules.get(name, {}).get("block", "")
        need("STAR_index/.complete" in b,
             "%s must depend on STAR_index completion marker" % name)
    need("$1~/(chr)?[1-2XY]/" not in star_shell,
         "STAR_1_pass still drops novel junctions outside chr1/2/X/Y")
    need("$6==0 && $5>0 && $7>0" in star_shell,
         "STAR_1_pass SJ filter predicate changed")
    need("STAR_index" in rules and "genomeGenerate" in rules["STAR_index"]["shell"],
         "STAR_index rule must run genomeGenerate once")
    for name in ("merge_strelka_manta_wgs", "merge_strelka_somatic_manta",
                 "merge_strelka_somatic_manta_wgs"):
        sh = rules.get(name, {}).get("shell", "")
        need("rename_vcf_samples.py" in sh,
             "%s must use the header-only VCF sample rename helper" % name)
        if name == "merge_strelka_manta_wgs":
            need("--optional-rename TUMOR={pair_id}_T" in sh and
                 "--optional-rename NORMAL={pair_id}_NC" in sh,
                 "%s must map TUMOR/NORMAL when present" % name)
            need("--expect-sample {pair_id}_T" in sh and
                 "--expect-sample {pair_id}_NC" in sh,
                 "%s must expect the real WGS germline samples {pair_id}_T/_NC" % name)
        else:
            need("--rename TUMOR={pair_id}_T" in sh and
                 "--rename NORMAL={pair_id}_NC" in sh,
                 "%s must rename somatic TUMOR/NORMAL explicitly" % name)
    germ_wes = rules.get("merge_strelka_manta", {}).get("shell", "")
    need("rename_vcf_samples.py" in germ_wes,
         "merge_strelka_manta must use the header-only VCF sample rename helper")
    need("--optional-rename TUMOR={pair_id}_T" in germ_wes and
         "--optional-rename NORMAL={pair_id}_NC" in germ_wes,
         "merge_strelka_manta must optionally map TUMOR/NORMAL")
    need("--expect-sample {pair_id}_NC" in germ_wes,
         "merge_strelka_manta must expect the real WES germline sample {pair_id}_NC")
    for name in ("merge_paired_vcf", "merge_unpaired_vcf"):
        sh = rules.get(name, {}).get("shell", "")
        need("--param tumor_sample" in sh,
             "%s must pass explicit tumor_sample to merge_caller_vcfs.py" % name)
    need("--param normal_sample" in rules.get("merge_paired_vcf", {}).get("shell", ""),
         "merge_paired_vcf must pass explicit normal_sample")
    muse_shell = rules.get("muse_call", {}).get("shell", "")
    need(" -l " not in muse_shell,
         "muse_call passes -l, which MuSE 2.1.2 does not support")
    vn_muse = rules.get("vcf_norm_muse", {})
    need("bcftools view -T {input[2]}" in vn_muse.get("shell", "") and
         '"wes"' in vn_muse.get("shell", ""),
         "vcf_norm_muse must restrict WES records with bcftools view -T")
    if main_text is None:
        main_text = (ROOT / "main.oxoflow").read_text()
    need("cnv_fixture_fallback = false" in main_text,
         "cnv_fixture_fallback must default to false")
    need("ascat_gender" in main_text and "ascat_chroms" in main_text,
         "ASCAT gender/chroms must be explicit config")
    for name in ("CNA_ASCAT", "CNA_exomedepth", "sequenza_call"):
        sh = rules.get(name, {}).get("shell", "")
        need("fixture_fallback" in sh,
             "%s must pass explicit fixture_fallback to its R wrapper" % name)
    need("--param gender {config.ascat_gender}" in rules.get("CNA_ASCAT", {}).get("shell", ""),
         "CNA_ASCAT must pass validated ascat_gender")
    setup_shell = rules.get("TRUST4_setup", {}).get("shell", "")
    pair_block = rules.get("TRUST4_TBCR", {}).get("block", "")
    pair_shell = rules.get("TRUST4_TBCR", {}).get("shell", "")
    pin = "54967e39f73f393b0c4cab460d45f7133a15518e"
    need(pin in setup_shell, "TRUST4_setup must pin commit " + pin)
    need("git clone" not in pair_shell and "checkout --detach" not in pair_shell,
         "TRUST4_TBCR must not clone/checkout a shared directory at pair runtime")
    need("TRUST4.ready" in pair_block,
         "TRUST4_TBCR must depend on the one-time TRUST4_setup marker")
    for name, r in rules.items():
        if name == "TRUST4_setup":
            continue
        need("git clone" not in r["shell"],
             "%s contains git clone; TRUST4 setup must be a dedicated one-time rule" % name)

    # ---- audit-G1 fixes: optional RNA stage gates + per-pair reads --------
    rna_gates = {
        "cal_exp_RSEM": "config.rsem_index != ''",
        "RSEM_sort_genome": "config.rsem_index != ''",
        "arriba_draw": "config.rsem_index != ''",
        "kallisto": "config.kallisto_index != ''",
        "salmon": "config.salmon_index != ''",
        "STAR_isofox_map": "config.hmftools_ensembl_data_dir != ''",
        "isofox_call": "config.hmftools_ensembl_data_dir != ''",
        "TRUST4_setup": "config.trust4_enabled",
        "TRUST4_TBCR": "config.trust4_enabled",
    }
    for name, gate in rna_gates.items():
        b = rules.get(name, {}).get("block", "")
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        when_expr = wm.group(1) if wm else ""
        need(gate in when_expr,
             "%s must gate on non-empty optional config %s" % (name, gate))
    for name in ("TRUST4_setup", "TRUST4_TBCR"):
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"',
                       rules.get(name, {}).get("block", ""))
        we = wm.group(1) if wm else ""
        need("config.trust4_f != ''" in we and "config.trust4_ref != ''" in we,
             "%s must require non-empty trust4 references" % name)
    read_rules = {
        "fastp_tumor_sample": ("{tumor_r1}", "{tumor_r2}"),
        "fastp_normal_sample": ("{normal_r1}", "{normal_r2}"),
        "fastp_tumor_sample_unpaired": ("{tumor_r1}", "{tumor_r2}"),
    }
    for name, toks in read_rules.items():
        b = rules.get(name, {}).get("block", "")
        for tok in toks:
            need(tok in b, "%s must use per-pair reads token %s" % (name, tok))
    for name in ("fastp_trim", "STAR_1_pass", "STAR_arriba_map", "STAR_mut_map",
                 "cal_exp_RSEM", "kallisto", "salmon", "STAR_isofox_map"):
        b = rules.get(name, {}).get("block", "")
        need("{rna_r1}" in b and "{rna_r2}" in b,
             "%s must use per-pair rna_r1/rna_r2 reads" % name)
    for name, r in rules.items():
        need("{config.tumor_fastq_r1}" not in r["block"] and
             "{config.normal_fastq_r1}" not in r["block"] and
             "{config.rna_fastq_r1}" not in r["block"],
             "%s still uses global config FASTQ paths instead of per-pair reads" % name)
    main_text = main_text if main_text is not None else text_of("main.oxoflow")
    need("tumor_fastq_r1" not in main_text and "rna_fastq_r1" not in main_text,
         "main.oxoflow must not define global FASTQ config paths")
    sheet = text_of("samplesheet.csv").splitlines()
    sheet_header = sheet[0] if sheet else ""
    for col in ("tumor_r1", "tumor_r2", "normal_r1", "normal_r2", "rna_r1", "rna_r2"):
        need(col in sheet_header.split(","),
             "samplesheet.csv must declare per-pair column %s" % col)

    # ---- audit-G1 fixes: WGS whole-genome intervals (no exome BED) --------
    for name in ("M2_ST_wgs", "M2_SNC_wgs"):
        b = rules.get(name, {}).get("block", "")
        sh = rules.get(name, {}).get("shell", "")
        need("regions = " in b and
             "results/vcf/paired/{config.genome_version}.bed" in b,
             "%s must declare the whole-genome regions BED input" % name)
        need("-L {input.regions}" in sh,
             "%s must pass -L {input.regions} (whole-genome intervals)" % name)
        need("{config.target_bed}" not in b and "{config.target_bed}" not in sh,
             "%s must not restrict WGS GetPileupSummaries to the exome target BED" % name)
        need("[ -s {input.regions} ]" in sh,
             "%s must fail closed when the whole-genome intervals BED is missing" % name)

    # ---- audit-G1 fixes: single-instance aggregations + tumor-only report -
    agg_when = {}
    for name in ("make_region_bed_list", "combined_multiqc_prep_multiqc_data",
                 "combined_multiqc", "vardict_wgs_bed_wgs"):
        b = rules.get(name, {}).get("block", "")
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        we = wm.group(1) if wm else ""
        agg_when[name] = we
        need(we and "wildcard." not in we,
             "%s must be a single-instance rule (no pair wildcard in when)" % name)
    for name in ("make_region_bed_list", "combined_multiqc_prep_multiqc_data",
                 "combined_multiqc"):
        need("config.pairs_list != []" in agg_when[name],
             "%s must gate on a non-empty pairs list" % name)
    for name in ("combined_multiqc_prep_multiqc_data", "combined_multiqc"):
        need("config.run_type == 'wes' || config.run_type == 'wgs'" in agg_when[name] and
             "config.run_report" in agg_when[name],
             "%s must run once for paired and tumor-only WES/WGS report cohorts" % name)
    need("config.run_type == 'wgs'" in agg_when["vardict_wgs_bed_wgs"],
         "vardict_wgs_bed_wgs must be the single-instance WGS regions BED producer")
    merge_py = text_of("scripts/merge_caller_vcfs.py")
    need("len(rec.alleles) < 3" not in merge_py,
         "merge_caller_vcfs.py still drops multiallelic records")
    need("CALLER_FILTERS" in merge_py and "CONSENSUS_PASS" in merge_py and
         "CALLER_QUALS" in merge_py,
         "merge_caller_vcfs.py must populate provenance INFO")
    for tool_script in ("scripts/ascat.R", "scripts/sequenza_call.R",
                        "scripts/exomedepth.R"):
        text = text_of(tool_script)
        need("fixture_fallback_allowed" in text,
             "%s lacks explicit fixture-fallback gating" % tool_script)
        need("atomic_save" in text or "atomic_write" in text,
             "%s lacks atomic output publication" % tool_script)
    need("all\\\\.equal\\\\(allele_data" in text_of("scripts/ascat.R"),
         "scripts/ascat.R must recognize the live ASCAT allele/tumour position consistency fixture signature")

    # ---- issue #17: Mutect2 PoN consumption contract ----------------------
    for key in ("wes_pon", "wgs_pon", "pon"):
        need(re.search(r'(?m)^%s\s*=\s*""\s*$' % key, main_text),
             "main.oxoflow must define PoN key %s" % key)
    pon_rules = {
        "mutect2": "wes_pon",
        "unpaired_mutect2_call": "wes_pon",
        "mutect2_wgs": "wgs_pon",
        "mutect2_call": "wes_pon",
    }
    for name, key in pon_rules.items():
        sh = rules.get(name, {}).get("shell", "")
        need('PON_FILE="{config.%s}"' % key in sh,
             "%s must resolve config.%s as PoN" % (name, key))
        need('PON_FILE="{config.pon}"' in sh,
             "%s must fall back to config.pon when %s is empty" % (name, key))
        need('[ -f "$PON_FILE" ] && [ -s "$PON_FILE" ]' in sh,
             "%s must fail fast on missing/empty configured PoN" % name)
        need('.tbi' in sh and '.csi' in sh,
             "%s must require a tabix/csi index for a configured PoN" % name)
        need('--germline-resource' in sh,
             "%s must always pass --germline-resource" % name)
        need('rm -f {output[0]}' in sh and "grep -q '^#CHROM'" in sh,
             "%s must clear stale outputs and fail closed on headerless VCF" % name)

    # ---- issue #8: pair-level CNV gates + tumor-only Control-FREEC --------
    paired_cnv = (
        "freec_config", "freec_call_paired", "plot_freec",
        "sequenza_bam2seqz", "sequenza_seqz_binning", "sequenza_call",
        "CNA_exomedepth", "CNA_ASCAT", "ASCAT_EXTRACT_PURITYPLOIDY",
    )
    def rule_when(name):
        b = rules.get(name, {}).get("block", "")
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        return wm.group(1) if wm else ""
    for name in paired_cnv:
        we = rule_when(name)
        need("wildcard.control != ''" in we and "config.cnv_enabled" in we,
             "%s must gate on paired wildcard.control != '' and cnv_enabled" % name)
    for name in ("unpair_freec_config", "freec_call_unpaired",
                 "plot_freec_unpaired", "all_cnv_unpaired"):
        we = rule_when(name)
        need("wildcard.control == ''" in we and "config.cnv_enabled" in we and
             "config.run_type == 'wes'" in we and
             "config.run_type == 'wgs'" not in we,
             "%s must gate on tumor-only WES wildcard.control == '' (cnv_enabled; no unpaired WGS producers)" % name)
    unpair_cfg = rules.get("unpair_freec_config", {}).get("block", "")
    need("results/recal/unpaired/{pair_id}-T.bam" in unpair_cfg and
         "results/cnv/unpaired/freec/{pair_id}/{pair_id}_config_freec.ini" in unpair_cfg,
         "unpair_freec_config must consume the tumor-only BAM and write the unpaired config")
    need("--input NC" not in unpair_cfg,
         "unpair_freec_config must not pass a normal input")
    unpair_cfg_sh = rules.get("unpair_freec_config", {}).get("shell", "")
    need("--param forceGCcontentNormalization 1" in unpair_cfg_sh,
         "unpair_freec_config must set forceGCcontentNormalization=1 for WES")
    need("[ -s {output[0]} ]" in unpair_cfg_sh and
         r"grep -q '^\\[control\\]'" in unpair_cfg_sh,
         "unpair_freec_config must validate output and reject a [control] section")
    unpair_call = rules.get("freec_call_unpaired", {}).get("block", "")
    need("results/cnv/unpaired/freec/{pair_id}/{pair_id}_config_freec.ini" in
         unpair_call and
         "results/cnv/unpaired/freec/{pair_id}/{pair_id}-T.bam_CNVs" in unpair_call,
         "freec_call_unpaired must consume the unpaired config and write unpaired outputs")
    unpair_plot = rules.get("plot_freec_unpaired", {}).get("block", "")
    need("results/cnv/unpaired/freec/{pair_id}/{pair_id}-T.bam_ratio.txt.png" in
         unpair_plot,
         "plot_freec_unpaired must declare the unpaired plot output")
    all_unpair = rules.get("all_cnv_unpaired", {}).get("block", "")
    need("results/cnv/unpaired/freec/{pair_id}/{pair_id}-T.bam_ratio.txt.png" in
         all_unpair and "all_cnv_unpaired_{pair_id}.done" in all_unpair,
         "all_cnv_unpaired must aggregate the unpaired freec plot")
    freec_py = text_of("scripts/config_freec.py")
    need("remove_section('control')" in freec_py,
         "config_freec.py must remove [control] for tumor-only input")
    need("forceGCcontentNormalization" in freec_py,
         "config_freec.py must support forceGCcontentNormalization")
    for name in ("freec_call_paired", "freec_call_unpaired"):
        sh = rules.get(name, {}).get("shell", "")
        need("[ -f {output[2]} ]" in sh and
             "{ [ ! -s {output[2]} ] || grep -qim1 'chromosome' {output[2]}; }" in sh,
             "%s must accept legitimate zero-byte CNVs while requiring a header for non-empty CNVs" % name)
        need("[ -s {output[2]} ] && grep -qim1 'chromosome' {output[2]}" not in sh,
             "%s must not reject legitimate zero-byte CNVs" % name)
        need('if (h == "medianratio") mr = i' in sh and
             'if (!mr || !cn)' in sh and 'ratio_baseline' in sh and
             'ratio_baseline" -eq 0' in sh and "degenerate=1" in sh,
             "%s must require a plottable ratio baseline and flag degenerate ratio output" % name)
        need("FB_ERROR=degenerate-mini-fixture" in sh and
             "FB_ERROR=known-error-signature" in sh and "error=%s" in sh,
             "%s must record the actual fixture-fallback trigger" % name)
    for name in ("plot_freec", "plot_freec_unpaired"):
        sh = rules.get(name, {}).get("shell", "")
        need(re.search(r'if ! Rscript "\$MAKEGRAPH"[^\n]*then\s+'
                       r'rm -f "\$PLOT_PNG" "\$LOG2_PNG"', sh) is not None and
             'LOG2_PNG="${PLOT_PNG%.png}.log2.png"' in sh,
             "%s must remove partial/stale output when makeGraph2.0.R fails" % name)
    freec_env = text_of("envs/freec.yaml")
    need("bioconda::control-freec=11.6b=hde5307d_3" in freec_env,
         "envs/freec.yaml must pin Control-FREEC 11.6b (ships makeGraph2.0.R used by plot_freec)")
    # ---- issue #16: WGS paired LUMPY + SVTyper port ------------------------
    lumpy_rules = ("extract_lumpy_evidence_tumor",
                   "extract_lumpy_evidence_normal",
                   "lumpy_call_paired", "lumpy_svtyper_paired")
    for name in lumpy_rules:
        r = rules.get(name)
        need(r is not None, "missing LUMPY rule %s" % name)
        if not r:
            continue
        b = r["block"]
        sh = r["shell"]
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        we = wm.group(1) if wm else ""
        need("config.run_type == 'wgs'" in we and "wildcard.control != ''" in we,
             "%s must gate on WGS paired runs" % name)
        need('conda = "envs/lumpy.yaml"' in b,
             "%s must use envs/lumpy.yaml" % name)
        need(sh.startswith("set -euo pipefail"),
             "%s lacks set -euo pipefail" % name)
        need(('SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/%s.{pair_id}.XXXXXX")'
              % name) in sh,
             "%s lacks per-rule scratch setup" % name)
        need("trap 'rm -rf \"$SCRATCH\"' EXIT" in sh,
             "%s lacks scratch cleanup trap" % name)
        need("rm -f {output[0]}" in sh,
             "%s lacks stale-output cleanup" % name)
    for name in ("extract_lumpy_evidence_tumor", "extract_lumpy_evidence_normal"):
        sh = rules.get(name, {}).get("shell", "")
        need("-F 1294" in sh and "-f 1" in sh,
             "%s must extract LUMPY discordant evidence (-F 1294 -f 1)" % name)
        need("extractSplitReads_BwaMem -i stdin" in sh,
             "%s must extract LUMPY split-read evidence via extractSplitReads_BwaMem" % name)
        need("samtools sort" in sh and "-T \"$SCRATCH/" in sh,
             "%s must sort into the per-rule scratch directory" % name)
        need('samtools index' in sh and
             '[ -s "$SCRATCH/discordants.bam" ]' in sh and
             '[ -s "$SCRATCH/splitters.bam" ]' in sh,
             "%s must index and validate both evidence BAMs before publish" % name)
    call_sh = rules.get("lumpy_call_paired", {}).get("shell", "")
    need("-B {input.Tum},{input.NC}" in call_sh,
         "lumpy_call_paired must pass tumor and normal BAMs via -B")
    need("-S {input.tumour_splitters},{input.normal_splitters}" in call_sh,
         "lumpy_call_paired must pass tumor and normal splitters via -S")
    need("-D {input.tumour_discordants},{input.normal_discordants}" in call_sh,
         "lumpy_call_paired must pass tumor and normal discordants via -D")
    need('-T "$SCRATCH/lumpy_tmp"' in call_sh and
         '-o "$SCRATCH/lumpy.vcf"' in call_sh,
         "lumpy_call_paired must keep lumpyexpress temp/output inside scratch")
    need("grep -q '^#CHROM'" in call_sh and
         'mv "$SCRATCH/lumpy.vcf" {output[0]}' in call_sh,
         "lumpy_call_paired must validate the VCF header before publishing")
    sva_block = rules.get("lumpy_svtyper_paired", {}).get("block", "")
    sva_sh = rules.get("lumpy_svtyper_paired", {}).get("shell", "")
    need("results/recal/paired/{pair_id}-T.bam" in sva_block and
         "results/recal/paired/{pair_id}-NC.bam" in sva_block and
         "results/recal/paired/{pair_id}-T.bam.bai" in sva_block and
         "results/recal/paired/{pair_id}-NC.bam.bai" in sva_block,
         "lumpy_svtyper_paired must consume the port recal BAMs and indexes")
    need("results/alignment/paired/" not in sva_block,
         "lumpy_svtyper_paired must not use upstream's missing dedup BAM paths")
    need("-i {input.vcf}" in sva_sh and
         "-B {input.tumour_bam},{input.normal_bam}" in sva_sh,
         "lumpy_svtyper_paired must pass VCF and recal BAM pair to svtyper")
    need("grep -q '^#CHROM'" in sva_sh and
         "! grep -q '^[^#]' {input.vcf}" in sva_sh and
         'mv "$SCRATCH/svtyper.vcf" {output[0]}' in sva_sh,
         "lumpy_svtyper_paired must validate the VCF header before publishing")
    need("grep '^#' {input.vcf} > \"$SCRATCH/svtyper.vcf\"" in sva_sh,
         "lumpy_svtyper_paired must publish a header-only VCF for a zero-variant input")
    need("results/sv/paired/lumpy/{pair_id}/{pair_id}.lumpy.svtyper.vcf" in main_text,
         "all_sv must include the LUMPY SVTyper VCF")
    # ---- issue #16: paired ngs-bits QC (SampleGender + MappingQC) ---------
    ngs_gate = "(config.run_type == 'wes' || config.run_type == 'wgs') && wildcard.control != ''"
    for name in ("ngs_bit_sample_gender", "ngs_bit_mapping_tumor",
                 "ngs_bit_mapping_normal"):
        r = rules.get(name)
        need(r is not None, "missing ngs-bits QC rule " + name)
        if r is None:
            continue
        b, sh = r["block"], r["shell"]
        need("conda = \"envs/ngs_bit.yaml\"" in b,
             "%s must use the exact-pin envs/ngs_bit.yaml" % name)
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        need((wm.group(1) if wm else "") == ngs_gate,
             "%s must gate on paired WES/WGS (%s)" % (name, ngs_gate))
        need(sh.startswith("set -euo pipefail"),
             "%s lacks set -euo pipefail" % name)
        need(('SCRATCH=$(mktemp -d "${TMPDIR:-/tmp}/%s.{pair_id}.XXXXXX") || exit 1'
              % name) in sh,
             "%s lacks per-rule/per-pair scratch setup" % name)
        need("trap 'rm -rf \"$SCRATCH\"' EXIT" in sh,
             "%s lacks scratch cleanup trap" % name)
        tool = ("SampleGender" if name == "ngs_bit_sample_gender"
                else "MappingQC")
        need("rm -f {output[0]}" in sh and
             sh.index("rm -f {output[0]}") < sh.index(tool),
             "%s must clear stale output before running the tool" % name)
        need(re.search(r"\|\|\s*(?:true|:)(?=\s|;|$)", sh) is None,
             "%s must not mask tool failures with || true" % name)
        need("mv -f \"$SCRATCH/" in sh and "{output[0]}" in sh.split("mv -f", 1)[-1],
             "%s must publish its validated scratch output atomically" % name)
    sg = rules.get("ngs_bit_sample_gender")
    if sg is not None:
        b, sh = sg["block"], sg["shell"]
        need('results/qc/ngs_bit/{pair_id}-gender.tsv' in b,
             "ngs_bit_sample_gender must publish results/qc/ngs_bit/{pair_id}-gender.tsv")
        need('{pair_id}-NC.bam' in b and '{pair_id}-T.bam' not in b,
             "ngs_bit_sample_gender must consume only the paired normal BAM "
             "(SampleGender reads -in NC upstream)")
        need('SampleGender -in {input.bam} -method xy -out "$SCRATCH/gender.tsv"' in sh,
             "ngs_bit_sample_gender must run SampleGender -in <NC> -method xy")
        need("grep -q '^#file'" in sh and "grep -q '^[^#]'" in sh,
             "ngs_bit_sample_gender must validate header and data row")
        need("empty or malformed gender TSV" in sh,
             "ngs_bit_sample_gender must fail closed with an explicit error")
    for name, group in (("ngs_bit_mapping_tumor", "T"),
                        ("ngs_bit_mapping_normal", "NC")):
        r = rules.get(name)
        if r is None:
            continue
        b, sh = r["block"], r["shell"]
        out_tmpl = ("{config.output_dir}/{config.genome_version}/results/qc/"
                    "ngs_bit/paired/{pair_id}/{pair_id}_%s_mapqc.txt" % group)
        need(out_tmpl in b,
             "%s output path must match upstream %s" % (name, out_tmpl))
        need('{config.output_dir}/{config.genome_version}/results/recal/paired/{pair_id}-%s.bam' % group in b,
             "%s must consume paired %s recal BAM" % (name, group))
        need('results/recal/paired/{pair_id}-%s.bam.bai' % group in b,
             "%s must declare the paired %s BAM index input" % (name, group))
        need(staged_ref in b and staged_fai in b,
             "%s must consume the staged reference FASTA and .fai" % name)
        need('bed = "{config.target_bed}"' in b,
             "%s must consume the configured target BED" % name)
        need('export TMPDIR="$SCRATCH"' in sh,
             "%s must isolate TMPDIR to its scratch dir" % name)
        need('MappingQC -in {input.bam} -roi {input.bed} -txt -ref {input.ref} -out "$SCRATCH/mapqc.txt"' in sh,
             "%s must run MappingQC with the upstream flags" % name)
        for key, needle in (("bai", "MappingQC BAM index missing"),
                            ("ref_fai", "MappingQC reference index missing"),
                            ("bed", "MappingQC target BED missing")):
            need("[ -s {input.%s} ]" % key in sh and needle in sh,
                 "%s must preflight-check input.%s and fail closed" % (name, key))
        need("grep -q '^mapped read percentage:'" in sh,
             "%s must validate MappingQC output metrics" % name)
        need("empty or malformed mapqc output" in sh,
             "%s must fail closed on empty/malformed MappingQC output" % name)
    rep = rules.get("run_cancer_report")
    if rep is not None:
        rb, rsh = rep["block"], rep["shell"]
        for key, path in (
            ("ngs_bit_sample_gender",
             "{config.output_dir}/{config.genome_version}/results/qc/ngs_bit/{pair_id}-gender.tsv"),
            ("ngs_bit_mapqc_tumor",
             "{config.output_dir}/{config.genome_version}/results/qc/ngs_bit/paired/{pair_id}/{pair_id}_T_mapqc.txt"),
            ("ngs_bit_mapqc_normal",
             "{config.output_dir}/{config.genome_version}/results/qc/ngs_bit/paired/{pair_id}/{pair_id}_NC_mapqc.txt"),
        ):
            need("%s = \"%s\"" % (key, path) in rb,
                 "run_cancer_report must declare %s input" % key)
            need("--param %s {input.%s}" % (key, key) in rsh,
                 "run_cancer_report must pass --param %s" % key)
    # ---- issue #16: split_maf_snp_indel (conda-portable half of case_report)
    sm = rules.get("split_maf_snp_indel")
    need(sm is not None, "missing split_maf_snp_indel rule")
    if sm is not None:
        b, sh = sm["block"], sm["shell"]
        sm_gate = ("((config.run_type == 'wes' && wildcard.control != '') || "
                   "(config.run_type == 'wgs' && wildcard.control != '')) "
                   "&& (config.vep_cache_ready)")
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        need((wm.group(1) if wm else "") == sm_gate,
             "split_maf_snp_indel must gate on paired WES/WGS + vep_cache_ready")
        need('conda = "envs/clindet.yaml"' in b,
             "split_maf_snp_indel must use envs/clindet.yaml")
        need('maf = "{config.output_dir}/{config.genome_version}/results/maf/paired/{pair_id}/merge/{pair_id}.maf"' in b,
             "split_maf_snp_indel must consume the merged paired MAF")
        for kind in ("snp", "indel"):
            need('results/maf/paired/{pair_id}/split/{pair_id}.%s.maf' % kind in b,
                 "split_maf_snp_indel must declare the %s MAF output" % kind)
        need(sh.startswith("set -euo pipefail"),
             "split_maf_snp_indel lacks set -euo pipefail")
        need("rm -f {output[0]} {output[1]}" in sh and
             sh.index("rm -f {output[0]} {output[1]}") < sh.index("Rscript"),
             "split_maf_snp_indel must clear stale outputs before Rscript")
        need("Rscript scripts/smk.R --script scripts/split_maf.R --input maf {input.maf} --output snp {output[0]} --output indel {output[1]}" in sh,
             "split_maf_snp_indel must invoke scripts/split_maf.R via smk.R")
        need("[ -s {output[0]} ] && [ -s {output[1]} ]" in sh and
             "ERROR: split_maf_snp_indel produced no SNP/indel MAF" in sh,
             "split_maf_snp_indel must fail closed when either MAF is empty")
        need("rm -f {output[0]} {output[1]}" in sh.split("ERROR: split_maf_snp_indel", 1)[-1],
             "split_maf_snp_indel must remove outputs on validation failure")
        need("exit 1" in sh.split("ERROR: split_maf_snp_indel", 1)[-1],
             "split_maf_snp_indel must exit nonzero on validation failure")
        need("singularity" not in b.lower() and "docker" not in b.lower(),
             "split_maf_snp_indel must not use container directives")
    merge_maf = text_of("scripts/merge_maf.R")
    need("is.null(final.tmp) || nrow(final.tmp) == 0L" in merge_maf and
         "required_merge_columns <- c(" in merge_maf and
         "missing_columns" in merge_maf and
         "setdiff(required_merge_columns, colnames(dat))" in merge_maf and
         "input MAF is missing required columns" in merge_maf,
         "scripts/merge_maf.R must publish a validated header-only MAF for zero-row inputs")
    need("leading_lines <- readLines(" in merge_maf and
         "which(!is_comment)[1L]" in merge_maf and
         "skip = skip_lines" in merge_maf,
         "scripts/merge_maf.R must skip leading # comment lines before fread")
    need("library(tidyverse)" not in merge_maf,
         "scripts/merge_maf.R must not load unused tidyverse")
    # ---- WGS SV gated chain + site-config annotations --------------------
    # The CNV/SV gated branch audit (issue #9) requires every ported gated
    # SV rule to be rerun-safe and fail-closed, not just gate-checked.
    for name in ("SV_sansa_anno_svaba", "SV_sansa_annodelly"):
        b = rules.get(name, {}).get("block", "")
        sh = rules.get(name, {}).get("shell", "")
        wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', b)
        we = wm.group(1) if wm else ""
        need("config.run_type == 'wgs'" in we and
             "wildcard.control != ''" in we and
             "config.sansa_db != ''" in we and "config.sansa_g != ''" in we,
             "%s must gate on paired WGS plus non-empty sansa_db/sansa_g" % name)
        need(sh.startswith("set -euo pipefail"),
             "%s lacks set -euo pipefail" % name)
        need("rm -f {output[0]} {output[1]}" in sh and
             sh.index("rm -f {output[0]} {output[1]}") < sh.index("annotate"),
             "%s must clear stale annotation outputs before sansa" % name)
        need('TMP_BCF={output[0]}.tmp.bcf' in sh and
             'TMP_QUERY={output[1]}.tmp.tsv.gz' in sh and
             'trap \'rm -f "$TMP_BCF" "$TMP_QUERY"\' EXIT' in sh,
             "%s lacks per-rule temp outputs + cleanup trap" % name)
        need("-t 10000" in sh and
             'annotate -i Name -g {input.g}' in sh and
             '-a "$TMP_BCF" -o "$TMP_QUERY" {input.vcf}' in sh,
             "%s must preserve the upstream sansa annotate flags" % name)
        for tok in ('[ -s {input.vcf} ]', '[ -s {input.db} ]', '[ -s {input.g} ]'):
            need(tok in sh, "%s lacks input preflight %s" % (name, tok))
        need('[ -s "$TMP_BCF" ] && [ -s "$TMP_QUERY" ]' in sh and
             'mv "$TMP_BCF" {output[0]}' in sh and
             'mv "$TMP_QUERY" {output[1]}' in sh,
             "%s must validate both outputs before atomic publish" % name)
        need("|| true" not in sh and "touch " not in sh,
             "%s must not mask failures or touch placeholders" % name)
    svanno = rules.get("SV_svanno_svaba", {})
    svb = svanno.get("block", "")
    svs = svanno.get("shell", "")
    wm = re.search(r'(?m)^when\s*=\s*"([^"]*)"', svb)
    we = wm.group(1) if wm else ""
    need("config.run_type == 'wgs'" in we and
         "wildcard.control != ''" in we and
         "config.svanno_gtf != ''" in we,
         "SV_svanno_svaba must gate on paired WGS plus non-empty svanno_gtf")
    need(svs.startswith("set -euo pipefail"),
         "SV_svanno_svaba lacks set -euo pipefail")
    need("rm -f {output[0]}" in svs and
         svs.index("rm -f {output[0]}") < svs.index("gatk SVAnnotate"),
         "SV_svanno_svaba must clear stale output before gatk")
    need("[ -s {input.gtf} ]" in svs and
         '-O "$SCRATCH/SVAnnotate.vcf"' in svs and
         'mv "$SCRATCH/SVAnnotate.vcf" {output[0]}' in svs,
         "SV_svanno_svaba must stage output in scratch and validate inputs")
    need('[ -s "$SCRATCH/SVAnnotate.vcf" ] && grep -q \'^#CHROM\'' in svs,
         "SV_svanno_svaba must validate a non-empty VCF header before publish")
    need("|| true" not in svs, "SV_svanno_svaba must not mask failures")

    delly_case = {
        "SV_delly_sample_tsv": [
            "set -euo pipefail", "TMP_SAMPLES={output[0]}.samples.tmp",
            "TMP_OUT={output[0]}.tmp", "rm -f {output[0]}",
            'bcftools query -l {input[0]} > "$TMP_SAMPLES"',
            '-ge 2', 'mv "$TMP_OUT" {output[0]}'],
        "SV_delly_filter_somatic": [
            "set -euo pipefail", "TMP_OUT={output[0]}.tmp.bcf",
            "rm -f {output[0]}", "[ -s {input.bcf} ]",
            "[ -s {input.samples} ]",
            "delly filter -p -f somatic -a 0.05",
            '-o "$TMP_OUT"', "[ -s \"$TMP_OUT\" ]",
            'mv "$TMP_OUT" {output[0]}'],
        "SV_delly_to_vcf": [
            "set -euo pipefail", "TMP_OUT={output[0]}.tmp.vcf",
            "rm -f {output[0]}", "[ -s {input[0]} ]",
            "bcftools index -f {input[0]}",
            'bcftools view -f PASS -O v -o "$TMP_OUT" {input[0]}',
            "grep -q '^#CHROM'", 'mv "$TMP_OUT" {output[0]}'],
        "delly_filter": [
            "set -euo pipefail", "TMP_OUT={output[0]}.tmp.vcf",
            "rm -f {output[0]}", "[ -s {input[0]} ]",
            'bcftools filter -i \'FILTER="PASS"\' -o "$TMP_OUT" {input[0]}',
            "grep -q '^#CHROM'", 'mv "$TMP_OUT" {output[0]}'],
    }
    for name, needles in delly_case.items():
        sh = rules.get(name, {}).get("shell", "")
        for tok in needles:
            need(tok in sh, "%s lacks SV rerun/fail-closed contract: %s" % (name, tok))
        need("|| true" not in sh and "touch " not in sh,
             "%s must not mask failures or touch placeholders" % name)
    return errs



def _declared_output_templates(rules):
    out = set()
    for name, r in rules.items():
        for path in re.findall(r'"([^"]+)"', rule_output_text(r["block"])):
            rel = path.replace("{config.output_dir}/{config.genome_version}/", "")
            if not rel.startswith(("results/", "logs/", "picard/")):
                rel = "results/" + rel
            out.add(rel)
    return out


def _expand_tree_line(path):
    """Expand brace lists and a|b alternatives in a README tree path."""
    token = "<PAIRID>"
    base = path.replace("{pair_id}", token)
    paths = [base]
    while True:
        changed = False
        next_paths = []
        for p in paths:
            m = re.search(r"\{([^{}]+)\}", p)
            if m and "," in m.group(1):
                alts = [a for a in m.group(1).split(",") if a]
                if len(alts) > 1:
                    for a in alts:
                        next_paths.append(p[:m.start()] + a + p[m.end():])
                    changed = True
                    continue
            m = re.search(r"([A-Za-z0-9_.-]+)\|([A-Za-z0-9_.-]+)", p)
            if m:
                for a in (m.group(1), m.group(2)):
                    next_paths.append(p[:m.start()] + a + p[m.end():])
                changed = True
                continue
            next_paths.append(p)
        paths = next_paths
        if not changed:
            break
    return [x.replace(token, "{pair_id}") for x in paths]


def _tree_path_matches(path, declared):
    expanded = _expand_tree_line(path)
    for variant in expanded:
        is_dir = variant.endswith("/")
        v = variant.rstrip("/")
        rx = re.escape(v).replace(r"\{pair_id\}", r"[^/]+").replace(r"\*", r".*")
        rx = "^" + rx + (r"/.*$" if is_dir else r"$")
        for tmpl in declared:
            sample = re.sub(r"\{[^{}]+\}", "sample", tmpl)
            if re.match(rx, sample):
                return True
    return False


# Brace/pipe expansions of README outputs-tree lines that are documented
# conveniences without a single declared producer. The default contract is
# strict: every expansion of every tree line must match a declared rule
# output; add an entry here only with a comment explaining the shorthand.
TREE_EXPANSION_ALLOWLIST = set()


def outputs_tree_errors(rules, readme_text=None):
    errs = []
    text = readme_text if readme_text is not None else (ROOT / "README.md").read_text()
    m = re.search(r"(?ms)^## Outputs and default gates\n.*?```\n(.*?)\n```", text)
    if not m:
        return ["README Outputs section has no fenced tree block"]
    lines = m.group(1).splitlines()
    in_results = False
    declared = _declared_output_templates(rules)
    for raw in lines:
        stripped = raw.strip()
        if stripped.endswith("results/"):
            in_results = True
            continue
        if stripped.endswith("logs/") and in_results:
            break
        if not in_results:
            continue
        rel = re.sub(r"^[│├└─\s]+", "", raw).split("#", 1)[0].strip()
        if not rel:
            continue
        path = "results/" + rel
        expanded = _expand_tree_line(path)
        unmatched = [p for p in expanded
                     if p not in TREE_EXPANSION_ALLOWLIST
                     and not _tree_path_matches(p, declared)]
        if unmatched:
            errs.append(
                "README outputs tree path has an expansion with no declared "
                "producer: %s (missing: %s)" % (path, ", ".join(unmatched)))
    return errs


def readme_contract_errors(rules, readme_text=None):
    errs = []
    text = readme_text if readme_text is not None else (ROOT / "README.md").read_text()

    def need(cond, msg):
        if not cond:
            errs.append(msg)

    # Prerequisites for fresh-host quick start.
    need(re.search(r"(?m)^### Prerequisites:.*conda.*mamba", text) is not None,
         "README must have a conda/mamba Prerequisites section before Install")
    need("conda is not installed or not in PATH" in text,
         "README prerequisites must state the conda/mamba failure mode")
    need("**Environment manager**: conda or mamba" in text,
         "README Requirements must list conda/mamba as a prerequisite")
    # Default gating must not repeat the old false CaVEMan claim.
    need("Default WES runs use skip_caveman=true" not in text,
         "README must not say default WES uses skip_caveman=true")
    need("CaVEMan is **on by default**" in text and "`skip_caveman = false`" in text,
         "README must state CaVEMan is on by default (skip_caveman=false)")
    need("optional CaVEMan" not in text,
         "README must not call CaVEMan optional")
    # Minimum config keys.
    for key in ("arriba_blacklist", "arriba_known_fusions",
                "arriba_protein_domains", "arriba_cytobands"):
        need(key in text, "README min-config table must name RNA key " + key)
    need("`target_bed` (WES)" not in text,
         "README min-config table must not scope target_bed to WES only")
    need("exome `target_bed` is not used for WGS calling" not in text,
         "README must not claim WGS never uses target_bed")
    need("target_bed` (required by `target_bed_index`" in text,
         "README common config key must list target_bed as required")
    # Stale/broken references.
    need("[Requirements](#requirements)" not in text,
         "README still links the broken #requirements anchor")
    need("see the per-rule list below" not in text,
         "README still points to a removed per-rule list below")
    need("main_unpaired" not in text,
         "README references the removed main_unpaired entry")
    for bad in ("vcf_norm/unpaired", "maf/rna/", "stats/paired|unpaired"):
        need(bad not in text, "README outputs tree still lists nonexistent path " + bad)
    # isofox memory headroom statement.
    need('isofox_call` declares `memory = "36000M"`' in text,
         "README must state isofox_call's 36000M allocation headroom")
    # Internal anchor resolution.
    anchors = set()
    in_code = False
    visible = []
    for line in text.splitlines():
        if line.strip().startswith("```"):
            in_code = not in_code
            continue
        if not in_code:
            visible.append(line)
    body = "\n".join(visible)
    for hm in re.finditer(r"(?m)^#{1,6}\s+(.*)$", body):
        s = hm.group(1).strip().lower()
        s = re.sub(r"[^\w\s-]", "", s)
        s = re.sub(r"\s+", "-", s)
        anchors.add(s)
    for lm in re.finditer(r"\]\(#([^)]+)\)", body):
        need(lm.group(1) in anchors,
             "README internal anchor does not resolve: #%s" % lm.group(1))
    # Excluded-rules doc cross references.
    exc_path = ROOT / "docs/excluded_rules.md"
    if exc_path.exists():
        exc = exc_path.read_text()
        need("README's **Not ported**" not in exc and "README Fidelity table" not in exc,
             "docs/excluded_rules.md still points at removed README sections")
        need("not_ported.md" in exc and "fidelity.md" in exc,
             "docs/excluded_rules.md must link not_ported.md and fidelity.md")
    return errs


def excluded_docs_contract_errors():
    errs = []

    def need(cond, msg):
        if not cond:
            errs.append(msg)

    not_ported = (ROOT / "docs/not_ported.md").read_text()
    fidelity = (ROOT / "docs/fidelity.md").read_text()
    for label, needles in [
        ("BIC-seq2", ["bicseq2_norm.sh", "bicseq.smk", "chr1-23"]),
        ("esvee", ["esvee_prep", "esvee_v1.0-rc.5.jar", "commented out"]),
        ("lancet2", ["v2.8.6-main-6b2317c8", "shared target BED"]),
        ("moalmanac", ["/moalmanac/moalmanac.py", "vanallenlab/moalmanac:latest",
                       "FACETS"]),
        ("orange/bamMetrics", ["bamMetrics", "orange.smk", "hmftools-pave"]),
    ]:
        need(all(n in not_ported for n in needles),
             "docs/not_ported.md must record concrete %s upstream blocker evidence" % label)
        need(all(n in fidelity for n in needles),
             "docs/fidelity.md must record concrete %s upstream blocker evidence" % label)
    return errs


def metadata_contract_errors(meta, rules, main_text=None):
    errs = []
    main_text = main_text if main_text is not None else (ROOT / "main.oxoflow").read_text()

    def need(cond, msg):
        if not cond:
            errs.append(msg)

    # Default gates must match main.oxoflow.
    need(re.search(r"(?m)^skip_caveman\s*=\s*false\s*$", main_text) is not None,
         "main.oxoflow must default skip_caveman = false (CaVEMan default-on)")
    # Ports declare the upstream workflow engine (workflow-repo-spec:
    # nextflow|snakemake for ports; oxo-flow is only for originals). The
    # oxo-flow runtime requirement lives in installation.engine.
    need(meta.get("origin") == "port" and meta.get("engine") == "snakemake",
         "metadata engine must be 'snakemake' (upstream zyllifeworld/clindet "
         "Snakefile; got %r)" % meta.get("engine"))
    need(meta.get("source", {}).get("repo") == "zyllifeworld/clindet",
         "metadata source.repo must be the upstream zyllifeworld/clindet")
    desc = meta.get("description", "")
    need("skip_caveman=false" in desc and "vep_cache_ready=false" in desc,
         "metadata description must state default skip_caveman=false and vep_cache_ready=false")
    need("Default WES runs use skip_caveman=true" not in desc and
         "optional CaVEMan" not in desc,
         "metadata description still states CaVEMan is skipped/optional by default")
    need("CaVEMan is on by default" in desc,
         "metadata description must state CaVEMan is default-on")
    reqs = meta.get("installation", {}).get("requirements", [])
    req_text = "\n".join(reqs)
    need("Default gates: run_type=wes, skip_caveman=false" in req_text and
         "CaVEMan is on by default" in req_text,
         "metadata requirements must state CaVEMan default-on (skip_caveman=false)")
    need("CaVEMan, WGS and RNA are opt-in" not in req_text,
         "metadata requirements still list CaVEMan as opt-in")
    need(any("conda" in r.lower() and "mamba" in r.lower() and "PATH" in r
             for r in reqs),
         "metadata requirements must list conda or mamba on PATH")
    # Excluded middle-tier caller evidence (issue #16): the excluded list must
    # record the concrete upstream blocker, not just a tool name.
    excl_text = "\n".join(meta.get("excluded", []))
    for label, needles in [
        ("BIC-seq2", ["BIC-seq2", "bicseq2.smk", "bicseq.smk",
                      "bicseq2_norm.sh", "$bam.bam.stats"]),
        ("esvee", ["esvee", "esvee.smk", "esvee_v1.0-rc.5.jar",
                   "known_fusion_bed", "SV_gridss_{sample}.vcf"]),
        ("lancet2", ["lancet2", "Lancet2.smk", "lancet:v2.8.6-main-6b2317c8",
                     "{input.regions}.lancet2"]),
        ("moalmanac", ["moalmanac", "/moalmanac/moalmanac.py", "FACETS",
                       "vanallenlab/moalmanac:latest"]),
        ("orange/bamMetrics", ["orange", "orange.smk", "bamMetrics_tumor",
                               "{outpur.output_dir}"]),
    ]:
        need(all(n in excl_text for n in needles),
             "metadata excluded must record concrete %s upstream blocker evidence" % label)
    # Host/internal jargon sweep on description + requirements + toolchain.
    fields = [desc, req_text,
              meta.get("installation", {}).get("toolchain", "")]
    jargon = re.compile(
        r"(?i)(\bbench\b|tx-ubuntu|csu-bioinfo|legacy host|host build|"
        r"on this host|live[- ]tested|live box|live[- ]verified)")
    for field in fields:
        m = jargon.search(field)
        need(m is None,
             "metadata contains host/internal jargon: %r" % (m.group(0) if m else ""))
    # isofox memory headroom guard.
    mm = re.search(r"(?m)^isofox_mem_mb\s*=\s*(\d+)", main_text)
    rm = re.search(r'name = "isofox_call".*?memory = "(\d+)M"',
                   rules.get("isofox_call", {}).get("block", ""), re.S)
    need(mm is not None and rm is not None,
         "cannot parse isofox_mem_mb or isofox_call memory declaration")
    if mm and rm:
        heap = int(mm.group(1))
        alloc = int(rm.group(1))
        need(alloc - heap >= 4096,
             "isofox_call memory %dM lacks >=4GB headroom over %dMB heap" %
             (alloc, heap))
        need(("%dM" % alloc) in " ".join(reqs),
             "metadata requirements should mention isofox_call memory %dM" % alloc)
    return errs

GATED_AUDIT_FAMILY_TOKENS = (
    "purple", "amber", "cobalt", "FACETS", "gridss", "BRASS", "linx",
    "igcaller", "jasmine", "sage", "deepvariant", "pindel", "octopus",
    "UnifiedGeniTyper", "Battenberg", "ecDNA", "VirusScan", "conpair",
)
GATED_AUDIT_BLOCKER_TOKENS = (
    "hmftools.sif", "facets-suite", "hmf_pipeline_resources",
    "snp-pileup", "conpair_latest.sif", "gridss2", "brass634",
    "jasminesv", "igcaller-1.2.1.simg",
)
GATED_AUDIT_ABSENT_UPSTREAM_RULES = (
    "paired_amber", "paired_cobalt", "paired_purple", "unpaired_amber",
    "unpaired_cobalt", "unpaired_purple", "CNA_snp_pileup_nor",
    "CNA_snp_pileup_tum", "pon_facetsCH", "facets_pileup",
    "facets_calling", "facets_gene_cna", "facets_annotate_maf",
    "SV_gridss", "SV_gridss_filter", "gridss_rename_tumor", "SV_brass",
    "SV_brass_bamstat", "brass_cnv", "brass_pre_merge", "brass_ascat",
    "paired_linx", "report_linx", "SV_igcaller", "jasmine_merge",
    "gridss_pre_merge", "manta_pre_merge", "delly_pre_merge",
    "svaba_pre_merge", "SV_sansa_merge", "paired_sage", "pave_anno_sage",
    "sage_filter_pass", "paired_pave_filter_pass", "paired_sage_germline",
    "sage_germline_filter_pass", "deepvariant_somatic_call",
    "deepvariant_filter_germline", "deepvariant_filter_somatic",
    "deepvariant_call", "unpaird_deepvariant_call", "deepvariant_norm",
    "octopus_call_paired", "octopus_paired_somatic",
    "octopus_paired_germline", "octopus_call_tumor_only", "unpaired_PI_call",
    "PI_ggz_unpaired", "build_unpaired_fake_bam",
    "cgppindel_filter_somatic_unpaired", "cgppindel_filter_somatic",
    "call_variants_UnifiedGenoTyper",
    "unpaired_call_variants_UnifiedGenoTyper", "CNA_Battenberg",
    "CNA_Battenberg_v2", "CNA_Battenberg_combine",
    "CNA_Battenberg_ABSOLUTE_GISTIC", "battenberg_call", "ampliconsuite",
    "virusbreakend", "conpair_pileup", "conpair_concordance",
    "conpair_contamination", "conpair",
)
GATED_AUDIT_SECTIONS = (
    "## Excluded CNV/SV/resource families",
    "## Dry-run gate matrix",
    "## Executed offline gated branches",
    "## Historical end-to-end + current dry-run plan",
    "## Plan + static only",
    "## Aggregator sentinels",
    "## Conclusion for issue #9",
)


def gated_audit_contract_errors(rules, meta=None, docs_text=None,
                                not_ported_text=None, fidelity_text=None):
    """Issue #9 audit contract: every gated rule is inventoried, the excluded
    CNV/SV/resource families are documented consistently, and none of their
    upstream rules leaks into the port."""
    errs = []

    def need(cond, msg):
        if not cond:
            errs.append(msg)

    if meta is None:
        meta = json.loads((ROOT / "metadata.json").read_text())
    if docs_text is None:
        docs_text = (ROOT / "docs/gated_branch_audit.md").read_text()
    if not_ported_text is None:
        not_ported_text = (ROOT / "docs/not_ported.md").read_text()
    if fidelity_text is None:
        fidelity_text = (ROOT / "docs/fidelity.md").read_text()

    for section in GATED_AUDIT_SECTIONS:
        need(section in docs_text,
             "docs/gated_branch_audit.md missing section: %s" % section)

    gated = sorted(n for n, r in rules.items()
                   if re.search(r"(?m)^when\s*=", r.get("block", "")))
    missing = [n for n in gated if ("`%s`" % n) not in docs_text]
    need(not missing,
         "docs/gated_branch_audit.md missing gated rule inventory: %s" %
         ", ".join(missing[:8]) + (" ..." if len(missing) > 8 else ""))

    meta_excluded = "\n".join(meta.get("excluded", []))
    meta_na = "\n".join(meta.get("not_applicable", []))
    for token in GATED_AUDIT_FAMILY_TOKENS:
        for label, text in (
                ("metadata.json excluded", meta_excluded),
                ("docs/not_ported.md", not_ported_text),
                ("docs/fidelity.md", fidelity_text),
                ("docs/gated_branch_audit.md", docs_text)):
            need(token in text,
                 "%s must document excluded #9 family token %s" %
                 (label, token))
    for token in GATED_AUDIT_BLOCKER_TOKENS:
        need(token in docs_text,
             "docs/gated_branch_audit.md must record upstream blocker %s" %
             token)
    for name in GATED_AUDIT_ABSENT_UPSTREAM_RULES:
        need(name not in rules,
             "excluded #9 upstream rule %s must not be ported" % name)
        need(("`%s`" % name) in docs_text,
             "docs/gated_branch_audit.md must name excluded upstream rule %s" %
             name)
    need("sansa-annotation" not in meta_na and "SV_sansa" not in meta_na,
         "metadata not_applicable must not list ported sansa/SVAnnotate rules")

    # Documentation counts must agree with the authoritative manifest.
    from check_exec_trace import load_manifest
    manifest = load_manifest()
    counts = manifest.get("counts", {})
    gated_executed = 0
    for name, entry in manifest.get("rules", {}).items():
        if entry.get("category") != "executed" or name not in rules:
            continue
        if re.search(r'(?m)^when\s*=', rules[name].get("block", "")):
            gated_executed += 1
    ungated_executed = counts.get("executed", 0) - gated_executed
    expected_line = (
        "**%d executed rules** (%d gated + %d ungated), **%d** historical "
        "end-to-end + plan, **%d** plan + static, **%d** aggregator sentinels" % (
            counts.get("executed", 0), gated_executed, ungated_executed,
            counts.get("historical", 0), counts.get("plan_static", 0),
            counts.get("aggregator", 0)))
    need(expected_line in docs_text,
         "docs/gated_branch_audit.md counts must match manifest: expected %r" %
         expected_line)
    for heading in (
            "## Executed offline gated branches (%d)" % gated_executed,
            "## Historical end-to-end + current dry-run plan (%d)" %
            counts.get("historical", 0),
            "## Plan + static only (%d)" % counts.get("plan_static", 0),
            "## Aggregator sentinels (%d)" % counts.get("aggregator", 0)):
        need(heading in docs_text,
             "docs/gated_branch_audit.md missing manifest-consistent heading: %s" %
             heading)
    return errs


def main():
    meta = json.loads((ROOT / "metadata.json").read_text())
    rules = parse_rules()

    # ---- no container directives; all env specs are repo-local ------------
    check_no_container_directives()

    # ---- metadata.json schema / scope -------------------------------------
    check(len(rules) == 207, "expected 207 rule definitions, parsed %d" % len(rules))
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
        ("caveman", "envs/caveman.yaml"),
    ]:
        entry = next((t for t in tools if t.lower().startswith(prefix)), None)
        check(entry is not None and needle in entry,
              "metadata tools entry for %s should mention %s (got %r)" % (prefix, needle, entry))

    desc = meta.get("description", "")
    check("WGS" in desc and "RNA" in desc and "draft" in desc,
          "metadata description should qualify WGS and draft RNA coverage")
    for e in metadata_contract_errors(meta, rules, main_text=(ROOT / "main.oxoflow").read_text()):
        check(False, e)
    for e in excluded_docs_contract_errors():
        check(False, e)
    for e in gated_audit_contract_errors(rules, meta):
        check(False, e)
    from check_exec_trace import manifest_errors
    for e in manifest_errors(rules):
        check(False, e)
    for e in readme_contract_errors(rules):
        check(False, e)
    for e in outputs_tree_errors(rules):
        check(False, e)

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
    # All rules, including the opt-in CNV fallback paths, run under strict
    # mode so real tool failures are never masked by a catch-all.
    exempt = set()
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

    # ---- TRUST4 one-time setup + read-only pair consumer -----------------
    check("TRUST4_setup" in rules, "missing TRUST4_setup rule")
    setup_shell = rules["TRUST4_setup"]["shell"] if "TRUST4_setup" in rules else ""
    pair_shell = rules["TRUST4_TBCR"]["shell"]
    pin = "54967e39f73f393b0c4cab460d45f7133a15518e"
    check(pin in setup_shell, "TRUST4_setup shell must pin commit " + pin)
    check('TRUST4_COMMIT="%s"' % pin in setup_shell,
          "TRUST4_setup PIN variable mismatch")
    check("checkout --detach" in setup_shell,
          "TRUST4_setup must check out the pinned commit")
    check("github.com/liulab-dfci/TRUST4.git" in setup_shell,
          "TRUST4_setup clone URL changed")
    check("offline" in setup_shell.lower() or "unavailable" in setup_shell.lower(),
          "TRUST4_setup lacks an explicit offline/network failure message")
    check("set -euo pipefail" in setup_shell, "TRUST4_setup lacks set -euo pipefail")
    check("git clone" not in pair_shell and "checkout --detach" not in pair_shell,
          "TRUST4_TBCR must not clone/checkout a shared directory at pair runtime")
    check("input.setup" in pair_shell and "TRUST4.ready" in rules["TRUST4_TBCR"]["block"],
          "TRUST4_TBCR must depend on the one-time TRUST4_setup marker")
    for name, r in rules.items():
        if name == "TRUST4_setup":
            continue
        check("git clone" not in r["shell"],
              "%s contains git clone; TRUST4 setup must be a dedicated one-time rule" % name)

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

    # ---- configManta / configureStrelka stale runDir cleanup ------------
    for name, r in rules.items():
        if any(tool in r["shell"] for tool in CONFIG_TOOLS):
            check(name in CONFIG_DIR_RULES,
                  "%s invokes a config-only Manta/Strelka tool but is not in CONFIG_DIR_RULES" % name)
    for name in sorted(CONFIG_DIR_RULES):
        check(name in rules, "missing config-only rule " + name)
    check_config_dir_cleanup_mock(rules)

    # ---- fixture size (no multi-MB committed references) -----------------
    big = ROOT / "test/fixtures/refs/annotations/1000G_phase1.snps.high_confidence.hg38_chr21.vcf.gz"
    check(not big.exists(), "unused 23 MB 1000G known-sites fixture must not be committed")
    max_fixture = 1024 * 1024
    for p in (ROOT / "test/fixtures").rglob("*"):
        if p.is_file():
            check(p.stat().st_size <= max_fixture,
                  "fixture exceeds 1 MB: %s (%d bytes)" % (p.relative_to(ROOT), p.stat().st_size))

    # ---- audit-fix guards (shared staging, fail-closed CNV, merge, RNA) --
    for e in audit_guard_errors(rules):
        check(False, e)

    if ERRORS:
        for e in ERRORS:
            print("FAIL: " + e)
        return 1
    print("PASS: static checks (%d rules)" % len(rules))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
