# Ported from upstream zyllifeworld/clindet @ 582a9131
# workflow/common/scripts/merge_caller_vcfs.py (attribution in NOTICE.md),
# with the following fixes:
#   - multiallelic callers are split into one biallelic record per ALT
#     (alt-specific AD/GT/INFO projection) instead of being silently dropped;
#   - explicit --param tumor_sample/normal_sample drive sample selection
#     (alias matching for TUMOR/NORMAL callers, no positional guessing);
#   - CALLER_FILTERS, CALLER_QUALS, CONSENSUS_PASS, TUMOR_SAMPLE and
#     NORMAL_SAMPLE provenance are populated and the output FILTER reflects
#     consensus PASS/CALLER_FILTERED;
#   - atomic output replacement and stale-output cleanup.
# Driven under oxo-flow via scripts/smk.py.
from collections import defaultdict
from typing import List, Optional, Tuple
import os
import re
import sys
from pathlib import Path

import pysam


def _snakemake_param(name, default=None):
    try:
        if name in snakemake.params:
            value = snakemake.params[name]
            if isinstance(value, list):
                value = value[0] if value else ""
            if value is None:
                return default
            return value
    except Exception:
        pass
    return default


vcf_inputs = [str(v) for v in snakemake.input.vcfs]
caller_names = [Path(vcf).stem for vcf in vcf_inputs]
caller_to_vcf = dict(zip(caller_names, vcf_inputs))

# Explicit canonical sample names from the workflow (e.g. {pair_id}_T /
# {pair_id}_NC). Empty/omitted normal_sample means tumor-only (unpaired).
tumor_sample_name = _snakemake_param("tumor_sample", None) or None
normal_sample_name = _snakemake_param("normal_sample", None) or None

merged_vcf = snakemake.output.merged_vcf
out_path = Path(str(merged_vcf))
out_path.parent.mkdir(parents=True, exist_ok=True)
try:
    if out_path.exists() or out_path.is_symlink():
        out_path.unlink()
except OSError:
    pass


def _classify_caller(caller_name: str) -> str:
    """Map caller name to a strategy tag for AD/DP extraction."""
    c = caller_name.lower()
    if c.startswith("muse"):
        return "muse"
    if c.startswith("mutect"):
        return "mutect"
    if c.startswith("varscan"):
        return "varscan"
    if c.startswith("cgppindel"):
        return "cgppindel"
    if c.startswith("caveman"):
        return "caveman"
    if "strelka" in c:
        return "strelka"
    if "somaticsniper" in c:
        return "somaticsniper"
    return "generic"


caller_strategies = {caller: _classify_caller(caller) for caller in caller_names}

variant_master = {}
variant_callers = defaultdict(set)
variant_filters = defaultdict(dict)
variant_quals = defaultdict(dict)
variant_sampledata = defaultdict(dict)     # key -> caller -> {"tumor": {...}, "normal": {...}}
variant_infos = defaultdict(dict)          # key -> caller -> projected INFO dict

RESERVED_INFO = {
    "CALLER", "CALLERS", "NCALLERS",
    "CALLER_FILTERS", "CALLER_QUALS",
    "CONSENSUS_PASS", "TUMOR_SAMPLE", "NORMAL_SAMPLE"
}


def get_filter_string(rec):
    """Return the raw FILTER string, using '.' when no filter was applied."""
    filt = list(rec.filter.keys())
    return "." if not filt else ";".join(filt)


def get_qual_string(rec):
    return "." if rec.qual is None else str(rec.qual)


def _is_pass_filter(value):
    return value in ("PASS", ".", "", "pass")


def ensure_header(header):
    info_defs = {
        "CALLERS": (".", "String", "Variant callers supporting this variant"),
        "NCALLERS": (1, "Integer", "Number of supporting callers"),
        "CALLER_FILTERS": (".", "String", "Per-caller FILTER values, format caller:filter"),
        "CALLER_QUALS": (".", "String", "Per-caller QUAL values, format caller:qual"),
        "CONSENSUS_PASS": (1, "String", "Whether this variant passed consensus rule"),
        "TUMOR_SAMPLE": (1, "String", "Tumor sample name used in merged record"),
        "NORMAL_SAMPLE": (1, "String", "Normal sample name used in merged record"),
    }
    for key, (num, typ, desc) in info_defs.items():
        if key not in header.info:
            header.info.add(key, num, typ, desc)

    if "AD" not in header.formats:
        header.formats.add(
            "AD", "R", "Integer",
            "Final allele depths using component-wise maximum across callers"
        )
    if "AD_ALT" not in header.formats:
        header.formats.add("AD_ALT", number=1, type="Integer", description="variant allele depth only")
    if "DP" not in header.formats:
        header.formats.add(
            "DP", 1, "Integer",
            "Final depth using maximum across callers"
        )
    if "GT" not in header.formats:
        header.formats.add("GT", 1, "String", "Genotype")

    if "TDP" not in header.info:
        header.info.add("TDP", 1, "Integer", "Tumor depth (max across callers)")
    if "TVAF" not in header.info:
        header.info.add("TVAF", 1, "Float", "Tumor variant allele frequency")
    if "NDP" not in header.info:
        header.info.add("NDP", 1, "Integer", "Normal depth (max across callers)")
    if "NVAF" not in header.info:
        header.info.add("NVAF", 1, "Float", "Normal variant allele frequency")
    if "CALLER_FILTERED" not in header.filters:
        header.filters.add(
            "CALLER_FILTERED", None, None,
            "At least one supporting caller did not report PASS/."
        )


def infer_tumor_normal_names(vcf, tumor_hint=None, normal_hint=None):
    """Resolve tumor/normal sample columns without positional guessing.

    Exact configured names win; known somatic-caller aliases
    (TUMOR/TUMOUR/NORMAL/CONTROL, case-insensitive) are accepted next.
    Ambiguous two-sample headers fail closed instead of silently swapping
    VAF/AD/GT.
    """
    samples = list(vcf.header.samples)
    if not samples:
        # Site-only VCFs (e.g. unpaired lofreq output has no FORMAT/sample
        # columns) carry no per-sample counts; keep the records.
        return None, None
    if len(samples) > 2:
        raise ValueError("expected at most 2 sample columns, got: %s" % (samples,))
    if tumor_hint and not normal_hint and len(samples) > 1:
        raise ValueError(
            "tumor-only merge expects a single sample column (or none), got %s; "
            "pass --param normal_sample for paired VCFs" % (samples,)
        )

    def by_alias(candidates, kind):
        if len(candidates) == 1:
            return candidates[0]
        if len(candidates) > 1:
            raise ValueError("ambiguous %s sample columns: %s" % (kind, candidates))
        return None

    tumor = None
    normal = None
    if tumor_hint:
        if tumor_hint in samples:
            tumor = tumor_hint
        else:
            tumor = by_alias(
                [s for s in samples if "tumor" in s.lower() or "tumour" in s.lower()],
                "tumor",
            )
        if tumor is None:
            raise ValueError(
                "configured tumor sample %r not found in VCF samples %s"
                % (tumor_hint, samples)
            )

    if normal_hint:
        if normal_hint in samples:
            normal = normal_hint
        else:
            normal = by_alias(
                [s for s in samples if "normal" in s.lower() or "control" in s.lower()],
                "normal",
            )
        if normal is None:
            raise ValueError(
                "configured normal sample %r not found in VCF samples %s"
                % (normal_hint, samples)
            )

    if tumor is None:
        tumor = by_alias(
            [s for s in samples if "tumor" in s.lower() or "tumour" in s.lower()],
            "tumor",
        )
    if normal is None and normal_hint is None:
        normal = by_alias(
            [s for s in samples if "normal" in s.lower() or "control" in s.lower()],
            "normal",
        )

    if tumor is None and normal is None:
        if len(samples) == 1:
            tumor = samples[0]
        elif len(samples) == 2 and not tumor_hint and not normal_hint:
            # No configured names and no recognizable aliases: refuse to
            # guess by position (callers order samples differently).
            raise ValueError(
                "cannot determine tumor/normal samples from %s; pass "
                "--param tumor_sample and --param normal_sample" % (samples,)
            )
        elif len(samples) == 2:
            # Caller has one alias-resolved role; the other sample is the
            # remaining role only when it is unambiguous.
            raise ValueError("could not resolve both sample roles from %s" % (samples,))
        else:
            raise ValueError("no sample columns found in VCF")

    if tumor is not None and normal is not None and tumor == normal:
        raise ValueError("tumor and normal resolved to the same sample %r" % tumor)
    if len(samples) == 2 and tumor is not None and normal is None:
        normal = [s for s in samples if s != tumor][0]
    if len(samples) == 2 and normal is not None and tumor is None:
        tumor = [s for s in samples if s != normal][0]
    if len(samples) == 2 and tumor is not None and normal is not None:
        if {tumor, normal} != set(samples):
            raise ValueError(
                "resolved tumor/normal (%s, %s) do not match VCF samples %s"
                % (tumor, normal, samples)
            )
    if tumor is None and len(samples) == 1:
        tumor = samples[0]
    return tumor, normal


def _as_int_list(value):
    if value is None:
        return None
    if isinstance(value, str):
        if value in (".", ""):
            return None
        parts = value.split(",")
        out = []
        for p in parts:
            if p in (".", ""):
                return None
            out.append(int(float(p)))
        return out
    if isinstance(value, (tuple, list)):
        out = []
        for x in value:
            if x is None or x == ".":
                return None
            out.append(int(x))
        return out
    return [int(value)]


def _project_gt(gt, alt_index, n_alt):
    if gt is None:
        return None
    if n_alt <= 1:
        return tuple(gt) if isinstance(gt, (tuple, list)) else (gt,)
    out = []
    for allele in gt:
        if allele is None or allele == 0:
            out.append(allele)
        elif allele == alt_index + 1:
            out.append(1)
        else:
            out.append(None)
    return tuple(out)


def _project_info_value(rec, key, value, alt_index, n_alt):
    if n_alt <= 1:
        return value
    number = rec.header.info[key].number
    if number == "G":
        # Genotype-likelihood/vector fields need a full likelihood model to
        # project across ploidy/alleles; omit rather than write wrong values.
        return None
    if number not in ("A", "R"):
        return value
    if isinstance(value, (tuple, list)):
        seq = list(value)
    elif isinstance(value, str) and "," in value:
        seq = value.split(",")
    else:
        seq = [value]
    if number == "A":
        return seq[alt_index] if len(seq) == n_alt else None
    if len(seq) == 1 + n_alt:
        return (seq[0], seq[alt_index + 1])
    return None


def project_info(rec, alt_index, n_alt):
    out = {}
    for key in rec.info.keys():
        value = rec.info[key]
        projected = _project_info_value(rec, key, value, alt_index, n_alt)
        if projected is not None:
            out[key] = projected
    return out


def _extract_counts(rec, sample_name, caller, alt_index):
    """Extract per-ALT counts and projected GT from one sample column.

    Returns (ref_ad, alt_ad, dp, gt).
    """
    if sample_name is None or sample_name not in rec.samples:
        return None, None, None, None
    sample = rec.samples[sample_name]
    ref = rec.ref
    alts = list(rec.alts or [])
    n_alt = len(alts)
    idx = alt_index if alt_index is not None else 0
    strategy = caller_strategies.get(caller, "generic")

    gt = _project_gt(sample.get("GT"), idx, n_alt)

    dp = sample.get("DP")
    if dp in (None, "."):
        dp = None
    else:
        try:
            dp = int(dp)
        except (TypeError, ValueError):
            dp = None

    ad_raw = _as_int_list(sample.get("AD"))
    # 1) generic AD vector (Number=R or compatible: ref + per-alt depths)
    if ad_raw is not None and strategy != "varscan":
        if n_alt >= 1 and len(ad_raw) >= 1 + n_alt:
            ref_ad = ad_raw[0]
            alt_ad = ad_raw[1 + idx]
            total = sum(ad_raw)
            return ref_ad, alt_ad, dp if dp is not None else total, gt

    # 2) VarScan2: RD + AD (AD is the single ALT depth)
    if strategy == "varscan":
        rd = sample.get("RD")
        ad_alt = sample.get("AD")
        if rd not in (None, ".") and ad_alt not in (None, "."):
            try:
                rd_i = int(rd)
                alt_i = int(ad_alt)
                if n_alt <= 1 or idx == 0:
                    return rd_i, alt_i, dp if dp is not None else rd_i + alt_i, gt
                # A scalar VarScan AD cannot be attributed to a later ALT.
                return rd_i, None, dp, gt
            except (ValueError, TypeError):
                pass

    # 3) SomaticSniper: DP4
    if strategy == "somaticsniper" and n_alt == 1:
        dp4 = _as_int_list(sample.get("DP4"))
        if dp4 is not None and len(dp4) >= 4:
            ref_count = dp4[0] + dp4[1]
            alt_count = dp4[2] + dp4[3]
            return ref_count, alt_count, int(ref_count + alt_count), gt

    # 4) Strelka2
    if strategy == "strelka" and n_alt == 1:
        tar = _as_int_list(sample.get("TAR"))
        tir = _as_int_list(sample.get("TIR"))
        if tar is not None and tir is not None:
            return tar[0], tir[0], int(tir[0] + tar[0]), gt
        if alts:
            ref_tag = "%sU" % ref
            alt_tag = "%sU" % alts[0]
            refu = _as_int_list(sample.get(ref_tag))
            altu = _as_int_list(sample.get(alt_tag))
            if refu is not None and altu is not None:
                return refu[0], altu[0], dp, gt

    # 5) CgpPindel
    if strategy == "cgppindel" and n_alt == 1:
        pp = _as_int_list(sample.get("PP"))
        np_ = _as_int_list(sample.get("NP"))
        pr = _as_int_list(sample.get("PR"))
        nr = _as_int_list(sample.get("NR"))
        if pp is not None and np_ is not None and pr is not None and nr is not None:
            return int(pp[0] + np_[0]), int(pr[0] + nr[0]), dp, gt

    # 6) CaVEMan
    if strategy == "caveman" and n_alt == 1 and alts:
        faz = _as_int_list(sample.get("FAZ"))
        fcz = _as_int_list(sample.get("FCZ"))
        fgz = _as_int_list(sample.get("FGZ"))
        ftz = _as_int_list(sample.get("FTZ"))
        raz = _as_int_list(sample.get("RAZ"))
        rcz = _as_int_list(sample.get("RCZ"))
        rgz = _as_int_list(sample.get("RGZ"))
        rtz = _as_int_list(sample.get("RTZ"))
        if all(x is not None for x in (faz, fcz, fgz, ftz, raz, rcz, rgz, rtz)):
            base_depths = {
                "A": faz[0] + raz[0],
                "C": fcz[0] + rcz[0],
                "G": fgz[0] + rgz[0],
                "T": ftz[0] + rtz[0],
            }
            alt_ad = base_depths.get(alts[0])
            dp2 = int(sum(base_depths.get(a, 0) for a in ("A", "C", "G", "T")))
            ref_ad = dp2 - alt_ad if alt_ad is not None else None
            return ref_ad, alt_ad, dp2, gt

    if dp is not None:
        return None, None, dp, gt
    return None, None, None, gt


def extract_ad_dp_from_sample(rec, sample_name, caller, alt_index=None):
    """Backwards-compatible wrapper: returns (alt_ad, dp).

    For biallelic records alt_index defaults to the first ALT.
    """
    _ref, alt_ad, dp, _gt = _extract_counts(rec, sample_name, caller, alt_index or 0)
    return alt_ad, dp


def pick_max_vaf_caller(
    ad_list: List[Optional[int]],
    dp_list: List[Optional[int]],
) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    """Pick the caller with the largest tumor VAF (first on ties)."""
    if len(ad_list) != len(dp_list):
        raise ValueError("ad_list and dp_list must have the same length")

    best_index = None
    best_ad = None
    best_dp = None
    best_vaf = -1.0

    for i, (ad, dp) in enumerate(zip(ad_list, dp_list)):
        if ad is None or dp is None:
            continue
        if isinstance(ad, tuple):
            ad = ad[1] if len(ad) > 1 else ad[0]
        if ad == 0 and dp == 0:
            if best_index is None:
                best_index = i
                best_ad = 0
                best_dp = 0
            continue
        if dp == 0:
            continue
        vaf = ad / dp
        if vaf > best_vaf:
            best_vaf = vaf
            best_index = i
            best_ad = ad
            best_dp = dp

    return best_index, best_ad, best_dp


def pick_gt(sample_payloads):
    for payload in sample_payloads:
        gt = payload.get("GT")
        if gt is None:
            continue
        if isinstance(gt, (tuple, list)) and all(a is None for a in gt):
            continue
        return tuple(gt) if isinstance(gt, (tuple, list)) else (gt,)
    return None


def create_output_record(out_vcf, src):
    new_rec = out_vcf.new_record(
        contig=src["chrom"],
        start=src["start"],
        stop=src["stop"],
        id=src["id"],
        alleles=(src["ref"],) + tuple(src["alts"] or ()),
        qual=src["qual"],
    )
    for k, v in src["info"].items():
        if k in out_vcf.header.info and k not in RESERVED_INFO:
            try:
                new_rec.info[k] = v
            except Exception as exc:
                sys.stderr.write(
                    "WARNING: merge_caller_vcfs: could not copy INFO %s=%r: %s\n"
                    % (k, v, exc)
                )
    return new_rec


def _norm_ad(value):
    if isinstance(value, (tuple, list)):
        return value[1] if len(value) > 1 else value[0]
    return value


def _set_sample_fields(out_sample, payloads, ref_ad, alt_ad, dp):
    if out_sample is None:
        return
    gt = pick_gt(payloads)
    if gt is not None:
        out_sample["GT"] = gt
    if alt_ad is not None and dp is not None:
        alt_i = int(_norm_ad(alt_ad))
        ref_i = ref_ad if ref_ad is not None else max(int(dp) - alt_i, 0)
        out_sample["AD_ALT"] = alt_i
        out_sample["AD"] = (int(ref_i), alt_i)
    if dp is not None:
        out_sample["DP"] = int(dp)


def _build_output_header(template_header, input_headers, sample_names):
    header = pysam.VariantHeader()
    override_format_ids = {"AD", "AD_ALT", "DP", "GT"}
    override_info_ids = set(RESERVED_INFO) | {"TDP", "TVAF", "NDP", "NVAF"}
    for line in str(template_header).splitlines():
        if line.startswith("#CHROM") or line.startswith("##fileformat"):
            continue
        m = re.match(r"^##FORMAT=<ID=([^,>]+),", line)
        if m and m.group(1) in override_format_ids:
            continue
        m = re.match(r"^##INFO=<ID=([^,>]+),", line)
        if m and m.group(1) in override_info_ids:
            continue
        try:
            header.add_line(line)
        except ValueError:
            pass
    for vcf_header in input_headers:
        for filt_id in vcf_header.filters:
            if filt_id not in header.filters:
                filt_rec = vcf_header.filters[filt_id]
                description = getattr(filt_rec, "description", "") or ""
                try:
                    header.filters.add(filt_id, None, None, description)
                except ValueError:
                    pass
    ensure_header(header)
    # Preserve caller-specific INFO/FORMAT definitions from non-template
    # callers (VarDict STATUS/SSF/..., VarScan2/MuSE SOMATIC, Mutect2 TLOD...).
    # Reserved/overridden definitions already exist and win; first definition
    # wins on conflicting duplicates.
    for vcf_header in input_headers:
        for key in vcf_header.info:
            if key in override_info_ids or key in header.info:
                continue
            field = vcf_header.info[key]
            number = field.number if field.number is not None else "."
            try:
                header.info.add(key, number, field.type,
                                field.description or "")
            except (ValueError, TypeError) as exc:
                sys.stderr.write(
                    "WARNING: merge_caller_vcfs: could not add INFO header %s: %s\n"
                    % (key, exc)
                )
        for key in vcf_header.formats:
            if key in override_format_ids or key in header.formats:
                continue
            field = vcf_header.formats[key]
            number = field.number if field.number is not None else "."
            try:
                header.formats.add(key, number, field.type,
                                   field.description or "")
            except (ValueError, TypeError) as exc:
                sys.stderr.write(
                    "WARNING: merge_caller_vcfs: could not add FORMAT header %s: %s\n"
                    % (key, exc)
                )
    if sample_names:
        header.add_samples(sample_names)
    return header


# --------------------------------------------------------------------------
# Read all caller VCFs, splitting multiallelic records into one biallelic
# record per ALT allele with alt-specific INFO/FORMAT projection.
# --------------------------------------------------------------------------
input_vcfs = []
unified_tumor_name = None
unified_normal_name = None
unified_names_resolved = False

for caller, path in caller_to_vcf.items():
    vcf = pysam.VariantFile(path)
    input_vcfs.append(vcf)
    tumor_name, normal_name = infer_tumor_normal_names(
        vcf, tumor_hint=tumor_sample_name, normal_hint=normal_sample_name
    )
    if not unified_names_resolved:
        cand_tumor = tumor_sample_name or tumor_name
        cand_normal = normal_sample_name if normal_sample_name else normal_name
        if cand_tumor or cand_normal:
            unified_tumor_name = cand_tumor
            unified_normal_name = cand_normal
            unified_names_resolved = True

    for rec in vcf:
        alts = list(rec.alts or [])
        n_alt = len(alts)
        if n_alt == 0:
            targets = [(None, 0)]
        else:
            targets = [(i, alt) for i, alt in enumerate(alts)]
        for alt_index, alt in targets:
            n_proj = 1 if alt is not None else 0
            key = (rec.chrom, rec.pos, rec.ref, (alt,) if alt is not None else ())
            variant_callers[key].add(caller)
            variant_filters[key][caller] = get_filter_string(rec)
            variant_quals[key][caller] = get_qual_string(rec)

            proj_idx = alt_index if alt_index is not None else 0
            t_ref, t_alt, t_dp, t_gt = _extract_counts(rec, tumor_name, caller, proj_idx)
            n_ref, n_alt_ad, n_dp, n_gt = _extract_counts(rec, normal_name, caller, proj_idx)

            variant_sampledata[key][caller] = {
                "tumor": {"AD_ref": t_ref, "AD": t_alt, "DP": t_dp, "GT": t_gt},
                "normal": {"AD_ref": n_ref, "AD": n_alt_ad, "DP": n_dp, "GT": n_gt},
            }

            projected_info = project_info(
                rec, alt_index if alt_index is not None else 0, n_alt
            )
            variant_infos[key][caller] = projected_info
            if key not in variant_master:
                variant_master[key] = {
                    "chrom": rec.chrom,
                    "start": rec.start,
                    "stop": rec.stop,
                    "id": rec.id,
                    "ref": rec.ref,
                    "alts": (alt,) if alt is not None else (),
                    "qual": rec.qual,
                    "info": dict(projected_info),
                }

# Merge caller-specific INFO values from every supporting caller (first
# caller/value wins), so fields present only in a non-template caller (e.g.
# VarDict STATUS/SSF or Mutect2 TLOD) are not lost.
for key, src in variant_master.items():
    info = src["info"]
    for caller in caller_names:
        for k, v in variant_infos[key].get(caller, {}).items():
            if k not in info:
                info[k] = v

# Determine canonical output sample names and build the header.
if unified_tumor_name is None and unified_normal_name is None:
    raise ValueError("unable to resolve tumor/normal sample names from caller VCFs")
if unified_tumor_name and unified_normal_name and unified_tumor_name == unified_normal_name:
    raise ValueError("tumor and normal sample names are identical: %r" % unified_tumor_name)
output_samples = []
if unified_normal_name:
    output_samples.append(unified_normal_name)
if unified_tumor_name:
    output_samples.append(unified_tumor_name)

header = _build_output_header(
    input_vcfs[0].header, [v.header for v in input_vcfs], output_samples
)


def chrom_sort_key(chrom):
    order = {str(i): i for i in range(1, 23)}
    order.update({"X": 23, "Y": 24, "M": 25, "MT": 25})
    c = chrom.replace("chr", "")
    return order.get(c, 1000), chrom


sorted_keys = sorted(
    variant_master.keys(),
    key=lambda x: (chrom_sort_key(x[0]), x[1], x[2], x[3]),
)

out_path.parent.mkdir(parents=True, exist_ok=True)
tmp_path = out_path.with_name(out_path.name + ".tmp")
if tmp_path.exists():
    tmp_path.unlink()

try:
    with pysam.VariantFile(str(tmp_path), "w", header=header) as out_all:
        for key in sorted_keys:
            src_rec = variant_master[key]
            callers = sorted(variant_callers[key])
            ncallers = len(callers)

            rec = create_output_record(out_all, src_rec)
            rec.info["CALLERS"] = callers
            rec.info["NCALLERS"] = ncallers

            tumor_ads, tumor_dps, tumor_payloads, tumor_refs = [], [], [], []
            normal_ads, normal_dps, normal_payloads, normal_refs = [], [], [], []
            filter_values = []
            qual_values = []
            consensus_pass = True
            for caller in callers:
                payload = variant_sampledata[key][caller]
                tumor_payloads.append(payload["tumor"])
                normal_payloads.append(payload["normal"])
                tumor_ads.append(payload["tumor"]["AD"])
                tumor_dps.append(payload["tumor"]["DP"])
                tumor_refs.append(payload["tumor"].get("AD_ref"))
                normal_ads.append(payload["normal"]["AD"])
                normal_dps.append(payload["normal"]["DP"])
                normal_refs.append(payload["normal"].get("AD_ref"))
                fval = variant_filters[key][caller]
                qval = variant_quals[key][caller]
                filter_values.append("%s:%s" % (caller, fval.replace(";", "|")))
                qual_values.append("%s:%s" % (caller, qval))
                if not _is_pass_filter(fval):
                    consensus_pass = False

            best_index, final_tumor_ad, final_tumor_dp = pick_max_vaf_caller(
                ad_list=tumor_ads, dp_list=tumor_dps
            )
            final_tumor_ref = (
                tumor_refs[best_index]
                if best_index is not None and best_index < len(tumor_refs)
                else None
            )
            final_normal_ad = (
                normal_ads[best_index]
                if best_index is not None and best_index < len(normal_ads)
                else None
            )
            final_normal_dp = (
                normal_dps[best_index]
                if best_index is not None and best_index < len(normal_dps)
                else None
            )
            final_normal_ref = (
                normal_refs[best_index]
                if best_index is not None and best_index < len(normal_refs)
                else None
            )

            final_tumor_ad = _norm_ad(final_tumor_ad)
            final_normal_ad = _norm_ad(final_normal_ad)
            tvaf = None
            if final_tumor_ad is not None and final_tumor_dp:
                tvaf = final_tumor_ad / final_tumor_dp
            elif final_tumor_ad == 0 and final_tumor_dp == 0:
                tvaf = 0.0
            nvaf = None
            if final_normal_ad is not None and final_normal_dp not in (None, 0):
                nvaf = final_normal_ad / final_normal_dp

            out_tumor = rec.samples[unified_tumor_name] if unified_tumor_name in rec.samples else None
            out_normal = rec.samples[unified_normal_name] if unified_normal_name and unified_normal_name in rec.samples else None
            _set_sample_fields(out_tumor, tumor_payloads, final_tumor_ref, final_tumor_ad, final_tumor_dp)
            _set_sample_fields(out_normal, normal_payloads, final_normal_ref, final_normal_ad, final_normal_dp)

            if final_tumor_dp is not None:
                rec.info["TDP"] = int(final_tumor_dp)
            if tvaf is not None:
                rec.info["TVAF"] = round(tvaf, 6)
            if final_normal_dp is not None:
                rec.info["NDP"] = int(final_normal_dp)
            if nvaf is not None:
                rec.info["NVAF"] = round(nvaf, 6)

            rec.info["CALLER_FILTERS"] = ",".join(filter_values)
            rec.info["CALLER_QUALS"] = ",".join(qual_values)
            rec.info["CONSENSUS_PASS"] = "true" if consensus_pass else "false"
            rec.info["TUMOR_SAMPLE"] = unified_tumor_name or "."
            rec.info["NORMAL_SAMPLE"] = unified_normal_name or "."
            if consensus_pass:
                rec.filter.add("PASS")
            else:
                rec.filter.add("CALLER_FILTERED")
            out_all.write(rec)

    if not tmp_path.exists() or tmp_path.stat().st_size == 0:
        raise RuntimeError("merge_caller_vcfs produced an empty VCF: %s" % tmp_path)
    os.replace(str(tmp_path), str(out_path))
finally:
    if tmp_path.exists():
        try:
            tmp_path.unlink()
        except OSError:
            pass
