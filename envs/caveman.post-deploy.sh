#!/usr/bin/env bash
# Build the pinned cgpCaVEManWrapper 1.15.3 stack into a conda environment
# created from envs/caveman.yaml.
#
# There are no bioconda/conda-forge packages for cgpCaVEManWrapper,
# cgpCaVEManPostProcessing or the CaVEMan core binary (and the image's base
# PCAP-core 4.4.0 is newer than bioconda perl-pcap 3.5.2), so this script
# builds them from pinned upstream commit archives (SHA-256 verified), plus
# the CPAN modules that conda does not package. The environment spec provides
# the compilers, Perl runtime deps, htslib/bedtools/vcftools and curl.
#
# Usage: envs/caveman.post-deploy.sh [PREFIX]
#   PREFIX defaults to $CONDA_PREFIX. Set CAVEMAN_FORCE=1 to rebuild over an
#   existing install. This script is NOT run by oxo-flow's conda backend;
#   run it once after creating the hashed env (the benchmark env-prebuild
#   has no post-deploy hook).
set -euo pipefail

PREFIX=${1:-${CONDA_PREFIX:-}}
if [ -z "$PREFIX" ] || [ ! -x "$PREFIX/bin/perl" ]; then
  echo "usage: $0 <conda-prefix> (or run inside the envs/caveman.yaml env)" >&2
  exit 2
fi
PREFIX=$(cd "$PREFIX" && pwd)
export PATH="$PREFIX/bin:$PATH"
export PERL5LIB="$PREFIX/lib/perl5${PERL5LIB:+:$PERL5LIB}"

if [ "${CAVEMAN_FORCE:-0}" != "1" ] && [ -x "$PREFIX/bin/caveman" ] \
   && [ -x "$PREFIX/bin/cgpFlagCaVEMan.pl" ] \
   && [ -f "$PREFIX/lib/perl5/Sanger/CGP/Caveman.pm" ]; then
  echo "[caveman] pinned stack already installed in $PREFIX (CAVEMAN_FORCE=1 to rebuild)"
  exit 0
fi

CPU=${BUILD_JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}
[ "$CPU" -gt 6 ] && CPU=6

CC_BIN=""
for c in "$PREFIX/bin/x86_64-conda-linux-gnu-gcc" "$PREFIX/bin/gcc"; do
  if [ -x "$c" ]; then CC_BIN="$c"; break; fi
done
[ -n "$CC_BIN" ] || CC_BIN=$(command -v gcc || true)
if [ -z "$CC_BIN" ]; then
  echo "[caveman] ERROR: gcc not found in $PREFIX/bin or on PATH" >&2
  exit 1
fi
export CC="$CC_BIN"

WORK=$(mktemp -d "${TMPDIR:-/tmp}/caveman-post-deploy.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
echo "[caveman] building pinned stack in $PREFIX (work=$WORK, jobs=$CPU)"

# --- pinned sources (commit archives + CPAN tarballs) ----------------------
WRAPPER_COMMIT=d3cf592e80d214b35a978ab13ffbee3702c8a661  # tag 1.15.3
POSTPROC_COMMIT=fcf4cead09fd7c7803f97ec1f41ea7fefd571ede # tag 1.8.9
CAVEMAN_COMMIT=ae7246f73890b5d22df87dd9c3f41d158e464687  # tag 1.14.1
PCAP_COMMIT=e57b690ea6a449f5b2f4a1eedc73a6df0f7a5a71     # tag 4.4.0

fetch() {  # <url> <sha256> <dest>
  echo "[caveman] fetch $(basename "$3")" >&2
  curl -fsSL --retry 5 --retry-delay 3 -o "$3" "$1"
  printf '%s  %s\n' "$2" "$3" | sha256sum -c - >/dev/null
}

fetch "https://github.com/cancerit/PCAP-core/archive/$PCAP_COMMIT.tar.gz" \
      "9634a26440edcac9ea70992a3f4d5a9844ae5d5d5be009418346c04eb82ea10f" \
      "$WORK/pcap.tar.gz"
fetch "https://github.com/cancerit/cgpCaVEManPostProcessing/archive/$POSTPROC_COMMIT.tar.gz" \
      "ebbd24b170ed9ce69aacfb53f9fcf2580202ba64b1666e6bd82fd3c54961242c" \
      "$WORK/postproc.tar.gz"
fetch "https://github.com/cancerit/CaVEMan/archive/$CAVEMAN_COMMIT.tar.gz" \
      "5f1e2fb555087bda0639809d2ff0d9d5d4fd2173038854a797ec2ca07fb3f30e" \
      "$WORK/caveman.tar.gz"
fetch "https://github.com/cancerit/cgpCaVEManWrapper/archive/$WRAPPER_COMMIT.tar.gz" \
      "faf7aea92f32ced0b473b00990e8a8ddf160393a82d44b5683ab3a56e05c649d" \
      "$WORK/wrapper.tar.gz"
fetch "https://github.com/samtools/htslib/releases/download/1.3.2/htslib-1.3.2.tar.bz2" \
      "b9b19e6164769449adf8d050f8976f6265dc844f17a11ff2dca5e821385d0347" \
      "$WORK/htslib.tar.bz2"
fetch "https://downloads.sourceforge.net/project/linasm/linasm-1.13%28stable%29.tar.gz" \
      "91aa445dfbdd27f69c6e7f3bab359b962ce1f32ef94da65922f4409efd478a27" \
      "$WORK/linasm.tar.gz"
# CPAN modules absent from conda-forge/bioconda:
fetch "https://cpan.metacpan.org/authors/id/D/DA/DANKOGAI/Attribute-Util-1.07.tar.gz" \
      "077027cf34f23aa9183b799864afe5d13ea0bec813f07ec1a326f956086ae9fc" \
      "$WORK/Attribute-Util-1.07.tar.gz"
fetch "https://cpan.metacpan.org/authors/id/S/SH/SHLOMIF/Config-IniFiles-3.003000.tar.gz" \
      "4f6f8eb0c4efbc9398a0f1ef0c97fb7704eee4ccd90af1a31dda32854aa81164" \
      "$WORK/Config-IniFiles-3.003000.tar.gz"
fetch "https://cpan.metacpan.org/authors/id/B/BI/BINGOS/Term-UI-0.50.tar.gz" \
      "60bfdd6d4c158b88d370133fc65b20485a36a45b12d906000b81c78ca524163d" \
      "$WORK/Term-UI-0.50.tar.gz"
fetch "https://cpan.metacpan.org/authors/id/B/BI/BINGOS/Log-Message-0.08.tar.gz" \
      "bd697dd62aaf26d118e9f0a0813429deb1c544e4501559879b61fcbdfe99fe46" \
      "$WORK/Log-Message-0.08.tar.gz"
fetch "https://cpan.metacpan.org/authors/id/B/BI/BINGOS/Log-Message-Simple-0.10.tar.gz" \
      "aa12d1a4c0ac260b94d448fa01feba242a8a85cb6cbfdc66432e3b5b468add96" \
      "$WORK/Log-Message-Simple-0.10.tar.gz"

extract() {  # <tarball> <dir>
  mkdir -p "$2"
  case "$1" in
    *.tar.gz) tar -xzf "$1" -C "$2" --strip-components=1 ;;
    *.tar.bz2) tar -xjf "$1" -C "$2" --strip-components=1 ;;
    *) echo "[caveman] unsupported archive $1" >&2; exit 1 ;;
  esac
}

perl_install() {  # <dir> [extra Makefile.PL args]
  local dir="$1"; shift || true
  ( cd "$dir" && "$PREFIX/bin/perl" Makefile.PL INSTALL_BASE="$PREFIX" "$@" >/dev/null \
    && make >/dev/null && make install >/dev/null )
}

# --- CPAN modules missing from conda ---------------------------------------
for t in Attribute-Util-1.07 Config-IniFiles-3.003000 Term-UI-0.50 \
         Log-Message-0.08 Log-Message-Simple-0.10; do
  d="$WORK/${t%-*}"
  extract "$WORK/$t.tar.gz" "$d"
  echo "[caveman] install CPAN $t" >&2
  perl_install "$d"
done

# --- linasm 1.13 + htslib 1.3.2 (CaVEMan core build inputs) ----------------
extract "$WORK/linasm.tar.gz" "$WORK/linasm"
echo "[caveman] build linasm 1.13" >&2
( cd "$WORK/linasm" && make -j"$CPU" prefix="$PREFIX" >/dev/null \
  && make prefix="$PREFIX" install >/dev/null )

extract "$WORK/htslib.tar.bz2" "$WORK/htslib"
echo "[caveman] build htslib 1.3.2" >&2
( cd "$WORK/htslib" \
  && CPPFLAGS="-I$PREFIX/include" LDFLAGS="-L$PREFIX/lib -Wl,-rpath,$PREFIX/lib" \
     ./configure --disable-libcurl --disable-plugins >/dev/null \
  && make -j"$CPU" >/dev/null )

# --- CaVEMan core 1.14.1 ---------------------------------------------------
extract "$WORK/caveman.tar.gz" "$WORK/caveman"
echo "[caveman] build CaVEMan 1.14.1" >&2
(
  cd "$WORK/caveman"
  make prefix="$PREFIX" HTSLIB="$WORK/htslib" make_bin make_htslib_tmp >/dev/null
  make -j"$CPU" prefix="$PREFIX" HTSLIB="$WORK/htslib" CC="$CC" \
       LFLAGS="-L./caveman_tmp -L$PREFIX/lib -Wl,-rpath,$PREFIX/lib" \
       ./bin/caveman >/dev/null
  cp bin/caveman "$PREFIX/bin/caveman"
  cp scripts/mergeCavemanResults "$PREFIX/bin/mergeCavemanResults"
  chmod 755 "$PREFIX/bin/caveman" "$PREFIX/bin/mergeCavemanResults"
)

# --- PCAP-core 4.4.0, post-processing 1.8.9, wrapper 1.15.3 ----------------
extract "$WORK/pcap.tar.gz" "$WORK/pcap"
echo "[caveman] install PCAP-core 4.4.0" >&2
perl_install "$WORK/pcap"

extract "$WORK/postproc.tar.gz" "$WORK/postproc"
echo "[caveman] install cgpCaVEManPostProcessing 1.8.9" >&2
perl_install "$WORK/postproc"

extract "$WORK/wrapper.tar.gz" "$WORK/wrapper"
echo "[caveman] install cgpCaVEManWrapper 1.15.3" >&2
perl_install "$WORK/wrapper"

# Point every installed tool at the env's own Perl (mergeCavemanResults is
# copied from the source tar and ships a /usr/bin/perl shebang; MakeMaker
# fixes the others, but normalise all of them defensively).
for s in "$PREFIX/bin/mergeCavemanResults" "$PREFIX/bin/caveman.pl" \
         "$PREFIX/bin/cgpFlagCaVEMan.pl"; do
  [ -f "$s" ] && sed -i "1s|^#!.*perl.*|#!$PREFIX/bin/perl|" "$s"
done

# --- verification ----------------------------------------------------------
for b in caveman mergeCavemanResults caveman.pl cgpFlagCaVEMan.pl \
         cgpAppendIdsToVcf.pl cgpVCFSplit.pl bgzip tabix bedtools vcf-concat vcf-sort; do
  command -v "$b" >/dev/null 2>&1 || {
    echo "[caveman] ERROR: $b missing after install" >&2; exit 1; }
done
"$PREFIX/bin/perl" -MSanger::CGP::Caveman -e 'exit($Sanger::CGP::Caveman::VERSION eq "1.15.3" ? 0 : 1)'
"$PREFIX/bin/perl" -MSanger::CGP::CavemanPostProcessing -e 'exit($Sanger::CGP::CavemanPostProcessing::VERSION eq "1.8.9" ? 0 : 1)'
"$PREFIX/bin/perl" -c "$PREFIX/bin/caveman.pl" >/dev/null
"$PREFIX/bin/perl" -c "$PREFIX/bin/cgpFlagCaVEMan.pl" >/dev/null
echo "[caveman] OK: pinned 1.15.3 stack installed in $PREFIX"
