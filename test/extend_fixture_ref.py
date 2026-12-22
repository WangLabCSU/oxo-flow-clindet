#!/usr/bin/env python3
"""Extend the mini fixture reference with a second contig (chrX).

arriba filters intra-chromosomal events at ~300-700 bp distance as
deletions, so the single-contig 922 bp fixture can never produce a
reported fusion (observed with the real tools: exit 0 but zero rows
in the fusion TSV).  A second contig lets generate_rna_fusions.py build genuine
inter-chromosomal chimeric reads (chr21 donor -> chrX acceptor).

Regenerates, in place:
  - test/fixtures/refs/sequence/Homo_sapiens_assembly38_chr21.fasta
  - .../Homo_sapiens_assembly38_chr21.fasta.fai   (offsets recomputed)
  - .../Homo_sapiens_assembly38_chr21.dict        (SAM header rewritten)
  - test/fixtures/refs/annotations/mini_chr21.gtf (mini_gene3 on chrX)
  - test/fixtures/refs/annotations/arriba_protein_domains_mini.gff3
    (domain on mini_gene3)

The chrX sequence is the reverse of chr21, which keeps the two contigs
distinguishable but equally "genomic-looking".

Usage: python3 test/extend_fixture_ref.py
"""
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SEQ_DIR = ROOT / "test/fixtures/refs/sequence"
ANN_DIR = ROOT / "test/fixtures/refs/annotations"
FASTA = SEQ_DIR / "Homo_sapiens_assembly38_chr21.fasta"

COMPL = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    seqs, name = [], None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name:
                seqs.append((name, "".join(chunks)))
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if name:
        seqs.append((name, "".join(chunks)))
    return seqs


def main() -> None:
    seqs = read_fasta(FASTA)
    names = [n for n, _ in seqs]
    if names == ["chr21"]:
        chr21 = seqs[0][1]
        # chrX must NOT be derivable from chr21: a revcomp contig makes
        # the fusion mates align back to chr21 (verified: R2 mapped 150M to
        # chr21, the chimeric side hard-clipped, arriba saw no split
        # reads). Seeded random keeps it reproducible and unalignable
        # from the chr21 reads. SEED 43, NOT 42: the fixture's chr21 is
        # itself the output of random.Random(42) from an earlier fixture
        # session — seed 42 reproduced chr21 byte-for-byte (verified: two
        # identical contigs, STAR spliced the fusion reads on chr21).
        # chrX is 20kb so the fusion mates can sit >10kb from the
        # junction: arriba discards closer same-contig evidence as
        # read-through fragments (verified: 1605 -> 4 alignments, zero rows).
        rng = random.Random(43)
        chrX = "".join(rng.choice("ACGT") for _ in range(20000))
    elif names == ["chr21", "chrX"]:
        chr21, chrX = seqs[0][1], seqs[1][1]
    else:
        raise SystemExit(f"unexpected contigs: {names}")

    # --- fasta + fai + dict -------------------------------------------------
    # Offsets and M5 must be DERIVED from the exact bytes on disk: a
    # hand-computed fai offset that ignored the 60 bp line wrapping made
    # GATK read garbage at chrX ("IllegalArgumentException: Negative
    # position", verified with the real tool).
    import hashlib

    body, block_start, fai_lines = [], 0, []
    dict_lines = ["@HD\tVN:1.6\tSO:unsorted"]
    for n, s in (("chr21", chr21), ("chrX", chrX)):
        block = f">{n}\n" + "\n".join(s[i : i + 60]
                                      for i in range(0, len(s), 60)) + "\n"
        # The fai offset must point at the first sequence BASE, i.e. past
        # the header — pointing at the header itself makes every consumer
        # read ">chrX" as sequence (verified: GATK 'Negative position').
        header_len = len(n) + 2  # ">" + name + "\n"
        fai_lines.append(f"{n}\t{len(s)}\t{block_start + header_len}\t60\t61")
        dict_lines.append(
            f"@SQ\tSN:{n}\tLN:{len(s)}\tM5:{hashlib.md5(s.encode()).hexdigest()}")
        body.append(block)
        block_start += len(block)
    FASTA.write_text("".join(body))
    (SEQ_DIR / "Homo_sapiens_assembly38_chr21.fasta.fai").write_text(
        "\n".join(fai_lines) + "\n")
    (SEQ_DIR / "Homo_sapiens_assembly38_chr21.dict").write_text(
        "\n".join(dict_lines) + "\n")

    # --- GTF: mini_gene3 on chrX (idempotent). Gene-scale sized, NOT
    # contig-spanning: a whole-contig gene makes every breakpoint sit at
    # a "gene boundary" and arriba classifies the events as end-to-end
    # in-vitro artifacts, filtering them all (verified: remaining=1 ->
    # 'end-to-end fusions with low support' -> 0).
    gtf = ANN_DIR / "mini_chr21.gtf"
    text = gtf.read_text()
    if "mini_gene3" not in text:
        gtf.write_text(text + (
            'chrX\tmini\tgene\t400\t700\t.\t+\t.\tgene_id "mini_gene3"; '
            'gene_name "MINI3";\n'
            'chrX\tmini\ttranscript\t400\t700\t.\t+\t.\tgene_id "mini_gene3"; '
            'transcript_id "mini_gene3_t1"; gene_name "MINI3";\n'
            'chrX\tmini\texon\t400\t700\t.\t+\t.\tgene_id "mini_gene3"; '
            'transcript_id "mini_gene3_t1"; exon_number "1"; gene_name "MINI3";\n'))

    # --- protein domains: a domain on mini_gene3 (idempotent) ---------------
    pd = ANN_DIR / "arriba_protein_domains_mini.gff3"
    text = pd.read_text()
    if "mini_gene3" not in text:
        pd.write_text(text + (
            'chrX\tpfam\tprotein_domain\t400\t700\t0\t+\t.\t'
            'Name=mini_domain3;color=#00FF00;gene_id=mini_gene3;'
            'gene_name=MINI3;protein_domain_id=PF00003\n'))

    print("chr21:", len(chr21), "chrX:", len(chrX))
    print("fasta/fai/dict/gtf/protein_domains updated")


if __name__ == "__main__":
    main()
