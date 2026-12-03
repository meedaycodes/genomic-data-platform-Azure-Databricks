"""Reference-build facts shared by the generator and the pipeline (guarantee Q1).

A position is only meaningful together with its reference build, so the build is
detected from each VCF's header and checked before the data is used.
"""

from __future__ import annotations

import re

# Contig lengths per (build, chromosome). The most reliable build signal in a
# header: the same chromosome has a different length in each build.
CONTIG_LENGTHS = {
    ("GRCh38", "22"): 50_818_468,
    ("GRCh37", "22"): 51_304_566,
}

_CONTIG_ID = re.compile(r"ID=(?:chr)?([^,>]+)")
_CONTIG_LEN = re.compile(r"length=(\d+)")


def detect_build(meta_lines: list[str]) -> str | None:
    """Return 'GRCh38', 'GRCh37', or None if the header gives no usable signal.

    Order of trust: contig length (a measured fact), then the ##reference text
    (free text, often a FASTA filename). Contig *naming* ("chr22" vs "22") is
    a convention, not proof, so it is not used.
    """
    for line in meta_lines:
        if not line.startswith("##contig="):
            continue
        cid, clen = _CONTIG_ID.search(line), _CONTIG_LEN.search(line)
        if not (cid and clen):
            continue
        for (build, chrom), length in CONTIG_LENGTHS.items():
            if cid.group(1) == chrom and int(clen.group(1)) == length:
                return build

    for line in meta_lines:
        if line.startswith("##reference="):
            text = line.lower()
            if "grch38" in text or "hg38" in text:
                return "GRCh38"
            if "grch37" in text or "hg19" in text or "b37" in text:
                return "GRCh37"
    return None
