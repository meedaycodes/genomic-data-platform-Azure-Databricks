"""Synthetic 1000 Genomes-style data with deliberately planted defects.

Why synthetic: the pipeline needs inputs whose problems are *known in advance*.
Every defect planted here is written to ``manifest.json`` (the ground truth), so
tests can assert the pipeline finds exactly those problems - no more, no fewer.

Outputs (plain text, always written in the same order):

- ``chr22.GRCh38.vcf``  main cohort; contains most defects
- ``chr22.GRCh37.vcf``  the same cohort on the wrong reference build
- ``samples.tsv``       sample metadata (family, population, sex)
- ``pedigree.ped``      family relationships (who is whose parent)
- ``manifest.json``     ground truth: config + every planted defect

Planted defects (SPEC.md section 3):

1. Duplicate variant records - exact copies, and copies differing only in QUAL
2. Multi-allelic sites       - ALT like ``A,T``
3. Wrong reference build     - a whole file on GRCh37
4. Missing genotypes         - ``./.`` scattered at a low rate
5. Mendelian errors          - child genotype impossible given the parents
6. One low-call-rate sample  - many ``./.`` for a single sample
7. Malformed lines           - wrong column count, or non-numeric POS

Determinism: each concern draws from its own ``random.Random`` stream (its own
"deck"), seeded from ``"<seed>:<stream name>"``. The same seed gives
byte-identical files, and adding a new stream later does not shift the numbers
any existing stream receives.

Plain Python, not Spark: this writes one small file in a fixed order. Spark
would add JVM start-up and write unordered ``part-*`` files.
"""

from __future__ import annotations

import json
import random
from dataclasses import asdict, dataclass
from pathlib import Path

MISSING = "./."
BASES = "ACGT"

# Contig lengths per (build, chromosome). Readers can use these to detect the build.
CONTIG_LENGTHS = {
    ("GRCh38", "22"): 50_818_468,
    ("GRCh37", "22"): 51_304_566,
}
# Naming convention only (a hint, not proof of build): GRCh38 data usually says
# "chr22"; 1000 Genomes GRCh37 data says "22".
CONTIG_PREFIX = {"GRCh38": "chr", "GRCh37": ""}

# (population, super-population) pairs, 1000 Genomes style.
POPULATIONS = (
    ("GBR", "EUR"),
    ("FIN", "EUR"),
    ("YRI", "AFR"),
    ("CHB", "EAS"),
    ("PEL", "AMR"),
)

MALFORMED_KINDS = ("too_few_columns", "non_numeric_pos", "extra_columns")

# A genotype is a sorted pair of allele indexes (0 = REF, 1+ = ALT), or None if missing.
Genotype = tuple[int, int] | None


@dataclass(frozen=True)
class GeneratorConfig:
    """Everything that shapes the output. Nothing about the data is hardcoded elsewhere."""

    seed: int = 42
    chrom: str = "22"
    build: str = "GRCh38"
    wrong_build: str = "GRCh37"
    n_trios: int = 5
    n_unrelated: int = 10
    n_variants: int = 1_000
    start_pos: int = 16_000_000
    missing_rate: float = 0.02
    low_call_missing_rate: float = 0.40
    multi_allelic_rate: float = 0.05
    n_mendelian_errors: int = 10
    n_exact_duplicates: int = 3
    n_conflicting_duplicates: int = 2
    n_malformed_lines: int = 3
    # Stand-in for liftover: real GRCh37<->GRCh38 offsets vary along the chromosome.
    wrong_build_offset: int = 337


@dataclass(frozen=True)
class Sample:
    sample_id: str
    family_id: str
    father_id: str | None
    mother_id: str | None
    sex: int  # PED convention: 1 = male, 2 = female
    population: str
    super_population: str

    @property
    def is_child(self) -> bool:
        return self.father_id is not None

    @property
    def is_unrelated(self) -> bool:
        # Unrelated samples are their own one-person family (1000 Genomes convention).
        return self.family_id == self.sample_id


@dataclass
class Variant:
    """One VCF row. Mutable on purpose: defects are planted into clean variants in place."""

    pos: int
    ref: str
    alts: tuple[str, ...]
    qual: int
    genotypes: list[Genotype]


def generate(out_dir: Path, cfg: GeneratorConfig = GeneratorConfig()) -> dict:
    """Write the synthetic dataset to ``out_dir`` and return the manifest.

    Idempotent: every file is fully overwritten, so rerunning with the same config
    leaves the directory byte-for-byte unchanged.
    """
    _validate(cfg)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Order matters: generate clean, Mendelian-consistent data first, then plant
    # defects. Mendelian errors are planted *after* missingness so a planted error
    # is never hidden by a later "./.".
    samples = _make_samples(cfg)
    variants = _make_variants(cfg, samples)
    low_call_id = _plant_missing(cfg, samples, variants)
    mendelian_errors, mendelian_vis = _plant_mendelian_errors(cfg, samples, variants)

    contig = CONTIG_PREFIX[cfg.build] + cfg.chrom
    body, duplicates = _body_with_duplicates(cfg, contig, variants, mendelian_vis)
    body = _insert_malformed(cfg, contig, samples, body)

    header = _vcf_header(cfg, cfg.build, samples)
    vcf_lines = header + [text for text, _ in body]
    malformed = [
        {"line_number": len(header) + i + 1, "kind": kind}
        for i, (_, kind) in enumerate(body)
        if kind is not None
    ]

    wrong_contig = CONTIG_PREFIX[cfg.wrong_build] + cfg.chrom
    wrong_build_lines = _vcf_header(cfg, cfg.wrong_build, samples) + [
        _record(wrong_contig, v, pos=v.pos + cfg.wrong_build_offset) for v in variants
    ]

    files = {
        "vcf": f"chr{cfg.chrom}.{cfg.build}.vcf",
        "vcf_wrong_build": f"chr{cfg.chrom}.{cfg.wrong_build}.vcf",
        "samples": "samples.tsv",
        "pedigree": "pedigree.ped",
    }
    _write_lines(out_dir / files["vcf"], vcf_lines)
    _write_lines(out_dir / files["vcf_wrong_build"], wrong_build_lines)
    _write_lines(out_dir / files["samples"], _samples_tsv(samples))
    _write_lines(out_dir / files["pedigree"], _pedigree(samples))

    # Counts (missing, call rate, multi-allelic, malformed) are computed from the
    # final data. Duplicates and Mendelian errors are recorded as planted, which is
    # only safe because no later step can undo them (see the ordering note above).
    low_idx = [s.sample_id for s in samples].index(low_call_id)
    low_missing = sum(v.genotypes[low_idx] is None for v in variants)
    manifest = {
        "seed": cfg.seed,
        "config": asdict(cfg),
        "build": cfg.build,
        "files": files,
        "n_samples": len(samples),
        "n_trios": cfg.n_trios,
        "variants_distinct": len(variants),
        "records_well_formed": len(variants) + len(duplicates),
        "defects": {
            "duplicates": duplicates,
            "multi_allelic": [
                {"chrom": contig, "pos": v.pos, "ref": v.ref, "alt": ",".join(v.alts)}
                for v in variants
                if len(v.alts) > 1
            ],
            "wrong_build_file": {"file": files["vcf_wrong_build"], "build": cfg.wrong_build},
            # Counted over distinct variants (duplicate rows copy genotypes).
            "missing_genotypes": sum(gt is None for v in variants for gt in v.genotypes),
            "mendelian_errors": mendelian_errors,
            "low_call_rate_sample": {
                "sample_id": low_call_id,
                "call_rate": round(1 - low_missing / len(variants), 4),
            },
            "malformed_lines": malformed,
        },
    }
    (out_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return manifest


# --------------------------------------------------------------------------- helpers


def _rng(seed: int, stream: str) -> random.Random:
    """An independent, reproducible random stream for one concern.

    String seeds are hashed with SHA-512 by ``random.Random``, so this is stable
    across runs and machines (unlike ``hash()``, which is salted per process).
    """
    return random.Random(f"{seed}:{stream}")


def _validate(cfg: GeneratorConfig) -> None:
    for build in (cfg.build, cfg.wrong_build):
        if (build, cfg.chrom) not in CONTIG_LENGTHS:
            raise ValueError(f"No contig length known for {build} chr{cfg.chrom}")
    if cfg.build == cfg.wrong_build:
        raise ValueError("wrong_build must differ from build")
    if cfg.n_unrelated < 1:
        raise ValueError("Need at least one unrelated sample to make low-call-rate")
    if cfg.n_mendelian_errors and cfg.n_trios < 1:
        raise ValueError("Mendelian errors need at least one trio")


def _make_samples(cfg: GeneratorConfig) -> list[Sample]:
    """Trios first (father, mother, child - parents before child), then unrelated samples."""
    rng = _rng(cfg.seed, "samples")
    samples: list[Sample] = []

    def next_id() -> str:
        return f"SYN{len(samples) + 1:04d}"

    for t in range(cfg.n_trios):
        family = f"FAM{t + 1:03d}"
        pop, sup = rng.choice(POPULATIONS)  # a family shares one population
        father = Sample(next_id(), family, None, None, 1, pop, sup)
        samples.append(father)
        mother = Sample(next_id(), family, None, None, 2, pop, sup)
        samples.append(mother)
        child_sex = rng.choice((1, 2))
        samples.append(
            Sample(next_id(), family, father.sample_id, mother.sample_id, child_sex, pop, sup)
        )
    for _ in range(cfg.n_unrelated):
        sid = next_id()
        pop, sup = rng.choice(POPULATIONS)
        samples.append(Sample(sid, sid, None, None, rng.choice((1, 2)), pop, sup))
    return samples


def _make_variants(cfg: GeneratorConfig, samples: list[Sample]) -> list[Variant]:
    """Clean variants: sorted unique positions, Mendelian-consistent genotypes."""
    pos_rng = _rng(cfg.seed, "positions")
    allele_rng = _rng(cfg.seed, "alleles")
    multi_rng = _rng(cfg.seed, "multi_allelic")
    qual_rng = _rng(cfg.seed, "qual")
    gt_rng = _rng(cfg.seed, "genotypes")
    index = {s.sample_id: i for i, s in enumerate(samples)}

    variants: list[Variant] = []
    pos = cfg.start_pos
    for _ in range(cfg.n_variants):
        pos += pos_rng.randint(20, 400)  # strictly increasing: no accidental duplicates
        ref = allele_rng.choice(BASES)
        n_alts = 2 if multi_rng.random() < cfg.multi_allelic_rate else 1
        alts = tuple(allele_rng.sample([b for b in BASES if b != ref], n_alts))
        freqs = [gt_rng.uniform(0.05, 0.5 / n_alts) for _ in alts]

        genotypes: list[Genotype] = []
        for s in samples:
            if s.is_child:
                # One allele from each parent -> consistent by construction.
                father_gt = genotypes[index[s.father_id]]
                mother_gt = genotypes[index[s.mother_id]]
                gt = _pair(gt_rng.choice(father_gt), gt_rng.choice(mother_gt))
            else:
                gt = _pair(_draw_allele(gt_rng, freqs), _draw_allele(gt_rng, freqs))
            genotypes.append(gt)
        variants.append(Variant(pos, ref, alts, qual_rng.randint(30, 99), genotypes))

    max_pos = max(pos + cfg.wrong_build_offset, pos)
    for build in (cfg.build, cfg.wrong_build):
        if max_pos >= CONTIG_LENGTHS[(build, cfg.chrom)]:
            raise ValueError("Positions run past the end of the chromosome; lower n_variants")
    return variants


def _draw_allele(rng: random.Random, alt_freqs: list[float]) -> int:
    """Pick 0 (REF) or an ALT index, using one random number."""
    r = rng.random()
    cumulative = 0.0
    for alt_index, freq in enumerate(alt_freqs, start=1):
        cumulative += freq
        if r < cumulative:
            return alt_index
    return 0


def _pair(a: int, b: int) -> tuple[int, int]:
    """Unphased genotypes are written low/high, so 1/0 always appears as 0/1."""
    return (a, b) if a <= b else (b, a)


def _plant_missing(cfg: GeneratorConfig, samples: list[Sample], variants: list[Variant]) -> str:
    """Defects 4 and 6: scatter ./. everywhere, and heavily for one unrelated sample."""
    unrelated = [s.sample_id for s in samples if s.is_unrelated]
    low_call_id = _rng(cfg.seed, "low_call_sample").choice(unrelated)
    low_idx = [s.sample_id for s in samples].index(low_call_id)

    rng = _rng(cfg.seed, "missing")
    for v in variants:
        for i in range(len(samples)):
            rate = cfg.low_call_missing_rate if i == low_idx else cfg.missing_rate
            if rng.random() < rate:
                v.genotypes[i] = None
    return low_call_id


def _plant_mendelian_errors(
    cfg: GeneratorConfig, samples: list[Sample], variants: list[Variant]
) -> tuple[list[dict], set[int]]:
    """Defect 5: parents 0/0 + child 1/1 - the child got an ALT allele from nobody.

    Only (variant, trio) pairs where all three are called are eligible, because
    Mendelian checks skip missing calls; a planted error must be detectable.
    Changing a trio's genotypes at one variant cannot affect any other trio, so
    the data ends up with exactly ``n_mendelian_errors`` errors.
    """
    index = {s.sample_id: i for i, s in enumerate(samples)}
    trios = [
        (s, index[s.father_id], index[s.mother_id], index[s.sample_id])
        for s in samples
        if s.is_child
    ]
    candidates = [
        (vi, t)
        for vi, v in enumerate(variants)
        for t, (_, fi, mi, ci) in enumerate(trios)
        if all(v.genotypes[k] is not None for k in (fi, mi, ci))
    ]
    chosen = sorted(_rng(cfg.seed, "mendelian").sample(candidates, cfg.n_mendelian_errors))

    contig = CONTIG_PREFIX[cfg.build] + cfg.chrom
    errors = []
    for vi, t in chosen:
        child, fi, mi, ci = trios[t]
        v = variants[vi]
        v.genotypes[fi] = (0, 0)
        v.genotypes[mi] = (0, 0)
        v.genotypes[ci] = (1, 1)
        errors.append(
            {
                "chrom": contig,
                "pos": v.pos,
                "family_id": child.family_id,
                "child": child.sample_id,
                "father": child.father_id,
                "mother": child.mother_id,
            }
        )
    return errors, {vi for vi, _ in chosen}


def _body_with_duplicates(
    cfg: GeneratorConfig, contig: str, variants: list[Variant], mendelian_vis: set[int]
) -> tuple[list[tuple[str, str | None]], list[dict]]:
    """Defect 1: repeat some rows straight after the original.

    "exact" rows are identical (plain dropDuplicates() removes them).
    "conflicting_qual" rows differ only in QUAL, so plain dropDuplicates() keeps
    both - only a key-based dedup on (CHROM, POS, REF, ALT) catches them.
    Duplicates avoid multi-allelic and Mendelian-error sites so each defect can be
    tested on its own.

    Returns body lines as (text, malformed_kind) pairs; kind is None for good lines.
    """
    rng = _rng(cfg.seed, "duplicates")
    eligible = [vi for vi, v in enumerate(variants) if len(v.alts) == 1 and vi not in mendelian_vis]
    picks = rng.sample(eligible, cfg.n_exact_duplicates + cfg.n_conflicting_duplicates)
    kind_of = {
        vi: "exact" if k < cfg.n_exact_duplicates else "conflicting_qual"
        for k, vi in enumerate(picks)
    }

    body: list[tuple[str, str | None]] = []
    duplicates = []
    for vi, v in enumerate(variants):
        body.append((_record(contig, v), None))
        kind = kind_of.get(vi)
        if kind is None:
            continue
        qual = v.qual if kind == "exact" else v.qual + rng.randint(1, 10)
        body.append((_record(contig, v, qual=qual), None))
        duplicates.append(
            {"chrom": contig, "pos": v.pos, "ref": v.ref, "alt": v.alts[0], "kind": kind}
        )
    return body, duplicates


def _insert_malformed(
    cfg: GeneratorConfig,
    contig: str,
    samples: list[Sample],
    body: list[tuple[str, str | None]],
) -> list[tuple[str, str | None]]:
    """Defect 7: broken lines between real records (never before the first one)."""
    rng = _rng(cfg.seed, "malformed")
    slots = rng.sample(range(1, len(body)), cfg.n_malformed_lines)
    kinds = [MALFORMED_KINDS[i % len(MALFORMED_KINDS)] for i in range(cfg.n_malformed_lines)]

    good_fields = [contig, str(cfg.start_pos), ".", "A", "G", "50", "PASS", ".", "GT"]
    good_fields += ["0/0"] * len(samples)
    text_for = {
        "too_few_columns": "\t".join(good_fields[:4]),  # truncated mid-record
        "non_numeric_pos": "\t".join([contig, "NA", *good_fields[2:]]),
        "extra_columns": "\t".join([*good_fields, "EXTRA"]),
    }

    body = list(body)
    # Insert from the back so earlier slot indexes stay valid.
    for slot, kind in sorted(zip(slots, kinds), reverse=True):
        body.insert(slot, (text_for[kind], kind))
    return body


def _vcf_header(cfg: GeneratorConfig, build: str, samples: list[Sample]) -> list[str]:
    contig = CONTIG_PREFIX[build] + cfg.chrom
    length = CONTIG_LENGTHS[(build, cfg.chrom)]
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    return [
        "##fileformat=VCFv4.2",
        f"##source=genomics-synthetic(seed={cfg.seed})",
        f"##reference={build}",
        f"##contig=<ID={contig},length={length},assembly={build}>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(columns + [s.sample_id for s in samples]),
    ]


def _record(contig: str, v: Variant, pos: int | None = None, qual: int | None = None) -> str:
    fields = [
        contig,
        str(v.pos if pos is None else pos),
        ".",  # ID: usually missing in real VCFs, which is why it is not a key
        v.ref,
        ",".join(v.alts),
        str(v.qual if qual is None else qual),
        "PASS",
        ".",
        "GT",
    ]
    fields += [MISSING if gt is None else f"{gt[0]}/{gt[1]}" for gt in v.genotypes]
    return "\t".join(fields)


def _samples_tsv(samples: list[Sample]) -> list[str]:
    lines = ["sample_id\tfamily_id\tpopulation\tsuper_population\tsex"]
    lines += [
        f"{s.sample_id}\t{s.family_id}\t{s.population}\t{s.super_population}\t{s.sex}"
        for s in samples
    ]
    return lines


def _pedigree(samples: list[Sample]) -> list[str]:
    """PED-style: 0 means unknown parent; phenotype 0 means unknown."""
    lines = ["family_id\tsample_id\tfather_id\tmother_id\tsex\tphenotype"]
    lines += [
        f"{s.family_id}\t{s.sample_id}\t{s.father_id or 0}\t{s.mother_id or 0}\t{s.sex}\t0"
        for s in samples
    ]
    return lines


def _write_lines(path: Path, lines: list[str]) -> None:
    # Fixed encoding and "\n" endings so output bytes match on every OS.
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
