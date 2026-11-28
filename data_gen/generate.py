"""Command-line entry point for the synthetic dataset.

Usage:
    uv run python data_gen/generate.py --seed 42
    uv run python data_gen/generate.py --seed 7 --out data/synthetic_small --variants 200

The generation logic lives in ``genomics.synthetic`` so tests can import it;
this file only parses arguments and prints a summary.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from genomics.synthetic import GeneratorConfig, generate


def main(argv: list[str] | None = None) -> None:
    defaults = GeneratorConfig()
    parser = argparse.ArgumentParser(description="Generate a synthetic VCF with planted defects.")
    parser.add_argument("--seed", type=int, default=defaults.seed)
    parser.add_argument("--out", type=Path, default=Path("data/synthetic"))
    parser.add_argument("--variants", type=int, default=defaults.n_variants)
    parser.add_argument("--trios", type=int, default=defaults.n_trios)
    parser.add_argument("--unrelated", type=int, default=defaults.n_unrelated)
    args = parser.parse_args(argv)

    cfg = GeneratorConfig(
        seed=args.seed,
        n_variants=args.variants,
        n_trios=args.trios,
        n_unrelated=args.unrelated,
    )
    manifest = generate(args.out, cfg)

    d = manifest["defects"]
    print(f"Wrote {args.out}/ (seed={cfg.seed}, build={manifest['build']})")
    print(f"  samples: {manifest['n_samples']} ({manifest['n_trios']} trios)")
    print(f"  variants: {manifest['variants_distinct']} distinct")
    print(f"  duplicates: {len(d['duplicates'])}  multi-allelic: {len(d['multi_allelic'])}")
    print(f"  missing genotypes: {d['missing_genotypes']}")
    print(f"  Mendelian errors: {len(d['mendelian_errors'])}")
    low = d["low_call_rate_sample"]
    print(f"  low-call sample: {low['sample_id']} (call rate {low['call_rate']})")
    print(f"  malformed lines: {len(d['malformed_lines'])}")
    print(f"  wrong-build file: {d['wrong_build_file']['file']}")


if __name__ == "__main__":
    main()
