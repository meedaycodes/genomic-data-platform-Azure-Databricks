"""Download the public 1000 Genomes high-coverage panel for one chromosome.

Usage:
    uv run python data_gen/download_1kg.py                 # chr22 → data/raw/1kg/
    uv run python data_gen/download_1kg.py --out /some/dir

Safe to rerun: completed files are skipped (and re-checked against their recorded
SHA-256). Logic lives in ``genomics.download``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from genomics.download import DownloadConfig, download_all


def main(argv: list[str] | None = None) -> None:
    defaults = DownloadConfig()
    parser = argparse.ArgumentParser(description="Download 1000 Genomes high-coverage files.")
    parser.add_argument("--chrom", default=defaults.chrom)
    parser.add_argument("--out", type=Path, default=defaults.out_dir)
    args = parser.parse_args(argv)

    manifest = download_all(DownloadConfig(chrom=args.chrom, out_dir=args.out))
    for name, rec in sorted(manifest["files"].items()):
        mb = rec["size_bytes"] / 1e6
        print(f"{name}\n    {mb:,.1f} MB  sha256={rec['sha256'][:16]}…  {rec['downloaded_at']}")


if __name__ == "__main__":
    main()
