"""Safe download of the public 1000 Genomes high-coverage panel (GRCh38).

Source verified 2 Dec 2026 (SPEC.md section 3): EBI FTP over HTTPS. The AWS mirror
does not hold this panel, and EBI publishes no checksums for it.

Per file, the pattern is:

    download to <name>.part  ->  verify  ->  atomic rename to <name>

so a file under its final name is always complete. Verification, without a
publisher checksum:

1. Size: bytes received == the server's Content-Length (when it sends one).
2. Gzip files: decompress to the end. Catches truncation mid-block and corruption.
3. BGZF files (.vcf.gz, .tbi): must end with the 28-byte BGZF end-of-file block.
   BGZF is a chain of small, complete gzip members, so a file cut exactly between
   two members still decompresses cleanly - check 2 alone would miss it.

Provenance: ``download_manifest.json`` records URL, size, our own SHA-256 and the
download time per file. On rerun, completed files are skipped, but their SHA-256 is
re-checked, so a file that changed since download is reported, not silently used.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import urllib.request
import zlib
from collections.abc import Callable
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import BinaryIO

BASE_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
)
PANEL_DIR = "working/20220422_3202_phased_SNV_INDEL_SV/"
MANIFEST_NAME = "download_manifest.json"
CHUNK = 1 << 20  # 1 MiB: stream the file, never hold 425 MB in memory

# The fixed empty block every BGZF writer (bgzip, htslib) appends on close.
BGZF_EOF = bytes.fromhex(
    "1f8b0804" "00000000" "00ff" "0600" "4243" "0200" "1b00" "0300" "0000000000000000"
)

# A fetch returns (byte stream, Content-Length or None). Injected so tests never
# touch the network.
Fetch = Callable[[str, int], tuple[BinaryIO, int | None]]


class DownloadError(RuntimeError):
    """A file failed verification; nothing was published under its final name."""


@dataclass(frozen=True)
class DownloadConfig:
    chrom: str = "22"
    out_dir: Path = Path("data/raw/1kg")
    base_url: str = BASE_URL
    timeout_s: int = 60


def files_for(cfg: DownloadConfig) -> dict[str, str]:
    """Server paths (relative to ``base_url``) for each logical file.

    Only the chr22 names were verified against the server; other autosomes follow
    the same naming pattern but are unverified. chrX uses a different (v2) name.
    """
    if cfg.chrom not in {str(i) for i in range(1, 23)}:
        raise ValueError(f"Autosomes 1-22 only, got {cfg.chrom!r}")
    vcf = (
        f"{PANEL_DIR}1kGP_high_coverage_Illumina.chr{cfg.chrom}"
        ".filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    )
    return {
        "vcf": vcf,
        "vcf_index": vcf + ".tbi",
        "pedigree": "working/1kGP.3202_samples.pedigree_info.txt",
        "populations": "20130606_g1k_3202_samples_ped_population.txt",
    }


def download_all(cfg: DownloadConfig = DownloadConfig(), fetch: Fetch | None = None) -> dict:
    """Download every file for ``cfg`` that isn't already complete. Returns the manifest.

    Idempotent: rerunning downloads nothing new and leaves the manifest unchanged.
    """
    fetch = fetch or _http_fetch
    out = Path(cfg.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    manifest_path = out / MANIFEST_NAME
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    records = manifest.setdefault("files", {})

    for role, rel_path in files_for(cfg).items():
        url = cfg.base_url + rel_path
        dest = out / Path(rel_path).name
        if dest.exists():
            _check_existing(dest, url, role, records)
        else:
            records[dest.name] = {"role": role, **download_file(url, dest, fetch, cfg.timeout_s)}
        # Save after every file, so a crash later in the run keeps earlier records.
        _write_json_atomic(manifest_path, manifest)
    return manifest


def download_file(url: str, dest: Path, fetch: Fetch, timeout_s: int = 60) -> dict:
    """Stream ``url`` to ``dest.part``, verify it, then rename it to ``dest``.

    On any failure (including Ctrl-C) the ``.part`` file is deleted and the error is
    re-raised; ``dest`` is never created.
    """
    part = dest.with_name(dest.name + ".part")
    part.unlink(missing_ok=True)  # never trust a leftover partial from an earlier crash
    sha = hashlib.sha256()
    size = 0
    try:
        stream, expected_size = fetch(url, timeout_s)
        with stream, part.open("wb") as out:
            while chunk := stream.read(CHUNK):
                out.write(chunk)
                sha.update(chunk)  # hash while writing: no second pass over the file
                size += len(chunk)
        if expected_size is not None and size != expected_size:
            raise DownloadError(f"{url}: got {size} bytes, server said {expected_size}")
        verify_compressed(part)
    except BaseException:
        part.unlink(missing_ok=True)
        raise
    part.replace(dest)  # atomic on the same filesystem: dest appears complete or not at all
    return {
        "url": url,
        "size_bytes": size,
        "sha256": sha.hexdigest(),
        "downloaded_at": datetime.now(UTC).isoformat(timespec="seconds"),
    }


def verify_compressed(path: Path) -> None:
    """Raise DownloadError if a gzip/BGZF file is truncated or corrupt.

    Files that aren't gzip (e.g. the pedigree .txt) are left alone: for those the
    size check is the only completeness check available.
    """
    with path.open("rb") as fh:
        head = fh.read(18)
        if head[:2] != b"\x1f\x8b":
            return
        if _is_bgzf(head):
            fh.seek(0, 2)
            if fh.tell() < len(BGZF_EOF):
                raise DownloadError(f"{path.name}: too short to be a BGZF file")
            fh.seek(-len(BGZF_EOF), 2)
            if fh.read() != BGZF_EOF:
                raise DownloadError(f"{path.name}: missing BGZF end-of-file block (truncated)")
    try:
        with gzip.open(path, "rb") as gz:
            while gz.read(CHUNK):
                pass
    except (EOFError, OSError, zlib.error) as exc:  # BadGzipFile is an OSError
        raise DownloadError(f"{path.name}: gzip stream is truncated or corrupt: {exc}") from exc


def sha256_of(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(CHUNK):
            sha.update(chunk)
    return sha.hexdigest()


# --------------------------------------------------------------------------- helpers


def _http_fetch(url: str, timeout_s: int) -> tuple[BinaryIO, int | None]:
    # Generic User-Agent: no personal details sent to the server.
    request = urllib.request.Request(url, headers={"User-Agent": "genomics-platform-downloader"})
    response = urllib.request.urlopen(request, timeout=timeout_s)
    length = response.headers.get("Content-Length")
    return response, int(length) if length else None


def _is_bgzf(head: bytes) -> bool:
    """BGZF = gzip with the FEXTRA flag and a 'BC' extra subfield (SAM spec 4.1)."""
    return len(head) >= 14 and head[3] & 0x04 and head[12:14] == b"BC"


def _check_existing(dest: Path, url: str, role: str, records: dict) -> None:
    """Skip a completed file, but prove it is still the file we downloaded."""
    actual = sha256_of(dest)
    record = records.get(dest.name)
    if record is None:
        # Present but unrecorded (e.g. manifest deleted): record it, time unknown.
        records[dest.name] = {
            "role": role,
            "url": url,
            "size_bytes": dest.stat().st_size,
            "sha256": actual,
            "downloaded_at": None,
        }
    elif record["sha256"] != actual:
        raise DownloadError(
            f"{dest} no longer matches the SHA-256 recorded at download. "
            "Delete it to re-download, or investigate what changed it."
        )


def _write_json_atomic(path: Path, data: dict) -> None:
    tmp = path.with_name(path.name + ".part")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    tmp.replace(path)
