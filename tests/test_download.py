"""Download safety: a file appears under its final name only if it is complete.

No network: a fake ``fetch`` serves bytes from memory, so each failure (cut-off
stream, wrong size, corrupt gzip, tampered file) can be produced on demand.
"""

import gzip
import hashlib
import io
import struct
import zlib

import pytest

from genomics.download import (
    BGZF_EOF,
    DownloadConfig,
    DownloadError,
    download_all,
    download_file,
    files_for,
)


def bgzf_block(data: bytes) -> bytes:
    """One BGZF block: a gzip member with a 'BC' extra field holding the block size."""
    compressor = zlib.compressobj(6, zlib.DEFLATED, -15)  # raw deflate, no zlib header
    cdata = compressor.compress(data) + compressor.flush()
    block_size = 18 + len(cdata) + 8  # header+extra, data, CRC32+ISIZE trailer
    header = (
        b"\x1f\x8b\x08\x04"  # gzip magic, deflate, FEXTRA flag
        + b"\x00\x00\x00\x00"  # mtime
        + b"\x00\xff"  # extra flags, OS unknown
        + struct.pack("<H", 6)  # XLEN
        + b"BC"
        + struct.pack("<HH", 2, block_size - 1)
    )
    return header + cdata + struct.pack("<II", zlib.crc32(data), len(data))


GOOD_BGZF = bgzf_block(b"##fileformat=VCFv4.2\n") + bgzf_block(b"chr22\t1\t.\tA\tG\n") + BGZF_EOF


def serve(data: bytes, length: int | None = -1):
    """Fake fetch. length=-1 means 'send the true length'; None means no header."""

    def fetch(url, timeout):
        return io.BytesIO(data), len(data) if length == -1 else length

    return fetch


def no_leftovers(dest):
    return not dest.exists() and not dest.with_name(dest.name + ".part").exists()


# ------------------------------------------------------------- single-file safety


def test_good_bgzf_is_published_with_correct_hash(tmp_path):
    dest = tmp_path / "x.vcf.gz"
    record = download_file("https://example/x.vcf.gz", dest, serve(GOOD_BGZF))
    assert dest.read_bytes() == GOOD_BGZF
    assert not dest.with_name("x.vcf.gz.part").exists()
    assert record["sha256"] == hashlib.sha256(GOOD_BGZF).hexdigest()
    assert record["size_bytes"] == len(GOOD_BGZF)


def test_size_mismatch_is_rejected(tmp_path):
    dest = tmp_path / "x.vcf.gz"
    with pytest.raises(DownloadError, match="server said"):
        download_file("u", dest, serve(GOOD_BGZF[:-100], length=len(GOOD_BGZF)))
    assert no_leftovers(dest)


def test_bgzf_cut_between_blocks_is_rejected(tmp_path):
    # Every remaining block is a complete gzip member, so plain decompression
    # succeeds. Only the missing BGZF EOF block reveals the truncation.
    cut = bgzf_block(b"##fileformat=VCFv4.2\n")
    with gzip.open(io.BytesIO(cut)) as gz:
        assert gz.read()  # proves the trap: gzip alone is happy
    dest = tmp_path / "x.vcf.gz"
    with pytest.raises(DownloadError, match="end-of-file block"):
        download_file("u", dest, serve(cut, length=None))
    assert no_leftovers(dest)


def test_gzip_cut_mid_stream_is_rejected(tmp_path):
    cut = gzip.compress(b"chr22\t1\t.\tA\tG\n" * 1000)[:-20]
    dest = tmp_path / "x.txt.gz"
    with pytest.raises(DownloadError, match="truncated or corrupt"):
        download_file("u", dest, serve(cut, length=None))
    assert no_leftovers(dest)


def test_plain_text_only_needs_matching_size(tmp_path):
    dest = tmp_path / "pedigree.txt"
    download_file("u", dest, serve(b"FamilyID\tSampleID\n"))
    assert dest.read_bytes() == b"FamilyID\tSampleID\n"


def test_interrupted_download_leaves_nothing(tmp_path):
    class Dropped(io.BytesIO):
        def read(self, n=-1):
            raise ConnectionResetError("wifi dropped")

    dest = tmp_path / "x.vcf.gz"
    with pytest.raises(ConnectionResetError):
        download_file("u", dest, lambda url, t: (Dropped(), None))
    assert no_leftovers(dest)


# ------------------------------------------------------------- whole run: idempotency


def fake_server():
    """Serves every file in files_for() and counts requests."""
    calls = []

    def fetch(url, timeout):
        calls.append(url)
        data = b"FamilyID\tSampleID\n" if url.endswith(".txt") else GOOD_BGZF
        return io.BytesIO(data), len(data)

    fetch.calls = calls
    return fetch


def test_rerun_downloads_nothing_and_keeps_manifest(tmp_path):
    cfg = DownloadConfig(out_dir=tmp_path, base_url="https://example/")
    fetch = fake_server()
    download_all(cfg, fetch)
    assert len(fetch.calls) == len(files_for(cfg))
    manifest_bytes = (tmp_path / "download_manifest.json").read_bytes()

    download_all(cfg, fetch)
    assert len(fetch.calls) == len(files_for(cfg))  # no new requests
    assert (tmp_path / "download_manifest.json").read_bytes() == manifest_bytes


def test_file_changed_after_download_is_reported(tmp_path):
    cfg = DownloadConfig(out_dir=tmp_path, base_url="https://example/")
    manifest = download_all(cfg, fake_server())
    name = next(n for n, r in manifest["files"].items() if r["role"] == "pedigree")
    (tmp_path / name).write_bytes(b"something else\n")

    with pytest.raises(DownloadError, match="no longer matches"):
        download_all(cfg, fake_server())


def test_only_autosomes_are_accepted():
    with pytest.raises(ValueError):
        files_for(DownloadConfig(chrom="X"))
