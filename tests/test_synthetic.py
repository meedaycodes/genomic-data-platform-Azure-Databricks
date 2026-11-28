"""Tests for the synthetic generator: deterministic, and every planted defect is
present exactly as the manifest says.

These tests use a small plain-Python VCF parser as an independent oracle; they
check the *generator*, not the Spark pipeline (that comes in phase 1+).
"""

from collections import defaultdict

import pytest

from genomics.synthetic import MISSING, GeneratorConfig, generate

SMALL = GeneratorConfig(n_variants=300, n_trios=4, n_unrelated=6)


@pytest.fixture(scope="module")
def dataset(tmp_path_factory):
    out = tmp_path_factory.mktemp("synthetic")
    manifest = generate(out, SMALL)
    return out, manifest


def read_vcf(path):
    """Return (meta lines, sample ids, well-formed records, malformed line numbers)."""
    meta, samples, records, malformed = [], [], [], []
    for line_no, line in enumerate(path.read_text().splitlines(), start=1):
        if line.startswith("##"):
            meta.append(line)
        elif line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
        else:
            fields = line.split("\t")
            if len(fields) != 9 + len(samples) or not fields[1].isdigit():
                malformed.append(line_no)
            else:
                records.append(fields)
    return meta, samples, records, malformed


def key(fields):
    """Variant identity: (CHROM, POS, REF, ALT). ID is often '.', so it is not part of it."""
    return (fields[0], fields[1], fields[3], fields[4])


def distinct(records):
    """First occurrence of each variant key, in file order."""
    seen, out = set(), []
    for r in records:
        if key(r) not in seen:
            seen.add(key(r))
            out.append(r)
    return out


def all_bytes(directory):
    return {p.name: p.read_bytes() for p in sorted(directory.iterdir())}


# --------------------------------------------------------------- determinism / Q8


def test_same_seed_gives_identical_files(tmp_path):
    generate(tmp_path / "a", SMALL)
    generate(tmp_path / "b", SMALL)
    assert all_bytes(tmp_path / "a") == all_bytes(tmp_path / "b")


def test_rerun_into_same_directory_changes_nothing(tmp_path):
    generate(tmp_path, SMALL)
    first = all_bytes(tmp_path)
    generate(tmp_path, SMALL)
    assert all_bytes(tmp_path) == first


def test_different_seed_gives_different_data(tmp_path):
    m1 = generate(tmp_path / "a", SMALL)
    generate(tmp_path / "b", GeneratorConfig(**{**m1["config"], "seed": 7}))
    vcf = m1["files"]["vcf"]
    assert (tmp_path / "a" / vcf).read_bytes() != (tmp_path / "b" / vcf).read_bytes()


# --------------------------------------------------------------- planted defects


def test_malformed_lines_match_manifest(dataset):
    out, manifest = dataset
    _, _, _, malformed = read_vcf(out / manifest["files"]["vcf"])
    expected = [m["line_number"] for m in manifest["defects"]["malformed_lines"]]
    assert malformed == expected
    assert len(expected) == SMALL.n_malformed_lines


def test_duplicates_match_manifest(dataset):
    out, manifest = dataset
    _, _, records, _ = read_vcf(out / manifest["files"]["vcf"])
    rows_by_key = defaultdict(list)
    for r in records:
        rows_by_key[key(r)].append(r)
    found = {k: rows for k, rows in rows_by_key.items() if len(rows) > 1}

    expected = {
        (d["chrom"], str(d["pos"]), d["ref"], d["alt"]): d["kind"]
        for d in manifest["defects"]["duplicates"]
    }
    assert set(found) == set(expected)
    for k, (first, second) in found.items():
        differing = [i for i, (a, b) in enumerate(zip(first, second)) if a != b]
        if expected[k] == "exact":
            assert differing == []
        else:
            assert differing == [5]  # only QUAL differs: the dropDuplicates() trap


def test_multi_allelic_sites_match_manifest(dataset):
    out, manifest = dataset
    _, _, records, _ = read_vcf(out / manifest["files"]["vcf"])
    found = {key(r) for r in records if "," in r[4]}
    expected = {
        (m["chrom"], str(m["pos"]), m["ref"], m["alt"]) for m in manifest["defects"]["multi_allelic"]
    }
    assert found == expected
    assert found  # the default rate must actually produce some


def test_missing_genotype_count_matches_manifest(dataset):
    out, manifest = dataset
    _, _, records, _ = read_vcf(out / manifest["files"]["vcf"])
    missing = sum(gt == MISSING for r in distinct(records) for gt in r[9:])
    assert missing == manifest["defects"]["missing_genotypes"]
    assert missing > 0


def test_exactly_one_low_call_rate_sample(dataset):
    out, manifest = dataset
    _, samples, records, _ = read_vcf(out / manifest["files"]["vcf"])
    rows = distinct(records)
    call_rate = {
        s: sum(r[9 + i] != MISSING for r in rows) / len(rows) for i, s in enumerate(samples)
    }
    low = manifest["defects"]["low_call_rate_sample"]
    assert [s for s, rate in call_rate.items() if rate < 0.9] == [low["sample_id"]]
    assert round(call_rate[low["sample_id"]], 4) == low["call_rate"]


def _consistent(child, father, mother):
    """Child must take one allele from each parent."""
    a, b = child.split("/")
    f, m = father.split("/"), mother.split("/")
    return (a in f and b in m) or (b in f and a in m)


def test_mendelian_errors_match_manifest(dataset):
    out, manifest = dataset
    _, samples, records, _ = read_vcf(out / manifest["files"]["vcf"])
    col = {s: 9 + i for i, s in enumerate(samples)}

    ped = (out / manifest["files"]["pedigree"]).read_text().splitlines()[1:]
    trios = [(c, f, m) for _, c, f, m, _, _ in (line.split("\t") for line in ped) if f != "0"]
    assert len(trios) == SMALL.n_trios

    found = set()
    for r in distinct(records):
        for child, father, mother in trios:
            gts = r[col[child]], r[col[father]], r[col[mother]]
            if MISSING in gts:
                continue  # missing calls are skipped, not errors
            if not _consistent(*gts):
                found.add((r[0], r[1], child))

    expected = {
        (e["chrom"], str(e["pos"]), e["child"]) for e in manifest["defects"]["mendelian_errors"]
    }
    assert found == expected
    assert len(expected) == SMALL.n_mendelian_errors


def test_wrong_build_file_declares_other_build(dataset):
    out, manifest = dataset
    main_meta, _, _, _ = read_vcf(out / manifest["files"]["vcf"])
    wrong_meta, _, wrong_records, _ = read_vcf(out / manifest["files"]["vcf_wrong_build"])

    assert "##reference=GRCh38" in main_meta
    assert "##reference=GRCh37" in wrong_meta
    assert any("length=51304566" in line for line in wrong_meta)
    assert wrong_records[0][0] == "22"  # GRCh37 naming, vs "chr22" in the main file


def test_pedigree_and_metadata_cover_every_vcf_sample(dataset):
    out, manifest = dataset
    _, samples, _, _ = read_vcf(out / manifest["files"]["vcf"])
    meta_ids = [line.split("\t")[0] for line in (out / "samples.tsv").read_text().splitlines()[1:]]
    ped = [line.split("\t") for line in (out / "pedigree.ped").read_text().splitlines()[1:]]
    ped_ids = {row[1] for row in ped}

    assert meta_ids == samples
    assert ped_ids == set(samples)
    for _, _, father, mother, _, _ in ped:
        assert father == "0" or father in ped_ids
        assert mother == "0" or mother in ped_ids
