#!/usr/bin/env python3

"""Download and validate the two extended GAGE-B fragment datasets."""

import json
from pathlib import Path

if __package__:
    from .benchmark import (
        DATA_DIR,
        ROOT,
        _gunzip,
        download_file,
        extract_fastq_pair,
        fasta_stats,
        file_record,
        sha256_file,
        validate_fastq_pair,
        write_json,
    )
else:
    from benchmark import (
        DATA_DIR,
        ROOT,
        _gunzip,
        download_file,
        extract_fastq_pair,
        fasta_stats,
        file_record,
        sha256_file,
        validate_fastq_pair,
        write_json,
    )

EXTENDED_MANIFEST_PATH = ROOT / "benchmark/extended_datasets.json"
EXTENDED_PROVENANCE_PATH = DATA_DIR / "extended_provenance.json"


def prepare_extended(
    manifest_path=EXTENDED_MANIFEST_PATH, data_dir=None, provenance_path=None
):
    manifest_path = Path(manifest_path)
    use_default_data_dir = data_dir is None
    data_dir = Path(data_dir) if data_dir is not None else DATA_DIR
    if provenance_path is None:
        provenance_path = (
            EXTENDED_PROVENANCE_PATH
            if use_default_data_dir
            else data_dir / "extended_provenance.json"
        )
    else:
        provenance_path = Path(provenance_path)
    manifest = json.loads(manifest_path.read_text())
    provenance = {
        "manifest_sha256": sha256_file(manifest_path),
        "datasets": {},
    }
    for name, dataset in manifest.items():
        accession = dataset["accession"]
        dataset_dir = data_dir / name
        dataset_dir.mkdir(parents=True, exist_ok=True)
        archive_spec = dataset["archive"]
        archive_path = dataset_dir / archive_spec["filename"]
        download_file(archive_spec["url"], archive_path, archive_spec)
        first, second = extract_fastq_pair(
            archive_path,
            dataset_dir,
            accession,
            member_names=tuple(archive_spec["members"]),
        )
        stats = validate_fastq_pair(first, second, dataset["expected"])
        for role in ("forward", "reverse"):
            key = f"{role}_sha256"
            if key in dataset["expected"] and stats[role]["sha256"] != dataset["expected"][key]:
                raise ValueError(f"{name}/{role} selected-read SHA256 mismatch")

        reference_spec = dataset["reference"]
        reference_gz = data_dir / "references" / reference_spec["filename"]
        download_file(reference_spec["url"], reference_gz, reference_spec)
        reference = reference_gz.with_suffix("")
        _gunzip(reference_gz, reference)
        provenance["datasets"][name] = {
            "accession": accession,
            "k_list": dataset["k_list"],
            "archive": {
                **file_record(archive_path),
                "url": archive_spec["url"],
                "md5": archive_spec["md5"],
                "members": archive_spec["members"],
            },
            "reads": stats,
            "reference": {
                **file_record(reference_gz),
                "url": reference_spec["url"],
                "md5": reference_spec["md5"],
                "md5_source": reference_spec["md5_source"],
                "decompressed": file_record(reference),
                "stats": fasta_stats(reference),
            },
        }
        print(
            f"{name}: {stats['pairs']} pairs, {stats['bases']} bases, "
            f"max read length {stats['max_read_length']}",
            flush=True,
        )
    write_json(provenance_path, provenance)
    return provenance


def main():
    prepare_extended()


if __name__ == "__main__":
    main()
