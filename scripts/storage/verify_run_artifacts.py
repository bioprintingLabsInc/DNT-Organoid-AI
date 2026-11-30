#!/usr/bin/env python3
"""CLI utility for generating and verifying cryptographic checksum manifests for DNT-Organoid-AI runs.

Usage:
  # Generate checksums.sha256 and artifact_catalog.json for a run:
  python scripts/storage/verify_run_artifacts.py generate outputs/runs/RUN_20261129_182654_GSE232218_3bf07923

  # Verify existing artifacts against checksums.sha256:
  python scripts/storage/verify_run_artifacts.py verify outputs/runs/RUN_20261129_182654_GSE232218_3bf07923

  # Package a run into an archive with embedded checksums:
  python scripts/storage/verify_run_artifacts.py package outputs/runs/RUN_20261129_182654_GSE232218_3bf07923 outputs/archives/GSE232218.tar.gz

  # Unpack and verify an archive on another computer:
  python scripts/storage/verify_run_artifacts.py unpack outputs/archives/GSE232218.tar.gz /target/runs/
"""

import argparse
import sys
from pathlib import Path

# Add project root to sys.path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.storage.manifest import (
    generate_run_checksum_manifest,
    package_run_archive,
    unpack_and_verify_archive,
    verify_run_checksum_manifest,
)


def main():
    parser = argparse.ArgumentParser(description="Cryptographic Checksum and Artifact Manifest Tool")
    subparsers = parser.add_subparsers(dest="command", required=True)

    # Subcommand: generate
    gen_parser = subparsers.add_parser("generate", help="Generate checksums.sha256 and artifact_catalog.json")
    gen_parser.add_argument("run_dir", type=Path, help="Path to run directory")

    # Subcommand: verify
    ver_parser = subparsers.add_parser("verify", help="Verify run artifacts against checksums.sha256")
    ver_parser.add_argument("run_dir", type=Path, help="Path to run directory")

    # Subcommand: package
    pkg_parser = subparsers.add_parser("package", help="Package run into a tar.gz archive with embedded checksums")
    pkg_parser.add_argument("run_dir", type=Path, help="Path to run directory")
    pkg_parser.add_argument("archive_path", type=Path, help="Output archive path (e.g. run.tar.gz)")

    # Subcommand: unpack
    unp_parser = subparsers.add_parser("unpack", help="Unpack and verify an archive")
    unp_parser.add_argument("archive_path", type=Path, help="Path to archive")
    unp_parser.add_argument("target_dir", type=Path, help="Destination directory to unpack into")

    args = parser.parse_args()

    if args.command == "generate":
        print(f"Generating checksum manifest for '{args.run_dir}'...")
        manifest_path, catalog_path = generate_run_checksum_manifest(args.run_dir)
        print(f"Manifest written to: {manifest_path}")
        print(f"Catalog written to:  {catalog_path}")

    elif args.command == "verify":
        print(f"Verifying checksum manifest for '{args.run_dir}'...")
        is_valid, errors = verify_run_checksum_manifest(args.run_dir)
        if is_valid:
            print("VERIFICATION SUCCESS: All files match cryptographic SHA-256 signatures.")
            sys.exit(0)
        else:
            print(f"VERIFICATION FAILURE: {len(errors)} error(s) detected:")
            for err in errors:
                print(f"  - {err}")
            sys.exit(1)

    elif args.command == "package":
        print(f"Packaging run '{args.run_dir}' to '{args.archive_path}'...")
        out_path = package_run_archive(args.run_dir, args.archive_path)
        print(f"Archive created: {out_path} ({out_path.stat().st_size:,} bytes)")

    elif args.command == "unpack":
        print(f"Unpacking and verifying '{args.archive_path}' into '{args.target_dir}'...")
        is_valid, errors = unpack_and_verify_archive(args.archive_path, args.target_dir)
        if is_valid:
            print("UNPACK & VERIFY SUCCESS: All unpacked files match cryptographic SHA-256 signatures.")
            sys.exit(0)
        else:
            print(f"UNPACK & VERIFY FAILURE: {len(errors)} error(s) detected:")
            for err in errors:
                print(f"  - {err}")
            sys.exit(1)


if __name__ == "__main__":
    main()
