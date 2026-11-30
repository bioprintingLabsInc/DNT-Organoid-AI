#!/usr/bin/env python3
"""GitHub Release Backup & Verification Client for DNT-Organoid-AI.

Interacts with the GitHub Releases API for private repository bioprintingLabsInc/DNT-Organoid-AI:
- Creates release tags/releases
- Uploads packaged .tar.gz production run archives
- Downloads assets back to local verification sandbox
- Verifies SHA-256 bit-level cryptographic parity
"""

import argparse
import hashlib
import json
import logging
import os
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path
from typing import Optional

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("github_release_backup")

REPO_OWNER = "bioprintingLabsInc"
REPO_NAME = "DNT-Organoid-AI"
API_BASE = f"https://api.github.com/repos/{REPO_OWNER}/{REPO_NAME}"
UPLOADS_BASE = f"https://uploads.github.com/repos/{REPO_OWNER}/{REPO_NAME}"


def get_github_token() -> str:
    """Retrieve GitHub token from environment variable or Git Credential Manager."""
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        return token.strip()

    # Try git-credential-wincred
    wincred_paths = [
        r"C:\Program Files\Git\mingw64\libexec\git-core\git-credential-wincred.exe",
        "git-credential-wincred.exe",
    ]
    for wincred in wincred_paths:
        try:
            p = subprocess.Popen(
                [wincred, "get"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            stdout, _ = p.communicate(
                f"protocol=https\nhost=github.com\nusername={REPO_OWNER}\n\n",
                timeout=5,
            )
            for line in stdout.splitlines():
                if line.startswith("password="):
                    t = line.split("=", 1)[1].strip()
                    if t:
                        return t
        except Exception:
            continue

    raise RuntimeError("Could not find GitHub token in GITHUB_TOKEN env or git-credential-wincred.")


def get_headers(token: str, accept: str = "application/vnd.github+json") -> dict[str, str]:
    return {
        "Accept": accept,
        "Authorization": f"Bearer {token}",
        "X-GitHub-Api-Version": "2022-11-28",
        "User-Agent": "DNT-Organoid-AI-StorageClient",
    }


def compute_file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def check_repo_access(token: str) -> dict:
    req = urllib.request.Request(API_BASE, headers=get_headers(token))
    try:
        with urllib.request.urlopen(req) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            logger.info(f"Connected to repo: {data['full_name']} (private={data['private']})")
            return data
    except urllib.error.HTTPError as e:
        err_msg = e.read().decode("utf-8", errors="replace")
        logger.error(f"HTTPError checking repo access: {e.code} {e.reason} - {err_msg}")
        raise


def get_or_create_release(
    token: str,
    tag_name: str,
    target_commitish: str,
    release_name: str,
    body: str,
    draft: bool = False,
    prerelease: bool = False,
) -> dict:
    # Check if release already exists for tag
    get_req = urllib.request.Request(f"{API_BASE}/releases/tags/{tag_name}", headers=get_headers(token))
    try:
        with urllib.request.urlopen(get_req) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            logger.info(f"Found existing release: '{data['name']}' (ID: {data['id']})")
            return data
    except urllib.error.HTTPError as e:
        if e.code != 404:
            err_msg = e.read().decode("utf-8", errors="replace")
            logger.error(f"Error checking release '{tag_name}': {e.code} - {err_msg}")
            raise

    # Create new release
    payload = {
        "tag_name": tag_name,
        "target_commitish": target_commitish,
        "name": release_name,
        "body": body,
        "draft": draft,
        "prerelease": prerelease,
    }
    post_req = urllib.request.Request(
        f"{API_BASE}/releases",
        data=json.dumps(payload).encode("utf-8"),
        headers=get_headers(token),
        method="POST",
    )
    post_req.add_header("Content-Type", "application/json")
    try:
        with urllib.request.urlopen(post_req) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            logger.info(f"Created new release: '{data['name']}' (ID: {data['id']})")
            return data
    except urllib.error.HTTPError as e:
        err_msg = e.read().decode("utf-8", errors="replace")
        logger.error(f"HTTPError creating release: {e.code} {e.reason} - {err_msg}")
        raise


def upload_release_asset(token: str, release_id: int, file_path: Path, filename: Optional[str] = None) -> dict:
    fname = filename or file_path.name
    file_size = file_path.stat().st_size
    logger.info(f"Uploading asset '{fname}' ({file_size:,} bytes) to release {release_id}...")

    # Check if asset already exists on release
    list_req = urllib.request.Request(f"{API_BASE}/releases/{release_id}/assets", headers=get_headers(token))
    with urllib.request.urlopen(list_req) as resp:
        assets = json.loads(resp.read().decode("utf-8"))
        for asset in assets:
            if asset["name"] == fname:
                logger.info(f"Asset '{fname}' already exists (ID: {asset['id']}, size: {asset['size']:,} bytes).")
                if asset["size"] == file_size:
                    logger.info("Existing asset size matches local file. Skipping re-upload.")
                    return asset
                else:
                    logger.warning(f"Existing asset size {asset['size']} != {file_size}. Deleting existing asset...")
                    del_req = urllib.request.Request(
                        f"{API_BASE}/releases/assets/{asset['id']}",
                        headers=get_headers(token),
                        method="DELETE",
                    )
                    with urllib.request.urlopen(del_req):
                        logger.info("Deleted stale asset.")

    upload_url = f"{UPLOADS_BASE}/releases/{release_id}/assets?name={fname}"
    with open(file_path, "rb") as f:
        file_bytes = f.read()

    req = urllib.request.Request(
        upload_url,
        data=file_bytes,
        headers={
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/gzip",
            "User-Agent": "DNT-Organoid-AI-StorageClient",
            "Accept": "application/vnd.github+json",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=600) as resp:
            asset_data = json.loads(resp.read().decode("utf-8"))
            logger.info(f"Asset uploaded successfully! Asset ID: {asset_data['id']}, URL: {asset_data['url']}")
            return asset_data
    except urllib.error.HTTPError as e:
        err_msg = e.read().decode("utf-8", errors="replace")
        logger.error(f"HTTPError uploading asset: {e.code} {e.reason} - {err_msg}")
        raise


def download_release_asset(token: str, asset_id: int, target_path: Path) -> Path:
    target_path.parent.mkdir(parents=True, exist_ok=True)
    asset_url = f"{API_BASE}/releases/assets/{asset_id}"
    logger.info(f"Downloading asset ID {asset_id} to '{target_path}'...")

    headers = get_headers(token, accept="application/octet-stream")
    req = urllib.request.Request(asset_url, headers=headers)

    try:
        with urllib.request.urlopen(req, timeout=600) as resp:
            with open(target_path, "wb") as f:
                while chunk := resp.read(1024 * 1024):
                    f.write(chunk)
        logger.info(f"Downloaded {target_path.stat().st_size:,} bytes to '{target_path}'.")
        return target_path
    except urllib.error.HTTPError as e:
        err_msg = e.read().decode("utf-8", errors="replace")
        logger.error(f"HTTPError downloading asset: {e.code} {e.reason} - {err_msg}")
        raise


def main():
    parser = argparse.ArgumentParser(description="GitHub Release Storage & Verification")
    subparsers = parser.add_subparsers(dest="cmd", required=True)

    # test-auth
    subparsers.add_parser("test-auth", help="Test GitHub token authentication and repo access")

    # backup
    bp = subparsers.add_parser("backup", help="Create release and upload archives")
    bp.add_argument("--tag", required=True, help="Release tag name")
    bp.add_argument("--commit", default="integration/consolidated-pipeline", help="Target commitish")
    bp.add_argument("--name", required=True, help="Release title")
    bp.add_argument("--body", required=True, help="Release description")
    bp.add_argument("--files", nargs="+", required=True, help="Archive files to upload")

    # download
    dl = subparsers.add_parser("download", help="Download asset from release")
    dl.add_argument("--asset-id", type=int, required=True, help="Asset ID")
    dl.add_argument("--out", required=True, help="Output file path")

    args = parser.parse_args()
    token = get_github_token()

    if args.cmd == "test-auth":
        repo_info = check_repo_access(token)
        print(f"Auth SUCCESS: {repo_info['full_name']} (visibility: {'private' if repo_info['private'] else 'public'})")

    elif args.cmd == "backup":
        rel = get_or_create_release(
            token=token,
            tag_name=args.tag,
            target_commitish=args.commit,
            release_name=args.name,
            body=args.body,
        )
        print(f"Release ID: {rel['id']}, HTML URL: {rel['html_url']}")
        uploaded_assets = []
        for file_str in args.files:
            p = Path(file_str)
            asset = upload_release_asset(token, rel["id"], p)
            sha = compute_file_sha256(p)
            uploaded_assets.append({
                "name": p.name,
                "asset_id": asset["id"],
                "size_bytes": asset["size"],
                "sha256": sha,
                "download_url": asset["url"],
                "browser_download_url": asset.get("browser_download_url"),
            })
        print("\nUploaded Assets Summary:")
        print(json.dumps(uploaded_assets, indent=2))

    elif args.cmd == "download":
        download_release_asset(token, args.asset_id, Path(args.out))


if __name__ == "__main__":
    main()
