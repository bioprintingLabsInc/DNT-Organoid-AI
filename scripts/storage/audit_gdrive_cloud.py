"""Resumable, rate-limit-safe Google Drive cloud inventory & permission audit.

Uses `gdrive readonly ls` and `gdrive readonly permissions` to retrieve actual
Google Drive cloud file IDs, webViewLinks, sizes, and sharing permissions
under DNT_Organoid_AI (1-yznMG_ufKBIgqAyKOucoL8H1w4k6Eae).
"""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
ROOT_FOLDER_ID = "1-yznMG_ufKBIgqAyKOucoL8H1w4k6Eae"
OUT_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/gdrive_cloud_inventory.json"


def build_ls_args(folder_id: str) -> list[str]:
    """Build `gdrive readonly ls` arguments with unlimited pagination (--max 0)."""
    return ["ls", folder_id, "--max", "0"]


def _run_gdrive_json(args: list[str], max_retries: int = 8) -> Any:
    delay = 15.0
    cmd_str = "gdrive readonly " + " ".join(args) + " --json"
    for attempt in range(max_retries):
        proc = subprocess.run(
            cmd_str,
            shell=True,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            return json.loads(proc.stdout.lstrip("\ufeff"))
        err = (proc.stderr or proc.stdout or "").lower()
        if "ratelimitexceeded" in err or "quota exceeded" in err or "403" in err:
            time.sleep(min(delay, 65.0))
            delay = min(delay * 1.5, 65.0)
            continue
        raise RuntimeError(f"gdrive readonly {' '.join(args)} failed: {proc.stderr or proc.stdout}")
    raise RuntimeError(f"gdrive readonly {' '.join(args)} exceeded retries due to rate limit")


def main() -> None:
    fresh = "--fresh" in sys.argv
    if OUT_JSON.exists() and not fresh:
        state = json.loads(OUT_JSON.read_text(encoding="utf-8"))
    else:
        state = {
            "root_folder_id": ROOT_FOLDER_ID,
            "root_url": f"https://drive.google.com/drive/folders/{ROOT_FOLDER_ID}",
            "root_permissions": [],
            "folders_scanned": {},
            "folder_ids": {},
            "files": {},
            "duplicate_paths": [],
        }

    if not state.get("root_permissions"):
        state["root_permissions"] = _run_gdrive_json(["permissions", ROOT_FOLDER_ID])
        OUT_JSON.write_text(json.dumps(state, indent=2), encoding="utf-8")

    queue: list[tuple[str, str]] = [(ROOT_FOLDER_ID, "")]
    while queue:
        fid, prefix = queue.pop(0)
        if fid in state["folders_scanned"]:
            for item in state["folders_scanned"][fid]:
                if item.get("mimeType") == "application/vnd.google-apps.folder":
                    sub_p = f"{prefix}/{item['name']}" if prefix else item["name"]
                    queue.append((item["id"], sub_p))
            continue

        time.sleep(1.0)
        items = _run_gdrive_json(build_ls_args(fid))
        state["folders_scanned"][fid] = items
        for item in items:
            name = item["name"]
            rel = f"{prefix}/{name}" if prefix else name
            if item.get("mimeType") == "application/vnd.google-apps.folder":
                state.setdefault("folder_ids", {})[rel] = item["id"]
                queue.append((item["id"], rel))
            else:
                if rel in state["files"] and state["files"][rel].get("id") != item["id"]:
                    state.setdefault("duplicate_paths", []).append({"path": rel, "id_existing": state["files"][rel]["id"], "id_duplicate": item["id"]})
                state["files"][rel] = {
                    "id": item["id"],
                    "name": name,
                    "size": int(item.get("size", 0) or 0),
                    "modifiedTime": item.get("modifiedTime", ""),
                    "url": f"https://drive.google.com/file/d/{item['id']}/view",
                }
        OUT_JSON.write_text(json.dumps(state, indent=2), encoding="utf-8")

    print(
        json.dumps(
            {
                "root_folder_id": ROOT_FOLDER_ID,
                "folders_scanned": len(state["folders_scanned"]),
                "cloud_files_found": len(state["files"]),
                "root_permissions_count": len(state["root_permissions"]),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
