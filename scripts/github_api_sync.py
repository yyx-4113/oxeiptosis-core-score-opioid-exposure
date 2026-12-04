#!/usr/bin/env python3
"""Sync the local HEAD commit to GitHub via the REST Git Data API.

Used because git push over HTTPS fails in this environment (proxy 502 / SSL EOF).
Creates blobs for every tracked file, a tree, and a commit on top of origin/main,
then fast-forwards the remote main ref.
"""
import base64
import json
import subprocess
import urllib.request
from pathlib import Path

REPO = "yyx-4113/oxeiptosis-core-score-opioid-exposure"
API = "https://api.github.com"
BASE = Path(__file__).resolve().parents[1]
TOKEN = subprocess.check_output(["gh", "auth", "token"], text=True).strip()


def api(path, method="GET", payload=None):
    data = json.dumps(payload).encode() if payload is not None else None
    req = urllib.request.Request(
        f"{API}{path}", data=data, method=method,
        headers={
            "Authorization": f"Bearer {TOKEN}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2022-11-28",
            "User-Agent": "repo-sync-script",
        },
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read())


def main():
    # 1. Determine remote main SHA.
    remote = api(f"/repos/{REPO}/git/ref/heads/main")
    base_sha = remote["object"]["sha"]
    print("remote main", base_sha[:12])

    # 2. Get the local commit message and all tracked files from git index.
    msg = subprocess.check_output(
        ["git", "log", "-1", "--pretty=%B"], text=True, cwd=BASE
    ).strip()
    files = subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=BASE
    ).decode().split("\0")
    files = [f for f in files if f]

    # 3. Create a blob for each tracked file from the git INDEX, not the working
    # tree.  On Windows the working tree may have CRLF while .gitattributes
    # normalises blobs to LF; uploading working-tree bytes desynchronises the
    # deposited files from the SHA-256 MANIFEST (this broke tag v1.1.0).
    tree = []
    for rel in files:
        content = subprocess.run(["git", "show", ":" + rel], cwd=BASE,
                                 capture_output=True, check=True).stdout
        blob = api(f"/repos/{REPO}/git/blobs", "POST",
                   {"content": base64.b64encode(content).decode(), "encoding": "base64"})
        tree.append({"path": rel, "mode": "100644", "type": "blob", "sha": blob["sha"]})
    print("blobs", len(tree))

    # 4. Create tree on top of remote main's tree.
    new_tree = api(f"/repos/{REPO}/git/trees", "POST",
                   {"base_tree": base_sha, "tree": tree})
    print("tree", new_tree["sha"][:12])

    # 5. Create commit.
    commit = api(f"/repos/{REPO}/git/commits", "POST", {
        "message": msg,
        "tree": new_tree["sha"],
        "parents": [base_sha],
        "author": {"name": "Yongxin Yang", "email": "960856791@qq.com"},
        "committer": {"name": "Yongxin Yang", "email": "960856791@qq.com"},
    })
    print("commit", commit["sha"][:12])

    # 6. Fast-forward main ref.
    api(f"/repos/{REPO}/git/refs/heads/main", "PATCH",
        {"sha": commit["sha"], "force": False})
    print("main updated to", commit["sha"][:12])


if __name__ == "__main__":
    main()
