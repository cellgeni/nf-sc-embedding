#!/usr/bin/env python3
"""Copy the snapshots an nf-test job updated from its copy of the repository back into the repository.

    python3 tests/scripts/merge_snapshots.py <since> <copy> <repo>

A shard's copy of a snapshot file holds every entry the file had when the job started, and other shards update other
entries of the same file meanwhile (tests/main.nf.test.snap holds every test profile's). So only the entries whose
timestamp is at or after <since> (the job's start, as `date +%Y-%m-%dT%H:%M:%S` prints it; nf-test writes local time)
replace the repository's, under a lock (.nf-test-shards/snapshots.lock) that the jobs share. Standard library only.
"""

import fcntl
import json
import sys
from pathlib import Path


def main(since: str, copy: Path, repo: Path) -> None:
    for snap in sorted(p for d in ("modules", "tests") for p in (copy / d).rglob("*.nf.test.snap")):
        entries = json.loads(snap.read_text())
        updated = {k: v for k, v in entries.items() if v.get("timestamp", "") >= since}
        if not updated:
            continue
        target = repo / snap.relative_to(copy)
        (repo / ".nf-test-shards").mkdir(exist_ok=True)
        with open(repo / ".nf-test-shards" / "snapshots.lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            merged = json.loads(target.read_text()) if target.exists() else {}
            merged.update(updated)
            target.write_text(json.dumps(dict(sorted(merged.items())), indent=4, ensure_ascii=False))
        for name in sorted(updated):
            print(f"updated {target.relative_to(repo)}: {name}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve())
