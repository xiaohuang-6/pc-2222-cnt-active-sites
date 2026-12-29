#!/usr/bin/env python3
"""Build SHA-256 manifest.json for reproducible verification of PC-2222."""
import hashlib
import json
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)

# Deterministic tracked files (exclude manifest.json itself, .git, __pycache__, *.pyc)
SKIP_FILES = {"manifest.json"}
SKIP_DIRS = {".git", "__pycache__", "papers_private"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "write"
    entries = []
    for root, dirs, files in os.walk("."):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for fn in sorted(files):
            if fn in SKIP_FILES or fn.endswith(".pyc") or fn.endswith(".pyo"):
                continue
            rel = os.path.normpath(os.path.join(root, fn)).replace(os.sep, "/")
            if rel.startswith("./"):
                rel = rel[2:]
            entries.append({"path": rel, "sha256": sha256_file(rel), "bytes": os.path.getsize(rel)})
    entries.sort(key=lambda e: e["path"])

    if mode == "verify":
        if not os.path.exists("manifest.json"):
            sys.stderr.write("manifest.json missing\n")
            sys.exit(1)
        m = json.load(open("manifest.json"))
        exp = {e["path"]: (e["sha256"], e["bytes"]) for e in m["files"]}
        got = {e["path"]: (e["sha256"], e["bytes"]) for e in entries}
        if exp != got:
            missing = sorted(set(exp) - set(got))
            extra = sorted(set(got) - set(exp))
            changed = sorted(p for p in set(exp) & set(got) if exp[p] != got[p])
            sys.stderr.write(f"MANIFEST MISMATCH: missing={missing} extra={extra} changed={changed}\n")
            sys.exit(1)
        print(f"MANIFEST PASS: {len(entries)} files verified")
    else:
        with open("manifest.json", "w") as fp:
            json.dump({"schema": "pc-manifest/1", "file_count": len(entries), "files": entries}, fp, indent=2)
            fp.write("\n")
        print(f"MANIFEST WRITTEN: {len(entries)} files")


if __name__ == "__main__":
    main()
