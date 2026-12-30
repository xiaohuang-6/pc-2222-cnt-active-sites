#!/usr/bin/env python3
"""Markdown hygiene, math-delimiter balance, header-structure, and leak checker for PC-2222."""
import json
import os
import re
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE"):
    sys.stderr.write("ERROR: refusing to run under -O / PYTHONOPTIMIZE\n")
    sys.exit(2)

REF_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]

LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"answer_keys/",
    r"\baudit/\b",
    r"papers_private/",
    r"sk-[A-Za-z0-9]{20,}",
    r"ghp_[A-Za-z0-9]{20,}",
    r"OPENPHYSICS-BENCH CANARY",
]


def check_math_balance(text, label):
    # Strip fenced code blocks and inline code spans before counting $ / $$
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    # Remove escaped \$
    stripped = stripped.replace(r"\$", "")
    dd = stripped.count("$$")
    if dd % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $$ count = {dd}")
    no_dd = stripped.replace("$$", "")
    sd = no_dd.count("$")
    if sd % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $ count = {sd}")
    if "> ```math" in text:
        raise AssertionError(f"{label}: forbidden '> ```math' found")


def check_leaks(text, label):
    hits = []
    for pat in LEAK_PATTERNS:
        if re.search(pat, text):
            hits.append(pat)
    return hits


def check_issue(path):
    txt = open(path, encoding="utf-8").read()
    check_math_balance(txt, path)
    headers = re.findall(r"^### .*", txt, flags=re.M)
    if headers != REF_HEADERS:
        raise AssertionError(f"Header mismatch:\n  got={headers}\n  exp={REF_HEADERS}")
    nested = re.findall(r"^#### ", txt, flags=re.M)
    if nested:
        raise AssertionError(f"Forbidden nested #### headers found: {len(nested)}")
    hits = check_leaks(txt, path)
    if hits:
        raise AssertionError(f"Leak hits in {path}: {hits}")
    # Verify byte-exact tail from Contributors -> end? Caller passes ref json optionally.
    if len(sys.argv) >= 4 and sys.argv[3].endswith(".json"):
        ref_body = json.load(open(sys.argv[3]))["body"]
        for sec in ["### Contributors", "### Confirmation", "### Credit consent"]:
            def grab(s, h):
                m = re.search(rf"({re.escape(h)}\n.*?)(?=\n### |\Z)", s, flags=re.S)
                if not m:
                    raise AssertionError(f"Missing section {h}")
                return m.group(1).rstrip("\n")
            g = grab(txt, sec)
            e = grab(ref_body, sec)
            if g != e:
                raise AssertionError(f"Tail mismatch in {sec}:\n  got={g!r}\n  exp={e!r}")
    print(f"ISSUE CHECK PASS: {path} (18 exact headers, 0 ####, balanced math, 0 leaks)")


def check_repo_docs():
    total_leaks = 0
    for root, dirs, files in os.walk("."):
        dirs[:] = sorted(d for d in dirs if d not in {".git", "__pycache__", "papers_private"})
        for fn in sorted(files):
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl", ".txt", ".slurm")):
                p = os.path.join(root, fn)
                txt = open(p, encoding="utf-8", errors="replace").read()
                # Skip scanning md_check.py itself for its own leak-pattern regex strings!
                if fn == "md_check.py":
                    continue
                if fn.endswith(".md"):
                    check_math_balance(txt, p)
                hs = check_leaks(txt, p)
                if hs:
                    print(f"LEAK HIT in {p}: {hs}")
                    total_leaks += len(hs)
    print(f"LEAK_HITS={total_leaks}")
    if total_leaks != 0:
        sys.exit(1)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "repo"
    if mode == "repo":
        check_repo_docs()
    elif mode == "issue":
        check_issue(sys.argv[2])
    else:
        sys.stderr.write("Usage: md_check.py repo | issue <file> [ref.json]\n")
        sys.exit(2)


if __name__ == "__main__":
    main()
