#!/usr/bin/env python3
"""Build a compact branch brief and ask the decision-arbiter model.

Collects git context for merge-base(base, HEAD)..HEAD, compacts it to the
--max-chars budget and (unless --emit) sends a batched request to
~/.pi/agent/skills/decision-arbiter/arbitrate.py.
"""

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ARBITRATE = Path.home() / ".pi/agent/skills/decision-arbiter/arbitrate.py"


def git(args, root, timeout=30):
    try:
        p = subprocess.run(
            ["git", *args], cwd=root, capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return f"[git {' '.join(args)} timed out]"
    return p.stdout.strip()


def git_ok(args, root):
    p = subprocess.run(["git", *args], cwd=root, capture_output=True, text=True, timeout=30)
    return p.returncode == 0


def clip(text, limit, marker="\n... [truncated]"):
    if len(text) <= limit:
        return text
    return text[: max(0, limit - len(marker))] + marker


def collect(root, base_arg, head, max_chars):
    base = base_arg
    if not git_ok(["rev-parse", "-q", "--verify", base], root):
        alt = f"origin/{base_arg}"
        if git_ok(["rev-parse", "-q", "--verify", alt], root):
            base = alt
        else:
            raise SystemExit(f"base ref not found: {base_arg} (tried {base_arg}, {alt})")
    if not git_ok(["rev-parse", "-q", "--verify", head], root):
        raise SystemExit(f"head ref not found: {head}")
    mb = git(["merge-base", base, head], root)
    if not mb:
        raise SystemExit(f"no merge-base between {base} and {head}")

    branch = git(["rev-parse", "--abbrev-ref", head], root)
    head_sha = git(["rev-parse", head], root)
    mb_short = mb[:7]
    commits = git(["log", "--reverse", "--format=%h %s", f"{mb}..{head}"], root)
    commit_list = commits.splitlines()
    if len(commit_list) > 40:
        commit_list = commit_list[:40] + [f"... ({len(commit_list) - 40} more commits)"]

    diffstat = git(["diff", "--stat", f"{mb}..{head}"], root)
    names = git(["diff", "--name-status", f"{mb}..{head}"], root)
    status = git(["status", "--short"], root)
    diff_src = git(["diff", "-U2", f"{mb}..{head}", "--", "src"], root)
    diff_test = git(["diff", "-U0", f"{mb}..{head}", "--", "test"], root)
    diff_docs = git(["diff", "--stat", f"{mb}..{head}", "--", "docs", "README.md", "AGENTS.md"], root)

    # API-relevant declaration lines touched in src/
    api_lines = []
    for line in git(["diff", "-U0", f"{mb}..{head}", "--", "src"], root).splitlines():
        if not line or line[0] not in "+-":
            continue
        body = line[1:].strip()
        if body.startswith(("export ", "public ", "function ", "mutable struct ", "struct ", "const ")):
            api_lines.append(line)

    # Added test declarations / counts
    test_added = []
    added_tests = 0
    for line in diff_test.splitlines():
        if line.startswith("+") and not line.startswith("+++"):
            body = line[1:].strip()
            if body.startswith("@testset"):
                test_added.append(body)
            if body.startswith(("@test ", "@test_")):
                added_tests += 1

    meta = [
        "Repository: SeqFold.jl (Julia package, dependency-free)",
        f"Branch: {branch}",
        f"Base ref: {base} (merge-base {mb_short})",
        f"Head: {head_sha[:12]}",
        f"Commits: {len(commit_list)}",
        f"Working tree: {'dirty' if status else 'clean'}",
    ]
    if status:
        meta.append("Uncommitted changes:\n" + clip(status, 1200))

    files_section = names or "(no changed files)"
    docs_section = diff_docs or "(no docs changes)"
    api_section = "\n".join(api_lines[:80]) or "(no declaration lines changed)"
    tests_section = (
        f"Added @test count: {added_tests}\n"
        + "\n".join(test_added[:40] or ["(no new @testset lines)"])
    )

    def strip_comments(diff):
        kept = []
        for line in diff.splitlines():
            if line[:1] in "+-" and not line.startswith(("+++", "---")):
                body = line[1:].strip()
                if not body or body.startswith(("#", '"""')):
                    continue
            kept.append(line)
        return "\n".join(kept)

    levels = {
        0: [
            "## Changed files\n" + clip(files_section, 3000),
            "## Diffstat\n" + clip(diffstat, 3000),
            "## API/declaration changes (src/)\n" + api_section,
            "## Test additions (summary)\n" + clip(tests_section, 2500),
            "## Source diff (src/, -U2)\n" + clip(diff_src, 14000),
            "## Test diff (test/, -U0)\n" + clip(diff_test, 6000),
            "## Docs diffstat\n" + docs_section,
        ],
        1: [
            "## Changed files\n" + clip(files_section, 2500),
            "## Diffstat\n" + clip(diffstat, 2500),
            "## API/declaration changes (src/)\n" + api_section,
            "## Test additions (summary)\n" + clip(tests_section, 2000),
            "## Source diff (src/, comments stripped, -U0)\n"
            + clip(strip_comments(git(["diff", "-U0", f"{mb}..{head}", "--", "src"], root)), 10000),
            "## Docs diffstat\n" + docs_section,
        ],
        2: [
            "## Changed files\n" + clip(files_section, 3000),
            "## Diffstat\n" + clip(diffstat, 3000),
            "## API/declaration changes (src/)\n" + api_section,
            "## Test additions\n" + clip(tests_section, 2500),
            "## Docs diffstat\n" + docs_section,
        ],
        3: [
            "## Changed files\n" + clip(files_section, 3000),
            "## Diffstat\n" + clip(diffstat, 3000),
            "## API/declaration changes (src/)\n" + api_section,
            "## Docs diffstat\n" + docs_section,
        ],
        4: ["## Diffstat\n" + clip(diffstat, 3000)],
    }

    commits_text = "## Commit subjects\n" + "\n".join(f"- {c}" for c in commit_list)
    header = "\n".join(meta)
    text = ""
    for level in range(5):
        parts = [header, commits_text, *levels[level]]
        text = "\n\n".join(p for p in parts if p).strip()
        if len(text) <= max_chars or level == 4:
            if len(text) > max_chars:
                text = clip(text, max_chars)
            return text, level
    return text, 4


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default="dev", help="integration branch/ref (default: dev)")
    ap.add_argument("--head", default="HEAD")
    ap.add_argument("--max-chars", type=int, default=24000)
    ap.add_argument("--out", default=str(Path(tempfile.gettempdir()) / "merge_brief_request.json"))
    ap.add_argument("--emit", action="store_true", help="write brief only; do not ask the model")
    ap.add_argument("--show", action="store_true", help="print the compacted brief")
    ap.add_argument("--test-status", default="", help="free-text test/gold gate status")
    ap.add_argument("--model", default=None, help="decision model alias or id (passed to arbitrate.py)")
    ap.add_argument("--arbitrate", default=str(ARBITRATE))
    args = ap.parse_args()

    root = Path(git(["rev-parse", "--show-toplevel"], Path.cwd()) or Path.cwd())
    brief, level = collect(root, args.base, args.head, args.max_chars)
    est_tokens = len(brief) // 4

    state = {
        "repository": "SeqFold.jl",
        "task": "Pre-merge review of a feature branch into the integration branch dev",
        "base": args.base,
        "brief": brief,
        "brief_chars": len(brief),
        "estimated_tokens": est_tokens,
        "compaction_level": level,
        "test_status": args.test_status or "not provided by parent (state gate results explicitly)",
        "note": "The brief is auto-compacted git context for this branch; it is not user approval to merge.",
    }
    request = {
        "state": state,
        "questions": {
            "feature_complete": {
                "type": "bool",
                "instructions": "Is the work on this feature branch complete (implementation, tests, docs) and ready to merge into the integration branch dev?",
                "criteria": {
                    "true": "Complete and ready to merge",
                    "false": "Incomplete or has blocking issues",
                },
            },
            "merge_appropriate": {
                "type": "bool",
                "instructions": "Is merging this branch into dev appropriate now, given the branch context and gate status?",
                "criteria": {
                    "true": "Appropriate to merge into dev now",
                    "false": "Not appropriate yet",
                },
            },
            "recommendation": {
                "type": "choice",
                "instructions": "What should happen with this branch next?",
                "criteria": {
                    "A": "Merge into dev as is",
                    "B": "Fix the identified issues first, then merge",
                    "C": "Hold: do not merge yet, needs more work or evidence",
                },
            },
        },
    }
    Path(args.out).write_text(json.dumps(request, indent=2) + "\n")
    print(f"branch brief: {len(brief)} chars (~{est_tokens} tokens), compaction level {level}")
    print(f"request written: {args.out}")
    if args.show:
        print("----- brief -----")
        print(brief)
        print("----- end brief -----")
    if args.emit:
        return

    arbitrate = Path(args.arbitrate)
    if not arbitrate.exists():
        raise SystemExit(f"arbitrate.py not found at {arbitrate}; run with --emit to only build the brief")
    cmd = [sys.executable, str(arbitrate), "--input", args.out]
    if args.model:
        cmd += ["--model", args.model]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired as exc:
        raise SystemExit("decision arbitrate call timed out after 120s") from exc
    if p.returncode != 0:
        print(p.stderr or p.stdout, file=sys.stderr)
        raise SystemExit(f"arbitrate.py failed with exit {p.returncode}")
    raw = p.stdout.strip()
    try:
        resp = json.loads(raw)
    except json.JSONDecodeError:
        print(raw)
        return
    answers = resp.get("answers", {})
    print(f"decision model: {resp.get('model', 'unknown')}")
    for key in ("feature_complete", "merge_appropriate", "recommendation"):
        ans = answers.get(key)
        if not ans:
            continue
        if ans.get("type") == "bool":
            p_true = ans.get("probability", 0.0)
            verdict = "YES" if ans.get("choice") in (True, "true", "True") or p_true >= 0.5 else "NO"
            print(f"  {key}: {verdict} (P={p_true:.3f})")
        elif ans.get("type") == "choice":
            print(f"  {key}: {ans.get('choice')} (confidence={ans.get('confidence', 0):.3f})")
        else:
            print(f"  {key}: {ans}")
    print("Advisory verdict only: parent owns the decision and the user approves the merge.")


if __name__ == "__main__":
    main()
