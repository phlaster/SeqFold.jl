#!/usr/bin/env bash
# Print the JuliaRegistrator trigger comment and a release-notes draft.
set -euo pipefail

ROOT="$(git rev-parse --show-toplevel)"
cd "$ROOT"

branch=""
subdir=""
no_prechecks=0
allow_unpushed=0
trigger_only=0

while [ $# -gt 0 ]; do
    case "$1" in
        --branch) branch="${2:?--branch needs a value}"; shift 2 ;;
        --subdir) subdir="${2:?--subdir needs a value}"; shift 2 ;;
        --no-prechecks) no_prechecks=1; shift ;;
        --allow-unpushed) allow_unpushed=1; shift ;;
        --trigger-only) trigger_only=1; shift ;;
        -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done

version="$(grep -E '^version = "' Project.toml | head -1 | sed -E 's/^version = "([^"]+)".*/\1/')"
[ -n "$version" ] || { echo "cannot read version from Project.toml" >&2; exit 1; }

fail=0
if [ "$no_prechecks" -eq 0 ]; then
    cur_branch="$(git branch --show-current)"
    if [ "$cur_branch" != "master" ]; then
        echo "WARN: current branch is '$cur_branch', expected master" >&2
        fail=1
    fi
    if [ -n "$(git status --porcelain)" ]; then
        echo "WARN: working tree is not clean" >&2
        git status --short >&2
        fail=1
    fi
    if git rev-parse -q --verify "refs/tags/v$version" >/dev/null; then
        echo "WARN: tag v$version already exists" >&2
        fail=1
    fi
    if [ "$allow_unpushed" -eq 0 ]; then
        if ! git rev-parse -q --verify "refs/remotes/origin/master" >/dev/null; then
            echo "WARN: origin/master is not available" >&2
            fail=1
        elif [ "$(git rev-parse HEAD)" != "$(git rev-parse origin/master)" ]; then
            echo "WARN: HEAD is not pushed to origin/master" >&2
            fail=1
        fi
    fi
    grep -q '^\[compat\]' Project.toml || { echo "WARN: [compat] missing in Project.toml" >&2; fail=1; }
    if [ "$fail" -ne 0 ]; then
        echo "Preconditions failed. Re-run with --no-prechecks/--allow-unpushed only if intentional." >&2
        exit 1
    fi
fi

trigger="@JuliaRegistrator register"
if [ -n "$branch" ]; then trigger="$trigger branch=$branch"; fi
if [ -n "$subdir" ]; then trigger="$trigger subdir=$subdir"; fi

if [ "$trigger_only" -eq 1 ]; then
    printf '%s\n' "$trigger"
    exit 0
fi

sha="$(git rev-parse --short HEAD)"
prev="$(git describe --tags --abbrev=0 2>/dev/null || true)"

cat <<EOF
## Registration trigger

Version: v$version
Commit:  $sha ($(git rev-parse HEAD))
Post this as a GitHub comment on the release commit page
(https://github.com/$(git remote get-url origin | sed -E 's#(git@github.com:|https://github.com/)##; s#\.git$##')/commit/$(git rev-parse HEAD))
or on any issue/PR of the repository:

$trigger

Optional forms:
  @JuliaRegistrator register branch=NAME
  @JuliaRegistrator register subdir=PATH
EOF

echo
echo "## Release notes draft (v$version)"
if [ -n "$prev" ]; then
    echo "Diff since $prev: \`git log --format='- %s' $prev..HEAD\`"
    echo
    git log --reverse --format='- %s' "$prev..HEAD"
else
    echo "- (no previous tag found; list the changes manually)"
fi

cat <<'EOF'

## After registration

1. Post the trigger comment (needs explicit user approval first).
2. Wait for the JuliaRegistrator General-registry PR and the TagBot-created
   vX.Y.Z tag/GitHub release (~15 minutes).
3. Do not tag or edit the registry manually when the standard flow applies.
4. Record the commit SHA, tag/release URL, registry PR link and any DePPA
   compat follow-up in the final report.
EOF
