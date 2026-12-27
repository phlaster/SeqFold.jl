#!/usr/bin/env bash
# Print the JuliaRegistrator trigger comment (with Release notes) and checklist.
set -euo pipefail

ROOT="$(git rev-parse --show-toplevel)"
cd "$ROOT"

branch=""
subdir=""
notes_file=""
commit="HEAD"
no_prechecks=0
allow_unpushed=0
trigger_only=0

while [ $# -gt 0 ]; do
    case "$1" in
        --branch) branch="${2:?--branch needs a value}"; shift 2 ;;
        --subdir) subdir="${2:?--subdir needs a value}"; shift 2 ;;
        --notes-file) notes_file="${2:?--notes-file needs a value}"; shift 2 ;;
        --commit) commit="${2:?--commit needs a value}"; shift 2 ;;
        --no-prechecks) no_prechecks=1; shift ;;
        --allow-unpushed) allow_unpushed=1; shift ;;
        --trigger-only) trigger_only=1; shift ;;
        -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done

version="$(git show "$commit:Project.toml" | grep -E '^version = "' | head -1 | sed -E 's/^version = "([^"]+)".*/\1/')"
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

# Curated notes file, or an auto-draft grouped by changed paths.
if [ -n "$notes_file" ]; then
    [ -f "$notes_file" ] || { echo "notes file not found: $notes_file" >&2; exit 1; }
    notes="$(cat "$notes_file")"
else
    prev="$(git describe --tags --abbrev=0 2>/dev/null || true)"
    range="$commit"
    if [ -n "$prev" ]; then range="$prev..$commit"; fi
    model="" docs="" ci="" maint="" other=""
    while IFS= read -r line; do
        [ -n "$line" ] || continue
        sha="${line%% *}"
        subj="${line#* }"
        files="$(git show --name-only --format='' "$sha" 2>/dev/null || true)"
        bullet="- $subj"
        if printf '%s\n' "$files" | grep -qE '^(src/|test/)'; then
            model="$model$bullet"$'\n'
        elif printf '%s\n' "$files" | grep -qE '^(docs/|README\.md)'; then
            docs="$docs$bullet"$'\n'
        elif printf '%s\n' "$files" | grep -qE '^\.github/'; then
            ci="$ci$bullet"$'\n'
        elif printf '%s\n' "$files" | grep -qE '^(AGENTS\.md|\.agents/)'; then
            maint="$maint$bullet"$'\n'
        else
            other="$other$bullet"$'\n'
        fi
    done < <(git log --reverse --format='%h %s' "$range")
    notes="## Breaking changes

- (to verify: list public API/behaviour changes or state \"None in the public API.\")
"
    [ -n "$model" ] && notes="$notes
## Model and validation

$model"
    [ -n "$docs" ] && notes="$notes
## Documentation

$docs"
    [ -n "$ci" ] && notes="$notes
## CI

$ci"
    [ -n "$other" ] && notes="$notes
## Other

$other"
    [ -n "$maint" ] && notes="$notes
## Maintenance

$maint"
    notes="$(printf '%s' "$notes" | sed -e :a -e '/^\n*$/{$d;N;ba' -e '}')"
    notes="DRAFT AUTO-GROUPED — edit before posting.
$notes"
fi

sha="$(git rev-parse --short "$commit")"
remote="$(git remote get-url origin | sed -E 's#(git@github.com:|https://github.com/)##; s#\.git$##')"

cat <<EOF
## Post on the release commit page
https://github.com/$remote/commit/$(git rev-parse "$commit")
(or on any issue/PR of the repository)

----- BEGIN TRIGGER COMMENT -----
$trigger

Release notes:

$notes
----- END TRIGGER COMMENT -----

## Preconditions checked
Version: v$version, commit $sha, tag v$version not created locally

## After registration (not part of the comment)
1. Post the trigger comment (needs explicit user approval first).
2. Wait for the JuliaRegistrator General-registry PR and the TagBot-created
   v$version tag/GitHub release (~15 minutes).
3. Do not tag or edit the registry manually when the standard flow applies.
4. Record the commit SHA, tag/release URL, registry PR link and any downstream
   compatibility notes in the final report.
EOF
