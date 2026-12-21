#!/usr/bin/env python3
"""Update PipeModules/PipePaths/programs_path with the paths of the conda environment.

Only the keys of the epidemiological part are modified (snippy, snippy-core,
qualimap, bedtools, samtools, gubbins, snpdists, python3, clusters). All other
lines, the comments and the keys of other programs are left exactly as they are.
A backup (programs_path.bak) is saved the first time the file is modified.
"""
import argparse
import os
import re
import shutil
import sys
from pathlib import Path

# key in programs_path -> candidate executables in <environment>/bin
TOOLS = {
    "snippy": ["snippy"],
    "snippy-core": ["snippy-core"],
    "qualimap": ["qualimap"],
    "bedtools": ["bedtools"],
    "samtools": ["samtools"],
    "gubbins": ["run_gubbins.py", "gubbins"],
    "snpdists": ["snp-dists"],
    "python3": ["python3", "python"],
}
# key -> script that must be inside the repository
REPO_SCRIPTS = {"clusters": "GetClustersUpdated.py"}

KEY_RE = re.compile(r"^\s*([A-Za-z0-9_.\-]+)\s*=\s*(.*?)\s*$")
SKIP_DIRS = {".git", "__pycache__", "references", "node_modules"}


def is_exec(p: Path) -> bool:
    return p.is_file() and os.access(p, os.X_OK)


def find_in_repo(repo: Path, name: str):
    """Look for a file by name inside the repository (the shallowest match)."""
    hits = []
    for root, dirs, files in os.walk(repo):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        if name in files:
            hits.append(Path(root) / name)
    return sorted(hits, key=lambda p: len(p.parts))[0] if hits else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--env-prefix", required=True,
                    help="Path of the conda environment (the one that contains bin/)")
    here = Path(__file__).resolve().parent
    default_repo = here.parent if here.name == "scripts" else here
    ap.add_argument("--repo", default=str(default_repo),
                    help="Repository folder (default: the folder of this script, "
                         "or its parent folder if it is inside scripts/)")
    ap.add_argument("--file", default=None,
                    help="programs_path file (default: <repo>/PipeModules/PipePaths/programs_path)")
    ap.add_argument("--dry-run", action="store_true",
                    help="Show the changes without writing anything")
    args = ap.parse_args()

    env_bin = Path(args.env_prefix) / "bin"
    repo = Path(args.repo).resolve()
    pfile = Path(args.file) if args.file else repo / "PipeModules" / "PipePaths" / "programs_path"

    if not env_bin.is_dir():
        sys.exit(f"ERROR: {env_bin} does not exist")

    # 1. Resolve the new path of each program
    new_values, problems = {}, []
    for key, names in TOOLS.items():
        for n in names:
            if is_exec(env_bin / n):
                new_values[key] = str(env_bin / n)
                break
        else:
            problems.append((key, f"cannot find {' or '.join(names)} in {env_bin}"))
    for key, fname in REPO_SCRIPTS.items():
        found = find_in_repo(repo, fname)
        if found:
            new_values[key] = str(found)
        else:
            problems.append((key, f"cannot find {fname} inside {repo} (copy it into the repository)"))

    managed = set(TOOLS) | set(REPO_SCRIPTS)

    # 2. Rewrite the file keeping everything else
    lines = pfile.read_text().splitlines() if pfile.exists() else []
    out, report, done, untouched = [], [], set(), []
    for line in lines:
        m = None if line.lstrip().startswith("#") else KEY_RE.match(line)
        if m:
            key, old = m.group(1), m.group(2)
            if key in new_values and key not in done:
                done.add(key)
                new = new_values[key]
                out.append(f"{key}={new}")
                report.append((key, old, new, "unchanged" if old == new else "UPDATED"))
                continue
            if key not in managed:
                untouched.append((key, old))
        out.append(line)
    for key, new in new_values.items():
        if key not in done:
            out.append(f"{key}={new}")
            report.append((key, "", new, "ADDED"))

    # 3. Write (with a backup)
    if not args.dry_run:
        pfile.parent.mkdir(parents=True, exist_ok=True)
        bak = pfile.with_name(pfile.name + ".bak")
        if pfile.exists() and not bak.exists():
            shutil.copy2(pfile, bak)
        pfile.write_text("\n".join(out) + "\n")

    # 4. Report
    print(f"{'[DRY-RUN] ' if args.dry_run else ''}File: {pfile}")
    for key, old, new, status in report:
        print(f"  {status:<12} {key:<12} {new}")
        if status == "UPDATED":
            print(f"  {'':<12} {'':<12} (before: {old})")
    for key, why in problems:
        print(f"  WARNING      {key:<12} {why}; left as it was")
    stale = [(k, v) for k, v in untouched if not Path(v).exists()]
    if untouched:
        print("  Not modified (not part of this environment): " + ", ".join(k for k, _ in untouched))
    for k, v in stale:
        print(f"  WARNING      {k:<12} the path {v} does NOT exist on this machine")


if __name__ == "__main__":
    main()
