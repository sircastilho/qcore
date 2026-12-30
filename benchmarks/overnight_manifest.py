"""Inventory local overnight artifacts. Verify against the current tree and Git index."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = Path("results/task_11J/overnight_manifest.json")
TASKS = ["11J", "12G", "13", *("13" + suffix for suffix in "BCDEFGHIJK")]
EXCLUDED = {OUTPUT, OUTPUT.with_suffix(".tmp"), OUTPUT.with_name("NIGHT.md")}


def paths():
    yield Path("benchmarks/overnight_manifest.py")
    yield Path("reports/style11.typ")
    for task in TASKS:
        for folder in ("results", "figures"):
            for item in (ROOT / folder / f"task_{task}").rglob("*"):
                rel = item.relative_to(ROOT)
                if item.is_symlink():
                    raise ValueError(f"Unexpected symbolic link: {rel}")
                if item.is_file() and rel not in EXCLUDED and "__pycache__" not in rel.parts:
                    yield rel
        for folder in ("benchmarks", "tests"):
            for item in (ROOT / folder).glob("*.py"):
                if item.stem.lower().endswith(task.lower()):
                    yield item.relative_to(ROOT)
        for item in (ROOT / "reports").glob("*.*"):
            if item.stem.lower() == f"task_{task.lower()}":
                yield item.relative_to(ROOT)


def inventory():
    tracked = set(subprocess.check_output(
        ["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0"))
    records = {}
    for rel in sorted(set(paths())):
        source = ROOT / rel
        if source.resolve() != source:
            raise ValueError(f"Unexpected symbolic link: {rel}")
        with source.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        records[rel.as_posix()] = {"sha256": digest, "git_tracked": rel.as_posix() in tracked}
    return {"tasks": TASKS, "files": records,
            "missing_pdfs": [t for t in TASKS if f"reports/task_{t}.pdf" not in records]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Compare without writing")
    args = parser.parse_args()
    current = inventory()
    target = ROOT / OUTPUT
    files = current["files"]
    print(len(files), "files,", sum(r["git_tracked"] for r in files.values()), "tracked")
    if current["missing_pdfs"]:
        print("Missing task PDFs:", current["missing_pdfs"])
    if args.verify:
        saved = json.loads(target.read_text(encoding="utf-8"))
        if saved != current:
            old = saved["files"]
            for name in sorted(set(files) | set(old)):
                if files.get(name) != old.get(name):
                    print("Added" if name not in old else "Removed" if name not in files else "Changed", name)
            raise SystemExit("Inventory mismatch")
        if current["missing_pdfs"]:
            raise SystemExit("Incomplete report set")
        print("Verified local snapshot")
    else:
        temporary = target.with_suffix(".tmp")
        temporary.write_text(json.dumps(current, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        temporary.replace(target)


if __name__ == "__main__":
    main()
