"""Checks a release tag against the package version, for .github/workflows/release.yml.

    python python/release_version.py v0.1.0      # fails unless the version is 0.1.0
    python python/release_version.py v0.1.0rc2   # sets the version to 0.1.0-rc.2

Rehearsals on TestPyPI need a new version each time, so their number is written into
Cargo.toml and Cargo.lock at build time and never committed.
"""
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
PACKAGE = 'name = "rust_matching_py"\n'


def main(tag):
    parts = re.fullmatch(r"v(\d+\.\d+\.\d+)(?:rc(\d+))?", tag)
    if not parts:
        sys.exit(f"{tag}: expected a tag such as v0.1.0 or v0.1.0rc1")
    version, rc = parts.groups()
    line = f'version = "{version}"\n'
    if line not in (HERE / "Cargo.toml").read_text(encoding="utf-8").split("[dependencies]")[0]:
        sys.exit(f"{tag}: python/Cargo.toml has another version")
    if rc is None:
        return
    for name in ("Cargo.toml", "Cargo.lock"):
        text = (HERE / name).read_text(encoding="utf-8")
        head, tail = text.split(PACKAGE, 1)
        if line not in tail:
            sys.exit(f"{name}: version {version} not found")
        tail = tail.replace(line, f'version = "{version}-rc.{rc}"\n', 1)
        (HERE / name).write_text(head + PACKAGE + tail, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1])
