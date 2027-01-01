"""Exercise Cargo packaging with release outputs present in the source tree."""

from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import tomllib


def main():
    root = Path(__file__).resolve().parents[1]
    package = tomllib.loads((root / "Cargo.toml").read_text())["package"]
    prefix = f"{package['name']}-{package['version']}"
    with tempfile.TemporaryDirectory() as tmp:
        # Use a clean copy so the probes cannot overwrite real release files.
        source = Path(tmp) / "source"
        tracked = subprocess.check_output(["git", "ls-files", "-z"], cwd=root, text=True)
        for name in tracked.rstrip("\0").split("\0"):
            dest = source / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, dest)
        for path in ("artifacts/cli.tar.gz", "artifacts/cli.sha256", "artifacts/sbom.xml",
                     "artifacts/nested/cli.zip", "dist/cli.zip", "tools/__pycache__/probe.pyc"):
            probe = source / path
            probe.parent.mkdir(parents=True, exist_ok=True)
            probe.write_bytes(b"packaging regression probe")
        subprocess.run(["cargo", "package", "--locked", "--no-verify", "--target-dir", tmp],
                       cwd=source, check=True)
        with tarfile.open(Path(tmp) / "package" / f"{prefix}.crate") as archive:
            files = {Path(member.name).relative_to(prefix) for member in archive if member.isfile()}
        missing = {Path("Cargo.toml"), Path("src/lib.rs"), Path("src/bin/kira-enrichment.rs")} - files
        leaks = {path for path in files if path.parts[0] in {"artifacts", "dist"}
                 or "__pycache__" in path.parts or path.suffix == ".pyc"}
        if missing or leaks:
            raise SystemExit(f"Missing crate files {sorted(map(str, missing))}, "
                             f"unexpected generated files {sorted(map(str, leaks))}")
        print(f"Verified {len(files)} files in {prefix}.crate")


if __name__ == "__main__":
    main()
