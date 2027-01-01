"""Create the tagged GitHub release once, preserving existing assets on reruns."""

import json
import os
from pathlib import Path
import subprocess


def release(tag, artifacts):
    files = sorted(path for path in artifacts.iterdir() if path.is_file())
    if not files:
        raise RuntimeError("No release artifacts")
    pages = json.loads(subprocess.check_output([
        "gh", "api", "--paginate", "--slurp", "repos/{owner}/{repo}/releases?per_page=100",
    ]))
    for page in pages:
        for item in page:
            if item["tag_name"] != tag:
                continue
            if item["draft"]:
                raise RuntimeError(f"Review the existing draft for {tag} before publishing")
            missing = {path.name for path in files} - {asset["name"] for asset in item["assets"]}
            if missing:
                raise RuntimeError(f"Review missing assets for {tag}: {sorted(missing)}")
            print(f"Keeping existing GitHub release {tag} and its assets")
            return
    subprocess.run(["gh", "release", "create", tag, *files, "--verify-tag", "--generate-notes"],
                   check=True)


def main():
    release(os.environ["GITHUB_REF_NAME"], Path(os.environ.get("RUNNER_TEMP", ".")) / "artifacts")


if __name__ == "__main__":
    main()
