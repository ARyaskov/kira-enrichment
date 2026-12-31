"""Plan or publish the tagged kira-enrichment version using the public sparse index."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import time
import tomllib
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


NAME = "kira-enrichment"
INDEX = f"https://index.crates.io/ki/ra/{NAME}"
USER_AGENT = f"{NAME} release workflow (https://github.com/ARyaskov/{NAME})"


def tagged_version():
    with Path("Cargo.toml").open("rb") as stream:
        package = tomllib.load(stream)["package"]
    version = package["version"]
    if package["name"] != NAME or os.environ["GITHUB_REF"] != f"refs/tags/v{version}":
        raise ValueError("The tag and package identity must match Cargo.toml")
    return version


def published(version):
    request = Request(INDEX, headers={"User-Agent": USER_AGENT})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=15) as response:
                entries = [json.loads(line) for line in response]
            break
        except HTTPError as error:
            error.close()
            if error.code == 404:
                print("Crate absent from the index. First publication requires the owner.")
                return False
            if attempt == 2 or (error.code != 429 and error.code < 500):
                raise
        except (URLError, TimeoutError):
            if attempt == 2:
                raise
        time.sleep(2 ** attempt)

    versions = {}
    for row in entries:
        if (row["name"] != NAME or not isinstance(row["vers"], str) or not row["vers"]
                or not isinstance(row["yanked"], bool) or row["vers"] in versions):
            raise ValueError("Invalid crates.io index entry")
        versions[row["vers"]] = row["yanked"]
    if not versions:
        raise ValueError("Empty crates.io index")
    if versions.get(version):
        raise RuntimeError(f"{NAME} {version} is yanked. Resolve the yank or bump the version.")
    return version in versions


def run(upload):
    version = tagged_version()
    exists = published(version)
    if exists:
        print(f"Skipping existing {NAME} {version}")
    if not upload:
        if output := os.environ.get("GITHUB_OUTPUT"):
            with open(output, "a", encoding="utf-8") as stream:
                print(f"pending={str(not exists).lower()}", file=stream)
        if not exists:
            print(f"Pending {NAME} {version}")
        return
    if exists:
        return
    if not os.environ.get("CARGO_REGISTRY_TOKEN"):
        raise RuntimeError("Trusted Publishing did not provide a crates.io token")
    subprocess.run(["cargo", "publish", "--locked", "--registry", "crates-io"], check=True)
    for attempt in range(13):
        if published(version):
            return
        if attempt < 12:
            time.sleep(5)
    raise RuntimeError(f"{NAME} {version} not visible after upload. Check the index before retrying.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish", action="store_true", help="Recheck the index and upload if absent")
    run(parser.parse_args().publish)
