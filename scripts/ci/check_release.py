"""Validate the release build and detect an earlier publication of its commit."""

from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import time
import tomllib


CRATE = "kira-qc"
INDEX = f"https://index.crates.io/ki/ra/{CRATE}"
VERSION = re.compile(
    r"(?:0|[1-9][0-9]*)\.(?:0|[1-9][0-9]*)\.(?:0|[1-9][0-9]*)"
    r"(?:-(?:0|[1-9][0-9]*|[0-9]*[a-zA-Z-][0-9a-zA-Z-]*)"
    r"(?:\.(?:0|[1-9][0-9]*|[0-9]*[a-zA-Z-][0-9a-zA-Z-]*))*)?"
)
REVISION = re.compile(r"[0-9a-f]{40}")


def release_version(package, tag):
    if package["name"] != CRATE:
        raise ValueError(f"Expected package {CRATE}")
    version = package["version"]
    if not VERSION.fullmatch(version) or tag not in (version, f"v{version}"):
        raise ValueError("The release tag must match the Cargo.toml package version")
    return version


def fetch(url):
    return subprocess.check_output(
        [
            "curl", "--fail", "--silent", "--show-error", "--retry", "3",
            "--max-time", "30", "--header", "Cache-Control: no-cache", url,
        ]
    )


def published_checksum(index, version):
    entries = [json.loads(line) for line in index.splitlines()]
    if not entries or any(
        not isinstance(entry, dict)
        or entry.get("name") != CRATE
        or not isinstance(entry.get("vers"), str)
        or not isinstance(entry.get("cksum"), str)
        or not re.fullmatch(r"[0-9a-f]{64}", entry["cksum"])
        for entry in entries
    ):
        raise ValueError(f"Invalid crates.io index for {CRATE}")
    return next((entry["cksum"] for entry in entries if entry["vers"] == version), None)


def validate_archive(archive, checksum, version, revision):
    if sha256(archive).hexdigest() != checksum:
        raise ValueError("The published archive does not match the registry checksum")
    with tarfile.open(fileobj=BytesIO(archive), mode="r:gz") as contents:
        vcs_path = f"{CRATE}-{version}/.cargo_vcs_info.json"
        with contents.extractfile(vcs_path) as metadata:
            vcs = json.load(metadata)
    if vcs["git"]["sha1"] != revision or vcs["git"].get("dirty", False):
        raise ValueError("The crate version already exists for a different source revision")


def git_revision(ref):
    return subprocess.check_output(
        ["git", "rev-parse", "--verify", f"{ref}^{{commit}}"], text=True,
    ).strip()


def registry_checksum(version, wait=False):
    for attempt in range(12 if wait else 1):
        if attempt:
            time.sleep(10)
        checksum = published_checksum(fetch(INDEX), version)
        if checksum is not None or not wait:
            return checksum
    raise TimeoutError(f"Registry did not expose {CRATE} {version} after publication")


def main():
    with Path("Cargo.toml").open("rb") as manifest:
        package = tomllib.load(manifest)["package"]
    version = release_version(package, os.environ["RELEASE_TAG"])
    event_revision = os.environ["RELEASE_REVISION"]
    if not REVISION.fullmatch(event_revision):
        raise ValueError("Expected a GitHub event commit SHA")
    revision = git_revision("HEAD")
    if revision != git_revision(event_revision):
        raise ValueError("The checkout does not match the release event revision")

    checksum = registry_checksum(version, wait=os.environ.get("VERIFY_PUBLISHED") == "true")
    if checksum is not None:
        archive = fetch(f"https://static.crates.io/crates/{CRATE}/{CRATE}-{version}.crate")
        validate_archive(archive, checksum, version, revision)
        print(f"{CRATE} {version} verified for {revision}.")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"version={version}", file=output)
        print(f"revision={revision}", file=output)
        print(f"available={str(checksum is None).lower()}", file=output)


if __name__ == "__main__":
    main()
