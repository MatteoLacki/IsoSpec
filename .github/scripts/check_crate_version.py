"""Checks, before a release publishes anything, that the Rust crate can be
published: its version must carry the library's VERSION as build metadata
(`0.2.0+2.6.3`), and crates.io must not already have that crate version.

crates.io ignores build metadata when comparing versions, so `0.2.0+2.6.4`
is the same version as an already published `0.2.0+2.6.3` and would be
refused. Every library release therefore needs a new crate version, even
when the Rust API is unchanged. Without this check the refusal would come
from the publishing job itself, after PyPI had already taken the wheels.

Exits 0 when the version is new, 1 when it is not (or the metadata is wrong).
Any failure to ask crates.io is an error too: better a rerun than a guess.
"""

import json
import sys
import tomllib
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
# crates.io refuses API requests without a User-Agent naming the client.
USER_AGENT = "isospec-release-check (github.com/MatteoLacki/IsoSpec)"


def main():
    package = tomllib.loads((REPO_ROOT / "Cargo.toml").read_text(encoding="utf-8"))["package"]
    name, version = package["name"], package["version"]
    library = (REPO_ROOT / "VERSION").read_text(encoding="utf-8").strip()

    base, _, metadata = version.partition("+")
    if metadata != library:
        print(f"::error::crate version {version} must end in +{library} (VERSION)")
        return 1

    # The endpoint returns every version at once today; meta.next_page is
    # followed in case it starts paginating.
    published, url = [], f"https://crates.io/api/v1/crates/{name}/versions"
    while url:
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(request, timeout=60) as response:
            page = json.load(response)
        published += [v["num"] for v in page["versions"]]
        next_page = (page.get("meta") or {}).get("next_page")
        url = f"https://crates.io/api/v1/crates/{name}/versions{next_page}" if next_page else None

    clashes = [v for v in published if v.partition("+")[0] == base]
    if clashes:
        print(f"::error::crates.io already has {name} {', '.join(clashes)}: "
              f"{version} counts as the same version there (build metadata is ignored). "
              f"Bump the crate version in Cargo.toml and rust/CHANGELOG.md.")
        return 1
    print(f"{name} {version} is new on crates.io (published: {', '.join(published) or 'none'})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
