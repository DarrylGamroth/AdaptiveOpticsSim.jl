#!/usr/bin/env python3
"""Copy the SPIDERS wait benchmark locks and align AOS across each LOAD_PATH."""
import argparse
from pathlib import Path
import re


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("wait_archive", type=Path)
    cli.add_argument("archive", type=Path)
    cli.add_argument("baseline_checkout", type=Path)
    args = cli.parse_args()
    wait_archive = args.wait_archive.resolve()
    archive = args.archive.resolve()
    baseline = args.baseline_checkout.resolve()
    for variant, checkout in (("baseline", baseline), ("candidate", archive / "candidate")):
        for backend in ("cpu", "cuda", "amd"):
            template = wait_archive / f"candidate-{backend}-env"
            output = archive / f"{variant}-{backend}-env"
            output.mkdir(exist_ok=True)
            for name in ("Project.toml", "Manifest.toml"):
                contents = (template / name).read_text()
                original = re.search(r'^AdaptiveOpticsSim = \{path = "([^"]+)"\}$',
                    (template / "Project.toml").read_text(), re.M)[1]
                (output / name).write_text(contents.replace(original, str(checkout)))

        template = wait_archive / "instrument-env"
        output = archive / f"{variant}-instrument-env"
        output.mkdir(exist_ok=True)
        (output / "Project.toml").write_bytes((template / "Project.toml").read_bytes())
        manifest = (template / "Manifest.toml").read_text()
        start, end = (manifest.index(f"[[deps.{dep}]]") for dep in
            ("AdaptiveOpticsSim", "AdaptiveOpticsSimPipeWireHIL"))
        section = re.sub(r'^git-tree-sha1 = .*\nregistries = .*\n',
            f'path = "{checkout}"\n', manifest[start:end], count=1, flags=re.M)
        (output / "Manifest.toml").write_text(manifest[:start] + section + manifest[end:])


if __name__ == "__main__":
    main()
