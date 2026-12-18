"""Get pinned public test dependencies. Linux users provide SeqKit on PATH."""

import csv
import hashlib
import os
import tarfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOOLS = HERE / "tools"
RELEASES = {
    "hairpin.fa": (
        "https://mirbase.org/download/hairpin.fa",
        "0b315c6071e84ee3bd8357c9696845f99b55842ec1cf8a83116fa01749467a5b",
    ),
    "mirdeep2.tar.gz": (
        "https://codeload.github.com/rajewsky-lab/mirdeep2/tar.gz/0a7bde6a00735a6cff7b742433c16d046c1d0ff4",
        "6f69beebae74b8ea5c0d868f85ca373576e0794e2f3c7bfc6aafd9ff9091f009",
    ),
    "seqkit.tar.gz": (
        "https://github.com/shenwei356/seqkit/releases/download/v2.14.0/seqkit_windows_amd64.exe.tar.gz",
        "f4501cff43292059d8a49b93289a365cd433626cac6d5a704541f080ad56773f",
    ),
}


def fetch():
    TOOLS.mkdir(exist_ok=True)
    with (HERE / "sources.tsv").open("w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["file", "url", "sha256"])
        for name, (url, digest) in RELEASES.items():
            writer.writerow([name, url, digest])
            if name == "seqkit.tar.gz" and os.name != "nt":
                continue
            p = TOOLS / name
            if p.exists():
                blob = p.read_bytes()
            else:
                with urllib.request.urlopen(url, timeout=90) as remote:
                    blob = remote.read()
            if hashlib.sha256(blob).hexdigest() != digest:
                raise ValueError(
                    "Dependency hash changed. Check the source before use: " + name
                )
            if not p.exists():
                p.write_bytes(blob)
    if os.name == "nt":
        with tarfile.open(TOOLS / "seqkit.tar.gz") as archive:
            (TOOLS / "seqkit.exe").write_bytes(archive.extractfile("seqkit.exe").read())
    # Mirror the Bioconda install layout. Only the -j expression-table path is used.
    root = TOOLS / "mirdeep2"
    bindir = root / "bin"
    bindir.mkdir(exist_ok=True, parents=True)
    with tarfile.open(TOOLS / "mirdeep2.tar.gz") as archive:
        for obj in archive.getmembers():
            path = Path(obj.name)
            if not obj.isfile() or path.parent.name != "src" or path.suffix != ".pl":
                continue
            target = bindir / path.name
            target.write_bytes(archive.extractfile(obj).read())
            target.chmod(0o755)
        for extra in ["LICENSE", "Rfam_for_miRDeep.fa"]:
            source = next(
                x for x in archive.getmembers() if x.name.endswith("/" + extra)
            )
            (bindir / extra).write_bytes(archive.extractfile(source).read())
    if not all((bindir / (x + ".pl")).is_file() for x in ["quantifier", "miRDeep2"]):
        raise RuntimeError("Incomplete installation")
    (root / "install_successful").touch()
    print("Verified benchmark dependencies in tools/.")


if __name__ == "__main__":
    fetch()
