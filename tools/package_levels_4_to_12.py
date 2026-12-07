"""Rebuild the certificate archive cited in the rank 4–12 manuscript."""

import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


SOURCE = Path(__file__).resolve().parents[1] / "levels-4-to-12"
ARCHIVE = "Straight_Lines_and_Pseudolines_Certificates.zip"
DIGEST = "ee53fbbf4c9d86a6818bf63a7819c2178dcdf105b0d690614077c83525216d53"


def write_entry(archive, name, data):
    entry = ZipInfo(f"Fixed_Rank_Verification/{name}", (2026, 12, 6, 0, 0, 0))
    entry.create_system = 3  # The deposited ZIP uses Unix file metadata.
    entry.external_attr = 0o100644 << 16
    archive.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)


def main():
    manifest = (SOURCE / "SHA256SUMS").read_bytes()
    destination = Path.cwd() / ARCHIVE
    with TemporaryDirectory(dir=destination.parent) as directory:
        staged = Path(directory) / ARCHIVE
        with ZipFile(staged, "w") as archive:
            write_entry(archive, "SHA256SUMS", manifest)
            for line in manifest.decode("utf-8").splitlines():
                expected, name = line.split("  ", 1)
                data = (SOURCE / name).read_bytes()
                if hashlib.sha256(data).hexdigest() != expected:
                    raise ValueError(f"Checksum mismatch for {name}")
                write_entry(archive, name, data)
        if hashlib.sha256(staged.read_bytes()).hexdigest() != DIGEST:
            raise ValueError("The rebuilt archive differs from the published checksum.")
        staged.replace(destination)
    print(f"{DIGEST}  {destination.name}")


if __name__ == "__main__":
    main()
