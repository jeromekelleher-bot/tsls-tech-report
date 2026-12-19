"""Shared provenance for scheduled measurements."""

import hashlib

TASKS = ("imputation", "joint", "phasing")


def fingerprint(files):
    digest = hashlib.sha256()
    for path in sorted(files):
        digest.update(str(path).encode())
        with path.open("rb") as f:
            digest.update(hashlib.file_digest(f, "sha256").digest())
    return digest.hexdigest()
