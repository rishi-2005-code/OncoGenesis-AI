"""Hash-locked local data access. Integrity is not publisher authentication."""
from pathlib import Path
import hashlib

def verify_file(root,filename,sha256,expected_bytes=None):
    if Path(filename).name!=filename: raise ValueError("Use a manifest basename")
    path=Path(root)/filename
    with path.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    if digest!=sha256 or (expected_bytes is not None and path.stat().st_size!=expected_bytes):
        raise ValueError("Fingerprint or size mismatch: "+filename)
    return path

def verify_manifest(root,manifest):
    files=manifest["files"]
    if not files or len({r["filename"] for r in files})!=len(files):
        raise ValueError("Empty or duplicate manifest")
    return [verify_file(root,r["filename"],r["sha256"],r.get("bytes")) for r in files]
