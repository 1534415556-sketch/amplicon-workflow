"""SHA-256 remains identical on Python 3.10 without hashlib.file_digest."""
import hashlib
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from common import sha256


@pytest.mark.parametrize("size", [0, 1, 1024 * 1024 - 1, 1024 * 1024, 2 * 1024 * 1024 + 17])
def test_chunked_sha256_matches_reference_without_file_digest(tmp_path, monkeypatch, size):
    content = (bytes(range(256)) * ((size + 255) // 256))[:size]
    path = tmp_path / "input.bin"
    path.write_bytes(content)
    expected = hashlib.sha256(content).hexdigest()
    monkeypatch.delattr(hashlib, "file_digest", raising=False)
    assert sha256(path) == expected
