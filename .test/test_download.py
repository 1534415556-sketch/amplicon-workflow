import gzip
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
from common import write_json
from download import InvalidFastq, inspect_fastqs, retrieve, validate, verify_marker


RUN = "SRR99000001"
PROJECT = "PRJNA990001"


class DownloadTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.cache = self.root / "cache"
        self.cache.mkdir()
        self.legacy = self.root / "legacy"
        self.legacy_run = self.legacy / "fastq_raw" / RUN
        self.legacy_run.mkdir(parents=True)
        self.log = self.root / "run.log"

    def fastq(self, directory, suffix="", reads=1):
        destination = directory / f"{RUN}{suffix}.fastq.gz"
        with gzip.open(destination, "wb") as handle:
            for number in range(reads):
                handle.write(f"@read-{number}\nACGT\n+\nIIII\n".encode())
        return destination

    @staticmethod
    def legacy_marker(layout, files):
        return {
            "run": RUN,
            "project": PROJECT,
            "status": "PASS",
            "layout": layout,
            "files": [
                {
                    "name": Path(file["path"]).name,
                    **{key: file[key] for key in ("role", "reads", "bytes", "mtime_ns")},
                }
                for file in files
            ],
        }

    def test_equal_pair_legacy_orphan_is_explicitly_excluded(self):
        for suffix in ("", "_1", "_2"):
            self.fastq(self.legacy_run, suffix)
        actual, files = inspect_fastqs(RUN, self.legacy_run)
        self.assertEqual(actual, "PE_WITH_ORPHAN")
        marker = self.legacy_run / "validated.json"
        write_json(marker, self.legacy_marker("PE", files))
        original_bytes = marker.read_bytes()
        result = validate(
            RUN, PROJECT, self.cache, self.legacy, "SINGLE",
            {"status": "PASS"}, {"status": "NOT_RUN", "source": "legacy"}, self.log,
        )
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["reported_layout"], "SINGLE")
        self.assertEqual(result["actual_layout"], "PE_WITH_ORPHAN")
        self.assertEqual(result["effective_layout"], "PE")
        self.assertEqual(result["selected_roles"], ["R1", "R2"])
        self.assertEqual(result["ignored_roles"], ["ORPHAN"])
        self.assertEqual(marker.read_bytes(), original_bytes)
        self.assertFalse((self.cache / "fastq").exists())

    def test_legacy_marker_needs_identity_count_and_checksum_matches(self):
        fastq = self.fastq(self.legacy_run)
        layout, files = inspect_fastqs(RUN, self.legacy_run)
        marker = self.legacy_marker(layout, files)
        marker["files"][0]["sha256"] = files[0]["sha256"]
        verify_marker(marker, RUN, PROJECT, layout, files)

        before = fastq.stat()
        with gzip.open(fastq, "wb") as handle:
            handle.write(b"@read-0\nTGCA\n+\nIIII\n")
        os.utime(fastq, ns=(before.st_atime_ns, before.st_mtime_ns))
        layout, changed = inspect_fastqs(RUN, self.legacy_run)
        self.assertEqual(changed[0]["bytes"], files[0]["bytes"])
        with self.assertRaisesRegex(InvalidFastq, "checksum differs"):
            verify_marker(marker, RUN, PROJECT, layout, changed)

        marker["files"][0]["reads"] = 2
        with self.assertRaisesRegex(InvalidFastq, "read count"):
            verify_marker(marker, RUN, PROJECT, layout, changed)
        with self.assertRaisesRegex(InvalidFastq, "different Run or BioProject"):
            verify_marker(marker, RUN, "PRJNA1", layout, changed)

    def test_crc_error_keeps_legacy_files_and_archive(self):
        fastq = self.fastq(self.legacy_run)
        layout, files = inspect_fastqs(RUN, self.legacy_run)
        write_json(self.legacy_run / "validated.json", self.legacy_marker(layout, files))
        fastq.write_bytes(fastq.read_bytes()[:-6])
        archive = self.legacy / "sra" / RUN / f"{RUN}.sra"
        archive.parent.mkdir(parents=True)
        archive.write_text("mock archive")
        result = validate(
            RUN, PROJECT, self.cache, self.legacy, "",
            {"status": "PASS"}, {"status": "NOT_RUN", "source": "legacy"}, self.log,
        )
        self.assertEqual(result["status"], "ERROR")
        self.assertIn("invalid gzip", result["error_detail"])
        self.assertTrue(fastq.is_file())
        self.assertTrue(archive.is_file())

    def test_legacy_writer_lock_gates_missing_runs(self):
        (self.legacy / ".download.lock").touch()
        with patch("download.command") as command:
            result = retrieve("SRR99000002", self.cache, self.legacy, True, 0, "u", self.log)
        self.assertEqual(result["status"], "PENDING")
        self.assertEqual(result["reason"], "legacy_download_protected")
        command.assert_not_called()


if __name__ == "__main__":
    unittest.main()
