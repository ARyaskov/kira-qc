"""Exercise release validation without contacting GitHub or crates.io."""

from hashlib import sha256
from io import BytesIO
import json
import tarfile
import unittest
from unittest.mock import patch

from check_release import registry_checksum, published_checksum, release_version, validate_archive


class ReleaseCheckTests(unittest.TestCase):
    def test_release_tag_matches_manifest(self):
        package = {"name": "kira-qc", "version": "1.2.3-rc.1"}
        self.assertEqual(release_version(package, "v1.2.3-rc.1"), package["version"])
        self.assertEqual(release_version(package, "1.2.3-rc.1"), package["version"])
        for tag in ("v1.2.3", "main", "other/v1.2.3-rc.1"):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                release_version(package, tag)
        package["name"] = "another-crate"
        with self.assertRaises(ValueError):
            release_version(package, "v1.2.3-rc.1")

    def test_yanked_versions_are_reserved(self):
        checksum = "a" * 64
        index = json.dumps(
            {"name": "kira-qc", "vers": "1.2.3", "cksum": checksum, "yanked": True}
        )
        self.assertEqual(published_checksum(index, "1.2.3"), checksum)
        self.assertIsNone(published_checksum(index, "1.2.4"))
        with self.assertRaises(ValueError):
            published_checksum("", "1.2.4")
        with self.assertRaises(ValueError):
            published_checksum('{"name":"wrong-crate"}', "1.2.4")

    @patch("check_release.time.sleep")
    @patch("check_release.fetch")
    def test_wait_for_published_version(self, fetch, sleep):
        def index(version):
            return json.dumps({"name": "kira-qc", "vers": version, "cksum": "a" * 64})
        fetch.side_effect = [index("1.0.0"), index("1.0.1")]
        self.assertEqual(registry_checksum("1.0.1", wait=True), "a" * 64)
        sleep.assert_called_once_with(10)
        fetch.side_effect = None
        fetch.return_value = index("1.0.0")
        with self.assertRaises(TimeoutError):
            registry_checksum("1.0.1", wait=True)

    def test_duplicate_publication_checks_checksum_and_revision(self):
        revision = "a" * 40
        buffer = BytesIO()
        with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
            data = json.dumps({"git": {"sha1": revision}}).encode()
            metadata = tarfile.TarInfo("kira-qc-1.2.3/.cargo_vcs_info.json")
            metadata.size = len(data)
            archive.addfile(metadata, BytesIO(data))
        archive = buffer.getvalue()
        checksum = sha256(archive).hexdigest()
        validate_archive(archive, checksum, "1.2.3", revision)
        with self.assertRaisesRegex(ValueError, "checksum"):
            validate_archive(archive, "0" * 64, "1.2.3", revision)
        with self.assertRaisesRegex(ValueError, "different source revision"):
            validate_archive(archive, checksum, "1.2.3", "b" * 40)


if __name__ == "__main__":
    unittest.main()
