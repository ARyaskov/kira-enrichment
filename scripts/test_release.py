"""Offline release regressions. Neither upload command may contact an external service."""

from contextlib import chdir
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

import github_release
import publish_crate as crate


ROOT = Path(__file__).resolve().parents[1]
VERSION = tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"]
TAG = f"v{VERSION}"


def entry(version=VERSION, yanked=False):
    return dict(name=crate.NAME, vers=version, yanked=yanked)


def index(*rows):
    return io.BytesIO(b"".join(json.dumps(row).encode() + b"\n" for row in rows))


def http(code):
    return HTTPError(crate.INDEX, code, "test", {}, None)


class Publishing(unittest.TestCase):
    def setUp(self):
        self.enterContext(chdir(ROOT))
        tmp = self.enterContext(tempfile.TemporaryDirectory())
        self.output = Path(tmp) / "output"
        self.enterContext(patch.dict(os.environ, dict(GITHUB_REF=f"refs/tags/{TAG}",
                                                       GITHUB_OUTPUT=str(self.output)), clear=True))
        self.fetch = self.enterContext(patch.object(crate, "urlopen"))
        self.sleep = self.enterContext(patch.object(crate.time, "sleep"))
        self.cargo = self.enterContext(patch.object(crate.subprocess, "run"))

    def test_existing_version_skips_with_no_token(self):
        self.fetch.side_effect = [index(entry(), entry("0.0.0")), index(entry())]
        crate.run(False)
        self.assertEqual(self.output.read_text(), "pending=false\n")
        crate.run(True)
        self.cargo.assert_not_called()

    def test_missing_version_rechecked_before_upload_and_waits_for_index(self):
        self.fetch.side_effect = [index(entry("0.0.0")), index(entry("0.0.0")),
                                  index(entry("0.0.0")), index(entry())]
        crate.run(False)
        self.assertEqual(self.output.read_text(), "pending=true\n")
        os.environ["CARGO_REGISTRY_TOKEN"] = "test-only"
        crate.run(True)
        self.cargo.assert_called_once_with(["cargo", "publish", "--locked", "--registry", "crates-io"],
                                           check=True)
        self.sleep.assert_called_once_with(5)
        for call in self.fetch.call_args_list:
            request = call.args[0]
            self.assertEqual(request.full_url, "https://index.crates.io/ki/ra/kira-enrichment")
            self.assertNotIn("Authorization", request.headers)

    def test_concurrent_publication(self):
        self.fetch.side_effect = [http(404), index(entry())]
        crate.run(False)
        self.assertEqual(self.output.read_text(), "pending=true\n")
        crate.run(True)
        self.cargo.assert_not_called()

    def test_invalid_index_or_yank_stops_before_upload(self):
        os.environ["CARGO_REGISTRY_TOKEN"] = "test-only"
        for response in (index(), index(entry(yanked=True)), index(entry(), entry()),
                         index(entry(yanked="false")), index(dict(entry(), name="other")),
                         io.BytesIO(b"not json")):
            self.fetch.return_value = response
            with self.assertRaises((ValueError, RuntimeError)):
                crate.run(True)
        self.cargo.assert_not_called()

    def test_transient_errors_retry_and_persistent_errors_fail(self):
        self.fetch.side_effect = [http(429), TimeoutError(), index(entry())]
        self.assertTrue(crate.published(VERSION))
        self.assertEqual(self.sleep.call_count, 2)
        for failures in ([http(500)] * 3, [http(403)]):
            self.fetch.side_effect = failures
            with self.assertRaises(HTTPError):
                crate.run(False)
        self.assertFalse(self.output.exists())

    def test_bad_tag_and_missing_token_fail_closed(self):
        with patch.dict(os.environ, GITHUB_REF=f"refs/heads/{TAG}"):
            with self.assertRaises(ValueError):
                crate.run(True)
        self.fetch.assert_not_called()
        self.fetch.return_value = index(entry("0.0.0"))
        with self.assertRaisesRegex(RuntimeError, "token"):
            crate.run(True)
        self.cargo.assert_not_called()

    def test_failed_upload_or_index_timeout_is_not_success(self):
        os.environ["CARGO_REGISTRY_TOKEN"] = "test-only"
        with patch.object(crate, "published", return_value=False):
            self.cargo.side_effect = subprocess.CalledProcessError(1, "cargo")
            with self.assertRaises(subprocess.CalledProcessError):
                crate.run(True)
            self.cargo.side_effect = None
            with self.assertRaisesRegex(RuntimeError, "not visible"):
                crate.run(True)


class ReleasePolicy(unittest.TestCase):
    def setUp(self):
        self.work = Path(self.enterContext(tempfile.TemporaryDirectory()))
        (self.work / "docs").mkdir()
        self.inventory = json.loads((ROOT / "docs/features.json").read_text())
        self.needs = {job: {"result": "success"} for job in
                      ("ci", "security", "statistics", "parser-fuzz", "metadata", "builds", "sbom")}
        self.summary = self.work / "summary"

    def audit(self, *args):
        (self.work / "docs/features.json").write_text(json.dumps(self.inventory))
        return subprocess.run([sys.executable, "-B", str(ROOT / "scripts/check-release-readiness.py"), *args],
                              env=dict(RELEASE_NEEDS=json.dumps(self.needs), GITHUB_STEP_SUMMARY=str(self.summary)),
                              text=True, capture_output=True, cwd=self.work)

    def test_known_scientific_gap_remains_a_strict_failure(self):
        self.inventory["features"]["adaptive_multilevel_gsea"] = "experimental_route_specific_intervals_coverage_gate_failed"
        strict = self.audit()
        self.assertEqual(strict.returncode, 1)
        self.assertIn("adaptive_multilevel_gsea", strict.stderr)
        report = self.audit("--workflow")
        self.assertEqual(report.returncode, 0, report.stderr)
        self.assertIn("::warning::Known scientific limitation", report.stdout)
        self.assertIn("adaptive_multilevel_gsea", self.summary.read_text())

    def test_failed_skipped_or_missing_jobs_block_publication(self):
        for job, status in (("statistics", "failure"), ("security", "cancelled"),
                            ("parser-fuzz", "skipped"), ("builds", None)):
            with self.subTest(job=job), patch.dict(self.needs):
                if status:
                    self.needs[job] = {"result": status}
                else:
                    del self.needs[job]
                result = self.audit("--workflow")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(job, result.stderr)

    def test_new_missing_or_unverified_status_fails(self):
        features = self.inventory["features"]
        for key in ("adaptive_multilevel_gsea", "security_and_fuzz_validation", "crates_io_publish_dry_run"):
            with patch.dict(features):
                features[key] = "new_failure"
                self.assertEqual(self.audit("--workflow").returncode, 1)
                del features[key]
                self.assertEqual(self.audit("--workflow").returncode, 1)

    def test_workflow_guards_auth_and_upload_only(self):
        workflow = (ROOT / ".github/workflows/release.yml").read_text()
        publish = workflow.split("\n  publish:\n")[1]
        guard = "if: steps.registry.outputs.pending == 'true'"
        self.assertEqual(publish.count(guard), 2)
        self.assertIn("github.event_name == 'push' && startsWith(github.ref, 'refs/tags/')", publish)
        self.assertIn("needs: [readiness]", publish)
        self.assertIn("environment: crates-io", publish)
        self.assertIn("id-token: write", publish)
        self.assertNotIn("continue-on-error", workflow)
        self.assertIn("RELEASE_NEEDS: ${{ toJSON(needs) }}", workflow)
        self.assertIn("needs: [" + ", ".join(self.needs) + "]", workflow)
        plan, auth, upload = publish.split(guard)
        self.assertIn("id: registry", plan)
        self.assertIn("rust-lang/crates-io-auth-action@", auth)
        self.assertIn("scripts/publish_crate.py --publish", upload)
        self.assertIn("scripts/github_release.py", upload.split("      - name:")[-1])


class GithubRelease(unittest.TestCase):
    def setUp(self):
        self.directory = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.asset = self.directory / "archive.zip"
        self.asset.touch()
        self.listing = self.enterContext(patch.object(github_release.subprocess, "check_output"))
        self.create = self.enterContext(patch.object(github_release.subprocess, "run"))

    def test_publish_uses_assets_outside_the_checkout(self):
        workflow = (ROOT / ".github/workflows/release.yml").read_text()
        publish = workflow.split("\n  publish:\n")[1]
        self.assertIn("path: ${{ runner.temp }}/artifacts", publish)
        assets = self.directory / "artifacts"
        assets.mkdir()
        archive = assets / "cli.tar.gz"
        archive.touch()
        self.listing.return_value = "[]"
        with patch.dict(os.environ, GITHUB_REF_NAME=TAG, RUNNER_TEMP=str(self.directory)):
            github_release.main()
        self.assertIn(archive, self.create.call_args.args[0])

    def test_create_once_and_preserve_existing_assets(self):
        earlier = [{"tag_name": "v0.0.0"}]
        self.listing.return_value = json.dumps([earlier])
        github_release.release(TAG, self.directory)
        self.create.assert_called_once_with(["gh", "release", "create", TAG, self.asset,
                                             "--verify-tag", "--generate-notes"], check=True)
        self.listing.return_value = json.dumps([earlier, [
            dict(tag_name=TAG, draft=False, assets=[dict(name=self.asset.name)])]])
        github_release.release(TAG, self.directory)
        self.assertEqual(self.create.call_count, 1)

    def test_draft_missing_assets_and_lookup_errors_stop(self):
        for draft in (True, False):
            self.listing.return_value = json.dumps([[dict(tag_name=TAG, draft=draft, assets=[])]])
            with self.assertRaises(RuntimeError):
                github_release.release(TAG, self.directory)
        self.listing.side_effect = subprocess.CalledProcessError(1, "gh")
        with self.assertRaises(subprocess.CalledProcessError):
            github_release.release(TAG, self.directory)
        self.create.assert_not_called()


if __name__ == "__main__":
    unittest.main()
