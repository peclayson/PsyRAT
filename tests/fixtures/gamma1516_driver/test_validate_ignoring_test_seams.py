"""Tests of validate_ignoring_test_seams.py that need no scoring tools.

    python3 -B -m unittest discover -s tests/fixtures/gamma1516_driver -p "test_*.py"

The helper imports the validator's modules config and fitfile from the folder it is given.
These tests give it a folder with two small stand-ins for them (written by the test, in a
temporary folder that is removed afterward), so that what is tested is the helper's own
handling of its input, not the validator: review 20261126-144350-370318522, finding 10.
Before that fix, metadata whose draws.file was its own JSON base name made the helper
create a link under the name of the metadata copy and then open that name for writing,
which followed the link and overwrote the input.
"""
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
HELPER = os.path.join(HERE, "validate_ignoring_test_seams.py")

# Stand-ins for the validator's modules: config.load returns a configuration without a
# fixed primary list, and fitfile.validate accepts whatever it is given.
CONFIG_STUB = 'def load(path=None):\n    return {"primary_quantities": {"status": "open"}}\n'
FITFILE_STUB = ('class FitFileError(Exception):\n    pass\n\n'
                'def validate(path, cfg):\n    with open(path) as fh:\n        fh.read()\n    return True\n')


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


class TestValidateIgnoringTestSeams(unittest.TestCase):

    def setUp(self):
        self.box = tempfile.TemporaryDirectory()
        self.addCleanup(self.box.cleanup)
        self.scoring = os.path.join(self.box.name, "scoring")
        os.mkdir(self.scoring)
        with open(os.path.join(self.scoring, "config.py"), "w") as fh:
            fh.write(CONFIG_STUB)
        with open(os.path.join(self.scoring, "fitfile.py"), "w") as fh:
            fh.write(FITFILE_STUB)
        self.fits = os.path.join(self.box.name, "fits")
        os.mkdir(self.fits)

    def write_fit(self, draws_name, with_bin=True):
        json_path = os.path.join(self.fits, "run.fit1.fit.json")
        meta = {"schema": "psyrat-g1516-fit/1", "fit_id": "run.fit1",
                "not_for_scoring": ["test_seam:fit_fcn"], "draws": {"file": draws_name},
                "generating_values": {"written": False, "remainder_reading": None}}
        with open(json_path, "w") as fh:
            json.dump(meta, fh)
        if with_bin and draws_name != os.path.basename(json_path) and os.path.basename(draws_name) == draws_name:
            with open(os.path.join(self.fits, draws_name), "wb") as fh:
                fh.write(b"\x00" * 16)
        return json_path

    def run_helper(self, json_path):
        return subprocess.run([sys.executable, "-B", HELPER, self.scoring, json_path],
                              capture_output=True, text=True, timeout=60)

    def assert_nothing_left(self):
        left = [n for n in os.listdir(self.fits) if n.startswith("validator_copy_")]
        self.assertEqual(left, [], "the helper left its copy folder behind")

    def test_a_draws_name_equal_to_the_json_name_is_refused_and_the_input_is_kept(self):
        # Fails without the fix: the helper wrote the metadata copy through the link onto
        # the input (which then lost not_for_scoring) and reported the file as valid.
        json_path = self.write_fit("run.fit1.fit.json")
        before = sha256(json_path)
        out = self.run_helper(json_path)
        self.assertEqual(out.returncode, 2, out.stdout + out.stderr)
        self.assertIn("REFUSED", out.stdout)
        self.assertEqual(sha256(json_path), before, "the input metadata was changed")
        with open(json_path) as fh:
            self.assertIn("not_for_scoring", json.load(fh))
        self.assert_nothing_left()

    def test_a_draws_name_with_a_folder_part_is_refused(self):
        # Fails without the fix: the helper took "../<name>" and linked outside its folder.
        json_path = self.write_fit(os.path.join("..", "elsewhere.draws.bin"), with_bin=False)
        before = sha256(json_path)
        out = self.run_helper(json_path)
        self.assertEqual(out.returncode, 2, out.stdout + out.stderr)
        self.assertEqual(sha256(json_path), before)
        self.assert_nothing_left()

    def test_a_well_formed_file_is_validated_and_left_unchanged(self):
        # The premise of the two tests above: with a proper draws name the helper runs
        # through to the (stand-in) validator.
        json_path = self.write_fit("run.fit1.draws.bin")
        before = sha256(json_path)
        out = self.run_helper(json_path)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        self.assertIn("valid with the test seams set aside", out.stdout)
        self.assertEqual(sha256(json_path), before)
        self.assert_nothing_left()


if __name__ == "__main__":
    unittest.main()
