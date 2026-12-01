import os
import shutil

import pytest


@pytest.fixture(autouse=True, scope="session")
def change_to_tests_dir():
    """Run the suite from inside tests/ so the relative data paths resolve.

    The original working directory is restored on teardown, so coverage and
    pytest artefacts stay where they were invoked.
    """
    original = os.getcwd()
    tests_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(tests_dir)
    yield
    os.chdir(original)


@pytest.fixture(autouse=True, scope="session")
def setup_output_dir(change_to_tests_dir):
    """Start every session with an empty tests/output directory."""
    folder = "output"
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(folder)
