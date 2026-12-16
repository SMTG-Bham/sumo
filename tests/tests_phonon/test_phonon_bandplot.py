import contextlib
import os
import sys
import tempfile
import unittest
from importlib.resources import files as ilr_files

import matplotlib.pyplot as plt

from sumo.cli.phonon_bandplot import phonon_bandplot


@contextlib.contextmanager
def stdout_to_file():
    """Point file descriptor 1 (stdout) at a file, as in a batch job."""
    sys.stdout.flush()
    saved_fd = os.dup(1)
    with tempfile.TemporaryFile() as f:
        os.dup2(f.fileno(), 1)
        try:
            yield
        finally:
            sys.stdout.flush()
            os.dup2(saved_fd, 1)
            os.close(saved_fd)


class PhononBandplotDosTestCase(unittest.TestCase):
    def setUp(self):
        data_dir = os.path.join(ilr_files("tests"), "data", "RbSnI6", "phonopy")
        self.force_sets = os.path.join(data_dir, "FORCE_SETS")
        self.poscar = os.path.join(data_dir, "POSCAR")

        # phonon_bandplot writes sumo_band.yaml to the working directory
        self.cwd = os.getcwd()
        self.tmp_dir = tempfile.TemporaryDirectory()
        os.chdir(self.tmp_dir.name)

    def tearDown(self):
        plt.close("all")
        os.chdir(self.cwd)
        self.tmp_dir.cleanup()

    def test_dos_from_mesh(self):
        """--dos without a file calculates the DOS with phonopy."""
        with stdout_to_file():
            phonon_bandplot(
                self.force_sets,
                poscar=self.poscar,
                dim=[3, 3, 2],
                qmesh=[4, 4, 4],
                dos=True,
            )

        self.assertTrue(os.path.isfile("phonon_band.pdf"))
        fig = plt.gcf()
        self.assertEqual(len(fig.axes), 2)
