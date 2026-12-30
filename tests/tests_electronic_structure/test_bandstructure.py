import unittest

import numpy as np
from pymatgen.core import Lattice, Structure
from pymatgen.electronic_structure.bandstructure import BandStructureSymmLine
from pymatgen.electronic_structure.core import Spin

from sumo.electronic_structure.bandstructure import get_projections


class OrbitalProjectionTestCase(unittest.TestCase):
    def setUp(self):
        structure = Structure(Lattice.cubic(3), ["Si"], [[0, 0, 0]])
        self.bs = BandStructureSymmLine(
            [[0, 0, 0], [0.5, 0, 0]],
            {Spin.up: np.array([[0.0, 1.0]])},
            structure.lattice.reciprocal_lattice,
            efermi=0,
            labels_dict={"G": [0, 0, 0], "X": [0.5, 0, 0]},
            structure=structure,
        )

    def test_missing_projections(self):
        with self.assertRaisesRegex(ValueError, "LORBIT"):
            get_projections(self.bs, [("Si", "s")])

    def test_zero_projections(self):
        self.bs.projections = {Spin.up: np.zeros((1, 2, 9, 1))}
        result = get_projections(self.bs, [("Si", "s")])
        np.testing.assert_array_equal(result[0][Spin.up], [[0, 0]])
