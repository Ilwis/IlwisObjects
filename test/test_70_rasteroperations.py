import basetest as bt
import ilwis
import numpy as np

# What mirrorrotateraster does, on arrays indexed [band, y, x]: every band is mirrored or rotated
# in the same way (rotations are clockwise).
MIRROR_ROTATE = {
    'mirrhor':   lambda a: np.flip(a, 1),                      # top <-> bottom
    'mirrvert':  lambda a: np.flip(a, 2),                      # left <-> right
    'transpose': lambda a: a.transpose(0, 2, 1),               # over the top-left/bottom-right diagonal
    'mirrdiag':  lambda a: np.flip(a, (1, 2)).transpose(0, 2, 1),  # over the other diagonal
    'rotate90':  lambda a: np.rot90(a, -1, axes=(1, 2)),
    'rotate180': lambda a: np.rot90(a, 2, axes=(1, 2)),
    'rotate270': lambda a: np.rot90(a, 1, axes=(1, 2)),
}


class TestRasterOperations(bt.BaseTest):
    def setUp(self):
        self.prepare('base')

    def test_01_caMirrorRotate(self):
        for label, rc1 in (('1 band', self.createSmallNumericRaster1Layer()),
                           ('3 bands', self.createSmallNumericRaster3Layers())):
            original = self.rasterArray(rc1)
            for method, expected in MIRROR_ROTATE.items():
                rc2 = ilwis.do("mirrorrotateraster", rc1, method)
                self.isEqualArray(self.rasterArray(rc2), expected(original), f'mirrorrotateraster {method}, {label}')

        self.expectIlwisError(ilwis.do, 'mirrorrotateraster', ilwis.RasterCoverage(), 'mirrhor', msg='aborted, illegal input map')
        self.expectIlwisError(ilwis.do, 'mirrorrotateraster', rc1, 'blabla', msg='aborted, illegal mirrottype')
