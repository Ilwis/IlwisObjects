# Named test inputs for the data-driven operation tests (operation_cases.py).
# A case refers to an input as F.<name>; each case gets freshly made objects, so an operation
# that changes its input can't influence another case.
import basetest as bt   # first: it sets up the package location (ILWIS_PACKAGE_DIR) before ilwis is imported
import ilwis
import numpy as np


class Fixture:
    def __init__(self, name):
        self.name = name

    def __repr__(self):
        return 'F.' + self.name


class _Fixtures:
    def __getattr__(self, name):
        if name.startswith('_'):
            raise AttributeError(name)
        if name not in FACTORIES:
            raise AttributeError('no fixture named ' + name + '; add it to fixtures.FACTORIES')
        return Fixture(name)


F = _Fixtures()


class Todo:
    """Placeholder for an argument the generator could not fill in; cases holding one are skipped."""
    def __init__(self, what=''):
        self.what = what

    def __repr__(self):
        return 'TODO(%r)' % self.what


def TODO(what=''):
    return Todo(what)


_maker = bt.BaseTest()   # only used for its create...() helpers


def _intervalDomain(*intervals):
    """Item domain of numeric intervals (name, min, max, resolution); e.g. for sliceraster."""
    r = ilwis.NumericItemRange()
    for name, lo, hi, res in intervals:
        r.add(name, lo, hi, res)
    return ilwis.ItemDomain(r)


def _lines():
    """Line coverage with the 'feature_value' column that line2raster burns into the raster."""
    fc = ilwis.FeatureCoverage()
    fc.setCoordinateSystem(ilwis.CoordinateSystem('code=epsg:4326'))
    fc.setEnvelope(ilwis.Envelope('0 25 30 60'))
    fc.addAttribute('feature_value', 'value')
    for wkt, v in (('Linestring(5 30, 25 55)', 10), ('Linestring(2 50, 28 40)', 20)):
        fc.newFeature(wkt).setAttribute('feature_value', v)
    return fc


# The hydrology chain on the Y-shaped valley (basetest.createHydroDEM): each step is made from the
# previous one, so every operation gets the input it is meant for.
def _flowdir():
    return ilwis.do('MapFlowDirection', _maker.createHydroDEM(), 'slope', 'no')


def _flowacc():
    return ilwis.do('MapFlowAccumulation', _flowdir())


def _drainage():
    # accumulation above 5: exactly the two branches and the trunk
    return ilwis.do('ExtractDrainageUseThresholdValue', _flowacc(), 5)


def _orderingResult():
    # DrainageNetworkOrdering returns (segment table, segment lines, ordering raster)
    return ilwis.do('DrainageNetworkOrdering', _maker.createHydroDEM(), _flowdir(), _drainage(), 0)


def _ordering():
    return _orderingResult()[2]


def _segments():
    return _orderingResult()[1]


def _catchmentPolygons():
    # MapCatchmentExtraction returns (catchment polygons, catchment raster, longest flow paths)
    return ilwis.do('MapCatchmentExtraction', _ordering(), _flowdir())[0]


def _thresholdRaster():
    # 5 everywhere, but 100 at (4,4) on the left branch: a gap that the dead-end extension closes again
    t = np.full((_maker.HYDRO_SIZE, _maker.HYDRO_SIZE), 5.0)
    t[4, 4] = 100
    return _maker.createHydroRaster(t)


def _outletPoints():
    # one outlet on the trunk, at the centre of pixel (6,9)
    fc = ilwis.FeatureCoverage()
    fc.setCoordinateSystem(ilwis.CoordinateSystem('code=epsg:32631'))
    fc.setEnvelope(ilwis.Envelope('0 0 1300 1300'))
    fc.newFeature('Point(650 350)')
    return fc


FACTORIES = {
    'numraster':      lambda: _maker.createSmallNumericRaster1Layer(),
    'numraster2':     lambda: _maker.createSmallNumericRaster1Layer(10000),
    'numraster3':     lambda: _maker.createSmallNumericRaster3Layers(),
    'numraster3sin':  lambda: _maker.createSmallNumericRaster3Layers(1),
    'thematicraster': lambda: _maker.createSmallThematicRaster1Layer(),
    'table':          lambda: _maker.createTestTable(),
    'keyedtable':     lambda: _maker.createKeyedTestTable(),
    'features':       lambda: _maker.createFeatureCoverage(),
    'georef':         lambda: _maker.createSmallNumericRaster1Layer().geoReference(),
    'csy':            lambda: ilwis.CoordinateSystem('code=epsg:4326'),
    'numdomain':      lambda: ilwis.NumericDomain('code=value'),
    'itemdomain':     lambda: _maker.createThematicDomain(),
    'boolraster':     lambda: ilwis.do('binarylogicalraster', _maker.createSmallNumericRaster1Layer(), 900, 'greater'),
    'sliceintervals': lambda: _intervalDomain(('low', 0, 899, 1), ('high', 900, 1800, 1)),
    'trenddomain':    lambda: _intervalDomain(('decr', 0, 0.05, 0.001), ('none', 0.0501, 0.95, 0.001),
                                              ('incr', 0.9501, 1, 0.001)),
    'lines':          _lines,
    'workingcatalog': lambda: ilwis.Engine.getLocation(),
    'hydrodem':       lambda: _maker.createHydroDEM(),
    'hydropitdem':    lambda: _maker.createHydroPitDEM(),
    'flowdir':        _flowdir,
    'flowacc':        _flowacc,
    'drainage':       _drainage,
    'ordering':       _ordering,
    'segments':       _segments,
    'catchmentpolygons': _catchmentPolygons,
    'thresholdraster': _thresholdRaster,
    'outletpoints':   _outletPoints,
    'relativedem':    lambda: ilwis.do('relativedem', _maker.createHydroDEM(), _flowdir(), _drainage()),
}

# the raster, table and feature coverage fixtures: the "refuses invalid input" tests
# (test_<op>__invalid) put the name of a nonexistent object in place of the first of these
DATA_INPUTS = {'numraster', 'numraster2', 'numraster3', 'numraster3sin', 'thematicraster', 'boolraster',
               'table', 'keyedtable', 'features', 'lines',
               'hydrodem', 'hydropitdem', 'flowdir', 'flowacc', 'drainage', 'ordering', 'segments',
               'catchmentpolygons', 'thresholdraster', 'outletpoints', 'relativedem'}


def resolve(args):
    """The case's arguments with every F.<name> replaced by a new object."""
    return [FACTORIES[a.name]() if isinstance(a, Fixture) else a for a in args]


def hasTodo(args):
    return any(isinstance(a, Todo) for a in args)
