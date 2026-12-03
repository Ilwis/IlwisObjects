import math
import os
import re
import time
import unittest
import localpackage   # must come before "import ilwis"; see there
import ilwis
import config
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# what operations raise on wrong input; anything else is an error in the test or the package
ILWIS_ERRORS = (ilwis.IlwisException, ilwis.InvalidObjectException)


# --- result file --------------------------------------------------------------------------------
# main_test.py opens it; every failure is written (and flushed) as it happens, so the file still
# holds the failures up to a crash of the process. A file without the closing summary means that
# the run did not finish.

def openLog(path):
    config.log = open(path, 'w', encoding='utf-8')
    writeLog('ilwis tests started ' + time.strftime('%Y-%m-%d %H:%M:%S'))
    writeLog('package: ' + os.path.dirname(os.path.dirname(os.path.abspath(ilwis.__file__))) + '\n')


def writeLog(line):
    if config.log:
        config.log.write(line + '\n')
        config.log.flush()


def closeLog():
    if config.log:
        config.log.close()
        config.log = None


def recordFail(line):
    config.fails.append(line)
    writeLog(line)


def recordError(kind, test, err):
    """An exception or unittest assertion that ended a test; called by main_test's result class."""
    exc = err[1]
    text = ' | '.join(l.strip() for l in str(exc).strip().splitlines() if l.strip())
    config.errors.append(f'{kind} {test.id()} : {type(exc).__name__}: {text}')
    writeLog(config.errors[-1])


def _show(v):
    return repr(v) if isinstance(v, str) else str(v)


class BaseTest(unittest.TestCase):
    # Every check gets an id <file number>.<check number in that file>, e.g. 40.012: the number in
    # the file name (test_40_...) says which area a failure is in. Ids are not stable between
    # versions of the tests: adding a check renumbers the later ones in that file.

    def run(self, result=None):
        self.decorateFunction(type(self).__module__, self._testMethodName)
        return super().run(result)

    def prepare(self, testdir):
        try:
            ilwis.disconnectIssueLogger()
            ilwis.Engine.setWorkingCatalog(os.path.join(HERE, testdir).replace(os.sep, '/'))
            ilwis.connectIssueLogger()
        except ilwis.IlwisException:
            ilwis.connectIssueLogger()
            self.skipTest("could not set working directory!")

    def decorateFunction(self, mod, fn):
        self.decoration = mod + " ==> " + fn
        print("\n" + self.decoration + "\n")

    def _nextId(self):
        config.testCount += 1
        m = re.match(r'test_(\d+)', type(self).__module__)
        area = m.group(1) if m else '0'
        n = config.areaCounts.get(area, 0) + 1
        config.areaCounts[area] = n
        return f'{area}.{n:03}'

    def _check(self, ok, msg, detail=None):
        """Prints the check as a result line; a failure also goes to the fail list and the log."""
        id = self._nextId()
        print(f'{id:>7} {msg:65}  {"SUCCESS" if ok else "FAIL"}')
        if not ok:
            if detail:
                print(f'{"":7}   {detail}')
            recordFail(f'{id} {self.decoration} : {msg}' + (f'  -- {detail}' if detail else ''))
        return ok

    # --- checks ---------------------------------------------------------------------------------
    # got first, expected second: the failure line says "got <got>, expected <expected>".

    def isEqual(self, got, expected, msg):
        if isinstance(got, float) or isinstance(expected, float):
            # floats that differ only by rounding are equal (1e-12 relative)
            try:
                ok = math.isclose(got, expected, rel_tol=1e-12)
            except TypeError:
                ok = got == expected
        else:
            ok = got == expected
        return self._check(ok, msg, f'got {_show(got)}, expected {_show(expected)}')

    def isAlmostEqualNum(self, got, expected, delta, msg):
        return self._check(abs(got - expected) <= delta, msg,
                           f'got {_show(got)}, expected {_show(expected)} (+-{delta})')

    def isAlmostEqualEnvelope(self, got, expected, delta, msg):
        a = (got.minCorner().x, got.minCorner().y, got.maxCorner().x, got.maxCorner().y)
        b = (expected.minCorner().x, expected.minCorner().y, expected.maxCorner().x, expected.maxCorner().y)
        ok = all(abs(p - q) <= delta for p, q in zip(a, b))
        return self._check(ok, msg, f'got {got}, expected {expected} (+-{delta})')

    def isTrue(self, b, msg):
        return self._check(bool(b), msg)

    def isFalse(self, b, msg):
        return self._check(not b, msg)

    def expectError(self, errors, func, *args, msg):
        """func(*args) must raise one of errors (an exception class or a tuple); others fail."""
        try:
            func(*args)
        except errors:
            return self._check(True, msg)
        except Exception as ex:
            return self._check(False, msg, f'raised {type(ex).__name__}: {ex}')
        return self._check(False, msg, 'no exception raised')

    def expectIlwisError(self, func, *args, msg):
        """func(*args) must raise an ILWIS exception (wrong input refused); other exceptions fail."""
        return self.expectError(ILWIS_ERRORS, func, *args, msg=msg)

    def isEqualArray(self, got, expected, msg):
        """numpy arrays of the same shape with the same values (undefined is a value like others)."""
        got, expected = np.asarray(got), np.asarray(expected)
        if got.shape != expected.shape:
            return self._check(False, msg, f'shape {got.shape}, expected {expected.shape}')
        if got.dtype.kind == 'f' or expected.dtype.kind == 'f':   # nan (undefined) equals nan
            differ = np.argwhere(~((got == expected) | (np.isnan(got.astype(float)) & np.isnan(expected.astype(float)))))
        else:
            differ = np.argwhere(got != expected)
        detail = None
        if len(differ):
            i = tuple(differ[0])
            detail = f'{len(differ)} values differ, first at index {i}: got {got[i]}, expected {expected[i]}'
        return self._check(not len(differ), msg, detail)

    def rasterArray(self, rc):
        """The pixel values as a numpy array indexed [z, y, x]."""
        s = rc.size()
        arr = np.fromiter(ilwis.PixelIterator(rc), dtype=np.float64)
        return arr.reshape(s.zsize, s.ysize, s.xsize)

    def checkPixels(self, rc, label, expected, delta=None):
        """expected: [((x, y[, z]), value), ...]. Exact unless delta is given (undefined is always exact)."""
        for xyz, value in expected:
            got = rc.pix2value(ilwis.Pixel(*xyz))
            msg = f'pixel {",".join(map(str, xyz))}: {label}'
            if delta is None or value == ilwis.Const.rUNDEF:
                self.isEqual(got, value, msg)
            else:
                self.isAlmostEqualNum(got, value, delta, msg)

    # --- test objects ---------------------------------------------------------------------------

    def createEmptySmallNumericRaster(self):
        grf = ilwis.GeoReference("epsg:4326", ilwis.Envelope("0 25 30 60") , ilwis.Size(15,12))
        dfNum = ilwis.DataDefinition(ilwis.NumericDomain("code=value"), ilwis.NumericRange(0.0, 1000000.0, 1.0))
        rc = ilwis.RasterCoverage()
        rc.setGeoReference(grf)
        rc.setDataDef(dfNum)

        return rc

    def createThematicDomain(self):
        tr = ilwis.ThematicRange()
        tr.add("grass", "1", "mostely green")
        tr.add("stone", "2", "greyish")
        tr.add("houses", "3", "mixed colors")
        tr.add("water", "4", "blueish")

        td = ilwis.ItemDomain(tr)

        return td

    def createEmptySmallThematicRaster(self):
        td = self.createThematicDomain()
        self.dfThematic = ilwis.DataDefinition(td)
        grf = ilwis.GeoReference("epsg:4326", ilwis.Envelope("0 25 30 60") , ilwis.Size(15,12))
        tbl = self.createKeyedTestTable()
        rc = ilwis.RasterCoverage()
        rc.setDataDef(td)
        rc.setGeoReference(grf)
        rc.setAttributes(tbl, "items")

        return rc

    def createSmallThematicRaster1Layer(self):
        rc = self.createEmptySmallThematicRaster()
        rc.setSize(ilwis.Size(15,12))
        baseSize = 15 * 12
        array1 = np.empty(baseSize, dtype = int)

        for i in range(len(array1)):
            array1[i] = i % 3

        rc.array2raster(array1)

        return rc

    def createSmallNumericRaster1Layer(self,offset=0):
        rc = self.createEmptySmallNumericRaster()
        rc.setSize(ilwis.Size(15,12))
        baseSize = 15 * 12
        array1 = np.empty(baseSize, dtype = np.int64)

        for i in range(len(array1)):
            array1[i] = i * 10 + offset

        array1[9] = ilwis.Const.iUNDEF # pos 9,0 is undefined
        rc.array2raster(array1)

        return rc

    def createSmallNumericRaster3Layers(self, alternate=0):
        rc = self.createEmptySmallNumericRaster()
        rc.setSize(ilwis.Size(15,12,3))
        baseSize = 15 * 12

        array1 = np.empty(baseSize, dtype = np.int64)
        array2 = np.empty(baseSize, dtype = np.int64)
        array3 = np.empty(baseSize, dtype = np.int64)

        if ( alternate == 0):
            for i in range(len(array1)):
                array1[i] = i * 10
                array2[i] = (i + baseSize) * 10
                array3[i] = (i + 2*baseSize) * 10
        if ( alternate == 1):
            for i in range(len(array1)):
                array1[i] = i * 10 + 10 * math.sin(math.radians(i*10))
                array2[i] = (i + baseSize + 2 * math.sin(math.radians(i*10))) * 10
                array3[i] = (i + 2*baseSize + 3 * + 2 * math.sin(math.radians(i*10))) * 10
        array1[5 * 6] = ilwis.Const.iUNDEF # pos 0,2 is undefined
        rc.array2raster(array1, 0)
        rc.array2raster(array2, 1)
        rc.array2raster(array3, 2)

        return rc

    def createEmptyTestTable(self):
        tbl = ilwis.Table()
        tbl.addColumn("ints", "integer")
        tbl.addColumn("floats", "value")
        cdef = ilwis.ColumnDefinition("items", self.createThematicDomain(), 2)
        tbl.addColumn(cdef)
        tbl.addColumn("strings1","text")
        tbl.addColumn("strings2","text")
        tbl.addColumn("strings3","text")
        tbl.addColumn("intt", "integer")

        return tbl

    # columns filled by the test tables (the column intt stays empty)
    TABLE_COLUMNS = ("ints", "floats", "items", "strings1", "strings2", "strings3")
    TEST_TABLE_ROWS = (
        (22,  34.987, "stone",  "aap",  "100", "houses"),
        (72,  114.6,  "water",  "noot", "200", "water"),
        (190, 13.6,   "houses", "mies", "300", "houses"),
        (77,  10.12,  "houses", "wim",  "400", "stone"),
        (309, 40.12,  "houses", "zus",  "500", "notvalid"),
        (309, 477.23, "water",  "jet",  "600", "grass"),
    )
    # attribute table: the items column is the key, so no duplicates in it
    KEYED_TABLE_ROWS = (
        (22,  34.987, "stone",  "aap",  "100", "houses"),
        (72,  114.6,  "water",  "noot", "200", "water"),
        (190, 13.6,   "houses", "mies", "300", "houses"),
        (190, 13.6,   "grass",  "mies", "300", "houses"),
    )

    def fillTable(self, tbl, rows, columns=TABLE_COLUMNS):
        for r, row in enumerate(rows):
            for column, value in zip(columns, row):
                tbl.setCell(column, r, value)
        return tbl

    def createTestTable(self):
        return self.fillTable(self.createEmptyTestTable(), self.TEST_TABLE_ROWS)

    def createKeyedTestTable(self):
        return self.fillTable(self.createEmptyTestTable(), self.KEYED_TABLE_ROWS)

    def createFeatureCoverage(self):
        fcNew = ilwis.FeatureCoverage()
        csy = ilwis.CoordinateSystem("code=epsg:4326") # create coordinate system
        fcNew.setCoordinateSystem(csy)
        fcNew.setEnvelope(ilwis.Envelope('10 30 40 70'))

        fcNew.addAttribute("ints", "integer")
        fcNew.addAttribute("floats", "value")
        cdef = ilwis.ColumnDefinition("items", self.createThematicDomain(), 2)
        fcNew.addAttribute(cdef)
        fcNew.addAttribute("strings1","text")
        fcNew.addAttribute("strings2","text")

        features = (
            ('Polygon((35.9 36.5, 35.9 38.6, 40.5 38.6, 40.5 36.5, 35.9 36.5))', 'grass', 120, 23.89, 'Aap', '300'),
            ('Polygon((34.7 36.0, 34.7 38.0, 40.0 38.0, 40.0 36.0, 34.7 36.0))', 'houses', 20, 1020.67, 'Noot', '150'),
            ('Polygon((24.7 56.0, 27.7 38.0, 31.0 38.0, 27.0 46.0, 24.7 56.0))', 'water', 1120, 0.58, '?', '450'),
            ('Point(25 60)', 'grass', 7120, 2.58, 'no idead', '1020'),
        )
        for wkt, items, ints, floats, s1, s2 in features:
            feature = fcNew.newFeature(wkt)
            feature.setAttribute('items', items)
            feature.setAttribute('ints', ints)
            feature.setAttribute('floats', floats)
            feature.setAttribute('strings1', s1)
            feature.setAttribute('strings2', s2)

        return fcNew

    # --- hydrology: a Y-shaped valley -----------------------------------------------------------
    # 13 x 13 pixels of 100 m (UTM 31N). Two valleys come down diagonally from (2,2) and (10,2),
    # join at (6,6) and run straight south to the outlet (6,12) on the bottom edge. The hillslopes
    # rise 5 m per pixel away from the valley floor, so every interior pixel has one steepest
    # neighbour (no ties) and the drainage structure is known exactly.
    HYDRO_SIZE = 13
    HYDRO_OUTLET = (6, 12)
    HYDRO_PIT = (3, 9)            # the pixel createHydroPitDEM lowers to 5 m (its neighbours are 12-24 m)

    @staticmethod
    def hydroChannels():
        """The valley floors: {(x, y): height}."""
        channel = {}
        for y in range(12, 5, -1):
            channel[(6, y)] = 12 - y                      # trunk: 0 m at the outlet .. 6 m at the confluence
        for k in range(1, 5):
            channel[(6 - k, 6 - k)] = 6 + 1.5 * k         # left branch up to (2,2): 12 m
            channel[(6 + k, 6 - k)] = 6 + 1.5 * k + 0.25  # right branch up to (10,2): 12.25 m (no ties)
        return channel

    def hydroDemArray(self):
        """The heights as a numpy array [y, x]."""
        n = self.HYDRO_SIZE
        dem = np.zeros((n, n))
        channels = self.hydroChannels()
        for y in range(n):
            for x in range(n):
                dem[y, x] = min(h + 5 * math.hypot(x - cx, y - cy) + 0.01 * (x + 2 * y) * ((cx, cy) != (x, y))
                                for (cx, cy), h in channels.items())
        return dem

    def createHydroRaster(self, heights):
        grf = ilwis.GeoReference('code=epsg:32631', ilwis.Envelope('0 0 1300 1300'), ilwis.Size(self.HYDRO_SIZE, self.HYDRO_SIZE))
        rc = ilwis.RasterCoverage()
        rc.setGeoReference(grf)
        rc.setDataDef(ilwis.DataDefinition(ilwis.NumericDomain('code=value'), ilwis.NumericRange(-1e6, 1e6, 0.001)))
        rc.setSize(ilwis.Size(self.HYDRO_SIZE, self.HYDRO_SIZE))
        rc.array2raster(np.asarray(heights, dtype=np.float64).ravel())
        return rc

    def createHydroDEM(self):
        return self.createHydroRaster(self.hydroDemArray())

    def createHydroPitDEM(self):
        """The DEM with one pit (HYDRO_PIT), for MapFillSinks."""
        dem = self.hydroDemArray()
        x, y = self.HYDRO_PIT
        dem[y, x] = 5.0
        return self.createHydroRaster(dem)

    def rasterArray2D(self, rc):
        """Band 0 as a numpy array [y, x] with undefined as nan."""
        a = self.rasterArray(rc)[0]
        return np.where(a == ilwis.Const.rUNDEF, np.nan, a)

    def arrayValues(self, rc): # this is purely voor viewing the content of a test small map
        print('\n')
        xs = rc.size().xsize
        ys = rc.size().ysize
        arr = np.fromiter(ilwis.PixelIterator(rc), dtype=np.float64)
        for y in range(ys):
            print('\n')
            for x in range(xs):
                print(arr[y * xs + x], end=' ')
        print('\n')
