import basetest as bt
import ilwis
import numpy as np

# Hydroflow on the Y-shaped valley of basetest (createHydroDEM): the results are compared with a
# numpy reference that follows the same rules, so a check fails only when ILWIS deviates from them.
N = bt.BaseTest.HYDRO_SIZE
# flow direction codes: raw 0..7 = E, SE, S, SW, W, NW, N, NE (rows grow to the south)
DX = [1, 1, 0, -1, -1, -1, 0, 1]
DY = [0, 1, 1, 1, 0, -1, -1, -1]


def flowDirections(dem, method='slope'):
    """D8 as MapFlowDirection: the steepest drop (slope: diagonal drops / 1.41); edges and pits
    undefined (nan)."""
    fd = np.full(dem.shape, np.nan)
    for y in range(1, N - 1):
        for x in range(1, N - 1):
            drops = [(dem[y, x] - dem[y + DY[i], x + DX[i]]) / (1.41 if method == 'slope' and i % 2 else 1)
                     for i in range(8)]
            if max(drops) > 0:
                fd[y, x] = int(np.argmax(drops))
    return fd


def accumulation(fd):
    """Per pixel the number of pixels whose flow passes through it, itself included."""
    acc = np.zeros(fd.shape)
    for y in range(N):
        for x in range(N):
            cx, cy = x, y
            while True:
                acc[cy, cx] += 1
                if np.isnan(fd[cy, cx]):
                    break
                d = int(fd[cy, cx])
                cx, cy = cx + DX[d], cy + DY[d]
    return acc


def interior(a):
    return a[1:-1, 1:-1]


def downstream(fd, stop):
    """Per pixel the path along the flow directions to the first pixel where stop[y, x] is true:
    (that pixel, length in m with 100 m pixels), or None if the path ends before it."""
    result = {}
    for y in range(N):
        for x in range(N):
            cx, cy, length = x, y, 0.0
            while not stop[cy, cx] and not np.isnan(fd[cy, cx]):
                d = int(fd[cy, cx])
                length += 100 * np.sqrt(2) if d % 2 else 100
                cx, cy = cx + DX[d], cy + DY[d]
            result[(x, y)] = ((cx, cy), length) if stop[cy, cx] else None
    return result


def window(a, x, y, size):
    """The values of the size x size window around (x, y), row by row, without the raster's edge
    pixels (as the Hydroflow filters do)."""
    h = size // 2
    return [a[y + i, x + j] for i in range(-h, h + 1) for j in range(-h, h + 1)
            if 0 < x + j < N - 1 and 0 < y + i < N - 1]


def internalRelief(dem, size):
    out = np.full(dem.shape, np.nan)
    for y in range(N):
        for x in range(N):
            v = window(dem, x, y, size)
            if v:
                out[y, x] = max(v) - min(v)
    return out


def variableThreshold(dem, size, classes):
    """classes: [(upper relief, threshold)]: the threshold of the first class the relief fits in,
    then per pixel the most frequent threshold in the window (the first one found on a tie)."""
    relief = internalRelief(dem, size)
    cls = np.full(dem.shape, np.nan)
    for y in range(N):
        for x in range(N):
            for upper, value in classes:
                if relief[y, x] <= upper:
                    cls[y, x] = value
                    break
    out = np.full(dem.shape, np.nan)
    for y in range(N):
        for x in range(N):
            v = window(cls, x, y, size)
            best, bestCount = None, 0
            for value in v:
                if v.count(value) > bestCount:
                    best, bestCount = value, v.count(value)
            out[y, x] = best
    return out


class TestHydroflow(bt.BaseTest):
    def setUp(self):
        self.prepare('base')
        self.dem = self.hydroDemArray()

    def test_01_fillsinks(self):
        filled = self.rasterArray2D(ilwis.do('MapFillSinks', self.createHydroDEM(), 'fill'))
        self.isEqualArray(filled, self.dem, "fill: a DEM without sinks stays the same")

        px, py = self.HYDRO_PIT
        pit = self.dem.copy()
        pit[py, px] = 5.0
        lowestNeighbour = min(self.dem[py + dy, px + dx] for dx in (-1, 0, 1) for dy in (-1, 0, 1) if (dx, dy) != (0, 0))

        filled = self.rasterArray2D(ilwis.do('MapFillSinks', self.createHydroPitDEM(), 'fill'))
        expected = pit.copy()
        expected[py, px] = lowestNeighbour
        self.isEqualArray(np.round(filled, 6), np.round(expected, 6), "fill: the pit is raised to its lowest neighbour, nothing else changes")

        cut = self.rasterArray2D(ilwis.do('MapFillSinks', self.createHydroPitDEM(), 'cut'))
        changed = np.argwhere(np.abs(cut - pit) > 1e-9)
        self.isTrue(len(changed) >= 1 and all(abs(x - px) <= 2 and abs(y - py) <= 2 for y, x in changed),
                    "cut: only the pit and the pixels next to it change")
        self.isTrue(cut[py, px] >= pit[py, px], "cut: the pit is not lowered")

        # after either method every interior pixel drains somewhere
        for method, rc in (('fill', filled), ('cut', cut)):
            fd = self.rasterArray2D(ilwis.do('MapFlowDirection', self.createHydroRaster(rc), 'slope', 'no'))
            self.isFalse(np.isnan(interior(fd)).any(), f"{method}: no pixel without flow direction remains")

    def test_02_flowdirection(self):
        dem = self.createHydroDEM()
        for method, parallel in (('slope', 'no'), ('slope', 'yes'), ('height', 'no')):
            fd = self.rasterArray2D(ilwis.do('MapFlowDirection', dem, method, parallel))
            self.isEqualArray(fd, flowDirections(self.dem, method), f"flow directions {method}, parallel correction {parallel}")
        fd = ilwis.do('MapFlowDirection', dem, 'slope', 'no')
        self.isEqual(fd.datadef().domain().name(), 'FlowDirection', "flow direction domain")
        self.isEqual(fd.pix2value(ilwis.Pixel(6, 9)), 2, "trunk flows south (raw 2 = S)")
        self.isEqual(fd.pix2value(ilwis.Pixel(3, 3)), 1, "left branch flows south-east (raw 1 = SE)")
        self.isEqual(fd.pix2value(ilwis.Pixel(9, 3)), 3, "right branch flows south-west (raw 3 = SW)")

    def test_03_accumulation(self):
        fd = ilwis.do('MapFlowDirection', self.createHydroDEM(), 'slope', 'no')
        acc = self.rasterArray2D(ilwis.do('MapFlowAccumulation', fd))
        self.isEqualArray(acc, accumulation(flowDirections(self.dem)), "flow accumulation")
        ox, oy = self.HYDRO_OUTLET
        self.isEqual(acc[oy, ox], (N - 2) ** 2 + 1, "the outlet collects the whole interior and itself")
        self.isEqual(acc[6, 6], 66, "confluence: both branches and itself")

    def test_04_drainage(self):
        fd = ilwis.do('MapFlowDirection', self.createHydroDEM(), 'slope', 'no')
        acc = ilwis.do('MapFlowAccumulation', fd)
        reference = accumulation(flowDirections(self.dem))
        for threshold in (5, 3):
            dr = self.rasterArray2D(ilwis.do('ExtractDrainageUseThresholdValue', acc, threshold))
            self.isEqualArray(dr, (reference > threshold).astype(float), f"drainage: accumulation above {threshold}")
        dr = self.rasterArray2D(ilwis.do('ExtractDrainageUseThresholdValue', acc, 5))
        network = {(int(x), int(y)) for y, x in np.argwhere(dr == 1)}
        self.isEqual(network, set(self.hydroChannels()), "threshold 5: exactly the valley floors (the Y)")

    def test_05_ordering(self):
        dem = self.createHydroDEM()
        fd = ilwis.do('MapFlowDirection', dem, 'slope', 'no')
        dr = ilwis.do('ExtractDrainageUseThresholdValue', ilwis.do('MapFlowAccumulation', fd), 5)
        result = ilwis.do('DrainageNetworkOrdering', dem, fd, dr, 0)
        self.isEqual(len(result), 3, "ordering gives a table, segment lines and a raster")
        table, lines, raster = result[0], result[1], result[2]

        self.isEqual(table.recordCount(), 3, "three segments: two branches and the trunk")
        self.isEqual(lines.featureCount(), 3, "three segment lines")
        strahler = [table.cell('Strahler', r) for r in range(3)]
        shreve = [table.cell('Shreve', r) for r in range(3)]
        self.isEqual(sorted(strahler), [1, 1, 2], "Strahler orders 1, 1 and 2")
        self.isEqual(sorted(shreve), [1, 1, 2], "Shreve orders 1, 1 and 2")
        trunk = strahler.index(2)
        branches = [r for r in range(3) if r != trunk]
        self.isAlmostEqualNum(table.cell('Length', trunk), 500, 0.01, "trunk: 5 steps of 100 m")
        for r in branches:
            self.isAlmostEqualNum(table.cell('Length', r), 4 * 100 * np.sqrt(2), 0.01, "branch: 4 diagonal steps")
            # link ids number the records from 1 (as in ILWIS 3); the raster uses record numbers
            self.isEqual(table.cell('DownstreamLinkID', r), trunk + 1, "branch flows into the trunk")
            self.isAlmostEqualNum(table.cell('DownstreamElevation', r), 6, 1e-6, "branch ends at the confluence (6 m)")
        self.isEqual(sorted(table.cell('UpstreamElevation', r) for r in branches), [12, 12.25], "branch tops: 12 and 12.25 m")
        # coordinates come as ilwis.Coordinate: pixel centres, y measured from the top (1300 m)
        tops = sorted((c.x, c.y) for c in (table.cell('UpstreamCoord', r) for r in branches))
        self.isEqual(tops, [(250, 1050), (1050, 1050)], "branch tops at pixels (2,2) and (10,2)")
        confluence = table.record(trunk)[1]
        self.isTrue(isinstance(confluence, ilwis.Coordinate) and (confluence.x, confluence.y) == (650, 650),
                    "record(): the trunk starts at the confluence pixel (6,6) as an ilwis.Coordinate")
        self.isAlmostEqualNum(table.cell('UpstreamElevation', trunk), 6, 1e-6, "trunk starts at the confluence")
        self.isAlmostEqualNum(table.cell('DownstreamElevation', trunk), 1, 1e-6, "trunk ends next to the outlet (1 m)")
        self.isAlmostEqualNum(table.cell('TotalUpstreamAlongDrainageLength', trunk), 8 * 100 * np.sqrt(2), 0.01,
                              "trunk: the upstream length is both branches")

        # the raster: each segment's pixels hold its record number, all other pixels are undefined
        ids = self.rasterArray2D(raster)
        expected = np.full((N, N), np.nan)
        for k in range(1, 5):
            expected[6 - k, 6 - k] = ids[2, 2]      # left branch
            expected[6 - k, 6 + k] = ids[2, 10]     # right branch
        expected[6:12, 6] = trunk
        self.isEqual(len({ids[2, 2], ids[2, 10], trunk}), 3, "the three segments have different numbers")
        self.isEqualArray(ids, expected, "ordering raster: segment numbers on the network, undefined elsewhere")
        self.isEqual([f['coverage_key'] for f in lines], ['1', '2', '3'], "segment lines: coverage_key numbers the segments")

    def chain(self):
        """The ILWIS chain on the valley: dem, flowdir, flowacc, drainage, ordering raster and segment lines."""
        c = {'dem': self.createHydroDEM()}
        c['flowdir'] = ilwis.do('MapFlowDirection', c['dem'], 'slope', 'no')
        c['flowacc'] = ilwis.do('MapFlowAccumulation', c['flowdir'])
        c['drainage'] = ilwis.do('ExtractDrainageUseThresholdValue', c['flowacc'], 5)
        result = ilwis.do('DrainageNetworkOrdering', c['dem'], c['flowdir'], c['drainage'], 0)
        c['ordering'], c['segments'] = result[2], result[1]
        return c

    def test_06_catchments(self):
        c = self.chain()
        result = ilwis.do('MapCatchmentExtraction', c['ordering'], c['flowdir'])
        polygons, raster = result[0], result[1]
        ids = self.rasterArray2D(raster)
        self.isEqual(polygons.featureCount(), 3, "three catchments")
        self.isEqual(len(result), 2, "catchment extraction gives polygons and a raster")
        # coverage_key k is the polygon of catchment k-1: the raster has that value at the polygon's centre
        grf = raster.geoReference()
        found = []
        for f in polygons:
            centre = grf.coord2Pixel(f['CenterCatchment'])
            found.append((f['coverage_key'], raster.pix2value(ilwis.Pixel(int(centre.x), int(centre.y))) + 1))
        self.isEqual([k for k, _ in found], ['1', '2', '3'], "catchment polygons: coverage_key 1..3")
        self.isTrue(all(int(k) == v for k, v in found), "catchment polygons: key k lies in raster catchment k-1")
        self.isTrue(np.isnan(ids[0]).all() and np.isnan(ids[-1]).all() and np.isnan(ids[:, 0]).all() and np.isnan(ids[:, -1]).all(),
                    "catchment raster: the edge is undefined")
        sizes = sorted(int((ids == k).sum()) for k in np.unique(ids[~np.isnan(ids)]))
        acc = accumulation(flowDirections(self.dem))
        # a branch catchment is everything that drains to the branch's last pixel
        self.isEqual(sizes, sorted([int(acc[5, 5]), int(acc[5, 7]), (N - 2) ** 2 - int(acc[5, 5]) - int(acc[5, 7])]),
                     "catchment sizes: 33 and 29 for the branches, the rest of the interior for the trunk")

    def test_07_overlandflowlength(self):
        c = self.chain()
        length = self.rasterArray2D(ilwis.do('MapOverlandFlowLength', c['ordering'], c['flowdir']))
        network = ~np.isnan(self.rasterArray2D(c['ordering']))
        expected = np.full((N, N), np.nan)
        for (x, y), reached in downstream(flowDirections(self.dem), network).items():
            if reached and not (x in (0, N - 1) or y in (0, N - 1)):
                expected[y, x] = reached[1]
        self.isEqualArray(np.round(length, 6), np.round(expected, 6), "overland flow length: along the flow path to the network")

    def test_08_internalrelief_variablethreshold(self):
        dem = self.createHydroDEM()
        for size in (3, 5):
            relief = self.rasterArray2D(ilwis.do('InternalRelief', dem, size))
            self.isEqualArray(np.round(relief, 6), np.round(internalRelief(self.dem, size), 6), f"internal relief, filter {size}")
        classes = [(10, 4), (1000, 8)]
        vt = self.rasterArray2D(ilwis.do('VariableThresholdComputation', dem, 3, 2, '10,4,1000,8'))
        self.isEqualArray(vt, variableThreshold(self.dem, 3, classes), "variable threshold: classified relief, majority in the window")

    def test_09_drainage_thresholdraster(self):
        c = self.chain()
        threshold = np.full((N, N), 5.0)
        threshold[4, 4] = 100      # a gap in the left branch
        dr = self.rasterArray2D(ilwis.do('ExtractDrainageUseThresholdRaster', c['flowacc'], self.createHydroRaster(threshold), c['flowdir']))
        self.isEqualArray(dr, self.rasterArray2D(c['drainage']), "threshold raster: the gap is closed again along the flow path")

    def test_10_relativedem(self):
        c = self.chain()
        rel = self.rasterArray2D(ilwis.do('relativedem', c['dem'], c['flowdir'], c['drainage']))
        drainage = self.rasterArray2D(c['drainage']) == 1
        expected = np.full((N, N), np.nan)
        for (x, y), reached in downstream(flowDirections(self.dem), drainage).items():
            if reached and not (x in (0, N - 1) or y in (0, N - 1)):
                (dx, dy), _ = reached
                expected[y, x] = self.dem[y, x] - self.dem[dy, dx]
        self.isEqualArray(np.round(rel, 6), np.round(expected, 6), "relative DEM: height above the drainage pixel the flow reaches")

        catchments = ilwis.do('MapCatchmentExtraction', c['ordering'], c['flowdir'])
        ids = self.rasterArray2D(catchments[1])
        norm = self.rasterArray2D(ilwis.do('normalizerelativedem', ilwis.do('relativedem', c['dem'], c['flowdir'], c['drainage']), catchments[0]))
        defined = ~np.isnan(norm)
        self.isTrue(defined.any() and np.nanmin(norm) == 0 and np.nanmax(norm) == 1, "normalized relative DEM runs from 0 to 1")
        # per catchment: relative height / the catchment's highest; checked inside the catchments, as
        # pixels on a boundary depend on the polygon shapes
        ok = True
        for k in np.unique(ids[~np.isnan(ids)]):
            inside = ids == k
            top = np.nanmax(rel[inside])
            for y in range(1, N - 1):
                for x in range(1, N - 1):
                    if (ids[y - 1:y + 2, x - 1:x + 2] == k).all():
                        ok &= bool(np.isclose(norm[y, x], rel[y, x] / top))
        self.isTrue(ok, "normalized relative DEM: relative height / the highest in the catchment")

    def test_11_catchmentmerge(self):
        c = self.chain()
        acc = accumulation(flowDirections(self.dem))
        args = (c['ordering'], c['flowdir'], c['flowacc'], c['dem'])

        def sizes(result):
            ids = self.rasterArray2D(result[1])
            return sorted(int((ids == k).sum()) for k in np.unique(ids[~np.isnan(ids)]))

        r = ilwis.do('MapCatchmentMergeWithStreamOrder', *args, 'strahler', 1, c['segments'])
        self.isEqual(sizes(r), sorted([int(acc[5, 5]), int(acc[5, 7])]), "Strahler 1: the two branch catchments")
        self.isEqual(r[3].featureCount(), 2, "Strahler 1: the two branch segments")
        self.isEqual([[f['coverage_key'] for f in r[i]] for i in (0, 2, 3)], [['1', '2']] * 3,
                     "Strahler 1: polygons, flow paths and segments are keyed 1..n")
        r = ilwis.do('MapCatchmentMergeWithStreamOrder', *args, 'strahler', 2, c['segments'])
        self.isEqual(sizes(r), [(N - 2) ** 2], "Strahler 2: one catchment, the whole interior")
        self.isEqual(r[3].featureCount(), 3, "Strahler 2: all three segments")
        self.isEqual(r[0].featureCount(), 1, "Strahler 2: one catchment polygon")
        r = ilwis.do('MapCatchmentMergeWithStreamOrder', *args, 'shreve', 2)
        self.isEqual(sizes(r), [(N - 2) ** 2], "Shreve 2 (without segment lines): one catchment")
        self.isEqual(r[3].featureCount(), 0, "without segment lines no segments are extracted")

        outlet = ilwis.FeatureCoverage()
        outlet.setCoordinateSystem(ilwis.CoordinateSystem('code=epsg:32631'))
        outlet.setEnvelope(ilwis.Envelope('0 0 1300 1300'))
        outlet.newFeature('Point(650 350)')    # pixel (6,9) on the trunk
        r = ilwis.do('MapCatchmentMergeWithOutlet', *args, outlet, 'no', c['segments'])
        self.isEqual(sizes(r), [int(acc[9, 6])], "outlet at (6,9): everything that drains to it")
        trunk = [f.geometry().toWKT() for f in r[3]][-1]
        self.isTrue(trunk.startswith('LINESTRING Z (650 650') and trunk.split(',')[-1].strip().startswith('650 350'),
                    "outlet: the trunk segment is cut at the outlet")
