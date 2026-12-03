import unittest as ut
import basetest as bt
import ilwis
import numpy as np

class TestBasicPixelIterator(bt.BaseTest):
    def setUp(self):
        self.prepare('base')

    def test_01_pixels(self):

        rc = self.createSmallNumericRaster1Layer()
        pi = ilwis.PixelIterator(rc)
        arr = np.fromiter(pi, float)
        pi = ilwis.PixelIterator(rc) #reset

        lin = rc.size().linearSize()
       
        eq = False
        for i in range(lin):
            eq = float(next(pi)) == arr[i]
            if ( not eq):
                break
                
        self.isTrue(eq, "All Pixel values match")
        pi = ilwis.PixelIterator(rc);
        self.isEqual(pi.position(), ilwis.Pixel(0,0,0),"Start pixel iterator position ok")
        pi += 4
        self.isEqual(pi.position(), ilwis.Pixel(4,0,0),"moved pixel iterator position ok")
        pi2 = pi + 15
        self.isEqual(pi2.position(), ilwis.Pixel(4,1,0),"moved pixel iterator in assigned iter ok")
        self.isTrue(ilwis.Pixel(1, 1, 0) in pi, "Position contained in the valid range for the iterator,2D")
        self.isFalse(ilwis.Pixel(100, 100, 0) in pi, "Position not contained in the valid range for the iterator, 2D")
        self.isFalse(pi == pi2, "Two iterators are not equal")
        pi[10] = 1
        self.isEqual(pi[10], 1, "Value is set according to linear position")
        pi2 = ilwis.PixelIterator(pi[ilwis.Pixel(2, 2, 0)])
        self.isEqual(pi2.position(), ilwis.Pixel(2,2,0),"Current pixel iterator position ok")
        self.isEqual(float(pi2), 320,"Current pixel value ok")
        next(pi2)
        self.isEqual(float(pi2), 330,"Next pixel value ok")
        self.isTrue(pi2.xChanged(), "X changed")
        self.isFalse(pi2.yChanged(), "Y not changed")
        self.isFalse(pi2.zChanged(), "Z not changed")
        pi2 += 14
        self.isTrue(pi2.xChanged(), "More moved, X changed")
        self.isTrue(pi2.yChanged(), "More moved,Y changed")
        self.isFalse(pi2.zChanged(), "More moved,Z not changed")

        rc = self.createSmallNumericRaster3Layers()
        pi = ilwis.PixelIterator(rc)
        self.isTrue(ilwis.Pixel(1, 1, 1) in pi, "Position contained in the valid range for the iterator,3D")
        self.isFalse(ilwis.Pixel(100, 100, 3) in pi, "Position not contained in the valid range for the iterator, 3D")

        pi = ilwis.PixelIterator(rc)
        arr = np.fromiter(pi, float)
        pi = ilwis.PixelIterator(rc) #reset

        lin = rc.size().linearSize()
        eq = False
        for i in range(lin):
            eq = float(next(pi)) == arr[i]
            if ( not eq):
                break
                
        self.isTrue(eq, "All Pixel values match, 3D")


# --- the iteration order, boxes, flows, polygons and writing --------------------------------------
# A coded raster (15 x 12 x 3) whose pixel value tells its position: x + 100 * y + 10000 * z.
# Linear positions (int(pi), pi[n]) count from the upper corner of the box (its first reachable pixel);
# box bounds are inclusive; pi.end() lies one beyond the last reachable pixel.

XS, YS, ZS = 15, 12, 3


def code(x, y, z):
    return x + 100 * y + 10000 * z


def decode(v):
    v = int(round(v))
    return (v % 100, (v // 100) % 100, v // 10000)


def insidePolygon(x, y, ring):
    """Ray casting: is point (x, y) inside the closed ring [(x, y), ...]?"""
    inside = False
    for (x1, y1), (x2, y2) in zip(ring, ring[1:]):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            inside = not inside
    return inside


class TestPixelIteratorOrder(bt.BaseTest):
    def setUp(self):
        self.prepare('base')
        self.rc = self.codedRaster()
        self.ref = np.array([[[code(x, y, z) for x in range(XS)] for y in range(YS)] for z in range(ZS)], dtype=float)

    def codedRaster(self):
        rc = self.createEmptySmallNumericRaster()
        rc.setSize(ilwis.Size(XS, YS, ZS))
        for z in range(ZS):
            rc.array2raster(np.array([code(x, y, z) for y in range(YS) for x in range(XS)], dtype=np.int64), z)
        return rc

    def box(self):
        return ilwis.Box(ilwis.Pixel(2, 3, 1), ilwis.Pixel(5, 6, 2))

    def boxRef(self):
        return self.ref[1:3, 3:7, 2:6]   # [z, y, x], inclusive bounds

    def walk(self, pi, limit=10000):
        """(position, int(pi), value) for every step until the end; the changed flags after each step."""
        steps, flags = [], []
        while len(steps) < limit:
            pos, lin = pi.position(), int(pi)
            try:
                v = next(pi)
            except StopIteration:
                break
            steps.append(((pos.x, pos.y, pos.z), lin, v))
            flags.append((pi.xChanged(), pi.yChanged(), pi.zChanged()))
        return steps, flags

    def test_01_fullXYZ(self):
        pix = [decode(self.rc.pix2value(ilwis.Pixel(*xyz))) for xyz in [(0, 0, 0), (14, 0, 0), (0, 1, 0), (14, 11, 2)]]
        self.isEqual(pix, [(0, 0, 0), (14, 0, 0), (0, 1, 0), (14, 11, 2)], "the coded raster holds its positions")

        steps, flags = self.walk(ilwis.PixelIterator(self.rc))
        self.isEqual(len(steps), XS * YS * ZS, "every pixel is visited once")
        self.isEqualArray(np.array([s[2] for s in steps]), self.ref.flatten(), "XYZ: x first, then y, then z")
        self.isTrue([s[0] for s in steps] == [decode(s[2]) for s in steps], "position() is the pixel of the value")
        self.isTrue([s[1] for s in steps] == list(range(len(steps))), "int(pi) counts the steps from 0")
        self.isEqual(flags[0], (True, False, False), "along a row only x changes")
        self.isEqual(flags[XS - 1], (True, True, False), "at the end of a row x and y change")
        self.isEqual(flags[XS * YS - 1], (True, True, True), "at the end of a band x, y and z change")

    def test_02_boxXYZ(self):
        pi = ilwis.PixelIterator(self.rc, self.box())
        self.isEqual(str(pi.box()), "2 3 1 5 6 2", "the box of the iterator")
        self.isEqual(pi.position(), ilwis.Pixel(2, 3, 1), "starts at the upper corner of the box")
        self.isEqual(int(pi), 0, "the upper corner of the box is linear position 0")
        steps, flags = self.walk(pi)
        ref = self.boxRef()
        self.isEqual(len(steps), ref.size, "every pixel of the box is visited once (bounds inclusive)")
        self.isEqualArray(np.array([s[2] for s in steps]), ref.flatten(), "box XYZ: x first, then y, then z")
        self.isTrue([s[1] for s in steps] == list(range(len(steps))), "int(pi) counts from the box corner")
        self.isEqual(flags[3], (True, True, False), "at the end of a box row x and y change")
        self.isEqual(int(pi), ref.size, "after the last pixel the position is one beyond")
        self.isTrue(pi == pi.end(), "after the last pixel the iterator is at end()")
        self.isEqual(int(pi.end()), ref.size, "end() is one beyond the last reachable pixel")
        self.expectError(StopIteration, next, pi, msg="no next() at the end")

    def test_03_boxAccess(self):
        pi = ilwis.PixelIterator(self.rc, self.box())
        self.isEqual(decode(pi[0]), (2, 3, 1), "pi[0] is the upper corner of the box")
        self.isEqual(decode(pi[4]), (2, 4, 1), "pi[4] is the start of the second box row")
        self.isEqual(decode(pi[16]), (2, 3, 2), "pi[16] is the corner of the second band of the box")
        self.isEqual(decode(pi[31]), (5, 6, 2), "pi[31] is the last pixel of the box")
        self.isEqual(pi.position(), ilwis.Pixel(2, 3, 1), "reading pi[n] does not move the iterator")

        for xyz, expected in [((2, 3, 1), True), ((5, 6, 2), True), ((5, 3, 1), True), ((2, 6, 2), True),
                              ((6, 3, 1), False), ((1, 3, 1), False), ((2, 3, 0), False), ((2, 7, 1), False)]:
            self.isEqual(ilwis.Pixel(*xyz) in pi, expected, "pixel %s in the box" % (xyz,))

        pi = ilwis.PixelIterator(self.rc, self.box())
        pi += 5
        self.isEqual(pi.position(), ilwis.Pixel(3, 4, 1), "+= 5 moves 5 reachable pixels")
        self.isEqual(int(pi), 5, "linear position after += 5")
        pi2 = pi + 11
        self.isEqual(pi2.position(), ilwis.Pixel(2, 3, 2), "+ 11 moves on into the next band of the box")
        self.isEqual(pi.position(), ilwis.Pixel(3, 4, 1), "+ leaves the iterator itself")
        self.isTrue(pi < pi2, "an earlier iterator is smaller")

        pi = ilwis.PixelIterator(self.rc, self.box())
        pi[ilwis.Pixel(4, 5, 2)]
        self.isEqual(pi.position(), ilwis.Pixel(4, 5, 2), "pi[pixel] moves to the pixel")
        self.isEqual(decode(float(pi)), (4, 5, 2), "the value at the pixel")
        self.isEqual(int(pi), 2 + 2 * 4 + 16, "the linear position of the pixel in the box")
        next(pi)
        self.isEqual(pi.position(), ilwis.Pixel(5, 5, 2), "next() goes on from the pixel")

    def test_04_fullZXY(self):
        pi = ilwis.PixelIterator(self.rc)
        pi.setFlow(ilwis.Flow.ZXY)
        steps, flags = self.walk(pi)
        self.isEqual(len(steps), XS * YS * ZS, "ZXY: every pixel is visited once")
        self.isEqualArray(np.array([s[2] for s in steps]), self.ref.transpose(1, 2, 0).flatten(), "ZXY: z first, then x, then y")
        self.isTrue([s[0] for s in steps] == [decode(s[2]) for s in steps], "ZXY: position() is the pixel of the value")
        self.isTrue(all(f[2] for f in flags), "ZXY: z changes on every step")
        moved = [steps[i][0][0] != steps[i + 1][0][0] for i in range(len(steps) - 1)]
        self.isTrue([f[0] for f in flags[:-1]] == moved, "ZXY: x changes only when x moves")
        self.isTrue(pi == pi.end(), "ZXY: at end() after the last pixel")

        pi = ilwis.PixelIterator(self.rc)
        pi.setFlow(ilwis.Flow.ZXY)
        pi += 4
        self.isEqual(pi.position(), ilwis.Pixel(1, 0, 1), "ZXY: += 4 moves 4 pixels in z-x-y order")
        self.isTrue(ilwis.Pixel(3, 2, 1) in pi, "ZXY: pixel in the raster")
        pi[ilwis.Pixel(3, 2, 1)]
        self.isEqual(pi.position(), ilwis.Pixel(3, 2, 1), "ZXY: pi[pixel] moves to the pixel")
        next(pi)
        self.isEqual(pi.position(), ilwis.Pixel(3, 2, 2), "ZXY: next() goes on in z from the pixel")

    def test_05_boxZXY(self):
        pi = ilwis.PixelIterator(self.rc, self.box())
        pi.setFlow(ilwis.Flow.ZXY)
        steps, flags = self.walk(pi)
        ref = self.boxRef()
        self.isEqual(len(steps), ref.size, "box ZXY: every pixel of the box is visited once")
        self.isEqualArray(np.array([s[2] for s in steps]), ref.transpose(1, 2, 0).flatten(), "box ZXY: z first, then x, then y")
        self.isTrue([s[0] for s in steps] == [decode(s[2]) for s in steps], "box ZXY: position() is the pixel of the value")
        self.isTrue(all(f[2] for f in flags), "box ZXY: z changes on every step")
        self.isTrue(pi == pi.end(), "box ZXY: at end() after the last pixel")

    def test_06_writing(self):
        rc = self.codedRaster()
        pi = ilwis.PixelIterator(rc, self.box())
        pi[4] = -1
        pi[31] = -2
        expected = self.ref.copy()
        expected[1, 4, 2] = -1
        expected[2, 6, 5] = -2
        self.isEqualArray(self.rasterArray(rc), expected, "pi[n] = v writes the n-th pixel of the box")

        rc = self.codedRaster()
        pi = ilwis.PixelIterator(rc)
        pi[200] = -3
        expected = self.ref.copy()
        expected[1, 1, 5] = -3
        self.isEqualArray(self.rasterArray(rc), expected, "pi[n] = v on the whole raster")

    def polygonRef(self, ring):
        grf = self.rc.geoReference()
        pixels = []
        for z in range(ZS):
            for y in range(YS):
                for x in range(XS):
                    c = grf.pixel2Coord(ilwis.PixelD(x + 0.5, y + 0.5))
                    if insidePolygon(c.x, c.y, ring):
                        pixels.append((x, y, z))
        return pixels

    def test_07_polygon(self):
        # The reachable pixels follow the rasterized (Bresenham) boundary, so edge pixels depend on
        # rounding: check that every pixel whose centre lies inside is visited, and nothing far outside.
        csy = self.rc.coordinateSystem()
        grf = self.rc.geoReference()
        for label, ring in [("rectangle", [(6, 58), (14, 58), (14, 50), (6, 50), (6, 58)]),
                            ("triangle", [(6, 58), (20, 58), (6, 44), (6, 58)])]:
            wkt = "POLYGON((%s))" % ", ".join("%g %g" % p for p in ring)
            steps, flags = self.walk(ilwis.PixelIterator(self.rc, ilwis.Geometry(wkt, csy)))
            got = [decode(s[2]) for s in steps]
            self.isEqual([s[0] for s in steps if s[0] != decode(s[2])][:3], [], label + ": position() is the pixel of the value")
            self.isTrue(got == sorted(got, key=lambda p: (p[2], p[1], p[0])) and len(set(got)) == len(got),
                        label + ": XYZ order, every pixel once")
            missing = sorted(set(self.polygonRef(ring)) - set(got))
            self.isEqual(missing[:5], [], label + ": every pixel whose centre lies inside is visited")
            self.isEqual(sorted({p[2] for p in got}), list(range(ZS)), label + ": all bands are visited")
            bands = [sorted((x, y) for (x, y, z) in got if z == band) for band in range(ZS)]
            self.isTrue(bands[0] == bands[1] == bands[2], label + ": the same pixels in every band")
            xs, ys = [p[0] for p in ring], [p[1] for p in ring]
            lo = grf.coord2Pixel(ilwis.Coordinate(min(xs), max(ys)))
            hi = grf.coord2Pixel(ilwis.Coordinate(max(xs), min(ys)))
            outside = [p for p in got if not (int(lo.x) <= p[0] <= int(hi.x) and int(lo.y) <= p[1] <= int(hi.y))]
            self.isEqual(outside[:5], [], label + ": no pixel outside the polygon's envelope")



   




     
