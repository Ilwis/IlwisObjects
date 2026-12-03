import basetest as bt
import ilwis

UNDEF = ilwis.Const.rUNDEF


class TestMapcalc(bt.BaseTest):
    def setUp(self):
        self.prepare('base')

    def checkMapcalc(self, expression, inputs, expected, delta=None):
        """Runs mapcalc(expression, *inputs) and checks the pixels: [((x, y, z), value), ...]."""
        rc = ilwis.do("mapcalc", expression, *inputs)
        self.checkPixels(rc, 'mapcalc ' + expression, expected, delta)

    # rc: 3 bands of i * 10 (+ 180 * 10 per band), undefined at 0,2,0
    # rc3: the same plus a sine wave, so it is a bit above or below rc
    def test_01_basic_operations(self):
        rc = self.createSmallNumericRaster3Layers()
        rc3 = self.createSmallNumericRaster3Layers(1)

        self.checkMapcalc('@1+1', [rc], [((4,9,0), 1391), ((4,9,1), 3191), ((4,9,2), 4991), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1-1', [rc], [((4,9,0), 1389), ((4,9,1), 3189), ((4,9,2), 4989), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1*2', [rc], [((4,9,0), 2780), ((4,9,1), 6380), ((4,9,2), 9980), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1/2', [rc], [((4,9,0), 695), ((4,9,1), 1595), ((4,9,2), 2495), ((0,2,0), UNDEF)])
        self.checkMapcalc('(@1+1) * 2', [rc], [((4,9,0), 2782), ((4,9,1), 6382), ((4,9,2), 9982), ((0,2,0), UNDEF)])
        self.checkMapcalc('(@1+1) * (@1 + 10)', [rc], [((4,9,0), 1947400), ((4,9,1), 10211200), ((4,9,2), 24955000), ((0,2,0), UNDEF)])

        self.checkMapcalc('@1 - @2', [rc3, rc], [((4,9,0), -8), ((4,9,1), -16), ((4,9,2), -46), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 * @2', [rc3, rc], [((4,9,0), 1920980.0), ((4,9,1), 10125060.0), ((4,9,2), 24670560.0), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 / @2', [rc3, rc], [((4,9,0), 0.9942), ((4,9,1), 0.995), ((4,9,2), 0.9908), ((0,2,0), UNDEF)], delta=0.001)
        self.checkMapcalc('@1 + @2', [rc3, rc], [((4,9,0), 2772), ((4,9,1), 6364), ((4,9,2), 9934), ((0,2,0), UNDEF)])

        self.checkMapcalc('@1 > @2', [rc3, rc], [((2,1,0), 1), ((7,4,1), 0), ((9,11,2), 0), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 < @2', [rc3, rc], [((2,1,0), 0), ((7,4,1), 1), ((9,11,2), 1), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 >= @2', [rc3, rc], [((2,1,0), 1), ((7,4,1), 0), ((9,11,2), 0), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 <= @2', [rc3, rc], [((2,1,0), 0), ((7,4,1), 1), ((9,11,2), 1), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 == @2', [rc3, rc], [((3,1,0), 1), ((7,4,1), 0), ((9,11,2), 0), ((0,2,0), UNDEF)])
        self.checkMapcalc('@1 != @2', [rc3, rc], [((3,1,0), 0), ((7,4,1), 1), ((9,11,2), 1), ((0,2,0), UNDEF)])

    # the first and last pixels of the raster (the last one was once computed from the first input pixel)
    def test_03_first_and_last_pixel(self):
        rc = self.createSmallNumericRaster3Layers()
        rc1 = self.createSmallNumericRaster1Layer()   # one band: i * 10, undefined at 9,0

        self.checkMapcalc('@1+1', [rc], [((0,0,0), 1), ((14,11,0), 1791), ((0,0,2), 3601), ((14,11,2), 5391)])
        self.checkMapcalc('@1+1', [rc1], [((0,0), 1), ((14,11), 1791), ((9,0), UNDEF)])
        # a one-band raster with a three-band one: the one band is used for every band
        self.checkMapcalc('@1+@2', [rc, rc1], [((0,0,0), 0), ((4,9,1), 4580), ((14,11,0), 3580), ((14,11,2), 7180), ((9,0,2), UNDEF)])

    def test_02_functions(self):
        rc1 = self.createSmallNumericRaster3Layers()
        rc2 = self.createSmallNumericRaster3Layers(1)

        self.checkMapcalc('iff(@1>@2, @1, @2)', [rc1, rc2], [((11,2,0), 417), ((4,9,1), 3190), ((4,9,2), 4990), ((0,2,0), UNDEF)])
        self.checkMapcalc('sin(@1)', [rc1], [((4,9,0), 0.9880502161512134), ((4,9,1), -0.959001196690617), ((4,9,2), 0.9131173886021952), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('cos(@1)', [rc1], [((4,9,0), 0.1541323144689025), ((4,9,1), -0.2834020196575257), ((4,9,2), 0.4076967434654192), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('tan(@1)', [rc1], [((4,9,0), 6.410402773459688), ((4,9,1), 3.383889775554572), ((4,9,2), 2.2396975282184113), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('asin(sin(@1))', [rc1], [((4,9,0), 1.4160471133113888), ((4,9,1), -1.2834566063598631), ((4,9,2), 1.1508660994083375), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('acos(cos(@1))', [rc1], [((4,9,0), 1.4160471133113888), ((4,9,1), 1.8581360472299302), ((4,9,2), 1.1508660994083375), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('arcsin(sin(@1))', [rc1], [((4,9,0), 1.4160471133113888), ((4,9,1), -1.2834566063598631), ((4,9,2), 1.1508660994083375), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('arccos(cos(@1))', [rc1], [((4,9,0), 1.4160471133113888), ((4,9,1), 1.8581360472299302), ((4,9,2), 1.1508660994083375), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('atan(@1)', [rc1], [((4,9,0), 1.5700769024585828), ((4,9,1), 1.5704828471813406), ((4,9,2), 1.570595925995976), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('arctan(@1)', [rc1], [((4,9,0), 1.5700769024585828), ((4,9,1), 1.5704828471813406), ((4,9,2), 1.570595925995976), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('asinh(@1/1000)', [rc1], [((4,9,0), 1.1321558865374093), ((4,9,1), 1.8768765808782881), ((4,9,2), 2.3104752918167666), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('arcsinh(@1/1000)', [rc1], [((4,9,0), 1.1321558865374093), ((4,9,1), 1.8768765808782881), ((4,9,2), 2.3104752918167666), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('acosh(@1/1000)', [rc1], [((4,9,0), 0.856733176646083), ((4,9,1), 1.8276425380669532), ((4,9,2), 2.2903882987985305), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('arccosh(@1/1000)', [rc1], [((4,9,0), 0.856733176646083), ((4,9,1), 1.8276425380669532), ((4,9,2), 2.2903882987985305), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('atanh(@1/10000)', [rc1], [((4,9,0), 0.13990572950972568), ((4,9,1), 0.3305334232839011), ((4,9,2), 0.5479736985088665), ((0,2,0), UNDEF)], delta=0.0001)
        self.checkMapcalc('pow(@1,2)', [rc1], [((4,9,0), 1932100.0), ((4,9,1), 10176100.0), ((4,9,2), 24900100.0), ((0,2,0), UNDEF)], delta=0.01)
        # ln and log10 of 0 (pixel 0,0,0) are undefined
        self.checkMapcalc('ln(@1)', [rc1], [((4,9,0), 7.237059026124737), ((4,9,1), 8.06777619577889), ((4,9,2), 8.515191188745565), ((0,2,0), UNDEF), ((0,0,0), UNDEF)], delta=0.01)
        self.checkMapcalc('ln(@1/1000)', [rc1], [((4,9,0), 0.3293037471426003), ((4,9,1), 1.1600209167967532), ((4,9,2), 1.6074359097634274)], delta=0.01)
        self.checkMapcalc('log10(@1)', [rc1], [((4,9,0), 3.143014800254095), ((4,9,1), 3.503790683057181), ((4,9,2), 3.6981005456233897), ((0,2,0), UNDEF), ((0,0,0), UNDEF)], delta=0.01)
        self.checkMapcalc('max(@1,@2)', [rc1, rc2], [((11,2,0), 417), ((4,9,1), 3190), ((4,9,2), 4990), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('min(@1,@2)', [rc1, rc2], [((11,2,0), 410), ((4,9,1), 3174), ((4,9,2), 4944), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('ceil(sin(@1) * 3)', [rc1], [((11,2,0), 3), ((4,9,1), -2), ((4,9,2), 3), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('floor(sin(@1) * 3)', [rc1], [((11,2,0), 2), ((4,9,1), -3), ((4,9,2), 2), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('abs(sin(@1))', [rc1], [((4,9,0), 0.9880502161512134), ((4,9,1), 0.959001196690617), ((4,9,2), 0.9131173886021952), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('sq(@1)', [rc1], [((4,9,0), 1932100.0), ((4,9,1), 10176100.0), ((4,9,2), 24900100.0), ((0,2,0), UNDEF)], delta=0.01)
        self.checkMapcalc('sqrt(@1)', [rc1], [((4,9,0), 37.282703764614496), ((4,9,1), 56.480084985771754), ((4,9,2), 70.63993204979744), ((0,2,0), UNDEF)], delta=0.01)
