import unittest as ut
import basetest as bt
import ilwis
import numpy as np

class TestBasicRasterCoverage(bt.BaseTest):
    def setUp(self):
        self.prepare('base')
        self.baseXSize = 15
        self.baseYSize = 12
        self.baseZSize = 3
      


    def test_01_createEmptyNumericRaster(self):
        rc = self.createEmptySmallNumericRaster()
        rc.setSize(ilwis.Size(15,12,3))
        self.isEqual(rc.size().xsize, self.baseXSize,"Check X Size of raster")
        self.isEqual(rc.size().ysize, self.baseYSize,"Check Y Size of raster")
        self.isEqual(rc.size().zsize, self.baseZSize,"Check Z Size of raster")

        datadef = rc.datadef()
        nr = datadef.range().toNumericRange()
        self.isEqual(nr.min(), 0, "Minimum value of rasters numeric range")
        self.isEqual(nr.max(), 1000000.0, "Maximum value of rasters numeric range")
        csy = rc.coordinateSystem()
        self.isEqual(csy.name(), "LatLon WGS 84", "Check if the coordinate system of the raster is correct")
        
        # GeoReference(csy, envelope, size) is 'cornerofcorners' by default (since 2023): the envelope
        # is the outer edge of the corner pixels
        self.isAlmostEqualEnvelope(rc.envelope(), ilwis.Envelope("0 25 30 60"), 0.000001, "Is the raster bounded by the correct coordinates")

        # 'centerofcorners': the envelope runs through the centres of the corner pixels, so the raster
        # extends half a pixel beyond it (pixel size 30/14 by 35/11)
        grf = ilwis.GeoReference("epsg:4326", ilwis.Envelope("0 25 30 60"), ilwis.Size(15,12), "centerofcorners")
        rc = ilwis.RasterCoverage()
        rc.setGeoReference(grf)
        self.isAlmostEqualEnvelope(rc.envelope(), ilwis.Envelope("-1.071429 23.409091 31.071429 61.590909"), 0.000001, "Raster envelope with a centerofcorners georeference")

    def test_02_createThematicRaster(self):

        rc = self.createSmallThematicRaster1Layer()
    
        self.isEqual(self.dfThematic.domain().getRange().toThematicRange().listAll(), rc.datadef().domain().getRange().toThematicRange().listAll(),"Thematic domain set correctly")

        self.isEqual(rc.pix2value(ilwis.Pixel(1,1)), 1, "Checking pixel value at 1,1, default case")
        self.isEqual(rc.pix2value(ilwis.Pixel(9,7)), 0, "Checking pixel value at 9,7, default case")
        self.isEqual(rc.pix2value(ilwis.Pixel(11,7)), 2, "Checking pixel value at 11,7, default case")



    def test_05_addRasterBandsBands(self):

        rc = self.createSmallNumericRaster1Layer()
        # atm the raster has only one band (default)
      
        self.isEqual(rc.pix2value(ilwis.Pixel(1,1)), 160, "Checking pixel value at 1,1, default case")
        self.isEqual(rc.pix2value(ilwis.Pixel(9,7)), 1140, "Checking pixel value at 9,7, default case")
        self.isEqual(rc.pix2value(ilwis.Pixel(9,0)), ilwis.Const.rUNDEF, "iUNDEF in an int64 array is an undefined pixel")

        # array2raster turns the undefined markers of each array type into undefined pixels
        for dtype, undef in ((np.int16, ilwis.Const.shUNDEF), (np.int32, ilwis.Const.iUNDEF), (np.uint32, ilwis.Const.iUNDEF),
                             (np.int64, ilwis.Const.iUNDEF), (np.float32, ilwis.Const.flUNDEF), (np.float64, ilwis.Const.rUNDEF)):
            rc = self.createEmptySmallNumericRaster()
            rc.setSize(ilwis.Size(15,12))
            arr = np.arange(15 * 12).astype(dtype)
            arr[3] = undef
            rc.array2raster(arr)
            self.isEqual(rc.pix2value(ilwis.Pixel(3,0)), ilwis.Const.rUNDEF, f"array2raster {np.dtype(dtype).name}: undefined marker")
            self.isEqual(rc.pix2value(ilwis.Pixel(4,0)), 4, f"array2raster {np.dtype(dtype).name}: other values unchanged")

        rc = self.createSmallNumericRaster3Layers()
       
        self.isEqual(rc.pix2value(ilwis.Pixel(4,9,0)),1390, "Checking pixel value at 4,9,0, band 0, per band fill")
        self.isEqual(rc.pix2value(ilwis.Pixel(4,9,1)), 3190, "Checking pixel value at 4,9,1, band 1, per band fill")
        self.isEqual(rc.pix2value(ilwis.Pixel(4,9,2)),4990, "Checking pixel value at 4,9,2, band 2, per band fill")

        rc = self.createSmallNumericRaster3Layers()

        array4 = np.empty(15 * 12 * 3, dtype = int)

        for i in range(len(array4)):
            array4[i] = i * 10

        rc.array2raster(array4) #all at once
    
        self.isEqual(rc.pix2value(ilwis.Pixel(2,11,0)),1670, "Checking pixel value at 2,11,0, band 0, bulk fill")
        self.isEqual(rc.pix2value(ilwis.Pixel(2,11,1)), 3470, "Checking pixel value at 2,11,1, band 1, bulk fill")
        self.isEqual(rc.pix2value(ilwis.Pixel(2,11,2)),5270, "Checking pixel value at 2,11,2, band 2, bulk fill")

    


        
