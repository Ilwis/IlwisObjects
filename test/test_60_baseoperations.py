import unittest as ut
import basetest as bt
import ilwis
import numpy as np

class TestBaseOperations(bt.BaseTest):
    def setUp(self):
        self.prepare('base')

  

    def test_01_caddRasterBand(self):

        rc1 = self.createSmallNumericRaster1Layer()
        rc2 = self.createSmallNumericRaster1Layer(10000)
    
        rc3 = ilwis.do("addrasterband", rc1, rc2, "none")

        self.isEqual(rc3.size(), ilwis.Size(15,12,2), "Z size is 2")
        self.isEqual(rc3.pix2value(ilwis.Pixel(4,9,0)), 1390, "band 0 value is 1390")
        self.isEqual(rc3.pix2value(ilwis.Pixel(4,9,1)), 11390, "band 1 value is 11390")

        rc4 = ilwis.RasterCoverage()

        self.expectIlwisError(ilwis.do, "addrasterband", rc1, rc4, "none", msg="aborted addrasterband adding invalid raster,")
        self.expectIlwisError(ilwis.do, "addrasterband", rc4, rc1, "none", msg="aborted addrasterband starting invalid raster")

        rc4 = self.createSmallThematicRaster1Layer()

        self.expectIlwisError(ilwis.do, "addrasterband", rc1, rc4, "none", msg="aborted addrasterband adding incompatible rasters")

             
    def test_02_addColumn(self):

        tbl = self.createTestTable()

        dom = ilwis.NumericDomain()
        newTbl = ilwis.do("addcolumn", tbl, "newcol1", dom)
        self.isEqual(newTbl.columnCount(), 8, "Column count is now 8 (was 7)")
        self.isEqual(newTbl.columnDefinition(7).datadef().domain().valueType() , ilwis.it.DOUBLE, "Column domain is 64 bit float")
        self.expectIlwisError(ilwis.do, "addcolumn", tbl, "newcol1", dom, msg="aborted adding same name column")

    def test_03_groupbycolumn(self):

        tbl = self.createTestTable()
        newTbl = ilwis.do("groupby", tbl, "items", "sum")
        self.isEqual(newTbl.recordCount(), 3, "new tbl has 3 records (grouped)")
        self.isEqual(newTbl.cell("ints", 0),22,"Stone 1 element, aggregate(sum) column ints =22")
        self.isEqual(newTbl.cell("ints", 1),576,"Houses 3 element, aggregate(sum) column ints =576")
        self.isEqual(newTbl.cell("ints", 2),381,"water 2 element, aggregate(sum) column ints =381")

        newTbl = ilwis.do("groupby", tbl, "items", "average")
        self.isEqual(newTbl.cell("ints", 0),22,"Stone 1 element, aggregate(avg) column ints =22")
        self.isEqual(newTbl.cell("ints", 1),192,"Houses 3 element, aggregate(avg) column ints =192")
        # (72 + 309) / 2 = 190.5, rounded in the integer column
        self.isEqual(newTbl.cell("ints", 2),191,"water 2 element, aggregate(avg) column ints =191")

        newTbl = ilwis.do("groupby", tbl, "items", "maximum")

        self.isEqual(newTbl.cell("ints", 0),22,"Stone 1 element, aggregate(maximum) column ints =22")
        self.isEqual(newTbl.cell("ints", 1),309,"Houses 3 element, aggregate(maximum) column ints =309")
        self.isEqual(newTbl.cell("ints", 2),309,"water 2 element, aggregate(maximum) column ints =309")

        newTbl = ilwis.do("groupby", tbl, "items", "minimum")

        self.isEqual(newTbl.cell("ints", 0),22,"Stone 1 element, aggregate(minimum) column ints =22")
        self.isEqual(newTbl.cell("ints", 1),77,"Houses 3 element, aggregate(minimum) column ints =77")
        self.isEqual(newTbl.cell("ints", 2),72,"water 2 element, aggregate(minimum) column ints =72")

        self.expectIlwisError(ilwis.do, "groupby", tbl, "items", "predom", msg="aborted using illegal grouping")
        self.expectIlwisError(ilwis.do, "groupby", tbl, "nonsens", "sum", msg="aborted using illegal column")
        emptyTbl = ilwis.Table()
        self.expectIlwisError(ilwis.do, "groupby", emptyTbl, "items", "sum", msg="aborted using illegal table")

    def test_04_convertcolumndomain(self):

        tbl = self.createTestTable()

        newTbl = ilwis.do("convertcolumndomain", tbl, "strings2", "integer","?")

        self.isEqual(newTbl.cell("strings2", 1),200,"second element of strings2 is now the number 200")

        newTbl = ilwis.do("convertcolumndomain", tbl, "strings1", "integer","?")

        self.isEqual(newTbl.cell("strings1", 1),ilwis.constants.rUNDEF,"No conversion possible as string1 is pure strings")
        emptyTbl = ilwis.Table()
        self.expectIlwisError(ilwis.do, "convertcolumndomain", tbl, "illegalcolumn", "value", "?", msg="aborted using not existing column")
        self.expectIlwisError(ilwis.do, "convertcolumndomain", emptyTbl, "illegalcolumn", "value", "?", msg="aborted using empty table")

        rc = self.createSmallThematicRaster1Layer()

        newTbl = ilwis.do("convertcolumndomain", tbl, "strings2", "integer","?")
        self.isEqual(newTbl.cell("strings2", 1),200,"second element of strings2 is now the number 200(rc case)")

        newTbl = ilwis.do("convertcolumndomain", tbl, "strings1", "identifier", '?')
       
        self.isEqual(newTbl.cell("strings1", 1),'noot',"second element of strings1 is now the named item 'noot'(rc case)")
        self.isEqual(newTbl.columnDefinition('strings1').valueType(), ilwis.it.NAMEDITEM, "column is now filled with named items(id domain)")

    def test_05_copyColumn(self):

        tbl1 = self.createTestTable()
        tbl2 = ilwis.Table()

        tbl3 = ilwis.do('copycolumn',tbl1, 'strings1', tbl2, 'morestrings', '?', '?')

        self.isEqual(tbl1.recordCount(), tbl2.recordCount(), 'The number of records should be the same')
        self.isEqual(tbl3.recordCount(), tbl2.recordCount(), 'same records, same table')
        self.isEqual(tbl3.columnCount(), 1, 'The number of columns should be 1')
        self.isEqual(tbl3.cell(0,2), 'mies', 'The number of columns should be 1')

        tbl1 = self.createKeyedTestTable() #key = items
        tbl2 = ilwis.Table()
        cdef = ilwis.ColumnDefinition("otheritems", self.createThematicDomain(), 0)
        tbl2.addColumn(cdef)
        tbl2.setCells("otheritems",['water','houses', 'stone', 'grass']) 
        tbl3 = ilwis.do('copycolumn',tbl1, 'items', tbl2, 'morestrings', 'items', 'otheritems')
        self.isEqual(tbl3.cell(1,1), 'houses', 'straight copy would have been water')

        emptyTbl = ilwis.Table()
        self.expectIlwisError(ilwis.do, 'copycolumn', emptyTbl, "illegalcolumn", tbl2, 'morestrings', 'items', 'otheritems', msg='aborted using empty input table')
        self.expectIlwisError(ilwis.do, 'copycolumn', tbl1, "illegalcolumn", tbl2, 'morestrings', 'items', 'otheritems', msg='aborted using illegal column 1')
        self.expectIlwisError(ilwis.do, 'copycolumn', tbl1, "items", tbl2, '', 'items', 'otheritems', msg='aborted using empty column 2')   

    def test_06_selection(self):

        rc = self.createSmallNumericRaster1Layer()
        rc2 = ilwis.do("selection", rc, 'boundingbox(3 4, 8 10)')
        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),rc.pix2value(ilwis.Pixel(3,4)), "min corner out Pix 0,0 equals in pix 3,4")
        self.isEqual(rc2.pix2value(ilwis.Pixel(5,6)),rc.pix2value(ilwis.Pixel(8,10)), "max corner out Pix 5,6 equals in pix 8,10")

        rc2 = ilwis.do("selection", rc, 'boundingbox(3 4, 18 110)')
        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),ilwis.constants.rUNDEF, "illegal bounding box, so no output")

        rc2 = ilwis.do("selection", rc, 'pixelvalue > 1000')
        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),ilwis.constants.rUNDEF, "undefined as original was below 1000")
        self.isEqual(rc2.pix2value(ilwis.Pixel(12,9)),1470, "1470 is above 1000")
   
        rc2 = ilwis.do("selection", rc, 'pixelvalue > 1000 with: boundingbox(3 4, 8 10)')

        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),ilwis.constants.rUNDEF, "with condition, min corner out undefined")
        self.isEqual(rc2.pix2value(ilwis.Pixel(5,6)),rc.pix2value(ilwis.Pixel(8,10)), "with condition, max corner still okay")

        rc2 = ilwis.do("selection", rc, 'pixelvalue > 1000 or pixelvalue < 800 with: boundingbox(3 4, 8 10)')

        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),rc.pix2value(ilwis.Pixel(3,4)), "with or condition, min corner is the same")
        self.isEqual(rc2.pix2value(ilwis.Pixel(1,2)),ilwis.constants.rUNDEF, "with or condition, middle is undefined")
        self.isEqual(rc2.pix2value(ilwis.Pixel(5,6)),rc.pix2value(ilwis.Pixel(8,10)), "with or condition, max corner still okay")

        rc2 = ilwis.do("selection", rc, 'envelope(10 30, 25 50)')

        self.isEqual(rc2.pix2value(ilwis.Pixel(0,0)),rc.pix2value(ilwis.Pixel(5,3)), "min corner out Pix 0,0 equals in pix 5,3 envelope case")
        self.isEqual(rc2.pix2value(ilwis.Pixel(7,6)),rc.pix2value(ilwis.Pixel(12,9)), "max corner out Pix 7,6 equals in pix 12,9 envelope case")

        rcEmpty = self.createEmptySmallNumericRaster()

        self.expectIlwisError(ilwis.do, 'selection', rcEmpty, 'boundingbox(3 4, 8 10)', msg='aborted, empty input raster') 

        rc = self.createSmallNumericRaster1Layer()
        self.expectIlwisError(ilwis.do, 'selection', rc, 'boundingbox(3 4, 10)', msg='aborted, illegal bounding box') 
        self.expectIlwisError(ilwis.do, 'selection', rc, 'envelope(10 30, 50)', msg='aborted, illegal envelope') 
        self.expectIlwisError(ilwis.do, 'selection', rc, 'pxvalue > 1000', msg='aborted, illegal attribute name pxvalue') 
        self.expectIlwisError(ilwis.do, 'selection', rc, 'pixelvalue > 1000 blup pixelvalue < 2000', msg='aborted, illegal keyword blup') 

    def test_07_selectionFeature(self):

        fc = self.createFeatureCoverage()

        fcOut= ilwis.do("selection", fc, 'envelope(20 35, 33 65)')
        self.isEqual(fcOut.featureCount(), 2, "One point & one polygon fit for envelope" )
        fcOut= ilwis.do("selection", fc, 'polygon((20 35, 20 62, 28 61, 33 28, 20 35))')
        self.isEqual(fcOut.featureCount(), 2, "One point & one polygon fit for polygon" )

        fcOut= ilwis.do("selection", fc, 'ints == 7120 with: polygon((20 35, 20 62, 28 61, 33 28, 20 35))')
        self.isEqual(fcOut.featureCount(), 1, "One point fits for polygon and attribute" )

        fcOut= ilwis.do("selection", fc, 'ints == 7120 or strings2 == \'450\' with: polygon((20 35, 20 62, 28 61, 33 28, 20 35))')
        self.isEqual(fcOut.featureCount(), 2, "One point & one polygon fit for polygon with attributes condition" )

        self.expectIlwisError(ilwis.do, 'selection', fc, 'envelope(10 30, 50)', msg='aborted, illegal envelope 2') 
        self.expectIlwisError(ilwis.do, 'selection', fc, 'inty > 1000', msg='aborted, illegal attribute name inty') 

       
      



        

        


       