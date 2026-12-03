import unittest as ut
import basetest as bt
import ilwis
import numpy as np

class TestTable(bt.BaseTest):
    def setUp(self):
        self.prepare('base')

    def test_01_table_creation(self):

        tbl = self.createEmptyTestTable()

        tbl.setCell("ints", 0 , 22)
        tbl.setCell("floats", 0, 34.987)
        tbl.setCell("items", 0, "stone")
        tbl.setCell("ints", 1 , ilwis.Const.iUNDEF)
        tbl.setCell("floats", 1 , ilwis.Const.rUNDEF)
        tbl.setCell("items", 1 , ilwis.Const.sUNDEF)

        self.isEqual(tbl.cell("ints", 0), 22, "Cell ints,0 by name is 22")
        self.isEqual(tbl.cell("floats", 0), 34.987, "Cell floats,0 by name is 34.987")
        self.isEqual(tbl.cell("items", 0), "stone", "Cell items,0 by name is stone")
        self.isEqual(tbl.cell("ints", 1), ilwis.Const.iUNDEF, "Cell ints,1 by name is undef")
        self.isEqual(tbl.cell("floats", 1), ilwis.Const.rUNDEF, "Cell floats,1 by name is undef")
        self.isEqual(tbl.cell("items", 1), ilwis.Const.sUNDEF, "Cell items,1 by name is undef")

        self.expectError(IndexError, tbl.cell, "ints", 4, msg="reading a record past the end raises IndexError")
