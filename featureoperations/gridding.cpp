/*IlwisObjects is a framework for analysis, processing and visualization of remote sensing and gis data
Copyright (C) 2018  52n North

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.*/

#include <QString>
#include <QUrl>
#include <QVariant>
#include <memory>
#include <utility>
#include <vector>
#include "box.h"
#include "coverage.h"
#include "errmessages.h"
#include "ilwiscoordinate.h"
#include "ilwistypes.h"
#include "kernelmessages.h"
#include "mastercatalog.h"
#include "catalog/resource.h"
#include "table.h"
#include "geos/geom/CoordinateSequence.h"
#include "geos/geom/Polygon.h"
#include "geos/geom/GeometryFactory.h"
#include "factory.h"
#include "abstractfactory.h"
#include "featurefactory.h"
#include "featurecoverage.h"
#include "feature.h"
#include "symboltable.h"
#include "operationhelper.h"
#include "operationExpression.h"
#include "operation.h"
#include "gridding.h"

using namespace Ilwis;
using namespace FeatureOperations;

Gridding::Gridding() = default;

Gridding::Gridding(quint64 metaid, const Ilwis::OperationExpression &expr) : OperationImplementation(metaid, expr)
{

}

bool Gridding::execute(ExecutionContext *ctx, SymbolTable &symTable)
{
    if (_prepState == sNOTPREPARED)
        if((_prepState = prepare(ctx, symTable)) != sPREPARED)
            return false;

    for(int fx=0; fx < _xsize; ++fx) {
        for(int fy=0; fy < _ysize; ++fy) {
            // _top is the top-left corner: the cells go right and down from it
            Coordinate c1(_top + std::vector<double>{_cellXSize * fx, -_cellYSize * fy });
            Coordinate c2(_top + std::vector<double>{_cellXSize * (fx+1), -_cellYSize * fy });
            Coordinate c3(_top + std::vector<double>{_cellXSize * (fx+1), -_cellYSize * (fy+1) });
            Coordinate c4(_top + std::vector<double>{_cellXSize * fx, -_cellYSize * (fy+1) });
            auto coords = std::make_unique<geos::geom::CoordinateSequence>();
            coords->add(c1);
            coords->add(c2);
            coords->add(c3);
            coords->add(c4);
            coords->add(c1);
            std::unique_ptr<geos::geom::Polygon> pol = _outfeatures->geomfactory()->createPolygon(
                _outfeatures->geomfactory()->createLinearRing(std::move(coords)));
            _outfeatures->newFeature(pol.release()); // the feature takes ownership
        }
    }
    _outfeatures->setAttributes(_attTable);

    QVariant value;
    value.setValue<IFeatureCoverage>(_outfeatures);
	logOperation(_outfeatures, _expression, {_csy});
    ctx->setOutput(symTable, value, _outfeatures->name(), itFEATURE,_outfeatures->resource());
    return true;
}

OperationImplementation *Gridding::create(quint64 metaid, const Ilwis::OperationExpression &expr)
{
    return new  Gridding(metaid, expr)   ;
}

quint64 Gridding::createMetadata()
{
    QString url = QString("ilwis://operations/gridding");
    Resource resource(QUrl(url), itSINGLEOPERATION);
    resource.addProperty("namespace","ilwis");
    resource.addProperty("longname","gridding");
    resource.addProperty("syntax","gridding(coordinatesystem,top-coordinate,x-cell-size, y-cell-size, horizontal-cells, vertical-cells)");
    resource.addProperty("description",TR("generates a new featurecoverage(polygons) were the polygons form a rectangular grid"));
    resource.addProperty("inparameters","6");
    resource.addProperty("pin_1_type", itCOORDSYSTEM);
    resource.addProperty("pin_1_name", TR("coordinate-system"));
    resource.addProperty("pin_1_desc",TR("The coordinate system of the to be created polygon coverage"));
    resource.addProperty("pin_2_type", itCOORDINATE);
    resource.addProperty("pin_2_name", TR("top corner"));
    resource.addProperty("pin_2_desc",TR("The top corner of the polygonmap expressed in coordinates of the coordinate system"));
    resource.addProperty("pin_3_type", itDOUBLE);
    resource.addProperty("pin_3_name", TR("X cell size"));
    resource.addProperty("pin_3_desc",TR("Size in the x direction of a cell in the grid expressed in untis of the coordinate system"));
    resource.addProperty("pin_4_type", itDOUBLE);
    resource.addProperty("pin_4_name", TR("Y cell size"));
    resource.addProperty("pin_4_desc",TR("Size in the y direction of a cell in the grid expressed in untis of the coordinate system"));
    resource.addProperty("pin_5_type", itINTEGER);
    resource.addProperty("pin_5_name", TR("Horizontal cells"));
    resource.addProperty("pin_5_desc",TR("Number of cells in the x directions"));
    resource.addProperty("pin_6_type", itINTEGER);
    resource.addProperty("pin_6_name", TR("Vertical cells"));
    resource.addProperty("pin_6_desc",TR("Number of cells in the y directions"));
    resource.addProperty("outparameters",1);
    resource.addProperty("pout_1_type", itPOLYGON);
    resource.addProperty("pout_1_name", TR("output polygon coverage"));
    resource.addProperty("pout_1_desc",TR("output polygon coverage"));
    resource.addProperty("keyword","vector,features");

    resource.prepare();
    url += "=" + QString::number(resource.id());
    resource.setUrl(url);

    mastercatalog()->addItems({resource});
    return resource.id();
}

OperationImplementation::State Gridding::prepare(ExecutionContext *ctx, const SymbolTable &st)
{
    OperationImplementation::prepare(ctx,st);
    QString csyName =  _expression.parm(0).value();
    if (!_csy.prepare(csyName)) {
        ERROR2(ERR_COULD_NOT_LOAD_2,csyName,"" );
        return sPREPAREFAILED;
    }

    QString name = _expression.parm(1).value();
    QVariant var = st.getValue(name);
    _top = var.value<Coordinate>();
    if (!_top.isValid() || _top.is0()) { // not a variable: the text "coordinate(x,y)" or "x y" (e.g. from Python)
        std::vector<double> xy = OperationHelper::numbersFromText(name);
        if (xy.size() == 2 || xy.size() == 3)
            _top = Coordinate(xy[0], xy[1]);
    }
    if (!_top.isValid() || _top.is0()) {
        ERROR2(ERR_ILLEGAL_VALUE_2,"parameter value",name);
        return sPREPAREFAILED;
    }
    bool ok;
    _cellXSize = _expression.parm(2).value().toDouble(&ok);
    if ( !ok ) {
        ERROR2(ERR_ILLEGAL_VALUE_2,"parameter value","3");
        return sPREPAREFAILED;
    }

    _cellYSize = _expression.parm(3).value().toDouble(&ok);
    if ( !ok ) {
        ERROR2(ERR_ILLEGAL_VALUE_2,"parameter value","4");
        return sPREPAREFAILED;
    }

    _xsize = _expression.parm(4).value().toDouble(&ok);
    if ( !ok ) {
        ERROR2(ERR_ILLEGAL_VALUE_2,"parameter value","5");
        return sPREPAREFAILED;
    }

    _ysize = _expression.parm(5).value().toDouble(&ok);
    if ( !ok ) {
        ERROR2(ERR_ILLEGAL_VALUE_2,"parameter value","6");
        return sPREPAREFAILED;
    }
    QString outputName = _expression.parm(0,false).value();
     Resource resource = outputName != sUNDEF ? Resource(INTERNAL_CATALOG + "/" + outputName, itFLATTABLE) : Resource(itFLATTABLE);
    _attTable.prepare(resource);
    IDomain covdom;
    if (!covdom.prepare("count")){
        return sPREPAREFAILED;
    }
    _outfeatures.prepare();
    _outfeatures->coordinateSystem(_csy);
    // from the bottom-left to the top-right corner of the grid (it goes down from _top)
    Envelope env(_top + std::vector<double>{0, -_cellYSize * _ysize}, _top + std::vector<double>{_cellXSize * _xsize, 0});
    _outfeatures->envelope(env);
    return sPREPARED;
}
