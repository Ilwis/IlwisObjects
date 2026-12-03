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
#include <vector>
#include "kernelmessages.h"   // ERROR0, ERROR2, TR, ERR_NOT_COMPATIBLE2
#include "ilwistypes.h"       // itPOINT, itLINE, itPOLYGON
#include "csytransform.h"     // CsyTransform, ICoordinateSystem
#include "geos/geom/Geometry.h"
#include "geos/geom/CoordinateSequence.h"
#include "geos/geom/LineString.h"
#include "geos/geom/Polygon.h"
#include "geos/io/WKTReader.h"
#include "geos/io/WKTWriter.h"
#include "geos/io/ParseException.h"
#include "geos/geom/util/GeometryTransformer.h"
#include "geometryhelper.h"


using namespace Ilwis;

namespace {

// Copies every coordinate sequence of a geometry to an XYZ one (z is NaN where there was none).
class XYZTransformer : public geos::geom::util::GeometryTransformer
{
protected:
    geos::geom::CoordinateSequence::Ptr transformCoordinates(const geos::geom::CoordinateSequence *coords,
                                                             const geos::geom::Geometry *) override
    {
        auto xyz = std::make_unique<geos::geom::CoordinateSequence>(coords->size(), true, false);
        geos::geom::Coordinate crd;
        for (std::size_t i = 0; i < coords->size(); ++i) {
            coords->getAt(i, crd);  // z NaN for XY, M dropped for XYM
            xyz->setAt(crd, i);
        }
        return xyz;
    }
};

} // namespace

QString GeometryHelper::toWKT(const geos::geom::Geometry* geom){
    geos::io::WKTWriter writer;
    // Geometries are XYZ (toXYZ()); leave out a Z that is NaN everywhere, as GEOS 3.4 wrote 2D WKT.
    writer.setRemoveEmptyDimensions(true);
    return QString::fromStdString(writer.write(geom));
}

geos::geom::Geometry* GeometryHelper::toXYZ(geos::geom::Geometry* geom){
    if (geom == nullptr || geom->hasZ() || geom->isEmpty())
        return geom;
    XYZTransformer toXyz;
    geos::geom::Geometry *xyz = toXyz.transform(geom).release();
    xyz->setUserData(geom->getUserData());
    delete geom;
    return xyz;
}

geos::geom::Geometry* GeometryHelper::fromWKT(const QString& wkt, const ICoordinateSystem& csy) {
    try{
        geos::io::WKTReader reader;
        geos::geom::Geometry* geom = toXYZ(reader.read(wkt.toStdString()).release()); // the caller owns it
        if (geom){
            if ( csy.isValid()){
                GeometryHelper::setCoordinateSystem(geom, csy.ptr());
            }else
               GeometryHelper::setCoordinateSystem(geom,nullptr);

            return geom;
        }
        ERROR2(ERR_NOT_COMPATIBLE2, "WKT", TR("this wkt parser"));
        return nullptr;
    } catch (const geos::io::ParseException& ex){
        ERROR0(ex.what());
        return nullptr;
    }
}

IlwisTypes GeometryHelper::geometryType(const geos::geom::Geometry *geom){
    if ( geom == nullptr)
        return itUNKNOWN;

    switch ( geom->getGeometryTypeId()){
    case geos::geom::GEOS_POINT:
    case geos::geom::GEOS_MULTIPOINT:
        return itPOINT;
    case geos::geom::GEOS_LINESTRING:
    case geos::geom::GEOS_MULTILINESTRING:
        return itLINE;
    case geos::geom::GEOS_POLYGON:
    case geos::geom::GEOS_MULTIPOLYGON:
	case geos::geom::GEOS_LINEARRING:		    
        return itPOLYGON;
    case geos::geom::GEOS_GEOMETRYCOLLECTION:
        return itPOLYGON|itLINE|itPOINT;
    default:
        return  itUNKNOWN;
    }
}

void GeometryHelper::transform(geos::geom::Geometry *geom, const ICoordinateSystem& source, const ICoordinateSystem& target){
    CsyTransform trans(source, target);
    geom->apply_rw(&trans);
}

Ilwis::CoordinateSystem* GeometryHelper::getCoordinateSystem(geos::geom::Geometry *geom){
    if ( geom == nullptr)
        return nullptr;
    void *ptr = geom->getUserData();
    if (ptr == nullptr)
        return nullptr;
    return reinterpret_cast<Ilwis::CoordinateSystem *>(ptr);
}

void GeometryHelper::setCoordinateSystem(geos::geom::Geometry* geom, Ilwis::CoordinateSystem* csy){
    geom->setUserData(csy);
}

// The sequences are new copies, owned by the caller.
std::vector<geos::geom::CoordinateSequence *> GeometryHelper::geometry2coords(const geos::geom::Geometry *geom){
    std::vector<geos::geom::CoordinateSequence *> result;
    auto type = geom->getGeometryTypeId();
    if ( type == geos::geom::GEOS_LINESTRING || type == geos::geom::GEOS_LINEARRING || type == geos::geom::GEOS_POINT) {
        result.push_back(geom->getCoordinates().release());
    }else if ( type == geos::geom::GEOS_POLYGON){
        const geos::geom::Polygon *pol = dynamic_cast<const geos::geom::Polygon *>(geom);
        const geos::geom::LineString *exterior = pol->getExteriorRing();
        result.push_back(exterior->getCoordinates().release());

        for(std::size_t i=0; i < pol->getNumInteriorRing() ; ++i){
            const geos::geom::LineString *inner = pol->getInteriorRingN(i);
            result.push_back(inner->getCoordinates().release());
        }
    }else if ( type ==geos::geom::GEOS_MULTILINESTRING ||  type ==geos::geom::GEOS_MULTIPOINT ||  type ==geos::geom::GEOS_MULTIPOLYGON ) {
        int n = (int)geom->getNumGeometries();
        for(int i=0; i < n; ++i){
            std::vector<geos::geom::CoordinateSequence *> subgeoms = geometry2coords(geom->getGeometryN(i));
            for(int j=0; j < subgeoms.size(); ++j){
                result.push_back(subgeoms[j]);
            }
        }
    }

    return result;
}

