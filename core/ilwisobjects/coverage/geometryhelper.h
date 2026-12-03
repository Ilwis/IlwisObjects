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

#ifndef GEOMETRYHELPER_H
#define GEOMETRYHELPER_H

#include <QString>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
#include "kernel_global.h"
#include "ilwis.h"          // M_PI (rotate2d)
#include "ilwistypes.h"     // IlwisTypes

namespace geos {
namespace geom {
    class Geometry;
    class CoordinateSequence;
}
namespace io{
    class ParseException;
}
}

namespace Ilwis {

template<class T> class IlwisData;

class CoordinateSystem;
using ICoordinateSystem = IlwisData<CoordinateSystem>;

class KERNELSHARED_EXPORT GeometryHelper{
    public:
        static QString toWKT(const geos::geom::Geometry* geom);
        // The geometry is XYZ (see toXYZ()); the caller owns it.
        static geos::geom::Geometry* fromWKT(const QString &wkt, const Ilwis::ICoordinateSystem &csy);
        // Makes geom store its coordinates as XYZ (z NaN when it had none) and returns it, or a
        // new copy of it (geom is then deleted; its user data, the coordinate system, is kept).
        // Since GEOS 3.12 a CoordinateSequence keeps the dimension it was made with, and a 2D (XY)
        // one has no room for z: VertexIterator, which hands out geos::geom::Coordinate references
        // into the sequences, needs XYZ. An XYZM geometry and an empty one are returned as they are.
        static geos::geom::Geometry* toXYZ(geos::geom::Geometry* geom);

        static IlwisTypes geometryType(const geos::geom::Geometry* geom);

        static void transform(geos::geom::Geometry* geom, const ICoordinateSystem& source, const ICoordinateSystem& target);

        static Ilwis::CoordinateSystem* getCoordinateSystem(geos::geom::Geometry* geom);

        static void setCoordinateSystem(geos::geom::Geometry* geom, Ilwis::CoordinateSystem* csy);

        template<typename PointType> static std::vector<PointType> rotate2d(const PointType &center, const double angle, const std::vector<PointType>& inputPoints)
        {
            using CPoint = std::complex<double>;
            CPoint about(center.x, center.y);
            std::vector<PointType> outputPoints;
            for(auto p : inputPoints){
                if ( p.isValid()){
                    CPoint outPoint = (CPoint(p.x,p.y) - about) * exp(CPoint(0, angle * M_PI / 180.0)) + about;
                    outputPoints.push_back(PointType(outPoint.real(), outPoint.imag()));
                }else
                    outputPoints.push_back(PointType());
            }
            return outputPoints;
        }
        static std::vector<geos::geom::CoordinateSequence *> geometry2coords(const geos::geom::Geometry *geom);
};

using UPGeometry = std::unique_ptr<geos::geom::Geometry>;
}

#endif // GEOMETRYHELPER_H
