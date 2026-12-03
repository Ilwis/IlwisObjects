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

#ifndef COORDINATESYSTEMVIALATLON_H
#define COORDINATESYSTEMVIALATLON_H

#include <QString>
#include <QVariant>             // Q_DECLARE_METATYPE
#include <memory>
#include "kernel_global.h"
#include "ilwistypes.h"         // IlwisTypes
#include "ilwiscoordinate.h"    // Coordinate, LatLon
#include "coordinatesystem.h"   // CoordinateSystem (base class), ICoordinateSystem, IlwisData, IOOptions

class Proj4Parameters;

namespace Ilwis {

class Ellipsoid;
class Projection;
class GeodeticDatum;


using IEllipsoid = IlwisData<Ellipsoid>;
using IProjection = IlwisData<Projection>;


class KERNELSHARED_EXPORT ConventionalCoordinateSystem : public CoordinateSystem
{
public:
    ConventionalCoordinateSystem();
    ConventionalCoordinateSystem(const Resource& resource);
    ~ConventionalCoordinateSystem() override;

    Coordinate coord2coord(const ICoordinateSystem &sourceCs, const Coordinate& crdSource) const override;
    LatLon coord2latlon(const Coordinate &crdSource) const override;
    Coordinate latlon2coord(const LatLon& ll) const override;
    const std::unique_ptr<Ilwis::GeodeticDatum> &datum() const;
    void setDatum(Ilwis::GeodeticDatum *datum);
    IEllipsoid ellipsoid() const;
    void setEllipsoid(const IEllipsoid& ell);
    void setProjection(const IProjection& proj);
    IProjection projection() const;
    bool isLatLon() const override;
    bool prepare(const QString& parms) override;
    bool prepare(const IOOptions& options=IOOptions()) override;
    IlwisTypes ilwisType() const override;
    bool isValid() const override;
    bool isEqual(const Ilwis::IlwisObject *obj) const override;
    bool isUnknown() const override;
    bool canConvertToLatLon() const override;
    bool canConvertToCoordinate() const override;
    QString toWKT(quint32 spaces=0) const override;
    QString toProj4() const;
    QString toEpsg() const override;
    QString unit() const;
    void unit(const QString &unit);
    bool isCompatibleWith(const IlwisObject *obj, bool strict=false) const override;
    IlwisObject *clone() override;
private:
    void copyTo(IlwisObject *obj);
    QString extractProjection(const Proj4Parameters & proj4) const;

    IEllipsoid _ellipsoid;
    IProjection _projection;
    std::unique_ptr<GeodeticDatum> _datum;
    QString _unit;
};

using IConventionalCoordinateSystem = IlwisData<ConventionalCoordinateSystem>;

}
Q_DECLARE_METATYPE(Ilwis::IConventionalCoordinateSystem);

#endif // COORDINATESYSTEMVIALATLON_H
