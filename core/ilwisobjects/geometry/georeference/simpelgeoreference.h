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

#ifndef SIMPELGEOREFERENCE_H
#define SIMPELGEOREFERENCE_H

#include <QString>
#include <vector>
#include "kernel_global.h"
#include "location.h"               // Pixeld
#include "ilwiscoordinate.h"        // Coordinate
#include "georefimplementation.h"   // GeoRefImplementation (base class), IGeoReference

namespace Ilwis {
class GeoRefImplementation;

class KERNELSHARED_EXPORT SimpelGeoReference : public GeoRefImplementation
{
public:
    SimpelGeoReference();
    SimpelGeoReference(const QString &type);
    static GeoRefImplementation * create();
    GeoRefImplementation *clone() override;
    Coordinate pixel2Coord(const Pixeld&) const override;
    Pixeld coord2Pixel(const Coordinate& crd) const override;
    double pixelSize() const override;
    bool isCompatible(const IGeoReference &georefOther) const override;
    bool isLinear() const override;

    std::vector<double> matrix() const;
    std::vector<double> support() const;
    static QString typeName();
	QString grfType() const override;
	bool isValid() const override;
protected:
    void copyTo(GeoRefImplementation *impl) override;
    void clear();
    double _a11,_a12,_a22,_a21,_b1,_b2;
    double _det;

};


}

#endif // SIMPELGEOREFERENCE_H
