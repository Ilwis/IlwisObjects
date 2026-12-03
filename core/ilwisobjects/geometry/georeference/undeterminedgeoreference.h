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

#ifndef UNDETERMINEDGEOREFERENCE_H
#define UNDETERMINEDGEOREFERENCE_H

#include <QString>
#include "kernel_global.h"
#include "location.h"               // Pixeld
#include "ilwiscoordinate.h"        // Coordinate
#include "georefimplementation.h"   // GeoRefImplementation (base class)

namespace Ilwis {

class KERNELSHARED_EXPORT UndeterminedGeoReference : public GeoRefImplementation
{
public:
    UndeterminedGeoReference();

    Coordinate pixel2Coord(const Pixeld&pix) const override ;
    Pixeld coord2Pixel(const Coordinate& crd) const override;
    double pixelSize() const override;
    GeoRefImplementation *clone() override;

    static GeoRefImplementation *create();
    static QString typeName();
	QString grfType() const override;
	bool isValid() const override;
	
};
}

#endif // UNDETERMINEDGEOREFERENCE_H
