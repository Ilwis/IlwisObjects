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

#ifndef PLANARCTPGEOREFERENCE_H
#define PLANARCTPGEOREFERENCE_H

#include <QString>
#include <vector>
#include "kernel_global.h"
#include "location.h"               // Pixeld
#include "ilwiscoordinate.h"        // Coordinate
#include "eigen3/Eigen/Core"        // Eigen::Matrix2d, EIGEN_MAKE_ALIGNED_OPERATOR_NEW
#include "mathhelper.h"             // Coefficient
#include "ctpgeoreference.h"        // CTPGeoReference (base class)

namespace Ilwis{



class KERNELSHARED_EXPORT PlanarCTPGeoReference : public CTPGeoReference
{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    enum Transformation { tCONFORM, tAFFINE, tSECONDORDER, tFULLSECONDORDER,
                    tTHIRDORDER, tPROJECTIVE, tUNKNOWN } ;
    PlanarCTPGeoReference();
    PlanarCTPGeoReference(const Resource& resource);
    Coordinate pixel2Coord(const Pixeld &pix) const override;
    Pixeld coord2Pixel(const Coordinate& crd) const override;
    bool isValid() const override;
    bool isLinear() const override;
    double pixelSize() const override;
    int compute() override;
    void transformation(Transformation tr);
    Transformation transformation() const;
    GeoRefImplementation *clone() override;
    static QString typeName();
	QString grfType() const override;
    int minimumPointsNeeded() const override;
    double sigma() const;
    void sigma(double s);

    static GeoRefImplementation *create();
private:
    Eigen::Matrix2d _jacobian;
    double _sigma = rUNDEF;
    Transformation _transformation = tAFFINE;
    std::vector<Coefficient> _colrowCoef;
    std::vector<Coefficient> _xyCoef;
    Coefficient _avgCrd;
    Coefficient _avgPix;

    Coordinate crdInverseOfAffine(const Pixeld &pix) const;
    Coordinate crdInverseOfProjective(const Pixeld &pix) const;
    Coordinate crdInverseOfHigherOrder(const Pixeld &pix);
    void makeJacobianMatrix(const Coordinate &crdIn, Eigen::Matrix2d &rmJ);
    void copyTo(GeoRefImplementation *impl) override;


};
}

#endif // PLANARCTPGEOREFERENCE_H
