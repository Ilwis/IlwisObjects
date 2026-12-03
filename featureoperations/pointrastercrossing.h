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

#ifndef POINTRASTERCROSSING_H
#define POINTRASTERCROSSING_H

#include <QString>
#include <QVariant>
#include "ilwisdata.h"
#include "operation.h"

namespace Ilwis {
class RasterCoverage;
typedef IlwisData<RasterCoverage> IRasterCoverage;
class FeatureCoverage;
typedef IlwisData<FeatureCoverage> IFeatureCoverage;
class Table;
typedef IlwisData<Table> ITable;

namespace FeatureOperations {


class PointRasterCrossing : public OperationImplementation
{
public:
    PointRasterCrossing();
    PointRasterCrossing(quint64 metaid, const Ilwis::OperationExpression &expr);

    bool execute(ExecutionContext *ctx, SymbolTable& symTable) override;
    static OperationImplementation * create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    State prepare(ExecutionContext *ctx, const SymbolTable& sym) override;

private:
    IRasterCoverage _inputRaster;
    IFeatureCoverage _inputFeatures;
    IFeatureCoverage _outputFeatures;
    bool _doCoordTransform;
    quint32 _startColumn;
    QString _prefix;

    NEW_OPERATION(PointRasterCrossing);
    QString columnName(const QVariant &trackIndexValue);
    void addAttributes(const ITable &inputTable);
};
}
}

#endif // POINTRASTERCROSSING_H
