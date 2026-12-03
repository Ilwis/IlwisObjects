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

#ifndef AreaNumbering_H
#define AreaNumbering_H

#include <vector>
#include "ilwis3buf.h"
#include "ilwisdata.h"
#include "itemdomain.h"
#include "operation.h"

namespace Ilwis {
namespace RasterOperations {
class AreaNumbering : public OperationImplementation
{
public:
    AreaNumbering();
    AreaNumbering(quint64 metaid, const Ilwis::OperationExpression &expr);

    bool execute(ExecutionContext *ctx,SymbolTable& symTable) override;
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    Ilwis::OperationImplementation::State prepare(ExecutionContext *ctx, const SymbolTable &) override;

    static quint64 createMetadata();


private:
    const long iUNDEF = -2147483647; // Take care! Local override, to make Ilwis3 code work as-is.
    IIlwisObject _inputObj;
    IIlwisObject _outputObj;
    IIndexedIdDomain _arnDomain;
    bool _f8Connected;
    bool _fUseForPolFromRas;
    long iAreaNumber(double rValue, long& iArnv, long iLastColPlus1, long iCount);
    std::vector<long> ArnToBeReplacedWith;
    std::vector<double> ArnRealAtt;
    Ilwis3::LongBufExt  iCurrLine;
    Ilwis3::RealBufExt  rCurrLine;
    Ilwis3::LongBufExt  iArnLine;
    Ilwis3::LongBufExt  iPrevLine;
    Ilwis3::RealBufExt  rPrevLine;
    Ilwis3::LongBufExt  iPrevArnLine;

    NEW_OPERATION(AreaNumbering);

};

}
}

#endif // AreaNumbering_H
