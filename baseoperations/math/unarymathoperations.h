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

#ifndef UnaryMathRasterAndNumberOPERATIONS_H
#define UnaryMathRasterAndNumberOPERATIONS_H

#include "numericrange.h"
#include "unarymathrasterandnumber.h"
#include "unarymathtable.h"


namespace Ilwis::BaseOperations{
class SineCoverage : public UnaryMathRasterAndNumber
{
public:
    SineCoverage() = default;
    SineCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SineCoverage);
};

class CosineCoverage : public UnaryMathRasterAndNumber
{
public:
    CosineCoverage() = default;
    CosineCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(CosineCoverage);
};

class TangentCoverage : public UnaryMathRasterAndNumber
{
public:
    TangentCoverage() = default;
    TangentCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(TangentCoverage);
};

class ArcsineCoverage : public UnaryMathRasterAndNumber
{
public:
    ArcsineCoverage() = default;
    ArcsineCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(ArcsineCoverage);
};

class ArccosineCoverage : public UnaryMathRasterAndNumber
{
public:
    ArccosineCoverage() = default;
    ArccosineCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();


    NEW_OPERATION(ArccosineCoverage);
};

class ArcTangentCoverage : public UnaryMathRasterAndNumber
{
public:
    ArcTangentCoverage() = default;
    ArcTangentCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(ArcTangentCoverage);
};

class Log10Coverage : public UnaryMathRasterAndNumber
{
public:
    Log10Coverage() = default;
    Log10Coverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(Log10Coverage);
};

class SqrtCoverage : public UnaryMathRasterAndNumber
{
public:
    SqrtCoverage() = default;
    SqrtCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SqrtCoverage);
};

class NaturalLogarithmCoverage : public UnaryMathRasterAndNumber
{
public:
    NaturalLogarithmCoverage() = default;
    NaturalLogarithmCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(NaturalLogarithmCoverage);
};

class EulerExpCoverage : public UnaryMathRasterAndNumber
{
public:
    EulerExpCoverage() = default;
    EulerExpCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(EulerExpCoverage);
};

class AbsCoverage : public UnaryMathRasterAndNumber
{
public:
    AbsCoverage() = default;
    AbsCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(AbsCoverage);
};

class CeilCoverage : public UnaryMathRasterAndNumber
{
public:
    CeilCoverage() = default;
    CeilCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();
    NumericRange *constructRangeFrom(const SPNumericRange &range) override;

    NEW_OPERATION(CeilCoverage);
};

class FloorCoverage : public UnaryMathRasterAndNumber
{
public:
    FloorCoverage() = default;
    FloorCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(FloorCoverage);
    NumericRange *constructRangeFrom(const SPNumericRange &range) override;
};

class SignCoverage : public UnaryMathRasterAndNumber
{
public:
    SignCoverage() = default;
    SignCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SignCoverage);
};

class CosineHCoverage : public UnaryMathRasterAndNumber
{
public:
    CosineHCoverage() = default;
    CosineHCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(CosineHCoverage);
};

class SineHCoverage : public UnaryMathRasterAndNumber
{
public:
    SineHCoverage() = default;
    SineHCoverage(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SineHCoverage);
};

class SineTable : public UnaryMathTable
{
public:
    SineTable() = default;
    SineTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SineTable);
};

class CosineTable : public UnaryMathTable
{
public:
    CosineTable() = default;
    CosineTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(CosineTable);
};

class TangentTable : public UnaryMathTable
{
public:
    TangentTable() = default;
    TangentTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(TangentTable);
};

class ArcsineTable : public UnaryMathTable
{
public:
    ArcsineTable() = default;
    ArcsineTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(ArcsineTable);
};

class ArccosineTable : public UnaryMathTable
{
public:
    ArccosineTable() = default;
    ArccosineTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();


    NEW_OPERATION(ArccosineTable);
};

class ArcTangentTable : public UnaryMathTable
{
public:
    ArcTangentTable() = default;
    ArcTangentTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(ArcTangentTable);
};

class Log10Table : public UnaryMathTable
{
public:
    Log10Table() = default;
    Log10Table(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(Log10Table);
};

class SqrtTable : public UnaryMathTable
{
public:
    SqrtTable() = default;
    SqrtTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SqrtTable);
};

class NaturalLogarithmTable : public UnaryMathTable
{
public:
    NaturalLogarithmTable() = default;
    NaturalLogarithmTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(NaturalLogarithmTable);
};

class EulerExpTable : public UnaryMathTable
{
public:
    EulerExpTable() = default;
    EulerExpTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(EulerExpTable);
};

class AbsTable : public UnaryMathTable
{
public:
    AbsTable() = default;
    AbsTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(AbsTable);
};

class CeilTable : public UnaryMathTable
{
public:
    CeilTable() = default;
    CeilTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(CeilTable);
};

class FloorTable : public UnaryMathTable
{
public:
    FloorTable() = default;
    FloorTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(FloorTable);
};

class SignTable : public UnaryMathTable
{
public:
    SignTable() = default;
    SignTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SignTable);
};

class CosineHTable : public UnaryMathTable
{
public:
    CosineHTable() = default;
    CosineHTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(CosineHTable);
};

class SineHTable : public UnaryMathTable
{
public:
    SineHTable() = default;
    SineHTable(quint64 metaid, const Ilwis::OperationExpression &expr);
    static Ilwis::OperationImplementation *create(quint64 metaid,const Ilwis::OperationExpression& expr);
    static quint64 createMetadata();

    NEW_OPERATION(SineHTable);
};
}


#endif // UnaryMathTableOPERATIONS_H
