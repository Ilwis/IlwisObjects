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

#ifndef ATTRIBUTETABLE_H
#define ATTRIBUTETABLE_H

#include <QString>
#include <QVariant>
#include <vector>
#include "kernel_global.h"
#include "ilwis.h"
#include "ilwistypes.h"
#include "ilwisdata.h"
#include "record.h"
#include "columndefinition.h"
#include "selectabletable.h"
#include "containerstatistics.h"

namespace Ilwis {

class FeatureCoverage;
typedef IlwisData<FeatureCoverage> IFeatureCoverage;

class KERNELSHARED_EXPORT AttributeTable : public SelectableTable
{
public:
    AttributeTable(FeatureCoverage *featureCoverage, int level);
    AttributeTable(const Resource& res);
    IlwisTypes ilwisType() const override;

    void record(quint32 rec, const std::vector<QVariant> &vars, quint32 offset=0) override;
    std::vector<QVariant> column(const QString& columnName) const;
    QVariant cell(const QString& columnName, quint32 rec, bool asRaw=true) const override;
    QVariant cell(const quint32 index, quint32 rec, bool asRaw=true) const override ;

    quint32 recordCount() const override;
    quint32 columnCount() const override;
    void recordCount(quint32 r) override;
    void insertRecord(quint32 lowerRec) override;

    bool createTable() override;
    bool addColumn(const QString &name, const IDomain &domain, const bool readonly=false) override;
    bool addColumn(const ColumnDefinition& def) override;
    bool addColumn(const QString &name, const QString& domainname,const bool readonly=false) override;
    bool deleteColumn(const QString &name) override;
    void columndefinition(const ColumnDefinition& coldef) override;
    ColumnDefinition columndefinition(const QString& columnName) const override;
    ColumnDefinition columndefinition(quint32 index) const override;
    ColumnDefinition& columndefinitionRef(quint32 index) override;
    ColumnDefinition &columndefinitionRef(const QString &columnName) override;
	void renameColumn(quint32 index, const QString&newName) override;
    quint32 columnIndex(const QString& columnName) const override;
    std::vector<QVariant> column(const QString& nme, quint32 start=0, quint32 stop=2e9) const override;
    std::vector<QVariant> column(quint32 index, quint32 start=0, quint32 stop=2e9) const override;
    void column(const QString& nme, const std::vector<QVariant>& vars, quint32 offset=0) override;
    void column(const quint32 columnIndex, const std::vector<QVariant>& vars, quint32 offset=0) override;

    void setCell(const QString& columnName, quint32 rec, const QVariant& var) override;
    void setCell(quint32 col, quint32 rec, const QVariant& var, bool noCheck = false) override;


    Record& recordRef(quint32 n) override;
    const Record& record(quint32 n) const override;

    ITable copyTable(const QString& name=sUNDEF) override ;
    void featureCoverage(FeatureCoverage* f);


    void dataLoaded(bool yesno) override;
    bool isDataLoaded() const override;
    void initValuesColumn(const QString& ) override {}
	void clearTable(bool includeDefintion) override {}
	void recalcRanges() override {};
    NumericStatistics statistics(const QString& columnName, int mode= NumericStatistics::pBASIC, int bins = 0) override;

    bool canUse(const IlwisObject *obj, bool strict=false) const override ;
    bool isCompatibleWith(const IlwisObject *obj, bool strict) const override;
private:
    Record _dummy;
    Record& newRecord() override { return _dummy ;}
    void removeRecord(quint32 rec) override{}


    IFeatureCoverage _features;
    quint32 _level = 0;
};

typedef IlwisData<AttributeTable> IAttributeTable;
}

#endif // ATTRIBUTETABLE_H
