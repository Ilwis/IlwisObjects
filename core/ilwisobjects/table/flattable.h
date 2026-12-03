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

#ifndef FLATTABLE_H
#define FLATTABLE_H

#include <QString>
#include <QVariant>
#include <vector>
#include "kernel_global.h"
#include "ilwistypes.h"
#include "ilwisdata.h"
#include "record.h"
#include "containerstatistics.h"
#include "basetable.h"

namespace Ilwis {
class KERNELSHARED_EXPORT FlatTable : public BaseTable
{
public:
    /**
     * Constructs an empty FlatTable
     */
    FlatTable();

    /*!
     * The constructor for a FlatTable with a a Resource that is registered in the mastercatalog.<br>
     * This resource must have a name and an Id.<br>
     * Code and description are optional.
     *
     * \sa IlwisObject
     * \sa Resource
     * \param resource The resource to use
     */
    FlatTable(const Resource& resource);

    ~FlatTable() override;

    //@override
    bool createTable() override;

    Record& newRecord() override;
    void removeRecord(quint32 rec) override;
    void insertRecord(quint32 lowerRec) override;
    //@override
    Record &recordRef(quint32 n) override ;
    const Record &record(quint32 rec) const override;
    void recordCount(quint32 r) override;
    quint32 recordCount() const override;

    //@override
    void record(quint32, const std::vector<QVariant> &vars, quint32 offset=0) override;

    //@override
    std::vector<QVariant> column(const QString& nme, quint32 start=0, quint32 stop=2e9) const override;

    //@override
    std::vector<QVariant> column(quint32 index, quint32 start=0, quint32 stop=2e9) const override;

    //@override
    void column(const QString& nme, const std::vector<QVariant> &vars, quint32 offset=0) override;

    //@override
    void column(const quint32 index, const std::vector<QVariant>& vars, quint32 offset) override;

    //@override
    QVariant cell(const QString& col, quint32 rec, bool asRaw=true) const override;

    //@override
    QVariant cell(const quint32 index, quint32 rec, bool asRaw=true) const override;

    //@override
    void setCell(const QString& col, quint32 rec, const QVariant& var) override;

    //@override
    void setCell(quint32, quint32 rec, const QVariant& var, bool noCheck = false) override;

    //@override
    bool prepare(const IOOptions& options=IOOptions()) override;

    //@override
    bool isValid() const override;

    //@override
    bool addColumn(const QString &name, const IDomain& domain, const bool readonly=false) override;

    //@override
    bool addColumn(const ColumnDefinition& def) override;

    //@override
    bool addColumn(const QString &name, const QString& domainname,const bool readonly=false) override;
    bool deleteColumn(const QString &name) override;

    //@override
    IlwisTypes ilwisType() const override;

    //@override
    IlwisObject *clone() override ;

    bool canUse(const IlwisObject *obj, bool strict=false) const override ;

    ITable copyTable(const QString &nm) override ;
    bool merge(const IlwisObject *obj);
	void recalcRanges() override;
    NumericStatistics statistics(const QString& columnName, int mode= NumericStatistics::pBASIC, int bins = 0) override;
    bool isCompatibleWith(const IlwisObject *obj, bool strict) const override;
protected:
    bool isColumnIndexValid(quint32 index) const{
        bool ok =  index != iUNDEF ;
        if ( ok)
            return true;
        else
            return false;
    }
    void copyTo(IlwisObject *obj);
    std::vector< Record > _datagrid;

    bool initLoad() override;
};
using IFlatTable = IlwisData<FlatTable>;
}

Q_DECLARE_METATYPE(Ilwis::IFlatTable)

#endif // FLATTABLE_H
