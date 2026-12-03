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

#ifndef BASETABLE_H
#define BASETABLE_H

#include <QString>
#include <QVariant>
#include <vector>
#include "kernel_global.h"
#include "ilwistypes.h"
#include "iooptions.h"
#include "columndefinition.h"
#include "attributedefinition.h"
#include "selectabletable.h"

namespace Ilwis {

class KERNELSHARED_EXPORT BaseTable : public SelectableTable
{
public:
    /**
     * Constructs an empty BaseTable
     */
    BaseTable();

    /*!
     * The constructor for a BaseTable with a a Resource that is registered in the mastercatalog.<br>
     * This resource must have a name and an Id.<br>
     * Code and description are optional.
     *
     * \sa IlwisObject
     * \sa Resource
     * \param resource The resource to use
     */
    BaseTable(const Resource& resource);

    ~BaseTable() override;

    //@override
    quint32 recordCount() const override;

    //@override
    quint32 columnCount() const override;

    //@override
    void recordCount(quint32 r) override;

    //@override
    QString primaryKey() const override;

    //@override
    bool createTable() override ;

    //@override
    bool addColumn(const QString &columnname, const IDomain &domain, const bool readonly=false) override;

    //@override
    bool addColumn(const QString &columnname, const QString& domainname, const bool readonly=false) override;

    //@override
    bool addColumn(const ColumnDefinition& def) override;
    bool deleteColumn(const QString &name) override;

    //@override
    IlwisTypes ilwisType() const override;

    //@override
    ColumnDefinition columndefinition(const QString& columnname) const override;

    //@override
    ColumnDefinition columndefinition(quint32 columnindex) const override;

    //@override
    ColumnDefinition& columndefinitionRef(quint32 columnindex) override;
    ColumnDefinition &columndefinitionRef(const QString &columnname) override;
	void renameColumn(quint32 index, const QString&newName) override;


    //@override
    void columndefinition(const ColumnDefinition &coldef) override;

    //@override
    bool prepare(const IOOptions& options=IOOptions()) override;

    /*!
     * a BaseTable is valid if it has rows and columns
     * \return true when valid.
     */
    bool isValid() const override;

    /**
     * Merges this BaseTable with another BaseTable.
     * Requires the given object to be a BaseTable, and the object cannot be null or undefined ofcourse
     *
     * \sa TableMerger
     * @param obj the object this shouls merge with
     * @param options options for the merging, see TableMerger
     * @return true if the merging succeeded
     */
    bool merge(const IlwisObject *obj, int options=0) override;
    void dataLoaded(bool yesno) override;
    bool isDataLoaded() const override;
    void initValuesColumn(const QString& colname) override;
	void clearTable(bool includeDefintion) override;

protected:
     AttributeDefinition _attributeDefinition;

    virtual bool initLoad();
    virtual void adjustRange(int index);
    void copyTo(IlwisObject *obj);
    quint32 columnIndex(const QString& columnname) const override;
    void columnCount(int cnt);
    QVariant checkInput(const QVariant &inputVar, quint32 columnIndex);
    void initRecord(std::vector<QVariant>& values) const;
    void removeRecord(quint32 rec) override;
private:
    quint32 _rows = 0;
    quint32 _columns = 0;
    bool _dataloaded = false;
};
}


#endif // BASETABLE_H
