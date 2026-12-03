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

#ifndef TABLESELECTOR_H
#define TABLESELECTOR_H

#include <QString>
#include <QVariant>
#include <vector>
#include "kernel_global.h"

namespace Ilwis {
class Table;
class ColumnDefinition;
class LogicalExpressionPart;

class TableSelector
{
    friend class SelectableTable;

    TableSelector();
    static std::vector<quint32> select(const Table *tbl, const QString &conditions) ;
    // val1 the cell, val2 the condition's value (a julian day for a time column)
    static void numericCase(const LogicalExpressionPart &part, double val1, double val2, std::vector<bool>::iterator &iter);
    static void stringCase(const LogicalExpressionPart &part, const Ilwis::ColumnDefinition &coldef,
                           const QVariant &val1, std::vector<bool>::iterator &iter);
};
}

#endif // TABLESELECTOR_H
