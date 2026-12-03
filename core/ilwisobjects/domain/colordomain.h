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

#ifndef COLORDOMAIN_H
#define COLORDOMAIN_H

#include <QSharedPointer>
#include <QVariant>
#include "kernel_global.h"
#include "ilwistypes.h"     // IlwisTypes
#include "range.h"          // Range
#include "domain.h"         // Domain (base class), IDomain, Containement

namespace Ilwis {
class KERNELSHARED_EXPORT ColorDomain : public Domain
{
public:
    ColorDomain();
    ColorDomain( const Resource& resource);
    IlwisTypes valueType() const override;
    IlwisTypes ilwisType() const override;
    QVariant impliedValue(const QVariant& value) const override    ;
    Containement contains(const QVariant& value) const override;
    bool isCompatibleWith(const Ilwis::IlwisObject *dom, bool strict=false) const override;
    void range(Range *colorrange) override;
    bool isOrdered() const override;
    void setParent(const IDomain& dm) override;

    IlwisObject *clone() override;
protected:
    QSharedPointer<Range> getRange() const override;

private:

    QSharedPointer<Range> _range;
    void copyTo(IlwisObject *obj);
};

using IColorDomain = IlwisData<ColorDomain>;
}

#endif // COLORDOMAIN_H
