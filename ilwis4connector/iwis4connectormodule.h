#pragma once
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



#ifndef IWIS4CONNECTORMODULE_H
#define IWIS4CONNECTORMODULE_H

#include <QString>
#include "ilwistypes.h"
#include "module.h"

namespace Ilwis {
namespace Ilwis4C {

// Exported to the plugin loader with QTWRAPPER_PLUGIN_INSTANCE in iwis4connectormodule.cpp.
class Ilwis4ConnectorModule  : public Module{
public:
    Ilwis4ConnectorModule();

    QString getInterfaceVersion() const;
    QString name() const;
    QString version() const;
    void prepare() override;
	IlwisTypes ilwisType(const QString &name);
};
}
}

#endif // IWIS4CONNECTORMODULE_H


