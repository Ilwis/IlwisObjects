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

#ifndef STREAMTABLEDATAINTERFACEV1_H
#define STREAMTABLEDATAINTERFACEV1_H

#include <QJsonObject>
#include <QJsonValue>
#include <QString>
#include "connectorinterface.h"
#include "ilwisdata.h"
#include "ilwis4connector.h"
#include "catalog/resource.h"
#include "iooptions.h"
#include "ilwisobject.h"

namespace Ilwis {
class Domain;
using IDomain = IlwisData<Domain>;
class Range;
	namespace Ilwis4C {

		class Ilwis4DomainConnector : public Ilwis4Connector
		{
		public:
			Ilwis4DomainConnector(const Ilwis::Resource &resource, bool load, const IOOptions& options = IOOptions());

			bool store(IlwisObject *obj, const IOOptions& options = IOOptions()) override;
			bool loadMetaData(IlwisObject*obj, const IOOptions & options) override;
			static ConnectorInterface *create(const Ilwis::Resource &resource, bool load, const IOOptions& options = IOOptions());
			bool loadData(IlwisObject *, const IOOptions &options = IOOptions()) override;
			bool storeData(IlwisObject *obj, const IOOptions &options) override;
			static bool store(IlwisObject *obj, const IOOptions& options, QJsonObject& jroot);
			static IDomain createDomain(const IOOptions& options, const QJsonObject& jdomain);
			static bool loadMetaData(IlwisObject* object, const IOOptions& options, const QJsonValue& jvalue);
			static Range *getRange(const QString& rangedef);
		};
	}
}

#endif // STREAMTABLEDATAINTERFACEV1_H

