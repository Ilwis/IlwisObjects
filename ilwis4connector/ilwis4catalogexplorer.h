
#ifndef ILWIS4CATALOGEXPLORER_H
#define ILWIS4CATALOGEXPLORER_H

#include <QFileInfo>
#include <QString>
#include <QUrl>
#include <vector>
#include "catalogexplorer.h"
#include "catalog/resource.h"
#include "iooptions.h"
#include "ilwistypes.h"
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



namespace Ilwis {
class IlwisObject;
	namespace Ilwis4C {
		class Ilwis4CatalogExplorer : public CatalogExplorer
		{
		public:
			Ilwis4CatalogExplorer(const Ilwis::Resource &resource, const IOOptions& options = IOOptions());

			std::vector<Resource> loadItems(const Ilwis::IOOptions &options = IOOptions()) override;
			bool canUse(const Resource& resource) const override;
			QString provider() const override;

			static Ilwis::CatalogExplorer *create(const Ilwis::Resource &resource, const Ilwis::IOOptions &options);

		private:
			QFileInfo toLocalFile(const QUrl &datasource) const override { return QFileInfo(); }
			std::vector<Resource> createResources(const QUrl& url) const;


			NEW_CATALOGEXPLORER(Ilwis4CatalogExplorer);
			IlwisObject *createType(IlwisTypes tp);
		};
	}
}

#endif // ILWIS4CATALOGEXPLORER_H
