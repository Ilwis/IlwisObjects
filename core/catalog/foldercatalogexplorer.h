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

#ifndef FolderCatalogExplorer_H
#define FolderCatalogExplorer_H

#include <QFileInfo>
#include <QString>
#include <QStringList>
#include <QUrl>
#include <vector>
#include "kernel_global.h"
#include "iooptions.h"
#include "resource.h"
#include "catalogexplorer.h"     // CatalogExplorer (base class)
#include "catalogconnector.h"    // CatalogConnector::foFULLPATHS (default argument)

namespace Ilwis {
class KERNELSHARED_EXPORT FolderCatalogExplorer : public CatalogExplorer
{
public:
    static CatalogExplorer *create(const Resource &resource, bool load,const IOOptions& options=IOOptions());
    QFileInfo toLocalFile(const QUrl &datasource) const override;
    static  std::vector<QUrl> loadFolders(const Ilwis::Resource &source, const QStringList &namefilter, int options) ;

protected:
    FolderCatalogExplorer(const Resource &resource, bool load=true,const IOOptions& options=IOOptions());

    bool canUse(const Resource &resource) const override;
    QString provider() const override;
    std::vector<Resource> loadItems(const IOOptions& options=IOOptions()) override;

    std::vector<QUrl> sources(const QStringList &filters, int options =CatalogConnector::foFULLPATHS) const;

private:

};
}

#endif // FolderCatalogExplorer_H
