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

#ifndef CATALOGEXPLORERWORKER_H
#define CATALOGEXPLORERWORKER_H

#include <memory>

#include "kernel.h"
#include "ilwisdata.h"
#include "iooptions.h"
#include "catalog.h"
#include "mastercatalog.h"

namespace Ilwis {

class Catalog;
class CatalogExplorer;
class IOOptions;

using SPCatalogExplorer = std::shared_ptr<CatalogExplorer>;

}
class CatalogExplorerWorker : private Ilwis::Adjustments {

public:
    CatalogExplorerWorker(std::vector<std::pair<Ilwis::SPCatalogExplorer, Ilwis::IOOptions>> explorers) : _explorers(explorers){}

    void process();


    void finished();
    void updateContainer();

private:
    std::vector<std::pair<Ilwis::SPCatalogExplorer, Ilwis::IOOptions>> _explorers;
};

#endif // CATALOGEXPLORERWORKER_H
