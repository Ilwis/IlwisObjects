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

#ifndef DOWNLOADMANAGER_H
#define DOWNLOADMANAGER_H

#include <cstddef>
#include <memory>
#include <vector>
#include "catalog/resource.h"
#include "iooptions.h"
#include "connectorinterface.h"
#include "rawconverter.h"
#include "versionedserializer.h"

namespace Ilwis {

class IlwisObject;
class IOOptions;

namespace Stream {

class VersionedSerializer;


// Remote (http) streaming of ilwis objects. The network requests were already disabled
// (commented out) under Qt; without Qt networking the class only keeps the parsing of a
// downloaded byte stream (_bytes), which nothing fills at the moment.
class DownloadManager
{
public:
    DownloadManager(const Ilwis::Resource &resource);
    bool loadMetaData(IlwisObject *object, const IOOptions &options);
    bool loadData(IlwisObject *object, const IOOptions &options);
    std::vector<Resource> loadItems();

private:
    void readReadyRaster();
    void finishedMetadata();
    void finishedData();
    void finishedDataExplorer();

    Resource _resource;
    std::unique_ptr<VersionedSerializer> _versionedConnector;
    std::vector<std::byte> _bytes;
    std::vector<Resource> _items;
    IlwisObject *_object = nullptr;

    //raster only
    quint32 _blockSizeBytes =0;
    quint32 _currentBlock=0;
    bool _initialRasterData = true;
    RawConverter _converter;

    void copyData(bool lastBlock=false);
};
}
}

#endif // DOWNLOADMANAGER_H
