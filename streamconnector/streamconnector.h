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

#ifndef StreamConnector_H
#define StreamConnector_H

#include <QIODevice>
#include <QString>
#include <cstddef>
#include <map>
#include <memory>
#include <vector>
#include "ilwisobjectconnector.h"
#include "ilwistypes.h"


namespace Ilwis {
namespace Stream {

class VersionedSerializer;

class StreamConnector : public IlwisObjectConnector
{
public:
    StreamConnector(const Ilwis::Resource &resource, bool load=true,const IOOptions& options=IOOptions());
    ~StreamConnector() override;

    bool loadMetaData(IlwisObject* object, const IOOptions&) override;
    bool loadData(IlwisObject *data, const IOOptions &options) override;

    QString provider() const override;
    quint32 position() const;
    bool needFlush() const;
    void flush(bool last);
    bool isReadOnly() const override;
    bool isFileBased() const;
    bool dataIsLoaded() const override;
    QString format() const override;
    static ConnectorInterface *create(const Resource &resource, bool load, const IOOptions &options);


    qint64 beginDataSection(IlwisTypes type) const;
    void beginDataSection(IlwisTypes type, qint64 begin);
private:
    std::unique_ptr<VersionedSerializer> _versionedConnector;
    std::unique_ptr<QIODevice> _datasource;
    std::vector<std::byte> _bytes;
	std::map<IlwisTypes, qint64> _beginDataSection;

    bool store(IlwisObject *obj,const IOOptions& options = IOOptions()) override;
    bool openSource(bool reading);
    IlwisObject *create() const override;
};

}
}

#endif // StreamConnector_H
