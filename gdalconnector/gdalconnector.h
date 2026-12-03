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

#ifndef GDALCONNECTOR_H
#define GDALCONNECTOR_H


#include <QString>
#include <QUrl>
#include <map>
#include "ilwistypes.h"
#include "iooptions.h"
#include "resource.h"
#include "ilwisobjectconnector.h"   // IlwisObjectConnector (base class)
#include "gdalproxy.h"              // GdalHandle, GDAL types
#include "gdalconnector_global.h"

namespace Ilwis {
class DataFormat;
}

namespace Ilwis{
namespace Gdal {

class GDALCONNECTORSHARED_EXPORT GdalConnector : public IlwisObjectConnector
{
public:
    GdalConnector(const Ilwis::Resource &resource, bool load=true,const IOOptions& options=IOOptions());
    ~GdalConnector() override;
    static IlwisTypes ilwisType(const QString &name);

    bool loadMetaData(IlwisObject* data,const IOOptions&) override;

    QString provider() const override;
    void format(const QString& n, const IOOptions& op=IOOptions()) override;
    QString format() const override;
    OGRLayerH getLayerHandle() const;
    bool isReadOnly() const override;
protected:
    static GDALDataType ilwisType2GdalType(IlwisTypes tp) ;
    static OGRFieldType ilwisType2GdalFieldType(IlwisTypes tp);
    QString constructOutputName(GDALDriverH hdriver) const;
    void getTypes(const std::multimap<QString, DataFormat>& formats, IlwisTypes & tp, IlwisTypes & extendedType) const;
	bool getHandle(IlwisObject *data);
    QUrl _fileUrl;
    QString _internalPath;
    QString _gdalShortName;
    bool _readOnly = true;
    GdalHandle* _handle = 0;
	QString _prefix;
    QString _code;
};
}
}

#endif // GDALCONNECTOR_H
