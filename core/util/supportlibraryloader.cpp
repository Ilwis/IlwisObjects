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

#include <QJsonDocument>
#include <QJsonArray>
#include <QJsonObject>
#include <QLibrary>
#include <QDir>
#include <QRegExp>
#include "kernel.h"
#include "errorobject.h"
#include "supportlibraryloader.h"
#include "oshelper.h"

using namespace Ilwis;

namespace {
// Whether core is a debug build (replaces QLibraryInfo::isDebugBuild(), which told whether Qt was
// one): then the debug variants ("dlibrary") of the support libraries are loaded.
#ifdef QT_DEBUG
const bool debugBuild = true;
#else
const bool debugBuild = false;
#endif
}

SupportLibraryLoader::SupportLibraryLoader(const QFileInfo &configPath) : _configLocation(configPath)
{
    if ( !configPath.exists())
        return;

    QString operatingSystem = OSHelper::operatingSystem();
    QString path = configPath.absoluteFilePath();
    QFile file;
    file.setFileName(path);
    if (file.open(QIODevice::ReadOnly)) {
        QString settings = file.readAll();
        QJsonDocument doc = QJsonDocument::fromJson(settings.toUtf8());
        if ( !doc.isNull()){
            QJsonObject obj = doc.object();
            QJsonValue osses = obj.value("OperatingSystem");
            if ( osses.isArray()){
                QJsonArray arrOsses = osses.toArray();
                for(auto jvalue : arrOsses) {
                    QJsonObject os = jvalue.toObject();
                    if ( os["name"].toString() == operatingSystem){
                        QJsonArray libraries = os["libraries"].toArray();
                        for(auto oslibsvalue : libraries){
                            QJsonObject osprops = oslibsvalue.toObject();
							if (osprops.contains("dlibrary") && debugBuild) {
                                _order[static_cast<quint32>(osprops["order"].toInt())] = osprops["dlibrary"].toString();
							}else
                                _order[static_cast<quint32>(osprops["order"].toInt())] = osprops["library"].toString();
                        }
                        return;

                    }
                }
            }
        }
    }
}
QString SupportLibraryLoader::order2name(quint32 order) const{
    auto iter = _order.find(order);
    if ( iter != _order.end())
        return iter->second;
    return sUNDEF;
}

bool SupportLibraryLoader::isValid() const
{
    return _order.size() > 0;
}

void SupportLibraryLoader::loadLibraries() const{
    std::map<quint32, QString> order;
    QString operatingSystem = OSHelper::operatingSystem();
    QLibrary lib;
    for(auto name : _order){
        if (operatingSystem == "windows") {
            QFileInfo file;
            if (QFileInfo(name.second).exists()) {
                file = QFileInfo(name.second);
            } else {
                QString p = _configLocation.absolutePath() + "/../" + name.second;
                file = QFileInfo(p);
            }
            QString path = file.absoluteFilePath();
            lib.setFileName(path);
        } else {
            lib.setFileName(name.second);
        }
        bool ok = lib.load();
        if (!ok) {
            QString path = _configLocation.absoluteFilePath();
            QStringList parts = path.split(QRegExp("\\\\|/"));
            QString modulen = parts.size() > 4 ? parts[parts.size() - 3] : "";
            kernel()->issues()->log(TR("Could not load library in module:") + modulen + ", name: " + name.second + ",error :" + lib.errorString());
            throw ErrorObject(TR("Could not load library in module:") + modulen + ", name: " + name.second + ",error :" + lib.errorString());
        }
    }
}
