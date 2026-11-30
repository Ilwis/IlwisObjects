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

#ifndef MODULE_H
#define MODULE_H

#include <QMap>
#include <QString>
#include "kernel_global.h"

class QFileInfo;

namespace Ilwis {

/*!
  the baseclass for all plugins in Ilwis

 All plugins in Ilwis are derived from this class. A plugin exports its Module through
 QTWRAPPER_PLUGIN_INSTANCE(PluginModuleClass, Ilwis::Module) (see the wrapper's qpluginloader.h);
 the plugin loader casts what it returns back to Module*.

*/
class KERNELSHARED_EXPORT Module
{
public:
    Module(const QString& name, const QString& ivers, const QString& vers);
    // virtual: plugins derive from Module (QObject's destructor used to make it virtual)
    virtual ~Module();
    /*!
      This method identifies the interface version of the plug-in

     version and interface version are different concepts. A new version of a plug-in might have the same interface version
     but a different version number.

     \return QString version id
    */
    QString getInterfaceVersion() const;
    /*!
     *  returns the name of the module
     * \return name
     */
    QString name() const;
    /*!
     * returns the version of the module
     *
     * \return version
     */
    QString version() const;
    /*!
     *  returns name and version combined of the module
     *
     *  convenience function as the combination of these two is used to uniquely identify the module
     * \return
     */
    QString getNameAndVersion() const;
     /*!
     *  prepare does the first level initialization routine of the module
     *
     *overruled in deravatives. Usually operations, creation methods for factories and other global accessible functions are transferred here to the system context. It depends on the module
     */
    virtual void prepare();
    /*!
    *  prepare does the second level initialization routine of the module. The http server module is the basis for all http related plugins. It must be initialized before
    *  these modules do their initialization.
    *
    *overruled in deravatives but it seldom needed. So only use when it is needed else use the emopty default
    */
    virtual void finalizePreparation();
protected:

private:
    QString _moduleName;
    QString _interfaceVersion;
    QString _version;
};


class ModuleMap : public QMap<QString, Module *> {
public:
    ~ModuleMap();
    void addModules(const QString &path);
    void initModules();
private:

    void loadPlugin(const QFileInfo& file);
};
}






#endif // MODULE_H
