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

#ifndef ABSTRACTFACTORY_H
#define ABSTRACTFACTORY_H

#include <QString>
#include <memory>
#include "kernel_global.h"
#include "factory.h"

namespace Ilwis {

class Resource;
class CatalogConnector;
using UPCatalogConnector = std::unique_ptr<Ilwis::CatalogConnector>;

/*!
 * \brief The AbstractFactory class implements some of the more general methods that are in de FactoryInterface
 */
class KERNELSHARED_EXPORT AbstractFactory : public FactoryInterface
{
public:
    /*!
     returns an optional description of the functionality of the factory
     * \return
     */
    QString description() const override;
    /*!
    return the type of the factory. The combination, type+subtype (\se AbstractFactory::key) is used to locate factories in the master-factory
     * \return
     */
    QString type() const override;
    /*!
     while the type describes the general type, the subtype usualy points to the plug-in were it can be located. E.g. there is an IlwisObjectFactory in
     both the Ilwis3 connector plugin as in the Gdal connector plugin. The subtype "ilwis3" and "gdal" discriminates between them
     * \return the subtype of the factory
     */
    QString subtype() const override;
    /*!
     The combination of subtype and type in the format <subtype>::<type>, e.g. ilwis3::ilwisobjectfactory. Keys are always in lower case.
     * \return a string with the unique key for this factory
     */
    QString key() const override;
    /*!
    initialization of the factory. The method is optional as not all factories need it.
     * \return true if succesfull. Any errors can be found on the issuelog
     */
    bool prepare() override ;
    /*!
     checks if a resource can be used by this factory. The method is optional as not all factories do need it.
     * \param resource
     * \return
     */
    bool canUse(const Resource &resource) const override;
protected:
    AbstractFactory(const QString& ty, const QString& sub, const QString& desc="");
private:

    QString _type;
    QString _subtype;
    QString _description;

};
}

using CheckUsage = bool (* )(const Ilwis::Resource&,const Ilwis::UPCatalogConnector &);

#endif // ABSTRACTFACTORY_H
