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

#include <QFileInfo>
#include <QPluginLoader>
#include <QSize>
#include <QUrl>
#include "ilwistypes.h"
#include "issuelogger.h"
#include "kernel.h"
#include "module.h"
#include "connectorinterface.h"
#include "ilwis3connector.h"
#include "connectorfactory.h"
#include "ilwis3module.h"
#include "ilwisobjectfactory.h"
#include "ilwis3objectfactory.h"
#include "ellipsoidconnector.h"
#include "coordinatesystemconnector.h"
#include "georefconnector.h"
#include "coverageconnector.h"
#include "ilwisrastercoverageconnector.h"
#include "domainconnector.h"
#include "tableconnector.h"
#include "ilwis3projectionconnector.h"
#include "ilwiscontext.h"
#include "dataformat.h"
#include "ilwis3featureconnector.h"
#include "ilwis3representationconnector.h"


using namespace Ilwis;
using namespace Ilwis3;

QTWRAPPER_PLUGIN_INSTANCE(Ilwis::Ilwis3::Ilwis3Module, Ilwis::Module)

Ilwis3Module::Ilwis3Module() :
    Module("IlwisModule", "iv40","1.0")
{
}

QString Ilwis3Module::getInterfaceVersion() const
{
    return "iv40";

}

void Ilwis3Module::prepare()
{
    Ilwis3ObjectFactory *objfactory = new Ilwis3ObjectFactory();
    objfactory->prepare();
    kernel()->addFactory(objfactory );

    ConnectorFactory *factory = kernel()->factory<ConnectorFactory>("ilwis::ConnectorFactory");
    if (!factory)
        return ;
    factory->addCreator(itITEMDOMAIN | itNUMERICDOMAIN ,"ilwis3", Ilwis3::DomainConnector::create);
    factory->addCreator(itTABLE,"ilwis3",Ilwis3::TableConnector::create);
    factory->addCreator(itRASTER,"ilwis3", Ilwis3::RasterCoverageConnector::create);
    factory->addCreator(itGEOREF,"ilwis3", Ilwis3::GeorefConnector::create);
    factory->addCreator(itPROJECTION,"ilwis3", Ilwis3::ProjectionConnector::create);
    factory->addCreator(itELLIPSOID,"ilwis3",Ilwis3::EllipsoidConnector::create);
    factory->addCreator(itCOORDSYSTEM,"ilwis3",Ilwis3::CoordinateSystemConnector::create);
    factory->addCreator(itFEATURE,"ilwis3",Ilwis3::FeatureConnector::create);
    factory->addCreator(itREPRESENTATION,"ilwis3",Ilwis3::Ilwis3RepresentationConnector::create);

    factory->addCreator("map","ilwis3",Ilwis3::RasterCoverageConnector::create);
    factory->addCreator("georef","ilwis3",Ilwis3::GeorefConnector::create);
    factory->addCreator("georeference","ilwis3",Ilwis3::GeorefConnector::create);
    factory->addCreator("vectormap","ilwis3",Ilwis3::FeatureConnector::create);
    factory->addCreator("polygonmap","ilwis3",Ilwis3::FeatureConnector::create);
    factory->addCreator("linemap","ilwis3",Ilwis3::FeatureConnector::create);
    factory->addCreator("pointmap","ilwis3",Ilwis3::FeatureConnector::create);
    factory->addCreator("domain","ilwis3",Ilwis3::DomainConnector::create);
    factory->addCreator("coordsystem","ilwis3",Ilwis3::CoordinateSystemConnector::create);
    factory->addCreator("table","ilwis3",Ilwis3::TableConnector::create);
    factory->addCreator("representation","ilwis3",Ilwis3::Ilwis3RepresentationConnector::create);

    IlwisObject::addTypeFunction(Ilwis3Connector::ilwisType);

    QFileInfo ilw = context()->ilwisFolder();
    QString path = ilw.absoluteFilePath() + "/extensions/ilwis3connector/resources";
    DataFormat::setFormatInfo(path + "/ilwis3formats.config","ilwis3");

    kernel()->issues()->log("Loaded module Ilwis3 connector",IssueObject::itMessage);


}

QString Ilwis3Module::name() const
{
    return "Ilwis 3 connector plugin";
}

QString Ilwis3Module::version() const
{
    return "1.0";
}

