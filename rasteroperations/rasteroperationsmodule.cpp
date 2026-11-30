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

#include <QPluginLoader>
#include "issuelogger.h"
#include "kernel.h"
#include "module.h"
#include "rasteroperationsmodule.h"
#include "commandhandler.h"
#include "operation.h"
#include "aggregateraster.h"
#include "rasterstrechoperation.h"

using namespace Ilwis;
using namespace RasterOperations;

QTWRAPPER_PLUGIN_INSTANCE(Ilwis::RasterOperationsModule, Ilwis::Module)

RasterOperationsModule::RasterOperationsModule() :
    Module("RasterOperations", "iv40","1.0")
{
}

QString RasterOperationsModule::getInterfaceVersion() const
{
    return "iv40";

}

void RasterOperationsModule::prepare()
{
   commandhandler()->addOperation(AggregateRaster::createMetadata(), AggregateRaster::create);
   commandhandler()->addOperation(LinearStretchOperation::createMetadata(), LinearStretchOperation::create);

  kernel()->issues()->log("Loaded raster operations module",IssueObject::itMessage);

}

QString RasterOperationsModule::name() const
{
    return "Raster Operations plugin";
}

QString RasterOperationsModule::version() const
{
    return "1.0";
}






