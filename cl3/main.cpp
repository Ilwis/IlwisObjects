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

#include <QString>
#include <exception>
#include <iostream>
#include <string>
#include "kernel.h"
#include "symboltable.h"
#include "commandhandler.h"
#include "ilwiscontext.h"
#include "catalog.h"
#include "errorobject.h"
#include "rastercoverage.h"
#include "featurecoverage.h"
#include "featureiterator.h"
#include "feature.h"
int main()
{
    try{
        // No QCoreApplication: the QtWrapper needs no application object (the ILWIS folder comes
        // from qtwrapper::applicationDirPath()).

        //bool scriptStatementAtBegin = false;

        QString expr = "mapcalc(\"@1+@2\", \"small9_6.mpr\", \"small9_6.mpr\")";

      //  if (!scriptStatementAtBegin)
      //      expr = "script " + expr;


        std::string err = Ilwis::initIlwis(Ilwis::rmCOMMANDLINE | Ilwis::rmNOUI);
        Ilwis::ICatalog catalog("file:///D:/temp/ilwis3data");
        Ilwis::context()->setWorkingCatalog(catalog);

        auto kk = catalog->itemCount();
        Ilwis::IRasterCoverage raster("file:///d:/temp/ilwis3data/small9_6.mpr");
        auto sz = raster->size();
        auto p = raster->pix2value(Ilwis::Pixel(1,1,0));

        Ilwis::IFeatureCoverage ft("file:///d:/temp/ilwis3data/Landuse.mpa");
        auto k = ft->featureCount();
        Ilwis::FeatureIterator iter(ft);
        auto ft1 = *iter;
        ++iter;
        ft1 = *iter;

        Ilwis::IFeatureCoverage ft2("file:///d:/temp/ilwis3data/contour.shp");
        k = ft2->featureCount();
        Ilwis::FeatureIterator iter2(ft2);
        auto fi1 = *iter;


        Ilwis::ExecutionContext ctx;
        Ilwis::SymbolTable syms;
        Ilwis::commandhandler()->execute(expr, &ctx, syms);

        std::cerr << sz.toString().toStdString();
        std::cerr << p;
        std::cerr << k;

        Ilwis::exitIlwis();
        return 0;

    } catch(const Ilwis::ErrorObject& err){
        std::cerr << err.message().toStdString();

    }
    catch(std::exception& ex){
        std::cerr << ex.what();
    }
    catch(...){
        std::cerr << "unknown error";
    }
    return 1;
}
