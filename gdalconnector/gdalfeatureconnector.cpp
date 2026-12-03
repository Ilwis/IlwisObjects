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

#include <QFile>
#include <QFileInfo>
#include <QString>
#include <QVariant>
#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>
#include "errmessages.h"
#include "iooptions.h"
#include "gdalconnector/coverageconnector.h"
#include "connectorinterface.h"
#include "ilwisobject.h"
#include "gdal/ogr_api.h"
#include "gdal/cpl_port.h"
#include "box.h"
#include "gdal/ogr_core.h"
#include "gdalconnector/gdalconnector.h"
#include "errorobject.h"
#include "ilwisinterfaces.h"
#include "geos/geom/Geometry.h"
#include "kernelmessages.h"
#include "ilwis.h"
#include "ilwistypes.h"
#include "juliantime.h"
#include "catalog/resource.h"
#include "domain.h"
#include "datadefinition.h"
#include "columndefinition.h"
#include "table.h"
#include "featurecoverage.h"
#include "feature.h"
#include "featureiterator.h"
#include "geos/geom/Coordinate.h"
#include "geos/geom/CoordinateSequence.h"
#include "geos/geom/GeometryFactory.h"
#include "geos/geom/LineString.h"
#include "geos/geom/LinearRing.h"
#include "geos/geom/MultiLineString.h"
#include "geos/geom/MultiPoint.h"
#include "geos/geom/MultiPolygon.h"
#include "geos/geom/GeometryCollection.h"
#include "geos/geom/Point.h"
#include "geos/geom/Polygon.h"
#include "gdalproxy.h"
#include "gdaltableloader.h"
#include "gdalfeatureconnector.h"

using namespace Ilwis;
using namespace Gdal;

GdalFeatureConnector::GdalFeatureConnector(const Resource &resource, bool load, const IOOptions &options) : CoverageConnector(resource,load, options){
}

ConnectorInterface* GdalFeatureConnector::create(const Resource &resource, bool load, const IOOptions &options) {
    return new GdalFeatureConnector(resource, load, options);
}

Ilwis::IlwisObject* GdalFeatureConnector::create() const{
    return new FeatureCoverage(this->_resource);
}

bool GdalFeatureConnector::loadMetaData(Ilwis::IlwisObject *data,const IOOptions& options){

    if(!CoverageConnector::loadMetaData(data, options))
        return false;

    FeatureCoverage *fcoverage = static_cast<FeatureCoverage *>(data);
    fcoverage->setFeatureCount(itFEATURE, iUNDEF, FeatureInfo::ALLFEATURES);

    OGRLayerH hLayer = getLayerHandle();

    if ( hLayer) {
        //feature types
        IlwisTypes type = GDALProxy::translateOGRType(gdal()->getLayerGeometry(hLayer));
        if (type == itUNKNOWN){
            WARN(QString("Unknown feature type of layer %1 from: %2").arg(0).arg(_fileUrl.toString()));
        }else{
            fcoverage->featureTypes(type);
        }

        //feature counts
        int temp = gdal()->getFeatureCount(hLayer, FALSE);//TRUE to FORCE databases to scan whole layer, FALSe can end up in -1 for unknown result
        if (temp == -1){
            WARN(QString("Couldn't determine feature count of layer %1 from meta data of %2").arg(0).arg(_fileUrl.toString()));
        }else{
            int featureCount = fcoverage->featureCount(type);
            featureCount += temp;
            fcoverage->setFeatureCount(type, featureCount,0); // subgeometries are not known at this level
        }
        //attribute table
        ITable attTable;
        Resource resource(_fileUrl, itTABLE);
        if(!attTable.prepare(resource,{"asflattable", true})) {//will load whole meta data of the table
            ERROR1(ERR_NO_INITIALIZED_1,resource.name());
            return false;
        }
        fcoverage->setAttributes(attTable);

        //layer envelopes/extents
        Envelope bbox;
        OGREnvelope envelope;//might sometimes be supported as 3D now only posssible from OGRGeometry
        OGRErr err = gdal()->getLayerExtent(hLayer, &envelope , FALSE);//TRUE to FORCE
        if (err != OGRERR_NONE){
            if (err == OGRERR_FAILURE){//on an empty layer or if simply too expensive(FORECE=FALSE) OGR_L_GetExtent may return OGRERR_FAILURE
                WARN(QString("Couldn't determine the extent of layer %1 from meta data of %2").arg(0).arg(_fileUrl.toString()));
            }else{
                ERROR0(QString("Couldn't load extent of layer %1 from %2: %3").arg(0).arg(_fileUrl.toString()).arg(gdal()->translateOGRERR(err)));
            }
        }else{
            bbox = Envelope(Coordinate(envelope.MinX,envelope.MinY),Coordinate(envelope.MaxX,envelope.MaxY));
        }
        fcoverage->envelope(bbox);
//        fcoverage->coordinateSystem()->envelope(bbox);
    }

    gdal()->closeFile(sourceRef().toLocalFile(), data->id());
	_handle = nullptr;

    return true;
}

bool GdalFeatureConnector::loadData(IlwisObject* data, const IOOptions &){

    if(!GdalConnector::loadMetaData(data, IOOptions()))
        return false;

    bool ok = true;
    FeatureCoverage *fcoverage = static_cast<FeatureCoverage *>(data);
    if ( fcoverage->isValid() ) {
        ITable attTable = fcoverage->attributeTable();
        if (!attTable.isValid()){
            ERROR2(ERR_NO_INITIALIZED_2,"attribute table",_fileUrl.toString());
            return false;
        }
        fcoverage->setFeatureCount(itFEATURE, iUNDEF, FeatureInfo::ALLFEATURES); // metadata already set it to correct number, creating new features will up the count agains; so reset to 0.

        OGRLayerH hLayer = getLayerHandle();
        if ( hLayer) {
            GdalTableLoader loader;
            attTable->dataLoaded(true); // new table, dont want any loading behaviour
            loader.setColumnCallbacks(attTable.ptr(), hLayer);
            std::vector<QVariant> record(attTable->columnCount());
            OGRFeatureH hFeature = nullptr;
            gdal()->resetReading(hLayer);
            //each FEATURE
            try {
                while( (hFeature = gdal()->getNextFeature(hLayer)) != nullptr){
                    loader.loadRecord(attTable.ptr(), hFeature, record);
                    geos::geom::Geometry * geometry = fillFeature(fcoverage, gdal()->getGeometryRef(hFeature));
                    if (geometry){
                        auto feature = fcoverage->newFeature(geometry, false);
                        feature->record(record);
                    }else{
                        ERROR1("GDAL error during load of binary data: no geometry detected for feature in %1", _fileUrl.toString());
                    }
                    gdal()->destroyFeature( hFeature );
                }
            } catch (FeatureCreationError& ) {
                gdal()->destroyFeature( hFeature );
                ok = false;
            }
        }
        //layer envelopes/extents
        Envelope bbox;
        OGREnvelope envelope;//might sometimes be supported as 3D now only posssible from OGRGeometry
        OGRErr err = gdal()->getLayerExtent(hLayer, &envelope , TRUE);//TRUE to FORCE
        if (err != OGRERR_NONE && fcoverage->featureCount() != 0){
            ERROR0(QString("Couldn't load extent of a layer from %1 after binary was loaded: %2").arg(_fileUrl.toString()).arg(gdal()->translateOGRERR(err)));
        }else{
            bbox = Envelope(Coordinate(envelope.MinX,envelope.MinY),Coordinate(envelope.MaxX,envelope.MaxY));
        }
        fcoverage->envelope(bbox);
    }
    gdal()->closeFile(sourceRef().toLocalFile(), data->id());
	_handle = nullptr;
    _binaryIsLoaded = ok;
    return ok;
}

geos::geom::Geometry* GdalFeatureConnector::fillFeature(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    if (geometry){
        OGRwkbGeometryType type = gdal()->getGeometryType(geometry);
        if (type == wkbPoint || type == wkbPoint25D){
            return fillPoint(fcoverage, geometry);
        }else if(type == wkbMultiPoint || type == wkbMultiPoint25D){
            return fillMultiPoint(fcoverage, geometry);
        }else if (type == wkbLineString || type == wkbLineString25D){
            return fillLine(fcoverage, geometry);
        }else if (type == wkbMultiLineString || type == wkbMultiLineString25D){
            return fillMultiLine(fcoverage, geometry);
        }else if (type == wkbPolygon || type == wkbPolygon25D){
            return fillPolygon(fcoverage, geometry);
        }else if (type == wkbMultiPolygon || type == wkbMultiPolygon25D){
            return fillMultiPolygon(fcoverage, geometry);
        }else{ // ( type == wkbGeometryCollection ){
            return fillGeometryCollection(fcoverage, geometry);
        }
    }else
        return nullptr;
}
namespace {
// The x and y of the points of an OGR geometry, as an XYZ sequence (z NaN), which is what
// core keeps (GeometryHelper::toXYZ).
std::unique_ptr<geos::geom::CoordinateSequence> readCoordinates(OGRGeometryH geometry, int count)
{
    auto coords = std::make_unique<geos::geom::CoordinateSequence>(count, true, false);
    for(int i = 0; i < count; ++i){
        double x,y,z;
        gdal()->getPoint(geometry, i,&x,&y,&z);
        coords->setAt(geos::geom::Coordinate(x,y), i);
    }
    return coords;
}
}

geos::geom::Geometry* GdalFeatureConnector::fillPoint(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    double x,y,z;
    gdal()->getPoint(geometry, 0,&x,&y,&z);
    const UPGeomFactory& factory = fcoverage->geomfactory();
    if (gdal()->getCoordinateDimension(geometry) == 2){
        return factory->createPoint(geos::geom::Coordinate(x,y)).release();
    }else if (gdal()->getCoordinateDimension(geometry) == 3){
        return factory->createPoint(geos::geom::Coordinate(x,y,z)).release();
    }else{
        return factory->createPoint(true, false).release(); //POINT EMPTY
    }
}
geos::geom::Geometry* GdalFeatureConnector::fillLine(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    int count = gdal()->getPointCount(geometry);
    if ( count == 0)
        return nullptr;

    return fcoverage->geomfactory()->createLineString(readCoordinates(geometry, count)).release();
}

geos::geom::Geometry* GdalFeatureConnector::fillPolygon(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    OGRGeometryH hSubGeometry = gdal()->getSubGeometryRef(geometry, 0);
    if(hSubGeometry){
        int count = gdal()->getPointCount(hSubGeometry);
        if ( count == 0)
            return nullptr;
        const UPGeomFactory& factory = fcoverage->geomfactory();
        //OUTER POLYGON
        std::unique_ptr<geos::geom::LinearRing> outerring = factory->createLinearRing(readCoordinates(hSubGeometry, count));
        //INNER POLYGONS (an empty ring is left out)
        int subGeomCount = gdal()->getSubGeometryCount(geometry);
        std::vector<std::unique_ptr<geos::geom::LinearRing>> inners;
        for(int j = 1; j < subGeomCount; ++j) {
            hSubGeometry = gdal()->getSubGeometryRef(geometry, j);
            if(hSubGeometry){
                count = gdal()->getPointCount(hSubGeometry);
                if(count == 0)
                   continue;
                inners.push_back(factory->createLinearRing(readCoordinates(hSubGeometry, count)));
            }
        }
        return factory->createPolygon(std::move(outerring), std::move(inners)).release();
    }else{
        ERROR1("GDAL couldn't find outer ring of a polygon for a record in %1",_fileUrl.toString());
        return nullptr;
    }
}

// The parts of a multi geometry, each made by fill; parts that cannot be made are left out.
template<typename Fill> static std::vector<std::unique_ptr<geos::geom::Geometry>> fillParts(OGRGeometryH geometry, Fill fill)
{
    std::vector<std::unique_ptr<geos::geom::Geometry>> parts;
    int subGeomCount = gdal()->getSubGeometryCount(geometry);
    for(int i = 0; i < subGeomCount; ++i) {
        OGRGeometryH hSubGeometry = gdal()->getSubGeometryRef(geometry, i);
        if(hSubGeometry){
            if (geos::geom::Geometry *part = fill(hSubGeometry))
                parts.emplace_back(part);
        }
    }
    return parts;
}

geos::geom::Geometry* GdalFeatureConnector::fillMultiPoint(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    if(gdal()->getSubGeometryCount(geometry) > 0){
        auto parts = fillParts(geometry, [&](OGRGeometryH sub) { return fillPoint(fcoverage, sub); });
        return fcoverage->geomfactory()->createMultiPoint(std::move(parts)).release();
    }else
        return nullptr;
}

geos::geom::Geometry* GdalFeatureConnector::fillMultiLine(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    if(gdal()->getSubGeometryCount(geometry) > 0){
        auto parts = fillParts(geometry, [&](OGRGeometryH sub) { return fillLine(fcoverage, sub); });
        return fcoverage->geomfactory()->createMultiLineString(std::move(parts)).release();
    }else
        return nullptr;
}

geos::geom::Geometry* GdalFeatureConnector::fillMultiPolygon(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    if(gdal()->getSubGeometryCount(geometry) > 0){
        auto parts = fillParts(geometry, [&](OGRGeometryH sub) { return fillPolygon(fcoverage, sub); });
        return fcoverage->geomfactory()->createMultiPolygon(std::move(parts)).release();
    }else
        return nullptr;
}

geos::geom::Geometry* GdalFeatureConnector::fillGeometryCollection(FeatureCoverage *fcoverage, OGRGeometryH geometry ) const{
    if(gdal()->getSubGeometryCount(geometry)){
        auto parts = fillParts(geometry, [&](OGRGeometryH sub) { return fillFeature(fcoverage, sub); });
        return fcoverage->geomfactory()->createGeometryCollection(std::move(parts)).release();
    }else
        return nullptr;
}


OGRDataSourceH GdalFeatureConnector::createFileBasedDataSource(const QString& postfix, const QFileInfo& fileinfo) const {
    QString outputname = fileinfo.absolutePath() + "/" + fileinfo.baseName() + postfix + "." + fileinfo.suffix();
    if ( QFileInfo(outputname).exists()){
        if ( !QFile::remove(outputname)){
            //if(!QFile::remove(outputname)) {
                ERROR1(ERR_COULDNT_CREATE_OBJECT_FOR_1,outputname);
                //return 0;
            }
    }
    OGRDataSourceH datasource = gdal()->createDatasource(_driver, outputname.toStdString().c_str(),nullptr);
    if ( datasource == nullptr) {
        ERROR2(ERR_COULDNT_CREATE_OBJECT_FOR_2, "data source",fileinfo.fileName());
        return nullptr;
    }

    return datasource;
}

OGRLayerH GdalFeatureConnector::createLayer(const QString& name,OGRwkbGeometryType type,OGRSpatialReferenceH srs, OGRDataSourceH  source ) {
    if ( source == nullptr)
        return nullptr;
    OGRLayerH layer = gdal()->createOgrLayer(source, name.toStdString().c_str(),srs,type, nullptr);
    if ( layer == nullptr){
        ERROR2(ERR_COULDNT_CREATE_OBJECT_FOR_2, "layer",name);
        return nullptr;
    }
    return layer;
}

bool GdalFeatureConnector::createAttributes(const ITable& tbl, OGRLayerH layer, const std::vector<OGRFieldDefnH>& fielddefs,std::vector<bool>& validAttributes) {
    if ( layer == nullptr)
        return false;

    int index=0;
    for(int i=0; i < tbl->columnCount(); ++i){
        if ( validAttributes[i]) {
            if(gdal()->addAttribute(layer,fielddefs[index],TRUE) != OGRERR_NONE){
                validAttributes[i] = false;
                WARN2(ERR_NO_INITIALIZED_2,tbl->columndefinition(i).name(),tbl->name());
            }
            ++index;
        }
    }
    return true;
}

OGRwkbGeometryType GdalFeatureConnector::ilwisType2GdalFeatureType(IlwisTypes tp) {
    switch (tp) {
    case itPOINT:
        return wkbPoint;
    case itLINE:
        return wkbLineString;
    case itPOLYGON:
        return wkbPolygon;
    }
    return wkbUnknown;
}

void GdalFeatureConnector::setAttributes(OGRFeatureH hfeature, SPFeatureI& feature, const std::vector<bool>& validAttributes, const std::vector<ColumnDefinition>& columnDef) {
    int index = 0;
    for(int i=0; i < feature->attributeColumnCount(); ++i){
        if ( !validAttributes[i])
            continue;
        IDomain dom = columnDef[i].datadef().domain<>();
        if(hasType(dom->valueType(),itINTEGER)) {
            gdal()->setIntegerAttribute(hfeature,index,feature->cell(i).toInt());
        } else if (hasType(dom->valueType(),itDOUBLE | itFLOAT)) {
            gdal()->setDoubleAttribute(hfeature,index,feature->cell(i).toDouble());
        } else if (hasType(dom->valueType(),itTHEMATICITEM | itNAMEDITEM | itINDEXEDITEM | itNUMERICITEM | itTIMEITEM)) {
            gdal()->setStringAttribute(hfeature,index,dom->impliedValue(feature->cell(i)).toString().toStdString().c_str());
        } else if (hasType(dom->valueType(), itDATETIME)) {
            QVariant v = feature->cell(i);
            if ( QString(v.typeName()).compare("Ilwis::Time") != 0){
                ERROR2(ERR_COULD_NOT_CONVERT_2,v.toString(), "time");
                gdal()->setDateTimeAttribute(hfeature,index,0,0,0,0,0,0,0);
            }else{
                Time time = v.value<Ilwis::Time>();
                gdal()->setDateTimeAttribute(hfeature,index,
                                             time.get(Time::tpYEAR),
                                             time.get(Time::tpMONTH),
                                             time.get(Time::tpDAYOFMONTH),
                                             time.get(Time::tpHOUR),
                                             time.get(Time::tpMINUTE),
                                             time.get(Time::tpSECOND),
                                             0);//TODO TimeZone??
            }
        } else if (hasType(dom->valueType(),itSTRING)){
            gdal()->setStringAttribute(hfeature,index,feature->cell(i).toString().toStdString().c_str());
        }
        ++index;
    }

}

bool GdalFeatureConnector::createDataSourceAndLayers(IlwisTypes types,
                                                     const QString& postfix,
                                                     const IFeatureCoverage& features,
                                                     OGRSpatialReferenceH srs,
                                                     const std::vector<OGRFieldDefnH>& fielddefs,
                                                     std::vector<SourceHandles>& datasources,
                                                     std::vector<bool>& validAttributes ){

    QFileInfo fileinfo = sourceRef().toLocalFile();
    int typeIndex  = ilwisType2Index(types);
    ITable tbl = features->attributeTable();
    datasources[typeIndex]._source =  createFileBasedDataSource(postfix, fileinfo);
    if ( datasources[typeIndex]._source == nullptr)
        return false;
    datasources[typeIndex]._layers.push_back(createLayer(features->name(), ilwisType2GdalFeatureType(types), srs,datasources[typeIndex]._source));
    if (  datasources[typeIndex]._layers.back() == 0)
        return false;

    return createAttributes(tbl, datasources[typeIndex]._layers[0], fielddefs,validAttributes);
}

bool GdalFeatureConnector::setDataSourceAndLayers(const IFeatureCoverage& features, std::vector<SourceHandles>& datasources,std::vector<bool>& validAttributes) {


    ITable tbl = features->attributeTable();
    validAttributes.resize(tbl->columnCount(), false);
    std::vector<OGRFieldDefnH> fielddefs(tbl->columnCount());

    int index = 0;
    for(int i=0; i < tbl->columnCount(); ++i){
        OGRFieldType ogrtype = ilwisType2GdalFieldType(tbl->columndefinition(i).datadef().domain<>()->valueType());
        OGRFieldDefnH fieldef = gdal()->createAttributeDefintion(tbl->columndefinition(i).name().toStdString().c_str(),ogrtype);
        if ( fieldef == nullptr){
            WARN2(ERR_INVALID_INIT_FOR_2, TR("data-type"), tbl->columndefinition(i).name());
        }else
            validAttributes[i] = true;

        fielddefs[index++] = fieldef;
    }
    bool ok = false;
    OGRSpatialReferenceH srs = createSRS(features->coordinateSystem());
    IlwisTypes types = features->featureTypes();
    bool multipleoutputs = (types == (itPOINT | itLINE)) || (types == (itPOINT | itPOLYGON)) || (types == (itLINE | itPOLYGON)) || (types == (itFEATURE));
    if ( multipleoutputs){
        if ((features->featureTypes() & itPOINT) != 0) {
            ok = createDataSourceAndLayers(itPOINT, "point", features, srs,fielddefs,datasources,validAttributes);
        }
        if ((features->featureTypes() & itLINE) != 0) {
            ok = createDataSourceAndLayers(itLINE, "line", features, srs,fielddefs,datasources,validAttributes);
        }
        if ((features->featureTypes() & itPOLYGON) != 0) {
            ok = createDataSourceAndLayers(itPOLYGON, "polygon", features, srs,fielddefs,datasources,validAttributes);
        }
    }else {
        ok = createDataSourceAndLayers(types, "", features, srs,fielddefs,datasources,validAttributes);
    }

    for(OGRFieldDefnH fieldef : fielddefs) {
        gdal()->destroyAttributeDefintion(fieldef);
    }
    return ok;
}

int GdalFeatureConnector::ilwisType2Index(IlwisTypes tp)
{
    switch (tp){
        case itPOINT:
            return 0;
        case itLINE:
            return 1;
        case itPOLYGON:
            return 2;
    }
    return itUNKNOWN;
}

OGRGeometryH GdalFeatureConnector::createFeature(const geos::geom::Geometry* geom){
    geos::geom::GeometryTypeId type = geom->getGeometryTypeId();
    OGRGeometryH hgeom = nullptr;
    switch (type){
        case geos::geom::GEOS_POINT: hgeom = createPoint(geom); break;
        case geos::geom::GEOS_LINESTRING: hgeom = createLine(geom); break;
        case geos::geom::GEOS_POLYGON: hgeom = createPolygon(geom); break;
        case geos::geom::GEOS_MULTIPOINT: hgeom = createMultiPoint(geom); break;
        case geos::geom::GEOS_MULTILINESTRING: hgeom = createMultiLine(geom); break;
        case geos::geom::GEOS_MULTIPOLYGON: hgeom = createMultiPolygon(geom); break;
        default: hgeom = createGeometryCollection(geom);
    }
    return hgeom;
}

namespace {
// A z that was set: features keep XYZ coordinates (GeometryHelper::toXYZ) with z NaN when there is none.
bool hasRealZ(const geos::geom::Coordinate& crd)
{
    return !std::isnan(crd.z) && crd.z != rUNDEF;
}

// Whether any point of geom has a z, which makes it a 2.5D OGR geometry. GEOS 3.4's
// getCoordinateDimension() gave this; since 3.12 it is the storage dimension (3 for every feature).
bool hasRealZ(const geos::geom::Geometry* geom)
{
    std::unique_ptr<geos::geom::CoordinateSequence> coords = geom->getCoordinates();
    geos::geom::Coordinate crd;
    for (std::size_t i = 0; i < coords->size(); ++i) {
        coords->getAt(i, crd);
        if (hasRealZ(crd))
            return true;
    }
    return false;
}

void addPoints(OGRGeometryH hgeom, const geos::geom::CoordinateSequence* coords)
{
    if (coords == nullptr)
        return;
    geos::geom::Coordinate crd;
    for (std::size_t i = 0; i < coords->size(); ++i) {
        coords->getAt(i, crd);
        if (hasRealZ(crd))
            gdal()->addPoint(hgeom, crd.x, crd.y, crd.z);
        else
            gdal()->addPoint2D(hgeom, crd.x, crd.y);
    }
}
}

OGRGeometryH GdalFeatureConnector::createPoint(const geos::geom::Geometry* geom){
    OGRGeometryH hpoint = gdal()->createGeometry(hasRealZ(geom) ? wkbPoint25D : wkbPoint);
    const geos::geom::Point* point = dynamic_cast<const geos::geom::Point *>(geom);
    if (point && !point->isEmpty())
        addPoints(hpoint, point->getCoordinatesRO());
    return hpoint;
}

OGRGeometryH GdalFeatureConnector::createLine(const geos::geom::Geometry* geom){
    OGRGeometryH hline = gdal()->createGeometry(hasRealZ(geom) ? wkbLineString25D : wkbLineString);
    const geos::geom::LineString* line = dynamic_cast<const geos::geom::LineString*>(geom);
    if(line)
        addPoints(hline, line->getCoordinatesRO());
    return hline;
}

OGRGeometryH GdalFeatureConnector::createPolygon(const geos::geom::Geometry* geom){
    OGRGeometryH hpolygon = gdal()->createGeometry(hasRealZ(geom) ? wkbPolygon25D : wkbPolygon);
    const geos::geom::Polygon* polygon = dynamic_cast<const geos::geom::Polygon *>(geom);
    if(polygon){
        //ExteriorRing
        OGRGeometryH hring = gdal()->createGeometry(wkbLinearRing);
        addPoints(hring, polygon->getExteriorRing()->getCoordinatesRO());
        gdal()->addGeometryDirectly(hpolygon, hring);
        //InteriorRings
        for(std::size_t hole=0; hole < polygon->getNumInteriorRing(); ++hole){
            hring = gdal()->createGeometry(wkbLinearRing);
            addPoints(hring, polygon->getInteriorRingN(hole)->getCoordinatesRO());
            gdal()->addGeometryDirectly(hpolygon, hring);
        }
    }
    return hpolygon;
}

OGRGeometryH GdalFeatureConnector::createMultiPoint(const geos::geom::Geometry* geom){
    OGRGeometryH hmulti = gdal()->createGeometry(wkbMultiPoint);
    OGRErr err = OGRERR_NONE;
    for(int i = 0; i < geom->getNumGeometries();i++){
        err = gdal()->addGeometryDirectly(hmulti, createPoint(geom->getGeometryN(i)));
        if(err != OGRERR_NONE)
            ERROR1("not able to add point to non-container geometry in %1",_fileUrl.toString());
    }
    return hmulti;
}

OGRGeometryH GdalFeatureConnector::createMultiLine(const geos::geom::Geometry* geom){
    OGRGeometryH hmulti = gdal()->createGeometry(wkbMultiLineString);
    OGRErr err = OGRERR_NONE;
    for(int i = 0; i < geom->getNumGeometries();i++){
        err = gdal()->addGeometryDirectly(hmulti, createLine(geom->getGeometryN(i)));
        if(err != OGRERR_NONE)
            ERROR1("not able to add line to non-container geometry in %1",_fileUrl.toString());
    }
    return hmulti;

}

OGRGeometryH GdalFeatureConnector::createMultiPolygon(const geos::geom::Geometry* geom){
    OGRGeometryH hmulti = gdal()->createGeometry(wkbMultiPolygon);
    OGRErr err = OGRERR_NONE;
    for(int i = 0; i < geom->getNumGeometries();i++){
        err = gdal()->addGeometryDirectly(hmulti, createPolygon(geom->getGeometryN(i)));
        if(err != OGRERR_NONE)
            ERROR1("not able to add polygon to non-container geometry in %1",_fileUrl.toString());
    }
    return hmulti;
}

OGRGeometryH GdalFeatureConnector::createGeometryCollection(const geos::geom::Geometry* geom){
    OGRGeometryH hmulti = gdal()->createGeometry(wkbGeometryCollection);
    OGRErr err = OGRERR_NONE;
    for(int i = 0; i < geom->getNumGeometries();i++){
        err = gdal()->addGeometryDirectly(hmulti, createPolygon(geom->getGeometryN(i)));
        if(err != OGRERR_NONE)
            ERROR1("not able to add geometry to non-container geometry in %1",_fileUrl.toString());
    }
    return hmulti;
}

bool GdalFeatureConnector::loadDriver()
{

    _driver = gdal()->getDriverByName(_gdalShortName.toStdString().c_str());
    if ( !_driver ) {
        return ERROR2(ERR_COULD_NOT_LOAD_2, "data-source", _fileUrl.toString());
    }


    return true;
}

bool GdalFeatureConnector::store(IlwisObject *obj, const IOOptions&   )
{

    if (!loadDriver())
        return false;

    IFeatureCoverage coverage;
    coverage.set(static_cast<FeatureCoverage *>(obj));

    std::vector<SourceHandles> datasources(3);
    std::vector<bool> validAttributes;
    if(!setDataSourceAndLayers(coverage, datasources, validAttributes))
        return false;

    std::vector<ColumnDefinition> defs;
    for(int i=0; i < coverage->attributeTable()->columnCount(); ++i){
        defs.push_back(coverage->attributeTable()->columndefinition(i));
    }

    FeatureIterator fiter(coverage);
    FeatureIterator endIter = end(coverage);
    for(; fiter != endIter; ++fiter) {
        SPFeatureI feature = *fiter;
        IlwisTypes geomType = feature->geometryType();
        if ( geomType != 0){
            // only layers for the coverage's featureTypes() were made; a feature of another type must
            // not index an empty _layers
            std::vector<OGRLayerH>& layers = datasources[ilwisType2Index(geomType)]._layers;
            if ( layers.empty()){
                ERROR2(ERR_COULD_NOT_ALLOCATE_2, TR("layer for ") + IlwisObject::type2Name(geomType), _fileUrl.toString());
                continue;
            }
            OGRLayerH lyr = layers[0];
            OGRFeatureH hfeature = gdal()->createFeature(gdal()->getLayerDef(lyr));
            if (hfeature) {
                setAttributes(hfeature, feature, validAttributes, defs);
                const geos::geom::Geometry* geometry = feature->geometry().get();
                if (gdal()->setGeometryDirectly(hfeature,createFeature(geometry)) != OGRERR_NONE)
                    ERROR2(ERR_COULD_NOT_ALLOCATE_2, TR("geometry"), _fileUrl.toString());
                if (gdal()->addFeature2Layer(lyr, hfeature) != OGRERR_NONE) {
                    ERROR2(ERR_COULD_NOT_ALLOCATE_2, TR("feature"), _fileUrl.toString());
                }
                gdal()->destroyFeature(hfeature);
            };
        }
    }
    for(auto& datasource : datasources){
        if ( datasource._source != nullptr)
            gdal()->destroyDataSource(datasource._source);
    }

    return true;

}
