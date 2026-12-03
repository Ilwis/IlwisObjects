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

#ifndef GDALPROXY_H
#define GDALPROXY_H


#include <QHash>
#include <QLibrary>
#include <QString>
#include <QStringList>
#include <QUrl>
#include "gdal/ogr_api.h"
#include "gdal/gdal.h"
#include "gdal/cpl_vsi.h"
#include "kernel.h"          // kernel()->issues() in add()
#include "issuelogger.h"
#include "ilwis.h"           // i64UNDEF
#include "ilwistypes.h"
#include "box.h"             // Envelope

namespace Ilwis {
class Resource;
}



namespace Ilwis::Gdal{

using IGDALClose = void *(*)(GDALDatasetH) ;
using IGDALAllRegister = void *(* )() ;
using IGDALIdentifyDriver = GDALDriverH (* )(const char *, char **) ;
using IGDALOpen = GDALDatasetH (* )(const char *, GDALAccess) ;
using IGDALGetSize = int (* )(GDALDatasetH) ;
using IGDALGetRasterBand = GDALRasterBandH (* )(GDALDatasetH, int) ;
using IGDALCreate = GDALDatasetH (* )(GDALDriverH hDriver, const char *, int, int, int, GDALDataType, char **) ;
using IGDALGetRasterDataType = GDALDataType (* )(GDALRasterBandH) ;
using IGDALGetProjectionRef = char * (* )(GDALDatasetH) ;
using IOSRNewSpatialReference = OGRSpatialReferenceH (* )(const char *) ;
using IGDALSetProjection = CPLErr (*)(GDALDatasetH,const char *);
using IGDALGetGeoTransform = CPLErr (* )(GDALDatasetH, double *) ;
using IGDALSetGeoTransform = CPLErr (*)(GDALDatasetH, double * );
using IGDALRasterIO = CPLErr (* )(GDALRasterBandH , GDALRWFlag , int , int , int , int , void *, int , int , GDALDataType , int , int ) ;
using IGDALGetDataTypeSize = int (* )(GDALDataType) ;
using IGDALGetAccess = int (* )(GDALDatasetH) ;
using IGDALGetDriver = GDALDriverH (* )(int) ;
using IGDALGetDriverCount = int (* )() ;
using IGDALGetDriverByName = GDALDriverH (*)(const char * ) ;
using IGDALGetDatasetDriver = GDALDriverH (*)(GDALDatasetH );
using IGDALGetDriverName = char* (* )(GDALDriverH) ;
using IGDALGetMetadataItem = char* (* )(GDALMajorObjectH , const char *, const char *) ;
using IGDALGetMetadata = char ** (*)(GDALMajorObjectH , const char *);
using IGDALRasValue = double (*)(GDALRasterBandH, int * );
using IGDALGetRasterColorInterpretation = GDALColorInterp (*)(GDALRasterBandH);
using IGDALGetGCPCountFunc = int (*)(GDALDatasetH);
using IGDALGetGCPProjectionFunc = char* (*)(GDALDatasetH);
using IGDALGetGCPsFunc = GDAL_GCP* (*)(GDALDatasetH);


using IGDALSetColorEntry = void (*)(GDALColorTableH,int,const GDALColorEntry * );
using IGDALGetColorEntry = GDALColorEntry *(*)(GDALColorTableH,int );
using IGDALSetRasterColorTable = CPLErr (*)(	GDALRasterBandH,GDALColorTableH );
using IGDALGetRasterColorTable = GDALColorTableH (*)(GDALRasterBandH);
using IGDALCreateColorTable = GDALColorTableH (*)(GDALPaletteInterp);
using IGDALGetColorEntryCount = int (*)(GDALColorTableH);
using IGDALGetPaletteInterpretation = GDALPaletteInterp (*)(GDALColorTableH) 	;
using IGDALSetRasterColorInterpretation = CPLErr (*)(GDALRasterBandH,GDALColorInterp)	;

using IGDALSetRasterNoDataValue = CPLErr (*)(GDALRasterBandH ,double);
using IGDALGetRasterNoDataValue = double (*)(GDALRasterBandH ,int * );


using IGDALGetRasterScale = double (*)	(	GDALRasterBandH , int *);
using IGDALGetRasterOffset = double (*)	(	GDALRasterBandH,int *);

using IOSRImportFromWkt = OGRErr (* )(OGRSpatialReferenceH, char **) ;
using IOSRSetWellKnownGeogCS = OGRErr (* )(OGRSpatialReferenceH, char *) ;
using IOSRIsProjectedFunc = int (* )(OGRSpatialReferenceH) ;
using IOSRGetAttrValue = char* (* )(OGRSpatialReferenceH, const char *, int) ;
using IOSRImportFromEPSG = OGRErr (* )(OGRSpatialReferenceH, int) ;
using IOSRExportToPrettyWkt = OGRErr (* )(OGRSpatialReferenceH, char **,int) ;
using IOSRGetProjParm = double (* )(OGRSpatialReferenceH, const char *,double ,OGRErr *) ;
using IOSRGetAuthorityCode = char* (*)( OGRSpatialReferenceH, const char *);
using IOSRGetAuthorityName = char* (*)( OGRSpatialReferenceH, const char*);

using IOGROpen = OGRDataSourceH (* )(const char *, int, OGRSFDriverH *) ;
using IOGRRegisterAll = void (* )() ;
using IOGRGetDriverCount = int (* )() ;
using IOGRGetDriver = OGRSFDriverH (* )(int) ;
using IOGRGetDriverName = char * (* )(OGRSFDriverH) ;
using IOGRGetDriverByName = OGRSFDriverH  (* )(const char *) ;
using IOGRTestDriverCapability = int (*)(OGRSFDriverH ,const char *);
using IOGR_DS_GetLayerByName = OGRLayerH (* )(OGRDataSourceH, const char *) ;
using IGetLayerCount = int (* )(OGRDataSourceH) ;
using IGetLayer = OGRLayerH (* )(OGRDataSourceH, int) ;
using IGetLayerName = char * (* )(OGRLayerH) ;
using IGetLayerGeometryType = OGRwkbGeometryType (* )(OGRLayerH ) ;
using IResetReading = void (* )(OGRLayerH) ;
using IGetNextFeature = OGRFeatureH (* )(OGRLayerH ) ;
using IGetLayerDefn = OGRFeatureDefnH (* )(OGRLayerH ) ;
using IGetFieldCount = int (* )( OGRFeatureDefnH )  ;
using IGetFieldDefn = OGRFieldDefnH (* )(OGRFeatureDefnH,int ) ;
using IGetFieldType = OGRFieldType (* )(OGRFieldDefnH 	hDefn ) ;
using IGetFieldAsInteger = int (* )(OGRFeatureH,int) ;
using IGetFieldAsDouble = double (* )(OGRFeatureH,int) ;
using IGetFieldAsString = char* (* )(OGRFeatureH,int) ;
using IOGR_F_GetFieldAsDateTime = int (*) (OGRFeatureH, int, int *, int *, int *, int *, int *, int *, int *) ;
using IGetGeometryRef = OGRGeometryH (* )(OGRFeatureH ) ;
using IGetGeometryType = OGRwkbGeometryType (* )(OGRGeometryH) ;
using IDestroyFeature = void (* )(OGRFeatureH ) ;
using IGetPointCount = int (* )(OGRGeometryH) ;
using IGetPoints = void (* )(OGRGeometryH,int,double *,double *,double *) ;
using IGetSubGeometryCount = int (* )(OGRGeometryH)  ;
using IGetSubGeometryRef = OGRGeometryH (* )(OGRGeometryH,int) ;
using IGetSpatialRef = OGRSpatialReferenceH (* )(OGRLayerH hLayer) ;
using IExportToWkt = OGRErr (* )(OGRSpatialReferenceH,char **) ;
using IOSRImportFromProj4 = OGRErr (*)(OGRSpatialReferenceH, const char *);
using IOSRExportToProj4 = OGRErr (*)(OGRSpatialReferenceH hSRS, char **);
using IGetFeatureCount = int (* )(OGRLayerH,int) ;
using IGetLayerExtent = OGRErr 	(* )(OGRLayerH, OGREnvelope *, int) ;
using IGetFieldName = char * (* )(OGRFieldDefnH) ;

using ICPLPushFinderLocation = void (* )( const char * ) ;
using ICPLGetLastErrorMsg = char* (*)();
using ICPLSetErrorHandler = CPLErrorHandler (*)(	CPLErrorHandler );

using IOGRReleaseDataSource = OGRErr (*) (OGRDataSourceH);
using IOGRGetSpatialFilter = OGRGeometryH (*)(OGRLayerH);
using IOGRGetEnvelope3D = void (*) (OGRGeometryH, OGREnvelope*);
using IFree = void (*)( void * );
using IOGRGetGeomFieldCoun = int (*) (OGRFeatureH);
using IOGR_DS_Destroy = void (*) (OGRDataSourceH);
using IOGR_Dr_CreateDataSource = OGRDataSourceH  (*)(OGRSFDriverH,const char *,char ** );
using IOGR_DS_CreateLayer = OGRLayerH (*)(OGRDataSourceH,const char *,OGRSpatialReferenceH,OGRwkbGeometryType,char ** );
using IOGR_Fld_Create = OGRFieldDefnH (*)(const char *,OGRFieldType);
using IOGR_L_CreateField = OGRErr (*)(OGRLayerH,OGRFieldDefnH,int);
using IOGR_Fld_Destroy = void (*)(OGRFieldDefnH);
using IOGR_F_Create = OGRFeatureH (*)(OGRFeatureDefnH);
using IOGR_L_GetLayerDefn = OGRFeatureDefnH  (*)(OGRLayerH);
using IOGR_F_GetFieldIndex = int (*)(OGRFeatureH,const char *);
using IOGR_F_SetFieldDateTime = void (* )(OGRFeatureH, int, int, int, int, int, int, int, int);
using IOGR_F_SetFieldDouble = void (* )(OGRFeatureH,int, double);
using IOGR_F_SetFieldInteger = void (* )(OGRFeatureH,int, int);
using IOGR_F_SetFieldString = void (* )(OGRFeatureH,int, const char *);
using IOGR_G_CreateGeometry = OGRGeometryH (*)(OGRwkbGeometryType);
using IOGR_G_SetPoint = void (*)(	OGRGeometryH, int,double,double,double);
using IOGR_G_SetPoint_2D = void (*)(	OGRGeometryH, int,double,double);
using IOGR_G_AddPoint = void (*)(	OGRGeometryH, double,double,double);
using IOGR_G_AddPoint_2D = void (*)(	OGRGeometryH, double,double);
using IOGR_F_SetGeometry = OGRErr (*)(OGRFeatureH, OGRGeometryH)	;
using IOGR_F_SetGeometryDirectly = OGRErr (*)(OGRFeatureH, OGRGeometryH)	;
using IOGR_G_DestroyGeometry = void (*)(	OGRGeometryH);
using IOGR_L_CreateFeature = OGRErr (*)(OGRLayerH,OGRFeatureH);
using IOGR_G_AddGeometry = OGRErr (*)(OGRGeometryH,OGRGeometryH);
using IOGR_G_AddGeometryDirectly = OGRErr (*)(OGRGeometryH,OGRGeometryH);
using IOGR_G_GetCoordinateDimension = int (*)(OGRGeometryH);
using IOSRRelease = void (*)( OGRSpatialReferenceH );
//typedef OGRSFDriverH (*IOGR_DS_GetDriver)(OGRDataSourceH);
using IOGR_DS_GetDriver = GDALDriverH (*)(OGRDataSourceH);
using IOGR_Dr_GetName = char * (*)(OGRSFDriverH);


using IVSIFileFromMemBuffer = FILE* (*)( const char *, GByte *, vsi_l_offset ,int  );
using IVSIFCloseL = int (*)( FILE * );


class GdalHandle {
    friend class GDALProxy;
    public:
        enum GdalHandleType{
            etGDALDatasetH,
            etOGRDataSourceH
        };

        GdalHandle(void* h, GdalHandleType t, quint64 o=i64UNDEF);
        ~GdalHandle();
        GdalHandleType type();
        void* handle();
    private:
        void* _handle;
        GdalHandleType _type;
        quint64 _owner;
};

class GDALProxy {

    friend GDALProxy* gdal();

    public:
        GDALProxy();
        ~GDALProxy();

        bool isValid() const;
        QStringList getExtensions(IlwisTypes tp) const;
        bool supports(const Resource& resource) const;

        template<class T> T  add(const QString& name) {
            if (!_isValid)
                return 0;

            T fp =  (T )(_libgdal.resolve(name.toStdString().c_str()));
            if ( fp == 0) {
                kernel()->issues()->log(TR("GDAL-proxy not properly initialized; can't find %1").arg(name));
                _isValid = false;
            }
            return fp;
        }

        GdalHandle* openFile(const QString &filename, quint64 asker, GDALAccess mode=GA_ReadOnly, bool message=true);
        GdalHandle* openUrl(const QUrl &url, quint64 asker, GDALAccess mode=GA_ReadOnly, bool message=true);
        void closeFile(const QString& filename, quint64 asker);
        OGRSpatialReferenceH srsHandle(GdalHandle* handle, const QString& source, bool message=true);
        void releaseSrsHandle(GdalHandle* handle, OGRSpatialReferenceH srshandle, const QString& source);
        Envelope envelope(GdalHandle *handle, int index, bool force=false);

        static QString translateOGRERR(char ogrErrCode);
        static IlwisTypes translateOGRType(OGRwkbGeometryType type) ;

    private:
        bool prepare();

        static QString translateCPLE(int errCode);
        static void cplErrorHandler(CPLErr eErrClass, int err_no, const char *msg);
        static void cplDummyHandler(CPLErr, int, const char *);

        QLibrary _libgdal;
        bool _isValid;
        static GDALProxy *_proxy;
        //next members are stored for efficiency
        QStringList _rasterExtensions;
        QStringList _featureExtensions;
        QStringList _allExtensions;

        QHash<QString, GdalHandle*> _openedDatasets;

 public:
        IGDALClose close;
        IGDALOpen open;
        IGDALAllRegister registerAll;
        IGDALIdentifyDriver identifyDriver;
        IGDALGetSize xsize;
        IGDALGetSize ysize;
        IGDALGetSize layerCount;
        IGDALRasValue minValue;
        IGDALRasValue maxValue;
        IGDALSetRasterNoDataValue setUndefinedValue;
        IGDALGetRasterNoDataValue getUndefinedValue;

        IGDALGetRasterBand getRasterBand;
        IGDALCreate create;
        IGDALGetRasterDataType rasterDataType;
        IGDALGetProjectionRef getProjectionRef;
        IGDALSetProjection setProjection;
        IGDALGetGeoTransform getGeotransform;
        IGDALSetGeoTransform setGeoTransform;
        IGDALRasterIO rasterIO;
        IGDALGetDataTypeSize getDataTypeSize;
        IGDALGetAccess getAccess;
        IGDALGetDriver getDriver;
        IGDALGetDriverByName getGDALDriverByName;
        IGDALGetDatasetDriver getDriverByDataSet;
        IGDALGetDriverCount getDriverCount;
        IGDALGetDriverName getLongName;
        IGDALGetDriverName getShortName;
        IGDALGetMetadataItem getMetaDataItem;
        IGDALGetMetadata getMetaData;
        IGDALGetGCPCountFunc getGCPCount;
        IGDALGetGCPProjectionFunc getGCPProjection;
        IGDALGetGCPsFunc getGCPs;

        IGDALGetRasterColorInterpretation colorInterpretation;
        IGDALSetRasterColorInterpretation setColorInterpretation;
        IGDALSetColorEntry setColorPaletteEntry;
        IGDALGetColorEntry getColorPaletteEntry;
        IGDALSetRasterColorTable setColorPalette;
        IGDALGetRasterColorTable getColorPalette;
        IGDALCreateColorTable createColorPalette;
        IGDALGetColorEntryCount getColorPaletteSize;
        IGDALGetPaletteInterpretation getPaletteColorInterpretation;

        IGDALGetRasterOffset getRasterOffset;
        IGDALGetRasterScale getRasterScale;

        //Open Spatial Reference
        IOSRNewSpatialReference newSpatialRef;
        IOSRImportFromWkt importFromWkt;
        IOSRSetWellKnownGeogCS setWellKnownGeogCs;
        IOSRIsProjectedFunc isProjected;
        IOSRGetAttrValue getAttributeValue;
        IOSRImportFromEPSG importFromEpsg;
        IOSRExportToPrettyWkt exportToPrettyWkt;
        IOSRGetProjParm getProjectionParm;
        IOSRGetAuthorityCode getAuthorityCode;
        IOSRGetAuthorityName getAuthorityName;
        IOSRImportFromProj4 importFromProj4;
        IOSRExportToProj4 export2Proj4;
        IOSRRelease releaseSRS;
        //OGR
        IOGROpen ogrOpen;
        IOGRRegisterAll ogrRegisterAll;
        IOGRGetDriverCount ogrDriverCount;
        IOGRGetDriver ogrGetDriver;
        IOGRGetDriverByName getDriverByName;
        //OGR Driver
        IOGRGetDriverName getOGRDriverName;
        IOGRTestDriverCapability testDriverCapability;
        IOGR_Dr_CreateDataSource createDatasource;

        IOGR_DS_GetLayerByName getLayerByName;
        IGetLayerCount getLayerCount;
        IGetLayer getLayer;
        IGetLayerName getLayerName;
        IGetLayerGeometryType getLayerGeometry;
        IResetReading resetReading;
        IGetNextFeature getNextFeature;
        IGetLayerDefn getLayerDef;
        IGetFieldCount getFieldCount;
        IGetFieldDefn getFieldDfn;
        IGetFieldType getFieldType;
        IGetFieldAsInteger getFieldAsInt;
        IGetFieldAsDouble getFieldAsDouble;
        IGetFieldAsString getFieldAsString;
        IOGR_F_GetFieldAsDateTime getFieldAsDateTime;
        IGetGeometryRef getGeometryRef;
        IGetGeometryType getGeometryType;
        IDestroyFeature destroyFeature;
        IGetPointCount getPointCount;
        IGetPoints getPoint;
        IGetSubGeometryCount getSubGeometryCount;
        IGetSubGeometryRef getSubGeometryRef;
        IGetSpatialRef getSpatialRef;
        IExportToWkt exportToWkt;
        IGetFeatureCount getFeatureCount;
        IGetLayerExtent getLayerExtent;
        IGetFieldName getFieldName;

        ICPLPushFinderLocation pushFinderLocation;
        ICPLGetLastErrorMsg getLastErrorMsg;
        ICPLSetErrorHandler setCPLErrorHandler;


        IOGRReleaseDataSource releaseDataSource;
        IOGRGetSpatialFilter getSpatialFilter;
        IOGRGetEnvelope3D getEnvelope3D;
        IOGR_DS_Destroy destroyDataSource;
        //OGR DataSource
        IOGR_DS_CreateLayer createOgrLayer;
        IOGR_Fld_Create createAttributeDefintion;
        IOGR_L_CreateField addAttribute;
        IOGR_Fld_Destroy destroyAttributeDefintion;
        IOGR_F_Create createFeature;
        IOGR_L_GetLayerDefn getLayerSchema;
        IOGR_F_GetFieldIndex getFieldIndex;
        IOGR_F_SetFieldDateTime setDateTimeAttribute;
        IOGR_F_SetFieldString setStringAttribute;
        IOGR_F_SetFieldInteger setIntegerAttribute;
        IOGR_F_SetFieldDouble setDoubleAttribute;
        IOGR_G_CreateGeometry createGeometry;
        IOGR_G_AddPoint addPoint;
        IOGR_G_AddPoint_2D addPoint2D;
        IOGR_G_SetPoint setPoint;
        IOGR_G_SetPoint_2D setPoint2D;
        IOGR_F_SetGeometry setGeometry;
        IOGR_F_SetGeometryDirectly setGeometryDirectly;
        IOGR_G_DestroyGeometry destroyGeometry;
        IOGR_L_CreateFeature addFeature2Layer;
        IOGR_G_AddGeometry addGeometry;
        IOGR_G_AddGeometryDirectly addGeometryDirectly;
        IOGR_G_GetCoordinateDimension getCoordinateDimension;
        IOGR_Dr_GetName getDriverName;
        IOGR_DS_GetDriver getDriverFromDS;

        IVSIFileFromMemBuffer vsiFileFromMem;
        IVSIFCloseL vsiClose;
        IFree free;
};

GDALProxy *gdal();
}



#endif // GDALPROXY_H
