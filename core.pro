#-------------------------------------------------
#
# Project created by QtCreator 2021-03-16T09:12:12
#
#-------------------------------------------------

# QtWrapper test: no Qt; the wrapper classes in core/qtwrapper stand in for Qt's.
#QT       += sql widgets

TARGET = ilwiscore
TEMPLATE = lib

include(global.pri)

#QT += widgets
# global.pri adds Qt modules; without "qt" in CONFIG qmake ignores QT (and runs no moc).
CONFIG -= qt
CONFIG += c++17
include(core/qtwrapper/qtwrapper.pri)

DEFINES += CORE_LIBRARY
# GEOS 3.15.0, built into ilwiscore.
include(core/geos/geos.pri)
# GEOS has several sources with the same file name (geomgraph/Node.cpp and planargraph/Node.cpp,
# Grid.cpp and core's grid.cpp, ...); without this their object files would overwrite each other.
CONFIG += object_parallel_to_source
# For nmake, qmake only puts objects next to their sources' folders with explicit rules per file
# (its batch inference rules all write to the one OBJECTS_DIR).
win32-msvc*: CONFIG += no_batch


# The following define makes your compiler emit warnings if you use
# any feature of Qt which has been marked as deprecated (the exact warnings
# depend on your compiler). Please consult the documentation of the
# deprecated API in order to know how to port your code away from it.
# DEFINES += QT_DEPRECATED_WARNINGS

# You can also make your code fail to compile if you use deprecated APIs.
# In order to do so, uncomment the following line.
# You can also select to disable deprecated APIs only up to a certain version of Qt.
#DEFINES += QT_DISABLE_DEPRECATED_BEFORE=0x060000    # disables all the APIs deprecated before Qt 6.0.0

linux {
    target.path = /usr/lib
    INSTALLS += target
    CONFIG(release, debug|release){
        versionTarget.target = version.cpp.dummy # non existent file; force "build"; the pythonscript ensures the file is not overwritten when not needed
        versionTarget.depends = FORCE
        versionTarget.commands = cd core ; python3 update_version.py
        QMAKE_EXTRA_TARGETS += versionTarget
        PRE_TARGETDEPS      += version.cpp.dummy
    }
}

HEADERS += \
   ./core/catalog/catalog.h \
   ./core/catalog/catalogconnector.h \
   ./core/catalog/catalogexplorer.h \
   ./core/catalog/catalogexplorerworker.h \
   ./core/catalog/catalogitem.h \
   ./core/catalog/catalogquery.h \
   ./core/catalog/catalogview.h \
   ./core/catalog/dataformat.h \
   ./core/catalog/dataset.h \
   ./core/catalog/foldercatalogexplorer.h \
   ./core/catalog/folderconnector.h \
   ./core/catalog/mastercatalog.h \
   ./core/catalog/mastercatalogcache.h \
   ./core/catalog/resource.h \
   ./core/ilwisobjects/coverage/blockiterator.h \
   ./core/ilwisobjects/coverage/coverage.h \
   ./core/ilwisobjects/coverage/feature.h \
   ./core/ilwisobjects/coverage/featurecoverage.h \
   ./core/ilwisobjects/coverage/featurefactory.h \
   ./core/ilwisobjects/coverage/featureiterator.h \
   ./core/ilwisobjects/coverage/geometryhelper.h \
   ./core/ilwisobjects/coverage/grid.h \
   ./core/ilwisobjects/coverage/indexslicer.h \
   ./core/ilwisobjects/coverage/pixeliterator.h \
   ./core/ilwisobjects/coverage/raster.h \
   ./core/ilwisobjects/coverage/rastercoverage.h \
   ./core/ilwisobjects/coverage/rasterinterpolator.h \
   ./core/ilwisobjects/coverage/vertexiterator.h \
   ./core/ilwisobjects/domain/colordomain.h \
   ./core/ilwisobjects/domain/coloritem.h \
   ./core/ilwisobjects/domain/colorrange.h \
   ./core/ilwisobjects/domain/coordinatedomain.h \
   ./core/ilwisobjects/domain/datadefinition.h \
   ./core/ilwisobjects/domain/domain.h \
   ./core/ilwisobjects/domain/domainhelper.h \
   ./core/ilwisobjects/domain/domainitem.h \
   ./core/ilwisobjects/domain/domainmerger.h \
   ./core/ilwisobjects/domain/identifieritem.h \
   ./core/ilwisobjects/domain/identifierrange.h \
   ./core/ilwisobjects/domain/interval.h \
   ./core/ilwisobjects/domain/intervalrange.h \
   ./core/ilwisobjects/domain/itemdomain.h \
   ./core/ilwisobjects/domain/itemiterator.h \
   ./core/ilwisobjects/domain/itemrange.h \
   ./core/ilwisobjects/domain/numericdomain.h \
   ./core/ilwisobjects/domain/numericrange.h \
   ./core/ilwisobjects/domain/rangeiterator.h \
   ./core/ilwisobjects/domain/textdomain.h \
   ./core/ilwisobjects/domain/thematicitem.h \
   ./core/ilwisobjects/domain/timeintervalitem.h \
   ./core/ilwisobjects/domain/valuedomain.h \
   ./core/ilwisobjects/geometry/coordinatesystem/boundsonlycoordinatesystem.h \
   ./core/ilwisobjects/geometry/coordinatesystem/conventionalcoordinatesystem.h \
   ./core/ilwisobjects/geometry/coordinatesystem/coordinatesystem.h \
   ./core/ilwisobjects/geometry/coordinatesystem/csytransform.h \
   ./core/ilwisobjects/geometry/coordinatesystem/ellipsoid.h \
   ./core/ilwisobjects/geometry/coordinatesystem/geodeticdatum.h \
   ./core/ilwisobjects/geometry/coordinatesystem/proj4parameters.h \
   ./core/ilwisobjects/geometry/coordinatesystem/projection.h \
   ./core/ilwisobjects/geometry/coordinatesystem/projectionfactory.h \
   ./core/ilwisobjects/geometry/coordinatesystem/projectionimplementation.h \
   ./core/ilwisobjects/geometry/georeference/controlpoint.h \
   ./core/ilwisobjects/geometry/georeference/cornersgeoreference.h \
   ./core/ilwisobjects/geometry/georeference/ctpgeoreference.h \
   ./core/ilwisobjects/geometry/georeference/georefadapter.h \
   ./core/ilwisobjects/geometry/georeference/georeference.h \
   ./core/ilwisobjects/geometry/georeference/georefimplementation.h \
   ./core/ilwisobjects/geometry/georeference/georefimplementationfactory.h \
   ./core/ilwisobjects/geometry/georeference/planarctpgeoreference.h \
   ./core/ilwisobjects/geometry/georeference/simpelgeoreference.h \
   ./core/ilwisobjects/geometry/georeference/undeterminedgeoreference.h \
   ./core/ilwisobjects/operation/classification/featurespace.h \
   ./core/ilwisobjects/operation/classification/sampleset.h \
   ./core/ilwisobjects/operation/classification/samplestatistics.h \
   ./core/ilwisobjects/operation/modeller/analysispattern.h \
   ./core/ilwisobjects/operation/modeller/applicationmodel.h \
   ./core/ilwisobjects/operation/modeller/conditionNode.h \
   ./core/ilwisobjects/operation/modeller/executionnode.h \
   ./core/ilwisobjects/operation/modeller/junctionNode.h \
   ./core/ilwisobjects/operation/modeller/model.h \
   ./core/ilwisobjects/operation/modeller/modellerfactory.h \
   ./core/ilwisobjects/operation/modeller/operationnode.h \
   ./core/ilwisobjects/operation/modeller/rangejunctionnode.h \
   ./core/ilwisobjects/operation/modeller/rangenode.h \
   ./core/ilwisobjects/operation/modeller/workflow.h \
   ./core/ilwisobjects/operation/modeller/workflowimplementation.h \
   ./core/ilwisobjects/operation/modeller/workflownode.h \
   ./core/ilwisobjects/operation/modeller/workflowparameter.h \
   ./core/ilwisobjects/operation/commandhandler.h \
   ./core/ilwisobjects/operation/ilwisoperation.h \
   ./core/ilwisobjects/operation/logicalexpressionparser.h \
   ./core/ilwisobjects/operation/numericoperation.h \
   ./core/ilwisobjects/operation/operation.h \
   ./core/ilwisobjects/operation/operationconnector.h \
   ./core/ilwisobjects/operation/operationExpression.h \
   ./core/ilwisobjects/operation/operationhelper.h \
   ./core/ilwisobjects/operation/operationhelperfeatures.h \
   ./core/ilwisobjects/operation/operationhelpergrid.h \
   ./core/ilwisobjects/operation/operationmetadata.h \
   ./core/ilwisobjects/operation/operationoverloads.h \
   ./core/ilwisobjects/operation/operationspec.h \
   ./core/ilwisobjects/operation/rasterfilter.h \
   ./core/ilwisobjects/operation/script.h \
   ./core/ilwisobjects/operation/symboltable.h \
   ./core/ilwisobjects/operation/workflowexecutionengine.h \
   ./core/ilwisobjects/representation/colorlookup.h \
   ./core/ilwisobjects/representation/continuouscolorlookup.h \
   ./core/ilwisobjects/representation/palettecolorlookup.h \
   ./core/ilwisobjects/representation/representation.h \
   ./core/ilwisobjects/representation/shapelookup.h \
   ./core/ilwisobjects/table/attributedefinition.h \
   ./core/ilwisobjects/table/attributetable.h \
   ./core/ilwisobjects/table/basetable.h \
   ./core/ilwisobjects/table/columndefinition.h \
   ./core/ilwisobjects/table/combinationmatrix.h \
   ./core/ilwisobjects/table/flattable.h \
   ./core/ilwisobjects/table/record.h \
   ./core/ilwisobjects/table/selectabletable.h \
   ./core/ilwisobjects/table/tabelinterface.h \
   ./core/ilwisobjects/table/table.h \
   ./core/ilwisobjects/table/tablemerger.h \
   ./core/ilwisobjects/table/tableselector.h \
   ./core/ilwisobjects/ilwisdata.h \
   ./core/ilwisobjects/ilwisobject.h \
   ./core/ilwisobjects/ilwisobjectconnector.h \
   ./core/ilwisobjects/ilwisobjectfactory.h \
   ./core/ilwisobjects/spinlock.h \
   ./core/util/boostext.h \
   ./core/util/box.h \
   ./core/util/bresenham.h \
   ./core/util/consoletranquilizer.h \
   ./core/util/containerstatistics.h \
   ./core/util/errmessages.h \
   ./core/util/geometries.h \
   ./core/util/ilwisconfiguration.h \
   ./core/util/ilwiscoordinate.h \
   ./core/util/ilwis3buf.h \
   ./core/util/juliantime.h \
   ./core/util/location.h \
   ./core/util/locker.h \
   ./core/util/mathhelper.h \
   ./core/util/memorymanager.h \
   ./core/util/natural_sorting.h \
   ./core/util/range.h \
   ./core/util/rowcol.h \
   ./core/util/size.h \
   ./core/util/supportlibraryloader.h \
   ./core/util/tranquilizer.h \
   ./core/util/tranquilizerfactory.h \
   ./core/util/valuerange.h \
   ./core/util/xmlstreamparser.h \
   ./core/util/xpathparser.h \
   ./core/util/ziparchive.h \
   ./core/abstractfactory.h \
   ./core/buildnumber.h \
   ./core/connectorfactory.h \
   ./core/connectorinterface.h \
   ./core/errorobject.h \
   ./core/factory.h \
   ./core/identity.h \
   ./core/identityinterface.h \
   ./core/ilwis.h \
   ./core/ilwiscontext.h \
   ./core/ilwisinterfaces.h \
   ./core/ilwistypes.h \
   ./core/internaldatabaseconnection.h \
   ./core/iooptions.h \
   ./core/issuelogger.h \
   ./core/kernel.h \
   ./core/kernel_global.h \
   ./core/kernelmessages.h \
   ./core/module.h \
   ./core/oshelper.h \
   ./core/publicdatabase.h \
   ./core/user.h \
   ./core/version.h \

DISTFILES += \
    core/resources/alternateoperationdefinitions.json \
    core/resources/classifications/ceres_igbp_type1.json \
    core/resources/classifications/corine_lvl3.json \
    core/resources/classifications/fao_ecological_zones.json \
    core/resources/classifications/koeppen_climate_scheme.json \
    core/resources/classifications/landcover_usgs.json \
    core/resources/classifications/lithological_classes.json \
    core/resources/classifications/nlcd92_landcover.json \
    core/resources/classifications/taxnwrb.json \
    core/resources/codes_with_latlon_order.csv \
    core/resources/color_chart.csv \
    core/resources/datums.csv \
    core/resources/ellipsoids.csv \
    core/resources/epsg.pcs \
    core/resources/epsg_forced_xy.txt \
    core/resources/extract_epsgCodes_with_forcedXY.py \
    core/resources/featurefragmentshader_nvdia.glsl \
    core/resources/featurevertexshader_nvdia.glsl \
    core/resources/filters.csv \
    core/resources/ilwis.config \
    core/resources/numericdomains.csv \
    core/resources/projections.csv \
    core/resources/rasterfragmentshader_nvdia.glsl \
    core/resources/rastervertexshader_nvdia.glsl \
    core/resources/referencesystems.csv \
    core/resources/representations.csv \
    core/resources/spectral_library_data.txt \
    core/resources/spectral_library_metadata.json \
    core/resources/svgcolornames.txt \
    core/resources/teritories.csv

SOURCES += \
    ./core/catalog/catalog.cpp \
    ./core/catalog/catalogconnector.cpp \
    ./core/catalog/catalogexplorer.cpp \
    ./core/catalog/catalogexplorerworker.cpp \
    ./core/catalog/catalogquery.cpp \
    ./core/catalog/catalogview.cpp \
    ./core/catalog/dataformat.cpp \
    ./core/catalog/dataset.cpp \
    ./core/catalog/foldercatalogexplorer.cpp \
    ./core/catalog/mastercatalog.cpp \
    ./core/catalog/mastercatalogcache.cpp \
    ./core/catalog/resource.cpp \
    ./core/ilwisobjects/coverage/blockiterator.cpp \
    ./core/ilwisobjects/coverage/coverage.cpp \
    ./core/ilwisobjects/coverage/feature.cpp \
    ./core/ilwisobjects/coverage/featurecoverage.cpp \
    ./core/ilwisobjects/coverage/featurefactory.cpp \
    ./core/ilwisobjects/coverage/featureiterator.cpp \
    ./core/ilwisobjects/coverage/geometryhelper.cpp \
    ./core/ilwisobjects/coverage/grid.cpp \
    ./core/ilwisobjects/coverage/indexslicer.cpp \
    ./core/ilwisobjects/coverage/pixeliterator.cpp \
    ./core/ilwisobjects/coverage/rastercoverage.cpp \
    ./core/ilwisobjects/coverage/rasterinterpolator.cpp \
    ./core/ilwisobjects/coverage/vertexiterator.cpp \
    ./core/ilwisobjects/domain/colordomain.cpp \
    ./core/ilwisobjects/domain/coloritem.cpp \
    ./core/ilwisobjects/domain/colorrange.cpp \
    ./core/ilwisobjects/domain/coordinatedomain.cpp \
    ./core/ilwisobjects/domain/datadefinition.cpp \
    ./core/ilwisobjects/domain/domain.cpp \
    ./core/ilwisobjects/domain/domainhelper.cpp \
    ./core/ilwisobjects/domain/domainmerger.cpp \
    ./core/ilwisobjects/domain/identifieritem.cpp \
    ./core/ilwisobjects/domain/identifierrange.cpp \
    ./core/ilwisobjects/domain/interval.cpp \
    ./core/ilwisobjects/domain/intervalrange.cpp \
    ./core/ilwisobjects/domain/itemrange.cpp \
    ./core/ilwisobjects/domain/numericdomain.cpp \
    ./core/ilwisobjects/domain/numericrange.cpp \
    ./core/ilwisobjects/domain/textdomain.cpp \
    ./core/ilwisobjects/domain/thematicitem.cpp \
    ./core/ilwisobjects/domain/timeintervalitem.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/boundsonlycoordinatesystem.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/conventionalcoordinatesystem.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/coordinatesystem.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/csytransform.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/ellipsoid.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/geodeticdatum.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/proj4parameters.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/projection.cpp \
    ./core/ilwisobjects/geometry/coordinatesystem/projectionimplementation.cpp \
    ./core/ilwisobjects/geometry/georeference/controlpoint.cpp \
    ./core/ilwisobjects/geometry/georeference/cornersgeoreference.cpp \
    ./core/ilwisobjects/geometry/georeference/ctpgeoreference.cpp \
    ./core/ilwisobjects/geometry/georeference/georefadapter.cpp \
    ./core/ilwisobjects/geometry/georeference/georeference.cpp \
    ./core/ilwisobjects/geometry/georeference/georefimplementation.cpp \
    ./core/ilwisobjects/geometry/georeference/georefimplementationfactory.cpp \
    ./core/ilwisobjects/geometry/georeference/planarctpgeoreference.cpp \
    ./core/ilwisobjects/geometry/georeference/simpelgeoreference.cpp \
    ./core/ilwisobjects/geometry/georeference/undeterminedgeoreference.cpp \
    ./core/ilwisobjects/operation/classification/featurespace.cpp \
    ./core/ilwisobjects/operation/classification/sampleset.cpp \
    ./core/ilwisobjects/operation/classification/samplestatistics.cpp \
    ./core/ilwisobjects/operation/modeller/analysispattern.cpp \
    ./core/ilwisobjects/operation/modeller/applicationmodel.cpp \
    ./core/ilwisobjects/operation/modeller/conditionNode.cpp \
    ./core/ilwisobjects/operation/modeller/executionnode.cpp \
    ./core/ilwisobjects/operation/modeller/junctionNode.cpp \
    ./core/ilwisobjects/operation/modeller/model.cpp \
    ./core/ilwisobjects/operation/modeller/modellerfactory.cpp \
    ./core/ilwisobjects/operation/modeller/operationnode.cpp \
    ./core/ilwisobjects/operation/modeller/rangejunctionnode.cpp \
    ./core/ilwisobjects/operation/modeller/rangenode.cpp \
    ./core/ilwisobjects/operation/modeller/workflow.cpp \
    ./core/ilwisobjects/operation/modeller/workflowimplementation.cpp \
    ./core/ilwisobjects/operation/modeller/workflownode.cpp \
    ./core/ilwisobjects/operation/modeller/workflowparameter.cpp \
    ./core/ilwisobjects/operation/commandhandler.cpp \
    ./core/ilwisobjects/operation/logicalexpressionparser.cpp \
    ./core/ilwisobjects/operation/numericoperation.cpp \
    ./core/ilwisobjects/operation/operation.cpp \
    ./core/ilwisobjects/operation/operationExpression.cpp \
    ./core/ilwisobjects/operation/operationhelper.cpp \
    ./core/ilwisobjects/operation/operationhelperfeatures.cpp \
    ./core/ilwisobjects/operation/operationhelpergrid.cpp \
    ./core/ilwisobjects/operation/operationmetadata.cpp \
    ./core/ilwisobjects/operation/operationoverloads.cpp \
    ./core/ilwisobjects/operation/rasterfilter.cpp \
    ./core/ilwisobjects/operation/script.cpp \
    ./core/ilwisobjects/operation/symboltable.cpp \
    ./core/ilwisobjects/operation/workflowexecutionengine.cpp \
    ./core/ilwisobjects/representation/colorlookup.cpp \
    ./core/ilwisobjects/representation/continuouscolorlookup.cpp \
    ./core/ilwisobjects/representation/palettecolorlookup.cpp \
    ./core/ilwisobjects/representation/representation.cpp \
    ./core/ilwisobjects/representation/shapelookup.cpp \
    ./core/ilwisobjects/table/attributedefinition.cpp \
    ./core/ilwisobjects/table/attributetable.cpp \
    ./core/ilwisobjects/table/basetable.cpp \
    ./core/ilwisobjects/table/columndefinition.cpp \
    ./core/ilwisobjects/table/combinationmatrix.cpp \
    ./core/ilwisobjects/table/flattable.cpp \
    ./core/ilwisobjects/table/record.cpp \
    ./core/ilwisobjects/table/selectabletable.cpp \
    ./core/ilwisobjects/table/tablemerger.cpp \
    ./core/ilwisobjects/table/tableselector.cpp \
    ./core/ilwisobjects/ilwisobject.cpp \
    ./core/ilwisobjects/ilwisobjectconnector.cpp \
    ./core/ilwisobjects/ilwisobjectfactory.cpp \
    ./core/util/bresenham.cpp \
    ./core/util/consoletranquilizer.cpp \
    ./core/util/ilwisconfiguration.cpp \
    ./core/util/ilwiscoordinate.cpp \
    ./core/util/juliantime.cpp \
    ./core/util/locker.cpp \
    ./core/util/mathhelper.cpp \
    ./core/util/range.cpp \
    ./core/util/rowcol.cpp \
    ./core/util/supportlibraryloader.cpp \
    ./core/util/tranquilizer.cpp \
    ./core/util/tranquilizerfactory.cpp \
    ./core/util/ziparchive.cpp \
    ./core/abstractfactory.cpp \
    ./core/connectorfactory.cpp \
    ./core/errorobject.cpp \
    ./core/identity.cpp \
    ./core/identityinterface.cpp \
    ./core/ilwiscontext.cpp \
    ./core/ilwistypes.cpp \
    ./core/internaldatabaseconnection.cpp \
    ./core/iooptions.cpp \
    ./core/issuelogger.cpp \
    ./core/kernel.cpp \
    ./core/module.cpp \
    ./core/oshelper.cpp \
    ./core/publicdatabase.cpp \
    ./core/user.cpp \
    ./core/version.cpp


# object_parallel_to_source (above): nmake does not create the object subfolders, so create them
# when qmake runs, one per source folder.
for(src, SOURCES) {
    srcdir = $$relative_path($$absolute_path($$dirname(src), $$_PRO_FILE_PWD_), $$_PRO_FILE_PWD_)
    objdirs *= $$clean_path($$replace(OBJECTS_DIR, \\\\, /)/$$srcdir)
}
for(d, objdirs): !exists($$d): mkpath($$d)
