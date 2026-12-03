# Arguments for the data-driven operation tests (test_80_operations.py): per operation a list of
# cases, each a tuple of the arguments for ilwis.do(operation, *args).
#   F.<name>   a fresh test object, see fixtures.FACTORIES (numraster, table, features, ...)
#   TODO(...)  an argument still to fill in; the case is skipped until then
# Entries were first made by gen_operation_cases.py, which only appends operations that are missing,
# so edit them freely. Remove a case to drop it; an empty list marks an operation as deliberately
# untested (say why in a comment).
import ilwis
from fixtures import F, TODO

CASES = {}

# abs(raster|number)
# abs(table,columnname)
CASES['abs'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# acos(raster|number)
# acos(table,columnname)
CASES['acos'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# addcolumn(table,columnname, domain))
#   1 base table: ? or table or int64
#   2 column name: string
#   3 column domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['addcolumn'] = [
    (F.table, 'newcol', F.numdomain),
]

# addrasterband(inputraster, band, mergeoptions=none|raster1|raster2|max|minmean|valid)
#   1 input rastercoverage: rastercoverage
#   2 new band(s): rastercoverage
#   3 Merge options: string
CASES['addrasterband'] = [
    (F.numraster, F.numraster, 'none'),
]

# addstrings(text1, text2)
#   1 first string: string
#   2 second string: string
CASES['addstrings'] = [
    ('foo', 'bar'),
]

# aggregateraster(inputgridcoverage,aggregationmethod=!Avg|Max|Med|Min|Prd|Sum, groupsize,changegeometry)
#   1 input rastercoverage: rastercoverage
#   2 Aggregation Method: string
#   3 Groupsize: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or string
#   4 change geometry: bool
CASES['aggregateraster'] = [
    (F.numraster, 'Avg', 3, True),
]

# aggregaterasterstatistics(inputraster,statisticalmarker=mean|variance|standarddev|totalsumsquares|skew|kurtosis|max|min|maxindex|minindex|median|sum)
#   1 input raster: rastercoverage
#   2 statistical method: string
CASES['aggregaterasterstatistics'] = [
    (F.numraster, 'mean'),
]

# aggregaterasterstatisticsbysubset(inputraster,statisticalmarker=mean|variance|standarddev|totalsumsquares|skew|kurtosis|max|min|maxindex|minindex|median|sum, startBand, endBand)
#   1 input raster: rastercoverage
#   2 statistical method: string
#   3 Start band index: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or string
#   4 End band index: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or string
CASES['aggregaterasterstatisticsbysubset'] = [
    (F.numraster3, 'mean', 0, 2),
]

# aggregation(input-table, column-name|number,column-name|number)
#   1 input table-column: ? or table
#   2 input column name or number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   3 input column name or number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
CASES['aggregation'] = [
    (F.table, 'floats', 'ints'),
]

# areanumbering(inputgridcoverage,connectivity=!4|8)
#   1 input rastercoverage: rastercoverage
#   2 Connectivity: byte
#   3 Number for UNDEF: bool
CASES['areanumbering'] = [
    (F.thematicraster, 8),
    (F.thematicraster, 4, True),
]

# asin(raster|number)
# asin(table,columnname)
CASES['asin'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# assignment(thing)
#   1 input thing: pointcoverage or linecoverage or polygoncoverage or rastercoverage
CASES['assignment'] = [
    (F.numraster,),
]

# atan(raster|number)
# atan(table,columnname)
CASES['atan'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# attributeraster(coverage,attributecolumn)
#   1 input rastercoverage: rastercoverage
#   2 attribute column: string
CASES['attributeraster'] = [
    (F.thematicraster, 'ints'),
    (F.thematicraster, 'items'),
]

# binarylogicalraster(gridcoverage1,gridcoverage2|number|boolean,logicaloperation=and|or|xor|less|lesseq|neq|eq|greater|greatereq)
#   1 input rastercoverage or number/boolean: rastercoverage or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   2 input rastercoverage or number/boolean: rastercoverage or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   3 Operator: string
CASES['binarylogicalraster'] = [
    (F.numraster, F.numraster2, 'less'),
    (F.numraster, 500, 'greatereq'),
]

# binarymathfeatures(featurecoverage1,featurescoverage2,featureoperation=!add|subtract)
#   1 first input feature coverage: pointcoverage or linecoverage or polygoncoverage
#   2 second input feature coverage: pointcoverage or linecoverage or polygoncoverage
#   3 Operator: string
CASES['binarymathfeatures'] = [
    (F.features, F.features, 'add'),
]

# binarymathraster(gridcoverage|number,gridcoverage|number,rasteroperation=!add|subtract|divide|times|mod|power)
#   1 raster or number: rastercoverage or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   2 raster or number: rastercoverage or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   3 operator: string
CASES['binarymathraster'] = [
    (F.numraster, F.numraster2, 'add'),
    (F.numraster, 2, 'times'),
    (F.numraster, F.numraster2, 'mod'),
    (F.numraster, 7, 'mod'),
]

# binarymathtable(input-table, !column-name|number,!column-name|number, !add|subtract|divide|times|mod)
#   1 input table: ? or table
#   2 input column or number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   3 input column or number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   4 operator: string
CASES['binarymathtable'] = [
    (F.table, 'ints', 'floats', 'add'),
    (F.table, 'floats', 2, 'times'),
    (F.table, 'ints', 'floats', 'mod'),
]

# buffer(coverage,distance, nQuadrantSegments, endCapStyle=!round|butt|square)
#   1 input coverage: pointcoverage or linecoverage or polygoncoverage
#   2 buffer distance: real64
#   3 quadrant segments: int32
#   4 end cap style: string
CASES['buffer'] = [
    (F.features, 1.0, 3, 'round'),
]

# ceil(raster|number)
# ceil(table,columnname)
CASES['ceil'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# classifcation(type,multibandraster,sampleraster,widen-factor|threshold-distance)
#   1 Type: string
#   2 Multiband raster: rastercoverage
#   3 Training set: rastercoverage
#   4 widen-factor|threshold-distance|prior-probability table: ? or table or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   5 prior-probability column: string
#   6 threshold-distance: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['classification'] = [
    # the training set must hold sample values inside the feature space of the bands; F.numraster3 + F.thematicraster gives 'Sample set index(es) out of bounds'
    (TODO('multiband raster with byte values'), 'mindist', TODO('matching training raster')),
]

# clusterraster(inputraster,numberOfCluster[,createAttributeTable]]
#   1 input raster: rastercoverage
#   2 number of clusters: byte or uint16 or uint32 or uint64
#   3 create attribute table: bool
CASES['clusterraster'] = [
    (F.numraster, 3, True),
]

# columnunaryoperation(input-table, column-name|number, Avg|Max|Med|Min|Pred|Std|Sum[,output-column-name])
#   1 input table-column: ? or table
#   2 input column name or number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   3 operator: string
#   4 output column: string
CASES['columnunaryoperation'] = [
    (F.table, 'floats', 'avg'),
    (F.table, 'ints', 'max', 'maxints'),
]

# compare(firstvalue,operator=!equals|notequals|greatherthan|lessthan|greaterorequal|lessorequal,secondvalue)
#   1 first value: bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   2 operator: string
#   3 second value: bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
CASES['compare'] = [
    (3, '<', 5),
    ('a', '==', 'a'),
    (3, 'greater or equal', 5),
    (5, '>=', 5),
    (3, 'lessorequal', 5),
    (6, 'greaterthan', 5),
    ('a', 'notequals', 'b'),
]

# connect(url)
#   1 input url: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or workflow or script or model or combinationmatrix
CASES['connect'] = [
    (F.numraster,),
]

# convertcolumndomain(inputtable,columnname,targetdomaintype=!identifier|thematic|time|float|integer|color, domain-name)
#   1 input table/coverage: pointcoverage or linecoverage or polygoncoverage or rastercoverage or ? or table
#   2 Column: string
#   3 target domain type: string
#   4 domain name: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['convertcolumndomain'] = [
    (F.table, 'strings1', 'thematic', 'cv_dom1'),
    (F.table, 'strings2', 'integer', 'cv_dom2'),
    (F.thematicraster, 'ints', 'integer', 'cv_dom3'),
    (F.table, 'strings2', 'float', 'cv_dom4'),
]

# coord2pixel(datatype=rastercoverage|georef,Coordinate)
#   1 input rastercoverage or georeference: rastercoverage or georeference
#   2 source coordinate: metriccoordinate or latlon
CASES['coord2pixel'] = [
    (F.numraster, '15 40'),
    (F.numraster, ilwis.Coordinate(15, 40)),
]

# coordinate(x,y[,z])
#   1 x: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   2 y: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   3 z: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['coordinate'] = [
    (3, 3, 3),
]

# copycolumn(sourcetable,sourcecolumn, targettable, targetcolumn, sourceKey, targetKey))
#   1 source table: ? or table
#   2 source column: string
#   3 target table: ? or table
#   4 target column: string
#   5 primary source key: string
#   6 primary target key: string
CASES['copycolumn'] = [
    (F.table, 'strings1', F.keyedtable, 'morestrings', '?', '?'),
    (F.table, 'floats', F.table, 'floats2', '?', '?'),
    (F.keyedtable, 'items', F.table, 'items2', '?', '?'),
]

# cos(raster|number)
# cos(table,columnname)
CASES['cos'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# cosh(raster|number)
# cosh(table,columnname)
CASES['cosh'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# createcoundsonlycsy(minx, miny, maxx, maxy)
#   1 Min x: real64
#   2 Min y: real64
#   3 Max x: real64
#   4 Max y: real64
#   5 Description: string
CASES['createboundsonlycsy'] = [
    (0, 25, 30, 60, 'bounds csy'),
]

# createcombinationmatrix(domainxaxis,domainyaxis,domaincombos, xaxisvalues,yaxisvalues,combovalues)
#   1 X Axis Domain: numericdomain or itemdomain or ? or colordomain or textdomain
#   2 Y Axis Domain: numericdomain or itemdomain or ? or colordomain or textdomain
#   3 Combo Domain: numericdomain or itemdomain or ? or colordomain or textdomain
#   4 X Axis values: string
#   5 Y Axis values: string
#   6 Combo values: string
#   7 Description: string
CASES['createcombinationmatrix'] = [
    (F.itemdomain, F.itemdomain, F.itemdomain, 'grass|stone', 'water|houses', 'grass|water|grass|grass|houses|stone|stone|water|water|stone|houses|houses', 'test matrix'),
]

# createcornersgeoreference(minx, miny, maxx, maxy, pixelsize,coordinatesystem,centerofpixels,description)
#   1 Min x: real64
#   2 Min y: real64
#   3 Max x: real64
#   4 Max y: real64
#   5 Pixel size: real64
#   6 Coordinate system: conventionalcoordinatesystem or ? or boundsonlycoordinatesystem
#   7 Center of Pixels: bool
#   8 Description: string
CASES['createcornersgeoreference'] = [
    (0, 25, 30, 60, 1.0, F.csy, True, 'corners grf'),
    (0, 25, 30, 60, 1.0, 'code=epsg:4326', False, 'corners grf'),
]

# createfeaturecoverage(coordinatesystem, coveragelist,stackdomain,stackdefinition,mergelayers
#   1 Coordinate system: conventionalcoordinatesystem or ? or boundsonlycoordinatesystem
#   2 Feature coverages: string
#   3 Stack domain: numericdomain or itemdomain or ? or colordomain or textdomain
#   4 Stack definition: string
#   5 Merge Layers: bool
CASES['createfeaturecoverage'] = [
    (F.csy, F.features, F.itemdomain, 'grass', True),
    (F.csy, F.features, 'count', '1', False),
]

# createidentifierdomain(itemdefintion, strict,description[,parentdomain])
#   1 Item defintion: string
#   2 Strictness: bool
#   3 Description: string
#   4 Parent domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['createidentifierdomain'] = [
    ('a|b|c', True, 'id domain'),
    ('grass|stone', True, 'id domain', F.itemdomain),
]

# createintervaldomain(intervaldefinition, resolution, strict,description[,parentdomain])
#   1 Item defintion: string
#   2 Resolution: real64
#   3 Strictness: bool
#   4 Description: string
#   5 Parent domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['createintervaldomain'] = [
    ('low|0|10|L|low values|high|11|20|H|high values', 1.0, True, 'interval domain'),
]

# createitemrepresentation(basedomain, items)
#   1 Base domain: string
#   2 Item String: string
CASES['createitemrepresentation'] = [
    (F.itemdomain, 'grass|green|stone|gray|houses|red|water|blue'),
]

# createnumericdomain(min,max,resolution, strict,description[,parentdomain]))
#   1 Minimum value: real64
#   2 Maximum value: real64
#   3 Resolution: real64
#   4 Strictness: bool
#   5 Description: string
#   6 Parent domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['createnumericdomain'] = [
    (0, 100, 1, True, 'numeric domain'),
    (0, 100, 1, True, 'numeric domain', F.numdomain),
]

# createpalettedomain(itemdefintion, strict,description[,parentdomain])
#   1 Item defintion: string
#   2 Strictness: bool
#   3 Description: string
#   4 Parent domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['createpalettedomain'] = [
    ('red,green,#0000ff', True, 'palette domain'),
]

# createprojectedcoordinatesystem(projectionname,projection parameters,ellipsoid[,datumshifts][,envelope])
#   1 Projection name: string
#   2 Projection Parameters: string
#   3 Ellipsoid name: string
#   4 Datum shifts: string
#   5 Envelope: string
CASES['createprojectedcoordinatesystem'] = [
    (32631,),
    ('Mercator', 'false easting=0,false northing=0,central meridian=0,latitude of true scale=0', 'ilwis://system/ellipsoids/WGS84'),
    ('Mercator', 'false easting=0,false northing=0,central meridian=0,latitude of true scale=0', 'ilwis://system/ellipsoids/WGS84', '0,0,0'),
]

# createrastercoverage(georeference, domain,bands,stackdomain=positiveInteger, stack-defintion=1..,auto-resample)
# createrastercoverage(georeference, empty=!true|false)
CASES['createrastercoverage'] = [
    (F.georef, 'value', F.numraster, 'count', '1', False),
    (F.georef, 'value', 'default', 'count', '1', False),
    (F.georef, False),
    (F.numraster, False),
]

# createtable(columns))
#   1 column definitions: string
CASES['createtable'] = [
    ('a|value|b|count|c|integer',),
]

# createthematicdomain(itemdefintion, strict,description[,parentdomain])
#   1 Item definition: string
#   2 Strictness: bool
#   3 Description: string
#   4 Parent domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['createthematicdomain'] = [
    ('grass|G|green stuff|stone|S|rocks', True, 'thematic domain'),
    ('grass|stone', True, 'sub domain', F.itemdomain),
]

# createtimedomain(min,max,resolution, description)
#   1 Minimum value: string
#   2 Maximum value: string
#   3 Resolution: string
#   4 Description: string
CASES['createtimeddomain'] = [
    ('2014-01-01', '2014-12-31', 'P1D', 'time domain'),
]

# createtimeintervaldomain(intervaldefinition, resolution,description)
#   1 Item defintion: string
#   2 Resolution: string
#   3 Description: string
CASES['createtimeintervaldomain'] = [
    ('q1|2014-01-01|2014-03-31|Q1|first quarter|q2|2014-04-01|2014-06-30|Q2|second quarter', 1, 'time interval domain'),
]

# createvaluerepresentation(basedomain, items, relative, steps)
#   1 Base domain: string
#   2 Item String: string
#   3 Relative: bool
#   4 Steps: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
CASES['createvaluerepresentation'] = [
    (F.numdomain, '0:50|red|yellow;50:100|yellow|green', True, 10),
]

# cross(raster1, raster2, undefhandling=!ignoreundef|ignoreundef1 | ignoreundef2 | dontcare)
#   1 first rastercoverage: rastercoverage
#   2 second rastercoverage: rastercoverage
#   3 undef handling: string
CASES['cross'] = [
    (F.numraster, F.numraster, 'ignoreundef'),
]

# crossrasterclassification(inputraster1,inputraster2, combinationmatrix)
#   1 x - input raster: rastercoverage
#   2 y - input raster: rastercoverage
#   3 Combo matrix: combinationmatrix
CASES['crossrasterclassification'] = [
    # needs a combination matrix object, which ilwis.do can't return to Python (createcombinationmatrix)
]

# crosswithraster(raster1, raster2, undefhandling=!ignoreundef|ignoreundef1 | ignoreundef2 | dontcare)
#   1 first rastercoverage: rastercoverage
#   2 second rastercoverage: rastercoverage
#   3 undef handling: string
CASES['crosswithraster'] = [
    (F.numraster, F.numraster, 'ignoreundef'),
]

# densifyraster(raster, factor, interpolation=!nearestneighbour | bilinear | bicubic)
#   1 input raster: rastercoverage
#   2 enlargement factor: real64
#   3 interpolation method: string
CASES['densifyraster'] = [
    (F.numraster, 1.0, 'nearestneighbour'),
]

# distanceraster(raster, weightraster)
#   1 input raster: rastercoverage
#   2 weight raster: rastercoverage
CASES['distanceraster'] = [
    (F.numraster, F.numraster),
]

# exp(raster|number)
# exp(table,columnname)
CASES['exp'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# floor(raster|number)
# floor(table,columnname)
CASES['floor'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# gridding(coordinatesystem,top-coordinate,x-cell-size, y-cell-size, horizontal-cells, vertical-cells)
#   1 coordinate-system: conventionalcoordinatesystem or ? or boundsonlycoordinatesystem
#   2 top corner: metriccoordinate or latlon
#   3 X cell size: real64
#   4 Y cell size: real64
#   5 Horizontal cells: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   6 Vertical cells: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
CASES['gridding'] = [
    (F.csy, ilwis.Coordinate(0, 60), 1.0, 1.0, 3, 3),
]

# groupby(inputtable,aggregationColumn, aggregationMethod=!sum|average|maximum|minimum|predominant|last|first)
#   1 input table: ? or table
#   2 group column: string
#   3 aggregation method: string
CASES['groupby'] = [
    (F.table, 'items', 'sum'),
    (F.table, 'items', 'average'),
]

# iffeature(featurecoverage,outputchoicetrue, outputchoicefalse)
#   1 input featurecoverage: pointcoverage or linecoverage or polygoncoverage
#   2 true choice: pointcoverage or linecoverage or polygoncoverage or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   3 false choice: pointcoverage or linecoverage or polygoncoverage or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
CASES['iffeature'] = [
    (F.features, 1, 0),
]

# iffraster(rastercoverage,outputchoicetrue,outputchoicefalse)
#   1 input rastercoverage: rastercoverage
#   2 first input raster coverage or number: rastercoverage or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
#   3 second input raster coverage or number: rastercoverage or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
CASES['iffraster'] = [
    (F.boolraster, F.numraster, F.numraster2),
    (F.boolraster, 1, 0),
    (F.boolraster, 'true', 'false'),
    (F.boolraster, True, False),  # Python True: compared case-sensitively in ifoperation.cpp
]

# ilwisremotecatalog(host, port[,username, password])
#   1 host address: string
#   2 port number: byte or uint16 or uint32 or uint64
#   3 username: string
#   4 password: string
CASES['ilwisremotecatalog'] = [
    ('localhost', 8080),
    ('localhost', 8080, 'u', 'p'),
]

# iscompatible(firstvalue,secondvalue,georeference|coordinatesystem|domain|raster|featurecoverage|table)
#   1 first value: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or workflow or script or model or combinationmatrix
#   2 second value: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or workflow or script or model or combinationmatrix
#   3 object role: string
CASES['iscompatible'] = [
    (F.georef, F.georef, 'georeference'),
    (F.csy, F.csy, 'coordinatesystem'),
    (F.numraster, F.numraster, 'rastercoverage'),
    (F.numraster, F.numraster3, 'rastercoverage'),   # 3 bands: not compatible
    (F.features, F.features, 'featurecoverage'),
    (F.table, F.table, 'table'),
    (F.table, F.keyedtable, 'table'),
]

# joinattributes(base-table,column-name,ret-column, input-table, column-name, ret-columns)
#   1 table/ coverage: pointcoverage or linecoverage or polygoncoverage or rastercoverage or ? or table
#   2 input column name: string
#   3 retained columns: string
#   4 foreign table: ? or table
#   5 foreign column name: string
#   6 retained column: string
CASES['joinattributes'] = [
    (F.table, 'items', '?', F.keyedtable, 'items', '?'),
    (F.table, 'items', 'ints,floats', F.keyedtable, 'items', '?'),
]

# junction(FirstValue, SecondValue, Type=!RasterCoverage|FeatureCoverage|Number|String|Table|Boolean)
#   1 first value: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   2 second value: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   3 type: string
CASES['junction'] = [
    ('a', 'b', 'String'),
    ('?', 'b', 'String'),
]

# line2polygon(inputfeatures)
#   1 input lines: pointcoverage or linecoverage or polygoncoverage
CASES['line2polygon'] = [
    (F.features,),
]

# line2raster(inputlinecoverage,targetgeoref )
#   1 input featurecoverage: linecoverage
#   2 input georeference: georeference
CASES['line2raster'] = [
    (F.lines, F.georef),
]

# linearrasterfilter(raster1, linearfiltername)
#   1 rastercoverage: rastercoverage
#   2 filter definition: string
CASES['linearrasterfilter'] = [
    (F.numraster, 'average'),
    (F.numraster, 'laplace3x3'),
    (F.numraster, 'code=1 1 1 1 1 1 1 1 1'),
]

# linearstretch(raster,percentage) | linearstretch(raster,percentage,minout,maxout) | linearstretch(raster,minin,maxin) | linearstretch(raster,minin,maxin,minout,maxout)
#   1 rastercoverage to stretch: rastercoverage
#   2 percentage|number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time or numericinterval or timeinterval
#   3 number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time or numericinterval or timeinterval
#   4 number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time or numericinterval or timeinterval
#   5 number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time or numericinterval or timeinterval
CASES['linearstretch'] = [
    (F.numraster, 5),
    (F.numraster, 100, 1500),
    (F.numraster, 5, 0, 100),
    (F.numraster, 100, 1500, 0, 255),
]

# ln(raster|number)
# ln(table,columnname)
CASES['ln'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# log10(raster|number)
# log10(table,columnname)
CASES['log10'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# lookupindex(raster, testraster, operator=!smaller|smallerequal|equal|notequal|greater|greaterequal)
#   1 rastercoverage: rastercoverage
#   2 test raster: rastercoverage
#   3 operator: string
CASES['lookupindex'] = [
    (F.numraster, F.numraster, 'smaller'),
]

# mannKendallSignificanceTest(raster,domain)
#   1 Multi-band raster: rastercoverage
#   2 Interval domain: numericdomain or itemdomain or ? or colordomain or textdomain
CASES['mannkendallsignificancetest'] = [
    (F.numraster3, F.trenddomain),
]

# mapcalc(expression,gridcoverage|number)
# mapcalc(expression,gridcoverage|number,gridcoverage|number)
# mapcalc(expression,gridcoverage|number,gridcoverage|number,gridcoverage|number)
# mapcalc(expression,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number)
# mapcalc(expression,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number)
# mapcalc(expression,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number,gridcoverage|number)
CASES['mapcalc'] = [
    ('@1+1', F.numraster),
    ('@1*@2', F.numraster, F.numraster2),
    ('iff(@1>@2, @1, @2)', F.numraster, F.numraster2),
    ('@1+@2+@3', F.numraster, F.numraster, F.numraster),
    ('max(@1,@2)+min(@3,@4)', F.numraster, F.numraster2, F.numraster, F.numraster2),
    ('@1+@2+@3+@4+@5', F.numraster, F.numraster, F.numraster, F.numraster, F.numraster),
    ('@1+@2+@3+@4+@5+@6', F.numraster, F.numraster, F.numraster, F.numraster, F.numraster, F.numraster),
    ('sqrt(@1)', F.numraster3),
    ('@1 >= 1000', F.numraster),
]

# MapFillSinks(inputraster,method=fill|cut)
#   1 input raster DEM: rastercoverage
#   2 fill method: string
CASES['MapFillSinks'] = [
    (F.hydropitdem, 'fill'),
    (F.hydropitdem, 'cut'),
    (F.hydrodem, 'fill'),        # no sinks: unchanged
]

# MapFlowAccumulation(inputraster)
#   1 rastercoverage: rastercoverage   (a flow direction raster)
CASES['MapFlowAccumulation'] = [
    (F.flowdir,),
]

# MapFlowDirection(inputraster,method=slope|height,useparalleldrainagecorrection=yes|no)
#   1 rastercoverage: rastercoverage
#   2 method definition: string
#   3 Parallel drainage correction algorithm: string
CASES['MapFlowDirection'] = [
    (F.hydrodem, 'slope', 'no'),
    (F.hydrodem, 'slope', 'yes'),
    (F.hydrodem, 'height', 'no'),
]

# The rest of the Hydroflow chain on the Y-shaped valley (fixtures.py); test_75_hydroflow.py
# checks the results against numpy.
# ExtractDrainageUseThresholdValue(FlowAccumulationRaster,thresholdval)
CASES['ExtractDrainageUseThresholdValue'] = [
    (F.flowacc, 5),
    (F.flowacc, 3),
]

# DrainageNetworkOrdering(DEMmap,FlowDiractionmap,DrainageNetworkmap,MinimumDrainageLength)
CASES['DrainageNetworkOrdering'] = [
    (F.hydrodem, F.flowdir, F.drainage, 0),
]

# MapCatchmentExtraction(DrainageNetworkOrderingMap,FlowDiractionMap)
CASES['MapCatchmentExtraction'] = [
    (F.ordering, F.flowdir),
]

# ExtractDrainageUseThresholdRaster(FlowAccumulationRaster,StreamThresholdRaster,FlowDirectionRaster)
CASES['ExtractDrainageUseThresholdRaster'] = [
    (F.flowacc, F.thresholdraster, F.flowdir),
]

# MapOverlandFlowLength(DrainageNetworkOrderMap,FlowDiractionMap)
CASES['MapOverlandFlowLength'] = [
    (F.ordering, F.flowdir),
]

# internalrelief(inputraster,filtersize)
CASES['InternalRelief'] = [
    (F.hydrodem, 3),
    (F.hydrodem, 5),
]

# variablethreshold(inputraster,filtersize,NrOfClasses,UpperBounds_and_ThresholdVals)
CASES['VariableThresholdComputation'] = [
    (F.hydrodem, 3, 2, '10,4,1000,8'),
]

# MapCatchmentMerge(DrainageNetworkOrderMap,FlowDiractionMap,FlowaccumulationMap,DEM,StreamOrderSystem,StreamOrderValue[,DrainageSegmentMap])
CASES['MapCatchmentMergeWithStreamOrder'] = [
    (F.ordering, F.flowdir, F.flowacc, F.hydrodem, 'strahler', 1, F.segments),
    (F.ordering, F.flowdir, F.flowacc, F.hydrodem, 'strahler', 2, F.segments),
    (F.ordering, F.flowdir, F.flowacc, F.hydrodem, 'shreve', 2),      # without the segment lines
]

# MapCatchmentMerge(DrainageNetworkOrderMap,FlowDiractionMap,FlowaccumulationMap,DEM,OutletPointMap,IncludeUndefinedPixels[,DrainageSegmentMap])
CASES['MapCatchmentMergeWithOutlet'] = [
    (F.ordering, F.flowdir, F.flowacc, F.hydrodem, F.outletpoints, 'no', F.segments),
]

# mastergeoref(targetgeoref)
#   1 georeference: rastercoverage or georeference
CASES['mastergeoreference'] = [
    (F.numraster,),
]

# mirrorrotateraster(inputraster,mirrortype=mirrhor | mirrvert | mirrdiag | transpose | rotate90 | rotate180 | rotate270)
#   1 input raster: rastercoverage
#   2 transpose method: string
CASES['mirrorrotateraster'] = [
    (F.numraster, 'mirrhor'),
]

# movingaverage(inputpointmap,attribute,invDist | linear,exp,limDist,georef| xsize[,ysize])
#   1 input featurecoverage: pointcoverage
#   2 attribute: string
#   3 weight function: string
#   4 weight exponent: real64
#   5 Limiting distance: real64
#   6 input georeference or x size: georeference or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   7 input y size: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
CASES['movingaverage'] = [
    (F.features, 'floats', 'invdist', 1.0, 10.0, F.georef),
    (F.features, 'ints', 'linear', 1.0, 5.0, F.georef),
]

# normalizerelativedem(inputrelativedem,inputcatchment)
#   1 DEM: rastercoverage
#   2 Catchment map: polygoncoverage
CASES['normalizerelativedem'] = [
    (F.relativedem, F.catchmentpolygons),
]

# number2string(number)
#   1 Number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['number2string'] = [
    (3,),
]

# numbercondition(FirstValue, Condition=!greater than|smaller than|greater or equals|smaller or equals|equals|not equals, SecondValue)
#   1 first number value: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   2 the condition: string
#   3 second number value: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['numbercondition'] = [
    (3, 'greater than', 3),
]

# percentilegroups(inputraster, distributionGroups, sizeControlGroup)
#   1 input rastercoverage: rastercoverage
#   2 Dsitribution groups: string
#   3 Control group count: byte or uint16 or uint32 or uint64
CASES['percentilegroups'] = [
    (F.numraster3, '25,50,75', 2),
]

# percentilegroupscolumn(inputraster, distributionGroups, sizeControlGroup,yes|!no)
#   1 input table: ? or table
#   2 value column: string
#   3 distribution groups: string
#   4 Create new table: bool
CASES['percentilegroupscolumn'] = [
    (F.table, 'floats', '25,50,75', True),
    (F.table, 'ints', '50', 'no'),
]

# pixel(x,y[,z])
#   1 x: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   2 y: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   3 z: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['pixel'] = [
    (3, 3, 3),
]

# pixel2coord(datatype=rastercoverage|georef,Pixel)
#   1 input rastercoverage or georeference: rastercoverage or georeference
#   2 source pixel: pixel
CASES['pixel2coord'] = [
    (F.numraster, ilwis.Pixel(3, 4)),
]

# point2raster(inputpointmap,targetgeoref | xsize[,ysize])
#   1 input featurecoverage: pointcoverage
#   2 input georeference or x size: georeference or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   3 input y size: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
CASES['point2raster'] = [
    (F.features, F.georef),
    (F.features, 15, 12),
]

# pointrastercrossing(inputpointmap, inputgridcoverage)
#   1 intersecting point coverage: pointcoverage
#   2 input rastercoverage: rastercoverage
#   3 prefix: string
CASES['pointrastercrossing'] = [
    (F.features, F.numraster, 'px'),
]

# polygon2line(inputfeatures, usesingleid=true)
#   1 input polygons: pointcoverage or linecoverage or polygoncoverage
#   2 single id: bool
CASES['polygon2line'] = [
    (F.features, True),
]

# polygon2raster(input-polygonmap,targetgeoref)
#   1 input featurecoverage: polygoncoverage
#   2 input georeference: georeference
CASES['polygon2raster'] = [
    (F.features, F.georef),
]

# property(ilwisobject,property=!name|xsize|ysize|zsize|rows|columns|type|valuetype|featurecount|pointcount|linecount|polygoncount|pixelcount|domain|projection|ellipsoid|url|rawurl|min|max)
# property(systemproperty=workingcatalog)
CASES['property'] = [
    (F.numraster, 'xsize'),
    (F.table, 'columncount'),   # not 'name': names are generated
    (F.numraster, 'max'),
    ('workingcatalog',),
]

# range(number|string|band|polygon|line|point|feature|record,container)
#   1 RangeOperation variable: string
#   2 Data container: pointcoverage or linecoverage or polygoncoverage or rastercoverage or ? or table or string
CASES['range'] = [
    ('number', F.table),
]

# rankorderrasterfilter(raster1, filtername [,columns,rows,index]
#   1 rastercoverage: rastercoverage
#   2 filter name: string
#   3 number of columns: uint32
#   4 number of rows: uint32
#   5 index: uint32
CASES['rankorderrasterfilter'] = [
    (F.numraster, 'median3x3'),
    (F.numraster, 'median5x5'),
    (F.numraster, 'minimum3x3'),
    (F.numraster, 'maximum3x3'),
    (F.numraster, 'median', 3, 3),      # user-defined size, rank defaults to the median
    (F.numraster, 'median', 3, 3, 4),
    (F.numraster, 'median', 5, 3, 0),   # 5 columns, 3 rows, smallest value
]

# raster2point(inputraster)
# ?
CASES['raster2point'] = [
    (F.numraster,),
]

# raster2polygon(inputraster)
#   1 input rastercoverage: rastercoverage
#   2 Connectivity: byte
#   3 Smooth: bool
CASES['raster2polygon'] = [
    (F.thematicraster, 8),
    (F.thematicraster, 4, True),
]

# rasterband(raster,stackindex)
#   1 input raster: rastercoverage
#   2 band(s): signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or string or date or time
CASES['rasterband'] = [
    (F.numraster3, 1),
    (F.numraster3, '0..1'),
    (F.numraster3, '0,2'),
]

# gridsize(rastercoverage,dimension=xsize|ysize|zsize)
#   1 rastercoverage: rastercoverage
#   2 dimension: string
CASES['rastersize'] = [
    (F.numraster, 'xsize'),
]

# rasvalue(inputgridcoverage,x,y,[,z])
#   1 input rastercoverage: rastercoverage
#   2 column: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   3 row: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   4 band number: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64
#   5 ?: ?
#   6 ?: ?
#   7 ?: ?
CASES['rastervalue'] = [
    # 3 or 4 parameters (rasvalue.cpp had setInParameterCount({3|4}), i.e. 7; fixed to {3,4}).
    # The result is a scalar, which ilwis.do doesn't return, so only "doesn't fail" is checked.
    (F.numraster, 3, 4),
    (F.numraster3, 3, 4, 1),
]

# relativedem(inputdemcoverage,inputflowdircoverage,inputisdrain)
#   1 DEM: rastercoverage
#   2 Flow direction: rastercoverage
#   3 Drainage map: rastercoverage
CASES['relativedem'] = [
    (F.hydrodem, F.flowdir, F.drainage),
]

# resample(inputgridcoverage,targetgeoref,interpolation=nearestneighbour|bilinear|!bicubic)
#   1 input rastercoverage: rastercoverage
#   2 target georeference: georeference
#   3 Resampling method: string
CASES['resample'] = [
    (F.numraster, F.georef, 'bicubic'),
]

# saveas(inputobject,url,outputformat, outputprovider)
#   1 Input object: pointcoverage or linecoverage or polygoncoverage or rastercoverage or ? or table or workflow
#   2 Output url: string
#   3 Format: string
#   4 Provider: string
CASES['saveas'] = [
    # a relative path is resolved against the working catalog (a temporary folder)
    (F.numraster, 'saveas_out.tif', 'GTiff', 'gdal'),
]

# script file|script scriptline(,scriptline)*
#   1 input script file: string or file
CASES['script'] = [
    ('a=addstrings("x","y")',),
]

# selection(coverage,selection-definition)
# selection(featurecoverage,selection-definition)
# selection(table,selection-definition)
CASES['selection'] = [
    (F.numraster, 'pixelvalue > 1000'),
    (F.numraster, 'boundingbox(3 4, 8 10)'),
    (F.numraster, 'pixelvalue > 1000 with: boundingbox(3 4, 8 10)'),
    (F.features, 'envelope(20 35, 33 65)'),
    (F.features, 'ints == 7120 with: polygon((20 35, 20 62, 28 61, 33 28, 20 35))'),
    (F.table, 'attribute=ints'),
    (F.table, 'recordrange=0,3'),
]

# serviceobject(ilwisobject,aspect=!georeference|domain|coordinatesystem|projection|ellipsoid)
#   1 input object: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or workflow or script or model or combinationmatrix
#   2 Requested Aspect value: string
CASES['serviceobject'] = [
    (F.numraster, 'georeference'),
    (F.numraster, 'domain'),
    (F.csy, 'ellipsoid'),
]

# setattributetable(inputtable, raster, primarykey)
#   1 input table: ? or table
#   2 coverage: rastercoverage
#   3 key column: string
CASES['setattributetable'] = [
    (F.keyedtable, F.thematicraster, 'items'),
]

# stackminmaxpick(raster1, attribute=Pixel value, representation
#   1 rastercoverage: rastercoverage
#   2 atribute: string
#   3 Representation: representation
CASES['setrepresentation'] = [
    (F.numraster, 'Pixel value', 'code=rpr:greyscale'),
    (F.thematicraster, 'ints', 'code=rpr:pseudo'),
]

# setvaluerange(objectname,min,max,resolution)
#   1 input object: rastercoverage
#   2 minimum: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   3 maximum: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
#   4 resolution: signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or date or time
CASES['setvaluerange'] = [
    (F.numraster, 3, 3, 3),
]

# setvariable(value)
#   1 value: string
CASES['setvariable'] = [
    ('hello',),
]

# setworkingcatalog(url)
#   1 Location working catalog: string
CASES['setworkingcatalog'] = [
    (F.workingcatalog,),  # sets the current one again, so other tests aren't affected
]

# sgn(raster|number)
# sgn(table,columnname)
CASES['sgn'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# sin(raster|number)
# sin(table,columnname)
CASES['sin'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# sinh(raster|number)
# sinh(table,columnname)
CASES['sinh'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# sliceraster(inputgridcoverage, IntervalDomain)
#   1 input rastercoverage: rastercoverage
#   2 Numeric Item domain: itemdomain
CASES['sliceraster'] = [
    (F.numraster, F.sliceintervals),
]

# contains(featurecoverage,geometries,contains|covers|coveredBy|touches|intersects|disjoint|within|equals|crosses|overlaps)
#   1 feature coverage: pointcoverage or linecoverage or polygoncoverage
#   2 Geometries: pointcoverage or linecoverage or polygoncoverage or string
#   3 Relation: string
CASES['spatialrelation'] = [
    (F.features, 'POLYGON((0 30,25 30,25 60,0 60,0 30))', 'intersects'),
    (F.features, F.features, 'intersects'),
]

# sqrt(raster|number)
# sqrt(table,columnname)
CASES['sqrt'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# stackminmaxpick(raster1, minimum|maximum
#   1 rastercoverage: rastercoverage
#   2 filter type: string
CASES['stackminmaxpick'] = [
    (F.numraster3, 'maximum'),
    (F.numraster3, 'minimum'),
]

# stringfind(source,searchtext,[,begin])
#   1 input string: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   2 search string: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   3 start_index: int32
CASES['stringfind'] = [
    ('hello world', 'o'),
    ('hello world', 'o', 5),
]

# StringReplace(source,searchtext,replacetext)
#   1 input string: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   2 search string: string
#   3 replace string: string
CASES['stringreplace'] = [
    ('hello', 'l', 'L'),
]

# stringsub(source,begin,[,end])
#   1 input string: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   2 begin: int32
#   3 end: int32
CASES['stringsub'] = [
    ('hello world', 0, 5),
    ('hello', 2),
]

# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn)
# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn, inputcolumn)
# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn, inputcolumn, inputcolumn)
# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn, inputcolumn, inputcolumn, inputcolumn)
# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn, inputcolumn, inputcolumn, inputcolumn, inputcolumn)
# tabcalc(expression,inputtable,outputcolumn,yes|!no, inputcolumn, inputcolumn, inputcolumn, inputcolumn, inputcolumn, inputcolumn)
CASES['tabcalc'] = [
    ('@1+@2', F.table, 'sum12', True, 'ints', 'floats'),
    ('@1*@2', F.table, 'times2', 'no', 'floats', 2),
    ('@1+@2+@3', F.table, 'sum3', True, 'ints', 'floats', 'intt'),
]

# tablevalue(inputtable,columnname,recordnr)
# tablevalue(inputtable,primarycolumnname,primarykeyvalue, valuecolumn)
CASES['tablevalue'] = [
    (F.table, 'ints', 2),
    (F.table, 'items', 'stone', 'floats'),
]

# tan(raster|number)
# tan(table,columnname)
CASES['tan'] = [
    (F.numraster,),
    (F.table, 'ints'),
]

# testoperation(raster1, raster2)
#   1 input raster1: rastercoverage
#   2 input raster2: rastercoverage
CASES['testoperation'] = [
    # a development dummy, not part of the API
]

# text2output(text[,text])
#   1 input string: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
#   2 filename or path: pointcoverage or linecoverage or polygoncoverage or rastercoverage or numericdomain or itemdomain or ? or colordomain or textdomain or conventionalcoordinatesystem or ? or boundsonlycoordinatesystem or ellipsoid or projection or ? or table or representation or georeference or singleoperation or catalog or envelope or boundingbox or rastersize or geodeticdatum or bool or signedbyte or byte or uint16 or int16 or uint32 or int32 or uint64 or int64 or real32 or real64 or valuerange or string or date or time or metriccoordinate or pixel or binary or file or url or thematicclass or namedidentifier or indexidentifier or numericinterval or timeinterval or palettecolor or color or sampleset or catalogview or collection or array or workflow or ? or latlon or column or script or model or combinationmatrix or ? or chart
CASES['text2output'] = [
    ('hello',),
    ('a', 'b'),
]

# timesat(inputgridcoverage,iterationcount,upperenvelop,fitlastiteration,extendwindow)
#   1 Input rastercoverage: rastercoverage
#   2 Iteration count: string
#   3 Upper envelop: bool
#   4 Fit last iteration: bool
#   5 Extend moving window: bool
CASES['timesat'] = [
    (F.numraster3, 2, 'no', 'no', 'no'),
    (F.numraster3, 2, True, False, False),
]

# transformcoordinates(inputfeaturemap, csydefintion)
#   1 Source feature coverage: pointcoverage or linecoverage or polygoncoverage
#   2 coordinate system definition: string
# deliberately untested: a stub (prepare() logs 'not implemented'; keyword 'internal')
CASES['transformcoordinates'] = None

# zonalstatisticsraster(raster1, raster2, table, column, method=!average|sum|max|min)
#   1 Data rastercoverage: rastercoverage
#   2 Zonal rastercoverage: rastercoverage
#   3 Zonal table: ? or table
#   4 Zonal column: string
#   5 Aggregation Method: string
CASES['zonalstatisticsraster'] = [
    (F.numraster, F.thematicraster, F.keyedtable, 'items', 'average'),
    (F.numraster, F.thematicraster, F.keyedtable, 'items', 'max'),
]

# zonalstatisticstable(raster1, raster2, table, column, method=!average|sum|max|min)
#   1 Data rastercoverage: rastercoverage
#   2 Zonal rastercoverage: rastercoverage
#   3 Zonal table: ? or table
#   4 Zonal column: string
#   5 Aggregation Method: string
CASES['zonalstatisticstable'] = [
    (F.numraster, F.thematicraster, F.keyedtable, 'items', 'average'),
    (F.numraster, F.thematicraster, F.keyedtable, 'items', 'sum'),
]
