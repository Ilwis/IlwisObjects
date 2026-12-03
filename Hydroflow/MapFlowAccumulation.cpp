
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
#include <QVariant>
#include "errmessages.h"
#include "ilwistypes.h"
#include "box.h"
#include "ilwisobject.h"
#include "datadefinition.h"
#include "ilwis.h"
#include "kernel.h"
#include "operationExpression.h"
#include "operation.h"
#include "kernelmessages.h"
#include "operationhelpergrid.h"
#include "numericrange.h"
#include "mastercatalog.h"
#include "location.h"
#include "symboltable.h"
#include "pixeliterator.h"
#include "MapFlowAccumulation.h"

using namespace Ilwis;
using namespace Hydroflow;

REGISTER_OPERATION(MapFlowAccumulation)

MapFlowAccumulation::MapFlowAccumulation() = default;


MapFlowAccumulation::MapFlowAccumulation(quint64 metaid, const Ilwis::OperationExpression& expr) : OperationImplementation(metaid, expr)
{

}

bool MapFlowAccumulation::execute(ExecutionContext* ctx, SymbolTable& symTable)
{
   if (_prepState == sNOTPREPARED)
        if ((_prepState = prepare(ctx, symTable)) != sPREPARED)
            return false;

   executeFlowAccumulation();

   bool resource = true;
   if (resource && ctx != nullptr) {
	   QVariant value;
	   value.setValue<IRasterCoverage>(_outRaster);
	   ctx->setOutput(symTable, value, _outRaster->name(), itRASTER, _outRaster->resource());
   }
   return resource;
}

Ilwis::OperationImplementation* MapFlowAccumulation::create(quint64 metaid, const Ilwis::OperationExpression& expr)
{
    return new MapFlowAccumulation(metaid, expr);
}

Ilwis::OperationImplementation::State MapFlowAccumulation::prepare(ExecutionContext* ctx, const SymbolTable& st)
{
	
    OperationImplementation::prepare(ctx, st);
    QString inraster = _expression.parm(0).value();
    QString outputName = _expression.parm(0, false).value();

    if (!_inRaster.prepare(inraster, itRASTER)) {
        ERROR2(ERR_COULD_NOT_LOAD_2, inraster, "");
        return sPREPAREFAILED;
    }
  
    int copylist = itRASTERSIZE | itENVELOPE | itCOORDSYSTEM | itGEOREF;
    _outRaster = OperationHelperRaster::initialize(_inRaster.as<IlwisObject>(), itRASTER, copylist);
    if (!_outRaster.isValid()) {
        ERROR1(ERR_NO_INITIALIZED_1, "output rastercoverage");
        return sPREPAREFAILED;
    }

	IDomain dom;
	dom.prepare("value");
	DataDefinition def(dom);
	def.range(new NumericRange(0, 9, 1)); // directions
	_outRaster->datadefRef() = def;

    for (quint32 i = 0; i < _outRaster->size().zsize(); ++i) {
        QString index = _outRaster->stackDefinition().index(i);
        _outRaster->setBandDefinition(index, DataDefinition(dom));
    }

    if (outputName != sUNDEF)
        _outRaster->name(outputName);

	_inRaster.set(_inRaster->clone());
  
	// Check if we are dealing with FlowDirection.dom; if yes, then recalc raw vals of flow direction map. We also allow Value maps with values 0 til 8 (0 = flat / undef, 1 til 8 are the directions).
	bool itemdomain = false;
	IDomain itemdom = _inRaster->datadefRef().domain();
	if (itemdom.isValid() && hasType(itemdom->valueType(), itTHEMATICITEM | itNUMERICITEM | itTIMEITEM | itNAMEDITEM))
		itemdomain = true;

    _xsize = _inRaster->size().xsize();
    _ysize = _inRaster->size().ysize();

    PixelIterator iterDEM = PixelIterator(_inRaster, BoundingBox(), PixelIterator::fXYZ);
    PixelIterator iterOut = PixelIterator(_outRaster, BoundingBox(), PixelIterator::fXYZ);
    PixelIterator inEnd = iterDEM.end();
    
    while (iterDEM != inEnd)
    {
		if (itemdomain) // if the domain of the input is FlowDirection.dom
			*iterDEM = (*iterDEM != rUNDEF) ? (*iterDEM + 1) : 0; // shift the values, to make them the same as ilwis3 (0 is undef, 1..8 are the direction)
        *iterOut = *iterDEM;
        iterOut++;
        iterDEM++;
    }

    return sPREPARED;
}

quint64 MapFlowAccumulation::createMetadata()
{
    OperationResource operation({ "ilwis://operations/MapFlowAccumulation" });
    operation.setSyntax("MapFlowAccumulation(inputraster)");
    operation.setDescription(TR("performs cumulative count of the number of pixels that naturally drain into outlets"));
    operation.setInParameterCount({ 1 });
    operation.addInParameter(0, itRASTER, TR("rastercoverage"), TR("input raster flow direction rastercoverage with numeric domain"));
    operation.parameterNeedsQuotes(1);
    operation.setOutParameterCount({ 1 });

	operation.addOutParameter(0, itRASTER, TR("output raster"), TR("output raster with a numeric domain"));
    operation.setKeywords("flow accumulation,raster,image processing, numeric");

    operation.checkAlternateDefinition();
    mastercatalog()->addItems({ operation });
    return operation.id();
}


////////////////////////////////////////////////////////////////////////////////////////////////

void MapFlowAccumulation::executeFlowAccumulation()
{
	_xsize = _inRaster->size().xsize();
	_ysize = _inRaster->size().ysize();

	IRasterCoverage _iterEmptyRaster;
	PixelIterator iterPos;

	quint64 copylist = itRASTERSIZE | itENVELOPE | itINTEGER;
	//  iterpos is only used for remember iteration postion 
	_iterEmptyRaster = OperationHelperRaster::initialize(_inRaster.as<IlwisObject>(), itRASTER, copylist);
	iterPos = PixelIterator(_iterEmptyRaster, BoundingBox(), PixelIterator::fXYZ);

	_iterDEM = PixelIterator(_inRaster, BoundingBox(), PixelIterator::fXYZ);
	_iterOut = PixelIterator(_outRaster, BoundingBox(), PixelIterator::fXYZ);
	PixelIterator inEnd = _iterDEM.end();

	while (iterPos != inEnd)
	{
		Pixel pxl = iterPos.position();
		if (*(_iterDEM(pxl)) == 0)
		{
			//iFlowAcc(pxl);
			iFlowAcc1(pxl);
        }
		iterPos++;
	}
}

long MapFlowAccumulation::iFlowAcc(Pixel pxl)
{
	//For the specified cell in loaction[iRow, iCol], 
		//checks whether its neighboring cells flow to it,
		//If true, calls the function recursively, and
		//stores the accumulated flow to output flow acc. vector in location[iRow,iCol]   
		//The recursion stops when it reaches a cell that has no flow to itsself 
		//location number
		//	-------
		//	|6|7|8|
		//	-------
		//	|5| |1|
		//	-------
		//	|4|3|2|
		//	-------
		// 
	long iAcc = 1;
	bool isFlow; //determine if the neighboring cell flows to cell in location[iRow,iCol] 
	long in, jn;

	long iRow = pxl.y;
	long iCol = pxl.x;

	Pixel pospxl(0,0,0);
	
	for (int iNr = 1; iNr < 9; iNr++)
	{
		isFlow = false;
		switch (iNr)
		{
		case 1: 
		{	//East
			if (iCol != _xsize - 1)
			{
				in = iRow;
				jn = iCol + 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 5;
			}
		}
			  break;
		case 2: { //South East 
			if (iCol != _xsize - 1 && iRow != _ysize - 1)
			{
				in = iRow + 1;
				jn = iCol + 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 6;
			}
		}
			  break;
		case 3: {	//South
			if (iRow != _ysize - 1)
			{
				in = iRow + 1;
				jn = iCol;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 7;
			}
		}
			  break;
		case 4: { //South West
			if (iCol != 0 && iRow != _ysize - 1)
			{
				in = iRow + 1;
				jn = iCol - 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 8;
			}
		}
			  break;
		case 5: {	//West
			if (iCol != 0)
			{
				in = iRow;
				jn = iCol - 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 1;
			}
		}
			  break;
		case 6: {	//North West 
			if (iCol != 0 && iRow != 0)
			{
				in = iRow - 1;
				jn = iCol - 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 2;
			}
		}
			  break;
		case 7: {	//North
			if (iRow != 0)
			{
				in = iRow - 1;
				jn = iCol;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 3;
			}
		}
			  break;
		case 8: {	//North East
			if (iCol != _xsize - 1 && iRow != 0)
			{
				in = iRow - 1;
				jn = iCol + 1;
				isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 4;
			}
		}
			  break;
		}

		pospxl.x = jn;
		pospxl.y = in;
		pospxl.z = 0;

		if (isFlow)
			iAcc += iFlowAcc(pospxl);
		*(_iterOut(pxl)) = iAcc;
	}
	return iAcc;

}

long MapFlowAccumulation::iFlowAcc1(Pixel startPxl)
{
	std::stack<Pixel> visitStack;
	std::stack<Pixel> postOrderStack;

	visitStack.push(startPxl);

	// Phase 1: Identify all contributing upstream pixels (Depth First Search)
	while (!visitStack.empty())
	{
		Pixel curr = visitStack.top();
		visitStack.pop();
		postOrderStack.push(curr);

		long iRow = curr.y;
		long iCol = curr.x;

		// Check all 8 neighbors
		for (int iNr = 1; iNr <= 8; iNr++)
		{
			long in = 0, jn = 0;
			bool isFlow = false;
			switch (iNr) {
			case 1: if (iCol != _xsize - 1) { in = iRow; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 5; } break;
			case 2: if (iCol != _xsize - 1 && iRow != _ysize - 1) { in = iRow + 1; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 6; } break;
			case 3: if (iRow != _ysize - 1) { in = iRow + 1; jn = iCol; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 7; } break;
			case 4: if (iCol != 0 && iRow != _ysize - 1) { in = iRow + 1; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 8; } break;
			case 5: if (iCol != 0) { in = iRow; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 1; } break;
			case 6: if (iCol != 0 && iRow != 0) { in = iRow - 1; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 2; } break;
			case 7: if (iRow != 0) { in = iRow - 1; jn = iCol; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 3; } break;
			case 8: if (iCol != _xsize - 1 && iRow != 0) { in = iRow - 1; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 4; } break;
			}

			if (isFlow) {
				visitStack.emplace(jn, in, 0);
			}
		}
	}

	// Phase 2: Process pixels from headwaters down to the mouth (Reverse Post-Order)
	// We reset the output for these specific pixels to 1 (the initial iAcc)
	// then propagate their values downward.
	while (!postOrderStack.empty())
	{
		Pixel curr = postOrderStack.top();
		postOrderStack.pop();

		// Start with the base value of 1
		long currentAcc = 1;

		long iRow = curr.y;
		long iCol = curr.x;

		// Re-check neighbors to sum up their ALREADY CALCULATED values
		for (int iNr = 1; iNr <= 8; iNr++) {
			long in = 0, jn = 0;
			bool isFlow = false;
			switch (iNr) {
			case 1: if (iCol != _xsize - 1) { in = iRow; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 5; } break;
			case 2: if (iCol != _xsize - 1 && iRow != _ysize - 1) { in = iRow + 1; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 6; } break;
			case 3: if (iRow != _ysize - 1) { in = iRow + 1; jn = iCol; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 7; } break;
			case 4: if (iCol != 0 && iRow != _ysize - 1) { in = iRow + 1; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 8; } break;
			case 5: if (iCol != 0) { in = iRow; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 1; } break;
			case 6: if (iCol != 0 && iRow != 0) { in = iRow - 1; jn = iCol - 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 2; } break;
			case 7: if (iRow != 0) { in = iRow - 1; jn = iCol; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 3; } break;
			case 8: if (iCol != _xsize - 1 && iRow != 0) { in = iRow - 1; jn = iCol + 1; isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 4; } break;
			}

			if (isFlow) {
				// Add the result of the "recursive call" which is now stored in the output
				currentAcc += *(_iterOut(Pixel(jn, in, 0)));
			}
		}
		*(_iterOut(curr)) = currentAcc;
	}

	return *(_iterOut(startPxl));
}

//

long MapFlowAccumulation::iFlowAcc2(Pixel start)
{
    const long W = _xsize;
    const long H = _ysize;

    struct Frame {
        Pixel pxl;
        int iNr;      // next neighbor index to process (1..8)
        long acc;     // current accumulated value
    };

    auto in_bounds = [&](long x, long y) {
        return x >= 0 && x < W && y >= 0 && y < H;
        };

    std::stack<Frame> st;
    st.push({ start, 1, 1 });  // iAcc = 1 at start

    long lastResult = 0;

    while (!st.empty())
    {
        Frame& f = st.top();
        Pixel pxl = f.pxl;
        long iRow = pxl.y;
        long iCol = pxl.x;

        if (f.iNr > 8)
        {
            // Finished all neighbors of this pixel: this is the "return" of recursion
            *(_iterOut(pxl)) = f.acc;
            lastResult = f.acc;
            st.pop();

            // Add this result to parent frame (like iAcc += iFlowAcc(child))
            if (!st.empty()) {
                Frame& parent = st.top();
                parent.acc += lastResult;
                *(_iterOut(parent.pxl)) = parent.acc;  // original writes inside loop
            }

            continue;
        }

        // Process neighbor iNr (exactly like original switch)
        int iNr = f.iNr;
        f.iNr++;  // advance for next time

        long in = iRow;
        long jn = iCol;
        bool isFlow = false;

        switch (iNr)
        {
        case 1: // East
            if (iCol != W - 1) {
                in = iRow;
                jn = iCol + 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 5;
            }
            break;
        case 2: // South East
            if (iCol != W - 1 && iRow != H - 1) {
                in = iRow + 1;
                jn = iCol + 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 6;
            }
            break;
        case 3: // South
            if (iRow != H - 1) {
                in = iRow + 1;
                jn = iCol;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 7;
            }
            break;
        case 4: // South West
            if (iCol != 0 && iRow != H - 1) {
                in = iRow + 1;
                jn = iCol - 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 8;
            }
            break;
        case 5: // West
            if (iCol != 0) {
                in = iRow;
                jn = iCol - 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 1;
            }
            break;
        case 6: // North West
            if (iCol != 0 && iRow != 0) {
                in = iRow - 1;
                jn = iCol - 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 2;
            }
            break;
        case 7: // North
            if (iRow != 0) {
                in = iRow - 1;
                jn = iCol;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 3;
            }
            break;
        case 8: // North East
            if (iCol != W - 1 && iRow != 0) {
                in = iRow - 1;
                jn = iCol + 1;
                isFlow = *(_iterDEM(Pixel(jn, in, 0))) == 4;
            }
            break;
        }

        if (isFlow && in_bounds(jn, in)) {
            // "Call" recursively: push new frame for neighbor
            Pixel child(jn, in, 0);
            st.push({ child, 1, 1 });  // iAcc = 1 in child
        }

        // Match original behavior: write current acc each loop
        *(_iterOut(pxl)) = f.acc;
    }

    return lastResult;  // same as iAcc returned for 'start'
}

