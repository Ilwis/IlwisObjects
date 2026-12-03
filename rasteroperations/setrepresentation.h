
#ifndef SETREPRESENTATION_H
#define SETREPRESENTATION_H

#include "ilwisdata.h"
#include "ilwis.h"
#include "operation.h"
#pragma once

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

namespace Ilwis {
class RasterCoverage;
typedef IlwisData<RasterCoverage> IRasterCoverage;
class Representation;
typedef IlwisData<Representation> IRepresentation;
	namespace RasterOperations {


		class SetRepresentation : public OperationImplementation
		{
			SetRepresentation();

			SetRepresentation(quint64 metaid, const Ilwis::OperationExpression &expr);

			bool execute(ExecutionContext *ctx, SymbolTable& symTable) override;
			static Ilwis::OperationImplementation *create(quint64 metaid, const Ilwis::OperationExpression& expr);
			Ilwis::OperationImplementation::State prepare(ExecutionContext *ctx, const SymbolTable &) override;

			static quint64 createMetadata();

		private:
			enum StackFilters { sfMAX, sfMIN };

			IRasterCoverage _inputRaster;
			IRasterCoverage _outputRaster;
			IRepresentation _representation;
			int _attributeIndex = iUNDEF;
		
			NEW_OPERATION(SetRepresentation);
		};
	}
}

#endif // SETREPRESENTATION_H
