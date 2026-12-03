
#ifndef MANNKENDALLSIGNIFICANCETEST_H
#define MANNKENDALLSIGNIFICANCETEST_H


#include <tuple>
#include <vector>
#include "ilwisdata.h"
#pragma once
#include "itemdomain.h"
#include "operation.h"

namespace Ilwis {
	struct ExecutionContext;
	class RasterCoverage;
	using IRasterCoverage = IlwisData<RasterCoverage>;

	namespace RasterOperations {
		using Limits = std::vector< std::tuple<double, double, qint32> >;

		class MannKendallSignificanceTest : public OperationImplementation
		{
		public:
			MannKendallSignificanceTest();

			MannKendallSignificanceTest(quint64 metaid, const Ilwis::OperationExpression &expr);

			bool execute(ExecutionContext *ctx, SymbolTable& symTable) override;
			static Ilwis::OperationImplementation *create(quint64 metaid, const Ilwis::OperationExpression& expr);
			Ilwis::OperationImplementation::State prepare(ExecutionContext *ctx, const SymbolTable &) override;
			static quint64 createMetadata();

			NEW_OPERATION(MannKendallSignificanceTest);

		private:
			IRasterCoverage _inputRaster;
			IRasterCoverage _outputRaster;
			IIntervalDomain _trendDomain;
			Limits _limits;
			int _maxRaw = -1;

			double trendValue(const std::vector<double>& stackColumn, std::vector<int>& ties) const;
			double calcVarS(int n, const std::vector<int>&ties) const;
			double calcZ(int s, double varS) const;

		};
	}
}

#endif // MANNKENDALLSIGNIFICANCETEST_H
