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

#ifndef KERNELMESSAGES_H
#define KERNELMESSAGES_H

// The issue macros (ERRORn, WARNn, MESSAGEn, DEBUGn, CRITICALn) and TR, without the rest of kernel.h.
// They call the forwarding functions below (defined in kernel.cpp), which only need Kernel and
// IssueObject to be complete there.

#include <QString>
#include "boost/current_function.hpp"
#include "kernel_global.h"
#include "errmessages.h"   // the ERR_* texts these macros are used with

// same definition as in ilwis.h (an identical redefinition is allowed; a different one is diagnosed)
#define sUNDEF "?"

namespace Ilwis {
class Kernel;
KERNELSHARED_EXPORT Ilwis::Kernel* kernel();

// Kernel::translate(s)
KERNELSHARED_EXPORT QString translate(const QString& s);
// Kernel::message(m, IssueObject::it..., p1, p2, p3, file, line, func); sUNDEF means "no parameter"
KERNELSHARED_EXPORT bool issueError(const QString& m, const QString& p1, const QString& p2, const QString& p3, const char* file, int line, const char* func);
KERNELSHARED_EXPORT bool issueWarning(const QString& m, const QString& p1, const QString& p2, const QString& p3, const char* file, int line, const char* func);
KERNELSHARED_EXPORT bool issueMessage(const QString& m, const QString& p1, const QString& p2, const QString& p3, const char* file, int line, const char* func);
KERNELSHARED_EXPORT bool issueDebug(const QString& m, const QString& p1, const QString& p2, const QString& p3, const char* file, int line, const char* func);
KERNELSHARED_EXPORT bool issueCritical(const QString& m, const QString& p1, const QString& p2, const QString& p3, const char* file, int line, const char* func);
}

#define TR(s) (Ilwis::translate(s))

#define ERROR0(m) ( Ilwis::issueError(m, sUNDEF, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define ERROR1(m, p) ( Ilwis::issueError(m, p, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define ERROR2(m, p1, p2) ( Ilwis::issueError(m, p1, p2, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define ERROR3(m, p1, p2, p3) ( Ilwis::issueError(m, p1, p2, p3, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))

#define WARN(m) ( Ilwis::issueWarning(m, sUNDEF, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define WARN1(m, p) ( Ilwis::issueWarning(m, p, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define WARN2(m, p1, p2) ( Ilwis::issueWarning(m, p1, p2, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define WARN3(m, p1, p2, p3) ( Ilwis::issueWarning(m, p1, p2, p3, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))

#define MESSAGE0(m) ( Ilwis::issueMessage(m, sUNDEF, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define MESSAGE1(m, p) ( Ilwis::issueMessage(m, p, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define MESSAGE2(m, p1, p2) ( Ilwis::issueMessage(m, p1, p2, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define MESSAGE3(m, p1, p2, p3) ( Ilwis::issueMessage(m, p1, p2, p3, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))

#define DEBUG0(m) ( Ilwis::issueDebug(m, sUNDEF, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define DEBUG1(m, p) ( Ilwis::issueDebug(m, p, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define DEBUG2(m, p1, p2) ( Ilwis::issueDebug(m, p1, p2, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define DEBUG3(m, p1, p2, p3) ( Ilwis::issueDebug(m, p1, p2, p3, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))

#define CRITICAL0(m) ( Ilwis::issueCritical(m, sUNDEF, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define CRITICAL1(m, p) ( Ilwis::issueCritical(m, p, sUNDEF, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define CRITICAL2(m, p1, p2) ( Ilwis::issueCritical(m, p1, p2, sUNDEF, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))
#define CRITICAL3(m, p1, p2, p3) ( Ilwis::issueCritical(m, p1, p2, p3, __FILE__, __LINE__, BOOST_CURRENT_FUNCTION))

#endif // KERNELMESSAGES_H
