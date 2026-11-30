/**********************************************************************
 *
 * GEOS - Geometry Engine Open Source
 * http://geos.osgeo.org
 *
 * Copyright (C) 2009   Ragi Y. Burhum <ragi@burhum.com>
 *
 * This is free software; you can redistribute and/or modify it under
 * the terms of the GNU Lesser General Public Licence as published
 * by the Free Software Foundation.
 * See the COPYING file for more information.
 *
 **********************************************************************/
#pragma once

// IlwisObjects: GEOS is compiled into ilwiscore (core.pro), so its classes are exported from that
// library and imported by the plugins, as the rest of core is (KERNELSHARED_EXPORT). This replaces
// GEOS's own GEOS_DLL_EXPORT / GEOS_DLL_IMPORT handling; the old GEOS 3.4.2 copy did the same.
#include "kernel_global.h"
#define GEOS_DLL KERNELSHARED_EXPORT


#if defined(_MSC_VER)
#  pragma warning(disable: 4251) // identifier : class type needs to have dll-interface to be used by clients of class type2
#endif


/**********************************************************************
 * Portability macros
 **********************************************************************/

#ifdef _MSC_VER
#include <sal.h>
#define GEOS_PRINTF_FORMAT _Printf_format_string_
#define GEOS_PRINTF_FORMAT_ATTR(format_param, dots_param) /**/
#elif __GNUC__
#define GEOS_PRINTF_FORMAT /**/
#define GEOS_PRINTF_FORMAT_ATTR(format_param, dots_param) \
  __attribute__((format(printf, format_param, dots_param)))
#else
#define GEOS_PRINTF_FORMAT /**/
#define GEOS_PRINTF_FORMAT_ATTR(format_param, dots_param) /**/
#endif
