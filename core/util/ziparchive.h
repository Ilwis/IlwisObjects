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

#ifndef ZIPARCHIVE_H
#define ZIPARCHIVE_H

#include <QString>
#include <cstddef>
#include <vector>
#include "kernel_global.h"

namespace Ilwis {

/*!
 ZIP archives without Qt, on the bundled miniz (replaces QuaZip, which needs Qt). The archive
 file itself is read and written with QFile, so any file name works on every platform.
 */
class KERNELSHARED_EXPORT ZipArchive
{
public:
    struct Entry {
        QString name;                 // the entry's name in the archive (UTF-8 in the file)
        std::vector<std::byte> data;  // its uncompressed contents
    };

    // Creates zipPath (replacing an existing file) with a single deflated entry called name that
    // holds data. False if the archive could not be made or written.
    static bool writeSingleEntry(const QString &zipPath, const QString &name, const std::vector<std::byte> &data);
    // The file entries of zipPath in archive order (directory entries are left out). False, with
    // entries empty, if the file cannot be read or is not a valid ZIP archive.
    static bool readEntries(const QString &zipPath, std::vector<Entry> &entries);
};

}

#endif // ZIPARCHIVE_H
