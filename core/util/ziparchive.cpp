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
#include <QIODevice>
#include <QString>
#include <cstddef>
#include <string>
#include <vector>
#include "miniz.h"
#include "ziparchive.h"

using namespace Ilwis;

bool ZipArchive::writeSingleEntry(const QString &zipPath, const QString &name, const std::vector<std::byte> &data)
{
    mz_zip_archive zip{};
    if (!mz_zip_writer_init_heap(&zip, 0, 0))
        return false;
    const std::string entryName = name.toStdString();
    bool ok = mz_zip_writer_add_mem(&zip, entryName.c_str(), data.data(), data.size(), MZ_DEFAULT_COMPRESSION) != 0;
    void *buffer = nullptr;
    size_t size = 0;
    ok = ok && mz_zip_writer_finalize_heap_archive(&zip, &buffer, &size);
    if (ok) {
        QFile file(zipPath);
        ok = file.open(QIODevice::WriteOnly) &&
             file.write(static_cast<const char *>(buffer), static_cast<qint64>(size)) == static_cast<qint64>(size);
        file.close();
    }
    mz_zip_writer_end(&zip);
    mz_free(buffer); // finalize_heap_archive handed the buffer over (miniz allocates with malloc)
    return ok;
}

bool ZipArchive::readEntries(const QString &zipPath, std::vector<Entry> &entries)
{
    entries.clear();
    QFile file(zipPath);
    if (!file.open(QIODevice::ReadOnly))
        return false;
    const std::vector<std::byte> bytes = file.readAll();
    file.close();

    mz_zip_archive zip{};
    if (!mz_zip_reader_init_mem(&zip, bytes.data(), bytes.size(), 0))
        return false;
    bool ok = true;
    const mz_uint count = mz_zip_reader_get_num_files(&zip);
    for (mz_uint i = 0; i < count && ok; ++i) {
        if (mz_zip_reader_is_file_a_directory(&zip, i))
            continue;
        mz_zip_archive_file_stat stat;
        size_t size = 0;
        void *data = mz_zip_reader_file_stat(&zip, i, &stat) ? mz_zip_reader_extract_to_heap(&zip, i, &size, 0) : nullptr;
        if (!data) {
            ok = false;
            break;
        }
        const auto *begin = static_cast<const std::byte *>(data);
        entries.push_back({QString(std::string(stat.m_filename)), std::vector<std::byte>(begin, begin + size)});
        mz_free(data);
    }
    mz_zip_reader_end(&zip);
    if (!ok)
        entries.clear();
    return ok;
}
