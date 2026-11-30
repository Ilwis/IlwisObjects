#pragma once

#include <string>
#include <vector>

// Internal file system helpers shared by QFile, QFileInfo and QDir, after Qt's QFileSystemEntry,
// QFileSystemEngine and QDir. Paths are in Qt's internal form ('/' separators) unless noted.
namespace qtwrapper {
namespace fs {

#ifdef _WIN32
using NativePath = std::wstring;
#else
using NativePath = std::string;
#endif

// QDir::fromNativeSeparators: '\' to '/' on Windows; unchanged elsewhere.
std::u16string fromNativeSeparators(std::u16string path);
// The name to hand to the OS (QFileSystemEntry::nativeFilePath): on Windows native separators,
// made absolute with a "\\?\" (or "\\?\UNC\") prefix for long paths; elsewhere UTF-8.
NativePath nativeFilePath(const std::u16string &path);

// QFileSystemEntry
bool isRelative(const std::u16string &path);
bool isAbsolute(const std::u16string &path);
bool isRoot(const std::u16string &path);
bool isClean(const std::u16string &path);
std::u16string fileName(const std::u16string &path);
std::u16string path(const std::u16string &path);
std::u16string baseName(const std::u16string &path);

// QDir::currentPath, QDir::cleanPath and QFileSystemEngine::absoluteName
std::u16string currentPath();
std::u16string cleanPath(const std::u16string &path);
std::u16string absoluteName(const std::u16string &path);

// What QFileSystemEngine::fillMetaData reports for the attributes QFileInfo and QDir use.
struct MetaData
{
    bool exists = false;
    bool isFile = false;
    bool isDir = false;
    bool isSymLink = false;   // also for a broken link (then exists is false)
    bool isHidden = false;
    bool isReadable = false;
    bool isWritable = false;
    bool isExecutable = false;
    long long size = 0;
    long long modificationTime = 0; // milliseconds since 1970-01-01 UTC
    // Windows: when the file was created. Unix: when its metadata last changed (st_ctim), which
    // Qt 5's QFileInfo::created() also gives where the birth time is not available.
    long long creationTime = 0;     // milliseconds since 1970-01-01 UTC
};
MetaData metaData(const std::u16string &path);

// The names in a directory, including "." and ".." where the OS reports them, in the OS's order.
// Empty if the directory cannot be read.
std::vector<std::u16string> directoryEntries(const std::u16string &dirPath);
// QFileSystemEngine::createDirectory: with createParents, missing parents are created too and an
// existing directory counts as success (QDir::mkpath); without, as QDir::mkdir.
bool createDirectory(const std::u16string &path, bool createParents = false);

} // namespace fs
} // namespace qtwrapper
