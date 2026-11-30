#pragma once
// IWYU pragma: private, include <QFile>

#include "qglobal.h"
#include "qiodevice.h"
#include "qstring.h"

#include <cstdint>
#include <string>

// Drop-in replacement for the subset of Qt 5.12's QFile used by IlwisObjects (QFileDevice is
// folded in). Files are opened as Qt's file engine does: on Windows with CreateFileW, shared for
// reading and writing, through "\\?\" long-path names; elsewhere with open() on the UTF-8 name.
class KERNELSHARED_EXPORT QFile : public QIODevice
{
public:
    QFile() = default;
    QFile(const QString &name);
    ~QFile() override;

    // As in Qt: Append and NewOnly imply WriteOnly; WriteOnly alone truncates; a file that is
    // already open, a mode without ReadOnly/WriteOnly or an empty name fail with a warning.
    bool open(OpenMode mode) override;
    // Flushes and closes; nothing happens if the file is not open.
    void close() override;
    // True if the file is not open or the position is at (or past) the end.
    bool atEnd() const override;
    // The current size of the file, also when it is not open; 0 if it does not exist.
    qint64 size() const override;
    QString fileName() const;
    // Sets the name of the file to use; an open file is closed first (with Qt's "already open"
    // warning).
    void setFileName(const QString &name);
    // Moves the position to pos (bytes from the start; past the end is allowed, writing there
    // extends the file). False with a warning if the file is not open, false for a negative pos.
    bool seek(qint64 pos) override;
    // Sets the file size to sz bytes, cutting off or extending with zero bytes. An open file's
    // position past sz is moved to sz. Also works on a file that is not open; as in Qt, that
    // creates a missing file on Windows and fails for it elsewhere. False if resizing fails.
    bool resize(qint64 sz);
    // Closes the file and removes it; false (with a warning for an empty name) if that fails.
    bool remove();
    // Writes go straight to the file (no write buffer), so this only reports, as Qt does, whether
    // the file has been used (opened, or fileName()/size() called): if not, it warns and returns
    // false.
    bool flush();
    // Whether the file exists (as QFileInfo::exists; false for an empty name).
    bool exists() const;
    // Copies the file to newName, closing it first; false if newName already exists (no
    // overwriting, as in Qt), the name is empty (with a warning) or copying fails.
    bool copy(const QString &newName);
    static bool copy(const QString &fileName, const QString &newName);

    // Removes the file; false (with a warning for an empty name) if that fails.
    static bool remove(const QString &fileName);
    // Whether fileName exists, as QFileInfo::exists(fileName).
    static bool exists(const QString &fileName);

protected:
    qint64 readData(char *data, qint64 maxSize) override;
    qint64 writeData(const char *data, qint64 maxSize) override;
    std::string warningContext() const override;

private:
    // Moves the OS file position of the open file.
    bool nativeSeek(qint64 pos);

    QString m_fileName;
    std::intptr_t m_handle = -1;    // Windows HANDLE or Unix file descriptor; -1 when closed
    mutable bool m_engine = false;  // Qt's lazily created file engine exists
};
