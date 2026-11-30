#pragma once
// IWYU pragma: private, include <QStringList>

#include "qlist.h"
#include "qstring.h"

// Drop-in replacement for the subset of Qt 5.12's QStringList used by IlwisObjects. As in Qt it
// is a QList<QString>, so everything QList offers works on it too.
class QStringList : public QList<QString>
{
public:
    using QList<QString>::QList;
    QStringList() = default;
    QStringList(std::initializer_list<QString> args) : QList<QString>(args) {}
    QStringList(const QList<QString> &other) : QList<QString>(other) {}

    // The strings with sep between them; empty for an empty list.
    QString join(const QString &sep) const
    {
        QString result;
        for (int i = 0; i < size(); ++i) {
            if (i > 0)
                result += sep;
            result += at(i);
        }
        return result;
    }
    QString join(QChar sep) const { return join(QString() + sep); }

    // Whether a string equal to str is in the list; case-insensitively (Unicode case folding)
    // with Qt::CaseInsensitive.
    // Exported on its own: exporting the class would also export its std::vector base (MSVC).
    KERNELSHARED_EXPORT bool contains(const QString &str, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // Removes the later ones of equal strings (case-sensitive), keeping the order; returns how
    // many were removed.
    KERNELSHARED_EXPORT int removeDuplicates();

    // As QList's, but returning a QStringList, so join() etc. can follow (in Qt 5 QList<QString>
    // itself has them).
    QStringList mid(int pos, int length = -1) const { return QList<QString>::mid(pos, length); }

    // As QList's, but returning the QStringList, so chains stay QStringLists.
    QStringList &operator<<(const QString &str) { append(str); return *this; }
    QStringList &operator<<(const QList<QString> &other) { append(other); return *this; }
};
