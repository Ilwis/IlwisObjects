#pragma once
// IWYU pragma: private, include <QFlags>

#include <type_traits>

// Drop-in replacement for Qt 5.12's QFlag / QFlags and the Q_DECLARE_FLAGS and
// Q_DECLARE_OPERATORS_FOR_FLAGS macros: a type-safe OR-combination of enum values that converts
// implicitly to its integer value (so "if (flags & Value)" works).
class QFlag
{
public:
    constexpr QFlag(int value) noexcept : i(value) {}
    constexpr operator int() const noexcept { return i; }

private:
    int i;
};

template <typename Enum>
class QFlags
{
    static_assert(std::is_enum<Enum>::value, "QFlags is only usable on enumeration types.");

public:
    using Int = typename std::conditional<std::is_unsigned<typename std::underlying_type<Enum>::type>::value,
                                          unsigned int, signed int>::type;
    using enum_type = Enum;

    constexpr QFlags() noexcept : i(0) {}
    constexpr QFlags(Enum flag) noexcept : i(Int(flag)) {}
    constexpr QFlags(QFlag flag) noexcept : i(Int(int(flag))) {}

    constexpr QFlags &operator&=(int mask) noexcept { i &= Int(mask); return *this; }
    constexpr QFlags &operator&=(unsigned int mask) noexcept { i &= Int(mask); return *this; }
    constexpr QFlags &operator&=(Enum mask) noexcept { i &= Int(mask); return *this; }
    constexpr QFlags &operator|=(QFlags other) noexcept { i |= other.i; return *this; }
    constexpr QFlags &operator|=(Enum other) noexcept { i |= Int(other); return *this; }
    constexpr QFlags &operator^=(QFlags other) noexcept { i ^= other.i; return *this; }
    constexpr QFlags &operator^=(Enum other) noexcept { i ^= Int(other); return *this; }

    constexpr operator Int() const noexcept { return i; }

    constexpr QFlags operator|(QFlags other) const noexcept { return fromInt(i | other.i); }
    constexpr QFlags operator|(Enum other) const noexcept { return fromInt(i | Int(other)); }
    constexpr QFlags operator^(QFlags other) const noexcept { return fromInt(i ^ other.i); }
    constexpr QFlags operator^(Enum other) const noexcept { return fromInt(i ^ Int(other)); }
    constexpr QFlags operator&(int mask) const noexcept { return fromInt(i & Int(mask)); }
    constexpr QFlags operator&(unsigned int mask) const noexcept { return fromInt(i & Int(mask)); }
    constexpr QFlags operator&(Enum other) const noexcept { return fromInt(i & Int(other)); }
    constexpr QFlags operator~() const noexcept { return fromInt(~i); }
    constexpr bool operator!() const noexcept { return !i; }

    // As in Qt: true if all bits of flag are set (for a zero flag: if no bit is set).
    constexpr bool testFlag(Enum flag) const noexcept
    {
        return (i & Int(flag)) == Int(flag) && (Int(flag) != 0 || i == Int(flag));
    }
    constexpr QFlags &setFlag(Enum flag, bool on = true) noexcept
    {
        return on ? (*this |= flag) : (*this &= ~Int(flag));
    }

private:
    static constexpr QFlags fromInt(Int value) noexcept
    {
        QFlags f;
        f.i = value;
        return f;
    }

    Int i;
};

#define Q_DECLARE_FLAGS(Flags, Enum) typedef QFlags<Enum> Flags;

#define Q_DECLARE_OPERATORS_FOR_FLAGS(Flags)                                                         \
    constexpr inline QFlags<Flags::enum_type> operator|(Flags::enum_type f1, Flags::enum_type f2) noexcept \
    {                                                                                                \
        return QFlags<Flags::enum_type>(f1) | f2;                                                    \
    }                                                                                                \
    constexpr inline QFlags<Flags::enum_type> operator|(Flags::enum_type f1, QFlags<Flags::enum_type> f2) noexcept \
    {                                                                                                \
        return f2 | f1;                                                                              \
    }
