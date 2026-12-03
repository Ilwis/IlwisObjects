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

#ifndef TEXTDOMAIN_H
#define TEXTDOMAIN_H

namespace Ilwis {
class KERNELSHARED_EXPORT TextDomain : public Domain
{
public:
    /*!
     * Constructs an empty TextDomain
     */
    TextDomain();

    /*!
     * The constructor for a RasterCoverage with a a Resource that is registered in the mastercatalog.<br>
     * This resource must have a name and an Id.<br>
     * Code and description are optional.
     *
     * \param resource The Resource
     */
    TextDomain(const Resource& resource);

    //@override
    IlwisTypes valueType() const override;

    /*!
     * Transforms the given QVariant into a Qstring.<br>
     * basically the same as QVariant.toString()
     *
     * \param v The variant of which you want the value
     * \return the value of v
     */
    QVariant impliedValue(const QVariant& v) const override;

    /*!
     * Checks if this domain contains a certain value.<br>
     * Every value can be translated to a String, so the containment is always cSELF
     *
     * \return Domain::cSELF
     */
    Containement contains(const QVariant& ) const override;

    //@override
    IlwisTypes ilwisType() const override;

    /*!
     * Sets the given domain as parent of this TextDomain<br>
     * Not really relevant for a TextDomain, so it is not implemented
     */
    void setParent(const IDomain& ) override{}

    /*!
     * Checks if the given domain is compatible with this ItemDomain<br>
     * Will not be compatible if the given domain is not viable or not an ItemDomain
     *
     * \param dom The domain to be checked
     * \return true when compatible
     */
    bool isCompatibleWith(const Ilwis::IlwisObject *obj, bool strict=false) const override;
    bool isOrdered() const override;

    //@override
    void range(Range *) override {}

private:
    QSharedPointer<Range> getRange() const override;
};
using ITextDomain = IlwisData<TextDomain>;
}

#endif // TEXTDOMAIN_H
