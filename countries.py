"""
Country of a BioSample location string.

PLSDB gives the place of a BioSample as free text (``LOCATION_name``, stored
as ``biosample_location.location_raw``). The text comes in two shapes:

1. INSDC style, country first::

       China,changchun
       Switzerland,Kanton Zug
       USA

2. A reverse-geocoded address, country last::

       은계보로, Yusan-ri, Icheon-si, 17391, South Korea
       Primăria Târgu Mureș, 3, Piața Victoriei, Târgu Mureș, Mureș, 540026, Romania

``resolve_country`` reads the first and the last comma-separated element and
keeps the one that is a known country name. A string where neither end is a
country gets no country at all: fix_country.py lists it, nothing is guessed.

The names follow the INSDC country list (the ``geo_loc_name`` vocabulary of
BioSample), with the short forms the dashboard already used: USA, South Korea,
Russia, Vietnam, Czechia. Territories that INSDC lists on their own (Hong
Kong, Puerto Rico, Greenland, Reunion ...) stay separate when the string names
them as the country.
"""

import re
import unicodedata

# Canonical names. One entry per country or territory of the INSDC list.
COUNTRIES = (
    "Afghanistan", "Albania", "Algeria", "American Samoa", "Andorra", "Angola",
    "Anguilla", "Antarctica", "Antigua and Barbuda", "Argentina", "Armenia",
    "Aruba", "Australia", "Austria", "Azerbaijan", "Bahamas", "Bahrain",
    "Bangladesh", "Barbados", "Belarus", "Belgium", "Belize", "Benin",
    "Bermuda", "Bhutan", "Bolivia", "Bosnia and Herzegovina", "Botswana",
    "Brazil", "British Virgin Islands", "Brunei", "Bulgaria", "Burkina Faso",
    "Burundi", "Cabo Verde", "Cambodia", "Cameroon", "Canada",
    "Cayman Islands", "Central African Republic", "Chad", "Chile", "China",
    "Christmas Island", "Cocos Islands", "Colombia", "Comoros",
    "Cook Islands", "Costa Rica", "Cote d'Ivoire", "Croatia", "Cuba",
    "Curacao", "Cyprus", "Czechia", "Democratic Republic of the Congo",
    "Denmark", "Djibouti", "Dominica", "Dominican Republic", "Ecuador",
    "Egypt", "El Salvador", "Equatorial Guinea", "Eritrea", "Estonia",
    "Eswatini", "Ethiopia", "Falkland Islands", "Faroe Islands", "Fiji",
    "Finland", "France", "French Guiana", "French Polynesia",
    "French Southern and Antarctic Lands", "Gabon", "Gambia", "Georgia",
    "Germany", "Ghana", "Gibraltar", "Greece", "Greenland", "Grenada",
    "Guadeloupe", "Guam", "Guatemala", "Guernsey", "Guinea", "Guinea-Bissau",
    "Guyana", "Haiti", "Honduras", "Hong Kong", "Hungary", "Iceland", "India",
    "Indonesia", "Iran", "Iraq", "Ireland", "Isle of Man", "Israel", "Italy",
    "Jamaica", "Japan", "Jersey", "Jordan", "Kazakhstan", "Kenya", "Kiribati",
    "Kosovo", "Kuwait", "Kyrgyzstan", "Laos", "Latvia", "Lebanon", "Lesotho",
    "Liberia", "Libya", "Liechtenstein", "Lithuania", "Luxembourg", "Macau",
    "Madagascar", "Malawi", "Malaysia", "Maldives", "Mali", "Malta",
    "Marshall Islands", "Martinique", "Mauritania", "Mauritius", "Mayotte",
    "Mexico", "Micronesia", "Moldova", "Monaco", "Mongolia", "Montenegro",
    "Montserrat", "Morocco", "Mozambique", "Myanmar", "Namibia", "Nauru",
    "Nepal", "Netherlands", "New Caledonia", "New Zealand", "Nicaragua",
    "Niger", "Nigeria", "Niue", "Norfolk Island", "North Korea",
    "North Macedonia", "Northern Mariana Islands", "Norway", "Oman",
    "Pakistan", "Palau", "Palestine", "Panama", "Papua New Guinea",
    "Paraguay", "Peru", "Philippines", "Pitcairn Islands", "Poland",
    "Portugal", "Puerto Rico", "Qatar", "Republic of the Congo", "Reunion",
    "Romania", "Russia", "Rwanda", "Saint Barthelemy", "Saint Helena",
    "Saint Kitts and Nevis", "Saint Lucia", "Saint Martin",
    "Saint Pierre and Miquelon", "Saint Vincent and the Grenadines", "Samoa",
    "San Marino", "Sao Tome and Principe", "Saudi Arabia", "Senegal",
    "Serbia", "Seychelles", "Sierra Leone", "Singapore", "Sint Maarten",
    "Slovakia", "Slovenia", "Solomon Islands", "Somalia", "South Africa",
    "South Georgia and the South Sandwich Islands", "South Korea",
    "South Sudan", "Spain", "Sri Lanka", "Sudan", "Suriname", "Svalbard",
    "Sweden", "Switzerland", "Syria", "Taiwan", "Tajikistan", "Tanzania",
    "Thailand", "Timor-Leste", "Togo", "Tokelau", "Tonga",
    "Trinidad and Tobago", "Tunisia", "Turkey", "Turkmenistan",
    "Turks and Caicos Islands", "Tuvalu", "Uganda", "Ukraine",
    "United Arab Emirates", "United Kingdom", "Uruguay", "USA",
    "US Virgin Islands", "Uzbekistan", "Vanuatu", "Vatican City", "Venezuela",
    "Vietnam", "Wallis and Futuna", "Western Sahara", "Yemen", "Zambia",
    "Zimbabwe",
)

# Other spellings of the same country: official long names, the names the
# geocoder writes, and older names with a single present-day successor.
VARIANTS = {
    "United States": "USA",
    "United States of America": "USA",
    "US": "USA",
    "U.S.": "USA",
    "U.S.A.": "USA",
    "Republic of Korea": "South Korea",
    # INSDC keeps "Korea" as a historical name. Every record of PLSDB that
    # uses it has coordinates in South Korea.
    "Korea": "South Korea",
    "Democratic People's Republic of Korea": "North Korea",
    "UK": "United Kingdom",
    "U.K.": "United Kingdom",
    "Great Britain": "United Kingdom",
    "United Kingdom of Great Britain and Northern Ireland": "United Kingdom",
    "Viet Nam": "Vietnam",
    "Russian Federation": "Russia",
    "Czech Republic": "Czechia",
    "Brasil": "Brazil",
    "Türkiye": "Turkey",
    "The Netherlands": "Netherlands",
    "Holland": "Netherlands",
    "The Bahamas": "Bahamas",
    "The Gambia": "Gambia",
    "Côte d'Ivoire": "Cote d'Ivoire",
    "Ivory Coast": "Cote d'Ivoire",
    "DR Congo": "Democratic Republic of the Congo",
    "Congo-Kinshasa": "Democratic Republic of the Congo",
    "Zaire": "Democratic Republic of the Congo",
    "Congo-Brazzaville": "Republic of the Congo",
    "Burma": "Myanmar",
    "Swaziland": "Eswatini",
    "Macedonia": "North Macedonia",
    "The former Yugoslav Republic of Macedonia": "North Macedonia",
    "East Timor": "Timor-Leste",
    "Cape Verde": "Cabo Verde",
    "Lao People's Democratic Republic": "Laos",
    "Syrian Arab Republic": "Syria",
    "Islamic Republic of Iran": "Iran",
    "Republic of Moldova": "Moldova",
    "United Republic of Tanzania": "Tanzania",
    "Brunei Darussalam": "Brunei",
    "State of Palestine": "Palestine",
    "Palestinian Territories": "Palestine",
    "Siam": "Thailand",
    "Macao": "Macau",
    "La Réunion": "Reunion",
    "Falkland Islands (Islas Malvinas)": "Falkland Islands",
    "Federated States of Micronesia": "Micronesia",
    "Virgin Islands": "US Virgin Islands",
    "United States Virgin Islands": "US Virgin Islands",
    "Svalbard and Jan Mayen": "Svalbard",
    "Holy See": "Vatican City",
}


def _key(name):
    """Comparison key: no accents, no case, no dots, single spaces."""
    text = unicodedata.normalize("NFKD", name)
    text = "".join(c for c in text if not unicodedata.combining(c))
    text = text.replace("’", "'").replace(".", "").strip(" \t\"'")
    return re.sub(r"\s+", " ", text).casefold()


_BY_KEY = {_key(name): name for name in COUNTRIES}
for _variant, _name in VARIANTS.items():
    assert _name in COUNTRIES, _name
    _BY_KEY[_key(_variant)] = _name


def country_name(text):
    """The canonical country for one name or variant, or '' if it is neither."""
    return _BY_KEY.get(_key(text or ""), "")


def _ends(location_raw):
    """The countries named by the first and by the last element ('' if none)."""
    parts = [p.strip() for p in (location_raw or "").split(",")]
    parts = [p for p in parts if p]
    if not parts:
        return "", ""
    return country_name(parts[0]), country_name(parts[-1])


def resolve_country(location_raw):
    """Country of a location string, or '' when it names none.

    "China,changchun" gives China (first element, INSDC style), a geocoded
    address ending in "Romania" gives Romania (last element), and
    "Pacific Ocean" gives ''.

    The first element wins when both ends are countries ("USA,Georgia",
    "China,Hong Kong"); ``ends_disagree`` tells those strings apart.
    """
    first, last = _ends(location_raw)
    return first or last


def ends_disagree(location_raw):
    """True when the first and the last element name two different countries.

    The first one is kept, which is right for "USA,Georgia" and would be
    wrong for an address that starts with a town called like a country
    ("Lebanon, Grafton County, New Hampshire, United States"). Such strings
    are few; fix_country.py lists them so that they can be read.
    """
    first, last = _ends(location_raw)
    return bool(first and last and first != last)
