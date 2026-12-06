"""
Harmonisation of resistance-gene annotations.

The ``amr`` table mixes two nomenclatures: AMRFinderPlus (upper-case classes
such as ``BETA-LACTAM`` or ``AMINOGLYCOSIDE/QUINOLONE`` and symbols such as
``blaTEM-1`` or ``mph(A)``) and CARD/RGI (lower-case classes such as
``aminoglycoside antibiotic`` or ``carbapenem; penam`` and symbols such as
``TEM-1`` or ``mphA``).  Left as they are, the same gene and the same drug
class show up as several separate bars.

This module maps every raw class string onto one small vocabulary, sorts each
class into a category (antimicrobial, biocide, heavy metal, other) and gives
each gene one key so that the two spellings are counted together.
"""

import re

ANTIMICROBIAL = "antimicrobial"
BIOCIDE = "biocide"
METAL = "metal"
OTHER = "other"

CATEGORY_LABELS = {
    ANTIMICROBIAL: "Antimicrobial resistance",
    BIOCIDE: "Biocide / QAC resistance",
    METAL: "Heavy metal resistance",
    OTHER: "Other",
}

# raw token (lower-case, " antibiotic" removed) -> harmonised class
_CLASS_MAP = {
    # beta-lactams: CARD reports the sub-classes, AMRFinderPlus the class
    "beta-lactam": "Beta-lactam", "penam": "Beta-lactam", "penem": "Beta-lactam",
    "cephalosporin": "Beta-lactam", "cephamycin": "Beta-lactam",
    "carbapenem": "Beta-lactam", "monobactam": "Beta-lactam",
    "oxacephem": "Beta-lactam",
    "aminoglycoside": "Aminoglycoside",
    "sulfonamide": "Sulfonamide",
    "tetracycline": "Tetracycline", "glycylcycline": "Tetracycline",
    "trimethoprim": "Trimethoprim", "diaminopyrimidine": "Trimethoprim",
    "phenicol": "Phenicol",
    "macrolide": "Macrolide",
    "lincosamide": "Lincosamide",
    "streptogramin": "Streptogramin", "streptogramin a": "Streptogramin",
    "streptogramin b": "Streptogramin",
    "quinolone": "Quinolone", "fluoroquinolone": "Quinolone",
    "glycopeptide": "Glycopeptide",
    "colistin": "Colistin", "peptide": "Peptide",
    "fosfomycin": "Fosfomycin", "phosphonic acid": "Fosfomycin",
    "rifamycin": "Rifamycin",
    "oxazolidinone": "Oxazolidinone",
    "pleuromutilin": "Pleuromutilin",
    "mupirocin": "Mupirocin", "mupirocin-like": "Mupirocin",
    "bleomycin": "Bleomycin",
    "streptothricin": "Streptothricin",
    "nucleoside": "Nucleoside",
    "nitroimidazole": "Nitroimidazole",
    "nitrofuran": "Nitrofuran",
    "fusidic acid": "Fusidic acid", "fusidane": "Fusidic acid",
    "aminocoumarin": "Aminocoumarin",
    "elfamycin": "Elfamycin",
    "bacitracin": "Bacitracin",
    "ionophore": "Ionophore",
    "avilamycin": "Avilamycin",
    "isoniazid-like": "Isoniazid",
    "bicyclomycin-like": "Bicyclomycin",
    "antibacterial free fatty acids": "Free fatty acids",
    "efflux": "Multidrug efflux",
    # biocides
    "quaternary ammonium": "Quaternary ammonium (QAC)",
    "disinfecting agents and antiseptics": "Disinfectants / antiseptics",
    # heavy metals
    "copper": "Copper", "silver": "Silver", "mercury": "Mercury",
    "tellurium": "Tellurium", "arsenic": "Arsenic", "cadmium": "Cadmium",
    "nickel": "Nickel", "zinc": "Zinc", "lead": "Lead",
    "chromate": "Chromate", "chromium": "Chromate", "gold": "Gold",
    "cobalt": "Cobalt",
}

_METALS = {"Copper", "Silver", "Mercury", "Tellurium", "Arsenic", "Cadmium",
           "Nickel", "Zinc", "Lead", "Chromate", "Gold", "Cobalt"}
_BIOCIDES = {"Quaternary ammonium (QAC)", "Disinfectants / antiseptics"}
# Not resistance classes: missing values and toxins that AMRFinderPlus reports
# alongside resistance genes.
_NOT_A_CLASS = {"", "na", "stx1", "stx2"}

# CARD names that do not reduce to the AMRFinderPlus symbol by spelling alone
_GENE_ALIASES = {
    "brp(mbl)": "ble",
    "mrx": "mrx(a)",
}


def split_classes(raw):
    """Raw ``drug_class`` value -> list of harmonised class names (no repeats)."""
    out = []
    for token in re.split(r"[/;]", raw or ""):
        t = token.strip().lower()
        if t.endswith(" antibiotic"):
            t = t[: -len(" antibiotic")]
        if t in _NOT_A_CLASS:
            continue
        name = _CLASS_MAP.get(t) or t.capitalize()
        if name not in out:
            out.append(name)
    return out


def harmonize_classes(raw, gene_symbol=""):
    """As :func:`split_classes`, using the gene to refine CARD's broad classes.

    CARD files the *mcr* genes under "peptide antibiotic"; AMRFinderPlus calls
    the class COLISTIN.  Both become "Colistin".  Likewise CARD puts the *qac*
    genes under "disinfecting agents and antiseptics", which AMRFinderPlus
    calls QUATERNARY AMMONIUM.
    """
    classes = split_classes(raw)
    key = gene_key(gene_symbol)
    if "Peptide" in classes and key.startswith("mcr"):
        classes = ["Colistin" if c == "Peptide" else c for c in classes]
    if "Disinfectants / antiseptics" in classes and key.startswith(("qac", "smr")):
        classes = ["Quaternary ammonium (QAC)" if c == "Disinfectants / antiseptics"
                   else c for c in classes]
        classes = list(dict.fromkeys(classes))
    return classes


def category(harmonised_class):
    if harmonised_class in _METALS:
        return METAL
    if harmonised_class in _BIOCIDES:
        return BIOCIDE
    return ANTIMICROBIAL


def gene_category(classes):
    """Category of a gene from its harmonised classes.

    A gene whose classes span categories (rare) is filed under the first one
    in the order antimicrobial, biocide, metal.
    """
    cats = {category(c) for c in classes}
    for cat in (ANTIMICROBIAL, BIOCIDE, METAL):
        if cat in cats:
            return cat
    return OTHER


def is_amrfinder_style(raw_class):
    """True for AMRFinderPlus rows, whose class is written in upper case."""
    return bool(raw_class) and raw_class == raw_class.upper()


def gene_key(symbol):
    """Spelling-independent key shared by the AMRFinderPlus and CARD names.

    ``blaTEM-1`` and ``TEM-1``, ``mph(A)`` and ``mphA``, ``erm(B)`` and
    ``ErmB``, ``aph(3'')-Ib`` and ``APH(3'')-Ib`` each map to one key.
    """
    s = (symbol or "").strip()
    if not s:
        return ""
    # "PC1 beta-lactamase (blaZ)" -> "blaZ".  Other multi-word CARD names
    # ("Corynebacterium striatum tetA") name a species-specific gene and keep
    # their full name, so they are not merged with the plain tet(A).
    m = re.search(r"\(([A-Za-z][A-Za-z0-9'\-]{2,})\)\s*$", s)
    if m and " " in s:
        s = m.group(1)
    low = s.lower()
    low = _GENE_ALIASES.get(low, low)
    # blaTEM-1 -> tem-1 (only the "bla" prefix of beta-lactamase names)
    if low.startswith("bla") and len(s) > 3 and s[3].isupper():
        low = low[3:]
    return re.sub(r"[()\s]", "", low)


def summarise(rows):
    """Aggregate ``amr`` rows into harmonised class and gene counts.

    ``rows`` is an iterable of dicts with NUCCORE_ACC, gene_symbol and
    drug_class.  Counts are numbers of distinct plasmids.

    Returns ``{"classes": {category: {class: n}},
               "genes": {category: [{"gene", "drug_class", "count"}, ...]},
               "raw_classes": n, "harmonised_classes": n}``.
    """
    class_plasmids = {}
    gene_plasmids = {}
    classes_amrfinder = {}
    classes_card = {}
    gene_names = {}
    raw_seen = set()
    parsed = []

    # Pass 1: one set of classes and one display name per gene.  Where the two
    # sources disagree (CARD files the bleomycin gene under glycopeptides),
    # the AMRFinderPlus class and spelling win.
    for r in rows:
        raw = r["drug_class"] or ""
        symbol = r["gene_symbol"] or ""
        classes = harmonize_classes(raw, symbol)
        if not classes:
            continue
        raw_seen.add(raw)
        key = gene_key(symbol)
        parsed.append((r["NUCCORE_ACC"], key, classes))
        if not key:
            continue
        amrfinder = is_amrfinder_style(raw)
        target = classes_amrfinder if amrfinder else classes_card
        target.setdefault(key, set()).update(classes)
        names = gene_names.setdefault(key, {})
        names[symbol] = names.get(symbol, 0) + (1000 if amrfinder else 1)

    gene_classes = {
        key: sorted(classes_amrfinder.get(key) or classes_card[key])
        for key in gene_names
    }

    # Pass 2: count distinct plasmids per class and per gene.
    for acc, key, row_classes in parsed:
        for c in (gene_classes[key] if key else row_classes):
            class_plasmids.setdefault(c, set()).add(acc)
        if key:
            gene_plasmids.setdefault(key, set()).add(acc)

    classes_out = {ANTIMICROBIAL: {}, BIOCIDE: {}, METAL: {}}
    for c, accs in class_plasmids.items():
        classes_out[category(c)][c] = len(accs)
    for cat in classes_out:
        classes_out[cat] = dict(sorted(classes_out[cat].items(), key=lambda x: -x[1]))

    genes_out = {ANTIMICROBIAL: [], BIOCIDE: [], METAL: []}
    for key, accs in gene_plasmids.items():
        classes = gene_classes[key]
        cat = gene_category(classes)
        if cat not in genes_out:
            continue
        display = max(gene_names[key].items(), key=lambda x: x[1])[0]
        shown = [c for c in classes if category(c) == cat] or classes
        genes_out[cat].append({
            "gene": display,
            "drug_class": "/".join(shown),
            "count": len(accs),
        })
    for cat in genes_out:
        genes_out[cat].sort(key=lambda g: -g["count"])

    return {
        "classes": classes_out,
        "genes": genes_out,
        "raw_classes": len(raw_seen),
        "harmonised_classes": len(class_plasmids),
    }
