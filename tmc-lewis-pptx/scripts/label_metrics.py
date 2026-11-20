"""Chemical alias anchor locations and compact sans-serif glyph advances."""
import re

_GROUPS = ('iPr', 'tBu', 'Ph', 'Me', 'Et', 'Bn', 'pin')
_SUBSCRIPT = set('₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻')
_WIDTHS = {'M':.833,'W':.944,'O':.778,'P':.667,'S':.667,'N':.722,
           'C':.722,'B':.667,'H':.722,'F':.611,'I':.278,'h':.556,
           'e':.556,'l':.222,'i':.222,'r':.333,'(': .333,')':.333}


def text_advance(value):
    """Return a sans-serif text advance in em, including compact scripts."""
    return sum(.39 if c in _SUBSCRIPT else _WIDTHS.get(c,.556) for c in value)


def anchor_parts(label, symbol):
    """Split an explicit alias at its unique attachment element, if unambiguous.

    Named organic groups do not create an atom token: P in Ph and Pr in iPr
    are substituent abbreviations. Return None when the element is ambiguous.
    """
    masked = label
    for group in _GROUPS:
        masked = masked.replace(group, ' ' * len(group))
    hits = []
    for match in re.finditer(r'[A-Z][a-z]?', masked):
        token = match.group()
        if token == symbol:
            hits.append((match.start(), match.end()))
        elif len(token) == 2 and token[0] == symbol:
            # Bpin is handled above; unknown lower-case suffixes are left
            # unassigned rather than interpreting an arbitrary ligand name.
            continue
    if len(hits) != 1:
        return None
    start, end = hits[0]
    return label[:start], label[start:end], label[end:]
