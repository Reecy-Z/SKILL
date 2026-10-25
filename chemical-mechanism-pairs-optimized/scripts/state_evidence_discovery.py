#!/usr/bin/env python3
"""Discover scoped spin annotations for human review; never assign a source state.

Local titles can contain spin words separated by underscores, a leading spin
superscript, or a trailing superscript. Numeric conventions require a reviewed
legend. The output is candidate evidence, not permission to promote a record.
"""
from __future__ import annotations

import re
from typing import Any, Iterable

SPIN_WORDS = {"singlet": 1, "doublet": 2, "triplet": 3, "quartet": 4,
              "quintet": 5, "sextet": 6, "septet": 7, "octet": 8,
              "nonet": 9}
_TOKENS = re.compile(r"(?<![A-Za-z])(" + "|".join(SPIN_WORDS) + r")(?![A-Za-z])", re.I)
_NMR = re.compile(r"\b(?:NMR|chemical shifts?|coupling constants?|multiplets?)\b", re.I)
_LOCATED = re.compile(r"^(?:[1-9]\d*[_ .-])?(?:[A-Za-z0-9_+'′\-(). /]+)$")
_SUP = str.maketrans("¹²³⁴⁵⁶⁷⁸⁹", "123456789")


def classify_state_text(literal: str) -> dict[str, Any]:
    """Reject non-electronic homonyms before proposing any multiplicity.

    A spelling error in single-point method text does not supply a singlet state;
    source016 actually prints ``singlet point CPCM calculations``. Retain the
    literal and reason, without emitting M=1 or promoting a calculation input.
    """
    literal = str(literal).strip()
    if re.search(r"\bsinglet[ -]+point\b", literal, re.I):
        return {"literal": literal, "classification": "non_electronic",
                "reason": "probable_single_point_method_typo",
                "multiplicity_candidate": None, "may_promote_source_state": False}
    if (_NMR.search(literal)
            or re.search(r"\b[sdtq]\s*=\s*(?:singlet|doublet|triplet|quartet)\b", literal, re.I)):
        return {"literal": literal, "classification": "non_electronic",
                "reason": "NMR_multiplicity_annotation",
                "multiplicity_candidate": None, "may_promote_source_state": False}
    return {"literal": literal, "classification": "electronic_candidate_unreviewed",
            "multiplicity_candidate": None, "may_promote_source_state": False}


def discover_local_spin_annotations(
    headers: Iterable[str], *, reviewed_numeric_legend: dict[str, Any] | None = None
) -> list[dict[str, Any]]:
    """Return title-level candidate observations, retaining every literal.

    ``reviewed_numeric_legend`` requires ``reviewed=True``, ``scope`` equal to
    ``whole_coordinate_model``, a convention (prefix/suffix), and source evidence.
    It is intentionally not inferred from electron parity or a nearby paragraph.
    """
    results: list[dict[str, Any]] = []
    legend = reviewed_numeric_legend or {}
    numeric_ok = (legend.get("reviewed") is True
                  and legend.get("scope") == "whole_coordinate_model"
                  and legend.get("convention") in {"prefix", "suffix"}
                  and bool(legend.get("source_evidence")))
    for literal in headers:
        literal = str(literal).strip()
        if (not literal or len(literal) > 180
                or classify_state_text(literal)["classification"] == "non_electronic"):
            continue
        # A prose sentence or general discussion cannot be a local title.
        if re.search(r"\b(?:were|calculated|performed|considered|reported|states are|state is)\b", literal, re.I):
            continue
        for match in _TOKENS.finditer(literal):
            m = SPIN_WORDS[match.group(1).lower()]
            results.append({"literal": literal, "multiplicity_candidate": m,
                            "kind": "local_spin_word", "requires_scope_review": True,
                            "token_span": [match.start(), match.end()]})
        if not numeric_ok:
            continue
        normalized = literal.translate(_SUP)
        if legend["convention"] == "prefix":
            match = re.match(r"^([1-9])\s*(?:TS|Int|INT|SM|IM)(?=[0-9_('′ -]|$)", normalized)
        else:
            match = re.search(r"(?:(?:Fe|Co|Ni|Cu|Mn|Cr|Ru|Rh|Ir|Pd|Pt)\([IVX]+\)[–-](?:H|OH|alkyl)|TS\d*[–-](?:HAT|PCET))([1-9])$", normalized)
        if match:
            results.append({"literal": literal, "multiplicity_candidate": int(match.group(1)),
                            "kind": "legend_bound_numeric_spin", "requires_scope_review": True,
                            "legend": legend})
    # Repeat mentions are not independent evidence.
    unique: dict[tuple, dict] = {}
    for item in results:
        unique[(item["literal"], item["multiplicity_candidate"], item["kind"])] = item
    return list(unique.values())


def component_spin_couplings(multiplicities: Iterable[int]) -> list[int]:
    """Allowed total M for independent components; does not choose their coupling.

    Singlet spectators leave M unchanged. A radical plus a triplet fragment allows
    M=2 or 4; the fragment's M=3 must not be assigned to their combined atom pool.
    """
    twice_s = {0}
    for m in multiplicities:
        if not isinstance(m, int) or isinstance(m, bool) or m < 1:
            raise ValueError("multiplicities must be positive integers")
        other = m - 1
        twice_s = {s for current in twice_s
                   for s in range(abs(current - other), current + other + 1, 2)}
    return sorted(s + 1 for s in twice_s)


def discover_legend_spin_annotations(
    headers: Iterable[str], *, reviewed_legend: dict[str, Any]
) -> list[dict[str, Any]]:
    """Recognize author-defined suffixes, e.g. ``15 (t)``, from a verified legend.

    The legend maps literal suffixes to M. It must bind the complete coordinate
    model to actual source evidence; this function never guesses t/s abbreviations
    or propagates the state from a neighboring endpoint to its transition state.
    """
    if (reviewed_legend.get("reviewed") is not True
            or reviewed_legend.get("scope") != "whole_coordinate_model"
            or not reviewed_legend.get("source_evidence")):
        return []
    suffixes = reviewed_legend.get("literal_suffix_to_multiplicity", {})
    prefixes = reviewed_legend.get("literal_prefix_to_multiplicity", {})
    for symbol, m in list(suffixes.items()) + list(prefixes.items()):
        if not isinstance(symbol, str) or not symbol.strip():
            raise ValueError("spin symbol must be a nonempty literal string")
        if not isinstance(m, int) or isinstance(m, bool) or m < 1:
            raise ValueError("multiplicity must be a positive integer")
    results = []
    for literal in headers:
        literal = str(literal).strip()
        if (not literal or len(literal) > 180
                or classify_state_text(literal)["classification"] == "non_electronic"):
            continue
        if re.search(r"\b(?:were|calculated|performed|considered|reported|indicates)\b", literal, re.I):
            continue
        for suffix, m in suffixes.items():
            if literal.endswith(suffix) and literal != suffix:
                results.append({"literal": literal, "multiplicity_candidate": m,
                                "kind": "legend_bound_literal_spin_suffix",
                                "requires_scope_review": True,
                                "legend": reviewed_legend})
        for prefix, m in prefixes.items():
            if literal.startswith(prefix) and literal != prefix:
                results.append({"literal": literal, "multiplicity_candidate": m,
                                "kind": "legend_bound_literal_spin_prefix",
                                "requires_scope_review": True,
                                "legend": reviewed_legend})
    return results


def discover_legend_electronic_aliases(
    headers: Iterable[str], *, reviewed_legend: dict[str, Any]
) -> list[dict[str, Any]]:
    """Discover whole-model aliases such as author-defined OSS versus CSS.

    A numeric singlet annotation does not identify an open-shell singlet. The
    reviewed alias map must independently supply M and electronic character from
    the source's actual definition, and scope it to the complete native title.
    This returns observations requiring manual review, never excluded records or
    assignments. Original source/geometry binding is retained by its caller.
    """
    if (reviewed_legend.get('reviewed') is not True
            or reviewed_legend.get('scope') != 'whole_coordinate_model'
            or not reviewed_legend.get('source_evidence')):
        return []
    aliases = reviewed_legend.get('literal_token_to_state', {})
    validated = []
    for alias, state in aliases.items():
        if not isinstance(alias, str) or not alias.strip():
            raise ValueError('electronic alias must be a nonempty literal token')
        if not isinstance(state, dict):
            raise ValueError('electronic alias requires a state descriptor')
        m = state.get('multiplicity')
        if not isinstance(m, int) or isinstance(m, bool) or m < 1:
            raise ValueError('alias multiplicity must be a positive integer')
        oss = state.get('open_shell_singlet')
        if not isinstance(oss, bool):
            raise ValueError('alias must explicitly distinguish OSS from non-OSS')
        if oss and m != 1:
            raise ValueError('OSS alias requires multiplicity one')
        validated.append((alias, state))
    result = []
    for header in headers:
        literal = str(header).strip()
        if (not literal or len(literal) > 180
                or classify_state_text(literal)['classification'] == 'non_electronic'
                or re.search(r'\b(?:were|calculated|performed|considered|reported|indicates)\b', literal, re.I)):
            continue
        for alias, state in validated:
            match = re.search(r'(?<![A-Za-z0-9])' + re.escape(alias) + r'(?![A-Za-z0-9])', literal)
            if match:
                result.append({'literal': literal, 'kind': 'legend_bound_electronic_alias',
                               'alias': alias, 'multiplicity_candidate': state['multiplicity'],
                               'open_shell_singlet_candidate': state['open_shell_singlet'],
                               'requires_scope_review': True, 'may_promote_source_state': False,
                               'token_span': [match.start(), match.end()], 'legend': reviewed_legend})
    return result
