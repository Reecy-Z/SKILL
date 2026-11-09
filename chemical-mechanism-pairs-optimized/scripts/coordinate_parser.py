#!/usr/bin/env python3
"""Recognize source Cartesian blocks, preserving literal values and provenance.

Format reading is separate. No geometry database, Lewis engine, learned model or
previously extracted structure is consulted. Readiness concerns extraction only;
chemical/source review and reaction-edge selection remain separate gates.
"""
from __future__ import annotations
import hashlib
import json
import math
import re
from collections import defaultdict

PARSER_VERSION = "1.5.9+local-decimal-pdbv2"
BOHR_TO_ANGSTROM = 0.529177210544
BOHR_REFERENCE = "https://physics.nist.gov/cgi-bin/cuu/Value?bohrrada0%7Csearch_for=bohr+radius"
UNIT_FACTORS = {"angstrom":1.,"bohr":BOHR_TO_ANGSTROM,"nanometer":10.,"picometer":.01,
                "meter":1e10,"centimeter":1e8,"millimeter":1e7,"micrometer":1e4,
                "femtometer":1e-5,"kilometer":1e13}
UNIT_ALIASES = (
    ("angstrom",r"(?<!\w)(?:angstr[oö]ms?|ångstr[oö]ms?|[ÅÅ])(?!\w)"),
    ("bohr",r"(?<!\w)(?:bohrs?(?:\s+radii)?|atomic\s+units?(?:\s+of\s+length)?|a\.?\s*u\.?|a_?0|a₀)(?!\w)"),
    ("nanometer",r"\b(?:nanomet(?:er|re)s?|(?-i:nm))\b"),
    ("picometer",r"\b(?:picomet(?:er|re)s?|(?-i:pm))\b"),
    ("micrometer",r"\b(?:micromet(?:er|re)s?|(?-i:um))\b|(?<!\w)(?-i:[µμ]m)(?!\w)"),
    ("millimeter",r"\b(?:millimet(?:er|re)s?|(?-i:mm))\b"),
    ("centimeter",r"\b(?:centimet(?:er|re)s?|(?-i:cm))\b"),
    ("femtometer",r"\b(?:femtomet(?:er|re)s?|(?-i:fm))\b"),
    ("kilometer",r"\b(?:kilomet(?:er|re)s?|(?-i:km))\b"),
    ("meter",r"\b(?:met(?:er|re)s?|(?-i:m))\b"),
)
BLOCKING_FLAGS = {"ocr_used","ocr_unverified","numeric_signs_require_visual_review","encoding_fallback",
    "tracked_deletions_present","tracked_changes_unresolved","legacy_conversion_unverified","invalid_coordinate_row",
    "unknown_coordinate_unit","unsupported_coordinate_unit","conflicting_coordinate_units","nonfinite_normalized_coordinates","atom_count_mismatch",
    "conflicting_charge_annotations","ambiguous_formula_charge_scope","conflicting_multiplicity_annotations","invalid_multiplicity",
    "electron_spin_parity_conflict","charge_unassigned","multiplicity_unassigned","severe_atom_overlap",
    "extreme_coordinate_magnitude","missing_structure_label","end_of_stream_completeness_unverified",
    "extraction_views_disagree","OSS_multiplicity_scope_conflict","mol_electronic_and_dimension_review",
    "source_mol_radical_annotation","source_2d_coordinates"}
ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
            "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
            "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
ATOMIC_NUMBERS = {s: i + 1 for i, s in enumerate(ELEMENTS)}
NUM = r"[+\-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][+\-]?\d+)?"
FLOAT = re.compile(r"^" + NUM + r"$")
SYMBOL = r"(?:[A-Z][a-z]?)(?:\d+)?"
ATOM = re.compile(r"(?<![\w.])(?:(?P<index>\d+)\s+)?(?P<symbol>" + SYMBOL + r")\s+(?P<x>" + NUM + r")\s+(?P<y>" + NUM + r")\s+(?P<z>" + NUM + r")(?![\w.])")
FOOTER = re.compile(r"^[\-–—‐\u00ad\s]*(?:S[\-‐\u00ad\s]*\d+|SI\s*\[?\d+\s*/\s*\d+\]?|Page\s+\d+(?:\s+of\s+\d+)?|\d+\s*/\s*\d+|\d+)[\-–—‐\u00ad\s]*$", re.I)
FURNITURE = re.compile(r"^(?:Electronic Supplementary|This journal is|Supporting Information|Supplementary (?:Information|Material)|Copyright|Downloaded (?:from|on)|Journal of |ACS |Royal Society|©|S\d+\s*$)", re.I)
COORD_HEADER = re.compile(r"Cartesian|(?:Standard|Input|Z-matrix) orientation|Atomic.*(?:Number|Type)|Coordinates.*(?:Angstrom|Bohr)|^Coordinates\s*[:.]?\s*$|^(?:Atom|Type|Element|Symbol)\s+(?:X|x)|^\s*X\s+Y\s+Z|^Number\s+Number", re.I)
ENERGY = re.compile(r"\b(?:SCF|energy|energies|zero.point|thermal\w*|enthalp\w*|free energy|Gibbs|Hartree|imaginary|frequenc\w*|Eopt|Eelec|ZPVE|ZPE|Etrans|Erot|Evib)\b|a\.u\.|S\*\*2|^(?:(?:Delta|[Δ∆])\s*)?(?:E|G|H)(?:[_\-]\w+)?(?:\s*[\[(][^\])\n]*[\])])*\s*[:=]", re.I)
STATE = re.compile(r"(?:total\s+|molecular\s+)?charge\s*[:=]?\s*([+\-]?\d+)\b", re.I)
MULT = re.compile(r"multiplicity\s*[:=]?\s*(\d+)\b", re.I)
LABEL = re.compile(r"^(?:[\[(]?(?:TS|INT|Int|IM|RC|PC|MIN|Intermediate|Transition state)[\s_\-]*[\w+().\-\[\]−]*|\d+[a-zA-Z]?(?:[\-_][\w.+()\-]+)?|[IVX]{1,8}|[A-Za-z][\w+().\-]{0,45})$", re.I)
NORMALIZATION = str.maketrans({"−": "-", "–":"-", "—":"-", "﹣": "-", "－": "-", "＋": "+", "\u00a0": " ", "\u2009": " "})
# Only a conservative overlap alarm, not a guessed chemistry graph.
RADII = dict(zip("H B C N O F P S Cl Br I Cu Ni Fe Co Zn Pd Pt Ru Rh Ir Os Ag Au".split(),
                [.31,.84,.76,.71,.66,.57,1.07,1.05,1.02,1.2,1.39,1.32,1.24,1.32,1.26,1.22,1.39,1.36,1.46,1.42,1.41,1.44,1.45,1.36]))


def _unit_declaration(line, locator=None, *, gaussian_route=False, frame_comment=False,
                      standalone_coordinate_header=False):
    """Recognize scoped coordinate-unit declarations, never energy/distance prose."""
    text=line.translate(NORMALIZATION).strip()
    scope=None
    explicit=False
    heading_unknown=False
    route=re.search(r"\bunits?\s*=\s*\(?([^\s,)]+)",text,re.I) if gaussian_route and text.startswith("#") else None
    if route:
        scope=route[1];explicit=True
    else:
        direct=re.match(r"^(?:(?:coordinate|length|xyz|geometry)\s+)?units?\s*(?:[:=]|are\b)\s*(.*)$",text,re.I)
        inline=re.search(r"\b(?:(?:coordinate|length|xyz)[_\s]+)?units?\s*[:=]\s*([^,;|]+)",text,re.I) if frame_comment else None
        subject=re.search(r"\b(?:cartesian\s+)?coordinates?\b|\bgeometr(?:y|ies)\b|\batomic\s+positions\b",text,re.I)
        if direct:
            scope=direct[1];explicit=True
        elif inline and not re.search(r"\b(?:energ(?:y|ies)|frequency)\s*$",text[:inline.start()],re.I):
            scope=inline[1];explicit=True
        elif subject:
            # A reaction coordinate, figure annotation or computational-method
            # paragraph is not a declaration of Cartesian length units.
            if re.search(r"\b(?:reaction|intrinsic)\s*$",text[:subject.start()],re.I):return None
            tail=text[subject.end():].strip()
            if tail.startswith(("(","[")):
                scope=re.split(r"[)\]]",tail[1:],maxsplit=1)[0]
                heading_unknown=bool(re.search(r"\bcartesian\s+coordinates?\b",text,re.I) or frame_comment)
            else:
                qualifier=re.match(r"(?:(?:are\s+)?(?:given|reported|expressed|listed)\s+)?(?:in\s+|units?\s*[:=]?\s+)(.*)$",tail,re.I)
                if qualifier:
                    scope=qualifier[1]
                    explicit=bool(re.search(r"\bunits?\b",tail,re.I))
                elif any(re.match(pattern,tail,re.I) for _,pattern in UNIT_ALIASES): scope=tail
        elif re.match(r"^(?:Atom|Type|Element|Symbol|Number)?\s*[XYZ]\s*[(\[]",text,re.I):
            scope=text
        elif standalone_coordinate_header and re.fullmatch(r"[(\[][^)\]]+[)\]]",text):
            inside=text[1:-1]
            if any(re.search(pattern,inside,re.I) for _,pattern in UNIT_ALIASES):scope=inside
    if scope is None or not scope.strip():return None
    # A coordinate declaration can share a line with a distinct energy heading.
    scope=re.split(r";|\b(?:and\s+)?energ(?:y|ies)\b|\b(?:charge|multiplicity|q\s*[:=]|M\s*[:=])",scope,maxsplit=1,flags=re.I)[0].strip()
    scope=re.sub(r"^(?:in\s+)","",scope,flags=re.I).strip().rstrip(".:")
    # Require an actual length-unit expression, not a unit token somewhere in
    # prose or an inverse/squared unit such as vibrational cm-1 or energy a.u.
    unit_pattern="(?:"+"|".join(pattern for _,pattern in UNIT_ALIASES)+r"|(?<!\w)(?-i:A)(?!\w))"
    unit_expression=bool(re.fullmatch(unit_pattern+r"(?:\s*(?:and|or|/|,)\s*"+unit_pattern+r")*",scope,re.I))
    if not unit_expression:
        if re.search(r"kcal|kJ|Hartree|eV|mol\b|cm\s*(?:\^?\s*[-−]\s*1|[⁻]¹)",scope,re.I):return None
        compact_unknown=heading_unknown and bool(re.fullmatch(r"[A-Za-z]{4,}",scope)) and scope.lower() not in {"entry","figure","figures","note","format"}
        if not explicit and not compact_unknown:return None
    found={unit for unit,pattern in UNIT_ALIASES if re.search(pattern,scope,re.I)}
    if re.search(r"(?<!\w)A(?!\w)",scope):found.add("angstrom")
    evidence={"literal":line,"locator":dict(locator or {}),"declared_units":sorted(found) or [scope]}
    if len(found)>1:
        return {"unit":"conflicting","assignment":"source_unit_conflict","evidence":[evidence],"flags":["conflicting_coordinate_units"]}
    if not found:
        return {"unit":"unsupported:"+scope,"assignment":"source_unit_unsupported","evidence":[evidence],"flags":["unsupported_coordinate_unit"]}
    return {"unit":next(iter(found)),"assignment":"source_explicit","evidence":[evidence],"flags":[]}


def _default_unit(extension):
    return {"unit":"angstrom","assignment":"format_default" if extension in ("xyz","pdb","mol","sdf","gjf","com") else "assumed_angstrom",
            "evidence":[],"flags":[]}


def _geometry_hash(symbols,coords):
    return hashlib.sha256("\n".join(f"{s} {x:.8f} {y:.8f} {z:.8f}" for s,(x,y,z) in zip(symbols,coords)).encode()).hexdigest()


def _refresh_status(structure):
    if structure.get("exclusion_reason")=="excluded_open_shell_singlet":structure["status"]="excluded"
    else:structure["status"]="review" if set(structure["quality_flags"]) & BLOCKING_FLAGS else "coordinate_ready"


def _symbol(label):
    base = re.sub(r"\d+$", "", label)
    return base if base in ATOMIC_NUMBERS else None


def _number(value):
    result = float(value.replace("D", "E").replace("d", "e"))
    if not math.isfinite(result):
        raise ValueError("nonfinite coordinate")
    return result


def _rows_impl(line, numeric_context=False, mol=False, pdb=False):
    """Return tuples without interpreting bare numeric measurements as atoms."""
    raw = line
    line = line.translate(NORMALIZATION).replace(",", " ")
    if pdb and line.startswith(("ATOM  ", "HETATM")):
        try:
            label = line[76:78].strip().capitalize() or re.sub(r"[^A-Za-z]", "", line[12:16]).capitalize()
            if label in ATOMIC_NUMBERS:
                return [{"symbol": label, "xyz": [_number(line[a:b]) for a, b in ((30,38),(38,46),(46,54))],
                         "start": 0, "end": len(line), "atom_label": raw[12:16].strip(), "format": "pdb"}]
        except ValueError:
            return []
    fields = line.split()
    msymbol=fields[3].capitalize() if len(fields)>=4 else None
    if mol and len(fields) >= 4 and msymbol in ATOMIC_NUMBERS and all(FLOAT.match(x) for x in fields[:3]):
        return [{"symbol": msymbol, "xyz": [_number(x) for x in fields[:3]], "start": 0,
                 "end": len(line), "atom_label": fields[3], "format": "xyz_symbol",
                 "mol_charge_code":int(fields[5]) if len(fields)>5 and fields[5].isdigit() else 0}]
    matches = []
    for match in ATOM.finditer(line):
        symbol = _symbol(match["symbol"])
        if symbol:
            matches.append({"symbol": symbol, "xyz": [_number(match[k]) for k in ("x", "y", "z")],
                            "start": match.start(), "end": match.end(), "atom_label": match["symbol"], "format": "symbol_xyz"})
    if matches:
        # A row must be solely a coordinate row, not prose containing one tuple.
        residue = line
        for match in reversed(matches):
            residue = residue[:match["start"]] + " " + residue[match["end"]:]
        if not residue.strip(" \t|;()[]"):
            return matches
        # A complete native XYZ tuple may have a literal, nonnumerical note
        # appended after z. Never discard the tuple merely because of that
        # note, but retain the full source line and exact suffix as evidence.
        # This accepts no prefix prose, numbers, element tokens, partial
        # second atoms, state/unit/energy declarations or multiple tuples.
        # The surrounding parser must still establish the atom-table scope.
        if len(matches)==1:
            row=matches[0];suffix=line[row["end"]:]
            note=suffix.strip()
            tokens=re.findall(r"[A-Za-z]+",note)
            if (not line[:row["start"]].strip() and suffix[:1].isspace()
                    and re.fullmatch(r"[#;:,.()\[\] A-Za-z\t]{1,80}",note)
                    and tokens and not any(token in ATOMIC_NUMBERS for token in tokens)
                    and not any(token.lower() in {"nan","inf","infinity"} for token in tokens)
                    and not re.search(r"\b(?:charge|multiplicity|units?|singlet|doublet|triplet|quartet|quintet|sextet)\b",note,re.I)
                    and not any(pattern.search(note) for pattern in (STATE,MULT,ENERGY,COORD_HEADER))
                    and not _unit_declaration(note,frame_comment=True)):
                row["trailing_annotation"]={"literal_line":raw,
                    "literal_coordinate":raw[row["start"]:row["end"]],
                    "literal_suffix":raw[row["end"]:],
                    "coordinate_character_span":[row["start"],row["end"]],
                    "rule":"complete_single_tuple_with_nonnumeric_nonelement_annotation",
                    "no_numeric_value_or_sign_changed":True}
                return matches
    if numeric_context and len(fields) in (4, 5, 6) and all(FLOAT.match(x) for x in fields):
        try:
            zpos = 1 if len(fields) >= 5 else 0
            z = int(fields[zpos])
            if fields[zpos] != str(z) or not 1 <= z <= len(ELEMENTS):
                return []
            return [{"symbol": ELEMENTS[z-1], "xyz": [_number(x) for x in fields[-3:]], "start": 0,
                     "end": len(line), "atom_label": fields[0], "format": "atomic_number_xyz"}]
        except ValueError:
            return []
    return []


def _rows(line, numeric_context=False, mol=False, pdb=False):
    try:
        return _rows_impl(line, numeric_context, mol, pdb)
    except (ValueError, OverflowError):
        return []


def _pdf_annotation_order(records, layout_chunk):
    """Recover misplaced text annotations only with same-page layout evidence.

    Some PDF text layers emit figure labels after the coordinate table below the
    figure. Moving those labels must not repair, replace or reorder any atoms:
    the two views must first agree on every literal coordinate row on the page.
    Numeric/partial rows, state declarations and units are never moved here.
    """
    if not layout_chunk:
        return records
    normalize=lambda text: re.sub(r"\s+", " ", text.translate(NORMALIZATION)).strip()
    layout_lines=layout_chunk.get("text", "").splitlines()
    raw_rows=[(i,normalize(r["text"])) for i,r in enumerate(records) if _rows(r["text"])]
    layout_rows=[(i,normalize(line)) for i,line in enumerate(layout_lines) if _rows(line)]
    if (not raw_rows or [text for _,text in raw_rows]!=[text for _,text in layout_rows]
            or any(len(_rows(records[i]["text"]))!=1 for i,_ in raw_rows)):
        return records
    positions=defaultdict(list)
    for i,line in enumerate(layout_lines):
        if normalize(line):positions[normalize(line)].append(i)
    first_raw,last_raw=raw_rows[0][0],raw_rows[-1][0]
    first_layout=layout_rows[0][0]
    # A common heading establishes which table lies below the displaced labels.
    anchor=None
    for i in range(first_raw-1,-1,-1):
        key=normalize(records[i]["text"])
        matches=positions.get(key,())
        if key and len(matches)==1 and matches[0]<first_layout:
            anchor=(i,matches[0]);break
    if anchor is None:
        return records
    moved=[]
    for i in range(last_raw+1,len(records)):
        record=records[i];text=normalize(record["text"])
        matches=positions.get(text,())
        if (not text or len(matches)!=1 or matches[0]>=anchor[1]
                or COORD_HEADER.search(text) or ENERGY.search(text)
                or STATE.search(text) or MULT.search(text) or _unit_declaration(text)
                or any(FLOAT.fullmatch(field) for field in text.split())):
            continue
        copy=dict(record)
        copy["locator"]={**record["locator"],"reading_order_evidence":{
            **layout_chunk.get("locator",{}),"chunk_line":matches[0]+1,
            "extraction_method":layout_chunk.get("extraction_method","unknown")}}
        copy["flags"]=[*record["flags"],"pdf_annotation_order_reconstructed"]
        moved.append((i,matches[0],copy))
    if not moved:
        return records
    moved_indices={i for i,_,_ in moved}
    before=[copy for _,_,copy in sorted(moved,key=lambda item:item[1])]
    return records[:anchor[0]]+before+[r for i,r in enumerate(records) if i>=anchor[0] and i not in moved_indices]


def _line_records(chunks):
    """Two-column pages use page-local column-major order, then next page.

    A coordinate tuple in both columns determines the split; original indentation
    assigns lone rows/labels. Layout streams and raw streams stay independent.
    """
    streams = defaultdict(list)
    gutters=defaultdict(list)
    margin_counts=defaultdict(set)
    layout_pages={}
    raw_pages={}
    raw_coordinate_rows=defaultdict(list)
    raw_literal_lines=defaultdict(list)
    for chunk in chunks:
        meta=chunk.get("metadata",{})
        if meta.get("continuation_group")=="pdf:layout":
            key=(chunk.get("locator",{}).get("source_path"),chunk.get("locator",{}).get("physical_page"))
            layout_pages[key]=chunk
        if meta.get("continuation_group")=="pdf:raw":
            key=(chunk.get("locator",{}).get("source_path"),chunk.get("locator",{}).get("physical_page"))
            raw_pages[key]=chunk
            raw_lines=chunk.get("text","").splitlines()
            for li,line in enumerate(raw_lines,1):
                if line.strip():raw_literal_lines[key].append((re.sub(r"\s+"," ",line.strip()),
                    {**chunk.get("locator",{}),"chunk_line":li}))
                rows=_rows(line)
                if len(rows)==1:
                    raw_coordinate_rows[key].append((rows[0],{**chunk.get("locator",{}),"chunk_line":li}))
                if line.strip() and not ATOM.search(line):
                    for n in (2,3):
                        window=raw_lines[li-1:li-1+n]
                        if len(window)==n and all(v.strip() and not ATOM.search(v) for v in window):
                            raw_literal_lines[key].append((re.sub(r"\s+"," "," ".join(window).strip()),
                                {**chunk.get("locator",{}),"chunk_line":li,"literal_line_span":n,
                                 "source_segments":window}))
    # A source table can wrap only z onto the following physical line, even
    # after a right-lane atom. Rejoin literal tokens only when *both* original
    # views show the same unique adjacent partial row + one-number suffix on
    # the same page, within an established atom table. No signs/digits are
    # inferred and no cross-page or one-view completion is allowed.
    partial_two=re.compile(r"(?<![\w.])(?P<symbol>"+SYMBOL+r")\s+(?P<x>"+NUM+
                           r")\s+(?P<y>"+NUM+r")\s*$")
    wrapped_z_candidates=defaultdict(list)
    for ci,chunk in enumerate(chunks):
        view=chunk.get("metadata",{}).get("continuation_group")
        if view not in {"pdf:raw","pdf:layout"}:continue
        lines=chunk.get("text","").splitlines()
        for li,line in enumerate(lines[:-1]):
            match=partial_two.search(line);suffix=lines[li+1].strip()
            if (not match or not FLOAT.fullmatch(suffix) or not _symbol(match["symbol"])
                    or (line[:match.start()].strip() and len(_rows(line[:match.start()]))!=1)
                    or sum(bool(_rows(v)) for v in lines[max(0,li-8):li])<3):continue
            literal=match.group().strip()+" "+suffix;rows=_rows(literal)
            if len(rows)!=1:continue
            row=rows[0];key=(chunk.get("locator",{}).get("source_path"),
                chunk.get("locator",{}).get("physical_page"),row["symbol"],tuple(row["xyz"]))
            wrapped_z_candidates[key].append((ci,li,view,match.start(),literal))
    wrapped_z_repairs={}
    for key,items in wrapped_z_candidates.items():
        if len(items)!=2 or {item[2] for item in items}!={"pdf:raw","pdf:layout"}:continue
        proof={"rule":"same_page_both_native_views_adjacent_xy_and_literal_z_in_established_table",
            "segments":[{"view":view,"locator":{**chunks[ci].get("locator",{}),"chunk_line":li+1},
                         "literal_lines":chunks[ci]["text"].splitlines()[li:li+2]}
                        for ci,li,view,_,_ in items],"no_numeric_value_or_sign_changed":True}
        for ci,li,_,start,literal in items:
            wrapped_z_repairs[(ci,li)]=(chunks[ci]["text"].splitlines()[li][:start]+literal,proof)
    page_counter_candidates={}
    private_margin_candidates={}
    private_margin_progressions=defaultdict(set)
    # Some native PDFs expose Symbol-font page-counter digits as U+F030--39.
    # Restrict their interpretation to an identical isolated SI margin token
    # in both independent views and a repeated physical-page offset. Never
    # normalize private-use glyphs in coordinate numbers or model titles.
    private_digits=str.maketrans({chr(0xf030+i):str(i) for i in range(10)}|
                                {chr(0xf020):" "})
    for key,layout in layout_pages.items():
        page=key[1];raw_chunk=raw_pages.get(key)
        if not raw_chunk or not isinstance(page,int):continue
        witnesses=[];number=None
        for chunk in (raw_chunk,layout):
            lines=chunk.get("text","").splitlines()
            matches=[(i,line) for i,line in enumerate(lines)
                if (re.fullmatch(r"\s*S[\uf030-\uf039]+[\uf020\s]*",line)
                    or re.fullmatch(r"\s*[!.,]+\s*(?:S[-\s]*)?\d+[!.,]*\s*",line,re.I))
                and (i<4 or i>=len(lines)-4)]
            if len(matches)!=1:break
            i,line=matches[0];value=int(re.search(r"\d+",line.translate(private_digits))[0])
            if number is not None and value!=number:break
            number=value
            witnesses.append({**chunk.get("locator",{}),"chunk_line":i+1,
                "literal":line,"view":chunk.get("metadata",{}).get("continuation_group")})
        else:
            private_margin_candidates[key]=(number,witnesses)
            private_margin_progressions[(key[0],page-number)].add(page)
    private_margins={key:proof for key,(number,proof) in private_margin_candidates.items()
        if len(private_margin_progressions[(key[0],key[1]-number)])>=3}
    counter_pages_by_source=defaultdict(set)
    for key,layout in layout_pages.items():
        page=key[1];raw_chunk=raw_pages.get(key)
        if not raw_chunk or not isinstance(page,int):continue
        witnesses=[]
        for chunk in (raw_chunk,layout):
            lines=chunk.get("text","").splitlines()
            if any(re.fullmatch(r"\s*S[-\u00ad\u2010\s]*\d+\s*",line,re.I) for line in lines):
                # An explicit SI counter is independent evidence that a bare
                # integer elsewhere on this page may be a native model title,
                # even when it coincidentally equals the physical page number.
                break
            matches=[i for i,line in enumerate(lines) if line.strip()==str(page)]
            if len(matches)!=1 or not(matches[0]<6 or matches[0]>=len(lines)-6):break
            witnesses.append({**chunk.get("locator",{}),"chunk_line":matches[0]+1,
                "literal":lines[matches[0]],"view":chunk.get("metadata",{}).get("continuation_group")})
        else:
            page_counter_candidates[key]=witnesses
            counter_pages_by_source[key[0]].add(page)
    page_counters={key:proof for key,proof in page_counter_candidates.items()
                   if len(counter_pages_by_source[key[0]])>=3}
    def margin_key(line):
        return re.sub(r"(?:\bS?\d+\s*$|^\s*S?\d+\b)","#",re.sub(r"\s+"," ",line).strip())
    for ci,chunk in enumerate(chunks):
        meta=chunk.get("metadata",{}); group=meta.get("continuation_group","body")
        lines=chunk.get("text","").splitlines()
        layout="layout" in chunk.get("extraction_method","") or meta.get("variant")=="layout" or meta.get("column_layout")
        paired=[]
        for line in lines:
            rows=_rows(line)
            if layout and len(rows)==2: paired.append((rows[0]["end"],rows[1]["start"]))
        if paired: gutters[group].append((ci,int(sorted((a+b)//2 for a,b in paired)[len(paired)//2])))
        if group.startswith("pdf:"):
            for line in lines[:6]+lines[-6:]:
                key=margin_key(line)
                if len(key)>24 and not (_rows(line) or COORD_HEADER.search(key) or ENERGY.search(key) or STATE.search(key) or MULT.search(key)):
                    margin_counts[key].add(chunk.get("locator",{}).get("physical_page",ci))
    for ci, chunk in enumerate(chunks):
        metadata = chunk.get("metadata", {})
        group = metadata.get("continuation_group", "body")
        records = []
        lines=chunk.get("text", "").splitlines()
        page_key=(chunk.get("locator",{}).get("source_path"),chunk.get("locator",{}).get("physical_page"))
        page_counter_proof=page_counters.get(page_key)
        private_margin_proof=private_margins.get(page_key)
        skip=set()
        skip.update(li+1 for (source_ci,li) in wrapped_z_repairs if source_ci==ci)
        if group.startswith("pdf:"):
            for start,line in enumerate(lines):
                if re.match(r"^\s*Downloaded(?:\s+from)?\s*$",line):
                    for end in range(start+1,min(start+100,len(lines))):
                        if re.search(r"\b20\d{2}\b",lines[end]):
                            if not any(_rows(t) for t in lines[start:end+1]): skip.update(range(start,end+1))
                            break
        for li, raw in enumerate(lines, 1):
            if li-1 in skip: continue
            z_repair=wrapped_z_repairs.get((ci,li-1))
            if z_repair:raw=z_repair[0]
            stripped=raw.strip()
            if private_margin_proof and any(raw==w["literal"] and li==w["chunk_line"]
                    and group==w["view"] for w in private_margin_proof):
                continue
            if page_counter_proof and stripped==str(page_key[1]):
                # The same sole integer sits in the page margin in both
                # independent views and follows at least three physical page
                # counters. A repeated molecular title/count on that page
                # prevents this rule from applying.
                continue
            if group.startswith("pdf:") and (li<=6 or li>len(lines)-6) and re.fullmatch(
                    r"RESEARCH|WWW\.NATURE\.COM/NATURE\s*\|\s*\d+|doi:\s*10\.\d{4,9}/\S+",stripped,re.I):
                # These literal publisher header/footer lines are emitted
                # between otherwise continuous native coordinate pages.
                continue
            if group.startswith("pdf:") and re.fullmatch(r"(?:S[-\s]*\d+[!.,]+|[!.,]+)",stripped,re.I):
                # Text-layer punctuation and punctuated SI page furniture
                # do not terminate a native atom table between PDF pages.
                continue
            if (FOOTER.match(stripped) and not stripped.isdigit()) or FURNITURE.search(stripped):
                continue
            if group.startswith("pdf:") and len(margin_counts.get(margin_key(raw),()))>=3:
                continue
            loc = dict(chunk.get("locator", {})); loc["chunk_line"] = li
            if z_repair:loc["wrapped_z_evidence"]=z_repair[1]
            if private_margin_proof:
                loc["private_margin_counter_evidence"]={
                    "rule":"identical_isolated_nonstandard_native_counter_in_both_views_with_repeated_page_offset",
                    "witnesses":private_margin_proof}
            if page_counter_proof:
                loc["page_counter_evidence"]={"rule":"unique_margin_counter_matches_physical_page_in_both_views",
                    "witnesses":page_counter_proof}
            if metadata.get("cells"):
                loc["cells"]=[c.get("cell",c.get("column")) for c in metadata["cells"]]
            if "line_start" in loc:
                loc["line"] = loc["line_start"] + li - 1
            records.append({"text": raw, "locator": loc, "chunk": ci, "method": chunk.get("extraction_method", "unknown"),
                            "flags": [*chunk.get("quality_flags", []),*(
                                ["pdf_literal_z_line_continuation_reconstructed"] if z_repair else [])], "metadata": metadata})
        if group=="pdf:raw":
            key=(chunk.get("locator",{}).get("source_path"),chunk.get("locator",{}).get("physical_page"))
            records=_pdf_annotation_order(records,layout_pages.get(key))
        paired = []
        for r in records:
            rows = _rows(r["text"])
            if len(rows) == 2:
                paired.append((rows[0]["end"], rows[1]["start"]))
        # Only PDF layout or explicit fixed-column source permits this ordering.
        layout = "layout" in chunk.get("extraction_method", "") or metadata.get("variant") == "layout" or metadata.get("column_layout")
        nearby=min(gutters.get(group,()),key=lambda item:abs(item[0]-ci),default=None)
        inferred=bool(layout and not paired and nearby and abs(nearby[0]-ci)<=4 and
                      any(rows and rows[0]["start"]>=nearby[1] for r in records if (rows:=_rows(r["text"]))))
        if layout and (paired or inferred):
            # Boundary in the whitespace gutter preceding the second tuple.
            split = int(sorted((a+b)//2 for a,b in paired)[len(paired)//2]) if paired else nearby[1]
            columns = [[], []]
            # A page can start with full-width prose and introduce a two-column
            # atom table farther down. Keep the prose before the first native
            # atom tuple in its own reading order; splitting it creates a false
            # right-lane caption between the left and right table continuations.
            # A tuple is the source-layout boundary proof, not a chemistry guess.
            def native_tuple_on_line(record):
                # An energy-table label such as 46-P or IM13-S is not a P/S
                # atom merely because three energies follow it. For embedded
                # right-lane rows, require the identical complete same-page
                # raw tuple; ordinary complete rows remain independent.
                if _rows(record["text"]):return True
                key=(record["locator"].get("source_path"),record["locator"].get("physical_page"))
                for match in ATOM.finditer(record["text"]):
                    parsed=_rows(match.group())
                    if len(parsed)==1 and any(all(old[k]==parsed[0][k]
                            for k in ("symbol","xyz","atom_label"))
                            for old,_ in raw_coordinate_rows.get(key,())):
                        return True
                return False
            first_atom=next((i for i,r in enumerate(records) if native_tuple_on_line(r)),0)
            fullwidth_prose=[r for r in records[:first_atom]
                if len(r["text"])>split+20 and len(r["text"].split())>=12
                and not (COORD_HEADER.search(r["text"]) or ENERGY.search(r["text"])
                         or STATE.search(r["text"]) or MULT.search(r["text"]))
                and not re.search(r"\s{4,}",r["text"][max(0,split-5):split+5])]
            fullwidth_coordinate_heading=any(COORD_HEADER.search(r["text"])
                and len(r["text"].rstrip())>split+5 for r in records[:first_atom])
            fullwidth_coordinate_heading=fullwidth_coordinate_heading or any(
                COORD_HEADER.search(r["text"]) and any(literal==re.sub(r"\s+"," ",r["text"].strip())
                    for literal,_ in raw_literal_lines.get((r["locator"].get("source_path"),
                        r["locator"].get("physical_page")),()))
                for r in records[:first_atom])
            fullwidth_coordinate_heading=fullwidth_coordinate_heading or any(
                re.match(r"^\s*\d+[.)]\s+.*\bgeometr(?:y|ies)\b",r["text"],re.I)
                and len(r["text"].rstrip())>split+5 for r in records[:first_atom])
            fullwidth_coordinate_heading=fullwidth_coordinate_heading or bool(first_atom and
                COORD_HEADER.search(records[first_atom]["text"][:split]))
            prefix=records[:first_atom] if paired and (len(fullwidth_prose)>=3 or fullwidth_coordinate_heading) else []
            lane_records=records[first_atom:] if prefix else records
            # One physical page can contain two consecutive *horizontal*
            # coordinate bands separated by a full-width section. Whole-page
            # column-major ordering would insert that section in the middle of
            # the upper table and then mix its right lane with the lower one.
            # Use raw native order as independent evidence for a band boundary:
            # every unique literal tuple above it (in both columns) must occur
            # before the same raw heading, and all tuples below it after it.
            native_tuple_order=[]
            for li,item in enumerate(lane_records):
                key=(item["locator"].get("source_path"),item["locator"].get("physical_page"))
                for match in ATOM.finditer(item["text"]):
                    parsed=_rows(match.group())
                    if len(parsed)!=1:continue
                    row=parsed[0]
                    proofs=[proof for old,proof in raw_coordinate_rows.get(key,())
                        if all(old[k]==row[k] for k in ("symbol","xyz","atom_label"))]
                    native_tuple_order.append((li,1 if match.start("symbol")<split else 2,
                        proofs[0]["chunk_line"] if len(proofs)==1 else None))
            band_boundaries={}
            for li,item in enumerate(lane_records):
                line=item["text"];literal=re.sub(r"\s+"," ",line.strip())
                if not literal or not re.search(r"[A-Za-z]",literal) or ATOM.search(line):continue
                key=(item["locator"].get("source_path"),item["locator"].get("physical_page"))
                witnesses=[proof for text,proof in raw_literal_lines.get(key,()) if text==literal]
                above=[v for v in native_tuple_order if v[0]<li]
                below=[v for v in native_tuple_order if v[0]>li]
                if (len(witnesses)!=1 or {v[1] for v in above}!={1,2}
                        or any(v[2] is None for v in above+below)):continue
                proof=witnesses[0];start=proof["chunk_line"];end=start+proof.get("literal_line_span",1)-1
                if max(v[2] for v in above)>=start or (below and min(v[2] for v in below)<=end):continue
                band_boundaries[li]={"rule":"same_page_raw_heading_separates_all_literal_tuples_above_and_below",
                    "raw_heading_locator":proof,"literal_heading":line,
                    "upper_tuple_count":len(above),"lower_tuple_count":len(below)}
            bands=[];current_columns=columns
            current_band=0
            for source_row_index,r in enumerate(lane_records):
                if source_row_index in band_boundaries:
                    bands.append(current_columns);current_columns=[[],[]];current_band+=1
                    copy=dict(r)
                    copy["locator"]={**r["locator"],"horizontal_band":current_band,
                        "horizontal_band_boundary_evidence":band_boundaries[source_row_index]}
                    copy["flags"]=[*r["flags"],"source_proven_fullwidth_band_boundary"]
                    current_columns[0].append(copy)
                    continue
                boundary=split;spill_proof=None
                line=r["text"]
                key=(r["locator"].get("source_path"),r["locator"].get("physical_page"))
                whole_literal=re.sub(r"\s+"," ",line.strip())
                header_witnesses=[proof for literal,proof in raw_literal_lines.get(key,())
                    if literal==whole_literal]
                if (len(line)>split and len(line)-len(line.lstrip())<split-8
                        and line[split:].strip() and not ATOM.search(line)
                        and re.search(r"[A-Za-z]",line[:split])
                        and not re.search(r"\s{4,}",line[max(0,split-5):split+5])
                        and len(header_witnesses)==1):
                    # A long native title or annotation can span the nominal
                    # gutter, even while atom rows below it are truly two
                    # columns. A continuous literal with no intercolumn gap
                    # and an identical same-page raw line is not two headers.
                    boundary=len(line)
                    spill_proof={"rule":"continuous_native_header_identical_in_same_page_raw_and_layout",
                        "original_gutter":split,"native_row_start":boundary,
                        "literal_annotation":line,"raw_annotation_locator":header_witnesses[0]}
                if (0<split<len(line) and line[split-1].isdigit() and line[split].isdigit()
                        and re.fullmatch(r"\d+\s*",line[split:])
                        and ENERGY.search(line[:split]) and not ATOM.search(line)):
                    # A gutter falling inside the last digits of a left-lane
                    # energy creates an apparent integer XYZ atom count in
                    # the otherwise empty right lane. Its original unsplit
                    # numeric token is a direct source proof; retain it whole.
                    boundary=len(line)
                    spill_proof={"rule":"original_gutter_cuts_final_left_energy_numeric_token",
                        "original_gutter":split,"native_row_start":boundary,
                        "literal_annotation":line,"right_numeric_fragment":line[split:]}
                # A long left-column energy annotation can cross the median
                # whitespace gutter, leaving e.g. "u. H x y z" in the right
                # cell. Recover the actual native row boundary only when its
                # alignment is proved by this page's paired rows and the exact
                # full coordinate tuple occurs independently in raw text on
                # the same page. Keep the entire energy annotation in the left
                # cell; never relax the general coordinate-row recognizer.
                right_starts=[b for _,b in paired]
                key=(r["locator"].get("source_path"),r["locator"].get("physical_page"))
                if right_starts and spill_proof is None:
                    for match in ATOM.finditer(r["text"]):
                        # An energy suffix such as cm-1 can be captured as
                        # the optional integer atom index. The observed native
                        # column alignment decides whether the tuple starts at
                        # that index or at its element, never its plausibility.
                        starts=[match.start(),match.start("symbol")]
                        start=next((v for v in starts if v>=split and
                            any(abs(v-anchor)<=2 for anchor in right_starts)),None)
                        left_literal=re.sub(r"\s+"," ",r["text"][:start].strip()) if start is not None else ""
                        left_witnesses=[proof for literal,proof in raw_literal_lines.get(key,())
                            if literal==left_literal]
                        if (start is None
                                or r["text"][match.end():].strip() or not r["text"][split:start].strip()
                                or not (ENERGY.search(r["text"][:start]) or left_witnesses)):
                            continue
                        rows=_rows(r["text"][start:])
                        if len(rows)!=1:continue
                        row=rows[0]
                        matches=[loc for old,loc in raw_coordinate_rows.get(key,())
                            if all(old[k]==row[k] for k in ("symbol","xyz","atom_label"))]
                        if len(matches)!=1:continue
                        boundary=start
                        spill_proof={"rule":"same_page_raw_tuple_and_paired_column_alignment",
                            "original_gutter":split,"native_row_start":start,
                            "raw_coordinate_locator":matches[0],"literal_row":r["text"][start:],
                            "left_annotation_spill":r["text"][split:start],
                            "matching_raw_annotation_locators":left_witnesses}
                        break
                for lane, text in enumerate((r["text"][:boundary], r["text"][boundary:])):
                    copy = dict(r); copy["text"] = text
                    copy["locator"] = {**r["locator"], "column": lane+1}
                    if band_boundaries:
                        copy["locator"]["horizontal_band"]=current_band
                    if source_row_index in band_boundaries:
                        copy["locator"]["horizontal_band_boundary_evidence"]=band_boundaries[source_row_index]
                    copy["flags"] = [*r["flags"], "column_major_reconstruction"]
                    if spill_proof:
                        copy["locator"]["column_boundary_evidence"]=spill_proof
                        copy["flags"].append("pdf_column_annotation_spill_reconstructed")
                    current_columns[lane].append(copy)
            bands.append(current_columns)
            records = prefix + [item for band in bands for column in band for item in column]
            # Native word-processor tables can wrap an element onto the line
            # above its three coordinates. Rejoin only adjacent same-lane
            # literal spans when the *exact* tuple independently occurs once
            # in raw text on this same PDF page. This cannot supply a missing
            # number, fix a sign, reorder atoms or borrow another page's row.
            joined=[];skip_following=set()
            for i,r in enumerate(records):
                if i in skip_following:continue
                symbol=_symbol(r["text"].strip())
                if symbol and i+1<len(records):
                    loc=r["locator"];elements=[];numeric_rows=[]
                    for item in records[i:i+8]:
                        iloc=item["locator"]
                        if (iloc.get("physical_page")!=loc.get("physical_page")
                                or iloc.get("column")!=loc.get("column")
                                or (elements and iloc["chunk_line"]!=elements[-1]["locator"]["chunk_line"]+1)
                                or not _symbol(item["text"].strip())):break
                        elements.append(item)
                    for item in records[i+len(elements):i+2*len(elements)]:
                        iloc=item["locator"];numbers=item["text"].strip().split()
                        previous=(numeric_rows or elements)[-1]["locator"]
                        if (len(numbers)!=3 or not all(FLOAT.fullmatch(v) for v in numbers)
                                or iloc.get("physical_page")!=loc.get("physical_page")
                                or iloc.get("column")!=loc.get("column")
                                or iloc["chunk_line"]!=previous["chunk_line"]+1):break
                        numeric_rows.append(item)
                    recovered=[];witness_indices=[]
                    key=(loc.get("source_path"),loc.get("physical_page"))
                    if len(elements)==len(numeric_rows):
                        for element,following in zip(elements,numeric_rows):
                            candidate=element["text"].strip()+" "+following["text"].strip()
                            rows=_rows(candidate)
                            witnesses=[(wi,proof) for wi,(old,proof) in enumerate(raw_coordinate_rows.get(key,()))
                                if len(rows)==1 and all(old[k]==rows[0][k]
                                    for k in ("symbol","xyz","atom_label"))]
                            if len(witnesses)!=1:break
                            wi,proof=witnesses[0];witness_indices.append(wi)
                            copy=dict(element);copy["text"]=candidate
                            copy["locator"]={**element["locator"],"wrapped_row_evidence":{
                                "rule":"ordered_same_lane_literal_spans_and_unique_consecutive_same_page_raw_tuples",
                                "source_segments":[{"literal":element["text"],"locator":element["locator"]},
                                    {"literal":following["text"],"locator":following["locator"]}],
                                "raw_coordinate_locator":proof}}
                            copy["flags"]=[*element["flags"],"pdf_wrapped_row_reconstructed"]
                            recovered.append(copy)
                    if (recovered and len(recovered)==len(elements)
                            and witness_indices==list(range(witness_indices[0],witness_indices[0]+len(elements)))):
                        joined.extend(recovered)
                        skip_following.update(range(i+1,i+2*len(elements)));continue
                joined.append(r)
            records=joined
        streams[group].extend(records)
    # Occasionally an author table wraps the next element onto the end of a
    # preceding complete atom row: ``H x y z H`` / ``x y z``. Recover these
    # two literal tuples only when both independent page views exhibit the
    # identical two-line pattern in one lane. No source number/sign is added.
    def dangling_atom_pairs(records):
        pairs=[]
        for i,record in enumerate(records[:-1]):
            fields=record["text"].translate(NORMALIZATION).split()
            if (len(fields)!=5 or not _symbol(fields[0]) or not _symbol(fields[-1])
                    or not all(FLOAT.fullmatch(v) for v in fields[1:4])):continue
            following=next(((j,r) for j,r in enumerate(records[i+1:i+5],i+1)
                if r["text"].strip()),None)
            if following is None:continue
            j,next_record=following;numbers=next_record["text"].translate(NORMALIZATION).split()
            if (len(numbers)!=3 or not all(FLOAT.fullmatch(v) for v in numbers)
                    or any(record["locator"].get(k)!=next_record["locator"].get(k)
                           for k in ("source_path","physical_page","column"))):continue
            first=" ".join(fields[:4]);second=fields[-1]+" "+" ".join(numbers)
            rows=_rows(first)+_rows(second)
            if len(rows)!=2:continue
            fingerprint=[(r["symbol"],tuple(r["xyz"]),r["atom_label"]) for r in rows]
            pairs.append((i,j,first,second,fingerprint))
        return pairs
    raw_pairs=dangling_atom_pairs(streams.get("pdf:raw",[]))
    layout_pairs=dangling_atom_pairs(streams.get("pdf:layout",[]))
    for raw_pair in raw_pairs:
        ri,rj,first,second,fingerprint=raw_pair
        rloc=streams["pdf:raw"][ri]["locator"]
        matches=[pair for pair in layout_pairs if pair[-1]==fingerprint and all(
            streams["pdf:layout"][pair[0]]["locator"].get(k)==rloc.get(k)
            for k in ("source_path","physical_page"))]
        if len(matches)!=1:continue
        li,lj,_,_,_=matches[0]
        proof={"rule":"same_page_both_views_complete_tuple_with_dangling_element_and_following_three_numbers",
            "raw_segments":[{"literal":streams["pdf:raw"][j]["text"],"locator":streams["pdf:raw"][j]["locator"]}
                            for j in (ri,rj)],
            "layout_segments":[{"literal":streams["pdf:layout"][j]["text"],"locator":streams["pdf:layout"][j]["locator"]}
                               for j in (li,lj)],"no_numeric_value_or_sign_changed":True}
        for group,indices in (("pdf:raw",(ri,rj)),("pdf:layout",(li,lj))):
            for index,text in zip(indices,(first,second)):
                old=streams[group][index]
                streams[group][index]={**old,"text":text,
                    "locator":{**old["locator"],"dangling_element_continuation_evidence":proof},
                    "flags":[*old["flags"],"pdf_dangling_element_line_continuation_reconstructed"]}
    # PDF text placement can join a printed two-integer Gaussian-style state
    # line, e.g. raw ``0 3`` versus layout ``03``. Preserve the raw separation
    # only with a same-page raw witness and the next three exact native tuples
    # as its scope anchor. This is a text reconciliation, not a q/M assignment;
    # it prevents 03/12 from becoming invented XYZ counts or model labels.
    def next_native_prefix(records,index):
        out=[]
        for record in records[index+1:index+257]:
            text=record["text"].strip()
            if not text:continue
            rows=_rows(text)
            if len(rows)==1:
                row=rows[0];out.append((row["symbol"],tuple(row["xyz"]),row["atom_label"]))
                if len(out)==3:return out
            elif not re.fullmatch(r"[+\-]?\d+(?:\s+\d+)?",text):break
        return []
    raw_integer_pairs=[]
    for i,record in enumerate(streams.get("pdf:raw",[])):
        text=record["text"].translate(NORMALIZATION).strip()
        if re.fullmatch(r"[+\-]?\d+\s+[1-9]\d?",text):
            fingerprint=next_native_prefix(streams["pdf:raw"],i)
            if fingerprint:raw_integer_pairs.append((record,text,fingerprint))
    for i,record in enumerate(streams.get("pdf:layout",[])):
        text=record["text"].translate(NORMALIZATION).strip()
        if not re.fullmatch(r"[+\-]?\d{2,4}",text):continue
        fingerprint=next_native_prefix(streams["pdf:layout"],i)
        witnesses=[(raw,pair) for raw,pair,prefix in raw_integer_pairs
            if pair.replace(" ","").replace("\t","")==text and prefix==fingerprint
            and all(raw["locator"].get(k)==record["locator"].get(k)
                    for k in ("source_path","physical_page"))]
        if len(witnesses)==1 and fingerprint:
            raw,pair=witnesses[0]
            record["locator"]={**record["locator"],"integer_pair_separation_evidence":{
                "rule":"same_page_raw_integer_pair_and_next_three_exact_native_rows",
                "literal_layout":record["text"],"literal_raw":raw["text"],
                "raw_locator":raw["locator"],"coordinate_scope_fingerprint":fingerprint,
                "electronic_state_assignment_performed":False}}
            record["text"]=pair
            record["flags"]=[*record["flags"],"pdf_integer_pair_separation_reconstructed"]
    return streams


_CHARGE_DIGITS = "⁰¹²³⁴⁵⁶⁷⁸⁹"
_CHARGE_SIGNS = "+−⁺⁻¯￣-"
_CHARGE_TRANSLATION = str.maketrans(_CHARGE_DIGITS + "⁺⁻−¯￣", "0123456789+----")
_FORMULA_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
_FORMULA_ABBREVIATIONS = {"Me", "Et", "Pr", "iPr", "nPr", "Bu", "tBu", "nBu", "iBu", "sBu",
                          "Ph", "Cy", "Bn", "Cp", "COD", "COE", "NHC", "Tf", "Otf", "Ar", "R", "L", "X",
                          "en", "bpy", "phen", "py", "dppe", "dppp", "n"}
_FORMULA_TOKEN = re.compile("|".join(re.escape(t) for t in sorted(set(ELEMENTS) | _FORMULA_ABBREVIATIONS,
                                                                 key=lambda t: (-len(t), t))) + r"|\d+|[()[\]]")
_STATE_TITLE_PREFIX = re.compile(r"^[\[(]?(?:TS|INT|IM|RC|PC|MIN|Intermediate)(?=\d|[\s_\-\])]|$)|^[\[(]?Transition state\b", re.I)
_BRACKET_FORMULA_CHARGE = re.compile(
    r"(?P<formula>\[[A-Za-z0-9₀₁₂₃₄₅₆₇₈₉()[\]\-]+\])"
    r"(?P<notation>[ \t]*(?:\^[ \t]*)?(?:(?:[0-9" + _CHARGE_DIGITS + r"]+[ \t]*)?[" + _CHARGE_SIGNS + r"]|"
    r"[" + _CHARGE_SIGNS + r"][ \t]*[0-9" + _CHARGE_DIGITS + r"]+))"
    r"(?![\w" + _CHARGE_DIGITS + _CHARGE_SIGNS + r"]|\.\d)")
_BARE_FORMULA_CHARGE = re.compile(
    r"(?<![\w\]])(?P<formula>[A-Z][A-Za-z0-9₀₁₂₃₄₅₆₇₈₉]*(?:\([A-Za-z0-9₀₁₂₃₄₅₆₇₈₉]+\)[0-9₀₁₂₃₄₅₆₇₈₉]*)*)"
    r"(?P<notation>(?:\^(?:[0-9" + _CHARGE_DIGITS + r"]*)|[" + _CHARGE_DIGITS + r"]*)[" + _CHARGE_SIGNS + r"])"
    r"(?![\w" + _CHARGE_DIGITS + _CHARGE_SIGNS + r"]|\.\d)")


def _formula_fragment(text):
    """Validate a compact chemical/ligand formula, without inferring its state."""
    text = text.translate(_FORMULA_SUBSCRIPTS)
    tokens = list(_FORMULA_TOKEN.finditer(text))
    if "".join(token[0] for token in tokens) != text or not any(token[0] in ATOMIC_NUMBERS for token in tokens):
        return False
    stack = []
    for token in tokens:
        if token[0] in ("(", "["):
            stack.append(token[0])
        elif token[0] in (")", "]"):
            if not stack or stack.pop() != {")": "(", "]": "["}[token[0]]:
                return False
    return not stack


def _state_title(line):
    """Recognize local title boundaries, including unnumbered TS descriptions."""
    text = line.translate(NORMALIZATION).strip()
    # Common wrapping fragments of a longer source title do not introduce a
    # new molecule. Otherwise "... open-shell singlet DFT truncated\nmodel"
    # would erase the electronic-state evidence on the immediately prior line.
    if re.fullmatch(r"(?:truncated\s+)?model|only|(?:QM[-\s]?region\s+)?atoms(?:\s+only)?",text,re.I):
        return False
    if not text or COORD_HEADER.search(text) or ENERGY.search(text) or STATE.search(text) or MULT.search(text):
        # A title can include explicit q/M; the leading structure name still
        # bounds its state, whereas a standalone state line does not.
        if not _STATE_TITLE_PREFIX.match(text):
            return False
    if re.fullmatch(r"[+\-]?\d+\s+\d+", text) or re.match(r"^(?:q|M)\s*=", text):
        return False
    if re.search(r"\b(?:general|discussion|all structures|all complexes|unless|methods|references|respectively)\b", text, re.I):
        return False
    if _STATE_TITLE_PREFIX.match(text):
        return True
    if re.match(r"^\d+[a-z]?(?:\b|[-_])|^[IVX]{1,8}$", text, re.I):
        return True
    if re.search(r"\b(?:singlet|doublet|triplet|quartet|quintet|sextet|septet|octet|nonet|shell|symmetry)\b", text, re.I):
        return False
    return bool(LABEL.fullmatch(text) or _formula_fragment(text.rstrip(_CHARGE_SIGNS + _CHARGE_DIGITS)))


def _formula_charge_annotations(line):
    """Read a formula suffix only in a compact formula or structure title.

    Baseline digits in bare formulas are atom counts (NH4+ has q=+1).
    Brackets, a caret or superscript digits distinguish charge magnitudes.
    A PDF macron is accepted only at the same suffix position as a minus.
    """
    text = line.strip()
    if len(text) >= 180 or ENERGY.search(text) or re.search(
            r"\b(?:general|discussion|all structures|all complexes|unless|methods|references|respectively|oxidation)\b|"
            r"(?:->|=>|→|⇌|=|\s[\-−]\s)", re.split(r";|\b(?:charge|multiplicity|q\s*=|M\s*=)", text, maxsplit=1, flags=re.I)[0], re.I):
        return []
    titled = _state_title(text)
    annotations = []
    bracket_matches = list(_BRACKET_FORMULA_CHARGE.finditer(text))
    for match in bracket_matches + list(_BARE_FORMULA_CHARGE.finditer(text)):
        if any(other.start() <= match.start() < other.end() for other in bracket_matches if other is not match):
            continue
        formula, notation = match["formula"], match["notation"]
        if re.search(r"\b(?:no|without|excluding|excluded|removed|absence\s+of)\s*$",
                text[:match.start()],re.I):
            # A title such as 'TS-1, no NMe3+' names an omitted charged
            # fragment, not a +1 charge on the represented atom pool. Keep
            # the literal title as provenance; this does not establish q=0.
            continue
        # A compact bracketed molecular identifier can separate chemical
        # fragments by a bond hyphen, e.g. [L3Pd-B(9)]+. The suffix is the
        # explicit whole-model charge, not the bond hyphen or atom index.
        valid_formula = _formula_fragment(formula)
        if formula.startswith("[") and "-" in formula:
            parts=formula[1:-1].split("-")
            valid_formula=all(part and _formula_fragment(part) for part in parts)
        if not valid_formula:
            continue
        # Fe(II) names an oxidation state, not the charge of this atom pool.
        if not formula.startswith("[") and re.search(r"\([IVX]+\)", formula):
            continue
        if not titled and text != match[0].strip():
            continue
        # Whitespace plus an ordinary minus is subtraction, not an unambiguous
        # formula suffix; retain Unicode superscript/macron spacing from PDFs.
        if re.search(r"\s", notation) and not any(c in notation for c in _CHARGE_DIGITS + "⁺⁻¯￣^"):
            continue
        normalized = notation.translate(_CHARGE_TRANSLATION).replace("^", "").replace(" ", "").replace("\t", "")
        if not re.fullmatch(r"(?:\d+[+\-]|[+\-]\d*|[+\-])", normalized):
            continue
        magnitude = int(normalized.strip("+-") or "1")
        if not 1 <= magnitude <= 50:
            continue
        charge = -magnitude if "-" in normalized else magnitude
        annotation = {"literal": line, "formula": formula, "notation": notation,
                      "total_charge": charge, "scope": "structure_title_formula"}
        atomic = re.fullmatch(r"([A-Z][a-z]?)(\d+)", formula)
        if atomic and notation in ("+", "-", "−"):
            # Fe2+ can mean Fe(2+) or a charged Fe2 formula. Hold the literal
            # ambiguity instead of declaring a neutral species by default.
            sign = -1 if charge < 0 else 1
            annotation.update(total_charge=None, scope="ambiguous_atomic_charge_typography",
                              candidate_total_charges=sorted({charge, sign * int(atomic[2])}))
        annotations.append(annotation)
    return annotations


def _state(headers, symbols, qdefault, mdefault, compact=None):
    # Pending text may include a paper-wide discussion. Start at the last
    # recognizable structure heading; only local statements assign a state.
    scoped = list(headers)
    last_title = None
    for i, line in enumerate(headers):
        if _state_title(line):
            annotations = _formula_charge_annotations(line)
            standalone = any(line.strip() == (a["formula"] + a["notation"]).strip() for a in annotations)
            # A separately printed charged formula immediately below a named
            # title/state declaration belongs to that title. Retain preceding
            # explicit q so contradictory source evidence remains visible.
            if standalone and last_title is not None and _STATE_TITLE_PREFIX.match(headers[last_title].strip()) and not any(
                    _formula_charge_annotations(previous) for previous in headers[last_title:i]):
                continue
            scoped=headers[i:]
            last_title = i
    scoped=[line for line in scoped if len(line)<180 and not re.search(r"\b(?:general|discussion|all structures|all complexes|unless|methods|references|calculated as|were calculated|respectively)\b",line,re.I)]
    text = "\n".join(line.translate(NORMALIZATION) for line in scoped)
    charge_annotations = [annotation for line in scoped for annotation in _formula_charge_annotations(line)]
    ambiguous_lines = {line for line in scoped if
                       sum(annotation["literal"] == line for annotation in charge_annotations) > 1 or
                       (re.search(r"\s\+\s", line) and any(a["literal"] == line for a in charge_annotations))}
    unresolved_formula_scope = bool(ambiguous_lines or any(a["total_charge"] is None for a in charge_annotations))
    qs = [annotation["total_charge"] for annotation in charge_annotations
          if annotation["literal"] not in ambiguous_lines and annotation["total_charge"] is not None]
    qs += [int(x) for x in STATE.findall(text)]
    ms = [int(x) for x in MULT.findall(text)]
    if compact is not None:
        qs.append(compact[0]); ms.append(compact[1])
    # Gaussian-style SI blocks often print q M directly beneath a named header.
    for literal in scoped:
        line = literal.translate(NORMALIZATION)
        if re.fullmatch(r"[+\-]?\d+\s+\d+",line.strip()):
            qline,mline=map(int,line.split())
            if abs(qline)<=50 and 1<=mline<=20:
                qs.append(qline); ms.append(mline)
        inline=re.search(r"(?:\t+| {2,})([+\-]?\d+)\s+(\d+)(?:\s*\([^)]*\))?\s*$",line)
        if inline:
            qline,mline=map(int,inline.groups())
            if abs(qline)<=50 and 1<=mline<=20:
                qs.append(qline); ms.append(mline)
    # Compact explicitly named q/M only; two naked integers are not evidence.
    qs += [int(x) for x in re.findall(r"\bq\s*=\s*([+\-]?\d+)", text, re.I)]
    ms += [int(x) for x in re.findall(r"\bM\s*=\s*(\d+)", text)]
    words = {"singlet":1,"doublet":2,"triplet":3,"quartet":4,"quintet":5,"sextet":6,"septet":7,"octet":8,"nonet":9}
    ms += [words[w.lower()] for w in re.findall(r"\b("+"|".join(words)+r")\b", text, re.I)]
    q = qs[-1] if qs else None if unresolved_formula_scope else qdefault
    m = ms[-1] if ms else mdefault
    flags = []
    if unresolved_formula_scope and not qs: flags.append("ambiguous_formula_charge_scope")
    if qs and any(a.get("candidate_total_charges") and q not in a["candidate_total_charges"] for a in charge_annotations):
        flags.append("conflicting_charge_annotations")
    if len(set(qs)) > 1: flags.append("conflicting_charge_annotations")
    if len(set(ms)) > 1: flags.append("conflicting_multiplicity_annotations")
    oss = bool(re.search(r"open[\s-]*shell\s+singlet|(?:broken[\s-]*symmetry|\bBS)\s+(?:open[\s-]*shell\s+)?singlet|singlet\s+(?:di|bi)radical", text, re.I))
    if ms and m==1 and re.search(r"\(\s*open[\s-]*shell\s*\)",text,re.I): oss=True
    if oss and not ms: m = 1
    if oss and m!=1:
        flags.append("OSS_multiplicity_scope_conflict"); oss=False
    electrons = sum(ATOMIC_NUMBERS[s] for s in symbols) - q if q is not None else None
    if m is not None and m < 1: flags.append("invalid_multiplicity")
    if electrons is not None and m is not None and (electrons - (m-1)) % 2:
        flags.append("electron_spin_parity_conflict")
    if q is None: flags.append("charge_unassigned")
    if m is None: flags.append("multiplicity_unassigned")
    return {"total_charge": q, "multiplicity": m,
            "charge_assignment": "source_local_text" if qs else "source_formula_scope_unresolved" if unresolved_formula_scope else "user_policy_default" if q is not None else "unassigned",
            "multiplicity_assignment": "source_local_text" if ms or oss else "user_policy_default" if m is not None else "unassigned",
            "open_shell": True if oss or (m is not None and m>1) else False if re.search(r"closed[\s-]*shell",text,re.I) else None,
            "open_shell_singlet": oss, "electron_count": electrons,
            "evidence": scoped if qs or ms or oss or charge_annotations else [], "charge_annotations": charge_annotations}, flags


def _plausibility(symbols, coords):
    flags, alarms = [], []
    # Grid avoids O(N^2) for very large supplied structures.
    buckets = defaultdict(list)
    for i, (s, xyz) in enumerate(zip(symbols, coords)):
        key = tuple(math.floor(v / 2) for v in xyz)
        for dx in (-1,0,1):
            for dy in (-1,0,1):
                for dz in (-1,0,1):
                    for j in buckets.get((key[0]+dx,key[1]+dy,key[2]+dz), []):
                        d = math.dist(xyz, coords[j])
                        if d < .05 or d < .65*(RADII.get(s,.8)+RADII.get(symbols[j],.8)):
                            alarms.append({"atoms_1based":[j+1,i+1], "distance_angstrom":round(d,8)})
        buckets[key].append(i)
    if alarms: flags.append("severe_atom_overlap")
    if coords and max(abs(v) for xyz in coords for v in xyz) > 10000:
        flags.append("extreme_coordinate_magnitude")
    return flags, alarms[:100]


def _label(headers, fallback):
    candidates=[]
    for raw in reversed(headers):
        text = raw.strip().strip(";:")
        # Bare numeric titles and page numbers share their spelling. The
        # record parser scopes titles before placing them in these headers;
        # a retained local title must not then be discarded as page furniture.
        if (not text or not re.search(r"[A-Za-z0-9]",text) or FURNITURE.search(text)
                or (FOOTER.match(text) and not text.isdigit())
                or re.fullmatch(r"S[-\s]*\d+[!.,]+",text,re.I)
                or re.match(r"^(?:Force|Displ|Item\s+Max|Pointgroup|Using\s+Gaussian|Statistical\s+Thermodynamic)\b",text,re.I)):
            continue
        coordinate_heading=re.search(r"\b(?:cartesian\s+)?coordinates?\b",text,re.I)
        if coordinate_heading and _unit_declaration(text):
            prefix=text[:coordinate_heading.start()].strip()
            if prefix and not re.match(r"^(?:Center|Atomic|Number|Atom|Type|Element|Symbol)\b",prefix,re.I):text=prefix
            else:continue
        elif COORD_HEADER.search(text):continue
        elif re.match(r"^(?:coordinate\s+|length\s+)?units?\s*[:=]",text,re.I):continue
        energy_caption=bool(re.search(r"\b(?:low(?:er|est)?|high(?:er|est)?)\s+energy\s+conformer\b",text,re.I)
            and not re.search(r"\b(?:SCF|Enthalpy|Gibbs|Correction)\b|\bEnergy\s*[:=]",text,re.I))
        if ENERGY.search(text) and not energy_caption and not re.match(r"^(?:TS|INT|Int|IM|\d+[a-z])", text): continue
        split_pattern=r"\b(?:Charge|Multiplicity|q\s*=|M\s*=|E\s*=|G\s*=)" if energy_caption else r"\b(?:Charge|Multiplicity|q\s*=|M\s*=|energy|E\s*=|G\s*=)"
        text = re.split(split_pattern, text, maxsplit=1, flags=re.I)[0].strip(" ,;:")
        if "\t" in text and text.split("\t",1)[0].strip(): text=text.split("\t",1)[0].strip()
        if text and len(text) < 160 and not text.startswith(("#","%","$","---")) and not re.fullmatch(r"[+\-]?\d+\s+\d+",text):
            candidates.append(re.sub(r"\s+"," ",text))
    # A local model/structure identifier outranks a following stereochemical
    # caption or an optimization-convergence row. Keep the full literal title
    # instead of turning a caption such as '(cis, syndiotactic dyad)' into the
    # model's identity when syn-(R,R)-29 is explicitly printed above it.
    for candidate in candidates:
        if (_STATE_TITLE_PREFIX.match(candidate) or re.match(r"^Structure\s+\S+",candidate,re.I)
                or re.match(r"^\d+[a-z]?(?:\b|[-_])",candidate,re.I)
                or (not re.search(r"\s",candidate) and re.search(r"\d",candidate))):
            return candidate
    return candidates[0] if candidates else fallback


def _numeric_structure_title(records, index, active, numeric=False, chunks=None):
    """Scope a bare numeric title to a following local coordinate table.

    A number alone cannot distinguish a title, XYZ atom count and page footer.
    XYZ counts are consumed separately. Here a title must reach atom rows in
    the same page/column through only local coordinate/state/energy headings.
    A bare number at the start of an ongoing next-page table stays furniture;
    the number at the end of a page can never borrow next-page rows as proof.
    """
    record = records[index]
    locator = record["locator"]
    scope = tuple(locator.get(key) for key in ("physical_page", "column"))
    preceding=next((r for r in reversed(records[:index]) if r["text"].strip()),None)
    if preceding and re.search(r"#\s*Atoms\s*=\s*$",preceding["text"],re.I):
        # A wrapped Gaussian atom-count annotation is neither a model title
        # nor an independently declared XYZ frame.
        return False
    # A long energy line can cross a PDF column gutter and leave its final
    # digits in the next lane. The exact original line proves a split token,
    # which cannot be promoted into an independent structure title.
    if chunks is not None and scope[1] == 2:
        source_lines = chunks[record["chunk"]].get("text", "").splitlines()
        source_line = source_lines[locator["chunk_line"]-1]
        split = len(source_line) - len(record["text"])
        if (0 < split < len(source_line) and not source_line[split-1].isspace()
                and not source_line[split].isspace()):
            return False
    def same_scope(other):
        return all(left is None or right is None or left == right
                   for left, right in zip(scope, (other["locator"].get(key)
                                                  for key in ("physical_page", "column"))))
    starts_after_active_page=False
    if active and scope[0] is not None:
        last_page = active["locations"][-1].get("physical_page")
        previous = next((r for r in reversed(records[:index]) if r["text"].strip()), None)
        if last_page != scope[0] and (previous is None or not same_scope(previous)):
            starts_after_active_page=True
    local_coordinate_header = False
    thermochemical_headers=0
    crossed_page=False
    for following in records[index+1:index+97]:
        if not same_scope(following):
            # A title immediately followed by a same-page coordinate header
            # may introduce a table on the next physical page. This is not
            # permission for a bare page number to borrow future atom rows.
            next_scope=(following["locator"].get("physical_page"),
                        following["locator"].get("column"))
            if not ((local_coordinate_header or thermochemical_headers>=1) and scope[0] is not None
                    and next_scope[0] == scope[0]+1
                    and (scope[1] is None or next_scope[1] is None
                         or scope[1] == next_scope[1])):
                return False
            crossed_page=True
        text = following["text"].translate(NORMALIZATION).strip()
        if not text:
            continue
        if _rows(following["text"], numeric):
            return (not (starts_after_active_page or crossed_page) or local_coordinate_header
                    or thermochemical_headers>=2)
        if COORD_HEADER.search(text):
            local_coordinate_header=True
            numeric = bool(re.search(r"Atomic\s+(?:number|type)|orientation", text, re.I)) or numeric
            continue
        if (ENERGY.search(text) or STATE.search(text) or MULT.search(text)
                or _unit_declaration(text)
                or re.fullmatch(r"[+\-]?\d+\s+\d+", text)
                or re.match(r"^(?:q|M)\s*=", text)
                or re.fullmatch(r"[\-=*_]{3,}", text)):
            if same_scope(following) and ENERGY.search(text):thermochemical_headers+=1
            continue
        return False
    return False


def _reconcile_fragmented_pdf_views(structures):
    """Reassemble only an exact complete tiling of a proved source block.

    A raw/layout view may split one table at a displaced caption or header.
    A bounded full block in the other view is usable as the row-order proof
    only when all opposite-view fragments cover it exactly once, in order,
    with unchanged coordinates and compatible local electronic annotations.
    No chemistry/plausibility-based alternative selection is performed.
    """
    removed=set()
    for ci,canonical in enumerate(structures):
        if ci in removed or canonical["continuation_group"] not in ("pdf:raw","pdf:layout"):
            continue
        if (len(canonical["source_views"])!=1 or canonical["label"].startswith("unlabelled_")
                or canonical["boundary"]=="stream_end" or set(canonical["quality_flags"]) &
                {"invalid_coordinate_row","atom_count_mismatch","severe_atom_overlap",
                 "conflicting_charge_annotations","conflicting_multiplicity_annotations"}):
            continue
        whole=list(zip(canonical["symbols"],map(tuple,canonical["raw_coordinates"])))
        native_pages={loc.get("physical_page") for loc in canonical["atom_locators"]}-{None}
        fragments=[]
        for fi,fragment in enumerate(structures):
            if fi==ci or fi in removed or fragment["continuation_group"]==canonical["continuation_group"]:
                continue
            if fragment["continuation_group"] not in ("pdf:raw","pdf:layout") or len(fragment["source_views"])!=1:
                continue
            if (fragment["label"]!=canonical["label"] and not fragment["label"].startswith("unlabelled_")):
                continue
            if (fragment["source_unit"]!=canonical["source_unit"] or fragment["atom_count"]>=canonical["atom_count"]
                    or any(fragment["state"][k]!=canonical["state"][k]
                           for k in ("total_charge","multiplicity","open_shell_singlet"))
                    or set(fragment["quality_flags"]) & {"invalid_coordinate_row","atom_count_mismatch",
                         "conflicting_charge_annotations","conflicting_multiplicity_annotations"}
                    or not ({loc.get("physical_page") for loc in fragment["atom_locators"]}-{None})<=native_pages):
                continue
            part=list(zip(fragment["symbols"],map(tuple,fragment["raw_coordinates"])))
            starts=[i for i in range(len(whole)-len(part)+1) if whole[i:i+len(part)]==part]
            if len(starts)==1:fragments.append((starts[0],starts[0]+len(part),fi,fragment))
        if len(fragments)<2:continue
        fragments.sort(key=lambda item:item[:2])
        if [item[2] for item in fragments]!=sorted(item[2] for item in fragments):
            continue
        cursor=0
        for start,end,_,_ in fragments:
            if start!=cursor:break
            cursor=end
        else:
            if cursor==len(whole):
                evidence=[]
                for start,end,fi,fragment in fragments:
                    removed.add(fi)
                    evidence.append({"native_atom_range_1based":[start+1,end],
                        "geometry_sha256":fragment["geometry_sha256"],"label":fragment["label"],
                        "view":fragment["continuation_group"],"atom_locators":fragment["atom_locators"],
                        "source_header":fragment["source_header"],"boundary":fragment["boundary"],
                        "quality_flags":fragment["quality_flags"]})
                    for field in ("locators","header_locators","extraction_methods"):
                        canonical[field].extend(item for item in fragment[field] if item not in canonical[field])
                canonical["source_views"].append(fragments[0][3]["continuation_group"])
                canonical.setdefault("extraction_evidence_reconciliation",[]).append({
                    "rule":"exact_ordered_literal_fragments_tile_bounded_native_block",
                    "geometry_sha256":canonical["geometry_sha256"],"native_pages":sorted(native_pages),
                    "fragments":evidence})
    return [structure for i,structure in enumerate(structures) if i not in removed]


def _xyz_comment_identity(literal, locator):
    """An explicit XYZ frame comment may name a model before its energy.

    This is limited to the declared N/comment format. Hash-prefixed native
    identifiers and calculation filenames are source IDs, while pure numbers,
    energies, units and state declarations cannot manufacture a model label.
    """
    text=literal.strip()
    prefix=re.split(r"\s+Energy\s*[:=]",text,maxsplit=1,flags=re.I)[0].strip()
    identity=None
    if (re.fullmatch(r"#?[A-Za-z0-9][A-Za-z0-9_+().#\-]{0,100}",prefix)
            and not FLOAT.fullmatch(prefix) and not ENERGY.fullmatch(prefix)
            and not STATE.search(prefix) and not MULT.search(prefix)
            and not _unit_declaration(prefix)):
        identity=prefix
    return {"literal":literal,"locator":locator,"source_id":identity,
            "scope":"declared_count_XYZ_frame_comment"}


def parse_chunks(chunks, *, source_name="", default_charge=0, default_multiplicity=1):
    structures, issues = [], []
    extension = source_name.lower().rsplit(".",1)[-1]
    mol, pdb = extension in ("mol","sdf"), extension == "pdb"
    if extension in ("cif","yaml","yml"):
        return {"structures":[],"issues":[{"code":"coordinate_schema_not_supported",
            "message":"Material is retained as source text; fractional CIF/custom YAML coordinates need a schema-aware adapter, not Cartesian guessing."}],"parser_version":PARSER_VERSION}
    for group, records in _line_records(chunks).items():
        pending, active = [], None
        numeric = False
        document_unit=_default_unit(extension)
        frame_unit=None
        announced = None
        comment_next = False
        xyz_comment = None
        mol_remaining = 0
        mol_label = ""
        mol_header = []
        coord_mode = False
        latest_mol = None
        mol_charge = None
        compact_state = None
        def finish(reason="source_boundary"):
            nonlocal active,frame_unit,xyz_comment
            if not active or not active["rows"]:
                active = None; return
            symbols = [row["symbol"] for row in active["rows"]]
            rawcoords = [row["xyz"] for row in active["rows"]]
            factor = UNIT_FACTORS.get(active["unit"])
            coords = [[v*factor for v in xyz] for xyz in rawcoords] if factor is not None else None
            flags = list(dict.fromkeys(active["flags"]+active["unit_flags"]))
            if coords is not None and any(not math.isfinite(v) for xyz in coords for v in xyz):
                coords=None;flags.append("nonfinite_normalized_coordinates")
            if active["unit_assignment"]=="assumed_angstrom":flags.append("coordinate_unit_default_angstrom")
            # Informational reader flags do not themselves reject a geometry.
            review_flags = set(flags) & {"ocr_used", "ocr_unverified", "numeric_signs_require_visual_review",
                "encoding_fallback", "tracked_deletions_present", "tracked_changes_unresolved",
                "legacy_conversion_unverified", "invalid_coordinate_row", "unknown_coordinate_unit",
                "unsupported_coordinate_unit","conflicting_coordinate_units","nonfinite_normalized_coordinates"}
            declared = active["declared"]
            if declared is not None and declared != len(symbols):
                flags.append("atom_count_mismatch"); review_flags.add("atom_count_mismatch")
            state, sf = _state(active["headers"], symbols, default_charge, default_multiplicity, active["compact_state"])
            for annotation in state.get("charge_annotations",[]):
                annotation["locators"]=[{**loc,"extraction_view":group} for title,loc in zip(active["headers"],active["header_locations"])
                                         if title==annotation["literal"]]
            unreliable_state=bool(set(flags)&{"ocr_used","ocr_unverified","numeric_signs_require_visual_review","tracked_changes_unresolved"})
            state["open_shell_singlet_confirmation"]="unverified_extraction" if state["open_shell_singlet"] and unreliable_state else "explicit_local_text" if state["open_shell_singlet"] else None
            excluded_oss=state["open_shell_singlet"] and not unreliable_state
            if active["native_mol"]:
                codes=[row.get("mol_charge_code",0) for row in active["rows"]]
                q=sum({0:0,1:3,2:2,3:1,4:0,5:-1,6:-2,7:-3}.get(code,0) for code in codes)
                state["total_charge"]=q; state["charge_assignment"]="source_mol_atom_charge_codes"
                state["electron_count"]=sum(ATOMIC_NUMBERS[s] for s in symbols)-q
                sf=[f for f in sf if f not in ("charge_unassigned","electron_spin_parity_conflict")]
                m=state["multiplicity"]
                if m is not None and (state["electron_count"]-(m-1))%2: sf.append("electron_spin_parity_conflict")
                sf.append("mol_electronic_and_dimension_review")
                if 4 in codes: sf.append("source_mol_radical_annotation")
                if any(re.search(r"\b2D\b",text) for text in active["mol_header"]): sf.append("source_2d_coordinates")
            flags.extend(sf); review_flags.update(sf)
            pf, overlaps = _plausibility(symbols, coords) if coords is not None else ([],[])
            flags.extend(pf); review_flags.update(pf)
            label = _label(active["headers"], f"unlabelled_{len(structures)+1:05d}")
            if (active.get("native_xyz_comment")or{}).get("source_id"):
                label=active["native_xyz_comment"]["source_id"]
            elif (active.get("native_xyz_comment") and FLOAT.fullmatch(active["native_xyz_comment"]["literal"].strip())
                    and not active["native_xyz_comment"]["literal"].strip().isdigit()):
                label=f"unlabelled_{len(structures)+1:05d}"
            if label.startswith("unlabelled_"):
                flags.append("missing_structure_label"); review_flags.add("missing_structure_label")
            if reason == "stream_end" and declared is None:
                flags.append("end_of_stream_completeness_unverified")
                review_flags.add("end_of_stream_completeness_unverified")
            locators = []
            for loc in active["locations"]:
                if loc not in locators: locators.append(loc)
            raw_hash=_geometry_hash(symbols,rawcoords)
            geom = _geometry_hash(symbols,coords) if coords is not None else None
            structures.append({"label":label, "symbols":symbols,"coordinates_angstrom":coords,
                "raw_coordinates":rawcoords,"raw_rows":active["raw_rows"],"atom_labels":[r["atom_label"] for r in active["rows"]],
                "source_unit":active["unit"],"unit_assignment":active["unit_assignment"],
                "unit_evidence":active["unit_evidence"],"raw_geometry_sha256":raw_hash,
                "coordinate_conversion":{"source_unit":active["unit"],"target_unit":"angstrom","factor":factor,"assignment":active["unit_assignment"],
                    "evidence":active["unit_evidence"],"constant_reference":BOHR_REFERENCE if active["unit"]=="bohr" else None},
                "atom_count":len(symbols),"declared_atom_count":declared,"geometry_sha256":geom,
                "locators":locators,"atom_locators":active["locations"],"header_locators":active["header_locations"],
                "source_header":active["headers"],"quality_flags":list(dict.fromkeys(flags)),"state":state,
                "status":"excluded" if excluded_oss else "review" if review_flags else "coordinate_ready",
                "exclusion_reason":"excluded_open_shell_singlet" if excluded_oss else None,
                "role_hint":"transition_state" if re.search(r"\bTS|transition state|\d+-ts",label,re.I) else "unassigned",
                "completeness":"declared_count_checked" if declared == len(symbols) else "source_boundaries_inferred",
                "source_structure_review":"not_reviewed","reaction_edges":[], "overlap_alarms":overlaps,
                "native_mol_metadata":{"atom_charge_codes":codes,"header":active["mol_header"]} if active["native_mol"] else None,
                "extraction_methods":list(dict.fromkeys(active["methods"])),"continuation_group":group,
                "boundary":reason})
            if active.get("native_xyz_comment") is not None:
                structures[-1]["native_xyz_comment"]=active["native_xyz_comment"]
            active = None
            frame_unit=None
            xyz_comment=None
        for ri, record in enumerate(records):
            raw = record["text"]; text = raw.translate(NORMALIZATION).strip()
            if mol and text.startswith("M  CHG") and latest_mol is not None:
                fields=text.split()
                try:
                    count=int(fields[2]); charges={int(fields[3+2*i]):int(fields[4+2*i]) for i in range(count)}
                    if not all(1<=i<=latest_mol["atom_count"] for i in charges): raise ValueError("charge atom index")
                    if mol_charge is None: mol_charge={}
                    mol_charge.update(charges)
                    q=sum(mol_charge.values())
                    latest_mol["state"]["total_charge"]=q
                    latest_mol["state"]["charge_assignment"]="source_mol_formal_charges"
                    latest_mol["state"]["evidence"].append(text)
                    latest_mol["state"]["electron_count"]=sum(ATOMIC_NUMBERS[s] for s in latest_mol["symbols"])-q
                    latest_mol["quality_flags"]=[f for f in latest_mol["quality_flags"] if f not in ("charge_unassigned","electron_spin_parity_conflict")]
                    m=latest_mol["state"]["multiplicity"]
                    if m is not None and (latest_mol["state"]["electron_count"]-(m-1))%2:
                        latest_mol["quality_flags"].append("electron_spin_parity_conflict")
                    # MOL formal charge extraction is not spin/3D identity review.
                    latest_mol["status"]="review"
                except (ValueError,IndexError):
                    issues.append({"code":"invalid_mol_charge_record","locator":record["locator"],"message":"Cannot interpret source M CHG record."})
                continue
            if text == "$$$$" or text == "ENDMDL":
                finish(); pending=[]; announced=None; latest_mol=None; mol_charge=None; compact_state=None; mol_label=""; mol_header=[]; continue
            if text.startswith("MODEL") and pdb:
                finish(); pending=[record]; continue
            if pdb:
                pdb_record = raw[:6].strip()
                if pdb_record == "END":
                    finish("native_pdb_end"); pending=[]; continue
                # TER terminates a chain, not the full coordinate MODEL.
                if pdb_record in {"TER", "ANISOU", "SIGATM", "SIGUIJ", "CONECT", "MASTER"}:
                    continue
            if re.search(r"\bV3000\b", text) and mol:
                issues.append({"code":"unsupported_mol_v3000","locator":record["locator"],"message":"V3000 requires a dedicated chemistry reader; not interpreted as V2000."}); continue
            if mol and "V2000" in text:
                finish(); fields=text.split(); mol_remaining=int(fields[0]); announced=mol_remaining
                pending=[{"text":mol_label or source_name,"locator":record["locator"]}]; mol_charge=None; continue
            if text.startswith("$coord"):
                finish(); coord_mode=True
                document_unit={"unit":"angstrom" if "angs" in text.lower() else "bohr","assignment":"format_default",
                    "flags":[],"evidence":[{"literal":raw,"locator":record["locator"],"assignment":"native_turbomole_convention"}]}
                pending.append(record); continue
            if text.startswith("$") and coord_mode:
                finish("native_coord_terminator"); coord_mode=False; continue
            if extension in ("gjf","com") and re.fullmatch(r"[+\-]?\d+\s+\d+",text):
                if ri+1<len(records) and _rows(records[ri+1]["text"]):
                    compact_state=tuple(int(v) for v in text.split()); pending.append(record); continue
            if mol and not active and not mol_remaining and text and not text.startswith(("M  ", ">")):
                if not mol_label: mol_label=text
                mol_header.append(text)
            # Declared XYZ N/comment, identified by a coordinate-bearing lookahead.
            if text.isdecimal() and 0 < int(text) <= 200000:
                nextlines = records[ri+1:ri+4]
                looks_xyz = len(nextlines) >= 2 and bool(_rows(nextlines[1]["text"])) and not _rows(nextlines[0]["text"])
                comment = nextlines[0]["text"].strip() if nextlines else ""
                heading_comment = bool(COORD_HEADER.search(comment) or ENERGY.search(comment)
                                       or STATE.search(comment) or MULT.search(comment)
                                       or re.fullmatch(r"[+\-]?\d+\s+\d+",comment)
                                       or _unit_declaration(comment)) and not _label([comment], "")
                # In an explicit XYZ file the comment may itself be numeric
                # or an energy. For inferred N/comment blocks in other
                # formats, these headings are evidence for a titled table.
                valid_comment = (extension == "xyz" or not heading_comment) and (
                    not FOOTER.match(comment) or (extension == "xyz" and comment.isdigit()))
                if looks_xyz and valid_comment:
                    finish("next_declared_block"); announced=int(text); pending=[]; comment_next=True; frame_unit=None; continue
            if comment_next:
                frame_unit=_unit_declaration(raw,record["locator"],frame_comment=True)
                if extension=="xyz":xyz_comment=_xyz_comment_identity(raw,record["locator"])
                pending.append(record); comment_next=False; continue
            recent=[r["text"].strip() for r in records[max(0,ri-2):ri] if r["text"].strip()]
            standalone_header=bool(recent and COORD_HEADER.search(recent[-1]))
            declaration=_unit_declaration(raw,record["locator"],gaussian_route=extension in ("gjf","com"),
                                          standalone_coordinate_header=standalone_header)
            isheader = bool(COORD_HEADER.search(text) or declaration)
            if declaration:
                if active:
                    active["unit_evidence"].extend(declaration["evidence"])
                    if declaration["unit"]!=active["unit"]:
                        active["unit"]="conflicting";active["unit_assignment"]="source_unit_conflict"
                        active["unit_flags"].append("conflicting_coordinate_units")
                    active["unit_flags"].extend(declaration["flags"])
                else:document_unit=declaration
            if isheader:
                numeric = bool(re.search(r"Atomic\s+(?:number|type)|orientation", text, re.I)) or numeric
            rows = _rows(raw, numeric, (mol and mol_remaining>0) or coord_mode, pdb)
            if rows:
                if len(rows)>1:
                    issues.append({"code":"unresolved_multiple_coordinate_columns","locator":record["locator"],
                                   "message":"Multiple atom tuples without a verified layout stream; no interleaving performed."})
                    finish("ambiguous_columns"); pending=[]; continue
                if not active:
                    headers=[r["text"].strip() for r in pending[-96:]]
                    units=frame_unit or document_unit
                    active={"rows":[],"raw_rows":[],"headers":headers,"header_locations":[r["locator"] for r in pending[-96:]],
                            "declared":announced,"unit":units["unit"],"unit_assignment":units["assignment"],
                            "unit_evidence":list(units["evidence"]),"unit_flags":list(units["flags"]),
                            "compact_state":compact_state,
                            "native_mol":bool(mol and mol_remaining),"mol_header":list(mol_header),
                            "native_xyz_comment":xyz_comment,
                            "locations":[],"flags":[f for r in pending for f in r.get("flags",[])],"methods":[]}
                    announced=None; pending=[]
                active["rows"].extend(rows); active["raw_rows"].append(raw)
                location=record["locator"]
                if rows[0].get("trailing_annotation"):
                    location={**location,"trailing_annotation_evidence":rows[0]["trailing_annotation"]}
                active["locations"].append(location)
                active["flags"].extend(record["flags"])
                active["methods"].append(record["method"])
                if raw != raw.translate(NORMALIZATION): active["flags"].append("unicode_numeric_normalization")
                if mol_remaining: mol_remaining-=1
                if active["declared"] is not None and len(active["rows"]) >= active["declared"]:
                    finish("declared_count_complete"); numeric=False
                    if mol: latest_mol=structures[-1]
                    compact_state=None
                continue
            fields=text.split()
            partial_atom=bool(fields and _symbol(fields[0]) and len(fields) in (2,3) and all(FLOAT.match(v) for v in fields[1:]))
            # A letter plus an energy (e.g. B 18.3 on a reaction diagram)
            # outside an atom table is not a truncated coordinate row. Keep
            # actual partial first rows when followed immediately by atom rows,
            # and always hold nonfinite fully formed coordinate tuples.
            next_content=next((r for r in records[ri+1:ri+3] if r["text"].strip()),None)
            partial_in_table=bool(partial_atom and (active or numeric or
                (next_content is not None and _rows(next_content["text"]))))
            if not rows and (ATOM.fullmatch(text) or partial_in_table):
                issues.append({"code":"invalid_coordinate_row","locator":record["locator"],
                               "message":"Nonfinite or invalid source coordinate preserved; row not silently accepted."})
                if active: active["flags"].append("invalid_coordinate_row")
                else:
                    record["flags"]=[*record["flags"],"invalid_coordinate_row"]; pending.append(record)
                continue
            if re.match(r"^[\-=*_]{3,}$",text) and active and numeric:
                finish("orientation_terminator"); numeric=False; continue
            numeric_title = text.isdigit() and _numeric_structure_title(records, ri, active, numeric, chunks)
            if not text or (FOOTER.match(text) and not numeric_title) or FURNITURE.search(text) or re.match(r"^[\-=*_]{3,}$",text):
                continue
            if active:
                # Column headings repeated on a new page are not new geometries.
                if isheader: continue
                finish("new_noncoordinate_content")
                numeric=False
            if text.startswith(("M  ", ">", "ATOM  ", "CONECT")) and mol: continue
            pending.append(record)
            pending=pending[-96:]
            # Coordinate context ends on a new label, preserving a heading in pending.
            if LABEL.match(text) and not isheader: numeric=False
        finish("stream_end")
    # Exact deduplication across PDF extraction variants; retain all evidence.
    unique=[]; seen=defaultdict(list)
    for s in structures:
        key=(s["geometry_sha256"] or (s["source_unit"],s["raw_geometry_sha256"]),s["state"]["total_charge"],s["state"]["multiplicity"],s["state"]["open_shell_singlet"])
        s["source_views"]=[s["continuation_group"]]
        pages={l.get("physical_page") for l in s["locators"]}
        previous=None
        if s["continuation_group"] in ("pdf:raw","pdf:layout"):
            for candidate in seen[key]:
                p=unique[candidate]
                if p["continuation_group"] in ("pdf:raw","pdf:layout") and s["continuation_group"] not in p["source_views"] and pages=={l.get("physical_page") for l in p["locators"]}:
                    previous=p; break
        if previous is not None:
            previous_label_missing="missing_structure_label" in previous["quality_flags"]
            next_label_missing="missing_structure_label" in s["quality_flags"]
            previous_stream_end="end_of_stream_completeness_unverified" in previous["quality_flags"]
            next_stream_end="end_of_stream_completeness_unverified" in s["quality_flags"]
            for field in ("locators","header_locators","extraction_methods","unit_evidence"):
                previous[field] += [v for v in s[field] if v not in previous[field]]
            previous["quality_flags"]=list(dict.fromkeys(previous["quality_flags"]+s["quality_flags"]))
            for annotation in s["state"].get("charge_annotations",[]):
                matching=next((a for a in previous["state"].get("charge_annotations",[])
                    if all(a.get(k)==annotation.get(k) for k in ("literal","formula","notation","total_charge","scope"))),None)
                if matching is None:
                    previous["state"].setdefault("charge_annotations",[]).append(annotation)
                else:
                    matching.setdefault("locators",[]).extend(loc for loc in annotation.get("locators",[])
                        if loc not in matching["locators"])
            previous["source_views"].append(s["continuation_group"])
            previous.setdefault("source_label_variants",[previous["label"]])
            if s["label"] not in previous["source_label_variants"]: previous["source_label_variants"].append(s["label"])
            # An exact ordered-geometry match on the same native pages lets
            # one extraction view supply a missing title or explicit end
            # boundary. It does not resolve missing/invalid numeric rows,
            # chemistry, conflicting q/M, or unrelated source geometries.
            reconciled=[]
            if previous_label_missing != next_label_missing:
                if previous_label_missing:previous["label"]=s["label"]
                previous["quality_flags"]=[f for f in previous["quality_flags"] if f!="missing_structure_label"]
                reconciled.append("missing_structure_label")
            if previous_stream_end != next_stream_end:
                previous["quality_flags"]=[f for f in previous["quality_flags"] if f!="end_of_stream_completeness_unverified"]
                reconciled.append("end_of_stream_completeness_unverified")
            if reconciled:
                previous.setdefault("extraction_evidence_reconciliation",[]).append({
                    "rule":"exact_ordered_geometry_same_native_pages",
                    "resolved_view_flags":reconciled,"supporting_view":s["continuation_group"]
                    if not next_label_missing else previous["continuation_group"],
                    "geometry_sha256":previous["geometry_sha256"],
                    "native_pages":sorted(p for p in pages if p is not None)})
            _refresh_status(previous)
        else: seen[key].append(len(unique)); unique.append(s)
    unique=_reconcile_fragmented_pdf_views(unique)
    # Alternative extraction views with the same source label but different
    # geometries are not silently resolved by selecting the more plausible one.
    by_label=defaultdict(list)
    for s in unique: by_label[s["label"]].append(s)
    for label, group in by_label.items():
        pdf_group=[s for s in group if s["continuation_group"] in ("pdf:raw","pdf:layout")]
        disagreements=[]
        for i,left in enumerate(pdf_group):
            for right in pdf_group[i+1:]:
                if (left["continuation_group"]==right["continuation_group"]
                        or left["geometry_sha256"]==right["geometry_sha256"]):continue
                left_pages={loc.get("physical_page") for loc in left["atom_locators"]}
                right_pages={loc.get("physical_page") for loc in right["atom_locators"]}
                # Repeated headings on unrelated pages are separate source
                # blocks, not contradictory extractions of one geometry.
                if not ((left_pages-{None}) & (right_pages-{None})):
                    continue
                for candidate in (left,right):
                    if not any(candidate is old for old in disagreements):disagreements.append(candidate)
        if disagreements:
            for s in disagreements:
                s["quality_flags"].append("extraction_views_disagree")
                if s["status"]!="excluded": s["status"]="review"
            issues.append({"code":"extraction_views_disagree","label":label,"message":"Raw/layout/source streams give different coordinate blocks; source review must resolve them."})
    return {"structures":unique,"issues":issues,"parser_version":PARSER_VERSION}
