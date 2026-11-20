"""Explicit source ring perimeters used only to orient multiple-bond artwork."""


def validate_metallacycles(model, depiction):
    """Return ordered simple metal-containing cycles without changing chemistry."""
    entries = depiction.get('metallacycles', [])
    if not isinstance(entries, list):
        raise ValueError('metallacycles must be a list of ordered atom-index cycles')
    if not entries:
        return ()
    from rdkit import Chem
    transition_metals = (set(range(21, 31)) | set(range(39, 49)) |
                         {57, 89} | set(range(72, 81)) | set(range(104, 113)))
    atoms = model['atoms']
    bonds = {frozenset((b['a'], b['b'])) for b in model['bonds']}
    coordination = {frozenset((b['a'], b['b']))
                    for b in depiction.get('coordination_lines', [])}
    contacts = {frozenset((b['a'], b['b'])) for b in depiction.get('contacts', [])}
    seen, result = set(), []
    for entry in entries:
        if (not isinstance(entry, (list, tuple)) or len(entry) < 3 or
                any(type(i) is not int or not 0 <= i < len(atoms) for i in entry) or
                len(set(entry)) != len(entry)):
            raise ValueError('metallacycles requires at least three distinct zero-based atom indices in perimeter order')
        cycle = tuple(entry)
        if not any(Chem.GetPeriodicTable().GetAtomicNumber(atoms[i]) in transition_metals
                   for i in cycle):
            raise ValueError('A metallacycle requires a transition-metal atom')
        perimeter = frozenset(frozenset((a, cycle[(i+1) % len(cycle)]))
                              for i, a in enumerate(cycle))
        if perimeter in seen:
            raise ValueError('Duplicate metallacycle (including rotated or reversed order)')
        if perimeter & contacts or not perimeter <= bonds | coordination:
            raise ValueError('metallacycles must follow existing bonds or declared coordination lines, without partial contacts')
        if set(cycle).intersection(model.get('hidden', [])):
            raise ValueError('A metallacycle cannot include hidden atoms')
        seen.add(perimeter)
        result.append(cycle)
    return tuple(result)


def marked_ring_path(a, b, cycles):
    """Unique marked alternate path a→…→b, or None for absent/ambiguous edges.

    Callers first prefer their existing covalent ring selection. The alternate
    path exposes each endpoint's other perimeter neighbor to native insetting.
    """
    matches = []
    for cycle in cycles:
        if a not in cycle or b not in cycle:
            continue
        i, j = cycle.index(a), cycle.index(b)
        size = len(cycle)
        if (j-i) % size == 1:
            step = -1
        elif (i-j) % size == 1:
            step = 1
        else:
            continue
        matches.append([cycle[(i+step*k) % size] for k in range(size)])
    return matches[0] if len(matches) == 1 else None
