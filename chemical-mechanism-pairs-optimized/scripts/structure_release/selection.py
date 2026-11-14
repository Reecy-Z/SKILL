"""Strict TMC-BE selection: exact labeled graph matching plus source-bound decisions.

Graph hashes are buckets only. Every equivalence is confirmed by directed graph
isomorphism; coordinates, atom order and paper IDs never define graph identity.
"""
import copy
import contextvars
import hashlib
import json
import math
from pathlib import Path
import networkx as nx

POLICY = 'strict_tmc_be_v1'
ALL_PATHS_POLICY = 'source_paths_with_preferences_v1'
POLICIES = {POLICY, ALL_PATHS_POLICY}
LEGACY_POINT_POLICY = 'literal_full_be_v1'
MATRIX_POINT_POLICY = 'literal_matrix_v2'
POINT_POLICIES = {LEGACY_POINT_POLICY, MATRIX_POINT_POLICY}
_HASHER = contextvars.ContextVar('selection_source_hasher', default=None)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True, ensure_ascii=False,
                                    separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def evidence(rows):
    require(isinstance(rows, list) and rows, 'Selection needs original-source evidence')
    for r in rows:
        require(r.get('locator') and r.get('claim'), 'Unscoped selection evidence')
        p = Path(r.get('path', ''))
        hasher = _HASHER.get() or (lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest())
        require(p.is_absolute() and p.is_file() and hasher(str(p)) == r.get('sha256'),
                'Selection source evidence missing or changed')


def view(endpoint):
    fields = ('symbols', 'source_tmc_be', 'total_charge', 'multiplicity', 'graph_identity')
    require(all(k in endpoint for k in fields), 'Missing reviewed graph_identity or source BE; review before selection')
    result = {k: copy.deepcopy(endpoint[k]) for k in fields}
    result['isotopes'] = copy.deepcopy(endpoint.get('isotopes', [0]*len(endpoint['symbols'])))
    return result


def graph(endpoint):
    e = view(endpoint); symbols = e['symbols']; n = len(symbols)
    require(n > 0, 'Empty selection graph')
    b = e['source_tmc_be']['B']; m = e['source_tmc_be']['electron_count_mask']
    require(len(b) == len(m) == n and all(len(row) == n for row in b+m), 'Invalid selection matrix dimensions')
    require(all(type(v) is int and v >= 0 for row in b for v in row), 'Invalid selection B')
    require(all(v in (0, 1) for row in m for v in row), 'Invalid selection mask')
    identity = e['graph_identity']; stereo = identity.get('atom_stereo')
    require(identity.get('reviewed') is True and isinstance(stereo, list) and len(stereo) == n,
            'Explicit reviewed atom stereo (including null for achiral atoms) required')
    require(len(e['isotopes']) == n, 'Isotope inventory mismatch')
    os_values = e['source_tmc_be'].get('OS', [None]*n)
    require(len(os_values) == n, 'Incomplete oxidation-state annotation')
    g = nx.DiGraph()
    g.graph['pool_state'] = (e['total_charge'], e['multiplicity'])
    for i, symbol in enumerate(symbols):
        label = [symbol, e['isotopes'][i], stereo[i], b[i][i], m[i][i], os_values[i]]
        g.add_node(i, label=digest(['atom', label]),
                   bonding_label=digest(['atom_BE', symbol, e['isotopes'][i], b[i][i], m[i][i]]))
    for i in range(n):
        for j in range(n):
            if i != j and b[i][j]:
                g.add_edge(i, j, label=digest(['BE', b[i][j], m[i][j]]))
    covered = []; charge = 0
    components = identity.get('components', [])
    require(components, 'Complete component states/stereochemistry required')
    for k, c in enumerate(components):
        indices = c.get('atom_indices_0based', [])
        require(indices and all(type(i) is int and 0 <= i < n for i in indices), 'Invalid component membership')
        require(type(c.get('total_charge')) is int and type(c.get('multiplicity')) is int and c['multiplicity'] >= 1
                and c.get('stereochemistry_key'), 'Unresolved component state or stereochemistry')
        covered.extend(indices); charge += c['total_charge']
        key = ('component', k)
        g.add_node(key, label=digest(['component', c['total_charge'], c['multiplicity'], c['stereochemistry_key']]))
        for i in indices:
            g.add_edge(key, i, label='member'); g.add_edge(i, key, label='member')
    require(sorted(covered) == list(range(n)) and charge == e['total_charge'], 'Component inventory/charge mismatch')
    for k, group in enumerate(e['source_tmc_be'].get('CBC', [])):
        metal = group['metal_index']-1
        require(0 <= metal < n, 'Invalid CBC metal')
        for j, record in enumerate(group['records']):
            key = ('CBC', k, j)
            g.add_node(key, label=digest(['CBC', record['CBC_type'], len(record['atom_indices'])]))
            g.add_edge(key, metal, label='metal'); g.add_edge(metal, key, label='metal')
            for i in record['atom_indices']:
                require(type(i) is int and 1 <= i <= n, 'Invalid CBC atom')
                g.add_edge(key, i-1, label='donor'); g.add_edge(i-1, key, label='donor')
    return refine(g)


def refine(g):
    # Refinement is permutation invariant, but it is never used as an equality proof.
    labels = nx.get_node_attributes(g, 'label')
    for _ in range(3):
        labels = {i: digest([labels[i], sorted((a['label'], labels[j]) for _, j, a in g.out_edges(i, data=True)),
                            sorted((a['label'], labels[j]) for j, _, a in g.in_edges(i, data=True))]) for i in g}
    nx.set_node_attributes(g, labels, 'refined')
    g.graph['bucket'] = digest([g.graph['pool_state'], sorted(labels.values())])
    return g


def bonding_graph(g):
    # The user's Delta-BE=0 exclusion is pure element/isotope/B/mask identity.
    # Source stereo, OS/CBC annotations, spin and numerical packing cannot rescue
    # an unchanged electron matrix. They remain available in pathway audits and
    # the full identity graph used to compare productive competing reactants.
    result=g.subgraph([i for i in g if type(i)is int]).copy()
    result.graph['pool_state']=None
    for _,data in result.nodes(data=True):data['label']=data['bonding_label']
    return refine(result)


def equivalent(a, b):
    if a.graph['bucket'] != b.graph['bucket']:
        return False
    if len(a)!=len(b)or a.number_of_edges()!=b.number_of_edges():
        return False
    try:
        import igraph as ig
    except ImportError:
        ig=None
    if ig is None:
        return nx.is_isomorphic(a,b,
            node_match=lambda x,y:x['label']==y['label']and x['refined']==y['refined'],
            edge_match=lambda x,y:x['label']==y['label'])
    # Exact typed edge subdivision carries each original directed edge colour
    # into a vertex colour. Original atom/component/CBC vertices cannot map to
    # subdivision vertices. Bliss avoids severe symmetric-H VF2 backtracking.
    prepared=[]
    for g in (a,b):
        ids=list(g);indices={node:i for i,node in enumerate(ids)}
        colours=[('original_node',g.nodes[node]['label'],g.nodes[node]['refined'])for node in ids]
        edges=[]
        for i,(u,v,data)in enumerate(g.edges(data=True),len(ids)):
            colours.append(('directed_edge',data['label']))
            edges.extend(((indices[u],i),(i,indices[v])))
        prepared.append((ids,colours,edges))
    palette={key:i for i,key in enumerate(dict.fromkeys(
        colour for _,colours,_ in prepared for colour in colours))}
    graphs=[ig.Graph(n=len(colours),edges=edges,directed=True)for _,colours,edges in prepared]
    left,right=prepared
    matched,mapping,_=graphs[0].isomorphic_bliss(graphs[1],
        color1=[palette[c]for c in left[1]],color2=[palette[c]for c in right[1]],
        return_mapping_12=True)
    if not matched:return False
    # A positive is checked independently in BOTH the encoding and original
    # graphs: complete bijection, all original colours, all labelled directions.
    require(len(mapping)==len(left[1])and sorted(mapping)==list(range(len(right[1]))),
            'Native isomorphism returned an incomplete bijection')
    require(all(left[1][i]==right[1][mapping[i]]for i in range(len(mapping)))and
            {(mapping[u],mapping[v])for u,v in left[2]}==set(right[2]),
            'Native isomorphism changed the typed directed encoding')
    require(sorted(mapping[:len(a)])==list(range(len(b))),
            'Native isomorphism exchanged an original vertex with an edge vertex')
    witness={node:right[0][mapping[i]]for i,node in enumerate(left[0])}
    require(all((a.nodes[u]['label'],a.nodes[u]['refined'])==
                (b.nodes[v]['label'],b.nodes[v]['refined'])for u,v in witness.items())and
            {(witness[u],witness[v],data['label'])for u,v,data in a.edges(data=True)}==
            {(u,v,data['label'])for u,v,data in b.edges(data=True)},
            'Native isomorphism changed an original node or directed labelled edge')
    return True


def physical_key(pair):
    # Only literally identical physical inputs are automatically collapsed.
    # Graph-identical but geometrically different conformers need ranking evidence.
    return digest([{k: pair[side].get(k) for k in ('symbols', 'source_coordinates_angstrom',
                    'coordinates_angstrom', 'total_charge', 'multiplicity', 'isotopes', 'source_tmc_be', 'tmc_be', 'graph_identity')}
                   for side in ('reactant', 'product')])


def physical_point_key(pair):
    """Literal stored geometry/electronic state, independent of review wording.

    Keep the existing physical_key as the full review-integrity witness. Stereo
    descriptors cannot distinguish identical coordinates and electron models;
    component charge/spin assignments can and therefore remain in this key.
    """
    points=[]
    for side in ('reactant','product'):
        e=pair[side]
        point={k:e.get(k)for k in ('total_charge','multiplicity','symbols','source_tmc_be','tmc_be')}
        point['isotopes']=e.get('isotopes',[0]*len(e['symbols']))
        for field in ('source_coordinates_angstrom','coordinates_angstrom'):
            point[field]=[[float(v)+0.0 for v in row]for row in e[field]] if field in e else None
        point['component_states']=sorted(
            [(sorted(c['atom_indices_0based']),c['total_charge'],c['multiplicity'])
             for c in e['graph_identity']['components']])
        points.append(point)
    return digest(points)


def matrix_physical_point_key(pair):
    """Exact literal points independent of optional BE descriptor metadata.

    Matrices, isotopes, all coordinates and component states remain exact. OS,
    CBC descriptor ordering/presence and redundant radical annotation do not
    change the same validated B/mask electron model. This does not normalize
    atom permutations, Kekule alternatives, conformers or source chemistry.
    """
    points=[]
    for side in ('reactant','product'):
        e=pair[side]
        point={k:e[k]for k in ('total_charge','multiplicity','symbols')}
        point['isotopes']=e.get('isotopes') or [0]*len(e['symbols'])
        for field in ('source_coordinates_angstrom','coordinates_angstrom'):
            point[field]=[[float(v)+0.0 for v in row]for row in e[field]] if field in e else None
        for field in ('source_tmc_be','tmc_be'):
            point[field]={k:e[field][k]for k in ('B','electron_count_mask')}
        point['component_states']=sorted(
            [(sorted(c['atom_indices_0based']),c['total_charge'],c['multiplicity'])
             for c in e['graph_identity']['components']])
        points.append(point)
    return digest(points)


def attach_comparisons(bundle, *, refresh_derived=False):
    by_id = {c['candidate_id']: c for c in bundle['candidates']}
    point_policy=bundle.get('selection',{}).get('physical_point_policy',LEGACY_POINT_POLICY)
    require(point_policy in POINT_POLICIES,'Unsupported physical point policy')
    key_function=matrix_physical_point_key if point_policy==MATRIX_POINT_POLICY else physical_point_key
    points_by_integrity={};points_by_legacy={}
    for p in bundle['pairs']:
        c = by_id[p['pair_id']]
        expected = {side: view(p[side]) for side in ('reactant', 'product')}
        if 'selection_graphs' in c:
            require(c['selection_graphs'] == expected, 'Stale candidate source graph: '+p['pair_id'])
        c['selection_graphs'] = expected
        key = physical_key(p)
        require(not c.get('physical_record_sha256') or c['physical_record_sha256'] == key, 'Stale physical identity')
        c['physical_record_sha256'] = key
        point=key_function(p);points_by_integrity[key]=point
        legacy_point=physical_point_key(p)
        require(legacy_point not in points_by_legacy or points_by_legacy[legacy_point]==point,
                'Conflicting physical point migration')
        points_by_legacy[legacy_point]=point
        points_by_legacy[point]=point
        require(refresh_derived or not c.get('physical_point_sha256') or c['physical_point_sha256']==point,
                'Stale physical point identity')
        c['physical_point_sha256']=point
        c['qualification_status'] = 'passed'
    # Migrate old literal duplicates whose full record was already omitted by
    # preparation: their existing integrity witness equals a retained record.
    for c in bundle['candidates']:
        point=points_by_integrity.get(c.get('physical_record_sha256'))
        if point is None and refresh_derived and point_policy==MATRIX_POINT_POLICY:
            # A previous exact duplicate may have no remaining pair payload and
            # a distinct full review checksum. Its verified legacy point equals
            # a retained literal point; migrate that alias without phantom pairs.
            point=points_by_legacy.get(c.get('physical_point_sha256'))
        if point is not None:
            require(refresh_derived or not c.get('physical_point_sha256') or c['physical_point_sha256']==point,
                    'Stale duplicate physical point identity')
            c['physical_point_sha256']=point


def ranked_winner(decision, members):
    require(decision.get('reason'), 'Missing selection decision reason')
    basis = decision.get('basis'); winner = decision.get('winner_candidate_id')
    require(basis in ('source_explicit', 'comparable_source_barriers', 'unresolved'), 'Unsupported ranking basis')
    if basis == 'unresolved':
        require(winner is None, 'Unresolved group cannot have a winner')
        return None
    evidence(decision.get('evidence'))
    require(winner in members, 'Winner outside its competition group')
    if basis == 'comparable_source_barriers':
        comparison = decision.get('energy_comparison', {})
        for k in ('method', 'energy_type', 'units', 'reference', 'solvent', 'temperature', 'composition_state'):
            require(k in comparison and comparison[k] is not None, 'Incomplete comparable source energy basis: '+k)
        values = comparison.get('values', {})
        require(set(values) == set(members), 'Energy ranking must cover every known competitor')
        require(all(type(v) in (int, float) and math.isfinite(v) for v in values.values()), 'Invalid source barriers')
        precision = comparison.get('source_resolution')
        require(type(precision) in (int, float) and math.isfinite(precision) and precision > 0,
                'Positive source energy resolution required')
        low = min(values.values()); best = [cid for cid, v in values.items() if v-low < precision]
        if len(best) != 1:
            return None
        require(best[0] == winner, 'Claimed winner disagrees with comparable source barriers')
    return winner


def _evaluate(bundle):
    policy = bundle.get('selection', {})
    require(policy.get('policy') in POLICIES, 'Prepare an explicit supported selection policy before export')
    candidates = {c['candidate_id']: c for c in bundle['candidates']}
    require(len(candidates) == len(bundle['candidates']), 'Duplicate candidate IDs')
    require(sorted(policy.get('census_candidate_ids', [])) == sorted(candidates), 'Selection census mismatch')
    evidence(policy.get('census_evidence'))
    import source_event_versions
    source_aliases=source_event_versions.aliases(bundle)
    source_literal_aliases=source_event_versions.literal_duplicates_of_versions(bundle,source_aliases)
    excluded_versions=set(source_aliases)|set(source_literal_aliases)
    source_decision_audit=[]
    decisions = policy.get('decisions', [])
    decision_map = {}
    for d in decisions:
        ids = d.get('member_candidate_ids', [])
        require(len(ids) == len(set(ids)) and set(ids) <= set(candidates), 'Invalid decision members')
        if set(ids)&excluded_versions:
            source_decision_audit.append(copy.deepcopy(d))
            remaining=[cid for cid in ids if cid not in excluded_versions]
            if len(remaining)<2:continue
            d=copy.deepcopy(d);d['member_candidate_ids']=remaining;ids=remaining
            if d.get('winner_candidate_id')in excluded_versions:
                d.update(basis='unresolved',winner_candidate_id=None,
                         reason=d['reason']+'; source-preferred processing version retained in source-event alias audit')
            if d.get('energy_comparison',{}).get('values'):
                d['energy_comparison']['values']={cid:v for cid,v in d['energy_comparison']['values'].items()if cid in ids}
        key = frozenset(ids)
        require(key not in decision_map and len(key) > 1, 'Duplicate/empty competition decision')
        decision_map[key] = d
    graphs = {}; groups = []; buckets = {}; reasons = {
        cid:'duplicate_identical_physical_record'for cid in source_literal_aliases}; zero = set()
    for cid, c in candidates.items():
        if cid in excluded_versions:continue
        if 'selection_graphs' not in c:
            require(c.get('pair_id') is None, 'Accepted pair missing source graphs')
            continue
        a, b = (graph(c['selection_graphs'][s]) for s in ('reactant', 'product'))
        graphs[cid] = (a, b)
        if equivalent(bonding_graph(a), bonding_graph(b)):
            zero.add(cid); reasons[cid] = 'R_equals_P_tmc_be_graph'; continue
        for index in buckets.get(a.graph['bucket'], []):
            if equivalent(a, graphs[groups[index][0]][0]):
                groups[index].append(cid); break
        else:
            index = len(groups); groups.append([cid]); buckets.setdefault(a.graph['bucket'], []).append(index)
    # Explicit source groups may include a failed/missing-endpoint competitor.
    # They can make selection more conservative, but cannot join different known R.
    zero_only_decisions=[]
    for key in list(decision_map):
        if key<=zero:
            d=decision_map.pop(key)
            ranked_winner(d,sorted(key))  # source ranking stays audit-only
            zero_only_decisions.append({'member_candidate_ids':sorted(key),
                                        'reason':'all_members_R_equals_P_tmc_be_graph'})
    for key, d in decision_map.items():
        require(not (key & zero), 'R=P candidates must not be ranked as productive branches: '+','.join(sorted(key & zero)))
        known = [graphs[cid][0] for cid in key if cid in graphs]
        require(not known or all(equivalent(known[0], g) for g in known[1:]), 'Decision joins different reactant graphs')
        overlap = [g for g in groups if set(g) & key]
        if overlap:
            union = set().union(key, *map(set, overlap))
            known_union = [graphs[cid][0] for cid in union if cid in graphs]
            require(not known_union or all(equivalent(known_union[0], g) for g in known_union[1:]), 'Overlapping decisions join different reactants')
            groups = [g for g in groups if g not in overlap] + [sorted(union)]
    selected = set(); report = [];duplicate_aliases=dict(source_literal_aliases)
    available = {cid for cid, c in candidates.items() if cid not in excluded_versions and c.get('qualification_status') == 'passed' and c.get('physical_record_sha256')}
    for members in groups:
        members = sorted(members); key = frozenset(members); decision = decision_map.get(key)
        exact = [candidates[cid].get('physical_point_sha256') or candidates[cid].get('physical_record_sha256') for cid in members]
        all_available = set(members) <= available
        duplicate_source_winner=None
        if len(members) == 1:
            winner = members[0]; status = 'unique_noncompeting'
        elif all_available and all(exact) and len(set(exact)) == 1:
            duplicate_source_winner=ranked_winner(decision,members) if decision else None
            winner = duplicate_source_winner or members[0]; status = 'exact_physical_duplicate'
        elif decision is None:
            winner = None; status = 'ranking_unresolved'
        else:
            winner = ranked_winner(decision, members); status = decision['basis'] if winner else 'ranking_unresolved'
        source_winner = duplicate_source_winner if status=='exact_physical_duplicate' else winner
        if winner is not None and winner not in available:
            winner = None; status = 'dominant_candidate_not_qualified'
        if policy['policy'] == ALL_PATHS_POLICY:
            representatives = {}; preferences = {}
            ordered=([winner]+[cid for cid in members if cid!=winner]) if winner in available else members
            for cid in ordered:
                if cid not in available:continue
                physical = candidates[cid].get('physical_point_sha256') or candidates[cid].get('physical_record_sha256')
                if physical in representatives:
                    reasons[cid] = 'duplicate_identical_physical_record'
                    duplicate_aliases[cid]=representatives[physical]
                    continue
                representatives[physical] = cid
                selected.add(cid)
                label = ('not_competing' if len(members)==1 or status=='exact_physical_duplicate' else
                         'undetermined' if source_winner is None else
                         'dominant' if cid==source_winner else 'non_dominant')
                preferences[cid] = {'status':label,'source_preferred_candidate_id':source_winner,
                                    'basis':decision['basis'] if decision else status,
                                    'evidence':decision.get('evidence',[]) if decision else [],
                                    'comparison_candidate_ids':members}
            report.append({'member_candidate_ids':members,'winner_candidate_id':source_winner,
                           'status':status,'path_preferences':preferences})
            continue
        if winner is not None:
            selected.add(winner)
        for cid in members:
            if cid != winner:
                if status=='exact_physical_duplicate':
                    reasons[cid]='duplicate_identical_physical_record';duplicate_aliases[cid]=winner
                else:reasons[cid] = 'superseded_by_evidenced_dominant_path' if winner else status
        report.append({'member_candidate_ids': members, 'winner_candidate_id': winner, 'status': status})
    seen={};aliases=duplicate_aliases
    for cid in sorted(selected):
        point=candidates[cid].get('physical_point_sha256') or candidates[cid].get('physical_record_sha256')
        if point in seen:
            aliases[cid]=seen[point];reasons[cid]='duplicate_identical_physical_record'
        else:seen[point]=cid
    selected-=set(aliases)
    for cid,representative in list(aliases.items()):
        while representative in aliases:representative=aliases[representative]
        aliases[cid]=representative
    for row in report:
        for cid in aliases:row.get('path_preferences',{}).pop(cid,None)
    covered = {frozenset(row['member_candidate_ids']) for row in report}
    require(all(any(key <= group for group in covered) for key in decision_map),
            'Decision has no matching source-graph group')
    result={'policy': policy['policy'], 'groups': report, 'nonadmission_reasons': reasons,
                      'zero_BE_audit_decision_groups':zero_only_decisions,
                      'selected_candidate_ids': sorted(selected)}
    if aliases:result['physical_duplicate_aliases']=aliases
    if source_aliases:
        resolved={cid:aliases.get(target,target)for cid,target in source_aliases.items()}
        inherited_ids=set(source_event_versions.inherited_records(bundle))
        require(set(resolved.values())<=selected|inherited_ids,'Source event canonical version is not selected')
        reasons.update({cid:'duplicate_same_published_source_event_version'for cid in source_aliases})
        result['source_event_version_aliases']=resolved
        result['source_event_decision_audit']=source_decision_audit
    return selected,result


def evaluate(bundle, hash_file=None):
    cache = {}
    def cached(path):
        if path not in cache:
            cache[path] = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        return cache[path]
    token = _HASHER.set(hash_file or cached)
    try:
        result = _evaluate(bundle)
        if hash_file is None:
            for path, value in cache.items():
                require(hashlib.sha256(Path(path).read_bytes()).hexdigest() == value, 'Selection evidence changed during verification')
        return result
    finally:
        _HASHER.reset(token)


def select(bundle, *, copy_input=True):
    """Prepare selection; opt out of copying only for an exclusively owned bundle."""
    result = copy.deepcopy(bundle) if copy_input else bundle
    result['selection'].setdefault('physical_point_policy',MATRIX_POINT_POLICY)
    attach_comparisons(result,refresh_derived=True)
    import source_event_versions
    source_event_versions.attach(result)
    for row in result['pairs']+result['candidates']:row.pop('path_preference',None)
    selected, report = evaluate(result)
    original_pairs = {p['pair_id']:p for p in result['pairs']}
    result['pairs'] = [p for p in result['pairs'] if p['pair_id'] in selected]
    for c in result['candidates']:
        cid = c['candidate_id']
        if cid in selected:
            c.update(pair_id=cid, disposition='accepted', reasons=[])
        elif c.get('pair_id') is not None:
            old = c.get('reasons', [])
            c.update(pair_id=None, disposition='held' if report['nonadmission_reasons'][cid] in
                     ('ranking_unresolved', 'dominant_candidate_not_qualified', 'unresolved') else 'not_admitted',
                     reasons=list(dict.fromkeys(old+[report['nonadmission_reasons'][cid]])))
    for ts in result['transition_states']:
        for a in ts['associations']:
            if a['pair_id'] is not None and a['pair_id'] not in selected:
                review = a.get('mapping', {}).get('review')
                if review is not None:
                    from ts_mapping_review import ENDPOINT_FIELDS
                    pair = original_pairs[a['pair_id']]
                    review['endpoint_context'] = {side: {k:copy.deepcopy(pair[side].get(k))
                        for k in ENDPOINT_FIELDS if k in pair[side]}
                        for side in ('reactant','product')}
                a['pair_id'] = None
                if a['role'] == 'selected_path':
                    a['role'] = 'alternative_path'
    if result['selection']['policy'] == ALL_PATHS_POLICY:
        preferences = {cid:pref for group in report['groups'] for cid,pref in group.get('path_preferences',{}).items()}
        for pair in result['pairs']:pair['path_preference'] = copy.deepcopy(preferences[pair['pair_id']])
        for candidate in result['candidates']:
            if candidate['candidate_id'] in preferences:
                candidate['path_preference'] = copy.deepcopy(preferences[candidate['candidate_id']])
    result['selection']['result'] = report
    return result, report


def validate_selection(bundle, hash_file=None):
    # Recompute against candidate source graphs, including nonadmitted competitors.
    attach_comparisons(bundle)
    selected, report = evaluate(bundle, hash_file=hash_file)
    import source_event_versions
    source_event_versions.check_science(bundle)
    actual = {p['pair_id'] for p in bundle['pairs']}
    # Nonadmitted comparisons and qualification status remain in the census.
    require(actual == selected, 'Strict selection mismatch: held/duplicate/R=P pair remains or winner missing')
    require(bundle['selection'].get('result') == report, 'Selection report changed or stale')
    if bundle['selection']['policy'] == ALL_PATHS_POLICY:
        preferences = {cid:pref for group in report['groups'] for cid,pref in group.get('path_preferences',{}).items()}
        for pair in bundle['pairs']:
            require(pair.get('path_preference') == preferences[pair['pair_id']], 'Missing/stale path preference annotation')
    return {'passed': True, 'policy': bundle['selection']['policy'], 'groups': len(report['groups']), 'selected': len(selected)}
