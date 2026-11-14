"""Release-only bindings for reviewed, qualified generated raw-retry references.

Published-coordinate checks stay unchanged. A generated reference requires an
exact registered construction review, actual qualified output and immutable seed
lineage. This supplies no source interpretation, TS or numerical exemption.
"""
import gzip
import json
from pathlib import Path
import re

import numpy as np
from geometry_checks import check_quantum

POLICY = 'reviewed_qualified_generated_raw_source_v1'
_registry = json.loads((Path(__file__).with_name('source_registry.json')).read_text())['generated_raw_source']
REGISTERED_COMPLETE_TRACE_CHECKERS = _registry['REGISTERED_COMPLETE_TRACE_CHECKERS']
REGISTERED_REVIEWS = _registry['REGISTERED_REVIEWS']
REGISTERED_SOURCE_ORIGINS = _registry['REGISTERED_SOURCE_ORIGINS']
REQUIRED_ENDPOINT_REVIEW_ORIGINS = set(_registry['REQUIRED_ENDPOINT_REVIEW_ORIGINS'])
REQUIRED_ENDPOINT_SOURCE_PARENTS = set(_registry['REQUIRED_ENDPOINT_SOURCE_PARENTS'])
RETIRED_REVIEWS = _registry['RETIRED_REVIEWS']
del _registry


def checked_endpoint(endpoint):
    """Check the actual unpermuted source point, not an unrelated review flag."""
    from raw_connectivity_retry import require, digest, geometry_hash
    component_checked = _checked_components(endpoint)
    binding = endpoint.get('source') or {}
    option = endpoint.get('generated_source_reference_review')
    mandatory = binding.get('source_parent_id') in REQUIRED_ENDPOINT_SOURCE_PARENTS
    if not mandatory and option is None:
        return component_checked
    require(isinstance(option, dict), 'Generated raw-qualified endpoint lost its source-reference review')
    n = len(endpoint['symbols'])
    permutation = endpoint.get('source_permutation_0based', list(range(n)))
    require(sorted(permutation) == list(range(n)), 'Generated raw endpoint mapping is not bijective')
    inverse = np.argsort(permutation)
    symbols = [endpoint['symbols'][i] for i in inverse]
    xyz = np.asarray(endpoint['source_coordinates_angstrom'])[inverse].tolist()
    reference = {k: np.asarray(endpoint['source_tmc_be'][k])[np.ix_(inverse, inverse)].tolist()
                 for k in ('B', 'electron_count_mask')}
    original = dict(symbols=symbols, coordinates_angstrom=xyz,
                    total_charge=endpoint['total_charge'], multiplicity=endpoint['multiplicity'],
                    full_precision_sha256=digest(dict(symbols=symbols, coordinates_angstrom=xyz)),
                    geometry_sha256=geometry_hash(symbols, xyz), binding=binding)
    require(binding.get('geometry_sha256') == original['geometry_sha256'],
            'Generated raw endpoint source geometry binding changed')
    checked(option, original, reference)
    return True


def _checked_components(endpoint):
    """Bind a qualified component to its actual translated assembled block.

    An aggregate is a derived placement, never a native single-component source.
    The exact saved pre-translation coordinates supply the full-precision hash;
    floating-point subtraction is used only to verify placement.
    """
    from raw_connectivity_retry import require, digest, geometry_hash
    binding = endpoint.get('source') or {}
    assembly = endpoint.get('component_assembly') or binding.get('component_assembly') or {}
    if isinstance(assembly, bool):
        # Older releases used a flag plus flat source records. These records
        # document placement only; they cannot qualify a generated reference.
        records = binding.get('component_source_records')
        require(isinstance(records, list) and bool(records)
                and all(isinstance(row, dict) for row in records),
                'Legacy assembly flag lost its component source records')

        def generated_marker(value):
            if isinstance(value, dict):
                return (value.get('source_parent_id') in REQUIRED_ENDPOINT_SOURCE_PARENTS
                        or value.get('generated_source_reference_review') is not None
                        or any(generated_marker(v) for v in value.values()))
            return isinstance(value, list) and any(generated_marker(v) for v in value)

        provenance = [records, endpoint.get('component_assembly'),
                      binding.get('component_assembly'), endpoint.get('components'),
                      binding.get('components')]
        require(not generated_marker(provenance),
                'Generated component requires a complete structured assembly review')
        return False
    require(isinstance(assembly, (dict, list)), 'Invalid component assembly provenance')
    rows = assembly if isinstance(assembly, list) else assembly.get('components', [])
    require(isinstance(rows, list), 'Invalid component assembly rows')
    relevant = []
    for row in rows:
        if not isinstance(row, dict):
            continue
        source = row.get('source') or {}
        require(isinstance(source, dict), 'Invalid component source binding')
        mandatory = source.get('source_parent_id') in REQUIRED_ENDPOINT_SOURCE_PARENTS
        if mandatory or row.get('generated_source_reference_review') is not None:
            relevant.append(row)
    if not relevant:
        return False
    n = len(endpoint['symbols'])
    permutation = endpoint.get('source_permutation_0based', list(range(n)))
    require(sorted(permutation) == list(range(n)), 'Generated component aggregate mapping is not bijective')
    inverse = np.argsort(permutation)
    symbols = [endpoint['symbols'][i] for i in inverse]
    source_xyz = np.asarray(endpoint['source_coordinates_angstrom'])[inverse]
    optimized_xyz = np.asarray(endpoint['coordinates_angstrom'])[inverse]
    matrices = {k: np.asarray(endpoint['source_tmc_be'][k])[np.ix_(inverse, inverse)]
                for k in ('B', 'electron_count_mask')}
    for row in relevant:
        count, offset = row['atom_count'], row['native_row_offset_0based']
        indices = list(range(offset, offset + count))
        require(type(count) is int and count > 0 and type(offset) is int
                and 0 <= offset and offset + count <= n
                and row['assembled_atom_indices_0based'] == indices
                and row['native_atom_indices_0based'] == list(range(count))
                and row.get('rotation_applied') is False,
                'Generated component native assembly rows changed')
        source = row['source']; state = row['state']
        part_symbols = symbols[offset:offset + count]
        xyz = row['original_source_coordinates_angstrom']
        final_xyz = row['original_optimized_coordinates_angstrom']
        translation = np.asarray(row['translation_angstrom'])
        require(translation.shape == (3,) and np.isfinite(translation).all()
                and np.asarray(xyz).shape == np.asarray(final_xyz).shape == (count, 3)
                and np.max(np.abs(source_xyz[indices] - (np.asarray(xyz) + translation))) <= 1e-12
                and np.max(np.abs(optimized_xyz[indices] - (np.asarray(final_xyz) + translation))) <= 1e-12,
                'Generated component source or optimized placement changed')
        require(geometry_hash(part_symbols, xyz) == row['original_source_geometry_sha256']
                == source.get('geometry_sha256')
                and geometry_hash(part_symbols, final_xyz) == row['original_optimized_geometry_sha256'],
                'Generated component original geometry binding changed')
        other = [i for i in range(n) if i not in indices]
        require(not np.any(matrices['B'][np.ix_(indices, other)])
                and not np.any(matrices['B'][np.ix_(other, indices)]),
                'Generated component gained cross-component source contacts')
        reference = {k: matrix[np.ix_(indices, indices)].tolist()
                     for k, matrix in matrices.items()}
        require(digest(reference) == row['original_source_tmc_be_sha256'],
                'Generated component native source matrix binding changed')
        if 'source_tmc_be' in row:
            require(all(row['source_tmc_be'][k] == reference[k] for k in reference),
                    'Generated component full source model changed')
        if 'symbols' in row:
            require(row['symbols'] == part_symbols, 'Generated component element rows changed')
        if 'source_coordinates_angstrom' in row:
            require(row['source_coordinates_angstrom'] == xyz,
                    'Generated component redundant source coordinates disagree')
        if 'source_permutation_0based' in row:
            require(row['source_permutation_0based'] == list(range(count)),
                    'Generated component native reference mapping changed')
        for field in ('total_charge', 'multiplicity'):
            if field in row:
                require(row[field] == state[field], 'Generated component redundant state disagrees')
        original = dict(symbols=part_symbols, coordinates_angstrom=xyz,
                        total_charge=state['total_charge'], multiplicity=state['multiplicity'],
                        full_precision_sha256=digest(dict(symbols=part_symbols, coordinates_angstrom=xyz)),
                        geometry_sha256=geometry_hash(part_symbols, xyz), binding=source)
        checked(row.get('generated_source_reference_review'), original, reference)
    return True


def checked(option, original, reference):
    from raw_connectivity_retry import require, file_hash, digest, geometry_hash, _xyz_file, raw_edges

    def read_ref(item):
        path = Path(item['path'])
        require(path.is_absolute() and path.is_file() and file_hash(path) == item['sha256'],
                'Generated raw-source reference evidence changed')
        data = path.read_bytes()
        return json.loads(gzip.decompress(data) if data[:2] == b'\x1f\x8b' else data)

    require(isinstance(option, dict) and option.get('policy') == POLICY,
            'Generated raw-source review is required')
    review_ref = option.get('review', {})
    require(REGISTERED_REVIEWS.get(option.get('review_id')) == review_ref.get('sha256')
            and review_ref.get('sha256'), 'Unregistered generated raw-source review')
    document = read_ref(review_ref)
    checker_sha = REGISTERED_COMPLETE_TRACE_CHECKERS.get(option.get('review_id'))
    if checker_sha:
        require(document.get('schema_version') == 1
                and document.get('review_complete') is True
                and document.get('checker', {}).get('sha256') == checker_sha,
                'Unregistered complete generated-reference trace checker')
        from source_extension_guards import _guard, isolated_stereo_settings
        with isolated_stereo_settings():
            return _guard(document['checker']['path'], checker_sha).checked(document, original, reference)
    binding = original['binding']
    require(document.get('schema_version') == 1 and document.get('policy') == POLICY
            and document.get('review_complete') is True,
            'Incomplete generated raw-source review')
    require(binding.get('source_path') is None and binding.get('source_sha256') is None
            and binding.get('source_published_coordinates') is False
            and option.get('review_id') in REGISTERED_SOURCE_ORIGINS
            and binding.get('geometry_origin') == REGISTERED_SOURCE_ORIGINS[option['review_id']],
            'Generated raw-source provenance must remain explicitly unpublished')
    require(document['source_binding_sha256'] == digest(binding)
            and document['source_parent_id'] == binding['source_parent_id']
            and document['source_full_precision_sha256'] == original['full_precision_sha256']
            and document['source_geometry_sha256'] == original['geometry_sha256']
            and document['symbols'] == original['symbols']
            and document['total_charge'] == original['total_charge']
            and document['multiplicity'] == original['multiplicity'],
            'Generated raw-source geometry, state or construction binding changed')
    construction = binding['construction_receipt']
    require(construction.get('source_TS_generated_or_optimized') is False
            and document['original_source_TS_generated_or_optimized'] is False
            and construction['qualification'] == document['construction_qualification']
            and binding['seed_specification'] == document['seed_specification']
            and construction['initial_seed_geometry_sha256'] == binding['initial_seed_geometry_sha256']
            == document['initial_seed_geometry_sha256'], 'Generated raw-source lineage changed')
    spec = read_ref(document['seed_specification'])
    qualified = read_ref(document['construction_qualification'])
    seed = qualified['entry']
    quantum = qualified['optimization']
    symbols = original['symbols']; n = len(symbols)
    require(qualified.get('status') == 'ok' and seed['endpoint_id'] == binding['source_parent_id']
            and seed['symbols'] == spec['symbols'] == symbols
            and seed['source_coordinates_angstrom'] == spec['seed_coordinates_angstrom']
            and spec.get('no_TS_generated_or_optimized') is True
            and geometry_hash(symbols, spec['seed_coordinates_angstrom']) == document['initial_seed_geometry_sha256']
            and spec['charge'] == seed['state']['total_charge'] == original['total_charge']
            and spec['multiplicity'] == seed['state']['multiplicity'] == original['multiplicity'],
            'Generated raw-source seed does not match the actual qualification')

    def physical(receipt, xyz, fixed):
        check_quantum(receipt, n)
        require(receipt.get('ok') is True and receipt.get('returncode') == 0
                and receipt.get('method') == 'g-xTB' and '--gxtb' in receipt.get('command', [])
                and receipt.get('optimization_requested') is True and receipt.get('symbols') == symbols
                and receipt.get('charge') == original['total_charge']
                and receipt.get('multiplicity') == original['multiplicity']
                and receipt.get('frozen_indices_0based') == sorted(fixed)
                and len(fixed) < n and receipt.get('movable_atom_count', 1) != 0,
                'Invalid generated reference physical qualification')
        _xyz_file(receipt['artifacts']['input.xyz'], symbols, xyz)
        _xyz_file(receipt['artifacts']['xtbopt.xyz'], symbols, receipt['coordinates_angstrom'])
        control = Path(receipt['artifacts']['xcontrol.inp']).read_text()
        match = re.search(r'atoms:\s*([\d,\s]+)', control)
        actual = sorted(int(x) - 1 for x in re.findall(r'\d+', match.group(1))) if match else []
        require(actual == sorted(fixed), 'Generated reference actual fixes differ')

    physical(quantum, seed['source_coordinates_angstrom'], construction['qualification_fixes'])
    require(quantum['coordinates_angstrom'] == original['coordinates_angstrom']
            and qualified['lewis_source']['status'] == qualified['lewis_optimized']['status'] == 'ok'
            and all(qualified['lewis_optimized']['tmc_be'][k] == reference[k]
                    for k in ('B', 'electron_count_mask')),
            'Generated raw-source reference is not the actual qualified full-model output')
    # This qualified reference itself used a diagnosed raw-contact restart.
    # Reproduce its exact new incident atoms instead of accepting an unexplained
    # larger initial set as proof of the generated minimum.
    prior = read_ref(qualified['prior_failure'])
    first = prior['optimization']
    initial = qualified['initial_frozen']
    physical(first, seed['source_coordinates_angstrom'], initial)
    require(prior['entry']['source_coordinates_angstrom'] == seed['source_coordinates_angstrom'],
            'Generated qualification did not restart its immutable seed')
    before = raw_edges(symbols, seed['source_coordinates_angstrom'], qualified['classifier'])
    after = raw_edges(symbols, first['coordinates_angstrom'], qualified['classifier'])
    a, b = {tuple(e[:2]) for e in before}, {tuple(e[:2]) for e in after}
    changed = {i for edge in a ^ b for i in edge}
    extra = changed - set(initial)
    require(extra and sorted(extra) == qualified['supplemental_raw_frozen']
            and sorted(set(initial) | extra) == construction['qualification_fixes'],
            'Generated qualification supplementary fixes lack actual raw-contact evidence')
    require(binding.get('inference_evidence') == document['source_inference_evidence']
            and binding['inference_evidence'], 'Generated raw-source inference evidence missing')
    for evidence in binding['inference_evidence']:
        require(evidence.get('locator') and evidence.get('claim')
                and file_hash(evidence['path']) == evidence['sha256'],
                'Generated raw-source source evidence changed')
    return document
