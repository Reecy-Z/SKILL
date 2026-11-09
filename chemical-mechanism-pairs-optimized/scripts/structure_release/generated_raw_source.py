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
REGISTERED_REVIEWS = {
    'Liu173_dppp5_conditional_M1_raw_BE_source_20261107_v1':
        'd2bb2db0df59feea535fb6e103f62016f233695266ff6af10a30431c68eea738',
    'Liu173_dppm3_diagram_generated_raw_source_20261107_v1':
        '08dc3feee0adefbbb99aae90b1557217554df51797db954638342d8b8079a272',
    'Wu064_generated_Rh8a_raw_source_20261107_v1':
        '659da497185275102060638206d05f2ec4858d22934eb7f0d610f349089aaebb',
    'Eisenstein090_Ru_DOX_I_diagram_generated_raw_source_20261107_v1':
        '7f3a8050e39ba982b8841c6ae7a22c56f35039acad8a17480d95eef50320c1ac',
    'Liu113_26_I2_CC_generated_raw_source_20261107_v1':
        'ba1f3de8bd709e714d8940b33ea387ad537c54d03ac703273ea0e78284786b6b',
    'Liu113_23_I5_CC_generated_raw_source_20261107_v1':
        'ce3d0ba4455431b5735c596c330ade408113cb0c9bc3fe5dd2fa5f3f1c870b24',
    'Liu113_23_I6_CC_generated_raw_source_20261107_v1':
        'faf2843d8e1713a13fbad6243369424ebc041a5cbd89643fc181c4594c392af2',
}
REGISTERED_SOURCE_ORIGINS = {
    'Liu173_dppp5_conditional_M1_raw_BE_source_20261107_v1':
        'source_defined_constructed_endpoint_173_conditional_M1_v1',
    'Liu173_dppm3_diagram_generated_raw_source_20261107_v1':
        'source_defined_constructed_endpoint_173_current_v2',
    'Wu064_generated_Rh8a_raw_source_20261107_v1':
        'user_authorized_R_TS_constructed_product',
    'Eisenstein090_Ru_DOX_I_diagram_generated_raw_source_20261107_v1':
        'paper090_source_diagram_constructed_metal_current_v2',
    'Liu113_26_I2_CC_generated_raw_source_20261107_v1':
        'user_authorized_R_TS_constructed_product_p113_current_v1',
    'Liu113_23_I5_CC_generated_raw_source_20261107_v1':
        'user_authorized_R_TS_constructed_product_p113_current_v1',
    'Liu113_23_I6_CC_generated_raw_source_20261107_v1':
        'user_authorized_R_TS_constructed_product_p113_current_v1',
}
# These newly registered source references require independent reconstruction
# even when the subsequent production optimization has an ordinary trace.
REQUIRED_ENDPOINT_REVIEW_ORIGINS = {
    'source_defined_constructed_endpoint_173_conditional_M1_v1',
    'source_defined_constructed_endpoint_173_current_v2',
    'user_authorized_R_TS_constructed_product_p113_current_v1',
}
REQUIRED_ENDPOINT_SOURCE_PARENTS = {
    '173:dppp_5_conditional',
    '173:dppm_3_current',
    'constructed:26---I-2_CC', 'constructed:23---I-5_CC', 'constructed:23---I-6_CC',
}

# One exact reviewed reference contains both a raw-ILP failure restart and a
# subsequent full-BE-delta restart. Its approved checker replays every physical
# evidence check; other registered references retain the linear contract below.
REGISTERED_COMPLETE_TRACE_CHECKERS = {
    'Liu173_dppp5_conditional_M1_raw_BE_source_20261107_v1':
        'aa93004256a25fd4c414e4280248d0171816a8e280d158b142972f77982dc9b1',
}


# Exact reviewed Liu172 complete physical SOURCE OUTPUT traces (six references).
REGISTERED_REVIEWS.update({'Liu172_f17e9a3bce7541747a3b_generated_OUTPUT_20261108_v1': '02f649da56876e782ead512086a6b91fcfa2218dec3934e6c78bcd54c4cc14f2', 'Liu172_b194e8fa462eb6e8d266_generated_OUTPUT_20261108_v1': 'b69249d74485158d2ca2326da1b86a5f0ca0be8face9c9393432d40daee3f667', 'Liu172_8623c97f0961e35004f2_generated_OUTPUT_20261108_v1': 'af046a58897ae9886a617f363c4a984f14f5334148254eb07cadeac06f5adfa3', 'Liu172_801e7e45c5942f6e8fcd_generated_OUTPUT_20261108_v1': '39168be366cda26d70a8bb6537c9b00f4881b3211c6c5469465be2b12284f7ab', 'Liu172_c9a3aaca741edfc463cd_generated_OUTPUT_20261108_v1': '32454e952c9a787f3afa15c63eb6c313e6f86832772adf307985298b4863e750', 'Liu172_adbca728397b25eb0fc5_generated_OUTPUT_20261108_v1': '56008a87108d73ae8c9cbad577466c1e4c4824a4c10bf7bbfbf917c7419d1bb0'})
REGISTERED_SOURCE_ORIGINS.update({'Liu172_f17e9a3bce7541747a3b_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_b194e8fa462eb6e8d266_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_8623c97f0961e35004f2_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_801e7e45c5942f6e8fcd_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_c9a3aaca741edfc463cd_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_adbca728397b25eb0fc5_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1'})
REGISTERED_COMPLETE_TRACE_CHECKERS.update({'Liu172_f17e9a3bce7541747a3b_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_b194e8fa462eb6e8d266_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_8623c97f0961e35004f2_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_801e7e45c5942f6e8fcd_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_c9a3aaca741edfc463cd_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_adbca728397b25eb0fc5_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451'})
REQUIRED_ENDPOINT_REVIEW_ORIGINS.update({'paper172_source_diagram_generated_current_qualified_v1'})
REQUIRED_ENDPOINT_SOURCE_PARENTS.update({'172_Fig7.17_Cross_side_E_to_Z_C:qualified_OUTPUT:b194e8fa462eb6e8d266b35bc086d9471713b5424f8f5df5a4fe31b607ff0c4c', '172_Scheme76_distal_C:qualified_OUTPUT:adbca728397b25eb0fc5e84b112bdb2acc5f337f55ed53a17d5d24da757f8157', '172_Fig7.17_Cross_side_Z_to_E_C:qualified_OUTPUT:8623c97f0961e35004f2d977d485c505c7727da113ea174e74b466e24a52eec8', '172_Fig7.17_Cross_bottom_E_to_E_C:qualified_OUTPUT:f17e9a3bce7541747a3bff14ebb611bc6ec9811a1303602d180a2d727adef25c', '172_Scheme713_R_second_OA:qualified_OUTPUT:c9a3aaca741edfc463cdc3076cf1c5f0d515295e1c87f6c55479b9d21df57542', '172_Scheme71_first_C:qualified_OUTPUT:801e7e45c5942f6e8fcd5e2b49fe08fc48348116935ea5290f02a4a512ac3370'})


# Exact reviewed Liu172 production-failure-derived SOURCE OUTPUT traces (ten references).
REGISTERED_REVIEWS.update({'Liu172_14f3ce1376e390c289fe_generated_OUTPUT_20261108_v1': '632275726bb32f0b1c0060fe960f5979fb774b9f1b4513511ab20a7afb1510ca', 'Liu172_34343d17c92df2480000_generated_OUTPUT_20261108_v1': '2ab63da261a636178059b5ea66de281c6195e3ffe832a5abf440099ba6d83a95', 'Liu172_3901e3c874ec4325c72c_generated_OUTPUT_20261108_v1': '54bcecbc67e97c5e725e73f5fdd8f677f170035b51ff5d263b8d380f9986cd72', 'Liu172_3b060f464360fa01540a_generated_OUTPUT_20261108_v1': '8189a96bb5710819ad200a9a31cbaf15a749b35a5584e38623bc55a0e79d05bb', 'Liu172_5bb29a08917fbcb7369e_generated_OUTPUT_20261108_v1': 'c20deb2e4791dee11031169a850ba13544db1ec77cfbaeb25e6fe95e31baaec5', 'Liu172_25b93e6f9cc1f5980b4c_generated_OUTPUT_20261108_v1': '68310c60b952279ae8b9a0aa8e443440b5ac37e732299354db24359221551cad', 'Liu172_f08d9bec6167082383c1_generated_OUTPUT_20261108_v1': 'fc462cf97b8564c5faf58163a89a007d3fef831e993625a3042b3bc407bc4135', 'Liu172_88458f9dd27b383ef2ab_generated_OUTPUT_20261108_v1': 'deca70fe24bcb3c57c8666fe427f4908ae70ecef8f8f33488520fe3b3ee8b4af', 'Liu172_2ba11458ae4567d2d01b_generated_OUTPUT_20261108_v1': 'ebdbb00fb0e49e99aa258dc77b9484b108dc2038b3b2d1b27e1788264fc8039e', 'Liu172_5554c9035d8a2e0c617e_generated_OUTPUT_20261108_v1': 'c014ba80af616d814ef33f006db83eb1cdc96d6e29cd48c2d02e5d37882abef7'})
REGISTERED_SOURCE_ORIGINS.update({'Liu172_14f3ce1376e390c289fe_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_34343d17c92df2480000_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_3901e3c874ec4325c72c_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_3b060f464360fa01540a_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_5bb29a08917fbcb7369e_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_25b93e6f9cc1f5980b4c_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_f08d9bec6167082383c1_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_88458f9dd27b383ef2ab_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_2ba11458ae4567d2d01b_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1', 'Liu172_5554c9035d8a2e0c617e_generated_OUTPUT_20261108_v1': 'paper172_source_diagram_generated_current_qualified_v1'})
REGISTERED_COMPLETE_TRACE_CHECKERS.update({'Liu172_14f3ce1376e390c289fe_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_34343d17c92df2480000_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_3901e3c874ec4325c72c_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_3b060f464360fa01540a_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_5bb29a08917fbcb7369e_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_25b93e6f9cc1f5980b4c_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_f08d9bec6167082383c1_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_88458f9dd27b383ef2ab_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_2ba11458ae4567d2d01b_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451', 'Liu172_5554c9035d8a2e0c617e_generated_OUTPUT_20261108_v1': '9a830b8334b7433c7edaa3adfb2566e5589f50e4ed471391e7e85ee8ded33451'})
REQUIRED_ENDPOINT_REVIEW_ORIGINS.update({'paper172_source_diagram_generated_current_qualified_v1'})
REQUIRED_ENDPOINT_SOURCE_PARENTS.update({'172_Scheme76_distal_C:qualified_OUTPUT:5554c9035d8a2e0c617e1aada9843b115ad38b6488fc7c5902b6f4be68323678', '172_Scheme71_first_C:qualified_OUTPUT:f08d9bec6167082383c15dbf3b8e774995732884d28ae712f696e590e357dcce', '172_Fig7.17_Cross_side_Z_to_E_C:qualified_OUTPUT:5bb29a08917fbcb7369e0190bfa12f1e7482bb6e045466f03420ec870343d2f6', '172_Fig7.17_Cross_side_Z_to_E_C:qualified_OUTPUT:3b060f464360fa01540a6604bd4f75c029018bf3cc2443e281917fea484f42f9', '172_Fig7.17_Cross_bottom_E_to_E_C:qualified_OUTPUT:14f3ce1376e390c289fec2dd38a5829ba70553ebd3b17f2c1872368c280d4d52', '172_Fig7.17_Cross_side_E_to_Z_C:qualified_OUTPUT:3901e3c874ec4325c72c5c713219b1ab3927b46043a7e456783708f1d63079a6', '172_Fig7.17_Cross_side_E_to_Z_C:qualified_OUTPUT:34343d17c92df248000078dd539f04ecf11c2ba80f77f8a59891c86784f429cf', '172_Scheme713_R_second_OA:qualified_OUTPUT:88458f9dd27b383ef2abacb8279fcab1ba6e12780b5c89cbfb20348fb3d7f65b', '172_Scheme76_distal_C:qualified_OUTPUT:2ba11458ae4567d2d01b40aed4710de0350ae9662e4db501976fae3d65026aa1', '172_Scheme71_first_C:qualified_OUTPUT:25b93e6f9cc1f5980b4cb484e9f0a2873915cb7b3cf2c6da28d6a97779e31790'})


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
        from source_extension_guards import _guard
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
