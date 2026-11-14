"""Exact hash-bound source comparison checkers; ordinary rules remain default."""
import hashlib
import json
from pathlib import Path
from types import ModuleType

REGISTERED = {
    'Veiros142_OPBE_R_eta5_localization_20261110_v1': {
        'policy': 'Veiros142_source_bound_eta5_indenyl_LX2_localization_v1',
        'review': {
            'path': '/home/zhujingyuan/Mechanism_Data/Veiros_processed/run_20261110_001/papers/142/eta5_review.json',
            'sha256': 'f140d153c31abccdbc2998f40646fe69a4e974bc4adb07ada4eb206a4fade154',
        },
        'checker': {
            'path': '/home/zhujingyuan/Mechanism_Data/Veiros_processed/run_20261110_001/papers/142/eta5_checker.py',
            'sha256': 'e86b7ecf13e690fe85dd85f5690cb52845c777c5235a9db03d85f1385655b7b0',
        },
    },
}


def _require(value, reason):
    if not value:
        raise ValueError(reason)


def _bytes(reference):
    path = Path(reference['path'])
    _require(path.is_absolute() and path.is_file(), 'Missing registered comparison artifact')
    data = path.read_bytes()
    _require(hashlib.sha256(data).hexdigest() == reference['sha256'],
             'Registered comparison artifact changed')
    return data


def checked_trace_if_registered(optimization, source_be=None, initial=None):
    """Return None for ordinary traces; execute only an exact approved receipt."""
    matches = set()
    for row in optimization.get('adaptive_freeze_trace', []):
        receipt = row.get('reviewed_comparison')
        if not receipt:
            continue
        reference = receipt.get('review_file')
        for review_id, approved in REGISTERED.items():
            if reference == approved['review']:
                matches.add(review_id)
    if not matches:
        return None
    _require(len(matches) == 1, 'Mixed registered comparison checkers are not approved')
    review_id = next(iter(matches))
    approved = REGISTERED[review_id]
    review = json.loads(_bytes(approved['review']))
    _require(review.get('kind') == approved['policy'], 'Registered comparison policy changed')
    checker = approved['checker']
    code = _bytes(checker)
    module = ModuleType('_registered_source_comparison_' + checker['sha256'])
    module.__file__ = checker['path']
    exec(compile(code, checker['path'], 'exec'), module.__dict__)
    _require(module.POLICY == approved['policy'], 'Registered checker policy changed')
    return module.checked_trace(optimization, source_be, initial)
