"""Read-only dispatch for explicitly reviewed source stereo recovery proofs."""
from source_extension_guards import _guard

POLICY='source_restart_gxtb_reviewed_stereo_retry_v1'
APPROVED_CHECKERS={'79641a31242a3abe5b4e0111ad8094ca5de3a17b88d15ed3b68eab5f056865f3',
                   '5fe53b78382295ccbe5db590d695222706b38c8a05af291f54bf6d4022fc0645'}


def checked_trace(optimization, source_be=None, initial=None, **kwargs):
    binding=optimization.get('reviewed_stereo_retry',{}).get('checker',{})
    sha=binding.get('sha256')
    if optimization.get('adaptive_freeze_policy')!=POLICY or sha not in APPROVED_CHECKERS:
        raise ValueError('Unregistered source stereochemistry retry checker')
    return _guard(binding['path'],sha).checked_stereo_retry(optimization,source_be,initial,**kwargs)
