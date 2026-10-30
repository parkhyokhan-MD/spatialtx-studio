"""Additive program-zero diagnostics; never alter scores or metric QC."""
import numpy as np
import pandas as pd


def program_detection(result):
    c, s = result.activity_C, result.activity_S
    valid = np.isfinite(c) & np.isfinite(s) & (c >= 0) & (s >= 0)
    n = int(valid.sum())
    out = {'detection_valid_n': n, 'detection_invalid_n': int(len(c)-n),
           'detection_basis': 'nonnegative_program_activity; not raw gene detection',
           'detection_status': 'available' if n else 'unavailable'}
    for name, mask in [('C_zero', c == 0), ('S_zero', s == 0),
                       ('both_zero', (c == 0) & (s == 0))]:
        count = int((valid & mask).sum())
        out[name+'_n'] = count
        out[name+'_fraction'] = count/n if n else np.nan
    return out


def detection_display(summary):
    rows = []
    for _, row in summary.iterrows():
        for role in ('pre', 'post'):
            def get(key):
                return row.get(role+'_'+key, np.nan)
            available = get('detection_status') == 'available'
            notes = []
            if not available:
                notes.append('Unavailable: no valid inputs or older result without detection fields.')
            else:
                if get('C_zero_n') > 0 or get('S_zero_n') > 0:
                    notes.append('Program zeros observed; not proof of biological absence.')
                if get('both_zero_n') > 0:
                    notes.append('Both-zero spots have undefined Direction.')
                if get('detection_invalid_n') > 0:
                    notes.append('Invalid inputs excluded from zero-rate denominator.')
                if get('direction_qc_status') == 'PASS':
                    notes.append('Direction support PASS; robustness has not been tested.')
                else:
                    notes.append('Direction support not PASS; inspect existing metric QC.')
            def percent(key):
                value = get(key)
                return f'{100*value:.1f}%' if available and pd.notna(value) else 'N/A'
            rows.append(dict(pair_label=row.get('pair_label',''), sample_role=role.title(),
                axis=row.get('axis',''), valid_inputs=get('detection_valid_n') if available else 'N/A',
                C_zero=percent('C_zero_fraction'), S_zero=percent('S_zero_fraction'),
                both_zero=percent('both_zero_fraction'), Direction_defined=percent('direction_defined_fraction'),
                guidance=' '.join(notes)))
    return pd.DataFrame(rows)
