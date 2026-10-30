"""Explicit expression source/scale selection without modifying AnnData."""
import numpy as np

INPUT_SCALES = {'legacy_auto', 'raw_counts', 'log1p', 'processed'}


def validate_input_options(layer=None, scale='legacy_auto'):
    if layer is not None and (not isinstance(layer, str) or not layer.strip()):
        raise ValueError('Input layer must be None (X) or a nonempty exact layer name.')
    if scale not in INPUT_SCALES:
        raise ValueError(f'Unsupported input scale: {scale}')


def resolve_input(adata, *, layer=None, scale='legacy_auto'):
    validate_input_options(layer, scale)
    if layer is not None and layer not in adata.layers:
        raise ValueError(f'Input layer not found: {layer}; refusing fallback to X.')
    matrix = adata.X if layer is None else adata.layers[layer]
    if matrix is None or matrix.shape != (adata.n_obs, adata.n_vars):
        raise ValueError('Selected expression matrix is missing or has an invalid shape.')
    # Sparse storage is inspected directly; never densify the full matrix.
    values = np.asarray(matrix.data if hasattr(matrix, 'toarray') else matrix)
    if scale == 'legacy_auto':
        transform = bool(values.size and np.nanmin(values) >= 0 and np.nanmax(values) > 20)
    else:
        if not np.isfinite(values).all():
            raise ValueError('Explicit input scale requires finite matrix values.')
        if scale in {'raw_counts', 'log1p'} and np.any(values < 0):
            raise ValueError(f'{scale} input cannot contain negative values.')
        if scale == 'raw_counts' and not np.allclose(values, np.rint(values), rtol=0, atol=1e-6):
            raise ValueError('raw_counts requires integer-like counts; use processed for normalized values.')
        transform = scale == 'raw_counts'
    return matrix, transform, {
        'matrix_source': 'AnnData.X' if layer is None else f'AnnData.layers[{layer!r}]',
        'input_layer': layer, 'declared_scale': scale,
        'scale_policy': 'legacy_auto_nonnegative_max_gt_20' if scale == 'legacy_auto' else 'explicit',
        'applied_transform': 'log1p' if transform else 'none',
        'warning': 'Heuristic only; scale is not verified.' if scale == 'legacy_auto' else
                   'User-declared scale; data provenance must be verified independently.',
    }
