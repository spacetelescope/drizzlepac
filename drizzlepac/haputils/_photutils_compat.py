"""Compatibility with Photutils column naming APIs."""

try:
    from photutils import use_future_column_names
except ImportError:
    # photutils < 3.0 has no column-name transition, so the context
    # manager is a no-op there.
    from contextlib import nullcontext as use_future_column_names

__all__ = ['use_future_column_names']
