"""Compatibility with Photutils column naming APIs."""

try:
    from photutils import use_future_column_names
except ImportError:
    from contextlib import nullcontext as use_future_column_names

__all__ = ['use_future_column_names']
