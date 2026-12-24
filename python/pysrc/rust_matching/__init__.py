"""Minimum-weight perfect matching for quantum error correction.

A Rust port of PyMatching 2's sparse blossom decoder: the same predictions, and a
PyMatching-compatible ``Matching`` class, so code written for PyMatching ports by
changing the import::

    import rust_matching
    m = rust_matching.Matching.from_detector_error_model(dem)
    predictions = m.decode_batch(shots)

For sinter, ``rust_matching.sinter_decoders()`` gives decoders to pass as
``custom_decoders``.

Derived from PyMatching (https://github.com/oscarhiggott/PyMatching), Copyright 2022
PyMatching Contributors, Apache License 2.0. Please cite PyMatching's paper (Higgott and
Gidney, "Sparse Blossom: correcting a million errors per core second with
minimum-weight matching", Quantum 9, 1600 (2025)) when you use it.
"""

from rust_matching._core import Matching, __version__

__all__ = ["Matching", "sinter_decoders", "__version__"]


def sinter_decoders(reweighting_strength=1.0):
    """Decoders for ``sinter.collect(..., custom_decoders=...)``: ``"rust_matching"``
    and ``"rust_matching_correlated"`` (two-pass correlated matching, with the
    ``reweighting_strength`` of ``Matching.decode``)."""
    from rust_matching._sinter import RustMatchingDecoder

    return {
        "rust_matching": RustMatchingDecoder(),
        "rust_matching_correlated": RustMatchingDecoder(
            correlated=True, reweighting_strength=reweighting_strength),
    }
