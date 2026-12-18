"""Backward-compatible import path for IsoPhylo.

New code should import altanalyze3.components.bam.isophylo.
"""
from pathlib import Path
from .. import isophylo as _isophylo
from ..isophylo import __version__, __software_name__

# Resolve historical submodule imports against the canonical implementation.
__path__ = [str(Path(__file__).parent), *_isophylo.__path__]
