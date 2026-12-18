"""The embedded Arial settings used by the KINNEX Figure 5 exports."""

from contextlib import contextmanager
import os
from pathlib import Path
import warnings

from .psi_boxplot import FIGURE5_FONT_SETTINGS


@contextmanager
def figure5_font_context(**overrides):
    """Scope the reference settings through figure creation and PDF export."""
    from matplotlib import rc_context
    from matplotlib.font_manager import FontProperties, findfont, fontManager

    font_dir = os.environ.get("ALTANALYZE3_FONT_DIR")
    if font_dir:
        for font in sorted(Path(font_dir).glob("*.ttf")):
            fontManager.addfont(str(font))

    for weight in ("normal", "bold"):
        findfont(FontProperties(family=["Arial"], weight=weight), fallback_to_default=False)
    with rc_context({**FIGURE5_FONT_SETTINGS, **overrides}), warnings.catch_warnings():
        warnings.filterwarnings("error", message=r"Glyph .* missing from font\(s\) Arial\.")
        yield
