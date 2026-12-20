"""Guard visibility checks for overlay export independent of source-tab mode."""
from pathlib import Path


def test_overlay_precedes_general_table_in_current_export_range():
    src = (Path(__file__).resolve().parents[1] /
           "src/lcms_toolkit/gui/main_window.py").read_text(encoding="utf-8")
    start = src.index("    def _current_xy(self):")
    stop = src.index("    def _reset_plot_view(self):", start)
    method = src[start:stop]
    assert method.index("if self.overlay_active:") < method.index('if self.data_mode=="GENERAL":')
