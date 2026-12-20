from pathlib import Path


def test_graphicslayoutwidget_background_is_set_compatibly():
    src = Path(__file__).parents[1] / "src" / "lcms_toolkit" / "gui" / "main_window.py"
    text = src.read_text(encoding="utf-8")
    assert 'GraphicsLayoutWidget(background=' not in text
    assert '_set_graphics_widget_background(self.hplc_graphics, "w")' in text
