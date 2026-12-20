from lcms_toolkit.io.tabular import load_tabular_file


def test_headerless_dpt_two_column_trace(tmp_path):
    p = tmp_path / 'trace.dpt'
    p.write_text('3995.9,0.997\n3993.9,0.999\n3991.8,0.995\n', encoding='utf-8')
    ds = load_tabular_file(p)
    assert ds.numeric_columns == ['Column 1', 'Column 2']
    assert ds.frame.shape == (3, 2)
    assert float(ds.frame.iloc[0, 0]) == 3995.9
    assert float(ds.frame.iloc[-1, 1]) == 0.995
