"""Annotation-only regression coverage after user-supplied Qt screenshot."""
from __future__ import annotations

import pytest
from lcms_toolkit.plotting.annotation_callouts import (
    RING_LIFT_PX, RING_RADIUS_PX, annotation_label_gap,
    callout_scene_segments, ring_segment_offsets,
)
from lcms_toolkit.plotting.label_layout import Box, place_vertical_label


def test_ring_does_not_cover_peak_and_has_visible_tip_leader():
    apex=245.0  # y increases downward in Qt scene pixels
    upper,lower=ring_segment_offsets()
    assert lower > 0
    assert upper > lower
    assert RING_LIFT_PX - RING_RADIUS_PX == pytest.approx(lower)
    assert callout_scene_segments(apex) == ((245,245-lower),)


def test_label_baseline_starts_just_above_ring_without_detachment():
    apex=245
    upper,_ = ring_segment_offsets()
    baseline=apex-annotation_label_gap()
    assert abs((apex-upper)-baseline)==pytest.approx(4)
    assert callout_scene_segments(apex,baseline)==((245,245-ring_segment_offsets()[1]),
                                                   (apex-upper,baseline+2))


def test_stem_to_text_only_when_text_is_above_ring():
    apex=100
    upper,_=ring_segment_offsets()
    assert len(callout_scene_segments(apex,apex-upper+2))==1
    assert len(callout_scene_segments(apex,apex-upper-10))==2


def test_label_position_is_pegged_to_actual_peak_x_and_avoids_other_labels():
    bounds=Box(0,0,800,420)
    x=120;apex=250;w=65;h=28
    gap=annotation_label_gap()
    target=place_vertical_label(x,apex,w,h,bounds,occupied=[],peak_obstacles=[],gap=gap,max_levels=5)
    assert target is not None
    assert target.left+target.width/2==pytest.approx(x)
    assert target.bottom==pytest.approx(apex-gap)
    collide=place_vertical_label(x+8,apex,w,h,bounds,occupied=[target],peak_obstacles=[],gap=gap,max_levels=5)
    assert collide is not None
    assert collide.left+collide.width/2==pytest.approx(x+8)
    assert collide.top<target.top
    # Stem makes the moved red text traceable back to its ring/real peak.
    segments=callout_scene_segments(apex,collide.bottom)
    assert len(segments)==2


def test_auto_mz_labels_do_not_get_placed_above_neighboring_peaks():
    bounds=Box(0,0,600,350)
    prior=Box(240,120,80,22)
    # Only one close position is considered; if unavailable, hide auto labels.
    assert place_vertical_label(280,151,80,22,bounds,[prior],gap=6,max_levels=1) is None
