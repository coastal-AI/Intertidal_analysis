"""The automatic mask cleaning of pyintertidal.masks."""
import numpy as np

from pyintertidal import masks


def frame():
    """A sea along the top edge, an estuary below it, and an isolated blob far from the estuary."""
    sea = np.zeros((60, 60), bool)
    sea[:25, :] = True                                      # open sea, touches the north edge
    M = np.zeros((60, 60), bool)
    M[25:40, 20:40] = True                                  # the estuary's flats, touching the sea
    M[50:55, 2:7] = True                                    # a pond far inland
    M[45, 30] = True                                        # one noisy pixel
    return M, sea


def test_cleaning_only_removes_and_keeps_the_ria():
    M, sea = frame()
    keep = np.flatnonzero(M.ravel())
    cleaned, flags = masks.clean_production(keep, M.shape, sea)
    assert not (cleaned & ~M).any()                         # never adds a pixel
    assert cleaned[30, 30] and not cleaned[52, 4] and not cleaned[45, 30]
    assert np.array_equal(flags, cleaned.ravel()[keep])
    median, median_flags = masks.clean_production(keep, M.shape, sea, stage="median")
    assert median[52, 4] and not median[45, 30]             # the median alone keeps the pond, drops the noise
    assert np.array_equal(median_flags, median.ravel()[keep])


def test_the_chosen_rule():
    assert (masks.K, masks.PASSES, masks.EDGE) == (3, 1, "reflect")
    assert masks.RIA == dict(family="opening", param=10, base="M", gap=3, mouth=True)
