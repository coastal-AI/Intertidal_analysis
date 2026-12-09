"""masks.py: the automatic cleaning of the intertidal mask (the est10 rule of 2026-11-23).

The MAREA mask M (pixels wet in 10-90 % of more than 30 clear looks) holds isolated
noise and pieces outside the estuary. The rule, set against four masks cleaned by hand,
has two stages; it only removes pixels:

1. the median: R1 = (3 x 3 median of M) & M, one pass, the frame mirrored at its edges
   ('reflect'); for a 0/1 image the median is the majority of the window;
2. the ria: the open sea O is the permanent water S opened by a disk of 10 px (water
   narrower than about 20 px drops out), keeping its pieces that touch the frame's edge;
   the estuary's water is W = S - O; the graph G = M | W is grown by 3 px (never into
   O) so that pieces closer than about 6 px join (a bridge deck); the ria is the piece
   holding most pixels of R1 among those that touch O (its mouth); R2 = R1 inside the ria.

``clean_production(keep, shape, sea)`` applies both stages to a MAREA mask.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage

#: The median window's side (px), the number of passes and the edge treatment.
K, PASSES, EDGE = 3, 1, "reflect"
#: The ria rule: open sea by an opening of radius 10 px, pieces linked through M and the
#: estuary's water, gaps up to 2 x 3 px bridged, the ria must touch the open sea.
RIA = dict(family="opening", param=10, base="M", gap=3, mouth=True)
#: 8-connectivity: pixels touching at an edge or a corner join.
CONN8 = np.ones((3, 3), bool)


def median_majority(M, k, edge=EDGE):
    """The k x k median of the binary frame M (True where more than half the window is in M)."""
    return ndimage.median_filter(np.asarray(M, np.uint8), size=int(k), mode=edge, cval=0).astype(bool)


def median_clean(M, k=K, passes=PASSES, edge=EDGE):
    """Stage 1: ``passes`` times R = median_k(R) & R, starting from R = M (a subset of M)."""
    cleaned = np.asarray(M, bool).copy()
    for _ in range(passes):
        cleaned = median_majority(cleaned, k, edge) & cleaned
    return cleaned


def touching_edge(A):
    """The 8-connected pieces of the boolean frame A that touch the frame's edge."""
    labels, n = ndimage.label(np.asarray(A, bool), structure=CONN8)
    if n == 0:
        return np.zeros(labels.shape, bool)
    edge_labels = np.unique(np.concatenate([labels[0, :], labels[-1, :], labels[:, 0], labels[:, -1]]))
    return np.isin(labels, edge_labels[edge_labels > 0])


def open_sea(S, M, family, param):
    """The open sea O: the wide part of the permanent water S that reaches the frame's edge.

    'opening': S opened by a Euclidean disk of radius ``param`` px (eroded, then dilated
    back, both with distance transforms; outside the frame does not erode S).
    'buffer': the pixels of S farther than ``param`` px from land (neither S nor M).
    """
    S = np.asarray(S, bool)
    if family == "opening":
        core = ndimage.distance_transform_edt(S) > param if S.any() and not S.all() else S.copy()
        if not core.any():
            return np.zeros_like(S)
        wide = (ndimage.distance_transform_edt(~core) <= param) & S if not core.all() else S.copy()
    elif family == "buffer":
        land = ~S & ~np.asarray(M, bool)
        wide = S & (ndimage.distance_transform_edt(~land) > param) if land.any() else S.copy()
    else:
        raise ValueError(f"family is 'opening' or 'buffer', not {family}")
    return touching_edge(wide) & S


def ria_parts(R1, M, S, family=RIA["family"], param=RIA["param"], base=RIA["base"],
              gap=RIA["gap"], mouth=RIA["mouth"]):
    """Stage 2's pieces on a frame: (ria, O, W).

    O the open sea, W = S - O the estuary's water, G = base | W (base = M or R1). With
    gap > 0, G grown by ``gap`` px (never into O) defines the pieces, each keeping its own
    pixels of G. The ria is the piece holding most pixels of R1 (ties: the first label in
    raster order); with ``mouth``, only among the pieces 8-adjacent to O, unless none is.
    """
    R1, M, S = (np.asarray(a, bool) for a in (R1, M, S))
    O = open_sea(S, M, family, param)
    W = S & ~O
    G = (R1 if base == "R1" else M) | W
    if gap > 0 and G.any():
        grown = (ndimage.distance_transform_edt(~G) <= gap) & ~O
        labels, n = ndimage.label(G | grown, structure=CONN8)
    else:
        labels, n = ndimage.label(G, structure=CONN8)
    counts = np.bincount(labels[R1], minlength=n + 1)        # pixels of R1 in each piece
    counts[0] = 0                                            # never the background
    if mouth and O.any():
        touches = np.zeros(n + 1, bool)
        touches[np.unique(labels[ndimage.binary_dilation(O, structure=CONN8) & (labels > 0)])] = True
        if (counts * touches).max() > 0:
            counts = counts * touches
    if counts.max() == 0:
        return np.zeros_like(R1), O, W
    return (labels == int(np.argmax(counts))) & G, O, W


def connect_clean(R1, M, S, **ria_rule):
    """Stage 2 on arrays: R1 inside the ria (a subset of R1)."""
    ria, _, _ = ria_parts(R1, M, S, **ria_rule)
    return np.asarray(R1, bool) & ria


def full_clean(M, S):
    """Both stages with the chosen rule: the median, then the ria."""
    return connect_clean(median_clean(M), M, S)


def clean_production(keep, shape, sea, stage="full"):
    """The cleaned mask of a MAREA map.

    Parameters
    ----------
    keep : flat indices of the MAREA mask pixels (``extract``'s keep).
    shape : (rows, cols) of the frame.
    sea : bool (rows, cols), the permanent water (``extract``'s sea).
    stage : "full" (median, then ria) or "median" (the median alone).

    Returns
    -------
    (cleaned, keep_flags): the cleaned mask as bool (rows, cols), and one bool per pixel
    of ``keep`` (True for a pixel that stays), in keep order.
    """
    if stage not in ("full", "median"):
        raise ValueError(f"stage is 'full' or 'median', not {stage!r}")
    M = np.zeros(int(shape[0]) * int(shape[1]), bool)
    M[np.asarray(keep, np.int64)] = True
    M = M.reshape(shape)
    cleaned = median_clean(M)
    if stage == "full":
        cleaned = connect_clean(cleaned, M, np.asarray(sea, bool))
    return cleaned, cleaned.ravel()[keep]
