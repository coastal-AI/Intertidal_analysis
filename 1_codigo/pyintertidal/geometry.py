"""geometry.py: where the mouth is and how far each pixel is from it, through water."""

from __future__ import annotations

import numpy as np


def mouth_seeds(sea, side="any"):
    """The mouth: permanent-sea pixels on the image edge(s) ``side``.

    Parameters
    ----------
    sea : bool (rows, cols), the permanent sea.
    side : "north", "south", "west", "east", several joined by "+", or "any" (all four).
        A box the estuary leaves on another edge needs the sea edge alone, or the far
        end of the estuary would count as a second mouth.

    Returns a bool (rows, cols) array; raises ValueError when no sea pixel touches the
    chosen edge(s) (then there is no mouth to measure from).
    """
    sea = np.asarray(sea, bool)
    border = np.zeros_like(sea)
    sides = {name.strip().lower() for name in str(side).split("+")}
    if "any" in sides:
        sides = {"north", "south", "west", "east"}
    if "north" in sides:
        border[0, :] = True
    if "south" in sides:
        border[-1, :] = True
    if "west" in sides:
        border[:, 0] = True
    if "east" in sides:
        border[:, -1] = True
    seeds = sea & border
    if not seeds.any():
        raise ValueError("the permanent sea does not touch the chosen image edge: "
                         "there is no mouth to measure the distance from")
    return seeds


def along_distance(reachable, seeds, pixel_m):
    """The distance (m) from the mouth through the pixels water can occupy.

    A minimum-cost path (scikit-image MCP_Geometric, moves to the 8 neighbours, diagonal
    steps cost sqrt 2) over the ``reachable`` pixels, starting from every seed.

    Returns a float (rows, cols) array in m; NaN where water cannot reach (a pixel with
    no water path to the mouth).
    """
    from skimage.graph import MCP_Geometric

    costs = np.where(np.asarray(reachable, bool), 1.0, np.inf)
    mcp = MCP_Geometric(costs, fully_connected=True)
    distance, _ = mcp.find_costs(starts=[tuple(ix) for ix in np.argwhere(seeds)])
    distance = np.asarray(distance, float) * float(pixel_m)
    distance[~np.isfinite(distance)] = np.nan
    return distance
