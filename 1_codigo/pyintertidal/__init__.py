"""pyintertidal: intertidal elevation maps from Sentinel-2 and the tide (the MAREA method).

The package reads the Sentinel-2 images of an estuary from yearly Zarr stores
(zarr_cube), downloads them through openEO (download), screens the scenes for clouds
(stability, water), reads the tide at the mouth (boundary, gauges, overpass) and turns
the wet and dry record of every pixel into an elevation (marea, tide_estimators,
elevation, geometry). The mask cleaning (masks), the height above NMMA (datum), the
hypsometric curve (hypsometry) and the record of inputs and code (provenance) complete
a map. Modules are imported where they are used, so importing the package stays light.
"""

__version__ = "1.0.0"

from . import net, overpass, stability, water  # noqa: F401,E402  (light modules: numpy only at import)
