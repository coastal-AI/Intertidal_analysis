"""Download the Sentinel-2 images of an estuary through openEO and keep them as yearly Zarr stores.

plan     the catalogue (free): images per year, the frame of the box, the credit estimate
jobs     the openEO jobs: process graph, creation, reattachment, polling, download
credits  the ledger shared by parallel downloads, and the guard that keeps them under a cap
to_zarr  netCDF part(s) of a year -> the year's Zarr store, checked bit for bit
"""
