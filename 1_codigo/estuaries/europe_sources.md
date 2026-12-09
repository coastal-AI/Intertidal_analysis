# Estuaries and rias of continental Europe: build notes (2026-12-09)

Outputs: `europe.json` (458 records, one per estuary, ria or lagoon system) and `europe_map.html` (1.56 MB, Leaflet 1.9.4 + OpenStreetMap tiles, data embedded).

Why: the EEA WISE WFD 2022 transitional-waters layer (water.discomap.eea.europa.eu, sdi.eea.europa.eu) returns HTTP 503 since 2026-12-07. The list was rebuilt from national WFD layers, HELCOM units and the EMODnet Coastal Wetlands 2025 product.

## Sources and licences

| Source | Licence | Attribution | URL |
|---|---|---|---|
| Vlaanderen - WFD Surface Water Bodies (transitional) | Modellicentie Gratis Hergebruik Vlaanderen v1.0 (CC BY 4.0 compatible) | Digitaal Vlaanderen / Vlaamse Milieumaatschappij (VMM) | https://geo.api.vlaanderen.be/WFD-SurfaceWaterBody/wfs |
| UBA datahub - WRRL Oberflaechengewaesser, Uebergangsgewaesser (MapServer Wa/WRRL layer 5) | dl-de/by-2-0 (UBA open data; not stated in the service itself) | Umweltbundesamt (UBA) / WasserBLIcK, BfG | https://datahub.uba.de/server/rest/services/Wa/WRRL/MapServer/5 |
| EMODnet Seabed Habitats - Coastal Wetlands in European waters (2025): F Estuarine waters, J/K Coastal lagoons | CC BY 4.0 | EMODnet Seabed Habitats (SYKE); includes Copernicus CORINE Land Cover 2018 and Habitats Directive data | https://emodnet.ec.europa.eu/geonetwork/srv/eng/catalog.search#/metadata/72603AD4-7B91-4D8A-B30E-879FED968129 |
| MITECO - Masas de agua superficial (poligonos) PHC 2022-2027 (transicion y costeras) | CC BY 4.0 (MITECO open-data reuse terms, attribution required) | Ministerio para la Transicion Ecologica y el Reto Demografico (MITECO), Spain | https://gis.miteco.gob.es/geoserver/ogc/features/v1/collections/agua:masas_aguaspf_2027_a |
| Sandre - BD Masses d eau VRAP2022: masses d eau de transition et cotieres (France metropolitaine) | Licence Ouverte / Open Licence Etalab 2.0 | Sandre / OFB, Agences de l eau | https://services.sandre.eaufrance.fr/geo/MasseDEau_VRAP2022 |
| YPEN - WFD transitional water bodies (Greece, mainland) | CC BY-SA 4.0 | Greek Ministry of Environment and Energy, Special Secretariat for Water | INSPIRE WFS, metadata eebb5aaa-12f3-4094-b051-998f2a7434e7 |
| HELCOM MADS - HOLAS 3 assessment units (Curonian, Vistula and Swedish estuary units) | CC BY 4.0 (HELCOM data policy) | HELCOM | https://maps.helcom.fi/arcgis/rest/services/MADS/Indicators_and_assessments/MapServer/426 |
| Regione FVG IRDAT/IDROGRAF and ARPAE Emilia-Romagna - corpi idrici di transizione | CC BY 4.0 | Regione Autonoma Friuli Venezia Giulia; ARPAE Emilia-Romagna | IRDAT/IDROGRAF WFS (FVG); ARPAE ArcGIS (Emilia-Romagna) |
| Natural Earth 10m (land mask, countries, rivers and places used for naming only) | Public domain | Natural Earth | https://www.naturalearthdata.com |
| Rijkswaterstaat - Kaderrichtlijn Water oppervlaktewaterlichamen (vlakken) | CC0 1.0 (Rijkswaterstaat open data) | Rijkswaterstaat | https://geo.rijkswaterstaat.nl/services/ogc/gdr/kaderrichtlijn_water/wfs |
| OpenStreetMap (Overpass API): Jadebusen relation 3108697 | ODbL 1.0 | (c) OpenStreetMap contributors | https://www.openstreetmap.org/relation/3108697 |
| PGW Wody Polskie - INSPIRE transitional water bodies (2016) | No explicit licence in the metadata (public INSPIRE service; verify before redistribution) | PGW Wody Polskie | INSPIRE download service, dataset 2cf0bf25-4de0-41b3-90a4-0cce65fd0f90 |
| APA SNIAmb - Massas de agua superficiais de transicao e costeiras, Portugal continental (PGRH 3.o ciclo) | Not specified on dados.gov.pt (open download; cite APA) | Agencia Portuguesa do Ambiente (APA), SNIAmb | https://sniambgeoviewer.apambiente.pt/Geodocs/shpzips/wise_vw_surfacewaterbody_transitional_ptcont.zip |

OpenStreetMap: only one polygon (Jadebusen, relation 3108697, the Jade is a coastal water in the German WFD and is unnamed in the UBA service) comes from OSM through the Overpass API. That geometry is derived from OpenStreetMap and is available under the Open Database License (ODbL 1.0), (c) OpenStreetMap contributors; any redistribution of the JSON must keep this attribution and the share-alike terms for that record. The map basemap tiles are (c) OpenStreetMap contributors.

Per country: ES MITECO (TW + Galician ria coastal waters + Mar Menor); PT APA SNIAmb (TW + Ria Formosa, Ria de Alvor, Obidos, Albufeira, Santo Andre, Esmoriz); FR Sandre (TW + Arcachon, Hossegor, Mont-Saint-Michel, Rade de Brest, Golfe du Morbihan); BE Flanders WFD TW; NL Rijkswaterstaat KRW (TW + Oosterschelde, Eems-Dollard coastal part, Zwin); DE UBA WRRL (5 TW) + OSM Jadebusen; GR YPEN TW (mainland); IT FVG + Emilia-Romagna TW; PL PGW Wody Polskie TW; LT/LV/SE HELCOM units. All other countries, and gaps in the above, come from EMODnet Coastal Wetlands 2025 (Ramsar F estuarine waters = CLC 522 + Habitats Directive 1130; J/K lagoons = CLC 521 + HD 1150).

## Rules

- Scope: mainland Europe. Pieces must touch the Eurasian polygon of Natural Earth 10 m land or lie within 3 km of its coast; EMODnet pieces nearer to an island larger than 50 km2 than to the mainland (e.g. Sicily at the Strait of Messina) are also dropped. UK, Ireland, Iceland, Norway (fjords are not rias), Asian Turkey, Cyprus, Malta and North Africa are excluded. 40 national water bodies were dropped as island pieces (Balearic TW, Corsican lagoons).
- Merge: pieces within 500 m are one record (union-find on EPSG:3035 geometries). Named groups merge explicitly and never chain into each other: the Galician and Cantabrian rias (TW inner part + ria coastal water bodies, e.g. Ria de Vigo = Vigo, Moana, Rande, Porto de Vigo, Oitaven-Verdugo), cross-border estuaries (Mino/Minho, Guadiana, Scheldt, Ems-Dollard), multi-body estuaries (Tejo, Sado, Guadalquivir, Huelva, Cadiz) and delta complexes (Ebro, Llobregat, Emporda, Rhone/Camargue, Narbonnais). Name: the group name, else the name of the largest WFD piece (suffixes such as _tramo2, -WB3, aval/amont removed).
- EMODnet pieces within 1 km of a national water body are dropped as duplicates (about 10,300 pieces); the rest are merged among themselves with the same 500 m rule. EMODnet has no names: records are named after the nearest Natural Earth river within 2 km (e.g. "Loire estuary") or the nearest Natural Earth town ("Lagoon near Burgas"); a few well-known systems are named by a point (Laguna di Venezia, Danube Delta, Ringkobing Fjord, Nissum Fjord, Limfjorden, Orbetello, Lesina, Varano, Po delta).
- Size: records under 0.05 km2 skipped (90); EMODnet-only records under 0.25 km2 also skipped (72) because they are mostly fragments.
- Box: bounds of the merged (unsimplified) polygon plus 1 km on every side, rounded outwards to 4 decimals. box_mpx_10m = box km2 / 100. credits_per_year_est = 3.3 + 9.2 * Mpx * images / 100 with images = 80 and 150.
- Geometry: simplified with 50 m tolerance in EPSG:3035, coordinates rounded to 5 decimals, made valid.
- Tidal regime (simple rule by sea basin): Mediterranean, Black Sea, Baltic, Kattegat, Skagerrak and the Danish North Sea coast north of 55.6 N = micro; French Atlantic, Channel and North Sea coasts north of 45 N, Belgium and the Scheldt = macro (spring range above about 4 m); other Atlantic, Cantabrian and North Sea sites (Portugal, Galicia, Cantabrian Spain, Arcachon, Adour, Wadden Sea, Ems, Weser, Elbe) = meso. Cantabrian spring ranges are close to 4 m and are kept meso by this rule.

## Counts

By tidal regime: macro 50, meso 104, micro 304.

| Country | Records | from national layers | macro | meso | micro |
|---|---|---|---|---|---|
| SE | 104 | 1 | 0 | 0 | 104 |
| ES | 81 | 77 | 0 | 59 | 22 |
| FR | 77 | 53 | 43 | 3 | 31 |
| GR | 40 | 26 | 0 | 0 | 40 |
| DE | 39 | 4 | 0 | 10 | 29 |
| IT | 31 | 7 | 0 | 0 | 31 |
| PT | 26 | 21 | 0 | 26 | 0 |
| AL | 15 | 0 | 0 | 0 | 15 |
| DK | 12 | 0 | 0 | 1 | 11 |
| BE | 6 | 5 | 6 | 0 | 0 |
| NL | 6 | 6 | 1 | 5 | 0 |
| TR | 6 | 0 | 0 | 0 | 6 |
| BG | 4 | 0 | 0 | 0 | 4 |
| PL | 3 | 3 | 0 | 0 | 3 |
| RO | 3 | 0 | 0 | 0 | 3 |
| EE | 2 | 0 | 0 | 0 | 2 |
| HR | 1 | 0 | 0 | 0 | 1 |
| LT | 1 | 1 | 0 | 0 | 1 |
| LV | 1 | 1 | 0 | 0 | 1 |

Campaign size: 959 Mpx in all boxes; 8572 to 14749 credits per year by the rule. Largest boxes: fr_estuaire_gironde 126.5 Mpx; pl_zatoka_gdanska_wewnetrzna 32.5 Mpx; es_estuario_del_guadalquivir 31.7 Mpx; nl_ems_dollard_eems_dollard 29.8 Mpx; nl_westerschelde_zeeschelde_scheldt_estuary 29.6 Mpx.

## Known gaps

- All 44 estuaries of the verification list are present as their own records.
- No national layer for Denmark, Italy outside Friuli-Venezia Giulia and Emilia-Romagna, Slovenia, Croatia, Montenegro, Albania, Bulgaria, Romania, Estonia, Finland and Sweden outside the HELCOM units: these rely on EMODnet (CLC 2018 + Habitats Directive), which is thinner and unnamed. Finland, Slovenia and Montenegro have no record; Croatia has one.
- Not covered by any source used: Ukraine, Russia (Kaliningrad, St Petersburg, Azov/Black Sea), Georgia. Norway left out on purpose (fjords).
- Spanish coastal water bodies other than the Galician rias and the Mar Menor were not added (they are open-coast segments); the French ones only for the five named bays. German coastal waters other than the Jade are unnamed in the UBA service and were not added (Wadden Sea flats are not estuaries).
- Atlantic ria and estuary pieces under 0.05 km2 are dropped; some very small Galician, Breton or Portuguese inlets may therefore be missing.
- The Gironde record includes the fluvial estuaries of the Garonne and Dordogne (WFD TW up to Bordeaux and Libourne), so its box is large; split it before a download if needed.
