# Estuaries, rias, lagoons, tidal bays and tidal flats of Europe: build notes (2026-12-09, v2)

Outputs: `europe.json` (2894 records, one per estuarine, lagoon or intertidal system) and `europe_map.html` (13.1 MB, Leaflet 1.9.4, data embedded). Default basemap: OpenStreetMap data rendered by EOX, which also loads when the file is opened from disk; the layer switcher adds Sentinel-2 cloudless 2020 by EOX and the standard OpenStreetMap layer. The map has a category filter, the download boxes and a coverage layer (target pieces that no box covers, in red).

v2 (this version) adds the United Kingdom, Ireland, the Isle of Man, Iceland, Norway, the Faroe Islands, all islands (Balearics, Corsica, Sardinia, Sicily, Greek islands, Danish and Baltic islands), Cyprus and Malta (both EU members), tidal bays (category `tidal_bay`, split by tidal basin where the national layer allows), intertidal flats, marshes and saltworks from EMODnet (stage B, below), and Ukrainian and Russian Black Sea / Azov lagoons and limans from OpenStreetMap. The previous version (458 records) covered mainland Europe only.

Why: the EEA WISE WFD 2022 transitional-waters layer (water.discomap.eea.europa.eu, sdi.eea.europa.eu) returns HTTP 503 since 2026-12-07. The list is built from national WFD layers, HELCOM units, the EMODnet Coastal Wetlands 2025 product and, only where no open official layer exists, OpenStreetMap.

## Sources and licences

| Source | Licence | Attribution | URL |
|---|---|---|---|
| Vlaanderen - WFD Surface Water Bodies (transitional) | Modellicentie Gratis Hergebruik Vlaanderen v1.0 (CC BY 4.0 compatible) | Digitaal Vlaanderen / Vlaamse Milieumaatschappij (VMM) | https://geo.api.vlaanderen.be/WFD-SurfaceWaterBody/wfs |
| UBA datahub - WRRL Oberflaechengewaesser, Uebergangsgewaesser (MapServer Wa/WRRL layer 5) | dl-de/by-2-0 (UBA open data; not stated in the service itself) | Umweltbundesamt (UBA) / WasserBLIcK, BfG | https://datahub.uba.de/server/rest/services/Wa/WRRL/MapServer/5 |
| UBA datahub - WRRL Kuestengewaesser, Wattenmeer water bodies (types N2 and N4) | dl-de/by-2-0 (UBA open data; not stated in the service itself) | Umweltbundesamt (UBA) / WasserBLIcK, BfG | https://datahub.uba.de/server/rest/services/Wa/WRRL/MapServer |
| Miljoestyrelsen - Vandomraadeplaner 2021-2027, marine vandomraader (kystvande): Vadehavet tidal areas | Danish public data, free reuse with attribution (licence not stated in the service; verify before redistribution) | Miljoestyrelsen (Danish Environmental Protection Agency), MiljoeGIS | https://wfs2-miljoegis.mim.dk/vp3endelig2022/ows (vp3endelig2022:vp3e2022_marin_samlet) |
| EMODnet Seabed Habitats - Coastal Wetlands in European waters (2025): F Estuarine waters, J/K Coastal lagoons | CC BY 4.0 | EMODnet Seabed Habitats (SYKE); includes Copernicus CORINE Land Cover 2018 and Habitats Directive data | https://emodnet.ec.europa.eu/geonetwork/srv/eng/catalog.search#/metadata/72603AD4-7B91-4D8A-B30E-879FED968129 |
| EMODnet Seabed Habitats - Coastal Wetlands in European waters (2025): G Intertidal flats, H Intertidal marshes, Ss/Sp Saline marshes and pools, 5 Salt exploitation sites | CC BY 4.0 | EMODnet Seabed Habitats (SYKE); includes Copernicus CORINE Land Cover 2018 and Habitats Directive data | https://emodnet.ec.europa.eu/geonetwork/srv/eng/catalog.search#/metadata/72603AD4-7B91-4D8A-B30E-879FED968129 |
| MITECO - Masas de agua superficial (poligonos) PHC 2022-2027 (transicion y costeras) | CC BY 4.0 (MITECO open-data reuse terms, attribution required) | Ministerio para la Transicion Ecologica y el Reto Demografico (MITECO), Spain | https://gis.miteco.gob.es/geoserver/ogc/features/v1/collections/agua:masas_aguaspf_2027_a |
| Sandre - BD Masses d eau VRAP2022: masses d eau de transition et cotieres (France metropolitaine) | Licence Ouverte / Open Licence Etalab 2.0 | Sandre / OFB, Agences de l eau | https://services.sandre.eaufrance.fr/geo/MasseDEau_VRAP2022 |
| DAERA / NIEA - WFD Surface Water Body 2018 status (transitional and coastal water bodies), Northern Ireland | Open Government Licence v3.0 (OpenDataNI) | Contains public sector information licensed under the Open Government Licence v3.0 (DAERA / Northern Ireland Environment Agency) | https://services-eu1.arcgis.com/kswen6BYexuc1SUk/arcgis/rest/services/Surface_Water_Body_2018_Status/FeatureServer/0 |
| Environment Agency - WFD Transitional and Coastal Water Bodies Cycle 3 Classification 2022 (Simplified), England | Open Government Licence v3.0 | Contains Environment Agency information (c) Environment Agency and/or database right | https://environment.data.gov.uk/dataset/18e47f14-63c4-4217-a200-88cfe707f1ac |
| Natural Resources Wales - WFD Cycle 3 (2024 interim) transitional and coastal water bodies | Open Government Licence v3.0 (NRW open data on DataMapWales; verify per layer) | Contains Natural Resources Wales information (c) Natural Resources Wales and database right | https://datamap.gov.wales/geoserver/ows (geonode:nrw_wfd_c3_2024_interim_transitional, geonode:nrw_wfd_c3_2024_interim_costal) |
| SEPA - WFD estuary (transitional) and coastal water bodies, Scotland | Open Government Licence v3.0 (SEPA open data services) | (c) Scottish Environment Protection Agency; contains OS data (c) Crown copyright and database right | https://map.sepa.org.uk/server/rest/services/Open/Hydrography/MapServer (layers 1 and 2) |
| YPEN - WFD transitional water bodies (Greece, mainland) | CC BY-SA 4.0 | Greek Ministry of Environment and Energy, Special Secretariat for Water | INSPIRE WFS, metadata eebb5aaa-12f3-4094-b051-998f2a7434e7 |
| YPEN - WFD transitional water bodies (Greece, islands) | CC BY-SA 4.0 | Greek Ministry of Environment and Energy, Special Secretariat for Water | INSPIRE WFS, metadata eebb5aaa-12f3-4094-b051-998f2a7434e7 |
| HELCOM MADS - HOLAS 3 assessment units (Curonian, Vistula and Swedish estuary units) | CC BY 4.0 (HELCOM data policy) | HELCOM | https://maps.helcom.fi/arcgis/rest/services/MADS/Indicators_and_assessments/MapServer/426 |
| EPA Ireland - INSPIRE WFD Transitional and Coastal Waterbodies | CC BY 4.0 | Environmental Protection Agency (EPA), Ireland | https://epa-inspire-atom.s3.eu-west-1.amazonaws.com/files/atomEPA_INSPIRE_Ireland.xml |
| Regione FVG IRDAT/IDROGRAF and ARPAE Emilia-Romagna - corpi idrici di transizione | CC BY 4.0 | Regione Autonoma Friuli Venezia Giulia; ARPAE Emilia-Romagna | IRDAT/IDROGRAF WFS (FVG); ARPAE ArcGIS (Emilia-Romagna) |
| Natural Earth 10m (land mask, countries, rivers and places used for naming only) | Public domain | Natural Earth | https://www.naturalearthdata.com |
| Rijkswaterstaat - Kaderrichtlijn Water oppervlaktewaterlichamen (vlakken) | CC0 1.0 (Rijkswaterstaat open data) | Rijkswaterstaat | https://geo.rijkswaterstaat.nl/services/ogc/gdr/kaderrichtlijn_water/wfs |
| OpenStreetMap (Overpass API): Jadebusen relation 3108697 | ODbL 1.0 | (c) OpenStreetMap contributors | https://www.openstreetmap.org/relation/3108697 |
| OpenStreetMap via the QLever osm2rdf endpoint: lagoons (water=lagoon) and named limans / Sivash (natural=water, bay or wetland), Black Sea and Azov coasts of Ukraine and Russia, Russian Baltic coast (last resort: no open official layer found) | ODbL 1.0 | (c) OpenStreetMap contributors | https://qlever.dev/osm-planet |
| PGW Wody Polskie - INSPIRE transitional water bodies (2016) | No explicit licence in the metadata (public INSPIRE service; verify before redistribution) | PGW Wody Polskie | INSPIRE download service, dataset 2cf0bf25-4de0-41b3-90a4-0cce65fd0f90 |
| APA SNIAmb - Massas de agua superficiais de transicao e costeiras, Portugal continental (PGRH 3.o ciclo) | Not specified on dados.gov.pt (open download; cite APA) | Agencia Portuguesa do Ambiente (APA), SNIAmb | https://sniambgeoviewer.apambiente.pt/Geodocs/shpzips/wise_vw_surfacewaterbody_transitional_ptcont.zip |

Licences still to verify before redistribution: APA (Portugal) and PGW Wody Polskie (Poland) publish no explicit licence; Miljoestyrelsen (Denmark) states none in the WFS; the UBA service does not state dl-de/by-2-0 itself; NRW layers on DataMapWales are OGL v3 per the portal but each layer should be checked. All are official public services.

OpenStreetMap (ODbL 1.0, (c) OpenStreetMap contributors): Jadebusen (relation 3108697, Overpass, first build) and the Ukrainian and Russian lagoons and limans (QLever osm2rdf endpoint, 2026-12-09: `water=lagoon`, plus `natural=water|bay|wetland` whose name contains "лиман" or "Сиваш"; reservoirs, ponds, basins, rivers and canals left out; pieces of at least 0.25 km2 within 6 km of the Natural Earth 10 m coastline). Records from OSM carry the source in `info.sources` and their OSM ids in `info.codes`; redistribution of these records must keep the attribution and the share-alike terms. Names are transliterated (Ukrainian or Russian table) with the original in brackets.

Per country: ES MITECO (TW + Galician ria coastal waters + Mar Menor); PT APA SNIAmb; FR Sandre (TW + coastal waters of the tidal bays: Arcachon, Hossegor, Mont-Saint-Michel, Rade de Brest, Morbihan, Pertuis Charentais / Marennes-Oleron, Pertuis Breton / Aiguillon, Bourgneuf, Saint-Brieuc, Lancieux-Arguenon-Fresnaye, Morlaix, Lannion, Saint-Vaast, Baie des Veys); BE Flanders; NL Rijkswaterstaat (TW + Oosterschelde, Eems-Dollard, Zwin, Waddenzee); DE UBA (5 TW + the 13 Wattenmeer water bodies of types N2/N4, one record each) + OSM Jadebusen; DK Miljoestyrelsen (the four Vadehavet tidal areas: Juvre Dyb, Lister Dyb, Knudedyb, Grådyb); GR YPEN (mainland and islands); IT FVG + Emilia-Romagna; PL PGW Wody Polskie; LT/LV/SE HELCOM; GB Environment Agency (England), Natural Resources Wales, SEPA (Scotland), DAERA (Northern Ireland): all transitional water bodies plus coastal bodies that are tidal bays (Morecambe Bay, The Wash, Duddon, Hamford Water, Bridgwater Bay, Holy Island and Budle Bay, Solway, Blackwater, Mersey mouth, Burry Inlet, Conwy Bay, Swansea Bay, Menai Strait, Wigtown Bay, Findhorn, Loch Fleet, Kyles of Durness and Tongue, Strangford, Carlingford, Dundrum, Belfast and Larne loughs, Lough Foyle...) or lagoons; IE EPA (all transitional + 29 tidal bays + lagoons). Everything else, and gaps in the above, comes from EMODnet Coastal Wetlands 2025. No open national layer was found for Iceland; the Norwegian Vann-nett has no transitional layer and its coastal water bodies are whole fjords, so Norway and Iceland rely on EMODnet (CLC 2018 based). ISPRA publishes no open WFD layer for the rest of Italy, and the direct CLC 2018 vector download needs an EEA login; CLC classes 421/423 (salt marshes, intertidal flats), 521 (lagoons) and 522 (estuaries) are already in EMODnet.

## Rules

- Scope: all of Europe with its islands, between 34.4 and 72 N and 32 W and 45 E: EU and EEA countries, the United Kingdom, Ireland, the Isle of Man, the Faroe Islands, the Balkans, European (Thracian) Turkey, Ukraine, Russia west of 40 E (Kaliningrad, Gulf of Finland, Azov and Taman coasts; the Barents/White Sea coast has no source). Cyprus and Malta are included because they are EU members. Out: North Africa, the Levant, Asian Turkey, the Caucasus (Georgia), Greenland, Svalbard, Madeira and the Canaries (south of 34.4 N). The mainland-only rule and the islands >50 km2 rule of the first build are removed. Crimea is coded UA (UN General Assembly resolution 68/262; Natural Earth draws it as RU).
- Stage A (named systems): national water bodies, OSM limans and EMODnet classes F (estuarine waters) and J/K (coastal lagoons). EMODnet pieces within 1 km of a national piece are duplicates. Pieces within 500 m are one record (union-find in EPSG:3035); named groups never chain into each other; national and EMODnet pieces never chain; the v2 tidal bays (`nochain`) join only their own group. Records under 0.05 km2 are skipped; EMODnet-only records under 0.25 km2 too.
- Stage B (coverage): EMODnet classes G (intertidal flats), H (intertidal marshes), Ss/Sp (saline marshes) and 5 (saltworks), plus every stage-A EMODnet piece, are kept when less than 90 % of their area lies inside a stage-A box; they are merged at 500 m and become records when the cluster reaches 0.25 km2 (726 clusters below that were skipped). Category of a stage-B record: class with most area: F estuary, J/K lagoon, 5 saltworks, G tidal_flat, H/S marsh in micro-tidal seas and tidal_flat elsewhere.
- Names: group name, else the largest national piece (suffixes such as _tramo2, -WB3, aval/amont, Upper/Lower/Inner/Outer removed; GB/IE names get "estuary" unless they already say Loch, Lough, Firth, Bay, Harbour...). EMODnet pieces have no names: nearest Natural Earth river within 2 km ("Tidal flats at the Loire mouth"), else nearest town ("Marshes near Aveiro"); about 60 systems are named by a point (Laguna di Venezia, Stagno di Cabras, Stagnone di Marsala, Vendicari, Delta Neretve, Pantan, Secovlje, Ulcinj, Karavasta, Narta, Larnaca, Akrotiri, Burgas lakes, Razelm-Sinoe...).
- Box: bounds of the merged (unsimplified) polygon plus 1 km on every side, rounded outwards to 4 decimals. box_mpx_10m = box km2 / 100. credits_per_year_est = 3.3 + 9.2 * Mpx * images / 100 with images = 80 and 150. Boxes above 35 Mpx are cut in two along their longer side (EPSG:3035) until every part is at most 35 Mpx; parts are named "X (part k of n)" with site `<id>_p<k>` (7 records were cut into 19 parts).
- Geometry: simplified with 50 m tolerance in EPSG:3035, coordinates rounded to 5 decimals, made valid. The map draws the same polygons at 4 decimals with a 0.0002 deg simplification.
- Site ids: a record keeps the old site when it has the same country and an intersection-over-union of at least 0.8 with an old record (452 unchanged, 3 modified); new ids are `<country>_<slug of the name>[_p<k>]`, lowercase, unique, with a numeric suffix where needed.
- Tidal regime (simple rule by sea basin): Mediterranean, Black Sea, Azov, Baltic, Kattegat, Skagerrak (also the Norwegian Skagerrak coast south of 60 N and east of 7 E) and the Danish North Sea north of 55.6 N = micro. Macro (spring range above about 4 m): French Atlantic, Channel and North Sea coasts north of 45 N, Belgium and the Scheldt; in Great Britain the Bristol Channel and Celtic Sea coast, the eastern Irish Sea (east of 4.9 W between 52.9 and 55.2 N: Dee, Mersey, Ribble, Morecambe, Duddon, Solway), the Wash and Humber, the Thames and Essex estuaries, and the Channel east of 1.0 W or west of 2.9 W; Jersey, Guernsey and the Isle of Man; the Shannon estuary; Faxafloi and Breidafjordur in Iceland (west of 21 W, 63.8-65.7 N). Meso: all other Atlantic, North Sea, Irish, Scottish, Norwegian and Icelandic coasts (Portugal, Galicia, Cantabrian Spain, Arcachon, Wadden Sea, Ems to Elbe, Scotland, Northern Ireland, Ireland except the Shannon, Norway north and west of the Skagerrak, Iceland outside the west).

## Counts

Records: 458 before, 2894 after. Sites: 452 unchanged, 3 modified with the old site kept, 2439 new; three old sites have no matching record and were removed: de_estuary_near_emden (EMODnet piece now within 1 km of the national record de_wattenmeer_ostfriesland_polyhalin_ems, which covers it), dk_lagoon_near_flensburg_2 (EMODnet piece at the Sylt / Lister Dyb border, now next to the national records de_nordfriesisches_wattenmeer_sylt and dk_vadehavet_lister_dyb_tidevandsomraade), gr_lagoon_near_agrinio (the Lefkada lagoon, now the national record gr_limnothalassa_stenon_lefkadas from the YPEN island file).

By tidal regime (before -> after): macro 50 -> 476, meso 104 -> 1183, micro 304 -> 1235.

By category (before -> after): tidal_flat 0 -> 1233, marsh 0 -> 479, TW 171 -> 441, lagoon 159 -> 420, estuary 100 -> 178, tidal_bay 0 -> 89, saltworks 0 -> 29, ria 24 -> 24, CW 1 -> 1, bay 3 -> 0.

| Country | Before | After | national layers | EMODnet only | OSM | macro | meso | micro |
|---|---|---|---|---|---|---|---|---|
| GB | 0 | 531 | 182 | 349 | 0 | 172 | 359 | 0 |
| NO | 0 | 407 | 0 | 407 | 0 | 0 | 390 | 17 |
| SE | 104 | 265 | 1 | 264 | 0 | 0 | 0 | 265 |
| FR | 77 | 217 | 68 | 149 | 0 | 147 | 10 | 60 |
| IS | 0 | 211 | 0 | 211 | 0 | 134 | 77 | 0 |
| DK | 12 | 202 | 4 | 198 | 0 | 0 | 7 | 195 |
| IE | 0 | 194 | 127 | 67 | 0 | 8 | 186 | 0 |
| FI | 0 | 150 | 0 | 150 | 0 | 0 | 0 | 150 |
| IT | 31 | 135 | 7 | 128 | 0 | 0 | 0 | 135 |
| ES | 81 | 126 | 101 | 25 | 0 | 0 | 62 | 64 |
| GR | 40 | 108 | 32 | 76 | 0 | 0 | 0 | 108 |
| DE | 39 | 107 | 16 | 90 | 1 | 0 | 41 | 66 |
| RU | 0 | 49 | 0 | 0 | 49 | 0 | 0 | 49 |
| PT | 26 | 39 | 21 | 18 | 0 | 0 | 39 | 0 |
| UA | 0 | 38 | 0 | 0 | 38 | 0 | 0 | 38 |
| AL | 15 | 23 | 0 | 23 | 0 | 0 | 0 | 23 |
| TR | 6 | 18 | 0 | 18 | 0 | 0 | 0 | 18 |
| NL | 6 | 13 | 9 | 4 | 0 | 2 | 11 | 0 |
| HR | 1 | 11 | 0 | 11 | 0 | 0 | 0 | 11 |
| BE | 6 | 9 | 5 | 4 | 0 | 9 | 0 | 0 |
| BG | 4 | 9 | 0 | 9 | 0 | 0 | 0 | 9 |
| EE | 2 | 8 | 0 | 8 | 0 | 0 | 0 | 8 |
| RO | 3 | 6 | 0 | 6 | 0 | 0 | 0 | 6 |
| IM | 0 | 4 | 0 | 4 | 0 | 4 | 0 | 0 |
| PL | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 3 |
| SI | 0 | 3 | 0 | 3 | 0 | 0 | 0 | 3 |
| CY | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 2 |
| ME | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 2 |
| FO | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 0 |
| LT | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 1 |
| LV | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 1 |
| MT | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 1 |

Campaign size: 2850 Mpx in all boxes; 30530 to 48877 credits per year by the rule. Largest boxes: pl_zatoka_gdanska_wewnetrzna 32.5 Mpx; es_estuario_del_guadalquivir 31.7 Mpx; fr_estuaire_gironde 31.4 Mpx; nl_ems_dollard_eems_dollard 29.8 Mpx; nl_westerschelde_zeeschelde_scheldt_estuary 29.6 Mpx.

## Coverage before and after

Two measures. (1) Boxes: share of the area of every target polygon (all national pieces, OSM limans and EMODnet F, G, H, J, K, Ss/Sp and 5 pieces in the scope) inside some download box. (2) Coast: share of the Natural Earth 10 m coastline (outer rings of the land polygons, cut into 1 km pieces; lake shores left out) with a record polygon at most 5 km away. Measure 2 cannot reach 100 %: cliffs, rocky shores, fjord walls and sandy beaches have no estuary, lagoon or flat. Country of a coastline piece: nearest Natural Earth country (Crimea as UA).

**Atlantic, North Sea and Arctic**

| Country | target km2 | coast km | boxes before % | boxes after % | coast 5 km before % | coast 5 km after % |
|---|---|---|---|---|---|---|
| BE | 331.6 | 95 | 96.8 | 99.7 | 76.4 | 95.8 |
| DE | 7274.7 | 1263 | 37.2 | 99.6 | 40.5 | 99.3 |
| DK | 1443.7 | 803 | 28.1 | 99.6 | 26.1 | 76.6 |
| ES | 2073.5 | 1736 | 94.9 | 100.0 | 71.8 | 72.7 |
| FO | 0.4 | 734 | 0.0 | 100.0 | 0.0 | 1.5 |
| FR | 7100.4 | 3376 | 62.3 | 99.8 | 51.4 | 96.3 |
| GB | 11101.9 | 11905 | 0.0 | 99.9 | 0.0 | 70.1 |
| GG | 0.0 | 62 |  |  | 0.0 | 0.0 |
| GI | 0.0 | 7 |  |  | 0.0 | 0.0 |
| IE | 3589.0 | 3530 | 0.0 | 99.9 | 0.0 | 82.4 |
| IM | 4.5 | 126 | 0.0 | 100.0 | 0.0 | 49.0 |
| IS | 983.7 | 5388 | 0.0 | 99.7 | 0.0 | 49.6 |
| JE | 0.0 | 54 |  |  | 0.0 | 0.0 |
| NL | 6402.2 | 1020 | 33.7 | 100.0 | 43.1 | 84.9 |
| NO | 444.5 | 23274 | 0.0 | 99.5 | 0.0 | 21.2 |
| PT | 2677.4 | 1971 | 99.2 | 100.0 | 42.6 | 47.0 |
| SE | 33.5 | 478 | 8.3 | 83.6 | 4.8 | 80.2 |
| **all** | 43460.8 | 55819 | 33.7 | 99.8 | 9.1 | 49.4 |

**Baltic**

| Country | target km2 | coast km | boxes before % | boxes after % | coast 5 km before % | coast 5 km after % |
|---|---|---|---|---|---|---|
| AX | 0.0 | 934 |  |  | 0.0 | 76.8 |
| DE | 1040.3 | 1424 | 39.7 | 99.7 | 47.0 | 86.6 |
| DK | 516.1 | 3624 | 6.8 | 99.7 | 2.7 | 57.4 |
| EE | 19.1 | 1506 | 6.1 | 98.7 | 2.2 | 7.9 |
| FI | 296.2 | 4657 | 0.0 | 92.3 | 0.0 | 82.8 |
| LT | 924.1 | 212 | 100.0 | 100.0 | 94.1 | 94.1 |
| LV | 855.8 | 524 | 100.0 | 100.0 | 14.4 | 14.4 |
| PL | 2690.6 | 679 | 100.0 | 100.0 | 53.7 | 53.7 |
| RU | 1.3 | 4539 | 0.0 | 100.0 | 0.5 | 1.0 |
| SE | 956.6 | 7510 | 82.9 | 95.2 | 30.4 | 50.3 |
| **all** | 7300.0 | 25608 | 78.3 | 99.0 | 14.6 | 48.7 |

**Mediterranean**

| Country | target km2 | coast km | boxes before % | boxes after % | coast 5 km before % | coast 5 km after % |
|---|---|---|---|---|---|---|
| AL | 198.7 | 466 | 86.2 | 99.4 | 47.7 | 57.4 |
| BA | 0.0 | 18 |  |  | 0.0 | 0.0 |
| CY | 19.7 | 626 | 0.0 | 100.0 | 0.0 | 7.4 |
| ES | 771.3 | 2208 | 85.9 | 99.9 | 20.2 | 35.0 |
| FR | 2048.9 | 1472 | 95.7 | 100.0 | 28.0 | 40.9 |
| GR | 1709.3 | 9877 | 94.3 | 99.7 | 9.4 | 17.0 |
| HR | 12.6 | 3000 | 8.6 | 99.6 | 0.6 | 7.6 |
| IT | 2492.9 | 6170 | 75.4 | 99.9 | 11.8 | 30.0 |
| MC | 0.0 | 7 |  |  | 0.0 | 0.0 |
| ME | 15.9 | 167 | 1.7 | 100.0 | 4.8 | 21.4 |
| MT | 0.3 | 116 | 0.0 | 100.0 | 0.0 | 9.6 |
| SI | 6.4 | 27 | 0.0 | 100.0 | 0.0 | 93.4 |
| TR | 34.5 | 792 | 31.4 | 100.0 | 8.7 | 24.2 |
| **all** | 7310.4 | 24947 | 86.2 | 99.9 | 11.3 | 22.9 |

**Black Sea**

| Country | target km2 | coast km | boxes before % | boxes after % | coast 5 km before % | coast 5 km after % |
|---|---|---|---|---|---|---|
| BG | 24.3 | 338 | 24.0 | 99.8 | 17.2 | 28.1 |
| RO | 782.6 | 470 | 95.6 | 100.0 | 68.2 | 70.0 |
| RU | 1382.0 | 1468 | 0.0 | 100.0 | 0.0 | 44.3 |
| TR | 1.9 | 160 | 100.0 | 100.0 | 8.5 | 17.4 |
| UA | 5077.3 | 2904 | 0.0 | 100.0 | 0.0 | 37.5 |
| **all** | 7268.1 | 5341 | 10.4 | 100.0 | 7.4 | 41.0 |

All seas: boxes 42.0 % -> 99.7 % of 65339 km2 of target polygons; coast within 5 km 10.8 % -> 42.9 % of 111716 km of coastline.

What stays outside the boxes after the build: 38073 target pieces with less than half of their area in a box, 97.1 km2 (0.15 % of the target area). They are the pieces of clusters below the 0.25 km2 threshold: at 500 m they form 6042 groups, the largest 0.34 km2 when overlapping pieces are summed (at most 0.27 km2 dissolved). By class: intertidal marshes (H) 26.8 km2, intertidal flats (G) 61.9 km2, lagoons (J) 4.2 km2, estuarine (F) 3.0 km2, national pieces under 0.05 km2 0.8 km2. By country: SE Baltic 45.8 km2 (8382 pieces), FI Baltic 22.8 km2 (28295 pieces), SE Atl. 5.4 km2 (570 pieces), GB Atl. 5.2 km2 (44 pieces), DE Baltic 3.0 km2 (122 pieces), FR Atl. 2.8 km2 (458 pieces), GR Med. 2.6 km2 (38 pieces), IE Atl. 2.5 km2 (91 pieces), NO Atl. 1.9 km2 (10 pieces), DK Baltic 1.6 km2 (13 pieces). The map shows them in red (layer "Cobertura").

## Checklist of known systems

A name counts as present when its point (approximate, inside the water body) lies within 3 km of a record polygon: "estaba" = in the old list, "añadido" = only in the new list, "falta" = in neither. Twelve points were moved after checking them against the source polygons (Humber, Narta, Kotychi, Kiliya bays, Pag, Lonsfjordur, Markarfljot, Skjalfandafljot, Hvammsfjordur, Heradsfloi, Tana, Danube delta). Belgium has only five tidal systems, so its list is shorter than 15.

| Sea | Country | names | estaba | añadido | falta |
|---|---|---|---|---|---|
| Atlantic | ES | 18 | 18 | 0 | 0 |
| Atlantic | PT | 15 | 15 | 0 | 0 |
| Atlantic | FR | 20 | 17 | 3 | 0 |
| Atlantic | BE | 5 | 4 | 0 | 1 |
| Atlantic | NL | 15 | 6 | 6 | 3 |
| Atlantic | DE | 10 | 5 | 5 | 0 |
| Baltic | DE | 6 | 2 | 2 | 2 |
| Atlantic | DK | 9 | 3 | 6 | 0 |
| Baltic | DK | 8 | 0 | 6 | 2 |
| Atlantic | NO | 18 | 0 | 11 | 7 |
| Atlantic | IS | 17 | 0 | 16 | 1 |
| Atlantic | GB | 51 | 0 | 51 | 0 |
| Atlantic | IE | 21 | 0 | 21 | 0 |
| Mediterranean | ES | 15 | 10 | 4 | 1 |
| Mediterranean | FR | 11 | 8 | 3 | 0 |
| Mediterranean | IT | 21 | 12 | 8 | 1 |
| Mediterranean | SI | 3 | 0 | 3 | 0 |
| Mediterranean | HR | 6 | 1 | 4 | 1 |
| Mediterranean | BA | 1 | 0 | 0 | 1 |
| Mediterranean | ME | 3 | 1 | 2 | 0 |
| Mediterranean | AL | 6 | 6 | 0 | 0 |
| Mediterranean | GR | 15 | 13 | 1 | 1 |
| Mediterranean | TR | 3 | 1 | 1 | 1 |
| Mediterranean | CY | 2 | 0 | 2 | 0 |
| Mediterranean | MT | 2 | 0 | 1 | 1 |
| Black Sea | BG | 9 | 3 | 3 | 3 |
| Black Sea | RO | 6 | 2 | 1 | 3 |
| Black Sea | UA | 13 | 0 | 10 | 3 |
| Black Sea | RU | 5 | 0 | 5 | 0 |

Missing names and why (and one partial):

- BE Durme (falta): not among the Flemish transitional water bodies; no EMODnet piece.
- NL Grevelingen (falta): closed, non-tidal salt lake since 1971 (Delta Works); not among the selected Rijkswaterstaat bodies, no EMODnet piece.
- NL Veerse Meer (falta): closed, non-tidal lake since 1961 (Delta Works).
- NL Hollandsch Diep (falta): fresh, almost non-tidal since the Haringvliet dam (1970); no source polygon.
- DE Schlei (falta): non-tidal Baltic inlet, a whole WFD coastal water body (left out, like fjords); EMODnet only has small fragments.
- DE Greifswalder Bodden (falta): non-tidal Baltic bay (510 km2), a whole WFD coastal water body; no EMODnet flat or lagoon piece.
- DK Mariager Fjord (falta): non-tidal fjord, a whole coastal water body (fjord rule); no EMODnet piece.
- DK Isefjord (falta): non-tidal fjord, a whole coastal water body (fjord rule); EMODnet only small marsh pieces 8 km away.
- NO Drammenselva estuary (falta): no EMODnet piece within 10 km; Vann-nett has no transitional layer.
- NO Numedalslagen estuary (Larvik) (falta): no EMODnet piece at the mouth (nearest record: flats near Tonsberg, 5 km).
- NO Skienselva estuary (falta): no EMODnet piece within 10 km; Vann-nett has no transitional layer.
- NO Otra estuary (Kristiansand) (falta): no EMODnet piece within 10 km; Vann-nett has no transitional layer.
- NO Vefsna estuary (falta): no EMODnet piece at the mouth (nearest record 9.5 km away).
- NO Alta river estuary (falta): nearest record (Tidal flats near Alta, 8.3 km2) lies 3.5 km from the point used; it may be the delta.
- NO Pasvik estuary (Bokfjorden) (falta): nearest record (flats near Kirkenes) lies 4 km from the point used.
- IS Kudafljot (falta): no EMODnet piece within 10 km; no open Icelandic layer.
- ES Albuferas de Adra (falta): not among the MITECO transitional or selected coastal bodies; no EMODnet piece.
- IT Mar Piccolo di Taranto (falta): a marine coastal water body; only a 0.4 km2 marsh piece on its shore is in EMODnet (3.8 km).
- HR Pantan (Trogir) (falta): too small for EMODnet; no open Croatian WFD layer.
- BA Neum bay (falta): Bosnia and Herzegovina has no estuary, lagoon or flat in any source (20 km of rocky coast).
- GR Kalloni (Lesvos) (falta): the Gulf of Kalloni is a marine bay; nearest record (saltworks on Lesvos) 6 km away.
- TR Kucukcekmece lagoon (falta): no EMODnet piece; no open Turkish WFD layer.
- MT Ghadira (falta): pool of about 0.06 km2, not in EMODnet.
- BG Varna lake (falta): no EMODnet piece; no open Bulgarian WFD layer found.
- BG Kamchia mouth (falta): no EMODnet piece; no open Bulgarian WFD layer found.
- BG Ropotamo mouth (falta): no EMODnet piece at the mouth; nearest record (Arkutino lagoon) 3.3 km.
- RO Danube delta (Chilia branch) (añadido): only partly: EMODnet marsh pieces on the Chilia branch and the Ukrainian Kiliya bays (OSM); the fresh delta interior has no EMODnet coastal class and no open Romanian WFD layer was found.
- RO Siutghiol (falta): former lagoon, now a fresh lake; no EMODnet piece.
- RO Tasaul (falta): former lagoon, now a fresh lake; no EMODnet piece.
- RO Techirghiol (falta): coastal salt lake; no EMODnet piece.
- UA Sasyk (Kunduk) (falta): former liman dammed into a fresh reservoir; neither tagged water=lagoon nor named liman in OSM, so the OSM rule leaves it out.
- UA Yahorlyk bay (falta): open marine bay (OSM natural=bay, named zatoka): the OSM rule keeps only lagoons and limans.
- UA Tendra bay (falta): open marine bay (OSM natural=bay, named zatoka): the OSM rule keeps only lagoons and limans.

<details><summary>Full checklist (334 names)</summary>

| Country | Name | Status | Record |
|---|---|---|---|
| ES | Ria de Vigo | estaba | es_ria_de_vigo (Ria de Vigo) |
| ES | Ria de Pontevedra | estaba | es_ria_de_pontevedra (Ria de Pontevedra) |
| ES | Ria de Arousa | estaba | es_ria_de_arousa (Ria de Arousa) |
| ES | Ria de Muros e Noia | estaba | es_ria_de_muros_e_noia (Ria de Muros e Noia) |
| ES | Ria de Betanzos | estaba | es_ria_de_betanzos_e_ares (Ria de Betanzos e Ares) |
| ES | Ria de Ferrol | estaba | es_ria_de_ferrol (Ria de Ferrol) |
| ES | Ria de Ortigueira | estaba | es_ria_de_ortigueira (Ria de Ortigueira) |
| ES | Ria del Eo | estaba | es_ria_de_ribadeo_eo (Ria de Ribadeo (Eo)) |
| ES | Ria de Villaviciosa | estaba | es_ria_de_villaviciosa (Ria de Villaviciosa) |
| ES | Bahia de Santander | estaba | es_bahia_de_santander (Bahia de Santander) |
| ES | Marismas de Santona | estaba | es_marismas_de_santona (Marismas de Santoña) |
| ES | Urdaibai (Mundaka) | estaba | es_ria_de_mundaka_urdaibai_oka (Ria de Mundaka / Urdaibai (Oka)) |
| ES | Ria de Bilbao (Nervion) | estaba | es_ria_del_nervion_bilbao (Ria del Nervion (Bilbao)) |
| ES | Txingudi (Bidasoa) | estaba | es_bidasoa (Bidasoa) |
| ES | Guadalquivir | estaba | es_estuario_del_guadalquivir (Estuario del Guadalquivir) |
| ES | Ria de Huelva (Odiel-Tinto) | estaba | es_ria_de_huelva_odiel_tinto (Ria de Huelva (Odiel - Tinto)) |
| ES | Bahia de Cadiz | estaba | es_bahia_de_cadiz (Bahia de Cadiz) |
| ES | Guadiana | estaba | es_estuario_del_guadiana (Estuario del Guadiana) |
| PT | Minho | estaba | pt_estuario_del_mino_minho (Estuario del Mino / Minho) |
| PT | Lima | estaba | pt_estuario_do_lima (Estuario do Lima) |
| PT | Cavado | estaba | pt_estuario_do_cavado (Estuario do Cavado) |
| PT | Douro | estaba | pt_estuario_do_douro (Estuario do Douro) |
| PT | Ria de Aveiro | estaba | pt_ria_de_aveiro (Ria de Aveiro) |
| PT | Mondego | estaba | pt_estuario_do_mondego (Estuario do Mondego) |
| PT | Lagoa de Obidos | estaba | pt_lagoa_obidos (Lagoa Óbidos) |
| PT | Tejo | estaba | pt_estuario_do_tejo (Estuario do Tejo) |
| PT | Sado | estaba | pt_estuario_do_sado (Estuario do Sado) |
| PT | Lagoa de Albufeira | estaba | pt_lagoa_albufeira (Lagoa Albufeira) |
| PT | Lagoa de Santo Andre | estaba | pt_lagoa_santo_andre (Lagoa Santo André) |
| PT | Mira | estaba | pt_estuario_do_mira (Estuario do Mira) |
| PT | Ria de Alvor | estaba | pt_ria_alvor (Ria Alvor) |
| PT | Arade | estaba | pt_estuario_do_arade (Estuario do Arade) |
| PT | Ria Formosa | estaba | pt_ria_formosa (Ria Formosa) |
| FR | Gironde | estaba | fr_estuaire_gironde (Estuaire Gironde (part 3 of 3)) |
| FR | Loire | estaba | fr_la_loire (La Loire) |
| FR | Seine | estaba | fr_estuaire_seine (Estuaire seine) |
| FR | Bassin d Arcachon | estaba | fr_bassin_d_arcachon (Bassin d Arcachon) |
| FR | Baie du Mont-Saint-Michel | estaba | fr_baie_du_mont_saint_michel (Baie du Mont-Saint-Michel) |
| FR | Golfe du Morbihan | estaba | fr_golfe_du_morbihan (Golfe du Morbihan) |
| FR | Rade de Brest | estaba | fr_rade_de_brest (Rade de Brest) |
| FR | Baie de Somme | estaba | fr_somme (Somme) |
| FR | Baie des Veys | estaba | fr_baie_des_veys_fond_de_baie_estuarien_et_chenaux (Baie des Veys : fond de baie estuarien et chenaux d'Isigny et de Carentan) |
| FR | Baie de Saint-Brieuc | añadido | fr_fond_de_la_baie_de_saint_brieuc (Fond de la baie de Saint-Brieuc) |
| FR | Bassin de Marennes-Oleron | añadido | fr_pertuis_charentais_bassin_de_marennes_oleron (Pertuis Charentais / Bassin de Marennes-Oleron) |
| FR | Baie de l Aiguillon | estaba | fr_la_sevre_niortaise (La Sèvre Niortaise) |
| FR | Baie de Bourgneuf | añadido | fr_baie_de_bourgneuf (Baie de Bourgneuf) |
| FR | Rance | estaba | fr_bassin_maritime_de_la_rance (Bassin maritime de la Rance) |
| FR | Vilaine | estaba | fr_la_vilaine (La Vilaine) |
| FR | Adour | estaba | fr_estuaire_adour (Estuaire Adour) |
| FR | Charente | estaba | fr_estuaire_charente (Estuaire Charente) |
| FR | Baie de Morlaix | estaba | fr_riviere_de_morlaix (Rivière de Morlaix) |
| FR | Canche | estaba | fr_estuary_near_calais (Estuary near Calais) |
| FR | Authie | estaba | fr_estuary_near_dieppe (Estuary near Dieppe) |
| BE | Zeeschelde | estaba | nl_westerschelde_zeeschelde_scheldt_estuary (Westerschelde / Zeeschelde (Scheldt estuary)) |
| BE | IJzer mouth | estaba | be_havengeul_ijzer (Havengeul Ijzer) |
| BE | Zwin | estaba | be_zwin (Zwin) |
| BE | Durme | falta |  |
| BE | Rupel | estaba | nl_westerschelde_zeeschelde_scheldt_estuary (Westerschelde / Zeeschelde (Scheldt estuary)) |
| NL | Westerschelde | estaba | nl_westerschelde_zeeschelde_scheldt_estuary (Westerschelde / Zeeschelde (Scheldt estuary)) |
| NL | Oosterschelde | estaba | nl_oosterschelde (Oosterschelde) |
| NL | Grevelingen | falta |  |
| NL | Veerse Meer | falta |  |
| NL | Haringvliet | estaba | nl_haringvliet_west (Haringvliet-west) |
| NL | Hollandsch Diep | falta |  |
| NL | Nieuwe Waterweg | estaba | nl_nieuwe_waterweg (Nieuwe Waterweg) |
| NL | Waddenzee: Marsdiep basin | añadido | nl_waddenzee_p1 (Waddenzee (part 1 of 3)) |
| NL | Waddenzee: Balgzand | añadido | nl_waddenzee_p1 (Waddenzee (part 1 of 3)) |
| NL | Waddenzee: Vlie basin | añadido | nl_waddenzee_p2 (Waddenzee (part 2 of 3)) |
| NL | Waddenzee: Ameland basin | añadido | nl_waddenzee_p3 (Waddenzee (part 3 of 3)) |
| NL | Waddenzee: Friesche Zeegat | añadido | nl_waddenzee_p3 (Waddenzee (part 3 of 3)) |
| NL | Waddenzee: Groninger wad | añadido | nl_waddenzee_p3 (Waddenzee (part 3 of 3)) |
| NL | Eems-Dollard | estaba | nl_ems_dollard_eems_dollard (Ems / Dollard (Eems-Dollard)) |
| NL | Dollard | estaba | nl_ems_dollard_eems_dollard (Ems / Dollard (Eems-Dollard)) |
| DE | Elbe | estaba | de_elbe_estuary_p1 (Elbe estuary (part 1 of 2)) |
| DE | Weser | estaba | de_weser_estuary (Weser estuary) |
| DE | Ems | estaba | nl_ems_dollard_eems_dollard (Ems / Dollard (Eems-Dollard)) |
| DE | Jadebusen | estaba | de_jadebusen (Jadebusen) |
| DE | Eider | estaba | de_wattenmeer_eider_tuemlauer_bucht (Wattenmeer Eider - Tuemlauer Bucht) |
| DE | Leybucht | añadido | de_wattenmeer_ostfriesland_polyhalin_ems (Wattenmeer Ostfriesland, polyhalin (Ems)) |
| DE | Meldorfer Bucht | añadido | de_wattenmeer_meldorfer_bucht_dithmarschen (Wattenmeer Meldorfer Bucht (Dithmarschen)) |
| DE | Wattenmeer Nordfriesland (Hever) | añadido | de_nordfriesisches_wattenmeer_hever (Nordfriesisches Wattenmeer: Hever) |
| DE | Sylt-Romo Wattenmeer | añadido | de_nordfriesisches_wattenmeer_sylt (Nordfriesisches Wattenmeer: Sylt) |
| DE | Ostfriesisches Wattenmeer | añadido | de_wattenmeer_ostfriesland_euhalin_ems (Wattenmeer Ostfriesland, euhalin (Ems)) |
| DE | Schlei | falta |  |
| DE | Warnow | estaba | de_estuary_near_rostock (Estuary near Rostock) |
| DE | Darss-Zingster Boddenkette | estaba | de_estuary_near_stralsund (Estuary near Stralsund) |
| DE | Greifswalder Bodden | falta |  |
| DE | Peenestrom / Achterwasser | añadido | de_estuary_near_szczecin (Estuary near Szczecin) |
| DE | Stettiner Haff | añadido | de_estuary_near_szczecin (Estuary near Szczecin) |
| DK | Vadehavet: Gradyb | añadido | dk_vadehavet_gradyb_tidevandsomraade (Vadehavet: Grådyb tidevandsomraade) |
| DK | Vadehavet: Knudedyb | añadido | dk_vadehavet_knudedyb_tidevandsomraade (Vadehavet: Knudedyb tidevandsomraade) |
| DK | Vadehavet: Juvre Dyb | añadido | dk_vadehavet_juvre_dyb_tidevandsomraade (Vadehavet: Juvre Dyb tidevandsomraade) |
| DK | Vadehavet: Lister Dyb | añadido | dk_vadehavet_lister_dyb_tidevandsomraade (Vadehavet: Lister Dyb tidevandsomraade) |
| DK | Ho Bugt (Varde A) | añadido | dk_vadehavet_gradyb_tidevandsomraade (Vadehavet: Grådyb tidevandsomraade) |
| DK | Ringkobing Fjord | estaba | dk_ringkobing_fjord (Ringkobing Fjord) |
| DK | Skjern A delta | estaba | dk_ringkobing_fjord (Ringkobing Fjord) |
| DK | Nissum Fjord | estaba | dk_nissum_fjord (Nissum Fjord) |
| DK | Limfjorden | añadido | dk_marshes_near_viborg_4 (Marshes near Viborg) |
| DK | Mariager Fjord | falta |  |
| DK | Randers Fjord | añadido | dk_marshes_near_arhus (Marshes near Århus) |
| DK | Roskilde Fjord | añadido | dk_marshes_near_roskilde_6 (Marshes near Roskilde) |
| DK | Isefjord | falta |  |
| DK | Odense Fjord | añadido | dk_lagoon_near_odense (Lagoon near Odense) |
| DK | Horsens Fjord | añadido | dk_marshes_near_vejle_4 (Marshes near Vejle) |
| DK | Praesto Fjord | añadido | dk_marshes_near_sor_5 (Marshes near Sorø) |
| DK | Karrebaek Fjord | añadido | dk_lagoon_near_sor (Lagoon near Sorø) |
| NO | Glomma estuary (Fredrikstad) | añadido | no_tidal_flats_at_the_vorma_mouth_3 (Tidal flats at the Vorma mouth) |
| NO | Kurefjorden | añadido | no_tidal_flats_near_moss_4 (Tidal flats near Moss) |
| NO | Ilene (Tonsberg) | añadido | no_tidal_flats_near_tnsberg_3 (Tidal flats near Tønsberg) |
| NO | Drammenselva estuary | falta |  |
| NO | Numedalslagen estuary (Larvik) | falta |  |
| NO | Skienselva estuary | falta |  |
| NO | Otra estuary (Kristiansand) | falta |  |
| NO | Grandefjaera (Orland) | añadido | no_tidal_flats_near_trondheim_6 (Tidal flats near Trondheim) |
| NO | Gaulosen (Gaula) | añadido | no_tidal_flats_near_trondheim_7 (Tidal flats near Trondheim) |
| NO | Orkla delta | añadido | no_tidal_flats_near_trondheim_27 (Tidal flats near Trondheim) |
| NO | Stjordalselva estuary | añadido | no_tidal_flats_near_trondheim_2 (Tidal flats near Trondheim) |
| NO | Tautra flats | añadido | no_tidal_flats_near_trondheim_10 (Tidal flats near Trondheim) |
| NO | Namsen estuary | añadido | no_estuary_near_namsos (Estuary near Namsos) |
| NO | Vefsna estuary | falta |  |
| NO | Malselva estuary | añadido | no_tidal_flats_at_the_barduelva_mouth (Tidal flats at the Barduelva mouth) |
| NO | Alta river estuary | falta |  |
| NO | Tana estuary (Tanamunningen) | añadido | no_tidal_flats_near_vads (Tidal flats near Vadsø) |
| NO | Pasvik estuary (Bokfjorden) | falta |  |
| IS | Olfusa estuary | añadido | is_estuary_near_selfoss (Estuary near Selfoss) |
| IS | Thjorsa estuary | añadido | is_estuary_near_selfoss_2 (Estuary near Selfoss) |
| IS | Markarfljot | añadido | is_estuary_near_selfoss_5 (Estuary near Selfoss) |
| IS | Kudafljot | falta |  |
| IS | Hornafjordur | añadido | is_estuary_near_hofn (Estuary near Höfn) |
| IS | Lonsfjordur | añadido | is_lagoon_near_hofn_3 (Lagoon near Höfn) |
| IS | Alftafjordur (east) | añadido | is_tidal_flats_near_hofn (Tidal flats near Höfn) |
| IS | Heradsfloi (Lagarfljot mouth) | añadido | is_estuary_near_egilsstair (Estuary near Egilsstaðir) |
| IS | Eyjafjardara delta | añadido | is_estuary_near_akureyri_2 (Estuary near Akureyri) |
| IS | Skjalfandafljot | añadido | is_estuary_near_akureyri_3 (Estuary near Akureyri) |
| IS | Leirvogur | añadido | is_tidal_flats_near_reykjavik_3 (Tidal flats near Reykjavík) |
| IS | Grafarvogur | añadido | is_tidal_flats_near_reykjavik_12 (Tidal flats near Reykjavík) |
| IS | Skerjafjordur / Alftanes | añadido | is_lagoon_near_reykjavik_2 (Lagoon near Reykjavík) |
| IS | Borgarfjordur (Hvita) | añadido | is_tidal_flats_near_borgarnes (Tidal flats near Borgarnes) |
| IS | Longufjorur | añadido | is_estuary_near_borgarnes_4 (Estuary near Borgarnes) |
| IS | Hvammsfjordur (head, Budardalur) | añadido | is_tidal_flats_near_borgarnes_34 (Tidal flats near Borgarnes) |
| IS | Gilsfjordur | añadido | is_tidal_flats_near_borgarnes_8 (Tidal flats near Borgarnes) |
| GB | Thames | añadido | gb_thames_estuary_p2 (Thames estuary (part 2 of 2)) |
| GB | Medway | añadido | gb_thames_estuary_p2 (Thames estuary (part 2 of 2)) |
| GB | Swale | añadido | gb_thames_estuary_p2 (Thames estuary (part 2 of 2)) |
| GB | Blackwater | añadido | gb_blackwater (Blackwater) |
| GB | Colne | añadido | gb_blackwater (Blackwater) |
| GB | Hamford Water | añadido | gb_hamford_water (Hamford Water) |
| GB | Stour / Orwell | añadido | gb_stour_essex_estuary (Stour (Essex) estuary) |
| GB | The Wash | añadido | gb_the_wash (The Wash) |
| GB | Humber | añadido | gb_humber_estuary (Humber estuary) |
| GB | Tees | añadido | gb_tees_estuary (Tees estuary) |
| GB | Tyne | añadido | gb_tyne_estuary (Tyne estuary) |
| GB | Lindisfarne | añadido | gb_holy_island_budle_bay_lindisfarne (Holy Island & Budle Bay (Lindisfarne)) |
| GB | Tweed | añadido | gb_tweed_estuary (Tweed estuary) |
| GB | Firth of Forth | añadido | gb_tidal_flats_near_edinburgh_8 (Tidal flats near Edinburgh) |
| GB | Eden estuary (Fife) | añadido | gb_eden_estuary (Eden Estuary) |
| GB | Firth of Tay | añadido | gb_tay_estuary (Tay Estuary) |
| GB | Montrose Basin | añadido | gb_montrose_basin (Montrose Basin) |
| GB | Ythan | añadido | gb_ythan_estuary (Ythan Estuary) |
| GB | Findhorn Bay | añadido | gb_tidal_flats_near_inverness_2 (Tidal flats near Inverness) |
| GB | Beauly Firth | añadido | gb_moray_firth (Moray Firth) |
| GB | Cromarty Firth | añadido | gb_cromarty_firth (Cromarty Firth) |
| GB | Dornoch Firth | añadido | gb_dornoch_firth (Dornoch Firth) |
| GB | Loch Fleet | añadido | gb_loch_fleet (Loch Fleet) |
| GB | Kyle of Tongue | añadido | gb_kyle_of_tongue (Kyle of Tongue) |
| GB | Clyde | añadido | gb_clyde_estuary (Clyde Estuary -) |
| GB | Wigtown Bay | añadido | gb_bladnoch_and_cree_estuary_outer (Bladnoch and Cree Estuary (Outer)) |
| GB | Solway Firth | añadido | gb_solway_estuary (Solway Estuary) |
| GB | Duddon | añadido | gb_duddon_sands (Duddon Sands) |
| GB | Morecambe Bay | añadido | gb_morecambe_bay (Morecambe Bay) |
| GB | Ribble | añadido | gb_ribble_estuary (Ribble estuary) |
| GB | Mersey | añadido | gb_mersey_estuary (Mersey estuary) |
| GB | Dee | añadido | gb_dee_n_wales_estuary (Dee (N. Wales) estuary) |
| GB | Conwy | añadido | gb_conwy_estuary (Conwy estuary) |
| GB | Menai Strait | añadido | gb_menai_strait (Menai Strait) |
| GB | Dyfi | añadido | gb_dyfi_leri_estuary (Dyfi & Leri estuary) |
| GB | Milford Haven | añadido | gb_estuary_near_swansea (Estuary near Swansea) |
| GB | Burry Inlet | añadido | gb_burry_inlet_loughor_estuary (Burry Inlet (Loughor estuary)) |
| GB | Severn | añadido | gb_severn_estuary_p2 (Severn estuary (part 2 of 3)) |
| GB | Taw-Torridge | añadido | gb_taw_torridge_estuary (Taw / Torridge estuary) |
| GB | Fal | añadido | gb_carrick_roads (Carrick Roads) |
| GB | Tamar | añadido | gb_plymouth_tamar_estuary (Plymouth Tamar estuary) |
| GB | Exe | añadido | gb_exe_estuary (Exe estuary) |
| GB | Poole Harbour | añadido | gb_poole_harbour (Poole Harbour) |
| GB | Southampton Water | añadido | gb_southampton_water (Southampton Water) |
| GB | Portsmouth Harbour | añadido | gb_chichester_harbour (Chichester Harbour) |
| GB | Langstone Harbour | añadido | gb_chichester_harbour (Chichester Harbour) |
| GB | Chichester Harbour | añadido | gb_chichester_harbour (Chichester Harbour) |
| GB | Strangford Lough | añadido | gb_strangford_lough (Strangford Lough) |
| GB | Belfast Lough | añadido | gb_belfast_lough_inner (Belfast Lough Inner) |
| GB | Carlingford Lough | añadido | gb_carlingford_lough (Carlingford Lough) |
| GB | Lough Foyle | añadido | gb_lough_foyle (Lough Foyle) |
| IE | Shannon estuary | añadido | ie_shannon_estuary (Shannon Estuary) |
| IE | Fergus estuary | añadido | ie_shannon_estuary (Shannon Estuary) |
| IE | Cork Harbour | añadido | ie_cork_harbour (Cork Harbour) |
| IE | Waterford Harbour | añadido | ie_barrow_suir_nore_estuary (Barrow Suir Nore Estuary) |
| IE | Bannow Bay | añadido | ie_bannow_bay (Bannow Bay) |
| IE | Wexford Harbour | añadido | ie_wexford_harbour (Wexford Harbour) |
| IE | Dublin Bay (Liffey) | añadido | ie_dublin_bay (Dublin Bay) |
| IE | Malahide estuary | añadido | ie_broadmeadow_water (Broadmeadow Water) |
| IE | Rogerstown estuary | añadido | ie_rogerstown_estuary (Rogerstown Estuary) |
| IE | Boyne estuary | añadido | ie_boyne_estuary (Boyne Estuary) |
| IE | Dundalk Bay | añadido | ie_dundalk_bay (Dundalk Bay) |
| IE | Dungarvan Harbour | añadido | ie_dungarvan_harbour (Dungarvan Harbour) |
| IE | Youghal (Blackwater) | añadido | ie_blackwater_m_estuary_youghal_harbour (Blackwater M Estuary / Youghal Harbour) |
| IE | Castlemaine Harbour | añadido | ie_castlemaine_harbour (Castlemaine Harbour) |
| IE | Tralee Bay | añadido | ie_lee_k_estuary (Lee K Estuary) |
| IE | Inner Galway Bay (Corrib) | añadido | ie_corrib_estuary (Corrib Estuary) |
| IE | Clew Bay | añadido | ie_inner_clew_bay (Inner Clew Bay) |
| IE | Killala Bay (Moy) | añadido | ie_moy_estuary (Moy Estuary) |
| IE | Ballysadare Bay | añadido | ie_ballysadare_estuary (Ballysadare Estuary) |
| IE | Sligo Harbour | añadido | ie_garavoge_estuary (Garavoge Estuary) |
| IE | Lough Swilly | añadido | ie_swilly_estuary (Swilly Estuary) |
| ES | Delta del Ebro | estaba | es_delta_del_ebro (Delta del Ebro) |
| ES | Albufera de Valencia | estaba | es_lagoon_near_valencia (Lagoon near Valencia) |
| ES | Mar Menor | estaba | es_mar_menor (Mar Menor) |
| ES | Salinas de Santa Pola | estaba | es_salinas_de_santa_pola (Salinas de Santa Pola) |
| ES | Salinas de Torrevieja | estaba | es_lagunas_de_la_mata_torrevieja (Lagunas de La Mata-Torrevieja) |
| ES | Aiguamolls de l Emporda | estaba | es_aiguamolls_de_l_emporda (Aiguamolls de l Emporda) |
| ES | Delta del Llobregat | estaba | es_delta_del_llobregat (Delta del Llobregat) |
| ES | S Albufera de Mallorca | añadido | es_albufera_de_mallorca (Albufera de Mallorca) |
| ES | S Albufera des Grau (Menorca) | añadido | es_albufera_des_grau (Albufera des Grau) |
| ES | Ses Salines d Eivissa | añadido | es_ses_salines_d_eivissa (Ses Salines d'Eivissa) |
| ES | Ses Salines de Formentera | añadido | es_estany_pudent (Estany Pudent) |
| ES | Salinas de Cabo de Gata | estaba | es_albufera_del_cabo_de_gata (Albufera del Cabo de Gata) |
| ES | Albuferas de Adra | falta |  |
| ES | Guadalhorce mouth | estaba | es_desembocadura_del_guadalhorce (Desembocadura del Guadalhorce) |
| ES | Guadiaro mouth | estaba | es_estuario_del_guadiaro (Estuario del Guadiaro) |
| FR | Etang de Thau | estaba | fr_etang_de_thau (Etang de Thau) |
| FR | Etang de Berre | estaba | fr_etang_de_berre_grand_etang (Etang de Berre Grand Etang) |
| FR | Camargue (Vaccares) | estaba | fr_delta_du_rhone_camargue (Delta du Rhone / Camargue) |
| FR | Etang de Leucate | estaba | fr_salses_leucate (Salses-Leucate) |
| FR | Bages-Sigean | estaba | fr_etangs_du_narbonnais (Etangs du Narbonnais) |
| FR | Etang de Canet | estaba | fr_canet (Canet) |
| FR | Etang de l Or | estaba | fr_etang_de_l_or (Etang de l'Or) |
| FR | Etangs palavasiens | estaba | fr_etang_de_l_or (Etang de l'Or) |
| FR | Etang de Biguglia | añadido | fr_etang_de_biguglia (Etang de Biguglia) |
| FR | Etang de Diana | añadido | fr_etang_de_diana (Etang de Diana) |
| FR | Etang d Urbino | añadido | fr_etang_d_urbino (Etang d'Urbino) |
| IT | Laguna di Venezia | estaba | it_laguna_di_venezia (Laguna di Venezia) |
| IT | Laguna di Marano e Grado | estaba | it_ciuciai_de_sora_ficariol_s_piero_interno (Ciuciai De Sora - Ficariol S.Piero Interno) |
| IT | Sacca di Goro | estaba | it_sacca_di_goro (Sacca Di Goro) |
| IT | Sacca di Scardovari | estaba | it_lagoon_near_ravenna (Lagoon near Ravenna) |
| IT | Valli di Comacchio | estaba | it_valli_di_comacchio (Valli Di Comacchio) |
| IT | Laguna di Orbetello | estaba | it_laguna_di_orbetello (Laguna di Orbetello) |
| IT | Lago di Burano | estaba | it_lagoon_near_civitavecchia (Lago di Burano) |
| IT | Diaccia Botrona | añadido | it_marshes_near_siena (Marshes near Siena) |
| IT | Lago di Fogliano / Caprolace | estaba | it_lagoon_near_rome (Lago di Fogliano) |
| IT | Lago di Sabaudia | estaba | it_lagoon_near_rome_2 (Lago di Sabaudia (Paola)) |
| IT | Lago di Lesina | estaba | it_lago_di_lesina (Lago di Lesina) |
| IT | Lago di Varano | estaba | it_lago_di_varano (Lago di Varano) |
| IT | Saline di Margherita di Savoia | estaba | it_lagoon_near_barletta (Saline di Margherita di Savoia) |
| IT | Mar Piccolo di Taranto | falta |  |
| IT | Stagno di Cabras | añadido | it_stagno_di_cabras (Stagno di Cabras) |
| IT | Stagno di Santa Giusta | añadido | it_stagno_di_santa_giusta (Stagno di Santa Giusta) |
| IT | Stagno di Cagliari (Santa Gilla) | añadido | it_stagno_di_santa_gilla_cagliari (Stagno di Santa Gilla (Cagliari)) |
| IT | Stagno di San Teodoro | añadido | it_marshes_near_olbia_2 (Marshes near Olbia) |
| IT | Stagnone di Marsala | añadido | it_stagnone_di_marsala (Stagnone di Marsala) |
| IT | Saline di Trapani | añadido | it_saline_di_trapani (Saline di Trapani) |
| IT | Vendicari | añadido | it_pantani_di_vendicari (Pantani di Vendicari) |
| SI | Secovlje salinas | añadido | si_secoveljske_soline (Secoveljske soline) |
| SI | Skocjanski zatok | añadido | si_skocjanski_zatok (Skocjanski zatok) |
| SI | Strunjan | añadido | si_saltworks_near_trieste (Saltworks near Trieste) |
| HR | Neretva delta | añadido | hr_marshes_near_mostar_3 (Marshes near Mostar) |
| HR | Pantan (Trogir) | falta |  |
| HR | Ston salinas | añadido | hr_solana_ston (Solana Ston) |
| HR | Nin lagoon and salinas | añadido | hr_ninska_laguna (Ninska laguna) |
| HR | Pag salinas | añadido | hr_saltworks_near_zadar (Saltworks near Zadar) |
| HR | Mirna estuary | estaba | hr_lagoon_near_trieste (Lagoon near Trieste) |
| BA | Neum bay | falta |  |
| ME | Bojana delta | estaba | al_bojana_estuary (Delta Bojane) |
| ME | Ulcinj salina | añadido | me_ulcinjska_solana (Ulcinjska solana) |
| ME | Tivat Solila | añadido | me_marshes_near_podgorica (Marshes near Podgorica) |
| AL | Karavasta | estaba | al_lagoon_near_lushnje (Laguna e Karavastase) |
| AL | Narta | estaba | al_lagoon_near_vlore (Laguna e Nartes) |
| AL | Butrint | estaba | al_lagoon_near_sarande (Liqeni i Butrintit) |
| AL | Patok | estaba | al_lagoon_near_lezhe (Laguna e Patokut) |
| AL | Kune-Vain | estaba | al_lagoon_at_the_drin_mouth (Laguna e Kune-Vainit) |
| AL | Viluni | estaba | al_bojana_estuary (Delta Bojane) |
| GR | Messolonghi-Aitoliko | estaba | gr_limnothalassa_mesolongiou_kentriki_kleisova (Limnothalassa Mesolongiou (Kentriki, Kleisova)) |
| GR | Amvrakikos (Logarou, Tsoukalio) | estaba | gr_ekvoles_lourou_limnothalasses_rodia_tsoukalio_lo (Ekvoles Lourou - Limnothalasses Rodia, Tsoukalio, Logarou) |
| GR | Kotychi | estaba | gr_kotichi_lagoon (Kotichi Lagoon) |
| GR | Prokopos / Strofylia | estaba | gr_prokopos_lagoon (Prokopos Lagoon) |
| GR | Gialova | estaba | gr_yalova_lagoon (Yalova Lagoon) |
| GR | Spercheios delta | estaba | gr_delta_spercheiou (Delta Spercheiou) |
| GR | Axios delta | estaba | gr_axios_delta_system (Axios Delta System) |
| GR | Aliakmonas delta | estaba | gr_axios_delta_system (Axios Delta System) |
| GR | Alyki Kitrou | estaba | gr_kitrou_coastal_lagoon (Kitrou Coastal Lagoon) |
| GR | Nestos delta | estaba | gr_nestos_river_delta (Nestos River Delta) |
| GR | Vistonida / Porto Lagos | estaba | gr_rodopi_porto_lagos_lag (Rodopi - Porto Lagos Lag.) |
| GR | Evros delta | estaba | gr_evros_river_delta (Evros River Delta) |
| GR | Kalloni (Lesvos) | falta |  |
| GR | Lefkada lagoon | estaba | gr_limnothalassa_stenon_lefkadas (Limnothalassa Stenon (Lefkadas)) |
| GR | Korission (Corfu) | añadido | gr_limnothalassa_korission_kerkyras (Limnothalassa Korission (Kerkyras)) |
| TR | Enez lagoons (Dalyan) | estaba | gr_evros_river_delta (Evros River Delta) |
| TR | Kucukcekmece lagoon | falta |  |
| TR | Saros Gulf head (Kavak) | añadido | tr_marshes_near_canakkale (Marshes near Çanakkale) |
| CY | Larnaca salt lake | añadido | cy_larnaca_salt_lake (Larnaca Salt Lake) |
| CY | Akrotiri salt lake | añadido | cy_akrotiri_salt_lake (Akrotiri Salt Lake) |
| MT | Salini (Burmarrad) | añadido | mt_saltworks_near_valletta (Saltworks near Valletta) |
| MT | Ghadira | falta |  |
| BG | Vaya (Burgas lake) | añadido | bg_burgas_lake_vaya (Burgas Lake (Vaya)) |
| BG | Atanasovsko | añadido | bg_atanasovsko_lake (Atanasovsko Lake) |
| BG | Pomorie lake | estaba | bg_pomorie_lake (Pomorie Lake) |
| BG | Mandra | añadido | bg_mandra_lake (Mandra Lake) |
| BG | Shabla | estaba | bg_lagoon_near_dobrich_2 (Shabla Lake) |
| BG | Durankulak | estaba | bg_lagoon_near_dobrich (Durankulak Lake) |
| BG | Varna lake | falta |  |
| BG | Kamchia mouth | falta |  |
| BG | Ropotamo mouth | falta |  |
| RO | Danube delta (Chilia branch) | añadido | ro_marshes_at_the_bratul_chillia_mouth (Marshes at the Bratul Chillia mouth) |
| RO | Razelm | estaba | ro_lagoon_near_tulcea (Razelm-Sinoe lagoon complex) |
| RO | Sinoe | estaba | ro_lagoon_near_tulcea (Razelm-Sinoe lagoon complex) |
| RO | Siutghiol | falta |  |
| RO | Tasaul | falta |  |
| RO | Techirghiol | falta |  |
| UA | Kiliya delta bays (Danube, UA) | añadido | ua_zatoka_soloniy_kut (zatoka Soloniy Kut (затока Солоний Кут)) |
| UA | Sasyk (Kunduk) | falta |  |
| UA | Shagany-Alibei-Burnas | añadido | ua_ozero_alibei (ozero Alibei (озеро Алібей)) |
| UA | Dniester liman | añadido | ua_dnistrovskyi_lyman (Dnistrovskyi lyman (Дністровський лиман)) |
| UA | Khadzhibey liman | añadido | ua_khadzhibeyskiy_liman (Khadzhibeyskiy liman (Хаджибейський лиман)) |
| UA | Kuyalnyk liman | añadido | ua_kuyalnitskiy_liman (Kuyalnitskiy liman (Куяльницький лиман)) |
| UA | Tylihul liman | añadido | ua_tylihulskyi_lyman (Tylihulskyi lyman (Тилігульський лиман)) |
| UA | Berezan liman | añadido | ua_berezanskiy_liman (Berezanskiy liman (Березанський лиман)) |
| UA | Dnipro-Bug liman | añadido | ua_dniprovsko_buzkyi_lyman_p1 (Dniprovsko-Buzkyi lyman (Дніпровсько-Бузький лиман) (part 1 of 2)) |
| UA | Yahorlyk bay | falta |  |
| UA | Tendra bay | falta |  |
| UA | Sivash | añadido | ua_sivash_p2 (Sivash (Сиваш) (part 2 of 4)) |
| UA | Molochnyi liman | añadido | ua_molochniy_liman (Molochniy liman (Молочний лиман)) |
| RU | Kiziltash liman (Taman) | añadido | ru_kiziltashskiy_liman (Kiziltashskiy liman (Кизилташский лиман)) |
| RU | Vityazevsky liman | añadido | ru_vityazevskiy_liman (Vityazevskiy liman (Витязевский лиман)) |
| RU | Beisug liman | añadido | ru_beysugskiy_liman (Beysugskiy liman (Бейсугский лиман)) |
| RU | Yeysk liman | añadido | ru_eyskiy_liman (Eyskiy liman (Ейский лиман)) |
| RU | Akhtari liman | añadido | ru_akhtarskiy_liman (Akhtarskiy liman (Ахтарский лиман)) |

</details>

## Known gaps

- Ukraine and Russia: no open official layer and no EMODnet coverage (one Ukrainian piece). The Black Sea and Azov lagoons and limans come from OpenStreetMap (ODbL), which tags only some of them: dammed limans (Sasyk) and open bays (Tendra, Yahorlyk, Karkinit) are not in the list, and the Kuban delta limans are kept only within 6 km of the coast. The Russian Baltic (Kaliningrad, Gulf of Finland) and the Kola / White Sea coast west of 40 E have no source apart from one OSM lagoon (Zakrytaya bukhta, Gulf of Finland); the Overpass API refuses this network, so OSM was read through QLever.
- Georgia and the Russian coast east of 40 E are out of scope; Jersey, Guernsey and Gibraltar have no record (not in EMODnet, no national layer used), although Jersey and Guernsey have wide intertidal flats; the Faroe Islands have one.
- Iceland: no open national WFD layer was found; Norway: Vann-nett has no transitional layer and its coastal water bodies are whole fjords. Both rely on EMODnet (CLC 2018), so small river mouths without a CLC intertidal polygon are missing (see the checklist).
- Italy outside Friuli-Venezia Giulia and Emilia-Romagna, Croatia, Slovenia, Montenegro, Albania, Greece outside the YPEN transitional waters, Bulgaria, Romania, Turkey, Cyprus, Malta, Denmark outside the Wadden Sea, Sweden, Finland and Estonia rely on EMODnet: unnamed pieces, named after the nearest Natural Earth river or town (a few by a fixed point).
- Baltic fjords, Bodden and inlets that are whole WFD coastal water bodies (Schlei, Greifswalder Bodden, Mariager Fjord, Isefjord) are left out, like the Norwegian fjords; their flats and marshes are in the list where EMODnet maps them.
- Bosnia and Herzegovina (20 km of coast at Neum) has no estuary, lagoon or flat in any source.
- Licences to verify before redistribution: Portugal (APA), Poland (PGW Wody Polskie), Denmark (Miljoestyrelsen), the UBA service and each NRW layer (see Sources).
- Coverage measure 2 (coast within 5 km) stays low on rocky coasts (Norway 21 %, Croatia 8 %, Greece 17 %, Cyprus 7 %, Faroe Islands 2 %): these coasts have no estuary, lagoon or flat in any source; it is not a missing-record count.
- Boxes above 35 Mpx were cut: Sivash (4 parts), Gironde, Severn and Waddenzee (3 each), Elbe, Thames and the Dnipro-Bug liman (2 each); the parts of one system share the base name and the site prefix.
