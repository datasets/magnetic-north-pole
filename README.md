The magnetic north pole has moved about 1,640 km since 1990, further than in the 90 years before that put together. It has left Arctic Canada, passed within 380 km of the geographic North Pole in 2018 and is now heading for Siberia. This dataset gives the position of the magnetic north and south poles every year from 1900, with a forecast to 2030.

## What stands out

- **It sat in Arctic Canada for most of the last century.** In 1900 the magnetic north pole was 2,200 km from the North Pole, on Canada's Boothia Peninsula. By 1990 it had drifted 900 km.
- **Then it sped up.** It moved about 70 km in the 1960s and 540 km in the 2000s, passing 50 km a year. It has since slowed to about 35 km a year.
- **It crossed the 180° line in 2017.** The pole now lies on the Siberian side of the Arctic Ocean, about 500 km from the North Pole and moving away from it.
- **The magnetic south pole is out at sea.** It left the coast of Antarctica around 1960 and is now 2,900 km from the South Pole, moving only about 9 km a year.

## Data

`data/magnetic-poles.csv` has one row per pole per year, 1900 to 2030, 262 rows.

- `latitude`, `longitude`: where a compass needle would point straight down (north) or straight up (south), on 1 January.
- `distance_from_geographic_pole_km` and `moved_since_last_year_km`: calculated from the positions.
- `geomagnetic_pole_latitude`, `geomagnetic_pole_longitude`: the geomagnetic pole, a different point. It is where the axis of the bar magnet that best matches the Earth's whole field meets the surface, and it has moved only about 250 km since 1900.
- `basis`: `model` up to 2025, `forecast` from 2026.

## How it was made

We calculated the positions from the International Geomagnetic Reference Field, the standard model of the Earth's magnetic field that scientists fit to satellite, observatory and survey measurements. The model has a snapshot every five years, and years in between are on a straight line between two snapshots, so compare speeds over five years or more, not from one year to the next. The results match the British Geological Survey's table for the five-year dates to about 0.01 degrees of latitude, except north 1995 and south 2005, where ours agree with Kyoto University's table instead.

## Caveats

- These are positions from a model, not from expeditions. The pole can be tens of kilometres away from a position measured on the ice, and it also wanders by many kilometres in a single day when the Sun is active.
- Positions before satellites, and before the 1950s in particular, are less certain.
- The forecast from 2026 carries the 2025 rate of change forward. Positions for 2021 to 2025 may also shift a little when the next model comes out, expected around the end of 2029.

## Source and licence

International Association of Geomagnetism and Aeronomy (IAGA), Working Group V-MOD, [International Geomagnetic Reference Field, 14th generation (IGRF-14)](https://doi.org/10.5281/zenodo.14218973), licensed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). Please credit IAGA for the model and DataHub for the pole positions.

## Upkeep

This is a frozen snapshot, made on 23 December 2026. The model is revised every five years. To rebuild, run `python3 scripts/build.py`.
