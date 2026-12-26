# Licensing

Copyright (C) 2026 Conor Futro, except for the vendored and third-party
material listed below.

## Code: GPL-3.0-or-later

The project's own scripts, libraries, model probes, build recipes and
configuration, including `config/planet.yaml` and every other `.yaml`, `.toml`
and namelist, are free software: you can redistribute them and/or modify them
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option) any
later version. They are distributed WITHOUT ANY WARRANTY. The text is in
[LICENSE](LICENSE).

## World and writing: CC BY-SA 4.0

The documentation and notes (`docs/`, `notes/`, component READMEs and notes),
`references/INDEX.md`, and the maps, figures and generated data describing the
simulated world Vesper are licensed under the Creative Commons
Attribution-ShareAlike 4.0 International License. The text is in
[LICENSES/CC-BY-SA-4.0.txt](LICENSES/CC-BY-SA-4.0.txt). Credit "Vesper, by Conor
Futro" with a link to this repository.

## Vendored models: their own licenses

Each tree keeps its upstream license, and this project's changes to it are under
that same license.

| Tree | License | Text |
| --- | --- | --- |
| `vendor/orogen/` | GPL-3.0 | `vendor/orogen/LICENSE` |
| `vendor/exoplasim/` | GPL-2.0-or-later | `vendor/exoplasim/LICENSE.TXT`, `vendor/exoplasim/exoplasim/COPYING` |
| `vendor/lpj-guess/` | MPL-2.0 | `vendor/lpj-guess/LICENCE.TXT` |
| `vendor/cgenie/` | MIT | `vendor/cgenie/LICENSE` |

`exoplasim/patches/` holds changes to ExoPlaSim and is GPL-2.0-or-later too.
Files inside a vendored tree that state other terms keep them.

## Third-party material: its source's terms

Neither license above covers these. They were selected, extracted, digitised or
aggregated from the sources named, as each file or the document beside it
describes.

| Material | Source | Terms |
| --- | --- | --- |
| `exoplasim/data/dust/_fig10-13.png`, `rochalima2018_fig10_digitized.csv` | Rocha-Lima et al. (2018), `10.5194/acp-18-1023-2018`: a page of the paper, and values digitised from its Fig. 10 | CC BY 3.0 |
| `hydrography/data/earth_validation/` | Australian Groundwater Explorer, Bureau of Meteorology; and the United States site provenance record | the Explorer page states CC BY 4.0 unless otherwise noted; check the source before reuse |
| `hydrography/data/reference/*.json` | HydroLAKES (`10.1038/ncomms13603`), HydroBASINS (`10.1002/hyp.9740`), GLEV (`10.5281/zenodo.4646621`), ERA5 | HydroLAKES and GLEV CC BY 4.0; HydroBASINS under the HydroSHEDS license agreement; ERA5 under Copernicus terms |
| `exoplasim/data/*/opac_*.dat` | OPAC, Hess et al. (1998), obtained through libRadtran 2.0.6 | see the source |
| `exoplasim/data/water/hale_querry_1973_liquid_water.dat` | Hale and Querry (1973), `10.1364/AO.12.000555` | see the source |
| `pedology/data/reference/meybeck1987_tables.json` | Meybeck (1987), `10.2475/ajs.287.5.401` | see the source |
| `.agents/skills/beads/` | the beads issue tracker | see the source |
