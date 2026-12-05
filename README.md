# ED-Telescope-POC

**IMPORTANT NOTE:** 

**I have been out of work for several months now.**
**Looking for 100% remote Infra/Ops/SRE work. Not K8's Babysitting. ACTUAL SRE WORK: SLO's, SLI's, reducing toil, building automation, improving reliability, scalability. etc.**

**For more info: [HIRE-ME-RESUME](https://github.com/Astro74205/hire-me-sre-resume). elite.igau@gmail.com**

- Also accepting donations via [GoFundMe](https://www.gofundme.com/f/help-homeless-site-reliability-engineer)

If I can understand a galaxy, I can understand your Infrastructure...
----------

Offline coordinate calculations for procedural star systems in *Elite Dangerous*, based on mathematical analysis of player-contributed system catalogs.

`edcoords.py` converts procedural system names to SystemAddress (ID64), converts ID64 back to procedural names, and calculates Sol-centric XYZ coordinates using a deterministic placement model. It does not use an online lookup service or a catalog of system coordinates.

Existing procedural naming and SystemAddress conventions identify the enclosing subsector (commonly called a *boxel* in community documentation). This project extends that information to calculate the system position within the subsector. The model covers mass codes A through H, with known limitations where placement depends on inherited state or unresolved generation behavior.

## Requirements

- Python 3.10 or later
- Python standard library only

Keep these files in the same directory:

| File | Purpose |
| --- | --- |
| `edcoords.py` | Address conversion and coordinate calculations |
| `galaxy_name_tables.csv` | Procedural sector-name components |
| `seeds.csv` | Coordinate-frame, RNG, and placement-grid constants |

## Usage

Convert a procedural name to ID64 and XYZ:

```sh
python3 edcoords.py "Synookio FG-Y g26"
```

```text
Name: Synookio FG-Y g26
ID64: 1765671374
XYZ: 812.15625 / 217.90625 / 12379.78125
```

Convert an ID64 to its procedural name and XYZ:

```sh
python3 edcoords.py 1765671374
```

For placements that require unknown inherited occupancy, the program reports an error rather than presenting an unverified position as exact. If occupancy information is available, use the repeatable `--inherited-cell X Y Z` option to supply reserved coarse cells.

To explicitly calculate under an **unverified empty-parent assumption**:

```sh
python3 edcoords.py "Flyoo Prao IE-K a49-0" --assume-empty-parent
```

The empty-parent option is for investigation and does not establish the system's actual coordinates.

## Coordinate model

The low three ID64 bits select the mass code. The remaining address fields encode the subsector indices and system sequence number. Subsector edge length is

```text
subsector_size_ly = 10 * (2 ** mass_code)
```

The decoded subsector indices determine its origin in the Sol-centric coordinate frame. A deterministic RNG stream, initialized from the full ID64, is used to select a coarse placement cell and an offset within that cell. Placement includes GLOBAL and NEAR candidate selection, occupied-cell tracking, and retries where applicable.

For each coordinate axis:

```text
position = subsector_origin + (cell_index * cell_width_ticks + offset_ticks) / 32
```

Offsets are integers in the range `0 <= offset_ticks < cell_width_ticks`. Positions therefore lie on a 1/32-light-year grid and cannot escape the selected cell because of the fine offset alone.

| Mass | Subsector edge (ly) | Cells per axis | Cell width (ly) |
| --- | ---: | ---: | ---: |
| A | 10 | 10 | 1 |
| B | 20 | 10 | 2 |
| C | 40 | 20 | 2 |
| D | 80 | 16 | 5 |
| E | 160 | 16 | 10 |
| F | 320 | 16 | 20 |
| G | 640 | 16 | 40 |
| H | 1,280 | 32 | 40 |

The implementation uses Wang-style integer hashing for RNG initialization and the MINSTD recurrence for deterministic placement draws. Mass-code-specific draw positions and selection rules are implemented in `edcoords.py`; `seeds.csv` holds the common numeric constants.

## Accuracy and limitations

The model was fitted and checked against observed system names, ID64s, and XYZ coordinates. Agreement with known systems verifies specific cases, not complete equivalence to the game's generator.

Known limitations:

- Lower-mass systems may depend on coarse cells reserved during generation of their parent subsector. The full inherited state is not yet reconstructed.
- Some observed systems do not follow the currently recovered ordinary placement path.
- Community catalogs are incomplete and occasionally contain rounded coordinates.

When a required parent state is recognized as missing, the program refuses to return an exact XYZ unless a placement assumption or inherited cells are provided. Other unresolved paths may still produce incorrect coordinates.

## Data and provenance

The coordinate placement model was inferred from publicly available, player-contributed system records, including community datasets distributed through [EDSM](https://www.edsm.net/) and [Spansh](https://spansh.co.uk/). System names, ID64 values, and reported XYZ coordinates were used to derive placement mathematics and validate predicted positions.

Procedural naming conventions and ID64 subsector-address fields were already documented within the community. This project investigates the additional placement rules required to calculate coordinates *inside* those subsectors.

The distributed CSV files provide naming components and numerical model parameters. They do not contain per-system XYZ lookups, and raw community catalog exports are not redistributed with this project.

This is an unofficial research utility, not a Frontier Developments product. It does not access game memory, modify game files, intercept game traffic, or communicate with Frontier services. *Elite Dangerous* and associated names are the property of their respective owners. No affiliation with or endorsement by Frontier Developments is implied.

Use and redistribution remain subject to applicable rights and terms, including the [Frontier End User Licence Agreement](https://www.frontier.co.uk/legal/eula) and the terms of relevant community data providers.
