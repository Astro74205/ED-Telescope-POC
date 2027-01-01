# ED-Telescope-POC

**IMPORTANT NOTE:** 

**I have been out of work for several months now.**
**Looking for 100% remote Infra/Ops/SRE work. Not K8's Babysitting.** 


**ACTUAL SRE WORK:** 
**SLO's, SLI's, reducing toil, building automation, improving reliability, scalability. etc.**


**I also wouldn't say not to a 100% remote Astronomy teaching position.**

**For more info: [HIRE-ME-RESUME](https://github.com/Astro74205/hire-me-sre-resume). elite.igau@gmail.com**

If I can understand a galaxy, I can understand your Infrastructure...
----------

Offline coordinate calculations for procedural star systems in *Elite Dangerous*, based on mathematical analysis of player-contributed system catalogs.

`edcoords.py` converts procedural system names to SystemAddress (ID64), converts ID64 back to procedural names, and calculates Sol-centric XYZ coordinates using a deterministic placement model. 

Procedural coordinates are calculated independently without online lookup services. Catalog systems are not currently supported.

Existing procedural naming and SystemAddress conventions identify the enclosing subsector (commonly called a *boxel* in community documentation). 
This project extends that information to calculate the system position within the subsector. 
The model covers main sequence systems in mass codes A through H, with known limitations where placement depends on inherited state or unresolved generation behavior.

## Requirements

**Python Version:**
- Python 3.10 or later
- Python standard library only

**C# / .Net 8 Version:**
- Use the .NET 8 SDK or a compatible newer SDK with the .NET 8 targeting pack.

Use the .NET 8 runtime to run the included portable build on Windows, Linux or macOS.
No Python, network access or additional NuGet packages are needed.

```sh
dotnet edcoords.dll Graea Hypue JL-C b17-17
dotnet edcoords.dll 38042537245329
dotnet edcoords.dll --strict --no-catalog 38042537245329
dotnet edcoords.dll Sol
dotnet edcoords.dll --no-catalog Wregoe AC-D d12-0
```

## Usage

Calculate XYZ from a procedural system name:

```sh
python3 edcoords.py "Synookio FG-Y g26"
```

```text
812.15625 / 217.90625 / 12379.78125
```

Calculate XYZ from an ID64:

```sh
python3 edcoords.py 1765671374
```

For placements that require unknown inherited occupancy, the program does not establish the system's actual coordinates.
Use --strict to withhold coordinates when supported placement models disagree

## Coordinate model

The low three ID64 bits select the mass code. The remaining address fields encode the subsector indices and system sequence number. Subsector edge length is

```text
subsector_size_ly = 10 * (2 ** mass_code)
```

The decoded subsector indices determine its origin in the Sol-centric coordinate frame. 
A deterministic RNG stream, initialized from the full ID64, is used to select a coarse placement cell and an offset within that cell. 
Placement includes GLOBAL and NEAR candidate selection, occupied-cell tracking, and retries where applicable.

For each coordinate axis:

```text
position = subsector_origin + (cell_index * cell_width_ticks + offset_ticks) / 32
```

Offsets are integers in the range `0 <= offset_ticks < cell_width_ticks`. Positions therefore lie on a 1/32-light-year grid and cannot escape the selected cell because of the fine offset alone.

| Mass | Subsector edge (ly) | Cells per axis | Cell width (ly) |
| --- | ---: | ---: | ---: |
| A | 10 | 10 or 20 | 1 or 0.5 |
| B | 20 | 10 or 20 | 2 or 1 |
| C | 40 | 20 | 2 |
| D | 80 | 16 | 5 |
| E | 160 | 16 | 10 |
| F | 320 | 16 | 20 |
| G | 640 | 16 | 40 |
| H | 1,280 | 32 | 40 |

A/B grid dimensions depend on the stellar population, with the central population using 20 cells per axis.

The implementation uses Wang-style integer hashing for RNG initialization and the MINSTD recurrence for deterministic placement draws. Mass-code-specific draw positions and selection rules are implemented in `edcoords.py`.

## Accuracy and limitations

When placement cannot be resolved with sufficient confidence, the program returns no output. It does not substitute approximate coordinates or boxel/subsector centers.

Known limitations:

- Lower-mass systems may depend on coarse cells reserved during generation of their parent boxel/subsector.
- Some observed systems do not follow the currently recovered ordinary placement path.
- Community catalogs are incomplete and occasionally contain rounded coordinates.
- Permit lock or name overrides such as IC 4673 Sector are not yet implemented.

When a required parent state is missing, the program withholds coordinates. With --strict enabled, it also withholds coordinates when supported placement models disagree. Other unresolved paths may still produce incorrect coordinates.

## Data and provenance

The coordinate placement model was inferred from publicly available, player-contributed system records, including community datasets distributed through [EDSM](https://www.edsm.net/) and [Spansh](https://spansh.co.uk/). 
System names, ID64 values, and reported XYZ coordinates were used to derive placement mathematics and validate predicted positions. 

Procedural naming conventions and ID64 subsector-address fields were already documented within the community:
- DISC Wiki (formerly disc.thargoid.space/wiki) CMDR Jackie Silver and CMDR Alot
- [EDSM Github](https://github.com/EDSM-NET/Component/blob/master/System/ID64.php)
- [Frontier Forums](https://forums.frontier.co.uk/threads/warning-galaxy-map-operating-beyond-safety-limits.598751/)
- [IGAU Github](https://github.com/Intergalactic-Astronomical-Union/publications/blob/master/ED_System_identifiers_notes_-_Rev1.pdf)
- [EDTS](https://bitbucket.org/Esvandiary/edts/src/develop/)

This project investigates the additional placement rules required to calculate coordinates *inside* those subsectors.


**This is an unofficial research utility, not a Frontier Developments product. It does not access game memory, modify game files, intercept game traffic, or communicate with Frontier services.**


**Elite Dangerous and associated names are the property of their respective owners. No affiliation with or endorsement by Frontier Developments is implied.**


**Use and redistribution remain subject to applicable rights and terms, including the [Frontier End User Licence Agreement](https://www.frontier.co.uk/legal/eula) and the terms of relevant community data providers.**
