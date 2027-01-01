# ED-Telescope POC for C#

Extract the ZIP and open a terminal in the extracted EdCoords directory.
Use the .NET 8 runtime to run the included portable build on Windows, Linux or macOS.
No Python, network access or additional NuGet packages are needed.

```sh
dotnet edcoords.dll Graea Hypue JL-C b17-17
dotnet edcoords.dll 38042537245329
dotnet edcoords.dll --strict --no-catalog 38042537245329
dotnet edcoords.dll Sol
dotnet edcoords.dll --no-catalog Wregoe AC-D d12-0
```

The first example returns `-867.00000 / -436.81250 / 13389.09375`.
Success writes XYZ in light-years to stdout and returns zero. Failure writes a diagnostic to stderr and returns one. Quote names containing shell metacharacters, such as "Sagittarius A*".

## Build and test

Use the .NET 8 SDK or a compatible newer SDK with the .NET 8 targeting pack.

```sh
dotnet build EdCoords.csproj -c Release
dotnet run --project EdCoords.csproj -c Release -- Eishoqs DE-T d3-14
dotnet run --project tests/Parity.csproj -c Release
```

The build writes to bin/Release/net8.0. The included DLL in the ZIP root is a snapshot. Run the freshly built copy after editing code. The parity suite uses 858 saved outputs from the supplied Python POC and the included catalog. Replacing the catalog may change expected results.

## Data and scope

The project embeds galaxy_name_tables.csv at build time. The optional EDAstro systems-nonproc.csv is read beside the running DLL and can be replaced with an export with the same headers. Sol and Sagittarius A* are corrected in memory when their catalog rows are present. Use --no-catalog to skip the CSV. A procedural result does not establish that the system exists. The Python POC's inherited occupancy limitations, strict candidate agreement checks and 100000 serial replay limit still apply.

For batch lookups, reference EdCoords.csproj and reuse one EdCoords.Resolver instance. Resolve accepts a string, a strict flag and a useCatalog flag. It returns a nullable Position. Strict disagreement returns null. Invalid input and unresolved native placement can throw ArgumentException. Matching uses .NET ordinal case-insensitive comparison, which can differ from Python casefold for some Unicode names.
