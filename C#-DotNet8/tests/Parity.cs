using EdCoords;
using System.Globalization;

CultureInfo.CurrentCulture = CultureInfo.GetCultureInfo("de-DE");
var resolver = new Resolver();
int total = 0, failures = 0;
foreach (string line in File.ReadLines(Path.Combine(AppContext.BaseDirectory, "cases.tsv")))
{
    var row = line.Split('\t');
    string result;
    try
    {
        result = resolver.Resolve(row[2], row[0]=="1", row[1]=="1")?.ToString()
            ?? "Placement unresolved under --strict";
    }
    catch (ArgumentException error) { result = error.Message; }
    if (result != row[3])
    {
        Console.Error.WriteLine($"{row[2]} expected {row[3]}, got {result}");
        failures++;
    }
    total++;
}
Console.WriteLine($"{total-failures}/{total} Python fixtures matched.");
return total == 858 && failures == 0 ? 0 : 1;
