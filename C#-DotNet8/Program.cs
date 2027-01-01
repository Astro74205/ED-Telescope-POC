using System.Globalization;
using System.Text.RegularExpressions;
using System.Text;

namespace EdCoords;

internal sealed class Catalog
{
    internal readonly Dictionary<ulong, Position> Ids = new();
    internal readonly Dictionary<string, Position> Names = new(StringComparer.Ordinal);
    internal readonly Dictionary<string, Position?> Folded = new(StringComparer.OrdinalIgnoreCase);

    // Stream the raw EDAstro export, including quoted commas, newlines and doubled quotes.
    private static string[]? ReadRow(StreamReader reader)
    {
        string? line;
        do { line = reader.ReadLine(); } while (line == "");
        if (line == null) return null;
        var fields = new List<string>(10);
        int start = 0;
        while (true)
        {
            if (start < line.Length && line[start] == '"')
            {
                start++;
                StringBuilder? buffer = null;
                while (true)
                {
                    int end = line.IndexOf('"', start);
                    if (end < 0)
                    {
                        (buffer ??= new()).AppendLine(line[start..]);
                        line = reader.ReadLine() ?? throw new FormatException("Unclosed CSV field");
                        start = 0;
                    }
                    else if (end+1 < line.Length && line[end+1] == '"')
                    {
                        (buffer ??= new()).Append(line, start, end-start+1);
                        start = end+2;
                    }
                    else
                    {
                        fields.Add((buffer == null ? line[start..end] :
                            buffer.Append(line, start, end-start).ToString()).Trim());
                        start = end+1;
                        while (start < line.Length && char.IsWhiteSpace(line[start])) start++;
                        break;
                    }
                }
            }
            else
            {
                int end = line.IndexOf(',', start);
                if (end < 0) end = line.Length;
                fields.Add(line[start..end].Trim());
                start = end;
            }
            if (start == line.Length) return fields.ToArray();
            if (line[start++] != ',') throw new FormatException("Invalid catalog CSV separator");
        }
    }

    internal Catalog(string path)
    {
        if (!File.Exists(path)) return;
        using var reader = File.OpenText(path);
        var header = ReadRow(reader) ?? [];
        string[] required = ["id64","Name","Coord_X","Coord_Y","Coord_Z"];
        int[] fields = required.Select(s=>Array.IndexOf(header,s)).ToArray();
        if (fields.Contains(-1)) throw new FormatException("Missing EDAstro catalog column");
        int last = fields.Max();
        while (ReadRow(reader) is { } row)
        {
            if (row.Length <= last) throw new FormatException("Incomplete EDAstro row");
            var raw = row[fields[0]];
            string name = Resolver.Normalize(row[fields[1]]);
            string x = row[fields[2]], y = row[fields[3]], z = row[fields[4]];
            if (x.Length==0 || y.Length==0 || z.Length==0) continue;
            Position p;
            if (name.Equals("Sol",StringComparison.OrdinalIgnoreCase))
            {
                raw = "10477373803";
                p = new(0,0,0);
            }
            else if (name.Equals("Sagittarius A*",StringComparison.OrdinalIgnoreCase))
            {
                raw = "20578934";
                p = new(25.21875,-20.90625,25899.96875);
            }
            else
            {
                static double Coordinate(string s) => double.Parse(s,NumberStyles.Float,CultureInfo.InvariantCulture);
                p = new(Coordinate(x), Coordinate(y), Coordinate(z));
            }
            if (!double.IsFinite(p.X) || !double.IsFinite(p.Y) || !double.IsFinite(p.Z)) continue;
            if (raw.Length != 0) Ids[ulong.Parse(raw,CultureInfo.InvariantCulture)] = p;
            if (name.Length == 0) continue;
            Names[name] = p;
            if (Folded.TryGetValue(name,out var old) && old != p) Folded[name] = null;
            else Folded[name] = p;
        }
    }
}

public sealed class Resolver
{
    private readonly Lazy<Catalog> catalog;
    public Resolver(string? catalogPath=null) =>
        catalog = new(() => new Catalog(catalogPath ?? Path.Combine(AppContext.BaseDirectory,"systems-nonproc.csv")));

    private static readonly Regex Spaces = new(@"\s+");
    internal static string Normalize(string text) => Spaces.Replace(text.Trim()," ");

    public Position? Resolve(string input, bool strict=false, bool useCatalog=true)
    {
        string value = Normalize(input);
        var cat = useCatalog ? catalog.Value : null;
        bool decimalId = Regex.IsMatch(value, "^[0-9]+$");
        if (cat != null)
        {
            if (decimalId && ulong.TryParse(value,out ulong number) && cat.Ids.TryGetValue(number,out var p)) return p;
            if (cat.Names.TryGetValue(value,out p)) return p;
            if (cat.Folded.TryGetValue(value,out var folded))
                return folded ?? throw new ArgumentException("Ambiguous catalog name. Use exact capitalization or ID64.");
        }
        ulong id;
        if (decimalId || Regex.IsMatch(value, "^0[xX][a-fA-F0-9]+$"))
        {
            if (!ulong.TryParse(decimalId ? value : value[2..],
                decimalId ? NumberStyles.None : NumberStyles.HexNumber, CultureInfo.InvariantCulture,out id))
                throw new ArgumentException("ID64 must be an unsigned 64-bit integer");
        }
        else id = Names.ToId64(value);
        if (cat != null && cat.Ids.TryGetValue(id,out var known)) return known;
        return Placement.Resolve(Address.Decode(id),strict);
    }
}

internal static class Program
{
    public static int Main(string[] args)
    {
        var parts = args.ToList();
        bool useCatalog = !parts.Remove("--no-catalog");
        bool strict = parts.Remove("--strict");
        string value = Resolver.Normalize(string.Join(" ",parts));
        if (value.Length==0 || parts.Any(p=>p.StartsWith('-')))
        {
            Console.Error.WriteLine("Usage: edcoords [--strict] [--no-catalog] SYSTEM_NAME_OR_ID64");
            return 1;
        }
        try
        {
            var xyz = new Resolver().Resolve(value, strict, useCatalog);
            if (xyz is null) throw new ArgumentException("Placement unresolved under --strict");
            Console.WriteLine(xyz.Value);
            return 0;
        }
        catch (Exception ex) when (ex is IOException or UnauthorizedAccessException or ArgumentException
                                   or FormatException or OverflowException)
        {
            Console.Error.WriteLine(ex.Message);
            return 1;
        }
    }
}
