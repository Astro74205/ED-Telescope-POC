using System.Collections.Concurrent;
using System.Globalization;
using System.Text.RegularExpressions;

namespace EdCoords;

public static class Names
{
    private readonly record struct Fragment(string Token, int End);
    private static readonly Fragment[] Prefix, InfixV, InfixC, SuffixV, SuffixC;
    private static readonly string MassCodes;
    private static readonly ConcurrentDictionary<string,int> Keys = new(StringComparer.OrdinalIgnoreCase);
    private static readonly Regex Pattern = new(
        @"^(.+?) ([A-Z]{2}-[A-Z]) ([a-h])(?:([0-9]+)-)?([0-9]+)$",
        RegexOptions.IgnoreCase | RegexOptions.CultureInvariant);

    static Names()
    {
        using var reader = new StreamReader(typeof(Names).Assembly.GetManifestResourceStream("galaxy_name_tables.csv")!);
        var groups = new Dictionary<string,SortedDictionary<int,Fragment>>();
        reader.ReadLine();
        while (reader.ReadLine() is string line)
        {
            var row = line.Split(',');
            if (!groups.TryGetValue(row[0], out var group)) groups[row[0]] = group = new();
            group.Add(int.Parse(row[1]), new(row[2], row[3].Length == 0 ? 0 : int.Parse(row[3])));
        }
        Prefix = groups["prefix"].Values.ToArray();
        InfixV = groups["infix_v"].Values.ToArray();
        InfixC = groups["infix_c"].Values.ToArray();
        SuffixV = groups["suffix_v"].Values.ToArray();
        SuffixC = groups["suffix_c"].Values.ToArray();
        MassCodes = string.Concat(groups["masscode"].Values.Select(f=>f.Token));
    }

    private static bool TwoWords(int key)
    {
        if (key < 0x4000) return false;
        unchecked
        {
            uint n = (uint)key * 4097;
            n = (n ^ (n >> 22)) * 17;
            n = (n ^ (n >> 9)) * 1025;
            n = (n ^ (n >> 2)) * 129;
            return ((n ^ (n >> 12)) & 1) != 0;
        }
    }

    private static string Word(int number)
    {
        var choices = Prefix;
        string result = "";
        while (true)
        {
            int quotient = Math.DivRem(number, choices[^1].End, out int rem);
            int lo = 0, hi = choices.Length;
            while (lo < hi)
            {
                int mid = (lo + hi) / 2;
                if (choices[mid].End <= rem) lo = mid+1;
                else hi = mid;
            }
            var part = choices[lo];
            int lower = lo == 0 ? 0 : choices[lo-1].End;
            result += part.Token;
            number = rem + quotient*(part.End-lower) - lower;
            bool vowel = "aeiou".Contains(char.ToLowerInvariant(part.Token[0]));
            var suffix = vowel ? SuffixV : SuffixC;
            if (number < suffix.Length) return result + suffix[number].Token;
            choices = vowel ? InfixV : InfixC;
        }
    }

    private static string Sector(int key)
    {
        if (!TwoWords(key)) return Word(key);
        int a = 0, b = 0;
        for (int i = 0; key != 0; i++, key >>= 2)
        {
            a |= (key & 1) << i;
            b |= ((key >> 1) & 1) << i;
        }
        return Word(a) + " " + Word(b);
    }

    private static int FindKey(string name)
    {
        const StringComparison cmp = StringComparison.OrdinalIgnoreCase;
        var words = name.Split(' ');
        if (words.Length == 1)
        {
            for (int k = 0; k < (1<<21); k++)
                if (!TwoWords(k) && Word(k).Equals(name,cmp)) return k;
        }
        else if (words.Length == 2)
        {
            var left = new List<int>();
            var right = new List<int>();
            for (int i = 0; i < 2048; i++)
            {
                string word = Word(i);
                if (word.Equals(words[0],cmp)) left.Add(i);
                if (word.Equals(words[1],cmp)) right.Add(i);
            }
            foreach (int a in left)
            foreach (int b in right)
            {
                int k = 0;
                for (int i = 0; i < 11; i++)
                    k |= (((a>>i)&1) | (((b>>i)&1)<<1)) << (2*i);
                if (k < (1<<21) && Sector(k).Equals(name,cmp)) return k;
            }
        }
        throw new ArgumentException($"unknown procedural sector: {name}");
    }

    public static string ProceduralName(ulong id)
    {
        var a = Address.Decode(id);
        int scale = 128 >> a.Mass;
        int key = a.X/scale | (a.Y/scale << 7) | (a.Z/scale << 14);
        int index = a.X%scale | (a.Y%scale << 7) | (a.Z%scale << 14);
        int n1 = Math.DivRem(index, 17576, out int c);
        string letters = $"{(char)(65+c%26)}{(char)(65+c/26%26)}-{(char)(65+c/676)}";
        return $"{Sector(key)} {letters} {MassCodes[a.Mass]}{(n1==0 ? "" : n1+"-")}{a.Serial}";
    }

    public static ulong ToId64(string name)
    {
        name = Regex.Replace(name.Trim(), @"\s+", " ");
        var match = Pattern.Match(name);
        if (!match.Success) throw new ArgumentException($"not a procedural system name: {name}");
        var g = match.Groups;
        int m = MassCodes.IndexOf(char.ToLowerInvariant(g[3].Value[0]));
        int key = Keys.GetOrAdd(g[1].Value, FindKey);
        string l = g[2].Value.ToUpperInvariant();
        ulong n1 = g[4].Success ? ulong.Parse(g[4].Value,CultureInfo.InvariantCulture) : 0;
        if (n1 > 119) throw new ArgumentException("noncanonical procedural system name");
        int index = l[0]-65 + 26*(l[1]-65) + 676*(l[3]-65) + 17576*(int)n1;
        int scale = 128 >> m, x = index&127, y = (index>>7)&127, z = (index>>14)&127;
        if (x>=scale || y>=scale || z>=scale)
            throw new ArgumentException("boxel name falls outside mass-code lattice");
        ulong id = Address.Pack(m, (key&127)*scale+x, ((key>>7)&63)*scale+y,
            ((key>>14)&127)*scale+z, ulong.Parse(g[5].Value,CultureInfo.InvariantCulture));
        if (!ProceduralName(id).Equals(name,StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException("noncanonical procedural system name");
        return id;
    }
}
