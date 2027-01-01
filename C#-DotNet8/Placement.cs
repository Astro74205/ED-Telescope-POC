namespace EdCoords;

public readonly record struct Position(double X, double Y, double Z)
{
    public override string ToString() => FormattableString.Invariant($"{X:F5} / {Y:F5} / {Z:F5}");
}

public readonly record struct Address(ulong Id, int Mass, int X, int Y, int Z, ulong Serial)
{
    public int Size => 10 << Mass;
    public int Shift => 44 - 3 * Mass;

    public static Address Decode(ulong id)
    {
        int m = (int)(id & 7);
        ulong mask = (1UL << (14 - m)) - 1;
        return new(id, m, (int)((id >> (30 - 2*m)) & mask),
            (int)((id >> (17 - m)) & (mask >> 1)), (int)((id >> 3) & mask),
            id >> (44 - 3*m));
    }

    public static ulong Pack(int m, int x, int y, int z, ulong serial)
    {
        if (m is < 0 or > 7) throw new ArgumentException("mass code out of range");
        int limit = 1 << (14 - m);
        if ((uint)x >= limit || (uint)y >= limit/2 || (uint)z >= limit ||
            serial >= (1UL << (3*m + 11)))
            throw new ArgumentException("boxel index or sequence number out of range");
        return (uint)m | ((ulong)z << 3) | ((ulong)y << (17-m)) |
               ((ulong)x << (30-2*m)) | (serial << (44-3*m));
    }
}

internal static class Placement
{
    private static readonly int[] Grids = [10, 10, 20, 16, 16, 16, 16, 32];

    private static uint Seed(ulong n)
    {
        unchecked
        {
            n = ~n + (n << 18);
            n ^= n >> 31;
            n *= 21;
            n ^= n >> 11;
            n += n << 6;
            return (uint)(n ^ (n >> 22));
        }
    }

    private static void Draw(ulong id, Span<int> values)
    {
        const long modulus = 2147483647;
        long state = Seed(id) % modulus;
        if (state == 0) state = 1;
        for (int i = 0; i < values.Length; i++)
            values[i] = (int)(state = state * 48271 % modulus);
    }

    internal static Position? Resolve(Address a, bool strict)
    {
        if (a.Serial > 100000)
        {
            if (strict) return null;
            throw new ArgumentException("serial exceeds replay limit");
        }
        if (a.Mass < 4 && ((a.X | a.Y | a.Z) & 1) == 0)
        {
            if (strict) return null;
            throw new ArgumentException($"{(char)('A'+a.Mass)} child-0 needs inherited parent occupancy");
        }
        var first = Replay(a);
        if (!strict || a.Mass == 6) return first;
        if (a.Mass == 7)
            return a.X == 39 || a.Y == 32 || a.Z == 19 || Replay(a, shiftedH:true) == first ? first : null;
        if (Replay(a, globalOnly:true) != first) return null;
        if (a.Mass <= 1 && Replay(a, globalOnly:true, gridOverride:20) != first) return null;
        return first;
    }

    private static Position Replay(Address a, bool globalOnly=false, bool shiftedH=false, int? gridOverride=null)
    {
        int m = a.Mass, grid = gridOverride ?? Grids[m], ticks = a.Size * 32 / grid;
        ulong baseId = a.Id & ((1UL << a.Shift) - 1);
        var occupied = new bool[grid * grid * grid];
        Span<int> previous = stackalloc int[3];
        previous.Clear();
        Span<int> cell = stackalloc int[3];
        Span<int> v = stackalloc int[25];
        for (ulong serial = 0; serial <= a.Serial; serial++)
        {
            Draw(baseId | (serial << a.Shift), v);
            int phase = v[m == 0 ? 2 : 1] % 100 <= 50 ? 7 : 8;
            int start = m switch
            {
                7 when !shiftedH => phase - 4,
                6 or 7 => phase - 3,
                0 => phase - 1,
                _ => phase - 2
            };
            bool near = m <= 5 && !globalOnly && v[start-1] % 100 <= 49;
            for (int attempt = 0; attempt < 5; attempt++, start += 3)
            {
                for (int i = 0; i < 3; i++)
                {
                    int low = near ? Math.Max(0, previous[i]-3) : 0;
                    int high = near ? Math.Min(grid-1, previous[i]+2) : grid-1;
                    cell[i] = low + v[start+i] % (high-low+1);
                }
                int index = (cell[0]*grid + cell[1])*grid + cell[2];
                bool repeat = near && cell.SequenceEqual(previous);
                if (attempt < 4 && (repeat || occupied[index]))
                {
                    if (!repeat && occupied[index]) near = false;
                    continue;
                }
                // Only GLOBAL placements reserve cells. The fifth draw is accepted even on collision.
                if (!near) occupied[index] = true;
                cell.CopyTo(previous);
                if (serial == a.Serial)
                    return new Position(
                        a.X*a.Size - 49985 + (cell[0]*ticks + v[start+3]%ticks)/32.0,
                        a.Y*a.Size - 40985 + (cell[1]*ticks + v[start+4]%ticks)/32.0,
                        a.Z*a.Size - 24105 + (cell[2]*ticks + v[start+5]%ticks)/32.0);
                break;
            }
        }
        throw new InvalidOperationException("Placement replay failed");
    }
}
