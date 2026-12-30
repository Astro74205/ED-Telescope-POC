#!/usr/bin/env python3
"""ED-Telescope POC: self-contained name/ID64 to XYZ transform.

Input: one system name (quoted or unquoted), decimal or hexadecimal ID64.
Stdout: one X / Y / Z triple on success. Diagnostics go to stderr.
Use --strict to require agreement between candidate placement histories.
---
Optional EDAstro systems-nonproc.csv beside this script supplies catalog XYZ.
Use --no-catalog for procedural placement only.
Procedural coordinates are conditional on system existence.
"""
import base64
import csv
import io
import zlib
import re
import sys
import math
from pathlib import Path
from dataclasses import dataclass
from functools import lru_cache

NAME_PATTERN = re.compile(
    r"^(?P<sector>.+?)\s+(?P<box>[A-Z]{2}-[A-Z])\s+"
    r"(?P<mass>[a-h])(?:(?P<n1>\d+)-)?(?P<n2>\d+)$", re.I)
GALAXY_ORIGIN = (49985, 40985, 24105)
TICKS_PER_LY = 32
MINSTD_A = 48271
MINSTD_M = 2147483647
PLACEMENT_GRIDS = {0: 10, 1: 10, 2: 20, 3: 16, 4: 16, 5: 16, 6: 16, 7: 32}
# Conservative resource bound, not a stellar population limit.
MAX_REPLAY_SERIAL = 100000

class PlacementUnresolved(RuntimeError):
    pass

@lru_cache(maxsize=1)
def load_tables():
    tables = {}
    with _embedded_csv(_NAME_TABLES) as source:
        for row in csv.DictReader(source):
            tables.setdefault(row["table"], []).append(row)
    for rows in tables.values():
        rows.sort(key=lambda row: int(row["index"]))

    def weighted(name):
        return [(r["token"], int(r["cumulative"])) for r in tables[name]]

    def words(name):
        return [r["token"] for r in tables[name]]

    return (weighted("prefix"), weighted("infix_v"), weighted("infix_c"),
            words("suffix_v"), words("suffix_c"), "".join(words("masscode")))

@dataclass(frozen=True)
class Address:
    id64: int
    mc: int
    xb: int
    yb: int
    zb: int
    n2: int

    @property
    def mass_code(self):
        return MASSCODES[self.mc]

    @property
    def boxel_size_ly(self):
        return 10 << self.mc

    @property
    def boxel_origin(self):
        size = self.boxel_size_ly
        return tuple(n * size - origin for n, origin in
                     zip((self.xb, self.yb, self.zb), GALAXY_ORIGIN))

    @property
    def base_id64(self):
        return pack_id64(self.mc, self.xb, self.yb, self.zb, 0)

def wang32(n):
    n &= 0xFFFFFFFF
    n = (n * 4097) & 0xFFFFFFFF
    n ^= n >> 22
    n = (n * 17) & 0xFFFFFFFF
    n ^= n >> 9
    n = (n * 1025) & 0xFFFFFFFF
    n ^= n >> 2
    n = (n * 129) & 0xFFFFFFFF
    return (n ^ (n >> 12)) & 0xFFFFFFFF

def wang64_to_32(n):
    n &= 0xFFFFFFFFFFFFFFFF
    n = (~n + (n << 18)) & 0xFFFFFFFFFFFFFFFF
    n ^= n >> 31
    n = (n * 21) & 0xFFFFFFFFFFFFFFFF
    n ^= n >> 11
    n = (n + (n << 6)) & 0xFFFFFFFFFFFFFFFF
    return (n ^ (n >> 22)) & 0xFFFFFFFF

def minstd_values(id64):
    state = wang64_to_32(id64) % MINSTD_M or 1
    while True:
        state = state * MINSTD_A % MINSTD_M
        yield state

def minstd_prefix(id64, count):
    values = minstd_values(id64)
    return [next(values) for _ in range(count)]

def decode_id64(value):
    if not 0 <= value < 1 << 64:
        raise ValueError("ID64 must be an unsigned 64-bit integer")
    mass = value & 7
    width = (1 << (14 - mass)) - 1
    z = (value >> 3) & width
    y = (value >> (17 - mass)) & ((1 << (13 - mass)) - 1)
    x = (value >> (30 - 2 * mass)) & width
    serial = value >> (44 - 3 * mass)
    return Address(value, mass, x, y, z, serial)

def pack_id64(mass, x, y, z, serial):
    if not 0 <= mass < 8:
        raise ValueError("mass code out of range")
    limit = 1 << (14 - mass)
    if not (0 <= x < limit and 0 <= z < limit and
            0 <= y < limit // 2 and 0 <= serial < (1 << (3 * mass + 11))):
        raise ValueError("boxel index or sequence number out of range")
    return (mass | (z << 3) | (y << (17 - mass)) |
            (x << (30 - 2 * mass)) | (serial << (44 - 3 * mass)))

def gen_word(number):
    result, choices = "", PREFIXES
    while True:
        total = choices[-1][1]
        quotient, remainder = divmod(number, total)
        low, high = 0, len(choices)
        while low < high:
            middle = (low + high) // 2
            if choices[middle][1] <= remainder:
                low = middle + 1
            else:
                high = middle
        fragment, upper = choices[low]
        lower = choices[low - 1][1] if low else 0
        result += fragment
        number = remainder + quotient * (upper - lower) - lower
        vowel = fragment[0].lower() in "aeiou"
        suffixes = SUFFIX_V if vowel else SUFFIX_C
        if number < len(suffixes):
            return result + suffixes[number]
        choices = INFIX_V if vowel else INFIX_C

def sector_name(key):
    count = 1 + (wang32(key) % 2 if key >= 0x4000 else 0)
    words = [0] * count
    bits = [0] * count
    index = 0
    while key:
        words[index] |= (key & 1) << bits[index]
        bits[index] += 1
        key >>= 1
        index = (index + 1) % count
    return " ".join(gen_word(number) for number in words)

@lru_cache(maxsize=4096)
def matching_words(word, limit=4096):
    return tuple(n for n in range(limit) if gen_word(n).casefold() == word.casefold())

def interleave_words(numbers):
    bits = [0] * len(numbers)
    key = 0
    index = 0
    while any(n >> bits[i] for i, n in enumerate(numbers)):
        word = index % len(numbers)
        key |= ((numbers[word] >> bits[word]) & 1) << index
        bits[word] += 1
        index += 1
    return key

@lru_cache(maxsize=4096)
def sector_key_from_name(name):
    name = " ".join(name.split())
    parts = name.split()
    if len(parts) == 2:
        for left in matching_words(parts[0], 2048):
            for right in matching_words(parts[1], 2048):
                key = interleave_words((left, right))
                if key < 1 << 21 and sector_name(key).casefold() == name.casefold():
                    return key
    elif len(parts) == 1:
        for key in range(1 << 21):
            if sector_name(key).casefold() == name.casefold():
                return key
    raise ValueError(f"unknown procedural sector: {name}")

def letters_from_index(index):
    n1, code = divmod(index, 17576)
    letters = (chr(65 + code % 26) + chr(65 + code // 26 % 26) +
               "-" + chr(65 + code // 676))
    return letters, n1

def index_from_letters(letters, n1=0):
    letters = letters.upper()
    if len(letters) != 4 or letters[2] != "-" or not all(
            "A" <= letters[i] <= "Z" for i in (0, 1, 3)):
        raise ValueError(f"invalid boxel code: {letters}")
    a, b, c = (ord(letters[i]) - 65 for i in (0, 1, 3))
    return a + 26 * b + 676 * c + 17576 * n1

def procedural_name(value):
    addr = decode_id64(value) if isinstance(value, int) else value
    scale = 128 >> addr.mc
    x, y, z = addr.xb, addr.yb, addr.zb
    key = (x // scale) | ((y // scale) << 7) | ((z // scale) << 14)
    index = (x % scale) | ((y % scale) << 7) | ((z % scale) << 14)
    letters, n1 = letters_from_index(index)
    serial = f"{n1}-{addr.n2}" if n1 else str(addr.n2)
    return f"{sector_name(key)} {letters} {addr.mass_code}{serial}"

def name_to_id64(name):
    match = NAME_PATTERN.fullmatch(" ".join(name.split()))
    if not match:
        raise ValueError(f"not a procedural system name: {name}")
    mass = MASSCODES.index(match["mass"].lower())
    key = sector_key_from_name(match["sector"])
    index = index_from_letters(match["box"], int(match["n1"] or 0))
    scale = 128 >> mass
    local = (index & 127, (index >> 7) & 127, (index >> 14) & 127)
    if any(n >= scale for n in local):
        raise ValueError("boxel name falls outside mass-code lattice")
    x = (key & 127) * scale + local[0]
    y = ((key >> 7) & 63) * scale + local[1]
    z = ((key >> 14) & 127) * scale + local[2]
    return pack_id64(mass, x, y, z, int(match["n2"]))

def placement_phase(values):
    return 7 if values[1] % 100 <= 50 else 8

def a_placement_phase(values):
    return 7 if values[2] % 100 <= 50 else 8

def near_coarse_axis(draw, previous, grid_size=16):
    low = max(0, previous - 3)
    high = min(grid_size - 1, previous + 2)
    return low + draw % (high - low + 1)

def _xyz_from_coarse(addr, cell, offsets, cell_ticks):
    origin = addr.boxel_origin
    return tuple(origin[i] + (cell[i] * cell_ticks + offsets[i]) / TICKS_PER_LY
                 for i in range(3))

def position_from_address(addr, inherited_global_cells=None, *, force_global=False,
                          force_near=False, h_window="original", return_history=False,
                          grid_override=None):
    """Internal replay; never print an unselected placement history."""
    if force_near and force_global:
        raise ValueError("cannot force NEAR and GLOBAL simultaneously")
    if h_window not in ("original", "shifted"):
        raise ValueError("unknown H GLOBAL window")
    if force_near and addr.mc >= 6:
        raise ValueError("H/G do not have a NEAR candidate")
    if addr.mc < 4 and all(n % 2 == 0 for n in (addr.xb, addr.yb, addr.zb)):
        if inherited_global_cells is None:
            raise PlacementUnresolved(
                f"{addr.mass_code.upper()} child-0 needs inherited parent occupancy"
            )

    grid = PLACEMENT_GRIDS[addr.mc] if grid_override is None else grid_override
    if grid not in (10, 16, 20, 32) or (addr.boxel_size_ly * TICKS_PER_LY) % grid:
        raise ValueError("unsupported placement grid")
    cell_ticks = addr.boxel_size_ly * TICKS_PER_LY // grid
    occupied = set(inherited_global_cells or ())
    previous = (0, 0, 0)
    base_id64 = addr.base_id64
    serial_shift = 44 - 3 * addr.mc
    xyz = None

    for serial in range(addr.n2 + 1):
        values = minstd_prefix(base_id64 | (serial << serial_shift), 25)
        phase = a_placement_phase(values) if addr.mc == 0 else placement_phase(values)
        if addr.mc == 7:
            if h_window == "original":
                mode, cell_start, offset_start = "global", phase - 4, phase - 1
            else:
                mode, cell_start, offset_start = "global", phase - 3, phase
        elif addr.mc == 6:
            mode, cell_start, offset_start = "global", phase - 3, phase
        elif addr.mc == 0:
            mode = "near" if values[phase - 2] % 100 <= 49 else "global"
            cell_start, offset_start = phase - 1, phase + 2
        else:
            mode = "near" if values[phase - 3] % 100 <= 49 else "global"
            cell_start, offset_start = phase - 2, phase + 1

        if force_global and addr.mc <= 5:
            mode = "global"
        elif force_near and addr.mc <= 5:
            mode = "near"

        for attempt in range(5):
            start = cell_start + attempt * 3
            if mode == "near":
                cell = tuple(near_coarse_axis(values[start + i], previous[i], grid)
                             for i in range(3))
                previous_hit = cell == previous
            else:
                cell = tuple(values[start + i] % grid for i in range(3))
                previous_hit = False
            occupied_hit = cell in occupied
            if not (previous_hit or occupied_hit) or attempt == 4:
                offsets = tuple(values[offset_start + attempt * 3 + i] % cell_ticks
                                for i in range(3))
                if mode == "global":
                    occupied.add(cell)
                previous = cell
                xyz = _xyz_from_coarse(addr, cell, offsets, cell_ticks)
                if return_history and serial == addr.n2:
                    history = {"placement_mode": mode, "retry": attempt,
                               "jitter_start": offset_start + attempt * 3}
                break
            if mode == "near" and occupied_hit and not previous_hit:
                mode = "global"
    return (xyz, history) if return_history else xyz

def h_original_plane(addr):
    return addr.mc == 7 and (addr.xb == 39 or addr.yb == 32 or addr.zb == 19)

def _embedded_csv(payload):
    return io.StringIO(zlib.decompress(base64.b64decode(payload)).decode("utf-8-sig"), newline="")


def resolve_position(addr):
    """Only emit agreement across supported placement histories.

    Central A/B use 20^3 GLOBAL, noncentral A/B use native 10^3.
    """
    if addr.n2 > MAX_REPLAY_SERIAL:
        return None
    if addr.mc < 4 and all(n % 2 == 0 for n in (addr.xb, addr.yb, addr.zb)):
        return None
    if addr.mc == 6 or h_original_plane(addr):
        return position_from_address(addr)
    first = position_from_address(addr)
    if addr.mc <= 1:
        # Require agreement across the two grid regimes and the existing
        # unresolved native/global mode ambiguity on the standard grid.
        alternatives = ({"force_global": True},
                        {"force_global": True, "grid_override": 20})
    elif addr.mc == 7:
        alternatives = ({"h_window": "shifted"},)
    else:
        alternatives = ({"force_global": True},)
    for options in alternatives:
        if position_from_address(addr, **options) != first:
            return None
    return first


def parse_input(value):
    if re.fullmatch(r"[0-9]+", value):
        identifier = int(value, 10)
    elif re.fullmatch(r"0[xX][0-9a-fA-F]+", value):
        identifier = int(value, 16)
    else:
        normalized = " ".join(value.split())
        identifier = name_to_id64(normalized)
        if procedural_name(identifier).casefold() != normalized.casefold():
            raise ValueError("noncanonical procedural system name")
    return decode_id64(identifier)


@lru_cache(maxsize=1)
def load_catalog():
    """Read EDAstro's raw dump once, preserving its coordinate precision."""
    path = Path(__file__).with_name("systems-nonproc.csv")
    by_id, by_name, folded = {}, {}, {}
    if not path.is_file():
        return by_id, by_name, folded
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows, [])
        fields = [header.index(k) for k in ("id64", "Name", "Coord_X", "Coord_Y", "Coord_Z")]
        for row in rows:
            if not row:
                continue
            raw, name, x, y, z = (row[i].strip() for i in fields)
            if not (x and y and z):
                continue
            name = " ".join(name.split())
            key = name.casefold()
            # ED-Telescope dev catalog corrections, applied in memory only.
            # EDAstro lists Sol under 1000 and 12345, and rounds Sgr A*'s XYZ.
            if key == "sol":
                raw, xyz = "10477373803", (0.0, 0.0, 0.0)
            elif key == "sagittarius a*":
                raw, xyz = "20578934", (25.21875, -20.90625, 25899.96875)
            else:
                xyz = float(x), float(y), float(z)
            if not all(map(math.isfinite, xyz)):
                continue
            if raw:
                by_id[int(raw)] = xyz
            if name:
                by_name[name] = xyz
                if folded.setdefault(key, xyz) != xyz:
                    folded[key] = None
    return by_id, by_name, folded


def resolve_input(value, *, strict=False, use_catalog=True):
    value = " ".join(value.split())
    if use_catalog:
        by_id, by_name, folded = load_catalog()
        # A numeric catalog name must not shadow a known decimal ID64.
        if value.isdecimal() and int(value) in by_id:
            return by_id[int(value)]
        if value in by_name:
            return by_name[value]
        key = value.casefold()
        if key in folded:
            if folded[key] is None:
                raise ValueError("Ambiguous catalog name. Use exact capitalization or ID64.")
            return folded[key]
    addr = parse_input(value)
    if use_catalog and addr.id64 in by_id:
        return by_id[addr.id64]
    if strict:
        return resolve_position(addr)
    if addr.n2 > MAX_REPLAY_SERIAL:
        raise PlacementUnresolved("serial exceeds replay limit")
    return position_from_address(addr)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    use_catalog = "--no-catalog" not in argv
    if not use_catalog:
        argv.remove("--no-catalog")
    strict = "--strict" in argv
    if strict:
        argv.remove("--strict")
    value = " ".join(" ".join(argv).split())
    if not value or any(arg.startswith("-") for arg in argv):
        print("Usage: edcoords.py [--strict] [--no-catalog] SYSTEM_NAME_OR_ID64", file=sys.stderr)
        return 1
    try:
        xyz = resolve_input(value, strict=strict, use_catalog=use_catalog)
        if xyz is None:
            print("Placement unresolved under --strict", file=sys.stderr)
            return 1
    except (OSError, ValueError, OverflowError, PlacementUnresolved, KeyError,
            csv.Error, UnicodeError, zlib.error) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    print(" / ".join(f"{v:.5f}" for v in xyz))
    return 0


# Embedded verbatim CSV: galaxy_name_tables.csv (6,432 uncompressed bytes).
_NAME_TABLES = (
    b"eNpdV8t220YW3M85+ZNaoBv9XNqO4rwm9kSacZJNDkVBIkcQSAOgKOrrp5oese/FsovVl7fvszCvbvsO2+Gue8G8e+wGrA9Ph341b5+77/6xH7v77Qsa3GzQ"
    b"+svZ4GqH2FzOFp92ME0ltLg6wLThAjjcjDDRXACP6/5EpN4J+H48wZpqNuLTAdZVSsLNK4FqNuPzpof1ubrW4F0HK/7JGFyv6X5TrxmLH097tK1gtbg+TTPa"
    b"IGgO77ZwjWB5/HLq4eTFQB9GOCegiKtVR0hELJEFl+rjTMYPPbypHEvXd/BWxLW4PsI7VyGLa/6d9+JeS0sneBFL6/C5RxCxtB4/jAjCJRvw7oAgXLIRn5mC"
    b"kNoK0e8R0aSK5BK7DWJra7obfD4hCjdbgw90M8aamdYyBAxeTLFiLW5OI5IRthze90hOkDw+0K3kBSngI0nSUsT7EdkKTsJHIl5wMt6fkHPlOIacmcq5kpzB"
    b"P09rQtVzZ/GRXpqmEViLX1m/jXizc7zZlz4Qde9JY/URFHcDiQOxILDIgLFWG2EvkTYWrEbfZXzgXxhXU+Qb/F5u+sryBl8KlAWL0S/GrBW0loElFATNsQ3o"
    b"ms2Cxl6dyWtbwQvkFSwIHp/AkLhG0BK+kOXa+ipf6oeQeHto+FD2lnh7YOXPZ6zaDyz9NSHx9sCuZS0aHwWNT9gzRj4Lcx7v2KlW/CcfwIshCBJLiIhIfEj4"
    b"wG4W3oeM74kI52OD60dCuSY9GvzEeZjElIiW042QmC6RQ5JTQEyXSM/peBZzM7JtiYhxFun4E2eFGGcx4iMRMYFiwo9EouBk/MR5Yion0fE9ITFOk8HPRJIg"
    b"MeZfC1Tjm1r8wjFkaxaSw69ERAEmz2qbNwWskUoseyIiLSkyy5xfIi8p4TciIi0p4xMRkZbc4DduCllV2bDPRmKiHzNLnogYQZnlcuQoFBWauZk4qKwX6y2X"
    b"pp2IiWmZA/5FREzLHPE7h6gY4DnhmogXnIwbIkksgqbhcuCoFWPeNAb/JuQlzeI/hLJktfjCgWwly5XdNhY0CdTjD0KirTlqcMW1mLKkRfzJcd5KWsJfhEIU"
    b"UMbVlhO+sWKjNvjUEWvJ2w6E/n6mRuj7s0Z4Awym6SwS3gCL228i4Q1osS7jogIOd98kwRvgcf9NEbwBAXcPzKmpSASBUuhvQMLwwP0jKBlc/05Q6P9/uR8E"
    b"hSLhkaNfciy46L3ktHjiUJYch4GTVXI8nm45MSUpYM+pJ0kRXznNJCfhYeBMkqQMNlDIgkWBwJXaChIFAmMcJMdiZmtLDsO8YddKksNcMOkmBQJjJ92kQDiy"
    b"iSQn4rhhK0hSwvqRdS5ZGedqFSwKhLIspaNUCK+lkiTLogxzI12lQpgKFiXPYT0zQY3keRzLLqsluWZJcgrXDLLYsCqlbCtisWKS2wq02G25BcUlh27FPIhL"
    b"HtuOQ0/cCjgwBq4CEV3Z0r4iCV1X9mqoUMaODjonXGZlHrr/764LZrBlzUhjLM7dilUjn8LyXFF0Zysf7EB5Y849fsE8dgWLvDsd7t+69xbiyLJaTxKwOE4n"
    b"CZTeFcfSueLIWpoeFT+wk8UxYnpSf5BwR/UtgMy+lh6x9rWLhl0tzxbDrEyac+FLwGFUbjIUY6+RwDkgz5FjTVs9F7wEMsYH9T/s016dDRkKsJwk8txyjsiz"
    b"w0YTPGeIPAds9I2IUXnFvvyqzvRSOdWWYSLPdFL9J7tRPZydqGuCbXg8qXexCUflFnX6WmWVMl2fEzbaKP28VQg1+qgeT4U+60xToD+rc4uj8oPSXJcbdflR"
    b"nQNGFQ7q8SflKdX4izrTUWWSOnytSp4qXJ8tRmWS+vtVnRlQbdKj1yVM3f2kjTLxGuD+e9RWMgZV5NTbk+pequ1BJZJSe1L/S6E9qPqiyp404DGomFNh3yk/"
    b"Qml6BSRMKrNU14O6QnE9qJBRWt+p51JYT/oKF4a+wq7XmaKoftGUgEFlgopajzsK6hcNlPTr3KRSqLqaKagnXaoU1NNJI8VhZZt6etaWPWbVvJTSsx5LlNKj"
    b"DjeV9LBwkD7r+FJJa/eoo4/aMFX0qHNAFT1roMxV9QIq6HExzqmC9towR4EKOuXzrB2mfJ50LRf5vN+fNGRwf68RBnm/uNfiUS+DplTwwpIvAkQhAf1iq1A2"
    b"Hwf9uKKbx3lxs+g3fZM77H6BGL5GIxb32jbX2CIG3GP7USN0fMFhvBd2Iu71c03xenEtYxGTIjqnzWKRcqM99QsexdsCaXGrVzb32qCL1Nii2xb3Al5fNRI5"
    b"Wxb3Ehabmxuu12XAFacXs+GS6xfBLGtu8RRuul6veK66vteIL82uIdbKoJGI28W/pdIYC4xSRyNceQvRwZ33/Ky95NLrdYa59sbF67j4vi6Q4vgCCnhY2D7X"
    b"uIYYcJ0VbsBhUfTcgWoCnjV4J8/Usjt5ppClvBbAWYCLMxWs+t3joM4B3VYBsUhecU5U2Qo4y27pUgNlgE150D7b8t0ggRaa4LDVf1pE9gIJ2B0UEPkSTUnQ"
    b"f5Ox0sFqisSXgIEmWH6sKJtsQn2jfBGo57IDdQDZf1ttg18z2nd236pTvrL7Fnnkl4y2y+bbaYBx1d6y8zr9QnZeVyhPq2la7+46fEvW5WjOHy6Xoz1/llyO"
    b"7fmz5HJ0UKb8+ZvkcgznL47LMZ6/L/4HQqFhzw=="
)

PREFIXES, INFIX_V, INFIX_C, SUFFIX_V, SUFFIX_C, MASSCODES = load_tables()

if __name__ == "__main__":
    raise SystemExit(main())
