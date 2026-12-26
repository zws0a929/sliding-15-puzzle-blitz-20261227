"""Sliding 15-puzzle: exact minimum moves for every board in the input file.

Method: A* search (bucket priority queue ordered by f, then larger g) with
an admissible heuristic that is the maximum of three additive pattern-database
bounds (the third reuses the first partition's tables on the transposed
board, a symmetry that fixes the blank's goal corner).  Each bound partitions the 15 tiles into three groups of five
([1..5],[6..10],[11..15] and [1,2,5,6,9],[3,4,7,8,12],[10,11,13,14,15]);
for each group a precomputed table gives, for the positions of its five
tiles plus the blank, the fewest moves of those tiles that bring them home.
The tables are stored as residuals over the group's Manhattan distance
(tables.txt: lzma-compressed, base64 text), so a bound is the board's total
Manhattan distance plus the sum of the three residuals.  The search is
exact: it expands boards in nondecreasing f = g + h order and stops only
when the solved board is taken from the queue, which proves no shorter
solution exists.
"""
import base64
import lzma
import os
import sys

# Neighbours of each cell (blank moves).
NEI = []
for _p in range(16):
    _r, _c = _p // 4, _p % 4
    _n = []
    if _r > 0:
        _n.append(_p - 4)
    if _r < 3:
        _n.append(_p + 4)
    if _c > 0:
        _n.append(_p - 1)
    if _c < 3:
        _n.append(_p + 1)
    NEI.append(tuple(_n))

GROUPS_D = ((1, 2, 3, 4, 5), (6, 7, 8, 9, 10), (11, 12, 13, 14, 15))
GROUPS_A = ((1, 2, 5, 6, 9), (3, 4, 7, 8, 12), (10, 11, 13, 14, 15))
# Transpose-symmetry partition: reuses the D tables on transposed positions.
GROUPS_T = ((1, 5, 9, 13, 2), (6, 10, 14, 3, 7), (11, 15, 4, 8, 12))
TRANSPOSE = tuple((p % 4) * 4 + p // 4 for p in range(16))

# Tile -> (group in D, index in D group, group in A, index in A group).
TG = [(0, 0, 0, 0, 0, 0)] * 16
for _gi, _g in enumerate(GROUPS_D):
    for _i, _t in enumerate(_g):
        TG[_t] = [_gi, _i, 0, 0, 0, 0]
for _gi, _g in enumerate(GROUPS_A):
    for _i, _t in enumerate(_g):
        TG[_t][2] = _gi
        TG[_t][3] = _i
for _gi, _g in enumerate(GROUPS_T):
    for _i, _t in enumerate(_g):
        TG[_t][4] = _gi
        TG[_t][5] = _i
TG = [tuple(_x) for _x in TG]

# MD[t][p] = Manhattan distance of tile t sitting at cell p.
MD = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    _gr, _gc = (_t - 1) // 4, (_t - 1) % 4
    for _p in range(16):
        MD[_t][_p] = abs(_gr - _p // 4) + abs(_gc - _p % 4)

# Chunk tables for the rank of the first four tile positions of a group.
# For token positions p0..p4 (five tiles) plus blank last, the table index
# is sum_i c_i * W_i with c_i = p_i - #(earlier positions below p_i) and
# W = (360360, 24024, 1716, 132, 11, 1).  The first four terms and the used
# mask depend only on the low four nibbles, precomputed here for all keys.
CH_R = [0] * 65536
CH_M = [0] * 65536
for _p0 in range(16):
    for _p1 in range(16):
        if _p1 == _p0:
            continue
        _r1 = _p0 * 360360 + (_p1 - (_p0 < _p1)) * 24024
        _m1 = (1 << _p0) | (1 << _p1)
        for _p2 in range(16):
            if _m1 & (1 << _p2):
                continue
            _r2 = _r1 + (_p2 - (_m1 & ((1 << _p2) - 1)).bit_count()) * 1716
            _m2 = _m1 | (1 << _p2)
            _base = _p0 | (_p1 << 4) | (_p2 << 8)
            for _p3 in range(16):
                if _m2 & (1 << _p3):
                    continue
                _key = _base | (_p3 << 12)
                CH_R[_key] = _r2 + (_p3 - (_m2 & ((1 << _p3) - 1)).bit_count()) * 132
                CH_M[_key] = _m2 | (1 << _p3)


_TABLE_SIZE = 5765760  # P(16, 6): five tiles plus blank, rank indexed


def load_tables():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "tables.txt"), "rb") as fh:
        raw = lzma.decompress(base64.b64decode(b"".join(fh.read().split())))
    return [raw[i * _TABLE_SIZE:(i + 1) * _TABLE_SIZE] for i in range(6)]


TABLES = load_tables()
TD0, TD1, TD2, TA0, TA1, TA2 = TABLES


def solve(board):
    """Exact minimum number of slides for one board (list of 16 ints)."""
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    # P: nibble t-1 = position of tile t.  For partition D the three groups
    # are consecutive tiles, so group g's packed positions are P >> 20g.
    P = 0
    for t in range(1, 16):
        P |= pos[t] << (4 * (t - 1))
    manh = 0
    for t in range(1, 16):
        manh += MD[t][pos[t]]
    # pkA: packed positions for partition A groups (20 bits each).
    # masksD/masksA: 16-bit tile-position mask per group, packed.
    # AsD/AsA: table-index base A per group (23 bits each); the full index
    # is A + c where c = blank - #(group tiles before the blank).
    pkA = 0
    masksD = 0
    masksA = 0
    AsD = 0
    AsA = 0
    for gi, g in enumerate(GROUPS_D):
        m = 0
        for t in g:
            m |= 1 << pos[t]
        masksD |= m << (16 * gi)
        pk = (P >> (20 * gi)) & 1048575
        key = pk & 65535
        q = (pk >> 16) & 15
        AsD |= (CH_R[key] + (q - (CH_M[key] & ((1 << q) - 1)).bit_count()) * 11) << (23 * gi)
    for gi, g in enumerate(GROUPS_A):
        pk = 0
        m = 0
        for i, t in enumerate(g):
            pk |= pos[t] << (4 * i)
            m |= 1 << pos[t]
        pkA |= pk << (20 * gi)
        masksA |= m << (16 * gi)
        key = pk & 65535
        q = (pk >> 16) & 15
        AsA |= (CH_R[key] + (q - (CH_M[key] & ((1 << q) - 1)).bit_count()) * 11) << (23 * gi)
    pkT = 0
    masksT = 0
    AsT = 0
    for gi, g in enumerate(GROUPS_T):
        pk = 0
        m = 0
        for i, t in enumerate(g):
            tp = TRANSPOSE[pos[t]]
            pk |= tp << (4 * i)
            m |= 1 << tp
        pkT |= pk << (20 * gi)
        masksT |= m << (16 * gi)
        key = pk & 65535
        q = (pk >> 16) & 15
        AsT |= (CH_R[key] + (q - (CH_M[key] & ((1 << q) - 1)).bit_count()) * 11) << (23 * gi)
    code = 0
    for i, t in enumerate(board):
        code |= t << (4 * i)
    blank = pos[0]

    m = (1 << blank) - 1
    rd = (TD0[(AsD & 8388607) + blank - ((masksD & 65535) & m).bit_count()]
          + TD1[((AsD >> 23) & 8388607) + blank - (((masksD >> 16) & 65535) & m).bit_count()]
          + TD2[((AsD >> 46) & 8388607) + blank - (((masksD >> 32) & 65535) & m).bit_count()])
    ra = (TA0[(AsA & 8388607) + blank - ((masksA & 65535) & m).bit_count()]
          + TA1[((AsA >> 23) & 8388607) + blank - (((masksA >> 16) & 65535) & m).bit_count()]
          + TA2[((AsA >> 46) & 8388607) + blank - (((masksA >> 32) & 65535) & m).bit_count()])
    tb = TRANSPOSE[blank]
    m = (1 << tb) - 1
    rt = (TD0[(AsT & 8388607) + tb - ((masksT & 65535) & m).bit_count()]
          + TD1[((AsT >> 23) & 8388607) + tb - (((masksT >> 16) & 65535) & m).bit_count()]
          + TD2[((AsT >> 46) & 8388607) + tb - (((masksT >> 32) & 65535) & m).bit_count()])
    h = manh + max(rd, ra, rt)
    if h == 0:
        return 0
    # Node storage in parallel lists; buckets keyed by f * 64 - g give
    # A* order (nondecreasing f, larger g first within one f).
    codes = [code]
    blanks = [blank]
    Ps = [P]
    pkAs = [pkA]
    mDs = [masksD]
    mAs = [masksA]
    aDs = [AsD]
    aAs = [AsA]
    manhs = [manh]
    gs = [0]
    pkTs = [pkT]
    mTs = [masksT]
    aTs = [AsT]
    buckets = [[] for _ in range(8192)]
    cur = h * 64
    buckets[cur].append(0)
    best = {code: 0}
    best_get = best.get
    chr_ = CH_R
    chm = CH_M
    tg = TG
    md = MD
    nei = NEI
    td0, td1, td2, ta0, ta1, ta2 = TD0, TD1, TD2, TA0, TA1, TA2
    codes_a = codes.append
    blanks_a = blanks.append
    ps_a = Ps.append
    pkas_a = pkAs.append
    mds_a = mDs.append
    mas_a = mAs.append
    ads_a = aDs.append
    aas_a = aAs.append
    manhs_a = manhs.append
    gs_a = gs.append
    pkts_a = pkTs.append
    mts_a = mTs.append
    ats_a = aTs.append
    transp = TRANSPOSE

    while True:
        while not buckets[cur]:
            cur += 1
        nid = buckets[cur].pop()
        g = gs[nid]
        code = codes[nid]
        if best_get(code, 999) < g:
            continue
        if (cur + g) // 64 == g:  # f == g, so h == 0: solved, and optimal
            return g
        ng = g + 1
        blank = blanks[nid]
        P = Ps[nid]
        pkA = pkAs[nid]
        masksD = mDs[nid]
        masksA = mAs[nid]
        AsD = aDs[nid]
        AsA = aAs[nid]
        manh = manhs[nid]
        pkT = pkTs[nid]
        masksT = mTs[nid]
        AsT = aTs[nid]
        for nb in nei[blank]:
            t = (code >> (4 * nb)) & 15
            ncode = code + (t << (4 * blank)) - (t << (4 * nb))
            if best_get(ncode, 999) <= ng:
                continue
            delta = blank - nb
            nP = P + (delta << (4 * (t - 1)))
            nmanh = manh + md[t][blank] - md[t][nb]
            gi, ti, gj, tj, gk, tk = tg[t]
            # Partition D group containing t: recompute its index base.
            pk = (nP >> (20 * gi)) & 1048575
            key = pk & 65535
            q = (pk >> 16) & 15
            na = chr_[key] + (q - (chm[key] & ((1 << q) - 1)).bit_count()) * 11
            nAsD = AsD + ((na - ((AsD >> (23 * gi)) & 8388607)) << (23 * gi))
            nm = ((masksD >> (16 * gi)) & 65535) ^ ((1 << nb) | (1 << blank))
            nmasksD = masksD + ((nm - ((masksD >> (16 * gi)) & 65535)) << (16 * gi))
            # Partition A group containing t.
            npkA = pkA + (delta << (20 * gj + 4 * tj))
            pk = (npkA >> (20 * gj)) & 1048575
            key = pk & 65535
            q = (pk >> 16) & 15
            na = chr_[key] + (q - (chm[key] & ((1 << q) - 1)).bit_count()) * 11
            nAsA = AsA + ((na - ((AsA >> (23 * gj)) & 8388607)) << (23 * gj))
            nm = ((masksA >> (16 * gj)) & 65535) ^ ((1 << nb) | (1 << blank))
            nmasksA = masksA + ((nm - ((masksA >> (16 * gj)) & 65535)) << (16 * gj))
            tb = transp[blank]
            tnb = transp[nb]
            npkT = pkT + ((tb - tnb) << (20 * gk + 4 * tk))
            pk = (npkT >> (20 * gk)) & 1048575
            key = pk & 65535
            q = (pk >> 16) & 15
            na = chr_[key] + (q - (chm[key] & ((1 << q) - 1)).bit_count()) * 11
            nAsT = AsT + ((na - ((AsT >> (23 * gk)) & 8388607)) << (23 * gk))
            nm = ((masksT >> (16 * gk)) & 65535) ^ ((1 << tnb) | (1 << tb))
            nmasksT = masksT + ((nm - ((masksT >> (16 * gk)) & 65535)) << (16 * gk))
            m = (1 << nb) - 1
            rd = (td0[(nAsD & 8388607) + nb - ((nmasksD & 65535) & m).bit_count()]
                  + td1[((nAsD >> 23) & 8388607) + nb - (((nmasksD >> 16) & 65535) & m).bit_count()]
                  + td2[((nAsD >> 46) & 8388607) + nb - (((nmasksD >> 32) & 65535) & m).bit_count()])
            ra = (ta0[(nAsA & 8388607) + nb - ((nmasksA & 65535) & m).bit_count()]
                  + ta1[((nAsA >> 23) & 8388607) + nb - (((nmasksA >> 16) & 65535) & m).bit_count()]
                  + ta2[((nAsA >> 46) & 8388607) + nb - (((nmasksA >> 32) & 65535) & m).bit_count()])
            m = (1 << tnb) - 1
            rt = (td0[(nAsT & 8388607) + tnb - ((nmasksT & 65535) & m).bit_count()]
                  + td1[((nAsT >> 23) & 8388607) + tnb - (((nmasksT >> 16) & 65535) & m).bit_count()]
                  + td2[((nAsT >> 46) & 8388607) + tnb - (((nmasksT >> 32) & 65535) & m).bit_count()])
            nh = nmanh + max(rd, ra, rt)
            best[ncode] = ng
            codes_a(ncode)
            blanks_a(nb)
            ps_a(nP)
            pkas_a(npkA)
            mds_a(nmasksD)
            mas_a(nmasksA)
            ads_a(nAsD)
            aas_a(nAsA)
            manhs_a(nmanh)
            gs_a(ng)
            pkts_a(npkT)
            mts_a(nmasksT)
            ats_a(nAsT)
            key = (ng + nh) * 64 - ng
            buckets[key].append(len(codes) - 1)
            if key < cur:
                cur = key



def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = [n for n in sorted(os.listdir(in_dir)) if n.endswith(".in")]
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        name = "stdin.in"
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    answers = []
    for i in range(0, len(nums) - 15, 16):
        answers.append(str(solve(nums[i:i + 16])))
    text = "\n".join(answers) + ("\n" if answers else "")
    if names:
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.chmod(out_path, 0o644)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
