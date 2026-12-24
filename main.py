import os
from functools import reduce
from operator import or_


def solve_instance(u, raw_subs):
    bc = int.bit_count
    full = (1 << u) - 1
    union = 0
    seen = set()
    for s in raw_subs:
        if s:
            if s == full:
                return 1
            union |= s
            seen.add(s)
    if union != full:
        return -1

    subs = list(seen)
    rem = full
    forced = 0

    # Fixpoint exact reduction: forced subsets, dominated subsets, dominated elements
    while rem:
        unique = {m for s in subs if (m := s & rem)}
        if rem in unique:
            return forced + 1

        ordered = sorted(unique, key=bc, reverse=True)
        subs = []
        for s in ordered:
            for t in subs:
                if (s & t) == s:
                    break
            else:
                subs.append(s)

        cov = [0] * u
        for si, s in enumerate(subs):
            bit = 1 << si
            tmp = s
            while tmp:
                lsb = tmp & -tmp
                tmp ^= lsb
                cov[lsb.bit_length() - 1] |= bit

        forced_mask = 0
        rt = rem
        while rt:
            lsb = rt & -rt
            rt ^= lsb
            c = cov[lsb.bit_length() - 1]
            if not c:
                return -1
            if not (c & (c - 1)):
                forced_mask |= c

        if forced_mask:
            while forced_mask:
                lsb = forced_mask & -forced_mask
                forced_mask ^= lsb
                rem &= ~subs[lsb.bit_length() - 1]
                forced += 1
            continue

        pairs = []
        rt = rem
        while rt:
            lsb = rt & -rt
            rt ^= lsb
            ci = cov[lsb.bit_length() - 1]
            pairs.append((bc(ci), lsb, ci))
        pairs.sort()
        kept = []
        drop = 0
        for _, ebit, ci in pairs:
            for kc in kept:
                if (kc & ci) == kc:
                    drop |= ebit
                    break
            else:
                kept.append(ci)
        if drop:
            rem &= ~drop
            continue
        break

    if not rem:
        return forced

    # Compact remaining elements to bits 0..n-1
    e_to_i = [0] * u
    ei = 0
    rt = rem
    while rt:
        lsb = rt & -rt
        rt ^= lsb
        e_to_i[lsb.bit_length() - 1] = ei
        ei += 1
    n = ei
    m = len(subs)

    csubs = [0] * m
    cov = [0] * n
    for si, s in enumerate(subs):
        bit = 1 << si
        cs = 0
        tmp = s
        while tmp:
            lsb = tmp & -tmp
            tmp ^= lsb
            idx = e_to_i[lsb.bit_length() - 1]
            cs |= 1 << idx
            cov[idx] |= bit
        csubs[si] = cs

    # Admissible lower bound: max(top-k capacity bound, greedy packing bound)
    cap_lb = 0
    acc = 0
    for s in csubs:
        acc += bc(s)
        cap_lb += 1
        if acc >= n:
            break

    used = 0
    pack_lb = 0
    for ce in sorted(cov, key=bc):
        if not (ce & used):
            used |= ce
            pack_lb += 1

    lb = cap_lb if cap_lb > pack_lb else pack_lb
    if lb < 2:
        lb = 2

    all_rem = (1 << n) - 1
    all_allowed = (1 << m) - 1
    sub_bits = [1 << i for i in range(m)]
    init_aids = list(range(m))

    # Incremental beam frontier (width 48) used solely as a fast exact-verified
    # witness for the current budget before running exact DFS.
    beam_w = 48
    states = (all_rem,)
    cur_depth = 0

    def advance_beam(target_depth):
        nonlocal states, cur_depth
        while cur_depth < target_depth:
            cur_depth += 1
            nxt = set()
            is_target = cur_depth >= lb
            for r in states:
                c = cov[(r & -r).bit_length() - 1]
                while c:
                    sb = c & -c
                    c ^= sb
                    nr = r & ~csubs[sb.bit_length() - 1]
                    if not nr:
                        if is_target:
                            return True
                    else:
                        nxt.add(nr)
            if not nxt:
                return False
            if len(nxt) > beam_w:
                states = sorted(nxt, key=bc)[:beam_w]
            else:
                states = nxt
        return False

    def dfs(r, need, allowed, aids):
        while True:
            if not r:
                return True
            if not need:
                return False
            if need == 1:
                c = cov[(r & -r).bit_length() - 1] & allowed
                while c:
                    lsb = c & -c
                    c ^= lsb
                    if (csubs[lsb.bit_length() - 1] & r) == r:
                        return True
                return False

            rc = bc(r)
            ms_list = []
            naids = []
            for si in aids:
                if allowed & sub_bits[si]:
                    ms = csubs[si] & r
                    if ms:
                        ms_list.append(ms)
                        naids.append(si)
            if not ms_list or reduce(or_, ms_list) != r:
                return False
            na = len(naids)
            if na <= need:
                return True

            gains = sorted(map(bc, ms_list), reverse=True)
            tp = sum(gains[:need - 1])
            if tp + gains[need - 1] < rc:
                return False

            # Any subset with gain < min_g cannot belong to any need-cover of r
            mg = rc - tp
            if gains[-1] < mg:
                dead = 0
                kept = []
                for si, ms in zip(naids, ms_list):
                    if bc(ms) < mg:
                        dead |= sub_bits[si]
                    else:
                        kept.append(si)
                if not kept:
                    return False
                allowed ^= dead
                aids = kept
            else:
                aids = naids

            # MRV element selection with iterative unit propagation
            best_cov = 0
            best_cnt = m + 1
            tmp = r
            while tmp:
                b = tmp & -tmp
                tmp ^= b
                c = cov[b.bit_length() - 1] & allowed
                cnt = bc(c)
                if not cnt:
                    return False
                if cnt == 1:
                    r &= ~csubs[c.bit_length() - 1]
                    allowed ^= c
                    need -= 1
                    best_cnt = 1
                    break
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_cov = c
            if best_cnt == 1:
                continue
            break

        b = best_cov
        if best_cnt == 2:
            l1 = b & -b
            l2 = b ^ l1
            s1 = csubs[l1.bit_length() - 1]
            s2 = csubs[l2.bit_length() - 1]
            if bc(s2 & r) > bc(s1 & r):
                cands = ((l2, s2), (l1, s1))
            else:
                cands = ((l1, s1), (l2, s2))
        else:
            cl = []
            while b:
                lsb = b & -b
                b ^= lsb
                s = csubs[lsb.bit_length() - 1]
                cl.append((bc(s & r), lsb, s))
            cl.sort(reverse=True)
            cands = [(lsb, s) for _, lsb, s in cl]

        if need == 2:
            for lsb, s in cands:
                r2 = r & ~s
                if not r2:
                    return True
                allowed ^= lsb
                c2 = cov[(r2 & -r2).bit_length() - 1] & allowed
                while c2:
                    k2 = c2 & -c2
                    c2 ^= k2
                    if (csubs[k2.bit_length() - 1] & r2) == r2:
                        return True
            return False

        for lsb, s in cands:
            allowed ^= lsb
            if dfs(r & ~s, need - 1, allowed, aids):
                return True
        return False

    for bud in range(lb, n + 1):
        if advance_beam(bud):
            return forced + bud
        if dfs(all_rem, bud, all_allowed, init_aids):
            return forced + bud
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    files = os.listdir(in_dir)
    if not files:
        return
    fname = files[0]
    in_path = os.path.join(in_dir, fname)
    stem = fname[:-3] if fname.endswith(".in") else fname
    out_path = os.path.join(out_dir, stem + ".out")

    with open(in_path, "rb") as f:
        data = f.read().split()

    it = iter(map(int, data))
    t = next(it)
    out = []
    for _ in range(t):
        u = next(it)
        m = next(it)
        raw_subs = []
        for _ in range(m):
            k = next(it)
            mask = 0
            for _ in range(k):
                mask |= 1 << next(it)
            raw_subs.append(mask)
        out.append(str(solve_instance(u, raw_subs)))

    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "wb") as f:
        f.write(("\n".join(out) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
