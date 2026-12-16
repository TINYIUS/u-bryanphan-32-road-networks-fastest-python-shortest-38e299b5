"""32 Road Networks: fastest multi-source shortest paths.

For each map we need only the number of reachable nodes and the sum of
their shortest distances from the nearest hub, so every solver below
accumulates those two numbers as nodes are settled and never builds
paths.  Three exact Dijkstra variants are chosen per map:

* dense small maps (more roads than node pairs): keep only the cheapest
  road of each parallel bundle in a matrix, then settle nodes by
  scanning for the nearest unsettled one (the scans are C loops);
* maps whose longest road is at most 256: Dial's bucket Dijkstra.
  Pending distances always lie in a window of that width, so a circular
  array of buckets replaces the heap.  A bytearray flag per bucket lets
  bytes.find (a C scan) jump over empty distance levels; if the levels
  turn out sparse (a long chain of long roads) the run aborts early and
  the heap solver redoes the map;
* everything else: binary-heap Dijkstra.

Roads are packed into single integers, node << 20 | length (lengths are
at most 10**6 < 2**20), and heap entries are distance << 13 | node
(nodes are below 5000 < 2**13), so comparisons and unpacking stay cheap.
Self-loops can never shorten a distance and are dropped while reading.
"""

try:
    # The C accelerator heapq itself uses.  Importing heapq would compile
    # heapq.py on every run (the sandbox filesystem is read-only), which
    # the rules price at about 0.01 s; this loads no Python source.
    from _heapq import heappop, heappush, heapify
except ImportError:  # pragma: no cover - CPython always ships _heapq
    from heapq import heappop, heappush, heapify

try:
    # posix is already loaded by the interpreter; importing os would
    # compile os.py for the sake of one listdir call.
    from posix import listdir
except ImportError:  # pragma: no cover - the graders run Linux
    from os import listdir

INF = 1 << 60  # larger than any possible distance (4999 * 10**6)


def heap_solve(adj, n, hubs):
    """Multi-source Dijkstra over packed adjacency lists."""
    dist = [INF] * n
    heap = list(hubs)  # every hub starts at distance 0, so the entry
    for s in hubs:     # for hub s is just s itself (0 << 13 | s)
        dist[s] = 0
    heapify(heap)
    pop = heappop
    push = heappush
    count = 0
    total = 0
    while heap:
        entry = pop(heap)
        d = entry >> 13
        v = entry & 8191
        if d != dist[v]:
            continue  # outdated entry; v was settled more cheaply
        count += 1
        total += d
        if count == n:
            break  # everything settled; the rest of the heap is stale
        for road in adj[v]:
            to = road >> 20
            nd = d + (road & 1048575)
            if nd < dist[to]:
                dist[to] = nd
                push(heap, nd << 13 | to)
    return count, total


def dial_solve(adj, n, hubs, longest):
    """Dial's bucket Dijkstra for maps with short roads.

    Returns (count, total), or None if the distance levels are so sparse
    that the heap solver would be faster, in which case the caller
    redoes the map with heap_solve.
    """
    width = longest + 1
    buckets = [[] for _ in range(width)]
    flags = bytearray(width)  # flags[i] == 1 while bucket i is non-empty
    dist = [INF] * n
    for s in hubs:
        dist[s] = 0
        buckets[0].append(s)
    flags[0] = 1
    find = flags.find
    count = 0
    total = 0
    dcur = 0  # distance of the bucket being processed
    idx = 0   # its index: dcur % width, tracked to avoid the modulo
    while True:
        bucket = buckets[idx]
        if bucket:
            while bucket:
                v = bucket.pop()
                if dist[v] != dcur:
                    continue  # outdated entry, as in the heap solver
                count += 1
                total += dcur
                for road in adj[v]:
                    to = road >> 20
                    w = road & 1048575
                    nd = dcur + w
                    if nd < dist[to]:
                        dist[to] = nd
                        j = idx + w
                        if j >= width:
                            j -= width
                        buckets[j].append(to)
                        flags[j] = 1
            flags[idx] = 0
            if count == n:
                break
        # Jump to the next non-empty bucket.  Pending distances lie in
        # (dcur, dcur + longest], so the next flagged bucket clockwise
        # from idx holds exactly the next distance level.
        nxt = find(1, idx + 1)
        if nxt < 0:
            nxt = find(1, 0, idx + 1)
            if nxt < 0:
                break  # nothing pending: the rest is unreachable
            dcur += nxt - idx + width
        else:
            dcur += nxt - idx
        idx = nxt
        if dcur > 8192 + (count << 6):
            # Levels are sparse (e.g. a chain of long roads): bucket
            # bookkeeping is no longer paying for itself.
            return None
    return count, total


def matrix_solve(a, p, end, n, hubs):
    """Dijkstra for dense small maps, deduplicating parallel roads.

    mat[u][v] keeps only the cheapest road from u to v.  best[] mirrors
    dist[] but settled nodes are blanked to INF there, so min()/index()
    (C scans over at most a few hundred entries) pick the next node.
    A settled node can never be improved afterwards: any later distance
    is at least the current settling distance, which is at least every
    settled distance, so no separate settled set is needed.
    """
    mat = [[INF] * n for _ in range(n)]
    it = iter(a[p:end])
    for u, v, w in zip(it, it, it):
        if u != v and w < mat[u][v]:
            mat[u][v] = w
    dist = [INF] * n
    best = [INF] * n
    for s in hubs:
        dist[s] = 0
        best[s] = 0
    count = 0
    total = 0
    for _ in range(n):
        d = min(best)
        if d == INF:
            break
        v = best.index(d)
        best[v] = INF
        count += 1
        total += d
        for to, w in enumerate(mat[v]):
            nd = d + w  # w == INF when there is no road v -> to
            if nd < dist[to]:
                dist[to] = nd
                best[to] = nd
    return count, total


def solve(data):
    """Parse the whole input and return the answer lines as text."""
    a = list(map(int, data.split()))
    p = 1
    out = []
    append = out.append
    for _ in range(a[0]):
        n = a[p]
        m = a[p + 1]
        s = a[p + 2]
        p += 3
        hubs = a[p:p + s]
        p += s
        end = p + 3 * m
        if s == n:
            count, total = n, 0  # every node is a hub
        elif m == 0:
            count, total = s, 0  # only the hubs are reachable
        elif m > n * n:
            count, total = matrix_solve(a, p, end, n, hubs)
        else:
            adj = [[] for _ in range(n)]
            it = iter(a[p:end])
            for u, v, w in zip(it, it, it):
                if u != v:
                    adj[u].append(v << 20 | w)
            longest = max(a[p + 2:end:3])
            result = None
            if longest <= 256:
                result = dial_solve(adj, n, hubs, longest)
            if result is None:
                result = heap_solve(adj, n, hubs)
            count, total = result
        append(f"{count} {total}")
        p = end
    return "\n".join(out) + "\n"


def main():
    name = listdir("/input")[0]  # the only file in /input is <id>.in
    with open("/input/" + name, "rb") as f:
        data = f.read()
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "wb") as f:
        f.write(solve(data).encode())


if __name__ == "__main__":
    main()
