from functools import lru_cache

def exact(q):
    masks = [sum(1 << (k*x % q) for k in (1, 2, 3)) for x in range(1, q)]
    conflicts = [sum(1 << j for j, b in enumerate(masks) if a & b) for a in masks]
    @lru_cache(None)
    def opt(s):
        if not s:
            return 0
        vertices = (i for i in range(len(masks)) if s >> i & 1)
        i = max(vertices, key=lambda x: (s & conflicts[x]).bit_count())
        return max(opt(s & ~(1 << i)), 1 + opt(s & ~conflicts[i]))
    return opt((1 << len(masks)) - 1)

if __name__ == "__main__":
    for q, expected in ((7, 2), (13, 3), (23, 4), (37, 12), (43, 12)):
        value = exact(q)
        print(q, value)
        assert value == expected, (q, value, expected)
