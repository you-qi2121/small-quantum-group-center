"""Cominuscule filtration for integral BGG matrices in type C4.

The negative coefficient of the long terminal root is the primary grade.
Break ties by the numbers of horizontal and symmetric factors containing
that simple root. The shared routine checks monotonicity entry by entry
and verifies that the differential squares to zero before elimination.
"""
import b4_filtered as filtered
import c4_coefficients as b


def filtration(spaces, dot, weight, nested):
    outer = [b.simple(x)[3] for x in b.roots()]
    assert set(outer) == {0, 1}
    # In the A3 Levi refine by its first simple root.
    inner = [0 if o else b.simple(x)[0] for x, o in zip(b.roots(), outer)]

    def grade(wt, term):
        sym, hor, vert = term
        p = sum(outer[k] for k in hor)
        s = sum(outer[k] for k in sym)
        assert sum(outer[k] for k in vert) == -wt[3] + p + s
        base = (-wt[3], p, s)
        if not nested:
            return base
        return base + (-wt[0], sum(inner[k] for k in hor), sum(inner[k] for k in sym))

    return [[grade(dot(v, weight), t) for v, ts in space.items() for t in ts]
            for space in spaces]


def certify(engine, module, row, col, weight, ch, nested=False):
    degree = row - col
    spaces = [engine.blocks(row, col, weight, i, ch) for i in range(degree-1, degree+2)]
    F = filtration(spaces, engine.dot, weight, nested)
    dims = list(map(len, F))
    assert dims == b.chain_dimensions(ch, row, col, weight)
    inc, buffers, hashes = filtered.packed_columns(engine, spaces, weight, F)
    module.root_action.cache_clear()
    del spaces
    ranks, (free, removed, _) = filtered.reduce_packed(inc, buffers, F, nested=nested)
    # Independently compute the rank into the center using negative HH vanishing.
    chain = [0] * degree
    for x, m in ch.items():
        mu, i = b.dominant(x)
        if mu == weight and i < degree:
            chain[i] += m
    incoming = 0
    for n in chain:
        incoming = n - incoming
        assert incoming >= 0
    assert ranks[0] == incoming, (row, col, weight, ranks[0], incoming)
    mult = dims[1] - sum(ranks)
    assert mult == free - removed >= 0
    return dict(weight=list(weight), dimension=b.dimension(weight), chain_dimensions=dims,
                ranks=ranks, multiplicity=mult, matrix_sha256=hashes)
