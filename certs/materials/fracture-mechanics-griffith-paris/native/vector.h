/* Instantiated once per vector translation unit. All columns are aligned. */
static inline lanes status(lanes q, lanes capacity)
{
    return add(below(mul(constant(333), q), mul(constant(106), capacity)),
               below(mul(constant(355), q), mul(constant(113), capacity)));
}

void VECTOR_KERNEL(const inspections *restrict in, results *restrict out, size_t count)
{
    size_t i = 0;
    for (; i + WIDTH <= count; i += WIDTH) {
        const lanes s = load(in->col[S] + i);
        const lanes d = load(in->col[D] + i);
        const lanes a = load(in->col[A] + i);
        const lanes ac = load(in->col[AC] + i);
        const lanes y = load(in->col[YIELD] + i);
        const lanes strain = load(in->col[STRAIN] + i);
        const lanes capacity = load(in->col[TOUGHNESS2] + i);
        const lanes s2 = mul(s, s);
        const lanes d2 = mul(d, d);
        const lanes q = mul(s2, a);
        const lanes w = mul(s2, load(in->col[T] + i));
        const lanes left = mul(constant(10), s2);
        const lanes factor = add(constant(2), mul(constant(4), strain));
        const lanes right = mul(factor, mul(y, y));

        store(out->col[K_COEFF] + i, q);
        store(out->col[CAPACITY] + i, capacity);
        store(out->col[K_STATUS] + i, status(q, capacity));
        store(out->col[G_STATUS] + i, status(q, load(in->col[GRIFFITH] + i)));
        store(out->col[SSY_LEFT] + i, left);
        store(out->col[SSY_RIGHT] + i, right);
        store(out->col[LIFE_NUM] + i, mul(sub(ac, a), constant(10000000)));
        store(out->col[LIFE_DEN] + i, mul(mul(d2, d2), mul(a, ac)));
        store(out->col[WALL_COEFF] + i, w);
        store(out->col[WALL_STATUS] + i, status(w, capacity));
        store(out->col[SSY_PASS] + i, at_most(left, right));
    }
    scalar_tail(in, out, i, count);
}
