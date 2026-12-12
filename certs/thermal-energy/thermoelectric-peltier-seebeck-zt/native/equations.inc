void FUNCTION(const inputs *in, outputs *out, size_t first, size_t end) {
    size_t j = first;
    for (; j + WIDTH <= end; j += WIDTH) {
        const word s = READ(S), r = READ(R), k = READ(K), i = READ(I);
        const word tc = READ(TC), dt = READ(DT), th = add(tc, dt);
        const word p = READ(P), q = READ(Q);

        /* Qc and electrical input share a scale, hence form the COP directly. */
        const word peltier = twice(mul(mul(s, tc), i));
        const word joule = mul(r, square(i));
        const word leak = twice(mul(k, dt));
        WRITE(QC, sub(sub(peltier, joule), leak));
        WRITE(WORK, twice(add(mul(mul(s, dt), i), joule)));
        WRITE(BEST_COP_N, sub(mul(p, tc), mul(q, th)));
        WRITE(BEST_COP_D, mul(dt, add(p, q)));

        /* At matched load I = S ΔT / (2R). No ratios are rounded. */
        const word rk = mul(r, k), ss = square(s);
        WRITE(POWER_N, square(mul(s, dt)));
        WRITE(POWER_D, mul(broadcast(400), r));
        WRITE(MATCHED_ETA_N, twice(mul(ss, dt)));
        WRITE(MATCHED_ETA_D, add(mul(ss, sub(twice(twice(th)), dt)),
                                 mul(broadcast(8), rk)));
        WRITE(BEST_ETA_N, mul(dt, sub(p, q)));
        WRITE(BEST_ETA_D, add(mul(p, th), mul(q, tc)));
        /* Both optimum claims require a zero residual. */
        WRITE(SQUARE_GAP, sub(mul(twice(rk), sub(square(p), square(q))),
                              mul(mul(ss, square(q)), add(th, tc))));

        /* Parallel conduction and series resistance, with denominator x*y. */
        const word a = READ(A), b = READ(B), c = READ(C), d = READ(D);
        const word x = READ(X), y = READ(Y);
        const word thermal = add(mul(square(a), x), mul(square(c), y));
        const word electrical = add(mul(square(b), y), mul(square(d), x));
        const word kr = mul(thermal, electrical), xy = mul(x, y);
        const word optimum = square(add(mul(a, b), mul(c, d)));
        WRITE(KR_N, kr);
        WRITE(KR_D, xy);
        WRITE(OPTIMUM, optimum);
        WRITE(EXCESS, sub(kr, mul(xy, optimum)));
    }
#if WIDTH > 1
    if (j < end) scalar(in, out, j, end);
#endif
}
