/* Mechanisms have one hinge coordinate. Isotropic mixtures use Kelvin moduli. */
static Q elastic_positive(void) {
    Q value = take();
    require(value.n > 0, "positive geometry, modulus or fraction required");
    return value;
}

static void elastic_hinge(void) {
    int kind = take_int(-1, 1);
    Q c = elastic_positive();
    Q s = elastic_positive();
    Q h = elastic_positive();
    Q stiffness = elastic_positive();
    require(eq(add(mul(c, c), mul(s, s)), qi(1)), "invalid unit vector");

    Q x, y, a, b;
    if (!kind) {
        x = y = mul(mul(qi(2), h), add(c, s));
        a = b = divq(sub(c, s), add(c, s));
    } else {
        Q rise = mul(qi(kind), s);
        require(kind > 0 || cmp(h, mul(qi(2), s)) > 0, "intersecting ribs");
        x = mul(qi(2), c);
        y = mul(qi(2), add(h, rise));
        a = neg(divq(rise, c));
        b = divq(c, add(h, rise));
    }
    require(a.n && b.n, "stationary pitch");

    /* Independent normal loads rotate the hinge by rx and ry. */
    Q rx = divq(mul(mul(x, a), y), stiffness);
    Q ry = divq(mul(mul(y, b), x), stiffness);
    Q xx = mul(a, rx), yx = mul(b, rx), yy = mul(b, ry);
    require(xx.n > 0 && yy.n > 0 && eq(yx, mul(a, ry)), "invalid compliance");
    require(eq(mul(xx, yy), mul(yx, yx)), "compliance rank");
    Q nu = neg(divq(b, a));
    require(eq(mul(nu, xx), neg(yx)), "inconsistent transverse strain");
    if (kind == 0)
        require(eq(nu, qi(-1)), "square mechanism");
    else if (kind > 0)
        require(nu.n > 0, "convex sign");
    else
        require(nu.n < 0 && cmp(nu, qi(-2)) > 0, "re-entrant regime");

    emit(x);
    emit(y);
    emit(a);
    emit(b);
    emit(xx);
    emit(yx);
    emit(yy);
    emit(nu);
}

static bool elastic_stable(int d, Q nu) {
    return cmp(nu, qi(-1)) > 0 && cmp(nu, q(1, d-1)) < 0;
}

static Q elastic_shear_shift(int d, Q k, Q g) {
    Q denominator = add(k, mul(qi(2), g));
    if (d == 2) return divq(mul(g, k), denominator);
    Q numerator = add(mul(qi(9), k), mul(qi(8), g));
    return divq(mul(g, numerator), mul(qi(6), denominator));
}

/* For two phases the correction to Voigt is variance / (cross mean + shift). */
static void elastic_bounds(Q out[5], Q x, Q y, Q f, Q h, Q lower, Q upper) {
    Q cross = add(mul(f, y), mul(h, x));
    Q delta = sub(x, y);
    Q variance = mul(mul(f, h), mul(delta, delta));
    out[0] = divq(mul(x, y), cross);
    out[3] = add(mul(f, x), mul(h, y));
    out[1] = sub(out[3], divq(variance, add(cross, lower)));
    out[2] = sub(out[3], divq(variance, add(cross, upper)));
    out[4] = divq(add(out[0], out[3]), qi(2));
    for (int i = 0; i < 3; i++)
        require(cmp(out[i], out[i+1]) <= 0, "modulus bounds out of order");
    for (int i = 0; i < 5; i++) emit(out[i]);
}

static void elastic_spectrum(int d, Q k, Q g) {
    Q a = mul(qi(d), k), b = mul(qi(2), g);
    require(a.n > 0 && b.n > 0, "nonpositive stiffness");
    /* Project unit uniaxial stress onto volumetric and deviatoric tensors. */
    Q hydro = divq(q(1, d), a);
    Q lateral = sub(hydro, divq(q(1, d), b));
    Q axial = add(hydro, divq(q(d-1, d), b));
    Q nu = neg(divq(lateral, axial));
    require(elastic_stable(d, nu), "unstable isotropic pair");
    emit(a);
    emit(b);
    emit(nu);
}

static bool elastic_inside(Q x, const Q limits[5]) {
    return cmp(x, limits[1]) >= 0 && cmp(x, limits[2]) <= 0;
}

static void elastic_record(const char *tag) {
    if (!strcmp(tag, "hinge")) {
        elastic_hinge();
        return;
    }
    int d = take_int(2, 3);
    if (!strcmp(tag, "stable")) {
        Q nu = take();
        /* Avoid overflowing 2*nu before subtracting it from 1. */
        Q volume = sub(qi(1), nu);
        emit(d == 2 ? volume : sub(volume, nu));
        emit(add(qi(1), nu));
        emit_int(elastic_stable(d, nu));
        return;
    }
    require(!strcmp(tag, "mixture"), "unknown elasticity record");
    Q ka = elastic_positive();
    Q ga = elastic_positive();
    Q kb = elastic_positive();
    Q gb = elastic_positive();
    Q f = elastic_positive();
    Q h = elastic_positive();
    Q kt = elastic_positive();
    Q gt = elastic_positive();
    require(eq(add(f, h), qi(1)), "phase fractions must sum to one");

    Q kl = cmp(ka, kb) < 0 ? ka : kb, ku = cmp(ka, kb) < 0 ? kb : ka;
    Q gl = cmp(ga, gb) < 0 ? ga : gb, gu = cmp(ga, gb) < 0 ? gb : ga;
    Q bulk[5], shear[5], factor = q(2 * (d-1), d);
    elastic_bounds(bulk, ka, kb, f, h, mul(factor, gl), mul(factor, gu));
    elastic_bounds(shear, ga, gb, f, h, elastic_shear_shift(d, kl, gl),
                   elastic_shear_shift(d, ku, gu));
    elastic_spectrum(d, ka, ga);
    elastic_spectrum(d, kb, gb);
    for (int i = 0; i < 5; i++) elastic_spectrum(d, bulk[i], shear[i]);
    elastic_spectrum(d, kt, gt);
    emit_int(elastic_inside(kt, bulk));
    emit_int(elastic_inside(gt, shear));
}
