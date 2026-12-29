/* Advance the two basis states one layer at a time, coefficient by coefficient. */
typedef struct { Q v[4][5]; int degree; } Cell;

static Cell bloch_identity(void) {
    Cell cell = {.degree = 0};
    for (int j = 0; j < 4; j++)
        for (int i = 0; i <= 4; i++)
            cell.v[j][i] = qi(i == 0 && (j == 0 || j == 3));
    return cell;
}

static void bloch_step(Cell *t, bool layer, Q value, Q spring) {
    t->degree++;
    for (int i = t->degree; i >= 0; i--) {
        for (int j = 0; j < 2; j++) {
            Q u = t->v[j][i], f = t->v[j+2][i];
            Q shifted = i ? t->v[j][i-1] : qi(0);
            if (layer) {
                t->v[j+2][i] = u;
                t->v[j][i] = sub(sub(mul(add(qi(2), value), u), shifted), f);
            } else {
                f = sub(f, mul(value, shifted));
                t->v[j+2][i] = f;
                t->v[j][i] = add(u, divq(f, spring));
            }
        }
    }
}

static void bloch_dispersion(const Cell *t, Q *trace) {
    int n = t->degree;
    for (int s = 0; s <= 2*n; s++) {
        Q coefficient = qi(0);
        for (int i = 0; i <= n; i++) {
            int j = s-i;
            if (j < 0 || j > n) continue;
            Q diag = mul(t->v[0][i], t->v[3][j]);
            Q off = mul(t->v[1][i], t->v[2][j]);
            coefficient = add(coefficient, sub(diag, off));
        }
        require(eq(coefficient, qi(s == 0)), "non-unit determinant polynomial");
    }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j <= n; j++) emit(t->v[i][j]);
    emit_int(1);
    for (int i = 0; i <= n; i++) {
        trace[i] = add(t->v[0][i], t->v[3][i]);
        emit(trace[i]);
    }
}

static Q bloch_eval(const Q *p, int n, Q x) {
    Q a = p[n];
    while (n > 0) a = add(mul(x, a), p[--n]);
    return a;
}

static Q bloch_norm(const Q *p) {
    Q s = qi(0);
    for (int i = 0; i < 4; i++) s = add(s, mul(p[i], p[i]));
    return s;
}

static void bloch_power(const Q *m, Q tr, int n) {
    Q two = qi(2), four = qi(4), disc = sub(mul(tr, tr), four);
    int region = cmp(disc, qi(0));
    emit(tr);
    emit(disc);
    emit_int(region);
    Q p[4] = {qi(1), qi(0), qi(0), qi(1)};
    Q u = qi(1), prev = qi(0);
    Q factor = sub(tr.n < 0 ? neg(tr) : tr, qi(1)), growth = qi(1);
    for (int i = 0; i < n; i++) {
        for (int row = 0; row <= 2; row += 2) {
            Q a = p[row], b = p[row+1];
            p[row] = add(mul(a, m[0]), mul(b, m[2]));
            p[row+1] = add(mul(a, m[1]), mul(b, m[3]));
        }
        if (i > 0) {
            Q next = sub(mul(tr, u), prev);
            prev = u;
            u = next;
            if (region > 0) growth = mul(growth, factor);
        }
    }
    require(eq(sub(mul(p[0], p[3]), mul(p[1], p[2])), qi(1)), "power determinant");
    for (int i = 0; i < 4; i++) {
        Q diagonal = i == 0 || i == 3 ? prev : qi(0);
        require(eq(p[i], sub(mul(u, m[i]), diagonal)), "Chebyshev mismatch");
        emit(p[i]);
    }
    Q norm = bloch_norm(p), excess = sub(bloch_norm(m), two);
    Q trn = add(p[0], p[3]), u2 = mul(u, u);
    require(eq(norm, add(two, mul(excess, u2))), "Frobenius identity");
    require(eq(mul(trn, trn), add(four, mul(disc, u2))), "trace identity");
    Q bound;
    if (region > 0) {
        bound = add(two, mul(excess, mul(growth, growth)));
        require(excess.n > 0 && cmp(norm, bound) >= 0, "insufficient gap growth");
    } else if (region < 0) {
        bound = sub(two, divq(mul(four, excess), disc));
        require(cmp(norm, bound) <= 0, "unbounded passband");
    } else {
        bound = add(two, mul(excess, qi(n*n)));
        require(eq(norm, bound), "bad edge growth");
    }
    emit(u);
    emit(prev);
    emit(norm);
    emit(bound);
    emit(divq(four, add(two, norm)));
}

static void bloch_record(const char *tag) {
    Cell t = bloch_identity();
    bool layer = !strcmp(tag, "layers");
    if (layer) {
        int count = take_int(1, 4);
        for (int i = 0; i < 4; i++) {
            Q v = take();
            if (i < count) bloch_step(&t, true, v, qi(1));
            else require(v.n == 0, "layer padding");
        }
    } else {
        Q m[4];
        for (int i = 0; i < 4; i++) {
            m[i] = take();
            require(m[i].n > 0, "nonpositive mass or stiffness");
        }
        for (int i = 0; i < 2; i++) bloch_step(&t, false, m[i], m[i+2]);
    }
    Q x = take(), trace[5];
    if (!strcmp(tag, "gap")) {
        Q y = take();
        bloch_dispersion(&t, trace);
        require(x.n > 0 && cmp(x, y) <= 0 && trace[2].n > 0, "gap order");
        require(eq(bloch_eval(trace, 2, x), qi(-2)) &&
                eq(bloch_eval(trace, 2, y), qi(-2)) &&
                eq(add(x, y), neg(divq(trace[1], trace[2]))), "gap edges");
        emit(sub(y, x));
        emit(bloch_eval(trace, 2, divq(add(x,y), qi(2))));
        emit(add(x, y));
    } else {
        require(layer || x.n >= 0, "negative squared frequency");
        int n = take_int(1, 64);
        bloch_dispersion(&t, trace);
        Q m[4];
        for (int j = 0; j < 4; j++) m[j] = bloch_eval(t.v[j], t.degree, x);
        bloch_power(m, add(m[0], m[3]), n);
    }
}
