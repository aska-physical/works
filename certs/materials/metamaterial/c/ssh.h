/* Use the n by n Gram matrix D^T D, (Da)_j = v a_j + w a_{j+1}.
 * Its positive eigenvalues are the squares of the positive SSH energies. */
enum { SSH_MAX = 8, SSH_WALL_MAX = 12 };

static int ssh_variations(Q p[][SSH_MAX + 1], int n, Q energy, bool exact)
{
    Q z = mul(energy, energy);
    int previous = 1, count = 0;
    Q y = qi(1);
    for (int i = 1; i <= n; ++i) {
        y = p[i][i];
        for (int j = i - 1; j >= 0; --j)
            y = add(mul(z, y), p[i][j]);
        if (y.n != 0) {
            int sign = y.n > 0 ? 1 : -1;
            count += (previous != sign);
            previous = sign;
        }
    }
    require((y.n == 0) == exact, "SSH root endpoint");
    emit(y);
    emit_int(count);
    return count;
}

static void ssh_eigenvectors(Q v, Q w, int n, Q x)
{
    Q a[SSH_MAX], b[SSH_MAX], vv = mul(v, v), vw = mul(v, w);
    Q shift = sub(mul(x, x), vv);
    a[0] = qi(1);
    for (int j = 1; j < n; ++j) {
        Q diagonal = j == 1 ? shift : sub(shift, mul(w, w));
        Q last = j == 1 ? qi(0) : a[j - 2];
        a[j] = sub(divq(mul(diagonal, a[j - 1]), vw), last);
    }
    for (int sign = 1; sign >= -1; sign -= 2) {
        Q energy = sign == 1 ? x : neg(x);
        for (int i = 0; i < n; ++i) {
            Q next = i + 1 < n ? a[i + 1] : qi(0);
            Q da = add(mul(v, a[i]), mul(w, next));
            b[i] = divq(da, energy);
            Q db = add(mul(v, b[i]), i ? mul(w, b[i - 1]) : qi(0));
            require(eq(db, mul(energy, a[i])) && eq(da, mul(energy, b[i])),
                    "SSH eigenpair");
            emit(a[i]);
            emit(b[i]);
        }
    }
}

static void ssh_spectrum(Q v, Q w, int n, Q lo, Q hi)
{
    Q p[SSH_MAX + 1][SSH_MAX + 1];
    Q vv = mul(v, v), ww = mul(w, w), off2 = mul(vv, ww);
    Q det = qi(1);
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n; ++j)
            p[i][j] = qi(0);
    p[0][0] = qi(1);
    for (int i = 1; i <= n; ++i) {
        Q diag = i == 1 ? vv : add(vv, ww);
        det = neg(mul(det, vv));
        for (int j = 0; j <= i; ++j) {
            Q shifted = j ? p[i - 1][j - 1] : qi(0);
            Q value = sub(shifted, mul(diag, p[i - 1][j]));
            p[i][j] = i == 1 ? value : sub(value, mul(off2, p[i - 2][j]));
        }
    }
    require(det.n != 0 && eq(p[n][0], det), "SSH open determinant");
    for (int j = 0; j <= n; ++j)
        emit(p[n][j]);

    bool exact = eq(lo, hi);
    int a = ssh_variations(p, n, lo, exact);
    int b = ssh_variations(p, n, hi, exact);
    require(a == n - (int)exact && b == n - 1, "SSH inner energy");
    if (exact)
        ssh_eigenvectors(v, w, n, lo);
}

static void ssh_edges(Q v, Q w, int n, Q r)
{
    Q tail[SSH_MAX + 1];
    tail[0] = qi(1);
    for (int j = 1; j <= n; ++j) {
        tail[j] = mul(r, tail[j - 1]);
        require(add(mul(v, tail[j - 1]), mul(w, tail[j])).n == 0,
                "SSH edge recurrence");
    }
    emit(divq(qi(1), sub(qi(1), mul(r, r))));
    for (int i = 0; i < n; ++i) {
        emit(tail[i]);
        emit_int(0);
    }
    for (int i = n - 1; i >= 0; --i) {
        emit_int(0);
        emit(tail[i]);
    }

    Q leak = neg(mul(w, tail[n]));
    emit(leak);
    for (int s = 1; s >= -1; s -= 2) {
        Q energy = mul(qi(s), leak);
        bool nonzero = false;
        for (int i = 0; i < n; ++i) {
            Q a = tail[i], b = mul(qi(s), tail[n - 1 - i]);
            Q prev = i ? mul(qi(s), tail[n - i]) : qi(0);
            Q next = i + 1 < n ? tail[i + 1] : qi(0);
            Q da = add(mul(v, a), mul(w, next));
            Q db = add(mul(v, b), mul(w, prev));
            Q ra = sub(db, mul(energy, a)), rb = sub(da, mul(energy, b));
            emit(ra);
            emit(rb);
            nonzero |= ra.n != 0 || rb.n != 0;
        }
        require(nonzero == (n > 1), "SSH trial residual");
    }
}

static void ssh_wall(void)
{
    Q vl = take();
    Q wl = take();
    Q vr = take();
    Q wr = take();
    int n = take_int(1, SSH_WALL_MAX);
    require(wl.n > 0 && vr.n > 0 && cmp(vl, wl) > 0 && cmp(wr, vr) > 0,
            "wall phases");
    Q left = neg(divq(wl, vl)), right = neg(divq(vr, wr));
    require(eq(mul(vl, left), neg(wl)) && eq(mul(wr, right), neg(vr)),
            "wall tail identity");
    Q l2 = mul(left, left), r2 = mul(right, right);
    emit(left);
    emit(right);
    emit(divq(sub(qi(1), mul(l2, r2)), mul(sub(qi(1), l2), sub(qi(1), r2))));

    Q a[2 * SSH_WALL_MAX + 1];
    a[n] = qi(1);
    for (int i = 1; i <= n; ++i) {
        a[n - i] = mul(left, a[n - i + 1]);
        a[n + i] = mul(right, a[n + i - 1]);
    }
    for (int i = 0; i <= 2 * n; ++i) {
        emit(a[i]);
        if (i < 2 * n)
            emit_int(0);
    }
    /* All B amplitudes vanish, so all A residuals vanish identically. */
    emit_int(0);
    for (int i = 0; i < 2 * n; ++i) {
        Q v = i < n ? vl : vr, w = i < n ? wl : wr;
        Q b = add(mul(v, a[i]), mul(w, a[i + 1]));
        require(b.n == 0, "wall residual");
        emit(b);
        emit_int(0);
    }
}

static void ssh_record(const char *tag)
{
    if (!strcmp(tag, "wall")) {
        ssh_wall();
        return;
    }
    require(!strcmp(tag, "ssh"), "SSH tag");
    Q v = take();
    Q w = take();
    int n = take_int(1, SSH_MAX);
    Q lo = take();
    Q hi = take();
    require(v.n > 0 && w.n > 0 && lo.n > 0 && cmp(lo, hi) <= 0,
            "SSH parameters");
    Q h0 = add(v, w), hpi = sub(v, w), r = neg(divq(v, w));
    int parity = cmp(mul(h0, hpi), qi(0));
    int winding = eq(v, w) ? -1 : (int)(cmp(v, w) < 0);
    require(eq(mul(w, r), neg(v)) && (cmp(r, qi(-1)) > 0) == (winding == 1),
            "SSH root");
    emit(h0);
    emit(hpi);
    emit_int(parity);
    emit_int(winding);
    emit(mul(qi(2), hpi.n < 0 ? neg(hpi) : hpi));
    emit(mul(v, w));
    emit(r);
    ssh_spectrum(v, w, n, lo, hi);
    if (winding == 1)
        ssh_edges(v, w, n, r);
}
