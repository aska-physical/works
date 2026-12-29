/* Bar endpoints use integer chart coordinates with one denominator per cell.
   Only the fixture index comes from the stream. All array extents are fixed. */
enum { FR_MAX = 24 };
typedef struct { int a, b, t[3]; } FrBar;
typedef struct {
    int dim, vertices, periods, count, pinned, scale;
    int metric[3], points[4][3], lattice[3][3], pins[6];
    FrBar bars[FR_MAX];
} FrCell;

static FrCell fr_fixture(int id) {
    if (id <= 4) {
        FrCell f = {
            .dim=2, .vertices=4, .scale=1, .metric={1,1},
            .points={{0,0},{1,0},{1,1},{0,1}},
            .count=id+3, .pinned=3, .pins={0,1,3},
            .bars={{0,1,{0}}, {1,2,{0}}, {2,3,{0}}, {3,0,{0}},
                   {0,2,{0}}, {1,3,{0}}}
        };
        if (id == 4) {
            f.periods=2;
            f.count=8;
            f.pinned=0;
            f.lattice[0][0]=f.lattice[1][1]=2;
            for (int i=0; i<4; ++i) {
                f.bars[4+i]=f.bars[i];
                f.bars[4+i].t[i%2] = i<2 ? -1 : 1;
            }
        }
        return f;
    }
    if (id == 7)
        return (FrCell){
            .dim=2, .vertices=2, .periods=2, .count=3, .scale=5,
            .metric={1,1}, .points={{0,0},{0,10}},
            .lattice={{3,-6},{-3,-6}},
            .bars={{0,1,{0,0}},{0,1,{1,0}},{0,1,{0,1}}}
        };
    if (id == 8)
        return (FrCell){
            .dim=3, .vertices=4, .count=6, .pinned=6, .scale=1,
            .metric={1,1,1}, .points={{0,0,0},{1,0,0},{0,1,0},{0,0,1}},
            .pins={0,1,2,4,5,8},
            .bars={{0,1,{0}},{0,2,{0}},{0,3,{0}},{1,2,{0}},{1,3,{0}},{2,3,{0}}}
        };
    if (id == 9) {
        FrCell f = {
            .dim=3, .vertices=4, .periods=3, .scale=1, .metric={1,1,1},
            .points={{0,0,0},{0,1,1},{1,0,1},{1,1,0}},
            .lattice={{2,0,0},{0,2,0},{0,0,2}}
        };
        /* Two coordinates differ in each FCC pair, giving four images. */
        for (int i=0; i<4; ++i) for (int j=i+1; j<4; ++j)
            for (int mask=0; mask<4; ++mask) {
                FrBar b={i,j,{0}};
                int bit=2;
                for (int k=0; k<3; ++k) {
                    int diff=f.points[i][k]-f.points[j][k];
                    if (diff && (mask & bit)) b.t[k]=diff;
                    if (diff) bit/=2;
                }
                f.bars[f.count++]=b;
            }
        return f;
    }
    FrCell f = {
        .dim=2, .vertices=3, .periods=2, .count=6,
        .scale=id==6 ? 13 : 1, .metric={1,3},
        .points={{0,0},{2,0},{1,1}},
        .bars={{0,1,{0,0}},{0,2,{0,0}},{1,2,{0,0}},
               {0,1,{-1,0}},{0,2,{0,-1}},{1,2,{1,-1}}}
    };
    if (id==6) {
        f.points[1][0]=22;
        f.points[1][1]=8;
        f.points[2][0]=-1;
        f.points[2][1]=15;
    } else if (id>=10) {
        f.points[1][0]=8;
        f.points[1][1]=id==10 ? -1 : 1;
        f.points[2][0]=4;
        f.points[2][1]=id==10 ? 5 : 3;
    }
    int side=id==5 ? 4 : (id==6 ? 44 : 16);
    f.lattice[0][0]=side;
    f.lattice[1][0]=f.lattice[1][1]=side/2;
    return f;
}

typedef struct {
    Q a[FR_MAX][FR_MAX];
    int m, n, pivot[FR_MAX];
} FrMatrix;

/* Gauss–Jordan elimination, tracking signed pivot products for square blocks. */
static int fr_reduce(FrMatrix *r, Q *det) {
    Q product=qi(1);
    int rank=0;
    for (int j=0; j<r->n; ++j) {
        r->pivot[j]=-1;
        int p=r->m;
        while (p>rank && !r->a[p-1][j].n) --p;
        if (p==rank) continue;
        --p;
        if (p!=rank) {
            product=neg(product);
            for (int k=0; k<r->n; ++k) {
                Q t=r->a[rank][k];
                r->a[rank][k]=r->a[p][k];
                r->a[p][k]=t;
            }
        }
        Q pivot=r->a[rank][j];
        product=mul(product,pivot);
        for (int k=j; k<r->n; ++k)
            r->a[rank][k]=divq(r->a[rank][k],pivot);
        for (int i=0; i<r->m; ++i) {
            Q x=r->a[i][j];
            if (i==rank || !x.n) continue;
            for (int k=j; k<r->n; ++k)
                r->a[i][k]=sub(r->a[i][k],mul(x,r->a[rank][k]));
        }
        r->pivot[j]=rank++;
    }
    if (det) *det=rank==r->n ? product : qi(0);
    return rank;
}

static void fr_basis(const FrMatrix *original, const FrMatrix *r) {
    for (int j=0; j<r->n; ++j) {
        if (r->pivot[j]>=0) continue;
        Q u[FR_MAX];
        for (int i=0; i<r->n; ++i) {
            u[i]=r->pivot[i]<0 ? qi(i==j) : neg(r->a[r->pivot[i]][j]);
            emit(u[i]);
        }
        for (int i=0; i<r->m; ++i) {
            Q sum=qi(0);
            for (int k=0; k<r->n; ++k)
                sum=add(sum,mul(original->a[i][k],u[k]));
            require(!sum.n,"frame kernel residual");
        }
    }
}

static void fr_assemble(int id, const FrCell *f, FrMatrix *r, Q *dilation) {
    int d=f->dim, map[12];
    emit_int(d);
    emit_int(f->vertices);
    emit_int(f->periods);
    emit_int(f->count);
    emit_int(f->pinned);
    for (int i=0; i<d; ++i) emit_int(f->metric[i]);
    for (int i=0; i<f->vertices; ++i)
        for (int k=0; k<d; ++k) emit(q(f->points[i][k],f->scale));
    for (int i=0; i<f->periods; ++i)
        for (int k=0; k<d; ++k) emit(q(f->lattice[i][k],f->scale));
    int pin=0;
    r->m=f->count;
    r->n=0;
    for (int i=0; i<d*f->vertices; ++i) {
        if (pin<f->pinned && i==f->pins[pin]) {
            map[i]=-1;
            emit_int(i);
            ++pin;
        } else map[i]=r->n++;
    }
    require(pin==f->pinned,"frame pin count");
    for (int i=0; i<r->m; ++i) {
        const FrBar *b=&f->bars[i];
        emit_int(b->a);
        emit_int(b->b);
        for (int j=0; j<f->periods; ++j) emit_int(b->t[j]);
        for (int j=0; j<r->n; ++j) r->a[i][j]=qi(0);
        dilation[i]=qi(0);
        Q len2=qi(0);
        for (int k=0; k<d; ++k) {
            int shift=0;
            for (int j=0; j<f->periods; ++j) shift+=b->t[j]*f->lattice[j][k];
            Q v=q(f->points[b->b][k]-f->points[b->a][k]+shift,f->scale);
            Q coeff=mul(v,qi(f->metric[k]));
            len2=add(len2,mul(v,coeff));
            dilation[i]=add(dilation[i],mul(coeff,q(shift,f->scale)));
            int from=map[d*b->a+k], to=map[d*b->b+k];
            if (from>=0) r->a[i][from]=neg(coeff);
            if (to>=0) r->a[i][to]=coeff;
        }
        require(len2.n>0,"zero-length bar");
        if (id==5 || id==6)
            require(eq(len2,qi(4)),"Kagome bar length");
    }
}

static void fr_guest(int id, const FrMatrix *r, const Q *dilation) {
    int lines=0;
    for (int i=0; i<3; ++i) {
        bool equilibrated=true;
        for (int k=0; k<6; ++k)
            if (!eq(r->a[i][k],neg(r->a[i+3][k]))) equilibrated=false;
        lines+=equilibrated;
    }
    Q u[6]={qi(0),qi(0),qi(0),qi(2),qi(-3),qi(1)};
    Q strain=qi(0);
    if (id==6) {
        u[2]=q(-24,13);
        u[3]=q(22,13);
        u[4]=q(-45,13);
        u[5]=q(-1,13);
        strain=q(-12,11);
    }
    FrMatrix aug=*r;
    aug.n=7;
    for (int i=0; i<6; ++i) {
        aug.a[i][6]=dilation[i];
        Q s=mul(dilation[i],strain);
        for (int k=0; k<6; ++k) s=add(s,mul(r->a[i][k],u[k]));
        require(!s.n,"Guest motion residual");
    }
    int rank=fr_reduce(&aug,NULL);
    require(lines==(id==5 ? 3 : 0) && rank==4,"Guest motion or filament count");
    emit_int(lines);
    emit_int(rank);
    emit(strain);
    for (int i=0; i<6; ++i) emit(u[i]);
}

/* Winding of center + a*z + b/z on the unit circle. */
static int fr_ellipse(Q center, Q a, Q b) {
    Q radius=add(a,b);
    int pos=cmp(mul(radius,radius),mul(center,center));
    require(pos && !eq(a,b),"singular ellipse");
    return pos<0 ? 0 : cmp(mul(a,a),mul(b,b));
}

static void fr_winding(int id, const FrCell *f, const FrMatrix *r) {
    /* Split each of the three intercell rows into its two endpoints.
       Multilinearity gives eight constant determinants. */
    Q coeff[7];
    for (int i=0; i<7; ++i) coeff[i]=qi(0);
    for (int mask=0; mask<8; ++mask) {
        FrMatrix block=*r;
        int x=0, y=1;
        for (int i=3; i<6; ++i) {
            const FrBar *b=&f->bars[i];
            bool shifted=(mask & (1<<(i-3)))!=0;
            int erase=shifted ? b->a : b->b;
            block.a[i][2*erase]=block.a[i][2*erase+1]=qi(0);
            if (shifted) {
                x+=b->t[0];
                y+=b->t[1];
            }
        }
        static const int powers[7][2]={{0,0},{1,0},{-1,0},{0,1},{0,-1},{1,-1},{-1,1}};
        int p=0;
        while (p<7 && (powers[p][0]!=x || powers[p][1]!=y)) ++p;
        require(p<7,"unexpected Laurent support");
        Q det;
        fr_reduce(&block,&det);
        coeff[p]=add(coeff[p],det);
    }
    for (int i=0; i<7; ++i) emit(coeff[i]);
    Q a=coeff[0], b=coeff[1], c=coeff[2], d=coeff[3], e=coeff[4], h=coeff[5], g=coeff[6];
    Q x=add(b,c), y=add(d,e), z=add(h,g);
    require(eq(neg(a),add(x,add(y,z))) && eq(sub(c,b),sub(h,g))
            && eq(sub(d,e),sub(h,g)) && !eq(h,g),"Kagome translation identities");
    if (id==5) {
        require(!x.n && !y.n && !z.n,"regular Kagome nodal lines");
        return;
    }
    require(add(x,y).n && add(y,z).n && add(z,x).n,"extra Bloch zero");
    int n1=fr_ellipse(sub(a,y),sub(b,h),sub(c,g));
    int n2=fr_ellipse(sub(a,x),sub(d,g),sub(e,h));
    require(n1==0 && n2==(id==6 ? 0 : (id==10 ? -1 : 1)),"Kagome winding");
    emit_int(n1);
    emit_int(n2);
}

static void frame_record(const char *tag) {
    require(!strcmp(tag,"frame"),"unknown frame tag");
    int id=take_int(1,11);
    FrCell f=fr_fixture(id);
    FrMatrix c={0}, ct={0};
    Q dilation[FR_MAX];
    fr_assemble(id,&f,&c,dilation);
    ct.m=c.n;
    ct.n=c.m;
    for (int i=0; i<c.m; ++i)
        for (int j=0; j<c.n; ++j) ct.a[j][i]=c.a[i][j];
    FrMatrix r=c, rt=ct;
    int rank=fr_reduce(&r,NULL), dual=fr_reduce(&rt,NULL);
    int n0=c.n-rank, ns=c.m-dual;
    require(rank==dual && rank+n0==f.dim*f.vertices-f.pinned && rank+ns==f.count
            && n0-ns==f.dim*f.vertices-f.pinned-f.count,"frame index mismatch");
    if (id==5 || id==6)
        require(n0==ns && ns==(id==5 ? 3 : 2),"Kagome rank transition");
    emit_int(rank);
    emit_int(n0);
    emit_int(ns);
    emit_int(n0-ns);
    fr_basis(&c,&r);
    fr_basis(&ct,&rt);
    if (id==5 || id==6) fr_guest(id,&c,dilation);
    if (f.metric[1]==3) fr_winding(id,&f,&c);
}
