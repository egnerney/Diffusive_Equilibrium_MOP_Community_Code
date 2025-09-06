#include <cmath>
#include <iostream>
#include <algorithm>

// Define rk8 equivalent - double precision
typedef double rk8;

// Forward declarations
void gamma(rk8 x, rk8& ga);
void psi(rk8 x, rk8& ps);
void chgm(rk8 a, rk8 b, rk8 x, rk8& hg);
void chgu(rk8 a, rk8 b, rk8 x, rk8& hu, int& md);
void chgus(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chgul(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chgubi(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chguit(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);


// GAMMA subroutine translation
void gamma(rk8 x, rk8& ga) {
    // Array g with 26 elements
    rk8 g[26] = {
        1.0e+00,
        0.5772156649015329e+00,
        -0.6558780715202538e+00,
        -0.420026350340952e-01,
        0.1665386113822915e+00,
        -0.421977345555443e-01,
        -0.96219715278770e-02,
        0.72189432466630e-02,
        -0.11651675918591e-02,
        -0.2152416741149e-03,
        0.1280502823882e-03,
        -0.201348547807e-04,
        -0.12504934821e-05,
        0.11330272320e-05,
        -0.2056338417e-06,
        0.61160950e-08,
        0.50020075e-08,
        -0.11812746e-08,
        0.1043427e-09,
        0.77823e-11,
        -0.36968e-11,
        0.51e-12,
        -0.206e-13,
        -0.54e-14,
        0.14e-14,
        0.1e-15
    };
    
    rk8 gr;
    int k;
    int m;
    int m1;
    const rk8 pi = 3.141592653589793e+00;
    rk8 r;
    rk8 z;
    
    if (x == floor(x)) {
        if (0.0e+00 < x) {
            ga = 1.0e+00;
            m1 = static_cast<int>(x) - 1;
            for (k = 2; k <= m1; k++) {
                ga = ga * k;
            }
        } else {
            ga = 1.0e+300;
        }
    } else {
        if (1.0e+00 < std::abs(x)) {
            z = std::abs(x);
            m = static_cast<int>(z);
            r = 1.0e+00;
            for (k = 1; k <= m; k++) {
                r = r * (z - static_cast<rk8>(k));
            }
            z = z - static_cast<rk8>(m);
        } else {
            z = x;
        }
        
        gr = g[25];
        for (k = 25; k >= 1; k--) {
            gr = gr * z + g[k-1];
        }
        
        ga = 1.0e+00 / (gr * z);
        
        if (1.0e+00 < std::abs(x)) {
            ga = ga * r;
            if (x < 0.0e+00) {
                ga = -pi / (x * ga * std::sin(pi * x));
            }
        }
    }
}

// PSI subroutine translation
void psi(rk8 x, rk8& ps) {
    const rk8 a1 = -0.83333333333333333e-01;
    const rk8 a2 = 0.83333333333333333e-02;
    const rk8 a3 = -0.39682539682539683e-02;
    const rk8 a4 = 0.41666666666666667e-02;
    const rk8 a5 = -0.75757575757575758e-02;
    const rk8 a6 = 0.21092796092796093e-01;
    const rk8 a7 = -0.83333333333333333e-01;
    const rk8 a8 = 0.4432598039215686e+00;
    const rk8 el = 0.5772156649015329e+00;
    int k;
    int n;
    const rk8 pi = 3.141592653589793e+00;
    rk8 s;
    rk8 x2;
    rk8 xa;
    
    xa = std::abs(x);
    s = 0.0e+00;
    
    if (x == floor(x) && x <= 0.0e+00) {
        ps = 1.0e+300;
        return;
    } else if (xa == floor(xa)) {
        n = static_cast<int>(xa);
        for (k = 1; k <= n - 1; k++) {
            s = s + 1.0e+00 / static_cast<rk8>(k);
        }
        ps = -el + s;
    } else if (xa + 0.5e+00 == floor(xa + 0.5e+00)) {
        n = static_cast<int>(xa - 0.5e+00);
        for (k = 1; k <= n; k++) {
            s = s + 1.0e+00 / static_cast<rk8>(2 * k - 1);
        }
        ps = -el + 2.0e+00 * s - 1.386294361119891e+00;
    } else {
        if (xa < 10.0e+00) {
            n = 10 - static_cast<int>(xa);
            for (k = 0; k <= n - 1; k++) {
                s = s + 1.0e+00 / (xa + static_cast<rk8>(k));
            }
            xa = xa + static_cast<rk8>(n);
        }
        
        x2 = 1.0e+00 / (xa * xa);
        
        ps = std::log(xa) - 0.5e+00 / xa + x2 * (((((((
                 a8
          * x2 + a7)
          * x2 + a6)
          * x2 + a5)
          * x2 + a4)
          * x2 + a3)
          * x2 + a2)
          * x2 + a1);
        
        ps = ps - s;
    }
    
    if (x < 0.0e+00) {
        ps = ps - pi * std::cos(pi * x) / std::sin(pi * x) - 1.0e+00 / x;
    }
}

// CHGM subroutine translation
void chgm(rk8 a, rk8 b, rk8 x, rk8& hg) {
    rk8 a0;
    rk8 a1;
    int i;
    int j;
    int k;
    int la;
    int m;
    int n;
    int nl;
    rk8 pi;
    rk8 r;
    rk8 r1;
    rk8 r2;
    rk8 rg;
    rk8 sum1;
    rk8 sum2;
    rk8 ta;
    rk8 tb;
    rk8 tba;
    rk8 x0;
    rk8 xg;
    rk8 y0;
    rk8 y1;
    
    pi = 3.141592653589793e+00;
    a0 = a;
    a1 = a;
    x0 = x;
    hg = 0.0e+00;
    
    if (b == 0.0e+00 || b == -std::abs(static_cast<int>(b))) {
        hg = 1.0e+300;
    } else if (a == 0.0e+00 || x == 0.0e+00) {
        hg = 1.0e+00;
    } else if (a == -1.0e+00) {
        hg = 1.0e+00 - x / b;
    } else if (a == b) {
        hg = std::exp(x);
    } else if (a - b == 1.0e+00) {
        hg = (1.0e+00 + x / b) * std::exp(x);
    } else if (a == 1.0e+00 && b == 2.0e+00) {
        hg = (std::exp(x) - 1.0e+00) / x;
    } else if (a == static_cast<int>(a) && a < 0.0e+00) {
        m = static_cast<int>(-a);
        r = 1.0e+00;
        hg = 1.0e+00;
        for (k = 1; k <= m; k++) {
            r = r * (a + k - 1.0e+00) / k / (b + k - 1.0e+00) * x;
            hg = hg + r;
        }
    }
    
    if (hg != 0.0e+00) {
        return;
    }
    
    if (x < 0.0e+00) {
        a = b - a;
        a0 = a;
        x = std::abs(x);
    }
    
    if (a < 2.0e+00) {
        nl = 0;
    }
    
    if (2.0e+00 <= a) {
        nl = 1;
        la = static_cast<int>(a);
        a = a - la - 1.0e+00;
    }
    
    for (n = 0; n <= nl; n++) {
        if (2.0e+00 <= a0) {
            a = a + 1.0e+00;
        }
        
        if (x <= 30.0e+00 + std::abs(b) || a < 0.0e+00) {
            hg = 1.0e+00;
            rg = 1.0e+00;
            for (j = 1; j <= 500; j++) {
                rg = rg * (a + j - 1.0e+00) 
                   / (j * (b + j - 1.0e+00)) * x;
                hg = hg + rg;
                if (std::abs(rg / hg) < 1.0e-15) {
                    break;
                }
            }
        } else {
            gamma(a, ta);
            gamma(b, tb);
            xg = b - a;
            gamma(xg, tba);
            sum1 = 1.0e+00;
            sum2 = 1.0e+00;
            r1 = 1.0e+00;
            r2 = 1.0e+00;
            for (i = 1; i <= 8; i++) {
                r1 = -r1 * (a + i - 1.0e+00) * (a - b + i) / (x * i);
                r2 = -r2 * (b - a + i - 1.0e+00) * (a - i) / (x * i);
                sum1 = sum1 + r1;
                sum2 = sum2 + r2;
            }
            rk8 hg1 = tb / tba * std::pow(x, -a) * std::cos(pi * a) * sum1;
            rk8 hg2 = tb / ta * std::exp(x) * std::pow(x, a - b) * sum2;
            hg = hg1 + hg2;
        }
        
        if (n == 0) {
            y0 = hg;
        } else if (n == 1) {
            y1 = hg;
        }
    }
    
    if (2.0e+00 <= a0) {
        for (i = 1; i <= la - 1; i++) {
            hg = ((2.0e+00 * a - b + x) * y1 + (b - a) * y0) / a;
            y0 = y1;
            y1 = hg;
            a = a + 1.0e+00;
        }
    }
    
    if (x0 < 0.0e+00) {
        hg = hg * std::exp(x0);
    }
    
    a = a1;
    x = x0;
}

// CHGU main subroutine translation
void chgu(rk8 a, rk8 b, rk8 x, rk8& hu, int& md) {
    rk8 a00;
    rk8 aa;
    rk8 b00;
    bool bl1;
    bool bl2;
    bool bl3;
    bool bn;
    rk8 hu1;
    int id;
    int id1;
    bool il1;
    bool il2;
    bool il3;
    
    aa = a - b + 1.0e+00;
    il1 = a == static_cast<int>(a) && a <= 0.0e+00;
    il2 = aa == static_cast<int>(aa) && aa <= 0.0e+00;
    il3 = std::abs(a * (a - b + 1.0e+00)) / x <= 2.0e+00;
    bl1 = x <= 5.0e+00 || (x <= 10.0e+00 && a <= 2.0e+00);
    bl2 = (5.0e+00 < x && x <= 12.5e+00) && 
          (1.0e+00 <= a && a + 4.0e+00 <= b);
    bl3 = 12.5e+00 < x && 5.0e+00 <= a && a + 5.0e+00 <= b;
    bn = b == static_cast<int>(b) && b != 0.0e+00;
    id1 = -100;
    
    if (b != static_cast<int>(b)) {
        chgus(a, b, x, hu, id1);
        md = 1;
        if (6 <= id1) {
            return;
        }
        hu1 = hu;
    }
    
    if (il1 || il2 || il3) {
        chgul(a, b, x, hu, id);
        md = 2;
        if (6 <= id) {
            return;
        }
        if (id < id1) {
            md = 1;
            id = id1;
            hu = hu1;
        }
    }
    
    if (0.0e+00 <= a) {
        if (bn && (bl1 || bl2 || bl3)) {
            chgubi(a, b, x, hu, id);
            md = 3;
        } else {
            chguit(a, b, x, hu, id);
            md = 4;
        }
    } else {
        if (b <= a) {
            a00 = a;
            b00 = b;
            a = a - b + 1.0e+00;
            b = 2.0e+00 - b;
            chguit(a, b, x, hu, id);
            hu = std::pow(x, 1.0e+00 - b00) * hu;
            a = a00;
            b = b00;
            md = 4;
        } else if (bn && (!il1)) {
            chgubi(a, b, x, hu, id);
            md = 3;
        }
    }
    
    if (id < 6) {
        std::cout << " " << std::endl;
        std::cout << "CHGU - Warning!" << std::endl;
        std::cout << "  Accurate results were not obtained." << std::endl;
    }
}

// CHGUBI subroutine translation
void chgubi(rk8 a, rk8 b, rk8 x, rk8& hu, int& id) {
    rk8 a0;
    rk8 a1;
    rk8 a2;
    rk8 da1;
    rk8 da2 = 0.0;
    rk8 db1;
    rk8 db2 = 0.0;
    rk8 el;
    rk8 ga;
    rk8 ga1;
    rk8 h0;
    rk8 hm1;
    rk8 hm2;
    rk8 hm3;
    rk8 hmax;
    rk8 hmin;
    rk8 hu1;
    rk8 hu2;
    rk8 hw;
    int id1;
    int id2;
    int j;
    int k;
    int m;
    int n;
    rk8 ps;
    rk8 r;
    rk8 rn;
    rk8 rn1;
    rk8 s0;
    rk8 s1;
    rk8 s2;
    rk8 sa;
    rk8 sb;
    rk8 ua;
    rk8 ub;
    
    id = -100;
    el = 0.5772156649015329e+00;
    n = static_cast<int>(std::abs(b - 1));
    rn1 = 1.0e+00;
    rn = 1.0e+00;
    for (j = 1; j <= n; j++) {
        rn = rn * j;
        if (j == n - 1) {
            rn1 = rn;
        }
    }
    
    psi(a, ps);
    gamma(a, ga);
    
    if (0.0e+00 < b) {
        a0 = a;
        a1 = a - n;
        a2 = a1;
        gamma(a1, ga1);
        ua = std::pow(-1, n - 1) / (rn * ga1);
        ub = rn1 / ga * std::pow(x, -n);
    } else {
        a0 = a + n;
        a1 = a0;
        a2 = a;
        gamma(a1, ga1);
        ua = std::pow(-1, n - 1) / (rn * ga) * std::pow(x, n);
        ub = rn1 / ga1;
    }
    
    hm1 = 1.0e+00;
    r = 1.0e+00;
    hmax = 0.0e+00;
    hmin = 1.0e+300;
    h0 = 0.0e+00;  // Initialize h0
    
    for (k = 1; k <= 150; k++) {
        r = r * (a0 + k - 1.0e+00) * x / ((n + k) * k);
        hm1 = hm1 + r;
        hu1 = std::abs(hm1);
        hmax = std::max(hmax, hu1);
        hmin = std::min(hmin, hu1);
        if (std::abs(hm1 - h0) < std::abs(hm1) * 1.0e-15) {
            break;
        }
        h0 = hm1;
    }
    
    da1 = std::log10(hmax);
    if (hmin != 0.0e+00) {
        da2 = std::log10(hmin);
    }
    id = 15 - static_cast<int>(std::abs(da1 - da2));
    hm1 = hm1 * std::log(x);
    s0 = 0.0e+00;
    for (m = 1; m <= n; m++) {
        if (0.0e+00 <= b) {
            s0 = s0 - 1.0e+00 / m;
        } else {
            s0 = s0 + (1.0e+00 - a) / (m * (a + m - 1.0e+00));
        }
    }
    hm2 = ps + 2.0e+00 * el + s0;
    r = 1.0e+00;
    hmax = 0.0e+00;
    hmin = 1.0e+300;
    for (k = 1; k <= 150; k++) {
        s1 = 0.0e+00;
        s2 = 0.0e+00;
        if (0.0e+00 < b) {
            for (m = 1; m <= k; m++) {
                s1 = s1 - (m + 2.0e+00 * a - 2.0e+00) / (m * (m + a - 1.0e+00));
            }
            for (m = 1; m <= n; m++) {
                s2 = s2 + 1.0e+00 / (k + m);
            }
        } else {
            for (m = 1; m <= k + n; m++) {
                s1 = s1 + (1.0e+00 - a) / (m * (m + a - 1.0e+00));
            }
            for (m = 1; m <= k; m++) {
                s2 = s2 + 1.0e+00 / m;
            }
        }
        hw = 2.0e+00 * el + ps + s1 - s2;
        r = r * (a0 + k - 1.0e+00) * x / ((n + k) * k);
        hm2 = hm2 + r * hw;
        hu2 = std::abs(hm2);
        hmax = std::max(hmax, hu2);
        hmin = std::min(hmin, hu2);
        
        if (std::abs((hm2 - h0) / hm2) < 1.0e-15) {
            break;
        }
        
        h0 = hm2;
    }
    
    db1 = std::log10(hmax);
    if (hmin != 0.0e+00) {
        db2 = std::log10(hmin);
    }
    id1 = 15 - static_cast<int>(std::abs(db1 - db2));
    id = std::min(id, id1);
    
    if (n == 0) {
        hm3 = 0.0e+00;
    } else {
        hm3 = 1.0e+00;
    }
    
    r = 1.0e+00;
    for (k = 1; k <= n - 1; k++) {
        r = r * (a2 + k - 1.0e+00) / ((k - n) * k) * x;
        hm3 = hm3 + r;
    }
    
    sa = ua * (hm1 + hm2);
    sb = ub * hm3;
    hu = sa + sb;
    
    if (sa != 0.0e+00) {
        id1 = static_cast<int>(std::log10(std::abs(sa)));
    }
    
    if (hu != 0.0e+00) {
        id2 = static_cast<int>(std::log10(std::abs(hu)));
    }
    
    if (sa * sb < 0.0e+00) {
        id = id - std::abs(id1 - id2);
    }
}

// CHGUIT subroutine translation
void chguit(rk8 a, rk8 b, rk8 x, rk8& hu, int& id) {
    rk8 a1;
    rk8 b1;
    rk8 c;
    rk8 d;
    rk8 f1;
    rk8 f2;
    rk8 g;
    rk8 ga;
    rk8 hu0;
    rk8 hu1;
    rk8 hu2;
    int j;
    int k;
    int m;
    rk8 s;
    
    // Static arrays t and w
    static rk8 t[30] = {
        0.259597723012478e-01, 0.778093339495366e-01,
        0.129449135396945e+00, 0.180739964873425e+00,
        0.231543551376029e+00, 0.281722937423262e+00,
        0.331142848268448e+00, 0.379670056576798e+00,
        0.427173741583078e+00, 0.473525841761707e+00,
        0.518601400058570e+00, 0.562278900753945e+00,
        0.604440597048510e+00, 0.644972828489477e+00,
        0.683766327381356e+00, 0.720716513355730e+00,
        0.755723775306586e+00, 0.788693739932264e+00,
        0.819537526162146e+00, 0.848171984785930e+00,
        0.874519922646898e+00, 0.898510310810046e+00,
        0.920078476177628e+00, 0.939166276116423e+00,
        0.955722255839996e+00, 0.969701788765053e+00,
        0.981067201752598e+00, 0.989787895222222e+00,
        0.995840525118838e+00, 0.999210123227436e+00
    };
    
    static rk8 w[30] = {
        0.519078776312206e-01, 0.517679431749102e-01,
        0.514884515009810e-01, 0.510701560698557e-01,
        0.505141845325094e-01, 0.498220356905502e-01,
        0.489955754557568e-01, 0.480370318199712e-01,
        0.469489888489122e-01, 0.457343797161145e-01,
        0.443964787957872e-01, 0.429388928359356e-01,
        0.413655512355848e-01, 0.396806954523808e-01,
        0.378888675692434e-01, 0.359948980510845e-01,
        0.340038927249464e-01, 0.319212190192963e-01,
        0.297524915007890e-01, 0.275035567499248e-01,
        0.251804776215213e-01, 0.227895169439978e-01,
        0.203371207294572e-01, 0.178299010142074e-01,
        0.152746185967848e-01, 0.126781664768159e-01,
        0.100475571822880e-01, 0.738993116334531e-02,
        0.471272992695363e-02, 0.202681196887362e-02
    };
    
    rk8 t1;
    rk8 t2;
    rk8 t3;
    rk8 t4;
    
    id = 7;
    a1 = a - 1.0e+00;
    b1 = b - a - 1.0e+00;
    c = 12.0e+00 / x;
    
    hu0 = 0.0e+00;  // Initialize hu0
    
    for (m = 10; m <= 100; m += 5) {
        hu1 = 0.0e+00;
        g = 0.5e+00 * c / m;
        d = g;
        for (j = 1; j <= m; j++) {
            s = 0.0e+00;
            for (k = 1; k <= 30; k++) {
                t1 = d + g * t[k-1];
                t2 = d - g * t[k-1];
                f1 = std::exp(-x * t1) * std::pow(t1, a1) * std::pow(1.0e+00 + t1, b1);
                f2 = std::exp(-x * t2) * std::pow(t2, a1) * std::pow(1.0e+00 + t2, b1);
                s = s + w[k-1] * (f1 + f2);
            }
            hu1 = hu1 + s * g;
            d = d + 2.0e+00 * g;
        }
        
        if (std::abs(1.0e+00 - hu0 / hu1) < 1.0e-07) {
            break;
        }
        
        hu0 = hu1;
    }
    
    gamma(a, ga);
    hu1 = hu1 / ga;
    
    for (m = 2; m <= 10; m += 2) {
        hu2 = 0.0e+00;
        g = 0.5e+00 / m;
        d = g;
        for (j = 1; j <= m; j++) {
            s = 0.0e+00;
            for (k = 1; k <= 30; k++) {
                t1 = d + g * t[k-1];
                t2 = d - g * t[k-1];
                t3 = c / (1.0e+00 - t1);
                t4 = c / (1.0e+00 - t2);
                f1 = t3 * t3 / c * std::exp(-x * t3) * std::pow(t3, a1) * std::pow(1.0e+00 + t3, b1);
                f2 = t4 * t4 / c * std::exp(-x * t4) * std::pow(t4, a1) * std::pow(1.0e+00 + t4, b1);
                s = s + w[k-1] * (f1 + f2);
            }
            hu2 = hu2 + s * g;
            d = d + 2.0e+00 * g;
        }
        
        if (std::abs(1.0e+00 - hu0 / hu2) < 1.0e-07) {
            break;
        }
        
        hu0 = hu2;
    }
    
    gamma(a, ga);
    hu2 = hu2 / ga;
    hu = hu1 + hu2;
}

// CHGUL subroutine translation
void chgul(rk8 a, rk8 b, rk8 x, rk8& hu, int& id) {
    rk8 aa;
    bool il1;
    bool il2;
    int k;
    int nm;
    rk8 r;
    rk8 ra;
    rk8 r0;
    
    id = -100;
    aa = a - b + 1.0e+00;
    il1 = (a == static_cast<int>(a)) && (a <= 0.0e+00);
    il2 = (aa == static_cast<int>(aa)) && (aa <= 0.0e+00);
    
    if (il1 || il2) {
        if (il1) {
            nm = static_cast<int>(std::abs(a));
        }
        
        if (il2) {
            nm = static_cast<int>(std::abs(aa));
        }
        
        hu = 1.0e+00;
        r = 1.0e+00;
        for (k = 1; k <= nm; k++) {
            r = -r * (a + k - 1.0e+00) * (a - b + k) / (k * x);
            hu = hu + r;
        }
        hu = std::pow(x, -a) * hu;
        id = 10;
    } else {
        hu = 1.0e+00;
        r = 1.0e+00;
        r0 = 0.0e+00;  // Initialize r0
        for (k = 1; k <= 25; k++) {
            r = -r * (a + k - 1.0e+00) * (a - b + k) / (k * x);
            ra = std::abs(r);
            if ((5 < k && r0 <= ra) || ra < 1.0e-15) {
                break;
            }
            r0 = ra;
            hu = hu + r;
        }
        
        id = static_cast<int>(std::abs(std::log10(ra)));
        hu = std::pow(x, -a) * hu;
    }
}

// CHGUS subroutine translation
void chgus(rk8 a, rk8 b, rk8 x, rk8& hu, int& id) {
    rk8 d1;
    rk8 d2 = 0.0;
    rk8 ga;
    rk8 gab;
    rk8 gb;
    rk8 gb2;
    rk8 h0;
    rk8 hmax;
    rk8 hmin;
    rk8 hu0;
    rk8 hua;
    int j;
    rk8 pi;
    rk8 r1;
    rk8 r2;
    rk8 xg1;
    rk8 xg2;
    
    id = -100;
    pi = 3.141592653589793e+00;
    gamma(a, ga);
    gamma(b, gb);
    xg1 = 1.0e+00 + a - b;
    gamma(xg1, gab);
    xg2 = 2.0e+00 - b;
    gamma(xg2, gb2);
    hu0 = pi / std::sin(pi * b);
    r1 = hu0 / (gab * gb);
    r2 = hu0 * std::pow(x, 1.0e+00 - b) / (ga * gb2);
    hu = r1 - r2;
    hmax = 0.0e+00;
    hmin = 1.0e+300;
    h0 = 0.0e+00;  // Initialize h0
    
    for (j = 1; j <= 150; j++) {
        r1 = r1 * (a + j - 1.0e+00) / (j * (b + j - 1.0e+00)) * x;
        r2 = r2 * (a - b + j) / (j * (1.0e+00 - b + j)) * x;
        hu = hu + r1 - r2;
        hua = std::abs(hu);
        hmax = std::max(hmax, hua);
        hmin = std::min(hmin, hua);
        if (std::abs(hu - h0) < std::abs(hu) * 1.0e-15) {
            break;
        }
        h0 = hu;
    }
    
    d1 = std::log10(hmax);
    if (hmin != 0.0e+00) {
        d2 = std::log10(hmin);
    }
    id = 15 - static_cast<int>(std::abs(d1 - d2));
}
