#ifndef CALISTRA_SP3_GEGENBAUER_C11_H
#define CALISTRA_SP3_GEGENBAUER_C11_H

/* Used by both portable proofs after their interval arithmetic definitions.
 * The recurrence coefficients depend only on dimension and angular degree.
 * On [-1,1] the normalized Gegenbauer fourth derivative is bounded by its
 * endpoint value. Taylor enclosures use this bound for each interval. */
typedef struct {
    uint32_t dim, d_ang;
    DDI c1[129];
    DDI dk[129];
    DDI invD[129];
    Iv inv6;
    Iv inv24;
} GegTable;

static void init_geg_table(GegTable *gt, uint32_t dim, uint32_t d_ang) {
    gt->dim = dim;
    gt->d_ang = d_ang;
    DDI dm2 = ddi_pt((double)(dim - 2u));
    for (uint32_t k = 1u; k < d_ang; ++k) {
        DDI dk = ddi_pt((double)k);
        gt->dk[k] = dk;
        gt->c1[k] = ddi_add(ddi_mul(dk, ddi_pt(2.0)), dm2);
        ddi_div(ddi_pt(1.0), ddi_add(dk, dm2), &gt->invD[k]);
    }
    iv_div(iv_pt(1.0), iv_pt(6.0), &gt->inv6);
    iv_div(iv_pt(1.0), iv_pt(24.0), &gt->inv24);
}

static Iv compute_geg_m4_bound(uint32_t dim, uint32_t d_ang, const Iv *coeffs) {
    Iv m4B = iv_pt(0.0);
    Iv den4 = iv_mul(iv_mul(iv_pt((double)(dim - 1u)), iv_pt((double)(dim + 1u))),
                     iv_mul(iv_pt((double)(dim + 3u)), iv_pt((double)(dim + 5u))));
    for (uint32_t l = 4u; l <= d_ang; ++l) {
        Iv num = iv_mul(iv_mul(iv_pt((double)l), iv_pt((double)(l - 1u))),
                        iv_mul(iv_pt((double)(l - 2u)), iv_pt((double)(l - 3u))));
        num = iv_mul(num, iv_mul(iv_mul(iv_pt((double)(l + dim - 2u)), iv_pt((double)(l + dim - 1u))),
                                 iv_mul(iv_pt((double)(l + dim)), iv_pt((double)(l + dim + 1u)))));
        Iv p4; iv_div(num, den4, &p4);
        m4B = iv_add(m4B, iv_mul(iv_pt(iv_maxabs(coeffs[l])), p4));
    }
    return m4B;
}

static void eval_geg_basis_pt_ddi(const GegTable *gt, double mid, bool need_derivs,
                                  Iv *pIv, Iv *dpIv, Iv *d2Iv, Iv *d3Iv) {
    uint32_t d_ang = gt->d_ang;
    pIv[0] = iv_pt(1.0);
    if (need_derivs) { dpIv[0] = iv_pt(0.0); d2Iv[0] = iv_pt(0.0); d3Iv[0] = iv_pt(0.0); }
    if (d_ang == 0u) return;
    DDI mD = ddi_pt(mid);
    DDI p0 = ddi_pt(1.0), p1 = mD;
    pIv[1] = iv_pt(mid);
    if (!need_derivs) {
        for (uint32_t k = 1u; k < d_ang; ++k) {
            DDI p2 = ddi_mul(ddi_sub(ddi_mul(ddi_mul(gt->c1[k], mD), p1), ddi_mul(gt->dk[k], p0)), gt->invD[k]);
            pIv[k + 1u] = ddi_to_iv(p2);
            p0 = p1; p1 = p2;
        }
        return;
    }
    DDI dp0 = ddi_pt(0.0), dp1 = ddi_pt(1.0);
    DDI d20 = ddi_pt(0.0), d21 = ddi_pt(0.0);
    DDI d30 = ddi_pt(0.0), d31 = ddi_pt(0.0);
    dpIv[1] = iv_pt(1.0); d2Iv[1] = iv_pt(0.0); d3Iv[1] = iv_pt(0.0);
    for (uint32_t k = 1u; k < d_ang; ++k) {
        uint32_t l = k + 1u;
        DDI c1 = gt->c1[k], dk = gt->dk[k], invD = gt->invD[k];
        DDI p2 = ddi_mul(ddi_sub(ddi_mul(ddi_mul(c1, mD), p1), ddi_mul(dk, p0)), invD);
        DDI dp2 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(p1, ddi_mul(mD, dp1))), ddi_mul(dk, dp0)), invD);
        DDI d22 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(ddi_mul(ddi_pt(2.0), dp1), ddi_mul(mD, d21))), ddi_mul(dk, d20)), invD);
        DDI d32 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(ddi_mul(ddi_pt(3.0), d21), ddi_mul(mD, d31))), ddi_mul(dk, d30)), invD);
        pIv[l] = ddi_to_iv(p2);
        dpIv[l] = ddi_to_iv(dp2);
        d2Iv[l] = ddi_to_iv(d22);
        d3Iv[l] = ddi_to_iv(d32);
        p0 = p1; p1 = p2; dp0 = dp1; dp1 = dp2; d20 = d21; d21 = d22; d30 = d31; d31 = d32;
    }
}

static void eval_geg_contract_4(const GegTable *gt, const Iv *coeffs, Iv m4_bound, double h,
                                const Iv *pIv, const Iv *dpIv, const Iv *d2Iv, const Iv *d3Iv,
                                Iv *val_out, Iv *der_out) {
    uint32_t d_ang = gt->d_ang;
    if (h == 0.0 && !der_out) {
        Iv f0 = coeffs[0];
        for (uint32_t l = 1u; l <= d_ang; ++l) f0 = iv_add(f0, iv_mul(coeffs[l], pIv[l]));
        *val_out = f0;
        return;
    }
    Iv f0 = coeffs[0], f1 = iv_pt(0.0), f2 = iv_pt(0.0), f3 = iv_pt(0.0);
    for (uint32_t l = 1u; l <= d_ang; ++l) {
        f0 = iv_add(f0, iv_mul(coeffs[l], pIv[l]));
        f1 = iv_add(f1, iv_mul(coeffs[l], dpIv[l]));
        if (h > 0.0) {
            f2 = iv_add(f2, iv_mul(coeffs[l], d2Iv[l]));
            f3 = iv_add(f3, iv_mul(coeffs[l], d3Iv[l]));
        }
    }
    if (h == 0.0) {
        *val_out = f0;
        if (der_out) *der_out = f1;
        return;
    }
    double h2 = mul_hi(h, h);
    double h3 = mul_hi(h2, h);
    double h4 = mul_hi(h2, h2);
    Iv dx = iv_of(-h, h);
    Iv dx2 = iv_of(0.0, h2);
    Iv dx3 = iv_of(-h3, h3);
    Iv rVal = iv_mul(m4_bound, iv_mul(iv_of(0.0, h4), gt->inv24));
    Iv rDer = iv_mul(m4_bound, iv_mul(iv_of(0.0, h3), gt->inv6));
    Iv t01 = iv_add(f0, iv_mul(dx, f1));
    Iv t23 = iv_add(iv_mul(iv_scale(dx2, 0.5), f2), iv_mul(iv_mul(dx3, gt->inv6), f3));
    *val_out = iv_add(iv_add(t01, t23), iv_of(-rVal.hi, rVal.hi));
    if (der_out) {
        Iv d01 = iv_add(f1, iv_mul(dx, f2));
        Iv d2t = iv_mul(iv_scale(dx2, 0.5), f3);
        *der_out = iv_add(iv_add(d01, d2t), iv_of(-rDer.hi, rDer.hi));
    }
}

static void eval_geg_val_deriv_ddi(const GegTable *gt, const Iv *coeffs, Iv m4_bound,
                                   Iv thIv, Iv *val_out, Iv *der_out) {
    double mid = 0.5 * (thIv.lo + thIv.hi);
    double h1 = sub_hi(thIv.hi, mid), h2 = sub_hi(mid, thIv.lo);
    double h = (h1 > h2) ? h1 : h2;
    bool need_d = (h > 0.0) || (der_out != NULL);
    Iv pIv[129], dpIv[129], d2Iv[129], d3Iv[129];
    eval_geg_basis_pt_ddi(gt, mid, need_d, pIv, dpIv, d2Iv, d3Iv);
    eval_geg_contract_4(gt, coeffs, m4_bound, h, pIv, dpIv, d2Iv, d3Iv, val_out, der_out);
}

#endif
