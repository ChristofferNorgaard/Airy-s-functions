#include <stdio.h>
#include <stdlib.h>
#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>
#include <flint/profiler.h>
#include <math.h>

#define max(a,b)             \
({                           \
    __typeof__ (a) _a = (a); \
    __typeof__ (b) _b = (b); \
    _a > _b ? _a : _b;       \
})

#define min(a,b)             \
({                           \
    __typeof__ (a) _a = (a); \
    __typeof__ (b) _b = (b); \
    _a < _b ? _a : _b;       \
})

void asymp_neg(FILE *f, arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
    arb_t eps, sqrtpi, nx1_4, factor, sin_c, pi_4, cos_c, P, Q, Ai_i, Bi_i, x2, eps2, P_a, Q_a, P_p, Q_p, ai_ref, ai_dif;
    arb_init(eps);
    arb_init(sqrtpi);
    arb_init(nx1_4);
    arb_init(factor);
    arb_init(sin_c);
    arb_init(pi_4);
    arb_init(cos_c);
    arb_init(P);
    arb_init(Q);
    arb_init(Ai_i);
    arb_init(Bi_i);
    arb_init(x2);
    arb_init(eps2);
    arb_init(P_a);
    arb_init(Q_a);
    arb_init(P_p);
    arb_init(Q_p);
    arb_init(ai_ref);
    arb_init(ai_dif);
    arb_hypgeom_airy(ai_ref, NULL, NULL, NULL, x, prec);

    arb_t c12, c12_1, c12_5, c12_7, c12_11, c12_13, c12_17, c10368s_1, c2s_1, c2s_3;
    arb_init(c12);
    arb_init(c12_1);
    arb_init(c12_5);
    arb_init(c12_7);
    arb_init(c12_11);
    arb_init(c12_13);
    arb_init(c12_17);
    arb_init(c10368s_1);
    arb_init(c2s_1);
    arb_init(c2s_3);

    // eps = 2/3 |x|^(3/2)
    arb_abs(eps, x);
    arb_pow_ui(eps, eps, 3UL, prec);
    arb_root_ui(eps, eps, 2UL, prec); 
    arb_mul_ui(eps, eps, 2UL, prec);
    arb_div_ui(eps, eps, 3UL, prec);
    
    //sqrt pi
    arb_const_sqrt_pi(sqrtpi, prec);

    // factor = 1 / (sqrtpi * (-1)^1/4)
    arb_inv(factor, sqrtpi, prec);
    arb_neg(nx1_4, x);
    arb_root_ui(nx1_4, nx1_4, 4UL, prec);
    arb_div(factor, factor, nx1_4, prec);

    //printf("Factor: "); arb_printd(factor, 25); printf("\n");
    // sin_c = sin(eps - pi/4) cos_c = cos(eps - pi/4) 
    arb_const_pi(pi_4, prec);
    arb_div_ui(pi_4, pi_4, 4UL, prec);
    arb_sub(sin_c, eps, pi_4, prec);
    arb_sin_cos(sin_c, cos_c, sin_c, prec); // sets sin_c = sin(sin_c); cos_c = cos(sin_c); 
    // printf("Sin c: "); arb_printd(sin_c, 25); printf("\n");
    // printf("Cos c: "); arb_printd(cos_c, 25); printf("\n");

    // P_0 = 1, Q_0 = 5/(72z)
    arb_set_ui(P, 1UL);
    arb_inv(Q, eps, prec);
    arb_mul_ui(Q, Q, 5UL, prec);
    arb_div_ui(Q, Q, 72UL, prec);

    // Adding sin_c*Q + cos_c*P to Ai for 0, place, not that factor is multiplied in the end only, so Ai_i is only intermediate
    arb_mul(Ai_i, sin_c, Q, prec);
    arb_addmul(Ai_i, cos_c, P, prec);
    arb_mul(Ai, factor, Ai_i, prec);
    // Adding -sin_c*P + cos_c*Q to Bi for 0, place, not that factor is multiplied in the end only, so Bi_i is only intermediate
    arb_mul(Bi_i, cos_c, Q, prec);
    arb_submul(Bi_i, sin_c, P, prec);
    arb_mul(Bi, factor, Bi_i, prec);

    // x2 = x^2
    arb_pow_ui(eps2, eps, 2UL, prec);

    //printf("P before: "); arb_printd(P, 25); printf("\n");
    //printf("Q before: "); arb_printd(Q, 25); printf("\n");
    arb_abs(P_a, P);
    arb_abs(Q_a, Q);
    for(ulong s = 0; s < n; s++){
        arb_set(P_p, P_a);
        arb_set(Q_p, Q_a);
        // c12 = 12UL*s
        arb_set_ui(c12, s);
        arb_mul_ui(c12, c12, 12UL, prec);
        // c12 + x
        arb_add_ui(c12_1, c12, 1UL, prec);
        arb_add_ui(c12_5, c12, 5UL, prec);
        arb_add_ui(c12_7, c12, 7UL, prec);
        arb_add_ui(c12_11, c12, 11UL, prec);
        arb_add_ui(c12_13, c12, 13UL, prec);
        arb_add_ui(c12_17, c12, 17UL, prec);
        // c2s_1 = 2s + 1, c2_s3 = 2s + 3
        arb_set_ui(c2s_1, s);
        arb_mul_ui(c2s_1, c2s_1, 2UL, prec);
        arb_add_ui(c2s_3, c2s_1, 3UL, prec);
        arb_add_ui(c2s_1, c2s_1, 1UL, prec);
        // 10368 * (s + 1)
        arb_set_ui(c10368s_1, s);
        arb_add_ui(c10368s_1, c10368s_1, 1UL, prec);
        arb_mul_ui(c10368s_1, c10368s_1, 10368UL, prec);

        // P_s+1 = P_s * (P_s+1 / P_s)
        arb_neg(P, P);
        arb_mul(P, P, c12_1, prec);
        arb_mul(P, P, c12_5, prec);
        arb_mul(P, P, c12_7, prec);
        arb_mul(P, P, c12_11, prec);
        arb_div(P, P, c10368s_1, prec);
        arb_div(P, P, c2s_1, prec);
        arb_div(P, P, eps2, prec);
        //printf("P at %ld: ", s); arb_printd(P, 25); printf("\n");
        // Q_s+1 = Q_s * (Q_s+1 / Q_s)
        arb_neg(Q, Q);
        arb_mul(Q, Q, c12_7, prec);
        arb_mul(Q, Q, c12_11, prec);
        arb_mul(Q, Q, c12_13, prec);
        arb_mul(Q, Q, c12_17, prec);
        arb_div(Q, Q, c10368s_1, prec);
        arb_div(Q, Q, c2s_3, prec);
        arb_div(Q, Q, eps2, prec);
        //printf("Q at %ld: ", s); arb_printd(Q, 25); printf("\n");

        arb_abs(P_a, P);
        arb_abs(Q_a, Q);

        arb_mul(Ai_i, sin_c, Q, prec);
        arb_addmul(Ai_i, cos_c, P, prec);
        arb_addmul(Ai, factor, Ai_i, prec);

        arb_mul(Bi_i, cos_c, Q, prec);
        arb_submul(Bi_i, sin_c, P, prec);
        arb_addmul(Bi, factor, Bi_i, prec);

        arb_sub(ai_dif, Ai, ai_ref, prec);
        arb_abs(ai_dif, ai_dif);
        fprintf(f, "%ld,", s);
        arb_fprintn(f, ai_dif, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, "\n");
    }

    arb_clear(eps);
    arb_clear(sqrtpi);
    arb_clear(nx1_4);
    arb_clear(factor);
    arb_clear(sin_c);
    arb_clear(pi_4);
    arb_clear(cos_c);
    arb_clear(P);
    arb_clear(Q);
    arb_clear(Ai_i);
    arb_clear(Bi_i);
    arb_clear(x2);
    arb_clear(eps2);
    arb_clear(P_a);
    arb_clear(Q_a);
    arb_clear(P_p);
    arb_clear(Q_p);
    arb_clear(c12);
    arb_clear(c12_1);
    arb_clear(c12_5);
    arb_clear(c12_7);
    arb_clear(c12_11);
    arb_clear(c12_13);
    arb_clear(c12_17);
    arb_clear(c10368s_1);
    arb_clear(c2s_1);
    arb_clear(c2s_3);
}

int main() {
    slong n = 10000;
    ulong prec = 256; // Set working precision in bits
                             //
    arb_t x, ai_asymp, bi_asymp;
    // Initialize arb variables
    arb_init(x);
    arb_init(ai_asymp);
    arb_init(bi_asymp);
    arb_set_si(x, -10);

    FILE *f = fopen("err10.dat", "w");
    asymp_neg(f, ai_asymp, bi_asymp, x, 100, prec);
    fclose(f);

    arb_set_si(x, -20);
    f = fopen("err20.dat", "w");
    asymp_neg(f, ai_asymp, bi_asymp, x, 100, prec);
    fclose(f);
    // Clean up
    arb_clear(x);
    arb_clear(ai_asymp);
    flint_cleanup();

    return 0;
}
