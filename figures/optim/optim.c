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

void asymp_pos(ulong *n_done, ulong *ai_min_n, ulong *bi_min_n, arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
    arb_t eps, negeps, sqrtpi, x1_4, term1, term2, term3, Lp, Ln, Lp_a, Ln_a, Lp_p, Ln_p;
    arb_init(eps);
    arb_init(negeps);
    arb_init(sqrtpi);
    arb_init(x1_4);
    arb_init(term1);
    arb_init(term2);
    arb_init(term3);
    arb_init(Lp);
    arb_init(Ln);
    arb_init(Lp_a);
    arb_init(Ln_a);
    arb_init(Lp_p);
    arb_init(Ln_p);

    arb_t ai_min_diff, bi_min_diff, ai_diff, bi_diff, ai_ref, bi_ref;
    arb_init(ai_min_diff);
    arb_init(bi_min_diff);
    arb_init(ai_diff);
    arb_init(bi_diff);
    arb_init(ai_ref);
    arb_init(bi_ref);
    arb_hypgeom_airy(ai_ref, NULL, bi_ref, NULL, x, prec);
    arb_set_ui(ai_min_diff, 10000UL);
    arb_set_ui(bi_min_diff, 10000UL);
    
    //sqrt pi
    arb_const_sqrt_pi(sqrtpi, prec);

    // eps = 2/3 |x|^(3/2)
    arb_abs(eps, x);
    arb_pow_ui(eps, eps, 3UL, prec);
    arb_root_ui(eps, eps, 2UL, prec);
    arb_mul_ui(eps, eps, 2UL, prec);
    arb_div_ui(eps, eps, 3UL, prec);
    arb_neg(negeps, eps);

    // x^1/4
    arb_root_ui(x1_4, x, 4UL, prec);

    //L(0) = 1
    // Ai = e^(-eps) / (2 * sqrtpi * x^1/4) * L(0)
    arb_exp(Ln, negeps, prec);
    arb_div_ui(Ln, Ln, 2UL, prec);
    arb_div(Ln, Ln, sqrtpi, prec);
    arb_div(Ln, Ln, x1_4, prec);
    arb_set(Ai, Ln);
    // e^(eps) / (sqrtpi * x^1/4) * L(0)
    arb_exp(Lp, eps, prec);
    arb_div(Lp, Lp, sqrtpi, prec);
    arb_div(Lp, Lp, x1_4, prec);
    arb_set(Bi, Lp);

    arb_abs(Lp_a, Lp);
    arb_abs(Ln_a, Ln);
    int done = 0;
    for(ulong s = 0; s < n; s++){
        arb_set(Lp_p, Lp_a);
        arb_set(Ln_p, Ln_a);
        //term1 = (6s + 1), term2 = (6s + 5)
        arb_set_ui(term1, s);
        arb_mul_ui(term1, term1,6UL, prec);

        arb_add_ui(term2, term1, 5UL, prec);
        arb_add_ui(term1, term1, 1UL, prec);

        //term3 = 72(s+1)
        arb_set_ui(term3, s);
        arb_add_ui(term3, term3, 1UL, prec);
        arb_mul_ui(term3, term3, 72UL, prec);

        // Ai, Bi *= term1 * term2 / term3 * (+- eps)
        arb_mul(Ln, Ln, term1, prec);
        arb_mul(Lp, Lp, term1, prec);
        arb_mul(Ln, Ln, term2, prec);
        arb_mul(Lp, Lp, term2, prec);
        arb_div(Ln, Ln, term3, prec);
        arb_div(Lp, Lp, term3, prec);

        arb_div(Ln, Ln, negeps, prec);
        arb_div(Lp, Lp, eps, prec);

        arb_abs(Lp_a, Lp);
        arb_abs(Ln_a, Ln);
        if(arb_ge(Lp_a, Lp_p) && !done){
            // printf("Maximum Ai accuracy reached\n");
            *n_done = s + 1;
            done = 1;
            break;
        }

        if(arb_ge(Ln_a, Ln_p) && !done){
            // printf("Maximum Bi accuracy reached\n");
            *n_done = s + 1;
            done = 1;
            break;
        }

        arb_add(Ai, Ai, Ln, prec);
        arb_add(Bi, Bi, Lp, prec);
        // printf("Current at %ld Ai(x) = ", s); arb_printd(Ai, 25); printf("\n");
        // printf("               Bi(x) = "); arb_printd(Bi, 25); printf("\n");
        arb_sub(ai_diff, ai_ref, Ai, prec);
        arb_abs(ai_diff, ai_diff);
        arb_sub(bi_diff, bi_ref, Bi, prec);
        arb_abs(bi_diff, bi_diff);

        if(arb_le(ai_diff, ai_min_diff)){
            *ai_min_n = s + 1;
            arb_set(ai_min_diff, ai_diff);
        }

        if(arb_le(bi_diff, bi_min_diff)){
            *bi_min_n = s + 1;
            arb_set(bi_min_diff, bi_diff);
        }
    }
    arb_clear(ai_min_diff);
    arb_clear(bi_min_diff);
    arb_clear(ai_diff);
    arb_clear(bi_diff);
    arb_clear(ai_ref);
    arb_clear(bi_ref);

    arb_clear(eps);
    arb_clear(negeps);
    arb_clear(sqrtpi);
    arb_clear(x1_4);
    arb_clear(term1);
    arb_clear(term2);
    arb_clear(term3);
    arb_clear(Lp);
    arb_clear(Ln);
    arb_clear(Lp_p);
    arb_clear(Ln_p);
    arb_clear(Lp_a);
    arb_clear(Ln_a);
}

void asymp_neg(ulong *n_done, ulong *ai_min_n, ulong *bi_min_n, arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
    arb_t eps, sqrtpi, nx1_4, factor, sin_c, pi_4, cos_c, P, Q, Ai_i, Bi_i, x2, eps2, P_a, Q_a, P_p, Q_p;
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

    arb_t ai_min_diff, bi_min_diff, ai_diff, bi_diff, ai_ref, bi_ref;
    arb_init(ai_min_diff);
    arb_init(bi_min_diff);
    arb_init(ai_diff);
    arb_init(bi_diff);
    arb_init(ai_ref);
    arb_init(bi_ref);
    arb_hypgeom_airy(ai_ref, NULL, bi_ref, NULL, x, prec);
    arb_set_ui(ai_min_diff, 10000UL);
    arb_set_ui(bi_min_diff, 10000UL);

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

    int done = 0;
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


        if(arb_ge(P_a, P_p) && !done){
            // printf("Maximum P accuracy reached\n");
            *n_done = s + 1;
            done = 1;
            break;
        }

        if(arb_ge(Q_a, Q_p) && !done){
            // printf("Maximum Q accuracy reached\n");
            *n_done = s + 1;
            done = 1;
            break;
        }
        arb_mul(Ai_i, sin_c, Q, prec);
        arb_addmul(Ai_i, cos_c, P, prec);
        arb_addmul(Ai, factor, Ai_i, prec);

        arb_mul(Bi_i, cos_c, Q, prec);
        arb_submul(Bi_i, sin_c, P, prec);
        arb_addmul(Bi, factor, Bi_i, prec);

        arb_sub(ai_diff, ai_ref, Ai, prec);
        arb_abs(ai_diff, ai_diff);
        arb_sub(bi_diff, bi_ref, Bi, prec);
        arb_abs(bi_diff, bi_diff);

        if(arb_le(ai_diff, ai_min_diff)){
            *ai_min_n = s + 1;
            arb_set(ai_min_diff, ai_diff);
        }

        if(arb_le(bi_diff, bi_min_diff)){
            *bi_min_n = s + 1;
            arb_set(bi_min_diff, bi_diff);
        }
    }
    arb_clear(ai_min_diff);
    arb_clear(bi_min_diff);
    arb_clear(ai_diff);
    arb_clear(bi_diff);
    arb_clear(ai_ref);
    arb_clear(bi_ref);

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
    slong start_num = -100;  // numerator of start
    slong end_num = 20;      // numerator of end
    ulong prec = 256; // Set working precision in bits
                             //
    fmpq_t start, end, step, x_rat, temp;
    fmpz_t i_val, n_minus_1;
    arb_t x, ai_asymp, bi_asymp;

    fmpq_init(start);
    fmpq_init(end);
    fmpq_init(step);
    fmpq_init(x_rat);
    fmpq_init(temp);

    // Initialize integers
    fmpz_init(i_val);
    fmpz_init(n_minus_1);

    // Initialize arb variables
    arb_init(x);
    arb_init(ai_asymp);
    arb_init(bi_asymp);

    // Set start and end as exact rational numbers
    fmpq_set_si(start, start_num, 1);  // -100/1
    fmpq_set_si(end, end_num, 1);      // 20/1

    // Calculate step = (end - start) / (n - 1)
    fmpq_sub(step, end, start);
    fmpz_set_si(n_minus_1, n - 1);
    fmpq_div_fmpz(step, step, n_minus_1);

    printf("Computing maximal number of elements of Asymptotic series of Airy functions at %ld rational points from %ld to %ld\n", n, start_num, end_num);
    printf("Step size (rational): ");
    fmpq_print(step);
    printf("Precision: %ld bits\n", prec);
    printf("\n\n");

    FILE *f = fopen("err.dat", "w");
    fprintf(f, "x,n\n");
    for (slong i = 0; i < n; i++) {
        // Calculate x_rat = start + i * step (exact rational arithmetic)
        fmpz_set_si(i_val, i);
        fmpq_set_fmpz(temp, i_val);
        fmpq_mul(temp, temp, step);  // temp = i * step
        fmpq_add(x_rat, start, temp); // x_rat = start + i * step

        // Convert rational to arb with specified precision
        arb_set_fmpq(x, x_rat, prec);

        ulong n_done;
        ulong ai_min_n;
        ulong bi_min_n;
        // Calculate Airy functions with high precision
        if(arb_is_negative(x)){
            asymp_neg(&n_done, &ai_min_n, &bi_min_n, ai_asymp, bi_asymp, x, 1000UL, prec);
        }
        else{
            asymp_pos(&n_done, &ai_min_n, &bi_min_n, ai_asymp, bi_asymp, x, 1000UL, prec);
        }

        arb_fprintn(f, x, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, ",");
        fprintf(f, "%ld,%ld,%ld\n", n_done, ai_min_n, bi_min_n);
    } 

    fclose(f);
    fmpq_clear(start);
    fmpq_clear(end);
    fmpq_clear(step);
    fmpq_clear(x_rat);
    fmpq_clear(temp);

    // Initialize integers
    fmpz_clear(i_val);
    fmpz_clear(n_minus_1);

    // Initialize arb variables
    arb_clear(x);
    arb_clear(ai_asymp);
    arb_clear(bi_asymp);
    return 0;
}

