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


void zeros(arb_t Ai, arb_t Bi, const ulong s, const ulong prec){

    fmpz_t T_u[10];
    fmpz_t T_d[10];
    for(int i = 0; i < 10; i++) fmpz_init(T_u[i]);
    for(int i = 0; i < 10; i++) fmpz_init(T_d[i]);


    fmpz_set_str(T_u[0], "1", 10); fmpz_set_str(T_d[0], "1", 10);
    fmpz_set_str(T_u[1], "5", 10); fmpz_set_str(T_d[1], "48", 10);
    fmpz_set_str(T_u[2], "-5", 10); fmpz_set_str(T_d[2], "36", 10);
    fmpz_set_str(T_u[3], "77125", 10); fmpz_set_str(T_d[3], "82944", 10);
    fmpz_set_str(T_u[4], "-108056875", 10); fmpz_set_str(T_d[4], "6967296", 10);
    fmpz_set_str(T_u[5], "162375596875", 10); fmpz_set_str(T_d[5], "334430208", 10);
    fmpz_set_str(T_u[6], "-1622671914671875", 10); fmpz_set_str(T_d[6], "62375596875", 10);
    fmpz_set_str(T_u[7], "150126478779573265625", 10); fmpz_set_str(T_d[7], "82639042117632", 10);
    fmpz_set_str(T_u[8], "-644932726927939889453125", 10); fmpz_set_str(T_d[8], "3470839768940544", 10);
    fmpz_set_str(T_u[9], "13042116997445589075044921875", 10); fmpz_set_str(T_d[9], "520200964553048064", 10);

    arb_t z_a, z_b, z_a2, z_b2, z_23a, z_23b, f_ac, f_bc, f_acp, f_bcp, f_aca, f_bca, c3pi;
    arb_init(z_a);
    arb_init(z_b);
    arb_init(z_a2);
    arb_init(z_b2);
    arb_init(z_23a);
    arb_init(z_23b);
    arb_init(c3pi);
    arb_init(f_ac);
    arb_init(f_bc);
    arb_init(f_acp);
    arb_init(f_bcp);
    arb_init(f_aca);
    arb_init(f_bca);

    arb_const_pi(c3pi, prec);
    arb_mul_ui(c3pi, c3pi, 3, prec);

    // c3pi*(4s-1)/8, c3pi*(4s-3)/8
    arb_set_ui(z_a, s);
    arb_set_ui(z_b, s);
    arb_mul_ui(z_a, z_a, 4, prec);
    arb_mul_ui(z_b, z_b, 4, prec);
    arb_sub_ui(z_a, z_a, 1, prec);
    arb_sub_ui(z_b, z_b, 3, prec);
    arb_mul(z_a, z_a, c3pi, prec);
    arb_mul(z_b, z_b, c3pi, prec);
    arb_div_ui(z_a, z_a, 8, prec);
    arb_div_ui(z_b, z_b, 8, prec);

    arb_set(z_23a, z_a);
    arb_set(z_23b, z_b);
    arb_pow_ui(z_23a, z_23a, 2, prec);
    arb_pow_ui(z_23b, z_23b, 2, prec);
    arb_root_ui(z_23a, z_23a, 3, prec);
    arb_root_ui(z_23b, z_23b, 3, prec);
    // arb_neg(z_23a, z_23a);
    // arb_neg(z_23b, z_23b);

    arb_set(Ai, z_23a);
    arb_set(Bi, z_23b);
   
    arb_pow_ui(z_a2, z_a, 2, prec);
    arb_pow_ui(z_b2, z_b, 2, prec);
    arb_inv(z_a2, z_a2, prec);
    arb_inv(z_b2, z_b2, prec);
    arb_set(z_a, z_a2);
    arb_set(z_b, z_b2);
    arb_set(f_acp, z_23a);
    arb_abs(f_acp, f_acp);
    arb_set(f_bcp, z_23b);
    arb_abs(f_bcp, f_bcp);

    for(ulong i = 1; i < 10; i++){
	arb_set(f_ac, z_23a);
    	arb_set(f_bc, z_23b);

	arb_mul(z_a, z_a, z_a2, prec);
	arb_mul(z_b, z_b, z_b2, prec);

	arb_mul_fmpz(f_ac, f_ac, T_u[i], prec);		
	arb_mul_fmpz(f_bc, f_bc, T_u[i], prec);		
	arb_div_fmpz(f_ac, f_ac, T_d[i], prec);		
	arb_div_fmpz(f_bc, f_bc, T_d[i], prec);		
	arb_mul(f_ac, f_ac, z_a, prec);
	arb_mul(f_bc, f_bc, z_b, prec);
	arb_abs(f_aca, f_ac);
	arb_abs(f_bca, f_bc);
	if(arb_ge(f_aca, f_acp)) break;
	if(arb_ge(f_bca, f_bcp)) break;
	arb_add(Ai, Ai, f_ac, prec);
	arb_add(Bi, Bi, f_bc, prec);
	arb_set(f_acp, f_aca);
	arb_set(f_bcp, f_bca);
    }

    arb_neg(Ai, Ai);
    arb_neg(Bi, Bi);
    arb_clear(z_a);
    arb_clear(z_b);
    arb_clear(z_a2);
    arb_clear(z_b2);
    arb_clear(z_23a);
    arb_clear(z_23b);
    arb_clear(c3pi);
    arb_clear(f_ac);
    arb_clear(f_bc);
    arb_clear(f_acp);
    arb_clear(f_bcp);
    arb_clear(f_aca);
    arb_clear(f_bca);

    for(int i = 0; i < 10; i++) fmpz_clear(T_u[i]);
    for(int i = 0; i < 10; i++) fmpz_clear(T_d[i]);

}

void maclaurint(arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
    arb_t f, g, c9k2, c15k, c21k, x3, term1, term2,  bsqrt3, sqrt3;
    arb_init(f);
    arb_init(g);
    arb_init(c9k2);
    arb_init(c15k);
    arb_init(c21k);
    arb_init(term1);
    arb_init(term2);
    arb_init(sqrt3);
    arb_init(x3);

    arb_set_str(f, "0.35502805388781723926006318600418317639797917419917724058332651030081004245", prec); //set to alpha
    arb_set_str(g, "0.25881940379280679840518356018920396347909113835493458221000181385610277267", prec); //set to beta
    //arb_one(f);
    //arb_one(g);
                                                                                                          
    arb_sqrt_ui(sqrt3, 3UL, prec);
    // g_0 = beta*x
    arb_mul(g, g, x, prec);
    // alpha*f_0(=1) - beta*g_0(x)
    arb_sub(Ai, f, g, prec);
    // Bi = sqrt3 * alpha*f_0
    arb_mul(Bi, f, sqrt3, prec);
    // Bi = sqrt3 * alpha*f_0 + sqrt3 * beta*g_0
    arb_addmul(Bi, g, sqrt3, prec);
    for(ulong k = 0; k < n; k++){
        // 9k^2
        arb_set_ui(c9k2, k);
        arb_pow_ui(c9k2, c9k2, 2UL, prec);
        arb_mul_ui(c9k2, c9k2, 9UL, prec);
        // c15k
        arb_set_ui(c15k, k);
        arb_mul_ui(c15k, c15k, 15UL, prec);
        // c21k
        arb_set_ui(c21k, k);
        arb_mul_ui(c21k, c21k, 21UL, prec);
        // x^3
        arb_pow_ui(x3, x, 3UL, prec);
        // 9k^2 + c15k + 6
        arb_set(term1, c9k2);
        arb_add(term1, term1, c15k, prec);
        arb_add_ui(term1, term1,6UL, prec);
        // f_i+1 = f_i * f_(i+1)/f_(i)
        arb_mul(f, f, x3, prec);
        arb_div(f, f, term1, prec);
        //9k^2 + c21k + 12UL
        arb_set(term2, c9k2);
        arb_add(term2, term2, c21k, prec);
        arb_add_ui(term2, term2, 12UL, prec);
        // g_i+1 = g_i * g_(i+1)/g_(i)
        arb_mul(g, g, x3, prec);
        arb_div(g, g, term2, prec);

        arb_add(Ai, Ai, f, prec);
        arb_sub(Ai, Ai, g, prec);

        arb_addmul(Bi, sqrt3, f, prec);
        arb_addmul(Bi, sqrt3, g, prec);
    }
    arb_clear(f);
    arb_clear(g);
    arb_clear(c9k2);
    arb_clear(c15k);
    arb_clear(c21k);
    arb_clear(term1);
    arb_clear(term2);
    arb_clear(sqrt3);
}

void asymp_pos(arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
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
        if(arb_ge(Lp_a, Lp_p)){
            // printf("Maximum Ai accuracy reached\n");
            break;
        }

        if(arb_ge(Ln_a, Ln_p)){
            // printf("Maximum Bi accuracy reached\n");
            break;
        }
        arb_add(Ai, Ai, Ln, prec);
        arb_add(Bi, Bi, Lp, prec);
        // printf("Current at %ld Ai(x) = ", s); arb_printd(Ai, 50); printf("\n");
        // printf("               Bi(x) = "); arb_printd(Bi, 50); printf("\n");
    }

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

void asymp_neg(arb_t Ai, arb_t Bi, const arb_t x, const ulong n, const ulong prec){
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


        if(arb_ge(P_a, P_p)){
            // printf("Maximum P accuracy reached\n");
            break;
        }

        if(arb_ge(Q_a, Q_p)){
            // printf("Maximum Q accuracy reached\n");
            break;
        }
        arb_mul(Ai_i, sin_c, Q, prec);
        arb_addmul(Ai_i, cos_c, P, prec);
        arb_addmul(Ai, factor, Ai_i, prec);

        arb_mul(Bi_i, cos_c, Q, prec);
        arb_submul(Bi_i, sin_c, P, prec);
        arb_addmul(Bi, factor, Bi_i, prec);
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

void airy(arb_t Ai, arb_t Bi, const arb_t x, const ulong prec){
    arb_t low, high;
    arb_init(low);
    arb_init(high);
    arb_set_str(low, "-19.23703478274424482", prec);
    arb_set_str(high, "15.720086209987686118", prec);
    if(arb_le(x, low)){
        asymp_neg(Ai, Bi, x, 150UL, prec);
        return;
    }
    if(arb_ge(x, high)){
        asymp_pos(Ai, Bi, x, 150UL, prec);
        return;
    }
    maclaurint(Ai, Bi, x, 200UL, prec);
    return;
};

void bisection(arb_t Ai0, arb_t Bi0, const ulong n, const ulong prec){
	arb_t low, high, mid, bias, ai, bi;
	arb_init(low);
	arb_init(high);
	arb_init(ai);
	arb_init(bi);
	arb_init(mid);
	arb_init(bias);
	arb_set_str(bias, "0.2", prec);

	arb_add(high, Ai0, bias, prec);
	airy(ai, bi, high, prec);
	if(arb_is_positive(ai)){
		arb_sub(low, Ai0, bias, prec);
	}
	else {
		arb_sub(high, Ai0, bias, prec);
		arb_add(low, Ai0, bias, prec);
	}

	for(int i = 0; i < 100; i++){
		arb_add(mid, low, high, prec);
		arb_div_ui(mid, mid, 2, prec);
		airy(ai, bi, mid, prec);
		arb_is_positive(ai) ? arb_set(high, mid) : arb_set(low, mid);
	}
	arb_set(Ai0, mid);

	arb_add(high, Bi0, bias, prec);
	airy(ai, bi, high, prec);
	if(arb_is_positive(bi)){
		arb_sub(low, Bi0, bias, prec);
	}
	else {
		arb_sub(high, Bi0, bias, prec);
		arb_add(low, Bi0, bias, prec);
	}

	for(int i = 0; i < 100; i++){
		arb_add(mid, low, high, prec);
		arb_div_ui(mid, mid, 2, prec);
		airy(ai, bi, mid, prec);
		arb_is_positive(bi) ? arb_set(high, mid) : arb_set(low, mid);
	}
	arb_set(Bi0, mid);
} 
int main() {
    slong n = 10000;
    ulong prec = 256; // Set working precision in bits
                             //
    arb_t x, ai, bi, ai_ref, bi_ref, ai_diff, bi_diff;
    fmpz_t i_f; 

    fmpz_init(i_f);
    arb_init(x);
    arb_init(ai);
    arb_init(bi);
    arb_init(ai_ref);
    arb_init(bi_ref);
    arb_init(ai_diff);
    arb_init(bi_diff);

    printf("Computing zeros of Airy functions.\n");
    printf("Precision: %ld bits\n", prec);

    FILE *f = fopen("zeros.dat", "w");
    printf("================================================================================\n");
    fprintf(f, "n,ai,bi,ai_ref,bi_ref\n");
    for (slong i = 1; i < 100; i++) {

        // Calculate zeros using the series 
	zeros(ai, bi, i, prec);
	// Calculate using built in function
	fmpz_set_si(i_f, i);
        arb_hypgeom_airy_zero(ai_ref, NULL, bi_ref, NULL, i_f, prec);

        fprintf(f, "%ld,",i);
        arb_fprintn(f, ai, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, ",");
        arb_fprintn(f, bi, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, ",");
        arb_fprintn(f, ai_ref, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, ",");
        arb_fprintn(f, bi_ref, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, "\n");

    }

    printf("... (computed %ld total points)\n\n", n);
    fclose(f);
    f = fopen("zeros_bis.dat", "w");
    printf("================================================================================\n");
    fprintf(f, "n,ai_diff,bi_diff\n");
    for (slong i = 1; i < 100; i++) {

        // Calculate zeros using the series 
	zeros(ai, bi, i, prec);
	bisection(ai, bi, 100, prec);
	// Calculate using built in function
	fmpz_set_si(i_f, i);
        arb_hypgeom_airy_zero(ai_ref, NULL, bi_ref, NULL, i_f, prec);
	arb_sub(ai_diff, ai, ai_ref, prec);
	arb_sub(bi_diff, bi, bi_ref, prec);
	arb_abs(ai_diff, ai_diff);
	arb_abs(bi_diff, bi_diff);
        fprintf(f, "%ld,",i);
        arb_fprintn(f, ai_diff, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, ",");
        arb_fprintn(f, bi_diff, 20, ARB_STR_NO_RADIUS + ARB_STR_MORE); fprintf(f, "\n");
    }

    printf("... (computed %ld total points)\n\n", n);
    fclose(f);
    arb_clear(ai);
    arb_clear(bi);
    arb_clear(ai_ref);
    arb_clear(bi_ref);

    fmpz_clear(i_f);
    flint_cleanup();

    return 0;
}
