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


// Calculate average (mean) of an array
double get_avg(double *times, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum += times[i];
    }
    return sum / n;
}

// Calculate standard deviation of an array
double get_stddev(double *times, size_t n) {
    double mean = get_avg(times, n);
    double sum_sq_diff = 0.0;
    
    for (size_t i = 0; i < n; i++) {
        double diff = times[i] - mean;
        sum_sq_diff += diff * diff;
    }
    
    return sqrt(sum_sq_diff / n);
}

int main() {
    slong n = 10000;
    slong start_num = -100;  // numerator of start
    slong end_num = 20;      // numerator of end
                             //
    fmpq_t start, end, step, x_rat, temp;
    fmpz_t i_val, n_minus_1;
    arb_t x, ai, ai_prime, bi, bi_prime;
    
    // Initialize rational numbers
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
    arb_init(ai);
    arb_init(ai_prime);
    arb_init(bi);
    arb_init(bi_prime);
    
    // Set start and end as exact rational numbers
    fmpq_set_si(start, start_num, 1);  // -100/1
    fmpq_set_si(end, end_num, 1);      // 20/1
    
    // Calculate step = (end - start) / (n - 1)
    fmpq_sub(step, end, start);
    fmpz_set_si(n_minus_1, n - 1);
    fmpq_div_fmpz(step, step, n_minus_1);
    
    printf("Computing Airy functions at %ld rational points from %ld to %ld\n", n, start_num, end_num);
    printf("Step size (rational): ");
    fmpq_print(step);
    printf("\n\n");

    FILE *f = fopen("prec.dat", "w");
    printf("Calculate for different precision:\n");
    printf("================================================================================\n");
    for (slong prec = 32; prec <= 1024; prec*=2){ 
        printf("Precision: %ld bits\n", prec);
        double max_err_ai_log2 = -10000; 
        double max_err_bi_log2 = -10000; 
        timeit_t t0;
        timeit_start(t0);
        for (slong i = 0; i < n; i++) {
            // Calculate x_rat = start + i * step (exact rational arithmetic)
            fmpz_set_si(i_val, i);
            fmpq_set_fmpz(temp, i_val);
            fmpq_mul(temp, temp, step);  // temp = i * step
            fmpq_add(x_rat, start, temp); // x_rat = start + i * step
            
            // Convert rational to arb with specified precision
            arb_set_fmpq(x, x_rat, prec);
            
            // Calculate Airy functions with high precision
            
            arb_hypgeom_airy(ai, ai_prime, bi, bi_prime, x, prec);

            // Check for errors or special values
            if (arb_is_finite(ai) == 0 || arb_is_finite(bi) == 0) {
                printf("Warning: Non-finite value at x = ");
                fmpq_print(x_rat);
                printf("\n");
            }

            max_err_ai_log2 = max(max_err_ai_log2, mag_get_d_log2_approx(arb_radref(ai)));
            max_err_bi_log2 = max(max_err_bi_log2, mag_get_d_log2_approx(arb_radref(bi)));
        }
        timeit_stop(t0);
        printf("Maximal deviation log2:\n");
        printf("    Ai(x): %f \n", max_err_ai_log2);
        printf("    Bi(x): %f \n", max_err_bi_log2);
        printf("Took %ld ms", t0->wall);
        fprintf(f, "%ld & %f & %f & %ld \\\\ \n", prec, max_err_ai_log2, max_err_bi_log2, t0->wall);
    }
    
    printf("... (computed %ld total points)\n\n", n);
    fclose(f); 
    // Clean up
    fmpq_clear(start);
    fmpq_clear(end);
    fmpq_clear(step);
    fmpq_clear(x_rat);
    fmpq_clear(temp);
    fmpz_clear(i_val);
    fmpz_clear(n_minus_1);
    arb_clear(x);
    arb_clear(ai);
    arb_clear(ai_prime);
    arb_clear(bi);
    arb_clear(bi_prime);
    
    flint_cleanup();
    
    return 0;
}
