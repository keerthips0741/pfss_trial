#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "mt19937ar.c"

static inline double hopping_rate(const int *m, int i, int L)
{
    const int left = (i == 0) ? L - 1 : i - 1;
    const int right = (i + 1 == L) ? 0 : i + 1;
    const int n_left = m[left];
    const int n_here = m[i];
    const int n_right = m[right];
    double numerator;
    double denominator;

    if (n_here <= 0)
        return 0.0;

    numerator = ((double)n_left + n_here - 1.0) *
                ((double)n_here - 1.0 + n_right);
    denominator = ((double)n_left + n_here) *
                  ((double)n_here + n_right);

    return numerator / denominator;
}

static int has_active_site(const int *m, int L)
{
    int i;

    for (i = 0; i < L; i++) {
        if (m[i] > 0 && hopping_rate(m, i, L) > 0.0)
            return 1;
    }

    return 0;
}

static int parse_long_long(const char *text, long long *value)
{
    char *end;
    long long parsed;

    errno = 0;
    parsed = strtoll(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0')
        return 0;

    *value = parsed;
    return 1;
}

static int parse_int(const char *text, int *value)
{
    char *end;
    long parsed;

    errno = 0;
    parsed = strtol(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' ||
        parsed < INT_MIN || parsed > INT_MAX)
        return 0;

    *value = (int)parsed;
    return 1;
}

static int parse_seed(const char *text, unsigned long *value)
{
    char *end;
    unsigned long parsed;

    if (text[0] == '-')
        return 0;

    errno = 0;
    parsed = strtoul(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0' ||
        parsed > 0xffffffffUL)
        return 0;

    *value = parsed;
    return 1;
}

static void run_sweep(int *m, int L, int symmetric)
{
    int l;

    for (l = 0; l < L; l++) {
        const int site = (int)(genrand_real2() * L);
        const double rate = hopping_rate(m, site, L);

        if (rate > 0.0 && genrand_real2() < rate) {
            int destination;

            if (symmetric && genrand_real2() < 0.5)
                destination = (site == 0) ? L - 1 : site - 1;
            else
                destination = (site + 1 == L) ? 0 : site + 1;

            m[destination]++;
            m[site]--;
        }
    }

}

int main(int argc, char **argv)
{
    const char *dynamics;
    const char *filename;
    int symmetric;
    int L, skip, absorb_check, job_id;
    int N_particles;
    int *m = NULL;
    int *active = NULL;
    double *rate = NULL;
    double *sums[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
    double rho, rho_actual;
    unsigned long seed;
    long long ts, tf, t;
    long long measurement_count = 0;
    long long active_sum = 0;
    double rate_sum = 0.0;
    unsigned long parsed_seed = 0;
    int i, k;
    int absorbed_early = 0;
    int survived;
    FILE *output = NULL;

    if (argc != 11) {
        fprintf(stderr,
                "Usage: %s <asymmetric|symmetric> <rho> <L> <ts> <tf> "
                "<skip> <absorb_check> <seed> <job_id> <output_file>\n",
                argv[0]);
        return 2;
    }

    dynamics = argv[1];
    if (strcmp(dynamics, "asymmetric") == 0) {
        symmetric = 0;
    } else if (strcmp(dynamics, "symmetric") == 0) {
        symmetric = 1;
    } else {
        fprintf(stderr, "Invalid dynamics '%s'; use asymmetric or symmetric.\n",
                dynamics);
        return 2;
    }

    {
        char *end;

        errno = 0;
        rho = strtod(argv[2], &end);
        if (errno != 0 || end == argv[2] || *end != '\0' || !isfinite(rho)) {
            fprintf(stderr, "Invalid density '%s'.\n", argv[2]);
            return 2;
        }
    }

    if (!parse_int(argv[3], &L) ||
        !parse_long_long(argv[4], &ts) ||
        !parse_long_long(argv[5], &tf) ||
        !parse_int(argv[6], &skip) ||
        !parse_int(argv[7], &absorb_check) ||
        !parse_seed(argv[8], &parsed_seed) ||
        !parse_int(argv[9], &job_id)) {
        fprintf(stderr, "Invalid integer argument.\n");
        return 2;
    }

    if (rho <= 0.0 || rho > 1.0 || L < 2 || ts < 0 || tf <= ts ||
        skip < 1 || absorb_check < 1 || job_id < 0) {
        fprintf(stderr,
                "Invalid parameters: rho=%g L=%d ts=%lld tf=%lld "
                "skip=%d absorb_check=%d seed=%lu job_id=%d\n",
                rho, L, ts, tf, skip, absorb_check, parsed_seed, job_id);
        return 2;
    }

    if ((double)L * rho > INT_MAX) {
        fprintf(stderr, "Particle count exceeds the supported integer range.\n");
        return 2;
    }

    {
        const long long first_sample =
            ts + ((skip - (int)(ts % skip)) % skip);
        if (first_sample >= tf) {
            fprintf(stderr, "The selected schedule contains no measurements.\n");
            return 2;
        }
    }

    N_particles = (int)(rho * L);
    rho_actual = (double)N_particles / (double)L;
    seed = parsed_seed;
    filename = argv[10];

    m = (int *)calloc((size_t)L, sizeof(*m));
    active = (int *)malloc((size_t)L * sizeof(*active));
    rate = (double *)malloc((size_t)L * sizeof(*rate));
    if (m == NULL || active == NULL || rate == NULL) {
        fprintf(stderr, "Unable to allocate lattice arrays for L=%d.\n", L);
        goto fail;
    }

    for (i = 0; i < 6; i++) {
        sums[i] = (double *)calloc((size_t)L, sizeof(*sums[i]));
        if (sums[i] == NULL) {
            fprintf(stderr, "Unable to allocate correlation array %d.\n", i);
            goto fail;
        }
    }

    init_genrand(seed);

    for (i = 0; i < N_particles; i++) {
        const int site = (int)(genrand_real2() * L);
        m[site]++;
    }

    for (t = 0; t < tf; t++) {
        run_sweep(m, L, symmetric);

        if (t >= ts && t % skip == 0) {
            int reference_activity;
            double reference_rate;
            int reference_density;

            measurement_count++;

            for (i = 0; i < L; i++) {
                rate[i] = hopping_rate(m, i, L);
                active[i] = (m[i] > 0 && rate[i] > 0.0);
                active_sum += active[i];
                rate_sum += rate[i];
            }

            reference_activity = active[0];
            reference_rate = rate[0];
            reference_density = m[0];

            for (k = 0; k < L; k++) {
                sums[0][k] += (double)reference_density * m[k];
                sums[1][k] += (double)reference_density * active[k];
                sums[2][k] += (double)reference_density * rate[k];
                sums[3][k] += (double)reference_activity * active[k];
                sums[4][k] += reference_rate * rate[k];
                sums[5][k] += (double)reference_activity * rate[k];
            }
        }

        if ((t + 1) % absorb_check == 0 || t + 1 == tf) {
            if (!has_active_site(m, L)) {
                absorbed_early = (t + 1 < tf);
                break;
            }
        }
    }

    survived = !absorbed_early && has_active_site(m, L);
    if (measurement_count == 0)
        survived = 0;

    output = fopen(filename, "w");
    if (output == NULL) {
        fprintf(stderr, "Cannot open output file '%s'.\n", filename);
        goto fail;
    }

    if (fprintf(output,
                "# META dynamics=%s rho_input=%.10f rho_actual=%.10f "
                "L=%d ts=%lld tf=%lld skip=%d absorb_check=%d "
                "job_id=%d seed=%lu accepted=%d survived=%d "
                "absorbed_early=%d meas_count=%lld active_sum=%lld "
                "u_sum=%.17e averaging=final_time_survival\n",
                dynamics, rho, rho_actual, L, ts, tf, skip, absorb_check,
                job_id, seed, survived, survived, absorbed_early,
                measurement_count, active_sum, rate_sum) < 0 ||
        fprintf(output,
                "# k SUM_MM SUM_MA SUM_MU SUM_AA SUM_UU SUM_AU\n") < 0) {
        fprintf(stderr, "Failed writing metadata to '%s'.\n", filename);
        goto fail;
    }

    if (survived) {
        for (k = 0; k < L; k++) {
            if (fprintf(output,
                        "%d %.17e %.17e %.17e %.17e %.17e %.17e\n",
                        k, sums[0][k], sums[1][k], sums[2][k],
                        sums[3][k], sums[4][k], sums[5][k]) < 0) {
                fprintf(stderr, "Failed writing correlations to '%s'.\n",
                        filename);
                goto fail;
            }
        }
    }

    if (fclose(output) != 0) {
        output = NULL;
        fprintf(stderr, "Failed closing output file '%s'.\n", filename);
        goto fail;
    }
    output = NULL;

    printf("job_id=%d dynamics=%s survived=%d absorbed_early=%d "
           "meas_count=%lld rho_actual=%.10f output=%s\n",
           job_id, dynamics, survived, absorbed_early, measurement_count,
           rho_actual, filename);

    for (i = 0; i < 6; i++)
        free(sums[i]);
    free(rate);
    free(active);
    free(m);
    return 0;

fail:
    if (output != NULL)
        fclose(output);
    for (i = 0; i < 6; i++)
        free(sums[i]);
    free(rate);
    free(active);
    free(m);
    return 1;
}
