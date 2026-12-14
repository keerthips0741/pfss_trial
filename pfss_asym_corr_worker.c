#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mt19937ar.c"

/*
Usage:
./pfss_asym_corr_worker <rho> <L> <ts> <tf> <skip> <seed> <job_id> <output_file>

One process = one ensemble realization.

Survival convention:
The complete measurement history of a realization is retained only if
the configuration is still active at the final time tf.
*/

double hopping_rate(int m[], int i, int L)
{
    int n_im1 = m[(i - 1 + L) % L];
    int n_i   = m[i];
    int n_ip1 = m[(i + 1) % L];

    if (n_i < 1) return 0.0;

    double num =
        (double)(n_im1 + n_i - 1) *
        (double)(n_i - 1 + n_ip1);

    double den =
        (double)(n_im1 + n_i) *
        (double)(n_i + n_ip1);

    if (den == 0.0) return 0.0;

    return num / den;
}

/* ---------------- final-time survival check ---------------- */
static inline int is_active_config(int m[], int L)
{
    for (int i = 0; i < L; i++) {

        if (m[i] > 0) {

            double ui = hopping_rate(m, i, L);

            if (ui > 0.0)
                return 1;
        }
    }

    return 0;
}

int main(int argc, char *argv[])
{
    long t, tf, ts;
    int i, k, l;

    int icorr = 1;
    int L, N_particles;
    int skip, job_id;

    double rho;
    double rho_actual;
    unsigned long seed;

    char *filename;
    FILE *f;

    if (argc != 9) {
        printf("Usage: %s <rho> <L> <ts> <tf> <skip> <seed> <job_id> <output_file>\n",
               argv[0]);
        return 1;
    }

    rho      = atof(argv[1]);
    L        = atoi(argv[2]);
    ts       = atol(argv[3]);
    tf       = atol(argv[4]);
    skip     = atoi(argv[5]);
    seed     = strtoul(argv[6], NULL, 10);
    job_id   = atoi(argv[7]);
    filename = argv[8];

    if (rho <= 0.0 || L < 2 || ts < 0 || tf <= ts || skip <= 0) {
        printf("Invalid parameters: rho=%g L=%d ts=%ld tf=%ld skip=%d\n",
               rho, L, ts, tf, skip);
        return 1;
    }

    N_particles = (int)(rho * L);
    rho_actual = (double)N_particles / (double)L;

    int m[L], a[L];
    double u[L];

    double eps0[L], eps1[L], eps2[L], eps3[L], eps4[L], eps5[L];

    long long active_sum = 0;
    double u_sum = 0.0;
    long long meas_count = 0;

    init_genrand(seed);

    for (i = 0; i < L; i++)
        m[i] = 0;

    for (i = 0; i < N_particles; i++) {
        int ip = (int)(genrand_real2() * L);
        m[ip]++;
    }

    /* ---------------- equilibration: asymmetric ---------------- */

    for (t = 0; t < ts; t++) {

        for (l = 0; l < L; l++) {

            int site = (int)(genrand_real2() * L);
            double ui = hopping_rate(m, site, L);

            if (ui > 0.0 && genrand_real2() < ui) {

                int j2 = (site + 1) % L;

                m[j2]++;
                m[site]--;
            }
        }
    }

    for (k = 0; k < L; k++)
        eps0[k] = eps1[k] = eps2[k] =
        eps3[k] = eps4[k] = eps5[k] = 0.0;

    /* ---------------- measurement ---------------- */

    for (t = ts; t < tf; t++) {

        for (l = 0; l < L; l++) {

            int site = (int)(genrand_real2() * L);
            double ui = hopping_rate(m, site, L);

            if (ui > 0.0 && genrand_real2() < ui) {

                int j2 = (site + 1) % L;

                m[j2]++;
                m[site]--;
            }
        }

        if (t % skip == 0) {

            meas_count++;

            for (i = 0; i < L; i++) {

                u[i] = hopping_rate(m, i, L);
                a[i] = (m[i] > 0 && u[i] > 0.0);

                active_sum += a[i];
                u_sum      += u[i];
            }

            int a0 = a[icorr];
            double u0 = u[icorr];
            int m0 = m[icorr];

            for (k = 0; k < L; k++) {

                eps0[k] += (double)m0 * (double)m[k];
                eps1[k] += (double)m0 * (double)a[k];
                eps2[k] += (double)m0 * u[k];
                eps3[k] += (double)a0 * (double)a[k];
                eps4[k] += u0 * u[k];
                eps5[k] += (double)a0 * u[k];
            }
        }
    }

    /*
       FINAL-TIME SURVIVAL AVERAGING:
       Keep the entire measurement history only when the configuration
       is still active at tf. Otherwise bash ignores this realization.
    */
    int survived = is_active_config(m, L);
    int accepted = survived;

    f = fopen(filename, "w");

    if (!f) {
        printf("Error opening output file %s\n", filename);
        return 1;
    }

    fprintf(f,
            "# META rho_input=%.10f rho_actual=%.10f L=%d ts=%ld tf=%ld "
            "skip=%d job_id=%d seed=%lu accepted=%d survived=%d "
            "meas_count=%lld active_sum=%lld u_sum=%.17e "
            "averaging=final_time_survival\n",
            rho, rho_actual, L, ts, tf, skip, job_id, seed,
            accepted, survived, meas_count, active_sum, u_sum);

    fprintf(f, "# k SUM_MM SUM_MA SUM_MU SUM_AA SUM_UU SUM_AU\n");

    for (k = 0; k < L; k++) {
        fprintf(f,
                "%d %.17e %.17e %.17e %.17e %.17e %.17e\n",
                k,
                eps0[k], eps1[k], eps2[k],
                eps3[k], eps4[k], eps5[k]);
    }

    fclose(f);

    printf("job_id=%d seed=%lu survived=%d accepted=%d "
           "meas_count=%lld rho_actual=%.10f output=%s\n",
           job_id, seed, survived, accepted,
           meas_count, rho_actual, filename);

    return 0;
}
