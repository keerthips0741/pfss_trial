#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mt19937ar.c"   // MT19937 implementation

#define MAX_L 1000      // maximum lattice size
//execution:./pfss_sym_corr_survival 0.7
// Hopping rate u_i(m) - same function
double hopping_rate(int m[], int i, int L) {
    int n_im1 = m[(i - 1 + L) % L];   // left site
    int n_i   = m[i];                 // current site
    int n_ip1 = m[(i + 1) % L];       // right site

    if (n_i < 1) return 0.0;          // no particle, no hop

    double numerator   = (n_im1 + n_i - 1) * (n_i - 1 + n_ip1);
    double denominator = (n_im1 + n_i)     * (n_i + n_ip1);

    if (denominator == 0.0) return 0.0;
    return numerator / denominator;
}

// Function to check if system is still active (not absorbed)
int check_survival(int m[], int L) {
    int active_sites = 0;
    for (int i = 0; i < L; i++) {
        if (m[i] > 0) {
            double u_i = hopping_rate(m, i, L);
            if (u_i > 0.0) {
                active_sites++;
            }
        }
    }
    return active_sites;
}

int main(int argc, char *argv[]) {
    if (argc != 2) {
        printf("Usage: %s <density>\n", argv[0]);
        printf("Example: %s 0.7\n", argv[0]);
        return 1;
    }
    
    double rho = atof(argv[1]);
    if (rho < 0.0 || rho > 1.0) {
        printf("Error: Density must be between 0 and 1\n");
        return 1;
    }
    
    // Using same parameters as symmetric activity code
    unsigned long mt_seed = 1234667875UL;  // same seed
    init_genrand(mt_seed);                 // initialize MT19937
    
    long t;
    int i, j, k, L = 1000, N_particles, ens = 100;
    
    // Time parameters (SAME as symmetric activity code: ts=10000000)
    long ts = 10000000;        // steady state time (10^7)
    long tf = ts + 500000;     // final time
    
    // For correlation function - using static arrays
    double prodsum[MAX_L] = {0};           // Sum for SURVIVING ensembles
    double prodavg[MAX_L] = {0};
    double ddcorr[MAX_L] = {0};
    int m[MAX_L];           // lattice configuration
    int icorr = 0;          // Reference site for correlation (site 0)
    
    // Survival averaging variables
    int surviving_ens = 0;                 // Count of surviving ensembles
    long total_surviving_measurements = 0; // Measurements from surviving ensembles
    
    FILE *f1;
    char filename[100];
    
    // Create filename based on density (add _survival)
    sprintf(filename, "pfss_symmetric_ddcorr_L%d_rho%.3f_survival.dat", L, rho);
    f1 = fopen(filename, "w");
    
    printf("PFSS Model - SYMMETRIC Dynamics - Two-point Correlation Function\n");
    printf("================================================================\n");
    printf("L = %d, rho = %.3f, ens = %d\n", L, rho, ens);
    printf("ts = %ld, tf = %ld (symmetric dynamics)\n", ts, tf);
    printf("SURVIVAL AVERAGING: Only active (non-absorbed) ensembles included\n");
    printf("Output file: %s\n", filename);
    printf("Using MT19937 with seed %lu\n", mt_seed);
    printf("\n");
    
    // Simulate for the chosen density
    N_particles = (int)(rho * L);
    
    // ensemble loop
    for (int e = 1; e <= ens; e++) {
        if (e % 10 == 0) {
            printf("Ensemble %d/%d for rho=%.3f", e, ens, rho);
        }
        
        // Initialize lattice with zeros
        for (j = 0; j < L; j++) {
            m[j] = 0;
        }
        
        // Distribute particles randomly: N_particles = rho * L
        int icount = 0;
        while (icount < N_particles) {
            int ip = (int)(genrand_real2() * L);   // random site in [0, L)
            m[ip] += 1;
            icount++;
        }
        
        // Equilibration phase - SYMMETRIC dynamics
        for (t = 0; t < ts; t++) {
            for (int l = 0; l < L; l++) {
                int i = (int)(genrand_real2() * L);
                double u_i = hopping_rate(m, i, L);
                
                if (u_i > 0.0 && genrand_real2() < u_i) {
                    // SYMMETRIC: hop left or right with prob 1/2
                    int dir = (genrand_real2() < 0.5) ? -1 : 1;
                    int j = (i + dir + L) % L;
                    m[j] += 1;
                    m[i] -= 1;
                }
            }
        }
        
        // Per-ensemble measurement accumulators
        double ens_prodsum[MAX_L] = {0};
        long ens_measurement_count = 0;
        
        // Measurement phase - SYMMETRIC dynamics
        for (t = ts; t < tf; t++) {
            // SYMMETRIC dynamics
            for (int l = 0; l < L; l++) {
                int i = (int)(genrand_real2() * L);
                double u_i = hopping_rate(m, i, L);
                
                if (u_i > 0.0 && genrand_real2() < u_i) {
                    // SYMMETRIC: hop left or right with prob 1/2
                    int dir = (genrand_real2() < 0.5) ? -1 : 1;
                    int j = (i + dir + L) % L;
                    m[j] += 1;
                    m[i] -= 1;
                }
            }
            
            // Measure correlation every 10 steps for statistical independence
            if (t % 10 == 0) {
                ens_measurement_count++;
                for (k = 0; k < L; k++) {
                    ens_prodsum[k] += (m[icorr] * m[k]);
                }
            }
        }
        
        // ----- SURVIVAL CHECK at final time -----
        int is_surviving = check_survival(m, L);
        
        if (is_surviving > 0 && ens_measurement_count > 0) {
            // System is still active → include in survival average
            surviving_ens++;
            total_surviving_measurements += ens_measurement_count;
            
            // Add ensemble averages to total sums
            for (k = 0; k < L; k++) {
                prodsum[k] += (ens_prodsum[k] / (double)ens_measurement_count);
            }
            
            if (e % 10 == 0) {
                printf(" - ACTIVE (surviving: %d)\n", surviving_ens);
            }
        } else {
            // System is absorbed → discard this ensemble
            if (e % 10 == 0) {
                printf(" - ABSORBED (discarded)\n");
            }
        }
        
        // Update progress occasionally
        if (e == 1 || e == ens || e % 20 == 0) {
            printf("  Completed ensemble %d, surviving: %d/%d\n", 
                   e, surviving_ens, e);
        }
    }
    
    // Calculate average correlations - ONLY over SURVIVING ensembles
    if (surviving_ens == 0) {
        printf("\nWARNING: All %d ensembles absorbed at rho = %.3f!\n", ens, rho);
        printf("No active configurations to measure correlations.\n");
        
        // Write zeros to output file
        for (k = 0; k < L; k++) {
            fprintf(f1, "%d 0.0\n", k);
        }
    } else {
        printf("\nSURVIVAL STATISTICS:\n");
        printf("Total ensembles: %d\n", ens);
        printf("Surviving ensembles: %d (%.1f%%)\n", 
               surviving_ens, 100.0 * surviving_ens / ens);
        printf("Absorbed ensembles: %d (%.1f%%)\n", 
               ens - surviving_ens, 100.0 * (ens - surviving_ens) / ens);
        
        // Calculate final averages over surviving ensembles only
        for (k = 0; k < L; k++) {
            prodavg[k] = prodsum[k] / (double)surviving_ens;
            ddcorr[k] = prodavg[k] - (rho * rho);
            fprintf(f1, "%d %.10f\n", k, ddcorr[k]);
        }
        
        printf("Total surviving measurements: %ld\n", total_surviving_measurements);
    }
    
    fclose(f1);
    
    printf("\nSYMMETRIC dynamics simulation with SURVIVAL AVERAGING completed!\n");
    printf("Output saved to %s\n", filename);
    
    if (surviving_ens > 0) {
        // Print first few correlation values for verification
        printf("\nFirst 10 survival-averaged symmetric correlation values:\n");
        for (k = 0; k < 10 && k < L; k++) {
            printf("  C_sym_survival[%d] = %.6e\n", k, ddcorr[k]);
        }
    }
    
    return 0;
}
                       


