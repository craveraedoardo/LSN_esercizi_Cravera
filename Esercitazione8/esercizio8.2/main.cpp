/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <limits>
#include "random.h"




using namespace std;

// ── Parametri VMC rapida (dentro il SA) ──────────────────
const int    VMC_BLOCKS_SA  = 50;
const int    VMC_BSIZE_SA   = 5000;

// Parametri VMC finale (dopo il SA)
const int    VMC_BLOCKS_FIN = 100;
const int    VMC_BSIZE_FIN  = 10000;

// Parametri SA
const int    N_SA_STEPS  = 500;     // più step
const double BETA_START  = 0.2;     // più caldo all'inizio
const double COOLING     = 1.02;    // raffreddamento più lento
const double DELTA_SIGMA = 0.05;    // mosse più grandi
const double DELTA_MU    = 0.05;

// Campionamento finale
const int    N_SAMPLE       = 100000;
const double TARGET_ACC     = 0.50;

// ── RNG ───────────────────────────────────────────────────
Random rnd;

// ── Funzioni fisiche (identiche a ex8_1) ─────────────────

double V(double x) { return x*x*x*x - 2.5*x*x; }

double psi_sq(double x, double sigma, double mu) {
    double gp  = exp(-0.5 * pow((x-mu)/sigma, 2));
    double gm  = exp(-0.5 * pow((x+mu)/sigma, 2));
    double psi = gp + gm;
    return psi * psi;
}

double energy_local(double x, double sigma, double mu) {
    double s2  = sigma*sigma, s4 = s2*s2;
    double gp  = exp(-0.5*pow((x-mu)/sigma,2));
    double gm  = exp(-0.5*pow((x+mu)/sigma,2));
    double psi = gp + gm;
    double d2gp = gp*(pow(x-mu,2)/s4 - 1.0/s2);
    double d2gm = gm*(pow(x+mu,2)/s4 - 1.0/s2);
    return -0.5*(d2gp+d2gm)/psi + V(x);
}

// ── Metropolis con RNG passato per riferimento ────────────
int metropolis(double& x, double delta, double sigma, double mu) {

    double x_new   = x + rnd.Rannyu(-delta, delta);
    double psi_old = psi_sq(x,     sigma, mu);
    double psi_new = psi_sq(x_new, sigma, mu);
    double ratio   = (psi_old > 1e-300) ? psi_new/psi_old : 1.0;
    if (rnd.Rannyu() < ratio) { x=x_new; return 1; }
    return 0;
}

// ── Tuning delta con RNG specifico ───────────────────────
double tune_delta_rng(double& x, double sigma, double mu) {
    double delta = 1.5;
    for (int iter = 0; iter < 10; iter++) {
        int n_acc = 0;
        for (int i = 0; i < 2000; i++)
            n_acc += metropolis(x, delta, sigma, mu);
        double acc = double(n_acc) / 2000;
        if      (acc < TARGET_ACC - 0.05) delta *= 0.90;
        else if (acc > TARGET_ACC + 0.05) delta *= 1.10;
    }
    return delta;
}

// ── Errore statistico ─────────────────────────────────────
double stat_error(double sum, double sum2, int n) {
    if (n <= 1) return 0.0;
    double mean = sum/n, mean2 = sum2/n;
    return sqrt(max(0.0, mean2 - mean*mean) / (n-1));
}

// ── VMC rapida: restituisce solo <H> e sigma_H ───────────
pair<double,double> vmc_fast(double sigma, double mu, int n_blocks, int block_size) {
    double x = 1.0;
    double delta = tune_delta_rng(x, sigma, mu);

    double global_av = 0.0, global_av2 = 0.0;
    for (int b = 0; b < n_blocks; b++) {
        double block_sum = 0.0;
        for (int s = 0; s < block_size; s++) {
            metropolis(x, delta, sigma, mu);
            block_sum += energy_local(x, sigma, mu);
        }
        double bm = block_sum / block_size;
        global_av  += bm;
        global_av2 += bm*bm;
    }
    return {global_av/n_blocks,
            stat_error(global_av, global_av2, n_blocks)};
}

// ── VMC estesa con scrittura su file ─────────────────────
pair<double,double> vmc_full(double sigma, double mu, int n_blocks, int block_size, const string& out_file) {
    double x = 1.0;
    double delta = tune_delta_rng(x, sigma, mu);

    double global_av = 0.0, global_av2 = 0.0;
    ofstream fout(out_file);
    fout << "# BLOCK      BLOCK_MEAN       PROG_AVE        PROG_ERR\n";

    for (int b = 0; b < n_blocks; b++) {
        double block_sum = 0.0;
        for (int s = 0; s < block_size; s++) {
            metropolis(x, delta, sigma, mu);
            block_sum += energy_local(x, sigma, mu);
        }
        double bm = block_sum / block_size;
        global_av  += bm;
        global_av2 += bm*bm;
        fout << setw(7)  << b+1
             << setw(16) << fixed << setprecision(8) << bm
             << setw(16) << global_av/(b+1)
             << setw(16) << stat_error(global_av,global_av2,b+1) << "\n";
    }
    fout.close();
    return {global_av/n_blocks,
            stat_error(global_av,global_av2,n_blocks)};
}

// ── Campionamento posizioni ───────────────────────────────
void sample_positions(double sigma, double mu, const string& out_file) {
    double x = 1.0;
    double delta = tune_delta_rng(x, sigma, mu);
    ofstream fout(out_file);
    fout << "# x\n";
    for (int i = 0; i < N_SAMPLE; i++) {
        metropolis(x, delta, sigma, mu);
        fout << fixed << setprecision(8) << x << "\n";
    }
    fout.close();
}

// ════════════════════════════════════════════════════════════
// SIMULATED ANNEALING
// ════════════════════════════════════════════════════════════

pair<double,double> simulated_annealing(double sigma0, double mu0,
                                         const string& hist_file) {
    double sigma = sigma0, mu = mu0;
    double beta  = BETA_START;

    // Stima iniziale di <H>
    auto [E_cur, err_cur] = vmc_fast(sigma, mu, VMC_BLOCKS_SA, VMC_BSIZE_SA);

    ofstream fhist(hist_file);
    fhist << "# STEP   SIGMA      MU         E_MEAN         "
             "E_ERR          BETA       ACCEPTED\n";

    auto write_row = [&](int step, int acc) {
        fhist << setw(6)  << step
              << setw(10) << fixed << setprecision(5) << sigma
              << setw(10) << mu
              << setw(15) << setprecision(8) << E_cur
              << setw(15) << err_cur
              << setw(12) << setprecision(4) << beta
              << setw(10) << acc << "\n";
    };
    write_row(0, 1);

    cout << "SA start: sigma=" << sigma << " mu=" << mu
         << " <H>=" << E_cur << endl;

    double sigma_best = sigma, mu_best = mu;
    double E_best     = E_cur;

    for (int step = 1; step <= N_SA_STEPS; step++) {
        // Proposta nello spazio dei parametri
        double sigma_new = sigma + rnd.Rannyu(-1, 1) * DELTA_SIGMA;
        double mu_new    = mu    + rnd.Rannyu(-1, 1) * DELTA_MU;

        // Vincoli fisici
        if (sigma_new < 0.05 || mu_new < 0.01) {
            write_row(step, 0);
            beta *= COOLING;
            continue;
        }

        // VMC rapida sulla proposta — usa seed diverso per ogni step
        auto [E_new, err_new] = vmc_fast(sigma_new, mu_new,VMC_BLOCKS_SA, VMC_BSIZE_SA);

        // Accettazione SA
        double dE      = E_new - E_cur;
        double acc_prob = (dE < 0) ? 1.0 : exp(-beta * dE);
        int    accepted = (rnd.Rannyu() < acc_prob) ? 1 : 0;

        if (accepted) {
            sigma = sigma_new;
            mu    = mu_new;
            E_cur = E_new;
            err_cur = err_new;
            if (E_cur < E_best) {
                E_best = E_cur;
                sigma_best = sigma;
                mu_best    = mu;
            }
        }

        write_row(step, accepted);
        beta *= COOLING;

        if (step % 50 == 0) {
            cout << "  step " << setw(4) << step
                 << ": sigma=" << setprecision(4) << sigma
                 << " mu=" << mu
                 << " <H>=" << setprecision(6) << E_cur
                 << " +/- " << err_cur
                 << " beta=" << setprecision(2) << beta << endl;
        }
    }

    fhist.close();
    cout << "SA fine: sigma_best=" << sigma_best
         << " mu_best=" << mu_best
         << " E_best=" << E_best << endl;
    return {sigma_best, mu_best};
}

// ════════════════════════════════════════════════════════════
int main() {

   int seed[4];
   int p1, p2;
   ifstream Primes("Primes");
   if (Primes.is_open()){
      Primes >> p1 >> p2 ;
   } else cerr << "PROBLEM: Unable to open Primes" << endl;
   Primes.close();

   ifstream input("seed.in");
   string property;
   if (input.is_open()){
      while ( !input.eof() ){
         input >> property;
         if( property == "RANDOMSEED" ){
            input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
            rnd.SetRandom(seed,p1,p2);
         }
      }
      input.close();
   } else cerr << "PROBLEM: Unable to open seed.in" << endl;
    cout << "=== Esercizio 8.2 — Simulated Annealing ===" << endl;

    // Punto di partenza
    double sigma0 = 0.5, mu0 = 1.2;

    // SA
    auto [sigma_opt, mu_opt] = simulated_annealing(
        sigma0, mu0, "sa_history.dat");

    // VMC finale estesa con i parametri ottimali
    cout << "\nVMC finale con sigma=" << sigma_opt
         << " mu=" << mu_opt << endl;

    auto [E_opt, E_opt_err] = vmc_full(
        sigma_opt, mu_opt,
        VMC_BLOCKS_FIN, VMC_BSIZE_FIN,
        "energy_opt.dat");

    cout << "<H>_opt = " << E_opt << " +/- " << E_opt_err << endl;

    // Campiona posizioni con i parametri ottimali
    sample_positions(sigma_opt, mu_opt, "positions_opt.dat");

    // Scrivi parametri ottimali su file
    ofstream fopt("optimal_params.dat");
    fopt << "sigma_opt " << sigma_opt  << "\n"
         << "mu_opt    " << mu_opt     << "\n"
         << "E_opt     " << E_opt      << "\n"
         << "E_opt_err " << E_opt_err  << "\n";
    fopt.close();

    rnd.SaveSeed();
    return 0;
}

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
