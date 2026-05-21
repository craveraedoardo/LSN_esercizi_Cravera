/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

/*************************************************************
 * ex8_1.cpp  —  Esercizio 8.1
 * Variational Monte Carlo per particella quantistica 1D
 *
 *   V(x) = x^4 - (5/2)x^2      (doppio pozzo)
 *
 *   Psi_T(x; sigma, mu) = exp(-(x-mu)^2 / 2sigma^2)
 *                        + exp(-(x+mu)^2 / 2sigma^2)
 *
 *   hbar = m = 1
 *
 * Output:
 *   energy.dat      —  data blocking su <H>
 *   positions.dat   —  campioni da |Psi_T|^2 (per grafico)
 *
 * Compilazione:
 *   g++ -O2 -std=c++17 -o ex8_1 ex8_1.cpp -lm
 *
 * Uso:
 *   ./ex8_1 <sigma> <mu>
 *   (default: sigma=0.6, mu=1.1)
 *************************************************************/

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include "random.h"

using namespace std;

// ── Parametri simulazione ─────────────────────────────────
const int    N_BLOCKS     = 100;
const int    BLOCK_SIZE   = 100;    // step per blocco
const int    N_TUNE       = 20000;   // step di equilibrazione + tuning
const int    N_SAMPLE     = 10000;  // posizioni da campionare per il grafico
const double TARGET_ACC   = 0.50;    // acceptance rate desiderato

// ── RNG ───────────────────────────────────────────────────
Random rnd;

// ── Funzioni fisiche ──────────────────────────────────────

// Potenziale: doppio pozzo
double V(double x) {
    return x*x*x*x - 2.5*x*x;
}

// |Psi_T(x)|^2
double psi_sq(double x, double sigma, double mu) {
    double gp  = exp(-0.5 * pow((x - mu) / sigma, 2));
    double gm  = exp(-0.5 * pow((x + mu) / sigma, 2));
    double psi = gp + gm;
    return psi * psi;
}

double energy_local(double x, double sigma, double mu) {
    double sig2 = sigma * sigma;
    double sig4 = sig2  * sig2;

    double gp   = exp(-0.5 * pow((x - mu) / sigma, 2));
    double gm   = exp(-0.5 * pow((x + mu) / sigma, 2));
    double psi  = gp + gm;

    double d2gp = gp * (pow(x - mu, 2) / sig4 - 1.0 / sig2);
    double d2gm = gm * (pow(x + mu, 2) / sig4 - 1.0 / sig2);

    return -0.5 * (d2gp + d2gm) / psi + V(x);
}

// ── Passo Metropolis ──────────────────────────────────────
// Modifica x in-place, restituisce 1 se accettato
int metropolis(double& x, double delta, double sigma, double mu) {
    double x_new   = x + rnd.Rannyu(-delta, delta);
    double psi_old = psi_sq(x,     sigma, mu);
    double psi_new = psi_sq(x_new, sigma, mu);
    double ratio   = (psi_old > 1e-300) ? psi_new / psi_old : 1.0;
    if (rnd.Rannyu() < ratio) { x = x_new; return 1; }
    return 0;
}

// ── Tuning automatico di delta ────────────────────────────
double tune_delta(double& x, double sigma, double mu) {
    double delta = 1.5;
    for (int iter = 0; iter < 10; iter++) {
        int n_acc = 0;
        for (int i = 0; i < N_TUNE / 10; i++)
            n_acc += metropolis(x, delta, sigma, mu);
        double acc = double(n_acc) / (N_TUNE / 10);
        if      (acc < TARGET_ACC - 0.05) delta *= 0.90;
        else if (acc > TARGET_ACC + 0.05) delta *= 1.10;
    }
    return delta;
}

// ── Errore statistico (deviazione standard della media) ──
double stat_error(double sum, double sum2, int n) {
    if (n <= 1) return 0.0;
    double mean  = sum  / n;
    double mean2 = sum2 / n;
    return sqrt(max(0.0, mean2 - mean * mean) / (n - 1));
}

// ── VMC con data blocking ─────────────────────────────────
pair<double,double> run_vmc(double sigma, double mu, const string& energy_file) {
    double x = 1.0;

    // Tuning del passo
    double delta = tune_delta(x, sigma, mu);

    // Data blocking
    double global_av  = 0.0;
    double global_av2 = 0.0;

    ofstream fout(energy_file);
    fout << "# BLOCK      BLOCK_MEAN       PROG_AVE        PROG_ERR" << endl;

    for (int b = 0; b < N_BLOCKS; b++) {
        double block_sum = 0.0;
        for (int s = 0; s < BLOCK_SIZE; s++) {
            metropolis(x, delta, sigma, mu);
            block_sum += energy_local(x, sigma, mu);
        }
        double block_mean = block_sum / BLOCK_SIZE;
        global_av  += block_mean;
        global_av2 += block_mean * block_mean;

        double prog_mean = global_av  / (b + 1);
        double prog_err  = stat_error(global_av, global_av2, b + 1);

        fout << setw(7)  << b + 1
             << setw(16) << fixed << setprecision(8) << block_mean
             << setw(16) << prog_mean
             << setw(16) << prog_err << "\n";
    }
    fout.close();

    double E_mean = global_av  / N_BLOCKS;
    double E_err  = stat_error(global_av, global_av2, N_BLOCKS);
    return {E_mean, E_err};
}

// ── Campionamento posizioni da |Psi_T|^2 ─────────────────
void sample_positions(double sigma, double mu,
                      const string& pos_file) {
    double x = 1.0;
    double delta = tune_delta(x, sigma, mu);

    ofstream fout(pos_file);
    fout << "# x\n";
    for (int i = 0; i < N_SAMPLE; i++) {
        metropolis(x, delta, sigma, mu);
        fout << fixed << setprecision(8) << x << "\n";
    }
    fout.close();
}

// ════════════════════════════════════════════════════════════
int main(int argc, char* argv[]) {
   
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

    double sigma = 0.6;
    double mu    = 1.1;

    cout << "=== Esercizio 8.1 — VMC ===" << endl;
    cout << "sigma = " << sigma << "  mu = " << mu << endl;
    cout << "N_blocks = " << N_BLOCKS
         << "  block_size = " << BLOCK_SIZE << endl;

    auto [E, dE] = run_vmc(sigma, mu, "energy.dat");
    cout << "<H> = " << E << " +/- " << dE << endl;

    cout << "Campionamento posizioni..." << endl;
    sample_positions(sigma, mu, "positions.dat");

    cout << "Output in output_81/" << endl;

    rnd.SaveSeed();
   return 0;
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
