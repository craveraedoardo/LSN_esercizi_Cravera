#include <iostream>
#include <fstream>
#include <string>
#include <cstdlib>
#include <cmath>
#include <vector>
#include "random.h"

using namespace std;

int main() {

    Random rnd;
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

    const int    M       = 10000; 
    const int    N_steps = 100;    
    const int    N_block = 100;   
    const int    L_block = M / N_block; 
    const double a       = 1.0;

    // ----------------------------------------------------------
    // STRUTTURE DATI PER IL DATA-BLOCKING
    //
    // Per ogni passo i e ogni blocco b, accumuliamo r^2.
    // block_r2_lat[b][i] = media di r^2 al passo i nel blocco b
    // ----------------------------------------------------------
    // [N_block][N_steps+1]: +1 perché il passo 0 (origine) è incluso
    vector<vector<double>> block_r2_lat(N_block, vector<double>(N_steps + 1, 0.0));
    vector<vector<double>> block_r2_con(N_block, vector<double>(N_steps + 1, 0.0));

    for (int b = 0; b < N_block; b++) {

        double sum_r2_lat[N_steps + 1] = {0};
        double sum_r2_con[N_steps + 1] = {0};

        for (int w = 0; w < L_block; w++) {

            // VERSIONE 1: RETICOLO CUBICO
            double x_lat = 0., y_lat = 0., z_lat = 0.;
            sum_r2_lat[0] += 0.; // all'origine r^2 = 0
            for (int i = 1; i <= N_steps; i++) {
                double r = rnd.Rannyu();
                double k[6] = {0};
                for(int l=0; l<6; l++){
                if(r<double(l+1)/6. && r>double(l)/6.)
                    k[l] = a;
                }
                x_lat += k[0];
                x_lat -= k[1];
                y_lat += k[2];
                y_lat -= k[3];
                z_lat += k[4];
                z_lat -= k[5];

                sum_r2_lat[i] += x_lat*x_lat + y_lat*y_lat + z_lat*z_lat;
            }

            // VERSIONE 2: CONTINUO

            double x_con = 0.0, y_con = 0.0, z_con = 0.0;
            sum_r2_con[0] += 0.0;

            for (int i = 1; i <= N_steps; i++) {
                double theta = rnd.Rannyu(0., M_PI);
                double phi = rnd.Rannyu(0., 2.*M_PI);

                x_con += a*sin(theta)*cos(phi);
                y_con += a*sin(theta)*sin(phi);
                z_con += a*cos(theta);

                sum_r2_con[i] += x_con*x_con + y_con*y_con + z_con*z_con;
            }
        }

        // Media di r^2 nel blocco b per ogni passo
        for (int i = 0; i <= N_steps; i++) {
            block_r2_lat[b][i] = sqrt(sum_r2_lat[i] / L_block);
            block_r2_con[b][i] = sqrt(sum_r2_con[i] / L_block);
        }
    }

   
    ofstream out("rw_results.dat");

    for (int i = 0; i <= N_steps; i++) {

        double s_lat = 0.;
        double s2_lat = 0.;
        double s_con = 0.; 
        double s2_con = 0.;

        for (int b = 0; b < N_block; b++) {
            s_lat  += block_r2_lat[b][i];
            s2_lat += block_r2_lat[b][i] * block_r2_lat[b][i];
            s_con  += block_r2_con[b][i];
            s2_con += block_r2_con[b][i] * block_r2_con[b][i];
        }

        double mean_lat = s_lat  / N_block;
        double mean_con = s_con  / N_block;

        double err_r2_lat = sqrt((s2_lat / N_block - mean_lat * mean_lat)/ (N_block - 1));
        double err_r2_con = sqrt((s2_con / N_block - mean_con * mean_con)/(N_block - 1));

        out << i << " " << mean_lat << " " << err_r2_lat << " " << mean_con << " " << err_r2_con << endl;
        
    }

    out.close();

    return 0;
}