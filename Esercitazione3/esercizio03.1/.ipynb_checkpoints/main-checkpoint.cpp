/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <iostream>
#include <fstream>
#include <string>
#include <cstdlib>
#include <cmath>
#include <vector>
#include "random.h"

using namespace std;

double error(double* media, double* media2, int n){
   if(n==0)
      return 0;
   else
      return sqrt((media2[n]-pow(media[n], 2))/n);
}
 
int main (int argc, char *argv[]){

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

   double S0 = 100.;
   double T = 1.;
   double K = 100.;
   double r = 0.1;
   double sigma = 0.25;
   int M = 10000;
   int N = 100;
   int L = M/N;

   double media_C[N] = {0.};
   double media2_C[N] = {0.};
   double media_P[N] = {0.};
   double media2_P[N] = {0.};

   double media_C_disc[N] = {0.};
   double media2_C_disc[N] = {0.};
   double media_P_disc[N] = {0.};
   double media2_P_disc[N] = {0.};

//CALCOLO

   for(int i=0; i<N; i++){
      //===============================================
      //METODO DIRETTO
      //================================================
      double somma_C = 0.;
      double somma_P = 0.;

      for(int j=0; j<L; j++){
         double Z = rnd.Gauss(0., 1.);
         double S = S0*exp((r - pow(sigma, 2.)/2.)*T + sigma*Z*sqrt(T));

         double C = exp(-r*T)*max(0., S - K);
         double P = exp(-r*T)*max(0., K - S);

         somma_C += C;
         somma_P += P;
      }

      media_C[i] = somma_C/L;
      media2_C[i] = pow(media_C[i], 2.);

      media_P[i] = somma_P/L;
      media2_P[i] = pow(media_P[i], 2.);

      //===========================================================
      //METODO DISCRETO
      //==========================================================
      somma_C = 0.;
      somma_P = 0.;
      for(int j=0; j<L; j++){
         double S = S0;
         for(int n=0; n<100; n++){
            double Z = rnd.Gauss(0., 1.);
            S = S*exp((r - pow(sigma, 2.)/2.)*1./100. + sigma*Z*sqrt(1./100.));
         }
            
         double C = exp(-r*T)*max(0., S - K);
         double P = exp(-r*T)*max(0., K - S);

         somma_C += C;
         somma_P += P;
      }

      media_C_disc[i] = somma_C/L;
      media2_C_disc[i] = pow(media_C_disc[i], 2.);

      media_P_disc[i] = somma_P/L;
      media2_P_disc[i] = pow(media_P_disc[i], 2.);

   }

//DATA BLOCKING

   double somma_prog_C[N] = {0.};
   double somma2_prog_C[N] = {0.};

   double somma_prog_P[N] = {0.};
   double somma2_prog_P[N] = {0.};

   double errore_prog_C[N] = {0.};
   double errore_prog_P[N] = {0.};

   double somma_prog_C_disc[N] = {0.};
   double somma2_prog_C_disc[N] = {0.};

   double somma_prog_P_disc[N] = {0.};
   double somma2_prog_P_disc[N] = {0.};

   double errore_prog_C_disc[N] = {0.};
   double errore_prog_P_disc[N] = {0.};

   ofstream out("prezzo.dat");

   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog_C[i] += media_C[j];
         somma2_prog_C[i] += media2_C[j];
         
         somma_prog_P[i] += media_P[j];
         somma2_prog_P[i] += media2_P[j];

         somma_prog_C_disc[i] += media_C_disc[j];
         somma2_prog_C_disc[i] += media2_C_disc[j];
         
         somma_prog_P_disc[i] += media_P_disc[j];
         somma2_prog_P_disc[i] += media2_P_disc[j];
      }
      somma_prog_C[i] /= (i+1);
      somma2_prog_C[i] /= (i+1);

      somma_prog_P[i] /= (i+1);
      somma2_prog_P[i] /= (i+1);

      errore_prog_C[i] = error(somma_prog_C, somma2_prog_C, i);
      errore_prog_P[i] = error(somma_prog_P, somma2_prog_P, i);

      somma_prog_C_disc[i] /= (i+1);
      somma2_prog_C_disc[i] /= (i+1);

      somma_prog_P_disc[i] /= (i+1);
      somma2_prog_P_disc[i] /= (i+1);

      errore_prog_C_disc[i] = error(somma_prog_C_disc, somma2_prog_C_disc, i);
      errore_prog_P_disc[i] = error(somma_prog_P_disc, somma2_prog_P_disc, i);

      out << i+1 << " " << somma_prog_C[i] << " " << errore_prog_C[i] << " " 
                        << somma_prog_P[i] << " " << errore_prog_P[i] << " " 
                        << somma_prog_C_disc[i] << " " << errore_prog_C_disc[i] << " " 
                        << somma_prog_P_disc[i] << " " << errore_prog_P_disc[i] << endl;
   }
   out.close();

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
