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

double psi(double x, double sigma, double mu){
   return exp(-pow(x-mu, 2.)/(2.*pow(sigma, 2.))) + exp(-pow(x+mu, 2.)/(2.*pow(sigma, 2.)));
}

double d2psi(double x, double sigma, double mu){

   double g1 = exp(-pow((x-mu), 2.)/(2*pow(sigma, 2.)));
   double g2 = exp(-pow((x+mu), 2.)/(2*pow(sigma, 2.)));

   double term1 = (pow((x-mu), 2.)/pow(sigma, 4.) - 1./pow(sigma, 2.))*g1;
   double term2 = (pow((x+mu), 2.)/pow(sigma, 4.) - 1./pow(sigma, 2.))*g2;

   return term1 + term2;
}

double E_loc(double x, double sigma, double mu){
   double T = -0.5*d2psi(x, sigma, mu)/psi(x, sigma, mu);
   double V = (pow(x, 4.) - 5./2.*pow(x, 2.))/psi(x, sigma, mu);

   return T + V ;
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

   int N = 100;
   int M = 10000;
   double L = M/N;

   double mu = 1.2;
   double sigma = 0.5;
   double delta = 1.5;
   double x = 0.;

   double media_I[N] = {0};
   double media_I2[N] = {0};

   for(int i=0; i<N; i++){
      double somma = 0.;
      for(int j=0; j<L; j++){

         double x_new = x + rnd.Rannyu(-delta, delta);

         double p_new = pow(psi(x_new, sigma, mu), 2.);
         double p = pow(psi(x, sigma, mu), 2.);

         double A = min(1., p_new/p);

         if(rnd.Rannyu() < A){
            x = x_new;
            somma += pow(psi(x, sigma, mu), 2.)*E_loc(x, sigma, mu);
         }
         else{
            somma += pow(psi(x, sigma, mu), 2.)*E_loc(x, sigma, mu);
         }

      }
      media_I[i] = somma/L;
      media_I2[i] = pow(media_I[i],2);
   }

   double somma_prog[N] = {0};
   double somma_prog2[N] = {0};

   double errore_prog[N] = {0};

   ofstream out("valor_medio_H.dat");

   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog[i] = somma_prog[i] + media_I[j];
         somma_prog2[i] = somma_prog2[i] + media_I2[j];
      }
      somma_prog[i] = somma_prog[i] / (i+1);
      somma_prog2[i] = somma_prog2[i] / (i+1);
      errore_prog[i]=error(somma_prog, somma_prog2, i);
      if(out.is_open())
         out << i+1 << " " << somma_prog[i] << " " << errore_prog[i] << endl;
      else
         cout << "Impossibile stampare punti" << endl;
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
