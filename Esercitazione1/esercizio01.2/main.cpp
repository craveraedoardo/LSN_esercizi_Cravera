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

   int N[4] = {1, 2, 10, 100};
   int M = 10000;
   double somma_standard[M] = {0};
   double somma_exponential[M] = {0};
   double somma_lorentzian[M] = {0};

   ofstream out;
   for(int k=0; k<4; k++){
      out.open("dati"+to_string(N[k]));
      for(int i=0; i<M; i++){
         for(int j=0; j<N[k]; j++){
            somma_standard[i] = somma_standard[i] + rnd.Rannyu();
            somma_exponential[i] = somma_exponential[i] + rnd.Exponential(1.);
            somma_lorentzian[i] = somma_lorentzian[i] + rnd.Lorentzian(0., 1.);
         }
         out << i+1 << " " << somma_standard[i] << " " << somma_exponential[i] << " " << somma_lorentzian[i] << endl;
      }
      out.close();
   }
   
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
