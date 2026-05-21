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

   double L = 1.;
   double d = 1.5;
   int M = 100000;
   int N = 100;
   int L_block = M/N;
   double pi[N] ={0};

   for(int i=0; i<N; i++){

      int n_hit = 0;

      for(int j=0; j<L_block; j++){

         double x_c = rnd.Rannyu(0., d/2.);   //distanza del centro della sbarra rispetto alle righe

         //ora per evitare di usare pigreco nel generatore di angoli casuali tra [0,2pi)
         //calcolo l'angolo generando una direzione angolare casuale (x,y) e calcolando il seno dell'angolo geometricamente
         double x, y, r2;
         do{
            x = rnd.Rannyu(-1.,1.);
            y = rnd.Rannyu(-1., 1.);
            r2 = pow(x,2.)+pow(y,2.);
         }while (r2 > 1. || r2==0.);

         double sin_theta = abs(y)/sqrt(r2);
         
         //per incrociare deve essere x_c <= L/2*sin(theta), con theta angolo della sbarra con riga
         if(x_c <= (L/2.)*sin_theta)
            n_hit++;
      }

      pi[i] = 2.*L*L_block/(n_hit*d);
   }

   double media[N] = {0};
   double media2[N] = {0};
   double error_prog[N] = {0};

   for(int i=0; i<N; i++){
      double somma = 0.;
      double somma2 = 0.;
      for(int j=0; j<=i; j++){
         somma = somma + pi[j];
         somma2 = somma2 + pow(pi[j],2.);
      }
      media[i] = somma/(i+1);
      media2[i] = somma2/(i+1);
      error_prog[i] = error(media, media2, i);
   }

   ofstream out("pi.dat");
   for(int i=0; i<N; i++){
      out << (i+1)*L_block << " " << media[i] << " " << error_prog[i] << endl;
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
