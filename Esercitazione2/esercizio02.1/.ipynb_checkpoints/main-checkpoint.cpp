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

   int M = 10000;
   int N = 100;
   int L = M/N;
   double media_I[N] = {0};
   double media_I2[N] = {0};

   for(int i=0; i<N; i++){
      double somma = 0;
      for(int j=0; j<L; j++){
         double x = rnd.Rannyu();
         somma += M_PI/2.*cos(M_PI/2.*x);
      }
      media_I[i] = somma/L;
      media_I2[i] = pow(media_I[i],2);
   }

   double somma_prog[N] = {0};
   double somma_prog2[N] = {0};

   double errore_prog[N] = {0};

   ofstream out("uniforme.dat");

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

   for(int i=0; i<N; i++){
      media_I[i]=0.;
      media_I2[i]=0.;
      somma_prog[i]=0.;
      somma_prog2[i]=0.;
      errore_prog[i]=0.;
   }

   //Uso distrib. d(x)=3/2(1-x^2) normalizzata da pi/2(1-x^2) (motivata da taylor nella forma)
   for(int i=0; i<N; i++){
      double somma = 0.;
      for(int j=0; j<L; j++){
         double x;
         double y;
         do{
            x = rnd.Rannyu();
            y = rnd.Rannyu(0., 3./2.);
         } while (y > 3./2.*(1.-pow(x,2.)));
         
         somma += M_PI*cos(M_PI/2.*x)/(3.*(1.-pow(x,2.)));
      }
      media_I[i] = somma/L;
      media_I2[i] = pow(media_I[i],2);
   }

   out.open("non_unif.dat");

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
