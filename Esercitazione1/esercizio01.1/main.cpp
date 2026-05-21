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

double error(double* average, double* average2, int n){
   if(n==0)
      return 0;
   else
      return sqrt((average2[n]-pow(average[n],2))/n);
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

   int M = 100000;
   int N=100;
   int L=M/N;

   double media[N] = {0};
   double media2[N] = {0};

   double somma_prog[N] = {0};
   double somma_prog2[N] = {0};

   double errore_prog[N] = {0};

   for(int i=0; i<N; i++){
      double somma = 0;
      for(int j=0; j<L; j++){
         somma = somma + rnd.Rannyu();
      }
      media[i] = somma/L;
      media2[i] = pow(media[i],2);
   }

   ofstream out("punti.dat");

   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog[i] = somma_prog[i] + media[j];
         somma_prog2[i] = somma_prog2[i] + media2[j];
      }
      somma_prog[i] = somma_prog[i] / (i+1);
      somma_prog2[i] = somma_prog2[i] / (i+1);
      errore_prog[i]=error(somma_prog, somma_prog2, i);
      if(out.is_open())
         out << somma_prog[i]-0.5 << " " << errore_prog[i] << endl;
      else
         cout << "Impossibile stampare punti" << endl;
   }
   out.close();

//2
   for(int i=0; i<N; i++){    
      media[i] = 0;
      media2[i] = {0};
      somma_prog[i] = {0};
      somma_prog2[i] = {0};
      errore_prog[i] = {0};
   }

   for(int i=0; i<N; i++){
      double somma = 0;
      for(int j=0; j<L; j++){
         somma = somma + pow(rnd.Rannyu()-0.5, 2);
      }
      media[i] = somma/L;
      media2[i] = pow(media[i], 2);
   }
   
   out.open("punti2.dat");

   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog[i] = somma_prog[i] + media[j];
         somma_prog2[i] = somma_prog2[i] + media2[j];
      }
      somma_prog[i] = somma_prog[i]/(i+1);
      somma_prog2[i] = somma_prog2[i]/(i+1);
      errore_prog[i] = error(somma_prog, somma_prog2, i);
      out << somma_prog[i]-1./12 << " " << errore_prog[i] << endl;
   }
   out.close();
   
//3

   M=100;
   int n=10000;
   int expected = n/M;
   out.open("punti3.dat");

   for(int i=0; i<expected; i++){
      double bins[M] = {0};

      for(int j=0; j<n; j++){
         double r = rnd.Rannyu();   //genero numeri casauali
         int indice = (int) (r*M);  //mappo [0,1) in [0,M-1)
         bins[indice] = bins[indice] + 1;    //alzo il contatore
      }

      double chi2 = 0;

      for(int j=0; j<M; j++){
         chi2 = chi2 + pow(bins[j] - expected, 2)/expected;
      }

      out << (i+1) << " " << chi2 << endl;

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
