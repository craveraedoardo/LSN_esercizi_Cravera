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

   int M = 10000;
   int a = 1;
   int N = 100;
   int L = M/N;
   double media[N] = {0};
   double media2[N] = {0};

   for(int i=0; i<N; i++){
      double somma=0;
      for(int s=0; s<L; s++){
         double d2 = 0;
         double x = 0.;
         double y = 0.;
         double z = 0.;
         for(int j=0; j<100; j++){
            double r = rnd.Rannyu();
            double k[6] = {0};
            for(int l=0; l<6; l++){
               if(r<double(l+1)/6. && r>double(l)/6.)
                  k[l] = a;
            }

            x += k[0];
            x -= k[1];
            y += k[2];
            y -= k[3];
            z += k[4];
            z -= k[5];
         }
         d2 = pow(x,2.) + pow(y,2.) + pow(z,2.);
         somma += d2;
      }
      media[i] =sqrt(somma/double(L));
      media2[i] = pow(media[i],2.);
   }



   ofstream out("RW_discreto.dat");
   double somma_prog[N] = {0};
   double somma_prog2[N] = {0};
   double errore_prog[N] = {0};

   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog[i] = somma_prog[i] + media[j];
         somma_prog2[i] = somma_prog2[i] + media2[j];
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

   //02.2

   for(int i=0; i<N; i++){
      media[i] = 0.;
      media2[i] = 0.;
      somma_prog[i] = 0.;
      somma_prog2[i] = 0.;
      errore_prog[i] = 0.;
   }

   for(int i=0; i<N; i++){
      double somma=0;
      for(int s=0; s<L; s++){
         double d2 = 0.;
         double theta = 0.;
         double phi = 0.;
         double x = 0.;
         double y = 0.;
         double z = 0.;
         
         for(int j=0; j<100; j++){
            theta = rnd.Rannyu(0., M_PI);
            phi = rnd.Rannyu(0., 2.*M_PI);

            x += a*sin(theta)*cos(phi);
            y += a*sin(theta)*sin(phi);
            z += a*cos(theta);
         }
         d2 = pow(x,2.) + pow(y,2.) + pow(z,2.);
         somma += d2;
      }
      media[i] =sqrt(somma/double(L));
      media2[i] = pow(media[i],2.);
   }

   out.open("RW_continuo.dat");
   for(int i=0; i<N; i++){
      for(int j=0; j<i+1; j++){
         somma_prog[i] = somma_prog[i] + media[j];
         somma_prog2[i] = somma_prog2[i] + media2[j];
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
