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
#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <string>
#include <mpi.h>
#include "random.h"
#include <vector>

using namespace std;

Random rnd;
int N_CITIES = 34;
int POPULATION_SIZE = 500;
int N_GEN = 2000;
int N_migr = 20;
double p_selection = 5.;
double p_crossover = 0.65;
double p_pair_permutation  = 0.08;
double p_shift = 0.08;
double p_permutation = 0.05;
double p_inversion = 0.08;

struct CostComparator {
    const vector<double>& costs;
    CostComparator(const vector<double>& c) : costs(c) {}
    bool operator()(int a, int b) const {
        return costs[a] < costs[b];
    }
};

vector<pair<double, double>> gen_circle(int n){
   vector<pair<double, double>> città;
   for(int i=0; i<n; i++){
      double theta = 2*M_PI*i/n;
      città.push_back({cos(theta), sin(theta)});
   }
   return città;
};

vector<pair<double, double>> gen_unif(int n){
   vector<pair<double, double>> città;
   for(int i=0; i<n; i++){
      città.push_back({rnd.Rannyu(), rnd.Rannyu()});
   }
   return città;
};

double d(pair<double, double> a, pair<double, double> b){
   return sqrt(pow(a.first - b.first, 2.) + pow(a.second - b.second, 2.));
};

double cost(vector<int> individuo, vector<pair<double, double>> città){
   int n = individuo.size();
   double L = 0.;
   for(int i=0; i<n; i++){
      L += d(città[individuo[i]], città[individuo[(i+1) % n]]);
   }
   return L;
};

bool check(vector<int> individuo){
   int n = individuo.size();

   //posizione iniziale sempre uguale
   if(individuo[0] != 0) 
      return false;
   
   vector<bool> visited(n, false);

   //visito solo una volta
   for(int c : individuo){
      if(c>=n || c<0)
         return false;
      if(visited[c])
         return false;
      
      visited[c] = true;
   }

   //visito tutte le città
   for(bool b : visited){
      if(!b)
         return false;
   }

   return true;
};

int selection(int M) {
    return int(M * pow(rnd.Rannyu(), p_selection));
};

vector<int> gen_individuo(int n){
   vector<int> individuo(n);
   iota(individuo.begin(), individuo.end(), 0);
   for(int i=1; i<n; i++){
      int j = 1 + int(rnd.Rannyu()*i);
      swap(individuo[i], individuo[j]);
   }
   return individuo;
};

vector<int> m_pair_permutation(vector<int> ind){
   int n = ind.size();
   int i = int(rnd.Rannyu()*(n-1))+1;
   int j = int(rnd.Rannyu()*(n-1))+1;

   while(i == j)
      j = int(rnd.Rannyu()*n-1)+1;
   
   swap(ind[i], ind[j]);
   return ind;
};

vector<int> m_shift(vector<int> ind){
   int n = ind.size();
   //uso solo sottovettore [1, n-1]
   int length   = n - 1;                              // lunghezza parte mobile
   int m     = 1 + int(rnd.Rannyu() * (length/2)); // blocco da spostare
   int start = int(rnd.Rannyu() * length);          // posizione nel sottovettore
   int shift = 1 + int(rnd.Rannyu() * (length-1)); // spostamento (≥1)
 
   vector<int> seg(ind.begin()+1, ind.end()); //copia del sottovettore [1, n-1]

   vector<int> block;
   for (int i = 0; i < m; i++)
      block.push_back(seg[(start+i) % length]); //(start+i) % length in modo che non sfori ma torni all'inizio

   vector<int> rest; //elementi rimanenti dell'indiviuo originale non cambiati
   vector<bool> in_block(length, false); //marcatore degli elementi del blocco
   for (int i = 0; i < m; i++) 
      in_block[(start+i)%length] = true; //segno elementi appartenenti al blocco
   for (int i = 0; i < length; i++)
      if (!in_block[i]) 
         rest.push_back(seg[i]); // carico su rest elementi fuori dal blocco

   int ins = shift % int(rest.size()); //posizione di inserimento del blocco
   vector<int> new_seg;
   new_seg.insert(new_seg.end(), rest.begin(), rest.begin()+ins); //da 0 fino a ins-1
   new_seg.insert(new_seg.end(), block.begin(), block.end()); //il blocco inserito in ins
   new_seg.insert(new_seg.end(), rest.begin()+ins, rest.end()); //inserito il resto

   //ricopio vettore shiftato
   ind[0] = 0;
   for (int i = 0; i < length; i++) 
      ind[i+1] = new_seg[i];

   return ind;
};

vector<int> m_permutation(vector<int> ind){
   int n   = ind.size();

   int len = n - 1;
   if (len < 4) 
      return ind; //se meno di 4 non si può eseguire il comando in maniera non banale

   int m = 1 + int(rnd.Rannyu() * (len/2 - 1)); //i due blocchi non possono coprire l'intera lunghezza
   
   int max_first_block = len - 2*m; //massimo valore di inizio del primo blocco
   if (max_first_block < 1) 
      return ind;

   int a = 1 + int(rnd.Rannyu() * max_first_block);  //inizio primo blocco (il secondo inizierà in a+m)
   for (int i = 0; i < m; i++)
      swap(ind[a+i], ind[a+m+i]);

   return ind;
};

vector<int> m_inversion(vector<int> ind){
   int n = ind.size();

   int m     = 2 + int(rnd.Rannyu() * (n-2)); //lunghezza del blocco
   int start = 1 + int(rnd.Rannyu() * (n-m)); //inizio del'inversione

   reverse(ind.begin()+start, ind.begin()+start+m);

   return ind;
};

vector<int> mutate(vector<int> ind){
   if(rnd.Rannyu() < p_inversion)
      ind = m_inversion(ind);
   if(rnd.Rannyu() < p_pair_permutation)
      ind = m_pair_permutation(ind);
   if(rnd.Rannyu() < p_permutation)
      ind = m_permutation(ind);
   if(rnd.Rannyu() < p_shift)
      ind = m_shift(ind);

   return ind;
};

vector<int> make_child(vector<int> par1, vector<int> par2, int n, int cut){
   vector<int> child(n, -1);
   child[0] = 0;

   //copio il segmento [1..cut] dal primo genitore
   for (int i = 1; i <= cut; i++)
      child[i] = par1[i];

   //marco gli elementi già usati
   vector<bool> used(n, false);
   used[0] = true;
   for (int i = 1; i <= cut; i++)
      used[child[i]] = true;

   // riempio il resto con elementi del secondo genitore
   int fill = cut + 1; //prossimo indice da riempire

   for (int i = 1; i < n && fill < n; i++) {
      if (!used[par2[i]]){
         child[fill++] = par2[i];
         used[par2[i]] = true;
      }
   }
   return child;
};

pair<vector<int>, vector<int>> crossover(vector<int> ind1, vector<int> ind2){
   int n   = ind1.size();
   int cut = 1 + (int)(rnd.Rannyu() * (n - 2));
   return {make_child(ind1, ind2, n, cut), make_child(ind2, ind1, n, cut) };
};

void sort_population(vector<vector<int>>& pop, vector<double>& costs) {
   int n = pop.size();
   vector<int> index(n);
   iota(index.begin(), index.end(), 0);
   sort(index.begin(), index.end(), CostComparator(costs)); //ordino gli indici degli individui in base alla funzione costo

   vector<vector<int>> temp(n);
   vector<double> cost_temp(n);
   for (int i = 0; i < n; ++i) {
      temp[i]  = pop[index[i]];
      cost_temp[i] = costs[index[i]];
   }
   pop   = move(temp);
   costs = move(cost_temp);
};

void run_ga(string& city_type, vector<pair<double,double>>& cities, string& out_dir, int rank, int size) {
   int n = cities.size();

   //scrivo coordinate città
   ofstream fc(out_dir+"/cities.dat");
   fc << "# x  y\n";
   for (auto& [x,y] : cities)
      fc << fixed << setprecision(8) << x << "  " << y << "\n";
   fc.close();

   //popolazione iniziale valida
   vector<vector<int>> pop(POPULATION_SIZE);
   for (auto& ind : pop){
      ind = gen_individuo(n);
      if (!check(ind)) throw runtime_error("Individuo iniziale non valido!");
   }

   //calcolo costi
   vector<double> costs(POPULATION_SIZE);
   for (int i = 0; i < POPULATION_SIZE; ++i)
      costs[i] = cost(pop[i], cities);

   //ordino per operatore di selezione
   sort_population(pop, costs);

   ofstream fev(out_dir+"/evolution.dat");
   fev << "# GEN   L1_BEST      L1_HALF_AVE\n";

   cout << "GA " << city_type << " rank " << rank << ": " << N_GEN << " gen, " << POPULATION_SIZE << " individui" << endl;

   //ciclo generazionale
   for (int gen = 0; gen < N_GEN; ++gen){
      vector<vector<int>> new_pop;
      vector<double> new_costs;
      new_pop.reserve(POPULATION_SIZE);
      new_costs.reserve(POPULATION_SIZE);

      //elitismo
      new_pop.push_back(pop[0]);
      new_costs.push_back(costs[0]);

      //mutazioni e figli
      while (int(new_pop.size()) < POPULATION_SIZE){
         //crossover
         if (rnd.Rannyu() < p_crossover){
            int i1 = selection(POPULATION_SIZE);
            int i2;
            do{
               i2 = selection(POPULATION_SIZE); 
            }while (i2 == i1);

            auto [c1, c2] = crossover(pop[i1], pop[i2]);
            c1 = mutate(c1);
            c2 = mutate(c2);

            if(check(c1)){
               new_pop.push_back(c1);
               new_costs.push_back(cost(c1, cities));
            }
            if(int(new_pop.size()) < POPULATION_SIZE && check(c2)){
               new_pop.push_back(c2);
               new_costs.push_back(cost(c2, cities));
            }
         }else{
            int i1 = selection(POPULATION_SIZE);
            vector<int> child = mutate(pop[i1]);
            if(check(child)){
               new_pop.push_back(child);
               new_costs.push_back(cost(child, cities));
            }
         }
      }

      pop = move(new_pop);
      costs = move(new_costs);

      sort_population(pop, costs);

      //migrazione
      if((gen+1)%N_migr == 0 && gen < N_GEN+1){
         vector<int> best = pop[0];
         double best_cost = costs[0];
         
         //mando tutti i best a tutti
         vector<int> all_paths(size * n);
         vector<double> all_costs(size);
         MPI_Allgather(best.data(), n, MPI_INT, all_paths.data(), n, MPI_INT, MPI_COMM_WORLD);
         MPI_Allgather(&best_cost, 1, MPI_DOUBLE, all_costs.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);

         //prendo un continente a caso
         int target = rank;
         while (target == rank)
            target = int(rnd.Rannyu() * size);

         //importo il miglior individuo del target
         vector<int> imported(n);
         for (int i = 0; i < n; ++i)
            imported[i] = all_paths[target * n + i];
         double imported_cost = all_costs[target];

         //sostituisco il peggiore se l'importato è meglio
         if (imported_cost < costs.back()) {
            pop.back() = imported;
            costs.back() = imported_cost;
            //riordino dopo la sostituzione
            sort_population(pop, costs);
         }
      }

      double L1_best = costs[0];
      double L1_half = 0.0;
      int half = POPULATION_SIZE / 2;
      for (int i = 0; i < half; ++i) L1_half += costs[i];
      L1_half /= half;

      fev << setw(6) << gen << setw(14) << fixed << setprecision(8) << L1_best << setw(14) << L1_half << "\n";

      if((gen + 1) % 200 == 0)
         cout << "rank " << rank << " gen " << setw(5) << gen + 1 << "  L1_best=" << setprecision(5) << L1_best << "  L1_half=" << L1_half << endl;
   }
   fev.close();

   ofstream fb(out_dir + "/best_path.dat");
   fb << "# idx  x  y\n";
   for (int idx : pop[0])
      fb << setw(4) << idx << setw(14) << fixed << setprecision(8) << cities[idx].first << setw(14) << cities[idx].second << "\n";
   int idx0 = pop[0][0];
   fb << setw(4) << idx0 << setw(14) << cities[idx0].first << setw(14) << cities[idx0].second << "\n";
   fb.close();

   cout << "rank " << rank << " Migliore finale: L1=" << costs[0] << endl;
};
 
int main (int argc, char *argv[]){
   MPI_Init(&argc, &argv);
   int rank, size;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);
   MPI_Comm_size(MPI_COMM_WORLD, &size);

   if (size > 11) {
      if (rank == 0){
         cerr << "Attenzione: sono stati richiesti " << size << " processi" << endl;
         return -1;
      }
   }

   string mode;
   if(argc > 1){
      mode = string(argv[1]);
   }else{
      mode = "circle";
   }

   if(mode != "circle" && mode != "square"){
      if(rank == 0)
         cerr << "Uso: ./main.exe <circle|square>" << endl;
      MPI_Finalize();
      return 1;
   }
 
   int seed[4];
   int ind1, ind2;
   ifstream Primes("Primes");
   if (Primes.is_open()){
      Primes >> ind1 >> ind2 ;
   } else cerr << "PROBLEM: Unable to open Primes" << endl;
   Primes.close();

   ifstream input("seed.in");
   string property;
   if (input.is_open()){
      while ( !input.eof() ){
         input >> property;
         if( property == "RANDOMSEED" ){
            input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
            rnd.SetRandom(seed,ind1,ind2);
         }
      }
      input.close();
   } else cerr << "PROBLEM: Unable to open seed.in" << endl;
 
   //il rank 0 genera le città, poi le trasmette a tutti
   vector<pair<double, double>> cities;
   vector<double> cities_flat(2 * N_CITIES);
   if(rank == 0){
      if(mode == "circle") 
         cities = gen_circle(N_CITIES);
      else 
         cities = gen_unif(N_CITIES);
      for(int i = 0; i < N_CITIES; ++i){
         cities_flat[2 * i] = cities[i].first;
         cities_flat[2 * i + 1] = cities[i].second;
      }
   }
   MPI_Bcast(cities_flat.data(), 2 * N_CITIES, MPI_DOUBLE, 0, MPI_COMM_WORLD);
   if(rank != 0){
      cities.resize(N_CITIES);
      for (int i = 0; i < N_CITIES; ++i)
         cities[i] = {cities_flat[2 * i], cities_flat[2 * i + 1]};
   }

   string out_dir;
   if(mode == "circle") out_dir = "output_circle/output_circle_rank"+to_string(rank);
   if(mode == "square") out_dir = "output_square/output_square_rank" + to_string(rank);
 
   run_ga(mode, cities, out_dir, rank, size);

   rnd.SaveSeed();

   MPI_Finalize();
   return 0;
};

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
