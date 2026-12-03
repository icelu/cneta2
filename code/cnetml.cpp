/*
This file builds phylogenetic tree from integer copy numbers of multiple samples with maximum likelihood approach.
*/

#ifdef _OPENMP
#include <omp.h>    // used for accelerating tree search
#endif

#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>

#include "parse_cn.hpp"
#include "nni.hpp"
// #include "optimization.hpp"
#include "state.hpp"

#include "timing.hpp"
using timing::TimePoint;
using timing::now;
using timing::elapsed_seconds;


typedef std::numeric_limits<double> dbl;

enum OPT_METHOD {GSL, BFGS};
enum SEARCH_METHOD {EVOLUTION, HILLCLIMB, EXHAUST};

// The number of tree for at most 11 samples, become slow with >6 leaves
// int max_tree_num = fact(Ns) * fact(Ns - 1) / exp2(Ns - 1); // For trees
static const int NUM_TREES[] = {1, 1, 3, 15, 105, 945, 10395, 135135, 2027025, 34459425, 654729075};
// The maximum number of samples in the tree which allows exhaustive search
const int LARGE_TREE = 11;


/**************** parameters for hill climbing ****************/
// The number of trees to search before terminating
const int MAX_TREE = 100;
// The maximum number of trees to perturb
const int MAX_TREE1 = 20;
// The maximum number of trees to refine
const int MAX_TREE2 = 5;
// The maximum number of times to refine the final set of trees
const int MAX_PERTURB = 100;
const int MAX_OPT = 10; // max number of optimization for each tree
const int MIN_NSAMPLE_HCLIMB = 5;


// global value for tree search
map<string, int> searched_trees;
bool exhausted_tree_search = false;

gsl_rng* r;

// The seed in use, written into the run summary so that the record travels
// with the result. Set once in main.
unsigned seed_in_use = 0;

// Shuffles and tree generation draw through Rng(r) (see stats.hpp).


// Randomly pick a tree to perturb by ordering string representation of the tree
evo_tree perturb_tree_set(vector<evo_tree>& trees, gsl_rng* r, const Rng& rng){
    int debug = 0;
    if(debug) cout << "\tperturb a set of trees" << endl;

    int count = 0;
    while(true){
        // randomly sample the fit population
        int ind = gsl_rng_uniform_int(r, trees.size());

        // generate a new tree
        evo_tree ttree = perturb_tree(trees[ind], rng);

        string tstring = order_tree_string_uniq(create_tree_string_uniq(ttree));
        if(searched_trees.find(tstring) == searched_trees.end()){
          // mark the tree
          searched_trees[tstring] = 0;
          return ttree;
        }
        else{
          //cout << "Tree already present" << endl;
          count++;
        }

        if(count > MAX_TREE){
          //cout << "\tperturb_tree cannot find new topologies" << endl;
          exhausted_tree_search = true;
          return ttree;
        }
    }
}


/** 
 * @brief: Generate initial set of unique trees, at most Npop trees, either reading from files or generating random coalescence trees 
 * TODO: procedure can be improved for tree listing
 * @param init_tree: indicator of whether to read initial trees from files
 * @param dir_itrees: directory of initial trees
 * @param Ns: number of samples
 * @param Npop: number of trees to generate
 * @param rates: mutation rates for different types of mutations
 * @param tobs: sampling times of different samples
 * @param max_tobs: maximum sampling time
 * @param age: patient age
 * @param max_tree_num: maximum number of initial trees to generate
 * @param cons: indicator of whether to use time constraints
 * @param itree_param: parameters for generating coalescence trees
 * @param debug: debug flag
 * @return vector<evo_tree>: 
 */
// 
vector<evo_tree> get_initial_trees(int init_tree, string dir_itrees, int Ns, int Npop, const vector<double>& rates, const vector<double>& tobs, double max_tobs, int age, int max_tree_num, int cons, const ITREE_PARAM& itree_param, int debug){
    vector<evo_tree> trees;

    if(init_tree){     // read MP trees from files
        assert(dir_itrees != "");
        boost::filesystem::path p(dir_itrees);
        // directory_iterator returns files in file-system order, which differs
        // between machines. The search perturbs these trees in order, so sort
        // the names: otherwise the same seed could take a different path on
        // another computer even though it read the same set of trees.
        vector<string> tree_files;
        for (auto&& x : boost::filesystem::directory_iterator(p)){
            tree_files.push_back(x.path().string());
        }
        sort(tree_files.begin(), tree_files.end());
        for (const string& fname : tree_files){
            evo_tree rtree = read_parsimony_tree(fname, Ns, rates, tobs, r, age, cons);

            if(cons && !is_tree_valid(rtree, *max_element(tobs.begin(), tobs.end()), age, cons)){
                // cout << "Adjust the initial tree by time constraint" << endl;
                cout << "adjusted tree is not valid under time constraint: " << rtree.make_newick() << endl;
                continue;
            }

            rtree.score = -MAX_NLNL;
            trees.push_back(rtree);

            string tstring = order_tree_string_uniq(create_tree_string_uniq(rtree));
            if(searched_trees.find(tstring) == searched_trees.end()){
                searched_trees[tstring] = 0;
            }
        }
    }else{
        int n = (max_tree_num < Npop) ? max_tree_num: Npop;
        if(debug) cout << "generating " << n << " start trees" << endl;
        trees.reserve(n);

        int num_tree = 0;
        while(num_tree < n){
            evo_tree rtree = generate_coal_tree(Ns, r, Rng(r), itree_param);

            // tree branch lengths may violate constaints
            bool wrong_blen = false;
            for(int i = 0; i < rtree.edges.size(); i++){
              edge* e = &rtree.edges[i];
              // skip the normal branch which is always 0
              if(e->start == rtree.nleaf && e->end == rtree.nleaf - 1) continue;
              if(std::isnan(e->length)){
                  cout << "wrong branch lengths in the initial coalescence tree " << rtree.make_newick() << endl;
                  exit(EXIT_FAILURE);
              }
              // twice BLEN_MIN to avoid very small branch length
              if(e->length < 2 * BLEN_MIN || e->length > BLEN_MAX){
                wrong_blen = true;
                // cout << "branch lengths not in the range!" << endl;
                // rtree.print();
                break;
              }
            } // end for loop
            if(wrong_blen)  continue;

            string tstring = order_tree_string_uniq(create_tree_string_uniq(rtree));

            if(debug){
              cout << "tree " << num_tree << " is " << tstring << endl;
              rtree.print();
              cout << rtree.make_newick() << endl;
            }

            if(searched_trees.find(tstring) == searched_trees.end()){
                searched_trees[tstring] = 0;
                num_tree += 1;
            }else{
                continue;
            }

            double old_tree_height = get_tree_height(rtree.get_node_times());
            if(cons && old_tree_height > age){
                double min_height = *max_element(tobs.begin(), tobs.end());
                double max_height = age - min_height;
                assert(min_height < max_height);
                double tree_height = runiform(r, min_height, max_height);
                double ratio = tree_height / old_tree_height;
                rtree.scale_time(ratio);
            }

            bool non_zero = std::any_of(tobs.begin(), tobs.end(), [](double i) { return i > 0.0; });
            if(non_zero){
                adjust_tip_time(rtree, tobs, Ns, 0, debug);
            }


            if(debug){
                cout << "Adjust the initial tree by time constraint" << endl;
                assert(is_tree_valid(rtree, max_tobs, age, cons));
            }

            restore_mutation_rates(rtree, rates);

            rtree.score = -MAX_NLNL;
            trees.push_back(rtree);

            if(debug){
                cout << "initial tree " << num_tree << endl;
                rtree.print();
                cout << rtree.make_newick() << endl;
            }
        }
    }

    if(debug > 1){
        ofstream out_tree("./initial_trees.txt");
        for(int i = 0; i < trees.size(); ++i){
            int precision = 5;
            string newick = trees[i].make_newick(precision);
            out_tree << newick << endl;
            out_tree << order_tree_string_uniq(create_tree_string_uniq(trees[i])) << endl;
        }
        out_tree.close();
    }

    return trees;
}




/** 
 * @brief: Finding n trees with higher likelihood             
 * @param trees:
 * @param lnLs:
 * @param index:    
 * @param n:
 * @return vector<evo_tree>:    
 */
// There may be multiple trees with the same likelihood, getting the one with maximum score (log likelihood)
// access issues with pointers exist
vector<evo_tree> find_best_trees(const vector<evo_tree>& trees, const vector<double>& lnLs, vector<int>& index, int n){
    vector<evo_tree> btrees;
    btrees.reserve(n);

    iota(index.begin(), index.end(), 0);
    sort(index.begin(), index.end(), [&](int i, int j){ return lnLs[i] > lnLs[j]; } );

    for(int i = 0; i < n; ++i){
        btrees.push_back(trees[index[i]]);
    }

    return btrees;
}



/** 
 * @brief: Exhaustive search of all possible tree topologies, with multiple optimizations for each tree
 * @param min_nlnl_tree: tree with minimum negative log likelihood
 * @param real_tstring: string representation of the real tree
 * @param Ns: number of samples
 * @param Ngen: number of optimizations for each tree
 * @param init_tree: indicator of whether to read initial trees from files
 * @param dir_itrees: directory of initial trees
 * @param rates: mutation rates for different types of mutations
 * @param ssize: step size for optimization
 * @param optim: optimization method
 * @param max_static: maximum number of static optimizations before terminating optimization for one tree
 * @param itree_param: parameters for generating coalescence trees
 * @param vobs: observed copy number profiles
 * @param vobs_change: observed decomposed copy number changes
 * @param obs_decomp: observed decomposition parameters
 * @param comps: set of feasible copy number profiles
 * @param lnl_type: likelihood computation parameters
 * @param opt_type: optimization parameters
 * @param debug: debug flag
 */
// Only feasible for trees with fewer than 12 samples
// Do maximization multiple times (determined by Ngen), since numerical optimizations are local hill-climbing algorithms and may converge to a local peak
void do_exhaustive_search(evo_tree& min_nlnl_tree, string real_tstring, int Ns, int Ngen, int init_tree, const string& dir_itrees, const vector<double>& rates, double ssize, int optim, int max_static, const ITREE_PARAM& itree_param, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, int debug){
    // initialize candidate tree set
    if(Ns > LARGE_TREE){
        cout << "\nFor data with larger than " << LARGE_TREE << " samples, it is very slow!" << endl;
        exit(EXIT_FAILURE);
    }

    double max_tobs = lnl_type.max_tobs;
    int age = lnl_type.patient_age;
    int cons = lnl_type.cons;
    vector<double> tobs = opt_type.tobs;

    int max_tree_num = NUM_TREES[Ns - 1];
    cout << "\nMaximum number of possible trees to explore " << max_tree_num << endl;
    vector<evo_tree> init_trees = get_initial_trees(init_tree, dir_itrees, Ns, max_tree_num, rates, tobs, max_tobs, age, max_tree_num, cons, itree_param, debug);

    assert(max_tree_num == init_trees.size());
    cout << "Initial number of trees " << max_tree_num << endl;
    if(debug){
        cout << "\nString for real tree is " << real_tstring << endl;
    }

    vector<double> lnLs(max_tree_num, 0.0);
    vector<int> index(max_tree_num, 0);

    #ifdef _OPENMP
    #pragma omp parallel for
    #endif
    for(int i = 0; i < max_tree_num; ++i){
        // Thread-local copy of opt_type: stepwise_search_shift_edges modifies
        // rlc_shift_eids, so sharing opt_type across threads would be a data race.
        OPT_TYPE local_opt = opt_type;

        int tree_id = i + 1; // for display only
        string tstring = order_tree_string_uniq(create_tree_string_uniq(init_trees[i]));
        if(debug){
            cout << "\nString for tree " << tree_id << " is " << tstring << endl;
            string newick = init_trees[i].make_newick(PRINT_PRECISION);
            cout << "Newick String for tree " << tree_id << " is " << newick << endl;
        }

        // if(debug) cout << "Maximization for tree " << i << endl;
        evo_tree best_tree;
        double nlnl = MAX_NLNL;   // negative likelihood, to be minimalized
        int count_static = 0;
        double min_nlnl = MAX_NLNL;
        int count = 0;

        while(count < Ngen){
            // if(debug) cout << "Maximization in iteration " << count << endl;
            if(optim == GSL){
                max_likelihood(init_trees[i], vobs, lnl_type, local_opt, nlnl, ssize);
            }else{
                // init_trees[i] has already been the same as best_tree
                if(debug > 1){
                    cout << "Optimising using BFGS" << endl;
                    // cout << "vobs_change before " << endl;
                    // print_data_map<CN_CHANGE>(vobs_change);
                }
                max_likelihood_BFGS(init_trees[i], vobs, vobs_change, obs_decomp, comps, lnl_type, local_opt, nlnl, debug);
                // cout << "vobs_change after " << endl;
            }
            // —— DEBUG, check if nlnl is NaN or inf ——
            if(!std::isfinite(nlnl)){
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    cout << "[DEBUG] non-finite nlnl value check in do_exhaustive_search\n";
                    cout << "        tree index = " << i
                         << " iteration = " << (count+1) << "\n";
                    cout << "        nlnl = " << nlnl << "\n";
                    cout << "        dup_rate=" << init_trees[i].dup_rate
                         << " del_rate=" << init_trees[i].del_rate
                         << " chr_gain_rate=" << init_trees[i].chr_gain_rate
                         << " chr_loss_rate=" << init_trees[i].chr_loss_rate
                         << " wgd_rate=" << init_trees[i].wgd_rate << endl;                    
                }
                // stop the whole program when nlnl is non-finite
                std::exit(EXIT_FAILURE);
            }else{
                // cout << " !std::isfinite(nlnl) is false, nlnl is finite, no bug, continuing..." << endl;
                // continue as usual if no bug
            }

            count++;
            // cout << "nlnl: "<< nlnl << " \t min-nlnl: " << min_nlnl << endl;
            if(nlnl < min_nlnl){   // Find a better tree
                min_nlnl = nlnl;
                lnLs[i] = -nlnl;
                init_trees[i].score = -nlnl;
            }else{
                count_static++;
            }
            if(count_static >= max_static){
                if(debug) cout << "\tstatic likelihood " << lnLs[i] << " for tree " << tree_id << endl;
                break;
            }
        }
        cout.precision(dbl::max_digits10);
        string tid = to_string(i);
        if(tstring == real_tstring){
            tid = tid + "(real)";
        }
        if(debug) cout << "Score for tree " << tree_id << " is: " << lnLs[i] << endl;
    }

    // Output best tree in C
    cout << "The number of trees searched is " << searched_trees.size() << endl;

    min_nlnl_tree = (find_best_trees(init_trees, lnLs, index, 1)[0]);

    cout << "FINISHED. MIN -ve logL = " << -lnLs[index[0]] << endl;
    cout << "The best tree reported is tree " << index[0] << endl;
}


// Npop determines the maximum number of unique trees to try
// assume nni5 = true
// have to update knodes when topolgy is changed
void do_hill_climbing(evo_tree& min_nlnl_tree, int Ns, int Npop, int Ngen, int init_tree, const string& dir_itrees, const vector<double>& rates, double ssize, int optim, const ITREE_PARAM& itree_param, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, double loglh_epsilon, int speed_nni, int debug){
    // int debug = 0;
    double max_tobs = lnl_type.max_tobs;
    int age = lnl_type.patient_age;
    int cons = lnl_type.cons;
    vector<double> tobs = opt_type.tobs;

    int max_tree_num = INT_MAX;
    if(Ns <= LARGE_TREE)   max_tree_num = NUM_TREES[Ns - 1];

    // initialize candidate tree set
    vector<evo_tree> trees = get_initial_trees(init_tree, dir_itrees, Ns, Npop, rates, tobs, max_tobs, age, max_tree_num, cons, itree_param, debug);
    int num2init = trees.size();
    vector<double> lnLs(num2init, 0.0);
    vector<int> index(num2init, 0);      // index of trees starting from 0

    cout << "\nInitial number of trees " << num2init << endl;
    int orig_miter = opt_type.miter;
    // compute approximate likelihood by doing one tree traversal of ML branch length optimization to save time
    opt_type.miter = 1;
    // cout << "\nMaximum number of iteration in optimization " << opt_type.miter << endl;
    // no topolgy change
    #ifdef _OPENMP
    #pragma omp parallel for
    #endif
    for(int i = 0; i < num2init; ++i){
        // Thread-local copy: stepwise_search_shift_edges writes to rlc_shift_eids
        OPT_TYPE local_opt = opt_type;
        double nlnl = MAX_NLNL;
        if(debug)  cout << "\noptimize tree " << i + 1 << ": " << trees[i].make_newick() << endl;
        if(optim == GSL){  // use gsl libraries (deprecated)
            while(!(nlnl < MAX_NLNL)){
              nlnl = MAX_NLNL;
              max_likelihood(trees[i], vobs, lnl_type, local_opt, nlnl, ssize);
            }
        }else{
            while(!(nlnl < MAX_NLNL)){
              nlnl = MAX_NLNL;
              max_likelihood_BFGS(trees[i], vobs, vobs_change, obs_decomp, comps, lnl_type, local_opt, nlnl, debug);
            }
        }
        trees[i].score = -nlnl;
        lnLs[i] = -nlnl;
    }
    opt_type.miter = orig_miter;
    // cout << "\nMaximum number of iteration in optimization " << opt_type.miter << endl;

    if(debug){
      cout << "original trees: " << endl;
      for(auto t: trees){
        // t.print();
        cout << t.make_newick() << endl;
        cout << "score: " << t.score << endl;
      }
    }

    // Select top MAX_TREE trees for hill climbing NNI to obtain locally optimal ML trees
    int num2perturb = (trees.size() < MAX_TREE1) ? trees.size() : MAX_TREE1;
    vector<evo_tree> trees2 = find_best_trees(trees, lnLs, index, num2perturb);
    vector<double> lnLs2(num2perturb, 0.0);
    vector<int> index2(num2perturb, 0);

    cout << "\nNumber of trees to perturb for hill climbing NNIs " << num2perturb << endl;
    if(debug){
      for(auto t: trees2){
        cout << t.make_newick() << endl;
        cout << "score: " << t.score << endl;
      }
    }

    // Perturb trees randomly (NNI may be disturbed by openmp due to use of pointers)
    for(int i = 0; i < num2perturb; ++i){
        trees2[i].generate_neighbors();
        if(debug){
            cout << "Run hill climbing NNI on tree " << i + 1 << endl;
            // trees2[i].print();
            cout << trees2[i].make_newick() << endl;
        }
        do_hill_climbing_NNI(trees2[i], vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, loglh_epsilon, speed_nni);
        trees2[i].delete_neighbors();

        lnLs2[i] = trees2[i].score;
    }

    // Keep top 5 trees for further optimization to escape from local optima
    int num2refine = (trees2.size() < MAX_TREE2) ? trees2.size(): MAX_TREE2;
    vector<evo_tree> trees3 = find_best_trees(trees2, lnLs2, index2, num2refine);
    vector<double> lnLs3(num2refine, 0.0);
    vector<int> index3(num2refine, 0);
    for(int i = 0; i < num2refine; ++i){
        lnLs3[i] = trees3[i].score;
    }

    cout << "\nNumber of trees to refine with stochastic and hill climbing NNIs " << num2refine << endl;
    if(debug){
      for(auto t: trees3){
        cout << t.make_newick() << endl;
        cout << "score: " << t.score << endl;
      }
    }
    // cout << "trees3 before" << endl;
    // for(auto t: trees3){
    //   t.print();
    //   cout << t.make_newick() << endl;
    // }

    int count = 0;
    // Perturb trees randomly
    while(count < MAX_PERTURB){
        int i = gsl_rng_uniform_int(r, num2refine);
        count += 1;

        if(debug) cout << "\t\tPerturb tree " << i << endl;

        // Randomly perturb a tree to allow escape from local optima, doing 0.5(n-2) random NNIs
        // create a new tree to avoid disrupting original tree
        evo_tree ttree(trees3[i]);   // local, so use trees3 for accessing outside while loop
        ttree.generate_neighbors();

        do_random_NNIs(ttree, r, cons);
        lnl_type.knodes = get_inodes_bottom_up(ttree, debug);

        do_hill_climbing_NNI(ttree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, loglh_epsilon, speed_nni);
        ttree.delete_neighbors();

        // evo_tree btree = find_best_trees(trees3, lnLs3, index3, 1)[0];
        // assert(btree.score == lnLs3[index3[0]]);

        double idx_worst = index3[index3.size() - 1];
        double max_lnl = lnLs3[index3[0]];
        double min_lnl = lnLs3[idx_worst];

        // Replace the worst tree
        if(ttree.score > max_lnl){  // better than best tree in C
          trees3[index3[idx_worst]] = ttree;
          lnLs3[index3[idx_worst]] = ttree.score;
          count = 0;
        }else{
          if(ttree.score > min_lnl){ // better than worst tree in C
            trees3[index3[idx_worst]] = ttree;
            lnLs3[index3[idx_worst]] = ttree.score;
          }
        }
    }

    // cout << "trees3 after" << endl;
    // for(auto t: trees3){
    //   t.print();
    //   cout << t.make_newick() << endl;
    // }

    // Output best tree in C
    min_nlnl_tree = (find_best_trees(trees3, lnLs3, index3, 1)[0]);
    // min_nlnl_tree = (find_best_trees(trees2, lnLs2, index2, 1)[0]);

    if(cons && (!is_tip_age_valid(min_nlnl_tree.get_node_ages(), tobs) || !is_age_time_consistent(min_nlnl_tree.get_node_times(), min_nlnl_tree.get_node_ages()))){
      cout << "Wrong tip age or node times!" << endl;
      string newick = min_nlnl_tree.make_newick(PRINT_PRECISION);
      cout << newick << endl;
    }

    cout << "\nFINISHED. MIN -ve logL = " << -min_nlnl_tree.score << endl;

    // print out searched trees
    if(debug){
        cout << "\nThe number of trees searched is " << searched_trees.size() << endl;
        min_nlnl_tree.print();
        ofstream out_tree("./searched_trees.txt");
        for(auto it : searched_trees){
            out_tree << it.first << endl;
        }
        out_tree.close();
    }
}


// Using genetic algorithm to search tree space (TODO: optimize)
void do_evolutionary_algorithm(evo_tree& min_nlnl_tree, int Ns, int Npop, int Ngen, int init_tree, const string& dir_itrees, const vector<double>& rates, double ssize, int optim, int max_static, const ITREE_PARAM& itree_param, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, int debug){
  //cout << "Running evolutionary algorithm" << endl;
  // create initial population of trees. Sample from coalescent trees
  double max_tobs = lnl_type.max_tobs;
  int age = lnl_type.patient_age;
  int cons = lnl_type.cons;
  vector<double> tobs = opt_type.tobs;
  double tolerance = opt_type.tolerance;
  int miter = opt_type.miter;

  vector<evo_tree> trees = get_initial_trees(init_tree, dir_itrees, Ns, Npop, rates, tobs, max_tobs, age, Npop, cons, itree_param, debug);

  vector<double> lnLs(2 * Npop, 0);
  double min_nlnl = MAX_NLNL;
  double nlnl = 0;
  int count_static = 0;

  for(int g = 0; g < Ngen; ++g){
    // Growth stage: create Npop copies + Npop copies with mutation (topolgy changes)
    // The top scoring trees have already been scored and optimised
    vector<evo_tree> new_trees;
    vector<evo_tree> opt_trees;

    if( g == 0 ){
      for(int i = 0; i < Npop; ++i){
	        new_trees.push_back(trees[i]);
      }
      for(int i = 0; i < Npop; ++i){
            evo_tree new_tree = perturb_tree_set(trees, r, Rng(r));
            new_tree.score = get_likelihood_revised(new_tree, vobs, lnl_type);
    	    new_trees.push_back(new_tree);
      }

      // Selection: score all the trees in new_trees (all got maximized)
      for(int i = 0; i < 2 * Npop; ++i){
        if(optim == GSL){
           max_likelihood(new_trees[i], vobs, lnl_type, opt_type, nlnl, ssize);
        }else{
           max_likelihood_BFGS(new_trees[i], vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl, debug);
        }
        new_trees[i].score = -nlnl;
        // cout << "otree tobs " << otree.tobs[0] << endl;
        lnLs[i] = -nlnl;

        string tstring = order_tree_string_uniq(create_tree_string_uniq(new_trees[i]));
        searched_trees[ tstring ] += 1;

        opt_trees.push_back(new_trees[i]);
      }
    }else{
          // Leave this subpopulation unchanged
          for(int i = 0; i < Npop; ++i){
          	new_trees.push_back(trees[i]);
          	opt_trees.push_back(trees[i]);
          	lnLs[i] = new_trees[i].score;
          }

          // cout << "Size of new_trees " << new_trees.size() << endl;
          // cout << "Size of opt_trees " << new_trees.size() << endl;

          // Perturb this subpopulation
          for(int i = 0; i < Npop; ++i){
            evo_tree new_tree = perturb_tree_set(trees, r, Rng(r));
            new_tree.score = get_likelihood_revised(new_tree, vobs, lnl_type);
      	    new_trees.push_back(new_tree);
            // new_trees of size 2 Npop
            if(optim == GSL){
        	    max_likelihood(new_trees[Npop + i], vobs, lnl_type, opt_type, nlnl, ssize);
            }else{
                // new_trees[Npop + i].print();
                max_likelihood_BFGS(new_trees[Npop + i], vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl, debug);
            }
        	new_trees[Npop + i].score = -nlnl;
            // cout << "otree tobs " << otree.tobs[0] << endl;
        	lnLs[Npop + i] = -nlnl;

            string tstring = order_tree_string_uniq(create_tree_string_uniq( new_trees[Npop + i] ) );
            searched_trees[tstring] += 1;

        	opt_trees.push_back( new_trees[Npop + i] );
        }
      // Randomly sample again?
    }

    vector<int> index(2 * Npop);
    int x = 0;
    iota(index.begin(), index.end(), x++);
    sort(index.begin(), index.end(), [&](int i, int j){ return lnLs[i] > lnLs[j]; });

    // Selection: calculate mean fitness of top half of population
    double meand = 0.0;
    for(int k=0; k < Npop; ++k){
      //cout << "\t\t" << lnLs[ index[k] ] << endl;
      meand += lnLs[index[k]];
    }
    meand = meand / Npop;
    if(g%1 == 0) cout << "g / av dist / top dist / trees searched \t" << g << "\t" << meand << "\t" << lnLs[ index[0] ] << "\t" << searched_trees.size() << endl;

    // Selection: select top half
    for(int i = 0; i < Npop; ++i){
      trees[i] = opt_trees[ index[i] ];
    }

    // Selection: record the best (lowest) scoring tree
    if(-lnLs[ index[0] ] < min_nlnl){
      min_nlnl = -lnLs[ index[0] ];
      min_nlnl_tree = opt_trees[ index[0] ];
      count_static = 0;
      min_nlnl_tree.print();
    }else{
      cout << "min static" << endl;
      count_static += 1;
    }

    if(max_static > 0 && count_static == max_static){
      cout << "\t### static likelihood function. Finishing on ngen = " << g << endl;
      break;
    }

    fill(lnLs.begin(), lnLs.end(), 0);

    // A tree has been maximized at least five times
    int sum_max_num = 0;
    for(auto it : searched_trees){
        sum_max_num += it.second;
    }
    // cout << "Total times of maximization " << sum_max_num << endl;

    if( exhausted_tree_search == true && sum_max_num > MAX_OPT * searched_trees.size()){
      cout << "\tperturb_tree struggling to find new topologies. Either exhausted possible trees or local minimum" << endl;
      break;
    }
  }

  cout << "FINISHED. MIN -ve logL = " << min_nlnl << endl;

  // print out searched trees
  // ofstream out_tree("./test/searched_trees.txt");
  // for(auto it : searched_trees){
  //     out_tree << it.first << endl;
  // }
  // out_tree.close();
}

// Compute the total mutation rate by summing up the rates of different types of CNAs according to cn_type
double compute_total_mutation_rate(const evo_tree& tree, int cn_type, int num_total_bins){
    switch(cn_type){
        case ALL:
            return NORM_PLOIDY * NUM_CHR * (tree.chr_gain_rate + tree.chr_loss_rate)
                 + NORM_PLOIDY * num_total_bins * (tree.dup_rate + tree.del_rate)
                 + tree.wgd_rate;

        case ONLY_SEG:
            return NORM_PLOIDY * num_total_bins * (tree.dup_rate + tree.del_rate);

        case EXCLUDE_SEG:
            return NORM_PLOIDY * NUM_CHR * (tree.chr_gain_rate + tree.chr_loss_rate)
                 + tree.wgd_rate;

        case EXCLUDE_CHR:
            return NORM_PLOIDY * num_total_bins * (tree.dup_rate + tree.del_rate)
                 + tree.wgd_rate;

        case EXCLUDE_WGD:
            return NORM_PLOIDY * NUM_CHR * (tree.chr_gain_rate + tree.chr_loss_rate)
                 + NORM_PLOIDY * num_total_bins * (tree.dup_rate + tree.del_rate);

        default:
            cout << "Error in cn_type!" << endl;
            exit(EXIT_FAILURE);
    }
}

double compute_total_mutation_rate_from_rateset(const RateSet& rs, int cn_type, int num_total_bins){
    switch(cn_type){
        case ALL:
            return NORM_PLOIDY * NUM_CHR * (rs.chr_gain + rs.chr_loss)
                 + NORM_PLOIDY * num_total_bins * (rs.dup + rs.del)
                 + rs.wgd;

        case ONLY_SEG:
            return NORM_PLOIDY * num_total_bins * (rs.dup + rs.del);

        case EXCLUDE_SEG:
            return NORM_PLOIDY * NUM_CHR * (rs.chr_gain + rs.chr_loss)
                 + rs.wgd;

        case EXCLUDE_CHR:
            return NORM_PLOIDY * num_total_bins * (rs.dup + rs.del)
                 + rs.wgd;

        case EXCLUDE_WGD:
            return NORM_PLOIDY * NUM_CHR * (rs.chr_gain + rs.chr_loss)
                 + NORM_PLOIDY * num_total_bins * (rs.dup + rs.del);

        default:
            cout << "Error in cn_type!" << endl;
            exit(EXIT_FAILURE);
    }
}

struct MutationCountBreakdown {
    double dup;
    double del;
    double chr_gain;
    double chr_loss;
    double wgd;
};

MutationCountBreakdown compute_expected_mutation_counts_for_edge(const RateSet& rs, double blen, int cn_type, int num_total_bins){
    bool use_seg = false;
    bool use_chr = false;
    bool use_wgd = false;

    switch(cn_type){
        case ALL:
            use_seg = true;
            use_chr = true;
            use_wgd = true;
            break;
        case ONLY_SEG:
            use_seg = true;
            break;
        case EXCLUDE_SEG:
            use_chr = true;
            use_wgd = true;
            break;
        case EXCLUDE_CHR:
            use_seg = true;
            use_wgd = true;
            break;
        case EXCLUDE_WGD:
            use_seg = true;
            use_chr = true;
            break;
        default:
            cout << "Error in cn_type!" << endl;
            exit(EXIT_FAILURE);
    }

    MutationCountBreakdown out{0.0, 0.0, 0.0, 0.0, 0.0};
    if(use_seg){
        out.dup = NORM_PLOIDY * num_total_bins * rs.dup * blen;
        out.del = NORM_PLOIDY * num_total_bins * rs.del * blen;
    }
    if(use_chr){
        out.chr_gain = NORM_PLOIDY * NUM_CHR * rs.chr_gain * blen;
        out.chr_loss = NORM_PLOIDY * NUM_CHR * rs.chr_loss * blen;
    }
    if(use_wgd){
        out.wgd = rs.wgd * blen;
    }
    return out;
}

double sum_expected_mutation_counts(const MutationCountBreakdown& c){
    return c.dup + c.del + c.chr_gain + c.chr_loss + c.wgd;
}

RateSet compute_length_weighted_effective_rates(const evo_tree& tree, int bsr_mode){
    double total_blen = 0.0;
    double dup = 0.0;
    double del = 0.0;
    double chr_gain = 0.0;
    double chr_loss = 0.0;
    double wgd = 0.0;
    bool has_edge_rates = bsr_mode > 0 && (int)tree.edge_rates.size() == (int)tree.edges.size();

    for(int eid = 0; eid < (int)tree.edges.size(); ++eid){
        double blen = tree.edges[eid].length;
        if(blen <= 0.0) continue;
        RateSet rs = has_edge_rates
            ? tree.edge_rates[eid]
            : RateSet(0.0, tree.dup_rate, tree.del_rate, tree.chr_gain_rate, tree.chr_loss_rate, tree.wgd_rate);
        total_blen += blen;
        dup += rs.dup * blen;
        del += rs.del * blen;
        chr_gain += rs.chr_gain * blen;
        chr_loss += rs.chr_loss * blen;
        wgd += rs.wgd * blen;
    }

    if(total_blen <= 0.0){
        return RateSet(0.0, tree.dup_rate, tree.del_rate, tree.chr_gain_rate, tree.chr_loss_rate, tree.wgd_rate);
    }

    return RateSet(0.0,
                   dup / total_blen,
                   del / total_blen,
                   chr_gain / total_blen,
                   chr_loss / total_blen,
                   wgd / total_blen);
}

string report_double(double value){
    if(std::isfinite(value)){
        ostringstream os;
        os << setprecision(PRINT_PRECISION) << value;
        return os.str();
    }
    return "NA";
}

string report_multiplier(double numerator, double denominator){
    if(denominator > 0.0) return report_double(numerator / denominator);
    return "NA";
}

string join_ints(const vector<int>& values){
    if(values.empty()) return "";
    ostringstream os;
    for(size_t i = 0; i < values.size(); ++i){
        if(i > 0) os << ",";
        os << values[i];
    }
    return os.str();
}

RateSet global_rateset_from_tree(const evo_tree& tree){
    return RateSet(0.0, tree.dup_rate, tree.del_rate,
                   tree.chr_gain_rate, tree.chr_loss_rate, tree.wgd_rate);
}

RateSet rateset_for_edge(const evo_tree& tree, int eid, int bsr_mode){
    if(bsr_mode > 0 && (int)tree.edge_rates.size() == (int)tree.edges.size())
        return tree.edge_rates[eid];
    return global_rateset_from_tree(tree);
}

bool contains_int(const vector<int>& values, int value){
    return find(values.begin(), values.end(), value) != values.end();
}

double infer_shared_multiplier(const evo_tree& tree, const RateSet& rs){
    if(tree.dup_rate > 0.0) return rs.dup / tree.dup_rate;
    if(tree.del_rate > 0.0) return rs.del / tree.del_rate;
    if(tree.chr_gain_rate > 0.0) return rs.chr_gain / tree.chr_gain_rate;
    if(tree.chr_loss_rate > 0.0) return rs.chr_loss / tree.chr_loss_rate;
    if(tree.wgd_rate > 0.0) return rs.wgd / tree.wgd_rate;
    return std::numeric_limits<double>::quiet_NaN();
}

struct EdgeRateReport {
    vector<string> m_shared;
    vector<string> m_dup;
    vector<string> m_del;
    vector<string> m_chr_gain;
    vector<string> m_chr_loss;
    vector<string> m_wgd;
    vector<string> is_shift_edge;
    vector<string> local_clock_id;
};

EdgeRateReport make_default_edge_rate_report(int nedge){
    EdgeRateReport report;
    report.m_shared.assign(nedge, "NA");
    report.m_dup.assign(nedge, "NA");
    report.m_del.assign(nedge, "NA");
    report.m_chr_gain.assign(nedge, "NA");
    report.m_chr_loss.assign(nedge, "NA");
    report.m_wgd.assign(nedge, "NA");
    report.is_shift_edge.assign(nedge, "NA");
    report.local_clock_id.assign(nedge, "NA");
    return report;
}

EdgeRateReport build_rlc_edge_rate_report(const evo_tree& tree, const vector<int>& shift_eids){
    int nedge = (int)tree.edges.size();
    EdgeRateReport report = make_default_edge_rate_report(nedge);
    if((int)tree.edge_rates.size() != nedge) return report;

    RateSet global_rates = global_rateset_from_tree(tree);
    vector<RateSet> node_rate(tree.nodes.size(), global_rates);
    vector<int> node_clock(tree.nodes.size(), 0);
    int next_clock_id = 1;

    stack<int> stk;
    stk.push(tree.root_node_id);
    while(!stk.empty()){
        int nid = stk.top();
        stk.pop();

        for(int child : tree.nodes[nid].daughters){
            int eid = tree.nodes[child].e_in;
            if(eid < 0 || eid >= nedge) continue;

            bool is_shift = contains_int(shift_eids, eid);
            RateSet parent_rate = node_rate[nid];
            RateSet child_rate = tree.edge_rates[eid];

            report.is_shift_edge[eid] = is_shift ? "1" : "0";
            if(is_shift){
                int cid = next_clock_id++;
                node_clock[child] = cid;
                report.local_clock_id[eid] = to_string(cid);

                // m_dup/m_del/m_chr_gain/m_chr_loss/m_wgd must each be computed from
                // their OWN type's parent/child rate: bsr_mode=3's true generative
                // model assigns independent multipliers per rate type, no single
                // scalar represents all 5. m_shared is left at its default "NA" here
                // (no assignment) -- there is no real "shared multiplier" concept for
                // bsr_mode=3, same as bsr_mode=2 which also leaves m_shared as NA.
                if(parent_rate.dup > 0.0) report.m_dup[eid] = report_double(child_rate.dup / parent_rate.dup);
                if(parent_rate.del > 0.0) report.m_del[eid] = report_double(child_rate.del / parent_rate.del);
                if(parent_rate.chr_gain > 0.0) report.m_chr_gain[eid] = report_double(child_rate.chr_gain / parent_rate.chr_gain);
                if(parent_rate.chr_loss > 0.0) report.m_chr_loss[eid] = report_double(child_rate.chr_loss / parent_rate.chr_loss);
                if(parent_rate.wgd > 0.0) report.m_wgd[eid] = report_double(child_rate.wgd / parent_rate.wgd);
            }else{
                node_clock[child] = node_clock[nid];
                report.local_clock_id[eid] = to_string(node_clock[child]);
                if(parent_rate.dup > 0.0) report.m_dup[eid] = "1";
                if(parent_rate.del > 0.0) report.m_del[eid] = "1";
                if(parent_rate.chr_gain > 0.0) report.m_chr_gain[eid] = "1";
                if(parent_rate.chr_loss > 0.0) report.m_chr_loss[eid] = "1";
                if(parent_rate.wgd > 0.0) report.m_wgd[eid] = "1";
            }

            node_rate[child] = child_rate;
            stk.push(child);
        }
    }
    return report;
}

void write_run_summary(ostream& out, const evo_tree& tree, int mode, const LNL_TYPE& lnl_type, const OPT_TYPE& opt_type, double raw_logL, double penalized_score){
    int bsr_mode = opt_type.bsr_mode;
    bool has_opt_rlc = std::isfinite(opt_type.rlc_raw_logL) || std::isfinite(opt_type.rlc_penalized_score);
    bool has_tree_rlc = std::isfinite(tree.rlc_raw_logL) || std::isfinite(tree.rlc_penalized_score);

    vector<int> shift_eids = has_opt_rlc ? opt_type.rlc_shift_eids : tree.rlc_shift_eids;
    if(bsr_mode == 3){
        if(has_opt_rlc){
            raw_logL = opt_type.rlc_raw_logL;
            penalized_score = opt_type.rlc_penalized_score;
        }else if(has_tree_rlc){
            raw_logL = tree.rlc_raw_logL;
            penalized_score = tree.rlc_penalized_score;
        }
    }

    out << "mode\t" << mode << "\n";
    out << "seed\t" << seed_in_use << "\n";
    out << "version\t" << version_string() << "\n";
    out << "model\t" << lnl_type.model << "\n";
    out << "bsr_mode\t" << bsr_mode << "\n";
    out << "cn_type\t" << lnl_type.cn_type << "\n";
    out << "constrained\t" << lnl_type.cons << "\n";
    out << "estmu\t" << opt_type.estmu << "\n";
    // [2026-08-12 added] lets R-side analysis tell which reference-parameterization
    // this run used without guessing from directory naming: bsr_mode>0 &&
    // estimate_bsr0_first=0 means the "reference"/dup_rate_reference etc fields below
    // are the trunk edge's own rate (mu0), estimated jointly with per-edge multipliers,
    // not an independently-calibrated bsr_mode=0 reference. NA when bsr_mode==0 (no
    // such distinction applies).
    out << "estimate_bsr0_first\t" << (bsr_mode > 0 ? (opt_type.estimate_bsr0_first ? "1" : "0") : "NA") << "\n";

    out << "rlc_criterion\t" << (bsr_mode == 3 ? (opt_type.rlc_criterion == 0 ? "AIC" : "BIC") : "NA") << "\n";
    out << "raw_logL\t" << report_double(raw_logL) << "\n";
    out << "penalized_score\t" << report_double(penalized_score) << "\n";
    out << "K_shift_edges\t" << (bsr_mode == 3 ? to_string(shift_eids.size()) : "NA") << "\n";
    out << "shift_eids\t" << (bsr_mode == 3 ? join_ints(shift_eids) : "NA") << "\n";
    out << "dup_rate_reference\t" << report_double(tree.dup_rate) << "\n";
    out << "del_rate_reference\t" << report_double(tree.del_rate) << "\n";
    out << "chr_gain_rate_reference\t" << report_double(tree.chr_gain_rate) << "\n";
    out << "chr_loss_rate_reference\t" << report_double(tree.chr_loss_rate) << "\n";
    out << "wgd_rate_reference\t" << report_double(tree.wgd_rate) << "\n";

    RateSet effective_rates = compute_length_weighted_effective_rates(tree, bsr_mode);
    out << "dup_rate_final_global_weighted\t" << report_double(effective_rates.dup) << "\n";
    out << "del_rate_final_global_weighted\t" << report_double(effective_rates.del) << "\n";
    out << "chr_gain_rate_final_global_weighted\t" << report_double(effective_rates.chr_gain) << "\n";
    out << "chr_loss_rate_final_global_weighted\t" << report_double(effective_rates.chr_loss) << "\n";
    out << "wgd_rate_final_global_weighted\t" << report_double(effective_rates.wgd) << "\n";

    out << "n_edges\t" << tree.edges.size() << "\n";
    out << "n_leaves\t" << tree.nleaf << "\n";
}

void write_edge_rate_table(const evo_tree& tree, int num_total_bins, int cn_type, const OPT_TYPE& opt_type, const string& ofile){
    ofstream out(ofile + ".edge_rates.txt");
    out << "eid\tstart\tend\tlength\tnmut_expected\tdup_expected\tdel_expected\tchr_gain_expected\tchr_loss_expected\twgd_expected\tnmut_observed\tdup_observed\tdel_observed\tchr_gain_observed\tchr_loss_observed\twgd_observed\tdup_rate\tdel_rate\tchr_gain_rate\tchr_loss_rate\twgd_rate\ttotal_rate\tm_shared\tm_dup\tm_del\tm_chr_gain\tm_chr_loss\tm_wgd\tis_shift_edge\tlocal_clock_id\n";

    bool has_edge_rates = opt_type.bsr_mode > 0 && (int)tree.edge_rates.size() == (int)tree.edges.size();
    bool has_opt_rlc = std::isfinite(opt_type.rlc_raw_logL) || std::isfinite(opt_type.rlc_penalized_score);
    bool has_tree_rlc = std::isfinite(tree.rlc_raw_logL) || std::isfinite(tree.rlc_penalized_score);
    const vector<int>& shift_eids = has_opt_rlc ? opt_type.rlc_shift_eids : tree.rlc_shift_eids;
    EdgeRateReport rlc_report = make_default_edge_rate_report((int)tree.edges.size());
    if(opt_type.bsr_mode == 3 && has_edge_rates && (has_opt_rlc || has_tree_rlc)){
        rlc_report = build_rlc_edge_rate_report(tree, shift_eids);
    }

    for(int eid = 0; eid < (int)tree.edges.size(); ++eid){
        RateSet rs = rateset_for_edge(tree, eid, opt_type.bsr_mode);
        double blen = tree.edges[eid].length;
        MutationCountBreakdown expected_counts = compute_expected_mutation_counts_for_edge(rs, blen, cn_type, num_total_bins);
        double nmut_expected = sum_expected_mutation_counts(expected_counts);
        double total_rate = compute_total_mutation_rate_from_rateset(rs, cn_type, num_total_bins);

        string m_shared = "NA";
        string m_dup = "NA";
        string m_del = "NA";
        string m_chr_gain = "NA";
        string m_chr_loss = "NA";
        string m_wgd = "NA";
        string is_shift_edge = "NA";
        string local_clock_id = "NA";

        if(opt_type.bsr_mode == 0 || !has_edge_rates){
            m_shared = "1";
            if(tree.dup_rate > 0.0) m_dup = "1";
            if(tree.del_rate > 0.0) m_del = "1";
            if(tree.chr_gain_rate > 0.0) m_chr_gain = "1";
            if(tree.chr_loss_rate > 0.0) m_chr_loss = "1";
            if(tree.wgd_rate > 0.0) m_wgd = "1";
        }else if(opt_type.bsr_mode == 1){
            double shared = infer_shared_multiplier(tree, rs);
            m_shared = report_double(shared);
            if(tree.dup_rate > 0.0) m_dup = m_shared;
            if(tree.del_rate > 0.0) m_del = m_shared;
            if(tree.chr_gain_rate > 0.0) m_chr_gain = m_shared;
            if(tree.chr_loss_rate > 0.0) m_chr_loss = m_shared;
            if(tree.wgd_rate > 0.0) m_wgd = m_shared;
        }else if(opt_type.bsr_mode == 2){
            m_dup = report_multiplier(rs.dup, tree.dup_rate);
            m_del = report_multiplier(rs.del, tree.del_rate);
            m_chr_gain = report_multiplier(rs.chr_gain, tree.chr_gain_rate);
            m_chr_loss = report_multiplier(rs.chr_loss, tree.chr_loss_rate);
            m_wgd = report_multiplier(rs.wgd, tree.wgd_rate);
        }else if(opt_type.bsr_mode == 3){
            m_shared = rlc_report.m_shared[eid];
            m_dup = rlc_report.m_dup[eid];
            m_del = rlc_report.m_del[eid];
            m_chr_gain = rlc_report.m_chr_gain[eid];
            m_chr_loss = rlc_report.m_chr_loss[eid];
            m_wgd = rlc_report.m_wgd[eid];
            is_shift_edge = rlc_report.is_shift_edge[eid];
            local_clock_id = rlc_report.local_clock_id[eid];
        }

        out << eid << "\t"
            << tree.edges[eid].start + 1 << "\t"
            << tree.edges[eid].end + 1 << "\t"
            << report_double(blen) << "\t"
            << report_double(nmut_expected) << "\t"
            << report_double(expected_counts.dup) << "\t"
            << report_double(expected_counts.del) << "\t"
            << report_double(expected_counts.chr_gain) << "\t"
            << report_double(expected_counts.chr_loss) << "\t"
            << report_double(expected_counts.wgd) << "\t"
            << "NA\tNA\tNA\tNA\tNA\tNA\t"
            << report_double(rs.dup) << "\t"
            << report_double(rs.del) << "\t"
            << report_double(rs.chr_gain) << "\t"
            << report_double(rs.chr_loss) << "\t"
            << report_double(rs.wgd) << "\t"
            << report_double(total_rate) << "\t"
            << m_shared << "\t"
            << m_dup << "\t"
            << m_del << "\t"
            << m_chr_gain << "\t"
            << m_chr_loss << "\t"
            << m_wgd << "\t"
            << is_shift_edge << "\t"
            << local_clock_id << "\n";
    }
}

// Get the mutation rates in year along each branch
// num_total_bins: number of total segments in the (haploid) genome
// unit of mutation rate: duplication/deletion rate -- bin/allele/year, chromosome gain/loss rate -- chromosome/year, WGD date -- year
vector<int> compute_mutation_rates(evo_tree& tree, int cn_type, int num_total_bins){
    double mu_est;  // mutation rate per year
    vector<double> mu_all;
    vector<int> nmuts;

    mu_est = compute_total_mutation_rate(tree, cn_type, num_total_bins);

    mu_all.clear();
    for(int i = 0; i < tree.edges.size(); i++){
        mu_all.push_back(mu_est);
    }

    nmuts = tree.get_nmuts(mu_all);

    return nmuts;
}


// Print the estimated mutation-rate parameters according to cn_type
void print_rates_by_cn_type(const evo_tree& tree, int cn_type, double nlnl) {
    switch(cn_type){
        case ALL:
            cout << "\nMinimised tree likelihood / mu by BFGS : " << nlnl << "\t"
                 << tree.dup_rate << "\t" << tree.del_rate << "\t"
                 << tree.chr_gain_rate << "\t" << tree.chr_loss_rate << "\t"
                 << tree.wgd_rate;
            break;
        case ONLY_SEG:
            cout << "\nMinimised tree likelihood / mu by BFGS : " << nlnl << "\t"
                 << tree.dup_rate << "\t" << tree.del_rate;
            break;
        case EXCLUDE_SEG:
            cout << "\nMinimised tree likelihood / mu by BFGS : " << nlnl << "\t"
                 << tree.chr_gain_rate << "\t" << tree.chr_loss_rate << "\t" << tree.wgd_rate;
            break;
        case EXCLUDE_CHR:
            cout << "\nMinimised tree likelihood / mu by BFGS : " <<    nlnl << "\t"
                 << tree.dup_rate << "\t" << tree.del_rate << "\t" << tree.wgd_rate;
            break;
        case EXCLUDE_WGD:
            cout << "\nMinimised tree likelihood / mu by BFGS : " << nlnl << "\t"
                 << tree.dup_rate << "\t" << tree.del_rate << "\t" << tree.chr_gain_rate << "\t" << tree.chr_loss_rate;
            break;
        default:
            cout << "Error in cn_type!" << endl;
            exit(EXIT_FAILURE);
    }
}


// Run the program on a given tree with different modes of estimation (branch length constrained or not, mutation rate estimated or not)
void run_test(const string& tree_file, int Ns, int num_total_bins, int Nchar, const vector<vector<int>>& vobs0, int Nchar0, const vector<double>& rates, double ssize, double tolerance, double miter, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, int debug){
    // MLE testing
    //static const int arr1[] = {8,5, 8,1, 9,2, 9,3, 10,9, 10,8, 11,4, 11,10, 7,11, 7,6 };
    //vector<int> e (arr1, arr1 + sizeof(arr1) / sizeof(arr1[0]) );
    //for(int i = 0; i < e.size();++i) e[i] = e[i] - 1;
    //static const double arr2[] = {18.49, 38.49, 51.71, 31.71, 0.51, 3.73, 22.2, 0.013, 0.99, 0};
    //vector<double> l (arr2, arr2 + sizeof(arr2) / sizeof(arr2[0]) );
    int model = lnl_type.model;
    int cn_max = lnl_type.cn_max;
    int cn_type = lnl_type.cn_type;
    int correct_bias = lnl_type.correct_bias;
    int is_total = lnl_type.is_total;
    int cons = lnl_type.cons;
    int estmu = opt_type.estmu;
    vector<double> tobs = opt_type.tobs;

    // read in true tree
    evo_tree test_tree = read_tree_info(tree_file, Ns);
    restore_mutation_rates(test_tree, rates);
    vector<int> knodes = get_inodes_bottom_up(test_tree, debug);

    double Ls = 0.0;
    double nlnl = 0;  // Used in maximization
    string fname = "";
    ofstream out_tree;
    evo_tree min_tree;
    double mu_est;
    vector<double> mu_all;
    vector<int> nmuts;

    cout << "Computing likelihood of the given tree" << endl;
    Ls = get_likelihood(vobs0, test_tree, knodes, model, cn_max, is_total);
    cout << "\nOriginal tree -ve likelihood with original method: " << -Ls << endl;

    Ls = get_likelihood_revised(test_tree, vobs, lnl_type);
    cout << "\nOriginal tree -ve likelihood with revised method: " << -Ls << endl;

    cout << "\n\n### Running optimisation: branches free, mu fixed" << endl;
    nlnl = 0;
    cons = 0;
    estmu = 0;
    max_likelihood_BFGS(test_tree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl);
    min_tree = test_tree;
    
    print_rates_by_cn_type(min_tree, cn_type, nlnl);

    cout << endl;
    min_tree.print();
    fname = tree_file + ".opt00_bfgs.txt";
    out_tree.open(fname);
    min_tree.write_with_mut(out_tree, compute_mutation_rates(min_tree, cn_type, num_total_bins), opt_type.bsr_mode, cn_type);
    out_tree.close();


    cout << "\n\n### Running optimisation: branches free, mu free" << endl;
    test_tree = read_tree_info(tree_file, Ns);
    restore_mutation_rates(test_tree, rates);
    nlnl = 0;
    cons = 0;
    estmu = 1;
    max_likelihood_BFGS(test_tree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl);
    min_tree = test_tree;
   
    print_rates_by_cn_type(min_tree, cn_type, nlnl);

    cout << endl;
    min_tree.print();
    fname = tree_file + ".opt01_bfgs.txt";
    out_tree.open(fname);
    // min_tree.write(out_tree
    min_tree.write_with_mut(out_tree, compute_mutation_rates(min_tree, cn_type, num_total_bins), opt_type.bsr_mode, cn_type);
    out_tree.close();


    cout << "\n\n### Running optimisation: branches constrained, mu fixed" << endl;
    test_tree = read_tree_info(tree_file, Ns);
    restore_mutation_rates(test_tree, rates);
    nlnl = 0;
    cons = 1;
    estmu = 0;
    max_likelihood_BFGS(test_tree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl);
    min_tree = test_tree;

    print_rates_by_cn_type(min_tree, cn_type, nlnl);
    
    cout << endl;
    min_tree.print();
    fname = tree_file + ".opt10_bfgs.txt";
    out_tree.open(fname);
    // min_tree.write(out_tree);
    min_tree.write_with_mut(out_tree, compute_mutation_rates(min_tree, cn_type, num_total_bins), opt_type.bsr_mode, cn_type);
    out_tree.close();


    cout << "\n\n### Running optimisation: branches constrained, mu free" << endl;
    test_tree = read_tree_info(tree_file, Ns);
    restore_mutation_rates(test_tree, rates);
    nlnl = 0;
    cons = 1;
    estmu = 1;
    max_likelihood_BFGS(test_tree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl);
    min_tree = test_tree;

    print_rates_by_cn_type(min_tree, cn_type, nlnl);

    cout << endl;
    min_tree.print();
    fname = tree_file + ".opt11_bfgs.txt";
    out_tree.open(fname);
    // min_tree.write(out_tree);
    min_tree.write_with_mut(out_tree, compute_mutation_rates(min_tree, cn_type, num_total_bins), opt_type.bsr_mode, cn_type);
    out_tree.close();

}


// Compute the likelihood of a tree given the observed copy number profile
double compute_tree_likelihood(evo_tree& tree, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, int debug){
    lnl_type.knodes = get_inodes_bottom_up(tree, debug);

    double Ls = 0.0;
    if(lnl_type.model == DECOMP){
      if(debug) cout << "\nComputing the likelihood based on independent Markov chain model " << endl;
      // Ls = get_likelihood_decomp(tree, vobs, obs_decomp, comps, lnl_type, debug);
      Ls = get_likelihood_change(tree, vobs_change, obs_decomp, lnl_type, debug);
    }else{
      if(debug) cout << "\nComputing the likelihood based on haplotype-specific model " << endl;
      Ls = get_likelihood_revised(tree, vobs, lnl_type);
    }

    return Ls;
}


void write_min_nlnl_tree(evo_tree& min_nlnl_tree, int num_total_bins, string ofile, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, const OPT_TYPE& opt_type, int mode, int debug){
    int cn_type = lnl_type.cn_type;
    int model = lnl_type.model;
    int bsr_mode = opt_type.bsr_mode;

    cout.precision(PRINT_PRECISION);
    min_nlnl_tree.print();

    if(opt_type.estmu){
        cout << "Estimated mutation rates: " << endl;
    }else{
        cout << "Pre-specified mutation rates: " << endl;
    }
    min_nlnl_tree.print_mutation_rates(model, cn_type);

    // Recompute the likelihood to check it is not affected by tree adjustment
    if(debug > 0){
        double lnL = 0.0;
        if(model == DECOMP){
            // lnL = get_likelihood_decomp(min_nlnl_tree, vobs, obs_decomp, comps, lnl_type, debug);
            lnL = get_likelihood_change(min_nlnl_tree, vobs_change, obs_decomp, lnl_type, debug);
        }else{
            lnL = get_likelihood_revised(min_nlnl_tree, vobs, lnl_type);
        }
        cout.precision(dbl::max_digits10);
        cout << "Recomputed log likelihood " << lnL << endl;
    }

    vector<double> mu_all;
    if(bsr_mode > 0 && (int)min_nlnl_tree.edge_rates.size() == (int)min_nlnl_tree.edges.size()){
        cout << "[OUTPUT] Using branch-specific edge_rates to compute nmut." << endl;
        for(int i = 0; i < (int)min_nlnl_tree.edges.size(); i++){
            mu_all.push_back(compute_total_mutation_rate_from_rateset(min_nlnl_tree.edge_rates[i], cn_type, num_total_bins));
        }
    }else{
        cout << "[OUTPUT] Using global reference rates to compute nmut." << endl;
        double mu_est = compute_total_mutation_rate(min_nlnl_tree, cn_type, num_total_bins);
        cout << "Total mutation rate per year " << mu_est << endl;
        for(int i = 0; i < (int)min_nlnl_tree.edges.size(); i++){
            mu_all.push_back(mu_est);
        }
    }
    vector<int> nmuts = min_nlnl_tree.get_nmuts(mu_all);

    ofstream out_tree(ofile);
    min_nlnl_tree.write_with_mut(out_tree, nmuts, bsr_mode, cn_type);
    out_tree.close();

    double raw_logL = min_nlnl_tree.score;
    double penalized_score = min_nlnl_tree.score;
    if(bsr_mode == 3){
        bool has_opt_rlc = std::isfinite(opt_type.rlc_raw_logL) || std::isfinite(opt_type.rlc_penalized_score);
        bool has_tree_rlc = std::isfinite(min_nlnl_tree.rlc_raw_logL) || std::isfinite(min_nlnl_tree.rlc_penalized_score);
        if(has_opt_rlc){
            raw_logL = opt_type.rlc_raw_logL;
            penalized_score = opt_type.rlc_penalized_score;
        }else if(has_tree_rlc){
            raw_logL = min_nlnl_tree.rlc_raw_logL;
            penalized_score = min_nlnl_tree.rlc_penalized_score;
        }
    }

    write_edge_rate_table(min_nlnl_tree, num_total_bins, cn_type, opt_type, ofile);

    ofstream summary_out(ofile + ".summary.txt");
    write_run_summary(summary_out, min_nlnl_tree, mode, lnl_type, opt_type, raw_logL, penalized_score);
    summary_out.close();

    cout << "[RUN_SUMMARY]" << endl;
    write_run_summary(cout, min_nlnl_tree, mode, lnl_type, opt_type, raw_logL, penalized_score);
    cout << "[OUTPUT_FILES]" << endl;
    cout << "tree_file\t" << ofile << endl;
    cout << "summary_file\t" << ofile << ".summary.txt" << endl;
    cout << "edge_rate_file\t" << ofile << ".edge_rates.txt" << endl;

    // branch length as time, not meaningful when pre-specified mutation rate in inaccurate
    string ofile_nex = ofile + ".nex";
    ofstream nex_tree(ofile_nex);
    int precision = 5;
    string newick = min_nlnl_tree.make_newick(precision);
    min_nlnl_tree.write_nexus(newick, nex_tree);
    nex_tree.close();

    // branch length as number of mutations
    ofile_nex = ofile + ".nmut.nex";
    ofstream nex_tree2(ofile_nex);
    precision = 0;
    newick = min_nlnl_tree.make_newick_nmut(precision, nmuts);
    min_nlnl_tree.write_nexus(newick, nex_tree2);
    nex_tree2.close();
}


// Given a tree, compute its maximum likelihood
void maximize_tree_likelihood(evo_tree& tree, int num_total_bins, const string& ofile, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, int mode, int optim, double ssize, int debug){
    TimePoint t_max_start = now();
    int outer_iter = 0;
    lnl_type.knodes = get_inodes_bottom_up(tree, debug);

    double nlnl = MAX_NLNL;
    if(optim == GSL){
        cout << "[TIME] maximize_tree_likelihood: using GSL optimizer\n";
        while(!(nlnl < MAX_NLNL)){
        ++outer_iter;
        cout << "[TIME] GSL outer iteration " << outer_iter << " starts\n";
        TimePoint t_iter_start = now();
        nlnl = MAX_NLNL;
        max_likelihood(tree, vobs, lnl_type, opt_type, nlnl, ssize);
        TimePoint t_iter_end = now();
        cout << "[TIME] GSL outer iteration " << outer_iter
             << " took " << elapsed_seconds(t_iter_start, t_iter_end)
             << " s, nlnl = " << nlnl << "\n"; 
        }
    }else{
        cout << "[TIME] maximize_tree_likelihood: using BFGS optimizer\n";
        while(!(nlnl < MAX_NLNL)){
            ++outer_iter;
            cout << "[TIME] BFGS outer iteration " << outer_iter << " starts\n";
            TimePoint t_iter_start = now();
            nlnl = MAX_NLNL;
            optimize_tree_by_bsr_mode(r, tree, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, nlnl, debug);
            TimePoint t_iter_end = now();
            cout << "[TIME] BFGS outer iteration " << outer_iter
                 << " took " << elapsed_seconds(t_iter_start, t_iter_end)
                 << " s, nlnl = " << nlnl << "\n";
        }
    }
    cout << "\nMinimised negative log likelihood: " << nlnl << endl;
    if(opt_type.bsr_mode != 3){
        tree.score = -nlnl;
    }
    TimePoint t_write_start = now();
    write_min_nlnl_tree(tree, num_total_bins, ofile, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, mode, debug);
    TimePoint t_write_end = now();
    cout << "[TIME] write_min_nlnl_tree: "
         << elapsed_seconds(t_write_start, t_write_end) << " s\n";
    TimePoint t_max_end = now();
    cout << "[TIME] maximize_tree_likelihood total: "
         << elapsed_seconds(t_max_start, t_max_end) << " s\n";
}


// Build ML tree from given CNPs
void find_ML_tree(string real_tstring, int num_total_bins, string ofile, int tree_search, int Ns, int Npop, int Ngen, int init_tree, string dir_itrees, int max_static, double ssize, int optim, const vector<double>& rates, const ITREE_PARAM& itree_param, const map<int, vector<vector<int>>>& vobs, const map<int, vector<vector<CN_CHANGE>>>& vobs_change, const OBS_DECOMP& obs_decomp, const set<vector<int>>& comps, LNL_TYPE& lnl_type, OPT_TYPE& opt_type, int mode, double loglh_epsilon, int speed_nni, int debug){
    evo_tree min_nlnl_tree;
    int cn_type = lnl_type.cn_type;
    int age = lnl_type.patient_age;
    int model = lnl_type.model;
    int estmu = opt_type.estmu;
    vector<double>& tobs = opt_type.tobs;
    double tolerance = opt_type.tolerance;
    int miter = opt_type.miter;

    if(tree_search == EVOLUTION){
        cout << "\nSearching tree space with evolutionary algorithm" << endl;
        do_evolutionary_algorithm(min_nlnl_tree, Ns, Npop, Ngen, init_tree, dir_itrees, rates, ssize, optim, max_static, itree_param, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, debug);
    }else if(tree_search == HILLCLIMB){
        cout << "\nSearching tree space with hill climbing algorithm" << endl;
        if(Ns < MIN_NSAMPLE_HCLIMB){
            cout << "Hill climbing only support trees with at least 5 samples!" << endl;
            exit(EXIT_FAILURE);
        }
        do_hill_climbing(min_nlnl_tree, Ns, Npop, Ngen, init_tree, dir_itrees, rates, ssize, optim, itree_param, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, loglh_epsilon, speed_nni, debug);
    }else{
        cout << "\nSearching tree space exhaustively (only feasible for small trees)" << endl;
        // cout << "Parameters: " << Ngen << "\t" << Ns << "\t" << Nchar << "\t" << num_invar_bins << "\t" << model << "\t" << cons << "\t" << cn_max << "\t" << only_seg << "\t" << correct_bias << "\t" << is_total << endl;
        do_exhaustive_search(min_nlnl_tree, real_tstring, Ns, Ngen, init_tree, dir_itrees, rates, ssize, optim, max_static, itree_param, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, debug);
    }

    if(debug) cout << "Writing results ......" << endl;
    // Write out the top tree
    write_min_nlnl_tree(min_nlnl_tree, num_total_bins, ofile, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, mode, debug);
}


void print_desc(int cons, int estmu, int correct_bias, int use_repeat, int optim, int model, int is_total, int age, int cn_type){
    if(is_total){
        cout << "\nTaking total copy number as input" << endl;
    }else{
        cout << "\nTaking haplotype-specific copy number as input" << endl;
    }

    if(cons){
        cout << "\nAssuming the tree is constrained by age at sampling time" << endl;
        cout << "\nThe age of patient at the first sampling time: " << age << endl;
    }else{
        cout << "\nAssuming the tree is unconstrained when doing optimization" << endl;
        // cout << "\nThe age of patient is assumed to be: " << age << endl;
    }

    if(!estmu){
        cout << "\nAssuming mutation rate is fixed " << endl;
    }else{
        cout << "\nEstimating mutation rates" << endl;
    
        switch(cn_type){
            case ALL:{
                cout << "\tfor site duplication/deletion, chromosome gain/loss, and whole genome doubling " << endl;
                break;
            }
            case ONLY_SEG:{
                cout << "\tfor site duplication/deletion " << endl;
                break;
            }
            case EXCLUDE_SEG:{
                cout << "\tfor chromosome gain/loss, and whole genome doubling " << endl;
                break;
            }
            case EXCLUDE_CHR:{
                cout << "\tfor site duplication/deletion, and whole genome doubling " << endl;
                break;
            }
            case EXCLUDE_WGD:{
                cout << "\tfor site duplication/deletion, and chromosome gain/loss " << endl;
                break;
            }
            default:{
                cout << "Error in cn_type!" << endl;
                exit(EXIT_FAILURE);
            }
        }
    }

    if(!correct_bias){
        cout << "\nNot correcting acquisition bias in likelihood computation " << endl;
    }else{
        cout << "\nCorrecting acquisition bias in likelihood computation " << endl;
    }

    if(use_repeat){
        cout << "   Using site repeats to speed up likelihood computation " << endl;
    }

    if(optim == GSL){
        cout << "\nUsing Simplex method for optimization" << endl;
    }else{
        cout << "\nUsing L-BFGS-B method for optimization" << endl;
    }

    switch(model){
        case MK:{
            cout << "\nAssuming Mk model (deprecated) " << endl;
            break;
        }
        case BOUNDT:{
            cout << "\nAssuming One-step bounded model of total copy number (deprecated)" << endl;
            break;
        }
        case BOUNDA:{
            cout << "\nAssuming One-step bounded model of haplotype-specific copy number (CNETML)" << endl;
            break;
        }
        case DECOMP:{
            cout << "\nAssuming independent Markov chains of haplotype-specific copy number changes (CNETML2)" << endl;
            // if(!is_total){
            //     cout << "This model only supports total copy number for now!" << endl;
            //     exit(EXIT_FAILURE);
            // }
            break;
        }
        default:{
            cout << "";
            break;
        }
    }
}


int main(int argc, char** const argv){
    TimePoint t_program_start = now();

    /********* input parameters ***********/
    int debug;
    unsigned seed;

    double loglh_epsilon;
    double tolerance;
    int miter;
    double factr;
    int max_restarts;
    int speed_nni;

    int Ns;   // number of samples
    int age = MAX_AGE;

    int is_total; // whether or not the input is total copy number

    int cn_max; // maximum copy number allowed in the model, used in bounded model and converstion of haplotype-specific copy number to state index in rate matrix
    int max_wgd; // maximum number of WGD allowed, determining the dimension of rate matrix for WGD
    int max_chr_change_haplotype; // maximum number of chromosome gain/loss allowed for each haplotype, determining the dimension of rate matrix for chromosome gain/loss
    int max_site_change_haplotype; // maximum number of site duplication/deletion allowed for each haplotype, determining the dimension of rate matrix for segment duplication/deletion

    int model;
    int cons;   // whether or not to constrain branch lengths by sampling time, used in likelihood computation when optimizing branch lengths
    int estmu;  // whether or not to estimate mutation rates, used in likelihood computation when optimizing branch lengths
    int bsr_mode;  // branch-specific rate mode (0: constant; 1: one shared multiplier per branch; 2: one per CNA type per branch; 3: RLC)

    int use_repeat;   // whether or not to use repeated site patterns, used in get_likelihood_chr*
    int correct_bias; // Whether or not to correct acquisition bias, used in get_likelihood_*

    int cn_type; // type of copy number changes modeled (0: only segmental CNAs; 1: only chromosomal and WGD CNAs; 2: segmental and WGD CNAs; 3: all types of CNAs)

    int nstate; // number of states in the model, used in likelihood computation

    double scale_tobs;  // scaling factor for input times, used in likelihood computation when branch length is constrained by sampling time
    int rlc_search_method;  // outer search for bsr_mode=3 ML-RLC shift edges (0: exhaustive search, 1: stepwise greedy [default], 2: genetic algorithm [not yet implemented])
    int rlc_criterion;  // model-selection criterion for bsr_mode=3 ML-RLC (0: AIC, 1: BIC)
    // [2026-08-12 added] bsr_mode>0 only: 0 (default) = skip calibration, estimate the
    // trunk edge's (root -> MRCA) own rate (mu0) jointly with the other edges'
    // multipliers/shifts relative to mu0; 1 = calibrate bsr0 rates first then
    // estimate per-edge multipliers relative to that reference.
    int estimate_bsr0_first;

    /********* derived from input ***********/
    map<int, vector<vector<int>>> vobs;   // CNP for each site, grouped by chr
    map<int, vector<vector<CN_CHANGE>>> vobs_change;   // copy number changes for each site, grouped by chr
    vector<double> tobs; // input times for each sample, should be the same for all trees, defined when reading input, used in likelihood computation
    double max_tobs;

    // inferred from observed copy numbers, may also be read from input meta file
    // use original change values for total copy number and index of rate matrix for haplotype-specific copy number
    vector<int> sample_num_wgd;  // estimated number of WGD events from observed copy numbers for each sample
    vector<int> chr_max_change;  
    vector<int> site_max_change;

    // Set max_* as global variables to avoid adding more parameters in maximization
    int m_max = 1;   // maximum number of site copies before chromosome gain/loss

    // estimated from observed copy numbers, may also be read from input meta file, used to set the presence of rate matrix for each type of copy number change
    int max_wgd_sample = 0;    // maximum number of WGD, add _sample to distinguish from max_wgd which is the user-specified maximum number of WGD allowed in the model, determining the dimension of rate matrix for WGD
    int max_chr_change = 0; // maximum number of chromosome changes
    int max_site_change = 0;  // maximum number of site (segment/bin) changes

    map<int, set<vector<int>>> decomp_table;  // possible state combinations for observed copy numbers
    set<vector<int>> comps;

    LNL_TYPE lnl_type;
    OBS_DECOMP obs_decomp;

    OPT_TYPE opt_type;  // optimization type

    int Npop, Ngen, Ne;
    int max_static, bootstrap, optim, mode, tree_search, init_tree;
    double ssize;
    double mu, dup_rate, del_rate, chr_gain_rate, chr_loss_rate, wgd_rate, max_rate;
    double beta, gtime;
    string data_file, time_file, meta_file, ofile, tree_file, dir_itrees, seg_file;
    int is_bin, incl_all, is_rcn;
    int infer_marginal_state, infer_joint_state;
    string edge_rate_file;
    // double min_asr;

    namespace po = boost::program_options;
    po::options_description generic("Generic options");
    generic.add_options()
    ("version,v", "print version string")
    ("help,h", "produce help message")
    ;
    po::options_description required("Required parameters");
    required.add_options()
     ("cfile,c", po::value<string>(&data_file)->required(), "input copy number profile file")
     ;
    po::options_description optional("Optional parameters");
    optional.add_options()
     ("tfile,t", po::value<string>(&time_file)->default_value(""), "input time information file")
     ("meta_file", po::value<string>(&meta_file)->default_value(""), "input meta information file, including known number of WGDs (required when meta_file is provided), chromosome gain/loss (optional, a list of copy number changes for each chromosome separated by comma for each sample), and site duplication/deletion inferred from observed copy numbers (optional, a list of copy number changes for each site on each chromosome (chr name followed by colon and then site changes separated by comma) separated by semi-colon for each sample)")

    ("nsample,s", po::value<int>(&Ns)->default_value(5), "number of samples or regions")
    ("ofile,o", po::value<string>(&ofile)->default_value("maxL-tree.txt"), "output tree file with maximum likelihood")
    ("seg_file", po::value<string>(&seg_file)->default_value(""), "output file with the postprocessed copy number matrix for tree building ")

    ("tree_file", po::value<string>(&tree_file)->default_value(""), "input tree file when the tree is given")

    ("mode", po::value<int>(&mode)->default_value(0), "running mode of the program (0: Compute maximum likelihood tree from copy number profile; 1: Test on example data; 2: Compute the likelihood of a given tree with branch length; 3: Compute the maximum likelihood of a given tree; 4: Infer ancestral states of a given tree from copy number profile; 5: get segment file only)")
    ("bootstrap,b", po::value<int>(&bootstrap)->default_value(0), "doing bootstrap or not")

    ("model,d", po::value<int>(&model)->default_value(2), "model of evolution (0: Mk, 1: one-step bounded (total), 2: one-step bounded (haplotype-specific), 3: independent Markov chains)")
    ("constrained", po::value<int>(&cons)->default_value(1), "constraints on branch length (0: none, 1: fixed total time)")
    ("estmu,u", po::value<int>(&estmu)->default_value(0), "estimation of mutation rate (0: mutation rate fixed to be the given value, 1: estimating mutation rate)")
    ("bsr_mode", po::value<int>(&bsr_mode)->default_value(0), "branch-specific-rate inference mode (0: constant rate, 1: shared branch multiplier, 2: independent event-specific branch rates, 3: random local clock)")
    ("optim", po::value<int>(&optim)->default_value(1), "method of optimization (0: Simplex, 1: L-BFGS-B)")

    // limits on copy number changes
    ("cn_max", po::value<int>(&cn_max)->default_value(4), "maximum copy number of a segment allowed by the bounded model, used in likelihood computation")
    ("max_wgd", po::value<int>(&max_wgd)->default_value(1), "maximum number of WGD allowed, determining the dimension of rate matrix for WGD")
    ("max_chr_change_haplotype", po::value<int>(&max_chr_change_haplotype)->default_value(1), "maximum number of chromosome gain/loss allowed for each haplotype, determining the dimension of rate matrix for chromosome gain/loss")
    ("max_site_change_haplotype", po::value<int>(&max_site_change_haplotype)->default_value(2), "maximum number of site duplication/deletion allowed for each haplotype, determining the dimension of rate matrix for site duplication/deletion")
    ("m_max", po::value<int>(&m_max)->default_value(1), "maximum number of copies of a segment in a chromosome (not used for now)")

    // types of copy number changes
    ("is_total", po::value<int>(&is_total)->default_value(1), "whether or not the input is total copy number")
    ("is_rcn", po::value<int>(&is_rcn)->default_value(0), "whether or not the input is relative copy number")
    ("is_bin", po::value<int>(&is_bin)->default_value(1), "whether or not the input copy number is for each bin. If not, the input copy number is read as it is. Or else, consecutive bins will be merged")
    ("incl_all", po::value<int>(&incl_all)->default_value(1), "how the invariant sites (normal copy number in every sample) enter the likelihood, with is_bin 0 (1: each is listed as a site of its own; 0: they are left out of the site list and the likelihood of one all-normal site times their number is added)")

    ("cn_type", po::value<int>(&cn_type)->required(), "(required) Type of copy number changes to consider (0: only segment-level mutations (ONLY_SEG), 1: only chromosome gain/loss and whole genome doubling (EXCLUDE_SEG), 2: only duplication/deletion and whole genome doubling (EXCLUDE_CHR), 3: only duplication/deletion and chromosome gain/loss (EXCLUDE_WGD), 4: all types of mutations (ALL))")

    ("use_repeat", po::value<int>(&use_repeat)->default_value(1), "whether or not to use repeated site patterns when computing the likelihood")
    ("correct_bias", po::value<int>(&correct_bias)->default_value(1), "whether to add the likelihood of the invariant sites that the site list leaves out; with is_bin 0 it follows incl_all (0 with incl_all 1, 1 with incl_all 0) and any other value is overridden")

    // options related to inferring ancestry state
    ("infer_marginal_state", po::value<int>(&infer_marginal_state)->default_value(1), "whether or not to infer marginal ancestral state of MRCA")
    ("infer_joint_state", po::value<int>(&infer_joint_state)->default_value(1), "whether or not to infer joint ancestral state of all internal nodes")
    ("edge_rate_file", po::value<string>(&edge_rate_file)->default_value(""), "mode 4 only: per-edge rate table (the .edge_rates.txt written by cnetml or the -edge_rates.txt written by cnets) used to infer ancestral states under branch-specific rates; requires model 3 (-d 3). Empty: all edges use the global rates")
    // ("min_asr", po::value<double>(&min_asr)->default_value(0.5), "minimum posterior probability to determine the best ancestral state")

    ("init_tree", po::value<int>(&init_tree)->default_value(0), "method of building inital tree (0: Random coalescence tree, 1: Maximum parsimony tree)")
    ("dir_itrees", po::value<string>(&dir_itrees)->default_value(""), "directory containing provided inital trees")

    // options related to simulation of random coalescent tree
    ("epop", po::value<int>(&Ne)->default_value(2), "effective population size of cell populations")
    ("gtime", po::value<double>(&gtime)->default_value(1), "generation time in year")
    ("beta", po::value<double>(&beta)->default_value(0), "population growth rate")

    // options related to tree searching and optimization
    ("tree_search", po::value<int>(&tree_search)->default_value(1), "method of searching tree space (0: Genetic algorithm, 1: Random-restart hill climbing, 2: Exhaustive search)")
    ("speed_nni", po::value<int>(&speed_nni)->default_value(1), "whether or not to do reduced NNI while doing hill climbing NNIs")
    ("npop,p", po::value<int>(&Npop)->default_value(100), "number of population in genetic algorithm or maximum number of initial trees")
    ("ngen,g", po::value<int>(&Ngen)->default_value(50), "number of generation in genetic algorithm or maximum number of times to perturb/optimize a tree")
    ("nstop,e", po::value<int>(&max_static)->default_value(10), "Stop after this number of times that the tree does not get improved")
    ("tolerance,r", po::value<double>(&tolerance)->default_value(0.01), "tolerance value in maximization methods")
    ("miter,m", po::value<int>(&miter)->default_value(2000), "maximum number of iterations in maximization")
    ("factr", po::value<double>(&factr)->default_value(1e7), "L-BFGS-B stops when an iteration reduces the negative log-likelihood by less than factr times the machine precision, relative to its value (1e7: about 2e-9; smaller is stricter and slower)")
    ("max_restarts", po::value<int>(&max_restarts)->default_value(2), "after L-BFGS-B stops on that relative-reduction test, restart it from the stopping point at most this many times; a restart that gains less than loglh_epsilon ends them (0: never restart)")
    ("loglh_epsilon", po::value<double>(&loglh_epsilon)->default_value(0.001), "tolerance value bewteen log likelihood values")
    ("ssize,z", po::value<double>(&ssize)->default_value(0.01), "initial step size used in GSL optimization")
    ("scale_tobs", po::value<double>(&scale_tobs)->default_value(1.0), "scale factor to get lower limit of root age when doing constrained optimization (BFGS) based on maximimum sample time difference.")

    // mutation rates
    // TODO by wrl: add rate unit 
    ("mu,x", po::value<double>(&mu)->default_value(0.02), "overall mutation rate")
    ("dup_rate", po::value<double>(&dup_rate)->default_value(0.001), "duplication rate")
    ("del_rate", po::value<double>(&del_rate)->default_value(0.001), "deletion rate")
    ("chr_gain_rate", po::value<double>(&chr_gain_rate)->default_value(0), "chromosome gain rate")
    ("chr_loss_rate", po::value<double>(&chr_loss_rate)->default_value(0), "chromosome loss rate")
    ("wgd_rate", po::value<double>(&wgd_rate)->default_value(0), "WGD (whole genome doubling) rate")
    ("rlc_search_method", po::value<int>(&rlc_search_method)->default_value(1), "outer search for bsr_mode=3 ML-RLC shift edges (0: exhaustive search over all shift-edge subsets [small trees only], 1: stepwise greedy search [default], 2: genetic algorithm [not yet implemented])")
    ("rlc_criterion", po::value<int>(&rlc_criterion)->default_value(0), "model-selection criterion for bsr_mode=3 ML-RLC shift-edge search (0: AIC, 1: BIC)")
    ("estimate_bsr0_first", po::value<int>(&estimate_bsr0_first)->default_value(0), "for bsr_mode>0: 0=skip calibration, estimate the trunk edge's (root -> MRCA) own rate jointly with per-edge multipliers/shifts [default], 1=calibrate bsr0 rates first then estimate per-edge multipliers relative to that reference")

    ("verbose", po::value<int>(&debug)->default_value(0), "verbose level (0: default, 1: debug)")
    ("seed", po::value<unsigned>(&seed)->default_value(0), "seed used for generating random numbers")
    ;

    po::options_description cmdline_options;
    cmdline_options.add(generic).add(required).add(optional);
    po::variables_map vm;

    try {
      po::store(po::command_line_parser(argc, argv).options(cmdline_options).run(), vm);
      if(vm.count("help")){
          cout << cmdline_options << endl;
          return 0;
      }
      if(vm.count("version")){
          cout << "CNETML [version " << version_string() << "], a program to build a maximum likelihood phylogenetic tree from total or haplotype-specific copy number profiles of multiple (spatio-temporal) samples for a single patient" << endl;
          cout << "This program can also be used to compute the likelihood and ancestral states of a given tree, maximum likelihood of a tree with fixed topology (and/or mutation rates), given the copy number profiles." << endl;
          return 0;
      }
      po::notify(vm);
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    assert(optim <= 1);
    assert(model <= 3);

    if(bsr_mode > 0 && optim != 1){
        cerr << "Error: bsr_mode=" << bsr_mode << " requires L-BFGS-B optimizer (--optim 1)." << endl;
        exit(EXIT_FAILURE);
    }
    if(bsr_mode > 0 && estmu){
        cerr << "Error: bsr_mode=" << bsr_mode << " is incompatible with estmu=" << estmu << ", which is used for estimating constant mutation rates." << endl;
        exit(EXIT_FAILURE);
    }
    if(bsr_mode > 0 && mode != 3){
        cerr << "Error: bsr_mode=" << bsr_mode << " is not compatible with mode=" << mode << "." << endl;
        exit(EXIT_FAILURE);
    }
    // Branch-specific rates only enter the likelihood of model 3 (DECOMP):
    // targetFunk uses the per-edge rates only for that model, so with any
    // other model the multipliers stay at 1 and the option changes nothing.
    if(bsr_mode > 0 && model != 3){
        cerr << "Error: bsr_mode=" << bsr_mode << " requires model=3 (--model 3, independent Markov chains); with model=" << model << " the branch-specific rates would be ignored." << endl;
        exit(EXIT_FAILURE);
    }
    if(rlc_search_method != 0 && rlc_search_method != 1 && rlc_search_method != 2){
        cerr << "Error: unknown rlc_search_method=" << rlc_search_method << " (0: exhaustive search, 1: stepwise greedy search, 2: genetic algorithm)." << endl;
        exit(EXIT_FAILURE);
    }
    if(rlc_search_method == 2){
        cerr << "Error: rlc_search_method=2 (genetic algorithm) is not implemented yet." << endl;
        exit(EXIT_FAILURE);
    }
    // [2026-07-21 added]
    if(rlc_criterion != 0 && rlc_criterion != 1){
        cerr << "Error: unknown rlc_criterion=" << rlc_criterion << " (0: AIC, 1: BIC)." << endl;
        exit(EXIT_FAILURE);
    }
    if(edge_rate_file != "" && mode != 4){
        cerr << "Error: edge_rate_file is only used with mode=4 (ancestral state reconstruction)." << endl;
        exit(EXIT_FAILURE);
    }
    // only the independent-chain likelihood reads per-edge rates
    if(edge_rate_file != "" && model != DECOMP){
        cerr << "Error: edge_rate_file requires model 3 (-d 3); model=" << model << " uses the same rates on all edges." << endl;
        exit(EXIT_FAILURE);
    }

    // With is_bin 0 the invariant sites (normal copy number in every sample)
    // enter the likelihood either way: incl_all 1 lists each as a site of its
    // own, so nothing is added back; incl_all 0 leaves them out of the site
    // list, so the likelihood of one all-normal site times their number must
    // be added (correct_bias). Settled here so the settings printed below are
    // the ones in use. Before, incl_all 1 cleared correct_bias after the
    // printout and incl_all 0 accepted correct_bias 0, which dropped the
    // invariant sites from the likelihood. [2026-10-28 changed]
    if(!is_bin){
        if(!incl_all && !correct_bias){
            cout << "Note: incl_all 0 leaves the invariant sites out of the site list; using correct_bias 1 to add their likelihood back" << endl;
        }
        correct_bias = incl_all ? 0 : 1;
    }

    // Always MT19937 (GSL's default), named here rather than taken from
    // gsl_rng_env_setup(): that would let a GSL_RNG_TYPE variable in the
    // environment silently swap the generator and change every seeded result.
    r = gsl_rng_alloc(gsl_rng_mt19937);
    cout << "version:" << "\t" << version_string() << endl;
    seed = setup_rng(r, seed);
    seed_in_use = seed;

    int num_total_bins = 0;
    int Nchar = 0;  // number of sites
    int num_invar_bins = 0;   // number of invariant sites

    // tobs already defined globally
    if(time_file != ""){
        tobs = read_time_info(time_file, Ns, age);
    }else{
        tobs = vector<double>(Ns, 0.0);
    }
    cout << "\nInput real sample times:";
    for(auto t : tobs){
      cout << "\t" << t;
    }
    cout << endl;

    print_desc(cons, estmu, correct_bias, use_repeat, optim, model, is_total, age, cn_type);

    INPUT_PROPERTY input_property{.Ns = Ns, .cn_max = cn_max, .max_wgd = max_wgd,
                                  .max_chr_change_haplotype = max_chr_change_haplotype,
                                  .max_site_change_haplotype = max_site_change_haplotype,
                                  .model = model, .is_total = is_total, .is_rcn = is_rcn,
                                  .is_bin = is_bin, .incl_all = incl_all};
    print_input_property(input_property);

    INPUT_DATA input_data{.num_invar_bins = num_invar_bins, .num_total_bins = num_total_bins,
                          .seg_size = Nchar, .sample_num_wgd = sample_num_wgd,
                          .chr_max_change = chr_max_change, .site_max_change = site_max_change};
    if(debug > 1) cout << "Input data before reading copy numbers: " << input_data << std::endl;


    map<int, vector<vector<int>>> data;
    map<int, vector<vector<int>>> data_change;  // for copy number changes

    cout << "\nReading input copy numbers" << endl;
    if(is_bin){  // site as segment
        cout << "Merging consecutive bins in the input" << endl;
    }else{
        if(incl_all){
            cout << "Using all input segments " << endl;    // each invariant site is a site of its own; correct_bias is 0 (settled above)
        }else{
            cout << "Using only variable input segments " << endl;
        }
    }

    cout << "\nReading copy number profiles for tree inference" << endl;
    if(model == DECOMP){
        read_data_var_regions_by_chr_change(data_change, data_file, seg_file, meta_file, input_property, input_data, debug);
        if(debug > 1) print_data_map<int>(data_change);

        // convert observed copy numbers into decomposition format
        cout << "\nBuilding decomposition table for observed copy numbers" << endl;        
        get_obs_vector_by_chr_change(data_change, vobs_change, Ns);
        if(debug > 1){
            print_data_map<CN_CHANGE>(vobs_change);
        }       
    }else{       
        read_data_var_regions_by_chr_state(data, data_file, seg_file, input_property, input_data, debug);
        get_obs_vector_by_chr_state(data, vobs, Ns);
    }

    if(debug > 1) cout << "Input data after reading files: " << input_data << std::endl;
 
    if(mode == 5){
        cout << "Segment file has been generated: " << seg_file << endl;
        exit(EXIT_SUCCESS);
        gsl_rng_free(r);
    }

    // assign variables back for those changed during input parsing
    num_invar_bins = input_data.num_invar_bins;
    num_total_bins = input_data.num_total_bins;
    Nchar = input_data.seg_size;
    sample_num_wgd = input_data.sample_num_wgd;
    chr_max_change = input_data.chr_max_change;
    site_max_change = input_data.site_max_change;

    cout << "\nNumber of invariant bins after reading input is: " << num_invar_bins << endl;
    if(num_total_bins == num_invar_bins){
        cout << "There are no variant segments in the input data!" << endl;
        exit(EXIT_FAILURE);
    }

    if(is_rcn && !(cn_type == ONLY_SEG)){
        cout << "Relative copy number input only supports rate estimation at segment level!" << endl;
        cn_type = ONLY_SEG;    
    }

    if(model == DECOMP){      
        // The estimated values may be non-zero even when no certain events, such as chr gain/loss
        // Using CN type tag to control the max_* values, which will determine the dimensions of rate matrices

        // These estimations are mainly for diagnositics and switch to turn on different rate matrices
        // The rate dimensions are mainly determined by input parameters
        // 1) WGD per sample and global max_wgd
        if(cn_type != ONLY_SEG && cn_type != EXCLUDE_WGD && !is_rcn){
            max_wgd_sample = *max_element(sample_num_wgd.begin(), sample_num_wgd.end());
        }

        // 2) chromosome change per sample (gain and loss) and global max_chr_change
        if(!is_rcn && (cn_type == EXCLUDE_SEG || cn_type == EXCLUDE_WGD || cn_type == ALL )){ 
            max_chr_change = *max_element(chr_max_change.begin(), chr_max_change.end());
        }

        // 3) site change per sample and global max_site_change
        if(cn_type != EXCLUDE_SEG){ 
            max_site_change = *max_element(site_max_change.begin(), site_max_change.end());
        }

        if(cn_type == EXCLUDE_CHR){     // no need to consider number of site copies before chromosome gain/loss
            m_max = 0;
        }

        cout << "Copy number alteration events estimated from observed copy numbers:" << endl;
        cout << "\tmaximum number of WGD events is " << max_wgd_sample << endl;
        cout << "\tmaximum number of chromosome gain/loss events on one chromosome is " << max_chr_change << endl;
        cout << "\tmaximum number of site duplication/deletion events is " << max_site_change << endl;
        // cout << "\tmaximum number of site duplication/deletion change before chromosome gain/loss is " << m_max << endl;

        // the WGD chain has max_wgd + 1 states, so a sample with more WGDs has no tip state
        if(max_wgd_sample > max_wgd){
            cerr << "A sample has " << max_wgd_sample << " WGDs (from its mean copy number, or from --meta_file), more than --max_wgd "
                 << max_wgd << " allows. Rerun with --max_wgd " << max_wgd_sample << "." << endl;
            exit(EXIT_FAILURE);
        }

        // cn_type 0 and 3 build no WGD chain and assume no WGD in any sample
        if((cn_type == ONLY_SEG || cn_type == EXCLUDE_WGD) && !is_rcn && !sample_num_wgd.empty()){
            int max_wgd_data = *max_element(sample_num_wgd.begin(), sample_num_wgd.end());
            if(max_wgd_data > 0){
                cout << "Warning: a sample has " << max_wgd_data << " WGD(s) (from its mean copy number, or from --meta_file), "
                     << "but --cn_type " << cn_type << " does not model WGD. Consider --cn_type 2 or 4." << endl;
            }
        }
    }
    
    if(model == MK)   mu = 1 / Nchar;

    // TODO: may add arm-level rates later
    vector<double> rates{mu, dup_rate, del_rate, chr_gain_rate, chr_loss_rate, wgd_rate};

    max_tobs = *max_element(tobs.begin(), tobs.end());
    // a list of nodes to loop over for bottom-up likelihood computation, and the root is last
    vector<int> knodes(Ns, 0);
    // "n" for BIC and AICc in the bsr_mode=3 search (compute_rlc_ic, optimization.hpp):
    // the number of sites that enter the likelihood. The invariant sites enter either
    // way: with is_bin=0 and incl_all=1 each is a site of its own, computed separately,
    // so Nchar already counts them; otherwise the site list leaves them out and the
    // correct_bias term adds the likelihood of one all-normal site times their number.
    // With incl_all=0 and correct_bias=0 they are dropped and do not count. The
    // likelihood is the same under both layouts, so n must be too. [2026-10-27 changed]
    // Decided with the group: normal sites are part of the likelihood by default, so
    // they count; the previous rule (n = Nchar) counted them with incl_all=1 only.
    bool invar_sites_listed = (!is_bin && incl_all);
    int n_sites_for_ic = Nchar + ((!invar_sites_listed && correct_bias) ? num_invar_bins : 0);
    lnl_type = {.model = model, .cn_max = cn_max, .max_wgd = max_wgd,
                .max_chr_change_haplotype = max_chr_change_haplotype,
                .max_site_change_haplotype = max_site_change_haplotype,
                .is_total = is_total, .cons = cons, .max_tobs = max_tobs, .patient_age = age,
                .use_repeat = use_repeat, .correct_bias = correct_bias,
                .num_invar_bins = num_invar_bins, .n_sites_for_ic = n_sites_for_ic,
                .cn_type = cn_type, .knodes = knodes};
    // important variables for independent Markov chains model
    obs_decomp = {.m_max = m_max, .max_wgd = max_wgd_sample, .max_chr_change = max_chr_change,
                  .max_site_change = max_site_change};

    int opt_one_branch = 0; // optimize all branches by default
    opt_type.estmu = estmu;
    opt_type.bsr_mode = bsr_mode;
    opt_type.tolerance = tolerance;
    opt_type.miter = miter;
    opt_type.opt_one_branch = opt_one_branch;
    opt_type.tobs = tobs;
    opt_type.scale_tobs = scale_tobs;
    opt_type.rlc_shift_eids = {};
    opt_type.rlc_search_method = rlc_search_method;
    opt_type.rlc_criterion = rlc_criterion;
    opt_type.estimate_bsr0_first = (bool)estimate_bsr0_first;
    opt_type.rlc_raw_logL = std::numeric_limits<double>::quiet_NaN();
    opt_type.rlc_penalized_score = std::numeric_limits<double>::quiet_NaN();
    opt_type.factr = factr;
    opt_type.max_restarts = max_restarts;
    opt_type.restart_tol = loglh_epsilon;
    opt_type.print_fits = debug > 0;
    if(optim == BFGS && (mode == 0 || mode == 1 || mode == 3)){
        cout << "[optim] L-BFGS-B: central differences on log-scaled rates, multipliers and branch lengths"
             << "; tolerance=" << tolerance << " factr=" << factr << " miter=" << miter
             << " max_restarts=" << max_restarts << " (restart gain tolerance " << loglh_epsilon << ")" << endl;
    }

    if(bootstrap){
        cout << "\nDoing bootstapping " << endl;
        if(model == DECOMP){
            cout << "   Using decomposition format for bootstrapping " << endl;
            get_bootstrap_vector_by_chr<CN_CHANGE>(data_change, vobs_change, r);
            if(debug){
                cout << " Copy number change matrix after bootstapping" << endl;
                for(auto it : vobs_change){
                    cout << it.first << "\t" << it.second.size() << endl;
                }
            }
        }else{
            cout << "   Using copy number values for bootstrapping " << endl;
            get_bootstrap_vector_by_chr<int>(data, vobs, r);
            if(debug){
                cout << " Copy number matrix after bootstapping" << endl;
                for(auto it : vobs){
                    cout << it.first << "\t" << it.second.size() << endl;
                }
            }            
        }
    }

    if(mode == 0){
      cout << "\nBuilding maximum likelihood tree from copy number profile " << endl;

      if(init_tree == 0){
        cout << "   Using random coalescence trees as initial trees " << endl;
      }else{
        cout << "   Using stepwise addition trees as initial trees " << endl;
      }

      string real_tstring = "";   // used for comparison to searched trees
      if(tree_file != ""){
          cout << " Assuming the input tree is real" << endl;
          evo_tree real_tree = get_tree_from_file(tree_file, Ns, rates, max_tobs, age, cons);
          real_tstring = order_tree_string_uniq(create_tree_string_uniq(real_tree));
          // cout << " the string representation is " << real_tstring << endl;

          double lnl = compute_tree_likelihood(real_tree, vobs, vobs_change, obs_decomp, comps, lnl_type, debug);
          cout << "   The log likelihood of the real tree using initial rates is " << lnl << endl;
      }

      // nodes are in an order suitable for dynamic programming (lower nodes at first, which may be changed after topolgy change)
      initialize_knodes(lnl_type.knodes, Ns);
      ITREE_PARAM itree_param{.Ne = Ne, .beta = beta, .gtime = gtime};
      find_ML_tree(real_tstring, num_total_bins, ofile, tree_search, Ns, Npop, Ngen, init_tree, dir_itrees, max_static, ssize, optim, rates, itree_param, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, mode, loglh_epsilon, speed_nni, debug);

    }else if(mode == 1){   // test mode
        if(tree_file == ""){
          cout << "An input tree must be provided!" << endl;
          exit(EXIT_FAILURE);
        }
        cout << "Running test on input tree " << tree_file << endl;
        TimePoint t_mode1_start = now();

        input_data.num_invar_bins = 0;
        input_data.num_total_bins = 0;
        input_data.seg_size = 0;
        cout << "Running data without grouping by chromosome" << endl;
        vector<vector<int>> data0 = read_data_var_regions(data_file, input_property, input_data, debug);
        // Construct the CN matrix
        // cout << "The number of sites used in vobs0: " << data0.size() << endl;
        vector<vector<int>> vobs0;
        for(int nc = 0; nc < data0.size(); ++nc){
          vector<int> obs;
          for(int i = 0; i < Ns; ++i){
            obs.push_back(data0[nc][i+3]);
          }
          vobs0.push_back(obs);
        }

        run_test(tree_file, Ns, num_total_bins, Nchar, vobs0, input_data.seg_size, rates, ssize, tolerance, miter, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, debug);

        TimePoint t_mode1_end = now();
        cout << "[TIME] mode 1 total: "
             << elapsed_seconds(t_mode1_start, t_mode1_end) << " s" << endl;

    }else if(mode == 2){
        cout << "Computing the likelihood of a given tree from copy number profile " << endl;
        TimePoint t_mode2_start = now();

        evo_tree tree = get_tree_from_file(tree_file, Ns, rates, max_tobs, age, cons);

        double lnl = compute_tree_likelihood(tree, vobs, vobs_change, obs_decomp, comps, lnl_type, debug);

        TimePoint t_mode2_end = now();
        cout << "The log likelihood of the input tree is " << lnl << endl;
        cout << "[TIME] mode 2 total: "
             << elapsed_seconds(t_mode2_start, t_mode2_end) << " s" << endl;


    }else if(mode == 3){
        cout << "Computing maximum likelihood of a given tree from copy number profile " << endl;
        TimePoint t_mode3_start = now();

        evo_tree tree = get_tree_from_file(tree_file, Ns, rates, max_tobs, age, cons);

        // initialise all edge_rates to global rates (K=0 starting point)
        RateSet global_rates(0, tree.dup_rate, tree.del_rate,
                                tree.chr_gain_rate, tree.chr_loss_rate, tree.wgd_rate);
        tree.init_edge_rates(global_rates);

        maximize_tree_likelihood(tree, num_total_bins, ofile, vobs, vobs_change, obs_decomp, comps, lnl_type, opt_type, mode, optim, ssize, debug);

        TimePoint t_mode3_end = now();
        cout << "[TIME] mode 3 total: "
             << elapsed_seconds(t_mode3_start, t_mode3_end) << " s" << endl;
    }else{
        cout << "Inferring ancestral states of a given tree from copy number profile " << endl;
        TimePoint t_mode4_start = now();

        evo_tree tree = get_tree_from_file(tree_file, Ns, rates, max_tobs, age, cons);

        if(edge_rate_file != ""){
            cout << "Reading branch-specific rates from " << edge_rate_file << endl;
            tree.read_edge_rates(edge_rate_file);

            // A rate that is zero on every edge freezes that chain. cnetml writes 1e-20
            // for event types it does not model, so treat tiny values as zero here.
            const double ZERO_RATE = 1e-15;
            auto all_zero = [&](double RateSet::* field){
                for(const auto& rs : tree.edge_rates){
                    if(rs.*field > ZERO_RATE) return false;
                }
                return true;
            };
            vector<pair<string, double RateSet::*>> used_rates;
            if(obs_decomp.max_site_change > 0){
                used_rates.push_back({"dup_rate", &RateSet::dup});
                used_rates.push_back({"del_rate", &RateSet::del});
            }
            if(obs_decomp.max_chr_change > 0){
                used_rates.push_back({"chr_gain_rate", &RateSet::chr_gain});
                used_rates.push_back({"chr_loss_rate", &RateSet::chr_loss});
            }
            if(obs_decomp.max_wgd > 0){
                used_rates.push_back({"wgd_rate", &RateSet::wgd});
            }
            for(const auto& [name, field] : used_rates){
                if(all_zero(field)){
                    cout << "Warning: " << name << " is zero on every edge in " << edge_rate_file
                         << ", but the data contain this type of change." << endl;
                }
            }
        }

        if(!incl_all){
            incl_all = 1;
            // the input has already been read, so this does not add the invariant sites back
            cout << "Mode 4 uses the sites that were read (variable sites only with --incl_all 0), with no separate term for invariant sites" << endl;
        }

        // only internal nodes
        vector<int> inodes = get_inodes_bottom_up(tree, debug);

        if(infer_marginal_state){
            cout << "\nInferring marginal ancestral states" << endl;
            double lnl = 0.0;
            if(model == DECOMP){
               lnl = reconstruct_marginal_ancestral_state_decomp(tree, vobs_change, inodes, obs_decomp, lnl_type, edge_rate_file != "", ofile, debug);
            }else{
            //    assert(model == BOUNDA);
               lnl = reconstruct_marginal_ancestral_state(tree, vobs, inodes, model, cn_max, use_repeat, is_total, ofile);
            }
            cout << "The log likelihood of the input tree computed during state reconstruction is " << lnl << endl;
        }

        if(infer_joint_state){
            cout << "\nInferring joint ancestral states" << endl;
            if(model == DECOMP){
               reconstruct_joint_ancestral_state_decomp(tree, vobs_change, inodes, obs_decomp, lnl_type, edge_rate_file != "", ofile, debug);
            }else{
            //    assert(model == BOUNDA);
               reconstruct_joint_ancestral_state(tree, vobs, inodes, model, cn_max, use_repeat, is_total, m_max, ofile);
            }
        }

        TimePoint t_mode4_end = now();
        cout << "[TIME] mode 4 total: "
             << elapsed_seconds(t_mode4_start, t_mode4_end) << " s" << endl;
    }

    gsl_rng_free(r);

    print_optim_stats(cout);

    TimePoint t_program_end = now();
    cout << "[TIME] Total program time: "
         << elapsed_seconds(t_program_start, t_program_end) << " s" << endl;
}
