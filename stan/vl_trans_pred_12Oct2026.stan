functions{
  real calc_rate_intra(int trans_form, real use_param1, real use_param2, real use_param3, real t, real log10_v){
    // given a functional form of the vl x transmission rate relationship (trans_form),
    // parameters of that functional form (use_param*),
    // duration of partnership (t),
    // and log10 viral load (log10_v)
    // returns the log probability of no intra-couple transmission
    if (trans_form == 1){
      // trans_form == 1: viral establishment model
      return 108*use_param1*(1 - pow(1 - use_param2, use_param3*pow(10, log10_v)));
    }else if (trans_form == 2){
      // trans_form == 2: sigmoidal (hill) function
      return (use_param1 / (1 + pow(10, -use_param2 * (log10_v - use_param3))));
    }else if (trans_form == 3){
      // don't have a name for this one 
      return 108*(1 - pow(inv(use_param1)/(inv(use_param1) + pow(10, log10_v)), use_param2));
    }else{
      return 0;
    }
  }


  array[] real normalize_log_probs(int output_size, array[] real x){
    // given a vector of mutually exclusive probabilities,
    // normalizes to sum to 1
    real tot_log_prob = log_sum_exp(x);
    array[output_size] real output;
    output[:] = x[:];
    for (i in 1:output_size){
      output[i] -= tot_log_prob;
    }
    return(output);
  }


  array[,] real calc_trunc_norm_log_probs(real mu, real sigma, real a, int N_b, vector b, array[] int use_b){
    // given mu and sigma and a lower truncation point (a) and a vector of intermediate truncation points (b)
    // and an array of which intermediate points to use  (use_b)
    // returns the log density that is above the lower truncation point (normalization constant)
    // and the normalized log density above below each of the intermediate truncation points
    array[N_b, 3] real out;
    real log_prob_lt_a = normal_lcdf(a | mu, sigma);
    for (i in 1:N_b){
      out[i,1] = log1m_exp(log_prob_lt_a);
      if (use_b[i]==1){
        out[i,2] = log_diff_exp(normal_lcdf(b[i] | mu, sigma), log_prob_lt_a) - out[i,1];
        out[i,3] = log1m_exp(out[i,2]);
      }
    }
    return(out);
  }


  array[,] real calc_ind_log_likelihood(
      int trans_form,
      int trans_vl,
      array[] real log10_v,
      array[] int tx,
      array[] int period_q,
      array[,] real period_t,
      vector period_tot_t,
      array[,] int period_donor_v_idx,
      int ind_any_period_linkage_bool,
      array[] int period_linkage_bool,
      array[,] int output_sizes,
      array[] int putative_log10_v_idx,
      array[,] real putative_log10_v,
      array[,] real putative_log10_v_log_prob,
      vector trans_params,
      array[] int period_y,
      real base_log_prob
      ){
    // given observed viral load (log10_v), treatment status (tx), period data (period_q, period_t, period_tot_t),
    // and putative viral load observations (putative_log10_v) for certain viral load indices (putative log10_v_idx)
    // iterate over all possible pairwise combinations of below-detection viral loads calculate:
    // 1) prior probability of pairwise combination
    // 2) prior probability of pairwise combination x 
    //    likelihood conditional on pairwise combination
    // 3) prior probability of pairwise combination x 
    //    likelihood conditional on pairwise combination x 
    //    expected number of intra-couple transmissions among periods with linkage data conditional on transmission occurring
    // If there are no more pairwise combinations, then jump to calculating likelihood
    if (size(output_sizes) == 0){
      // initialize log likelihood with base (prior) log probability
      // first row: prior probability of each pairwise combination
      // second row: prior probability of each pairwise combination x likelihood given pairwise combination
      // third row: prior probability of each pairwise combination x likelihood given pairwise combination x E(# intra-couple given pairwise combination)
       array[3,1] real out_log_likelihood = rep_array(base_log_prob, 3,1);
      // temporary data objects
      real tmp_epoch_intra_rate; // per-epoch intra-couple rate 
      real tmp_epoch_log_prob_no_trans; // per-epoch log probability of no transmission 
      vector[max(period_q)] tmp_period_per_epoch_log_prob_intra;
      real tmp_period_log_prob_no_trans; // per-period log probability of no transmission
      real tmp_period_log_prob_any_trans; // per-period log probability any any transmission occcurring 
      real tmp_ind_log_prob_intra = negative_infinity(); // per-individual cumulative probability of intra-couple transmission
      // no viral loads to impute, so calulate directly
      for (k in 1:size(period_t)){
        // reset log probability of intra couple transmission given no prior transmission
        tmp_period_per_epoch_log_prob_intra[:] = rep_vector(0, max(period_q));
        // reset cumulative log probability of no transmission across epochs
        tmp_period_log_prob_no_trans = 0;
        // no prior seroconversion at first epoch since HIV- at period initiation by default
        // already do this below
        //tmp_period_per_epoch_log_prob_intra[1] = 0;
        for (l in 1:period_q[k]){
          // intra-couple transmission rate
          // if trans_vl == 2 (only use pre-treatment to estimate transmission rate curve)
          // and tx == 1 (on treatment)
          // then, assign transmission to VL-independent process
          tmp_epoch_intra_rate = 
              ((trans_vl == 2) && (tx[period_donor_v_idx[k,l]] == 1)) ? 
              trans_params[5] : 
              calc_rate_intra(
                trans_form,
                trans_params[1], trans_params[2], trans_params[3],
                period_t[k,l],
                log10_v[period_donor_v_idx[k,l]]);
          // probability of no transmission (extra-partner or intra-couple)
          tmp_epoch_log_prob_no_trans = 
            -1*trans_params[4]*period_t[k,l] +
            -1*tmp_epoch_intra_rate*period_t[k,l];
          if (period_linkage_bool[k] == 1){
            tmp_period_per_epoch_log_prob_intra[l] += 
              log1m_exp(tmp_epoch_log_prob_no_trans) + 
              log(tmp_epoch_intra_rate) - 
              log(tmp_epoch_intra_rate + trans_params[4]);
             // for all later epochs, iterate log probability of no prior seroconversion
            tmp_period_per_epoch_log_prob_intra[(l+1):period_q[k]] += tmp_epoch_log_prob_no_trans;
            
          }
          // cumulative log probability of no intra couple transmission
          tmp_period_log_prob_no_trans += tmp_epoch_log_prob_no_trans;
        }
        if (period_linkage_bool[k] == 1){
          tmp_period_log_prob_any_trans = log1m_exp(tmp_period_log_prob_no_trans);
          tmp_ind_log_prob_intra = 
            log_sum_exp(tmp_ind_log_prob_intra,
              log_sum_exp(tmp_period_per_epoch_log_prob_intra[:period_q[k]]) - tmp_period_log_prob_any_trans);
          // log likelihod
          out_log_likelihood[2,1] += (period_y[k] == 1) ? tmp_period_log_prob_any_trans : tmp_period_log_prob_no_trans;
        }
        else{
          // log likelihod
          // only calculate the log1m_exp term if needed
          out_log_likelihood[2,1] += (period_y[k] == 1) ? log1m_exp(tmp_period_log_prob_no_trans) : tmp_period_log_prob_no_trans;
        }
      }
      if (ind_any_period_linkage_bool == 1){
        out_log_likelihood[3,1] = tmp_ind_log_prob_intra + out_log_likelihood[2,1];
      }
      return(out_log_likelihood);
    }
    else {
      // define output array
      array[3,output_sizes[1,3]] real out_log_likelihood;
      // define updated viral load array
      array[size(log10_v)] real use_log10_v;
      // initiate updated viral load array at observed
      use_log10_v[:] = log10_v;
      // iterate over potential viral loads for the first viral load to be imputed
      for (idx in 1:dims(putative_log10_v)[2]){
        // only iterate if there is some probability of occurring
        if (putative_log10_v_log_prob[1, idx] <= 0){
          // set to this viral load in putative viral load array
          use_log10_v[putative_log10_v_idx[1]] = putative_log10_v[1,idx];
          // calculate group log likelihood conditional on this viral load
          out_log_likelihood[:,(output_sizes[1,idx]+1):output_sizes[1,(idx+1)]] = 
            calc_ind_log_likelihood(
              trans_form,
              trans_vl,
              use_log10_v, // unique viral loads used in group periods
              tx,
              period_q, // number of epochs for each period in this group
              period_t, // time associated with each epoch in this group
              period_tot_t, // total time for each period
              period_donor_v_idx, // for each epoch in this group, what are the time and viral load indices among the unqiue ones to this group
              ind_any_period_linkage_bool,
              period_linkage_bool,
              output_sizes[2:,:],
              putative_log10_v_idx[2:], // indices of the viral loads that need to be imputed
              putative_log10_v[2:,:], // possible values for each that need to be imputed
              putative_log10_v_log_prob[2:,:], // normalized probabilities of each of the possibles values, conditional on treatment status above
              trans_params, // VL-dependent transmission parameters
              period_y,// outcomes for each period,
              base_log_prob + putative_log10_v_log_prob[1, idx] // base log probability
              );        
        }
      }
      return(out_log_likelihood);
    }
  }
}


data {
  // Individual-level viral load model
  int<lower=1> N_ind;   // number of individuals with viral load data (including pre-treatment viral load model and transmission rate model)
  array[N_ind] int ind_sex; // 1 = Female, 2 = male
  int<lower=1> N; // number of viral load measurements
  array[N] int<lower=0, upper=N_ind> ind_idx; // index of individual assigned to each viral load measurement
  array[N] real<lower = 0> v; // viral load measurements (copies/mL), below detection = 1, assumed to be sorted temporally
  int<lower=1> L; // number of unique limits of detection (LODs)
  vector[L] lod; // unique LODs
  array[N] int<lower=1, upper=L> lod_idx; // limit of detection index for each viral load measurement
  array[N] int<lower = 0, upper = 1> tx_avail; // boolean indicating if v is sampled during treatment availability at a population-level
  array[N,L] int prev_putative_tx; // individual level cumulative number of below detection viral loads that could have been due to unreported treatment (e.g. below-detection) for each unique LOD
  array[N] int<lower=0, upper=1> tx; // boolean indicating self-reported treatment at time that viral load v was measured
  // Transmission model
  int<lower=1> P; // number of time periods over which transmission could have occurred
  int<lower=1> Q; // maximum number of viral loads per time period (code at present only tested with Q=2)
  array[P] int<lower=1, upper=Q> q; // number of observations per period
  array[P,Q] int<lower=-1> period_donor_v_idx; // donor viral load index in the viral load arrays above
  array[P,Q] real period_t; // duration of each time period
  array[P] int<lower = 0, upper=1> period_y; // whether transmission occurred or didn't occurr in that period
  // Run settings
  int<lower = 0, upper = 1> sample_from_posterior; // whether to sample from the posterior or the prior (0 = prior, 1 = posterior)
  real v_supr_min; // minimum viral load (copies/mL) of suppressed viral loads
  real v_supr_max; // maximum viral load (copies/mL) of suppressed viral loads
  int<lower=1, upper=2> trans_vl; // whether to use all proximal viral loads (1) or just pre-treatment proximal viral loads (2)
  int<lower=0, upper=1> constrain_prob_intra_given_transmission; // whether to constrain probability of intra couple given transmission
  int<lower=0> N_constrained; // how many transmission events to constrain
  real N_constrained_linked; // of those couples with linkage how many are linked
  array[P] int<lower=0, upper=1> period_linkage_bool; // periods to use for constraint
  int<lower=1, upper=3> trans_form; // functional form of the VL v. transmission risk relationship. 1: Virion-establishment, 2: Hill
  int<lower=0, upper=1> allow_saturation; // whether to all saturation of transmission risk (only used when trans_form = 1)
  real<lower=-1> c; // fixed value for scaling factor c in birth-death form, if <0 then estimated
}


transformed data{
  // Try to stick to:
  // i: indexes over viral load observations
  // j: indexes over period groups
  // k: indexes over periods
  // l: indexes over epochs within a period
  // ---------------- //
  // PARAMETER LIMITS //
  // ---------------- //
  //for (unused_idx in 1:1){ // fake loop for collapsing code
    real est_param1_lower = negative_infinity();
    real est_param1_upper = positive_infinity();
    real est_param2_lower = negative_infinity();
    real est_param2_upper = positive_infinity();
    real est_param3_lower = negative_infinity();
    real est_param3_upper = positive_infinity();
    if (trans_form == 2){
      est_param1_lower = 0;
      est_param2_lower = 0;
    }
  //}


  // ------------- //
  // BD IMPUTATION //
  // ------------- //
  //for (unused_idx in 1:1){ // fake loop for collapsing code
    // 1. Identify which viral loads are used in transmission period, below LOD, and:
    // --> A. no reported treatment, period_v_no_tx_bd
    // --> B. tx reported, peirod_v_tx_bd
    array[N] int<lower=0, upper=1> donor_v_no_tx_bd_bool = rep_array(0, N);
    array[N] int<lower=0, upper=1> donor_v_tx_bd_bool = rep_array(0, N);
    array[N] int<lower=0, upper=1> period_v_bool = rep_array(0, N);
    for (k in 1:P){
      for (l in 1:q[k]){
        period_v_bool[period_donor_v_idx[k,l]] = 1;
        // less than LOD
        if (v[period_donor_v_idx[k,l]] <= lod[lod_idx[period_donor_v_idx[k,l]]]){
          // not on treatment
          if (tx[period_donor_v_idx[k,l]] == 0){
            donor_v_no_tx_bd_bool[period_donor_v_idx[k,l]] = 1;
          }
          // on treatment
          else if (tx[period_donor_v_idx[k,l]] == 1){
            donor_v_tx_bd_bool[period_donor_v_idx[k,l]] = 1;
          }
        }
      }
    }

    // tabulate how many of each of those exist
    int N_donor_v_no_tx_bd = sum(donor_v_no_tx_bd_bool);
    int N_donor_v_tx_bd = sum(donor_v_tx_bd_bool);

    // get the indices of those occurrences
    // idx maps positions in the N_donor_v_non_tx_bd-length array to the N-length array
    // rev_idx maps positions in the N-length array to positions in the N_donor_v_non_tx_bd array
    array[N_donor_v_no_tx_bd] int donor_v_no_tx_bd_idx;
    array[N] int donor_v_no_tx_bd_rev_idx;
    array[N_donor_v_tx_bd] int donor_v_tx_bd_idx;
    array[N] int donor_v_tx_bd_rev_idx;
    int tmp1 = 1;
    int tmp2 = 1;
    for (i in 1:N){
      if (donor_v_no_tx_bd_bool[i] == 1){
        donor_v_no_tx_bd_idx[tmp1] = i;
        donor_v_no_tx_bd_rev_idx[i] = tmp1;
        tmp1 += 1;
      }
      else if (donor_v_tx_bd_bool[i] == 1){
        donor_v_tx_bd_idx[tmp2] = i;
        donor_v_tx_bd_rev_idx[i] = tmp2;
        tmp2 += 1;
      }
    }
  //}


  // --------------------- //
  // INDIVIDUAL ATTRIBUTES //
  // --------------------- //
  // 1. How many viral loads from each individual
  // For each BD viral load, how many possible values can it take on
  array[N_ind] int N_ind_v = rep_array(0, N_ind);
  for (i in 1:N){
    N_ind_v[ind_idx[i]] += 1;
  }


  // 2. For each individual, get counts and indices of various types of observations
  array[N_ind] int N_ind_bd = rep_array(0, N_ind); // Number of below-detection observations for each individual
  array[N_ind, L] int N_ind_no_tx_bd_per_lod = rep_array(0, N_ind, L); // NUmber of below-detection observations prior to self reported treatment for each individual
  array[N_ind, L] int N_ind_pre_tx_bd_per_lod = rep_array(0, N_ind, L); // NUmber of below-detection observations prior to treatment availability
  
  array[N_ind, L] int N_ind_tx_bd_per_lod = rep_array(0, N_ind, L); // Number of below-detection observations after self-reported treatment for each individual

  array[N_ind] int N_ind_ad = rep_array(0, N_ind);
  array[N_ind] int N_ind_no_tx_ad = rep_array(0, N_ind);
  array[N_ind] int N_ind_tx_ad = rep_array(0, N_ind);

  array[N_ind] int N_ind_putative_tx = rep_array(0, N_ind); // Number of observations suggestive of unreported treatment (BD during treatment availability w/o self-reported treatment)
  array[N_ind] int N_ind_ad_during_putative_tx = rep_array(0, N_ind); // Number of above-deetection observations during putative unreported treatment (AD during treatment availability w/o self-reported treatment)
  array[N_ind] int tmp_ind1 = rep_array(1, N_ind);

  array[N_ind, max(N_ind_v)] int ind_v_idx; // for each individual, what is the index in the v array of each of their unique viral loads
  array[N_ind, N] int ind_v_rev_idx; // for each individual, index in their individual-level array for each object in the N length array
  array[N_ind, max(N_ind_v)] int ind_bd_among_v_idx; // for each individaul, which of their v's is below-detection
  array[N_ind, max(N_ind_v)] int ind_ad_among_v_idx; // for each individaul, which of their v's is above-detection
  array[N_ind, max(N_ind_v)] int ind_no_tx_ad_among_v_idx; // for each individual, which of their v's is above detection prior to treatment availability
  array[N_ind, max(N_ind_v)] int ind_tx_ad_among_v_idx; // for each individual, which of their v's is above detection after self reported treatment
  array[N_ind, max(N_ind_v)] int ind_ad_during_putative_tx_among_v_idx; // for each individual, which of their v's is above detection during putative treatment
  array[N_ind, max(N_ind_v)] int ind_putative_tx_among_bd_idx; // for each individual, which of their BD v's is a putative treatment observation
  
  for (i in 1:N){
    ind_v_idx[ind_idx[i], tmp_ind1[ind_idx[i]]] = i;
    ind_v_rev_idx[ind_idx[i], i] = tmp_ind1[ind_idx[i]];
    if (v[i] <= lod[lod_idx[i]]){
      N_ind_bd[ind_idx[i]] += 1;
      ind_bd_among_v_idx[ind_idx[i], N_ind_bd[ind_idx[i]]] = tmp_ind1[ind_idx[i]];
      if ((tx_avail[i]==1)&&(tx[i] == 0)){
        N_ind_putative_tx[ind_idx[i]] += 1;
        ind_putative_tx_among_bd_idx[ind_idx[i], N_ind_putative_tx[ind_idx[i]]] = N_ind_bd[ind_idx[i]];
      }
      if (tx[i] == 0){
        N_ind_no_tx_bd_per_lod[ind_idx[i], lod_idx[i]] += 1;
        if (tx_avail[i] == 0){
          N_ind_pre_tx_bd_per_lod[ind_idx[i], lod_idx[i]] += 1;
        }
      }
      if (tx[i] == 1){
        N_ind_tx_bd_per_lod[ind_idx[i], lod_idx[i]] += 1;
      }
    }
    else if (v[i] > lod[lod_idx[i]]){
      N_ind_ad[ind_idx[i]] += 1;
      ind_ad_among_v_idx[ind_idx[i],N_ind_ad[ind_idx[i]]] = tmp_ind1[ind_idx[i]];
      if ((tx[i] == 0)&&(tx_avail[i]==0)){
        N_ind_no_tx_ad[ind_idx[i]] += 1;
        ind_no_tx_ad_among_v_idx[ind_idx[i], N_ind_no_tx_ad[ind_idx[i]]] = tmp_ind1[ind_idx[i]];
      }
      else if ((tx[i] == 0)&&(tx_avail[i]==1)){
        N_ind_ad_during_putative_tx[ind_idx[i]] += 1;
        ind_ad_during_putative_tx_among_v_idx[ind_idx[i], N_ind_ad_during_putative_tx[ind_idx[i]]] = tmp_ind1[ind_idx[i]];
      }
      else if (tx[i] == 1){
        N_ind_tx_ad[ind_idx[i]] += 1;
        ind_tx_ad_among_v_idx[ind_idx[i], N_ind_tx_ad[ind_idx[i]]] = tmp_ind1[ind_idx[i]];
      }
    }
    tmp_ind1[ind_idx[i]] += 1;
  }

  int max_N_ind_bd = max(N_ind_bd);
  int max_N_ind_putative_tx = max(N_ind_putative_tx);

  // 3. Which periods belong to which individual
  array[N_ind] int<lower=0, upper=1> ind_period_bool = rep_array(0, N_ind);
  array[N_ind] int N_ind_period = rep_array(0, N_ind);
  for (k in 1:P){
    ind_period_bool[ind_idx[period_donor_v_idx[k, 1]]] = 1;
    N_ind_period[ind_idx[period_donor_v_idx[k,1]]] += 1;
  }


  array[N_ind, max(N_ind_period)] int ind_period_idx;
  array[P,Q] int period_donor_v_ind_idx;
  tmp_ind1 = rep_array(1, N_ind);
  for (k in 1:P){
    ind_period_idx[ind_idx[period_donor_v_idx[k,1]], tmp_ind1[ind_idx[period_donor_v_idx[k,1]]]] = k;
    tmp_ind1[ind_idx[period_donor_v_idx[k,1]]] += 1;
     for (l in 1:q[k]){
      period_donor_v_ind_idx[k,l] = ind_v_rev_idx[ind_idx[period_donor_v_idx[k,l]], period_donor_v_idx[k,l]];
    }
  }



  // 4. When iterating over potential treatment motifs
  // need to pre-compute output array sizes
  array[N_ind, max(N_ind_putative_tx)+1, max(N_ind_bd), 3] int ind_putative_tx_output_sizes;
  array[max(N_ind_bd)+1] int tmp_N_putative_v;
  int tmp_iterate_size;
  for (j in 1:N_ind){
    // if this individual contributes to a period
    if (ind_period_bool[j] == 1){
      // iterate through potential unreported treatment initiation time points
      for (idx in 1:N_ind_putative_tx[j]){
        tmp_N_putative_v = rep_array(1, max(N_ind_bd)+1);
        // tabulate outcome size 
        for (jdx in 1:N_ind_bd[j]){
          for (kdx in 1:N_ind_bd[j]){
            // if the limit of detection is greater than v_supr_max and this is not the index that we are iterating at
            if ((lod[lod_idx[ind_v_idx[j, ind_bd_among_v_idx[j, kdx]]]] > v_supr_max)&&(kdx != ind_putative_tx_among_bd_idx[j,idx])){
              tmp_N_putative_v[kdx] = 2;
            }
          }
          ind_putative_tx_output_sizes[j, idx, jdx, 1] = 0;
          if (jdx < N_ind_bd[j]){
            ind_putative_tx_output_sizes[j, idx, jdx, 2] = prod(tmp_N_putative_v[jdx+1:N_ind_bd[j]]);
          }
          else{
            ind_putative_tx_output_sizes[j, idx, jdx, 2] = 1;
          }
          ind_putative_tx_output_sizes[j, idx, jdx, 3] = 
            tmp_N_putative_v[jdx] * ind_putative_tx_output_sizes[j, idx, jdx, 2];     
        }
      }
      // If there are no putative tx(take treatment status or observed) or if no treatment initiation at putative tx events
      for (jdx in 1:N_ind_bd[j]){
        tmp_iterate_size = 1;
        for (kdx in 1:N_ind_bd[j]){
          // if the limit of detection is greater than v_supr_max
          // by definition not the index that we are iterating at
          if (lod[lod_idx[ind_v_idx[j, ind_bd_among_v_idx[j, kdx]]]] > v_supr_max){
            tmp_N_putative_v[kdx] = 2;
          }
        }
        ind_putative_tx_output_sizes[j, N_ind_putative_tx[j]+1, jdx, 1] = 0;
        if (jdx < N_ind_bd[j]){
          ind_putative_tx_output_sizes[j, N_ind_putative_tx[j]+1, jdx, 2] = prod(tmp_N_putative_v[jdx+1:N_ind_bd[j]]);
        }
        else{
          ind_putative_tx_output_sizes[j, N_ind_putative_tx[j]+1, jdx, 2] = 1;
        }
        ind_putative_tx_output_sizes[j, N_ind_putative_tx[j]+1, jdx, 3] = 
          tmp_N_putative_v[jdx] * ind_putative_tx_output_sizes[j, N_ind_putative_tx[j]+1, jdx, 2];
      }
    }
  }

  int max_ind_putative_tx_output_sizes = max(ind_putative_tx_output_sizes[:,1,1,3]);


  // 5. pre-compute putative tx motifs 
  array[N_ind, max(N_ind_putative_tx)+1, max(N_ind_v)] int ind_putative_tx_motifs;
  for (j in 1:N_ind){
    for (idx in 1:N_ind_putative_tx[j]){
      // initialize at observed tx values
      ind_putative_tx_motifs[j,idx,:N_ind_v[j]] = tx[ind_v_idx[j,:N_ind_v[j]]];
      // set all observations at or past idx as tx = 1
      ind_putative_tx_motifs[j,idx, ind_bd_among_v_idx[j,ind_putative_tx_among_bd_idx[j,idx]]:N_ind_v[j]] = 
        rep_array(1, N_ind_v[j] - ind_bd_among_v_idx[j,ind_putative_tx_among_bd_idx[j,idx]] + 1);
    }
    // if unreported treatment is never initiated, set to observed values
    ind_putative_tx_motifs[j,(N_ind_putative_tx[j]+1),:N_ind_v[j]] = tx[ind_v_idx[j,:N_ind_v[j]]];
  }
  

  // 6. which individuals have at least 1 period with linkage data
  array[N_ind] int<lower=0, upper=1> ind_any_period_linkage_bool = rep_array(0, N_ind);
  for (i in 1:P){
    if ((period_linkage_bool[i] == 1)&&(period_y[i] == 1)){
      ind_any_period_linkage_bool[ind_idx[period_donor_v_idx[i,1]]] = 1;
    }
  }

  // 7. Sum total time across periods
  // Each period is spllit into "epochs" over which viral load is considered constant
  // But partner serostatus only measured at beginning and end of period
  vector[P] tot_period_t = rep_vector(0, P);
  for (i in 1:P){
    for (j in 1:q[i]){
       tot_period_t[i] += period_t[i,j];
    }
  }

  // 8. Limit of detection transformations
  array[N] real log10_v = log10(v);
  vector[L] log10_lod = log10(lod);
  real log10_v_supr_min = log10(v_supr_min);
  real log10_v_supr_max = log10(v_supr_max);
  // which limit of detections are > upper limit of suppression distribution
  // these are the only ones that have a non-zero probabilityof generating non-suppressed below-detection values
  int L_above_v_supr_max = 0;
  for (i in 1:L){
    if (lod[i] > v_supr_max){
      L_above_v_supr_max += 1;
    }
  }
  array[L_above_v_supr_max] int lod_above_v_supr_max_idx;
  array[L] int<lower=0, upper=1> lod_above_v_supr_max_bool = rep_array(0, L);
  tmp1 = 1;
  for (i in 1:L){
    if (lod[i] > v_supr_max){
      lod_above_v_supr_max_idx[tmp1] = i;
      tmp1 += 1;
      lod_above_v_supr_max_bool[i] = 1;
    }
  }


  // 9. Summarize linkage constraints
  real N_constrained_unlinked_plus_one = N_constrained - N_constrained_linked + 1;
  real N_constrained_linked_plus_one = N_constrained_linked + 1;


}



parameters {
  // viral load model
  real<lower=1> mu_0; // mean of individual mean pre-treatment log10 VLs
  real<lower=0> omega_mu; // individual random effects standard deviation for mean pre-treatment log10 VL
  vector[N_ind] eta_mu_i; // individual random effects for mean pre-treatment log10 VL
  real<lower=0> sigma_0; // mean of individual pre-treatment log10 VL standard deviation
  real<lower=0> omega_sigma; // individual random effects standard deviation for log10 VL standard deviation
  vector[N_ind] eta_sigma_i; // individual random effects for log10 VL standard deviation  
  real<lower=log10_v_supr_max> mu_un_tx; // mean log10 viral load of non-suppressed unreported treatment
  real<lower=0> sigma_un_tx; // variation of non-suppressed unreported treatment log10 viral loads
  real<lower=log10_v_supr_max> mu_tx; // mean log10 viral load of non-suppressed treatment-experienced
  real<lower=0> sigma_tx; // variation of non-suppressed treatment-experienced log10 viral loads
  real logit_fnr; // logit_false negative rate (only those who are pre-treatment are modeled as having false negatives)
  real logit_txr; // logit probability of unreported treatment initialization (only considered when population-level treatment availability)
  real logit_theta_un_tx; // mixing parameter between suppressed and non-suppressed viral loads for those on unreported treatment
  real logit_theta_tx; // mixing parameter between suppressed and non-suppressed viral loads for those previously on tx
  

  // transmission model parameters
  real<lower=est_param1_lower, upper=est_param1_upper> est_param1;
  real<lower=est_param2_lower, upper=est_param2_upper> est_param2;
  real<lower=est_param3_lower, upper=est_param3_upper> est_param3;
  sum_to_zero_vector[2] est_param1_coeffs;
  sum_to_zero_vector[2] est_param2_coeffs;
  sum_to_zero_vector[2] est_param3_coeffs;
  
  real<lower=0> beta_extra; // rate of extra-couple transmission
  real<lower=0> beta_tx; // VL-independent transmission rate post-treatment (only if trans_vl == 2 where we only consider pre-treatment viral loads in vl x transmission rate model)
  
  // imputed viral loads
  vector[N_donor_v_no_tx_bd] 
    donor_no_tx_bd_sampled_log10_v; // A. sampled log10 viral load associated with BD observations with no self-reported treatment attributed to false negatives
  // the below are all fit on the 0,1 scale and then scaled to the appropriate limits
  vector<lower=0, upper=1>[N_donor_v_no_tx_bd] 
    raw_donor_no_tx_bd_trunc_sampled_v; // B. raw sampled viral load associated with true BD observations with no treatment (reported or unreported), follow N(mu_i, sigma_i) right-truncated at LOD
  vector<lower=0, upper=1>[N_donor_v_no_tx_bd] 
    raw_donor_un_tx_bd_imputed_v;  // C. raw imputed viral load associated with true BD observations with unreported suppressive treatment, follow Unif(v_supr_min, v_supr_max)
  vector<lower=0, upper=1>[N_donor_v_no_tx_bd] 
    raw_donor_un_tx_bd_trunc_sampled_v;  // D. raw sampled viral load associated with true BD observations with unreported unsuppressive treatment, follow N(mu_un_tx, sigma_un_tx) right-truncated at LOD
  vector<lower=0, upper=1>[N_donor_v_tx_bd] 
    raw_donor_tx_bd_imputed_v;  // E. raw imputed viral load associated with true BD observations with reported suppressive treatment, follow Unif(v_supr_min, v_supr_max)
  vector<lower=0, upper=1>[N_donor_v_tx_bd] 
    raw_donor_tx_bd_trunc_sampled_v;  // F. raw sampled viral load associated with true BD observations with reported unsuppressive treatment, follow N(mu_tx, sigma_tx) right-truncated at LOD
 }


transformed parameters{
  // ----------------------------- //
  // SHARED TRANSFORMED PARAMETERS //
  // ----------------------------- //
  // MIXTURE MODEL MIXING PARAMETERS
  real fnr = inv_logit(logit_fnr);
  real log_prob_fn = log_inv_logit(logit_fnr); // log probability of false negative 
  real log_prob_not_fn = log1m_exp(log_prob_fn); // log probability of not having a false negative 
  
  real txr = inv_logit(logit_txr);
  real log_prob_tx_init = log_inv_logit(logit_txr); // log probability of initiating treatment 
  real log_prob_not_tx_init = log1m_exp(log_prob_tx_init); // log probability of not initiating threatment
  real log_prob_not_tx_init_fn = log_prob_not_tx_init + log_prob_fn; // log probability of not treatment initiation but false negative
  real log_prob_not_tx_init_not_fn = log_prob_not_tx_init + log_prob_not_fn; // log probability of not treatment initiatiation and not false negative

  real log_theta_un_tx = log_inv_logit(logit_theta_un_tx); // log probability of suppression given previous unreported treatment
  real log1m_theta_un_tx = log1m_exp(log_theta_un_tx); // log probability of non-suppression given previous unreported treatment

  real log_theta_tx = log_inv_logit(logit_theta_tx); // log probability of suppression given reported treatment
  real log1m_theta_tx = log1m_exp(log_theta_tx); // log probability of non-suppression given previous unreported treatment

  
  // INDIVIDUAL-LEVEL PRE-TREATMENT VIRAL LOAD DISTRIBUTION
  vector[N_ind] mu_i = mu_0 + omega_mu .* eta_mu_i; // individual-level log10 VL mean when pre-treatment
  vector[N_ind] sigma_i = sigma_0*exp(omega_sigma .* eta_sigma_i); // individual-level log10 VL standard deviation  when pre-treatment
  // Probability of pre-treatment below detections and probability that any given below-detection indicates unreported treatment
  // Depends on both individual-level parameters (mu_i and sigma_i) and assay LOD
  // For each individual with any BDs while not self reporting treatment, calculate probabilities for each unique assay LOD
  
  // PROBABILITIES CONDITIONAL ON BEING ON REPORTED TREATMENT
  // one row for each unique LOD
  // columns:
  // log density above log10_v_supr_max (shared across LOD)
  // log density between log10_v_supr_max and LOD
  // log density between LOD and infinity
  array[L,3] real log_prob_non_supr_given_tx =
    calc_trunc_norm_log_probs(mu_tx, sigma_tx, log10_v_supr_max, L, log10_lod, lod_above_v_supr_max_bool);  
  array[L,3] real log_prob_non_supr_given_un_tx =
    calc_trunc_norm_log_probs(mu_un_tx, sigma_un_tx, log10_v_supr_max, L, log10_lod, lod_above_v_supr_max_bool);  
  // For each LOD, we can also calculate the log probability of being below-detection conditional on being on reported treatment
  array[L] real log_prob_bd_given_tx; // log probability of being below-detection conditional on being on reported treatment
  array[L] real log_prob_bd_given_un_tx; // log probability of being below-detection conditional on being on unreported treatment
  array[L] real log_prob_non_supr_bd_given_tx; // log probability of being below detection but non suppressed (below v_supr_max and LOD) conditional on being on reported treatment
  array[L] real log_prob_non_supr_bd_given_un_tx; // log probability of being below detection but non suppressed (below v_supr_max and LOD) conditional on being on unreported treatment
  for (l in 1:L){
      // Can only be between v_supr_max and LOD is LOD > v_supr_max!
      if (lod_above_v_supr_max_bool[l] == 1){
        log_prob_non_supr_bd_given_tx[l] =
          log1m_theta_tx +
            log_prob_non_supr_given_tx[l,2];
        log_prob_bd_given_tx[l] =
          log_sum_exp([
            log_theta_tx, 
            log_prob_non_supr_bd_given_tx[l]]);
        log_prob_non_supr_bd_given_un_tx[l] =
          log1m_theta_un_tx +
            log_prob_non_supr_given_un_tx[l,2];
        log_prob_bd_given_un_tx[l] = 
          log_sum_exp([
            log_theta_un_tx, 
            log1m_theta_un_tx + 
              log_prob_non_supr_given_un_tx[l,2]]);
      }else if (lod_above_v_supr_max_bool[l] == 0){
        log_prob_bd_given_tx[l] = log_theta_tx;
        log_prob_bd_given_un_tx[l] = log_theta_un_tx;
      }
  }


  // ----------------------- //
  // TRANSMISSION RATE MODEL //
  // ----------------------- //
  // DEFINE TRANSFORMED PARAMETERS:
  //for (unused_idx in 1:1){ // fake loop so I can collapse this in sublime text
    // 1. PARAMETER TRANSFORMATIONS
    vector[2] use_param1 = est_param1 + est_param1_coeffs[:];
    vector[2] use_param2 = est_param2 + est_param2_coeffs[:];
    vector[2] use_param3 = est_param3 + est_param3_coeffs[:];

    if (trans_form == 1){
      use_param1 = inv_logit(use_param1);
      use_param2 = inv_logit(use_param2);
      use_param3 = exp(use_param3);
      if (allow_saturation == 0){
        use_param1 = rep_vector(1, 2);
      }
      if (c > 0){
        use_param3 = rep_vector(c, 2);
      }
    }
    if (trans_form == 2){
      use_param2 = exp(use_param2);
    }
  //}

  // 2. TRANSFORM IMPUTED VALUES
  //for (unused_idx in 1:1){ // fake loop so I can collapse this in sublime text
    // B. sampled no_tx truncated log10_v when no treatment (reported or unreported)
    // sampled no_tx truncated log10_v always has a lower limit of 0 copies/mL
    // estimated on the [0,1] scale and then scaled to [0,LOD]
    // assumed uniform between [0,LOD] on the copies/mL scale
    // then we take the log
    vector[N_donor_v_no_tx_bd] scaled_donor_no_tx_bd_trunc_sampled_v =
      raw_donor_no_tx_bd_trunc_sampled_v .* lod[lod_idx[donor_v_no_tx_bd_idx]];

    vector[N_donor_v_no_tx_bd] donor_no_tx_bd_trunc_sampled_log10_v = 
      log10(scaled_donor_no_tx_bd_trunc_sampled_v);
    
    // C. imputed un_tx log10_v when unreported suppressive treatment is uniform between v_supr_min and v_supr_max
    // imputed un_tx log10_v has lower limit of log10(v_supr_min) and upper limit of log10(v_supr_max)
    vector[N_donor_v_no_tx_bd]  donor_un_tx_bd_imputed_log10_v = 
      log10(
        v_supr_min + 
          raw_donor_un_tx_bd_imputed_v .* (v_supr_max - v_supr_min));
    
    // D. sampled un_tx truncated log10_v when unreported non-suppressive treatment
    // sampled un_tx truncated log10_v has lower limit of log10(v_supr_max) and upper limit of log10(lod)
    // first we scale it and then we log10 to 
    vector[N_donor_v_no_tx_bd] scaled_donor_un_tx_bd_trunc_sampled_v = 
      v_supr_max + 
          raw_donor_un_tx_bd_trunc_sampled_v .* (lod[lod_idx[donor_v_no_tx_bd_idx]] - v_supr_max);
    vector[N_donor_v_no_tx_bd] donor_un_tx_bd_trunc_sampled_log10_v = 
      log10(scaled_donor_un_tx_bd_trunc_sampled_v);
    // normalization constant
    // values are constrained to be between v_supr_max and lod
    // for, for each lod the total density is
    // log_diff_exp(
    //    normal(log10(lod)), mu_un_tx, sigma_un_tx) -
    //    normal(log10(v_supr_max)), mu_un_tx, sigma_un_tx))
    // We use the equivalent lognromal distribution as we want to 
    // put the prior directly on the scaled vector to avoid jacobian adjustment
    vector[L] scaled_donor_un_tx_bd_trunc_sampled_v_norm;
    for (l in lod_above_v_supr_max_idx){
      scaled_donor_un_tx_bd_trunc_sampled_v_norm[l] = 
        log_diff_exp(
          lognormal_lcdf(lod[l] | mu_un_tx*log(10), sigma_un_tx*log(10)),
          lognormal_lcdf(v_supr_max | mu_un_tx*log(10), sigma_un_tx*log(10)));
    }
    
    // E. imputed tx log10_v when reported suppressive treatment is uniform between v_supr_min and v_supr_max
    // imputed tx log10_v has lower limit of log10(v_supr_max) and upper limit of log10(v_supr_max)
    // first we scale it from [0,1] scale to [v_supr_min, v_supr_max] scale
    vector[N_donor_v_tx_bd] scaled_donor_tx_bd_imputed_v = v_supr_min + 
      raw_donor_tx_bd_imputed_v .* (v_supr_max - v_supr_min);
    vector[N_donor_v_tx_bd]  donor_tx_bd_imputed_log10_v = 
      log10(scaled_donor_tx_bd_imputed_v);
    
    // F. sampled tx truncated log10_v when unreported non-suppressive treatment
    // sampled tx truncated log10_v has lower limit of log10(v_supr_max) and upper limit of log10(lod)
    // first we scale it based on LOD
    vector[N_donor_v_tx_bd] scaled_donor_tx_bd_trunc_sampled_v = v_supr_max + 
      raw_donor_tx_bd_trunc_sampled_v .* (lod[lod_idx[donor_v_tx_bd_idx] ]- v_supr_max);
    // then we log it
    vector[N_donor_v_tx_bd] donor_tx_bd_trunc_sampled_log10_v = 
      log10(scaled_donor_tx_bd_trunc_sampled_v);
    // normalization constant
    // values are constrained to be between v_supr_max and lod
    // for, for each lod the total density is
    // log_diff_exp(
    //    normal(log10(lod)), mu_tx, sigma_tx) -
    //    normal(log10(v_supr_max)), mu_tx, sigma_tx))
    // We use the equivalent lognromal distribution as we want to 
    // put the prior directly on the scaled vector to avoid jacobian adjustment
    vector[L] scaled_donor_tx_bd_trunc_sampled_v_norm;
    for (l in lod_above_v_supr_max_idx){
      scaled_donor_tx_bd_trunc_sampled_v_norm[l] = 
        log_diff_exp(
          lognormal_lcdf(lod[l] | mu_tx*log(10), sigma_tx*log(10)),
          lognormal_lcdf(v_supr_max | mu_tx*log(10), sigma_tx*log(10)));
    }
  //}

  // ------------------------------- //
  // JOINT PER-INDIVIDUAL LIKELIHOOD //
  // ------------------------------- //
  // individual-level log likelihood
  vector[N_ind] ind_log_likelihood = rep_vector(0, N_ind);
  real cum_prob_intra_given_trans = 0;
  // re-use this for imputed priors below
  array[N_ind,L] real ind_log_prob_bd_given_no_tx_no_fn; // individual-level log-probability of true below-detection without treatment for each unique LOD
  array[N_ind,L] real ind_log_prob_no_fn_no_tx_bd; // individual-level log-probability of *not* being a false negative *and* being below detection given no treatment
  array[N_ind,L] real ind_log_prob_bd_given_no_tx; // individual-level log probability of below-detection given no treatment; 
  

  // define temporary objects to store various values in
  real tmp_period_log_prob_no_trans;
  array[max_N_ind_bd , 2] real putative_log10_v; // potential v among those that need to be imputed
  array[max_N_ind_bd , 2] real putative_log10_v_log_prob = rep_array(-1, max(N_ind_bd), 2); // probability for each of those potential v, conditional on treatment status, 1 = DO NOT USE
  array[max_N_ind_bd, 2] real tmp_putative_log10_v; // potential v among those that need to be imputed
  array[max_N_ind_bd , 2] real tmp_putative_log10_v_log_prob = rep_array(-1, max(N_ind_bd), 2); // probability for each of those potential v, conditional on previous treatment status
  array[max_N_ind_putative_tx + 1] real tmp_log_prob_motif; // stores log probability of each treatment motif  
  array[max_N_ind_putative_tx + 1] real tmp_log_prob_motif_x_conditional_lh; // stores log probability of each treatment motif + conditional log likelihood given that motif
  array[max_N_ind_putative_tx + 1] real tmp_log_prob_motif_x_cum_intra_given_trans; // stores log probability of each treatment motif + conditional expected number of intra-couple transmissions across those with linkage data
  array[3, max_ind_putative_tx_output_sizes] real tmp_motif_log_prob_pairwise_bd; // stores output of calc_ind_log_likelihood for each treatment motif

  
  // Need to iterate over all all individuals
  // All individuals fall into one of three categories
  // 1. No below-detection observations
  // 2. Below-detection observations with no putative TX observations
  // 3. Below-detection observations with putative TX observations
  // For each we need to account for the following set of observations
  // A. Probability of the observed treatment motif (must sum to 1)
  // B. Above-detection pre-treatment viral loads
  // C. Above-detection unreported-treatment viral loads
  // D. Above-detection treatment viral loads
  // E. Below-detection pre-treatment viral loads
  // F. Below-detection unreported-treatment viral loads
  // G. Below-detection treatment viral loads
  // H. Coupling periods
  for (j in 1:N_ind){
    // Category 1 individuals
    if (N_ind_bd[j] == 0){
      // If no below-detections observations for this individual
      // 1) Use treatment status as observed
      // 2) Viral load and period likelihood are independent
      // 3) Can calculate period likelihoods directly
      // Initiate individual log likelihood with 
      // probability of not initiating unreported treatment
      // as a function of treatment intiation rate
      // and number of viral load measurements during treatment availability w/o self-reported treatment
      // This is the log probability of being in this treatment motif
      // Category 1A likelihood
      ind_log_likelihood[j] += N_ind_ad_during_putative_tx[j] * log_prob_not_tx_init; 
      // No BD so no putative TX so we know treatment status with certainty
      // Loop over all viral loads for this individual and calculate their conditional log likelihoods
      // Category 1B,1D likelihood
      // Category 1C,1F does not contribute to likelihood
      // as no BD observations thus no probability of unreported treatment
      // Category 1E,G does not contribute to likelihood
      // as all above-detection by definition
      for (i in 1:N_ind_v[j]){
        if (tx[ind_v_idx[j,i]] == 0){
          ind_log_likelihood[j] += 
            log_prob_not_fn +
              normal_lpdf(log10_v[ind_v_idx[j, i]] | mu_i[j], sigma_i[j]);
        }
        else if (tx[ind_v_idx[j,i]] == 1){
          // Probability of being AD depends on theta_tx
          // also need to incorporate normalization constant since N(mu_tx, sigma_tx) left truncated at v_supr_max
          // Flag; pre-calcualte log1m_theta_tx - log_prob_non_supr_given_tx[1,1];
          ind_log_likelihood[j] += 
            log1m_theta_tx  + 
              normal_lpdf(log10_v[ind_v_idx[j, i]] | mu_tx, sigma_tx) - 
              log_prob_non_supr_given_tx[1,1];
        }
      }
      // Category 1H observations
      // Loop over all periods contributed by this individual and calculate conditional log likelihoods
      if (ind_period_bool[j] > 0){
        tmp_motif_log_prob_pairwise_bd[:,1] = 
          calc_ind_log_likelihood(
            trans_form,
            trans_vl,
            log10_v[ind_v_idx[j, :N_ind_v[j]]], // unique viral loads contributed by this individual
            tx[ind_v_idx[j,:N_ind_v[j]]], // treatment status for each viral load
            q[ind_period_idx[j,:N_ind_period[j]]], // number of epochs for each period in which this individual was the index partner
            period_t[ind_period_idx[j,:N_ind_period[j]],:], // time associated with each epoch contributed by this individual
            tot_period_t[ind_period_idx[j,:N_ind_period[j]]],
            period_donor_v_ind_idx[ind_period_idx[j,:N_ind_period[j]],:], // for each period for this individual, what are the time and viral load indices among the unqiue ones to this individual
            ind_any_period_linkage_bool[j],
            period_linkage_bool[ind_period_idx[j,:N_ind_period[j]]], // for each period for this individual, is there linkage data available
            ind_putative_tx_output_sizes[j,1,:N_ind_bd[j],:], // output array sizes
            ind_bd_among_v_idx[j,:N_ind_bd[j]], // indices of the viral loads that need to be imputed
            putative_log10_v[:N_ind_bd[j],:], // possible values for each that need to be imputed
            putative_log10_v_log_prob[:N_ind_bd[j],:], // probabilities of each of the possibles values, conditional on treatment status above
            [use_param1[ind_sex[j]], use_param2[ind_sex[j]], use_param3[ind_sex[j]], beta_extra, beta_tx]', // VL-dependent transmission parameters
            period_y[ind_period_idx[j,:N_ind_period[j]]], // outcomes for each period,
            0
            )[,1];
        ind_log_likelihood[j] += tmp_motif_log_prob_pairwise_bd[2,1];
        if (ind_any_period_linkage_bool[j] == 1){
          // each element contains prob(pairwise combination) x E(intra-couple transmissions given pairwise combination)
          // assumes sum(prob(pairwise combination)) = 1
          cum_prob_intra_given_trans += 
            exp(tmp_motif_log_prob_pairwise_bd[3,1] - tmp_motif_log_prob_pairwise_bd[2,1]);
        }
      }
    }

    // Category 2 and 3 individuals
    else if (N_ind_bd[j] > 0){
      // pre-calculate individual-level log probability of below detection with no treatment and no false negatives
      for (l in 1:L){
        if (N_ind_no_tx_bd_per_lod[j,l] > 0){
          ind_log_prob_bd_given_no_tx_no_fn[j,l] = normal_lcdf(log10_lod[l] | mu_i[j], sigma_i[j]);
          ind_log_prob_no_fn_no_tx_bd[j,l] = log_prob_not_fn + ind_log_prob_bd_given_no_tx_no_fn[j,l];
          ind_log_prob_bd_given_no_tx[j,l] = log_sum_exp([log_prob_fn, log_prob_not_fn + ind_log_prob_bd_given_no_tx_no_fn[j,l]]);
        }
      }
      // Collect potential latent BD values and their relative probabilities
      // for those individuals who contribute to periods
      // Taking treatment status as observed
      if (ind_period_bool[j] > 0){
        for (idx in 1:N_ind_bd[j]){
          // Observations when not on treatment
          if (tx[ind_v_idx[j, ind_bd_among_v_idx[j,idx]]] == 0){
            // 1. False Negative
            putative_log10_v_log_prob[idx,1] = 
              log_prob_fn;
            // 2. True Negative
            putative_log10_v_log_prob[idx,2] = 
              ind_log_prob_no_fn_no_tx_bd[j, lod_idx[ind_v_idx[j,ind_bd_among_v_idx[j,idx]]]];
            // Since we know this measurement is BD with certainty, need to normalize to 1
            putative_log10_v_log_prob[idx,1:2] = normalize_log_probs(2, putative_log10_v_log_prob[idx,1:2]);
            // if this specific viral load is used on a period
            if (period_v_bool[ind_v_idx[j, ind_bd_among_v_idx[j,idx]]] == 1){
              // for those viral loads in periods, need to add imputed vrial load data
              // Among those not on treatment: 
              // 1. False Negative
              putative_log10_v[idx, 1] = 
                donor_no_tx_bd_sampled_log10_v[donor_v_no_tx_bd_rev_idx[ind_v_idx[j, ind_bd_among_v_idx[j, idx]]]];
              // 2. True Negative
              putative_log10_v[idx, 2] = 
                donor_no_tx_bd_trunc_sampled_log10_v[donor_v_no_tx_bd_rev_idx[ind_v_idx[j, ind_bd_among_v_idx[j, idx]]]];
            }
          }
          // Observations when on treatment
          else if (tx[ind_v_idx[j, ind_bd_among_v_idx[j, idx]]] == 1){
            // Suppressed BD among those on treatment can either be
            // suppressed or non-suppressed bd (between v_supr_max and lod)
            // But only if LOD > v_supr_max
            // If LOD == v_supr_max then can only be suppressed
            // In which case, we add the probability of suppression to the 
            // Overall individual likelihood as it is shared between all potential treatment motifs
            if (lod_above_v_supr_max_bool[lod_idx[ind_v_idx[j,ind_bd_among_v_idx[j,idx]]]] == 1){
               // suppressed BD (less than v_supr_max)
               putative_log10_v_log_prob[idx, 1] = 
                 log_theta_tx;
                // non-suppressed BD (between v_supr_max and LOD)
                putative_log10_v_log_prob[idx, 2] = 
                  log_prob_non_supr_bd_given_tx[lod_idx[ind_v_idx[j, ind_bd_among_v_idx[j, idx]]]];
                // Since we know this measurement is BD with certainty, need to normalize to 1
                putative_log10_v_log_prob[idx,1:2] = normalize_log_probs(2, putative_log10_v_log_prob[idx,1:2]);
            }
            else if (lod_above_v_supr_max_bool[lod_idx[ind_v_idx[j,ind_bd_among_v_idx[j,idx]]]] == 0){
              putative_log10_v_log_prob[idx, 1] = 0; 
              putative_log10_v_log_prob[idx, 2] = 1; // do not use
            }
            // for those viral loads in periods, need to add imputed viral load data
            if (period_v_bool[ind_v_idx[j, ind_bd_among_v_idx[j, idx]]] == 1){
               // Among those on self-reported treatment
              // 1. Suppressed
              putative_log10_v[idx,1] =
                donor_tx_bd_imputed_log10_v[donor_v_tx_bd_rev_idx[ind_v_idx[j, ind_bd_among_v_idx[j,idx]]]];
              // in the case where lod_above_v_supr_max_bool == 0 this just won't get used
              // just avoiding another if statement
              putative_log10_v[idx,2] = 
                donor_tx_bd_trunc_sampled_log10_v[donor_v_tx_bd_rev_idx[ind_v_idx[j, ind_bd_among_v_idx[j,idx]]]];
            }
          }
        }
      }
      // Category 2 individuals
      // If no putative tx observations, then we use treatment status as observed 
      if (N_ind_putative_tx[j] == 0){
        // Category 2A likelihood
        // No putative treatment initiation, so we know treatment status with certainty
        // Category 2B, 2D likelihood
        // add likelihood of above detection viral loads
        // first, likelihood of not initiating treatment among AD values during treatment availability
        ind_log_likelihood[j] += N_ind_ad_during_putative_tx[j] * log_prob_not_tx_init;
        // then, likelihood of observations given treatment status
        for (idx in 1:N_ind_ad[j]){
          ind_log_likelihood[j] += 
            (tx[ind_v_idx[j, ind_ad_among_v_idx[j, idx]]] == 0) ?
            log_prob_not_fn + 
              normal_lpdf(log10_v[ind_v_idx[j, ind_ad_among_v_idx[j, idx]]] | mu_i[j], sigma_i[j]) :
            log1m_theta_tx + 
              normal_lpdf(log10_v[ind_v_idx[j, ind_ad_among_v_idx[j, idx]]] | mu_tx, sigma_tx) - 
              log_prob_non_supr_given_tx[1,1];
        }
        // Category 2E,2G observations
        for (l in 1:L){
          if (N_ind_no_tx_bd_per_lod[j,l] > 0){
            ind_log_likelihood[j] += 
              N_ind_no_tx_bd_per_lod[j,l] * 
                ind_log_prob_bd_given_no_tx[j,l];
          }
          if (N_ind_tx_bd_per_lod[j,l] > 0){
            ind_log_likelihood[j] += 
              N_ind_tx_bd_per_lod[j,l] * 
                log_prob_bd_given_tx[l];
          }
        }
        // Category 2H observations for those that do contribute to periods
        // If this individual *does* contribute to periods,
        // need to iterate over potential pairwise combinations
        // of below-detection observations
        // and calculate joint likelihood of that observation and period likelihood
        if (ind_period_bool[j] > 0){
          tmp_motif_log_prob_pairwise_bd[:,:ind_putative_tx_output_sizes[j,1,1,3]] = 
            calc_ind_log_likelihood(
              trans_form,
              trans_vl,
              log10_v[ind_v_idx[j, :N_ind_v[j]]], // unique viral loads contributed by this individual
              tx[ind_v_idx[j,:N_ind_v[j]]], // treatment status for each viral load
              q[ind_period_idx[j,:N_ind_period[j]]], // number of epochs for each period in which this individual was the index partner
              period_t[ind_period_idx[j,:N_ind_period[j]],:], // time associated with each epoch contributed by this individual
              tot_period_t[ind_period_idx[j,:N_ind_period[j]]],
              period_donor_v_ind_idx[ind_period_idx[j,:N_ind_period[j]],:], // for each period for this individual, what are the time and viral load indices among the unqiue ones to this individual
              ind_any_period_linkage_bool[j],
              period_linkage_bool[ind_period_idx[j,:N_ind_period[j]]], // for each period for this individual, is there linkage data available
              ind_putative_tx_output_sizes[j,1,:N_ind_bd[j],:], // output array sizes
              ind_bd_among_v_idx[j,:N_ind_bd[j]], // indices of the viral loads that need to be imputed
              putative_log10_v[:N_ind_bd[j],:], // possible values for each that need to be imputed
              putative_log10_v_log_prob[:N_ind_bd[j],:], // probabilities of each of the possibles values, conditional on treatment status above
              [use_param1[ind_sex[j]], use_param2[ind_sex[j]], use_param3[ind_sex[j]], beta_extra, beta_tx]', // VL-dependent transmission parameters
              period_y[ind_period_idx[j,:N_ind_period[j]]], // outcomes for each period,
              0
              );
          ind_log_likelihood[j] += 
            log_sum_exp(tmp_motif_log_prob_pairwise_bd[2,:ind_putative_tx_output_sizes[j,1,1,3]]);
          if (ind_any_period_linkage_bool[j] == 1){
            // each element contains prob(pairwise combination) x E(intra-couple transmissions given pairwise combination)
            // assumes sum(prob(pairwise combination)) = 1
            cum_prob_intra_given_trans += exp(
              log_sum_exp(tmp_motif_log_prob_pairwise_bd[3,:ind_putative_tx_output_sizes[j,1,1,3]]) -
              log_sum_exp(tmp_motif_log_prob_pairwise_bd[2,:ind_putative_tx_output_sizes[j,1,1,3]]));
          }
        }
      }
      // Category 3 individuals
      // If there is at least one putative tx observation, then we need to iterate over possible treatment motifs
      else if (N_ind_putative_tx[j] > 0){
        // Category 3B,3D likelihood
        // Above detection viral loads not during putative treatment are shared across all treatment motifs,
        // thus add to individual likelihood directly
        ind_log_likelihood[j] += 
          log_prob_not_fn * N_ind_no_tx_ad[j] + 
          normal_lpdf(log10_v[ind_v_idx[j, ind_no_tx_ad_among_v_idx[j,:N_ind_no_tx_ad[j]]]] | mu_i[j], sigma_i[j]);
        ind_log_likelihood[j] += 
          (log1m_theta_tx - log_prob_non_supr_given_tx[1,1]) * N_ind_tx_ad[j] + 
          normal_lpdf(log10_v[ind_v_idx[j, ind_tx_ad_among_v_idx[j, :N_ind_tx_ad[j]]]] | mu_tx, sigma_tx);
        // Category 3E,3G likelihood
        // below detection viral loads not during putative treatment are share dacross all treatment motifs,
        // thus add to individual directly
        for (l in 1:L){
          if (N_ind_pre_tx_bd_per_lod[j,l] > 0){
            ind_log_likelihood[j] += 
              N_ind_pre_tx_bd_per_lod[j,l] * 
                ind_log_prob_bd_given_no_tx[j,l];
          }
          if (N_ind_tx_bd_per_lod[j,l] > 0){
            ind_log_likelihood[j] += 
              N_ind_tx_bd_per_lod[j,l] * 
                log_prob_bd_given_tx[l];
          }
        }

        // probability of being in each motif x likelihood of each motif (excludes components added above)
        tmp_log_prob_motif = rep_array(0, max_N_ind_putative_tx+1);
        tmp_log_prob_motif_x_conditional_lh = rep_array(0, max_N_ind_putative_tx + 1);
        tmp_log_prob_motif_x_cum_intra_given_trans = rep_array(0, max_N_ind_putative_tx+1);
        // iterate over potential unreported treatment start points
        for (idx in 1:(N_ind_putative_tx[j]+1)){
          // Category 3A parial likelihood (probability of not initiating treatment at earlier BDs)
          // idx = observation at which unreported treatment was initiation
          // we assume V < v_supr_max at the first treatment initiation round
          // therefore, we only iterate over motifs that are non-zero likelihood
          // meaning those where treatment was initiated at a BD value
          // probability of not initiating treatment at prior putative TX BDs
          // We have n_ind_putative_tx[j] - idx prior putative TX BDs
          tmp_log_prob_motif[idx] += 
            log_prob_not_tx_init * (idx-1) + 
            ((idx <= N_ind_putative_tx[j]) ?
            log_prob_tx_init : 
            0);
          // Category 3A likelihood for before initiation, above detection observations and 3C likelihood
          // Conditional on treatment status, above detection viral loads
          // are independent of pairwise combinations of below-detection viral loads
          // So add to likelihood for this treatment motif here
          for (i in ind_ad_during_putative_tx_among_v_idx[j, :N_ind_ad_during_putative_tx[j]]){
            // if unreported treatment is never initiated,
            // then all viral load arises from pre-treatment distribution
            // accounting for probability of not initiating treatment at AD above
            if (idx == (N_ind_putative_tx[j] + 1)){
              tmp_log_prob_motif[idx] += log_prob_not_tx_init;
              tmp_log_prob_motif_x_conditional_lh[idx] += 
                log_prob_not_fn + 
                  normal_lpdf(log10_v[ind_v_idx[j, i]] | mu_i[j],sigma_i[j]);

            }
            // if i is after treatment availability yet before unreported treatment initiation
            // then viral load arises from pre-treatment distribution
            // accounting for probability of not initiating treatment at AD above
            else if (i < ind_bd_among_v_idx[j, ind_putative_tx_among_bd_idx[j, idx]]){
              tmp_log_prob_motif[idx] += log_prob_not_tx_init;
              tmp_log_prob_motif_x_conditional_lh[idx] += 
                log_prob_not_fn + 
                  normal_lpdf(log10_v[ind_v_idx[j, i]] | mu_i[j],sigma_i[j]);
            }
            // if i is after unreported treatment initiation
            // then viral load arises from unreported treatment distribution
            else if (i > ind_bd_among_v_idx[j, ind_putative_tx_among_bd_idx[j, idx]]){
              tmp_log_prob_motif_x_conditional_lh[idx] += 
              log1m_theta_un_tx + 
                normal_lpdf(log10_v[ind_v_idx[j, i]] | mu_un_tx, sigma_un_tx) -
                log_prob_non_supr_given_un_tx[1,1];
            }
          }
          // Category 3F likelihood
          // we have idx-1 putative_tx_observations without treatment initiation
          // already accounted for probability of not intiating treatment above
          // need to account for probability of false negative
          tmp_log_prob_motif_x_conditional_lh[idx] +=
            sum(ind_log_prob_bd_given_no_tx[j,
              lod_idx[
                ind_v_idx[j,
                  ind_bd_among_v_idx[j,
                    ind_putative_tx_among_bd_idx[j,:(idx-1)]]]]]);
          // if unreported treatment is initiated
          // need to account for probability of observing below-detection given unreported treatment
          if (idx < N_ind_putative_tx[j]){
            // we have N_ind_putative_tx - idx below-detection observations during unreported treatment
            tmp_log_prob_motif_x_conditional_lh[idx] +=
              sum(log_prob_bd_given_un_tx[
                lod_idx[
                  ind_v_idx[j,
                    ind_bd_among_v_idx[j,
                      ind_putative_tx_among_bd_idx[j,(idx+1):N_ind_putative_tx[j]]]]]]);
          }
          // Category H likelihood for those who do contribute to periods
          // add probability of being in this motif
          tmp_log_prob_motif_x_conditional_lh[idx] += 
            tmp_log_prob_motif[idx];
          if (ind_period_bool[j] == 1){
            // collect temporary viral load arrays for this treatment motif
            // initiate at those viral load ararys conditional on reported treatment status
            tmp_putative_log10_v[:] = putative_log10_v[:];
            tmp_putative_log10_v_log_prob[:] = putative_log10_v_log_prob[:];
            // iterate over all BD observations between 
            // treatment initiation timepoint and  
            // end of putative treatment observations
            // and update putative v and putative v log prob
            for (jdx in idx:N_ind_putative_tx[j]){
              if (jdx == idx){
                // if treatment initiation at idx, 
                // then viral load at idx can only take on a single value
                // which must be < v_supr_max
                // already added this to base probability above
                tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],1] = 0;
                tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],2] = 1; // do not use
              }else{
                // if lod > v_supr_max then unreported BD treatment viral loads can either be suppressed or bd suppressed
                if (lod_above_v_supr_max_bool[lod_idx[ind_v_idx[j, ind_bd_among_v_idx[j,ind_putative_tx_among_bd_idx[j,jdx]]]]] == 1){
                  tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],1] =
                    log_theta_un_tx;
                  tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],2] =
                    log_prob_non_supr_bd_given_un_tx[lod_idx[ind_v_idx[j, ind_bd_among_v_idx[j,ind_putative_tx_among_bd_idx[j,jdx]]]]];
                // Since we know this measurement is BD with certainty, 
                // normalize to 1
                tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],1:2] = 
                  normalize_log_probs(2, tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],1:2]);
                }             
                else{
                  // if lod == v_supr_max, then shared between all pairwise combination of below-detection latent states
                  // so add this to conditional likelihood outside of calc_ind_log_likelihood loop
                  tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],1] = 0;
                  tmp_putative_log10_v_log_prob[ind_putative_tx_among_bd_idx[j,jdx],2] = 1; // do not use
                }
              }
              // if this viral load is used in any periods, then need to update potential values
              // for those observations that occur after unreported treatment
              if (period_v_bool[ind_v_idx[j,ind_bd_among_v_idx[j,ind_putative_tx_among_bd_idx[j,jdx]]]] == 1){
                tmp_putative_log10_v[ind_putative_tx_among_bd_idx[j,jdx],1] =
                  donor_un_tx_bd_imputed_log10_v[
                    donor_v_no_tx_bd_rev_idx[
                      ind_v_idx[j,
                        ind_bd_among_v_idx[j,
                          ind_putative_tx_among_bd_idx[j, jdx]]]]];
                tmp_putative_log10_v[ind_putative_tx_among_bd_idx[j,jdx],2] =
                  donor_un_tx_bd_trunc_sampled_log10_v[
                    donor_v_no_tx_bd_rev_idx[
                      ind_v_idx[j,
                        ind_bd_among_v_idx[j,
                          ind_putative_tx_among_bd_idx[j, jdx]]]]];
              }
            }
            // Overall log probability of this motif is log_sum_exp of conditional pairwise combination log probabilities
            tmp_motif_log_prob_pairwise_bd[:,:ind_putative_tx_output_sizes[j,idx,1,3]] = 
              calc_ind_log_likelihood(
                  trans_form,
                  trans_vl,
                  log10_v[ind_v_idx[j, :N_ind_v[j]]], // unique viral loads contributed by this individual
                  ind_putative_tx_motifs[j,idx,:N_ind_v[j]], // tx status based on this motif
                  q[ind_period_idx[j,:N_ind_period[j]]], // number of epochs for each period in which this individual was the index partner
                  period_t[ind_period_idx[j,:N_ind_period[j]],:], // time associated with each epoch contributed by this individual
                  tot_period_t[ind_period_idx[j,:N_ind_period[j]]],
                  period_donor_v_ind_idx[ind_period_idx[j,:N_ind_period[j]],:], // for each period for this individual, what are the time and viral load indices among the unqiue ones to this individual
                  ind_any_period_linkage_bool[j],
                  period_linkage_bool[ind_period_idx[j,:N_ind_period[j]]], // for each period for this individual, whether there is linkage data
                  ind_putative_tx_output_sizes[j,idx,:N_ind_bd[j],:],
                  ind_bd_among_v_idx[j,:N_ind_bd[j]], // indices of the viral loads that need to be imputed
                  tmp_putative_log10_v[:N_ind_bd[j],:], // possible values for each that need to be imputed
                  tmp_putative_log10_v_log_prob[:N_ind_bd[j],:], // normalized probabilities of each of the possibles values, conditional on treatment status above
                  [use_param1[ind_sex[j]], use_param2[ind_sex[j]], use_param3[ind_sex[j]], beta_extra, beta_tx]', // VL-dependent transmission parameters
                  period_y[ind_period_idx[j,:N_ind_period[j]]], // outcomes for each period,
                  0 // base log probability (0 as we've pulled out all shared probabilities already)
                  );
            tmp_log_prob_motif_x_conditional_lh[idx] += 
              log_sum_exp(tmp_motif_log_prob_pairwise_bd[2,:ind_putative_tx_output_sizes[j,idx,1,3]]);
            if (ind_any_period_linkage_bool[j] == 1){
              tmp_log_prob_motif_x_cum_intra_given_trans[idx] +=
                tmp_log_prob_motif_x_conditional_lh[idx] +
                  log_sum_exp(tmp_motif_log_prob_pairwise_bd[3,:ind_putative_tx_output_sizes[j,idx,1,3]]) - 
                  log_sum_exp(tmp_motif_log_prob_pairwise_bd[2,:ind_putative_tx_output_sizes[j,idx,1,3]]);
            }
          }
        }
        // sum across all of the potential mutually-exclusive treatment motifs
        ind_log_likelihood[j] += log_sum_exp(tmp_log_prob_motif_x_conditional_lh[:(N_ind_putative_tx[j]+1)]);
        if (ind_any_period_linkage_bool[j] == 1){
          // need to normalize by cumulative probability of all motifs since 
          // their relative probabilities do not sum to 1
          // because we skip some motifs with P(v|motif) = 0
          // due to assumption that VL is suppressed at first unreported treatment
          cum_prob_intra_given_trans += 
            exp(
              log_sum_exp(tmp_log_prob_motif_x_cum_intra_given_trans[:(N_ind_putative_tx[j]+1)]) -
                log_sum_exp(tmp_log_prob_motif_x_conditional_lh[:(N_ind_putative_tx[j]+1)]));
        }
      }
    }
  }
}



model {  
  // ------ // 
  // PRIORS //
  // ------ //
  mu_0 ~ normal(4,2); // population mean viral load
  omega_mu ~ normal(0, 1); // mean viral load random effects std. dev
  eta_mu_i ~ normal(0, 1); // mean viral load random effects. non-centered parameterization so must be standard-normal
  sigma_0 ~ normal(0,1); // population mean intra-individual variability
  omega_sigma ~ normal(0,1); // mean intra-individual variability random effects std. dev
  eta_sigma_i ~ normal(0,1); // viral load variability random effects. non-centered parameterization so must be standard-normal
  mu_un_tx ~ normal(4,2); // mean log10 viral load of non-suppressed unreported treatment
  sigma_un_tx ~ normal(0,1); // variation of non-suppressed unreported treatment
  mu_tx ~ normal(4,2); // mean log10 viral load of non-suppressed treatment-experienced
  sigma_tx ~ normal(0,1); // variation of non-suppressed treatment-experienced
  logit_theta_un_tx ~ normal(0,1); // mixing parameter between suppressed and non-suppressed among unreported treatment
  logit_theta_tx ~ normal(0,1); // mixing parameter between suppressed and non-suppressed among treatment-experienced
  
  logit_fnr ~ normal(0,1); // false negative rate
  logit_txr ~ normal(0,1); // logit probability of unreported treatment initialization 
  
  // ----------------------- //
  // TRANSMISSION RATE MODEL //
  // ----------------------- //
  if (trans_form == 1){
    est_param1 ~ normal(0,5);
    est_param2 ~ normal(0,5);
    est_param3 ~ normal(0,1);
  }else if (trans_form == 2){
    est_param1 ~ normal(0, 0.5);
    est_param2 ~ lognormal(0,1);
    est_param3 ~ normal(4,2);
  }else if (trans_form == 3){
    est_param1 ~ normal(0,5);
    est_param2 ~ normal(0,5);
    est_param3 ~ normal(0,1);
  }

  est_param1_coeffs ~ normal(0,1);
  est_param2_coeffs ~ normal(0,1);
  est_param3_coeffs ~ normal(0,1);
  

  beta_tx ~ normal(0, 0.01);
  if (constrain_prob_intra_given_transmission == 1){
    // Wiki: expected value of the posterior distribution over p, namely Beta(s+1, n−s+1)
    (cum_prob_intra_given_trans/N_constrained) ~ beta(N_constrained_linked_plus_one, N_constrained_unlinked_plus_one);
  }else{
    beta_extra ~ normal(0, 0.01);
  }

  // prior for imputed BD values
  // A. sampled no_tx log10_v follows N(mu_i, sigma_i)
  donor_no_tx_bd_sampled_log10_v ~ 
    normal(
      mu_i[ind_idx[donor_v_no_tx_bd_idx]],
      sigma_i[ind_idx[donor_v_no_tx_bd_idx]]);

  // B. sampled no_tx truncated log10_v follows N(mu_i, sigma_i) right-truncated at LOD
  // truncation handled in transformation of raw values
  // let y = donor_no_tx_bd_trunc_sampled_log10_v
  // let x = raw_donor_no_tx_bd_trunc_sampled_v
  // let a = LOD
  // raw_donor_no_tx_bd_trunc_sampled_v*LOD = scaled_donor_no_tx_bd_trunc_sampled_v
  // y ~ Normal(mu_i, sigma_i) [this is the prior we want, but trying to avoid dealing with jacobian adjustment]
  // y = log10(a*x)
  // a*x ~ Log10normal(mu_i, sigma_i)
  // a*x ~ Lognormal(mu_i*log(10), sigma_i*log(10))
  scaled_donor_no_tx_bd_trunc_sampled_v ~ 
    lognormal(
      mu_i[ind_idx[donor_v_no_tx_bd_idx]]*log(10),
      sigma_i[ind_idx[donor_v_no_tx_bd_idx]]*log(10));
  // normalization constants because these values are truncated at LOD
  // thus, total log probability between 0 and LOD is
  // Normal_lcdf(lod | mu_i, sigma_i)
  // which is stored in ind_log_prob_bd_given_no_tx_no_fn
  for (idx in donor_v_no_tx_bd_idx){
    target += -1 * ind_log_prob_bd_given_no_tx_no_fn[ind_idx[idx], lod_idx[idx]];
  }

  // C. imputed un_tx log10_v follows Unif(v_supr_min, v_supr_max)
  // raw values are transformed to be defined on 0,1
  raw_donor_un_tx_bd_imputed_v ~ uniform(0, 1);

  // D. sampled un_tx log10_v follows N(mu_untx, sigma_untx) left-truncated at v_supr_max and right-truncated at LOD
  // truncated handled in transformation of raw values
  // log10 of the scaled values are normally distributed
  // thus, scaled values are lognormally distributed with log(10) factor on mean and sigma
  scaled_donor_un_tx_bd_trunc_sampled_v  ~ 
    lognormal(
      mu_un_tx*log(10),
      sigma_un_tx*log(10));
  // normalization constants because these values are truncated
  // between v_supr_max and  lod
  // thus, total log probability between v_supr_max and lod is 
  // log_diff_exp(normal_lcdf(lod | mu_un_tx, sigma_un_tx), normal_lcdf(v_supr_max | mu_un_tx, sigma_un_tx))
  // which is stored in scaled_donor_un_tx_bd_trunc_sampled_v_norm
  // calculate one for each LOD since only depends on LOD and not any individual-level parameters
  target += -1 * scaled_donor_un_tx_bd_trunc_sampled_v_norm[lod_idx[donor_v_no_tx_bd_idx]];


  // E. imputed tx log10_v follows Unif(v_supr_min, v_supr_max)
  // raw values are transformed to be defined on 0,1
  raw_donor_tx_bd_imputed_v ~ uniform(0, 1);

  // F. sampled tx log10_v follows N(mu_tx, sigma_tx) left-truncated at v_supr_max and right-truncated at LOD
  // truncated handled in transformation of raw values
  // log10 of the scales values are normally distributed
  // thus, scaled values are lognormally distributed wiht log(10) factor on mean and sigma
  scaled_donor_tx_bd_trunc_sampled_v  ~ 
   lognormal(
      mu_tx*log(10),
      sigma_tx*log(10));
  // normalization constants because these values are truncated
  // between v_supr_max and  lod
  // thus, total log probability between v_supr_max and lod is 
  // log_diff_exp(normal_lcdf(lod | mu_tx, sigma_tx), normal_lcdf(v_supr_max | mu_tx, sigma_tx))
  // which is stored in scaled_donor_tx_bd_trunc_sampled_v_norm
  // calculate one for each LOD since only depends on LOD and not any individual-level parameters
  target += -1 * scaled_donor_tx_bd_trunc_sampled_v_norm[lod_idx[donor_v_tx_bd_idx]];


  // LIKELIHOOD
  if (sample_from_posterior == 1){
    target += ind_log_likelihood;
  }
}


generated quantities {
  real theta_un_tx = inv_logit(logit_theta_un_tx);
  real theta_tx = inv_logit(logit_theta_tx);


  real mean_use_param1 = 0;
  real mean_use_param2 = 0;
  real mean_use_param3 = 0;

  real sex1_use_param1 = use_param1[1];
  real sex2_use_param1 = use_param1[2];
  real sex1_use_param2 = use_param2[1];
  real sex2_use_param2 = use_param2[2];
  real sex1_use_param3 = use_param3[1];
  real sex2_use_param3 = use_param3[2];

  mean_use_param1 = sum(use_param1[ind_sex[ind_idx[period_donor_v_idx[:,1]]]]) / P;
  mean_use_param2 = sum(use_param2[ind_sex[ind_idx[period_donor_v_idx[:,1]]]]) / P;
  mean_use_param3 = sum(use_param3[ind_sex[ind_idx[period_donor_v_idx[:,1]]]]) / P;


}



