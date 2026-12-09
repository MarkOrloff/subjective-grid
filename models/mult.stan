// Objective value (expected value) model, hierarchical over participants.
// U = P * A; P(choose option 1) = logistic(beta * (U1 - U2)).
// Per participant: beta = it (0-50), a scaled Phi_approx of mu + sigma * raw (non-centred parameterisation).
// log_lik is each participant's summed log likelihood, used for the iBIC.
data {
  int<lower=1> numObservation;
  int<lower=1> numSubject;
  array[numSubject] int<lower=1> trialNum; // trials per participant, data in participant order
  array[numObservation] int<lower=0,upper=1> leftChoice; // 1 = chose option 1
  array[numObservation] real<lower=0> P1; // probability of option 1 (0.1-1)
  array[numObservation] real<lower=0> M1; // amount of option 1 ($1-10)
  array[numObservation] real<lower=0> P2;
  array[numObservation] real<lower=0> M2;
}

parameters {
  vector[1] mu;
  vector<lower=0>[1] sigma;
  vector[numSubject] it_raw;
}

transformed parameters {
  vector<lower=0>[numSubject] it;
  
  it = 50 * Phi_approx(mu[1] + sigma[1] * it_raw);
}

model {
  int trialCount;
  
  mu ~ normal(0,10);
  sigma ~ cauchy(0,2.5);
  
  it_raw ~ normal(0,1);

  trialCount = 1;
  for (sub in 1:numSubject) {
    for (trial in trialCount:(trialCount+trialNum[sub]-1)) {
      real leftU;
      real rightU;
      
      leftU = P1[trial] * M1[trial];
      rightU = P2[trial] * M2[trial];
      
      leftChoice[trial] ~ bernoulli_logit(it[sub] * (leftU - rightU));
    }
    trialCount = trialCount + trialNum[sub];
  }
}

generated quantities {
  array[numSubject] real log_lik;
  int trialCount;

  trialCount = 1;
  for (sub in 1:numSubject) {
    log_lik[sub] = 0;
    for (trial in trialCount:(trialCount+trialNum[sub]-1)) {
      real leftU;
      real rightU;
      
      leftU = P1[trial] * M1[trial];
      rightU = P2[trial] * M2[trial];
      
        log_lik[sub] = log_lik[sub] + bernoulli_logit_lpmf(leftChoice[trial] | it[sub] * (leftU - rightU));
    }
    trialCount = trialCount + trialNum[sub];
  }

}
