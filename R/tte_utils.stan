// samples a random time according to a piece-wise constant hazard
// function defined by lambda vector representing the rate of events
// over time-intervals of lengths delta. Time starts at 0 such that
// the first interval is in 0 - delta[1]. If the option right_censor
// is not equal to 0, then the function will return Infinity if the
// sampled event time is beyond sum(delta). If right_censor is 0, then
// the last lambda is used to extrapolate to infinity.
// [[Rcpp::export]]
real rpexp_rng(vector lambda, vector delta, int right_censor) {
  int N = rows(lambda);
  real uc = uniform_rng(0.0, 1.0); // sampling by convention uc = 1-u
  real uH = -1*log(uc);
  int active_interval = 1;
  real Hc = 0.0;
  real Hn = lambda[1] * delta[1];
  if(rows(delta) != N) {
    reject("Vector of lambda must match in length to the vector of delta time lengths.");
  }
  while(Hn < uH && active_interval != N) {
    active_interval += 1;
    Hc = Hn;
    Hn += lambda[active_interval] * delta[active_interval];
  }
  if(Hn < uH) {
    if(active_interval != N) reject("Consumed all hazard, but have not passed over all time-intervals? Inconsistent state.");
    if (right_censor != 0) {
      // in case we did not manage to move sufficiently forward in time
      // such that the cumulative hazard sampled is still larger than
      // what the pieces have specified, then we return Infinity in case
      // we right censor.
      return positive_infinity();
    } else {
      // in case we have Hn < uH and we do not right censor, then we have
      // passed over all time-intervals defined and we now assume that the
      // rate is constant for the remainder
      return sum(delta) + (uH - Hn) / lambda[N];
    }
  }
  // we have Hc < uH < Hn
  return sum(delta[1:(active_interval-1)]) + (uH - Hc) / lambda[active_interval];
}


// same as above, but with a constant delta t ("delta pieces")
// [[Rcpp::export]]
real rdpexp_rng(vector lambda, real delta, int right_censor) {
  int N = rows(lambda);
  real uc = uniform_rng(0.0, 1.0); // sampling by convention uc = 1-u
  real uH = -1*log(uc);
  int active_interval = 1;
  real Hc = 0.0;
  real Hn = lambda[1] * delta;
  while(Hn < uH && active_interval != N) {
    active_interval += 1;
    Hc = Hn;
    Hn += lambda[active_interval] * delta;
  }
  if(Hn < uH) {
    if(active_interval != N) reject("Consumed all hazard, but have not passed over all time-intervals? Inconsistent state.");
    if (right_censor != 0) {
      // in case we did not manage to move sufficiently forward in time
      // such that the cumulative hazard sampled is still larger than
      // what the pieces have specified, then we return Infinity in case
      // we right censor.
      return positive_infinity();
    } else {
      // in case we have Hn < uH and we do not right censor, then we have
      // passed over all time-intervals defined and we now assume that the
      // rate is constant for the remainder
      return N * delta + (uH - Hn) / lambda[N];
    }
  }
  // we have Hc < uH < Hn
  return (active_interval-1) * delta + (uH - Hc) / lambda[active_interval];
}


// rpexp with a grouping strucuture defined by the index which
// codes how many consecutive entries correspond to one unit for which
// a random number is to be drawn
// [[Rcpp::export]]
vector rdpexp_grouped_rng(vector lambda, vector delta, int right_censor, array[] int idx) {
  int N = rows(lambda);
  int J = size(idx);
  int kc = 1;
  vector[J] event_time;
  if(size(idx) != rows(delta)) {
    reject("Length of delta vector must correspond to length of index vector.");
  }
  if(N != sum(idx)) {
    reject("Total items addressed by index vector must be equal to size of lambda vector.");
  }
  for(j in 1:J) {
    int kn = kc + idx[j] - 1;
    event_time[j] = rdpexp_rng(lambda[kc:kn], delta[j], right_censor);
    kc = kn + 1;
  }
  return event_time;
}
