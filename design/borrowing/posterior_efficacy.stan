data {
  int<lower=1> J;
  vector<lower=0>[J-1] h;
  array[J] int<lower=0> x1;
  array[J] int<lower=0> x2;
  array[J] int<lower=0> x3;
  array[J] int<lower=0> x4;
  real mu;
  real<lower=0> sigma;
  real<lower=0> tau;
}
parameters {
  real theta_first;
  vector[J-1] z;
  vector<lower=0>[J-1] v;
  real eta;
}
transformed parameters {
  vector[J] theta;
  theta[1] = theta_first;
  if (J > 1) {
    for (j in 2:J)
      theta[j] = theta[j-1] + sqrt(h[j-1] * v[j-1]) * z[j-1];
  }
}
model {
  theta_first ~ normal(mu, sigma);
  z ~ std_normal();
  v ~ cauchy(0, tau);
  eta ~ std_normal();
  for (j in 1:J) {
    x1[j] ~ binomial_logit(x1[j] + x3[j], theta[j] + eta);
    x2[j] ~ binomial_logit(x2[j] + x4[j], theta[j]);
  }
}
