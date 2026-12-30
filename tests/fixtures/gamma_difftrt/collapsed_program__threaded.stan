functions {
  // Columns are an isometry onto the zero-sum subspace; no variance inflation.
  matrix zero_sum(matrix H) {
    int N = rows(H) + 1;
    int K = cols(H);
    matrix[N,K] out = rep_matrix(0,N,K);
    row_vector[K] sums = rep_row_vector(0,K);
    for (j in 1:K) sums[j] = sum(H[,j]);
    if (N > 1) for (i in 1:(N-1)) out[i] = H[i] - sums/(N+sqrt(N));
    out[N] = -sums/sqrt(N);
    return out;
  }
  // Fixed shape-9 anchor: 11 times the diagonal count information in
  // the exact zero_sum isometry. Counts of the final level enter once.
  matrix facet_information(array[] int index, vector event1, vector event2, int N) {
    matrix[N,2] counts = rep_matrix(0,N,2);
    matrix[N-1,2] information = rep_matrix(0,N-1,2);
    real a = 1.0/(N+sqrt(N));
    for (n in 1:size(index)) {
      counts[index[n],1] += event1[n];
      counts[index[n],2] += event2[n];
    }
    if (N>1) for (e in 1:2) {
      real first_total = sum(counts[1:(N-1),e]);
      for (i in 1:(N-1)) {
        information[i,e] = 11*(square(1-a)*counts[i,e]
          + square(a)*(first_total-counts[i,e]) + counts[N,e]/N);
        if (!(information[i,e]>=0) || is_inf(information[i,e]) || is_nan(information[i,e]))
          reject("Facet information constants must be finite and nonnegative");
      }
    }
    return information;
  }
  // Symmetric partial noncentering, H=w*(Sigma^-1+C)^-1/2.
  // The final column is the NORMALIZED prior on w, including the full
  // transformation Jacobian after cancellation with the Gaussian normalizer.
  // Direct whitening avoids subtracting correlated H values or dividing by L22.
  matrix facet_partial(matrix w, vector sd, matrix L, data matrix information) {
    int J = rows(w);
    matrix[J,3] mapped = rep_matrix(0,J,3);
    real scale = max(sd);
    real u = sd[1]/scale;
    real v = sd[2]/scale;
    real rho = L[2,1];
    real ell = L[2,2];
    if (J>0) for (i in 1:J) {
      real a1 = information[i,1]*square(sd[1]);
      real a2 = information[i,2]*square(sd[2]);
      real cross_scale = sqrt(information[i,1])*sqrt(information[i,2])*sd[1]*sd[2]*ell;
      real K = 1+a1+a2+square(cross_scale);
      real root_K = sqrt(K);
      real denominator = sqrt(square(u)+square(v)
        + (a1*square(v)+a2*square(u))*square(ell)+2*u*v*ell*root_K);
      real s11 = sd[1]*(u*(1+a2*square(ell))/root_K+v*ell)/denominator;
      real s12 = sd[1]*v*rho/(root_K*denominator);
      real s22 = sd[2]*(v*(1+a1*square(ell))/root_K+u*ell)/denominator;
      real z1 = (w[i,1]*(u*(1+a2*square(ell))/root_K+v*ell)
        + w[i,2]*v*rho/root_K)/denominator;
      real z2 = (-w[i,1]*rho*(u*a2*ell/root_K+v)
        + w[i,2]*(v*ell*(1+a1)/root_K+u))/denominator;
      mapped[i,1] = w[i,1]*s11+w[i,2]*s12;
      mapped[i,2] = w[i,1]*s12+w[i,2]*s22;
      mapped[i,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());
    }
    return mapped;
  }
  real partial_log_lik(array[] int seq_slice, int start, int end,
    vector meas, vector mu, vector nu) {
    return gamma_lpdf(meas[start:end] | 0.5 * nu[start:end],
      (0.5 * nu[start:end]) ./ mu[start:end]);
  }
}
data {
int<lower=1> NOBS;  // number of observations
int<lower=1> grainsize;  // grainsize for reduce_sum
array[NOBS] int<lower=1,upper=NOBS> seq;
vector[NOBS] meas;  // response variable
matrix[NOBS, 2] X;  // population-level (cell) design matrix
int<lower=1> KDIM;
vector[NOBS * KDIM] Xdim_vec;  // column-major event-by-dimension design
vector[2] mu_prior_center;  // data-derived prior center of each event log-mean intercept
vector[2] log_sigma_prior_center;  // data-derived prior center of each event log residual-SD intercept
int<lower=1> NSUB;  // number of person levels
array[NOBS] int<lower=1> ID;  // person index per observation
int<lower=1> NTRL;  // number of trial levels
array[NOBS] int<lower=1> TRL;  // trial index per observation
int<lower=1> NOCC;  // number of occasion levels
array[NOBS] int<lower=1> OCC;  // occasion index per observation
int<lower=1> NTID;  // number of trial x person levels
array[NOBS] int<lower=1> TID;  // trial x person index per observation
int<lower=1> NOID;  // number of occasion x person levels
array[NOBS] int<lower=1> OID;  // occasion x person index per observation
int<lower=1> NTO;  // number of trial x occasion levels
array[NOBS] int<lower=1> TO;  // trial x occasion index per observation
vector[NOBS] meas1;  // condition-1 indicator (1,0)
vector[NOBS] meas2;  // condition-2 indicator (1,0)
}
transformed data {
matrix[NOBS, KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);

array[NSUB, 2] int person_event_row = rep_array(0, NSUB, 2);
for (n in 1:NOBS) {
  int event_index;
  if (meas1[n] == 1 && meas2[n] == 0) event_index = 1;
  else if (meas1[n] == 0 && meas2[n] == 1) event_index = 2;
  else reject("Gamma dynamic person centering requires one-hot event indicators");
  if (person_event_row[ID[n], event_index] == 0)
    person_event_row[ID[n], event_index] = n;
}
for (person in 1:NSUB) for (event_index in 1:2)
  if (person_event_row[person, event_index] == 0)
    reject("Gamma dynamic person centering requires both events for every person");
for (n in 1:NOBS) {
  int event_index = meas1[n] == 1 ? 1 : 2;
  int first_row = person_event_row[ID[n], event_index];
  if (max(abs(Xdim[n] - Xdim[first_row])) != 0
      || max(abs(X[n] - X[first_row])) != 0)
    reject("Gamma dynamic person centering requires person-level fixed predictors");
}

matrix[NTRL-1,2] cr_trl=facet_information(TRL,meas1,meas2,NTRL);
matrix[NOCC-1,2] cr_occ=facet_information(OCC,meas1,meas2,NOCC);
matrix[NTID-1,2] cr_tid=facet_information(TID,meas1,meas2,NTID);
matrix[NOID-1,2] cr_oid=facet_information(OID,meas1,meas2,NOID);
matrix[NTO-1,2] cr_to=facet_information(TO,meas1,meas2,NTO);

int NCOEF = KDIM == 2 ? 2 : 4;
int DCOEF = 4*NCOEF;
matrix[NSUB,NCOEF] X_person;
if (KDIM != 2 && KDIM != 6) reject("Person-design collapse requires KDIM2 or6");
if (NSUB < NCOEF) reject("Person design has fewer people than columns");
for (p in 1:NSUB) {
  int n1=person_event_row[p,1];
  int n2=person_event_row[p,2];
  X_person[p,1]=1;
  for (j in 1:(NCOEF-1)) {
    if (Xdim[n1,2*j] != 0 || Xdim[n2,2*j-1] != 0
        || Xdim[n1,2*j-1] != Xdim[n2,2*j])
      reject("Person-design collapse requires common, event-interleaved moderators");
    X_person[p,j+1]=Xdim[n1,2*j-1];
  }
}
for (n in 1:NOBS)
  if (X[n,1] != meas1[n] || X[n,2] != meas2[n])
    reject("Person-design collapse requires one-hot intercept design");
matrix[NSUB,NCOEF] normalized_design;
vector[NCOEF] column_scale;
for (j in 1:NCOEF) {
  real peak=max(abs(X_person[,j]));
  vector[NSUB] scaled;
  real scaled_norm;
  if (!(peak>0) || is_inf(peak) || is_nan(peak))
    reject("Person-design columns must have finite nonzero norms");
  scaled=X_person[,j]/peak;
  scaled_norm=sqrt(dot_self(scaled));
  normalized_design[,j]=scaled/scaled_norm;
  column_scale[j]=peak*scaled_norm;
  if (!(column_scale[j]>0) || is_inf(column_scale[j]))
    reject("Person-design column norm exceeds representable range");
}
{
  vector[NCOEF] singular=singular_values(normalized_design);
  if (min(singular) <= max(NSUB,NCOEF)*machine_precision()*max(singular))
    reject("Person-design collapse requires numerically full-rank supplied columns");
}
matrix[NSUB,NSUB] design_Q=qr_Q(normalized_design);
matrix[NSUB,NCOEF] U=block(design_Q,1,1,NSUB,NCOEF);
matrix[NCOEF,NCOEF] R=diag_post_multiply(qr_thin_R(normalized_design),column_scale);
matrix[NSUB,NSUB-NCOEF] Q0=rep_matrix(0,NSUB,NSUB-NCOEF);
matrix[DCOEF,DCOEF] A=rep_matrix(0,DCOEF,DCOEF);
matrix[DCOEF,DCOEF+10] M=append_col(diag_matrix(rep_vector(1,DCOEF)),rep_matrix(0,DCOEF,10));
vector[DCOEF] prior_mean=rep_vector(0,DCOEF);
vector[DCOEF] prior_sd;
if (NSUB>NCOEF) Q0=block(design_Q,1,NCOEF+1,NSUB,NSUB-NCOEF);
for (e in 1:4) {
  int first=(e-1)*NCOEF+1;
  A[first:(first+NCOEF-1),first:(first+NCOEF-1)]=R;
  if (e<=2) prior_mean[first]=mu_prior_center[e];
  else prior_mean[first]=log_sigma_prior_center[e-2];
  prior_sd[first]=0.5;
  for (j in 2:NCOEF) prior_sd[first+j-1]=e<=2 ? 0.5 : 0.25;
}
for (block_index in 0:4) for (e in 1:2)
  M[((e-1)*NCOEF+1):(e*NCOEF),DCOEF+2*block_index+e]=R[,1];
matrix[DCOEF,DCOEF] LD=diag_matrix(prior_sd);
// F holds deviations from the prior center in the collapsed coordinates, so a
// chain starts at the data-derived centers whatever the measurement units.
matrix[NCOEF,4] F_center=to_matrix(A*prior_mean,NCOEF,4);
}
parameters {
matrix[NCOEF,4] F;
vector<lower=0>[4] sd_id;
matrix[NSUB-NCOEF,4] H_id;
cholesky_factor_corr[4] L_id;
vector<lower=0>[2] sd_trl;
matrix[NTRL-1,2] w_trl;
cholesky_factor_corr[2] L_trl;
vector<lower=0>[2] sd_occ;
matrix[NOCC-1,2] w_occ;
cholesky_factor_corr[2] L_occ;
vector<lower=0>[2] sd_tid;
matrix[NTID-1,2] w_tid;
cholesky_factor_corr[2] L_tid;
vector<lower=0>[2] sd_oid;
matrix[NOID-1,2] w_oid;
cholesky_factor_corr[2] L_oid;
vector<lower=0>[2] sd_to;
matrix[NTO-1,2] w_to;
cholesky_factor_corr[2] L_to;
}
transformed parameters {
matrix[NSUB,4] d_id=Q0*H_id;
matrix[NSUB,4] total_person=U*(F+F_center)+d_id;
matrix[NTRL,2] d_trl;
matrix[NOCC,2] d_occ;
matrix[NTID,2] d_tid;
matrix[NOID,2] d_oid;
matrix[NTO,2] d_to;
real facet_log_prior=0;
{
  matrix[NTRL-1,3] mapped=facet_partial(w_trl,sd_trl,L_trl,cr_trl);
  matrix[NTRL-1,2] H=rep_matrix(0,NTRL-1,2);
  if (NTRL>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_trl=zero_sum(H);
}
{
  matrix[NOCC-1,3] mapped=facet_partial(w_occ,sd_occ,L_occ,cr_occ);
  matrix[NOCC-1,2] H=rep_matrix(0,NOCC-1,2);
  if (NOCC>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_occ=zero_sum(H);
}
{
  matrix[NTID-1,3] mapped=facet_partial(w_tid,sd_tid,L_tid,cr_tid);
  matrix[NTID-1,2] H=rep_matrix(0,NTID-1,2);
  if (NTID>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_tid=zero_sum(H);
}
{
  matrix[NOID-1,3] mapped=facet_partial(w_oid,sd_oid,L_oid,cr_oid);
  matrix[NOID-1,2] H=rep_matrix(0,NOID-1,2);
  if (NOID>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_oid=zero_sum(H);
}
{
  matrix[NTO-1,3] mapped=facet_partial(w_to,sd_to,L_to,cr_to);
  matrix[NTO-1,2] H=rep_matrix(0,NTO-1,2);
  if (NTO>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_to=zero_sum(H);
}
}
model {
vector[NOBS] mu = rep_vector(0, NOBS);
// log-linked, per-event person-varying residual SD (NO trial or occasion
// term, so the residual stays a single sigma_e,p per participant per event)
vector[NOBS] sigma = rep_vector(0, NOBS);
vector[NOBS] nu;  // derived below; declared here so all declarations precede statements
mu += total_person[ID, 1] .* meas1 + total_person[ID, 2] .* meas2;
mu += d_trl[TRL, 1] .* meas1 + d_trl[TRL, 2] .* meas2;
mu += d_occ[OCC, 1] .* meas1 + d_occ[OCC, 2] .* meas2;
mu += d_tid[TID, 1] .* meas1 + d_tid[TID, 2] .* meas2;
mu += d_oid[OID, 1] .* meas1 + d_oid[OID, 2] .* meas2;
mu += d_to[TO, 1] .* meas1 + d_to[TO, 2] .* meas2;
sigma += total_person[ID, 3] .* meas1 + total_person[ID, 4] .* meas2;
mu = exp(mu);
sigma = exp(sigma);
// moment-match the scaled chi-square to (mean, SD): Var(Y | mu, sigma) = sigma^2
nu = 2 * square(mu ./ sigma);
{
matrix[DCOEF+10,DCOEF+10] LC=rep_matrix(0,DCOEF+10,DCOEF+10);
matrix[4,4] person_L=diag_pre_multiply(sd_id,L_id);
for (e in 1:4) for (f in 1:4)
  LC[((e-1)*NCOEF+1):(e*NCOEF),((f-1)*NCOEF+1):(f*NCOEF)]
    =person_L[e,f]*diag_matrix(rep_vector(1,NCOEF));
LC[(DCOEF+1):(DCOEF+2),(DCOEF+1):(DCOEF+2)]=diag_pre_multiply(sd_trl,L_trl)/sqrt(NTRL);
LC[(DCOEF+3):(DCOEF+4),(DCOEF+3):(DCOEF+4)]=diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);
LC[(DCOEF+5):(DCOEF+6),(DCOEF+5):(DCOEF+6)]=diag_pre_multiply(sd_tid,L_tid)/sqrt(NTID);
LC[(DCOEF+7):(DCOEF+8),(DCOEF+7):(DCOEF+8)]=diag_pre_multiply(sd_oid,L_oid)/sqrt(NOID);
LC[(DCOEF+9):(DCOEF+10),(DCOEF+9):(DCOEF+10)]=diag_pre_multiply(sd_to,L_to)/sqrt(NTO);
matrix[DCOEF,2*DCOEF+10] W=append_col(A*LD,M*LC);
target += multi_normal_cholesky_lpdf(to_vector(F) | rep_vector(0,DCOEF),qr_thin_R(W')');
}
{
  matrix[4,4] block_L=diag_pre_multiply(sd_id,L_id);
  if (NSUB-NCOEF>0) {
    array[NSUB-NCOEF] row_vector[4] effects;
    for (level in 1:(NSUB-NCOEF)) effects[level]=H_id[level];
    target += multi_normal_cholesky_lpdf(effects | rep_row_vector(0,4),block_L);
  }
}
target += facet_log_prior;
sd_id[1] ~ student_t(3, 0, 0.35);
sd_id[2] ~ student_t(3, 0, 0.35);
sd_id[3] ~ student_t(3, 0, 0.5);
sd_id[4] ~ student_t(3, 0, 0.5);
L_id ~ lkj_corr_cholesky(1);
sd_trl ~ student_t(3, 0, 0.35);
L_trl ~ lkj_corr_cholesky(1);
sd_occ ~ normal(0, 0.15);
L_occ ~ lkj_corr_cholesky(1);
sd_tid ~ student_t(3, 0, 0.35);
L_tid ~ lkj_corr_cholesky(1);
sd_oid ~ student_t(3, 0, 0.35);
L_oid ~ lkj_corr_cholesky(1);
sd_to ~ student_t(3, 0, 0.35);
L_to ~ lkj_corr_cholesky(1);
target += -dot_self(square(sd_id / 1)); // proper quartic SD tail
target += -dot_self(square(sd_trl / 1)); // proper quartic SD tail
target += -dot_self(square(sd_occ / 1)); // proper quartic SD tail
target += -dot_self(square(sd_tid / 1)); // proper quartic SD tail
target += -dot_self(square(sd_oid / 1)); // proper quartic SD tail
target += -dot_self(square(sd_to / 1)); // proper quartic SD tail
// likelihood including all constants
target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);
}
generated quantities {
matrix[NCOEF,4] B;
matrix[NCOEF,4] t_id;
vector[10] grand_other;
vector[DCOEF] coefficient_conditional_mean;
matrix[DCOEF,DCOEF] coefficient_conditional_covariance;
vector[4] b_conditional_mean;
matrix[4,4] b_conditional_covariance;
vector[2] b;
vector[2] b_sigma;
vector[KDIM] b_dim;
vector[KDIM] b_sigma_dim;
matrix[NSUB,4] theta_id;
matrix[NSUB,4] r_id;
matrix[NTRL,2] r_trl;
matrix[NOCC,2] r_occ;
matrix[NTID,2] r_tid;
matrix[NOID,2] r_oid;
matrix[NTO,2] r_to;
{
matrix[DCOEF+10,DCOEF+10] LC=rep_matrix(0,DCOEF+10,DCOEF+10);
matrix[4,4] person_L=diag_pre_multiply(sd_id,L_id);
for (e in 1:4) for (f in 1:4)
  LC[((e-1)*NCOEF+1):(e*NCOEF),((f-1)*NCOEF+1):(f*NCOEF)]
    =person_L[e,f]*diag_matrix(rep_vector(1,NCOEF));
LC[(DCOEF+1):(DCOEF+2),(DCOEF+1):(DCOEF+2)]=diag_pre_multiply(sd_trl,L_trl)/sqrt(NTRL);
LC[(DCOEF+3):(DCOEF+4),(DCOEF+3):(DCOEF+4)]=diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);
LC[(DCOEF+5):(DCOEF+6),(DCOEF+5):(DCOEF+6)]=diag_pre_multiply(sd_tid,L_tid)/sqrt(NTID);
LC[(DCOEF+7):(DCOEF+8),(DCOEF+7):(DCOEF+8)]=diag_pre_multiply(sd_oid,L_oid)/sqrt(NOID);
LC[(DCOEF+9):(DCOEF+10),(DCOEF+9):(DCOEF+10)]=diag_pre_multiply(sd_to,L_to)/sqrt(NTO);
matrix[DCOEF,2*DCOEF+10] W=append_col(A*LD,M*LC);
matrix[2*DCOEF+10,2*DCOEF+10] Qjoint=qr_Q(W');
matrix[DCOEF,DCOEF] T=qr_thin_R(W');
matrix[2*DCOEF+10,DCOEF] Q1=block(Qjoint,1,1,2*DCOEF+10,DCOEF);
matrix[2*DCOEF+10,DCOEF+10] Q2=block(Qjoint,1,DCOEF+1,2*DCOEF+10,DCOEF+10);
vector[2*DCOEF+10] z_mean=Q1*mdivide_left_tri_low(T',to_vector(F));
vector[DCOEF+10] eta;
vector[2*DCOEF+10] z;
vector[DCOEF+10] v;
matrix[DCOEF,DCOEF+10] coefficient_factor=LD*block(Q2,1,1,DCOEF,DCOEF+10);
for (j in 1:(DCOEF+10)) eta[j]=normal_rng(0,1);
z=z_mean+Q2*eta;
B=to_matrix(prior_mean+LD*head(z,DCOEF),NCOEF,4);
v=LC*tail(z,DCOEF+10);
t_id=to_matrix(head(v,DCOEF),NCOEF,4);
grand_other=tail(v,10);
coefficient_conditional_mean=prior_mean+LD*head(z_mean,DCOEF);
coefficient_conditional_covariance=coefficient_factor*coefficient_factor';
}
for (e in 1:2) {
  b[e]=B[1,e]; b_sigma[e]=B[1,e+2];
  b_conditional_mean[e]=coefficient_conditional_mean[(e-1)*NCOEF+1];
  b_conditional_mean[e+2]=coefficient_conditional_mean[(e+1)*NCOEF+1];
  for (j in 1:(NCOEF-1)) {
    b_dim[2*j-2+e]=B[j+1,e];
    b_sigma_dim[2*j-2+e]=B[j+1,e+2];
  }
}
for (e in 1:4) for (f in 1:4)
  b_conditional_covariance[e,f]=coefficient_conditional_covariance[(e-1)*NCOEF+1,(f-1)*NCOEF+1];
r_id=U*t_id+d_id;
theta_id=X_person*B+r_id;
r_trl=d_trl+rep_matrix(to_row_vector(grand_other[1:2]),NTRL);
r_occ=d_occ+rep_matrix(to_row_vector(grand_other[3:4]),NOCC);
r_tid=d_tid+rep_matrix(to_row_vector(grand_other[5:6]),NTID);
r_oid=d_oid+rep_matrix(to_row_vector(grand_other[7:8]),NOID);
r_to=d_to+rep_matrix(to_row_vector(grand_other[9:10]),NTO);
corr_matrix[4] cor_id = multiply_lower_tri_self_transpose(L_id);
real cor_p = cor_id[1, 2];  // cross-event person-mean correlation
corr_matrix[2] cor_trl = multiply_lower_tri_self_transpose(L_trl);
real cor_t = cor_trl[1, 2];
corr_matrix[2] cor_occ = multiply_lower_tri_self_transpose(L_occ);
real cor_o = cor_occ[1, 2];
corr_matrix[2] cor_tid = multiply_lower_tri_self_transpose(L_tid);
real cor_pt = cor_tid[1, 2];
corr_matrix[2] cor_oid = multiply_lower_tri_self_transpose(L_oid);
real cor_po = cor_oid[1, 2];
corr_matrix[2] cor_to = multiply_lower_tri_self_transpose(L_to);
real cor_ot = cor_to[1, 2];
}
