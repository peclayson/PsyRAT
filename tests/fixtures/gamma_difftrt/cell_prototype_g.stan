// PROTOTYPE v2g, not production. Phase 2a candidate for gamma analyses 15/16.
//
// v2g is v2d with a start deeper in the corner of small SDs: the start scale of a many-level
// block is 0.1 over the root of its mean information constant (information times start
// variance = 0.01, so the sampled coordinates are standardized effects there), and the
// whitened coordinates carry a multiplier of 17.3, so that initial values within radius 0.1
// have unit variance. The text below describes v2d.
//
// v2d differs from v2b in two respects that leave the target unchanged up to a constant.
// (1) Every SD is a fixed start scale times a sampled positive unit parameter (a shift of
// log SD), with the start scale of the many-level blocks set from their information constants.
// (2) The whitened coordinates carry a multiplier of 10, so that random initial values within
// radius 0.1 give them unit scale. Together these make the starting point self-consistent:
// small SDs with standardized coordinates of ordinary size, i.e. near the model without
// random effects, from which the SDs grow. v2b starts at SDs of 1 with coordinates near zero,
// a state from which the first large steps can throw SDs to numerical zero (recorded in
// phase2/diag).
//
// v2c differs from v2b in ONE respect that leaves the target unchanged up to a constant:
// every SD is the product of a fixed scale (the scale of its prior core) and a sampled
// positive unit parameter. On the unconstrained scale that is a shift of log SD by a
// constant, so the geometry is the same; what changes is where random initial values
// within a small radius put the SDs (at their prior scale instead of at 1).
//
// Same probability model, priors, and likelihood as the stage-5 program, and the same exact
// split of the two occasion interactions as the margin-collapse prototype (v1):
//   person totals (person effect plus the mean of that person's occasion effects),
//   occasion totals, trial totals, and doubly centred remainders on full grids.
// What changes against v1 is only WHICH coordinates are sampled for the person side.
//
// v1 samples person totals and doubly centred person-by-occasion contrasts. For a person
// who misses an occasion, or whose cells differ a lot in size, those coordinates mix a
// direction the data pin down with one they leave to the prior.
//
// v2 samples, for every person, the vector of that person's person-by-occasion CELL totals
// (both events), through a per-person linear map
//     y_p = (L_p')^-1 u_p,      L_p L_p' = V^-1 + D_p,
// where V = Sigma_P (x) 11' + Sigma_PO (x) I is the nominal prior covariance of one person's
// cells and D_p holds fixed information constants (11 times the cell counts; zero for an
// unobserved cell). With many observations the sampled coordinate is the cell itself; with
// few, it is the prior-whitened coordinate. This is the multivariate form of the symmetric
// partial noncentering used for the other blocks. The map is linear in u for fixed
// hyperparameters, so its Jacobian, -sum(log diag L_p), is added to the target.
//
// The prior of the cell array is evaluated exactly through fixed orthogonal splits:
//   row means over occasions  -> person totals  (collapsed coefficient prior, as before)
//   mean over persons of the occasion contrasts -> zero-sum occasion totals
//   the rest -> doubly centred person-by-occasion coordinates, rows iid N(0, Sigma_PO).
// Person log-SD totals are sampled directly, one row per person.
//
// v2b differs from v2 in two ways that leave the target unchanged: the sampled coordinates are
// offsets from data-derived constants (the log of each event's sample mean, and the log of
// each event's sample SD), so that the sampler starts near the data instead of about a
// hundred scaled units away; and the precision matrices are symmetrized before factoring.
// The trial side (trial totals, trial-by-occasion grid) and person-by-trial are as in v1.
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
  // Squared entries of the zero_sum isometry for N levels: N x (N-1).
  matrix isometry_squared(int N) {
    matrix[N,N-1] out;
    real a = 1.0/(N+sqrt(N));
    for (i in 1:(N-1)) {
      for (r in 1:(N-1)) out[r,i] = (r==i) ? square(1-a) : square(a);
      out[N,i] = 1.0/N;
    }
    return out;
  }
  // Information constants for the doubly centred coordinates of an R x C grid.
  // counts[r,c] = observations of cell (r,c) in one event. Entry (i,j) is
  // 11 * sum_{r,c} counts[r,c] * B_R[r,i]^2 * B_C[c,j]^2; returned column-major.
  vector grid_information(matrix counts) {
    int R = rows(counts);
    int C = cols(counts);
    matrix[R-1,C-1] information = 11 * (isometry_squared(R)' * counts * isometry_squared(C));
    for (i in 1:(R-1)) for (j in 1:(C-1))
      if (!(information[i,j]>=0) || is_inf(information[i,j]) || is_nan(information[i,j]))
        reject("Grid information constants must be finite and nonnegative");
    return to_vector(information);
  }
  // Doubly centred R x C grid from (R-1)*(C-1) isometric coordinates (column-major).
  matrix centred_grid(vector h, int R, int C) {
    matrix[R,C-1] by_row = zero_sum(to_matrix(h, R-1, C-1));
    return zero_sum(by_row')';
  }
  // Correlation Cholesky factor of a 2 x 2 covariance (unit first diagonal).
  matrix corr_factor(matrix S) {
    matrix[2,2] L = rep_matrix(0,2,2);
    real rho = S[1,2]/sqrt(S[1,1]*S[2,2]);
    L[1,1] = 1;
    L[2,1] = rho;
    L[2,2] = sqrt((S[1,1]*S[2,2]-square(S[1,2]))/(S[1,1]*S[2,2]));
    return L;
  }
  // Sum over rows of the bivariate normal log density of (x1[i], x2[i]) with mean zero,
  // SDs sd and correlation Cholesky factor L (unit first diagonal). All constants included.
  real paired_normal_lp(vector x1, vector x2, vector sd, matrix L) {
    int n = rows(x1);
    vector[n] z1 = x1 / sd[1];
    vector[n] z2 = (x2 / sd[2] - L[2,1] * z1) / L[2,2];
    return -0.5 * (dot_self(z1) + dot_self(z2))
      - n * (log(sd[1]) + log(sd[2]) + log(L[2,2]) + log(2 * pi()));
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
}
data {
int<lower=1> NOBS;  // number of observations
vector[NOBS] meas;  // response variable
matrix[NOBS, 2] X;  // population-level (cell) design matrix
int<lower=1> KDIM;
vector[NOBS * KDIM] Xdim_vec;  // column-major event-by-dimension design
int<lower=1> NSUB;  // number of person levels
array[NOBS] int<lower=1> ID;  // person index per observation
int<lower=1> NTRL;  // number of trial levels
array[NOBS] int<lower=1> TRL;  // trial index per observation
int<lower=1> NOCC;  // number of occasion levels
array[NOBS] int<lower=1> OCC;  // occasion index per observation
int<lower=1> NTID;  // number of trial x person levels
array[NOBS] int<lower=1> TID;  // trial x person index per observation
int<lower=1> NOID;  // number of occasion x person levels (read, not used: PO lives on the full grid)
array[NOBS] int<lower=1> OID;
int<lower=1> NTO;  // number of trial x occasion levels (read, not used: OT lives on the full grid)
array[NOBS] int<lower=1> TO;
vector[NOBS] meas1;  // condition-1 indicator (1,0)
vector[NOBS] meas2;  // condition-2 indicator (1,0)
}
transformed data {
matrix[NOBS, KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);
if (NOCC < 2 || NSUB < 2 || NTRL < 2) reject("The grid collapse needs at least two persons, occasions and trial levels");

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

// full-grid cell of every observation (column-major: occasions are the columns)
array[NOBS] int PO_cell;
array[NOBS] int OT_cell;
matrix[NSUB,NOCC] count_po1 = rep_matrix(0,NSUB,NOCC);
matrix[NSUB,NOCC] count_po2 = rep_matrix(0,NSUB,NOCC);
matrix[NTRL,NOCC] count_ot1 = rep_matrix(0,NTRL,NOCC);
matrix[NTRL,NOCC] count_ot2 = rep_matrix(0,NTRL,NOCC);
for (n in 1:NOBS) {
  PO_cell[n] = (OCC[n]-1)*NSUB + ID[n];
  OT_cell[n] = (OCC[n]-1)*NTRL + TRL[n];
  count_po1[ID[n],OCC[n]] += meas1[n];
  count_po2[ID[n],OCC[n]] += meas2[n];
  count_ot1[TRL[n],OCC[n]] += meas1[n];
  count_ot2[TRL[n],OCC[n]] += meas2[n];
}
int N_PO_GRID = (NSUB-1)*(NOCC-1);
int N_OT_GRID = (NTRL-1)*(NOCC-1);

matrix[NTRL-1,2] cr_trl=facet_information(TRL,meas1,meas2,NTRL);
matrix[NTID-1,2] cr_tid=facet_information(TID,meas1,meas2,NTID);
// fixed information constants of the person-by-occasion cells (zero for an unobserved cell)
matrix[NSUB,NOCC] info_po1 = 11 * count_po1;
matrix[NSUB,NOCC] info_po2 = 11 * count_po2;
// constants that place the sampled coordinates near the data (they do not enter any prior)
vector[2] mu_offset;
vector[2] ls_offset;
{
  real n1 = sum(meas1);
  real n2 = sum(meas2);
  real m1 = dot_product(meas, meas1) / n1;
  real m2 = dot_product(meas, meas2) / n2;
  mu_offset[1] = log(m1);
  mu_offset[2] = log(m2);
  ls_offset[1] = 0.5 * log(dot_product(square(meas - m1), meas1) / n1);
  ls_offset[2] = 0.5 * log(dot_product(square(meas - m2), meas2) / n2);
}
// zero-sum isometries as explicit matrices: persons (NSUB x NSUB-1), occasions (NOCC x NOCC-1)
matrix[NSUB,NSUB-1] BR = zero_sum(diag_matrix(rep_vector(1,NSUB-1)));
matrix[NOCC,NOCC-1] BC = zero_sum(diag_matrix(rep_vector(1,NOCC-1)));
matrix[N_OT_GRID,2] cr_to=append_col(grid_information(count_ot1),grid_information(count_ot2));

// Start scale of every SD (a constant origin on the log scale; it enters no prior).
// A block with many levels starts at one over the root of its mean information constant,
// capped at the scale of its prior core: there the sampled coordinates are neither pure
// effects nor pure standardized effects, and coordinates near zero do not make an SD near
// zero attractive. The occasion block has few levels and starts at its prior scale. The
// person log-SD effects are sampled directly and start at 0.1.
vector[4] sd_id_scale;
vector[2] sd_trl_scale;
vector[2] sd_occ_scale = rep_vector(0.35, 2);
vector[2] sd_tid_scale;
vector[2] sd_oid_scale;
vector[2] sd_to_scale;
{
  real cells1 = 0;
  real cells2 = 0;
  for (p in 1:NSUB) for (o in 1:NOCC) {
    if (count_po1[p,o] > 0) cells1 += 1;
    if (count_po2[p,o] > 0) cells2 += 1;
  }
  // mean information of an observed person-by-occasion cell, and of a person, by event
  real info_cell1 = 11 * sum(count_po1) / cells1;
  real info_cell2 = 11 * sum(count_po2) / cells2;
  real info_person1 = 11 * sum(count_po1) / NSUB;
  real info_person2 = 11 * sum(count_po2) / NSUB;
  sd_id_scale = [fmin(0.35, 0.1 * inv_sqrt(info_person1)), fmin(0.35, 0.1 * inv_sqrt(info_person2)), 0.1, 0.1]';
  sd_oid_scale = [fmin(0.35, 0.1 * inv_sqrt(info_cell1)), fmin(0.35, 0.1 * inv_sqrt(info_cell2))]';
  for (e in 1:2) {
    sd_trl_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_trl[,e])));
    sd_tid_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_tid[,e])));
    sd_to_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_to[,e])));
  }
}
int NCOEF = KDIM == 2 ? 2 : 4;
int DCOEF = 4*NCOEF;
int NG = 6;  // grand-mean entries kept in the coefficient prior: trial totals, occasion, person-by-trial (two events each)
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
matrix[DCOEF,DCOEF+NG] M=append_col(diag_matrix(rep_vector(1,DCOEF)),rep_matrix(0,DCOEF,NG));
vector[DCOEF] prior_mean=rep_vector(0,DCOEF);
vector[DCOEF] prior_sd;
if (NSUB>NCOEF) Q0=block(design_Q,1,NCOEF+1,NSUB,NSUB-NCOEF);
for (e in 1:4) {
  int first=(e-1)*NCOEF+1;
  A[first:(first+NCOEF-1),first:(first+NCOEF-1)]=R;
  prior_mean[first]=e<=2 ? 1.70475 : 0.60613600000000001;
  prior_sd[first]=0.5;
  for (j in 2:NCOEF) prior_sd[first+j-1]=e<=2 ? 0.5 : 0.25;
}
for (block_index in 0:2) for (e in 1:2)
  M[((e-1)*NCOEF+1):(e*NCOEF),DCOEF+2*block_index+e]=R[,1];
matrix[DCOEF,DCOEF] LD=diag_matrix(prior_sd);
}
parameters {
matrix<multiplier=17.3>[NSUB,NOCC] u_po1;      // whitened person-by-occasion cell coordinates, event 1
matrix<multiplier=17.3>[NSUB,NOCC] u_po2;      // event 2
matrix[NSUB,2] S_dev;         // person log-SD totals, as offsets from ls_offset
vector<lower=0>[4] sd_id_unit;
cholesky_factor_corr[4] L_id;
vector<lower=0>[2] sd_trl_unit;
matrix<multiplier=17.3>[NTRL-1,2] w_trl;
cholesky_factor_corr[2] L_trl;
vector<lower=0>[2] sd_occ_unit;
cholesky_factor_corr[2] L_occ;
vector<lower=0>[2] sd_tid_unit;
matrix<multiplier=17.3>[NTID-1,2] w_tid;
cholesky_factor_corr[2] L_tid;
vector<lower=0>[2] sd_oid_unit;
cholesky_factor_corr[2] L_oid;
vector<lower=0>[2] sd_to_unit;
matrix<multiplier=17.3>[N_OT_GRID,2] w_to;
cholesky_factor_corr[2] L_to;
}
transformed parameters {
vector<lower=0>[4] sd_id = sd_id_scale .* sd_id_unit;
vector<lower=0>[2] sd_trl = sd_trl_scale .* sd_trl_unit;
vector<lower=0>[2] sd_occ = sd_occ_scale .* sd_occ_unit;
vector<lower=0>[2] sd_tid = sd_tid_scale .* sd_tid_unit;
vector<lower=0>[2] sd_oid = sd_oid_scale .* sd_oid_unit;
vector<lower=0>[2] sd_to = sd_to_scale .* sd_to_unit;
// VALIDATION BUILD: the reconstruction lives here so that the model block and the saved
// output use the same code. The production emission will make these model-block locals.
matrix[NSUB,NOCC] Y1;          // person-by-occasion cell totals, event 1 (includes occasion totals)
matrix[NSUB,NOCC] Y2;
matrix[NOCC-1,2] h_occ;        // zero-sum occasion totals in isometric coordinates
matrix[N_PO_GRID,2] H_po;      // doubly centred person-by-occasion coordinates (column-major)
real block_log_jacobian=0;     // log |d(cells)/d(u)| summed over persons
matrix[NSUB,2] S_tot=S_dev+rep_matrix(ls_offset',NSUB);   // person log-SD totals
matrix[NSUB,4] total_person;
matrix[NTRL,2] d_trl;
matrix[NOCC,2] d_occ;
matrix[NTID,2] d_tid;
matrix[NSUB,NOCC] g_po1;
matrix[NSUB,NOCC] g_po2;
matrix[NTRL,NOCC] g_ot1;
matrix[NTRL,NOCC] g_ot2;
real facet_log_prior=0;
matrix[4,4] person_L;
vector[2] sd_trl_total;
vector[2] sd_occ_total;
matrix[2,2] L_trl_total;
matrix[2,2] L_occ_total;
{
// 2 x 2 covariance matrices of the five non-person blocks and the sums the totals carry
matrix[2,2] S_trl=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl));
matrix[2,2] S_occ=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_occ,L_occ));
matrix[2,2] S_oid=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));
matrix[2,2] S_to=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to));
matrix[2,2] S_trl_total=S_trl+S_to/NOCC;
matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;
sd_trl_total=sqrt(diagonal(S_trl_total));
sd_occ_total=sqrt(diagonal(S_occ_total));
L_trl_total=corr_factor(S_trl_total);
L_occ_total=corr_factor(S_occ_total);
// person totals: the person block plus the row means of the PO grid (mean columns only)
matrix[4,4] S_person_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id,L_id));
S_person_total[1:2,1:2] += S_oid/NOCC;
person_L=cholesky_decompose(S_person_total);

{
  // nominal prior precision of one person's 2*NOCC cells: V = S_P (x) 11' + S_PO (x) I, so
  // V^-1 = S_PO^-1 (x) (I - J/NOCC) + (S_PO + NOCC*S_P)^-1 (x) J/NOCC
  matrix[2,2] S_P=block(S_person_total,1,1,2,2)-S_oid/NOCC;
  matrix[2,2] Winv=inverse_spd(S_oid);
  matrix[2,2] Tinv=inverse_spd(S_oid+NOCC*S_P);
  Winv=0.5*(Winv+Winv');
  Tinv=0.5*(Tinv+Tinv');
  matrix[2*NOCC,2*NOCC] Vinv;
  for (e in 1:2) for (f in 1:2) for (o in 1:NOCC) for (q in 1:NOCC)
    Vinv[(e-1)*NOCC+o,(f-1)*NOCC+q]=Winv[e,f]*((o==q ? 1.0 : 0.0)-1.0/NOCC)+Tinv[e,f]/NOCC;
  for (p in 1:NSUB) {
    matrix[2*NOCC,2*NOCC] Ap=Vinv;
    matrix[2*NOCC,2*NOCC] Lp;
    row_vector[2*NOCC] y;
    for (o in 1:NOCC) {
      Ap[o,o] += info_po1[p,o];
      Ap[NOCC+o,NOCC+o] += info_po2[p,o];
    }
    Lp=cholesky_decompose(Ap);
    y=mdivide_right_tri_low(append_col(u_po1[p],u_po2[p]),Lp);   // y' = u' Lp^-1, so y = (Lp')^-1 u
    Y1[p]=mu_offset[1]+y[1:NOCC];
    Y2[p]=mu_offset[2]+y[(NOCC+1):(2*NOCC)];
    block_log_jacobian -= sum(log(diagonal(Lp)));
  }
}
total_person=append_col(append_col(Y1*rep_vector(1.0/NOCC,NOCC),Y2*rep_vector(1.0/NOCC,NOCC)),S_tot);
{
  matrix[NSUB,NOCC-1] K1=Y1*BC;        // occasion contrasts of every person's cells
  matrix[NSUB,NOCC-1] K2=Y2*BC;
  h_occ=append_col((rep_row_vector(1.0/NSUB,NSUB)*K1)',(rep_row_vector(1.0/NSUB,NSUB)*K2)');
  H_po=append_col(to_vector(BR'*K1),to_vector(BR'*K2));
}
{
  matrix[NTRL-1,3] mapped=facet_partial(w_trl,sd_trl_total,L_trl_total,cr_trl);
  facet_log_prior += sum(mapped[,3]);
  d_trl=zero_sum(mapped[,1:2]);
}
d_occ=zero_sum(h_occ);        // zero-sum occasion totals (reported for comparison only)
{
  matrix[NTID-1,3] mapped=facet_partial(w_tid,sd_tid,L_tid,cr_tid);
  matrix[NTID-1,2] H=rep_matrix(0,NTID-1,2);
  if (NTID>1) {
    H=mapped[,1:2];
    facet_log_prior += sum(mapped[,3]);
  }
  d_tid=zero_sum(H);
}
g_po1=centred_grid(H_po[,1],NSUB,NOCC);   // doubly centred grids (reported for the exactness check only)
g_po2=centred_grid(H_po[,2],NSUB,NOCC);
{
  matrix[N_OT_GRID,3] mapped=facet_partial(w_to,sd_to,L_to,cr_to);
  facet_log_prior += sum(mapped[,3]);
  g_ot1=centred_grid(mapped[,1],NTRL,NOCC);
  g_ot2=centred_grid(mapped[,2],NTRL,NOCC);
}

}
}
model {
vector[NOBS] mu = rep_vector(0, NOBS);
vector[NOBS] sigma = rep_vector(0, NOBS);
vector[NOBS] nu;
// the cell totals already contain the person total, the occasion total and the remainder
mu += to_vector(Y1)[PO_cell] .* meas1 + to_vector(Y2)[PO_cell] .* meas2;
mu += d_trl[TRL, 1] .* meas1 + d_trl[TRL, 2] .* meas2;
mu += d_tid[TID, 1] .* meas1 + d_tid[TID, 2] .* meas2;
mu += to_vector(g_ot1)[OT_cell] .* meas1 + to_vector(g_ot2)[OT_cell] .* meas2;
sigma += S_tot[ID, 1] .* meas1 + S_tot[ID, 2] .* meas2;
mu = exp(mu);
sigma = exp(sigma);
// moment-match the scaled chi-square to (mean, SD): Var(Y | mu, sigma) = sigma^2
nu = 2 * square(mu ./ sigma);
{
matrix[DCOEF+NG,DCOEF+NG] LC=rep_matrix(0,DCOEF+NG,DCOEF+NG);
for (e in 1:4) for (f in 1:4)
  LC[((e-1)*NCOEF+1):(e*NCOEF),((f-1)*NCOEF+1):(f*NCOEF)]
    =person_L[e,f]*diag_matrix(rep_vector(1,NCOEF));
LC[(DCOEF+1):(DCOEF+2),(DCOEF+1):(DCOEF+2)]=diag_pre_multiply(sd_trl_total,L_trl_total)/sqrt(NTRL);
LC[(DCOEF+3):(DCOEF+4),(DCOEF+3):(DCOEF+4)]=diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);
LC[(DCOEF+5):(DCOEF+6),(DCOEF+5):(DCOEF+6)]=diag_pre_multiply(sd_tid,L_tid)/sqrt(NTID);
matrix[DCOEF,2*DCOEF+NG] W=append_col(A*LD,M*LC);
matrix[NCOEF,4] F=U'*total_person;          // person totals in the design directions
target += multi_normal_cholesky_lpdf(to_vector(F) | A*prior_mean,qr_thin_R(W')');
}
if (NSUB-NCOEF>0) {
  matrix[NSUB-NCOEF,4] H_id=Q0'*total_person;   // and in the directions orthogonal to the design
  array[NSUB-NCOEF] row_vector[4] effects;
  for (level in 1:(NSUB-NCOEF)) effects[level]=H_id[level];
  target += multi_normal_cholesky_lpdf(effects | rep_row_vector(0,4),person_L);
}
target += paired_normal_lp(h_occ[,1],h_occ[,2],sd_occ_total,L_occ_total);
target += paired_normal_lp(H_po[,1],H_po[,2],sd_oid,L_oid);
target += block_log_jacobian;
target += facet_log_prior;
sd_id[1] ~ student_t(3, 0, 0.35);
sd_id[2] ~ student_t(3, 0, 0.35);
sd_id[3] ~ student_t(3, 0, 0.5);
sd_id[4] ~ student_t(3, 0, 0.5);
L_id ~ lkj_corr_cholesky(1);
sd_trl ~ student_t(3, 0, 0.35);
L_trl ~ lkj_corr_cholesky(1);
sd_occ ~ student_t(3, 0, 0.35);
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
target += gamma_lpdf(meas | 0.5 * nu, (0.5 * nu) ./ mu);
}
generated quantities {
// What the production extraction reads. The split of the totals back into original
// effects is prior-only and is not needed by any reported target. The zero-sum occasion
// totals are the transformed parameter d_occ.
matrix[NCOEF,4] B;
vector[2] b;
vector[2] b_sigma;
vector[KDIM] b_dim;
vector[KDIM] b_sigma_dim;
matrix[NSUB,2] r_id_scale;      // person log-SD effects (columns 3 and 4 of the original r_id), exact
corr_matrix[4] cor_id = multiply_lower_tri_self_transpose(L_id);
real cor_p = cor_id[1,2];
real cor_t = L_trl[2,1];
real cor_o = L_occ[2,1];
real cor_pt = L_tid[2,1];
real cor_po = L_oid[2,1];
real cor_ot = L_to[2,1];
{
// Joint conditional draw of the coefficients given the sampled totals, as in stage 5,
// with the collapsed covariance factors (three grand blocks).
matrix[DCOEF+NG,DCOEF+NG] LC=rep_matrix(0,DCOEF+NG,DCOEF+NG);
for (e in 1:4) for (f in 1:4)
  LC[((e-1)*NCOEF+1):(e*NCOEF),((f-1)*NCOEF+1):(f*NCOEF)]
    =person_L[e,f]*diag_matrix(rep_vector(1,NCOEF));
LC[(DCOEF+1):(DCOEF+2),(DCOEF+1):(DCOEF+2)]=diag_pre_multiply(sd_trl_total,L_trl_total)/sqrt(NTRL);
LC[(DCOEF+3):(DCOEF+4),(DCOEF+3):(DCOEF+4)]=diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);
LC[(DCOEF+5):(DCOEF+6),(DCOEF+5):(DCOEF+6)]=diag_pre_multiply(sd_tid,L_tid)/sqrt(NTID);
matrix[DCOEF,2*DCOEF+NG] W=append_col(A*LD,M*LC);
matrix[2*DCOEF+NG,2*DCOEF+NG] Qjoint=qr_Q(W');
matrix[DCOEF,DCOEF] T=qr_thin_R(W');
matrix[NCOEF,4] F=U'*total_person;
matrix[2*DCOEF+NG,DCOEF] Q1=block(Qjoint,1,1,2*DCOEF+NG,DCOEF);
matrix[2*DCOEF+NG,DCOEF+NG] Q2=block(Qjoint,1,DCOEF+1,2*DCOEF+NG,DCOEF+NG);
vector[2*DCOEF+NG] z_mean=Q1*mdivide_left_tri_low(T',to_vector(F)-A*prior_mean);
vector[DCOEF+NG] eta;
vector[2*DCOEF+NG] z;
for (j in 1:(DCOEF+NG)) eta[j]=normal_rng(0,1);
z=z_mean+Q2*eta;
B=to_matrix(prior_mean+LD*head(z,DCOEF),NCOEF,4);
}
// log-SD columns of the person totals are X*B plus the original person log-SD effects
r_id_scale=block(total_person,1,3,NSUB,2)-X_person*block(B,1,3,NCOEF,2);
for (e in 1:2) {
  b[e]=B[1,e]; b_sigma[e]=B[1,e+2];
  for (j in 1:(NCOEF-1)) {
    b_dim[2*j-2+e]=B[j+1,e];
    b_sigma_dim[2*j-2+e]=B[j+1,e+2];
  }
}
}
