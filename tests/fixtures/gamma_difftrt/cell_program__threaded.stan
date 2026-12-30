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
  // Information constants of the doubly centered coordinates of an R x C grid.
  // counts[r,c] = observations of cell (r,c) in one event. Entry (i,j) is 11 times the
  // sum over cells of counts[r,c] * B_R[r,i]^2 * B_C[c,j]^2, where B_R and B_C are the
  // zero_sum isometries of the rows and of the columns. Returned column-major.
  vector grid_information(matrix counts) {
    int R = rows(counts);
    int C = cols(counts);
    matrix[R-1,C-1] information = 11 * (isometry_squared(R)' * counts * isometry_squared(C));
    for (i in 1:(R-1)) for (j in 1:(C-1))
      if (!(information[i,j]>=0) || is_inf(information[i,j]) || is_nan(information[i,j]))
        reject("Grid information constants must be finite and nonnegative");
    return to_vector(information);
  }
  // Doubly centered R x C grid from (R-1)*(C-1) isometric coordinates (column-major).
  matrix centered_grid(vector h, int R, int C) {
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
  real paired_normal_logdensity(vector x1, vector x2, vector sd, matrix L) {
    int n = rows(x1);
    vector[n] z1 = x1 / sd[1];
    vector[n] z2 = (x2 / sd[2] - L[2,1] * z1) / L[2,2];
    return -0.5 * (dot_self(z1) + dot_self(z2))
      - n * (log(sd[1]) + log(sd[2]) + log(L[2,2]) + log(2 * pi()));
  }
  // Lower factor LC, with LC*LC' the covariance of the vector that the collapsed
  // coefficient prior stacks next to the coefficients: the random part of the person
  // totals of the four columns in the NCOEF design directions (column-major), then the
  // level means of the trial totals, of the occasion effects and of the person-by-trial
  // effects (two events each). Every argument is a lower factor of the covariance of
  // one level; a mean over N levels has that covariance divided by N.
  matrix collapsed_factor(matrix person_L, matrix trial_total_L, matrix occasion_L,
                          matrix person_trial_L, int NCOEF, int NTRL, int NOCC, int NTID) {
    int D = 4*NCOEF;
    matrix[D+6,D+6] LC = rep_matrix(0,D+6,D+6);
    for (e in 1:4) for (f in 1:4)
      LC[((e-1)*NCOEF+1):(e*NCOEF),((f-1)*NCOEF+1):(f*NCOEF)]
        = person_L[e,f]*diag_matrix(rep_vector(1,NCOEF));
    LC[(D+1):(D+2),(D+1):(D+2)] = trial_total_L/sqrt(NTRL);
    LC[(D+3):(D+4),(D+3):(D+4)] = occasion_L/sqrt(NOCC);
    LC[(D+5):(D+6),(D+5):(D+6)] = person_trial_L/sqrt(NTID);
    return LC;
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
if (NOCC < 2 || NSUB < 2 || NTRL < 2)
  reject("The cell coordinates need at least two persons, two occasions and two trial levels");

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

// Full-grid cell of every observation (column-major: occasions are the columns), and the
// number of observations of every person-by-occasion and trial-by-occasion cell, by event.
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
// The data number the two occasion interactions by OID and TO. Here they live on full
// grids, which is the same model only if OID numbers exactly the observed
// person-by-occasion cells and TO the observed trial-by-occasion cells, one to one.
{
  array[NSUB*NOCC] int po_level = rep_array(0, NSUB*NOCC);
  array[NTRL*NOCC] int ot_level = rep_array(0, NTRL*NOCC);
  array[NOID] int po_home = rep_array(0, NOID);
  array[NTO] int ot_home = rep_array(0, NTO);
  for (n in 1:NOBS) {
    if (OID[n] > NOID || TO[n] > NTO)
      reject("An interaction index exceeds its number of levels");
    if (po_level[PO_cell[n]] == 0) po_level[PO_cell[n]] = OID[n];
    if (po_home[OID[n]] == 0) po_home[OID[n]] = PO_cell[n];
    if (ot_level[OT_cell[n]] == 0) ot_level[OT_cell[n]] = TO[n];
    if (ot_home[TO[n]] == 0) ot_home[TO[n]] = OT_cell[n];
    if (po_level[PO_cell[n]] != OID[n] || po_home[OID[n]] != PO_cell[n]
        || ot_level[OT_cell[n]] != TO[n] || ot_home[TO[n]] != OT_cell[n])
      reject("The cell coordinates require OID and TO to number the observed person-by-occasion and trial-by-occasion cells");
  }
}
// Fixed information constants: trial totals and person-by-trial effects in the zero_sum
// coordinates of their levels, the trial-by-occasion grid in its doubly centered
// coordinates, and the person-by-occasion cells themselves (zero for a cell without
// observations).
matrix[NTRL-1,2] cr_trl=facet_information(TRL,meas1,meas2,NTRL);
matrix[NTID-1,2] cr_tid=facet_information(TID,meas1,meas2,NTID);
matrix[N_OT_GRID,2] cr_to=append_col(grid_information(count_ot1),grid_information(count_ot2));
matrix[NSUB,NOCC] info_po1 = 11 * count_po1;
matrix[NSUB,NOCC] info_po2 = 11 * count_po2;
// Zero-sum isometries as explicit matrices: persons (NSUB x NSUB-1), occasions (NOCC x NOCC-1).
matrix[NSUB,NSUB-1] BR = zero_sum(diag_matrix(rep_vector(1,NSUB-1)));
matrix[NOCC,NOCC-1] BC = zero_sum(diag_matrix(rep_vector(1,NOCC-1)));
// Start scale of every SD: a constant origin on the log scale that enters no prior. A block
// with many levels starts at 0.1 over the root of its mean information constant, capped at
// the scale of its prior; there the sampled coordinates are standardized effects and the
// effects themselves are small. The occasion block has few levels and starts at the scale
// of its prior. The person log-SD effects are sampled directly and start at 0.1 at most.
vector[4] sd_id_scale;
vector[2] sd_trl_scale;
vector[2] sd_occ_scale = rep_vector(0.15, 2);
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
  sd_id_scale = [fmin(0.35, 0.1 * inv_sqrt(info_person1)), fmin(0.35, 0.1 * inv_sqrt(info_person2)), fmin(0.5, 0.1), fmin(0.5, 0.1)]';
  sd_oid_scale = [fmin(0.35, 0.1 * inv_sqrt(info_cell1)), fmin(0.35, 0.1 * inv_sqrt(info_cell2))]';
  for (e in 1:2) {
    sd_trl_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_trl[,e])));
    sd_tid_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_tid[,e])));
    sd_to_scale[e] = fmin(0.35, 0.1 * inv_sqrt(mean(cr_to[,e])));
  }
}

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
// Three level means enter the person totals with the intercept column: those of the
// trial totals, of the occasion effects and of the person-by-trial effects (two events each).
matrix[DCOEF,DCOEF+6] M=append_col(diag_matrix(rep_vector(1,DCOEF)),rep_matrix(0,DCOEF,6));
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
for (block_index in 0:2) for (e in 1:2)
  M[((e-1)*NCOEF+1):(e*NCOEF),DCOEF+2*block_index+e]=R[,1];
matrix[DCOEF,DCOEF] LD=diag_matrix(prior_sd);
}
parameters {
// Initial values lie within 0.1 of zero on the unconstrained scale; with the multiplier
// 17.3 the whitened coordinates start with unit variance.
matrix<multiplier=17.3>[NSUB,NOCC] u_po1;  // whitened person-by-occasion cell coordinates, event 1
matrix<multiplier=17.3>[NSUB,NOCC] u_po2;  // event 2
matrix[NSUB,2] S_dev;  // person log residual-SD totals, as deviations from the prior center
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
matrix[NSUB,NOCC] cell_total1;  // person-by-occasion cell totals, event 1 (they include the occasion totals)
matrix[NSUB,NOCC] cell_total2;  // event 2
matrix[NSUB,4] total_person;    // person totals: row means of the cell totals, and the log-SD totals
real cell_log_jacobian=0;       // log |d(cell totals)/d(u)|, summed over persons
{
  // Nominal prior precision of one person's 2*NOCC cells. With S_P the covariance of the
  // person effects of the two events and S_PO that of the person-by-occasion effects,
  //   V = S_P (x) 11' + S_PO (x) I,   so that
  //   V^-1 = S_PO^-1 (x) (I - J/NOCC) + (S_PO + NOCC*S_P)^-1 (x) J/NOCC,   J = 11'.
  matrix[2,2] S_P=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id[1:2],L_id[1:2,1:2]));
  matrix[2,2] S_PO=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));
  matrix[2,2] Winv=inverse_spd(S_PO);
  matrix[2,2] Tinv=inverse_spd(S_PO+NOCC*S_P);
  matrix[2*NOCC,2*NOCC] Vinv;
  Winv=0.5*(Winv+Winv');
  Tinv=0.5*(Tinv+Tinv');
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
    cell_total1[p]=mu_prior_center[1]+y[1:NOCC];
    cell_total2[p]=mu_prior_center[2]+y[(NOCC+1):(2*NOCC)];
    cell_log_jacobian -= sum(log(diagonal(Lp)));
  }
}
total_person=append_col(append_col(cell_total1*rep_vector(1.0/NOCC,NOCC),cell_total2*rep_vector(1.0/NOCC,NOCC)),
  S_dev+rep_matrix(log_sigma_prior_center',NSUB));
}
model {
vector[NOBS] mu = rep_vector(0, NOBS);
// log-linked, per-event person-varying residual SD (NO trial or occasion
// term, so the residual stays a single sigma_e,p per participant per event)
vector[NOBS] sigma = rep_vector(0, NOBS);
vector[NOBS] nu;
real facet_log_prior=0;  // normalized prior of the partially noncentered trial-side coordinates
// 2 x 2 covariance matrices of four of the five non-person blocks (person-by-trial enters
// through its factor), and the sums that the totals carry: trial totals hold the row means
// of the trial-by-occasion grid, occasion totals the column means of both occasion
// interactions.
matrix[2,2] S_trl=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl));
matrix[2,2] S_occ=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_occ,L_occ));
matrix[2,2] S_oid=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));
matrix[2,2] S_to=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to));
matrix[2,2] S_trl_total=S_trl+S_to/NOCC;
matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;
vector[2] sd_trl_total=sqrt(diagonal(S_trl_total));
vector[2] sd_occ_total=sqrt(diagonal(S_occ_total));
matrix[2,2] L_trl_total=corr_factor(S_trl_total);
matrix[2,2] L_occ_total=corr_factor(S_occ_total);
// Person totals: the person block plus, in the two mean columns, the row means of the
// person-by-occasion grid.
matrix[4,4] S_person_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id,L_id));
S_person_total[1:2,1:2] += S_oid/NOCC;
matrix[4,4] person_L=cholesky_decompose(S_person_total);
{
  // Occasion contrasts of every person's cells. Their mean over persons is the zero-sum
  // occasion totals; what differs between persons is the doubly centered grid.
  matrix[NSUB,NOCC-1] K1=cell_total1*BC;
  matrix[NSUB,NOCC-1] K2=cell_total2*BC;
  matrix[NOCC-1,2] h_occ=append_col((rep_row_vector(1.0/NSUB,NSUB)*K1)',(rep_row_vector(1.0/NSUB,NSUB)*K2)');
  matrix[N_PO_GRID,2] H_po=append_col(to_vector(BR'*K1),to_vector(BR'*K2));
  target += paired_normal_logdensity(h_occ[,1],h_occ[,2],sd_occ_total,L_occ_total);
  target += paired_normal_logdensity(H_po[,1],H_po[,2],sd_oid,L_oid);
}
// The cell totals already contain the person total, the occasion total and the remainder.
mu += to_vector(cell_total1)[PO_cell] .* meas1 + to_vector(cell_total2)[PO_cell] .* meas2;
{
  matrix[NTRL-1,3] mapped=facet_partial(w_trl,sd_trl_total,L_trl_total,cr_trl);
  matrix[NTRL,2] d_trl=zero_sum(mapped[,1:2]);  // zero-sum trial totals
  facet_log_prior += sum(mapped[,3]);
  mu += d_trl[TRL, 1] .* meas1 + d_trl[TRL, 2] .* meas2;
}
{
  matrix[NTID-1,3] mapped=facet_partial(w_tid,sd_tid,L_tid,cr_tid);
  matrix[NTID,2] d_tid=zero_sum(mapped[,1:2]);  // zero-sum person-by-trial effects
  facet_log_prior += sum(mapped[,3]);
  mu += d_tid[TID, 1] .* meas1 + d_tid[TID, 2] .* meas2;
}
{
  matrix[N_OT_GRID,3] mapped=facet_partial(w_to,sd_to,L_to,cr_to);
  facet_log_prior += sum(mapped[,3]);
  mu += to_vector(centered_grid(mapped[,1],NTRL,NOCC))[OT_cell] .* meas1
    + to_vector(centered_grid(mapped[,2],NTRL,NOCC))[OT_cell] .* meas2;
}
sigma += total_person[ID, 3] .* meas1 + total_person[ID, 4] .* meas2;
mu = exp(mu);
sigma = exp(sigma);
// moment-match the scaled chi-square to (mean, SD): Var(Y | mu, sigma) = sigma^2
nu = 2 * square(mu ./ sigma);
{
  // Collapsed prior of the person totals in the design directions: the coefficients and
  // the three level means are integrated out.
  matrix[DCOEF+6,DCOEF+6] LC=collapsed_factor(person_L,diag_pre_multiply(sd_trl_total,L_trl_total),
    diag_pre_multiply(sd_occ,L_occ),diag_pre_multiply(sd_tid,L_tid),NCOEF,NTRL,NOCC,NTID);
  matrix[DCOEF,2*DCOEF+6] W=append_col(A*LD,M*LC);
  matrix[NCOEF,4] F=U'*total_person;
  target += multi_normal_cholesky_lpdf(to_vector(F) | A*prior_mean,qr_thin_R(W')');
}
if (NSUB-NCOEF>0) {
  // Person totals in the directions orthogonal to the design.
  matrix[NSUB-NCOEF,4] H_id=Q0'*total_person;
  array[NSUB-NCOEF] row_vector[4] effects;
  for (level in 1:(NSUB-NCOEF)) effects[level]=H_id[level];
  target += multi_normal_cholesky_lpdf(effects | rep_row_vector(0,4),person_L);
}
target += cell_log_jacobian;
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
vector[DCOEF] coefficient_conditional_mean;
matrix[DCOEF,DCOEF] coefficient_conditional_covariance;
vector[4] b_conditional_mean;
matrix[4,4] b_conditional_covariance;
vector[2] b;
vector[2] b_sigma;
vector[KDIM] b_dim;
vector[KDIM] b_sigma_dim;
matrix[NSUB,4] r_id;
matrix[NOCC,2] r_occ;
{
// Covariances of the totals, as in the model block.
matrix[2,2] S_occ=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_occ,L_occ));
matrix[2,2] S_oid=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));
matrix[2,2] S_to=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to));
matrix[2,2] S_trl_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl))+S_to/NOCC;
matrix[2,2] S_occ_total=S_occ+S_oid/NSUB+S_to/NTRL;
matrix[4,4] S_person_total=multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id,L_id));
S_person_total[1:2,1:2] += S_oid/NOCC;
matrix[4,4] person_L=cholesky_decompose(S_person_total);
// Joint conditional draw of the coefficients, of the random part of the person totals
// in the design directions and of the three level means, given the sampled person totals.
matrix[DCOEF+6,DCOEF+6] LC=collapsed_factor(person_L,
  diag_pre_multiply(sqrt(diagonal(S_trl_total)),corr_factor(S_trl_total)),
  diag_pre_multiply(sd_occ,L_occ),diag_pre_multiply(sd_tid,L_tid),NCOEF,NTRL,NOCC,NTID);
matrix[DCOEF,2*DCOEF+6] W=append_col(A*LD,M*LC);
matrix[2*DCOEF+6,2*DCOEF+6] Qjoint=qr_Q(W');
matrix[DCOEF,DCOEF] T=qr_thin_R(W');
matrix[NCOEF,4] F=U'*total_person;
matrix[2*DCOEF+6,DCOEF] Q1=block(Qjoint,1,1,2*DCOEF+6,DCOEF);
matrix[2*DCOEF+6,DCOEF+6] Q2=block(Qjoint,1,DCOEF+1,2*DCOEF+6,DCOEF+6);
vector[2*DCOEF+6] z_mean=Q1*mdivide_left_tri_low(T',to_vector(F)-A*prior_mean);
vector[DCOEF+6] eta;
vector[2*DCOEF+6] z;
vector[DCOEF+6] v;
matrix[DCOEF,DCOEF+6] coefficient_factor=LD*block(Q2,1,1,DCOEF,DCOEF+6);
for (j in 1:(DCOEF+6)) eta[j]=normal_rng(0,1);
z=z_mean+Q2*eta;
B=to_matrix(prior_mean+LD*head(z,DCOEF),NCOEF,4);
v=LC*tail(z,DCOEF+6);  // last six entries: level means of trial totals, occasions, person-by-trial
coefficient_conditional_mean=prior_mean+LD*head(z_mean,DCOEF);
coefficient_conditional_covariance=coefficient_factor*coefficient_factor';
{
  // Person effects. A person total is the coefficient part, the three level means (mean
  // columns only) and a random part. In the log-SD columns the random part is the person
  // effect. In the mean columns it is the person effect plus the mean of that person's
  // occasion interactions, and the split is drawn from its conditional distribution given
  // the whole random part: an unconditional draw of both terms, corrected by the
  // regression of the interaction mean on the gap to the sampled total.
  row_vector[4] level_means=[v[DCOEF+1]+v[DCOEF+3]+v[DCOEF+5],v[DCOEF+2]+v[DCOEF+4]+v[DCOEF+6],0,0];
  matrix[NSUB,4] random_part=total_person-X_person*B-rep_matrix(level_means,NSUB);
  matrix[4,4] effect_L=diag_pre_multiply(sd_id,L_id);
  matrix[2,2] interaction_mean_L=diag_pre_multiply(sd_oid,L_oid)/sqrt(NOCC);
  for (p in 1:NSUB) {
    vector[4] effect;
    vector[2] interaction_mean;
    vector[4] gap;
    for (j in 1:4) effect[j]=normal_rng(0,1);
    for (j in 1:2) interaction_mean[j]=normal_rng(0,1);
    effect=effect_L*effect;
    interaction_mean=interaction_mean_L*interaction_mean;
    gap=random_part[p]'-effect;
    gap[1:2] -= interaction_mean;
    gap=mdivide_right_tri_low(mdivide_left_tri_low(person_L,gap)',person_L)';  // S_person_total^-1 * gap
    interaction_mean += (S_oid/NOCC)*gap[1:2];
    r_id[p,1:2]=random_part[p,1:2]-interaction_mean';
    r_id[p,3:4]=random_part[p,3:4];
  }
}
{
  // Occasion effects. Their level mean comes from the joint draw above. Their zero-sum
  // part is split, row by row in isometric coordinates, from the zero-sum occasion totals,
  // which also carry the column means of the two occasion interactions.
  matrix[2,2] occasion_L=diag_pre_multiply(sd_occ,L_occ);
  matrix[2,2] po_column_L=diag_pre_multiply(sd_oid,L_oid)/sqrt(NSUB);
  matrix[2,2] to_column_L=diag_pre_multiply(sd_to,L_to)/sqrt(NTRL);
  matrix[2,2] total_L=diag_pre_multiply(sqrt(diagonal(S_occ_total)),corr_factor(S_occ_total));
  matrix[NOCC-1,2] h_occ=append_col((rep_row_vector(1.0/NSUB,NSUB)*(cell_total1*BC))',
    (rep_row_vector(1.0/NSUB,NSUB)*(cell_total2*BC))');
  matrix[NOCC-1,2] h_effect;
  for (i in 1:(NOCC-1)) {
    vector[2] effect;
    vector[2] po_column;
    vector[2] to_column;
    vector[2] gap;
    for (j in 1:2) {
      effect[j]=normal_rng(0,1);
      po_column[j]=normal_rng(0,1);
      to_column[j]=normal_rng(0,1);
    }
    effect=occasion_L*effect;
    gap=h_occ[i]'-effect-po_column_L*po_column-to_column_L*to_column;
    gap=mdivide_right_tri_low(mdivide_left_tri_low(total_L,gap)',total_L)';  // S_occ_total^-1 * gap
    h_effect[i]=(effect+S_occ*gap)';
  }
  r_occ=zero_sum(h_effect)+rep_matrix([v[DCOEF+3],v[DCOEF+4]],NOCC);
}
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
// BEGIN joint log likelihood of the scores
// Log density of the transmitted scores given every sampled effect, in total and for each
// event. Likelihood term only: no prior and no Jacobian. The statements below repeat the
// predictor of the model block, in the same order, because the model block variables are
// local to it. No random number is drawn.
real joint_log_lik;
vector[2] joint_log_lik_event = rep_vector(0, 2);
{
  // Covariance of the trial totals, written under another name than in the model block.
  matrix[2,2] trl_joint_cov = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl))
    + multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to))/NOCC;
  vector[2] trl_joint_sd = sqrt(diagonal(trl_joint_cov));
  matrix[2,2] trl_joint_corr = corr_factor(trl_joint_cov);
  vector[NOBS] mu = rep_vector(0, NOBS);
  vector[NOBS] sigma = rep_vector(0, NOBS);
  vector[NOBS] nu;
  mu += to_vector(cell_total1)[PO_cell] .* meas1 + to_vector(cell_total2)[PO_cell] .* meas2;
  {
    matrix[NTRL-1,3] mapped=facet_partial(w_trl,trl_joint_sd,trl_joint_corr,cr_trl);
    matrix[NTRL,2] d_trl=zero_sum(mapped[,1:2]);
    mu += d_trl[TRL, 1] .* meas1 + d_trl[TRL, 2] .* meas2;
  }
  {
    matrix[NTID-1,3] mapped=facet_partial(w_tid,sd_tid,L_tid,cr_tid);
    matrix[NTID,2] d_tid=zero_sum(mapped[,1:2]);
    mu += d_tid[TID, 1] .* meas1 + d_tid[TID, 2] .* meas2;
  }
  {
    matrix[N_OT_GRID,3] mapped=facet_partial(w_to,sd_to,L_to,cr_to);
    mu += to_vector(centered_grid(mapped[,1],NTRL,NOCC))[OT_cell] .* meas1
      + to_vector(centered_grid(mapped[,2],NTRL,NOCC))[OT_cell] .* meas2;
  }
  sigma += total_person[ID, 3] .* meas1 + total_person[ID, 4] .* meas2;
  mu = exp(mu);
  sigma = exp(sigma);
  nu = 2 * square(mu ./ sigma);
  // Shape 0.5 * nu and rate (0.5 * nu) / mu of the Gamma density, as in the likelihood of the
  // model block, one row at a time so that only a running sum is kept per event.
  for (n in 1:NOBS) {
    int row_event = meas1[n] == 1 ? 1 : 2;
    joint_log_lik_event[row_event] += gamma_lpdf(meas[n] | 0.5 * nu[n], (0.5 * nu[n]) / mu[n]);
  }
  joint_log_lik = joint_log_lik_event[1] + joint_log_lik_event[2];
}
// END joint log likelihood of the scores
}
