functions {
  real scaled_chi_square_lpdf(real y, real mu, real nu) {
    if (y <= 0) {
      return negative_infinity();
    }
    return log(nu) - log(mu) + chi_square_lpdf(y * nu / mu | nu);
  }
  real partial_log_lik(array[] int seq_slice, int start, int end,
    vector meas, vector mu, vector nu) {
    real lp = 0;
    for (n in start:end) {
      lp += scaled_chi_square_lpdf(meas[n] | mu[n], nu[n]);
    }
    return lp;
  }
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
  // Symmetric partial noncentering, H=(w+pull*R)*R with R=(Sigma^-1+C)^-1/2. pull is the information times the
  // estimate from the scores, by coordinate and event: at w=0, H is that estimate, drawn toward zero.
  // With a constant residual SD the gamma density has a second maximum for a trial whose scores all lie far
  // above the others. From H=0 a chain could end there.
  // The final column is the NORMALIZED prior on w, including the full
  // transformation Jacobian after cancellation with the Gaussian normalizer.
  // Direct whitening avoids subtracting correlated H values or dividing by L22.
  matrix facet_partial(matrix w, vector sd, matrix L, data matrix information, data matrix pull) {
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
      real w1 = w[i,1]+s11*pull[i,1]+s12*pull[i,2];
      real w2 = w[i,2]+s12*pull[i,1]+s22*pull[i,2];
      real z1 = (w1*(u*(1+a2*square(ell))/root_K+v*ell)
        + w2*v*rho/root_K)/denominator;
      real z2 = (-w1*rho*(u*a2*ell/root_K+v)
        + w2*(v*ell*(1+a1)/root_K+u))/denominator;
      mapped[i,1] = w1*s11+w2*s12;
      mapped[i,2] = w1*s12+w2*s22;
      mapped[i,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());
    }
    return mapped;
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
  // Person-by-trial levels. A level has two effects d, one per event, with prior N(0,S), S = F*F'
  // and F = diag(sd)*L. Its scores act like Gaussian data with information matrix C; the columns
  // of c hold C[1,1], C[1,2] and C[2,2] of every level. level_gain returns the covariance
  // (S^-1+C)^-1 in the same layout. Neither function divides by an SD or by L[2,2].
  matrix level_gain(matrix c, vector sd, matrix L) {
    int J = rows(c);
    matrix[J,3] gain;
    real rho = L[2,1];
    real ell2 = square(L[2,2]);
    vector[J] a11 = c[,1]*square(sd[1]);
    vector[J] a12 = c[,2]*(sd[1]*sd[2]);
    vector[J] a22 = c[,3]*square(sd[2]);
    vector[J] K = 1+a11+2*rho*a12+a22+ell2*(a11 .* a22-square(a12));
    gain[,1] = square(sd[1])*(1+ell2*a22) ./ K;
    gain[,2] = sd[1]*sd[2]*(rho-ell2*a12) ./ K;
    gain[,3] = square(sd[2])*(1+ell2*a11) ./ K;
    return gain;
  }
  // Effects of every level from its coordinates w, for a quadratic log likelihood with linear
  // term v. In z = F^-1*d the prior is N(0,I) and the posterior precision is B = I+F'*C*F = T*T',
  // so z = T'^-1*(w-T^-1*F'*v) and |dz/dw| = det(B)^-1/2. F is upper and T lower triangular, so
  // dd/dw = F*T'^-1 is upper triangular: it tends to fixed values when the scores dominate and to F
  // when the prior does. With a lower F it would rotate as sd and L change. Columns 1 and 2 return d.
  // Column 3 is the log prior density of d plus log |dd/dw|, all constants included.
  matrix level_effects(matrix w, matrix v, matrix c, vector sd, matrix L) {
    int J = rows(w);
    matrix[J,3] out;
    real rho = L[2,1];
    real ell = L[2,2];
    vector[J] a11 = c[,1]*square(sd[1]);
    vector[J] a12 = c[,2]*(sd[1]*sd[2]);
    vector[J] a22 = c[,3]*square(sd[2]);
    vector[J] K = 1+a11+2*rho*a12+a22+square(ell)*(a11 .* a22-square(a12));
    vector[J] T11 = sqrt(1+square(ell)*a11);
    vector[J] T21 = ell*(rho*a11+a12) ./ T11;
    vector[J] T22 = sqrt(K) ./ T11;
    vector[J] h1 = ell*sd[1]*v[,1] ./ T11;
    vector[J] z2 = (w[,2]-(rho*sd[1]*v[,1]+sd[2]*v[,2]-T21 .* h1) ./ T22) ./ T22;
    vector[J] z1 = (w[,1]-h1-T21 .* z2) ./ T11;
    out[,1] = sd[1]*(ell*z1+rho*z2);
    out[,2] = sd[2]*z2;
    out[,3] = -0.5*(square(z1)+square(z2)+log(K))-log(2*pi());
    return out;
  }
  // Information of the levels when the two scores of a pair have residual correlation rho.
  matrix level_information(data matrix info, real rho) {
    return append_col(append_col(info[,1],-rho*info[,2]),info[,3])/(1-square(rho));
  }
  // Vectors with K components of event 1 followed by the same K components of event 2. The
  // components are independent a priori, the two events of component k have the upper covariance
  // factor [a[k,1],a[k,2]; 0,a[k,3]], so F = [diag(a[,1]),diag(a[,2]); 0,diag(a[,3])] is a factor
  // of the whole covariance. Component 1 has its own factor, all others share one. Entries after
  // the first 2K (slopes, in units of their prior SD) have the identity as their factor.
  // event_factor returns the three entries for SDs sd and the lower correlation factor L.
  row_vector event_factor(vector sd, matrix L) {
    return [sd[1]*L[2,2],sd[1]*L[2,1],sd[2]];
  }
  matrix pair_factor(row_vector first, row_vector other, int K) {
    matrix[K,3] a = rep_matrix(other,K);
    a[1] = first;
    return a;
  }
  matrix factor_transpose_times(matrix a, matrix C) {
    int K = rows(a);
    matrix[rows(C),cols(C)] out = C;
    out[1:K] = diag_pre_multiply(a[,1],C[1:K]);
    out[(K+1):(2*K)] = diag_pre_multiply(a[,2],C[1:K])+diag_pre_multiply(a[,3],C[(K+1):(2*K)]);
    return out;
  }
  vector factor_times(matrix a, vector z) {
    int K = rows(a);
    vector[rows(z)] out = z;
    out[1:K] = a[,1] .* z[1:K]+a[,2] .* z[(K+1):(2*K)];
    out[(K+1):(2*K)] = a[,3] .* z[(K+1):(2*K)];
    return out;
  }
  // Lower factor T of I+F'*C*F, given F'*C: the posterior precision of z when F*z has prior
  // z ~ N(0,I) and the scores act like Gaussian data with information C about F*z.
  matrix whitening(matrix a, matrix FC) {
    matrix[rows(FC),rows(FC)] B = factor_transpose_times(a,FC');
    return cholesky_decompose(add_diag(0.5*(B+B'),1));
  }
  // Rows that hold a score.
  array[] int rows_with(vector seen) {
    array[num_elements(seen)] int at;
    int k = 0;
    for (n in 1:num_elements(seen)) if (seen[n] == 1) { k += 1; at[k] = n; }
    return at[1:k];
  }
  // Gamma shape of every score at log means u. With a constant SD the shape goes with the squared mean, and
  // log_cv belongs to the mean of the participant's log means; otherwise it is the log CV of all scores.
  vector score_shape(vector u, vector log_cv, array[] int person, int constant_sd) {
    int N = num_elements(u);
    vector[N] x = -2*log_cv[person];
    if (constant_sd == 1) {
      int P = num_elements(log_cv);
      vector[P] total = rep_vector(0,P);
      vector[P] count = rep_vector(0,P);
      for (n in 1:N) { total[person[n]] += u[n]; count[person[n]] += 1; }
      for (n in 1:N) x[n] += 2*(u[n]-total[person[n]]/count[person[n]]);
    }
    return exp(fmin(fmax(x,-9),16));
  }
  // y/m-1 of every score for the log mean u, at most 5 residual SDs so that no outlier moves a center far.
  vector score_deviation(vector y, vector u, vector shape) {
    return fmin(y .* exp(-u)-1,5*inv_sqrt(shape));
  }
  // Approximate mode of the effects of one event, from its scores y. The log mean of score n is the sum of
  // effect[place[n]]: occasion, participant, trial, cell, trial by occasion, person by trial, with the levels of the
  // six facets stored one after another (sizes). Every sweep takes a scoring step per facet and re-estimates
  // the facet's precision, then takes two steps on the log CV of the participants, from the gamma score equation in
  // which each score counts with its share of residual degrees of freedom. Returned one after another: effects,
  // precisions of the facets, log CVs, the estimates of the log CVs from the scores alone, and their information.
  // The result enters no density. It only places and scales the coordinates.
  vector effect_mode(vector y, array[,] int place, array[] int sizes, row_vector origin, int constant_sd,
                     real prior_log_cv) {
    int N = num_elements(y);
    int O = sizes[1];
    int P = sizes[2];
    int R = sizes[3];
    int L = sizes[6];
    int M = sum(sizes);
    array[6] int start;
    array[N] int person;
    array[L] int level_person = rep_array(1,L);
    array[L] int level_trial = rep_array(1,L);
    vector[M] effect = rep_vector(0,M);
    vector[P] log_cv = rep_vector(prior_log_cv,P);
    vector[P] log_cv_score;
    vector[P] log_cv_info;
    vector[6] precision = [0,4,10,10,10,10]';
    vector[6] own = [1,1-1.0/P,1-1.0/R,(1-1.0/P)*(1-1.0/O),(1-1.0/R)*(1-1.0/O),(1-1.0/P)*(1-1.0/R)]';
    vector[N] share;
    real mean_cv = prior_log_cv;
    real precision_cv = 4;
    start[1] = 0;
    for (f in 2:6) start[f] = start[f-1]+sizes[f-1];
    for (n in 1:N) {
      person[n] = place[n,2]-start[2];
      level_person[place[n,6]-start[6]] = person[n];
      level_trial[place[n,6]-start[6]] = place[n,3]-start[3];
    }
    effect[1:O] = origin';
    for (sweep in 1:10) {
      if (sweep > 1) {
        // The means of an interaction move to the facets above it. No log mean changes.
        matrix[P,O] cell = to_matrix(segment(effect,start[4]+1,P*O),P,O);
        matrix[R,O] grid = to_matrix(segment(effect,start[5]+1,R*O),R,O);
        vector[L] level = segment(effect,start[6]+1,L);
        vector[P] by_person = cell*rep_vector(1.0/O,O);
        vector[R] by_trial = grid*rep_vector(1.0/O,O);
        vector[R] level_total = rep_vector(0,R);
        vector[R] level_count = rep_vector(1e-9,R);
        cell -= rep_matrix(by_person,O);
        grid -= rep_matrix(by_trial,O);
        for (l in 1:L) { level_total[level_trial[l]] += level[l]; level_count[level_trial[l]] += 1; }
        level_total ./= level_count;
        by_trial += level_total;
        effect[(start[6]+1):M] = level-level_total[level_trial];
        for (o in 1:O) {
          effect[o] += mean(cell[,o])+mean(grid[,o]);
          cell[,o] -= mean(cell[,o]);
          grid[,o] -= mean(grid[,o]);
        }
        by_person += segment(effect,start[2]+1,P);
        by_trial += segment(effect,start[3]+1,R);
        effect[1:O] += mean(by_person)+mean(by_trial);
        effect[(start[2]+1):start[4]] = append_row(by_person-mean(by_person),by_trial-mean(by_trial));
        effect[(start[4]+1):start[6]] = append_row(to_vector(cell),to_vector(grid));
      }
      share = rep_vector(1,N);
      for (f in 1:6) {
        vector[N] u;
        vector[N] shape;
        vector[N] deviation;
        vector[M] score = rep_vector(0,M);
        vector[M] info = rep_vector(0,M);
        real df = 2;
        real ss = df*square(0.35);
        for (n in 1:N) u[n] = sum(effect[place[n]]);
        shape = score_shape(u,log_cv,person,constant_sd);
        deviation = score_deviation(y,u,shape);
        for (n in 1:N) {
          score[place[n,f]] += shape[n]*deviation[n];
          info[place[n,f]] += shape[n];
        }
        for (m in (start[f]+1):(start[f]+sizes[f])) if (info[m] > 0) {
          effect[m] += fmax(-1,fmin(1,(score[m]-precision[f]*effect[m])/(info[m]+precision[f])));
          ss += square(effect[m]);
          df += info[m]/(info[m]+precision[f]);
        }
        // Degrees of freedom over sum of squares. Two pseudo levels with an SD of 0.35 keep it finite.
        if (f > 1) precision[f] = df/ss;
        for (n in 1:N) share[n] -= own[f]*shape[n]/(info[place[n,f]]+precision[f]);
      }
      share = fmax(share,0.05);
      for (step in 1:3) {
        vector[N] u;
        vector[N] shape;
        log_cv_score = rep_vector(0,P);
        log_cv_info = rep_vector(0,P);
        for (n in 1:N) u[n] = sum(effect[place[n]]);
        shape = score_shape(u,log_cv,person,constant_sd);
        for (n in 1:N) {
          real log_r = log(y[n])-u[n];
          log_cv_score[person[n]] += 2*shape[n]*(fmin(50,expm1(log_r)-log_r)-share[n]*(log(shape[n])-digamma(shape[n])));
          log_cv_info[person[n]] += 4*share[n]*(square(shape[n])*trigamma(shape[n])-shape[n]);
        }
        if (step < 3) {
          log_cv += fmax(-0.7,fmin(0.7,(log_cv_score-(log_cv-mean_cv)*precision_cv) ./ (log_cv_info+precision_cv)));
          log_cv = fmax(prior_log_cv-4,fmin(prior_log_cv+4,log_cv));
          // The spread of the participants, with two pseudo participants at an SD of 0.5.
          mean_cv = (precision_cv*sum(log_cv)+4*prior_log_cv)/(P*precision_cv+4);
          precision_cv = (sum(log_cv_info ./ (log_cv_info+precision_cv))+2)/(dot_self(log_cv-mean_cv)+2*square(0.5));
        }
      }
    }
    return append_row(append_row(append_row(effect,precision),log_cv),
                      append_row(log_cv+fmax(-2,fmin(2,log_cv_score ./ fmax(log_cv_info,1e-9))),log_cv_info));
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
vector[NOBS] ev1 = meas1;  // event indicators of the long format
vector[NOBS] ev2 = meas2;
vector[NOBS] y1 = meas .* meas1;
vector[NOBS] y2 = meas .* meas2;
// Full-grid cell of every row (occasions are the columns) and counts by event.
array[NOBS] int PO_cell;
array[NOBS] int OT_cell;
matrix[NSUB,NOCC] count_po1 = rep_matrix(0,NSUB,NOCC);
matrix[NSUB,NOCC] count_po2 = rep_matrix(0,NSUB,NOCC);
matrix[NTRL,NOCC] count_ot1 = rep_matrix(0,NTRL,NOCC);
matrix[NTRL,NOCC] count_ot2 = rep_matrix(0,NTRL,NOCC);
for (n in 1:NOBS) {
  PO_cell[n] = (OCC[n]-1)*NSUB + ID[n];
  OT_cell[n] = (OCC[n]-1)*NTRL + TRL[n];
  count_po1[ID[n],OCC[n]] += ev1[n];
  count_po2[ID[n],OCC[n]] += ev2[n];
  count_ot1[TRL[n],OCC[n]] += ev1[n];
  count_ot2[TRL[n],OCC[n]] += ev2[n];
}
int N_OT_GRID = (NTRL-1)*(NOCC-1);
// The two occasion interactions live on full grids here. That is the same model
// only if OID and TO number the observed cells one to one.
{
  array[NSUB*NOCC] int po_level = rep_array(0, NSUB*NOCC);
  array[NTRL*NOCC] int ot_level = rep_array(0, NTRL*NOCC);
  array[NOID] int po_home = rep_array(0, NOID);
  array[NTO] int ot_home = rep_array(0, NTO);
  for (n in 1:NOBS) {
    if (po_level[PO_cell[n]] == 0) po_level[PO_cell[n]] = OID[n];
    if (po_home[OID[n]] == 0) po_home[OID[n]] = PO_cell[n];
    if (ot_level[OT_cell[n]] == 0) ot_level[OT_cell[n]] = TO[n];
    if (ot_home[TO[n]] == 0) ot_home[TO[n]] = OT_cell[n];
    if (po_level[PO_cell[n]] != OID[n] || po_home[OID[n]] != PO_cell[n]
        || ot_level[OT_cell[n]] != TO[n] || ot_home[TO[n]] != OT_cell[n])
      reject("OID and TO must number the observed cells one to one");
  }
}
// Person-by-trial levels in order of participant: rows first_level[p] to
// first_level[p]+n_level[p]-1 belong to participant p; TID_row is the row of every score.
array[NOBS] int TID_row;
array[NTID] int level_person;
array[NTID] int level_trial;
array[NSUB] int first_level;
array[NSUB] int n_level = rep_array(0, NSUB);
{
  array[NTID] int person = rep_array(0, NTID);
  array[NTID] int trial = rep_array(0, NTID);
  array[NTID] int row;
  array[NSUB,NTRL] int home = rep_array(0, NSUB, NTRL);
  array[NSUB] int next;
  for (n in 1:NOBS) {
    if (home[ID[n],TRL[n]] == 0) { home[ID[n],TRL[n]] = TID[n]; n_level[ID[n]] += 1; }
    if (person[TID[n]] == 0) { person[TID[n]] = ID[n]; trial[TID[n]] = TRL[n]; }
    if (home[ID[n],TRL[n]] != TID[n] || person[TID[n]] != ID[n] || trial[TID[n]] != TRL[n])
      reject("TID must number the observed person-by-trial pairs one to one");
  }
  if (min(person) == 0) reject("Every person-by-trial level needs a score");
  first_level[1] = 1;
  for (p in 2:NSUB) first_level[p] = first_level[p-1]+n_level[p-1];
  next = first_level;
  for (t in 1:NTID) {
    row[t] = next[person[t]];
    next[person[t]] += 1;
    level_person[row[t]] = person[t];
    level_trial[row[t]] = trial[t];
  }
  for (n in 1:NOBS) TID_row[n] = row[TID[n]];
}
// Fixed information constants of the trial contrasts (11 per score).
matrix[NTRL-1,2] cr_trl = facet_information(TRL,ev1,ev2,NTRL);
matrix[N_OT_GRID,2] cr_to = append_col(grid_information(count_ot1),grid_information(count_ot2));
// Orthonormal basis of the occasions: the constant first, then the zero-sum contrasts. The
// cells of a participant are drawn in this basis, where the person effects touch component 1 only.
matrix[NOCC,NOCC] occasion_basis = append_col(rep_vector(inv_sqrt(NOCC),NOCC),zero_sum(diag_matrix(rep_vector(1,NOCC-1))));
// Log mean score of each occasion, by event.
row_vector[NOCC] origin1;
row_vector[NOCC] origin2;
// An occasion without a score of an event takes the origin of the whole event.
for (o in 1:NOCC) {
  real s1 = 0; real s2 = 0;
  for (n in 1:NOBS) if (OCC[n] == o) { s1 += y1[n]; s2 += y2[n]; }
  origin1[o] = sum(count_po1[,o]) > 0 ? log(s1 / sum(count_po1[,o])) : log(sum(y1) / sum(ev1));
  origin2[o] = sum(count_po2[,o]) > 0 ? log(s2 / sum(count_po2[,o])) : log(sum(y2) / sum(ev2));
}
// Moderators, one row per participant. Xdim holds two columns per moderator, one for each event.
int N_MOD = KDIM/2;
matrix[NSUB,N_MOD] x_person;
{
  matrix[NOBS,KDIM] Xdim = to_matrix(Xdim_vec, NOBS, KDIM);
  array[NSUB,2] int first_row = rep_array(0, NSUB, 2);
  if (KDIM != 2 && KDIM != 6) reject("The person design needs one moderator, or two with their product");
  for (n in 1:NOBS) {
    int e = ev1[n] == 1 ? 1 : 2;
    if (X[n,1] != ev1[n] || X[n,2] != ev2[n] || ev1[n]+ev2[n] != 1) reject("The intercept design must be one-hot by event");
    if (first_row[ID[n],e] == 0) first_row[ID[n],e] = n;
    if (max(abs(Xdim[n]-Xdim[first_row[ID[n],e]])) != 0) reject("The moderators must be constant within a participant");
  }
  for (p in 1:NSUB) {
    if (min(first_row[p]) == 0) reject("Every participant needs scores of both events");
    for (j in 1:N_MOD) {
      if (Xdim[first_row[p,1],2*j] != 0 || Xdim[first_row[p,2],2*j-1] != 0
          || Xdim[first_row[p,1],2*j-1] != Xdim[first_row[p,2],2*j])
        reject("The moderators must be common to both events and stored event by event");
      x_person[p,j] = Xdim[first_row[p,1],2*j-1];
    }
  }
}
// Effect of the slopes of the log mean, in units of their prior SD, on the cells of a participant.
array[NSUB] matrix[2*NOCC,2*N_MOD] slope_design = rep_array(rep_matrix(0,2*NOCC,2*N_MOD),NSUB);
for (p in 1:NSUB) {
  slope_design[p][1,1:N_MOD] = 0.5*sqrt(NOCC)*x_person[p];
  slope_design[p][NOCC+1,(N_MOD+1):(2*N_MOD)] = 0.5*sqrt(NOCC)*x_person[p];
}
// Design of the log residual SDs, and the prior SDs of its coefficients.
matrix[NSUB,N_MOD+1] disp_design = append_col(rep_vector(1,NSUB),x_person);
vector[N_MOD+1] disp_prior_sd = append_row(0.5,rep_vector(0.25,N_MOD));
// Constants of the coordinates, from the scores alone. effect_mode() finds approximate modes of all
// effects and of the participants' dispersions. Around them the log likelihood is treated as quadratic:
// a score y with fitted mean m acts like an observation log(m)+y/m-1 of its log mean, with its gamma shape
// as precision. The precision is averaged over the scores of a participant and event. The two scores of
// a pair keep their residual correlation. A poor constant slows the sampler and changes no density.
matrix[NSUB,2] info_score;                    // precision per score, by participant and event
// Person log dispersions: estimates from the scores (log SDs, relative to the participant's mean log score mean)
// and their information, by participant (events 1,1; 1,2; 2,2).
matrix[NSUB,2] disp_center;
matrix[NSUB,3] disp_info = rep_matrix(0,NSUB,3);
array[2] matrix[NSUB,NOCC] cell_center;       // log mean score of a cell
array[2] matrix[NTRL,NOCC] trial_center;      // effect of trial and trial by occasion, from the scores alone
array[2] matrix[NTRL,NOCC] grid_info = rep_array(rep_matrix(0,NTRL,NOCC),2);     // its precision
matrix[NTRL,2] trial_info = rep_matrix(0,NTRL,2);  // precision of a trial, beyond its person-by-trial effects
array[2] vector[NTID] level_root;             // sqrt(info_score) of the participant of a level
matrix[5,2] facet_sd;                         // size (SD) of the effects: participant, trial, cell, trial by occasion, person by trial
array[2] matrix[NTID,NOCC] level_weight = rep_array(rep_matrix(0,NTID,NOCC),2);  // root * count
array[2] matrix[NTID,NOCC] level_score = rep_array(rep_matrix(0,NTID,NOCC),2);   // root * sum of deviations
{
  array[2] vector[NOBS] y = {y1, y2};
  array[2] vector[NOBS] seen = {ev1, ev2};
  array[2] row_vector[NOCC] origin = {origin1, origin2};
  array[6] int sizes = {NOCC, NSUB, NTRL, NSUB*NOCC, NTRL*NOCC, NTID};
  array[6] int start;
  array[NOBS,6] int place;
  int M = sum(sizes);
  start[1] = 0;
  for (f in 2:6) start[f] = start[f-1]+sizes[f-1];
  for (n in 1:NOBS)
    place[n] = {OCC[n], start[2]+ID[n], start[3]+TRL[n], start[4]+PO_cell[n], start[5]+OT_cell[n], start[6]+TID_row[n]};
  for (e in 1:2) {
    int N = num_elements(rows_with(seen[e]));
    array[N] int at = rows_with(seen[e]);
    vector[M+6+3*NSUB] found = effect_mode(y[e][at],place[at],sizes,origin[e],1,log_sigma_prior_center[e] - mu_prior_center[e]);
    vector[M] effect = head(found,M);
    vector[NSUB] log_cv = segment(found,M+7,NSUB);
    real level_precision = found[M+6];
    vector[N] u;
    vector[N] shape;
    vector[N] deviation;
    vector[NSUB] count = rep_vector(0,NSUB);
    vector[NTID] level_shape = rep_vector(0,NTID);
    matrix[NTRL,NOCC] score = rep_matrix(0,NTRL,NOCC);
    vector[NSUB] level_part = rep_vector(0,NSUB);
    for (f in 1:5) facet_sd[f,e] = inv_sqrt(found[M+f+1]);
    for (k in 1:N) u[k] = sum(effect[place[at[k]]]);
    shape = score_shape(u,log_cv,ID[at],1);
    deviation = u+score_deviation(y[e][at],u,shape);
    info_score[,e] = rep_vector(0,NSUB);
    cell_center[e] = rep_matrix(effect[1:NOCC]',NSUB)+rep_matrix(segment(effect,start[2]+1,NSUB),NOCC)
      +to_matrix(segment(effect,start[4]+1,NSUB*NOCC),NSUB,NOCC);
    trial_center[e] = rep_matrix(segment(effect,start[3]+1,NTRL),NOCC)+to_matrix(segment(effect,start[5]+1,NTRL*NOCC),NTRL,NOCC);
    for (k in 1:N) {
      int n = at[k];
      deviation[k] -= cell_center[e][ID[n],OCC[n]];
      info_score[ID[n],e] += shape[k];
      count[ID[n]] += 1;
      level_shape[TID_row[n]] += shape[k];
      score[TRL[n],OCC[n]] += shape[k]*deviation[k];
      grid_info[e][TRL[n],OCC[n]] += shape[k];
    }
    for (p in 1:NSUB) info_score[p,e] = count[p] > 0 ? info_score[p,e]/count[p] : exp(-2*log_cv[p]);
    for (i in 1:NTRL) for (o in 1:NOCC) if (grid_info[e][i,o] > 0) trial_center[e][i,o] = score[i,o]/grid_info[e][i,o];
    for (t in 1:NTID) trial_info[level_trial[t],e] += level_shape[t]/(1+level_shape[t]/level_precision);
    level_root[e] = sqrt(info_score[level_person,e]);
    for (k in 1:N) {
      int n = at[k];
      level_weight[e][TID_row[n],OCC[n]] += level_root[e][TID_row[n]];
      level_score[e][TID_row[n],OCC[n]] += level_root[e][TID_row[n]]*(deviation[k]-trial_center[e][TRL[n],OCC[n]]);
    }
    for (n in at) level_part[ID[n]] += effect[start[6]+TID_row[n]];
    for (p in 1:NSUB) if (count[p] > 0) level_part[p] /= count[p];
    disp_center[,e] = segment(found,M+7+NSUB,NSUB)+level_part;
    disp_info[,2*e-1] = segment(found,M+7+2*NSUB,NSUB);
  }
}
// Linear terms of the trial contrasts and of the trial-by-occasion contrasts: information times estimate.
matrix[NTRL-1,2] pull_trl;
matrix[N_OT_GRID,2] pull_to;
{
  matrix[NTRL,NTRL-1] by_trial = zero_sum(diag_matrix(rep_vector(1,NTRL-1)));
  matrix[NOCC,NOCC-1] by_occasion = zero_sum(diag_matrix(rep_vector(1,NOCC-1)));
  for (e in 1:2) {
    pull_trl[,e] = cr_trl[,e] .* (by_trial'*(trial_center[e]*rep_vector(1.0/NOCC,NOCC)));
    pull_to[,e] = cr_to[,e] .* to_vector(by_trial'*trial_center[e]*by_occasion);
  }
}
// Information of a level (events 1,1; 1,2 for the pairs; 2,2) and, in the occasion basis, the
// information of the cells of a participant and the products of level_weight that make up what
// they lose to the person-by-trial effects (column-major NOCC x NOCC matrices).
matrix[NTID,3] level_info;
array[3] matrix[NTID,NOCC*NOCC] level_pair;
array[3] matrix[NSUB,NOCC*NOCC] cell_info;
level_info[,1] = level_root[1] .* (level_weight[1]*rep_vector(1,NOCC));
level_info[,2] = rep_vector(0,NTID);
level_info[,3] = level_root[2] .* (level_weight[2]*rep_vector(1,NOCC));
{
  array[2] matrix[NTID,NOCC] turned = {level_weight[1]*occasion_basis, level_weight[2]*occasion_basis};
  matrix[NSUB,NOCC] info_po1 = diag_pre_multiply(info_score[,1],count_po1);
  matrix[NSUB,NOCC] info_po2 = diag_pre_multiply(info_score[,2],count_po2);
  matrix[NSUB,NOCC] info_po12 = rep_matrix(0,NSUB,NOCC);
  for (r in 1:NOCC) for (o in 1:NOCC) {
    int entry = (r-1)*NOCC+o;
    vector[NOCC] both = occasion_basis[,o] .* occasion_basis[,r];
    level_pair[1][,entry] = turned[1][,o] .* turned[1][,r];
    level_pair[2][,entry] = turned[1][,o] .* turned[2][,r];
    level_pair[3][,entry] = turned[2][,o] .* turned[2][,r];
    cell_info[1][,entry] = info_po1*both;
    cell_info[2][,entry] = info_po12*both;
    cell_info[3][,entry] = info_po2*both;
  }
}
// Cell centers minus the prior mean of the intercepts, in the occasion basis.
matrix[NSUB,2*NOCC] center = append_col((cell_center[1]-mu_prior_center[1])*occasion_basis,(cell_center[2]-mu_prior_center[2])*occasion_basis);
// Start scales of the SDs: constants on the log scale that enter no prior. Those of the participants, trials,
// cells, trials by occasion and persons by trial are the sizes of these effects in the scores (effect_mode).
// From SDs far below them, chains could count the person-by-trial differences of scores with little noise as
// noise for hundreds of iterations or more.
vector[4] sd_id_scale;
vector[2] sd_trl_scale;
vector[2] sd_occ_scale = rep_vector(0.15, 2);
vector[2] sd_tid_scale;
vector[2] sd_oid_scale;
vector[2] sd_to_scale;
{
  sd_id_scale[1:2] = facet_sd[1]';
  sd_id_scale[3] = fmin(0.5, 0.1); sd_id_scale[4] = fmin(0.5, 0.1);
  sd_oid_scale = facet_sd[3]';
  for (e in 1:2) {
    // A facet with one level has no contrast coordinates; its SD starts at the prior scale.
    sd_trl_scale[e] = NTRL > 1 ? facet_sd[2,e] : 0.35;
    sd_tid_scale[e] = facet_sd[5,e];
    sd_to_scale[e] = N_OT_GRID > 0 ? facet_sd[4,e] : 0.35;
  }
}
// Share of every cell, and of every level and occasion, in the scores of a participant and event.
matrix[NSUB,NOCC] share_po1 = rep_matrix(1.0/NOCC,NSUB,NOCC);
matrix[NSUB,NOCC] share_po2 = rep_matrix(1.0/NOCC,NSUB,NOCC);
matrix[NTID,NOCC] level_share1 = rep_matrix(0,NTID,NOCC);
matrix[NTID,NOCC] level_share2 = rep_matrix(0,NTID,NOCC);
for (p in 1:NSUB) {
  if (sum(count_po1[p]) > 0) share_po1[p] = count_po1[p]/sum(count_po1[p]);
  if (sum(count_po2[p]) > 0) share_po2[p] = count_po2[p]/sum(count_po2[p]);
}
for (n in 1:NOBS) {
  if (ev1[n] == 1) level_share1[TID_row[n],OCC[n]] += 1.0/sum(count_po1[ID[n]]);
  if (ev2[n] == 1) level_share2[TID_row[n],OCC[n]] += 1.0/sum(count_po2[ID[n]]);
}
}
parameters {
// Initial values lie within 0.1 of zero on the unconstrained scale; with the
// multiplier 17.3 the whitened coordinates start with unit variance.
vector<multiplier=17.3>[2*(NOCC+N_MOD)] w_pop;  // population coordinates: cells of both events, then slopes
matrix<multiplier=17.3>[NSUB,NOCC] u_po1;  // person-by-occasion cell coordinates, event 1
matrix<multiplier=17.3>[NSUB,NOCC] u_po2;  // event 2
matrix<multiplier=17.3>[N_MOD+1,2] w_disp_mean;  // coordinates of the intercepts and slopes of the log dispersions
matrix<multiplier=17.3>[NSUB,2] w_disp;  // person log-dispersion coordinates
vector<lower=0>[4] sd_id_unit;
cholesky_factor_corr[4] L_id;
vector<lower=0>[2] sd_trl_unit;
matrix<multiplier=17.3>[NTRL-1,2] w_trl;
cholesky_factor_corr[2] L_trl;
vector<lower=0>[2] sd_occ_unit;
cholesky_factor_corr[2] L_occ;
vector<lower=0>[2] sd_tid_unit;
matrix<multiplier=17.3>[NTID,2] w_tid;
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
matrix[NTRL,NOCC] trial_cell1;  // trial contrasts plus trial-by-occasion contrasts, event 1
matrix[NTRL,NOCC] trial_cell2;  // event 2
vector[2] level_total;          // population mean of the cells at moderators of zero: intercept plus level means
matrix[NOCC-1,2] occasion_contrast;  // contrasts between the occasions of the population mean
vector[2] b_sigma;
matrix[N_MOD,2] mean_slope;     // slopes of the log means
matrix[N_MOD,2] sd_slope;       // slopes of the log residual SDs
matrix[NSUB,NOCC] cell_total1;  // person-by-occasion cell totals, event 1
matrix[NSUB,NOCC] cell_total2;  // event 2
matrix[NSUB,4] total_person;  // row means of the cell totals; person log-dispersion totals
real coordinate_log_density = 0;  // log prior of all these effects plus log |d(effects)/d(coordinates)|
{
  matrix[2,2] S_trl = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_trl,L_trl));
  matrix[2,2] S_occ = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_occ,L_occ));
  matrix[2,2] S_oid = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_oid,L_oid));
  matrix[2,2] S_to = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_to,L_to));
  // Trial contrasts: totals of a trial hold the row means of the trial-by-occasion grid.
  matrix[2,2] S_T = S_trl+S_to/NOCC;
  matrix[NTRL-1,3] mapped_trl = facet_partial(w_trl,sqrt(diagonal(S_T)),corr_factor(S_T),cr_trl,pull_trl);
  matrix[N_OT_GRID,3] mapped_to = facet_partial(w_to,sd_to,L_to,cr_to,pull_to);
  matrix[NTRL,2] d_trl = zero_sum(mapped_trl[,1:2]);
  // Prior of the population cells in the occasion basis: component 1 is sqrt(NOCC) times
  // the intercept plus the level means; the contrasts hold occasion effects and the column means
  // of the trial-by-occasion grid.
  matrix[2,2] S_mean = add_diag(S_T/NTRL+S_occ/NOCC,square(0.5));
  matrix[2,2] S_contrast = S_occ+S_to/NTRL;
  matrix[NOCC,3] pop_factor = pair_factor(sqrt(NOCC)*event_factor(sqrt(diagonal(S_mean)),corr_factor(S_mean)),event_factor(sqrt(diagonal(S_contrast)),corr_factor(S_contrast)),NOCC);
  // Prior of a participant around them: person effects and the row means of the
  // person-by-occasion grid in component 1, person-by-occasion effects in all contrasts.
  matrix[4,4] S_person = multiply_lower_tri_self_transpose(diag_pre_multiply(sd_id,L_id));
  matrix[4,4] person_L;  // factor of S_person with the events in reverse order: upper within a pair
  array[4] int swap = {2,1,4,3};
  matrix[NOCC,3] cell_factor;
  // Person-by-trial effects, given trial contrasts and cells: their covariance (gain), the linear
  // terms of the log likelihood by occasion (z, with the pair correlation m), and what
  // remains of both for the cells.
  real rho = 0;  // residual correlation of a pair (unpaired scores)
  real k = 1/(1-square(rho));
  matrix[NTID,3] gain = level_gain(level_information(level_info,rho),sd_tid,L_tid);
  vector[NTID] e11 = square(level_root[1]) .* gain[,1];
  vector[NTID] e12 = level_root[1] .* level_root[2] .* gain[,2];
  vector[NTID] e22 = square(level_root[2]) .* gain[,3];
  vector[NTID] q11 = square(k)*(e11-2*rho*e12+square(rho)*e22);
  vector[NTID] q12 = square(k)*((1+square(rho))*e12-rho*(e11+e22));
  vector[NTID] q22 = square(k)*(e22-2*rho*e12+square(rho)*e11);
  matrix[NTID,2*NOCC] linear;
  int N_POP = rows(w_pop);
  matrix[N_POP,N_POP+1] info_pop = rep_matrix(0,N_POP,N_POP+1);
  vector[N_POP] population;
  array[NSUB] matrix[2*NOCC,2*NOCC] T;
  array[NSUB] matrix[2*NOCC,2*NOCC+1] G;
  matrix[NSUB,2*NOCC] cell;
  matrix[NSUB,2] z_mean;
  trial_cell1 = rep_matrix(d_trl[,1],NOCC)+centered_grid(mapped_to[,1],NTRL,NOCC);
  trial_cell2 = rep_matrix(d_trl[,2],NOCC)+centered_grid(mapped_to[,2],NTRL,NOCC);
  coordinate_log_density += sum(mapped_trl[,3])+sum(mapped_to[,3]);
  S_person[1:2,1:2] += S_oid/NOCC;
  person_L = cholesky_decompose(S_person[swap,swap])[swap,swap];
  cell_factor = pair_factor(sqrt(NOCC)*[person_L[1,1],person_L[1,2],person_L[2,2]],event_factor(sd_oid,L_oid),NOCC);
  {
    matrix[NTRL,NOCC] trial_dev1 = trial_cell1-trial_center[1];
    matrix[NTRL,NOCC] trial_dev2 = trial_cell2-trial_center[2];
    matrix[NTID,NOCC] z1 = level_weight[1] .* trial_dev1[level_trial]-level_score[1];
    matrix[NTID,NOCC] z2 = level_weight[2] .* trial_dev2[level_trial]-level_score[2];
    matrix[NTID,NOCC] m1 = k*(z1-rho*z2);
    matrix[NTID,NOCC] m2 = k*(z2-rho*z1);
    vector[NTID] v1 = level_root[1] .* (m1*rep_vector(1,NOCC));
    vector[NTID] v2 = level_root[2] .* (m2*rep_vector(1,NOCC));
    vector[NTID] x1 = level_root[1] .* (gain[,1] .* v1+gain[,2] .* v2);
    vector[NTID] x2 = level_root[2] .* (gain[,2] .* v1+gain[,3] .* v2);
    linear = append_col((level_weight[1] .* rep_matrix(k*(x1-rho*x2),NOCC)-diag_pre_multiply(level_root[1],m1))*occasion_basis,
                        (level_weight[2] .* rep_matrix(k*(x2-rho*x1),NOCC)-diag_pre_multiply(level_root[2],m2))*occasion_basis);
  }
  // First pass over the participants: with C the information of the scores about the cells and F
  // the prior factor of the cells, C-C*F*(I+F'*C*F)^-1*F'*C is what they tell about the population.
  // The last column carries the linear terms, for deviations from the prior mean.
  for (p in 1:NSUB) {
    int a = first_level[p];
    int b = a+n_level[p]-1;
    matrix[2*NOCC,2*NOCC] C;
    matrix[2*NOCC,2*NOCC+1] FC;
    matrix[2*NOCC,2*NOCC+1] left;
    matrix[NOCC,NOCC] cross = to_matrix(-rho*k*cell_info[2][p]'-level_pair[2][a:b]'*q12[a:b],NOCC,NOCC);
    C[1:NOCC,1:NOCC] = to_matrix(k*cell_info[1][p]'-level_pair[1][a:b]'*q11[a:b],NOCC,NOCC);
    C[1:NOCC,(NOCC+1):(2*NOCC)] = cross;
    C[(NOCC+1):(2*NOCC),1:NOCC] = cross';
    C[(NOCC+1):(2*NOCC),(NOCC+1):(2*NOCC)] = to_matrix(k*cell_info[3][p]'-level_pair[3][a:b]'*q22[a:b],NOCC,NOCC);
    left = append_col(C,linear[a:b]'*rep_vector(1,n_level[p])+C*center[p]');
    FC = factor_transpose_times(cell_factor,left);
    T[p] = whitening(cell_factor,FC[,1:(2*NOCC)]);
    G[p] = mdivide_left_tri_low(T[p],FC);
    left -= G[p][,1:(2*NOCC)]'*G[p];
    {
      // The slopes act on component 1 of the cells.
      matrix[2*NOCC,2*N_MOD] by_slope = left[,1:(2*NOCC)]*slope_design[p];
      info_pop[1:(2*NOCC),1:(2*NOCC)] += left[,1:(2*NOCC)];
      info_pop[1:(2*NOCC),(2*NOCC+1):N_POP] += by_slope;
      info_pop[(2*NOCC+1):N_POP,1:(2*NOCC)] += by_slope';
      info_pop[(2*NOCC+1):N_POP,(2*NOCC+1):N_POP] += slope_design[p]'*by_slope;
      info_pop[1:(2*NOCC),N_POP+1] += left[,2*NOCC+1];
      info_pop[(2*NOCC+1):N_POP,N_POP+1] += slope_design[p]'*left[,2*NOCC+1];
    }
  }
  {
    matrix[N_POP,N_POP+1] FC = factor_transpose_times(pop_factor,info_pop);
    matrix[N_POP,N_POP] T_pop = whitening(pop_factor,FC[,1:N_POP]);
    vector[N_POP] z = mdivide_right_tri_low((w_pop+mdivide_left_tri_low(T_pop,FC[,N_POP+1]))',T_pop)';
    population = factor_times(pop_factor,z);
    coordinate_log_density += -0.5*dot_self(z)-sum(log(diagonal(T_pop)));
  }
  for (e in 1:2) level_total[e] = mu_prior_center[e]+population[(e-1)*NOCC+1]/sqrt(NOCC);
  for (e in 1:2) occasion_contrast[,e] = segment(population,(e-1)*NOCC+2,NOCC-1);
  mean_slope = 0.5*to_matrix(population[(2*NOCC+1):N_POP],N_MOD,2);
  // Second pass: the cells of every participant around the current population values.
  for (p in 1:NSUB) {
    vector[2*NOCC] around = population[1:(2*NOCC)]+slope_design[p]*population[(2*NOCC+1):N_POP];
    vector[2*NOCC] z = mdivide_right_tri_low((append_col(u_po1[p],u_po2[p])'+G[p][,2*NOCC+1]-G[p][,1:(2*NOCC)]*around)',T[p])';
    cell[p] = (around+factor_times(cell_factor,z))';
    z_mean[p] = [z[1],z[NOCC+1]];
    coordinate_log_density += -0.5*dot_self(z)-sum(log(diagonal(T[p])));
  }
  cell_total1 = mu_prior_center[1]+cell[,1:NOCC]*occasion_basis';
  cell_total2 = mu_prior_center[2]+cell[,(NOCC+1):(2*NOCC)]*occasion_basis';
  total_person[,1] = cell_total1*rep_vector(1.0/NOCC,NOCC);
  total_person[,2] = cell_total2*rep_vector(1.0/NOCC,NOCC);
  {
    // Person log dispersions given the cells. expected holds what the prior correlation with the
    // person means predicts, estimate what the scores say beyond it.
    matrix[2,2] L_rest = person_L[3:4,3:4];
    vector[2] sd_rest = [sqrt(dot_self(L_rest[1])),L_rest[2,2]]';
    matrix[2,2] cor_rest = [[1,0],[L_rest[1,2]/sd_rest[1],L_rest[1,1]/sd_rest[1]]];  // lower correlation factor
    matrix[NSUB,2] expected = z_mean*person_L[3:4,1:2]';
    matrix[NSUB,2] estimate = disp_center-expected;
    matrix[NSUB,3] effects;
    // Mean log score mean of every participant over the scores of an event.
    vector[NTID] part1 = rows_dot_product(level_share1,trial_cell1[level_trial]);
    vector[NTID] part2 = rows_dot_product(level_share2,trial_cell2[level_trial]);
    estimate[,1] += rows_dot_product(share_po1,cell_total1);
    estimate[,2] += rows_dot_product(share_po2,cell_total2);
    for (p in 1:NSUB) {
      estimate[p,1] += sum(segment(part1,first_level[p],n_level[p]));
      estimate[p,2] += sum(segment(part2,first_level[p],n_level[p]));
    }
    for (j in 1:2) {
      // Intercept and slopes given the cells, with the participants' deviations integrated out.
      vector[NSUB] share = disp_info[,2*j-1] ./ (1+square(sd_rest[j])*disp_info[,2*j-1]);
      vector[N_MOD+1] prior_mean = append_row(log_sigma_prior_center[j],rep_vector(0,N_MOD));
      matrix[N_MOD+1,N_MOD+1] root = cholesky_decompose(add_diag(crossprod(diag_pre_multiply(sqrt(share),disp_design)),inv_square(disp_prior_sd)));
      vector[N_MOD+1] coefficient = mdivide_right_tri_low((w_disp_mean[,j]
        +mdivide_left_tri_low(root,inv_square(disp_prior_sd) .* prior_mean+disp_design'*(share .* estimate[,j])))',root)';
      vector[NSUB] level = disp_design*coefficient;
      b_sigma[j] = coefficient[1];
      sd_slope[,j] = coefficient[2:(N_MOD+1)];
      coordinate_log_density += -0.5*dot_self((coefficient-prior_mean) ./ disp_prior_sd)-sum(log(diagonal(root)));
      expected[,j] += level;
      estimate[,j] = disp_info[,2*j-1] .* (level-estimate[,j]);
    }
    effects = level_effects(w_disp,estimate,disp_info,sd_rest,cor_rest);
    total_person[,3:4] = expected+effects[,1:2];
    coordinate_log_density += sum(effects[,3]);
  }
}
}
model {
vector[NOBS] mu1;
vector[NOBS] mu2;
real level_log_prior = 0;  // log prior of the person-by-trial effects, with their Jacobian
mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];
mu2 = to_vector(cell_total2)[PO_cell]+to_vector(trial_cell2)[OT_cell];
{
  // Person-by-trial effects given the cells and the trial contrasts.
  real rho = 0;
  real k = 1/(1-square(rho));
  matrix[NTRL,NOCC] trial_dev1 = trial_cell1-trial_center[1];
  matrix[NTRL,NOCC] trial_dev2 = trial_cell2-trial_center[2];
  matrix[NSUB,NOCC] cell_dev1 = cell_total1-cell_center[1];
  matrix[NSUB,NOCC] cell_dev2 = cell_total2-cell_center[2];
  vector[NTID] r1 = rows_dot_product(level_weight[1],trial_dev1[level_trial]+cell_dev1[level_person])-level_score[1]*rep_vector(1,NOCC);
  vector[NTID] r2 = rows_dot_product(level_weight[2],trial_dev2[level_trial]+cell_dev2[level_person])-level_score[2]*rep_vector(1,NOCC);
  matrix[NTID,2] v = append_col(level_root[1] .* (k*(r1-rho*r2)),level_root[2] .* (k*(r2-rho*r1)));
  matrix[NTID,3] effects = level_effects(w_tid,v,level_information(level_info,rho),sd_tid,L_tid);
  level_log_prior += sum(effects[,3]);
  mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];
}
target += coordinate_log_density;
target += level_log_prior;
// Priors copied from the source program. Each SD is a constant times its sampled unit.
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
// likelihood including all constants (statement of the source program)
{
  vector[NOBS] mu = exp(mu1 .* meas1 + mu2 .* meas2);
  vector[NOBS] sigma = exp(total_person[ID,3] .* meas1 + total_person[ID,4] .* meas2);
  vector[NOBS] nu = 2 * square(mu ./ sigma);
  target += reduce_sum(partial_log_lik, seq, grainsize, meas, mu, nu);
}
}
generated quantities {
// Intercepts given the population means: a prior draw of the intercepts and of the level means
// they are confounded with, moved by the regression on what the two fail to add up to.
vector[2] b;
// Two more effects are split off their sums in the same way: the occasion effects from the
// population means of the occasions, and the person effects of the log means from the
// participants' means over occasions, which also hold the means of their occasion interactions.
matrix[NOCC,2] r_occ;  // occasion effects, level mean included
matrix[NSUB,4] r_id;   // person effects: log means, then log residual SDs
{
  matrix[2,2] F_trl = diag_pre_multiply(sd_trl,L_trl)/sqrt(NTRL);
  matrix[2,2] F_occ = diag_pre_multiply(sd_occ,L_occ)/sqrt(NOCC);
  matrix[2,2] F_to = diag_pre_multiply(sd_to,L_to)/sqrt(NTRL*NOCC);
  matrix[2,2] S_level = multiply_lower_tri_self_transpose(F_trl)+multiply_lower_tri_self_transpose(F_occ)+multiply_lower_tri_self_transpose(F_to);
  vector[2] occasion_mean = F_occ*[normal_rng(0,1),normal_rng(0,1)]';
  vector[2] level = occasion_mean+F_trl*[normal_rng(0,1),normal_rng(0,1)]'+F_to*[normal_rng(0,1),normal_rng(0,1)]';
  vector[2] weight;
  for (e in 1:2) b[e] = normal_rng(mu_prior_center[e],0.5);
  weight = mdivide_left_spd(add_diag(S_level,square(0.5)),level_total-b-level);
  b += square(0.5)*weight;
  r_occ = rep_matrix((occasion_mean+F_occ*(F_occ'*weight))',NOCC);
  {
    // Contrasts between occasions. Those of the population means also hold the means of the
    // trial-by-occasion effects over trials. total_L is a factor of the covariance of the sum.
    matrix[2,2] effect_L = diag_pre_multiply(sd_occ,L_occ);
    matrix[2,2] grid_L = diag_pre_multiply(sd_to,L_to)/sqrt(NTRL);
    matrix[2,2] S_sum = multiply_lower_tri_self_transpose(effect_L)+multiply_lower_tri_self_transpose(grid_L);
    matrix[2,2] total_L = diag_pre_multiply(sqrt(diagonal(S_sum)),corr_factor(S_sum));
    matrix[NOCC-1,2] contrast;
    for (i in 1:(NOCC-1)) {
      vector[2] effect = effect_L*[normal_rng(0,1),normal_rng(0,1)]';
      vector[2] gap = occasion_contrast[i]'-effect-grid_L*[normal_rng(0,1),normal_rng(0,1)]';
      gap = mdivide_right_tri_low(mdivide_left_tri_low(total_L,gap)',total_L)';  // S_sum^-1 * gap
      contrast[i] = (effect+effect_L*(effect_L'*gap))';
    }
    r_occ += zero_sum(contrast);
  }
  {
    // random_part is the person effect, in the log means plus the mean of the participant's
    // person-by-occasion effects. The events are in reverse order in the factor, as above.
    matrix[NSUB,4] random_part = total_person-append_col(rep_matrix(level_total',NSUB)+x_person*mean_slope,disp_design*append_row(b_sigma',sd_slope));
    matrix[4,4] effect_L = diag_pre_multiply(sd_id,L_id);
    matrix[2,2] mean_L = diag_pre_multiply(sd_oid,L_oid)/sqrt(NOCC);
    matrix[4,4] S_person = multiply_lower_tri_self_transpose(effect_L);
    matrix[4,4] person_L;
    array[4] int swap = {2,1,4,3};
    S_person[1:2,1:2] += multiply_lower_tri_self_transpose(mean_L);
    person_L = cholesky_decompose(S_person[swap,swap]);
    for (p in 1:NSUB) {
      vector[2] interaction = mean_L*[normal_rng(0,1),normal_rng(0,1)]';
      vector[4] gap = random_part[p]'-effect_L*[normal_rng(0,1),normal_rng(0,1),normal_rng(0,1),normal_rng(0,1)]';
      gap[1:2] -= interaction;
      gap = mdivide_right_tri_low(mdivide_left_tri_low(person_L,gap[swap])',person_L)';  // S_person^-1 * gap, reversed
      interaction += mean_L*(mean_L'*gap[swap][1:2]);
      r_id[p] = random_part[p]-append_col(interaction',[0,0]);
    }
  }
}
vector[KDIM] b_dim = to_vector(mean_slope');  // event by event within each moderator
vector[KDIM] b_sigma_dim = to_vector(sd_slope');
// Log likelihood of the scores given all effects, in total and for each event. The predictor
// is that of the model block, line for line.
real joint_log_lik;
vector[2] joint_log_lik_event = rep_vector(0, 2);
{
  vector[NOBS] mu1;
  vector[NOBS] mu2;
  real level_log_prior = 0;  // not used here
  mu1 = to_vector(cell_total1)[PO_cell]+to_vector(trial_cell1)[OT_cell];
  mu2 = to_vector(cell_total2)[PO_cell]+to_vector(trial_cell2)[OT_cell];
  {
    // Person-by-trial effects given the cells and the trial contrasts.
    real rho = 0;
    real k = 1/(1-square(rho));
    matrix[NTRL,NOCC] trial_dev1 = trial_cell1-trial_center[1];
    matrix[NTRL,NOCC] trial_dev2 = trial_cell2-trial_center[2];
    matrix[NSUB,NOCC] cell_dev1 = cell_total1-cell_center[1];
    matrix[NSUB,NOCC] cell_dev2 = cell_total2-cell_center[2];
    vector[NTID] r1 = rows_dot_product(level_weight[1],trial_dev1[level_trial]+cell_dev1[level_person])-level_score[1]*rep_vector(1,NOCC);
    vector[NTID] r2 = rows_dot_product(level_weight[2],trial_dev2[level_trial]+cell_dev2[level_person])-level_score[2]*rep_vector(1,NOCC);
    matrix[NTID,2] v = append_col(level_root[1] .* (k*(r1-rho*r2)),level_root[2] .* (k*(r2-rho*r1)));
    matrix[NTID,3] effects = level_effects(w_tid,v,level_information(level_info,rho),sd_tid,L_tid);
    level_log_prior += sum(effects[,3]);
    mu1 += effects[TID_row,1]; mu2 += effects[TID_row,2];
  }
  {
    vector[NOBS] mu = exp(mu1 .* meas1 + mu2 .* meas2);
    vector[NOBS] sigma = exp(total_person[ID,3] .* meas1 + total_person[ID,4] .* meas2);
    vector[NOBS] nu = 2 * square(mu ./ sigma);
    for (n in 1:NOBS)
      joint_log_lik_event[meas1[n] == 1 ? 1 : 2] += gamma_lpdf(meas[n] | 0.5 * nu[n], (0.5 * nu[n]) / mu[n]);
  }
  joint_log_lik = sum(joint_log_lik_event);
}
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
