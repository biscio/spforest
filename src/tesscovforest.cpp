// C++ implementation of the covariate-based intensity tree growth used by
// tesscovforest() when cpp = TRUE. It mirrors the R implementation
// (splitcell_core + the FIFO growth loop in tesscovtree) operation by
// operation; all random draws stay in R (sample.int/rbinom per tree and the
// rand_covar callback per node), so with the same RNG stream the results are
// identical to the pure-R path.
//
// A cell stores ONE live pixel index vector and ONE live point index vector,
// not one pair per covariate: the per-covariate live sets of splitcell_core
// are recovered by removing the (global, fixed) NA pixels/points of that
// covariate, which commutes with the split masks. Each split therefore costs
// O(|cell| * (1 + n_used)) instead of O(|cell| * (ncov + n_used)).
//
// [[Rcpp::depends(Rcpp)]]
#include <Rcpp.h>
#include <vector>
#include <memory>
#include <numeric>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

// stats::median of a non-NA vector: order statistic n/2 (odd n), or the mean
// of the two middle order statistics (even n; the upper one is the minimum
// of the upper partition after nth_element).
static double median_no_na(std::vector<double>& v) {
  size_t n = v.size();
  if (n == 0) return NA_REAL;
  if (n % 2 == 1) {
    size_t k = n / 2;
    std::nth_element(v.begin(), v.begin() + k, v.end());
    return v[k];
  }
  size_t k1 = n / 2 - 1;
  std::nth_element(v.begin(), v.begin() + k1, v.end());
  return (v[k1] + *std::min_element(v.begin() + k1 + 1, v.end())) / 2.0;
}

// score.pp() / score.split() of R/splitting_score.R, score 1..5 =
// lcv, lcv2, ent, ise, isecv: same expressions, same order of operations.
static double lcv_term(double n, double W) { // n * log((n-1)/W) if W > 0 & n > 1, else 0
  return (W > 0 && n > 1) ? n * std::log((n - 1) / W) : 0.0;
}
static double score_pp_1(double n0, double W0, int score) {
  switch (score) {
    case 1: return lcv_term(n0, W0);                                    // lcv
    case 2: return (n0 > 1) ? n0 * std::log((n0 - 1) / W0) : -INFINITY; // lcv2
    case 3: return (n0 >= 1) ? n0 * std::log(n0 / W0) : 0.0;            // ent
    case 4: return -(n0 * n0) / W0;                                     // ise
    case 5: return -(n0 * n0 - 2 * n0) / W0;                            // isecv
  }
  return NA_REAL;
}
static double score_split_1(double n1, double n2, double W1, double W2, int score) {
  switch (score) {
    case 1: return lcv_term(n1, W1) + lcv_term(n2, W2);                              // lcv
    case 2: return ((n1 > 1) ? n1 * std::log((n1 - 1) / W1) : -INFINITY) +           // lcv2
                   ((n2 > 1) ? n2 * std::log((n2 - 1) / W2) : -INFINITY);
    case 3: return ((n1 >= 1) ? n1 * std::log(n1 / W1) : 0.0) +                     // ent
                   ((n2 >= 1) ? n2 * std::log(n2 / W2) : 0.0);
    case 4: return -(n1 * n1) / W1 - (n2 * n2) / W2;                                 // ise
    case 5: return -(n1 * n1 - 2 * n1) / W1 - (n2 * n2 - 2 * n2) / W2;               // isecv
  }
  return NA_REAL;
}

struct Node {
  std::vector<int> pix, pts; // live pixel/point indices of the cell (0-based)
  int nX;
  double areaX, intensity_pred;
  int left_daughter = NA_INTEGER, right_daughter = NA_INTEGER, split_var = NA_INTEGER;
  double split_val = NA_REAL;
  int status = 1;
  bool already_split = false;
  int whystop = 0; // 0 = NULL, 1..3 = stop message
  double scrsplit = NA_REAL, scrdcr = NA_REAL;
};

// Core of splitcell_core(): cellpix/cellpts are the live indices of the cell,
// na_pix/na_pt the global NA maps (flat, column-major). Returns false when
// the cell cannot be split (all scores -Inf).
static bool split_core(
    const Rcpp::NumericMatrix& vecmat,  // npix x ncov, covariate pixel values
    const Rcpp::NumericMatrix& valtree, // npts_tree x ncov, values at the tree points
    const std::vector<char>& na_pix, const std::vector<char>& na_pt,
    const std::vector<int>& cellpix, const std::vector<int>& cellpts,
    const Rcpp::IntegerVector& usecovariates,
    double areapixel, int score_id, double threshold,
    int& split_var, double& split_val,
    std::vector<int>& pixsub, std::vector<int>& pixsup,
    std::vector<int>& ptssub, std::vector<int>& ptsup,
    int& nsub, int& nsup, double& scrsplit, double& scrdcr) {
  int ncov = vecmat.ncol(), npix = vecmat.nrow(), npts_tree = valtree.nrow();
  std::vector<int> used;
  for (int j = 0; j < ncov; j++) if (usecovariates[j] == 1) used.push_back(j);
  int nu = (int)used.size();

  std::vector<double> mediancov(nu), npix_live(nu), npts_live(nu);
  std::vector<double> Wsub(nu), Wsup(nu), n1(nu), n2(nu);
  std::vector<double> vals;
  vals.reserve(cellpix.size());
  for (int k = 0; k < nu; k++) {
    int j = used[k];
    const double* colj = vecmat.begin() + (size_t)j * npix;
    const char* naj = &na_pix[(size_t)j * npix];
    vals.clear();
    for (size_t t = 0; t < cellpix.size(); t++) {
      int p = cellpix[t];
      if (!naj[p]) vals.push_back(colj[p]);
    }
    npix_live[k] = (double)vals.size();
    mediancov[k] = median_no_na(vals);
    double csub = 0;
    for (double v : vals) if (v < mediancov[k]) csub += 1;
    Wsub[k] = areapixel * csub;
    Wsup[k] = areapixel * (npix_live[k] - csub);

    const double* colt = valtree.begin() + (size_t)j * npts_tree;
    const char* nat = &na_pt[(size_t)j * npts_tree];
    double c1 = 0, cn = 0;
    for (size_t t = 0; t < cellpts.size(); t++) {
      int q = cellpts[t];
      if (!nat[q]) {
        if (colt[q] < mediancov[k]) c1 += 1; // else >= median (no NAs in live sets)
        cn += 1;
      }
    }
    npts_live[k] = cn;
    n1[k] = c1;
    n2[k] = cn - c1;
  }

  double scr_parent = score_pp_1(npts_live[0], areapixel * npix_live[0], score_id);
  std::vector<double> scr_cov(nu), scr_sub(nu), scr_sup(nu);
  bool allinf = true;
  for (int k = 0; k < nu; k++) {
    scr_cov[k] = score_split_1(n1[k], n2[k], Wsub[k], Wsup[k], score_id);
    if ((Wsub[k] <= threshold) || (Wsup[k] <= threshold)) { // too_small
      scr_cov[k] = -INFINITY;
      scr_sub[k] = NA_REAL;
      scr_sup[k] = NA_REAL;
    } else {
      scr_sub[k] = score_pp_1(n1[k], Wsub[k], score_id);
      scr_sup[k] = score_pp_1(n2[k], Wsup[k], score_id);
    }
    if (!std::isinf(scr_cov[k])) allinf = false; // is.infinite() in R: NaN is not infinite
  }
  if (allinf) return false; // "All split scores are -Inf, cell too small"

  int id_best = 0; // first strict maximum, as which.max / sort()$ix[1]
  for (int k = 1; k < nu; k++) if (scr_cov[k] > scr_cov[id_best]) id_best = k;
  int sv = used[id_best];
  split_var = sv + 1; // 1-based, as in R
  split_val = mediancov[id_best];
  scrsplit = scr_cov[id_best]; // max(allscr, na.rm = TRUE)
  scrdcr = scr_sub[id_best] + scr_sup[id_best] - scr_parent;

  // Partition the cell on the chosen split, one pass per index set. Pixels/
  // points where the split covariate is NA go to the sup side, as in
  // splitcell_core (subpix is built from the split covariate live set only).
  const double* colsv = vecmat.begin() + (size_t)sv * npix;
  const char* nasv = &na_pix[(size_t)sv * npix];
  pixsub.clear(); pixsup.clear();
  pixsub.reserve(cellpix.size()); pixsup.reserve(cellpix.size());
  for (int p : cellpix)
    if (!nasv[p] && colsv[p] < split_val) pixsub.push_back(p); else pixsup.push_back(p);
  const double* colsvt = valtree.begin() + (size_t)sv * npts_tree;
  const char* nasvt = &na_pt[(size_t)sv * npts_tree];
  ptssub.clear(); ptsup.clear();
  ptssub.reserve(cellpts.size()); ptsup.reserve(cellpts.size());
  for (int q : cellpts)
    if (!nasvt[q] && colsvt[q] < split_val) ptssub.push_back(q); else ptsup.push_back(q);
  nsub = (int)ptssub.size();
  nsup = (int)npts_live[id_best] - nsub;
  return true;
}

// new_node() in R initialises the daughter/split/score fields to logical NA
// and status to double 1. The root keeps the double literal nodeID = 1 it is
// created with, while children get integer IDs (n_nodes + 1L) and split nodes
// get integer daughter IDs (node$left_daughter <- n_nodes + 1L); terminal
// nodes keep the logical NA daughters. Reproduce those exact types so the
// node lists are identical() to the R path. nodeCov/nodeValpts are omitted:
// in the forest path tesscovtree() strips them (assigning NULL removes the
// list element).
static Rcpp::RObject na_or(int x, bool as_double) {
  if (x == NA_INTEGER) return Rcpp::LogicalVector::create(NA_LOGICAL);
  if (as_double) return Rcpp::NumericVector::create((double)x);
  return Rcpp::IntegerVector::create(x);
}
static Rcpp::RObject na_or(double x) {
  if (ISNAN(x)) return Rcpp::LogicalVector::create(NA_LOGICAL);
  return Rcpp::NumericVector::create(x);
}
static Rcpp::List make_node(int nodeID, bool root_node, int left, int right, int nX, double areaX,
                            int split_var, double split_val, double status,
                            double intensity_pred, bool already_split,
                            Rcpp::RObject whystop, double scrsplit, double scrdcr) {
  return Rcpp::List::create(
    Rcpp::Named("nodeID") = na_or(nodeID, root_node),
    Rcpp::Named("left_daughter") = na_or(left, false),
    Rcpp::Named("right_daughter") = na_or(right, false),
    Rcpp::Named("nX") = nX,
    Rcpp::Named("areaX") = areaX,
    Rcpp::Named("split_var") = na_or(split_var, false),
    Rcpp::Named("split_val") = na_or(split_val),
    Rcpp::Named("status") = status,
    Rcpp::Named("intensity_pred") = intensity_pred,
    Rcpp::Named("already_split") = already_split,
    Rcpp::Named("whystop") = whystop,
    Rcpp::Named("scrsplit") = na_or(scrsplit),
    Rcpp::Named("scrdcr") = na_or(scrdcr));
}

//' C++ version of the tree growth of tesscovtree (forest path)
//'
//' Grows one covariate-based intensity tree; all random draws stay in R
//' (rand_covar callback per node), so with the same RNG stream the result is
//' identical to the R path.
//'
//' @param vecmat NumericMatrix npix x ncov of covariate pixel values.
//' @param valmat NumericMatrix npoints(X) x ncov of covariate values at the points of X.
//' @param ptintree IntegerVector: 1-based row indices into valmat (bootstrap sample or thinning mask).
//' @param area_window,areapixel,minpts,minvol,threshold Split and stopping parameters.
//' @param score_id Integer 1..5: "lcv","lcv2","ent","ise","isecv".
//' @param rand_covar R function called with no arguments, returning the 0/1 vector of used covariates.
//' @return A list with `early`, `const`, `nodes` (node lists as in new_node) and `im` (length-npix tree intensity image).
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List tesscovtree_cpp(Rcpp::NumericMatrix vecmat,
                           Rcpp::NumericMatrix valmat,
                           Rcpp::IntegerVector ptintree,
                           double area_window,
                           double areapixel,
                           double minpts,
                           double minvol,
                           int score_id,
                           double threshold,
                           Rcpp::Function rand_covar) {
  int ncov = vecmat.ncol(), npix = vecmat.nrow(), npts_tree = ptintree.size();
  int nX = npts_tree; // npoints(X[ptintree])

  // valtree: covariate values at the tree points; na_pix/na_pt: global NA
  // maps (flat, column-major), built once per tree.
  Rcpp::NumericMatrix valtree(npts_tree, ncov);
  std::vector<char> na_pix((size_t)npix * ncov), na_pt((size_t)npts_tree * ncov);
  for (int j = 0; j < ncov; j++) {
    const double* colj = vecmat.begin() + (size_t)j * npix;
    char* naj = &na_pix[(size_t)j * npix];
    for (int p = 0; p < npix; p++) naj[p] = ISNAN(colj[p]) ? 1 : 0;
  }
  for (int k = 0; k < npts_tree; k++) {
    int src = ptintree[k] - 1; // to 0-based
    for (int j = 0; j < ncov; j++) {
      double v = valmat(src, j);
      valtree(k, j) = v;
      na_pt[(size_t)j * npts_tree + k] = ISNAN(v) ? 1 : 0;
    }
  }

  // Root cell: all pixels / all tree points; the per-covariate live sets are
  // the cell minus the covariate NA map (= which(!is.na(...)) in the R code).
  Node root;
  root.pix.resize(npix);
  std::iota(root.pix.begin(), root.pix.end(), 0);
  root.pts.resize(npts_tree);
  std::iota(root.pts.begin(), root.pts.end(), 0);
  root.nX = nX;
  root.areaX = area_window;
  root.intensity_pred = nX / area_window;

  static const char* stopmsg[3] = {
    "Not enough points to attempt to split",
    "Cells too small to attempt to split",
    "All split scores are -Inf, cell too small"
  };

  // Early return, as in tesscovtree(): the root keeps the new_node()
  // defaults (already_split FALSE, whystop NULL, logical NA scores/daughters)
  // with only status set to 0.
  if (area_window <= threshold || nX <= minpts) {
    Rcpp::List nodes = Rcpp::List::create(make_node(
      1, true, NA_INTEGER, NA_INTEGER, nX, area_window, NA_INTEGER, NA_REAL, 0.0,
      root.intensity_pred, false, R_NilValue, NA_REAL, NA_REAL));
    return Rcpp::List::create(Rcpp::Named("early") = true,
                              Rcpp::Named("const") = root.intensity_pred,
                              Rcpp::Named("nodes") = nodes,
                              Rcpp::Named("im") = Rcpp::NumericVector(0));
  }

  // FIFO growth, same visit order as the R implementation. Nodes are held by
  // unique_ptr and modified in place: no deep copies of the index vectors.
  std::vector<std::unique_ptr<Node>> nodes;
  nodes.reserve(4096);
  nodes.push_back(std::make_unique<Node>(std::move(root)));
  std::vector<int> todo(1, 0);
  size_t head = 0;
  int n_nodes = 1;
  std::vector<int> pixsub, pixsup, ptssub, ptsup;

  while (head < todo.size()) {
    Node& node = *nodes[todo[head++]]; // modify in place: no copies
    Rcpp::IntegerVector usedcov = rand_covar(); // same RNG order as the R loop
    int split_var, nsub, nsup;
    double split_val, scrsplit, scrdcr;
    bool can_split = false;
    if (node.nX <= minpts) {
      node.whystop = 1;
    } else if (node.areaX <= minvol) {
      node.whystop = 2;
    } else {
      can_split = split_core(vecmat, valtree, na_pix, na_pt, node.pix, node.pts,
                             usedcov, areapixel, score_id, threshold,
                             split_var, split_val, pixsub, pixsup, ptssub, ptsup,
                             nsub, nsup, scrsplit, scrdcr);
      if (!can_split) node.whystop = 3;
    }

    if (node.whystop != 0) {
      node.status = 0;
      node.already_split = true;
      node.scrsplit = NA_REAL;
    } else {
      double areasub = areapixel * (double)pixsub.size();
      double areasup = areapixel * (double)pixsup.size();
      node.left_daughter = n_nodes + 1;
      node.right_daughter = n_nodes + 2;
      node.split_var = split_var;
      node.split_val = split_val;
      node.already_split = true;
      node.scrsplit = scrsplit;
      node.scrdcr = scrdcr;
      auto childleft = std::make_unique<Node>();
      childleft->pix = std::move(pixsub);
      childleft->pts = std::move(ptssub);
      childleft->nX = nsub;
      childleft->areaX = areasub;
      childleft->intensity_pred = nsub / areasub;
      auto childright = std::make_unique<Node>();
      childright->pix = std::move(pixsup);
      childright->pts = std::move(ptsup);
      childright->nX = nsup;
      childright->areaX = areasup;
      childright->intensity_pred = nsup / areasup;
      nodes.push_back(std::move(childleft));
      nodes.push_back(std::move(childright));
      todo.push_back(n_nodes);
      todo.push_back(n_nodes + 1);
      n_nodes += 2;
    }
  }

  // Intensity image of the terminal cells (they are disjoint); the image uses
  // the live pixels of the first covariate (nodeCov[[1]] in the R code).
  Rcpp::NumericVector img(npix, 0.0);
  const char* na0 = &na_pix[0];
  for (int i = 0; i < n_nodes; i++) {
    if (nodes[i]->status == 0) {
      for (int p : nodes[i]->pix) if (!na0[p]) img[p] = nodes[i]->intensity_pred;
    }
  }

  // Node lists with the same fields as new_node()
  Rcpp::List out_nodes(n_nodes);
  for (int i = 0; i < n_nodes; i++) {
    const Node& nd = *nodes[i];
    Rcpp::RObject whystop = R_NilValue;
    if (nd.whystop != 0) whystop = Rcpp::CharacterVector::create(stopmsg[nd.whystop - 1]);
    out_nodes[i] = make_node(i + 1, i == 0, nd.left_daughter, nd.right_daughter, nd.nX, nd.areaX,
                             nd.split_var, nd.split_val, (double)nd.status,
                             nd.intensity_pred, nd.already_split, whystop,
                             nd.scrsplit, nd.scrdcr);
  }

  return Rcpp::List::create(Rcpp::Named("early") = false,
                            Rcpp::Named("const") = NA_REAL,
                            Rcpp::Named("nodes") = out_nodes,
                            Rcpp::Named("im") = img);
}
