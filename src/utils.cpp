// File: utils.cpp
#include <RcppEigen.h>
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::depends(RcppEigen)]]

// Internal C++ for melting relationship matrices
// [[Rcpp::export]]
DataFrame meltK_cpp(NumericMatrix X, CharacterVector namesK) {
  int n_rows = X.nrow();
  int n_cols = X.ncol();
  
  // First pass: count non-NA values
  int count = 0;
  for(int i = 0; i < n_rows; i++) {
    for(int j = 0; j < n_cols; j++) {
      if(!NumericVector::is_na(X(i, j))) {
        count++;
      }
    }
  }
  
  // Allocate vectors
  CharacterVector parent1(count);
  CharacterVector parent2(count);
  NumericVector k_values(count);
  CharacterVector cross_id(count);
  
  // Second pass: fill vectors
  int idx = 0;
  for(int i = 0; i < n_rows; i++) {
    for(int j = 0; j < n_cols; j++) {
      if(!NumericVector::is_na(X(i, j))) {
        parent1[idx] = namesK[i];
        parent2[idx] = namesK[j];
        k_values[idx] = X(i, j);
        
        // Create Cross.ID
        std::string p1 = as<std::string>(namesK[i]);
        std::string p2 = as<std::string>(namesK[j]);
        cross_id[idx] = p1 + "_" + p2;
        
        idx++;
      }
    }
  }
  
  return DataFrame::create(
    Named("Parent1") = parent1,
    Named("Parent2") = parent2,
    Named("K") = k_values,
    Named("Cross.ID") = cross_id,
    _["stringsAsFactors"] = false
  );
}

// Imputing markers by the mean
// [[Rcpp::export]]
NumericMatrix imputeMarkersCpp(NumericMatrix markers) {
  int n_rows = markers.nrow();
  int n_cols = markers.ncol();
  
  NumericMatrix result = clone(markers);
  
  // For each column, calculate mean and impute NAs
  for(int j = 0; j < n_cols; j++) {
    double sum = 0.0;
    int count = 0;
    
    // First pass: calculate mean
    for(int i = 0; i < n_rows; i++) {
      if(!NumericVector::is_na(result(i, j))) {
        sum += result(i, j);
        count++;
      }
    }
    
    double col_mean = (count > 0) ? sum / count : 0.0;
    
    // Second pass: impute NAs
    for(int i = 0; i < n_rows; i++) {
      if(NumericVector::is_na(result(i, j))) {
        result(i, j) = col_mean;
      }
    }
  }
  
  return result;
}


// Haldane function – vectorised with Eigen
// [[Rcpp::export]]
Eigen::MatrixXd thetaEigen(const Eigen::VectorXd &dist) {
  int n = dist.size();
  Eigen::MatrixXd r(n,n);
  for (int i=0;i<n;i++)
    for (int j=0;j<n;j++) {
      double d = std::abs(dist(i)-dist(j));
      r(i,j) = 0.5 * (1.0 - std::exp(-2.0*d/100.0));
    }
    return r;
}

// File: getTGV.cpp
#include <Rcpp.h>
using namespace Rcpp;


// [[Rcpp::export]]
NumericMatrix getTGVcpp(NumericMatrix markers,
                           NumericMatrix effA,
                           NumericMatrix effD,
                           IntegerVector parent1_idx,
                           IntegerVector parent2_idx,
                           double ploidy) {
  // Exact mean of the cross for any even ploidy m (random bivalent pairing,
  // no double reduction), in the scaled coding of AlphaSimR/SimpleMating:
  //   additive covariate (x - m/2)(2/m), dominance covariate x(m - x)(2/m)^2.
  // With X = x1 + x2 and V = [x1(m - x1) + x2(m - x2)] / (4(m - 1)):
  //   E[x] = X/2,  E[x(m - x)] = mX/2 - X^2/4 - V.
  // For m = 2 this is Falconer's a(p1 + p2 - 1) + d(p1 + p2 - 2 p1 p2).
  int n_crosses = parent1_idx.size();
  int n_markers = markers.ncol();
  int n_traits = effA.ncol();
  const double m = ploidy;
  const double cst = 1.0 / (4.0 * (m - 1.0)), sc = 4.0 / (m * m);
  NumericMatrix result(n_crosses, n_traits);
  
  // Loop over crosses
  for(int i = 0; i < n_crosses; i++) {
    int p1 = parent1_idx[i] - 1;  // R is 1-indexed, C++ is 0-indexed
    int p2 = parent2_idx[i] - 1;
    
    // Loop over markers
    for(int k = 0; k < n_markers; k++) {
      const double x1 = markers(p1, k), x2 = markers(p2, k), X = x1 + x2;
      const double V = (x1 * (m - x1) + x2 * (m - x2)) * cst;
      const double additive = X / m - 1.0;
      const double dominance = sc * (m * X / 2.0 - X * X / 4.0 - V);
      // Loop over traits
      for(int t = 0; t < n_traits; t++) {
        result(i, t) += effA(k, t) * additive + effD(k, t) * dominance;
      }
    }
  }
  
  return result;
}



