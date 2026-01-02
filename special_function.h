// =============================================================================
// Two dimensional Multilevel Fast Multipole Methods (MLFMM3D)
//
//  Copyright (c) 2021-2023, Hunan Normal University,
//  All rights reserved.
//
//  This software was created at the Hunan Normal University for Research and
//  education on large scale particle simulation.
// =============================================================================



#ifndef __MLFMM3D_SPECIAL_FUNCTION_H__
#define __MLFMM3D_SPECIAL_FUNCTION_H__


/// \file
/// \brief Declaration of special functions



#include <cstdlib>
#include <cmath>
#include <map>
#include <cassert>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>  
#include <fstream>

// #include "types.h"
// #include "index.h"
// #include "point.h"
// #include "special_function_bessel.h"
#include "special_function_cbessel.h"

namespace MLFMM3D {

struct builtin_cmp {
  bool operator()(const double &a, const double &b) const {
    // For builtin kernels, the smallest gap between key values of the
    // rotation matrix map is 0.01. This operator compares the first 6
    // digits and should be sufficient.
    double aa = floor(a * 1000000.0) / 100000.0;
    double bb = floor(b * 1000000.0) / 100000.0;
    if (aa == bb)
      return false;
    return aa < bb;
  }
};

using builtin_map_t = std::map<double, double *, builtin_cmp>;

inline double getticks(void)
{
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (double)(tv.tv_sec * 1e6 + tv.tv_usec);
}

inline size_t get_memory_usage() {
    std::ifstream statm("/proc/self/statm");
    size_t size, resident, share, text, lib, data, dt;
    statm >> size >> resident >> share >> text >> lib >> data >> dt;
    statm.close();
    long page_size = sysconf(_SC_PAGESIZE); // 获取页面大小（字节）
    return resident * page_size;
}

/// Offset of coefficient (*)_n^m, where 0 <= m <= n
inline int midx(const int n, const int m) {
  return n * (n + 1) / 2 + m;
}

/// Offset of coefficient (*)_n^m, where -n <= m <= n
inline int lidx(const int n, const int m) {
  return n * (n + 1) + m;
}

inline int didx(const int n, const int mp, const int m) {
  return n * (n + 1) * (4 * n - 1) / 6 + mp * (2 * n + 1) + n + m;
}

inline int hidx(const int n, const int mp, const int m) {
  return n * (2 * n - 1) * (2 * n + 1) / 3 + (mp + n) * (2 * n + 1) + n + m;
}

inline int sidx(int n, int m, int np, int p) {
  return midx(n, m) * (p + 1) + np;
}

inline int fidx(int nu, int mu, int n, int m, int p) {
  return lidx(nu, mu) * (p + 1) * (p + 2)/2 + midx(n, m);
}

inline int tidx(int n, int m, int k) {
  return n*(n+1)*(2*n+1)/6 + m*(n+1)+k;
}

inline double pow_m1(const int m) {    //(-1)^m
  return (m % 2 ? -1.0 : 1.0);
}

inline dcomplex_t pow_m_i(const int m) {   // (-i)^m
  dcomplex_t term(0, 1.0);
  return (m % 2 ? pow_m1((m-1)/2)*term : pow_m1(m/2));
}

void Chebyshevpoly(int l, dcomplex_t z, dcomplex_t *T);

//T_n(az+b)=\sum_{k=0}^nc_{nk}T_k(z) >>>> c_{nk}^{ab},k=0,1,...,n
void ChebyshevpolyExp(int l, double a, double b, double *c);

//\hat{P}_n^m(cos\theta)三角级数展开
void sphPlmTriExp(int l, int m, double *c);

//\hat{P}_n^m(cos\theta)=\tau_{nm}(\theta)\sum_{k=0}^{K_n}B_{nm}^kT_n(cos2\theta) >>>> B_{nm}^k
void sphPlmChebyshevExp(int l, int m, double *c);

void sphPlm(int n, double x, double *P) ;

void sphPlm(int n, std::complex<double> z, std::complex<double> *P);

double gammaln(double z);



// Bessel函数i_n(z)的渐近主体余项u_n^{(i)}
void bessel_in_remaining(int n, double z, double *un);

// Bessel函数k_n(z)的渐近主体余项u_n^{(k)}
void bessel_kn_remaining(int n, double z, double *u);

// i_n(r)k_n(S)  ,  r<S
void bessel_in_scaled(int n, double r, double S, double *rho);

// k_n(r)/k_n(S)  ,  r>S
void bessel_kn_scaled(int n, double r, double S, double *rho);

// Bessel函数j_n(z)的渐近主体余项u_n^{(j)}
void bessel_jn_remaining(int n, double z, double *un);

// Bessel函数y_n(z)的渐近主体余项u_n^{(y)}
void bessel_yn_remaining(int n, double z, double *u);

// j_n(r)h^{(1)}(S)  ,  r<S
void bessel_jn_scaled(int n, double r, double S, dcomplex_t *rho);

// Bessel函数y_n(z)的渐近主体余项u_n^{(y)}
void bessel_hn1_remaining(int n, double S, dcomplex_t *rho);

// h_n^{(1)}(r)/h_n^{(1)}(S)  ,  r>S
void bessel_hn1_scaled(int n, double r, double S, dcomplex_t *rho);

// r^nh_{n-1}^{(1)}(r) / r^{n+1}h_n^{(1)}(r) , n>=1    
void bessel_hn1_divided(int n, double S, dcomplex_t *rho);

// r^{n+1}h_n^{(1)}(r)/[S^{n+1}h_n^{(1)}(S)]  ,  r>S  >>> bessel_hn1_scaled 
void bessel_Znh1_scaled(int n, double* r_vec, double S, dcomplex_t *rho, dcomplex_t *rho_nabla, dcomplex_t *rho_hessian);

// r^{-n}j_n(r)S^{n+1}h_n^{(1)}(S)  ,  r<S  >>> bessel_jn_scaled 
void bessel_Znj_scaled(int n, double* r_vec, double S, dcomplex_t *rho, dcomplex_t *rho_nabla, dcomplex_t *rho_hessian);

// H(x,y,z)=r^nY_n^m(\theta,\phi)  >>> N>=n>=m>=0
void RnProdSphYnm(int N, double* r_vec,dcomplex_t *Hnm, dcomplex_t *grad_Hnm=nullptr,dcomplex_t *hessian_Hnm=nullptr);

// I(x,y,z)=r^{-n-1}Y_n^m(\theta,\phi)  >>> N>=n>=m>=0
void SphYnmDivideRn(int N, double* r_vec,dcomplex_t *Inm, dcomplex_t *grad_Inm=nullptr, dcomplex_t *hessian_Inm=nullptr);

// compute the gradient of (kS)^{-1}*(kr)^{-n}j_n(kr)(kS)^{n+1}h_n^{(1)}(S)*H_n^m(x/S,y/S,z/S) 
void Grad_jn_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *H);

// compute the gradient of (kr)^{n+1}h_n^{(1)}(r)/[(kS)^{n+1}h_n^{(1)}(S)]*I_n^m(x/S,y/S,z/S) 
void Grad_hn1_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *H);

// compute the Hessian of (kS)^{-1}*(kr)^{-n}j_n(r)(kS)^{n+1}h_n^{(1)}(S)*H_n^m(x/S,y/S,z/S)
void Hessian_jn_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *H);

// compute the Hessian (kr)^{n+1}h_n^{(1)}(r)/[(kS)^{n+1}h_n^{(1)}(S)]*I_n^m(x/S,y/S,z/S)
void Hessian_hn1_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *H);

} // namespace MLFMM3D


#endif // __MLFMM3D_SPECIAL_FUNCTION_H__
