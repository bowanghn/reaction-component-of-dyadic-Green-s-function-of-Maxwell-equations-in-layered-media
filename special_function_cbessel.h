/********************************************************************************************************************/
/*																											        */
/*  Computatioin of float order Cylindrical Bessel functions                                                        */
/*         J_{\nu}(z), Y_{\nu}(z), K_{\nu}(z),  I_{\nu}(z), H_{\nu}^{(1)}(z), H_{\nu}^{(1)}(z)                      */
/*  and spherical Bessel functions:                                                                                 */
/*         j_{\nu}(z), y_{\nu}(z), k_{\nu}(z),  i_{\nu}(z), h_{\nu}^{(1)}(z), h_{\nu}^{(1)}(z)                      */
/*   with complex argument z using algorithm from the paper:                                                       */
/*        Computation of Bessel Functions of Complex Argument										                */
/*																													*/
/*  Copyright 2025  Heng Yuan and Bo Wang																            */
/*																													*/
/********************************************************************************************************************/

#ifndef SPECIAL_FUNCTION_CBESSEL_H_
#define SPECIAL_FUNCTION_CBESSEL_H_

#include <complex>
#include <iostream>
#include <cmath>
#include <cstdlib>

using dcomplex_t = std::complex<double>;

/// 复现论文：Computation of Bessel Functions of Complex Argument
void compute_B_k(int k, double n, std::complex<double> z, std::complex<double> *rtval);
unsigned long compute_k_0(double n, std::complex<double> z);

/// Cylindrical Bessel functions

// 第一类修正Bessel函数I_{nu}(z): complex z, real nu
std::complex<double> cbessel_In(double nu, std::complex<double> z);
// 第二类修正Bessel函数K_{nu}(z): complex z, real nu
std::complex<double> cbessel_Kn(double nu, std::complex<double> z);
// 第一类Bessel函数J_{nu}(z): complex z, real nu
std::complex<double> cbessel_Jn(double nu, std::complex<double> z);
// 第二类Bessel函数Y_{nu}(z): complex z, real nu
std::complex<double> cbessel_Yn(double nu, std::complex<double> z);
// 第一类Hankel函数H^{(1)}_{nu}(z): complex z, real nu
std::complex<double> cbessel_Hn1(double nu, std::complex<double> z);
// 第二类Hankel函数H^{(2)}_{nu}(z): complex z, real nu
std::complex<double> cbessel_Hn2(double nu, std::complex<double> z);

/// 数组计算

int warningIn(double nu, dcomplex_t z);
int warningKn(double nu, dcomplex_t z);
int warningJn(double nu, dcomplex_t z);
// 第一类修正Bessel函数I_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_In(int nu, std::complex<double> z, std::complex<double> *In);
// 第二类修正Bessel函数K_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_Kn(int nu, std::complex<double> z, std::complex<double> *Kn);
// 第一类Bessel函数J_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_Jn(int nu, std::complex<double> z, std::complex<double> *Jn);
// 第二类Bessel函数Y_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_Yn(int nu, std::complex<double> z, std::complex<double> *Yn);
// 第一类Hankel函数H^{(2)}_{nu}(z): complex z, integer n=0,1,\cdots,nu
void cbessel_Hn1(int nu, std::complex<double> z, std::complex<double> *Hn);
// 第二类Hankel函数H^{(2)}_{nu}(z): complex z, integer n=0,1,\cdots,nu
void cbessel_Hn2(int nu, std::complex<double> z, std::complex<double> *Hn);

/// Sperical Bessel functions

// 第一类球Bessel函数j_{nu}(z): complex z, integer nu
std::complex<double> cbessel_jn(int nu, std::complex<double> z);
// 第二类球Bessel函数y_{nu}(z): complex z, integer nu
std::complex<double> cbessel_yn(int nu, std::complex<double> z);
// 修正球Bessel函数i^{(1)}_{nu}(z): complex z, integer nu
std::complex<double> cbessel_in1(int nu, std::complex<double> z);
// 修正球Bessel函数y^{(2)}_{nu}(z): complex z, integer nu
std::complex<double> cbessel_in2(int nu, std::complex<double> z);
// 修正球Bessel函数k_{nu}(z): complex z, integer nu
std::complex<double> cbessel_kn(int nu, std::complex<double> z);
// 第一类球Hankel函数h^{(1)}_{nu}(z): complex z, integer nu
std::complex<double> cbessel_hn1(int nu, std::complex<double> z);
// 第二类球Hankel函数h^{(2)}_{nu}(z): complex z, integer nu
std::complex<double> cbessel_hn2(int nu, std::complex<double> z);

/// 数组计算

// 第一类球Bessel函数j_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_jn(int nu, std::complex<double> z, std::complex<double> *rtval);
// 第二类球Bessel函数y_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_yn(int nu, std::complex<double> z, std::complex<double> *rtval);
// 修正球Bessel函数i^{(1)}_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_in1(int nu, std::complex<double> z, std::complex<double> *rtval);
// 修正球Bessel函数i^{(2)}_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_in2(int nu, std::complex<double> z, std::complex<double> *rtval);
// 修正球Bessel函数k_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_kn(int nu, std::complex<double> z, std::complex<double> *rtval);
// 第一类球Hankel函数h^{(1)}_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_hn1(int nu, std::complex<double> z, std::complex<double> *rtval);
// 第二类球Hankel函数h^{(2)}_n(z): complex z, integer n=0,1,\cdots,nu
void cbessel_hn2(int nu, std::complex<double> z, std::complex<double> *rtval);

#endif
