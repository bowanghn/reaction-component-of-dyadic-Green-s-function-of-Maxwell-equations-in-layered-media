/********************************************************************************************************************/
/*																											        */
/*  Computatioin of float order Cylindrical Bessel functions                                                        */
/*         J_{\nu}(z), Y_{\nu}(z), K_{\nu}(z),  I_{\nu}(z), H_{\nu}^{(1)}(z), H_{\nu}^{(1)}(z)                      */
/*  and spherical Bessel functions:                                                                                 */
/*         j_{n}(z), y_{n}(z), k_{n}(z),  i_{n}(z), h_{n}^{(1)}(z), h_{n}^{(1)}(z)                      */
/*   with real argument z using algorithm from the paper:                                                       */
/*        Computation of Bessel Functions of Complex Argument										                */
/*																													*/
/*  Copyright 2025  Heng Yuan and Bo Wang																            */
/*																													*/
/********************************************************************************************************************/

#ifndef SPECIAL_FUNCTION_BESSEL_H_
#define SPECIAL_FUNCTION_BESSEL_H_

#include <complex>
#include <iostream>
#include <cmath>

using dcomplex_t = std::complex<double>;

/// 复现论文：Computation of Bessel Functions of Complex Argument
void compute_B_k(int k, double n, std::complex<double> z, std::complex<double> *rtval);
unsigned long compute_k_0(double n, std::complex<double> z);

/// Cylindrical Bessel functions for real z
// 第一类修正Bessel函数I_{nu}(iz): real z, real nu
std::complex<double> cbessel_Inix(double nu, double z);
// 第二类修正Bessel函数K_{nu}(iz): real z, real nu
std::complex<double> cbessel_Knix(double nu, double z);
// 第一类Bessel函数J_{nu}(z): real z, real nu
std::complex<double> bessel_Jn(double nu, double z);
// 第二类Bessel函数Y_{nu}(z): real z, real nu
std::complex<double> bessel_Yn(double nu, double z);
// 第一类Hankel函数H^{(1)}_{nu}(z): real z, real nu
std::complex<double> bessel_Hn1(double nu, double z);
// 第二类Hankel函数H^{(2)}_{nu}(z): real z, real nu
std::complex<double> bessel_Hn2(double nu, double z);
// 第一类修正Bessel函数I_{nu}(z): real z, real nu
std::complex<double> bessel_In(double nu, double z);
// 第二类修正Bessel函数K_{nu}(z): real z, real nu
std::complex<double> bessel_Kn(double nu, double z);

/// 数组计算

int warningIn(double nu, double z);
int warningInix(double nu, double z);
int warningKnix(double nu, double z);
int warningKn(double nu, double z);
int warningJn(double nu, double z);
// 第一类修正Bessel函数I_n(z): real z, integer n=0,1,\cdots,nu
void bessel_In(int nu, double z, std::complex<double> *In);
// 第二类修正Bessel函数K_n(z): real z, integer n=0,1,\cdots,nu
void bessel_Kn(int nu, double z, std::complex<double> *Kn);
// 第一类修正Bessel函数I_n(iz): real z, integer n=0,1,\cdots,nu
void cbessel_Inix(int nu, double z, std::complex<double> *Inn);
// 第二类修正Bessel函数K_n(iz): real z, integer n=0,1,\cdots,nu
void cbessel_Knix(int nu, double z, std::complex<double> *Kn);
// 第一类Bessel函数J_n(z): real z, integer n=0,1,\cdots,nu
void bessel_Jn(int nu, double z, std::complex<double> *Jn);
// 第二类Bessel函数Y_n(z): real z, integer n=0,1,\cdots,nu
void bessel_Yn(int nu, double z, std::complex<double> *Yn);
// 第一类Hankel函数H^{(2)}_{nu}(z): real z, integer n=0,1,\cdots,nu
void bessel_Hn1(int nu, double z, std::complex<double> *Hn);
// 第二类Hankel函数H^{(2)}_{nu}(z): real z, integer n=0,1,\cdots,nu
void bessel_Hn2(int nu, double z, std::complex<double> *Hn);

/// Sperical Bessel functions for real z
// 第一类球Bessel函数j_{nu}(z): real z, integer nu
double bessel_jn(int nu, double z);
// 第二类球Bessel函数y_{nu}(z): real z, integer nu
double bessel_yn(int nu, double z);
// 修正球Bessel函数i^{(1)}_{nu}(z): real z, integer nu
double bessel_in1(int nu, double z);
// 修正球Bessel函数y^{(2)}_{nu}(z): real z, integer nu
double bessel_in2(int nu, double z);
// 修正球Bessel函数k_{nu}(z): real z, integer nu
double bessel_kn(int nu, double z);
// 第一类球Hankel函数h^{(1)}_{nu}(z): real z, integer nu
std::complex<double> bessel_hn1(int nu, double z);
// 第二类球Hankel函数h^{(2)}_{nu}(z): real z, integer nu
std::complex<double> bessel_hn2(int nu, double z);

// 第一类球Bessel函数j_n(z): real z, integer n=0,1,\cdots,nu
void bessel_jn(int nu, double z, double *rtval);
// 第二类球Bessel函数y_n(z): real z, integer n=0,1,\cdots,nu
void bessel_yn(int nu, double z, double *rtval);
// 修正球Bessel函数i^{(1)}_n(z): real z, integer n=0,1,\cdots,nu
void bessel_in1(int nu, double z, double *rtval);
// 修正球Bessel函数i^{(2)}_n(z): real z, integer n=0,1,\cdots,nu
void bessel_in2(int nu, double z, double *rtval);
// 修正球Bessel函数k_n(z): real z, integer n=0,1,\cdots,nu
void bessel_kn(int nu, double z, double *rtval);
// 第一类球Hankel函数h^{(1)}_n(z): real z, integer n=0,1,\cdots,nu
void bessel_hn1(int nu, double z, std::complex<double> *rtval);
// 第二类球Hankel函数h^{(2)}_n(z): real z, integer n=0,1,\cdots,nu
void bessel_hn2(int nu, double z, std::complex<double> *rtval);

#endif
