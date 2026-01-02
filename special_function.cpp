// =============================================================================
// Two dimensional Multilevel Fast Multipole Methods (MLFMM3D)
//
//  Copyright (c) 2021-2023, Hunan Normal University,
//  All rights reserved.
//
//  This software was created at the Hunan Normal University for Research and
//  education on large scale particle simulation.
// =============================================================================



/// \file src/special_function.cc
/// \brief Implementation of special functions


#include <algorithm>

#include "special_function.h"

namespace MLFMM3D {

#define epsilon 10E-16

//const double M_SQRTPI = 0.9189385332046727417803297L;

void sphPlm(int n, double x, double *P) {
  double fourpi=16.0*atan(1.0);
  double u = -sqrt(1.0 - x * x);
  P[midx(0, 0)] = sqrt(1.0/fourpi);
  for (int i = 1; i <= n; i++) {
    P[midx(i, i)] = -P[midx(i - 1, i - 1)] * u * (2 * i - 1)*sqrt((2.0*i+1)/(2.0*i*(2.0*i-1)*(2.0*i-1)));
  }

  for (int i = 0; i < n; i++) {
    P[midx(i + 1, i)] = P[midx(i, i)] * x * (2 * i + 1)*sqrt((2.0*i+3)/((2.0*i+1)*(2.0*i+1)));
  }

  for (int m = 0; m <= n; m++) {
    for (int ell = m + 2; ell <= n; ell++) {
      P[midx(ell, m)] = ((2.0 * ell - 1) * x * P[midx(ell - 1, m)]*sqrt((2.0*ell+1)/(2.0*ell-1)*(1.0*ell-m)/(1.0*ell+m)) -
                         (ell + m - 1) * P[midx(ell - 2, m)]*sqrt((2.0*ell+1)/(2.0*ell-3)*(1.0*ell-m)/(1.0*ell+m)*(1.0*ell-m-1)/(1.0*ell+m-1))) / (ell - m);
    }
  }
}

void sphPlm(int n, std::complex<double> z, std::complex<double> *P)
{
  double fourpi=4.0*M_PI;

  std::complex<double> ri(0.0, 1.0);
  std::complex<double> u=ri*sqrt(z-1.0)*sqrt(z+1.0);

  P[midx(0, 0)] = sqrt(1.0/fourpi);
  for (int i = 1; i <= n; i++)
  {
    P[midx(i, i)] = -P[midx(i - 1, i - 1)] * u * (2.0 * i - 1)*sqrt((2.0*i+1)/(2.0*i*(2.0*i-1)*(2.0*i-1)));
  }

  for (int i = 0; i < n; i++)
  {
    P[midx(i + 1, i)] = P[midx(i, i)] * z * (2.0 * i + 1)*sqrt((2.0*i+3)/((2.0*i+1)*(2.0*i+1)));
  }

  for (int m = 0; m <= n; m++)
  {
    for (int ell = m + 2; ell <= n; ell++)
    {
      P[midx(ell, m)] = ((2.0 * ell - 1) * z * P[midx(ell - 1, m)]*sqrt((2.0*ell+1)/(2.0*ell-1)*(1.0*ell-m)/(1.0*ell+m)) -
               1.0*(ell + m - 1) * P[midx(ell - 2, m)]*sqrt((2.0*ell+1)/(2.0*ell-3)*(1.0*ell-m)/(1.0*ell+m)*(1.0*ell-m-1)/(1.0*ell+m-1))) / (1.0*ell - m);
    }
  }
}

void Chebyshevpoly(int l, dcomplex_t z, dcomplex_t *T){    //l+1
    dcomplex_t I(0,1);
    dcomplex_t expt   = z+I*sqrt(1.0-z*z);
    dcomplex_t expt_1 = z-I*sqrt(1.0-z*z);
    dcomplex_t expt_power[2*l+1];
    expt_power[l]=dcomplex_t{1.0,0.0};
    for(int i=1;i<=l;i++){
        expt_power[l+i]=expt_power[l+i-1]*expt;
        expt_power[l-i]=expt_power[l-i+1]*expt_1;
    }
    for(int n=0;n<l+1;n++){
        T[n]=(expt_power[l+n]+expt_power[l-n])/2.0;
    }
}

//  A_{lm}^{k}, k=[(l+1)/2],[(l+1)/2]-1,...,[(l+1)/2]-[l/2] ----- [(l+1)/2]-[l/2]= 0 if l%2==0 else 1
void sphPlmTriExp(int l, int m, double *c){
    int am=abs(m);
    double pi=4.0*atan(1.0);
    if (l==0){
        c[0]=1.0/sqrt(4.0*pi);//A_{00}^{0}
        return;
    }
    if(l==1){
        if (am==0)
            c[0]=sqrt(3.0/(4.0*pi));//A_{10}^{1}
        else
            c[0]=sqrt(3.0/(8.0*pi));//A_{11}^{1} ---- 含(-1)^m
        return;
    }
    double dlm=sqrt(exp(2.0*gammaln(0.5+l)-gammaln(1.0*(l-m+1))-gammaln(1.0*(l+m+1)))*(2.0*l+1.0))/pi;
    if (l%2==0){//[A_{lm}^{l/2},A_{lm}^{l/2-1},...,A_{lm}^{0}] --- [l/2]+1个数
        int k=l/2;//A_{lm}^{l/2}
        if (am%2==0){
            c[k]=dlm;
            if ((am/2)%2!=0)
                c[k]=-c[k];
        }else{
            c[k]=dlm;
            if (((am+3)/2)%2!=0)// (-1)^{(m+1)/2+m}=(-1)^{(m+1)/2+1} ---- 含(-1)^m
                c[k]=-c[k];
        }
        k--;//A_{lm}^{l/2-1}
        c[k]=c[k+1]*2.0*(2.0*am*am-l)/(2-4*l);//a_{l/2+1}=(2m^2-l)/(1-2l)
        for (k=l/2; k>2; k--){//A_{lm}^{k-2}
            double ak=2.0*(2.0*am*am-l*(l+1)+4*(k-1)*(k-1))/(2.0*(k-2)*(2*k-3)-l*(l+1));
            double bk=1.0*(l*(l+1)-2*k*(2*k-1))/(2.0*(k-2)*(2*k-3)-l*(l+1));
            c[k-2]=c[k-1]*ak+c[k]*bk;
        }
        if (am%2==0){
            if (l==2)//A_{lm}^{0}
                c[0]=c[1]*(l*(l+1)-2)/(4*(l*(l+1)/2-am*am));
            else{
                double a2=2.0*(2.0*am*am-l*(l+1)+4)/(-1.0*l*(l+1));
                double b2=1.0*(l*(l+1)-12)/(-1.0*l*(l+1));
                c[0]=(a2*c[1]+c[2]*b2)/2.0;

            }
        }
        else{//l-even,m-odd >>> A_{lm}^{0}=0
            c[0]=0.0;
        }
    }
    else{//[A_{lm}^{(l+1)/2},A_{lm}^{(l+1)/2-1},...,A_{lm}^{1}] --- [l/2]+1个数
        int k=(l+1)/2;
        if (am%2==0){//A_{lm}^{(l+1)/2}
            c[k-1]=dlm;
            if ((am/2)%2!=0)
                c[k-1]=-c[k-1];
        }
        else{
            c[k-1]=dlm;
            if (((am+1)/2)%2==0)// (-1)^{(m+1)/2+m}=(-1)^{(m+1)/2+1} ---- 含(-1)^m
                c[k-1]=-c[k-1];
        }
        k--;//A_{lm}^{(l-1)/2}
        c[k-1]=c[k]*2.0*(2.0*am*am-l)/(2.0-4*l);//a_{(l+1)/2+1}=(2m^2-l)/(1-2l)
        for (k=(l+1)/2; k>2; k--){//A_{lm}^{k-2}
            double ak=2.0*(2.0*am*am-l*(l+1)+(2*k-3)*(2*k-3))/((2*k-5)*(2*k-4)-l*(l+1));
            double bk=1.0*(l*(l+1)-2*(k-1)*(2*k-1))/((2*k-5)*(2*k-4)-l*(l+1));
            c[k-3]=c[k-2]*ak+c[k-1]*bk;
        }
    }

    if (m<0){
        if (m%2!=0){
            for (int k=0; k<(l+1)/2; k++){
                c[k]=-c[k];
            }
        }
    }
}

void sphPlmChebyshevExp(int l, int m, double *c){//[n/2]+1 if n-odd,m-even else [n/2]
    int am=abs(m);
    if (l%2==0 && am%2==0){//[A_{lm}^{l/2},A_{lm}^{l/2-1},...,A_{lm}^{0}] --- [l/2]+1个数
        sphPlmTriExp(l,m,c);
    }
    if (l%2==0 && am%2==1){//[B_{lm}^{l/2},B_{lm}^{l/2-1},...,B_{lm}^{0}] --- [l/2]+1个数
        double c1[l/2+1],c2[l/2+1];
        sphPlmTriExp(l,m-1,c1);
        sphPlmTriExp(l,m+1,c2);
        for(int k=0;2*k<=l;k++){
            c[k]=(sqrt((l+m+1.0)*(l-m))*c2[k]+sqrt((l-m+1.0)*(l+m))*c1[k])/(2.0*am);
        }
    }
    if (l%2==1 && am%2==1){//[B_{lm}^{(l-1)/2},B_{lm}^{l/2-1},...,B_{lm}^{0}] --- [l/2]+1个数
        double c1[(l-1)/2+1],c2[(l-1)/2+1];
        sphPlmTriExp(l-1,m-1,c1);
        if(l>am){
            sphPlmTriExp(l-1,m+1,c2);
        }
        for(int k=0;2*k<=l-1;k++){
            if(l==am){c2[k]=0.0;}
            c[k]=sqrt((2.0*l+1.0)/(2.0*l-1.0))*(sqrt((l-m-1.0)*(l-m))*c2[k]+sqrt((l+m-1.0)*(l+m))*c1[k])/(2.0*am);
        }
    }
    if (l%2==1 && am%2==0){//[B_{lm}^{(l+1)/2},B_{lm}^{l/2-1},...,B_{lm}^{0}] --- [l/2]+2个数
        double c1[(l-1)/2+1],c2[(l+1)/2+1];
        sphPlmTriExp(l-1,m,c1);
        sphPlmTriExp(l+1,m,c2);
        for(int k=0;2*k<=l-1;k++){
            c[k]=sqrt(1.0*(l-m)*(l+m)/(2.0*l-1.0)/(2.0*l+1.0))*c1[k]+sqrt(1.0*(l-m+1.0)*(l+m+1.0)/(2.0*l+1.0)/(2.0*l+3.0))*c2[k];
        }
        c[(l+1)/2]=sqrt(1.0*(l-m+1.0)*(l+m+1.0)/(2.0*l+1.0)/(2.0*l+3.0))*c2[(l+1)/2];
    }
    if (m<0){
        if (am%2!=0){
            for (int k=0; k<(l+1)/2; k++){
                c[k]=-c[k];
            }
        }
    }
}

void ChebyshevpolyExp(int l, double a, double b, double *c){    //midx(l,l)+1
    c[midx(0,0)]=1.0;
    for(int n=1;n<=l;n++){
        c[midx(n,n)]=c[midx(n-1,n-1)]*a;
    }
    c[midx(1,0)]=b;
    c[midx(2,1)]=2*a*c[midx(1,0)]+2*b*c[midx(1,1)];
    for(int n=3;n<=l;n++){
        c[midx(n,n-1)]=c[midx(n-1,n-2)]*a+2*b*c[midx(n-1,n-1)];
    }
    if(l>=4){
        for(int s=l-2;s>=2;s--){
            int ls=l-s;
            c[midx(ls,0)]=a*c[midx(ls-1,1)]+2*b*c[midx(ls-1,0)]-c[midx(ls-2,0)];
            c[midx(ls+1,1)]=2*a*c[midx(ls,0)]+a*c[midx(ls,2)]+2*b*c[midx(ls,1)]-c[midx(ls-1,1)];
            for(int n=ls+2;n<=l;n++){//C_{ls}
                c[midx(n,n-ls)]=a*(c[midx(n-1,n-ls-1)]+c[midx(n-1,n-ls+1)])+2*b*c[midx(n-1,n-ls)]-c[midx(n-2,n-ls)];
            }
        }  
    }
    if(l>=2){
        if (l>=3){
            c[midx(l-1,0)]=a*c[midx(l-2,1)]+2*b*c[midx(l-2,0)]-c[midx(l-3,0)];
            c[midx(l,1)]=2.0*a*c[midx(l-1,0)]+a*c[midx(l-1,2)]+2.0*b*c[midx(l-1,1)]-c[midx(l-2,1)]; 
        } 
        c[midx(l,0)]=a*c[midx(l-1,1)]+2*b*c[midx(l-1,0)]-c[midx(l-2,0)];
    }
}

/* GAMMALOG  Natural Log of the Gamma function valid in the entire complex plane.
%           This routine uses an excellent Lanczos series approximation
%           for the complex ln(Gamma) function.
%
%usage: [f] = gammaln(z)
%             z may be complex and of any size.
%             Also  n! = prod(1:n) = exp(gammalog(n+1))
%
%tested under version 5.3.1
%
%References: C. Lanczos, SIAM JNA  1, 1964. pp. 86-96
%            Y. Luke, "The Special ... approximations", 1969 pp. 29-31
%            Y. Luke, "Algorithms ... functions", 1977
%            J. Spouge,  SIAM JNA 31, 1994. pp. 931
%            W. Press,  "Numerical Recipes"
%            S. Chang, "Computation of special functions", 1996
%
%see also:   GAMMA GAMMALN GAMMAINC PSI
%see also:   mhelp GAMMA
%see also:   mhelp lnGAMMA

%Paul Godfrey
%pgodfrey@conexant.com
%07-13-01
**************************************************************************/
double gammaln(double z){
    if (z<=0){
        std::cout<<"Error: ==> in double gammaln(double z)."<<std::endl;
        std::cout<<"Error: The function gammaln only define for z>0."<<std::endl;
        exit(1);
    }
    double f = 0.0;
    if (z==1||z==2){
        return f;
    }

    //Lanczos approximation for the complex plane

    double g=607.0/128.0;   // best results when 4<=g<=5

    double c[15] = {  0.99999999999999709182,
          57.156235665862923517,
         -59.597960355475491248,
          14.136097974741747174,
          -0.49191381609762019978,
            .33994649984811888699e-4,
            .46523628927048575665e-4,
           -.98374475304879564677e-4,
            .15808870322491248884e-3,
           -.21026444172410488319e-3,
            .21743961811521264320e-3,
           -.16431810653676389022e-3,
            .84418223983852743293e-4,
           -.26190838401581408670e-4,
            .36899182659531622704e-5};

    double s=0;
    for (int k=14; k>=1; k--){
        s=s+c[k]/(z+(k-1.0));
    }

    double zg=z+g-0.5;
    double spi= 0.9189385332046727417803297;

    f=(spi + log(c[0]+s)) - zg + (z-0.5)*log(zg);

    return f;
}



// Bessel函数i_n(z)的渐近主体余项u_n^{(i)}
void bessel_in_remaining(int n, double z, double *un)
{
  // double epsilon = 1e-16; // u_n期望误差
  double z2 = z * z;
  int N;
  if ((2 * n + 1) * (2 * n + 3) > z2)
  {
    double g1 = exp(8 * log(z) - log(epsilon) - log(2 * n + 1) - 3 * log(2 * n + 3) - 3 * log(2 * n + 9)) + 3;
    double g2 = sqrt(exp((8 * log(z) - log(epsilon) - log(2 * n + 1) - log(2 * n + 3)) / 3) + 9);
    int g = (g1 >= g2 ? ceil(g2 / 2) : ceil(g1 / 2));
    N = (g >= n + 3 ? g : n + 3);
  }
  else
  {
    double g1 = z2 / (2 * n + 1) + 3;
    double g2 = sqrt(exp(2 * log(z) - log(epsilon) / 3) + 9);
    double g3 = exp(8 * log(z) - log(epsilon) - log(2 * n + 1) - 3 * log(2 * n + 3) - 3 * log(2 * n + 9)) + 3;
    double g4 = sqrt((2 * n + 3) * (2 * n + 9) + 9);
    int h = (g1 <= g2 ? ceil(g1 / 2) : ceil(g2 / 2));
    int k = (g3 <= g4 ? ceil(g3 / 2) : ceil(g4 / 2));
    N = (h >= k ? h : k);
  }
  double *u_line = new double[N + 1];
  u_line[N] = 1.0;
  u_line[N - 1] = 1.0;
  for (int k = N - 1; k >= 1; k--)
  {
    u_line[k - 1] = u_line[k] + u_line[k + 1] * z2 / (2 * k + 1) / (2 * k + 3);
  }
  double alpha = u_line[1] * (exp(-z) * (z * z / 3 + z + 1)) + u_line[2] * (z * z / 15 * (z + 1) * (exp(-z)));
  for (int k = 0; k <= n; k++)
  {
    un[k] = u_line[k] / alpha;
  }
  delete[] u_line;
}

// Bessel函数k_n(z)的渐近主体余项u_n^{(k)}
void bessel_kn_remaining(int n, double z, double *un)
{
  un[0] = exp(-z);
  double z2 = z * z;
  if (n >= 1)
  {
    un[1] = exp(-z) * (z + 1);
    for (int k = 2; k <= n; k++)
    {
      un[k] = un[k - 1] + un[k - 2] * z2 / (2 * k - 1) / (2 * k - 3);
    }
  }
}

// k_n(r)/k_n(S)  ,  r>S
void bessel_kn_scaled(int n, double r, double S, double *rho)
{
  double *knr = new double[n + 1];
  double *kns = new double[n + 1];
  double t = S / r;
  double A = 1.0;
  bessel_kn_remaining(n, r, knr);
  bessel_kn_remaining(n, S, kns);
  for (int k = 0; k <= n; k++)
  {
    A = A * t;
    rho[k] = A * knr[k] / kns[k];
  }
  delete[] knr;
  delete[] kns;
}

// i_n(r)k_n(S)  ,  r<S
void bessel_in_scaled(int n, double r, double S, double *rho)
{
  double *inr = new double[n + 1];
  double *kns = new double[n + 1];
  double t = r / S;
  double A = 1.0;
  double pi = M_PI;
  bessel_in_remaining(n, r, inr);
  bessel_kn_remaining(n, S, kns);

  for (int k = 0; k <= n; k++)
  {

    rho[k] = A * pi / 2 / (2 * k + 1) / S * inr[k] * kns[k];
    A = A * t;
  }

  delete[] inr;
  delete[] kns;
}

// Bessel函数j_n(z)的渐近主体余项u_n^{(j)} >>> SphericalBesselFun_jn_AsymptoticResidue
void bessel_jn_remaining(int n, double z, double *un)
{
  // double epsilon = 1e-16; // u_n期望误差
  double z2 = z * z;
  int N;
  if ((2 * n + 1) * (2 * n + 3) > z2)
  {
    double g1 = exp(8 * log(z) - log(epsilon) - log(2 * n + 1) - 3 * log(2 * n + 3) - 3 * log(2 * n + 9)) + 3;
    double g2 = sqrt(exp((8 * log(z) - log(epsilon) - log(2 * n + 1) - log(2 * n + 3)) / 3) + 9);
    int g = (g1 >= g2 ? ceil(g2 / 2) : ceil(g1 / 2));
    N = (g >= n + 3 ? g : n + 3);
  }
  else
  {
    double g1 = z2 / (2 * n + 1) + 3;
    double g2 = sqrt(exp(2 * log(z) - log(epsilon) / 3) + 9);
    N = (g1 >= g2 ? ceil(g1 / 2) : ceil(g2 / 2));
  }

  double *u_line = new double[N + 1];
  u_line[N] = 1.0;
  u_line[N - 1] = 1.0;
  for (int k = N; k >= 2; k--)
  {
    u_line[k - 2] = u_line[k - 1] - u_line[k] * z2 / (2 * k - 1) / (2 * k + 1);
  }
  double alpha = u_line[0] * (cos(z) + z * sin(z)) - u_line[1] * cos(z) * z2 / 3;
  for (int k = 0; k <= n; k++)
  {
    un[k] = u_line[k] / alpha;
  }
  delete[] u_line;
}

// Bessel函数y_n(z)的渐近主体余项u_n^{(y)} >>> SphericalBesselFun_yn_AsymptoticResidue
void bessel_yn_remaining(int n, double z, double *un)
{
  un[0] = cos(z);
  double z2 = z * z;
  if (n >= 1)
  {
    un[1] = cos(z) + z * sin(z);
    for (int k = 2; k <= n; k++)
    {
      un[k] = un[k - 1] - un[k - 2] * z2 / (2 * k - 1) / (2 * k - 3);
    }
  }
}

// h_n^{(1)}(r)/h_n^{(1)}(S)  ,  r>S  >>> bessel_hn1_scaled
void bessel_hn1_scaled(int n, double r, double S, dcomplex_t *rho)
{
  double *u_y_r = new double[n + 1];
  double *u_y_S = new double[n + 1];
  double *u_j_r = new double[n + 1];
  double *u_j_S = new double[n + 1];
  double t = S / r;
  double tpower = t;
  bessel_yn_remaining(n, r, u_y_r);
  bessel_yn_remaining(n, S, u_y_S);
  bessel_jn_remaining(n, r, u_j_r);
  bessel_jn_remaining(n, S, u_j_S);
  double tmp1, tmp2; // natural log of double factorials (2k+1)!! and (2k-1)!!
  tmp1 = tmp2 = 0.0;
  for (int k = 0; k <= n; k++)
  {
    double fraction_r = exp((2 * k + 1) * log(r) - tmp1 - tmp2);
    double fraction_s = exp((2 * k + 1) * log(S) - tmp1 - tmp2);
    tmp1 = tmp1 + log(2 * k + 1);
    tmp2 = tmp1 + log(2 * k + 3);
    rho[k] = dcomplex_t{u_j_r[k] * fraction_r, -u_y_r[k]} / dcomplex_t{u_j_S[k] * fraction_s, -u_y_S[k]} * tpower;
    tpower = tpower * t;
  }
  delete[] u_y_r;
  delete[] u_y_S;
  delete[] u_j_r;
  delete[] u_j_S;
}

// j_n(r)h^{(1)}(S)  ,  r<S  >>> bessel_jn_scaled
void bessel_jn_scaled(int n, double r, double S, dcomplex_t *rho)
{
  double *u_y_S = new double[n + 1];
  double *u_j_r = new double[n + 1];
  double *u_j_S = new double[n + 1];
  double t = r / S;
  double tpower = 1.0;
  bessel_yn_remaining(n, S, u_y_S);
  bessel_jn_remaining(n, S, u_j_S);
  bessel_jn_remaining(n, r, u_j_r);
  double tmp1, tmp2; // natural log of double factorials (2k+1)!! and (2k-1)!!
  tmp1 = tmp2 = 0.0;

  for (int k = 0; k <= n; k++)
  {
    double fraction_s = exp((2 * k + 1) * log(S) - tmp1 - tmp2);
    tmp1 = tmp1 + log(2 * k + 1);
    tmp2 = tmp1 + log(2 * k + 3);
    rho[k] = dcomplex_t{u_j_S[k] * fraction_s, -u_y_S[k]} * dcomplex_t{u_j_r[k] / (2 * k + 1) / S, 0} * tpower;
    tpower = tpower * t;
  }

  delete[] u_y_S;
  delete[] u_j_r;
  delete[] u_j_S;
}

// r^nh_{n-1}^{(1)}(r) / r^{n+1}h_n^{(1)}(r) , n>=1  >>> dcomplex_t[n+1][3]
void bessel_hn1_divided(int n, double S, dcomplex_t *rho)
{
  if (n == 0)
  {
    std::cout << "Error: variable 'n' of The function SphericalBesselFun_hn1_divided only define for n>=1." << std::endl;
    exit(1);
  }
  else
  {
    double *u_y_S = new double[n + 1];
    double *u_j_S = new double[n + 1];
    bessel_yn_remaining(n, S, u_y_S);
    bessel_jn_remaining(n, S, u_j_S);
    double tmp1, tmp2;
    tmp1 = tmp2 = 0.0;
    for (int k = 1; k <= n; k++)
    {
      double fraction_s0 = exp((2 * k - 1) * log(S) - tmp1 - tmp2); // natural log of double factorials (2k-1)!! and (2k-3)!!
      tmp1 = tmp1 + log(2 * k - 1);
      tmp2 = tmp1 + log(2 * k + 1);
      double fraction_s = exp((2 * k + 1) * log(S) - tmp1 - tmp2); // natural log of double factorials (2k+1)!! and (2k-1)!!
      rho[k] = dcomplex_t{u_j_S[k - 1] * fraction_s0, -u_y_S[k - 1]} / dcomplex_t{u_j_S[k] * fraction_s, -u_y_S[k]} / dcomplex_t{2 * k - 1.0, 0.0};
    }
    delete[] u_y_S;
    delete[] u_j_S;
  }
}

// Bessel函数hn1(z)的渐近主体余项
void bessel_hn1_remaining(int n, double S, dcomplex_t *rho)
{
  double *u_y_S = new double[n + 1];
  double *u_j_S = new double[n + 1];
  bessel_yn_remaining(n, S, u_y_S);
  bessel_jn_remaining(n, S, u_j_S);
  double tmp1, tmp2; // natural log of double factorials (2k+1)!! and (2k-1)!!
  tmp1 = tmp2 = 0.0;

  for (int k = 0; k <= n; k++)
  {
    double fraction_s = exp((2.0 * k + 1.0) * log(S) - tmp1 - tmp2);
    tmp1 = tmp1 + log(2.0 * k + 1.0);
    tmp2 = tmp1 + log(2.0 * k + 3.0);
    rho[k] = dcomplex_t{u_j_S[k] * fraction_s, -u_y_S[k]};
  }

  delete[] u_y_S;
  delete[] u_j_S;
}

// r^{n+1}h_n^{(1)}(r)/[S^{n+1}h_n^{(1)}(S)]  ,  r>S  >>> bessel_hn1_scaled 
void bessel_Znh1_scaled(int n, double* r_vec, double S, dcomplex_t *rtval, dcomplex_t *grad_rtval, dcomplex_t *hessian_rtval){
  double r = sqrt(r_vec[0]*r_vec[0]+r_vec[1]*r_vec[1]+r_vec[2]*r_vec[2]);
  double u_y_r[n+1];
  double u_y_S[n+1];
  double u_j_r[n+1];
  double u_j_S[n+1];
  bessel_yn_remaining(n, r, u_y_r);
  bessel_yn_remaining(n, S, u_y_S);
  bessel_jn_remaining(n, r, u_j_r);
  bessel_jn_remaining(n, S, u_j_S);
  double tmp1, tmp2;   // natural log of double factorials (2k+1)!! and (2k-1)!!
  tmp1=tmp2=0.0;
  for (int k = 0; k <= n; k++){
    double fraction_r = exp((2*k+1)*log(r)-tmp1-tmp2) ;
    double fraction_s = exp((2*k+1)*log(S)-tmp1-tmp2) ;
    tmp1=tmp1+log(2*k+1);
    tmp2=tmp1+log(2*k+3);
    rtval[k] = dcomplex_t{u_j_r[k] * fraction_r, - u_y_r[k]}/dcomplex_t{u_j_S[k] * fraction_s, - u_y_S[k]}; 
    // std::cout<<setprecision(18)<<"rhoh_scaled="<<k<<", "<<rho[k]<<std::endl;
  }

  if (grad_rtval!=nullptr || hessian_rtval!=nullptr){
    double rvec[3] = {r_vec[0],r_vec[1],r_vec[2]};
    double r_hat[3] = {r_vec[0]/r,r_vec[1]/r,r_vec[2]/r};
    dcomplex_t term{0.0,1.0};
    dcomplex_t Rn[n+1];
    bessel_hn1_divided(n,S,Rn);

    if (grad_rtval!=nullptr){
      // 一阶Nabla >>> dcomplex_t[n+1][3] , n>0
      for (int i = 0; i < 3; i++){
        grad_rtval[i*(n+1)] = term*r_hat[i]*rtval[0];
        for (int k = 1; k < n+1; k++){
          grad_rtval[i*(n+1)+k] = rvec[i]*Rn[k]*rtval[k-1];
        } 
      }
    }

    if (hessian_rtval!=nullptr){
      // 二阶Hessian矩阵下三角 >>> dcomplex_t[n+1][6] , n>1
      for (int i = 0; i < 3; i++){
        for (int j = 0; j < i+1; j++){
          double delta = (i==j ? 1.0 : 0.0);
          int idx=midx(i,j)*(n+1);
          hessian_rtval[idx  ] = -(1.0+term/r)*r_hat[i]*r_hat[j]*rtval[0]+term*rtval[0]*delta/r;
          hessian_rtval[idx+1] = Rn[1]*rtval[0]*(r_hat[i]*r_hat[j]*term*r+delta);
          for (int k = 2; k < n+1; k++){
            hessian_rtval[idx+k] = Rn[k]*(rvec[i]*rvec[j]*Rn[k-1]*rtval[k-2]+delta*rtval[k-1]);
          }
        }
      }
    }
  }
}

// r^{-n}j_n(r)S^{n+1}h_n^{(1)}(S)  ,  r<S  >>> bessel_jn_scaled 
void bessel_Znj_scaled(int n, double* r_vec, double S, dcomplex_t *rtval, dcomplex_t *grad_rtval, dcomplex_t *hessian_rtval){
  double r = sqrt(r_vec[0]*r_vec[0]+r_vec[1]*r_vec[1]+r_vec[2]*r_vec[2]);
  double u_y_S[n+3];
  double u_j_r[n+3];
  double u_j_S[n+3];
  bessel_yn_remaining(n+2, S, u_y_S);
  bessel_jn_remaining(n+2, r, u_j_r);
  bessel_jn_remaining(n+2, S, u_j_S);
  double tmp1, tmp2;   // natural log of double factorials (2k+1)!! and (2k-1)!!
  tmp1=tmp2=0.0;
  dcomplex_t rho_temp[n+3];
  for (int k = 0; k <= n+2; k++){
    double fraction_s = exp((2*k+1)*log(S)-tmp1-tmp2) ;
    tmp1=tmp1+log(2*k+1);
    tmp2=tmp1+log(2*k+3);
    rho_temp[k] = dcomplex_t{u_j_S[k] * fraction_s, - u_y_S[k]}*dcomplex_t{u_j_r[k]/(2*k+1.0),0.0} ; 
  }
  // rho >>> dcomplex_t[n+1] 
  for (int k = 0; k <= n; k++){
    rtval[k] = rho_temp[k];//
    // std::cout<<setprecision(18)<<"rhoj_scaled="<<k<<", "<<rho[k]<<std::endl;
  }
  if (grad_rtval!=nullptr || hessian_rtval !=nullptr){
    dcomplex_t Rn[n+3];
    bessel_hn1_divided(n+2, S, Rn);
    double rvec[3] = {r_vec[0],r_vec[1],r_vec[2]};
    // 一阶Nabla >>> dcomplex_t[n+1][3] 
    if (grad_rtval!=nullptr){
      for (int i = 0; i < 3; i++){
        for (int k = 0; k < n+1; k++){
          grad_rtval[i*(n+1)+k] = -rvec[i]*Rn[k+1]*rho_temp[k+1];
        } 
      }
    }
    
    if (hessian_rtval!=nullptr){
      // 二阶Hessian矩阵下三角 >>> dcomplex_t[n+1][6] 
      for (int i = 0; i < 3; i++){
        for (int j = 0; j < i+1; j++){
          double delta = (i==j ? 1.0 : 0.0);
          for (int k = 0; k < n+1; k++){
            hessian_rtval[midx(i,j)*(n+1)+k] = Rn[k+1]*(rvec[i]*rvec[j]*Rn[k+2]*rho_temp[k+2]-delta*rho_temp[k+1]);
          }
        }
      }
    }
  }
}

///H(x,y,z)=r^nY_n^m(\theta,\phi)=r^{n}c_{nm}P_n^m(\cos\theta)e^{im\phi}  >>> N>=n>=m>=0
// void RnProdSphYnm(int N, Point r_vec,dcomplex_t *Hnm, dcomplex_t *grad_Hnm, dcomplex_t *hessian_Hnm){
//   double r = r_vec.norm();
//   double proj = sqrt(r_vec.x() * r_vec.x() + r_vec.y() * r_vec.y());
//   int M=(N+1)*(N+2)/2;
//   // Compute powers of exp(i * phi)
//   dcomplex_t ephi = (proj / r <= 1.0e-14 ? dcomplex_t{1.0, 0.0} : dcomplex_t{r_vec.x() / proj, r_vec.y() / proj}); // Compute exp(i * phi)
//   dcomplex_t powers_ephi[N + 1];// powers of exp(i * phi)
//   powers_ephi[0] = 1.0;
//   for (int j = 1; j <= N; ++j){
//     powers_ephi[j] = -powers_ephi[j - 1] * ephi;
//   }
//   double ctheta = (r <= 1.0e-14 ? 1.0 : r_vec.z() / r); // Compute cosine of the polar angle theta
//   double *Plm_hat = new double[M];
//   sphPlm(N, ctheta, Plm_hat);
//   // H_n^m(x,y,z) >>> dcomplex_t[midx(N,N)+1]
//   double power_r=1.0;
//   for (int np = 0; np < N+1; np++){
//     for (int m = 0; m < np+1; m++){
//       Hnm[midx(np,m)] = Plm_hat[midx(np, m)]*powers_ephi[m]*power_r;
//     }
//     power_r=power_r*r;
//   }
//   delete []Plm_hat;
//   dcomplex_t term{0.0,1.0};
//   // 一阶Nabla >>> dcomplex_t[midx(N,N)+1][3]
//   if (grad_Hnm!=nullptr){
//     grad_Hnm[  midx(0,0)] = 0.0;
//     grad_Hnm[M+midx(0,0)] = 0.0;
//     grad_Hnm[2*M+midx(0,0)] = 0.0;
//     for (int np = 1; np < N+1; np++){
//       double cn = sqrt((2.0 * np + 1.0) / (2.0 * np - 1.0));
//       for (int m = 0; m < np+1; m++){
//         dcomplex_t tempp = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(Hnm[midx(np-1,1)]) : Hnm[midx(np-1,m-1)]);
//         dcomplex_t tempm = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * Hnm[midx(np - 1, m + 1)];
//         grad_Hnm[  midx(np,m)] = -tempp+tempm; //\partial_{x}
//         grad_Hnm[M+midx(np,m)] = -term * (tempp+tempm); //\partial_{y}
//         grad_Hnm[2*M+midx(np,m)] = cn * sqrt(1.0*(np-m)*(np+m)) * Hnm[midx(np - 1, m)]; //\partial_{z}  
//       }
//     }
//   }
//   // 二阶Hessian矩阵下三角 >>> dcomplex_t[6*M]
//   if (hessian_Hnm!=nullptr){
//     for (int np = 0; np < 2; np++){ //np=0,1
//       for (int m = 0; m < np+1; m++){
//         for (int i = 0; i < 6; i++){
//           hessian_Hnm[i*M+midx(np,m)] = 0;
//         }
//       }
//     }
//     for (int np = 2; np < N+1; np++){
//       double cn = sqrt((2.0 * np + 1.0) / (2.0 * np - 1.0));//C_n
//       for (int m = 0; m < np+1; m++){ 
//         dcomplex_t tempp_x = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[midx(np-1,1)]) : grad_Hnm[midx(np-1,m-1)]);
//         dcomplex_t tempm_x = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[midx(np - 1, m + 1)];
//         hessian_Hnm[midx(0,0)*M+midx(np,m)] = -tempp_x+tempm_x; //\partial_{xx}
//         dcomplex_t tempp_y = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[M+midx(np-1,1)]) : grad_Hnm[M+midx(np-1,m-1)]);
//         dcomplex_t tempm_y = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[M+midx(np - 1, m + 1)];
//         hessian_Hnm[midx(1,0)*M+midx(np,m)] = -tempp_y+tempm_y; //\partial_{xy}
//         hessian_Hnm[midx(1,1)*M+midx(np,m)] = -term * (tempp_y+tempm_y); //\partial_{yy}
//         dcomplex_t tempp_z = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[2*M+midx(np-1,1)]) : grad_Hnm[2*M+midx(np-1,m-1)]);
//         dcomplex_t tempm_z = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[2*M+midx(np - 1, m + 1)];
//         hessian_Hnm[midx(2,0)*M+midx(np,m)] = -tempp_z+tempm_z; //\partial_{xz}
//         hessian_Hnm[midx(2,1)*M+midx(np,m)] = -term * (tempp_z+tempm_z); //\partial_{yz}
//         hessian_Hnm[midx(2,2)*M+midx(np, m)] = cn * sqrt(1.0*(np+m)*(np-m)) * grad_Hnm[2*M+midx(np - 1, m)];  // \partial_{zz}
//       }
//     }
//   }
// }

///H(x,y,z)=r^nY_n^m(\theta,\phi)=(-1)^mr^{n}c_{nm}P_n^m(\cos\theta)e^{im\phi}  >>> N>=n>=m>=0
void RnProdSphYnm(int N, double * r_vec,dcomplex_t *Hnm, dcomplex_t *grad_Hnm, dcomplex_t *hessian_Hnm){
  double r = sqrt(r_vec[0]*r_vec[0]+r_vec[1]*r_vec[1]+r_vec[2]*r_vec[2]);
  double proj = sqrt(r_vec[0] * r_vec[0] + r_vec[1] * r_vec[2]);
  int M=(N+1)*(N+2)/2;
  // Compute powers of exp(i * phi)
  dcomplex_t ephi = (proj / r <= 1.0e-14 ? dcomplex_t{1.0, 0.0} : dcomplex_t{r_vec[0] / proj, r_vec[1] / proj}); // Compute exp(i * phi)
  dcomplex_t powers_ephi[N + 1];// powers of exp(i * phi)
  powers_ephi[0] = 1.0;
  for (int j = 1; j <= N; ++j){
    powers_ephi[j] = powers_ephi[j - 1] * ephi;
  }
  double ctheta = (r <= 1.0e-14 ? 1.0 : r_vec[2] / r); // Compute cosine of the polar angle theta
  double *Plm_hat = new double[M];
  sphPlm(N, ctheta, Plm_hat);
  // H_n^m(x,y,z) >>> dcomplex_t[midx(N,N)+1]
  double power_r=1.0;
  for (int np = 0; np < N+1; np++){
    for (int m = 0; m < np+1; m++){
      Hnm[midx(np,m)] = Plm_hat[midx(np, m)]*powers_ephi[m]*power_r;
    }
    power_r=power_r*r;
  }
  delete []Plm_hat;
  dcomplex_t term{0.0,1.0};
  // 一阶Nabla >>> dcomplex_t[midx(N,N)+1][3]
  if (grad_Hnm!=nullptr){
    grad_Hnm[  midx(0,0)] = 0.0;
    grad_Hnm[M+midx(0,0)] = 0.0;
    grad_Hnm[2*M+midx(0,0)] = 0.0;
    for (int np = 1; np < N+1; np++){
      double cn = sqrt((2.0 * np + 1.0) / (2.0 * np - 1.0));
      for (int m = 0; m < np+1; m++){
        dcomplex_t tempp = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(Hnm[midx(np-1,1)]) : Hnm[midx(np-1,m-1)]);
        dcomplex_t tempm = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * Hnm[midx(np - 1, m + 1)];
        grad_Hnm[  midx(np,m)] = tempp-tempm; //\partial_{x}
        grad_Hnm[M+midx(np,m)] = term * (tempp+tempm); //\partial_{y}
        grad_Hnm[2*M+midx(np,m)] = cn * sqrt(1.0*(np-m)*(np+m)) * Hnm[midx(np - 1, m)]; //\partial_{z}  
      }
    }
  }
  // 二阶Hessian矩阵下三角 >>> dcomplex_t[6*M]
  if (hessian_Hnm!=nullptr){
    for (int np = 0; np < 2; np++){ //np=0,1
      for (int m = 0; m < np+1; m++){
        for (int i = 0; i < 6; i++){
          hessian_Hnm[i*M+midx(np,m)] = 0;
        }
      }
    }
    for (int np = 2; np < N+1; np++){
      double cn = sqrt((2.0 * np + 1.0) / (2.0 * np - 1.0));//C_n
      for (int m = 0; m < np+1; m++){ 
        dcomplex_t tempp_x = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[midx(np-1,1)]) : grad_Hnm[midx(np-1,m-1)]);
        dcomplex_t tempm_x = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[midx(np - 1, m + 1)];
        hessian_Hnm[midx(0,0)*M+midx(np,m)] = tempp_x-tempm_x; //\partial_{xx}
        dcomplex_t tempp_y = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[M+midx(np-1,1)]) : grad_Hnm[M+midx(np-1,m-1)]);
        dcomplex_t tempm_y = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[M+midx(np - 1, m + 1)];
        hessian_Hnm[midx(1,0)*M+midx(np,m)] = tempp_y-tempm_y; //\partial_{xy}
        hessian_Hnm[midx(1,1)*M+midx(np,m)] = term * (tempp_y+tempm_y); //\partial_{yy}
        dcomplex_t tempp_z = 0.5 * cn * sqrt(1.0*(np+m)*(np+m-1)) * (m==0 ? -conj(grad_Hnm[2*M+midx(np-1,1)]) : grad_Hnm[2*M+midx(np-1,m-1)]);
        dcomplex_t tempm_z = 0.5 * cn * sqrt(1.0*(np-m)*(np-m-1)) * grad_Hnm[2*M+midx(np - 1, m + 1)];
        hessian_Hnm[midx(2,0)*M+midx(np,m)] = tempp_z-tempm_z; //\partial_{xz}
        hessian_Hnm[midx(2,1)*M+midx(np,m)] = term * (tempp_z+tempm_z); //\partial_{yz}
        hessian_Hnm[midx(2,2)*M+midx(np, m)] = cn * sqrt(1.0*(np+m)*(np-m)) * grad_Hnm[2*M+midx(np - 1, m)];  // \partial_{zz}
      }
    }
  }
}

///I(x,y,z)=r^{-n-1}Y_n^m(\theta,\phi)=r^{-n-1}c_{nm}P_n^m(\cos\theta)e^{im\phi}  >>> N>=n>=m>=0
// void SphYnmDivideRn(int N, Point r_vec, dcomplex_t *Inm, dcomplex_t *grad_Inm, dcomplex_t *hessian_Inm){
//   double r = r_vec.norm();
//   double proj = sqrt(r_vec.x() * r_vec.x() + r_vec.y() * r_vec.y());
//   int M=(N+1)*(N+2)/2;
//   int M1=(N+2)*(N+3)/2;
//   int M2=(N+3)*(N+4)/2;
//   // Compute powers of exp(i * phi)
//   dcomplex_t ephi = (proj / r <= 1.0e-14 ? dcomplex_t{1.0, 0.0} : dcomplex_t{r_vec.x() / proj, r_vec.y() / proj}); // Compute exp(i * phi)
//   dcomplex_t powers_ephi[N + 3];// Compute powers of exp(i * phi)
//   powers_ephi[0] = 1.0;
//   for (int j = 1; j <= N+2; ++j){
//     powers_ephi[j] = -powers_ephi[j - 1] * ephi;
//   }
//   double ctheta = (r <= 1.0e-14 ? 1.0 : r_vec.z() / r); // Compute cosine of the polar angle theta
//   double *Plm_hat = new double[M2];
//   dcomplex_t *Inm_temp = new dcomplex_t[M2];
//   sphPlm(N+2, ctheta, Plm_hat);
//   //I_n^m(x,y,z)
//   double negpower_r=1.0;
//   for (int np = 0; np < N+3; np++){
//     negpower_r=negpower_r/r;
//     for (int m = 0; m < np+1; m++){
//       Inm_temp[midx(np, m)] = powers_ephi[m]*(negpower_r*Plm_hat[midx(np,m)]);
//     }
//   }
//   delete []Plm_hat;
//   for (int np = 0; np < N+1; np++){
//     for (int m = 0; m < np+1; m++){
//       Inm[midx(np,m)] = Inm_temp[midx(np,m)];
//     }
//   }
//   // Gradient >>> dcomplex_t[3*M]
//   dcomplex_t term{0.0,1.0};
//   dcomplex_t *grad_Inm_temp=new dcomplex_t[3*M1];
//   if (grad_Inm!=nullptr){
//     for (int np = 0; np < N+2; np++){
//       double cn = sqrt((2 * np + 1.0) / (2 * np + 3.0));
//       for (int m = 0; m < np+1; m++){
//         dcomplex_t tempm = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(Inm_temp[midx(np+1,1)]) : Inm_temp[midx(np+1,m-1)]);
//         dcomplex_t tempp = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * Inm_temp[midx(np+1,m+1)];
//         grad_Inm_temp[     midx(np,m)] = tempp-tempm;//\partial_{x}
//         grad_Inm_temp[  M1+midx(np,m)] = -term * (tempp+tempm);//\partial_{y}
//         grad_Inm_temp[2*M1+midx(np,m)] = -cn * sqrt((np+1.0)*(np+1.0)-m*m) * Inm_temp[midx(np + 1, m)]; //\partial_{z} 
//       }
//     }
//     for (int np = 0; np < N+1; np++){
//       for (int m = 0; m < np+1; m++){
//         grad_Inm[0*M+midx(np,m)] = grad_Inm_temp[0*M1+midx(np,m)];
//         grad_Inm[1*M+midx(np,m)] = grad_Inm_temp[1*M1+midx(np,m)];
//         grad_Inm[2*M+midx(np,m)] = grad_Inm_temp[2*M1+midx(np,m)];
//       }
//     }
//   }
//   // 二阶Hessian矩阵下三角 >>> dcomplex_t[6*M]
//   if (hessian_Inm!=nullptr){
//     for (int np = 0; np < N+1; np++){
//       double cn = sqrt((2 * np + 1.0) / (2 * np + 3.0));
//       for (int m = 0; m < np+1; m++){
//         dcomplex_t tempm_x = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[midx(np+1,1)]) : grad_Inm_temp[midx(np+1,m-1)]);
//         dcomplex_t tempp_x = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[midx(np+1,m+1)];
//         hessian_Inm[midx(0,0)*M+midx(np,m)] = tempp_x-tempm_x;//\partial_{xx}
//         dcomplex_t tempm_y = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[M1+midx(np+1,1)]) : grad_Inm_temp[M1+midx(np+1,m-1)]);
//         dcomplex_t tempp_y = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[M1+midx(np+1,m+1)];
//         hessian_Inm[midx(1,0)*M+midx(np,m)] = tempp_y-tempm_y;//\partial_{xy}
//         hessian_Inm[midx(1,1)*M+midx(np,m)] = -term * (tempp_y+tempm_y);//\partial_{yy}
//         dcomplex_t tempm_z = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[2*M1+midx(np+1,1)]) : grad_Inm_temp[2*M1+midx(np+1,m-1)]);
//         dcomplex_t tempp_z = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[2*M1+midx(np+1,m+1)];
//         hessian_Inm[midx(2,0)*M+midx(np,m)] = tempp_z-tempm_z;//\partial_{xz}
//         hessian_Inm[midx(2,1)*M+midx(np,m)] = -term * (tempp_z+tempm_z);//\partial_{yz}
//         hessian_Inm[midx(2,2)*M+midx(np,m)] = -cn * sqrt((np+1.0)*(np+1.0)-m*m) * grad_Inm_temp[2*M1+midx(np + 1, m)]; //\partial_{zz} 
//       }
//     }
//   }
//   delete []Inm_temp;
//   delete []grad_Inm_temp;
// } 

///I(x,y,z)=r^{-n-1}Y_n^m(\theta,\phi)=(-1)^mr^{-n-1}c_{nm}P_n^m(\cos\theta)e^{im\phi}  >>> N>=n>=m>=0
void SphYnmDivideRn(int N, double* r_vec, dcomplex_t *Inm, dcomplex_t *grad_Inm, dcomplex_t *hessian_Inm){
  double r = sqrt(r_vec[0]*r_vec[0]+r_vec[1]*r_vec[1]+r_vec[2]*r_vec[2]);
  double proj = sqrt(r_vec[0]*r_vec[0]+r_vec[1]*r_vec[1]);
  int M=(N+1)*(N+2)/2;
  int M1=(N+2)*(N+3)/2;
  int M2=(N+3)*(N+4)/2;
  // Compute powers of exp(i * phi)
  dcomplex_t ephi = (proj / r <= 1.0e-14 ? dcomplex_t{1.0, 0.0} : dcomplex_t{r_vec[0] / proj, r_vec[1] / proj}); // Compute exp(i * phi)
  dcomplex_t powers_ephi[N + 3];// Compute powers of exp(i * phi)
  powers_ephi[0] = 1.0;
  for (int j = 1; j <= N+2; ++j){
    powers_ephi[j] = powers_ephi[j - 1] * ephi;
  }
  double ctheta = (r <= 1.0e-14 ? 1.0 : r_vec[2] / r); // Compute cosine of the polar angle theta
  double *Plm_hat = new double[M2];
  dcomplex_t *Inm_temp = new dcomplex_t[M2];
  sphPlm(N+2, ctheta, Plm_hat);
  //I_n^m(x,y,z)
  double negpower_r=1.0;
  for (int np = 0; np < N+3; np++){
    negpower_r=negpower_r/r;
    for (int m = 0; m < np+1; m++){
      Inm_temp[midx(np, m)] = powers_ephi[m]*(negpower_r*Plm_hat[midx(np,m)]);
    }
  }
  delete []Plm_hat;
  for (int np = 0; np < N+1; np++){
    for (int m = 0; m < np+1; m++){
      Inm[midx(np,m)] = Inm_temp[midx(np,m)];
    }
  }
  // Gradient >>> dcomplex_t[3*M]
  dcomplex_t term{0.0,1.0};
  dcomplex_t *grad_Inm_temp=new dcomplex_t[3*M1];
  if (grad_Inm!=nullptr){
    for (int np = 0; np < N+2; np++){
      double cn = sqrt((2 * np + 1.0) / (2 * np + 3.0));
      for (int m = 0; m < np+1; m++){
        dcomplex_t tempm = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(Inm_temp[midx(np+1,1)]) : Inm_temp[midx(np+1,m-1)]);
        dcomplex_t tempp = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * Inm_temp[midx(np+1,m+1)];
        grad_Inm_temp[     midx(np,m)] = -tempp+tempm;//\partial_{x}
        grad_Inm_temp[  M1+midx(np,m)] = term * (tempp+tempm);//\partial_{y}
        grad_Inm_temp[2*M1+midx(np,m)] = -cn * sqrt((np+1.0)*(np+1.0)-m*m) * Inm_temp[midx(np + 1, m)]; //\partial_{z} 
      }
    }
    for (int np = 0; np < N+1; np++){
      for (int m = 0; m < np+1; m++){
        grad_Inm[0*M+midx(np,m)] = grad_Inm_temp[0*M1+midx(np,m)];
        grad_Inm[1*M+midx(np,m)] = grad_Inm_temp[1*M1+midx(np,m)];
        grad_Inm[2*M+midx(np,m)] = grad_Inm_temp[2*M1+midx(np,m)];
      }
    }
  }
  
  // 二阶Hessian矩阵下三角 >>> dcomplex_t[6*M]
  if (hessian_Inm!=nullptr){
    for (int np = 0; np < N+1; np++){
      double cn = sqrt((2 * np + 1.0) / (2 * np + 3.0));
      for (int m = 0; m < np+1; m++){
        dcomplex_t tempm_x = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[midx(np+1,1)]) : grad_Inm_temp[midx(np+1,m-1)]);
        dcomplex_t tempp_x = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[midx(np+1,m+1)];
        hessian_Inm[midx(0,0)*M+midx(np,m)] = -tempp_x+tempm_x;//\partial_{xx}
        dcomplex_t tempm_y = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[M1+midx(np+1,1)]) : grad_Inm_temp[M1+midx(np+1,m-1)]);
        dcomplex_t tempp_y = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[M1+midx(np+1,m+1)];
        hessian_Inm[midx(1,0)*M+midx(np,m)] = -tempp_y+tempm_y;//\partial_{xy}
        hessian_Inm[midx(1,1)*M+midx(np,m)] = term * (tempp_y+tempm_y);//\partial_{yy}
        dcomplex_t tempm_z = 0.5 * cn * sqrt((np-m+1.0)*(np-m+2.0)) * (m==0 ? -conj(grad_Inm_temp[2*M1+midx(np+1,1)]) : grad_Inm_temp[2*M1+midx(np+1,m-1)]);
        dcomplex_t tempp_z = 0.5 * cn * sqrt((np+m+1.0)*(np+m+2.0)) * grad_Inm_temp[2*M1+midx(np+1,m+1)];
        hessian_Inm[midx(2,0)*M+midx(np,m)] = -tempp_z+tempm_z;//\partial_{xz}
        hessian_Inm[midx(2,1)*M+midx(np,m)] = term * (tempp_z+tempm_z);//\partial_{yz}
        hessian_Inm[midx(2,2)*M+midx(np,m)] = -cn * sqrt((np+1.0)*(np+1.0)-m*m) * grad_Inm_temp[2*M1+midx(np + 1, m)]; //\partial_{zz} 
      }
    }
  }
  
  delete []Inm_temp;
  delete []grad_Inm_temp;
} 

/// compute the gradient of (kS)^{-1}*(kr)^{-n}j_n(r)(kS)^{n+1}h_n^{(1)}(S)*H_n^m(x/S,y/S,z/S) 
void Grad_jn_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *grad){
  double  rk[3]={kappa*r_vec[0], kappa*r_vec[1],kappa*r_vec[2]};
  double  rs[3]={r_vec[0]/S,r_vec[1]/S,r_vec[2]/S};
  int M=(N+1)*(N+2)/2;
  int LN=(N+1)*(N+1);
  dcomplex_t *Hnm=new dcomplex_t[M];
  dcomplex_t *Hnm_nabla=new dcomplex_t[3*M]; 

  dcomplex_t rho[N+1];
  dcomplex_t rho_nabla[3*(N+1)];
 
  RnProdSphYnm(N,rs,Hnm, Hnm_nabla, nullptr);
  bessel_Znj_scaled(N, rk, kappa*S, rho, rho_nabla, nullptr);
  double ks = kappa*S;
  for (int i = 0; i < 3; i++){
    for (int np = 0; np < N+1; np++){
      grad[i*LN+lidx(np,0)] = Hnm[midx(np,0)]*rho_nabla[i*(N+1)+np]*kappa/ks+rho[np]*Hnm_nabla[i*M+midx(np,0)]/(ks*S);
      for (int m = 1; m < np+1; m++){
        int idx=midx(np,m);
        double sign = (m%2==0 ? 1.0 : -1.0);
        grad[i*LN+lidx(np, m)] = Hnm[idx]*rho_nabla[i*(N+1)+np]*kappa/ks+rho[np]*Hnm_nabla[i*M+idx]/(ks*S);
        grad[i*LN+lidx(np,-m)]= sign*(conj(Hnm[idx])*rho_nabla[i*(N+1)+np]*kappa/ks+rho[np]*conj(Hnm_nabla[i*M+idx])/(ks*S)); 
      }
    }
  }
  delete []Hnm;
  delete []Hnm_nabla;
}

// k^{-2}*(kS)^{-1}*(kr)^{-n}j_n(r)(kS)^{n+1}h_n^{(1)}(S)*H_n^m(x/S,y/S,z/S) 的Hessian矩阵
void Hessian_jn_scaled_prod_SphYnm(int N, double * r_vec, double S, double kappa, dcomplex_t *H){
  double  rk[3]={kappa*r_vec[0], kappa*r_vec[1],kappa*r_vec[2]};
  double  rs[3]={r_vec[0]/S,r_vec[1]/S,r_vec[2]/S};
  int M=(N+1)*(N+2)/2;
  int LN=(N+1)*(N+1);
  dcomplex_t *Hnm=new dcomplex_t[M];
  dcomplex_t *Hnm_nabla=new dcomplex_t[3*M]; 
  dcomplex_t *Hnm_hessian=new dcomplex_t[6*M];

  dcomplex_t rho[N+1];
  dcomplex_t rho_nabla[3*(N+1)];
  dcomplex_t rho_hessian[6*(N+1)];
 
  RnProdSphYnm(N,rs,Hnm, Hnm_nabla, Hnm_hessian);
  bessel_Znj_scaled(N, rk, kappa*S, rho, rho_nabla, rho_hessian);
  double ks = kappa*S;
  for (int i = 0; i < 3; i++){
    for (int j = 0; j < i+1; j++){
      for (int np = 0; np < N+1; np++){
        dcomplex_t rhov[4] = {rho[np]/(ks*ks),rho_nabla[i*(N+1)+np]/ks,rho_nabla[j*(N+1)+np]/ks,rho_hessian[midx(i,j)*(N+1)+np]};
        for (int m = 0; m < np+1; m++){
          int idx=midx(np,m);
          dcomplex_t temp = Hnm[idx]*rhov[3]+Hnm_hessian[midx(i,j)*M+idx]*rhov[0]+Hnm_nabla[i*M+idx]*rhov[2]+Hnm_nabla[j*M+idx]*rhov[1];
          H[midx(i,j)*LN+lidx(np,m)] = temp/ks;

          if (m>0){
            temp = conj(Hnm[idx])*rhov[3]+conj(Hnm_hessian[midx(i,j)*M+idx])*rhov[0]+conj(Hnm_nabla[i*M+idx])*rhov[2]+conj(Hnm_nabla[j*M+idx])*rhov[1];
            double sign = (m%2==0 ? 1.0 : -1.0);
            H[midx(i,j)*LN+lidx(np,-m)] = sign*temp/ks;
          } 
        }
      }
    }
  }
  delete []Hnm;
  delete []Hnm_nabla;
  delete []Hnm_hessian;
}


// compute the gradient of (kr)^{n+1}h_n^{(1)}(r)/[(kS)^{n+1}h_n^{(1)}(S)]*I_n^m(x/S,y/S,z/S) 
void Grad_hn1_scaled_prod_SphYnm(int N, double* r_vec, double S, double kappa, dcomplex_t *grad){
  double  rk[3]={kappa*r_vec[0], kappa*r_vec[1],kappa*r_vec[2]};
  double  rs[3]={r_vec[0]/S,r_vec[1]/S,r_vec[2]/S};
  int M=(N+1)*(N+2)/2;
  int LN=(N+1)*(N+1);
  dcomplex_t *Inm = new dcomplex_t[M];
  dcomplex_t *Inm_nabla=new dcomplex_t[3*M]; 

  dcomplex_t rho[N+1];
  dcomplex_t rho_nabla[3*(N+1)];
  
  SphYnmDivideRn(N, rs, Inm, Inm_nabla, nullptr);
  bessel_Znh1_scaled(N, rk, kappa*S, rho, rho_nabla, nullptr);
  // double ks = kappa*S;

  for (int i = 0; i < 3; i++){
    for (int np = 0; np < N+1; np++){
      grad[i*LN+lidx(np,0)] = Inm[midx(np,0)]*rho_nabla[i*(N+1)+np]*kappa+rho[np]*Inm_nabla[i*M+midx(np,0)]/S;
      for (int m = 1; m < np+1; m++){
        int idx=midx(np,m);
        double sign = (m%2==0 ? 1.0 : -1.0);
        grad[i*LN+lidx(np, m)] = Inm[idx]*rho_nabla[i*(N+1)+np]*kappa+rho[np]*Inm_nabla[i*M+idx]/S;
        grad[i*LN+lidx(np,-m)] = sign*(conj(Inm[idx])*rho_nabla[i*(N+1)+np]*kappa+rho[np]*conj(Inm_nabla[i*M+idx])/S); 
      }
    }
  }
  delete []Inm;
  delete []Inm_nabla;
}


// k^{-2}*(kr)^{n+1}h_n^{(1)}(r)/[(kS)^{n+1}h_n^{(1)}(S)]*I_n^m(x/S,y/S,z/S) 的Hessian矩阵
void Hessian_hn1_scaled_prod_SphYnm(int N, double * r_vec, double S, double kappa, dcomplex_t *H){
  double  rk[3]={kappa*r_vec[0], kappa*r_vec[1],kappa*r_vec[2]};
  double  rs[3]={r_vec[0]/S,r_vec[1]/S,r_vec[2]/S};
  int M=(N+1)*(N+2)/2;
  int LN=(N+1)*(N+1);
  dcomplex_t *Inm = new dcomplex_t[M];
  dcomplex_t *Inm_nabla=new dcomplex_t[3*M]; 
  dcomplex_t *Inm_hessian=new dcomplex_t[6*M];

  dcomplex_t rho[N+1];
  dcomplex_t rho_nabla[3*(N+1)];
  dcomplex_t rho_hessian[6*(N+1)];
  
  SphYnmDivideRn(N, rs, Inm, Inm_nabla, Inm_hessian);
  bessel_Znh1_scaled(N, rk, kappa*S, rho, rho_nabla, rho_hessian);
  double ks = kappa*S;
  for (int i = 0; i < 3; i++){
    for (int j = 0; j < i+1; j++){
      for (int np = 0; np < N+1; np++){
        dcomplex_t rhov[4] = {rho[np]/(ks*ks), rho_nabla[i*(N+1)+np]/ks, rho_nabla[j*(N+1)+np]/ks, rho_hessian[midx(i,j)*(N+1)+np]};
        for (int m = 0; m < np+1; m++){
          int idx=midx(np, m);
          H[midx(i,j)*LN+lidx(np,m)] = Inm[idx]*rhov[3]+Inm_hessian[midx(i,j)*M+idx]*rhov[0]+Inm_nabla[i*M+idx]*rhov[2]+Inm_nabla[j*M+idx]*rhov[1];

          if (m>0){
            double sign = (m%2==0 ? 1.0 : -1.0);
            dcomplex_t temp = conj(Inm[idx])*rhov[3]+conj(Inm_hessian[midx(i,j)*M+idx])*rhov[0]+conj(Inm_nabla[i*M+idx])*rhov[2]+conj(Inm_nabla[j*M+idx])*rhov[1];
            H[midx(i,j)*LN+lidx(np,-m)] = sign*temp;
          }
        }
      }
    }
  }
  delete []Inm;
  delete []Inm_nabla;
  delete []Inm_hessian;
  
}

} // namespace MLFMM3D

