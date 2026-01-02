#ifndef __GREENS_FUNCTION_ELECTRIC_REACTION_FIELD_LAYERED_MEDIA_H__
#define __GREENS_FUNCTION_ELECTRIC_REACTION_FIELD_LAYERED_MEDIA_H__

#include <complex>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cassert>
#include <vector>
#include "special_function.h"
#include "special_function_bessel.h"
#include "special_function_cbessel.h"
// #include "array.h"
// #include "complex_bessel.h"

namespace MLFMM3D { 

class GreensFunctionElectricReactionFieldLayeredMedia
{
private:
    int nLayers, ell_, ell_prime_;

    int sign_;        // 0, 1, 2, 3 for v with --, -+, +-, ++;
    int z_positive_;  //true: sz>tz; flase: tz>sz.
    double z_sign_;

    // double *omega_, *layer_z;
    double *a_, *b_, *omega_, *layer_z;

    double *mu_, *epsilon_, varomega_; 

    double max_omega_;

    double *lngamma_;
    double *lngammadouble_;
    double *Bnmk_;

    // variables for DE quadrature rules 
    int max_level_;
    unsigned int max_nTruncation_;
    double max_h_;
    double eta_;
    double *ekh_;
    int *power2_;

    std::vector<std::vector<std::complex<double>>> * density_tanhsinhquad;
    std::vector<std::vector<std::complex<double>>> * density_mixedquad[2];

    std::vector<std::vector<std::complex<double>>> * bessel_Jn;
    std::vector<std::vector<std::complex<double>>> * bessel_Hankeln[2];
    int p_=-1;

    // double exponential quadrature for the integral on the finite inteval [a, b]
    //--------------------------------Chebyshev--------------------------------------------------------------------------------------------
    // double exponential quadrature for the integral on the finite inteval [a, b]
    dcomplex_t TanhSinhQuadContour( double rho, double z_tlayer, double z_slayer, double t);
    
    dcomplex_t SommerfeldIntegrandChebyshevF(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale,  const double a, const double b, int level, int shift, double t);

    std::complex<double> TanhSinhQuad_term(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int level, int shift, double ekh);

    std::complex<double> TanhSinhQuad_part_sum(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int nTrunc, int level);

    int TanhSinhQuad_trunc_index(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double eps, std::complex<double> &s);

    std::complex<double> TanhSinhQuad(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b,int &level,int &nTruncation, const double eps);

    dcomplex_t MixedQuadContour( double rho, double z_tlayer, double z_slayer, double t);
    
    dcomplex_t SommerfeldIntegrandChebyshevIF(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int level, int shift, double t, int lr_idx);
    
    dcomplex_t MixedQuad_term(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int level, int shift, double ekh, int lr_idx);

    dcomplex_t MixedQuad_part_sum(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int nTrunc, int level, int lr_idx);

    int MixedQuad_trunc_index(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double eps, dcomplex_t &s, int lr_idx);

    dcomplex_t MixedQuad(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a,int &level,int &nLTruncation, int &nRTruncation, const double eps);
    //--------------------------------Chebyshev--------------------------------------------------------------------------------------------

    // double exponential quadrature for the integral on the finite inteval [a, b]
    dcomplex_t SommerfeldIntegrandT(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double t);

    std::complex<double> TanhSinhQuad_term(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double ekh);

    std::complex<double> TanhSinhQuad_part_sum(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int nTrunc, int level);

    int TanhSinhQuad_trunc_index(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double eps, std::complex<double> &s);

    std::complex<double> TanhSinhQuad(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b,int &level,int &nTruncation, const double eps);


    // double SommerfeldIntegrand(int n, int m, double x, double y, double z, double scale, double k_rho);
    dcomplex_t SommerfeldIntegrand(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double t);

    dcomplex_t MixedQuad_term(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a,double ekh);

    dcomplex_t MixedQuad_part_sum(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a,double eh, double e2h, int nTrunc);

    int MixedQuad_trunc_index(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double eh, double eps, dcomplex_t &s);

    dcomplex_t MixedQuad(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a,int &level,int &nLTruncation, int &nRTruncation, const double eps);

public:
    GreensFunctionElectricReactionFieldLayeredMedia(int nL, double *epsilon, double *mu, double omg, double *zcoord){
        nLayers=nL;   ell_=0;   ell_prime_=0;		sign_=0;
        varomega_=omg;
        mu_=new double [nLayers];
        epsilon_=new double [nLayers];
        omega_=new double [nLayers];
        max_omega_=omg*omg*epsilon[0]*mu[0];
		for (int i=0; i<nLayers; i++){
            epsilon_[i]=epsilon[i];
            mu_[i]=mu[i];
            omega_[i]=omg*omg*epsilon_[i]*mu_[i];
            if (omega_[i]>max_omega_){
                max_omega_=omega_[i];
            }
        }

		layer_z=new double [nLayers+1]; 
        layer_z[0]=zcoord[0];
        layer_z[nLayers] = zcoord[nLayers-2];
		for (int i=0; i<nLayers-1; i++) {
            layer_z[i+1] = zcoord[i];
        };

        int n=150;
        lngamma_=new double[2*n+2];
        lngamma_[0]=0;
        for (int i=1; i<2*n+2; i++){
            lngamma_[i]=gammaln(i+1);
        }
        lngammadouble_ = new double[4*n+2];    // natural log of double factorial n, i.e., ln (n!!)
        for (int i = 0; i < 4 * n+2; ++i) {
            if (i%2==0){
            lngammadouble_[i]=log(2.0)*(i/2)+lngamma_[i/2];
            }
            else{
            double tmp=log(2.0)*((i+1)/2)+lngamma_[(i+1)/2];
            lngammadouble_[i]=gammaln(i+2)-tmp; 
            }
        }

        max_level_=20;//10
        max_nTruncation_=1000;//1000

        max_h_=1.0e-0;
        eta_=1.0;

        ekh_=new double[max_level_+1];
        double h=max_h_;
        ekh_[0]=exp(h);
        for (int j=1; j<max_level_+1; j++){
            h=h/2.0;
            ekh_[j]=exp(h);
        }

        density_tanhsinhquad=new std::vector<std::vector<std::complex<double>>>[max_level_+1];
        density_mixedquad[0]=new std::vector<std::vector<std::complex<double>>>[max_level_+1];
        density_mixedquad[1]=new std::vector<std::vector<std::complex<double>>>[max_level_+1];
        bessel_Jn = new std::vector<std::vector<std::complex<double>>>[max_level_+1];
        bessel_Hankeln[0] = new std::vector<std::vector<std::complex<double>>>[max_level_+1];
        bessel_Hankeln[1] = new std::vector<std::vector<std::complex<double>>>[max_level_+1];

        power2_=new int[max_level_+1];
        power2_[0]=1;
        for (int j=0; j<max_level_; j++){
            power2_[j+1]=power2_[j]*2;
        }

        int l = 30;
        Bnmk_=new double[tidx(l,l,l)+1];
        for(int n=0;n<l+1;n++){
            for(int m=0;m<=n;m++){
                int n_2=floor(n/2);
                int n_max = n%2==1 && m%2==0 ? n_2+2 : n_2+1; ///K_n+1
                double c[n_max];
                sphPlmChebyshevExp(n,m,c);
                for(int k=0;k<n+1;k++){
                    if(k<n_max){
                        Bnmk_[tidx(n,m,k)]=c[k];
                        // std::cout<<"Bnmk = "<<n<<", "<<m<<", "<<k<<", "<<Bnmk[tidx(n,m,k)]<<std::endl;
                    }else{
                        Bnmk_[tidx(n,m,k)]=0.0;
                    }
                    // std::cout<<"index = "<<index<<", "<<tidx(n,m,k)<<std::endl;
                }
            }
        }

    }

    ~GreensFunctionElectricReactionFieldLayeredMedia() {
        delete []a_;
        delete []b_;
        delete []omega_;
        delete []layer_z;
        delete []mu_;
        delete []epsilon_;

        delete []lngamma_;
        delete []lngammadouble_;
        delete []Bnmk_;

        delete []ekh_;
        delete []power2_;

        delete []density_mixedquad[0];
        delete []density_mixedquad[1];
        delete []density_tanhsinhquad;
        delete []bessel_Jn;
        delete []bessel_Hankeln[0];
        delete []bessel_Hankeln[1];
    }

	double * getPermitivity_a()      {   return a_;      }
    double * getPermitivity_b()      {   return b_;      }
	int      getNLayers()            {   return nLayers; }

    double* getLayerZCoord()   { return layer_z;  }

	void set_ell_prime(int ellprime) {   
        assert(ellprime>=0);
        assert(ellprime<nLayers);
        ell_prime_=ellprime;   
    }
	void set_ell(int ell) {   
        assert(ell>=0);
        assert(ell<nLayers);
        ell_=ell;   
    }
    // void set_fmm(int fmm_index) {   
    //     assert(fmm_index>=0);
    //     assert(fmm_index<=1);
    //     fmm_index_=fmm_index;   
    // }
    void setComponent (int s)     {   
        assert(s<4);  
        assert(s>=0);
        sign_=s;
        if (ell_<ell_prime_){
            z_positive_=true;
            z_sign_=1.0;
        }
        else if (ell_>ell_prime_){
            z_positive_=false;
            z_sign_=-1.0;
        }
        else{
            if (sign_%2==0){
                z_positive_=true;
                z_sign_=1.0;
            }
            else{
                z_positive_=false;
                z_sign_=-1.0;
            }
        }
    }
    double omega(int ell){   return omega_[ell];  }
	int get_ell_prime()   { return ell_prime_;  }
	int get_ell()   { return ell_;  }
    // int get_fmm()   { return fmm_index_;  }
    int getComponent()     { return sign_;   }
    bool getZsign()        { return z_positive_; }

    // void reflect_parts_in_ell_prime_layer(int ellprime, int ell, int sign, Array<Particle> * s_arr);
    // void reflect_parts_in_ell_layer(int ellprime, int ell, int sign, Array<Particle> * t_arr);

    double reflect_parts_in_ell_prime_layer(int ellprime, int ell, int sign, double z_p);
    double reflect_parts_in_ell_layer(int ellprime, int ell, int sign, double z);


    void computeDensity(double *b, const dcomplex_t  k_rho, dcomplex_t *retval);

    void computeDensity(const int np, double *b, const dcomplex_t *k_rho, dcomplex_t *retval);

    dcomplex_t computeDensity(double *b, const dcomplex_t k_rho);

    void computeDensity(const dcomplex_t k_rho, dcomplex_t *ret);

    void eval(const double *sx, const double *tx, dcomplex_t *retval);

    void SommerfeldIntegral(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s);

    void SommerfeldIntegralMatrix(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *M);

    dcomplex_t SommerfeldIntegralChebyshev(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale);

    void SommerfeldIntegralChebyshev(int n, int m, int iu, int ju, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s);

    void SommerfeldIntegralChebyshev(int p, int n, int m, int iu, int ju, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s_mm, dcomplex_t *s_mp);

    void SommerfeldIntegralChebyshevMatrix(int p, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *M);

    void SommerfeldIntegral_withChebyshev(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s);

    void p_set(int p){p_=p;}
};

}// namespace MLFMM3D
#endif

