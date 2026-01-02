#include "GreensFunctionElectricReactionFieldLayeredMedia.h"

namespace MLFMM3D{

//--------------------------------Chebyshev--------------------------------------------------------------------------------------------
dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuadContour( double rho, double z_tlayer, double z_slayer, double t){
    dcomplex_t I(0.0, 1.0);
    double am=max_omega_+1.0;

    // double kappa = omega_[ell_];
    double kappa_p = omega_[ell_prime_];

    double ka = kappa_p/am;
    dcomplex_t  u = ka-I*sqrt(1.0-ka*ka);
    dcomplex_t  kz_prime = kappa_p - am*u*t;
    dcomplex_t k_rho = sqrt(kappa_p*kappa_p-kz_prime*kz_prime);

    return k_rho;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegrandChebyshevF(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale,  const double a, const double b, int level, int shift, double t){
    double rho = sqrt(x*x+y*y);
    //double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    dcomplex_t I(0.0, 1.0);
    double am=max_omega_+1.0;
    
    double kappa = omega_[ell_];
    double kappa_p = omega_[ell_prime_];

    double ka = kappa_p/am;
    dcomplex_t  u = ka-I*sqrt(1.0-ka*ka);
    dcomplex_t  kz_prime = kappa_p - am*u*t;
    dcomplex_t k_rho = sqrt(kappa_p*kappa_p-kz_prime*kz_prime);
    dcomplex_t kz = sqrt(kappa *kappa - k_rho *k_rho);
    if(imag(kz)<0){kz=-kz;}
    
    double kappa_min = kappa>=kappa_p ? kappa_p : kappa;
    dcomplex_t cos2theta=1.0-2.0*k_rho*k_rho/kappa_min/kappa_min;
    dcomplex_t theta2 = acos(cos2theta);
    dcomplex_t logTn = log(cos(1.0*n*theta2));

    dcomplex_t taucos[4]={1.0,kz/kappa,kz_prime/kappa_p,kz/kappa*kz_prime/kappa_p};
    dcomplex_t tausin[4]={1.0,k_rho/kappa,k_rho/kappa_p,k_rho/kappa*k_rho/kappa_p};
    dcomplex_t tau_ = tausin[ju]/taucos[iu];

    // double scale_part=2.0*n*log(kappa_min*fabs(z_tlayer-z_slayer)/2.0)-lngamma_[2*n+1];//cv0
    double scale_part=2.0*n*log(scale)-0.5*(lngamma_[n+m]+lngamma_[abs(n-m)]);//cv1

    // dcomplex_t sigma[5];
    // computeDensity(k_rho, sigma);
    // std::cout<<"integral_finite_density  = "<<level<<", "<<shift<<", "<<su<<", "<<k_rho<<", "<<density_tanhsinhquad[level][shift][su]<<", "<<sigma[su]<<std::endl;
    dcomplex_t density=density_tanhsinhquad[level][shift][su]*kz_prime*tau_;
    
    dcomplex_t f1;
    double sign = m>=0 ? 1 : pow_m1(abs(m));
    dcomplex_t Exponential_part_z = z_sign_*(kz*z_tlayer-kz_prime*z_slayer); // s_{ll'}^{\ast,\star}*(k_{lz}z-k_{l'z}z') --- 虚部应 >= 0

    if(std::abs(rho*k_rho)<1e-14 && m==0){//rho/r<1e-14
        f1 = sign*am*u*exp(I*Exponential_part_z+scale_part+logTn)*density;//sigma[su]*kz_prime*tau_
    }else{
        dcomplex_t Jn=bessel_Jn[level][shift][abs(m)];
        // dcomplex_t Jn=sp_bessel::besselJ(abs(m), k_rho*rho);
        f1 = sign*am*u*exp(I*Exponential_part_z+scale_part+logTn)*Jn*density;//sigma[su]*kz_prime*tau_
        // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){//std::cout<<"integral_f_  = "<<n<<","<<m<<","<<iu<<","<<ju<<",ts="<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<",val="<<density<<","<<exp(I*Exponential_part_z+scale_part+logTn)<<",Jn="<<Jn<<","<<sp_bessel::besselJ(abs(m), k_rho*rho)<<","<<cbessel_Jn(abs(m), k_rho*rho)<<std::endl;
        //     std::cout<<"integral_f_  = "<<n<<","<<m<<","<<iu<<","<<ju<<",ts="<<rho*k_rho<<","<<t<<",Jn="<<level<<","<<shift<<","<<Jn<<","<<sp_bessel::besselJ(abs(m), k_rho*rho)<<","<<cbessel_Jn(abs(m), k_rho*rho)<<std::endl;}
    } 
    return f1;
}

std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_term(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int level, int shift, double ekh){
    //double ekh1=pow(ekh_[level],k);
    double sigma=(b-a)/2.0;
    double q=exp(-eta_*(ekh-1.0/ekh));
    double delta=2.0*q/(1.0+q);
    double omega=eta_*(ekh+1.0/ekh)*delta/(1.0+q);
    double t1=a+sigma*delta;
    double t2=b-sigma*delta;
    std::complex<double> f1=SommerfeldIntegrandChebyshevF(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, level, 2*(shift-1)+1, t1);
    std::complex<double> f2=SommerfeldIntegrandChebyshevF(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, level, 2*(shift-1)+2, t2);
    return omega*(f1+f2);
}

std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_part_sum(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int nTrunc, int level){
    double ekh=ekh_[level];
    double sigma=(b-a)/2.0;
    double rho = sqrt(x*x+y*y);
    //double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    if (density_tanhsinhquad[level].empty())
        density_tanhsinhquad[level].push_back(std::vector<std::complex<double>> (0.0));
    if ((density_tanhsinhquad[level].size()-1)/2<1){
        double q=exp(-eta_*(ekh-1.0/ekh));
        double delta=2.0*q/(1.0+q);
        double t1=a+sigma*delta;
        double t2=b-sigma*delta;
        dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);
        dcomplex_t sigma1[5];
        computeDensity(krho, sigma1);
        std::vector<std::complex<double>> density1;
        density1.assign(sigma1, sigma1+5);
        density_tanhsinhquad[level].push_back(density1);
        krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
        dcomplex_t sigma2[5];
        computeDensity(krho, sigma2);
        std::vector<std::complex<double>> density2;
        density2.assign(sigma2, sigma2+5);
        density_tanhsinhquad[level].push_back(density2);
    }
    if (bessel_Jn[level].empty()){
        std::vector<std::complex<double>> vec;
        vec.push_back(std::complex<double>(-1.0, 0.0));
        bessel_Jn[level].push_back(vec);//vec
    }
    if ((bessel_Jn[level].size()-1)/2<1){
        double q=exp(-eta_*(ekh-1.0/ekh));
        double delta=2.0*q/(1.0+q);
        double t1=a+sigma*delta;
        double t2=b-sigma*delta;
        dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);
        dcomplex_t Jn1[p_+1];
        if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
            std::fill(Jn1,Jn1+p_+1,0);
            Jn1[0]=1.0;
        }else{
            cbessel_Jn(p_, rho*krho, Jn1);
        }
        // cbessel_Jn(p_, rho*krho, Jn1);
        std::vector<std::complex<double>> Jnvec1;
        Jnvec1.assign(Jn1, Jn1+p_+1);
        bessel_Jn[level].push_back(Jnvec1);
        // int bo=1;//n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t1<<", Jn="<<level<<","<<bessel_Jn[level].size()-p_-1<<","<<Jnvec1[0]<<","<<Jn1[0]<<std::endl;}//<<","<<Hnvec[2]}
        krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
        dcomplex_t Jn2[p_+1];
        if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
            std::fill(Jn2,Jn2+p_+1,0);
            Jn2[0]=1.0;
        }else{
            cbessel_Jn(p_, rho*krho, Jn2);
        }
        // cbessel_Jn(p_, rho*krho, Jn2);
        std::vector<std::complex<double>> Jnvec2;
        Jnvec2.assign(Jn2, Jn2+p_+1);
        bessel_Jn[level].push_back(Jnvec2);
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t2<<", Jn="<<level<<","<<bessel_Jn[level].size()-p_-1<<","<<Jnvec2[0]<<","<<Jn2[0]<<std::endl;}//<<","<<Hnvec[2]}
    }
    int idx=1;
    std::complex<double> s=TanhSinhQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, level, 1, ekh);
    for (unsigned int k=2; k<=(unsigned int)(nTrunc); k++){
        ekh=ekh*ekh_[level-1];
        if ((density_tanhsinhquad[level].size()-1)/2< k){
            double q=exp(-eta_*(ekh-1.0/ekh));
            double delta=2.0*q/(1.0+q);
            double t1=a+sigma*delta;
            double t2=b-sigma*delta;
            dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);
            dcomplex_t sigma1[5];
            computeDensity(krho, sigma1);
            std::vector<std::complex<double>> density1;
            density1.assign(sigma1, sigma1+5);
            density_tanhsinhquad[level].push_back(density1);
            krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
            dcomplex_t sigma2[5];
            computeDensity(krho, sigma2);
            std::vector<std::complex<double>> density2;
            density2.assign(sigma2, sigma2+5);
            density_tanhsinhquad[level].push_back(density2);
        }
        if ((bessel_Jn[level].size()-1)/2<k){
            double q=exp(-eta_*(ekh-1.0/ekh));
            double delta=2.0*q/(1.0+q);
            double t1=a+sigma*delta;
            double t2=b-sigma*delta;
            dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);

            dcomplex_t Jn1[p_+1];
            if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
                std::fill(Jn1,Jn1+p_+1,0);
                Jn1[0]=1.0;
            }else{
                cbessel_Jn(p_, rho*krho, Jn1);
            }
            // cbessel_Jn(p_, rho*krho, Jn1);
            std::vector<std::complex<double>> Jnvec1;
            Jnvec1.assign(Jn1, Jn1+p_+1);
            bessel_Jn[level].push_back(Jnvec1);
            // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t1<<", Jn="<<level<<","<<bessel_Jn[level].size()-p_-1<<","<<Jnvec1[0]<<","<<Jn1[0]<<std::endl;}//<<","<<Hnvec[2]}
            krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
            dcomplex_t Jn2[p_+1];
            if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
                std::fill(Jn2,Jn2+p_+1,0);
                Jn2[0]=1.0;
            }else{
                cbessel_Jn(p_, rho*krho, Jn2);
            }
            // cbessel_Jn(p_, rho*krho, Jn2);
            std::vector<std::complex<double>> Jnvec2;
            Jnvec2.assign(Jn2, Jn2+p_+1);
            bessel_Jn[level].push_back(Jnvec2);
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t2<<", Jn="<<level<<","<<bessel_Jn[level].size()-p_-1<<","<<Jnvec2[0]<<","<<Jn2[0]<<std::endl;}//<<","<<Hnvec[2]}
        }
        idx=idx+2;
        s+=TanhSinhQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, level, k, ekh);
    }
    return s;
}

int GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_trunc_index(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double eps, std::complex<double> &s){
    double eh=ekh_[0];
    double ekh=eh;
    double rho = sqrt(x*x+y*y);
    //double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    unsigned int nTruncation;
    for (nTruncation=1; nTruncation<=max_nTruncation_; nTruncation++){
        // std::cout<<">>> nTruncation="<<nTruncation<<std::endl;
        if ((density_tanhsinhquad[0].size()-1)/2< nTruncation){            // if the density at krho has not been calculated
            double sigma=(b-a)/2.0;
            double q=exp(-eta_*(ekh-1.0/ekh));
            double delta=2.0*q/(1.0+q);
            double t1=a+sigma*delta;
            double t2=b-sigma*delta;
            dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);
            dcomplex_t sigma1[5];
            computeDensity(krho, sigma1);
            std::vector<std::complex<double>> density1;
            density1.assign(sigma1, sigma1+5);
            density_tanhsinhquad[0].push_back(density1);
            krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
            dcomplex_t sigma2[5];
            computeDensity(krho, sigma2);
            std::vector<std::complex<double>> density2;
            density2.assign(sigma2, sigma2+5);
            density_tanhsinhquad[0].push_back(density2);
        }
        if ((bessel_Jn[0].size()-1)/2<nTruncation){
            double sigma=(b-a)/2.0;
            double q=exp(-eta_*(ekh-1.0/ekh));
            double delta=2.0*q/(1.0+q);
            double t1=a+sigma*delta;
            double t2=b-sigma*delta;
            dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t1);

            dcomplex_t Jn1[p_+1];
            if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
                std::fill(Jn1,Jn1+p_+1,0);
                Jn1[0]=1.0;
            }else{
                cbessel_Jn(p_, rho*krho, Jn1);
            }
            // cbessel_Jn(p_, rho*krho, Jn1);
            std::vector<std::complex<double>> Jnvec1;
            Jnvec1.assign(Jn1, Jn1+p_+1);
            bessel_Jn[0].push_back(Jnvec1);
            // int bo=1;//n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t1<<", Jn="<<0<<","<<bessel_Jn[0].size()-p_-1<<","<<Jnvec1[0]<<","<<Jn1[0]<<std::endl;}//<<","<<Hnvec[2]}
            krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, t2);
            dcomplex_t Jn2[p_+1];
            if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
                std::fill(Jn2,Jn2+p_+1,0);
                Jn2[0]=1.0;
            }else{
                cbessel_Jn(p_, rho*krho, Jn2);
            }
            // cbessel_Jn(p_, rho*krho, Jn2);
            std::vector<std::complex<double>> Jnvec2;
            Jnvec2.assign(Jn2, Jn2+p_+1);
            bessel_Jn[0].push_back(Jnvec2);
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<t2<<", Jn="<<0<<","<<bessel_Jn[0].size()-p_-1<<","<<Jnvec2[0]<<","<<Jn2[0]<<std::endl;}//<<","<<Hnvec[2]}
        }
        std::complex<double> t=TanhSinhQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, 0, nTruncation, ekh);
        s=s+t;
        if (abs(t)<=eps*abs(s)){
            return nTruncation;
        }
        ekh=ekh*eh;
    }
    std::cout<<"integral_fche_index  = "<<nTruncation<<std::endl;
    std::cout<<"!!! ===> In function:  int DoubleExponentialQuadrature::TanhSinhQuad_trunc_index(std::complex<double> (*f)(double),const double a, const double b, double eps, std::complex<double> &s)!"<<std::endl;
    std::cout<<"!!! Warning: Largest number of truncated terms in the TanhSinh quadrature is not enough!"<<std::endl;
    return max_nTruncation_;
}

std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b,int &level,int &nTruncation, const double eps){
    double sigma=(b-a)/2.0;
    double gamma=(b+a)/2.0;
    double h=max_h_;
    double rho = sqrt(x*x+y*y);
    //double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    if (density_tanhsinhquad[0].empty()){
        dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, gamma);
        dcomplex_t sigma[5];
        computeDensity(krho, sigma);
        std::vector<std::complex<double>> density;
        density.assign(sigma, sigma+5);
        density_tanhsinhquad[0].push_back(density);
    }
    if (bessel_Jn[0].empty()){
        dcomplex_t krho=TanhSinhQuadContour(rho, z_tlayer, z_slayer, gamma);
        dcomplex_t Jn[p_+1];
        if(std::abs(rho*krho)<1e-14){// rho/r<1e-14
            std::fill(Jn,Jn+p_+1,0);
            Jn[0]=1.0;
        }else{
            cbessel_Jn(p_, rho*krho, Jn);
        }
        // cbessel_Jn(p_, rho*krho, Jn);
        std::vector<std::complex<double>> Jnvec;
        Jnvec.assign(Jn, Jn+p_+1);
        bessel_Jn[0].push_back(Jnvec);
        // int bo=1;//n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<gamma<<", Jn="<<0<<","<<bessel_Jn[0].size()-p_-1<<","<<Jnvec[0]<<","<<Jn[0]<<std::endl;}//<<","<<Hnvec[2]}
    }
    std::complex<double> s=SommerfeldIntegrandChebyshevF(n, m, iu, ju, su,x, y, z_tlayer, z_slayer, scale, a, b, 0, 0, gamma)*eta_;
    nTruncation=TanhSinhQuad_trunc_index(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, eps,s);
    int n_refine=nTruncation;
    std::complex<double> val=sigma*h*s;
    std::complex<double> old=sigma*h*s;    //std::cout<<std::setprecision(16)<<val<<std::endl;
    level=0;
    // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
    // if(bo){std::cout<<">>> integral_f_  = "<<n<<","<<m<<","<<iu<<","<<ju<<","<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<" --------------------------------------"<<std::endl;}
    while(level<max_level_){
        level=level+1;
        h=h/2.0;
        std::complex<double> s=TanhSinhQuad_part_sum(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, b, n_refine,level);
        val=old/2.0+sigma*h*s;
        if (abs(val-old)<=eps*abs(val)){// || abs(val-old)<1e-20  1.0e-13  
            // std::cout<<"integral_f  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;
            return val;
        }
        // if(bo){std::cout<<">>> integral_f_: level = "<<level<<","<<old<<"--->"<<val<<", delta="<<abs(val-old)<<", related error="<<abs(val-old)/abs(val)<<std::endl;}
        // if(level==max_level_){std::cout<<"integral_f  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;}
        old=val;
        n_refine=2*n_refine;
    }

    std::cout<<"!!! ===> In function:  std::complex<double> DoubleExponentialQuadrature::TanhSinhQuad(std::complex<double> (*f)(double), const double a, const double b, int &level, int &nTruncation,const double eps)!"<<std::endl;
    std::cout<<"!!! ===> Warning: TanhSinh quadrature does not achieve required accuracy!"<<std::endl;
    std::cout<<">>> integral_fche_  = "<<n<<","<<m<<","<<iu<<","<<ju<<","<<su<<","<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<",val="<<val<<std::endl;
    return val;
}
//--------------------------------Chebyshev--------------------------------------------------------------------------------------------
//--------------------------------Chebyshev--------------------------------------------------------------------------------------------
dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuadContour( double rho, double z_tlayer, double z_slayer, double t){
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    double am=max_omega_+1.0;
    dcomplex_t k_rho = (dcomplex_t{0.0, rho} + fabs(z_tlayer-z_slayer)) * t/r  + am;
    return k_rho;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegrandChebyshevIF(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int level, int shift, double t, int lr_idx){
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    dcomplex_t I(0.0, 1.0);
    double am=max_omega_+1.0;
    dcomplex_t k_rho = (I * rho + fabs(z_tlayer-z_slayer)) * t/r  + am;
        
    double kappa = omega_[ell_];
    double kappa_p = omega_[ell_prime_];
    
    dcomplex_t jac = (I * rho + fabs(z_tlayer-z_slayer))/r;
    dcomplex_t kz_prime=-sqrt(kappa_p*kappa_p-k_rho*k_rho);
    dcomplex_t kz=-sqrt(kappa*kappa-k_rho*k_rho);
    if(imag(kz_prime)<0){kz_prime=-kz_prime;}
    if(imag(kz)<0){kz=-kz;}

    double kappa_min=kappa>=kappa_p ? kappa_p : kappa;
    dcomplex_t cos2theta=1.0-2.0*k_rho*k_rho/kappa_min/kappa_min;
    dcomplex_t theta2 = acos(cos2theta);
    dcomplex_t logTn = log(cos(1.0*n*theta2));

    dcomplex_t taucos[4]={1.0,kz/kappa,kz_prime/kappa_p,kz/kappa*kz_prime/kappa_p};
    dcomplex_t tausin[4]={1.0,k_rho/kappa,k_rho/kappa_p,k_rho/kappa*k_rho/kappa_p};
    dcomplex_t tau_ = tausin[ju]/taucos[iu];
    
    // double scale_part=2.0*n*log(kappa_min*fabs(z_tlayer-z_slayer)/2.0)-lngamma_[2*n+1];//cv0
    double scale_part=2.0*n*log(scale)-0.5*(lngamma_[n+m]+lngamma_[abs(n-m)]);//cv1
    
    dcomplex_t sigma[5];
    computeDensity(k_rho, sigma);
    // std::cout<<"integral_infinite_density  = "<<lr_idx<<", "<<level<<", "<<shift<<", "<<su<<", "<<k_rho<<", "<<density_mixedquad[lr_idx][level][shift][su]<<", "<<sigma[su]<<std::endl;
    dcomplex_t density=density_mixedquad[lr_idx][level][shift][su]*k_rho*tau_;
    
    dcomplex_t f1;
    double sign = m>=0 ? 1.0 : pow_m1(abs(m));
    dcomplex_t Exponential_part_z = z_sign_*(kz*z_tlayer-kz_prime*z_slayer); // s_{ll'}^{\ast,\star}*(k_{lz}z-k_{l'z}z') --- 虚部应 >= 0

    if(rho/r<1e-14 && m==0){//){// std::abs(rho*k_rho)<1e-14
        f1 = sign*jac*exp(I*Exponential_part_z+scale_part+logTn)*density;//sigma[su]*k_rho*tau_
        // std::cout<<"integral_if_t  = "<<f1<<", "<<k_rho<<", "<<kz<<", "<<kzp<<", "<<i*kz*z - i*kzp*zp<<", "<<jac*exp(i*kz*z - i*kzp*zp+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]<<", "<<k_rho/kzp<<", "<<computeDensity(k_rho)<<std::endl;
    }else{
        dcomplex_t Hn=bessel_Hankeln[lr_idx][level][shift][abs(m)];
        // dcomplex_t Hn=sp_bessel::hankelH1(abs(m), k_rho*rho);
        f1 = sign*jac*exp(I*Exponential_part_z+scale_part+logTn)*Hn*density;//sigma[su]*k_rho*tau_
        // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){//std::cout<<"integral_inf_  = "<<n<<","<<m<<","<<iu<<","<<ju<<",ts="<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<",val="<<density<<","<<exp(I*Exponential_part_z+scale_part+logTn)<<",Hn="<<Hn<<","<<sp_bessel::hankelH1(abs(m), k_rho*rho)<<","<<cbessel_Hn1(abs(m), k_rho*rho)<<std::endl;
        //     std::cout<<"integral_inf_  = "<<n<<","<<m<<","<<iu<<","<<ju<<",ts="<<rho*k_rho<<","<<t<<",Hn="<<level<<","<<lr_idx<<","<<shift<<","<<Hn<<","<<sp_bessel::hankelH1(abs(m), k_rho*rho)<<","<<cbessel_Hn1(abs(m), k_rho*rho)<<std::endl;}
    }
    
    return f1;

}//输入的m,mu尽量是正的,z>zp

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_term(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int level, int shift, double ekh, int lr_idx){
    double delta=exp(-ekh)/ekh;
    dcomplex_t f0=SommerfeldIntegrandChebyshevIF(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, level, shift, a+delta, lr_idx);
    return f0*(1.0+ekh)*delta;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_part_sum(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int nTrunc, int level, int lr_idx){
    double eh= lr_idx==0 ? ekh_[level] : 1.0/ekh_[level];
    double e2h= lr_idx==0 ? ekh_[level-1] : 1.0/ekh_[level-1];
    double ekh=eh;
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    if (density_mixedquad[lr_idx][level].empty())
        density_mixedquad[lr_idx][level].push_back(std::vector<std::complex<double>> (0.0));//
    if ((density_mixedquad[lr_idx][level].size()-1)<1){            // if the density at krho has not been calculated
        double delta=exp(-ekh)/ekh;
        dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
        dcomplex_t sigma[5];
        computeDensity(krho, sigma);
        std::vector<std::complex<double>> density;
        density.assign(sigma, sigma+5);
        density_mixedquad[lr_idx][level].push_back(density);
    }
    if (bessel_Hankeln[lr_idx][level].empty()){
        std::vector<std::complex<double>> vec;
        vec.push_back(std::complex<double>(-1.0, 0.0));
        bessel_Hankeln[lr_idx][level].push_back(vec);//vec
    }
    if ((bessel_Hankeln[lr_idx][level].size()-1)<1){
        double delta=exp(-ekh)/ekh;
        dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
        dcomplex_t Hn[p_+1];
        if(rho/r<1e-14){// std::abs(rho*krho)<1e-14
            std::fill(Hn,Hn+p_+1,0);
            Hn[0]=1.0;
        }else{
            cbessel_Hn1(p_, rho*krho, Hn);
        }
        // cbessel_Hn1(p_, rho*krho, Hn);
        std::vector<std::complex<double>> Hnvec;
        Hnvec.assign(Hn, Hn+p_+1);
        bessel_Hankeln[lr_idx][level].push_back(Hnvec);
        // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<a+delta<<", Hn="<<lr_idx<<","<<level<<","<<bessel_Hankeln[lr_idx][level].size()-p_-1<<","<<Hnvec[0]<<","<<Hn[0]<<std::endl;}//<<","<<Hnvec[2]}
    }
    dcomplex_t s=MixedQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, level, 1, ekh, lr_idx);
    for (unsigned int k=2; k<=(unsigned int)(nTrunc); k++){
        ekh=ekh*e2h;
        if ((density_mixedquad[lr_idx][level].size()-1)<k){            // if the density at krho has not been calculated
            double delta=exp(-ekh)/ekh;
            dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
            dcomplex_t sigma[5];
            computeDensity(krho, sigma);
            std::vector<std::complex<double>> density;
            density.assign(sigma, sigma+5);
            density_mixedquad[lr_idx][level].push_back(density);
        }
        if ((bessel_Hankeln[lr_idx][level].size()-1)<k){
            double delta=exp(-ekh)/ekh;
            dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
            dcomplex_t Hn[p_+1];
            if(rho/r<1e-14){// std::abs(rho*krho)<1e-14
                std::fill(Hn,Hn+p_+1,0);
                Hn[0]=1.0;
            }else{
                cbessel_Hn1(p_, rho*krho, Hn);
            }
            // cbessel_Hn1(p_, rho*krho, Hn);
            std::vector<std::complex<double>> Hnvec;
            Hnvec.assign(Hn, Hn+p_+1);
            bessel_Hankeln[lr_idx][level].push_back(Hnvec);
            // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<a+delta<<", Hn="<<lr_idx<<","<<level<<","<<bessel_Hankeln[lr_idx][level].size()-p_-1<<","<<Hnvec[0]<<","<<Hn[0]<<std::endl;}//<<","<<Hnvec[2]}
        }
        s+=MixedQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, level, k, ekh, lr_idx);
    }
    return s;
}

int GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_trunc_index(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double eps, dcomplex_t &s, int lr_idx){
    double eh= lr_idx==0 ? ekh_[0] : 1.0/ekh_[0];
    double ekh=eh;
    unsigned int nTruncation;
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    for (nTruncation=1; nTruncation<=max_nTruncation_; nTruncation++){
        if ((density_mixedquad[lr_idx][0].size()-1)< nTruncation){            // if the density at krho has not been calculated
            double delta=exp(-ekh)/ekh;
            dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
            dcomplex_t sigma[5];
            computeDensity(krho, sigma);
            std::vector<std::complex<double>> density;
            density.assign(sigma, sigma+5);
            density_mixedquad[lr_idx][0].push_back(density);
        }
        if ((bessel_Hankeln[lr_idx][0].size()-1)<nTruncation){
            double delta=exp(-ekh)/ekh;
            dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
            dcomplex_t Hn[p_+1];
            if(rho/r<1e-14){// std::abs(rho*krho)<1e-14
                std::fill(Hn,Hn+p_+1,0);
                Hn[0]=1.0;
            }else{
                cbessel_Hn1(p_, rho*krho, Hn);
            }
            // cbessel_Hn1(p_, rho*krho, Hn);
            std::vector<std::complex<double>> Hnvec;
            Hnvec.assign(Hn, Hn+p_+1);
            bessel_Hankeln[lr_idx][0].push_back(Hnvec);
            // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
            // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<a+delta<<", Hn="<<lr_idx<<","<<0<<","<<bessel_Hankeln[lr_idx][0].size()-p_-1<<","<<Hnvec[0]<<","<<Hn[0]<<std::endl;}//<<","<<Hnvec[2]}
        }
        dcomplex_t t=MixedQuad_term(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, 0, nTruncation, ekh, lr_idx);
        s=s+t;
        if (abs(t)<=eps*abs(s)){
            // std::cout<<"integral_if_index  = "<<abs(t)<<", "<<abs(s)<<", "<<nTruncation<<std::endl;
            return nTruncation;
        }
        ekh=ekh*eh;
    }
    std::cout<<"integral_if_index  = "<<nTruncation<<std::endl;
    std::cout<<"!!! ===> In function: int DoubleExponentialQuadrature::MixedQuad_trunc_index(std::complex<double> (*f)(double),const double a, double eps, std::complex<double> &s)!"<<std::endl;
    std::cout<<"!!! Warning: Largest number of truncated terms in the Mixed quadrature is not enough!"<<std::endl;
    return max_nTruncation_;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int &level, int &nLTruncation, int &nRTruncation, const double eps){
    double h=max_h_;
    // double eh=ekh_[0];
    double delta=exp(-1.0);
    double omegak=2.0*delta;
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    if (density_mixedquad[0][0].empty()){
        dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
        dcomplex_t sigma[5];
        computeDensity(krho, sigma);
        std::vector<std::complex<double>> density;
        density.assign(sigma, sigma+5);
        density_mixedquad[0][0].push_back(density);
    }
    if (density_mixedquad[1][0].empty()){
        density_mixedquad[1][0].push_back(std::vector<std::complex<double>> (0.0));
    }
    if (bessel_Hankeln[0][0].empty()){
        dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
        std::vector<dcomplex_t> Hnvec;
        dcomplex_t Hn[p_+1];
        if(rho/r<1e-14){// std::abs(rho*krho)<1e-14
            std::fill(Hn,Hn+p_+1,0);
            Hn[0]=1.0;
        }else{
            cbessel_Hn1(p_, rho*krho, Hn);
        }
        // cbessel_Hn1(p_,rho*krho, Hn);
        Hnvec.assign(Hn, Hn+p_+1);
        bessel_Hankeln[0][0].push_back(Hnvec);
        // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<a+delta<<", Hn="<<0<<","<<0<<","<<bessel_Hankeln[0][0].size()-p_-1<<","<<Hnvec[0]<<","<<Hn[0]<<std::endl;}//<<","<<Hnvec[2]}
    }
    if (bessel_Hankeln[1][0].empty()){
        dcomplex_t krho=MixedQuadContour(rho, z_tlayer, z_slayer, a+delta);
        std::vector<dcomplex_t> Hnvec;
        dcomplex_t Hn[p_+1];
        if(rho/r<1e-14){// std::abs(rho*krho)<1e-14
            std::fill(Hn,Hn+p_+1,0);
            Hn[0]=1.0;
        }else{
            cbessel_Hn1(p_, rho*krho, Hn);
        }
        // cbessel_Hn1(p_,rho*krho, Hn);
        Hnvec.assign(Hn, Hn+p_+1);
        bessel_Hankeln[1][0].push_back(Hnvec);
        // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
        // if(bo){std::cout<<">>> vector :ts="<<p_<<","<<krho*rho<<","<<a+delta<<", Hn="<<1<<","<<0<<","<<bessel_Hankeln[1][0].size()-p_-1<<","<<Hnvec[0]<<","<<Hn[0]<<std::endl;}//<<","<<Hnvec[2]}
    }
    dcomplex_t s=SommerfeldIntegrandChebyshevIF(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, 0, 0, a+delta, 0)*omegak;
    nLTruncation=MixedQuad_trunc_index(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, eps, s, 0);
    nRTruncation=MixedQuad_trunc_index(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, eps, s, 1);
    dcomplex_t val=h*s;
    dcomplex_t old=h*s;
    int n1= nLTruncation;
    int n2= nRTruncation;
    level=0;
    // int bo=n==3 && m==12 && iu==0 && ju==1 && rho==0.625 && z_tlayer==0.3125 && z_slayer==-0.9375 && scale==0.625;
    // if(bo){std::cout<<">>> integral_inf_  = "<<n<<","<<m<<","<<iu<<","<<ju<<","<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<" --------------------------------------"<<std::endl;}
    while(level<max_level_){
        level=level+1;
        // double e2h=eh;
        h=h/2.0;
        // eh=ekh_[level];
        dcomplex_t s1=MixedQuad_part_sum(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, n1, level, 0);
        dcomplex_t s2=MixedQuad_part_sum(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, a, n2, level, 1);
        val=old/2.0+h*(s1+s2);
        // std::cout<<"integral_if  = "<<s<<", "<<old<<", "<<val<<", "<<s1<<", "<<s2<<", "<<e2h<<", "<<eh<<", "<<level<<std::endl;
        if (abs(val-old)<=eps*abs(val)){// || abs(val-old)<1e-20  1.0e-13
            // std::cout<<"integral_if_t  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;
            return val;
        }
        // if(bo){std::cout<<">>> integral_inf_: level = "<<level<<","<<old<<"--->"<<val<<", delta="<<abs(val-old)<<", related error="<<abs(val-old)/abs(val)<<std::endl;}
        old=val;
        n1=2*n1;
        n2=2*n2;
    }
    std::cout<<"!!! ===> In function:  std::complex<double> DoubleExponentialQuadrature::MixedQuad(std::complex<double> (*f)(double), const double a, int &level, int &nLTruncation, int &nRTruncation, const double eps)!"<<std::endl;
    std::cout<<"!!! ===> Warning: Mixed quadrature does not achieve required accuracy!"<<std::endl;
    std::cout<<">>> integral_inf_  = "<<n<<","<<m<<","<<iu<<","<<ju<<","<<su<<","<<rho<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<",val="<<val<<std::endl;
    return val;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegralChebyshev(int n, int m, int iu, int ju, int su, double x, double y, double z_tlayer, double z_slayer, double scale){
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    int iu_sign[4] = {0,1,1,0};//tau_c sign
    int su_sign = su%2==0 ? 1 : 0;//sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
    if(rho/r<1e-14 && m!=0){
        return 0.0;
    }else{
        int level, ntrunc, mtrunc;
        int TanhSinh_level, TanhSinh_ntrunc;
        dcomplex_t s1=TanhSinhQuad(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, 1.0, TanhSinh_level, TanhSinh_ntrunc, 1.0e-8);
        dcomplex_t s2=MixedQuad(n, m, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, level, ntrunc, mtrunc, 1.0e-8);
        dcomplex_t i(0, 1.0);
        if(rho/r<1e-14 && m==0){
            return s1+s2;
        }else{
            s2 = (iu_sign[iu]+su_sign+1)%2==0 ? std::real(s2) : i*std::imag(s2);
            // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
            return s1+s2;
        }
        // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
        return s1+s2;
    }
}

void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegralChebyshev(int n, int m, int iu, int ju, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s){ 
    int level, ntrunc, mtrunc;
    int TanhSinh_level, TanhSinh_ntrunc;

    dcomplex_t I(0, 1.0);
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));

    dcomplex_t ephi = (rho / r <= 1.0e-14? dcomplex_t{1.0, 0.0} : dcomplex_t{x / rho, y / rho});             
    dcomplex_t powers_ephi[5];
    powers_ephi[2] = dcomplex_t{1.0, 0.0};
    for (int j = 1; j <= 2; ++j){       
        powers_ephi[2+j] = powers_ephi[2+j - 1] * ephi * I;
        powers_ephi[2-j] = powers_ephi[2-j + 1] / ephi / I;
    }
    // std::cout<<"integralChebyshev ephi = "<<ephi<<", ephi^2 = "<<ephi*ephi<<std::endl;

    int iu_sign[4] = {0,1,1,0};//tau_c sign
    int su_list[8] = {0,1,2,3,4,1,2,3}; // sigma index
    int ku_list[8] = {0,1,2,1,0,-1,-2,-1}; // kappa index
    for (int index=0; index<8; index++){
        s[index] = 0.0;
        int su = su_list[index];
        int ku = ku_list[index];
        int su_sign = su%2==0 ? 1 : 0;///sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
        if(rho/r<1e-14 && m+ku!=0){
            s[index] = 0.0;
        }else{
            if(m==0 && ku<0){
                s[index] = s[index-4]*pow_m1(abs(ku));//*powers_ephi[2+ku]*powers_ephi[2+ku]*pow_m_i(2*abs(ku)) >>> e^{-2\ri\ku\varphi}
            }else{
                dcomplex_t s1=TanhSinhQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, 1.0, TanhSinh_level, TanhSinh_ntrunc, 1.0e-10);
                dcomplex_t s2=MixedQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, level, ntrunc, mtrunc, 1.0e-10);
                // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
                if(rho/r<1e-14 && m+ku==0){
                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                }else{
                    s2 = (iu_sign[iu]+su_sign)%2==0 ? std::real(s2) : I*std::imag(s2);
                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                } 
            }
        }
    }
}

void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegralChebyshev(int p, int n, int m, int iu, int ju, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s_mm, dcomplex_t *s_mp){ 
    for (int i=0; i<max_level_; i++){
        if (!density_tanhsinhquad[i].empty())
            density_tanhsinhquad[i].clear();
        if (!density_mixedquad[0][i].empty())
            density_mixedquad[0][i].clear();
        if (!density_mixedquad[1][i].empty())
            density_mixedquad[1][i].clear();
        if (!bessel_Jn[i].empty())
            bessel_Jn[i].clear();
        if (!bessel_Hankeln[0][i].empty())
            bessel_Hankeln[0][i].clear();
        if (!bessel_Hankeln[1][i].empty())
            bessel_Hankeln[1][i].clear();
    }
    if(p_==-1){p_set(2*p+2);}
    // std::cout<<">>> integral_  = "<<n<<","<<m<<","<<iu<<","<<ju<<","<<x<<","<<y<<","<<z_tlayer<<","<<z_slayer<<","<<scale<<" --------------------------------------"<<std::endl;
    int level, ntrunc, mtrunc;
    int TanhSinh_level, TanhSinh_ntrunc;

    dcomplex_t I(0, 1.0);
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));

    dcomplex_t ephi = (rho / r <= 1.0e-14? dcomplex_t{1.0, 0.0} : dcomplex_t{x / rho, y / rho});             
    dcomplex_t powers_ephi[5];
    powers_ephi[2] = dcomplex_t{1.0, 0.0};
    for (int j = 1; j <= 2; ++j){       
        powers_ephi[2+j] = powers_ephi[2+j - 1] * ephi * I;
        powers_ephi[2-j] = powers_ephi[2-j + 1] / ephi / I;
    }
    // std::cout<<"integralChebyshevv ephi = "<<ephi<<", ephi^2 = "<<ephi*ephi<<std::endl;

    int iu_sign[4] = {0,1,1,0};//tau_c sign
    int su_list[8] = {0,1,2,3,4,1,2,3}; // sigma index
    int ku_list[8] = {0,1,2,1,0,-1,-2,-1}; // kappa index
    dcomplex_t s[8];
    for (int index=0; index<8; index++){
        s[index] = 0.0;
        int su = su_list[index];
        int ku = ku_list[index];
        int su_sign = su%2==0 ? 1 : 0;///sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
        if(rho/r<1e-14 && m+ku!=0){
            s[index] = 0.0;
        }else{
            if(m==0 && ku<0){
                s[index] = s[index-4]*pow_m1(abs(ku));//*powers_ephi[2+ku]*powers_ephi[2+ku]*pow_m_i(2*abs(ku)) >>> e^{-2\ri\ku\varphi}
            }else{
                dcomplex_t s1=TanhSinhQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, 1.0, TanhSinh_level, TanhSinh_ntrunc, 1.0e-10);
                dcomplex_t s2=MixedQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, level, ntrunc, mtrunc, 1.0e-10);
                // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
                if(rho/r<1e-14 && m+ku==0){
                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                }else{
                    s2 = (iu_sign[iu]+su_sign)%2==0 ? std::real(s2) : I*std::imag(s2);
                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                } 
            }
        }
    }
    int index_list[8] = {0,5,6,7,4,1,2,3};
    if(m==0){
        for (int index=0; index<8; index++){
            s_mp[index] = s[index];
        }
    }else if(m>0){
        for (int index=0; index<8; index++){
            s_mp[index] = s[index];
            int ku = ku_list[index_list[index]];
            s_mm[index] = pow_m1(abs(m))*pow_m1(abs(ku))*s[index_list[index]];//powers_ephi[2+ku]*powers_ephi[2+ku]
        }
    }else{
        for (int index=0; index<8; index++){
            s_mm[index] = s[index];
            int ku = ku_list[index_list[index]];
            s_mp[index] = pow_m1(abs(m))*pow_m1(abs(ku))*s[index_list[index]];//powers_ephi[2+ku]*powers_ephi[2+ku]
        }
    }
}

void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegralChebyshevMatrix(int p, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *M){ 
    for (int i=0; i<max_level_; i++){
        if (!density_tanhsinhquad[i].empty())
            density_tanhsinhquad[i].clear();
        if (!density_mixedquad[0][i].empty())
            density_mixedquad[0][i].clear();
        if (!density_mixedquad[1][i].empty())
            density_mixedquad[1][i].clear();
        if (!bessel_Jn[i].empty())
            bessel_Jn[i].clear();
        if (!bessel_Hankeln[0][i].empty())
            bessel_Hankeln[0][i].clear();
        if (!bessel_Hankeln[1][i].empty())
            bessel_Hankeln[1][i].clear();
    }
    if(p_==-1){p_set(2*p+2);}
    // std::cout<<"p = "<<p_<<std::endl;
    // std::cout<<"ma = "<<x<<", "<<y<<", "<<z_tlayer<<", "<<z_slayer<<", "<<scale<<std::endl;
    // int p_2=floor(p/2);
    // int p_max = p%2==1 && p%2==0 ? p_2+2 : p_2+1;//K_p+1
    // int dim = (2*p_max+1)*(4*p+1);//一个(iu,ju)对所需计算的积分数 >>> 一组(n,m,\nu,\mu)所需chebyshev积分数
    // for(int iu=0; iu<4; iu++){
    //     for(int ju=0; ju<4; ju++){
    //         int index0 = (4*iu+ju)*dim;
    //         for(int n=0; n<2*p_max+1; n++){
    //             for(int m=0; m<2*p+1; m++){
    //                 int index_mm = (index0+n*(4*p+1)+2*p-m)*8;
    //                 int index_mp = (index0+n*(4*p+1)+2*p+m)*8;
    //                 SommerfeldIntegralChebyshev(p, n, m, iu, ju, x, y, z_tlayer, z_slayer, scale, &M[index_mm], &M[index_mp]);
    //             }
    //         }
    //     }
    // }

    int level, ntrunc, mtrunc;
    int TanhSinh_level, TanhSinh_ntrunc;

    dcomplex_t I(0, 1.0);
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    dcomplex_t ephi = (rho / r <= 1.0e-14? dcomplex_t{1.0, 0.0} : dcomplex_t{x / rho, y / rho});             
    dcomplex_t powers_ephi[5];
    powers_ephi[2] = dcomplex_t{1.0, 0.0};
    for (int j = 1; j <= 2; ++j){       
        powers_ephi[2+j] = powers_ephi[2+j - 1] * ephi * I;
        powers_ephi[2-j] = powers_ephi[2-j + 1] / ephi / I;
    }
    // std::cout<<"integralChebyshevv ephi = "<<ephi<<", ephi^2 = "<<ephi*ephi<<std::endl;
    int iu_sign[4] = {0,1,1,0};//tau_c sign
    int su_list[8] = {0,1,2,3,4,1,2,3}; // sigma index
    int ku_list[8] = {0,1,2,1,0,-1,-2,-1}; // kappa index
    dcomplex_t s[8];
    int p_2=floor(p/2);
    int p_max = p%2==1 && p%2==0 ? p_2+2 : p_2+1;//K_p+1
    int dim = (2*p_max+1)*(4*p+1);//一个(iu,ju)对所需计算的积分数 >>> 一组(n,m,\nu,\mu)所需chebyshev积分数
    for(int iu=0; iu<4; iu++){
        for(int ju=0; ju<4; ju++){
            int index0 = (4*iu+ju)*dim;
            for(int n=0; n<2*p_max+1; n++){
                for(int m=0; m<2*p+1; m++){
                    int index_mm = (index0+n*(4*p+1)+2*p-m)*8;
                    int index_mp = (index0+n*(4*p+1)+2*p+m)*8;
                    dcomplex_t *s_mm = &M[index_mm];
                    dcomplex_t *s_mp = &M[index_mp];
                    for (int index=0; index<8; index++){
                        s[index] = 0.0;
                        int su = su_list[index];
                        int ku = ku_list[index];
                        int su_sign = su%2==0 ? 1 : 0;///sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
                        if(rho/r<1e-14 && m+ku!=0){
                            s[index] = 0.0;
                        }else{
                            if(m==0 && ku<0){
                                s[index] = s[index-4]*pow_m1(abs(ku));//*powers_ephi[2+ku]*powers_ephi[2+ku]*pow_m_i(2*abs(ku)) >>> e^{-2\ri\ku\varphi}
                            }else{
                                dcomplex_t s1=TanhSinhQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, 1.0, TanhSinh_level, TanhSinh_ntrunc, 1.0e-8);
                                dcomplex_t s2=MixedQuad(n, m+ku, iu, ju, su, x, y, z_tlayer, z_slayer, scale, 0.0, level, ntrunc, mtrunc, 1.0e-8);
                                if(rho/r<1e-14 && m+ku==0){
                                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                                }else{
                                    s2 = (iu_sign[iu]+su_sign)%2==0 ? std::real(s2) : I*std::imag(s2);
                                    s[index] = (s1+s2);///*powers_ephi[2+ku]*pow_m1(abs(ku))
                                } 
                            }
                        }
                    }
                    int index_list[8] = {0,5,6,7,4,1,2,3};
                    if(m==0){
                        for (int index=0; index<8; index++){
                            s_mp[index] = s[index];
                        }
                    }else if(m>0){
                        for (int index=0; index<8; index++){
                            s_mp[index] = s[index];
                            int ku = ku_list[index_list[index]];
                            s_mm[index] = pow_m1(abs(m))*pow_m1(abs(ku))*s[index_list[index]];//powers_ephi[2+ku]*powers_ephi[2+ku]
                        }
                    }else{
                        for (int index=0; index<8; index++){
                            s_mm[index] = s[index];
                            int ku = ku_list[index_list[index]];
                            s_mp[index] = pow_m1(abs(m))*pow_m1(abs(ku))*s[index_list[index]];//powers_ephi[2+ku]*powers_ephi[2+ku]
                        }
                    }
                }
            }
        }
    }
}

void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegral_withChebyshev(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s){
    // double rho = sqrt(x*x+y*y);
    // double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    
    int n_2=floor(n/2);
    int n_max = n%2==1 && abs(m)%2==0 ? n_2+2 : n_2+1;//K_n+1
    int nu_2=floor(vu/2);
    int nu_max = vu%2==1 && abs(mu)%2==0 ? nu_2+2 : nu_2+1;//K_v+1
    // std::cout<<"K_n+1 = "<<n_max<<", K_v+1 = "<<nu_max<<std::endl;
    
    dcomplex_t *chebyinte=new dcomplex_t[8*(n_max+nu_max)];
    int n0 = n % 2, m0 = abs(m) % 2, v0 = vu % 2, u0 = abs(mu) % 2;
    int iu = abs(n0-m0)+2*abs(v0-u0);//I_{n,m,vu,mu}>>> n:tar; vu:sor
    int ju = m0+2*u0;
    // std::cout<<"iu = "<<iu<<", ju = "<<ju<<std::endl;
    // int mmu=abs(m-mu);/// 问题所在！！！！！！！>>> 已解决
    for(int l=0;l<n_max+nu_max;l++){
        int shift=8*l;
        SommerfeldIntegralChebyshev(l,m-mu,iu,ju,x,y,z_tlayer,z_slayer,scale,&chebyinte[shift]);
    }
    double sign_m = m>=0 ? 1.0 : pow_m1(m);
    double sign_mu = mu>=0 ? 1.0 : pow_m1(mu);
    // double sign_mmu = m-mu>=0 ? 1.0 : pow_m1(mmu);
    double sign = sign_m*sign_mu;///*sign_mmu
    
    int l = omega_[ell_]>=omega_[ell_prime_] ? n : vu;
    int l_2=floor(l/2)+1;
    double kappa_min= omega_[ell_]>=omega_[ell_prime_] ? omega_[ell_prime_] : omega_[ell_];
    // double kappa_max= omega_[ell_]>=omega_[ell_prime_] ? omega_[ell_] : omega_[ell_prime_];
    // double gamma=kappa_min/kappa_max;
    double gamma= omega_[ell_]/omega_[ell_prime_];
    if(gamma>1){gamma=1.0/gamma;}
    double a=gamma*gamma;
    double b=1.0-a;
    double *c_nm=new double[midx(l_2+1,l_2+1)+1];
    ChebyshevpolyExp(l_2+1,a,b,c_nm);

    double scn = n==0 ? 0.0 : lngammadouble_[2*n-1];
    double scv = vu==0 ? 0.0 : lngammadouble_[2*vu-1];
    double scnm = -scn - scv + (n+1)*log(omega_[ell_]*scale)+(vu+1)*log(omega_[ell_prime_]*scale);
    // std::cout<<"scnm = "<<exp(scn)<<", "<<exp(scv)<<", "<<exp(lngamma_[4])<<", "<<exp(lngamma_[2])<<std::endl;

    int imax = omega_[ell_]<=omega_[ell_prime_] ? n_max : nu_max;
    int jmax = omega_[ell_]<=omega_[ell_prime_] ? nu_max : n_max;
    for(int index=0;index<8;index++){
        dcomplex_t temp{0.0,0.0};
        for(int i=0;i<imax;i++){
            for(int j=0;j<jmax;j++){
                int l0 = i<=j ? 0 : i-j ;
                dcomplex_t Aijmu=0.0;
                for(int l=i;l<i+j+1;l++){
                    dcomplex_t sc = exp(lngamma_[2*l+1]-2.0*l*log(kappa_min*fabs(z_tlayer-z_slayer)/2.0)+scnm);
                    Aijmu += sc*c_nm[midx(j,l-i)]*chebyinte[8*l+index];
                    // if(fabs(chebyinte[8*l+index])>0){std::cout<<"(l,mm) = "<<l<<", "<<m-mu<<" >>> c("<<j<<", "<<l-i<<") = "<<c_nm[midx(j,l-i)]<<", Dnvlk = "<<sc<<", inte1("<<index<<") = "<<chebyinte[8*l+index]<<std::endl;}
                }
                for(int l=l0;l<i+1;l++){
                    dcomplex_t sc = exp(lngamma_[2*l+1]-2.0*l*log(kappa_min*fabs(z_tlayer-z_slayer)/2.0)+scnm);
                    Aijmu += sc*c_nm[midx(j,i-l)]*chebyinte[8*l+index];
                    // if(fabs(chebyinte[8*l+index])>0){std::cout<<"(l,mm) = "<<l<<", "<<m-mu<<" >>> c("<<j<<", "<<l-i<<") = "<<c_nm[midx(j,i-l)]<<", Dnvlk = "<<sc<<", inte2("<<index<<") = "<<chebyinte[8*l+index]<<std::endl;}
                }
                for(int l=1;l<j-i+1;l++){
                    dcomplex_t sc = exp(lngamma_[2*l+1]-2.0*l*log(kappa_min*fabs(z_tlayer-z_slayer)/2.0)+scnm);
                    Aijmu += sc*c_nm[midx(j,l+i)]*chebyinte[8*l+index];
                    // if(fabs(chebyinte[8*l+index])>0){std::cout<<"(l,mm) = "<<l<<", "<<m-mu<<" >>> c("<<j<<", "<<l-i<<") = "<<c_nm[midx(j,l+i)]<<", Dnvlk = "<<sc<<", inte3("<<index<<") = "<<chebyinte[8*l+index]<<std::endl;}
                }
                if(omega_[ell_]<=omega_[ell_prime_]){
                    temp+=Bnmk_[tidx(n,abs(m),i)]*Bnmk_[tidx(vu,abs(mu),j)]*Aijmu;
                    // if(fabs(Aijmu)>0){std::cout<<"(i,j) = "<<i<<", "<<j<<" >>> Bnmi = "<<Bnmk_[tidx(n, abs(m), i)]<<", Bvuj = "<<Bnmk_[tidx(vu, abs(mu),j)]<<", Amukij = "<<Aijmu<<std::endl;}
                }else{
                    temp+=Bnmk_[tidx(n,abs(m),j)]*Bnmk_[tidx(vu,abs(mu),i)]*Aijmu;
                    // if(fabs(Aijmu)>0){std::cout<<"(i,j) = "<<i<<", "<<j<<" >>> Bnmj = "<<Bnmk_[tidx(n, abs(m), j)]<<", Bvui = "<<Bnmk_[tidx(vu, abs(mu),i)]<<", Amukij = "<<Aijmu<<std::endl;}
                } 
            }
        }
        s[index] = 0.5*sign*temp;
    }
    delete []chebyinte;
    delete []c_nm;
}

//--------------------------------Chebyshev--------------------------------------------------------------------------------------------



dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegrandT(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale,  const double a, const double b, double t){
    double rho = sqrt(x*x+y*y);
    //double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    dcomplex_t I(0.0, 1.0);

    double kappa = omega_[ell_];
    double kappa_p = omega_[ell_prime_];
    // double am = kappa>=kappa_p?kappa:kappa_p;
    double am=max_omega_+1.0;
    double ka = kappa_p/am;
    dcomplex_t  u = ka-I*sqrt(1.0-ka*ka);
    dcomplex_t  kz_prime = kappa_p - am*u*t;
    dcomplex_t k_rho = sqrt(kappa_p*kappa_p-kz_prime*kz_prime);
    dcomplex_t kz = sqrt(kappa *kappa - k_rho *k_rho);
    if(imag(kz)<0){kz=-kz;}
    // std::cout<<"integral_part_finite_c = "<<ka<<", "<<u<<", "<<kz_prime<<", "<<k_rho<<", "<<kz<<i*kz*z-i*kz_prime*zp<<", "<<std::endl;

    dcomplex_t *legendre = new dcomplex_t[(n + 1) * (n + 2) / 2];
    sphPlm(n, kz/kappa, legendre);
    dcomplex_t *legendrep = new dcomplex_t[(vu + 1) * (vu + 2) / 2];
    sphPlm(vu, kz_prime/kappa_p, legendrep);

    double scale_part_n=0.0;
    double scale_part_v=0.0;
    if(n==0){
        scale_part_n = log(kappa*scale);
    }else{
        scale_part_n = (n+1)*log(kappa*scale)-lngammadouble_[2*n-1];
    }
    if(vu==0){
        scale_part_v = log(kappa_p*scale);
    }else{
        scale_part_v = (vu+1)*log(kappa_p*scale)-lngammadouble_[2*vu-1];
        // if(vu==1){std::cout<<"scale_part_v = "<<vu<<", "<<(vu+1)*log(kappa_p*scale)<<", "<<lngammadouble_[2*vu-1]<<", "<<scale_part_v<<std::endl;}
    }
    double scale_part=scale_part_n+scale_part_v;

    double s_sign = z_positive_ ? 1 : -1; // s_{ll'}^{\ast,\star}
    dcomplex_t Exponential_part_z = s_sign*(kz*z_tlayer-kz_prime*z_slayer); // s_{ll'}^{\ast,\star}*(k_{lz}z-k_{l'z}z') --- 虚部应 >= 0
    // std::cout<<"Exponential_part_z_f = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;
    // if(imag(Exponential_part_z)<0){std::cout<<"Exponential_part_z_f = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;}
    dcomplex_t sigma[5];
    computeDensity(k_rho, sigma);
    // double sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
    
    dcomplex_t f1;
    
    double sign_m = m>=0 ? 1 : pow_m1(abs(m));
    double sign_mu = mu>=0 ? 1 : pow_m1(abs(mu));
    double sign = sign_mu * sign_m * (m-mu+ku>=0 ? 1.0 : pow_m1(abs(m-mu+ku)));
    
    if(std::abs(rho*k_rho)<1e-14 && m+ku==mu){//rho/r<1e-14
        f1 = sign*am*u*exp(I*Exponential_part_z+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*kz_prime;
    }else{
        dcomplex_t Jn=cbessel_Jn(abs(m-mu+ku), k_rho*rho);
        // dcomplex_t Jn=sp_bessel::besselJ(abs(m-mu+ku), k_rho*rho);
        f1 = sign*am*u*exp(I*Exponential_part_z+scale_part)*Jn*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*kz_prime;
    } 
    
    // std::cout<<"integral_part_finite = "<<", "<<k_rho<<computeDensity(k_rho)<<std::endl;
    delete [] legendre;
    delete [] legendrep;
    return f1;
}


std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_term(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double ekh){
    //double ekh1=pow(ekh_[level],k);
    double sigma=(b-a)/2.0;
    double q=exp(-eta_*(ekh-1.0/ekh));
    double delta=2.0*q/(1.0+q);
    double omega=eta_*(ekh+1.0/ekh)*delta/(1.0+q);
    double t1=a+sigma*delta;
    double t2=b-sigma*delta;
    std::complex<double> f1=SommerfeldIntegrandT(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, t1);
    std::complex<double> f2=SommerfeldIntegrandT(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, t2);
    return omega*(f1+f2);
}

std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_part_sum(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, int nTrunc, int level){
    double ekh=ekh_[level];
    int idx=1;
    std::complex<double> s=TanhSinhQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, ekh);
    for (int k=2; k<=nTrunc; k++){
        ekh=ekh*ekh_[level-1];
        idx=idx+2;
        s+=TanhSinhQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, ekh);
    }
    return s;
}

int GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad_trunc_index(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b, double eps, std::complex<double> &s){
    double eh=ekh_[0];
    double ekh=eh;
    unsigned int nTruncation;
    for (nTruncation=1; nTruncation<=max_nTruncation_; nTruncation++){
        std::complex<double> t=TanhSinhQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, ekh);
        s=s+t;
        if (abs(t)<=eps*abs(s)){
            return nTruncation;
        }
        ekh=ekh*eh;
    }
    // std::cout<<"!!! ===> In function:  int DoubleExponentialQuadrature::TanhSinhQuad_trunc_index(std::complex<double> (*f)(double),const double a, const double b, double eps, std::complex<double> &s)!"<<std::endl;
    // std::cout<<"!!! Warning: Largest number of truncated terms in the TanhSinh quadrature is not enough!"<<std::endl;
    return max_nTruncation_;
}

std::complex<double> GreensFunctionElectricReactionFieldLayeredMedia::TanhSinhQuad(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, const double b,int &level,int &nTruncation, const double eps){
    double sigma=(b-a)/2.0;
    double gamma=(b+a)/2.0;
    double h=max_h_;
    std::complex<double> s=SommerfeldIntegrandT(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, gamma)*eta_;
    nTruncation=TanhSinhQuad_trunc_index(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, eps,s);
    int n_refine=nTruncation;
    std::complex<double> val=sigma*h*s;
    std::complex<double> old=sigma*h*s;    //std::cout<<std::setprecision(16)<<val<<std::endl;
    level=0;
    while(level<max_level_){
        level=level+1;
        h=h/2.0;
        std::complex<double> s=TanhSinhQuad_part_sum(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, b, n_refine,level);
        val=old/2.0+sigma*h*s;
        if (abs(val-old)<=eps*abs(val) || abs(val-old)<1.0e-13){//  
            // std::cout<<"integral_f  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;
            return val;
        }
        // if(level==max_level_){std::cout<<"integral_f  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;}
        old=val;
        n_refine=2*n_refine;
    }

    // std::cout<<"!!! ===> In function:  std::complex<double> DoubleExponentialQuadrature::TanhSinhQuad(std::complex<double> (*f)(double), const double a, const double b, int &level, int &nTruncation,const double eps)!"<<std::endl;
    // std::cout<<"!!! ===> Warning: TanhSinh quadrature does not achieve required accuracy!"<<std::endl;
    return val;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegrand(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double t){
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    dcomplex_t I(0.0, 1.0);

    double kappa = omega_[ell_];
    double kappa_p = omega_[ell_prime_];
    // double am = kappa>=kappa_p?kappa:kappa_p;
    double am=max_omega_+1.0;
    dcomplex_t k_rho = (I * rho + fabs(z_tlayer-z_slayer)) * t/r  + am;
    dcomplex_t jac = (I * rho + fabs(z_tlayer-z_slayer))/r;
    
    dcomplex_t *legendre = new dcomplex_t[(n + 1) * (n + 2) / 2];
    dcomplex_t *legendrep = new dcomplex_t[(vu + 1) * (vu + 2) / 2];
    dcomplex_t kz_prime=-sqrt(kappa_p*kappa_p-k_rho*k_rho);
    dcomplex_t kz=-sqrt(kappa*kappa-k_rho*k_rho);
    if(imag(kz_prime)<0){kz_prime=-kz_prime;}
    if(imag(kz)<0){kz=-kz;}
    sphPlm(n, kz/kappa, legendre);
    sphPlm(vu, kz_prime/kappa_p, legendrep);

    double sign_m = m>=0 ? 1 : pow_m1(abs(m));
    double sign_mu = mu>=0 ? 1 : pow_m1(abs(mu));
    double sign = sign_mu * sign_m * (m-mu+ku>=0 ? 1.0 : pow_m1(abs(m-mu+ku)));

    double scale_part_n;
    double scale_part_v;
    if(n==0){
        scale_part_n = log(kappa*scale);
    }else{
        scale_part_n = (n+1)*log(kappa*scale)-lngammadouble_[2*n-1];
    }
    if(vu==0){
        scale_part_v = log(kappa_p*scale);
    }else{
        scale_part_v = (vu+1)*log(kappa_p*scale)-lngammadouble_[2*vu-1];
    }
    double scale_part=scale_part_n+scale_part_v;
    
    double s_sign = z_positive_ ? 1 : -1; // s_{ll'}^{\ast,\star}
    dcomplex_t Exponential_part_z = s_sign*(kz*z_tlayer-kz_prime*z_slayer); // s_{ll'}^{\ast,\star}*(k_{lz}z-k_{l'z}z') --- 虚部应 >= 0
    // std::cout<<"Exponential_part_z_i = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;
    // if(imag(Exponential_part_z)<0){std::cout<<"Exponential_part_z_i = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;}
    dcomplex_t sigma[5];
    computeDensity(k_rho, sigma);
    // double sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
    
    dcomplex_t f1;
    if(rho/r<1e-14 && m+ku==mu){//std::abs(rho*k_rho)<1e-14
        f1 = sign*jac*exp(I*Exponential_part_z+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*k_rho;//kzp
        // std::cout<<"integral_if_t  = "<<f1<<", "<<k_rho<<", "<<kz<<", "<<kzp<<", "<<i*kz*z - i*kzp*zp<<", "<<jac*exp(i*kz*z - i*kzp*zp+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]<<", "<<k_rho/kzp<<", "<<computeDensity(k_rho)<<std::endl;
    }else{
        dcomplex_t Hn=cbessel_Hn1(abs(m-mu+ku), k_rho*rho);
        // dcomplex_t Hn=sp_bessel::hankelH1(abs(m-mu+ku), k_rho*rho);
        f1 = sign*jac*exp(I*Exponential_part_z+scale_part)*Hn *legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*k_rho;//kzp
        // std::cout<<"integral_if_f  = "<<f1<<", "<<k_rho<<", "<<kz<<", "<<kzp<<", "<<i*kz*z - i*kzp*zp<<", "<<jac*exp(i*kz*z - i*kzp*zp+scale_part)*sp_bessel::hankelH1(abs(m-mu), k_rho*rho) *legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]<<", "<<k_rho/kzp<<", "<<computeDensity(k_rho)<<std::endl;
    }
    
    delete [] legendre;
    delete [] legendrep;
    return f1;

}//输入的m,mu尽量是正的,z>zp

// dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegrand(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double t){
//     double rho = sqrt(x*x+y*y);
//     double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
//     dcomplex_t I(0.0, 1.0);
//     double kappa = omega_[ell_];
//     double kappa_p = omega_[ell_prime_];
//     double am = kappa>=kappa_p?kappa:kappa_p;
//     am=am+1.0;
//     dcomplex_t k_rho = (-I * rho + fabs(z_tlayer-z_slayer)) * t/r  + am;
//     dcomplex_t jac = (-I * rho + fabs(z_tlayer-z_slayer))/r;
//     dcomplex_t *legendre = new dcomplex_t[(n + 1) * (n + 2) / 2];
//     dcomplex_t *legendrep = new dcomplex_t[(vu + 1) * (vu + 2) / 2];
//     dcomplex_t kz_prime=-sqrt(kappa_p*kappa_p-k_rho*k_rho);
//     dcomplex_t kz=-sqrt(kappa*kappa-k_rho*k_rho);
//     if(imag(kz_prime)<0){kz_prime=-kz_prime;}
//     if(imag(kz)<0){kz=-kz;}
//     sphPlm(n, kz/kappa, legendre);
//     sphPlm(vu, kz_prime/kappa_p, legendrep);
//     double sign_m = m>=0 ? 1 : pow_m1(abs(m));
//     double sign_mu = mu>=0 ? 1 : pow_m1(abs(mu));
//     double sign = sign_mu * sign_m * (m-mu+ku>=0 ? 1.0 : pow_m1(abs(m-mu+ku)));
//     double scale_part_n;
//     double scale_part_v;
//     if(n==0){
//         scale_part_n = log(kappa*scale);
//     }else{
//         scale_part_n = (n+1)*log(kappa*scale)-lngammadouble_[2*n-1];
//     }
//     if(vu==0){
//         scale_part_v = log(kappa_p*scale);
//     }else{
//         scale_part_v = (vu+1)*log(kappa_p*scale)-lngammadouble_[2*vu-1];
//     }
//     double scale_part=scale_part_n+scale_part_v;
//     double s_sign = z_positive_ ? 1 : -1; // s_{ll'}^{\ast,\star}
//     dcomplex_t Exponential_part_z = s_sign*(kz*z_tlayer-kz_prime*z_slayer); // s_{ll'}^{\ast,\star}*(k_{lz}z-k_{l'z}z') --- 虚部应 >= 0
//     // std::cout<<"Exponential_part_z_i = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;
//     // if(imag(Exponential_part_z)<0){std::cout<<"Exponential_part_z_i = "<<s_sign<<", "<<kz*z_tlayer-kz_prime*z_slayer<<std::endl;}
//     dcomplex_t sigma[5];
//     computeDensity(k_rho, sigma);
//     double sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
//     dcomplex_t f1;
//     if(rho/r<1e-14 && m+ku==mu){
//         f1 = sign*jac*exp(I*Exponential_part_z+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*k_rho;//kzp
//         // std::cout<<"integral_if_t  = "<<f1<<", "<<k_rho<<", "<<kz<<", "<<kzp<<", "<<i*kz*z - i*kzp*zp<<", "<<jac*exp(i*kz*z - i*kzp*zp+scale_part)*legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]<<", "<<k_rho/kzp<<", "<<computeDensity(k_rho)<<std::endl;
//     }else{
//         f1 = sign*jac*exp(I*Exponential_part_z+scale_part)*sp_bessel::hankelH2(abs(m-mu+ku), k_rho*rho) *legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]*sigma[iu]*k_rho;//kzp
//         // std::cout<<"integral_if_f  = "<<f1<<", "<<k_rho<<", "<<kz<<", "<<kzp<<", "<<i*kz*z - i*kzp*zp<<", "<<jac*exp(i*kz*z - i*kzp*zp+scale_part)*sp_bessel::hankelH1(abs(m-mu), k_rho*rho) *legendre[midx(n,abs(m))]*legendrep[midx(vu,abs(mu))]<<", "<<k_rho/kzp<<", "<<computeDensity(k_rho)<<std::endl;
//     }
//     delete [] legendre;
//     delete [] legendrep;
//     return f1;

// }//输入的m,mu尽量是正的,z>zp

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_term(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double ekh){
    double delta=exp(-ekh)/ekh;
    dcomplex_t f0=SommerfeldIntegrand(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, a+delta);
    return f0*(1.0+ekh)*delta;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_part_sum(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a,double eh, double e2h, int nTrunc){
    double ekh=eh;
    dcomplex_t s=MixedQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a,ekh);
    for (int k=2; k<=nTrunc; k++){
        ekh=ekh*e2h;
        s+=MixedQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, ekh);
    }
    return s;
}

int GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad_trunc_index(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, double eh, double eps, dcomplex_t &s){
    double ekh=eh;
    unsigned int nTruncation;
    for (nTruncation=1; nTruncation<=max_nTruncation_; nTruncation++){
        dcomplex_t t=MixedQuad_term(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, ekh);
        s=s+t;
        if (abs(t)<=eps*abs(s)){
            // std::cout<<"integral_if_index  = "<<abs(t)<<", "<<abs(s)<<", "<<nTruncation<<std::endl;
            return nTruncation;
        }
        ekh=ekh*eh;
    }
    // std::cout<<"integral_if_index  = "<<nTruncation<<std::endl;
    // std::cout<<"!!! ===> In function: int DoubleExponentialQuadrature::MixedQuad_trunc_index(std::complex<double> (*f)(double),const double a, double eps, std::complex<double> &s)!"<<std::endl;
    // std::cout<<"!!! Warning: Largest number of truncated terms in the Mixed quadrature is not enough!"<<std::endl;
    return max_nTruncation_;
}

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::MixedQuad(int n, int m, int vu, int mu, int iu, int ku, double x, double y, double z_tlayer, double z_slayer, double scale, const double a, int &level, int &nLTruncation, int &nRTruncation, const double eps){
    double h=max_h_;
    double eh=ekh_[0];
    double delta=exp(-1.0);
    double omegak=2.0*delta;
    dcomplex_t s=SommerfeldIntegrand(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, a+delta)*omegak;
    nLTruncation=MixedQuad_trunc_index(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a,eh, eps, s);
    nRTruncation=MixedQuad_trunc_index(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a, 1.0/eh, eps, s);
    dcomplex_t val=h*s;
    dcomplex_t old=h*s;
    int n1= nLTruncation;
    int n2= nRTruncation;
    level=0;
    while(level<max_level_){
        level=level+1;
        double e2h=eh;
        h=h/2.0;
        eh=ekh_[level];
        dcomplex_t s1=MixedQuad_part_sum(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a,eh,e2h,n1);
        dcomplex_t s2=MixedQuad_part_sum(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, a,1.0/eh,1.0/e2h,n2);
        val=old/2.0+h*(s1+s2);
        // std::cout<<"integral_if  = "<<s<<", "<<old<<", "<<val<<", "<<s1<<", "<<s2<<", "<<e2h<<", "<<eh<<", "<<level<<std::endl;
        if (abs(val-old)<=eps*abs(val) || abs(val-old)<1.0e-13){  //
            // std::cout<<"integral_if_t  = "<<abs(val-old)<<", "<<abs(val-old)/abs(val)<<", "<<level<<std::endl;
            return val;
        }
        old=val;
        n1=2*n1;
        n2=2*n2;
    }
    // std::cout<<"!!! ===> In function:  std::complex<double> DoubleExponentialQuadrature::MixedQuad(std::complex<double> (*f)(double), const double a, int &level, int &nLTruncation, int &nRTruncation, const double eps)!"<<std::endl;
    // std::cout<<"!!! ===> Warning: Mixed quadrature does not achieve required accuracy!"<<std::endl;
    return val;
}

// void GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(const dcomplex_t k_rho, dcomplex_t *retval)
// {
//     // double k_rho = 1.3;
//     dcomplex_t k_ellz[nLayers];  //k_{\ell z} 
//     for (int i=0; i<nLayers; i++){
//         k_ellz[i] = sqrt(omega_[i]*omega_[i]-k_rho*k_rho);
//         if(imag(k_ellz[i])<0){k_ellz[i]=-k_ellz[i];}//!!!!!!!!!!!!!
//     }
//     dcomplex_t R_upper[nLayers-1];   // R_{01}, R_{12}, ..., R_{L-2,L-1}=R_{nL-3,nL-2}\ ,\ L=nL-1
//     dcomplex_t R_down[nLayers-1];    // R_{10}, R_{21}, ..., R_{L-1,L-2}
//     dcomplex_t T_upper[nLayers-1];   // T_{01}, T_{12}, ..., T_{L-2,L-1}
//     dcomplex_t T_down[nLayers-1];    // T_{10}, T_{21}, ..., T_{L-1,L-2}
//     for (int i=0; i<nLayers-1; i++){
//         dcomplex_t den = a_[i+1]*b_[i]*k_ellz[i]+a_[i]*b_[i+1]*k_ellz[i+1]; 
//         R_upper[i] = (a_[i+1]*b_[i]*k_ellz[i]-a_[i]*b_[i+1]*k_ellz[i+1]) / den;
//         R_down[i] = -R_upper[i];
//         T_upper[i] = 2*a_[i]*b_[i]*k_ellz[i] / den;
//         T_down[i] = 2*a_[i+1]*b_[i+1]*k_ellz[i+1] / den;
//     }
//     dcomplex_t expterm[nLayers];    // exp(2ik_{\ell z}(d_0-d_{-1})), exp(2ik_{\ell z}(d_1-d_0)), ...,  exp(2ik_{\ell z}(d_L-d_{L-1}))\ ,\ L=nL-1
//     dcomplex_t I(0, 1);
//     for (int i=0; i<nLayers; i++){
//         expterm[i]=exp(2.0*I*k_ellz[i]*(layer_z[i]-layer_z[i+1]));//z_{l-1}-z_l=layer_z[l]-layer_z[l+1]
//     }
//     dcomplex_t tR_upper[nLayers]; // \tilde R_{0,1}, \tilde R_{1,2}, ..., \tilde R_{L-1,L}, \tilde R_{L,L+1}=\tilde R_{nL-1,nL}\ ,\ L=nL-1
//     dcomplex_t tR_down[nLayers];  // \tilde R_{0,-1}, \tilde R_{1,0}, ..., \tilde R_{L-1,L-2}, \tilde R_{L,L-1}=\tilde R_{nL-1,nL-2}
//     dcomplex_t Q[nLayers];//\sigma^{\star,*}_{l',l'}的分母
//     tR_down[0] = 0.0;//\tilde R_{0,-1}
//     tR_upper[nLayers-1] = 0.0;//\tilde R_{L,L+1}
//     for (int i=nLayers-1; i>0; i--){//tR_upper[i]=\tilde R_{i,i+1}
//         tR_upper[i-1] = (R_upper[i-1]+tR_upper[i]*expterm[i])
//                         /(1.0+R_upper[i-1]*tR_upper[i]*expterm[i]);
//     }
//     for (int i=0; i<nLayers-1; i++){//tR_down[i]=\tilde R_{i,i-1}
//         tR_down[i+1] = (R_down[i] + tR_down[i] * expterm[i])
//                        /(1.0+R_down[i]*tR_down[i]*expterm[i]);
//     }
//     for (int i=0; i<nLayers; i++){
//         Q[i] = 1.0 / (1.0-tR_upper[i]*tR_down[i]*expterm[i]);
//     }
//     dcomplex_t S_upper[nLayers-1]; // S_{01}, S_{12}, ..., S_{L-2,L-1}, S_{L-1,L}=S_{nL-2,nL-1}\ ,\ L=nL-1
//     dcomplex_t S_down[nLayers-1];  // S_{10}, S_{21}, ..., S_{L-1,L-2}, S_{L,L-1}=S_{nL-1,nL-2}
//     for (int i=0; i<nLayers-1; i++) {
//         dcomplex_t tmp = exp(I*(k_ellz[i+1]-k_ellz[i])*layer_z[i+1]);
//         S_upper[i] = T_upper[i]* tmp / (1.0+R_upper[i]*tR_upper[i+1]*expterm[i+1]);
//         S_down[i]  = T_down[i]*tmp / (1.0+R_down[i]*tR_down[i]*expterm[i]);
//         // S_upper[i] = T_upper[i] / (1.0+R_upper[i]*tR_upper[i+1]*expterm[i+1]);
//         // S_down[i]  = T_down[i] / (1.0+R_down[i]*tR_down[i]*expterm[i]);
//     }
//     dcomplex_t sigma11[nLayers], sigma12[nLayers], sigma21[nLayers], sigma22[nLayers];//\sigma^{\star,*}_{l',l'}
//     for (int i=0; i<nLayers; i++){
//         sigma11[i] = Q[i]*tR_upper[i];//\sigma^{--}_{l',l'}
//         sigma12[i] = tR_down[i]*sigma11[i];//\sigma^{-+}_{l',l'}
//         sigma21[i] = sigma12[i];//\sigma^{+-}_{l',l'}
//         sigma22[i] = Q[i]*tR_down[i];//\sigma^{++}_{l',l'}
//     }
//     int ind=0;
//     for (int sell=0; sell<nLayers; sell++) {
//         dcomplex_t tT_upper = 1.0;
//         dcomplex_t tT_down = 1.0;
//         ind=4*nLayers*sell+sell*4;
//         for (int tell=sell-1; tell>=0; tell--) {
//             // tT_down *= S_down[tell]*exp(I*(k_ellz[tell+1]-k_ellz[tell])*layer_z[tell+1]);
//             tT_down *= S_down[tell];
//             retval[--ind] = tT_down * tR_down[tell] * Q[sell];//\sigma^{++}_{l,l'}
//             retval[--ind] = tT_down * tR_down[tell] * sigma11[sell];//\sigma^{+-}_{l,l'}
//             retval[--ind] = tT_down * Q[sell];//\sigma^{-+}_{l,l'}
//             retval[--ind] = tT_down * sigma11[sell];//\sigma^{--}_{l,l'}
//         }
//         ind=ind+sell*4;
//         retval[ind++] = sigma11[sell];
//         retval[ind++] = sigma12[sell];
//         retval[ind++] = sigma21[sell];
//         retval[ind++] = sigma22[sell];
//         for (int tell=sell+1; tell<nLayers; tell++){
//             // tT_upper *= S_upper[tell-1]*exp(I*(k_ellz[tell]-k_ellz[tell-1])*layer_z[tell]);
//             tT_upper *= S_upper[tell-1];
//             retval[ind++] = tT_upper * tR_upper[tell] * Q[sell];//\sigma^{--}_{l,l'}
//             retval[ind++] = tT_upper * tR_upper[tell] * sigma22[sell];//\sigma^{-+}_{l,l'}
//             retval[ind++] = tT_upper * Q[sell];//\sigma^{+-}_{l,l'}
//             retval[ind++] = tT_upper * sigma22[sell];   //\sigma^{++}_{l,l'}        
//         }
//     }
// }

void GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(double *b, const dcomplex_t  k_rho, dcomplex_t *retval)
{
    // double k_rho = 1.3;
    dcomplex_t k_ellz[nLayers];  //k_{\ell z} 
    for (int i=0; i<nLayers; i++){
        k_ellz[i] = sqrt(omega_[i]*omega_[i]-k_rho*k_rho);
        if(imag(k_ellz[i])<0){k_ellz[i]=-k_ellz[i];}//!!!!!!!!!!!!!
    }
    dcomplex_t R_upper[nLayers-1];   // R_{01}, R_{12}, ..., R_{L-2,L-1}=R_{nL-3,nL-2}\ ,\ L=nL-1
    dcomplex_t R_down[nLayers-1];    // R_{10}, R_{21}, ..., R_{L-1,L-2}
    dcomplex_t T_upper[nLayers-1];   // T_{01}, T_{12}, ..., T_{L-2,L-1}
    dcomplex_t T_down[nLayers-1];    // T_{10}, T_{21}, ..., T_{L-1,L-2}
    for (int i=0; i<nLayers-1; i++){
        dcomplex_t den = b[i]*k_ellz[i]+b[i+1]*k_ellz[i+1]; 
        R_upper[i] = (b[i]*k_ellz[i]-b[i+1]*k_ellz[i+1]) / den;
        R_down[i] = -R_upper[i];
        T_upper[i] = 2*b[i]*k_ellz[i] / den;
        T_down[i] = 2*b[i+1]*k_ellz[i+1] / den;
    }
    dcomplex_t expterm[nLayers];    // exp(2ik_{\ell z}(d_0-d_{-1})), exp(2ik_{\ell z}(d_1-d_0)), ...,  exp(2ik_{\ell z}(d_L-d_{L-1}))\ ,\ L=nL-1
    dcomplex_t I(0, 1);
    for (int i=0; i<nLayers; i++){
        expterm[i]=exp(2.0*I*k_ellz[i]*(layer_z[i]-layer_z[i+1]));//z_{l-1}-z_l=layer_z[l]-layer_z[l+1]
    }
    dcomplex_t tR_upper[nLayers]; // \tilde R_{0,1}, \tilde R_{1,2}, ..., \tilde R_{L-1,L}, \tilde R_{L,L+1}=\tilde R_{nL-1,nL}\ ,\ L=nL-1
    dcomplex_t tR_down[nLayers];  // \tilde R_{0,-1}, \tilde R_{1,0}, ..., \tilde R_{L-1,L-2}, \tilde R_{L,L-1}=\tilde R_{nL-1,nL-2}
    dcomplex_t Q[nLayers];//\sigma^{\star,*}_{l',l'}的分母

    tR_down[0] = 0.0;//\tilde R_{0,-1}
    tR_upper[nLayers-1] = 0.0;//\tilde R_{L,L+1}
    for (int i=nLayers-1; i>0; i--){//tR_upper[i]=\tilde R_{i,i+1}
        tR_upper[i-1] = (R_upper[i-1]+tR_upper[i]*expterm[i])
                        /(1.0+R_upper[i-1]*tR_upper[i]*expterm[i]);
    }
    for (int i=0; i<nLayers-1; i++){//tR_down[i]=\tilde R_{i,i-1}
        tR_down[i+1] = (R_down[i] + tR_down[i] * expterm[i])
                       /(1.0+R_down[i]*tR_down[i]*expterm[i]);
    }
    for (int i=0; i<nLayers; i++){
        Q[i] = 1.0 / (1.0-tR_upper[i]*tR_down[i]*expterm[i]);
    }

    dcomplex_t S_upper[nLayers-1]; // S_{01}, S_{12}, ..., S_{L-2,L-1}, S_{L-1,L}=S_{nL-2,nL-1}\ ,\ L=nL-1
    dcomplex_t S_down[nLayers-1];  // S_{10}, S_{21}, ..., S_{L-1,L-2}, S_{L,L-1}=S_{nL-1,nL-2}
    for (int i=0; i<nLayers-1; i++) {
        dcomplex_t tmp = exp(I*(k_ellz[i+1]-k_ellz[i])*layer_z[i+1]);
        S_upper[i] = T_upper[i]* tmp / (1.0+R_upper[i]*tR_upper[i+1]*expterm[i+1]);
        S_down[i]  = T_down[i]*tmp / (1.0+R_down[i]*tR_down[i]*expterm[i]);
        // S_upper[i] = T_upper[i] / (1.0+R_upper[i]*tR_upper[i+1]*expterm[i+1]);
        // S_down[i]  = T_down[i] / (1.0+R_down[i]*tR_down[i]*expterm[i]);
    }

    dcomplex_t sigma11[nLayers], sigma12[nLayers], sigma21[nLayers], sigma22[nLayers];//\sigma^{\star,*}_{l',l'}
    for (int i=0; i<nLayers; i++){
        sigma11[i] = Q[i]*tR_upper[i];//\sigma^{--}_{l',l'}
        sigma12[i] = tR_down[i]*sigma11[i];//\sigma^{-+}_{l',l'}
        sigma21[i] = sigma12[i];//\sigma^{+-}_{l',l'}
        sigma22[i] = Q[i]*tR_down[i];//\sigma^{++}_{l',l'}
    }
    int ind=0;
    for (int sell=0; sell<nLayers; sell++) {
        dcomplex_t tT_upper = 1.0;
        dcomplex_t tT_down = 1.0;
        ind=4*nLayers*sell+sell*4;
        for (int tell=sell-1; tell>=0; tell--) {
            // tT_down *= S_down[tell]*exp(I*(k_ellz[tell+1]-k_ellz[tell])*layer_z[tell+1]);
            tT_down *= S_down[tell];
            retval[--ind] = tT_down * tR_down[tell] * Q[sell];//\sigma^{++}_{l,l'}
            retval[--ind] = tT_down * tR_down[tell] * sigma11[sell];//\sigma^{+-}_{l,l'}
            retval[--ind] = tT_down * Q[sell];//\sigma^{-+}_{l,l'}
            retval[--ind] = tT_down * sigma11[sell];//\sigma^{--}_{l,l'}
        }
        ind=ind+sell*4;
        retval[ind++] = sigma11[sell];
        retval[ind++] = sigma12[sell];
        retval[ind++] = sigma21[sell];
        retval[ind++] = sigma22[sell];
        for (int tell=sell+1; tell<nLayers; tell++){
            // tT_upper *= S_upper[tell-1]*exp(I*(k_ellz[tell]-k_ellz[tell-1])*layer_z[tell]);
            tT_upper *= S_upper[tell-1];
            retval[ind++] = tT_upper * tR_upper[tell] * Q[sell];//\sigma^{--}_{l,l'}
            retval[ind++] = tT_upper * tR_upper[tell] * sigma22[sell];//\sigma^{-+}_{l,l'}
            retval[ind++] = tT_upper * Q[sell];//\sigma^{+-}_{l,l'}
            retval[ind++] = tT_upper * sigma22[sell];   //\sigma^{++}_{l,l'}        
        }
    }
}

// void GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(const int np, const dcomplex_t * k_rho, dcomplex_t *retval)
// {   
//     int shift=0;
//     for (int i=0; i<np; i++){
//         computeDensity(k_rho[i], retval+shift);
//         shift += 4*nLayers*nLayers;
//     } 
// }

void GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(const int np, double *b, const dcomplex_t * k_rho, dcomplex_t *retval)
{   
    int shift=0;
    for (int i=0; i<np; i++){
        computeDensity(b, k_rho[i], retval+shift);
        shift += 4*nLayers*nLayers;
    } 
}

// dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(dcomplex_t k_rho)
// {
//     dcomplex_t ret[4*nLayers*nLayers];
//     computeDensity(k_rho, ret);
//     return ret[(ell_prime_*nLayers + ell_)*4+sign_];
// }

dcomplex_t GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(double *b, const dcomplex_t k_rho)
{   
    dcomplex_t ret[4*nLayers*nLayers];
    computeDensity(b, k_rho, ret);
    return ret[(ell_prime_*nLayers + ell_)*4+sign_];
}

void GreensFunctionElectricReactionFieldLayeredMedia::computeDensity(const dcomplex_t k_rho, dcomplex_t *ret)
{   
    double mu_1[nLayers], epsilon_1[nLayers];
    for(int i=0; i<nLayers; i++){
        mu_1[i] = 1/mu_[i];
        epsilon_1[i] = 1/epsilon_[i];
    }
    // int index = (ell_prime_*nLayers + ell_)*4+sign_;
    dcomplex_t sigma_mu = computeDensity(mu_1, k_rho);
    dcomplex_t sigma_epslion = computeDensity(epsilon_1, k_rho);

    dcomplex_t k_ellz[nLayers];  //k_{\ell z} 
    for (int i=0; i<nLayers; i++){
        k_ellz[i] = sqrt(omega_[i]*omega_[i]-k_rho*k_rho);
        if(imag(k_ellz[i])<0){k_ellz[i]=-k_ellz[i];}
    }
    double gamma=mu_[ell_]/mu_[ell_prime_]/omega_[ell_]/omega_[ell_];//\gamma_{ll'}=\mu_l/(mu_{l'}k_{l}^2)
    dcomplex_t sigma[5];
    sigma[0] = sigma_mu/k_ellz[ell_prime_];  // \sigma^{\ast\star}_{l,l',1}
    sigma[1] = gamma*k_rho*k_ellz[ell_]/k_ellz[ell_prime_]*sigma_epslion;  // \sigma^{\ast\star}_{l,l',2}
    sigma[2] = gamma*k_ellz[ell_]*sigma_epslion;  // \sigma^{\ast\star}_{l,l',3}
    sigma[3] = gamma*k_rho*sigma_epslion;  // \sigma^{\ast\star}_{l,l',4}
    sigma[4] = gamma*k_rho*k_rho*sigma_epslion/k_ellz[ell_prime_];  // \sigma^{\ast\star}_{l,l',5}

    ret[0] = sigma[0] + sigma[2];  // \sigma^{\ast\star}_{l,l',1}+\sigma^{\ast\star}_{l,l',3}
    ret[1] = sigma[1];  // \sigma^{\ast\star}_{l,l',2}
    ret[2] = sigma[0] - sigma[2];  // \sigma^{\ast\star}_{l,l',1}-\sigma^{\ast\star}_{l,l',3}
    ret[3] = sigma[3];  // \sigma^{\ast\star}_{l,l',4}
    ret[4] = sigma[4];  // \sigma^{\ast\star}_{l,l',5}

}

// void GreensFunctionElectricReactionFieldLayeredMedia::reflect_parts_in_ell_prime_layer(int ellprime, int ell, int sign, Array<Particle> * s_arr){
//     MLFMM3D::Particle * src=s_arr->data();
//     ulong_t len = s_arr->length();
//     switch(sign){
//         case 0:
//             if(ell<=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     // std::cout<<"before reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                     src[i].position[2] = 2*layer_z[ellprime+1]-src[i].position[2];
//                     // std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                 }
//             }
//         break;
//         case 1:
//             if(ell>=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     // std::cout<<"before reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                     src[i].position[2] = 2*layer_z[ellprime]-src[i].position[2];
//                     // std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                 }
//             }
//         break;
//         case 2:
//             if(ell<=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     // std::cout<<"before reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                     src[i].position[2] = 2*layer_z[ellprime+1]-src[i].position[2];
//                     // std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                 }
//             }
//         break;
//         case 3:
//             if(ell>=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     // std::cout<<"before reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                     src[i].position[2] = 2*layer_z[ellprime]-src[i].position[2];
//                     // std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
//                 }
//             }
//         break;
//         default:
//         exit(1);
//     }
// }

// void GreensFunctionElectricReactionFieldLayeredMedia::reflect_parts_in_ell_layer(int ellprime, int ell, int sign, Array<Particle> * t_arr){
//     MLFMM3D::Particle * tar=t_arr->data();
//     ulong_t len = t_arr->length();
//     switch(sign){
//         case 0:
//             if (ell>ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     tar[i].position[2] = 2*layer_z[ell+1]-tar[i].position[2];
//                 }
//             }
//         break;
//         case 1:
//             if (ell>=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     tar[i].position[2] = 2*layer_z[ell+1]-tar[i].position[2];
//                 }
//             }
//         break;
//         case 2:
//             if (ell<=ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     // std::cout<<"before reflect = "<<sign<<", "<<tar[i].position[2]<<std::endl;
//                     tar[i].position[2] = 2*layer_z[ell]-tar[i].position[2];
//                     // std::cout<<"after reflect = "<<sign<<", "<<tar[i].position[2]<<std::endl;
//                 }
//             }
//         break;
//         case 3:
//             if (ell<ellprime){
//                 for (ulong_t i=0; i<len; i++){
//                     tar[i].position[2] = 2*layer_z[ell]-tar[i].position[2];
//                 }
//             }
//         break;
//         default:
//         exit(1);
//     }
// }

double GreensFunctionElectricReactionFieldLayeredMedia::reflect_parts_in_ell_prime_layer(int ellprime, int ell, int sign, double z_p){
    double z_im=z_p;
    switch(sign){
        case 0:
            if(ell<=ellprime){
                z_im = 2*layer_z[ellprime+1]-z_p;// std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
            }
        break;
        case 1:
            if(ell>=ellprime){
                z_im = 2*layer_z[ellprime]-z_p;// std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
            }
        break;
        case 2:
            if(ell<=ellprime){
                z_im = 2*layer_z[ellprime+1]-z_p;// std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
            }
        break;
        case 3:
            if(ell>=ellprime){
                z_im = 2*layer_z[ellprime]-z_p;// std::cout<<"after reflect = "<<sign<<", "<<src[i].position[2]<<std::endl;
            }
        break;
        default:
        exit(1);
    }
    return z_im;
}

double GreensFunctionElectricReactionFieldLayeredMedia::reflect_parts_in_ell_layer(int ellprime, int ell, int sign, double z){
    double z_im=z;
    switch(sign){
        case 0:
            if (ell>ellprime){
                z_im = 2*layer_z[ell+1]-z;
            }
        break;
        case 1:
            if (ell>=ellprime){
                z_im = 2*layer_z[ell+1]-z;
            }
        break;
        case 2:
            if (ell<=ellprime){
                z_im = 2*layer_z[ell]-z;
                // std::cout<<"before reflect = "<<sign<<", "<<tar[i].position[2]<<std::endl;
            }
        break;
        case 3:
            if (ell<ellprime){
                z_im= 2*layer_z[ell]-z;
            }
        break;
        default:
        exit(1);
    }
    return z_im;
}


void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegral(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *s){
    double rho = sqrt(x*x+y*y);
    double r = sqrt(rho*rho+(z_tlayer-z_slayer)*(z_tlayer-z_slayer));
    int level, ntrunc, mtrunc;
    int TanhSinh_level, TanhSinh_ntrunc;
    dcomplex_t I(0, 1.0);

    dcomplex_t ephi = (rho / r <= 1.0e-14? dcomplex_t{1.0, 0.0} : dcomplex_t{x / rho, y / rho});             
    dcomplex_t powers_ephi[5];
    powers_ephi[2] = dcomplex_t{1.0, 0.0};
    for (int j = 1; j <= 2; ++j){       
        powers_ephi[2+j] = powers_ephi[2+j - 1] * ephi * I;
        powers_ephi[2-j] = powers_ephi[2-j + 1] / ephi / I;
    }
    // std::cout<<"integral ephi = "<<ephi<<", ephi^2 = "<<ephi*ephi<<", ephi^4 = "<<ephi*ephi*ephi*ephi<<", ephi^-2 = "<<1.0/ephi/ephi<<", ephi^-4 = "<<1.0/ephi/ephi/ephi/ephi<<std::endl;

    // int iu_list[8] = {0,1,1,2,2,3,3,4}; // sigma index
    // int ku_list[8] = {0,-1,1,-2,2,-1,1,0}; // kappa index
    int iu_list[8] = {0,1,2,3,4,1,2,3}; // sigma index
    int ku_list[8] = {0,1,2,1,0,-1,-2,-1}; // kappa index
    //I_{nm0}^{vu}(sigma_1-sigma_3), I_{nm1}^{vu}(sigma_2), I_{nm2}^{vu}(sigma_1+sigma_3), I_{nm1}^{vu}(sigma_4), I_{nm0}^{vu}(sigma_5), I_{nm,-1}^{vu}(sigma_2), I_{nm,-2}^{vu}(sigma_1+sigma_3), I_{nm,-1}^{vu}(sigma_4)
    for (int index=0; index<8; index++){
        s[index] = 0.0;
        int iu = iu_list[index];
        int ku = ku_list[index];
        int iu_sign = iu%2==0 ? 1 : 0;///sigma_sign[5]={-1.0,1.0,-1.0,1.0,-1.0};
        if(rho/r<1e-14 && m-mu+ku!=0){
            s[index] = 0.0;
        }
        else{
            if(m==mu && ku<0){///m==0 && mu==0
                s[index] = s[index-4]*powers_ephi[2+ku]*powers_ephi[2+ku]*pow_m_i(2*abs(ku));//e^{-2\ri\ku\varphi}
            }else{
                dcomplex_t s1=TanhSinhQuad(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, 0.0, 1.0, TanhSinh_level, TanhSinh_ntrunc, 1.0e-10);
                dcomplex_t s2=MixedQuad(n, m, vu, mu, iu, ku, x, y, z_tlayer, z_slayer, scale, 0.0, level, ntrunc, mtrunc, 1.0e-10);
                // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
                if(rho/r<1e-14 && m-mu+ku==0){
                    s[index] = (s1+s2)*powers_ephi[2+ku];
                    // std::cout<<"integral1 = "<<s1<<", "<<s2<<std::endl;
                }else{
                    s2 = (n+m+vu+mu+iu_sign)%2==0 ? std::real(s2) : I*std::imag(s2);
                    s[index] = (s1+s2)*powers_ephi[2+ku];
                    // std::cout<<"integral2 = "<<s1<<", "<<s2<<std::endl;
                } 
            }
            
            // std::cout<<"integral = "<<s1<<", "<<s2<<std::endl;
        }
    }
}

void GreensFunctionElectricReactionFieldLayeredMedia::SommerfeldIntegralMatrix(int n, int m, int vu, int mu, double x, double y, double z_tlayer, double z_slayer, double scale, dcomplex_t *M){
    dcomplex_t ri(0.0, 1.0), s[8];
    SommerfeldIntegral(n, m, vu, mu, x, y, z_tlayer, z_slayer, scale, s);

    //I_{002}^{00}(sigma_1-sigma_3)-I_{00,-2}^{00}(sigma_1-sigma_3), I_{00,-1}^{00}(sigma_2)-\ri*I_{001}^{00}(sigma_2), I_{000}^{00}(sigma_1+sigma_3), I_{00,-1}^{00}(sigma_2)+I_{001}^{00}(sigma_2), I_{002}^{00}(sigma_1-sigma_3)+I_{00,-2}^{00}(sigma_1-sigma_3)
    dcomplex_t alphi1[5] = {s[2]-s[6], s[5]-ri*s[1], s[0], s[5]+s[1], s[2]+s[6]};
    //I_{00,-1}^{00}(sigma_4)-\ri*I_{001}^{00}(sigma_4), I_{000}^{00}(sigma_5), I_{00,-1}^{00}(sigma_4)+I_{001}^{00}(sigma_4)
    dcomplex_t alphi2[3] = {s[7]-ri*s[3], s[4], s[7]+s[3]};
    M[0]=0.5*alphi1[2]-0.25*alphi1[2+2]; //M[0][0] = 0.5*I_{000}^{00}(sigma_1+sigma_3)-0.25*(I_{002}^{00}(sigma_1-sigma_3)+I_{00,-2}^{00}(sigma_1-sigma_3))
    M[3*1+1]=0.5*alphi1[2]+0.25*alphi1[2+2]; //M[1][1] = 0.5*I_{000}^{00}(sigma_1+sigma_3)+0.25*(I_{002}^{00}(sigma_1-sigma_3)+I_{00,-2}^{00}(sigma_1-sigma_3))
    M[3*2+2]=alphi2[1];  //M[2][2] = I_{000}^{00}(sigma_5)
    M[1]=0.25*ri*alphi1[2-2];  //M[0][1] = 0.25*(I_{002}^{00}(sigma_1-sigma_3)-I_{00,-2}^{00}(sigma_1-sigma_3))
    M[3]=M[1]; //M[1][0]
    M[2]=0.5*alphi1[2+1];  //M[0][2] = 0.5*(I_{00,-1}^{00}(sigma_2)+I_{001}^{00}(sigma_2))
    M[3*1+2]=0.5*alphi1[2-1];  //M[1][2] = 0.5*(I_{00,-1}^{00}(sigma_2)-\ri*I_{001}^{00}(sigma_2))
    M[3*2]=0.5*alphi2[1+1];  //M[2][0] = 0.5*(I_{00,-1}^{00}(sigma_4)+I_{001}^{00}(sigma_4))
    M[3*2+1]=0.5*alphi2[1-1];  //M[2][1] = 0.5*(I_{00,-1}^{00}(sigma_4)-\ri*I_{001}^{00}(sigma_4))
}

void GreensFunctionElectricReactionFieldLayeredMedia::eval(const double *sx, const double *tx, dcomplex_t *retval)
{   
    double scale_part = omega_[ell_prime_]*omega_[ell_];
    double z_slayer = reflect_parts_in_ell_prime_layer(ell_prime_, ell_, sign_, sx[2]);
    double z_tlayer = reflect_parts_in_ell_layer(ell_prime_, ell_, sign_, tx[2]);
    // std::cout<<"z_pos = "<<z_positive_<<std::endl;
    if(z_positive_==true){//zs>zt
        SommerfeldIntegralMatrix(0, 0, 0, 0, sx[0]-tx[0],sx[1]-tx[1], z_tlayer, z_slayer, 1.0, retval);
    }
    else{
        SommerfeldIntegralMatrix(0, 0, 0, 0, sx[0]-tx[0],sx[1]-tx[1], z_slayer, z_tlayer, 1.0, retval);
    }
    for (size_t i = 0; i < 8; i++)
    {
        retval[i] = retval[i]/scale_part;
    }
    
}

}
