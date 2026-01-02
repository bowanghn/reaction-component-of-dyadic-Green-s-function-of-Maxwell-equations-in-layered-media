#include "special_function_bessel.h"

#define epsilon 10E-16                             // 机器精度,期望误差
#define emax (double)std::nextafter(INFINITY, 1.0) // 输出：1.7976931e+308
#define emin (double)std::nextafter(0.0, 1.0)      // 输出：4.940656e-324

void compute_B_k(int k, double n, double z, double *rtval)
{
  rtval[0] = 1.0;
  double a = 4.0 * n * n;
  int j = 1;
  for (int i = 1; i < k + 1; i++)
  {
    rtval[i] = rtval[i - 1] / z * ((double)(a - 1.0 * j * j) / (8.0 * i));
    j = j + 2;
  }
}

unsigned long compute_k_0(double n, double z)
{
  int K = 1, j = 1;
  double a = 4.0 * n * n;
  do
  {
    K++;
    double g = (1.0 * j * j - a) / (8.0 * (K + 1)) / z;
    j = j + 2;
    if (std::abs(g) > 1)
    {
      break;
    }
  } while (K < 1000);
  return K;
}

std::complex<double> bessel_In(double nu, double z)
{
  if (z < 0)
  {
    double zm = -z;
    return std::complex<double>{cos(nu * M_PI), sin(nu * M_PI)} * bessel_In(nu, zm);
  }
  if (nu < 0)
  {
    double num = -nu;
    return bessel_In(num, z) + 2.0 / M_PI * std::sin(num * M_PI) * bessel_Kn(num, z);
  }

  std::complex<double> rtval = 0.0;
  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z
  double gammanu = std::lgamma(1.0 + nu);
  if (absz <= 2.0 * sqrt(nu + 1.0))
  { /// small z
    double z2d4 = z * z / 4.0;

    double I20 = nu * log(z / 2.0) - gammanu;
    if (I20 < log(emin))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << z << ",log(In_JJ)=" << I20 << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in I_{nu}(z) calculation.");
      std::cout << "Warning: Under flow occured in the calculation of I_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
      return std::complex<double>(0.0, 0.0);
    }
    int k = 0;                                   // truncation
    double A0 = 1.0;                             // A_0
    double A1 = z2d4 / ((k + 1) * (k + nu + 1)); // A_1
    /// calculate the bessel function using series
    double sumA = A0;
    double err = 2.0 * std::abs(A1);
    while (err > epsilon)
    {
      k++;
      sumA += A1;
      A0 = A1;
      A1 = A0 * z2d4 / ((k + 1.0) * (k + nu + 1.0)); // A_{k}
      err = 2.0 / k * std::abs(A1);
    }
    // std::cout<<">>> Calculation for In(z) with small z with trun="<<k<<std::endl;
    double fact = exp(nu * log(z / 2.0) - gammanu);
    rtval = fact * sumA;
  }
  else // if |z| is not small
  {
    if ((absz > (nu * nu) / 2.0) && (absz > -1.0 / 2.0 * log(epsilon) + 1.0)) // if |z| is large
    {
      double I2infty = z - 0.5 * log(2.0 * M_PI * z);
      if (I2infty > log(emax))
      {
        std::cout << "Warning for In: n=" << nu << ",z=" << z << ",log(In_JJ)=" << I2infty << ",log(emax)=" << log(emax) << std::endl;
        throw std::overflow_error("Overflow in I_{nu}(z) calculation.");
        std::cout << "Warning: Over flow occured in the calculation of I_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << "emax=" << std::abs(z + 0.5 * log(M_PI * 2.0 * z)) << "," << log(emax) << std::endl;
        return exp(I2infty);
      }
      int k_0 = compute_k_0(nu, z); // 截断
      double a = exp(z - 0.5 * log(2.0 * M_PI * z));
      std::complex<double> b = exp(std::complex<double>(0.0, M_PI * (nu + 0.5)) - z - 0.5 * log(2.0 * M_PI * z));
      dcomplex_t ab1 = b + a;
      dcomplex_t ab2 = b - a;
      double B_k[k_0 + 1];
      compute_B_k(k_0, nu, z, B_k);
      for (int k = 0; k < k_0; k = k + 2)
      {
        rtval += ab1 * B_k[k];
      }
      for (int k = 1; k < k_0; k = k + 2)
      {
        rtval += ab2 * B_k[k];
      }
    }
    else /// z in Intermediate Region
    {
      /// 确定截断
      double nu_gauss = floor(std::abs(nu)); //[nu]
      double nuf = nu - nu_gauss;
      double nu0 = nuf == 0 ? floor(absz) : std::max(floor(absz), nu_gauss);
      double L = std::max(floor(std::abs(z)), nu_gauss) + 1.0;
      double p0 = 0, p1 = 1.0; // p_{nu0},p_{nu0+1}
      for (int i = 1; i <= L - nu0; i++)
      {
        double pk = -2.0 * (nu0 + i) * z_ds * p1 + p0; // p_{i+1}
        p0 = p1;
        p1 = pk;
      }
      double pL = p0, pL1 = p1; // p_{L}=p_{nu0+1},p_{L+1}=p_{nu0+2}
      int k = L + 1;
      double T1 = sqrt(std::abs(pL * pL1) / epsilon);
      while (std::abs(p1) <= T1)
      {
        double pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      double N1 = k;
      double kN1 = -2.0 * (nu0 + N1) * z_ds + p0 / p1; // p_{N1+1}/p_{N1}
      double mp1dz = (k + 1.0) / std::abs(z);
      double beta = mp1dz + sqrt(mp1dz * mp1dz - 1.0);
      double rho = std::max(beta, std::abs(kN1)); // rho_{N1}
      double T2 = T1 * sqrt(rho / (rho * rho - 1.0));
      while (std::abs(p1) <= T2)
      {
        double pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      int N2 = k;
      /// 级数\sum_{k=0}^{\infty}\beta_k(\nu)I_{\nu+k}(z)=\dfrac{e^z}{\Gamma(1+\nu)}\left(\dfrac{z}{2}\right)^{\nu}的截断估计
      double pnu02 = -2.0 * (nu0 + 1.0) * z_ds;             // p_{nu0+2}
      double knu02 = -2.0 * (nu0 + 2) * z_ds + 1.0 / pnu02; // p_{nu0+3}/p_{nu0+2}
      double mp1dznu02 = (nu0 + 2 + 1.0) / std::abs(z);
      double betanu02 = mp1dznu02 + sqrt(mp1dz * mp1dz - 1.0);
      double rhonu02 = std::max(betanu02, std::abs(knu02)); // rho_{nu0+2}
      double c0 = 2.0 * rhonu02 * rhonu02 / (rhonu02 * rhonu02 - 1.0) / (rhonu02 - 1.0);
      k = 1, p0 = 0, p1 = 1.0;
      while (std::abs(c0 * (k + 2.0) * (k + 2.0) / std::abs(p1)) > epsilon)
      {
        double pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      int N20 = k;

      int k0;
      if (std::abs(nu) >= absz)
      { // nuf>0:nuo=[|nu|],nuf=0:nuo=[|z|]
        int i0 = -nu0;
        k0 = std::max(floor(absz) + N20, nu_gauss + N2) - i0;
      }
      else
      {
        k0 = N20 + nu0;
      }
      double uyn[k0 + 2]; // yn_{nu+i},i=k0+nu0-[|nu|]-u,u=0,1,2,...,k0+nu0-[|nu|] >>> yn_{nuf+nu0+m}=yn_{nu+nu0-[|nu|]+m},m=k0,k0-1,...,0
      uyn[k0 + 1] = 0.0, uyn[k0] = 1.0 / std::sqrt(1.0 * k0);
      for (int i = k0; i >= 2; i--)
      {
        uyn[i - 1] = exp(1.0 + (nuf + 1.0 * i - 1.0) * log(1.0 - 1.0 / (nuf + 1.0 * i))) * uyn[i] + exp(2.0 + 2.0 * log(z / (2.0 * (nuf + i + 1))) + (nuf + 1.0 * i - 1.0) * log((nuf + 1.0 * i - 1.0) / (nuf + 1.0 * i + 1.0))) * uyn[i + 1];
      }
      uyn[0] = 2.0 * (nuf + 1.0) * z_ds * exp((1 + nuf) - (1 + nuf) * log(2.0 * (1 + nuf) * z_ds)) * uyn[1] + exp((2 + nuf) - (2 + nuf) * log(2.0 * (2 + nuf) * z_ds)) * uyn[2]; // In[nuf]
      double sm = uyn[0];
      for (int i = 1; i <= k0; i++)
      {
        sm = sm + uyn[i] * 2.0 * (nuf + i) * exp(std::lgamma(i + 2 * nuf) - std::lgamma(i + 1) - std::lgamma(1 + 2 * nuf) + (i + nuf) - (i + nuf) * log(2.0 * (i + nuf) * z_ds));
      }
      double alpha = exp(nuf * log(z / 2.0) + z - std::lgamma(1 + nuf)) / sm;
      if (nu_gauss == 0)
      {
        rtval = uyn[0] * alpha;
      }
      else
      {
        rtval = uyn[int(nu_gauss)] * alpha * exp(nu - nu * log(2 * nu * z_ds));
      }
    }
  }
  return rtval;
}

std::complex<double> bessel_Kn(double nu, double z)
{
  if (z < 0)
  {
    std::complex<double> im = std::complex<double>{0.0, 1.0};
    double zm = -z;
    return exp(-im * nu * M_PI) * bessel_Kn(nu, zm) - im * M_PI * bessel_In(nu, zm);
  }
  if (nu < 0)
  {
    double num = -nu;
    return bessel_Kn(num, z);
  }

  std::complex<double> rtval = 0.0;
  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z

  double rnu = nu;
  if (std::abs(nu) == 0.5)
  {
    return exp(-z) * sqrt(M_PI * z_ds / 2.0); // exp(-z) * sqrt(M_PI / (z * 2.0))
  }
  else
  {
    if (nu > 0.5)
    {
      rnu = nu - floor(nu);
      rnu = rnu > 0.5 ? rnu - 1.0 : rnu; //|rnu|<0.5
    }
  }
  double rnu2 = rnu * rnu; // v^2
  double Krnuz = 0.0, Krnu1z = 0.0;
  if (rnu == 0.5)
  {
    Krnuz = exp(-z) * sqrt(M_PI * z_ds / 2.0);
    Krnu1z = exp(-z) * sqrt(M_PI * z_ds / 2.0) * (1.0 + z_ds);
  }
  else
  {
    if (absz > 2)
    {
      double K20 = -z - 0.5 * log((2.0 * z) / M_PI);
      if (K20 < log(emin))
      {
        std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K20 << ",log(emin)=" << log(emin) << std::endl;
        throw std::underflow_error("Underflow in K_{nu}(z) calculation.");
        std::cout << "Warning: Under flow occured in the calculation of K_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
        return std::complex<double>(0.0, 0.0);
      }
      /// 确定截断
      double an = (1.0 / 4.0 - rnu2) / 2.0; // an[1]
      double bn = z + 1.0;                  // bn[1]
      double p0 = 0.0;
      double p1 = 1.0;
      int M = 1; // 截断
      double c = cos(M_PI * rnu) / (M_PI * absz);
      double Em = c / (std::abs(p1) * M);
      while (Em > epsilon)
      { // forward recurrence
        M++;
        double p2 = bn * p1 - an * p0; // pn[M]
        p0 = p1;
        p1 = p2;
        an = ((M - 0.5) * (M - 0.5) - rnu2) / (M * (M + 1)); // an[M]
        bn = 2.0 * (z + double(M)) / (M + 1.0);              // bn[M]
        Em = c / (std::abs(p1) * M);
      }
      /// 初值K_v,K_{v+1},|v|<1/2
      double k1 = 0.0;     // kn[M+1]          // backward recurrence
      double k0 = epsilon; // kn[M]=1.0e-16
      double sm = k0;
      for (int i = M - 1; i >= 0; i--)
      {
        an = ((i + 0.5) * (i + 0.5) - rnu2) / ((i + 1.0) * (i + 2.0)); // an[i+1]
        bn = 2.0 * (z + double(i + 1)) / (i + 2.0);                    // bn[i+1]
        double tmp = (bn * k0 - k1) / an;                              // kn[i]
        k1 = k0;
        k0 = tmp;
        sm += tmp;
      }
      Krnuz = exp(-z - 0.5 * log(2.0 * z / M_PI)) * k0 / sm; // Kv(rnu)=\sqrt{\pi}(2z)^{rnu}e^{-z}kn[0], kn[0]=(2z)^{-rnu-0.5}/sm //exp(-z)*sqrt(pi/(z*2.0))
      Krnu1z = Krnuz * (z + rnu + 0.5 - k1 / k0) * z_ds;     // /z
    }
    else
    {
      double pgs = (nu == 0.0) ? log(-log(z)) : -nu * log(z / 2.0) + std::lgamma(nu) - log(2.0);
      if (pgs > log(emax))
      {
        std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << pgs << ",log(emax)=" << log(emax) << std::endl;
        throw std::overflow_error("Overflow in K_{nu}(z) calculation.");
        std::cout << "Warning: Over flow occured in the calculation of K_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<"pgs="<<pgs<<","<<exp(pgs)<<",log(max)="<<log(emax)<<",z/2="<<z/2.0<<",log(2/z)="<<-log(z/2.0)
        return exp(pgs);
      }
      /// 确定截断
      int k = 0.0;       // 截断
      double absA = 0.5; // 2.0/(3.0*sqrt(3.0))
      double abszd4 = absz * absz / 4.0;
      while (absA > epsilon)
      {
        absA = abszd4 * absA / (1.0 * k + 1.0) / (1.0 * k - rnu + 1.0);
        k++;
      }
      /// 初值K_v,K_{v+1},|v|<1/2
      double eulergamma = 0.577215664901532861;
      double log2dz = -log(z / 2.0);
      double expunz = exp(rnu * log2dz);     //(2/z)^{v}
      double expunz_ds = exp(-rnu * log2dz); //(2/z)^{v}
      double coshunz = 0.5 * (expunz + expunz_ds);
      double sinhunzdnu = std::abs(rnu * log2dz) <= sqrt(epsilon) ? log2dz : 0.5 * (expunz - expunz_ds) / rnu; // sinh(v*log(2/z))/v
      double snupi = std::abs(rnu) <= sqrt(epsilon) ? 1.0 : sin(rnu * M_PI) / (rnu * M_PI);

      double gammalnrnu1 = std::lgamma(1.0 - rnu);
      double gammalnrnu2 = std::lgamma(1.0 + rnu);
      double gammas0 = 0.5 * (exp(-gammalnrnu1) + exp(-gammalnrnu2)); // exp(gammaln(1.0+rnu))/snupi
      double gammac0 = std::abs(rnu) <= sqrt(epsilon) ? -eulergamma : 0.5 / rnu * (exp(gammalnrnu2) - exp(gammalnrnu1)) * snupi;
      double fk = (coshunz * gammac0 + sinhunzdnu * gammas0) / snupi; // f_0
      double pk = exp(gammalnrnu2 + rnu * log2dz) / 2.0;              // p_0
      double qk = exp(gammalnrnu1 - rnu * log2dz) / 2.0;              // q_0
      double wk = 1.0;
      Krnuz = fk, Krnu1z = 2.0 * pk * z_ds; // /z
      double z2 = z * z;
      for (int i = 1; i <= k; i++)
      {
        fk = (1.0 * i * fk + pk + qk) / (1.0 * i * i - rnu2); // f_i=(i*f_{i-1}+p_{i-1}+q_{i-1})
        pk = pk / (1.0 * i - rnu);                            // p_i=p_{i-1}/(i-v)
        qk = qk / (1.0 * i + rnu);                            // q_i=q_{i-1}/(i+v)
        wk = wk * z2 / (4.0 * i);                             // (z/2)^{2i}/(i!)
        Krnuz += wk * fk;
        Krnu1z += wk * (pk - 1.0 * i * fk) * 2.0 * z_ds; // /z
      }
    }
  }
  /// 递推K_{v+n},|v|<1/2,n>=2
  rtval = nu > 0.5 ? Krnu1z : Krnuz;
  for (int i = 1; i < floor(nu); i++)
  {
    rtval = 2.0 * (rnu + i) * z_ds * Krnu1z + Krnuz; // /z
    Krnuz = Krnu1z;
    Krnu1z = real(rtval);
  }
  return rtval;
}

std::complex<double> cbessel_Inix(double nu, double z)
{
  if (z < 0)
  {
    return std::conj(cbessel_Inix(nu, -z));
  }
  if (nu < 0)
  {
    double num = -nu;
    return cbessel_Inix(num, z) + 2.0 / M_PI * std::sin(num * M_PI) * cbessel_Knix(num, z);
  }

  std::complex<double> rtval = 0.0;
  double absz = std::abs(z);
  dcomplex_t z_ds = dcomplex_t{0.0, -1.0 / z}; // 1/(iz)
  double gammanu = std::lgamma(1.0 + nu);
  if (absz <= 2.0 * sqrt(nu + 1.0))
  {                             /// small z
    double z2d4 = -z * z / 4.0; //(iz)^2/4
    double I20 = nu * log(z / 2.0) - gammanu;
    if (I20 < log(emin))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << dcomplex_t{0.0, z} << ",log(In_JJ)=" << I20 << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in I_{nu}(iz) calculation.");
      std::cout << "Warning: Under flow occured in the calculation of I_{nu}(iz) for small z or large nu with (nu,z)=" << nu << "," << dcomplex_t{0.0, z} << "." << std::endl;
      return std::complex<double>(0.0, 0.0);
    }
    int k = 0;                                   // truncation
    double A0 = 1.0;                             // A_0
    double A1 = z2d4 / ((k + 1) * (k + nu + 1)); // A_1
    /// calculate the bessel function using series
    double sumA = A0;
    double err = 2.0 * std::abs(A1);
    while (err > epsilon)
    {
      k++;
      sumA += A1;
      A0 = A1;
      A1 = A0 * z2d4 / ((k + 1.0) * (k + nu + 1.0)); // A_{k}
      err = 2.0 / k * std::abs(A1);
    }
    dcomplex_t fact = exp(nu * log(z / 2.0) - gammanu + dcomplex_t{0.0, nu * M_PI / 2.0});
    rtval = fact * sumA;
  }
  else // if |z| is not small
  {
    if ((absz > (nu * nu) / 2.0) && (absz > -1.0 / 2.0 * log(epsilon) + 1.0)) // if |z| is large
    {
      double I2infty = -0.5 * log(2.0 * M_PI * z);
      if (I2infty < log(emin))
      {
        std::cout << "Warning for In: n=" << nu << ",z=" << dcomplex_t{0.0, z} << ",log(In_JJ)=" << I2infty << ",log(emin)=" << log(emin) << std::endl;
        throw std::underflow_error("Underflow in I_{nu}(iz) calculation.");
        std::cout << "Warning: Under flow occured in the calculation of I_{nu}(iz) for large z and real(z)=0 with (nu,z)=" << nu << "," << dcomplex_t{0.0, z} << "." << std::endl;
        return std::complex<double>(0.0, 0.0);
      }
      int k_0 = compute_k_0(nu, z); // 截断
      // double sqrt_term_ds = exp(-0.5 * log(2.0 * M_PI * z)); // TODO can be improve
      dcomplex_t a = exp(z - 0.5 * log(2.0 * M_PI * z) - 0.5 * dcomplex_t{0.0, M_PI / 2.0});
      std::complex<double> b = exp(std::complex<double>(0.0, M_PI * (nu + 0.5)) - z - 0.5 * log(2.0 * M_PI * z) - 0.5 * dcomplex_t{0.0, M_PI / 2.0});
      dcomplex_t ab1 = b + a;
      dcomplex_t ab2 = b - a;
      double B_k[k_0 + 1];
      compute_B_k(k_0, nu, z, B_k); // TODO: can be improve
      for (int k = 0; k < k_0; k = k + 2)
      {
        double powik = (k / 2) % 2 ? -1 : 1;
        rtval += ab1 * B_k[k] * powik;
      }
      for (int k = 1; k < k_0; k = k + 2)
      {
        double powik = ((k - 1) / 2) % 2 ? -1 : 1;
        rtval += dcomplex_t{0.0, -powik} * ab2 * B_k[k];
      }
    }
    else /// z in Intermediate Region
    {
      /// 确定截断
      double nu_gauss = floor(std::abs(nu)); //[nu]
      double nuf = nu - nu_gauss;
      double nu0 = nuf == 0 ? floor(absz) : std::max(floor(absz), nu_gauss);
      double L = std::max(floor(std::abs(z)), nu_gauss) + 1.0;
      dcomplex_t p0 = 0, p1 = 1.0; // p_{nu0},p_{nu0+1}
      for (int i = 1; i <= L - nu0; i++)
      {
        dcomplex_t pk = -2.0 * (nu0 + i) * z_ds * p1 + p0; // p_{i+1}
        p0 = p1;
        p1 = pk;
      }
      dcomplex_t pL = p0, pL1 = p1; // p_{L}=p_{nu0+1},p_{L+1}=p_{nu0+2}
      int k = L + 1;
      double T1 = sqrt(std::abs(pL * pL1) / epsilon);
      while (std::abs(p1) <= T1)
      {
        dcomplex_t pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      double N1 = k;
      dcomplex_t kN1 = -2.0 * (nu0 + N1) * z_ds + p0 / p1; // p_{N1+1}/p_{N1}
      double mp1dz = (k + 1.0) / std::abs(z);
      double beta = mp1dz + sqrt(mp1dz * mp1dz - 1.0);
      double rho = std::max(beta, std::abs(kN1)); // rho_{N1}
      double T2 = T1 * sqrt(rho / (rho * rho - 1.0));
      while (std::abs(p1) <= T2)
      {
        dcomplex_t pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      int N2 = k;
      /// 级数\sum_{k=0}^{\infty}\beta_k(\nu)I_{\nu+k}(z)=\dfrac{e^z}{\Gamma(1+\nu)}\left(\dfrac{z}{2}\right)^{\nu}的截断估计
      dcomplex_t pnu02 = -2.0 * (nu0 + 1.0) * z_ds;             // p_{nu0+2}
      dcomplex_t knu02 = -2.0 * (nu0 + 2) * z_ds + 1.0 / pnu02; // p_{nu0+3}/p_{nu0+2}
      double mp1dznu02 = (nu0 + 2 + 1.0) / std::abs(z);
      double betanu02 = mp1dznu02 + sqrt(mp1dz * mp1dz - 1.0);
      double rhonu02 = std::max(betanu02, std::abs(knu02)); // rho_{nu0+2}
      double c0 = 2.0 * rhonu02 * rhonu02 / (rhonu02 * rhonu02 - 1.0) / (rhonu02 - 1.0);
      k = 1, p0 = 0, p1 = 1.0;
      while (std::abs(c0 * (k + 2.0) * (k + 2.0) / std::abs(p1)) > epsilon)
      {
        dcomplex_t pk = -2.0 * (nu0 + k) * z_ds * p1 + p0; // p_{k+1}
        p0 = p1;
        p1 = pk;
        k++;
      }
      int N20 = k;

      int k0;
      if (std::abs(nu) >= absz)
      { // nuf>0:nuo=[|nu|],nuf=0:nuo=[|z|]
        int i0 = -nu0;
        k0 = std::max(floor(absz) + N20, nu_gauss + N2) - i0;
      }
      else
      {
        k0 = N20 + nu0;
      }
      dcomplex_t uyn[k0 + 2]; // yn_{nu+i},i=k0+nu0-[|nu|]-u,u=0,1,2,...,k0+nu0-[|nu|] >>> yn_{nuf+nu0+m}=yn_{nu+nu0-[|nu|]+m},m=k0,k0-1,...,0
      uyn[k0 + 1] = 0.0, uyn[k0] = 1.0 / std::sqrt(1.0 * k0);
      for (int i = k0; i >= 2; i--)
      {
        uyn[i - 1] = exp(1.0 + (nuf + 1.0 * i - 1.0) * log(1.0 - 1.0 / (nuf + 1.0 * i))) * uyn[i] - exp(2.0 + 2.0 * log(z / (2.0 * (nuf + i + 1))) + (nuf + 1.0 * i - 1.0) * log((nuf + 1.0 * i - 1.0) / (nuf + 1.0 * i + 1.0))) * uyn[i + 1];
      }
      uyn[0] = 2.0 * (nuf + 1.0) * z_ds * exp((1 + nuf) - (1 + nuf) * log(2.0 * (1 + nuf) * z_ds)) * uyn[1] + exp((2 + nuf) - (2 + nuf) * log(2.0 * (2 + nuf) * z_ds)) * uyn[2]; // In[nuf]
      dcomplex_t sm = uyn[0];
      for (int i = 1; i <= k0; i++)
      {
        sm = sm + uyn[i] * 2.0 * (nuf + i) * exp(std::lgamma(i + 2 * nuf) - std::lgamma(i + 1) - std::lgamma(1 + 2 * nuf) + (i + nuf) - (i + nuf) * log(2.0 * (i + nuf) * z_ds));
      }
      dcomplex_t alpha = exp(nuf * log(z / 2.0) + dcomplex_t{0.0, z + nuf * M_PI / 2.0} - std::lgamma(1 + nuf)) / sm;
      if (nu_gauss == 0)
      {
        rtval = uyn[0] * alpha;
      }
      else
      {
        rtval = uyn[int(nu_gauss)] * alpha * exp(nu - nu * log(2 * nu * z_ds));
      }
    }
  }
  return rtval;
}

std::complex<double> bessel_Jn(double nu, double z)
{
  double J20 = nu * log(z / 2.0) - std::lgamma(1.0 + nu);
  if (J20 < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of J_{nu}(z) for small z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in J_{nu}(z) calculation.");
    return std::complex<double>(0.0, 0.0);
  }
  double J2infty = -0.5 * log((M_PI * z) / 2.0) + log(cos(z - (nu / 2.0 + 0.25) * M_PI));
  if (J2infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of J_{nu}(z) for large z and Im(z)=0 with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in J_{nu}(z) calculation.");
    return std::complex<double>(0.0, 0.0);
  }
  if (nu < 0)
  {
    double num = -nu;
    double nume = num - floor(num);
    if (nume * M_PI < epsilon)
    {
      return std::cos(num * M_PI) * bessel_Jn(num, z);
    }
    return std::cos(num * M_PI) * bessel_Jn(num, z) - std::sin(num * M_PI) * bessel_Yn(num, z);
  }
  if (z >= 0)
  {
    return exp(std::complex<double>(0.0, M_PI * nu / 2.0)) * cbessel_Inix(nu, -z);
  }
  else
  {
    return exp(std::complex<double>(0.0, M_PI * nu)) * bessel_Jn(nu, -z);
  }
}

std::complex<double> cbessel_Knix(double nu, double z)
{
  if (z < 0)
  {
    return std::conj(cbessel_Knix(nu, -z));
  }
  if (nu < 0)
  {
    double num = -nu;
    return cbessel_Knix(num, z);
  }

  std::complex<double> rtval = 0.0;
  double absz = std::abs(z);
  dcomplex_t z_ds = dcomplex_t{0.0, -1.0 / z}; // 1/z

  double rnu = nu;
  if (std::abs(nu) == 0.5)
  {
    return exp(dcomplex_t{0.0, -z}) * sqrt(M_PI * z_ds / 2.0); // exp(-z) * sqrt(M_PI / (z * 2.0))
  }
  else
  {
    if (nu > 0.5)
    {
      rnu = nu - floor(nu);
      rnu = rnu > 0.5 ? rnu - 1.0 : rnu; //|rnu|<0.5
    }
  }
  double rnu2 = rnu * rnu; // v^2
  dcomplex_t Krnuz = 0.0, Krnu1z = 0.0;
  if (rnu == 0.5)
  {
    Krnuz = exp(dcomplex_t{0.0, -z}) * sqrt(M_PI * z_ds / 2.0);
    Krnu1z = exp(dcomplex_t{0.0, -z}) * sqrt(M_PI * z_ds / 2.0) * (1.0 + z_ds);
  }
  else
  {
    if (absz > 2)
    {
      double K20 = -0.5 * log((2.0 * z) / M_PI);
      if (K20 < log(emin))
      {
        std::cout << "Warning for Kn: n=" << nu << ",z=" << dcomplex_t{0.0, z} << ",log(Kn_JJ)=" << K20 << ",log(emin)=" << log(emin) << std::endl;
        throw std::underflow_error("Underflow in K_{nu}(iz) calculation.");
        std::cout << "Warning: Under flow occured in the calculation of K_{nu}(iz) for large z with (nu,z)=" << nu << "," << dcomplex_t{0.0, z} << "." << std::endl;
        return std::complex<double>(0.0, 0.0);
      }
      /// 确定截断
      double an = (1.0 / 4.0 - rnu2) / 2.0;               // an[1]
      std::complex<double> bn = dcomplex_t{0.0, z} + 1.0; // bn[1]
      std::complex<double> p0 = 0.0;
      std::complex<double> p1 = 1.0;
      int M = 1; // 截断
      double c = cos(M_PI * rnu) / (M_PI * absz);
      double Em = c / (std::abs(p1) * M);
      while (Em > epsilon)
      { // forward recurrence
        M++;
        std::complex<double> p2 = bn * p1 - an * p0; // pn[M]
        p0 = p1;
        p1 = p2;
        an = ((M - 0.5) * (M - 0.5) - rnu2) / (M * (M + 1)); // an[M]
        bn = 2.0 * (z + double(M)) / (M + 1.0);              // bn[M]
        Em = c / (std::abs(p1) * M);
      }
      /// 初值K_v,K_{v+1},|v|<1/2
      std::complex<double> k1 = 0.0;     // kn[M+1]          // backward recurrence
      std::complex<double> k0 = epsilon; // kn[M]=1.0e-16
      std::complex<double> sm = k0;
      for (int i = M - 1; i >= 0; i--)
      {
        an = ((i + 0.5) * (i + 0.5) - rnu2) / ((i + 1.0) * (i + 2.0)); // an[i+1]
        bn = 2.0 * (dcomplex_t{0.0, z} + double(i + 1)) / (i + 2.0);   // bn[i+1]
        std::complex<double> tmp = (bn * k0 - k1) / an;                // kn[i]
        k1 = k0;
        k0 = tmp;
        sm += tmp;
      }
      Krnuz = exp(dcomplex_t{0.0, -z} - 0.5 * log(2.0 * z / M_PI) - 0.5 * dcomplex_t{0.0, M_PI / 2.0}) * k0 / sm; // Kv(rnu)=\sqrt{\pi}(2z)^{rnu}e^{-z}kn[0], kn[0]=(2z)^{-rnu-0.5}/sm //exp(-z)*sqrt(pi/(z*2.0))
      Krnu1z = Krnuz * (dcomplex_t{0.0, z} + rnu + 0.5 - k1 / k0) * z_ds;                                         // /z
    }
    else
    {
      std::complex<double> pgs = (nu == 0.0) ? log(-log(z) - dcomplex_t{0.0, M_PI / 2.0}) : -nu * log(z / 2.0) + dcomplex_t{0.0, -nu * M_PI / 2.0} + std::lgamma(nu) - log(2.0);
      if (real(pgs) > log(emax))
      {
        std::cout << "Warning for Kn: n=" << nu << ",z=" << dcomplex_t{0.0, z} << ",log(Kn_JJ)=" << pgs << ",log(emax)=" << log(emax) << std::endl;
        throw std::overflow_error("Overflow in K_{nu}(iz) calculation.");
        std::cout << "Warning: Over flow occured in the calculation of K_{nu}(iz) for small z or large nu with (nu,z)=" << nu << "," << dcomplex_t{0.0, z} << "." << std::endl; //<<"pgs="<<pgs<<","<<exp(pgs)<<",log(max)="<<log(emax)<<",z/2="<<z/2.0<<",log(2/z)="<<-log(z/2.0)
        return exp(pgs);
      }
      /// 确定截断
      int k = 0.0;       // 截断
      double absA = 0.5; // 2.0/(3.0*sqrt(3.0))
      double abszd4 = absz * absz / 4.0;
      while (absA > epsilon)
      {
        absA = abszd4 * absA / (1.0 * k + 1.0) / (1.0 * k - rnu + 1.0);
        k++;
      }
      /// 初值K_v,K_{v+1},|v|<1/2
      double eulergamma = 0.577215664901532861;
      dcomplex_t log2dz = -log(z / 2.0) - dcomplex_t{0.0, M_PI / 2.0};
      std::complex<double> expunz = exp(rnu * log2dz);     //(2/z)^{v}
      std::complex<double> expunz_ds = exp(-rnu * log2dz); //(2/z)^{-v}
      std::complex<double> coshunz = 0.5 * (expunz + expunz_ds);
      std::complex<double> sinhunzdnu = std::abs(rnu * log2dz) <= sqrt(epsilon) ? log2dz : 0.5 * (expunz - expunz_ds) / rnu; // sinh(v*log(2/z))/v
      double snupi = std::abs(rnu) <= sqrt(epsilon) ? 1.0 : sin(rnu * M_PI) / (rnu * M_PI);

      double gammalnrnu1 = std::lgamma(1.0 - rnu);
      double gammalnrnu2 = std::lgamma(1.0 + rnu);
      double gammas0 = 0.5 * (exp(-gammalnrnu1) + exp(-gammalnrnu2)); // exp(gammaln(1.0+rnu))/snupi
      double gammac0 = std::abs(rnu) <= sqrt(epsilon) ? -eulergamma : 0.5 / rnu * (exp(gammalnrnu2) - exp(gammalnrnu1)) * snupi;
      std::complex<double> fk = (coshunz * gammac0 + sinhunzdnu * gammas0) / snupi; // f_0
      std::complex<double> pk = exp(gammalnrnu2 + rnu * log2dz) / 2.0;              // p_0
      std::complex<double> qk = exp(gammalnrnu1 - rnu * log2dz) / 2.0;              // q_0
      std::complex<double> wk = 1.0;
      Krnuz = fk, Krnu1z = 2.0 * pk * z_ds; // /z
      std::complex<double> z2 = -z * z;
      for (int i = 1; i <= k; i++)
      {
        fk = (1.0 * i * fk + pk + qk) / (1.0 * i * i - rnu2); // f_i=(i*f_{i-1}+p_{i-1}+q_{i-1})
        pk = pk / (1.0 * i - rnu);                            // p_i=p_{i-1}/(i-v)
        qk = qk / (1.0 * i + rnu);                            // q_i=q_{i-1}/(i+v)
        wk = wk * z2 / (4.0 * i);                             // (z/2)^{2i}/(i!)
        Krnuz += wk * fk;
        Krnu1z += wk * (pk - 1.0 * i * fk) * 2.0 * z_ds; // /z
      }
    }
  }
  /// 递推K_{v+n},|v|<1/2,n>=2
  rtval = nu > 0.5 ? Krnu1z : Krnuz;
  for (int i = 1; i < floor(nu); i++)
  {
    rtval = 2.0 * (rnu + i) * z_ds * Krnu1z + Krnuz; // /z
    Krnuz = Krnu1z;
    Krnu1z = rtval;
  }
  return rtval;
}

std::complex<double> bessel_Yn(double nu, double z)
{
  double Y20 = nu > 0.0 ? -nu * log(z / 2.0) + std::lgamma(nu) - log(M_PI) : log(2.0 * log(z) / M_PI);
  if (Y20 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of Y_{nu}(z) for small z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::overflow_error("Overflow in Y_{nu}(z) calculation.");
    Y20 = nu > 0.0 ? -exp(Y20) : exp(Y20);
    return Y20;
  }
  double Y2infty = -0.5 * log((M_PI * z) / 2.0) + log(sin(z - (nu / 2.0 + 0.25) * M_PI));
  if (Y2infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of Y_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in Y_{nu}(z) calculation.");
    return std::complex<double>(0.0, 0.0);
  }
  if (nu < 0)
  {
    double num = -nu;
    double nume = num - 0.5 - floor(num - 0.5);
    if (nume * M_PI < epsilon)
    {
      return std::sin(num * M_PI) * bessel_Jn(num, z);
    }
    return std::cos(num * M_PI) * bessel_Yn(num, z) + std::sin(num * M_PI) * bessel_Jn(num, z);
  }
  return exp(dcomplex_t{0.0, M_PI * (nu + 1.0) / 2.0}) * cbessel_Inix(nu, -z) - (2 / M_PI) * exp(dcomplex_t{0.0, -M_PI * nu / 2.0}) * cbessel_Knix(nu, -z);
}

std::complex<double> bessel_Hn1(double nu, double z)
{
  double H120 = nu > 0.0 ? -nu * log(z / 2.0) + std::lgamma(nu) - log(M_PI) : log(2.0 * log(z) / M_PI); //
  double ExpH120 = exp(H120);
  if (H120 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of H^{(1)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::overflow_error("Overflow in H^{(1)}_{nu}(z) calculation.");
    dcomplex_t tem = nu > 0.0 ? std::complex<double>(0.0, -ExpH120) : ExpH120;
    return tem;
  }
  double z_tmp = z - (nu / 2.0 + 0.25) * M_PI;
  double H12infty = -0.5 * log((M_PI * z) / 2.0);
  if (H12infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of H^{(1)}_{nu}(z) for the large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in H^{(1)}_{nu}(z) calculation.");
    return exp(H12infty + std::complex<double>(0.0, z_tmp));
  }
  if (nu < 0)
  {
    double num = -nu;
    return exp(dcomplex_t{0.0, num * M_PI}) * bessel_Hn1(num, z);
  }
  return exp(dcomplex_t{0.0, -M_PI * (nu + 1.0) / 2.0}) * cbessel_Knix(nu, -z) * 2.0 / M_PI;
}

std::complex<double> bessel_Hn2(double nu, double z)
{
  double H220 = nu > 0.0 ? -nu * log(z / 2.0) + std::lgamma(nu) - log(M_PI) : log(2.0 * log(z) / M_PI);
  if (H220 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of H^{(2)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::overflow_error("Overflow in H^{(2)}_{nu}(z) calculation.");
    double ExpH220 = exp(H220);
    dcomplex_t tem = nu > 0.0 ? std::complex<double>(0.0, ExpH220) : -ExpH220;
    return tem;
  }
  double z_tmp = z - (nu / 2.0 + 0.25) * M_PI;
  double H22infty = -0.5 * log((M_PI * z) / 2.0);
  if (H22infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of H^{(2)}_{nu}(z) for the large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in H^{(2)}_{nu}(z) calculation.");
    return exp(H22infty - std::complex<double>(0.0, z_tmp));
  }
  if (nu < 0)
  {
    double num = -nu;
    return exp(dcomplex_t{0.0, -num * M_PI}) * bessel_Hn2(num, z);
  }
  if (z < 0)
  {
    return exp(dcomplex_t{0.0, M_PI * nu}) * bessel_Hn1(nu, -z) + 2.0 * cos(1.0 * nu * M_PI) * bessel_Hn2(nu, -z);
  }
  else
  {
    return exp(dcomplex_t{0.0, M_PI * (nu + 1.0) / 2.0}) * cbessel_Knix(nu, z) * (2.0 / M_PI);
  }
}

double bessel_jn(int nu, double z)
{
  double j20 = (1.0 * nu) * log(z / 2.0) - (std::lgamma(3.0 + 2.0 * nu) - std::lgamma(2.0 + nu) - (1.0 + nu) * log(2));
  if (j20 < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of j_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in j_{nu}(z) calculation.");
    return 0.0;
  }
  double j2infty = -log(z) + log(sin(z - nu * M_PI / 2.0));
  if (j2infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of j_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in j_{nu}(z) calculation.");
    return 0.0;
  }

  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    if (nu >= 0)
    {
      return sqrt(M_PI / 2.0 * z_ds) * real(bessel_Jn(nu + 0.5, z)); // sqrt(M_PI / (2.0 * z))
    }
    else
    {
      double pown1 = nu % 2 ? -1.0 : 1.0;
      return pown1 * sqrt(M_PI / 2.0 * z_ds) * real(bessel_Yn(-nu - 0.5, z)); // sqrt(M_PI / (2.0 * z))
    }
  }
  else
  {
    double pown1 = nu % 2 ? -1.0 : 1.0;
    //    return pown1 * sp_bessel_jn(nu, -z);
    return pown1 * bessel_jn(nu, -z);
  }
}

double bessel_yn(int nu, double z)
{
  double y20 = -(1.0 + nu) * log(z) + std::lgamma(1.0 + 2.0 * nu) - std::lgamma(1.0 + nu) - nu * log(2);
  if (y20 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of y_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(y20)<<","<<log(emax)
    throw std::overflow_error("Overflow in y_{nu}(z) calculation.");
    return exp(y20);
  }
  double y2infty = -log(z) + log(cos(z - nu * M_PI / 2.0));
  if (y2infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of y_{nu}(z) for large z and Im(z)=0 with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in y_{nu}(z) calculation.");
    return 0.0;
  }

  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    if (nu >= 0)
    {
      return sqrt(M_PI / 2.0 * z_ds) * real(bessel_Yn(nu + 0.5, z));
    }
    else
    {
      double pownp1 = (nu + 1) % 2 ? -1.0 : 1.0;
      return pownp1 * sqrt(M_PI / 2.0 * z_ds) * real(bessel_Jn(-nu - 0.5, z)); // sqrt(M_PI / (2.0 * z))
    }
  }
  else
  {
    double pownp1 = (nu + 1) % 2 ? -1.0 : 1.0;
    //    return pownp1 * sp_bessel_yn(nu, -z);
    return pownp1 * bessel_yn(nu, -z);
  }
}

std::complex<double> bessel_hn1(int nu, double z)
{
  double h120 = -(1.0 + nu) * log(z) + std::lgamma(1.0 + 2.0 * nu) - std::lgamma(1.0 + nu) - nu * log(2); //
  if (h120 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of h^{(1)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(h120)<<","<<log(emax)
    throw std::overflow_error("Overflow in h^{(1)}_{nu}(z) calculation.");
    return exp(dcomplex_t{0.0, -M_PI / 2.0} + h120);
  }
  double h12infty = -log(z);
  if (h12infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of h^{(1)}_{nu}(z) for the large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in h^{(1)}_{nu}(z) calculation.");
    return exp((1.0 + nu) * dcomplex_t{0.0, -M_PI / 2.0} + h12infty + dcomplex_t{0.0, z});
  }

  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    if (nu >= 0)
    {
      return sqrt(M_PI / 2.0 * z_ds) * bessel_Hn1(nu + 0.5, z);
    }
    else
    {
      double pownp1 = (nu + 1) % 2 ? -1.0 : 1.0;
      return dcomplex_t{0.0, pownp1} * sqrt(M_PI / 2.0 * z_ds) * bessel_Hn1(-nu - 0.5, z); // sqrt(M_PI / (2.0 * z))
    }
  }
  else
  {
    double pown1 = nu % 2 ? -1.0 : 1.0;
    //    return pown1 * sp_bessel_hn2(nu, -z);
    return pown1 * bessel_hn2(nu, -z);
  }
}

std::complex<double> bessel_hn2(int nu, double z)
{
  double h220 = -(1.0 + nu) * log(z) + std::lgamma(1.0 + 2.0 * nu) - std::lgamma(1.0 + nu) - nu * log(2); //
  if (h220 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of h^{(2)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(h220)<<","<<log(emax)
    throw std::overflow_error("Overflow in h^{(2)}_{nu}(z) calculation.");
    return exp(dcomplex_t{0.0, M_PI / 2.0} + h220);
  }
  double h22infty = -log(z);
  if (h22infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of h^{(2)}_{nu}(z) for the large z with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in h^{(2)}_{nu}(z) calculation.");
    return exp((1.0 + nu) * dcomplex_t{0.0, M_PI / 2.0} + h22infty + dcomplex_t{0.0, -z});
  }

  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    if (nu >= 0)
    {
      return sqrt(M_PI / 2.0 * z_ds) * bessel_Hn2(nu + 0.5, z);
    }
    else
    {
      double pown1 = nu % 2 ? -1.0 : 1.0;
      return dcomplex_t{0.0, pown1} * sqrt(M_PI / 2.0 * z_ds) * bessel_Hn2(-nu - 0.5, z); // sqrt(M_PI / (2.0 * z))
    }
  }
  else
  {
    double pown1 = nu % 2 ? -1.0 : 1.0;
    //    return pown1 * sp_bessel_hn1(nu, -z);
    return pown1 * bessel_hn1(nu, -z);
  }
}

double bessel_in1(int nu, double z)
{
  double i120 = (1.0 * nu) * log(z / 2.0) - (std::lgamma(3.0 + 2.0 * nu) - std::lgamma(2.0 + nu) - (1.0 + nu) * log(2));
  if (i120 < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of i^{(1)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in i^{(1)}_{nu}(z) calculation.");
    return 0.0;
  }
  double i12infty1 = -log(z) + z; //|ph(z)|<pi/2
  if (i12infty1 > log(emax) && z > 0)
  {
    std::cout << "Warning: Over flow occured in the calculation of i^{(1)}_{nu}(z) for large z and z>0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(i12infty1)<<","<<log(emax)
    throw std::overflow_error("Overflow in i^{(1)}_{nu}(z) calculation.");
    return exp(i12infty1) / 2.0;
  }
  double i12infty2 = -log(z) - z; //|ph(z)|>pi/2
  if (i12infty2 > log(emax) && z < 0)
  {
    std::cout << "Warning: Over flow occured in the calculation of i^{(1)}_{nu}(z) for large z and z<0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(i12infty2)<<","<<log(emax)
    throw std::overflow_error("Overflow in i^{(1)}_{nu}(z) calculation.");
    double pown1 = nu % 2 ? -1.0 : 1.0;
    return -pown1 * exp(i12infty2) / 2.0;
  }

  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    return sqrt(M_PI / 2.0 * z_ds) * real(bessel_In(nu + 0.5, z));
  }
  else
  {
    double pown1 = nu % 2 ? -1.0 : 1.0;
    //    return pown1 * sp_bessel_in1(nu, -z);
    return pown1 * bessel_in1(nu, -z);
  }
}

double bessel_in2(int nu, double z)
{
  double i220 = -(1.0 + nu) * log(z) + std::lgamma(1.0 + 2.0 * nu) - std::lgamma(1.0 + nu) - nu * log(2);
  if (i220 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of i^{(2)}_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(i220)<<","<<log(emax)
    throw std::overflow_error("Overflow in i^{(2)}_{nu}(z) calculation.");
    double pown1 = nu % 2 ? -1.0 : 1.0;
    return pown1 * exp(i220);
  }
  double i22infty1 = -log(z) + z; //|ph(z)|<pi/2
  if (i22infty1 > log(emax) && z > 0)
  {
    std::cout << "Warning: Over flow occured in the calculation of i^{(2)}_{nu}(z) for large z and z>0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(i22infty1)<<","<<log(emax)
    throw std::overflow_error("Overflow in i^{(2)}_{nu}(z) calculation.");
    return exp(i22infty1) / 2.0;
  }
  double i22infty2 = -log(z) - z; //|ph(z)|>pi/2
  if (i22infty2 > log(emax) && z < 0)
  {
    std::cout << "Warning: Over flow occured in the calculation of i^{(2)}_{nu}(z) for large z and z<0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(i22infty2)<<","<<log(emax)
    throw std::overflow_error("Overflow in i^{(2)}_{nu}(z) calculation.");
    double pown1 = nu % 2 ? -1.0 : 1.0;
    return -pown1 * exp(i22infty2) / 2.0;
  }

  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    return sqrt(M_PI / 2.0 * z_ds) * real(bessel_In(-nu - 0.5, z));
  }
  else
  {
    double pownp1 = (nu + 1) % 2 ? -1.0 : 1.0;
    //    return pownp1 * sp_bessel_in2(nu, -z);
    return pownp1 * bessel_in2(nu, -z);
  }
}

double bessel_kn(int nu, double z)
{
  double k20 = -(1.0 + nu) * log(z) + std::lgamma(1.0 + 2.0 * nu) - std::lgamma(1.0 + nu) - nu * log(2);
  if (k20 > log(emax))
  {
    std::cout << "Warning: Over flow occured in the calculation of k_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(k20)<<","<<log(emax)
    throw std::overflow_error("Overflow in k_{nu}(z) calculation.");
    return exp(k20) * M_PI / 2.0;
  }
  double k2infty = -log(z) - z;
  if (k2infty > log(emax) && z < 0)
  {
    std::cout << "Warning: Over flow occured in the calculation of k_{nu}(z) for the large z and z<0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<",emax="<<real(k2infty)<<","<<log(emax)
    throw std::overflow_error("Overflow in k_{nu}(z) calculation.");
    return exp(k2infty) * M_PI / 2.0;
  }
  if (k2infty < log(emin) && z >= 0)
  {
    std::cout << "Warning: Under flow occured in the calculation of k_{nu}(z) for the large z and z>=0 with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in k_{nu}(z) calculation.");
    return exp(k2infty) * M_PI / 2.0;
  }

  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z
  if (z >= 0)
  {
    if (nu >= 0)
    {
      std::cout << "sp_kn_real=" << z_ds << "," << sqrt(M_PI / 2.0 * z_ds) << "," << real(bessel_Kn(nu + 0.5, z)) << std::endl;
      return sqrt(M_PI / 2.0 * z_ds) * real(bessel_Kn(nu + 0.5, z));
    }
    else
    {
      return sqrt(M_PI / 2.0 * z_ds) * real(bessel_Kn(-nu - 0.5, z)); // sqrt(M_PI / (2.0 * z))
    }
  }
  else
  {
    //    return -M_PI / 2.0 * (sp_bessel_in1(nu, -z) + sp_bessel_in2(nu, -z));
    return -M_PI / 2.0 * (bessel_in1(nu, -z) + bessel_in2(nu, -z));
  }
}

int warningIn(double nu, double z)
{
  int tf = 0;
  double absz = std::abs(z);
  if (absz <= 2.0 * sqrt(nu + 1.0))
  {
    double I20 = nu * log(z / 2.0) - std::lgamma(1.0 + nu);
    if (I20 < log(emin))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << z << ",log(In_JJ)=" << I20 << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in I_{nu}(z) calculation for small z or large nu.");
      std::cout << "Warning: Under flow occured in the calculation of I_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
      tf = -1;
    }
  }
  else
  {
    double I2infty = z > 0 ? z - 0.5 * log(M_PI * 2.0 * z) : -z - 0.5 * log(M_PI * 2.0 * z);
    if (I2infty > log(emax))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << z << ",log(In_JJ)=" << I2infty << ",log(emax)=" << log(emax) << std::endl;
      throw std::overflow_error("Overflow in I_{nu}(z) calculation for large z.");
      std::cout << "Warning: Over flow occured in the calculation of I_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
      tf = 1;
    }
  }
  return tf;
}

int warningInix(double nu, double z)
{
  int tf = 0;
  double absz = std::abs(z);
  if (absz <= 2.0 * sqrt(nu + 1.0))
  {
    double I20 = nu * log(z / 2.0) - std::lgamma(1.0 + nu);
    if (I20 < log(emin))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << dcomplex_t{0.0, z} << ",log(In_JJ)=" << I20 << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in I_{nu}(z) calculation for small z or large nu.");
      std::cout << "Warning: Under flow occured in the calculation of I_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << dcomplex_t{0.0, z} << "." << std::endl;
      tf = -1;
    }
  }
  else
  {
    double I2infty = -0.5 * log(M_PI * 2.0 * z);
    if (I2infty < log(emin))
    {
      std::cout << "Warning for In: n=" << nu << ",z=" << z << ",log(In_JJ)=" << I2infty << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in I_{nu}(z) calculation for large z and real(z)=0.");
      std::cout << "Warning: Under flow occured in the calculation of I_{nu}(z) for large z and real(z)=0 with (nu,z)=" << nu << "," << z << "." << std::endl;
      tf = -1;
    }
  }
  return tf;
}

int warningKn(double nu, double z)
{
  int tf = 0;
  double absz = std::abs(z);
  if (absz > 2)
  {
    double K2infty = -z - 0.5 * log((2.0 * z) / M_PI);
    if (K2infty < log(emin) && z >= 0)
    {
      std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K2infty << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in K_{nu}(z) calculation.");
      std::cout << "Warning: Under flow occured in the calculation of K_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
      tf = -1;
    }
  }
  else
  {
    double K20 = nu > 0.0 ? -nu * log(z / 2.0) + std::lgamma(nu) - log(2.0) : log(-log(z));
    if (K20 > log(emax))
    {
      std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K20 << ",log(emax)=" << log(emax) << std::endl;
      throw std::overflow_error("Overflow in K_{nu}(z) calculation for small z or large nu.");
      std::cout << "Warning: Over flow occured in the calculation of K_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<"pgs="<<pgs<<","<<exp(pgs)<<",log(max)="<<log(emax)<<",z/2="<<z/2.0<<",log(2/z)="<<-log(z/2.0)
      tf = 1;
    }
    double K2infty = -z - 0.5 * log((2.0 * z) / M_PI);
    if (K2infty > log(emax) && z < 0)
    {
      std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K2infty << ",log(emax)=" << log(emax) << std::endl;
      throw std::overflow_error("Overflow in K_{nu}(z) calculation for large z and z<0.");
      std::cout << "Warning: Over flow occured in the calculation of K_{nu}(z) for large z and z<0 with (nu,z)=" << nu << "," << z << "." << std::endl; //<<"pgs="<<pgs<<","<<exp(pgs)<<",log(max)="<<log(emax)<<",z/2="<<z/2.0<<",log(2/z)="<<-log(z/2.0)
      tf = 1;
    }
  }
  return tf;
}

int warningKnix(double nu, double z)
{
  int tf = 0;
  double absz = std::abs(z);
  if (absz > 2)
  {
    double K2infty = -0.5 * log((2.0 * z) / M_PI);
    if (K2infty < log(emin))
    {
      std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K2infty << ",log(emin)=" << log(emin) << std::endl;
      throw std::underflow_error("Underflow in K_{nu}(z) calculation.");
      std::cout << "Warning: Under flow occured in the calculation of K_{nu}(z) for large z with (nu,z)=" << nu << "," << z << "." << std::endl;
      tf = -1;
    }
  }
  else
  {
    double K20 = nu > 0.0 ? -nu * log(z / 2.0) + std::lgamma(nu) - log(2.0) : log(-log(z));
    if (K20 > log(emax))
    {
      std::cout << "Warning for Kn: n=" << nu << ",z=" << z << ",log(Kn_JJ)=" << K20 << ",log(emax)=" << log(emax) << std::endl;
      throw std::overflow_error("Overflow in K_{nu}(z) calculation for small z or large nu.");
      std::cout << "Warning: Over flow occured in the calculation of K_{nu}(z) for small z or large nu with (nu,z)=" << nu << "," << z << "." << std::endl; //<<"pgs="<<pgs<<","<<exp(pgs)<<",log(max)="<<log(emax)<<",z/2="<<z/2.0<<",log(2/z)="<<-log(z/2.0)
      tf = 1;
    }
  }
  return tf;
}

int warningJn(double nu, double z)
{
  int tf = 0;
  double J20 = nu * log(z / 2.0) - std::lgamma(1.0 + nu);
  if (J20 < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of J_{nu}(z) for small z and large nu with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in J_{nu}(z) calculation.");
    tf = -1;
  }
  double J2infty = -0.5 * log((M_PI * z) / 2.0) + log(cos(z - (nu / 2.0 + 0.25) * M_PI));
  if (J2infty < log(emin))
  {
    std::cout << "Warning: Under flow occured in the calculation of J_{nu}(z) for large z and Im(z)=0 with (nu,z)=" << nu << "," << z << "." << std::endl;
    throw std::underflow_error("Underflow in J_{nu}(z) calculation.");
    tf = 0;
  }
  return tf;
}

void bessel_In(int nu, double z, std::complex<double> *Inn)
{
  /// 计算Modified Bessel Function In(i*z)
  int nu0 = nu;
  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z
  Inn[nu0] = bessel_In(nu0, z);
  while (std::abs(Inn[nu0]) <= 1e-300) // tfn[nu0]==-1
  {
    nu0 = nu0 - 1;
    Inn[nu0] = bessel_In(nu0, z);
    if (nu0 == 0)
    {
      break;
    }
  }
  if (nu0 >= 1)
  {
    Inn[nu0 - 1] = bessel_In(nu0 - 1, z);
    for (int i = nu0 - 1; i >= 1; i--)
    {
      int tf = warningIn(i, z);
      if (std::abs(tf) == 1)
      {
        std::complex<double> pgs = z > 0 ? z - 0.5 * log(M_PI * 2.0 * z) : -z - 0.5 * log(M_PI * 2.0 * z);
        Inn[i - 1] = tf == 1 ? exp(pgs) : std::complex<double>(0.0, 0.0);
      }
      else
      {
        Inn[i - 1] = (2.0 * i * z_ds) * Inn[i] + Inn[i + 1]; // /z
      }
    }
  }
  return;
}

void bessel_Kn(int nu, double z, std::complex<double> *Knn)
{
  std::complex<double> im = std::complex<double>{0.0, 1.0};
  double absz = std::abs(z);
  double z_ds = 1.0 / z; // 1/z
  /// 计算Modified Bessel Function Kn(z),z<0
  if (z < 0)
  {
    double zl = -z;
    dcomplex_t Knv[nu + 1], In[nu + 1];
    bessel_Kn(nu, zl, Knv);
    bessel_In(nu, zl, In);
    for (int i = 0; i <= nu; i++)
    {
      Knn[i] = exp(-im * (1.0 * i) * M_PI) * Knv[i] - im * M_PI * In[i];
    }
  }
  else
  { /// 计算Modified Bessel Function Kn(z),z>=0
    Knn[0] = bessel_Kn(0, z);
    if (nu>0)
      Knn[1] = bessel_Kn(1, z);
    for (int i = 1; i <= nu - 1; i++)
    {
      int tf = warningKn(i + 1, z);
      if (std::abs(tf) == 1)
      {
        double pgs = nu > 0.0 ? exp(-(i + 1.0) * log(z / 2.0) + std::lgamma(i + 1.0) - log(2.0)) : -log(z);
        Knn[i + 1] = tf == 1 ? pgs : std::complex<double>(0.0, 0.0);
      }
      else
      {
        Knn[i + 1] = (2.0 * i * z_ds) * Knn[i] + Knn[i - 1]; // /z
      }
    }
  }
  return;
}

void cbessel_Inix(int nu, double z, std::complex<double> *Inn)
{
  /// 计算Modified Bessel Function In(i*z)
  int nu0 = nu;
  double absz = std::abs(z);
  dcomplex_t z_ds = dcomplex_t{0.0, -1.0 / z}; // 1/z
  Inn[nu0] = cbessel_Inix(nu0, z);
  while (std::abs(Inn[nu0]) <= 1e-300) // tfn[nu0]==-1
  {
    nu0 = nu0 - 1;
    Inn[nu0] = cbessel_Inix(nu0, z);
    if (nu0 == 0)
    {
      break;
    }
  }
  if (nu0 >= 1)
  {
    Inn[nu0 - 1] = cbessel_Inix(nu0 - 1, z);
    for (int i = nu0 - 1; i >= 1; i--)
    {
      int tf = warningInix(i, z);
      if (std::abs(tf) == 1)
      {
        std::complex<double> pgs = -dcomplex_t{0.0, z} - 0.5 * log(M_PI * 2.0 * z) - 0.5 * dcomplex_t{0.0, M_PI / 2.0};
        Inn[i - 1] = tf == 1 ? exp(pgs) : std::complex<double>(0.0, 0.0);
      }
      else
      {
        Inn[i - 1] = (2.0 * i * z_ds) * Inn[i] + Inn[i + 1]; // /z
      }
    }
  }
  return;
}

void bessel_Jn(int nu, double z, std::complex<double> *Jn)
{
  /// 计算Modified Bessel Function In(i*z)
  std::complex<double> In[nu + 1];
  cbessel_Inix(nu, z, In);
  for (int i = 0; i <= nu; i++)
  {
    Jn[i] = exp(std::complex<double>(0.0, -(1.0 * i) * M_PI / 2.0)) * In[i];
  }
  return;
}

void cbessel_Knix(int nu, double z, std::complex<double> *Knn)
{
  std::complex<double> im = std::complex<double>{0.0, 1.0};
  double absz = std::abs(z);
  dcomplex_t z_ds = dcomplex_t{0.0, -1.0 / z}; // 1/z
  /// 计算Modified Bessel Function Kn(z),Re(z)>=0
  Knn[0] = cbessel_Knix(0, z);
  Knn[1] = cbessel_Knix(1, z);
  for (int i = 1; i <= nu - 1; i++)
  {
    int tf = warningKnix(i + 1, z);
    if (std::abs(tf) == 1)
    {
      std::complex<double> pgs = nu > 0.0 ? exp(-(i + 1.0) * log(z / 2.0) - (i + 1.0) * dcomplex_t{0.0, M_PI / 2.0} + std::lgamma(i + 1.0) - log(2.0)) : -log(z) - dcomplex_t{0.0, M_PI / 2.0};
      Knn[i + 1] = tf == 1 ? pgs : std::complex<double>(0.0, 0.0);
    }
    else
    {
      Knn[i + 1] = (2.0 * i * z_ds) * Knn[i] + Knn[i - 1]; // /z
    }
  }
  return;
}

void bessel_Yn(int nu, double z, std::complex<double> *Yn)
{
  std::complex<double> In[nu + 1];
  std::complex<double> Kn[nu + 1];
  cbessel_Inix(nu, -z, In);
  cbessel_Knix(nu, -z, Kn);
  for (int i = 0; i <= nu; i++)
  {
    Yn[i] = exp(dcomplex_t{0.0, M_PI * (nu + 1.0) / 2.0}) * In[i] - (2 / M_PI) * exp(dcomplex_t{0.0, -M_PI * nu / 2.0}) * Kn[i];
  }
  return;
}

void bessel_Hn1(int nu, double z, std::complex<double> *Hn)
{
  /// 计算Modified Bessel Function Kn(-i*z)
  dcomplex_t Kn[nu + 1];
  cbessel_Knix(nu, -z, Kn);
  for (int i = 0; i <= nu; i++)
  {
    Hn[i] = exp(std::complex<double>(0.0, -M_PI * (1.0 * (i + 1)) / 2.0)) * Kn[i] * (2.0 / M_PI);
  }
  return;
}

void bessel_Hn2(int nu, double z, std::complex<double> *Hn)
{
  std::complex<double> im = std::complex<double>{0.0, 1.0};

  if (z < 0)
  {
    dcomplex_t Hn2[nu + 1], Hn1[nu + 1];
    double zl = -z;
    bessel_Hn1(nu, zl, Hn1);
    bessel_Hn2(nu, zl, Hn2);

    for (int i = 0; i <= nu; i++)
    {
      Hn[i] = exp(std::complex<double>(0.0, M_PI * (1.0 * i))) * Hn1[i] + 2.0 * cos(1.0 * i * M_PI) * Hn2[i];
    }
  }
  else
  {
    /// 计算Modified Bessel Function Kn(i*z)
    dcomplex_t zl = std::complex<double>(0, z);
    // dcomplex_t zl = im * z;
    dcomplex_t Kn[nu + 1];
    cbessel_Knix(nu, z, Kn);
    for (int i = 0; i <= nu; i++)
    {
      Hn[i] = -exp(std::complex<double>(0.0, M_PI * (1.0 * (i - 1)) / 2.0)) * Kn[i] * (2.0 / M_PI);
    }
  }
  return;
}

void bessel_jn(int nu, double z, double *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_jn(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;    // 1/z
    rtval[0] = sin(z) * z_ds; // cspbessel_jn(0,z)=sin(z)/z
    if (nu > 0)
    {
      rtval[1] = (sin(z) * z_ds - cos(z)) * z_ds; // cspbessel_jn(1,z)=(sin(z)/z-cos(z))/z
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = (2.0 * i - 1.0) * z_ds * rtval[i - 1] - rtval[i - 2];
      }
    }
  }
  return;
}

void bessel_yn(int nu, double z, double *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_yn(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;     // 1/z
    rtval[0] = -cos(z) * z_ds; // cspbessel_yn(0,z)=-cos(z)/z
    if (nu > 0)
    {
      rtval[1] = sin(z) * z_ds - cos(z) * z_ds * z_ds; // cspbessel_yn(1,z)=sin(z)/z-cos(z)/z^2
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = (2.0 * i - 1.0) * z_ds * rtval[i - 1] - rtval[i - 2];
      }
    }
  }
  return;
}

void bessel_in1(int nu, double z, double *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      //      rtval[i] = sp_bessel_in1(i, z);
      rtval[i] = bessel_in1(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;     // 1/z
    rtval[0] = sinh(z) * z_ds; // cspbessel_in1(0,z)=sinh(z)/z
    if (nu > 0)
    {
      rtval[1] = (-sinh(z) * z_ds + cosh(z)) * z_ds; // cspbessel_in1(1,z)=(-sinh(z)/z+cosh(z))/z
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = rtval[i - 2] - (2.0 * i - 1.0) * z_ds * rtval[i - 1];
      }
    }
  }
  return;
}

void bessel_in2(int nu, double z, double *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_in2(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;     // 1/z
    rtval[0] = cosh(z) * z_ds; // cspbessel_in2(0,z)=cosh(z)/z
    if (nu > 0)
    {
      rtval[1] = sinh(z) * z_ds - cosh(z) * z_ds * z_ds; // cspbessel_in2(1,z)=sinh(z)/z-cosh(z)/z^2
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = rtval[i - 2] - (2.0 * i - 1.0) * z_ds * rtval[i - 1];
      }
    }
  }
  return;
}

void bessel_kn(int nu, double z, double *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_kn(i, z);
    }
  }
  else
  {
    double pi2 = M_PI / 2.0;
    double z_ds = 1.0 / z;             // 1/z
    rtval[0] = pi2 * exp(-z - log(z)); // cspbessel_kn(0,z)=pi/2*e^{-z}/z
    if (nu > 0)
    {
      rtval[1] = pi2 * exp(-z - log(z)) * (z_ds + 1.0); // cspbessel_kn(1,z)=pi/2*e^{-z}/z*(1/z+1)
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = (2.0 * i - 1.0) * z_ds * rtval[i - 1] + rtval[i - 2];
      }
    }
  }
  return;
}

void bessel_hn1(int nu, double z, std::complex<double> *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_hn1(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;                                    // 1/z
    rtval[0] = exp(dcomplex_t{0.0, z - M_PI / 2.0} - log(z)); // cspbessel_hn1(0,z)=e^{iz}/(iz)
    if (nu > 0)
    {
      rtval[1] = exp(dcomplex_t{0.0, z - M_PI / 2.0} - log(z)) * (z_ds - dcomplex_t{0.0, 1.0}); // cspbessel_hn1(1,z)=e^{iz}/(iz^2)-e^{iz}/z
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = (2.0 * i - 1.0) * z_ds * rtval[i - 1] - rtval[i - 2];
      }
    }
  }
  return;
}

void bessel_hn2(int nu, double z, std::complex<double> *rtval)
{
  double absz = std::abs(z);
  if (absz < 1e-14)
  {
    for (int i = 0; i <= nu; i++)
    {
      rtval[i] = bessel_hn2(i, z);
    }
  }
  else
  {
    double z_ds = 1.0 / z;                                     // 1/z
    rtval[0] = exp(dcomplex_t{0.0, -z + M_PI / 2.0} - log(z)); // cspbessel_hn2(0,z)=ie^{-iz}/z
    if (nu > 0)
    {
      rtval[1] = exp(dcomplex_t{0.0, -z + M_PI / 2.0} - log(z)) * (z_ds + dcomplex_t{0.0, 1.0}); // cspbessel_hn2(1,z)=ie^{-iz}/z^2-e^{-iz}/z
      for (int i = 2; i <= nu; i++)
      {
        rtval[i] = (2.0 * i - 1.0) * z_ds * rtval[i - 1] - rtval[i - 2];
      }
    }
  }
  return;
}
