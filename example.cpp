#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <sys/time.h>

#include "GreensFunctionElectricReactionFieldLayeredMedia.h"

using namespace std;
using namespace MLFMM3D;

string trim(string s) {
    if (s.empty()) { return s; }
    s.erase(0, s.find_first_not_of(' '));
    s.erase(s.find_last_not_of(' ') + 1);
    // ע��linux��Windows�ļ���ʽ������
    // ��linux�ϵĴ����ȡWindows�ļ���ʽʱ�� ��ȡ�����ÿ�ж����һ��\r
    // ����˴���Ҫɾ��\r
    size_t pos=s.find_last_of('\r');    // ��linux�ϵĴ����ȡWindows�ļ���ʽʱ�� ��ȡ�����ÿ�ж����һ��\r
    if (pos != std::string::npos){         // ���������Ҫɾ����������\r
      s.erase(pos);
    }   
    return s;
}

bool splitOff(const string &str, const string &pattern, string *res)
{
    // ��ȥ����β�ո�
    string text = trim(str);
    if(str.empty()) return false;
    //���ַ���ĩβ����ָ�������Ϊ�˽�ȡ���һ��
    string strs = text + pattern;
    size_t pos = strs.find(pattern);  // size_t��߳���Ŀ���ֲ�ԣ���������Ϊ�޷���int
    int n = 0;
    // string::nposΪһ����̬��Ա��������ʾsize_t�����ֵ��ͨ��������ʾ"ֱ���ַ�����β"
    while(pos != string::npos)   // �����������λ��
    {
        string temp = strs.substr(0, pos);
        res[n++] = temp;
        //ȥ���ѷָ���ַ���,��ʣ�µ��ַ����н��зָ�
        strs = strs.substr(pos + 1, strs.size());
        pos = strs.find(pattern);
        if (n >= 4)  break;     // �����ݴ���
    }
    return true;
}

void read_txt(const string &txt_path, double *permitivity, double *interface, int nlayers){
    ifstream file(txt_path);
    string data[3];
    string line;
    
    // �ж��ļ��Ƿ�ɹ���
    if (file) {
        int i = 0;
        while(getline(file, line)) {
            if (splitOff(line, "\t", data)){
                permitivity[i] = stod(data[2]);
                if(i<nlayers-1){
                    interface[i] = stod(data[0]);
                }
                i++;
            }
        }
        // �ر��ļ�
        file.close();
    }
    else {
        cerr << "�޷����ļ�!" << endl;
    }
}

// void read_source(const string &txt_path, int nLayer, unsigned long &n, int* nParts){
//     ifstream file(txt_path);
//     string nsource[nLayer];
//     string line;
//     std::cout<<"1111111111111111111"<<std::endl;
//     if (file) {
//         getline(file, line);
//         std::cout<<"1111111111111111111"<<std::endl;
//         if (splitOff(line, "\t", nsource)){
//             std::cout<<"1111111111111111111"<<std::endl;
//             for (int i=0; i<nLayer; i++){
//                 std::cout<<"1111111111111111111"<<std::endl;
//                 std::cout<<nsource[i]<<"\t";
//                 nParts[i] = 4; //std::stoi(nsource[i]);
//                 n += nParts[i];
//             }
//         }
//     }
//     else {
//         cerr << "�޷����ļ�!" << endl;
//     }
// }

void read_source(const string &txt_path, double *src_x, double *src_y, double *src_z){
    ifstream file(txt_path);
    string data[3];
    string line;
    
    // �ж��ļ��Ƿ�ɹ���
    if (file) {
        getline(file, line);
        int i = 0;
        while(getline(file, line)) {
            if (splitOff(line, "\t", data)){
                src_x[i] = stod(data[0]);
                src_y[i] = stod(data[1]);
                src_z[i] = stod(data[2]);
                i++;
            }
        }
        // �ر��ļ�
        file.close();
    }
    else {
        cerr << "�޷����ļ�!" << endl;
    }
}


int sphPlmPolyExp(int l, int m, double *&c)
{
    int am=abs(m);
    double clm=sqrt((2.0*l+1.0)/(16.0*atan(1.0))*exp(gammaln(1.0*(l-am+1))-gammaln(1.0*(l+am+1))));
    int r=(l+am)%2 ==0 ? (l+am)/2 : (l+am-1)/2;

    c=new double[l-r+1];
    for (int s=0; s<=l-r; s++)
    {
        c[s]=0.0;
        int start= ceil(1.0*(l+am)/2) > s+r ? ceil(1.0*(l+am)/2) : s+r ;
        for (int k=start; k<=l; k++)
        {
            double power=gammaln(1.0*(k-r+1))+gammaln(2.0*k+1.0)-log(2.0)*l-gammaln(1.0*(k+1))-gammaln(1.0*(l-k+1));
            power=power-gammaln(1.0*(s+1))-gammaln(1.0*(k-r-s+1))-gammaln(1.0*(2*k-l-am+1));
            double negpower= (l-k+s)%2==0 ? 1.0 : -1.0;
            c[s]+=exp(power)*negpower;
        }
        c[s]=clm*c[s];
    }
    if (m<0 && am%2!=0)
    {
        for (int s=0; s<=l-r; s++)
        {
            c[s]=-c[s];
        }
    }
    return l-r+1;
}

void computeSphPnmProdPolyExp(int p, double k1, double k2, int **nSphPnmProdPolyExpTerms, double ***sphPnmProdPolyExpCoef)
{
    double **sphPnmPolyExpCoef=new double*[(p+1)*(p+1)];
    int *nSphPnmPolyExpTerms=new int[(p+1)*(p+1)];
    for (int n=0; n<=p; n++)
    {
        for (int m=-n; m<=n; m++)
        {
            int nm=lidx(n, m);
            nSphPnmPolyExpTerms[nm]=sphPlmPolyExp(n, m, sphPnmPolyExpCoef[nm]);
        }
    }

    for (int n=0; n<=p; n++)
    {
        for (int m=-n; m<=n; m++)
        {
            int indexi=lidx(n, m);
            for (int r=0; r<=p; r++)
            {
                for (int s=-r; s<=r; s++)
                {
                    int indexj=lidx(r, s);
                    nSphPnmProdPolyExpTerms[indexi][indexj]=nSphPnmPolyExpTerms[indexi]+nSphPnmPolyExpTerms[indexj]-1;
                    sphPnmProdPolyExpCoef[indexi][indexj]=new double[nSphPnmProdPolyExpTerms[indexi][indexj]];
                    for (int i=0; i<nSphPnmProdPolyExpTerms[indexi][indexj]; i++)
                    {
                        int start=i-nSphPnmPolyExpTerms[indexj]+1 >0 ? i-nSphPnmPolyExpTerms[indexj]+1 : 0;
                        int stop =i>nSphPnmPolyExpTerms[indexi]-1 ? nSphPnmPolyExpTerms[indexi]-1 : i;
                        sphPnmProdPolyExpCoef[indexi][indexj][i]=0.0;
                        for (int k=start; k<=stop; k++)
                        {
                            sphPnmProdPolyExpCoef[indexi][indexj][i]+=sphPnmPolyExpCoef[indexi][k]*sphPnmPolyExpCoef[indexj][i-k]/pow(k1, 1.0*(abs(m)+2*k))/pow(k2, 1.0*(abs(s)+2*(i-k)));
                        }
                    }
                }
            }
        }
    }
    delete []nSphPnmPolyExpTerms;
    for (int n=0; n<(p+1)*(p+1); n++)
    {
        delete []sphPnmPolyExpCoef[n];
    }
    delete []sphPnmPolyExpCoef;
}


int main(){
    
    // int nLayer = 35;
    // // unsigned long n = 0;
    // // unsigned long nParts[nLayer] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2414, 268, 2406, 0, 154, 40, 138, 0, 1230, 380, 1130, 0, 9010, 2920, 8674, 0, 3422, 1076, 3082, 0, 10540, 3454, 8238, 0};
    // double a[nLayer];
    // for (int i=0; i<nLayer; i++){
    //     // n += nParts[i];
    //     a[i] = 1.0;
    // }
    // string txt_path = "..//medium_layer_corrected.txt";
    // double epsilon[nLayer];
    // double d_ell[nLayer-1];
    // read_txt(txt_path, epsilon, d_ell, nLayer);

    // // for(int i=0; i<nLayer; i++){
    // //     std::cout<<epsilon[i]<<"\t"<<nParts[i]<<"\t"<<a[i]<<std::endl;
    // // }

    // GreensFuncHelmholtzLayerMedia *gflayer=new GreensFuncHelmholtzLayerMedia(nLayer, a, epsilon, d_ell); 
    // int ell_ = 15;
    // int ell_prime_ = 23;
    // int sign = 1;
    // int n = 5;
    // int m = 5;
    // double x = -0.00244844;
    // double y = 0.00132969;
    // double z = 1.41563;
    // gflayer->set_ell_prime(ell_);
    // gflayer->set_ell_prime(ell_prime_);
    // gflayer->setComponent(sign);

    // // double *lngamma_=new double[150];
    // // lngamma_[0]=0;
    // // for (int i=1; i<150; i++){
    // //     lngamma_[i]=gammaln(i);
    // // }
    // // double rho = sqrt(x*x+y*y);
    // // // std::cout<<rho<<std::endl;
    // // dcomplex_t I(z, rho);
    // // dcomplex_t ii(0, 1.0);
    // // double ell = sqrt(rho*rho+z*z);
    // // double t = 0;
    // // for(int i=1; i<10000; i++){
    // //     dcomplex_t k_rho =  I*(t / ell);
    // //     // std::cout<<k_rho<<"\t"<<gflayer->computeDensity(k_rho)<<std::endl;
    // //     // std::cout<<k_rho<<"\t"<<exp(- ii*k_rho*rho + log(0.424884*k_rho)*double(n)-ell*t - (lngamma_[n+m+1] + lngamma_[n-m+1]) / 2.0)<<std::endl;
    // //     // std::cout<<I /ell<<std::endl;
    // //     // std::cout<<k_rho*rho<<"\t"<<sp_bessel::hankelH1(m, k_rho*rho)<<std::endl;
    // //     std::cout<<exp(- ii*k_rho*rho + log(0.424884*k_rho)*double(n)-ell*t - (lngamma_[n+m+1] + lngamma_[n-m+1]) / 2.0)*sp_bessel::hankelH1(m, k_rho*rho) * I /ell*gflayer->computeDensity(k_rho)<<std::endl;
    // //     t += 3.0/9999;
    // // }

    // ofstream output("../density_two.txt");
    // double t = 0;
    // for(int i=1; i<10000; i++){
    //     double density2 = std::real(gflayer->SommerfeldIntegrandT(n, m, x, y, z, 0.424884, t));
    //     double density1 = std::real(gflayer->SommerfeldIntegrandM(n, m, x, y, z, 0.424884, t));
    //     output<<setprecision(15)<<t<<"\t"<<density1<<"\t"<<density2<<endl;
    //     t += 10.0/9999;
    // }
    // output.close();
    // std::cout<<gflayer->SommerfeldIntegral(n, m, x, y, z, 0.424884)<<std::endl;
    // delete gflayer;

    // int p=10;
    // double ***sphPnmProdPolyExpCoef=new double**[(p+1)*(p+1)];
    // int ** nSphPnmProdPolyExpTerms=new int*[(p+1)*(p+1)];
    // for (int n=0; n<(p+1)*(p+1); n++)
    // {
    //     sphPnmProdPolyExpCoef[n]=new double*[(p+1)*(p+1)];
    //     nSphPnmProdPolyExpTerms[n]=new int[(p+1)*(p+1)];
    // }
    // computeSphPnmProdPolyExp( p, 12.6, 20.8, nSphPnmProdPolyExpTerms, sphPnmProdPolyExpCoef);
    
    // for (int n=0; n<=p; n++){
    //     for (int m=-n; m<=n; m++){
    //         for (int nu=0; nu<=p; nu++){
    //             for (int mu=-nu; mu<=nu; mu++){
    //                 std::cout<<n<<"\t"<<m<<"\t"<<nu<<"\t"<<mu<<std::endl;
    //                 for (int k=0; k<nSphPnmProdPolyExpTerms[lidx(n, m)][lidx(nu, mu)]; k++){
    //                     std::cout<<sphPnmProdPolyExpCoef[lidx(n, m)][lidx(nu, mu)][k]<<"\t";
    //                 }
    //                 std::cout<<std::endl;
    //             }
    //         }
    //     }
    // }
    // for (int n=0; n<(p+1)*(p+1); n++)
    // {
    //     delete []nSphPnmProdPolyExpTerms[n];
    //     for (int m=0; m<(p+1)*(p+1); m++)
    //         delete []sphPnmProdPolyExpCoef[n][m];
    //     delete []sphPnmProdPolyExpCoef[n];
    // }
    // delete []sphPnmProdPolyExpCoef;
    // delete []nSphPnmProdPolyExpTerms;




    ///测试GreensFuncHelmholtzLayerMedia类中的相关函数
    std::cout<<"\nTest for GreensFuncHelmholtzLayerMedia class !!!"<<std::endl;
    int nLayer = 2;
    double d_ell[1] = {0.0};
    double a[2] = {1.0, 1.0};
    double b[2] = {1.2, 0.8};
    double omega = 10;//{10.0,10.2}{1.2, 2.1}
    // double shift[2] = {0.25, -1.25};

    GreensFunctionElectricReactionFieldLayeredMedia *gflayer=new GreensFunctionElectricReactionFieldLayeredMedia(nLayer, a, b, omega, d_ell);
    int ell = 0;
    int ell_prime = 0;
    int sign = 0;
    gflayer->set_ell_prime(ell);
    gflayer->set_ell_prime(ell_prime);
    gflayer->setComponent(sign);

    // double size=2.5;
    // // double scale = size/pow(2,3);//rho>S
    // // double z0=0.15625;
    // // int ix=3, iy=0, izn=1, iz=1;
    // double scale = size/pow(2,2);//rho>S
    // double z0=0.3125;
    // int ix=1, iy=0, izn=1, iz=1;

    // int ell = 1;
    // int ell_prime = 0;
    // int sign = 1;
    // gflayer->set_ell_prime(ell);
    // gflayer->set_ell_prime(ell_prime);
    // gflayer->setComponent(sign);

    double size=2.5;
    // double scale = size/pow(2,3);//rho>S
    // double z0=0.15625;
    // int ix=3, iy=0, izn=1, iz=1;
    double scale = size/pow(2,2);//rho>S
    double z0=0.3125;
    // int ix=3, iy=0, izn=1, iz=2;/011
    // int ix=2, iy=2, izn=0, iz=1;//101
    int ix=1, iy=0, izn=0, iz=2;//000
    std::cout<<"ell,ellp,sign = "<<ell<<","<<ell_prime<<","<<sign<<",scale = "<<scale<<std::endl;

    double rho = 2.65165;
    double z = 0.3125;
    double zp = -0.3125;
    std::cout<<setprecision(15)<<"rho="<<rho<<",z = "<<z<<", zp = "<<zp<<std::endl;

    // double dx = ix*scale;
    // double dy = iy*scale; 
    // double rho = sqrt(dx*dx + dy*dy);
    // double z = z0+izn*scale;
    // double zp = z0-iz*scale;
    // std::cout<<setprecision(15)<<"rho="<<rho<<",z = "<<z<<", zp = "<<zp<<std::endl;
    

    exit(0);







    return 0;
}
