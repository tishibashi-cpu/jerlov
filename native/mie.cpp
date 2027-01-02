// Experimental C++17 translation of jerlov/_mie.py (Apache-2.0).
// Wiscombe (1979), continued fraction and Miller downward recurrence.
#include <complex>
#include <cmath>
#include <vector>
#include <algorithm>
using Z=std::complex<double>;
// Match the scaled complex division in CPython and NumPy.
static Z divide(Z a,Z b,bool reciprocal=false) {
    double x=a.real(),y=a.imag(),u=b.real(),v=b.imag(),r,d,p,q;
    if(std::abs(u)>=std::abs(v)){
        r=v/u; d=u+v*r; p=x+y*r; q=y-x*r;
    }else{
        r=u/v; d=u*r+v; p=x*r+y; q=y*r-x;
    }
    if(reciprocal) return Z(p,q)*(1./d);
    return {p/d,q/d};
}
static Z lentz(int n,Z z){
    auto term=[&](int k){return divide((k%2?1.:-1.)*(2*n+2*k-1),z);};
    Z prod=divide(n+1.,z),ak=term(2),num=ak+divide(1.,prod),den=ak;
    int k=2;
    while(k<=10000000){
        if(std::abs(divide(num,ak))<.01 || std::abs(divide(den,ak))<.01){
            Z t=term(k+1),a=1.+t*num,b=1.+t*den;
            prod*=divide(a,b); k+=2; ak=term(k);
            num=ak+divide(num,a); den=ak+divide(den,b);
        }else{
            Z t=divide(num,den); prod*=t;
            if(std::abs(t.real()-1)<1e-15 && std::abs(t.imag())<1e-15) return prod;
            ak=term(++k); num=ak+divide(1.,num); den=ak+divide(1.,den);
        }
    }
    throw 1;
}
// Output: contiguous complex128 arrays represented as interleaved doubles.
extern "C" int coeff(double x,double mr,double mi,int N,double* a,double* b) noexcept {
    if(!(x>0 && x<=20000) || N<2 || N>21000 || !a || !b) return 1;
    try {
        Z m(mr,mi),z=m*x;
        std::vector<Z> av(N+1);
        av[N]=lentz(N,z);
        for(int i=N;i>1;--i){
            Z t=divide(i,z); av[i-1]=t-divide(1.,av[i]+t);
        }
        int top=int(std::max({1.5*N,N+2*std::pow(x,1./3)+30,1.1*x+30}));
        std::vector<double> v(top+2);
        v[top]=1;
        for(int i=top;i>0;--i){
            v[i-1]=(2*i+1)/x*v[i]-v[i+1];
            if(std::abs(v[i-1])>1e150)
                for(int j=i-1;j<=top+1;++j) v[j]*=1e-150;
        }
        double sn=std::sin(x),cs=std::cos(x);
        double p1=x<.5?x*x/3*(1-x*x/10+std::pow(x,4)/280-std::pow(x,6)/15120):sn/x-cs;
        double big=std::max(std::abs(v[0]),std::abs(v[1]));
        double u=v[0]/big,w=v[1]/big,scale=(sn*u+p1*w)/(u*u+w*w)/big;
        double prev=cs,cur=cs/x+sn;
        for(int i=1;i<=N;++i){
            double p=v[i]*scale,h=v[i-1]*scale;
            Z da=divide(av[i],m,true)+i/x,db=m*av[i]+i/x;
            auto calc=[&](Z d,double *out){
                Z r=divide(d*p-h,d*Z(p,cur)-Z(h,prev),true);
                out[2*i-2]=r.real();out[2*i-1]=r.imag();
            };
            calc(da,a);calc(db,b);
            double next=(2*i+1)/x*cur-prev;prev=cur;cur=next;
        }
        return 0;
    } catch(...) {return 2;}
}
