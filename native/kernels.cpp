// Optional kernels for Jerlov. The Python equations remain the reference.
#include <pybind11/numpy.h>
#include <pybind11/complex.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
namespace py = pybind11;
using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;
using Complex = std::complex<double>;
extern "C" int coeff(double, double, double, int, double*, double*) noexcept;

static py::tuple coefficients(double x, Complex m, int n) {
    if (!(x > 0 && x <= 20000 && n >= 2 && n <= 21000 &&
          m.real() > 0 && std::isfinite(m.real()) && std::isfinite(m.imag())))
        throw py::value_error("Invalid Mie parameters");
    py::array_t<Complex> a(n), b(n);
    auto pa = reinterpret_cast<double*>(a.mutable_data());
    auto pb = reinterpret_cast<double*>(b.mutable_data());
    {
        py::gil_scoped_release release;
        if (coeff(x, m.real(), m.imag(), n, pa, pb))
            throw std::runtime_error("Mie coefficient recurrence failed");
    }
    return py::make_tuple(a,b);
}

// Mishchenko et al. (2002), D.12-D.26. Seeds and validity mask come
// from _tmatrix.cg_vec. Only the two recurrences are moved here.
static Array cg(Array rows, int length) {
    if (rows.ndim()!=2 || rows.shape(1)!=9 || length<1 || length>10000)
        throw py::value_error("Invalid Clebsch-Gordan dimensions");
    const auto count = rows.shape(0);
    Array result({count, py::ssize_t(length)});
    auto data = rows.unchecked<2>();
    double *dst = result.mutable_data();
    {
        py::gil_scoped_release release;
        std::fill_n(dst,count*length,0.);
        for(py::ssize_t i=0;i<count;++i) {
            if(!data(i,0)) continue;
            double n=data(i,1), m=data(i,2), t=data(i,3), p=data(i,4);
            if(!(0<=data(i,5) && data(i,5)<=data(i,6) && data(i,6)<length))
                throw std::invalid_argument("Invalid order range");
            int lo=int(data(i,5)), hi=int(data(i,6)), mid=(lo+hi)/2;
            double *v=dst+i*length;
            v[lo]=data(i,7);
            for(int j=lo+1;j<=mid;++j) {
                double k=j;
                double a=std::sqrt(4*k*k*(2*k+1)*(2*k-1)/
                    ((k+p)*(k-p)*(t-n+k)*(n-t+k)*(n+t-k+1)*(n+t+k+1)));
                double b=(2*m-p)/2;
                if(j>1) b+=p*(t*(t+1)-n*(n+1))/(2*k*(k-1));
                double two=0;
                if(j>=lo+2) two=v[j-2]*std::sqrt(
                    (k-p-1)*(k+p-1)*(t-n+k-1)*(n-t+k-1)*(n+t-k+2)*(n+t+k)/
                    (4*((k-1)*(k-1))*(2*k-3)*(2*k-1)));
                v[j]=a*(b*v[j-1]-two);
            }
            if(hi>mid) v[hi]=data(i,8);
            for(int j=hi-1;j>mid;--j) {
                double k=j;
                double d=std::sqrt(4*((k+1)*(k+1))*(2*k+1)*(2*k+3)/
                    ((k+p+1)*(k-p+1)*(t-n+k+1)*(n-t+k+1)*(n+t-k)*(n+t+k+2)));
                double e=((2*m-p)*(k+2)*(k+1)-p*n*(n+1)+p*t*(t+1))/
                    (2*(k+2)*(k+1));
                double two=0;
                if(j+2<=hi) two=v[j+2]*std::sqrt(std::max(0.,
                    (k-p+2)*(k+p+2)*(t-n+k+2)*(n-t+k+2)*(n+t-k-1)*(n+t+k+3))/
                    (4*((k+2)*(k+2))*(2*k+5)*(2*k+3)));
                v[j]=d*(e*v[j+1]-two);
            }
        }
    }
    return result;
}

// Use a coarse index only to find the interval. Interpolate on the
// original grid, retaining its endpoint and duplicate-knot conventions.
static Array interp(Array q, Array grid, Array values) {
    if(q.ndim()!=1 || grid.ndim()!=1 || values.ndim()!=1 ||
       grid.size()!=values.size() || grid.size()<2)
        throw py::value_error("Invalid interpolation dimensions");
    const auto n=grid.size(), size=q.size();
    const double *x=grid.data(), *y=values.data(), *s=q.data();
    Array result(size);
    auto dst=result.mutable_data();
    constexpr int bins=4096;
    std::array<py::ssize_t,bins+1> left{};
    {
        py::gil_scoped_release release;
        const double scale=bins/(x[n-1]-x[0]);
        if(!(scale>0 && std::isfinite(scale)))
            throw std::invalid_argument("Invalid grid span");
        py::ssize_t pos=0;
        for(int b=0;b<=bins;++b){
            const double edge=x[0]+b/scale;
            while(pos<n-1 && x[pos+1]<=edge) ++pos;
            left[b]=pos;
        }
        for(py::ssize_t i=0;i<size;++i) {
            double v=s[i];
            if(std::isnan(v)){dst[i]=v;continue;}
            if(v<x[0]){dst[i]=y[0];continue;}
            if(v>=x[n-1]){dst[i]=y[n-1];continue;}
            int b=int(std::clamp((v-x[0])*scale,0.,double(bins-1)));
            auto j=left[b];
            while(j>0 && x[j]>v) --j;
            if(left[b+1]-j>12)
                j=std::upper_bound(x+j,x+n,v)-x-1;
            else while(j+1<n && x[j+1]<=v) ++j;
            dst[i]=(j==n-1 || v==x[j]) ? y[j] :
                (y[j+1]-y[j])/(x[j+1]-x[j])*(v-x[j])+y[j];
        }
    }
    return result;
}

PYBIND11_MODULE(_jerlov_native_v1, mod) {
    mod.def("coefficients",&coefficients);
    mod.def("cg",&cg);
    mod.def("interp",&interp);
}
