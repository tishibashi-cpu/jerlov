// Optional Mie angular products. Apple Silicon, Objective-C++ with ARC.
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <cstring>
#include <stdexcept>

namespace py = pybind11;
using Input = py::array_t<double, py::array::c_style | py::array::forcecast>;

static id<MTLDevice> gpu() {
  static id<MTLDevice> device = MTLCreateSystemDefaultDevice();
  if (!device || !MPSSupportsMTLDevice(device))
    throw std::runtime_error("MPS GPU unavailable");
  return device;
}

static MPSMatrix* matrix(NSUInteger rows, NSUInteger cols) {
  auto desc = [MPSMatrixDescriptor matrixDescriptorWithRows:rows columns:cols
               rowBytes:cols*sizeof(float) dataType:MPSDataTypeFloat32];
  auto storage = [gpu() newBufferWithLength:rows*cols*sizeof(float)
                                  options:MTLResourceStorageModeShared];
  if (!storage) throw std::bad_alloc();
  return [[MPSMatrix alloc] initWithBuffer:storage descriptor:desc];
}

class Angular {
  id<MTLCommandQueue> queue;
  MPSMatrix* table;
  int width, angles, stride;
 public:
  Angular(Input pi, Input tau) {
    @autoreleasepool {
      auto p = pi.unchecked<2>(), t = tau.unchecked<2>();
      if (p.shape(0)!=t.shape(0) || p.shape(1)!=t.shape(1) ||
          p.shape(0)<1 || p.shape(0)>100000 || p.shape(1)<1 || p.shape(1)>4096)
        throw std::invalid_argument("invalid angular tables");
      width=p.shape(0); angles=p.shape(1); stride=(2*angles+15)/16*16;
      queue=[gpu() newCommandQueue];
      if (!queue) throw std::runtime_error("no Metal queue");
      table=matrix(width,stride);
      auto dest=static_cast<float*>(table.data.contents);
      for (int k=0;k<width;++k) for(int j=0;j<angles;++j) {
        dest[k*stride+j]=p(k,j);
        dest[k*stride+angles+j]=t(k,j);
      }
    }
  }

  py::array_t<double> product(Input rows) const {
    auto src=rows.unchecked<2>();
    if (src.shape(0)<1 || src.shape(0)>1024 || src.shape(1)<1 || src.shape(1)>width)
      throw std::invalid_argument("invalid coefficient block");
    int m=src.shape(0), n=src.shape(1);
    py::array_t<double> result({m,2*angles});
    auto dst=result.mutable_unchecked<2>();
    py::gil_scoped_release release;
    @autoreleasepool {
      int pad=(n+15)/16*16;
      auto left=matrix(m,pad), right=matrix(m,stride);
      auto a=static_cast<float*>(left.data.contents);
      for(int i=0;i<m;++i) for(int k=0;k<n;++k) a[i*pad+k]=src(i,k);
      auto op=[[MPSMatrixMultiplication alloc] initWithDevice:gpu()
               transposeLeft:NO transposeRight:NO resultRows:m resultColumns:stride
               interiorColumns:n alpha:1.0 beta:0.0];
      auto cmd=[queue commandBuffer];
      if (!op || !cmd) throw std::runtime_error("Metal matrix dispatch unavailable");
      [op encodeToCommandBuffer:cmd leftMatrix:left rightMatrix:table resultMatrix:right];
      [cmd commit];
      [cmd waitUntilCompleted];
      if (cmd.status!=MTLCommandBufferStatusCompleted)
        throw std::runtime_error("Metal angular product failed");
      auto b=static_cast<const float*>(right.data.contents);
      for(int i=0;i<m;++i) for(int j=0;j<2*angles;++j) dst(i,j)=b[i*stride+j];
    }
    return result;
  }
};

PYBIND11_MODULE(_jerlov_metal, m) {
  m.def("device", [] { return std::string(gpu().name.UTF8String); });
  py::class_<Angular>(m,"Angular")
    .def(py::init<Input,Input>())
    .def("product",&Angular::product);
}
