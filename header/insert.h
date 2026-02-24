#pragma once

#include "./struct.h"

extern __device__ __constant__ Diff c_dif;
extern __device__ __constant__ Range c_ran;

#define MIN(i, j) (((i) < (j)) ? (i) : (j))
#define MAX(i, j) (((i) > (j)) ? (i) : (j))

namespace insert {

namespace get {
    __host__ __device__ int id(DimI3 ran, int i, int j, int k);
    __host__ __device__ int id(DimI3 ran, DimI3 di);
    __global__ void acc(DimD3 *acc, const VelArr *aft, const VelArr *bef, const DimI3 *out, int sensors);
    __device__ double atomicAdd_double(double* address, double val);
    __global__ void energy(double *e, const SigArr *sa, const TauArr *ta, const StrainArr *ea, const VelArr *va, const MedArr* ma, const Pml pml, int step);
}

namespace structure {
    void dim3(DimI3 *DI, int x, int y, int z);
    void range(Range *ran, int x, int y, int z);
    void medium(Medium *med, int count, const Domain& dom);
    void diff(Diff *dif, Medium *med, Domain dom, stability *st);
    void object(Object *obj, Medium med, Object domobj);
    void pml(Pml *pml, Medium *med, Diff dif, const int pml_thickness);
    void impulse(Impulse *ip, Impulse domip);
}

namespace medArr {
    void object(MedArr *ma, const Object& obj, const Range& ran);
    void pml(MedArr *ma, const Pml& pml, const Range& ran);
}
}
