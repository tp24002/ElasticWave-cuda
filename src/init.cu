#include <stdio.h>
#include <stdlib.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "../header/struct.h"
#include "../header/init.h"

#define CUDA_CHECK(call)                                                   \
  do {                                                                     \
    cudaError_t err = (call);                                              \
    if (err != cudaSuccess) {                                              \
      fprintf(stderr, "CUDA error at %s:%d: %s\n",                         \
              __FILE__, __LINE__, cudaGetErrorString(err));                \
      exit(EXIT_FAILURE);                                                  \
    }                                                                      \
  } while (0)

namespace init {
namespace host {

SigArr* Sig(const int cell) {
    SigArr *sa = (SigArr*)malloc(sizeof(SigArr));
    sa->Txx  = (double*)malloc(cell * sizeof(double));
    sa->Txxx = (double*)malloc(cell * sizeof(double));
    sa->Txxy = (double*)malloc(cell * sizeof(double));
    sa->Txxz = (double*)malloc(cell * sizeof(double));
    sa->Tyy  = (double*)malloc(cell * sizeof(double));
    sa->Tyyx = (double*)malloc(cell * sizeof(double));
    sa->Tyyy = (double*)malloc(cell * sizeof(double));
    sa->Tyyz = (double*)malloc(cell * sizeof(double));
    sa->Tzz  = (double*)malloc(cell * sizeof(double));
    sa->Tzzx = (double*)malloc(cell * sizeof(double));
    sa->Tzzy = (double*)malloc(cell * sizeof(double));
    sa->Tzzz = (double*)malloc(cell * sizeof(double));

    memset(sa->Txx , 0, cell * sizeof(double));
    memset(sa->Txxx, 0, cell * sizeof(double));
    memset(sa->Txxy, 0, cell * sizeof(double));
    memset(sa->Txxz, 0, cell * sizeof(double));
    memset(sa->Tyy , 0, cell * sizeof(double));
    memset(sa->Tyyx, 0, cell * sizeof(double));
    memset(sa->Tyyy, 0, cell * sizeof(double));
    memset(sa->Tyyz, 0, cell * sizeof(double));
    memset(sa->Tzz , 0, cell * sizeof(double));
    memset(sa->Tzzx, 0, cell * sizeof(double));
    memset(sa->Tzzy, 0, cell * sizeof(double));
    memset(sa->Tzzz, 0, cell * sizeof(double));

    return sa;
}

TauArr* Tau(const int cell) {
    TauArr *ta = (TauArr*)malloc(sizeof(TauArr));
    ta->Txy  = (double*)malloc(cell * sizeof(double));
    ta->Txyx = (double*)malloc(cell * sizeof(double));
    ta->Txyy = (double*)malloc(cell * sizeof(double));
    ta->Tyz  = (double*)malloc(cell * sizeof(double));
    ta->Tyzy = (double*)malloc(cell * sizeof(double));
    ta->Tyzz = (double*)malloc(cell * sizeof(double));
    ta->Tzx  = (double*)malloc(cell * sizeof(double));
    ta->Tzxx = (double*)malloc(cell * sizeof(double));
    ta->Tzxz = (double*)malloc(cell * sizeof(double));

    memset(ta->Txy , 0, cell * sizeof(double));
    memset(ta->Txyx, 0, cell * sizeof(double));
    memset(ta->Txyy, 0, cell * sizeof(double));
    memset(ta->Tyz , 0, cell * sizeof(double));
    memset(ta->Tyzy, 0, cell * sizeof(double));
    memset(ta->Tyzz, 0, cell * sizeof(double));
    memset(ta->Tzx , 0, cell * sizeof(double));
    memset(ta->Tzxx, 0, cell * sizeof(double));
    memset(ta->Tzxz, 0, cell * sizeof(double));

    return ta;
}

VelArr* Vel(const int cell) {
    VelArr *va = (VelArr*)malloc(sizeof(VelArr));
    va->Vx  = (double*)malloc(cell * sizeof(double));
    va->Vxx = (double*)malloc(cell * sizeof(double));
    va->Vxy = (double*)malloc(cell * sizeof(double));
    va->Vxz = (double*)malloc(cell * sizeof(double));
    va->Vy  = (double*)malloc(cell * sizeof(double));
    va->Vyx = (double*)malloc(cell * sizeof(double));
    va->Vyy = (double*)malloc(cell * sizeof(double));
    va->Vyz = (double*)malloc(cell * sizeof(double));
    va->Vz  = (double*)malloc(cell * sizeof(double));
    va->Vzx = (double*)malloc(cell * sizeof(double));
    va->Vzy = (double*)malloc(cell * sizeof(double));
    va->Vzz = (double*)malloc(cell * sizeof(double));

    memset(va->Vx , 0, cell * sizeof(double));
    memset(va->Vxx, 0, cell * sizeof(double));
    memset(va->Vxy, 0, cell * sizeof(double));
    memset(va->Vxz, 0, cell * sizeof(double));
    memset(va->Vy , 0, cell * sizeof(double));
    memset(va->Vyx, 0, cell * sizeof(double));
    memset(va->Vyy, 0, cell * sizeof(double));
    memset(va->Vyz, 0, cell * sizeof(double));
    memset(va->Vz , 0, cell * sizeof(double));
    memset(va->Vzx, 0, cell * sizeof(double));
    memset(va->Vzy, 0, cell * sizeof(double));
    memset(va->Vzz, 0, cell * sizeof(double));

    return va;
}

StrainArr* Strain(const int cell) {
    StrainArr *ea = (StrainArr*)malloc(sizeof(StrainArr));
    ea->Exx = (double*)malloc(cell * sizeof(double));
    ea->Eyy = (double*)malloc(cell * sizeof(double));
    ea->Ezz = (double*)malloc(cell * sizeof(double));
    ea->Exy = (double*)malloc(cell * sizeof(double));
    ea->Exz = (double*)malloc(cell * sizeof(double));
    ea->Eyz = (double*)malloc(cell * sizeof(double));

    memset(ea->Exx, 0, cell * sizeof(double));
    memset(ea->Eyy, 0, cell * sizeof(double));
    memset(ea->Ezz, 0, cell * sizeof(double));
    memset(ea->Exy, 0, cell * sizeof(double));
    memset(ea->Exz, 0, cell * sizeof(double));
    memset(ea->Eyz, 0, cell * sizeof(double));

    return ea;
}

MedArr* Med(const int cell) {
    MedArr *ma = (MedArr*)malloc(sizeof(MedArr));
    ma->c11    = (double*)malloc(cell * sizeof(double));
    ma->chi    = (double*)malloc(cell * sizeof(double));
    ma->gamma  = (double*)malloc(cell * sizeof(double));
    ma->mu     = (double*)malloc(cell * sizeof(double));
    ma->ramda  = (double*)malloc(cell * sizeof(double));
    ma->rho    = (double*)malloc(cell * sizeof(double));
    ma->xi11   = (double*)malloc(cell * sizeof(double));
    ma->zetadx = (double*)malloc(cell * sizeof(double));
    ma->zetady = (double*)malloc(cell * sizeof(double));
    ma->zetadz = (double*)malloc(cell * sizeof(double));
    ma->zetaxx = (double*)malloc(cell * sizeof(double));
    ma->zetaxy = (double*)malloc(cell * sizeof(double));
    ma->zetaxz = (double*)malloc(cell * sizeof(double));
    ma->zetayx = (double*)malloc(cell * sizeof(double));
    ma->zetayy = (double*)malloc(cell * sizeof(double));
    ma->zetayz = (double*)malloc(cell * sizeof(double));
    ma->zetazx = (double*)malloc(cell * sizeof(double));
    ma->zetazy = (double*)malloc(cell * sizeof(double));
    ma->zetazz = (double*)malloc(cell * sizeof(double));

    memset(ma->c11   , 0, cell * sizeof(double));
    memset(ma->chi   , 0, cell * sizeof(double));
    memset(ma->gamma , 0, cell * sizeof(double));
    memset(ma->mu    , 0, cell * sizeof(double));
    memset(ma->ramda , 0, cell * sizeof(double));
    memset(ma->rho   , 0, cell * sizeof(double));
    memset(ma->xi11  , 0, cell * sizeof(double));
    memset(ma->zetadx, 0, cell * sizeof(double));
    memset(ma->zetady, 0, cell * sizeof(double));
    memset(ma->zetadz, 0, cell * sizeof(double));
    memset(ma->zetaxx, 0, cell * sizeof(double));
    memset(ma->zetaxy, 0, cell * sizeof(double));
    memset(ma->zetaxz, 0, cell * sizeof(double));
    memset(ma->zetayx, 0, cell * sizeof(double));
    memset(ma->zetayy, 0, cell * sizeof(double));
    memset(ma->zetayz, 0, cell * sizeof(double));
    memset(ma->zetazx, 0, cell * sizeof(double));
    memset(ma->zetazy, 0, cell * sizeof(double));
    memset(ma->zetazz, 0, cell * sizeof(double));
    return ma;
}

ImpulseArr* Impulse(const int cell) {
    ImpulseArr *ipa = (ImpulseArr*)malloc(sizeof(ImpulseArr));
    ipa->aftforcex = (double*)malloc(cell * sizeof(double));
    ipa->aftforcey = (double*)malloc(cell * sizeof(double));
    ipa->aftforcez = (double*)malloc(cell * sizeof(double));
    ipa->befforcex = (double*)malloc(cell * sizeof(double));
    ipa->befforcey = (double*)malloc(cell * sizeof(double));
    ipa->befforcez = (double*)malloc(cell * sizeof(double));
    ipa->aftVx     = (double*)malloc(cell * sizeof(double));
    ipa->aftVy     = (double*)malloc(cell * sizeof(double));
    ipa->aftVz     = (double*)malloc(cell * sizeof(double));
    ipa->befVx     = (double*)malloc(cell * sizeof(double));
    ipa->befVy     = (double*)malloc(cell * sizeof(double));
    ipa->befVz     = (double*)malloc(cell * sizeof(double));

    memset(ipa->aftforcex, 0, cell * sizeof(double));
    memset(ipa->aftforcey, 0, cell * sizeof(double));
    memset(ipa->aftforcez, 0, cell * sizeof(double));
    memset(ipa->befforcex, 0, cell * sizeof(double));
    memset(ipa->befforcey, 0, cell * sizeof(double));
    memset(ipa->befforcez, 0, cell * sizeof(double));
    memset(ipa->aftVx, 0, cell * sizeof(double));
    memset(ipa->aftVy, 0, cell * sizeof(double));
    memset(ipa->aftVz, 0, cell * sizeof(double));
    memset(ipa->befVx, 0, cell * sizeof(double));
    memset(ipa->befVy, 0, cell * sizeof(double));
    memset(ipa->befVz, 0, cell * sizeof(double));

    return ipa;
}

void FreeSig(SigArr* sa) {
    if (sa == nullptr) return;
    free(sa->Txx);
    free(sa->Txxx);
    free(sa->Txxy);
    free(sa->Txxz);
    free(sa->Tyy);
    free(sa->Tyyx);
    free(sa->Tyyy);
    free(sa->Tyyz);
    free(sa->Tzz);
    free(sa->Tzzx);
    free(sa->Tzzy);
    free(sa->Tzzz);
    free(sa);
}

void FreeTau(TauArr* ta) {
    if (ta == nullptr) return;
    free(ta->Txy);
    free(ta->Txyx);
    free(ta->Txyy);
    free(ta->Tyz);
    free(ta->Tyzy);
    free(ta->Tyzz);
    free(ta->Tzx);
    free(ta->Tzxx);
    free(ta->Tzxz);
    free(ta);
}

void FreeVel(VelArr* va) {
    if (va == nullptr) return;
    free(va->Vx);
    free(va->Vxx);
    free(va->Vxy);
    free(va->Vxz);
    free(va->Vy);
    free(va->Vyx);
    free(va->Vyy);
    free(va->Vyz);
    free(va->Vz);
    free(va->Vzx);
    free(va->Vzy);
    free(va->Vzz);
    free(va);
}

void FreeStrain(StrainArr* ea) {
    if (ea == nullptr) return;
    free(ea->Exx);
    free(ea->Eyy);
    free(ea->Ezz);
    free(ea->Exy);
    free(ea->Exz);
    free(ea->Eyz);
    free(ea);
}

void FreeMed(MedArr* ma) {
    if (ma == nullptr) return;
    free(ma->ramda);
    free(ma->mu);
    free(ma->c11);
    free(ma->rho);

    free(ma->zetaxx);
    free(ma->zetaxy);
    free(ma->zetaxz);
    free(ma->zetayx);
    free(ma->zetayy);
    free(ma->zetayz);
    free(ma->zetazx);
    free(ma->zetazy);
    free(ma->zetazz);

    free(ma->gamma);
    free(ma->chi);
    free(ma->xi11);
    free(ma->zetadx);
    free(ma->zetady);
    free(ma->zetadz);
    free(ma);
}

void FreeImpulse(ImpulseArr* ipa) {
    if (ipa == nullptr) return;
    free(ipa->aftforcex);
    free(ipa->aftforcey);
    free(ipa->aftforcez);
    free(ipa->befforcex);
    free(ipa->befforcey);
    free(ipa->befforcez);
    free(ipa->aftVx);
    free(ipa->aftVy);
    free(ipa->aftVz);
    free(ipa->befVx);
    free(ipa->befVy);
    free(ipa->befVz);
    free(ipa);
}
}

namespace device {
SigArr* Sig(const int cell) {

    SigArr tmp;
    
    cudaMalloc(&(tmp.Txx) , cell * sizeof(double));
    cudaMalloc(&(tmp.Txxx), cell * sizeof(double));
    cudaMalloc(&(tmp.Txxy), cell * sizeof(double));
    cudaMalloc(&(tmp.Txxz), cell * sizeof(double));
    cudaMalloc(&(tmp.Tyy) , cell * sizeof(double));
    cudaMalloc(&(tmp.Tyyx), cell * sizeof(double));
    cudaMalloc(&(tmp.Tyyy), cell * sizeof(double));
    cudaMalloc(&(tmp.Tyyz), cell * sizeof(double));
    cudaMalloc(&(tmp.Tzz) , cell * sizeof(double));
    cudaMalloc(&(tmp.Tzzx), cell * sizeof(double));
    cudaMalloc(&(tmp.Tzzy), cell * sizeof(double));
    cudaMalloc(&(tmp.Tzzz), cell * sizeof(double));

    cudaMemset(tmp.Txx , 0, cell * sizeof(double));
    cudaMemset(tmp.Txxx, 0, cell * sizeof(double));
    cudaMemset(tmp.Txxy, 0, cell * sizeof(double));
    cudaMemset(tmp.Txxz, 0, cell * sizeof(double));
    cudaMemset(tmp.Tyy , 0, cell * sizeof(double));
    cudaMemset(tmp.Tyyx, 0, cell * sizeof(double));
    cudaMemset(tmp.Tyyy, 0, cell * sizeof(double));
    cudaMemset(tmp.Tyyz, 0, cell * sizeof(double));
    cudaMemset(tmp.Tzz , 0, cell * sizeof(double));
    cudaMemset(tmp.Tzzx, 0, cell * sizeof(double));
    cudaMemset(tmp.Tzzy, 0, cell * sizeof(double));
    cudaMemset(tmp.Tzzz, 0, cell * sizeof(double));

    SigArr *device;
    cudaMalloc(&device, sizeof(SigArr));
    cudaMemcpy(device, &tmp, sizeof(SigArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

TauArr* Tau(const int cell) {

    TauArr tmp;

    cudaMalloc(&(tmp.Txy),  cell * sizeof(double));
    cudaMalloc(&(tmp.Txyx), cell * sizeof(double));
    cudaMalloc(&(tmp.Txyy), cell * sizeof(double));
    cudaMalloc(&(tmp.Tyz),  cell * sizeof(double));
    cudaMalloc(&(tmp.Tyzy), cell * sizeof(double));
    cudaMalloc(&(tmp.Tyzz), cell * sizeof(double));
    cudaMalloc(&(tmp.Tzx),  cell * sizeof(double));
    cudaMalloc(&(tmp.Tzxx), cell * sizeof(double));
    cudaMalloc(&(tmp.Tzxz), cell * sizeof(double));

    cudaMemset(tmp.Txy,  0, cell * sizeof(double));
    cudaMemset(tmp.Txyx, 0, cell * sizeof(double));
    cudaMemset(tmp.Txyy, 0, cell * sizeof(double));
    cudaMemset(tmp.Tyz,  0, cell * sizeof(double));
    cudaMemset(tmp.Tyzy, 0, cell * sizeof(double));
    cudaMemset(tmp.Tyzz, 0, cell * sizeof(double));
    cudaMemset(tmp.Tzx,  0, cell * sizeof(double));
    cudaMemset(tmp.Tzxx, 0, cell * sizeof(double));
    cudaMemset(tmp.Tzxz, 0, cell * sizeof(double));

    TauArr* device;
    cudaMalloc(&device, sizeof(TauArr));
    cudaMemcpy(device, &tmp, sizeof(TauArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

VelArr* Vel(const int cell) {

    VelArr tmp;

    cudaMalloc(&(tmp.Vx),   cell * sizeof(double));
    cudaMalloc(&(tmp.Vxx),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vxy),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vxz),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vy),   cell * sizeof(double));
    cudaMalloc(&(tmp.Vyx),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vyy),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vyz),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vz),   cell * sizeof(double));
    cudaMalloc(&(tmp.Vzx),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vzy),  cell * sizeof(double));
    cudaMalloc(&(tmp.Vzz),  cell * sizeof(double));

    cudaMemset(tmp.Vx,   0, cell * sizeof(double));
    cudaMemset(tmp.Vxx,  0, cell * sizeof(double));
    cudaMemset(tmp.Vxy,  0, cell * sizeof(double));
    cudaMemset(tmp.Vxz,  0, cell * sizeof(double));
    cudaMemset(tmp.Vy,   0, cell * sizeof(double));
    cudaMemset(tmp.Vyx,  0, cell * sizeof(double));
    cudaMemset(tmp.Vyy,  0, cell * sizeof(double));
    cudaMemset(tmp.Vyz,  0, cell * sizeof(double));
    cudaMemset(tmp.Vz,   0, cell * sizeof(double));
    cudaMemset(tmp.Vzx,  0, cell * sizeof(double));
    cudaMemset(tmp.Vzy,  0, cell * sizeof(double));
    cudaMemset(tmp.Vzz,  0, cell * sizeof(double));

    VelArr* device;
    cudaMalloc(&device, sizeof(VelArr));
    cudaMemcpy(device, &tmp, sizeof(VelArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

StrainArr* Strain(const int cell) {

    StrainArr tmp;

    cudaMalloc(&(tmp.Exx), cell * sizeof(double));
    cudaMalloc(&(tmp.Eyy), cell * sizeof(double));
    cudaMalloc(&(tmp.Ezz), cell * sizeof(double));
    cudaMalloc(&(tmp.Exy), cell * sizeof(double));
    cudaMalloc(&(tmp.Exz), cell * sizeof(double));
    cudaMalloc(&(tmp.Eyz), cell * sizeof(double));

    cudaMemset(tmp.Exx, 0, cell * sizeof(double));
    cudaMemset(tmp.Eyy, 0, cell * sizeof(double));
    cudaMemset(tmp.Ezz, 0, cell * sizeof(double));
    cudaMemset(tmp.Exy, 0, cell * sizeof(double));
    cudaMemset(tmp.Exz, 0, cell * sizeof(double));
    cudaMemset(tmp.Eyz, 0, cell * sizeof(double));

    StrainArr *device;
    cudaMalloc(&device, sizeof(StrainArr));
    cudaMemcpy(device, &tmp, sizeof(StrainArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

MedArr* Med(const int cell) {

    MedArr tmp;

    cudaMalloc(&tmp.ramda,  cell * sizeof(double));
    cudaMalloc(&tmp.mu,     cell * sizeof(double));
    cudaMalloc(&tmp.c11,    cell * sizeof(double));
    cudaMalloc(&tmp.rho,    cell * sizeof(double));
    
    cudaMalloc(&tmp.zetaxx, cell * sizeof(double));
    cudaMalloc(&tmp.zetaxy, cell * sizeof(double));
    cudaMalloc(&tmp.zetaxz, cell * sizeof(double));
    cudaMalloc(&tmp.zetayx, cell * sizeof(double));
    cudaMalloc(&tmp.zetayy, cell * sizeof(double));
    cudaMalloc(&tmp.zetayz, cell * sizeof(double));
    cudaMalloc(&tmp.zetazx, cell * sizeof(double));
    cudaMalloc(&tmp.zetazy, cell * sizeof(double));
    cudaMalloc(&tmp.zetazz, cell * sizeof(double));
    
    cudaMalloc(&tmp.gamma,  cell * sizeof(double));
    cudaMalloc(&tmp.chi,    cell * sizeof(double));
    cudaMalloc(&tmp.xi11,   cell * sizeof(double));
    cudaMalloc(&tmp.zetadx, cell * sizeof(double));
    cudaMalloc(&tmp.zetady, cell * sizeof(double));
    cudaMalloc(&tmp.zetadz, cell * sizeof(double));
    
    cudaMemset(tmp.ramda,  0, cell * sizeof(double));
    cudaMemset(tmp.mu,     0, cell * sizeof(double));
    cudaMemset(tmp.c11,    0, cell * sizeof(double));
    cudaMemset(tmp.rho,    0, cell * sizeof(double));
    
    cudaMemset(tmp.zetaxx, 0, cell * sizeof(double));
    cudaMemset(tmp.zetaxy, 0, cell * sizeof(double));
    cudaMemset(tmp.zetaxz, 0, cell * sizeof(double));
    cudaMemset(tmp.zetayx, 0, cell * sizeof(double));
    cudaMemset(tmp.zetayy, 0, cell * sizeof(double));
    cudaMemset(tmp.zetayz, 0, cell * sizeof(double));
    cudaMemset(tmp.zetazx, 0, cell * sizeof(double));
    cudaMemset(tmp.zetazy, 0, cell * sizeof(double));
    cudaMemset(tmp.zetazz, 0, cell * sizeof(double));
    
    cudaMemset(tmp.gamma,  0, cell * sizeof(double));
    cudaMemset(tmp.chi,    0, cell * sizeof(double));
    cudaMemset(tmp.xi11,   0, cell * sizeof(double));
    cudaMemset(tmp.zetadx, 0, cell * sizeof(double));
    cudaMemset(tmp.zetady, 0, cell * sizeof(double));
    cudaMemset(tmp.zetadz, 0, cell * sizeof(double));

    MedArr* device;
    cudaMalloc(&device, sizeof(MedArr));
    cudaMemcpy(device, &tmp, sizeof(MedArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

SigFrag* Frag(const int cell) {
    SigFrag tmp;
    cudaMalloc(&(tmp.countTxx), cell * sizeof(int));
    cudaMalloc(&(tmp.countTyy), cell * sizeof(int));
    cudaMalloc(&(tmp.countTzz), cell * sizeof(int));
    cudaMemset(tmp.countTxx, 0, cell * sizeof(int));
    cudaMemset(tmp.countTyy, 0, cell * sizeof(int));
    cudaMemset(tmp.countTzz, 0, cell * sizeof(int));
    SigFrag* device;
    cudaMalloc(&device, sizeof(SigFrag));
    cudaMemcpy(device, &tmp, sizeof(SigFrag), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());
    return device;
}

ImpulseArr* Impulse(const int cell) {

    ImpulseArr tmp;

    cudaMalloc(&(tmp.aftforcex), cell * sizeof(double));
    cudaMalloc(&(tmp.aftforcey), cell * sizeof(double));
    cudaMalloc(&(tmp.aftforcez), cell * sizeof(double));
    cudaMalloc(&(tmp.befforcex), cell * sizeof(double));
    cudaMalloc(&(tmp.befforcey), cell * sizeof(double));
    cudaMalloc(&(tmp.befforcez), cell * sizeof(double));
    cudaMalloc(&(tmp.aftVx), cell * sizeof(double));
    cudaMalloc(&(tmp.aftVy), cell * sizeof(double));
    cudaMalloc(&(tmp.aftVz), cell * sizeof(double));
    cudaMalloc(&(tmp.befVx), cell * sizeof(double));
    cudaMalloc(&(tmp.befVy), cell * sizeof(double));
    cudaMalloc(&(tmp.befVz), cell * sizeof(double));

    cudaMemset(tmp.aftforcex, 0, cell * sizeof(double));
    cudaMemset(tmp.aftforcey, 0, cell * sizeof(double));
    cudaMemset(tmp.aftforcez, 0, cell * sizeof(double));
    cudaMemset(tmp.befforcex, 0, cell * sizeof(double));
    cudaMemset(tmp.befforcey, 0, cell * sizeof(double));
    cudaMemset(tmp.befforcez, 0, cell * sizeof(double));
    cudaMemset(tmp.aftVx, 0, cell * sizeof(double));
    cudaMemset(tmp.aftVy, 0, cell * sizeof(double));
    cudaMemset(tmp.aftVz, 0, cell * sizeof(double));
    cudaMemset(tmp.befVx, 0, cell * sizeof(double));
    cudaMemset(tmp.befVy, 0, cell * sizeof(double));
    cudaMemset(tmp.befVz, 0, cell * sizeof(double));

    ImpulseArr *device;
    cudaMalloc(&device, sizeof(ImpulseArr));
    cudaMemcpy(device, &tmp, sizeof(ImpulseArr), cudaMemcpyHostToDevice);
    CUDA_CHECK(cudaGetLastError());

    return device;
}

void FreeSig(SigArr* sa) {
    if (sa == nullptr) return;
    SigArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, sa, sizeof(SigArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.Txx));
    CUDA_CHECK(cudaFree(tmp.Txxx));
    CUDA_CHECK(cudaFree(tmp.Txxy));
    CUDA_CHECK(cudaFree(tmp.Txxz));
    CUDA_CHECK(cudaFree(tmp.Tyy));
    CUDA_CHECK(cudaFree(tmp.Tyyx));
    CUDA_CHECK(cudaFree(tmp.Tyyy));
    CUDA_CHECK(cudaFree(tmp.Tyyz));
    CUDA_CHECK(cudaFree(tmp.Tzz));
    CUDA_CHECK(cudaFree(tmp.Tzzx));
    CUDA_CHECK(cudaFree(tmp.Tzzy));
    CUDA_CHECK(cudaFree(tmp.Tzzz));
    CUDA_CHECK(cudaFree(sa));
}

void FreeTau(TauArr* ta) {
    if (ta == nullptr) return;
    TauArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, ta, sizeof(TauArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.Txy));
    CUDA_CHECK(cudaFree(tmp.Txyx));
    CUDA_CHECK(cudaFree(tmp.Txyy));
    CUDA_CHECK(cudaFree(tmp.Tyz));
    CUDA_CHECK(cudaFree(tmp.Tyzy));
    CUDA_CHECK(cudaFree(tmp.Tyzz));
    CUDA_CHECK(cudaFree(tmp.Tzx));
    CUDA_CHECK(cudaFree(tmp.Tzxx));
    CUDA_CHECK(cudaFree(tmp.Tzxz));
    CUDA_CHECK(cudaFree(ta));
}

void FreeVel(VelArr* va) {
    if (va == nullptr) return;
    VelArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, va, sizeof(VelArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.Vx));
    CUDA_CHECK(cudaFree(tmp.Vxx));
    CUDA_CHECK(cudaFree(tmp.Vxy));
    CUDA_CHECK(cudaFree(tmp.Vxz));
    CUDA_CHECK(cudaFree(tmp.Vy));
    CUDA_CHECK(cudaFree(tmp.Vyx));
    CUDA_CHECK(cudaFree(tmp.Vyy));
    CUDA_CHECK(cudaFree(tmp.Vyz));
    CUDA_CHECK(cudaFree(tmp.Vz));
    CUDA_CHECK(cudaFree(tmp.Vzx));
    CUDA_CHECK(cudaFree(tmp.Vzy));
    CUDA_CHECK(cudaFree(tmp.Vzz));
    CUDA_CHECK(cudaFree(va));
}

void FreeStrain(StrainArr* ea) {
    if (ea == nullptr) return;
    StrainArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, ea, sizeof(StrainArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.Exx));
    CUDA_CHECK(cudaFree(tmp.Eyy));
    CUDA_CHECK(cudaFree(tmp.Ezz));
    CUDA_CHECK(cudaFree(tmp.Exy));
    CUDA_CHECK(cudaFree(tmp.Exz));
    CUDA_CHECK(cudaFree(tmp.Eyz));
    CUDA_CHECK(cudaFree(ea));
}

void FreeFrag(SigFrag* frag) {
    if (frag == nullptr) return;
    SigFrag tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, frag, sizeof(SigFrag), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.countTxx));
    CUDA_CHECK(cudaFree(tmp.countTyy));
    CUDA_CHECK(cudaFree(tmp.countTzz));
    CUDA_CHECK(cudaFree(frag));
}

void FreeMed(MedArr* ma) {
    if (ma == nullptr) return;
    MedArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, ma, sizeof(MedArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.ramda));
    CUDA_CHECK(cudaFree(tmp.mu));
    CUDA_CHECK(cudaFree(tmp.c11));
    CUDA_CHECK(cudaFree(tmp.rho));

    CUDA_CHECK(cudaFree(tmp.zetaxx));
    CUDA_CHECK(cudaFree(tmp.zetaxy));
    CUDA_CHECK(cudaFree(tmp.zetaxz));
    CUDA_CHECK(cudaFree(tmp.zetayx));
    CUDA_CHECK(cudaFree(tmp.zetayy));
    CUDA_CHECK(cudaFree(tmp.zetayz));
    CUDA_CHECK(cudaFree(tmp.zetazx));
    CUDA_CHECK(cudaFree(tmp.zetazy));
    CUDA_CHECK(cudaFree(tmp.zetazz));

    CUDA_CHECK(cudaFree(tmp.gamma));
    CUDA_CHECK(cudaFree(tmp.chi));
    CUDA_CHECK(cudaFree(tmp.xi11));
    CUDA_CHECK(cudaFree(tmp.zetadx));
    CUDA_CHECK(cudaFree(tmp.zetady));
    CUDA_CHECK(cudaFree(tmp.zetadz));
    CUDA_CHECK(cudaFree(ma));
}

void FreeImpulse(ImpulseArr* ipa) {
    if (ipa == nullptr) return;
    ImpulseArr tmp{};
    CUDA_CHECK(cudaMemcpy(&tmp, ipa, sizeof(ImpulseArr), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaFree(tmp.aftforcex));
    CUDA_CHECK(cudaFree(tmp.aftforcey));
    CUDA_CHECK(cudaFree(tmp.aftforcez));
    CUDA_CHECK(cudaFree(tmp.befforcex));
    CUDA_CHECK(cudaFree(tmp.befforcey));
    CUDA_CHECK(cudaFree(tmp.befforcez));
    CUDA_CHECK(cudaFree(tmp.aftVx));
    CUDA_CHECK(cudaFree(tmp.aftVy));
    CUDA_CHECK(cudaFree(tmp.aftVz));
    CUDA_CHECK(cudaFree(tmp.befVx));
    CUDA_CHECK(cudaFree(tmp.befVy));
    CUDA_CHECK(cudaFree(tmp.befVz));
    CUDA_CHECK(cudaFree(ipa));
}
}
}
