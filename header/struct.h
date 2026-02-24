#pragma once

#include <vector>

#ifndef __CUDACC__
  #define __constant__
  #define __global__
  #define __device__
  #define __host__
  typedef void* cudaStream_t;
#endif

struct DimI3 {
    int x, y, z;
};

struct DimD3 {
    double x, y, z;
};

struct SigRan {
    DimI3 Txx;
    DimI3 Tyy;
    DimI3 Tzz;
};

struct TauRan {
    DimI3 Txy;
    DimI3 Tyz;
    DimI3 Tzx;
};

struct VelRan {
    DimI3 Vx;
    DimI3 Vy;
    DimI3 Vz;
};

struct Range {
    SigRan sr;
    TauRan tr;
    VelRan vr;
};

struct SigArr {
    double *Txx, *Txxx, *Txxy, *Txxz;
    double *Tyy, *Tyyx, *Tyyy, *Tyyz;
    double *Tzz, *Tzzx, *Tzzy, *Tzzz;
};

struct TauArr {
    double *Txy, *Txyx, *Txyy;
    double *Tyz, *Tyzy, *Tyzz;
    double *Tzx, *Tzxx, *Tzxz;
};

struct VelArr {
    double *Vx, *Vxx, *Vxy, *Vxz;
    double *Vy, *Vyx, *Vyy, *Vyz;
    double *Vz, *Vzx, *Vzy, *Vzz;
};

struct StrainArr {
    double *Exx;
    double *Eyy;
    double *Ezz;
    double *Exy;
    double *Exz;
    double *Eyz;
};

struct SigFrag {
    int *countTxx;
    int *countTyy;
    int *countTzz;
};

struct Medium {
    double rho;
    double K;
    double E;
    double G;
    double nu;
    double ramda;
    double chi;
    double gamma;
    double zeta;
    double eta;   // loss factor
    double omega; // first-order natural angular frequency
};

struct MedArr {
    double *ramda;
    double *mu;
    double *c11;
    double *rho;
    /*
    zetaにつぁE��
    異なる値を設定すると直交異方性
    同じ値を設定すると等方性
    */
    double *zetaxx;
    double *zetaxy;
    double *zetaxz;
    double *zetayx;
    double *zetayy;
    double *zetayz;
    double *zetazx;
    double *zetazy;
    double *zetazz;
    double *gamma;
    double *chi;
    double *xi11;
    double *zetadx;
    double *zetady;
    double *zetadz;
};

struct Object {
    Medium med;
    DimI3 range;
    DimI3 sp;
};

struct Diff {
    double dx, dy, dz;
    double dt;
};

struct Pml {
    DimI3 pl1;// min ~ range
    DimI3 pl2;// range ~ max
    double ta;
    double fm;
};

struct ImpulseArr {
    // N
    double *aftforcex;
    double *aftforcey;
    double *aftforcez;
    double *befforcex;
    double *befforcey;
    double *befforcez;
    // m/s^2
    double *aftVx;
    double *aftVy;
    double *aftVz;
    double *befVx;
    double *befVy;
    double *befVz;
};

struct Impulse {
    DimI3 point;
    int mode;
    int kind;
    double amplitude;
    double freq;
};

struct Domain {
    DimI3 region;
    Object air, con;
    double cell_magnification;
    double cell_size;
    bool cell_mode; // true:magnification, false:size
    int time_steps;
    int pml_thickness;
    std::vector<DimI3> sensors;
    int ratio;
    Impulse ip;
    bool c_viscous;
    double C;
    double dt_magnification;
    double tmax_magnification;
    std::vector<int> output_kinds;
};

struct stability {
    double cfl_elastic;
    double cfl_sun;
    double diffusion1;
    double diffusion2;
};

typedef enum { E_AIR = 0, E_CON, E_M_END} E_Mednum;
typedef enum { E_SINE = 100, E_RCOS, E_RICKER} E_MODE_OF_IP;
typedef enum { E_T = 1000, E_V = 1001} E_KIND_OF_IP;
typedef enum { E_OUTPUT_VELOCITY = 0, E_OUTPUT_STRESS, E_OUTPUT_ACCELERATION } E_OUTPUT_KIND;

#define dimension 3
#define BLOCK_X 8
#define BLOCK_Y 8
#define BLOCK_Z 4
#define buffer 1024
