#include <stdio.h>
#include <stdlib.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdbool.h>
#include <math.h>

#include "../header/struct.h"
#include "../header/insert.h"

namespace insert {
namespace get {
    __host__ __device__ int id(DimI3 ran, int i, int j, int k) {
    #ifndef __CUDA_ARCH__
        if (i < 0 || i >= ran.x || j < 0 || j >= ran.y || k < 0 || k >= ran.z) {
            fprintf(stderr, "Error: Index out of bounds (i=%d, j=%d, k=%d), range=(%d, %d, %d)\n", i, j, k, ran.x, ran.y, ran.z);
            exit(EXIT_FAILURE);
        }
    #else
        if (i < 0 || i >= ran.x || j < 0 || j >= ran.y || k < 0 || k >= ran.z) {
            printf("GPU Error: Index out of bounds (i=%d, j=%d, k=%d), range=(%d, %d, %d)\n", i, j, k, ran.x, ran.y, ran.z);
            asm("trap;");
        }
    #endif
        return (k * ran.y + j) * ran.x + i;
    }

    __host__ __device__ int id(DimI3 ran, DimI3 di) {
        return id(ran, di.x, di.y, di.z);
    }

    __global__ void acc(DimD3 *acc, const VelArr *aft, const VelArr *bef, const DimI3 *out, int sensors) {
        int idx = blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= sensors) return;

        int vx   = get::id(c_ran.vr.Vx, out[idx].x, out[idx].y, out[idx].z);
        int vxp  = get::id(c_ran.vr.Vx, out[idx].x + 1, out[idx].y, out[idx].z);
        int vy   = get::id(c_ran.vr.Vy, out[idx].x, out[idx].y, out[idx].z);
        int vyp  = get::id(c_ran.vr.Vy, out[idx].x, out[idx].y + 1, out[idx].z);
        int vz   = get::id(c_ran.vr.Vz, out[idx].x, out[idx].y, out[idx].z);
        int vzp  = get::id(c_ran.vr.Vz, out[idx].x, out[idx].y, out[idx].z + 1);
        
        acc[idx].x = ((aft->Vx[vx] - bef->Vx[vx]) + (aft->Vx[vxp] - bef->Vx[vxp])) / (2.0 * c_dif.dt);
        acc[idx].y = ((aft->Vy[vy] - bef->Vy[vy]) + (aft->Vy[vyp] - bef->Vy[vyp])) / (2.0 * c_dif.dt);
        acc[idx].z = ((aft->Vz[vz] - bef->Vz[vz]) + (aft->Vz[vzp] - bef->Vz[vzp])) / (2.0 * c_dif.dt);
    }

    __device__ double atomicAdd_double(double* address, double val) {
        unsigned long long int* address_as_ull = (unsigned long long int*)address;
        unsigned long long int old = *address_as_ull, assumed;

        do {
            assumed = old;
            old = atomicCAS(address_as_ull, assumed,
                            __double_as_longlong(val + __longlong_as_double(assumed)));
        } while (assumed != old);

        return __longlong_as_double(old);
    }

    __global__ void energy(double *e, const SigArr *sa, const TauArr *ta, const StrainArr *ea, const VelArr *va, const MedArr* ma, const Pml pml, int step) {
        extern __shared__ double ssum[];
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        int tid = threadIdx.x + blockDim.x * (threadIdx.y + blockDim.y * threadIdx.z);

        double energy = 0.0;
        int imax_safe = c_ran.sr.Txx.x - pml.pl2.x - 2;
        int jmax_safe = c_ran.sr.Txx.y - pml.pl2.y - 2;
        int kmax_safe = c_ran.sr.Txx.z - pml.pl2.z - 2;
        if (imax_safe < pml.pl1.x || jmax_safe < pml.pl1.y || kmax_safe < pml.pl1.z) {
            return;
        }
        if (pml.pl1.x <= i && i <= imax_safe &&
            pml.pl1.y <= j && j <= jmax_safe &&
            pml.pl1.z <= k && k <= kmax_safe) {
            int idT     = insert::get::id(c_ran.sr.Txx, i, j, k);

            int idTxy   = insert::get::id(c_ran.tr.Txy, i, j, k);
            int idTxyi  = insert::get::id(c_ran.tr.Txy, i + 1, j, k);
            int idTxyj  = insert::get::id(c_ran.tr.Txy, i, j + 1, k);
            int idTxyij = insert::get::id(c_ran.tr.Txy, i + 1, j + 1, k);

            int idTyz   = insert::get::id(c_ran.tr.Tyz, i, j, k);
            int idTyzj  = insert::get::id(c_ran.tr.Tyz, i, j + 1, k);
            int idTyzk  = insert::get::id(c_ran.tr.Tyz, i, j, k + 1);
            int idTyzjk = insert::get::id(c_ran.tr.Tyz, i, j + 1, k + 1);

            int idTzx   = insert::get::id(c_ran.tr.Tzx, i, j, k);
            int idTzxi  = insert::get::id(c_ran.tr.Tzx, i + 1, j, k);
            int idTzxk  = insert::get::id(c_ran.tr.Tzx, i, j, k + 1);
            int idTzxik = insert::get::id(c_ran.tr.Tzx, i + 1, j, k + 1);

            int idVx    = insert::get::id(c_ran.vr.Vx, i, j, k);
            int idVxi   = insert::get::id(c_ran.vr.Vx, i + 1, j, k);
            int idVy    = insert::get::id(c_ran.vr.Vy, i, j, k);
            int idVyj   = insert::get::id(c_ran.vr.Vy, i, j + 1, k);
            int idVz    = insert::get::id(c_ran.vr.Vz, i, j, k);
            int idVzk   = insert::get::id(c_ran.vr.Vz, i, j, k + 1);

            double dx = c_dif.dx;
            double dy = c_dif.dy;
            double dz = c_dif.dz;
            double volume = dx * dy * dz;

            double eps_xx = ea->Exx[idT];
            double eps_yy = ea->Eyy[idT];
            double eps_zz = ea->Ezz[idT];
            double eps_xy = ea->Exy[idT];
            double eps_yz = ea->Eyz[idT];
            double eps_zx = ea->Exz[idT];

            double sigma_xx = sa->Txx[idT];
            double sigma_yy = sa->Tyy[idT];
            double sigma_zz = sa->Tzz[idT];
            double sigma_xy = 0.25 * (ta->Txy[idTxy] + ta->Txy[idTxyi] + ta->Txy[idTxyj] + ta->Txy[idTxyij]);
            double sigma_yz = 0.25 * (ta->Tyz[idTyz] + ta->Tyz[idTyzj] + ta->Tyz[idTyzk] + ta->Tyz[idTyzjk]);
            double sigma_zx = 0.25 * (ta->Tzx[idTzx] + ta->Tzx[idTzxi] + ta->Tzx[idTzxk] + ta->Tzx[idTzxik]);

            double strain_energy = 0.5 * (sigma_xx * eps_xx + sigma_yy * eps_yy + sigma_zz * eps_zz
                                    + 2.0 * (sigma_xy * eps_xy + sigma_yz * eps_yz + sigma_zx * eps_zx));

            double ave_vx = 0.5 * (va->Vx[idVx] + va->Vx[idVxi]);
            double ave_vy = 0.5 * (va->Vy[idVy] + va->Vy[idVyj]);
            double ave_vz = 0.5 * (va->Vz[idVz] + va->Vz[idVzk]);
            double kinetic_energy = 0.5 * ma->rho[idT] * (ave_vx * ave_vx + ave_vy * ave_vy + ave_vz * ave_vz);

            energy = (strain_energy + kinetic_energy) * volume;
        }

        ssum[tid] = energy;
        __syncthreads();
        for (int stride = blockDim.x * blockDim.y * blockDim.z / 2; stride > 0; stride >>= 1) {
            if (tid < stride) ssum[tid] += ssum[tid + stride];
            __syncthreads();
        }
        if (tid == 0) insert::get::atomicAdd_double(&e[step], ssum[0]);
    }
}

namespace structure {
    void dim3(DimI3 *DI, int x, int y, int z) {
        DI->x = x;
        DI->y = y;
        DI->z = z;
    }

    void range(Range *ran, int x, int y, int z) {
        structure::dim3(&ran->sr.Txx, x, y, z);
        structure::dim3(&ran->sr.Tyy, x, y, z);
        structure::dim3(&ran->sr.Tzz, x, y, z);
        structure::dim3(&ran->tr.Txy, x + 1, y + 1, z);
        structure::dim3(&ran->tr.Tyz, x, y + 1, z + 1);
        structure::dim3(&ran->tr.Tzx, x + 1, y, z + 1);
        structure::dim3(&ran->vr.Vx , x + 1, y, z);
        structure::dim3(&ran->vr.Vy , x, y + 1, z);
        structure::dim3(&ran->vr.Vz , x, y, z + 1);
    }

    void medium(Medium *med, int count, const Domain& dom) {
        double Q = 0.0;
        double Q_arr[8] = {1.0, 3.0, 5.0, 10.0, 25.0, 50.0, 75.0, 100.0};
        Q = Q_arr[count - 1];

        for (int mednum = 0; mednum < E_M_END; mednum++) {
            switch (mednum) {
            case E_AIR:
                med[mednum].rho = 1.205;
                med[mednum].K = 1.422e5;
                med[mednum].E = 0.;
                med[mednum].G = 0;
                med[mednum].nu = 0.;
                med[mednum].ramda = med[mednum].K - 2. / 3. * med[mednum].G;
                med[mednum].zeta = 5.;
                if(dom.c_viscous) {
                    med[mednum].gamma = 1.8e-5;
                    med[mednum].chi = 0.;
                } else {
                    med[mednum].gamma = 0.;
                    med[mednum].chi = 0.;
                }
                med[mednum].eta = 0.;
                med[mednum].omega = 0.;
                break;
            case E_CON:
                med[mednum].rho = 2400.;
                med[mednum].E = 2.4e10;
                med[mednum].nu = 0.2;
                med[mednum].G = med[mednum].E / (2. * (1. + med[mednum].nu));
                med[mednum].K = med[mednum].E / (3. * (1. - 2. * med[mednum].nu));
                med[mednum].ramda = med[mednum].E * med[mednum].nu / ((1. + med[mednum].nu) * (1. - 2. * med[mednum].nu));
                med[mednum].zeta = 2.5e4;
                med[mednum].eta = 1 / Q;
                // med[mednum].eta = 0.005;
                med[mednum].omega = 2. * M_PI * dom.ip.freq;
                if(dom.c_viscous) {
                    med[mednum].gamma = med[mednum].eta * med[mednum].G / med[mednum].omega;
                    med[mednum].chi = med[mednum].eta * med[mednum].ramda / med[mednum].omega;
                } else {
                    med[mednum].gamma = 0.;
                    med[mednum].chi = 0.;
                }
                break;
            default:
                break;
            }
        }
    }

    void diff(Diff *dif, Medium *med, Domain dom, stability *st) {
        double minV = sqrt((med[E_AIR].K + 4. / 3. * med[E_AIR].G) / med[E_AIR].rho);
        double maxV = minV;
        for(int i = E_AIR; i < E_M_END; i++){
            double vp = sqrt((med[i].K + 4. / 3. * med[i].G) / med[i].rho);
            double vs = sqrt(med[i].G / med[i].rho);
            if(vs > 0) minV = MIN(vs, minV);
            minV = MIN(vp, minV);
            maxV = MAX(vp, MAX(vs, maxV));
        }
        printf("minV:%le maxV:%le\n", minV, maxV);
        if(dom.cell_mode) dom.cell_size = (minV / dom.ip.freq) / dom.cell_magnification;
        dif->dx = dom.cell_size;
        dif->dy = dom.cell_size;
        dif->dz = dom.cell_size;
        bool c_viscous = dom.c_viscous;
        double C = dom.C;

        double ViscousDiffusion1 = 1.0;
        double ViscousDiffusion2 = 1.0;
        double ViscousDiffusion = 1.0;
        double dt_sun_min = 1e9;
        double omega = 2.0 * M_PI * dom.ip.freq;
        double a_sum = 4.0;
        double dt_elastic = 0.0;
    
        for (int i = E_CON; i < E_M_END; i++) {
            double xi11 = med[i].chi + 2 * med[i].gamma;
            double c11  = med[i].ramda + 2 * med[i].G;
            double V = (med[i].K + 4.0 / 3.0 * med[i].G) / med[i].rho;
            double v = sqrt(V);
            maxV = MAX(v, maxV);
    
            if (c_viscous) {
                double Q = 1.0 / med[i].eta;
                double Q2 = Q * Q;
                double vprime2 = (2 * (Q * Q + 1.0))/((sqrt(Q* Q + 1.0) + Q) * Q) * V;
                double vprime = sqrt(vprime2);

                double a = dif->dx / vprime;
                double b = 4.0 / (3.0 * a_sum) + vprime2 / (Q * Q * omega * omega * dif->dx * dif->dx);
                double c = 1 / (Q * omega);
                double sun_dt = a * sqrt(b) - c;

                dt_sun_min = MIN(dt_sun_min, sun_dt);
            }
    
            if (c_viscous) {
                double vd1 = dif->dx * dif->dx * med[i].rho / (2.0 * dimension * xi11);
                ViscousDiffusion1 = MIN(ViscousDiffusion1, vd1);
                double vd2 = ((-1 * xi11) + sqrt(xi11 * xi11 + c11 * med[i].rho * dif->dx * dif->dx / dimension)) / c11;
                ViscousDiffusion2 = MIN(ViscousDiffusion2, vd2);
                ViscousDiffusion = MIN(ViscousDiffusion1, ViscousDiffusion2);
            }
        }
        dt_elastic = dif->dx / (maxV * sqrt(dimension));
        
        if (c_viscous && ViscousDiffusion1 < dt_elastic) {
            dif->dt = ViscousDiffusion1;
            printf("粘性条件:%le\n", dif->dt);
        } else {
            dif->dt = dt_elastic;
            printf("弾性条件:%le\n", dif->dt);
        };
        st->cfl_elastic = dt_elastic;
        st->cfl_sun = dt_sun_min;
        st->diffusion1 = ViscousDiffusion1;
        st->diffusion2 = ViscousDiffusion2;
        dif->dt = MIN(ViscousDiffusion, dt_elastic);
        dif->dt *= dom.dt_magnification;
    
        // printf("クーラン数: %lf\n", C);
        printf("時間差分:%le\n", dif->dt);
    }
    

    void object(Object *obj, Medium med, Object domobj) {
        obj->med = med;
        structure::dim3(&obj->range, domobj.range.x, domobj.range.y, domobj.range.z);
        structure::dim3(&obj->sp, domobj.sp.x, domobj.sp.y, domobj.sp.z);
    }


    void pml(Pml *pml, Medium *med, Diff dif, const int pml_thickness) {
        structure::dim3(&pml->pl1, pml_thickness, pml_thickness, pml_thickness);
        structure::dim3(&pml->pl2, pml_thickness, pml_thickness, pml_thickness);

        if (pml_thickness <= 0) {
            pml->ta = 0.;
            pml->fm = 0.;
            printf("PML disabled (thickness = 0)\n");
            return;
        }

        pml->ta = 4.;
        pml->fm = 3.574e4;
        double R = 1.e-20;
        double max_coefficient = 0;
        double maxv = 0;
        for(int i = E_CON; i < E_M_END; i++){
            maxv = MAX(sqrt((med[i].K + 4. / 3. * med[i].G) / med[i].rho), maxv);
        }
        max_coefficient = ((maxv * (pml->ta + 1)) / (2. * (double)pml->pl1.x * dif.dx)) * log(1/R);
        pml->fm = MAX(max_coefficient, pml->fm);
        printf("max pml:%le\n", pml->fm);
    }

    void impulse(Impulse *ip, Impulse domip) {
        structure::dim3(&ip->point, (domip.point.x - 1), (domip.point.y - 1), (domip.point.z - 1));
        ip->freq = domip.freq;
        ip->mode = domip.mode;
        ip->kind = domip.kind;
        ip->amplitude = domip.amplitude;
    }
}

namespace medArr {
    void object(MedArr *ma, const Object& obj, const Range& ran) {
        Medium objmed = obj.med;
        DimI3 fin;
        structure::dim3(&fin, (obj.sp.x - 1) + obj.range.x, (obj.sp.y - 1) + obj.range.y, (obj.sp.z - 1) + obj.range.z);

        for(int k = (obj.sp.z - 1); k < fin.z; k++) {
            for(int j = (obj.sp.y - 1); j < fin.y; j++) {
                for(int i = (obj.sp.x - 1); i < fin.x; i++) {
                    int id = insert::get::id(ran.sr.Txx, i, j, k);
                    ma->ramda[id] = objmed.ramda;
                    ma->mu[id]    = objmed.G;
                    ma->c11[id]   = objmed.ramda + 2.0 * objmed.G;
                    ma->rho[id]   = objmed.rho;
                    ma->zetaxx[id] = objmed.zeta;
                    ma->zetaxy[id] = objmed.zeta;
                    ma->zetaxz[id] = objmed.zeta;
                    ma->zetayx[id] = objmed.zeta;
                    ma->zetayy[id] = objmed.zeta;
                    ma->zetayz[id] = objmed.zeta;
                    ma->zetazx[id] = objmed.zeta;
                    ma->zetazy[id] = objmed.zeta;
                    ma->zetazz[id] = objmed.zeta;
                    ma->zetadx[id] = 0.;
                    ma->zetady[id] = 0.;
                    ma->zetadz[id] = 0.;
                    ma->gamma[id]  = objmed.gamma;
                    ma->chi[id]    = objmed.chi;
                    ma->xi11[id]   = objmed.chi + 2.0 * objmed.gamma;
                }
            }
        }
    }

    void pml(MedArr *ma, const Pml& pml, const Range& ran) {
        int plx1 = pml.pl1.x, plx2 = pml.pl2.x;
        int ply1 = pml.pl1.y, ply2 = pml.pl2.y;
        int plz1 = pml.pl1.z, plz2 = pml.pl2.z;
        int Txximax = ran.sr.Txx.x, Txxjmax = ran.sr.Txx.y, Txxkmax = ran.sr.Txx.z;
        double zeta_max = pml.fm;
        double ta = pml.ta;

        if (plx1 <= 0 && plx2 <= 0 && ply1 <= 0 && ply2 <= 0 && plz1 <= 0 && plz2 <= 0) return;
    
        for (int k = 0; k < Txxkmax; k++) {
            for (int j = 0; j < Txxjmax; j++) {
                for (int i = 0; i < plx1; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)plx1 - (double)i) / (double)plx1, ta);
                    ma->zetaxx[idx] += coef;
                    ma->zetaxy[idx] += coef;
                    ma->zetaxz[idx] += coef;
                    ma->zetadx[idx] += ma->zetaxx[idx] / ma->rho[idx];
                }
                for (int i = Txximax - plx2; i < Txximax; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)plx2 - (double)(Txximax - 1 - i)) / (double)plx2, ta);
                    ma->zetaxx[idx] += coef;
                    ma->zetaxy[idx] += coef;
                    ma->zetaxz[idx] += coef;
                    ma->zetadx[idx] += ma->zetaxx[idx] / ma->rho[idx];
                }
            }
        }
    
        for (int k = 0; k < Txxkmax; k++) {
            for (int j = 0; j < ply1; j++) {
                for (int i = 0; i < Txximax; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)ply1 - (double)j) / (double)ply1, ta);
                    ma->zetayx[idx] += coef;
                    ma->zetayy[idx] += coef;
                    ma->zetayz[idx] += coef;
                    ma->zetady[idx] += ma->zetayx[idx] / ma->rho[idx];
                }
            }
            for (int j = Txxjmax - ply2; j < Txxjmax; j++) {
                for (int i = 0; i < Txximax; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)ply2 - (double)(Txxjmax - 1 - j)) / (double)ply2, ta);
                    ma->zetayx[idx] += coef;
                    ma->zetayy[idx] += coef;
                    ma->zetayz[idx] += coef;
                    ma->zetady[idx] += ma->zetayx[idx] / ma->rho[idx];
                }
            }
        }

        for (int k = 0; k < plz1; k++) {
            for (int j = 0; j < Txxjmax; j++) {
                for (int i = 0; i < Txximax; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)plz1 - (double)k) / (double)plz1, ta);
                    ma->zetazx[idx] += coef;
                    ma->zetazy[idx] += coef;
                    ma->zetazz[idx] += coef;
                    ma->zetadz[idx] += ma->zetazx[idx] / ma->rho[idx];
                }
            }
        }
        for (int k = Txxkmax - plz2; k < Txxkmax; k++) {
            for (int j = 0; j < Txxjmax; j++) {
                for (int i = 0; i < Txximax; i++) {
                    int idx = insert::get::id(ran.sr.Txx, i, j, k);
                    double coef = zeta_max * pow(((double)plz2 - (double)(Txxkmax - 1 - k)) / (double)plz2, ta);
                    ma->zetazx[idx] += coef;
                    ma->zetazy[idx] += coef;
                    ma->zetazz[idx] += coef;
                    ma->zetadz[idx] += ma->zetazx[idx] / ma->rho[idx];
                }
            }
        }
    }
}
}
