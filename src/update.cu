#include <stdlib.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <math.h>

#include "../header/struct.h"
#include "../header/update.h"
#include "../header/insert.h"

namespace update {
__global__ void createImpulse(
    ImpulseArr *ipa,
    const Impulse ip,
    const MedArr* ma,
    const int t
) {
    int idT = insert::get::id(c_ran.sr.Txx, ip.point.x, ip.point.y, ip.point.z);

    int idVx   = insert::get::id(c_ran.vr.Vx, ip.point.x, ip.point.y, ip.point.z);
    int idVxp  = insert::get::id(c_ran.vr.Vx, ip.point.x + 1, ip.point.y, ip.point.z);
    int idVy   = insert::get::id(c_ran.vr.Vy, ip.point.x, ip.point.y, ip.point.z);
    int idVyp  = insert::get::id(c_ran.vr.Vy, ip.point.x, ip.point.y + 1, ip.point.z);
    int idVz   = insert::get::id(c_ran.vr.Vz, ip.point.x, ip.point.y, ip.point.z);
    int idVzp  = insert::get::id(c_ran.vr.Vz, ip.point.x, ip.point.y, ip.point.z + 1);

    double tt = (double)t * c_dif.dt;
    double t0 = 1.0 / ip.freq;
    double pi2f2 = M_PI * M_PI * ip.freq * ip.freq;
    double ricker = ip.amplitude * (1.0 - 2.0 * pi2f2 * (tt - t0) * (tt - t0)) * exp(-pi2f2 * (tt - t0) * (tt - t0));
    double volume = c_dif.dx * c_dif.dy * c_dif.dz;

    if (ip.kind == E_T) {
        if (ip.mode == E_SINE) {
            ipa->aftforcex[idT] = ip.amplitude * sin(2. * M_PI * ip.freq * tt) * 0.5;
            ipa->aftforcey[idT] = 0;
            ipa->aftforcez[idT] = 0;
        } else if (ip.mode == E_RCOS) {
            if (tt < 1. / ip.freq) {
                ipa->aftforcex[idT] = ip.amplitude * (1. - cos(2. * M_PI * ip.freq * tt)) * 0.5;
            } else {
                ipa->aftforcex[idT] = 0;
            }
            ipa->aftforcey[idT] = 0;
            ipa->aftforcez[idT] = 0;
        } else if (ip.mode == E_RICKER) {
            if (tt < 2. * t0) {
                ipa->aftforcex[idT] = ricker;
                ipa->aftforcey[idT] = 0;
                ipa->aftforcez[idT] = 0;
            } else {
                ipa->aftforcex[idT] = 0;
                ipa->aftforcey[idT] = 0;
                ipa->aftforcez[idT] = 0;
            }
        } else {
            ipa->aftforcex[idT] = 0;
            ipa->aftforcey[idT] = 0;
            ipa->aftforcez[idT] = 0;
        }
    } else if (ip.kind == E_V) {
        double scale = c_dif.dt / (ma->rho[idT] * volume);
        if (ip.mode == E_SINE) {
            double sine = ip.amplitude * sin(2. * M_PI * ip.freq * tt) * 0.5;
            double acc = sine * scale;
            ipa->aftVx[idVx]  = acc;
            ipa->aftVx[idVxp] = acc;
            ipa->aftVy[idVy]  = 0;
            ipa->aftVy[idVyp] = 0;
            ipa->aftVz[idVz]  = 0;
            ipa->aftVz[idVzp] = 0;
        } else if (ip.mode == E_RCOS) {
            if (tt < 1. / ip.freq) {
                double rcos = ip.amplitude * (1. - cos(2. * M_PI * ip.freq * tt)) * 0.5;
                double acc = rcos * scale;
                ipa->aftVx[idVx]  = acc;
                ipa->aftVx[idVxp] = acc;
                ipa->aftVy[idVy]  = 0;
                ipa->aftVy[idVyp] = 0;
                ipa->aftVz[idVz]  = 0;
                ipa->aftVz[idVzp] = 0;
            } else {
                ipa->aftVx[idVx]  = 0;
                ipa->aftVx[idVxp] = 0;
                ipa->aftVy[idVy]  = 0;
                ipa->aftVy[idVyp] = 0;
                ipa->aftVz[idVz]  = 0;
                ipa->aftVz[idVzp] = 0;
            }
        } else if (ip.mode == E_RICKER) {
            if (tt < 2. * t0) {
                double acc_force = ricker * scale;
                ipa->aftVx[idVx]  = acc_force * 0.5;
                ipa->aftVx[idVxp] = acc_force * 0.5;
                ipa->aftVy[idVy]  = 0;
                ipa->aftVy[idVyp] = 0;
                ipa->aftVz[idVz]  = 0;
                ipa->aftVz[idVzp] = 0;
            } else {
                ipa->aftVx[idVx]  = 0;
                ipa->aftVx[idVxp] = 0;
                ipa->aftVy[idVy]  = 0;
                ipa->aftVy[idVyp] = 0;
                ipa->aftVz[idVz]  = 0;
                ipa->aftVz[idVzp] = 0;
            }
        } else {
            ipa->aftVx[idVx]  = 0;
            ipa->aftVx[idVxp] = 0;
            ipa->aftVy[idVy]  = 0;
            ipa->aftVy[idVyp] = 0;
            ipa->aftVz[idVz]  = 0;
            ipa->aftVz[idVzp] = 0;
        }
    } else {
        ipa->aftforcex[idT] = 0;
        ipa->aftforcey[idT] = 0;
        ipa->aftforcez[idT] = 0;
        ipa->aftVx[idVx] = 0;
        ipa->aftVx[idVxp] = 0;
        ipa->aftVy[idVy] = 0;
        ipa->aftVy[idVyp] = 0;
        ipa->aftVz[idVz] = 0;
        ipa->aftVz[idVzp] = 0;
    }
}

namespace stress {
    __global__ void Txx(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    );

    __global__ void Tyy(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    );

    __global__ void Tzz(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    );

    __global__ void Txx(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if ((i < 0 || c_ran.sr.Txx.x <= i) || (j < 0 || c_ran.sr.Txx.y <= j) || (k < 0 || c_ran.sr.Txx.z <= k)) return;

        int idt   = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idvx  = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idvxi = insert::get::id(c_ran.vr.Vx , i + 1, j, k);
        int idvy  = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idvyj = insert::get::id(c_ran.vr.Vy , i, j + 1, k);
        int idvz  = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idvzk = insert::get::id(c_ran.vr.Vz , i, j, k + 1);

        aftsig->Txxx[idt] = (2. - ma->zetadx[idt] * c_dif.dt) / (2. + ma->zetadx[idt] * c_dif.dt) * befsig->Txxx[idt]
                            + 2. * (c_dif.dt * ma->c11[idt] + ma->xi11[idt]) / (2. + ma->zetadx[idt] * c_dif.dt) * (aftvel->Vx[idvxi] - aftvel->Vx[idvx]) / c_dif.dx
                            - 2. * ma->xi11[idt] / (2. + ma->zetadx[idt] * c_dif.dt) * (befvel->Vx[idvxi] - befvel->Vx[idvx]) / c_dif.dx;

        aftsig->Txxy[idt] = (2. - ma->zetady[idt] * c_dif.dt) / (2. + ma->zetady[idt] * c_dif.dt) * befsig->Txxy[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetady[idt] * c_dif.dt) * (aftvel->Vy[idvyj] - aftvel->Vy[idvy]) / c_dif.dy
                            - 2. * ma->chi[idt] / (2. + ma->zetady[idt] * c_dif.dt) * (befvel->Vy[idvyj] - befvel->Vy[idvy]) / c_dif.dy;

        aftsig->Txxz[idt] = (2. - ma->zetadz[idt] * c_dif.dt) / (2. + ma->zetadz[idt] * c_dif.dt) * befsig->Txxz[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetadz[idt] * c_dif.dt) * (aftvel->Vz[idvzk] - aftvel->Vz[idvz]) / c_dif.dz
                            - 2. * ma->chi[idt] / (2. + ma->zetadz[idt] * c_dif.dt) * (befvel->Vz[idvzk] - befvel->Vz[idvz]) / c_dif.dz;

        double ipaTxx = (ipa->aftforcex[idt] - ipa->befforcex[idt]) / (c_dif.dx * c_dif.dy * c_dif.dz);
        aftsig->Txx[idt] = aftsig->Txxx[idt] + aftsig->Txxy[idt] + aftsig->Txxz[idt] + ipaTxx;
    }   

    __global__ void Tyy(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if ((i < 0 || c_ran.sr.Tyy.x <= i) || (j < 0 || c_ran.sr.Tyy.y <= j) || (k < 0 || c_ran.sr.Tyy.z <= k)) return;
    
        int idt    = insert::get::id(c_ran.sr.Tyy, i, j, k);
        int idvx   = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idvxi  = insert::get::id(c_ran.vr.Vx , i + 1, j, k);
        int idvy   = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idvyj  = insert::get::id(c_ran.vr.Vy , i, j + 1, k);
        int idvz   = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idvzk  = insert::get::id(c_ran.vr.Vz , i, j, k + 1);
    
        aftsig->Tyyx[idt] = (2. - ma->zetadx[idt] * c_dif.dt) / (2. + ma->zetadx[idt] * c_dif.dt) * befsig->Tyyx[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetadx[idt] * c_dif.dt) * (aftvel->Vx[idvxi] - aftvel->Vx[idvx]) / c_dif.dx
                            - 2. * ma->chi[idt] / (2. + ma->zetadx[idt] * c_dif.dt) * (befvel->Vx[idvxi] - befvel->Vx[idvx]) / c_dif.dx;
    
        aftsig->Tyyy[idt] = (2. - ma->zetady[idt] * c_dif.dt) / (2. + ma->zetady[idt] * c_dif.dt) * befsig->Tyyy[idt]
                            + 2. * (c_dif.dt * ma->c11[idt] + ma->xi11[idt]) / (2. + ma->zetady[idt] * c_dif.dt) * (aftvel->Vy[idvyj] - aftvel->Vy[idvy]) / c_dif.dy
                            - 2. * ma->xi11[idt] / (2. + ma->zetady[idt] * c_dif.dt) * (befvel->Vy[idvyj] - befvel->Vy[idvy]) / c_dif.dy;

        aftsig->Tyyz[idt] = (2. - ma->zetadz[idt] * c_dif.dt) / (2. + ma->zetadz[idt] * c_dif.dt) * befsig->Tyyz[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetadz[idt] * c_dif.dt) * (aftvel->Vz[idvzk] - aftvel->Vz[idvz]) / c_dif.dz
                            - 2. * ma->chi[idt] / (2. + ma->zetadz[idt] * c_dif.dt) * (befvel->Vz[idvzk] - befvel->Vz[idvz]) / c_dif.dz;
    
        double ipaTyy = (ipa->aftforcey[idt] - ipa->befforcey[idt]) / (c_dif.dx * c_dif.dy * c_dif.dz);
        aftsig->Tyy[idt] = aftsig->Tyyx[idt] + aftsig->Tyyy[idt] + aftsig->Tyyz[idt] + ipaTyy;
    }

    __global__ void Tzz(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const ImpulseArr* ipa,
        const int amplitude
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if ((i < 0 || c_ran.sr.Tzz.x <= i) || (j < 0 || c_ran.sr.Tzz.y <= j) || (k < 0 || c_ran.sr.Tzz.z <= k)) return;
    
        int idt    = insert::get::id(c_ran.sr.Tzz, i, j, k);
        int idvx   = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idvxi  = insert::get::id(c_ran.vr.Vx , i + 1, j, k);
        int idvy   = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idvyj  = insert::get::id(c_ran.vr.Vy , i, j + 1, k);
        int idvz   = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idvzk  = insert::get::id(c_ran.vr.Vz , i, j, k + 1);
    
        aftsig->Tzzx[idt] = (2. - ma->zetadx[idt] * c_dif.dt) / (2. + ma->zetadx[idt] * c_dif.dt) * befsig->Tzzx[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetadx[idt] * c_dif.dt) * (aftvel->Vx[idvxi] - aftvel->Vx[idvx]) / c_dif.dx
                            - 2. * ma->chi[idt] / (2. + ma->zetadx[idt] * c_dif.dt) * (befvel->Vx[idvxi] - befvel->Vx[idvx]) / c_dif.dx;
    
        aftsig->Tzzy[idt] = (2. - ma->zetady[idt] * c_dif.dt) / (2. + ma->zetady[idt] * c_dif.dt) * befsig->Tzzy[idt]
                            + 2. * (c_dif.dt * ma->ramda[idt] + ma->chi[idt]) / (2. + ma->zetady[idt] * c_dif.dt) * (aftvel->Vy[idvyj] - aftvel->Vy[idvy]) / c_dif.dy
                            - 2. * ma->chi[idt] / (2. + ma->zetady[idt] * c_dif.dt) * (befvel->Vy[idvyj] - befvel->Vy[idvy]) / c_dif.dy;

        aftsig->Tzzz[idt] = (2. - ma->zetadz[idt] * c_dif.dt) / (2. + ma->zetadz[idt] * c_dif.dt) * befsig->Tzzz[idt]
                            + 2. * (c_dif.dt * ma->c11[idt] + ma->xi11[idt]) / (2. + ma->zetadz[idt] * c_dif.dt) * (aftvel->Vz[idvzk] - aftvel->Vz[idvz]) / c_dif.dz
                            - 2. * ma->xi11[idt] / (2. + ma->zetadz[idt] * c_dif.dt) * (befvel->Vz[idvzk] - befvel->Vz[idvz]) / c_dif.dz;
    
        double ipaTzz = (ipa->aftforcez[idt] - ipa->befforcez[idt]) / (c_dif.dx * c_dif.dy * c_dif.dz);
        aftsig->Tzz[idt] = aftsig->Tzzx[idt] + aftsig->Tzzy[idt] + aftsig->Tzzz[idt] + ipaTzz;
    }
    
    void Sig(
        SigArr *aftsig,
        SigFrag *frag,
        const SigArr* befsig,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const Range& ran,
        const ImpulseArr* ipa,
        const int amplitude,
        cudaStream_t stream[dimension]
    ) {
        dim3 blk(BLOCK_X, BLOCK_Y, BLOCK_Z);
        dim3 grd((ran.sr.Txx.x + blk.x - 1) / blk.x,
                 (ran.sr.Txx.y + blk.y - 1) / blk.y,
                 (ran.sr.Txx.z + blk.z - 1) / blk.z);

        stress::Txx<<<grd, blk, 0, stream[0]>>>(aftsig, frag, befsig, aftvel, befvel, ma, ipa, amplitude);
        stress::Tyy<<<grd, blk, 0, stream[1]>>>(aftsig, frag, befsig, aftvel, befvel, ma, ipa, amplitude);
        stress::Tzz<<<grd, blk, 0, stream[2]>>>(aftsig, frag, befsig, aftvel, befvel, ma, ipa, amplitude);

    }
}

namespace shear {
    __global__ void Txy(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    );

    __global__ void Tyz(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    );

    __global__ void Tzx(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    );

    __global__ void Txy(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
        int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if((0 >= i || (c_ran.tr.Txy.x - 1) <= i) || (0 >= j || (c_ran.tr.Txy.y - 1) <= j) || k < 0 || k >= c_ran.tr.Txy.z) return;

        int idtxy = insert::get::id(c_ran.tr.Txy, i, j, k);
        int idt   = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idti  = insert::get::id(c_ran.sr.Txx, i - 1, j, k);
        int idtj  = insert::get::id(c_ran.sr.Txx, i, j - 1, k);
        int idtij = insert::get::id(c_ran.sr.Txx, i - 1, j - 1, k);
        int idvx  = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idvxj = insert::get::id(c_ran.vr.Vx , i, j - 1, k);
        int idvy  = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idvyi = insert::get::id(c_ran.vr.Vy , i - 1, j, k);

        auto hmean4 = [](double a, double b, double c, double d) {
            if(a == 0 || b == 0 || c == 0 || d == 0) return 0.0;
            double sum = 1.0/a + 1.0/b + 1.0/c + 1.0/d;
            return 4.0 / sum;
        };

        double Hzetadx = hmean4(ma->zetadx[idt], ma->zetadx[idti], ma->zetadx[idtj], ma->zetadx[idtij]);
        double Hzetady = hmean4(ma->zetady[idt], ma->zetady[idti], ma->zetady[idtj], ma->zetady[idtij]);
        double Hmu     = hmean4(ma->mu    [idt], ma->mu    [idti], ma->mu    [idtj], ma->mu    [idtij]);
        double Hgamma  = hmean4(ma->gamma [idt], ma->gamma [idti], ma->gamma [idtj], ma->gamma [idtij]);

        afttau->Txyx[idtxy] = (2. - Hzetadx * c_dif.dt) / (2. + Hzetadx * c_dif.dt) * beftau->Txyx[idtxy]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetadx * c_dif.dt) * (aftvel->Vy[idvy] - aftvel->Vy[idvyi]) / c_dif.dx
                            - 2. * Hgamma / (2. + Hzetadx * c_dif.dt) * (befvel->Vy[idvy] - befvel->Vy[idvyi]) / c_dif.dx;
                        
        afttau->Txyy[idtxy] = (2. - Hzetady * c_dif.dt) / (2. + Hzetady * c_dif.dt) * beftau->Txyy[idtxy]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetady * c_dif.dt) * (aftvel->Vx[idvx] - aftvel->Vx[idvxj]) / c_dif.dy
                            - 2. * Hgamma / (2. + Hzetady * c_dif.dt) * (befvel->Vx[idvx] - befvel->Vx[idvxj]) / c_dif.dy;

        afttau->Txy[idtxy] = afttau->Txyx[idtxy] + afttau->Txyy[idtxy];
    }

    __global__ void Tyz(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y + 1;
        int k = blockIdx.z * blockDim.z + threadIdx.z + 1;
        if(i < 0 || i >= c_ran.tr.Tyz.x || (0 >= j || (c_ran.tr.Tyz.y - 1) <= j) || (0 >= k || (c_ran.tr.Tyz.z - 1) <= k)) return;

        int idtyz = insert::get::id(c_ran.tr.Tyz, i, j, k);
        int idt   = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idtj  = insert::get::id(c_ran.sr.Txx, i, j - 1, k);
        int idtk  = insert::get::id(c_ran.sr.Txx, i, j, k - 1);
        int idtjk = insert::get::id(c_ran.sr.Txx, i, j - 1, k - 1);
        int idvy  = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idvyk = insert::get::id(c_ran.vr.Vy , i, j, k - 1);
        int idvz  = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idvzj = insert::get::id(c_ran.vr.Vz , i, j - 1, k);

        auto hmean4 = [](double a, double b, double c, double d) {
            if(a == 0 || b == 0 || c == 0 || d == 0) return 0.0;
            double sum = 1.0/a + 1.0/b + 1.0/c + 1.0/d;
            return 4.0 / sum;
        };

        double Hzetady = hmean4(ma->zetady[idt], ma->zetady[idtj], ma->zetady[idtk], ma->zetady[idtjk]);
        double Hzetadz = hmean4(ma->zetadz[idt], ma->zetadz[idtj], ma->zetadz[idtk], ma->zetadz[idtjk]);
        double Hmu     = hmean4(ma->mu    [idt], ma->mu    [idtj], ma->mu    [idtk], ma->mu    [idtjk]);
        double Hgamma  = hmean4(ma->gamma [idt], ma->gamma [idtj], ma->gamma [idtk], ma->gamma [idtjk]);

        afttau->Tyzy[idtyz] = (2. - Hzetady * c_dif.dt) / (2. + Hzetady * c_dif.dt) * beftau->Tyzy[idtyz]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetady * c_dif.dt) * (aftvel->Vz[idvz] - aftvel->Vz[idvzj]) / c_dif.dy
                            - 2. * Hgamma / (2. + Hzetady * c_dif.dt) * (befvel->Vz[idvz] - befvel->Vz[idvzj]) / c_dif.dy;
                        
        afttau->Tyzz[idtyz] = (2. - Hzetadz * c_dif.dt) / (2. + Hzetadz * c_dif.dt) * beftau->Tyzz[idtyz]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetadz * c_dif.dt) * (aftvel->Vy[idvy] - aftvel->Vy[idvyk]) / c_dif.dz
                            - 2. * Hgamma / (2. + Hzetadz * c_dif.dt) * (befvel->Vy[idvy] - befvel->Vy[idvyk]) / c_dif.dz;

        afttau->Tyz[idtyz] = afttau->Tyzy[idtyz] + afttau->Tyzz[idtyz];
    }

    __global__ void Tzx(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x + 1;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z + 1;
        if((0 >= i || (c_ran.tr.Tzx.x - 1) <= i) || j < 0 || j >= c_ran.tr.Tzx.y || (0 >= k || (c_ran.tr.Tzx.z - 1) <= k)) return;

        int idtzx = insert::get::id(c_ran.tr.Tzx, i, j, k);
        int idt   = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idti  = insert::get::id(c_ran.sr.Txx, i - 1, j, k);
        int idtk  = insert::get::id(c_ran.sr.Txx, i, j, k - 1);
        int idtik = insert::get::id(c_ran.sr.Txx, i - 1, j, k - 1);
        int idvx  = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idvxk = insert::get::id(c_ran.vr.Vx , i, j, k - 1);
        int idvz  = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idvzi = insert::get::id(c_ran.vr.Vz , i - 1, j, k);

        auto hmean4 = [](double a, double b, double c, double d) {
            if(a == 0 || b == 0 || c == 0 || d == 0) return 0.0;
            double sum = 1.0/a + 1.0/b + 1.0/c + 1.0/d;
            return 4.0 / sum;
        };

        double Hzetadx = hmean4(ma->zetadx[idt], ma->zetadx[idti], ma->zetadx[idtk], ma->zetadx[idtik]);
        double Hzetadz = hmean4(ma->zetadz[idt], ma->zetadz[idti], ma->zetadz[idtk], ma->zetadz[idtik]);
        double Hmu     = hmean4(ma->mu    [idt], ma->mu    [idti], ma->mu    [idtk], ma->mu    [idtik]);
        double Hgamma  = hmean4(ma->gamma [idt], ma->gamma [idti], ma->gamma [idtk], ma->gamma [idtik]);

        afttau->Tzxx[idtzx] = (2. - Hzetadx * c_dif.dt) / (2. + Hzetadx * c_dif.dt) * beftau->Tzxx[idtzx]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetadx * c_dif.dt) * (aftvel->Vz[idvz] - aftvel->Vz[idvzi]) / c_dif.dx
                            - 2. * Hgamma / (2. + Hzetadx * c_dif.dt) * (befvel->Vz[idvz] - befvel->Vz[idvzi]) / c_dif.dx;
                        
        afttau->Tzxz[idtzx] = (2. - Hzetadz * c_dif.dt) / (2. + Hzetadz * c_dif.dt) * beftau->Tzxz[idtzx]
                            + 2. * (Hmu * c_dif.dt + Hgamma) / (2. + Hzetadz * c_dif.dt) * (aftvel->Vx[idvx] - aftvel->Vx[idvxk]) / c_dif.dz
                            - 2. * Hgamma / (2. + Hzetadz * c_dif.dt) * (befvel->Vx[idvx] - befvel->Vx[idvxk]) / c_dif.dz;

        afttau->Tzx[idtzx] = afttau->Tzxx[idtzx] + afttau->Tzxz[idtzx];
    }

    void Tau(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const Range& ran,   
        cudaStream_t stream[dimension]
    ) {
        dim3 blk(BLOCK_X, BLOCK_Y, BLOCK_Z);
        dim3 grdTxy((ran.tr.Txy.x + blk.x - 1) / blk.x,
                    (ran.tr.Txy.y + blk.y - 1) / blk.y,
                    (ran.tr.Txy.z + blk.z - 1) / blk.z);
        dim3 grdTyz((ran.tr.Tyz.x + blk.x - 1) / blk.x,
                    (ran.tr.Tyz.y + blk.y - 1) / blk.y,
                    (ran.tr.Tyz.z + blk.z - 1) / blk.z);
        dim3 grdTzx((ran.tr.Tzx.x + blk.x - 1) / blk.x,
                    (ran.tr.Tzx.y + blk.y - 1) / blk.y,
                    (ran.tr.Tzx.z + blk.z - 1) / blk.z);

        shear::Txy<<<grdTxy, blk, 0, stream[0]>>>(afttau, beftau, aftvel, befvel, ma);
        shear::Tyz<<<grdTyz, blk, 0, stream[1]>>>(afttau, beftau, aftvel, befvel, ma);
        shear::Tzx<<<grdTzx, blk, 0, stream[2]>>>(afttau, beftau, aftvel, befvel, ma);
    }
}

namespace velocity {
    __global__ void Vx(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    );
    
    __global__ void Vy(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    );

    __global__ void Vz(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    );

    __global__ void Vx(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        
        if ((0 >= i || i >= (c_ran.vr.Vx.x - 1)) || (0 > j || j >= c_ran.vr.Vx.y) || (0 > k || k >= c_ran.vr.Vx.z)) return;
    
        int idvx     = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idt      = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idti     = insert::get::id(c_ran.sr.Txx, i - 1, j, k);
        int idtxy    = insert::get::id(c_ran.tr.Txy, i, j, k);
        int idtxyj   = insert::get::id(c_ran.tr.Txy, i, j + 1, k);
        int idtzx    = insert::get::id(c_ran.tr.Tzx, i, j, k);
        int idtzxk   = insert::get::id(c_ran.tr.Tzx, i, j, k + 1);
    
        double Azetaxx = (ma->zetaxx[idt] + ma->zetaxx[idti]) / 2.0;
        double Azetaxy = (ma->zetaxy[idt] + ma->zetaxy[idti]) / 2.0;
        double Azetaxz = (ma->zetaxz[idt] + ma->zetaxz[idti]) / 2.0;
        double Arho    = (ma->rho[idt]    + ma->rho[idti]) / 2.0;
    
        aftvel->Vxx[idvx] = (2. * Arho - Azetaxx * c_dif.dt) / (2. * Arho + Azetaxx * c_dif.dt) * befvel->Vxx[idvx]
                            + 2. * c_dif.dt / (2. * Arho + Azetaxx * c_dif.dt) * (befsig->Txx[idt] - befsig->Txx[idti]) / c_dif.dx;
    
        aftvel->Vxy[idvx] = (2. * Arho - Azetaxy * c_dif.dt) / (2. * Arho + Azetaxy * c_dif.dt) * befvel->Vxy[idvx]
                            + 2. * c_dif.dt / (2. * Arho + Azetaxy * c_dif.dt) * (beftau->Txy[idtxyj] - beftau->Txy[idtxy]) / c_dif.dy;

        aftvel->Vxz[idvx] = (2. * Arho - Azetaxz * c_dif.dt) / (2. * Arho + Azetaxz * c_dif.dt) * befvel->Vxz[idvx]
                            + 2. * c_dif.dt / (2. * Arho + Azetaxz * c_dif.dt) * (beftau->Tzx[idtzxk] - beftau->Tzx[idtzx]) / c_dif.dz;
    
        double ipaVx = 2. * c_dif.dt / (2. * Arho + Azetaxx * c_dif.dt) * (ipa->aftVx[idvx] - ipa->befVx[idvx]);
        aftvel->Vx[idvx] = aftvel->Vxx[idvx] + aftvel->Vxy[idvx] + aftvel->Vxz[idvx] + ipaVx;

    }

    __global__ void Vy(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if ((0 > i || i >= c_ran.vr.Vy.x) || (0 >= j || j >= (c_ran.vr.Vy.y - 1)) || (0 > k || k >= c_ran.vr.Vy.z)) return;
    
        int idvy    = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idt     = insert::get::id(c_ran.sr.Tyy, i, j, k);
        int idtj    = insert::get::id(c_ran.sr.Tyy, i, j - 1, k);
        int idtxy   = insert::get::id(c_ran.tr.Txy, i, j, k);
        int idtxyi  = insert::get::id(c_ran.tr.Txy, i + 1, j, k);
        int idtyz   = insert::get::id(c_ran.tr.Tyz, i, j, k);
        int idtyzk  = insert::get::id(c_ran.tr.Tyz, i, j, k + 1);
    
        double Azetayx = (ma->zetayx[idt] + ma->zetayx[idtj]) / 2.0;
        double Azetayy = (ma->zetayy[idt] + ma->zetayy[idtj]) / 2.0;
        double Azetayz = (ma->zetayz[idt] + ma->zetayz[idtj]) / 2.0;
        double Arho    = (ma->rho[idt]     + ma->rho[idtj]) / 2.0;
    
        aftvel->Vyx[idvy] = (2. * Arho - Azetayx * c_dif.dt) / (2. * Arho + Azetayx * c_dif.dt) * befvel->Vyx[idvy]
                            + 2. * c_dif.dt / (2. * Arho + Azetayx * c_dif.dt) * (beftau->Txy[idtxyi] - beftau->Txy[idtxy]) / c_dif.dx;
    
        aftvel->Vyy[idvy] = (2. * Arho - Azetayy * c_dif.dt) / (2. * Arho + Azetayy * c_dif.dt) * befvel->Vyy[idvy]
                            + 2. * c_dif.dt / (2. * Arho + Azetayy * c_dif.dt) * (befsig->Tyy[idt] - befsig->Tyy[idtj]) / c_dif.dy;

        aftvel->Vyz[idvy] = (2. * Arho - Azetayz * c_dif.dt) / (2. * Arho + Azetayz * c_dif.dt) * befvel->Vyz[idvy]
                            + 2. * c_dif.dt / (2. * Arho + Azetayz * c_dif.dt) * (beftau->Tyz[idtyzk] - beftau->Tyz[idtyz]) / c_dif.dz;
    
        double ipaVy = 2. * c_dif.dt / (2. * Arho + Azetayy * c_dif.dt) * (ipa->aftVy[idvy] - ipa->befVy[idvy]);
        aftvel->Vy[idvy] = aftvel->Vyx[idvy] + aftvel->Vyy[idvy] + aftvel->Vyz[idvy] + ipaVy;
    }

    __global__ void Vz(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const ImpulseArr* ipa
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;
        if ((0 > i || i >= c_ran.vr.Vz.x) || (0 > j || j >= c_ran.vr.Vz.y) || (0 >= k || k >= (c_ran.vr.Vz.z - 1))) return;
    
        int idvz    = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idt     = insert::get::id(c_ran.sr.Tzz, i, j, k);
        int idtk    = insert::get::id(c_ran.sr.Tzz, i, j, k - 1);
        int idtzx   = insert::get::id(c_ran.tr.Tzx, i, j, k);
        int idtzxi  = insert::get::id(c_ran.tr.Tzx, i + 1, j, k);
        int idtyz   = insert::get::id(c_ran.tr.Tyz, i, j, k);
        int idtyzj  = insert::get::id(c_ran.tr.Tyz, i, j + 1, k);
    
        double Azetazx = (ma->zetazx[idt] + ma->zetazx[idtk]) / 2.0;
        double Azetazy = (ma->zetazy[idt] + ma->zetazy[idtk]) / 2.0;
        double Azetazz = (ma->zetazz[idt] + ma->zetazz[idtk]) / 2.0;
        double Arho    = (ma->rho[idt]     + ma->rho[idtk]) / 2.0;
    
        aftvel->Vzx[idvz] = (2. * Arho - Azetazx * c_dif.dt) / (2. * Arho + Azetazx * c_dif.dt) * befvel->Vzx[idvz]
                            + 2. * c_dif.dt / (2. * Arho + Azetazx * c_dif.dt) * (beftau->Tzx[idtzxi] - beftau->Tzx[idtzx]) / c_dif.dx;
    
        aftvel->Vzy[idvz] = (2. * Arho - Azetazy * c_dif.dt) / (2. * Arho + Azetazy * c_dif.dt) * befvel->Vzy[idvz]
                            + 2. * c_dif.dt / (2. * Arho + Azetazy * c_dif.dt) * (beftau->Tyz[idtyzj] - beftau->Tyz[idtyz]) / c_dif.dy;

        aftvel->Vzz[idvz] = (2. * Arho - Azetazz * c_dif.dt) / (2. * Arho + Azetazz * c_dif.dt) * befvel->Vzz[idvz]
                            + 2. * c_dif.dt / (2. * Arho + Azetazz * c_dif.dt) * (befsig->Tzz[idt] - befsig->Tzz[idtk]) / c_dif.dz;
    
        double ipaVz = 2. * c_dif.dt / (2. * Arho + Azetazz * c_dif.dt) * (ipa->aftVz[idvz] - ipa->befVz[idvz]);
        aftvel->Vz[idvz] = aftvel->Vzx[idvz] + aftvel->Vzy[idvz] + aftvel->Vzz[idvz] + ipaVz;
    }
    
    void Vel(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const Range& ran,
        const ImpulseArr* ipa,
        cudaStream_t stream[dimension]
    ) {
        dim3 blk(BLOCK_X, BLOCK_Y, BLOCK_Z);
        dim3 grdVx((ran.vr.Vx.x + blk.x - 1) / blk.x,
                (ran.vr.Vx.y + blk.y - 1) / blk.y,
                (ran.vr.Vx.z + blk.z - 1) / blk.z);
        dim3 grdVy((ran.vr.Vy.x + blk.x - 1) / blk.x,
                (ran.vr.Vy.y + blk.y - 1) / blk.y,
                (ran.vr.Vy.z + blk.z - 1) / blk.z);
        dim3 grdVz((ran.vr.Vz.x + blk.x - 1) / blk.x,
                (ran.vr.Vz.y + blk.y - 1) / blk.y,
                (ran.vr.Vz.z + blk.z - 1) / blk.z);

        velocity::Vx<<<grdVx, blk, 0, stream[0]>>>(aftvel, befvel, befsig, beftau, ma, ipa);
        velocity::Vy<<<grdVy, blk, 0, stream[1]>>>(aftvel, befvel, befsig, beftau, ma, ipa);
        velocity::Vz<<<grdVz, blk, 0, stream[2]>>>(aftvel, befvel, befsig, beftau, ma, ipa);

    }
}

namespace strain {
    __global__ void accumulate(
        StrainArr *ea,
        const VelArr* va,
        const Pml pml
    );

    __global__ void accumulate(
        StrainArr *ea,
        const VelArr* va,
        const Pml pml
    ) {
        int i = blockIdx.x * blockDim.x + threadIdx.x;
        int j = blockIdx.y * blockDim.y + threadIdx.y;
        int k = blockIdx.z * blockDim.z + threadIdx.z;

        int imax_safe = c_ran.sr.Txx.x - pml.pl2.x - 2;
        int jmax_safe = c_ran.sr.Txx.y - pml.pl2.y - 2;
        int kmax_safe = c_ran.sr.Txx.z - pml.pl2.z - 2;
        if (imax_safe < pml.pl1.x || jmax_safe < pml.pl1.y || kmax_safe < pml.pl1.z) return;
        if (!(pml.pl1.x <= i && i <= imax_safe && pml.pl1.y <= j && j <= jmax_safe && pml.pl1.z <= k && k <= kmax_safe)) return;

        int idT   = insert::get::id(c_ran.sr.Txx, i, j, k);
        int idVx  = insert::get::id(c_ran.vr.Vx , i, j, k);
        int idVxi = insert::get::id(c_ran.vr.Vx , i + 1, j, k);
        int idVxj = insert::get::id(c_ran.vr.Vx , i, j + 1, k);
        int idVxk = insert::get::id(c_ran.vr.Vx , i, j, k + 1);
        int idVy  = insert::get::id(c_ran.vr.Vy , i, j, k);
        int idVyi = insert::get::id(c_ran.vr.Vy , i + 1, j, k);
        int idVyj = insert::get::id(c_ran.vr.Vy , i, j + 1, k);
        int idVyk = insert::get::id(c_ran.vr.Vy , i, j, k + 1);
        int idVz  = insert::get::id(c_ran.vr.Vz , i, j, k);
        int idVzi = insert::get::id(c_ran.vr.Vz , i + 1, j, k);
        int idVzj = insert::get::id(c_ran.vr.Vz , i, j + 1, k);
        int idVzk = insert::get::id(c_ran.vr.Vz , i, j, k + 1);

        double d_vx_dx = (va->Vx[idVxi] - va->Vx[idVx]) / c_dif.dx;
        double d_vy_dy = (va->Vy[idVyj] - va->Vy[idVy]) / c_dif.dy;
        double d_vz_dz = (va->Vz[idVzk] - va->Vz[idVz]) / c_dif.dz;
        double d_vx_dy = (va->Vx[idVxj] - va->Vx[idVx]) / c_dif.dy;
        double d_vx_dz = (va->Vx[idVxk] - va->Vx[idVx]) / c_dif.dz;
        double d_vy_dx = (va->Vy[idVyi] - va->Vy[idVy]) / c_dif.dx;
        double d_vy_dz = (va->Vy[idVyk] - va->Vy[idVy]) / c_dif.dz;
        double d_vz_dx = (va->Vz[idVzi] - va->Vz[idVz]) / c_dif.dx;
        double d_vz_dy = (va->Vz[idVzj] - va->Vz[idVz]) / c_dif.dy;

        double dt = c_dif.dt;
        ea->Exx[idT] += d_vx_dx * dt;
        ea->Eyy[idT] += d_vy_dy * dt;
        ea->Ezz[idT] += d_vz_dz * dt;
        ea->Exy[idT] += 0.5 * (d_vx_dy + d_vy_dx) * dt;
        ea->Exz[idT] += 0.5 * (d_vx_dz + d_vz_dx) * dt;
        ea->Eyz[idT] += 0.5 * (d_vy_dz + d_vz_dy) * dt;
    }

    void Strain(
        StrainArr *ea,
        const VelArr* va,
        const Range& ran,
        const Pml pml,
        cudaStream_t stream
    ) {
        dim3 blk(BLOCK_X, BLOCK_Y, BLOCK_Z);
        dim3 grd((ran.sr.Txx.x + blk.x - 1) / blk.x,
                 (ran.sr.Txx.y + blk.y - 1) / blk.y,
                 (ran.sr.Txx.z + blk.z - 1) / blk.z);

        strain::accumulate<<<grd, blk, 0, stream>>>(ea, va, pml);
    }
}

namespace transfer {
    void MedArrHtoD(
        MedArr* ma_d,
        const MedArr* ma_h,
        const int cell
    );

    void accDtoH(DimD3 *acc_h, DimD3 *acc_d, const int sensors);

    void SigArrDtoH(
        SigArr* sig_h,
        SigArr* sig_d,
        const DimI3& ran
    );

    void TauArrDtoH(
        TauArr* tau_h,
        TauArr* tau_d,
        const DimI3& ran
    );

    void VelArrDtoH(
        VelArr* vel_h,
        VelArr* vel_d,
        const DimI3& ran
    );

    void SigArrDtoHPoint(
        SigArr* sig_point,
        SigArr* sig_d,
        const DimI3& ran,
        const DimI3* point,
        const int sensors
    );

    void VelArrDtoHPoint(
        VelArr* vel_point, 
        VelArr* vel_d, 
        const Range ran, 
        const DimI3* point, 
        const int sensors
    );

    void MedArrHtoD(
        MedArr* ma_d,
        const MedArr* ma_h,
        const int cell
    ) {
        MedArr tmp;
        cudaMemcpy(&tmp, ma_d, sizeof(MedArr), cudaMemcpyDeviceToHost);
    
        cudaMemcpy(tmp.ramda,  ma_h->ramda,  cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.mu,     ma_h->mu,     cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.c11,    ma_h->c11,    cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.rho,    ma_h->rho,    cell * sizeof(double), cudaMemcpyHostToDevice);
    
        cudaMemcpy(tmp.zetaxx, ma_h->zetaxx, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetaxy, ma_h->zetaxy, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetaxz, ma_h->zetaxz, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetayx, ma_h->zetayx, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetayy, ma_h->zetayy, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetayz, ma_h->zetayz, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetazx, ma_h->zetazx, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetazy, ma_h->zetazy, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetazz, ma_h->zetazz, cell * sizeof(double), cudaMemcpyHostToDevice);
    
        cudaMemcpy(tmp.gamma,  ma_h->gamma,  cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.chi,    ma_h->chi,    cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.xi11,   ma_h->xi11,   cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetadx, ma_h->zetadx, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetady, ma_h->zetady, cell * sizeof(double), cudaMemcpyHostToDevice);
        cudaMemcpy(tmp.zetadz, ma_h->zetadz, cell * sizeof(double), cudaMemcpyHostToDevice);
    }
    
    void accDtoH(DimD3 *acc_h, DimD3 *acc_d, const int sensors) {
        cudaMemcpy(acc_h, acc_d, sensors * sizeof(DimD3), cudaMemcpyDeviceToHost);
    }

    void SigArrDtoH(SigArr* sig_h, SigArr* sig_d, const DimI3& ran) {
        int cellsig = ran.x * ran.y * ran.z;
        SigArr tmp;
        cudaMemcpy(&tmp, sig_d, sizeof(SigArr), cudaMemcpyDeviceToHost);
        
        cudaMemcpy(sig_h->Txx , tmp.Txx , cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Txxx, tmp.Txxx, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Txxy, tmp.Txxy, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Txxz, tmp.Txxz, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tyy , tmp.Tyy , cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tyyx, tmp.Tyyx, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tyyy, tmp.Tyyy, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tyyz, tmp.Tyyz, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tzz , tmp.Tzz , cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tzzx, tmp.Tzzx, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tzzy, tmp.Tzzy, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(sig_h->Tzzz, tmp.Tzzz, cellsig * sizeof(double), cudaMemcpyDeviceToHost);
    }

    void SigArrDtoHPoint(SigArr* sig_point, SigArr* sig_d, const DimI3& ran, const DimI3* point, const int sensors) {
        SigArr tmp;
        cudaMemcpy(&tmp, sig_d, sizeof(SigArr), cudaMemcpyDeviceToHost);
        for(int i = 0; i < sensors; i++) {
            int id = insert::get::id(ran, point[i].x, point[i].y, point[i].z);
            cudaMemcpy(&sig_point->Txx[i] , &tmp.Txx[id] , sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Txxx[i], &tmp.Txxx[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Txxy[i], &tmp.Txxy[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Txxz[i], &tmp.Txxz[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tyy[i] , &tmp.Tyy[id] , sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tyyx[i], &tmp.Tyyx[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tyyy[i], &tmp.Tyyy[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tyyz[i], &tmp.Tyyz[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tzz[i] , &tmp.Tzz[id] , sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tzzx[i], &tmp.Tzzx[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tzzy[i], &tmp.Tzzy[id], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&sig_point->Tzzz[i], &tmp.Tzzz[id], sizeof(double), cudaMemcpyDeviceToHost);
        }   
    }

    void VelArrDtoHPoint(VelArr* vel_point, VelArr* vel_d, const Range ran, const DimI3* point, const int sensors) {
        VelArr tmp;
        cudaMemcpy(&tmp, vel_d, sizeof(VelArr), cudaMemcpyDeviceToHost);
        for(int i = 0; i < sensors; i++) {
            int idVx = insert::get::id(ran.vr.Vx, point[i].x, point[i].y, point[i].z);
            int idVy = insert::get::id(ran.vr.Vy, point[i].x, point[i].y, point[i].z);
            int idVz = insert::get::id(ran.vr.Vz, point[i].x, point[i].y, point[i].z);

            cudaMemcpy(&vel_point->Vx[i], &tmp.Vx[idVx], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&vel_point->Vy[i], &tmp.Vy[idVy], sizeof(double), cudaMemcpyDeviceToHost);
            cudaMemcpy(&vel_point->Vz[i], &tmp.Vz[idVz], sizeof(double), cudaMemcpyDeviceToHost);
        }   
    }

    void TauArrDtoH(TauArr* tau_h, TauArr* tau_d, const DimI3& ran) {
        int celltau = ran.x * ran.y * ran.z;
        TauArr tmp;
        cudaMemcpy(&tmp, tau_d, sizeof(TauArr), cudaMemcpyDeviceToHost);
        
        cudaMemcpy(tau_h->Txy , tmp.Txy , celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Txyx, tmp.Txyx, celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Txyy, tmp.Txyy, celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tyz , tmp.Tyz , celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tyzy, tmp.Tyzy, celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tyzz, tmp.Tyzz, celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tzx , tmp.Tzx , celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tzxx, tmp.Tzxx, celltau * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(tau_h->Tzxz, tmp.Tzxz, celltau * sizeof(double), cudaMemcpyDeviceToHost);
    }

    void VelArrDtoH(VelArr* vel_h, VelArr* vel_d, const DimI3& ran) {
        int cellvel = ran.x * ran.y * ran.z;
        VelArr tmp;
        cudaMemcpy(&tmp, vel_d, sizeof(VelArr), cudaMemcpyDeviceToHost);
        
        cudaMemcpy(vel_h->Vx , tmp.Vx , cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vxx, tmp.Vxx, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vxy, tmp.Vxy, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vxz, tmp.Vxz, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vy , tmp.Vy , cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vyx, tmp.Vyx, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vyy, tmp.Vyy, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vyz, tmp.Vyz, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vz , tmp.Vz , cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vzx, tmp.Vzx, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vzy, tmp.Vzy, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(vel_h->Vzz, tmp.Vzz, cellvel * sizeof(double), cudaMemcpyDeviceToHost);
    }
}

}
