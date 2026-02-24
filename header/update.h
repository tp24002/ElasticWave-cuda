#pragma once

#include "./struct.h"

__constant__ extern Diff c_dif;
__constant__ extern Range c_ran;

namespace update {
// ---------------------------------------------
// Impulse
// ---------------------------------------------
__global__ void createImpulse(
    ImpulseArr *ipa,
    const Impulse ip,
    const MedArr* ma,
    const int t
);

// ---------------------------------------------
// Stress (Longitudinal)
// ---------------------------------------------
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
    );
}

// ---------------------------------------------
// Shear Stress (Transverse)
// ---------------------------------------------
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

    void Tau(
        TauArr *afttau,
        const TauArr* beftau,
        const VelArr* aftvel,
        const VelArr* befvel,
        const MedArr* ma,
        const Range& ran,
        cudaStream_t stream[dimension]
    );
}

// ---------------------------------------------
// Velocity
// ---------------------------------------------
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
    
    void Vel(
        VelArr *aftvel,
        const VelArr* befvel,
        const SigArr* befsig,
        const TauArr* beftau,
        const MedArr* ma,
        const Range& ran,
        const ImpulseArr* ipa,
        cudaStream_t stream[dimension]
    );
}

// ---------------------------------------------
// Strain
// ---------------------------------------------
namespace strain {
    __global__ void accumulate(
        StrainArr *ea,
        const VelArr* va,
        const Pml pml
    );

    void Strain(
        StrainArr *ea,
        const VelArr* va,
        const Range& ran,
        const Pml pml,
        cudaStream_t stream
    );
}

// ---------------------------------------------
// Device to Host Transfer
// ---------------------------------------------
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

}
}
