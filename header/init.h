#pragma once

#include "./struct.h"

namespace init {
// メモリ確保と初期化（検証用）
namespace host {
    SigArr* Sig(const int cell);
    TauArr* Tau(const int cell);
    VelArr* Vel(const int cell);
    StrainArr* Strain(const int cell);
    MedArr* Med(const int cell);
    ImpulseArr* Impulse(const int cell);

    void FreeSig(SigArr* sa);
    void FreeTau(TauArr* ta);
    void FreeVel(VelArr* va);
    void FreeStrain(StrainArr* ea);
    void FreeMed(MedArr* ma);
    void FreeImpulse(ImpulseArr* ipa);
}

namespace device {
    SigArr* Sig(const int cell);
    TauArr* Tau(const int cell);
    VelArr* Vel(const int cell);
    StrainArr* Strain(const int cell);
    SigFrag* Frag(const int cell);
    MedArr* Med(const int cell);
    ImpulseArr* Impulse(const int cell);

    void FreeSig(SigArr* sa);
    void FreeTau(TauArr* ta);
    void FreeVel(VelArr* va);
    void FreeStrain(StrainArr* ea);
    void FreeFrag(SigFrag* frag);
    void FreeMed(MedArr* ma);
    void FreeImpulse(ImpulseArr* ipa);
}
}
