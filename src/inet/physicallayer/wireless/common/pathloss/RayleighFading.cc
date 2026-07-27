//
// SPDX-License-Identifier: LGPL-3.0-or-later
//
//
/***************************************************************************
* author:      Oliver Graute, Andreas Kuntz, Felix Schmidt-Eisenlohr
*
* copyright:   (c) 2008 Institute of Telematics, University of Karlsruhe (TH)
*
* author:      Alfonso Ariza
*              Malaga university
*
***************************************************************************/

#include "inet/physicallayer/wireless/common/pathloss/RayleighFading.h"

namespace inet {

namespace physicallayer {

Define_Module(RayleighFading);

std::ostream& RayleighFading::printToStream(std::ostream& stream, int level, int evFlags) const
{
    stream << "RayleighFading";
    if (level <= PRINT_LEVEL_TRACE)
        stream << EV_FIELD(alpha)
               << "systemLoss = " << systemLoss;
    return stream;
}

double RayleighFading::computePathLoss(mps propagationSpeed, Hz frequency, m distance) const
{
    m waveLength = propagationSpeed / frequency;
    double freeSpacePathLoss = computeFreeSpacePathLoss(waveLength, distance, alpha, systemLoss);
    double x = normal(0, 1);
    double y = normal(0, 1);
    // LabSCim: revert of upstream commit dca3dd3 (issue #956), restoring the pre-4.4.2 form.
    // Rayleigh fading makes the signal *amplitude* Rayleigh-distributed, so the *power* gain is
    // exponential with unit mean: 0.5 * (x^2 + y^2). The upstream form, sqrt(x^2 + y^2), applies
    // an amplitude variate to a power ratio: its mean is sqrt(pi/2) = 1.2533, i.e. +0.97 dB of
    // average gain over free space, and deep fades essentially disappear.
    // See this commit's message for the derivation and the measured impact.
    return freeSpacePathLoss * 0.5 * (x * x + y * y);
}

} // namespace physicallayer

} // namespace inet

