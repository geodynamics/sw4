#ifndef SW4_H
#define SW4_H

#ifdef SW4_RAJA_SINGLE_PRECISION
#define SW4_SINGLE_PRECISION 1
#define float_sw4 float
#define SW4_SCAN_REAL "%f"
#else
#define float_sw4 double
#define SW4_SCAN_REAL "%lf"
#endif

// enum boundaryConditionType { bStressFree, bDirichlet, bSuperGrid, bPeriodic,
// bCCInterface, bRefInterface, bAEInterface,
// bProcessor, bNone };

// enum timeDep { iRicker, iGaussian, iRamp, iTriangle, iSawtooth, iSmoothWave,
// iErf, iRickerInt, iVerySmoothBump, iBrune,
// iBruneSmoothed, iGaussianWindow, iLiu, iDiscrete, iDBrune, iDirac,
// iC6SmoothBump, iDiscrete6moments };

#endif
