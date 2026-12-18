// -*-c++-*-
//  SW4 LICENSE
// # ----------------------------------------------------------------------
// # SW4 - Seismic Waves, 4th order
// # ----------------------------------------------------------------------
// # Copyright (c) 2013, Lawrence Livermore National Security, LLC.
// # Produced at the Lawrence Livermore National Laboratory.
// #
// # Written by:
// # N. Anders Petersson (petersson1@llnl.gov)
// # Bjorn Sjogreen      (sjogreen2@llnl.gov)
// #
// # LLNL-CODE-643337
// #
// # All rights reserved.
// #
// # This file is part of SW4, Version: 1.0
// #
// # Please also read LICENCE.txt, which contains "Our Notice and GNU General Public License"
// #
// # This program is free software; you can redistribute it and/or modify
// # it under the terms of the GNU General Public License (as published by
// # the Free Software Foundation) version 2, dated June 1991.
// #
// # This program is distributed in the hope that it will be useful, but
// # WITHOUT ANY WARRANTY; without even the IMPLIED WARRANTY OF
// # MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the terms and
// # conditions of the GNU General Public License for more details.
// #
// # You should have received a copy of the GNU General Public License
// # along with this program; if not, write to the Free Software
// # Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307, USA
#include <mpi.h>

#if defined(SW4_USE_RAJA) // SW4 backend
#include <unistd.h>

#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#include <cstdlib>
#else // SW4 backend
#endif // SW4 backend
#include <iostream>
#include <sstream>
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
#include <cstdlib>
#include <unistd.h>

#endif // SW4 backend
#include "TimeSeries.h"
#include "ReceiverComponents.h"
#include "ReceiverSAC.h"
#include <limits>
#include <fstream>
//#include "mpi.h"
#if defined(SW4_USE_RAJA) // SW4 backend
#include "EW.h"
#include "Filter.h"
#include "Require.h"
#include "csstime.h"
#else // SW4 backend
#endif // SW4 backend
#include "sacsubc.h"
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
#include "csstime.h"

#include "Require.h"
#include "Filter.h"

#include "EW.h"
#include "GridGenerator.h"

#endif // SW4 backend
#ifdef USE_HDF5
#include "sachdf5.h"
#endif

using namespace std;

void parsedate( char* datestr, int& year, int& month, int& day, int& hour, int& minute,
                int& second, int& msecond, int& fail );

TimeSeries::TimeSeries( EW* a_ew, std::string fileName, std::string staName, receiverMode mode,
                        bool sacFormat, bool usgsFormat, bool hdf5Format, std::string hdf5FileName,
                        float_sw4 x, float_sw4 y, float_sw4 depth,
                        bool topoDepth, int writeEvery, int downSample, bool xyzcomponent, int event ):
  m_ew(a_ew),
  m_mode(mode),
  m_nComp(0),
  m_myPoint(false),
  m_fileName(fileName),
  m_staName(staName),
  m_hdf5Name(hdf5FileName),

#if defined(SW4_USE_RAJA) // SW4 backend
m_path(a_ew->getPath()),

#else // SW4 backend
m_path(a_ew->getPath(event)),

#endif // SW4 backend
mX(x),
  mY(y),
  mZ(depth),
  mGPX(0.0),
  mGPY(0.0),
  mGPZ(0.0),
  m_zRelativeToTopography(topoDepth),
  m_zTopo(0.0),
  mWriteEvery(writeEvery),
  mDownSample(downSample),
  m_usgsFormat(usgsFormat),
  m_sacFormat(sacFormat),
  m_hdf5Format(hdf5Format),
  m_xyzcomponent(xyzcomponent),
  m_i0(-999),
  m_j0(-999),
  m_k0(-999),
  m_grid0(-999),
  m_t0(0.0),
  m_shift(0.0),
  m_dt(1.0),
  mAllocatedSize(-1),
  mLastTimeStep(-1),
  mRecordedSol(NULL),
  mRecordedFloats(NULL),
  //  mIgnore(true), // are we still using this flag???No.
  mEventYear(2012),
  mEventMonth(2),
  mEventDay(8),
  mEventHour(10),
  mEventMinute(28),
  mEventSecond(0.0),
  m_rec_lat(38.0),
  m_rec_lon(-122.5),
  m_epi_lat(38.0),
  m_epi_lon(-122.5),
  m_epi_depth(0.0),
  m_epi_time_offset(0.0),
  // Rank zero creates the HDF5 headers for stations on every rank.
  m_x_azimuth(a_ew->getGridAzimuth()),
  mBinaryMode(true),
  //  m_utc_set(false),
  //  m_utc_offset_computed(false),
  m_use_win(false),

  m_winL(-1e38),
  m_winR(1e38),
  m_winL2(-1e38),
  m_winR2(-1e38),
m_use_x(true),
  m_use_y(true),
  m_use_z(true),
  mQuietMode(false),
  mIsRestart(false),
  m_compute_scalefactor(true),
  m_misfit_scaling(1),
  m_readTime(0.0),
#ifdef USE_HDF5
  m_sta_z(depth),
  m_fid_ptr(NULL),
  m_isMetaWritten(false),
  m_isIncAzWritten(false),
  m_nptsWritten(0),
  m_nsteps(0),
  m_writeTime(0.0),
#endif
  m_event(event)
{

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
m_global_event = a_ew->local_to_global_event(m_event);
   m_path         = a_ew->getPath(m_global_event);

 // 1. Adjust z if depth below topography is given

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (a_ew->topographyExists()) {

#else // SW4 backend
if (a_ew->topographyExists() )
   {

#endif // SW4 backend
float_sw4 zTopoLocal;

#if defined(SW4_USE_RAJA) // SW4 backend
if (a_ew->m_gridGenerator->interpolate_topography(a_ew, mX, mY, zTopoLocal,
                                                      a_ew->mTopoGridExt) < 0)

#else // SW4 backend
if(!a_ew->m_gridGenerator->interpolate_topography( a_ew, mX, mY, zTopoLocal, a_ew->mTopoGridExt))

#endif // SW4 backend
zTopoLocal=-1e38;
      MPI_Allreduce( &zTopoLocal, &m_zTopo, 1, a_ew->m_mpifloat, MPI_MAX,
#if defined(SW4_USE_RAJA) // SW4 backend
MPI_COMM_WORLD);


#else // SW4 backend
a_ew->m_1d_communicator );
         //      mZ += m_zTopo;

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (m_zRelativeToTopography) mZ += m_zTopo;

#else // SW4 backend
#endif // SW4 backend
}
   else
      m_zTopo = 0;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_zRelativeToTopography )
   {
      mZ += m_zTopo;

#endif // SW4 backend
m_zRelativeToTopography = false;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
}
   float_sw4 rofftol = 1e-9;
   if(sizeof(float_sw4) == 4 )
      rofftol = 1e-5;
// Make sure the station is below the topography (z is positive downwards)
   if ( mZ < m_zTopo - rofftol)
   {
      printf("Ignoring SAC station %s mX=%g, mY=%g, mZ=%g, because it is above the topography z=%g\n",
             m_staName.c_str(),  mX,  mY, mZ, m_zTopo);
      m_myPoint=false;
      return;
   }


// 2. Find nearest grid point and its grid.

#endif // SW4 backend
m_myPoint = a_ew->computeNearestGridPoint2( m_i0, m_j0, m_k0, m_grid0, mX, mY, mZ );

   //   if( m_myPoint )
   //   cout << "station at ("<< mX  << " " << mY << " " << mZ <<" placed at grid point " <<
   //      m_i0 << " " << m_j0 << " " << m_k0 << " in grid " << m_grid0 <<endl;
// preliminary determination of nearest grid point ( before topodepth correction to mZ)
//   a_ew->computeNearestGridPoint(m_i0, m_j0, m_k0, m_grid0, mX, mY, mZ);

// quiet mode? Note that this flag can change in the EW object, so it is better to test for
// m_ew->getQuiet()

mQuietMode = a_ew->getQuiet();

// does this processor write this station?
//   m_myPoint = a_ew->interior_point_in_proc(m_i0, m_j0, m_grid0);

// The following is a safety check to make sure only one processor writes each time series.
// We could remove this check if we were certain that interior_point_in_proc() never lies
   int iwrite = m_myPoint ? 1 : 0;
   int counter;

#if defined(SW4_USE_RAJA) // SW4 backend
MPI_Allreduce(&iwrite, &counter, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);


#else // SW4 backend
MPI_Allreduce( &iwrite, &counter, 1, MPI_INT, MPI_SUM, a_ew->m_1d_communicator );


#endif // SW4 backend
a_ew->get_utc( m_utc, m_event );
   //   int size;
   //   MPI_Comm_size(MPI_COMM_WORLD,&size);
   //   std::vector<int> whoIsOne(size);
   //   int counter = 0;
   //   MPI_Allgather(&iwrite, 1, MPI_INT, &whoIsOne[0], 1, MPI_INT, MPI_COMM_WORLD );
   //   for (unsigned int i = 0; i < whoIsOne.size(); ++i)
   //      if (whoIsOne[i] == 1)
   //	 counter++;

   REQUIRE2(counter == 1,"Exactly one processor must be writing each SAC, but counter = "
#if defined(SW4_USE_RAJA) // SW4 backend
<< counter << " for receiver station " << m_fileName);

#else // SW4 backend
<< counter <<
            " for receiver station " << m_fileName << " at (x,y,depth)=" <<  mX << ", " << mY
            << ", "  << mZ );

#endif // SW4 backend
if (!m_myPoint)
   {
      m_compute_scalefactor = false;
      return;
   }
// from here on this processor writes this sac station and knows about its topography

// evaluate z-coordinate of topography
//   float_sw4 q, r, s;
//   if (a_ew->topographyExists())
//   {
//      int gCurv = a_ew->mNumberOfGrids - 1;
//      float_sw4 h = a_ew->mGridSize[gCurv];
//      q = mX/h + 1.0;
//      r = mY/h + 1.0;
//// evaluate elevation of topography on the grid
//      if (!a_ew->m_gridGenerator->interpolate_topography(a_ew,q, r, m_zTopo, a_ew->mTopoGridExt))
//         //      if (!a_ew->interpolate_topography(q, r, m_zTopo, true))
//      {
//	 cerr << "Unable to evaluate topography for receiver station" << m_fileName << " mX= " << mX//// << " mY= " << mY << endl;
//	 cerr << "Setting topography to ZERO" << endl;
//	 m_zTopo = 0;
//      }
//   }
//   else
//   {
//      m_zTopo = 0; // no topography
//   }

// if location was specified with topodepth, correct z-level
//   if (m_zRelativeToTopography)
//   {
//      mZ += m_zTopo;
//      m_zRelativeToTopography = false; // set to false so the correction isn't repeated (e.g. by the copy function)
//   }

// now we can find the closest grid point
//   a_ew->computeNearestGridPoint(m_i0, m_j0, m_k0, m_grid0, mX, mY, mZ);
//   if( m_grid0 >= a_ew->mNumberOfCartesianGrids-1 && a_ew->topographyExists() )
//   {
//// Curvilinear
//      bool canBeInverted = a_ew->m_gridGenerator->inverse_grid_mapping( a_ew, mX, mY, mZ, m_grid0, q, r, s );
//      //      bool canBeInverted = a_ew->invert_curvilinear_grid_mapping( mX, mY, mZ, q, r, s );
//      if (a_ew->m_gridGenerator->inverse_grid_mapping( a_ew, mX, mY, mZ, m_grid0, q, r, s )) // the inversion was successful
//         //      if (a_ew->invert_curvilinear_grid_mapping( mX, mY, mZ, q, r, s )) // the inversion was successful
//      {
//	 m_k0 = (int)floor(s);
//	 if (s-(m_k0+0.5) > 0.) m_k0++;
//	 m_k0 = max(a_ew->m_kStartInt[m_grid0], m_k0);
//	 int Nz = a_ew->m_kEndInt[m_grid0];
//	 m_k0 = min(Nz, m_k0);
//      }
//      else
//      {
//	 cerr << "Can't invert curvilinear grid mapping for recevier station" << m_fileName << " mX= " << mX << " mY= "
//	      << mY << " mZ= " << mZ << endl;
//	 cerr << "Placing the station on the surface (depth=0)." << endl;
//	 m_k0 = 1;
//      }
//   }
//
// actual location of station (nearest grid point)

#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 rofftol = 1e-9;
  if (sizeof(float_sw4) == 4) rofftol = 1e-5;

  float_sw4 zMin = m_zTopo - rofftol;  // allow for a little roundoff

  // make sure the station is below the topography (z is positive downwards)

#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (mZ < zMin) {
    //      mIgnore = true;

#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
printf(
        "Ignoring SAC station %s mX=%g, mY=%g, mZ=%g, because it is above the "
        "topography z=%g\n",
        m_staName.c_str(), mX, mY, mZ, m_zTopo);
    // don't write this station

#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
m_myPoint = false;
    return;
  }

  // now we can find the closest grid point
  // a_ew->computeNearestGridPoint(m_i0, m_j0, m_k0, m_grid0, mX, mY, mZ);
  // if (m_grid0 == a_ew->mNumberOfGrids - 1 && a_ew->topographyExists()) {
  //   // Curvilinear
  //   bool canBeInverted =
  //       a_ew->invert_curvilinear_grid_mapping(mX, mY, mZ, q, r, s);
  //   if (a_ew->invert_curvilinear_grid_mapping(
  //           mX, mY, mZ, q, r, s))  // the inversion was successful
  //   {
  //     m_k0 = (int)floor(s);
  //     if (s - (m_k0 + 0.5) > 0.) m_k0++;
  //     m_k0 = max(a_ew->m_kStartInt[m_grid0], m_k0);
  //     int Nz = a_ew->m_kEndInt[m_grid0];
  //     m_k0 = min(Nz, m_k0);
  //   } else {
  //     cerr << "Can't invert curvilinear grid mapping for recevier station"
  //          << m_fileName << " mX= " << mX << " mY= " << mY << " mZ= " << mZ
  //          << endl;
  //     cerr << "Placing the station on the surface (depth=0)." << endl;
  //     m_k0 = 1;
  //   }
  // }

  // actual location of station (nearest grid point)

#else // SW4 backend
#endif // SW4 backend
float_sw4 xG, yG, zG;
   xG = (m_i0-1)*a_ew->mGridSize[m_grid0];
   yG = (m_j0-1)*a_ew->mGridSize[m_grid0];
   if (m_grid0 < a_ew->mNumberOfCartesianGrids)
   {
      zG = a_ew->m_zmin[m_grid0] + (m_k0-1)*a_ew->mGridSize[m_grid0];
   }
   else
   {
      zG = a_ew->mZ[m_grid0](m_i0, m_j0, m_k0);
   }

// remember corrected location
   mGPX = xG;
   mGPY = yG;
   mGPZ = zG;

//   if (a_ew->getVerbosity()>=2 && fabs(mX-xG)+fabs(mY-yG)+fabs(mZ-zG) > 0.001*a_ew->mGridSize[m_grid0] )
//   mQuietMode = a_ew->getQuiet();
   if (!m_ew->getQuiet() && a_ew->getVerbosity()>=2 )
   {
      cout << "Receiver INFO for station " << m_fileName << ":" << endl <<
      "     initial location (x,y,z) = " << mX << " " << mY << " " << mZ << " zTopo= " << m_zTopo << endl <<
      "     nearest grid point (x,y,z) = " << mGPX << " " << mGPY << " " << mGPZ << " h= " << a_ew->mGridSize[m_grid0] <<
      " with indices (i,j,k)= " << m_i0 << " " << m_j0 << " " << m_k0 << " in grid " << m_grid0 << endl;
   }

// remember file prefix
//   if (a_ew->getPath() != ".")
//   {
//      m_filePrefix = a_ew->getPath();
//   }
//   else
//   {
//      m_filePrefix = "";
//   }

// get number of components from m_mode
   if (m_mode == Displacement || m_mode == Velocity)
      m_nComp=3;
   else if (m_mode == Div)
      m_nComp=1;
   else if (m_mode == Curl)
      m_nComp=3;
   else if (m_mode == Strains)
      m_nComp=6;
   else if (m_mode == DisplacementGradient )
      m_nComp=9;

// allocate handles to solution array pointers
   mRecordedSol = new float_sw4*[m_nComp];
   for (int q=0; q<m_nComp; q++)
      mRecordedSol[q] = static_cast<float_sw4*>(0);

// keep a copy for saving on a sac file
   if (m_sacFormat || m_hdf5Format)
   {
      mRecordedFloats = new float*[m_nComp];
      for (int q=0; q<m_nComp; q++)
         mRecordedFloats[q] = static_cast<float*>(0);
   }
   else
      mRecordedFloats = static_cast<float**>(0);

   double xd, yd, lond, latd;
   xd=mX;
   yd=mY;
   //   a_ew->computeGeographicCoord(mX, mY, m_rec_lon, m_rec_lat);
   a_ew->computeGeographicCoord(xd, yd, lond, latd );
   m_rec_lon = lond;
   m_rec_lat = latd;
   xd = mGPX;
   yd = mGPY;
   //   a_ew->computeGeographicCoord(mGPX, mGPY, m_rec_gp_lon, m_rec_gp_lat);
   a_ew->computeGeographicCoord(xd, yd, lond, latd );
   m_rec_gp_lon=lond;
   m_rec_gp_lat=latd;

   const double azimuth = a_ew->getLocalGridAzimuth(m_rec_lon, m_rec_lat);
   m_calpha = cos(M_PI * azimuth / 180.0);
   m_salpha = sin(M_PI * azimuth / 180.0);

   if (a_ew->hasGeographicProjection())
   {
      m_thxnrm = m_salpha;
      m_thynrm = m_calpha;
   }
   else
   {
      float_sw4 cphi   = cos(M_PI*m_rec_lat/180.0);
      float_sw4 sphi   = sin(M_PI*m_rec_lat/180.0);

      float_sw4 metersperdegree = a_ew->getMetersPerDegree();

   // Legacy spheroidal mapping for grids without a PROJ projection.
      m_thxnrm = m_salpha + (mX*m_salpha+mY*m_calpha)/cphi/metersperdegree * (M_PI/180.0) * sphi * m_calpha;
      m_thynrm = m_calpha - (mX*m_salpha+mY*m_calpha)/cphi/metersperdegree * (M_PI/180.0) * sphi * m_salpha;
      float_sw4 nrm = sqrt( m_thxnrm*m_thxnrm + m_thynrm*m_thynrm );
      m_thxnrm /= nrm;
      m_thynrm /= nrm;
   }

// Set station ref utc = simulation ref utc
// m_t0 = 0 is set by default above.

} // end constructor

//--------------------------------------------------------------
TimeSeries::~TimeSeries()
{
// deallocate the recording arrays
  if (mRecordedSol)
  {
    for (int q=0; q<m_nComp; q++)
    {
      if (mRecordedSol[q])
        delete [] mRecordedSol[q];
    }
    delete [] mRecordedSol;
  }

  if (mRecordedFloats)
  {
    for (int q=0; q<m_nComp; q++)
    {
      if (mRecordedFloats[q])
        delete [] mRecordedFloats[q];
    }
    delete [] mRecordedFloats;
  }
}

//--------------------------------------------------------------
void TimeSeries::allocateRecordingArrays( int numberOfTimeSteps, float_sw4 startTime, float_sw4 timeStep )
{

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
m_shift = startTime-m_t0;
  m_dt = timeStep;


#endif // SW4 backend
if (!m_myPoint) return; // only one processor saves each time series
  if (numberOfTimeSteps > 0)
  {
    mAllocatedSize = numberOfTimeSteps+1;
    mLastTimeStep = -1;
    for (int q=0; q<m_nComp; q++)
    {
      if (mRecordedSol[q]) delete [] mRecordedSol[q];

#if defined(SW4_USE_RAJA) // SW4 backend
mRecordedSol[q] = new float_sw4[mAllocatedSize];

#else // SW4 backend
mRecordedSol[q] = new float_sw4[mAllocatedSize]();

#endif // SW4 backend
}

    if (m_sacFormat || m_hdf5Format)
    {
      for (int q=0; q<m_nComp; q++)
      {
        if (mRecordedFloats[q]) delete [] mRecordedFloats[q];

#if defined(SW4_USE_RAJA) // SW4 backend
mRecordedFloats[q] = new float[mAllocatedSize];

#else // SW4 backend
mRecordedFloats[q] = new float[mAllocatedSize]();

#endif // SW4 backend
}
    }
  }

#if defined(SW4_USE_RAJA) // SW4 backend
m_shift = startTime - m_t0;
  m_dt = timeStep;
#else // SW4 backend
#endif // SW4 backend
}

//--------------------------------------------------------------
void TimeSeries::recordData(vector<float_sw4> & u)
{
   if (!m_myPoint) return;

// better pass the right amount of data!
   if (u.size() != m_nComp)
   {
     printf(
#if defined(SW4_USE_RAJA) // SW4 backend
"Error: TimeSeries::recordData: passing a vector of size=%i but "
        "nComp=%i\n",

#else // SW4 backend
"Error: TimeSeries::recordData: passing a vector of size=%i but nComp=%i\n",
#endif // SW4 backend
(int) u.size(), m_nComp);
     return;
   }

// ---------------------------------------------------------------
// This routine only knows how to push the nComp doubles on the array stack.
// The calling routine need to figure out what needs to be saved
// and do any necessary pre-calculations
// ---------------------------------------------------------------

   mLastTimeStep++;
   if (mLastTimeStep < mAllocatedSize)
   {
      //      if( m_xyzcomponent || (m_nComp != 3) )
      //      {
         for (int q=0; q<m_nComp; q++)
            mRecordedSol[q][mLastTimeStep] = u[q];
         if (m_sacFormat || m_hdf5Format)
         {
            for (int q=0; q<m_nComp; q++)
               mRecordedFloats[q][mLastTimeStep] = (float) u[q];
         }
// AP: The transformation to east-north-up components is now done just before the file is written
//      }
         //      else
         //      {
         //// Transform to North-South, East-West, and Up components
         //	 double uns = m_thynrm*u[0]-m_thxnrm*u[1];
         //	 double uew = m_salpha*u[0]+m_calpha*u[1];
         //         mRecordedSol[0][mLastTimeStep] = uew;
         //         mRecordedSol[1][mLastTimeStep] = uns;
         //         mRecordedSol[2][mLastTimeStep] =-u[2];
         //	 if( m_sacFormat )
         //	 {
         //	    mRecordedFloats[0][mLastTimeStep] = static_cast<float>(uew);
         //	    mRecordedFloats[1][mLastTimeStep] = static_cast<float>(uns);
         //	    mRecordedFloats[2][mLastTimeStep] =-static_cast<float>(u[2]);
         //	 }
         //      }
   }
   else
   {
     printf(
#if defined(SW4_USE_RAJA) // SW4 backend
"Ran out of recording space for the receiver station at (i,j,k,grid) = "
        "(%i, %i, %i, %i)\n",

#else // SW4 backend
"Ran out of recording space for the receiver station at (i,j,k,grid) = (%i, %i, %i, %i)\n",

#endif // SW4 backend
m_i0, m_j0, m_k0, m_grid0);

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
cout << "last time step = " << mLastTimeStep << " allocated size " << mAllocatedSize << endl;

#endif // SW4 backend
return;
   }

   if (mWriteEvery > 0 && mLastTimeStep > 0 && mLastTimeStep % mWriteEvery == 0)
      writeFile();

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
}


//----------------------------------------------------------------------
void TimeSeries::writeWindows( string suffix )
{
  if (!m_myPoint) return;
  bool dbg=false;
  if( dbg )
  {
     std::cout << "traveltime for station " << m_staName << " at (x,y,z) " <<
     mX << " " << mY << " " << mZ << " is " << m_winL << " " << m_winL2 << std::endl;
  }
#ifdef USE_HDF5
  if( m_hdf5Format )
  {
     hid_t fid = openHDF5File(suffix);
     if( fid > 0 )
     {
        hid_t grp = H5Gopen(fid, const_cast<char*>(m_staName.c_str()), H5P_DEFAULT);
        if( grp >= 0 )
        {
           double windows[4];
           windows[0] = m_winL;
           windows[1] = m_winR;
           windows[2] = m_winL2;
           windows[3] = m_winR2;
           //           hsize_t nelements=4;
           //           hid_t data_space = H5Screate_simple(1, &nelements, NULL);
           //           int ret = createWriteAttr( grp, "WINDOWS", H5T_NATIVE_DOUBLE, data_space, windows );
           //           if( ret < 0 )
           {
             if( H5Lexists(grp, "WINDOWS", H5P_DEFAULT) ) {
               int ret = openWriteAttr(grp, "WINDOWS", H5T_NATIVE_DOUBLE, windows);
               if( ret < 0 )
                  std::cout << "TimeSeries::writeWindows, Error could not create/open data space" << std::endl;
             }
             else {
               hsize_t nelements=4;
               hid_t data_space = H5Screate_simple(1, &nelements, NULL);
               int ret = createWriteAttr( grp, "WINDOWS", H5T_NATIVE_DOUBLE, data_space, windows );
               H5Sclose(data_space);
             }
           }
           H5Gclose(grp);
        }
        else
           std::cout << "TimeSeries::writeWindows Error opening group " << m_staName.c_str() << std::endl;
        //        H5Fclose(fid);
        closeHDF5File();
     }
     else
        std::cout << "TimeSeries::writeWindows fid is invalid, cannot open file" << std::endl;
  }
#endif
}

//----------------------------------------------------------------------
void TimeSeries::readWindows()
{
  if (!m_myPoint) return;
#ifdef USE_HDF5
  if( m_hdf5Format )
  {
     hid_t fid = openHDF5File("");
     if( fid > 0 )
     {
        hid_t grp = H5Gopen(fid, const_cast<char*>(m_staName.c_str()), H5P_DEFAULT);
        if( grp >= 0 )
        {
           if( H5Lexists(grp, "WINDOWS", H5P_DEFAULT) )
           {
              double windows[4];
              hid_t attr = H5Dopen(grp, "WINDOWS", H5P_DEFAULT);
              if( attr > 0 )
              {
                 int ret = H5Dread(attr, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, windows);
                 if(ret >= 0)
                 {
                    m_winL = windows[0];
                    m_winR = windows[1];
                    m_winL2= windows[2];
                    m_winR2= windows[3];
                 }
                 H5Dclose(attr);
              }
           }
           else
              std::cout << "TimeSeries::readWindows: No time windows found for station " << m_staName
                        << std::endl;
           H5Gclose(grp);
        }
        else
           std::cout << "TimeSeries::readWindows Error opening group " << m_staName.c_str()
                     << std::endl;
        closeHDF5File(); // H5Fclose(fid);
     }
     else
        std::cout << "TimeSeries::readWindows fid is invalid, cannot open file" << std::endl;
  }
#endif
#endif // SW4 backend
}

//----------------------------------------------------------------------
void TimeSeries::writeFile( string suffix )
{
  if (!m_myPoint) return;

  double stime, etime;
  stime = MPI_Wtime();
// ------------------------------------------------------------------
// We should add an argument to this function that describes how the
// header and filename should be constructed
// ------------------------------------------------------------------

// get the epicenter from EW object (note that the epicenter is not always known when this object is created)
  m_ew->get_epicenter( m_epi_lat, m_epi_lon, m_epi_depth, m_epi_time_offset, m_event );

  stringstream filePrefix;

//building the file name...
  if( m_path != "." )
    filePrefix << m_path;
  if( suffix == "" )
     filePrefix << m_fileName << "." ;
  else
     filePrefix << m_fileName << suffix.c_str() << "." ;

  stringstream ux, uy, uz, uxy, uxz, uyz, uyx, uzx, uzy;

#ifdef USE_HDF5
  // Open the output HDF5 file if not already opened
  std::string h5fname, fidName;
  hid_t fid, grp = 0;
  double stlalodp[3], stxyz[3], dist;
  float origintime;
  int myRank;
#if defined(SW4_USE_RAJA)
  MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
#else
  MPI_Comm_rank(m_ew->m_1d_communicator, &myRank);
#endif

  // create a new function to write metadata only
  if( m_hdf5Format )
  {
    /* if (myRank == 0) { */
    /*   printf("Writing station timeseries data\n", myRank, m_staName.c_str()); */
    /*   fflush(stdout); */
    /* } */
    fid = openHDF5File(suffix);

    if (fid <= 0)
      printf("Rank %d: %s fid is invalid, cannot open file [%s]\n", myRank, __func__, filePrefix.str().c_str());
    else
    {
      grp = H5Gopen(fid, const_cast<char*>(m_staName.c_str()), H5P_DEFAULT);
      if (grp < 0)
        printf("TimeSeries::writeFile Error opening group [%s]\n", m_staName.c_str());

      if (grp > 0 && !m_isMetaWritten) {
        stlalodp[0] = double(m_rec_lat);
        stlalodp[1] = double(m_rec_lon);
        stlalodp[2] = double(m_sta_z);

        openWriteAttr(grp, "STLA,STLO,STDP", H5T_NATIVE_DOUBLE, stlalodp);

        stxyz[0] = double(mX);
        stxyz[1] = double(mY);
        stxyz[2] = double(m_sta_z);
        openWriteAttr(grp, "STX,STY,STZ", H5T_NATIVE_DOUBLE, stxyz);

        origintime = float(m_epi_time_offset);
        openWriteAttr(fid, "ORIGINTIME", H5T_NATIVE_FLOAT, &origintime);

        // Actual location in SW4
        stlalodp[0] = double(m_rec_gp_lat);
        stlalodp[1] = double(m_rec_gp_lon);
        stlalodp[2] = double(m_sta_z);
        openWriteAttr(grp, "ACTUALSTLA,STLO,STDP", H5T_NATIVE_DOUBLE, stlalodp);

        // Distance
        dist = sqrt( (mX-mGPX)*(mX-mGPX)+(mY-mGPY)*(mY-mGPY) );
        openWriteAttr(grp, "DISTFROMACTUAL", H5T_NATIVE_DOUBLE, &dist);

        stxyz[0] = double(mGPX);
        stxyz[1] = double(mGPY);
        stxyz[2] = double(mGPZ);
        openWriteAttr(grp, "ACTUALSTX,STY,STZ", H5T_NATIVE_DOUBLE, stxyz);

        m_isMetaWritten = true;
      }
    }
  }

#endif

// Write out displacement components (ux, uy, uz)



if( m_sacFormat || m_hdf5Format)
  {
    string mode = "ASCII";
    if (mBinaryMode)
      mode = "BINARY";

    if (m_sacFormat && m_hdf5Format)
        mode += " and HDF5";
    else if (m_hdf5Format)
        mode = "HDF5";

    inihdr();
    stringstream msg;
    msg << "Writing " << mode << " SAC files, "
        << "of size " << mLastTimeStep+1 << ": "
        << filePrefix.str();

    string xfield, yfield, zfield, xyfield, xzfield, yzfield, yxfield, zxfield, zyfield;
     const bool geographic=!m_xyzcomponent && sw4::receiver_vector(m_mode);
     const float azimx=geographic ? 90.f:m_x_azimuth;
     const float azimy=geographic ? 0.f:m_x_azimuth+90;
     const float updownang=geographic ? 0.f:180.f;
     const auto components=sw4::receiver_components(m_mode,m_xyzcomponent);
     std::vector<std::stringstream*> paths={&ux,&uy,&uz,&uxy,&uxz,&uyz};
     std::vector<std::string*> fields={&xfield,&yfield,&zfield,&xyfield,&xzfield,&yzfield};
     if(m_mode==DisplacementGradient) {
        paths={&ux,&uxy,&uxz,&uyx,&uy,&uyz,&uzx,&uzy,&uz};
        fields={&xfield,&xyfield,&xzfield,&yxfield,&yfield,&yzfield,&zxfield,&zyfield,&zfield};
     }
     for(size_t c=0;c<components.size();++c) {
        paths[c]->str("");
        *paths[c] << filePrefix.str() << components[c].suffix;
        *fields[c]=components[c].name;
        msg << (c ? "|":"[") << components[c].suffix;
     }

     msg << "]" << endl;
     if (m_ew->getVerbosity() >=3)
       cout << msg.str();

// time to write the SAC files
     if (m_mode == Displacement || m_mode == Velocity || m_mode == Curl) // 3 components
     {
        if( m_xyzcomponent )
        {
           // Only create a .bak if we're doing checkpointing
           bool makeCopy = m_ew->m_check_point->do_checkpointing();
           if (m_sacFormat) {
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(ux.str().c_str()),
                        mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, makeCopy);
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uy.str().c_str()),
                        mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy, makeCopy);
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uz.str().c_str()),
                        mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0, makeCopy);
           }
#ifdef USE_HDF5
           if (m_hdf5Format) {
             write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, makeCopy, false);
             write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy, makeCopy, false);
             write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0, makeCopy, true);
             m_isIncAzWritten = true;
           }
#endif
        }
        else
        {
           float** geographic = new float*[3];
           geographic[0] = new float[mLastTimeStep+1];
           geographic[1] = new float[mLastTimeStep+1];
           geographic[2] = new float[mLastTimeStep+1];
#pragma omp parallel for
           for( int i=0 ; i <= mLastTimeStep ; i++ )
           {
              geographic[1][i] = m_thynrm*mRecordedFloats[0][i]-m_thxnrm*mRecordedFloats[1][i]; //ns
              geographic[0][i] = m_salpha*mRecordedFloats[0][i]+m_calpha*mRecordedFloats[1][i]; //ew
              geographic[2][i] = -mRecordedFloats[2][i];

           }
           if (m_sacFormat) {
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(ux.str().c_str()),
                        geographic[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx);
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uy.str().c_str()),
                        geographic[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy);
             write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uz.str().c_str()),
                        geographic[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0);
           }
#ifdef USE_HDF5
           if (m_hdf5Format) {
             write_hdf5_format(mLastTimeStep+1, grp, geographic[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, false, false);
             write_hdf5_format(mLastTimeStep+1, grp, geographic[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy, false, false);
             write_hdf5_format(mLastTimeStep+1, grp, geographic[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0, false, true);
             m_isIncAzWritten = true;
           }
#endif
           delete[] geographic[0];
           delete[] geographic[1];
           delete[] geographic[2];
           delete[] geographic;
        }
     }
     else if (m_mode == Div) // 1 component
     {
       if (m_sacFormat) {
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(ux.str().c_str()),
                        mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx);
       }

#ifdef USE_HDF5
       if (m_hdf5Format) {
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, false, true);
         m_isIncAzWritten = true;
       }
#endif
     }
     else if (m_mode == Strains) // 6 components
     {
       if (m_sacFormat) {
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(ux.str().c_str()),
                        mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx);
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uy.str().c_str()),
                        mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy);
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uz.str().c_str()),
                        mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0);
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uxy.str().c_str()),
                        mRecordedFloats[3], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xyfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uxz.str().c_str()),
                        mRecordedFloats[4], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xzfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uyz.str().c_str()),
                        mRecordedFloats[5], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yzfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
       }
#ifdef USE_HDF5
       if (m_hdf5Format) {
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, false, false);
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy, false, false);
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0, false, false);
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[3], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xyfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[4], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xzfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[5], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yzfield.c_str()), 90.0, azimx, false, true); // not sure what the updownang or azimuth should be here
         m_isIncAzWritten = true;
       }
#endif
     }
     else if (m_mode == DisplacementGradient ) // 9 components
     {
       if (m_sacFormat) {
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(ux.str().c_str()),
                        mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx);
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uxy.str().c_str()),
                        mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xyfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uxz.str().c_str()),
                        mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xzfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here

         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uyx.str().c_str()),
                        mRecordedFloats[3], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yxfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uy.str().c_str()),
                        mRecordedFloats[4], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy);
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uyz.str().c_str()),
                        mRecordedFloats[5], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yzfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here

         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uzx.str().c_str()),
                        mRecordedFloats[6], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zxfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uzy.str().c_str()),
                        mRecordedFloats[7], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zyfield.c_str()), 90.0, azimx); // not sure what the updownang or azimuth should be here
         write_sac_format(mLastTimeStep+1,
                        const_cast<char*>(uz.str().c_str()),
                        mRecordedFloats[8], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0);
       }
#ifdef USE_HDF5
       if (m_hdf5Format) {
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[0], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xfield.c_str()), 90.0, azimx, false, false);
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[1], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xyfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[2], (float) m_shift, (float) m_dt,
                        const_cast<char*>(xzfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here

         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[3], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yxfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[4], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yfield.c_str()), 90.0, azimy, false, false);
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[5], (float) m_shift, (float) m_dt,
                        const_cast<char*>(yzfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here

         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[6], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zxfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[7], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zyfield.c_str()), 90.0, azimx, false, false); // not sure what the updownang or azimuth should be here
         write_hdf5_format(mLastTimeStep+1, grp, mRecordedFloats[8], (float) m_shift, (float) m_dt,
                        const_cast<char*>(zfield.c_str()), updownang, 0.0, false, true);
         m_isIncAzWritten = true;
       }
#endif
     }

  } // end if m_sacFormat || m_hdf5Format

  if( m_usgsFormat )
  {
    filePrefix << "txt";
    if (m_ew->getVerbosity() >= 3)
      cout << "Writing ASCII USGS file, "
        << "of size " << mLastTimeStep+1 << ": "
        << filePrefix.str() << endl;

    write_usgs_format( filePrefix.str() );
  }

#ifdef USE_HDF5
  if (m_hdf5Format) {
    if (grp > 0)
      H5Gclose(grp);
  }
  etime = MPI_Wtime();
  m_writeTime += (etime - stime);

  /* printf("Rank %d: done written timeseries data of station [%s], %f seconds\n", myRank, m_staName.c_str(), etime - stime); */
  /* fflush(stdout); */
#endif


}

//-----------------------------------------------------------------------
void TimeSeries::writeFileUSGS( string suffix )
{
   // Force write USGS file
  if (!m_myPoint) return;
  stringstream filePrefix;

//building the file name...
  if( m_path != "." )
    filePrefix << m_path;
  if( suffix == "" )
     filePrefix << m_fileName << "." ;
  else
     filePrefix << m_fileName << suffix.c_str() << "." ;
  filePrefix << "txt";
  if (m_ew->getVerbosity() >= 3)
     cout << "Writing ASCII USGS file, "
          << "of size " << mLastTimeStep+1 << ": "
          << filePrefix.str() << endl;
  write_usgs_format( filePrefix.str() );
}

//-----------------------------------------------------------------------
void TimeSeries::
write_sac_format(int npts, char *ofile, float *y, float btime, float dt, char *var,
                 float cmpinc, float cmpaz, bool makeCopy /*=false*/)
{
  /*
    PURPOSE: SAVE RECEIVER DATA ON A SAC FILE

        ofile	Char	name of file
        y	R	array of values
        npts	I	number of points in data
        btime	R	start time
        dt	R	sample interval
        maxpts	I	maximum number of points to read
        nerr	I	error return
    -----
  */
  float e;
  float depmax, depmin, depmen;
  int* nerr = 0;
// assign all names in a string array
//               0         1         2         3          4         5           6          7          8          9
  const char *nm[]={"DEPMAX", "DEPMIN", "DEPMEN", "NPTS    ","DELTA   ","B       ", "E       ","LEVEN   ","LOVROK  ","LCALDA  ",
//              10          11          12          13          14          15           16          17          18
               "NZYEAR  ", "NZJDAY  ", "NZHOUR  ", "NZMIN   ", "NZSEC   ", "NZMSEC   ", "KCMPNM  ", "STLA    ", "STLO    ",
//              19          20          21          22          23          24          25
               "EVLA    ", "EVLO    ", "EVDP    ", "O       ", "CMPINC  ", "CMPAZ   ", "KSTNM   "
  };

  newhdr();
  scmxmn(y,npts,&depmax,&depmin,&depmen);
//  setfhv("DEPMAX", depmax, nerr);
  setfhv( nm[0], depmax, nerr);
  setfhv( nm[1], depmin, nerr);
  setfhv( nm[2], depmen, nerr);
  setnhv( nm[3], npts,nerr);
  setfhv( nm[4], dt  ,nerr);
  // SAC's reference UTC has millisecond precision. Keep the remaining
  // microseconds in its relative times so absolute sample times are preserved.
  const float utc_remainder = (m_utc[6] % 1000)*1.e-6;
  setfhv( nm[5], btime + utc_remainder, nerr);
  e = btime + utc_remainder + (npts -1 )*dt;
  setfhv( nm[6], e, nerr);
  setlhv( nm[7], 1, nerr);
  setlhv( nm[8], 1, nerr);
  setlhv( nm[9], 1, nerr);

  // setup time info
  //  if( m_utc_set )
  //  {
     int days = 0;
     for( int m=1 ; m<m_utc[1]; m++ )
        days += lastofmonth(m_utc[0],m);
     days += m_utc[2];

     setnhv( nm[10], m_utc[0], nerr);
     setnhv( nm[11], days, nerr);
     setnhv( nm[12], m_utc[3], nerr);
     setnhv( nm[13], m_utc[4], nerr);
     setnhv( nm[14], m_utc[5], nerr);
     setnhv( nm[15], m_utc[6]/1000, nerr);
     //  }
     //  else
     //  {
     //     setnhv( nm[10], mEventYear, nerr);
     //     setnhv( nm[11], mEventDay, nerr);
     //     setnhv( nm[12], mEventHour, nerr);
     //     setnhv( nm[13], mEventMinute, nerr);
     //     setnhv( nm[14], static_cast<int>(mEventSecond), nerr);
     //     setnhv( nm[15], 0, nerr);
     //  }

  // field we're writing
  setkhv( nm[16], var, nerr);

  // location of the receiver
//   double lat, lon;
//   a_ew->computeGeographicCoord(mX, mY, lon, lat); //(C.B: I think that this is the point we want)
  setfhv( nm[17], m_rec_lat, nerr);
  setfhv( nm[18], m_rec_lon, nerr);
  // location of epicenter
  setfhv( nm[19], m_epi_lat, nerr);
  setfhv( nm[20], m_epi_lon, nerr);
  setfhv( nm[21], m_epi_depth/1000.0, nerr); // in km, not meters
  // time offset for epicenter source
  setfhv( nm[22], m_epi_time_offset + utc_remainder, nerr);

  // set inclination and azimuthal angle
  setfhv( nm[23], cmpinc, nerr);
  setfhv( nm[24], cmpaz, nerr);

  if(sw4::receiver_vector(m_mode)) {
     setkhv("KUSER0", const_cast<char*>(m_xyzcomponent ? "SW4XYZ" : "SW4ENU"), nerr);
     if(m_xyzcomponent) {
        // N=USER0*X+USER1*Y, E=USER2*X+USER3*Y, U=-Z.
        setfhv("USER0", m_thynrm, nerr);
        setfhv("USER1", -m_thxnrm, nerr);
        setfhv("USER2", m_salpha, nerr);
        setfhv("USER3", m_calpha, nerr);
     }
  }

  // set the station name
  setkhv( nm[25], const_cast<char*>(m_staName.c_str()), nerr);

  if( (makeCopy) && (access( ofile, F_OK ) != -1) ) {
    // if the file exists, move it to a .bak before writing
    stringstream bak;
    bak << ofile << ".bak";
    int ret = rename(ofile, bak.str().c_str());
    if( ret == -1 )
      cout << "ERROR: renaming USGS file to " << bak.str() <<  endl;
  }

  if (!mBinaryMode)
    awsac(npts, ofile, y);
  else
    bwsac(npts, ofile, y);
}

#if defined(SW4_USE_RAJA) // SW4 backend
#ifdef USE_HDF5
//-----------------------------------------------------------------------
void TimeSeries::write_hdf5_format(int npts, hid_t grp, float* y, float btime,
                                   float dt, char* var, float cmpinc,
                                   float cmpaz, bool makeCopy /*=false*/,
                                   bool isLast /*=false*/) {
  bool is_debug = false;
  /* is_debug = true; */
  /* double stime, etime; */

  hsize_t start, count;
  int ret = 1;
  int write_npts;
  float* write_data;

  /* stime = MPI_Wtime(); */

  write_npts = npts;
  write_data = y;

  if (mDownSample > 1) {
    write_npts = npts > 0 ? 1 + (npts - 1) / mDownSample : 0;
    write_data = new float[write_npts];
    for (int i = 0; i < write_npts; i++) write_data[i] = y[i * mDownSample];
  }

  // write only new data
  start = (hsize_t)m_nptsWritten;
  count = (hsize_t)(write_npts - m_nptsWritten);

  if (is_debug) {
    printf("dset %s, start=%llu, count=%llu, write_npts=%d, nptswritten=%d\n",
           var, static_cast<unsigned long long>(start), static_cast<unsigned long long>(count), write_npts, m_nptsWritten);
    fflush(stdout);
  }

  if (count > 0)
    ret = openWriteData(grp, var, H5T_NATIVE_FLOAT, (void*)write_data, 1,
                        &start, &count, write_npts, btime, cmpinc, cmpaz,
                        m_isIncAzWritten, isLast);
  CHECK_INPUT(ret == 1, "Could not write receiver HDF5 component " << var
                        << " for station " << m_staName);

  if (isLast && ret == 1) {
    m_nptsWritten += count;
    /* H5Gflush(grp); */
  }

  if (mDownSample > 1) delete[] write_data;

  /* etime = MPI_Wtime(); */
  /* int myRank; */
  /* MPI_Comm_rank(MPI_COMM_WORLD, &myRank); */
  /* printf("Rank %d: [%s], write_npts=%d, time=%f\n", myRank, var, count,
   * etime-stime); */
  /* fflush(stdout); */
}
#endif

//-----------------------------------------------------------------------
#else // SW4 backend
#ifdef USE_HDF5
//-----------------------------------------------------------------------
void TimeSeries::
write_hdf5_format(int npts, hid_t grp, float *y, float btime, float dt, char *var,
                 float cmpinc, float cmpaz, bool makeCopy /*=false*/, bool isLast /*=false*/)
{
  bool is_debug = false;
  /* is_debug = true; */
  double stime, etime;

  hsize_t start, count;
  int ret = 1, prev_npts;
  int write_npts;
  float *write_data;

  /* stime = MPI_Wtime(); */

  write_npts = npts;
  write_data = y;
  if (mDownSample > 1) {
    write_npts = npts > 0 ? 1 + (npts - 1) / mDownSample : 0;
    write_data = new float[write_npts];
    for (int i = 0; i < write_npts; i++)
      write_data[i] = y[i*mDownSample];
  }

  // write only new data
  start = (hsize_t)m_nptsWritten;
  count = (hsize_t)(write_npts - m_nptsWritten);

  if (is_debug) {
    printf("dset %s, start=%llu, count=%llu, write_npts=%d, nptswritten=%d\n", var, static_cast<unsigned long long>(start), static_cast<unsigned long long>(count), write_npts, m_nptsWritten);
    fflush(stdout);
  }

  if (count > 0)
    ret = openWriteData(grp, var, H5T_NATIVE_FLOAT, (void*)write_data, 1, &start, &count, write_npts, btime, cmpinc, cmpaz, m_isIncAzWritten, isLast);

  CHECK_INPUT(ret == 1, "Could not write receiver HDF5 component " << var
                        << " for station " << m_staName);

  if (isLast && ret == 1) {
    m_nptsWritten += count;
    // H5Gflush(grp);
  }

  if (mDownSample > 1)
    delete [] write_data;

  /* etime = MPI_Wtime(); */
  /* int myRank; */
  /* MPI_Comm_rank(MPI_COMM_WORLD, &myRank); */
  /* printf("Rank %d: [%s], write_npts=%d, time=%f\n", myRank, var, count, etime-stime); */
  /* fflush(stdout); */
}
#endif

//-----------------------------------------------------------------------
#endif // SW4 backend
void TimeSeries::write_usgs_format(string a_fileName)
{
   string mname[] = {"Zero","Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"};
   // Open the file and overwrite; restart read in old data already
   FILE *fd=fopen(a_fileName.c_str(), "w");
   //   double lat, lon;
   //   float_sw4 x, y, z;

   if( fd == NULL )
      cout << "ERROR: opening USGS file " << a_fileName << " for writing" <<  endl;
   else
   {

      //      cout << "IN write_usgs " << " mt0 = " << m_t0 << " mshift = " << m_shift << endl;
// frequency resolution
//    double freq_limit=-999;
//    if (a_ew->m_prefilter_sources)
//      freq_limit = a_ew->m_fc;
//    else if (a_ew->m_limit_frequency)
//      freq_limit = a_ew->m_frequency_limit;

// write the header
   fprintf(fd, "# Author: SW4\n");
   fprintf(fd, "# Scenario: %s\n", "test"/*a_ew->m_scenario.c_str()*/);
//   if( m_utc_set )
// UTC fractions are microseconds, including leading zeroes.
   fprintf(fd, "# Date: UTC  %02i/%02i/%i:%i:%i:%02i.%.6i\n", m_utc[1], m_utc[2], m_utc[0], m_utc[3],
           m_utc[4], m_utc[5], m_utc[6] );
      //   else
      //      fprintf(fd, "# Date: %i-%s-%i\n", mEventDay, mname[mEventMonth].c_str(), mEventYear);

   fprintf(fd, "# Bandwith (Hz): %e\n", 1.234 /*freq_limit*/);
   fprintf(fd, "# Station: %s\n", m_fileName.c_str() /*mStationName.c_str()*/ );
   fprintf(fd, "# Target location (WGS84 longitude, latitude) (deg): %e %e\n", m_rec_lon, m_rec_lat);
   fprintf(fd, "# Actual location (WGS84 longitude, latitude) (deg): %e %e\n", m_rec_gp_lon, m_rec_gp_lat);
// distance in horizontal plane
   fprintf(fd, "# Distance from target to actual location (m): %e\n", sqrt( (mX-mGPX)*(mX-mGPX)+(mY-mGPY)*(mY-mGPY) ) );
   fprintf(fd, "# nColumns: %i\n", m_nComp+1);

   fprintf(fd, "# Column 1: Time (s)\n");
   if (m_mode == Displacement && m_xyzcomponent )
   {
     fprintf(fd, "# Column 2: X displacement (m)\n");
     fprintf(fd, "# Column 3: Y displacement (m)\n");
     fprintf(fd, "# Column 4: Z displacement (m)\n");
   }
   else if (m_mode == Displacement && !m_xyzcomponent )
   {
     fprintf(fd, "# Column 2: East-west displacement (m)\n");
     fprintf(fd, "# Column 3: North-sourth displacement (m)\n");
     fprintf(fd, "# Column 4: Up-down displacement (m)\n");
   }
   else if( m_mode == Velocity && m_xyzcomponent )
   {
     fprintf(fd, "# Column 2: X velocity (m/s)\n");
     fprintf(fd, "# Column 3: Y velocity (m/s)\n");
     fprintf(fd, "# Column 4: Z velocity (m/s)\n");
   }
   else if( m_mode == Velocity && !m_xyzcomponent )
   {
     fprintf(fd, "# Column 2: East-west velocity (m/s)\n");
     fprintf(fd, "# Column 3: Nort-south velocity (m/s)\n");
     fprintf(fd, "# Column 4: Up-down velocity (m/s)\n");
   }
   else if( m_mode == Div )
   {
     fprintf(fd, "# Column 2: divergence of displacement ()\n");
   }
   else if( m_mode == Curl )
   {
     fprintf(fd, "# Column 2: curl of displacement, component 1 ()\n");
     fprintf(fd, "# Column 3: curl of displacement, component 2 ()\n");
     fprintf(fd, "# Column 4: curl of displacement, component 3 ()\n");
//       }
   }
   else if( m_mode == Strains )
   {
     fprintf(fd, "# Column 2: xx strain component ()\n");
     fprintf(fd, "# Column 3: yy strain component ()\n");
     fprintf(fd, "# Column 4: zz strain component ()\n");
     fprintf(fd, "# Column 5: xy strain component ()\n");
     fprintf(fd, "# Column 6: xz strain component ()\n");
     fprintf(fd, "# Column 7: yz strain component ()\n");
   }
   else if( m_mode == DisplacementGradient )
   {
     fprintf(fd, "# Column 2 : dux/dx component ()\n");
     fprintf(fd, "# Column 3 : dux/dy component ()\n");
     fprintf(fd, "# Column 4 : dux/dz component ()\n");
     fprintf(fd, "# Column 5 : duy/dx component ()\n");
     fprintf(fd, "# Column 6 : duy/dy component ()\n");
     fprintf(fd, "# Column 7 : duy/dz component ()\n");
     fprintf(fd, "# Column 8 : duz/dx component ()\n");
     fprintf(fd, "# Column 9 : duz/dy component ()\n");
     fprintf(fd, "# Column 10: duz/dz component ()\n");
   }

// write the data

   if( m_xyzcomponent || (!m_xyzcomponent && m_mode == Div) )
   {
      for( int i = 0 ; i <= mLastTimeStep ; i++ )
      {
         fprintf(fd, "%e", m_shift + i*m_dt);
         for (int q=0; q<m_nComp; q++)
// AP (not always enough resolution)	    fprintf(fd, " %20.12g", mRecordedSol[q][i]);
            fprintf(fd, " %24.17e", mRecordedSol[q][i]);
         fprintf(fd, "\n");
      }
   }
   else if( m_mode == Displacement || m_mode == Velocity )
   {
      for( int i = 0 ; i <= mLastTimeStep ; i++ )
      {
         fprintf(fd, "%e", m_shift + i*m_dt);
         float_sw4 uns = m_thynrm*mRecordedSol[0][i]-m_thxnrm*mRecordedSol[1][i];
         float_sw4 uew = m_salpha*mRecordedSol[0][i]+m_calpha*mRecordedSol[1][i];
// AP (not always enough resolution)
         // fprintf(fd, " %20.12g", uew );
         // fprintf(fd, " %20.12g", uns );
         // fprintf(fd, " %20.12g", -mRecordedSol[2][i] );
         fprintf(fd, " %24.17e", uew );
         fprintf(fd, " %24.17e", uns );
         fprintf(fd, " %24.17e", -mRecordedSol[2][i] );
         fprintf(fd, "\n");
      }
   }
   else
   {
      printf("TimeSeries::write_usgs_format, Can not write ");
      if( m_mode == Strains )
         printf("strains");
      else if( m_mode == Curl )
         printf("curl");
      else if( m_mode == DisplacementGradient )
         printf("displacement gradient");
      printf(" in geographic coordinates\n" );
   }
   fclose(fd);
   }
}

//-----------------------------------------------------------------------
void TimeSeries::readFile(EW* ew, bool ignore_utc)
{
   if(!m_myPoint) return;
   std::string path;
   if(mIsRestart) path=ew->getPath()+"/";
   if(mIsRestart) path+=m_fileName+".txt";
   else path=ew->observationFilePath(m_event,m_fileName+".txt");
   std::ifstream input(path);
   CHECK_INPUT(input && m_usgsFormat,"Could not open USGS receiver " << path << ". ");
   std::vector<std::vector<double>> rows;
   std::vector<double> times;
   std::string line,description,date;
   int columns=0;
   while(std::getline(input,line)) {
      if(line.empty()) continue;
      if(line[0]=='#') {
         if(line.find("# nColumns:")==0) {
            std::istringstream number(line.substr(11)); number>>columns;
         }
         if(line.find("# Column 2:")==0 || line.find("# Column 2 :")==0) description=line;
         const auto utc=line.find("UTC");
         if(line.find("# Date:")==0 && utc!=std::string::npos) date=line.substr(utc+3);
         continue;
      }
      std::istringstream record(line);
      double time,extra;
      std::vector<double> values(m_nComp);
      bool valid=bool(record>>time) && std::isfinite(time);
      for(auto& value:values) valid=valid && bool(record>>value) && std::isfinite(value);
      CHECK_INPUT(valid && !(record>>extra),"Invalid USGS sample in " << path << ". ");
      times.push_back(time); rows.push_back(values);
   }
   CHECK_INPUT(!input.bad() && rows.size()>1 && columns==m_nComp+1,
               "Invalid USGS sample count/components in " << path << ". ");
   receiverMode quantity=Displacement;
   if(description.find("velocity")!=std::string::npos) quantity=Velocity;
   else if(description.find("divergence")!=std::string::npos) quantity=Div;
   else if(description.find("curl")!=std::string::npos) quantity=Curl;
   else if(description.find("strain")!=std::string::npos) quantity=Strains;
   else if(description.find("dux/dx")!=std::string::npos) quantity=DisplacementGradient;
   CHECK_INPUT(!description.empty() && quantity==m_mode,
               "USGS quantity does not match receiver " << m_staName << ". ");
   CHECK_INPUT((m_mode!=Displacement && m_mode!=Velocity) ||
               description.find(std::string("(")+sw4::receiver_unit(m_mode)+")")!=std::string::npos,
               "USGS units do not match receiver quantity. ");
   const bool cartesian=description.find("East-west")==std::string::npos;
   const double start=times[0],dt=times[1]-start;
   CHECK_INPUT(std::isfinite(dt) && dt>0,"Invalid USGS sampling interval. ");
   for(size_t i=0;i<times.size();++i)
      CHECK_INPUT(std::abs(times[i]-(start+i*dt))<=2e-6*std::max(std::abs(times[i]),dt),
                  "Nonuniform USGS sample times in " << path << ". ");
   if(mIsRestart) {
      CHECK_INPUT(rows.size()<=static_cast<size_t>(mAllocatedSize) &&
                  std::abs(dt-m_dt)<=2e-6*std::abs(m_dt) && cartesian==m_xyzcomponent,
                  "USGS history is incompatible with restart. ");
   }
   int utc[7];
   if(!ignore_utc) {
         int bad=0;
         std::vector<char> stamp(date.begin(),date.end()); stamp.push_back(0);
         ew->parsedate(stamp.data(),utc[0],utc[1],utc[2],utc[3],utc[4],utc[5],utc[6],bad);
         CHECK_INPUT(!date.empty() && !bad,"Invalid USGS UTC in " << path << ". ");
   }
   CHECK_INPUT(restartTimeMatches(start,utc,ignore_utc,2e-6),
               "USGS receiver time origin is incompatible with restart. ");
   if(!mIsRestart) {
      if(!ignore_utc) {
         std::copy(utc,utc+7,m_utc);
         int reference[7]; ew->get_utc(reference,m_event);
         m_t0=utc_distance(reference,m_utc);
      }
      allocateRecordingArrays(rows.size(),m_t0+start,dt);
      m_xyzcomponent=cartesian;
   }
   const double determinant=m_thynrm*m_calpha+m_thxnrm*m_salpha;
   CHECK_INPUT(cartesian || std::abs(determinant)>1e-12,"Singular geographic receiver mapping. ");
   for(size_t i=0;i<rows.size();++i) {
      for(int c=0;c<m_nComp;++c) mRecordedSol[c][i]=rows[i][c];
      if(!cartesian && sw4::receiver_vector(m_mode)) {
         const double east=rows[i][0],north=rows[i][1];
         mRecordedSol[0][i]=(m_calpha*north+m_thxnrm*east)/determinant;
         mRecordedSol[1][i]=(-m_salpha*north+m_thynrm*east)/determinant;
         mRecordedSol[2][i]=-rows[i][2];
      }
      if(mRecordedFloats)
         for(int c=0;c<m_nComp;++c) mRecordedFloats[c][i]=mRecordedSol[c][i];
   }
   mLastTimeStep=rows.size()-1;
}

//-----------------------------------------------------------------------
void TimeSeries::interpolate( TimeSeries& intpfrom )
{
// Interpolate data to the grid in this object
   int order = 4;

   float_sw4 dtfr  = intpfrom.m_dt;
   float_sw4 t0fr  = intpfrom.m_t0+intpfrom.m_shift;
   int nfrsteps = intpfrom.mLastTimeStep+1;
   for( int i= 0 ; i <= mLastTimeStep ; i++ )
   {
      float_sw4 t  = m_t0 + m_shift + i*m_dt;
      float_sw4 ir = (t-t0fr)/dtfr;
      int ie   = static_cast<int>(ir);
      int mmin = ie-order/2+1;
      int mmax = ie+order/2;
      if( m_usgsFormat )
         mRecordedSol[0][i] = mRecordedSol[1][i] = mRecordedSol[2][i] = 0;
      else
         mRecordedFloats[0][i] = mRecordedFloats[1][i] = mRecordedFloats[2][i] = 0;
      if( mmax-mmin+1 > nfrsteps )
      {
         cout << "Error in TimeSeries::interpolate : Can not interpolate, " <<
            "because the grid is too coarse " << endl;
         return;
      }

// If too far past the end of intpfrom, extrapolate constant value
      if( ie > nfrsteps + order/2 )
      {
         if( m_usgsFormat )
         {
            mRecordedSol[0][i] = mRecordedSol[0][i-1];
            mRecordedSol[1][i] = mRecordedSol[1][i-1];
            mRecordedSol[2][i] = mRecordedSol[2][i-1];
         }
         else
         {
            mRecordedFloats[0][i] = mRecordedFloats[0][i-1];
            mRecordedFloats[1][i] = mRecordedFloats[1][i-1];
            mRecordedFloats[2][i] = mRecordedFloats[2][i-1];
         }
      }
      else if( ie < 1 )
      {
// Before start of intpfrom, use first value
         if( m_usgsFormat )
         {
            mRecordedSol[0][i] = intpfrom.mRecordedSol[0][0];
            mRecordedSol[1][i] = intpfrom.mRecordedSol[1][0];
            mRecordedSol[2][i] = intpfrom.mRecordedSol[2][0];
         }
         else
         {
            mRecordedFloats[0][i] = intpfrom.mRecordedFloats[0][0];
            mRecordedFloats[1][i] = intpfrom.mRecordedFloats[1][0];
            mRecordedFloats[2][i] = intpfrom.mRecordedFloats[2][0];
         }

      }
      else
      {
         int off;
         if( mmin < 1 )
         {
            off = 1-mmin;
            mmin = mmin + off;
            mmax = mmax + off;
         }
         if( mmax > nfrsteps )
         {
            off = mmax - nfrsteps;
            mmin = mmin - off;
            mmax = mmax - off;
         }
         for( int m = mmin ; m <= mmax ; m++ )
         {
            float_sw4 cof=1;
            for( int k = mmin ; k <= mmax ; k++ )
               if( k != m )
                  cof *= (ir-k)/(m-k);

            if( m_usgsFormat && intpfrom.m_usgsFormat )
            {
               mRecordedSol[0][i] += cof*intpfrom.mRecordedSol[0][m];
               mRecordedSol[1][i] += cof*intpfrom.mRecordedSol[1][m];
               mRecordedSol[2][i] += cof*intpfrom.mRecordedSol[2][m];
            }
            else if( m_usgsFormat && !intpfrom.m_usgsFormat )
            {
               mRecordedSol[0][i] += cof*intpfrom.mRecordedFloats[0][m];
               mRecordedSol[1][i] += cof*intpfrom.mRecordedFloats[1][m];
               mRecordedSol[2][i] += cof*intpfrom.mRecordedFloats[2][m];
            }
            else if( !m_usgsFormat && intpfrom.m_usgsFormat )
            {
               mRecordedFloats[0][i] += cof*intpfrom.mRecordedSol[0][m];
               mRecordedFloats[1][i] += cof*intpfrom.mRecordedSol[1][m];
               mRecordedFloats[2][i] += cof*intpfrom.mRecordedSol[2][m];
            }
            else if( !m_usgsFormat && !intpfrom.m_usgsFormat )
            {
               mRecordedFloats[0][i] += cof*intpfrom.mRecordedFloats[0][m];
               mRecordedFloats[1][i] += cof*intpfrom.mRecordedFloats[1][m];
               mRecordedFloats[2][i] += cof*intpfrom.mRecordedFloats[2][m];
            }
         }
      }
   }
}

//-----------------------------------------------------------------------
#if defined(SW4_USE_RAJA)
// Use the native CPU observation taper on the GPU paths as well.
static float_sw4 receiver_window_weight(float_sw4 t, float_sw4 dt,
                                        float_sw4 left, float_sw4 right,
                                        float_sw4 left2, float_sw4 right2) {
  float_sw4 inverse_width = 1 / (5 * dt);
  float_sw4 weight = 0.5 * (tanh((t - left) * inverse_width) -
                            tanh((t - right) * inverse_width));
  if (left2 > 0 || right2 > 0) {
    float_sw4 second = 0.5 * (tanh((t - left2) * inverse_width) -
                              tanh((t - right2) * inverse_width));
    weight = weight >= second ? weight : second;
  }
  return weight;
}
#endif

float_sw4 TimeSeries::misfit( TimeSeries& observed, TimeSeries* diff,
                              float_sw4& dshift, float_sw4& ddshift, float_sw4& dd1shift )
{
   //-----------------------------------------------------------------------
   // Computes  misfit, as norm of difference between `this' and `observed'.
   //
   // The misfit is assumed of the form \sum_n (u_j^n - obs(t_n-s))^2, where s is a
   // shift of the observed data. The observed data are interpolated onto the grid
   // of `this' and is set to zero outside its interval of definition.
   //
   // Input: observed - Observed data.
   //
   // Output: diff     - if diff != NULL, the routine computes diff := this - observed.
   //         dshift   - Derivative of misfit w.r.t. shift parameter s.
   //         ddshift  - Second derivative of misfit w.r.t shift parameter s.
   //         dd1shirt - One term of second derivative in ddshift.
   //
   // Return value:  The misfit.
   //
   //-----------------------------------------------------------------------

   float_sw4 misfit = 0;
   dshift  = 0;
   ddshift = 0;
   dd1shift = 0;
   if( m_myPoint )
   {
// Interpolate data to this object
//      int order = 4;
      float_sw4 scale_factor=0;
      float_sw4 dscale_factor = 0, ddscale_factor = 0;

      float_sw4 mf[3], dmf[3], ddmf[3];
      float_sw4 dtfr  = observed.m_dt;
      float_sw4 t0fr  = observed.m_t0+observed.m_shift;
      int nfrsteps = observed.mLastTimeStep+1;

      bool compute_difference = (diff!=NULL);
      float_sw4** misfitsource;

#if defined(SW4_USE_RAJA) // SW4 backend


#else // SW4 backend
float**     misfitsource_float;
      float_sw4 itau;//aw, bw,
      bool dbg = false;
      if( dbg )
      {
         cout << "DBG " << m_staName << " use_win= " << m_use_win <<
            " p-win=[ " << m_winL << ", " << m_winR << "]" <<
            " s-win=[ " << m_winL2 << ", " << m_winR2 << "]" << endl;
      }


#endif // SW4 backend
if( m_use_win )
      {
         //	aw = M_PI/(m_winR-m_winL);
         //	bw = -aw*0.5*(m_winR+m_winL);

#if defined(SW4_USE_RAJA) // SW4 backend


#else // SW4 backend
itau =1/(5*m_dt);

#endif // SW4 backend
}
      if( compute_difference )
      {
         if( diff->mLastTimeStep < mLastTimeStep )
            diff->allocateRecordingArrays(mLastTimeStep,m_t0+m_shift,m_dt);
         misfitsource = diff->getRecordingArray();

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_hdf5Format )
            misfitsource_float = diff->getRecordingArrayFloats();

#endif // SW4 backend
}
      if( abs(m_t0+m_shift-(observed.m_t0+observed.m_shift)) > 100 )

#if defined(SW4_USE_RAJA) // SW4 backend
cout << "WARNING: Mismatch between observation start time and simulation "
              "start time is large. Station Tstart = "

#else // SW4 backend
cout <<"WARNING: Mismatch between observation start time and simulation start time is large. Station Tstart = "
#endif // SW4 backend
<< m_t0+m_shift << " Observation Tstart = " << observed.m_t0+observed.m_shift << endl;

      // Weight to ramp down the end of misfit.
      float_sw4 wghv;
      int p =20 ; // Number of points in ramp;
      int istart = 1; // Starting index for downward ramp.
      if( mLastTimeStep-p+1 > 1 )
         istart = mLastTimeStep-p+1;

      //      cout << "in misfit, " ;
      //      if( m_use_win )
      //	 cout << "using window= " << m_winL << " to " << m_winR << endl;
      //      else
      //	 cout << "not using window " << endl;

      //      if( m_use_x && m_use_y && m_use_z )
      //	 cout << "not excluding any component " << endl;
      //      if( !m_use_x )
      //	 cout << "excluding component x" << endl;
      //      if( !m_use_y )
      //	 cout << "excluding component y" << endl;
      //      if( !m_use_z )
      //	 cout << "excluding component z" << endl;

      //      cout << "in misfit last step = " << mLastTimeStep << " m_t0= " << m_t0 << " m_shift = " << m_shift << endl;
      //      cout << "in misfit t0fr= = " << t0fr << endl;
      for( int i= 0 ; i <= mLastTimeStep ; i++ )
      {
         wghv = 1;
         if( i >= istart )
         {
            float_sw4 arg = (mLastTimeStep-i)/(p-1.0);
            wghv = arg*arg*arg*arg*(35-84*arg+70*arg*arg-20*arg*arg*arg);
         }


         float_sw4 t  = m_t0 + m_shift + i*m_dt;
         float_sw4 ir = (t-t0fr)/dtfr;
         int ie   = static_cast<int>(ir);
         //	 int mmin = ie-order/2+1;
         //	 int mmax = ie+order/2;
         int mmin = ie-2;
         int mmax = ie+3;
         if( mmax-mmin+1 > nfrsteps )
         {
            cout << "Error in TimeSeries::misfit : Can not interpolate, " <<
               "because the grid is too coarse " << endl;
            cout << "mmin = " << mmin << endl;
            cout << "mmax = " << mmax << endl;
            cout << "nfrsteps = " << nfrsteps << endl;
            return 0.0;
         }

// Windowing and component selection
         float_sw4 wghx, wghy, wghz;
         wghx = wghy = wghz = wghv;
         if( m_use_win )
         {

#if defined(SW4_USE_RAJA) // SW4 backend
wghx = wghy = wghz = receiver_window_weight(t, m_dt, m_winL, m_winR,
                                                   m_winL2, m_winR2);

#else // SW4 backend
wghx = 0.5*(tanh((t-m_winL)*itau) - tanh((t-m_winR)*itau));
            // First window
            //	   if( t < m_winL || t > m_winR )
            //              wghx = 0;
            //	   else
            //              wghx = 0.5*(tanhf((t-m_winL)*itau) - tanhf((t-m_winR)*itau)); // old fcn: pow(cos(aw*t+bw),10.0)*wghv;

           // Second window
           if( m_winL2>0 || m_winR2>0 )
           {
              float_sw4 wgh2 = 0.5*(tanh((t-m_winL2)*itau) - tanh((t-m_winR2)*itau));
              //              if( t < m_winL2 || t > m_winR2 )
              //	         wgh2 = 0;
              //	      else
              //                 wgh2 = 0.5*(tanhf((t-m_winL2)*itau) - tanhf((t-m_winR2)*itau));
              wghx = wghx >= wgh2 ? wghx : wgh2;  // take the maximum of either window weight
           }
           wghz = wghy = wghx;
           //        std::cout << "time=" << t << " winR2=" << m_winR2 << " wghx=" << wghx << std::endl;

#endif // SW4 backend
}
         if( !m_use_x )
            wghx = 0;
         if( !m_use_y )
            wghy = 0;
         if( !m_use_z )
            wghz = 0;

         // If too far past the end of observed, set to zero.
         //	 if( ie > nfrsteps + order/2 )

#if defined(SW4_USE_RAJA) // SW4 backend
if (ie > nfrsteps - 1) {

#else // SW4 backend
if( ie > nfrsteps-1 )
         {

#endif // SW4 backend
mf[0]   = mf[1]   = mf[2]   = 0;
            dmf[0]  = dmf[1]  = dmf[2]  = 0;
            ddmf[0] = ddmf[1] = ddmf[2] = 0;
         }
         else if( ie < 1 )
         {
            // Before the starting point of the observations.
            mf[0]   = mf[1]   = mf[2]   = 0;
            dmf[0]  = dmf[1]  = dmf[2]  = 0;
            ddmf[0] = ddmf[1] = ddmf[2] = 0;
         }
         else
         {
            mf[0]   = mf[1]   = mf[2]   = 0;
            dmf[0]  = dmf[1]  = dmf[2]  = 0;
            ddmf[0] = ddmf[1] = ddmf[2] = 0;
            //	    int off;
            //	    if( mmin < 1 )
            //	    {
            //	       off = 1-mmin;
            //	       mmin = mmin + off;
            //	       mmax = mmax + off;
            //	    }
            //	    if( mmax > nfrsteps )
            //	    {
            //	       off = mmax - nfrsteps;
            //	       mmin = mmin - off;
            //	       mmax = mmax - off;
            //	    }

            float_sw4 ai, wgh[6], dwgh[6], ddwgh[6];
            if( ie < 3 )
            {

#if defined(SW4_USE_RAJA) // SW4 backend
mmin = 0;
          mmax = 4;

#else // SW4 backend
mmin = 0;
               mmax = 4;

#endif // SW4 backend
ai   = ir - (mmin+2);
               getwgh5( ai, wgh, dwgh, ddwgh );

            }
            else if( ie > nfrsteps - 4 )
            {

#if defined(SW4_USE_RAJA) // SW4 backend
mmin = nfrsteps - 5;
          mmax = nfrsteps - 1;

#else // SW4 backend
mmin = nfrsteps-5;
               mmax = nfrsteps-1;

#endif // SW4 backend
ai   = ir - (mmin+2);
               getwgh5( ai, wgh, dwgh, ddwgh );
            }
            else
            {
               ai = ir-(mmin+2);
               getwgh( ai, wgh, dwgh, ddwgh );
            }

            float_sw4 idtfr = 1/dtfr;
            float_sw4 idtfr2 = idtfr*idtfr;
            for( int m = mmin ; m <= mmax ; m++ )
            {
               if( observed.m_usgsFormat )
               {

                  mf[0]   += wgh[m-mmin]*observed.mRecordedSol[0][m];
                  mf[1]   += wgh[m-mmin]*observed.mRecordedSol[1][m];
                  mf[2]   += wgh[m-mmin]*observed.mRecordedSol[2][m];

                  dmf[0]  += dwgh[m-mmin]*observed.mRecordedSol[0][m]*idtfr;
                  dmf[1]  += dwgh[m-mmin]*observed.mRecordedSol[1][m]*idtfr;
                  dmf[2]  += dwgh[m-mmin]*observed.mRecordedSol[2][m]*idtfr;

                  ddmf[0] += ddwgh[m-mmin]*observed.mRecordedSol[0][m]*idtfr2;
                  ddmf[1] += ddwgh[m-mmin]*observed.mRecordedSol[1][m]*idtfr2;
                  ddmf[2] += ddwgh[m-mmin]*observed.mRecordedSol[2][m]*idtfr2;
               }
               else
               {
                  mf[0]   += wgh[m-mmin]*observed.mRecordedFloats[0][m];
                  mf[1]   += wgh[m-mmin]*observed.mRecordedFloats[1][m];
                  mf[2]   += wgh[m-mmin]*observed.mRecordedFloats[2][m];
                  dmf[0]  += dwgh[m-mmin]*observed.mRecordedFloats[0][m]*idtfr;
                  dmf[1]  += dwgh[m-mmin]*observed.mRecordedFloats[1][m]*idtfr;
                  dmf[2]  += dwgh[m-mmin]*observed.mRecordedFloats[2][m]*idtfr;
                  ddmf[0] += ddwgh[m-mmin]*observed.mRecordedFloats[0][m]*idtfr2;
                  ddmf[1] += ddwgh[m-mmin]*observed.mRecordedFloats[1][m]*idtfr2;
                  ddmf[2] += ddwgh[m-mmin]*observed.mRecordedFloats[2][m]*idtfr2;
               }
            }
         }
         if( m_usgsFormat )
         {
            misfit += ( (mf[0]-mRecordedSol[0][i])*(mf[0]-mRecordedSol[0][i])*wghx +
                        (mf[1]-mRecordedSol[1][i])*(mf[1]-mRecordedSol[1][i])*wghy +
                        (mf[2]-mRecordedSol[2][i])*(mf[2]-mRecordedSol[2][i])*wghz    );

            dshift -= wghx*(mf[0]-mRecordedSol[0][i])*dmf[0]+
                      wghy*(mf[1]-mRecordedSol[1][i])*dmf[1]+
                      wghz*(mf[2]-mRecordedSol[2][i])*dmf[2];

            ddshift += wghx*(mf[0]-mRecordedSol[0][i])*ddmf[0]+
                       wghy*(mf[1]-mRecordedSol[1][i])*ddmf[1]+
                       wghz*(mf[2]-mRecordedSol[2][i])*ddmf[2] +
                       wghx*dmf[0]*dmf[0]+wghy*dmf[1]*dmf[1]+wghz*dmf[2]*dmf[2];

            dd1shift += wghx*dmf[0]*dmf[0]+wghy*dmf[1]*dmf[1]+wghz*dmf[2]*dmf[2];
            if( compute_difference )
            {
               misfitsource[0][i] = wghx*(mRecordedSol[0][i]-mf[0]);
               misfitsource[1][i] = wghy*(mRecordedSol[1][i]-mf[1]);
               misfitsource[2][i] = wghz*(mRecordedSol[2][i]-mf[2]);

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_hdf5Format )
               {
                  misfitsource_float[0][i]= (float)wghx*(mRecordedSol[0][i]-mf[0]);
                  misfitsource_float[1][i]= (float)wghy*(mRecordedSol[1][i]-mf[1]);
                  misfitsource_float[2][i]= (float)wghz*(mRecordedSol[2][i]-mf[2]);
               }

#endif // SW4 backend
}
         }
         else
         {
            misfit += ( wghx*(mf[0]-mRecordedFloats[0][i])*(mf[0]-mRecordedFloats[0][i]) +
                        wghy*(mf[1]-mRecordedFloats[1][i])*(mf[1]-mRecordedFloats[1][i]) +
                        wghz*(mf[2]-mRecordedFloats[2][i])*(mf[2]-mRecordedFloats[2][i]) );

            dshift -= wghx*(mf[0]-mRecordedFloats[0][i])*dmf[0]+
                      wghy*(mf[1]-mRecordedFloats[1][i])*dmf[1]+
                      wghz*(mf[2]-mRecordedFloats[2][i])*dmf[2];

            ddshift += wghx*(mf[0]-mRecordedFloats[0][i])*ddmf[0]+
                       wghy*(mf[1]-mRecordedFloats[1][i])*ddmf[1]+
                       wghz*(mf[2]-mRecordedFloats[2][i])*ddmf[2] +
                       wghx*dmf[0]*dmf[0]+wghy*dmf[1]*dmf[1]+wghz*dmf[2]*dmf[2];

            dd1shift += wghx*dmf[0]*dmf[0]+wghy*dmf[1]*dmf[1]+wghz*dmf[2]*dmf[2];
            if( compute_difference )
            {
               misfitsource[0][i] = wghx*(mRecordedFloats[0][i]-mf[0]);
               misfitsource[1][i] = wghy*(mRecordedFloats[1][i]-mf[1]);
               misfitsource[2][i] = wghz*(mRecordedFloats[2][i]-mf[2]);

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_hdf5Format )
               {
                  misfitsource_float[0][i]= (float)wghx*(misfitsource[0][i]);
                  misfitsource_float[1][i]= (float)wghy*(misfitsource[1][i]);
                  misfitsource_float[2][i]= (float)wghz*(misfitsource[2][i]);
               }

#endif // SW4 backend
}
         }
         scale_factor += wghx*mf[0]*mf[0]+wghy*mf[1]*mf[1]+wghz*mf[2]*mf[2];
      // The observation energy changes when its time shift changes.
      dscale_factor -= 2 * (wghx * mf[0] * dmf[0] +
                            wghy * mf[1] * dmf[1] + wghz * mf[2] * dmf[2]);
      ddscale_factor += 2 * (wghx * (dmf[0] * dmf[0] + mf[0] * ddmf[0]) +
                             wghy * (dmf[1] * dmf[1] + mf[1] * ddmf[1]) +
                             wghz * (dmf[2] * dmf[2] + mf[2] * ddmf[2]));
      }
      //  scale misfit and diff-source
      if( m_misfit_scaling == 1 )
      {
         if( scale_factor == 0 )
         {

#if defined(SW4_USE_RAJA) // SW4 backend
cout << "WARNING: Observation contains zero data" << endl;

#else // SW4 backend
cout << "WARNING: Observation contains zero data" <<
               "1  win = " << m_winL << " " <<m_winR << " " <<
               m_winL2 << " " << m_winR2 <<
               " t0 = " << m_t0 << " shift= " << m_shift << endl;


#endif // SW4 backend
scale_factor=1;
         dscale_factor = ddscale_factor = 0;
         }
         float_sw4 iscale = 1/scale_factor;
      // Apply the quotient rule to the same normalized objective we return.
      float_sw4 normalized_misfit = 0.5 * misfit * iscale;
      float_sw4 normalized_dshift =
          (dshift - normalized_misfit * dscale_factor) * iscale;
      ddshift = (ddshift - normalized_misfit * ddscale_factor -
                 2 * normalized_dshift * dscale_factor) * iscale;
      dshift = normalized_dshift;
      dd1shift *= iscale;
         misfit *= iscale;
         if( compute_difference )
            for( int i=0 ; i <= mLastTimeStep ; i++ )
            {
               misfitsource[0][i] *= iscale;
               misfitsource[1][i] *= iscale;
               misfitsource[2][i] *= iscale;
            }

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( compute_difference && m_hdf5Format )
            for( int i=0 ; i <= mLastTimeStep ; i++ )
            {
               misfitsource_float[0][i] *= iscale;
               misfitsource_float[1][i] *= iscale;
               misfitsource_float[2][i] *= iscale;

#endif // SW4 backend
}

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
}
      if( dbg )
         cout << "DBG " << m_staName << " misfit= " << misfit << endl;

#endif // SW4 backend
}
   else
      misfit = 0;
   return 0.5*misfit;
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::compute_maxshift(TimeSeries& observed, bool& resolved)
{
   resolved = false;
   if (!m_myPoint)
      return 0;

   // Keep the reference lag range and coarse samples. A coarse neighbor
   // can lie beyond a sidelobe trough, so validate the stationary maximum
   // after bounded refinement rather than requiring neighbor slope signs.
   constexpr int n = 40;
   const float_sw4 limit = 2, spacing = 2 * limit / (n - 1);
   float_sw4 lags[n], scores[n], slopes[n], scale = 0;
   int best = 0;
   auto unresolved = [&](const char* reason, float_sw4 lag) {
      cout << "Unresolved travel-time window " << m_staName << ": " << reason
           << ", sampled shift " << lag << endl;
      return lag;
   };
   if (observed.mLastTimeStep < 5 || mLastTimeStep < 0 ||
       !(observed.m_dt > 0) || !std::isfinite(observed.m_dt))
      return unresolved("insufficient observation samples", 0);

   for (int i = 0; i < n; ++i)
   {
      lags[i] = -limit + i * 2 * limit / (n - 1);
      float_sw4 curvature;
      shiftfunc(observed, lags[i], scores[i], slopes[i], curvature);
      if (!std::isfinite(scores[i]) || !std::isfinite(slopes[i]))
         return unresolved("nonfinite correlation", i == 0 ? 0 : lags[best]);
      scale = std::max(scale, std::abs(scores[i]));
      if (scores[i] > scores[best])
         best = i;
   }
   const float_sw4 sampled = lags[best];
   if (!(scores[best] > 0))
      return unresolved("no positive correlation peak", sampled);

   const float_sw4 roundoff = 32 * std::numeric_limits<float_sw4>::epsilon();
   const float_sw4 score_tol = roundoff * scale;
   const float_sw4 lag_tol = std::max(float_sw4(1e-12), roundoff * limit);
   // Scaling both traces changes C and C'' together. Test relative resolution
   // so a small but identifiable peak retains the same lag.
   const float_sw4 curvature_tol = (score_tol / spacing) / spacing;

   auto refine = [&](int i, float_sw4& lag, float_sw4& score) {
      const int left = std::max(0, i - 1), right = std::min(n - 1, i + 1);
      float_sw4 lo = lags[left], hi = lags[right];
      lag = lags[i];
      for (int it = 0; it < 64; ++it)
      {
         float_sw4 slope, curvature;
         shiftfunc(observed, lag, score, slope, curvature);
         if (!std::isfinite(score) || !std::isfinite(slope) || !std::isfinite(curvature))
            return false;
         const bool maximum = curvature < -curvature_tol &&
                              std::isfinite(float_sw4(1) / curvature);
         if (maximum && std::abs(slope) <= lag_tol * -curvature &&
             lag > -limit && lag < limit && score + score_tol >= scores[i])
            return true;
         if (slope > 0)
            lo = lag;
         else if (slope < 0)
            hi = lag;
         else
            return false;
         const float_sw4 trial = maximum ? lag - slope / curvature : lo;
         const float_sw4 next = trial > lo && trial < hi ? trial : lo + (hi - lo) / 2;
         if (next == lag || next == lo || next == hi)
            return false;
         lag = next;
      }
      return false;
   };

   float_sw4 lag, score;
   if (!refine(best, lag, score))
      return unresolved("no resolved interior maximum", sampled);

   // Distinct local maxima can tie even when their sampled heights differ.
   // Check the refined heights before interpreting one lag as the arrival.
   for (int i = 0; i < n; ++i)
   {
      if (i == best)
         continue;
      // Adjacent seeds can converge to different close peaks even when
      // roundoff makes one sampled height slightly lower than its neighbor.
      if (std::abs(i - best) > 1 &&
          (!(scores[i] > 0) || (i > 0 && scores[i] < scores[i - 1]) ||
           (i + 1 < n && scores[i] < scores[i + 1])))
         continue;
      float_sw4 other_lag, other_score;
      if (refine(i, other_lag, other_score))
      {
         // Correlation sums accumulate roundoff across the trace, and a
         // refined peak can be much higher than every coarse sample.
         const float_sw4 peak_tol = roundoff * (float_sw4(mLastTimeStep) + 1) *
             std::max(scale, std::max(std::abs(score), std::abs(other_score)));
         if (std::abs(other_lag - lag) > lag_tol && other_score >= score - peak_tol)
            return unresolved("competing correlation peaks", sampled);
      }
      else if (scores[i] >= score - score_tol)
         return unresolved("competing unresolved peak", sampled);
   }
   resolved = true;
   return lag;
}

//-----------------------------------------------------------------------
void TimeSeries::shiftfunc( TimeSeries& observed, float_sw4 tshift, float_sw4 &func,
                            float_sw4 &dfunc, float_sw4& ddfunc, float_sw4** adjsrc )
{
// Interpolate data to this object

// Cross correlation function \sum w(t_n)*u(t_n)*w(t_n+tshift)*uobs(t_n+tshift)
//  w(t) is windowing function

   float_sw4 dtfr  = observed.m_dt;
   float_sw4 idtfr = 1/dtfr;
   float_sw4 idtfr2 = idtfr*idtfr;

   float_sw4 t0fr  = observed.m_t0+observed.m_shift;
   int nfrsteps = observed.mLastTimeStep+1;

   float_sw4 mf[3], dmf[3], ddmf[3];
   func = dfunc = ddfunc = 0;
   bool compute_adjsrc = adjsrc != NULL;
   //   float_sw4 scale_factor=0;


#if defined(SW4_USE_RAJA) // SW4 backend


#else // SW4 backend
float_sw4 itaufr, itau;//aw, bw,

#endif // SW4 backend
if( m_use_win )
   {
      //      aw = M_PI/(m_winR-m_winL);
      //      bw = -aw*0.5*(m_winR+m_winL);

      //      itaufr = 1/(2*dtfr);

#if defined(SW4_USE_RAJA) // SW4 backend


#else // SW4 backend
itau   = 1/(5*m_dt);
      itaufr = itau;

#endif // SW4 backend
}

   // Weight to ramp down the end of misfit.
   float_sw4 wghv;
   int p =20 ; // Number of points in ramp;
   int istart = 1; // Starting index for downward ramp.
   if( mLastTimeStep-p+1 > 1 )
      istart = mLastTimeStep-p+1;

    // allocate space for a copy

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
float** obs_windowed = new float*[observed.m_nComp];
   if( nfrsteps > 0 )
   {
      for( int q=0 ; q < observed.m_nComp; q++ )
         obs_windowed[q] = new float[nfrsteps+1];
   }
   for( int i= 0 ; i <=observed.mLastTimeStep ; i++ )  // loop over observation points
   {
      float_sw4 wghxobs, wghyobs, wghzobs;
      wghxobs = wghyobs = wghzobs=1.;
      if( m_use_win )
      {
         double tobs = i*dtfr+t0fr; // t_n+tshift in Observation time
               // Window data in this object w(t_n+tshift)
         wghxobs= 0.5*tanh((tobs-m_winL)*itaufr) - 0.5*tanh((tobs-m_winR)*itaufr);
         //         if( tobs < m_winL || tobs > m_winR )
         //            wghxobs = 0.;
         //         else
         //            wghxobs= 0.5*tanhf((tobs-m_winL)*itaufr) - 0.5*tanhf((tobs-m_winR)*itaufr);
         if(m_winL2>0 || m_winR2>0 )
         {
            float_sw4 wghobs2= 0.5*tanh((tobs-m_winL2)*itaufr) - 0.5*tanh((tobs-m_winR2)*itaufr);   //windowing of waveform
            //            if( tobs < m_winL2 || tobs > m_winR2 )
            //               wghobs2 = 0;
            //            else
            //               wghobs2= 0.5*tanhf((tobs-m_winL2)*itaufr) - 0.5*tanhf((tobs-m_winR2)*itaufr);   //windowing of waveform

            wghxobs = (wghxobs >= wghobs2? wghxobs : wghobs2);  // take the maximum of either window weight
         }
         wghzobs = wghyobs = wghxobs;
      } // if use_win

      if( !m_use_x )
         wghxobs = 0;
      if( !m_use_y )
         wghyobs = 0;
      if( !m_use_z )
         wghzobs = 0;

      if( observed.m_usgsFormat )
      {
         obs_windowed[0][i] = observed.mRecordedSol[0][i];
         obs_windowed[1][i] = observed.mRecordedSol[1][i];
         obs_windowed[2][i] = observed.mRecordedSol[2][i];
      }
      else
      {
         obs_windowed[0][i] = observed.mRecordedFloats[0][i];
         obs_windowed[1][i] = observed.mRecordedFloats[1][i];
         obs_windowed[2][i] = observed.mRecordedFloats[2][i];
      }
      //      if( !compute_adjsrc )
      {
         obs_windowed[0][i] *= wghxobs;
         obs_windowed[1][i] *= wghyobs;
         obs_windowed[2][i] *= wghzobs;
      }
   }

#endif // SW4 backend
for( int i= 0 ; i <= mLastTimeStep ; i++ )
   {
      wghv = 1;
      if( i >= istart )
      {
         float_sw4 arg = (mLastTimeStep-i)/(p-1.0);
         wghv = arg*arg*arg*arg*(35-84*arg+70*arg*arg-20*arg*arg*arg);
      }
      float_sw4 t  = m_t0 + m_shift + i*m_dt + tshift;
      float_sw4 ir = (t-t0fr)/dtfr;
      // Here t is t_n+tshift, t_n is time in this object.
      //   ir is grid point index in observed object that correspond to t_n+tshift
      //  need to evaluate the observed data at this grid point.
      // Test observation support before converting a Newton trial to an index.
      int ie = 0;
      if (ir >= 1 && ir < static_cast<double>(nfrsteps) + 1)
         ie = static_cast<int>(ir);
      int mmin = ie-2;
      int mmax = ie+3;
      if( mmax-mmin+1 > nfrsteps )
      {
         cout << "Error in TimeSeries::shiftfunc : Can not interpolate, " <<
            "because the grid is too coarse " << endl;
         cout << "mmin = " << mmin << endl;
         cout << "mmax = " << mmax << endl;
         cout << "nfrsteps = " << nfrsteps << endl;
         return;
      }
// Windowing and component selection
      float_sw4 wghx, wghy, wghz;
      wghx = wghy = wghz = wghv;
      if( m_use_win )
      {
         // Window data in this object w(t_n)

#if defined(SW4_USE_RAJA) // SW4 backend
wghx = wghy = wghz = receiver_window_weight(t - tshift, m_dt,
                                                 m_winL, m_winR, m_winL2, m_winR2);

#else // SW4 backend
wghx = 0.5*tanh((t-tshift-m_winL)*itau) - 0.5*tanh((t-tshift-m_winR)*itau);
         //	 if( t-tshift < m_winL || t-tshift > m_winR )
         //	    wghx = 0;
         //	 else
         //            wghx = 0.5*tanhf((t-tshift-m_winL)*itau) - 0.5*tanhf((t-tshift-m_winR)*itau);
         if( m_winL2>0 || m_winR2>0)
         {
            float_sw4 wgh2= 0.5*tanh((t-tshift-m_winL2)*itau) - 0.5*tanh((t-tshift-m_winR2)*itau);
            //            if( t-tshift < m_winL2 || t-tshift > m_winR2 )
            //	         wgh2 = 0;
            //            else
            //               wgh2= 0.5*tanhf((t-tshift-m_winL2)*itau) - 0.5*tanhf((t-tshift-m_winR2)*itau);
            wghx = (wghx >= wgh2? wghx : wgh2);  // take the maximum of either window weight
         }
         wghz = wghy = wghx;

#endif // SW4 backend
}
      if( !m_use_x )
         wghx = 0;
      if( !m_use_y )
         wghy = 0;
      if( !m_use_z )
         wghz = 0;

// Set to zero before the starting point of the observations, or past end of observed data.
      mf[0]   = mf[1]   = mf[2]   = 0;
      dmf[0]  = dmf[1]  = dmf[2]  = 0;
      ddmf[0] = ddmf[1] = ddmf[2] = 0;
      if(  1 <= ie && ie <= nfrsteps )
      {
         float_sw4 ai, wgh[6], dwgh[6], ddwgh[6];
         if( ie < 3 )
         {

#if defined(SW4_USE_RAJA) // SW4 backend
mmin = 0;
        mmax = 4;

#else // SW4 backend
mmin = 0;
            mmax = 4;

#endif // SW4 backend
ai   = ir - (mmin+2);
            getwgh5( ai, wgh, dwgh, ddwgh );
         }
         else if( ie > nfrsteps - 4 )
         {

#if defined(SW4_USE_RAJA) // SW4 backend
mmin = nfrsteps - 5;
        mmax = nfrsteps - 1;

#else // SW4 backend
mmin = nfrsteps-5;
            mmax = nfrsteps-1;

#endif // SW4 backend
ai   = ir - (mmin+2);
            getwgh5( ai, wgh, dwgh, ddwgh );
         }
         else
         {
            ai = ir-(mmin+2);
            getwgh( ai, wgh, dwgh, ddwgh );
         }
         for( int m = mmin ; m <= mmax ; m++ )
         {

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
mf[0]   += wgh[m-mmin]*obs_windowed[0][m];
            mf[1]   += wgh[m-mmin]*obs_windowed[1][m];
            mf[2]   += wgh[m-mmin]*obs_windowed[2][m];


#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 wghxobs, wghyobs, wghzobs;
        wghxobs = wghyobs = wghzobs = 1;
        if (m_use_win) {
          double tobs = m * dtfr + t0fr;  // t_n+tshift in Observation time
          // Window data in this object w(t_n+tshift)

#else // SW4 backend
dmf[0]  += dwgh[m-mmin]*obs_windowed[0][m]*idtfr;
            dmf[1]  += dwgh[m-mmin]*obs_windowed[1][m]*idtfr;
            dmf[2]  += dwgh[m-mmin]*obs_windowed[2][m]*idtfr;


#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
wghxobs = wghyobs = wghzobs = receiver_window_weight(tobs, m_dt,
                                                        m_winL, m_winR, m_winL2, m_winR2);
        }

        if (observed.m_usgsFormat) {
          mf[0] += wgh[m - mmin] * observed.mRecordedSol[0][m] * wghxobs;
          mf[1] += wgh[m - mmin] * observed.mRecordedSol[1][m] * wghyobs;
          mf[2] += wgh[m - mmin] * observed.mRecordedSol[2][m] * wghzobs;

          dmf[0] +=
              dwgh[m - mmin] * observed.mRecordedSol[0][m] * idtfr * wghxobs;
          dmf[1] +=
              dwgh[m - mmin] * observed.mRecordedSol[1][m] * idtfr * wghyobs;
          dmf[2] +=
              dwgh[m - mmin] * observed.mRecordedSol[2][m] * idtfr * wghzobs;

          ddmf[0] +=
              ddwgh[m - mmin] * observed.mRecordedSol[0][m] * idtfr2 * wghxobs;
          ddmf[1] +=
              ddwgh[m - mmin] * observed.mRecordedSol[1][m] * idtfr2 * wghyobs;
          ddmf[2] +=
              ddwgh[m - mmin] * observed.mRecordedSol[2][m] * idtfr2 * wghzobs;
        } else {
          mf[0] += wgh[m - mmin] * observed.mRecordedFloats[0][m] * wghxobs;
          mf[1] += wgh[m - mmin] * observed.mRecordedFloats[1][m] * wghyobs;
          mf[2] += wgh[m - mmin] * observed.mRecordedFloats[2][m] * wghzobs;

          dmf[0] +=
              dwgh[m - mmin] * observed.mRecordedFloats[0][m] * idtfr * wghxobs;
          dmf[1] +=
              dwgh[m - mmin] * observed.mRecordedFloats[1][m] * idtfr * wghyobs;
          dmf[2] +=
              dwgh[m - mmin] * observed.mRecordedFloats[2][m] * idtfr * wghzobs;

          ddmf[0] += ddwgh[m - mmin] * observed.mRecordedFloats[0][m] * idtfr2 *
                     wghxobs;
          ddmf[1] += ddwgh[m - mmin] * observed.mRecordedFloats[1][m] * idtfr2 *
                     wghyobs;
          ddmf[2] += ddwgh[m - mmin] * observed.mRecordedFloats[2][m] * idtfr2 *
                     wghzobs;
        }

#else // SW4 backend
ddmf[0] += ddwgh[m-mmin]*obs_windowed[0][m]*idtfr2;
            ddmf[1] += ddwgh[m-mmin]*obs_windowed[1][m]*idtfr2;
            ddmf[2] += ddwgh[m-mmin]*obs_windowed[2][m]*idtfr2;


#endif // SW4 backend
}
      }
      if( m_usgsFormat )
      {
         func += ( mf[0]*mRecordedSol[0][i]*wghx +
                   mf[1]*mRecordedSol[1][i]*wghy +
                   mf[2]*mRecordedSol[2][i]*wghz   );
         dfunc += ( dmf[0]*mRecordedSol[0][i]*wghx +
                    dmf[1]*mRecordedSol[1][i]*wghy +
                    dmf[2]*mRecordedSol[2][i]*wghz   );
         ddfunc += ( ddmf[0]*mRecordedSol[0][i]*wghx +
                     ddmf[1]*mRecordedSol[1][i]*wghy +
                     ddmf[2]*mRecordedSol[2][i]*wghz   );
      }
      else
      {
         func += ( mf[0]*mRecordedFloats[0][i]*wghx +
                   mf[1]*mRecordedFloats[1][i]*wghy +
                   mf[2]*mRecordedFloats[2][i]*wghz );
         dfunc += ( dmf[0]*mRecordedFloats[0][i]*wghx +
                    dmf[1]*mRecordedFloats[1][i]*wghy +
                    dmf[2]*mRecordedFloats[2][i]*wghz );
         ddfunc += ( ddmf[0]*mRecordedFloats[0][i]*wghx +
                     ddmf[1]*mRecordedFloats[1][i]*wghy +
                     ddmf[2]*mRecordedFloats[2][i]*wghz );
      }
      //      scale_factor += wghx*mf[0]*mf[0] + wghy*mf[1]*mf[1] + wghz*mf[2]*mf[2];

      if( compute_adjsrc )
      {
         adjsrc[0][i] = -tshift*wghx*dmf[0];
         adjsrc[1][i] = -tshift*wghy*dmf[1];
         adjsrc[2][i] = -tshift*wghz*dmf[2];
      }
   }
   if( compute_adjsrc )
   {

      const float_sw4 iddf = 1 / ddfunc;
for( int i= 0 ; i <= mLastTimeStep ; i++ )
      {
         adjsrc[0][i] *= iddf;
         adjsrc[1][i] *= iddf;
         adjsrc[2][i] *= iddf;
      }

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
}
   if(obs_windowed)
   {
      for (int q=0; q<observed.m_nComp; q++)
      {
         if (obs_windowed[q])
            delete [] obs_windowed[q];
      }
      delete [] obs_windowed;

#endif // SW4 backend
}
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::misfit2(TimeSeries& observed, TimeSeries* diff, bool* resolved)
{
   if (resolved)
      *resolved = false;
   if (!m_myPoint)
      return 0;

#if defined(SW4_USE_RAJA) // SW4 backend
if (abs(m_t0 + m_shift - (observed.m_t0 + observed.m_shift)) > 100)
      cout << "WARNING: Mismatch between observation start time and simulation "
              "start time is large. "

#else // SW4 backend
if( abs(m_t0+m_shift-(observed.m_t0+observed.m_shift)) > 100 )
      {
         cout <<"WARNING: Mismatch between observation start time and simulation start time is large. "
#endif // SW4 backend
<<
                    "Station Tstart = " << m_t0+m_shift <<
               " Observation Tstart = " << observed.m_t0+observed.m_shift << endl;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
cout << "station utc = " << m_utc[0] << " " << m_utc[1] << " " << m_utc[2]
              << m_utc[3] << " " << m_utc[4] << " " << m_utc[5] << " " << m_utc[6] << endl;
         int sutc[7];
         m_ew->get_utc(sutc);
         cout << "simulation utc = " << sutc[0] << " " << sutc[1] << " " << sutc[2]
              << sutc[3] << " " << sutc[4] << " " << sutc[5] << " " << sutc[6] << endl;
         cout << "Observation t0 = " <<observed.m_t0 << " shift= " << observed.m_shift << endl;
         cout << " station  t0 = " << m_t0 << " shift= " << m_shift << endl;
      }

#endif // SW4 backend

   bool valid;
   const float_sw4 lag = compute_maxshift(observed, valid);
   if (resolved)
      *resolved = valid;
   if (diff)
   {
      if (diff->mLastTimeStep < mLastTimeStep)
         diff->allocateRecordingArrays(mLastTimeStep, m_t0 + m_shift, m_dt);
      float_sw4** source = diff->getRecordingArray();
      if (valid)
      {
         float_sw4 score, slope, curvature;
         shiftfunc(observed, lag, score, slope, curvature, source);
      }
      else
         for (int q = 0; q < 3; ++q)
            std::fill_n(source[q], mLastTimeStep + 1, 0);
   }
   return valid ? 0.5 * lag * lag : 0;
}

//-----------------------------------------------------------------------
TimeSeries* TimeSeries::copy( EW* a_ew, string filename, bool addname )
{
   string hdf5name = m_hdf5Name;
   if( addname )
   {
      hdf5name = m_hdf5Name + filename;
      filename = m_fileName + filename;
   }

   TimeSeries* retval = new TimeSeries( a_ew, filename, m_staName, m_mode, m_sacFormat, m_usgsFormat, m_hdf5Format, hdf5name,
                                        mX, mY, mZ, m_zRelativeToTopography, mWriteEvery, mDownSample, m_xyzcomponent, m_event );
   retval->m_t0    = m_t0;
   retval->m_dt    = m_dt;
   retval->m_shift = m_shift;
   retval->mAllocatedSize = mAllocatedSize;
   retval->mLastTimeStep  = mLastTimeStep;
   //   if( m_myPoint )
   //      cout << "In copy, xyz = " << m_xyzcomponent << endl;
   retval->m_scalefactor = m_scalefactor;
   retval->m_compute_scalefactor = m_compute_scalefactor;
   retval->m_misfit_scaling = m_misfit_scaling;

#ifdef USE_HDF5
   // Record the number of timesteps for HDF5 dset space allocation
   retval->m_nsteps = m_nsteps;
#endif

// Component rotation:
   retval->m_calpha = m_calpha;
   retval->m_salpha = m_salpha;
   retval->m_thxnrm = m_thxnrm;
   retval->m_thynrm = m_thynrm;
//   retval->m_xyzcomponent = m_xyzcomponent;

// UTC time reference point:
   for( int c=0; c < 7; c++ )
      retval->m_utc[c] = m_utc[c];

// windows and exclusions
   retval->m_use_win = m_use_win;
   retval->m_winL = m_winL;
   retval->m_winR = m_winR;

   retval->m_winL2 = m_winL2;
   retval->m_winR2 = m_winR2;
retval->m_use_x = m_use_x;
   retval->m_use_y = m_use_y;
   retval->m_use_z = m_use_z;
   if( m_myPoint )
   {
      if( m_sacFormat )
      {
         // Overwrite pointers, don't want to copy them.
         retval->mRecordedFloats = new float*[m_nComp];
         if( mAllocatedSize > 0 )
         {
            for( int q=0 ; q < m_nComp ; q++ )
               retval->mRecordedFloats[q] = new float[mAllocatedSize];
            for( int q=0 ; q < m_nComp ; q++ )
               for( int i=0 ; i < mAllocatedSize ; i++ )
                  retval->mRecordedFloats[q][i] = mRecordedFloats[q][i];
         }
         else
         {
            for( int q=0 ; q < m_nComp ; q++ )
               retval->mRecordedFloats[q] = NULL;
         }
      }
      else
      {
         retval->mRecordedSol = new float_sw4*[m_nComp];

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_hdf5Format )
            retval->mRecordedFloats = new float*[m_nComp];

#endif // SW4 backend
if( mAllocatedSize > 0 )
         {
            for( int q=0 ; q < m_nComp ; q++ )
               retval->mRecordedSol[q] = new float_sw4[mAllocatedSize];
            for( int q=0 ; q < m_nComp ; q++ )
               for( int i=0 ; i < mAllocatedSize ; i++ )
                  retval->mRecordedSol[q][i] = mRecordedSol[q][i];

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if( m_hdf5Format )
            {
               for( int q=0 ; q < m_nComp ; q++ )
                  retval->mRecordedFloats[q] = new float[mAllocatedSize];
               for( int q=0 ; q < m_nComp ; q++ )
                  for( int i=0 ; i < mAllocatedSize ; i++ )
                     retval->mRecordedFloats[q][i] = mRecordedFloats[q][i];
            }

#endif // SW4 backend
}
         else
         {
            for( int q=0 ; q < m_nComp ; q++ )
               retval->mRecordedSol[q] = NULL;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
if(m_hdf5Format)
            {
               for( int q=0 ; q < m_nComp ; q++ )
                  retval->mRecordedFloats[q] = NULL;
            }

#endif // SW4 backend
}
      }
   }
   return retval;
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::arrival_time( float_sw4 lod )
{
  // Assume three components
   if( m_nComp != 3 )
   {

#if defined(SW4_USE_RAJA) // SW4 backend
cout << "ERROR: TimeSeries::arrival_time: Number of components must be "
            "three";

#else // SW4 backend
cout << "ERROR: TimeSeries::arrival_time: Number of components must be three";

#endif // SW4 backend
cout << " not " << m_nComp << endl;
      return -1;
   }

   float_sw4* maxes = new float_sw4[m_nComp];
   for( int c=0 ; c < m_nComp ; c++ )
      maxes[c] = 0;

   int n;
   if( m_usgsFormat )
   {
      for( int i=0 ; i <= mLastTimeStep ; i++ )
         for( int c=0 ; c < m_nComp ; c++ )
            if( fabs(mRecordedSol[c][i]) > maxes[c] )
               maxes[c] = fabs(mRecordedSol[c][i]);
      n=0;
  //            cout << "max = " << maxes[0] << " " << maxes[1] << " " << maxes[2] << endl;
      while( fabs(mRecordedSol[0][n])<maxes[0]*lod &&
             fabs(mRecordedSol[1][n])<maxes[1]*lod &&
             fabs(mRecordedSol[2][n])<maxes[2]*lod &&
             n < mLastTimeStep )
         n++;
   }
   else
   {
      for( int i=0 ; i <= mLastTimeStep ; i++ )
         for( int c=0 ; c < m_nComp ; c++ )
            if( fabs(mRecordedFloats[c][i]) > maxes[c] )
               maxes[c] = fabs(mRecordedFloats[c][i]);
      n=0;
      while( fabs(mRecordedFloats[0][n])<maxes[0]*lod &&
             fabs(mRecordedFloats[1][n])<maxes[1]*lod &&
             fabs(mRecordedFloats[2][n])<maxes[2]*lod &&
             n < mLastTimeStep )
         n++;
   }

   delete[] maxes;
   return m_t0 + m_shift + n*m_dt;
}

//-----------------------------------------------------------------------
void TimeSeries::use_as_forcing( int n, std::vector<Sarray>& f,
                                 std::vector<float_sw4> & h, float_sw4 dt,

#if defined(SW4_USE_RAJA) // SW4 backend
Sarray& Jac, bool topography_exists) {
  // Use at grid point, n, in the grid of this object.

#else // SW4 backend
vector<Sarray>& Jac, bool topography_exists )
{
   // Use at grid point, n, in the grid of this object.

#endif // SW4 backend
if( m_myPoint )
   {
      float_sw4 normwgh[4]={17.0/48.0, 59.0/48.0, 43.0/48.0, 49.0/48.0 };
      float_sw4 ih3 = 1.0/(h[m_grid0]*h[m_grid0]*h[m_grid0]);

#if defined(SW4_USE_RAJA) // SW4 backend
if (topography_exists && m_grid0 == h.size() - 1)
      ih3 = 1.0 / Jac(m_i0, m_j0, m_k0);

    //      float_sw4 ih3 = 1.0;

#else // SW4 backend
if( topography_exists && m_grid0 >= m_ew->mNumberOfCartesianGrids )
         ih3 = 1.0/Jac[m_grid0](m_i0,m_j0,m_k0);

      //      float_sw4 ih3 = 1.0;

#endif // SW4 backend
float_sw4 iwgh = 1.0;
      if( 1 <= m_k0 && m_k0 <= 4  )
         iwgh = 1.0/normwgh[m_k0-1];
      ih3 *= iwgh;
      // Compensate for  dt^4/12 factor in forward corrector step.
      ih3 *= 12/(dt*dt);
      //      n = static_cast<int>(round( (t-m_t0)/m_dt ));
      if( n >= 0 && n <= mLastTimeStep )
      {
         f[m_grid0](1,m_i0,m_j0,m_k0) -= mRecordedSol[0][n]*ih3;
         f[m_grid0](2,m_i0,m_j0,m_k0) -= mRecordedSol[1][n]*ih3;
         f[m_grid0](3,m_i0,m_j0,m_k0) -= mRecordedSol[2][n]*ih3;
      }
   }
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::product( TimeSeries& ts ) const
{
   // No weighting, use if one of the time series already has
   // been multiplied by wgh, such as returned by the mistfit function
   float_sw4 prod = 0;
   if( mLastTimeStep == ts.mLastTimeStep )
   {
#pragma omp parallel for reduction(+:prod)
      for( int i= 0 ; i <= mLastTimeStep ; i++ )
      {
         prod += ts.mRecordedSol[0][i]*mRecordedSol[0][i] +
            ts.mRecordedSol[1][i]*mRecordedSol[1][i] +
            ts.mRecordedSol[2][i]*mRecordedSol[2][i];
      }
   }
   else
      cout << "TimeSeries::product: Error time series have incompatible sizes" << endl;
   return prod;
}

//-----------------------------------------------------------------------
//float_sw4 TimeSeries::product_wgh( TimeSeries& ts ) const
//{
//   // Product which uses weighting, for computing Hessian
//   float_sw4 prod = 0;
//   if( mLastTimeStep == ts.mLastTimeStep )
//   {
//   // Weight to ramp down the end of misfit.
//      int p =20 ; // Number of points in ramp;
//      int istart = 1;
//      if( mLastTimeStep-p+1 > 1 )
//	 istart = mLastTimeStep-p+1;

//#pragma omp parallel for reduction(+:prod)
//      for( int i= 0 ; i <= mLastTimeStep ; i++ )
//      {
//	 float_sw4 wghv = 1;
//	 if( i >= istart )
//	 {
//	    float_sw4 arg = (mLastTimeStep-i)/(p-1.0);
//	    wghv = arg*arg*arg*arg*(35-84*arg+70*arg*arg-20*arg*arg*arg);
//	 }
//
//// Windowing and component selection
//         float_sw4 wghx, wghy, wghz;
//	 wghx = wghy = wghz = wghv;
//         float_sw4 t = m_t0 + i*m_dt;
//         if( m_use_win && (t < m_winL || t > m_winR) )
//	    wghx = wghy = wghz = 0;
//         if( !m_use_x )
//	    wghx = 0;
//         if( !m_use_y )
//	    wghy = 0;
//         if( !m_use_z )
//	    wghz = 0;
//
//	 prod += (ts.mRecordedSol[0][i]*mRecordedSol[0][i]*wghx +
//  	          ts.mRecordedSol[1][i]*mRecordedSol[1][i]*wghy +
//	          ts.mRecordedSol[2][i]*mRecordedSol[2][i]*wghz );
//      }
//   }
//   else
//      cout << "TimeSeries::product_wgh: Error time series have incompatible sizes" << endl;
//   return prod;
//}

//-----------------------------------------------------------------------
#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 TimeSeries::product_wgh(TimeSeries& ts) const {
  // Product which uses weighting, for computing Hessian
  float_sw4 prod = 0;
  if (mLastTimeStep == ts.mLastTimeStep) {
    // Weight to ramp down the end of misfit.
    int p = 20;  // Number of points in ramp;
    int istart = 1;
    if (mLastTimeStep - p + 1 > 1) istart = mLastTimeStep - p + 1;

#pragma omp parallel for reduction(+ : prod)
    for (int i = 0; i <= mLastTimeStep; i++) {
      float_sw4 wghv = 1;
      if (i >= istart) {
        float_sw4 arg = (mLastTimeStep - i) / (p - 1.0);
        wghv = arg * arg * arg * arg *
               (35 - 84 * arg + 70 * arg * arg - 20 * arg * arg * arg);
      }

      // Windowing and component selection

#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 wghx, wghy, wghz;
      wghx = wghy = wghz = wghv;
      float_sw4 t = m_t0 + i * m_dt;
      if (m_use_win) wghx = wghy = wghz = receiver_window_weight(t, m_dt,
                                                               m_winL, m_winR, m_winL2, m_winR2);
      if (!m_use_x) wghx = 0;
      if (!m_use_y) wghy = 0;
      if (!m_use_z) wghz = 0;


#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
prod += (ts.mRecordedSol[0][i] * mRecordedSol[0][i] * wghx +
               ts.mRecordedSol[1][i] * mRecordedSol[1][i] * wghy +
               ts.mRecordedSol[2][i] * mRecordedSol[2][i] * wghz);

#else // SW4 backend
void TimeSeries::add( TimeSeries& A, TimeSeries& B, double wghA, double wghB )
{

   if( m_myPoint )
   {
      if( A.mLastTimeStep > B.mLastTimeStep )
      {
         if( mAllocatedSize != A.mAllocatedSize )
         {
            mLastTimeStep  = A.mLastTimeStep;
            mAllocatedSize = A.mAllocatedSize;
            for( int q=0 ; q < m_nComp ; q++ )
            {
               delete[] mRecordedSol[q];
               mRecordedSol[q] = new float_sw4[mAllocatedSize];

#endif // SW4 backend
}

#if defined(SW4_USE_RAJA) // SW4 backend
} else
    cout << "TimeSeries::product_wgh: Error time series have incompatible sizes"
         << endl;
  return prod;
#else // SW4 backend
}
         for( int i = 0 ; i <= B.mLastTimeStep ; i++ )
         {
            mRecordedSol[0][i] = wghA*A.mRecordedSol[0][i]+wghB*B.mRecordedSol[0][i];
            mRecordedSol[1][i] = wghA*A.mRecordedSol[1][i]+wghB*B.mRecordedSol[1][i];
            mRecordedSol[2][i] = wghA*A.mRecordedSol[2][i]+wghB*B.mRecordedSol[2][i];
         }
         for( int i = B.mLastTimeStep+1 ; i <= mLastTimeStep ; i++ )
         {
            mRecordedSol[0][i] = wghA*A.mRecordedSol[0][i];
            mRecordedSol[1][i] = wghA*A.mRecordedSol[1][i];
            mRecordedSol[2][i] = wghA*A.mRecordedSol[2][i];
         }
      }
      else
      {
         if( mAllocatedSize != B.mAllocatedSize )
         {
            mLastTimeStep  = B.mLastTimeStep;
            mAllocatedSize = B.mAllocatedSize;
            for( int q=0 ; q < m_nComp ; q++ )
            {
               delete[] mRecordedSol[q];
               mRecordedSol[q] = new float_sw4[mAllocatedSize];
            }
         }
         for( int i= 0 ; i <= A.mLastTimeStep ; i++ )
         {
            mRecordedSol[0][i] = wghA*A.mRecordedSol[0][i]+wghB*B.mRecordedSol[0][i];
            mRecordedSol[1][i] = wghA*A.mRecordedSol[1][i]+wghB*B.mRecordedSol[1][i];
            mRecordedSol[2][i] = wghA*A.mRecordedSol[2][i]+wghB*B.mRecordedSol[2][i];
         }
         for( int i= A.mLastTimeStep+1 ; i <= mLastTimeStep ; i++ )
         {
            mRecordedSol[0][i] = wghB*B.mRecordedSol[0][i];
            mRecordedSol[1][i] = wghB*B.mRecordedSol[1][i];
            mRecordedSol[2][i] = wghB*B.mRecordedSol[2][i];
         }
      }
   }
#endif // SW4 backend
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::utc_distance( int utc1[7], int utc2[7] )
{
   // Compute time in seconds between two [y,M,d,h,m,s,ms] times
   // returns utc2-utc1 in seconds.

   int start[7], finish[7];
   int c=0;
   while( c <= 6 && utc1[c] == utc2[c] )
      c++;
   if( c == 7 )
      // Identical times
      return 0;
   else
   {
      bool onesmallest;
      if( utc1[c] < utc2[c] )
         for( int k= 0 ; k <7 ;k++)
         {
            start[k] = utc1[k];
            finish[k] = utc2[k];
            onesmallest = true;
         }
      else
         for( int k= 0 ; k <7 ;k++)
         {
            start[k] = utc2[k];
            finish[k] = utc1[k];
            onesmallest = false;
         }
      float_sw4 d = 0;
      if( c <= 1 )
      {
         // different month or year, count days
         d = 0;
         while( !(start[0]==finish[0] && start[1]==finish[1]) )
         {
            dayinc( start );
            d++;
         }
      }
      d = d + finish[2]-start[2];
      // Convert days,min,secs, and msecs to seconds
      float_sw4 sg = 1;
      if( !onesmallest )
         sg = -1;
      int ls = leap_second_correction(start,finish);
      return sg*(86400.0*d + (finish[3]-start[3])*3600.0 + (finish[4]-start[4])*60.0 +
                 (finish[5]-start[5]) +
(finish[6]-start[6])*1e-6 + ls);

}
}

//-----------------------------------------------------------------------
void TimeSeries::dayinc( int date[7] )
{
   date[2]++;
   if( date[2] > lastofmonth( date[0], date[1] ) )
   {
      date[2] = 1;
      date[1]++;
   }
   if( date[1] > 12 )
   {
      date[2] = date[1] = 1;
      date[0]++;
   }
}

//-----------------------------------------------------------------------
int TimeSeries::lastofmonth( int year, int month )
{
   int days;
   int leapyear=0;
   leapyear = ( year % 400 == 0 ) || ( (year % 4 == 0) && !(year % 100 == 0) );
   if( month == 2 )
      days = 28 + leapyear;
   else if( month==4 || month==6 || month==9 || month==11 )
      days = 30;
   else
      days = 31;
   return days;
}

//-----------------------------------------------------------------------
int TimeSeries::utccompare( int utc1[7], int utc2[7] )
{
   int c = 0;
   int retval;
   while( utc1[c] == utc2[c] && c <= 6 )
      c++;
   if( c == 7 )
      retval=0;
   else
   {
      if( utc1[c] < utc2[c] )
         retval=-1;
      else
         retval=1;
   }
   return retval;
}

//-----------------------------------------------------------------------
int TimeSeries::leap_second_correction( int utc1[7], int utc2[7] )
// Count the number of leap seconds between two utc times.
{
   int* leap_sec_y, *leap_sec_m;
   int nls = 25;
   leap_sec_y = new int[nls];
   leap_sec_m = new int[nls];
   // Table of UTC leap seconds, added at the end of june (6) or december (12)
   leap_sec_y[0] = 1972;
   leap_sec_m[0] = 6;
   leap_sec_y[1] = 1972;
   leap_sec_m[1] = 12;
   leap_sec_y[2] = 1973;
   leap_sec_m[2] = 12;
   leap_sec_y[3] = 1974;
   leap_sec_m[3] = 12;
   leap_sec_y[4] = 1975;
   leap_sec_m[4] = 12;
   leap_sec_y[5] = 1976;
   leap_sec_m[5] = 12;
   leap_sec_y[6] = 1977;
   leap_sec_m[6] = 12;
   leap_sec_y[7] = 1978;
   leap_sec_m[7] = 12;
   leap_sec_y[8] = 1979;
   leap_sec_m[8] = 12;
   leap_sec_y[9] = 1981;
   leap_sec_m[9] = 6;
   leap_sec_y[10] = 1982;
   leap_sec_m[10] = 6;
   leap_sec_y[11] = 1983;
   leap_sec_m[11] = 6;
   leap_sec_y[12] = 1985;
   leap_sec_m[12] = 6;
   leap_sec_y[13] = 1987;
   leap_sec_m[13] = 12;
   leap_sec_y[14] = 1989;
   leap_sec_m[14] = 12;
   leap_sec_y[15] = 1990;
   leap_sec_m[15] = 12;
   leap_sec_y[16] = 1992;
   leap_sec_m[16] = 6;
   leap_sec_y[17] = 1993;
   leap_sec_m[17] = 6;
   leap_sec_y[18] = 1994;
   leap_sec_m[18] = 6;
   leap_sec_y[19] = 1995;
   leap_sec_m[19] = 12;
   leap_sec_y[20] = 1997;
   leap_sec_m[20] = 6;
   leap_sec_y[21] = 1998;
   leap_sec_m[21] = 12;
   leap_sec_y[22] = 2005;
   leap_sec_m[22] = 12;
   leap_sec_y[23] = 2008;
   leap_sec_m[23] = 12;
   leap_sec_y[24] = 2012;
   leap_sec_m[24] = 6;
   int leaps[7];
   leaps[2] = 30;
   leaps[3] = 23;
   leaps[4] = 59;
   leaps[5] = 60;
   leaps[6] = 00;
   int start[7], end[7];
   if( utccompare(utc1,utc2) <= 0 )
      for( int c=0 ; c < 7 ;c++ )
      {
         start[c] = utc1[c];
         end[c]   = utc2[c];
      }
   else
      for( int c=0 ; c < 7 ;c++ )
      {
         start[c] = utc2[c];
         end[c]   = utc1[c];
      }

   int l, lstart, lend;
   l = 0;
   leaps[0] = leap_sec_y[l];
   leaps[1] = leap_sec_m[l];
   leaps[2] = leap_sec_m[l] == 6 ? 30 : 31;
   while( l <= nls-1 && utccompare(start,leaps) >= 0 )
   {
      l++;
      if( l <= nls-1 )
      {
         leaps[0] = leap_sec_y[l];
         leaps[1] = leap_sec_m[l];
         leaps[2] = leap_sec_m[l] == 6 ? 30 : 31;
      }
   }
   lstart = l;
   //   cout << "lstart = " << lstart << endl;
   l = nls-1;
   leaps[0] = leap_sec_y[l];
   leaps[1] = leap_sec_m[l];
   leaps[2] = leap_sec_m[l] == 6 ? 30 : 31;
   while( l >= 0 && utccompare(end,leaps) <= 0 )
   {
      l--;
      if( l >= 0 )
      {
         leaps[0] = leap_sec_y[l];
         leaps[1] = leap_sec_m[l];
         leaps[2] = leap_sec_m[l] == 6 ? 30 : 31;
      }
   }
   lend = l;
   //   cout << "lend = " << lend << endl;
   int corr = lend-lstart+1;
   delete[] leap_sec_y;
   delete[] leap_sec_m;
   return corr;
}

//-----------------------------------------------------------------------
void TimeSeries::filter_data( Filter* filter_ptr )
{
   if( m_myPoint )
   {
      filter_ptr->computeSOS( m_dt );

      filter_ptr->evaluate( mLastTimeStep+1, &mRecordedSol[0][0], &mRecordedSol[0][0] );
      filter_ptr->evaluate( mLastTimeStep+1, &mRecordedSol[1][0], &mRecordedSol[1][0] );
      filter_ptr->evaluate( mLastTimeStep+1, &mRecordedSol[2][0], &mRecordedSol[2][0] );

// Give the source time function a smooth start if this is a 2-pass (forward + backward) bandpass filter
      if( filter_ptr->get_passes() == 2 && filter_ptr->get_type() == bandPass )
      {
         float_sw4 wghv, xi;
         int p0=3, p=20 ; // First non-zero time level, and number of points in ramp;

         for( int i=1 ; i<=p0-1 ; i++ )
         {
            mRecordedSol[0][i-1] = 0;
            mRecordedSol[1][i-1] = 0;
            mRecordedSol[2][i-1] = 0;
         }
         for( int i=p0 ; i<=p0+p ; i++ )
         {
            wghv = 0;
            xi = (i-p0)/((float_sw4) p);
         // polynomial P(xi), P(0) = 0, P(1)=1
            wghv = xi*xi*xi*xi*(35-84*xi+70*xi*xi-20*xi*xi*xi);
            mRecordedSol[0][i-1] *= wghv;
            mRecordedSol[1][i-1] *= wghv;
            mRecordedSol[2][i-1] *= wghv;
         }
      }
   }
}

//-----------------------------------------------------------------------
void TimeSeries::print_timeinfo() const
{
   if( m_myPoint )
   {
     cout << "Observation/TimeSeries from station '" << m_staName << "' at grid point " <<
       m_i0 << " " << m_j0 << " " << m_k0 << endl;
     cout << "   t0 = " << m_t0 << " shift= " << m_shift << " dt= " << m_dt << endl;
     cout << "   Observation interval  [ " << m_t0+m_shift << " , " << m_t0 + m_shift + m_dt*mLastTimeStep << " ] simulation time " << endl;
     printf( "   Observation reference UTC  %02i/%02i/%i:%i:%i:%02i.%03i\n", m_utc[1], m_utc[2], m_utc[0], m_utc[3],
             m_utc[4], m_utc[5], m_utc[6] );
   }
}

//-----------------------------------------------------------------------
void TimeSeries::set_window( float_sw4 winl, float_sw4 winr )
{
   m_use_win = true;
   m_winL = winl;
   m_winR = winr;
   m_winL2 = m_winR2 = -1e38;
}

//-----------------------------------------------------------------------
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
void TimeSeries::get_windows( float_sw4 win[4] )
{
   win[0] = m_winL;
   win[1] = m_winR;
   win[2] = m_winL2;
   win[3] = m_winR2;
}

//-----------------------------------------------------------------------
void TimeSeries::print_windows( )
{
   if( m_myPoint )
   {
      std::cout << m_staName << " time windows = " <<
         "p-wave = [" <<  m_winL << ", " << m_winR << "] s-wave = [" <<
         m_winL2 << ", " << m_winR2 << "]" << std::endl;
   }
}

//-----------------------------------------------------------------------
#endif // SW4 backend
void TimeSeries::exclude_component( bool usex, bool usey, bool usez )
{
   m_use_x = usex;
   m_use_y = usey;
   m_use_z = usez;
}

//-----------------------------------------------------------------------
void TimeSeries::readSACfiles(EW* ew, const char* sac1, const char* sac2,
                              const char* sac3, bool ignore_utc, bool grid_basis)
{
   CHECK_INPUT(!m_myPoint || (m_nComp==3 && readSACcomponents(ew,{sac1,sac2,sac3},ignore_utc,grid_basis)),
               "Could not read SAC observations for station " << m_staName << ". ");
}

bool TimeSeries::readSACcomponents(EW* ew, const std::vector<std::string>& files,
                                   bool ignore_utc, bool grid_basis)
{
   if(!m_myPoint) return true;
   if(files.size()!=static_cast<size_t>(m_nComp)) return false;
   auto fail=[&](const std::string& reason) {
      std::cerr<<"SAC receiver "<<m_staName<<": "<<reason<<std::endl;
      return false;
   };
   std::vector<sw4::SACTrace> traces(files.size());
   for(size_t c=0;c<files.size();++c) {
      std::string path=files[c];
      if(!mIsRestart) path=ew->observationFilePath(m_event,path);
      if(!traces[c].read(path)) return fail("invalid, missing or truncated trace "+path);
   }
   const auto& first=traces[0];
   const int npts=first.integer[9];
   const double dt=first.real[0], start=first.real[5];
   const std::string basis=first.field(17); // KUSER0
   if(grid_basis && basis=="SW4ENU") return fail("grid input conflicts with geographic basis marker");
   bool cartesian=grid_basis || basis=="SW4XYZ";
   bool geographic=basis=="SW4ENU";
   if(mIsRestart && !cartesian && !geographic) {
      cartesian=m_xyzcomponent || !sw4::receiver_vector(m_mode);
      geographic=!cartesian;
   }
   const auto components=sw4::receiver_components(m_mode,cartesian);
   for(size_t c=0;c<traces.size();++c) {
      const auto& trace=traces[c];
      if(trace.real[0]!=first.real[0] || trace.real[5]!=first.real[5] ||
         trace.real[31]!=first.real[31] || trace.real[32]!=first.real[32] ||
         trace.integer[9]!=npts || trace.field(17)!=basis ||
         !std::equal(trace.integer.begin(),trace.integer.begin()+6,first.integer.begin()))
         return fail("inconsistent component metadata");
      if((mIsRestart || cartesian || geographic) && trace.field(20)!=components[c].name)
         return fail("component "+trace.field(20)+" does not match requested quantity/basis");
      if(cartesian && basis=="SW4XYZ")
         for(int j=0;j<4;++j)
            if(!std::isfinite(trace.real[40+j]) || trace.real[40+j]!=first.real[40+j])
               return fail("inconsistent Cartesian basis metadata");
   }
   int utc[7];
   if(!ignore_utc) {
      const auto& ints=first.integer;
      if(ints[0]<1 || ints[1]<1 || ints[1]>365+(lastofmonth(ints[0],2)==29) ||
         ints[2]<0 || ints[2]>23 || ints[3]<0 || ints[3]>59 ||
         ints[4]<0 || ints[4]>60 || ints[5]<0 || ints[5]>999)
         return fail("invalid reference UTC");
      utc[0]=ints[0]; convertjday(ints[1],utc[0],utc[2],utc[1]);
      utc[3]=ints[2]; utc[4]=ints[3]; utc[5]=ints[4]; utc[6]=1000*ints[5];
   }
   if(mIsRestart) {
      if(npts>mAllocatedSize || std::abs(dt-m_dt)>2e-7*std::abs(m_dt))
         return fail("history length or sampling interval incompatible with restart");
      if(!restartTimeMatches(start,utc,ignore_utc,2*std::numeric_limits<float>::epsilon()))
         return fail("time origin incompatible with restart");
   } else {
      if(!ignore_utc) {
         std::copy(utc,utc+7,m_utc);
         int reference[7]; ew->get_utc(reference,m_event);
         m_t0=utc_distance(reference,m_utc);
      }
      m_shift=start;
      allocateRecordingArrays(npts,m_t0+m_shift,dt);
      if(sw4::receiver_vector(m_mode)) m_xyzcomponent=cartesian;
   }
   const double determinant=m_thynrm*m_calpha+m_thxnrm*m_salpha;
   if(sw4::receiver_vector(m_mode) && std::abs(determinant)<1e-12)
      return fail("singular geographic mapping");
   const double a11=m_calpha/determinant, a12=m_thxnrm/determinant;
   const double a21=-m_salpha/determinant, a22=m_thynrm/determinant;
   bool same_grid=true;
   if(cartesian && basis=="SW4XYZ") {
      const double local[]={m_thynrm,-m_thxnrm,m_salpha,m_calpha};
      for(int j=0;j<4;++j)
         same_grid=same_grid && std::abs(first.real[40+j]-local[j])<2e-7;
      if(std::abs(first.real[40]*first.real[43]-first.real[41]*first.real[42])<1e-12)
         return fail("singular stored Cartesian mapping");
   }
   double transform[9]={};
   if(sw4::receiver_vector(m_mode) && !cartesian && !geographic) {
      // External SAC channels retain their instrument-to-geographic rotation.
      for(int c=0;c<3;++c) {
         const double az=traces[c].real[57], inc=traces[c].real[58];
         if(!std::isfinite(az) || !std::isfinite(inc) || az==-12345 || inc==-12345)
            return fail("missing channel orientation");
         const double factor=M_PI/180;
         transform[c]=std::sin(inc*factor)*std::cos(az*factor);
         transform[3+c]=std::sin(inc*factor)*std::sin(az*factor);
         transform[6+c]=std::cos(inc*factor);
      }
   }
   for(int i=0;i<npts;++i) {
      for(int c=0;c<m_nComp;++c) mRecordedSol[c][i]=traces[c].samples[i];
      if(sw4::receiver_vector(m_mode) && (!cartesian || !same_grid)) {
         const double x=traces[0].samples[i],y=traces[1].samples[i],z=traces[2].samples[i];
         double north,east,up;
         if(cartesian) {
            north=first.real[40]*x+first.real[41]*y;
            east=first.real[42]*x+first.real[43]*y; up=-z;
         } else if(geographic) { east=x; north=y; up=z; }
         else {
            north=transform[0]*x+transform[1]*y+transform[2]*z;
            east=transform[3]*x+transform[4]*y+transform[5]*z;
            up=transform[6]*x+transform[7]*y+transform[8]*z;
         }
         mRecordedSol[0][i]=a11*north+a12*east;
         mRecordedSol[1][i]=a21*north+a22*east;
         mRecordedSol[2][i]=-up;
      }
      if(mRecordedFloats)
         for(int c=0;c<m_nComp;++c) mRecordedFloats[c][i]=mRecordedSol[c][i];
   }
   mLastTimeStep=npts-1;
   return true;
}

//-----------------------------------------------------------------------
void TimeSeries::convertjday( int jday, int year, int& day, int& month )
{
   if( jday > 0 && jday < 367 )
   {
      day = 1;
      int jd  = 1;
      month = 1;
      while( jd < jday )
      {
         jd++;
         day++;
         if( day > lastofmonth(year,month) )
         {
            day = 1;
            month++;
         }
      }
   }
   else
      cout << "convertjday: ERROR, jday is outside range " << endl;
}

////-----------------------------------------------------------------------
//void TimeSeries::reset_utc( int utc[7] )
//{
//   for( int c=0 ; c < 7 ; c++ )
//      m_utc[c] = utc[c];
//   int utcrefsim[7];
//   m_ew->get_utc(utcrefsim);
//   m_t0 = utc_distance( utcrefsim, m_utc );
//}

//-----------------------------------------------------------------------
void TimeSeries::set_utc_to_simulation_utc()
{
   m_ew->get_utc(m_utc,m_event);
   m_shift += m_t0;
   m_t0 = 0;
}

#ifdef USE_HDF5
/*
 * Cubic interpolation code spline, splint, spline1_c are modified from
 * https://www.atnf.csiro.au/computing/software/gipsy/sub/spline.c
 */
static int spline( float *x, float *y, int n, float yp1, float ypn, float *y2)
{
    int  i,k;
    float p,qn,sig,un,*u;

    u=(float *)calloc((n-1), sizeof(float));
    if (!u) return -1;
    if (yp1 > 0.99e30)
            y2[0]=u[0]=0.0;
    else {
        y2[0] = -0.5;
        u[0]=(3.0/(x[1]-x[0]))*((y[1]-y[0])/(x[1]-x[0])-yp1);
    }
    for (i=1;i<=n-2;i++) {
        sig=(x[i]-x[i-1])/(x[i+1]-x[i-1]);
        p=sig*y2[i-1]+2.0;
        y2[i]=(sig-1.0)/p;
        u[i]=(y[i+1]-y[i])/(x[i+1]-x[i]) - (y[i]-y[i-1])/(x[i]-x[i-1]);
        u[i]=(6.0*u[i]/(x[i+1]-x[i-1])-sig*u[i-1])/p;
    }
    if (ypn > 0.99e30)
        qn=un=0.0;
    else {
        qn=0.5;
        un=(3.0/(x[n-1]-x[n-2]))*(ypn-(y[n-1]-y[n-2])/(x[n-1]-x[n-2]));
    }
    y2[n-1]=(un-qn*u[n-2])/(qn*y2[n-2]+1.0);
    for (k=n-2;k>=0;k--)
        y2[k]=y2[k]*y2[k+1]+u[k];
    free(u);
    return 0;
}

static int splint(float *xa, float *ya, float *y2a, int n, float x, float *y)
{
    int k, klo = 0, khi = n-1;
    float h,b,a;

    while (khi-klo > 1) {
        k=(khi+klo) >> 1;
        if (xa[k] > x) khi=k;
        else klo=k;
    }
    h=xa[khi]-xa[klo];
    if (h == 0.0) {
       memset(y, 0, sizeof(float)*n) ;
    }
    else {
       a=(xa[khi]-x)/h;
       b=(x-xa[klo])/h;
       *y=a*ya[klo]+b*ya[khi]+( (a*a*a-a)*y2a[klo]+
                                (b*b*b-b)*y2a[khi] ) * (h*h) / 6.0;
    }
    return 0;
}

/* xi      Array containing input x-coordinates. */
/* yi      Array containing input y-coordinates. */
/* nin     Number of (XI,YI) coordinate pairs. */
/* xo      Array containing x-coordinates for which y-coordinates */
/*         are to be interpolated. */
/* yo      Array containing interpolated y-coordinates. */
/*         If ALL YI are undefined, ALL YO are set to undefined. */
/* nout    Number of x-coordinates for which interpolation */
/*         is wanted. */

static int cubic_interp(float *xi, float *yi, int nin, float *xo, float *yo, int nout)
{
    float *y2;
    int error, n;

    if (NULL==xi || NULL==yi || NULL==xo || NULL==yo)
        return -1;

    y2 = (float *)malloc(nin * sizeof(float));
    if (NULL == y2) return -1 ;

    error = spline(xi, yi, nin, 3e30, 3e30, y2) ;
    if ( error < 0 ) return -1 ;

    for ( n = 0  ; n < nout ; n++ ) {
      error = splint(xi, yi, y2, nin, xo[n] , &yo[n]) ;
      if ( error < 0 ) return -1;
    }

    free(y2) ;

    return 0;
}

bool TimeSeries::readSACHDF5(EW* ew, string FileName, bool ignore_utc)
{
   if(!m_myPoint) return true;
   hid_t fid=H5Fopen(FileName.c_str(),H5F_ACC_RDONLY,H5P_DEFAULT),grp=-1;
   if(fid<0) return false;
   auto fail=[&]() {
      if(grp>=0) H5Gclose(grp);
      H5Fclose(fid);
      std::cerr<<"Invalid receiver HDF5 history for "<<m_staName<<" in "<<FileName<<std::endl;
      return false;
   };
   char datetime[128],unit[128];
   int utc[7],downsample,is_nsew,npts;
   float dt,start=0;
   if(readAttrStr(fid,"DATETIME",datetime)<0 ||
      sscanf(datetime,"%4d-%2d-%2dT%2d:%2d:%2d.%d",&utc[0],&utc[1],&utc[2],
             &utc[3],&utc[4],&utc[5],&utc[6])!=7 ||
      utc[0]<1 || utc[1]<1 || utc[1]>12 || utc[2]<1 || utc[2]>lastofmonth(utc[0],utc[1]) ||
      utc[3]<0 || utc[3]>23 || utc[4]<0 || utc[4]>59 || utc[5]<0 || utc[5]>60 ||
      utc[6]<0 || utc[6]>999999 ||
      readAttrInt(fid,"DOWNSAMPLE",&downsample)<0 || downsample<1 ||
      readAttrFloat(fid,"DELTA",&dt)<0 || !std::isfinite(dt) || dt<=0)
      return fail();
   if(downsample!=mDownSample) {
      std::cerr<<"receiver downsample mismatch for "<<m_staName<<" in "<<FileName<<std::endl;
      return fail();
   }
   if(H5Lexists(fid,"STARTTIME",H5P_DEFAULT)>0 && readAttrFloat(fid,"STARTTIME",&start)<0)
      return fail();
   if(!std::isfinite(start)) return fail();
   // Legacy derivative files omit UNIT. Their exact component names define the
   // requested dimensionless quantity; vector files must state their exact unit.
   const htri_t has_unit=H5Aexists(fid,"UNIT");
   if(has_unit<0 || (has_unit==0 && (m_mode==Displacement || m_mode==Velocity)) ||
      (has_unit>0 && (readAttrStr(fid,"UNIT",unit)<0 ||
                     std::string(unit)!=sw4::receiver_unit(m_mode)))) return fail();
   grp=H5Gopen(fid,m_staName.c_str(),H5P_DEFAULT);
   if(grp<0 || readAttrInt(grp,"ISNSEW",&is_nsew)<0 || (is_nsew!=0 && is_nsew!=1) ||
      readAttrInt(grp,"NPTS",&npts)<0 || npts<=1 ||
      npts-1>(std::numeric_limits<int>::max()-1)/downsample) return fail();
   const bool cartesian=is_nsew==0;
   const auto components=sw4::receiver_components(m_mode,cartesian);
   if(components.size()!=static_cast<size_t>(m_nComp)) return fail();
   const int count=(npts-1)*downsample+1;
   if(mIsRestart && (count>mAllocatedSize || std::abs(dt/downsample-m_dt)>2e-7*std::abs(m_dt)))
      return fail();
   if(!restartTimeMatches(start,utc,ignore_utc,2*std::numeric_limits<float>::epsilon()))
      return fail();
   hsize_t common_extent=0;
   for(int c=0;c<m_nComp;++c) {
      if(H5Lexists(grp,components[c].name,H5P_DEFAULT)<=0) return fail();
      hid_t dataset=H5Dopen(grp,components[c].name,H5P_DEFAULT);
      if(dataset<0) return fail();
      hid_t space=H5Dget_space(dataset);
      hsize_t extent=0;
      bool valid=space>=0 && H5Sget_simple_extent_ndims(space)==1 &&
         H5Sget_simple_extent_dims(space,&extent,nullptr)==1 && extent>=static_cast<hsize_t>(npts);
      if(space>=0) H5Sclose(space);
      H5Dclose(dataset);
      if(!valid || (c && extent!=common_extent)) return fail();
      common_extent=extent;
   }
   // Validate every stored extent before trusting NPTS as an allocation size.
   std::vector<std::vector<float>> data(m_nComp,std::vector<float>(npts));
   for(int c=0;c<m_nComp;++c) {
      if(readHDF5Data(grp,components[c].name,npts,data[c].data())<0) return fail();
      for(float value:data[c]) if(!std::isfinite(value)) return fail();
   }
   if(downsample>1) {
      std::vector<float> x(npts),nx(count);
      for(int i=0;i<npts;++i) x[i]=i*downsample;
      for(int i=0;i<count;++i) nx[i]=i;
      for(auto& component:data) {
         std::vector<float> up(count);
         if(cubic_interp(x.data(),component.data(),npts,nx.data(),up.data(),count)<0) return fail();
         for(float value:up) if(!std::isfinite(value)) return fail();
         component.swap(up);
      }
   }
   const double determinant=m_thynrm*m_calpha+m_thxnrm*m_salpha;
   if(sw4::receiver_vector(m_mode) && !cartesian && std::abs(determinant)<1e-12) return fail();
   if(!mIsRestart) {
      if(!ignore_utc) {
         std::copy(utc,utc+7,m_utc);
         int reference[7]; ew->get_utc(reference,m_event);
         m_t0=utc_distance(reference,m_utc);
      }
      allocateRecordingArrays(count,m_t0+start,dt/downsample);
      // Include the time-zero sample when sizing inversion output.
      m_nsteps=count;
      m_xyzcomponent=cartesian;
   }
   for(int i=0;i<count;++i) {
      for(int c=0;c<m_nComp;++c) mRecordedSol[c][i]=data[c][i];
      if(sw4::receiver_vector(m_mode) && !cartesian) {
         const double east=data[0][i],north=data[1][i];
         mRecordedSol[0][i]=(m_calpha*north+m_thxnrm*east)/determinant;
         mRecordedSol[1][i]=(-m_salpha*north+m_thynrm*east)/determinant;
         mRecordedSol[2][i]=-data[2][i];
      }
      if(mRecordedFloats)
         for(int c=0;c<m_nComp;++c) mRecordedFloats[c][i]=mRecordedSol[c][i];
   }
   mLastTimeStep=count-1;
   const bool closed=H5Gclose(grp)>=0;
   grp=-1;
   return H5Fclose(fid)>=0 && closed;
}

#endif


//-----------------------------------------------------------------------
// Restart by reading in prior time series file
bool TimeSeries::restartTimeMatches(double start, int utc[7], bool ignore_utc, double precision)
{
   if(!mIsRestart || !m_myPoint) return true;
   double actual=start;
   // Without utcstart, each invocation defaults to a different wall clock.
   // That default cannot establish an absolute epoch for restart validation.
   if(!ignore_utc && m_ew->hasExplicitUTC(m_event)) {
      int reference[7];
      m_ew->get_utc(reference,m_event);
      actual+=utc_distance(reference,utc);
   }
   const double expected=m_t0+m_shift;
   // SAC/HDF5 relative times are float32; USGS prints six significant digits.
   const double tolerance=1e-8+precision*std::max(std::abs(start),std::abs(expected));
   return std::isfinite(actual) && std::abs(actual-expected)<=tolerance;
}

void TimeSeries::doRestart(EW *ew, bool ignore_utc, float_sw4 shift, int beginCycle)
{
  // Read in this TimeSeries' file
  isRestart();
  if (m_sacFormat)
  {
    // Read the old SAC files from the fileio path directory
    std::string fullFilePath = ew->getPath();
    fullFilePath += "/" + m_fileName;

    std::vector<std::string> files;
    for(const auto& component: sw4::receiver_components(m_mode,m_xyzcomponent))
       files.push_back(fullFilePath+"."+component.suffix);
    CHECK_INPUT(readSACcomponents(ew,files,ignore_utc),
                "Could not restore SAC receiver history for station " << m_staName << ". ");
    CHECK_INPUT(!m_myPoint || mLastTimeStep >= beginCycle-1,
                "SAC receiver history ends before checkpoint cycle " << beginCycle << ". ");

  }
  else if (m_hdf5Format) {
    // Read the timeseries data in the HDF5 file from the fileio path directory
    std::string fullFilePath = ew->getPath();
    fullFilePath += "/" + m_hdf5Name;
#ifdef USE_HDF5
    CHECK_INPUT(readSACHDF5(ew, fullFilePath, ignore_utc),
                "Could not restore receiver history for station "
                    << m_staName << " from " << fullFilePath << ". ");
    int last_required_sample =
        ((beginCycle - 1) / mDownSample) * mDownSample;
    CHECK_INPUT(!m_myPoint || mLastTimeStep >= last_required_sample,
                "Receiver history for station " << m_staName << " in "
                    << fullFilePath << " ends before checkpoint cycle "
                    << beginCycle << ". ");
    if (m_usgsFormat) {
       // USGS retains every time step; HDF5 may contain only decimated knots.
       // Keep HDF5 validation above, but restore the dense prefix from text
       // rather than interpolating it or leaving its last samples unfilled.
       // Compare in the output frame, using the writer's float32 conversion
       // for text, so geographic cancellation is subject to the same rounding.
       auto outputValue = [&](int c, int i, bool roundToFloat) -> double {
          auto value = [&](int q) -> double {
             return roundToFloat ? static_cast<float>(mRecordedSol[q][i]) : mRecordedSol[q][i];
          };
          double result = value(c);
          if (!m_xyzcomponent && sw4::receiver_vector(m_mode)) {
             if (c == 0) result = m_salpha*value(0) + m_calpha*value(1);
             else if (c == 1) result = m_thynrm*value(0) - m_thxnrm*value(1);
             else result = -value(2);
          }
          return roundToFloat ? static_cast<float>(result) : result;
       };
       const int knots = last_required_sample / mDownSample + 1;
       std::vector<std::vector<double>> saved(m_nComp);
       if (m_myPoint) {
          for (int c = 0; c < m_nComp; ++c) {
             saved[c].resize(knots);
             for (int k = 0; k < knots; ++k)
                saved[c][k] = outputValue(c, k*mDownSample, false);
          }
       }
       readFile(ew, ignore_utc);
       CHECK_INPUT(!m_myPoint || mLastTimeStep >= beginCycle-1,
                   "USGS receiver history ends before checkpoint cycle " << beginCycle << ". ");
       if (m_myPoint) {
          for (int c = 0; c < m_nComp; ++c) {
             double peak = 0, difference = 0;
             for (int k = 0; k < knots; ++k) {
                const double value = outputValue(c, k*mDownSample, true);
                CHECK_INPUT(std::isfinite(value), "Invalid USGS receiver value for HDF5 output. ");
                peak = std::max(peak, std::max(std::abs(value), std::abs(saved[c][k])));
                difference = std::max(difference, std::abs(value-saved[c][k]));
             }
             CHECK_INPUT(difference <= 1e-12 + 2e-6*peak,
                         "USGS and HDF5 receiver histories disagree before checkpoint for station "
                         << m_staName << ", component " << c << ". ");
          }
       }
    }
    // Receiver output can extend beyond the latest usable checkpoint.
    // Resume writing at the checkpoint, replacing that uncheckpointed tail.
    if (m_myPoint) m_nptsWritten = beginCycle / mDownSample;
#else
    cout << "readSACHDF5: read from HDF5 file but sw4 is not compiled with HDF5!" << endl;
#endif

  }
  else
  {
    // Read the old USGS files from the restart directory
    readFile(ew, ignore_utc);
    CHECK_INPUT(!m_myPoint || mLastTimeStep >= beginCycle-1,
                "USGS receiver history ends before checkpoint cycle " << beginCycle << ". ");
  }
  // Reset next time step to beginning of checkpoint
  mLastTimeStep = beginCycle-1;
  // set_shift(shift);
}

//-----------------------------------------------------------------------
// Indicates restart, so time series files are appended, not overwritten
void TimeSeries::isRestart()
{
   mIsRestart = true;
}

//-----------------------------------------------------------------------
// Sets the time offset for output.
void TimeSeries::set_shift( float_sw4 shift )
{
   m_shift = shift;
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::get_shift() const
{
   return m_shift;
}

//-----------------------------------------------------------------------
void TimeSeries::add_shift( float_sw4 shift )
{
   m_shift += shift;
}

//-----------------------------------------------------------------------
void TimeSeries::getwgh( float_sw4 ai, float_sw4 wgh[6], float_sw4 dwgh[6], float_sw4 ddwgh[6] )
{
   float_sw4 pol=ai*ai*ai*ai*ai*(5.0/3-7.0/24*ai-17.0/12*ai*ai + 1.125*ai*ai*ai-0.25*ai*ai*ai*ai);
   wgh[0] = (2*ai-ai*ai-2*ai*ai*ai-19*ai*ai*ai*ai)/24 + pol;
   wgh[1] = (-4*ai + 4*ai*ai +ai*ai*ai)/6 + 4*ai*ai*ai*ai -5*pol;
   wgh[2] = 1 - 1.25*ai*ai - 97*ai*ai*ai*ai/12 + 10*pol;
   wgh[3] = (4*ai + 4*ai*ai - ai*ai*ai + 49*ai*ai*ai*ai)/6 -10*pol;
   wgh[4] = (-2*ai-ai*ai+2*ai*ai*ai)/24-4.125*ai*ai*ai*ai + 5*pol;
   wgh[5] = 5*ai*ai*ai*ai/6 - pol;

   pol =  ai*ai*ai*ai*(25.0/3-7.0/4*ai-119.0/12*ai*ai+9*ai*ai*ai-2.25*ai*ai*ai*ai);
   dwgh[0] = (1-ai-3*ai*ai-38*ai*ai*ai)/12 + pol;
   dwgh[1] = (-4 + 8*ai +3*ai*ai)/6 + 16*ai*ai*ai -5*pol;
   dwgh[2] = - 2.5*ai - 97*ai*ai*ai/3 + 10*pol;
   dwgh[3] = (4 + 8*ai - 3*ai*ai + 49*4*ai*ai*ai)/6 -10*pol;
   dwgh[4] = (-1-ai+3*ai*ai)/12-16.5*ai*ai*ai + 5*pol;
   dwgh[5] = 10*ai*ai*ai/3 - pol;

   pol = ai*ai*ai*(100.0/3-8.75*ai-59.5*ai*ai+63*ai*ai*ai-18*ai*ai*ai*ai);
   ddwgh[0] = (-1-6*ai-114*ai*ai)/12 + pol;
   ddwgh[1] = 4.0/3 + ai + 48*ai*ai -5*pol;
   ddwgh[2] = - 2.5 - 97*ai*ai + 10*pol;
   ddwgh[3] = 4.0/3 - ai + 98*ai*ai -10*pol;
   ddwgh[4] = (-1+6*ai)/12-49.5*ai*ai + 5*pol;
   ddwgh[5] = 10*ai*ai - pol;
}

//-----------------------------------------------------------------------
void TimeSeries::getwgh5( float_sw4 ai, float_sw4 wgh[6], float_sw4 dwgh[6], float_sw4 ddwgh[6] )
{
   wgh[0] = (2*ai-ai*ai-2*ai*ai*ai+ai*ai*ai*ai)/24;
   wgh[1] = (-ai+ai*ai)*2.0/3+ai*ai*ai*(1-ai)/6;
   wgh[2] = 1-1.25*ai*ai+0.25*ai*ai*ai*ai;
   wgh[3] = (ai+ai*ai)*2.0/3-ai*ai*ai*(1+ai)/6;
   wgh[4] = (-2*ai-ai*ai+2*ai*ai*ai+ai*ai*ai*ai)/24;
   wgh[5] = 0;

   dwgh[0] = (1-ai-3*ai*ai+2*ai*ai*ai)/12;
   dwgh[1] = (-1+2*ai-ai*ai*ai)*2.0/3 + 0.5*ai*ai;
   dwgh[2] = -2.5*ai+ai*ai*ai;
   dwgh[3] = ( 1+2*ai-ai*ai*ai)*2.0/3 - 0.5*ai*ai;
   dwgh[4] = (-1-ai+3*ai*ai+2*ai*ai*ai)/12;
   dwgh[5] = 0;

   ddwgh[0] = (-1-6*ai+6*ai*ai)/12;
   ddwgh[1] = 4.0/3 - 2*ai*ai + ai;
   ddwgh[2] = -2.5+3*ai*ai;
   ddwgh[3] = 4.0/3 - 2*ai*ai - ai;
   ddwgh[4] = (-1+6*ai+6*ai*ai)/12;
   ddwgh[5] = 0;
}

//-----------------------------------------------------------------------
void TimeSeries::set_scalefactor( float_sw4 value )
{
   m_scalefactor = value;
   m_compute_scalefactor = false;
}


//-----------------------------------------------------------------------
bool TimeSeries::get_compute_scalefactor() const
{
   return m_compute_scalefactor;
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::get_scalefactor() const
{
   return m_scalefactor;
}

//-----------------------------------------------------------------------
#if defined(SW4_USE_RAJA) // SW4 backend
#ifdef USE_HDF5
int TimeSeries::allocFid() {
  m_fid_ptr = new hid_t;
  *m_fid_ptr = 0;
  return 0;  // Added 6/16/202 in Raja code. not tested PBUGS
}

int TimeSeries::closeHDF5File() {
  /* int myRank; */
  /* MPI_Comm_rank(MPI_COMM_WORLD, &myRank); */

  if (m_fid_ptr && *m_fid_ptr > 0) {
    /* printf("%d: Closing HDf5 file: %ld\n", myRank, *m_fid_ptr); */
    /* fflush(stdout); */
    H5Fclose(*m_fid_ptr);
    *m_fid_ptr = 0;
    if (this->m_ts0Ptr)
      this->m_ts0Ptr->m_fidName = "";
    else
      printf("%s: Error with ts0 pointer!\n", __func__);
    /* printf("HDf5 file closed\n"); */
    /* fflush(stdout); */
  }

  return 0;
}
void TimeSeries::resetHDF5file() {
  // doRestart has already positioned the writer at the checkpoint. Reopening
  // the HDF5 handle must not move it back to the start of the receiver file.
  if (!mIsRestart) m_nptsWritten = 0;
  m_isMetaWritten = m_isIncAzWritten = false;
  closeHDF5File();
}

hid_t TimeSeries::openHDF5File(std::string suffix, bool quiet) {
  hid_t fapl;
  bool is_debug = false;
  /* is_debug = true; */

  std::string filename;

  if (NULL == m_fid_ptr) {
    printf("%s Error! No HDF5 fid allocated!\n", __func__);
    return 0;
  }

  // Build the file name
  if (m_path != ".") filename = m_path;

  filename.append(m_hdf5Name);
  filename.append(suffix);

  if (m_hdf5Name.find(".hdf5") == string::npos &&
      m_hdf5Name.find(".h5") == string::npos)
    filename.append(".hdf5");

  if (*m_fid_ptr > 0 && this->m_ts0Ptr &&
      filename.compare(this->m_ts0Ptr->m_fidName) == 0) {
    // If file is alread open, no need to open it again
    return *m_fid_ptr;
  } else {
    // Close file and open a new one
    closeHDF5File();
  }

  fapl = H5Pcreate(H5P_FILE_ACCESS);
  /* H5Pset_fapl_sec2(fapl); */
  /* H5Pset_fapl_stdio(fapl); */

  H5Pset_fapl_mpio(fapl, MPI_COMM_SELF, MPI_INFO_NULL);
  /* H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL); */
  /* H5Pset_coll_metadata_write(fapl, false); */
  /* H5Pset_all_coll_metadata_ops(fapl, false); */

  *m_fid_ptr = H5Fopen(filename.c_str(), H5F_ACC_RDWR, fapl);
  if (*m_fid_ptr <= 0) {
    if (!quiet) printf("%s Error opening file [%s]\n", __func__, filename.c_str());
    H5Pclose(fapl);
    return 0;
  }

  if (this->m_ts0Ptr)
    this->m_ts0Ptr->m_fidName = filename;
  else
    printf("%s: Error with ts0 pointer!\n", __func__);

  int myRank;
  if (is_debug) {
    MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
    printf("Rank %d: HDF5 file [%s] successfully opened: %ld\n", myRank,
           filename.c_str(), *m_fid_ptr);
    fflush(stdout);
  }

  H5Pclose(fapl);

  return *m_fid_ptr;
}

#endif
#else // SW4 backend
bool TimeSeries::is_in_supergrid_layer()
{
   if( m_myPoint )
   {
return
   m_i0<m_ew->m_iStartActGlobal[m_grid0] ||
   m_ew->m_iEndActGlobal[m_grid0] < m_i0  ||
   m_j0<m_ew->m_jStartActGlobal[m_grid0] ||
   m_ew->m_jEndActGlobal[m_grid0] < m_j0  ||
  (m_grid0==0 && m_ew->m_kEndActGlobal[m_grid0] < m_k0);
   }
   else
      return false;
}

//-----------------------------------------------------------------------
void TimeSeries::writeFile(FILE *fid )
{
  if (!m_myPoint) return;
  fwrite(&mX, sizeof(float_sw4), 1, fid);
  fwrite(&mY, sizeof(float_sw4), 1, fid);
  fwrite(mRecordedSol[0], sizeof(float_sw4), mLastTimeStep+1, fid);  // X component
}

//-----------------------------------------------------------------------
void TimeSeries::syncSolFloats()
{
   if (!m_myPoint) return;
   for( int i=0 ; i <= mLastTimeStep ; i++ )
   {
      mRecordedFloats[0][i] = (float)mRecordedSol[0][i];
      mRecordedFloats[1][i] = (float)mRecordedSol[1][i];
      mRecordedFloats[2][i] = (float)mRecordedSol[2][i];
   }
}

//-----------------------------------------------------------------------
void TimeSeries::print_utc()
{
   printf("Recording start time is  %02i/%02i/%i:%i:%i:%i.%i\n", m_utc[1], m_utc[2],
          m_utc[0], m_utc[3], m_utc[4], m_utc[5], m_utc[6]);
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::getMaxValue(const int comp) const
{
   float_sw4 max_value = -1e20;
   float maxf =-1e20;
   for(int i=0; i<mLastTimeStep; i++)
   {
      if(mRecordedSol[comp][i] > max_value) max_value = mRecordedSol[comp][i];
      if(mRecordedFloats[comp][i] > maxf) maxf = mRecordedFloats[comp][i];  // for qc hdf5 output
   }
   return max_value;
}

//-----------------------------------------------------------------------
float_sw4 TimeSeries::getMinValue(const int comp) const
{
   float_sw4 min_value = -1e20;
   float minf =-1e20;
   for(int i=0; i<mLastTimeStep; i++)
   {
      if(mRecordedSol[comp][i] < min_value) min_value = mRecordedSol[comp][i];
      if(mRecordedFloats[comp][i] < minf) minf = mRecordedFloats[comp][i];  // for qc hdf5 output
   }
   return min_value;
}

//-----------------------------------------------------------------------
void TimeSeries::set_window( float_sw4 winl, float_sw4 winr, float_sw4 winl2,
                             float_sw4 winr2 )
{
   m_use_win = true;
   m_winL = winl;
   m_winR = winr;
   m_winL2 = winl2;
   m_winR2 = winr2;
}

#ifdef USE_HDF5
//-----------------------------------------------------------------------
int TimeSeries::allocFid()
{
  m_fid_ptr = new hid_t;
  *m_fid_ptr = 0;
  return 0;
}

//-----------------------------------------------------------------------
int TimeSeries::closeHDF5File()
{
  /* int myRank; */
  /* MPI_Comm_rank(MPI_COMM_WORLD, &myRank); */

  if(m_fid_ptr && *m_fid_ptr > 0) {
    /* printf("%d: Closing HDf5 file: %ld\n", myRank, *m_fid_ptr); */
    /* fflush(stdout); */
    H5Fclose(*m_fid_ptr);
    *m_fid_ptr = 0;
    if (this->m_ts0Ptr)
      this->m_ts0Ptr->m_fidName = "";
    else
      printf("%s: Error with ts0 pointer!\n", __func__);
    /* printf("HDf5 file closed\n"); */
    /* fflush(stdout); */
  }

  return 0;
}

//-----------------------------------------------------------------------
void TimeSeries::resetHDF5file()
{
  // Preserve the receiver offset restored from the checkpoint.
  if (!mIsRestart) m_nptsWritten = 0;
  m_isMetaWritten = m_isIncAzWritten = false;
  closeHDF5File();
  return;
}

//-----------------------------------------------------------------------
hid_t TimeSeries::openHDF5File(std::string suffix, bool quiet)
{
  hid_t fapl;
  bool is_debug = false;
  /* is_debug = true; */

  std::string filename;

  if (NULL == m_fid_ptr) {
    printf("%s Error! No HDF5 fid allocated!\n", __func__);
    return 0;
  }

  // Build the file name
  if( m_path != "." )
    filename = m_path;

  filename.append(m_hdf5Name);
  filename.append(suffix);

  if (m_hdf5Name.find(".hdf5") == string::npos && m_hdf5Name.find(".h5") == string::npos)
    filename.append(".hdf5");

  if (*m_fid_ptr > 0 && this->m_ts0Ptr &&
      filename.compare(this->m_ts0Ptr->m_fidName) == 0) {
    // If file is alread open, no need to open it again
    return *m_fid_ptr;
  }
  else {
    // Close file and open a new one
    closeHDF5File();
  }

  fapl = H5Pcreate(H5P_FILE_ACCESS);
  /* H5Pset_fapl_sec2(fapl); */
  /* H5Pset_fapl_stdio(fapl); */

  H5Pset_fapl_mpio(fapl, MPI_COMM_SELF, MPI_INFO_NULL);
  /* H5Pset_fapl_mpio(fapl, MPI_COMM_WORLD, MPI_INFO_NULL); */
  /* H5Pset_coll_metadata_write(fapl, false); */
  /* H5Pset_all_coll_metadata_ops(fapl, false); */


  *m_fid_ptr = H5Fopen(filename.c_str(),  H5F_ACC_RDWR, fapl);
  if (*m_fid_ptr <= 0) {
    if (!quiet)
      printf("%s Error opening file [%s]\n", __func__, filename.c_str());
    H5Pclose(fapl);
    return 0;
  }

  if (this->m_ts0Ptr)
    this->m_ts0Ptr->m_fidName = filename;
  else
    printf("%s: Error with ts0 pointer!\n", __func__);

  int myRank;
  if (is_debug) {
    MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
    printf("Rank %d: HDF5 file [%s] successfully opened: %ld\n", myRank, filename.c_str(), *m_fid_ptr);
    fflush(stdout);
  }

  H5Pclose(fapl);

  return *m_fid_ptr;
}
#endif


//-----------------------------------------------------------------------
void TimeSeries::misfitanddudp( TimeSeries* observed, TimeSeries* dudp,
                                float_sw4& misfit, float_sw4& dmisfit )
{
   //-----------------------------------------------------------------------
   // Computes  misfit, as norm of difference between `this' and `observed'.
   // Also computes the derivative of the misfit for one material parameter,
   // as given by dudp, the derivative of the displacement wrt. one parameter
   //
   // The misfit is assumed of the form \sum_n (u_j^n - obs(t_n-s))^2, where s is a
   // shift of the observed data. The observed data are interpolated onto the grid
   // of `this' and is set to zero outside its interval of definition.
   //
   // Input: observed - Observed data.
   //        dudp     - Derivative of displacement, recorded at the same
   //                   time discretization as "this" time series.
   //
   // Output: misfit  - The L2 misfit
   //         dmisfit - The derivative of the misfit wrt. one material parameter.
   //
   //-----------------------------------------------------------------------

   misfit = 0;
   dmisfit= 0;
   if( m_myPoint )
   {

// Interpolate data to this object
      float_sw4 scale_factor=0, mf[3];
      float_sw4 dtfr  = observed->m_dt;
      float_sw4 t0fr  = observed->m_t0+observed->m_shift;
      int nfrsteps    = observed->mLastTimeStep+1;

      if( abs(m_t0+m_shift-(observed->m_t0+observed->m_shift)) > 100 )
         cout <<"WARNING: Mismatch between observation start time and simulation start time is large. Station Tstart = " << m_t0+m_shift << " Observation Tstart = " << observed->m_t0+observed->m_shift << endl;

     // Weight to ramp down the end of misfit.
      float_sw4 wghv;
      int p =20 ; // Number of points in ramp;
      int istart = 1; // Starting index for downward ramp.
      if( mLastTimeStep-p+1 > 1 )
         istart = mLastTimeStep-p+1;


      for( int i= 0 ; i <= mLastTimeStep ; i++ )
      {
     // Weight to ramp down end of time series
         wghv = 1;
         if( i >= istart )
         {
            float_sw4 arg = (mLastTimeStep-i)/(p-1.0);
            wghv = arg*arg*arg*arg*(35-84*arg+70*arg*arg-20*arg*arg*arg);
         }

     // Interpolation stencil, for interpolating observations to 'this'
         float_sw4 t  = m_t0 + m_shift + i*m_dt;
         float_sw4 ir = (t-t0fr)/dtfr;
         int ie   = static_cast<int>(ir);

         int mmin = ie-2;
         int mmax = ie+3;
         if( mmax-mmin+1 > nfrsteps )
         {
            cout << "Error in TimeSeries::misfitanddudp : Can not interpolate, " <<
               "because the grid is too coarse " << endl;
            cout << "mmin = " << mmin << endl;
            cout << "mmax = " << mmax << endl;
            cout << "nfrsteps = " << nfrsteps << endl;
            return;
         }

// Windowing and component selection
         float_sw4 wghx, wghy, wghz;
         wghx = wghy = wghz = wghv;
         if( m_use_win )
         {
            float_sw4 itau=1/(5*m_dt);
            wghx = 0.5*(tanh((t-m_winL)*itau) - tanh((t-m_winR)*itau));
            // First window
            //	   if( t < m_winL || t > m_winR )
            //              wghx = 0;
            //	   else
            //              wghx = 0.5*(tanhf((t-m_winL)*itau) - tanhf((t-m_winR)*itau));

           // Second window
           if( m_winL2>0 || m_winR2>0 )
           {
              float wgh2= 0.5*(tanh((t-m_winL2)*itau) - tanh((t-m_winR2)*itau));
              //              if( t < m_winL2 || t > m_winR2 )
              //	         wgh2 = 0;
              //	      else
              //                 wgh2 = 0.5*(tanhf((t-m_winL2)*itau) - tanhf((t-m_winR2)*itau));
              wghx = wghx >= wgh2 ? wghx : wgh2;  // take the maximum of either window weight
           }
           wghz = wghy = wghx;
         }
         if( !m_use_x )
            wghx = 0;
         if( !m_use_y )
            wghy = 0;
         if( !m_use_z )
            wghz = 0;

         mf[0] = mf[1] = mf[2] = 0;
         if( (1 <= ie) && (ie <= nfrsteps-1) )
         {
        // In range for interpolation from observations
            float_sw4 ai, wgh[6], dwgh[6], ddwgh[6];
            if( ie < 3 )
            {
               mmin = 0;
               mmax = 4;
               ai   = ir - (mmin+2);
               getwgh5( ai, wgh, dwgh, ddwgh );

            }
            else if( ie > nfrsteps-3 )
            {
               mmin = nfrsteps-5;
               mmax = nfrsteps-1;
               ai   = ir - (mmin+2);
               getwgh5( ai, wgh, dwgh, ddwgh );
            }
            else
            {
               ai = ir-(mmin+2);
               getwgh( ai, wgh, dwgh, ddwgh );
            }

            // Interpolate observed data to time i*m_dt
            for( int m = mmin ; m <= mmax ; m++ )
            {
               if( observed->m_usgsFormat )
               {

                  mf[0]   += wgh[m-mmin]*observed->mRecordedSol[0][m];
                  mf[1]   += wgh[m-mmin]*observed->mRecordedSol[1][m];
                  mf[2]   += wgh[m-mmin]*observed->mRecordedSol[2][m];
               }
               else
               {
                  mf[0]   += wgh[m-mmin]*observed->mRecordedFloats[0][m];
                  mf[1]   += wgh[m-mmin]*observed->mRecordedFloats[1][m];
                  mf[2]   += wgh[m-mmin]*observed->mRecordedFloats[2][m];
               }
            }
         }
         if( m_usgsFormat )
         {
            misfit += (mf[0]-mRecordedSol[0][i])*(mf[0]-mRecordedSol[0][i])*wghx +
                      (mf[1]-mRecordedSol[1][i])*(mf[1]-mRecordedSol[1][i])*wghy +
                      (mf[2]-mRecordedSol[2][i])*(mf[2]-mRecordedSol[2][i])*wghz;

            dmisfit -= (mf[0]-mRecordedSol[0][i])*(dudp->mRecordedSol[0][i])*wghx +
                       (mf[1]-mRecordedSol[1][i])*(dudp->mRecordedSol[1][i])*wghy +
                       (mf[2]-mRecordedSol[2][i])*(dudp->mRecordedSol[2][i])*wghz;
         }
         else
         {
            misfit += (mf[0]-mRecordedFloats[0][i])*(mf[0]-mRecordedFloats[0][i])*wghx +
                      (mf[1]-mRecordedFloats[1][i])*(mf[1]-mRecordedFloats[1][i])*wghy +
                      (mf[2]-mRecordedFloats[2][i])*(mf[2]-mRecordedFloats[2][i])*wghz;

            dmisfit -= (mf[0]-mRecordedFloats[0][i])*(dudp->mRecordedFloats[0][i])*wghx +
                       (mf[1]-mRecordedFloats[1][i])*(dudp->mRecordedFloats[1][i])*wghy +
                       (mf[2]-mRecordedFloats[2][i])*(dudp->mRecordedFloats[2][i])*wghz;
         }
         scale_factor += wghx*mf[0]*mf[0]+wghy*mf[1]*mf[1]+wghz*mf[2]*mf[2];
      }
      misfit = 0.5*misfit;

      //  scale misfit and diff-source
      if( m_misfit_scaling == 1 )
      {
         if( scale_factor == 0 )
         {
            cout << "WARNING: Observation contains zero data" <<
               "2  win = " << m_winL << " " <<m_winR << " " <<
               m_winL2 << " " << m_winR2 <<
               " t0 = " << m_t0 << " shift= " << m_shift << endl;
            scale_factor=1;
         }
         float_sw4 iscale = 1/scale_factor;
         misfit  *= iscale;
         dmisfit *= iscale;
      }
   }
}

void TimeSeries::shiftTimeWindow( const float_sw4 t0, const float_sw4 winlen, const float_sw4 shift)
{
   if(m_myPoint)
   {
      m_winL += t0 + winlen*shift;   // tstart for P-wave
      m_winR = m_winL + winlen;      // tend
      m_winL2 += t0 + winlen*shift;  // tstart for S-wave
      m_winR2 = m_winL2 + winlen;
   }
}
void TimeSeries::disableWindows()
{
   m_use_win = false;
   m_winL  = -1e38;
   m_winR  =  1e38;
   m_winL2 = -1e38;
   m_winR2 =  1e38;
}
#endif // SW4 backend
