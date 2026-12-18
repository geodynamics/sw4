#ifndef SW4_CARTESIAN_INTERFACE_PLANE_H
#define SW4_CARTESIAN_INTERFACE_PLANE_H

#include "InterfacePlane.h"
#include "Sarray.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace sw4_interface {

// For each ghost displacement, traction and displacement on the interface
// are affine functions. Store their constant terms and slopes independently
// of wavefield precision for the duration of the interface solve.
struct CartesianSide {
   Plane ghost, traction, displacement, tractionSlope, displacementSlope, work;
   int ib, ie, jb, je;

   CartesianSide(Sarray& field, Sarray& next, Sarray& stress,
                 Sarray& mu, Sarray& lambda, Sarray& rho,
                 const float_sw4* stretchX, const float_sw4* stretchY,
                 int k, int ghostK, int ilo, int ihi, int jlo, int jhi,
                 double stressFactor, double displacementFactor)
       : ghost(field.m_ib,field.m_ie,field.m_jb,field.m_je),
         traction(ghost), displacement(ghost), tractionSlope(ghost),
         displacementSlope(ghost), work(ghost),
         ib(ilo), ie(ihi), jb(jlo), je(jhi) {
      for (int j=ghost.jb; j<=ghost.je; ++j)
         for (int i=ghost.ib; i<=ghost.ie; ++i) {
            const double stretch=double(stretchX[i-ghost.ib])*stretchY[j-ghost.jb];
            for (int c=0; c<3; ++c) {
               const double modulus=c==2 ? 2.*mu(i,j,k)+lambda(i,j,k) : mu(i,j,k);
               ghost(i,j)[c]=field(c+1,i,j,ghostK);
               traction(i,j)[c]=stress(c+1,i,j,k)/stretch;
               displacement(i,j)[c]=next(c+1,i,j,k);
               tractionSlope(i,j)[c]=stressFactor*modulus/stretch;
               displacementSlope(i,j)[c]=displacementFactor*modulus/rho(i,j,k);
            }
         }
   }

   void store(Sarray& field, int k) const {
      for (int j=ghost.jb; j<=ghost.je; ++j)
         for (int i=ghost.ib; i<=ghost.ie; ++i)
            for (int c=0; c<3; ++c)
               field(c+1,i,j,k)=double(field(c+1,i,j,k))+ghost(i,j)[c];
   }
};

inline double solve_cartesian(CartesianSide& fine, CartesianSide& coarse,
                              int padding, const int* neighbors, MPI_Comm comm,
                              double relax, double tol, int maxIter, int& iterations) {
   Halo fineHalo(fine.ghost,padding), coarseHalo(coarse.ghost,padding);
   // Form the residual at the original ghost values once. The iteration
   // then works entirely on corrections, including values from other ranks.
   // Re-evaluating the full-field jump would repeatedly subtract nearly
   // equal displacements when the initial guess is already accurate.
   for (int j=fine.ghost.jb; j<=fine.ghost.je; ++j)
      for (int i=fine.ghost.ib; i<=fine.ghost.ie; ++i)
         for (int c=0; c<3; ++c)
            fine.work(i,j)[c]=fine.traction(i,j)[c]-fine.tractionSlope(i,j)[c]*fine.ghost(i,j)[c];
   for (int j=coarse.ghost.jb; j<=coarse.ghost.je; ++j)
      for (int i=coarse.ghost.ib; i<=coarse.ghost.ie; ++i)
         for (int c=0; c<3; ++c)
            coarse.work(i,j)[c]=coarse.displacement(i,j)[c]+coarse.displacementSlope(i,j)[c]*coarse.ghost(i,j)[c];
   for (int j=fine.jb; j<=fine.je; ++j)
      for (int i=fine.ib; i<=fine.ie; ++i) {
         const Vector interpolated=prolong(coarse.work,i,j);
         for (int c=0; c<3; ++c)
            fine.displacement(i,j)[c]=(interpolated[c]-fine.displacement(i,j)[c])
                                       -fine.displacementSlope(i,j)[c]*fine.ghost(i,j)[c];
      }
   for (int j=coarse.jb; j<=coarse.je; ++j)
      for (int i=coarse.ib; i<=coarse.ie; ++i) {
         const Vector restricted=restrict_to_coarse(fine.work,i,j);
         for (int c=0; c<3; ++c)
            coarse.traction(i,j)[c]=0.25*restricted[c]-coarse.traction(i,j)[c]
                                      -coarse.tractionSlope(i,j)[c]*coarse.ghost(i,j)[c];
      }
   std::fill(fine.ghost.values.begin(),fine.ghost.values.end(),Vector{});
   std::fill(coarse.ghost.values.begin(),coarse.ghost.values.end(),Vector{});
   double first=0., relative=std::numeric_limits<double>::infinity();
   for (iterations=0; iterations<maxIter && relative>tol; ++iterations) {
      double maxChange[6]={};
      for (int j=fine.ghost.jb; j<=fine.ghost.je; ++j)
         for (int i=fine.ghost.ib; i<=fine.ghost.ie; ++i)
            for (int c=0; c<3; ++c)
               fine.work(i,j)[c]=-fine.tractionSlope(i,j)[c]*fine.ghost(i,j)[c];

      // At coincident nodes solve the two continuity equations jointly.
      for (int j=coarse.jb; j<=coarse.je; ++j)
         for (int i=coarse.ib; i<=coarse.ie; ++i) {
            const int fi=2*i-1, fj=2*j-1;
            const Vector restricted=restrict_to_coarse(fine.work,i,j);
            for (int c=0; c<3; ++c) {
               const double a=0.25*fine.tractionSlope(fi,fj)[c];
               const double b=coarse.tractionSlope(i,j)[c];
               const double d=fine.displacementSlope(fi,fj)[c];
               const double e=-coarse.displacementSlope(i,j)[c];
               double& uf=fine.ghost(fi,fj)[c];
               double& uc=coarse.ghost(i,j)[c];
               const double stressJump=coarse.traction(i,j)[c]+0.25*restricted[c]-b*uc;
               const double dispJump=fine.displacement(fi,fj)[c]-d*uf-e*uc;
               const double factor=relax/(a*e-b*d);
               const double df=factor*(e*stressJump-b*dispJump);
               const double dc=factor*(a*dispJump-d*stressJump);
               uf+=df;
               uc+=dc;
               maxChange[c]=std::isfinite(df) && std::isfinite(dc)
                    ? std::max(maxChange[c],std::max(std::abs(df),std::abs(dc)))
                    : std::numeric_limits<double>::infinity();
            }
         }

      for (int j=coarse.ghost.jb; j<=coarse.ghost.je; ++j)
         for (int i=coarse.ghost.ib; i<=coarse.ghost.ie; ++i)
            for (int c=0; c<3; ++c)
               coarse.work(i,j)[c]=coarse.displacementSlope(i,j)[c]*coarse.ghost(i,j)[c];
      for (int j=fine.jb; j<=fine.je; ++j)
         for (int i=fine.ib; i<=fine.ie; ++i) {
            if (i%2 && j%2) continue;
            const Vector interpolated=prolong(coarse.work,i,j);
            for (int c=0; c<3; ++c) {
               double& uf=fine.ghost(i,j)[c];
               const double target=(interpolated[c]+fine.displacement(i,j)[c])/fine.displacementSlope(i,j)[c];
               const double change=relax*(target-uf);
               uf+=change;
               maxChange[3+c]=std::isfinite(change)
                    ? std::max(maxChange[3+c],std::abs(change))
                    : std::numeric_limits<double>::infinity();
            }
         }
      fineHalo.exchange(fine.ghost,neighbors,comm);
      coarseHalo.exchange(coarse.ghost,neighbors,comm);
      double local=0., global=0.;
      for (double value : maxChange) local+=value;
      MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_MAX,comm);
      if (iterations==0) first=global;
      relative=first>1e-38 ? global/first : global;
   }
   return relative;
}
}
#endif
