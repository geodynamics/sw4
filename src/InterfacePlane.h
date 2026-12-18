#ifndef SW4_INTERFACE_PLANE_H
#define SW4_INTERFACE_PLANE_H

#include <mpi.h>
#include <array>
#include <cstddef>
#include <vector>

namespace sw4_interface {
using Vector = std::array<double, 3>;

struct Plane {
   int ib, ie, jb, je, ni, nj;
   std::vector<Vector> values;
   Plane(int i0, int i1, int j0, int j1)
      : ib(i0), ie(i1), jb(j0), je(j1), ni(i1-i0+1), nj(j1-j0+1),
        values(static_cast<std::size_t>(ni)*nj) {}

   Vector& operator()(int i, int j) { return values[i-ib+static_cast<std::size_t>(ni)*(j-jb)]; }
   const Vector& operator()(int i, int j) const { return values[i-ib+static_cast<std::size_t>(ni)*(j-jb)]; }
};

// The x exchange precedes y so that the second exchange also fills the corners.
class Halo {
   MPI_Datatype xs, ys;
   int width;
public:
   Halo(const Plane& p, int ghost) : width(ghost) {
      static_assert(sizeof(Vector)==3*sizeof(double), "packed interface vector required");
      MPI_Type_vector(p.nj, 3*width, 3*p.ni, MPI_DOUBLE, &xs);
      MPI_Type_commit(&xs);
      MPI_Type_contiguous(3*width*p.ni, MPI_DOUBLE, &ys);
      MPI_Type_commit(&ys);
   }
   ~Halo() { MPI_Type_free(&xs); MPI_Type_free(&ys); }
   void exchange(Plane& p, const int* neighbor, MPI_Comm comm) const {
      MPI_Sendrecv(p(p.ib+width,p.jb).data(),1,xs,neighbor[0],203,
                   p(p.ie-width+1,p.jb).data(),1,xs,neighbor[1],203,comm,MPI_STATUS_IGNORE);
      MPI_Sendrecv(p(p.ie-2*width+1,p.jb).data(),1,xs,neighbor[1],204,
                   p(p.ib,p.jb).data(),1,xs,neighbor[0],204,comm,MPI_STATUS_IGNORE);
      MPI_Sendrecv(p(p.ib,p.jb+width).data(),1,ys,neighbor[2],203,
                   p(p.ib,p.je-width+1).data(),1,ys,neighbor[3],203,comm,MPI_STATUS_IGNORE);
      MPI_Sendrecv(p(p.ib,p.je-2*width+1).data(),1,ys,neighbor[3],204,
                   p(p.ib,p.jb).data(),1,ys,neighbor[2],204,comm,MPI_STATUS_IGNORE);
   }
};

inline bool physical_ghost(const Plane& p, int i, int j, const bool* side, int width) {
   return (side[0] && i<p.ib+width) || (side[1] && i>p.ie-width) ||
          (side[2] && j<p.jb+width) || (side[3] && j>p.je-width);
}

// Fourth-order interpolation at a fine node. Odd indices coincide with coarse nodes.
struct Stencil {
   int first, count;
   explicit Stencil(int i) : first(i%2 ? (i+1)/2 : i/2-1), count(i%2 ? 1 : 4) {}
   double weight(int k) const {
      static const double w[] = {-1./16,9./16,9./16,-1./16};
      return count==1 ? 1. : w[k];
   }
};

inline Vector prolong(const Plane& coarse, int i, int j) {
   const Stencil x(i), y(j);
   Vector value{};
   if (x.first<coarse.ib || x.first+x.count-1>coarse.ie ||
       y.first<coarse.jb || y.first+y.count-1>coarse.je) return value;
   for (int b=0; b<y.count; ++b)
      for (int a=0; a<x.count; ++a) {
         const double w=x.weight(a)*y.weight(b);
         const auto& u=coarse(x.first+a,y.first+b);
         for (int c=0;c<3;++c) value[c]+=w*u[c];
      }
   return value;
}

inline Vector restrict_to_coarse(const Plane& fine, int i, int j) {
   // The existing interface equation uses 4*restriction, the transpose of prolongation.
   static const int offset[]={-3,-1,0,1,3};
   static const double weight[]={-1./16,9./16,1.,9./16,-1./16};
   Vector value{};
   for (int b=0;b<5;++b)
      for (int a=0;a<5;++a) {
         const auto& u=fine(2*i-1+offset[a],2*j-1+offset[b]);
         for (int c=0;c<3;++c) value[c]+=weight[a]*weight[b]*u[c];
      }
   return value;
}
}
#endif
