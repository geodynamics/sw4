#include "EW.h"
#ifdef SW4_SINGLE_PRECISION
#include "CartesianInterfacePlane.h"
#endif
#if defined(SW4_USE_RAJA) // SW4 backend
#include "Mspace.h"
#include "caliper.h"
#else // SW4 backend
#endif // SW4 backend
#include "cf_interface.h"

#if defined(SW4_USE_RAJA) // SW4 backend
#include "policies.h"

#else // SW4 backend
#endif // SW4 backend
#define SQR(x) ((x)*(x))

extern "C"
{
   void twfrsurfz_wind( int *ifirst, int *ilast, int *jfirst, int *jlast, int *kfirst, int *klast,
                        float_sw4 *h, int* kz, float_sw4 *t, float_sw4 *omega, float_sw4 *c, float_sw4 *phase, float_sw4 *bforce,
                        float_sw4 *mu, float_sw4 *lambda, float_sw4 *zmin,
                        int *i1, int *i2, int *j1, int *j2 );

   void twfrsurfz_att_wind( int ifirst, int ilast, int jfirst, int jlast, int kfirst, int klast,
                          float_sw4 h, int kz, float_sw4 t, float_sw4 omega, float_sw4 c, float_sw4 phase,
                          float_sw4 *bforce, float_sw4 *mu, float_sw4 *lambda, float_sw4 zmin,
                          int i1, int i2, int j1, int j2 );
   void twfrsurfzsg_wind( int ifirst, int ilast, int jfirst, int jlast, int kfirst, int klast,
                          float_sw4 h, int kz, float_sw4 t, float_sw4 omega, float_sw4 c, float_sw4 phase, float_sw4 omstrx, float_sw4 omstry,
                          float_sw4 *bforce, float_sw4 *mu, float_sw4 *lambda, float_sw4 zmin,
                          int i1, int i2, int j1, int j2 );

   void twfrsurfzsg_att_wind( int ifirst, int ilast, int jfirst, int jlast, int kfirst, int klast,
                          float_sw4 h, int kz, float_sw4 t, float_sw4 omega, float_sw4 c, float_sw4 phase, float_sw4 omstrx, float_sw4 omstry,
                          float_sw4 *bforce, float_sw4 *mu, float_sw4 *lambda, float_sw4 zmin,
                          int i1, int i2, int j1, int j2 );
}

//-----------------------------------------------------------------------
void EW::consintp( Sarray& Uf, Sarray& Unextf, Sarray& Bf, Sarray& Muf, Sarray& Lambdaf, Sarray& Rhof, float_sw4 hf,
                   Sarray& Uc, Sarray& Unextc, Sarray& Bc, Sarray& Muc, Sarray& Lambdac, Sarray& Rhoc, float_sw4 hc,
                   float_sw4 cof, int gc, int gf, int is_periodic[2])
{
#ifdef SW4_SINGLE_PRECISION
#ifdef SW4_USE_RAJA
   SYNC_STREAM;
#endif
   const int kf=m_global_nz[gf];
   const double dt2=double(mDt)*mDt/cof;
   sw4_interface::CartesianSide fine(Uf,Unextf,Bf,Muf,Lambdaf,Rhof,
       m_sg_str_x[gf],m_sg_str_y[gf],kf,kf+1,
       m_iStartInt[gf],m_iEndInt[gf],m_jStartInt[gf],m_jEndInt[gf],
       double(m_sbop[0])/hf,dt2*m_ghcof[0]/hf/hf);
   sw4_interface::CartesianSide coarse(Uc,Unextc,Bc,Muc,Lambdac,Rhoc,
       m_sg_str_x[gc],m_sg_str_y[gc],1,0,
       m_iStartInt[gc],m_iEndInt[gc],m_jStartInt[gc],m_jEndInt[gc],
       double(m_sbop[0])/hc,dt2*m_ghcof[0]/hc/hc);
   int iterations=0;
   const double residual=sw4_interface::solve_cartesian(fine,coarse,m_ppadding,
       m_neighbor,m_cartesian_communicator,m_cirelfact,m_citol,m_cimaxiter,iterations);
   if (!(residual<=m_citol) && proc_zero())
      cout << "EW::consintp, Warning, no convergence. err = " << residual << " tol= " << m_citol << endl;
   if (mVerbose>=4 && proc_zero())
      cout << "EW::consintp, no of iterations= " << iterations << " Jac iteration error= " << residual << endl;
   fine.store(Uf,kf+1);
   coarse.store(Uc,0);
   return;
#endif

   // At boundaries to the left and right, at least three ghost points are required
   // e.g., domain in i-direction:   i=-2,-1,0,1,2,...,Ni,Ni+1,Ni+2,Ni+3
   // we solve for ghost points at i=2,..,Ni-1, assuming Dirichlet conditions given on i=1,i=Ni and
   // at the ghost points i=-2,-1,0,Ni+1,Ni+2,Ni+3.
   //
   // The arrays Bf,Unextf, etc are assumed to be computed with all z-ghost points zero,
   // i.e., Uf(i,Nkf+1) was zero for i=-2,-1,..,Ni+3 when Bf and Unextf were evaluated from Uf
   // (similarly for Unextc and Bc).
   //
   // Before this routine is called, correct boundary values for
   // Uf(-2,Nkf+1),..Uf(1,Nkf+1) (and similarly at the upper i-boundary, and for Uc) must be imposed.
   // In this way the restriction and prolongation stencils can be computed without any special
   // treatment near the (i,j)-boundaries.


#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_FUNCTION;
  // At boundaries to the left and right, at least three ghost points are
  // required e.g., domain in i-direction:   i=-2,-1,0,1,2,...,Ni,Ni+1,Ni+2,Ni+3
  // we solve for ghost points at i=2,..,Ni-1, assuming Dirichlet conditions
  // given on i=1,i=Ni and at the ghost points i=-2,-1,0,Ni+1,Ni+2,Ni+3.
  //
  // The arrays Bf,Unextf, etc are assumed to be computed with all z-ghost
  // points zero, i.e., Uf(i,Nkf+1) was zero for i=-2,-1,..,Ni+3 when Bf and
  // Unextf were evaluated from Uf (similarly for Unextc and Bc).
  //
  // Before this routine is called, correct boundary values for
  // Uf(-2,Nkf+1),..Uf(1,Nkf+1) (and similarly at the upper i-boundary, and for
  // Uc) must be imposed. In this way the restriction and prolongation stencils
  // can be computed without any special treatment near the (i,j)-boundaries.


#else // SW4 backend
#endif // SW4 backend
float_sw4 *a_strc_x = m_sg_str_x[gc];
   float_sw4 *a_strc_y = m_sg_str_y[gc];
   float_sw4 *a_strf_x  = m_sg_str_x[gf];
   float_sw4 *a_strf_y  = m_sg_str_y[gf];

// stretching on the coarse side
#if defined(SW4_USE_RAJA) // SW4 backend
const int miStartgc = m_iStart[gc];
  const int mjStartgc = m_jStart[gc];
#define strc_x(i) a_strc_x[(i - miStartgc)]
#define strc_y(j) a_strc_y[(j - mjStartgc)]

  // stretching on the fine side

#else // SW4 backend
#define strc_x(i) a_strc_x[(i-m_iStart[gc])]
#define strc_y(j) a_strc_y[(j-m_jStart[gc])]

// stretching on the fine side
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
const int miStartgf = m_iStart[gf];
  const int mjStartgf = m_jStart[gf];
#define strf_x(i) a_strf_x[(i - miStartgf)]
#define strf_y(j) a_strf_y[(j - mjStartgf)]


#else // SW4 backend
#define strf_x(i) a_strf_x[(i-m_iStart[gf])]
#define strf_y(j) a_strf_y[(j-m_jStart[gf])]



#endif // SW4 backend
const float_sw4 i16 = 1.0/16;
   const float_sw4 i256 = 1.0/256;
   const float_sw4 i1024 = 1.0/1024;

   int jcb, jce, icb, ice, jfb, jfe, ifb, ife, nkf;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
float_sw4 nuf = mDt*mDt/(cof*hf*hf); // cof=12 for the predictor, cof=1 for the corrector (argument to this routine)

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
float_sw4 nuc = mDt*mDt/(cof*hc*hc);
   float_sw4 ihc = 1/hc, ihf=1/hf;

#endif // SW4 backend
float_sw4 jacerr = m_citol+1,jacerr0;
   float_sw4 relax;
   int it = 0;
   relax = m_cirelfact;

   icb = m_iStartInt[gc];
   ifb = m_iStartInt[gf];

   ice = m_iEndInt[gc];
   ife = m_iEndInt[gf];

   jcb = m_jStartInt[gc];
   jfb = m_jStartInt[gf];

   jce = m_jEndInt[gc];
   jfe = m_jEndInt[gf];

   nkf = m_global_nz[gf];

#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 rmax[6] = {0, 0, 0, 0, 0, 0};
  Sarray UcNew(3, m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], 0, 0,
               __FILE__, __LINE__);  // only one k-index
  Sarray UfNew(3, m_iStart[gf], m_iEnd[gf], m_jStart[gf], m_jEnd[gf], nkf + 1,
               nkf + 1, __FILE__, __LINE__);  // the k-index is arbitrary,
  Sarray UnextcInterp(3, m_iStart[gf], m_iEnd[gf], m_jStart[gf], m_jEnd[gf], 1,
                      1, __FILE__, __LINE__);  // the k-index is arbitrary,
  SView &UnextcInterpV = UnextcInterp.getview();
  UnextcInterp.prefetch();
  SView &UnextcV = Unextc.getview();
  Unextc.prefetch();


#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SView &BfV = Bf.getview();
  Bf.prefetch();
  RAJA::RangeSegment j_range(m_jStart[gf], m_jEnd[gf] + 1);
  RAJA::RangeSegment i_range(m_iStart[gf], m_iEnd[gf] + 1);


#else // SW4 backend
#pragma omp parallel for
   for( int j=m_jStart[gf] ; j<=m_jEnd[gf] ; j++ )
      for( int i=m_iStart[gf] ; i<=m_iEnd[gf] ; i++ )
      {
// include stretching terms in Bf

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_BEGIN("CONSINTP_LOOP1");
  RAJA::kernel<CONSINTP_EXEC_POL1>(
      RAJA::make_tuple(j_range, i_range), [=] RAJA_DEVICE(int j, int i) {

  //    for( int j=m_jStart[gf] ; j<=m_jEnd[gf] ; j++ )
  //       for( int i=m_iStart[gf] ; i<=m_iEnd[gf] ; i++ )
  //       {
  // include stretching terms in Bf

#else // SW4 backend
for (int c=1; c<=3; c++)
         {
            Bf(c,i,j,nkf) = Bf(c,i,j,nkf)/(strf_x(i)*strf_y(j));
         }
      }

#pragma omp parallel for
   for( int jc=m_jStart[gc] ; jc<=m_jEnd[gc] ; jc++ )
      for( int ic=m_iStart[gc] ; ic<=m_iEnd[gc] ; ic++ )
      {
// scale normal stress by stretching
         for (int c=1; c<=3; c++)
            Bc(c,ic,jc,1) = Bc(c,ic,jc,1)/(strc_x(ic)*strc_y(jc));
      }

// pre-compute BfRestrict

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
Sarray BfRestrict(3,m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],nkf,nkf); // the k-index is arbitrary,
// using nkf since it comes from Uf(c,i,j,nkf)

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#pragma unroll
        for (int c = 1; c <= 3; c++) {
          BfV(c, i, j, nkf) = BfV(c, i, j, nkf) / (strf_x(i) * strf_y(j));
        }
      });
  SYNC_STREAM;
  SW4_MARK_END("CONSINTP_LOOP1");
  SView &BcV = Bc.getview();
  Bc.prefetch();
  RAJA::RangeSegment jc_range(m_jStart[gc], m_jEnd[gc] + 1);
  RAJA::RangeSegment ic_range(m_iStart[gc], m_iEnd[gc] + 1);
  SW4_MARK_BEGIN("CONSINTP_LOOP2");
  RAJA::kernel<CONSINTP_EXEC_POL1>(
      RAJA::make_tuple(jc_range, ic_range), [=] RAJA_DEVICE(int jc, int ic) {
// #pragma omp parallel for
//    for( int jc=m_jStart[gc] ; jc<=m_jEnd[gc] ; jc++ )
//       for( int ic=m_iStart[gc] ; ic<=m_iEnd[gc] ; ic++ )
//       {
// scale normal stress by stretching
#pragma unroll

#else // SW4 backend
#pragma omp parallel

#endif // SW4 backend
for (int c=1; c<=3; c++)
#if defined(SW4_USE_RAJA) // SW4 backend
BcV(c, ic, jc, 1) = BcV(c, ic, jc, 1) / (strc_x(ic) * strc_y(jc));
      });  // SYNC_STREAM;
  SW4_MARK_END("CONSINTP_LOOP2");
  // pre-compute BfRestrict
  Sarray BfRestrict(3, m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], nkf,
                    nkf, __FILE__, __LINE__);  // the k-index is arbitrary,
  BfRestrict.prefetch();
  // using nkf since it comes from Uf(c,i,j,nkf)
  SView &BfRestrictV = BfRestrict.getview();
  RAJA::RangeSegment c_range(1, 4);
  RAJA::RangeSegment j3_range(jcb, jce + 1);
  RAJA::RangeSegment i3_range(icb, ice + 1);
  SW4_MARK_BEGIN("CONSINTP_LOOP3");
  RAJA::kernel<RHS4_EXEC_POL_ASYNC>(
      RAJA::make_tuple(c_range, j3_range, i3_range),
      [=] RAJA_DEVICE(int c, int jc, int ic) {
        // #pragma omp parallel
        //    for (int c=1; c<=3; c++)
        // #pragma omp for
        //       for( int jc= jcb ; jc <= jce ; jc++ )
        // #pragma omp simd
        //          for( int ic= icb ; ic <= ice ; ic++ )
        //          {
        // i odd, j odd

#else // SW4 backend
#pragma omp for
      for( int jc= jcb ; jc <= jce ; jc++ )
#pragma omp simd
         for( int ic= icb ; ic <= ice ; ic++ )
         {
// i odd, j odd

#endif // SW4 backend
int i=2*ic-1, j=2*jc-1;

#if defined(SW4_USE_RAJA) // SW4 backend
BfRestrictV(c, ic, jc, nkf) =

#else // SW4 backend
BfRestrict(c,ic,jc,nkf)  =
#endif // SW4 backend
i1024*
#if defined(SW4_USE_RAJA) // SW4 backend
(BfV(c, i - 3, j - 3, nkf) - 9 * BfV(c, i - 3, j - 1, nkf) -
             16 * BfV(c, i - 3, j, nkf) - 9 * BfV(c, i - 3, j + 1, nkf) +
             BfV(c, i - 3, j + 3, nkf) +
             9 * (-BfV(c, i - 1, j - 3, nkf) + 9 * BfV(c, i - 1, j - 1, nkf) +
                  16 * BfV(c, i - 1, j, nkf) + 9 * BfV(c, i - 1, j + 1, nkf) -
                  BfV(c, i - 1, j + 3, nkf)) +
             16 * (-BfV(c, i, j - 3, nkf) + 9 * BfV(c, i, j - 1, nkf) +
                   16 * BfV(c, i, j, nkf) + 9 * BfV(c, i, j + 1, nkf) -
                   BfV(c, i, j + 3, nkf))  // with Bf(i,j)
             + 9 * (-BfV(c, i + 1, j - 3, nkf) + 9 * BfV(c, i + 1, j - 1, nkf) +
                    16 * BfV(c, i + 1, j, nkf) + 9 * BfV(c, i + 1, j + 1, nkf) -
                    BfV(c, i + 1, j + 3, nkf)) +
             BfV(c, i + 3, j - 3, nkf) - 9 * BfV(c, i + 3, j - 1, nkf) -
             16 * BfV(c, i + 3, j, nkf) - 9 * BfV(c, i + 3, j + 1, nkf) +
             BfV(c, i + 3, j + 3, nkf));
      });  // SYNC_STREAM;
  SW4_MARK_END("CONSINTP_LOOP3");
  // index bounds for loops below

#else // SW4 backend
(
               Bf(c,i-3,j-3,nkf)-9*Bf(c,i-3,j-1,nkf)-16*Bf(c,i-3,j,nkf)-9*Bf(c,i-3,j+1,nkf)+Bf(c,i-3,j+3,nkf)
               +9*(-Bf(c,i-1,j-3,nkf)+9*Bf(c,i-1,j-1,nkf)+16*Bf(c,i-1,j,nkf)+9*Bf(c,i-1,j+1,nkf)-Bf(c,i-1,j+3,nkf))
               +16*(-Bf(c,i,  j-3,nkf)+9*Bf(c,i,  j-1,nkf)+16*Bf(c,i,  j,nkf)+9*Bf(c,i,  j+1,nkf)-Bf(c,i,  j+3,nkf)) // with Bf(i,j)
               +9*(-Bf(c,i+1,j-3,nkf)+9*Bf(c,i+1,j-1,nkf)+16*Bf(c,i+1,j,nkf)+9*Bf(c,i+1,j+1,nkf)-Bf(c,i+1,j+3,nkf)) +
               Bf(c,i+3,j-3,nkf)-9*Bf(c,i+3,j-1,nkf)-16*Bf(c,i+3,j,nkf)-9*Bf(c,i+3,j+1,nkf)+Bf(c,i+3,j+3,nkf)
               );
         }

// index bounds for loops below

#endif // SW4 backend
int ifodd = ifb, ifeven= ifb;
   if (ifeven % 2 == 1) ifeven++; // make sure ifeven is even
   if (ifodd % 2 == 0) ifodd++; // make sure ifodd is odd

   int jfodd = jfb, jfeven = jfb;
   if (jfodd % 2 == 0) jfodd++; // make sure jfodd is odd
   if (jfeven % 2 == 1) jfeven++; // make sure jfeven is even

// pre-compute UnextcInterp

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
Sarray UnextcInterp(3,m_iStart[gf], m_iEnd[gf],m_jStart[gf],m_jEnd[gf],1,1); // the k-index is arbitrary,
// using k=1 since it comes from Unextc(c,ic,jc,1)
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
#pragma omp parallel
   for (int c=1; c<=3; c++)
   {
// this works but is a bit awkward
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_BEGIN("CONSINTP_LOOP4");
  //#pragma omp parallel
  // for (int c=1; c<=3; c++)
  {
    // this works but is a bit awkward
    // The instantiaion below needs to be long for Raja master. bug is fixed in
    // developer branch
    RAJA::TypedRangeStrideSegment<long> jeven_range(jfeven, jfe + 1, 2);
    RAJA::TypedRangeStrideSegment<long> iodd_range(ifodd, ife + 1, 2);

    RAJA::kernel<CONSINTP_EXEC_POL1>(
        RAJA::make_tuple(jeven_range, iodd_range),
        [=] RAJA_DEVICE(int j, int i) {
          // #pragma omp for
          //       for( int j=jfeven; j <= jfe ; j+=2 ) // odd-i, even-j
          // #pragma omp simd
          //          for( int i=ifodd ; i <= ife ; i+=2 )
          //          {

#else // SW4 backend
#pragma omp for
      for( int j=jfeven; j <= jfe ; j+=2 ) // odd-i, even-j
#pragma omp simd
         for( int i=ifodd ; i <= ife ; i+=2 )
         {

#endif // SW4 backend
int ic = (i+1)/2;
            int jc = j/2;

#if defined(SW4_USE_RAJA) // SW4 backend
for (int c = 1; c <= 3; c++)
            UnextcInterpV(c, i, j, 1) =
                i16 * (-UnextcV(c, ic, jc - 1, 1) +
                       9 * (UnextcV(c, ic, jc, 1) + UnextcV(c, ic, jc + 1, 1)) -
                       UnextcV(c, ic, jc + 2, 1));
        });
    // this works but is a bit awkward

    RAJA::TypedRangeStrideSegment<long> jodd_range(jfodd, jfe + 1, 2);
    RAJA::TypedRangeStrideSegment<long> ieven_range(ifeven, ife + 1, 2);

    RAJA::kernel<CONSINTP_EXEC_POL1>(
        RAJA::make_tuple(jodd_range, ieven_range),
        [=] RAJA_DEVICE(int j, int i) {
          // #pragma omp for
          //       for( int j=jfodd; j <= jfe ; j+=2 ) // odd-j
          // #pragma omp simd
          //          for( int i=ifeven ; i <= ife ; i+=2 ) // even-i
          //          {
          int ic = i / 2;
          int jc = (j + 1) / 2;
          for (int c = 1; c <= 3; c++)
            UnextcInterpV(c, i, j, 1) =
                i16 * (-UnextcV(c, ic - 1, jc, 1) +
                       9 * (UnextcV(c, ic, jc, 1) + UnextcV(c, ic + 1, jc, 1)) -
                       UnextcV(c, ic + 2, jc, 1));
        });
    // this works but is a bit awkward

    RAJA::kernel<CONSINTP_EXEC_POL1>(
        RAJA::make_tuple(jeven_range, ieven_range),
        [=] RAJA_DEVICE(int j, int i) {
          // #pragma omp for
          //       for( int j=jfeven; j <= jfe ; j+=2 ) // even-j
          // #pragma omp simd
          //          for( int i=ifeven ; i <= ife ; i+=2 ) // even-i
          //          {
          int ic = i / 2;
          int jc = j / 2;
          for (int c = 1; c <= 3; c++)
            UnextcInterpV(c, i, j, 1) =
                i256 *
                (UnextcV(c, ic - 1, jc - 1, 1) -
                 9 * (UnextcV(c, ic, jc - 1, 1) +
                      UnextcV(c, ic + 1, jc - 1, 1)) +
                 UnextcV(c, ic + 2, jc - 1, 1) +
                 9 * (-UnextcV(c, ic - 1, jc, 1) +
                      9 * (UnextcV(c, ic, jc, 1) + UnextcV(c, ic + 1, jc, 1)) -
                      UnextcV(c, ic + 2, jc, 1) -
                      UnextcV(c, ic - 1, jc + 1, 1) +
                      9 * (UnextcV(c, ic, jc + 1, 1) +
                           UnextcV(c, ic + 1, jc + 1, 1)) -
                      UnextcV(c, ic + 2, jc + 1, 1)) +
                 UnextcV(c, ic - 1, jc + 2, 1) -
                 9 * (UnextcV(c, ic, jc + 2, 1) +
                      UnextcV(c, ic + 1, jc + 2, 1)) +
                 UnextcV(c, ic + 2, jc + 2, 1));
        });

#else // SW4 backend
UnextcInterp(c,i,j,1) = i16*(-Unextc(c,ic,jc-1,1)+9*(Unextc(c,ic,jc,1)+Unextc(c,ic,jc+1,1))-Unextc(c,ic,jc+2,1));
#endif // SW4 backend
}
// this works but is a bit awkward
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_END("CONSINTP_LOOP4");
  // Allocate space for the updated values of Uf and Uc (ghost points only)

#else // SW4 backend
#pragma omp for
      for( int j=jfodd; j <= jfe ; j+=2 ) // odd-j
#pragma omp simd
         for( int i=ifeven ; i <= ife ; i+=2 ) // even-i
         {
            int ic = i/2;
            int jc = (j+1)/2;
            UnextcInterp(c,i,j,1) = i16*(-Unextc(c,ic-1,jc,1)+9*(Unextc(c,ic,jc,1)+Unextc(c,ic+1,jc,1))-Unextc(c,ic+2,jc,1));
         }
// this works but is a bit awkward
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_BEGIN("CONSINTP_SARRAY_ALLOCATION");
  // Sarray
  // UcNew(3,m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],0,0,__FILE__,__LINE__);
  // // only one k-index Sarray UfNew(3,m_iStart[gf],
  // m_iEnd[gf],m_jStart[gf],m_jEnd[gf],nkf+1,nkf+1,__FILE__,__LINE__); // the
  // k-index is arbitrary,

#else // SW4 backend
#pragma omp for
      for( int j=jfeven; j <= jfe ; j+=2 ) // even-j
#pragma omp simd
         for( int i=ifeven ; i <= ife ; i+=2 ) // even-i
         {
            int ic = i/2;
            int jc = j/2;
            UnextcInterp(c,i,j,1) =  i256*
               ( Unextc(c,ic-1,jc-1,1)-9*(Unextc(c,ic,jc-1,1)+Unextc(c,ic+1,jc-1,1))+Unextc(c,ic+2,jc-1,1)
      + 9*(-Unextc(c,ic-1,jc,  1)+9*(Unextc(c,ic,jc,  1)+Unextc(c,ic+1,jc,  1))-Unextc(c,ic+2,jc,  1)
      -Unextc(c,ic-1,jc+1,1)+9*(Unextc(c,ic,jc+1,1)+Unextc(c,ic+1,jc+1,1))-Unextc(c,ic+2,jc+1,1))
      +Unextc(c,ic-1,jc+2,1)-9*(Unextc(c,ic,jc+2,1)+Unextc(c,ic+1,jc+2,1))+Unextc(c,ic+2,jc+2,1) );
         }
}  // end for c=1,3

// Allocate space for the updated values of Uf and Uc (ghost points only)

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
Sarray UcNew(3,m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],0,0); // only one k-index
   Sarray UfNew(3,m_iStart[gf], m_iEnd[gf],m_jStart[gf],m_jEnd[gf],nkf+1,nkf+1); // the k-index is arbitrary,
// Start iteration

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_END("CONSINTP_SARRAY_ALLOCATION");
  // Start iteration
  SW4_MARK_BEGIN("CONSINTP ITERATION");

#else // SW4 backend
#endif // SW4 backend
while( jacerr > m_citol && it < m_cimaxiter )
   {

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
float_sw4 rmax[6]={0,0,0,0,0,0};
//
// REMARK: check jump condition in the presence of stretching function;
// stretching function may be different in the fine and coarse grids!
//
// for i=2*ic-1 and j=2*jc-1: Enforce continuity of displacements and normal stresses along the interface

//FTNC      if (m_croutines)// tmp
// optimized version for updating odd i and odd j

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax1(0);
    RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax2(0);
    RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax3(0);
    RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax4(0);
    RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax5(0);
    RAJA::ReduceMax<REDUCTION_POLICY, float_sw4> rmax6(0);

    if (m_croutines)  // tmp
                      // optimized version for updating odd i and odd j

#else // SW4 backend
#endif // SW4 backend
oddIoddJinterpJacobiOpt(
#if defined(SW4_USE_RAJA) // SW4 backend
rmax1, rmax2, rmax3, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
          UcNew.c_ptr(), m_Mufs[gf].c_ptr(), m_Mlfs[gf].c_ptr(),
          m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(), m_Mucs[gc].c_ptr(),
          m_Mlcs[gc].c_ptr(), m_Morf[gf].c_ptr(), m_Mlrf[gf].c_ptr(),
          Unextf.c_ptr(), BfRestrict.c_ptr(), Unextc.c_ptr(), Bc.c_ptr(),
          m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(),
          m_kStart.data(), m_kEnd.data(), m_iStartInt.data(), m_iEndInt.data(),
          m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf, mDt, hf, hc, cof,
          relax, m_sbop, m_ghcof);
    else
      oddIoddJinterpJacobi(rmax, Uf, UfNew, Uc, UcNew, m_Mufs[gf], m_Mlfs[gf],
                           m_Morc[gc], m_Mlrc[gc], m_Mucs[gc], m_Mlcs[gc],
                           m_Morf[gf], m_Mlrf[gf], Unextf, BfRestrict, Unextc,
                           Bc, m_iStart.data(), m_iEnd.data(), m_jStart.data(),
                           m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
                           m_iStartInt.data(), m_iEndInt.data(),
                           m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf,
                           mDt, hf, hc, cof, relax, m_sbop, m_ghcof);

    //
    // Enforce continuity of displacements along the interface (for fine ghost
    // points in between coarse points)
    //

#else // SW4 backend
rmax, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(), UcNew.c_ptr(),
                                m_Mufs[gf].c_ptr(), m_Mlfs[gf].c_ptr(), m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(),
                                m_Mucs[gc].c_ptr(), m_Mlcs[gc].c_ptr(), m_Morf[gf].c_ptr(), m_Mlrf[gf].c_ptr(),
                                Unextf.c_ptr(), BfRestrict.c_ptr(), Unextc.c_ptr(), Bc.c_ptr(),
                                m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
                                m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
                                gf, gc, nkf, mDt, hf, hc, cof, relax,
                                m_sbop, m_ghcof);
//FTNC      else
//FTNC	oddIoddJinterpJacobi(rmax, Uf, UfNew, Uc, UcNew,
//FTNC			     m_Mufs[gf], m_Mlfs[gf], m_Morc[gc], m_Mlrc[gc],
//FTNC			     m_Mucs[gc], m_Mlcs[gc], m_Morf[gf], m_Mlrf[gf],
//FTNC			     Unextf, BfRestrict, Unextc, Bc,
//FTNC			     m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
//FTNC			     m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
//FTNC			     gf, gc, nkf, mDt, hf, hc, cof, relax,
//FTNC			     m_sbop, m_ghcof);

//
// Enforce continuity of displacements along the interface (for fine ghost points in between coarse points)
//
//FTNC      if (m_croutines) // tmp
// optimized version for updating odd i and even j

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)  // tmp
                      // optimized version for updating odd i and even j

#else // SW4 backend
#endif // SW4 backend
oddIevenJinterpJacobiOpt(
#if defined(SW4_USE_RAJA) // SW4 backend
rmax4, rmax5, rmax6, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
          m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(), m_Morf[gf].c_ptr(),
          m_Mlrf[gf].c_ptr(), Unextf.c_ptr(), UnextcInterp.c_ptr(),
          m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(),
          m_kStart.data(), m_kEnd.data(), m_iStartInt.data(), m_iEndInt.data(),
          m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf, mDt, hf, hc, cof,
          relax, m_sbop, m_ghcof);
    else
      oddIevenJinterpJacobi(
          rmax, Uf, UfNew, Uc, m_Morc[gc], m_Mlrc[gc], m_Morf[gf], m_Mlrf[gf],
          Unextf, UnextcInterp, m_iStart.data(), m_iEnd.data(), m_jStart.data(),
          m_jEnd.data(), m_kStart.data(), m_kEnd.data(), m_iStartInt.data(),
          m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf,
          mDt, hf, hc, cof, relax, m_sbop, m_ghcof);


#else // SW4 backend
rmax, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
                                 m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(),
                                 m_Morf[gf].c_ptr(), m_Mlrf[gf].c_ptr(),
                                 Unextf.c_ptr(), UnextcInterp.c_ptr(),
                                 m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
                                 m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
                                 gf, gc, nkf, mDt, hf, hc, cof, relax,
                                 m_sbop, m_ghcof);
//FTNC      else
//FTNC	oddIevenJinterpJacobi(rmax, Uf, UfNew, Uc,
//FTNC			      m_Morc[gc], m_Mlrc[gc],
//FTNC			      m_Morf[gf], m_Mlrf[gf],
//FTNC			      Unextf, UnextcInterp,
//FTNC			      m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
//FTNC			      m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
//FTNC			      gf, gc, nkf, mDt, hf, hc, cof, relax,
//FTNC			      m_sbop, m_ghcof);


//FTNC      if (m_croutines)
// optimized version for updating even i and odd j

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)
      // optimized version for updating even i and odd j

#else // SW4 backend
#endif // SW4 backend
evenIoddJinterpJacobiOpt(
#if defined(SW4_USE_RAJA) // SW4 backend
rmax4, rmax5, rmax6, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
          m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(), m_Morf[gf].c_ptr(),
          m_Mlrf[gf].c_ptr(), Unextf.c_ptr(), UnextcInterp.c_ptr(),
          m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(),
          m_kStart.data(), m_kEnd.data(), m_iStartInt.data(), m_iEndInt.data(),
          m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf, mDt, hf, hc, cof,
          relax, m_sbop, m_ghcof);
    else
      evenIoddJinterpJacobi(
          rmax, Uf, UfNew, Uc, m_Morc[gc], m_Mlrc[gc], m_Morf[gf], m_Mlrf[gf],
          Unextf, UnextcInterp, m_iStart.data(), m_iEnd.data(), m_jStart.data(),
          m_jEnd.data(), m_kStart.data(), m_kEnd.data(), m_iStartInt.data(),
          m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf,
          mDt, hf, hc, cof, relax, m_sbop, m_ghcof);


#else // SW4 backend
rmax, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
                              m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(),
                              m_Morf[gf].c_ptr(), m_Mlrf[gf].c_ptr(),
                              Unextf.c_ptr(), UnextcInterp.c_ptr(),
                              m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
                              m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
                              gf, gc, nkf, mDt, hf, hc, cof, relax,
                              m_sbop, m_ghcof);
//FTNC      else
//FTNC	evenIoddJinterpJacobi(rmax, Uf, UfNew, Uc,
//FTNC			      m_Morc[gc], m_Mlrc[gc],
//FTNC			      m_Morf[gf], m_Mlrf[gf],
//FTNC			      Unextf, UnextcInterp,
//FTNC			      m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
//FTNC			      m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
//FTNC			      gf, gc, nkf, mDt, hf, hc, cof, relax,
//FTNC			      m_sbop, m_ghcof);

//FTNC      if (m_croutines)
// optimized version for updating even i and even j

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)
      // optimized version for updating even i and even j

#else // SW4 backend
#endif // SW4 backend
evenIevenJinterpJacobiOpt(
#if defined(SW4_USE_RAJA) // SW4 backend
rmax4, rmax5, rmax6, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
          m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(), m_Morf[gf].c_ptr(),
          m_Mlrf[gf].c_ptr(), Unextf.c_ptr(), UnextcInterp.c_ptr(),
          m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(),
          m_kStart.data(), m_kEnd.data(), m_iStartInt.data(), m_iEndInt.data(),
          m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf, mDt, hf, hc, cof,
          relax, m_sbop, m_ghcof);
    else
      evenIevenJinterpJacobi(
          rmax, Uf, UfNew, Uc, m_Morc[gc], m_Mlrc[gc], m_Morf[gf], m_Mlrf[gf],
          Unextf, UnextcInterp, m_iStart.data(), m_iEnd.data(), m_jStart.data(),
          m_jEnd.data(), m_kStart.data(), m_kEnd.data(), m_iStartInt.data(),
          m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(), gf, gc, nkf,
          mDt, hf, hc, cof, relax, m_sbop, m_ghcof);


#else // SW4 backend
rmax, Uf.c_ptr(), UfNew.c_ptr(), Uc.c_ptr(),
                               m_Morc[gc].c_ptr(), m_Mlrc[gc].c_ptr(),
                               m_Morf[gf].c_ptr(), m_Mlrf[gf].c_ptr(),
                               Unextf.c_ptr(), UnextcInterp.c_ptr(),
                               m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
                               m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
                               gf, gc, nkf, mDt, hf, hc, cof, relax,
                               m_sbop, m_ghcof);
//FTNC      else
//FTNC	evenIevenJinterpJacobi(rmax, Uf, UfNew, Uc,
//FTNC			       m_Morc[gc], m_Mlrc[gc],
//FTNC			       m_Morf[gf], m_Mlrf[gf],
//FTNC			       Unextf, UnextcInterp,
//FTNC			       m_iStart.data(), m_iEnd.data(), m_jStart.data(), m_jEnd.data(), m_kStart.data(), m_kEnd.data(),
//FTNC			       m_iStartInt.data(), m_iEndInt.data(), m_jStartInt.data(), m_jEndInt.data(),
//FTNC			       gf, gc, nkf, mDt, hf, hc, cof, relax,
//FTNC			       m_sbop, m_ghcof);


#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
rmax[0] = std::max(rmax[0], static_cast<float_sw4>(rmax1.get()));
    rmax[1] = std::max(rmax[1], static_cast<float_sw4>(rmax2.get()));
    rmax[2] = std::max(rmax[2], static_cast<float_sw4>(rmax3.get()));


#else // SW4 backend
#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
rmax[3] = std::max(rmax[3], static_cast<float_sw4>(rmax4.get()));
    rmax[4] = std::max(rmax[4], static_cast<float_sw4>(rmax5.get()));
    rmax[5] = std::max(rmax[5], static_cast<float_sw4>(rmax6.get()));
    SW4_MARK_BEGIN("CONSINTP::COMM_ARRAY2D");
    // std::cout<<"UFF "<<Uf.c_ptr()<<"\n"<<std::flush;

#else // SW4 backend
#endif // SW4 backend
communicate_array_2d( Uf, gf, nkf+1 );

communicate_array_2d( Uc, gc, 0 );

#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_END("CONSINTP::COMM_ARRAY2D");

#else // SW4 backend
#endif // SW4 backend
float_sw4 jacerrtmp = 0;

#if defined(SW4_USE_RAJA) // SW4 backend
for (int q = 0; q < 6; q++) {
      jacerrtmp += rmax[q];
      rmax[q] = 0;
    }
#if defined(SW4_TRACK_MPI)
    {
      std::chrono::high_resolution_clock::time_point t1, t2;
      t1 = SW4_CHRONO_NOW;
      MPI_Barrier(MPI_COMM_WORLD);
      t2 = SW4_CHRONO_NOW;
      coll_sm.insert(300, SW4_CHRONO_DURATION_US(t1, t2));
    }
#endif


#else // SW4 backend
for (int q=0; q<6; q++)
         jacerrtmp += rmax[q];


#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_BEGIN("CONSINTP::MPI_ALLREDUCE");
#if defined(SW4_TRACK_MPI)
    {
      std::chrono::high_resolution_clock::time_point t1, t2;
      t1 = SW4_CHRONO_NOW;
#endif

#else // SW4 backend
#endif // SW4 backend
MPI_Allreduce( &jacerrtmp, &jacerr, 1, m_mpifloat, MPI_MAX, m_cartesian_communicator );

#if defined(SW4_USE_RAJA) // SW4 backend
#if defined(SW4_TRACK_MPI)
      t2 = SW4_CHRONO_NOW;
      coll_sm.insert(301, SW4_CHRONO_DURATION_US(t1, t2));
    }
#endif
    SW4_MARK_END("CONSINTP::MPI_ALLREDUCE");

#else // SW4 backend
#endif // SW4 backend
if( it == 0 )
         jacerr0 = jacerr;

#if defined(SW4_USE_RAJA) // SW4 backend
if (jacerr0 > 0) jacerr = jacerr / jacerr0;

#else // SW4 backend
if( jacerr0 > 1e-38 )
         jacerr = jacerr/jacerr0;

#endif // SW4 backend
it++;


#if defined(SW4_USE_RAJA) // SW4 backend
#ifdef NO_DEVICE_FUNCTION_POINTERS
    // Without forcing, this iteration loop runs only once.
    // Force it to run 15 times for doing apples to
    // apples timing comparisons when device side function pointers
    // are not supported.
    if (it == 15)
      jacerr = m_citol * m_citol;
    else
      jacerr = 1.0;
#endif


#else // SW4 backend
#endif // SW4 backend
} // end while jacerr > eps (Outer iteration)


#if defined(SW4_USE_RAJA) // SW4 backend
SW4_MARK_END("CONSINTP ITERATION");
  if (jacerr > m_citol && proc_zero())

#else // SW4 backend
if( jacerr > m_citol && proc_zero() )
   {

#endif // SW4 backend
cout << "EW::consintp, Warning, no convergence. err = " << jacerr << " tol= " << m_citol << endl;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
cout << "          err0= " << jacerr0 << " it= " << it << endl;
   }


#endif // SW4 backend
if( proc_zero() && mVerbose >= 4 ) // 1 )
      cout << "EW::consintp, no of iterations= " << it << " Jac iteration error= " << jacerr << endl;
#undef strc_x
#undef strc_y
#undef strf_x
#undef strf_y
}

//-----------------------------------------------------------------------
void EW::checkintp( Sarray& Uf, Sarray& Unextf, Sarray& Bf, Sarray& Muf, Sarray& Lambdaf, Sarray& Rhof, float_sw4 hf,
                   Sarray& Uc, Sarray& Unextc, Sarray& Bc, Sarray& Muc, Sarray& Lambdac, Sarray& Rhoc, float_sw4 hc,
                    float_sw4 cof, int gc, int gf, int is_periodic[2], float_sw4 time)
{
   //
   // This routine computes the residual in the interpolation conditions
   //
   // time: time corresponding to time level n+1
   //
   // Uf: Fine grid displacement, defined at interior and ghost points, at time level n+1
   // Unextf: Interior contributions (incl. forcing) to the fine grid displacement, at time level n+2
   //
   // Uc: Coarse grid displacement, defined at interior and ghost points, at time level n+1
   // Unextc: Interior contributions (incl. forcing) to the coarse grid displacement, at time level n+2
   //
   // Bf: Interior contributions (incl. forcing) to the fine grid boundary traction, at time level n+1, defined for k=nkf
   // Bc: Interior contributions (incl. forcing) to the coarse grid boundary traction, at time level n+1, defined for k=1
   //
   // At boundaries to the left and right, at least three ghost points are required
   // e.g., domain in i-direction:   i=-2,-1,0,1,2,...,Ni,Ni+1,Ni+2,Ni+3
   // we solve for ghost points at i=2,..,Ni-1, assuming Dirichlet conditions given on i=1,i=Ni and
   // at the ghost points i=-2,-1,0,Ni+1,Ni+2,Ni+3.
   //
   // The arrays Bf,Unextf, etc are assumed to be computed with all z-ghost points zero,
   // i.e., Uf(i,Nkf+1) was zero for i=-2,-1,..,Ni+3 when Bf and Unextf were evaluated from Uf
   // (similarly for Unextc and Bc).
   //
   // Before this routine is called, correct boundary values for
   // Uf(-2,Nkf+1),..Uf(1,Nkf+1) (and similarly at the upper i-boundary, and for Uc) must be imposed.
   // In this way the restriction and prolongation stencils can be computed without any special
   // treatment near the (i,j)-boundaries.

   float_sw4 *a_strc_x = m_sg_str_x[gc];
   float_sw4 *a_strc_y = m_sg_str_y[gc];
   float_sw4 *a_strf_x  = m_sg_str_x[gf];
   float_sw4 *a_strf_y  = m_sg_str_y[gf];

// stretching on the coarse side
#define strc_x(i) a_strc_x[(i-m_iStart[gc])]
#define strc_y(j) a_strc_y[(j-m_jStart[gc])]

// stretching on the fine side
#define strf_x(i) a_strf_x[(i-m_iStart[gf])]
#define strf_y(j) a_strf_y[(j-m_jStart[gf])]


   const float_sw4 i16 = 1.0/16;
   const float_sw4 i256 = 1.0/256;
   const float_sw4 i1024 = 1.0/1024;

   int jcb, jce, icb, ice, jfb, jfe, ifb, ife, nkf;
   float_sw4 nuf = mDt*mDt/(cof*hf*hf); // cof=12 for the predictor, cof=1 for the corrector (argument to this routine)
   float_sw4 nuc = mDt*mDt/(cof*hc*hc);
   float_sw4 ihc = 1/hc, ihf=1/hf;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
float_sw4 jacerr = m_citol+1,jacerr0;

#endif // SW4 backend
float_sw4 relax;

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
int it = 0;

#endif // SW4 backend
relax = m_cirelfact;

   icb = m_iStartInt[gc];
   ifb = m_iStartInt[gf];

   ice = m_iEndInt[gc];
   ife = m_iEndInt[gf];

   jcb = m_jStartInt[gc];
   jfb = m_jStartInt[gf];

   jce = m_jEndInt[gc];
   jfe = m_jEndInt[gf];

   nkf = m_global_nz[gf];
// material coefficients along the interface (fine grid)
   Sarray Mlfs(m_iStart[gf],m_iEnd[gf],m_jStart[gf],m_jEnd[gf],nkf,nkf);
// make a local copy of Muf to simplify the addition of stretching
   Sarray Mufs(m_iStart[gf],m_iEnd[gf],m_jStart[gf],m_jEnd[gf],nkf,nkf);

#pragma omp parallel for
   for( int j=m_jStart[gf] ; j<=m_jEnd[gf] ; j++ )
      for( int i=m_iStart[gf] ; i<=m_iEnd[gf] ; i++ )
      {
         Mlfs(i,j,nkf) = (2*Muf(i,j,nkf)+Lambdaf(i,j,nkf))/(strf_x(i)*strf_y(j)); // (2*mu + lambda)/stretching on the fine grid
         Mufs(i,j,nkf) = Muf(i,j,nkf)/(strf_x(i)*strf_y(j)); // mu/stretching on the fine grid
// include stretching terms in Bf
         for (int c=1; c<=3; c++)
         {
            Bf(c,i,j,nkf) = Bf(c,i,j,nkf)/(strf_x(i)*strf_y(j));
         }
      }

// material coefficients along the interface (coarse grid)
   Sarray Morc(m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],1,1);
   Sarray Mlrc(m_iStart[gc],m_iEnd[gc],m_jStart[gc],m_jEnd[gc],1,1);
#pragma omp parallel for
   for( int jc=m_jStart[gc] ; jc<=m_jEnd[gc] ; jc++ )
      for( int ic=m_iStart[gc] ; ic<=m_iEnd[gc] ; ic++ )
      {
         float_sw4 irho=1/Rhoc(ic,jc,1);
         Morc(ic,jc,1) = Muc(ic,jc,1)*irho; // mu/rho on the coarse grid (no stretching)
         Mlrc(ic,jc,1) = (2*Muc(ic,jc,1)+Lambdac(ic,jc,1))*irho; // (2*mu+lambda)/rho on the coarse grid
// scale normal stress by stretching
         for (int c=1; c<=3; c++)
            Bc(c,ic,jc,1) = Bc(c,ic,jc,1)/(strc_x(ic)*strc_y(jc));
      }

// get exact boundary stresses for twilight
   Sarray BcExact;
   BcExact.define(3,m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc],1,1);
   BcExact.set_to_zero();

// get array pointers for fortran
   float_sw4* mu_ptr    = mMu[gc].c_ptr();
   float_sw4* la_ptr    = mLambda[gc].c_ptr();
   float_sw4 om = m_twilight_forcing->m_omega;
   float_sw4 ph = m_twilight_forcing->m_phase;
   float_sw4 cv = m_twilight_forcing->m_c;
   float_sw4 h  = mGridSize[gc];
   float_sw4* b_ptr = BcExact.c_ptr();
   float_sw4 omstrx = m_supergrid_taper_x[gc].get_tw_omega();
   float_sw4 omstry = m_supergrid_taper_y[gc].get_tw_omega();

   float_sw4* mua_ptr = NULL;
   float_sw4* laa_ptr   = NULL;
   if (m_use_attenuation)
   {
      mua_ptr    = mMuVE[gc][0].c_ptr();
      laa_ptr    = mLambdaVE[gc][0].c_ptr();
   }

   // fill in the interior
   int i1 = icb, i2=ice;
   int j1 = jcb, j2=jce;
   int kic=1;

   if( usingSupergrid() )
   {
//FTNC      if( m_croutines )

#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)

#else // SW4 backend
#endif // SW4 backend
twfrsurfzsg_wind_ci( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
                              hc, kic, time, om, cv, ph, omstrx, omstry,
                              b_ptr, mu_ptr, la_ptr, m_zmin[gc], i1, i2, j1, j2 );
//FTNC      else
//FTNC	 twfrsurfzsg_wind( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
//FTNC			   hc, kic, time, om, cv, ph, omstrx, omstry,
//FTNC			   b_ptr, mu_ptr, la_ptr, m_zmin[gc], i1, i2, j1, j2 );

#if defined(SW4_USE_RAJA) // SW4 backend
else
      twfrsurfzsg_wind(m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc],
                       m_kStart[gc], m_kEnd[gc], hc, kic, time, om, cv, ph,
                       omstrx, omstry, b_ptr, mu_ptr, la_ptr, m_zmin[gc], i1,
                       i2, j1, j2);

#else // SW4 backend
#endif // SW4 backend
if (m_use_attenuation) // only 1 mechanism with twilight forcing
      {
//FTNC	 if( m_croutines )

#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)

#else // SW4 backend
#endif // SW4 backend
twfrsurfzsg_att_wind_ci( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
                                     hc, kic,
#if defined(SW4_USE_RAJA) // SW4 backend
time, om, cv, ph, omstrx, omstry, b_ptr,
                                mua_ptr, laa_ptr, m_zmin[gc], i1, i2, j1, j2);
      else
        twfrsurfzsg_att_wind(m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc],
                             m_kStart[gc], m_kEnd[gc], hc, kic, time, om, cv,
                             ph, omstrx, omstry, b_ptr, mua_ptr, laa_ptr,
                             m_zmin[gc], i1, i2, j1, j2);

#else // SW4 backend
time, om, cv, ph, omstrx, omstry,
                                     b_ptr, mua_ptr, laa_ptr, m_zmin[gc], i1, i2, j1, j2 );
//FTNC	 else
//FTNC	    twfrsurfzsg_att_wind( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
//FTNC				  hc, kic, time, om, cv, ph, omstrx, omstry,
//FTNC				  b_ptr, mua_ptr, laa_ptr, m_zmin[gc], i1, i2, j1, j2 );

#endif // SW4 backend
}
   }
   else
   {
//FTNC      if( m_croutines )

#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)

#else // SW4 backend
#endif // SW4 backend
twfrsurfz_wind_ci( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
                            hc, kic, time, om, cv, ph,
                            b_ptr, mu_ptr, la_ptr, m_zmin[gc], i1, i2, j1, j2 );
//FTNC      else
//FTNC	 twfrsurfz_wind( &m_iStart[gc], &m_iEnd[gc], &m_jStart[gc], &m_jEnd[gc], &m_kStart[gc], &m_kEnd[gc],
//FTNC			 &hc, &kic, &time, &om, &cv, &ph,
//FTNC			 b_ptr, mu_ptr, la_ptr, &m_zmin[gc], &i1, &i2, &j1, &j2 );

#if defined(SW4_USE_RAJA) // SW4 backend
else
      twfrsurfz_wind(&m_iStart[gc], &m_iEnd[gc], &m_jStart[gc], &m_jEnd[gc],
                     &m_kStart[gc], &m_kEnd[gc], &hc, &kic, &time, &om, &cv,
                     &ph, b_ptr, mu_ptr, la_ptr, &m_zmin[gc], &i1, &i2, &j1,
                     &j2);

#else // SW4 backend
#endif // SW4 backend
if (m_use_attenuation) // only 1 mechanism with twilight forcing
      {
//FTNC	 if( m_croutines )

#if defined(SW4_USE_RAJA) // SW4 backend
if (m_croutines)
        twfrsurfz_att_wind_ci(m_iStart[gc], m_iEnd[gc], m_jStart[gc],
                              m_jEnd[gc], m_kStart[gc], m_kEnd[gc], hc, kic,
                              time, om, cv, ph, b_ptr, mua_ptr, laa_ptr,
                              m_zmin[gc], i1, i2, j1, j2);
      else
        twfrsurfz_att_wind(m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc],

#else // SW4 backend
twfrsurfz_att_wind_ci( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc],
#endif // SW4 backend
m_kStart[gc], m_kEnd[gc],
                                   hc, kic, time, om, cv, ph,

b_ptr, mua_ptr, laa_ptr, m_zmin[gc], i1, i2, j1, j2 );
//FTNC	 else
//FTNC	    twfrsurfz_att_wind( m_iStart[gc], m_iEnd[gc], m_jStart[gc], m_jEnd[gc], m_kStart[gc], m_kEnd[gc],
//FTNC				hc, kic, time, om, cv, ph,
//FTNC				b_ptr, mua_ptr, laa_ptr, m_zmin[gc], i1, i2, j1, j2 );

}
   }

// save displcements and boundary stresses on file (assume 1 proc)
   FILE *fpf=fopen("fine-stress.dat","w");
   FILE *fpc=fopen("coarse-stress.dat","w");
   FILE *fe=fopen("tw-stress.dat","w");

// compute residuals
   float_sw4 rmax[6]={0,0,0,0,0,0};
   float_sw4 err2_stress=0, errmax_stress=0;
   float_sw4 f2_stress=0, fmax_stress=0;
//
// REMARK: check jump condition in the presence of stretching function;
// stretching function may be different in the fine and coarse grids!
//
// for i=2*ic-1 and j=2*jc-1: Enforce continuity of displacements and normal stresses along the interface
   printf("checkintp: icb=%d, ice=%d, jcb=%d, jce=%d\n", icb, ice, jcb, jce);

   // Can not parallellize: file write in loop
   // #pragma omp parallel for reduction(+:err2_stress,f2_stress) reduction(max:errmax_stress,fmax_stress)
   for( int jc= jcb ; jc <= jce ; jc++ )
      for( int ic= icb ; ic <= ice ; ic++ )
      {
// i odd, j odd
         int i=2*ic-1, j=2*jc-1;

#if defined(SW4_USE_RAJA) // SW4 backend
float_sw4 a12, err_c, err_f;
      // setup 2x2 system matrix
      // unknowns: (Uf, Uc)
      // eqn 1: continuity of normal stress: NEED stretching
      // a11 = 0.25*Mufs(i,j,nkf)*m_sbop[0]*ihf; // ihf = 1/h on the fine grid;
      // Mufs contains stretching

#else // SW4 backend
float_sw4 a11, a12, a21, a22, err_c, err_f;
         // setup 2x2 system matrix
         // unknowns: (Uf, Uc)
// eqn 1: continuity of normal stress: NEED stretching

#endif // SW4 backend
#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
a11 = 0.25*Mufs(i,j,nkf)*m_sbop[0]*ihf; // ihf = 1/h on the fine grid; Mufs contains stretching

#endif // SW4 backend
a12 = Muc(ic,jc,1)*m_sbop[0]*ihc/(strc_x(ic)*strc_y(jc));  // ihc = 1/h on the coarse grid
// eqn 2: continuity of displacement
// nuf = dt^2/(cof * hf^2), nuc = dt^2/(cof * hc^2)

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
a21 = nuf/Rhof(i,j,nkf)*Muf(i,j,nkf)*m_ghcof[0];
         a22 =-nuc/Rhoc(ic,jc,1)*Muc(ic,jc,1)*m_ghcof[0];
//
//       save results for c=1,2,3

#endif // SW4 backend
float_sw4 fstress[3], cstress[3];

         for( int c=1 ; c <= 2 ; c++ ) //  the 2 tangential components ?
         {
// apply the restriction operator to the normal stress on the interface (Bf is on the fine grid)
// scale Bf by 1/strf ?
// fine grid stress
            fstress[c-1] = -0.25*Mufs(i,j,nkf)*m_sbop[0]*ihf*Uf(c,i,j,nkf+1); // -a11*Uf

// add in interpolation terms along the interface  (negative sign because this is the k=Nk boundary)
            fstress[c-1] += -i1024*m_sbop[0]*ihf*(
               Mufs(i-3,j-3,nkf)*Uf(c,i-3,j-3,nkf+1) - 9*Mufs(i-3,j-1,nkf)*Uf(c,i-3,j-1,nkf+1)
               -16*Mufs(i-3,j,  nkf)*Uf(c,i-3,  j,nkf+1) - 9*Mufs(i-3,j+1,nkf)*Uf(c,i-3,j+1,nkf+1)
               +Mufs(i-3,j+3,nkf)*Uf(c,i-3,j+3,nkf+1) +
               9*(  -Mufs(i-1,j-3,nkf)*Uf(c,i-1,j-3,nkf+1) + 9*Mufs(i-1,j-1,nkf)*Uf(c,i-1,j-1,nkf+1)
                    +16*Mufs(i-1,j,  nkf)*Uf(c,i-1,j,  nkf+1) + 9*Mufs(i-1,j+1,nkf)*Uf(c,i-1,j+1,nkf+1)
                    -Mufs(i-1,j+3,nkf)*Uf(c,i-1,j+3,nkf+1) ) +
               16*(  -Mufs(i,  j-3,nkf)*Uf(c,i,  j-3,nkf+1) + 9*Mufs(i,  j-1,nkf)*Uf(c,i,  j-1,nkf+1) // NOTE: the Uf(i,j) term is in a11
                     + 9*Mufs(i,  j+1,nkf)*Uf(c,i,  j+1,nkf+1)
                     -Mufs(i,  j+3,nkf)*Uf(c,i,  j+3,nkf+1) ) +
               9*(  -Mufs(i+1,j-3,nkf)*Uf(c,i+1,j-3,nkf+1) + 9*Mufs(i+1,j-1,nkf)*Uf(c,i+1,j-1,nkf+1)
                    +16*Mufs(i+1,j,  nkf)*Uf(c,i+1,j,  nkf+1) + 9*Mufs(i+1,j+1,nkf)*Uf(c,i+1,j+1,nkf+1)
                    -Mufs(i+1,j+3,nkf)*Uf(c,i+1,j+3,nkf+1) ) +
               Mufs(i+3,j-3,nkf)*Uf(c,i+3,j-3,nkf+1) - 9*Mufs(i+3,j-1,nkf)*Uf(c,i+3,j-1,nkf+1)
               -16*Mufs(i+3,j,  nkf)*Uf(c,i+3,j,  nkf+1) - 9*Mufs(i+3,j+1,nkf)*Uf(c,i+3,j+1,nkf+1)
               +Mufs(i+3,j+3,nkf)*Uf(c,i+3,j+3,nkf+1) );

//  add interpolated interior terms
            fstress[c-1]  += i1024*(
               Bf(c,i-3,j-3,nkf)-9*Bf(c,i-3,j-1,nkf)-16*Bf(c,i-3,j,nkf)-9*Bf(c,i-3,j+1,nkf)+Bf(c,i-3,j+3,nkf)
               +9*(-Bf(c,i-1,j-3,nkf)+9*Bf(c,i-1,j-1,nkf)+16*Bf(c,i-1,j,nkf)+9*Bf(c,i-1,j+1,nkf)-Bf(c,i-1,j+3,nkf))
               +16*(-Bf(c,i,  j-3,nkf)+9*Bf(c,i,  j-1,nkf)+16*Bf(c,i,  j,nkf)+9*Bf(c,i,  j+1,nkf)-Bf(c,i,  j+3,nkf))  // NOTE: Includes Bf(i,j)
               +9*(-Bf(c,i+1,j-3,nkf)+9*Bf(c,i+1,j-1,nkf)+16*Bf(c,i+1,j,nkf)+9*Bf(c,i+1,j+1,nkf)-Bf(c,i+1,j+3,nkf)) +
               Bf(c,i+3,j-3,nkf)-9*Bf(c,i+3,j-1,nkf)-16*Bf(c,i+3,j,nkf)-9*Bf(c,i+3,j+1,nkf)+Bf(c,i+3,j+3,nkf)
               );

// fine stress without interpolation
//            fstress[c-1] = -Mufs(i,j,nkf)*m_sbop[0]*ihf*Uf(c,i,j,nkf+1) + Bf(c,i,  j,nkf);

// coarse stress: ghost point + interior contribution
            cstress[c-1] = Muc(ic,jc,1)*m_sbop[0]*ihc/(strc_x(ic)*strc_y(jc))*Uc(c,ic,jc,0) + Bc(c,ic,jc,1); // a12

         } // end for c=1,2

// setup the matrix for the 3rd component of the normal stress (different coefficients)
         // NEED stretching terms in a11 & a12

#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
a11 = 0.25*Mlfs(i,j,nkf)*m_sbop[0]*ihf; // Mlfs contains stretching

#endif // SW4 backend
a12 = (2*Muc(ic,jc,1)+Lambdac(ic,jc,1))*m_sbop[0]*ihc/(strc_x(ic)*strc_y(jc));


#if defined(SW4_USE_RAJA) // SW4 backend
#else // SW4 backend
a21 = nuf/Rhof(i,j,nkf)*(2*Muf(i,j,nkf)+Lambdaf(i,j,nkf))*m_ghcof[0];
         a22 =-nuc/Rhoc(ic,jc,1)*(2*Muc(ic,jc,1)+Lambdac(ic,jc,1))*m_ghcof[0];

// apply the restriction operator to the fine grid normal stress grid function (Bf)
// scale Bf for stretching?
//  (negative sign because this is the k=Nk boundary)

#endif // SW4 backend
fstress[2] = -0.25*Mlfs(i,j,nkf)*m_sbop[0]*ihf*Uf(3,i,j,nkf+1); // -a11*Uf

// add in interpolation terms (negative sign because this is the k=Nk boundary)
         fstress[2] += -i1024*m_sbop[0]*ihf*(
            Mlfs(i-3,j-3,nkf)*Uf(3,i-3,j-3,nkf+1) - 9*Mlfs(i-3,j-1,nkf)*Uf(3,i-3,j-1,nkf+1)
            -16*Mlfs(i-3,j,  nkf)*Uf(3,i-3,  j,nkf+1) - 9*Mlfs(i-3,j+1,nkf)*Uf(3,i-3,j+1,nkf+1)
            +Mlfs(i-3,j+3,nkf)*Uf(3,i-3,j+3,nkf+1) +
            9*(  -Mlfs(i-1,j-3,nkf)*Uf(3,i-1,j-3,nkf+1) + 9*Mlfs(i-1,j-1,nkf)*Uf(3,i-1,j-1,nkf+1)
                 +16*Mlfs(i-1,j,  nkf)*Uf(3,i-1,j,  nkf+1) + 9*Mlfs(i-1,j+1,nkf)*Uf(3,i-1,j+1,nkf+1)
                 -Mlfs(i-1,j+3,nkf)*Uf(3,i-1,j+3,nkf+1) ) +
            16*(  -Mlfs(i,  j-3,nkf)*Uf(3,i,  j-3,nkf+1) + 9*Mlfs(i,  j-1,nkf)*Uf(3,i,  j-1,nkf+1)  // NOTE: excludes Uf(3,i,j)
                  + 9*Mlfs(i,  j+1,nkf)*Uf(3,i,  j+1,nkf+1)
                  -Mlfs(i,  j+3,nkf)*Uf(3,i,  j+3,nkf+1) ) +
            9*(  -Mlfs(i+1,j-3,nkf)*Uf(3,i+1,j-3,nkf+1) + 9*Mlfs(i+1,j-1,nkf)*Uf(3,i+1,j-1,nkf+1)
                 +16*Mlfs(i+1,j,  nkf)*Uf(3,i+1,j,  nkf+1) + 9*Mlfs(i+1,j+1,nkf)*Uf(3,i+1,j+1,nkf+1)
                 -Mlfs(i+1,j+3,nkf)*Uf(3,i+1,j+3,nkf+1) ) +
            Mlfs(i+3,j-3,nkf)*Uf(3,i+3,j-3,nkf+1) - 9*Mlfs(i+3,j-1,nkf)*Uf(3,i+3,j-1,nkf+1)
            -16*Mlfs(i+3,j,  nkf)*Uf(3,i+3,j,  nkf+1) - 9*Mlfs(i+3,j+1,nkf)*Uf(3,i+3,j+1,nkf+1)
            +Mlfs(i+3,j+3,nkf)*Uf(3,i+3,j+3,nkf+1) );

// add in the interior contribution
         fstress[2] += i1024*(
            Bf(3,i-3,j-3,nkf)-9*Bf(3,i-3,j-1,nkf)-16*Bf(3,i-3,j,nkf)-9*Bf(3,i-3,j+1,nkf)+Bf(3,i-3,j+3,nkf) +
            9*(-Bf(3,i-1,j-3,nkf)+9*Bf(3,i-1,j-1,nkf)+16*Bf(3,i-1,j,nkf)+9*Bf(3,i-1,j+1,nkf)-Bf(3,i-1,j+3,nkf)) +
            16*(-Bf(3,i,  j-3,nkf)+9*Bf(3,i,  j-1,nkf)+16*Bf(3,i,  j,nkf)+9*Bf(3,i,  j+1,nkf)-Bf(3,i,  j+3,nkf)) + // NOTE: includes Bf(3,i,j)
            9*(-Bf(3,i+1,j-3,nkf)+9*Bf(3,i+1,j-1,nkf)+16*Bf(3,i+1,j,nkf)+9*Bf(3,i+1,j+1,nkf)-Bf(3,i+1,j+3,nkf)) +
            Bf(3,i+3,j-3,nkf)-9*Bf(3,i+3,j-1,nkf)-16*Bf(3,i+3,j,nkf)-9*Bf(3,i+3,j+1,nkf)+Bf(3,i+3,j+3,nkf) );

// fine stress without interpolation
//            fstress[2] = -Mlfs(i,j,nkf)*m_sbop[0]*ihf*Uf(3,i,j,nkf+1) + Bf(3,i,  j,nkf);

// coarse stress: ghost point + interior contributions
         cstress[2] = a12*Uc(3,ic,jc,0) + Bc(3,ic,jc,1);

         err_c = 0;
         for (int q=0; q<3; q++)
            err_c += SQR(cstress[q]-BcExact(q+1,ic,jc,1));
         err2_stress += err_c;
         err_c = sqrt(err_c);
         if (err_c > errmax_stress) errmax_stress = err_c;

// fine grid err
         err_f = 0;
         for (int q=0; q<3; q++)
            err_f += SQR(fstress[q]-BcExact(q+1,ic,jc,1));
         f2_stress += err_f;
         err_f = sqrt(err_f);
         if (err_f > fmax_stress) fmax_stress = err_f;


// save on file
         fprintf(fpf,"%d %d %e %e %e\n", ic, jc, fstress[0], fstress[1], fstress[2]);
         fprintf(fpc,"%d %d %e %e %e\n", ic, jc, cstress[0], cstress[1], cstress[2]);

         fprintf(fe,"%d %d %e %e %e\n", ic, jc, BcExact(1,ic,jc,1), BcExact(2,ic,jc,1), BcExact(3,ic,jc,1));

      }
   err2_stress = sqrt(err2_stress/((ice-icb+1)*(jce-jcb+1)));
   f2_stress = sqrt(f2_stress/((ice-icb+1)*(jce-jcb+1)));
   printf(
#if defined(SW4_USE_RAJA) // SW4 backend
"checkintp: coinciding points: coarse grid interface stress error: "
      "max=%e, L2=%e\n",

#else // SW4 backend
"checkintp: coinciding points: coarse grid interface stress error: max=%e, L2=%e\n",
#endif // SW4 backend
errmax_stress, err2_stress);
   printf(
#if defined(SW4_USE_RAJA) // SW4 backend
"checkintp: coinciding points: fine grid interface stress error: max=%e, "
      "L2=%e\n",

#else // SW4 backend
"checkintp: coinciding points: fine grid interface stress error: max=%e, L2=%e\n",
#endif // SW4 backend
fmax_stress, f2_stress);
//
// Enforce continuity of displacements along the interface (for fine ghost points in between coarse points)
//
// TODO: insert coarse and fine stretching functions below
//
   float_sw4 rmax1=0, rmax2=0, rmax3=0;
#pragma omp parallel for reduction(max:rmax1,rmax2,rmax3)
   for( int j=jfb ; j <= jfe ; j++ )
      for( int i=ifb ; i <= ife ; i++ )
      {
         int ic, jc;
         float_sw4 a11, b1, r3;
         if( !( (i % 2 == 1 && j % 2 == 1 ) ) ) // not both i and j are odd (handled above)
         {
// updated components 1,2 of the ghost point value of Uf
            for( int c=1 ; c <= 2 ; c++ )
            {
               if( (j % 2 == 0) && (i % 2 == 1) ) // j is even, i is odd
               {
                  ic = (i+1)/2;
                  jc = j/2;
// All Unextc terms
                  b1 = i16*(-Unextc(c,ic,jc-1,1)+9*(Unextc(c,ic,jc,1)+Unextc(c,ic,jc+1,1))-Unextc(c,ic,jc+2,1));
// All Uc terms
                  b1 = b1 + nuc*m_ghcof[0]*i16*(   -Uc(c,ic,jc-1,0)*Morc(ic,jc-1,1) +
                                                   9*Uc(c,ic,jc  ,0)*Morc(ic,jc  ,1) +
                                                   9*Uc(c,ic,jc+1,0)*Morc(ic,jc+1,1)
                                                   -Uc(c,ic,jc+2,0)*Morc(ic,jc+2,1) );
               }
               if( (j % 2 == 1) && (i % 2 == 0) ) // j is odd, i is even
               {
                  ic = i/2;
                  jc = (j+1)/2;
// All Unextc terms
                  b1 = i16*(-Unextc(c,ic-1,jc,1)+9*(Unextc(c,ic,jc,1)+Unextc(c,ic+1,jc,1))-Unextc(c,ic+2,jc,1));
// All Uc terms
                  b1 = b1 + nuc*m_ghcof[0]*i16*(   -Uc(c,ic-1,jc,0)*Morc(ic-1,jc,1)+
                                                   9*Uc(c,ic,  jc,0)*Morc(ic,  jc,1)+
                                                   9*Uc(c,ic+1,jc,0)*Morc(ic+1,jc,1)
                                                   -Uc(c,ic+2,jc,0)*Morc(ic+2,jc,1));
               }
               if( (j % 2 == 0) && (i % 2 == 0) ) // i is even, j is even
               {
                  ic = i/2;
                  jc = j/2;
// All Unextc terms
                  b1 = i256*
                     ( Unextc(c,ic-1,jc-1,1)-9*(Unextc(c,ic,jc-1,1)+Unextc(c,ic+1,jc-1,1))+Unextc(c,ic+2,jc-1,1)
                       + 9*(-Unextc(c,ic-1,jc,  1)+9*(Unextc(c,ic,jc,  1)+Unextc(c,ic+1,jc,  1))-Unextc(c,ic+2,jc,  1)
                            -Unextc(c,ic-1,jc+1,1)+9*(Unextc(c,ic,jc+1,1)+Unextc(c,ic+1,jc+1,1))-Unextc(c,ic+2,jc+1,1))
                       +Unextc(c,ic-1,jc+2,1)-9*(Unextc(c,ic,jc+2,1)+Unextc(c,ic+1,jc+2,1))+Unextc(c,ic+2,jc+2,1) );

// All Uc terms
                  b1 = b1 + nuc*m_ghcof[0]*i256*(
                     Uc(c,ic-1,jc-1,0)*Morc(ic-1,jc-1,1)-9*(Uc(c,ic,  jc-1,0)*Morc(ic,  jc-1,1)+Uc(c,ic+1,jc-1,0)*Morc(ic+1,jc-1,1)) +
                     Uc(c,ic+2,jc-1,0)*Morc(ic+2,jc-1,1)
                     + 9*(
                        -Uc(c,ic-1,jc,0)*Morc(ic-1,jc,1)
                        +9*(Uc(c,ic,  jc,0)*Morc(ic,  jc,1)+Uc(c,ic+1,jc,0)*Morc(ic+1,jc,1))
                        -Uc(c,ic+2,jc,0)*Morc(ic+2,jc,1)
                        -Uc(c,ic-1,jc+1,0)*Morc(ic-1,jc+1,1)+
                        9*(Uc(c,ic,  jc+1,0)*Morc(ic,  jc+1,1)+Uc(c,ic+1,jc+1,0)*Morc(ic+1,jc+1,1))
                        -Uc(c,ic+2,jc+1,0)*Morc(ic+2,jc+1,1)
                        )
                     + Uc(c,ic-1,jc+2,0)*Morc(ic-1,jc+2,1)
                     -9*(Uc(c,ic,  jc+2,0)*Morc(ic,  jc+2,1) +Uc(c,ic+1,jc+2,0)*Morc(ic+1,jc+2,1))
                     +Uc(c,ic+2,jc+2,0)*Morc(ic+2,jc+2,1)
                     );
               }
               b1 = b1 - Unextf(c,i,j,nkf);
               a11 = nuf*m_ghcof[0]*Muf(i,j,nkf)/(Rhof(i,j,nkf));
//                  a11 = nuf*m_ghcof[0]*Muf(i,j,nkf)/(Rhof(i,j,nkf))/(strf_x(i)*strf_y(j));
               r3 = Uf(c,i,j,nkf+1); // save old value for relaxation
// update ghost point value Uf(c,i,j,nkf+1)
               Uf(c,i,j,nkf+1) = b1/a11;
               Uf(c,i,j,nkf+1) = relax*Uf(c,i,j,nkf+1)+(1-relax)*r3;
               //		  if( i == 4 && j == 7 && c == 1)
               //		     cout << "in loop " << -a11*Uf(c,i,j,nkf+1) + b1  << endl;
// change in ghost point value
               r3 = r3 - Uf(c,i,j,nkf+1);
               //               rmax[c-1+3] = rmax[c-1+3] > fabs(r3) ? rmax[c-1+3] : fabs(r3);
               if( c== 1 )
                  rmax1 = rmax1 > fabs(r3) ? rmax1 : fabs(r3);
               else
                  rmax2 = rmax2 > fabs(r3) ? rmax2 : fabs(r3);
            } // end for c=1,2

// work on componet 3 of the ghost point value of Uf
            if( (j % 2 == 0) && (i % 2 == 1) ) // j even, i odd
            {
               ic = (i+1)/2;
               jc = j/2;
// All Unextc terms
               b1 = i16*(-Unextc(3,ic,jc-1,1)+9*(Unextc(3,ic,jc,1)+Unextc(3,ic,jc+1,1))-Unextc(3,ic,jc+2,1));
// All Uc terms
               b1 = b1 + nuc*m_ghcof[0]*i16*(   - Uc(3,ic,jc-1,0)*Mlrc(ic,jc-1,1) +
                                                9*Uc(3,ic,jc  ,0)*Mlrc(ic,jc  ,1) +
                                                9*Uc(3,ic,jc+1,0)*Mlrc(ic,jc+1,1)
                                                -Uc(3,ic,jc+2,0)*Mlrc(ic,jc+2,1) );
            }
            if( (j % 2 == 1) && (i % 2 == 0) ) // j odd, i even
            {
               ic = i/2;
               jc = (j+1)/2;
// All Unextc terms
               b1 = i16*(-Unextc(3,ic-1,jc,1)+9*(Unextc(3,ic,jc,1)+Unextc(3,ic+1,jc,1))-Unextc(3,ic+2,jc,1));
// All Uc terms
               b1 = b1 + nuc*m_ghcof[0]*i16*(   -Uc(3,ic-1,jc,0)*Mlrc(ic-1,jc,1)+
                                                9*Uc(3,ic,  jc,0)*Mlrc(ic,  jc,1)+
                                                9*Uc(3,ic+1,jc,0)*Mlrc(ic+1,jc,1)
                                                -Uc(3,ic+2,jc,0)*Mlrc(ic+2,jc,1));
            }
            if( (j % 2 == 0) && (i % 2 == 0) ) // j even, i even
            {
               ic = i/2;
               jc = j/2;
// All Unextc terms
               b1 = i256*
                  ( Unextc(3,ic-1,jc-1,1)-9*(Unextc(3,ic,jc-1,1)+Unextc(3,ic+1,jc-1,1))+Unextc(3,ic+2,jc-1,1)
                    + 9*(-Unextc(3,ic-1,jc,  1)+9*(Unextc(3,ic,jc,  1)+Unextc(3,ic+1,jc,  1))-Unextc(3,ic+2,jc,  1)
                         -Unextc(3,ic-1,jc+1,1)+9*(Unextc(3,ic,jc+1,1)+Unextc(3,ic+1,jc+1,1))-Unextc(3,ic+2,jc+1,1))
                    +Unextc(3,ic-1,jc+2,1)-9*(Unextc(3,ic,jc+2,1)+Unextc(3,ic+1,jc+2,1))+Unextc(3,ic+2,jc+2,1) );

// All Uc terms
               b1 = b1 + nuc*m_ghcof[0]*i256*(
                  Uc(3,ic-1,jc-1,0)*Mlrc(ic-1,jc-1,1)
                  -9*(Uc(3,ic,  jc-1,0)*Mlrc(ic,  jc-1,1)+
                      Uc(3,ic+1,jc-1,0)*Mlrc(ic+1,jc-1,1))+
                  Uc(3,ic+2,jc-1,0)*Mlrc(ic+2,jc-1,1)
                  + 9*(
                     -Uc(3,ic-1,jc,0)*Mlrc(ic-1,jc,1)+
                     9*( Uc(3,ic,  jc,0)*Mlrc(ic,  jc,1)+
                         Uc(3,ic+1,jc,0)*Mlrc(ic+1,jc,1))
                     -Uc(3,ic+2,jc,0)*Mlrc(ic+2,jc,1)
                     -Uc(3,ic-1,jc+1,0)*Mlrc(ic-1,jc+1,1)+
                     9*( Uc(3,ic,  jc+1,0)*Mlrc(ic,  jc+1,1)+
                         Uc(3,ic+1,jc+1,0)*Mlrc(ic+1,jc+1,1))
                     -Uc(3,ic+2,jc+1,0)*Mlrc(ic+2,jc+1,1)  )
                  + Uc(3,ic-1,jc+2,0)*Mlrc(ic-1,jc+2,1)
                  -9*(Uc(3,ic,  jc+2,0)*Mlrc(ic,  jc+2,1) +
                      Uc(3,ic+1,jc+2,0)*Mlrc(ic+1,jc+2,1)) +
                  Uc(3,ic+2,jc+2,0)*Mlrc(ic+2,jc+2,1)   );
            } // end  j even, i even
// right hand side is mismatch in displacement
            b1 = b1 - Unextf(3,i,j,nkf);
            a11 = nuf*m_ghcof[0]*(2*Muf(i,j,nkf)+Lambdaf(i,j,nkf))/(Rhof(i,j,nkf)); // no str
//               a11 = nuf*m_ghcof[0]*(2*Muf(i,j,nkf)+Lambdaf(i,j,nkf))/(Rhof(i,j,nkf))/(strf_x(i)*strf_y(j)); // with str

            r3 = Uf(3,i,j,nkf+1); // save previous value for relaxation below
// solve for the ghost point value Uf(3,i,j,nkf+1)
            Uf(3,i,j,nkf+1) = b1/a11;
            Uf(3,i,j,nkf+1) = relax*Uf(3,i,j,nkf+1)+(1-relax)*r3;
            r3 = r3 - Uf(3,i,j,nkf+1);
            //            rmax[2+3] = rmax[2+3] > fabs(r3) ? rmax[2+3] : fabs(r3);
            rmax3 = rmax3 > fabs(r3) ? rmax3 : fabs(r3);

         } // end if not ( i%2=1 &&  j%2=1), i.e, not both i and j are odd

         // (i,j) both odd is handled by the first iteration

      } // end for all fine grid points on the interface

   rmax[3]=rmax1;
   rmax[4]=rmax2;
   rmax[5]=rmax3;
   communicate_array_2d( Uf, gf, nkf+1 );
   communicate_array_2d( Uc, gc, 0 );
   float_sw4 jacerrtmp = 0;
   for (int q=0; q<6; q++)
      jacerrtmp += rmax[q];

   fclose(fpc);
   fclose(fpf);
   fclose(fe);

#undef strc_x
#undef strc_y
#undef strf_x
#undef strf_y
}

