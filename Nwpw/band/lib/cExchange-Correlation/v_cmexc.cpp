
#include "Cneb.hpp"
#include "vs98.hpp"
#include "tpss03.hpp"
#include "scan.hpp"
#include "pkzb.hpp"
#include "m06l.hpp"
#include "m06.hpp"
#include "m06_2x.hpp"
#include "r2scan.hpp"
#include "pbe96.hpp"
#include "cvdw_DF.hpp"
#include "iofmt.hpp"
#include "units.hpp"

namespace pwdft {

#define dncut 1.0e-30

/********************************
 *                              *
 *            v_cmexc           *
 *                              *
 ********************************/
// rho,agr,fn,fdn - real
// grx,gry,grz - complex
void v_cmexc(const int gga, Cneb *mycneb,  cvdw_DF *vdw, const double *dn, double *tau,
             const double x_parameter, const double c_parameter, 
             double *xcp, double *xce, double *rho, 
             double *grx, double *gry, double *grz, double *agr, 
             double *fn, double *fdn, double *dfdtau) 
{
   double *rhog = fn; // complex
   double *Gx = mycneb->Gpackxyz(0, 0);
   double *Gy = mycneb->Gpackxyz(0, 1);
   double *Gz = mycneb->Gpackxyz(0, 2);
   double scal1 = 1.0 / ((double)((mycneb->nx) * (mycneb->ny) * (mycneb->nz)));

   bool has_vdw = false;
   if (vdw != nullptr)
      has_vdw = vdw->exist();
 
   /**********************************
    ***** restricted calculation *****
    **********************************/
   if (mycneb->ispin == 1) 
   {
      // mycneb->r_nzero(2,agr);
      mycneb->r_zero(agr);
     
      /* calculate rho tmp1=rho(g) */
      mycneb->rr_copy(dn,rho);
      mycneb->rr_Sum(dn,rho);
      mycneb->rc_SMul(scal1,rho,rhog);
      mycneb->rc_fft3d(rhog);
      mycneb->c_pack(0,rhog);

     
      /* calculate gr = grad n - all complex*/
      mycneb->tcc_pack_iMul(0, Gx, rhog, grx);
      mycneb->tcc_pack_iMul(0, Gy, rhog, gry);
      mycneb->tcc_pack_iMul(0, Gz, rhog, grz);
      mycneb->c_unpack(0, grx);
      mycneb->c_unpack(0, gry);
      mycneb->c_unpack(0, grz);
      mycneb->cr_fft3d(grx);
      mycneb->cr_fft3d(gry);
      mycneb->cr_fft3d(grz);

     
      /* calculate agr = |grad n| -- agr needs to be real */
      mycneb->cr_sqr(grx, agr);
      mycneb->cr_addsqr(gry, agr);
      mycneb->cr_addsqr(grz, agr);
      mycneb->r_sqrt(agr);

     
      switch (gga) {
      case 300:
        gen_VS98_restricted(mycneb->nfft3d, rho, agr, tau, 
                            x_parameter, c_parameter, 
                            xce, fn, fdn, dfdtau);
        break;
      case 301:
        gen_TPSS03_restricted(mycneb->nfft3d, rho, agr, tau, 
                              x_parameter, c_parameter,
                              xce, fn, fdn, dfdtau);
        break;
      case 302:
        gen_SCAN_restricted(mycneb->nfft3d, rho, agr, tau, 
                            x_parameter, c_parameter, 
                            xce, fn, fdn, dfdtau);
        break;
      case 303:
        gen_PKZB_restricted(mycneb->nfft3d, rho, agr, tau, 
                            x_parameter, c_parameter, 
                            xce, fn, fdn, dfdtau);
        break;
      case 304:
        gen_M06L_restricted(mycneb->nfft3d, rho, agr, tau, 
                            x_parameter, c_parameter,
                            xce, fn, fdn, dfdtau);
        break;
      case 305:
        gen_M06_restricted(mycneb->nfft3d, rho, agr, tau, 
                           0.73, c_parameter, 
                           xce, fn, fdn, dfdtau);
        break;
      case 306:
        gen_M06_2x_restricted(mycneb->nfft3d, rho, agr, tau, 
                              0.48, c_parameter,
                              xce, fn, fdn, dfdtau);
        break;
      case 307:
        gen_r2SCAN_restricted(mycneb->nfft3d, rho, agr, tau, 
                              x_parameter, c_parameter,
                              xce, fn, fdn, dfdtau);
        break;
     
      default:
        gen_PBE96_BW_restricted(mycneb->nfft3d, rho, agr, 
                                x_parameter, c_parameter, 
                                xce, fn, fdn);
      }

      // add vdw here
      if (has_vdw)
      {
         vdw->evaluate(mycneb->ispin,dn,agr,xce,fn,fdn);
      }


     
      /* calculate df/d|grad n| *(grad n)/|grad n| */
      mycneb->rc_Divide(agr, grx);
      mycneb->rc_Divide(agr, gry);
      mycneb->rc_Divide(agr, grz);

      mycneb->rc_Mul(fdn, grx);
      mycneb->rc_Mul(fdn, gry);
      mycneb->rc_Mul(fdn, grz);
     
      mycneb->c_SMul(scal1, grx);
      mycneb->c_SMul(scal1, gry);
      mycneb->c_SMul(scal1, grz);
     
      mycneb->rc_fft3d(grx);
      mycneb->rc_fft3d(gry);
      mycneb->rc_fft3d(grz);
     
      mycneb->c_pack(0, grx);
      mycneb->c_pack(0, gry);
      mycneb->c_pack(0, grz);
     
      mycneb->rc_pack_iMul(0, Gx, grx);
      mycneb->rc_pack_iMul(0, Gy, gry);
      mycneb->rc_pack_iMul(0, Gz, grz);
     
      mycneb->cccc_pack_Sum(0, grx, gry, grz, fdn);
      mycneb->c_unpack(0, fdn);
      mycneb->cr_fft3d(fdn);

      mycneb->rcr_Minus(fn, fdn, xcp);
   }
 
   /************************************
    ***** unrestricted calculation *****
    ************************************/
   else 
   {
      mycneb->r_nzero(3, agr);
     
      double *rhoup = rho;
      double *rhodn = rho + mycneb->nfft3d;
      double *grupx = grx;
      double *grupy = gry;
      double *grupz = grz;
      double *grdnx = grx + mycneb->n2ft3d;
      double *grdny = gry + mycneb->n2ft3d;
      double *grdnz = grz + mycneb->n2ft3d;
      double *grallx = grx + 2 * mycneb->n2ft3d;
      double *grally = gry + 2 * mycneb->n2ft3d;
      double *grallz = grz + 2 * mycneb->n2ft3d;
      double *agrup = agr;
      double *agrdn = agr + mycneb->nfft3d;
      double *agrall = agr + 2 * mycneb->nfft3d;
     
      // double *dnup = dn;
      // double *dndn = dn + mycneb->n2ft3d;
     
      double *xcpup = xcp;
      double *xcpdn = xcp + mycneb->nfft3d;
     
      double *fnup = fn;
      double *fndn = fn + mycneb->nfft3d;
      ;
     
      double *fdnup = fdn;
      double *fdndn = fdn + mycneb->nfft3d;
      ;
      double *fdnall = fdn + 2 * mycneb->nfft3d;
      ;
     
      /* calculate rhoup  */
      mycneb->rr_copy(dn, rhoup);
      mycneb->rc_SMul(scal1, rhoup, rhog);
      mycneb->rc_fft3d(rhog);
      mycneb->c_pack(0, rhog);
     
      /* calculate   grup= grad nup */
      mycneb->tcc_pack_iMul(0, Gx, rhog, grupx);
      mycneb->tcc_pack_iMul(0, Gy, rhog, grupy);
      mycneb->tcc_pack_iMul(0, Gz, rhog, grupz);
      mycneb->c_unpack(0, grupx);
      mycneb->c_unpack(0, grupy);
      mycneb->c_unpack(0, grupz);
      mycneb->cr_fft3d(grupx);
      mycneb->cr_fft3d(grupy);
      mycneb->cr_fft3d(grupz);
     
      /* calculate agrup = |grad nup| */
      mycneb->cr_sqr(grupx, agrup);
      mycneb->cr_addsqr(grupy, agrup);
      mycneb->cr_addsqr(grupz, agrup);
      mycneb->r_sqrt(agrup);
     
      /* calculate rhodn  */
      mycneb->rr_copy(dn + mycneb->nfft3d, rhodn);
      mycneb->rc_SMul(scal1, rhodn, rhog);
      mycneb->rc_fft3d(rhog);
      mycneb->c_pack(0, rhog);
     
      /* calculate   grdn= grad ndn */
      mycneb->tcc_pack_iMul(0, Gx, rhog, grdnx);
      mycneb->tcc_pack_iMul(0, Gy, rhog, grdny);
      mycneb->tcc_pack_iMul(0, Gz, rhog, grdnz);
      mycneb->c_unpack(0, grdnx);
      mycneb->c_unpack(0, grdny);
      mycneb->c_unpack(0, grdnz);
      mycneb->cr_fft3d(grdnx);
      mycneb->cr_fft3d(grdny);
      mycneb->cr_fft3d(grdnz);
     
      /* calculate agrdn = |grad ndn| */
      mycneb->cr_sqr(grdnx, agrdn);
      mycneb->cr_addsqr(grdny, agrdn);
      mycneb->cr_addsqr(grdnz, agrdn);
      mycneb->r_sqrt(agrdn);
     
      /* calculate agrall = |grad nup +grad ndn| */
      mycneb->ccc_Sum(grupx, grdnx, grallx);
      mycneb->ccc_Sum(grupy, grdny, grally);
      mycneb->ccc_Sum(grupz, grdnz, grallz);
      mycneb->cr_sqr(grallx, agrall);
      mycneb->cr_addsqr(grally, agrall);
      mycneb->cr_addsqr(grallz, agrall);
      mycneb->r_sqrt(agrall);
     
      switch (gga) {
         case 300:
           gen_VS98_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                 x_parameter, c_parameter,
                                 xce, fn, fdn, dfdtau);
           break;
         case 301:
           gen_TPSS03_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                   x_parameter, c_parameter,
                                   xce, fn, fdn, dfdtau);
           break;
         case 302:
           gen_SCAN_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                 x_parameter, c_parameter,
                                 xce, fn, fdn, dfdtau);
           break;
         case 303:
           gen_PKZB_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                  x_parameter, c_parameter,
                                  xce, fn, fdn, dfdtau);
           break;
         case 304:
           gen_M06L_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                 x_parameter, c_parameter,
                                 xce, fn, fdn, dfdtau);
           break;
         case 305:
           gen_M06_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                0.73, c_parameter,
                                xce, fn, fdn, dfdtau);
           break;
         case 306:
           gen_M06_2x_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                   0.46, c_parameter,
                                   xce, fn, fdn, dfdtau);
           break;
         case 307:
           gen_r2SCAN_unrestricted(mycneb->nfft3d, rho, agr, tau,
                                   x_parameter, c_parameter,
                                   xce, fn, fdn, dfdtau);
           break;
 
         default:
           gen_PBE96_BW_unrestricted(mycneb->nfft3d, rho, agr,
                                     x_parameter, c_parameter,
                                     xce, fn, fdn);
      }

      // add vdw here
      if (has_vdw)
      {
         vdw->evaluate(mycneb->ispin,dn,agr,xce,fn,fdn);
      }

     
      /**** calculate df/d|grad nup|* (grad nup)/|grad nup|  ****
       **** calculate df/d|grad ndn|* (grad ndn)/|grad ndn|  ****
       **** calculate df/d|grad n|  * (grad n)/|grad n|  ****/
      mycneb->rc_Divide(agrup, grupx);
      mycneb->rc_Divide(agrup, grupy);
      mycneb->rc_Divide(agrup, grupz);
      mycneb->rc_Divide(agrdn, grdnx);
      mycneb->rc_Divide(agrdn, grdny);
      mycneb->rc_Divide(agrdn, grdnz);
      mycneb->rc_Divide(agrall, grallx);
      mycneb->rc_Divide(agrall, grally);
      mycneb->rc_Divide(agrall, grallz);
     
      mycneb->rc_Mul(fdnup, grupx);
      mycneb->rc_Mul(fdnup, grupy);
      mycneb->rc_Mul(fdnup, grupz);
      mycneb->rc_Mul(fdndn, grdnx);
      mycneb->rc_Mul(fdndn, grdny);
      mycneb->rc_Mul(fdndn, grdnz);
      mycneb->rc_Mul(fdnall, grallx);
      mycneb->rc_Mul(fdnall, grally);
      mycneb->rc_Mul(fdnall, grallz);
     
      /**** calculate (df/d|grad nup|* (grad nup)/|grad nup|)  ****
       ****         + (df/d|grad n|  * (grad n)/|grad n|)      ****
       **** calculate (df/d|grad ndn|* (grad ndn)/|grad ndn|)  ****
       ****         + (df/d|grad n|  * (grad n)/|grad n|)      ****/
      mycneb->cc_Sum(grallx, grupx);
      mycneb->cc_Sum(grally, grupy);
      mycneb->cc_Sum(grallz, grupz);
      mycneb->cc_Sum(grallx, grdnx);
      mycneb->cc_Sum(grally, grdny);
      mycneb->cc_Sum(grallz, grdnz);
     
      mycneb->c_SMul(scal1, grupx);
      mycneb->c_SMul(scal1, grupy);
      mycneb->c_SMul(scal1, grupz);
      mycneb->c_SMul(scal1, grdnx);
      mycneb->c_SMul(scal1, grdny);
      mycneb->c_SMul(scal1, grdnz);
     
      /* put sums by G-space */
      mycneb->rc_fft3d(grupx);
      mycneb->rc_fft3d(grupy);
      mycneb->rc_fft3d(grupz);
      mycneb->rc_fft3d(grdnx);
      mycneb->rc_fft3d(grdny);
      mycneb->rc_fft3d(grdnz);
     
      mycneb->c_pack(0, grupx);
      mycneb->c_pack(0, grupy);
      mycneb->c_pack(0, grupz);
      mycneb->c_pack(0, grdnx);
      mycneb->c_pack(0, grdny);
      mycneb->c_pack(0, grdnz);
     
      /* multiply sums by G vector */
      mycneb->rc_pack_iMul(0, Gx, grupx);
      mycneb->rc_pack_iMul(0, Gy, grupy);
      mycneb->rc_pack_iMul(0, Gz, grupz);
      mycneb->rc_pack_iMul(0, Gx, grdnx);
      mycneb->rc_pack_iMul(0, Gy, grdny);
      mycneb->rc_pack_iMul(0, Gz, grdnz);
     
      /* addup dot products */
      mycneb->cccc_pack_Sum(0, grupx, grupy, grupz, fdnup);
      mycneb->cccc_pack_Sum(0, grdnx, grdny, grdnz, fdndn);
     
      /* put back in r-space and subtract from df/dnup,df/dndn */
      mycneb->c_unpack(0, fdnup);
      mycneb->c_unpack(0, fdndn);
      mycneb->cr_fft3d(fdnup);
      mycneb->cr_fft3d(fdndn);
      mycneb->rcr_Minus(fnup, fdnup, xcpup);
      mycneb->rcr_Minus(fndn, fdndn, xcpdn);
   }
}


/*******************************************
 *                                         *
 *        v_cmexc_tau_euv                  *
 *                                         *
 *******************************************/
/**
 * @brief Contract the meta-GGA kinetic-energy-stress field with dfdtau.
 *
 * Computes the τ contribution to the XC stress tensor:
 *
 *   σ_uv^τ = ∫ dfdtau(r) · tau_uv(r) dr
 *
 * where:
 *   - dfdtau(r) = ∂(n·ε_xc)/∂τ(r)   (from gen_SCAN_* via v_cmexc)
 *   - tau_uv(r)  = Σ_i Re[(∇_u ψ_i)*(∇_v ψ_i)]   (from gga_gen_tau_uv)
 *
 * tau_uv stores 6 symmetric components per spin: 0:xx 1:yy 2:zz 3:xy 4:xz 5:yz
 *
 * @param[in]  ispin   Number of spin channels.
 * @param[in]  mycneb  Cneb grid/parallel object.
 * @param[in]  dfdtau  Per-spin ∂f/∂τ field (size ispin*nfft3d).
 * @param[in]  tau_uv  Per-spin τ_uv field (size ispin*6*nfft3d).
 * @param[out] tstress 9-component stress contribution (overwritten, not accumulated).
 */
void v_cmexc_tau_euv(const int ispin, Cneb *mycneb,
                     const double *dfdtau, const double *tau_uv,
                     double *tstress)
{
   const int    nfft3d = mycneb->nfft3d;
   const double dv     = mycneb->lattice->omega() / nfft3d;

   for (int i = 0; i < 9; ++i) tstress[i] = 0.0;

   std::vector<double> prod(nfft3d);

   for (int ms = 0; ms < ispin; ++ms)
   {
      const double *df  = dfdtau + ms * nfft3d;
      const double *tuv = tau_uv + ms * 6 * nfft3d;

      double s[6] = {0.0};
      for (int c = 0; c < 6; ++c)
      {
         const double *tc = tuv + c * nfft3d;
         mycneb->rrr_Mul(df, tc, prod.data());
         s[c] = dv * mycneb->r_dsum(prod.data());
      }

      const double sign = +1.0;   // verify against v_cwexc_euv via FD

      tstress[0] += sign * s[0];  // xx
      tstress[4] += sign * s[1];  // yy
      tstress[8] += sign * s[2];  // zz
      tstress[1] += sign * s[3];  // xy
      tstress[3] += sign * s[3];  // yx
      tstress[2] += sign * s[4];  // xz
      tstress[6] += sign * s[4];  // zx
      tstress[5] += sign * s[5];  // yz
      tstress[7] += sign * s[5];  // zy
   }
}


 /*******************************************
 *                                         *
 *            v_cmexc_euv                  *
 *                                         *
 *******************************************/
/**
 * @brief Meta-GGA XC stress tensor: density-mediated + τ-mediated contributions.
 *
 * Mirrors @c v_cwexc_euv (density gradient / W-matrix stress) but takes the
 * kinetic-energy density @p tau and its strain-derivative tensor @p tau_uv as
 * additional inputs, dispatches to the meta-GGA functionals (SCAN, TPSS, …),
 * and folds in the τ-mediated chain-rule term:
 *
 *   σ_uv = (W·hm)_uv  +  ∫ (∂f/∂τ)(r) · τ_uv(r) dr
 *
 * Both contributions are required for the complete meta-GGA stress.
 *
 * @param[in]  gga          Functional ID (>=300 for meta-GGA).
 * @param[in]  mycneb       Grid/parallel object.
 * @param[in]  vdw          Optional dispersion (vdw_DF) object.
 * @param[in]  dn           Real-space density (ispin*nfft3d).
 * @param[in]  tau          Per-spin kinetic-energy density (ispin*nfft3d).
 * @param[in]  tau_uv       Per-spin τ_uv field (ispin*6*nfft3d).
 *                          Layout: tau_uv[ms*6*nfft3d + c*nfft3d + i],
 *                          c = 0:xx 1:yy 2:zz 3:xy 4:xz 5:yz.
 * @param[in]  x_parameter  Exchange scaling.
 * @param[in]  c_parameter  Correlation scaling.
 * @param[out] stress       9-component stress contribution (3×3 row-major).
 */
void v_cmexc_euv(const int gga, Cneb *mycneb, cvdw_DF *vdw,
                 const double *dn, double *tau, const double *tau_uv,
                 const double x_parameter, const double c_parameter,
                 double *stress)
{
   constexpr double pi   = units::PI;
   constexpr double scal = 1.0/(2.0*pi);

   const size_t n2ft3d  = mycneb->n2ft3d;
   const size_t nfft3d  = mycneb->nfft3d;
   const double scal1   = 1.0 / ((double)(mycneb->nx * mycneb->ny * mycneb->nz));
   const double omega   = mycneb->lattice->omega();
   const double dv      = omega / (double)nfft3d;

   double hm[9];
   for (size_t i = 0; i < 3; ++i)
   for (size_t j = 0; j < 3; ++j)
      hm[i + 3*j] = scal * mycneb->lattice->unitg(i,j);

   const double *Gx = mycneb->Gpackxyz(0,0);
   const double *Gy = mycneb->Gpackxyz(0,1);
   const double *Gz = mycneb->Gpackxyz(0,2);

   bool has_vdw = false;
   if (vdw != nullptr)
      has_vdw = vdw->exist();

   std::array<double, 9> W = {0.0};
   double s_tau[6] = {0.0};

   /**********************************
    ***** restricted calculation *****
    **********************************/
   if (mycneb->ispin == 1)
   {
      std::vector<double> rho_vec(n2ft3d);
      std::vector<double> grx_vec(n2ft3d);
      std::vector<double> gry_vec(n2ft3d);
      std::vector<double> grz_vec(n2ft3d);
      std::vector<double> agr_vec(n2ft3d);
      std::vector<double> fn_vec(n2ft3d);
      std::vector<double> fdn_vec(n2ft3d);
      std::vector<double> rhog_vec(n2ft3d);
      std::vector<double> xce_vec(n2ft3d);
      std::vector<double> dfdtau_vec(nfft3d);

      double *rho    = rho_vec.data();
      double *grx    = grx_vec.data();
      double *gry    = gry_vec.data();
      double *grz    = grz_vec.data();
      double *agr    = agr_vec.data();
      double *fn     = fn_vec.data();
      double *fdn    = fdn_vec.data();
      double *rhog   = rhog_vec.data();
      double *xce    = xce_vec.data();
      double *dfdtau = dfdtau_vec.data();

      mycneb->r_zero(agr);

      // total density (rho = 2×dn for restricted closed-shell)
      mycneb->rr_copy(dn, rho);
      mycneb->rr_Sum(dn, rho);
      mycneb->rc_SMul(scal1, rho, rhog);
      mycneb->rc_fft3d(rhog);
      mycneb->c_pack(0, rhog);

      // ∇n
      mycneb->tcc_pack_iMul(0, Gx, rhog, grx);
      mycneb->tcc_pack_iMul(0, Gy, rhog, gry);
      mycneb->tcc_pack_iMul(0, Gz, rhog, grz);
      mycneb->c_unpack(0, grx);
      mycneb->c_unpack(0, gry);
      mycneb->c_unpack(0, grz);
      mycneb->cr_fft3d(grx);
      mycneb->cr_fft3d(gry);
      mycneb->cr_fft3d(grz);

      // |∇n|
      mycneb->cr_sqr(grx, agr);
      mycneb->cr_addsqr(gry, agr);
      mycneb->cr_addsqr(grz, agr);
      mycneb->r_sqrt(agr);

      // meta-GGA dispatch (tau passed per-spin, matches gen_SCAN_* convention)
      switch (gga) {
      case 300: gen_VS98_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 301: gen_TPSS03_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 302: gen_SCAN_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 303: gen_PKZB_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 304: gen_M06L_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 305: gen_M06_restricted(nfft3d, rho, agr, tau, 0.73, c_parameter, xce, fn, fdn, dfdtau); break;
      case 306: gen_M06_2x_restricted(nfft3d, rho, agr, tau, 0.48, c_parameter, xce, fn, fdn, dfdtau); break;
      case 307: gen_r2SCAN_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      default:  gen_SCAN_restricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau);
      }

      if (has_vdw) vdw->evaluate(mycneb->ispin, dn, agr, xce, fn, fdn);

      // gradient-normalized fdn field for W computation
      mycneb->rc_Divide(agr, grx);
      mycneb->rc_Divide(agr, gry);
      mycneb->rc_Divide(agr, grz);
      mycneb->rc_Mul(fdn, grx);
      mycneb->rc_Mul(fdn, gry);
      mycneb->rc_Mul(fdn, grz);
      mycneb->c_SMul(scal1, grx);
      mycneb->c_SMul(scal1, gry);
      mycneb->c_SMul(scal1, grz);
      mycneb->rc_fft3d(grx);
      mycneb->rc_fft3d(gry);
      mycneb->rc_fft3d(grz);
      mycneb->c_pack(0, grx);
      mycneb->c_pack(0, gry);
      mycneb->c_pack(0, grz);

      // W matrix (mirror v_cwexc_euv)
      for (size_t u=0; u<3; ++u)
      {
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grx, agr);
         W[u]   = mycneb->cc_pack_dot(0, rhog, agr) * omega;

         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), gry, agr);
         W[u+3] = mycneb->cc_pack_dot(0, rhog, agr) * omega;

         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grz, agr);
         W[u+6] = mycneb->cc_pack_dot(0, rhog, agr) * omega;
      }

      // τ contribution: ×2 for restricted (τ_total = 2·τ_up)
      for (int c=0; c<6; ++c)
      {
         const double *tuvc = tau_uv + c * nfft3d;
         double acc = 0.0;
         for (size_t i=0; i<nfft3d; ++i)
            acc += dfdtau[i] * tuvc[i];
         s_tau[c] = 2.0*dv*acc;
         //s_tau[c] = dv * acc;
      }
   }

   /************************************
    ***** unrestricted calculation *****
    ************************************/
   else
   {
      // temp buffers mirror v_cwexc_euv unrestricted
      std::vector<double> rho_vec(2*n2ft3d);
      std::vector<double> grxup_vec(n2ft3d), gryup_vec(n2ft3d), grzup_vec(n2ft3d);
      std::vector<double> grxdn_vec(n2ft3d), grydn_vec(n2ft3d), grzdn_vec(n2ft3d);
      std::vector<double> grxall_vec(n2ft3d), gryall_vec(n2ft3d), grzall_vec(n2ft3d);
      std::vector<double> xagr_vec(3*n2ft3d);
      std::vector<double> xfn_vec(2*n2ft3d);
      std::vector<double> xfdn_vec(3*n2ft3d);
      std::vector<double> xce_vec(n2ft3d);
      std::vector<double> rhog_vec(2*n2ft3d);
      std::vector<double> dfdtau_vec(2*nfft3d);

      double *rho    = rho_vec.data();
      double *rhoup  = rho;
      double *rhodn  = rho + n2ft3d;
      double *grupx  = grxup_vec.data(),  *grupy  = gryup_vec.data(),  *grupz  = grzup_vec.data();
      double *grdnx  = grxdn_vec.data(),  *grdny  = grydn_vec.data(),  *grdnz  = grzdn_vec.data();
      double *grallx = grxall_vec.data(), *grally = gryall_vec.data(), *grallz = grzall_vec.data();

      double *agr    = xagr_vec.data();
      double *agrup  = agr;
      double *agrdn  = agr + n2ft3d;
      double *agrall = agr + 2*n2ft3d;

      double *fn     = xfn_vec.data();
      double *fnup   = fn,          *fndn   = fn + n2ft3d;
      double *fdn    = xfdn_vec.data();
      double *fdnup  = fdn,         *fdndn  = fdn + n2ft3d, *fdnall = fdn + 2*n2ft3d;

      double *xce    = xce_vec.data();
      double *rhoupg = rhog_vec.data();
      double *rhodng = rhoupg + n2ft3d;
      double *dfdtau = dfdtau_vec.data();

      // ---- up density + gradient ----
      mycneb->rr_copy(dn, rhoup);
      mycneb->rc_SMul(scal1, rhoup, rhoupg);
      mycneb->rc_fft3d(rhoupg);
      mycneb->c_pack(0, rhoupg);

      mycneb->tcc_pack_iMul(0, Gx, rhoupg, grupx);
      mycneb->tcc_pack_iMul(0, Gy, rhoupg, grupy);
      mycneb->tcc_pack_iMul(0, Gz, rhoupg, grupz);
      mycneb->c_unpack(0, grupx); mycneb->c_unpack(0, grupy); mycneb->c_unpack(0, grupz);
      mycneb->cr_fft3d(grupx); mycneb->cr_fft3d(grupy); mycneb->cr_fft3d(grupz);
      mycneb->cr_sqr(grupx, agrup);
      mycneb->cr_addsqr(grupy, agrup);
      mycneb->cr_addsqr(grupz, agrup);
      mycneb->r_sqrt(agrup);

      // ---- dn density + gradient ----
      mycneb->rr_copy(dn + n2ft3d, rhodn);
      mycneb->rc_SMul(scal1, rhodn, rhodng);
      mycneb->rc_fft3d(rhodng);
      mycneb->c_pack(0, rhodng);

      mycneb->tcc_pack_iMul(0, Gx, rhodng, grdnx);
      mycneb->tcc_pack_iMul(0, Gy, rhodng, grdny);
      mycneb->tcc_pack_iMul(0, Gz, rhodng, grdnz);
      mycneb->c_unpack(0, grdnx); mycneb->c_unpack(0, grdny); mycneb->c_unpack(0, grdnz);
      mycneb->cr_fft3d(grdnx); mycneb->cr_fft3d(grdny); mycneb->cr_fft3d(grdnz);
      mycneb->cr_sqr(grdnx, agrdn);
      mycneb->cr_addsqr(grdny, agrdn);
      mycneb->cr_addsqr(grdnz, agrdn);
      mycneb->r_sqrt(agrdn);

      // ---- all density gradient ----
      mycneb->rrr_Sum(grupx, grdnx, grallx);  // note: complex interleaved
      mycneb->rrr_Sum(grupy, grdny, grally);
      mycneb->rrr_Sum(grupz, grdnz, grallz);
      mycneb->rr_sqr(grallx, agrall);
      mycneb->rr_addsqr(grally, agrall);
      mycneb->rr_addsqr(grallz, agrall);
      mycneb->r_sqrt(agrall);

      // meta-GGA dispatch (unrestricted)
      switch (gga) {
      case 300: gen_VS98_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 301: gen_TPSS03_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 302: gen_SCAN_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 303: gen_PKZB_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 304: gen_M06L_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      case 305: gen_M06_unrestricted(nfft3d, rho, agr, tau, 0.73, c_parameter, xce, fn, fdn, dfdtau); break;
      case 306: gen_M06_2x_unrestricted(nfft3d, rho, agr, tau, 0.46, c_parameter, xce, fn, fdn, dfdtau); break;
      case 307: gen_r2SCAN_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau); break;
      default:  gen_SCAN_unrestricted(nfft3d, rho, agr, tau, x_parameter, c_parameter, xce, fn, fdn, dfdtau);
      }

      if (has_vdw) vdw->evaluate(mycneb->ispin, dn, agr, xce, fn, fdn);

      // normalize gradient directions and multiply by fdn
      mycneb->rr_Divide(agrup, grupx); mycneb->rr_Divide(agrup, grupy); mycneb->rr_Divide(agrup, grupz);
      mycneb->rr_Divide(agrdn, grdnx); mycneb->rr_Divide(agrdn, grdny); mycneb->rr_Divide(agrdn, grdnz);
      mycneb->rr_Divide(agrall, grallx); mycneb->rr_Divide(agrall, grally); mycneb->rr_Divide(agrall, grallz);

      mycneb->rr_Mul(fdnup, grupx); mycneb->rr_Mul(fdnup, grupy); mycneb->rr_Mul(fdnup, grupz);
      mycneb->rr_Mul(fdndn, grdnx); mycneb->rr_Mul(fdndn, grdny); mycneb->rr_Mul(fdndn, grdnz);
      mycneb->rr_Mul(fdnall, grallx); mycneb->rr_Mul(fdnall, grally); mycneb->rr_Mul(fdnall, grallz);

      // fold fdnall contribution into up and dn gradients
      mycneb->rr_Sum(grallx, grupx); mycneb->rr_Sum(grally, grupy); mycneb->rr_Sum(grallz, grupz);
      mycneb->rr_Sum(grallx, grdnx); mycneb->rr_Sum(grally, grdny); mycneb->rr_Sum(grallz, grdnz);

      mycneb->c_SMul(scal1, grupx); mycneb->c_SMul(scal1, grupy); mycneb->c_SMul(scal1, grupz);
      mycneb->c_SMul(scal1, grdnx); mycneb->c_SMul(scal1, grdny); mycneb->c_SMul(scal1, grdnz);

      // FFT and pack to G-space
      mycneb->rc_fft3d(grupx); mycneb->rc_fft3d(grupy); mycneb->rc_fft3d(grupz);
      mycneb->rc_fft3d(grdnx); mycneb->rc_fft3d(grdny); mycneb->rc_fft3d(grdnz);
      mycneb->c_pack(0, grupx); mycneb->c_pack(0, grupy); mycneb->c_pack(0, grupz);
      mycneb->c_pack(0, grdnx); mycneb->c_pack(0, grdny); mycneb->c_pack(0, grdnz);

      // W matrix: up loop
      for (size_t u = 0; u < 3; ++u)
      {
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grupx, agrup);
         W[u]   = mycneb->cc_pack_dot(0, rhoupg, agrup) * omega;
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grupy, agrup);
         W[u+3] = mycneb->cc_pack_dot(0, rhoupg, agrup) * omega;
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grupz, agrup);
         W[u+6] = mycneb->cc_pack_dot(0, rhoupg, agrup) * omega;
      }
      // W matrix: dn loop (accumulates)
      for (size_t u = 0; u < 3; ++u)
      {
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grdnx, agrdn);
         W[u]   += mycneb->cc_pack_dot(0, rhodng, agrdn) * omega;
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grdny, agrdn);
         W[u+3] += mycneb->cc_pack_dot(0, rhodng, agrdn) * omega;
         mycneb->tcc_pack_iMul(0, mycneb->Gpackxyz(0,u), grdnz, agrdn);
         W[u+6] += mycneb->cc_pack_dot(0, rhodng, agrdn) * omega;
      }

      // τ contribution: sum over both spins, no ×2
      for (int c = 0; c < 6; ++c)
      {
         const double *tuv_up = tau_uv + c * nfft3d;
         const double *tuv_dn = tau_uv + 6 * nfft3d + c * nfft3d;
         double acc = 0.0;
         for (size_t i = 0; i < nfft3d; ++i)
            acc += dfdtau[i] * tuv_up[i] + dfdtau[nfft3d + i] * tuv_dn[i];
         s_tau[c] = dv * acc;
      }
   }

   /**********************************************
    ***** Final assembly: W·hm + τ contribution *****
    **********************************************/
   for (size_t v = 0; v < 3; ++v)
      for (size_t u = 0; u < 3; ++u)
      {
         stress[u+3*v] = 0.0;
         for (size_t ss=0; ss<3; ++ss)
            stress[u+3*v] += W[u+3*ss] * hm[ss+3*v];
      }
   

   stress[0] += s_tau[0];   // xx
   stress[4] += s_tau[1];   // yy
   stress[8] += s_tau[2];   // zz
   stress[1] += s_tau[3];   // yx
   stress[3] += s_tau[3];   // xy
   stress[2] += s_tau[4];   // zx
   stress[6] += s_tau[4];   // xz
   stress[5] += s_tau[5];   // zy
   stress[7] += s_tau[5];   // yz
}

} // namespace pwdft
