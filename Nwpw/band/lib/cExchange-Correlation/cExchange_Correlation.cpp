/*
 *
 *   gga = -1 off
 *
 *   **** LDAs ****
 *   gga = 0 vosko,
 *   gga = 1-9 (reserved for other lda's)
 *
 *   **** GGAs ****
 *   gga = 10 pbe96, pbe
 *   gga = 11 blyp
 *   gga = 12 revpbe
 *   gga = 13 pbesol
 *   gga = 14 hser remainder   (-0.25*Ex(w,pbe,sr) + Ex(pbe) + Ec(pbe))
 *   gga = 15 b3lypr remainder
 *   gga = 16 BEEF
 *   gga = 17 XBEEF-CPBE
 *   gga = 17-99 (reserved for other gga's)
 *
 *   **** hybrids ****
 *   gga = 100-109 (reserved for lda hybrids)
 *   gga = 110  pbe0
 *   gga = 111  ?????
 *   gga = 112  revpbe0
 *   gga = 113  bnl
 *   gga = 114  hse
 *   gga = 115  b3lyp
 *   gga = 116-199 (reserved for hybrids)
 *   gga = 200 hartree-fock
 *
 *   **** meta ggas and hybrid metagga ****
 *   gga = 300 vs98
 *   gga = 301 tpss03
 *   gga = 302 scan
 *   gga = 303 pkzb
 *   gga = 304 m06-l
 *   gga = 305  m06
 *   gga = 306  m06-2x
 *
 *   **** control dispersion block ****
 *   has_disp = false
 *   is_grimme2 = false
 *   has_vdw  = false
 *   is_vdw2 = false
 *   options_disp = ''
 *  
 *   std::string xc_name,options_disp;
 *   int gga;
 *   bool use_lda, use_gga, use_mgga;
 *
 *   bool has_disp = false;
 *   bool has_vdw  = false;
 *   bool is_grimme2,is_vdw2;
 */

#include "cExchange_Correlation.hpp"
#include "v_exc.hpp"
#include "v_cwexc.hpp"
#include "v_cmexc.hpp"
#include "cvdw_DF.hpp"
#include <algorithm>
#include "parsestring.hpp"

namespace pwdft {

/* Constructors */

/*******************************************
 *                                         *
 *        cXC_Operator::cXC_Operator       *
 *                                         *
 *******************************************/

cXC_Operator::cXC_Operator(Cneb *mygrid, Control2 &control) 
{
    mycneb = mygrid;
    xc_name = control.xc_name();
 
    const std::string name = mystring_lowercase(xc_name);
 
    auto add_disp = [&](const std::string& func_flag) {
       if (!has_disp) return;
       // ensure exactly one -func … prefix
       if (!func_flag.empty()) {
          // always keep a leading space before subsequent flags
          options_disp = "-func " + func_flag + (options_disp.empty() ? "" : " " + options_disp);
       }
    };
 
 
    gga = 0;
 
    // set the grimme and vdw options
    if      (mystring_contains(name, "-grimme2")) {has_disp = true; is_grimme2 = true;  options_disp = "-old -noprint";}
    else if (mystring_contains(name, "-grimme3")) {has_disp = true; is_grimme2 = false; options_disp = "-zero -noprint";}
    else if (mystring_contains(name, "-grimme4")) {has_disp = true; is_grimme2 = false; options_disp = "-bj -num -noprint";}
    else if (mystring_contains(name, "-grimme5")) {has_disp = true; is_grimme2 = false; options_disp = "-zerom -noprint";}
    else if (mystring_contains(name, "-grimme6")) {has_disp = true; is_grimme2 = false; options_disp = "-bjm -num -noprint";}
 
    if      (mystring_contains(name, "-vdw2"))    {has_vdw = true; is_vdw2 = true; }
    else if (mystring_contains(name, "-vdw"))     {has_vdw = true; is_vdw2 = false; }
 
    // set the gga options
 
    // ---- XC family: choose longest/specific first; first match wins ----
    // Hybrids first (specific → general)
    if      (mystring_contains(name, "revpbe0")) {gga = 112; add_disp("revpbe0");}
    else if (mystring_contains(name, "pbe0"))    {gga = 110; add_disp("pbe0");}
    else if (mystring_contains(name, "hse"))     {gga = 114; add_disp("hse06");}
    else if (mystring_contains(name, "bnl"))     {gga = 113; add_disp("hse06");}  // if that’s really what you want
    else if (mystring_contains(name, "b3lypr"))  {gga = 115; add_disp("b3-lyp");} // treat b3lypr as hybrid remainder path
    else if (mystring_contains(name, "blyp0"))   {gga = 111; add_disp("b3-lyp");} // if this alias is desired
 
    // Non-hybrid GGAs (specific → general)
    else if (mystring_contains(name, "revpbe"))     {gga = 12; add_disp("revpbe");}
    else if (mystring_contains(name, "pbesol"))     {gga = 13; add_disp("pbesol");}
    else if (mystring_contains(name, "pbe96"))      {gga = 10; add_disp("pbe");}
    else if (mystring_contains(name, "xbeef-cpbe")) {gga = 17; add_disp("pbesol");} // confirm
    else if (mystring_contains(name, "beef"))       {gga = 16; add_disp("pbesol");} // confirm
    else if (mystring_contains(name, "blyp"))       {gga = 11; add_disp("b-lyp");}
    else if (mystring_contains(name, "pbe"))        {gga = 10; add_disp("pbe");}
 
    // LDA family
    else if (mystring_contains(name, "vosko") || mystring_contains(name, "lda")) {gga = 0;}
 
    // HF exact exchange - dispersion func flag generally not needed/used here
    if (mystring_contains(name, "hartree-fock") || name == "hf" || name.find(" hf ") != std::string::npos) {gga = 200;}
 
    // Meta-GGAs - future options
    if      (mystring_contains(name, "scan"))   gga = 302;
    else if (mystring_contains(name, "tpss03")) gga = 301;
    else if (mystring_contains(name, "vs98"))   gga = 300;
    else if (mystring_contains(name, "pkzb"))   gga = 303;
    else if (mystring_contains(name, "m06-2x")) gga = 306;
    else if (mystring_contains(name, "m06-l"))  gga = 304;
    else if (mystring_contains(name, "m06"))    gga = 305;
 
    // HF exact exchange - dispersion func flag generally not needed/used here
    if (mystring_contains(name, "hartree-fock") || name == "hf" || name.find(" hf ") != std::string::npos) {gga = 200;}
 
    // Meta-GGAs - future options
    if      (mystring_contains(name, "scan"))   gga = 302;
    else if (mystring_contains(name, "tpss03")) gga = 301;
    else if (mystring_contains(name, "vs98"))   gga = 300;
    else if (mystring_contains(name, "pkzb"))   gga = 303;
    else if (mystring_contains(name, "m06-2x")) gga = 306;
    else if (mystring_contains(name, "m06-l"))  gga = 304;
    else if (mystring_contains(name, "m06"))    gga = 305;
 
    use_lda = false;
    use_gga = false;
    use_mgga = false;
    if (gga == 0) 
    {
       use_lda = true;
       xtmp = new double[mycneb->ispin * mycneb->nfft3d];
    }
    if ((gga >= 10) && (gga < 100)) 
    {
       use_gga = true;
       if (mycneb->ispin == 1) 
       {
          rho = new double[mycneb->n2ft3d]; // real
         
          grx = new double[mycneb->n2ft3d]; // complex
          gry = new double[mycneb->n2ft3d]; // complex
          grz = new double[mycneb->n2ft3d]; // complex
         
          agr = new double[mycneb->n2ft3d]; // real|complex
          fn  = new double[mycneb->n2ft3d]; // real|complex
          fdn = new double[mycneb->n2ft3d]; // real|complex
       } 
       else 
       {
          rho = new double[2 * mycneb->n2ft3d]; // real
         
          grx = new double[3 * mycneb->n2ft3d]; // complex
          gry = new double[3 * mycneb->n2ft3d]; // complex
          grz = new double[3 * mycneb->n2ft3d]; // complex
         
          agr = new double[3 * mycneb->n2ft3d]; // real|complex
          fn  = new double[2 * mycneb->n2ft3d]; // real|complex
          fdn = new double[3 * mycneb->n2ft3d]; // real|complex
       }
    }
    if ((gga >= 300))
    {
        use_mgga = true;
        if (mycneb->ispin == 1) 
        {
            rho = new double[mycneb->n2ft3d]; // real?
            
            grx = new double[mycneb->n2ft3d]; // complex
            gry = new double[mycneb->n2ft3d]; // complex
            grz = new double[mycneb->n2ft3d]; // complex
            
            agr = new double[mycneb->n2ft3d]; // real|complex
            fn  = new double[mycneb->n2ft3d]; // real|complex
            fdn = new double[mycneb->n2ft3d]; // real|complex
          
            tau    = new double[mycneb->nfft3d];
            dfdtau = new double[mycneb->nfft3d];
            tau_uv = new double[6 * mycneb->nfft3d];        // xx,yy,zz,xy,xz,yz
        }  
        else
        {
            rho = new double[2 * mycneb->n2ft3d]; // real?
            
            grx = new double[3 * mycneb->n2ft3d]; // complex
            gry = new double[3 * mycneb->n2ft3d]; // complex
            grz = new double[3 * mycneb->n2ft3d]; // complex
            
            agr = new double[3 * mycneb->n2ft3d]; // real|complex
            fn  = new double[2 * mycneb->n2ft3d]; // real|complex
            fdn = new double[3 * mycneb->n2ft3d]; // real|complex
          
            tau    = new double[2 * mycneb->nfft3d];
            dfdtau = new double[2 * mycneb->nfft3d];
            tau_uv = new double[6 * 2 * mycneb->nfft3d];    // 6 comps × 2 spins
        }
    }

 
    if (has_vdw)
    {
       myvdw = new cvdw_DF(mygrid,control,is_vdw2);
    }
 
  
    // std::cout << "xc_name =" << xc_name << std::endl;
}

/*******************************************
 *                                         *
 *        cXC_Operator::v_exc_all           *
 *                                         *
 *******************************************/
void cXC_Operator::v_exc_all(int ispin, double *dn, double *xcp, double *xce) 
{
   if (use_lda) 
   {
      v_exc(ispin, mycneb->nfft3d, dn, xcp, xce, xtmp);

      //std::cout << "dn=" << dn[0] << " " << dn[1] << std::endl;
      //std::cout << "xcp=" << xcp[0] << " " << xcp[1] << std::endl;
      //double sumall = 0.0;
      //for (auto i=0; i<mycneb->nfft3d; ++i)
      // {
      //    std::cout << "i=" << i << " dnall=" << dn[i] << " xcp=" << xcp[i] << std::endl;
      //    sumall += dn[i];
      // }
      // std::cout << "sumall=" << sumall << std::endl;
   } 
   else if (use_gga) 
   {
       v_cwexc(gga, mycneb, myvdw, dn, 1.0, 1.0, xcp, xce, rho, grx, gry, grz, agr, fn, fdn);
   } 
   else if (use_mgga) 
   {
       v_cmexc(gga, mycneb, myvdw, dn, tau, 1.0, 1.0, xcp, xce, rho, grx, gry, grz, agr, fn, fdn, dfdtau);
   }
}


/*******************************************
 *                                         *
 *        XC_Operator::v_exc_euv           *
 *                                         *
 *******************************************/
/**
 * @brief Compute the density-mediated GGA XC stress tensor contribution.
 *
 * Thin dispatcher to @c v_cwexc_euv: evaluates the standard GGA stress
 * contribution arising from the density and density-gradient chain-rule
 * terms of the XC energy:
 *
 * \f[
 *   \sigma^{\text{xc,dens}}_{uv}
 *     \;=\; -\int \delta_{uv}\, n\,\varepsilon_{xc}\, d\mathbf{r}
 *     \;+\; \int \frac{\partial f}{\partial |\nabla n|}
 *       \frac{(\nabla n)_u (\nabla n)_v}{|\nabla n|}\, d\mathbf{r}
 * \f]
 *
 * (the sign and prefactor conventions are inherited from @c v_cwexc_euv
 * and match the surrounding @c rho_1xc_stress driver).
 *
 * **Scope.** This routine handles only the density-mediated part of the
 * chain rule:
 *
 * \f[
 *   \frac{\partial f}{\partial n}\frac{\partial n}{\partial\varepsilon_{uv}}
 *   \;+\;
 *   \frac{\partial f}{\partial |\nabla n|}\frac{\partial |\nabla n|}{\partial\varepsilon_{uv}}.
 * \f]
 *
 * For meta-GGA (SCAN, r²SCAN, TPSS, …) an additional τ-mediated term
 * \f$\partial f/\partial\tau \cdot \partial\tau/\partial\varepsilon_{uv}\f$
 * must be added separately via @c v_exc_tau_euv. Both contributions are
 * required for a complete meta-GGA stress; for pure GGA (PBE, BLYP, …)
 * this routine alone is complete.
 *
 * The routine is called from @c rho_1xc_stress when @c gga_on() is true.
 * For meta-GGA functionals @c gga_on() must also return true so that this
 * density-mediated contribution is included alongside the τ part
 * (i.e. @c use_mgga implies @c gga_on()).
 *
 * @param[in]  ispin   Number of spin channels (1 = restricted,
 *                     2 = unrestricted).
 * @param[in]  dn      Real-space electron density array
 *                     (@c nfft3d for restricted, @c 2*nfft3d for
 *                     unrestricted; spin-major layout).
 * @param[out] tstress 9-component stress tensor contribution
 *                     (3×3 row-major: tstress[u + 3*v]).  The buffer is
 *                     expected to be zero-initialized by the caller;
 *                     this routine adds its contribution into it.
 *
 * @note The density-gradient quantities (@c ∇n, |∇n|, fn, fdn) are
 *       recomputed internally by @c v_cwexc_euv from @p dn.  If a meta-GGA
 *       functional is active, @c gga_gen_tau and @c v_exc_all must have
 *       been called beforehand so that @c tau and @c dfdtau are populated
 *       for the companion @c v_exc_tau_euv call.
 *
 * @see v_cwexc_euv, v_exc_tau_euv, v_exc_tau_euv, rho_1xc_stress,
 *      gga_gen_tau_uv
 */
void cXC_Operator::v_exc_euv(const int ispin, const double *dn, double *tstress)
{
   if (use_mgga)
      v_cmexc_euv(gga, mycneb, myvdw, dn, tau, tau_uv, 1.0, 1.0, tstress);
   else if (use_gga)
      v_cwexc_euv(gga, mycneb, myvdw, dn, 1.0, 1.0, tstress);

      //v_cwexc_euv(gga, mycneb, myvdw, dn, 1.0, 1.0, tstress);
      //v_cmexc_euv(gga, mycneb, myvdw, dn, tau, tau_uv, 1.0, 1.0, tstress);
}



/*******************************************
 *                                         *
 *        XC_Operator::gga_gen_tau         *
 *                                         *
 *******************************************/
/**
 * @brief Generate the meta-GGA kinetic-energy density field τ(r).
 *
 * Computes the real-space kinetic-energy density
 *
 * \f[
 *   \tau(r) \;=\; \frac{1}{2}\sum_{i,\mathbf{k}} w_{\mathbf{k}}\,
 *     \left|\nabla \psi_{i\mathbf{k}}(r)\right|^2
 * \f]
 *
 * by Fourier-transforming the reciprocal-space orbital gradients
 * \f$\nabla\psi_{i\mathbf{k}} = i\mathbf{G}\,\psi_{i\mathbf{k}}\f$
 * to real space and accumulating their squared moduli, weighted by the
 * k-point weight and the volume normalization factor @f$1/\Omega@f$,
 * into the class member @c tau.
 *
 * This is the meta-GGA analog of the density generation step: instead of
 * \f$n = \sum_i |\psi_i|^2\f$, the meta-GGA XC functionals (SCAN, r²SCAN,
 * TPSS, …) require the orbital-gradient contraction @f$\tau@f$ as an
 * additional ingredient, since their enhancement factors depend on the
 * iso-orbital indicator @f$\alpha = (\tau - \tau^W)/\tau^{\text{unif}}@f$.
 *
 * **Normalization.** The @f$1/2@f$ prefactor in @f$\tau = \tfrac12
 * \sum_i |\nabla\psi_i|^2@f$ is included via @c scal2 = 0.5/ω.  The
 * companion @c gga_gen_tau_uv routine deliberately omits this @f$1/2@f$
 * (see below), giving the trace identity
 * @f$\tau_{xx} + \tau_{yy} + \tau_{zz} = 2\tau@f$ — a useful validation
 * check.
 *
 * **Storage.** Results are written to the class member @c tau in a
 * spin-major layout:
 *
 *     tau[ ms*nfft3d + i ]
 *
 * where
 *   - @c ms ∈ [0, ispin)     — spin block
 *   - @c i  ∈ [0, nfft3d)    — real-space grid index
 *
 * For @c ispin = 1 the array is @c nfft3d long; for @c ispin = 2 it is
 * @c 2*nfft3d long (up-spin block followed by down-spin block).  The
 * array is zeroed at the start of the routine and overwritten on each
 * call.
 *
 * **Preconditions.**
 *   - @c use_mgga must be true; otherwise the routine returns immediately
 *     and @c tau is left untouched.
 *   - @c psi must contain the current band coefficients in the packed
 *     layout used by @c tcr_pack_iMul_unpack_fft (with the
 *     @c psi + n*npack2 + nbq*ishift offset scheme).
 *   - @c tau must be allocated (size @c ispin*nfft3d) before calling.
 *
 * **Postconditions.**
 *   - @c tau contains the accumulated, MPI-summed @f$\tau(r)@f$ field on exit.
 *   - No other class state is modified.
 *
 * @param[in] ispin  Number of spin channels (1 = restricted, 2 = unrestricted).
 * @param[in] neq    Two-element array of band counts per spin channel;
 *                   neq[0] = number of up (or restricted) bands,
 *                   neq[1] = number of down bands (ignored when ispin == 1).
 * @param[in] psi    Packed wavefunction coefficient array in the layout
 *                   expected by @c tcr_pack_iMul_unpack_fft.
 *
 * @note Typically called once per SCF iteration, alongside (or before)
 *       @c v_exc_all, so that the @f$\tau@f$ field is available for the
 *       meta-GGA XC potential evaluation and — via @c gga_gen_tau_uv —
 *       for the stress calculation.  The companion @c gga_gen_tau_uv
 *       must be called separately when the stress is needed; it does not
 *       overwrite @c tau.
 *
 * @see gga_gen_tau_uv, v_exc_all, v_cmexc, v_exc_tau_euv, gen_SCAN_restricted,
 *      gen_SCAN_unrestricted
 */
void cXC_Operator::gga_gen_tau(const int ispin, const int neq[2], const double *psi)
{

    // 1. Check if Meta-GGA is active (mapped from use_mgga)
    if (!this->use_mgga) {
        return;
    }

    // 2. Setup orbital ranges
    // Fortran: n1(1)=1, n2(1)=neq(1)... (Adjusted for 0-based C++)
    int n1[2], n2[2];
    n1[0] = 0;
    n2[0] = neq[0];
    n1[1] = neq[0];
    n2[1] = neq[0] + neq[1];

    // 3. Scaling factor
    // lattice_omega() must be a member of XC_Operator or Pneb
    double scal2 = 0.5 / this->mycneb->lattice->omega();


    // 4. Prepare temporary buffer for dpsi
    // We use std::vector for the temporary FFT buffer to ensure RAII (auto-cleanup)
    // The size is 2 * nfft3d to account for the complex nature (real/imag)
    //size_t nfft3d = this->mycneb->nfft3d;
    size_t npack2 = 2*this->mycneb->CGrid::npack1_max();
    size_t nfft3d = this->mycneb->nfft3d;
    size_t n2ft3d = this->mycneb->n2ft3d;
    int    nbrillq = this->mycneb->nbrillq;
    std::vector<double> dpsi_tmp(n2ft3d, 0.0);
    double *dpsi = dpsi_tmp.data();

    int ishift = (neq[0]+neq[1])*npack2;

    this->mycneb->r_nzero(ispin,tau);

    // 5. Main Computation Loop
    for (int nbq=0; nbq<nbrillq; ++nbq)
    {
        double weight =  this->mycneb->pbrill_weight(nbq);
        int nbq1 = nbq+1;
        for (int ms=0; ms<ispin; ++ms)
        {
            // Offset for the tau array for the current spin
            size_t tau_offset = ms*nfft3d;

            for (int n=n1[ms]; n<n2[ms]; ++n)
            {
                for (int xyz=0; xyz<3; ++xyz)
                {
                    //STEP A: Compute Gradient in Reciprocal Space
                    double *gxyz = this->mycneb->Gpackxyz(nbq1,xyz);
                    this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, gxyz, psi + n*npack2 + nbq*ishift, dpsi);
                    //dpsi is n2ft3d
                
                
                    // STEP B: sqr and add tau is nfft3d
                    //this->mycneb->rr_addsqr(dpsi, this->tau + tau_offset);
                    this->mycneb->cr_addsqr(dpsi, this->tau + tau_offset);
                }
            }

            this->mycneb->r_SMul(weight*scal2,tau+tau_offset);
            //this->mycneb->r_zero_ends(tau+tau_offset);
        }
    }

    // 7. Final Step: Sum tau across all spins into a single array
    this->mycneb->c3db::parall->Vector_SumAll(2, nbrillq*ispin*nfft3d,tau);
}


/*******************************************
 *                                         *
 *        XC_Operator::gga_gen_tau_uv_old  *
 *                                         *
 *******************************************/
/**
 * @brief Generate the meta-GGA kinetic-energy-stress tensor τ_uv(r).
 *
 * Computes the real-space strain-derivative tensor of the kinetic energy
 * density τ(r) for meta-GGA (SCAN) XC stress calculations:
 *
 * \f[
 *   \tau_{uv}(r) \;=\; \sum_{i,\mathbf{k}} w_{\mathbf{k}}\,
 *     \operatorname{Re}\!\left[
 *       (\nabla_u \psi_{i\mathbf{k}})^* (\nabla_v \psi_{i\mathbf{k}})
 *     \right]
 * \f]
 *
 * This field is the explicit strain derivative of τ at fixed wavefunction
 * coefficients under a uniform strain ε:
 *
 * \f[
 *   \tau\big((1+\varepsilon)r'\big) \;=\; \tau(r') - \sum_{uv}\varepsilon_{uv}\,\tau_{uv}(r')
 * \f]
 *
 * It is the meta-GGA analog of the GGA density-gradient tensor ∇n ⊗ ∇n,
 * but contracted over orbital gradients ∇ψ_i rather than the density gradient.
 * Once generated, the τ contribution to the stress is simply
 *
 * \f[
 *   \sigma^{\tau}_{uv} \;=\; \int \frac{\partial f}{\partial \tau}(r)\,
 *       \tau_{uv}(r)\, dr
 * \f]
 *
 * which is evaluated in v_exc_tau_euv / v_cmexc_euv using the cached
 * dfdtau(r) field from the last XC evaluation.
 *
 * **Normalization.** There is **no** factor of ½ in τ_uv. Because
 * \f$\tau = \tfrac{1}{2}\sum_i |\nabla\psi_i|^2\f$, the factor of 2 from
 * differentiating \f$|·|^2\f$ cancels the ½ in τ. The result satisfies the
 * trace identity
 *
 * \f[
 *   \tau_{xx}(r) + \tau_{yy}(r) + \tau_{zz}(r) \;=\; 2\,\tau(r),
 * \f]
 *
 * which is a useful validation check against `gga_gen_tau`. Note that the
 * prefactor here is @c 1/ω (not @c ½/ω as in `gga_gen_tau`).
 *
 * **Storage.** Results are written to the class member @c tau_uv in a
 * per-spin, component-major layout:
 *
 *     tau_uv[ ms*6*nfft3d + c*nfft3d + i ]
 *
 * where
 *   - @c ms ∈ [0, ispin)     — spin block
 *   - @c c  ∈ [0, 6)         — symmetric component
 *                              0:xx  1:yy  2:zz  3:xy  4:xz  5:yz
 *   - @c i  ∈ [0, nfft3d)    — real-space grid index
 *
 * The six symmetric components are stored; the off-diagonal partner
 * (yx, zx, zy) is obtained by symmetry when assembling the 9-component
 * stress tensor.
 *
 * Per-spin storage is required because SCAN exchange is spin-resolved
 * in τ (the iso-orbital indicator α is computed separately for up/down).
 * The correlation part uses only the spin-summed τ_total, which is obtained
 * for free by summing the per-spin τ_uv blocks.
 *
 * **Preconditions.**
 *   - @c use_mgga must be true; otherwise the routine returns immediately.
 *   - @c psi must contain the converged / current band coefficients in the
 *     same packed layout used by `gga_gen_tau`.
 *   - @c tau_uv must be allocated (size @c 6*ispin*nfft3d) before calling.
 *
 * **Postconditions.**
 *   - @c tau_uv contains the accumulated (and MPI-summed) τ_uv field on exit.
 *   - No other class state is modified.
 *
 * @param[in] ispin  Number of spin channels (1 = restricted, 2 = unrestricted).
 * @param[in] neq    Two-element array of band counts per spin channel;
 *                   neq[0] = number of up (or restricted) bands,
 *                   neq[1] = number of down bands (ignored when ispin == 1).
 * @param[in] psi    Packed wavefunction coefficient array in the layout
 *                   expected by `tcr_pack_iMul_unpack_fft` and the
 *                   `psi + n*npack2 + nbq*ishift` offset scheme.
 *
 * @note Typically called once per SCF/geometry iteration, after `gga_gen_tau`
 *       and before `v_exc_all` / `v_exc_tau_euv`, so that the subsequent
 *       stress contraction sees a consistent (τ, τ_uv, dfdtau) set.
 *
 * @see gga_gen_tau, v_exc_all, v_exc_tau_euv, c3db::cr_addsqr, c3db::cr_addmul
 */
void cXC_Operator::gga_gen_tau_uv_old(const int ispin, const int neq[2], const double *psi)
{
    if (!this->use_mgga) {
        return;
    }

    // Same band ranges as gga_gen_tau
    int n1[2] = {0, 0};
    int n2[2] = {neq[0], neq[0] + neq[1]};

    // Normalization:
    //   tau    (gga_gen_tau)    = ½ Σ |∇ψ|²     → scal2 = ½/ω
    //   tau_uv (this routine)   = Σ (∇_u ψ)(∇_v ψ) → scal = 1/ω
    // So trace(tau_uv) = tau_xx + tau_yy + tau_zz = 2·tau.
    // See the derivation note below for why there is no ½ here.
    double scal = 1.0 / this->mycneb->lattice->omega();

    size_t npack2  = 2*this->mycneb->CGrid::npack1_max();
    size_t nfft3d  = this->mycneb->nfft3d;
    size_t n2ft3d  = this->mycneb->n2ft3d;
    int    nbrillq = this->mycneb->nbrillq;
    int    ishift  = (neq[0]+neq[1])*npack2;

    // Three gradient scratch buffers — kept alive for the cross-products.
    std::vector<double> gx(n2ft3d, 0.0);
    std::vector<double> gy(n2ft3d, 0.0);
    std::vector<double> gz(n2ft3d, 0.0);

    // Zero the 6 symmetric components × ispin.  Layout (per spin block):
    //   tau_uv[ms*6*nfft3d + c*nfft3d + i]
    //   c = 0:xx  1:yy  2:zz  3:xy  4:xz  5:yz
    this->mycneb->r_nzero(6*ispin, tau_uv);

    for (int nbq = 0; nbq < nbrillq; ++nbq)
    {
        double weight = this->mycneb->pbrill_weight(nbq);
        int nbq1 = nbq + 1;

        for (int ms = 0; ms < ispin; ++ms)
        {
            size_t tau_uv_off = ms * 6 * nfft3d;

            for (int n = n1[ms]; n < n2[ms]; ++n)
            {
                const double *psi_n = psi + n*npack2 + nbq*ishift;

                // Compute ∇ψ for all 3 directions and KEEP all three
                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 0), psi_n, gx.data());
                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 1), psi_n, gy.data());
                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 2), psi_n, gz.data());

                // Symmetric cross-products τ_uv = (∇_u ψ)(∇_v ψ)
                this->mycneb->cr_addmul(gx.data(), gx.data(), tau_uv + tau_uv_off + 0*nfft3d); // xx
                this->mycneb->cr_addmul(gy.data(), gy.data(), tau_uv + tau_uv_off + 1*nfft3d); // yy
                this->mycneb->cr_addmul(gz.data(), gz.data(), tau_uv + tau_uv_off + 2*nfft3d); // zz
                this->mycneb->cr_addmul(gx.data(), gy.data(), tau_uv + tau_uv_off + 3*nfft3d); // xy
                this->mycneb->cr_addmul(gx.data(), gz.data(), tau_uv + tau_uv_off + 4*nfft3d); // xz
                this->mycneb->cr_addmul(gy.data(), gz.data(), tau_uv + tau_uv_off + 5*nfft3d); // yz
            }

            // Same weight*scal prefactor pattern as gga_gen_tau (but no ½)
            for (int c = 0; c < 6; ++c)
                this->mycneb->r_SMul(weight*scal, tau_uv + tau_uv_off + c*nfft3d);
        }
    }

    // Sum across ranks — same pattern as gga_gen_tau
    this->mycneb->c3db::parall->Vector_SumAll(2, nbrillq*ispin*6*nfft3d, tau_uv);

    // After gga_gen_tau and gga_gen_tau_uv on the same psi:
   double max_diff = 0.0;
   for (int i = 0; i < nfft3d; ++i) 
   {
      double tr = tau_uv[0*nfft3d + i] + tau_uv[1*nfft3d + i] + tau_uv[2*nfft3d + i];
      double expected = 2.0 * tau[i];
      max_diff = std::max(max_diff, std::abs(tr - expected));
   }
   std::cout << " trace(τ_uv) - 2τ: max = " << max_diff << "\n";
}

/*******************************************
 *                                         *
 *        XC_Operator::gga_gen_tau_uv      *
 *                                         *
 *******************************************/
/**
 * @brief Generate the meta-GGA kinetic-energy-stress tensor τ_uv(r)
 *        in the ∂τ/∂A convention (matching the W·hm stress term).
 *
 * Computes the real-space lattice-derivative tensor
 *
 * \f[
 *   \tau_{uv}^{A}(r) \;=\; \frac{\partial \tau(r)}{\partial A_{uv}}
 *     \;=\; \sum_{k} \frac{\partial \tau}{\partial \varepsilon_{kv}}
 *             \, (A^{-1})_{ku}
 * \f]
 *
 * where \f$A\f$ is the direct-lattice matrix, \f$A^{-1}\f$ its inverse,
 * and \f$\partial\tau/\partial\varepsilon_{kv} = -\tau_{kv}(r)\f$ with
 * \f$\tau_{kv} = \sum_i \operatorname{Re}[(\nabla_k\psi_i)^*(\nabla_v\psi_i)]\f$
 * the dimensionless-strain derivative.
 *
 * The final `tau_uv` therefore has units of ∂τ/∂A (bohr⁻⁶) rather than
 * ∂τ/∂ε (bohr⁻⁵), so that the τ contribution to the stress,
 *
 * \f[
 *   \sigma^{\tau}_{uv} = \int \frac{\partial f}{\partial \tau}(r)\,
 *     \tau_{uv}^{A}(r)\, dr,
 * \f]
 *
 * matches the ∂E/∂A convention already validated for PBE (via W·hm).
 *
 * For a cubic lattice, A^{-1} = (1/a) I, so all six symmetric components
 * are simply divided by the lattice constant a. For a general lattice,
 * the conversion is a 6-to-6 matrix operation across components.
 *
 * **Trace check.** On the pre-conversion ∂τ/∂ε field:
 *   τ_xx + τ_yy + τ_zz = 2τ.
 * After the /a conversion the trace becomes 2τ/a (cubic).
 *
 * @param[in] ispin  Number of spin channels.
 * @param[in] neq    Band counts per spin channel.
 * @param[in] psi    Packed wavefunction coefficients (same layout as gga_gen_tau).
 *
 * @see gga_gen_tau, v_exc_all, v_exc_tau_euv, c3db::cr_addsqr, c3db::cr_addmul
 */
void cXC_Operator::gga_gen_tau_uv(const int ispin, const int neq[2], const double *psi)
{
    if (!this->use_mgga) {
        return;
    }

    int n1[2] = {0, 0};
    int n2[2] = {neq[0], neq[0] + neq[1]};

    // ∂τ/∂ε normalization: no ½ (trace = 2τ)
    double scal = 1.0 / this->mycneb->lattice->omega();

    size_t npack2  = 2*this->mycneb->CGrid::npack1_max();
    size_t nfft3d  = this->mycneb->nfft3d;
    size_t n2ft3d  = this->mycneb->n2ft3d;
    int    nbrillq = this->mycneb->nbrillq;
    int    ishift  = (neq[0]+neq[1])*npack2;

    std::vector<double> gx(n2ft3d, 0.0);
    std::vector<double> gy(n2ft3d, 0.0);
    std::vector<double> gz(n2ft3d, 0.0);

    // Zero the 6 symmetric components × ispin
    this->mycneb->r_nzero(6*ispin, tau_uv);

    for (int nbq = 0; nbq < nbrillq; ++nbq)
    {
        double weight = this->mycneb->pbrill_weight(nbq);
        int nbq1 = nbq + 1;

        for (int ms = 0; ms < ispin; ++ms)
        {
            size_t tau_uv_off = ms * 6 * nfft3d;

            for (int n = n1[ms]; n < n2[ms]; ++n)
            {
                const double *psi_n = psi + n*npack2 + nbq*ishift;

                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 0), psi_n, gx.data());
                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 1), psi_n, gy.data());
                this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, this->mycneb->Gpackxyz(nbq1, 2), psi_n, gz.data());

                // ∂τ/∂ε cross-products: τ_uv = Re((∇_u ψ)^* · ∇_v ψ)
                this->mycneb->cr_addmul(gx.data(), gx.data(), tau_uv + tau_uv_off + 0*nfft3d); // xx
                this->mycneb->cr_addmul(gy.data(), gy.data(), tau_uv + tau_uv_off + 1*nfft3d); // yy
                this->mycneb->cr_addmul(gz.data(), gz.data(), tau_uv + tau_uv_off + 2*nfft3d); // zz
                this->mycneb->cr_addmul(gx.data(), gy.data(), tau_uv + tau_uv_off + 3*nfft3d); // xy
                this->mycneb->cr_addmul(gx.data(), gz.data(), tau_uv + tau_uv_off + 4*nfft3d); // xz
                this->mycneb->cr_addmul(gy.data(), gz.data(), tau_uv + tau_uv_off + 5*nfft3d); // yz
            }

            for (int c = 0; c < 6; ++c)
                this->mycneb->r_SMul(weight*scal, tau_uv + tau_uv_off + c*nfft3d);
        }
    }

    // Sum across ranks
    this->mycneb->c3db::parall->Vector_SumAll(2, nbrillq*ispin*6*nfft3d, tau_uv);

    // ─────────────────────────────────────────────────────────────────
    // Trace check on the ∂τ/∂ε field (before A^{-1} conversion)
    // ─────────────────────────────────────────────────────────────────
    /*
    if (ispin == 1) {
        double max_diff = 0.0;
        for (size_t i = 0; i < nfft3d; ++i) {
            double tr = tau_uv[0*nfft3d + i]
                      + tau_uv[1*nfft3d + i]
                      + tau_uv[2*nfft3d + i];
            max_diff = std::max(max_diff, std::abs(tr - 2.0*tau[i]));
        }
        std::cout << " trace(tau_uv) - 2tau [d/deps]: max = " << max_diff << "\n";
    }
    */

    // ─────────────────────────────────────────────────────────────────
    // Convert ∂τ/∂ε → ∂τ/∂A using A^{-1}
    //
    //   ∂τ/∂A_uv = Σ_k (∂τ/∂ε_kv) · (A^{-1})_{ku}
    //
    // For diagonal A (cubic/orthorhombic): A^{-1} = diag(1/a,1/b,1/c),
    // so ∂τ/∂A_xx = τ_xx/a, ∂τ/∂A_yy = τ_yy/b, ∂τ/∂A_zz = τ_zz/c,
    // ∂τ/∂A_xy = τ_xy/a, ∂τ/∂A_xz = τ_xz/a, ∂τ/∂A_yz = τ_yz/b.
    //
    // For cubic (a=b=c): simply divide all six components by a.
    // For general A: 6→6 matrix multiply across components.
    // ─────────────────────────────────────────────────────────────────

    // Get direct lattice unita (9 elements, row-major: unita[3*i+j] = A_ij)
    double A[9];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            A[3*i+j] = this->mycneb->lattice->unita(i,j);

    // Compute A^{-1} (cofactor method, 3×3)
    double Ainv[9];
    double det = A[0]*(A[4]*A[8] - A[5]*A[7])
               - A[1]*(A[3]*A[8] - A[5]*A[6])
               + A[2]*(A[3]*A[7] - A[4]*A[6]);
    double invdet = 1.0 / det;

    Ainv[0] =  (A[4]*A[8] - A[5]*A[7]) * invdet;
    Ainv[1] = -(A[1]*A[8] - A[2]*A[7]) * invdet;
    Ainv[2] =  (A[1]*A[5] - A[2]*A[4]) * invdet;
    Ainv[3] = -(A[3]*A[8] - A[5]*A[6]) * invdet;
    Ainv[4] =  (A[0]*A[8] - A[2]*A[6]) * invdet;
    Ainv[5] = -(A[0]*A[5] - A[2]*A[3]) * invdet;
    Ainv[6] =  (A[3]*A[7] - A[4]*A[6]) * invdet;
    Ainv[7] = -(A[0]*A[7] - A[1]*A[6]) * invdet;
    Ainv[8] =  (A[0]*A[4] - A[1]*A[3]) * invdet;

    // Check if A^{-1} is diagonal (cubic / orthorhombic)
    bool is_diagonal = (std::abs(Ainv[1]) < 1e-10)
                    && (std::abs(Ainv[2]) < 1e-10)
                    && (std::abs(Ainv[3]) < 1e-10)
                    && (std::abs(Ainv[5]) < 1e-10)
                    && (std::abs(Ainv[6]) < 1e-10)
                    && (std::abs(Ainv[7]) < 1e-10);

    if (is_diagonal) {
        // Diagonal A^{-1}: per-component scalar multiply
        //   c=0 (xx): Ainv[0] = 1/a
        //   c=1 (yy): Ainv[4] = 1/b
        //   c=2 (zz): Ainv[8] = 1/c
        //   c=3 (xy): Ainv[0] = 1/a (k=x row, v=y column)
        //   c=4 (xz): Ainv[0] = 1/a
        //   c=5 (yz): Ainv[4] = 1/b
        for (int ms = 0; ms < ispin; ++ms) {
            size_t off = ms * 6 * nfft3d;
            this->mycneb->r_SMul(Ainv[0], tau_uv + off + 0*nfft3d); // xx / a
            this->mycneb->r_SMul(Ainv[4], tau_uv + off + 1*nfft3d); // yy / b
            this->mycneb->r_SMul(Ainv[8], tau_uv + off + 2*nfft3d); // zz / c
            this->mycneb->r_SMul(Ainv[0], tau_uv + off + 3*nfft3d); // xy / a
            this->mycneb->r_SMul(Ainv[0], tau_uv + off + 4*nfft3d); // xz / a
            this->mycneb->r_SMul(Ainv[4], tau_uv + off + 5*nfft3d); // yz / b
        }
    } else {
        // General A^{-1}: 6→6 matrix multiply across components.
        //
        //  ∂τ/∂A_uv = Σ_k (∂τ/∂ε_kv) · Ainv_{ku}
        //
        // Symmetric ∂τ/∂ε storage: the 6 components map to the full 9 tensor via
        //   ε_xx, ε_yy, ε_zz, ε_xy, ε_xz, ε_yz  (off-diagonals symmetric)
        // Full 9-tensor (in the standard row-major order with symmetric fill):
        //   e[0]=xx  e[1]=xy  e[2]=xz
        //   e[3]=yx  e[4]=yy  e[5]=yz
        //   e[6]=zx  e[7]=zy  e[8]=zz
        // with e[1]=e[3]=xy, e[2]=e[6]=xz, e[5]=e[7]=yz.
        //
        // For each output (u,v) we compute the sum over k of
        //   (∂τ/∂ε_kv) · Ainv_{ku}
        // where (∂τ/∂ε_kv) is taken from the full 9-tensor.
        //
        // We only fill the upper triangle of the output (6 components),
        // assuming the input A^{-1} and ∂τ/∂ε are symmetric enough that
        // ∂τ/∂A ends up symmetric (which it should, since it's a
        // stress-like tensor).

        // Scratch buffers for the 6 output components per spin
        std::vector<double> out6(nfft3d);

        for (int ms = 0; ms < ispin; ++ms) {
            size_t off = ms * 6 * nfft3d;

            const double *txx = tau_uv + off + 0*nfft3d;
            const double *tyy = tau_uv + off + 1*nfft3d;
            const double *tzz = tau_uv + off + 2*nfft3d;
            const double *txy = tau_uv + off + 3*nfft3d;
            const double *txz = tau_uv + off + 4*nfft3d;
            const double *tyz = tau_uv + off + 5*nfft3d;

            // Output components (xx, yy, zz, xy, xz, yz) into out6
            // ∂τ/∂A_xx = τ_xx·Ainv_xx + τ_xy·Ainv_yx + τ_xz·Ainv_zx
            // ∂τ/∂A_yy = τ_xy·Ainv_xy + τ_yy·Ainv_yy + τ_yz·Ainv_zy
            // ∂τ/∂A_zz = τ_xz·Ainv_xz + τ_yz·Ainv_yz + τ_zz·Ainv_zz
            // ∂τ/∂A_xy = τ_xx·Ainv_xy + τ_xy·Ainv_yy + τ_xz·Ainv_zy
            // ∂τ/∂A_xz = τ_xx·Ainv_xz + τ_xy·Ainv_yz + τ_xz·Ainv_zz
            // ∂τ/∂A_yz = τ_xy·Ainv_xz + τ_yy·Ainv_yz + τ_yz·Ainv_zz
            // (using ∂τ/∂ε_{kv} = τ_{kv} and ∂τ/∂ε_{vk} = τ_{kv}, so
            //  the k-sum picks up whichever symmetric component matches)

            std::fill(out6.begin(), out6.end(), 0.0);

            for (size_t i = 0; i < nfft3d; ++i) {
                double exx = txx[i], eyy = tyy[i], ezz = tzz[i];
                double exy = txy[i], exz = txz[i], eyz = tyz[i];

                // Full 9-tensor (row-major)
                double e[9] = { exx, exy, exz,
                                exy, eyy, eyz,
                                exz, eyz, ezz };

                double o[6];
                // For each output (u,v) in {xx,yy,zz,xy,xz,yz}:
                for (int c = 0; c < 6; ++c) {
                    int u, v;
                    switch (c) {
                        case 0: u = 0; v = 0; break;
                        case 1: u = 1; v = 1; break;
                        case 2: u = 2; v = 2; break;
                        case 3: u = 0; v = 1; break;
                        case 4: u = 0; v = 2; break;
                        case 5: u = 1; v = 2; break;
                    }
                    double sum = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        // ∂τ/∂ε_{kv} from full 9-tensor: e[3*k + v]
                        sum += e[3*k + v] * Ainv[3*k + u];
                    }
                    o[c] = sum;
                }

                out6[0*nfft3d + i] = o[0];
                out6[1*nfft3d + i] = o[1];
                out6[2*nfft3d + i] = o[2];
                out6[3*nfft3d + i] = o[3];
                out6[4*nfft3d + i] = o[4];
                out6[5*nfft3d + i] = o[5];
            }

            // Copy back to tau_uv
            std::memcpy(tau_uv + off + 0*nfft3d, out6.data() + 0*nfft3d, nfft3d*sizeof(double));
            std::memcpy(tau_uv + off + 1*nfft3d, out6.data() + 1*nfft3d, nfft3d*sizeof(double));
            std::memcpy(tau_uv + off + 2*nfft3d, out6.data() + 2*nfft3d, nfft3d*sizeof(double));
            std::memcpy(tau_uv + off + 3*nfft3d, out6.data() + 3*nfft3d, nfft3d*sizeof(double));
            std::memcpy(tau_uv + off + 4*nfft3d, out6.data() + 4*nfft3d, nfft3d*sizeof(double));
            std::memcpy(tau_uv + off + 5*nfft3d, out6.data() + 5*nfft3d, nfft3d*sizeof(double));
        }
    }

    // ─────────────────────────────────────────────────────────────────
    // Trace check after conversion (cubic: trace = 2τ/a)
    // ─────────────────────────────────────────────────────────────────
    /*
    if (ispin == 1) {
        double a_cubic = A[0];  // for cubic
        double max_diff2 = 0.0;
        for (size_t i = 0; i < nfft3d; ++i) {
            double tr = tau_uv[0*nfft3d + i]
                      + tau_uv[1*nfft3d + i]
                      + tau_uv[2*nfft3d + i];
            double expected = 2.0 * tau[i] / a_cubic;
            max_diff2 = std::max(max_diff2, std::abs(tr - expected));
        }
        std::cout << " trace(tau_uv) - 2tau/a [d/dA]: max = " << max_diff2 << "\n";
    }
    */
}



/*******************************************
 *                                         *
 *        cXC_Operator::meta_gga_Hpsik      *
 *                                         *
 *******************************************/
void cXC_Operator::meta_gga_Hpsik(const int ispin, const int neq[2], const double *psi, double *hpsi)
{
    // 1. Check if Meta-GGA is active (mapped from use_mgga) 
    if (!this->use_mgga) {
        return;
    }

    // 2. Setup orbital ranges             
    // Fortran: n1(1)=1, n2(1)=neq(1)... (Adjusted for 0-based C++)
    int n1[2], n2[2];                      
    n1[0] = 0;
    n2[0] = neq[0];
    n1[1] = neq[0];
    n2[1] = neq[0] + neq[1];

    double scal1 = 1.0 / ((double)((mycneb->nx) * (mycneb->ny) * (mycneb->nz)));
    double scal2 = 1.0 / this->mycneb->lattice->omega();
    double scal = 0.5*scal1;

    size_t npack2 = 2*this->mycneb->CGrid::npack1_max();
    size_t nfft3d = this->mycneb->nfft3d;
    size_t n2ft3d = this->mycneb->n2ft3d;
    size_t nbrillq = this->mycneb->nbrillq;
    std::vector<double> dpsi_tmp(n2ft3d, 0.0);
    double *dpsi = dpsi_tmp.data();

    int ishift = (neq[0]+neq[1])*npack2;

    for (int nbq=0; nbq<nbrillq; ++nbq)
    {
        double weight =  this->mycneb->pbrill_weight(nbq);
        int nbq1 = nbq+1;

        for (int ms=0; ms<ispin; ++ms) 
        {
            size_t tau_offset = ms*nfft3d;
            for (int n=n1[ms]; n<n2[ms]; ++n) 
            {
                for (int xyz=0; xyz<3; ++xyz) 
                {
                    double *gxyz = this->mycneb->Gpackxyz(nbq1, xyz);
                    this->mycneb->tcr_pack_iMul_unpack_fft(nbq1, gxyz, psi + n*npack2 + nbq*ishift, dpsi);
 
                    //this->mycneb->rr_Mul(dfdtau+tau_offset, dpsi);
                    this->mycneb->rc_Mul(dfdtau+tau_offset, dpsi);
 
                    this->mycneb->rc_pfft3f(nbq1, dpsi);
                    this->mycneb->c_pack(nbq1,dpsi);
                    this->mycneb->c_pack_SMul(nbq1, scal, dpsi);
 
                    this->mycneb->tc_pack_iMul(nbq1, gxyz, dpsi);
                    this->mycneb->cc_pack_Sum2(nbq1, dpsi, hpsi+n*npack2 + nbq*ishift);
                }
 
            }
        }
    }

}



/*******************************************
 *                                         *
 *        XC_Operator::meta_gga_pxc        *
 *                                         *
 *******************************************/
/**
 * @brief Computes the energy contribution from the meta-GGA functional.
 * 
 * This function calculates the integral of the product of the functional 
 * derivative (df/dtau) and the kinetic energy density (tau) over the 
 * 3D volume, weighted by the volume of a single voxel (dV).
 *
 * @param ispin The number of spin components (1 for restricted, 2 for polarized).
 * @arg ne      Array containing the number of electrons for each spin.
 * @arg psi     Pointer to the wavefunction data.
 * @return The calculated energy contribution.
 */
double cXC_Operator::meta_gga_pxc(const int ispin, const int ne[2], const double *psi) 
{
    size_t nfft3d = this->mycneb->nfft3d;

    //Calculate the volume element (dV)
    double total_voxels = static_cast<double>(this->mycneb->nx * this->mycneb->ny * this->mycneb->nz);
    double dV = this->mycneb->lattice->omega() / total_voxels;


    //Sum the energy contribution across all active spins
    double pmeta = 0.0;
    for (int ms=0; ms<ispin; ++ms) 
    {
        size_t tau_offset = ms*nfft3d;
        pmeta += dV*this->mycneb->rr_dot(dfdtau + tau_offset, tau + tau_offset);
    }
    if (ispin==1) pmeta = pmeta + pmeta;

    return pmeta;
}





} // namespace pwdft
