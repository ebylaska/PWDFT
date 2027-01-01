#ifndef _SOLID_HPP_
#define _SOLID_HPP_

#pragma once

#include <iomanip>
#include <iostream>
#include <vector>

#include "Control2.hpp"
#include "cElectron.hpp"
#include "Ewald.hpp"
#include "Ion.hpp"
#include "Cneb.hpp"
#include "CPseudopotential.hpp"
#include "CStrfac.hpp"
#include "cpsi.hpp"

namespace pwdft {

#define ionstream(A, B, C)                                                     \
  (A) << std::scientific << std::setw(19) << std::setprecision(10) << (B)      \
      << std::setw(0) << " (" << std::setw(15) << std::setprecision(5) << (C)  \
      << std::setw(0) << " /ion)"                                              \
      << "\n"
#define elcstream(A, B, C)                                                     \
  (A) << std::scientific << std::setw(19) << std::setprecision(10) << (B)      \
      << std::setw(0) << " (" << std::setw(15) << std::setprecision(5) << (C)  \
      << std::setw(0) << " /electron)"                                         \
      << "\n"

#define eig1stream(A, B)                                                       \
  std::scientific << std::setw(18) << std::setprecision(7) << (A)              \
                  << std::setw(0) << " (" << std::fixed << std::setw(8)        \
                  << std::setprecision(3) << (B) << std::setw(0) << "eV)\n"
#define eig2stream(A, B, C, D)                                                 \
  std::scientific << std::setw(18) << std::setprecision(7) << (A)              \
                  << std::setw(0) << " (" << std::fixed << std::setw(8)        \
                  << std::setprecision(3) << (B) << std::setw(0) << "eV) "     \
                  << std::scientific << std::setw(18) << std::setprecision(7)  \
                  << (C) << std::setw(0) << " (" << std::fixed << std::setw(8) \
                  << std::setprecision(3) << (D) << std::setw(0) << " eV)\n"

/*
E[0] =
E[1] =
E[2] =
E[3] =
E[4] =
E[5] =
E[6] =
*/


//
// Solid.hpp
//
// The `Solid` class defines the quantum system in a plane-wave DFT simulation.
// It is the central data wall in the Walls and Mirrors design: it owns the evolving
// state of the system (wavefunctions, densities, eigenvalues, occupations, Hamiltonians)
// and supports iterative updates via SCF and orbital optimization.
//
// All physical transformations of the system (e.g., diagonalization, density generation,
// steepest descent, Hamiltonian updates) occur through this class. It mirrors ψ, ρ, and
// occupation vectors across SCF iterations and calls into operator walls like
// `cElectron_Operators` to perform Hamiltonian applications and energy calculations.
//
// This class should remain the single source of truth for the system state.
//


class Solid {

  double omega, scal2, scal1, dv;

  int ispin, ne[2], neall, nbrillq, nbrillouin, n2ft3d, nfft3d, shift1, shift2, mshift;
  int nextra[2]     = {0,0};
  int ne_excited[2] = {0,0};
  int nfft[3];
  int version = 5;
  bool single_mu = false;

public:
   Cneb *mygrid;
   Ion *myion;
   CStrfac *mystrfac;
   Ewald *myewald;
   cElectron_Operators *myelectron;
   CPseudopotential *mypsp;

   bool do_stress_all_components=true;

 
   // --- Primary quantum state (mirrored between ψ1 and ψ2) ---
   double *psi1,*rho1,*rho1_all,*dng1; // Current orbitals, densities, and fftd densities
   double *psi2,*rho2,*rho2_all,*dng2;

   // --- Hamiltonian matrix and eigenvalues (mirrored with ψ) ---
   // hml  stores the matrix ⟨ψ1|H|ψ1⟩ before diagonalization.
   // In rotate1to2(), it is used to rotate orbitals via:
   //     ψ₂ = hml† ψ₁   (if hml holds eigenvector matrix, V)
   //
   // Note: hml may be overwritten post-diagonalization.
   //       Use hml as a temporary workspace unless separate storage is required.
   double *hml  = nullptr;  // ⟨ψ1|H|ψ1⟩
   double *eig  = nullptr;  // KS eigenvalues of ψ1

   double *hml2 = nullptr;  // ⟨ψ2|H|ψ2⟩ if ψ2 is used in SD or CG updates
   double *eig2 = nullptr;  // KS eigenvalues of ψ2


   // --- Occupation vectors (mirrored for fractional SCF) ---
   double *eig_prev = nullptr;
   double *occ1 = nullptr;
   double *occ2 = nullptr;

   // --- Constraint and transformation matrices (not mirrored) ---
   double *lmbda = nullptr;  // Lagrange multipliers: enforces ⟨ψ|ψ⟩ = I during SD/CG updates
   double *rotmat = nullptr; // Rotation matrix (unitary): diagonalizes hml to rotate ψ1 → ψ2

   // --- Excited (virtual) orbitals generated post-SCF (not used in minimization) ---
   // psi1_excited holds virtual (unoccupied) orbitals generated post-SCF.
   // These are used for diagnostics, spectroscopy, and excited-state analyses.
   // psi2_excited is not currently used — excited states are not evolved or minimized.
   // If excited-state optimization (e.g., TDDFT or constrained DFT) is implemented,
   // psi2_excited can be added as a mirror of psi1_excited.
   double *psi1_excited = nullptr;
   double *psi2_excited = nullptr;  // Unused for now — reserved for future capability

   double *hml_excited = nullptr;   // ⟨ψ_virtual|H|ψ_virtual⟩
   double *eig_excited = nullptr;   // KS eigenvalues for virtual orbitals

   int multiplicity;
   double total_charge;

   double rmsd_occupation = 0.0;
   double rmsd_occupation_prev = 0.0;

   // psi smearing block
   bool fractional=false;
   bool fractional_frozen=false;
   int smearoccupation, smeartype;
   double smearfermi[2], smearcorrection, smearkT;
   double fractional_alpha, fractional_alpha_min, fractional_alpha_max, fractional_beta, fractional_gamma, fractional_rmsd_threshold;
   int fractional_it=0;
   bool occupation_update = false;;
   bool initial_occupation_update = false;;
 
   double E[80],en[2],ep,sp,tole;
 
   bool newpsi = false;
 
   /* Constructors */
   Solid(char *,bool,Cneb *,Ion *,CStrfac *,Ewald *,cElectron_Operators *,CPseudopotential *,Control2 &, std::ostream &);
 
   /* destructor */
   ~Solid() 
   {
      // --- Deallocate wavefunction/density memory ---
      if (psi1)     mygrid->g_deallocate(psi1);
      if (rho1)     mygrid->r_pack_deallocate(rho1);
      if (rho1_all) mygrid->r_pack_deallocate(rho1_all);
      if (dng1)     mygrid->c_pack_deallocate(dng1);
 
      if (psi2)     mygrid->g_deallocate(psi2);
      if (rho2)     mygrid->r_pack_deallocate(rho2);
      if (rho2_all) mygrid->r_pack_deallocate(rho2_all);
      if (dng2)     mygrid->c_pack_deallocate(dng2);
 
      // --- Hamiltonian and eigenvalue memory ---
      if (hml)      mygrid->w_deallocate(hml);
      if (eig)      delete[] eig;
      if (eig_prev) delete[] eig_prev;
 
      // --- Fractional occupation ---
      // 🔥 THESE ARE new[] ALLOCATED, NOT GRID-ALLOCATED
      if (occ1)     delete[] occ1;
      if (occ2)     delete[] occ2;
 
      if (lmbda)    mygrid->w_deallocate(lmbda);
 
      // --- Excited state orbitals ---
      if (psi1_excited) mygrid->g_deallocate(psi1_excited);
      if (psi2_excited) mygrid->g_deallocate(psi2_excited);
      if (hml_excited)  mygrid->w_deallocate(hml_excited);
      if (eig_excited)  delete[] eig_excited;
 
      // --- Optional / commented out ---
      // if (hml2)   mygrid->w_deallocate(hml2);
      // if (eig2)   delete[] eig2;
   }


   void ecpsi_initialize(char *,bool, const int *, std::ostream &);
   void ecpsi_rename(const char *, std::ostream &);
   void ecpsi_finalize(char *, std::ostream &);
   void ecpsi_minimize(double *, std::ostream &);
   void compute_Horb_for_cg(const int, double *, double *, double *);
   double ecpsi_KS_update_virtual(const int, const int, const int, const int, const double, const double, double *, double *, double *, double *, double *,  std::ostream &);

   void ecpsi_linesearch_update(const int, double, double, double *, double *, double *, double *);
   void ecpsi_sort_virtual(const int, double *, double *);

 
   /* write psi solid */
   void writecpsi(char *output_filename, std::ostream &coutput) {
      //cpsi_write(mygrid,&version,nfft,mygrid->lattice->unita_ptr(),&ispin,ne,&nbrillouin,psi1,output_filename,coutput);
      cpsi_write(mygrid, &version, nfft, mygrid->lattice->unita_ptr(),
                 &ispin, ne, &nbrillouin, psi1, &smearoccupation, occ1,
                 output_filename, coutput);
   }

   void writecpsi_excited(char *output_filename, std::ostream &coutput) {
      cpsi_write(mygrid,&version,nfft,mygrid->lattice->unita_ptr(),&ispin,ne,&nbrillouin,psi1_excited,output_filename,coutput);
   }

   double cpsi_KS_update(const int, const double, const double , double *, const int, const int *, const int,
                         double *,  double *, std::ostream &);

   double cpsi_KS_update_orb(const int, const int, const int, const int, const double,
                             const double, double *, double *, double *, double *, std::ostream &);

   void cpsi_linesearch_update(const int, double, double, double *, double *, double *, double *);

   void replace_excited_psi1(Control2 &, std::ostream &);

 
   /* solid energy */
   /***********************************************
    *                                             *
    *                 energy                      *
    *                                             *
    ***********************************************/
   /**
    * @brief Evaluate the total Kohn–Sham energy with a rebuilt SCF potential.
    *
    * This routine computes the total Kohn–Sham energy for the current orbitals
    * `psi1` by performing a **full SCF operator application** using the current
    * occupations `occ1`.
    *
    * Specifically, it:
    *  - Converts `psi1` to real-space form
    *  - Builds charge and auxiliary densities (`rho1`, `dng1`, `rho1_all`)
    *  - Constructs SCF potentials (Hartree, XC, pseudopotential, etc.)
    *  - Applies the Hamiltonian to the orbitals
    *  - Evaluates the electronic energy and adds the ion–ion (Ewald) contribution
    *
    * In addition to updating the passed density arrays, this routine also updates
    * shared operator state within `cElectron_Operators`, including:
    *  - Real-space orbitals (`psi_r`)
    *  - Hamiltonian-applied orbitals (`Hpsi`)
    *
    * No eigenvalue diagonalization, orbital rotation, or occupation update is
    * performed. Occupations are treated as fixed input data.
    *
    * Intended usage:
    *  - Outer SCF iterations where densities and potentials must be rebuilt
    *  - Energy evaluations consistent with the current self-consistent Hamiltonian
    *  - Situations where updated `Hpsi` is required for subsequent operations
    *
    * @note This routine differs from `energy0()` in that it rebuilds densities
    *       and SCF potentials rather than reusing a fixed Hamiltonian.
    *
    * @note Smearing, free-energy minimization, and occupation relaxation are not
    *       performed here, even if fractional occupations are present.
    *
    * @return Total Kohn–Sham energy evaluated after rebuilding the SCF potential.
    */
   double energy() 
   {
      myelectron->run(psi1, rho1, dng1, rho1_all, occ1);
      E[0] = (myelectron->energy(psi1, rho1, dng1, rho1_all, occ1) + myewald->energy());
      return E[0];
   }


   /***********************************************
    *                                             *
    *                 energy0                     *
    *                                             *
    ***********************************************/
   /**
    * @brief Evaluate the total Kohn–Sham energy using a fixed SCF potential.
    *
    * This routine computes the total Kohn–Sham energy for the current orbitals
    * `psi1` **without rebuilding densities or SCF potentials**.
    *
    * Specifically, it:
    *  - Applies the Hamiltonian corresponding to the *current* SCF potential
    *    to the orbitals via `cElectron_Operators::run0()`
    *  - Evaluates the electronic energy using the existing densities
    *    (`rho1`, `dng1`, `rho1_all`) and occupations (`occ1`)
    *  - Adds the ion–ion (Ewald) contribution
    *
    * No density update, SCF potential construction, diagonalization, or
    * occupation update is performed.
    *
    * Intended usage:
    *  - Fixed-potential energy evaluation during inner orbital minimization
    *    (e.g. Grassmann or Stiefel manifold optimization)
    *  - Line searches, trial steps, or diagnostics where rebuilding the
    *    SCF potential would be incorrect or too expensive
    *
    * @note This routine assumes that `rho1`, `dng1`, `rho1_all`, and the SCF
    *       potentials are already consistent with the current outer SCF state.
    *
    * @note Occupations (`occ1`) are treated as fixed input data. No smearing,
    *       free-energy minimization, or occupation relaxation occurs here.
    *
    * @note This routine updates shared operator state within `cElectron_Operators`,
    *       including the real-space orbitals (`psi_r`) and Hamiltonian-applied
    *       orbitals (`Hpsi`) corresponding to `psi1`.
    *
    * @return Total Kohn–Sham energy evaluated at fixed density, potential,
    *         and occupations.
    */
   double energy0() 
   {
      myelectron->run0(psi1); // updates psi_r and Hpsi only
      E[0] = (myelectron->energy(psi1, rho1, dng1, rho1_all, occ1) + myewald->energy());
      return E[0];
   }
 
   /***********************************************
    *                                             *
    *                 psi2_energy                 *
    *                                             *
    ***********************************************/
   /**
    * @brief Evaluate the Kohn–Sham total energy for trial orbitals `psi2`,
    *        rebuilding electronic densities but without diagonalization
    *        or occupation updates.
    *
    * This routine computes the Kohn–Sham total energy associated with the
    * trial orbital set `psi2` by explicitly rebuilding the electronic
    * densities from `psi2`.
    *
    * The function:
    *  - Applies the electronic Hamiltonian to `psi2`
    *  - Builds charge and auxiliary densities (`rho2`, `dng2`, `rho2_all`)
    *  - Evaluates the electronic energy functional using these densities
    *  - Adds the ion–ion (Ewald) energy contribution
    *
    * This routine deliberately does **not**:
    *  - Diagonalize the Kohn–Sham Hamiltonian
    *  - Compute eigenvalues
    *  - Use or update orbital occupations
    *  - Perform smearing or free-energy (Mermin) minimization
    *  - Perform SCF density mixing
    *
    * The returned energy corresponds to a fixed-occupation, zero-temperature
    * Kohn–Sham total energy evaluated self-consistently with respect to the
    * density generated from `psi2`.
    *
    * Typical use cases include:
    *  - Energy evaluation during orbital optimization steps
    *  - Line searches where density relaxation is required but spectral
    *    information is unnecessary
    *  - Intermediate energy checks between full SCF synchronization points
    *
    * @note This routine updates `rho2`, `dng2`, and `rho2_all` as side effects.
    *
    * @note In addition to updating `rho2`, `dng2`, and `rho2_all`, this routine
    *       also updates shared operator state within `cElectron_Operators`,
    *       including the real-space orbitals (`psi_r`) and Hamiltonian-applied
    *       orbitals (`Hpsi`) corresponding to `psi2`.
    *
    * @return Kohn–Sham total energy (electronic + ion–ion) for `psi2`.
    */
   double psi2_energy() 
   {
      myelectron->run(psi2, rho2, dng2, rho2_all);
      E[0] = (myelectron->energy(psi2, rho2, dng2, rho2_all) + myewald->energy());
      return E[0];
   }

   /***********************************************
    *                                             *
    *                 psi2_energy0                *
    *                                             *
    ***********************************************/
   /**
    * @brief Evaluate the Kohn–Sham total energy for trial orbitals `psi2`
    *        using pre-existing densities.
    *
    * This routine evaluates the Kohn–Sham total energy associated with the
    * trial orbital set `psi2` **without rebuilding electronic densities**.
    *
    * The function:
    *  - Applies the electronic Hamiltonian to `psi2` via `run0`
    *  - Evaluates the electronic energy functional using the current
    *    densities (`rho2`, `dng2`, `rho2_all`)
    *  - Adds the ion–ion (Ewald) energy contribution
    *
    * This routine deliberately does **not**:
    *  - Build or update charge or auxiliary densities
    *  - Diagonalize the Kohn–Sham Hamiltonian
    *  - Use or update orbital occupations
    *  - Perform smearing or free-energy (Mermin) minimization
    *  - Perform SCF density mixing
    *
    * The returned energy corresponds to a fixed-density, zero-temperature
    * Kohn–Sham total energy evaluated at the trial orbitals `psi2`.
    *
    * Typical use cases include:
    *  - Line searches in orbital minimization
    *  - Trial-step energy evaluation in Grassmann or Stiefel optimizers
    *  - Energy-only checks where density updates would be inconsistent
    *
    * @note This routine assumes that `rho2`, `dng2`, and `rho2_all` are already
    *       consistent with the intended evaluation context.
    *
    * @note In addition to returning an energy, this routine updates shared
    *       operator state within `cElectron_Operators`, including the real-space
    *       orbitals (`psi_r`) and Hamiltonian-applied orbitals (`Hpsi`)
    *       corresponding to `psi2`.
    *
    * @return Kohn–Sham total energy (electronic + ion–ion) for `psi2`.
    */
   double psi2_energy0() 
   {
      myelectron->run0(psi2); // updates psi_r and Hpsi only
      E[0] = (myelectron->energy(psi2, rho2, dng2, rho2_all) + myewald->energy());
      return E[0];
   }
 
   /* solid energy and eigenvalues */
   /***********************************************
    *                                             *
    *           energy_eigenvalues                *
    *                                             *
    ***********************************************/
   /**
    * @brief Compute Kohn–Sham total energy and eigenvalues without occupation logic.
    *
    * This routine performs a minimal energy evaluation for the current Kohn–Sham
    * orbitals (`psi1`) and density (`rho1`). It intentionally excludes all
    * occupation-dependent physics.
    *
    * The function:
    *  - Builds charge and auxiliary densities from the current orbitals
    *  - Computes the electronic Kohn–Sham energy
    *  - Adds the ion–ion (Ewald) energy
    *  - Constructs and diagonalizes the Kohn–Sham Hamiltonian to obtain eigenvalues
    *
    * Notably, this routine does **not**:
    *  - Use or update orbital occupations
    *  - Perform smearing or free-energy (Mermin) minimization
    *  - Compute entropy, Fermi levels, or smearing corrections
    *  - Modify orbitals, densities, or SCF history
    *
    * This routine is typically used for:
    *  - Band-structure and eigenvalue diagnostics
    *  - Fixed-orbital energy evaluation
    *  - Algorithms where occupation physics is handled externally or is irrelevant
    *
    * @note This function does **not** perform SCF density mixing, orbital
    *       optimization, or occupation updates.
    *
    * @return Kohn–Sham total energy (electronic + ion–ion), evaluated without
    *         reference to orbital occupations.
    */
   double energy_eigenvalues() 
   {
       myelectron->run(psi1, rho1, dng1, rho1_all);
       E[0] = (myelectron->energy(psi1, rho1, dng1, rho1_all) + myewald->energy());
      
       /* generate eigenvalues */
       myelectron->gen_hml(psi1, hml);
      //mygrid->m_diagonalize(hml, eig);
       mygrid->w_diagonalize(hml, eig);
      
       return E[0];
   }


   /***********************************************
    *                                             *
    *              gen_all_energies               *
    *                                             *
    ***********************************************/
    /**
      * KEYWORDS: fractional, fractional_frozen, occupation_update
      * ...
      */
   /**
    * @brief Evaluate Kohn–Sham energies, eigenvalues, and (optionally) occupations
    *        for the current electronic state.
    *
    * Control flags (key invariants):
    *  - `fractional`          : selects orbital manifold
    *                            (Grassmann if false, Stiefel if true)
    *  - `fractional_frozen`   : controls smearing / free-energy minimization
    *                            (frozen == true ⇒ no smearing, fixed occupations)
    *  - `occupation_update`  : iteration-level control of occupation relaxation
    *                            (consulted only when smearing is active)
    *
    * @invariant Smearing, free-energy minimization, and occupation relaxation
    *            are never active unless (`fractional == true && !fractional_frozen`).
    *
    * This routine performs a complete energy evaluation assuming the Kohn–Sham
    * orbitals (`psi1`) and density (`rho1`) are already consistent with the
    * current Kohn–Sham potential.
    *
    * The function:
    *  - Builds charge and auxiliary densities from the current orbitals and occupations
    *  - Computes all electronic energy contributions (kinetic, Hartree, XC, local and
    *    nonlocal pseudopotential terms)
    *  - Adds ion–ion (Ewald), dispersion, and optional ionic constraint energies
    *  - Constructs and diagonalizes the Kohn–Sham Hamiltonian to obtain eigenvalues
    *
    * Orbital manifold:
    *  - `fractional == false`:
    *      Orbitals represent a Grassmann subspace; orbital rotations and geodesic
    *      minimization are permitted elsewhere.
    *  - `fractional == true`:
    *      Orbitals are distinct eigenstates with individual occupations and therefore
    *      reside on the Stiefel manifold; orbital rotations are not allowed and
    *      diagonalization is required.
    *
    * Fractional occupations and smearing:
    *  - Smearing and free-energy minimization are active **iff**
    *        (`fractional == true && fractional_frozen == false`).
    *  - When smearing is active, occupations may be updated from eigenvalues if
    *        `occupation_update == true`.
    *  - When `fractional_frozen == true`, occupations are held fixed:
    *        no smearing, no entropy term, and no free-energy minimization.
    *
    * In smearing mode, the returned value is the finite-temperature (Mermin)
    * free energy including the smearing correction stored in `E[28]`.
    * Otherwise, the returned value is the fixed-occupation Kohn–Sham total energy.
    *
    * Side effects:
    *  - assumes ψ is the current state; rebuilds ρ and auxiliary densities from ψ and current occupations; evaluates energies and eigenvalues.
    *  - Updates total energy array `E[]` and auxiliary energy array `en[]`
    *  - Updates eigenvalues `eig`
    *  - Optionally updates occupations `occ1`
    *  - Advances the internal fractional-occupation iteration counter
    *
    * @note This function does **not** perform SCF density mixing or orbital
    *       optimization. Those are handled externally.
    *
    * @note Correct SCF behavior requires external coordination of density mixing
    *       and occupation updates; these nonlinear updates should not be aggressive
    *       in the same SCF phase.
    *
    * @return Total energy (Kohn–Sham energy or free energy, depending on mode).
    */

   double gen_all_energies() 
   {
      myelectron->run(psi1, rho1, dng1, rho1_all,occ1);
      myelectron->gen_energies_en(psi1, rho1, dng1, rho1_all, E, en,occ1);
      
      /*  ion-ion energy */
      E[4] = myewald->energy();
      E[0] += E[4];

      /* get contraints energies */
      if (myion->has_ion_bond_constraints()) {
         E[70] = myion->energy_ion_bond_constraints();
         E[0] += E[70];
      }
      if (myion->has_ion_bondings_constraints()) {
         E[71] = myion->energy_ion_bondings_constraints();
         E[0] +=  E[71];
      }

      if (myion->has_ion_disp()) {
         E[33] = myion->disp_energy();
      }

      
      /* generate eigenvalues */
      myelectron->gen_hml(psi1, hml);
      //mygrid->m_diagonalize(hml, eig);
      mygrid->w_diagonalize(hml, eig);
      
      if ((fractional) && (!fractional_frozen))
      {
         //std::cout << "Define occupations, eig=" << eig[0] << " " << eig[1] << " " << eig[2] << " " << eig[3] << " " 
         //                                        << eig[4] << " " << eig[5] << " " << eig[6] << " " << eig[7] << std::endl;
         //std::cout << "Define occupations, fractional_it=" << fractional_it << std::endl;
         if (fractional_it == 0)  // Initialize eig_prev for the first iteration
            std::memcpy(eig_prev,eig,nbrillq*(ne[0]+ne[1])*sizeof(double));
         else             // Smooth eigenvalues in subsequent iterations
            for (size_t i=0; i<nbrillq*(ne[0]+ne[1]); ++i)
               eig_prev[i] = (1.0-fractional_gamma)*eig_prev[i] + fractional_gamma*eig[i];


         if ((fractional_it>0) && (smeartype>=0) && (occupation_update))
         {
            // Define occupations based on smoothed eigenvalues

            double smearcorrection_old = smearcorrection;

            //spin_ensemble == FIXED_MULTIPLICITY; default
            if (!single_mu)
               mygrid->m_0define_occupation(-1.0, false,
                                             multiplicity,
                                             myion->total_zv(),total_charge,
                                             eig_prev,hml,occ2,
                                             smeartype,smearkT,smearfermi,&smearcorrection);
            else
               mygrid->m_0define_occupation_single_mu(-1.0, false,
                                                     myion->total_zv(),total_charge,
                                                     eig_prev,hml,occ2,
                                                     smeartype,smearkT,smearfermi,&smearcorrection);


            // RMSD occupation computation
            rmsd_occupation_prev = rmsd_occupation;
            rmsd_occupation = 0.0;
            for (size_t i=0; i<nbrillq*(ne[0]+ne[1]); ++i)
            {
                double delta_occ = occ2[i] - occ1[i];
                rmsd_occupation += delta_occ * delta_occ;
            }
            //rmsd_occupation = std::sqrt(rmsd_occupation / nbrillq*(ne[0]+ne[1]));
            rmsd_occupation = std::sqrt(rmsd_occupation / (nbrillq * (ne[0] + ne[1])));


            // Adaptive alpha adjustment
            if (fractional_it >= 2) 
            {
               if (rmsd_occupation < fractional_rmsd_threshold)  // Converging well
                  fractional_alpha = std::min(fractional_alpha_max, fractional_alpha * (1.0 + fractional_beta));
               else  // Oscillations or divergence
                  fractional_alpha = std::max(fractional_alpha_min, fractional_alpha * (1.0 - fractional_beta));
            }


            // Update occupations
            for (auto i=0; i<nbrillq*(ne[0]+ne[1]); ++i)
               occ1[i] = (1.0-fractional_alpha)*occ1[i] + fractional_alpha*occ2[i];
            //std::memcpy(occ2,occ1,(ne[0]+ne[1])*sizeof(double));
         }
         else
         {
            smearfermi[0] = 0.0;
            smearfermi[1] = 0.0;
            smearcorrection = 0.0;
            for (auto nbq=0; nbq<nbrillq; ++nbq)
            {
               int ishift = nbq*(ne[0]+ne[1]);
               double *eigk  = eig + ishift;
               double *occ1k = occ1 + ishift;

               // spin-up
               smearfermi[0] +=  mygrid->define_smearfermi(ne[0],eigk,occ1k);
               //smearcorrection +=  mygrid->add_smearcorrection(smeartype,ne[0],eigk,occ1k,smearfermi[0],smearkT);
               double sc_k    = mygrid->add_smearcorrection(smeartype,ne[0],eigk,occ1k,smearfermi[0],smearkT);
               if (ispin==1)
               {
                  //smearcorrection *= 2.0;
                  // restricted → double the *k-point contribution*
                  sc_k *= 2.0;
               }
               else
               {
                  // spin-down
                  smearfermi[1]   +=  mygrid->define_smearfermi(ne[1],eigk+ne[0],occ1k+ne[0]);
                  //smearcorrection +=  mygrid->add_smearcorrection(smeartype,ne[1],eigk+ne[0],occ1k+ne[0],smearfermi[0],smearkT);
                  sc_k += mygrid->add_smearcorrection(smeartype,ne[1],eigk+ne[0],occ1k+ne[0],smearfermi[0],smearkT);
               }
               smearcorrection += sc_k;
            }

         }
         E[28] = smearcorrection;
         E[0]  +=  E[28];
         fractional_it++;
      }


      /* generate dipole */
      //mypsp->mydipole->gen_dipole(rho1);
      
      return E[0];
   }
 
   /* various solid energies */
   double eorbit() { return myelectron->eorbit(psi1); }
   double psi2_eorbit() { return myelectron->eorbit(psi2); }
   double ehartree() { return myelectron->ehartree(dng1); }
   double exc() { return myelectron->exc(rho1_all); }
   double pxc() { return myelectron->pxc(rho1,psi1); }
   double eke() { return myelectron->eke(psi1); }
   double vl_ave() { return myelectron->vl_ave(dng1); }
   double vnl_ave() { return myelectron->vnl_ave(psi1); }
   double eion() {
     double ee = 0.0;
     ee = myewald->energy();
     return ee;
   }
 
   /* solid - generate current hamiltonian */
   void gen_hml() { myelectron->gen_hml(psi1, hml); }

   void gen_vall() { myelectron->gen_vall(); }
   void get_vall(double *vall_out) { myelectron->get_vall(vall_out); }
   void set_vall(const double *vall_in) { myelectron->set_vall(vall_in); }
   void gen_rho1() { myelectron->genrho(psi1,rho1,occ1); }
   void gen_densities1() 
   { 
      myelectron->gen_psi_r(psi1);
      myelectron->gen_densities(rho1,dng1,rho1_all,occ1);
   }
   void gen_scf_potentials_from_rho1() { myelectron->scf_update_from_dn(rho1,dng1,rho1_all);}

 
   /* solid - diagonalize the current hamiltonian */
   void diagonalize() { mygrid->w_diagonalize(hml, eig); }

   void rotate1to2() 
   { 
      int nshift0 = 2*(mygrid->neq[0]+mygrid->neq[1])*mygrid->CGrid::npack1_max();
      int mshift0 = 2*(mygrid->ne[0]*mygrid->ne[0] + mygrid->ne[1]*mygrid->ne[1]);
      double rone[2]  = {1.0,0.0};
      double rzero[2] = {0.0,0.0};
      for (auto nbq=0; nbq<(mygrid->nbrillq); ++nbq)
      {
         double *psi1k = psi1 + nbq*nshift0;
         double *psi2k = psi2 + nbq*nshift0;
         double *hmlk = hml   + nbq*mshift0;
         mygrid->fwf_Multiply(-1,psi1k,hmlk,rone,psi2k,rzero);
      }
   }




 
   /* solid - call phafacs and gen_vl_potential and semicore */
   void phafacs_vl_potential_semicore() 
   {
      mystrfac->phafac();
      myewald->phafac();
      myelectron->gen_vl_potential();
      myelectron->semicore_density_update();
   }

 
   /* apply psi2 = psi1 - dte*Hpsi1 + lmbda*psi1*/
   void sd_update(double dte) 
   {
      /* apply psi2 = psi1 + dte*Hpsi1 */
      myelectron->run(psi1, rho1, dng1, rho1_all);
      
      // myelectron->add_dteHpsi((-dte),psi1,psi2);
      myelectron->add_dteHpsi((dte), psi1, psi2);
      
      /* lagrange multiplier - Expensive */
      mygrid->ggw_lambda(dte, psi1, psi2, lmbda);
      
      /* pointer swap of psi2 and psi1 */
      double *t2 = psi2;
      psi2 = psi1;
      psi1 = t2;
   }
 
   /* apply psi2 = psi1 - dte*Hpsi1 + lmbda*psi1*/
   void sd_update_sic(double dte) 
   {
      /* apply psi2 = psi1 + dte*Hpsi1 */
      myelectron->run(psi1, rho1, dng1, rho1_all);
      
      // myelectron->add_dteHpsi((-dte),psi1,psi2);
      myelectron->add_dteHpsi((dte), psi1, psi2);
      
      /* lagrange multiplier - Expensive */
      //mygrid->ggm_lambda_sic(dte, psi1, psi2, lmbda);
      
      /* pointer swap of psi2 and psi1 */
      double *t2 = psi2;
      psi2 = psi1;
      psi1 = t2;
   }


   /***********************************************
    *                                             *
    *               psi_1_get_Tgradient           *
    *                                             *
    ***********************************************/
   /**
    * Calculates the total energy of a system and computes the gradient of the kinetic energy term
    * with respect to the wavefunction `psi1`.
    *
    * This function evaluates the electronic properties of the system by executing a series of
    * computational steps that embody both electronic energy evaluation and kinetic gradient determination:
    * 
    * Steps involved:
    * 1. Executes initial electronic calculations on the wavefunction (`psi1`) using the `run` method,
    *    which updates the charge density (`rho1`), its derivatives (`dng1`), and the all-electron
    *    charge density (`rho1_all`).
    *    - Note: During this step, the density and Kohn-Sham (KS) potentials are dynamically updated.
    * 
    * 2. Computes the total energy by summing the electronic energy obtained from the `myelectron` object 
    *    and the Ewald energy calculated through the `myewald` object, which accounts for long-range 
    *    electrostatic interactions.
    * 
    * 3. Constructs the Hamiltonian matrix (`hml`) for the system using the current wavefunction configuration, 
    *    which encapsulates contributions from updated potentials.
    * 
    * 4. Determines the gradient of the kinetic energy term relative to `psi1` using the Hamiltonian matrix, 
    *    and deposits these calculated values into the provided gradient vector `G1`.
    *
    * @param G1 A pointer to an array where the calculated kinetic energy gradient values will be stored.
    * @return Returns the total energy of the system, encompassing contributions from both electronic
    *         and Ewald energies.
    */
   double psi_1get_Tgradient(double *G1) 
   {
      double total_energy;
      myelectron->run(psi1, rho1, dng1, rho1_all);
      total_energy = myelectron->energy(psi1, rho1, dng1, rho1_all) + myewald->energy();
      myelectron->gen_hml(psi1, hml);
      myelectron->get_Tgradient(psi1, hml, G1);
     
      return total_energy;
   }

   /***********************************************
    *                                             *
    *              psi_1_get_Tgradient0           *
    *                                             *
    ***********************************************/
   /**
    * Calculates the total energy of a system and computes the gradient of the kinetic energy term
    * with respect to the wavefunction psi1 using a specific initialization routine.
    *
    * This function is similar to psi_1get_Tgradient but utilizes a modified or preliminary setup 
    * step found in the `myelectron->run0` method. This method performs initial computations 
    * without updating the density and the Kohn-Sham (KS) potentials.
    *
    * Detailed Steps:
    * 1. Executes initial electronic calculations on the wavefunction (`psi1`) using the `run0` method.
    *    - Note: The density and KS potentials remain unchanged during this step.
    * 2. Computes the total energy by summing the electronic energy (via `myelectron`) with 
    *    the Ewald energy (`myewald`), reflecting long-range electrostatic interactions.
    * 3. Constructs the Hamiltonian matrix (`hml`) for the system based on the current state of the 
    *    wavefunction.
    * 4. Calculates the gradient of the kinetic energy term relative to `psi1` and populates 
    *    the provided gradient vector `G1` with these values.
    *
    * @param G1 A pointer to an array where the calculated T-gradient values will be stored.
    * @return Returns the total energy of the system, which includes contributions from both electronic 
    *         and Ewald energies.
    *
    * Note: Employing `run0` suggests a specialized context or initial conditions, requiring 
    *       understanding of distinct application scenarios within broader computational workflows.
    */
   double psi_1get_Tgradient0(double *G1) 
   {
      double total_energy;
      myelectron->run0(psi1);
      total_energy = myelectron->energy(psi1, rho1, dng1, rho1_all) + myewald->energy();
      myelectron->gen_hml(psi1, hml);
      myelectron->get_Tgradient(psi1, hml, G1);
     
      return total_energy;
   }


   /***********************************************
    *                                             *
    *             psi_1_get_TSgradient0  (member) *
    *                                             *
    ***********************************************/
   /**
    * @brief Run one SCF step, evaluate the total energy, and compute
    *        the gradient of the electronic entropy functional with
    *        respect to the orbital coefficients.
    *
    * This routine performs the following sequence:
    *
    *  1. **SCF step** (@c Electron::run) — advances the wavefunctions
    *     @c psi1 one step toward the self-consistent solution, updating
    *     @c rho1, @c dng1, and @c rho1_all in place.
    *
    *  2. **Total energy** (@c Electron::energy) — evaluates the
    *     electronic energy of the current wavefunctions and densities
    *     and adds the Ewald (ion-ion) energy from @c myewald->energy().
    *
    *  3. **Hamiltonian** (@c Electron::gen_hmlt) — builds the Kohn-Sham
    *     Hamiltonian @c hml for the current wavefunctions and densities.
    *
    *  4. **Gradient** (@c Electron::get_Tgradient) — computes the
    *     gradient of the electronic free-energy functional with respect
    *     to the orbital coefficients, including the entropy
    *     contribution, and writes it into @p G1.
    *
    * @param[out] G1  Gradient of the free-energy functional with
    *                 respect to the orbital coefficients, in the same
    *                 packed layout as @c psi1.  Overwritten on exit.
    *                 The caller must allocate it to match @c psi1's
    *                 size (@c 2*nn*npack1_max*nbrillq doubles).
    *
    * @return The total energy (electronic + Ewald) evaluated at the
    *         post-SCF-step wavefunctions, in Hartree (or whatever
    *         energy unit @c Electron::energy returns).
    *
    * @note The SCF step in @c Electron::run is **in-place**: after
    *       this call, @c psi1, @c rho1, @c dng1, and @c rho1_all
    *       hold the updated quantities.  If the caller wants the
    *       pre-step state, it must save it before calling.
    * @note The energy returned is evaluated **after** the SCF step,
    *       not at the caller's input wavefunctions.  This matches the
    *       usual line-search pattern: the routine tries a step, then
    *       returns the energy and gradient at the new point so the
    *       caller can accept or reject.
    * @note @c gen_hmlt is called before @c get_Tgradient because
    *       @c get_Tgradient uses @c hml (the Hamiltonian) as an
    *       input.  If a future refactor folds these together, update
    *       the ordering note.
    * @note The name @c psi_1_get_TSgradient refers to the
    *       **T**otal energy plus **S** (entropy) gradient.  The
    *       "T" is not for "kinetic"; the gradient includes the
    *       orbital, potential, and entropic contributions.
    *
    * @see Electron::run
    * @see Electron::energy
    * @see Electron::gen_hmlt
    * @see Electron::get_Tgradient
    * @see Ewald::energy
    */
   double psi_1get_TSgradient(double *G1) 
   {
      double total_energy;
      myelectron->run(psi1, rho1, dng1, rho1_all);
      total_energy = myelectron->energy(psi1, rho1, dng1, rho1_all) + myewald->energy();
      myelectron->gen_hmlt(psi1, hml);
      myelectron->get_Tgradient(psi1, hml, G1);
      
      return total_energy;
   }

 
   /***********************************************
    *                                             *
    *            swap_psi1_psi2     (member)      *
    *                                             *
    ***********************************************/
   void swap_psi1_psi2() {
      /* pointer swap of psi2 and psi1 */
      double *t2 = psi2;
      psi2 = psi1;
      psi1 = t2;
   }
 
   /***********************************************
    *                                             *
    *            rho_error        (member)        *
    *                                             *
    ***********************************************/
   /* calculates the difference squared  error between rho1 and rho2 */
   double rho_error() 
   {
      double x;
      double sumxx = 0.0;
      for (int i=0; i<nfft3d; ++i) 
      {
         x = (rho2[i] - rho1[i]);
         x += (rho2[i+(ispin-1)*nfft3d] - rho1[i+(ispin-1)*nfft3d]);
         sumxx += x * x;
      }
      return mygrid->c3db::parall->SumAll(1,sumxx) * dv;
   }
 
   /***********************************************
    *                                             *
    *            eig_vector       (member)        *
    *                                             *
    ***********************************************/
   std::vector<double> eig_vector() 
   {
      int localsize = nbrillq * (ne[0] + ne[1]);
      int globalsize = mygrid->c3db::parall->np_k() * localsize;
      int totalsize = nbrillouin*(ne[0] + ne[1]);

      std::vector<double> eig_global;
      if (mygrid->c3db::parall->taskid_k() == MASTER)
         eig_global.resize(globalsize);

      mygrid->c3db::parall->Vector_GatherAll(3, localsize, eig, eig_global.data(), MASTER);

      if (mygrid->c3db::parall->taskid_k() == MASTER)
         return std::vector<double>(eig_global.begin(), eig_global.begin() + totalsize);
      else
         return {};
   }
 
   /***********************************************
    *                                             *
    *            psi_1local_force    (member)     *
    *                                             *
    ***********************************************/
   /**
    * @brief Add the local pseudopotential contribution to the ionic
    *        force array.
    *
    * Forwards to @c Electron::vl_force with the packed complex total
    * density @c dng1.  The local pseudopotential is a sum of
    * ion-centered radial functions, so the force is the
    * Hellmann-Feynman derivative of the density with respect to ion
    * positions:
    * @f[
    *    \mathbf{F}_I^{\mathrm{loc}}
    *       = -\int n(\mathbf r)\,\frac{\partial v_l^I(\mathbf r - \mathbf R_I)}
    *                                {\partial \mathbf R_I}\,d\mathbf r
    * @f]
    * evaluated in reciprocal space as the overlap of @c dng1 with
    * the derivative kernel @c dvl[ia] times the appropriate
    * structure factor.
    *
    * @param[in,out] grad_ion  Ionic force array, 3*nion doubles,
    *                          laid out as @c grad_ion[3*ii + u].  On
    *                          entry it holds whatever force
    *                          contributions the caller has already
    *                          accumulated; on exit the local
    *                          pseudopotential piece has been added.
    *
    * @note @c Electron::vl_force accumulates into @p grad_ion; it
    *       does not overwrite.  The order of force assembly does not
    *       matter numerically, but the full chain is typically
    *       (electronic) + (local) + (nonlocal) + (semicore) +
    *       (classical ion-ion) + (dispersion) + (constraints).
    * @note This routine does **not** include the Pulay (basis-set
    *       incompleteness) correction to the local pseudopotential
    *       force.  For plane-wave bases the local Pulay term
    *       vanishes; if a non-plane-wave basis is ever added, the
    *       local force will need a correction here.
    *
    * @see Electron::vl_force
    * @see psi_1nonlocal_force
    */
   void psi_1local_force(double *grad_ion) {
      myelectron->vl_force(dng1, grad_ion);
   }
 

   /***********************************************
    *                                             *
    *            psi_1nonlocal_force  (member)    *
    *                                             *
    ***********************************************/
   /**
    * @brief Add the nonlocal pseudopotential contribution to the
    *        ionic force array.
    *
    * Forwards to @c Electron::vnl_force with the occupied orbitals
    * @c psi1.  The nonlocal pseudopotential force is the
    * Hellmann-Feynman derivative of the projector matrix elements
    * with respect to ion positions:
    * @f[
    *    \mathbf{F}_I^{\mathrm{nl}}
    *       = -2\,\mathrm{Re}\sum_{n\mathbf k} w_{\mathbf k}
    *          f_{n\mathbf k}
    *          \langle \psi_{n\mathbf k} |
    *             \frac{\partial \hat V_{nl}^I}{\partial \mathbf R_I}
    *          | \psi_{n\mathbf k} \rangle
    * @f]
    * evaluated in reciprocal space using the derivative projectors
    * @c dvnl (from the @c .cpp2 stress file) contracted with @c G.
    *
    * @param[in,out] grad_ion  Ionic force array, 3*nion doubles,
    *                          laid out as @c grad_ion[3*ii + u].  On
    *                          entry it holds whatever force
    *                          contributions the caller has already
    *                          accumulated; on exit the nonlocal
    *                          pseudopotential piece has been added.
    *
    * @note @c Electron::vnl_force accumulates into @p grad_ion.
    * @note The nonlocal force has an explicit dependence on the ion
    *       positions through the structure factor
    *       @f$e^{-i\mathbf G\cdot\mathbf R_I}@f$, and an implicit
    *       dependence through the orbitals @c psi1.  For a
    *       converged self-consistent calculation the implicit part
    *       cancels with the corresponding term in the Hamiltonian
    *       (Hellmann-Feynman theorem), so only the explicit part is
    *       needed here.  If the calculation is not SCF-converged, an
    *       additional term proportional to the density residual
    *       would be required.
    * @note @c dvnl is only allocated when the pseudopotential's
    *       stress kernels are loaded (@c has_stress()).  If
    *       @c vnl_force depends on @c dvnl and @c has_stress() is
    *       false, the routine should be a no-op or return zero for
    *       the nonlocal piece; verify against the implementation.
    *
    * @see Electron::vnl_force
    * @see psi_1local_force
    * @see psi_1nonlocal_stress
    */
   void psi_1nonlocal_force(double *grad_ion) {
      myelectron->vnl_force(psi1, grad_ion);
   }


   /***********************************************
    *                                             *
    *            semicore_force    (member)       *
    *                                             *
    ***********************************************/
   /**
    * @brief Add the semicore (nonlinear core correction)
    *        exchange-correlation contribution to the ionic force
    *        array.
    *
    * Forwards to @c Electron::semicore_force.  The semicore density
    * @f$n_{sc}(\mathbf r) = \sum_I n_{sc}^I(\mathbf r - \mathbf R_I)@f$
    * is a sum of ion-centered radial functions, and it enters the
    * exchange-correlation energy through the total density
    * @f$n + n_{sc}@f$.  The force is the Hellmann-Feynman derivative
    * with respect to ion positions:
    * @f[
    *    \mathbf{F}_I^{\mathrm{sc}}
    *       = -\int v_{xc}(n + n_{sc})\,
    *              \frac{\partial n_{sc}^I(\mathbf r - \mathbf R_I)}
    *                   {\partial \mathbf R_I}\,d\mathbf r
    * @f]
    * analogous to @c semicore_xc_fion but evaluated on the ion-
    * centered semicore density rather than the Kohn-Sham density.
    *
    * @param[in,out] grad_ion  Ionic force array, 3*nion doubles,
    *                          laid out as @c grad_ion[3*ii + u].  On
    *                          entry it holds whatever force
    *                          contributions the caller has already
    *                          accumulated; on exit the semicore XC
    *                          piece has been added.
    *
    * @note @c Electron::semicore_force accumulates into @p grad_ion.
    * @note No-op if the pseudopotential has no semicore states
    *       (@c has_semicore() == false), because @c ncore_atom is
    *       null in that case.  The routine should return without
    *       touching @p grad_ion.
    * @note This is the force counterpart of
    *       @c rho_1semicore_stress / @c semicore_xc_euv.  If the
    *       stress piece has been checked against finite differences
    *       but the force has not, verify that the force routine uses
    *       the same sign convention for @f$v_{xc}@f$ — the two should
    *       agree on a strained cell.
    *
    * @see Electron::semicore_force
    * @see CPseudopotential::semicore_xc_fion
    * @see rho_1semicore_stress
    * @see CPseudopotential::semicore_xc_euv
    */
   void semicore_force(double *grad_ion) {
      myelectron->semicore_force(grad_ion);
   }

    
   /*******************************************
    *                                         *
    *     ewald_fion             (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Add the Ewald (long-range ion-ion) contribution to the
    *        ionic force array.
    *
    * Unconditional forwarding wrapper for @c Ewald::force.  Unlike
    * @c ion_fion, this routine does **not** check @c is_periodic():
    * the Ewald force is added regardless of whether the system is
    * treated as periodic by the rest of the code.
    *
    * @param[in,out] grad_ion  Ionic force array, 3*nion doubles,
    *                          laid out as @c grad_ion[3*ii + u].  On
    *                          entry it holds whatever force
    *                          contributions the caller has already
    *                          accumulated; on exit the Ewald piece
    *                          has been added.
    *
    * @note The Ewald force is **added** to @p grad_ion, not assigned
    *       or subtracted.  The caller is responsible for zeroing the
    *       array if only the Ewald piece is wanted.
    * @note Use this routine instead of @c ion_fion when only the
    *       Ewald force is needed (for example, in a diagnostic or a
    *       partial-force calculation).  @c ion_fion also adds the
    *       dispersion and constraint forces and guards the Ewald
    *       call with @c is_periodic().
    *
    * @see Ewald::force
    * @see ion_fion
    * @see ewald_stress
    */
   void ewald_fion(double *grad_ion) { myewald->force(grad_ion); }


   /*******************************************
    *                                         *
    *     ion_fion               (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Assemble the ionic force array from the classical
    *        ion-ion, dispersion, and constraint contributions.
    *
    * The force array @p grad_ion is **accumulated into**, not
    * overwritten.  The three contributions are added in this order:
    *
    *  1. **Ewald** (@c Ewald::force) — periodic long-range ion-ion
    *     Coulomb force.  Applied only when @c myelectron->is_periodic()
    *     returns true; for isolated (aperiodic) systems there is no
    *     periodic image sum to include.
    *
    *  2. **Dispersion** (@c Ion::disp_force) — van der Waals /
    *     dispersion force between ions.  Applied only when the ion
    *     object has dispersion data (@c Ion::has_ion_disp()).
    *
    *  3. **Constraints** (@c Ion::add_contraint_force) — harmonic
    *     restraints, fixed-atom constraints, or similar position-
    *     dependent penalties.  Applied unconditionally, but the
    *     routine is expected to be a no-op when no constraints are
    *     defined.
    *
    * @param[in,out] grad_ion  Ionic force array, 3*nion doubles,
    *                          laid out as @c grad_ion[3*ii + u] for
    *                          ion @c ii and Cartesian direction
    *                          @c u.  On entry it holds whatever
    *                          force contributions the caller has
    *                          already accumulated; on exit the
    *                          classical ion-ion, dispersion, and
    *                          constraint pieces have been added.
    *
    * @note The Ewald contribution is added **only** for periodic
    *       systems.  For isolated molecules the ion-ion Coulomb
    *       force should already have been added by the calling code
    *       (e.g. a direct pair sum in real space); if that's not the
    *       case, the caller must add it explicitly.  Compare with
    *       @c ewald_fion, which adds the Ewald force unconditionally.
    * @note The Ewald, dispersion, and constraint forces are all
    *       **added** to @p grad_ion.  This routine does not zero the
    *       array, and it does not subtract any contribution.  A
    *       caller that wants only one of the three should call the
    *       underlying routine (@c Ewald::force, @c Ion::disp_force,
    *       or @c Ion::add_contraint_force) or @c ewald_fion directly
    *       rather than this wrapper.
    * @note The typo @c add_contraint_force (missing "s" in
    *       "constraint") is preserved from the underlying @c Ion
    *       API.  Do not "fix" it here without also fixing it in the
    *       @c Ion class, or the call will fail to link.
    * @note The order of accumulation does not matter numerically for
    *       a sum, but the order above is documented so that a reader
    *       can trace which routine contributed which part if the
    *       final force looks wrong.
    *
    * @see Ewald::force
    * @see Ion::disp_force
    * @see Ion::add_contraint_force
    * @see ewald_fion
    * @see ewald_stress
    */
   void ion_fion(double *grad_ion) {
      if (myelectron->is_periodic())
         myewald->force(grad_ion);

      if (myion->has_ion_disp())
         myion->disp_force(grad_ion);

      myion->add_contraint_force(grad_ion);
   }


   /*******************************************
    *                                         *
    *     psi_1ke_stress         (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Add the kinetic-energy contribution to the total stress
    *        tensor.
    *
    * Forwarding wrapper for @c KE::ke_euv.  Accumulates the stress
    * arising from the kinetic-energy operator applied to the occupied
    * orbitals, summed over bands and k-points with the appropriate
    * occupation weights, into the caller-owned total stress array.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other
    *                         contributions; on exit the kinetic-energy
    *                         piece has been added.
    *
    * @note The physics lives in @c KE::ke_euv.  For a plane-wave
    *       basis, the kinetic stress has the simple diagonal form
    *       @f[
    *          \sigma_{uv}^{\mathrm{ke}}
    *             = 2\,T\,\delta_{uv}
    *       @f]
    *       where @f$T@f$ is the kinetic energy, because the kinetic
    *       operator carries no explicit position dependence and the
    *       only strain dependence is through the volume.  If the
    *       underlying routine includes nonlocal pseudopotential
    *       kinetic terms or other corrections, the form will be more
    *       general; see the @c KE::ke_euv documentation.
    * @note @c ke_euv performs its own band and k-point reductions.
    *       Do not add an outer @c Vector_SumAll around this call, or
    *       the kinetic piece will be counted multiple times.
    * @note This wrapper keeps the orbital layer (@c psi) independent
    *       of the kinetic-energy operator class, mirroring
    *       @c dng_1coulomb_stress and @c rho_1xc_stress.
    *
    * @see KE::ke_euv
    * @see dng_1coulomb_stress
    * @see rho_1xc_stress
    * @see psi_1nonlocal_stress
    */
   void psi_1ke_stress(double *tstress)
   {
      auto myke = myelectron->get_myke();
      myke->ke_euv(psi1,tstress,occ1);
   }


   /*******************************************
    *                                         *
    *     dng_1local_stress      (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Add the local pseudopotential contribution to the total
    *        stress tensor.
    *
    * Forwards to @c CPseudopotential::v_local_euv with the packed
    * complex total density @c dng1 and the Coulomb kernel @c vc
    * obtained from the Coulomb operator.  The Coulomb kernel
    * @f$v_c(G) = 4\pi/G^2@f$ supplies the @f$1/|G|@f$ weight that the
    * local pseudopotential stress requires; the derivative kernel
    * @c dvl[ia] is used internally by @c v_local_euv.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other
    *                         contributions; on exit the local
    *                         pseudopotential piece has been added.
    *
    * @note The physics lives in @c CPseudopotential::v_local_euv.
    *       For each ion @f$I@f$, it forms
    *       @f[
    *          \tilde n_I(G) = \mathrm{Re}\!\left[
    *             \overline{n(G)}\,e^{-iG\cdot R_I}
    *          \right] \, \frac{\partial v_l^I(G)}{\partial |G|}
    *          \,\frac{1}{|G|}
    *       @f]
    *       and accumulates
    *       @f[
    *          B_{us} = -\frac{\omega}{4\pi}\sum_G \tilde n_G^2 G_u G_s,
    *       @f]
    *       so that the final stress is
    *       @f[
    *          \sigma_{uv}^{\mathrm{loc}}
    *             = -E_{\mathrm{loc}}\,h_{uv}
    *             + \sum_s B_{us}\,h_{sv}
    *       @f]
    *       with @f$E_{\mathrm{loc}}@f$ the local pseudopotential energy
    *       and @f$h_{uv} = \frac{1}{2\pi}u_{uv}@f$ the reciprocal
    *       metric.  (Note the square on @f$\tilde n_G@f$: it comes
    *       from the deliberate use of @c rr_pack_Mul2 in
    *       @c v_local_euv, matching NWChem's @c cpsp_v_local_euv.)
    * @note @c v_local_euv performs its own MPI reductions over the
    *       G-vector set.  Do not add an outer @c Vector_SumAll around
    *       this call, or the local piece will be counted multiple
    *       times.
    * @note @c v_local_euv is a no-op if the stress kernels were not
    *       loaded (@c has_stress() == false); in that case @p tstress
    *       is left unchanged.
    * @note This wrapper keeps the density layer (@c dng) independent
    *       of the pseudopotential class, mirroring
    *       @c psi_1nonlocal_stress.  Note that @c psi_1nonlocal_stress
    *       handles the nonlocal part; this routine handles only the
    *       local part.
    *
    * @see CPseudopotential::v_local_euv
    * @see psi_1nonlocal_stress
    * @see dng_1coulomb_stress
    * @see cCoulomb_Operator::euv
    */
   void dng_1local_stress(double *tstress)
   {
      auto mycoul = myelectron->get_mycoulomb();
      double *vc = mycoul->get_vc();
      mypsp->v_local_euv(dng1,vc,tstress);
   }

   /*******************************************
    *                                         *
    *      psi_1nonlocal_stress  (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Add the nonlocal pseudopotential contribution to the total
    *        stress tensor.
    *
    * The stress has two pieces:
    *
    *  - The explicit strain dependence of the nonlocal projectors,
    *    computed by @c CPseudopotential::v_nonlocal_euv, which
    *    accumulates into @p tstress directly (row-major,
    *    @c tstress[u+3*v]).
    *
    *  - An isotropic correction
    *    @f[
    *       \sigma_{uv}^{\mathrm{iso}} = -E_{nl} \, h_{uv}
    *    @f]
    *    where @f$E_{nl}@f$ is the average nonlocal energy
    *    (@c vnl_ave) and @f$h_{uv} = \frac{1}{2\pi} u_{uv}@f$ is the
    *    reciprocal metric.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other
    *                         contributions; on exit the nonlocal
    *                         pseudopotential piece has been added.
    *
    * @note @c hm is the reciprocal metric, not the identity.  The
    *       isotropic term @f$-E_{nl}\,h_{uv}@f$ is correct for the
    *       same reason as in @c rho_1xc_stress and
    *       @c cCoulomb_Operator::euv: the metric carries the
    *       reciprocal basis, and the textbook @f$\delta_{uv}@f$ form
    *       only applies in Cartesian coordinates.
    * @note @c v_nonlocal_euv already applies the band and k-point
    *       reductions internally.  Do not add an outer
    *       @c Vector_SumAll around this call, or the nonlocal piece
    *       will be counted multiple times.
    * @note If the pseudopotential has no projectors
    *       (@c nprj[ia] == 0 for all @c ia), @c v_nonlocal_euv is a
    *       no-op for the projector sum, but @c vnl_ave is still
    *       expected to return zero.  In that case only the isotropic
    *       correction is skipped trivially.
    *
    * @see CPseudopotential::v_nonlocal_euv
    * @see cCoulomb_Operator::euv
    * @see rho_1xc_stress
    */
   void psi_1nonlocal_stress(double *tstress)
   {
      mypsp->v_nonlocal_euv_2(psi1,tstress,occ1);

      constexpr double pi = units::PI;
      const double scal = 1.0/(2.0*pi);
      double hm[9];
      for (size_t i=0; i<3; ++i)
      for (size_t j=0; j<3; ++j)
         hm[i+3*j] = scal*mygrid->lattice->unitg(i,j);

      const double evnl = this->vnl_ave();

      for (size_t v=0; v<3; ++v)
      for (size_t u=0; u<3; ++u)
      {
         tstress[u+3*v] -= (evnl)*hm[u+3*v];
      }
   }


   /*******************************************
    *                                         *
    *     dng_1coulomb_stress    (member)     *
    *                                         *
    *******************************************/
   /**
    * @brief Add the Coulomb (Hartree) contribution to the total stress
    *        tensor.
    *
    * Forwarding wrapper for @c cCoulomb_Operator::euv.  Accumulates
    * the stress arising from the long-range electron-electron Coulomb
    * interaction, computed in reciprocal space from the total density
    * @c dng1, into the caller-owned total stress array.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other
    *                         contributions; on exit the Coulomb piece
    *                         has been added.
    *
    * @note The physics lives in @c cCoulomb_Operator::euv, which
    *       evaluates
    *       @f[
    *          \sigma_{uv}^{\mathrm{coul}}
    *             = -E_{\mathrm{coul}}\,h_{uv}
    *             + \sum_s B_{us}\,h_{sv}
    *       @f]
    *       where @f$E_{\mathrm{coul}}@f$ is the Hartree energy,
    *       @f$B_{us} = \frac{\omega}{4\pi}\sum_G \tilde n_G^2 G_u G_s@f$
    *       is the reciprocal-space density-weighted tensor, and
    *       @f$h_{uv} = \frac{1}{2\pi}u_{uv}@f$ is the reciprocal
    *       metric.  This wrapper keeps the density layer (@c rho)
    *       independent of the Coulomb operator class.
    * @note @c euv performs its own MPI reduction over the G-vector
    *       set via @c CGrid::rrr_pack_MulDot.  Do not add an outer
    *       @c Vector_SumAll around this call, or the Coulomb piece
    *       will be counted multiple times.
    * @note @c hm in @c cCoulomb_Operator::euv is the reciprocal
    *       metric, not the identity; see the documentation of
    *       @c cCoulomb_Operator::euv for why
    *       @f$-E_{\mathrm{coul}}\,h_{uv}@f$ is correct even though
    *       the textbook form uses @f$\delta_{uv}@f$.
    *
    * @see cCoulomb_Operator::euv
    * @see CGrid::crr_pack_SqrMul2
    * @see CGrid::rrr_pack_MulDot
    */
   void dng_1coulomb_stress(double *tstress)
   {
      auto mycoul = myelectron->get_mycoulomb();
      mycoul->euv(dng1,tstress);
   }


   /*******************************************
    *                                         *
    *        rho_1xc_stress   (member)        *
    *                                         *
    *******************************************/
   /**
    * @brief Add the exchange-correlation contribution to the total
    *        stress tensor.
    *
    * Two pieces are added to @p tstress:
    *
    *  - An isotropic LDA piece built from the difference between the
    *    XC energy density @c exc and the XC potential @c pxc:
    *    @f[
    *       \sigma_{uv}^{\mathrm{LDA}} = (E_{xc} - V_{xc}) \, h_{uv}
    *    @f]
    *    with @f$h_{uv} = \frac{1}{2\pi} u_{uv}@f$ the reciprocal
    *    metric.
    *
    *  - A GGA piece computed by @c XC::v_exc_euv when
    *    @c myxc->gga_on() is true, added to @p tstress element-wise.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other
    *                         contributions; on exit the XC piece has
    *                         been added.
    *
    * @note @c hm is the reciprocal metric, not the identity.  The
    *       isotropic term @f$(E_{xc} - V_{xc})\,h_{uv}@f$ is correct;
    *       the standard textbook form uses @f$\delta_{uv}@f$ only
    *       because it works in Cartesian coordinates where the metric
    *       is the identity.  Here the metric carries the reciprocal
    *       basis, exactly as in @c cCoulomb_Operator::euv.
    * @note When @c myxc->gga_on() is false, only the LDA term is
    *       added; the GGA block is skipped.
    * @note The GGA contribution is accumulated into a temporary
    *       @c tstress2 and then added, so the LDA piece is not
    *       overwritten by @c v_exc_euv.
    *
    * @see Electron::get_myxc
    * @see XC::v_exc_euv
    * @see CPseudopotential::semicore_xc_euv
    */
   void rho_1xc_stress(double *tstress)
   {
      auto myxc = myelectron->get_myxc();
      if (myxc->meta_gga_on())
      {
         myxc->gga_gen_tau(ispin, mygrid->neq, psi1);
         myxc->gga_gen_tau_uv(ispin, mygrid->neq, psi1);
      }

      double exc0 = exc();
      double pxc0 = pxc();

      constexpr double pi     = units::PI;
      double scal = 1.0/(2.0*pi);
      double hm[9];
      for (size_t i=0; i<3; ++i)
      for (size_t j=0; j<3; ++j)
         hm[i+3*j] = scal*mygrid->lattice->unitg(i,j);
   
      
      for (size_t v=0; v<3; ++v)
      for (size_t u=0; u<3; ++u)
      { 
         tstress[u+3*v] = (exc0-pxc0)*hm[u+3*v];
      }  
      

      // gga density part: fn·∂n/∂ε + fdn·∂|∇n|/∂ε
      // and optionally mgga τ part: dfdtau·τ_uv
      if (myxc->gga_on() || myxc->meta_gga_on())
      {
         double tstress2[9] = {0};
         if (myxc->meta_gga_on())
         {
            myxc->gga_gen_tau(ispin, mygrid->neq, psi1);
            myxc->gga_gen_tau_uv(ispin, mygrid->neq, psi1);
         }

         myxc->v_exc_euv(ispin, rho1_all, tstress2);
         for (auto uv=0; uv<9; ++uv)
            tstress[uv] += tstress2[uv];
      }

   }  

   /*******************************************
    *                                         *
    *   rho_1semicore_stress  (member)        *
    *                                         *
    *******************************************/
   /**
    * @brief Add the semicore exchange-correlation contribution to the
    *        total stress tensor.
    *
    * Forwarding wrapper for @c Electron::semicore_xc_stress.  Accumulates
    * the stress arising from the exchange-correlation interaction of the
    * semicore (nonlinear core correction) density with the Kohn-Sham XC
    * potential into the caller-owned total stress array.
    *
    * @param[in,out] tstress  Total 3x3 stress tensor, row-major
    *                         (tstress[u+3*v]).  On entry it holds the
    *                         accumulated stress from other contributions;
    *                         on exit the semicore XC piece has been added.
    *
    * @note No-op if the pseudopotential has no semicore states; @p tstress
    *       is then left unchanged.
    * @note The physics lives in @c Electron::semicore_xc_stress, which in
    *       turn calls @c CPseudopotential::semicore_xc_euv.  This wrapper
    *       keeps the density layer (@c rho) independent of the
    *       pseudopotential class.
    *
    * @see Electron::semicore_xc_stress
    * @see CPseudopotential::semicore_xc_euv
    */
   void rho_1semicore_stress(double *tstress)
   {  
      myelectron->semicore_xc_stress(tstress);                                 
   }  


   /*******************************************
    *                                         *
    *        ewald_stress  (member)           *
    *                                         *
    *******************************************/
    /**
     * @brief Add the Ewald (long-range ion-ion) contribution to the total
     *        stress tensor.
     *
     * Forwarding wrapper for @c Ewald::stress.  Accumulates the stress
     * arising from the periodic Ewald summation of the ion-ion Coulomb
     * interaction into the caller-owned total stress array.
     *
     * @param[in,out] tstress  Total 3x3 stress tensor, row-major
     *                         (tstress[u+3*v]).  On entry it holds the
     *                         accumulated stress from other contributions;
     *                         on exit the Ewald piece has been added.
     *
     * @note The physics lives in @c Ewald::stress, which handles the
     *       reciprocal-space sum, the real-space sum, and the self-energy
     *       correction.  This wrapper keeps the calling layer independent
     *       of the Ewald class.
     * @note The Ewald stress includes both the explicit dependence on the
     *       Ewald parameter and the implicit dependence through the ion
     *       positions.  It does not include the electron-ion or
     *       electron-electron contributions, which are added separately.
     *
     * @see Ewald::stress
     */
   void ewald_stress(double *tstress)
   {  
       myewald->stress(tstress);
   }  
   


   /*******************************************
    *                                         *
    *        print_virtual (member)           *
    *                                         *
    *******************************************/
   std::string print_virtual() 
   {
      std::stringstream stream;
 
      std::ios init(NULL);
      init.copyfmt(stream);
      std::string eoln = "\n";
      int nexall = ne_excited[0] + ne_excited[1];

      for (auto nbq=0; nbq<nbrillouin; ++nbq)
      {
         stream << eoln;
         stream << " Brillouin zone point: " << nbq + 1 << eoln << eoln;
         stream << " virtual orbital energies:" <<  eoln;
         int nn = ne_excited[0] - ne_excited[1];
         double ev = 27.2116;
      
         // Print the first set of excited states in reverse order without symmetry considerations
         for (int i = ne_excited[0]-1; i>=ne_excited[1]; --i) 
            stream << eig1stream(eig_excited[i + nbq*nexall], eig_excited[i + nbq*nexall]*ev);
      
         // Print the second set of excited states in reverse order without symmetry considerations
         for (int i = ne_excited[1]-1; i>=0; --i) 
         {
            stream << eig2stream(
                        eig_excited[i + nn + nbq*nexall], eig_excited[i + nn + nbq*nexall]*ev,
                        eig_excited[i + (ispin - 1) * ne_excited[0] + nbq*nexall],
                        eig_excited[i + (ispin - 1) * ne_excited[0] + nbq*nexall]*ev);
         }
         stream << eoln;
      }

      return stream.str();
   }


   std::string print_filled(const bool oprint) 
   {
      std::stringstream stream;
 
      std::ios init(NULL);
      init.copyfmt(stream);
      std::string eoln = "\n";

      int max_ef_crossings = 0;
      int tot0_ef_crossings = 0;
      int tot1_ef_crossings = 0;
      int tot2_ef_crossings = 0;
      int tot3_ef_crossings = 0;
      int tot4_ef_crossings = 0;
      double wgt_ef_crossings = 0.0;
      double wgt_ef_sum       = 0.0;


      for (auto nb=0; nb<nbrillouin; ++nb)
      {
         int nbq = mygrid->ktoindex(nb);
         int pk = mygrid->ktop(nb);

         int n = ne[0] + ne[1];
         double tmpeig[n];
         double tmpocc[n];
         std::memset(tmpeig,0,n*sizeof(double));
         std::memset(tmpocc,0,n*sizeof(double));
         if (pk==mygrid->c3db::parall->taskid_k())
         {
            std::memcpy(tmpeig,eig+nbq*n,n*sizeof(double));
            if (occ1) std::memcpy(tmpocc,occ1+nbq*n,n*sizeof(double));
         }
         mygrid->c3db::parall->Vector_SumAll(3,n,tmpeig);
         mygrid->c3db::parall->Vector_SumAll(3,n,tmpocc);
         //std::memcpy(tmpeig,eig+nbq*n,n*sizeof(double));

         int ef_crossings = 0;
         double occ_tol = 1.0e-3;
         double wgt = mygrid->mybrillouin->weight[nb];

         for (int i = 0; i < n; ++i) 
         {
             if (tmpocc[i] > occ_tol && tmpocc[i] < 1.0 - occ_tol)
             ef_crossings++;
         }
         max_ef_crossings = std::max(max_ef_crossings, ef_crossings);
         wgt_ef_crossings += ef_crossings*wgt;
         wgt_ef_sum       += wgt;
         if (ef_crossings==0) ++tot0_ef_crossings;
         if (ef_crossings==1) ++tot1_ef_crossings;
         if (ef_crossings==2) ++tot2_ef_crossings;
         if (ef_crossings==3) ++tot3_ef_crossings;
         if (ef_crossings>3)  ++tot4_ef_crossings;

         if (oprint)
         {
            stream << eoln;
            stream << eoln;
            stream << mygrid->mybrillouin->print_zone_point(nb);
            stream << eoln;
            stream << " EF_crossings (this k-point): " << ef_crossings << std::endl;
            stream << eoln;
            stream << " orbital energies:" << eoln;
         }
         int nn = ne[0] - ne[1];
         double ev = 27.2116;
         bool not_printed_efup_line = !fractional_frozen;
         bool not_printed_efdn_line = !fractional_frozen;

         //for (int i=0; i<nn; ++i)
         //   os << eig1stream(tmpeig[mysolid.ne[0]-1-i], tmpeig[mysolid.ne[0]-1-i] * ev);

         if (oprint)
         {
            for (int i=0; i<nn; ++i)
            {
               //os << eig1stream(mymolecule.eig[i], mymolecule.eig[i] * ev);
               if (fractional) 
               {
                  if ((not_printed_efup_line) && (tmpeig[i] < smearfermi[0]))
                  {
                     stream << "     ----- EF = " << Efmt(10,3) << smearfermi[0] << " (" << Ffmt(7,3) << smearfermi[0] * ev << " eV) -----" << std::endl;
                     not_printed_efup_line = false;
                  }
                  if ((tmpocc[i] < 1.e-3) && (tmpocc[i]>1.0e-12))
                     stream << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV) occ="
                        << Efmt(9,3) << tmpocc[i] << std::endl;
                  else
                     stream << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV) occ="
                        << Ffmt(5,3) << tmpocc[i] << std::endl;
               }
               else
                  stream << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV)" << std::endl;
            }
            for (int i=0; i<ne[1]; ++i)
            {
                if (fractional)
                {
                   if ((tmpocc[i+nn] < 1.e-3) && (tmpocc[i+nn]>1.0e-12))
                      stream << Efmt(18,7) << eig[i+nn]    << " ("
                         << Ffmt(8,3)  << tmpeig[i+nn]*ev << "eV)  occ="
                         << Efmt(9,3)  << tmpocc[i+nn]   << " ";
                   else
                      stream << Efmt(18,7) << eig[i+nn]    << " ("
                         << Ffmt(8,3)  << tmpeig[i+nn]*ev << "eV)  occ="
                         << Ffmt(5,3)  << tmpocc[i+nn]   << " "
                         << Efmt(18,7) << tmpeig[i+(ispin-1)*ne[0]]    << " ("
                         << Ffmt(8,3)  << tmpeig[i+(ispin-1)*ne[0]]*ev << "eV) occ="
                         << Ffmt(5,3)  << tmpocc[i+(ispin-1)*ne[0]] << std::endl;
      
                   if ((tmpocc[i+(ispin-1)*ne[0]] < 1.e-3) && (tmpocc[i+(ispin-1)*ne[0]]>1.0e-12))
                      stream << Efmt(18,7) << tmpeig[i+(ispin-1)*ne[0]]    << " ("
                         << Ffmt(8,3)  << tmpeig[i+(ispin-1)*ne[0]]*ev << "eV) occ="
                         << Efmt(9,3)  << tmpocc[i + (ispin-1)*ne[0]] << std::endl;
                   else
                      stream << Efmt(18,7) << tmpeig[i+(ispin-1)*ne[0]]    << " ("
                         << Ffmt(8,3)  << tmpeig[i+(ispin-1)*ne[0]]*ev << "eV) occ="
                         << Ffmt(5,3)  << tmpocc[i + (ispin-1)*ne[0]] << std::endl;
                }
                else
                   stream << Efmt(18,7) << tmpeig[i+nn] << " ("
                      << Ffmt(8,3)  << tmpeig[i + nn] * ev << "eV) "
                      << Efmt(18,7) << tmpeig[i+(ispin-1)*ne[0]] << " ("
                      << Ffmt(8,3)  << tmpeig[i+(ispin-1)*ne[0]]*ev << "eV)" << std::endl;
      
            }
            stream << eoln;
         }

      }
      if ((oprint) && (fractional) && (!fractional_frozen))
      {
         stream << " Fractional occupation summary:" << std::endl;
         const int bar_width = 16;   // visually compact
         auto print_bar = [&](int count, int max_count)
         {
            int nbar = (max_count > 0)
                       ? (count * bar_width) / max_count
                       : 0;
            for (int i = 0; i < nbar; ++i) stream << "#";
            for (int i = nbar; i < bar_width; ++i) stream << " ";
         };
         int max_count = std::max({tot0_ef_crossings,
                          tot1_ef_crossings,
                          tot2_ef_crossings,
                          tot3_ef_crossings,
                          tot4_ef_crossings}); 
         stream << "    EF crossings histogram (per k-point):" << std::endl;

         stream << "     0 | ";
         print_bar(tot0_ef_crossings, max_count);
         stream << " (" << tot0_ef_crossings << ")" << std::endl;

         stream << "     1 | ";
         print_bar(tot1_ef_crossings, max_count);
         stream << " (" << tot1_ef_crossings << ")" << std::endl;

         stream << "     2 | ";
         print_bar(tot2_ef_crossings, max_count);
         stream << " (" << tot2_ef_crossings << ")" << std::endl;

         stream << "     3 | ";
         print_bar(tot3_ef_crossings, max_count);
         stream << " (" << tot3_ef_crossings << ")" << std::endl;

         if (tot4_ef_crossings > 0)
         {
            stream << "    4+ | ";
            print_bar(tot4_ef_crossings, max_count);
            stream << " (" << tot4_ef_crossings << ")" << std::endl;
         }
         //stream << "       number k-points with 0 crossings: "<< tot0_ef_crossings << std::endl;
         //stream << "       number k-points with 1 crossings: "<< tot1_ef_crossings << std::endl;
         //stream << "       number k-points with 2 crossings: "<< tot2_ef_crossings << std::endl;
         //stream << "       number k-points with 3 crossings: "<< tot3_ef_crossings << std::endl;
         //if (tot4_ef_crossings>0)
         //   stream << "       number k-points with 4 or more crossings: "<< tot4_ef_crossings << std::endl;

         stream << eoln;
         stream << "    EF crossing summary  "<< std::endl;
         stream << "       max EF crossings at any k-point = "<< max_ef_crossings;
         if (max_ef_crossings==0) stream << " (Insulator / large-gap semiconductor)";
         if (max_ef_crossings==1) stream << " (simple metal)";
         if ((max_ef_crossings==2) || (max_ef_crossings==3))  stream << " (multiple bands near EF / degeneracy / smearing / complex FS)";
         if (max_ef_crossings>3) stream << " (large smearing / EF bracket too wide)";
         stream << std::endl;
         if (wgt_ef_sum > 0.0)
            stream << "       average EF crossings (k-weighted) = "
                   << wgt_ef_crossings / wgt_ef_sum << std::endl;
         else
            stream << "       average EF crossings           = undefined" << std::endl;
         stream << eoln;
      }

      return stream.str();

   }


 

 
   friend std::ostream &operator<<(std::ostream &os, const Solid &mysolid) 
   {
      /* using old style c++ formatting */
      std::ios init(NULL);
      init.copyfmt(os);
      std::string eoln = "\n";
      os << "     =============  energy results (Solid object)  =============" << eoln;
      os << eoln << eoln;
     
      os << std::fixed << " number of electrons: spin up= " << std::setw(11)
         << std::setprecision(5) << mysolid.en[0]
         << "  down= " << std::setw(11) << std::setprecision(5)
         << mysolid.en[mysolid.ispin - 1] << " (real space)";
      os << eoln << eoln;
      os << eoln;
      if ((mysolid.fractional) && (!mysolid.fractional_frozen))
      {
         //double free_energy = mysolid.E[0]+mysolid.E[28];
         double free_energy = mysolid.E[0];
         double total_e = mysolid.E[0]-mysolid.E[28];
         os << ionstream(" free energy         : ", free_energy,free_energy/mysolid.myion->nion);
         os << ionstream(" smearing energy     : ", mysolid.E[28],mysolid.E[28]/mysolid.myion->nion);
         os << eoln;
         os << ionstream(" total     energy    : ", total_e,total_e/mysolid.myion->nion);
      }
      else
      {
         os << ionstream(" total     energy    : ", mysolid.E[0],mysolid.E[0]/mysolid.myion->nion);
      }
      os << elcstream(" total orbital energy: ", mysolid.E[1],mysolid.E[1]/mysolid.neall);
      os << elcstream(" hartree energy      : ", mysolid.E[2],mysolid.E[2]/mysolid.neall);
      os << elcstream(" exc-corr energy     : ", mysolid.E[3],mysolid.E[3]/mysolid.neall);

      os << ionstream(" ion-ion energy      : ", mysolid.E[4], mysolid.E[4]/mysolid.myion->nion);
     
      os << eoln;
      os << elcstream(" kinetic (planewave) : ", mysolid.E[5],mysolid.E[5]/mysolid.neall);
      os << elcstream(" V_local (planewave) : ", mysolid.E[6],mysolid.E[6]/mysolid.neall);
      os << elcstream(" V_nl    (planewave) : ", mysolid.E[7],mysolid.E[7]/mysolid.neall);
      os << elcstream(" V_Coul  (planewave) : ", mysolid.E[8],mysolid.E[8]/mysolid.neall);
      os << elcstream(" V_xc    (planewave) : ", mysolid.E[9],mysolid.E[9]/mysolid.neall);


      //if (mysolid.myelectron->is_v_apc_on())
      //   os << ionstream(" K.S. V_APC energy   : ",mysolid.E[52],mysolid.E[52]/mysolid.myion->nion);
      os << " Virial Coefficient  : " << std::setw(19) << std::setprecision(10)
         << (mysolid.E[9]+mysolid.E[8]+mysolid.E[7]+mysolid.E[6])/mysolid.E[5] << std::endl;

      if (mysolid.myion->disp_on)
      {
         os << std::endl;
         os << " Dispersion energy   : "
            << Efmt(19,10) << mysolid.E[33] << std::endl;
      }

      if ((mysolid.fractional) && (!mysolid.fractional_frozen))
      {        
         os << std::endl;
         double ev = 27.2116;
         if (mysolid.ispin==1)
            os << " Fermi energy        : "
               << Efmt(19,10) << mysolid.smearfermi[0] << " (" << Ffmt(8,3) << mysolid.smearfermi[0]*ev << " eV)" << std::endl;
         else     
            os << "  Fermi energy = "
               << Efmt(19,10) << mysolid.smearfermi[0] << " (" << Ffmt(8,3) << mysolid.smearfermi[0]*ev << " eV)"
               << Efmt(19,10) << mysolid.smearfermi[1] << " (" << Ffmt(8,3) << mysolid.smearfermi[1]*ev << " eV)" << std::endl;
      }  


      if (mysolid.myion->has_ion_constraints())
      {
         os << std::endl;
         if (mysolid.myion->has_ion_bond_constraints())
            os << " spring bond         : " << Efmt(19,10) << mysolid.E[70] << " ("
                                             << Efmt(15,5)  << mysolid.E[70]/mysolid.myion->nion << " /ion)" << std::endl;
         if (mysolid.myion->has_ion_bondings_constraints())
            os << " spring bondings     : " << Efmt(19,10) << mysolid.E[71] << " ("
                                            << Efmt(15,5)  << mysolid.E[71]/mysolid.myion->nion << " /ion)" << std::endl;
      }

      /*
      for (auto nb=0; nb<mysolid.nbrillouin; ++nb)
      {
         int nbq = mysolid.mygrid->ktoindex(nb);
         int pk = mysolid.mygrid->ktop(nb);
       
         int n = mysolid.ne[0] + mysolid.ne[1];
         double tmpeig[n];
         double tmpocc[n];
         std::memset(tmpeig,0,n*sizeof(double));
         std::memset(tmpocc,0,n*sizeof(double));
         if (pk==mysolid.mygrid->c3db::parall->taskid_k())
         {
            std::memcpy(tmpeig,mysolid.eig+nbq*n,n*sizeof(double));
            if ( mysolid.occ1) std::memcpy(tmpocc,mysolid.occ1+nbq*n,n*sizeof(double));
         }
         //mysolid.mygrid->c3db::parall->Vector_SumAll(3,n,tmpeig);
         //mysolid.mygrid->c3db::parall->Vector_SumAll(3,n,tmpocc);
         //std::memcpy(tmpeig,mysolid.eig+nbq*n,n*sizeof(double));

         os << eoln;
         os << eoln;
         os << mysolid.mygrid->mybrillouin->print_zone_point(nb);
         os << eoln;
         os << " orbital energies:" << eoln;
         int nn = mysolid.ne[0] - mysolid.ne[1];
         double ev = 27.2116;

         //for (int i=0; i<nn; ++i)
         //   os << eig1stream(tmpeig[mysolid.ne[0]-1-i], tmpeig[mysolid.ne[0]-1-i] * ev);

         for (int i=0; i<nn; ++i)
         {
            //os << eig1stream(mymolecule.eig[i], mymolecule.eig[i] * ev);
            if (mysolid.fractional)
            {
               if ((tmpocc[i] < 1.e-3) && (tmpocc[i]>1.0e-12))
                  os << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV) occ="
                     << Efmt(9,3) << tmpocc[i] << std::endl;
               else
                  os << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV) occ="
                     << Ffmt(5,3) << tmpocc[i] << std::endl;
            }
            else
               os << Efmt(18,7) << tmpeig[i] << " (" << Ffmt(8,3) << tmpeig[i] * ev << "eV)" << std::endl;
         }
         for (int i=0; i<mysolid.ne[1]; ++i)
         {
             if (mysolid.fractional)
             {
                if ((tmpocc[i+nn] < 1.e-3) && (tmpocc[i+nn]>1.0e-12))
                   os << Efmt(18,7) << mysolid.eig[i+nn]    << " ("
                      << Ffmt(8,3)  << mysolid.eig[i+nn]*ev << "eV)  occ="
                      << Efmt(9,3)  << mysolid.occ1[i+nn]   << " ";
                else
                   os << Efmt(18,7) << mysolid.eig[i+nn]    << " ("
                      << Ffmt(8,3)  << mysolid.eig[i+nn]*ev << "eV)  occ="
                      << Ffmt(5,3)  << mysolid.occ1[i+nn]   << " "
                      << Efmt(18,7) << mysolid.eig[i+(mysolid.ispin-1)*mysolid.ne[0]]    << " ("
                      << Ffmt(8,3)  << mysolid.eig[i+(mysolid.ispin-1)*mysolid.ne[0]]*ev << "eV) occ="
                      << Ffmt(5,3)  << mysolid.occ1[i+(mysolid.ispin-1)*mysolid.ne[0]] << std::endl;
      
                if ((tmpocc[i+(mysolid.ispin-1)*mysolid.ne[0]] < 1.e-3) && (tmpocc[i+(mysolid.ispin-1)*mysolid.ne[0]]>1.0e-12))
                   os << Efmt(18,7) << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]    << " ("
                      << Ffmt(8,3)  << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]*ev << "eV) occ="
                      << Efmt(9,3)  << tmpocc[i + (mysolid.ispin-1)*mysolid.ne[0]] << std::endl;
                else
                   os << Efmt(18,7) << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]    << " ("
                      << Ffmt(8,3)  << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]*ev << "eV) occ="
                      << Ffmt(5,3)  << tmpocc[i + (mysolid.ispin-1)*mysolid.ne[0]] << std::endl;
             }
             else
                os << Efmt(18,7) << tmpeig[i+nn] << " ("
                   << Ffmt(8,3)  << tmpeig[i + nn] * ev << "eV) "
                   << Efmt(18,7) << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]] << " ("
                   << Ffmt(8,3)  << tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]*ev << "eV)" << std::endl;
      
         }
         os << eoln;

      //      os << eig2stream(tmpeig[i+nn], 
      //                       tmpeig[i+nn]*ev,
      //                       tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]],
      //                       tmpeig[i+(mysolid.ispin-1)*mysolid.ne[0]]*ev);
      //   os << eoln;
      }
    */
     
      // write dipoles
      //os << mysolid.mypsp->mydipole->shortprint_dipole();
     
      os.copyfmt(init);
     
      return os;
   }
};

} // namespace pwdft

#endif
