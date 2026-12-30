
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <string>
#include <iomanip>

//
//#include "iofmt.hpp"
#include "Parallel.hpp"
#include "Control2.hpp"
#include "Lattice.hpp"
#include "Ion.hpp"
#include "util_date.hpp"
#include "util_cell.hpp"
#include "mpi.h"

//#include "lattice_minimizer.hpp"
#include "lattice_common.hpp"
#include "atom_minimizer.hpp"
#include "alternating_optimizer.hpp"
//#include "combined_optimizer.hpp"

//#include "gdevice.hpp"




#include "json.hpp"
using json = nlohmann::json;


namespace pwdft {


using minimizer_function = electronic_minimizer;



/*******************************************
 *                                         *
 *           adjust_ions                   *
 *                                         *
 *******************************************/
/**
 * @brief Converts atomic positions (rion) from real coordinates (based on original unita) 
 *        to fractional coordinates (using unita2), and then back to real coordinates 
 *        (based on the modified unita2).
 * 
 * This process ensures that the atomic positions are consistent with the updated lattice 
 * parameters (unita2), while maintaining the fixed fractional coordinates.
 * 
 * @param nion The number of atoms (N).
 * @param rion The array of real atomic positions (3*N elements, modified in place).
 * @param unita The original (unmodified) 3x3 lattice matrix (used for R -> F conversion).
 * @param unita2 The modified 3x3 lattice matrix (used for F -> R conversion).
 * @return bool True if the transformation was successful (i.e., the lattice matrix was non-singular), false otherwise.
 */
static bool adjust_ions(int nion, double *rion, double *unita, double *unita2)
{
   // We use 9-element arrays for consistency with the input format (flat array)
   double a[9];
   double b[9];

   // --- 1. Convert from real coordinates (unita) to fractional coordinates (b) ---
   // Copy unita (original) into a[9]
   std::memcpy(a, unita, 9*sizeof(double));
   std::cout << "a=" << a[0] << " " 
                     << a[1] << " " 
                     << a[2] << " " 
                     << a[3] << " " 
                     << a[4] << " " 
                     << a[5] << " " 
                     << a[6] << " " 
                     << a[7] << " " 
                     << a[8] << std::endl;

   // Calculate cofactor minors (b[0] to b[8] are cofactors, not the inverse directly)
   // This logic is derived from the determinant formula based on a[0]...a[8].
   // (a[i][j] -> a[3*i + j])
   b[0] = a[4]*a[8] - a[5]*a[7];
   b[1] = a[5]*a[6] - a[3]*a[8];
   b[2] = a[3]*a[7] - a[4]*a[6];
   b[3] = a[7]*a[2] - a[8]*a[1];
   b[4] = a[8]*a[0] - a[6]*a[2];
   b[5] = a[6]*a[1] - a[7]*a[0];
   b[6] = a[1]*a[5] - a[2]*a[4];
   b[7] = a[2]*a[3] - a[0]*a[5];
   b[8] = a[0]*a[4] - a[1]*a[3];

   std::cout << "b=" << b[0] << " " 
                     << b[1] << " " 
                     << b[2] << " " 
                     << b[3] << " " 
                     << b[4] << " " 
                     << b[5] << " " 
                     << b[6] << " " 
                     << b[7] << " " 
                     << b[8] << std::endl;

   // Calculate Volume = det(A)
   double volume = a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
   std::cout << "volume=" << volume << std::endl;

   // Handle singular matrix
   if (std::abs(volume) < 1e-12) 
      return false; 

   // Scale b to be the inverse matrix (B = adj(A) / det(A))
   for (int i = 0; i<9; ++i) 
      b[i] /= volume;

   // Perform transformation (Real -> Fractional)
   for (int ii=0; ii<nion; ++ii)
   {
      double tionx = rion[3*ii];
      double tiony = rion[3*ii+1];
      double tionz = rion[3*ii+2];
      rion[3*ii]   = b[0]*tionx
                   + b[1]*tiony
                   + b[2]*tionz;
      rion[3*ii+1] = b[3]*tionx
                   + b[4]*tiony
                   + b[5]*tionz;
      rion[3*ii+2] = b[6]*tionx
                   + b[7]*tiony
                   + b[8]*tionz;
   }

   // --- Copy unita2 (Modified) ---
   std::memcpy(a,unita2,9*sizeof(double));

   // Perform transformation (Fractional -> Real)
   for (int ii=0; ii<nion; ++ii)
   {
      double tion1 = rion[3*ii];
      double tion2 = rion[3*ii+1];
      double tion3 = rion[3*ii+2];
      rion[3*ii]   = a[0]*tion1
                   + a[3]*tion2
                   + a[6]*tion3;
      rion[3*ii+1] = a[1]*tion1
                   + a[4]*tion2
                   + a[7]*tion3;
      rion[3*ii+2] = a[2]*tion1
                   + a[5]*tion2
                   + a[8]*tion3;
   }

   return true;
}




/*******************************************
 *                                         *
 *       delta_lattice_component           *
 *                                         *
 *******************************************/
/**
 * Adjusts ONE specific component (j) of the iv-th lattice vector (a_iv)
 * by 'factor'.
 * 
 * NOTE: This operation DOES NOT perform a full vector scaling. It is a
 * non-physical, targeted component override. The function *requires* the
 * subsequent atomic coordinate adjustment (like 'adjust_ions' in Fortran) 
 * to maintain the fixed fractional coordinate constraint.
 *
 * @param rtdbstring The JSON database string (input/output).
 * @param iv The lattice vector index (0, 1, or 2).
 * @param jv The specific component index (0, 1, or 2) to override.
 * @param delta The new value for the component (e.g., a_ij' = old_a_ij + delta).
 * @return bool Success status.
 */
static bool delta_lattice_component(std::string& rtdbstring, int iv, int jv, double delta)
{
   json j;
   try { j = json::parse(rtdbstring); }
   catch (const json::exception&) { return false; }

   const std::string geomname =
       (j.contains("geometry") && j["geometry"].is_string())
           ? j["geometry"].get<std::string>()
           : "geometry";

   if (!j.contains("geometries") ||
       !j["geometries"].is_object() ||
       !j["geometries"].contains(geomname))
      return false;

   auto& geom = j["geometries"][geomname];


   if (!geom.contains("unita") || !geom["unita"].is_array() ||
       geom["unita"].size() != 9)
      return false;

   // 1. Read the original 9 components into a C-style array
   double original_unita[9];
   for (int i=0; i<9; ++i) original_unita[i] = geom["unita"][i].get<double>();


   // 2. Perform the targeted modification ---
   int flat_index = 3 * iv + jv; 
   double new_unita_value = original_unita[flat_index] + delta;

   // 3. Create a modifiable copy of original_unita (new_unita)
   double new_unita[9];
   std::memcpy(new_unita, original_unita, 9*sizeof(double));
   
   // 4. Apply the modification to the copy
   new_unita[flat_index] = new_unita_value;
   for (int i=0; i<9; ++i) geom["unita"][i] = new_unita[i];


   // 5. get the coords from json, then convert to rions
   // The displacement must happen separately (e.g., via the Fortran 'adjust_ions' subroutine).
   // Get necessary data from JSON:
   // Count the number of ions (number of elements in the coords array)
   int nion = geom["nion"];


   // Allocate the C-style array for RION (3*N ions)
   double rions[3*nion];

   // Copy ions from json
   for (int ii=0; ii<nion; ++ii) 
   {
      rions[3*ii]   = (double)geom["coords"][3*ii];
      rions[3*ii+1] = (double)geom["coords"][3*ii + 1];
      rions[3*ii+2] = (double)geom["coords"][3*ii + 2];
   }

   // 6. convert rions to new_unita
   if (!adjust_ions(nion, rions, original_unita, new_unita)) 
   {
      std::cerr << "Error in adjust_ions: Lattice transformation failed (singular matrix)." << std::endl;
      return false;
   }

   // 7. Copy ions back to json (Corrected loop and logic)
   std::vector<double> coords;
   for (auto ii=0; ii<(3*nion); ++ii)
      coords.push_back(rions[ii]);

   geom["coords"] = coords;


   // 8.  Return updated JSON ---
   rtdbstring = j.dump();
   return true;
}



/******************************************
 *                                        *
 *            driver_stress_fd            *
 *                                        *
 ******************************************/
/**
 * @brief Compute the stress tensor by finite differences of the total energy
 *        with respect to the lattice components, and return a result object
 *        with the same schema as compute_egs_values(3, ...).
 *
 * The function:
 *   1. Evaluates the current energy via compute_egs_values(3, ...) — this
 *      also gives the analytic stress, which is used as a reference in the
 *      printout and the JSON (as stress_analytic / stress_sym_analytic),
 *      but the returned "stress" is the FD one.
 *   2. For each lattice component A(i,j), perturbs A(i,j) by ±δ with the
 *      fractional coordinates held fixed (delta_lattice_component), evaluates
 *      the energy, and computes the FD derivative (E+ − E−)/(2δ).
 *   3. Symmetrizes the FD stress (via Ion::symmetrize_stress or the
 *      point-group projection), computes the lstress (lattice-parameter
 *      derivatives), and the transformed stress (sigma).
 *   4. Returns a JSON object with the same keys as compute_egs_values(3, ...):
 *        energy, stress, stress_sym, lstress, transformed_stress
 *      plus diagnostics (fd_stress, fd_delta, analytic stress).
 *
 * The returned "stress" is the FD stress (the drop-in replacement for the
 * analytic stress). The analytic stress is also included for comparison
 * (as stress_analytic / stress_sym_analytic).
 */
int driver_stress_fd(MPI_Comm comm_world0,
                     std::string &rtdbstring,
                     std::ostream &coutput,
                     minimizer_function minimizer)
{
   if (minimizer == nullptr)
   {
      coutput << "driver_stress_fd: null minimizer\n";
      return 1;
   }

   Parallel myparallel(comm_world0);
   const bool master = myparallel.is_master();
   const bool oprint = master;
   std::string tag = "@@";

   // --- Construct the Ion (needs Control2) ---
   Control2 control(myparallel.np(), rtdbstring);
   Ion myion(rtdbstring, control);

   // FD perturbations — quiet by default
   std::ostringstream quiet;
   const bool verbose_fd = false;   // or a control flag
   //const bool verbose_fd = true;   // or a control flag
   std::ostream& fd_out = verbose_fd ? coutput : quiet;


   // --- Parse the RTDB ---
   json rtdbjson = json::parse(rtdbstring);
   const std::string geomname =
       (rtdbjson.contains("geometry") && rtdbjson["geometry"].is_string())
           ? rtdbjson["geometry"].get<std::string>()
           : "geometry";

   if (!rtdbjson.contains("geometries") ||
       !rtdbjson["geometries"].is_object() ||
       !rtdbjson["geometries"].contains(geomname))
   {
      coutput << tag << " driver_stress_fd: geometry not found\n";
      return 1;
   }

   // --- Read unita from the RTDB ---
   const auto& unita_json = rtdbjson.at("geometries").at(geomname).at("unita");
   double unita[9];
   for (int i = 0; i < 9; ++i) unita[i] = unita_json.at(i).get<double>();

   // --- omega = |det(unita)| ---
   auto det3x3 = [](const double A[9]) {
       return A[0]*(A[4]*A[8] - A[5]*A[7])
            - A[3]*(A[1]*A[8] - A[2]*A[7])
            + A[6]*(A[1]*A[5] - A[2]*A[4]);
   };
   const double omega = std::abs(det3x3(unita));

   // --- Evaluate the current energy + analytic stress (as reference) ---
   json analytic_result = compute_egs_values(3, comm_world0, minimizer, rtdbstring, fd_out);
   const double energy = analytic_result.at("energy").get<double>();

   double stress_analytic[9];
   double stress_sym_analytic[9];
   if (analytic_result.contains("stress") && analytic_result["stress"].is_array())
      for (int i=0; i<9; ++i) stress_analytic[i] = analytic_result["stress"][i].get<double>();
   if (analytic_result.contains("stress_sym") && analytic_result["stress_sym"].is_array())
      for (int i=0; i<9; ++i) stress_sym_analytic[i] = analytic_result["stress_sym"][i].get<double>();

   // --- FD over each lattice component A(i,j) ---
   constexpr double fd_delta = 1.0e-3;
   double  fd_stress[9];

   // Per-component FD stress: [energy_index][lattice_index]
   // Energy indices from gen_all_energies:
   //   0:total  2:hartree  3:xc  4:ewald  5:kinetic  6:local  7:nonlocal
   //   1:band (mixed)  8:2*hartree  9:pxc (double-counting) — skip
   constexpr int E_TOTAL   = 0;
   constexpr int E_HARTR   = 2;
   constexpr int E_XC      = 3;
   constexpr int E_EWALD   = 4;
   constexpr int E_KINETIC = 5;
   constexpr int E_LOCAL   = 6;
   constexpr int E_NONLOC  = 7;
   constexpr int N_E       = 8;   // need up to index 7

   double fd_comp[N_E][9] = {{0.0}};

   for (int iv = 0; iv < 3; ++iv)
   for (int jv = 0; jv < 3; ++jv)
   {
      std::string plus_rtdb  = rtdbstring;
      std::string minus_rtdb = rtdbstring;

      if (!delta_lattice_component(plus_rtdb,  iv, jv, +fd_delta) ||
          !delta_lattice_component(minus_rtdb, iv, jv, -fd_delta))
      {
         coutput << tag << " driver_stress_fd: failed to perturb lattice\n";
         return 1;
      }

      json rp = compute_egs_values(-1, comm_world0, minimizer, plus_rtdb,  fd_out);
      json rm = compute_egs_values(-1, comm_world0, minimizer, minus_rtdb, fd_out);

      const double ep = rp.at("energy").get<double>();
      const double em = rm.at("energy").get<double>();
      fd_stress[3*iv + jv] = (ep - em) / (2.0 * fd_delta);

      // Per-component FD — extract whole array once, then index
      if (rp.contains("energies") && rm.contains("energies")) {
         auto ep_e = rp.at("energies").get<std::vector<double>>();
         auto em_e = rm.at("energies").get<std::vector<double>>();
         const int n = std::min((int)ep_e.size(), N_E);
         for (int c = 0; c < n; ++c)
            fd_comp[c][3*iv + jv] = (ep_e[c] - em_e[c]) / (2.0 * fd_delta);
      }
   }

   // --- Symmetrize the FD stress ---
   double fd_stress_sym[9];
   myion.symmetrize_stress(fd_stress, fd_stress_sym);

   // --- lstress from the FD stress_sym ---
   double lstress[6] = {0.0};
   util_cell_lattice_gradient(fd_stress_sym, unita, lstress);

   // --- transformed stress (sigma = -(1/Ω) · fd_stress_sym · unita) ---
   double sigma[9] = {0.0};
   const double scal = -1.0 / omega;
   for (int v=0; v<3; ++v)
   for (int u=0; u<3; ++u) 
   {
      double sum = 0.0;
      for (int s=0; s<3; ++s)
         sum += fd_stress_sym[u + 3*s] * unita[3*s + v];
      sigma[u + 3*v] = scal * sum;
   }

   // --- Write the FD stress into the RTDB ---
   json& band = rtdbjson["band"];
   band["stress"]             = std::vector<double>(fd_stress, fd_stress+9);
   band["stress_sym"]         = std::vector<double>(fd_stress_sym, fd_stress_sym+9);
   band["lstress"]            = std::vector<double>(lstress, lstress + 6);
   band["transformed_stress"] = std::vector<double>(sigma, sigma + 9);
   band["stress_analytic"]     = std::vector<double>(stress_analytic, stress_analytic+9);
   band["stress_sym_analytic"] = std::vector<double>(stress_sym_analytic, stress_sym_analytic+9);
   band["fd_delta"] = fd_delta;


   rtdbstring = rtdbjson.dump();


   // --- Print the FD-vs-analytic comparison ---
   if (oprint)
   {
      auto print_tensor = [&](const char* label, const double* T) {
         coutput << tag << " " << label << ":\n";
         coutput << tag << "   ( "
                 << std::setw(14) << T[0] << " "
                 << std::setw(14) << T[1] << " "
                 << std::setw(14) << T[2] << " )\n";
         coutput << tag << "   ( "
                 << std::setw(14) << T[3] << " "
                 << std::setw(14) << T[4] << " "
                 << std::setw(14) << T[5] << " )\n";
         coutput << tag << "   ( "
                 << std::setw(14) << T[6] << " "
                 << std::setw(14) << T[7] << " "
                 << std::setw(14) << T[8] << " )\n";
      };

      coutput << tag << "==============================================\n"
              << tag << " STRESS FD (replacing analytic stress)\n"
              << tag << "==============================================\n"
              << tag << " Energy = " << std::setprecision(12) << energy << " Ha\n"
              << tag << " fd_delta = " << fd_delta << " bohr\n"
              << tag << " FD stress (sym)     = ("
              << fd_stress_sym[0] << ", " << fd_stress_sym[4] << ", " << fd_stress_sym[8] << ")\n"
              << tag << " Analytic stress (sym) = ("
              << stress_sym_analytic[0] << ", " << stress_sym_analytic[4] << ", " << stress_sym_analytic[8] << ")\n"
              << tag << "==============================================\n";

      print_tensor("FD stress (sym)",     fd_stress_sym);
      print_tensor("FD stress (raw)",     fd_stress);
      print_tensor("Analytic stress_sym", stress_sym_analytic);
      print_tensor("Analytic stress raw", stress_analytic);

      // Per-component FD stress (in Ha/bohr — same units as the analytic
      // stress printed by band_cgsd_energy_stress, "au" label).
      // E[] index → component (from gen_all_energies):
      //   0:total  1:band(mixed)  2:hartree  3:xc  4:ewald
      //   5:kinetic  6:local  7:nonlocal
      const char* fd_labels[8] = { "total", "band (mixed)", "hartree", "xc", "ewald", "kinetic", "local", "nonlocal" };

      coutput << tag << "==============================================\n"
              << tag << " PER-COMPONENT FD STRESS (Ha/bohr)\n"
              << tag << "==============================================\n";

      for (int c=2; c<8; ++c)
      {
         std::string label = "FD " + std::string(fd_labels[c])
                           + " (E[" + std::to_string(c) + "])";
         print_tensor(label.c_str(), fd_comp[c]);
      }

   }

   return 0;
}



} // namespace pwdft
