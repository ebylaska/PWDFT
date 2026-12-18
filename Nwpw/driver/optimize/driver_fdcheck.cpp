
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



enum class RelaxCombinedTask {
    // --- 1. Classical Ground State Structural Modes ---
    GeometryOnly  = 0, // Frozen cell box; adjust inner coordinates
    LatticeOnly   = 1, // Frozen atom coordinates; scale bounding box
    Alternating   = 2, // Co-optimize atoms and bounding box in tandem
    Combined      = 3, // Co-optimize atoms and bounding box in tandem

};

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



/*******************************************
 *                                         *
 *   apply_strain_to_cell_and_coords       *
 *                                         *
 *******************************************/
/**
 * Apply a symmetric 3x3 strain tensor eps to an RTDB geometry:
 *
 *   A' = A * (I + eps)              (unita, row-major)
 *   r'_I = (I + eps) * r_I          (Cartesian coords)
 *
 * The fractional coordinates f_I = A^{-1} r_I are unchanged, so the atoms
 * deform affinely with the cell. This is the correct transformation for
 * a finite-difference stress/strain check of an arbitrary unit cell.
 *
 * eps is a 3x3 matrix stored row-major: eps[3*i + j] = eps_ij.
 * For a symmetric strain, eps[3*i+j] == eps[3*j+i].
 */
static bool apply_strain_to_cell_and_coords(std::string& rtdbstring,
                                            const double eps[9])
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

   // A -> A' = A * (I + eps)
   double A[9], Ap[9];
   for (int i = 0; i < 9; ++i) A[i] = geom["unita"][i].get<double>();

   for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
         Ap[3*i + j] = 0.0;
         for (int k = 0; k < 3; ++k)
            Ap[3*i + j] += A[3*i + k] * ((k == j ? 1.0 : 0.0) + eps[3*k + j]);
      }
   for (int i = 0; i < 9; ++i) geom["unita"][i] = Ap[i];

   // r -> r' = (I + eps) * r
   if (geom.contains("coords") && geom["coords"].is_array())
   {
      auto& coords = geom["coords"];
      const int ncoord = coords.size();
      for (int a = 0; a < ncoord; a += 3)
      {
         const double r[3] = {
            coords[a + 0].get<double>(),
            coords[a + 1].get<double>(),
            coords[a + 2].get<double>()
         };
         double rp[3] = {0.0, 0.0, 0.0};
         for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
               rp[i] += ((i == j ? 1.0 : 0.0) + eps[3*i + j]) * r[j];

         coords[a + 0] = rp[0];
         coords[a + 1] = rp[1];
         coords[a + 2] = rp[2];
      }
   }
}

/*******************************************
 *                                         *
 *          update_unita_frozen            *
 *                                         *
 *******************************************/
/**
 * Initialize or refresh the frozen reference lattice used by NWPW.
 *
 * The routine parses the serialized RTDB, locates the active geometry, and
 * determines the current physical lattice. The geometry lattice is used by
 * default; a valid `nwpw.simulation_cell.unita` takes precedence when present.
 *
 * The current lattice is stored in
 *
 *     nwpw.simulation_cell.unita_frozen
 *
 * if no valid frozen lattice exists. Also, if a frozen lattice is already present,
 * it is replaced only when its relative difference from the current lattice
 * is strictly greater than `lattice_tolerance`. The modified RTDB is then
 * serialized back into `rtdbstring`, including cases where no reset was
 * required.
 *
 * Diagnostic messages are written to `coutput` only when `oprint` is true.
 *
 * @param[in,out] rtdbstring
 *     Serialized RTDB JSON. On successful return, it contains the initialized
 *     or checked `unita_frozen` reference lattice.
 *
 * @param[out] coutput
 *     Stream used for validation errors and lattice-update diagnostics.
 *
 * @param[in] lattice_tolerance
 *     Maximum permitted relative change between the current and frozen
 *     lattices. A negative value is invalid.
 *
 * @param[in] oprint
 *     Enables diagnostic output when true.
 *
 * @return
 *     `true` if the RTDB was parsed and processed successfully; `false` if
 *     the tolerance is invalid, the JSON cannot be parsed, the active
 *     geometry is missing, or the current geometry lattice is invalid.
 *
 * @note
 *     A return value of `true` does not necessarily mean that
 *     `unita_frozen` changed; it also indicates a successful check for which
 *     the existing frozen lattice remained within tolerance.
 */
static bool update_unita_frozen(std::string& rtdbstring, std::ostream& coutput, const double lattice_tolerance, const bool oprint)
{
   //std::cout << "HAS INTO UPDATE_UNITA_FROZEN" << std::endl;
   if (lattice_tolerance < 0.0)
   {
      if (oprint) coutput << "driver_optimizer: negative lattice tolerance\n";
      return false;
   }

   json rtdbjson;

   try
   {
      rtdbjson = json::parse(rtdbstring);
   }
   catch (const json::exception& ex)
   {
      if (oprint) coutput << "driver_optimizer: invalid RTDB JSON: " << ex.what() << '\n';
      return false;
   }

   const std::string geomname =
       (rtdbjson.contains("geometry") &&
        rtdbjson["geometry"].is_string())
           ? rtdbjson["geometry"].get<std::string>()
           : "geometry";

   if (!rtdbjson.contains("geometries") ||
       !rtdbjson["geometries"].is_object() ||
       !rtdbjson["geometries"].contains(geomname))
   {
      if (oprint) coutput << "driver_optimizer: geometry '" << geomname << "' not found\n";
      return false;
   }

   const json& geometry = rtdbjson["geometries"][geomname];

   std::array<double, 9> current_unita{};

   if (!read_unita( geometry.value("unita", json{}), current_unita))
   {
      if (oprint) coutput << "driver_optimizer: invalid current geometry lattice\n";
      return false;
   }

   // If the NWPW simulation-cell lattice exists, use it as the
   //    current physical lattice. This preserves the intended precedence.
   if (rtdbjson.contains("nwpw") &&
       rtdbjson["nwpw"].is_object() &&
       rtdbjson["nwpw"].contains("simulation_cell") &&
       rtdbjson["nwpw"]["simulation_cell"].is_object())
   {
      const json& simulation_cell = rtdbjson["nwpw"]["simulation_cell"];

      std::array<double, 9> simulation_unita{};

      if (read_unita( simulation_cell.value("unita", json{}), simulation_unita))
      {
         current_unita = simulation_unita;
      }
   }

   json& simulation_cell = rtdbjson["nwpw"]["simulation_cell"];

   if (!simulation_cell.is_object())
      simulation_cell = json::object();

   std::array<double, 9> frozen_unita{};

   const bool has_frozen_unita = read_unita(simulation_cell.value("unita_frozen", json{}), frozen_unita);

   if (!has_frozen_unita)
   {
      write_unita(simulation_cell["unita_frozen"], current_unita);
      if (oprint) coutput << "driver_optimizer: initialized unita_frozen\n";
   }
   else
   {
      const double difference = unita_relative_difference(current_unita, frozen_unita);

      if (difference > lattice_tolerance)
      {
         write_unita(simulation_cell["unita_frozen"], current_unita);

         if (oprint) 
            coutput << "driver_optimizer: resetting unita_frozen\n"
                    << "  relative lattice change = "
                    << difference
                    << "\n"
                    << "  tolerance               = "
                    << lattice_tolerance
                    << '\n';
      }
   }

   // Critical: pass the modified RTDB back to the caller/minimizer.
   rtdbstring = rtdbjson.dump();

   return true;
}




/******************************************
 *                                        *
 *            driver_fdcheck              *
 *                                        *
 ******************************************/
/**
 * @brief Common top-level optimization driver.
 *
 * The driver performs shared workflow-level setup and indirectly invokes
 * the selected electronic-structure backend through a function callback.
 *
 * The callback may be:
 *
 *     pspw_minimizer
 *     band_minimizer
 *
 * For unit-cell optimization, the RTDB variable `unita_frozen` stores
 * the reference lattice used to define the fixed numerical grid and
 * plane-wave basis support. The current lattice may change during the
 * optimization, while `unita_frozen` remains fixed for the optimization
 * stage. This prevents repeated grid/basis changes and follows the
 * NWChem-style driver architecture.
 */
int driver_fdcheck(MPI_Comm comm_world0, std::string &rtdbstring, std::ostream &coutput, minimizer_function minimizer)
{
   if (minimizer == nullptr)
   {
      coutput << "driver_optimizer: null minimizer\n";
      return 1;
   }

   Parallel myparallel(comm_world0);

   const bool master = myparallel.is_master();

   // Add unita_frozen in rtdb
   //  - This driver is the unit-cell/geometry optimization path,
   //  - so establish or validate unita_frozen before Control2 reads the RTDB.
   //constexpr double lattice_tolerance = 0.05;
   //constexpr double lattice_tolerance = 0.00;

   //if (!update_unita_frozen(rtdbstring, coutput, lattice_tolerance, master))
   //   return 1;


   Control2 control(myparallel.np(),rtdbstring);

   bool hprint = master && control.print_level("high");
   bool oprint = master && control.print_level("medium");
   bool lprint = master && control.print_level("low");

   // Initialize relax_type to a safe default fallback
   RelaxCombinedTask driver_relax_type = static_cast<RelaxCombinedTask>(control.driver_relax_type());
   //driver_relax_type = static_cast<RelaxCombinedTask>(control.driver_relax_type());

   bool  use_frozen_lattice = control.driver_use_frozen_lattice();
   double lattice_tolerance = control.driver_lattice_tolerance();

   if (!update_unita_frozen(rtdbstring, coutput, lattice_tolerance, master))
   {
      if (master)
         coutput << "driver_optimizer: failed to initialize unita_frozen\n";
      return 1;
   }


   /* reset Parallel base_stdio_print = lprint */
   myparallel.base_stdio_print = lprint;
   std::string tag  = "@@";

   // Fetch the space groupd symmetry if it exists
   SymmetryInfo symmetry_info;
   json parse_json = json::parse(rtdbstring);
   if (parse_json.contains("effective_symmetry"))
   {    
      const json& effective_symmetry = parse_json.at("effective_symmetry");
      symmetry_info.space_group_name = effective_symmetry.value("name", "unknown");
      symmetry_info.type = effective_symmetry.value("type", "unknown");
      symmetry_info.group_order = effective_symmetry.value("order", -1);
      symmetry_info.is_primitive = effective_symmetry.value("primitive", false);
      symmetry_info.ita_number = effective_symmetry.value("ita_number", -1);

      // Read symmetry operations if present.
      if (effective_symmetry.contains("ops") && effective_symmetry["ops"].is_array())
      {
         symmetry_info.ops.reserve(effective_symmetry["ops"].size());
         for (const auto& op : effective_symmetry["ops"])
         {
            FracSymOp s{};
        
            const auto& R = op.at("R");
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    s.R[3*i + j] = R.at(i).at(j).get<double>();
        
            const auto& t = op.at("t");
            for (int i = 0; i < 3; ++i)
                s.t[i] = t.at(i).get<double>();
        
            symmetry_info.ops.push_back(s);
         }
      }
     
      int sgnum = symmetry_info.ita_number;
      if      (sgnum >= 1   && sgnum <= 2)   symmetry_info.system = "triclinic";
      else if (sgnum >= 3   && sgnum <= 15)  symmetry_info.system = "monoclinic";
      else if (sgnum >= 16  && sgnum <= 74)  symmetry_info.system = "orthorhombic";
      else if (sgnum >= 75  && sgnum <= 142) symmetry_info.system = "tetragonal";
      else if (sgnum >= 143 && sgnum <= 167) symmetry_info.system = "trigonal";
      else if (sgnum >= 168 && sgnum <= 194) symmetry_info.system = "hexagonal";
      else if (sgnum >= 195 && sgnum <= 230) symmetry_info.system = "cubic";
      else  symmetry_info.system = "unknown";
   }



   if (oprint) 
   {
      std::ios_base::sync_with_stdio();
      constexpr int width = 78;


      const std::string task = parse_json.contains("current_task") && parse_json["current_task"].is_string()
                             ? parse_json["current_task"].get<std::string>()
                             : std::string{"unknown"};
      const std::string methodname = task.find("band") != std::string::npos ? "band" :
                                     task.find("pspw") != std::string::npos ? "pspw" :
                                     "unknown";

      std::array<int, 3> grid;
      std::array<double, 3> shift{0.0, 0.0, 0.0};
      int  nkpt_eff = 0;
      int  nkpt_orig = 0;
      bool have_mp    = false;
      bool have_shift = false;
      bool have_nkpt = false;
      if (parse_json.contains("nwpw") && parse_json["nwpw"].contains("brillouin_zone"))
      {
         const auto& bz = parse_json["nwpw"]["brillouin_zone"];
         if (bz.contains("monkhorst-pack")
             && bz["monkhorst-pack"].is_array()
             && bz["monkhorst-pack"].size() == 3)
         {
            for (int i = 0; i < 3; ++i)
               grid[i] = bz["monkhorst-pack"][i].get<int>();
            have_mp = true;
         }
         if (bz.contains("monkhorst-pack-shift")
             && bz["monkhorst-pack-shift"].is_array()
             && bz["monkhorst-pack-shift"].size() == 3)
         {
            for (int i = 0; i < 3; ++i)
               shift[i] = bz["monkhorst-pack-shift"][i].get<double>();
            have_shift = true;
         }

         if (bz.contains("num_kpoints_effective") && bz["num_kpoints_effective"].is_number_integer())
            nkpt_eff = bz["num_kpoints_effective"].get<int>();
         if (bz.contains("num_kpoints_original") && bz["num_kpoints_original"].is_number_integer())
            nkpt_orig = bz["num_kpoints_original"].get<int>();
         have_nkpt = (nkpt_eff > 0 || nkpt_orig > 0);
      }

      coutput << '\n'
              << tag << std::string(width, '=') << '\n'
              << tag << "                         PWDFT FDCHECK DRIVER\n"
              << tag << std::string(width, '=') << '\n'
              << tag << '\n'
              << tag << "  Architecture                   : NWChem-style driver dispatch\n"
              << tag << "  Role                           : top-level orchestration layer\n"
              << tag << "  Backend                        : " + methodname + " callback\n" 
              << tag << "  Implementation                 : NorthwestEx C++ driver\n"
              << tag << "  Method                         : Grassmann/Stiefel manifold\n" 
              << tag << std::endl;
      if (have_mp)
      {
         coutput << tag << "  Monkhorst-Pack grid            : " << grid[0] << " x " << grid[1] << " x " << grid[2];
         if (have_shift)
            coutput << "  shift = (" << shift[0] << ", " << shift[1] << ", " << shift[2] << ")";
         coutput << std::endl;
         if (have_nkpt)
         {
            coutput << tag << "  Irreducible k-points           : " << nkpt_eff;
            if (nkpt_orig > 0 && nkpt_orig != nkpt_eff)
               coutput << " (reduced from " << nkpt_orig << " by symmetry)";
            coutput << '\n';
         }
         coutput << tag << std::endl;
      }

      if (symmetry_info.has_symmetry())
      {
         coutput << tag << "  Symmetry information:" << std::endl;
         coutput << tag << "      Space group name           : " << symmetry_info.space_group_name << std::endl;
         coutput << tag << "      Space group number         : " << symmetry_info.ita_number << " (ITC)" <<  std::endl;
         coutput << tag << "      Symmetry type              : " << symmetry_info.type << std::endl;
         coutput << tag << "      Group order                : " << symmetry_info.group_order << std::endl;
         coutput << tag << "      Primitive cell             : " << (symmetry_info.is_primitive ? "true" : "false") << std::endl;
         coutput << tag << "      Crystal system             : " << symmetry_info.system <<std::endl;
         coutput << tag << std::endl;
         // Add more fields if needed
      } 
      else 
      {
         coutput << tag << "  No symmetry information detected." << std::endl;
      }
       
      //coutput << tag << "  Cell optimization      : RTDB unita_frozen reference lattice\n";
      if (driver_relax_type == RelaxCombinedTask::GeometryOnly) coutput << tag << "  Geometry only optimization     : RTDB unita_frozen reference lattice\n";

      //if (driver_relax_type == RelaxCombinedTask::LatticeOnly)  coutput << tag << "  Lattice only optimization      : RTDB unita_frozen reference lattice\n";
      if (driver_relax_type == RelaxCombinedTask::LatticeOnly) coutput << tag << "  Lattice only optimization      : "
                                                                              << (use_frozen_lattice ? "RTDB unita_frozen reference lattice" 
                                                                                                     : "basis rebuilt from current cell at each evaluation") << '\n';

      if (driver_relax_type == RelaxCombinedTask::Alternating)  coutput << tag << "  Alternating Geometry and Cell optimization : "
                                                                               << (use_frozen_lattice ? "RTDB unita_frozen reference lattice"
                                                                                                      : "basis rebuilt from current cell at each evaluation") << '\n';

      if (driver_relax_type == RelaxCombinedTask::Combined)     coutput << tag << "  Combined Geometry and Cell optimization : RTDB unita_frozen reference lattice\n";


      coutput << tag << "  Numerical grid                 : " << (use_frozen_lattice ? "fixed during optimization stage" : "changes during optimization stage") << '\n'
              << tag << "  use_frozen_lattice             : " << (use_frozen_lattice ? "true" : "false") << '\n'
              << tag << "  Lattice tolerance              : " << lattice_tolerance << '\n' 
              << tag << "  Date                           : " << util_date() << '\n'
              << tag << '\n';

      if (use_frozen_lattice)
      {
         coutput << tag << "  The numerical grid and plane-wave basis are established\n"
                 << tag << "  from unita_frozen. As long as the current lattice stays\n"
                 << tag << "  within the lattice tolerance of unita_frozen, the grid\n"
                 << tag << "  and basis remain fixed and the energy surface is smooth\n"
                 << tag << "  in the cell coordinates.\n";
      }
      else
      {
         coutput << tag << "  The numerical grid and plane-wave basis are rebuilt from\n"
                 << tag << "  the current lattice at every energy, force, and stress\n"
                 << tag << "  evaluation. unita_frozen is not read by the energy path.\n";
      }

      coutput << tag << '\n'
              << tag << "  In both modes, unita_frozen is a drift reference. When\n"
              << tag << "  the current lattice differs from unita_frozen by more\n"
              << tag << "  than the lattice tolerance, unita_frozen is reset to the\n"
              << tag << "  current lattice; in the frozen mode this also triggers a\n"
              << tag << "  rebuild of the grid and plane-wave basis.\n"
              << tag << '\n'
              << tag << std::string(width, '-') << '\n';
   }


   // Print the initial geometry and lattice.
   if (oprint)
   {
      constexpr double bohr_to_angstrom_local = 0.529177;

      const std::string geomname =
          (parse_json.contains("geometry") &&
           parse_json["geometry"].is_string())
              ? parse_json["geometry"].get<std::string>()
              : "geometry";

      if (parse_json.contains("geometries") &&
          parse_json["geometries"].is_object() &&
          parse_json["geometries"].contains(geomname))
      {
         const json& geometry = parse_json["geometries"].at(geomname);

         coutput << '\n'
                 << tag << "==============================================\n"
                 << tag << " Initial lattice and geometry\n"
                 << tag << "==============================================\n";

         // --- lattice vectors ---
         std::array<double, 9> unita{};
         if (read_unita(geometry.value("unita", json{}), unita))
         {
            coutput << tag << " Lattice vectors (bohr):\n";
            for (int i = 0; i < 3; ++i)
            {
               coutput << tag << "   a" << (i+1) << " = < "
                       << std::fixed << std::setprecision(6)
                       << std::setw(12) << unita[3*i + 0] << " "
                       << std::setw(12) << unita[3*i + 1] << " "
                       << std::setw(12) << unita[3*i + 2] << " >\n";
            }

            // --- lattice parameters ---
            const TriclinicLattice tl = read_triclinic_lattice(rtdbstring);

            coutput << tag << " Lattice parameters:\n";
            coutput << tag << "   a     = " << std::fixed << std::setprecision(6)
                    << tl.a << " bohr ("
                    << tl.a * bohr_to_angstrom_local << " A)\n";
            coutput << tag << "   b     = " << tl.b << " bohr ("
                    << tl.b * bohr_to_angstrom_local << " A)\n";
            coutput << tag << "   c     = " << tl.c << " bohr ("
                    << tl.c * bohr_to_angstrom_local << " A)\n";
            coutput << tag << "   alpha = " << std::fixed << std::setprecision(4)
                    << tl.alpha_rad * 180.0 / M_PI << " deg\n";
            coutput << tag << "   beta  = "
                    << tl.beta_rad  * 180.0 / M_PI << " deg\n";
            coutput << tag << "   gamma = "
                    << tl.gamma_rad * 180.0 / M_PI << " deg\n";
         }

         // --- atom positions ---
         const bool has_coords =
             geometry.contains("coords") && geometry["coords"].is_array();
         const bool has_symbols =
             geometry.contains("symbols") && geometry["symbols"].is_array();

         if (has_coords && geometry["coords"].size() % 3 == 0)
         {
            const std::size_t n_atoms = geometry["coords"].size() / 3;

            coutput << tag << " Initial atom positions (bohr):\n";
            for (std::size_t i = 0; i < n_atoms; ++i)
            {
               const double x = geometry["coords"][3*i + 0].get<double>();
               const double y = geometry["coords"][3*i + 1].get<double>();
               const double z = geometry["coords"][3*i + 2].get<double>();

               coutput << tag << "   " << std::setw(4) << (i + 1) << " ";

               if (has_symbols && i < geometry["symbols"].size())
                  coutput << std::setw(2) << geometry["symbols"][i].get<std::string>() << " ";

               coutput << "( "
                       << std::fixed << std::setprecision(6)
                       << std::setw(12) << x << " "
                       << std::setw(12) << y << " "
                       << std::setw(12) << z << " )\n";
            }
         }

         coutput << tag << "==============================================\n";
      }
   }

  
   // Common driver-level work goes here.
   //  - For now, if the driver is only dispatching, call the
   //  - selected minimizer directly.
   // Add unita_frozen in rtdb
   // Relative Frobenius-norm tolerance for resetting unita_frozen.
   //  - For an isotropic lattice scaling, 1.0e-2 corresponds approximately
   //  - to a 1% change in the lattice constant.
   if (oprint) coutput << tag <<  "Initial Stress Calculations" << std::endl;
   json result         = compute_egs_values(3,comm_world0,minimizer,rtdbstring, coutput);
   const double energy = result.at("energy").get<double>();
   const json& stress  = result.at("stress");
   const json& lstress = result.at("lstress");
   const json& debug_stress  = result.at("debug_stress");

   if (oprint)
   {
      coutput << std::fixed << std::setprecision(10)
              << tag << "Current energy = " << energy << '\n'
              << tag << "dE/da     = " << lstress.at(0).get<double>() << '\n'
              << tag << "dE/db     = " << lstress.at(1).get<double>() << '\n'
              << tag << "dE/dc     = " << lstress.at(2).get<double>() << '\n'
              << tag << "dE/dalpha = " << lstress.at(3).get<double>() << '\n'
              << tag << "dE/dbeta  = " << lstress.at(4).get<double>() << '\n'
              << tag << "dE/dgamma = " << lstress.at(5).get<double>() << '\n';
   }

   // ---------------------------------------------------------------------
   // Finite-difference check of dE/daij
   // ---------------------------------------------------------------------
   constexpr double fd_delta = 1.0e-3; // this is in bohrs

   json current_json = json::parse(rtdbstring);
   const std::string geomname =
       current_json.contains("geometry") && current_json["geometry"].is_string()
           ? current_json["geometry"].get<std::string>()
           : "geometry";
   const json& unita_json = current_json["geometries"][geomname]["unita"];

   double A0[9];
   for (int i = 0; i < 9; ++i) A0[i] = unita_json[i].get<double>();


   // The analytic dE/daij
   const double analytic_dE[3][3] = {
      {stress.at(0).get<double>(), stress.at(1).get<double>(), stress.at(2).get<double>()},
      {stress.at(3).get<double>(), stress.at(4).get<double>(), stress.at(5).get<double>()},
      {stress.at(6).get<double>(), stress.at(7).get<double>(), stress.at(8).get<double>()}
   };

   const double debug_analytic_dE[3][3] = {
      {debug_stress.at(0).get<double>(), debug_stress.at(1).get<double>(), debug_stress.at(2).get<double>()},
      {debug_stress.at(3).get<double>(), debug_stress.at(4).get<double>(), debug_stress.at(5).get<double>()},
      {debug_stress.at(6).get<double>(), debug_stress.at(7).get<double>(), debug_stress.at(8).get<double>()}
   };

   double fd_dE[3][3] = { {0.0, 0.0, 0.0},
                          {0.0, 0.0, 0.0},
                          {0.0, 0.0, 0.0} };

   double debug_fd_dE[3][3] = { {0.0, 0.0, 0.0},
                                {0.0, 0.0, 0.0},
                                {0.0, 0.0, 0.0} };

   for (int iv=0; iv<3; ++iv)
   for (int jv=0; jv<3; ++jv)
   {
      // Scale lattice vector iv by (1 ± fd_delta)
      std::string plus_rtdb  = rtdbstring;
      std::string minus_rtdb = rtdbstring;
 
      if (!delta_lattice_component(plus_rtdb,  iv, jv, +fd_delta) ||
          !delta_lattice_component(minus_rtdb, iv, jv, -fd_delta))
      {
         if (oprint) coutput << tag << "FD dE/da: failed to scale lattice vector " << iv << " " << jv << '\n';
         return 1;
      }
 
      json rp = compute_egs_values(-1, comm_world0, minimizer, plus_rtdb,  coutput);
      json rm = compute_egs_values(-1, comm_world0, minimizer, minus_rtdb, coutput);
 
      const double ep = rp.at("energy").get<double>();
      const double em = rm.at("energy").get<double>();

 
      // dE/da_iv_jv = (E(a_iv + δ) - E(a_iv - δ)) / (2 δ )
      //const double delta_a = fd_delta * ab[iv];
      fd_dE[iv][jv] = (ep - em) / (2.0 * fd_delta);

      const json& ep_all = rp.at("energies");
      const json& em_all = rm.at("energies");
      double debug_ep0 = ep_all.at(7).get<double>();
      double debug_em0 = em_all.at(7).get<double>();
      debug_fd_dE[iv][jv] = (debug_ep0 - debug_em0) / (2.0 * fd_delta);

      //for (int comp = 0; comp <10; ++comp) 
      //{
      //   ep0_all[comp] = ep_all.at(comp).get<double>();
      //   em0_all[comp] = em_all.at(comp).get<double>();
      //   fd_dE_component[comp][iv][jv] = (ep0_all[comp] - em0_all[comp]) / (2.0 * fd_delta);
      //}
      
      // Index in energies[] → what it is → which stress routine
      //   0 : total energy          (no stress routine — it's the sum)
      //   1 : total orbital energy  (no stress routine)
      //   2 : Hartree (Coulomb)     → dng_1coulomb_stress
      //   3 : XC                    → rho_1xc_stress
      //   4 : ion-ion (Ewald)       → ewald_stress
      //   5 : kinetic               → psi_1ke_stress
      //   6 : V_local               → dng_1local_stress
      //   7 : V_nl                  → psi_1nonlocal_stress
      //   8 : V_Coul                → (part of dng_1coulomb_stress, not separate)
      //   9 : V_xc                  → (part of rho_1xc_stress, not separate)
      //std::string components[10] = {
      //   "total energy",         // 0
      //   "total orbital",        // 1
      //   "Hartree (Coulomb)",    // 2  → coulomb stress
      //   "XC",                   // 3  → xc stress
      //   "ion-ion (Ewald)",      // 4  → ewald stress
      //   "kinetic",              // 5  → kinetic stress
      //   "V_local",              // 6  → local psp stress
      //   "V_nl",                 // 7  → nonlocal psp stress
      //   "V_Coul",               // 8  (inside coulomb stress)
      //   "V_xc"                  // 9  (inside xc stress)
      //};

 
      if (oprint)
      {
         coutput << tag << "FD dE/dA(" << iv << "," << jv << ")"
                 << ": E+ = " << std::setprecision(12) << ep
                 << "  E- = " << em
                 << "  dE/dA(" << iv << "," << jv << ") = " << fd_dE[iv][jv]
                 << "  analytic = " << analytic_dE[iv][jv]
                 << "  diff = " << (fd_dE[iv][jv] - analytic_dE[iv][jv])
                 << '\n';

         coutput << tag << "FD dEnonlocal/dA(" << iv << "," << jv << ")"
                 << ": Enonlocal+ = " << std::setprecision(12) << debug_ep0
                 << "  Enonlocal- = " << debug_em0
                 << "  dEnonlocal/dA(" << iv << "," << jv << ") = " << debug_fd_dE[iv][jv]
                 << "  analytic = " << debug_analytic_dE[iv][jv]
                 << "  diff = " << (debug_fd_dE[iv][jv] - debug_analytic_dE[iv][jv])
                 << '\n';

      }
   }


   return 0;

}


} // namespace pwdft 

