
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <fstream>        // <-- add (for std::ofstream)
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

extern int driver_stress_fd(MPI_Comm, std::string &, std::ostream &, minimizer_function);

static void monkhorst_pack_timereversal_prune(std::vector<std::vector<double>>& ks)
{
   size_t nks = ks.size();
   size_t nks2 = 0;
   std::vector<double> kvector;

   std::vector<std::vector<double>> updated_ks;

   for (size_t i = 0; i < nks - 1; ++i)
   {
      if (ks[i][3] > 0.0)
      {
         for (size_t j = i + 1; j < nks; ++j)
         {
            if (std::abs(ks[i][0] + ks[j][0]) < 1.0e-9 &&
                std::abs(ks[i][1] + ks[j][1]) < 1.0e-9 &&
                std::abs(ks[i][2] + ks[j][2]) < 1.0e-9) {
                double tmp3 = ks[i][3] + ks[j][3];
                ks[i][3] = tmp3;
                ks[j][3] = 0.0;
                break;
            }
         }
      }
   }


   for (size_t i = 0; i < nks; ++i)
   {
      if (std::abs(ks[i][3]) > 1.0e-9)
      {
         kvector = {ks[i][0], ks[i][1], ks[i][2], ks[i][3]};
         updated_ks.push_back(kvector);
         nks2++;
      }
   }

   for (size_t i = 0; i < nks2; ++i)
   {
      //double norm = updated_ks[i][0] + updated_ks[i][1] + updated_ks[i][2];
      //if (norm < 0.0) {
      //  updated_ks[i][0] = -updated_ks[i][0];
      //  updated_ks[i][1] = -updated_ks[i][1];
      //  updated_ks[i][2] = -updated_ks[i][2];
      //}

      double norm2 = updated_ks[i][0]*updated_ks[i][0]
                   + updated_ks[i][1]*updated_ks[i][1]
                   + updated_ks[i][2]*updated_ks[i][2];

      if (norm2 > 0.0)
      {
         if (updated_ks[i][2] < 0.0 ||
            (updated_ks[i][2] == 0.0 && updated_ks[i][1] < 0.0) ||
            (updated_ks[i][2] == 0.0 && updated_ks[i][1] == 0.0 && updated_ks[i][0] < 0.0))
         {
            updated_ks[i][0] = -updated_ks[i][0];
            updated_ks[i][1] = -updated_ks[i][1];
            updated_ks[i][2] = -updated_ks[i][2];
         }
      }
   }

   // Replace the original brillouin_zone with the updated data
   ks = updated_ks; 
}

static void monkhorst_pack_set(const int nx, const int ny, const int nz, std::vector<std::vector<double>>& ks)
{
   int nkx = nx;
   int nky = ny;
   int nkz = nz;
   std::vector<double> kvector;


   bool timereverse = true;
   if (nkx<0)
   {
      nkx = -nkx;
      timereverse = false;
   }
   if (nky<0)
   {
      nky = -nky;
      timereverse = false;
   }
   if (nkz<0)
   {
      nkz = -nkz;
      timereverse = false;
   }

   int num_kvectors = nkx*nky*nkz;
   double weight = 1.0/static_cast<double>(num_kvectors);
   double xxx = 1.0/(2.0*nkx);
   double yyy = 1.0/(2.0*nky);
   double zzz = 1.0/(2.0*nkz);
   for (auto i3=0; i3<nkz; ++i3)
   for (auto i2=0; i2<nky; ++i2)
   for (auto i1=0; i1<nkx; ++i1)
   {
      double xx = 1.0 + 2*i1 - nkx;
      double yy = 1.0 + 2*i2 - nky;
      double zz = 1.0 + 2*i3 - nkz;

      double kx = xx*xxx;
      double ky = yy*yyy;
      double kz = zz*zzz;

      kvector = {kx,ky,kz,weight};
      ks.push_back(kvector);
   }

   if (timereverse)
      monkhorst_pack_timereversal_prune(ks);
}


// 6x6 matrix inversion (Gauss-Jordan with partial pivoting)
static bool invert_6x6(const double A[36], double Ainv[36])
{
   double M[6][12];   // augmented [A | I]
   for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
         M[i][j] = A[6*i + j];
         M[i][6 + j] = (i == j) ? 1.0 : 0.0;
      }
   }
   for (int col = 0; col < 6; ++col) {
      // partial pivoting
      int pivot = col;
      double pivot_abs = std::abs(M[col][col]);
      for (int row = col + 1; row < 6; ++row) {
         if (std::abs(M[row][col]) > pivot_abs) {
            pivot_abs = std::abs(M[row][col]);
            pivot = row;
         }
      }
      if (pivot_abs < 1.0e-14) return false;   // singular
      if (pivot != col) {
         for (int j = 0; j < 12; ++j)
            std::swap(M[col][j], M[pivot][j]);
      }
      const double diag = M[col][col];
      for (int j = 0; j < 12; ++j) M[col][j] /= diag;
      for (int row = 0; row < 6; ++row) {
         if (row == col) continue;
         const double factor = M[row][col];
         for (int j = 0; j < 12; ++j) M[row][j] -= factor * M[col][j];
      }
   }
   for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j)
         Ainv[6*i + j] = M[i][6 + j];
   return true;
}


struct VRHModuli {
   double Bv, Br, B, Gv, Gr, G, E, nu, pugh_ratio, A_U;
};

static VRHModuli calculate_vrh_moduli(const double C_voigt[36])
{
   // Invert the 6x6 C_voigt -> the compliance S
   double S[36];
   if (!invert_6x6(C_voigt, S)) {
      // singular — return zeros or throw
      return VRHModuli{};
   }

   VRHModuli m;
   // Bv = (C00 + C11 + C22 + 2*(C01 + C12 + C02)) / 9
   m.Bv = (C_voigt[0] + C_voigt[7] + C_voigt[14]
         + 2.0*(C_voigt[1] + C_voigt[8] + C_voigt[6])) / 9.0;
   // Gv = (C00 + C11 + C22 - C01 - C12 - C02 + 3*(C33 + C44 + C55)) / 15
   m.Gv = (C_voigt[0] + C_voigt[7] + C_voigt[14]
         - C_voigt[1] - C_voigt[8] - C_voigt[6]
         + 3.0*(C_voigt[21] + C_voigt[28] + C_voigt[35])) / 15.0;
   // Br = 1 / (S00 + S11 + S22 + 2*(S01 + S12 + S02))
   m.Br = 1.0 / (S[0] + S[7] + S[14] + 2.0*(S[1] + S[8] + S[6]));
   // Gr = 15 / (4*(S00 + S11 + S22 - S01 - S12 - S02) + 3*(S33 + S44 + S55))
   m.Gr = 15.0 / (4.0*(S[0] + S[7] + S[14] - S[1] - S[8] - S[6])
                + 3.0*(S[21] + S[28] + S[35]));
   m.B = 0.5*(m.Bv + m.Br);
   m.G = 0.5*(m.Gv + m.Gr);
   m.E = 9.0*m.B*m.G / (3.0*m.B + m.G);
   m.nu = (3.0*m.B - 2.0*m.G) / (2.0*(3.0*m.B + m.G));
   m.pugh_ratio = m.B / m.G;
   m.A_U = 5.0*(m.Gv / m.Gr) + m.Bv / m.Br - 6.0;
   return m;
}

static std::vector<std::string> independent_cij_labels(int space_group_number)
{
   const int n = space_group_number;
   if (n >= 195 && n <= 230) return {"C11", "C12", "C44"};                          // cubic
   if (n >= 168 && n <= 194) return {"C11", "C12", "C13", "C33", "C44"};             // hexagonal
   if (n >= 149 && n <= 167) return {"C11", "C12", "C13", "C14", "C33", "C44"};      // trigonal high
   if (n >= 143 && n <= 148) return {"C11", "C12", "C13", "C14", "C15", "C33", "C44"}; // trigonal low
   if (n >= 89  && n <= 142) return {"C11", "C12", "C13", "C33", "C44", "C66"};      // tetragonal high
   if (n >= 75  && n <= 88)  return {"C11", "C12", "C13", "C16", "C33", "C44", "C66"}; // tetragonal low
   if (n >= 16  && n <= 74)  return {"C11", "C12", "C13", "C22", "C23", "C33",
                                      "C44", "C55", "C66"};                          // orthorhombic
   if (n >= 3   && n <= 15)  return {"C11", "C12", "C13", "C15", "C22", "C23", "C25",
                                      "C33", "C35", "C44", "C46", "C55", "C66"};      // monoclinic
   // triclinic (1-2): all 21
   return {"C11","C12","C13","C14","C15","C16","C22","C23","C24","C25","C26",
           "C33","C34","C35","C36","C44","C45","C46","C55","C56","C66"};
}

static std::string crystal_system_from_space_group_number(int space_group_number)
{
   const int n = space_group_number;
   if (n >= 1   && n <= 2)   return "triclinic";
   if (n >= 3   && n <= 15)  return "monoclinic";
   if (n >= 16  && n <= 74)  return "orthorhombic";
   if (n >= 75  && n <= 142) return "tetragonal";
   if (n >= 143 && n <= 167) return "trigonal";
   if (n >= 168 && n <= 194) return "hexagonal";
   if (n >= 195 && n <= 230) return "cubic";
   return "unknown";
}





// Copy into driver_elastic_strain.cpp (as a static helper, in the anonymous namespace or file scope):
static bool apply_strain_to_cell_and_coords(std::string& rtdbstring, const double eps[9])
{
   json j;
   try { j = json::parse(rtdbstring); }
   catch (const json::exception&) { return false; }

   const std::string geomname =
       (j.contains("geometry") && j["geometry"].is_string())
           ? j["geometry"].get<std::string>()
           : "geometry";

   if (!j.contains("geometries") || !j["geometries"].is_object() ||
       !j["geometries"].contains(geomname))
      return false;

   auto& geom = j["geometries"][geomname];

   if (!geom.contains("unita") || !geom["unita"].is_array() || geom["unita"].size() != 9)
      return false;

   double A[9], Ap[9];
   for (int i = 0; i < 9; ++i) A[i] = geom["unita"][i].get<double>();

   for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
         Ap[3*i + j] = 0.0;
         for (int k = 0; k < 3; ++k)
            Ap[3*i + j] += A[3*i + k] * ((k == j ? 1.0 : 0.0) + eps[3*k + j]);
      }
   for (int i = 0; i < 9; ++i) geom["unita"][i] = Ap[i];

   // r -> r' = (I + eps) r   (for symmetric eps; for fixed-fractional use A (I+eps) A^{-1} r)
   if (geom.contains("coords") && geom["coords"].is_array())
   {
      auto& coords = geom["coords"];
      const int ncoord = coords.size();
      for (int a = 0; a < ncoord; a += 3)
      {
         const double r[3] = {
            coords[a+0].get<double>(),
            coords[a+1].get<double>(),
            coords[a+2].get<double>()
         };
         double rp[3] = {0.0, 0.0, 0.0};
         for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
               rp[i] += ((i == j ? 1.0 : 0.0) + eps[3*i + j]) * r[j];
         coords[a+0] = rp[0];
         coords[a+1] = rp[1];
         coords[a+2] = rp[2];
      }
   }

   rtdbstring = j.dump();
   return true;
}

/******************************************
 *                                        *
 *          convert_to_p1                 *
 *                                        *
 ******************************************/
/**
 * @brief Convert an RTDB string to the P1 symmetry setting with the
 *        full Monkhorst-Pack k-point grid.
 *
 * The finite-difference strain calculation requires a perturbed cell
 * that breaks the crystal symmetry. If the RTDB still carries the
 * original space group (for example @c Fd-3m) and the symmetry-reduced
 * k-point set, the FD stress at the perturbed cell is evaluated with
 * the wrong Brillouin-zone sampling: the irreducible k-point set of
 * the unperturbed cell is no longer valid for the strained cell. This
 * routine returns a copy of the RTDB with the symmetry information
 * reset to P1 (identity operation only) and the k-point list expanded
 * to the full Monkhorst-Pack grid.
 *
 * The conversion touches three places in the JSON RTDB:
 *
 *   - @c effective_symmetry
 *       - @c name and @c true_name      -> "P1"
 *       - @c ita_number                 -> 1
 *       - @c order and @c group_order   -> 1
 *       - @c num_centering              -> 1
 *       - @c primitive                  -> true
 *       - @c type                       -> "space_group"
 *       - @c source                     -> "p1_conversion"
 *       - @c ops                        -> the identity operation only
 *
 *   - @c nwpw.brillouin_zone
 *       - @c kvectors                   -> the full MP grid, with
 *                                          weight 1/Nk on each point
 *       - @c num_kpoints_effective      -> Nk = mp0*mp1*mp2
 *       - @c num_kpoints_original       -> Nk
 *
 *   - @c geometries[geom].symmetry
 *       - @c group_name                 -> "P1"
 *       - @c specified                  -> false
 *
 * The lattice, atomic coordinates, pseudopotentials, cutoffs,
 * tolerances, and all other RTDB data are left unchanged. Only the
 * symmetry metadata and the k-point list are modified.
 *
 * The k-point list is generated by enumerating the full MP grid
 * defined by @c nwpw.brillouin_zone.monkhorst-pack and the
 * @c monkhorst-pack-shift, using the same convention as the band
 * driver:
 *
 *     kx = (i + shift_x) / mp0
 *     ky = (j + shift_y) / mp1
 *     kz = (k + shift_z) / mp2
 *
 * with @f$i = 0, \ldots, mp0-1@f$, and similarly for @f$j@f$ and @f$k@f$.
 * Each k-point receives the uniform weight @f$1/N_k@f$.
 *
 * @param[in] rtdbstring
 *     The serialized RTDB JSON. It is passed by value; the input
 *     string is not modified.
 *
 * @return
 *     A serialized RTDB JSON with the P1 symmetry and the full k-point
 *     grid. If @p rtdbstring cannot be parsed, the input string is
 *     returned unchanged. If @c effective_symmetry, @c brillouin_zone,
 *     or @c geometries are missing, the corresponding sections are
 *     left untouched and the rest of the conversion still applies.
 *
 * @pre
 *     @p rtdbstring is a valid JSON object containing the geometry
 *     information expected by the band/pspw drivers.
 *
 * @note
 *     The original symmetry information is not preserved in the
 *     returned RTDB. The caller must keep the original @c rtdbstring
 *     (and the @c Control2 / @c Ion built from it) if the space-group
 *     symmetry is needed later, for example for @c Ion::symmetrize_by_spg.
 *
 * @note
 *     The P1 conversion is intended for the finite-difference strain
 *     loop. The full k-point grid is @f$mp0*mp1*mp2@f$ times larger
 *     than the irreducible set, so the FD cost increases accordingly.
 *
 * @note
 *     This routine does not modify the lattice, atom coordinates,
 *     pseudopotential data, cutoffs, or tolerances. It is a pure
 *     symmetry / k-point conversion.
 *
 * @see driver_elastic_strain
 * @see driver_stress_fd
 */
static std::string convert_to_p1(std::string rtdbstring)
{
   json j;
   try { j = json::parse(rtdbstring); }
   catch (const json::exception&) { return rtdbstring; }   // parse failed — return as-is

   // --- 1. The effective_symmetry -> P1 ---
   if (j.contains("effective_symmetry") && j["effective_symmetry"].is_object())
   {
      json& es = j["effective_symmetry"];

      // The P1: the identity only
      es["name"]         = "P1";
      es["true_name"]    = "P1";
      es["ita_number"]   = 1;
      es["order"]        = 1;
      es["group_order"]  = 1;
      es["num_centering"] = 1;
      es["primitive"]    = true;
      es["primitive_lattice_only"] = false;
      es["type"]         = "space_group";
      es["source"]       = "p1_conversion";
      es["tolerance"]    = 0.01;
      es["translation_type"] = "fractional";

      // The identity operation: R = I, t = 0
      json ops = json::array();
      json op = json::object();
      op["R"] = json::array({
         json::array({1.0, 0.0, 0.0}),
         json::array({0.0, 1.0, 0.0}),
         json::array({0.0, 0.0, 1.0})
      });
      op["t"] = json::array({0.0, 0.0, 0.0});
      ops.push_back(op);
      es["ops"] = ops;
      es["store_ops"] = true;
      es["sym_fingerprint"] = "P1|1|1|prim=1";
   }

   // --- 2. The brillouin_zone -> the full k-point grid ---
   std::string kpoint_symmetry = "auto";
   if (j.contains("nwpw") && j["nwpw"].is_object() &&
       j["nwpw"].contains("brillouin_zone") &&
       j["nwpw"]["brillouin_zone"].is_object() &&
       j["nwpw"]["brillouin_zone"].contains("kpoint-symmetry") &&
       j["nwpw"]["brillouin_zone"]["kpoint-symmetry"].is_string())
   {
      kpoint_symmetry = j["nwpw"]["brillouin_zone"]["kpoint-symmetry"].get<std::string>();
   }

   //if ((j.contains("nwpw") && j["nwpw"].is_object() &&
   //    j["nwpw"].contains("brillouin_zone") &&
   //    j["nwpw"]["brillouin_zone"].is_object()))
   if (kpoint_symmetry != "none")
   {
      json& bz = j["nwpw"]["brillouin_zone"];

      // The MP grid (the 4x4x4 — from the original)
      int mp[3] = {1, 1, 1};
      if (bz.contains("monkhorst-pack") && bz["monkhorst-pack"].is_array() &&
          bz["monkhorst-pack"].size() == 3)
      {
         for (int i=0; i<3; ++i) mp[i] = bz["monkhorst-pack"][i].get<int>();
      }
      double shift[3] = {0.0, 0.0, 0.0};
      if (bz.contains("monkhorst-pack-shift") && bz["monkhorst-pack-shift"].is_array() &&
          bz["monkhorst-pack-shift"].size() == 3)
      {
         for (int i = 0; i < 3; ++i) shift[i] = bz["monkhorst-pack-shift"][i].get<double>();
      }

      // Build the full grid into a std::vector

      const int nk = mp[0] * mp[1] * mp[2];
      std::vector<std::vector<double>> ks;
      monkhorst_pack_set(mp[0], mp[1], mp[2], ks);

      // Convert to json
      json kvectors = json::array();
      for (const auto& k : ks)
         kvectors.push_back(json::array({k[0], k[1], k[2], k[3]}));

      bz["kvectors"] = kvectors;
      bz["num_kpoints_effective"] = static_cast<int>(ks.size());
      bz["num_kpoints_original"] = nk;
      bz["monkhorst-pack"] = json::array({mp[0], mp[1], mp[2]});
      bz["monkhorst-pack-shift"] = json::array({shift[0], shift[1], shift[2]});
   }

   // --- 3. The symmetry info (the geometry.symmetry) -> P1 ---
   const std::string geomname =
       (j.contains("geometry") && j["geometry"].is_string())
           ? j["geometry"].get<std::string>()
           : "geometry";

   if (j.contains("geometries") && j["geometries"].is_object() &&
       j["geometries"].contains(geomname))
   {
      json& geom = j["geometries"][geomname];
      if (geom.contains("symmetry") && geom["symmetry"].is_object())
      {
         geom["symmetry"]["group_name"] = "P1";
         geom["symmetry"]["specified"] = false;
      }
   }

   return j.dump();
}


/******************************************
 *                                        *
 *        driver_elastic_strain           *
 *                                        *
 ******************************************/
int driver_elastic_strain(MPI_Comm comm_world0,
                          std::string &rtdbstring,
                          std::ostream &coutput,
                          minimizer_function minimizer,
                          double delta_epsilon,
                          bool use_fd_stress,
                          bool elastic_symmetry_on,
                          bool full_9x9,
                          bool relax_ions_in_fd = false)
{
   if (minimizer == nullptr)
   {
      coutput << "driver_elastic_strain: null minimizer\n";
      return 1;
   }

   Parallel myparallel(comm_world0);
   const bool master = myparallel.is_master();
   const bool oprint = master;
   std::string tag = "@@";

   // --- Construct Control2 + Ion (for the symmetry) ---
   Control2 control(myparallel.np(), rtdbstring);
   Ion myion(rtdbstring, control);

   // --- 3. The P1 RTDB (for the FD — the full k-point grid — the no symmetry) ---
   std::string rtdb_p1 = convert_to_p1(rtdbstring);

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
      coutput << tag << " driver_elastic_strain: geometry not found\n";
      return 1;
   }

   const json& geom = rtdbjson["geometries"][geomname];
   if (!geom.contains("unita") || !geom["unita"].is_array() || geom["unita"].size() != 9)
   {
      coutput << tag << " driver_elastic_strain: invalid unita\n";
      return 1;
   }


   double unita[9];
   for (int i = 0; i < 9; ++i) unita[i] = geom["unita"][i].get<double>();

   // --- det / volume ---
   auto det3x3 = [](const double A[9]) {
       return A[0]*(A[4]*A[8] - A[5]*A[7])
            - A[3]*(A[1]*A[8] - A[2]*A[7])
            + A[6]*(A[1]*A[5] - A[2]*A[4]);
   };
   const double V_bohr3 = std::abs(det3x3(unita));

   // --- IO: dump the starting state (before the FD loop) ---
   if (oprint)
   {
      // The effective symmetry (the original — the space group)
      std::string sg_name = myion.symmetry_group_name();
      int sg_number = -1;
      if (rtdbjson.contains("effective_symmetry") &&
          rtdbjson["effective_symmetry"].contains("ita_number"))
         sg_number = rtdbjson["effective_symmetry"]["ita_number"].get<int>();

      coutput << tag << "==============================================\n"
              << tag << " ELASTIC STRAIN CALCULATION\n"
              << tag << "==============================================\n"
              << tag << " delta_epsilon = " << delta_epsilon << "\n"
              << tag << " relax_ions_in_fd = " << (relax_ions_in_fd ? "true" : "false") << "\n"
              << tag << " use_fd_stress = " << (use_fd_stress ? "true" : "false") << "\n"
              << tag << " elastic_symmetry_on = " << (elastic_symmetry_on ? "true" : "false") << "\n"
              << tag << " full_9x9 = " << (full_9x9 ? "true" : "false") << "\n"
              << tag << " space_group = " << sg_name << " (No. " << sg_number << ")\n"
              << tag << " crystal_system = " << crystal_system_from_space_group_number(sg_number) << "\n"
              << tag << " symmetry_nops = " << myion.symmetry_nops() << "\n"
              << tag << " has_symmetry = " << (myion.has_symmetry() ? "true" : "false") << "\n";
      if (relax_ions_in_fd && elastic_symmetry_on)
      {
         coutput << tag << " WARNING: relax_ions_in_fd with elastic_symmetry_on; "
                 << "internal-strain symmetry may not be handled correctly. "
                 << "Consider elastic_symmetry_on = false.\n";
      }

      // The lattice
      coutput << tag << " lattice (bohr):\n";
      for (int i = 0; i < 3; ++i)
         coutput << tag << "   a" << (i+1) << " = < "
                 << std::setw(12) << std::fixed << std::setprecision(6)
                 << unita[3*i + 0] << " "
                 << std::setw(12) << unita[3*i + 1] << " "
                 << std::setw(12) << unita[3*i + 2] << " >\n";
      coutput << tag << " volume = " << V_bohr3 << " bohr^3\n";

      // The k-points (the original — before the P1 conversion)
      if (rtdbjson.contains("nwpw") && rtdbjson["nwpw"].is_object() &&
          rtdbjson["nwpw"].contains("brillouin_zone") &&
          rtdbjson["nwpw"]["brillouin_zone"].is_object())
      {
         const auto& bz = rtdbjson["nwpw"]["brillouin_zone"];
         int nk_eff = -1, nk_orig = -1;
         if (bz.contains("num_kpoints_effective"))
            nk_eff = bz["num_kpoints_effective"].get<int>();
         if (bz.contains("num_kpoints_original"))
            nk_orig = bz["num_kpoints_original"].get<int>();
         coutput << tag << " k-points (original): effective = " << nk_eff
                 << ", original = " << nk_orig << "\n";
         if (bz.contains("monkhorst-pack") && bz["monkhorst-pack"].is_array() &&
             bz["monkhorst-pack"].size() == 3)
            coutput << tag << " monkhorst-pack = "
                    << bz["monkhorst-pack"][0].get<int>() << " "
                    << bz["monkhorst-pack"][1].get<int>() << " "
                    << bz["monkhorst-pack"][2].get<int>() << "\n";
      }

      // The P1 RTDB (the FD — the full k-point grid — the no symmetry)
      json p1json = json::parse(rtdb_p1);
      if (p1json.contains("nwpw") && p1json["nwpw"].is_object() &&
          p1json["nwpw"].contains("brillouin_zone") &&
          p1json["nwpw"]["brillouin_zone"].is_object())
      {
         const auto& bz = p1json["nwpw"]["brillouin_zone"];
         int nk_eff = -1, nk_orig = -1;
         if (bz.contains("num_kpoints_effective"))
            nk_eff = bz["num_kpoints_effective"].get<int>();
         if (bz.contains("num_kpoints_original"))
            nk_orig = bz["num_kpoints_original"].get<int>();
         coutput << tag << " k-points (P1 FD): effective = " << nk_eff
                 << ", original = " << nk_orig << "\n";
      }
      coutput << tag << "==============================================\n";
   }

   // --- Read the symmetry ops (for the later symmetrization) ---
   std::vector<std::array<double, 9>> rotations_frac;
   if (rtdbjson.contains("effective_symmetry") &&
       rtdbjson["effective_symmetry"].contains("ops") &&
       rtdbjson["effective_symmetry"]["ops"].is_array())
   {
      for (const auto& op : rtdbjson["effective_symmetry"]["ops"])
      {
         std::array<double, 9> R{};
         for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
               R[3*i + j] = op["R"][i][j].get<double>();
         rotations_frac.push_back(R);
      }
   }

   // --- The strain components ---
   // 9x9: all (i,j) in {0,1,2}x{0,1,2}  — 9 components (including antisymmetric)
   // 6x6: the 6 symmetric: (0,0),(1,1),(2,2),(1,2),(0,2),(0,1)
   std::vector<std::pair<int,int>> strain_components;
   if (full_9x9)
   {
      for (int i = 0; i < 3; ++i)
         for (int j = 0; j < 3; ++j)
            strain_components.push_back({i, j});
   }
   else
   {
      strain_components.push_back({0, 0});
      strain_components.push_back({1, 1});
      strain_components.push_back({2, 2});
      strain_components.push_back({1, 2});   // yz
      strain_components.push_back({0, 2});   // xz
      strain_components.push_back({0, 1});   // xy
   }
   const int n_strain = static_cast<int>(strain_components.size());

   // --- The second-derivative tensor H_ijkl (9x9x9x9 for 9x9, 3x3x3x3 for 6x6) ---
   // Use a flat 81-element array: H[3*i + j][3*k + l] -> H_flat[(3*i+j)*9 + (3*k+l)]
   std::array<double, 81> H{};
   H.fill(0.0);

   // run the structure again, but with more kpoints. To help initialize the wavefunctions
   json r0 = compute_egs_values(3, comm_world0, minimizer, rtdb_p1, coutput);
   const double e0 = r0.at("energy").get<double>();
   if (oprint)
   {
      std::ios old_state(nullptr);
      old_state.copyfmt(coutput);
      coutput << tag << " initial energy = " << std::setprecision(6) << e0 << std::endl;
      coutput.copyfmt(old_state);
   }

   // --- FD over the strain components ---
   for (int is = 0; is < n_strain; ++is)
   {
      const int si = strain_components[is].first;
      const int sj = strain_components[is].second;

      // Build the +δ and -δ strain matrices
      double eps_plus[9]  = {0.0};
      double eps_minus[9] = {0.0};

      eps_plus [3*si + sj] = +delta_epsilon;
      eps_minus[3*si + sj] = -delta_epsilon;

      // For the 6x6, the off-diagonal strain is symmetric: eps[i,j] = eps[j,i] = ±δ
      if (!full_9x9 && si != sj)
      {
         eps_plus [3*sj + si] = +delta_epsilon;
         eps_minus[3*sj + si] = -delta_epsilon;
      }

      // Apply the strain to the cell + coords (h' = h(I+eps), fixed fractional coords)
      // The plus / minus RTDB — from the P1 (not the original)
      //std::string plus_rtdb  = rtdbstring;
      //std::string minus_rtdb = rtdbstring;
      std::string plus_rtdb  = rtdb_p1;
      std::string minus_rtdb = rtdb_p1;

      if (!apply_strain_to_cell_and_coords(plus_rtdb, eps_plus) ||
          !apply_strain_to_cell_and_coords(minus_rtdb, eps_minus))
      {
         coutput << tag << " driver_elastic_strain: failed to apply strain\n";
         return 1;
      }

      // --- Optional: relax ions at fixed (strained) cell ---
      if (relax_ions_in_fd)
      {
         // Build an AtomContext for the strained, P1 RTDB.
         AtomContext atom_ctx;
         atom_ctx.oprint           = oprint;
         atom_ctx.tag              = tag;
         atom_ctx.max_steps        = 50;          // or control.driver_maxiter()
         atom_ctx.minimum_gradient = 1.0e-4;      // tight: FD stress depends on it
         atom_ctx.initial_step     = 0.1;
         atom_ctx.use_symmetry     = false;        // P1 — no symmetry in strained cell
         atom_ctx.ops              = {};           // empty ops

         if (atom_minimizer(comm_world0, plus_rtdb, coutput, minimizer, atom_ctx) != 0 ||
             atom_minimizer(comm_world0, minus_rtdb, coutput, minimizer, atom_ctx) != 0)
         {
            coutput << tag << " driver_elastic_strain: ion relaxation failed\n";
            return 1;
         }
      }

      // Evaluate the stress (lattice gradient F_im = dE/da_im) at +δ and -δ
      json rp, rm;
      if (use_fd_stress)
      {
         if (driver_stress_fd(comm_world0, plus_rtdb, coutput, minimizer) != 0 ||
             driver_stress_fd(comm_world0, minus_rtdb, coutput, minimizer) != 0)
         {
            coutput << tag << " driver_elastic_strain: FD stress failed\n";
            return 1;
         }
         rp = json::parse(plus_rtdb);
         rm = json::parse(minus_rtdb);
      }
      else
      {
         rp = compute_egs_values(3, comm_world0, minimizer, plus_rtdb, coutput);
         rm = compute_egs_values(3, comm_world0, minimizer, minus_rtdb, coutput);
      }

      // Read the stress (the lattice gradient, in the dE/da convention)
      std::array<double, 9> F_plus{}, F_minus{};
      if (rp.contains("stress") && rp["stress"].is_array())
         for (int i = 0; i < 9; ++i) F_plus[i] = rp["stress"][i].get<double>();
      if (rm.contains("stress") && rm["stress"].is_array())
         for (int i = 0; i < 9; ++i) F_minus[i] = rm["stress"][i].get<double>();

      // Convert F_im -> G_ij = Σ_m a_jm F_im  (F @ lattice.T)
      double G_plus[9], G_minus[9];
      for (int i = 0; i < 3; ++i)
         for (int j = 0; j < 3; ++j)
         {
            double sp = 0.0, sm = 0.0;
            for (int m = 0; m < 3; ++m)
            {
               sp += F_plus [3*i + m] * unita[3*j + m];
               sm += F_minus[3*i + m] * unita[3*j + m];
            }
            G_plus [3*i + j] = sp;
            G_minus[3*i + j] = sm;
         }

      // The second derivative H[(si,sj),(sk,sl)] = (G_plus - G_minus) / (2 δ)
      for (int sk = 0; sk < 3; ++sk)
         for (int sl = 0; sl < 3; ++sl)
         {
            const int row = 3*si + sj;
            const int col = 3*sk + sl;
            H[row*9 + col] = (G_plus[3*sk + sl] - G_minus[3*sk + sl]) / (2.0 * delta_epsilon);
         }
   }

   // --- C_ijkl = H / V (Hartree/bohr^3) -> GPa ---
   constexpr double HARTREE_PER_BOHR3_TO_GPA = 29421.0156965221;
   std::array<double, 81> C_au{};
   for (int i = 0; i < 81; ++i) C_au[i] = H[i] / V_bohr3;

   double C_GPa[81];   // the elastic tensor in GPa (the 9x9 — 81 components)
   for (int idx = 0; idx < 81; ++idx)
      C_GPa[idx] = H[idx] / V_bohr3 * HARTREE_PER_BOHR3_TO_GPA;

   // --- Enforce intrinsic symmetries (minor + major) ---
   // For the 9x9: the minor symmetries H[i,j,k,l] = H[j,i,k,l] = H[i,j,l,k]
   // and the major H[i,j,k,l] = H[k,l,i,j] — the 8-fold average.
   // For the 6x6: the same, applied to the 6 symmetric components.
   // (The antisymmetric block for the 9x9 should be ~0 by the FD — not enforced.)

   // --- Enforce the intrinsic symmetries (the 8-fold minor/major) ---
   myion.enforce_elastic_tensor_symmetries(C_GPa);

   // --- The space-group symmetrization (the rank-4) ---
   if (elastic_symmetry_on && myion.has_symmetry())
   {
      myion.symmetrize_by_spg(C_GPa);
   }

   // ... the symmetrization / the Voigt / the moduli / the .dat / the RTDB write ...
   // Build the 6x6 Voigt (the symmetric strain components)
   // The Voigt mapping: xx=0, yy=1, zz=2, yz=3, xz=4, xy=5
   const int voigt_map[6][2] = { {0,0}, {1,1}, {2,2}, {1,2}, {0,2}, {0,1} };
   double C_voigt[36] = {0.0};
   for (int I=0; I<6; ++I) 
   {
      const int i = voigt_map[I][0], j = voigt_map[I][1];
      for (int J=0; J<6; ++J) 
      {
         const int k = voigt_map[J][0], l = voigt_map[J][1];
         C_voigt[6*I + J] = C_GPa[ (3*i + j)*9 + (3*k + l) ];   // the 9x9 or the 3x3x3x3
      }
   }

   // After the C_voigt is built:
   // --- The .dat write ---
   std::string mineral_prefix = "elastic";
   if (rtdbjson.contains("dbname") && rtdbjson["dbname"].is_string())
      mineral_prefix = rtdbjson["dbname"].get<std::string>();

   std::string sg_name = myion.symmetry_group_name();
   int sg_number = -1;
   if (rtdbjson.contains("effective_symmetry") &&
       rtdbjson["effective_symmetry"].contains("ita_number"))
      sg_number = rtdbjson["effective_symmetry"]["ita_number"].get<int>();

   std::vector<std::string> labels = independent_cij_labels(sg_number);

   std::ofstream dat(mineral_prefix + "_elastic_constants_GPa.dat");
   if (dat.is_open())
   {
      dat << "# mineral = " << mineral_prefix << "\n";
      dat << "# units = GPa\n";
      dat << "# space_group = " << sg_name << "\n";
      dat << "# space_group_number = " << sg_number << "\n";
      dat << "# crystal_system = " << crystal_system_from_space_group_number(sg_number) << "\n";
      dat << "#";
      for (const auto& label : labels)
         dat << " " << label;
      dat << "\n";
      // The VALUES: the C_voigt[6*I + J] for each label
      auto value_from_label = [&](const std::string& label) -> double {
         const int I = label[1] - '1';   // "C11" -> I=0, J=0
         const int J = label[2] - '1';
         return C_voigt[6*I + J];
      };
      for (size_t idx = 0; idx < labels.size(); ++idx) {
         dat << (idx == 0 ? "" : " ")
             << std::fixed << std::setprecision(8)
             << value_from_label(labels[idx]);
      }
      dat << "\n";
      dat.close();
      if (oprint)
         coutput << tag << " Saved elastic constants: " << mineral_prefix
                 << "_elastic_constants_GPa.dat\n";
   }

   // --- Write the results to the RTDB ---
   rtdbjson["elastic"]["C_9x9_GPa"] = std::vector<double>(C_GPa, C_GPa + 81);
   rtdbjson["elastic"]["C_6x6_GPa"] = std::vector<double>(C_voigt, C_voigt + 36);
   rtdbjson["elastic"]["delta_epsilon"] = delta_epsilon;
   rtdbjson["elastic"]["full_9x9"] = full_9x9;
   rtdbstring = rtdbjson.dump();

   // --- Print the summary ---
   if (oprint)
   {
      coutput << tag << "==============================================\n"
              << tag << " ELASTIC STRAIN\n"
              << tag << "==============================================\n"
              << tag << " delta_epsilon = " << delta_epsilon << "\n"
              << tag << " use_fd_stress = " << use_fd_stress << "\n"
              << tag << " full_9x9 = " << full_9x9 << "\n";
      // ... the 6x6 Voigt, the VRH moduli, etc.
   }

   // --- Print the 6x6 Voigt matrix ---
   if (oprint)
   {
      coutput << tag << "--- Elastic Constants (6x6 Voigt, GPa) ---\n";
      for (int I = 0; I < 6; ++I)
      {
         coutput << tag << " ";
         for (int J = 0; J < 6; ++J)
            coutput << std::setw(12) << std::fixed << std::setprecision(3)
                    << C_voigt[6*I + J] << " ";
         coutput << "\n";
      }
   }

   // --- Print the full 9x9 tensor (only meaningful when full_9x9 was run) ---
   if (oprint)
   {
      if (full_9x9)
      {
         coutput << tag << "--- Elastic Tensor (9x9, GPa) ---\n";
         for (int row = 0; row < 9; ++row)
         {
            coutput << tag << " ";
            for (int col = 0; col < 9; ++col)
               coutput << std::setw(12) << std::fixed << std::setprecision(3)
                       << C_GPa[row*9 + col] << " ";
            coutput << "\n";
         }
      }
      else
      {
         coutput << tag << "--- 9x9 tensor not computed (full_9x9 = false); "
                 << "only the 6x6 Voigt block is available ---\n";
      }
   }

   // --- The VRH moduli ---
   VRHModuli moduli = calculate_vrh_moduli(C_voigt);

   // --- Print the moduli ---
   if (oprint)
   {
      coutput << tag << "==============================================\n"
              << tag << " ELASTIC MODULI (Voigt-Reuss-Hill)\n"
              << tag << "==============================================\n"
              << tag << " Bulk modulus (Voigt)   Bv = " << moduli.Bv << " GPa\n"
              << tag << " Bulk modulus (Reuss)   Br = " << moduli.Br << " GPa\n"
              << tag << " Bulk modulus (VRH)      B = " << moduli.B << " GPa\n"
              << tag << " Shear modulus (Voigt)  Gv = " << moduli.Gv << " GPa\n"
              << tag << " Shear modulus (Reuss)  Gr = " << moduli.Gr << " GPa\n"
              << tag << " Shear modulus (VRH)     G = " << moduli.G << " GPa\n"
              << tag << " Young's modulus         E = " << moduli.E << " GPa\n"
              << tag << " Poisson's ratio        nu = " << moduli.nu << "\n"
              << tag << " Pugh ratio (B/G)          = " << moduli.pugh_ratio << "\n"
              << tag << " Universal anisotropy A_U  = " << moduli.A_U << "\n";
   }

   return 0;
}


}
