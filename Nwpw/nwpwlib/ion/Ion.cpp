/* Ions.C -
   Author - Eric Bylaska
*/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <iostream>
#include <sstream>


#include "json.hpp"
using json = nlohmann::json;

#include "iofmt.hpp"
#include "Control2.hpp"
#include "ion_bondings.hpp"
#include "symmetry_elements.hpp"
//include "cDispersion_D2.hpp"
#include "util_thermo.hpp"
#include "units.hpp"
#include "phase_classify_minimal.hpp"
#include "Ion.hpp"


extern "C" void nwpwxc_vdw3_dftd3_(char *, int *, int *, double *, double *, double *, double *, double *);

#define xyzstream(S, X, Y, Z, VX, VY, VZ)                                      \
  std::left << std::setw(3) << (S) << E124 << (X) << E124 << (Y) << E124       \
            << (Z) << E124 << (VX) << E124 << (VY) << E124 << (VZ)



namespace pwdft {

/**
 * @brief Performs matrix-vector multiplication for a 3x3 matrix and a 3-element vector.
 * 
 * @note This function assumes Column-Major storage for the matrix (index 0,1,2 is Col 1).
 * 
 * @param R [in]  Pointer to the 3x3 matrix (Column-Major).
 * @param v [in]  Pointer to the 3-element input vector.
 * @param res [out] Pointer to the 3-element output vector where the result is stored.
 */
static void apply3(const double* R, const double in[3], double out[3])
{
    out[0] = R[0]*in[0] + R[3]*in[1] + R[6]*in[2];
    out[1] = R[1]*in[0] + R[4]*in[1] + R[7]*in[2];
    out[2] = R[2]*in[0] + R[5]*in[1] + R[8]*in[2];
}


/**
 * @brief Computes the transpose of a 3x3 matrix.
 * 
 * @param A [in]  Pointer to the 3x3 input matrix.
 * @param res [out] Pointer to the 3x3 matrix where the transposed result is stored.
 */
static void transpose3(const double* A, double* AT)
{
    for(int i=0; i<3; ++i)
    for(int j=0; j<3; ++j)
        AT[i + 3*j] = A[j + 3*i];
}


/**
 * @brief Performs matrix-matrix multiplication for two 3x3 matrices.
 * 
 * @param A [in]  Pointer to the left 3x3 matrix.
 * @param B [in]  Pointer to the right 3x3 matrix.
 * @param res [out] Pointer to the 3x3 matrix where the product (A * B) is stored.
 * 
 * @note Result is calculated using standard Matrix Multiplication rules.
 */
static void matmul3(const double* A, const double* B, double* C)
{
    for(int j=0; j<3; ++j)
    for(int i=0; i<3; ++i)
    {
        C[i + 3*j] = 0.0;
        for(int k=0; k<3; ++k)
            C[i + 3*j] += A[i + 3*k] * B[k + 3*j];
    }
}


/*******************************
 *                             *
 *        strip (inline)       *
 *                             *
 *******************************/
/**
 * @brief Normalizes a raw string into a standard chemical element symbol.
 * 
 * This function sanitizes input by removing all non-alphabetic characters 
 * and enforcing standard IUPAC casing (e.g., 'he', 'HE', or ' He ' -> 'He').
 * It truncates strings longer than 2 characters to 2 characters.
 * 
 * @param raw The input string (e.g., from a file or user input).
 * @return A sanitized 1-to-2 character string representing the element.
 */
static std::string normalize_symbol(const std::string& raw)
{
    // trim whitespace and non-alpha chars
    std::string s;
    for (char c : raw) {
        if (std::isalpha(static_cast<unsigned char>(c)))
            s.push_back(c);
    }

    // enforce correct capitalization
    if (s.size() >= 1)
        s[0] = std::toupper(s[0]);
    if (s.size() >= 2)
        s[1] = std::tolower(s[1]);

    // elements never have more than 2 letters
    if (s.size() > 2)
        s.resize(2);

    return s;
}



/*******************************
 *                             *
 *        incell1              *
 *                             *
 *******************************/
/**
 * @brief Wrap atomic positions into the unit cell using lattice vectors.
 *
 * This function adjusts Cartesian atomic positions to lie within the unit cell,
 * by converting to fractional coordinates, wrapping them into the [-0.5, 0.5)
 * range, and converting them back to Cartesian coordinates.
 *
 * @param nion Number of ions.
 * @param a    3x3 lattice matrix in row-major order (Cartesian lattice vectors).
 * @param r1   Array of atomic positions in Cartesian coordinates (modified in-place).
 */
static void incell1(const int nion, const double* unita, double* r1) 
{
   // Compute reciprocal lattice matrix b from lattice matrix a
   double ub[9];
   ub[0] = unita[4]*unita[8] - unita[5]*unita[7];
   ub[1] = unita[5]*unita[6] - unita[3]*unita[8];
   ub[2] = unita[3]*unita[7] - unita[4]*unita[6];
   ub[3] = unita[7]*unita[2] - unita[8]*unita[1];
   ub[4] = unita[8]*unita[0] - unita[6]*unita[2];
   ub[5] = unita[6]*unita[1] - unita[7]*unita[0];
   ub[6] = unita[1]*unita[5] - unita[2]*unita[4];
   ub[7] = unita[2]*unita[3] - unita[0]*unita[5];
   ub[8] = unita[0]*unita[4] - unita[1]*unita[3];
   double volume = unita[0]*ub[0] + unita[1]*ub[1] + unita[2]*ub[2];
   for (auto i=0; i<9; ++i)
      ub[i] /= volume;


   std::vector<double> sion1(3 * nion, 0.0);

   // Convert to fractional coordinates
   for (auto i=0; i<nion; ++i)
   {
      for (auto j=0; j<3; ++j)
      {
         for (auto k=0; k<3; ++k)
            sion1[3*i+j] += r1[3*i+k]*ub[3*k+j];
      }
   }

   // Wrap fractional coordinates to [-0.5, 0.5)
   for (auto i=0; i<nion; ++i) 
   {
      for (auto j=0; j<3; ++j) 
      {
         while (sion1[3*i+j] > 0.5)  sion1[3*i+j] -= 1.0;
         while (sion1[3*i+j] < -0.5) sion1[3*i+j] += 1.0;
      }
   }

   // Convert back to Cartesian coordinates
   for (auto i=0; i<nion; ++i)
   {
      for (auto j=0; j<3; ++j)
      {
         r1[3*i+j] = 0.0;
         for (auto k=0; k<3; ++k)
            r1[3*i+j] += unita[3*k+j]*sion1[3*i+k];
      }
   }
}


/*******************************
 *                             *
 *        solve_3by3           *
 *                             *
 *******************************/
/**
 * @brief Solves a 3x3 linear system of equations using a custom approach.
 *
 * Solves the system Im * omega = L, where:
 * - Im is a symmetric 3x3 moment of inertia tensor, given as a flat array.
 * - L is a 3D vector representing angular momentum.
 * - omega is the resulting angular velocity vector.
 *
 * This implementation assumes that Im is symmetric and uses explicit algebraic
 * expressions to compute the components of omega, avoiding full matrix inversion.
 *
 * @param[in] Im   The 3x3 symmetric matrix (flattened to length 9).
 * @param[in] L    The right-hand side vector (length 3).
 * @param[out] omega The solution vector (length 3), containing angular velocity.
 */
static void solve_3by3(const double Im[], const double L[], double omega[]) {
  double a = Im[0];
  double b = Im[4];
  double c = Im[8];
  double d = Im[3];
  double e = Im[6];
  double f = Im[7];
  double o = L[0];
  double p = L[1];
  double q = L[2];

  double af_de = a * f - d * e;
  double aq_eo = a * q - e * o;
  double ab_dd = a * b - d * d;
  double ac_ee = a * c - e * e;

  double z = (af_de * (a * p - d * o) - ab_dd * aq_eo) /
             (af_de * af_de - ab_dd * ac_ee);
  double y = (aq_eo - z * ac_ee) / af_de;
  double x = (o - d * y - e * z) / a;

  omega[0] = x;
  omega[1] = y;
  omega[2] = z;
}

/*******************************
 *                             *
 *        center_v_mass        *
 *                             *
 *******************************/
/**
 * @brief Computes the center of mass position for a system of ions.
 *
 * Calculates the weighted average of atomic positions based on their masses,
 * resulting in the center of mass in the x, y, and z directions.
 *
 * @param[in]  nion   Number of ions (atoms).
 * @param[in]  mass   Array of atomic masses (length nion).
 * @param[in]  rion0  Cartesian coordinates of atoms (length 3*nion).
 * @param[out] vx     X-coordinate of the center of mass.
 * @param[out] vy     Y-coordinate of the center of mass.
 * @param[out] vz     Z-coordinate of the center of mass.
 */
static void center_v_mass(int nion, double *mass, double *rion0, double *vx,
                          double *vy, double *vz) {
  double tmass = 0.0;
  double sx = 0.0;
  double sy = 0.0;
  double sz = 0.0;
  for (auto ii = 0; ii < nion; ++ii) {
    tmass += mass[ii];
    sx += mass[ii] * rion0[3 * ii];
    sy += mass[ii] * rion0[3 * ii + 1];
    sz += mass[ii] * rion0[3 * ii + 2];
  }
  *vx = sx / tmass;
  *vy = sy / tmass;
  *vz = sz / tmass;
}

/*******************************
 *                             *
 *        ion_find_nkatm       *
 *                             *
 *******************************/
// static void ion_tmpsymbols(RTDB& myrtdb, const int nion, char *symb, char
// *symtmp)
//{
//    int j,ii,i,matype,nelem;
//    char date[50];
//
//    if (!myrtdb.get_info("geometry:geometry:tags",&matype,&nelem,date))
//    { printf("rtdb.giet_info error: geometry:geometry:tags not found\n");
//    exit(99);}
//
//    else
//    {
//       if (!myrtdb.get("geometry:geometry:tags",matype,nelem,symtmp))
//       { printf("rtdb_get error: geometry:geometry:tags not found\n");
//       exit(99);}
//
//       j = 0;
//       for (ii=0; ii<nion; ++ii)
//       {
//         i = 3*ii;
//         while ((symtmp[j]!= ((char) 0)) && (symtmp[j]!= ((char) 10)))
//            symb[i++] = symtmp[j++];
//         symb[i] = '\0';
//         if (symtmp[j]==((char) 10)) ++j;
//       }
//    }
// }

// static int ion_find_nkatm(RTDB& myrtdb, const int nion)
//{
//    int nkatm,i,ii,j,found;
//    char *symtmp,*symb;
//    symtmp = new char[3*nion];
//    symb   = new char[3*nion];
//
//    ion_tmpsymbols(myrtdb,nion,symb,symtmp);
//
//    /* determine nkatm */
//    nkatm = 0;
//    for (ii=0; ii<nion; ++ii)
//    {
//       found = 0;
//       for (i=0; i<nkatm; ++i)
//          if (strcmp(&symb[3*ii],&symtmp[3*i])==0) found=1;
//       if (!found)
//       {
//          strcpy(&symtmp[3*nkatm],&symb[3*ii]);
//          ++nkatm;
//       }
//    }
//
//    delete [] symb;
//    delete [] symtmp;
//
//    return nkatm;
// }

/*******************************
 *                             *
 *    ion_find_atomkatmnatm    *
 *                             *
 *******************************/
// static void ion_find_atomkatmnatm(RTDB& myrtdb, const int nion, const int
// nkatm,
//                                char *atom, int *katm, int *natm)
//{
//    int i,ii,j,jj,found;
//    char *symtmp,*symb;
//    symtmp = new char[3*nion];
//    symb   = new char[3*nion];
//    ion_tmpsymbols(myrtdb,nion,symb,symtmp);
//
//    /* determine atom */
//    jj = 0;
//    for (ii=0; ii<nion; ++ii)
//    {
//       found = 0;
//       for (i=0; i<jj; ++i)
//          if (strcmp(&symb[3*ii],&atom[3*i])==0) found=1;
//       if (!found)
//       {
//          strcpy(&atom[3*jj],&symb[3*ii]);
//          ++jj;
//       }
//    }
//
//    /* determine katm */
//    for (ii=0; ii<nion; ++ii)
//    {
//       j = 0;
//       for (i=0; i<nkatm; ++i)
//          if (strcmp(&symb[3*ii],&atom[3*i])==0) j=i;
//       katm[ii] = j;
//    }
//
//    /* determine natm */
//    for (i=0; i<nkatm; ++i)   natm[i] = 0;
//    for (ii=0; ii<nion; ++ii) natm[katm[ii]] += 1;
// }

/* Constructors */

/*********************************
 *                               *
 *          Ion::Ion             *
 *                               *
 *********************************/
// Ion::Ion(RTDB& myrtdb, Control2& control)
//{
//
//    int matype,nelem,ii,i,j,found;
//    char *symtmp,*symb;
//    char date[50];
//    double amu_to_mass = pwdft::units::AMU_TO_ME;
//
//    /* get parallel mappings */
//    if (!myrtdb.get("geometry:geometry:ncenter",rtdb_int,1,&nion)) nion = 1;
//
//    nkatm = ion_find_nkatm(myrtdb,nion);
//
//    time_step = control.time_step();
//
//    charge    = new double[nion];
//    mass      = new double[nion];
//    dti       = new double[nion];
//    rion0     = new double[3*nion];
//    rion1     = new double[3*nion];
//    rion2     = new double[3*nion];
//    rion_sym  = new double[3*nion];
//    vionhalf  = new double[3*nion];
//    fion1     = new double[3*nion];
//    katm      = new int[nion];
//    natm      = new int[nkatm];
//    atomarray = new char[3*nkatm];
//    zv_psp    = new double[nkatm];
//
//    ion_find_atomkatmnatm(myrtdb,nion,nkatm,atomarray,katm,natm);
//
//    /*  read in ion positions */
//    if (!myrtdb.get("geometry:geometry:coords",rtdb_double,3*nion,rion1))
//    { rion1[0] = 0.0; rion1[1] = 0.0; rion1[2] = 0.0; }
//    if (!myrtdb.get("geometry:geometry:coords",rtdb_double,3*nion,rion2))
//    { rion2[0] = 0.0; rion2[1] = 0.0; rion2[2] = 0.0; }
//    if (!myrtdb.get("geometry:geometry:coords",rtdb_double,3*nion,rion0))
//    { rion0[0] = 0.0; rion0[1] = 0.0; rion0[2] = 0.0; }
//
//    /*  read in masses and charges */
//    if (!myrtdb.get("geometry:geometry:masses",rtdb_double,nion,mass)) mass[0]
//    = 1.0; if
//    (!myrtdb.get("geometry:geometry:charges",rtdb_double,nion,charge))
//    charge[0] = 1.0;
//
//    for (ii=0; ii<nion; ++ii)
//    {
//       mass[ii] *= amu_to_mass;
//       dti[ii]  = (time_step*time_step)/mass[ii];
//    }
//
// }

Ion::Ion(std::string rtdbstring, Control2 &control) 
{
   //double amu_to_mass = 1822.888486209;
   double amu_to_mass = pwdft::units::AMU_TO_ME;
 
   auto rtdbjson = json::parse(rtdbstring);
 
   std::string geomname = "geometry";
   if (rtdbjson["geometry"].is_string())
     geomname = rtdbjson["geometry"];
 
   json geomjson = rtdbjson["geometries"][geomname];
 
   nion = geomjson["nion"];
 
   auto symbols = geomjson["symbols"];
 
   std::vector<std::string> tmpsymbols;
   for (auto i = 0; i < symbols.size(); ++i) {
     auto match = std::find(begin(tmpsymbols), end(tmpsymbols), symbols[i]);
     if (match == end(tmpsymbols))
       tmpsymbols.push_back(symbols[i]);
   }
   nkatm = tmpsymbols.size();
 
   time_step = control.time_step();
 
   charge = new double[nion];
   mass = new double[nion];
   dti = new double[nion];
   rion0 = new double[3 * nion];
   rion1 = new double[3 * nion];
   rion2 = new double[3 * nion];
   rion_incell0 = new double[3 * nion];
   rion_sym = new double[3*nion];
   vionhalf = new double[3 * nion];
   fion1 = new double[3 * nion];
   katm = new int[nion];
   natm = new int[nkatm];
   atomarray = new char[3 * nkatm];
   zv_psp = new double[nkatm];
 
   for (auto ia = 0; ia < nkatm; ++ia) 
   {
      natm[ia] = 0;
      strcpy(&atomarray[3*ia], const_cast<char *>(tmpsymbols[ia].data()));
   }
   for (auto i=0; i<nion; ++i) 
   {
      charge[i] = (double)geomjson["charges"][i];
      mass[i] = ((double)geomjson["masses"][i]) * amu_to_mass;
      dti[i] = (time_step * time_step) / mass[i];
    
      rion0[3*i] = (geomjson["velocities"][3 * i].is_number_float())
                         ? (double)geomjson["velocities"][3 * i]
                         : 0.0;
      rion0[3*i+1] = (geomjson["velocities"][3 * i + 1].is_number_float())
                             ? (double)geomjson["velocities"][3 * i + 1]
                             : 0.0;
      rion0[3*i+2] = (geomjson["velocities"][3 * i + 2].is_number_float())
                             ? (double)geomjson["velocities"][3 * i + 2]
                             : 0.0;
    
      rion1[3*i]   = (double)geomjson["coords"][3*i];
      rion1[3*i+1] = (double)geomjson["coords"][3*i + 1];
      rion1[3*i+2] = (double)geomjson["coords"][3*i + 2];
    
      rion2[3*i]   = (double)geomjson["coords"][3*i];
      rion2[3*i+1] = (double)geomjson["coords"][3*i + 1];
      rion2[3*i+2] = (double)geomjson["coords"][3*i + 2];
    
      fion1[3*i] = 0.0;
      fion1[3*i+1] = 0.0;
      fion1[3*i+2] = 0.0;
    
      auto match = std::find(begin(tmpsymbols), end(tmpsymbols), symbols[i]);
      if (match != end(tmpsymbols)) {
        auto ia = std::distance(begin(tmpsymbols), match);
        katm[i] = ia;
        natm[ia] += 1;
      }
   }

   // is crytal and periodic bc
   const char* phase = classify_minimal(nion, rion1, control.unita_ptr());
   bool is_molecule  = (std::strcmp(phase, "molecule_in_box") == 0);

   is_crystal = (control.version == 3) && (control.is_crystal() || !is_molecule);


   //Check for Point group here????
   //double *rion_sym = fion1; //temporary
   sym_tolerance = (geomjson["symmetry_tolerance"].is_number_float())
                           ? (double) geomjson["symmetry_tolerance"] 
                           : 0.005;


   /*
   if (control.is_crystal())
   {
      is_crystal = true;
      rotation_type = "crystal";
      group_name = "P1";
      group_rank = 1;

      mysymmetry = Symmetry("P1");
   }
   else
   {
      double U[9];
      determine_point_group(rion1,mass,nion,
                            sym_tolerance,
                            group_name,group_rank,rotation_type,
                            inertia_tensor,inertia_moments,inertia_axes,
                            rion_sym,U);

      // normalize Schoenflies symbol
      group_name.erase(std::remove(group_name.begin(), group_name.end(), '_'), group_name.end());

      mysymmetry = Symmetry::from_point_group(group_name);
      //mysymmetry.rotate_operators(U);

      const auto &ops = mysymmetry.operators();

      set_group_name(group_name);


      // copy rion_sym1 to rion1 and backup rion1
      shiftsym1();
   }
   */


   //mysymmetry = Symmetry::from_point_group(group_name);
   mysymmetry = control.symmetry();
   group_name = mysymmetry.name();
   true_name = mysymmetry.true_name();
   group_rank = mysymmetry.order();
   sym_unita  = control.unita_ptr();

   rotation_type = control.rotation_type();
   std::copy_n(control.rotation_moments(), 3, inertia_moments);
   std::copy_n(control.rotation_axes(),    9, inertia_axes);
   std::copy_n(control.rotation_inertia(), 9, inertia_tensor);
   //interia_tensor = ????

   set_group_name(group_name);

   build_equivalent_atoms(sym_tolerance);
   build_symmetry_atom_map(sym_tolerance);

   //print_rion_sym(std::cout);

   //print_symmetry_ops(std::cout);
   //print_symmetry_check(std::cout);
   //print_symmetry_atom_map(std::cout);



    //std::fill(rion_sym,rion_sym+3*nion,0.0); //re-zero the array
 
   // generate random initial velocities  (temperature, seed) - only set with
   // random velocities if seed > 0
   seed = -1;
   Tf = -1.0;
   double vgx, vgy, vgz, rr0, rr1, rr2, rr3, rr4, rr5;
   double twopi = 16.0 * atan(1.0);
 
   if (rtdbjson["nwpw"]["car-parrinello"]["initial_velocities"][0]
           .is_number_float())
     Tf = rtdbjson["nwpw"]["car-parrinello"]["initial_velocities"][0];
   else if (rtdbjson["nwpw"]["initial_velocities"][0].is_number_float())
     Tf = rtdbjson["nwpw"]["initial_velocities"][0];
 
   if (rtdbjson["nwpw"]["car-parrinello"]["initial_velocities"][1]
           .is_number_integer())
     seed = rtdbjson["nwpw"]["car-parrinello"]["initial_velocities"][1];
   else if (rtdbjson["nwpw"]["initial_velocities"][1].is_number_integer())
     seed = rtdbjson["nwpw"]["initial_velocities"][1];
 
   if ((Tf >= 0.0) && (seed > 0)) {
     std::srand(seed);
     for (auto i = 0; i < nion; ++i) {
       rr0 = ((double)std::rand()) / ((double)RAND_MAX);
       rr1 = ((double)std::rand()) / ((double)RAND_MAX);
       rr2 = ((double)std::rand()) / ((double)RAND_MAX);
       rr3 = ((double)std::rand()) / ((double)RAND_MAX);
       rr4 = ((double)std::rand()) / ((double)RAND_MAX);
       rr5 = ((double)std::rand()) / ((double)RAND_MAX);
       // std::cout << "RANDS=" << rr0 << " " << rr1;
       // std::cout <<      " " << rr2 << " " << rr3;
       // std::cout <<      " " << rr4 << " " << rr5 << std::endl;
       // std::cout <<      " seed=" << seed;
       // std::cout <<      " Tf=" << Tf << std::endl;
 
       vgx = -(2.00 * kb * Tf / mass[i]) * log(rr0);
       vgy = cos(twopi * rr1);
       rion0[3 * i] = sqrt(vgx) * vgy;
 
       vgx = -(2.00 * kb * Tf / mass[i]) * log(rr2);
       vgy = cos(twopi * rr3);
       rion0[3 * i + 1] = sqrt(vgx) * vgy;
 
       vgx = -(2.00 * kb * Tf / mass[i]) * log(rr4);
       vgy = cos(twopi * rr5);
       rion0[3 * i + 2] = sqrt(vgx) * vgy;
     }
 
     // rescale velocities
     center_v_mass(nion, mass, rion0, &vgx, &vgy, &vgz);
     for (auto i = 0; i < nion; ++i) {
       rion0[3 * i] -= vgx;
       rion0[3 * i + 1] -= vgy;
       rion0[3 * i + 2] -= vgz;
     }
     eki0 = ke();
     double Tscale;
     if (nion > 2)
       Tscale = 2.0 * eki0 / (3.0 * nion - 6.0) / kb;
     else
       Tscale = 2.0 * eki0 / kb;
     Tscale = sqrt(Tf / Tscale);
     for (auto i = 0; i < (3 * nion); ++i)
       rion0[i] *= Tscale;
   }
 
   // generate initial kinetic energies
   ekg = ke_com();
   eki0 = ke();
 
   // shift by velocity COM
   bool do_com_shift = true;
   if (rtdbjson["nwpw"]["car-parrinello"]["com_shift"].is_boolean())
     do_com_shift = rtdbjson["nwpw"]["car-parrinello"]["com_shift"];
 
   if (do_com_shift) {
     center_v_mass(nion, mass, rion0, &vgx, &vgy, &vgz);
     for (auto i = 0; i < nion; ++i) {
       rion0[3 * i] -= vgx;
       rion0[3 * i + 1] -= vgy;
       rion0[3 * i + 2] -= vgz;
     }
   }
 
   // scale velocities then find kinetic energy
   // rr0 = control.scaling(1);
   rr0 = control.ion_scaling();
   for (auto i = 0; i < (3 * nion); ++i)
     rion0[i] *= rr0;
   eki1 = ke();
 
   // set intitial vionhalf
   std::memcpy(vionhalf, rion0, 3 * nion * sizeof(double));
 
   // set ke_count, ke_total,and kg_total and g_dof
   ke_count = 0;
   ke_total = 0.0;
   kg_total = 0.0;
   if (rtdbjson["nwpw"]["ke_count"].is_number_integer()) ke_count = rtdbjson["nwpw"]["ke_count"];
   if (rtdbjson["nwpw"]["ke_total"].is_number_float())   ke_total = rtdbjson["nwpw"]["ke_total"];
   if (rtdbjson["nwpw"]["kg_total"].is_number_float())   kg_total = rtdbjson["nwpw"]["kg_total"];
 
   if (rtdbjson["nwpw"]["fix_translation"].is_boolean()) fix_translation = rtdbjson["nwpw"]["fix_translation"];
   if (rtdbjson["nwpw"]["fix_rotation"].is_boolean())    fix_rotation    = rtdbjson["nwpw"]["fix_rotation"];
 
   dof_translation = !fix_translation;
 
   if (rtdbjson["nwpw"]["dof_translation"].is_boolean()) dof_translation = rtdbjson["nwpw"]["dof_translation"];
   if (rtdbjson["nwpw"]["dof_rotation"].is_boolean())    dof_rotation    = rtdbjson["nwpw"]["dof_rotation"];
 
   g_dof = 3.0*nion - 6.0;
   if (dof_translation) g_dof += 3;
   if (dof_rotation)    g_dof += 3;
   if (g_dof < 1)       g_dof = 1.0;
 
   mybond     = new (std::nothrow) ion_bond(rion1,control);     has_bond_constraints = mybond->has_bond();
   mybondings = new (std::nothrow) ion_bondings(rion1,control); has_bondings_constraints = mybondings->has_bondings();
   has_constraints = has_bond_constraints || has_bondings_constraints;


   // dispersion stuff
   disp_on = control.has_disp();
   if (disp_on)
   {
      disp_options = control.options_disp();
      if (control.version==3)
         disp_options += " -pbc";
      ua_disp = control.unita_ptr();
   }


   // check for grimme2 and large elements 
   is_grimme2 = control.is_grimme2();
   if (disp_on && is_grimme2) 
   {
      is_grimme2 = false;
    
      const json atom_dict = json::parse(R"( {
         "H": 1,   "He": 2,   "Li": 3,   "Be": 4,   "B": 5,   "C": 6,
         "N": 7,   "O": 8,    "F": 9,    "Ne": 10,  "Na": 11, "Mg": 12,
         "Al": 13, "Si": 14,  "P": 15,   "S": 16,   "Cl": 17, "Ar": 18,
         "K": 19,  "Ca": 20,  "Sc": 21,  "Ti": 22,  "V": 23,  "Cr": 24,
         "Mn": 25, "Fe": 26,  "Co": 27,  "Ni": 28,  "Cu": 29, "Zn": 30,
         "Ga": 31, "Ge": 32,  "As": 33,  "Se": 34,  "Br": 35, "Kr": 36,
         "Rb": 37, "Sr": 38,  "Y": 39,   "Zr": 40,  "Nb": 41, "Mo": 42,
         "Tc": 43, "Ru": 44,  "Rh": 45,  "Pd": 46,  "Ag": 47, "Cd": 48,
         "In": 49, "Sn": 50,  "Sb": 51,  "Te": 52,  "I": 53,  "Xe": 54,
         "Cs": 55, "Ba": 56,  "La": 57,  "Ce": 58,  "Pr": 59, "Nd": 60,
         "Pm": 61, "Sm": 62,  "Eu": 63,  "Gd": 64,  "Tb": 65, "Dy": 66,
         "Ho": 67, "Er": 68,  "Tm": 69,  "Yb": 70,  "Lu": 71, "Hf": 72,
         "Ta": 73, "W": 74,   "Re": 75,  "Os": 76,  "Ir": 77, "Pt": 78,
         "Au": 79, "Hg": 80,  "Tl": 81,  "Pb": 82,  "Bi": 83, "Po": 84,
         "At": 85, "Rn": 86,  "Fr": 87,  "Ra": 88,  "Ac": 89, "Th": 90,
         "Pa": 91, "U": 92,   "Np": 93,  "Pu": 94,  "Am": 95, "Cm": 96,
         "Bk": 97, "Cf": 98,  "Es": 99,  "Fm": 100, "Md": 101,"No": 102,
         "Lr": 103,"Rf": 104, "Ha": 105, "Sg": 106,"Bh": 107,"Hs": 108,
         "Mt": 109
      })");

      for (auto ia=0; ia<nkatm; ++ia)
      {
         // Construct a 3-char string from flat array
         std::string sym(&atomarray[3*ia], 3);

         // Strip whitespace / nulls
         sym = normalize_symbol(sym);

         int iz = atom_dict[sym];
         if (iz>85) is_grimme2 = true;
      }
      if (is_grimme2)
      {
         indx_grimme2 = new int[nion];
         rion_grimme2 = new double[3 * nion];
         nion_grimme2 = 0;
         for (auto ii=0; ii<nion; ++ii)
         {
            int ia= katm[ii];
            std::string sym(&atomarray[3*ia], 3);
            sym = normalize_symbol(sym);
            int iz = atom_dict[sym];
            if (iz<=85)
            {
                indx_grimme2[nion_grimme2] = ii;
                ++nion_grimme2;
            }
         }
      }
   }

   /*  DEBUG CHECK
      std::cout << "NION=" << nion << std::endl;
      std::cout << "NKATM=" << nkatm << std::endl;
      for (auto i=0; i<nion; ++i)
      {
         std::cout << "I=" << i << std::endl;
         std::cout << "   KATM=" << katm[i] << std::endl;
         std::cout << "   MASS=" << mass[i] << std::endl;
         std::cout << "   CHARGE=" << charge[i] << std::endl;
      }
      std::cout << "NATM=" << natm[0] << std::endl;
      std::cout << "ATOMARRAY=" << atomarray << std::endl;
   */
}


/*******************************
 *                             *
 *      Ion::set_rion_incell   *
 *                             *
 *******************************/
/**
 * @brief Synchronizes the fractional coordinates (unit cell space) with the Cartesian coordinates.
 * 
 * This function takes a set of Cartesian coordinates (from rion0, rion1, or rion2) 
 * and transforms them into the fractional unit-cell space using the provided 
 * lattice vectors. This is essential for tasks like applying periodic boundary 
 * conditions or checking symmetry within the unit cell.
 * 
 * @param n The source array identifier:
 *          - 0: Uses rion0 (Initial/Reference coordinates)
 *          - 1: Uses rion1 (Primary simulation coordinates)
 *          - 2: Uses rion2 (Secondary/Target simulation coordinates)
 * @param unita Pointer to the 3x3 lattice matrix (unit cell vectors).
 * 
 * @note The resulting fractional coordinates are stored in `rion_incell0`.
 * @pre The `unita` pointer must point to a valid 3x3 matrix.
 */
void Ion::set_rion_incell(const int n, double *unita)
{
   if (n==0)      std::memcpy(rion_incell0,rion0,3*nion*sizeof(double));
   else if (n==2) std::memcpy(rion_incell0,rion2,3*nion*sizeof(double));
   else           std::memcpy(rion_incell0,rion1,3*nion*sizeof(double));
   incell1(nion,unita,rion_incell0);
}


/*******************************
 *                             *
 *      Ion::writefilename     *
 *                             *
 *******************************/
void Ion::writefilename(std::string &filename) 
{
   // open xyz file
   /*
   std::ofstream xyz(filename.data(),std::ios::app);
         
   double AACONV = 0.529177;

   xyz << nion << std::endl << std::endl;
   for (auto ii=0; ii<nion; ++ii)
      xyz << xyzstream(symbol(ii), 
                       rion(0,ii)*AACONV,rion(1,ii)*AACONV,rion(2,ii)*AACONV,
                       vion(0,ii)*AACONV,vion(1,ii)*AACONV,vion(2,ii)*AACONV) << std::endl;
                       */
}


/*******************************
 *                             *
 *      Ion::writejsonstr      *
 *                             *
 *******************************/
/**
 * @brief Updates the JSON runtime database (RTDB) with the current simulation state.
 * 
 * This function parses an existing JSON string, injects the current 
 * structural and dynamical state of the system (coordinates, velocities, 
 * and kinetic energy metrics), and serializes the updated data back 
 * into a JSON string.
 * 
 * @param[in,out] rtdbstring A reference to the JSON string containing the 
 *                           simulation database. The string is modified in-place.
 * 
 * @details 
 * The function performs the following updates:
 *  1. **Geometry Update**: Overwrites the 'coords' array for the specified 
 *     geometry name with the current `rion1` positions.
 *  2. **Dynamics Update**: If kinetic energy data is available (`ke_count > 0`), 
 *     it injects the `rion0` velocity array and updates the `nwpw` 
 *     (Number of Weighting Points) block with:
 *     - `ke_count`: Number of snapshots processed.
 *     - `ke_total`: Cumulative kinetic energy.
 *     - `kg_total`: Cumulative kinetic energy (likely a typo/redundancy in code).
 * 
 * @note This function assumes the input string is a valid, parseable JSON object.
 * @complexity O(N), where N is the number of atoms.
 */
void Ion::writejsonstr(std::string &rtdbstring) {
  auto rtdbjson = json::parse(rtdbstring);

  std::string geomname = "geometry";
  if (rtdbjson["geometry"].is_string())
    geomname = rtdbjson["geometry"];

  // write coordinates
  std::vector<double> coords;
  for (auto i = 0; i < (3 * nion); ++i)
    coords.push_back(rion1[i]);
  rtdbjson["geometries"][geomname]["coords"] = coords;

  // write velocities and ke running averages
  if (ke_count > 0) {
    std::vector<double> vcoords;
    for (auto i = 0; i < (3 * nion); ++i)
      vcoords.push_back(rion0[i]);
    rtdbjson["geometries"][geomname]["velocities"] = vcoords;

    rtdbjson["nwpw"]["ke_count"] = ke_count;
    rtdbjson["nwpw"]["ke_total"] = ke_total;
    rtdbjson["nwpw"]["kg_total"] = kg_total;
  }

  rtdbstring = rtdbjson.dump();
}


/****************************************
 *                                      *
 * Ion::remove_absolute_com_translation *
 *                                      *
 ****************************************/
/** 
 * @brief Translates both rion1 and rion2 systems so that their center-of-mass is at the origin. 
 * 
 * This function calculates the mass-weighted center-of-mass (COM) of the rion1 system 
 * and applies the negative of this displacement to both the rion1 and rion2 
 * coordinate arrays. This ensures that both coordinate sets are zero-centered 
 * relative to the system's mass distribution. 
 * 
 * @note This is a "global" shift. It does not just align rion2 to rion1 (like 
 * remove_com_translation does), but rather resets both systems to a 
 * common, zero-centered coordinate frame. 
 *  
 * @complexity O(N), where N is the number of atoms (nion). 
 */
void Ion::remove_absolute_com_translation() {
   double am0 = 0.0;
   double gx = 0.0, gy = 0.0, gz = 0.0;
 
   // compute COM of rion1
   for (int ii = 0; ii < nion; ++ii) {
      am0 += mass[ii];
      gx += mass[ii] * rion1[3*ii + 0];
      gy += mass[ii] * rion1[3*ii + 1];
      gz += mass[ii] * rion1[3*ii + 2];
   }
 
   gx /= am0;
   gy /= am0;
   gz /= am0;
 
   // shift BOTH rion1 and rion2 to COM = 0
   for (int ii = 0; ii < nion; ++ii) {
      rion1[3*ii + 0] -= gx;
      rion1[3*ii + 1] -= gy;
      rion1[3*ii + 2] -= gz;
     
      rion2[3*ii + 0] -= gx;
      rion2[3*ii + 1] -= gy;
      rion2[3*ii + 2] -= gz;
   }
}


/*******************************
 *                             *
 * Ion::remove_com_translation *
 *                             *
 *******************************/
/**
 * @brief Aligns the center-of-mass (COM) of the rion2 system to match the rion1 system.
 * 
 * This function calculates the mass-weighted center-of-mass for two different 
 * coordinate sets (rion1 and rion2) and then applies a translation 
 * to the rion2 system so that its COM is identical to that of the rion1 system.
 * 
 * This is critical when performing symmetry transformations that must 
 * preserve the global origin or when synchronizing two different 
 * coordinate frames (e.g., laboratory frame vs. symmetry-aligned frame).
 * 
 * @details
 * 1. Computes total mass (am0) of the system.
 * 
 * 2. Computes the COM of rion1 (gx, gy, gz) using mass-weighted coordinates.
 * 
 * 3. Computes the COM of rion2 (hx, hy, hz) using mass-weighted coordinates.
 * 
 * 4. Calculates the displacement vector: displacement = COM_rion1 - COM_rion2.
 * 
 * 5. Shifts all atoms in rion2 by this displacement.
 * 
 * @complexity O(N), where N is the number of atoms (nion).
 */
void Ion::remove_com_translation() 
{
    double am0 = 0.0;
    double hx = 0.0;
    double gx = 0.0;
    double hy = 0.0;
    double gy = 0.0;
    double hz = 0.0;
    double gz = 0.0;
    for (auto ii = 0; ii < nion; ++ii) 
    {
        am0 += mass[ii];
        gx += mass[ii] * rion1[3 * ii];
        gy += mass[ii] * rion1[3 * ii + 1];
        gz += mass[ii] * rion1[3 * ii + 2];
        hx += mass[ii] * rion2[3 * ii];
        hy += mass[ii] * rion2[3 * ii + 1];
        hz += mass[ii] * rion2[3 * ii + 2];
    }
    hx /= am0;
    hy /= am0;
    hz /= am0;
    gx /= am0;
    gy /= am0;
    gz /= am0;
 
    for (auto ii = 0; ii < nion; ++ii) 
    {
       rion2[3 * ii] += gx - hx;
       rion2[3 * ii + 1] += gy - hy;
       rion2[3 * ii + 2] += gz - hz;
    }
}

/*******************************
 *                             *
 *    Ion::remove_rotation     *
 *                             *
 *******************************/
/**
 * @brief Removes the rotational component of the velocity from the system.
 * 
 * This function calculates the angular momentum (L) and the rotational inertia 
 * tensor (I) of the system relative to the center of mass. It then determines 
 * the angular velocity (omega) required to produce the observed rotation 
 * between the current and previous time steps. Finally, it subtractly 
 * applies this rotational velocity component from the `rion2` coordinates.
 * 
 * @details 
 * 1. Computes the Center of Mass (COM) for the `rion1` configuration.
 * 2. Calculates the total angular momentum (L) and the inertia tensor (I) 
 *    using mass-weighted cross products of position and velocity.
 * 3. Solves the system $\mathbf{I}\boldsymbol{\omega} = \mathbf{L}$ to find the angular velocity.
 * 4. Subtracts the rotational displacement (velocity * time_step) from 
 *    the `rion2` coordinates.
 * 
 * @note This function is vital for "de-rotating" a system to view 
 *       it in a non-rotating reference frame.
 * @complexity O(N), where N is the number of atoms (nion).
 */
void Ion::remove_rotation() 
{
    double h = 1.0 / (2.0 * time_step);
 
    // center of mass
    double tmass = 0.0;
    double cm[3] = {0.0, 0.0, 0.0};
    for (auto ii = 0; ii < nion; ++ii) 
    {
        tmass += mass[ii];
        cm[0] += mass[ii] * rion1[3 * ii];
        cm[1] += mass[ii] * rion1[3 * ii + 1];
        cm[2] += mass[ii] * rion1[3 * ii + 2];
    }
    cm[0] /= tmass;
    cm[1] /= tmass;
    cm[2] /= tmass;
 
    // total angular momentum and inertia
    double L[3] = {0.0, 0.0, 0.0};
    double Im[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (auto ii = 0; ii < nion; ++ii) 
    {
        double temp[3] = {rion1[3 * ii] - cm[0], rion1[3 * ii + 1] - cm[1],
                          rion1[3 * ii + 2] - cm[2]};
        double v[3] = {h * (rion2[3 * ii] - rion0[3 * ii]),
                       h * (rion2[3 * ii + 1] - rion0[3 * ii + 1]),
                       h * (rion2[3 * ii + 2] - rion0[3 * ii + 2])};
        L[0] += mass[ii] * (temp[1] * v[2] - temp[2] * v[1]);
        L[1] += mass[ii] * (temp[2] * v[0] - temp[0] * v[2]);
        L[2] += mass[ii] * (temp[0] * v[1] - temp[1] * v[0]);
        for (auto j = 0; j < 3; ++j)
          for (auto i = 0; i < 3; ++i)
            Im[i + 3 * j] -= mass[ii] * temp[i] * temp[j];
    }
 
    tmass = Im[0] + Im[4] + Im[8];
    Im[0] -= tmass;
    Im[4] -= tmass;
    Im[8] -= tmass;
    double L2 = L[0] * L[0] + L[1] * L[1] + L[2] * L[2];
 
    if (L2 > 1.0e-12) 
    {
        double omega[9];
        solve_3by3(Im, L, omega);
        double hinv = 1.0 / h;
       
        for (auto ii = 0; ii < nion; ++ii) 
        {
            double temp[3] = {rion1[3 * ii] - cm[0], rion1[3 * ii + 1] - cm[1],
                              rion1[3 * ii + 2] - cm[2]};
            double v[3] = {(omega[1] * temp[2] - omega[2] * temp[1]),
                           (omega[2] * temp[0] - omega[0] * temp[2]),
                           (omega[0] * temp[1] - omega[1] * temp[0])};
            rion2[3*ii]     -= v[0] * hinv;
            rion2[3*ii + 1] -= v[1] * hinv;
            rion2[3*ii + 2] -= v[2] * hinv;
        }
    }
}


/*******************************************
 *                                         *
 *         Ion::print_constraints          *
 *                                         *
 *******************************************/
/**
 * @brief Generates a formatted string summarizing all active system constraints.
 * 
 * This function retrieves the current constraint configurations (both bond 
 * and bond-angle constraints) and aggregates them into a single report.
 * 
 * @param opt An integer flag used to control the verbosity or header style 
 *            of the output (e.g., 0 for a simple summary, 1 for a detailed header).
 * 
 * @return A std::string containing the concatenated constraint details. 
 *         Returns an empty string if no constraints are active in the system.
 * 
 * @note The output format depends on the underlying print methods of the 
 *       `mybond` and `mybondings` objects.
 */
std::string Ion::print_constraints(const int opt) 
{
    std::string tmp = "";
    if (has_constraints)
    {
       if (opt==0) tmp = " ion constraints:\n";
       if (opt==1) tmp = " == Ion Constraints ==\n\n";
       if (has_bond_constraints)     tmp += mybond->print_all(opt);
       if (has_bondings_constraints) tmp += mybondings->print_all(opt);
    }
    return tmp;
}



 

/*******************************************
 *                                         *
 *        Ion::print_symmetry_group        *
 *                                         *
 *******************************************/
std::string Ion::print_symmetry_group()
{
   std::stringstream stream;

   std::ios init(nullptr);
   init.copyfmt(stream);

   if (!(this->has_symmetry()))
      return "";

   stream << " symmetry information: (symmetry_tolerance = " << Efmt(8,2) << this->sym_tolerance << ")" <<  std::endl;
   if (is_crystal)
      stream << "      space group name   : " << this->group_name
                                        << "  (group rank = "  << this->group_rank << ")" << std::endl;
   else 
   {
      const auto* table = this->get_character_table();
      if (this->group_name != this->true_name) stream << "      exact point group name : " << this->true_name << std::endl;

      stream << "      point group name       : " << this->group_name
                                        << "  (group rank = "  << this->group_rank
                                        << " rotation type : " << this->rotation_type <<")" <<  std::endl;

      stream << "      principal-axis frame   : e1 = <" << Ffmt(8,3) << this->inertia_axes[0] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[1] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[2] << " > - "
                                                      << "moment =" << Efmt(14,7) << this->inertia_moments[0] << std::endl;
      stream << "                               e2 = <" << Ffmt(8,3) << this->inertia_axes[3] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[4] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[5] << " > - "
                                                      << "moment =" << Efmt(14,7) << this->inertia_moments[1] << std::endl;
      stream << "                               e3 = <" << Ffmt(8,3) << this->inertia_axes[6] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[7] << " "
                                                      << Ffmt(8,3) << this->inertia_axes[8] << " > - "
                                                      << "moment =" << Efmt(14,7) << this->inertia_moments[2] << std::endl;

       // --- Clean formatting for table ---
      stream << std::defaultfloat << std::setprecision(3);

      stream << "\n      character table (" << table->group() << ")\n";
      if (this->group_rank > 25)
         stream << "      too large";
      else
      {
      // header  
      stream << "      " << std::setw(8) << " ";
           
      for (const auto& cname : table->classes())
         stream << std::setw(8) << cname; 
        
      stream << "\n";
    
      // separator
      stream << "      " << std::string(8 + 8 * table->classes().size(), '-') << "\n";
            
      // rows
      for (const auto& ir : table->irreps())
      {   
         stream << "      " << std::setw(8) << ir.name;
        
         for (double chi : ir.chi)
            stream << std::setw(8) << chi;
            
         stream << "\n";
      }
      }

      stream << "\n";

   }
   // --- Restore state ---
   stream.copyfmt(init);

   return stream.str();
}


/*******************************************
 *                                         *
 *        Ion::print_symmetry_group        *
 *                                         *
 *******************************************/
/**
 * @brief Parses symmetry metadata from a JSON string and returns a formatted report.
 * 
 * This function extracts the 'effective_symmetry' key from a JSON string and 
 * generates a human-readable summary of the symmetry properties. It is designed 
 * to handle two distinct symmetry models:
 *   1. Space Group: Extracts lattice-centric properties (centering, etc.).
 *   2. Point Group: Extracts inertia-centric properties (axis/tensor data).
 * 
 * @param json_metadata A std::string containing the JSON-formatted symmetry data.
 * @return A std::string containing a structured, human-readable summary of the 
 *         symmetry group, its order, and its specific group parameters.
 * @note If the 'effective_symmetry' key is not found, returns a "none" default report.
 */

std::string Ion::print_symmetry_group(std::string rtdbstring)
{
   auto rtdb = json::parse(rtdbstring);

   if (!rtdb.contains("effective_symmetry"))
   {
      std::stringstream stream;
      stream << " symmetry information:\n";
      stream << "   effective symmetry source : none\n";
      stream << "   symmetry type             : none\n";
      stream << "   group name                : identity  (order = 1)\n";
      stream << "   tolerance                 : " << Efmt(10,3) << 0.0 << "\n";
      return stream.str();
   }

   const auto& es = rtdb["effective_symmetry"];

   std::stringstream stream;

   stream << " symmetry information:" << std::endl;
   stream << "   effective symmetry source : "
          << es.value("source","unknown") << std::endl;

   if (es.contains("backend"))
      stream << "   symmetry backend          : "
             << es.value("backend","unknown") << std::endl;

   stream << "   symmetry type             : "
          << es.value("type","unknown") << std::endl;

   stream << "   group name                : "
          << es.value("name","identity")
          << "  (order = " << es.value("order",1) << ")" << std::endl;

   if (es.value("type","") == "space_group")
   {
      stream << "   centering                 : "
             << es.value("num_centering",1) << std::endl;

      stream << "   primitive lattice         : "
             << (es.value("primitive",false) ? "yes" : "no") << std::endl;

      stream << "   translation type          : "
             << es.value("translation_type","unknown") << std::endl;
   }

   stream << "   tolerance                 : "
          << Efmt(10,3) << es.value("tolerance",0.0) << std::endl;

   // Only print inertia info for point groups
   if (es.value("type","") == "point_group")
   {
      stream << "   inertia axes :" << std::endl;
      stream << "     e1 = <" << Ffmt(8,3) << inertia_axes[0] << " "
                             << Ffmt(8,3) << inertia_axes[1] << " "
                             << Ffmt(8,3) << inertia_axes[2] << " > "
                             << "moment = " << Efmt(14,7) << inertia_moments[0] << std::endl;
      stream << "     e2 = <" << Ffmt(8,3) << inertia_axes[3] << " "
                             << Ffmt(8,3) << inertia_axes[4] << " "
                             << Ffmt(8,3) << inertia_axes[5] << " > "
                             << "moment = " << Efmt(14,7) << inertia_moments[1] << std::endl;
      stream << "     e3 = <" << Ffmt(8,3) << inertia_axes[6] << " "
                             << Ffmt(8,3) << inertia_axes[7] << " "
                             << Ffmt(8,3) << inertia_axes[8] << " > "
                             << "moment = " << Efmt(14,7) << inertia_moments[2] << std::endl;
   }

   return stream.str();
}




/*******************************************
 *                                         *
 *           Ion::disp_energy              *
 *                                         *
 *******************************************/

 /******************************************************************************* 
 *
 *   Ion::disp_energy
 *
 *   Computes the Grimme dispersion energy (DFT-D3 and related models) for the
 *   current ionic configuration.  This routine constructs the working arrays
 *   required by the D3 driver, handles optional reduced-atom evaluation for
 *   heavy-element systems, and returns the dispersion energy contribution.
 *
 *   Returns:
 *      edisp  - total dispersion energy (in Hartrees) for the configuration.
 *
 *   Procedure:
 *      • Allocate temporary force buffer g[] and lattice-derivative buffer 
 *        g_lat[] (both required by the D3 API, though only edisp is used here).
 *
 *      • Construct integer nuclear charge array icharge[] and coordinate array
 *        rtmp[] to pass to the D3 routine:
 *
 *          - If is_grimme2 == true:
 *                Only atoms with atomic number Z ≤ 85 participate in the D3
 *                evaluation.  Their coordinates are packed contiguously in
 *                rtmp[] using indx_grimme2[], and ntmp = nion_grimme2.
 *
 *          - Otherwise:
 *                All atoms participate.  ntmp = nion and rtmp = rion1.
 *
 *      • Build a Fortran-compatible fixed-length option string (optbuf), 
 *        embedding the user-specified dispersion options (BJ damping, ATM, etc.).
 *
 *      • Call the Fortran wrapper nwpwxc_vdw3_dftd3_ which computes:
 *            edisp : dispersion energy
 *            g[]   : atomic forces      (ignored in this routine)
 *            g_lat : lattice derivatives (ignored in this routine)
 *
 *      • Return edisp.  Forces and stresses are handled separately in 
 *        disp_force() and disp_stress().
 *
 *   Notes:
 *      • The Grimme-2 mode provides numerical robustness for systems containing
 *        very heavy atoms by restricting D3 evaluation to lighter elements.
 *
 *      • Full three-body Grimme (ATM) and standard D3 variants work normally 
 *        whenever is_grimme2 == false.
 *
 *      • This routine does not modify ionic forces or stresses.
 *
 *******************************************************************************/

double Ion::disp_energy() 
{
   double edisp = 0.0; 
   if (disp_on)
   {
      double g[3*nion];  std::fill(g, g + 3*nion, 0.0);
      double g_lat[9];   std::fill(g_lat, g_lat + 9, 0.0);
      int icharge[nion]; std::fill(icharge, icharge + nion, 0);


      double *rtmp;
      int     ntmp;
     
      if (is_grimme2)
      {
          ntmp = nion_grimme2;
          rtmp = rion_grimme2;
          for (auto ii=0; ii<ntmp; ++ ii)
          {
              int jj = indx_grimme2[ii];
              rtmp[3*ii]   = rion1[3*jj];
              rtmp[3*ii+1] = rion1[3*jj+1];
              rtmp[3*ii+2] = rion1[3*jj+2];
              icharge[ii] = static_cast<int>(charge[jj]);
          }
      }
      else
      {
        ntmp = nion;
        rtmp = rion1;
         for (auto ii=0; ii<nion; ++ii)
            icharge[ii] = static_cast<int>(charge[ii]);
      }

      // Fortran-safe option buffer
      char optbuf[256];
      memset(optbuf, ' ', sizeof(optbuf));
      size_t L = disp_options.size();
      if (L > 255) L = 255;  // avoid overflow
      memcpy(optbuf, disp_options.c_str(), L);


      // Call the Fortran routine — all ranks do this
      //nwpwxc_vdw3_dftd3_(optbuf, &nion,icharge,rion1,ua_disp,&edisp,g,g_lat);
      nwpwxc_vdw3_dftd3_(optbuf, &ntmp,icharge,rtmp,ua_disp,&edisp,g,g_lat);

   }
   return edisp;
}


/*

double Ion::disp_energy()
{
    double edisp = 0.0;

    if (!disp_on) return 0.0;

    // Convert geometry to PWDFT atom list
    std::vector<pwdft::Atom> atoms;
    atoms.reserve(nion);

    for (int i = 0; i < nion; ++i) {
        pwdft::Atom a;
        a.Z = static_cast<int>(charge[i]);
        a.x = rion1[3*i + 0];
        a.y = rion1[3*i + 1];
        a.z = rion1[3*i + 2];
        atoms.push_back(a);
    }

    // Build lattice (PWDFT stores a1,a2,a3 column-major in ua_disp)
    pwdft::Lattice lat;
    lat.a1[0] = ua_disp[0]; lat.a1[1] = ua_disp[1]; lat.a1[2] = ua_disp[2];
    lat.a2[0] = ua_disp[3]; lat.a2[1] = ua_disp[4]; lat.a2[2] = ua_disp[5];
    lat.a3[0] = ua_disp[6]; lat.a3[1] = ua_disp[7]; lat.a3[2] = ua_disp[8];

    // Load D2 parameters
    pwdft::D2ParameterTable etable;
    pwdft::D2FunctionalParams d2p = pwdft::d2_params_pbe();

    // Decide boundary type
    pwdft::BoundaryType bc;

    // If this is a molecular calculation in a big PSPW cell:
    if (disp_options.find("APBC") != std::string::npos ||
        disp_options.find("aperiodic") != std::string::npos ||
        disp_options.find("molecule") != std::string::npos)
    {
        bc = pwdft::BoundaryType::Aperiodic;
    }
    // If this is crystalline PWDFT:
    else
    {
        bc = pwdft::BoundaryType::Periodic;
    }

    // Real-space cutoff (bohr)
    double rcut = 40.0;  // reasonable default; user can override

    // Compute D2 energy
    edisp = pwdft::dftd2_energy(atoms, d2p, etable, bc, &lat, rcut);

    return edisp;
}
*/



/*******************************************
 *                                         *
 *           Ion::disp_force               *
 *                                         *
 *******************************************/

 /*******************************************************************************
 *
 *   Ion::disp_force
 *
 *   Computes the atomic force contribution from the Grimme dispersion
 *   correction (DFT-D3 and related models).  This routine is the force
 *   counterpart to disp_energy() and disp_stress(), and uses the same
 *   packing logic for handling systems that include very heavy atoms.
 *
 *   Input:
 *      fion[3*nion]  - accumulated ionic forces (Cartesian), updated in-place.
 *                      Forces are subtracted (F = -∂E/∂R), consistent with
 *                      PWDFT conventions.
 *
 *   Procedure:
 *      • Allocate temporary force buffer g[] and lattice-derivative buffer
 *        g_lat[], both zero-initialized.
 *
 *      • Build an integer nuclear charge array icharge[] and a working
 *        coordinate array rtmp[] to pass to the D3 driver:
 *
 *          - If is_grimme2 == true:
 *               Only atoms with atomic number Z ≤ 85 are included.
 *               Their coordinates are packed contiguously using the
 *               indx_grimme2[] mapping (length ntmp == nion_grimme2).
 *
 *          - Otherwise (full D3, D3BJ, D3ATM, etc.):
 *               All atoms participate (ntmp == nion; rtmp == rion1).
 *
 *      • Call the Fortran routine nwpwxc_vdw3_dftd3_, which returns:
 *            edisp : dispersion energy (unused here)
 *            g[]   : atomic forces  (for the ntmp-sized system)
 *            g_lat : lattice derivatives (ignored here)
 *
 *      • If is_grimme2 == true, forces from g[] are redistributed back to the
 *        full fion[] array via the indx_grimme2[] map.  Otherwise forces map
 *        directly (full system).
 *
 *   Notes:
 *      • This routine increments fion[] and does not overwrite it.
 *      • Stress contributions from dispersion are computed separately by
 *        disp_stress().
 *      • Grimme three-body (ATM) and other D3 options operate normally unless
 *        is_grimme2 == true.
 *      • The reduced-atom Grimme-2 path ensures numerical stability for systems
 *        containing very heavy elements without affecting light-atom dispersion.
 *
 *******************************************************************************/
void Ion::disp_force(double* fion) 
{
   double edisp = 0.0; 
   if (disp_on)
   {
      double g[3*nion];  std::fill(g, g + 3*nion, 0.0);
      double g_lat[9];   std::fill(g_lat, g_lat + 9, 0.0);
      int icharge[nion]; std::fill(icharge, icharge + nion, 0);

      double *rtmp;
      int     ntmp;

      if (is_grimme2) 
      {
         ntmp = nion_grimme2;
         rtmp = rion_grimme2;
         for (auto ii=0; ii<ntmp; ++ii)
         {
            int jj= indx_grimme2[ii];
            rtmp[3*ii]   = rion1[3*jj];
            rtmp[3*ii+1] = rion1[3*jj+1];
            rtmp[3*ii+2] = rion1[3*jj+2];
            icharge[ii] = static_cast<int>(charge[jj]);
         }
      }
      else
      {
         ntmp = nion;
         rtmp = rion1;

         for (auto ii=0; ii<nion; ++ii)
            icharge[ii] = static_cast<int>(charge[ii]);
      }

      // Fortran-safe option buffer
      char optbuf[256];
      memset(optbuf, ' ', sizeof(optbuf));
      size_t L = disp_options.size();
      if (L > 255) L = 255;  // avoid overflow
      memcpy(optbuf, disp_options.c_str(), L);

      // Call the Fortran routine — all ranks do this
      nwpwxc_vdw3_dftd3_(optbuf, &ntmp,icharge,rtmp,ua_disp,&edisp,g,g_lat);
      if (is_grimme2)
      {
         for (auto ii=0; ii<ntmp; ++ii)
         {
            int jj= indx_grimme2[ii];
            fion[3*jj  ] -= g[3*ii];
            fion[3*jj+1] -= g[3*ii+1];
            fion[3*jj+2] -= g[3*ii+2];
         }
      }
      else
      {
         for (auto ii=0; ii<nion; ++ii)
         {
            fion[3*ii  ] -= g[3*ii];
            fion[3*ii+1] -= g[3*ii+1];
            fion[3*ii+2] -= g[3*ii+2];
         }
      }
   }
}
   


/*******************************************
 *                                         *
 *           Ion::disp_stress              *
 *                                         *
 *******************************************/

 /***************************************************************
 *  Ion::disp_stress
 *
 *  Compute the lattice contribution to the dispersion stress
 *  using the Grimme DFT-D3 (or related) dispersion model.
 *
 *  This routine constructs the coordinate and nuclear-charge
 *  arrays required by the Fortran D3 driver and retrieves the
 *  lattice derivatives dE_disp/dh (stored in g_lat[9]).
 *
 *  Arguments:
 *    stress[9]  (input/output)
 *        Accumulated stress tensor components (row-major order).
 *        The dispersion lattice derivatives returned by the D3
 *        routine are added to this buffer.
 *
 *  Behavior:
 *    - If disp_on == false, the routine returns immediately.
 *    - For standard D3 / D3(BJ) / ATM models:
 *          The full ion list (nion) is passed to the D3 routine.
 *
 *    - If is_grimme2 == true:
 *          Only “light” atoms (Z <= 85) are included in the
 *          temporary coordinate array rtmp[] and charge array
 *          icharge[].  Heavy atoms are excluded from the D3
 *          evaluation.  The lattice derivatives remain correct
 *          for the chosen subset because the D3 energy is
 *          computed only on that same subset.
 *
 *  Fortran call:
 *
 *      subroutine nwpwxc_vdw3_dftd3(optbuf, ntmp, icharge,
 *                                   rtmp, ua_disp, edisp,
 *                                   g, g_lat)
 *
 *    where:
 *        ntmp     = number of atoms passed to the D3 model
 *        icharge  = integer nuclear charges
 *        rtmp     = (ntmp x 3) Cartesian coordinates
 *        g_lat    = 9 lattice derivatives dE_disp/dh_ij
 *
 *  Notes:
 *    - Atomic forces returned in g[] are ignored here; only the
 *      lattice derivatives are used.
 *
 *    - The stress tensor is updated by adding g_lat[] to the
 *      cumulative stress[] buffer; further conversion to the
 *      conventional stress tensor (σ_ij) is performed elsewhere.
 *
 ***************************************************************/
void Ion::disp_stress(double* stress)
{
   double edisp = 0.0; 
   if (disp_on)
   {
      double g[3*nion];  std::fill(g, g + 3*nion, 0.0);
      double g_lat[9];   std::fill(g_lat, g_lat + 9, 0.0);
      int icharge[nion]; std::fill(icharge, icharge + nion, 0);

      double *rtmp;
      int     ntmp;

      if (is_grimme2)
      {
         ntmp = nion_grimme2;
         rtmp = rion_grimme2;
         for (auto ii=0; ii<ntmp; ++ii)
         {
            int jj= indx_grimme2[ii];
            rtmp[3*ii]   = rion1[3*jj];
            rtmp[3*ii+1] = rion1[3*jj+1];
            rtmp[3*ii+2] = rion1[3*jj+2];
            icharge[ii] = static_cast<int>(charge[jj]);
         }
      }
      else
      {
         ntmp = nion;
         rtmp = rion1;

         for (auto ii=0; ii<nion; ++ii)
            icharge[ii] = static_cast<int>(charge[ii]);
      }
  
      //for (auto k=0; k<9; ++k)
      //   g_lat[k] = 0.0;

      // Fortran-safe option buffer
      char optbuf[256];
      memset(optbuf, ' ', sizeof(optbuf));
      size_t L = disp_options.size();
      if (L > 255) L = 255;  // avoid overflow
      memcpy(optbuf, disp_options.c_str(), L);

      // Call the Fortran routine — all ranks do this
      nwpwxc_vdw3_dftd3_(optbuf, &ntmp,icharge,rtmp,ua_disp,&edisp,g,g_lat);
  
      for (auto k=0; k<9; ++k)
         stress[k] += g_lat[k];
   }
} 



/*******************************************
 *                                         *
 *        Ion::build_equivalent_atoms      *
 *                                         *
 *******************************************/
/**
 * @brief Build equivalence classes of ions based on a distance fingerprint.
 *
 * Two ions i and j are considered equivalent if:
 *   1) they are the same atomic type (katm[i] == katm[j]), and
 *   2) the sorted list of distances from i to all other ions matches the sorted
 *      list of distances from j to all other ions within a tolerance @p tol.
 *
 * The routine assigns each ion to an equivalence class and populates
 * Ion::equivalent_atoms, where equivalent_atoms[c] contains the indices of all
 * ions in class c.
 *
 * @param tol Maximum allowed absolute difference (in distance units) between
 *            corresponding entries of the two sorted distance lists.
 *
 * @note This method compares raw Euclidean distances using rion_sym and does not
 *       apply periodic minimum-image conventions; correctness under PBC requires
 *       rion_sym to already be in a suitable representation.
 *
 * @note Computational cost is approximately O(nion^3 log nion) due to pairwise
 *       comparisons and per-comparison sorting.
 */
void Ion::build_equivalent_atoms(double tol)
{
//double dtol = 1.0e-2;
//std::cout << "tol=" << tol << " dtol=" << dtol << std::endl;

    std::vector<int> eq(nion, -1);
    int cls = 0;

    auto same_fingerprint = [&](int i, int j) -> bool
    {
        if(katm[i] != katm[j]) return false;

        std::vector<double> di, dj;

        for(int k = 0; k < nion; ++k)
        {
            if(k == i) continue;

            double dx = rion_sym[3*i+0] - rion_sym[3*k+0];
            double dy = rion_sym[3*i+1] - rion_sym[3*k+1];
            double dz = rion_sym[3*i+2] - rion_sym[3*k+2];

            di.push_back(std::sqrt(dx*dx + dy*dy + dz*dz));
        }

        for(int k = 0; k < nion; ++k)
        {
            if(k == j) continue;

            double dx = rion_sym[3*j+0] - rion_sym[3*k+0];
            double dy = rion_sym[3*j+1] - rion_sym[3*k+1];
            double dz = rion_sym[3*j+2] - rion_sym[3*k+2];

            dj.push_back(std::sqrt(dx*dx + dy*dy + dz*dz));
        }

        std::sort(di.begin(), di.end());
        std::sort(dj.begin(), dj.end());

        for(size_t m = 0; m < di.size(); ++m)
            if(std::fabs(di[m] - dj[m]) > tol)
                return false;

        return true;
    };

    for(int i = 0; i < nion; ++i)
    {
        if(eq[i] != -1) continue;

        eq[i] = cls;

        for(int j = i + 1; j < nion; ++j)
        {
            if(same_fingerprint(i, j))
                eq[j] = cls;
        }

        cls++;
    }

    equivalent_atoms.clear();
    equivalent_atoms.resize(cls);

    for(int i = 0; i < nion; ++i)
        equivalent_atoms[eq[i]].push_back(i);

}


/*******************************************
 *                                         *
 *         Ion::print_ions_sym             *
 *                                         *
 *******************************************/
/**
 * @brief Prints the atom list with their indices, element symbols, 
 *        and 3D coordinates in the symmetry-aligned (R-frame) system.
 * 
 * This function iterates through the atoms in the system and outputs 
 * their metadata and position to the provided stream, formatted for 
 * readability in structural chemistry analysis.
 *
 * @param out The output stream (e.g., std::cout or a file stream) to write the data to.
 */
void Ion::print_rion_sym(std::ostream &out)
{
    out << "\nSymmetry-frame coordinates (rion_sym)\n";
    out << "-------------------------------------\n";

    out << "\n\n rion_syml ion positions (au):" << "\n";
    for (int ii = 0; ii < nion; ++ii)
       out << Ifmt(4) << ii+1 << " " << symbol(ii) << "\t( "
           << Ffmt(10,5) << rion_sym[3*ii] << " " 
           << Ffmt(10,5) << rion_sym[3*ii+1] << " " 
           << Ffmt(10,5) << rion_sym[3*ii+2] << " ) - atomic mass = " 
           << Ffmt(6,3)  << amu(ii) << std::endl;

    out << "\n";
}

/*******************************************
 *                                         *
 *        Ion::get_equivalent_atoms s      *
 *                                         *
 *******************************************/
/**
 * @brief Provides access to the sets of symmetry-equivalent atoms.
 * 
 * This function returns the collection of all "equivalence classes" (orbits)
 * found in the system. Each element in the outer vector represents a unique 
 * symmetry set, and the inner vector contains the indices of atoms belonging 
 * to that specific set.
 *
_param None
 * @return const std::vector<std::vector<int>>& A reference to the 2D vector 
 *         containing the atom indices partitioned by symmetry.
 * 
 * @note The returned reference is read-only to preserve the integrity of 
 *       the symmetry partitions.
 */
const std::vector<std::vector<int>>& Ion::get_equivalent_atoms() const
{
    return equivalent_atoms;
}



/*******************************************
 *                                         *
 *         Ion::print_symmetry_ops         *
 *                                         *
 *******************************************/
/**
 * @brief Prints a detailed list of all loaded symmetry operators to the output stream.
 * 
 * This function iterates through the symmetry group and prints each operator 
 * in a structured format, showing the 3x3 rotation matrix (R) and the 
 * translation vector (t). This is primarily used for debugging the 
 * symmetry group properties and verifying the transformation parameters.
 * 
 * @param out The output stream (e.g., std::cout or std::ofstream) to which 
 *            the operator details will be written.
 * 
 * @note The rotation matrix is printed in a 3x3 grid format using 
 *       fixed-width columns for alignment.
 * @complexity O(N_ops), where N_ops is the number of symmetry operators.
 */
void Ion::print_symmetry_ops(std::ostream &out)
{
    const auto &ops = mysymmetry.operators();

    out << "\nSymmetry Operators\n";
    out << "------------------\n";
    out << "Number of operators = " << ops.size() << "\n\n";

    for(size_t k=0; k<ops.size(); ++k)
    {
        const auto &op = ops[k];

        out << "Operator " << k+1 << "\n";

        for(int i=0;i<3;i++)
        {
            out << "   "
                << std::setw(10) << op.R[i][0]
                << std::setw(10) << op.R[i][1]
                << std::setw(10) << op.R[i][2]
                << "\n";
        }

        out << "   t = "
            << op.t[0] << " "
            << op.t[1] << " "
            << op.t[2] << "\n\n";
    }
}





/*******************************************
 *                                         *
 *         Ion::print_symmetry_check       *
 *                                         *
 *******************************************/
/**
 * @brief Validates the spatial integrity of the symmetry group operations.
 * 
 * This diagnostic function performs a rigorous check of the symmetry mapping. 
 * For every symmetry operator in the group, it transforms the coordinates of 
 * all atoms and searches for the nearest atom in the system to verify the 
 * transformation was successful.
 * 
 * @param out The output stream (std::cout or std::ofstream) used to report 
 *            the mapping results and error distances.
 * 
 * @details The verification process accounts for:
 *          1. Rotation (R) and Translation (t) application.
 *          2. Periodic boundary conditions via the Minimum Image Convention (MIC).
 *          3. The matching of transformed coordinates to the nearest existing atom.
 * 
 * @note A "distance" near zero indicates a successful symmetry mapping. 
 *       A non-zero distance indicates a failure in the symmetry definition 
 *       or the lattice transformation logic.
 */
void Ion::print_symmetry_check(std::ostream &out)
{
    // Define the inversion lambda
    auto comp_3x3_inv = [](const double* u, double* b) {
        b[0]=u[4]*u[8]-u[5]*u[7]; b[1]=u[5]*u[6]-u[3]*u[8]; b[2]=u[3]*u[7]-u[4]*u[6];
        b[3]=u[7]*u[2]-u[8]*u[1]; b[4]=u[8]*u[0]-u[6]*u[2]; b[5]=u[6]*u[1]-u[7]*u[0];
        b[6]=u[1]*u[5]-u[2]*u[4]; b[7]=u[2]*u[3]-u[0]*u[5]; b[8]=u[0]*u[4]-u[1]*u[3];
        double v = u[0]*b[0] + u[1]*b[1] + u[2]*b[2];
        if (std::abs(v) > 1e-15) {
            for (int i=0; i<9; ++i) b[i] /= v;
        } else {
            for (int i=0; i<9; ++i) b[i] = 0.0; 
        }
    };
    double inv_sym_unita[9];
    comp_3x3_inv(sym_unita,inv_sym_unita);

    const auto &ops = mysymmetry.operators();

    out << "\nSymmetry Mapping Check\n";
    out << "----------------------\n";

    const double* ref = rion_sym;

    for(size_t k=0;k<ops.size();++k)
    {
        const auto &op  = ops[k];
        const double* R = &op.R[0][0];

        // Start with the provided translation (assuming it's Cartesian for molecules)
        double tx_c = op.t[0];
        double ty_c = op.t[1];
        double tz_c = op.t[2];

        if (is_crystal)
        {
            // If crystal, convert the fractional op.t to Cartesian
            tx_c = sym_unita[0]*op.t[0] + sym_unita[3]*op.t[1] + sym_unita[6]*op.t[2];
            ty_c = sym_unita[1]*op.t[0] + sym_unita[4]*op.t[1] + sym_unita[7]*op.t[2];
            tz_c = sym_unita[2]*op.t[0] + sym_unita[5]*op.t[1] + sym_unita[8]*op.t[2];
        }

        out << "\nOperator " << k+1 << "\n";

        for(int a=0; a<nion; ++a)
        {
            double x = ref[3*a+0];
            double y = ref[3*a+1];
            double z = ref[3*a+2];

            double xr = R[0]*x + R[3]*y + R[6]*z + tx_c;
            double yr = R[1]*x + R[4]*y + R[7]*z + ty_c;
            double zr = R[2]*x + R[5]*y + R[8]*z + tz_c;
            
            

            out << " atom " << a+1
                << " -> (" << xr << ", "
                << yr << ", "
                << zr << ")";

            double best = 1e100;
            int best_atom = -1;

            for(int b=0; b<nion; ++b)
            {
                double dx = xr - ref[3*b+0];
                double dy = yr - ref[3*b+1];
                double dz = zr - ref[3*b+2];

                //Apply Minimum Image Convention (MIC)
                if (is_crystal)
                {
                    double dfx = inv_sym_unita[0]*dx + inv_sym_unita[3]*dy + inv_sym_unita[6]*dz;
                    double dfy = inv_sym_unita[1]*dx + inv_sym_unita[4]*dy + inv_sym_unita[7]*dz;
                    double dfz = inv_sym_unita[2]*dx + inv_sym_unita[5]*dy + inv_sym_unita[8]*dz;

                    dfx -= std::round(dfx);
                    dfy -= std::round(dfy);
                    dfz -= std::round(dfz);

                    dx = sym_unita[0]*dfx + sym_unita[3]*dfy + sym_unita[6]*dfz;
                    dy = sym_unita[1]*dfx + sym_unita[4]*dfy + sym_unita[7]*dfz;
                    dz = sym_unita[2]*dfx + sym_unita[5]*dfy + sym_unita[8]*dfz;
                }

                double r2 = dx*dx + dy*dy + dz*dz;

                if(r2 < best)
                {
                    best = r2;
                    best_atom = b;
                }
            }

            out << "  closest atom "
                << best_atom+1
                << "  dist=" << std::sqrt(best)
                << "\n";
        }
    }
}


/*******************************************
 *                                         *
 *      Ion::get_character_table           *
 *                                         *
 *******************************************/
/**
 * @brief Retrieves the Point Group Character Table for the current system.
 * 
 * This function uses the "Lazy Loading" pattern to instantiate the 
 * PointGroupCharacterTable only when it is first requested. This minimizes 
 * the memory footprint and startup time for simulations using simple 
 * symmetry groups.
 * 
 * @return A pointer to the PointGroupCharacterTable if successfully loaded;
 *         returns nullptr if the group symbol is invalid or loading fails.
 * 
 * @throws Note: The function internally catches all exceptions during 
 *         instantiation to prevent simulation crashes, returning nullptr instead.
 * 
 * @pre The 'group_name' (e.g., "C2v", "Oh") must be a valid symmetry symbol.
 */
const PointGroupCharacterTable* Ion::get_character_table()
{
    if (!character_table) {
        try {
            character_table = std::make_unique<PointGroupCharacterTable>( PointGroupCharacterTable::from_symbol(group_name) );
        } catch (...) {
            return nullptr;
        }
    }
    return character_table.get();
}

/*******************************************
 *                                         *
 *      Ion::set_group_name                *
 *                                         *
 *******************************************/
/**
 * @brief Updates the symmetry group name and invalidates the existing character table.
 * 
 * This function changes the identifier for the point group (e.g., from "C2v" to "Oh"). 
 * Because the character table is uniquely tied to the group name, this function 
 * calls reset() on the unique_ptr, forcing the system to re-instantiate 
 * and reload the correct table the next time it is requested.
 * 
 * @param name A string representing the group symbol (e.g., "C2", "D3h", "O_h").
 * 
 * @note This follows the "Lazy Loading" pattern: the heavy character table 
 *       is only reloaded if it is actually accessed after this call.
 */
void Ion::set_group_name(const std::string& name)
{
    group_name = name;
    character_table.reset(); // force rebuild
}



/*******************************************
 *                                         *
 *      Ion::build_symmetry_atom_map       *
 *                                         *
 *******************************************/
/**
 * @brief Constructs the symmetry mapping table for the system.
 * 
 * This function computes the permutation/mapping of atoms under the 
 * defined symmetry group. For each symmetry operation (Rotation + Translation), 
 * it transforms all atoms and performs a spatial search to verify if a 
 * corresponding atom exists in the set.
 * 
 * @param tol The distance tolerance for atom matching.
 * @details 
 * - Supports both molecular (non-periodic) and crystal (periodic) systems.
 * - Complexity: O(N_ops * N_atoms^2).
 * - If an atom's transformed position does not match an existing atom, 
 *   the function identifies a symmetry mismatch, indicating the 
 *   configuration does not respect the defined group.
 */
void Ion::build_symmetry_atom_map(double tol)
{
    // Define the inversion lambda
    auto comp_3x3_inv = [](const double* u, double* b) {
        b[0]=u[4]*u[8]-u[5]*u[7]; b[1]=u[5]*u[6]-u[3]*u[8]; b[2]=u[3]*u[7]-u[4]*u[6];
        b[3]=u[7]*u[2]-u[8]*u[1]; b[4]=u[8]*u[0]-u[6]*u[2]; b[5]=u[6]*u[1]-u[7]*u[0];
        b[6]=u[1]*u[5]-u[2]*u[4]; b[7]=u[2]*u[3]-u[0]*u[5]; b[8]=u[0]*u[4]-u[1]*u[3];
        double v = u[0]*b[0] + u[1]*b[1] + u[2]*b[2];
        if (std::abs(v) > 1e-15) {
            for (int i=0; i<9; ++i) b[i] /= v;
        } else {
            for (int i=0; i<9; ++i) b[i] = 0.0;
        }
    };

    // Prepare the inverse lattice matrix for MIC
    double inv_sym_unita[9];
    comp_3x3_inv(sym_unita,inv_sym_unita);

    if (tol <= 0.0) tol = sym_tolerance;

    int nops = symmetry_nops();
    symmetry_atom_map.assign(nops, std::vector<int>(nion, -1));

    bool ok = true;

    for (int op_indx=0; op_indx<nops; ++op_indx)
    {
        const auto&   op = symmetry_op(op_indx);
        const double* R  = &op.R[0][0];

        // Start with the provided translation (assuming it's Cartesian for molecules)
        double tx_c = op.t[0];
        double ty_c = op.t[1];
        double tz_c = op.t[2];

        if (is_crystal)
        {
            // If crystal, convert the fractional op.t to Cartesian
            tx_c = sym_unita[0]*op.t[0] + sym_unita[3]*op.t[1] + sym_unita[6]*op.t[2];
            ty_c = sym_unita[1]*op.t[0] + sym_unita[4]*op.t[1] + sym_unita[7]*op.t[2];
            tz_c = sym_unita[2]*op.t[0] + sym_unita[5]*op.t[1] + sym_unita[8]*op.t[2];
        }


        for (int a=0; a<nion; ++a)
        {
            double xa = rion1[3*a+0];
            double ya = rion1[3*a+1];
            double za = rion1[3*a+2];

            // Apply Transformation: x' = R*x + t
            // Using R[row][col] indexing
            //double x = R[0][0]*xa + R[0][1]*ya + R[0][2]*za + tx_c;
            //double y = R[1][0]*xa + R[1][1]*ya + R[1][2]*za + ty_c;
            //double z = R[2][0]*xa + R[2][1]*ya + R[2][2]*za + tz_c;

            double x = R[0]*xa + R[3]*ya + R[6]*za + tx_c;
            double y = R[1]*xa + R[4]*ya + R[7]*za + ty_c;
            double z = R[2]*xa + R[5]*ya + R[8]*za + tz_c;
            /*

            // x_frac = A^{-1} · x_cart
            double xf = inv_sym_unita[0]*xa + inv_sym_unita[3]*ya + inv_sym_unita[6]*za;
            double yf = inv_sym_unita[1]*xa + inv_sym_unita[4]*ya + inv_sym_unita[7]*za;
            double zf = inv_sym_unita[2]*xa + inv_sym_unita[5]*ya + inv_sym_unita[8]*za;
            // x'_frac = R_frac · x_frac + t_frac
            double xpf = R[0]*xf + R[3]*yf + R[6]*zf + op.t[0];
            double ypf = R[1]*xf + R[4]*yf + R[7]*zf + op.t[1];
            double zpf = R[2]*xf + R[5]*yf + R[8]*zf + op.t[2];
            // x'_cart = A · x'_frac
            double x = sym_unita[0]*xpf + sym_unita[3]*ypf + sym_unita[6]*zpf;
            double y = sym_unita[1]*xpf + sym_unita[4]*ypf + sym_unita[7]*zpf;
            double z = sym_unita[2]*xpf + sym_unita[5]*ypf + sym_unita[8]*zpf;
            */

            int found = -1;

            for (int b = 0; b < nion; ++b)
            {
                // 🔴 MUST match element
                // Element check (Critical!)
                if (katm[a] != katm[b]) continue;

                double dx = x - rion1[3*b+0];
                double dy = y - rion1[3*b+1];
                double dz = z - rion1[3*b+2];

                // Apply Minimum Image Convention (MIC)
                if (is_crystal)
                {
                    // Transform displacement to fractional space
                    double dfx = inv_sym_unita[0]*dx + inv_sym_unita[3]*dy + inv_sym_unita[6]*dz;
                    double dfy = inv_sym_unita[1]*dx + inv_sym_unita[4]*dy + inv_sym_unita[7]*dz;
                    double dfz = inv_sym_unita[2]*dx + inv_sym_unita[5]*dy + inv_sym_unita[8]*dz;

                    // Wrap to nearest periodic image
                    dfx -= std::round(dfx);
                    dfy -= std::round(dfy);
                    dfz -= std::round(dfz);

                    // Transform displacement back to Cartesian space
                    dx = sym_unita[0]*dfx + sym_unita[3]*dfy + sym_unita[6]*dfz;
                    dy = sym_unita[1]*dfx + sym_unita[4]*dfy + sym_unita[7]*dfz;
                    dz = sym_unita[2]*dfx + sym_unita[5]*dfy + sym_unita[8]*dfz;
                }


                // Tolerance check (squared distance for speed)
                if (dx*dx + dy*dy + dz*dz < tol*tol)
                {
                    found = b;
                    break;
                }

            }

            //if (found < 0)
            //{
            //    ok = false;
            //    std::cerr << "Symmetry map failed: op_indx=" << op_indx
            //              << " atom=" << a << std::endl;
            //}

            // ← AFTER the b loop, only once per (op, atom)
            if (found < 0) {
                ok = false;
                std::cerr << "Symmetry map failed: op=" << op_indx
                          << " atom=" << a
                          << " R=(" << R[0] << "," << R[1] << "," << R[2] << ","
                          << R[3] << "," << R[4] << "," << R[5] << ","
                          << R[6] << "," << R[7] << "," << R[8] << ")\n"
                          << "   t=(" << tx_c << "," << ty_c << "," << tz_c << ")\n"
                          << "   transformed=(" << x << "," << y << "," << z << ")\n"
                          << "   tol=" << tol << "  is_crystal=" << is_crystal << "\n";
            }


            symmetry_atom_map[op_indx][a] = found;
        }
    }

    if (!ok)
    {
        std::cerr << "WARNING: symmetry_atom_map incomplete — disabling symmetry\n";
        symmetry_atom_map.clear();
    }
}


/*******************************************
 *                                         *
 *      Ion::project_cartesian_vector      *
 *                                         *
 *******************************************/
/**
 * @brief Projects vector fields into the symmetry-adapted basis.
 * 
 * This function takes a vector field (e.g., forces, velocities, or E-fields) 
 * and averages the components across all symmetry-equivalent sites. 
 * 
 * @param v Pointer to the array of vector components (format: x1, y1, z1, x2, y_2, z_2...)
 * 
 * @note Unlike position projection, this function only applies the rotational 
 *       component of the symmetry operations. The translational component (t) 
 *       is intentionally omitted because vectors are invariant under translation.
 *       This makes it the standard method for processing force/stress tensors.
 * 
 * @complexity O(N_ops * N_atoms)
 */
void Ion::project_cartesian_vector(double *v) const
{
    if (symmetry_atom_map.empty()) return;

    int nops = symmetry_nops();
    if (nops <= 1) return;

    std::vector<double> vsum(3*nion, 0.0);

    for (int op_indx=0; op_indx< nops; ++op_indx)
    {
        const auto&  op = symmetry_op(op_indx);
        const double* R = &op.R[0][0];

        for (int a=0; a<nion; ++a)
        {
            int b = symmetry_atom_map[op_indx][a];
            if (b < 0) continue;

            double x = v[3*a+0];
            double y = v[3*a+1];
            double z = v[3*a+2];

            double xr = R[0]*x + R[3]*y + R[6]*z;
            double yr = R[1]*x + R[4]*y + R[7]*z;
            double zr = R[2]*x + R[5]*y + R[8]*z;

            vsum[3*b+0] += xr;
            vsum[3*b+1] += yr;
            vsum[3*b+2] += zr;
        }
    }

    double inv = 1.0 / ((double)nops);
    for (int i = 0; i < 3*nion; ++i)
        v[i] = vsum[i] * inv;
}

/*******************************************
 *                                         *
 *      Ion::symmetrize_stress             *
 *                                         *
 *******************************************/
/**
 * @brief Project a stress tensor onto the point-group symmetry of the system.
 *
 * Symmetrizes a Cartesian second-rank stress tensor by averaging it over the
 * unique rotational parts of the active symmetry operations:
 *
 *     S_sym = (1 / N) sum_g Q_g S Q_g^T
 *
 * where:
 *
 *   - S      is the input Cartesian stress tensor,
 *   - Q_g    is the Cartesian rotation associated with symmetry operation g,
 *   - N      is the number of unique rotational matrices,
 *   - S_sym  is the symmetry-projected stress tensor.
 *
 * For crystalline systems, the symmetry operators stored in @c mysymmetry
 * operate in fractional coordinates. Their rotations are transformed into
 * Cartesian coordinates using the lattice matrix:
 *
 *     Q = A R A^{-1}
 *
 * where @c A is the lattice matrix and @c R is the fractional-coordinate
 * rotation matrix. Fractional translations are ignored because translations
 * do not affect a homogeneous stress tensor.
 *
 * For molecular systems, the stored rotation matrices are assumed to already
 * be Cartesian rotations and are used directly.
 *
 * The input tensor is first symmetrized to remove numerical antisymmetric
 * noise. The output is symmetrized again after projection to remove residual
 * roundoff:
 *
 *     S_ij = S_ji
 *
 * Matrix storage is column-major, consistent with the rest of the @c Ion
 * implementation:
 *
 *     A[i + 3*j] == A(i,j)
 *
 * For a cubic space group such as @c Fd-3m, the resulting tensor should have
 * equal diagonal elements and vanishing off-diagonal elements, subject only
 * to numerical noise:
 *
 *     S_sym = | p  0  0 |
 *             | 0  p  0 |
 *             | 0  0  p |
 *
 * @param[in]  stress_in
 *     Input 3x3 Cartesian stress tensor stored in column-major order.
 *
 * @param[out] stress_out
 *     Output 3x3 symmetry-projected Cartesian stress tensor stored in
 *     column-major order. It may alias @p stress_in only if the implementation
 *     is changed to use a temporary copy before writing the output.
 *
 * @pre
 *     @p stress_in and @p stress_out point to arrays containing at least nine
 *     elements.
 *
 * @pre
 *     For crystalline systems, @c sym_unita must point to a valid nonsingular
 *     3x3 lattice matrix.
 *
 * @note
 *     Symmetry operations with identical rotational parts but different
 *     fractional translations are counted only once. This is important for
 *     centered space groups, where centering translations would otherwise
 *     cause the same Cartesian rotation to be over-weighted.
 *
 * @note
 *     The routine changes only the tensor representation. It does not change
 *     the sign convention, units, lattice derivatives, or stored atomic
 *     coordinates.
 *
 * @note
 *     The function should generally be applied to the physical Cartesian
 *     stress tensor, such as @c sigma, rather than directly to lattice
 *     derivatives such as @c lstress.
 */
void Ion::symmetrize_stress(const double stress_in[9], double stress_out[9]) const
{
   if (!stress_in || !stress_out)
      return;

   const int nops = symmetry_nops();

   if (nops <= 1)
   {
      std::copy(stress_in, stress_in + 9, stress_out);
      return;
   }

   // Column-major 3x3 matrix multiplication:
   // Multiplication: C = A * B
   auto matmul = [](const double A[9], const double B[9], double C[9])
   {
      for (int j=0; j<3; ++j)
      {
         for (int i=0; i<3; ++i)
         {
            C[i+3*j] = 0.0;
            for (int k=0; k<3; ++k)
            {
               C[i+3*j] += A[i+3*k] * B[k+3*j];
            }
         }
      }
   };

   // Transpose: AT=A
   auto transpose = [](const double A[9],
                        double AT[9])
   {
      for (int j=0; j<3; ++j)
      {
         for (int i=0; i<3; ++i)
            AT[i+3*j] = A[j+3*i];
      }
   };

   //Determinant: det = |A| 
   auto determinant = [](const double A[9])
   {
        return
            A[0] * (A[4] * A[8] - A[5] * A[7])
          - A[3] * (A[1] * A[8] - A[2] * A[7])
          + A[6] * (A[1] * A[5] - A[2] * A[4]);
   };

   //Inverse:  A-1 
   auto invert = [&](const double A[9], double Ainv[9])
   {
      const double det = determinant(A);

      if (std::abs(det) < 1.0e-14)
      {
         throw std::runtime_error("Ion::symmetrize_stress: singular lattice");
      }

      const double invdet = 1.0 / det;

      // Column-major inverse
      Ainv[0] =  (A[4] * A[8] - A[7] * A[5]) * invdet;
      Ainv[1] =  (A[7] * A[2] - A[1] * A[8]) * invdet;
      Ainv[2] =  (A[1] * A[5] - A[4] * A[2]) * invdet;

      Ainv[3] =  (A[6] * A[5] - A[3] * A[8]) * invdet;
      Ainv[4] =  (A[0] * A[8] - A[6] * A[2]) * invdet;
      Ainv[5] =  (A[3] * A[2] - A[0] * A[5]) * invdet;

      Ainv[6] =  (A[3] * A[7] - A[6] * A[4]) * invdet;
      Ainv[7] =  (A[6] * A[1] - A[0] * A[7]) * invdet;
      Ainv[8] =  (A[0] * A[4] - A[3] * A[1]) * invdet;
   };

   // Stress should be symmetric. Remove tiny antisymmetric
   // numerical noise before projecting it.
   double S[9];

   for (int j=0; j<3; ++j)
   {
      for (int i=0; i<3; ++i)
      {
          S[i+3*j] = 0.5*(stress_in[i+3*j] + stress_in[j+3*i]);
      }
   }

   // For a crystal:
   //    Q = A R A^{-1}
   // For a molecule, R is already a Cartesian rotation.

   double Ainv[9] = {0.0};

   if (is_crystal)
   {
      if (!sym_unita)
      {
         std::copy(S, S + 9, stress_out);
         return;
      }
      invert(sym_unita, Ainv);
   }

   std::vector<std::array<double, 9>> unique_rotations;

   auto same_rotation = [](const std::array<double, 9>& X, const std::array<double, 9>& Y)
   {
      constexpr double tol = 1.0e-12;

      for (int i=0; i<9; ++i)
      {
         if (std::abs(X[i] - Y[i]) > tol)
            return false;
      }

      return true;
   };

   // Build unique Cartesian rotations. 
   // When projecting a Cartesian stress tensor.
   // Ignore the translation parts of the space-group operations.
   // A homogeneous stress tensor transforms only under the rotation:
   //     S' = Q * S * Q^T
   for (const auto& op : mysymmetry.operators())
   {
      double R[9] = {0.0};

      for (int i=0; i<3; ++i)
      {
         for (int j=0; j<3; ++j)
            R[i+3*j] = op.R[i][j];
      }

      double Q[9] = {0.0};

      if (is_crystal)
      {
         double AR[9] = {0.0};

         matmul(sym_unita, R, AR);
         matmul(AR, Ainv, Q);
      }
      else
      {
         std::copy(R, R + 9, Q);
      }

      std::array<double, 9> Qarray{};

      for (int i=0; i<9; ++i)
          Qarray[i] = Q[i];

      const auto existing =
          std::find_if(
              unique_rotations.begin(),
              unique_rotations.end(),
              [&](const auto& old)
              {
                  return same_rotation(Qarray, old);
              });

      if (existing == unique_rotations.end())
         unique_rotations.push_back(Qarray);
   }

   if (unique_rotations.empty())
   {
      std::copy(S, S + 9, stress_out);
      return;
   }

   double sum[9] = {0.0};

   // S_sym = average(Q S Q^T)
   for (const auto& Qarray : unique_rotations)
   {
      const double* Q = Qarray.data();

      double QT[9] = {0.0};
      double QS[9] = {0.0};
      double QSQ_T[9] = {0.0};

      transpose(Q, QT);
      matmul(Q, S, QS);
      matmul(QS, QT, QSQ_T);

      for (int i=0; i<9; ++i)
        sum[i] += QSQ_T[i];
   }

   const double scale = 1.0 / static_cast<double>(unique_rotations.size());

   for (int i=0; i<9; ++i)
      stress_out[i] = scale * sum[i];

   // Remove final roundoff antisymmetry.
   for (int i=0; i<3; ++i)
   {
      for (int j=i+1; j<3; ++j)
      {
         const double value = 0.5 * (stress_out[i+3*j] + stress_out[j+3*i]);

         stress_out[i+3*j] = value;
         stress_out[j+3*i] = value;
      }
   }
}

/*******************************************
 *                                         *
 *      Ion::symmetrize_lattice            *
 *                                         *
 *******************************************/
/**
 * @brief Project the lattice metric onto the active crystal symmetry.
 *
 * The lattice matrix is stored column-major:
 *
 *     A[i + 3*j] == A(i,j)
 *
 * where the columns of @p A are the Cartesian lattice vectors. The metric
 * tensor is
 *
 *     G = A^T A
 *
 * For each symmetry operation, the fractional rotation R is converted to a
 * Cartesian rotation:
 *
 *     Q = A R A^{-1}
 *
 * The translation part of the space-group operation is ignored. The metric
 * is then projected according to:
 *
 *     G_sym = (1/N) sum_g Q_g G Q_g^T
 *
 * Finally, a Cholesky factor A_sym is constructed such that:
 *
 *     G_sym = A_sym^T A_sym
 *
 * and copied back into @p A.
 *
 * For a cubic crystal such as diamond with Fd-3m symmetry, the resulting
 * lattice is cubic up to numerical precision.
 *
 * @param[in,out] A
 *     3x3 column-major lattice matrix.
 *
 * @note
 *     Operations having the same rotation but different translations are
 *     counted only once. Space-group translations do not transform a
 *     homogeneous lattice metric.
 */
void Ion::symmetrize_lattice(double A[9]) const
{
   if (A == nullptr || symmetry_nops() <= 1)
      return;

   if (!is_crystal)
      return;

   // Column-major matrix multiplication: C = X * Y
   auto matmul3 = [](const double X[9], const double Y[9], double C[9])
   {
      for (int j=0; j<3; ++j)
      {
         for (int i=0; i<3; ++i)
         {
            C[i+3*j] = 0.0;

            for (int k=0; k<3; ++k)
            {
               C[i+3*j] += X[i+3*k]*Y[k+3*j];
            }
         }
      }
   };

   auto transpose3_local = [](const double X[9], double XT[9])
   {
      for (int i=0; i<3; ++i)
      {
         for (int j=0; j<3; ++j)
            XT[i+3*j] = X[j+3*i];
      }
   };

   // Column-major determinant.
   auto determinant3_column_major = [](const double X[9])
   {
      return
          X[0] * (X[4] * X[8] - X[7] * X[5])
        - X[3] * (X[1] * X[8] - X[7] * X[2])
        + X[6] * (X[1] * X[5] - X[4] * X[2]);
   };

   // Column-major 3x3 matrix inverse.
   auto invert3_column_major = [&](const double X[9], double Xinv[9])
   {
      const double det = determinant3_column_major(X);

      if (std::abs(det) < 1.0e-14)
      {
         throw std::runtime_error("Ion::symmetrize_lattice: singular lattice matrix");
      }

      const double invdet = 1.0 / det;

      // Xinv is stored column-major.
      Xinv[0] =  (X[4] * X[8] - X[7] * X[5]) * invdet;
      Xinv[1] =  (X[5] * X[6] - X[3] * X[8]) * invdet;
      Xinv[2] =  (X[3] * X[7] - X[4] * X[6]) * invdet;

      Xinv[3] =  (X[6] * X[5] - X[2] * X[7]) * invdet;
      Xinv[4] =  (X[0] * X[8] - X[6] * X[2]) * invdet;
      Xinv[5] =  (X[2] * X[6] - X[0] * X[5]) * invdet;

      Xinv[6] =  (X[3] * X[5] - X[6] * X[4]) * invdet;
      Xinv[7] =  (X[6] * X[1] - X[0] * X[7]) * invdet;
      Xinv[8] =  (X[0] * X[4] - X[3] * X[1]) * invdet;
   };

   // Compute the original metric: G = A^T A
   double AT[9] = {0.0};
   double G[9]  = {0.0};

   transpose3_local(A, AT);
   matmul3(AT, A, G);

   // Compute A^{-1}
   double Ainv[9] = {0.0};
   invert3_column_major(A, Ainv);

   // Keep only unique Cartesian rotations.
   std::vector<std::array<double, 9>> rotations;

   auto same_rotation = [](const std::array<double, 9>& X, const std::array<double, 9>& Y)
   {
      constexpr double tol = 1.0e-12;

      for (int i=0; i<9; ++i)
      {
         if (std::abs(X[i]-Y[i]) > tol)
            return false;
      }

      return true;
   };

   for (const auto& op : mysymmetry.operators())
   {
      // SymOp::R is indexed as R[i][j]. Convert it to the column-major convention used by this function.
      double R[9] = {0.0};

      for (int i=0; i<3; ++i)
      {
          for (int j=0; j<3; ++j)
              R[i+3*j] = op.R[i][j];
      }

      /*
       * Convert fractional rotation to Cartesian rotation:
       *
       *     Q = A R A^{-1}
       *
       * The translation op.t is intentionally ignored.
       */
      double AR[9] = {0.0};
      double Q[9]  = {0.0};

      matmul3(A, R, AR);
      matmul3(AR, Ainv, Q);

      std::array<double, 9> Qarray{};

      for (int i = 0; i < 9; ++i)
          Qarray[i] = Q[i];

      const auto existing =
          std::find_if(
              rotations.begin(),
              rotations.end(),
              [&](const auto& old_rotation)
              {
                  return same_rotation(Qarray, old_rotation);
              });

      if (existing == rotations.end())
          rotations.push_back(Qarray);
   }

   if (rotations.empty())
       return;

   // Average transformed metrics: G_sym = average(Q G Q^T)
   double Gsum[9] = {0.0};

   for (const auto& Qarray : rotations)
   {
      const double* Q = Qarray.data();

      double QT[9]    = {0.0};
      double QG[9]    = {0.0};
      double QGQT[9]  = {0.0};

      transpose3_local(Q, QT);
      matmul3(Q, G, QG);
      matmul3(QG, QT, QGQT);

      for (int i=0; i<9; ++i)
         Gsum[i] += QGQT[i];
   }

   const double scale = 1.0 / static_cast<double>(rotations.size());

   for (int i=0; i<9; ++i)
       Gsum[i] *= scale;

   // Remove numerical antisymmetry from G_sym.
   for (int i=0; i<3; ++i)
   {
      for (int j=i+1; j<3; ++j)
      {
         const double value = 0.5 * (Gsum[i+3*j] + Gsum[j+3*i]);
         Gsum[i+3*j] = value;
         Gsum[j+3*i] = value;
      }
   }

   /*
    * Reconstruct A from:
    *
    *     Gsum = A_sym^T A_sym
    *
    * Use an upper-triangular Cholesky factor:
    *
    *     A_sym = | a00  a01  a02 |
    *              |  0   a11  a12 |
    *              |  0    0   a22 |
    *
    * in column-major storage.
    */
   constexpr double metric_tol = 1.0e-14;

   const double g00 = Gsum[0];
   const double g01 = Gsum[3];
   const double g02 = Gsum[6];
   const double g11 = Gsum[4];
   const double g12 = Gsum[7];
   const double g22 = Gsum[8];

   if (g00 <= metric_tol)
   {
      throw std::runtime_error("Ion::symmetrize_lattice: invalid metric tensor");
   }

   const double a00 = std::sqrt(g00);
   const double a01 = g01 / a00;
   const double a02 = g02 / a00;

   const double d11 = g11 - a01 * a01;

   if (d11 <= metric_tol)
   {
       throw std::runtime_error(
           "Ion::symmetrize_lattice: metric is not positive definite");
   }

   const double a11 = std::sqrt(d11);

   const double a12 = (g12 - a01 * a02) / a11;

   const double d22 = g22 - a02 * a02 - a12 * a12;

   if (d22 <= metric_tol)
   {
      throw std::runtime_error("Ion::symmetrize_lattice: metric is not positive definite");
   }

   const double a22 = std::sqrt(d22);

   // Store the upper-triangular Cholesky factor column-major.
   A[0] = a00;
   A[1] = 0.0;
   A[2] = 0.0;

   A[3] = a01;
   A[4] = a11;
   A[5] = 0.0;

   A[6] = a02;
   A[7] = a12;
   A[8] = a22;
}


/*******************************************
 *                                         *
 *    Ion::symmetrize_lattice_polar        *
 *                                         *
 *******************************************/
/**
 * @brief Symmetrize the lattice metric while preserving lattice orientation.
 *
 * The lattice matrix is stored column-major:
 *
 *     A[i + 3*j] == A(i,j)
 *
 * and its columns are the Cartesian lattice vectors. The metric tensor is
 *
 *     G = A^T A
 *
 * The metric is projected over the unique Cartesian rotations associated with
 * the active symmetry operations:
 *
 *     G_sym = (1/N) sum_g Q_g G Q_g^T
 *
 * For a crystal, the fractional-space rotation R is converted to Cartesian
 * coordinates using:
 *
 *     Q = A R A^{-1}
 *
 * The translation part of each space-group operation is ignored.
 *
 * The original lattice is polar-decomposed:
 *
 *     A = U P
 *     P = sqrt(A^T A)
 *
 * The symmetrized lattice is reconstructed as:
 *
 *     A_sym = U sqrt(G_sym)
 *
 * Thus, the symmetrized metric is applied while retaining the original
 * lattice orientation. This avoids the axis-aligned triangular lattice
 * produced by a Cholesky reconstruction.
 *
 * @param[in,out] A
 *     Column-major 3x3 lattice matrix.
 *
 * @throws std::runtime_error if the lattice is singular or the symmetrized
 *         metric is not positive definite.
 */
void Ion::symmetrize_lattice_polar(double A[9]) const
{
   if (A == nullptr || symmetry_nops() <= 1)
      return;

   if (!is_crystal)
      return;

   auto matmul3_local = [](const double X[9], const double Y[9], double Z[9])
   {
      for (int j=0; j<3; ++j)
      {
         for (int i=0; i<3; ++i)
         {
            Z[i+3*j] = 0.0;

            for (int k=0; k<3; ++k)
            {
               Z[i+3*j] += X[i+3*k]*Y[k+3*j];
            }
         }
      }
   };

   auto transpose3_local = [](const double X[9], double XT[9])
   {
      for (int i=0; i<3; ++i)
      {
         for (int j=0; j<3; ++j)
            XT[i+3*j] = X[j+3*i];
      }
   };

   auto determinant3_column_major = [](const double X[9])
   {
      return
          X[0] * (X[4] * X[8] - X[7] * X[5])
        - X[3] * (X[1] * X[8] - X[7] * X[2])
        + X[6] * (X[1] * X[5] - X[4] * X[2]);
   };

   auto invert3_column_major = [&](const double X[9], double Xinv[9])
   {
       const double det =
           determinant3_column_major(X);

       if (std::abs(det) < 1.0e-14)
       {
           throw std::runtime_error(
               "Ion::symmetrize_lattice_polar: "
               "singular lattice matrix");
       }

       const double invdet = 1.0 / det;

       Xinv[0] =  (X[4] * X[8] - X[7] * X[5]) * invdet;
       Xinv[1] =  (X[2] * X[7] - X[1] * X[8]) * invdet;
       Xinv[2] =  (X[1] * X[5] - X[2] * X[4]) * invdet;

       Xinv[3] =  (X[5] * X[6] - X[3] * X[8]) * invdet;
       Xinv[4] =  (X[0] * X[8] - X[2] * X[6]) * invdet;
       Xinv[5] =  (X[2] * X[3] - X[0] * X[5]) * invdet;

       Xinv[6] =  (X[3] * X[7] - X[4] * X[6]) * invdet;
       Xinv[7] =  (X[1] * X[6] - X[0] * X[7]) * invdet;
       Xinv[8] =  (X[0] * X[4] - X[3] * X[1]) * invdet;
   };

   /*
    * Compute the symmetric square root and inverse square root of
    * a positive-definite 3x3 matrix using Jacobi diagonalization.
    *
    *     G = V D V^T
    *     sqrt(G)     = V sqrt(D) V^T
    *     invsqrt(G)  = V invsqrt(D) V^T
    */
   auto symmetric_sqrt_and_inverse = [&](const double G[9], double sqrtG[9], double invsqrtG[9])
   {
      double B[9];
      double V[9] = {
         1.0, 0.0, 0.0,
         0.0, 1.0, 0.0,
         0.0, 0.0, 1.0
      };

      for (int i=0; i<9; ++i)
         B[i] = G[i];

      constexpr int max_iterations = 100;
      constexpr double offdiag_tol = 1.0e-14;

      for (int iteration = 0; iteration < max_iterations; ++iteration)
      {
         int p = 0;
         int q = 1;
         double largest = 0.0;

         for (int i=0; i<3; ++i)
         {
             for (int j=i+1; j<3; ++j)
             {
                 const double value = std::abs(B[i+3*j]);

                 if (value > largest)
                 {
                    largest = value;
                    p = i;
                    q = j;
                 }
             }
         }

         if (largest < offdiag_tol)
            break;

         const double app = B[p + 3*p];
         const double aqq = B[q + 3*q];
         const double apq = B[p + 3*q];

         const double angle = 0.5 * std::atan2( 2.0 * apq, aqq - app);

         const double c = std::cos(angle);
         const double s = std::sin(angle);

         double J[9] = {
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
            0.0, 0.0, 1.0
         };

         J[p + 3*p] = c;
         J[q + 3*q] = c;
         J[p + 3*q] = s;
         J[q + 3*p] = -s;

         double JT[9];
         double temp[9];
         double Bnew[9];
         double Vnew[9];

         transpose3_local(J, JT);

         // Bnew = J^T B J
         matmul3_local(JT, B, temp);
         matmul3_local(temp, J, Bnew);

         // Vnew = V J
         matmul3_local(V, J, Vnew);

         for (int i = 0; i < 9; ++i)
         {
             B[i] = Bnew[i];
             V[i] = Vnew[i];
         }
      }

      // Remove residual numerical asymmetry.
      for (int i=0; i<3; ++i)
      {
         for (int j=i+1; j<3; ++j)
         {
            const double value = 0.5 * (B[i+3*j] + B[j+3*i]);

            B[i+3*j] = value;
            B[j+3*i] = value;
         }
      }

      const double eigenvalues[3] = {
          B[0],
          B[4],
          B[8]
      };

      double Dsqrt[9] = {0.0};
      double DinvSqrt[9] = {0.0};

      for (int i = 0; i < 3; ++i)
      {
          double eigenvalue = eigenvalues[i];

          if (eigenvalue < 0.0 && eigenvalue > -1.0e-12)
          {
             eigenvalue = 0.0;
          }

          if (eigenvalue <= 0.0)
          {
             throw std::runtime_error("Ion::symmetrize_lattice_polar: " "metric is not positive definite");
          }

          Dsqrt[i+3*i] = std::sqrt(eigenvalue);
          DinvSqrt[i+3*i] = 1.0 / Dsqrt[i + 3*i];
      }

      double VT[9];
      double temp[9];

      transpose3_local(V, VT);

      // sqrtG = V * sqrt(D) * V^T
      matmul3_local(V, Dsqrt, temp);
      matmul3_local(temp, VT, sqrtG);

      // invsqrtG = V * invsqrt(D) * V^T
      matmul3_local(V, DinvSqrt, temp);
      matmul3_local(temp, VT, invsqrtG);
   };

   // Original metric: G = A^T A
   double AT[9] = {0.0};
   double G[9] = {0.0};

   transpose3_local(A, AT);
   matmul3_local(AT, A, G);

   // Original polar decomposition: A = U P;  P = sqrt(G); U = A invsqrt(G)
   double sqrtG_original[9] = {0.0};
   double invsqrtG_original[9] = {0.0};

   symmetric_sqrt_and_inverse(G,sqrtG_original,invsqrtG_original);

   double U[9] = {0.0};

   matmul3_local(A,invsqrtG_original, U);

   // Build unique Cartesian rotations.
   std::vector<std::array<double, 9>> rotations;

   auto same_rotation = [](const std::array<double, 9>& X, const std::array<double, 9>& Y)
   {
      constexpr double tol = 1.0e-12;

      for (int i=0; i<9; ++i)
      {
         if (std::abs(X[i] - Y[i]) > tol)
             return false;
      }

      return true;
   };

   double Ainv[9] = {0.0};
   invert3_column_major(A, Ainv);

   for (const auto& op : mysymmetry.operators())
   {
      double R[9] = {0.0};

      for (int i = 0; i < 3; ++i)
      {
          for (int j=0; j<3; ++j)
              R[i+3*j] = op.R[i][j];
      }

      // Convert fractional rotation R to Cartesian rotation: Q = A R A^{-1}
      // The translation part op.t is intentionally ignored.
      double AR[9] = {0.0};
      double Q[9] = {0.0};

      matmul3_local(A, R, AR);
      matmul3_local(AR, Ainv, Q);

      std::array<double, 9> Qarray{};

      for (int i=0; i<9; ++i)
         Qarray[i] = Q[i];

      const auto existing =
         std::find_if(
             rotations.begin(),
             rotations.end(),
             [&](const auto& old_rotation)
             {
                return same_rotation(Qarray, old_rotation);
             });

      if (existing == rotations.end())
         rotations.push_back(Qarray);
   }

   if (rotations.empty())
       return;

   // Average transformed metrics: Gsym = average(Q G Q^T)
   double Gsum[9] = {0.0};

   for (const auto& Qarray : rotations)
   {
      const double* Q = Qarray.data();

      double QT[9] = {0.0};
      double QG[9] = {0.0};
      double QGQT[9] = {0.0};

      transpose3_local(Q, QT);
      matmul3_local(Q, G, QG);
      matmul3_local(QG, QT, QGQT);

      for (int i=0; i<9; ++i)
         Gsum[i] += QGQT[i];
   }

   const double scale = 1.0 / static_cast<double>(rotations.size());

   for (int i=0; i<9; ++i)
       Gsum[i] *= scale;

   // Remove numerical antisymmetry from Gsym.
   for (int i=0; i<3; ++i)
   {
      for (int j=i+1; j<3; ++j)
      {
         const double value = 0.5 * (Gsum[i+3*j] + Gsum[j+3*i]);

         Gsum[i+3*j] = value;
         Gsum[j+3*i] = value;
      }
   }

   // Symmetrized positive-definite factor: Psym = sqrt(Gsym)
   double sqrtG_sym[9] = {0.0};
   double invsqrtG_sym[9] = {0.0};

   symmetric_sqrt_and_inverse(Gsum, sqrtG_sym, invsqrtG_sym);

   // Preserve the original polar orientation: Asym = U Psym
   double Asym[9] = {0.0};

   matmul3_local(U, sqrtG_sym, Asym);

   for (int i=0; i<9; ++i)
      A[i] = Asym[i];
}




/*******************************************
 *                                         *
 *      Ion::symmetrize_positions          *
 *                                         *
 *******************************************/
/**
 * @brief Symmetrizes atom positions to strictly satisfy the system's symmetry group.
 * 
 * This function performs a group-averaging of the atomic coordinates. For every 
 * atom in the system, it calculates all symmetry-equivalent positions by applying 
 * the rotation and translation components of the space group operators.
 * 
 * Mathematical approach:
 * 1. Applies the transformation: x' = R*x + t.
 * 2. For crystal systems, applies the Minimum Image Convention (MIC) using the 
 *    inverse lattice matrix to ensure atoms transformed into neighboring unit 
 *    cells are wrapped back into the primary simulation box.
 * 3. Computes the centroid (average) of all symmetry-equivalent sites to 
 *    produce the final symmetric position.
 *
 * @param rion Pointer to a 1D array of size (3 * nion) containing the [x, y, z] 
 *             coordinates of the atoms. The array is modified in-place.
 * 
 * @note This function assumes that the symmetry_atom_map is already correctly 
 *       populated and that the lattice vectors (sym_unita) are properly defined.
 * 
 * @complexity O(N_ops * N_atoms), where N_ops is the number of symmetry operators.
 */
void Ion::symmetrize_positions(double *rion) const
{
    if (symmetry_atom_map.empty()) return;

    int nops = symmetry_nops();
    if (nops <= 1) return;

    // Define the inversion lambda
    auto comp_3x3_inv = [](const double* u, double* b) {
        b[0]=u[4]*u[8]-u[5]*u[7]; b[1]=u[5]*u[6]-u[3]*u[8]; b[2]=u[3]*u[7]-u[4]*u[6];
        b[3]=u[7]*u[2]-u[8]*u[1]; b[4]=u[8]*u[0]-u[6]*u[2]; b[5]=u[6]*u[1]-u[7]*u[0];
        b[6]=u[1]*u[5]-u[2]*u[4]; b[7]=u[2]*u[3]-u[0]*u[5]; b[8]=u[0]*u[4]-u[1]*u[3];
        double v = u[0]*b[0] + u[1]*b[1] + u[2]*b[2];
        if (std::abs(v) > 1e-15) {
            for (int i=0; i<9; ++i) b[i] /= v;
        } else {
            for (int i=0; i<9; ++i) b[i] = 0.0;
        }
    };

    // Prepare the inverse lattice matrix for MIC
    double inv_sym_unita[9];
    comp_3x3_inv(sym_unita,inv_sym_unita);


    auto wrap_half = [](double s) {
        // wrap to [-0.5, 0.5)
        s -= std::floor(s + 0.5);
        return s;
    };


    std::vector<double> rion_sum(3*nion, 0.0);
    std::vector<int>    counts(nion, 0);

    for (int op_indx=0; op_indx< nops; ++op_indx)
    {
        const auto&  op = symmetry_op(op_indx);
        const double* R = &op.R[0][0];

        // Start with the provided translation (assuming it's Cartesian for molecules)
        double tx_c = op.t[0];
        double ty_c = op.t[1];
        double tz_c = op.t[2];

        if (is_crystal)
        {
            // If crystal, convert the fractional op.t to Cartesian
            tx_c = sym_unita[0]*op.t[0] + sym_unita[3]*op.t[1] + sym_unita[6]*op.t[2];
            ty_c = sym_unita[1]*op.t[0] + sym_unita[4]*op.t[1] + sym_unita[7]*op.t[2];
            tz_c = sym_unita[2]*op.t[0] + sym_unita[5]*op.t[1] + sym_unita[8]*op.t[2];
        }

        for (int a=0; a<nion; ++a)
        {
            int b = symmetry_atom_map[op_indx][a];
            if (b < 0) continue;

            double x = rion[3*a+0];
            double y = rion[3*a+1];
            double z = rion[3*a+2];

            double xr = R[0]*x + R[3]*y + R[6]*z + tx_c;
            double yr = R[1]*x + R[4]*y + R[7]*z + ty_c;
            double zr = R[2]*x + R[5]*y + R[8]*z + tz_c;

            double nx = xr; // ... (apply R and T)
            double ny = yr; // ... (apply R and T)
            double nz = zr; // ... (apply R and T)

            // Apply Minimum Image Convention (MIC)

            // MIC: shift (xr,yr,zr) by lattice vectors so it is closest to reference rion[b]
            if (is_crystal)
            {
                const double xref = rion[3*b+0];
                const double yref = rion[3*b+1];
                const double zref = rion[3*b+2];

                // displacement in Cartesian
                double dx = xr - xref;
                double dy = yr - yref;
                double dz = zr - zref;

                // displacement in fractional: df = invA * d
                double dfx = inv_sym_unita[0]*dx + inv_sym_unita[3]*dy + inv_sym_unita[6]*dz;
                double dfy = inv_sym_unita[1]*dx + inv_sym_unita[4]*dy + inv_sym_unita[7]*dz;
                double dfz = inv_sym_unita[2]*dx + inv_sym_unita[5]*dy + inv_sym_unita[8]*dz;

                // wrap to nearest image
                dfx = wrap_half(dfx);
                dfy = wrap_half(dfy);
                dfz = wrap_half(dfz);

                // back to Cartesian: d = A * df
                dx = sym_unita[0]*dfx + sym_unita[3]*dfy + sym_unita[6]*dfz;
                dy = sym_unita[1]*dfx + sym_unita[4]*dfy + sym_unita[7]*dfz;
                dz = sym_unita[2]*dfx + sym_unita[5]*dfy + sym_unita[8]*dfz;

                // corrected candidate near reference
                xr = xref + dx;
                yr = yref + dy;
                zr = zref + dz;
            }


            rion_sum[3*b+0] += xr;
            rion_sum[3*b+1] += yr;
            rion_sum[3*b+2] += zr;             
            counts[b] += 1;
        }
    }

    // normalize per-atom by actual contribution count
    for (int b = 0; b < nion; ++b)
    {
        const int c = counts[b];
        if (c <= 0) continue; // or keep as-is / error

        const double invc = 1.0 / double(c);
        rion[3*b+0] = rion_sum[3*b+0] * invc;
        rion[3*b+1] = rion_sum[3*b+1] * invc;
        rion[3*b+2] = rion_sum[3*b+2] * invc;
    }

}


/*******************************************
 *                                         *
 *      Ion::symmetrize_ion_array          *
 *                                         *
 *******************************************/
/**
 * @brief A private helper to symmetrize any coordinate array.
 * This encapsulates the "Shift $\rightarrow$ Symmetrize $\rightarrow$ Unshift" workflow.
 * 
 * @param r_array Pointer to the array of coordinates (rion1, rion2, etc.)
 */
void Ion::symmetrize_ion_array(double* r_array) 
{
    if (!r_array) return;

    // 1. Calculate the COM for this specific array
    double cx = 0, cy = 0, cz = 0;
    for (int i = 0; i < nion; ++i) {
        cx += r_array[i * 3 + 0];
        cy += r_array[i * 3 + 1];
        cz += r_array[i * 3 + 2];
    }
    cx /= nion;
    cy /= nion;
    cz /= nion;

    // 2. Shift all atoms so the COM is at the origin
    for (int i = 0; i < nion; ++i) {
        r_array[i * 3 + 0] -= cx;
        r_array[i * 3 + 1] -= cy;
        r_array[i * 3 + 2] -= cz;
    }

    // 3. Perform the symmetry operation (your existing logic)
    // Note: This assumes symmetrize_array handles the spatial transformation
    symmetrize_positions(r_array); 

    // 4. Shift atoms back to the original COM position
    for (int i = 0; i < nion; ++i) {
        r_array[i * 3 + 0] += cx;
        r_array[i * 3 + 1] += cy;
        r_array[i * 3 + 2] += cz;
    }
}

// Your public API calls now become incredibly clean:
/*******************************************
 *                                         *
 *      Ion::symmetrize_rion1              *
 *                                         *
 *******************************************/
void Ion::symmetrize_rion1()  
{ 
    if (symmetry_atom_map.empty()) return;
    symmetrize_ion_array(rion1);
}

/*******************************************
 *                                         *
 *      Ion::symmetrize_rion2              *
 *                                         *
 *******************************************/
void Ion::symmetrize_rion2()  
{ 
    if (symmetry_atom_map.empty()) return;
    symmetrize_ion_array(rion2);
}

/*******************************************
 *                                         *
 *      Ion::symmetrize_by_spg             *
 *                                         *
 *******************************************/
/**
 * @brief Project a fourth-rank elastic stiffness tensor onto the
 *        space-group symmetry of the crystal.
 *
 * This routine symmetrizes a Cartesian elastic tensor by averaging it
 * over the unique Cartesian rotations associated with the active
 * symmetry operations of the space group:
 *
 * @f[
 *    C^{\mathrm{sym}}_{ijkl}
 *       = \frac{1}{N} \sum_{g} Q_g C Q_g^{\,T} Q_g^{\,T} Q_g^{\,T}
 * @f]
 *
 * More explicitly, for each Cartesian rotation @f$Q_g@f$:
 *
 * @f[
 *    (Q_g C Q_g^{\,T} Q_g^{\,T} Q_g^{\,T})_{ijkl}
 *      = \sum_{p,q,r,s} Q_{g,ip} Q_{g,jq} Q_{g,kr} Q_{g,ls}\,
 *                       C_{pqrs}
 * @f]
 *
 * where:
 *
 *   - @f$C@f$               is the input fourth-rank Cartesian elastic
 *                           tensor,
 *   - @f$Q_g@f$             is the Cartesian rotation associated with
 *                           space-group operation @f$g@f$,
 *   - @f$N@f$               is the number of **unique** rotational
 *                           matrices (translations are ignored — they
 *                           do not affect a homogeneous rank-4 tensor),
 *   - @f$C^{\mathrm{sym}}@f$ is the symmetry-projected elastic tensor.
 *
 * For crystalline systems, the symmetry operators stored in
 * @c mysymmetry operate in fractional coordinates. Their rotations are
 * transformed to Cartesian coordinates using the lattice matrix:
 *
 * @f[
 *    Q_g = A\, R_g\, A^{-1}
 * @f]
 *
 * where @f$A@f$ is the lattice matrix (stored in @c sym_unita, in the
 * column-major convention @f$A[i+3j] = A(i,j)@f$) and @f$R_g@f$ is the
 * fractional-coordinate rotation matrix of operation @f$g@f$. The
 * translation part of each space-group operation is ignored because a
 * homogeneous deformation does not depend on it.
 *
 * For molecular systems, the stored rotation matrices are assumed to be
 * Cartesian rotations and are used directly (the lattice transformation
 * @f$Q = A R A^{-1}@f$ is bypassed).
 *
 * **Crystal-system consequences.** For a cubic space group such as
 * @c Fd-3m, the projection forces the elastic tensor to satisfy the
 * cubic relations (in Voigt notation):
 *
 * @f[
 *    C_{11} = C_{22} = C_{33}, \qquad
 *    C_{12} = C_{13} = C_{23}, \qquad
 *    C_{44} = C_{55} = C_{66}
 * @f]
 *
 * and zeroes the remaining components. More generally, the projection
 * enforces the elastic-tensor form required by the crystal system:
 * tetragonal, trigonal, hexagonal, orthorhombic, monoclinic, or
 * triclinic.
 *
 * **Operation ordering.** The projection is applied to a tensor that has
 * already been pre-symmetrized by @c enforce_elastic_tensor_symmetries
 * (the eight minor/major index symmetries). Because the space-group
 * rotations preserve the intrinsic symmetries, the two operations
 * commute; but applying the intrinsic symmetries first is the
 * recommended order so that the averaging is performed on a tensor whose
 * index symmetry is already clean.
 *
 * **Storage layout.** @p C_tensor is a flat 81-element array with the
 * @f$(i,j)@f$ pair as the row index and the @f$(k,l)@f$ pair as the
 * column index, i.e. the 9x9 contraction of the fourth-rank tensor:
 *
 *     C_tensor[(3*i + j)*9 + (3*k + l)]  ==  C_{ijkl}
 *
 * with @f$i,j,k,l \in \{0,1,2\}@f$. The 3x3 Cartesian component index is
 * encoded as @f$3i+j@f$ (row-major within each pair), so the full
 * 81-element array is laid out as a 9x9 matrix in row-major order. This
 * is the same layout used by @c Ion::enforce_elastic_tensor_symmetries
 * and by @c driver_elastic_strain.
 *
 * **No-op conditions.** The routine returns immediately without
 * touching @p C_tensor in either of the following cases:
 *
 *   - @p C_tensor is a null pointer,
 *   - @c symmetry_nops() <= 1 (the identity is the only symmetry
 *     operation — there is nothing to project against).
 *
 * @param[in,out] C_tensor
 *     Pointer to the 81-element elastic tensor in the 9x9 layout
 *     described above. On entry it holds the input tensor; on exit it
 *     holds the symmetry-projected tensor. The modification is
 *     **in place**.
 *
 * @pre
 *     @p C_tensor points to an array of at least 81 doubles.
 *
 * @pre
 *     For crystalline systems, @c sym_unita must point to a valid
 *     nonsingular 3x3 lattice matrix. If the lattice is singular, the
 *     caller should expect either an exception (if the underlying
 *     inversion throws) or an unmodified tensor (depending on the
 *     implementation of the inverse helper).
 *
 * @note
 *     Symmetry operations with identical rotational parts but different
 *     fractional translations are counted only once (the rotations are
 *     deduplicated to within a tolerance of @f$10^{-12}@f$). This is
 *     important for centered space groups (such as @c Fd-3m with four
 *     centering translations), where centering translations would
 *     otherwise cause the same Cartesian rotation to be over-weighted.
 *
 * @note
 *     This routine performs the **space-group** projection only. The
 *     intrinsic minor and major symmetries of the elastic tensor must
 *     be enforced separately by @c Ion::enforce_elastic_tensor_symmetries.
 *     While the operations commute, applying the intrinsic symmetries
 *     first is the recommended convention.
 *
 * @note
 *     The routine changes only the tensor representation. It does not
 *     change the sign convention, units, or any other state in the
 *     @c Ion object.
 *
 * @note
 *     The projection does **not** verify the physical admissibility of
 *     the resulting tensor (positive definiteness, Born stability
 *     criteria). It is purely a symmetry projection.
 *
 * @note
 *     The tensor layout (9x9 row-major, @f$(i,j)@f$ as row and
 *     @f$(k,l)@f$ as column) is the same layout used by
 *     @c Ion::enforce_elastic_tensor_symmetries and by
 *     @c driver_elastic_strain. If the layout is ever changed, all
 *     three must be updated together.
 *
 * @see Ion::enforce_elastic_tensor_symmetries
 * @see Ion::symmetrize_stress
 * @see driver_elastic_strain
 */
void Ion::symmetrize_by_spg(double *C_tensor)
{
   if (!C_tensor) return;
   if (symmetry_nops() <= 1) return;   // no symmetry

   // Build unique Cartesian rotations Q = A R A^{-1} (for crystals)
   // — same logic as symmetrize_stress, but for each Q, apply rank-4 rotation:
   //   C' = Q C Q^T Q^T Q^T
   //   i.e., C'[i,j,k,l] = Σ Q[i,p] Q[j,q] Q[k,r] Q[l,s] C[p,q,r,s]

   // ... the matmul / invert helpers (same as symmetrize_stress)
   // Column-major 3x3 matrix multiplication:
   // Multiplication: C = A * B
   auto matmul = [](const double A[9], const double B[9], double C[9])
   {
      for (int j=0; j<3; ++j)
      {
         for (int i=0; i<3; ++i)
         {
            C[i+3*j] = 0.0;
            for (int k=0; k<3; ++k)
            {
               C[i+3*j] += A[i+3*k] * B[k+3*j];
            }
         }
      }
   };


   //Determinant: det = |A|
   auto determinant = [](const double A[9])
   {
        return
            A[0] * (A[4] * A[8] - A[5] * A[7])
          - A[3] * (A[1] * A[8] - A[2] * A[7])
          + A[6] * (A[1] * A[5] - A[2] * A[4]);
   };

   //Inverse:  A-1
   auto invert = [&](const double A[9], double Ainv[9])
   {
      const double det = determinant(A);

      if (std::abs(det) < 1.0e-14)
      {
         throw std::runtime_error("Ion::symmetrize_by_spg: singular lattice");
      }

      const double invdet = 1.0 / det;

      // Column-major inverse
      Ainv[0] =  (A[4] * A[8] - A[7] * A[5]) * invdet;
      Ainv[1] =  (A[7] * A[2] - A[1] * A[8]) * invdet;
      Ainv[2] =  (A[1] * A[5] - A[4] * A[2]) * invdet;

      Ainv[3] =  (A[6] * A[5] - A[3] * A[8]) * invdet;
      Ainv[4] =  (A[0] * A[8] - A[6] * A[2]) * invdet;
      Ainv[5] =  (A[3] * A[2] - A[0] * A[5]) * invdet;

      Ainv[6] =  (A[3] * A[7] - A[6] * A[4]) * invdet;
      Ainv[7] =  (A[6] * A[1] - A[0] * A[7]) * invdet;
      Ainv[8] =  (A[0] * A[4] - A[3] * A[1]) * invdet;
   };
                                                                                                                                                                                  

   // ... the Q_g construction (same as symmetrize_stress)
   // --- The lattice inverse (for crystals) ---
   double Ainv[9] = {0.0};
   if (is_crystal)
   {
      if (!sym_unita)
         return;   // no lattice — leave the tensor unmodified
      invert(sym_unita, Ainv);
   }

   // --- Build the unique Cartesian rotations Q_g = A R_g A^{-1} ---
   std::vector<std::array<double, 9>> unique_rotations;

   auto same_rotation = [](const std::array<double, 9>& X, const std::array<double, 9>& Y)
   {
      constexpr double tol = 1.0e-12;
      for (int i=0; i<9; ++i)
         if (std::abs(X[i] - Y[i]) > tol) return false;
      return true;
   };

   for (const auto& op : mysymmetry.operators())
   {
      // Fractional rotation R (from the symmetry operation)
      double R[9] = {0.0};
      for (int i=0; i<3; ++i)
         for (int j=0; j<3; ++j)
            R[i+3*j] = op.R[i][j];

      // Q = A R A^{-1} (crystal) or Q = R (molecule)
      double Q[9] = {0.0};
      if (is_crystal)
      {
         double AR[9] = {0.0};
         matmul(sym_unita, R, AR);
         matmul(AR, Ainv, Q);
      }
      else
      {
         std::copy(R, R + 9, Q);
      }

      std::array<double, 9> Qarray{};
      for (int i=0; i<9; ++i) Qarray[i] = Q[i];

      // Deduplicate: keep only the first occurrence of each unique rotation
      const auto existing = std::find_if(
          unique_rotations.begin(), unique_rotations.end(),
          [&](const auto& old) { return same_rotation(Qarray, old); });

      if (existing == unique_rotations.end())
         unique_rotations.push_back(Qarray);
   }

   if (unique_rotations.empty())
      return;   // no unique rotations — leave the tensor unmodified

   // The 9x9 layout: C[(3*i+j)*9 + (3*k+l)]
   // Average over the unique Q's:
   double C_sum[81] = {0.0};
   for (const auto& Q : unique_rotations)
   {
      double C_rot[81] = {0.0};
      for (int i=0; i<3; ++i)
      for (int j=0; j<3; ++j)
      for (int k=0; k<3; ++k)
      for (int l=0; l<3; ++l)
      {
         double val = 0.0;
         for (int p=0; p<3; ++p)
         for (int q=0; q<3; ++q)
         for (int r=0; r<3; ++r)
         for (int s=0; s<3; ++s)
            val += Q[3*i+p] * Q[3*j+q] * Q[3*k+r] * Q[3*l+s]
                 * C_tensor[ (3*p+q)*9 + (3*r+s) ];
         C_rot[ (3*i+j)*9 + (3*k+l) ] = val;
      }
      for (int idx=0; idx<81; ++idx) C_sum[idx] += C_rot[idx];
   }
   const double invN = 1.0 / unique_rotations.size();
   for (int idx=0; idx<81; ++idx) C_tensor[idx] = invN * C_sum[idx];
}

/*******************************************
 *                                         *
 *  Ion::enforce_elastic_tensor_symmetries *
 *                                         *
 *******************************************/
/**
 * @brief Enforce the intrinsic minor and major symmetries of a
 *        fourth-rank elastic tensor.
 *
 * A physically admissible elastic stiffness tensor @f$C_{ijkl}@f$ must
 * satisfy two sets of index symmetries that follow from the definition
 * of the elastic energy as a second derivative of the total energy with
 * respect to the symmetric strain:
 *
 *   - **Minor symmetries** (from the symmetry of the strain tensor
 *     @f$\varepsilon_{ij} = \varepsilon_{ji}@f$):
 *     @f[
 *        C_{ijkl} = C_{jikl} = C_{ijlk} = C_{jilk}
 *     @f]
 *     The first two index slots may be exchanged, and independently the
 *     last two index slots may be exchanged.
 *
 *   - **Major symmetry** (from the symmetry of the Hessian, i.e.
 *     @f$\partial^2 E / \partial\varepsilon_{ij}\partial\varepsilon_{kl}
 *        = \partial^2 E / \partial\varepsilon_{kl}\partial\varepsilon_{ij}@f$):
 *     @f[
 *        C_{ijkl} = C_{klij}
 *     @f]
 *     The pair @f$(i,j)@f$ may be exchanged with the pair @f$(k,l)@f$.
 *
 * Together these generate a group of **eight** index permutations:
 *
 *     (i,j,k,l), (j,i,k,l), (i,j,l,k), (j,i,l,k),
 *     (k,l,i,j), (l,k,i,j), (k,l,j,i), (l,k,j,i)
 *
 * This routine replaces each component of @p C_tensor by the arithmetic
 * mean of its eight symmetry-equivalent components:
 *
 * @f[
 *    C^{\mathrm{sym}}_{ijkl}
 *       = \frac{1}{8}\Big(
 *            C_{ijkl} + C_{jikl} + C_{ijlk} + C_{jilk}
 *          + C_{klij} + C_{lkij} + C_{klji} + C_{lkji}
 *         \Big)
 * @f]
 *
 * The operation is **idempotent**: applying it twice produces the same
 * result. It is also **linear** and **symmetry-preserving**: any tensor
 * that already satisfies the eight symmetries is returned unchanged
 * (up to roundoff).
 *
 * **Typical use.** The tensor passed in is usually the raw finite-
 * difference result @f$C_{ijkl} = H_{ijkl}/V@f$ (see
 * @c driver_elastic_strain), which carries small violations of the
 * index symmetries from the finite-difference truncation error and
 * from the numerical tolerance of the stress evaluation. This routine
 * removes those violations before the space-group projection
 * (@c symmetrize_by_spg) is applied and before the Voigt 6x6 matrix
 * is constructed.
 *
 * **Storage layout.** @p C_tensor is a flat 81-element array with the
 * @f$(i,j)@f$ pair as the row index and the @f$(k,l)@f$ pair as the
 * column index, i.e. the 9x9 contraction of the fourth-rank tensor:
 *
 *     C_tensor[(3*i + j)*9 + (3*k + l)]  ==  C_{ijkl}
 *
 * with @f$i,j,k,l \in \{0,1,2\}@f$. The 3x3 Cartesian component index
 * is encoded as @f$3i+j@f$ (row-major within each pair), so the full
 * 81-element array is laid out as a 9x9 matrix in row-major order.
 * The Voigt-reduced 6x6 matrix is extracted later by the caller using
 * the standard Voigt map @f$(xx,yy,zz,yz,xz,xy) \leftrightarrow (0,1,2,3,4,5)@f$.
 *
 * @param[in,out] C_tensor
 *     Pointer to the 81-element elastic tensor in the 9x9 layout
 *     described above. On entry it holds the raw tensor; on exit it
 *     holds the symmetrized tensor. The modification is **in place**.
 *     A null pointer is ignored (the routine returns immediately
 *     without touching memory).
 *
 * @pre
 *     @p C_tensor points to an array of at least 81 doubles.
 *
 * @note
 *     The caller must apply this routine **before** @c symmetrize_by_spg
 *     if the space-group projection is to be used. The two operations
 *     commute mathematically (the space-group rotations preserve the
 *     minor and major symmetries), but applying the intrinsic symmetries
 *     first ensures that any subsequent averaging is performed on a
 *     tensor whose index symmetry is already clean.
 *
 * @note
 *     This routine does **not** perform the space-group projection.
 *     It only enforces the symmetries that every elastic tensor must
 *     satisfy regardless of crystal system. The additional point-group
 *     or space-group symmetries (e.g. the cubic relation
 *     @f$C_{11} = C_{22} = C_{33}@f$ for an Fd-3m crystal) are imposed
 *     by @c Ion::symmetrize_by_spg.
 *
 * @note
 *     This routine does **not** verify the physical admissibility of the
 *     resulting tensor (e.g. positive definiteness, Born stability
 *     criteria). It is purely a symmetry projection.
 *
 * @note
 *     The tensor layout (9x9 row-major, @f$(i,j)@f$ as row and
 *     @f$(k,l)@f$ as column) is the same layout used by
 *     @c Ion::symmetrize_by_spg and by @c driver_elastic_strain. If the
 *     layout is ever changed, both routines must be updated together.
 *
 * @see Ion::symmetrize_by_spg
 * @see driver_elastic_strain
 */
void Ion::enforce_elastic_tensor_symmetries(double *C_tensor)
{
   if (!C_tensor) return;

   // The C_tensor is the 81-element C_ijkl (3x3x3x3 or 9x9 — pick one layout)
   // Apply the 8-fold average:
   // C_ijkl = C_jikl = C_ijlk = C_klij
   double C_out[81];
   for (int i=0; i<3; ++i)
   for (int j=0; j<3; ++j)
   for (int k=0; k<3; ++k)
   for (int l=0; l<3; ++l)
   {
      // The 8 permutations
      C_out[ (3*i+j)*9 + (3*k+l) ] = 0.125 * (
           C_tensor[ (3*i+j)*9 + (3*k+l) ]
         + C_tensor[ (3*j+i)*9 + (3*k+l) ]
         + C_tensor[ (3*i+j)*9 + (3*l+k) ]
         + C_tensor[ (3*j+i)*9 + (3*l+k) ]
         + C_tensor[ (3*k+l)*9 + (3*i+j) ]
         + C_tensor[ (3*l+k)*9 + (3*i+j) ]
         + C_tensor[ (3*k+l)*9 + (3*j+i) ]
         + C_tensor[ (3*l+k)*9 + (3*j+i) ]
      );
   }
   for (int idx=0; idx<81; ++idx) C_tensor[idx] = C_out[idx];
}




/*******************************************
 *                                         *
 *      Ion::symmetrize_rion2              *
 *                                         *
 *******************************************/
/*
void Ion::symmetrize_rion2()
{
    if (symmetry_atom_map.empty()) return;

    double cx = 0.0, cy = 0.0, cz = 0.0;

    for (int a = 0; a < nion; ++a)
    {
        cx += rion2[3*a+0];
        cy += rion2[3*a+1];
        cz += rion2[3*a+2];
    }
    cx /= nion;
    cy /= nion;
    cz /= nion;

    for (int a = 0; a < nion; ++a)
    {
        rion2[3*a+0] -= cx;
        rion2[3*a+1] -= cy;
        rion2[3*a+2] -= cz;
    }

    symmetrize_positions(rion2);

    for (int a = 0; a < nion; ++a)
    {
        rion2[3*a+0] += cx;
        rion2[3*a+1] += cy;
        rion2[3*a+2] += cz;
    }
}
*/

/*******************************************
 *                                         *
 *      Ion::print_symmetry_atom_map       *
 *                                         *
 *******************************************/
/**
 * @brief Prints the atom-to-atom symmetry mapping matrix to the standard output.
 * 
 * This function iterates through the symmetry group operations and prints 
 * the permutation indices. Each row represents a symmetry operation, 
 * and each column represents the destination atom index after the 
 * operation is applied to the source atom.
 * 
 * @note Complexity: O(N_ops * N_atoms), where N_ops is the number of 
 *       symmetry operations and N_atoms is the number of atoms in the system.
 * @usage Primarily used for debugging the application of the point group.
 */
void Ion::print_symmetry_atom_map(std::ostream &out) const
{
    int nops = symmetry_atom_map.size();

    out << "Symmetry atom map:\n";
    for (int op = 0; op < nops; ++op)
    {
        out << "op " << op << ": ";
        for (int a = 0; a < nion; ++a)
            out << symmetry_atom_map[op][a] << " ";
        out << "\n";
    }
}


/*******************************************
 *                                         *
 *      Ion::compute_molecular_thermo      *
 *                                         *
 *******************************************/
/**
 * @brief High-level wrapper for molecular thermochemistry.
 *
 * This routine extracts all required molecular properties from the Ion object,
 * performs unit conversions, determines rotor type, and calls the core
 * thermochemistry routine.
 *
 * Responsibilities:
 *  - Determine molecular mass
 *  - Extract symmetry number (sigma)
 *  - Classify rotor type (atom / linear / nonlinear)
 *  - Convert inertia tensor to amu*Å^2
 *  - Call util_molecular_thermochemistry()
 */
void Ion::compute_molecular_thermo(const std::vector<double>& freq_cm,
                                   double freq_scale,
                                   double temperature,
                                   double pressure,
                                   double total_energy,
                                   std::ostream& out)
{
    // ----------------------------
    // Molecular mass (amu)
    // ----------------------------
    double mol_mass = this->total_mass();

    // ----------------------------
    // Symmetry number
    // ----------------------------
    int sigma = this->symmetry().sigma();
    if (sigma < 1) sigma = 1;

    // ----------------------------
    // Inertia (convert to amu*A^2)
    // ----------------------------
    double inertia_amuA2[3];
    for (int i = 0; i < 3; ++i)
        inertia_amuA2[i] = this->inertia_moments[i] * pwdft::units::ME_TO_AMU * pwdft::units::BOHR2_TO_ANG2;
        //inertia_amuA2[i] = this->inertia_moments[i] * 1.0 / 1822.888486209;  
        // assuming internal units = me * bohr^2 → convert to amu*Å^2
        // adjust if your internal units differ


    // ----------------------------
    // Rotor classification
    // ----------------------------
    int nat = this->nion;

    int rotor_type = 2; // default nonlinear

    if (nat == 1)
    {
        rotor_type = 0; // atom
    }
    else
    {
        // detect linear: one very small moment
        double Imin = std::min({inertia_amuA2[0],
                                inertia_amuA2[1],
                                inertia_amuA2[2]});

        double Imax = std::max({inertia_amuA2[0],
                                inertia_amuA2[1],
                                inertia_amuA2[2]});

        // deted linear
        if (Imin < 1e-3 * Imax)
           rotor_type = 1; // linear

        //detect rest 
        else
        {
           std::array<double,3> I = { inertia_amuA2[0], inertia_amuA2[1], inertia_amuA2[2] };
           std::sort(I.begin(), I.end());
           const double tol_rel = 1e-3;
           auto approx_equal = [&](double a, double b) { return std::fabs(a - b) < tol_rel * std::max({1.0, std::fabs(a), std::fabs(b)}); };

           if (approx_equal(I[0], I[1]) && approx_equal(I[1], I[2]))
           {
              double spread = std::fabs(I[2] - I[0]) / I[2];

              //if (spread < 1e-5)
              if (spread < 1e-3)
                 rotor_type = 2; // rotor_class = "spherical top";
              else
                 rotor_type = 3; //rotor_class = "near-spherical top";
           }
           else if (approx_equal(I[0], I[1]))
              rotor_type = 4; //rotor_class = "oblate symmetric top";
           else if (approx_equal(I[1], I[2]))
              rotor_type = 5; //rotor_class = "prolate symmetric top";
           else
              rotor_type = 6; //rotor_class = "asymmetric top";
       }
    }

    // ----------------------------
    // Call core routine
    // ----------------------------
    thermo = util_molecular_thermochemistry(freq_cm,
                                   freq_scale,
                                   temperature,
                                   mol_mass,
                                   pressure,
                                   sigma,
                                   rotor_type,
                                   inertia_amuA2,
                                   &out);

}



/***********************************************
 *                                             *
 *    Ion::transform_positions_with_lattice    *
 *                                             *
 ***********************************************/
/**
 * @brief Transform ionic positions to a new lattice while preserving
 *        their fractional coordinates.
 *
 * For each position:
 *
 *     s       = A_old^{-1} r_old
 *     r_new   = A_new s
 *
 * Both lattice matrices use column-major storage, with lattice vectors
 * stored as columns. The ionic positions @c rion1 and @c rion2 are updated.
 *
 * Velocities are not transformed because @c rion0 stores Cartesian
 * velocities rather than positions.
 *
 * @param[in] unita_old
 *     Original 3x3 column-major lattice matrix.
 *
 * @param[in] unita_new
 *     New 3x3 column-major lattice matrix.
 *
 * @throws std::runtime_error
 *     If the old lattice is singular.
 */
void  Ion::transform_positions_with_lattice(const double unita_old[9], const double unita_new[9])
{
   if (unita_old == nullptr || unita_new == nullptr)
   {
       throw std::invalid_argument(
           "Ion::transform_positions_with_lattice: "
           "null lattice pointer");
   }

   // Copy the lattice matrices so the function also works safely if
   // the input arrays alias internal storage that may be modified later.
   double Aold[9];
   double Anew[9];

   for (int i=0; i<9; ++i)
   {
      Aold[i] = unita_old[i];
      Anew[i] = unita_new[i];
   }

   // Column-major determinant:
   //     A = | A0 A3 A6 |
   //         | A1 A4 A7 |
   //         | A2 A5 A8 |
   const double det = Aold[0] * (Aold[4] * Aold[8] - Aold[7] * Aold[5])
                    - Aold[3] * (Aold[1] * Aold[8] - Aold[7] * Aold[2])
                    + Aold[6] * (Aold[1] * Aold[5] - Aold[4] * Aold[2]);

   if (std::abs(det) < 1.0e-14)
   {
       throw std::runtime_error(
           "Ion::transform_positions_with_lattice: "
           "old lattice is singular");
   }

   // Inverse of the old column-major lattice matrix.
   const double invdet = 1.0 / det;

   double Aold_inv[9];

   Aold_inv[0] = (Aold[4] * Aold[8] - Aold[7] * Aold[5]) * invdet;
   Aold_inv[1] = (Aold[2] * Aold[7] - Aold[1] * Aold[8]) * invdet;
   Aold_inv[2] = (Aold[1] * Aold[5] - Aold[2] * Aold[4]) * invdet;
   Aold_inv[3] = (Aold[5] * Aold[6] - Aold[3] * Aold[8]) * invdet;
   Aold_inv[4] = (Aold[0] * Aold[8] - Aold[6] * Aold[2]) * invdet;
   Aold_inv[5] = (Aold[2] * Aold[3] - Aold[0] * Aold[5]) * invdet;
   Aold_inv[6] = (Aold[3] * Aold[7] - Aold[6] * Aold[4]) * invdet;
   Aold_inv[7] = (Aold[1] * Aold[6] - Aold[0] * Aold[7]) * invdet;
   Aold_inv[8] = (Aold[0] * Aold[4] - Aold[3] * Aold[1]) * invdet;

   // Transform one Cartesian position:
   //     s = Aold_inv * r_old
   //     r = Anew     * s
   auto transform_array = [&](double* positions) {
      if (positions == nullptr)
          return;

      for (int atom = 0; atom < nion; ++atom)
      {
         const double x = positions[3 * atom + 0];
         const double y = positions[3 * atom + 1];
         const double z = positions[3 * atom + 2];

         // Old Cartesian position -> fractional position.
         const double sx = Aold_inv[0]*x + Aold_inv[3]*y + Aold_inv[6]*z;
         const double sy = Aold_inv[1]*x + Aold_inv[4]*y + Aold_inv[7]*z;
         const double sz = Aold_inv[2]*x + Aold_inv[5]*y + Aold_inv[8]*z;

         // Fractional position -> new Cartesian position.
         positions[3 * atom + 0] = Anew[0]*sx + Anew[3]*sy + Anew[6]*sz;
         positions[3 * atom + 1] = Anew[1]*sx + Anew[4]*sy + Anew[7]*sz;
         positions[3 * atom + 2] = Anew[2]*sx + Anew[5]*sy + Anew[8]*sz;
      }
   };

   // rion1 and rion2 are Cartesian position arrays.
   transform_array(rion1);
   transform_array(rion2);

   // rion_incell0 is also a position-like buffer, if it has already
   //    been initialized. It is safer to regenerate it later with:
   // 
   //      set_rion_incell(1, new_lattice);
   //  
   //    so it is intentionally not transformed here.
}


/***********************************************
 *                                             *
 *    Ion::update_constraint_lattice           *
 *                                             *
 ***********************************************/
void Ion::update_constraint_lattice(const double unita_new[9])
{
   if (mybond != nullptr)
      mybond->update_lattice(unita_new);

   if (mybondings != nullptr)
      mybondings->update_lattice(unita_new);

   // Add this if ion_angle/ion_cbond are enabled in Ion.
   /*
   if (myangle != nullptr)
      myangle->update_lattice(unita_new);

   if (mycbond != nullptr)
      mycbond->update_lattice(unita_new);
   */

}



} // namespace pwdft
