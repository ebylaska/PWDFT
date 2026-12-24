#ifndef _IONS_HPP_
#define _IONS_HPP_

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <memory>

//#include        "iofmt.hpp"
//#include	"rtdb.hpp"
#include "Control2.hpp"
#include "ion_bond.hpp"
//#include "ion_cbond.hpp"
//#include "ion_angle.hpp"
#include "ion_bondings.hpp"
#include "ion_rcovalent.hpp"
#include "Symmetry.hpp"
#include "PointGroupCharacterTables.hpp"
#include "util_thermo.hpp"
#include "util_vdos_thermo.hpp"
#include "units.hpp"


namespace pwdft {


class Ion {

  char *atomarray;

  bool has_constraints = false;
  bool has_bond_constraints = false;
  bool has_bondings_constraints = false;
  ion_bond     *mybond;
  //ion_cbond    *mycbond;
  //ion_angle    *myangle;
  ion_bondings *mybondings;
  ThermoResults thermo;
  Symmetry mysymmetry;

  std::vector<std::vector<int>> equivalent_atoms;
  std::vector<std::vector<int>> symmetry_atom_map;

  double *rion1_orig = nullptr;
  bool has_backup = false;


public:
   int ion_total_charge;
   int nion, nkatm; // number of ions
   int *katm;       // element ID number
   int *natm;
   double *charge, *zv_psp;
   double *mass;
   double *dti;
   double *rion0, *rion1, *rion2; // coordinates of ions
   double *rion_incell0;
   double *vionhalf;              // temp velocities
   double *fion1;                 // forces of ions
   double time_step;

   double *rion_sym; 


   //dispersion and grimme2
   std::string disp_options;
   bool disp_on = false;
   double *ua_disp;

   bool   is_grimme2 = false;
   int    nion_grimme2;
   int    *indx_grimme2;
   double *rion_grimme2;
 
   /* init_ke variables */
   int ke_count, seed, Tf;
   double ekg, eki0, eki1, ke_total, kg_total, mass_total;
   double kb = 3.16679e-6;
   double g_dof = 1.0;
 
   bool fix_translation = true;
   bool dof_translation = false;
 
   bool fix_rotation = false;
   bool dof_rotation = false;

   bool is_crystal = false;

   //Molecular point group and Space group symmetry
   double sym_tolerance = 0.001;
   double inertia_tensor[9], inertia_axes[9], inertia_moments[3];
   std::string rotation_type;
   std::string group_name,true_name;
   int group_rank;

   std::unique_ptr<PointGroupCharacterTable> character_table;

   //Space group symmetry unita
   double *sym_unita = nullptr;

 
   /* Constructors */
   // Ion(RTDB&, Control2&);
   Ion(std::string, Control2 &);
 
   /* destructor */
   ~Ion() {
     delete[] katm;
     delete[] natm;
     delete[] atomarray;
     delete[] charge;
     delete[] zv_psp;
     delete[] mass;
     delete[] dti;
     delete[] rion0;
     delete[] rion1;
     delete[] rion2;
     delete[] rion_incell0;
     delete[] vionhalf;
     delete[] fion1;
     delete[] rion_sym;
     if (rion1_orig) delete[] rion1_orig;
     delete mybond;
     //delete mycbond;
     //delete myangle;
     delete mybondings;
     if (is_grimme2)
     {
        delete[] indx_grimme2;
        delete[] rion_grimme2;
     }
   }
 
   /* functions */
 
   void shift() {
      for (auto i=0; i<(3*nion); ++i)
         rion0[i] = rion1[i];
      for (auto i=0; i<(3*nion); ++i)
         rion1[i] = rion2[i];
   }
   void shift21() {
      // for (auto i=0; i<(3*nion); ++i) rion1[i] = rion2[i];
      std::memcpy(rion1, rion2, 3 * nion * sizeof(double));
   }
   void vshift() {
      for (auto i = 0; i < (3 * nion); ++i)
         rion0[i] = vionhalf[i];
   }

   void shiftsym1() {
      if (!has_backup)
      {
         if (!rion1_orig) rion1_orig = new double[3*nion];
         std::memcpy(rion1_orig, rion1, 3*nion*sizeof(double));
         std::memcpy(rion1, rion_sym, 3*nion*sizeof(double));
         has_backup = true;
      }
   }
   void restore_rion1() {
      if (has_backup)
      {
         std::memcpy(rion1, rion1_orig, 3*nion*sizeof(double));
         has_backup = false;
      }
   }
 
   char *symbol(const int i) { return &atomarray[3*katm[i]]; }
   char *atom(const int ia) { return &atomarray[3*ia]; }
   double amu(const int i) const { return mass[i]*pwdft::units::ME_TO_AMU; }
   std::vector<double> amus() const
   {
      std::vector<double> amass(nion);
      for (int i = 0; i < nion; ++i)
          amass[i] = amu(i);
      return amass;
   }
   void writefilename(std::string &);
   void writejsonstr(std::string &);
   double rion(int i, int ii) { return rion1[3*ii+i]; }
   double vion(int i, int ii) { return rion0[3*ii+i]; }
   double fion(int i, int ii) { return fion1[3*ii+i]; }
   double rion_incell(int i, int ii) { return rion_incell0[3*ii+i]; }
   void set_rion_incell(const int ,double *);
   void get_position(int i, double *r) {
      r[0] = rion1[3*i];
      r[1] = rion1[3*i+1];
      r[2] = rion1[3*i+2];
   }
 
   int ndof() {
      int dof = 3*nion - 6;
      if (dof_translation) dof += 3;
      if (dof_rotation)    dof += 3;
      if (dof < 1)         dof = 1;
      return dof;
   }
   void remove_absolute_com_translation();
   void remove_com_translation();
   void remove_rotation();
 
   double total_mass() {
      double tmass = 0.0;
      for (auto ii = 0; ii < nion; ++ii)
         tmass += mass[ii];
      return tmass;
   }
   double gc(int i) {
      double ss = 0.0;
      for (auto ii = 0; ii < nion; ++ii)
         ss += rion1[3 * ii + i];
      return ss / ((double)nion);
   }
   double vgc(int i) {
      double ss = 0.0;
      for (auto ii = 0; ii < nion; ++ii)
         ss += rion0[3 * ii + i];
      return ss / ((double)nion);
   }
   double com(int i) {
      double tmass = 0.0;
      double ss = 0.0;
      for (auto ii = 0; ii < nion; ++ii) {
         tmass += mass[ii];
        ss += mass[ii] * rion1[3 * ii + i];
      }
      return ss / tmass;
   }
   double vcom(int i) {
      double tmass = 0.0;
      double ss = 0.0;
      for (auto ii = 0; ii < nion; ++ii) {
         tmass += mass[ii];
         ss += mass[ii] * rion0[3 * ii + i];
      }
      return ss / tmass;
   }
 
   double ke() {
      double eki = 0.0;
      for (auto ii = 0; ii < nion; ++ii) {
         eki += 0.5*mass[ii]*( rion0[3*ii]*rion0[3*ii] 
                             + rion0[3*ii+1]*rion0[3*ii+1] 
                             + rion0[3*ii+2]*rion0[3*ii+2]);
      }
      return eki;
   }
 
   double ke_com() {
     double tmass = 0.0;
     double vgx = 0.0;
     double vgy = 0.0;
     double vgz = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       tmass += mass[ii];
       vgx += mass[ii] * rion0[3 * ii];
       vgy += mass[ii] * rion0[3 * ii + 1];
       vgz += mass[ii] * rion0[3 * ii + 2];
     }
     vgx /= tmass;
     vgy /= tmass;
     vgz /= tmass;
 
     return 0.5 * tmass * (vgx * vgx + vgy * vgy + vgz * vgz);
   }
 
   double Temperature() {
     return (2.0 * (ke_total / ((double)ke_count)) / g_dof / kb);
   }
   double com_Temperature() {
     return (2.0 * (kg_total / ((double)ke_count)) / kb);
   }
 
   double ion_ion_energy() 
   {
      double eion=0.0;
      for (auto ii=0; ii<(nion-1); ++ii) 
      {
         double qii = zv_psp[katm[ii]];
         for (auto jj=ii+1; jj<nion; ++jj) 
         {
            double qjj = zv_psp[katm[jj]];
            double x = rion1[3*ii]   - rion1[3*jj];
            double y = rion1[3*ii+1] - rion1[3*jj+1];
            double z = rion1[3*ii+2] - rion1[3*jj+2];
            double r = std::sqrt(x*x + y*y + z*z);
            if (r>1.0e-6) 
               eion += qii*qjj/r;
         }
      }
      return eion;
   }
 
   void ion_ion_force(double *fion) 
   {
      for (auto ii=0; ii<(nion-1); ++ii) 
      {
         double qii = zv_psp[katm[ii]];
         for (auto jj=ii+1; jj<nion; ++jj) 
         {
            double qjj = zv_psp[katm[jj]];
            double x = rion1[3 * ii] - rion1[3 * jj];
            double y = rion1[3 * ii + 1] - rion1[3 * jj + 1];
            double z = rion1[3 * ii + 2] - rion1[3 * jj + 2];
            double r = std::sqrt(x * x + y * y + z * z);
            if (r > 1.0e-6) 
            {
               double v = qii * qjj / (r * r * r);
               fion[3 * ii] += (x * v);
               fion[3 * ii + 1] += (y * v);
               fion[3 * ii + 2] += (z * v);
              
               fion[3 * jj] -= (x * v);
               fion[3 * jj + 1] -= (y * v);
               fion[3 * jj + 2] -= (z * v);
            }
         }
      }
   }
 
   void optimize_step(const double *fion) {
     for (auto ii = 0; ii < nion; ++ii) {
       double alpha = sqrt(dti[ii]);
       rion2[3 * ii] = rion1[3 * ii] + alpha * fion[3 * ii];
       rion2[3 * ii + 1] = rion1[3 * ii + 1] + alpha * fion[3 * ii + 1];
       rion2[3 * ii + 2] = rion1[3 * ii + 2] + alpha * fion[3 * ii + 2];
     }
   }
 
   void Verlet_step(const double *fion, const double alpha) {
     double sa1 = 1.0 / (2.0 - alpha);
     double sa2 = alpha / (2.0 - alpha);
 
     // Generate R(t+delta) = r2
     for (auto ii = 0; ii < nion; ++ii) {
       double scale = sa1 * dti[ii];
       rion2[3*ii]   = 2*sa1*rion1[3*ii]   - sa2*rion0[3*ii]   + scale*fion[3*ii];
       rion2[3*ii+1] = 2*sa1*rion1[3*ii+1] - sa2*rion0[3*ii+1] + scale*fion[3*ii+1];
       rion2[3*ii+2] = 2*sa1*rion1[3*ii+2] - sa2*rion0[3*ii+2] + scale*fion[3*ii+2];
     }
 
     // remove translation
     if (fix_translation) remove_com_translation();
 
     // remove rotation
     if (fix_rotation) remove_rotation();
 
     // update current velocities - place in r0
     double h = 1.0/(2.0*time_step);
     for (auto i=0; i<(3*nion); ++i)
        rion0[i] = h*(rion2[i] - rion0[i]);
 
     // add current kinetic energies to running averages
     eki1 = this->ke();
     ekg = this->ke_com();
     ++ke_count;
     ke_total += eki1;
     kg_total += ekg;
   }
 
   void vVerlet_step(const double fion[], const double fion1[]) {
     double sa = 1.0 / time_step;
     for (auto ii = 0; ii < nion; ++ii) {
       double scale = 0.5 * sa * dti[ii];
       vionhalf[3 * ii] = rion0[3 * ii] + scale * (fion1[3 * ii] + fion[3 * ii]);
       vionhalf[3 * ii + 1] =
           rion0[3 * ii + 1] + scale * (fion1[3 * ii + 1] + fion[3 * ii + 1]);
       vionhalf[3 * ii + 2] =
           rion0[3 * ii + 2] + scale * (fion1[3 * ii + 2] + fion[3 * ii + 2]);
     }
 
     // ***** impose molecular constraints - need to implement rattle here***
   }
 
   void Newton_step(const double *fion, const double alpha) {
     // Generate R(t+delta) = r2
     for (auto ii = 0; ii < nion; ++ii) {
       double scale = 0.5 * dti[ii];
       rion2[3 * ii] = rion1[3 * ii] + alpha * time_step * rion0[3 * ii] +
                       scale * fion[3 * ii];
       rion2[3 * ii + 1] = rion1[3 * ii + 1] +
                           alpha * time_step * rion0[3 * ii + 1] +
                           scale * fion[3 * ii + 1];
       rion2[3 * ii + 2] = rion1[3 * ii + 2] +
                           alpha * time_step * rion0[3 * ii + 2] +
                           scale * fion[3 * ii + 2];
     }
 
     // remove translation
     if (fix_translation)
       remove_com_translation();
 
     // add current kinetic energies to running averages
     eki1 = this->ke();
     ekg = this->ke_com();
     ++ke_count;
     ke_total += eki1;
     kg_total += ekg;
   }
 
   void Nose_step(const double ssr, const double *fion) {
     // Generate R(t+delta) = r2
     double smr = 2.0*ssr-1.0;
     for (auto ii = 0; ii < nion; ++ii) {
        double scale = ssr * dti[ii];
        rion2[3*ii]   = 2*ssr*rion1[3*ii]   - smr*rion0[3*ii]   + scale*fion[3*ii];
        rion2[3*ii+1] = 2*ssr*rion1[3*ii+1] - smr*rion0[3*ii+1] + scale*fion[3*ii+1];
        rion2[3*ii+2] = 2*ssr*rion1[3*ii+2] - smr*rion0[3*ii+2] + scale*fion[3*ii+2];
     }
 
     // remove translation
     if (fix_translation)
       remove_com_translation();
 
     // remove rotation
     if (fix_rotation)
       remove_rotation();
 
     // update current velocities - place in r0
     double h = 1.0 / (2.0 * time_step);
     for (auto i = 0; i < (3 * nion); ++i)
       rion0[i] = h * (rion2[i] - rion0[i]);
 
     // add current kinetic energies to running averages
     eki1 = this->ke();
     ekg = this->ke_com();
     ++ke_count;
     ke_total += eki1;
     kg_total += ekg;
   }
 
   void fixed_step(const double alpha, const double *fion) {
      for (auto i = 0; i < (3*nion); ++i)
         rion2[i] = rion1[i] + alpha * fion[i];
   }

   //void fixed_step(const double alpha, const double *fion);
   //void fixed_step(const double alpha, const double *fion, const double unita[9]);
 
   void set_zv_psp(const int ia, const double zv) { zv_psp[ia] = zv; }
   double total_zv() {
     double tcharge = 0.0;
     for (auto ia = 0; ia < nkatm; ++ia)
       tcharge += zv_psp[ia] * natm[ia];
     return tcharge;
   }
 
   double xrms() {
     double dx, dy, dz;
     double xx = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       dx = rion1[3 * ii] - rion0[3 * ii];
       dy = rion1[3 * ii + 1] - rion0[3 * ii + 1];
       dz = rion1[3 * ii + 2] - rion0[3 * ii + 2];
       xx += dx * dx + dy * dy + dz * dz;
     }
     return sqrt(xx) / ((double)nion);
   }
 
   double xmax() {
     double dx, dy, dz, x, xx;
     double yy = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       dx = rion1[3 * ii] - rion0[3 * ii];
       dy = rion1[3 * ii + 1] - rion0[3 * ii + 1];
       dz = rion1[3 * ii + 2] - rion0[3 * ii + 2];
       xx = dx * dx + dy * dy + dz * dz;
       x = sqrt(xx);
       if (x > yy)
         yy = x;
     }
     return yy;
   }
 
   std::string print_bond_angle_torsions() {
      return ion_print_bond_angle_torsions(nion, katm, atomarray, rion1);
   }
 
   double com_fion(const double *fion, const int i) {
     double tmass = 0.0;
     double ss = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       tmass += mass[ii];
       ss += mass[ii] * fion[3 * ii + i];
     }
     return ss / tmass;
   }
 
   void remove_com_fion(double *fion) {
     double tmass = 0.0;
     double gx = 0.0;
     double gy = 0.0;
     double gz = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       tmass += mass[ii];
       gx += mass[ii] * fion[3 * ii];
       gy += mass[ii] * fion[3 * ii + 1];
       gz += mass[ii] * fion[3 * ii + 2];
     }
     gx /= tmass;
     gy /= tmass;
     gz /= tmass;
     for (auto ii = 0; ii < nion; ++ii) {
       fion[3 * ii] -= gx;
       fion[3 * ii + 1] -= gy;
       fion[3 * ii + 2] -= gz;
     }
   }
 
   double max_fion(const double *fion) {
     double x, xx;
     double y = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       xx = fion[3 * ii] * fion[3 * ii] + fion[3 * ii + 1] * fion[3 * ii + 1] +
            fion[3 * ii + 2] * fion[3 * ii + 2];
       x = sqrt(xx);
       if (x > y)
         y = x;
     }
     return y;
   }
 
   double rms_fion(const double *fion) {
     double ss = 0.0;
     for (auto ii = 0; ii < nion; ++ii) {
       ss += fion[3*ii]*fion[3*ii] + fion[3*ii+1]*fion[3*ii+1] + fion[3*ii+2]*fion[3*ii+2];
     }
     return sqrt(ss) / ((double)nion);
   }

   // ion contraints access functions
   bool has_ion_constraints() {return has_constraints;}
   bool has_ion_bond_constraints()     {return has_bond_constraints;}
   bool has_ion_bondings_constraints() {return has_bondings_constraints;}
   double energy_ion_bond_constraints()    { return mybond->energy();}
   double energy_ion_bondings_constraints() { return mybondings->energy();}
   std::string print_constraints(const int);

   void add_contraint_force(double *fion) {
      if (has_constraints) {
          double econstraint = 0.0;
         if (has_bond_constraints)     econstraint += mybond->energyfion(fion);
         if (has_bondings_constraints) econstraint += mybondings->energyfion(fion);
      }
   }
   double add_contraint_energyforce(double *fion) {
      double econstraint = 0.0;
      if (has_constraints) {
         if (has_bond_constraints)     econstraint += mybond->energyfion(fion);
         if (has_bondings_constraints) econstraint += mybondings->energyfion(fion);
      }
      return econstraint;
   }



   // ion dispersion access functions
   bool has_ion_disp() {return disp_on;}
   double disp_energy();
   void disp_force(double *);
   void disp_stress(double *);

   //symmetry operations
   int symmetry_number_ops0() { return group_rank; };
   //void sym_get_cart_op(const int opnum, double *matrix)
   //ion_sym_get_op(const int opnum, double *matrix)
   //void symmetry_apply_op(const int opnum, const double *ks, double *ks1)
   std::string symmetry_group_name() { return group_name; }

   // access symmetry object
   Symmetry& symmetry() { return mysymmetry; }
   const Symmetry& symmetry() const { return mysymmetry; }


   // number of symmetry operations
   int symmetry_nops() const { return mysymmetry.order(); }

   const std::vector<SymOp>& symmetry_ops() const { return mysymmetry.operators(); }

   const SymOp& symmetry_op(int i) const { return mysymmetry.operators()[i]; }

   void build_equivalent_atoms(double tol=1e-3);
   const std::vector<std::vector<int>>& get_equivalent_atoms() const;

   bool has_symmetry() const { return symmetry_nops() > 1; }

   void build_symmetry_atom_map(double tol = -1.0);
   const std::vector<std::vector<int>>& get_symmetry_atom_map() const { return symmetry_atom_map; }

   void project_cartesian_vector(double *v) const;
   void symmetrize_stress(const double stress_in[9], double stress_out[9]) const;
   void symmetrize_lattice(double unita[9]) const;
   void symmetrize_lattice_polar(double A[9]) const;

   void symmetrize_positions(double *rion) const;
   void symmetrize_ion_array(double* r_array);
   void symmetrize_rion1();
   void symmetrize_rion2();
   void symmetrize_by_spg(double *C_tensor);
   void enforce_elastic_tensor_symmetries(double *C_tensor);

   void print_symmetry_atom_map(std::ostream &out) const;

   std::string print_symmetry_group();
   std::string print_symmetry_group(std::string);
   void print_symmetry_ops(std::ostream &out);
   void print_symmetry_check(std::ostream &out);
   void print_rion_sym(std::ostream &out);


   const PointGroupCharacterTable* get_character_table();
   void set_group_name(const std::string& );

   void compute_molecular_thermo(const std::vector<double>&, double, double, double, double, std::ostream&);

   void compute_solid_thermo(const int npoints, 
                             double *efn_dos, 
                             const double scalefreq, 
                             const double threshfreq_cm, 
                             const std::vector<double> temperatures, 
                             std::ostream& coutput)
   {
      auto thermos = pwdft::util_vdos_thermo(nion,
                                             npoints,
                                             efn_dos,
                                             scalefreq,
                                             threshfreq_cm,
                                             temperatures,
                                             coutput);
      thermo = thermos[0];
   }

   const ThermoResults& fetch_thermo() const { return thermo; }


   void  transform_positions_with_lattice(const double *, const double *);
   void update_constraint_lattice(const double unita_new[9]);


};
} // namespace pwdft

#endif
