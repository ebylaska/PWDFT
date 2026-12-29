#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <cctype>
#include <optional>
#include <cstdlib>
#include <set>
#include <chrono>
#include <ctime>

#include "json.hpp"
#include "parsestring.hpp"

using json = nlohmann::json;
// using ordered_json = nlohmann::ordered_json;
// using json = nlohmann::ordered_json;

namespace pwdft {

json periodic_table_mass = json::parse(
    "{ \"H\"  : 1.008, \"He\" : 4.0026, \"Li\" : 7.016, \"Be\" : 9.01218, "
    "\"B\"  : 11.00931, \"C\"  : 12.0, \"N\"  : 14.00307, \"O\"  : 15.99491, "
    "\"F\"  : 18.9984, \"Ne\" : 19.99244, \"Na\" : 22.9898, \"Mg\" : 23.98504, "
    "\"Al\" : 26.98154, \"Si\" : 27.97693, \"P\"  : 30.97376, \"S\"  : "
    "31.97207, \"Cl\" : 34.96885, \"Ar\" : 39.9624, \"K\"  : 38.96371, \"Ca\" "
    ": 39.96259, \"Sc\" : 44.95592, \"Ti\" : 45.948, \"V\"  : 50.9440, \"Cr\" "
    ": 51.9405, \"Mn\" : 54.9381, \"Fe\" : 55.9349, \"Co\" : 58.9332, \"Ni\" : "
    "57.9353, \"Cu\" : 62.9298, \"Zn\" : 63.9291, \"Ga\" : 68.9257, \"Ge\" : "
    "73.9219, \"As\" : 74.9216, \"Se\" : 78.9183, \"Br\" : 79.9165, \"Kr\" : "
    "83.912, \"Rb\" : 84.9117, \"Sr\" : 87.9056, \"Y\"  : 88.9054, \"Zr\" : "
    "89.9043, \"Nb\" : 92.9060, \"Mo\" : 97.9055, \"Tc\" : 97.9072, \"Ru\" : "
    "101.9037, \"Rh\" : 102.9048, \"Pd\" : 105.9032, \"Ag\" : 106.90509, "
    "\"Cd\" : 113.9036, \"In\" : 114.9041, \"Sn\" : 117.9018, \"Sb\" : "
    "120.9038, \"Te\" : 129.9067, \"I\"  : 126.9004, \"Xe\" : 131.9042, \"Cs\" "
    ": 132.9051, \"Ba\" : 137.9050, \"La\" : 138.9061, \"Ce\" : 139.9053, "
    "\"Pr\" : 140.9074, \"Nd\" : 143.9099, \"Pm\" : 144.9128, \"Sm\" : "
    "151.9195, \"Eu\" : 152.920, \"Gd\" : 157.9241, \"Tb\" : 159.9250, \"Dy\" "
    ": 163.9288, \"Ho\" : 164.9303, \"Er\" : 165.930, \"Tm\" : 168.9344, "
    "\"Yb\" : 173.9390, \"Lu\" : 174.9409, \"Hf\" : 179.9468, \"Ta\" : "
    "180.948, \"W\"  : 183.9510, \"Re\" : 186.9560, \"Os\" : 189.9586, \"Ir\" "
    ": 192.9633, \"Pt\" : 194.9648, \"Au\" : 196.9666, \"Hg\" : 201.9706, "
    "\"Tl\" : 204.9745, \"Pb\" : 207.9766, \"Bi\" : 208.9804, \"Po\" : "
    "209.9829, \"At\" : 210.9875, \"Rn\" : 222.0175, \"Fr\" : 223.0198, \"Ra\" "
    ": 226.0254, \"Ac\" : 227.0278, \"Th\" : 232.0382, \"Pa\" : 231.0359, "
    "\"U\"  : 238.0508, \"Np\" : 237.0482, \"Pu\" : 244.0642, \"Am\" : "
    "243.0614, \"Cm\" : 247.0704, \"Bk\" : 247.0703, \"Cf\" : 251.0796, \"Es\" "
    ": 252.0829, \"Fm\" : 257.0950, \"Md\" : 258.0986, \"No\" : 259.1009, "
    "\"Lr\" : 262.1100, \"Rf\" : 261.1087, \"Ha\" : 262.1138, \"Sg\" : "
    "266.1219, \"Bh\" : 262.1229, \"Hs\" : 267.1318, \"Mt\" : 268.1388 }");


json periodic_table_isotope_mass = json::parse(R"(
    { "H"  : 1.00782503223, "He" : 4.00260325413, "Li" : 7.0160034366, "Be" : 9.012183065,
  "B"  : 11.00930536, "C"  : 12.00000000000, "N"  : 14.00307400443, "O"  : 15.99491461957,
  "F"  : 18.99840316273, "Ne" : 19.9924401762, "Na" : 22.9897692820, "Mg" : 23.985041697,
  "Al" : 26.98153853, "Si" : 27.97692653465, "P"  : 30.97376199842, "S"  : 31.9720711744,
  "Cl" : 34.968852682, "Ar" : 39.9623831237, "K"  : 38.9637064864, "Ca" : 39.962590863,
  "Sc" : 44.95590828, "Ti" : 47.94794198, "V"  : 50.94395704, "Cr" : 51.94050623,
  "Mn" : 54.93804391, "Fe" : 55.93493633, "Co" : 58.93319429, "Ni" : 57.93534241,
  "Cu" : 62.92959772, "Zn" : 63.92914201, "Ga" : 68.9255735, "Ge" : 73.921177761,
  "As" : 74.92159457, "Se" : 79.9165218, "Br" : 78.9183376, "Kr" : 83.9114977282,
  "Rb" : 84.9117897379, "Sr" : 87.9056125, "Y"  : 88.9058403, "Zr" : 89.9046977,
  "Nb" : 92.9063730, "Mo" : 97.90540482, "Tc" : 98.0, "Ru" : 101.9043441,
  "Rh" : 102.9054980, "Pd" : 105.9034804, "Ag" : 106.9050916, "Cd" : 113.9033651,
  "In" : 114.9038788, "Sn" : 119.9022016, "Sb" : 120.9038120, "Te" : 129.906222748,
  "I"  : 126.9044719, "Xe" : 131.9041550856, "Cs" : 132.9054519610, "Ba" : 137.9052470,
  "La" : 138.9063563, "Ce" : 139.9054431, "Pr" : 140.9076576, "Nd" : 141.9077290,
  "Pm" : 145.0, "Sm" : 151.9197397, "Eu" : 152.9212380, "Gd" : 157.9241123,
  "Tb" : 158.9253547, "Dy" : 163.9291819, "Ho" : 164.9303288, "Er" : 165.9302995,
  "Tm" : 168.9342179, "Yb" : 173.9388664, "Lu" : 174.9407752, "Hf" : 179.9465570,
  "Ta" : 180.9479958, "W"  : 183.95093092, "Re" : 186.9557501, "Os" : 191.9614770,
  "Ir" : 192.9629216, "Pt" : 194.9647917, "Au" : 196.96656879, "Hg" : 201.9706434,
  "Tl" : 204.9744278, "Pb" : 207.9766525, "Bi" : 208.9803991, "Th" : 232.0380558,
  "Pa" : 231.0358842, "U"  : 238.0507884 })");


json periodic_table_Z = json::parse(
    "{ \"H\"  : 1, \"He\" : 2, \"Li\" : 3, \"Be\" : 4, \"B\"  : 5, \"C\"  : 6, "
    "\"N\"  : 7, \"O\"  : 8, \"F\"  : 9, \"Ne\" : 10, \"Na\" : 11, \"Mg\" : "
    "12, \"Al\" : 13, \"Si\" : 14, \"P\"  : 15, \"S\"  : 16, \"Cl\" : 17, "
    "\"Ar\" : 18, \"K\"  : 19, \"Ca\" : 20, \"Sc\" : 21, \"Ti\" : 22, \"V\"  : "
    "23, \"Cr\" : 24, \"Mn\" : 25, \"Fe\" : 26, \"Co\" : 27, \"Ni\" : 28, "
    "\"Cu\" : 29, \"Zn\" : 30, \"Ga\" : 31, \"Ge\" : 32, \"As\" : 33, \"Se\" : "
    "34, \"Br\" : 35, \"Kr\" : 36, \"Rb\" : 37, \"Sr\" : 38, \"Y\"  : 39, "
    "\"Zr\" : 40, \"Nb\" : 41, \"Mo\" : 42, \"Tc\" : 43, \"Ru\" : 44, \"Rh\" : "
    "45, \"Pd\" : 46, \"Ag\" : 47, \"Cd\" : 48, \"In\" : 49, \"Sn\" : 50, "
    "\"Sb\" : 51, \"Te\" : 52, \"I\"  : 53, \"Xe\" : 54, \"Cs\" : 55, \"Ba\" : "
    "56, \"La\" : 57, \"Ce\" : 58, \"Pr\" : 59, \"Nd\" : 60, \"Pm\" : 61, "
    "\"Sm\" : 62, \"Eu\" : 63, \"Gd\" : 64, \"Tb\" : 65, \"Dy\" : 66, \"Ho\" : "
    "67, \"Er\" : 68, \"Tm\" : 69, \"Yb\" : 70, \"Lu\" : 71, \"Hf\" : 72, "
    "\"Ta\" : 73, \"W\"  : 74, \"Re\" : 75, \"Os\" : 76, \"Ir\" : 77, \"Pt\" : "
    "78, \"Au\" : 79, \"Hg\" : 80, \"Tl\" : 81, \"Pb\" : 82, \"Bi\" : 83, "
    "\"Po\" : 84, \"At\" : 85, \"Rn\" : 86, \"Fr\" : 87, \"Ra\" : 88, \"Ac\" : "
    "89, \"Th\" : 90, \"Pa\" : 91, \"U\"  : 92, \"Np\" : 93, \"Pu\" : 94, "
    "\"Am\" : 95, \"Cm\" : 96, \"Bk\" : 97, \"Cf\" : 98, \"Es\" : 99, \"Fm\" : "
    "100, \"Md\" : 101, \"No\" : 102, \"Lr\" : 103, \"Rf\" : 104, \"Ha\" : "
    "105, \"Sg\" : 106, \"Bh\" : 107, \"Hs\" : 108, \"Mt\" : 109 }");



static std::string iso8601_utc_now()
{
    std::time_t t = std::time(nullptr);
    std::tm tm = *std::gmtime(&t);
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm);
    return std::string(buf);
}



static bool is_integer(const std::string& s)
{
    if (s.empty()) return false;
    char* end = nullptr;
    std::strtol(s.c_str(), &end, 10);
    return (*end == '\0');
}



/**************************************************
 *                                                *
 *                parse_lat_to_unita              *
 *                                                *
 **************************************************/

static std::vector<double> parse_lat_to_unita(std::vector<double> lat) {
  double conv = 0.017453292519943; // conv=pi/180.0
  std::vector<double> cang = {lat[3] * conv, lat[4] * conv, lat[5] * conv};
  std::vector<double> gmat = {lat[0] * lat[0],
                              lat[1] * lat[0] * cos(cang[2]),
                              lat[2] * lat[0] * cos(cang[1]),
                              lat[0] * lat[1] * cos(cang[2]),
                              lat[1] * lat[1],
                              lat[2] * lat[1] * cos(cang[0]),
                              lat[0] * lat[2] * cos(cang[1]),
                              lat[1] * lat[2] * cos(cang[0]),
                              lat[2] * lat[2]};
  double deter3 = gmat[0] * (gmat[4] * gmat[8] - gmat[7] * gmat[5]) -
                  gmat[3] * (gmat[1] * gmat[8] - gmat[7] * gmat[2]) +
                  gmat[6] * (gmat[1] * gmat[5] - gmat[4] * gmat[2]);
  double vol = sqrt(deter3);

  double c1 = cos(cang[0]);
  double c2 = cos(cang[1]);
  double s2 = sin(cang[1]);
  double c3 = cos(cang[2]);

  return {lat[0] * s2,
          0.0,
          lat[0] * c2,
          lat[1] * (c3 - c1 * c2) / s2,
          (vol / (lat[0] * lat[2] * s2)),
          lat[1] * c1,
          0.0,
          0.0,
          lat[2]};
}

/**************************************************
 *                                                *
 *                parse_geometry                  *
 *                                                *
 **************************************************/

static json parse_geometry(json geom, int *curptr,
                           std::vector<std::string> lines) 
{
  json geomjson;

  int cur = *curptr;
  int center = 1;
  int autoz = 0;
  int autosym = 0;
  int autospace = 0;
  int primitive_requested = 0;
  // double angs_to_au = 1.0/0.52917715;
  double angs_to_au = 1.88972598858;
  double conv = angs_to_au;
  std::vector<std::string> ss;
  std::string geometry = "geometry";


  static const std::set<std::string> reserved = {
     "au","a.u.","bo","an","nm","na","pm","pi",
     "units","center","nocenter",
     "autoz","noautoz",
     "autosym","noautosym",
     "autospace","noautospace",
     "primitive","noprimitive"
  };

  ss = mystring_split0(lines[cur]);
  if (ss.size() > 1) 
  {
     std::string candidate = mystring_lowercase(ss[1]);
     if (!reserved.count(candidate))
        geometry = ss[1];
  }


  //auto tokens = mystring_split0(mystring_lowercase(lines[cur]));
  const std::string line_lc = mystring_lowercase(lines[cur]);
  auto tokens = mystring_split0(line_lc);

  for (const auto& t : tokens) 
  {
    // units
    if      (t == "au" || t == "a.u." || t == "bo") conv = 1.0;
    else if (t == "an" || t == "angstrom" || t == "angstroms") conv = angs_to_au;
    else if (t == "nm" || t == "na") conv = 10.0 * angs_to_au;
    else if (t == "pm" || t == "pi") conv = 0.01 * angs_to_au;

    // flags
    else if (t == "nocenter") center = 0;
    else if (t == "center") center = 1;
    else if (t == "noautoz") autoz = 0;
    else if (t == "autoz") autoz = 1;
    else if (t == "noautosym") autosym = 0;
    else if (t == "autosym") autosym = 1;
    else if (t == "noautospace") autospace = 0;
    else if (t == "autospace") autospace = 1;
    else if (t == "noprimitive") primitive_requested = 0;
    else if (t == "primitive")   primitive_requested = 1;
  }
  if (mystring_contains(line_lc,"symmetry_tolerance"))
     geomjson["symmetry_tolerance"] = std::stod(mystring_split(line_lc,"symmetry_tolerance")[1]);

  if (mystring_contains(line_lc,"sym_tolerance"))
     geomjson["symmetry_tolerance"] = std::stod(mystring_split(line_lc,"sym_tolerance")[1]);


  geomjson["conv"] = conv;
  geomjson["center"] = center;
  geomjson["autoz"] = autoz;
  geomjson["autosym"] = autosym;
  geomjson["autospace"] = autospace;
  geomjson["primitive"] = primitive_requested;

  bool is_crystal = false;
  bool is_surface = false;
  bool fractional = false;
  bool twodfractional = false;
  std::vector<double> unita = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};

  int endcount = 1;
  std::vector<std::string> symbols;
  std::vector<double> coords;
  std::vector<double> velocities;
  std::vector<double> masses;
  std::vector<double> charges;
  ++cur;

  bool symmetry_specified = false;
  bool symmetry_primitive = false;
  int symmetry_group_number = -1;
  int symmetry_group_setting = 0;
  double symmetry_tolerance = 1e-2;;
  std::optional<std::string> symmetry_group_name;


  int nion = 0;
  double mm;
  std::string line;

  while (endcount > 0) {
    line = lines[cur];

    if (mystring_contains(line, "system crystal")) {
      is_crystal=true;
      if (mystring_contains(line, "cartesian")) {
        fractional = false;
      } else {
        fractional = true;
      }
      ++endcount;
    } else if (mystring_contains(line, "system surface")) {
      is_surface=true;
      if (mystring_contains(line, "cartesian")) {
        twodfractional = false;
      } else {
        twodfractional = true;
      }
      ++endcount;
    } else if (endcount > 1) {
      if (mystring_contains(line, "lat_a") ||
          mystring_contains(line, "lat_b") ||
          mystring_contains(line, "lat_c") ||
          mystring_contains(line, "alpha") || mystring_contains(line, "beta") ||
          mystring_contains(line, "gamma")) {
        std::vector<double> lat = {0.0, 0.0, 0.0, 90.0, 90.0, 90.0};

        int endsystem = 1;
        while (endsystem > 0) {
          line = mystring_lowercase(lines[cur]);
          ss = mystring_split0(line);
          if (mystring_contains(line, "lat_a"))
            lat[0] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "lat_b"))
            lat[1] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "lat_c"))
            lat[2] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "alpha"))
            lat[3] = std::stod(ss[1]);
          if (mystring_contains(line, "beta"))
            lat[4] = std::stod(ss[1]);
          if (mystring_contains(line, "gamma"))
            lat[5] = std::stod(ss[1]);

          ++cur;
          if (mystring_contains(mystring_lowercase(lines[cur]), "end")) {
            --endsystem;
            --endcount;
          }
        }
        unita = parse_lat_to_unita(lat);

      } else if (mystring_contains(line, "lattice_vectors")) {
        ++cur;
        line = mystring_lowercase(lines[cur]);
        ss = mystring_split0(line);
        if (ss.size() > 2) {
          unita[0] = std::stod(ss[0]) * conv;
          unita[1] = std::stod(ss[1]) * conv;
          unita[2] = std::stod(ss[2]) * conv;
        }
        ++cur;
        line = mystring_lowercase(lines[cur]);
        ss = mystring_split0(line);
        if (ss.size() > 2) {
          unita[3] = std::stod(ss[0]) * conv;
          unita[4] = std::stod(ss[1]) * conv;
          unita[5] = std::stod(ss[2]) * conv;
        }
        ++cur;
        line = mystring_lowercase(lines[cur]);
        ss = mystring_split0(line);
        if (ss.size() > 2) {
          unita[6] = std::stod(ss[0]) * conv;
          unita[7] = std::stod(ss[1]) * conv;
          unita[8] = std::stod(ss[2]) * conv;
        }
      } else if (mystring_contains(line, "sc")) {
        ss = mystring_split0(line);
        if (ss.size() > 1) {
          double a = std::stod(ss[1]) * conv;
          unita = {a, 0.0, 0.0, 0.0, a, 0.0, 0.0, 0.0, a};
        }
      } else if (mystring_contains(line, "fcc")) {
        ss = mystring_split0(line);
        if (ss.size() > 1) {
          double a = 0.5 * std::stod(ss[1]) * conv;
          unita = {a, a, 0.0, a, 0.0, a, 0.0, a, a};
        }
      } else if (mystring_contains(line, "bcc")) {
        ss = mystring_split0(line);
        if (ss.size() > 1) {
          double a = 0.5 * std::stod(ss[1]) * conv;
          unita = {-a, a, a, a, -a, a, a, a, -a};
        }
      }

    }

    // read the symmetry  [SYMMETRY [group] <string group_name> [print] [tol <real tol default 1d-2>]]
    //[SYMMETRY [group] <string group_name>|<integer group number>  [setting <integer setting>] [print] [tol <real tol default 1d-2>]] [primitive|conventional]
    //symmetry Ci
    // Expected forms:
    //
    //   symmetry Ci
    //   symmetry 225
    //   symmetry group Fd-3m:1 conventional
    //   symmetry Fd-3m setting 1 conventional
    else if (mystring_contains(mystring_lowercase(line), "symmetry")) {
       symmetry_specified = true;
       ss = mystring_split0(line);

       // symmetry Ci
       if (ss.size() >= 2) { symmetry_group_name = ss[1]; }

       // symmetry 225
       if (ss.size() >= 2 && is_integer(ss[1])) { symmetry_group_number = std::stoi(ss[1]); }

       // optional: setting
       if (mystring_contains(line, "setting")) { symmetry_group_setting = std::stoi(mystring_split0(mystring_split(line, "setting")[1])[0]); }

       // optional: tolerance
       if (mystring_contains(line, "tol")) { symmetry_tolerance = std::stod(mystring_split0(mystring_split(line, "tol")[1])[0]); }

       if (mystring_contains(line, "primitive"))    { symmetry_primitive = true; }
       if (mystring_contains(line, "conventional")) { symmetry_primitive = false; }
       
       // Also recognize the setting suffix in names such as Fd-3m:1.
       // Extract :1 or :2 from names such as Fd-3m:1.
       if (symmetry_group_name.has_value())
       {
          std::string& name = *symmetry_group_name;
          const std::size_t colon = name.rfind(':');
     
          if (colon != std::string::npos && colon + 1 < name.size() && is_integer(name.substr(colon + 1)))
          {
             symmetry_group_setting = std::stoi(name.substr(colon + 1));
          }
          else if (symmetry_group_setting != 0)
          {
             // Convert "Fd-3m" + setting 1 into "Fd-3m:1".
             name += ":" + std::to_string(symmetry_group_setting);
          }
       }
    }

    // read the geometry
    else if (mystring_trim(line).size() > 1) 
    {

      ss = mystring_split0(lines[cur]);
      symbols.push_back(mystring_capitalize(ss[0]));
      double xx = std::stod(ss[1]);
      double yy = std::stod(ss[2]);
      double zz = std::stod(ss[3]);

      double vx = 0.0;
      double vy = 0.0;
      double vz = 0.0;
      if (ss.size() > 6) {
        bool ffail = false;
        try {
          vx = std::stod(ss[4]);
        } catch (std::exception &ia) {
          vx = 0.0;
          ffail = true;
        }
        try {
          vy = std::stod(ss[5]);
        } catch (std::exception &ia) {
          vy = 0.0;
          ffail = true;
        }
        try {
          vz = std::stod(ss[6]);
        } catch (std::exception &ia) {
          vz = 0.0;
          ffail = true;
        }
        if (ffail) {
          vx = 0.0;
          vy = 0.0;
          vz = 0.0;
        }
      }

      if (fractional) {
        double xxx = unita[0] * xx + unita[3] * yy + unita[6] * zz;
        double yyy = unita[1] * xx + unita[4] * yy + unita[7] * zz;
        double zzz = unita[2] * xx + unita[5] * yy + unita[8] * zz;
        xx = xxx;
        yy = yyy;
        zz = zzz;

        xxx = unita[0] * vx + unita[3] * vy + unita[6] * vz;
        yyy = unita[1] * vx + unita[4] * vy + unita[7] * vz;
        zzz = unita[2] * vx + unita[5] * vy + unita[8] * vz;
        vx = xxx;
        vy = yyy;
        vz = zzz;

      } else if (twodfractional) {
        double xxx = unita[0] * xx + unita[3] * yy + zz*conv;
        double yyy = unita[1] * xx + unita[4] * yy + zz*conv;
        double zzz = unita[2] * xx + unita[5] * yy + zz*conv;
        xx = xxx;
        yy = yyy;
        zz = zzz;

        xxx = unita[0] * vx + unita[3] * vy + vz*conv;
        yyy = unita[1] * vx + unita[4] * vy + vz*conv;
        zzz = unita[2] * vx + unita[5] * vy + vz*conv;
        vx = xxx;
        vy = yyy;
        vz = zzz;
      } else {
        xx *= conv;
        yy *= conv;
        zz *= conv;
        vx *= conv;
        vy *= conv;
        vz *= conv;
      }

      coords.push_back(xx);
      coords.push_back(yy);
      coords.push_back(zz);

      velocities.push_back(vx);
      velocities.push_back(vy);
      velocities.push_back(vz);

      mm = periodic_table_mass[mystring_capitalize(ss[0])];

      if (mystring_contains(mystring_lowercase(line), "mass"))
        mm = std::stod(mystring_split0(mystring_split(line, "mass")[1])[0]);
      masses.push_back(mm);

      mm = (double)periodic_table_Z[mystring_capitalize(ss[0])];
      if (mystring_contains(mystring_lowercase(line), "charge"))
        mm = std::stod(mystring_split0(mystring_split(line, "charge")[1])[0]);
      charges.push_back(mm);

      ++nion;
    }


    ++cur;
    if (mystring_contains(mystring_lowercase(lines[cur]), "end")) 
    {
       --endcount;
       if (endcount > 0)
          ++cur;
    }
  }

  if (center) {
    int ii;
    double xcm = 0.0;
    double ycm = 0.0;
    double zcm = 0.0;
    double tmass = 0.0;
    for (ii = 0; ii < nion; ++ii) {
      xcm += coords[3 * ii] * masses[ii];
      ycm += coords[3 * ii + 1] * masses[ii];
      zcm += coords[3 * ii + 2] * masses[ii];
      tmass += masses[ii];
    }
    // xcm /= ((double) nion);
    // ycm /= ((double) nion);
    // zcm /= ((double) nion);
    xcm /= tmass;
    ycm /= tmass;
    zcm /= tmass;
    for (int ii = 0; ii < nion; ++ii) {
      coords[3 * ii] -= xcm;
      coords[3 * ii + 1] -= ycm;
      coords[3 * ii + 2] -= zcm;
    }
  }

  geomjson["symbols"] = symbols;
  geomjson["coords"] = coords;
  geomjson["velocities"] = velocities;
  geomjson["nion"] = nion;
  geomjson["masses"] = masses;
  geomjson["charges"] = charges;
  geomjson["unita"] = unita;
  geomjson["is_crystal"] = is_crystal;
  geomjson["is_surface"] = is_surface;
  geomjson["fractional"] = fractional;
  geomjson["twodfractional"] = twodfractional;

  if (symmetry_specified) 
  {
     geomjson["symmetry"]["specified"] = true;
     if (symmetry_group_name.has_value())
       geomjson["symmetry"]["group_name"] = *symmetry_group_name;
     if (symmetry_group_number > 0)
       geomjson["symmetry"]["group_number"] = symmetry_group_number;

     geomjson["symmetry"]["setting"] = symmetry_group_setting;
     geomjson["symmetry"]["tolerance"] = symmetry_tolerance;

     geomjson["symmetry"]["primitive"] = primitive_requested || symmetry_primitive;
  } 
  else 
  {
     geomjson["symmetry"]["specified"] = false;
  }


  *curptr = cur;

  geom[geometry] = geomjson;


  return geom;
}


/**************************************************
 *                                                *
 *              parse_pseudopotentials            *
 *                                                *
 **************************************************/
static json parse_pseudopotentials(json pseudopotentials, int *curptr,
                                   std::vector<std::string> lines) {
  int cur = *curptr;
  int endcount = 1;
  ++cur;
  std::string line;
  std::vector<std::string> ss;

  while (endcount > 0) {
    line = lines[cur];
    if (mystring_contains(lines[cur], "library")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 2)
        if (mystring_contains(ss[1], "library"))
          pseudopotentials[ss[0]] = ss[2];
    }
    ++cur;
    if (mystring_contains(lines[cur], "end"))
      --endcount;
  }
  *curptr = cur;
  return pseudopotentials;
}

/**************************************************
 *                                                *
 *                parse_simulation_cell           *
 *                                                *
 **************************************************/
static json parse_simulation_cell(json celljson, int *curptr,
                                  std::vector<std::string> lines) {
  int cur = *curptr;
  int endcount = 1;
  std::string line;
  std::vector<std::string> ss;
  double angs_to_au = 1.88972598858;
  double conv = 1.0;

  if (mystring_contains(mystring_lowercase(lines[cur]), " au"))
    conv = 1.0;
  if (mystring_contains(mystring_lowercase(lines[cur]), " a.u."))
    conv = 1.0;
  if (mystring_contains(mystring_lowercase(lines[cur]), " bo"))
    conv = 1.0;
  if (mystring_contains(mystring_lowercase(lines[cur]), " an"))
    conv = angs_to_au;
  if (mystring_contains(mystring_lowercase(lines[cur]), " nm"))
    conv = 10.0 * angs_to_au;
  if (mystring_contains(mystring_lowercase(lines[cur]), " na"))
    conv = 10.0 * angs_to_au;
  if (mystring_contains(mystring_lowercase(lines[cur]), " pm"))
    conv = 0.01 * angs_to_au;
  if (mystring_contains(mystring_lowercase(lines[cur]), " pi"))
    conv = 0.01 * angs_to_au;

  ++cur;

  while (endcount > 0) {
    line = mystring_lowercase(lines[cur]);
    if (mystring_contains(line, "lattice_vectors")) {
      std::vector<double> unita = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
      ++cur;
      line = mystring_lowercase(lines[cur]);
      ss = mystring_split0(line);
      if (ss.size() > 2) {
        unita[0] = std::stod(ss[0]) * conv;
        unita[1] = std::stod(ss[1]) * conv;
        unita[2] = std::stod(ss[2]) * conv;
      }
      ++cur;
      line = mystring_lowercase(lines[cur]);
      ss = mystring_split0(line);
      if (ss.size() > 2) {
        unita[3] = std::stod(ss[0]) * conv;
        unita[4] = std::stod(ss[1]) * conv;
        unita[5] = std::stod(ss[2]) * conv;
      }
      ++cur;
      line = mystring_lowercase(lines[cur]);
      ss = mystring_split0(line);
      if (ss.size() > 2) {
        unita[6] = std::stod(ss[0]) * conv;
        unita[7] = std::stod(ss[1]) * conv;
        unita[8] = std::stod(ss[2]) * conv;
      }
      celljson["unita"] = unita;
    } else if (mystring_contains(line, "lattice")) {
      ++cur;
      line = mystring_lowercase(lines[cur]);
      if (mystring_contains(line, "lat_a") ||
          mystring_contains(line, "lat_b") ||
          mystring_contains(line, "lat_c") ||
          mystring_contains(line, "alpha") || mystring_contains(line, "beta") ||
          mystring_contains(line, "gamma")) {
        std::vector<double> lat = {0.0, 0.0, 0.0, 90.0, 90.0, 90.0};

        int endsystem = 1;
        while (endsystem > 0) {
          line = mystring_lowercase(lines[cur]);
          ss = mystring_split0(line);
          if (mystring_contains(line, "lat_a"))
            lat[0] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "lat_b"))
            lat[1] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "lat_c"))
            lat[2] = std::stod(ss[1]) * conv;
          if (mystring_contains(line, "alpha"))
            lat[3] = std::stod(ss[1]);
          if (mystring_contains(line, "beta"))
            lat[4] = std::stod(ss[1]);
          if (mystring_contains(line, "gamma"))
            lat[5] = std::stod(ss[1]);

          ++cur;
          if (mystring_contains(mystring_lowercase(lines[cur]), "end"))
            --endsystem;
        }
        celljson["unita"] = parse_lat_to_unita(lat);
      }
    } else if (mystring_contains(line, "ngrid")) {
      ss = mystring_split0(line);
      if (ss.size() > 3) {
        std::vector<int> ngrid = {std::stoi(ss[1]), std::stoi(ss[2]),
                                  std::stoi(ss[3])};
        celljson["ngrid"] = ngrid;
      }
    } else if (mystring_contains(line, "sc")) {
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        double a = std::stod(ss[1]) * conv;
        std::vector<double> unita = {a, 0.0, 0.0, 0.0, a, 0.0, 0.0, 0.0, a};
        celljson["unita"] = unita;
      }
    } else if (mystring_contains(line, "fcc")) {
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        double a = 0.5 * std::stod(ss[1]) * conv;
        std::vector<double> unita = {a, a, 0.0, a, 0.0, a, 0.0, a, a};
        celljson["unita"] = unita;
      }
    } else if (mystring_contains(line, "bcc")) {
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        double a = 0.5 * std::stod(ss[1]) * conv;
        std::vector<double> unita = {-a, a, a, a, -a, a, a, a, -a};
        celljson["unita"] = unita;
      }
    } else if (mystring_contains(line, "box_delta")) {
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        double a = std::stod(ss[1]);
        celljson["box_delta"] = a * conv;
      }
    } else if (mystring_contains(line, "box_orient")) {
      celljson["box_orient"] = true;
    } else if (mystring_contains(line, "box_different_lengths")) {
      celljson["box_different_lengths"] = true;
    } else if (mystring_contains(line, "boundary_conditions")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        celljson["boundary_conditions"] = ss[1];
      else
        celljson["boundary_conditions"] = "periodic";
    }

    ++cur;
    if (mystring_contains(lines[cur], "end"))
      --endcount;
  }

  *curptr = cur;

  return celljson;
}


/**************************************************
 *                                                *
 *        monkhorst_pack_timereversal_prune       *
 *                                                *
 **************************************************/
 /**
 * @brief Prune and update a JSON array of k-vectors.
 *
 * This function prunes and updates a JSON array of k-vectors (KS) to merge
 * similar k-vectors within a specified tolerance and handle time reversal.
 *
 * @param ks A reference to the JSON array containing k-vectors to be pruned.
 *
 * @details
 * - The function iterates through the k-vectors and merges similar k-vectors
 *   based on a specified tolerance.
 * - K-vectors with their 4th component (weight) less than or equal to 0.0 are
 *   considered invalid and are set to 0.0.
 * - The function also ensures time reversal by negating k-vectors with a
 *   negative norm.
 * - The original JSON array 'ks' is replaced with the updated data.
 *
 * @note
 * - The function assumes that 'ks' is a JSON array of JSON objects, where each
 *   object represents a k-vector with components [kx, ky, kz, weight].
 * - The tolerance for merging similar k-vectors is set to 1.0e-9.
 */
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




/**************************************************
 *                                                *
 *             monkhorst_pack_set                 *
 *                                                *
 **************************************************/
 /**
 * @brief Generate Monkhorst-Pack k-vectors and update a JSON array.
 *
 * This function generates Monkhorst-Pack k-vectors for a given mesh size (nx, ny, nz)
 * and updates a JSON array (ks) with the generated k-vectors. It also handles time reversal
 * if needed.
 *
 * @param nx The number of k-vectors along the x-axis.
 * @param ny The number of k-vectors along the y-axis.
 * @param nz The number of k-vectors along the z-axis.
 * @param ks A reference to the JSON array that will store the generated k-vectors.
 *
 * @details
 * - The function calculates the number of k-vectors (num_kvectors) based on the mesh size.
 * - It calculates the weight for each k-vector based on the number of k-vectors.
 * - The k-vectors are generated and added to the JSON array 'ks' with their weights.
 * - If timereverse is true (all inputs nx, ny, nz are positive), it calls the
 *   'monkhorst_pack_timereversal_prune' function to prune and update the k-vectors
 *   to ensure time reversal symmetry.
 *
 * @note
 * - The generated k-vectors are based on the Monkhorst-Pack grid.
 * - The 'ks' JSON array should be initialized before calling this function.
 */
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
   //if (timereverse)
   //   timereversal_merge_and_canonicalize(ks);
}


/**************************************************
 *                                                *
 *                parse_brillouin_zone            *
 *                                                *
 **************************************************/
/**
 * @brief Parse Brillouin zone information from a list of lines.
 *
 * This function parses Brillouin zone information from a list of lines and updates
 * a JSON object (brillouinjson) with the parsed data.
 *
 * @param brillouinjson A JSON object that will store the parsed Brillouin zone information.
 * @param curptr A pointer to the current line index to keep track of parsing progress.
 * @param lines A vector of strings representing the lines of input data to be parsed.
 * @return A JSON object containing the parsed Brillouin zone information.
 *
 * @details
 * - The function iterates through the lines of input data, looking for specific keywords.
 * - If it encounters a "kvector" keyword, it extracts the k-vector components and weight
 *   and adds them to the JSON object 'brillouinjson'.
 * - If it encounters a "monkhorst-pack" keyword, it extracts mesh size information and
 *   calls the 'monkhorst_pack_set' function to generate and update k-vectors.
 * - If it encounters a "kpoint-symmetry" keyword, it extracts symmetry option for kpoint reduction.
 * - Other keywords like "path" and "max_kpoints_print" can be added as needed.
 * - The parsing process continues until the "end" keyword is encountered.
 *
 * @note
 * - The 'brillouinjson' JSON object should be initialized before calling this function.
 * - This function assumes that 'lines' contains the input data to be parsed.
 * - Additional keywords and parsing logic can be added as needed for specific input formats.
 */
static json parse_brillouin_zone(json brillouinjson, int *curptr, std::vector<std::string> lines) 
{
   int cur = *curptr;
   int endcount = 1;
   ++cur;
   std::string line;
   std::vector<std::string> ss;

   while (endcount > 0) 
   {
      line = mystring_lowercase(lines[cur]);
      if (mystring_contains(line, "kvector")) {
         ss = mystring_split0(line);
         if (ss.size() > 3)
         {
            std::vector<double> kvector;
            if (ss.size() > 4) 
               kvector = {std::stod(ss[1]), std::stod(ss[2]), std::stod(ss[3]), std::stod(ss[4])};
            else
               kvector = {std::stod(ss[1]), std::stod(ss[2]), std::stod(ss[3]), -1.0};
         
            if (brillouinjson["kvectors"].is_null())
            {
               std::vector<std::vector<double>> kvectors;
               kvectors.push_back(kvector);
               brillouinjson["kvectors"] = kvectors;
            }
            else
               brillouinjson["kvectors"].push_back(kvector);
         }
      } else if (mystring_contains(line, "monkhorst-pack")) {
         ss = mystring_split0(line);
         int nkx=1,nky=1,nkz=1;
         double skx=0.0,sky=0.0,skz=0.0;
         if (ss.size() > 1) nkx = std::stoi(ss[1]);
         if (ss.size() > 2) nky = std::stoi(ss[2]);
         if (ss.size() > 3) nkz = std::stoi(ss[3]);
         if (ss.size() > 4) skx = std::stod(ss[4]);
         if (ss.size() > 5) sky = std::stod(ss[5]);
         if (ss.size() > 6) skz = std::stod(ss[6]);

         std::vector<std::vector<double>> kvectors;
         // Check if "kvectors" key exists in the JSON object
         if (!brillouinjson["kvectors"].is_null() && brillouinjson["kvectors"].is_array()) 
         {
             // Convert the JSON array to a vector of vectors of doubles
             kvectors = brillouinjson["kvectors"].get<std::vector<std::vector<double>>>();
         }

         monkhorst_pack_set(nkx,nky,nkz,kvectors);

         // define mk shift
         auto fold = [](double x) {
            if (x >=  0.5) x -= 1.0;
            if (x <  -0.5) x += 1.0;
            return x;
         };
         for (auto& k : kvectors) 
         {
            k[0] = fold(k[0] + skx/nkx);
            k[1] = fold(k[1] + sky/nky);
            k[2] = fold(k[2] + skz/nkz);
         }

         brillouinjson["monkhorst-pack"] = { nkx, nky, nkz };
         brillouinjson["monkhorst-pack-shift"] = { skx, sky, skz };

         brillouinjson["kvectors"] = kvectors;

      } else if (mystring_contains(line, "kpoint-symmetry")) {
         std::string mode = "auto";
         ss = mystring_split0(line);
         
         if (ss.size() > 1) mode = mystring_lowercase(ss[1]);
         if (mode != "auto" && mode != "proper" && mode != "full" && mode != "none" && mode != "NWChem")
            mode = "auto";

         brillouinjson["kpoint-symmetry"] = mode;

      } else if (mystring_contains(line, "path")) {
         //band_path_set(brillouinjson);

      } else if (mystring_contains(line, "zone_name")) {
         ss = mystring_split0(line);
         if (ss.size() > 1) brillouinjson["zone_name"] = ss[1];

      } else if (mystring_contains(line, "max_kpoints_print")) {
         ss = mystring_split0(line);
         if (ss.size() > 1) brillouinjson["max_kpoints_print"] = std::stoi(ss[1]);
      }

      ++cur;
      if (mystring_contains(lines[cur], "end"))
         --endcount;
   }

   *curptr = cur;

   return brillouinjson;
}


/**************************************************
 *                                                *
 *                parse_steepest_descent          *
 *                                                *
 **************************************************/

static json parse_steepest_descent(json sdjson, int *curptr, std::vector<std::string> lines) 
{
   int cur = *curptr;
   int endcount = 1;
   ++cur;
   std::string line;
   std::vector<std::string> ss;
 
   while (endcount > 0) {
      line = mystring_lowercase(lines[cur]);
     
      if (mystring_contains(line, "loop")) {
         std::vector<int> loop = {1,1};
         ss = mystring_split0(line);
         if (ss.size() > 1) loop[0] = std::stoi(ss[1]);
         if (ss.size() > 2) loop[1] = std::stoi(ss[2]);
         sdjson["loop"] = loop;
      } else if (mystring_contains(line, "xc")) {
         sdjson["xc"] = mystring_trim(mystring_split(line, "xc")[1]);

         // set the grimme and vdw options
         std::string options_disp;
         bool has_disp   = false;
         bool has_vdw    = false;
         bool is_grimme2 = false;
         bool is_vdw2    = false;
         if      (mystring_contains(sdjson["xc"], "-grimme2")) {has_disp = true; is_grimme2 = true;  options_disp = "-old -noprint";}
         else if (mystring_contains(sdjson["xc"], "-grimme3")) {has_disp = true; is_grimme2 = false; options_disp = "-zero -noprint";}
         else if (mystring_contains(sdjson["xc"], "-grimme4")) {has_disp = true; is_grimme2 = false; options_disp = "-bj -num -noprint";}
         else if (mystring_contains(sdjson["xc"], "-grimme5")) {has_disp = true; is_grimme2 = false; options_disp = "-zerom -noprint";}
         else if (mystring_contains(sdjson["xc"], "-grimme6")) {has_disp = true; is_grimme2 = false; options_disp = "-bjm -num -noprint";}

         if      (mystring_contains(sdjson["xc"], "-vdw2"))    {has_vdw = true; is_vdw2 = true; }
         else if (mystring_contains(sdjson["xc"], "-vdw"))     {has_vdw = true; is_vdw2 = false; }

         if (has_disp)
         {
            auto add_disp = [&](const std::string& func_flag) {
               if (!has_disp) return;
               // ensure exactly one -func … prefix
               if (!func_flag.empty()) {
                  // always keep a leading space before subsequent flags
                  options_disp = "-func " + func_flag + (options_disp.empty() ? "" : " " + options_disp);
               }
            };
           
            if      (mystring_contains(sdjson["xc"], "revpbe0")) {add_disp("revpbe0");}
            else if (mystring_contains(sdjson["xc"], "pbe0"))    {add_disp("pbe0");}
            else if (mystring_contains(sdjson["xc"], "hse"))     {add_disp("hse06");}
            else if (mystring_contains(sdjson["xc"], "bnl"))     {add_disp("hse06");}  // if that’s really what you want
            else if (mystring_contains(sdjson["xc"], "b3lypr"))  {add_disp("b3-lyp");} // treat b3lypr as hybrid remainder path
            else if (mystring_contains(sdjson["xc"], "blyp0"))   {add_disp("b3-lyp");} // if this alias is desired
           
            // Non-hybrid GGAs (specific → general)
            else if (mystring_contains(sdjson["xc"], "revpbe"))     {add_disp("revpbe");}
            else if (mystring_contains(sdjson["xc"], "pbesol"))     {add_disp("pbesol");}
            else if (mystring_contains(sdjson["xc"], "pbe96"))      {add_disp("pbe");}
            else if (mystring_contains(sdjson["xc"], "xbeef-cpbe")) {add_disp("pbesol");} // confirm
            else if (mystring_contains(sdjson["xc"], "beef"))       {add_disp("pbesol");} // confirm
            else if (mystring_contains(sdjson["xc"], "blyp"))       {add_disp("b-lyp");}
            else if (mystring_contains(sdjson["xc"], "pbe"))        {add_disp("pbe");}
         }

         sdjson["has_disp"]     = has_disp;
         sdjson["is_grimme2"]   = is_grimme2;
         sdjson["options_disp"] = options_disp;
         sdjson["has_vdw"]      = has_vdw;
         sdjson["is_vdw2"] =      is_vdw2;

      } else if (mystring_contains(line, "geometry_optimize")) {
         sdjson["geometry_optimize"] = true;
         if (mystring_contains(line, " off"))   sdjson["geometry_optimize"] = false;
         if (mystring_contains(line, " no"))    sdjson["geometry_optimize"] = false;
         if (mystring_contains(line, " false")) sdjson["geometry_optimize"] = false;
         if (mystring_contains(line, " on"))    sdjson["geometry_optimize"] = true;
         if (mystring_contains(line, " yes"))   sdjson["geometry_optimize"] = true;
         if (mystring_contains(line, " true"))  sdjson["geometry_optimize"] = true;
      } else if (mystring_contains(line, "input_wavefunction_filename")) {
         ss = mystring_split0(line);
         if (ss.size() > 1)
            sdjson["input_wavefunction_filename"] = ss[1];
      } else if (mystring_contains(line, "output_wavefunction_filename")) {
         ss = mystring_split0(line);
         if (ss.size() > 1)
            sdjson["output_wavefunction_filename"] = ss[1];
      } else if (mystring_contains(line, "time_step")) {
         ss = mystring_split0(line);
         if (ss.size() > 1)
            sdjson["time_step"] = std::stod(ss[1]);
      } else if (mystring_contains(line, "fake_mass")) {
         ss = mystring_split0(line);
         if (ss.size() > 1)
            sdjson["fake_mass"] = std::stod(ss[1]);
      } else if (mystring_contains(line, "cutoff")) {
         ss = mystring_split0(line);
         if (ss.size() == 2) sdjson["cutoff"] = {std::stod(ss[1]), 2 * std::stod(ss[1])};
         if (ss.size() > 2)  sdjson["cutoff"] = {std::stod(ss[1]), std::stod(ss[2])};
      } else if (mystring_contains(line, "tolerances")) {
         ss = mystring_split0(line);
         if (ss.size()==2) sdjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[1]), 1.0e-4};
         if (ss.size()==3) sdjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[2]), 1.0e-4};
         if (ss.size()>3)  sdjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[2]), std::stod(ss[3])};
      } else if (mystring_contains(line, "deltae_check")) {
         if (mystring_contains(line, " off"))   sdjson["deltae_check"] = false;
         if (mystring_contains(line, " no"))    sdjson["deltae_check"] = false;
         if (mystring_contains(line, " false")) sdjson["deltae_check"] = false;
         if (mystring_contains(line, " on"))    sdjson["deltae_check"] = true;
         if (mystring_contains(line, " yes"))   sdjson["deltae_check"] = true;
         if (mystring_contains(line, " true"))  sdjson["deltae_check"] = true;
      }
      ++cur;
      if (mystring_contains(lines[cur], "end"))
         --endcount;
   }

   *curptr = cur;

   return sdjson;
}

/**************************************************
 *                                                *
 *                parse_car_parrinello            *
 *                                                *
 **************************************************/

static json parse_car_parrinello(json cpmdjson, int *curptr,
                                 std::vector<std::string> lines) {
  int cur = *curptr;
  int endcount = 1;
  ++cur;
  std::string line;
  std::vector<std::string> ss;

  while (endcount > 0) {
    line = mystring_lowercase(lines[cur]);
    if (mystring_contains(line, "loop")) {
      std::vector<int> loop = {1, 1};
      ss = mystring_split0(line);
      if (ss.size() > 1)
        loop[0] = std::stoi(ss[1]);
      if (ss.size() > 2)
        loop[1] = std::stoi(ss[2]);
      cpmdjson["loop"] = loop;
    } else if (mystring_contains(line, "xc")) {
      cpmdjson["xc"] = mystring_trim(mystring_split(line, "xc")[1]);

      // set the grimme and vdw options
      std::string options_disp;
      bool has_disp   = false;
      bool has_vdw    = false;
      bool is_grimme2 = false;
      bool is_vdw2    = false;
      if      (mystring_contains(cpmdjson["xc"], "-grimme2")) {has_disp = true; is_grimme2 = true;  options_disp = "-old -noprint";}
      else if (mystring_contains(cpmdjson["xc"], "-grimme3")) {has_disp = true; is_grimme2 = false; options_disp = "-zero -noprint";}
      else if (mystring_contains(cpmdjson["xc"], "-grimme4")) {has_disp = true; is_grimme2 = false; options_disp = "-bj -num -noprint";}
      else if (mystring_contains(cpmdjson["xc"], "-grimme5")) {has_disp = true; is_grimme2 = false; options_disp = "-zerom -noprint";}
      else if (mystring_contains(cpmdjson["xc"], "-grimme6")) {has_disp = true; is_grimme2 = false; options_disp = "-bjm -num -noprint";}

      if      (mystring_contains(cpmdjson["xc"], "-vdw2"))    {has_vdw = true; is_vdw2 = true; }
      else if (mystring_contains(cpmdjson["xc"], "-vdw"))     {has_vdw = true; is_vdw2 = false; }

      if (has_disp)
      {
         auto add_disp = [&](const std::string& func_flag) {
            if (!has_disp) return;
            // ensure exactly one -func … prefix
            if (!func_flag.empty()) {
               // always keep a leading space before subsequent flags
               options_disp = "-func " + func_flag + (options_disp.empty() ? "" : " " + options_disp);
            }
         };

         if      (mystring_contains(cpmdjson["xc"], "revpbe0")) {add_disp("revpbe0");}
         else if (mystring_contains(cpmdjson["xc"], "pbe0"))    {add_disp("pbe0");}
         else if (mystring_contains(cpmdjson["xc"], "hse"))     {add_disp("hse06");}
         else if (mystring_contains(cpmdjson["xc"], "bnl"))     {add_disp("hse06");}  // if that’s really what you want
         else if (mystring_contains(cpmdjson["xc"], "b3lypr"))  {add_disp("b3-lyp");} // treat b3lypr as hybrid remainder path
         else if (mystring_contains(cpmdjson["xc"], "blyp0"))   {add_disp("b3-lyp");} // if this alias is desired

         // Non-hybrid GGAs (specific → general)
         else if (mystring_contains(cpmdjson["xc"], "revpbe"))     {add_disp("revpbe");}
         else if (mystring_contains(cpmdjson["xc"], "pbesol"))     {add_disp("pbesol");}
         else if (mystring_contains(cpmdjson["xc"], "pbe96"))      {add_disp("pbe");}
         else if (mystring_contains(cpmdjson["xc"], "xbeef-cpbe")) {add_disp("pbesol");} // confirm
         else if (mystring_contains(cpmdjson["xc"], "beef"))       {add_disp("pbesol");} // confirm
         else if (mystring_contains(cpmdjson["xc"], "blyp"))       {add_disp("b-lyp");}
         else if (mystring_contains(cpmdjson["xc"], "pbe"))        {add_disp("pbe");}
      }

      cpmdjson["has_disp"]     = has_disp;
      cpmdjson["is_grimme2"]   = is_grimme2;
      cpmdjson["options_disp"] = options_disp;
      cpmdjson["has_vdw"]      = has_vdw;
      cpmdjson["is_vdw2"]      = is_vdw2;


    } else if (mystring_contains(line, "input_wavefunction_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["input_wavefunction_filename"] = ss[1];
    } else if (mystring_contains(line, "output_wavefunction_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["output_wavefunction_filename"] = ss[1];
    } else if (mystring_contains(line, "input_v_wavefunction_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["input_v_wavefunction_filename"] = ss[1];
    } else if (mystring_contains(line, "output_v_wavefunction_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["output_v_wavefunction_filename"] = ss[1];
    } else if (mystring_contains(line, "time_step")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["time_step"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "fake_mass")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["fake_mass"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "cutoff")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        cpmdjson["cutoff"] = {std::stod(ss[1]), 2 * std::stod(ss[1])};
      if (ss.size() > 2)
        cpmdjson["cutoff"] = {std::stod(ss[1]), std::stod(ss[2])};
    } else if (mystring_contains(line, "scaling")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        cpmdjson["scaling"] = {std::stod(ss[1]), std::stod(ss[1])};
      if (ss.size() > 2)
        cpmdjson["scaling"] = {std::stod(ss[1]), std::stod(ss[2])};
    } else if (mystring_contains(line, "sa_decay")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        cpmdjson["sa_decay"] = {std::stod(ss[1]), std::stod(ss[1])};
      if (ss.size() > 2)
        cpmdjson["sa_decay"] = {std::stod(ss[1]), std::stod(ss[2])};
    } else if (mystring_contains(line, "xyz_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["xyz_filename"] = ss[1];
    } else if (mystring_contains(line, "emotion_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["emotion_filename"] = ss[1];
    } else if (mystring_contains(line, "ion_motion_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["ion_motion_filename"] = ss[1];
    } else if (mystring_contains(line, "cif_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["cif_filename"] = ss[1];
    } else if (mystring_contains(line, "eigmotion_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["eigmotion_filename"] = ss[1];
    } else if (mystring_contains(line, "omotion_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["omotion_filename"] = ss[1];
    } else if (mystring_contains(line, "hmotion_filename")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["hmotion_filename"] = ss[1];
    } else if (mystring_contains(line, "fei")) {
      cpmdjson["fei_on"] = true;
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["fei_filename"] = ss[1];
    } else if (mystring_contains(line, "dipole_motion")) {
      cpmdjson["dipole_motion_on"] = true;
      ss = mystring_split0(line);
      if (ss.size() > 1)
        cpmdjson["dipole_motion"] = ss[1];
    }

    // initial_velocities temperatue seed
    else if (mystring_contains(line, "intitial_velocities")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        cpmdjson["initial_velocities"] = {std::stod(ss[1]), 12345};
      else if (ss.size() > 2)
        cpmdjson["initial_velocities"] = {std::stod(ss[1]), std::stoi(ss[2])};
      else
        cpmdjson["initial_velocities"] = {298.15, 12345};
    } else if (mystring_contains(line, "com_shift")) {
      if (mystring_contains(line, " off"))
        cpmdjson["com_shift"] = false;
      if (mystring_contains(line, " on"))
        cpmdjson["com_shift"] = true;
    }

    /* Nose-Hoover Pe Te, Pr Tr start/restart nchain mchain */
    else if (mystring_contains(line, "Nose-Hoover")) {
      if (cpmdjson["Nose-Hoover"].is_null()) {
        json apc;
        cpmdjson["Nose-Hoover"] = apc;
      }
      cpmdjson["Nose-Hoover"]["on"] = true;
      double Tr = 298.16;
      double Te = 298.16;
      double Pr = 1200.0;
      double Pe = 1200.0;
      bool nosers = true;
      int mchain = 1;
      int nchain = 1;

      ss = mystring_split0(line);
      int count = 0;
      for (auto i = 1; i < ss.size(); ++i) {
        if (mystring_isfloat(ss[i])) {
          if (count == 0)
            Pe = std::stod(ss[i]);
          if (count == 1)
            Te = std::stod(ss[i]);
          if (count == 2)
            Pr = std::stod(ss[i]);
          if (count == 3)
            Tr = std::stod(ss[i]);
          if (count == 4)
            mchain = std::stoi(ss[i]);
          if (count == 5)
            nchain = std::stoi(ss[i]);
          ++count;
        } else if (mystring_contains(ss[i], "restart"))
          nosers = true;
        else if (mystring_contains(ss[i], "start"))
          nosers = false;
        else if (mystring_contains(ss[i], "clear"))
          nosers = false;
        else if (mystring_contains(ss[i], "initialize"))
          nosers = false;
      }
      if (count == 1) {
        Pr = Pe;
      }
      if (count == 2) {
        Pr = Pe;
        Tr = Te;
      }
      if (count == 3) {
        Tr = Te;
      }

      cpmdjson["Nose-Hoover"]["Te"] = Te;
      cpmdjson["Nose-Hoover"]["Tr"] = Tr;
      cpmdjson["Nose-Hoover"]["Pe"] = Pe;
      cpmdjson["Nose-Hoover"]["Pr"] = Pr;
      cpmdjson["Nose-Hoover"]["nosers"] = nosers;
      cpmdjson["Nose-Hoover"]["Nchain"] = nchain;
      cpmdjson["Nose-Hoover"]["Mchain"] = mchain;
    }

    /* temperature Tion Pion Tion Pelc start/restart nchain mchain */
    else if (mystring_contains(line, "temperature")) {
      if (cpmdjson["Nose-Hoover"].is_null()) {
        json apc;
        cpmdjson["Nose-Hoover"] = apc;
      }
      cpmdjson["Nose-Hoover"]["on"] = true;
      double Tr = 298.16;
      double Te = 298.16;
      double Pr = 1200.0;
      double Pe = 1200.0;
      bool nosers = true;
      int mchain = 1;
      int nchain = 1;

      ss = mystring_split0(line);
      int count = 0;
      for (auto i = 1; i < ss.size(); ++i) {
        if (mystring_isfloat(ss[i])) {
          if (count == 0)
            Tr = std::stod(ss[i]);
          if (count == 1)
            Pr = std::stod(ss[i]);
          if (count == 2)
            Te = std::stod(ss[i]);
          if (count == 3)
            Pe = std::stod(ss[i]);
          if (count == 4)
            nchain = std::stoi(ss[i]);
          if (count == 5)
            mchain = std::stoi(ss[i]);
          ++count;
        } else if (mystring_contains(ss[i], "restart"))
          nosers = true;
        else if (mystring_contains(ss[i], "start"))
          nosers = false;
        else if (mystring_contains(ss[i], "clear"))
          nosers = false;
        else if (mystring_contains(ss[i], "initialize"))
          nosers = false;
      }
      if (count == 1) {
        Te = Tr;
      }
      if (count == 2) {
        Te = Tr;
        Pe = Pr;
      }
      if (count == 3) {
        Pe = Pr;
      }

      cpmdjson["Nose-Hoover"]["Te"] = Te;
      cpmdjson["Nose-Hoover"]["Tr"] = Tr;
      cpmdjson["Nose-Hoover"]["Pe"] = Pe;
      cpmdjson["Nose-Hoover"]["Pr"] = Pr;
      cpmdjson["Nose-Hoover"]["nosers"] = nosers;
      cpmdjson["Nose-Hoover"]["Nchain"] = nchain;
      cpmdjson["Nose-Hoover"]["Mchain"] = mchain;
    }

    /*
          else if (mystring_contains(line,"xc"))
          else if (mystring_contains(line,"tolerances"))
          else if (mystring_contains(line,"geometry_optimize"))
          else if (mystring_contains(line,"energy"))
          else if (mystring_contains(line,"temperature"))
          else if (mystring_contains(line,"initial_velocities"))
          else if (mystring_contains(line,"fei_quench"))
          else if (mystring_contains(line,"sa_decay"))
    */

    ++cur;
    if (mystring_contains(lines[cur], "end"))
      --endcount;
  }

  *curptr = cur;

  return cpmdjson;
}

/**************************************************
 *                                                *
 *                  parse_dplot                   *
 *                                                *
 **************************************************/
static json parse_dplot(json dplot, int *curptr,
                        std::vector<std::string> lines) {
  int cur = *curptr;
  int endcount = 1;
  ++cur;
  std::string line;
  std::vector<std::string> ss;

  while (endcount > 0) {
    line = lines[cur];
    if (mystring_contains(lines[cur], "vectors")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 1)
        dplot["vectors"] = ss[1];
    } else if (mystring_contains(lines[cur], "ncell")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() == 4)
        dplot["ncell"] = {std::stoi(ss[1]), std::stoi(ss[2]), std::stoi(ss[3])};
    } else if (mystring_contains(lines[cur], "origin")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() == 4)
        dplot["origin"] = {std::stod(ss[1]), std::stod(ss[2]), std::stod(ss[3])};
    } else if (mystring_contains(lines[cur], "position_tolerance")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 1)
        dplot["position_tolerance"] = std::stod(ss[1]);
    } else if (mystring_contains(lines[cur], "orbital2")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 3)
        if (mystring_contains(ss[0], "orbital2"))
          dplot["orbital2-" + ss[1] + "-" + ss[2]] = ss[3];
    } else if (mystring_contains(lines[cur], "orbital")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 2)
        if (mystring_contains(ss[0], "orbital"))
          dplot["orbital-" + ss[1]] = ss[2];
    } else if (mystring_contains(lines[cur], "density")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 2)
        if (mystring_contains(ss[0], "density"))
          dplot["density-" + ss[1]] = ss[2];
    } else if (mystring_contains(lines[cur], "elf")) {
      ss = mystring_split0(lines[cur]);
      if (ss.size() > 2)
        if (mystring_contains(ss[0], "elf"))
          dplot["elf-" + ss[1]] = ss[2];
    } else if (mystring_contains(lines[cur], "limitxyz")) {
      std::vector<std::string> fourlines = {
          mystring_trim(lines[cur]), mystring_trim(lines[cur + 1]),
          mystring_trim(lines[cur + 2]), mystring_trim(lines[cur + 3])};
      dplot["limitxyz"] = fourlines;
      cur += 3;
    }

    ++cur;
    if (mystring_contains(lines[cur], "end"))
      --endcount;
  }
  *curptr = cur;
  return dplot;
}



/**************************************************
 *                                                *
 *                parse_nwpw                      *
 *                                                *
 **************************************************/

static json parse_nwpw(json nwpwjson, int *curptr,
                       std::vector<std::string> lines) 
{
   // json nwpwjson;
 
   int cur = *curptr;
   int endcount = 1;
   ++cur;
   std::string line;
   std::vector<std::string> ss;
 
   while (endcount > 0) {
     line = mystring_lowercase(lines[cur]);
 
     /*
           if (mystring_contains(line,"steepest_descent"))
           if (mystring_contains(line,"car-parrinello"))
     */
     if (mystring_contains(line, "simulation_cell")) 
     {
        if (nwpwjson["simulation_cell"].is_null()) {
          json simulation_cell;
          nwpwjson["simulation_cell"] = simulation_cell;
        }
        *curptr = cur;
        nwpwjson["simulation_cell"] = parse_simulation_cell(nwpwjson["simulation_cell"], curptr, lines);
        cur = *curptr;
 
     } else if (mystring_contains(line, "brillouin_zone")) {
        if (nwpwjson["brillouin_zone"].is_null() || (mystring_contains(line, "reset"))) 
        {
           json brillouin_zone;
           //json kpoints = nlohmann::json::array();
           nwpwjson["brillouin_zone"] = brillouin_zone;
        }
        *curptr = cur;
        nwpwjson["brillouin_zone"] = parse_brillouin_zone(nwpwjson["brillouin_zone"], curptr, lines);
        cur = *curptr;
     } 
     else if (mystring_contains(line, "monkhorst-pack")) 
     {
        if (nwpwjson["brillouin_zone"].is_null())
        {
           //json kpoints = nlohmann::json::array();
           json brillouinjson;
           nwpwjson["brillouin_zone"] = brillouinjson;
        }
        ss = mystring_split0(line);
        int nkx=1,nky=1,nkz=1;
        double skx=0.0,sky=0.0,skz=0.0;
        if (ss.size() > 1) nkx = std::stoi(ss[1]);
        if (ss.size() > 2) nky = std::stoi(ss[2]);
        if (ss.size() > 3) nkz = std::stoi(ss[3]);
        if (ss.size() > 4) skx = std::stod(ss[4]);
        if (ss.size() > 5) sky = std::stod(ss[5]);
        if (ss.size() > 6) skz = std::stod(ss[6]);
 
        std::vector<std::vector<double>> kvectors;
        if (!nwpwjson["brillouin_zone"]["kvectors"].is_null() && nwpwjson["brillouin_zone"]["kvectors"].is_array()) 
        {
              // Convert the JSON array to a vector of vectors of doubles
              kvectors = nwpwjson["brillouin_zone"]["kvectors"].get<std::vector<std::vector<double>>>();
        }
        monkhorst_pack_set(nkx,nky,nkz,kvectors);
 
        // define mk shift
        auto fold = [](double x) {
           if (x >=  0.5) x -= 1.0;
           if (x <  -0.5) x += 1.0;
           return x;
        };
        for (auto& k : kvectors) 
        {
           k[0] = fold(k[0] + skx/nkx);
           k[1] = fold(k[1] + sky/nky);
           k[2] = fold(k[2] + skz/nkz);
        }
 
        nwpwjson["brillouin_zone"]["monkhorst-pack"] = { nkx, nky, nkz };
        nwpwjson["brillouin_zone"]["monkhorst-pack-shift"] = { skx, sky, skz };
 
        nwpwjson["brillouin_zone"]["kvectors"] = kvectors;
 
     } 

     else if (mystring_contains(line, "kpoint-symmetry")) 
     {
        std::string mode = "auto";
        ss = mystring_split0(line);
         
        if (ss.size() > 1) mode = mystring_lowercase(ss[1]);
        if (mode != "auto" && mode != "proper" && mode != "full" && mode != "none")
            mode = "auto";

        nwpwjson["brillouin_zone"]["kpoint-symmetry"] = mode;
     }

     else if (mystring_contains(line, "pseudopotentials")) 
     {
        if (nwpwjson["pseudopotentials"].is_null()) {
          json pseudopotentials;
          nwpwjson["pseudopotentials"] = pseudopotentials;
        }
        *curptr = cur;
        nwpwjson["pseudopotentials"] = parse_pseudopotentials(nwpwjson["pseudopotentials"], curptr, lines);
        cur = *curptr;
     } else if (mystring_contains(line, "steepest_descent")) {
        if (nwpwjson["steepest_descent"].is_null()) {
          json steepest_descent;
          nwpwjson["steepest_descent"] = steepest_descent;
        }
        *curptr = cur;
        nwpwjson["steepest_descent"] = parse_steepest_descent(nwpwjson["steepest_descent"], curptr, lines);
        cur = *curptr;
     } else if (mystring_contains(line, "car-parrinello")) {
        if (nwpwjson["car-parrinello"].is_null()) {
          json car_parrinello;
          nwpwjson["car-parrinello"] = car_parrinello;
        }
        *curptr = cur;
        nwpwjson["car-parrinello"] =
            parse_car_parrinello(nwpwjson["car-parrinello"], curptr, lines);
        cur = *curptr;
     } else if (mystring_contains(line, "dplot")) {
        if (nwpwjson["dplot"].is_null()) {
          json dplot;
          nwpwjson["dplot"] = dplot;
        }
        *curptr = cur;
        nwpwjson["dplot"] = parse_dplot(nwpwjson["dplot"], curptr, lines);
        cur = *curptr;
     } else if (mystring_contains(line, "initialize_wavefunction")) {
        if (mystring_contains(line, " off"))
          nwpwjson["initialize_wavefunction"] = false;
        else if (mystring_contains(line, " no"))
          nwpwjson["initialize_wavefunction"] = false;
        else if (mystring_contains(line, " false"))
          nwpwjson["initialize_wavefunction"] = false;
       
        else if (mystring_contains(line, " yes"))
          nwpwjson["initialize_wavefunction"] = true;
        else if (mystring_contains(line, " true"))
          nwpwjson["initialize_wavefunction"] = true;
        else if (mystring_contains(line, " on"))
          nwpwjson["initialize_wavefunction"] = true;
        else
          nwpwjson["initialize_wavefunction"] = true;
     } else if (mystring_contains(line, "io_norbs_max")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
          nwpwjson["io_norbs_max"] = std::stoi(ss[1]);
     } else if (mystring_contains(line, "nobalance")) {
        nwpwjson["nobalance"] = true;
     } else if (mystring_contains(line, "nolagrange")) {
        nwpwjson["nolagrange"] = true;
        if (mystring_contains(line, " off"))        nwpwjson["nolagrange"] = false;
        else if (mystring_contains(line, " false")) nwpwjson["nolagrange"] = false;
        else if (mystring_contains(line, " true"))  nwpwjson["nolagrange"] = true;
        else
            nwpwjson["nolagrange"] = true;
     } else if (mystring_contains(line, "use_grid_cmp")) {
        nwpwjson["use_grid_cmp"] = true;
     } else if (mystring_contains(line, "fast_erf")) {
        nwpwjson["fast_erf"] = true;
     } else if (mystring_contains(line, "mapping")) {
        ss = mystring_split0(line);
        if (ss.size() > 1)
           nwpwjson["mapping"] = std::stoi(ss[1]);
     } else if (mystring_contains(line, "initial_psi_random_algorithm")) {
        ss = mystring_split0(line);
        if (ss.size() > 1)
           nwpwjson["initial_psi_random_algorithm"] = std::stoi(ss[1]);
     } else if (mystring_contains(line, "tile_factor")) {
        ss = mystring_split0(line);
        if (ss.size() > 1)
           nwpwjson["tile_factor"] = std::stoi(ss[1]);
     } else if (mystring_contains(line, "1d-slab")) {
        nwpwjson["mapping"] = 1;
     } else if (mystring_contains(line, "2d-hilbert")) {
        nwpwjson["mapping"] = 2;
     } else if (mystring_contains(line, "2d-hcurve")) {
        nwpwjson["mapping"] = 3;
     } else if (mystring_contains(line, "np_dimensions")) {
        ss = mystring_split0(line);
        if (ss.size() > 2)
          nwpwjson["np_dimensions"] = {std::stoi(ss[1]), std::stoi(ss[2])};
        if (ss.size() > 3)
          nwpwjson["np_dimensions"] = {std::stoi(ss[1]), std::stoi(ss[2]), std::stoi(ss[3])};
 
     } else if (mystring_contains(line, "loop")) {
        std::vector<int> loop;
        loop.push_back(1);
        loop.push_back(1);
        ss = mystring_split0(line);
        if (ss.size() > 1)
          loop[0] = std::stoi(ss[1]);
        if (ss.size() > 2)
          loop[1] = std::stoi(ss[2]);
        nwpwjson["loop"] = loop;
     } else if (mystring_contains(line, "bo_steps")) {
        std::vector<int> loop;
        loop.push_back(1);
        loop.push_back(1);
        ss = mystring_split0(line);
        if (ss.size() > 1)
          loop[0] = std::stoi(ss[1]);
        if (ss.size() > 2)
          loop[1] = std::stoi(ss[2]);
        nwpwjson["bo_steps"] = loop;
     } else if (mystring_contains(line, "bo_time_step")) {
        ss = mystring_split0(line);
        if (ss.size() > 1)
           nwpwjson["bo_time_step"] = std::stod(ss[1]);
     } else if (mystring_contains(line, "bo_algorithm")) {
        if (mystring_contains(line, " leap-frog"))
           nwpwjson["bo_algorithm"] = 2;
        else if (mystring_contains(line, " velocity-verlet"))
           nwpwjson["bo_algorithm"] = 1;
        else
           nwpwjson["bo_algorithm"] = 0;
     } else if (mystring_contains(line, "xc")) {
         nwpwjson["xc"] = mystring_trim(mystring_split(line, "xc")[1]);
         
         // set the grimme and vdw options
         std::string options_disp;
         bool has_disp   = false;
         bool has_vdw    = false;
         bool is_grimme2 = false;
         bool is_vdw2    = false;
         if      (mystring_contains(nwpwjson["xc"], "-grimme2")) {has_disp = true; is_grimme2 = true;  options_disp = "-old -noprint";}
         else if (mystring_contains(nwpwjson["xc"], "-grimme3")) {has_disp = true; is_grimme2 = false; options_disp = "-zero -noprint";}
         else if (mystring_contains(nwpwjson["xc"], "-grimme4")) {has_disp = true; is_grimme2 = false; options_disp = "-bj -num -noprint";}
         else if (mystring_contains(nwpwjson["xc"], "-grimme5")) {has_disp = true; is_grimme2 = false; options_disp = "-zerom -noprint";}
         else if (mystring_contains(nwpwjson["xc"], "-grimme6")) {has_disp = true; is_grimme2 = false; options_disp = "-bjm -num -noprint";}
 
         if      (mystring_contains(nwpwjson["xc"], "-vdw2"))    {has_vdw = true; is_vdw2 = true; }
         else if (mystring_contains(nwpwjson["xc"], "-vdw"))     {has_vdw = true; is_vdw2 = false; }
 
         if (has_disp)
         {
            auto add_disp = [&](const std::string& func_flag) {
               if (!has_disp) return;
               // ensure exactly one -func … prefix
               if (!func_flag.empty()) {
                  // always keep a leading space before subsequent flags
                  options_disp = "-func " + func_flag + (options_disp.empty() ? "" : " " + options_disp);
               }
            };
        
            if      (mystring_contains(nwpwjson["xc"], "revpbe0")) {add_disp("revpbe0");}
            else if (mystring_contains(nwpwjson["xc"], "pbe0"))    {add_disp("pbe0");}
            else if (mystring_contains(nwpwjson["xc"], "hse"))     {add_disp("hse06");}
            else if (mystring_contains(nwpwjson["xc"], "bnl"))     {add_disp("hse06");}  // if that’s really what you want
            else if (mystring_contains(nwpwjson["xc"], "b3lypr"))  {add_disp("b3-lyp");} // treat b3lypr as hybrid remainder path
            else if (mystring_contains(nwpwjson["xc"], "blyp0"))   {add_disp("b3-lyp");} // if this alias is desired
        
            // Non-hybrid GGAs (specific → general)
            else if (mystring_contains(nwpwjson["xc"], "revpbe"))     {add_disp("revpbe");}
            else if (mystring_contains(nwpwjson["xc"], "pbesol"))     {add_disp("pbesol");}
            else if (mystring_contains(nwpwjson["xc"], "pbe96"))      {add_disp("pbe");}
            else if (mystring_contains(nwpwjson["xc"], "xbeef-cpbe")) {add_disp("pbesol");} // confirm
            else if (mystring_contains(nwpwjson["xc"], "beef"))       {add_disp("pbesol");} // confirm
            else if (mystring_contains(nwpwjson["xc"], "blyp"))       {add_disp("b-lyp");}
            else if (mystring_contains(nwpwjson["xc"], "pbe"))        {add_disp("pbe");}
         }
 
         nwpwjson["has_disp"]     = has_disp;
         nwpwjson["is_grimme2"]   = is_grimme2;
         nwpwjson["options_disp"] = options_disp;
         nwpwjson["has_vdw"] = has_vdw;
         nwpwjson["is_vdw2"] = is_vdw2;
 
     } else if (mystring_contains(line, "cutoff")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
           nwpwjson["cutoff"] = {std::stod(ss[1]), 2 * std::stod(ss[1])};
        if (ss.size() > 2)
           nwpwjson["cutoff"] = {std::stod(ss[1]), std::stod(ss[2])};
     } else if (mystring_contains(line, "ewald_ncut")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
           nwpwjson["ewald_ncut"] = std::stoi(ss[1]);
     } else if (mystring_contains(line, "ewald_rcut")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
           nwpwjson["ewald_rcut"] = std::stod(ss[1]);
     } else if ((mystring_contains(line, "unrestricted")) || (mystring_contains(line, "odft"))) {
        nwpwjson["ispin"] = 2;
     } else if (mystring_contains(line, "restricted")) {
        nwpwjson["ispin"] = 1;
     } else if (mystring_contains(line, "mult")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
        {
           int mult = std::stoi(ss[1]);
           nwpwjson["mult"] = mult;
           if (mult > 1) nwpwjson["ispin"] = 2;
        }
     } else if (mystring_contains(line, "eprecondition")) {
        if (ss.size() == 2)
           nwpwjson["eprecondition"] = std::stod(ss[1]);
     } else if (mystring_contains(line, "sprecondition")) {
        if (ss.size() == 2)
           nwpwjson["sprecondition"] = std::stod(ss[1]);
 
     } else if (mystring_contains(line, "tolerances")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
           nwpwjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[1]), 1.0e-4};
        if (ss.size() == 3)
           nwpwjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[2]), 1.0e-4};
        if (ss.size() > 3)
           nwpwjson["tolerances"] = {std::stod(ss[1]), std::stod(ss[2]),
                                    std::stod(ss[3])};
     } else if (mystring_contains(line, "time_step")) {
        ss = mystring_split0(line);
        if (ss.size() > 1)
           nwpwjson["time_step"] = std::stod(ss[1]);
     } else if (mystring_contains(line, "intitial_velocities")) {
        ss = mystring_split0(line);
        if (ss.size() == 2)
          nwpwjson["initial_velocities"] = {std::stod(ss[1]), 12345};
        else if (ss.size() > 2)
          nwpwjson["initial_velocities"] = {std::stod(ss[1]), std::stoi(ss[2])};
        else
          nwpwjson["initial_velocities"] = {298.15, 12345};
 
 
     } else if (mystring_contains(line, "scf")) {
        if (mystring_contains(line, "ks-grassmann-cg"))
           nwpwjson["minimizer"] = 3;
        else if (mystring_contains(line, "ks-grassmann-lmbfgs"))
           nwpwjson["minimizer"] = 6;
        else if (mystring_contains(line, "potential"))
           nwpwjson["minimizer"] = 5;
        else
           nwpwjson["minimizer"] = 8;
 
        if (mystring_contains(line, "ks-grassmann-lmbfgs")) nwpwjson["ks_algorithm"] = 3;
        if (mystring_contains(line, "ks-grassmann-cg"))     nwpwjson["ks_algorithm"] = 2;
        if (mystring_contains(line, "ks-rmm-diis"))         nwpwjson["ks_algorithm"] = 1;
        if (mystring_contains(line, "ks-cg"))               nwpwjson["ks_algorithm"] = 0;
        if (mystring_contains(line, "ks-block-cg"))         nwpwjson["ks_algorithm"] = -1;
 
        // scf_algorithm = 2
        // Pulay / DIIS / Johnson–Pulay (difference-based Pulay with regularization)
        if (mystring_contains(line, "johnson-pulay")) nwpwjson["scf_algorithm"] = 2;
        if (mystring_contains(line, "diis"))          nwpwjson["scf_algorithm"] = 2;
        if (mystring_contains(line, "pulay"))         nwpwjson["scf_algorithm"] = 2;
 
        if (mystring_contains(line, "anderson"))      nwpwjson["scf_algorithm"] = 3;
        if (mystring_contains(line, "broyden"))       nwpwjson["scf_algorithm"] = 1;
        if (mystring_contains(line, "thomas-fermi"))  nwpwjson["scf_algorithm"] = 4;
        if (mystring_contains(line, "simple"))        nwpwjson["scf_algorithm"] = 0;
 
        if (mystring_contains(line, "alpha")) 
           nwpwjson["scf_alpha"] = std::stod(mystring_trim(mystring_split(line, "alpha")[1]));
        if (mystring_contains(line, "beta")) 
           nwpwjson["scf_beta"] = std::stod(mystring_trim(mystring_split(line, "beta")[1]));
        if (mystring_contains(line, "kerker")) 
           nwpwjson["kerker_g0"] = std::stod(mystring_trim(mystring_split(line, "kerker")[1]));
        if (mystring_contains(line, " iterations")) 
           nwpwjson["ks_maxit_orb"] = std::stoi(mystring_trim(mystring_split(line, " iterations")[1]));
        if (mystring_contains(line, "outer_iterations")) 
           nwpwjson["ks_maxit_orbs"] = std::stoi(mystring_trim(mystring_split(line, "outer_iterations")[1]));
        if (mystring_contains(line, "diis_histories")) 
           nwpwjson["diis_histories"] = std::stoi(mystring_trim(mystring_split(line, "diis_histories")[1]));
        if (mystring_contains(line, "extra_rotate")) 
        {
           nwpwjson["scf_extra_rotate"] = true;
           if (mystring_contains(line, "off"))   nwpwjson["scf_extra_rotate"] = false;
           if (mystring_contains(line, "no"))    nwpwjson["scf_extra_rotate"] = false;
           if (mystring_contains(line, "false")) nwpwjson["scf_extra_rotate"] = false;
           if (mystring_contains(line, "on"))    nwpwjson["scf_extra_rotate"] = true;
           if (mystring_contains(line, "yes"))   nwpwjson["scf_extra_rotate"] = true;
           if (mystring_contains(line, "true"))  nwpwjson["scf_extra_rotate"] = true;
        }
 
 
     // smear 
     //SMEAR <sigma default 0.001> 
     //[TEMPERATURE <temperature>] 
     //[FERMI || GAUSSIAN || MARZARI-VANDERBILT default FERMI] 
     //[ORBITALS <integer orbitals default 4>] 
 
     } else if (mystring_contains(line, "cg")) {
        if (mystring_contains(line, "stiefel"))
          nwpwjson["minimizer"] = 4;
        else if (mystring_contains(line, "stich"))
          nwpwjson["minimizer"] = 9;
        else
          nwpwjson["minimizer"] = 1;
 
     } else if (mystring_contains(line, "lmbfgs")) {
        if (mystring_contains(line, "stiefel"))
          nwpwjson["minimizer"] = 7;
        else if (mystring_contains(line, "stich"))
          nwpwjson["minimizer"] = 10;
        else
          nwpwjson["minimizer"] = 2;
 
        int lmbfgs_size = 2;
        ss = mystring_split0(line);
        for (auto iis = 0; iis < ss.size(); ++iis)
          if (mystring_isfloat(ss[iis]))
             lmbfgs_size = std::stoi(ss[iis]);
        if (lmbfgs_size > 2)
           nwpwjson["lmbfgs_size"] = lmbfgs_size;
 
     } else if (mystring_contains(line, "smear")) {
        double kT=0.001;
        double kb=3.16679e-6;
        double temperature;
 
        ss = mystring_split0(line);
        if (ss.size()>1)
          if (mystring_isfloat(ss[1]))
            kT = std::stod(ss[1]);
 
        temperature = kT/kb;
 
        nwpwjson["fractional"] = true;
        nwpwjson["fractional_frozen"] = false;
        nwpwjson["fractional_orbitals"] = {4,4};
        nwpwjson["fractional_kT"] = kT;
        nwpwjson["fractional_temperature"] = temperature;
        nwpwjson["fractional_smeartype"]   = 2;
 
        if (mystring_contains(line, "fixed"))              nwpwjson["fractional_smeartype"] = -1;
        if (mystring_contains(line, "step"))               nwpwjson["fractional_smeartype"] = 0;
        if (mystring_contains(line, "fermi"))              nwpwjson["fractional_smeartype"] = 1;
        if (mystring_contains(line, "gaussian"))           nwpwjson["fractional_smeartype"] = 2;
        if (mystring_contains(line, "hermite"))            nwpwjson["fractional_smeartype"] = 3;
        if (mystring_contains(line, "marzari-vanderbilt")) nwpwjson["fractional_smeartype"] = 4;
        if (mystring_contains(line, "methfessel-paxton"))  nwpwjson["fractional_smeartype"] = 5;
        if (mystring_contains(line, "cold"))               nwpwjson["fractional_smeartype"] = 6;
        if (mystring_contains(line, "lorentzian"))         nwpwjson["fractional_smeartype"] = 7;
        if (mystring_contains(line, "no correction"))      nwpwjson["fractional_smeartype"] = 8;
        if (mystring_contains(line, "frozen"))             nwpwjson["fractional_frozen"] = true;
        if (mystring_contains(line, "orbitals"))  
        {
           //std::cout << "line=" << line << std::endl;
           std::vector<int> norbs;
           norbs.push_back(1);
           norbs.push_back(1);
           //ss = mystring_split0(line);
           ss = mystring_split0(mystring_trim(mystring_split(line, "orbitals")[1]));
           if (ss.size() > 0)
           {
              norbs[0] = std::stoi(ss[0]);
              //std::cout << "ss1=" << ss[1] << std::endl;
           }
           if (ss.size() > 1)
           {
              norbs[1] = std::stoi(ss[1]);
              //std::cout << "ss2=" << ss[2] << std::endl;
           }
           nwpwjson["fractional_orbitals"] = norbs;
        }
        if (mystring_contains(line, "filling"))  
        {
           std::string rr = " " + mystring_ireplace(mystring_split(mystring_split(mystring_trim(mystring_split(line, "filling")[1]),"]")[0],"[")[1], ",", " ");
           //std::vector<double> filling = mystring_double_list(mystring_ireplace(mystring_split(mystring_split(mystring_trim(mystring_split(line, "filling")[1]),"]")[0],"[")[1], ",", " "), " ");
           std::vector<double> filling = mystring_double_list(rr,"");
           nwpwjson["fractional_filling"] = filling;
        }
 
        if (mystring_contains(line, "alpha ")) 
           nwpwjson["fractional_alpha"] = std::stod(mystring_trim(mystring_split(line, "alpha")[1]));
 
        if (mystring_contains(line, "alpha_min ")) 
           nwpwjson["fractional_alpha_min"] = std::stod(mystring_trim(mystring_split(line, "alpha_min")[1]));
 
        if (mystring_contains(line, "alpha_max ")) 
           nwpwjson["fractional_alpha_max"] = std::stod(mystring_trim(mystring_split(line, "alpha_max")[1]));
 
        if (mystring_contains(line, "beta ")) 
           nwpwjson["fractional_beta"] = std::stod(mystring_trim(mystring_split(line, "beta")[1]));
 
        if (mystring_contains(line, "gamma ")) 
           nwpwjson["fractional_gamma"] = std::stod(mystring_trim(mystring_split(line, "gamma")[1]));
 
        if (mystring_contains(line, "temperature"))
        {
           temperature = std::stod(mystring_trim(mystring_split(line, "temperature")[1]));
           kT = temperature/kb;
           nwpwjson["fractional_kT"] = kT;
           nwpwjson["fractional_temperature"] = temperature;
        }
 
     } else if (mystring_contains(line, "vectors")) {
        if (mystring_contains(line, " input"))
          nwpwjson["input_wavefunction_filename"] = mystring_split0(
              mystring_trim(mystring_split(line, " input")[1]))[0];
 
        if (mystring_contains(line, " output"))
          nwpwjson["output_wavefunction_filename"] = mystring_split0(
              mystring_trim(mystring_split(line, " output")[1]))[0];
 
        if (mystring_contains(line, "vinput"))
          nwpwjson["input_v_wavefunction_filename"] = mystring_split0(
              mystring_trim(mystring_split(line, "vinput")[1]))[0];
 
        if (mystring_contains(line, "voutput"))
          nwpwjson["output_v_wavefunction_filename"] = mystring_split0(
              mystring_trim(mystring_split(line, "voutput")[1]))[0];
     } 
     else if (mystring_contains(line, "translation")) 
     {
        if (mystring_contains(line, " off"))        nwpwjson["fix_translation"] = true;
        else if (mystring_contains(line, " no"))    nwpwjson["fix_translation"] = true;
        else if (mystring_contains(line, " false")) nwpwjson["fix_translation"] = true;
       
        else if (mystring_contains(line, " yes")) nwpwjson["fix_translation"] = false;
        else if (mystring_contains(line, " true")) nwpwjson["fix_translation"] = false;
        else if (mystring_contains(line, " on")) nwpwjson["fix_translation"] = false;
        else if (mystring_contains(line, " allow_translation"))
           nwpwjson["fix_translation"] = false;
        else
           nwpwjson["fix_translation"] = true;
     } 
     else if (mystring_contains(line, "rotation")) 
     {
        if (mystring_contains(line, " off"))        nwpwjson["fix_rotation"] = true;
        else if (mystring_contains(line, " no"))    nwpwjson["fix_rotation"] = true;
        else if (mystring_contains(line, " false")) nwpwjson["fix_rotation"] = true;
        else if (mystring_contains(line, " yes"))   nwpwjson["fix_rotation"] = false;
        else if (mystring_contains(line, " true"))  nwpwjson["fix_rotation"] = false;
        else if (mystring_contains(line, " on"))    nwpwjson["fix_rotation"] = false;
        else
          nwpwjson["fix_rotation"] = false;
     } 
     else if (mystring_contains(line, "apc")) 
     {
        if (nwpwjson["apc"].is_null()) {
          json apc;
          nwpwjson["apc"] = apc;
        }
        nwpwjson["apc"]["on"] = true;
        if (mystring_contains(line, " off"))  nwpwjson["apc"]["on"] = false;
        if (mystring_contains(line, "gc"))    nwpwjson["apc"]["Gc"] = mystring_double_list(line, "gc")[0];
        if (mystring_contains(line, "gamma")) nwpwjson["apc"]["gamma"] = mystring_double_list(line, "gamma");
        if (mystring_contains(line, "u"))     nwpwjson["apc"]["u"] = mystring_double_list(line, "u");
        if (mystring_contains(line, "q"))     nwpwjson["apc"]["q"] = mystring_double_list(line, "q");
     } 
     else if (mystring_contains(line, "born")) 
     {
        if (nwpwjson["born"].is_null()) {
          json born;
          nwpwjson["born"] = born;
        }
        nwpwjson["born"]["on"] = true;
        if (mystring_contains(line, " off"))        nwpwjson["born"]["on"] = false;
        if (mystring_contains(line, " norelax"))    nwpwjson["born"]["relax"] = false;
        else if (mystring_contains(line, " relax")) nwpwjson["born"]["relax"] = true;
        if (mystring_contains(line, "dielec"))
           nwpwjson["born"]["dielec"] = std::stod(mystring_split0(mystring_trim(mystring_split(line, " dielec")[1]))[0]);
        if (mystring_contains(line, "rcut"))
           nwpwjson["born"]["rcut"] = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rcut")[1]))[0]);
        if (mystring_contains(line, "bradii"))
           nwpwjson["born"]["bradii"] = mystring_double_list(line, "bradii");
     } 
     else if (mystring_contains(line, "efield")) 
     {
        if (nwpwjson["efield"].is_null()) {
          json efield;
          nwpwjson["efield"] = efield;
        }
        nwpwjson["efield"]["on"] = true;
        if (mystring_contains(line, " off"))      nwpwjson["efield"]["on"] = false;
        if (mystring_contains(line, " periodic")) nwpwjson["efield"]["type"] = 0;
        if (mystring_contains(line, " apc"))      nwpwjson["efield"]["type"] = 1;
        if (mystring_contains(line, " rgrid"))    nwpwjson["efield"]["type"] = 2;
        if (mystring_contains(line, " center"))   nwpwjson["efield"]["center"] = mystring_double_list(line, "center");
        if (mystring_contains(line, " vector"))   nwpwjson["efield"]["vector"] = mystring_double_list(line, "vector");
       
        if ((nwpwjson["efield"]["on"]) && (mystring_contains(line, " on")) &&
            (!mystring_contains(line, " vector")))
          nwpwjson["efield"]["vector"] = mystring_double_list(line, "on");
     } 
     else if (mystring_contains(line, "generalized_poisson")) 
     {
        std::string check = mystring_split0(mystring_trim(mystring_split(line, "generalized_poisson")[1]))[0];
        nwpwjson["generalized_poisson"]["on"] = true;
        if (mystring_contains(check, "off"))   nwpwjson["generalized_poisson"]["on"] = false;
        if (mystring_contains(check, "no"))    nwpwjson["generalized_poisson"]["on"] = false;
        if (mystring_contains(check, "false")) nwpwjson["generalized_poisson"]["on"] = false;
        if (mystring_contains(check, "on"))    nwpwjson["generalized_poisson"]["on"] = true;
        if (mystring_contains(check, "yes"))   nwpwjson["generalized_poisson"]["on"] = true;
        if (mystring_contains(check, "true"))  nwpwjson["generalized_poisson"]["on"] = true;
 
        if (mystring_contains(line, " relax_dielec"))
        {
           check = mystring_split0(mystring_trim(mystring_split(line, " relax_dielec")[1]))[0];
           nwpwjson["generalized_poisson"]["relax_dielec"] = true; // default
           if (mystring_contains(check, "off"))   nwpwjson["generalized_poisson"]["relax_dielec"] = false;
           if (mystring_contains(check, "no"))    nwpwjson["generalized_poisson"]["relax_dielec"] = false;
           if (mystring_contains(check, "false")) nwpwjson["generalized_poisson"]["relax_dielec"] = false;
           if (mystring_contains(check, "on"))    nwpwjson["generalized_poisson"]["relax_dielec"] = true;
           if (mystring_contains(check, "yes"))   nwpwjson["generalized_poisson"]["relax_dielec"] = true;
           if (mystring_contains(check, "true"))  nwpwjson["generalized_poisson"]["relax_dielec"] = true;
        }
        if (mystring_contains(line, " fix_dielec"))   nwpwjson["generalized_poisson"]["relax_dielec"] = false;
        if (mystring_contains(line, " unfix_dielec")) nwpwjson["generalized_poisson"]["relax_dielec"] = true;
 
        if (mystring_contains(line, " cube_dielec"))
        {
           check = mystring_split0(mystring_trim(mystring_split(line, " cube_dielec")[1]))[0];
           nwpwjson["generalized_poisson"]["cube_dielec"] = true;
           if (mystring_contains(check, "off"))   nwpwjson["generalized_poisson"]["cube_dielec"] = false;
           if (mystring_contains(check, "no"))    nwpwjson["generalized_poisson"]["cube_dielec"] = false;
           if (mystring_contains(check, "false")) nwpwjson["generalized_poisson"]["cube_dielec"] = false;
           if (mystring_contains(check, "on"))    nwpwjson["generalized_poisson"]["cube_dielec"] = true;
           if (mystring_contains(check, "yes"))   nwpwjson["generalized_poisson"]["cube_dielec"] = true;
           if (mystring_contains(check, "true"))  nwpwjson["generalized_poisson"]["cube_dielec"] = true;
        }
 
        if (mystring_contains(line, " dielec"))
           nwpwjson["generalized_poisson"]["dielec"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " dielec")[1]))[0]);
        if (mystring_contains(line, " rho0"))
           nwpwjson["generalized_poisson"]["rho0"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rho0")[1]))[0]);
        if (mystring_contains(line, " beta"))
           nwpwjson["generalized_poisson"]["beta"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " beta")[1]))[0]);
        if (mystring_contains(line, " rhomin"))
           nwpwjson["generalized_poisson"]["rhomin"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rhomin")[1]))[0]);
        if (mystring_contains(line, " rhomax"))
           nwpwjson["generalized_poisson"]["rhomax"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rhomax")[1]))[0]);
        if (mystring_contains(line, " rcut_ion"))
           nwpwjson["generalized_poisson"]["rcut_ion"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rcut_ion")[1]))[0]);
        if (mystring_contains(line, " alpha"))
           nwpwjson["generalized_poisson"]["alpha"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " alpha")[1]))[0]);
        if (mystring_contains(line, " maxit"))
           nwpwjson["generalized_poisson"]["maxit"] 
           = std::stoi(mystring_split0(mystring_trim(mystring_split(line, " maxit")[1]))[0]);
        if (mystring_contains(line, " rmin"))
           nwpwjson["generalized_poisson"]["rmin"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rmin")[1]))[0]);
        if (mystring_contains(line, " rmax"))
           nwpwjson["generalized_poisson"]["rmax"] 
           = std::stod(mystring_split0(mystring_trim(mystring_split(line, " rmax")[1]))[0]);
        if (mystring_contains(line, " filter"))
        {
           double x = std::stod(mystring_split0(mystring_trim(mystring_split(line, " filter")[1]))[0]);
           if (std::isnan(x))
              x = 1.0;
           nwpwjson["generalized_poisson"]["filter"] = x;
        }
 
        if (mystring_contains(line, " andreussi"))  nwpwjson["generalized_poisson"]["model"] = 0;
        if (mystring_contains(line, " andreussi2")) nwpwjson["generalized_poisson"]["model"] = 1;
        if (mystring_contains(line, " fattebert"))  nwpwjson["generalized_poisson"]["model"] = 2;
        if (mystring_contains(line, " sphere"))     nwpwjson["generalized_poisson"]["model"] = 3;
     
     } else if (mystring_contains(line, "staged_gpu_fft")) {
        std::string check = mystring_split0(mystring_trim(mystring_split(line, "staged_gpu_fft")[1]))[0];
        nwpwjson["staged_gpu_fft"]["on"] = true;
        if (mystring_contains(check, "off"))   nwpwjson["staged_gpu_fft"]["on"] = false;
        if (mystring_contains(check, "no"))    nwpwjson["staged_gpu_fft"]["on"] = false;
        if (mystring_contains(check, "false")) nwpwjson["staged_gpu_fft"]["on"] = false;
        if (mystring_contains(check, "on"))    nwpwjson["staged_gpu_fft"]["on"] = true;
        if (mystring_contains(check, "yes"))   nwpwjson["staged_gpu_fft"]["on"] = true;
        if (mystring_contains(check, "true"))  nwpwjson["staged_gpu_fft"]["on"] = true;
 
     } else if (mystring_contains(line, "fft_container_size")) {
        int nffts_size = 0;
        try {
           nffts_size = std::stoi(mystring_split0(mystring_trim(mystring_split(line, "fft_container_size")[1]))[0]);
        } catch (const std::invalid_argument& e) {
           std::cerr << "Invalid argument: " << e.what() << std::endl;
        } catch (const std::out_of_range& e) {
            std::cerr << "Out of range: " << e.what() << std::endl;
        }
        if ((nffts_size<100) || (nffts_size>0)) 
           nwpwjson["fft_container_size"] = nffts_size;
     }
     else if (mystring_contains(line, "virtual")) {
        ss = mystring_split0(line);
        if (ss.size()>1) 
        {
           std::vector<int> nexcited(2,0);
 
           try {
              if (ss.size() > 1) nexcited[0] = std::stoi(ss[1]);
              if (ss.size() > 2) nexcited[1] = std::stoi(ss[2]);
           } catch (...) { /* keep defaults */ }
         
           if (nexcited[0] < 0) nexcited[0] = 0;
           if (nexcited[1] < 0) nexcited[1] = 0;
         
           nwpwjson["virtual"] = nexcited;
        }
     }
     else if ((mystring_contains(line, "pspspin")) &&
              (mystring_contains(line, "off") ||
               mystring_contains(line, ".false.") ||
               mystring_contains(line, "F"))) {
 
        nwpwjson["pspspin"] = false;
        nwpwjson.erase("pspspin_up");
        nwpwjson.erase("pspspin_down");
     }
     else if (mystring_contains(line, "pspspin")) {
        std::istringstream iss(line);
        std::string keyword, spin, lstr, mstr;
        double penalty;
        int ion;
        int m=-9;
 
        bool not_m = false;
        iss >> keyword >> spin;
        
        if (mystring_contains(spin, "not_m")) {
           not_m = true;
           iss >> m >> spin >> lstr >> penalty;
        }
        else
           iss >> lstr >> penalty;
 
        if (spin == "alpha") spin = "up";
        if (spin == "beta")  spin = "down";
 
        std::transform(lstr.begin(), lstr.end(), lstr.begin(), ::tolower);
 
        // L -> integer mapping
        std::map<std::string, int> l_map = {
            {"s", 0}, {"p", 1}, {"d", 2}, {"f", 3},
            {"0", 0}, {"1", 1}, {"2", 2}, {"3", 3}
        };
 
        int lval = -1;
        if (l_map.find(lstr) != l_map.end()) {
           lval = l_map[lstr];
        } else {
           std::cerr << "[WARNING] Unrecognized l value: " << lstr << std::endl;
        }
 
        std::vector<int> ions;
        while (iss >> ion)
           ions.push_back(ion);
 
        if (!ions.empty()) {
           json entry;
           entry["not_m"] = not_m;
           entry["spin"]  = spin;
           entry["lstr"]  = lstr;     // original string (optional but helpful)
           entry["l"]     = lval;
           if (not_m) entry["m"]     = m;
           entry["penalty"]  = penalty;
           entry["ions"]  = ions;
 
           nwpwjson["pspspin"] = true;
 
           if (spin == "up") { 
              if (!nwpwjson.contains("pspspin_up")) nwpwjson["pspspin_up"] = json::array();
              nwpwjson["pspspin_up"].push_back(entry);
           } else if (spin == "down") {
              if (!nwpwjson.contains("pspspin_down")) nwpwjson["pspspin_down"] = json::array();
              nwpwjson["pspspin_down"].push_back(entry);
           }
        }
        else
           std::cerr << "[WARNING] pspspin entry ignored due to missing ion indices: " << line << std::endl;
     }
     else if ((mystring_contains(mystring_lowercase(line), "uterm")) &&
              (mystring_contains(line, "off") ||
               mystring_contains(line, ".false.") ||
               mystring_contains(line, "F"))) {
 
        nwpwjson["uterm"] = false;
        nwpwjson.erase("uterm_list");
     }
     else if (mystring_contains(mystring_lowercase(line), "uterm")) {
        std::istringstream iss(line);
        std::string keyword, lstr;
        double uvalue,jvalue;
        int ion;
        iss >> keyword >> lstr >> uvalue >> jvalue;
 
        std::transform(lstr.begin(), lstr.end(), lstr.begin(), ::tolower);
 
        // L -> integer mapping
        std::map<std::string, int> l_map = {
            {"s", 0}, {"p", 1}, {"d", 2}, {"f", 3},
            {"0", 0}, {"1", 1}, {"2", 2}, {"3", 3}
        };
 
        int lval = -1;
        if (l_map.find(lstr) != l_map.end()) {
           lval = l_map[lstr];
        } else {
           std::cerr << "[WARNING] Unrecognized l value: " << lstr << std::endl;
        }
 
 
        std::vector<json> ion_tokens;
        std::string token;
 
        while (iss >> token) {
           // If it's an integer, store as int
           try {
              int ion = std::stoi(token);
              ion_tokens.push_back(ion);
           } catch (...) {
              ion_tokens.push_back(token);  // store string for later resolution
           }
        }
 
 
        if (!ion_tokens.empty()) {
           json entry;
           entry["lstr"]   = lstr;     // original string (optional but helpful)
           entry["l"]      = lval;
           entry["uvalue"] = uvalue;
           entry["jvalue"] = jvalue;
           entry["ions"]   = ion_tokens;
 
           nwpwjson["uterm"] = true;
           if (!nwpwjson.contains("uterm_list")) 
              nwpwjson["uterm_list"] = json::array();
 
           nwpwjson["uterm_list"].push_back(entry);
 
        }
 
     }
     else if (mystring_contains(mystring_lowercase(line), "includestress")) {
 
        if (mystring_contains(line, " off"))        nwpwjson["includestress"] = false;
        else if (mystring_contains(line, " no"))    nwpwjson["includestress"] = false;
        else if (mystring_contains(line, " false")) nwpwjson["includestress"] = false;
 
        else if (mystring_contains(line, " yes"))   nwpwjson["includestress"] = true; 
        else if (mystring_contains(line, " true"))  nwpwjson["includestress"] = true; 
        else if (mystring_contains(line, " on"))    nwpwjson["includestress"] = true; 
        else
           nwpwjson["includestress"] = true;
 
     }
     else if (mystring_contains(mystring_lowercase(line), "stress_numerical")) {
 
        if (mystring_contains(line, " off"))        nwpwjson["stress_numerical"] = false;
        else if (mystring_contains(line, " no"))    nwpwjson["stress_numerical"] = false;
        else if (mystring_contains(line, " false")) nwpwjson["stress_numerical"] = false;
 
        else if (mystring_contains(line, " yes"))   nwpwjson["stress_numerical"] = true; 
        else if (mystring_contains(line, " true"))  nwpwjson["stress_numerical"] = true; 
        else if (mystring_contains(line, " on"))    nwpwjson["stress_numerical"] = true; 
        else
           nwpwjson["stress_numerical"] = true;
     }
 
 
     ++cur;
     if (mystring_contains(lines[cur], "end"))
       --endcount;
   }
 
   *curptr = cur;
 
   return nwpwjson;
}

/************************************************** 
 *                                                * 
 *                parse_thermo                    *
 *                                                * 
 **************************************************/
static json parse_thermo(json thermojson, int *curptr,
                         std::vector<std::string> lines) {

   int cur = *curptr;
   int endcount = 1;
   ++cur;
   std::string line;
   std::vector<std::string> ss;
 
   while (endcount > 0) {
      line = mystring_lowercase(lines[cur]);

      if (mystring_contains(line, "temperature")) {
          ss = mystring_split0(line);

          if (ss.size() > 1) {
              double val = std::stod(ss[1]);

              if (ss.size() > 2) {
                  std::string unit = ss[2];

                  if (unit == "c")
                      val += 273.15;
                  else if (unit == "f")
                      val = (val - 32.0) * (5.0/9.0) + 273.15;
              }

              thermojson["temperature"] = val;
          }

      } else if (mystring_contains(line, "pressure")) {
          ss = mystring_split0(line);

          if (ss.size() > 1) {
              double val = std::stod(ss[1]); // default is Pa

              if (ss.size() > 2) {
                  std::string unit = ss[2];

                  if (unit == "gpa")
                      val *= 1.0e9;
                  else if (unit == "kpa")
                      val *= 1.0e3;          // 1,000 Pa
                  else if (unit == "mpa")
                      val *= 1.0e6;          // 1,000,000 Pa

                  // --- imperial ---
                  else if (unit == "psi")
                      val *= 6894.757;       // Pounds per square inch

                  // --- mercury ---
                  else if (unit == "torr")
                      val *= 133.322368;     // 1/760 of an atmosphere
                  else if (unit == "mmhg")
                      val *= 133.322387;     // Very close to Torr, often used interchangeably
                  else if (unit == "inhg")
                      val *= 3386.389;       // Inches of Mercury (at 32°F / 0°C)

                  // --- bar family ---
                  else if (unit == "kbar")
                      val *= 1.0e8;
                  else if (unit == "bar")
                      val *= 1.0e5;

                  // --- atmosphere ---
                  else if (unit == "atm")
                      val *= 101325.0;
              }

              thermojson["pressure"] = val;
          }

      } else if (mystring_contains(line, "freq_scale")) {
           ss = mystring_split0(line);

           if (ss.size() > 1)
               thermojson["freq_scale"] = std::stod(ss[1]);
      }
     
      ++cur;
      if (mystring_contains(lines[cur], "end"))
         --endcount;
   }
 
   *curptr = cur;
 
   return thermojson;
}
      


/**************************************************
 *                                                *
 *                parse_driver                    *
 *                                                *
 **************************************************/
static json parse_driver(json driverjson, int *curptr,
                         std::vector<std::string> lines) {
  // json driverjson;

  int cur = *curptr;
  int endcount = 1;
  ++cur;
  std::string line;
  std::vector<std::string> ss;

  while (endcount > 0) {
    line = mystring_lowercase(lines[cur]);

    if (mystring_contains(line, "delta_epsilon")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["delta_epsilon"] = std::stod(ss[1]);

    } else if (mystring_contains(line, "use_fd_stress")) {
      bool flag = true;
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        std::string val = ss[1];
        std::transform(val.begin(), val.end(), val.begin(), ::tolower);
        if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
          flag = false;
      }
      driverjson["use_fd_stress"] = flag;

    } else if (mystring_contains(line, "elastic_symmetry_on")) {
      bool flag = true;
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        std::string val = ss[1];
        std::transform(val.begin(), val.end(), val.begin(), ::tolower);
        if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
          flag = false;
      }
      driverjson["elastic_symmetry_on"] = flag;

    } else if (mystring_contains(line, "full_9x9")) {
      bool flag = true;
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        std::string val = ss[1];
        std::transform(val.begin(), val.end(), val.begin(), ::tolower);
        if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
          flag = false;
      }
      driverjson["full_9x9"] = flag;

    } else if (mystring_contains(line, "relax_ions_in_fd")) {
      bool flag = true;
      ss = mystring_split0(line);
      if (ss.size() > 1) {
        std::string val = ss[1];
        std::transform(val.begin(), val.end(), val.begin(), ::tolower);
        if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
          flag = false;
      }
      driverjson["relax_ions_in_fd"] = flag;

    } else if (mystring_contains(line, "lattice_maxiter")) {
       ss = mystring_split0(line);
       if (ss.size() > 1)
          driverjson["lattice_maxiter"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "lattice_gmax")) {
       ss = mystring_split0(line);
       if (ss.size() == 2)
          driverjson["lattice_gmax"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "lattice_step")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["lattice_step"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "lattice_xmin")) {
       ss = mystring_split0(line);
       if (ss.size() == 2)
          driverjson["lattice_xmin"] = std::stod(ss[1]);

    } else if (mystring_contains(line, "use_frozen_lattice")) {
       bool flag = true;
       ss = mystring_split0(line);
       if (ss.size() > 1) {
          std::string val = ss[1];
          std::transform(val.begin(), val.end(), val.begin(), ::tolower);
          if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
             flag = false;
       }
       driverjson["use_frozen_lattice"] = flag;
       
    } else if (mystring_contains(line, "lattice_tolerance")) {
       ss = mystring_split0(line);
       driverjson["lattice_tolerance"] = std::stod(ss[1]);

    } else if (mystring_contains(line, "combined_maxiter")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["combined_maxiter"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "combined_gmax")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["combined_gmax"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "combined_step")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["combined_step"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "combined_xmin")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["combined_xmin"] = std::stod(ss[1]);

    } else if (mystring_contains(line, "maxiter")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["maxiter"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "loose")) {
      driverjson["gmax"] = 0.00450;
      driverjson["grms"] = 0.00300;
      driverjson["xmax"] = 0.01800;
      driverjson["xrms"] = 0.01200;
    } else if (mystring_contains(line, "default")) {
      driverjson["gmax"] = 0.00045;
      driverjson["grms"] = 0.00030;
      driverjson["xmax"] = 0.00180;
      driverjson["xrms"] = 0.01200;
    } else if (mystring_contains(line, "tight")) {
      driverjson["gmax"] = 0.000015;
      driverjson["grms"] = 0.00001;
      driverjson["xmax"] = 0.00006;
      driverjson["xrms"] = 0.00004;
    } else if (mystring_contains(line, "gmax")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["gmax"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "grms")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["grms"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "xmax")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["xmax"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "xrms")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["xrms"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "eprec")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["eprec"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "trust")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["trust"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "sadstp")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["tsadstp"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "clear")) {
      driverjson["clear"] = true;
    } else if (mystring_contains(line, "redoautoz")) {
      driverjson["redoautoz"] = true;
    } else if (mystring_contains(line, "inhess")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["inhess"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "hessian")) {
        bool flag = true;
        ss = mystring_split0(line);
        if (ss.size() > 1) {
           std::string val = ss[1];
           std::transform(val.begin(), val.end(), val.begin(), ::tolower);
           if (val == "0" || val == "false" || val == "no" || val == "off" || val == "noprint")
              flag = false;
        }
        driverjson["hessian_print"] = flag;
    } else if (mystring_contains(line, "moddir")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["moddir"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "vardir")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["vardir"] = std::stoi(ss[1]);
    } else if (mystring_contains(line, "nofirstneg")) {
      driverjson["nofirstneg"] = true;
    } else if (mystring_contains(line, "firstneg")) {
      driverjson["firstneg"] = true;
    } else if (mystring_contains(line, "bscale")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["bscale"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "ascale")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["ascale"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "tscale")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["tscale"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "hscale")) {
      ss = mystring_split0(line);
      if (ss.size() == 2)
        driverjson["hscale"] = std::stod(ss[1]);
    } else if (mystring_contains(line, "noxyz")) {
      driverjson["noxyz"] = true;
    } else if (mystring_contains(line, "xyz")) {
      ss = mystring_split0(line);
      driverjson["xyz"] = ss[1];
    } else if (mystring_contains(line, "geometry_only")) {
        driverjson["relax_type"] = 0;
    } else if (mystring_contains(line, "lattice_only")) {
        driverjson["relax_type"] = 1;
    } else if (mystring_contains(line, "geometry_lattice_alternating")) {
        driverjson["relax_type"] = 2;
    } else if (mystring_contains(line, "geometry_lattice_combined")) {
        driverjson["relax_type"] = 3;
    } else if (mystring_contains(line, "lmbfgs_size")) {
      ss = mystring_split0(line);
      if (ss.size() > 1)
        driverjson["lmbfgs_size"] = std::stoi(ss[1]);

    }


    ++cur;
    if (mystring_contains(lines[cur], "end"))
      --endcount;

  }

  *curptr = cur;

  return driverjson;
}

/**************************************************
 *                                                *
 *                parse_constraints               *
 *                                                *
 **************************************************/
 //### Adding reaction ###
//# reaction_type    = AB + C --> AC + B
//# reaction_indexes = 1 2 6
//# reaction_gamma   = -2.400
//##### current gamma=-2.400 ######
//constraints
//   clear
//   spring bondings 1.000000 -2.400 1.0 1 2 -1.0 1 6
//   spring bond 1 2 1.000000 1.2 
//end

static json parse_constraints(json constraintsjson, int *curptr, std::vector<std::string> lines) 
{
   int cur = *curptr;
   int endcount = 1;
   ++cur;
   std::string line;
   std::vector<std::string> ss;
 
   while (endcount > 0) {
     line = mystring_lowercase(lines[cur]);
 
     if (mystring_contains(line, "clear")) {
         constraintsjson.clear();
         
     } else if ((mystring_contains(line, "spring")) && 
                (mystring_contains(line, "bondings"))) {
        int bcount = 0;
        if (!constraintsjson["bondings"].is_null())
           bcount = constraintsjson["bondings"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " bondings")[1]));
        int    n0       = (ss.size()-2)/3;
        double Kspring0 = std::stod(ss[0]);
        double gamma0   = std::stod(ss[1]);
        std::vector<int> indexes;
        std::vector<double> coef;
        for (auto i=0; i<n0; ++i)
        {
            coef.push_back(std::stod(ss[3*i+2]));
            indexes.push_back(std::stoi(ss[3*i+3]));
            indexes.push_back(std::stoi(ss[3*i+4]));
        }
        constraintsjson["bondings"][bcount]["coef"]     = coef;
        constraintsjson["bondings"][bcount]["indexes"]  = indexes;
        constraintsjson["bondings"][bcount]["Kspring0"] = Kspring0;
        constraintsjson["bondings"][bcount]["gamma0"]   = gamma0;

     } else if ((mystring_contains(line, "spring")) &&  
                (mystring_contains(line, " cbond"))) {   
        int cbcount = 0;
        if (!constraintsjson["cbond"].is_null())
           cbcount = constraintsjson["cbond"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " cbond")[1]));
        int i0 = std::stoi(ss[0]);
        int j0 = std::stoi(ss[1]);
        int k0 = std::stoi(ss[2]);
        int l0 = std::stoi(ss[3]);
        double Kspring0 = std::stod(ss[4]);
        double Rij0 = std::stod(ss[5]);
        double Rkl0 = std::stod(ss[6]);
        constraintsjson["cbond"][cbcount]["i0"]       = i0;
        constraintsjson["cbond"][cbcount]["j0"]       = j0;
        constraintsjson["cbond"][cbcount]["k0"]       = k0;
        constraintsjson["cbond"][cbcount]["l0"]       = l0;
        constraintsjson["cbond"][cbcount]["Kspring0"] = Kspring0;
        constraintsjson["cbond"][cbcount]["Rij0"]     = Rij0;
        constraintsjson["cbond"][cbcount]["Rkl0"]     = Rkl0;
     
     } else if ((mystring_contains(line, "spring")) && 
                (mystring_contains(line, " bond"))) {
        int bcount = 0;
        if (!constraintsjson["bond"].is_null())
           bcount = constraintsjson["bond"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " bond")[1]));
        int i0 = std::stoi(ss[0]);
        int j0 = std::stoi(ss[1]);
        double Kspring0 = std::stod(ss[2]);
        double R0 = std::stod(ss[3]);
        constraintsjson["bond"][bcount]["i0"]       = i0;
        constraintsjson["bond"][bcount]["j0"]       = j0;
        constraintsjson["bond"][bcount]["Kspring0"] = Kspring0;
        constraintsjson["bond"][bcount]["R0"]       = R0;
     } else if ((mystring_contains(line, "spring")) &&
                (mystring_contains(line, "angle"))) {
        int acount = 0;
        if (!constraintsjson["angle"].is_null())
           acount = constraintsjson["angle"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " angle")[1]));
        int i0 = std::stoi(ss[0]);
        int j0 = std::stoi(ss[1]);
        int k0 = std::stoi(ss[2]);
        double Kspring0 = std::stod(ss[3]);
        double Theta0   = std::stod(ss[4]);
        constraintsjson["angle"][acount]["i0"]       = i0;
        constraintsjson["angle"][acount]["j0"]       = j0;
        constraintsjson["angle"][acount]["k0"]       = k0;
        constraintsjson["angle"][acount]["Kspring0"] = Kspring0;
        constraintsjson["angle"][acount]["Theta0"]   = Theta0;
     } else if ((mystring_contains(line, "spring")) &&
                (mystring_contains(line, " dihedral"))) {
        int dcount = 0;
        if (!constraintsjson["dihedral"].is_null())
           dcount = constraintsjson["dihedral"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " dihedral")[1]));
        int i0 = std::stoi(ss[0]);
        int j0 = std::stoi(ss[1]);
        int k0 = std::stoi(ss[2]);
        int l0 = std::stoi(ss[3]);
        double Kspring0 = std::stod(ss[4]);
        double phi0     = std::stod(ss[5]);
        constraintsjson["dihedral"][dcount]["i0"]       = i0;
        constraintsjson["dihedral"][dcount]["j0"]       = j0;
        constraintsjson["dihedral"][dcount]["k0"]       = k0;
        constraintsjson["dihedral"][dcount]["l0"]       = l0;
        constraintsjson["dihedral"][dcount]["Kspring0"] = Kspring0;
        constraintsjson["dihedral"][dcount]["phi0"]     = phi0;
     } else if ((mystring_contains(line, "spring")) &&
                (mystring_contains(line, " cihedral"))) {
        int ccount = 0;
        if (!constraintsjson["cihedral"].is_null())
           ccount = constraintsjson["cihedral"].size();
        ss = mystring_split0(mystring_trim(mystring_split(line, " cihedral")[1]));
        int i0 = std::stoi(ss[0]);
        int j0 = std::stoi(ss[1]);
        int k0 = std::stoi(ss[2]);
        int l0 = std::stoi(ss[3]);
        double Kspring0 = std::stod(ss[4]);
        double phi0     = std::stod(ss[5]);
        constraintsjson["cihedral"][ccount]["i0"]       = i0;
        constraintsjson["cihedral"][ccount]["j0"]       = j0;
        constraintsjson["cihedral"][ccount]["k0"]       = k0;
        constraintsjson["cihedral"][ccount]["l0"]       = l0;
        constraintsjson["cihedral"][ccount]["Kspring0"] = Kspring0;
        constraintsjson["cihedral"][ccount]["phi0"]     = phi0;
     }

 
     ++cur;
     if (mystring_contains(lines[cur], "end"))
       --endcount;
   }
   *curptr = cur;
   return constraintsjson;
}




/**************************************************
 *                                                *
 *                parse_rtdbjson                  *
 *                                                *
 **************************************************/

json parse_rtdbjson(json rtdb) {
  std::vector<std::string> lines = rtdb["nwinput_lines"];
  int n = rtdb["nwinput_nlines"];
  int cur = rtdb["nwinput_cur"];

  bool foundtask = false;
  while ((cur < n) && (!foundtask)) {

    if (mystring_contains(mystring_lowercase(lines[cur]), "unset ")) {
       std::vector<std::string> ss = mystring_split0(lines[cur]);
       if (ss.size() > 1)
          auto count_erase = rtdb.erase(ss[1]);
    //} else if (mystring_contains(mystring_lowercase(lines[cur]), "set ")) {
    //   std::vector<std::string> ss = mystring_split0(lines[cur]);
    //   if (ss.size() > 2)
    //      rtdb[ss[1]] = ss[2];
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "set ")) {

        std::vector<std::string> ss = mystring_split0(lines[cur]);
 
        if (ss.size() > 2) {
 
            std::string key = ss[1];
            std::string val = ss[2];
 
            // ---- type conversion ----
            json jval;
            if (val == "false" || val == ".false.") jval = false;
            else if (val == "true" || val == ".true.") jval = true;
            else {
                try { jval = std::stod(val); }
                catch (...) { jval = val; }
            }
 
            // ---- hierarchical insert ----
            std::vector<std::string> parts = mystring_split(key, ":");
 
            json* ptr = &rtdb;
 
            for (size_t i = 0; i < parts.size() - 1; ++i) {
 
                if (!(*ptr)[parts[i]].is_object()) {
                    (*ptr)[parts[i]] = json::object();
                }
 
                ptr = &((*ptr)[parts[i]]);
            }
 
            (*ptr)[parts.back()] = jval;
        }

    } else if (mystring_contains(mystring_lowercase(lines[cur]), "start")) {
       rtdb["dbname"] = mystring_trim( mystring_split(mystring_split(lines[cur], "start")[1], "\n")[0]);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "geometry")) {
       rtdb["geometries"] = parse_geometry(rtdb["geometries"], &cur, lines);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "title")) {
       rtdb["title"] = mystring_trim(mystring_ireplace( mystring_split(mystring_ireplace(lines[cur], "TITLE", "title"), "title")[1], "\"", ""));
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "charge")) {
       rtdb["charge"] = std::stoi(mystring_trim(mystring_split(mystring_split(lines[cur], "charge")[1], "\n")[0]));
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "nwpw")) {
       rtdb["nwpw"] = parse_nwpw(rtdb["nwpw"], &cur, lines);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "driver")) {
       rtdb["driver"] = parse_driver(rtdb["driver"], &cur, lines);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "thermo")) {
       rtdb["thermo_param"] = parse_thermo(rtdb["thermo_param"], &cur, lines);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "constraints")) {
       rtdb["constraints"] = parse_constraints(rtdb["constraints"], &cur, lines);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "task")) {
       rtdb["current_task"] = lines[cur];
       foundtask = true;
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "print")) {
       rtdb["print"] = mystring_trim(
           mystring_split(mystring_split(lines[cur], "print")[1], "\n")[0]);
    } else if (mystring_contains(mystring_lowercase(lines[cur]), "redirect_filename")) {
       rtdb["redirect_filename"] = mystring_trim(mystring_split(mystring_split(lines[cur], "redirect_filename")[1], "\n")[0]);
    }

    ++cur;
  }
  rtdb["nwinput_cur"] = cur;
  rtdb["foundtask"] = foundtask;

  return rtdb;
}

/**************************************************
 *                                                *
 *               parse_nwinput                    *
 *                                                *
 **************************************************/
/**
 * @brief Parse an NWChem-style input deck and construct the initial RTDB state.
 *
 * This function parses an input deck written in NWChem syntax and produces
 * a JSON-encoded RTDB (runtime database) string that represents the initial
 * state for PWDFT execution.
 *
 * ### Restart semantics
 * - If a `restart <name>` directive is present (and not commented out),
 *   the RTDB is loaded from:
 *
 *     `<permanent_dir>/<name>.json`
 *
 *   This RTDB becomes the authoritative initial state.
 *
 * - If no restart is requested, a new, empty RTDB structure is initialized.
 *
 * - The `restart` directive has higher priority than `start`:
 *   - `restart <name>` → dbname = `<name>`
 *   - `start <name>`   → dbname = `<name>` (only if restart is absent)
 *   - otherwise        → dbname = `"nwchemex"`
 *
 * ### Execution model
 * - Restart is a pure data operation:
 *   - Previously executed tasks are NOT replayed.
 *   - No implicit wavefunction initialization is performed.
 *   - Continuation depends solely on RTDB content and referenced files.
 *
 * ### Directory semantics
 * - `permanent_dir` specifies the location of durable state
 *   (RTDB JSON, wavefunctions, etc.).
 * - `scratch_dir` is treated as temporary workspace only and is never
 *   relied upon for restart correctness.
 *
 * ### Error handling
 * - If a restart is requested but the RTDB JSON file does not exist,
 *   this function throws a runtime error.
 *
 * ### Compatibility
 * - The original input deck is preserved line-by-line in the RTDB
 *   (`nwinput_lines`) for downstream parsing.
 * - Existing `.nw` input files continue to work unchanged.
 *
 * @param nwinput Full contents of the NWChem input deck as a string.
 * @return A JSON string representing the initialized RTDB state.
 *
 * @throws std::runtime_error
 *         If a restart is requested and the corresponding RTDB file
 *         cannot be found.
 *
 * @note RTDB provenance fields:
 * - `created` is set only when a new RTDB is initialized and is preserved
 *   across restarts.
 * - `last_modified` is updated each time the RTDB is parsed or extended.
 */

std::string parse_nwinput(std::string nwinput) 
{
   // fetch the permanent_dir and scratch_dir
   std::string permanent_dir = ".";
   std::string scratch_dir = ".";
   std::string psp_library_dir = "";
   //if (mystring_contains(mystring_lowercase(nwinput), "permanent_dir")) {
   //  if (!mystring_contains( mystring_trim(mystring_split( mystring_split(nwinput, "permanent_dir")[0], "\n") .back()), "#"))
   //    permanent_dir = mystring_rtrim_slash(mystring_trim(mystring_split( mystring_split(nwinput, "permanent_dir")[1], "\n")[0]));
   //}
   //if (mystring_contains(mystring_lowercase(nwinput), "scratch_dir")) {
   //  if (!mystring_contains( mystring_trim( mystring_split(mystring_split(nwinput, "scratch_dir")[0], "\n") .back()), "#"))
   //    scratch_dir = mystring_rtrim_slash(mystring_trim(
   //        mystring_split(mystring_split(nwinput, "scratch_dir")[1], "\n")[0]));
   //}
   //if (mystring_contains(mystring_lowercase(nwinput), "psp_library_dir")) {
   //  if (!mystring_contains( mystring_trim( mystring_split(mystring_split(nwinput, "psp_library_dir")[0], "\n") .back()), "#"))
   //     psp_library_dir = mystring_rtrim_slash(mystring_trim(mystring_split(mystring_split(nwinput, "psp_library_dir")[1], "\n")[0]));
   //}
 
   // fetch the dbname
   std::string dbname = "nwchemex";
   //if (mystring_contains(mystring_lowercase(nwinput), "start")) {
   //   if (!mystring_contains( mystring_trim(mystring_split( mystring_split(nwinput, "start")[0], "\n") .back()), "#"))
   //      dbname = mystring_trim(mystring_split(mystring_split(nwinput, "start")[1], "\n")[0]);
   //}
 
   json rtdb;

   // read a JSON file
   //std::string out = nwinput;
   //std::replace(out.begin(), out.end(), ';', '\n');
   //std::vector<std::string> lines = mystring_split(out, "\n");


   // split nwinput into lines, splitting on eoln and ;
   std::vector<std::string> lines;
   std::string current_line;
   bool in_comment = false;

   for (char c : nwinput) {
       if (c == '#') in_comment = true;

       if (c == '\n') {
           lines.push_back(current_line);
           current_line.clear();
           in_comment = false;
       } else if (c == ';' && !in_comment) {
           lines.push_back(current_line);
           current_line.clear();
       } else if (!in_comment) {
           current_line.push_back(c);
       }
   }
   if (!current_line.empty()) lines.push_back(current_line);

   
   // split nwinput into lines, splitting on eoln and ;
   /*
   std::string out = nwinput;
   constexpr char SENTINEL = '\x1F';
   bool in_comment = false;
   for (size_t i=0; i<out.length(); ++i)
   {
       char c= out[i];
       if (c=='#')  in_comment = true;
       if (c=='\n') in_comment = false;
       if ((c==';') && (in_comment)) out[i]=SENTINEL;
   }
   std::replace(out.begin(), out.end(), ';', '\n');
   std::replace(out.begin(), out.end(), SENTINEL, ';');
   std::vector<std::string> lines = mystring_split(out, "\n");
 
   // Remove comments
   for (auto i=lines.begin(); i!=lines.end(); ++i)
      *i = mystring_split(*i, "#")[0];
      */


   bool found_restart = false;

   for (const auto& raw_line : lines)
   {
      std::string line = mystring_rtrim(mystring_ltrim(raw_line));
 
      line = mystring_split(line, "#")[0];
      line = mystring_rtrim(mystring_ltrim(line));
      if (line.empty()) continue;
 
      auto tokens = mystring_split0(line);
      if (tokens.empty()) continue;
 
      const std::string key = mystring_lowercase(tokens[0]);
 
      if (key == "permanent_dir") {
          if (tokens.size() > 1)
              permanent_dir = mystring_rtrim_slash(tokens[1]);
      }
      else if (key == "scratch_dir") {
          if (tokens.size() > 1)
              scratch_dir = mystring_rtrim_slash(tokens[1]);
      }
      else if (key == "psp_library_dir") {
          if (tokens.size() > 1)
              psp_library_dir = mystring_rtrim_slash(tokens[1]);
      }
      else if (key == "start") {
          if (tokens.size() > 1)
              dbname = tokens[1];
      }
      else if (key == "restart") {
          dbname = (tokens.size() > 1) ? tokens[1] : dbname;
          found_restart = true;
          break;
      }
   }


   //if ((mystring_contains(mystring_lowercase(nwinput), "restart")) &&
   //    (!mystring_contains(mystring_trim(mystring_split(mystring_split(nwinput,"restart")[0],"\n").back()),"#"))) 
   if (found_restart)
   {
       //dbname = mystring_trim(mystring_split(mystring_split(nwinput, "restart")[1], "\n")[0]);
      
      // read a JSON file
      std::string dbname0 = permanent_dir + "/" + dbname + ".json";
      std::ifstream ifile(dbname0);
      if (!ifile.good()) 
      {
         throw std::runtime_error("Restart requested but RTDB file not found: " + dbname0); 
      }
      ifile >> rtdb;

      if (!rtdb.contains("provenance")) 
      {
         // provenance is metadata only — never consulted for execution logic
         // backward compatibility
         rtdb["provenance"]["origin"] = {
             {"creator", "unknown"},
             {"created_at", rtdb.value("created", "unknown")}
         };
         rtdb["provenance"]["events"] = json::array();
      }

      json ev;
      ev["type"]   = "restart";
      ev["source"] = dbname0;
      ev["at"]     = iso8601_utc_now();

      rtdb["provenance"]["events"].push_back(ev);

      if (!rtdb.contains("created")) {
          rtdb["created"] = "pwdft:unknown";
      }

   } 
   // intialize the rtdb structure
   else 
   {
      json nwpw, geometries, driver, constraints;
      rtdb["nwpw"] = nwpw;
      rtdb["geometries"] = geometries;
      rtdb["driver"] = driver;
      rtdb["constraints"] = constraints;

      std::string now = iso8601_utc_now();

      rtdb["created"] = "pwdft:"+now;
      if (!rtdb.contains("provenance")) 
      {
         // provenance is metadata only — never consulted for execution logic
         json origin;
         origin["creator"]    = "pwdft";
         origin["created_at"] = now;
         //origin["host"]       = get_hostname();   // optional
         //origin["user"]       = get_username();   // optional
 
         rtdb["provenance"]["origin"] = origin;
         rtdb["provenance"]["events"] = json::array();
      }
   }
 
   // set the dbname
   rtdb["dbname"] = dbname;

   rtdb["last_modified"] = iso8601_utc_now();
 
   // set the permanent_dir and scratch_dir
   rtdb["permanent_dir"] = permanent_dir;
   rtdb["scratch_dir"] = scratch_dir;
   rtdb["psp_library_dir"] = psp_library_dir;
 
   // split nwinput into lines
   //std::vector<std::string> lines = mystring_split(nwinput, "\n");
 
   // Remove comments
   //for (auto i=lines.begin(); i!=lines.end(); ++i)
   //   *i = mystring_split(*i, "#")[0];
 
   rtdb["nwinput_lines"] = lines;
   rtdb["nwinput_nlines"] = lines.size();
   rtdb["nwinput_cur"] = 0;
 
   rtdb = parse_rtdbjson(rtdb);
 
   return rtdb.dump();
}

/**************************************************
 *                                                *
 *               parse_rtdbstring                 *
 *                                                *
 **************************************************/

std::string parse_rtdbstring(std::string rtdbstring) {
  auto rtdb = json::parse(rtdbstring);

  rtdb = parse_rtdbjson(rtdb);

  return rtdb.dump();
}

/**************************************************
 *                                                *
 *                 parse_task                     *
 *                                                *
 **************************************************/
/*
 * ============================================================================
 *                         TASK ID MAP MATRIX REFERENCE TABLE
 * ============================================================================
 * ID  | Module | Tier         | Target Action / Physics Backend Hook
 * ----|--------|--------------|-----------------------------------------------
 * 1   | pspw   | Fundamental  | Single-point total energy snapshot (pspw_minimizer)
 * 2   | pspw   | Fundamental  | Single-point forces/gradients check (pspw_minimizer)
 * 3   | pspw   | Fundamental  | Quasi-Newton standard geometry optimization (pspw_geovib)
 * 4   | pspw   | Fundamental  | Vibrational mode analytics configuration (pspw_geovib)
 * 5   | pspw   | Fundamental  | General frequency evaluations hook (pspw_geovib)
 * 6   | pspw   | Fundamental  | Planar local Steepest Descent relaxation kernel (cpsd)
 * 7   | pspw   | Fundamental  | Car-Parrinello Quantum Molecular Dynamics tracker (cpmd)
 * 8   | pspw   | Fundamental  | Born-Oppenheimer Molecular Dynamics integration (pspw_bomd)
 * 9   | pspw   | Fundamental  | Charge density/molecular property plotting (pspw_dplot)
 * 10  | pspw   | Fundamental  | Single-point macroscopic stress snapshot (pspw_minimizer)
 * 11  | pspw   | Compound     | RTDB-Driven Structural Relaxation (driver_optimizer)
 * 12  | pspw   | Compound     | Mechanical stress-strain elastic constants tensor matrix loop
 * 13  | pspw   | Compound     | Local Hessian-driven transition state locator (Sella)
 * 14  | pspw   | Compound     | Statistical configuration-averaged ensemble energy
 * 15  | pspw   | Compound     | Statistical configuration-averaged ensemble force gradient
 * 16  | pspw   | Compound     | Statistical configuration-averaged ensemble pressure stress
 * 17  | pspw   | Compound     | Disordered/Paramagnetic ensemble coordinate optimization
 * 18  | pspw   | Compound     | Disordered alloy/paramagnetic finite displacement ensemble phonon
 * 19  | pspw   | Compound     | Automated catalytic grid-sweep of surface absorption sites
 * 20  | pspw   | Compound     | Chained interpolation reaction pathway surface TS driver
 * ----|--------|--------------|-----------------------------------------------
 * 21  | band   | Fundamental  | Periodic k-point boundary single-point energy (band_minimizer)
 * 22  | band   | Fundamental  | Periodic k-point boundary single-point force (band_minimizer)
 * 23  | band   | Fundamental  | Standard geometry optimization coordinator (band_geovib)
 * 24  | band   | Fundamental  | Vibrational analytics configuration wrapper (band_geovib)
 * 25  | band   | Fundamental  | Full periodic second-derivative frequency (band_freq)
 * 26  | band   | Fundamental  | Periodic k-point local Steepest Descent relaxation (band_cpsd)
 * 28  | band   | Fundamental  | Periodic Born-Oppenheimer Molecular Dynamics track (band_bomd)
 * 29  | band   | Fundamental  | Full Brillouin zone electronic band structure evaluator
 * 30  | band   | Fundamental  | Periodic single-point cell stress tensor check (band_minimizer)
 * 31  | band   | Compound     | RTDB-Driven Periodic Cell Relaxation (driver_optimizer)
 * 32  | band   | Compound     | Periodic cell mechanical stress-strain elastic constants loop
 * 33  | band   | Compound     | Periodic internal coordinate Hessian transition state locator (Sella)
 * 34  | band   | Compound     | Periodic configuration-averaged ensemble energy solver
 * 35  | band   | Compound     | Periodic configuration-averaged ensemble gradient solver
 * 36  | band   | Compound     | Periodic configuration-averaged ensemble pressure stress solver
 * 37  | band   | Compound     | Periodic ensemble coordinate relaxation driver loop
 * 38  | band   | Compound     | Periodic ensemble finite displacement phonon matrix evaluator
 * 39  | band   | Compound     | Periodic surface slab grid-sweep site absorption locator
 * 40  | band   | Compound     | Periodic surface path-chained reaction transition state driver
 * ----|--------|--------------|-----------------------------------------------
 * 50  | file   | File Task    | Non-physics execution input format/file serialization block
 * ----|--------|--------------|-----------------------------------------------
 * 71  | pspw   | Agentic      | Multi-image reaction path optimization (Nudged Elastic Band)
 * 72  | pspw   | Agentic      | Force-inversion global saddle-point locator (Dimer method)
 * 73  | pspw   | Agentic      | Multi-volume scaling, loop relaxation, & Bulk Modulus fitting
 * 74  | pspw   | Agentic      | Global structural optimization via stochastic coordinate rattling
 * 75  | pspw   | Agentic      | Evolutionary material/crystal discovery (USPEX framework track)
 * 76  | pspw   | Agentic      | Unsupervised confidence-based ML Potential frame extractor
 * 77  | pspw   | Agentic      | Autonomous failure recovery runtime monitor (Auto-Heal)
 * ----|--------|--------------|-----------------------------------------------
 * 81  | band   | Agentic      | Periodic multi-image reaction path optimization (Nudged Elastic Band)
 * 82  | band   | Agentic      | Periodic force-inversion local saddle-point locator (Dimer method)
 * 83  | band   | Agentic      | Periodic multi-volume scaling, EOS bulk modulus curve fitting
 * 84  | band   | Agentic      | Periodic global optimization via stochastic crystal box rattling
 * 85  | band   | Agentic      | Periodic evolutionary material/crystal structure discovery searches
 * 86  | band   | Agentic      | Periodic confidence-based ML Potential training data collector
 * 87  | band   | Agentic      | Autonomous periodic solver failure recovery monitor (Auto-Heal)
 * ============================================================================
 */
/*
int parse_task(std::string rtdbstring) 
{
   auto rtdb = json::parse(rtdbstring);
   int task = 0;
   if (rtdb["foundtask"]) 
   {
      // Look for pspw jobs: 1-20
      if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "pspw")) 
      {
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "energy"))           task = 1;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "gradient"))         task = 2;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "optimize"))         task = 3;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "geovib"))           task = 4;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "freq"))             task = 5;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "steepest_descent")) task = 6;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "car-parrinello"))   task = 7;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "born-oppenheimer")) task = 8;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "dplot"))            task = 9;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "stress"))           task = 10;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "relax"))            task = 11; 
      }
 
      // Look for band jobs: 21-40
      if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "band")) 
      {
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "energy"))           task = 21;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "gradient"))         task = 22;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "optimize"))         task = 23;
 
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "freq"))             task = 25;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "steepest_descent")) task = 26;
 
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "born-oppenheimer")) task = 28;
 
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "stress"))           task = 30;
         if (mystring_contains(mystring_lowercase(rtdb["current_task"]), "relax"))            task = 31; 
      }
 
      // Look for file jobs: 50-
      if (mystring_contains(mystring_lowercase(rtdb["current_task"]),"file")) { task=50; }
   }
 
   return task;
}
*/

/**************************************************
 *                                                *
 *                 parse_task                     *
 *                                                *
 **************************************************/
/*
 * ============================================================================
 *                         TASK ID MAP MATRIX REFERENCE TABLE
 * ============================================================================
 * ID  | Module | Tier         | Target Action / Physics Backend Hook
 * ----|--------|--------------|-----------------------------------------------
 * 1   | pspw   | Fundamental  | Single-point total energy snapshot (pspw_minimizer)
 * 2   | pspw   | Fundamental  | Single-point forces/gradients check (pspw_minimizer)
 * 3   | pspw   | Fundamental  | Quasi-Newton standard geometry optimization (pspw_geovib)
 * 4   | pspw   | Fundamental  | Vibrational mode analytics configuration (pspw_geovib)
 * 5   | pspw   | Fundamental  | General frequency evaluations hook (pspw_geovib)
 * 6   | pspw   | Fundamental  | Planar local Steepest Descent relaxation kernel (cpsd)
 * 7   | pspw   | Fundamental  | Car-Parrinello Quantum Molecular Dynamics tracker (cpmd)
 * 8   | pspw   | Fundamental  | Born-Oppenheimer Molecular Dynamics integration (pspw_bomd)
 * 9   | pspw   | Fundamental  | Charge density/molecular property plotting (pspw_dplot)
 * 10  | pspw   | Fundamental  | Single-point macroscopic stress snapshot (pspw_minimizer)
 * 11  | pspw   | Compound     | RTDB-Driven Structural Relaxation (driver_optimizer)
 * 12  | pspw   | Compound     | Mechanical stress-strain elastic constants tensor matrix loop
 * 13  | pspw   | Compound     | Local Hessian-driven transition state locator (Sella)
 * 14  | pspw   | Compound     | Statistical configuration-averaged ensemble energy
 * 15  | pspw   | Compound     | Statistical configuration-averaged ensemble force gradient
 * 16  | pspw   | Compound     | Statistical configuration-averaged ensemble pressure stress
 * 17  | pspw   | Compound     | Disordered/Paramagnetic ensemble coordinate optimization
 * 18  | pspw   | Compound     | Disordered alloy/paramagnetic finite displacement ensemble phonon
 * 19  | pspw   | Compound     | Automated catalytic grid-sweep of surface absorption sites
 * 20  | pspw   | Compound     | Chained interpolation reaction pathway surface TS driver
 * ----|--------|--------------|-----------------------------------------------
 * 21  | band   | Fundamental  | Periodic k-point boundary single-point energy (band_minimizer)
 * 22  | band   | Fundamental  | Periodic k-point boundary single-point force (band_minimizer)
 * 23  | band   | Fundamental  | Standard geometry optimization coordinator (band_geovib)
 * 24  | band   | Fundamental  | Vibrational analytics configuration wrapper (band_geovib)
 * 25  | band   | Fundamental  | Full periodic second-derivative frequency (band_freq)
 * 26  | band   | Fundamental  | Periodic k-point local Steepest Descent relaxation (band_cpsd)
 * 28  | band   | Fundamental  | Periodic Born-Oppenheimer Molecular Dynamics track (band_bomd)
 * 29  | band   | Fundamental  | Full Brillouin zone electronic band structure evaluator
 * 30  | band   | Fundamental  | Periodic single-point cell stress tensor check (band_minimizer)
 * 31  | band   | Compound     | RTDB-Driven Periodic Cell Relaxation (driver_optimizer)
 * 32  | band   | Compound     | Periodic cell mechanical stress-strain elastic constants loop
 * 33  | band   | Compound     | Periodic internal coordinate Hessian transition state locator (Sella)
 * 34  | band   | Compound     | Periodic configuration-averaged ensemble energy solver
 * 35  | band   | Compound     | Periodic configuration-averaged ensemble gradient solver
 * 36  | band   | Compound     | Periodic configuration-averaged ensemble pressure stress solver
 * 37  | band   | Compound     | Periodic ensemble coordinate relaxation driver loop
 * 38  | band   | Compound     | Periodic ensemble finite displacement phonon matrix evaluator
 * 39  | band   | Compound     | Periodic surface slab grid-sweep site absorption locator
 * 40  | band   | Compound     | Periodic surface path-chained reaction transition state driver
 * ----|--------|--------------|-----------------------------------------------
 * 50  | file   | File Task    | Non-physics execution input format/file serialization block  
 * ----|--------|--------------|-----------------------------------------------
 * 71  | pspw   | Agentic      | Multi-image reaction path optimization (Nudged Elastic Band)
 * 72  | pspw   | Agentic      | Force-inversion global saddle-point locator (Dimer method)
 * 73  | pspw   | Agentic      | Multi-volume scaling, loop relaxation, & Bulk Modulus fitting
 * 74  | pspw   | Agentic      | Global structural optimization via stochastic coordinate rattling
 * 75  | pspw   | Agentic      | Evolutionary material/crystal discovery (USPEX framework track)
 * 76  | pspw   | Agentic      | Unsupervised confidence-based ML Potential frame extractor
 * 77  | pspw   | Agentic      | Autonomous failure recovery runtime monitor (Auto-Heal)
 * ----|--------|--------------|-----------------------------------------------
 * 81  | band   | Agentic      | Periodic multi-image reaction path optimization (Nudged Elastic Band)
 * 82  | band   | Agentic      | Periodic force-inversion local saddle-point locator (Dimer method)
 * 83  | band   | Agentic      | Periodic multi-volume scaling, EOS bulk modulus curve fitting
 * 84  | band   | Agentic      | Periodic global optimization via stochastic crystal box rattling
 * 85  | band   | Agentic      | Periodic evolutionary material/crystal structure discovery searches
 * 86  | band   | Agentic      | Periodic confidence-based ML Potential training data collector
 * 87  | band   | Agentic      | Autonomous periodic solver failure recovery monitor (Auto-Heal)
 * ============================================================================
 */
/**
 * @brief Parses the JSON runtime database string to identify and route simulation tasks.
 * 
 * This function extracts the active task configuration from a serialized JSON string 
 * and maps it directly to a unique numeric Task ID signature used by the execution dispatcher.
 * 
 * @note Substring checking follows a strict order of operations: Advanced Agentic and 
 *       Compound keywords are evaluated before baseline Fundamental signatures to prevent 
 *       parsing collisions on structural substrings (e.g., catching "ensemble_energy" 
 *       before matching a bare "energy" token).
 * 
 * @param[in] rtdbstring A serialized JSON configuration database string carrying the 
 *                       user's active layout commands and environment parameters.
 * 
 * @return int The compiled integer Task ID matching the consolidated dispatcher matrix.
 *             Returns 0 if no active task signature matches the database context.
 * 
 * @retval 1..10  PSPW Fundamental baseline snapshots & local solvers.
 * @retval 11..20 PSPW Compound tasks (Macro drivers orchestrated via RTDB).
 * @retval 21..30 BAND Fundamental periodic k-point solvers.
 * @retval 31..40 BAND Compound periodic task drivers.
 * @retval 50     Non-physics file format/serialization tasks.
 * @retval 71..77 PSPW Agentic explorers & heuristic monitors.
 * @retval 81..87 BAND Agentic explorers & heuristic monitors.
 * 
 * @see OpAction
 * @see TaskTier
 */
int parse_task(std::string rtdbstring) 
{
   auto rtdb = json::parse(rtdbstring);
   int task = 0;
   
   if (rtdb["foundtask"]) 
   {
      std::string task_str = mystring_lowercase(rtdb["current_task"]);

      // ========================================================================
      // 1. FILE GENERATION TRACK (Global Override)
      // ========================================================================
      if (mystring_contains(task_str, "file_generate") || mystring_contains(task_str, "file_gen"))
      {
         return 50;
      }

      // ========================================================================
      // 2. AGENTIC TASKS (Checked first to prevent fundamental label collisions)
      // ========================================================================
      if (mystring_contains(task_str, "pspw")) 
      {
         if (mystring_contains(task_str, "neb"))                 return 71;
         if (mystring_contains(task_str, "dimer"))               return 72;
         if (mystring_contains(task_str, "eos_sweep"))           return 73;
         if (mystring_contains(task_str, "basin_hopping"))       return 74;
         if (mystring_contains(task_str, "genetic_search"))      return 75;
         if (mystring_contains(task_str, "active_learning"))     return 76;
         if (mystring_contains(task_str, "auto_heal"))           return 77;
      }
      if (mystring_contains(task_str, "band")) 
      {
         if (mystring_contains(task_str, "neb"))                 return 81;
         if (mystring_contains(task_str, "dimer"))               return 82;
         if (mystring_contains(task_str, "eos_sweep"))           return 83;
         if (mystring_contains(task_str, "basin_hopping"))       return 84;
         if (mystring_contains(task_str, "genetic_search"))      return 85;
         if (mystring_contains(task_str, "active_learning"))     return 86;
         if (mystring_contains(task_str, "auto_heal"))           return 87;
      }

      // ========================================================================
      // 3. PSPW MODULES TRACK (Fundamental & Compound IDs: 1 to 20)
      // ========================================================================
      if (mystring_contains(task_str, "pspw")) 
      {
         // Compound Tasks (Checked before baseline signatures)
         if (mystring_contains(task_str, "fdcheck"))               return 13;
         //if (mystring_contains(task_str, "sella"))               return 13;
         if (mystring_contains(task_str, "ensemble_stress"))     return 16;
         if (mystring_contains(task_str, "ensemble_optimize"))   return 17;
         if (mystring_contains(task_str, "ensemble_phonon"))     return 18;
         //if (mystring_contains(task_str, "surface_absorption"))  return 19;
         //if (mystring_contains(task_str, "surface_ts"))          return 20;

         // Fundamental Tasks
         if (mystring_contains(task_str, "elastic"))             return 15;
         if (mystring_contains(task_str, "stress_fd"))           return 14;
         if (mystring_contains(task_str, "relax"))               return 12;
         if (mystring_contains(task_str, "gradientstress"))      return 11;
         if (mystring_contains(task_str, "stress"))              return 10;
         if (mystring_contains(task_str, "dplot"))               return 9;
         if (mystring_contains(task_str, "born-oppenheimer"))    return 8;
         if (mystring_contains(task_str, "car-parrinello"))      return 7;
         if (mystring_contains(task_str, "steepest_descent"))    return 6;
         if (mystring_contains(task_str, "freq"))                return 5;
         if (mystring_contains(task_str, "geovib"))              return 4;
         if (mystring_contains(task_str, "optimize"))            return 3;
         if (mystring_contains(task_str, "gradient"))            return 2;
         if (mystring_contains(task_str, "energy"))              return 1;
      }
 
      // ========================================================================
      // 4. BAND MODULES TRACK (Fundamental & Compound IDs: 21 to 40)
      // ========================================================================
      if (mystring_contains(task_str, "band")) 
      {
         // Compound Tasks (Checked before baseline signatures)
         //if (mystring_contains(task_str, "fdcheck"))            return 33;
         if (mystring_contains(task_str, "ensemble_stress"))      return 36;
         if (mystring_contains(task_str, "ensemble_optimize"))    return 37;
         if (mystring_contains(task_str, "ensemble_phonon"))      return 38;
         //if (mystring_contains(task_str, "surface_absorption")) return 39;
         //if (mystring_contains(task_str, "surface_ts"))         return 40;

         // Fundamental Tasks
         if (mystring_contains(task_str, "elastic"))             return 35;
         if (mystring_contains(task_str, "stress_fd"))           return 34;
         if (mystring_contains(task_str, "relax"))               return 32;
         if (mystring_contains(task_str, "gradientstress"))      return 31;
         if (mystring_contains(task_str, "stress"))              return 30;
         if (mystring_contains(task_str, "band_structure"))      return 29;
         if (mystring_contains(task_str, "born-oppenheimer"))    return 28;
         if (mystring_contains(task_str, "steepest_descent"))    return 26;
         if (mystring_contains(task_str, "freq"))                return 25;
         if (mystring_contains(task_str, "geovib"))              return 24;
         if (mystring_contains(task_str, "optimize"))            return 23;
         if (mystring_contains(task_str, "gradient"))            return 22;
         if (mystring_contains(task_str, "energy"))              return 21;
      }
   }
   
   return task;
}



/**************************************************
 *                                                *
 *            parse_initialize_wvfnc              *
 *                                                *
 **************************************************/

int parse_initialize_wvfnc(std::string rtdbstring, bool start_bool) {
  auto rtdbjson = json::parse(rtdbstring);
  // bool init_wvfnc = true;
  bool init_wvfnc = start_bool;

  if (rtdbjson["nwpw"]["initialize_wavefunction"].is_boolean())
    init_wvfnc = rtdbjson["nwpw"]["initialize_wavefunction"];

  return init_wvfnc;
}

/**************************************************
 *                                                *
 *       parse_initialize_wvfnc_set               *
 *                                                *
 **************************************************/
std::string parse_initialize_wvfnc_set(std::string rtdbstring, bool setvalue) {
  auto rtdbjson = json::parse(rtdbstring);
  if (rtdbjson["nwpw"]["initialize_wavefunction"].is_boolean())
    rtdbjson["nwpw"]["initialize_wavefunction"] = setvalue;

  return rtdbjson.dump();
}

/**************************************************
 *                                                *
 *       parse_input_wavefunction_filename        *
 *                                                *
 **************************************************/
std::string parse_input_wavefunction_filename(std::string rtdbstring) {
  auto rtdb = json::parse(rtdbstring);

  std::string filename = "eric.movecs";
  if (rtdb["dbname"].is_string()) {
    std::string dbname = rtdb["dbname"];
    filename = dbname + ".movecs";
  }
  // read from nwpw block
  if (rtdb["nwpw"]["input_wavefunction_filename"].is_string())
    filename = rtdb["nwpw"]["input_wavefunction_filename"];

  // append permdir
  std::string permdir = "";
  if (rtdb["permanent_dir"].is_string()) {
    permdir = rtdb["permanent_dir"];
    permdir += "/";
  }

  return permdir + filename;
}

/**************************************************
 *                                                *
 *           parse_gen_lowlevel_rtdbstrs          *
 *                                                *
 **************************************************/
std::vector<std::string> parse_gen_lowlevel_rtdbstrs(std::string rtdbstring) {
  auto rtdbjson = json::parse(rtdbstring);

  double ecut0 = 6000.0;
  double wcut0 = 3000.0;
  if (rtdbjson["nwpw"]["cutoff"][0].is_number_float())
    wcut0 = rtdbjson["nwpw"]["cutoff"][0];
  if (rtdbjson["nwpw"]["cutoff"][1].is_number_float())
    ecut0 = rtdbjson["nwpw"]["cutoff"][1];

  double tol0 = 1.0e-7;
  double tol1 = 1.0e-7;
  if (rtdbjson["nwpw"]["tolerances"][0].is_number_float()) tol0 = rtdbjson["nwpw"]["tolerances"][0];
  if (rtdbjson["nwpw"]["tolerances"][1].is_number_float()) tol1 = rtdbjson["nwpw"]["tolerances"][1];

  int steps;
  double dx;
  if (wcut0 < 5.0) {
    steps = 0;
    dx = 1.0;
  } else if (wcut0 <= 20.0) {
    steps = 2;
    dx = 1.0 / 2.0;
  } else if (wcut0 <= 30.0) {
    steps = 3;
    dx = 1.0 / 3.0;
  } else {
    steps = 4;
    dx = 1.0 / 4.0;
  }

  // run an extra step when task > 3
  if (parse_task(rtdbstring) > 3)
    ++steps;

  // setup steps
  std::vector<std::string> gen_rtdbs;

  double f[3] = {1000.0,100.0,1.0};
  for (int i = 1; i < steps; ++i) {
    rtdbjson["nwpw"]["cutoff"][0] = i * dx * wcut0;
    rtdbjson["nwpw"]["cutoff"][1] = i * dx * ecut0;
    rtdbjson["current_task"] = "energy";

    if (i <= 3)
    {
        rtdbjson["nwpw"]["tolerances"][0] = f[i-1] * tol0;
        rtdbjson["nwpw"]["tolerances"][1] = f[i-1] * tol1;
    }
    else
    {
        rtdbjson["nwpw"]["tolerances"][0] = tol0;
        rtdbjson["nwpw"]["tolerances"][1] = tol1;
    }

    gen_rtdbs.push_back(rtdbjson.dump());
  }

  return gen_rtdbs;
}

/**************************************************
 *                                                *
 *                 parse_write                    *
 *                                                *
 **************************************************/

void parse_write(std::string rtdbstring) {
  auto rtdbjson = json::parse(rtdbstring);
  std::string pdir = rtdbjson["permanent_dir"];
  std::string dbname0 = rtdbjson["dbname"];
  std::cout << "writing rtdbjson = " << pdir + "/" + dbname0 + ".json"
            << std::endl;
  std::ofstream ofile(pdir + "/" + dbname0 + ".json");
  ofile << std::setw(4) << rtdbjson << std::endl;
}

} // namespace pwdft
