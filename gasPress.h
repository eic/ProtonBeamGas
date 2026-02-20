// ===== gasPress.h ============================================================
// Utilities for beam-gas pressure (s in [-15,5]) + Twiss vs ss, and X,Z along ss.
// C++11 friendly (no std::clamp).
#ifndef GAS_PRESS_H
#define GAS_PRESS_H

#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <cmath>
#include <cfloat>
#include <iostream>
#include <algorithm>

#include "TRandom3.h"

namespace GasPress {

// ----------------------- Beam-gas table & constants --------------------------
static const double beam_gas[100][3] = {
  {5.0, 2.78E-10, 2.73E-10},
  {4.797979798, 3.32E-10, 3.39E-10},
  {4.595959596, 4.05E-10, 3.94E-10},
  {4.393939394, 4.81E-10, 4.79E-10},
  {4.191919192, 5.73E-10, 5.57E-10},
  {3.98989899,  6.55E-10, 6.35E-10},
  {3.787878788, 7.40E-10, 7.37E-10},
  {3.585858586, 8.32E-10, 8.13E-10},
  {3.383838384, 9.46E-10, 9.24E-10},
  {3.181818182, 1.03E-09, 1.01E-09},
  {2.97979798,  1.15E-09, 1.14E-09},
  {2.777777778, 1.26E-09, 1.28E-09},
  {2.575757576, 1.38E-09, 1.37E-09},
  {2.373737374, 1.51E-09, 1.50E-09},
  {2.171717172, 1.67E-09, 1.73E-09},
  {1.96969697,  1.79E-09, 1.87E-09},
  {1.767676768, 1.92E-09, 2.07E-09},
  {1.565656566, 2.07E-09, 2.19E-09},
  {1.363636364, 2.23E-09, 2.37E-09},
  {1.161616162, 2.43E-09, 2.56E-09},
  {0.95959596,  2.60E-09, 2.67E-09},
  {0.757575758, 2.76E-09, 2.93E-09},
  {0.555555556, 2.91E-09, 3.23E-09},
  {0.353535354, 3.08E-09, 3.35E-09},
  {0.151515152, 3.18E-09, 3.40E-09},
  {-0.050505051, 3.29E-09, 3.55E-09},
  {-0.252525253, 3.34E-09, 3.68E-09},
  {-0.454545455, 3.43E-09, 3.87E-09},
  {-0.656565657, 3.46E-09, 3.89E-09},
  {-0.858585859, 3.48E-09, 3.89E-09},
  {-1.060606061, 3.42E-09, 3.79E-09},
  {-1.262626263, 3.33E-09, 3.77E-09},
  {-1.464646465, 3.24E-09, 3.69E-09},
  {-1.666666667, 3.13E-09, 3.57E-09},
  {-1.868686869, 3.04E-09, 3.45E-09},
  {-2.070707071, 2.91E-09, 3.39E-09},
  {-2.272727273, 2.82E-09, 3.30E-09},
  {-2.474747475, 2.75E-09, 3.20E-09},
  {-2.676767677, 2.69E-09, 3.12E-09},
  {-2.878787879, 2.63E-09, 3.07E-09},
  {-3.080808081, 2.64E-09, 3.06E-09},
  {-3.282828283, 2.97E-09, 3.59E-09},
  {-3.484848485, 3.43E-09, 4.30E-09},
  {-3.686868687, 4.19E-09, 5.70E-09},
  {-3.888888889, 4.57E-09, 6.49E-09},
  {-4.090909091, 4.85E-09, 6.95E-09},
  {-4.292929293, 4.91E-09, 7.30E-09},
  {-4.494949495, 4.90E-09, 7.60E-09},
  {-4.696969697, 4.74E-09, 7.83E-09},
  {-4.898989899, 4.45E-09, 7.88E-09},
  {-5.101010101, 4.06E-09, 7.86E-09},
  {-5.303030303, 3.81E-09, 8.23E-09},
  {-5.505050505, 4.31E-09, 1.04E-08},
  {-5.707070707, 4.61E-09, 1.23E-08},
  {-5.909090909, 4.73E-09, 1.39E-08},
  {-6.111111111, 4.69E-09, 1.54E-08},
  {-6.313131313, 4.55E-09, 1.70E-08},
  {-6.515151515, 4.19E-09, 1.81E-08},
  {-6.717171717, 3.68E-09, 1.90E-08},
  {-6.919191919, 3.00E-09, 2.02E-08},
  {-7.121212121, 2.14E-09, 2.09E-08},
  {-7.323232323, 1.30E-09, 2.14E-08},
  {-7.525252525, 1.15E-09, 2.23E-08},
  {-7.727272727, 9.76E-10, 2.28E-08},
  {-7.929292929, 7.64E-10, 2.28E-08},
  {-8.131313131, 8.02E-10, 2.34E-08},
  {-8.333333333, 1.05E-09, 2.37E-08},
  {-8.535353535, 1.25E-09, 2.39E-08},
  {-8.737373737, 1.42E-09, 2.42E-08},
  {-8.939393939, 1.58E-09, 2.44E-08},
  {-9.141414141, 1.73E-09, 2.44E-08},
  {-9.343434343, 1.87E-09, 2.47E-08},
  {-9.545454545, 2.04E-09, 2.52E-08},
  {-9.747474747, 2.16E-09, 2.55E-08},
  {-9.949494949, 2.25E-09, 2.58E-08},
  {-10.15151515, 2.34E-09, 2.59E-08},
  {-10.35353535, 2.39E-09, 2.60E-08},
  {-10.55555556, 2.38E-09, 2.62E-08},
  {-10.75757576, 2.60E-09, 2.62E-08},
  {-10.95959596, 2.94E-09, 2.61E-08},
  {-11.16161616, 3.20E-09, 2.63E-08},
  {-11.36363636, 3.43E-09, 2.62E-08},
  {-11.56565657, 3.60E-09, 2.61E-08},
  {-11.76767677, 3.75E-09, 2.60E-08},
  {-11.96969697, 3.79E-09, 2.58E-08},
  {-12.17171717, 3.82E-09, 2.56E-08},
  {-12.37373737, 3.82E-09, 2.54E-08},
  {-12.57575758, 3.73E-09, 2.52E-08},
  {-12.77777778, 3.73E-09, 2.50E-08},
  {-12.97979798, 4.22E-09, 2.46E-08},
  {-13.18181818, 4.62E-09, 2.42E-08},
  {-13.38383838, 4.94E-09, 2.37E-08},
  {-13.58585859, 5.20E-09, 2.33E-08},
  {-13.78787879, 5.44E-09, 2.29E-08},
  {-13.98989899, 5.65E-09, 2.23E-08},
  {-14.19191919, 5.82E-09, 2.17E-08},
  {-14.39393939, 5.92E-09, 2.10E-08},
  {-14.5959596,  5.99E-09, 2.05E-08},
  {-14.7979798,  6.01E-09, 1.96E-08},
  {-15.0,        6.01E-09, 1.89E-08}
};

static constexpr int    BG_N  = 100;
static constexpr double S_MAX =  5.0;
static constexpr double S_MIN = -5.5;
static constexpr double STEP  = (S_MAX - S_MIN) / (BG_N - 1);

// RNG (avoid global duplication elsewhere)
inline double Rand01() {
  static TRandom3 r(0);
  return r.Rndm();
}

// helpers
inline int SToIndex(double s) {
  double u = (S_MAX - s) / STEP;              // descending grid
  int idx = static_cast<int>(std::floor(u));
  if (idx < 0)           idx = 0;
  if (idx > BG_N - 2)    idx = BG_N - 2;
  return idx;
}

inline double GasPressureCol(double s, int col) {
  if (s >= S_MAX) return beam_gas[0][col];
  if (s <= S_MIN) return beam_gas[BG_N-1][col];
  int i = SToIndex(s);
  double s_i = beam_gas[i][0];
  double t   = (s_i - s) / STEP;              // in [0,1]
  return (1.0 - t) * beam_gas[i][col] + t * beam_gas[i+1][col];
}

inline double GasPressure1(double s){ return GasPressureCol(s, 1); }
inline double GasPressure6(double s){ return GasPressureCol(s, 2); }

// column maxima (for rejection sampling)
inline double ColMax(int col) {
  double m = 0.0;
  for (int i=0;i<BG_N;++i) m = std::max(m, beam_gas[i][col]);
  return m * 1.0001;
}
static const double COL1_MAX = ColMax(1);

// random s ~ proportional to column-1 pressure on [-15,5]
inline double RandomS1() {
  for(;;){
    const double s = S_MAX - (S_MAX - S_MIN) * Rand01(); // uniform on [-15,5] (descending)
    if (Rand01() * COL1_MAX < GasPressure1(s)) return s;
  }
}

// ======================= Twiss evaluation vs ss ===============================
namespace TwissSS {

struct Node {
  std::string name, keyword;
  double L=0, X=0, Z=0, theta=0, K0L=0, K1L=0, beta11=0, beta22=0, alfa11=0, alfa22=0;
};
enum SegType { DRIFT, QUAD, SBEND };
struct Segment {
  SegType type;
  int i_ent=-1, i_exit=-1, i_ctr=-1;
  double ss_start=0, ss_end=0, len=0;
  double Kx=0, Ky=0;
};

static std::vector<Node> nodes;
static std::vector<Segment> segments;
static bool initialized=false;
static std::string twiss_path = "twiss-130-10.check.shifted.txt";

inline double GapLen(int i, int j){
  const double dx = nodes[j].X - nodes[i].X;
  const double dz = nodes[j].Z - nodes[i].Z;
  return std::sqrt(dx*dx + dz*dz);
}

inline bool ParseFileOnce(){
  if(initialized) return true;
  std::ifstream fin(twiss_path.c_str());
  if(!fin){ std::cerr << "[TwissSS] cannot open: " << twiss_path << "\n"; return false; }
  std::string line;
  if(!std::getline(fin, line)){ std::cerr << "[TwissSS] empty file\n"; return false; }
  while (std::getline(fin, line)) {
    if(line.find_first_not_of(" \t\r\n")==std::string::npos) continue;
    std::istringstream iss(line);
    Node n; std::string Sdummy;
    iss >> n.name >> n.keyword >> Sdummy
        >> n.L >> n.X >> n.Z >> n.theta >> n.K0L >> n.K1L
        >> n.beta11 >> n.beta22 >> n.alfa11 >> n.alfa22;
    nodes.push_back(n);
  }
  fin.close();
  if(nodes.size()<3){ std::cerr << "[TwissSS] not enough rows\n"; return false; }

  const int N = (int)nodes.size();
  struct Elem { int i_ctr, i_ent, i_exit; SegType type; };
  std::vector<Elem> elems;
  for(int i=0;i<N;i++){
    const auto &kw = nodes[i].keyword;
    if(kw=="Quadrupole" || kw=="Sbend"){
      if(i-1>=0 && i+1<N){
        elems.push_back({i, i-1, i+1, kw=="Quadrupole"?QUAD:SBEND});
      }
    }
  }

  std::vector<Segment> seg_all;
  for(size_t k=0;k<elems.size();++k){
    const auto &e = elems[k];
    Segment s; s.type=e.type; s.i_ent=e.i_ent; s.i_exit=e.i_exit; s.i_ctr=e.i_ctr;
    s.len = std::max(nodes[e.i_ctr].L, 0.0);
    if(s.type==QUAD){
      const double L = (s.len>0? s.len : 1e-12);
      s.Kx = nodes[e.i_ctr].K1L / L;
      s.Ky = -s.Kx;
    }
    seg_all.push_back(s);
    if(k+1<elems.size()){
      Segment d; d.type=DRIFT; d.i_ent=e.i_exit; d.i_exit=elems[k+1].i_ent; d.i_ctr=-1;
      d.len = GapLen(d.i_ent, d.i_exit);
      seg_all.push_back(d);
    }
  }

  // choose chain whose exit is closest (by index) to last row
  int best_seg = -1; double best_idx_d = DBL_MAX;
  for(size_t si=0; si<seg_all.size(); ++si){
    double d = std::abs((double)seg_all[si].i_exit - (N-1));
    if(d < best_idx_d){ best_idx_d = d; best_seg = (int)si; }
  }
  if(best_seg<0){ std::cerr << "[TwissSS] anchor failed\n"; return false; }

  segments.clear();
  {
    int iexit = seg_all[best_seg].i_exit;
    double d0 = GapLen(iexit, N-1);
    if(d0>1e-12){
      Segment d; d.type=DRIFT; d.i_ent=iexit; d.i_exit=N-1; d.i_ctr=-1; d.len=d0;
      segments.push_back(d);
    }
  }
  for(int si=best_seg; si>=0; --si) segments.push_back(seg_all[si]);

  if(!segments.empty()){
    segments[0].ss_end   = 0.0;
    segments[0].ss_start = -segments[0].len;
    double ss_here = segments[0].ss_start;
    for(size_t i=1; i<segments.size(); ++i){
      segments[i].ss_end   = ss_here;
      segments[i].ss_start = ss_here - segments[i].len;
      ss_here = segments[i].ss_start;
    }
  }

  initialized = true;
  return true;
}

// C++11 clamp
inline double Clamp01(double x){ return x<0.0?0.0:(x>1.0?1.0:x); }

// Twiss drifts/quads
inline void DriftPropagate(double beta0, double alpha0, double s,
                           double &beta, double &alpha, double &gamma){
  const double gamma0 = (1.0 + alpha0*alpha0)/beta0;
  beta  = beta0 - 2.0*alpha0*s + gamma0*s*s;
  alpha = alpha0 - gamma0*s;
  gamma = gamma0;
}

inline void QuadPropagate(double beta0, double alpha0, double K,
                          double s, double &beta, double &alpha, double &gamma){
  const double gamma0 = (1.0 + alpha0*alpha0)/beta0;
  if(K>0){
    const double rk = std::sqrt(K);
    const double C  = std::cos(rk*s);
    const double S  = std::sin(rk*s)/rk;
    const double Cd = -rk*std::sin(rk*s);
    const double Sd = std::cos(rk*s);
    beta  = C*C*beta0 - 2.0*C*S*alpha0 + S*S*gamma0;
    alpha = -C*Cd*beta0 + (S*Cd + Sd*C)*alpha0 - S*Sd*gamma0;
  }else if(K<0){
    const double rk = std::sqrt(-K);
    const double C  = std::cosh(rk*s);
    const double S  = std::sinh(rk*s)/rk;
    const double Cd = rk*std::sinh(rk*s);
    const double Sd = std::cosh(rk*s);
    beta  = C*C*beta0 - 2.0*C*S*alpha0 + S*S*gamma0;
    alpha = -C*Cd*beta0 + (S*Cd + Sd*C)*alpha0 - S*Sd*gamma0;
  }else{
    DriftPropagate(beta0, alpha0, s, beta, alpha, gamma);
    return;
  }
  gamma = (1.0 + alpha*alpha)/beta;
}

// Evaluate Twiss and geometry at ss.
// Returns: bx/by/ax/ay/gx/gy and X,Z
inline bool Eval(double ss,
                 double &bx, double &by, double &ax, double &ay,
                 double &gx, double &gy, double &X, double &Z)
{
  if(!initialized && !ParseFileOnce()) return false;

  // downstream drift (user-provided rule)
  if(ss >= 0.0){
    const Node &N0 = nodes.back();
    DriftPropagate(N0.beta11, N0.alfa11, ss, bx, ax, gx);
    DriftPropagate(N0.beta22, N0.alfa22, ss, by, ay, gy);
    X = std::sin(0.025)*ss;
    Z = -std::cos(0.025)*ss;
    return true;
  }

  int seg_idx = -1;
  for(size_t i=0;i<segments.size();++i){
    if(ss >= segments[i].ss_start - 1e-12 && ss <= segments[i].ss_end + 1e-12){
      seg_idx = (int)i; break;
    }
  }

  if(seg_idx<0){
    // beyond built upstream: drift back from the farthest entrance
    const Segment &lastUp = segments.back();
    const Node &A = nodes[lastUp.i_ent];
    const double s_from_A = ss - lastUp.ss_start; // <= 0
    DriftPropagate(A.beta11, A.alfa11, s_from_A, bx, ax, gx);
    DriftPropagate(A.beta22, A.alfa22, s_from_A, by, ay, gy);
    // geometry: extend linearly from A towards upstream with same direction as to its exit
    const Node &B = nodes[lastUp.i_exit];
    const double dx = B.X - A.X, dz = B.Z - A.Z;
    const double ell = std::max(1e-12, GapLen(lastUp.i_ent, lastUp.i_exit));
    const double t = s_from_A / ell; // negative upstream
    X = A.X + t * dx;
    Z = A.Z + t * dz;
    return true;
  }

  const Segment &seg = segments[seg_idx];
  const double denom = (seg.ss_end - seg.ss_start);
  const double t_raw = (denom>0.0) ? ((ss - seg.ss_start)/denom) : 0.0;
  const double t = Clamp01(t_raw);

  if(seg.type == DRIFT){
    const Node &A = nodes[seg.i_ent];
    const Node &B = nodes[seg.i_exit];
    const double s_local = t * seg.len;
    DriftPropagate(A.beta11, A.alfa11, s_local, bx, ax, gx);
    DriftPropagate(A.beta22, A.alfa22, s_local, by, ay, gy);
    // linear geometry between A and B
    X = A.X + t*(B.X - A.X);
    Z = A.Z + t*(B.Z - A.Z);
    return true;
  }

  if(seg.type == SBEND){
    const Node &A = nodes[seg.i_ent], &B = nodes[seg.i_exit];
    const double bx_i = A.beta11 + t*(B.beta11 - A.beta11);
    const double by_i = A.beta22 + t*(B.beta22 - A.beta22);
    const double ax_i = A.alfa11 + t*(B.alfa11 - A.alfa11);
    const double ay_i = A.alfa22 + t*(B.alfa22 - A.alfa22);
    bx=bx_i; by=by_i; ax=ax_i; ay=ay_i;
    gx = (1.0 + ax*ax)/bx; gy = (1.0 + ay*ay)/by;
    X = A.X + t*(B.X - A.X);
    Z = A.Z + t*(B.Z - A.Z);
    return true;
  }

  if(seg.type == QUAD){
    const Node &A = nodes[seg.i_ent];
    const double L = seg.len;
    const double s_local = t * L;
    QuadPropagate(A.beta11, A.alfa11, seg.Kx, s_local, bx, ax, gx);
    QuadPropagate(A.beta22, A.alfa22, seg.Ky, s_local, by, ay, gy);
    // geometrically
    const Node &B = nodes[seg.i_exit];
    X = A.X + t*(B.X - A.X);
    Z = A.Z + t*(B.Z - A.Z);
    return true;
  }

  return false;
}

} // namespace TwissSS

// Public API --------------------------------------------------------------
// set Twiss file path
inline void SetTwissPath(const char* path){
  TwissSS::twiss_path = path;
  TwissSS::initialized = false;
  TwissSS::nodes.clear();
  TwissSS::segments.clear();
}

// Twiss only
static inline bool GetTwissAtSS(double ss,
                         double &betaX, double &betaY,
                         double &alphaX, double &alphaY,
                         double &gammaX, double &gammaY){
  double X,Z;
  return TwissSS::Eval(ss, betaX, betaY, alphaX, alphaY, gammaX, gammaY, X, Z);
}

// Twiss + geometry (X,Z)
static inline bool GetTwissAndXZAtSS(double ss,
                              double &betaX, double &betaY,
                              double &alphaX, double &alphaY,
                              double &gammaX, double &gammaY,
                              double &X, double &Z){
  return TwissSS::Eval(ss, betaX, betaY, alphaX, alphaY, gammaX, gammaY, X, Z);
}

} // namespace GasPress

#endif // GAS_PRESS_H

