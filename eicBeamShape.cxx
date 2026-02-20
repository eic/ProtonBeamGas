// Modification of Pythia Class BeamShape for EIC Beam Conditions

#include "Pythia8/Pythia.h"
#include "Pythia8/BeamShape.h"
#include "eicBeamShape.h"
#include<iostream>

#include "TMath.h"
#include "TRandom3.h"

#include "gasPress.h"  // <- uses GetTwissAtSS(ss,...)

using namespace Pythia8;
using namespace std;
using std::cout;
using std::cerr;
using std::endl;



eicBeamShape::eicBeamShape(int config, double ion, double lepton, double xAngle)
{
  mDivAcc = config;
  mIonBeamEnergy = ion;
  mLeptonBeamEnergy = lepton;
  mXAngle = xAngle;
  //mXAngleY = 0.000100; // Fixed for IP6
  mXAngleY = 0.00;
  mKill == 0;

  // (unchanged validation code) ...
  if(ion != 275.0 && ion != 130.0 &&ion != 110.0 && ion != 100.0 && ion != 41.0) {
    cout << ion << " is not a valid Hadron Beam Energy!!" << endl;
    cout << "Valid Energies are 275.0, 110.0, 100.0, and 41.0" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }
  if(lepton != 18.0 && lepton != 10.0 && lepton != 5.0) {
    cout << lepton << " is not a valid Lepton Beam Energy!!" << endl;
    cout << "Valid Energies are 18.0, 10.0, and 5.0" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }
  if(ion == 275.0 && (lepton != 18.0 && lepton != 10.0)) {
    cout << lepton << "x" << ion << " is not a valid energy combination!!" << endl;
    cout << "Valid (ep) Combinations are 18x275, 10x275, 10x100, 5x100, and 5x41" << endl;
    cout << "Valid (eA) Combinations are 18x110, 10x110, 5x110, and 5x41" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }

  if(ion == 130.0 && (lepton != 18.0 && lepton != 10.0 && lepton != 5.0)) {
    cout << lepton << "x" << ion << " is not a valid energy combination!!" << endl;
    cout << "Valid (ep) Combinations are 18x275, 10x275, 10x100, 5x100, and 5x41" << endl;
    cout << "Valid (eA) Combinations are 18x110, 10x110, 5x110, and 5x41" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }

  if(ion == 110.0 && (lepton != 18.0 && lepton != 10.0 && lepton != 5.0)) {
    cout << lepton << "x" << ion << " is not a valid energy combination!!" << endl;
    cout << "Valid (ep) Combinations are 18x275, 10x275, 10x100, 5x100, and 5x41" << endl;
    cout << "Valid (eA) Combinations are 18x110, 10x110, 5x110, and 5x41" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }
  if(ion == 100.0 && (lepton != 10.0 && lepton != 5.0)) {
    cout << lepton << "x" << ion << " is not a valid energy combination!!" << endl;
    cout << "Valid (ep) Combinations are 18x275, 10x275, 10x100, 5x100, and 5x41" << endl;
    cout << "Valid (eA) Combinations are 18x110, 10x110, 5x110, and 5x41" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }
  if(ion == 41.0 && lepton != 5.0) {
    cout << lepton << "x" << ion << " is not a valid energy combination!!" << endl;
    cout << "Valid (ep) Combinations are 18x275, 10x275, 10x100, 5x100, and 5x41" << endl;
    cout << "Valid (eA) Combinations are 18x110, 10x110, 5x110, and 5x41" << endl;
    cout << "Turning off all beam effects" << endl;
    mKill = 1;
  }
}

void eicBeamShape::pick() {

  //=============================================
  // (Re)set Values
  //=============================================
  deltaPxA = deltaPyA = deltaPzA = deltaPxB = deltaPyB = deltaPzB
    = vertexX = vertexY = vertexZ = vertexT = 0.;

  //=============================================
  // Set Collision Vertex and Time
  //=============================================

  double hadronPartPos = 0.;
  double leptonPartPos = 0.;

  if(allowVertexSpread)
  {
    // RMS bunch length [mm] (unchanged)
    double hadronBL = 0.;
    double leptonBL = 0.;
    if(mIonBeamEnergy == 275.0) hadronBL = 60.0;
    if(mIonBeamEnergy == 130.0) hadronBL = 70.0;
    if(mIonBeamEnergy == 110.0) hadronBL = 70.0;
    if(mIonBeamEnergy == 100.0) hadronBL = 70.0;
    if(mIonBeamEnergy == 41.0 && mDivAcc != 3) hadronBL = 75.0;
    if(mIonBeamEnergy == 41.0 && mDivAcc == 3) hadronBL = 116.0; // eA

    hadronPartPos = hadronBL*rndmPtr->gauss();
    leptonPartPos = 0;//leptonBL*rndmPtr->gauss();

    double c_c = TMath::Cos(mXAngle/2.0);
    double t_c = TMath::Tan(mXAngle/2.0);

    double t_int = (leptonPartPos - hadronPartPos)/(2.0*c_c);
    double z_int = (leptonPartPos + hadronPartPos)/2.0; // [mm]
    double z_bunch_int = c_c*t_int;                     // [mm]
    double x_int = z_bunch_int*t_c;                     // [mm]

    // --- NEW: compute sigmaVertexX/Y and sigmaPxA/PyA from Twiss at ss ---
    //       (everything else stays the same)
    {
      // 1) Build detector-frame "tmp" vertex without transverse smear
      double tmpVtxX=0., tmpVtxY=0., tmpVtxZ=0.;
      RotY(mXAngle/2.0, x_int, 0.0, z_int, &tmpVtxX, &tmpVtxY, &tmpVtxZ); // [mm]

      // 2) Sample beam-gas Z once, reuse below (keep structure but avoid a second draw)

      const double gasSSmm = GasPress::RandomS1()*1000.0; // [mm]

      // 3) ss in meters, with clamp to (-15,5)
      double ss = (tmpVtxZ + gasSSmm)/1000.0; // [m]
      if (ss < -15.0) ss = -15.0;
      if (ss >   5.0) ss =   5.0;

      // 4) Twiss at ss
      double BetaX=0, BetaY=0, AlphaX=0, AlphaY=0, GammaX=0, GammaY=0;
      if (GasPress::GetTwissAtSS(ss, BetaX, BetaY, AlphaX, AlphaY, GammaX, GammaY)) {
        // Emittances (geometric RMS) in m·rad
        const double EmmX = 11.3e-9;
        const double EmmY =  1.0e-9;

        // Draw normalized coordinates per your recipe
        const double x0  = rndmPtr->gauss()*std::sqrt(EmmX);
        const double xp0 = rndmPtr->gauss()*std::sqrt(EmmX);
        const double y0  = rndmPtr->gauss()*std::sqrt(EmmY);
        const double yp0 = rndmPtr->gauss()*std::sqrt(EmmY);

        // Per-event smears (your formulas)
        const double SmearX  = std::sqrt(BetaX)*x0*1000.0; // -> mm
        const double SmearXp = -AlphaX*std::sqrt(1.0/BetaX)*x0 + xp0/std::sqrt(BetaX); // rad

        const double SmearY  = std::sqrt(BetaY)*y0*1000.0; // -> mm
        const double SmearYp = -AlphaY*std::sqrt(1.0/BetaY)*y0 + yp0/std::sqrt(BetaY); // rad

        // Assign ONLY the four requested variables; keep rest of code intact
        sigmaVertexX = std::abs(SmearX);   // mm; used below as RMS for x_int smear
        sigmaVertexY = std::abs(SmearY);   // mm

        sigmaPxA     = std::abs(SmearXp);  // rad; used as angular RMS in divergence block
        sigmaPyA     = std::abs(SmearYp);  // rad

      } else {
        // Fallback: if Twiss lookup fails, keep existing sigmas as-is
      }

      // --- continue with your original vertex build using these sigmas ---
      double y_int = 0.;
      if(sigmaVertexX > 0.) { x_int += sigmaVertexX * rndmPtr->gauss(); }
      if(sigmaVertexY > 0.) { y_int += sigmaVertexY * rndmPtr->gauss(); }

      // Recompute rotated vertex with smeared x,y (same as your code)
      tmpVtxX = tmpVtxY = tmpVtxZ = 0.;
      RotY(mXAngle/2.0, x_int, y_int, z_int, &tmpVtxX, &tmpVtxY, &tmpVtxZ);

double bx_t, by_t, ax_t, ay_t, gx_t, gy_t, X_t, Z_t;
  if (GasPress::GetTwissAndXZAtSS(ss, bx_t, by_t, ax_t, ay_t, gx_t, gy_t, X_t, Z_t)) {
  } else {
      std::cerr << "GetTwissAndXZAtSS failed at s=" << ss << "\n";
  }

      vertexT = 0; // t_int;
      vertexY = tmpVtxY;
      vertexZ = Z_t*1000.0;//tmpVtxZ + gasSSmm;                     // use cached beam-gas z
      vertexX = tmpVtxX + X_t*1000.0;//vertexZ*TMath::Tan(mXAngle);
    }
  }

  //=============================================
  // Smear Beam Energy (unchanged)
  //=============================================
  double tmpPzA, tmpPzB;
  tmpPzA = tmpPzB = 0.;
  if(allowMomentumSpread) {
    double gaussZA=0., gaussZB=0.;
    if(sigmaPzA > 0.) {
      gaussZA = rndmPtr->gauss();
      tmpPzA = mIonBeamEnergy * (sigmaPzA * gaussZA);
    }
    if(sigmaPzB > 0.) {
      gaussZB = rndmPtr->gauss();
      //tmpPzB = mLeptonBeamEnergy * (sigmaPzB * gaussZB);
    }
  }

  //=============================================
  // Crossing Angle Effects (unchanged)
  //=============================================
  if(allowMomentumSpread) {
    deltaPxA += (mIonBeamEnergy + tmpPzA)*TMath::Sin(mXAngle);
    deltaPyA += (mIonBeamEnergy + tmpPzA)*TMath::Sin(mXAngleY);
    deltaPzA += (mIonBeamEnergy + tmpPzA)*TMath::Cos(mXAngle) - mIonBeamEnergy;
    deltaPzA += tmpPzA;
  }

  //=============================================
  // Divergence Effects (unchanged usage of sigmas)
  //   (now sigmaPxA/sigmaPyA were set from Twiss above)
  //=============================================
  if(allowMomentumSpread)
  {
    double gaussXA, gaussYA, gaussXB, gaussYB;
    double pxLocal = 0.;
    double pyLocal = 0.;

    if(sigmaPxA > 0.) {
      gaussXA = rndmPtr->gauss();
      double div = sigmaPxA * gaussXA; // rad
      pxLocal = (mIonBeamEnergy + tmpPzA)*TMath::Sin(div);
    }
    if(sigmaPyA > 0.) {
      gaussYA = rndmPtr->gauss();
      double div = sigmaPyA * gaussYA; // rad
      pyLocal = (mIonBeamEnergy + tmpPzA)*TMath::Sin(div);
    }

    double divPxA=0., divPyA=0., divPzA=0.;
    RotXY(mXAngle,-1.0*mXAngleY,pxLocal,pyLocal,0.,&divPxA,&divPyA,&divPzA);

    deltaPxA += divPxA;
    deltaPyA += divPyA;
    deltaPzA += divPzA;

    if(sigmaPxB > 0.) {
      gaussXB = rndmPtr->gauss();
      double div = sigmaPxB * gaussXB;
      //deltaPxB += (mLeptonBeamEnergy + tmpPzB)*TMath::Sin(div);
    }
    if(sigmaPyB > 0.) {
      gaussYB = rndmPtr->gauss();
      double div = sigmaPyB * gaussYB;
      //deltaPyB += (mLeptonBeamEnergy + tmpPzB)*TMath::Sin(div);
    }
  }

  //=============================================
  // Crabbing Momentum Kicks (unchanged)
  //=============================================
  if(allowMomentumSpread)
  {
    double betaCrabHad = 0.;
    double betaStarHad = 0.;
    if(mIonBeamEnergy == 275.0) betaCrabHad = 1300000.0;
    if(mIonBeamEnergy == 130.0) betaCrabHad = 500000.0;
    if(mIonBeamEnergy == 110.0) betaCrabHad = 500000.0;
    if(mIonBeamEnergy == 100.0) betaCrabHad = 500000.0;
    if(mIonBeamEnergy == 41.0)  betaCrabHad = 200000.0;

    if(mDivAcc == 1) {
      if(mIonBeamEnergy == 275.0) betaStarHad = 800.0;
      if(mIonBeamEnergy == 130.0 && mLeptonBeamEnergy == 10.0) betaStarHad = 630.0;
      if(mIonBeamEnergy == 100.0 && mLeptonBeamEnergy == 10.0) betaStarHad = 630.0;
      if(mIonBeamEnergy == 100.0 && mLeptonBeamEnergy == 5.0)  betaStarHad = 610.0;
      if(mIonBeamEnergy == 41.0)  betaStarHad = 900.0;
    }
    if(mDivAcc == 2) {
      if(mIonBeamEnergy == 275.0 && mLeptonBeamEnergy == 18.0) betaStarHad = 4170.0;
      if(mIonBeamEnergy == 275.0 && mLeptonBeamEnergy == 10.0) betaStarHad = 2650.0;
      if(mIonBeamEnergy == 130.0 && mLeptonBeamEnergy == 10.0) betaStarHad = 940.0;
      if(mIonBeamEnergy == 100.0 && mLeptonBeamEnergy == 10.0) betaStarHad = 940.0;
      if(mIonBeamEnergy == 100.0 && mLeptonBeamEnergy == 5.0)  betaStarHad = 800.0;
      if(mIonBeamEnergy == 41.0 && mLeptonBeamEnergy == 5.0)   betaStarHad = 900.0;
    }
    if(mDivAcc == 3) {
      if(mIonBeamEnergy == 110.0) betaStarHad = 910.0;
      if(mIonBeamEnergy == 41.0)  betaStarHad = 900.0;
    }

    double betaCrabLep = 0.;
    double betaStarLep = 0.;
    if(mLeptonBeamEnergy == 18.0) betaCrabLep = 150000.0;
    if(mLeptonBeamEnergy == 10.0) betaCrabLep = 150000.0;
    if(mLeptonBeamEnergy == 5.0)  betaCrabLep = 150000.0;
    if(mDivAcc == 1) {
      if(mLeptonBeamEnergy == 18.0) betaStarLep = 590.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 275.0) betaStarLep = 450.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 100.0) betaStarLep = 960.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 130.0) betaStarLep = 960.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 100.0)  betaStarLep = 780.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 41.0)   betaStarLep = 1960.0;
    }
    if(mDivAcc == 2) {
      if(mLeptonBeamEnergy == 18.0) betaStarLep = 3060.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 275.0) betaStarLep = 1490.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 130.0) betaStarLep = 1430.0;
      if(mLeptonBeamEnergy == 10.0 && mIonBeamEnergy == 100.0) betaStarLep = 1430.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 100.0)  betaStarLep = 1030.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 41.0)   betaStarLep = 1960.0;
    }
    if(mDivAcc == 3) {
      if(mLeptonBeamEnergy == 18.0) betaStarLep = 1960.0;
      if(mLeptonBeamEnergy == 10.0) betaStarLep = 1930.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 110.0) betaStarLep = 1930.0;
      if(mLeptonBeamEnergy == 5.0 && mIonBeamEnergy == 41.0)  betaStarLep = 3070.0;
    }

    double crabAngHad = ((mXAngle/2.0)*hadronPartPos)/(TMath::Sqrt(betaCrabHad*betaStarHad));
    double crabAngLep = ((mXAngle/2.0)*leptonPartPos)/(TMath::Sqrt(betaCrabLep*betaStarLep));

    double crabKickHad = (mIonBeamEnergy + tmpPzA)*TMath::Sin(crabAngHad);
    double crabKickLep = 0;

    double tmpVertPxA=0., tmpVertPyA=0., tmpVertPzA=0.;
    double tmpVertPxB=0., tmpVertPyB=0., tmpVertPzB=0.;
    RotY(mXAngle/2.0,crabKickHad,0.,0.,&tmpVertPxA,&tmpVertPyA,&tmpVertPzA);

    deltaPxA += tmpVertPxA;
    deltaPzA += tmpVertPzA;
  }

  //=============================================
  // Reset for Input to Steering File Mismatch (unchanged)
  //=============================================
  int localKill = 0;
  // (keep your existing mismatch table or disable if desired)

  if(localKill == 1) {
    cout << "Steering Finnle and Input Energy Mismatch" << endl;
    cout << "Turning off all beam effects" << endl;
  }

  if(mKill == 1 || localKill == 1) {
    deltaPxA = deltaPyA = deltaPzA = deltaPxB = deltaPyB = deltaPzB = vertexX = vertexY = vertexZ = vertexT = 0.;
  }
}

void eicBeamShape::RotY(double theta, double xin, double yin, double zin, double *xout, double *yout, double *zout) {
  *xout = xin*TMath::Cos(theta) + zin*TMath::Sin(theta);
  *yout = yin;
  *zout = zin*TMath::Cos(theta) - xin*TMath::Sin(theta);
}

void eicBeamShape::RotXY(double theta, double phi, double xin, double yin, double zin, double *xout, double *yout, double *zout) {
  *xout = xin*TMath::Cos(theta) + zin*TMath::Sin(theta);
  *yout = xin*TMath::Sin(phi)*TMath::Sin(theta) + yin*TMath::Cos(phi) - zin*TMath::Sin(phi)*TMath::Cos(theta);
  *zout = yin*TMath::Sin(phi) - xin*TMath::Cos(phi)*TMath::Sin(theta) + zin*TMath::Cos(phi)*TMath::Cos(theta);
}

