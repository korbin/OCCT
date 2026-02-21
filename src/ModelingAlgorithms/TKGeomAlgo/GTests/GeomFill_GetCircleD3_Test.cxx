// Copyright (c) 2025 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <GeomFill.hxx>
#include <Convert_ParameterisationType.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <NCollection_Array1.hxx>
#include <Precision.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{

// Setup a circle section scenario: two normals ns1 and ns2 at some angle,
// a plane normal nplan, two surface points, center, and their derivatives.
// We parameterize a simple case where a circle section sweeps along a straight guide.
struct CircleSectionSetup
{
  // "Parameter" t in [0, 1]; we set up functions of t and evaluate at a given t.
  double t;

  // Plane normal and derivatives (guide direction = Z axis, moving at constant speed)
  gp_Vec nplan, dnplan, d2nplan, d3nplan;

  // Surface normals and derivatives
  gp_Vec ns1, ns2;
  gp_Vec dn1w, dn2w;
  gp_Vec d2n1w, d2n2w;
  gp_Vec d3n1w, d3n2w;

  // Surface points and tangent derivatives
  gp_Pnt pts1, pts2;
  gp_Vec tang1, tang2;
  gp_Vec Dtang1, Dtang2;
  gp_Vec D2tang1, D2tang2;

  // Radius and center
  double Rayon, DRayon, D2Rayon, D3Rayon;
  gp_Pnt Center;
  gp_Vec DCenter, D2Center, D3Center;

  void Init(double param)
  {
    t = param;

    // Simple setup: guide along Z, plane normal = (0, 0, 1) (constant)
    nplan.SetCoord(0, 0, 1);
    dnplan.SetCoord(0, 0, 0);
    d2nplan.SetCoord(0, 0, 0);
    d3nplan.SetCoord(0, 0, 0);

    // Surface normals at an angle that varies with t
    // ns1 = (cos(theta), sin(theta), 0), ns2 = (cos(theta+phi), sin(theta+phi), 0)
    // theta = pi/6 * t, phi = pi/2
    double theta  = M_PI / 6.0 * t;
    double dtheta = M_PI / 6.0;
    double phi    = M_PI / 2.0;

    ns1.SetCoord(std::cos(theta), std::sin(theta), 0);
    dn1w.SetCoord(-std::sin(theta) * dtheta, std::cos(theta) * dtheta, 0);
    d2n1w.SetCoord(-std::cos(theta) * dtheta * dtheta, -std::sin(theta) * dtheta * dtheta, 0);
    d3n1w.SetCoord(
      std::sin(theta) * dtheta * dtheta * dtheta, -std::cos(theta) * dtheta * dtheta * dtheta, 0);

    double a2 = theta + phi;
    ns2.SetCoord(std::cos(a2), std::sin(a2), 0);
    dn2w.SetCoord(-std::sin(a2) * dtheta, std::cos(a2) * dtheta, 0);
    d2n2w.SetCoord(-std::cos(a2) * dtheta * dtheta, -std::sin(a2) * dtheta * dtheta, 0);
    d3n2w.SetCoord(
      std::sin(a2) * dtheta * dtheta * dtheta, -std::cos(a2) * dtheta * dtheta * dtheta, 0);

    // Surface points moving linearly
    double R = 10.0;
    pts1 = gp_Pnt(R * std::cos(theta), R * std::sin(theta), t * 100);
    pts2 = gp_Pnt(R * std::cos(a2), R * std::sin(a2), t * 100);

    tang1.SetCoord(-R * std::sin(theta) * dtheta, R * std::cos(theta) * dtheta, 100);
    tang2.SetCoord(-R * std::sin(a2) * dtheta, R * std::cos(a2) * dtheta, 100);

    Dtang1.SetCoord(
      -R * std::cos(theta) * dtheta * dtheta, -R * std::sin(theta) * dtheta * dtheta, 0);
    Dtang2.SetCoord(
      -R * std::cos(a2) * dtheta * dtheta, -R * std::sin(a2) * dtheta * dtheta, 0);

    D2tang1.SetCoord(
      R * std::sin(theta) * dtheta * dtheta * dtheta,
      -R * std::cos(theta) * dtheta * dtheta * dtheta,
      0);
    D2tang2.SetCoord(
      R * std::sin(a2) * dtheta * dtheta * dtheta,
      -R * std::cos(a2) * dtheta * dtheta * dtheta,
      0);

    // Constant radius
    Rayon   = R;
    DRayon  = 0.0;
    D2Rayon = 0.0;
    D3Rayon = 0.0;

    // Center at origin (in XY plane)
    Center.SetCoord(0, 0, t * 100);
    DCenter.SetCoord(0, 0, 100);
    D2Center.SetCoord(0, 0, 0);
    D3Center.SetCoord(0, 0, 0);
  }
};

} // namespace

// Test that GetCircle D3 returns true for the default parametrisation
TEST(GeomFill_GetCircleD3, DefaultParametrisationReturnsTrue)
{
  CircleSectionSetup setup;
  setup.Init(0.5);

  int NbPoles, NbKnots, Degree;
  Convert_ParameterisationType TConv = Convert_TgtThetaOver2;
  GeomFill::GetShape(M_PI / 2.0, NbPoles, NbKnots, Degree, TConv);

  NCollection_Array1<gp_Pnt>  Poles(1, NbPoles), DPoles_p(1, NbPoles);
  NCollection_Array1<gp_Vec>  DPoles(1, NbPoles), D2Poles(1, NbPoles), D3Poles(1, NbPoles);
  NCollection_Array1<double>  Weights(1, NbPoles), DWeights(1, NbPoles);
  NCollection_Array1<double>  D2Weights(1, NbPoles), D3Weights(1, NbPoles);

  bool ok = GeomFill::GetCircle(
    TConv, setup.ns1, setup.ns2, setup.dn1w, setup.dn2w, setup.d2n1w, setup.d2n2w, setup.d3n1w,
    setup.d3n2w, setup.nplan, setup.dnplan, setup.d2nplan, setup.d3nplan, setup.pts1, setup.pts2,
    setup.tang1, setup.tang2, setup.Dtang1, setup.Dtang2, setup.D2tang1, setup.D2tang2, setup.Rayon,
    setup.DRayon, setup.D2Rayon, setup.D3Rayon, setup.Center, setup.DCenter, setup.D2Center,
    setup.D3Center, Poles, DPoles, D2Poles, D3Poles, Weights, DWeights, D2Weights, D3Weights);

  EXPECT_TRUE(ok);
}

// Test that GetCircle D3 derivatives are consistent with finite differences of D2
TEST(GeomFill_GetCircleD3, ConsistentWithFiniteDifferencesOfD2)
{
  const double h = 1e-5;

  for (Convert_ParameterisationType TConv :
       {Convert_TgtThetaOver2, Convert_QuasiAngular, Convert_Polynomial})
  {
    CircleSectionSetup setup0, setupP, setupM;
    setup0.Init(0.5);
    setupP.Init(0.5 + h);
    setupM.Init(0.5 - h);

    int NbPoles, NbKnots, Degree;
    Convert_ParameterisationType tc = TConv;
    GeomFill::GetShape(M_PI / 2.0, NbPoles, NbKnots, Degree, tc);

    // Evaluate D3 at t=0.5
    NCollection_Array1<gp_Pnt> Poles(1, NbPoles);
    NCollection_Array1<gp_Vec> DPoles(1, NbPoles), D2Poles(1, NbPoles), D3Poles(1, NbPoles);
    NCollection_Array1<double> Weights(1, NbPoles), DWeights(1, NbPoles);
    NCollection_Array1<double> D2Weights(1, NbPoles), D3Weights(1, NbPoles);

    bool ok = GeomFill::GetCircle(
      tc, setup0.ns1, setup0.ns2, setup0.dn1w, setup0.dn2w, setup0.d2n1w, setup0.d2n2w,
      setup0.d3n1w, setup0.d3n2w, setup0.nplan, setup0.dnplan, setup0.d2nplan, setup0.d3nplan,
      setup0.pts1, setup0.pts2, setup0.tang1, setup0.tang2, setup0.Dtang1, setup0.Dtang2,
      setup0.D2tang1, setup0.D2tang2, setup0.Rayon, setup0.DRayon, setup0.D2Rayon, setup0.D3Rayon,
      setup0.Center, setup0.DCenter, setup0.D2Center, setup0.D3Center, Poles, DPoles, D2Poles,
      D3Poles, Weights, DWeights, D2Weights, D3Weights);
    ASSERT_TRUE(ok) << "D3 evaluation failed for TConv=" << (int)TConv;

    // Evaluate D2 at t+h
    NCollection_Array1<gp_Pnt> PolesP(1, NbPoles);
    NCollection_Array1<gp_Vec> DPolesP(1, NbPoles), D2PolesP(1, NbPoles);
    NCollection_Array1<double> WeightsP(1, NbPoles), DWeightsP(1, NbPoles),
      D2WeightsP(1, NbPoles);

    ok = GeomFill::GetCircle(
      tc, setupP.ns1, setupP.ns2, setupP.dn1w, setupP.dn2w, setupP.d2n1w, setupP.d2n2w,
      setupP.nplan, setupP.dnplan, setupP.d2nplan, setupP.pts1, setupP.pts2, setupP.tang1,
      setupP.tang2, setupP.Dtang1, setupP.Dtang2, setupP.Rayon, setupP.DRayon, setupP.D2Rayon,
      setupP.Center, setupP.DCenter, setupP.D2Center, PolesP, DPolesP, D2PolesP, WeightsP,
      DWeightsP, D2WeightsP);
    ASSERT_TRUE(ok) << "D2 evaluation at t+h failed for TConv=" << (int)TConv;

    // Evaluate D2 at t-h
    NCollection_Array1<gp_Pnt> PolesM(1, NbPoles);
    NCollection_Array1<gp_Vec> DPolesM(1, NbPoles), D2PolesM(1, NbPoles);
    NCollection_Array1<double> WeightsM(1, NbPoles), DWeightsM(1, NbPoles),
      D2WeightsM(1, NbPoles);

    ok = GeomFill::GetCircle(
      tc, setupM.ns1, setupM.ns2, setupM.dn1w, setupM.dn2w, setupM.d2n1w, setupM.d2n2w,
      setupM.nplan, setupM.dnplan, setupM.d2nplan, setupM.pts1, setupM.pts2, setupM.tang1,
      setupM.tang2, setupM.Dtang1, setupM.Dtang2, setupM.Rayon, setupM.DRayon, setupM.D2Rayon,
      setupM.Center, setupM.DCenter, setupM.D2Center, PolesM, DPolesM, D2PolesM, WeightsM,
      DWeightsM, D2WeightsM);
    ASSERT_TRUE(ok) << "D2 evaluation at t-h failed for TConv=" << (int)TConv;

    // Compare D3Poles with finite difference (D2Poles(t+h) - D2Poles(t-h)) / (2h)
    double maxRelErr = 0.0;
    for (int i = 1; i <= NbPoles; i++)
    {
      gp_Vec fdD3;
      fdD3.SetXYZ((D2PolesP(i).XYZ() - D2PolesM(i).XYZ()) / (2.0 * h));

      gp_Vec diff = D3Poles(i) - fdD3;
      double mag  = D3Poles(i).Magnitude();
      if (mag > 1e-10)
      {
        double relErr = diff.Magnitude() / mag;
        maxRelErr     = std::max(maxRelErr, relErr);
      }
    }
    // Finite difference approximation accuracy ~h^2, so relative error should be small
    EXPECT_LT(maxRelErr, 0.01)
      << "D3 poles mismatch with finite differences for TConv=" << (int)TConv
      << ", maxRelErr=" << maxRelErr;

    // Compare D3Weights similarly
    double maxWErr = 0.0;
    for (int i = 1; i <= NbPoles; i++)
    {
      double fdD3W  = (D2WeightsP(i) - D2WeightsM(i)) / (2.0 * h);
      double absErr = std::abs(D3Weights(i) - fdD3W);
      if (std::abs(D3Weights(i)) > 1e-10)
        maxWErr = std::max(maxWErr, absErr / std::abs(D3Weights(i)));
      else
        maxWErr = std::max(maxWErr, absErr);
    }
    EXPECT_LT(maxWErr, 0.01) << "D3 weights mismatch for TConv=" << (int)TConv;
  }
}

// Test that D3 poles and weights are finite for all parametrisations
TEST(GeomFill_GetCircleD3, AllResultsAreFinite)
{
  for (Convert_ParameterisationType TConv :
       {Convert_TgtThetaOver2, Convert_QuasiAngular, Convert_Polynomial})
  {
    CircleSectionSetup setup;
    setup.Init(0.3);

    int NbPoles, NbKnots, Degree;
    Convert_ParameterisationType tc = TConv;
    GeomFill::GetShape(M_PI / 2.0, NbPoles, NbKnots, Degree, tc);

    NCollection_Array1<gp_Pnt> Poles(1, NbPoles);
    NCollection_Array1<gp_Vec> DPoles(1, NbPoles), D2Poles(1, NbPoles), D3Poles(1, NbPoles);
    NCollection_Array1<double> Weights(1, NbPoles), DWeights(1, NbPoles);
    NCollection_Array1<double> D2Weights(1, NbPoles), D3Weights(1, NbPoles);

    bool ok = GeomFill::GetCircle(
      tc, setup.ns1, setup.ns2, setup.dn1w, setup.dn2w, setup.d2n1w, setup.d2n2w, setup.d3n1w,
      setup.d3n2w, setup.nplan, setup.dnplan, setup.d2nplan, setup.d3nplan, setup.pts1, setup.pts2,
      setup.tang1, setup.tang2, setup.Dtang1, setup.Dtang2, setup.D2tang1, setup.D2tang2,
      setup.Rayon, setup.DRayon, setup.D2Rayon, setup.D3Rayon, setup.Center, setup.DCenter,
      setup.D2Center, setup.D3Center, Poles, DPoles, D2Poles, D3Poles, Weights, DWeights,
      D2Weights, D3Weights);
    ASSERT_TRUE(ok) << "TConv=" << (int)TConv;

    for (int i = 1; i <= NbPoles; i++)
    {
      EXPECT_FALSE(Precision::IsInfinite(D3Poles(i).X()))
        << "D3Poles(" << i << ").X() infinite, TConv=" << (int)TConv;
      EXPECT_FALSE(Precision::IsInfinite(D3Poles(i).Y()))
        << "D3Poles(" << i << ").Y() infinite, TConv=" << (int)TConv;
      EXPECT_FALSE(Precision::IsInfinite(D3Poles(i).Z()))
        << "D3Poles(" << i << ").Z() infinite, TConv=" << (int)TConv;
      EXPECT_FALSE(Precision::IsInfinite(D3Weights(i)))
        << "D3Weights(" << i << ") infinite, TConv=" << (int)TConv;
    }
  }
}

// Test boundary conditions: D3Poles at endpoints should match D2tang
TEST(GeomFill_GetCircleD3, BoundaryEndpointDerivatives)
{
  CircleSectionSetup setup;
  setup.Init(0.5);

  int NbPoles, NbKnots, Degree;
  Convert_ParameterisationType TConv = Convert_TgtThetaOver2;
  GeomFill::GetShape(M_PI / 2.0, NbPoles, NbKnots, Degree, TConv);

  NCollection_Array1<gp_Pnt> Poles(1, NbPoles);
  NCollection_Array1<gp_Vec> DPoles(1, NbPoles), D2Poles(1, NbPoles), D3Poles(1, NbPoles);
  NCollection_Array1<double> Weights(1, NbPoles), DWeights(1, NbPoles);
  NCollection_Array1<double> D2Weights(1, NbPoles), D3Weights(1, NbPoles);

  bool ok = GeomFill::GetCircle(
    TConv, setup.ns1, setup.ns2, setup.dn1w, setup.dn2w, setup.d2n1w, setup.d2n2w, setup.d3n1w,
    setup.d3n2w, setup.nplan, setup.dnplan, setup.d2nplan, setup.d3nplan, setup.pts1, setup.pts2,
    setup.tang1, setup.tang2, setup.Dtang1, setup.Dtang2, setup.D2tang1, setup.D2tang2, setup.Rayon,
    setup.DRayon, setup.D2Rayon, setup.D3Rayon, setup.Center, setup.DCenter, setup.D2Center,
    setup.D3Center, Poles, DPoles, D2Poles, D3Poles, Weights, DWeights, D2Weights, D3Weights);
  ASSERT_TRUE(ok);

  // First pole should be pts1, last should be pts2
  EXPECT_NEAR(Poles(1).Distance(setup.pts1), 0.0, 1e-10);
  EXPECT_NEAR(Poles(NbPoles).Distance(setup.pts2), 0.0, 1e-10);

  // D3Poles at endpoints should equal D2tang (third derivative of surface point)
  EXPECT_NEAR((D3Poles(1) - setup.D2tang1).Magnitude(), 0.0, 1e-10)
    << "D3Poles(first) should equal D2tang1";
  EXPECT_NEAR((D3Poles(NbPoles) - setup.D2tang2).Magnitude(), 0.0, 1e-10)
    << "D3Poles(last) should equal D2tang2";

  // Endpoint weights should be 1, their D3 should be 0
  EXPECT_NEAR(Weights(1), 1.0, 1e-10);
  EXPECT_NEAR(Weights(NbPoles), 1.0, 1e-10);
  EXPECT_NEAR(D3Weights(1), 0.0, 1e-10);
  EXPECT_NEAR(D3Weights(NbPoles), 0.0, 1e-10);
}
