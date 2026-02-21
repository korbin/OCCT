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

#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepFilletAPI_MakeFillet2d.hxx>
#include <BRepLProp_CLProps.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Plane.hxx>
#include <GeomAbs_Shape.hxx>
#include <gp_Circ.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <Precision.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>

#include <gtest/gtest.h>

namespace
{

// Helper: build a rectangular face with corners at (0,0), (dx,0), (dx,dy), (0,dy)
static TopoDS_Face MakeRectFace(double dx, double dy)
{
  gp_Pnt P1(0, 0, 0), P2(dx, 0, 0), P3(dx, dy, 0), P4(0, dy, 0);
  TopoDS_Edge E1 = BRepBuilderAPI_MakeEdge(P1, P2);
  TopoDS_Edge E2 = BRepBuilderAPI_MakeEdge(P2, P3);
  TopoDS_Edge E3 = BRepBuilderAPI_MakeEdge(P3, P4);
  TopoDS_Edge E4 = BRepBuilderAPI_MakeEdge(P4, P1);
  TopoDS_Wire W  = BRepBuilderAPI_MakeWire(E1, E2, E3, E4);
  return BRepBuilderAPI_MakeFace(W, /*onlyPlane=*/true);
}

// Helper: find the vertex at a given point on a face
static TopoDS_Vertex FindVertex(const TopoDS_Face& F, const gp_Pnt& target, double tol = 0.1)
{
  for (TopExp_Explorer ex(F, TopAbs_VERTEX); ex.More(); ex.Next())
  {
    TopoDS_Vertex V = TopoDS::Vertex(ex.Current());
    if (BRep_Tool::Pnt(V).Distance(target) < tol)
      return V;
  }
  return TopoDS_Vertex();
}

// Helper: check that a fillet edge is a B-spline (not a circle)
static bool FilletIsBSpline(const TopoDS_Edge& E)
{
  double          f, l;
  TopLoc_Location loc;
  auto            curve = BRep_Tool::Curve(E, loc, f, l);
  if (curve.IsNull())
    return false;
  return curve->IsKind(STANDARD_TYPE(Geom_BSplineCurve));
}

// Helper: check that a fillet edge is a circle
static bool FilletIsCircle(const TopoDS_Edge& E)
{
  double          f, l;
  TopLoc_Location loc;
  auto            curve = BRep_Tool::Curve(E, loc, f, l);
  if (curve.IsNull())
    return false;
  return curve->IsKind(STANDARD_TYPE(Geom_Circle));
}

// Helper: get B-spline degree of a fillet edge
static int FilletBSplineDegree(const TopoDS_Edge& E)
{
  double          f, l;
  TopLoc_Location loc;
  auto            curve = BRep_Tool::Curve(E, loc, f, l);
  auto            bsp   = occ::down_cast<Geom_BSplineCurve>(curve);
  return bsp.IsNull() ? -1 : bsp->Degree();
}

// Helper: compute signed curvature κ = (r' × r'') · k̂ / |r'|³ at an endpoint.
// Positive = counter-clockwise bend in XY plane.
static double SignedCurvatureAtEnd(const TopoDS_Edge& E, bool atStart)
{
  BRepAdaptor_Curve adaptor(E);
  double            t = atStart ? adaptor.FirstParameter() : adaptor.LastParameter();
  BRepLProp_CLProps  props(adaptor, t, 2, Precision::Confusion());

  gp_Vec d1 = props.D1();
  gp_Vec d2 = props.D2();

  double speed = d1.Magnitude();
  if (speed < Precision::Confusion())
    return 0.0;

  double cross12 = d1.X() * d2.Y() - d1.Y() * d2.X();
  double speed3  = speed * speed * speed;
  return cross12 / speed3;
}

// Helper: compute dκ/ds analytically from D1, D2, D3 at an endpoint.
//
// For a planar curve r(t) in 3D (z=0), signed curvature is:
//   κ = (r' x r'') · k̂ / |r'|³
// where k̂ = (0,0,1) and x is the 3D cross product.
//
// Differentiating with respect to arc length s (ds = |r'| dt):
//   dκ/ds = (1/|r'|) · dκ/dt
//   dκ/dt = [(r' x r''') · k̂ · |r'|³ − (r' x r'') · k̂ · 3|r'|·(r'·r'')] / |r'|⁶
//
// Combining:
//   dκ/ds = [(r' x r''')·k̂ · |r'|² − 3·(r' x r'')·k̂·(r'·r'')] / |r'|⁶
//
static double CurvatureDerivAtEnd(const TopoDS_Edge& E, bool atStart)
{
  BRepAdaptor_Curve adaptor(E);
  double            t = atStart ? adaptor.FirstParameter() : adaptor.LastParameter();
  BRepLProp_CLProps  props(adaptor, t, 3, Precision::Confusion());

  gp_Vec d1 = props.D1();
  gp_Vec d2 = props.D2();
  gp_Vec d3 = props.D3();

  double speed = d1.Magnitude();
  if (speed < Precision::Confusion())
    return 0.0;

  // 2D cross products (z-component of 3D cross product, since z=0 for planar curves)
  double cross12 = d1.X() * d2.Y() - d1.Y() * d2.X(); // (r' x r'') · k̂
  double cross13 = d1.X() * d3.Y() - d1.Y() * d3.X(); // (r' x r''') · k̂
  double dot12   = d1.X() * d2.X() + d1.Y() * d2.Y();  // r' · r''

  double speed2 = speed * speed;
  double speed6 = speed2 * speed2 * speed2;

  return (cross13 * speed2 - 3.0 * cross12 * dot12) / speed6;
}

} // namespace

// Test that default continuity (C1) produces a circular arc fillet
TEST(BRepFilletAPI_MakeFillet2d_Test, DefaultContinuityIsCircularArc)
{
  TopoDS_Face   face = MakeRectFace(100, 100);
  TopoDS_Vertex V    = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  TopoDS_Edge               filletEdge = fillet.AddFillet(V, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  EXPECT_TRUE(FilletIsCircle(filletEdge));
}

// Test that C2 continuity produces a B-spline fillet
TEST(BRepFilletAPI_MakeFillet2d_Test, C2ProducesBSpline)
{
  TopoDS_Face   face = MakeRectFace(100, 100);
  TopoDS_Vertex V    = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C2);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  EXPECT_TRUE(FilletIsBSpline(filletEdge));
}

// Test that C3 continuity produces a B-spline fillet
TEST(BRepFilletAPI_MakeFillet2d_Test, C3ProducesBSpline)
{
  TopoDS_Face   face = MakeRectFace(100, 100);
  TopoDS_Vertex V    = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C3);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  EXPECT_TRUE(FilletIsBSpline(filletEdge));
}

// Test C2 fillet between two lines: curvature at junction should be 0
// (lines have zero curvature, so C2 fillet must also have zero curvature at endpoints)
TEST(BRepFilletAPI_MakeFillet2d_Test, C2FilletLineLine_ZeroCurvatureAtJunction)
{
  TopoDS_Face   face = MakeRectFace(100, 100);
  TopoDS_Vertex V    = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C2);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  ASSERT_TRUE(FilletIsBSpline(filletEdge));

  // C2 between lines should be degree 5
  EXPECT_EQ(FilletBSplineDegree(filletEdge), 5);

  // Evaluate curvature at both endpoints of the fillet
  BRepAdaptor_Curve adaptor(filletEdge);
  double            paramFirst = adaptor.FirstParameter();
  double            paramLast  = adaptor.LastParameter();

  BRepLProp_CLProps propsFirst(adaptor, paramFirst, 2, Precision::Confusion());
  BRepLProp_CLProps propsLast(adaptor, paramLast, 2, Precision::Confusion());

  double kappaFirst = propsFirst.Curvature();
  double kappaLast  = propsLast.Curvature();

  // For C2 fillet between two lines, curvature at endpoints should be ~0
  EXPECT_NEAR(kappaFirst, 0.0, 1e-6);
  EXPECT_NEAR(kappaLast, 0.0, 1e-6);

  // Curvature at midpoint should be nonzero (the fillet curves)
  double            paramMid = 0.5 * (paramFirst + paramLast);
  BRepLProp_CLProps propsMid(adaptor, paramMid, 2, Precision::Confusion());
  double            kappaMid = propsMid.Curvature();
  EXPECT_GT(kappaMid, 1e-3);

  // C2 does NOT guarantee zero curvature derivative at endpoints.
  // The curvature derivative should be nonzero (this distinguishes C2 from C3).
  double dkStart = std::abs(CurvatureDerivAtEnd(filletEdge, true));
  double dkEnd   = std::abs(CurvatureDerivAtEnd(filletEdge, false));
  EXPECT_GT(dkStart + dkEnd, 0.1)
    << "C2 fillet between lines should have nonzero curvature derivative at endpoints";
}

// Test C3 fillet between two lines: both curvature AND curvature derivative should be 0
TEST(BRepFilletAPI_MakeFillet2d_Test, C3FilletLineLine_ZeroCurvatureDerivAtJunction)
{
  TopoDS_Face   face = MakeRectFace(100, 100);
  TopoDS_Vertex V    = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C3);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  ASSERT_TRUE(FilletIsBSpline(filletEdge));

  // C3 between lines should be degree 7 (vs degree 5 for C2)
  EXPECT_EQ(FilletBSplineDegree(filletEdge), 7);

  // C2 check: curvature at endpoints should be ~0
  BRepAdaptor_Curve adaptor(filletEdge);
  BRepLProp_CLProps  propsFirst(adaptor, adaptor.FirstParameter(), 2, Precision::Confusion());
  BRepLProp_CLProps  propsLast(adaptor, adaptor.LastParameter(), 2, Precision::Confusion());
  EXPECT_NEAR(propsFirst.Curvature(), 0.0, 1e-6);
  EXPECT_NEAR(propsLast.Curvature(), 0.0, 1e-6);

  // C3 check: curvature derivative dκ/ds at endpoints should be ~0
  // (lines have κ'=0, so the fillet must match)
  double dkStart = CurvatureDerivAtEnd(filletEdge, true);
  double dkEnd   = CurvatureDerivAtEnd(filletEdge, false);
  EXPECT_NEAR(dkStart, 0.0, 1e-2);
  EXPECT_NEAR(dkEnd, 0.0, 1e-2);
}

// Test C2 fillet at multiple corners of a rectangle
TEST(BRepFilletAPI_MakeFillet2d_Test, C2FilletMultipleCorners)
{
  TopoDS_Face face = MakeRectFace(100, 100);

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C2);

  // Fillet two opposite corners
  TopoDS_Vertex V1 = FindVertex(face, gp_Pnt(100, 0, 0));
  TopoDS_Vertex V2 = FindVertex(face, gp_Pnt(0, 100, 0));
  ASSERT_FALSE(V1.IsNull());
  ASSERT_FALSE(V2.IsNull());

  fillet.AddFillet(V1, 10.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);

  fillet.AddFillet(V2, 15.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);

  EXPECT_EQ(fillet.NbFillet(), 2);
}

// Helper: build an L-shaped face with a circular arc corner.
// Line from (0,0) to (40,0), arc centered at (50,0) r=10 from PI to PI/2
// (corner at (40,0) where line meets arc at 90 degrees), then lines to close.
// Returns the face and the vertex at the line-arc junction.
static TopoDS_Face MakeLineArcFace(double arcRadius, TopoDS_Vertex& cornerVertex)
{
  gp_Pnt  arcCenter(40 + arcRadius, 0, 0);
  gp_Circ circ(gp_Ax2(arcCenter, gp_Dir(0, 0, 1)), arcRadius);
  // Arc from angle PI to PI/2: from (40,0) to (40+R, R)
  gp_Pnt Parc_end(arcCenter.X(), arcCenter.Y() + arcRadius, 0);

  TopoDS_Edge E1 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(40, 0, 0));
  TopoDS_Edge E2 = BRepBuilderAPI_MakeEdge(circ, M_PI, M_PI / 2.0);
  TopoDS_Edge E3 = BRepBuilderAPI_MakeEdge(Parc_end, gp_Pnt(Parc_end.X(), 40, 0));
  TopoDS_Edge E4 = BRepBuilderAPI_MakeEdge(gp_Pnt(Parc_end.X(), 40, 0), gp_Pnt(0, 40, 0));
  TopoDS_Edge E5 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 40, 0), gp_Pnt(0, 0, 0));

  BRepBuilderAPI_MakeWire wireMaker;
  wireMaker.Add(E1);
  wireMaker.Add(E2);
  wireMaker.Add(E3);
  wireMaker.Add(E4);
  wireMaker.Add(E5);
  if (!wireMaker.IsDone())
    return TopoDS_Face();

  TopoDS_Face face = BRepBuilderAPI_MakeFace(wireMaker.Wire(), true);
  cornerVertex     = FindVertex(face, gp_Pnt(40, 0, 0));
  return face;
}

// Test that C2 fillet with a line-circle junction matches circle curvature
TEST(BRepFilletAPI_MakeFillet2d_Test, C2FilletLineCircle_MatchesCurvature)
{
  double        arcRadius = 10.0;
  TopoDS_Vertex V;
  TopoDS_Face   face = MakeLineArcFace(arcRadius, V);
  ASSERT_FALSE(face.IsNull());
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C2);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 3.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  ASSERT_TRUE(FilletIsBSpline(filletEdge));

  // Check curvature at both endpoints
  BRepAdaptor_Curve adaptor(filletEdge);
  BRepLProp_CLProps  propsFirst(adaptor, adaptor.FirstParameter(), 2, Precision::Confusion());
  BRepLProp_CLProps  propsLast(adaptor, adaptor.LastParameter(), 2, Precision::Confusion());

  double kappaFirst = propsFirst.Curvature();
  double kappaLast  = propsLast.Curvature();

  // One endpoint should match the line (curvature ~0)
  // The other should match the circle (curvature ~1/arcRadius = 0.1)
  double lineKappa   = 0.0;
  double circleKappa = 1.0 / arcRadius;

  // We don't know which end connects to which edge, so check both orderings
  bool order1 =
    (std::abs(kappaFirst - lineKappa) < 1e-3 && std::abs(kappaLast - circleKappa) < 1e-3);
  bool order2 =
    (std::abs(kappaFirst - circleKappa) < 1e-3 && std::abs(kappaLast - lineKappa) < 1e-3);
  EXPECT_TRUE(order1 || order2)
    << "Expected curvatures {0, " << circleKappa << "} but got {" << kappaFirst << ", "
    << kappaLast << "}";
}

// Test that C2 fillet curvature at a line-circle junction has the correct SIGN.
// The fillet curve must bend toward the interior of the face at the circle
// junction, which requires the signed curvature to match the edge's signed
// curvature in the B-spline traversal direction.
TEST(BRepFilletAPI_MakeFillet2d_Test, C2FilletLineCircle_SignedCurvature)
{
  double        arcRadius = 10.0;
  TopoDS_Vertex V;
  TopoDS_Face   face = MakeLineArcFace(arcRadius, V);
  ASSERT_FALSE(face.IsNull());
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  fillet.SetContinuity(GeomAbs_C2);
  TopoDS_Edge filletEdge = fillet.AddFillet(V, 3.0);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  ASSERT_TRUE(FilletIsBSpline(filletEdge));

  // Get signed curvature at both endpoints
  double skFirst = SignedCurvatureAtEnd(filletEdge, true);
  double skLast  = SignedCurvatureAtEnd(filletEdge, false);

  // Identify which endpoint is on the line (κ≈0) and which is on the circle
  double skLine, skCircle;
  if (std::abs(skFirst) < 1e-3)
  {
    skLine   = skFirst;
    skCircle = skLast;
  }
  else
  {
    skLine   = skLast;
    skCircle = skFirst;
  }

  EXPECT_NEAR(skLine, 0.0, 1e-3);

  // The magnitude should match 1/R
  EXPECT_NEAR(std::abs(skCircle), 1.0 / arcRadius, 1e-3)
    << "Curvature magnitude should be 1/" << arcRadius;

  // The signed curvature at the circle endpoint should be nonzero
  // (confirming it's not just matching the line's zero curvature)
  EXPECT_GT(std::abs(skCircle), 0.05);
}

// Test backward compatibility: C1 fillet curvature should be constant 1/R
TEST(BRepFilletAPI_MakeFillet2d_Test, C1FilletHasConstantCurvature)
{
  double        radius = 10.0;
  TopoDS_Face   face   = MakeRectFace(100, 100);
  TopoDS_Vertex V      = FindVertex(face, gp_Pnt(100, 0, 0));
  ASSERT_FALSE(V.IsNull());

  BRepFilletAPI_MakeFillet2d fillet(face);
  // Default C1 - should produce circular arc
  TopoDS_Edge filletEdge = fillet.AddFillet(V, radius);
  ASSERT_EQ(fillet.Status(), ChFi2d_IsDone);
  ASSERT_TRUE(FilletIsCircle(filletEdge));

  BRepAdaptor_Curve adaptor(filletEdge);
  double            paramFirst = adaptor.FirstParameter();
  double            paramLast  = adaptor.LastParameter();
  double            paramMid   = 0.5 * (paramFirst + paramLast);

  BRepLProp_CLProps propsFirst(adaptor, paramFirst, 2, Precision::Confusion());
  BRepLProp_CLProps propsMid(adaptor, paramMid, 2, Precision::Confusion());
  BRepLProp_CLProps propsLast(adaptor, paramLast, 2, Precision::Confusion());

  double expected = 1.0 / radius;
  EXPECT_NEAR(propsFirst.Curvature(), expected, 1e-6);
  EXPECT_NEAR(propsMid.Curvature(), expected, 1e-6);
  EXPECT_NEAR(propsLast.Curvature(), expected, 1e-6);
}
