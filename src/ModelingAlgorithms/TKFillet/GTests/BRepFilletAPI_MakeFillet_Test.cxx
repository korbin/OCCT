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

#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Tool.hxx>
#include <GeomAbs_Shape.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <GProp_GProps.hxx>
#include <BRepGProp.hxx>

#include <gtest/gtest.h>

namespace
{

// Helper: make a box and return the shape
static TopoDS_Shape MakeBox(double dx, double dy, double dz)
{
  return BRepPrimAPI_MakeBox(dx, dy, dz).Shape();
}

// Helper: get all edges of a shape
static NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> GetEdges(const TopoDS_Shape& S)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges;
  TopExp::MapShapes(S, TopAbs_EDGE, edges);
  return edges;
}

// Helper: find an edge closest to a given point (midpoint check)
static TopoDS_Edge FindEdgeNear(const TopoDS_Shape& S, const gp_Pnt& target, double tol = 5.0)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> edges = GetEdges(S);
  for (int i = 1; i <= edges.Extent(); i++)
  {
    TopoDS_Edge E = TopoDS::Edge(edges(i));
    double      f, l;
    auto        curve = BRep_Tool::Curve(E, f, l);
    if (curve.IsNull())
      continue;
    gp_Pnt mid = curve->Value((f + l) / 2.0);
    if (mid.Distance(target) < tol)
      return E;
  }
  return TopoDS_Edge();
}

// Helper: check that a fillet result shape is valid (non-null, has faces, positive volume)
static void CheckValidResult(const TopoDS_Shape& result, const char* label)
{
  ASSERT_FALSE(result.IsNull()) << label << ": result is null";

  int nFaces = 0;
  for (TopExp_Explorer ex(result, TopAbs_FACE); ex.More(); ex.Next())
    nFaces++;
  EXPECT_GT(nFaces, 0) << label << ": no faces";

  GProp_GProps props;
  BRepGProp::VolumeProperties(result, props);
  EXPECT_GT(props.Mass(), 0.0) << label << ": non-positive volume";
}

} // namespace

// Test that C1 (default) fillet on a box succeeds
TEST(BRepFilletAPI_MakeFillet_C3Test, C1DefaultFilletOnBox)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  // Find an edge along the Z axis at (100, 0, z)
  TopoDS_Edge E = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.Add(10.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C1 fillet");
}

// Test that C2 fillet on a box succeeds
TEST(BRepFilletAPI_MakeFillet_C3Test, C2FilletOnBox)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.SetContinuity(GeomAbs_C2, 0.001);
  fillet.Add(10.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C2 fillet");
}

// Test that C3 fillet on a box succeeds
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletOnBox)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(10.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 fillet");
}

// Test that C2 and C3 fillets both succeed and produce similar geometry
TEST(BRepFilletAPI_MakeFillet_C3Test, C2andC3ProduceSimilarVolumes)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  // Build C2 fillet
  BRepFilletAPI_MakeFillet filletC2(box);
  filletC2.SetContinuity(GeomAbs_C2, 0.001);
  filletC2.Add(10.0, E);
  filletC2.Build();
  ASSERT_TRUE(filletC2.IsDone());

  // Build C3 fillet
  BRepFilletAPI_MakeFillet filletC3(box);
  filletC3.SetContinuity(GeomAbs_C3, 0.001);
  filletC3.Add(10.0, E);
  filletC3.Build();
  ASSERT_TRUE(filletC3.IsDone());

  GProp_GProps propsC2, propsC3;
  BRepGProp::VolumeProperties(filletC2.Shape(), propsC2);
  BRepGProp::VolumeProperties(filletC3.Shape(), propsC3);

  // Both should produce valid solids with similar volumes
  double volC2 = propsC2.Mass();
  double volC3 = propsC3.Mass();
  EXPECT_GT(volC2, 0.0);
  EXPECT_GT(volC3, 0.0);

  double relDiff = std::abs(volC3 - volC2) / volC2;
  EXPECT_LT(relDiff, 0.01)
    << "C3 volume (" << volC3 << ") should be within 1% of C2 volume (" << volC2 << ")";
}

// Test C3 fillet with different fillet shapes (QuasiAngular, Polynomial)
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletQuasiAngular)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box, ChFi3d_QuasiAngular);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(10.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 QuasiAngular fillet");
}

TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletPolynomial)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box, ChFi3d_Polynomial);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(10.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 Polynomial fillet");
}

// Test C3 fillet on multiple edges
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletMultipleEdges)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);

  // Find two edges
  TopoDS_Edge E1 = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  TopoDS_Edge E2 = FindEdgeNear(box, gp_Pnt(0, 100, 50));
  ASSERT_FALSE(E1.IsNull());
  ASSERT_FALSE(E2.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(10.0, E1);
  fillet.Add(15.0, E2);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 multiple edges");
}

// Test C3 fillet on a cylinder edge (non-planar surfaces)
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletOnCylinder)
{
  TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(50.0, 100.0).Shape();

  // Find the top circular edge (z ~ 100)
  TopoDS_Edge topEdge;
  for (TopExp_Explorer ex(cyl, TopAbs_EDGE); ex.More(); ex.Next())
  {
    TopoDS_Edge E = TopoDS::Edge(ex.Current());
    double      f, l;
    auto        curve = BRep_Tool::Curve(E, f, l);
    if (curve.IsNull())
      continue;
    gp_Pnt mid = curve->Value((f + l) / 2.0);
    if (std::abs(mid.Z() - 100.0) < 1.0)
    {
      topEdge = E;
      break;
    }
  }
  ASSERT_FALSE(topEdge.IsNull()) << "Could not find top edge of cylinder";

  BRepFilletAPI_MakeFillet fillet(cyl);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(5.0, topEdge);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 fillet on cylinder");
}

// Test that C3 fillet volume is close to C2 fillet volume (same geometry, different smoothness)
TEST(BRepFilletAPI_MakeFillet_C3Test, C3VolumeCloseToC2)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  // C2 fillet
  BRepFilletAPI_MakeFillet filletC2(box);
  filletC2.SetContinuity(GeomAbs_C2, 0.001);
  filletC2.Add(10.0, E);
  filletC2.Build();
  ASSERT_TRUE(filletC2.IsDone());

  GProp_GProps propsC2;
  BRepGProp::VolumeProperties(filletC2.Shape(), propsC2);

  // C3 fillet
  BRepFilletAPI_MakeFillet filletC3(box);
  filletC3.SetContinuity(GeomAbs_C3, 0.001);
  filletC3.Add(10.0, E);
  filletC3.Build();
  ASSERT_TRUE(filletC3.IsDone());

  GProp_GProps propsC3;
  BRepGProp::VolumeProperties(filletC3.Shape(), propsC3);

  // Volume should be very close: both approximate the same fillet surface
  double volC2 = propsC2.Mass();
  double volC3 = propsC3.Mass();
  double relDiff = std::abs(volC3 - volC2) / volC2;
  EXPECT_LT(relDiff, 0.01)
    << "C3 volume (" << volC3 << ") should be within 1% of C2 volume (" << volC2 << ")";
}

// Test C3 fillet with small radius
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletSmallRadius)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(1.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 small radius");
}

// Test C3 fillet with large radius
TEST(BRepFilletAPI_MakeFillet_C3Test, C3FilletLargeRadius)
{
  TopoDS_Shape box = MakeBox(100, 100, 100);
  TopoDS_Edge  E   = FindEdgeNear(box, gp_Pnt(100, 0, 50));
  ASSERT_FALSE(E.IsNull());

  BRepFilletAPI_MakeFillet fillet(box);
  fillet.SetContinuity(GeomAbs_C3, 0.001);
  fillet.Add(40.0, E);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());

  CheckValidResult(fillet.Shape(), "C3 large radius");
}

