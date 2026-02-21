// Created on: 1995-07-07
// Created by: Joelle CHAUVET
// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepLib.hxx>
#include <BRepLib_MakeEdge.hxx>
#include <BRepLib_MakeFace.hxx>
#include <ChFi2d.hxx>
#include <ChFi2d_Builder.hxx>
#include <ElCLib.hxx>
#include <Geom2d_BSplineCurve.hxx>
#include <Geom2d_Circle.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom2d_TrimmedCurve.hxx>
#include <Geom2dGcc_Circ2d2TanRad.hxx>
#include <Geom2dGcc_QualifiedCurve.hxx>
#include <Geom2dInt_GInter.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_Curve.hxx>
#include <Geom_Line.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>
#include <gp_Circ2d.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec2d.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <PLib.hxx>
#include <Precision.hxx>
#include <TopAbs_Orientation.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_DataMap.hxx>
#include <NCollection_IndexedMap.hxx>

static bool IsIssuedFrom(const TopoDS_Edge&                                                   E,
                         const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Map,
                         TopoDS_Edge& BasisEdge);

static bool IsLineOrCircle(const TopoDS_Edge& E, const TopoDS_Face& F);

//=================================================================================================

ChFi2d_Builder::ChFi2d_Builder()
    : status(ChFi2d_NotPlanar)
{
}

//=================================================================================================

ChFi2d_Builder::ChFi2d_Builder(const TopoDS_Face& F)
{
  if (F.IsNull())
  {
    status = ChFi2d_NoFace;
    return;
  }
  TopLoc_Location Loc;
  //  syntaxe invalide sur NT
  //  const occ::handle<Geom_Surface>&  surf = BRep_Tool::Surface( F, Loc);
  //  if (surf->IsKind(STANDARD_TYPE(Geom_Plane))) {
  if (BRep_Tool::Surface(F, Loc)->IsKind(STANDARD_TYPE(Geom_Plane)))
  {
    newFace = refFace = F;
    newFace.Orientation(TopAbs_FORWARD);
    BRepLib::BuildCurves3d(newFace);
    status = ChFi2d_Ready;
  }
  else
    status = ChFi2d_NotPlanar;
} // ChFi2d_Builder

//=================================================================================================

void ChFi2d_Builder::SetContinuity(const GeomAbs_Shape theContinuity)
{
  myContinuity = theContinuity;
}

//=================================================================================================

void ChFi2d_Builder::Init(const TopoDS_Face& F)
{
  if (F.IsNull())
  {
    status = ChFi2d_NoFace;
    return;
  }
  fillets.Clear();
  chamfers.Clear();
  history.Clear();
  TopLoc_Location Loc;
  //  syntaxe invalide sur NT
  //  const occ::handle<Geom_Surface>&  surf = BRep_Tool::Surface( F, Loc);
  //  if (surf->IsKind(STANDARD_TYPE(Geom_Plane))) {
  if (BRep_Tool::Surface(F, Loc)->IsKind(STANDARD_TYPE(Geom_Plane)))
  {
    newFace = refFace = F;
    newFace.Orientation(TopAbs_FORWARD);
    status = ChFi2d_Ready;
  }
  else
    status = ChFi2d_NotPlanar;
} // Init

//=================================================================================================

void ChFi2d_Builder::Init(const TopoDS_Face& RefFace, const TopoDS_Face& ModFace)
{
  if (RefFace.IsNull() || ModFace.IsNull())
  {
    status = ChFi2d_NoFace;
    return;
  }
  fillets.Clear();
  chamfers.Clear();
  history.Clear();
  TopLoc_Location loc;
  //  syntaxe invalide sur NT
  //  const occ::handle<Geom_Surface>&  surf = BRep_Tool::Surface( RefFace, Loc);
  //  if (!surf->IsKind(STANDARD_TYPE(Geom_Plane))) {
  if (!BRep_Tool::Surface(RefFace, loc)->IsKind(STANDARD_TYPE(Geom_Plane)))
  {
    status = ChFi2d_NotPlanar;
    return;
  }

  refFace = RefFace;
  newFace = ModFace;
  newFace.Orientation(TopAbs_FORWARD);
  status = ChFi2d_Ready;

  // Research in newFace all the edges which not appear in RefFace
  // The sequence newEdges will contains this edges.

  NCollection_Sequence<TopoDS_Shape>                            newEdges;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> refEdgesMap;
  TopExp::MapShapes(refFace, TopAbs_EDGE, refEdgesMap);
  TopExp_Explorer ex(newFace, TopAbs_EDGE);
  while (ex.More())
  {
    const TopoDS_Edge& currentEdge = TopoDS::Edge(ex.Current());
    if (!refEdgesMap.Contains(currentEdge))
      newEdges.Append(currentEdge);
    ex.Next();
  } // while (ex ...

  // update of history, fillets and chamfers fields
  int         i = 1;
  double      first, last;
  TopoDS_Edge basisEdge;
  while (i <= newEdges.Length())
  {
    const TopoDS_Edge& currentEdge = TopoDS::Edge(newEdges.Value(i));
    if (IsIssuedFrom(currentEdge, refEdgesMap, basisEdge))
      history.Bind(basisEdge, currentEdge);
    else
    {
      // this edge is a chamfer or a fillet
      //  syntaxe invalide sur NT
      //      const occ::handle<Geom_Curve>& curve =
      //	BRep_Tool::Curve(currentEdge, loc, first, last);
      occ::handle<Geom_Curve> curve = BRep_Tool::Curve(currentEdge, loc, first, last);
      if (curve->IsKind(STANDARD_TYPE(Geom_Circle)))
      {
        fillets.Append(currentEdge);
      }
      else if (curve->IsKind(STANDARD_TYPE(Geom_Line)))
      {
        chamfers.Append(currentEdge);
      }
      else if (curve->IsKind(STANDARD_TYPE(Geom_BSplineCurve)))
      {
        // B-spline fillet (from C2/C3 continuity)
        fillets.Append(currentEdge);
      }
      else
      {
        status = ChFi2d_InitialisationError;
        return;
      } // else ...
    } // this edge is ...
    i++;
  } // while ...
} // Init

//=======================================================================
// function : IsIssuedFrom
// purpose  : Search in <Map> if <E> has a parent edge. If a parent has
//           been find, this edge is returned in <BasisEdge>, else <E> is
//           returned in <BasisEdge>.
//=======================================================================
bool IsIssuedFrom(const TopoDS_Edge&                                                   E,
                  const NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher>& Map,
                  TopoDS_Edge&                                                         BasisEdge)
{
  TopLoc_Location loc1, loc2;
  double          f1, L1, f2, L2;
  //  syntaxe invalide sur NT
  //  const occ::handle<Geom_Curve>& c1 =
  //    BRep_Tool::Curve(E, loc1, f1, L1);
  occ::handle<Geom_Curve> c1 = BRep_Tool::Curve(E, loc1, f1, L1);

  for (int i = 1; i <= Map.Extent(); i++)
  {
    const TopoDS_Edge& currentEdge = TopoDS::Edge(Map.FindKey(i));
    //  syntaxe invalide sur NT
    //    const occ::handle<Geom_Curve>& c2 =
    //      BRep_Tool::Curve(currentEdge, loc2, f2, L2);
    occ::handle<Geom_Curve> c2 = BRep_Tool::Curve(currentEdge, loc2, f2, L2);
    if (c1 == c2
        && (((f1 > f2 && f1 < L2) || (L1 > f2 && L1 < L2))
            || ((f1 > L2 && f1 < f2) || (L1 > L2 && L1 < f2))))
    {
      BasisEdge = currentEdge;
      BasisEdge.Orientation(E.Orientation());
      return true;
    } //  if (c1 == c2
  } // for (int i ...

  return false;
} // IsIssuedFrom

//=================================================================================================

TopoDS_Edge ChFi2d_Builder::AddFillet(const TopoDS_Vertex& V, const double Radius)
{
  TopoDS_Edge adjEdge1, adjEdge2, basisEdge1, basisEdge2;
  TopoDS_Edge adjEdge1Mod, adjEdge2Mod, fillet;
  status = ChFi2d::FindConnectedEdges(newFace, V, adjEdge1, adjEdge2);
  if (status == ChFi2d_ConnexionError)
    return fillet;

  if (IsAFillet(adjEdge1) || IsAChamfer(adjEdge1) || IsAFillet(adjEdge2) || IsAChamfer(adjEdge2))
  {
    status = ChFi2d_NotAuthorized;
    return fillet;
  } //  if (IsAFillet ...

  if (!IsLineOrCircle(adjEdge1, newFace) || !IsLineOrCircle(adjEdge2, newFace))
  {
    status = ChFi2d_NotAuthorized;
    return fillet;
  } //  if (!IsLineOrCircle ...

  ComputeFillet(V, adjEdge1, adjEdge2, Radius, adjEdge1Mod, adjEdge2Mod, fillet);
  if (status == ChFi2d_IsDone || status == ChFi2d_FirstEdgeDegenerated
      || status == ChFi2d_LastEdgeDegenerated || status == ChFi2d_BothEdgesDegenerated)
  {
    BuildNewWire(adjEdge1, adjEdge2, adjEdge1Mod, fillet, adjEdge2Mod);
    basisEdge1 = BasisEdge(adjEdge1);
    basisEdge2 = BasisEdge(adjEdge2);
    UpDateHistory(basisEdge1, basisEdge2, adjEdge1Mod, adjEdge2Mod, fillet, 1);
    status = ChFi2d_IsDone;
    return TopoDS::Edge(fillets.Value(fillets.Length()));
  }
  return fillet;
} // AddFillet

//=================================================================================================

TopoDS_Edge ChFi2d_Builder::ModifyFillet(const TopoDS_Edge& Fillet, const double Radius)
{
  TopoDS_Vertex aVertex = RemoveFillet(Fillet);
  TopoDS_Edge   aFillet = AddFillet(aVertex, Radius);
  return aFillet;
} // ModifyFillet

//=================================================================================================

TopoDS_Vertex ChFi2d_Builder::RemoveFillet(const TopoDS_Edge& Fillet)
{
  TopoDS_Vertex commonVertex;
  int           i      = 1;
  int           IsFind = false;
  while (i <= fillets.Length())
  {
    const TopoDS_Edge& aFillet = TopoDS::Edge(fillets.Value(i));
    if (aFillet.IsSame(Fillet))
    {
      fillets.Remove(i);
      IsFind = true;
      break;
    }
    i++;
  }
  if (!IsFind)
    return commonVertex;

  TopoDS_Vertex firstVertex, lastVertex;
  TopExp::Vertices(Fillet, firstVertex, lastVertex);

  TopoDS_Edge adjEdge1, adjEdge2;
  status = ChFi2d::FindConnectedEdges(newFace, firstVertex, adjEdge1, adjEdge2);
  if (status == ChFi2d_ConnexionError)
    return commonVertex;

  TopoDS_Edge basisEdge1, basisEdge2, E1, E2;
  // E1 and E2 are the adjacent edges to Fillet

  if (adjEdge1.IsSame(Fillet))
    E1 = adjEdge2;
  else
    E1 = adjEdge1;
  basisEdge1 = BasisEdge(E1);
  status     = ChFi2d::FindConnectedEdges(newFace, lastVertex, adjEdge1, adjEdge2);
  if (status == ChFi2d_ConnexionError)
    return commonVertex;
  if (adjEdge1.IsSame(Fillet))
    E2 = adjEdge2;
  else
    E2 = adjEdge1;
  basisEdge2 = BasisEdge(E2);
  TopoDS_Vertex connectionE1Fillet, connectionE2Fillet;
  bool          hasConnection = ChFi2d::CommonVertex(basisEdge1, basisEdge2, commonVertex);
  if (!hasConnection)
  {
    status = ChFi2d_ConnexionError;
    return commonVertex;
  }
  hasConnection = ChFi2d::CommonVertex(E1, Fillet, connectionE1Fillet);
  if (!hasConnection)
  {
    status = ChFi2d_ConnexionError;
    return commonVertex;
  }
  hasConnection = ChFi2d::CommonVertex(E2, Fillet, connectionE2Fillet);
  if (!hasConnection)
  {
    status = ChFi2d_ConnexionError;
    return commonVertex;
  }

  // rebuild edges on wire
  TopoDS_Edge      newEdge1, newEdge2;
  TopoDS_Vertex    v, v1, v2;
  BRepLib_MakeEdge makeEdge;
  TopLoc_Location  loc;
  double           first, last;

  TopExp::Vertices(E1, firstVertex, lastVertex);
  TopExp::Vertices(basisEdge1, v1, v2);
  if (v1.IsSame(commonVertex))
    v = v2;
  else
    v = v1;

  if (firstVertex.IsSame(v) || lastVertex.IsSame(v))
    // It means the edge support only one fillet. In this case
    // the new edge must be the basis edge.
    newEdge1 = basisEdge1;
  else
  {
    // It means the edge support one fillet on each end.
    if (firstVertex.IsSame(connectionE1Fillet))
    {
      //  syntaxe invalide sur NT
      //      const occ::handle<Geom_Curve>& curve =
      //	BRep_Tool::Curve(E1, loc, first, last);
      occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E1, loc, first, last);
      makeEdge.Init(curve, commonVertex, lastVertex);
      newEdge1 = makeEdge.Edge();
      newEdge1.Orientation(E1.Orientation());
      newEdge1.Location(E1.Location());
    } // if (firstVertex ...
    else if (lastVertex.IsSame(connectionE1Fillet))
    {
      //  syntax wrong on NT
      //      const occ::handle<Geom_Curve>& curve =
      //	BRep_Tool::Curve(E1, loc, first, last);
      occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E1, loc, first, last);
      makeEdge.Init(curve, firstVertex, commonVertex);
      newEdge1 = makeEdge.Edge();
      newEdge1.Orientation(E1.Orientation());
      newEdge1.Location(E1.Location());
    } // else if (lastVertex ...
  } // else ...

  TopExp::Vertices(basisEdge2, v1, v2);
  if (v1.IsSame(commonVertex))
    v = v2;
  else
    v = v1;

  TopExp::Vertices(E2, firstVertex, lastVertex);
  if (firstVertex.IsSame(v) || lastVertex.IsSame(v))
    // It means the edge support only one fillet. In this case
    // the new edge must be the basis edge.
    newEdge2 = basisEdge2;
  else
  {
    // It means the edge support one fillet on each end.
    if (firstVertex.IsSame(connectionE2Fillet))
    {
      //  syntax wrong on NT
      //      const occ::handle<Geom_Curve>& curve =
      //	BRep_Tool::Curve(E2, loc, first, last);
      occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E2, loc, first, last);
      makeEdge.Init(curve, commonVertex, lastVertex);
      newEdge2 = makeEdge.Edge();
      newEdge2.Orientation(E2.Orientation());
      newEdge2.Location(E2.Location());
    } // if (firstVertex ...
    else if (lastVertex.IsSame(connectionE2Fillet))
    {
      //  syntax wrong on NT
      //      const occ::handle<Geom_Curve>& curve =
      //	BRep_Tool::Curve(E2, loc, first, last);
      occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E2, loc, first, last);
      makeEdge.Init(curve, firstVertex, commonVertex);
      newEdge2 = makeEdge.Edge();
      newEdge2.Orientation(E2.Orientation());
      newEdge2.Location(E2.Location());
    } // else if (lastVertex ...
  } // else ...

  // rebuild the newFace
  TopExp_Explorer Ex(newFace, TopAbs_EDGE);
  TopoDS_Wire     newWire;

  BRep_Builder B;
  B.MakeWire(newWire);

  while (Ex.More())
  {
    const TopoDS_Edge& theEdge = TopoDS::Edge(Ex.Current());
    if (!theEdge.IsSame(E1) && !theEdge.IsSame(E2) && !theEdge.IsSame(Fillet))
      B.Add(newWire, theEdge);
    else
    {
      if (theEdge == E1)
        B.Add(newWire, newEdge1);
      else if (theEdge == E2)
        B.Add(newWire, newEdge2);
    } // else
    Ex.Next();
  } // while ...
  BRepAdaptor_Surface Adaptor3dSurface(refFace);
  BRepLib_MakeFace    mFace(Adaptor3dSurface.Plane(), newWire);
  newFace.Nullify();
  newFace = mFace;

  UpDateHistory(basisEdge1, basisEdge2, newEdge1, newEdge2);

  return commonVertex;
} // RemoveFillet

//=================================================================================================

void ChFi2d_Builder::ComputeFillet(const TopoDS_Vertex& V,
                                   const TopoDS_Edge&   E1,
                                   const TopoDS_Edge&   E2,
                                   const double         Radius,
                                   TopoDS_Edge&         TrimE1,
                                   TopoDS_Edge&         TrimE2,
                                   TopoDS_Edge&         Fillet)
{
  TopoDS_Vertex newExtr1, newExtr2;
  bool          Degen1, Degen2;
  Fillet = BuildFilletEdge(V, E1, E2, Radius, newExtr1, newExtr2);
  if (status != ChFi2d_IsDone)
    return;
  TrimE1 = BuildNewEdge(E1, V, newExtr1, Degen1);
  TrimE2 = BuildNewEdge(E2, V, newExtr2, Degen2);
  if (Degen1 && Degen2)
    status = ChFi2d_BothEdgesDegenerated;
  if (Degen1 && !Degen2)
    status = ChFi2d_FirstEdgeDegenerated;
  if (!Degen1 && Degen2)
    status = ChFi2d_LastEdgeDegenerated;
} // ComputeFillet

//=================================================================================================

void ChFi2d_Builder::BuildNewWire(const TopoDS_Edge& OldE1,
                                  const TopoDS_Edge& OldE2,
                                  const TopoDS_Edge& E1,
                                  const TopoDS_Edge& Fillet,
                                  const TopoDS_Edge& E2)
{

  bool aClosedStatus = true;

  TopExp_Explorer Ex(refFace, TopAbs_WIRE);
  while (Ex.More())
  {
    const TopoDS_Wire& aWire = TopoDS::Wire(Ex.Current());
    aClosedStatus            = aWire.Closed();
    break;
  }

  bool filletIsAdded = false;

  Ex.Init(newFace, TopAbs_EDGE);
  TopoDS_Wire  newWire;
  BRep_Builder B;
  B.MakeWire(newWire);

  while (Ex.More())
  {
    const TopoDS_Edge& theEdge = TopoDS::Edge(Ex.Current());
    if (!theEdge.IsSame(OldE1) && !theEdge.IsSame(OldE2))
    {
      B.Add(newWire, theEdge);
    }
    else
    {
      if (theEdge == OldE1)
      {
        if (status != ChFi2d_FirstEdgeDegenerated && status != ChFi2d_BothEdgesDegenerated)
        {
          B.Add(newWire, E1);
        }
        if (!filletIsAdded)
        {
          B.Add(newWire, Fillet);
          filletIsAdded = true;
        } // if ( !filletIsAdded ...
      } // if (theEdge == ...
      else
      {
        if (status != ChFi2d_LastEdgeDegenerated && status != ChFi2d_BothEdgesDegenerated)
        {
          B.Add(newWire, E2);
        }
        if (!filletIsAdded)
        {
          B.Add(newWire, Fillet);
          filletIsAdded = true;
        } // if ( !filletIsAdded ...
      } // else ...
    } // else ...
    Ex.Next();
  } // while ...

  newWire.Closed(aClosedStatus);
  BRepAdaptor_Surface Adaptor3dSurface(refFace);
  BRepLib_MakeFace    mFace(Adaptor3dSurface.Plane(), newWire);
  newFace = mFace;

} // BuildNewWire

//=================================================================================================

TopoDS_Edge ChFi2d_Builder::BuildNewEdge(const TopoDS_Edge&   E1,
                                         const TopoDS_Vertex& OldExtr,
                                         const TopoDS_Vertex& NewExtr) const
{
  BRepLib_MakeEdge makeEdge;
  TopLoc_Location  loc;
  double           first, last;
  TopoDS_Vertex    firstVertex, lastVertex;
  TopExp::Vertices(E1, firstVertex, lastVertex);
  //  syntaxe invalide sur NT
  //      const occ::handle<Geom_Curve>& curve =
  //	BRep_Tool::Curve(E1, first, last);
  occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E1, first, last);
  if (firstVertex.IsSame(OldExtr))
    makeEdge.Init(curve, NewExtr, lastVertex);
  else
    makeEdge.Init(curve, firstVertex, NewExtr);
  TopoDS_Edge anEdge = makeEdge;
  anEdge.Orientation(E1.Orientation());
  //  anEdge.Location(E1.Location());
  return anEdge;
}

//=======================================================================
// function : BuildNewEdge
// purpose  : special flag if the new edge is degenerated
//=======================================================================

TopoDS_Edge ChFi2d_Builder::BuildNewEdge(const TopoDS_Edge&   E1,
                                         const TopoDS_Vertex& OldExtr,
                                         const TopoDS_Vertex& NewExtr,
                                         bool&                IsDegenerated) const
{
  BRepLib_MakeEdge makeEdge;
  TopLoc_Location  loc;
  double           first, last;
  IsDegenerated = false;
  TopoDS_Vertex firstVertex, lastVertex;
  TopExp::Vertices(E1, firstVertex, lastVertex);
  gp_Pnt Pnew         = BRep_Tool::Pnt(NewExtr);
  bool   PonctualEdge = false;
  double Tol          = Precision::Confusion();
  //  syntax wrong on NT
  //      const occ::handle<Geom_Curve>& curve =
  //	BRep_Tool::Curve(E1, first, last);
  occ::handle<Geom_Curve> curve = BRep_Tool::Curve(E1, first, last);
  if (firstVertex.IsSame(OldExtr))
  {
    makeEdge.Init(curve, NewExtr, lastVertex);
    gp_Pnt PV    = BRep_Tool::Pnt(lastVertex);
    PonctualEdge = (Pnew.Distance(PV) < Tol);
  }
  else
  {
    makeEdge.Init(curve, firstVertex, NewExtr);
    gp_Pnt PV    = BRep_Tool::Pnt(firstVertex);
    PonctualEdge = (Pnew.Distance(PV) < Tol);
  }
  TopoDS_Edge       anEdge;
  BRepLib_EdgeError error = makeEdge.Error();
  if (error == BRepLib_LineThroughIdenticPoints || PonctualEdge)
  {
    IsDegenerated = true;
    anEdge        = E1;
  }
  else
  {
    anEdge = makeEdge;
    anEdge.Orientation(E1.Orientation());
    //    anEdge.Location(E1.Location());
  }
  return anEdge;
}

//=================================================================================================

void ChFi2d_Builder::UpDateHistory(const TopoDS_Edge& E1,
                                   const TopoDS_Edge& E2,
                                   const TopoDS_Edge& TrimE1,
                                   const TopoDS_Edge& TrimE2,
                                   const TopoDS_Edge& NewEdge,
                                   const int          Id)
{
  if (Id == 1) // the new edge is a fillet
  {
    fillets.Append(NewEdge);
  }
  else // the new edge is a chamfer
  {
    chamfers.Append(NewEdge);
  }

  history.UnBind(E1);
  if (status != ChFi2d_FirstEdgeDegenerated && status != ChFi2d_BothEdgesDegenerated)
  {
    if (!E1.IsSame(TrimE1))
    {
      history.Bind(E1, TrimE1);
    }
  }
  history.UnBind(E2);
  if (status != ChFi2d_LastEdgeDegenerated && status != ChFi2d_BothEdgesDegenerated)
  {
    if (!E2.IsSame(TrimE2))
    {
      history.Bind(E2, TrimE2);
    }
  }
} // UpDateHistory

//=================================================================================================

void ChFi2d_Builder::UpDateHistory(const TopoDS_Edge& E1,
                                   const TopoDS_Edge& E2,
                                   const TopoDS_Edge& TrimE1,
                                   const TopoDS_Edge& TrimE2)
{

  if (history.IsBound(E1))
    history.UnBind(E1);
  if (!E1.IsSame(TrimE1))
    history.Bind(E1, TrimE1);
  if (history.IsBound(E2))
    history.UnBind(E2);
  if (!E2.IsSame(TrimE2))
    history.Bind(E2, TrimE2);
} // UpDateHistory

//=================================================================================================

const TopoDS_Edge& ChFi2d_Builder::BasisEdge(const TopoDS_Edge& E) const
{
  NCollection_DataMap<TopoDS_Shape, TopoDS_Shape, TopTools_ShapeMapHasher>::Iterator iterator(
    history);
  TopoDS_Edge anEdge;
  while (iterator.More())
  {
    anEdge = TopoDS::Edge(iterator.Value());
    if (anEdge.IsSame(E))
    {
      const TopoDS_Edge& anotherEdge = TopoDS::Edge(iterator.Key());
      return anotherEdge;
    } // if (anEdge.IsSame ...
    iterator.Next();
  } // while (Iterator.More ...
  return E;
} // BasisEdge

//=================================================================================================

TopoDS_Edge ChFi2d_Builder::BuildFilletEdge(const TopoDS_Vertex& V,
                                            const TopoDS_Edge&   AdjEdge1,
                                            const TopoDS_Edge&   AdjEdge2,
                                            const double         Radius,
                                            TopoDS_Vertex&       NewExtr1,
                                            TopoDS_Vertex&       NewExtr2)
{
  TopoDS_Edge E1, E2;
  E1               = AdjEdge1;
  E2               = AdjEdge2;
  TopoDS_Vertex V1 = TopExp::FirstVertex(E1);
  TopoDS_Vertex V2 = TopExp::LastVertex(E1);
  TopoDS_Vertex V3 = TopExp::FirstVertex(E2);
  TopoDS_Vertex V4 = TopExp::LastVertex(E2);

  //========================================================================
  //    The first arc is found.                                        +
  //========================================================================

  TopAbs_Orientation O1;
  TopAbs_Orientation OE1;
  OE1 = E1.Orientation();
  E1.Orientation(TopAbs_FORWARD);
  E2.Orientation(TopAbs_FORWARD);
  TopoDS_Shape aLocalShape = E1.EmptyCopied();
  TopoDS_Edge  Ebid1       = TopoDS::Edge(aLocalShape);
  aLocalShape              = E2.EmptyCopied();
  TopoDS_Edge Ebid2        = TopoDS::Edge(aLocalShape);
  //  TopoDS_Edge Ebid1 = TopoDS::Edge(E1.EmptyCopied());
  //  TopoDS_Edge Ebid2 = TopoDS::Edge(E2.EmptyCopied());
  double param1, param2, param3, param4;

  //========================================================================
  //    Save non-modified parts of edges concerned.      +
  //========================================================================

  if (V1.IsSame(V))
  {
    param1 = BRep_Tool::Parameter(V1, E1);
    param2 = BRep_Tool::Parameter(V2, E1);
    O1     = V2.Orientation();
  }
  else
  {
    param1 = BRep_Tool::Parameter(V2, E1);
    param2 = BRep_Tool::Parameter(V1, E1);
    O1     = V1.Orientation();
  }
  if (V3.IsSame(V))
  {
    param3 = BRep_Tool::Parameter(V3, E2);
    param4 = BRep_Tool::Parameter(V4, E2);
  }
  else
  {
    param3 = BRep_Tool::Parameter(V4, E2);
    param4 = BRep_Tool::Parameter(V3, E2);
  }

  //========================================================================
  //    Restore geometric supports.                            +
  //========================================================================

  occ::handle<Geom2d_Curve> C1, C2;
  double                    ufirst1, ulast1, ufirst2, ulast2, U1, U2, PU1, PU2, Vv1, Vv2;
  double                    PPU1, PPU2;
  C1 = BRep_Tool::CurveOnSurface(E1, newFace, ufirst1, ulast1);
  C2 = BRep_Tool::CurveOnSurface(E2, newFace, ufirst2, ulast2);

  //========================================================================
  //   Determination of the face for fillet.                                +
  //========================================================================

  gp_Pnt2d p;
  gp_Vec2d Ve1, Ve2;
  gp_Vec2d Ve3, Ve4;
  bool     Sens1, Sens2;

  occ::handle<Geom2d_Curve>        basisC1, basisC2;
  occ::handle<Geom2d_TrimmedCurve> T1 = occ::down_cast<Geom2d_TrimmedCurve>(C1);
  if (!T1.IsNull())
    basisC1 = T1->BasisCurve();
  else
    basisC1 = C1;
  occ::handle<Geom2d_TrimmedCurve> T2 = occ::down_cast<Geom2d_TrimmedCurve>(C2);
  if (!T2.IsNull())
    basisC2 = T2->BasisCurve();
  else
    basisC2 = C2;

  if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
  {
    occ::handle<Geom2d_Circle> CC1 = occ::down_cast<Geom2d_Circle>(basisC1);
    ElCLib::D1(param1, CC1->Circ2d(), p, Ve1);
    Sens1 = (CC1->Circ2d()).IsDirect();
  } // if (C1->DynamicType() ...
  else
  {
    occ::handle<Geom2d_Line> CC1 = occ::down_cast<Geom2d_Line>(basisC1);
    ElCLib::D1(param1, CC1->Lin2d(), p, Ve1);
    Sens1 = true;
  } // else ...
  if (basisC2->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
  {
    occ::handle<Geom2d_Circle> CC2 = occ::down_cast<Geom2d_Circle>(basisC2);
    ElCLib::D1(param3, CC2->Circ2d(), p, Ve2);
    Sens2 = (CC2->Circ2d()).IsDirect();
  } // if (C2->DynamicType() ...
  else
  {
    occ::handle<Geom2d_Line> CC2 = occ::down_cast<Geom2d_Line>(basisC2);
    ElCLib::D1(param3, CC2->Lin2d(), p, Ve2);
    Sens2 = true;
  } // else ...

  TopoDS_Edge filletEdge;

  double cross = Ve1.Crossed(Ve2);
  Ve3          = Ve1;
  Ve4          = Ve2;

  // processing of tangency or downcast point
  if (Ve1.IsParallel(Ve2, Precision::Angular()))
  {
    // Ve1 and Ve2 are parallel : cross at 0
    cross = 0.;
    if (param1 < param2)
    {
      Ve3 = -Ve1;
    }
    if (param3 > param4)
    {
      Ve4 = -Ve2;
    }

    if (!Ve4.IsOpposite(Ve3, Precision::Angular()))
    {
      // There is a true tangency point and the calculation is stopped
      status = ChFi2d_TangencyError;
      return filletEdge;
    }
    // Otherwise this is a downcast point, and the calculation is continued
  }

  GccEnt_Position Qual1, Qual2;
  if (cross < 0.)
  {
    if (param3 > param4)
    {
      if (Sens1)
      {
        Qual1 = GccEnt_enclosed;
      }
      else
      {
        Qual1 = GccEnt_outside;
      }
    }
    else
    {
      if (Sens1)
      {
        Qual1 = GccEnt_outside;
      }
      else
      {
        Qual1 = GccEnt_enclosed;
      }
    }
    if (param1 > param2)
    {
      if (Sens2)
        Qual2 = GccEnt_outside;
      else
        Qual2 = GccEnt_enclosed;
    }
    else
    {
      if (Sens2)
        Qual2 = GccEnt_enclosed;
      else
        Qual2 = GccEnt_outside;
    }
  } // if (cross < 0 ...
  else
  {
    if (param3 > param4)
    {
      if (Sens1)
        Qual1 = GccEnt_outside;
      else
        Qual1 = GccEnt_enclosed;
    }
    else
    {
      if (Sens1)
        Qual1 = GccEnt_enclosed;
      else
        Qual1 = GccEnt_outside;
    }
    if (param1 > param2)
    {
      if (Sens2)
        Qual2 = GccEnt_enclosed;
      else
        Qual2 = GccEnt_outside;
    }
    else
    {
      if (Sens2)
        Qual2 = GccEnt_outside;
      else
        Qual2 = GccEnt_enclosed;
    }
  } // else ...

  double                  Tol = Precision::Confusion();
  Geom2dGcc_Circ2d2TanRad Fillet(Geom2dGcc_QualifiedCurve(basisC1, Qual1),
                                 Geom2dGcc_QualifiedCurve(basisC2, Qual2),
                                 Radius,
                                 Tol);
  if (!Fillet.IsDone() || Fillet.NbSolutions() == 0)
  {
    status = ChFi2d_ComputationError;
    return filletEdge;
  }
  else if (Fillet.NbSolutions() >= 1)
  {
    status               = ChFi2d_IsDone;
    int           numsol = 1;
    int           nsol   = 1;
    TopoDS_Vertex Vertex1, Vertex2;
    gp_Pnt2d      Ptg1, Ptg2;
    double        dist;
    double        dist1  = 1.e40;
    bool          inside = false;
    while (nsol <= Fillet.NbSolutions())
    {
      Fillet.Tangency1(nsol, PU1, PU2, Ptg1);
      dist = Ptg1.Distance(p);
      if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Line))
      {
        inside = (PU2 < param1 && PU2 > param2) || (PU2 < param2 && PU2 > param1);
        if (inside && dist < dist1)
        {
          numsol = nsol;
          dist1  = dist;
        } // if ((((inside && ...
      } // if (C1->DynamicType( ...
      else
      {
        Fillet.Tangency2(nsol, PPU1, PPU2, Ptg2);
        dist   = Ptg2.Distance(p);
        inside = (PPU2 < param3 && PPU2 > param4) || (PPU2 < param4 && PPU2 > param3);
        //  case of arc of circle passing on the sewing
        if ((basisC2->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
            && ((2 * M_PI < param3 && 2 * M_PI > param4)
                || (2 * M_PI < param4 && 2 * M_PI > param3)))
        {
          //  cas param3<param4
          inside = (param3 < PPU2 && PPU2 < 2 * M_PI) || (0 <= PPU2 && PPU2 < param4 - 2 * M_PI);
          //  cas param4<param3
          inside =
            inside || (param4 < PPU2 && PPU2 < 2 * M_PI) || (0 <= PPU2 && PPU2 < param3 - 2 * M_PI);
        }
        if (inside && dist < dist1)
        {
          numsol = nsol;
          dist1  = dist;
        } // if ((((param3 ...
      } // else ...
      nsol++;
    } // while (nsol ...
    gp_Circ2d                  cir(Fillet.ThisSolution(numsol));
    occ::handle<Geom2d_Circle> circle = new Geom2d_Circle(cir);

    BRep_Builder            B;
    BRepAdaptor_Surface     Adaptor3dSurface(refFace);
    occ::handle<Geom_Plane> refSurf = new Geom_Plane(Adaptor3dSurface.Plane());
    Fillet.Tangency1(numsol, U1, U2, Ptg1);
    Fillet.Tangency2(numsol, Vv1, Vv2, Ptg2);

    // check the validity of parameters
    //// modified by jgv, 08.08.2011 for bug 0022695 ////
    // inside = (U2<param1 && U2>param2) || (U2<param2 && U2>param1);
    inside = (U2 < param1 && U2 >= param2) || (U2 <= param2 && U2 > param1);
    /////////////////////////////////////////////////////
    if ((basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
        && ((2 * M_PI < param1 && 2 * M_PI > param2) || (2 * M_PI < param2 && 2 * M_PI > param1)))
    {
      // arc of circle containing the circle origin
      //  case param1<param2
      inside = (param1 < U2 && U2 < 2 * M_PI) || (0 <= U2 && U2 < param2 - 2 * M_PI);
      //  case param2<param1
      inside = inside || (param2 < U2 && U2 < 2 * M_PI) || (0 <= U2 && U2 < param1 - 2 * M_PI);
    }
    if (!inside)
    {
      status = ChFi2d_ComputationError;
      return filletEdge;
    }

    //// modified by jgv, 08.08.2011 for bug 0022695 ////
    // inside = (Vv2<param3 && Vv2>param4) || (Vv2<param4 && Vv2>param3);
    inside = (Vv2 < param3 && Vv2 >= param4) || (Vv2 <= param4 && Vv2 > param3);
    /////////////////////////////////////////////////////
    if ((basisC2->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
        && ((2 * M_PI < param3 && 2 * M_PI > param4) || (2 * M_PI < param4 && 2 * M_PI > param3)))
    {
      // arc of circle containing the circle origin
      //  cas param3<param4
      inside = (param3 < Vv2 && Vv2 < 2 * M_PI) || (0 <= Vv2 && Vv2 < param4 - 2 * M_PI);
      //  cas param4<param3
      inside = inside || (param4 < Vv2 && Vv2 < 2 * M_PI) || (0 <= Vv2 && Vv2 < param3 - 2 * M_PI);
    }
    if (!inside)
    {
      status = ChFi2d_ComputationError;
      return filletEdge;
    }

    gp_Pnt p1 = Adaptor3dSurface.Value(Ptg1.X(), Ptg1.Y());
    gp_Pnt p2 = Adaptor3dSurface.Value(Ptg2.X(), Ptg2.Y());
    B.MakeVertex(Vertex1, p1, Tol);
    NewExtr1 = Vertex1;
    if (std::abs(U2 - ufirst1) <= Precision::PConfusion())
    {
      NewExtr1 = V1;
    }
    if (std::abs(U2 - ulast1) <= Precision::PConfusion())
    {
      NewExtr1 = V2;
    }

    B.MakeVertex(Vertex2, p2, Tol);
    NewExtr2 = Vertex2;
    if (std::abs(Vv2 - ufirst2) <= Precision::PConfusion())
    {
      NewExtr2 = V3;
    }
    if (std::abs(Vv2 - ulast2) <= Precision::PConfusion())
    {
      NewExtr2 = V4;
    }

    //=======================================================================
    //   Construct fillet edge (B-spline for C2/C3, circular arc for C1)
    //=======================================================================

    // Compute edge tangent vec1 and Sense flag (shared by both branches)
    gp_Pnt   Pntbid;
    gp_Pnt2d sommet;
    Pntbid = BRep_Tool::Pnt(V);
    sommet = gp_Pnt2d(Pntbid.X(), Pntbid.Y());

    gp_Pnt   pntBid;
    gp_Pnt2d somBid;
    if (V1.IsSame(V))
    {
      pntBid = BRep_Tool::Pnt(V2);
      somBid = gp_Pnt2d(pntBid.X(), pntBid.Y());
    }
    else
    {
      pntBid = BRep_Tool::Pnt(V1);
      somBid = gp_Pnt2d(pntBid.X(), pntBid.Y());
    }

    gp_Vec2d vec;
    ElCLib::D1(U1, cir, Ptg1, vec);

    gp_Vec2d vec1;
    if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
    {
      occ::handle<Geom2d_Circle> CC1 = occ::down_cast<Geom2d_Circle>(basisC1);
      gp_Circ2d                  cir2d(CC1->Circ2d());
      double                     par = ElCLib::Parameter(cir2d, Ptg1);
      gp_Pnt2d                   Pd;
      ElCLib::D1(par, cir2d, Pd, vec1);
    }
    else if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Line))
    {
      occ::handle<Geom2d_Line> CC1 = occ::down_cast<Geom2d_Line>(basisC1);
      gp_Lin2d                 lin2d(CC1->Lin2d());
      double                   par = ElCLib::Parameter(lin2d, sommet);
      vec1                         = gp_Vec2d(sommet.X() - somBid.X(), sommet.Y() - somBid.Y());
      gp_Pnt2d Pd;
      ElCLib::D1(par, lin2d, Pd, vec1);
    }

    if (OE1 == TopAbs_REVERSED)
    {
      vec1.Reverse();
    }
    bool Sense = (vec1 * vec) > 0.;

    if (myContinuity >= GeomAbs_C2)
    {
      // B-spline fillet matching curvature (C2) or curvature derivative (C3)
      int hermiteOrder = (myContinuity >= GeomAbs_C3) ? 3 : 2;

      // Determine the arc direction from the O1/OE1 orientation logic
      // and the Sense flag, mirroring the circular arc case.
      // In the circular arc case, the "initial" construction is:
      //   Sense=true,  sameOri  => arc U1->Vv1, vertices NewExtr1->NewExtr2
      //   Sense=true,  diffOri  => arc Vv1->U1, vertices NewExtr2->NewExtr1
      //   Sense=false, sameOri  => arc Vv1->U1, vertices NewExtr2->NewExtr1
      //   Sense=false, diffOri  => arc U1->Vv1, vertices NewExtr1->NewExtr2
      bool sameOri = (O1 == TopAbs_FORWARD && OE1 == TopAbs_FORWARD)
                     || (O1 == TopAbs_REVERSED && OE1 == TopAbs_REVERSED);
      // arcForward: the B-spline should go from Ptg1 to Ptg2
      bool arcForward = (Sense == sameOri);

      // Arc length of reference circular fillet
      double arcAngle;
      if (arcForward)
      {
        // arc from U1 to Vv1 in positive direction
        arcAngle = Vv1 - U1;
        if (arcAngle < 0.0)
          arcAngle += 2.0 * M_PI;
      }
      else
      {
        // arc from Vv1 to U1 in positive direction
        arcAngle = U1 - Vv1;
        if (arcAngle < 0.0)
          arcAngle += 2.0 * M_PI;
      }
      double arcLen = Radius * arcAngle;

      // Tangent directions from the fillet circle at tangency points
      gp_Pnt2d Pd1, Pd2;
      gp_Vec2d cirTan1, cirTan2;
      ElCLib::D1(U1, cir, Pd1, cirTan1);
      ElCLib::D1(Vv1, cir, Pd2, cirTan2);

      // Set up tangent directions for the B-spline endpoints.
      // If arcForward: B-spline goes Ptg1->Ptg2, tangent at start = cirTan1
      // If !arcForward: B-spline goes Ptg2->Ptg1, tangent at start = -cirTan2
      gp_Vec2d T1dir, T2dir;
      gp_Pnt2d startPt, endPt;
      TopoDS_Vertex startVtx, endVtx;
      if (arcForward)
      {
        T1dir    = cirTan1;
        T2dir    = cirTan2;
        startPt  = Ptg1;
        endPt    = Ptg2;
        startVtx = NewExtr1;
        endVtx   = NewExtr2;
      }
      else
      {
        T1dir    = gp_Vec2d(-cirTan2.X(), -cirTan2.Y());
        T2dir    = gp_Vec2d(-cirTan1.X(), -cirTan1.Y());
        startPt  = Ptg2;
        endPt    = Ptg1;
        startVtx = NewExtr2;
        endVtx   = NewExtr1;
      }

      // Normalize tangent directions
      T1dir.Normalize();
      T2dir.Normalize();

      // Unit normals (90-degree left rotation of tangent)
      gp_Vec2d N1dir(-T1dir.Y(), T1dir.X());
      gp_Vec2d N2dir(-T2dir.Y(), T2dir.X());

      // Compute signed curvature of a circular edge at a tangent point,
      // relative to the B-spline traversal direction Tdir.
      // The intrinsic signed curvature (IsDirect ? 1/r : -1/r) is for the
      // circle's positive parameter direction. If the B-spline traverses
      // opposite to that direction, the sign must be flipped.
      auto circleKappa = [](const occ::handle<Geom2d_Circle>& theCircle,
                            const gp_Pnt2d&                   theTangentPt,
                            const gp_Vec2d&                   theBSplineDir) -> double {
        double    r     = theCircle->Radius();
        gp_Circ2d cir2d = theCircle->Circ2d();
        double    par   = ElCLib::Parameter(cir2d, theTangentPt);
        gp_Pnt2d  Pd;
        gp_Vec2d  edgeTan;
        ElCLib::D1(par, cir2d, Pd, edgeTan);
        double kappa = cir2d.IsDirect() ? 1.0 / r : -1.0 / r;
        if (edgeTan.Dot(theBSplineDir) < 0.0)
          kappa = -kappa;
        return kappa;
      };

      // Compute signed curvature and its derivative for each endpoint
      double kappa1 = 0.0, dkappa1 = 0.0;
      double kappa2 = 0.0, dkappa2 = 0.0;

      if (arcForward)
      {
        // start = edge1 at Ptg1, end = edge2 at Ptg2
        if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
          kappa1 = circleKappa(occ::down_cast<Geom2d_Circle>(basisC1), Ptg1, T1dir);
        if (basisC2->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
          kappa2 = circleKappa(occ::down_cast<Geom2d_Circle>(basisC2), Ptg2, T2dir);
      }
      else
      {
        // start = edge2 at Ptg2, end = edge1 at Ptg1
        if (basisC2->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
          kappa1 = circleKappa(occ::down_cast<Geom2d_Circle>(basisC2), Ptg2, T1dir);
        if (basisC1->DynamicType() == STANDARD_TYPE(Geom2d_Circle))
          kappa2 = circleKappa(occ::down_cast<Geom2d_Circle>(basisC1), Ptg1, T2dir);
      }

      // Build Hermite constraint matrices
      // FirstConstr(dim, order) and LastConstr(dim, order)
      // dim: 1=x, 2=y; order: 0=position, 1=first deriv, 2=second deriv, 3=third deriv
      NCollection_Array2<double> FirstConstr(1, 2, 0, hermiteOrder);
      NCollection_Array2<double> LastConstr(1, 2, 0, hermiteOrder);

      // F(0) = startPt
      FirstConstr(1, 0) = startPt.X();
      FirstConstr(2, 0) = startPt.Y();
      // F'(0) = L * T1
      FirstConstr(1, 1) = arcLen * T1dir.X();
      FirstConstr(2, 1) = arcLen * T1dir.Y();
      // F''(0) = L^2 * kappa1 * N1
      double L2 = arcLen * arcLen;
      FirstConstr(1, 2) = L2 * kappa1 * N1dir.X();
      FirstConstr(2, 2) = L2 * kappa1 * N1dir.Y();

      // F(1) = endPt
      LastConstr(1, 0) = endPt.X();
      LastConstr(2, 0) = endPt.Y();
      // F'(1) = L * T2
      LastConstr(1, 1) = arcLen * T2dir.X();
      LastConstr(2, 1) = arcLen * T2dir.Y();
      // F''(1) = L^2 * kappa2 * N2
      LastConstr(1, 2) = L2 * kappa2 * N2dir.X();
      LastConstr(2, 2) = L2 * kappa2 * N2dir.Y();

      if (hermiteOrder >= 3)
      {
        // F'''(0) = L^3 * (kappa1' * N1 - kappa1^2 * T1)
        double L3 = L2 * arcLen;
        FirstConstr(1, 3) = L3 * (dkappa1 * N1dir.X() - kappa1 * kappa1 * T1dir.X());
        FirstConstr(2, 3) = L3 * (dkappa1 * N1dir.Y() - kappa1 * kappa1 * T1dir.Y());
        // F'''(1) = L^3 * (kappa2' * N2 - kappa2^2 * T2)
        LastConstr(1, 3) = L3 * (dkappa2 * N2dir.X() - kappa2 * kappa2 * T2dir.X());
        LastConstr(2, 3) = L3 * (dkappa2 * N2dir.Y() - kappa2 * kappa2 * T2dir.Y());
      }

      // Polynomial degree = 2 * (hermiteOrder + 1) - 1
      int degree  = 2 * hermiteOrder + 1; // 5 for C2, 7 for C3
      int nCoeffs = degree + 1;

      NCollection_Array1<double> Coefficients(0, 2 * nCoeffs - 1);
      bool ok = PLib::HermiteInterpolate(2, 0.0, 1.0, hermiteOrder, hermiteOrder,
                                         FirstConstr, LastConstr, Coefficients);
      if (!ok)
      {
        status = ChFi2d_ComputationError;
        return filletEdge;
      }

      // Convert power basis coefficients to Bezier poles
      NCollection_Array1<double> Poles(0, 2 * nCoeffs - 1);
      PLib::CoefficientsPoles(2, Coefficients, nullptr, Poles, nullptr);

      // Build poles array for Geom2d_BSplineCurve
      NCollection_Array1<gp_Pnt2d> bsPoles(1, nCoeffs);
      for (int i = 0; i < nCoeffs; i++)
        bsPoles(i + 1) = gp_Pnt2d(Poles(2 * i), Poles(2 * i + 1));

      // Bezier knot structure: two knots at 0 and 1 with full multiplicity
      NCollection_Array1<double> bsKnots(1, 2);
      bsKnots(1) = 0.0;
      bsKnots(2) = 1.0;
      NCollection_Array1<int> bsMults(1, 2);
      bsMults(1) = nCoeffs;
      bsMults(2) = nCoeffs;

      occ::handle<Geom2d_BSplineCurve> bspline =
        new Geom2d_BSplineCurve(bsPoles, bsKnots, bsMults, degree);

      filletEdge = BRepLib_MakeEdge(bspline, refSurf, startVtx, endVtx, 0.0, 1.0);

      if (!Sense)
      {
        TopAbs_Orientation S1 = filletEdge.Orientation();
        filletEdge.Orientation(S1 == TopAbs_FORWARD ? TopAbs_REVERSED : TopAbs_FORWARD);
      }
    }
    else
    {
    //=======================================================================
    //   Circular arc fillet (C1 case).
    //=======================================================================
    if (U1 > Vv1 && U1 > 2. * M_PI)
    {
      ElCLib::AdjustPeriodic(0., 2. * M_PI, Precision::Confusion(), U1, Vv1);
    } // if (U1 ...
    if ((O1 == TopAbs_FORWARD && OE1 == TopAbs_FORWARD)
        || (O1 == TopAbs_REVERSED && OE1 == TopAbs_REVERSED))
    {
      filletEdge = BRepLib_MakeEdge(circle, refSurf, NewExtr1, NewExtr2, U1, Vv1);
    } // if (O1 == ...
    else
    {
      filletEdge = BRepLib_MakeEdge(circle, refSurf, NewExtr2, NewExtr1, Vv1, U1);
    } // else ...
    if (!Sense)
    {
      TopAbs_Orientation S1 = filletEdge.Orientation();
      if ((O1 == TopAbs_FORWARD && OE1 == TopAbs_FORWARD)
          || (O1 == TopAbs_REVERSED && OE1 == TopAbs_REVERSED))
      {
        filletEdge = BRepLib_MakeEdge(circle, refSurf, NewExtr2, NewExtr1, Vv1, U1);
      }
      else
      {
        filletEdge = BRepLib_MakeEdge(circle, refSurf, NewExtr1, NewExtr2, U1, Vv1);
      }
      if (S1 == TopAbs_FORWARD)
      {
        filletEdge.Orientation(TopAbs_REVERSED);
      }
      else
      {
        filletEdge.Orientation(TopAbs_FORWARD);
      }
    } // if (!Sense
    } // else (C1 circular arc case)

  } //  else if

  BRepLib::BuildCurves3d(filletEdge);
  return filletEdge;
} // BuildFilletEdge

//=================================================================================================

bool ChFi2d_Builder::IsAFillet(const TopoDS_Edge& E) const
{
  int i = 1;
  while (i <= fillets.Length())
  {
    const TopoDS_Edge& currentEdge = TopoDS::Edge(fillets.Value(i));
    if (currentEdge.IsSame(E))
      return true;
    i++;
  }
  return false;
} // IsAFillet

//=================================================================================================

bool ChFi2d_Builder::IsAChamfer(const TopoDS_Edge& E) const
{
  int i = 1;
  while (i <= chamfers.Length())
  {
    const TopoDS_Edge& currentEdge = TopoDS::Edge(chamfers.Value(i));
    if (currentEdge.IsSame(E))
      return true;
    i++;
  }
  return false;
} // IsAChamfer

//=================================================================================================

bool IsLineOrCircle(const TopoDS_Edge& E, const TopoDS_Face& F)
{
  double          first, last;
  TopLoc_Location loc;
  //  syntaxe invalide sur NT
  //      const occ::handle<Geom2d_Curve>& C =
  //	BRep_Tool::CurveOnSurface(E,F,first,last);
  occ::handle<Geom2d_Curve>        C = BRep_Tool::CurveOnSurface(E, F, first, last);
  occ::handle<Geom2d_Curve>        basisC;
  occ::handle<Geom2d_TrimmedCurve> TC = occ::down_cast<Geom2d_TrimmedCurve>(C);
  if (!TC.IsNull())
    basisC = TC->BasisCurve();
  else
    basisC = C;

  return basisC->DynamicType() == STANDARD_TYPE(Geom2d_Circle)
         || basisC->DynamicType() == STANDARD_TYPE(Geom2d_Line); // else ...
} // IsLineOrCircle
