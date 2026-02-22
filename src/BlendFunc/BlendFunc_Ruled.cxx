// Created on: 1993-12-02
// Created by: Jacques GOUSSARD
// Copyright (c) 1993-1999 Matra Datavision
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

#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_Ruled.hxx>
#include <gp_Ax1.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>

BlendFunc_Ruled::BlendFunc_Ruled(const Handle(Adaptor3d_Surface)& S1,
                                 const Handle(Adaptor3d_Surface)& S2,
                                 const Handle(Adaptor3d_Curve)&   C)
    :

      surf1(S1),
      surf2(S2),
      curv(C),
      istangent(Standard_True),
      normtg(0.0),
      theD(0.0),
      distmin(RealLast())
{
}

Standard_Integer BlendFunc_Ruled::NbEquations() const
{
  return 4;
}

void BlendFunc_Ruled::Set(const Standard_Real Param)
{
  curv->D2(Param, ptgui, d1gui, d2gui);
  normtg    = d1gui.Magnitude();
  nplan     = d1gui.Normalized();
  theD      = -(nplan.XYZ().Dot(ptgui.XYZ()));
  istangent = Standard_True;
}

void BlendFunc_Ruled::Set(const Standard_Real, const Standard_Real)
{
  throw Standard_NotImplemented("BlendFunc_Ruled::Set");
}

void BlendFunc_Ruled::GetTolerance(math_Vector& Tolerance, const Standard_Real Tol) const
{
  Tolerance(1) = surf1->UResolution(Tol);
  Tolerance(2) = surf1->VResolution(Tol);
  Tolerance(3) = surf2->UResolution(Tol);
  Tolerance(4) = surf2->VResolution(Tol);
}

void BlendFunc_Ruled::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf1->FirstUParameter();
  InfBound(2) = surf1->FirstVParameter();
  InfBound(3) = surf2->FirstUParameter();
  InfBound(4) = surf2->FirstVParameter();
  SupBound(1) = surf1->LastUParameter();
  SupBound(2) = surf1->LastVParameter();
  SupBound(3) = surf2->LastUParameter();
  SupBound(4) = surf2->LastVParameter();

  for (Standard_Integer i = 1; i <= 4; i++)
  {
    if (!Precision::IsInfinite(InfBound(i)) && !Precision::IsInfinite(SupBound(i)))
    {
      const Standard_Real range = (SupBound(i) - InfBound(i));
      InfBound(i) -= range;
      SupBound(i) += range;
    }
  }
}

Standard_Boolean BlendFunc_Ruled::IsSolution(const math_Vector& Sol, const Standard_Real Tol)
{
  math_Vector valsol(1, 4), secmember(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);

  gp_Vec        dnplan, d1u1, d1v1, d1u2, d1v2, temp, ns, ncrossns;
  Standard_Real norm, ndotns, grosterme;

  Values(Sol, valsol, gradsol);
  if (Abs(valsol(1)) <= Tol && Abs(valsol(2)) <= Tol && Abs(valsol(3)) <= Tol
      && Abs(valsol(4)) <= Tol)
  {

    // Calcul des tangentes

    surf1->D1(Sol(1), Sol(2), pts1, d1u1, d1v1);
    surf2->D1(Sol(3), Sol(4), pts2, d1u2, d1v2);
    dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

    secmember(1) = normtg - dnplan.Dot(gp_Vec(ptgui, pts1));
    secmember(2) = normtg - dnplan.Dot(gp_Vec(ptgui, pts2));

    ns       = d1u1.Crossed(d1v1);
    ncrossns = nplan.Crossed(ns);
    ndotns   = nplan.Dot(ns);
    norm     = ncrossns.Magnitude();

    // Derivee de nor1 par rapport au parametre sur la ligne guide
    grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
    temp.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                       nplan,
                       ndotns / norm,
                       dnplan,
                       grosterme / norm,
                       ns);

    secmember(3) = -(temp.Dot(gp_Vec(pts1, pts2)));

    ns       = d1u2.Crossed(d1v2);
    ncrossns = nplan.Crossed(ns);
    ndotns   = nplan.Dot(ns);
    norm     = ncrossns.Magnitude();

    // Derivee de nor2 par rapport au parametre sur la ligne guide
    grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
    temp.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                       nplan,
                       ndotns / norm,
                       dnplan,
                       grosterme / norm,
                       ns);

    secmember(4) = -(temp.Dot(gp_Vec(pts1, pts2)));

    math_Gauss Resol(gradsol);
    if (Resol.IsDone())
    {

      Resol.Solve(secmember);

      tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);
      tg12d.SetCoord(secmember(1), secmember(2));
      tg22d.SetCoord(secmember(3), secmember(4));
      istangent = Standard_False;
    }
    else
    {
      istangent = Standard_True;
    }
    return Standard_True;
  }
  istangent = Standard_True;
  return Standard_False;
}

//=================================================================================================

Standard_Real BlendFunc_Ruled::GetMinimalDistance() const
{
  return distmin;
}

Standard_Boolean BlendFunc_Ruled::Value(const math_Vector& X, math_Vector& F)
{
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  surf1->D1(X(1), X(2), pts1, d1u1, d1v1);
  surf2->D1(X(3), X(4), pts2, d1u2, d1v2);

  const gp_Vec temp(pts1, pts2);

  gp_Vec ns1 = d1u1.Crossed(d1v1);
  gp_Vec ns2 = d1u2.Crossed(d1v2);

  const Standard_Real norm1 = nplan.Crossed(ns1).Magnitude();
  const Standard_Real norm2 = nplan.Crossed(ns2).Magnitude();
  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);
  ns2.SetLinearForm(nplan.Dot(ns2) / norm2, nplan, -1. / norm2, ns2);

  F(1) = (nplan.XYZ().Dot(pts1.XYZ())) + theD;
  F(2) = (nplan.XYZ().Dot(pts2.XYZ())) + theD;

  F(3) = temp.Dot(ns1);
  F(4) = temp.Dot(ns2);

  return Standard_True;
}

Standard_Boolean BlendFunc_Ruled::Derivatives(const math_Vector& X, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  gp_Vec d2u1, d2v1, d2uv1, d2u2, d2v2, d2uv2;
  gp_Vec nor1, nor2, p1p2;
  gp_Vec ns1, ns2, ncrossns1, ncrossns2, resul, temp;

  Standard_Real norm1, norm2, ndotns1, ndotns2, grosterme;

  surf1->D2(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
  surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);
  D(1, 3) = 0.;
  D(1, 4) = 0.;

  D(2, 1) = 0.;
  D(2, 2) = 0.;
  D(2, 3) = nplan.Dot(d1u2);
  D(2, 4) = nplan.Dot(d1v2);

  ns1       = d1u1.Crossed(d1v1);
  ns2       = d1u2.Crossed(d1v2);
  ncrossns1 = nplan.Crossed(ns1);
  ncrossns2 = nplan.Crossed(ns2);
  norm1     = ncrossns1.Magnitude();
  norm2     = ncrossns2.Magnitude();

  ndotns1 = nplan.Dot(ns1);
  ndotns2 = nplan.Dot(ns2);

  nor1.SetLinearForm(ndotns1 / norm1, nplan, -1. / norm1, ns1);
  nor2.SetLinearForm(ndotns2 / norm2, nplan, -1. / norm2, ns2);

  p1p2 = gp_Vec(pts1, pts2);

  // Derivee de nor1 par rapport a u1
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns1.Dot(nplan.Crossed(temp)) / norm1 / norm1;
  resul.SetLinearForm(-(grosterme * ndotns1 - nplan.Dot(temp)) / norm1,
                      nplan,
                      grosterme / norm1,
                      ns1,
                      -1. / norm1,
                      temp);

  D(3, 1) = -(d1u1.Dot(nor1)) + p1p2.Dot(resul);

  // Derivee par rapport a v1
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns1.Dot(nplan.Crossed(temp)) / norm1 / norm1;
  resul.SetLinearForm(-(grosterme * ndotns1 - nplan.Dot(temp)) / norm1,
                      nplan,
                      grosterme / norm1,
                      ns1,
                      -1. / norm1,
                      temp);

  D(3, 2) = -(d1v1.Dot(nor1)) + p1p2.Dot(resul);

  D(3, 3) = d1u2.Dot(nor1);
  D(3, 4) = d1v2.Dot(nor1);

  D(4, 1) = -(d1u1.Dot(nor2));
  D(4, 2) = -(d1v1.Dot(nor2));

  // Derivee de nor2 par rapport a u2
  temp      = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
  grosterme = ncrossns2.Dot(nplan.Crossed(temp)) / norm2 / norm2;
  resul.SetLinearForm(-(grosterme * ndotns2 - nplan.Dot(temp)) / norm2,
                      nplan,
                      grosterme / norm2,
                      ns2,
                      -1. / norm2,
                      temp);

  D(4, 3) = d1u2.Dot(nor2) + p1p2.Dot(resul);

  // Derivee par rapport a v2
  temp      = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));
  grosterme = ncrossns2.Dot(nplan.Crossed(temp)) / norm2 / norm2;
  resul.SetLinearForm(-(grosterme * ndotns2 - nplan.Dot(temp)) / norm2,
                      nplan,
                      grosterme / norm2,
                      ns2,
                      -1. / norm2,
                      temp);

  D(4, 4) = d1v2.Dot(nor2) + p1p2.Dot(resul);

  return Standard_True;
}

Standard_Boolean BlendFunc_Ruled::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  gp_Vec d2u1, d2v1, d2uv1, d2u2, d2v2, d2uv2;
  gp_Vec nor1, nor2, p1p2;
  gp_Vec ns1, ns2, ncrossns1, ncrossns2, resul, temp;

  Standard_Real norm1, norm2, ndotns1, ndotns2, grosterme;

  surf1->D2(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
  surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);

  p1p2 = gp_Vec(pts1, pts2);

  ns1       = d1u1.Crossed(d1v1);
  ns2       = d1u2.Crossed(d1v2);
  ncrossns1 = nplan.Crossed(ns1);
  ncrossns2 = nplan.Crossed(ns2);
  norm1     = ncrossns1.Magnitude();
  norm2     = ncrossns2.Magnitude();

  ndotns1 = nplan.Dot(ns1);
  ndotns2 = nplan.Dot(ns2);

  nor1.SetLinearForm(ndotns1 / norm1, nplan, -1. / norm1, ns1);
  nor2.SetLinearForm(ndotns2 / norm2, nplan, -1. / norm2, ns2);

  F(1) = (nplan.XYZ().Dot(pts1.XYZ())) + theD;
  F(2) = (nplan.XYZ().Dot(pts2.XYZ())) + theD;
  F(3) = p1p2.Dot(nor1);
  F(4) = p1p2.Dot(nor2);

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);
  D(1, 3) = 0.;
  D(1, 4) = 0.;

  D(2, 1) = 0.;
  D(2, 2) = 0.;
  D(2, 3) = nplan.Dot(d1u2);
  D(2, 4) = nplan.Dot(d1v2);

  // Derivee de nor1 par rapport a u1
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns1.Dot(nplan.Crossed(temp)) / norm1 / norm1;
  resul.SetLinearForm(-(grosterme * ndotns1 - nplan.Dot(temp)) / norm1,
                      nplan,
                      grosterme / norm1,
                      ns1,
                      -1. / norm1,
                      temp);

  D(3, 1) = -(d1u1.Dot(nor1)) + p1p2.Dot(resul);

  // Derivee par rapport a v1
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns1.Dot(nplan.Crossed(temp)) / norm1 / norm1;
  resul.SetLinearForm(-(grosterme * ndotns1 - nplan.Dot(temp)) / norm1,
                      nplan,
                      grosterme / norm1,
                      ns1,
                      -1. / norm1,
                      temp);

  D(3, 2) = -(d1v1.Dot(nor1)) + p1p2.Dot(resul);

  D(3, 3) = d1u2.Dot(nor1);
  D(3, 4) = d1v2.Dot(nor1);

  D(4, 1) = -(d1u1.Dot(nor2));
  D(4, 2) = -(d1v1.Dot(nor2));

  // Derivee de nor2 par rapport a u2
  temp      = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
  grosterme = ncrossns2.Dot(nplan.Crossed(temp)) / norm2 / norm2;
  resul.SetLinearForm(-(grosterme * ndotns2 - nplan.Dot(temp)) / norm2,
                      nplan,
                      grosterme / norm2,
                      ns2,
                      -1. / norm2,
                      temp);

  D(4, 3) = d1u2.Dot(nor2) + p1p2.Dot(resul);

  // Derivee par rapport a v2
  temp      = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));
  grosterme = ncrossns2.Dot(nplan.Crossed(temp)) / norm2 / norm2;
  resul.SetLinearForm(-(grosterme * ndotns2 - nplan.Dot(temp)) / norm2,
                      nplan,
                      grosterme / norm2,
                      ns2,
                      -1. / norm2,
                      temp);

  D(4, 4) = d1v2.Dot(nor2) + p1p2.Dot(resul);

  return Standard_True;
}

void BlendFunc_Ruled::Tangent(const Standard_Real U1,
                              const Standard_Real V1,
                              const Standard_Real U2,
                              const Standard_Real V2,
                              gp_Vec&             TgF,
                              gp_Vec&             TgL,
                              gp_Vec&             NmF,
                              gp_Vec&             NmL) const
{
  gp_Pnt bid;
  gp_Vec d1u, d1v;
  gp_Vec ns1;

  surf2->D1(U2, V2, bid, d1u, d1v);
  NmL = d1u.Crossed(d1v);

  surf1->D1(U1, V1, bid, d1u, d1v);
  NmF = ns1 = d1u.Crossed(d1v);

  TgF = TgL = gp_Vec(pts1, pts2);
}

const gp_Pnt& BlendFunc_Ruled::PointOnS1() const
{
  return pts1;
}

const gp_Pnt& BlendFunc_Ruled::PointOnS2() const
{
  return pts2;
}

Standard_Boolean BlendFunc_Ruled::IsTangencyPoint() const
{
  return istangent;
}

const gp_Vec& BlendFunc_Ruled::TangentOnS1() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_Ruled::TangentOnS1");
  return tg1;
}

const gp_Vec& BlendFunc_Ruled::TangentOnS2() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_Ruled::TangentOnS2");
  return tg2;
}

const gp_Vec2d& BlendFunc_Ruled::Tangent2dOnS1() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_Ruled::Tangent2dOnS1");
  return tg12d;
}

const gp_Vec2d& BlendFunc_Ruled::Tangent2dOnS2() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_Ruled::Tangent2dOnS2");
  return tg22d;
}

Standard_Boolean BlendFunc_Ruled::GetSection(const Standard_Real Param,
                                             const Standard_Real U1,
                                             const Standard_Real V1,
                                             const Standard_Real U2,
                                             const Standard_Real V2,
                                             TColgp_Array1OfPnt& tabP,
                                             TColgp_Array1OfVec& tabV)

{
  Standard_Integer NbPoint = tabP.Length();
  if (NbPoint != tabV.Length() || NbPoint < 2)
  {
    throw Standard_RangeError();
  }

  Standard_Integer i, lowp = tabP.Lower(), lowv = tabV.Lower();

  gp_Vec        dnplan, d1u1, d1v1, d1u2, d1v2, temp, ns, ncrossns;
  Standard_Real norm, ndotns, grosterme, lambda;

  math_Vector sol(1, 4), valsol(1, 4), secmember(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);

  curv->D2(Param, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  theD   = -(nplan.XYZ().Dot(ptgui.XYZ()));

  sol(1) = U1;
  sol(2) = V1;
  sol(3) = U2;
  sol(4) = V2;

  Values(sol, valsol, gradsol);

  surf1->D1(sol(1), sol(2), pts1, d1u1, d1v1);
  surf2->D1(sol(3), sol(4), pts2, d1u2, d1v2);
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  secmember(1) = normtg - dnplan.Dot(gp_Vec(ptgui, pts1));
  secmember(2) = normtg - dnplan.Dot(gp_Vec(ptgui, pts2));

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  // Derivee de nor1 par rapport au parametre sur la ligne guide
  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  temp.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                     nplan,
                     ndotns / norm,
                     dnplan,
                     grosterme / norm,
                     ns);

  secmember(3) = -(temp.Dot(gp_Vec(pts1, pts2)));

  ns       = d1u2.Crossed(d1v2);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  // Derivee de nor2 par rapport au parametre sur la ligne guide
  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  temp.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                     nplan,
                     ndotns / norm,
                     dnplan,
                     grosterme / norm,
                     ns);

  secmember(4) = -(temp.Dot(gp_Vec(pts1, pts2)));

  math_Gauss Resol(gradsol);
  if (Resol.IsDone())
  {

    Resol.Solve(secmember);

    tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);

    tabP(lowp)               = pts1;
    tabP(lowp + NbPoint - 1) = pts2;

    tabV(lowv)               = tg1;
    tabV(lowv + NbPoint - 1) = tg2;

    for (i = 2; i <= NbPoint - 1; i++)
    {

      lambda = (Standard_Real)(i - 1) / (Standard_Real)(NbPoint - 1);
      tabP(lowp + i - 1).SetXYZ((1. - lambda) * pts1.XYZ() + lambda * pts2.XYZ());
      tabV(lowv + i - 1).SetLinearForm(1. - lambda, tg1, lambda, tg2);
    }
    return Standard_True;
  }
  return Standard_False;
}

//=================================================================================================

Standard_Boolean BlendFunc_Ruled::IsRational() const
{
  return Standard_False;
}

//=================================================================================================

Standard_Real BlendFunc_Ruled::GetSectionSize() const
{
  throw Standard_NotImplemented("BlendFunc_Ruled::GetSectionSize()");
}

//=================================================================================================

void BlendFunc_Ruled::GetMinimalWeight(TColStd_Array1OfReal& Weigths) const
{
  Weigths.Init(1);
}

//=================================================================================================

Standard_Integer BlendFunc_Ruled::NbIntervals(const GeomAbs_Shape S) const
{
  return curv->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_Ruled::Intervals(TColStd_Array1OfReal& T, const GeomAbs_Shape S) const
{
  curv->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_Ruled::GetShape(Standard_Integer& NbPoles,
                               Standard_Integer& NbKnots,
                               Standard_Integer& Degree,
                               Standard_Integer& NbPoles2d)
{
  NbPoles   = 2;
  NbKnots   = 2;
  Degree    = 1;
  NbPoles2d = 2;
}

//=======================================================================
// function : GetTolerance
// purpose  : Determine les Tolerance a utiliser dans les approximations.
//=======================================================================
void BlendFunc_Ruled::GetTolerance(const Standard_Real BoundTol,
                                   const Standard_Real,
                                   const Standard_Real,
                                   math_Vector& Tol3d,
                                   math_Vector&) const
{
  Tol3d.Init(BoundTol);
}

void BlendFunc_Ruled::Knots(TColStd_Array1OfReal& TKnots)
{
  TKnots(TKnots.Lower()) = 0.;
  TKnots(TKnots.Upper()) = 1.;
}

void BlendFunc_Ruled::Mults(TColStd_Array1OfInteger& TMults)
{
  TMults(TMults.Lower()) = TMults(TMults.Upper()) = 2;
}

// Helper: compute projected normal nor = f*v where f=1/||nplan x ns||, v=ndotns*nplan-ns,
// along with first and second partial derivatives w.r.t. surface params (u,v) and guide param (t).
// On input:
//   nplan, dnplan, d2nplan - guide plane normal and its t-derivatives
//   ns, dns_u, dns_v - unnormalized surface normal and its parametric derivatives
//   d2ns_uu, d2ns_uv, d2ns_vv - second parametric derivatives of unnormalized normal
// On output:
//   nor - projected normal
//   dnor_u, dnor_v, dnor_t - first partial derivatives
//   d2nor_uu, d2nor_uv, d2nor_vv, d2nor_ut, d2nor_vt, d2nor_tt - second partial derivatives
static void ComputeProjectedNormalD2(const gp_Vec& npl,
                                     const gp_Vec& dnpl,
                                     const gp_Vec& d2npl,
                                     const gp_Vec& ns,
                                     const gp_Vec& dns_u,
                                     const gp_Vec& dns_v,
                                     const gp_Vec& d2ns_uu,
                                     const gp_Vec& d2ns_uv,
                                     const gp_Vec& d2ns_vv,
                                     gp_Vec&       nor,
                                     gp_Vec&       dnor_u,
                                     gp_Vec&       dnor_v,
                                     gp_Vec&       dnor_t,
                                     gp_Vec&       d2nor_uu,
                                     gp_Vec&       d2nor_uv,
                                     gp_Vec&       d2nor_vv,
                                     gp_Vec&       d2nor_ut,
                                     gp_Vec&       d2nor_vt,
                                     gp_Vec&       d2nor_tt)
{
  gp_Vec H = npl.Crossed(ns);
  Standard_Real invnorm = H.Magnitude();
  if (invnorm < 1e-15)
    invnorm = 1.0;
  else
    invnorm = 1.0 / invnorm;
  Standard_Real ndotns = npl.Dot(ns);
  Standard_Real f      = invnorm;
  Standard_Real f2     = f * f;
  Standard_Real f3     = f2 * f;

  // v and partial derivatives of v
  gp_Vec v;
  v.SetLinearForm(ndotns, npl, -1., ns);
  gp_Vec vu, vv, vt;
  vu.SetLinearForm(npl.Dot(dns_u), npl, -1., dns_u);
  vv.SetLinearForm(npl.Dot(dns_v), npl, -1., dns_v);
  vt.SetLinearForm(dnpl.Dot(ns), npl, ndotns, dnpl);

  gp_Vec vuu, vuv, vvv_v, vut, vvt, vtt;
  vuu.SetLinearForm(npl.Dot(d2ns_uu), npl, -1., d2ns_uu);
  vuv.SetLinearForm(npl.Dot(d2ns_uv), npl, -1., d2ns_uv);
  vvv_v.SetLinearForm(npl.Dot(d2ns_vv), npl, -1., d2ns_vv);
  vut.SetLinearForm(dnpl.Dot(dns_u), npl, npl.Dot(dns_u), dnpl);
  vvt.SetLinearForm(dnpl.Dot(dns_v), npl, npl.Dot(dns_v), dnpl);
  vtt.SetLinearForm(d2npl.Dot(ns), npl, 2.0 * dnpl.Dot(ns), dnpl);
  vtt += ndotns * d2npl;

  // f partial derivatives using DPrim/DSecn framework
  gp_Vec nxdnsu = npl.Crossed(dns_u);
  gp_Vec nxdnsv = npl.Crossed(dns_v);
  gp_Vec dnxns  = dnpl.Crossed(ns);

  Standard_Real DPu = H.Dot(nxdnsu);
  Standard_Real DPv = H.Dot(nxdnsv);
  Standard_Real DPt = H.Dot(dnxns);

  Standard_Real fu = -DPu * f3;
  Standard_Real fv = -DPv * f3;
  Standard_Real ft = -DPt * f3;

  // Second derivatives of f
  Standard_Real DSuu = nxdnsu.SquareMagnitude() + H.Dot(npl.Crossed(d2ns_uu));
  Standard_Real DSuv = nxdnsv.Dot(nxdnsu) + H.Dot(npl.Crossed(d2ns_uv));
  Standard_Real DSvv = nxdnsv.SquareMagnitude() + H.Dot(npl.Crossed(d2ns_vv));
  Standard_Real DSut = nxdnsu.Dot(dnxns) + H.Dot(dnpl.Crossed(dns_u));
  Standard_Real DSvt = nxdnsv.Dot(dnxns) + H.Dot(dnpl.Crossed(dns_v));
  Standard_Real DStt = dnxns.SquareMagnitude() + H.Dot(d2npl.Crossed(ns));

  Standard_Real fuu = (3.0 * DPu * DPu * f2 - DSuu) * f3;
  Standard_Real fuv = (3.0 * DPu * DPv * f2 - DSuv) * f3;
  Standard_Real fvv = (3.0 * DPv * DPv * f2 - DSvv) * f3;
  Standard_Real fut = (3.0 * DPu * DPt * f2 - DSut) * f3;
  Standard_Real fvt = (3.0 * DPv * DPt * f2 - DSvt) * f3;
  Standard_Real ftt = (3.0 * DPt * DPt * f2 - DStt) * f3;

  // Assemble: nor = f*v, and derivatives via Leibniz rule
  nor = f * v;
  dnor_u.SetLinearForm(fu, v, f, vu);
  dnor_v.SetLinearForm(fv, v, f, vv);
  dnor_t.SetLinearForm(ft, v, f, vt);

  d2nor_uu.SetLinearForm(fuu, v, 2.0 * fu, vu);
  d2nor_uu += f * vuu;
  d2nor_uv.SetLinearForm(fuv, v, fu, vv);
  d2nor_uv += fv * vu + f * vuv;
  d2nor_vv.SetLinearForm(fvv, v, 2.0 * fv, vv);
  d2nor_vv += f * vvv_v;
  d2nor_ut.SetLinearForm(fut, v, fu, vt);
  d2nor_ut += ft * vu + f * vut;
  d2nor_vt.SetLinearForm(fvt, v, fv, vt);
  d2nor_vt += ft * vv + f * vvt;
  d2nor_tt.SetLinearForm(ftt, v, 2.0 * ft, vt);
  d2nor_tt += f * vtt;
}

Standard_Boolean BlendFunc_Ruled::Section(const Blend_Point&            P,
                              TColgp_Array1OfPnt&   Poles,
                              TColgp_Array1OfVec&   DPoles,
                              TColgp_Array1OfVec&   D2Poles,
                              TColgp_Array1OfPnt2d& Poles2d,
                              TColgp_Array1OfVec2d& DPoles2d,
                              TColgp_Array1OfVec2d& D2Poles2d,
                              TColStd_Array1OfReal&   Weights,
                              TColStd_Array1OfReal&   DWeights,
                              TColStd_Array1OfReal&   D2Weights)
{
  Standard_Integer lowp = Poles.Lower(), lowp2d = Poles2d.Lower();

  // Evaluate guide curve to D3
  gp_Pnt ptgui_l;
  gp_Vec d1gui_l, d2gui_l, d3gui_l;
  curv->D3(P.Parameter(), ptgui_l, d1gui_l, d2gui_l, d3gui_l);
  Standard_Real normtg_l = d1gui_l.Magnitude();
  gp_Vec nplan_l  = d1gui_l.Normalized();
  Standard_Real invntg   = 1.0 / normtg_l;
  Standard_Real A        = nplan_l.Dot(d2gui_l);

  gp_Vec dnplan_l;
  dnplan_l.SetLinearForm(invntg, d2gui_l, -invntg * A, nplan_l);

  Standard_Real dinvntg = -A * invntg * invntg;
  gp_Vec d2nplan_l;
  d2nplan_l.SetLinearForm(invntg, d3gui_l, dinvntg, d2gui_l);
  Standard_Real aux = dinvntg * A + invntg * (dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l));
  d2nplan_l.SetLinearForm(-invntg * A, dnplan_l, -aux, nplan_l, d2nplan_l);

  Standard_Real dnormtg = A;

  // Get surface parameters
  Standard_Real u1, v1, u2, v2;
  P.ParametersOnS1(u1, v1);
  P.ParametersOnS2(u2, v2);

  // Evaluate surfaces to D3
  gp_Pnt pts1_l, pts2_l;
  gp_Vec d1u1_l, d1v1_l, d2u1_l, d2v1_l, d2uv1_l, d3u1_l, d3v1_l, d3uuv1_l, d3uvv1_l;
  gp_Vec d1u2_l, d1v2_l, d2u2_l, d2v2_l, d2uv2_l, d3u2_l, d3v2_l, d3uuv2_l, d3uvv2_l;
  surf1->D3(u1, v1, pts1_l, d1u1_l, d1v1_l, d2u1_l, d2v1_l, d2uv1_l,
            d3u1_l, d3v1_l, d3uuv1_l, d3uvv1_l);
  surf2->D3(u2, v2, pts2_l, d1u2_l, d1v2_l, d2u2_l, d2v2_l, d2uv2_l,
            d3u2_l, d3v2_l, d3uuv2_l, d3uvv2_l);

  // Build constraint Jacobian
  gp_Vec old_nplan = nplan;
  Standard_Real old_theD  = theD;
  nplan            = nplan_l;
  theD             = -(nplan_l.XYZ().Dot(ptgui_l.XYZ()));

  math_Vector X(1, 4), valsol(1, 4), sec1(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);
  X(1) = u1;
  X(2) = v1;
  X(3) = u2;
  X(4) = v2;
  Values(X, valsol, gradsol);

  // Unnormalized normals and their parametric derivatives
  gp_Vec ns1_l   = d1u1_l.Crossed(d1v1_l);
  gp_Vec dns1u_l = d2u1_l.Crossed(d1v1_l).Added(d1u1_l.Crossed(d2uv1_l));
  gp_Vec dns1v_l = d2uv1_l.Crossed(d1v1_l).Added(d1u1_l.Crossed(d2v1_l));
  gp_Vec d2ns1uu_l, d2ns1uv_l, d2ns1vv_l;
  d2ns1uu_l.SetLinearForm(1., d3u1_l.Crossed(d1v1_l), 2., d2u1_l.Crossed(d2uv1_l));
  d2ns1uu_l += d1u1_l.Crossed(d3uuv1_l);
  d2ns1uv_l = d3uuv1_l.Crossed(d1v1_l) + d2u1_l.Crossed(d2v1_l) + d1u1_l.Crossed(d3uvv1_l);
  d2ns1vv_l.SetLinearForm(1., d3uvv1_l.Crossed(d1v1_l), 2., d2uv1_l.Crossed(d2v1_l));
  d2ns1vv_l += d1u1_l.Crossed(d3v1_l);

  gp_Vec ns2_l   = d1u2_l.Crossed(d1v2_l);
  gp_Vec dns2u_l = d2u2_l.Crossed(d1v2_l).Added(d1u2_l.Crossed(d2uv2_l));
  gp_Vec dns2v_l = d2uv2_l.Crossed(d1v2_l).Added(d1u2_l.Crossed(d2v2_l));
  gp_Vec d2ns2uu_l, d2ns2uv_l, d2ns2vv_l;
  d2ns2uu_l.SetLinearForm(1., d3u2_l.Crossed(d1v2_l), 2., d2u2_l.Crossed(d2uv2_l));
  d2ns2uu_l += d1u2_l.Crossed(d3uuv2_l);
  d2ns2uv_l = d3uuv2_l.Crossed(d1v2_l) + d2u2_l.Crossed(d2v2_l) + d1u2_l.Crossed(d3uvv2_l);
  d2ns2vv_l.SetLinearForm(1., d3uvv2_l.Crossed(d1v2_l), 2., d2uv2_l.Crossed(d2v2_l));
  d2ns2vv_l += d1u2_l.Crossed(d3v2_l);

  // Projected normals and their partial derivatives
  gp_Vec nor1, dnor1u, dnor1v, dnor1t, d2nor1uu, d2nor1uv, d2nor1vv, d2nor1ut, d2nor1vt, d2nor1tt;
  ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns1_l, dns1u_l, dns1v_l,
                           d2ns1uu_l, d2ns1uv_l, d2ns1vv_l, nor1, dnor1u, dnor1v, dnor1t,
                           d2nor1uu, d2nor1uv, d2nor1vv, d2nor1ut, d2nor1vt, d2nor1tt);

  gp_Vec nor2, dnor2u, dnor2v, dnor2t, d2nor2uu, d2nor2uv, d2nor2vv, d2nor2ut, d2nor2vt, d2nor2tt;
  ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns2_l, dns2u_l, dns2v_l,
                           d2ns2uu_l, d2ns2uv_l, d2ns2vv_l, nor2, dnor2u, dnor2v, dnor2t,
                           d2nor2uu, d2nor2uv, d2nor2vv, d2nor2ut, d2nor2vt, d2nor2tt);

  gp_Vec p12(pts1_l, pts2_l);
  gp_Vec temp;

  // RHS for X' (secmember = -DEDT)
  temp.SetXYZ(pts1_l.XYZ() - ptgui_l.XYZ());
  sec1(1) = normtg_l - dnplan_l.Dot(temp);
  temp.SetXYZ(pts2_l.XYZ() - ptgui_l.XYZ());
  sec1(2) = normtg_l - dnplan_l.Dot(temp);
  sec1(3) = -(dnor1t.Dot(p12));
  sec1(4) = -(dnor2t.Dot(p12));

  // Solve for X'
  math_Gauss Resol(gradsol);
  if (!Resol.IsDone())
  {
    nplan = old_nplan;
    theD  = old_theD;
    return Standard_False;
  }
  Resol.Solve(sec1);
  // sec1 now contains X' = (a, b, c, d)
  Standard_Real a = sec1(1), b = sec1(2), c = sec1(3), dd = sec1(4);

  gp_Vec tg1_l, tg2_l;
  tg1_l.SetLinearForm(a, d1u1_l, b, d1v1_l);
  tg2_l.SetLinearForm(c, d1u2_l, dd, d1v2_l);

  // Total first derivatives of projected normals
  gp_Vec dnor1_tot, dnor2_tot;
  dnor1_tot.SetLinearForm(a, dnor1u, b, dnor1v, 1., dnor1t);
  dnor2_tot.SetLinearForm(c, dnor2u, dd, dnor2v, 1., dnor2t);

  // Second total derivative of projected normals (excluding X'' terms)
  gp_Vec d2nor1_tot;
  d2nor1_tot.SetLinearForm(a * a, d2nor1uu, 2 * a * b, d2nor1uv, b * b, d2nor1vv);
  temp.SetLinearForm(2 * a, d2nor1ut, 2 * b, d2nor1vt, 1., d2nor1tt);
  d2nor1_tot += temp;

  gp_Vec d2nor2_tot;
  d2nor2_tot.SetLinearForm(c * c, d2nor2uu, 2 * c * dd, d2nor2uv, dd * dd, d2nor2vv);
  temp.SetLinearForm(2 * c, d2nor2ut, 2 * dd, d2nor2vt, 1., d2nor2tt);
  d2nor2_tot += temp;

  // X'^2 contributions to surface accelerations
  gp_Vec d2S1;
  d2S1.SetLinearForm(a * a, d2u1_l, 2 * a * b, d2uv1_l, b * b, d2v1_l);
  gp_Vec d2S2;
  d2S2.SetLinearForm(c * c, d2u2_l, 2 * c * dd, d2uv2_l, dd * dd, d2v2_l);

  // RHS for X'' from d²E/dt² = 0
  math_Vector sec2(1, 4);
  temp.SetXYZ(pts1_l.XYZ() - ptgui_l.XYZ());
  sec2(1) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tg1_l) - nplan_l.Dot(d2S1);
  temp.SetXYZ(pts2_l.XYZ() - ptgui_l.XYZ());
  sec2(2) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tg2_l) - nplan_l.Dot(d2S2);
  sec2(3) = -(d2S2 - d2S1).Dot(nor1) - 2. * (tg2_l - tg1_l).Dot(dnor1_tot) - p12.Dot(d2nor1_tot);
  sec2(4) = -(d2S2 - d2S1).Dot(nor2) - 2. * (tg2_l - tg1_l).Dot(dnor2_tot) - p12.Dot(d2nor2_tot);

  Resol.Solve(sec2);
  // sec2 now contains X''

  gp_Vec dtg1_l, dtg2_l;
  dtg1_l.SetLinearForm(sec2(1), d1u1_l, sec2(2), d1v1_l, 1., d2S1);
  dtg2_l.SetLinearForm(sec2(3), d1u2_l, sec2(4), d1v2_l, 1., d2S2);

  // Output
  Poles(lowp)     = pts1_l;
  Poles(lowp + 1) = pts2_l;
  DPoles(lowp)     = tg1_l;
  DPoles(lowp + 1) = tg2_l;
  D2Poles(lowp)     = dtg1_l;
  D2Poles(lowp + 1) = dtg2_l;

  Poles2d(lowp2d).SetCoord(u1, v1);
  Poles2d(lowp2d + 1).SetCoord(u2, v2);
  DPoles2d(lowp2d).SetCoord(sec1(1), sec1(2));
  DPoles2d(lowp2d + 1).SetCoord(sec1(3), sec1(4));
  D2Poles2d(lowp2d).SetCoord(sec2(1), sec2(2));
  D2Poles2d(lowp2d + 1).SetCoord(sec2(3), sec2(4));

  Weights(lowp) = Weights(lowp + 1) = 1.;
  DWeights(lowp) = DWeights(lowp + 1) = 0.;
  D2Weights(lowp) = D2Weights(lowp + 1) = 0.;

  nplan = old_nplan;
  theD  = old_theD;
  return Standard_True;
}

Standard_Boolean BlendFunc_Ruled::Section(const Blend_Point&            P,
                              TColgp_Array1OfPnt&   Poles,
                              TColgp_Array1OfVec&   DPoles,
                              TColgp_Array1OfVec&   D2Poles,
                              TColgp_Array1OfVec&   D3Poles,
                              TColgp_Array1OfPnt2d& Poles2d,
                              TColgp_Array1OfVec2d& DPoles2d,
                              TColgp_Array1OfVec2d& D2Poles2d,
                              TColgp_Array1OfVec2d& D3Poles2d,
                              TColStd_Array1OfReal&   Weights,
                              TColStd_Array1OfReal&   DWeights,
                              TColStd_Array1OfReal&   D2Weights,
                              TColStd_Array1OfReal&   D3Weights)
{
  Standard_Integer lowp = Poles.Lower(), lowp2d = Poles2d.Lower();

  // Evaluate guide curve to D3 + 4th derivative
  gp_Pnt ptgui_l;
  gp_Vec d1gui_l, d2gui_l, d3gui_l;
  curv->D3(P.Parameter(), ptgui_l, d1gui_l, d2gui_l, d3gui_l);
  gp_Vec d4gui_l = curv->DN(P.Parameter(), 4);
  Standard_Real normtg_l = d1gui_l.Magnitude();
  gp_Vec nplan_l  = d1gui_l.Normalized();
  Standard_Real invntg   = 1.0 / normtg_l;
  Standard_Real A        = nplan_l.Dot(d2gui_l);

  gp_Vec dnplan_l;
  dnplan_l.SetLinearForm(invntg, d2gui_l, -invntg * A, nplan_l);

  Standard_Real dinvntg = -A * invntg * invntg;
  gp_Vec d2nplan_l;
  d2nplan_l.SetLinearForm(invntg, d3gui_l, dinvntg, d2gui_l);
  Standard_Real aux = dinvntg * A + invntg * (dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l));
  d2nplan_l.SetLinearForm(-invntg * A, dnplan_l, -aux, nplan_l, d2nplan_l);

  // d3nplan (same as ConstRad ComputeValues case 3)
  Standard_Real d2invntg;
  {
    Standard_Real alpha  = A;
    Standard_Real dalpha = dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l);
    d2invntg      = -dalpha * invntg * invntg - alpha * 2.0 * invntg * dinvntg;
  }
  gp_Vec d3nplan_l;
  {
    gp_Vec term1, term2, term3, term4;
    term1.SetLinearForm(dinvntg, d3gui_l, invntg, d4gui_l);
    term2.SetLinearForm(d2invntg, d2gui_l, dinvntg, d3gui_l);
    Standard_Real alpha  = A;
    Standard_Real dalpha = dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l);
    term3.SetLinearForm(-dinvntg * alpha - invntg * dalpha, dnplan_l, -invntg * alpha, d2nplan_l);
    Standard_Real daux = d2invntg * alpha + 2.0 * dinvntg * dalpha
                + invntg * (d2nplan_l.Dot(d2gui_l) + 2.0 * dnplan_l.Dot(d3gui_l) + nplan_l.Dot(d4gui_l));
    term4.SetLinearForm(-daux, nplan_l, -aux, dnplan_l);
    d3nplan_l = term1;
    d3nplan_l += term2;
    d3nplan_l += term3;
    d3nplan_l += term4;
  }

  Standard_Real dnormtg = A;

  // Get surface parameters
  Standard_Real u1, v1, u2, v2;
  P.ParametersOnS1(u1, v1);
  P.ParametersOnS2(u2, v2);

  // Evaluate surfaces to D3
  gp_Pnt pts1_l, pts2_l;
  gp_Vec d1u1_l, d1v1_l, d2u1_l, d2v1_l, d2uv1_l, d3u1_l, d3v1_l, d3uuv1_l, d3uvv1_l;
  gp_Vec d1u2_l, d1v2_l, d2u2_l, d2v2_l, d2uv2_l, d3u2_l, d3v2_l, d3uuv2_l, d3uvv2_l;
  surf1->D3(u1, v1, pts1_l, d1u1_l, d1v1_l, d2u1_l, d2v1_l, d2uv1_l,
            d3u1_l, d3v1_l, d3uuv1_l, d3uvv1_l);
  surf2->D3(u2, v2, pts2_l, d1u2_l, d1v2_l, d2u2_l, d2v2_l, d2uv2_l,
            d3u2_l, d3v2_l, d3uuv2_l, d3uvv2_l);

  // Build constraint Jacobian
  gp_Vec old_nplan = nplan;
  Standard_Real old_theD  = theD;
  nplan            = nplan_l;
  theD             = -(nplan_l.XYZ().Dot(ptgui_l.XYZ()));

  math_Vector X(1, 4), valsol(1, 4), sec1(1, 4);
  math_Matrix gradsol(1, 4, 1, 4);
  X(1) = u1;
  X(2) = v1;
  X(3) = u2;
  X(4) = v2;
  Values(X, valsol, gradsol);

  // Unnormalized normals and their parametric derivatives
  gp_Vec ns1_l   = d1u1_l.Crossed(d1v1_l);
  gp_Vec dns1u_l = d2u1_l.Crossed(d1v1_l).Added(d1u1_l.Crossed(d2uv1_l));
  gp_Vec dns1v_l = d2uv1_l.Crossed(d1v1_l).Added(d1u1_l.Crossed(d2v1_l));
  gp_Vec d2ns1uu_l, d2ns1uv_l, d2ns1vv_l;
  d2ns1uu_l.SetLinearForm(1., d3u1_l.Crossed(d1v1_l), 2., d2u1_l.Crossed(d2uv1_l));
  d2ns1uu_l += d1u1_l.Crossed(d3uuv1_l);
  d2ns1uv_l = d3uuv1_l.Crossed(d1v1_l) + d2u1_l.Crossed(d2v1_l) + d1u1_l.Crossed(d3uvv1_l);
  d2ns1vv_l.SetLinearForm(1., d3uvv1_l.Crossed(d1v1_l), 2., d2uv1_l.Crossed(d2v1_l));
  d2ns1vv_l += d1u1_l.Crossed(d3v1_l);

  gp_Vec ns2_l   = d1u2_l.Crossed(d1v2_l);
  gp_Vec dns2u_l = d2u2_l.Crossed(d1v2_l).Added(d1u2_l.Crossed(d2uv2_l));
  gp_Vec dns2v_l = d2uv2_l.Crossed(d1v2_l).Added(d1u2_l.Crossed(d2v2_l));
  gp_Vec d2ns2uu_l, d2ns2uv_l, d2ns2vv_l;
  d2ns2uu_l.SetLinearForm(1., d3u2_l.Crossed(d1v2_l), 2., d2u2_l.Crossed(d2uv2_l));
  d2ns2uu_l += d1u2_l.Crossed(d3uuv2_l);
  d2ns2uv_l = d3uuv2_l.Crossed(d1v2_l) + d2u2_l.Crossed(d2v2_l) + d1u2_l.Crossed(d3uvv2_l);
  d2ns2vv_l.SetLinearForm(1., d3uvv2_l.Crossed(d1v2_l), 2., d2uv2_l.Crossed(d2v2_l));
  d2ns2vv_l += d1u2_l.Crossed(d3v2_l);

  // Projected normals with first and second partial derivatives
  gp_Vec nor1, dnor1u, dnor1v, dnor1t, d2nor1uu, d2nor1uv, d2nor1vv, d2nor1ut, d2nor1vt, d2nor1tt;
  ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns1_l, dns1u_l, dns1v_l,
                           d2ns1uu_l, d2ns1uv_l, d2ns1vv_l, nor1, dnor1u, dnor1v, dnor1t,
                           d2nor1uu, d2nor1uv, d2nor1vv, d2nor1ut, d2nor1vt, d2nor1tt);

  gp_Vec nor2, dnor2u, dnor2v, dnor2t, d2nor2uu, d2nor2uv, d2nor2vv, d2nor2ut, d2nor2vt, d2nor2tt;
  ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns2_l, dns2u_l, dns2v_l,
                           d2ns2uu_l, d2ns2uv_l, d2ns2vv_l, nor2, dnor2u, dnor2v, dnor2t,
                           d2nor2uu, d2nor2uv, d2nor2vv, d2nor2ut, d2nor2vt, d2nor2tt);

  gp_Vec p12(pts1_l, pts2_l);
  gp_Vec temp;

  // RHS for X' (same as D2 Section)
  temp.SetXYZ(pts1_l.XYZ() - ptgui_l.XYZ());
  sec1(1) = normtg_l - dnplan_l.Dot(temp);
  temp.SetXYZ(pts2_l.XYZ() - ptgui_l.XYZ());
  sec1(2) = normtg_l - dnplan_l.Dot(temp);
  sec1(3) = -(dnor1t.Dot(p12));
  sec1(4) = -(dnor2t.Dot(p12));

  math_Gauss Resol(gradsol);
  if (!Resol.IsDone())
  {
    nplan = old_nplan;
    theD  = old_theD;
    return Standard_False;
  }
  Resol.Solve(sec1);
  Standard_Real a = sec1(1), b = sec1(2), c = sec1(3), dd = sec1(4);

  gp_Vec tg1_l, tg2_l;
  tg1_l.SetLinearForm(a, d1u1_l, b, d1v1_l);
  tg2_l.SetLinearForm(c, d1u2_l, dd, d1v2_l);

  // Total first derivatives of projected normals
  gp_Vec dnor1_tot, dnor2_tot;
  dnor1_tot.SetLinearForm(a, dnor1u, b, dnor1v, 1., dnor1t);
  dnor2_tot.SetLinearForm(c, dnor2u, dd, dnor2v, 1., dnor2t);

  // Second total derivative of projected normals (excluding X'' terms)
  gp_Vec d2nor1_tot;
  d2nor1_tot.SetLinearForm(a * a, d2nor1uu, 2 * a * b, d2nor1uv, b * b, d2nor1vv);
  temp.SetLinearForm(2 * a, d2nor1ut, 2 * b, d2nor1vt, 1., d2nor1tt);
  d2nor1_tot += temp;
  gp_Vec d2nor2_tot;
  d2nor2_tot.SetLinearForm(c * c, d2nor2uu, 2 * c * dd, d2nor2uv, dd * dd, d2nor2vv);
  temp.SetLinearForm(2 * c, d2nor2ut, 2 * dd, d2nor2vt, 1., d2nor2tt);
  d2nor2_tot += temp;

  gp_Vec d2S1;
  d2S1.SetLinearForm(a * a, d2u1_l, 2 * a * b, d2uv1_l, b * b, d2v1_l);
  gp_Vec d2S2;
  d2S2.SetLinearForm(c * c, d2u2_l, 2 * c * dd, d2uv2_l, dd * dd, d2v2_l);

  // RHS for X''
  math_Vector sec2(1, 4);
  temp.SetXYZ(pts1_l.XYZ() - ptgui_l.XYZ());
  sec2(1) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tg1_l) - nplan_l.Dot(d2S1);
  temp.SetXYZ(pts2_l.XYZ() - ptgui_l.XYZ());
  sec2(2) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tg2_l) - nplan_l.Dot(d2S2);
  sec2(3) = -(d2S2 - d2S1).Dot(nor1) - 2. * (tg2_l - tg1_l).Dot(dnor1_tot) - p12.Dot(d2nor1_tot);
  sec2(4) = -(d2S2 - d2S1).Dot(nor2) - 2. * (tg2_l - tg1_l).Dot(dnor2_tot) - p12.Dot(d2nor2_tot);

  Resol.Solve(sec2);
  // sec2 = X''
  Standard_Real a2 = sec2(1), b2 = sec2(2), c2 = sec2(3), d2 = sec2(4);

  gp_Vec dtg1_l, dtg2_l;
  dtg1_l.SetLinearForm(a2, d1u1_l, b2, d1v1_l, 1., d2S1);
  dtg2_l.SetLinearForm(c2, d1u2_l, d2, d1v2_l, 1., d2S2);

  // === D3 computation: solve for X''' ===
  // d³E/dt³ = 0 gives DEDX·X''' = -[third-order terms]
  // For E₁ = nplan·(S₁-ptgui):
  // d³E₁/dt³ = d3nplan·(S₁-ptgui) + 3·d2nplan·(tg₁-d1gui) + 3·dnplan·(dtg₁-d2gui)
  //          + nplan·(d2tg₁-d3gui) = 0
  // The nplan·d2tg₁ part: nplan·X'''·∂S/∂X = DEDX(1,:)·X'''
  // Remaining nplan part: nplan·(3(X''⊗X')·∂²S/∂X² + X'³·∂³S/∂X³ - d3gui)

  // Third directional derivatives of surface points
  gp_Vec d3S1;
  d3S1.SetLinearForm(a * a * a, d3u1_l, 3 * a * a * b, d3uuv1_l, 3 * a * b * b, d3uvv1_l);
  d3S1 += b * b * b * d3v1_l;
  gp_Vec d3S2;
  d3S2.SetLinearForm(c * c * c, d3u2_l, 3 * c * c * dd, d3uuv2_l, 3 * c * dd * dd, d3uvv2_l);
  d3S2 += dd * dd * dd * d3v2_l;

  // Mixed X''⊗X' contributions to surface jerk
  gp_Vec mixS1;
  mixS1.SetLinearForm(a2 * a, d2u1_l, (a2 * b + b2 * a), d2uv1_l, b2 * b, d2v1_l);
  gp_Vec mixS2;
  mixS2.SetLinearForm(c2 * c, d2u2_l, (c2 * dd + d2 * c), d2uv2_l, d2 * dd, d2v2_l);

  // Total second derivative of projected normals including X'' contributions
  gp_Vec d2nor1_full, d2nor2_full;
  d2nor1_full = d2nor1_tot;
  d2nor1_full += a2 * dnor1u + b2 * dnor1v;
  d2nor2_full = d2nor2_tot;
  d2nor2_full += c2 * dnor2u + d2 * dnor2v;

  // === Analytic D3 of projected normals via directional derivatives ===
  // Surface D4 evaluations
  gp_Vec d4u1_l = surf1->DN(u1, v1, 4, 0);
  gp_Vec d4uuuv1_l = surf1->DN(u1, v1, 3, 1);
  gp_Vec d4uuvv1_l = surf1->DN(u1, v1, 2, 2);
  gp_Vec d4uvvv1_l = surf1->DN(u1, v1, 1, 3);
  gp_Vec d4v1_l = surf1->DN(u1, v1, 0, 4);
  gp_Vec d4u2_l = surf2->DN(u2, v2, 4, 0);
  gp_Vec d4uuuv2_l = surf2->DN(u2, v2, 3, 1);
  gp_Vec d4uuvv2_l = surf2->DN(u2, v2, 2, 2);
  gp_Vec d4uvvv2_l = surf2->DN(u2, v2, 1, 3);
  gp_Vec d4v2_l = surf2->DN(u2, v2, 0, 4);

  // Helper lambda: compute d3nor_total (excluding X''' terms) for one surface
  // using directional derivative approach (Faa di Bruno normalization chain)
  auto computeD3NorTotal = [&](
    const gp_Vec& np, const gp_Vec& dnp, const gp_Vec& d2np, const gp_Vec& d3np_loc,
    const gp_Vec& nsi, const gp_Vec& dns_u, const gp_Vec& dns_v,
    const gp_Vec& d2ns_uu, const gp_Vec& d2ns_uv, const gp_Vec& d2ns_vv,
    const gp_Vec& d4u, const gp_Vec& d4uuuv, const gp_Vec& d4uuvv,
    const gp_Vec& d4uvvv, const gp_Vec& d4v,
    const gp_Vec& d1u, const gp_Vec& d1v,
    const gp_Vec& d2u, const gp_Vec& d2v, const gp_Vec& d2uv,
    const gp_Vec& d3u, const gp_Vec& d3v, const gp_Vec& d3uuv, const gp_Vec& d3uvv,
    Standard_Real sa, Standard_Real sb, Standard_Real sa2, Standard_Real sb2,
    const gp_Vec& d2nor_uu, const gp_Vec& d2nor_uv, const gp_Vec& d2nor_vv,
    const gp_Vec& d2nor_ut, const gp_Vec& d2nor_vt) -> gp_Vec
  {
    // Cross product H = np x nsi
    gp_Vec H = np.Crossed(nsi);
    Standard_Real invnorm = H.Magnitude();
    if (invnorm < 1e-15) invnorm = 1.0; else invnorm = 1.0 / invnorm;
    Standard_Real ndotns_loc = np.Dot(nsi);
    Standard_Real f = invnorm, f2_loc = f * f, f3_loc = f2_loc * f;

    // First directional derivative of unnormalized normal along X' = (sa, sb)
    gp_Vec dns_s;
    dns_s.SetLinearForm(sa, dns_u, sb, dns_v);

    // Second directional derivative
    gp_Vec d2ns_s;
    d2ns_s.SetLinearForm(sa * sa, d2ns_uu, 2 * sa * sb, d2ns_uv, sb * sb, d2ns_vv);

    // Third directional derivative: N_uuu, N_uuv, N_uvv, N_vvv (using D4)
    gp_Vec Nuuu = d4u.Crossed(d1v) + 3.0 * d3u.Crossed(d2uv)
                + 3.0 * d2u.Crossed(d3uuv) + d1u.Crossed(d4uuuv);
    gp_Vec Nuuv = d4uuuv.Crossed(d1v) + d3u.Crossed(d2v) + d3uuv.Crossed(d2uv)
                + 2.0 * d2u.Crossed(d3uvv) + d1u.Crossed(d4uuvv);
    gp_Vec Nuvv = d4uuvv.Crossed(d1v) + 2.0 * d3uuv.Crossed(d2v) + d2u.Crossed(d3v)
                + d2uv.Crossed(d3uvv) + d1u.Crossed(d4uvvv);
    gp_Vec Nvvv = d4uvvv.Crossed(d1v) + 3.0 * d3uvv.Crossed(d2v)
                + 3.0 * d2uv.Crossed(d3v) + d1u.Crossed(d4v);
    gp_Vec d3ns_s;
    d3ns_s.SetLinearForm(sa * sa * sa, Nuuu, 3 * sa * sa * sb, Nuuv, 3 * sa * sb * sb, Nuvv);
    d3ns_s += sb * sb * sb * Nvvv;

    // Spatial v and its directional derivatives
    gp_Vec v0, v0s, v0ss, v0sss;
    v0.SetLinearForm(ndotns_loc, np, -1.0, nsi);
    v0s.SetLinearForm(np.Dot(dns_s), np, -1.0, dns_s);
    v0ss.SetLinearForm(np.Dot(d2ns_s), np, -1.0, d2ns_s);
    v0sss.SetLinearForm(np.Dot(d3ns_s), np, -1.0, d3ns_s);

    // Normalization chain: f_s, f_ss, f_sss via DPrim/DSecn/DTert
    gp_Vec ncrossdn_s = np.Crossed(dns_s);
    Standard_Real DPrimS = H.Dot(ncrossdn_s);
    Standard_Real DSecnS = ncrossdn_s.SquareMagnitude() + H.Dot(np.Crossed(d2ns_s));
    Standard_Real DTertS = 3.0 * ncrossdn_s.Dot(np.Crossed(d2ns_s)) + H.Dot(np.Crossed(d3ns_s));
    Standard_Real f_s   = -DPrimS * f3_loc;
    Standard_Real f_ss  = (3.0 * DPrimS * DPrimS * f2_loc - DSecnS) * f3_loc;
    Standard_Real f_sss = -(15.0 * DPrimS * DPrimS * DPrimS * f2_loc * f2_loc
                   - 9.0 * DPrimS * DSecnS * f2_loc + DTertS) * f3_loc;

    // d³n/ds³ (third spatial directional derivative of normalized normal)
    gp_Vec d3n_ds3;
    d3n_ds3.SetLinearForm(f_sss, v0, 3.0 * f_ss, v0s, 3.0 * f_s, v0ss);
    d3n_ds3 += f * v0sss;

    // t-derivatives of f and v (for mixed terms)
    gp_Vec dnxns = dnp.Crossed(nsi);
    Standard_Real DPrimT = H.Dot(dnxns);
    Standard_Real DSecnT = dnxns.SquareMagnitude() + H.Dot(d2np.Crossed(nsi));
    Standard_Real fp  = -DPrimT * f3_loc;
    Standard_Real fpp = (3.0 * DPrimT * DPrimT * f2_loc - DSecnT) * f3_loc;

    Standard_Real p1 = dnp.Dot(nsi), p2 = d2np.Dot(nsi);
    gp_Vec v1, v1s, v1ss;
    v1.SetLinearForm(p1, np, ndotns_loc, dnp);
    v1s.SetLinearForm(dnp.Dot(dns_s), np, np.Dot(dns_s), dnp);
    v1ss.SetLinearForm(dnp.Dot(d2ns_s), np, np.Dot(d2ns_s), dnp);

    gp_Vec v2, v2s;
    v2.SetLinearForm(p2, np, 2 * p1, dnp, ndotns_loc, d2np);
    v2s.SetLinearForm(d2np.Dot(dns_s), np, 2 * dnp.Dot(dns_s), dnp);
    v2s += np.Dot(dns_s) * d2np;

    // Spatial directional derivatives of f_t and f_tt
    Standard_Real dDPrimT_ds = ncrossdn_s.Dot(dnxns) + H.Dot(dnp.Crossed(dns_s));
    Standard_Real fp_s = -dDPrimT_ds * f3_loc + 3.0 * DPrimT * DPrimS * f2_loc * f3_loc;

    Standard_Real d2DPrimT_ds2 = np.Crossed(d2ns_s).Dot(dnxns)
                        + 2.0 * ncrossdn_s.Dot(dnp.Crossed(dns_s))
                        + H.Dot(dnp.Crossed(d2ns_s));
    Standard_Real fp_ss = -d2DPrimT_ds2 * f3_loc - 6.0 * dDPrimT_ds * f2_loc * f_s
                 - DPrimT * (6.0 * f * f_s * f_s + 3.0 * f2_loc * f_ss);

    Standard_Real dDSecnT_ds = 2.0 * dnxns.Dot(dnp.Crossed(dns_s))
                      + ncrossdn_s.Dot(d2np.Crossed(nsi))
                      + H.Dot(d2np.Crossed(dns_s));
    Standard_Real fpp_s = (6.0 * DPrimT * dDPrimT_ds * f2_loc
                  + 6.0 * DPrimT * DPrimT * f * f_s - dDSecnT_ds) * f3_loc
                 + (3.0 * DPrimT * DPrimT * f2_loc - DSecnT) * 3.0 * f2_loc * f_s;

    // d²(dn_t)/ds²
    gp_Vec d2nt_ds2;
    d2nt_ds2.SetLinearForm(fp_ss, v0, 2.0 * fp_s, v0s, fp, v0ss);
    gp_Vec tb;
    tb.SetLinearForm(f_ss, v1, 2.0 * f_s, v1s, f, v1ss);
    d2nt_ds2 += tb;

    // d(d²n_t²)/ds
    gp_Vec dnttt_ds;
    dnttt_ds.SetLinearForm(fpp_s, v0, fpp, v0s, 2.0 * fp_s, v1);
    tb.SetLinearForm(2.0 * fp, v1s, f_s, v2, f, v2s);
    dnttt_ds += tb;

    // Pure temporal d³n/dt³
    Standard_Real p3 = d3np_loc.Dot(nsi);
    gp_Vec v3;
    v3.SetLinearForm(p3, np, 3 * p2, dnp, 3 * p1, d2np);
    v3 += ndotns_loc * d3np_loc;
    Standard_Real DTertT = 3.0 * dnxns.Dot(d2np.Crossed(nsi)) + H.Dot(d3np_loc.Crossed(nsi));
    Standard_Real fppp = -(15.0 * DPrimT * DPrimT * DPrimT * f2_loc * f2_loc
                  - 9.0 * DPrimT * DSecnT * f2_loc + DTertT) * f3_loc;
    gp_Vec d3n_tw;
    d3n_tw.SetLinearForm(fppp, v0, 3.0 * fpp, v1, 3.0 * fp, v2);
    d3n_tw += f * v3;

    // Assemble total d³nor (excluding X''' contribution)
    // d³nor/dt³ = X'''·∂nor/∂X + 3·(X''⊗X')·∂²nor/∂X² + 3·X''·∂²nor/∂X∂t
    //           + d3n_ds3 + 3·d2nt_ds2 + 3·dnttt_ds + d3n_tw
    // The X''' part goes to LHS. The 3·(X''⊗X')·∂²nor + 3·X''·∂²nor/∂X∂t:
    gp_Vec mixNor;
    mixNor.SetLinearForm(sa2 * sa, d2nor_uu, (sa2 * sb + sb2 * sa), d2nor_uv, sb2 * sb, d2nor_vv);
    gp_Vec mixNorT;
    mixNorT.SetLinearForm(sa2, d2nor_ut, sb2, d2nor_vt);

    gp_Vec d3nor_total = 3.0 * mixNor + 3.0 * mixNorT
                       + d3n_ds3 + 3.0 * d2nt_ds2 + 3.0 * dnttt_ds + d3n_tw;
    return d3nor_total;
  };

  gp_Vec d3nor1_tot = computeD3NorTotal(
    nplan_l, dnplan_l, d2nplan_l, d3nplan_l,
    ns1_l, dns1u_l, dns1v_l, d2ns1uu_l, d2ns1uv_l, d2ns1vv_l,
    d4u1_l, d4uuuv1_l, d4uuvv1_l, d4uvvv1_l, d4v1_l,
    d1u1_l, d1v1_l, d2u1_l, d2v1_l, d2uv1_l,
    d3u1_l, d3v1_l, d3uuv1_l, d3uvv1_l,
    a, b, a2, b2,
    d2nor1uu, d2nor1uv, d2nor1vv, d2nor1ut, d2nor1vt);

  gp_Vec d3nor2_tot = computeD3NorTotal(
    nplan_l, dnplan_l, d2nplan_l, d3nplan_l,
    ns2_l, dns2u_l, dns2v_l, d2ns2uu_l, d2ns2uv_l, d2ns2vv_l,
    d4u2_l, d4uuuv2_l, d4uuvv2_l, d4uvvv2_l, d4v2_l,
    d1u2_l, d1v2_l, d2u2_l, d2v2_l, d2uv2_l,
    d3u2_l, d3v2_l, d3uuv2_l, d3uvv2_l,
    c, dd, c2, d2,
    d2nor2uu, d2nor2uv, d2nor2vv, d2nor2ut, d2nor2vt);

  // RHS for X'''
  // Leibniz: d³(n·Q)/dt³ = n'''Q + 3n''Q' + 3n'Q'' + nQ''' = 0
  math_Vector sec3(1, 4);
  temp.SetXYZ(pts1_l.XYZ() - ptgui_l.XYZ());
  sec3(1) = -d3nplan_l.Dot(temp) - 3. * d2nplan_l.Dot(tg1_l - d1gui_l)
          - 3. * dnplan_l.Dot(dtg1_l - d2gui_l) - nplan_l.Dot(3. * mixS1 + d3S1 - d3gui_l);

  temp.SetXYZ(pts2_l.XYZ() - ptgui_l.XYZ());
  sec3(2) = -d3nplan_l.Dot(temp) - 3. * d2nplan_l.Dot(tg2_l - d1gui_l)
          - 3. * dnplan_l.Dot(dtg2_l - d2gui_l) - nplan_l.Dot(3. * mixS2 + d3S2 - d3gui_l);

  // E₃: d³E₃/dt³ = (d2tg₂-d2tg₁)·nor₁ + 3·(dtg₂-dtg₁)·dnor₁_tot
  //              + 3·(tg₂-tg₁)·d2nor₁_full + p₁₂·d3nor₁_tot = 0
  // DEDX(3,:)·X''' from the (d2tg₂-d2tg₁)·nor₁ and p₁₂·X'''·∂nor/∂X terms
  sec3(3) = -(3. * mixS2 + d3S2 - 3. * mixS1 - d3S1).Dot(nor1) - 3. * (dtg2_l - dtg1_l).Dot(dnor1_tot)
          - 3. * (tg2_l - tg1_l).Dot(d2nor1_full) - p12.Dot(d3nor1_tot);

  sec3(4) = -(3. * mixS2 + d3S2 - 3. * mixS1 - d3S1).Dot(nor2) - 3. * (dtg2_l - dtg1_l).Dot(dnor2_tot)
          - 3. * (tg2_l - tg1_l).Dot(d2nor2_full) - p12.Dot(d3nor2_tot);

  Resol.Solve(sec3);
  // sec3 = X'''

  gp_Vec d2tg1_l, d2tg2_l;
  d2tg1_l.SetLinearForm(sec3(1), d1u1_l, sec3(2), d1v1_l, 3., mixS1);
  d2tg1_l += d3S1;
  d2tg2_l.SetLinearForm(sec3(3), d1u2_l, sec3(4), d1v2_l, 3., mixS2);
  d2tg2_l += d3S2;

  // Output
  Poles(lowp)     = pts1_l;
  Poles(lowp + 1) = pts2_l;
  DPoles(lowp)     = tg1_l;
  DPoles(lowp + 1) = tg2_l;
  D2Poles(lowp)     = dtg1_l;
  D2Poles(lowp + 1) = dtg2_l;
  D3Poles(lowp)     = d2tg1_l;
  D3Poles(lowp + 1) = d2tg2_l;

  Poles2d(lowp2d).SetCoord(u1, v1);
  Poles2d(lowp2d + 1).SetCoord(u2, v2);
  DPoles2d(lowp2d).SetCoord(sec1(1), sec1(2));
  DPoles2d(lowp2d + 1).SetCoord(sec1(3), sec1(4));
  D2Poles2d(lowp2d).SetCoord(sec2(1), sec2(2));
  D2Poles2d(lowp2d + 1).SetCoord(sec2(3), sec2(4));
  D3Poles2d(lowp2d).SetCoord(sec3(1), sec3(2));
  D3Poles2d(lowp2d + 1).SetCoord(sec3(3), sec3(4));

  Weights(lowp) = Weights(lowp + 1) = 1.;
  DWeights(lowp) = DWeights(lowp + 1) = 0.;
  D2Weights(lowp) = D2Weights(lowp + 1) = 0.;
  D3Weights(lowp) = D3Weights(lowp + 1) = 0.;

  nplan = old_nplan;
  theD  = old_theD;
  return Standard_True;
}

Standard_Boolean BlendFunc_Ruled::Section(const Blend_Point&    P,
                                          TColgp_Array1OfPnt&   Poles,
                                          TColgp_Array1OfVec&   DPoles,
                                          TColgp_Array1OfPnt2d& Poles2d,
                                          TColgp_Array1OfVec2d& DPoles2d,
                                          TColStd_Array1OfReal& Weights,
                                          TColStd_Array1OfReal& DWeights)
{
  Standard_Integer lowp = Poles.Lower(), lowp2d = Poles2d.Lower();
  Standard_Real    u, v;


  Poles(lowp)     = P.PointOnS1();
  Poles(lowp + 1) = P.PointOnS2();

  P.ParametersOnS1(u, v);
  Poles2d(lowp2d).SetCoord(u, v);
  P.ParametersOnS2(u, v);
  Poles2d(lowp2d + 1).SetCoord(u, v);

  Weights(lowp)     = 1.;
  Weights(lowp + 1) = 1.;

  if (!P.IsTangencyPoint())
  {

    DPoles(lowp)     = P.TangentOnS1();
    DPoles(lowp + 1) = P.TangentOnS2();

    DPoles2d(lowp2d)     = P.Tangent2dOnS1();
    DPoles2d(lowp2d + 1) = P.Tangent2dOnS2();

    DWeights(lowp)     = 0.;
    DWeights(lowp + 1) = 0.;

    return Standard_True;
  }

  return Standard_False;
}

void BlendFunc_Ruled::Section(const Blend_Point&    P,
                              TColgp_Array1OfPnt&   Poles,
                              TColgp_Array1OfPnt2d& Poles2d,
                              TColStd_Array1OfReal& Weights)
{
  Standard_Integer lowp = Poles.Lower(), lowp2d = Poles2d.Lower();
  Standard_Real    u, v;

  Poles(lowp)     = P.PointOnS1();
  Poles(lowp + 1) = P.PointOnS2();

  P.ParametersOnS1(u, v);
  Poles2d(lowp2d).SetCoord(u, v);
  P.ParametersOnS2(u, v);
  Poles2d(lowp2d + 1).SetCoord(u, v);

  Weights(lowp)     = 1.;
  Weights(lowp + 1) = 1.;
}

gp_Ax1 BlendFunc_Ruled::AxeRot(const Standard_Real Prm)
{
  gp_Ax1 axrot;
  gp_Vec dirax, dnplan;
  gp_Pnt oriax;

  curv->D2(Prm, ptgui, d1gui, d2gui);

  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  dirax = nplan.Crossed(dnplan);
  axrot.SetDirection(dirax);
  oriax.SetXYZ(ptgui.XYZ() + (normtg / dnplan.Magnitude()) * dnplan.Normalized().XYZ());
  axrot.SetLocation(oriax);
  return axrot;
}

void BlendFunc_Ruled::Resolution(const Standard_Integer IC2d,
                                 const Standard_Real    Tol,
                                 Standard_Real&         TolU,
                                 Standard_Real&         TolV) const
{
  if (IC2d == 1)
  {
    TolU = surf1->UResolution(Tol);
    TolV = surf1->VResolution(Tol);
  }
  else
  {
    TolU = surf2->UResolution(Tol);
    TolV = surf2->VResolution(Tol);
  }
}
