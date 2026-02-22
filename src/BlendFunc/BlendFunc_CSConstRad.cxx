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

// Modified 10/09/1996 PMN Ajout de (Nb)Intervalles, IsRationnal
//                       + Utilisation de GeomFill::GetCircle dans Section.

#include <Adaptor3d_Curve.hxx>
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_CSConstRad.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <gp_Circ.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>

// Helper: compute projected normal nor = f*v where f=1/||nplan x ns||, v=ndotns*nplan-ns,
// along with first and second partial derivatives w.r.t. surface params (u,v) and guide param (t).
static void CSConst_ComputeProjectedNormalD2(const gp_Vec& npl,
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

  gp_Vec nxdnsu = npl.Crossed(dns_u);
  gp_Vec nxdnsv = npl.Crossed(dns_v);
  gp_Vec dnxns  = dnpl.Crossed(ns);

  Standard_Real DPu = H.Dot(nxdnsu);
  Standard_Real DPv = H.Dot(nxdnsv);
  Standard_Real DPt = H.Dot(dnxns);

  Standard_Real fu = -DPu * f3;
  Standard_Real fv = -DPv * f3;
  Standard_Real ft = -DPt * f3;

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

//=================================================================================================

BlendFunc_CSConstRad::BlendFunc_CSConstRad(const Handle(Adaptor3d_Surface)& S,
                                           const Handle(Adaptor3d_Curve)&   C,
                                           const Handle(Adaptor3d_Curve)&   CG)
    :

      surf(S),
      curv(C),
      guide(CG),
      prmc(0.0),
      istangent(Standard_True),
      ray(0.0),
      choix(0),
      normtg(0.0),
      theD(0.0),
      maxang(RealFirst()),
      minang(RealLast()),
      mySShape(BlendFunc_Rational)
{
  myTConv = Convert_TgtThetaOver2;
}

//=================================================================================================

Standard_Integer BlendFunc_CSConstRad::NbEquations() const
{
  return 3;
}

//=================================================================================================

void BlendFunc_CSConstRad::Set(const Standard_Real Radius, const Standard_Integer Choix)
{
  choix = Choix;
  ray   = -Abs(Radius);
}

//=================================================================================================

void BlendFunc_CSConstRad::Set(const BlendFunc_SectionShape TypeSection)
{
  mySShape = TypeSection;
}

//=================================================================================================

void BlendFunc_CSConstRad::Set(const Standard_Real Param)
{
  guide->D2(Param, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  theD   = -(nplan.XYZ().Dot(ptgui.XYZ()));
}

//=================================================================================================

void BlendFunc_CSConstRad::Set(const Standard_Real, const Standard_Real)
{
  throw Standard_NotImplemented("BlendFunc_CSConstRad::Set");
}

//=================================================================================================

void BlendFunc_CSConstRad::GetTolerance(math_Vector& Tolerance, const Standard_Real Tol) const
{
  Tolerance(1) = surf->UResolution(Tol);
  Tolerance(2) = surf->VResolution(Tol);
  Tolerance(3) = curv->Resolution(Tol);
}

//=================================================================================================

void BlendFunc_CSConstRad::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf->FirstUParameter();
  InfBound(2) = surf->FirstVParameter();
  InfBound(3) = curv->FirstParameter();
  SupBound(1) = surf->LastUParameter();
  SupBound(2) = surf->LastVParameter();
  SupBound(3) = curv->LastParameter();

  if (!Precision::IsInfinite(InfBound(1)) && !Precision::IsInfinite(SupBound(1)))
  {
    const Standard_Real range = (SupBound(1) - InfBound(1));
    InfBound(1) -= range;
    SupBound(1) += range;
  }
  if (!Precision::IsInfinite(InfBound(2)) && !Precision::IsInfinite(SupBound(2)))
  {
    const Standard_Real range = (SupBound(2) - InfBound(2));
    InfBound(2) -= range;
    SupBound(2) += range;
  }
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::IsSolution(const math_Vector& Sol, const Standard_Real Tol)
{
  math_Vector valsol(1, 3), secmember(1, 3);
  math_Matrix gradsol(1, 3, 1, 3);

  gp_Vec        dnplan, d1u1, d1v1, d1, temp, ns, ns2, ncrossns, resul;
  Standard_Real norm, ndotns, grosterme;
  Standard_Real Cosa, Sina, Angle;

  Values(Sol, valsol, gradsol);
  if (Abs(valsol(1)) <= Tol && Abs(valsol(2)) <= Tol && Abs(valsol(3)) <= Tol * Tol)
  {

    // Calcul des tangentes

    pt2d = gp_Pnt2d(Sol(1), Sol(2));
    prmc = Sol(3);
    surf->D1(Sol(1), Sol(2), pts, d1u1, d1v1);
    curv->D1(Sol(3), ptc, d1);
    dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

    temp.SetXYZ(pts.XYZ() - ptgui.XYZ());
    secmember(1) = normtg - dnplan.Dot(temp);

    temp.SetXYZ(ptc.XYZ() - ptgui.XYZ());
    secmember(2) = normtg - dnplan.Dot(temp);

    ns       = d1u1.Crossed(d1v1);
    ncrossns = nplan.Crossed(ns);
    ndotns   = nplan.Dot(ns);
    norm     = ncrossns.Magnitude();

    grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
    temp.SetLinearForm(ray / norm * (dnplan.Dot(ns) - grosterme * ndotns),
                       nplan,
                       ray * ndotns / norm,
                       dnplan,
                       ray * grosterme / norm,
                       ns);

    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
    resul.SetLinearForm(ray, ns, gp_Vec(ptc, pts));
    secmember(3) = -2. * (temp.Dot(resul));

    math_Gauss Resol(gradsol);
    if (Resol.IsDone())
    {

      Resol.Solve(secmember);

      tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tgc = secmember(3) * d1;
      tg2d.SetCoord(secmember(1), secmember(2));
      istangent = Standard_False;
    }
    else
    {
      istangent = Standard_True;
    }
    // mise a jour de maxang

    ns2 = -resul.Normalized();

    Cosa = ns.Dot(ns2);
    Sina = nplan.Dot(ns.Crossed(ns2));
    if (choix % 2 != 0)
    {
      Sina = -Sina; // nplan est change en -nplan
    }

    Angle = ACos(Cosa);
    if (Sina < 0.)
    {
      Angle = 2. * M_PI - Angle;
    }

    if (Angle > maxang)
    {
      maxang = Angle;
    }
    if (Angle < minang)
    {
      minang = Angle;
    }

    return Standard_True;
  }
  istangent = Standard_True;
  return Standard_False;
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::Value(const math_Vector& X, math_Vector& F)
{
  gp_Vec d1u1, d1v1;
  surf->D1(X(1), X(2), pts, d1u1, d1v1);
  ptc = curv->Value(X(3));

  F(1) = nplan.XYZ().Dot(pts.XYZ()) + theD;
  F(2) = nplan.XYZ().Dot(ptc.XYZ()) + theD;

  gp_Vec              vref, ns = d1u1.Crossed(d1v1);
  const Standard_Real norm = nplan.Crossed(ns).Magnitude();
  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);
  vref.SetLinearForm(ray, ns, gp_Vec(ptc, pts));

  F(3) = vref.SquareMagnitude() - ray * ray;

  pt2d = gp_Pnt2d(X(1), X(2));
  return Standard_True;
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::Derivatives(const math_Vector& X, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1;
  gp_Vec ns, ncrossns, resul, temp, vref;

  Standard_Real norm, ndotns, grosterme;

  surf->D2(X(1), X(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(X(3), ptc, d1);

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);
  D(1, 3) = 0.;

  D(2, 1) = 0.;
  D(2, 2) = 0.;
  D(2, 3) = nplan.Dot(d1);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  norm     = ncrossns.Magnitude();
  ndotns   = nplan.Dot(ns);

  vref.SetLinearForm(ndotns, nplan, -1., ns);
  vref.Divide(norm);
  vref.SetLinearForm(ray, vref, gp_Vec(ptc, pts));

  // Derivee par rapport a u1
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1u1);

  D(3, 1) = 2. * (resul.Dot(vref));

  // Derivee par rapport a v1
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1v1);

  D(3, 2) = 2. * (resul.Dot(vref));

  D(3, 3) = -2. * (d1.Dot(vref));

  pt2d = gp_Pnt2d(X(1), X(2));
  return Standard_True;
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d1;
  gp_Vec d2u1, d2v1, d2uv1;
  gp_Vec ns, ncrossns, resul, temp, vref;

  Standard_Real norm, ndotns, grosterme;

  surf->D2(X(1), X(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(X(3), ptc, d1);

  F(1) = nplan.XYZ().Dot(pts.XYZ()) + theD;
  F(2) = nplan.XYZ().Dot(ptc.XYZ()) + theD;

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);
  D(1, 3) = 0.;

  D(2, 1) = 0.;
  D(2, 2) = 0.;
  D(2, 3) = nplan.Dot(d1);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  norm     = ncrossns.Magnitude();
  ndotns   = nplan.Dot(ns);

  vref.SetLinearForm(ndotns, nplan, -1., ns);
  vref.Divide(norm);
  vref.SetLinearForm(ray, vref, gp_Vec(ptc, pts));

  F(3) = vref.SquareMagnitude() - ray * ray;

  // Derivee par rapport a u1
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1u1);

  D(3, 1) = 2. * (resul.Dot(vref));

  // Derivee par rapport a v1
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1v1);

  D(3, 2) = 2. * (resul.Dot(vref));

  D(3, 3) = -2. * (d1.Dot(vref));

  pt2d = gp_Pnt2d(X(1), X(2));
  return Standard_True;
}

//=================================================================================================

const gp_Pnt& BlendFunc_CSConstRad::PointOnS() const
{
  return pts;
}

//=================================================================================================

const gp_Pnt& BlendFunc_CSConstRad::PointOnC() const
{
  return ptc;
}

//=================================================================================================

const gp_Pnt2d& BlendFunc_CSConstRad::Pnt2d() const
{
  return pt2d;
}

//=================================================================================================

Standard_Real BlendFunc_CSConstRad::ParameterOnC() const
{
  return prmc;
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BlendFunc_CSConstRad::TangentOnS() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSConstRad::TangentOnS");
  return tgs;
}

//=================================================================================================

const gp_Vec& BlendFunc_CSConstRad::TangentOnC() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSConstRad::TangentOnC");
  return tgc;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_CSConstRad::Tangent2d() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSConstRad::Tangent2d");
  return tg2d;
}

//=================================================================================================

void BlendFunc_CSConstRad::Tangent(const Standard_Real U,
                                   const Standard_Real V,
                                   gp_Vec&             TgS,
                                   gp_Vec&             NmS) const
{
  gp_Pnt bid;
  gp_Vec d1u, d1v;
  surf->D1(U, V, bid, d1u, d1v);

  gp_Vec ns;
  NmS = ns = d1u.Crossed(d1v);

  const Standard_Real norm = nplan.Crossed(ns).Magnitude();
  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);

  gp_Pnt Center(bid.XYZ() + ray * ns.XYZ());
  TgS = nplan.Crossed(gp_Vec(Center, bid));
  if (choix % 2 == 1)
    TgS.Reverse();
}

//=================================================================================================

void BlendFunc_CSConstRad::Section(const Standard_Real Param,
                                   const Standard_Real U,
                                   const Standard_Real V,
                                   const Standard_Real W,
                                   Standard_Real&      Pdeb,
                                   Standard_Real&      Pfin,
                                   gp_Circ&            C)
{
  gp_Vec        d1u1, d1v1;
  gp_Vec        ns;
  Standard_Real norm;
  gp_Pnt        Center;

  guide->D1(Param, ptgui, d1gui);
  nplan = d1gui.Normalized();

  surf->D1(U, V, pts, d1u1, d1v1);
  ptc = curv->Value(W);

  ns = d1u1.Crossed(d1v1);

  norm = nplan.Crossed(ns).Magnitude();
  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);
  Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
  C.SetRadius(Abs(ray));

  if (choix % 2 == 0)
  {
    C.SetPosition(gp_Ax2(Center, nplan, ns));
  }
  else
  {
    C.SetPosition(gp_Ax2(Center, nplan.Reversed(), ns));
  }
  Pdeb = 0.;
  Pfin = ElCLib::Parameter(C, ptc);
}

Standard_Boolean BlendFunc_CSConstRad::Section(const Blend_Point&            P,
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
  // Call D3 Section and discard the D3 arrays
  Standard_Integer np = Poles.Length(), nw = Weights.Length(), np2 = Poles2d.Length();
  TColgp_Array1OfVec   d3p(Poles.Lower(), Poles.Lower() + np - 1);
  TColgp_Array1OfVec2d d3p2(Poles2d.Lower(), Poles2d.Lower() + np2 - 1);
  TColStd_Array1OfReal   d3w(Weights.Lower(), Weights.Lower() + nw - 1);
  return Section(P, Poles, DPoles, D2Poles, d3p, Poles2d, DPoles2d, D2Poles2d, d3p2,
                 Weights, DWeights, D2Weights, d3w);
}

Standard_Boolean BlendFunc_CSConstRad::Section(const Blend_Point&            P,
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
  gp_Vec  d1u1, d1v1, d2u1, d2v1, d2uv1, d1;
  gp_Vec  ns, ns2, dnplan_l, d2nplan_l, d3nplan_l, dnw, dn2w;
  gp_Vec  d2nw, d2n2w, d3nw, d3n2w;
  gp_Vec  ncrossns;
  gp_Vec  resulu, resulv, temp, tgct, resul;
  gp_Pnt  Center;
  Standard_Real  norm, ndotns, grosterme;

  math_Vector sol(1, 3), valsol(1, 3), secmember(1, 3);
  math_Matrix gradsol(1, 3, 1, 3);

  Standard_Real prm = P.Parameter();
  Standard_Integer    low = Poles.Lower();
  Standard_Integer    upp = Poles.Upper();
  Standard_Boolean   istgt;

  // Evaluate guide to D3 + 4th derivative
  gp_Pnt ptgui_l;
  gp_Vec d1gui_l, d2gui_l, d3gui_l;
  guide->D3(prm, ptgui_l, d1gui_l, d2gui_l, d3gui_l);
  gp_Vec d4gui_l = guide->DN(prm, 4);
  Standard_Real normtg_l = d1gui_l.Magnitude();
  gp_Vec nplan_l  = d1gui_l.Normalized();
  Standard_Real invntg   = 1.0 / normtg_l;
  Standard_Real A        = nplan_l.Dot(d2gui_l);

  dnplan_l.SetLinearForm(invntg, d2gui_l, -invntg * A, nplan_l);
  Standard_Real dinvntg = -A * invntg * invntg;
  d2nplan_l.SetLinearForm(invntg, d3gui_l, dinvntg, d2gui_l);
  Standard_Real aux = dinvntg * A + invntg * (dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l));
  d2nplan_l.SetLinearForm(-invntg * A, dnplan_l, -aux, nplan_l, d2nplan_l);

  // d3nplan
  Standard_Real d2invntg;
  {
    Standard_Real alpha  = A;
    Standard_Real dalpha = dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l);
    d2invntg      = -dalpha * invntg * invntg - alpha * 2.0 * invntg * dinvntg;
    gp_Vec t1, t2, t3, t4;
    t1.SetLinearForm(dinvntg, d3gui_l, invntg, d4gui_l);
    t2.SetLinearForm(d2invntg, d2gui_l, dinvntg, d3gui_l);
    t3.SetLinearForm(-dinvntg * alpha - invntg * dalpha, dnplan_l, -invntg * alpha, d2nplan_l);
    Standard_Real daux = d2invntg * alpha + 2.0 * dinvntg * dalpha
                + invntg * (d2nplan_l.Dot(d2gui_l) + 2.0 * dnplan_l.Dot(d3gui_l) + nplan_l.Dot(d4gui_l));
    t4.SetLinearForm(-daux, nplan_l, -aux, dnplan_l);
    d3nplan_l = t1 + t2 + t3 + t4;
  }

  P.ParametersOnS(sol(1), sol(2));
  sol(3) = P.ParameterOnC();

  // Evaluate surface D2, curve D1 (for Jacobian)
  surf->D2(sol(1), sol(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(sol(3), ptc, d1);

  // Set member nplan for Values to work
  normtg = normtg_l;
  nplan  = nplan_l;
  theD   = -(nplan_l.XYZ().Dot(ptgui_l.XYZ()));

  Values(sol, valsol, gradsol);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan_l.Crossed(ns);
  ndotns   = nplan_l.Dot(ns);
  norm     = ncrossns.Magnitude();

  // ∂n₁/∂t (at fixed X)
  grosterme = ncrossns.Dot(dnplan_l.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan_l.Dot(ns) - grosterme * ndotns) / norm, nplan_l, ndotns / norm, dnplan_l,
                    grosterme / norm, ns);

  temp.SetLinearForm(ndotns / norm, nplan_l, -1. / norm, ns);
  resul.SetLinearForm(ray, temp, gp_Vec(ptc, pts));

  // RHS for X'
  temp.SetXYZ(pts.XYZ() - ptgui_l.XYZ());
  secmember(1) = normtg_l - dnplan_l.Dot(temp);
  temp.SetXYZ(ptc.XYZ() - ptgui_l.XYZ());
  secmember(2) = normtg_l - dnplan_l.Dot(temp);
  secmember(3) = -2. * ray * (dnw.Dot(resul));

  math_Gauss Resol(gradsol);
  if (Resol.IsDone())
  {
    Resol.Solve(secmember);
    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = secmember(3) * d1;

    // ∂n₁/∂u and ∂n₁/∂v
    temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    grosterme = ncrossns.Dot(nplan_l.Crossed(temp)) / norm / norm;
    resulu.SetLinearForm(-(grosterme * ndotns - nplan_l.Dot(temp)) / norm, nplan_l, grosterme / norm,
                         ns, -1. / norm, temp);

    temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    grosterme = ncrossns.Dot(nplan_l.Crossed(temp)) / norm / norm;
    resulv.SetLinearForm(-(grosterme * ndotns - nplan_l.Dot(temp)) / norm, nplan_l, grosterme / norm,
                         ns, -1. / norm, temp);

    // Total first derivative of n₁
    dnw.SetLinearForm(secmember(1), resulu, secmember(2), resulv, dnw);
    ns.SetLinearForm(ndotns / norm, nplan_l, -1. / norm, ns);

    // n₂ direction and its derivative (from center to curve point)
    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    norm = resul.Magnitude();
    dn2w.Divide(norm);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    // === Analytic D2 computation ===
    // Upgrade surface evaluation to D3 and curve to D2
    gp_Pnt pts_d3;
    gp_Vec d3u1, d3v1, d3uuv1, d3uvv1;
    {
      gp_Vec du, dv, duu, dvv, duv;
      surf->D3(sol(1), sol(2), pts_d3, du, dv, duu, dvv, duv, d3u1, d3v1, d3uuv1, d3uvv1);
    }
    gp_Vec d1c2, d2c;
    {
      gp_Pnt pc;
      curv->D2(sol(3), pc, d1c2, d2c);
    }

    Standard_Real sa = secmember(1), sb = secmember(2), sc = secmember(3);

    // Unnormalized normal second partial derivatives
    gp_Vec dns_u = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    gp_Vec dns_v = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    gp_Vec d2ns_uu, d2ns_uv, d2ns_vv;
    d2ns_uu.SetLinearForm(1., d3u1.Crossed(d1v1), 2., d2u1.Crossed(d2uv1));
    d2ns_uu += d1u1.Crossed(d3uuv1);
    d2ns_uv = d3uuv1.Crossed(d1v1) + d2u1.Crossed(d2v1) + d1u1.Crossed(d3uvv1);
    d2ns_vv.SetLinearForm(1., d3uvv1.Crossed(d1v1), 2., d2uv1.Crossed(d2v1));
    d2ns_vv += d1u1.Crossed(d3v1);

    // Rebuild ns as unnormalized (before it was modified to normalized)
    gp_Vec ns_raw = d1u1.Crossed(d1v1);

    // Second partial derivatives of n1 using ComputeProjectedNormalD2 helper
    gp_Vec nw, dnw_u, dnw_v, dnw_t, d2nw_uu, d2nw_uv, d2nw_vv, d2nw_ut, d2nw_vt, d2nw_tt;
    CSConst_ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns_raw, dns_u, dns_v,
                             d2ns_uu, d2ns_uv, d2ns_vv, nw, dnw_u, dnw_v, dnw_t,
                             d2nw_uu, d2nw_uv, d2nw_vv, d2nw_ut, d2nw_vt, d2nw_tt);

    // Total D2 of n1 (excluding X'' terms)
    gp_Vec d2nw_tot;
    d2nw_tot.SetLinearForm(sa * sa, d2nw_uu, 2 * sa * sb, d2nw_uv, sb * sb, d2nw_vv);
    gp_Vec tmp2;
    tmp2.SetLinearForm(2 * sa, d2nw_ut, 2 * sb, d2nw_vt, 1., d2nw_tt);
    d2nw_tot += tmp2;

    // Surface acceleration from X'^2
    gp_Vec d2S;
    d2S.SetLinearForm(sa * sa, d2u1, 2 * sa * sb, d2uv1, sb * sb, d2v1);

    // Curve acceleration
    gp_Vec d2C = sc * sc * d2c;

    // Build RHS for X'' from d²E/dt² = 0
    // E1: nplan·(pts - ptgui) + D = 0
    Standard_Real dnormtg = A;
    math_Vector sec2(1, 3);
    temp.SetXYZ(pts.XYZ() - ptgui_l.XYZ());
    sec2(1) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tgs) - nplan_l.Dot(d2S);
    // E2: nplan·(ptc - ptgui) + D = 0
    temp.SetXYZ(ptc.XYZ() - ptgui_l.XYZ());
    sec2(2) = dnormtg - d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tgc) - nplan_l.Dot(d2C);
    // E3: ||ray*n1 + (ptc,pts)||² - ray² = 0 -> derivative uses resul = ray*n1 + vec(ptc,pts)
    gp_Vec dnw_tot;
    dnw_tot.SetLinearForm(sa, dnw_u, sb, dnw_v, 1., dnw_t);
    gp_Vec dResul;
    dResul.SetLinearForm(ray, dnw_tot, tgs);
    dResul -= tgc;
    // d²resul_tot (excluding X'' terms): ray*(d2nw_tot) + d2S - d2C
    gp_Vec d2Resul_noXpp;
    d2Resul_noXpp.SetLinearForm(ray, d2nw_tot, 1., d2S);
    d2Resul_noXpp -= d2C;
    sec2(3) = -2. * (dResul.SquareMagnitude() + resul.Dot(d2Resul_noXpp));

    Resol.Solve(sec2);
    // sec2 = X''
    Standard_Real sa2 = sec2(1), sb2 = sec2(2), sc2 = sec2(3);

    gp_Vec dtgs, dtgc;
    dtgs.SetLinearForm(sa2, d1u1, sb2, d1v1, 1., d2S);
    dtgc = sc2 * d1 + sc * sc * d2c;

    // Full D2 of n1 including X'' terms
    d2nw.SetLinearForm(sa2, dnw_u, sb2, dnw_v);
    d2nw += d2nw_tot;

    // n2 direction second derivative (from center to curve point)
    // resul = ray*ns + vec(ptc,pts), ns2 = -resul.Normalized(), dn2w already computed
    Standard_Real normResul = resul.Magnitude();
    gp_Vec dResulFull = dResul;
    dResulFull += sa2 * ray * dnw_u + sb2 * ray * dnw_v; // X'' contribution to ray*dnw
    // Actually we need full second derivative of resul
    gp_Vec d2ResulFull;
    d2ResulFull.SetLinearForm(ray, d2nw, 1., dtgs);
    d2ResulFull -= dtgc;
    // d²(ns2)/dt² = d²(-resul/||resul||)/dt²
    // d(ns2)/dt = -(dResul/||resul|| - resul*(resul·dResul)/||resul||³)
    //           = -(dResul - ns2*(ns2·dResul))*(-1/||resul||) -> = dn2w (already computed)
    // Rebuild dResulFull properly (full first derivative of resul):
    gp_Vec dResulTotal;
    dResulTotal.SetLinearForm(ray, dnw, tgs);
    dResulTotal -= tgc;
    Standard_Real invNR = 1.0 / normResul;
    // D2 of ns2 = -resul/||resul|| using recursive unit-vector formula
    // e = -ns2 = resul/||resul|| = minusNs2
    // de = invNR*(dR - e*(e·dR)) = -dn2w
    // d2e = invNR*(d2R - e*(e·d2R) - 2*de*(e·dR))
    gp_Vec minusNs2 = -1.0 * ns2; // = resul/||resul||
    Standard_Real rdr2 = minusNs2.Dot(dResulTotal);
    Standard_Real rdr3 = minusNs2.Dot(d2ResulFull);
    d2n2w.SetLinearForm(-invNR, d2ResulFull, invNR * rdr3, minusNs2);
    d2n2w += 2.0 * rdr2 * invNR * dn2w;

    // === Analytic D3 computation ===
    // Surface D4 evaluations
    gp_Vec d4u1_l = surf->DN(sol(1), sol(2), 4, 0);
    gp_Vec d4uuuv1_l = surf->DN(sol(1), sol(2), 3, 1);
    gp_Vec d4uuvv1_l = surf->DN(sol(1), sol(2), 2, 2);
    gp_Vec d4uvvv1_l = surf->DN(sol(1), sol(2), 1, 3);
    gp_Vec d4v1_l = surf->DN(sol(1), sol(2), 0, 4);

    // Curve D3
    gp_Vec d3c;
    {
      gp_Pnt pc3;
      gp_Vec dc1_3, dc2_3;
      curv->D3(sol(3), pc3, dc1_3, dc2_3, d3c);
    }

    // Third directional derivative of unnormalized normal N = d1u x d1v
    gp_Vec dns_s;
    dns_s.SetLinearForm(sa, dns_u, sb, dns_v);
    gp_Vec d2ns_s;
    d2ns_s.SetLinearForm(sa * sa, d2ns_uu, 2 * sa * sb, d2ns_uv, sb * sb, d2ns_vv);

    gp_Vec Nuuu = d4u1_l.Crossed(d1v1) + 3.0 * d3u1.Crossed(d2uv1)
                + 3.0 * d2u1.Crossed(d3uuv1) + d1u1.Crossed(d4uuuv1_l);
    gp_Vec Nuuv = d4uuuv1_l.Crossed(d1v1) + d3u1.Crossed(d2v1) + d3uuv1.Crossed(d2uv1)
                + 2.0 * d2u1.Crossed(d3uvv1) + d1u1.Crossed(d4uuvv1_l);
    gp_Vec Nuvv = d4uuvv1_l.Crossed(d1v1) + 2.0 * d3uuv1.Crossed(d2v1) + d2u1.Crossed(d3v1)
                + d2uv1.Crossed(d3uvv1) + d1u1.Crossed(d4uvvv1_l);
    gp_Vec Nvvv = d4uvvv1_l.Crossed(d1v1) + 3.0 * d3uvv1.Crossed(d2v1)
                + 3.0 * d2uv1.Crossed(d3v1) + d1u1.Crossed(d4v1_l);
    gp_Vec d3ns_s;
    d3ns_s.SetLinearForm(sa * sa * sa, Nuuu, 3 * sa * sa * sb, Nuuv, 3 * sa * sb * sb, Nuvv);
    d3ns_s += sb * sb * sb * Nvvv;

    // Faa di Bruno normalization chain for n1
    gp_Vec H = nplan_l.Crossed(ns_raw);
    Standard_Real f_inv = H.Magnitude();
    if (f_inv < 1e-15) f_inv = 1.0; else f_inv = 1.0 / f_inv;
    Standard_Real f_v = f_inv, f2_v = f_v * f_v, f3_v = f2_v * f_v;

    gp_Vec v0, v0s, v0ss, v0sss;
    v0.SetLinearForm(ndotns, nplan_l, -1.0, ns_raw);
    v0s.SetLinearForm(nplan_l.Dot(dns_s), nplan_l, -1.0, dns_s);
    v0ss.SetLinearForm(nplan_l.Dot(d2ns_s), nplan_l, -1.0, d2ns_s);
    v0sss.SetLinearForm(nplan_l.Dot(d3ns_s), nplan_l, -1.0, d3ns_s);

    gp_Vec nxdns = nplan_l.Crossed(dns_s);
    Standard_Real DPrimS = H.Dot(nxdns);
    Standard_Real DSecnS = nxdns.SquareMagnitude() + H.Dot(nplan_l.Crossed(d2ns_s));
    Standard_Real DTertS = 3.0 * nxdns.Dot(nplan_l.Crossed(d2ns_s)) + H.Dot(nplan_l.Crossed(d3ns_s));
    Standard_Real f_s   = -DPrimS * f3_v;
    Standard_Real f_ss  = (3.0 * DPrimS * DPrimS * f2_v - DSecnS) * f3_v;
    Standard_Real f_sss = -(15.0 * DPrimS * DPrimS * DPrimS * f2_v * f2_v
                   - 9.0 * DPrimS * DSecnS * f2_v + DTertS) * f3_v;

    gp_Vec d3n_ds3;
    d3n_ds3.SetLinearForm(f_sss, v0, 3.0 * f_ss, v0s, 3.0 * f_s, v0ss);
    d3n_ds3 += f_v * v0sss;

    // t-derivatives of f and v for mixed terms
    gp_Vec dnxns = dnplan_l.Crossed(ns_raw);
    Standard_Real DPrimT = H.Dot(dnxns);
    Standard_Real DSecnT = dnxns.SquareMagnitude() + H.Dot(d2nplan_l.Crossed(ns_raw));
    Standard_Real fp  = -DPrimT * f3_v;
    Standard_Real fpp = (3.0 * DPrimT * DPrimT * f2_v - DSecnT) * f3_v;

    Standard_Real p1 = dnplan_l.Dot(ns_raw), p2 = d2nplan_l.Dot(ns_raw);
    gp_Vec v1_v, v1s, v1ss;
    v1_v.SetLinearForm(p1, nplan_l, ndotns, dnplan_l);
    v1s.SetLinearForm(dnplan_l.Dot(dns_s), nplan_l, nplan_l.Dot(dns_s), dnplan_l);
    v1ss.SetLinearForm(dnplan_l.Dot(d2ns_s), nplan_l, nplan_l.Dot(d2ns_s), dnplan_l);

    gp_Vec v2_v, v2s;
    v2_v.SetLinearForm(p2, nplan_l, 2 * p1, dnplan_l, ndotns, d2nplan_l);
    v2s.SetLinearForm(d2nplan_l.Dot(dns_s), nplan_l, 2 * dnplan_l.Dot(dns_s), dnplan_l);
    v2s += nplan_l.Dot(dns_s) * d2nplan_l;

    // Spatial directional derivatives of f_t and f_tt
    Standard_Real dDPrimT_ds = nxdns.Dot(dnxns) + H.Dot(dnplan_l.Crossed(dns_s));
    Standard_Real fp_s = -dDPrimT_ds * f3_v + 3.0 * DPrimT * DPrimS * f2_v * f3_v;

    Standard_Real d2DPrimT_ds2 = nplan_l.Crossed(d2ns_s).Dot(dnxns)
                        + 2.0 * nxdns.Dot(dnplan_l.Crossed(dns_s))
                        + H.Dot(dnplan_l.Crossed(d2ns_s));
    Standard_Real fp_ss = -d2DPrimT_ds2 * f3_v - 6.0 * dDPrimT_ds * f2_v * f_s
                 - DPrimT * (6.0 * f_v * f_s * f_s + 3.0 * f2_v * f_ss);

    Standard_Real dDSecnT_ds = 2.0 * dnxns.Dot(dnplan_l.Crossed(dns_s))
                      + nxdns.Dot(d2nplan_l.Crossed(ns_raw))
                      + H.Dot(d2nplan_l.Crossed(dns_s));
    Standard_Real fpp_s = (6.0 * DPrimT * dDPrimT_ds * f2_v
                  + 6.0 * DPrimT * DPrimT * f_v * f_s - dDSecnT_ds) * f3_v
                 + (3.0 * DPrimT * DPrimT * f2_v - DSecnT) * 3.0 * f2_v * f_s;

    gp_Vec d2nt_ds2;
    d2nt_ds2.SetLinearForm(fp_ss, v0, 2.0 * fp_s, v0s, fp, v0ss);
    gp_Vec tb;
    tb.SetLinearForm(f_ss, v1_v, 2.0 * f_s, v1s, f_v, v1ss);
    d2nt_ds2 += tb;

    gp_Vec dnttt_ds;
    dnttt_ds.SetLinearForm(fpp_s, v0, fpp, v0s, 2.0 * fp_s, v1_v);
    tb.SetLinearForm(2.0 * fp, v1s, f_s, v2_v, f_v, v2s);
    dnttt_ds += tb;

    // Pure temporal d³n/dt³
    Standard_Real p3 = d3nplan_l.Dot(ns_raw);
    gp_Vec v3;
    v3.SetLinearForm(p3, nplan_l, 3 * p2, dnplan_l, 3 * p1, d2nplan_l);
    v3 += ndotns * d3nplan_l;
    Standard_Real DTertT = 3.0 * dnxns.Dot(d2nplan_l.Crossed(ns_raw)) + H.Dot(d3nplan_l.Crossed(ns_raw));
    Standard_Real fppp = -(15.0 * DPrimT * DPrimT * DPrimT * f2_v * f2_v
                  - 9.0 * DPrimT * DSecnT * f2_v + DTertT) * f3_v;
    gp_Vec d3n_tw;
    d3n_tw.SetLinearForm(fppp, v0, 3.0 * fpp, v1_v, 3.0 * fp, v2_v);
    d3n_tw += f_v * v3;

    // Mixed X''⊗X' contribution to ∂²n/∂X² and X''·∂²n/∂X∂t
    gp_Vec mixNw;
    mixNw.SetLinearForm(sa2 * sa, d2nw_uu, (sa2 * sb + sb2 * sa), d2nw_uv, sb2 * sb, d2nw_vv);
    gp_Vec mixNwT;
    mixNwT.SetLinearForm(sa2, d2nw_ut, sb2, d2nw_vt);

    // Assemble total d³n1 (excluding X''' contribution)
    d3nw = 3.0 * mixNw + 3.0 * mixNwT + d3n_ds3 + 3.0 * d2nt_ds2 + 3.0 * dnttt_ds + d3n_tw;

    // Surface point third and mixed derivatives
    gp_Vec d3S;
    d3S.SetLinearForm(sa * sa * sa, d3u1, 3 * sa * sa * sb, d3uuv1, 3 * sa * sb * sb, d3uvv1);
    d3S += sb * sb * sb * d3v1;
    gp_Vec mixS;
    mixS.SetLinearForm(sa2 * sa, d2u1, (sa2 * sb + sb2 * sa), d2uv1, sb2 * sb, d2v1);

    // Curve third total derivative (chain rule through X(3))
    // d(ptc)/dt = sc*d1, d²(ptc)/dt² = sc2*d1 + sc²*d2c
    // d³(ptc)/dt³ = sc3*d1 + 3*sc2*sc*d2c + sc³*d3c  (sc3 = X'''(3) -> goes to LHS)
    // Non-X''' part:
    gp_Vec d3C_noXppp = 3.0 * sc2 * sc * d2c + sc * sc * sc * d3c;

    // RHS for X'''
    math_Vector sec3(1, 3);
    // E1: nplan·(pts - ptgui) = 0, Leibniz: d³(n·Q)/dt³ = n'''Q + 3n''Q' + 3n'Q'' + nQ'''
    temp.SetXYZ(pts.XYZ() - ptgui_l.XYZ());
    sec3(1) = -d3nplan_l.Dot(temp) - 3. * d2nplan_l.Dot(tgs - d1gui_l)
            - 3. * dnplan_l.Dot(dtgs - d2gui_l) - nplan_l.Dot(3. * mixS + d3S - d3gui_l);
    // E2: nplan·(ptc - ptgui) = 0
    temp.SetXYZ(ptc.XYZ() - ptgui_l.XYZ());
    sec3(2) = -d3nplan_l.Dot(temp) - 3. * d2nplan_l.Dot(tgc - d1gui_l)
            - 3. * dnplan_l.Dot(dtgc - d2gui_l) - nplan_l.Dot(d3C_noXppp - d3gui_l);
    // E3: ||resul||² - ray² = 0, third derivative
    // d³/dt³(resul·resul) = 2*(d2Resul·dResul + resul·d3Resul) + 4*dResul·d2Resul
    //                     = 6*dResul·d2Resul + 2*resul·d3Resul = 0
    // d3Resul = ray*d3nw + d3S (surface) - d3C (curve), with X''' part going to LHS
    // The LHS contribution from X''': resul·(ray*X'''·∂n/∂X + X'''·∂S/∂X - X'''(3)*d1)
    // = resul·X'''·(ray*dnw_u + d1u, ray*dnw_v + d1v, -d1) for components 1,2,3
    // But gradsol(3,:) = 2*resul·(ray*dnw_u+d1u, ray*dnw_v+d1v, -d1) = D(3,1..3)
    // So the LHS is just gradsol(3,:)·X''' (from d2Resul containing X''' terms)
    // plus 2*dResulTotal (from 6*dResul term) -> no, the 6*dResul·d2Resul doesn't have X'''
    // Full expansion: d³(resul·resul)/dt³ = 6·dResul·d2Resul + 2·resul·d3Resul
    // d3Resul_noXppp = ray*d3nw + 3*mixS + d3S - d3C_noXppp
    gp_Vec d2ResulTotal;
    d2ResulTotal.SetLinearForm(ray, d2nw, 1., dtgs);
    d2ResulTotal -= dtgc;
    gp_Vec d3Resul_noXppp;
    d3Resul_noXppp.SetLinearForm(ray, d3nw, 3., mixS);
    d3Resul_noXppp += d3S - d3C_noXppp;
    sec3(3) = -6. * dResulTotal.Dot(d2ResulTotal) - 2. * resul.Dot(d3Resul_noXppp);

    Resol.Solve(sec3);
    Standard_Real sa3 = sec3(1), sb3 = sec3(2), sc3 = sec3(3);

    gp_Vec d2tgs, d2tgc;
    d2tgs.SetLinearForm(sa3, d1u1, sb3, d1v1, 3., mixS);
    d2tgs += d3S;
    d2tgc = sc3 * d1 + d3C_noXppp;

    // Full D3 of n1 including X''' contribution
    d3nw += sa3 * dnw_u + sb3 * dnw_v;

    // D3 of n2
    gp_Vec d3ResulTotal;
    d3ResulTotal.SetLinearForm(ray, d3nw, 1., d2tgs);
    d3ResulTotal -= d2tgc;
    Standard_Real rdr4 = minusNs2.Dot(d3ResulTotal);
    Standard_Real rdr5 = minusNs2.Dot(d2ResulTotal);
    d3n2w.SetLinearForm(-invNR, d3ResulTotal, invNR * rdr4, minusNs2);
    d3n2w += 3.0 * rdr5 * invNR * dn2w; // 3·(u·du)/||u||³ · dn2w
    // Additional correction: d/dt of the 2*rdr*invNR*dn2w term from d2n2w
    // The full formula for d³(-u/||u||)/dt³ is complex; use recursive approach:
    // d3n2w = -invNR*(d3R - minusNs2*(minusNs2·d3R))
    //       + 3*rdr5*invNR*dn2w
    //       + (3*(rdr2²/normResul - dResulTotal.SquareMagnitude()/normResul) )*invNR*...
    // Actually, let's use the standard formula directly:
    // d^k(-u/||u||)/dt^k via the recursive tangent-projection:
    // For unit vector e = -u/||u|| = ns2:
    // de = -invNR*(du - e*(e·du))
    // d2e = -invNR*(d2u - e*(e·d2u) - 2*de*(e·du))
    // d3e = -invNR*(d3u - e*(e·d3u) - 3*de*(e·d2u) - 3*d2e*(e·du))
    // Here u = resul, du = dResulTotal, d2u = d2ResulTotal, d3u = d3ResulTotal
    // ns2 = -u/||u||, so e = -ns2 = u/||u|| = minusNs2
    // de = d(u/||u||)/dt = invNR*(du - minusNs2*(minusNs2·du)) = -dn2w
    gp_Vec de = -1.0 * dn2w;
    gp_Vec d2e = -1.0 * d2n2w;
    Standard_Real edu  = minusNs2.Dot(dResulTotal);
    Standard_Real ed2u = minusNs2.Dot(d2ResulTotal);
    Standard_Real ed3u = minusNs2.Dot(d3ResulTotal);
    gp_Vec d3e;
    d3e.SetLinearForm(-invNR, d3ResulTotal, invNR * ed3u, minusNs2);
    d3e += 3.0 * ed2u * invNR * de;  // -invNR * (-3*de*(e·d2u))
    d3e += 3.0 * edu * invNR * d2e;  // -invNR * (-3*d2e*(e·du))
    d3n2w = -1.0 * d3e; // ns2 = -e, so d³ns2 = -d³e

    Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
    tgct = tgs.Added(ray * dnw);
    gp_Vec dtgct = dtgs + ray * d2nw;
    gp_Vec d2tgct = d2tgs + ray * d3nw;

    istgt = false;

    // Output 2d
    Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    D2Poles2d(Poles2d.Lower()).SetCoord(sec2(1), sec2(2));
    D3Poles2d(Poles2d.Lower()).SetCoord(sec3(1), sec3(2));

    if (mySShape == BlendFunc_Linear)
    {
      Poles(low)   = pts;
      Poles(upp)   = ptc;
      Weights(low) = Weights(upp) = 1.0;
      DPoles(low)  = tgs;
      DPoles(upp)  = tgc;
      D2Poles(low) = dtgs;
      D2Poles(upp) = dtgc;
      D3Poles(low) = d2tgs;
      D3Poles(upp) = d2tgc;
      DWeights(low) = DWeights(upp) = 0.0;
      D2Weights(low) = D2Weights(upp) = 0.0;
      D3Weights(low) = D3Weights(upp) = 0.0;
      return true;
    }

    if (choix % 2 != 0)
    {
      nplan_l.Reverse();
      dnplan_l.Reverse();
      d2nplan_l.Reverse();
      d3nplan_l.Reverse();
    }

    return GeomFill::GetCircle(myTConv, ns, ns2, dnw, dn2w, d2nw, d2n2w, d3nw, d3n2w, nplan_l,
                               dnplan_l, d2nplan_l, d3nplan_l, pts, ptc, tgs, tgc, dtgs, dtgc, d2tgs,
                               d2tgc, std::abs(ray), 0, 0, 0, Center, tgct, dtgct, d2tgct, Poles,
                               DPoles, D2Poles, D3Poles, Weights, DWeights, D2Weights, D3Weights);
  }
  else
  {
    istgt = true;
  }

  if (istgt)
  {
    ns.SetLinearForm(ndotns / norm, nplan_l, -1. / norm, ns);
    ns2 = -resul.Normalized();

    Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));

    if (mySShape == BlendFunc_Linear)
    {
      Poles(low)   = pts;
      Poles(upp)   = ptc;
      Weights(low) = Weights(upp) = 1.0;
      return false;
    }

    Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
    if (choix % 2 != 0)
      nplan_l.Reverse();
    GeomFill::GetCircle(myTConv, ns, ns2, nplan_l, pts, ptc, std::abs(ray), Center, Poles, Weights);
    return false;
  }
  return false; // should not reach here
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::GetSection(const Standard_Real Param,
                                                  const Standard_Real U,
                                                  const Standard_Real V,
                                                  const Standard_Real W,
                                                  TColgp_Array1OfPnt& tabP,
                                                  TColgp_Array1OfVec& tabV)
{
  Standard_Integer NbPoint = tabP.Length();
  if (NbPoint != tabV.Length() || NbPoint < 2)
  {
    throw Standard_RangeError();
  }

  Standard_Integer i, lowp = tabP.Lower(), lowv = tabV.Lower();

  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1; //,d1u2,d1v2;
  gp_Vec ns, dnplan, dnw, dn2w, ncrn, dncrn, ns2;
  gp_Vec ncrossns, resul;
  gp_Vec resulu, resulv, temp;

  Standard_Real norm, ndotns, grosterme;
  Standard_Real lambda, Cosa, Sina;
  Standard_Real Angle = 0., Dangle = 0.;
  math_Vector   sol(1, 3), valsol(1, 3), secmember(1, 3);
  math_Matrix   gradsol(1, 3, 1, 3);

  guide->D2(Param, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  sol(1) = U;
  sol(2) = V;
  sol(3) = W;

  Values(sol, valsol, gradsol);

  surf->D2(U, V, pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(W, ptc, d1);

  temp.SetXYZ(pts.XYZ() - ptgui.XYZ());
  secmember(1) = normtg - dnplan.Dot(temp);

  temp.SetXYZ(ptc.XYZ() - ptgui.XYZ());
  secmember(2) = normtg - dnplan.Dot(temp);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  // Derivee de n1 par rapport a w

  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                    nplan,
                    ndotns / norm,
                    dnplan,
                    grosterme / norm,
                    ns);

  temp.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
  resul.SetLinearForm(ray, temp, gp_Vec(ptc, pts));
  secmember(3) = -2. * ray * (dnw.Dot(resul)); // jag 950105 il manquait ray

  math_Gauss Resol(gradsol);
  if (Resol.IsDone())
  {

    Resol.Solve(secmember);

    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = secmember(3) * d1;

    // Derivee de n1 par rapport a u1
    temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
    resulu.SetLinearForm(-(grosterme * ndotns - nplan.Dot(temp)) / norm,
                         nplan,
                         grosterme / norm,
                         ns,
                         -1. / norm,
                         temp);

    // Derivee de n1 par rapport a v1
    temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
    resulv.SetLinearForm(-(grosterme * ndotns - nplan.Dot(temp)) / norm,
                         nplan,
                         grosterme / norm,
                         ns,
                         -1. / norm,
                         temp);

    dnw.SetLinearForm(secmember(1), resulu, secmember(2), resulv, dnw);
    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);

    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    norm = resul.Magnitude();
    dn2w.Divide(norm);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    if (choix % 2 != 0)
    {
      nplan.Reverse();
      dnplan.Reverse();
    }

    tabP(lowp)               = pts;
    tabP(lowp + NbPoint - 1) = ptc;

    tabV(lowv)               = tgs;
    tabV(lowv + NbPoint - 1) = tgc;

    if (NbPoint > 2)
    {

      Cosa  = ns.Dot(ns2);
      Sina  = nplan.Dot(ns.Crossed(ns2));
      Angle = ACos(Cosa);
      if (Sina < 0.)
      {
        Angle = 2. * M_PI - Angle;
      }
      Dangle = -(dnw.Dot(ns2) + ns.Dot(dn2w)) / Sina;
      ncrn   = nplan.Crossed(ns);
      dncrn  = dnplan.Crossed(ns).Added(nplan.Crossed(dnw));
    }

    for (i = 2; i <= NbPoint - 1; i++)
    {
      lambda = (Standard_Real)(i - 1) / (Standard_Real)(NbPoint - 1);
      Cosa   = Cos(lambda * Angle);
      Sina   = Sin(lambda * Angle);
      tabP(lowp + i - 1).SetXYZ(pts.XYZ() + Abs(ray) * ((Cosa - 1) * ns.XYZ() + Sina * ncrn.XYZ()));

      temp.SetLinearForm(-Sina, ns, Cosa, ncrn);
      temp.Multiply(lambda * Dangle);
      temp.Add(((Cosa - 1) * dnw).Added(Sina * dncrn));
      temp.Multiply(Abs(ray));
      temp.Add(tgs);
      tabV(lowv + i - 1) = temp;
    }
    return Standard_True;
  }
  return Standard_False;
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::IsRational() const
{
  return (mySShape == BlendFunc_Rational || mySShape == BlendFunc_QuasiAngular);
}

//=================================================================================================

Standard_Real BlendFunc_CSConstRad::GetSectionSize() const
{
  return maxang * Abs(ray);
}

//=================================================================================================

void BlendFunc_CSConstRad::GetMinimalWeight(TColStd_Array1OfReal& Weights) const
{
  BlendFunc::GetMinimalWeights(mySShape, myTConv, minang, maxang, Weights);
  // On suppose que cela ne depend pas du Rayon!
}

//=================================================================================================

Standard_Integer BlendFunc_CSConstRad::NbIntervals(const GeomAbs_Shape S) const
{
  return curv->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_CSConstRad::Intervals(TColStd_Array1OfReal& T, const GeomAbs_Shape S) const
{
  curv->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_CSConstRad::GetShape(Standard_Integer& NbPoles,
                                    Standard_Integer& NbKnots,
                                    Standard_Integer& Degree,
                                    Standard_Integer& NbPoles2d)
{
  NbPoles2d = 1;
  BlendFunc::GetShape(mySShape, maxang, NbPoles, NbKnots, Degree, myTConv);
}

//=======================================================================
// function : GetTolerance
// purpose  : Determine les Tolerance a utiliser dans les approximations.
//=======================================================================
void BlendFunc_CSConstRad::GetTolerance(const Standard_Real BoundTol,
                                        const Standard_Real SurfTol,
                                        const Standard_Real AngleTol,
                                        math_Vector&        Tol3d,
                                        math_Vector&        Tol1d) const
{
  const Standard_Integer low = Tol3d.Lower();
  const Standard_Integer up  = Tol3d.Upper();
  const Standard_Real    Tol = GeomFill::GetTolerance(myTConv, minang, Abs(ray), AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  Tol3d(low + 1) = Tol3d(up - 1) = Min(Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = Min(Tol, BoundTol);
}

//=================================================================================================

void BlendFunc_CSConstRad::Knots(TColStd_Array1OfReal& TKnots)
{
  GeomFill::Knots(myTConv, TKnots);
}

//=================================================================================================

void BlendFunc_CSConstRad::Mults(TColStd_Array1OfInteger& TMults)
{
  GeomFill::Mults(myTConv, TMults);
}

//=================================================================================================

void BlendFunc_CSConstRad::Section(const Blend_Point&    P,
                                   TColgp_Array1OfPnt&   Poles,
                                   TColgp_Array1OfPnt2d& Poles2d,
                                   TColStd_Array1OfReal& Weights)
{
  gp_Vec d1u1, d1v1; //,d1;
  gp_Vec ns, ns2;    //,temp,np2;
  gp_Pnt Center;

  Standard_Real norm, u1, v1, w;

  Standard_Real    prm = P.Parameter();
  Standard_Integer low = Poles.Lower();
  Standard_Integer upp = Poles.Upper();

  guide->D1(prm, ptgui, d1gui);
  nplan = d1gui.Normalized();

  P.ParametersOnS(u1, v1);
  w = P.ParameterOnC();

  surf->D1(u1, v1, pts, d1u1, d1v1);
  ptc = curv->Value(w);

  Poles2d(Poles2d.Lower()).SetCoord(u1, v1);

  // Cas Linear
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts;
    Poles(upp)   = ptc;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    return;
  }

  ns   = d1u1.Crossed(d1v1);
  norm = nplan.Crossed(ns).Magnitude();

  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);

  Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());

  ns2 = gp_Vec(Center, ptc).Normalized();

  if (choix % 2 != 0)
  {
    nplan.Reverse();
  }

  GeomFill::GetCircle(myTConv, ns, ns2, nplan, pts, ptc, Abs(ray), Center, Poles, Weights);
}

//=================================================================================================

Standard_Boolean BlendFunc_CSConstRad::Section(const Blend_Point&    P,
                                               TColgp_Array1OfPnt&   Poles,
                                               TColgp_Array1OfVec&   DPoles,
                                               TColgp_Array1OfPnt2d& Poles2d,
                                               TColgp_Array1OfVec2d& DPoles2d,
                                               TColStd_Array1OfReal& Weights,
                                               TColStd_Array1OfReal& DWeights)
{

  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1;
  gp_Vec ns, ns2, dnplan, dnw, dn2w; //,np2,dnp2;
  gp_Vec ncrossns;
  gp_Vec resulu, resulv, temp, tgct, resul;

  gp_Pnt Center;

  Standard_Real norm, ndotns, grosterme;

  math_Vector sol(1, 3), valsol(1, 3), secmember(1, 3);
  math_Matrix gradsol(1, 3, 1, 3);

  Standard_Real    prm = P.Parameter();
  Standard_Integer low = Poles.Lower();
  Standard_Integer upp = Poles.Upper();
  Standard_Boolean istgt;

  guide->D2(prm, ptgui, d1gui, d2gui);
  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  P.ParametersOnS(sol(1), sol(2));
  sol(3) = P.ParameterOnC();

  Values(sol, valsol, gradsol);

  surf->D2(sol(1), sol(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(sol(3), ptc, d1);

  temp.SetXYZ(pts.XYZ() - ptgui.XYZ());
  secmember(1) = normtg - dnplan.Dot(temp);

  temp.SetXYZ(ptc.XYZ() - ptgui.XYZ());
  secmember(2) = normtg - dnplan.Dot(temp);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  // Derivee de n1 par rapport a w

  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                    nplan,
                    ndotns / norm,
                    dnplan,
                    grosterme / norm,
                    ns);

  temp.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
  resul.SetLinearForm(ray, temp, gp_Vec(ptc, pts));
  secmember(3) = -2. * ray * (dnw.Dot(resul)); // jag 950105 il manquait ray

  math_Gauss Resol(gradsol);

  if (Resol.IsDone())
  {

    Resol.Solve(secmember);

    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = secmember(3) * d1;

    // Derivee de n1 par rapport a u1
    temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
    resulu.SetLinearForm(-(grosterme * ndotns - nplan.Dot(temp)) / norm,
                         nplan,
                         grosterme / norm,
                         ns,
                         -1. / norm,
                         temp);

    // Derivee de n1 par rapport a v1
    temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
    resulv.SetLinearForm(-(grosterme * ndotns - nplan.Dot(temp)) / norm,
                         nplan,
                         grosterme / norm,
                         ns,
                         -1. / norm,
                         temp);

    dnw.SetLinearForm(secmember(1), resulu, secmember(2), resulv, dnw);
    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);

    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    norm = resul.Magnitude();
    dn2w.Divide(norm);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    istgt = Standard_False;
  }
  else
  {
    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
    ns2   = -resul.Normalized();
    istgt = Standard_True;
  }

  // Les poles 2d

  Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
  }

  // Cas Linear
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts;
    Poles(upp)   = ptc;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)   = tgs;
      DPoles(upp)   = tgc;
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Cas du cercle
  Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
  if (!istgt)
  {
    tgct = tgs.Added(ray * dnw);
  }

  if (choix % 2 != 0)
  {
    nplan.Reverse();
    dnplan.Reverse();
  }
  if (!istgt)
  {
    return GeomFill::GetCircle(myTConv,
                               ns,
                               ns2,
                               dnw,
                               dn2w,
                               nplan,
                               dnplan,
                               pts,
                               ptc,
                               tgs,
                               tgc,
                               Abs(ray),
                               0,
                               Center,
                               tgct,
                               Poles,
                               DPoles,
                               Weights,
                               DWeights);
  }
  else
  {
    GeomFill::GetCircle(myTConv, ns, ns2, nplan, pts, ptc, Abs(ray), Center, Poles, Weights);
    return Standard_False;
  }
}

void BlendFunc_CSConstRad::Resolution(const Standard_Integer,
                                      const Standard_Real Tol,
                                      Standard_Real&      TolU,
                                      Standard_Real&      TolV) const
{
  TolU = surf->UResolution(Tol);
  TolV = surf->VResolution(Tol);
}
