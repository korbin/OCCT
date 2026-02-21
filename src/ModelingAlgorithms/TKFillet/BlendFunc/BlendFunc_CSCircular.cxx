// Created on: 1995-01-04
// Created by: Jacques GOUSSARD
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

// Modified 10/09/1996 PMN Ajout de (Nb)Intervalles, IsRationnal
//                        + Utilisation de GeomFill::GetCircle dans Section.
// Modified 23/06/1997 PMN : Pb de division par 0.

#include <Adaptor3d_Curve.hxx>
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_CSCircular.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <gp_Circ.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <Law_Function.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>

#define Eps 1.e-15

//=================================================================================================

BlendFunc_CSCircular::BlendFunc_CSCircular(const occ::handle<Adaptor3d_Surface>& S,
                                           const occ::handle<Adaptor3d_Curve>&   C,
                                           const occ::handle<Adaptor3d_Curve>&   CGuide,
                                           const occ::handle<Law_Function>&      L)
    : surf(S),
      curv(C),
      guide(CGuide),
      law(L),
      istangent(true),
      // prmc, dprmc, istangent, ray, choix, normtg,
      maxang(RealFirst()),
      minang(RealLast()),
      mySShape(BlendFunc_Rational)
// myTConv
{
  law = L;
}

//=================================================================================================

int BlendFunc_CSCircular::NbVariables() const
{
  return 2;
}

//=================================================================================================

int BlendFunc_CSCircular::NbEquations() const
{
  return 2;
}

//=================================================================================================

void BlendFunc_CSCircular::Set(const double Radius, const int Choix)
{
  choix = Choix;
  switch (Choix)
  {
    case 3:
    case 4:
      ray = std::abs(Radius);
      break;
    default:
      ray = -std::abs(Radius);
      break;
  }
}

//=================================================================================================

void BlendFunc_CSCircular::Set(const BlendFunc_SectionShape TypeSection)
{
  mySShape = TypeSection;
}

//=================================================================================================

void BlendFunc_CSCircular::Set(const double Param)
{
  gp_Pnt ptgui;
  guide->D2(Param, ptgui, d1gui, d2gui);
  law->D1(Param, prmc, dprmc);

  normtg = d1gui.Magnitude();
  nplan  = d1gui.Normalized();
}

//=================================================================================================

void BlendFunc_CSCircular::Set(const double, const double)
{
  throw Standard_NotImplemented("BlendFunc_CSCircular::Set");
}

//=================================================================================================

void BlendFunc_CSCircular::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = surf->UResolution(Tol);
  Tolerance(2) = surf->VResolution(Tol);
}

//=================================================================================================

void BlendFunc_CSCircular::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = surf->FirstUParameter();
  InfBound(2) = surf->FirstVParameter();
  SupBound(1) = surf->LastUParameter();
  SupBound(2) = surf->LastVParameter();

  if (!Precision::IsInfinite(InfBound(1)) && !Precision::IsInfinite(SupBound(1)))
  {
    const double range = (SupBound(1) - InfBound(1));
    InfBound(1) -= range;
    SupBound(1) += range;
  }
  if (!Precision::IsInfinite(InfBound(2)) && !Precision::IsInfinite(SupBound(2)))
  {
    const double range = (SupBound(2) - InfBound(2));
    InfBound(2) -= range;
    SupBound(2) += range;
  }
}

//=================================================================================================

bool BlendFunc_CSCircular::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 2), secmember(1, 2);
  math_Matrix gradsol(1, 2, 1, 2);

  gp_Vec dnplan, d1u1, d1v1, d1c, d2c, temp, ns, ncrossns, resul, nc;
  double norm, ndotns, grosterme;
  double Cosa, Sina, Angle;

  Values(Sol, valsol, gradsol);

  if (std::abs(valsol(1)) <= Tol && std::abs(valsol(2)) <= Tol * Tol)
  {

    // Calcul des tangentes

    pt2d = gp_Pnt2d(Sol(1), Sol(2));

    surf->D1(Sol(1), Sol(2), pts, d1u1, d1v1);
    curv->D2(prmc, ptc, d1c, d2c);

    dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

    ns       = d1u1.Crossed(d1v1);
    ncrossns = nplan.Crossed(ns);
    ndotns   = nplan.Dot(ns);
    norm     = ncrossns.Magnitude();
    if (norm < Eps)
    {
      norm = 1.;
    }

    temp.SetXYZ(pts.XYZ() - ptc.XYZ());
    secmember(1) = dprmc * (nplan.Dot(d1c)) - dnplan.Dot(temp);

    grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
    temp.SetLinearForm(ray / norm * (dnplan.Dot(ns) - grosterme * ndotns),
                       nplan,
                       ray * ndotns / norm,
                       dnplan,
                       ray * grosterme / norm,
                       ns);
    temp -= dprmc * d1c;

    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
    resul.SetLinearForm(ray, ns, gp_Vec(ptc, pts));

    secmember(2) = -2. * (resul.Dot(temp));

    math_Gauss Resol(gradsol);
    if (Resol.IsDone())
    {

      Resol.Solve(secmember);

      tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
      tgc = dprmc * d1c;
      tg2d.SetCoord(secmember(1), secmember(2));
      istangent = false;
    }
    else
    {
      istangent = true;
    }
    // mise a jour de maxang

    if (ray > 0.)
      ns.Reverse();
    nc = -resul.Normalized();

    Cosa = ns.Dot(nc);
    Sina = nplan.Dot(ns.Crossed(nc));
    if (choix % 2 != 0)
    {
      Sina = -Sina; // nplan est change en -nplan
    }

    Angle = std::acos(Cosa);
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

    return true;
  }
  istangent = true;
  return false;
}

//=================================================================================================

bool BlendFunc_CSCircular::Value(const math_Vector& X, math_Vector& F)
{
  gp_Vec d1u1, d1v1, d1c;

  surf->D1(X(1), X(2), pts, d1u1, d1v1);
  curv->D1(prmc, ptc, d1c);

  F(1) = nplan.XYZ().Dot(pts.XYZ() - ptc.XYZ());

  gp_Vec ns   = d1u1.Crossed(d1v1);
  double norm = nplan.Crossed(ns).Magnitude();
  if (norm < Eps)
  {
    norm = 1.;
  }

  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);
  gp_Vec vref;
  vref.SetLinearForm(ray, ns, gp_Vec(ptc, pts));

  F(2) = vref.SquareMagnitude() - ray * ray;

  pt2d = gp_Pnt2d(X(1), X(2));
  return true;
}

//=================================================================================================

bool BlendFunc_CSCircular::Derivatives(const math_Vector& X, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1c;
  gp_Vec ns, ncrossns, resul, temp, nsov, vref;

  double norm, ndotns, grosterme;

  surf->D2(X(1), X(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(prmc, ptc, d1c);

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  norm     = ncrossns.Magnitude();
  if (norm < Eps)
  {
    norm = 1.;
  }

  ndotns = nplan.Dot(ns);

  nsov.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);
  vref.SetLinearForm(ray, nsov, gp_Vec(ptc, pts));

  // Derivee par rapport a u de Ps + ray*ns
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1u1);

  D(2, 1) = 2. * (resul.Dot(vref));

  // Derivee par rapport a v
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1v1);

  D(2, 2) = 2. * (resul.Dot(vref));

  pt2d = gp_Pnt2d(X(1), X(2));
  return true;
}

//=================================================================================================

bool BlendFunc_CSCircular::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  gp_Vec d1u1, d1v1, d1c;
  gp_Vec d2u1, d2v1, d2uv1;
  gp_Vec ns, ncrossns, resul, temp, vref, nsov;

  double norm, ndotns, grosterme;

  surf->D2(X(1), X(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D1(prmc, ptc, d1c);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  norm     = ncrossns.Magnitude();
  if (norm < Eps)
  {
    norm = 1.;
  }

  ndotns = nplan.Dot(ns);
  nsov.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
  vref.SetLinearForm(ray, nsov, gp_Vec(ptc, pts));

  F(1) = nplan.XYZ().Dot(pts.XYZ() - ptc.XYZ());
  F(2) = vref.SquareMagnitude() - ray * ray;

  D(1, 1) = nplan.Dot(d1u1);
  D(1, 2) = nplan.Dot(d1v1);

  // Derivee par rapport a u
  temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1u1);

  D(2, 1) = 2. * (resul.Dot(vref));

  // Derivee par rapport a v
  temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
  grosterme = ncrossns.Dot(nplan.Crossed(temp)) / norm / norm;
  resul.SetLinearForm(-ray / norm * (grosterme * ndotns - nplan.Dot(temp)),
                      nplan,
                      ray * grosterme / norm,
                      ns,
                      -ray / norm,
                      temp,
                      d1v1);

  D(2, 2) = 2. * (resul.Dot(vref));

  pt2d = gp_Pnt2d(X(1), X(2));
  return true;
}

//=================================================================================================

const gp_Pnt& BlendFunc_CSCircular::PointOnS() const
{
  return pts;
}

//=================================================================================================

const gp_Pnt& BlendFunc_CSCircular::PointOnC() const
{
  return ptc;
}

//=================================================================================================

const gp_Pnt2d& BlendFunc_CSCircular::Pnt2d() const
{
  return pt2d;
}

//=================================================================================================

double BlendFunc_CSCircular::ParameterOnC() const
{
  return prmc;
}

//=================================================================================================

bool BlendFunc_CSCircular::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BlendFunc_CSCircular::TangentOnS() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSCircular::TangentOnS");
  return tgs;
}

//=================================================================================================

const gp_Vec& BlendFunc_CSCircular::TangentOnC() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSCircular::TangentOnC");
  return tgc;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_CSCircular::Tangent2d() const
{
  if (istangent)
    throw Standard_DomainError("BlendFunc_CSCircular::Tangent2d");
  return tg2d;
}

//=================================================================================================

void BlendFunc_CSCircular::Tangent(const double U, const double V, gp_Vec& TgS, gp_Vec& NmS) const
{
  gp_Pnt bid;
  gp_Vec d1u, d1v, ns;
  surf->D1(U, V, bid, d1u, d1v);
  NmS = ns = d1u.Crossed(d1v);

  const double norm = nplan.Crossed(ns).Magnitude();
  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);
  if (ray > 0.)
    ns.Reverse();
  TgS = nplan.Crossed(ns);
  if (choix % 2 == 1)
    TgS.Reverse();
}

//=================================================================================================

void BlendFunc_CSCircular::Section(const double Param,
                                   const double U,
                                   const double V,
                                   const double W,
                                   double&      Pdeb,
                                   double&      Pfin,
                                   gp_Circ&     C)
{
  gp_Vec d1u1, d1v1;
  gp_Vec ns; //,temp;
  double norm;
  gp_Pnt Center;
  gp_Pnt ptgui;

  guide->D1(Param, ptgui, d1gui);
  nplan = d1gui.Normalized();

  surf->D1(U, V, pts, d1u1, d1v1);
  ptc = curv->Value(W);

  ns   = d1u1.Crossed(d1v1);
  norm = nplan.Crossed(ns).Magnitude();
  ns.SetLinearForm(nplan.Dot(ns) / norm, nplan, -1. / norm, ns);

  Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
  C.SetRadius(std::abs(ray));

  if (ray > 0.)
    ns.Reverse();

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

bool BlendFunc_CSCircular::Section(const Blend_Point&            P,
                                   NCollection_Array1<gp_Pnt>&   Poles,
                                   NCollection_Array1<gp_Vec>&   DPoles,
                                   NCollection_Array1<gp_Vec>&   D2Poles,
                                   NCollection_Array1<gp_Pnt2d>& Poles2d,
                                   NCollection_Array1<gp_Vec2d>& DPoles2d,
                                   NCollection_Array1<gp_Vec2d>& D2Poles2d,
                                   NCollection_Array1<double>&   Weigths,
                                   NCollection_Array1<double>&   DWeigths,
                                   NCollection_Array1<double>&   D2Weigths)
{
  // Call D3 Section and discard D3 arrays
  int np = Poles.Length(), nw = Weigths.Length(), np2 = Poles2d.Length();
  NCollection_Array1<gp_Vec>   d3p(Poles.Lower(), Poles.Lower() + np - 1);
  NCollection_Array1<gp_Vec2d> d3p2(Poles2d.Lower(), Poles2d.Lower() + np2 - 1);
  NCollection_Array1<double>   d3w(Weigths.Lower(), Weigths.Lower() + nw - 1);
  return Section(P, Poles, DPoles, D2Poles, d3p, Poles2d, DPoles2d, D2Poles2d, d3p2,
                 Weigths, DWeigths, D2Weigths, d3w);
}

//=================================================================================================

// Helper: compute projected normal nor = f*v where f=1/||nplan x ns||, v=ndotns*nplan-ns,
// along with first and second partial derivatives w.r.t. surface params (u,v) and guide param (t).
static void CSCirc_ComputeProjectedNormalD2(const gp_Vec& npl,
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
  double invnorm = H.Magnitude();
  if (invnorm < 1e-15)
    invnorm = 1.0;
  else
    invnorm = 1.0 / invnorm;
  double ndotns = npl.Dot(ns);
  double f      = invnorm;
  double f2     = f * f;
  double f3     = f2 * f;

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

  double DPu = H.Dot(nxdnsu);
  double DPv = H.Dot(nxdnsv);
  double DPt = H.Dot(dnxns);

  double fu = -DPu * f3;
  double fv = -DPv * f3;
  double ft = -DPt * f3;

  double DSuu = nxdnsu.SquareMagnitude() + H.Dot(npl.Crossed(d2ns_uu));
  double DSuv = nxdnsv.Dot(nxdnsu) + H.Dot(npl.Crossed(d2ns_uv));
  double DSvv = nxdnsv.SquareMagnitude() + H.Dot(npl.Crossed(d2ns_vv));
  double DSut = nxdnsu.Dot(dnxns) + H.Dot(dnpl.Crossed(dns_u));
  double DSvt = nxdnsv.Dot(dnxns) + H.Dot(dnpl.Crossed(dns_v));
  double DStt = dnxns.SquareMagnitude() + H.Dot(d2npl.Crossed(ns));

  double fuu = (3.0 * DPu * DPu * f2 - DSuu) * f3;
  double fuv = (3.0 * DPu * DPv * f2 - DSuv) * f3;
  double fvv = (3.0 * DPv * DPv * f2 - DSvv) * f3;
  double fut = (3.0 * DPu * DPt * f2 - DSut) * f3;
  double fvt = (3.0 * DPv * DPt * f2 - DSvt) * f3;
  double ftt = (3.0 * DPt * DPt * f2 - DStt) * f3;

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

bool BlendFunc_CSCircular::Section(const Blend_Point&            P,
                                   NCollection_Array1<gp_Pnt>&   Poles,
                                   NCollection_Array1<gp_Vec>&   DPoles,
                                   NCollection_Array1<gp_Vec>&   D2Poles,
                                   NCollection_Array1<gp_Vec>&   D3Poles,
                                   NCollection_Array1<gp_Pnt2d>& Poles2d,
                                   NCollection_Array1<gp_Vec2d>& DPoles2d,
                                   NCollection_Array1<gp_Vec2d>& D2Poles2d,
                                   NCollection_Array1<gp_Vec2d>& D3Poles2d,
                                   NCollection_Array1<double>&   Weigths,
                                   NCollection_Array1<double>&   DWeigths,
                                   NCollection_Array1<double>&   D2Weigths,
                                   NCollection_Array1<double>&   D3Weigths)
{
  gp_Vec  d1u1, d1v1, d2u1, d2v1, d2uv1, d1c, d2c_v;
  gp_Vec  ns, ns2, dnplan_l, d2nplan_l, d3nplan_l, dnw, dn2w;
  gp_Vec  d2nw, d2n2w, d3nw, d3n2w;
  gp_Vec  ncrossns;
  gp_Vec  resulu, resulv, temp, tgct, resul;
  gp_Pnt  Center;
  double  norm, ndotns, grosterme;

  math_Vector sol(1, 2), valsol(1, 2), secmember(1, 2);
  math_Matrix gradsol(1, 2, 1, 2);

  double prm = P.Parameter();
  int    low = Poles.Lower();
  int    upp = Poles.Upper();
  bool   istgt;

  // Evaluate guide to D3 + 4th derivative
  gp_Pnt ptgui_l;
  gp_Vec d1gui_l, d2gui_l, d3gui_l;
  guide->D3(prm, ptgui_l, d1gui_l, d2gui_l, d3gui_l);
  gp_Vec d4gui_l = guide->DN(prm, 4);
  double normtg_l = d1gui_l.Magnitude();
  gp_Vec nplan_l  = d1gui_l.Normalized();
  double invntg   = 1.0 / normtg_l;
  double Al       = nplan_l.Dot(d2gui_l);

  dnplan_l.SetLinearForm(invntg, d2gui_l, -invntg * Al, nplan_l);
  double dinvntg = -Al * invntg * invntg;
  d2nplan_l.SetLinearForm(invntg, d3gui_l, dinvntg, d2gui_l);
  double aux = dinvntg * Al + invntg * (dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l));
  d2nplan_l.SetLinearForm(-invntg * Al, dnplan_l, -aux, nplan_l, d2nplan_l);

  // d3nplan
  double d2invntg;
  {
    double alpha  = Al;
    double dalpha = dnplan_l.Dot(d2gui_l) + nplan_l.Dot(d3gui_l);
    d2invntg      = -dalpha * invntg * invntg - alpha * 2.0 * invntg * dinvntg;
    gp_Vec t1, t2, t3, t4;
    t1.SetLinearForm(dinvntg, d3gui_l, invntg, d4gui_l);
    t2.SetLinearForm(d2invntg, d2gui_l, dinvntg, d3gui_l);
    t3.SetLinearForm(-dinvntg * alpha - invntg * dalpha, dnplan_l, -invntg * alpha, d2nplan_l);
    double daux = d2invntg * alpha + 2.0 * dinvntg * dalpha
                + invntg * (d2nplan_l.Dot(d2gui_l) + 2.0 * dnplan_l.Dot(d3gui_l) + nplan_l.Dot(d4gui_l));
    t4.SetLinearForm(-daux, nplan_l, -aux, dnplan_l);
    d3nplan_l = t1 + t2 + t3 + t4;
  }

  // Evaluate law to D3
  double prmc_l, dprmc_l, d2prmc_l, d3prmc_l;
  law->D3(prm, prmc_l, dprmc_l, d2prmc_l, d3prmc_l);

  P.ParametersOnS(sol(1), sol(2));

  // Evaluate surface D2, curve D2
  surf->D2(sol(1), sol(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);
  curv->D2(prmc_l, ptc, d1c, d2c_v);

  // Set member nplan for Values to work
  normtg = normtg_l;
  nplan  = nplan_l;

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan_l.Crossed(ns);
  ndotns   = nplan_l.Dot(ns);
  norm     = ncrossns.Magnitude();
  if (norm < Eps) norm = 1.;

  gp_Vec ns2_raw;
  ns2_raw.SetLinearForm(ndotns / norm, nplan_l, -1. / norm, ns);
  temp.SetXYZ(pts.XYZ() - ptc.XYZ());

  // RHS for X' (2x2 system)
  secmember(1) = dprmc_l * (nplan_l.Dot(d1c)) - dnplan_l.Dot(temp);

  // ∂n₁/∂t (at fixed X)
  grosterme = ncrossns.Dot(dnplan_l.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan_l.Dot(ns) - grosterme * ndotns) / norm, nplan_l,
                    ndotns / norm, dnplan_l, grosterme / norm, ns);

  temp.SetLinearForm(ray, dnw, -dprmc_l, d1c);
  resul.SetLinearForm(ray, ns2_raw, gp_Vec(ptc, pts));
  secmember(2) = -2. * (resul.Dot(temp));

  Values(sol, valsol, gradsol);
  math_Gauss Resol(gradsol);

  if (Resol.IsDone())
  {
    Resol.Solve(secmember);

    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = dprmc_l * d1c;

    double sa = secmember(1), sb = secmember(2);

    // ∂n₁/∂u and ∂n₁/∂v
    temp      = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    grosterme = ncrossns.Dot(nplan_l.Crossed(temp)) / norm / norm;
    resulu.SetLinearForm(-(grosterme * ndotns - nplan_l.Dot(temp)) / norm, nplan_l,
                         grosterme / norm, ns, -1. / norm, temp);

    temp      = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    grosterme = ncrossns.Dot(nplan_l.Crossed(temp)) / norm / norm;
    resulv.SetLinearForm(-(grosterme * ndotns - nplan_l.Dot(temp)) / norm, nplan_l,
                         grosterme / norm, ns, -1. / norm, temp);

    // Total D1 of n1
    dnw.SetLinearForm(sa, resulu, sb, resulv, dnw);
    ns = ns2_raw;

    // ns2 direction and D1
    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    double normResul = resul.Magnitude();
    dn2w.Divide(normResul);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    // === Analytic D2 computation ===
    // Upgrade surface to D3
    gp_Pnt pts_d3;
    gp_Vec d3u1, d3v1, d3uuv1, d3uvv1;
    {
      gp_Vec du, dv, duu, dvv, duv;
      surf->D3(sol(1), sol(2), pts_d3, du, dv, duu, dvv, duv, d3u1, d3v1, d3uuv1, d3uvv1);
    }
    // Upgrade curve to D3
    gp_Vec d3c;
    {
      gp_Pnt pc3;
      gp_Vec dc1, dc2;
      curv->D3(prmc_l, pc3, dc1, dc2, d3c);
    }

    // Unnormalized normal derivatives
    gp_Vec dns_u = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
    gp_Vec dns_v = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));
    gp_Vec d2ns_uu, d2ns_uv, d2ns_vv;
    d2ns_uu.SetLinearForm(1., d3u1.Crossed(d1v1), 2., d2u1.Crossed(d2uv1));
    d2ns_uu += d1u1.Crossed(d3uuv1);
    d2ns_uv = d3uuv1.Crossed(d1v1) + d2u1.Crossed(d2v1) + d1u1.Crossed(d3uvv1);
    d2ns_vv.SetLinearForm(1., d3uvv1.Crossed(d1v1), 2., d2uv1.Crossed(d2v1));
    d2ns_vv += d1u1.Crossed(d3v1);

    // Rebuild ns as unnormalized for ComputeProjectedNormalD2
    gp_Vec ns_raw = d1u1.Crossed(d1v1);

    // Second partial derivatives of n1
    gp_Vec nw, dnw_u, dnw_v, dnw_t, d2nw_uu, d2nw_uv, d2nw_vv, d2nw_ut, d2nw_vt, d2nw_tt;
    CSCirc_ComputeProjectedNormalD2(nplan_l, dnplan_l, d2nplan_l, ns_raw, dns_u, dns_v,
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

    // Curve acceleration: d²(ptc)/dt² = d2prmc*d1c + dprmc²*d2c
    gp_Vec d2C = d2prmc_l * d1c + dprmc_l * dprmc_l * d2c_v;

    // Total D1 of n1 (for RHS)
    gp_Vec dnw_tot;
    dnw_tot.SetLinearForm(sa, dnw_u, sb, dnw_v, 1., dnw_t);

    // dResul (total D1 of resul = ray*ns_norm + vec(ptc,pts))
    gp_Vec dResulTotal;
    dResulTotal.SetLinearForm(ray, dnw, tgs);
    dResulTotal -= tgc;

    // RHS for X'' (d²E/dt² = 0)
    math_Vector sec2(1, 2);
    // E1: nplan·(pts - ptc) = 0
    // d²E1/dt² = d2nplan·(pts-ptc) + 2*dnplan·(tgs-tgc) + nplan·(d2S-d2C) = 0
    // The nplan·X''·∂S/∂X part goes to LHS (gradsol(1,:)·X'')
    // Remaining: nplan·(d2S - d2C) plus temporal terms
    temp.SetXYZ(pts.XYZ() - ptc.XYZ());
    sec2(1) = -d2nplan_l.Dot(temp) - 2. * dnplan_l.Dot(tgs - tgc)
            - nplan_l.Dot(d2S - d2C);
    // E2: ||resul||² - ray² = 0
    // d²(resul·resul)/dt² = 2*(dResul·dResul + resul·d2Resul) = 0
    // d2Resul_noXpp = ray*d2nw_tot + d2S - d2C
    gp_Vec d2Resul_noXpp;
    d2Resul_noXpp.SetLinearForm(ray, d2nw_tot, 1., d2S);
    d2Resul_noXpp -= d2C;
    sec2(2) = -2. * (dResulTotal.SquareMagnitude() + resul.Dot(d2Resul_noXpp));

    Resol.Solve(sec2);
    double sa2 = sec2(1), sb2 = sec2(2);

    gp_Vec dtgs, dtgc;
    dtgs.SetLinearForm(sa2, d1u1, sb2, d1v1, 1., d2S);
    dtgc = d2prmc_l * d1c + dprmc_l * dprmc_l * d2c_v;

    // Full D2 of n1 including X'' terms
    d2nw.SetLinearForm(sa2, dnw_u, sb2, dnw_v);
    d2nw += d2nw_tot;

    // D2 of ns2 (unit vector of -resul)
    gp_Vec minusNs2 = -1.0 * ns2;
    double invNR = 1.0 / normResul;
    gp_Vec d2ResulTotal;
    d2ResulTotal.SetLinearForm(ray, d2nw, 1., dtgs);
    d2ResulTotal -= dtgc;
    double edu_v  = minusNs2.Dot(dResulTotal);
    double ed2u_v = minusNs2.Dot(d2ResulTotal);
    // Using recursive formula: e = -ns2 = resul/||resul||
    // de = invNR*(dR - e*(e·dR)) = -dn2w
    gp_Vec de = -1.0 * dn2w;
    d2n2w.SetLinearForm(-invNR, d2ResulTotal, invNR * ed2u_v, minusNs2);
    d2n2w += 2.0 * edu_v * invNR * de;
    d2n2w = -1.0 * d2n2w; // ns2 = -e, d2ns2 = -d2e; but de = -dn2w => d2e already has right sign
    // Actually: d2n2w should be d²(ns2)/dt². ns2 = -e, so d²ns2 = -d²e.
    // d2e = invNR*(d2R - e*(e·d2R)) + 2*(e·dR)*invNR*de (NO, wrong formula)
    // Correct: d2e = invNR*(d2R - e*(e·d2R) - 2*de*(e·dR))
    {
      gp_Vec d2e_v;
      d2e_v.SetLinearForm(invNR, d2ResulTotal, -invNR * ed2u_v, minusNs2);
      d2e_v -= 2.0 * edu_v * invNR * de;
      d2n2w = -1.0 * d2e_v;
    }

    // === Analytic D3 computation ===
    // Surface D4
    gp_Vec d4u1_l = surf->DN(sol(1), sol(2), 4, 0);
    gp_Vec d4uuuv1_l = surf->DN(sol(1), sol(2), 3, 1);
    gp_Vec d4uuvv1_l = surf->DN(sol(1), sol(2), 2, 2);
    gp_Vec d4uvvv1_l = surf->DN(sol(1), sol(2), 1, 3);
    gp_Vec d4v1_l = surf->DN(sol(1), sol(2), 0, 4);

    // Third directional derivative of unnormalized normal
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

    // Faa di Bruno normalization chain
    gp_Vec H = nplan_l.Crossed(ns_raw);
    double f_inv = H.Magnitude();
    if (f_inv < 1e-15) f_inv = 1.0; else f_inv = 1.0 / f_inv;
    double f_v = f_inv, f2_v = f_v * f_v, f3_v = f2_v * f_v;

    gp_Vec v0, v0s, v0ss, v0sss;
    v0.SetLinearForm(ndotns, nplan_l, -1.0, ns_raw);
    v0s.SetLinearForm(nplan_l.Dot(dns_s), nplan_l, -1.0, dns_s);
    v0ss.SetLinearForm(nplan_l.Dot(d2ns_s), nplan_l, -1.0, d2ns_s);
    v0sss.SetLinearForm(nplan_l.Dot(d3ns_s), nplan_l, -1.0, d3ns_s);

    gp_Vec nxdns = nplan_l.Crossed(dns_s);
    double DPrimS = H.Dot(nxdns);
    double DSecnS = nxdns.SquareMagnitude() + H.Dot(nplan_l.Crossed(d2ns_s));
    double DTertS = 3.0 * nxdns.Dot(nplan_l.Crossed(d2ns_s)) + H.Dot(nplan_l.Crossed(d3ns_s));
    double f_s   = -DPrimS * f3_v;
    double f_ss  = (3.0 * DPrimS * DPrimS * f2_v - DSecnS) * f3_v;
    double f_sss = -(15.0 * DPrimS * DPrimS * DPrimS * f2_v * f2_v
                   - 9.0 * DPrimS * DSecnS * f2_v + DTertS) * f3_v;

    gp_Vec d3n_ds3;
    d3n_ds3.SetLinearForm(f_sss, v0, 3.0 * f_ss, v0s, 3.0 * f_s, v0ss);
    d3n_ds3 += f_v * v0sss;

    // t-derivatives
    gp_Vec dnxns = dnplan_l.Crossed(ns_raw);
    double DPrimT = H.Dot(dnxns);
    double DSecnT = dnxns.SquareMagnitude() + H.Dot(d2nplan_l.Crossed(ns_raw));
    double fp  = -DPrimT * f3_v;
    double fpp = (3.0 * DPrimT * DPrimT * f2_v - DSecnT) * f3_v;

    double p1 = dnplan_l.Dot(ns_raw), p2 = d2nplan_l.Dot(ns_raw);
    gp_Vec v1_v, v1s, v1ss;
    v1_v.SetLinearForm(p1, nplan_l, ndotns, dnplan_l);
    v1s.SetLinearForm(dnplan_l.Dot(dns_s), nplan_l, nplan_l.Dot(dns_s), dnplan_l);
    v1ss.SetLinearForm(dnplan_l.Dot(d2ns_s), nplan_l, nplan_l.Dot(d2ns_s), dnplan_l);

    gp_Vec v2_v, v2s;
    v2_v.SetLinearForm(p2, nplan_l, 2 * p1, dnplan_l, ndotns, d2nplan_l);
    v2s.SetLinearForm(d2nplan_l.Dot(dns_s), nplan_l, 2 * dnplan_l.Dot(dns_s), dnplan_l);
    v2s += nplan_l.Dot(dns_s) * d2nplan_l;

    double dDPrimT_ds = nxdns.Dot(dnxns) + H.Dot(dnplan_l.Crossed(dns_s));
    double fp_s = -dDPrimT_ds * f3_v + 3.0 * DPrimT * DPrimS * f2_v * f3_v;

    double d2DPrimT_ds2 = nplan_l.Crossed(d2ns_s).Dot(dnxns)
                        + 2.0 * nxdns.Dot(dnplan_l.Crossed(dns_s))
                        + H.Dot(dnplan_l.Crossed(d2ns_s));
    double fp_ss = -d2DPrimT_ds2 * f3_v - 6.0 * dDPrimT_ds * f2_v * f_s
                 - DPrimT * (6.0 * f_v * f_s * f_s + 3.0 * f2_v * f_ss);

    double dDSecnT_ds = 2.0 * dnxns.Dot(dnplan_l.Crossed(dns_s))
                      + nxdns.Dot(d2nplan_l.Crossed(ns_raw))
                      + H.Dot(d2nplan_l.Crossed(dns_s));
    double fpp_s = (6.0 * DPrimT * dDPrimT_ds * f2_v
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
    double p3 = d3nplan_l.Dot(ns_raw);
    gp_Vec v3;
    v3.SetLinearForm(p3, nplan_l, 3 * p2, dnplan_l, 3 * p1, d2nplan_l);
    v3 += ndotns * d3nplan_l;
    double DTertT = 3.0 * dnxns.Dot(d2nplan_l.Crossed(ns_raw)) + H.Dot(d3nplan_l.Crossed(ns_raw));
    double fppp = -(15.0 * DPrimT * DPrimT * DPrimT * f2_v * f2_v
                  - 9.0 * DPrimT * DSecnT * f2_v + DTertT) * f3_v;
    gp_Vec d3n_tw;
    d3n_tw.SetLinearForm(fppp, v0, 3.0 * fpp, v1_v, 3.0 * fp, v2_v);
    d3n_tw += f_v * v3;

    // Mixed X''⊗X' and X''·∂n/∂X∂t terms
    gp_Vec mixNw;
    mixNw.SetLinearForm(sa2 * sa, d2nw_uu, (sa2 * sb + sb2 * sa), d2nw_uv, sb2 * sb, d2nw_vv);
    gp_Vec mixNwT;
    mixNwT.SetLinearForm(sa2, d2nw_ut, sb2, d2nw_vt);

    // Total d³n1 excluding X''' contribution
    d3nw = 3.0 * mixNw + 3.0 * mixNwT + d3n_ds3 + 3.0 * d2nt_ds2 + 3.0 * dnttt_ds + d3n_tw;

    // Surface point derivatives
    gp_Vec d3S;
    d3S.SetLinearForm(sa * sa * sa, d3u1, 3 * sa * sa * sb, d3uuv1, 3 * sa * sb * sb, d3uvv1);
    d3S += sb * sb * sb * d3v1;
    gp_Vec mixS;
    mixS.SetLinearForm(sa2 * sa, d2u1, (sa2 * sb + sb2 * sa), d2uv1, sb2 * sb, d2v1);

    // Curve third total derivative (chain rule through law)
    // d(ptc)/dt = dprmc*d1c
    // d²(ptc)/dt² = d2prmc*d1c + dprmc²*d2c
    // d³(ptc)/dt³ = d3prmc*d1c + 3*d2prmc*dprmc*d2c + dprmc³*d3c
    gp_Vec d3C = d3prmc_l * d1c + 3.0 * d2prmc_l * dprmc_l * d2c_v + dprmc_l * dprmc_l * dprmc_l * d3c;

    // RHS for X'''
    math_Vector sec3(1, 2);
    // E1: nplan·(pts - ptc) = 0
    // d³E1/dt³ = d3nplan·(pts-ptc) + 3*d2nplan·(tgs-tgc) + 3*dnplan·(dtgs-dtgc) + nplan·(d2tgs-d3C)
    // nplan·X'''·∂S/∂X -> LHS.  Remaining nplan part: nplan·(3*mixS + d3S - d3C)
    temp.SetXYZ(pts.XYZ() - ptc.XYZ());
    sec3(1) = -d3nplan_l.Dot(temp) - 3. * d2nplan_l.Dot(tgs - tgc)
            - 3. * dnplan_l.Dot(dtgs - dtgc) - nplan_l.Dot(3. * mixS + d3S - d3C);
    // E2: ||resul||² - ray² = 0
    // d³(resul·resul)/dt³ = 6·dResul·d2Resul + 2·resul·d3Resul
    gp_Vec d3Resul_noXppp;
    d3Resul_noXppp.SetLinearForm(ray, d3nw, 3., mixS);
    d3Resul_noXppp += d3S - d3C;
    sec3(2) = -6. * dResulTotal.Dot(d2ResulTotal) - 2. * resul.Dot(d3Resul_noXppp);

    Resol.Solve(sec3);
    double sa3 = sec3(1), sb3 = sec3(2);

    gp_Vec d2tgs, d2tgc;
    d2tgs.SetLinearForm(sa3, d1u1, sb3, d1v1, 3., mixS);
    d2tgs += d3S;
    d2tgc = d3C;

    // Full D3 of n1 including X''' contribution
    d3nw += sa3 * dnw_u + sb3 * dnw_v;

    // D3 of ns2 via recursive unit-vector formula
    gp_Vec d3ResulTotal;
    d3ResulTotal.SetLinearForm(ray, d3nw, 1., d2tgs);
    d3ResulTotal -= d2tgc;
    double ed3u_v = minusNs2.Dot(d3ResulTotal);
    gp_Vec d2e_v;
    d2e_v.SetLinearForm(invNR, d2ResulTotal, -invNR * ed2u_v, minusNs2);
    d2e_v -= 2.0 * edu_v * invNR * de;
    gp_Vec d3e_v;
    d3e_v.SetLinearForm(invNR, d3ResulTotal, -invNR * ed3u_v, minusNs2);
    d3e_v -= 3.0 * ed2u_v * invNR * de;
    d3e_v -= 3.0 * edu_v * invNR * d2e_v;
    d3n2w = -1.0 * d3e_v;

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
      Weigths(low) = Weigths(upp) = 1.0;
      DPoles(low)  = tgs;
      DPoles(upp)  = tgc;
      D2Poles(low) = dtgs;
      D2Poles(upp) = dtgc;
      D3Poles(low) = d2tgs;
      D3Poles(upp) = d2tgc;
      DWeigths(low) = DWeigths(upp) = 0.0;
      D2Weigths(low) = D2Weigths(upp) = 0.0;
      D3Weigths(low) = D3Weigths(upp) = 0.0;
      return true;
    }

    if (ray > 0.)
    {
      ns.Reverse();
      dnw.Reverse();
      d2nw.Reverse();
      d3nw.Reverse();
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
                               DPoles, D2Poles, D3Poles, Weigths, DWeigths, D2Weigths, D3Weigths);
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
      Weigths(low) = Weigths(upp) = 1.0;
      return false;
    }

    Center.SetXYZ(pts.XYZ() + ray * ns.XYZ());
    if (ray > 0.)
      ns.Reverse();
    if (choix % 2 != 0)
      nplan_l.Reverse();
    GeomFill::GetCircle(myTConv, ns, ns2, nplan_l, pts, ptc, std::abs(ray), Center, Poles, Weigths);
    return false;
  }
  return false;
}

//=================================================================================================

bool BlendFunc_CSCircular::GetSection(const double Param,
                                      const double U,
                                      const double V,
                                      const double /*W*/,
                                      NCollection_Array1<gp_Pnt>& tabP,
                                      NCollection_Array1<gp_Vec>& tabV)
{
  int NbPoint = tabP.Length();
  if (NbPoint != tabV.Length() || NbPoint < 2)
  {
    throw Standard_RangeError();
  }

  int i, lowp = tabP.Lower(), lowv = tabV.Lower();

  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1c, d2c; //,d1u2,d1v2;
  gp_Vec ns, dnplan, dnw, dn2w, ncrn, dncrn, ns2;
  gp_Vec ncrossns, resul;
  gp_Vec resulu, resulv, temp;

  double      norm, ndotns, grosterme;
  double      lambda, Cosa, Sina;
  double      Angle = 0., Dangle = 0.;
  math_Vector sol(1, 2), valsol(1, 2), secmember(1, 2);
  math_Matrix gradsol(1, 2, 1, 2);

  Set(Param);
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  curv->D2(prmc, ptc, d1c, d2c);
  surf->D2(U, V, pts, d1u1, d1v1, d2u1, d2v1, d2uv1);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  temp.SetXYZ(pts.XYZ() - ptc.XYZ());
  secmember(1) = dprmc * (nplan.Dot(d1c)) - dnplan.Dot(temp);

  ns2.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);

  // Derivee de n1 par rapport a w (param sur ligne guide)

  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                    nplan,
                    ndotns / norm,
                    dnplan,
                    grosterme / norm,
                    ns);

  temp.SetLinearForm(ray, dnw, -dprmc, d1c);
  resul.SetLinearForm(ray, ns2, gp_Vec(ptc, pts));

  secmember(2) = -2. * (resul.Dot(temp));

  sol(1) = U;
  sol(2) = V;
  Values(sol, valsol, gradsol);
  math_Gauss Resol(gradsol);

  if (Resol.IsDone())
  {

    Resol.Solve(secmember);

    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = dprmc * d1c;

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
    ns = ns2;
    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    norm = resul.Magnitude();
    dn2w.Divide(norm);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    if (ray > 0.)
    {
      ns.Reverse();
      dnw.Reverse();
    }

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
      Angle = std::acos(Cosa);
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
      lambda = (double)(i - 1) / (double)(NbPoint - 1);
      Cosa   = std::cos(lambda * Angle);
      Sina   = std::sin(lambda * Angle);
      tabP(lowp + i - 1)
        .SetXYZ(pts.XYZ() + std::abs(ray) * ((Cosa - 1) * ns.XYZ() + Sina * ncrn.XYZ()));

      temp.SetLinearForm(-Sina, ns, Cosa, ncrn);
      temp.Multiply(lambda * Dangle);
      temp.Add(((Cosa - 1) * dnw).Added(Sina * dncrn));
      temp.Multiply(std::abs(ray));
      temp.Add(tgs);
      tabV(lowv + i - 1) = temp;
    }
    return true;
  }
  return false;
}

//=================================================================================================

bool BlendFunc_CSCircular::IsRational() const
{
  return (mySShape == BlendFunc_Rational || mySShape == BlendFunc_QuasiAngular);
}

//=================================================================================================

double BlendFunc_CSCircular::GetSectionSize() const
{
  return maxang * std::abs(ray);
}

//=================================================================================================

void BlendFunc_CSCircular::GetMinimalWeight(NCollection_Array1<double>& Weigths) const
{
  BlendFunc::GetMinimalWeights(mySShape, myTConv, minang, maxang, Weigths);
  // On suppose que cela ne depend pas du Rayon!
}

//=================================================================================================

int BlendFunc_CSCircular::NbIntervals(const GeomAbs_Shape S) const
{
  return curv->NbIntervals(BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_CSCircular::Intervals(NCollection_Array1<double>& T, const GeomAbs_Shape S) const
{
  curv->Intervals(T, BlendFunc::NextShape(S));
}

//=================================================================================================

void BlendFunc_CSCircular::GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d)
{
  NbPoles2d = 1;
  BlendFunc::GetShape(mySShape, maxang, NbPoles, NbKnots, Degree, myTConv);
}

//=======================================================================
// function : GetTolerance
// purpose  : Determine les Tolerances a utiliser dans les approximations.
//=======================================================================
void BlendFunc_CSCircular::GetTolerance(const double BoundTol,
                                        const double SurfTol,
                                        const double AngleTol,
                                        math_Vector& Tol3d,
                                        math_Vector& Tol1d) const
{
  const int    low = Tol3d.Lower();
  const int    up  = Tol3d.Upper();
  const double Tol = GeomFill::GetTolerance(myTConv, minang, ray, AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  Tol3d(low + 1) = Tol3d(up - 1) = std::min(Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = std::min(Tol, BoundTol);
}

//=================================================================================================

void BlendFunc_CSCircular::Knots(NCollection_Array1<double>& TKnots)
{
  GeomFill::Knots(myTConv, TKnots);
}

//=================================================================================================

void BlendFunc_CSCircular::Mults(NCollection_Array1<int>& TMults)
{
  GeomFill::Mults(myTConv, TMults);
}

//=================================================================================================

void BlendFunc_CSCircular::Section(const Blend_Point&            P,
                                   NCollection_Array1<gp_Pnt>&   Poles,
                                   NCollection_Array1<gp_Pnt2d>& Poles2d,
                                   NCollection_Array1<double>&   Weights)
{
  gp_Vec d1u1, d1v1; //,d1;
  gp_Vec ns, ns2;    //,temp,np2;
  gp_Pnt Center;

  double norm, u1, v1;

  double prm = P.Parameter();
  int    low = Poles.Lower();
  int    upp = Poles.Upper();

  Set(prm);

  P.ParametersOnS(u1, v1);
  surf->D1(u1, v1, pts, d1u1, d1v1);
  ptc = curv->Value(prmc);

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
  if (ray > 0.)
    ns.Reverse();

  if (choix % 2 != 0)
  {
    nplan.Reverse();
  }

  GeomFill::GetCircle(myTConv, ns, ns2, nplan, pts, ptc, std::abs(ray), Center, Poles, Weights);
}

//=================================================================================================

bool BlendFunc_CSCircular::Section(const Blend_Point&            P,
                                   NCollection_Array1<gp_Pnt>&   Poles,
                                   NCollection_Array1<gp_Vec>&   DPoles,
                                   NCollection_Array1<gp_Pnt2d>& Poles2d,
                                   NCollection_Array1<gp_Vec2d>& DPoles2d,
                                   NCollection_Array1<double>&   Weights,
                                   NCollection_Array1<double>&   DWeights)
{
  gp_Vec d1u1, d1v1, d2u1, d2v1, d2uv1, d1, d2;
  gp_Vec ns, ns2, dnplan, dnw, dn2w; //,np2,dnp2;
  gp_Vec ncrossns;
  gp_Vec resulu, resulv, temp, tgct, resul;

  gp_Pnt Center;

  double norm, ndotns, grosterme;

  math_Vector sol(1, 2), valsol(1, 2), secmember(1, 2);
  math_Matrix gradsol(1, 2, 1, 2);

  double prm = P.Parameter();
  int    low = Poles.Lower();
  int    upp = Poles.Upper();
  bool   istgt;

  Set(prm);
  dnplan.SetLinearForm(1. / normtg, d2gui, -1. / normtg * (nplan.Dot(d2gui)), nplan);

  curv->D2(prmc, ptc, d1, d2);
  P.ParametersOnS(sol(1), sol(2));
  surf->D2(sol(1), sol(2), pts, d1u1, d1v1, d2u1, d2v1, d2uv1);

  ns       = d1u1.Crossed(d1v1);
  ncrossns = nplan.Crossed(ns);
  ndotns   = nplan.Dot(ns);
  norm     = ncrossns.Magnitude();

  ns2.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
  temp.SetXYZ(pts.XYZ() - ptc.XYZ());

  secmember(1) = dprmc * (nplan.Dot(d1)) - dnplan.Dot(temp);

  // Derivee de n1 par rapport a w

  grosterme = ncrossns.Dot(dnplan.Crossed(ns)) / norm / norm;
  dnw.SetLinearForm((dnplan.Dot(ns) - grosterme * ndotns) / norm,
                    nplan,
                    ndotns / norm,
                    dnplan,
                    grosterme / norm,
                    ns);

  temp.SetLinearForm(ray, dnw, -dprmc, d1);
  resul.SetLinearForm(ray, ns2, gp_Vec(ptc, pts));

  secmember(2) = -2. * (resul.Dot(temp));

  Values(sol, valsol, gradsol);
  math_Gauss Resol(gradsol);

  if (Resol.IsDone())
  {

    Resol.Solve(secmember);

    tgs.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tgc = dprmc * d1;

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
    ns = ns2;
    dn2w.SetLinearForm(ray, dnw, -1., tgc, tgs);
    norm = resul.Magnitude();
    dn2w.Divide(norm);
    ns2 = -resul.Normalized();
    dn2w.SetLinearForm(ns2.Dot(dn2w), ns2, -1., dn2w);

    istgt = false;
  }
  else
  {
    ns.SetLinearForm(ndotns / norm, nplan, -1. / norm, ns);
    ns2   = -resul.Normalized();
    istgt = true;
  }

  // Les poles 2d

  Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
  }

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

  if (ray > 0.)
  {
    ns.Reverse();
    if (!istgt)
    {
      dnw.Reverse();
    }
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
                               std::abs(ray),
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
    GeomFill::GetCircle(myTConv, ns, ns2, nplan, pts, ptc, std::abs(ray), Center, Poles, Weights);
    return false;
  }
}

void BlendFunc_CSCircular::Resolution(const int, const double Tol, double& TolU, double& TolV) const
{
  TolU = surf->UResolution(Tol);
  TolV = surf->VResolution(Tol);
}
