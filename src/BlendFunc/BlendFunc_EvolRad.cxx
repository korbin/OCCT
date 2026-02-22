// Created on: 1993-12-20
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

#include <Adaptor3d_Curve.hxx>
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_EvolRad.hxx>
#include <CSLib.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <gp_Circ.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <gp_Vec2d.hxx>
#include <Law_Function.hxx>
#include <math_Gauss.hxx>
#include <math_Matrix.hxx>
#include <math_SVD.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_NotImplemented.hxx>
#include <TColStd_SequenceOfReal.hxx>

#define Eps 1.e-15

static void FusionneIntervalles(const TColStd_Array1OfReal& I1,
                                const TColStd_Array1OfReal& I2,
                                TColStd_SequenceOfReal&     Seq)
{
  Standard_Integer ind1 = 1, ind2 = 1;
  Standard_Real    Epspar = Precision::PConfusion() * 0.99;
  // supposed that positioning works with PConfusion()/2
  Standard_Real v1, v2;
  // Initialisation : IND1 and IND2 point at the 1st element
  // of each of 2 tables to be processed. INDS points at the last
  // element of TABSOR

  //--- TABSOR is filled by parsing TABLE1 and TABLE2 simultaneously ---
  //------------------ by removing multiple occurrences ------------

  while ((ind1 <= I1.Upper()) && (ind2 <= I2.Upper()))
  {
    v1 = I1(ind1);
    v2 = I2(ind2);
    if (Abs(v1 - v2) <= Epspar)
    {
      // Here elements of I1 and I2 are suitable.
      Seq.Append((v1 + v2) / 2);
      ind1++;
      ind2++;
    }
    else if (v1 < v2)
    {
      // Here the element of I1 is suitable.
      Seq.Append(v1);
      ind1++;
    }
    else
    {
      // Here the element of TABLE2 is suitable.
      Seq.Append(v2);
      ind2++;
    }
  }

  if (ind1 > I1.Upper())
  {
    //----- Here I1 is empty, to be completed with the end of TABLE2 -------

    for (; ind2 <= I2.Upper(); ind2++)
    {
      Seq.Append(I2(ind2));
    }
  }

  if (ind2 > I2.Upper())
  {
    //----- Here I2 is empty, to be completed with the end of I1 -------

    for (; ind1 <= I1.Upper(); ind1++)
    {
      Seq.Append(I1(ind1));
    }
  }
}

//=================================================================================================

BlendFunc_EvolRad::BlendFunc_EvolRad(const Handle(Adaptor3d_Surface)& S1,
                                     const Handle(Adaptor3d_Surface)& S2,
                                     const Handle(Adaptor3d_Curve)&   C,
                                     const Handle(Law_Function)&      Law)
    : surf1(S1),
      surf2(S2),
      curv(C),
      tcurv(C),
      istangent(Standard_True),
      xval(1, 4),
      E(1, 4),
      DEDX(1, 4, 1, 4),
      DEDT(1, 4),
      D2EDX2(4, 4, 4),
      D2EDXDT(1, 4, 1, 4),
      D2EDT2(1, 4),
      d3ray(0.0),
      D3EDT3(1, 4),
      minang(RealLast()),
      maxang(RealFirst()),
      lengthmin(RealLast()),
      lengthmax(RealFirst()),
      distmin(RealLast()),
      mySShape(BlendFunc_Rational)
{
  fevol = Law;
  tevol = Law;

  // Initialisaton of cash control variables.
  tval = -9.876e100;
  xval.Init(-9.876e100);
  myXOrder = -1;
  myTOrder = -1;
}

//=================================================================================================

Standard_Integer BlendFunc_EvolRad::NbEquations() const
{
  return 4;
}

//=================================================================================================

void BlendFunc_EvolRad::Set(const Standard_Integer Choix)
{
  choix = Choix;
  switch (choix)
  {
    case 1:
    case 2: {
      sg1 = -1.;
      sg2 = -1.;
    }
    break;
    case 3:
    case 4: {
      sg1 = 1.;
      sg2 = -1.;
    }
    break;
    case 5:
    case 6: {
      sg1 = 1.;
      sg2 = 1.;
    }
    break;
    case 7:
    case 8: {
      sg1 = -1.;
      sg2 = 1.;
    }
    break;
    default:
      sg1 = sg2 = -1.;
  }
}

//=================================================================================================

void BlendFunc_EvolRad::Set(const BlendFunc_SectionShape TypeSection)
{
  mySShape = TypeSection;
}

//=======================================================================
// function : ComputeValues
// purpose  : OBLIGATORY passage for all computations
//           This method manages the positioning on Surfaces and Curves
//           Partial calculation of equations and their derivatives
//           Storage of some intermediary results in fields to be
//           used in other methods.
//=======================================================================

Standard_Boolean BlendFunc_EvolRad::ComputeValues(const math_Vector&     X,
                                                  const Standard_Integer Order,
                                                  const Standard_Boolean byParam,
                                                  const Standard_Real    Param)
{
  // static declaration to avoid systematic realloc

  static gp_Vec        d3u1, d3v1, d3uuv1, d3uvv1, d3u2, d3v2, d3uuv2, d3uvv2;
  static gp_Vec        d1gui, d2gui, d3gui;
  static gp_Vec        d4gui;
  static gp_Pnt        ptgui;
  static Standard_Real invnormtg, dinvnormtg, d2invnormtg;
  Standard_Real        T = Param, aux;

  // Case of implicit parameter
  if (!byParam)
  {
    T = param;
  }

  // The work is done already?
  Standard_Boolean lX_OK = (Order <= myXOrder);
  Standard_Integer ii;
  for (ii = 1; ((ii <= X.Length()) && lX_OK); ii++)
  {
    lX_OK = (X(ii) == xval(ii));
  }

  Standard_Boolean t_OK = ((T == tval) && ((Order <= myTOrder) || (!byParam)));

  if (lX_OK && (t_OK))
  {
    return Standard_True;
  }

  // Processing of t
  if (!t_OK)
  {
    tval = T;
    if (byParam)
    {
      myTOrder = Order;
    }
    else
    {
      myTOrder = 0;
    }
    //----- Positioning on the curve and the law----------------
    switch (myTOrder)
    {
      case 0: {
        tcurv->D1(T, ptgui, d1gui);
        nplan = d1gui.Normalized();
        ray   = tevol->Value(T);
      }
      break;

      case 1: {
        tcurv->D2(T, ptgui, d1gui, d2gui);
        nplan     = d1gui.Normalized();
        invnormtg = ((Standard_Real)1) / d1gui.Magnitude();
        dnplan.SetLinearForm(invnormtg, d2gui, -invnormtg * (nplan.Dot(d2gui)), nplan);

        tevol->D1(T, ray, dray);
      }
      break;
      case 2: {
        tcurv->D3(T, ptgui, d1gui, d2gui, d3gui);
        nplan     = d1gui.Normalized();
        invnormtg = ((Standard_Real)1) / d1gui.Magnitude();
        dnplan.SetLinearForm(invnormtg, d2gui, -invnormtg * (nplan.Dot(d2gui)), nplan);
        dinvnormtg = -nplan.Dot(d2gui) * invnormtg * invnormtg;
        d2nplan.SetLinearForm(invnormtg, d3gui, dinvnormtg, d2gui);
        aux = dinvnormtg * (nplan.Dot(d2gui)) + invnormtg * (dnplan.Dot(d2gui) + nplan.Dot(d3gui));
        d2nplan.SetLinearForm(-invnormtg * (nplan.Dot(d2gui)), dnplan, -aux, nplan, d2nplan);

        tevol->D2(T, ray, dray, d2ray);
        break;
      }
      case 3: {
        tcurv->D3(T, ptgui, d1gui, d2gui, d3gui);
        d4gui = tcurv->DN(T, 4);
        nplan     = d1gui.Normalized();
        invnormtg = ((Standard_Real)1) / d1gui.Magnitude();

        dnplan.SetLinearForm(invnormtg, d2gui, -invnormtg * (nplan.Dot(d2gui)), nplan);
        dinvnormtg = -nplan.Dot(d2gui) * invnormtg * invnormtg;

        d2nplan.SetLinearForm(invnormtg, d3gui, dinvnormtg, d2gui);
        aux = dinvnormtg * (nplan.Dot(d2gui))
            + invnormtg * (dnplan.Dot(d2gui) + nplan.Dot(d3gui));
        d2nplan.SetLinearForm(-invnormtg * (nplan.Dot(d2gui)), dnplan, -aux, nplan, d2nplan);

        // d2invnormtg
        {
          Standard_Real alpha  = nplan.Dot(d2gui);
          Standard_Real dalpha = dnplan.Dot(d2gui) + nplan.Dot(d3gui);
          d2invnormtg   = -dalpha * invnormtg * invnormtg
                        - alpha * 2.0 * invnormtg * dinvnormtg;
        }

        // d3nplan
        {
          gp_Vec term1;
          term1.SetLinearForm(dinvnormtg, d3gui, invnormtg, d4gui);

          gp_Vec term2;
          term2.SetLinearForm(d2invnormtg, d2gui, dinvnormtg, d3gui);

          Standard_Real alpha  = nplan.Dot(d2gui);
          Standard_Real dalpha = dnplan.Dot(d2gui) + nplan.Dot(d3gui);
          gp_Vec term3;
          term3.SetLinearForm(-dinvnormtg * alpha - invnormtg * dalpha, dnplan,
                              -invnormtg * alpha, d2nplan);

          Standard_Real daux = d2invnormtg * alpha + 2.0 * dinvnormtg * dalpha
                      + invnormtg * (d2nplan.Dot(d2gui) + 2.0 * dnplan.Dot(d3gui) + nplan.Dot(d4gui));
          gp_Vec term4;
          term4.SetLinearForm(-daux, nplan, -aux, dnplan);

          d3nplan = term1;
          d3nplan += term2;
          d3nplan += term3;
          d3nplan += term4;
        }

        tevol->D3(T, ray, dray, d2ray, d3ray);
        break;
      }
      default:
        return Standard_False;
    }
  }

  // Processing of X
  if (!lX_OK)
  {
    xval     = X;
    myXOrder = Order;
    //-------------- Positioning on surfaces -----------------
    switch (myXOrder)
    {
      case 0: {
        surf1->D1(X(1), X(2), pts1, d1u1, d1v1);
        nsurf1 = d1u1.Crossed(d1v1);
        surf2->D1(X(3), X(4), pts2, d1u2, d1v2);
        nsurf2 = d1u2.Crossed(d1v2);
        break;
      }
      case 1: {
        surf1->D2(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
        nsurf1 = d1u1.Crossed(d1v1);
        dns1u1 = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
        dns1v1 = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));

        surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
        nsurf2 = d1u2.Crossed(d1v2);
        dns1u2 = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
        dns1v2 = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));

        break;
      }
      case 2: {
        surf1->D3(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1, d3u1, d3v1, d3uuv1, d3uvv1);
        nsurf1 = d1u1.Crossed(d1v1);
        surf2->D3(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2, d3u2, d3v2, d3uuv2, d3uvv2);
        nsurf2 = d1u2.Crossed(d1v2);
        break;
      }
      case 3: {
        surf1->D3(X(1), X(2), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1, d3u1, d3v1, d3uuv1, d3uvv1);
        nsurf1 = d1u1.Crossed(d1v1);
        dns1u1 = d2u1.Crossed(d1v1).Added(d1u1.Crossed(d2uv1));
        dns1v1 = d2uv1.Crossed(d1v1).Added(d1u1.Crossed(d2v1));

        d4u1    = surf1->DN(X(1), X(2), 4, 0);
        d4uuuv1 = surf1->DN(X(1), X(2), 3, 1);
        d4uuvv1 = surf1->DN(X(1), X(2), 2, 2);
        d4uvvv1 = surf1->DN(X(1), X(2), 1, 3);
        d4v1    = surf1->DN(X(1), X(2), 0, 4);

        surf2->D3(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2, d3u2, d3v2, d3uuv2, d3uvv2);
        nsurf2 = d1u2.Crossed(d1v2);
        dns1u2 = d2u2.Crossed(d1v2).Added(d1u2.Crossed(d2uv2));
        dns1v2 = d2uv2.Crossed(d1v2).Added(d1u2.Crossed(d2v2));

        d4u2    = surf2->DN(X(3), X(4), 4, 0);
        d4uuuv2 = surf2->DN(X(3), X(4), 3, 1);
        d4uuvv2 = surf2->DN(X(3), X(4), 2, 2);
        d4uvvv2 = surf2->DN(X(3), X(4), 1, 3);
        d4v2    = surf2->DN(X(3), X(4), 0, 4);
        break;
      }
      default:
        return Standard_False;
    }
    // Case of degenerated surfaces
    if (nsurf1.Magnitude() < Eps)
    {
      //     gp_Vec normal;
      gp_Pnt2d P(X(1), X(2));
      if (Order == 0)
        BlendFunc::ComputeNormal(surf1, P, nsurf1);
      else
        BlendFunc::ComputeDNormal(surf1, P, nsurf1, dns1u1, dns1v1);
    }
    if (nsurf2.Magnitude() < Eps)
    {
      //     gp_Vec normal;
      gp_Pnt2d P(X(3), X(4));
      if (Order == 0)
        BlendFunc::ComputeNormal(surf2, P, nsurf2);
      else
        BlendFunc::ComputeDNormal(surf2, P, nsurf2, dns1u2, dns1v2);
    }
  }

  // -------------------- Positioning of order 0 ---------------------
  Standard_Real invnorm1, invnorm2, ndotns1, ndotns2, theD;
  Standard_Real ray1 = sg1 * ray;
  Standard_Real ray2 = sg2 * ray;
  gp_Vec        ncrossns1, ncrossns2, resul, temp, n1, n2;

  theD = -(nplan.XYZ().Dot(ptgui.XYZ()));

  E(1) = (nplan.X() * (pts1.X() + pts2.X()) + nplan.Y() * (pts1.Y() + pts2.Y())
          + nplan.Z() * (pts1.Z() + pts2.Z()))
           / 2
         + theD;

  ncrossns1 = nplan.Crossed(nsurf1);
  ncrossns2 = nplan.Crossed(nsurf2);
  invnorm1  = ncrossns1.Magnitude();
  invnorm2  = ncrossns2.Magnitude();

  if (invnorm1 > Eps)
    invnorm1 = ((Standard_Real)1) / invnorm1;
  else
  {
    invnorm1 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }
  if (invnorm2 > Eps)
    invnorm2 = ((Standard_Real)1) / invnorm2;
  else
  {
    invnorm2 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }

  ndotns1 = nplan.Dot(nsurf1);
  ndotns2 = nplan.Dot(nsurf2);

  n1.SetLinearForm(ndotns1, nplan, -1., nsurf1);
  n1.Multiply(invnorm1);
  n2.SetLinearForm(ndotns2, nplan, -1., nsurf2);
  n2.Multiply(invnorm2);

  resul.SetLinearForm(ray1, n1, -ray2, n2, gp_Vec(pts2, pts1));

  E(2) = resul.X();
  E(3) = resul.Y();
  E(4) = resul.Z();

  // -------------------- Positioning of order 1 ---------------------
  if (Order >= 1)
  {
    Standard_Real grosterme, cube, carre;

    DEDX(1, 1) = nplan.Dot(d1u1) / 2;
    DEDX(1, 2) = nplan.Dot(d1v1) / 2;
    DEDX(1, 3) = nplan.Dot(d1u2) / 2;
    DEDX(1, 4) = nplan.Dot(d1v2) / 2;

    cube = invnorm1 * invnorm1 * invnorm1;
    // Derived compared to u1
    grosterme = -ncrossns1.Dot(nplan.Crossed(dns1u1)) * cube;
    dndu1.SetLinearForm(grosterme * ndotns1 + invnorm1 * nplan.Dot(dns1u1),
                        nplan,
                        -grosterme,
                        nsurf1,
                        -invnorm1,
                        dns1u1);

    resul.SetLinearForm(ray1, dndu1, d1u1);
    DEDX(2, 1) = resul.X();
    DEDX(3, 1) = resul.Y();
    DEDX(4, 1) = resul.Z();

    // Derived compared to v1
    grosterme = -ncrossns1.Dot(nplan.Crossed(dns1v1)) * cube;
    dndv1.SetLinearForm(grosterme * ndotns1 + invnorm1 * nplan.Dot(dns1v1),
                        nplan,
                        -grosterme,
                        nsurf1,
                        -invnorm1,
                        dns1v1);

    resul.SetLinearForm(ray1, dndv1, d1v1);
    DEDX(2, 2) = resul.X();
    DEDX(3, 2) = resul.Y();
    DEDX(4, 2) = resul.Z();

    cube = invnorm2 * invnorm2 * invnorm2;
    // Derivee par rapport a u2
    grosterme = -ncrossns2.Dot(nplan.Crossed(dns1u2)) * cube;
    dndu2.SetLinearForm(grosterme * ndotns2 + invnorm2 * nplan.Dot(dns1u2),
                        nplan,
                        -grosterme,
                        nsurf2,
                        -invnorm2,
                        dns1u2);

    resul.SetLinearForm(-ray2, dndu2, -1, d1u2);
    DEDX(2, 3) = resul.X();
    DEDX(3, 3) = resul.Y();
    DEDX(4, 3) = resul.Z();

    // Derived compared to v2
    grosterme = -ncrossns2.Dot(nplan.Crossed(dns1v2)) * cube;
    dndv2.SetLinearForm(grosterme * ndotns2 + invnorm2 * nplan.Dot(dns1v2),
                        nplan,
                        -grosterme,
                        nsurf2,
                        -invnorm2,
                        dns1v2);

    resul.SetLinearForm(-ray2, dndv2, -1, d1v2);
    DEDX(2, 4) = resul.X();
    DEDX(3, 4) = resul.Y();
    DEDX(4, 4) = resul.Z();

    if (byParam)
    {
      temp.SetXYZ((pts1.XYZ() + pts2.XYZ()) / 2 - ptgui.XYZ());
      // Derived from n1 compared to w
      grosterme = ncrossns1.Dot(dnplan.Crossed(nsurf1)) * invnorm1 * invnorm1;
      dn1w.SetLinearForm((dnplan.Dot(nsurf1) - grosterme * ndotns1) * invnorm1,
                         nplan,
                         ndotns1 * invnorm1,
                         dnplan,
                         grosterme * invnorm1,
                         nsurf1);

      // Derived from n2 compared to w
      grosterme = ncrossns2.Dot(dnplan.Crossed(nsurf2)) * invnorm2 * invnorm2;
      dn2w.SetLinearForm((dnplan.Dot(nsurf2) - grosterme * ndotns2) * invnorm2,
                         nplan,
                         ndotns2 * invnorm2,
                         dnplan,
                         grosterme * invnorm2,
                         nsurf2);

      DEDT(1) = dnplan.Dot(temp) - 1. / invnormtg;
      temp.SetLinearForm(ray2, dn2w, sg2 * dray, n2);
      resul.SetLinearForm(ray1, dn1w, sg1 * dray, n1, -1, temp);
      DEDT(2) = resul.X();
      DEDT(3) = resul.Y();
      DEDT(4) = resul.Z();
    }
    // ------   Positioning of order 2  -----------------------------
    if (Order >= 2)
    {
      //     gp_Vec d2ndu1,  d2ndu2, d2ndv1, d2ndv2, d2nduv1, d2nduv2;
      gp_Vec        d2ns1u1, d2ns1u2, d2ns1v1, d2ns1v2, d2ns1uv1, d2ns1uv2;
      Standard_Real uterm, vterm, smallterm, p1, p2, p12;
      Standard_Real DPrim, DSecn;
      D2EDX2.Init(0);

      D2EDX2(1, 1, 1) = nplan.Dot(d2u1) / 2;
      D2EDX2(1, 2, 1) = D2EDX2(1, 1, 2) = nplan.Dot(d2uv1) / 2;
      D2EDX2(1, 2, 2)                   = nplan.Dot(d2v1) / 2;

      D2EDX2(1, 3, 3) = nplan.Dot(d2u2) / 2;
      D2EDX2(1, 4, 3) = D2EDX2(1, 3, 4) = nplan.Dot(d2uv2) / 2;
      D2EDX2(1, 4, 4)                   = nplan.Dot(d2v2) / 2;
      // ================
      // ==  Surface 1 ==
      // ================
      carre = invnorm1 * invnorm1;
      cube  = carre * invnorm1;
      // Derived double compared to u1
      // Derived from the norm
      d2ns1u1.SetLinearForm(1, d3u1.Crossed(d1v1), 2, d2u1.Crossed(d2uv1), 1, d1u1.Crossed(d3uuv1));
      DPrim     = ncrossns1.Dot(nplan.Crossed(dns1u1));
      smallterm = -2 * DPrim * cube;
      DSecn     = ncrossns1.Dot(nplan.Crossed(d2ns1u1)) + (nplan.Crossed(dns1u1)).SquareMagnitude();
      grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

      temp.SetLinearForm(grosterme * ndotns1, nplan, -grosterme, nsurf1);
      p1 = nplan.Dot(dns1u1);
      p2 = nplan.Dot(d2ns1u1);
      d2ndu1.SetLinearForm(invnorm1 * p2 + smallterm * p1,
                           nplan,
                           -smallterm,
                           dns1u1,
                           -invnorm1,
                           d2ns1u1);
      d2ndu1 += temp;
      resul.SetLinearForm(ray1, d2ndu1, d2u1);
      D2EDX2(2, 1, 1) = resul.X();
      D2EDX2(3, 1, 1) = resul.Y();
      D2EDX2(4, 1, 1) = resul.Z();

      // Derived double compared to u1, v1
      // Derived from the norm
      d2ns1uv1 = (d3uuv1.Crossed(d1v1)) + (d2u1.Crossed(d2v1)) + (d1u1.Crossed(d3uvv1));
      uterm    = ncrossns1.Dot(nplan.Crossed(dns1u1));
      vterm    = ncrossns1.Dot(nplan.Crossed(dns1v1));
      DSecn =
        (nplan.Crossed(dns1v1)).Dot(nplan.Crossed(dns1u1)) + ncrossns1.Dot(nplan.Crossed(d2ns1uv1));
      grosterme = (3 * uterm * vterm * carre - DSecn) * cube;
      uterm *= -cube; // and only now
      vterm *= -cube;

      p1 = nplan.Dot(dns1u1);
      p2 = nplan.Dot(dns1v1);
      temp.SetLinearForm(grosterme * ndotns1, nplan, -grosterme, nsurf1, -invnorm1, d2ns1uv1);
      d2nduv1.SetLinearForm(invnorm1 * nplan.Dot(d2ns1uv1) + uterm * p2 + vterm * p1,
                            nplan,
                            -uterm,
                            dns1v1,
                            -vterm,
                            dns1u1);

      d2nduv1 += temp;
      resul.SetLinearForm(ray1, d2nduv1, d2uv1);

      D2EDX2(2, 2, 1) = D2EDX2(2, 1, 2) = resul.X();
      D2EDX2(3, 2, 1) = D2EDX2(3, 1, 2) = resul.Y();
      D2EDX2(4, 2, 1) = D2EDX2(4, 1, 2) = resul.Z();

      // Derived double compared to v1
      // Derived from the norm
      d2ns1v1.SetLinearForm(1, d1u1.Crossed(d3v1), 2, d2uv1.Crossed(d2v1), 1, d3uvv1.Crossed(d1v1));
      DPrim     = ncrossns1.Dot(nplan.Crossed(dns1v1));
      smallterm = -2 * DPrim * cube;
      DSecn     = ncrossns1.Dot(nplan.Crossed(d2ns1v1)) + (nplan.Crossed(dns1v1)).SquareMagnitude();
      grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

      p1 = nplan.Dot(dns1v1);
      p2 = nplan.Dot(d2ns1v1);
      temp.SetLinearForm(grosterme * ndotns1, nplan, -grosterme, nsurf1);
      d2ndv1.SetLinearForm(invnorm1 * p2 + smallterm * p1,
                           nplan,
                           -smallterm,
                           dns1v1,
                           -invnorm1,
                           d2ns1v1);
      d2ndv1 += temp;
      resul.SetLinearForm(ray1, d2ndv1, d2v1);

      D2EDX2(2, 2, 2) = resul.X();
      D2EDX2(3, 2, 2) = resul.Y();
      D2EDX2(4, 2, 2) = resul.Z();
      // ================
      // ==  Surface 2 ==
      // ================
      carre = invnorm2 * invnorm2;
      cube  = carre * invnorm2;
      // Derived double compared to u2
      // Derived from the norm
      d2ns1u2.SetLinearForm(1, d3u2.Crossed(d1v2), 2, d2u2.Crossed(d2uv2), 1, d1u2.Crossed(d3uuv2));
      DPrim     = ncrossns2.Dot(nplan.Crossed(dns1u2));
      smallterm = -2 * DPrim * cube;
      DSecn     = ncrossns2.Dot(nplan.Crossed(d2ns1u2)) + (nplan.Crossed(dns1u2)).SquareMagnitude();
      grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

      temp.SetLinearForm(grosterme * ndotns2, nplan, -grosterme, nsurf2);
      p1 = nplan.Dot(dns1u2);
      p2 = nplan.Dot(d2ns1u2);
      d2ndu2.SetLinearForm(invnorm2 * p2 + smallterm * p1,
                           nplan,
                           -smallterm,
                           dns1u2,
                           -invnorm2,
                           d2ns1u2);
      d2ndu2 += temp;
      resul.SetLinearForm(-ray2, d2ndu2, -1, d2u2);
      D2EDX2(2, 3, 3) = resul.X();
      D2EDX2(3, 3, 3) = resul.Y();
      D2EDX2(4, 3, 3) = resul.Z();

      // Derived double compared to u2, v2
      // Derived from the norm
      d2ns1uv2 = (d3uuv2.Crossed(d1v2)) + (d2u2.Crossed(d2v2)) + (d1u2.Crossed(d3uvv2));
      uterm    = ncrossns2.Dot(nplan.Crossed(dns1u2));
      vterm    = ncrossns2.Dot(nplan.Crossed(dns1v2));
      DSecn =
        (nplan.Crossed(dns1v2)).Dot(nplan.Crossed(dns1u2)) + ncrossns2.Dot(nplan.Crossed(d2ns1uv2));
      grosterme = (3 * uterm * vterm * carre - DSecn) * cube;
      uterm *= -cube; // and only now
      vterm *= -cube;

      p1 = nplan.Dot(dns1u2);
      p2 = nplan.Dot(dns1v2);
      temp.SetLinearForm(grosterme * ndotns2, nplan, -grosterme, nsurf2, -invnorm2, d2ns1uv2);
      d2nduv2.SetLinearForm(invnorm2 * nplan.Dot(d2ns1uv2) + uterm * p2 + vterm * p1,
                            nplan,
                            -uterm,
                            dns1v2,
                            -vterm,
                            dns1u2);

      d2nduv2 += temp;
      resul.SetLinearForm(-ray2, d2nduv2, -1, d2uv2);

      D2EDX2(2, 4, 3) = D2EDX2(2, 3, 4) = resul.X();
      D2EDX2(3, 4, 3) = D2EDX2(3, 3, 4) = resul.Y();
      D2EDX2(4, 4, 3) = D2EDX2(4, 3, 4) = resul.Z();

      // Derived double compared to v2
      // Derived from the norm
      d2ns1v2.SetLinearForm(1, d1u2.Crossed(d3v2), 2, d2uv2.Crossed(d2v2), 1, d3uvv2.Crossed(d1v2));
      DPrim     = ncrossns2.Dot(nplan.Crossed(dns1v2));
      smallterm = -2 * DPrim * cube;
      DSecn     = ncrossns2.Dot(nplan.Crossed(d2ns1v2)) + (nplan.Crossed(dns1v2)).SquareMagnitude();
      grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

      p1 = nplan.Dot(dns1v2);
      p2 = nplan.Dot(d2ns1v2);
      temp.SetLinearForm(grosterme * ndotns2, nplan, -grosterme, nsurf2);
      d2ndv2.SetLinearForm(invnorm2 * p2 + smallterm * p1,
                           nplan,
                           -smallterm,
                           dns1v2,
                           -invnorm2,
                           d2ns1v2);
      d2ndv2 += temp;
      resul.SetLinearForm(-ray2, d2ndv2, -1, d2v2);

      D2EDX2(2, 4, 4) = resul.X();
      D2EDX2(3, 4, 4) = resul.Y();
      D2EDX2(4, 4, 4) = resul.Z();

      if (byParam)
      {
        Standard_Real tterm;
        //  ---------- Double Derivation on t, X --------------------------
        D2EDXDT(1, 1) = dnplan.Dot(d1u1) / 2;
        D2EDXDT(1, 2) = dnplan.Dot(d1v1) / 2;
        D2EDXDT(1, 3) = dnplan.Dot(d1u2) / 2;
        D2EDXDT(1, 4) = dnplan.Dot(d1v2) / 2;

        carre = invnorm1 * invnorm1;
        cube  = carre * invnorm1;
        //--> Derived compared to u1 and t
        tterm     = ncrossns1.Dot(dnplan.Crossed(nsurf1));
        smallterm = -tterm * cube;
        // Derived from the norm
        uterm = ncrossns1.Dot(nplan.Crossed(dns1u1));
        DSecn = (nplan.Crossed(dns1u1)).Dot(dnplan.Crossed(nsurf1))
                + ncrossns1.Dot(dnplan.Crossed(dns1u1));
        grosterme = (3 * uterm * tterm * carre - DSecn) * cube;
        uterm *= -cube;

        p1  = dnplan.Dot(nsurf1);
        p2  = nplan.Dot(dns1u1);
        p12 = dnplan.Dot(dns1u1);

        d2ndtu1.SetLinearForm(invnorm1 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns1,
                              nplan,
                              invnorm1 * p2 + uterm * ndotns1,
                              dnplan,
                              -smallterm,
                              dns1u1);
        d2ndtu1 -= grosterme * nsurf1;

        resul.SetLinearForm(ray1, d2ndtu1, sg1 * dray, dndu1);
        D2EDXDT(2, 1) = resul.X();
        D2EDXDT(3, 1) = resul.Y();
        D2EDXDT(4, 1) = resul.Z();

        //--> Derived compared to v1 and t
        // Derived from the norm
        uterm = ncrossns1.Dot(nplan.Crossed(dns1v1));
        DSecn = (nplan.Crossed(dns1v1)).Dot(dnplan.Crossed(nsurf1))
                + ncrossns1.Dot(dnplan.Crossed(dns1v1));
        grosterme = (3 * uterm * tterm * carre - DSecn) * cube;
        uterm *= -cube;

        p1  = dnplan.Dot(nsurf1);
        p2  = nplan.Dot(dns1v1);
        p12 = dnplan.Dot(dns1v1);
        d2ndtv1.SetLinearForm(invnorm1 * p12 + uterm * p1 + smallterm * p2 + grosterme * ndotns1,
                              nplan,
                              invnorm1 * p2 + uterm * ndotns1,
                              dnplan,
                              -smallterm,
                              dns1v1);
        d2ndtv1 -= grosterme * nsurf1;

        resul.SetLinearForm(ray1, d2ndtv1, sg1 * dray, dndv1);
        D2EDXDT(2, 2) = resul.X();
        D2EDXDT(3, 2) = resul.Y();
        D2EDXDT(4, 2) = resul.Z();

        carre = invnorm2 * invnorm2;
        cube  = carre * invnorm2;
        //--> Derived compared to u2 and t
        tterm     = ncrossns2.Dot(dnplan.Crossed(nsurf2));
        smallterm = -tterm * cube;
        // Derived from the norm
        uterm = ncrossns2.Dot(nplan.Crossed(dns1u2));
        DSecn = (nplan.Crossed(dns1u2)).Dot(dnplan.Crossed(nsurf2))
                + ncrossns2.Dot(dnplan.Crossed(dns1u2));
        grosterme = (3 * uterm * tterm * carre - DSecn) * cube;
        uterm *= -cube;

        p1  = dnplan.Dot(nsurf2);
        p2  = nplan.Dot(dns1u2);
        p12 = dnplan.Dot(dns1u2);

        d2ndtu2.SetLinearForm(invnorm2 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns2,
                              nplan,
                              invnorm2 * p2 + uterm * ndotns2,
                              dnplan,
                              -smallterm,
                              dns1u2);
        d2ndtu2 -= grosterme * nsurf2;

        resul.SetLinearForm(-ray2, d2ndtu2, -sg2 * dray, dndu2);
        D2EDXDT(2, 3) = resul.X();
        D2EDXDT(3, 3) = resul.Y();
        D2EDXDT(4, 3) = resul.Z();

        //--> Derived compared to v2 and t
        // Derived from the norm
        uterm = ncrossns2.Dot(nplan.Crossed(dns1v2));
        DSecn = (nplan.Crossed(dns1v2)).Dot(dnplan.Crossed(nsurf2))
                + ncrossns2.Dot(dnplan.Crossed(dns1v2));
        grosterme = (3 * uterm * tterm * carre - DSecn) * cube;
        uterm *= -cube;

        p1  = dnplan.Dot(nsurf2);
        p2  = nplan.Dot(dns1v2);
        p12 = dnplan.Dot(dns1v2);

        d2ndtv2.SetLinearForm(invnorm2 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns2,
                              nplan,
                              invnorm2 * p2 + uterm * ndotns2,
                              dnplan,
                              -smallterm,
                              dns1v2);
        d2ndtv2 -= grosterme * nsurf2;

        resul.SetLinearForm(-ray2, d2ndtv2, -sg2 * dray, dndv2);
        D2EDXDT(2, 4) = resul.X();
        D2EDXDT(3, 4) = resul.Y();
        D2EDXDT(4, 4) = resul.Z();

        //  ---------- Double derivation on t -----------------------------
        // Derived from n1 compared to w
        carre = invnorm1 * invnorm1;
        cube  = carre * invnorm1;
        // Derived from the norm
        DPrim     = ncrossns1.Dot(dnplan.Crossed(nsurf1));
        smallterm = -2 * DPrim * cube;
        DSecn = (dnplan.Crossed(nsurf1)).SquareMagnitude() + ncrossns1.Dot(d2nplan.Crossed(nsurf1));
        grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

        p1 = dnplan.Dot(nsurf1);
        p2 = d2nplan.Dot(nsurf1);

        temp.SetLinearForm(grosterme * ndotns1, nplan, -grosterme, nsurf1);
        d2n1w.SetLinearForm(smallterm * p1 + invnorm1 * p2,
                            nplan,
                            smallterm * ndotns1 + 2 * invnorm1 * p1,
                            dnplan,
                            ndotns1 * invnorm1,
                            d2nplan);
        d2n1w += temp;

        // Derived from n2 compared to w
        carre = invnorm2 * invnorm2;
        cube  = carre * invnorm2;
        // Derived from the norm
        DPrim     = ncrossns2.Dot(dnplan.Crossed(nsurf2));
        smallterm = -2 * DPrim * cube;
        DSecn = (dnplan.Crossed(nsurf2)).SquareMagnitude() + ncrossns2.Dot(d2nplan.Crossed(nsurf2));
        grosterme = (3 * DPrim * DPrim * carre - DSecn) * cube;

        p1 = dnplan.Dot(nsurf2);
        p2 = d2nplan.Dot(nsurf2);

        temp.SetLinearForm(grosterme * ndotns2, nplan, -grosterme, nsurf2);
        d2n2w.SetLinearForm(smallterm * p1 + invnorm2 * p2,
                            nplan,
                            smallterm * ndotns2 + 2 * invnorm2 * p1,
                            dnplan,
                            ndotns2 * invnorm2,
                            d2nplan);
        d2n2w += temp;

        temp.SetXYZ((pts1.XYZ() + pts2.XYZ()) / 2 - ptgui.XYZ());
        D2EDT2(1) = d2nplan.Dot(temp) - 2 * dnplan.Dot(d1gui) - nplan.Dot(d2gui);

        resul.SetLinearForm(ray1, d2n1w, 2 * sg1 * dray, dn1w, sg1 * d2ray, n1);
        temp.SetLinearForm(ray2, d2n2w, 2 * sg2 * dray, dn2w, sg2 * d2ray, n2);
        resul -= temp;

        D2EDT2(2) = resul.X();
        D2EDT2(3) = resul.Y();
        D2EDT2(4) = resul.Z();
      }

      // ------   Positioning of order 3  -----------------------------
      if (Order == 3 && byParam)
      {
        Standard_Real DTert;

        // --- D3n1w: third pure-t derivative of blend normal on surface 1 ---
        carre = invnorm1 * invnorm1;
        cube  = carre * invnorm1;
        {
          Standard_Real f = invnorm1;
          DPrim = ncrossns1.Dot(dnplan.Crossed(nsurf1));
          DSecn = (dnplan.Crossed(nsurf1)).SquareMagnitude()
                + ncrossns1.Dot(d2nplan.Crossed(nsurf1));
          DTert = 3.0 * (dnplan.Crossed(nsurf1)).Dot(d2nplan.Crossed(nsurf1))
                + ncrossns1.Dot(d3nplan.Crossed(nsurf1));

          Standard_Real fp   = -DPrim * cube;
          Standard_Real fpp  = (3.0 * DPrim * DPrim * carre - DSecn) * cube;
          Standard_Real fppp = -(15.0 * DPrim * DPrim * DPrim * carre * carre
                        - 9.0 * DPrim * DSecn * carre + DTert) * cube;

          Standard_Real p1_  = dnplan.Dot(nsurf1);
          Standard_Real p2_  = d2nplan.Dot(nsurf1);
          Standard_Real p3_  = d3nplan.Dot(nsurf1);

          gp_Vec v3;
          v3.SetLinearForm(p3_, nplan, 3.0 * p2_, dnplan, 3.0 * p1_, d2nplan);
          v3.SetLinearForm(1.0, v3, ndotns1, d3nplan);

          gp_Vec v2;
          v2.SetLinearForm(p2_, nplan, 2.0 * p1_, dnplan, ndotns1, d2nplan);

          gp_Vec v1;
          v1.SetLinearForm(p1_, nplan, ndotns1, dnplan);

          gp_Vec v0;
          v0.SetLinearForm(ndotns1, nplan, -1.0, nsurf1);

          d3n1w.SetLinearForm(fppp, v0, 3.0 * fpp, v1, 3.0 * fp, v2);
          d3n1w.SetLinearForm(1.0, d3n1w, f, v3);
        }

        // --- D3n2w: third pure-t derivative of blend normal on surface 2 ---
        carre = invnorm2 * invnorm2;
        cube  = carre * invnorm2;
        {
          Standard_Real f = invnorm2;
          DPrim = ncrossns2.Dot(dnplan.Crossed(nsurf2));
          DSecn = (dnplan.Crossed(nsurf2)).SquareMagnitude()
                + ncrossns2.Dot(d2nplan.Crossed(nsurf2));
          DTert = 3.0 * (dnplan.Crossed(nsurf2)).Dot(d2nplan.Crossed(nsurf2))
                + ncrossns2.Dot(d3nplan.Crossed(nsurf2));

          Standard_Real fp   = -DPrim * cube;
          Standard_Real fpp  = (3.0 * DPrim * DPrim * carre - DSecn) * cube;
          Standard_Real fppp = -(15.0 * DPrim * DPrim * DPrim * carre * carre
                        - 9.0 * DPrim * DSecn * carre + DTert) * cube;

          Standard_Real p1_  = dnplan.Dot(nsurf2);
          Standard_Real p2_  = d2nplan.Dot(nsurf2);
          Standard_Real p3_  = d3nplan.Dot(nsurf2);

          gp_Vec v3;
          v3.SetLinearForm(p3_, nplan, 3.0 * p2_, dnplan, 3.0 * p1_, d2nplan);
          v3.SetLinearForm(1.0, v3, ndotns2, d3nplan);

          gp_Vec v2;
          v2.SetLinearForm(p2_, nplan, 2.0 * p1_, dnplan, ndotns2, d2nplan);

          gp_Vec v1;
          v1.SetLinearForm(p1_, nplan, ndotns2, dnplan);

          gp_Vec v0;
          v0.SetLinearForm(ndotns2, nplan, -1.0, nsurf2);

          d3n2w.SetLinearForm(fppp, v0, 3.0 * fpp, v1, 3.0 * fp, v2);
          d3n2w.SetLinearForm(1.0, d3n2w, f, v3);
        }

        // --- D3EDT3: third pure-t derivative of E ---
        // E(1) involves nplan and ptgui only (no ray)
        temp.SetXYZ((pts1.XYZ() + pts2.XYZ()) / 2 - ptgui.XYZ());
        D3EDT3(1) = d3nplan.Dot(temp)
                   - 3.0 * d2nplan.Dot(d1gui) - 3.0 * dnplan.Dot(d2gui) - nplan.Dot(d3gui);

        // E(2-4) = ray1*n1 - ray2*n2 + (pts2-pts1)
        // d³/dt³(ray_i * n_i) = ray_i*d3niw + 3*sg_i*dray*d2niw + 3*sg_i*d2ray*dniw + sg_i*d3ray*n_i
        resul.SetLinearForm(ray1, d3n1w, 3.0 * sg1 * dray, d2n1w, 3.0 * sg1 * d2ray, dn1w);
        resul += sg1 * d3ray * n1;
        temp.SetLinearForm(ray2, d3n2w, 3.0 * sg2 * dray, d2n2w, 3.0 * sg2 * d2ray, dn2w);
        temp += sg2 * d3ray * n2;
        resul -= temp;

        D3EDT3(2) = resul.X();
        D3EDT3(3) = resul.Y();
        D3EDT3(4) = resul.Z();
      }
    }
  }
  return Standard_True;
}

//=================================================================================================

void BlendFunc_EvolRad::Set(const Standard_Real Param)
{
  param = Param;
}

//=======================================================================
// function : Set
// purpose  : Segments curve in its useful part.
//           Small precision is taken at random
//=======================================================================

void BlendFunc_EvolRad::Set(const Standard_Real First, const Standard_Real Last)
{
  tcurv = curv->Trim(First, Last, 1.e-12);
  tevol = fevol->Trim(First, Last, 1.e-12);
}

//=================================================================================================

void BlendFunc_EvolRad::GetTolerance(math_Vector& Tolerance, const Standard_Real Tol) const
{
  Tolerance(1) = surf1->UResolution(Tol);
  Tolerance(2) = surf1->VResolution(Tol);
  Tolerance(3) = surf2->UResolution(Tol);
  Tolerance(4) = surf2->VResolution(Tol);
}

//=================================================================================================

void BlendFunc_EvolRad::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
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
      Standard_Real range = (SupBound(i) - InfBound(i));
      InfBound(i) -= range;
      SupBound(i) += range;
    }
  }
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::IsSolution(const math_Vector& Sol, const Standard_Real Tol)

{
  Standard_Real    norm, Cosa, Sina, Angle;
  Standard_Boolean Ok = Standard_True;

  Ok = ComputeValues(Sol, 1, Standard_True, param);

  if (Abs(E(1)) <= Tol && E(2) * E(2) + E(3) * E(3) + E(4) * E(4) <= Tol * Tol)
  {

    // ns1, ns2, np are copied locally to avoid crushing the fields !
    gp_Vec ns1, ns2, np;
    ns1 = nsurf1;
    ns2 = nsurf2;
    np  = nplan;

    norm = nplan.Crossed(ns1).Magnitude();
    if (norm < Eps)
    {
      norm = 1; // Unsatisfactory, but it is not necessary to stop
    }
    ns1.SetLinearForm(nplan.Dot(ns1) / norm, nplan, -1. / norm, ns1);

    norm = nplan.Crossed(ns2).Magnitude();
    if (norm < Eps)
    {
      norm = 1; // Unsatisfactory, but it is not necessary to stop
    }
    ns2.SetLinearForm(nplan.Dot(ns2) / norm, nplan, -1. / norm, ns2);

    Standard_Real maxpiv = 1.e-14;
    math_Gauss    Resol(DEDX, maxpiv);
    istangent = Standard_False;
    if (Resol.IsDone())
    {
      math_Vector controle(1, 4), solution(1, 4), tolerances(1, 4);
      GetTolerance(tolerances, Tol);
      Resol.Solve(-DEDT, solution);
      controle = DEDT.Added(DEDX.Multiplied(solution));
      if (Abs(controle(1)) > tolerances(1) || Abs(controle(2)) > tolerances(2)
          || Abs(controle(3)) > tolerances(3) || Abs(controle(4)) > tolerances(4))
      {
#ifdef OCCT_DEBUG
        std::cout << "Cheminement : echec calcul des derivees" << std::endl;
#endif
        istangent = Standard_True;
      }
      if (!istangent)
      {
        tg1.SetLinearForm(solution(1), d1u1, solution(2), d1v1);
        tg2.SetLinearForm(solution(3), d1u2, solution(4), d1v2);
        tg12d.SetCoord(solution(1), solution(2));
        tg22d.SetCoord(solution(3), solution(4));
      }
    }
    else
    {
      istangent = Standard_True;
    }
    // update of maxang

    if (sg1 > 0.)
    { // sg1*ray
      ns1.Reverse();
    }
    if (sg2 > 0.)
    { // sg2*ray
      ns2.Reverse();
    }
    Cosa = ns1.Dot(ns2);
    Sina = nplan.Dot(ns1.Crossed(ns2));
    if (choix % 2 != 0)
    {
      Sina = -Sina; // nplan is changed into -nplan
    }

    if (Cosa > 1.)
    {
      Cosa = 1.;
      Sina = 0.;
    }
    Angle = ACos(Cosa);
    // Reframing on ]-pi/2, 3pi/2]
    if (Sina < 0.)
    {
      if (Cosa > 0.)
        Angle = -Angle;
      else
        Angle = 2. * M_PI - Angle;
    }

    if (Abs(Angle) > maxang)
    {
      maxang = Abs(Angle);
    }
    if (Abs(Angle) < minang)
    {
      minang = Abs(Angle);
    }
    if (Abs(Angle * ray) < lengthmin)
    {
      lengthmin = Abs(Angle * ray);
    }
    if (Abs(Angle * ray) > lengthmax)
    {
      lengthmax = Abs(Angle * ray);
    }
    distmin = Min(distmin, pts1.Distance(pts2));

    return Ok;
  }
  istangent = Standard_True;
  return Standard_False;
}

//=================================================================================================

Standard_Real BlendFunc_EvolRad::GetMinimalDistance() const
{
  return distmin;
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::Value(const math_Vector& X, math_Vector& F)
{
  Standard_Boolean Ok;
  Ok = ComputeValues(X, 0);
  F  = E;
  return Ok;
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::Derivatives(const math_Vector& X, math_Matrix& D)
{
  Standard_Boolean Ok;
  Ok = ComputeValues(X, 1);
  D  = DEDX;
  return Ok;
}

Standard_Boolean BlendFunc_EvolRad::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  Standard_Boolean Ok;
  Ok = ComputeValues(X, 1);
  F  = E;
  D  = DEDX;
  return Ok;
}

//=================================================================================================

void BlendFunc_EvolRad::Tangent(const Standard_Real U1,
                                const Standard_Real V1,
                                const Standard_Real U2,
                                const Standard_Real V2,
                                gp_Vec&             TgF,
                                gp_Vec&             TgL,
                                gp_Vec&             NmF,
                                gp_Vec&             NmL) const
{
  gp_Pnt        Center;
  gp_Vec        ns1;
  Standard_Real invnorm1;

  if ((U1 != xval(1)) || (V1 != xval(2)) || (U2 != xval(3)) || (V2 != xval(4)))
  {
    gp_Vec d1u, d1v;
    gp_Pnt bid;
#ifdef OCCT_DEBUG
    std::cout << " erreur de tengent !!!!!!!!!!!!!!!!!!!!" << std::endl;
#endif
    surf1->D1(U1, V1, bid, d1u, d1v);
    NmF = ns1 = d1u.Crossed(d1v);
    surf2->D1(U2, V2, bid, d1u, d1v);
    NmL = d1u.Crossed(d1v);
  }
  else
  {
    NmF = ns1 = nsurf1;
    NmL       = nsurf2;
  }

  invnorm1 = nplan.Crossed(ns1).Magnitude();
  if (invnorm1 < Eps)
    invnorm1 = 1;
  else
    invnorm1 = 1. / invnorm1;
  ns1.SetLinearForm(nplan.Dot(ns1) * invnorm1, nplan, -invnorm1, ns1);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());

  TgF = nplan.Crossed(gp_Vec(Center, pts1));
  TgL = nplan.Crossed(gp_Vec(Center, pts2));
  if (choix % 2 == 1)
  {
    TgF.Reverse();
    TgL.Reverse();
  }
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::TwistOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg1.Dot(nplan) < 0.;
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::TwistOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg2.Dot(nplan) < 0.;
}

//=================================================================================================

void BlendFunc_EvolRad::Section(const Standard_Real Param,
                                const Standard_Real U1,
                                const Standard_Real V1,
                                const Standard_Real U2,
                                const Standard_Real V2,
                                Standard_Real&      Pdeb,
                                Standard_Real&      Pfin,
                                gp_Circ&            C)
{
  gp_Pnt Center;
  gp_Vec ns1, np;

  math_Vector X(1, 4);
  X(1)              = U1;
  X(2)              = V1;
  X(3)              = U2;
  X(4)              = V2;
  Standard_Real prm = Param;

  ComputeValues(X, 0, Standard_True, prm);

  ns1 = nsurf1;
  np  = nplan;

  Standard_Real norm1;
  norm1 = nplan.Crossed(ns1).Magnitude();
  if (norm1 < Eps)
  {
    norm1 = 1; // Unsatisfactory, but it is not necessary to stop
  }
  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());

  // ns1 is oriented from the center to pts1
  if (sg1 > 0.)
  {
    ns1.Reverse();
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
  }
  C.SetRadius(Abs(ray));
  C.SetPosition(gp_Ax2(Center, np, ns1));
  Pdeb = 0.;
  Pfin = ElCLib::Parameter(C, pts2);
  // Test of negative and almost null angles : Single Case
  if (Pfin > 1.5 * M_PI)
  {
    np.Reverse();
    C.SetPosition(gp_Ax2(Center, np, ns1));
    Pfin = ElCLib::Parameter(C, pts2);
  }
  if (Pfin < Precision::PConfusion())
    Pfin += Precision::PConfusion();
}

//=================================================================================================

const gp_Pnt& BlendFunc_EvolRad::PointOnS1() const
{
  return pts1;
}

//=================================================================================================

const gp_Pnt& BlendFunc_EvolRad::PointOnS2() const
{
  return pts2;
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::IsTangencyPoint() const
{
  return istangent;
}

//=================================================================================================

const gp_Vec& BlendFunc_EvolRad::TangentOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg1;
}

//=================================================================================================

const gp_Vec& BlendFunc_EvolRad::TangentOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg2;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_EvolRad::Tangent2dOnS1() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg12d;
}

//=================================================================================================

const gp_Vec2d& BlendFunc_EvolRad::Tangent2dOnS2() const
{
  if (istangent)
  {
    throw Standard_DomainError();
  }
  return tg22d;
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::IsRational() const
{
  return (mySShape == BlendFunc_Rational || mySShape == BlendFunc_QuasiAngular);
}

//=================================================================================================

Standard_Real BlendFunc_EvolRad::GetSectionSize() const
{
  return lengthmax;
}

//=================================================================================================

void BlendFunc_EvolRad::GetMinimalWeight(TColStd_Array1OfReal& Weights) const
{
  BlendFunc::GetMinimalWeights(mySShape, myTConv, minang, maxang, Weights);
}

//=================================================================================================

Standard_Integer BlendFunc_EvolRad::NbIntervals(const GeomAbs_Shape S) const
{
  Standard_Integer Nb_Int_Courbe, Nb_Int_Loi;
  Nb_Int_Courbe = curv->NbIntervals(BlendFunc::NextShape(S));
  Nb_Int_Loi    = fevol->NbIntervals(S);

  if (Nb_Int_Loi == 1)
  {
    return Nb_Int_Courbe;
  }

  TColStd_Array1OfReal   IntC(1, Nb_Int_Courbe + 1);
  TColStd_Array1OfReal   IntL(1, Nb_Int_Loi + 1);
  TColStd_SequenceOfReal Inter;
  curv->Intervals(IntC, BlendFunc::NextShape(S));
  fevol->Intervals(IntL, S);

  FusionneIntervalles(IntC, IntL, Inter);
  return Inter.Length() - 1;
}

//=================================================================================================

void BlendFunc_EvolRad::Intervals(TColStd_Array1OfReal& T, const GeomAbs_Shape S) const
{
  Standard_Integer Nb_Int_Courbe, Nb_Int_Loi;
  Nb_Int_Courbe = curv->NbIntervals(BlendFunc::NextShape(S));
  Nb_Int_Loi    = fevol->NbIntervals(S);

  if (Nb_Int_Loi == 1)
  {
    curv->Intervals(T, BlendFunc::NextShape(S));
  }
  else
  {
    TColStd_Array1OfReal   IntC(1, Nb_Int_Courbe + 1);
    TColStd_Array1OfReal   IntL(1, Nb_Int_Loi + 1);
    TColStd_SequenceOfReal Inter;
    curv->Intervals(IntC, BlendFunc::NextShape(S));
    fevol->Intervals(IntL, S);

    FusionneIntervalles(IntC, IntL, Inter);
    for (Standard_Integer ii = 1; ii <= Inter.Length(); ii++)
    {
      T(ii) = Inter(ii);
    }
  }
}

//=================================================================================================

void BlendFunc_EvolRad::GetShape(Standard_Integer& NbPoles,
                                 Standard_Integer& NbKnots,
                                 Standard_Integer& Degree,
                                 Standard_Integer& NbPoles2d)
{
  NbPoles2d = 2;
  BlendFunc::GetShape(mySShape, maxang, NbPoles, NbKnots, Degree, myTConv);
}

//=======================================================================
// function : GetTolerance
// purpose  : Determine the Tolerance to be used in approximations.
//=======================================================================
void BlendFunc_EvolRad::GetTolerance(const Standard_Real BoundTol,
                                     const Standard_Real SurfTol,
                                     const Standard_Real AngleTol,
                                     math_Vector&        Tol3d,
                                     math_Vector&        Tol1d) const
{
  Standard_Integer low = Tol3d.Lower(), up = Tol3d.Upper();
  Standard_Real    rayon = lengthmin / maxang; // a radius is subtracted
  Standard_Real    Tol;
  Tol = GeomFill::GetTolerance(myTConv, maxang, rayon, AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  Tol3d(low + 1) = Tol3d(up - 1) = Min(Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = Min(Tol, BoundTol);
}

//=================================================================================================

void BlendFunc_EvolRad::Knots(TColStd_Array1OfReal& TKnots)
{
  GeomFill::Knots(myTConv, TKnots);
}

//=================================================================================================

void BlendFunc_EvolRad::Mults(TColStd_Array1OfInteger& TMults)
{
  GeomFill::Mults(myTConv, TMults);
}

//=================================================================================================

void BlendFunc_EvolRad::Section(const Blend_Point&    P,
                                TColgp_Array1OfPnt&   Poles,
                                TColgp_Array1OfPnt2d& Poles2d,
                                TColStd_Array1OfReal& Weights)
{
  gp_Pnt Center;
  gp_Vec ns1, ns2, np;

  math_Vector   X(1, 4);
  Standard_Real prm = P.Parameter();

  Standard_Integer low = Poles.Lower();
  Standard_Integer upp = Poles.Upper();

  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));

  // Calculation and storage of distmin
  ComputeValues(X, 0, Standard_True, prm);
  distmin = Min(distmin, pts1.Distance(pts2));

  // ns1, ns2, np are copied locally to avoid crashing the fields !
  ns1 = nsurf1;
  ns2 = nsurf2;
  np  = nplan;

  Poles2d(Poles2d.Lower()).SetCoord(X(1), X(2));
  Poles2d(Poles2d.Upper()).SetCoord(X(3), X(4));

  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    return;
  }

  Standard_Real norm1, norm2;
  norm1 = nplan.Crossed(ns1).Magnitude();
  norm2 = nplan.Crossed(ns2).Magnitude();
  if (norm1 < Eps)
  {
    norm1 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }
  if (norm2 < Eps)
  {
    norm2 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }

  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);
  ns2.SetLinearForm(nplan.Dot(ns2) / norm2, nplan, -1. / norm2, ns2);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());

  // ns1 (resp. ns2) is oriented from center to pts1 (resp. pts2),
  // and the trihedron ns1,ns2,nplan is made direct.

  if (sg1 > 0.)
  {
    ns1.Reverse();
  }
  if (sg2 > 0.)
  {
    ns2.Reverse();
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
  }

  GeomFill::GetCircle(myTConv, ns1, ns2, np, pts1, pts2, Abs(ray), Center, Poles, Weights);
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::Section(const Blend_Point&    P,
                                            TColgp_Array1OfPnt&   Poles,
                                            TColgp_Array1OfVec&   DPoles,
                                            TColgp_Array1OfPnt2d& Poles2d,
                                            TColgp_Array1OfVec2d& DPoles2d,
                                            TColStd_Array1OfReal& Weights,
                                            TColStd_Array1OfReal& DWeights)
{
  gp_Vec        ns1, ns2, np, dnp, dnorm1w, dnorm2w, tgc;
  Standard_Real norm1, norm2, rayprim;

  gp_Pnt      Center;
  math_Vector sol(1, 4), secmember(1, 4);

  Standard_Real    prm   = P.Parameter();
  Standard_Integer low   = Poles.Lower();
  Standard_Integer upp   = Poles.Upper();
  Standard_Boolean istgt = Standard_True;

  P.ParametersOnS1(sol(1), sol(2));
  P.ParametersOnS2(sol(3), sol(4));

  // Calculation of equations
  ComputeValues(sol, 1, Standard_True, prm);
  distmin = Min(distmin, pts1.Distance(pts2));

  // ns1, ns2, np are copied locally to avoid crashing fields !
  ns1     = nsurf1;
  ns2     = nsurf2;
  np      = nplan;
  dnp     = dnplan;
  rayprim = dray;

  if (!pts1.IsEqual(pts2, 1.e-4))
  {
    // Calculation of derived  Normal processing
    math_Gauss Resol(DEDX, 1.e-9);

    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, secmember);
      istgt = Standard_False;
    }
  }

  if (istgt)
  {
    math_SVD SingRS(DEDX);
    if (SingRS.IsDone())
    {
      SingRS.Solve(-DEDT, secmember, 1.e-6);
      istgt = Standard_False;
    }
  }

  if (!istgt)
  {
    tg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1);
    tg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2);

    dnorm1w.SetLinearForm(secmember(1), dndu1, secmember(2), dndv1, dn1w);
    dnorm2w.SetLinearForm(secmember(3), dndu2, secmember(4), dndv2, dn2w);

    istgt = Standard_False;
  }

  // Tops 2D
  Poles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
  Poles2d(Poles2d.Upper()).SetCoord(sol(3), sol(4));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    DPoles2d(Poles2d.Upper()).SetCoord(secmember(3), secmember(4));
  }

  // the linear case is processed...
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)   = tg1;
      DPoles(upp)   = tg2;
      DWeights(low) = 0.0;
      DWeights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of the circle
  norm1 = nplan.Crossed(ns1).Magnitude();
  norm2 = nplan.Crossed(ns2).Magnitude();
  if (norm1 < Eps)
  {
    norm1 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }
  if (norm2 < Eps)
  {
    norm2 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }

  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);
  ns2.SetLinearForm(nplan.Dot(ns2) / norm2, nplan, -1. / norm2, ns2);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());
  if (!istgt)
  {
    tgc.SetLinearForm(sg1 * ray, dnorm1w, sg1 * dray, ns1, tg1);
  }

  // ns1 is oriented from center to pts1, and  ns2 from center to pts2
  // and the trihedron ns1,ns2,nplan is made direct

  if (sg1 > 0.)
  {
    ns1.Reverse();
    if (!istgt)
    {
      dnorm1w.Reverse();
    }
  }
  if (sg2 > 0.)
  {
    ns2.Reverse();
    if (!istgt)
    {
      dnorm2w.Reverse();
    }
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
  }

  if (ray < 0.)
  { // to avoid Abs(dray) some lines below
    rayprim = -rayprim;
  }

  if (!istgt)
  {
    return GeomFill::GetCircle(myTConv,
                               ns1,
                               ns2,
                               dnorm1w,
                               dnorm2w,
                               np,
                               dnp,
                               pts1,
                               pts2,
                               tg1,
                               tg2,
                               Abs(ray),
                               rayprim,
                               Center,
                               tgc,
                               Poles,
                               DPoles,
                               Weights,
                               DWeights);
  }
  else
  {
    GeomFill::GetCircle(myTConv, ns1, ns2, np, pts1, pts2, Abs(ray), Center, Poles, Weights);
    return Standard_False;
  }
}

//=================================================================================================

Standard_Boolean BlendFunc_EvolRad::Section(const Blend_Point&    P,
                                            TColgp_Array1OfPnt&   Poles,
                                            TColgp_Array1OfVec&   DPoles,
                                            TColgp_Array1OfVec&   D2Poles,
                                            TColgp_Array1OfPnt2d& Poles2d,
                                            TColgp_Array1OfVec2d& DPoles2d,
                                            TColgp_Array1OfVec2d& D2Poles2d,
                                            TColStd_Array1OfReal& Weights,
                                            TColStd_Array1OfReal& DWeights,
                                            TColStd_Array1OfReal& D2Weights)
{
  gp_Vec        ns1, ns2, np, dnp, d2np, dnorm1w, dnorm2w, d2norm1w, d2norm2w;
  gp_Vec        tgc, dtgc, dtg1, dtg2, temp, tempbis;
  Standard_Real norm1, norm2, rayprim, raysecn;

  gp_Pnt      Center;
  math_Vector X(1, 4), sol(1, 4), secmember(1, 4);
  math_Matrix D2DXdSdt(1, 4, 1, 4);

  Standard_Real    prm   = P.Parameter();
  Standard_Integer low   = Poles.Lower();
  Standard_Integer upp   = Poles.Upper();
  Standard_Boolean istgt = Standard_True;

  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));

  /*
  #ifdef OCCT_DEBUG
    Standard_Real deltat = 1.e-9;
    if (prm==tcurv->LastParameter()){deltat *= -1;} //Pour les discont
    Standard_Real deltaX = 1.e-9;
    Standard_Integer ii, jj;
    gp_Vec d_plan, d1, d2, pdiff;
    math_Matrix M(1,4,1,4), MDiff(1,4,1,4);
    math_Matrix Mu1(1,4,1,4), Mv1(1,4,1,4);
    math_Matrix Mu2(1,4,1,4), Mv2(1,4,1,4);
    math_Vector V(1,4), VDiff(1,4),dx(1,4);

    dx = X;
    dx(1)+=deltaX;
    ComputeValues(dx, 1, Standard_True, prm );
    Mu1 = DEDX;

    dx = X;
    dx(2)+=deltaX;
    ComputeValues(dx, 1, Standard_True, prm);
    Mv1 = DEDX;

    dx = X;
    dx(3)+=deltaX;
    ComputeValues(dx, 1, Standard_True, prm  );
    Mu2 = DEDX;

    dx = X;
    dx(4)+=deltaX;
    ComputeValues(dx, 1,  Standard_True, prm );
    Mv2 = DEDX;

    ComputeValues(X, 1, Standard_True, prm+deltat);
    M = DEDX;
    V = DEDT;
    d_plan = dnplan;
    d1 = dn1w;
    d2 = dn2w;
  # endif
  */
  // Calculs des equations
  ComputeValues(X, 2, Standard_True, prm);
  distmin = Min(distmin, pts1.Distance(pts2));

  /*
  #ifdef OCCT_DEBUG
    MDiff = (M - DEDX)*(1/deltat);
    VDiff = (V - DEDT)*(1/deltat);

    pdiff = (d_plan - dnplan)*(1/deltat);
    if ((pdiff-d2nplan).Magnitude() > 1.e-4*(pdiff.Magnitude()+1.e-1))
      {
        std::cout << "d2nplan = (" << d2nplan.X() << ","<< d2nplan.Y() << ","<< d2nplan.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }

    pdiff = (d1 - dn1w)*(1/deltat);
    if ((pdiff-d2n1w).Magnitude() > 1.e-4*(pdiff.Magnitude()+1.e-1))
      {
        std::cout << "d2n1w   = (" << d2n1w.X() << ","<< d2n1w.Y() << ","<< d2n1w.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }
    pdiff = (d2 - dn2w)*(1/deltat);
    if ((pdiff-d2n2w).Magnitude() > 1.e-4*(pdiff.Magnitude()+1.e-1))
      {
        std::cout << "d2n2w   = (" << d2n2w.X() << ","<< d2n2w.Y() << ","<< d2n2w.Z() <<
  ")"<<std::endl; std::cout << "Diff fi = (" << pdiff.X() << ","<<  pdiff.Y() << ","<<  pdiff.Z() <<
  ")"<<std::endl;
      }


    for ( ii=1; ii<=4; ii++) {
      if (Abs(VDiff(ii)-D2EDT2(ii)) > 1.e-4*(Abs(D2EDT2(ii))+1.e-1))
      {
        std::cout << "erreur sur D2EDT2 : "<< ii << std::endl;
            std::cout << D2EDT2(ii) << " D.F = " << VDiff(ii) << std::endl;
      }
      for (jj=1; jj<=4; jj++) {
        if (Abs(MDiff(ii,jj)-D2EDXDT(ii, jj)) >
            1.e-3*(Abs(D2EDXDT(ii, jj))+1.e-2))
            {
          std::cout << "erreur sur D2EDXDT : "<< ii << " , " << jj << std::endl;
          std::cout << D2EDXDT(ii,jj) << " D.F = " << MDiff(ii,jj) << std::endl;
            }
      }
    }
  // Test de D2EDX2 en u1
    MDiff = (Mu1 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (Abs(MDiff(ii,jj)-D2EDX2(ii, jj, 1)) >
        1.e-4*(Abs(D2EDX2(ii, jj, 1))+1.e-1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 1 << std::endl;
        std::cout << D2EDX2(ii,jj, 1) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }

  // Test de D2EDX2 en v1
    MDiff = (Mv1 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (Abs(MDiff(ii,jj)-D2EDX2(ii, jj, 2)) >
        1.e-4*(Abs(D2EDX2(ii, jj, 2))+1.e-1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 2 << std::endl;
        std::cout << D2EDX2(ii,jj, 2) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }
  // Test de D2EDX2 en u2
    MDiff = (Mu2 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (Abs(MDiff(ii,jj)-D2EDX2(ii, jj, 3)) >
        1.e-4*(Abs(D2EDX2(ii, jj, 3))+1.e-1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , " << 3 << std::endl;
        std::cout << D2EDX2(ii,jj, 3) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }

  // Test de D2EDX2 en v2
    MDiff = (Mv2 - DEDX)/deltaX;
    for (ii=1; ii<=4; ii++) {
      for (jj=1; jj<=4; jj++) {
        if (Abs(MDiff(ii,jj)-D2EDX2(ii, jj, 4)) >
        1.e-4*(Abs(D2EDX2(ii, jj, 4))+1.e-1))
      {
        std::cout << "erreur sur D2EDX2 : "<< ii << " , " << jj << " , "
        << 4 << std::endl;
        std::cout << D2EDX2(ii,jj, 4) << " D.F = " << MDiff(ii,jj) << std::endl;
      }
      }
    }
  #endif
  */

  // ns1, ns2, np are copied locally to avoid crashing the fields
  ns1     = nsurf1;
  ns2     = nsurf2;
  np      = nplan;
  dnp     = dnplan;
  d2np    = d2nplan;
  rayprim = dray;
  raysecn = d2ray;

  if (!pts1.IsEqual(pts2, 1.e-4))
  {
    math_Gauss Resol(DEDX, 1.e-9); // Tolerance to precise
    // Calculation of derived Normal Processing
    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, sol);
      D2EDX2.Multiply(sol, D2DXdSdt);
      secmember = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      Resol.Solve(secmember);
      istgt = Standard_False;
    }
  }

  if (istgt)
  {
    math_SVD    SingRS(DEDX);
    math_Vector Vbis(1, 4);
    if (SingRS.IsDone())
    {
      SingRS.Solve(-DEDT, sol, 1.e-6);
      D2EDX2.Multiply(sol, D2DXdSdt);
      Vbis = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      SingRS.Solve(Vbis, secmember, 1.e-6);
      istgt = Standard_False;
    }
  }

  if (!istgt)
  {
    tg1.SetLinearForm(sol(1), d1u1, sol(2), d1v1);
    tg2.SetLinearForm(sol(3), d1u2, sol(4), d1v2);

    dnorm1w.SetLinearForm(sol(1), dndu1, sol(2), dndv1, dn1w);
    dnorm2w.SetLinearForm(sol(3), dndu2, sol(4), dndv2, dn2w);
    temp.SetLinearForm(sol(1) * sol(1), d2u1, 2 * sol(1) * sol(2), d2uv1, sol(2) * sol(2), d2v1);

    dtg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1, temp);

    temp.SetLinearForm(sol(3) * sol(3), d2u2, 2 * sol(3) * sol(4), d2uv2, sol(4) * sol(4), d2v2);
    dtg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2, temp);

    temp.SetLinearForm(sol(1) * sol(1),
                       d2ndu1,
                       2 * sol(1) * sol(2),
                       d2nduv1,
                       sol(2) * sol(2),
                       d2ndv1);

    tempbis.SetLinearForm(2 * sol(1), d2ndtu1, 2 * sol(2), d2ndtv1, d2n1w);
    temp += tempbis;
    d2norm1w.SetLinearForm(secmember(1), dndu1, secmember(2), dndv1, temp);

    temp.SetLinearForm(sol(3) * sol(3),
                       d2ndu2,
                       2 * sol(3) * sol(4),
                       d2nduv2,
                       sol(4) * sol(4),
                       d2ndv2);
    tempbis.SetLinearForm(2 * sol(3), d2ndtu2, 2 * sol(4), d2ndtv2, d2n2w);
    temp += tempbis;
    d2norm2w.SetLinearForm(secmember(3), dndu2, secmember(4), dndv2, temp);
  }

  // Tops 2d
  Poles2d(Poles2d.Lower()).SetCoord(X(1), X(2));
  Poles2d(Poles2d.Upper()).SetCoord(X(3), X(4));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
    DPoles2d(Poles2d.Upper()).SetCoord(sol(3), sol(4));
    D2Poles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    D2Poles2d(Poles2d.Upper()).SetCoord(secmember(3), secmember(4));
  }

  // the linear is processed...
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)    = tg1;
      DPoles(upp)    = tg2;
      DPoles(low)    = dtg1;
      DPoles(upp)    = dtg2;
      DWeights(low)  = 0.0;
      DWeights(upp)  = 0.0;
      D2Weights(low) = 0.0;
      D2Weights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of the circle
  norm1 = nplan.Crossed(ns1).Magnitude();
  norm2 = nplan.Crossed(ns2).Magnitude();
  if (norm1 < Eps)
  {
    norm1 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }
  if (norm2 < Eps)
  {
    norm2 = 1; // Unsatisfactory, but it is not necessary to stop
#ifdef OCCT_DEBUG
    std::cout << " EvolRad : Surface singuliere " << std::endl;
#endif
  }

  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);
  ns2.SetLinearForm(nplan.Dot(ns2) / norm2, nplan, -1. / norm2, ns2);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());
  if (!istgt)
  {
    tgc.SetLinearForm(sg1 * ray, dnorm1w, sg1 * dray, ns1, tg1);
    dtgc.SetLinearForm(sg1 * ray, d2norm1w, 2 * sg1 * dray, dnorm1w, sg1 * d2ray, ns1);
    dtgc += dtg1;
  }

  // ns1 is oriented from the center to pts1, and ns2 from the center to pts2
  // and the trihedron ns1,ns2,nplan is made direct

  if (sg1 > 0.)
  {
    ns1.Reverse();
    if (!istgt)
    {
      dnorm1w.Reverse();
      d2norm1w.Reverse();
    }
  }
  if (sg2 > 0.)
  {
    ns2.Reverse();
    if (!istgt)
    {
      dnorm2w.Reverse();
      d2norm2w.Reverse();
    }
  }
  if (choix % 2 != 0)
  {
    np.Reverse();
    dnp.Reverse();
    d2np.Reverse();
  }

  if (ray < 0.)
  { // to avoid Abs(dray) several lines below
    rayprim = -rayprim;
    raysecn = -raysecn;
  }

  if (!istgt)
  {
    return GeomFill::GetCircle(myTConv,
                               ns1,
                               ns2,
                               dnorm1w,
                               dnorm2w,
                               d2norm1w,
                               d2norm2w,
                               np,
                               dnp,
                               d2np,
                               pts1,
                               pts2,
                               tg1,
                               tg2,
                               dtg1,
                               dtg2,
                               Abs(ray),
                               rayprim,
                               raysecn,
                               Center,
                               tgc,
                               dtgc,
                               Poles,
                               DPoles,
                               D2Poles,
                               Weights,
                               DWeights,
                               D2Weights);
  }
  else
  {
    GeomFill::GetCircle(myTConv, ns1, ns2, nplan, pts1, pts2, Abs(ray), Center, Poles, Weights);
    return Standard_False;
  }
}

Standard_Boolean BlendFunc_EvolRad::Section(const Blend_Point&            P,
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
  gp_Vec ns1, ns2, np, dnp, d2np, d3np;
  gp_Vec dnorm1w, dnorm2w, d2norm1w, d2norm2w, d3norm1w, d3norm2w;
  gp_Vec tgc, dtgc, d2tgc, dtg1, dtg2, d2tg1, d2tg2;
  gp_Vec temp, tempbis;
  Standard_Real norm1, norm2, rayprim, raysecn, raytert;

  gp_Pnt      Center;
  math_Vector X(1, 4), sol(1, 4), secmember(1, 4), trdmember(1, 4, 0.0);
  math_Matrix D2DXdSdt(1, 4, 1, 4);

  Standard_Real prm   = P.Parameter();
  Standard_Integer    low   = Poles.Lower();
  Standard_Integer    upp   = Poles.Upper();
  Standard_Boolean   istgt = Standard_True;

  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));

  ComputeValues(X, 3, Standard_True, prm);
  distmin = Min(distmin, pts1.Distance(pts2));

  ns1     = nsurf1;
  ns2     = nsurf2;
  np      = nplan;
  dnp     = dnplan;
  d2np    = d2nplan;
  d3np    = d3nplan;
  rayprim = dray;
  raysecn = d2ray;
  raytert = d3ray;
  Standard_Real ray1 = sg1 * ray;
  Standard_Real ray2 = sg2 * ray;

  // Solve for X' and X''
  if (!pts1.IsEqual(pts2, 1.e-4))
  {
    math_Gauss Resol(DEDX, 1.e-9);
    if (Resol.IsDone())
    {
      Resol.Solve(-DEDT, sol);
      D2EDX2.Multiply(sol, D2DXdSdt);
      secmember = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      Resol.Solve(secmember);
      istgt = Standard_False;
    }
  }

  if (istgt)
  {
    math_SVD    SingRS(DEDX);
    math_Vector Vbis(1, 4);
    if (SingRS.IsDone())
    {
      SingRS.Solve(-DEDT, sol, 1.e-6);
      D2EDX2.Multiply(sol, D2DXdSdt);
      Vbis = -(D2EDT2 + (2 * D2EDXDT + D2DXdSdt) * sol);
      SingRS.Solve(Vbis, secmember, 1.e-6);
      istgt = Standard_False;
    }
  }

  if (!istgt)
  {
    const Standard_Real a = sol(1), b = sol(2), c = sol(3), d = sol(4);

    // --- D1/D2 quantities ---
    tg1.SetLinearForm(a, d1u1, b, d1v1);
    tg2.SetLinearForm(c, d1u2, d, d1v2);

    dnorm1w.SetLinearForm(a, dndu1, b, dndv1, dn1w);
    dnorm2w.SetLinearForm(c, dndu2, d, dndv2, dn2w);

    temp.SetLinearForm(a * a, d2u1, 2 * a * b, d2uv1, b * b, d2v1);
    dtg1.SetLinearForm(secmember(1), d1u1, secmember(2), d1v1, temp);
    temp.SetLinearForm(c * c, d2u2, 2 * c * d, d2uv2, d * d, d2v2);
    dtg2.SetLinearForm(secmember(3), d1u2, secmember(4), d1v2, temp);

    temp.SetLinearForm(a * a, d2ndu1, 2 * a * b, d2nduv1, b * b, d2ndv1);
    tempbis.SetLinearForm(2 * a, d2ndtu1, 2 * b, d2ndtv1, d2n1w);
    temp += tempbis;
    d2norm1w.SetLinearForm(secmember(1), dndu1, secmember(2), dndv1, temp);

    temp.SetLinearForm(c * c, d2ndu2, 2 * c * d, d2nduv2, d * d, d2ndv2);
    tempbis.SetLinearForm(2 * c, d2ndtu2, 2 * d, d2ndtv2, d2n2w);
    temp += tempbis;
    d2norm2w.SetLinearForm(secmember(3), dndu2, secmember(4), dndv2, temp);

    // === Analytic D3: same structure as ConstRad, with Leibniz ray terms ===
    gp_Vec ncrossns1_loc = np.Crossed(ns1);
    gp_Vec ncrossns2_loc = np.Crossed(ns2);
    Standard_Real invnorm1_loc  = ncrossns1_loc.Magnitude();
    Standard_Real invnorm2_loc  = ncrossns2_loc.Magnitude();
    if (invnorm1_loc > Eps) invnorm1_loc = 1.0 / invnorm1_loc; else invnorm1_loc = 1.0;
    if (invnorm2_loc > Eps) invnorm2_loc = 1.0 / invnorm2_loc; else invnorm2_loc = 1.0;
    Standard_Real ndotns1_loc = np.Dot(ns1);
    Standard_Real ndotns2_loc = np.Dot(ns2);

    // n1, n2 (normalized blend normals, needed for EvolRad Leibniz terms)
    gp_Vec n1_loc, n2_loc;
    n1_loc.SetLinearForm(ndotns1_loc, np, -1.0, ns1);
    n1_loc.Multiply(invnorm1_loc);
    n2_loc.SetLinearForm(ndotns2_loc, np, -1.0, ns2);
    n2_loc.Multiply(invnorm2_loc);

    // --- Surface 1 ---
    Standard_Real f1 = invnorm1_loc, carre1 = f1 * f1, cube1 = carre1 * f1;

    gp_Vec dns1_s;
    dns1_s.SetLinearForm(a, dns1u1, b, dns1v1);

    gp_Vec d2ns1u1_l, d2ns1uv1_l, d2ns1v1_l, d2ns1_s;
    d2ns1u1_l.SetLinearForm(1, d3u1.Crossed(d1v1), 2, d2u1.Crossed(d2uv1), 1, d1u1.Crossed(d3uuv1));
    d2ns1uv1_l = d3uuv1.Crossed(d1v1) + d2u1.Crossed(d2v1) + d1u1.Crossed(d3uvv1);
    d2ns1v1_l.SetLinearForm(1, d1u1.Crossed(d3v1), 2, d2uv1.Crossed(d2v1), 1, d3uvv1.Crossed(d1v1));
    d2ns1_s.SetLinearForm(a * a, d2ns1u1_l, 2 * a * b, d2ns1uv1_l, b * b, d2ns1v1_l);

    gp_Vec Nuuu1 = d4u1.Crossed(d1v1) + 3.0 * d3u1.Crossed(d2uv1)
                 + 3.0 * d2u1.Crossed(d3uuv1) + d1u1.Crossed(d4uuuv1);
    gp_Vec Nuuv1 = d4uuuv1.Crossed(d1v1) + d3u1.Crossed(d2v1) + d3uuv1.Crossed(d2uv1)
                 + 2.0 * d2u1.Crossed(d3uvv1) + d1u1.Crossed(d4uuvv1);
    gp_Vec Nuvv1 = d4uuvv1.Crossed(d1v1) + 2.0 * d3uuv1.Crossed(d2v1) + d2u1.Crossed(d3v1)
                 + d2uv1.Crossed(d3uvv1) + d1u1.Crossed(d4uvvv1);
    gp_Vec Nvvv1 = d4uvvv1.Crossed(d1v1) + 3.0 * d3uvv1.Crossed(d2v1)
                 + 3.0 * d2uv1.Crossed(d3v1) + d1u1.Crossed(d4v1);
    gp_Vec d3ns1_s;
    d3ns1_s.SetLinearForm(a * a * a, Nuuu1, 3 * a * a * b, Nuuv1, 3 * a * b * b, Nuvv1);
    d3ns1_s += b * b * b * Nvvv1;

    gp_Vec v0_1, v0s_1, v0ss_1, v0sss_1;
    v0_1.SetLinearForm(ndotns1_loc, np, -1.0, ns1);
    v0s_1.SetLinearForm(np.Dot(dns1_s), np, -1.0, dns1_s);
    v0ss_1.SetLinearForm(np.Dot(d2ns1_s), np, -1.0, d2ns1_s);
    v0sss_1.SetLinearForm(np.Dot(d3ns1_s), np, -1.0, d3ns1_s);

    Standard_Real DPrimS1 = ncrossns1_loc.Dot(np.Crossed(dns1_s));
    Standard_Real DSecnS1 = np.Crossed(dns1_s).SquareMagnitude()
                   + ncrossns1_loc.Dot(np.Crossed(d2ns1_s));
    Standard_Real DTertS1 = 3.0 * np.Crossed(dns1_s).Dot(np.Crossed(d2ns1_s))
                   + ncrossns1_loc.Dot(np.Crossed(d3ns1_s));
    Standard_Real f1_s   = -DPrimS1 * cube1;
    Standard_Real f1_ss  = (3.0 * DPrimS1 * DPrimS1 * carre1 - DSecnS1) * cube1;
    Standard_Real f1_sss = -(15.0 * DPrimS1 * DPrimS1 * DPrimS1 * carre1 * carre1
                    - 9.0 * DPrimS1 * DSecnS1 * carre1 + DTertS1) * cube1;

    gp_Vec d3n_ds3_1;
    d3n_ds3_1.SetLinearForm(f1_sss, v0_1, 3.0 * f1_ss, v0s_1, 3.0 * f1_s, v0ss_1);
    d3n_ds3_1 += f1 * v0sss_1;

    Standard_Real DPrimT1 = ncrossns1_loc.Dot(dnp.Crossed(ns1));
    Standard_Real DSecnT1 = dnp.Crossed(ns1).SquareMagnitude()
                   + ncrossns1_loc.Dot(d2np.Crossed(ns1));
    Standard_Real fp1  = -DPrimT1 * cube1;
    Standard_Real fpp1 = (3.0 * DPrimT1 * DPrimT1 * carre1 - DSecnT1) * cube1;

    Standard_Real p1_1 = dnp.Dot(ns1), p2_1 = d2np.Dot(ns1);
    gp_Vec v1_1, v1s_1, v1ss_1;
    v1_1.SetLinearForm(p1_1, np, ndotns1_loc, dnp);
    v1s_1.SetLinearForm(dnp.Dot(dns1_s), np, np.Dot(dns1_s), dnp);
    v1ss_1.SetLinearForm(dnp.Dot(d2ns1_s), np, np.Dot(d2ns1_s), dnp);

    gp_Vec v2_1, v2s_1;
    v2_1.SetLinearForm(p2_1, np, 2 * p1_1, dnp, ndotns1_loc, d2np);
    v2s_1.SetLinearForm(d2np.Dot(dns1_s), np, 2 * dnp.Dot(dns1_s), dnp);
    v2s_1 += np.Dot(dns1_s) * d2np;

    Standard_Real dDPrimT1_ds = np.Crossed(dns1_s).Dot(dnp.Crossed(ns1))
                       + ncrossns1_loc.Dot(dnp.Crossed(dns1_s));
    Standard_Real fp1_s = -dDPrimT1_ds * cube1 + 3.0 * DPrimT1 * DPrimS1 * carre1 * cube1;

    Standard_Real d2DPrimT1_ds2 = np.Crossed(d2ns1_s).Dot(dnp.Crossed(ns1))
                         + 2.0 * np.Crossed(dns1_s).Dot(dnp.Crossed(dns1_s))
                         + ncrossns1_loc.Dot(dnp.Crossed(d2ns1_s));
    Standard_Real fp1_ss = -d2DPrimT1_ds2 * cube1 - 6.0 * dDPrimT1_ds * carre1 * f1_s
                  - DPrimT1 * (6.0 * f1 * f1_s * f1_s + 3.0 * carre1 * f1_ss);

    Standard_Real dDSecnT1_ds = 2.0 * dnp.Crossed(ns1).Dot(dnp.Crossed(dns1_s))
                       + np.Crossed(dns1_s).Dot(d2np.Crossed(ns1))
                       + ncrossns1_loc.Dot(d2np.Crossed(dns1_s));
    Standard_Real fpp1_s = (6.0 * DPrimT1 * dDPrimT1_ds * carre1
                   + 6.0 * DPrimT1 * DPrimT1 * f1 * f1_s - dDSecnT1_ds) * cube1
                  + (3.0 * DPrimT1 * DPrimT1 * carre1 - DSecnT1) * 3.0 * carre1 * f1_s;

    gp_Vec d2nt_ds2_1;
    d2nt_ds2_1.SetLinearForm(fp1_ss, v0_1, 2.0 * fp1_s, v0s_1, fp1, v0ss_1);
    tempbis.SetLinearForm(f1_ss, v1_1, 2.0 * f1_s, v1s_1, f1, v1ss_1);
    d2nt_ds2_1 += tempbis;

    gp_Vec dnttt_ds_1;
    dnttt_ds_1.SetLinearForm(fpp1_s, v0_1, fpp1, v0s_1, 2.0 * fp1_s, v1_1);
    tempbis.SetLinearForm(2.0 * fp1, v1s_1, f1_s, v2_1, f1, v2s_1);
    dnttt_ds_1 += tempbis;

    // --- Surface 2 ---
    Standard_Real f2 = invnorm2_loc, carre2 = f2 * f2, cube2 = carre2 * f2;

    gp_Vec dns2_s;
    dns2_s.SetLinearForm(c, dns1u2, d, dns1v2);

    gp_Vec d2ns2u2_l, d2ns2uv2_l, d2ns2v2_l, d2ns2_s;
    d2ns2u2_l.SetLinearForm(1, d3u2.Crossed(d1v2), 2, d2u2.Crossed(d2uv2), 1, d1u2.Crossed(d3uuv2));
    d2ns2uv2_l = d3uuv2.Crossed(d1v2) + d2u2.Crossed(d2v2) + d1u2.Crossed(d3uvv2);
    d2ns2v2_l.SetLinearForm(1, d1u2.Crossed(d3v2), 2, d2uv2.Crossed(d2v2), 1, d3uvv2.Crossed(d1v2));
    d2ns2_s.SetLinearForm(c * c, d2ns2u2_l, 2 * c * d, d2ns2uv2_l, d * d, d2ns2v2_l);

    gp_Vec Nuuu2 = d4u2.Crossed(d1v2) + 3.0 * d3u2.Crossed(d2uv2)
                 + 3.0 * d2u2.Crossed(d3uuv2) + d1u2.Crossed(d4uuuv2);
    gp_Vec Nuuv2 = d4uuuv2.Crossed(d1v2) + d3u2.Crossed(d2v2) + d3uuv2.Crossed(d2uv2)
                 + 2.0 * d2u2.Crossed(d3uvv2) + d1u2.Crossed(d4uuvv2);
    gp_Vec Nuvv2 = d4uuvv2.Crossed(d1v2) + 2.0 * d3uuv2.Crossed(d2v2) + d2u2.Crossed(d3v2)
                 + d2uv2.Crossed(d3uvv2) + d1u2.Crossed(d4uvvv2);
    gp_Vec Nvvv2 = d4uvvv2.Crossed(d1v2) + 3.0 * d3uvv2.Crossed(d2v2)
                 + 3.0 * d2uv2.Crossed(d3v2) + d1u2.Crossed(d4v2);
    gp_Vec d3ns2_s;
    d3ns2_s.SetLinearForm(c * c * c, Nuuu2, 3 * c * c * d, Nuuv2, 3 * c * d * d, Nuvv2);
    d3ns2_s += d * d * d * Nvvv2;

    gp_Vec v0_2, v0s_2, v0ss_2, v0sss_2;
    v0_2.SetLinearForm(ndotns2_loc, np, -1.0, ns2);
    v0s_2.SetLinearForm(np.Dot(dns2_s), np, -1.0, dns2_s);
    v0ss_2.SetLinearForm(np.Dot(d2ns2_s), np, -1.0, d2ns2_s);
    v0sss_2.SetLinearForm(np.Dot(d3ns2_s), np, -1.0, d3ns2_s);

    Standard_Real DPrimS2 = ncrossns2_loc.Dot(np.Crossed(dns2_s));
    Standard_Real DSecnS2 = np.Crossed(dns2_s).SquareMagnitude()
                   + ncrossns2_loc.Dot(np.Crossed(d2ns2_s));
    Standard_Real DTertS2 = 3.0 * np.Crossed(dns2_s).Dot(np.Crossed(d2ns2_s))
                   + ncrossns2_loc.Dot(np.Crossed(d3ns2_s));
    Standard_Real f2_s   = -DPrimS2 * cube2;
    Standard_Real f2_ss  = (3.0 * DPrimS2 * DPrimS2 * carre2 - DSecnS2) * cube2;
    Standard_Real f2_sss = -(15.0 * DPrimS2 * DPrimS2 * DPrimS2 * carre2 * carre2
                    - 9.0 * DPrimS2 * DSecnS2 * carre2 + DTertS2) * cube2;

    gp_Vec d3n_ds3_2;
    d3n_ds3_2.SetLinearForm(f2_sss, v0_2, 3.0 * f2_ss, v0s_2, 3.0 * f2_s, v0ss_2);
    d3n_ds3_2 += f2 * v0sss_2;

    Standard_Real DPrimT2 = ncrossns2_loc.Dot(dnp.Crossed(ns2));
    Standard_Real DSecnT2 = dnp.Crossed(ns2).SquareMagnitude()
                   + ncrossns2_loc.Dot(d2np.Crossed(ns2));
    Standard_Real fp2  = -DPrimT2 * cube2;
    Standard_Real fpp2 = (3.0 * DPrimT2 * DPrimT2 * carre2 - DSecnT2) * cube2;

    Standard_Real p1_2 = dnp.Dot(ns2), p2_2 = d2np.Dot(ns2);
    gp_Vec v1_2, v1s_2, v1ss_2;
    v1_2.SetLinearForm(p1_2, np, ndotns2_loc, dnp);
    v1s_2.SetLinearForm(dnp.Dot(dns2_s), np, np.Dot(dns2_s), dnp);
    v1ss_2.SetLinearForm(dnp.Dot(d2ns2_s), np, np.Dot(d2ns2_s), dnp);

    gp_Vec v2_2, v2s_2;
    v2_2.SetLinearForm(p2_2, np, 2 * p1_2, dnp, ndotns2_loc, d2np);
    v2s_2.SetLinearForm(d2np.Dot(dns2_s), np, 2 * dnp.Dot(dns2_s), dnp);
    v2s_2 += np.Dot(dns2_s) * d2np;

    Standard_Real dDPrimT2_ds = np.Crossed(dns2_s).Dot(dnp.Crossed(ns2))
                       + ncrossns2_loc.Dot(dnp.Crossed(dns2_s));
    Standard_Real fp2_s = -dDPrimT2_ds * cube2 + 3.0 * DPrimT2 * DPrimS2 * carre2 * cube2;

    Standard_Real d2DPrimT2_ds2 = np.Crossed(d2ns2_s).Dot(dnp.Crossed(ns2))
                         + 2.0 * np.Crossed(dns2_s).Dot(dnp.Crossed(dns2_s))
                         + ncrossns2_loc.Dot(dnp.Crossed(d2ns2_s));
    Standard_Real fp2_ss = -d2DPrimT2_ds2 * cube2 - 6.0 * dDPrimT2_ds * carre2 * f2_s
                  - DPrimT2 * (6.0 * f2 * f2_s * f2_s + 3.0 * carre2 * f2_ss);

    Standard_Real dDSecnT2_ds = 2.0 * dnp.Crossed(ns2).Dot(dnp.Crossed(dns2_s))
                       + np.Crossed(dns2_s).Dot(d2np.Crossed(ns2))
                       + ncrossns2_loc.Dot(d2np.Crossed(dns2_s));
    Standard_Real fpp2_s = (6.0 * DPrimT2 * dDPrimT2_ds * carre2
                   + 6.0 * DPrimT2 * DPrimT2 * f2 * f2_s - dDSecnT2_ds) * cube2
                  + (3.0 * DPrimT2 * DPrimT2 * carre2 - DSecnT2) * 3.0 * carre2 * f2_s;

    gp_Vec d2nt_ds2_2;
    d2nt_ds2_2.SetLinearForm(fp2_ss, v0_2, 2.0 * fp2_s, v0s_2, fp2, v0ss_2);
    tempbis.SetLinearForm(f2_ss, v1_2, 2.0 * f2_s, v1s_2, f2, v1ss_2);
    d2nt_ds2_2 += tempbis;

    gp_Vec dnttt_ds_2;
    dnttt_ds_2.SetLinearForm(fpp2_s, v0_2, fpp2, v0s_2, 2.0 * fp2_s, v1_2);
    tempbis.SetLinearForm(2.0 * fp2, v1s_2, f2_s, v2_2, f2, v2s_2);
    dnttt_ds_2 += tempbis;

    // --- Assemble RHS for X''' ---
    // For EvolRad: E(2-4) = ray1·n1 + S1 - ray2·n2 - S2
    // D3 terms include Leibniz rule: d³(ray·n)/ds³ = ray·d³n/ds³ (ray constant wrt s)
    // But for D3EDXDT2·X' and D3EDX2DT(X',X'), ray varies with t:
    //   d/ds(d²(ray·n)/dt²) = d²ray/dt²·d(n)/ds + 2·dray/dt·d(dn/dt)/ds + ray·d(d²n/dt²)/ds
    //   d²/ds²(d(ray·n)/dt) = dray/dt·d²n/ds² + ray·d²(dn/dt)/ds²
    //   d³(ray·n)/ds³ = ray·d³n/ds³
    // Plus spatial directional derivative of n itself for the n_loc terms in Leibniz
    gp_Vec dn_ds_1, dn_ds_2;
    dn_ds_1.SetLinearForm(f1_s, v0_1, f1, v0s_1);
    dn_ds_2.SetLinearForm(f2_s, v0_2, f2, v0s_2);
    gp_Vec d2n_ds2_1, d2n_ds2_2;
    d2n_ds2_1.SetLinearForm(f1_ss, v0_1, 2.0 * f1_s, v0s_1, f1, v0ss_1);
    d2n_ds2_2.SetLinearForm(f2_ss, v0_2, 2.0 * f2_s, v0s_2, f2, v0ss_2);

    // dn_t/ds for mixed ray·(dn/dt) terms
    gp_Vec dnt_ds_1, dnt_ds_2;
    dnt_ds_1.SetLinearForm(fp1_s, v0_1, fp1, v0s_1, f1_s, v1_1);
    dnt_ds_1 += f1 * v1s_1;
    dnt_ds_2.SetLinearForm(fp2_s, v0_2, fp2, v0s_2, f2_s, v1_2);
    dnt_ds_2 += f2 * v1s_2;

    gp_Vec d3S1_ds3, d3S2_ds3, d2S1_ds2, d2S2_ds2;
    d3S1_ds3.SetLinearForm(a * a * a, d3u1, 3 * a * a * b, d3uuv1, 3 * a * b * b, d3uvv1);
    d3S1_ds3 += b * b * b * d3v1;
    d3S2_ds3.SetLinearForm(c * c * c, d3u2, 3 * c * c * d, d3uuv2, 3 * c * d * d, d3uvv2);
    d3S2_ds3 += d * d * d * d3v2;
    d2S1_ds2.SetLinearForm(a * a, d2u1, 2 * a * b, d2uv1, b * b, d2v1);
    d2S2_ds2.SetLinearForm(c * c, d2u2, 2 * c * d, d2uv2, d * d, d2v2);

    math_Vector rhs(1, 4);
    // E(1): same as ConstRad
    rhs(1) = D3EDT3(1)
           + 3.0 * d2np.Dot(tg1 + tg2) / 2.0
           + 3.0 * dnp.Dot(d2S1_ds2 + d2S2_ds2) / 2.0
           + np.Dot(d3S1_ds3 + d3S2_ds3) / 2.0;

    // E(2-4): d³(ray1·n1 + S1 - ray2·n2 - S2) with Leibniz rule
    // D3EDX3(X',X',X'): ray constant wrt s, so ray1·d3n_ds3 + d3S
    gp_Vec E24_XXX;
    E24_XXX.SetLinearForm(ray1, d3n_ds3_1, 1.0, d3S1_ds3, -ray2, d3n_ds3_2);
    E24_XXX -= d3S2_ds3;

    // D3EDX2DT(X',X'): d²/ds²(ray·dn_t + dray·n) = ray·d2nt_ds2 + dray·d2n_ds2
    // (dray acts like constant wrt s since it depends on t only)
    gp_Vec E24_XXt;
    E24_XXt.SetLinearForm(ray1, d2nt_ds2_1, sg1 * dray, d2n_ds2_1,
                          -ray2, d2nt_ds2_2);
    E24_XXt -= sg2 * dray * d2n_ds2_2;

    // D3EDXDT2·X': d/ds(ray·d2n_tt + 2·dray·dn_t + d2ray·n)
    //            = ray·dnttt_ds + 2·dray·dnt_ds + d2ray·dn_ds
    gp_Vec E24_Xtt;
    E24_Xtt.SetLinearForm(ray1, dnttt_ds_1, 2 * sg1 * dray, dnt_ds_1, sg1 * d2ray, dn_ds_1);
    temp.SetLinearForm(ray2, dnttt_ds_2, 2 * sg2 * dray, dnt_ds_2, sg2 * d2ray, dn_ds_2);
    E24_Xtt -= temp;

    gp_Vec E24_vec;
    E24_vec.SetLinearForm(3.0, E24_Xtt, 3.0, E24_XXt, 1.0, E24_XXX);

    rhs(2) = D3EDT3(2) + E24_vec.X();
    rhs(3) = D3EDT3(3) + E24_vec.Y();
    rhs(4) = D3EDT3(4) + E24_vec.Z();

    math_Vector D2XX_XpXpp(1, 4), D2Xt_Xpp(1, 4);
    for (Standard_Integer i = 1; i <= 4; i++)
    {
      D2XX_XpXpp(i) = 0;
      D2Xt_Xpp(i)   = 0;
      for (Standard_Integer k = 1; k <= 4; k++)
      {
        D2XX_XpXpp(i) += D2DXdSdt(i, k) * secmember(k);
        D2Xt_Xpp(i)   += D2EDXDT(i, k) * secmember(k);
      }
      rhs(i) += 3.0 * D2XX_XpXpp(i) + 3.0 * D2Xt_Xpp(i);
    }

    // Solve for X'''
    trdmember = -rhs;
    math_Gauss ResolD3(DEDX, 1.e-9);
    if (ResolD3.IsDone())
    {
      ResolD3.Solve(trdmember);
    }
    else
    {
      math_SVD SingD3(DEDX);
      SingD3.Solve(-rhs, trdmember, 1.e-6);
    }

    // --- d2tg1, d2tg2 ---
    temp.SetLinearForm(secmember(1) * a, d2u1,
                       (secmember(1) * b + secmember(2) * a), d2uv1,
                       secmember(2) * b, d2v1);
    d2tg1.SetLinearForm(trdmember(1), d1u1, trdmember(2), d1v1, 3.0, temp);
    d2tg1 += d3S1_ds3;

    temp.SetLinearForm(secmember(3) * c, d2u2,
                       (secmember(3) * d + secmember(4) * c), d2uv2,
                       secmember(4) * d, d2v2);
    d2tg2.SetLinearForm(trdmember(3), d1u2, trdmember(4), d1v2, 3.0, temp);
    d2tg2 += d3S2_ds3;

    // --- d3norm1w, d3norm2w ---
    d3norm1w.SetLinearForm(trdmember(1), dndu1, trdmember(2), dndv1);
    temp.SetLinearForm(secmember(1) * a, d2ndu1,
                       (secmember(1) * b + secmember(2) * a), d2nduv1,
                       secmember(2) * b, d2ndv1);
    d3norm1w += 3.0 * temp;
    tempbis.SetLinearForm(secmember(1), d2ndtu1, secmember(2), d2ndtv1);
    d3norm1w += 3.0 * tempbis;
    d3norm1w += d3n_ds3_1;
    d3norm1w += 3.0 * d2nt_ds2_1;
    d3norm1w += 3.0 * dnttt_ds_1;
    d3norm1w += d3n1w;

    d3norm2w.SetLinearForm(trdmember(3), dndu2, trdmember(4), dndv2);
    temp.SetLinearForm(secmember(3) * c, d2ndu2,
                       (secmember(3) * d + secmember(4) * c), d2nduv2,
                       secmember(4) * d, d2ndv2);
    d3norm2w += 3.0 * temp;
    tempbis.SetLinearForm(secmember(3), d2ndtu2, secmember(4), d2ndtv2);
    d3norm2w += 3.0 * tempbis;
    d3norm2w += d3n_ds3_2;
    d3norm2w += 3.0 * d2nt_ds2_2;
    d3norm2w += 3.0 * dnttt_ds_2;
    d3norm2w += d3n2w;
  }

  // Tops 2d
  Poles2d(Poles2d.Lower()).SetCoord(X(1), X(2));
  Poles2d(Poles2d.Upper()).SetCoord(X(3), X(4));
  if (!istgt)
  {
    DPoles2d(Poles2d.Lower()).SetCoord(sol(1), sol(2));
    DPoles2d(Poles2d.Upper()).SetCoord(sol(3), sol(4));
    D2Poles2d(Poles2d.Lower()).SetCoord(secmember(1), secmember(2));
    D2Poles2d(Poles2d.Upper()).SetCoord(secmember(3), secmember(4));
    D3Poles2d(Poles2d.Lower()).SetCoord(trdmember(1), trdmember(2));
    D3Poles2d(Poles2d.Upper()).SetCoord(trdmember(3), trdmember(4));
  }

  // linear case
  if (mySShape == BlendFunc_Linear)
  {
    Poles(low)   = pts1;
    Poles(upp)   = pts2;
    Weights(low) = 1.0;
    Weights(upp) = 1.0;
    if (!istgt)
    {
      DPoles(low)    = tg1;
      DPoles(upp)    = tg2;
      D2Poles(low)   = dtg1;
      D2Poles(upp)   = dtg2;
      D3Poles(low)   = d2tg1;
      D3Poles(upp)   = d2tg2;
      DWeights(low)  = 0.0;
      DWeights(upp)  = 0.0;
      D2Weights(low) = 0.0;
      D2Weights(upp) = 0.0;
      D3Weights(low) = 0.0;
      D3Weights(upp) = 0.0;
    }
    return (!istgt);
  }

  // Case of circle
  norm1 = nplan.Crossed(ns1).Magnitude();
  norm2 = nplan.Crossed(ns2).Magnitude();
  if (norm1 < Eps) { norm1 = 1; }
  if (norm2 < Eps) { norm2 = 1; }

  ns1.SetLinearForm(nplan.Dot(ns1) / norm1, nplan, -1. / norm1, ns1);
  ns2.SetLinearForm(nplan.Dot(ns2) / norm2, nplan, -1. / norm2, ns2);

  Center.SetXYZ(pts1.XYZ() + sg1 * ray * ns1.XYZ());
  if (!istgt)
  {
    tgc.SetLinearForm(sg1 * ray, dnorm1w, sg1 * dray, ns1, tg1);
    dtgc.SetLinearForm(sg1 * ray, d2norm1w, 2 * sg1 * dray, dnorm1w, sg1 * d2ray, ns1);
    dtgc += dtg1;
    d2tgc.SetLinearForm(sg1 * ray, d3norm1w, 3 * sg1 * dray, d2norm1w,
                         3 * sg1 * d2ray, dnorm1w);
    d2tgc += sg1 * d3ray * ns1 + d2tg1;
  }

  if (sg1 > 0.)
  {
    ns1.Reverse();
    if (!istgt) { dnorm1w.Reverse(); d2norm1w.Reverse(); d3norm1w.Reverse(); }
  }
  if (sg2 > 0.)
  {
    ns2.Reverse();
    if (!istgt) { dnorm2w.Reverse(); d2norm2w.Reverse(); d3norm2w.Reverse(); }
  }
  if (choix % 2 != 0)
  {
    np.Reverse(); dnp.Reverse(); d2np.Reverse(); d3np.Reverse();
  }

  if (ray < 0.)
  {
    rayprim = -rayprim;
    raysecn = -raysecn;
    raytert = -raytert;
  }

  if (!istgt)
  {
    return GeomFill::GetCircle(myTConv,
                               ns1, ns2,
                               dnorm1w, dnorm2w,
                               d2norm1w, d2norm2w,
                               d3norm1w, d3norm2w,
                               np, dnp, d2np, d3np,
                               pts1, pts2,
                               tg1, tg2,
                               dtg1, dtg2,
                               d2tg1, d2tg2,
                               Abs(ray), rayprim, raysecn, raytert,
                               Center, tgc, dtgc, d2tgc,
                               Poles, DPoles, D2Poles, D3Poles,
                               Weights, DWeights, D2Weights, D3Weights);
  }
  else
  {
    GeomFill::GetCircle(myTConv, ns1, ns2, nplan, pts1, pts2,
                        Abs(ray), Center, Poles, Weights);
    return Standard_False;
  }
}

//=================================================================================================

void BlendFunc_EvolRad::Resolution(const Standard_Integer IC2d,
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
