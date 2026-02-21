// Created on: 1997-08-06
// Created by: Philippe MANGIN
// Copyright (c) 1997-1999 Matra Datavision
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

#include <Convert_CompPolynomialToPoles.hxx>
#include <GeomFill_QuasiAngularConvertor.hxx>
#include <gp_Mat.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <PLib.hxx>
#include <StdFail_NotDone.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>

#define NullAngle 1.e-6

// QuasiAngular is rational definition of std::cos(theta(t) and sin(theta)
// on [-alpha, +alpha] with
//                     2      2
//                    U   -  V
//  cos (theta(t)) = ----------
//                     2      2
//                    U   +  V

//                      2 * U*V
//   sin (theta(t)) = ----------
//                      2      2
//                     U   +  V
//                     3
//       V(t) = t + c t
//                     2
//       U(t) = 1 + b t
//            1
//       c = ---  + b
//            3
//            -1                     gamma
//       b =---------  +   -----------------------
//                 2
//            gamma         3*(tang gamma - gamma)
//     with gamma = alpha / 2

GeomFill_QuasiAngularConvertor::GeomFill_QuasiAngularConvertor()
    : myinit(false),
      B(1, 7, 1, 7),
      Px(1, 7),
      Py(1, 7),
      W(1, 7),
      Vx(1, 7),
      Vy(1, 7),
      Vw(1, 7)
{
}

bool GeomFill_QuasiAngularConvertor::Initialized() const
{
  return myinit;
}

void GeomFill_QuasiAngularConvertor::Init()
{
  if (myinit)
    return;

  // B is the monomial-to-BSpline conversion matrix on [-1,1], degree 6.
  // It is a mathematical constant computed once.
  static const math_Matrix THE_BASIS = []() {
    constexpr int              anOrdre = 7;
    NCollection_Array1<double> aCoeffs(1, anOrdre * anOrdre);
    NCollection_Array1<double> anInter(1, 2), aTrueInter(1, 2);
    anInter.SetValue(1, -1);
    anInter.SetValue(2, 1);
    aTrueInter.SetValue(1, -1);
    aTrueInter.SetValue(2, 1);
    aCoeffs.Init(0);
    for (int ii = 1; ii <= anOrdre; ii++)
      aCoeffs.SetValue(ii + (ii - 1) * anOrdre, 1);

    Convert_CompPolynomialToPoles     aConverter(anOrdre,
                                             anOrdre - 1,
                                             anOrdre - 1,
                                             aCoeffs,
                                             anInter,
                                             aTrueInter);
    const NCollection_Array2<double>& aPoles = aConverter.Poles();
    math_Matrix                       aResult(1, anOrdre, 1, anOrdre);
    for (int jj = 1; jj <= anOrdre; jj++)
      for (int ii = 1; ii <= anOrdre; ii++)
      {
        double aTerm = aPoles.Value(ii, jj);
        if (std::abs(aTerm - 1) < 1.e-9)
          aTerm = 1;
        if (std::abs(aTerm + 1) < 1.e-9)
          aTerm = -1;
        aResult(ii, jj) = aTerm;
      }
    return aResult;
  }();

  B = THE_BASIS;

  Vx.Init(0);
  Vx(1) = 1;
  Vy.Init(0);
  Vy(2) = 2;
  Vw.Init(0);
  Vw(1)  = 1;
  myinit = true;
}

void GeomFill_QuasiAngularConvertor::Section(const gp_Pnt&               FirstPnt,
                                             const gp_Pnt&               Center,
                                             const gp_Vec&               Dir,
                                             const double                Angle,
                                             NCollection_Array1<gp_Pnt>& Poles,
                                             NCollection_Array1<double>& Weights)
{
  double b, b2, c, c2, tan_b;
  int    ii;
  double beta, beta2, beta3, beta4, beta5, beta6, wi;
  gp_XYZ aux;
  gp_Mat Rot;
  // Calcul de la transformation
  gp_Vec V1(Center, FirstPnt), V2;
  Rot.SetRotation(Dir.XYZ(), Angle / 2);
  aux = V1.XYZ();
  aux *= Rot;
  V1.SetXYZ(aux);
  V2 = Dir ^ V1;

  gp_Mat M(V1.X(), V2.X(), 0, V1.Y(), V2.Y(), 0, V1.Z(), V2.Z(), 0);

  // Calcul des coeffs  -----------
  beta  = Angle / 4;
  beta2 = beta * beta;
  beta3 = beta * beta2;
  beta4 = beta2 * beta2;
  beta5 = beta3 * beta2;
  beta6 = beta3 * beta3;

  if ((M_PI / 2 - beta) > NullAngle)
  {
    if (std::abs(beta) < NullAngle)
    {
      double cf = 2.0 / (3 * 5 * 7);
      b         = -(0.2 + cf * beta2) / (1 + 0.2 * beta2);
      //     b = beta5 / cf;
    }
    else
    {
      tan_b = std::tan(beta);
      b     = -1.0e0 / beta2;
      b += beta / (3 * (tan_b - beta));
    }
  }
  else
    b = ((double)-1) / beta2;
  c  = ((double)1) / 3 + b;
  b2 = b * b;
  c2 = c * c;

  // X = U*U - V*V
  Vx(3) = beta2 * (2 * b - 1);
  Vx(5) = beta4 * (b2 - 2 * c);
  Vx(7) = -beta6 * c2;

  // Y = 2*U*V
  Vy(2) = 2 * beta;
  Vy(4) = beta3 * 2 * (c + b);
  Vy(6) = 2 * beta5 * b * c;

  // W = U*U + V*V
  Vw(3) = beta2 * (1 + 2 * b);
  Vw(5) = beta4 * (2 * c + b2);
  Vw(7) = beta6 * c2;

  // Calculs des poles
  Px.Multiply(B, Vx);
  Py.Multiply(B, Vy);
  W.Multiply(B, Vw);

  // Transfo
  gp_XYZ pnt;
  for (ii = 1; ii <= 7; ii++)
  {
    wi = W(ii);
    pnt.SetCoord(Px(ii) / wi, Py(ii) / wi, 0);
    pnt *= M;
    pnt += Center.XYZ();
    Poles(ii).ChangeCoord() = pnt;
    Weights(ii)             = wi;
  }
}

void GeomFill_QuasiAngularConvertor::Section(const gp_Pnt&               FirstPnt,
                                             const gp_Vec&               DFirstPnt,
                                             const gp_Pnt&               Center,
                                             const gp_Vec&               DCenter,
                                             const gp_Vec&               Dir,
                                             const gp_Vec&               DDir,
                                             const double                Angle,
                                             const double                DAngle,
                                             NCollection_Array1<gp_Pnt>& Poles,
                                             NCollection_Array1<gp_Vec>& DPoles,
                                             NCollection_Array1<double>& Weights,
                                             NCollection_Array1<double>& DWeights)
{
  int         Ordre = 7;
  math_Vector DVx(1, Ordre), DVy(1, Ordre), DVw(1, Ordre), DPx(1, Ordre), DPy(1, Ordre),
    DW(1, Ordre);
  double b, b2, c, c2, tan_b;
  double bpr, dtan_b;
  int    ii;
  double beta, beta2, beta3, beta4, beta5, beta6, betaprim;
  gp_Vec V1(Center, FirstPnt), V1Prim, V2;

  // Calcul des  transformations
  gp_XYZ aux;
  double Sina, Cosa;
  gp_Mat Rot, RotPrim, D, DPrim;
  // La rotation s'ecrit I +  sin(Ang) * D + (1. - cos(Ang)) * D*D
  // ou D est l'application x -> Dir ^ x
  Rot.SetRotation(Dir.XYZ(), Angle / 2);
  // La derive s'ecrit donc :
  // AngPrim * (sin(Ang)*D*D + cos(Ang)*D)
  // + sin(Ang)*DPrim  + (1. - cos(Ang)) *(DPrim*D + D*DPrim)
  Sina = std::sin(Angle / 2);
  Cosa = std::cos(Angle / 2);
  D.SetCross(Dir.XYZ());
  DPrim.SetCross(DDir.XYZ());

  RotPrim = (D.Powered(2)).Multiplied(Sina);
  RotPrim += D.Multiplied(Cosa);
  RotPrim *= DAngle / 2;
  RotPrim += DPrim.Multiplied(Sina);
  RotPrim += ((DPrim.Multiplied(D)).Added(D.Multiplied(DPrim))).Multiplied(1 - Cosa);

  aux = (DFirstPnt - DCenter).XYZ().Multiplied(Rot);
  aux += V1.XYZ().Multiplied(RotPrim);
  V1Prim.SetXYZ(aux);
  aux = V1.XYZ();
  aux.Multiply(Rot);
  V1.SetXYZ(aux);
  V2 = Dir ^ V1;
  gp_Mat M(V1.X(), V2.X(), 0, V1.Y(), V2.Y(), 0, V1.Z(), V2.Z(), 0);
  V2 = (DDir.Crossed(V1)).Added(Dir.Crossed(V1Prim));
  gp_Mat MPrim(V1Prim.X(), V2.X(), 0, V1Prim.Y(), V2.Y(), 0, V1Prim.Z(), V2.Z(), 0);

  // Calcul des constante  -----------
  beta     = Angle / 4;
  betaprim = DAngle / 4;
  beta2    = beta * beta;
  beta3    = beta * beta2;
  beta4    = beta2 * beta2;
  beta5    = beta3 * beta2;
  beta6    = beta3 * beta3;

  if (std::abs(beta) < NullAngle)
  {
    // On calcul b par D.L
    double cf = 2.0 / (3 * 5 * 7);
    double Num, Denom;
    Num   = 0.2 + cf * beta2;
    Denom = 1 + 0.2 * beta2;
    b     = -Num / Denom;
    bpr   = -2 * beta * betaprim * (cf * Denom - 0.2 * Num) / (Denom * Denom);
  }
  else
  {
    b   = ((double)-1) / beta2;
    bpr = (2 * betaprim) / beta3;
    if ((M_PI / 2 - beta) > NullAngle)
    {
      tan_b  = std::tan(beta);
      dtan_b = betaprim * (1 + tan_b * tan_b);
      b2     = tan_b - beta;
      b += beta / (3 * b2);
      bpr += (betaprim * tan_b - beta * dtan_b) / (3 * b2 * b2);
    }
  }

  c  = ((double)1) / 3 + b;
  b2 = b * b;
  c2 = c * c;

  // X = U*U - V*V
  Vx(3) = beta2 * (2 * b - 1);
  Vx(5) = beta4 * (b2 - 2 * c);
  Vx(7) = -beta6 * c2;
  DVx.Init(0);
  DVx(3) = 2 * (beta * betaprim * (2 * b - 1) + bpr * beta2);
  DVx(5) = 4 * beta3 * betaprim * (b2 - 2 * c) + 2 * beta4 * bpr * (b - 1);
  DVx(7) = -6 * beta5 * betaprim * c2 - 2 * beta6 * bpr * c;

  // Y = 2*U*V
  Vy(2) = 2 * beta;
  Vy(4) = beta3 * 2 * (c + b);
  Vy(6) = 2 * beta5 * b * c;
  DVy.Init(0);
  DVy(2) = 2 * betaprim;
  DVy(4) = 6 * beta2 * betaprim * (b + c) + 4 * beta3 * bpr;
  DVy(6) = 10 * beta4 * betaprim * b * c + 2 * beta5 * bpr * (b + c);

  // W = U*U + V*V
  Vw(3) = beta2 * (1 + 2 * b);
  Vw(5) = beta4 * (2 * c + b2);
  Vw(7) = beta6 * c2;
  DVw.Init(0);
  //  DVw(3) = 2*(beta*betaprim*(1 + 2*b) + beta2*bpr);
  DVw(3) = 2 * beta * (betaprim * (1 + 2 * b) + beta * bpr);
  //  DVw(5) = 4*beta3*betaprim*(2*c + b2) + 2*beta4*bpr*(b+1);
  DVw(5) = 2 * beta3 * (2 * betaprim * (2 * c + b2) + beta * bpr * (b + 1));
  //  DVw(7) = 6*beta5*betaprim*c2 + 2*beta6*bpr*c;
  DVw(7) = 2 * beta5 * c * (3 * betaprim * c + beta * bpr);

  // Calcul des poles
  Px.Multiply(B, Vx);
  Py.Multiply(B, Vy);
  W.Multiply(B, Vw);
  DPx.Multiply(B, DVx);
  DPy.Multiply(B, DVy);
  DW.Multiply(B, DVw);

  gp_XYZ P, DP;
  double wi;

  for (ii = 1; ii <= Ordre; ii++)
  {
    wi = W(ii);
    P.SetCoord(Px(ii) / wi, Py(ii) / wi, 0);
    DP.SetCoord(DPx(ii) / wi, DPy(ii) / wi, 0);
    DP -= (DW(ii) / wi) * P;

    Poles(ii).ChangeCoord() = M * P + Center.XYZ();
    P *= MPrim;
    DP *= M;
    aux.SetLinearForm(1, P, 1, DP, DCenter.XYZ());
    DPoles(ii).SetXYZ(aux);
    Weights(ii)  = wi;
    DWeights(ii) = DW(ii);
  }
}

void GeomFill_QuasiAngularConvertor::Section(const gp_Pnt&               FirstPnt,
                                             const gp_Vec&               DFirstPnt,
                                             const gp_Vec&               D2FirstPnt,
                                             const gp_Pnt&               Center,
                                             const gp_Vec&               DCenter,
                                             const gp_Vec&               D2Center,
                                             const gp_Vec&               Dir,
                                             const gp_Vec&               DDir,
                                             const gp_Vec&               D2Dir,
                                             const double                Angle,
                                             const double                DAngle,
                                             const double                D2Angle,
                                             NCollection_Array1<gp_Pnt>& Poles,
                                             NCollection_Array1<gp_Vec>& DPoles,
                                             NCollection_Array1<gp_Vec>& D2Poles,
                                             NCollection_Array1<double>& Weights,
                                             NCollection_Array1<double>& DWeights,
                                             NCollection_Array1<double>& D2Weights)
{
  int         Ordre = 7;
  math_Vector DVx(1, Ordre), DVy(1, Ordre), DVw(1, Ordre), D2Vx(1, Ordre), D2Vy(1, Ordre),
    D2Vw(1, Ordre);
  math_Vector DPx(1, Ordre), DPy(1, Ordre), DW(1, Ordre), D2Px(1, Ordre), D2Py(1, Ordre),
    D2W(1, Ordre);

  int    ii;
  double daux, b, b2, c, c2, bpr, bsc;
  gp_Vec V1(Center, FirstPnt), V1Prim, V1Secn, V2;

  // Calcul des  transformations
  gp_XYZ auxyz;
  double Sina, Cosa;
  gp_Mat Rot, RotPrim, RotSecn, D, DPrim, DSecn, DDP, Maux;
  // La rotation s'ecrit I +  sin(Ang) * D + (1. - cos(Ang)) * D*D
  // ou D est l'application x -> Dir ^ x
  Rot.SetRotation(Dir.XYZ(), Angle / 2);
  // La derive s'ecrit donc :
  // AngPrim * (sin(Ang)*D*D + cos(Ang)*D)
  // + sin(Ang)*DPrim  + (1. - cos(Ang)) *(DPrim*D + D*DPrim)
  Sina = std::sin(Angle / 2);
  Cosa = std::cos(Angle / 2);
  D.SetCross(Dir.XYZ());
  DPrim.SetCross(DDir.XYZ());
  DSecn.SetCross(D2Dir.XYZ());

  DDP     = (DPrim.Multiplied(D)).Added(D.Multiplied(DPrim));
  RotPrim = (D.Powered(2)).Multiplied(Sina);
  RotPrim += D.Multiplied(Cosa);
  RotPrim *= DAngle / 2;
  RotPrim += DPrim.Multiplied(Sina);
  RotPrim += DDP.Multiplied(1 - Cosa);

  RotSecn = (D.Powered(2)).Multiplied(Sina);
  RotSecn += D.Multiplied(Cosa);
  RotSecn *= D2Angle / 2;
  Maux = (D.Powered(2)).Multiplied(Cosa);
  Maux -= D.Multiplied(Sina);
  Maux *= DAngle / 2;
  Maux += DDP.Multiplied(2 * Sina);
  Maux += DPrim.Multiplied(2 * Cosa);
  Maux *= DAngle / 2;
  RotSecn += Maux;
  Maux = (DSecn.Multiplied(D)).Added(D.Multiplied(DSecn));
  Maux += (DPrim.Powered(2)).Multiplied(2);
  Maux *= 1 - Cosa;
  Maux += DSecn.Multiplied(Sina);
  RotSecn += Maux;

  V1Prim = DFirstPnt - DCenter;
  auxyz  = (D2FirstPnt - D2Center).XYZ().Multiplied(Rot);
  auxyz += 2 * (V1Prim.XYZ().Multiplied(RotPrim));
  auxyz += V1.XYZ().Multiplied(RotSecn);
  V1Secn.SetXYZ(auxyz);
  auxyz = V1Prim.XYZ().Multiplied(Rot);
  auxyz += V1.XYZ().Multiplied(RotPrim);
  V1Prim.SetXYZ(auxyz);
  auxyz = V1.XYZ();
  auxyz.Multiply(Rot);
  V1.SetXYZ(auxyz);
  V2 = Dir ^ V1;

  gp_Mat M(V1.X(), V2.X(), 0, V1.Y(), V2.Y(), 0, V1.Z(), V2.Z(), 0);
  V2 = (DDir.Crossed(V1)).Added(Dir.Crossed(V1Prim));
  gp_Mat MPrim(V1Prim.X(), V2.X(), 0, V1Prim.Y(), V2.Y(), 0, V1Prim.Z(), V2.Z(), 0);

  V2 = DDir ^ V1Prim;
  V2 *= 2;
  V2 += (D2Dir.Crossed(V1)).Added(Dir.Crossed(V1Secn));
  gp_Mat MSecn(V1Secn.X(), V2.X(), 0, V1Secn.Y(), V2.Y(), 0, V1Secn.Z(), V2.Z(), 0);

  // Calcul des coeff  -----------
  double tan_b, dtan_b, d2tan_b;
  double beta, beta2, beta3, beta4, beta5, beta6, betaprim, betasecn;
  double betaprim2, bpr2;
  beta      = Angle / 4;
  betaprim  = DAngle / 4;
  betasecn  = D2Angle / 4;
  beta2     = beta * beta;
  beta3     = beta * beta2;
  beta4     = beta2 * beta2;
  beta5     = beta3 * beta2;
  beta6     = beta3 * beta3;
  betaprim2 = betaprim * betaprim;

  if (std::abs(beta) < NullAngle)
  {
    // On calcul b par D.L
    double cf = -2.0 / 21;
    double Num, Denom, aux;
    Num   = 0.2 + cf * beta2;
    Denom = 1 + 0.2 * beta2;
    aux   = (cf * Denom - 0.2 * Num) / (Denom * Denom);
    b     = -Num / Denom;
    bpr   = -2 * beta * betaprim * aux;
    bsc   = 2 * aux * (betaprim2 + beta * betasecn - 2 * beta * betaprim2);
  }
  else
  {
    b   = ((double)-1) / beta2;
    bpr = (2 * betaprim) / beta3;
    bsc = (2 * betasecn - 6 * betaprim * (betaprim / beta)) / beta3;
    if ((M_PI / 2 - beta) > NullAngle)
    {
      tan_b   = std::tan(beta);
      dtan_b  = betaprim * (1 + tan_b * tan_b);
      d2tan_b = betasecn * (1 + tan_b * tan_b) + 2 * betaprim * tan_b * dtan_b;
      b2      = tan_b - beta;
      b += beta / (3 * b2);
      double aux = betaprim * tan_b - beta * dtan_b;
      bpr += aux / (3 * b2 * b2);
      daux = betasecn * tan_b - beta * d2tan_b;
      bsc += (daux - 2 * aux * betaprim * tan_b * tan_b / b2) / (3 * b2 * b2);
    }
  }

  c    = ((double)1) / 3 + b;
  b2   = b * b;
  c2   = c * c;
  bpr2 = bpr * bpr;

  // X = U*U - V*V
  Vx(3) = beta2 * (2 * b - 1);
  Vx(5) = beta4 * (b2 - 2 * c);
  Vx(7) = -beta6 * c2;
  DVx.Init(0);
  DVx(3) = 2 * (beta * betaprim * (2 * b - 1) + bpr * beta2);
  DVx(5) = 4 * beta3 * betaprim * (b2 - 2 * c) + 2 * beta4 * bpr * (b - 1);
  DVx(7) = -6 * beta5 * betaprim * c2 - 2 * beta6 * bpr * c;
  D2Vx.Init(0);
  D2Vx(3) =
    2 * ((betaprim2 + beta * betasecn) * (2 * b - 1) + 8 * beta * betaprim * bpr + bsc * beta2);
  D2Vx(5) = 4 * (b2 - 2 * c) * (3 * beta2 * betaprim2 + beta3 * betasecn)
            + 16 * beta3 * betaprim * bpr * (b - 1) + 2 * beta4 * (bsc * (b - 1) + bpr2);
  D2Vx(7) = -6 * c2 * (5 * beta4 * betaprim2 + beta5 * betasecn) - 24 * beta5 * betaprim * bpr * c
            - 2 * beta6 * (bsc * c + bpr2);

  // Y = 2*U*V
  Vy(2) = 2 * beta;
  Vy(4) = beta3 * 2 * (c + b);
  Vy(6) = 2 * beta5 * b * c;
  DVy.Init(0);
  DVy(2) = 2 * betaprim;
  DVy(4) = 6 * beta2 * betaprim * (b + c) + 4 * beta3 * bpr;
  DVy(6) = 10 * beta4 * betaprim * b * c + 2 * beta5 * bpr * (b + c);
  D2Vy.Init(0);
  D2Vy(2) = 2 * betasecn;
  D2Vy(4) = 6 * (b + c) * (2 * beta * betaprim2 + beta2 * betasecn)
            + 24 * beta2 * betaprim * bpr * (b + c) + 4 * beta3 * bsc;
  D2Vy(6) = 10 * b * c * (4 * beta3 * betaprim2 + beta4 * betasecn)
            + 40 * beta4 * betaprim * bpr * (b + c) + 2 * beta5 * (bsc * (b + c) + 2 * bpr2);

  // W = U*U + V*V
  Vw(3) = beta2 * (1 + 2 * b);
  Vw(5) = beta4 * (2 * c + b2);
  Vw(7) = beta6 * c2;
  DVw.Init(0);
  DVw(3) = 2 * (beta * betaprim * (1 + 2 * b) + beta2 * bpr);
  DVw(5) = 4 * beta3 * betaprim * (2 * c + b2) + 2 * beta4 * bpr * (b + 1);
  DVw(7) = 6 * beta5 * betaprim * c2 + 2 * beta6 * bpr * c;
  D2Vw.Init(0);
  D2Vw(3) =
    2 * ((betaprim2 + beta * betasecn) * (2 * b + 1) + 8 * beta * betaprim * bpr + bsc * beta2);
  D2Vw(5) = 4 * (b2 + 2 * c) * (3 * beta2 * betaprim2 + beta3 * betasecn)
            + 16 * beta3 * betaprim * bpr * (b + 11) + 2 * beta4 * (bsc * (b + 1) + bpr2);
  D2Vw(7) = 6 * c2 * (5 * beta4 * betaprim2 + beta5 * betasecn) + 24 * beta5 * betaprim * bpr * c
            + 2 * beta6 * (bsc * c + bpr2);

  // Calcul des poles
  Px = B * Vx;
  Py = B * Vy;
  W.Multiply(B, Vw);
  DPx = B * DVx;
  DPy = B * DVy;
  DW.Multiply(B, DVw);
  D2Px = B * D2Vx;
  D2Py = B * D2Vy;
  D2W.Multiply(B, D2Vw);

  gp_XYZ P, DP, D2P;
  double wi, dwi;
  for (ii = 1; ii <= Ordre; ii++)
  {
    wi  = W(ii);
    dwi = DW(ii);
    P.SetCoord(Px(ii) / wi, Py(ii) / wi, 0);
    DP.SetCoord(DPx(ii) / wi, DPy(ii) / wi, 0);

    D2P.SetCoord(D2Px(ii) / wi, D2Py(ii) / wi, 0);
    D2P -= 2 * (dwi / wi) * DP;
    D2P += (2 * std::pow(dwi / wi, 2) - D2W(ii) / wi) * P;
    DP -= (DW(ii) / wi) * P;

    Poles(ii).ChangeCoord() = M * P + Center.XYZ();
    auxyz.SetLinearForm(1, MPrim * P, 1, M * DP, DCenter.XYZ());
    DPoles(ii).SetXYZ(auxyz);
    P *= MSecn;
    DP *= MPrim;
    D2P *= M;
    auxyz.SetLinearForm(1, P, 2, DP, 1, D2P, D2Center.XYZ());
    D2Poles(ii).SetXYZ(auxyz);
    Weights(ii)   = wi;
    DWeights(ii)  = dwi;
    D2Weights(ii) = D2W(ii);
  }
}

void GeomFill_QuasiAngularConvertor::Section(const gp_Pnt&               FirstPnt,
                                             const gp_Vec&               DFirstPnt,
                                             const gp_Vec&               D2FirstPnt,
                                             const gp_Vec&               D3FirstPnt,
                                             const gp_Pnt&               Center,
                                             const gp_Vec&               DCenter,
                                             const gp_Vec&               D2Center,
                                             const gp_Vec&               D3Center,
                                             const gp_Vec&               Dir,
                                             const gp_Vec&               DDir,
                                             const gp_Vec&               D2Dir,
                                             const gp_Vec&               D3Dir,
                                             const double                Angle,
                                             const double                DAngle,
                                             const double                D2Angle,
                                             const double                D3Angle,
                                             NCollection_Array1<gp_Pnt>& Poles,
                                             NCollection_Array1<gp_Vec>& DPoles,
                                             NCollection_Array1<gp_Vec>& D2Poles,
                                             NCollection_Array1<gp_Vec>& D3Poles,
                                             NCollection_Array1<double>& Weights,
                                             NCollection_Array1<double>& DWeights,
                                             NCollection_Array1<double>& D2Weights,
                                             NCollection_Array1<double>& D3Weights)
{
  int         Ordre = 7;
  math_Vector DVx(1, Ordre), DVy(1, Ordre), DVw(1, Ordre), D2Vx(1, Ordre), D2Vy(1, Ordre),
    D2Vw(1, Ordre), D3Vx(1, Ordre), D3Vy(1, Ordre), D3Vw(1, Ordre);
  math_Vector DPx(1, Ordre), DPy(1, Ordre), DW(1, Ordre), D2Px(1, Ordre), D2Py(1, Ordre),
    D2W(1, Ordre), D3Px(1, Ordre), D3Py(1, Ordre), D3W(1, Ordre);

  int    ii;
  double daux, b, b2, c, c2, bpr, bsc, bter;
  gp_Vec V1(Center, FirstPnt), V1Prim, V1Secn, V1Ter, V2;

  // Calcul des  transformations
  gp_XYZ auxyz;
  double Sina, Cosa;
  gp_Mat Rot, RotPrim, RotSecn, RotTer, D, DPrim, DSecn, DTer, DDP, Maux;
  // La rotation s'ecrit I +  sin(Ang) * D + (1. - cos(Ang)) * D*D
  // ou D est l'application x -> Dir ^ x
  Rot.SetRotation(Dir.XYZ(), Angle / 2);
  Sina = std::sin(Angle / 2);
  Cosa = std::cos(Angle / 2);
  D.SetCross(Dir.XYZ());
  DPrim.SetCross(DDir.XYZ());
  DSecn.SetCross(D2Dir.XYZ());
  DTer.SetCross(D3Dir.XYZ());

  DDP     = (DPrim.Multiplied(D)).Added(D.Multiplied(DPrim));
  RotPrim = (D.Powered(2)).Multiplied(Sina);
  RotPrim += D.Multiplied(Cosa);
  RotPrim *= DAngle / 2;
  RotPrim += DPrim.Multiplied(Sina);
  RotPrim += DDP.Multiplied(1 - Cosa);

  // RotSecn: second derivative of rotation
  RotSecn = (D.Powered(2)).Multiplied(Sina);
  RotSecn += D.Multiplied(Cosa);
  RotSecn *= D2Angle / 2;
  Maux = (D.Powered(2)).Multiplied(Cosa);
  Maux -= D.Multiplied(Sina);
  Maux *= DAngle / 2;
  Maux += DDP.Multiplied(2 * Sina);
  Maux += DPrim.Multiplied(2 * Cosa);
  Maux *= DAngle / 2;
  RotSecn += Maux;
  Maux = (DSecn.Multiplied(D)).Added(D.Multiplied(DSecn));
  Maux += (DPrim.Powered(2)).Multiplied(2);
  Maux *= 1 - Cosa;
  Maux += DSecn.Multiplied(Sina);
  RotSecn += Maux;

  // RotTer: third derivative of rotation
  // Rot = I + sin(A)*D + (1-cos(A))*D^2 where A = Angle/2
  // By Leibniz rule applied to each product:
  // d^3/dt^3 [sin(A)*D] = sin'''*D + 3*sin''*D' + 3*sin'*D'' + sin*D'''
  // d^3/dt^3 [(1-cos(A))*D^2] = (1-cos)'''*D^2 + 3*(1-cos)''*(D^2)' + 3*(1-cos)'*(D^2)'' + (1-cos)*(D^2)'''
  {
    double a  = DAngle / 2;
    double a2 = D2Angle / 2;
    double a3 = D3Angle / 2;

    // Derivatives of sin(A) and (1-cos(A)) w.r.t. t
    double sinp   = a * Cosa;
    double sinpp  = a2 * Cosa - a * a * Sina;
    double sinppp = a3 * Cosa - 3 * a * a2 * Sina - a * a * a * Cosa;

    double omc    = 1 - Cosa;
    double omcp   = a * Sina;
    double omcpp  = a2 * Sina + a * a * Cosa;
    double omcppp = a3 * Sina + 3 * a * a2 * Cosa - a * a * a * Sina;

    // Derivatives of D^2 w.r.t. t (where D is the cross-product matrix)
    // (D^2)' = D'D + DD' = DDP (already computed)
    // (D^2)'' = D''D + 2*D'^2 + DD''
    gp_Mat D2p = (DSecn.Multiplied(D)).Added(D.Multiplied(DSecn));
    D2p += (DPrim.Powered(2)).Multiplied(2);
    // (D^2)''' = D'''D + 3*D''D' + 3*D'D'' + DD'''
    gp_Mat D2pp = (DTer.Multiplied(D)).Added(D.Multiplied(DTer));
    D2pp += ((DSecn.Multiplied(DPrim)).Added(DPrim.Multiplied(DSecn))).Multiplied(3);

    // Assemble RotTer = d^3/dt^3 [sin(A)*D] + d^3/dt^3 [(1-cos(A))*D^2]
    RotTer = D.Multiplied(sinppp);
    RotTer += DPrim.Multiplied(3 * sinpp);
    RotTer += DSecn.Multiplied(3 * sinp);
    RotTer += DTer.Multiplied(Sina);
    RotTer += (D.Powered(2)).Multiplied(omcppp);
    RotTer += DDP.Multiplied(3 * omcpp);
    RotTer += D2p.Multiplied(3 * omcp);
    RotTer += D2pp.Multiplied(omc);
  }

  // V1Tertiary: third derivative of V1*Rot
  // d^3/dt^3 [V1*Rot] = V1'''*Rot + 3*V1''*Rot' + 3*V1'*Rot'' + V1*Rot'''
  // where V1 = FirstPnt - Center (before rotation), V1' = DFirstPnt-DCenter, etc.
  V1Prim = DFirstPnt - DCenter;
  auxyz  = (D3FirstPnt - D3Center).XYZ().Multiplied(Rot);
  auxyz += 3 * (D2FirstPnt - D2Center).XYZ().Multiplied(RotPrim);
  auxyz += 3 * V1Prim.XYZ().Multiplied(RotSecn);
  auxyz += V1.XYZ().Multiplied(RotTer);
  V1Ter.SetXYZ(auxyz);

  auxyz = (D2FirstPnt - D2Center).XYZ().Multiplied(Rot);
  auxyz += 2 * (V1Prim.XYZ().Multiplied(RotPrim));
  auxyz += V1.XYZ().Multiplied(RotSecn);
  V1Secn.SetXYZ(auxyz);

  auxyz = V1Prim.XYZ().Multiplied(Rot);
  auxyz += V1.XYZ().Multiplied(RotPrim);
  V1Prim.SetXYZ(auxyz);

  auxyz = V1.XYZ();
  auxyz.Multiply(Rot);
  V1.SetXYZ(auxyz);
  V2 = Dir ^ V1;

  gp_Mat M(V1.X(), V2.X(), 0, V1.Y(), V2.Y(), 0, V1.Z(), V2.Z(), 0);
  V2 = (DDir.Crossed(V1)).Added(Dir.Crossed(V1Prim));
  gp_Mat MPrim(V1Prim.X(), V2.X(), 0, V1Prim.Y(), V2.Y(), 0, V1Prim.Z(), V2.Z(), 0);

  V2 = DDir ^ V1Prim;
  V2 *= 2;
  V2 += (D2Dir.Crossed(V1)).Added(Dir.Crossed(V1Secn));
  gp_Mat MSecn(V1Secn.X(), V2.X(), 0, V1Secn.Y(), V2.Y(), 0, V1Secn.Z(), V2.Z(), 0);

  // MTer: d^3/dt^3 [M] where M columns are (V1, Dir^V1, 0)
  // V2 column = Dir ^ V1, so
  // V2''' = D3Dir^V1 + 3*D2Dir^V1' + 3*DDir^V1'' + Dir^V1'''
  V2 = D3Dir.Crossed(V1);
  V2 += 3 * D2Dir.Crossed(V1Prim);
  V2 += 3 * DDir.Crossed(V1Secn);
  V2 += Dir.Crossed(V1Ter);
  gp_Mat MTer(V1Ter.X(), V2.X(), 0, V1Ter.Y(), V2.Y(), 0, V1Ter.Z(), V2.Z(), 0);

  // Calcul des coeff  -----------
  double tan_b, dtan_b, d2tan_b, d3tan_b;
  double beta, beta2, beta3, beta4, beta5, beta6, betaprim, betasecn, betatertiary;
  double betaprim2, betaprim3, bpr2;
  beta          = Angle / 4;
  betaprim      = DAngle / 4;
  betasecn      = D2Angle / 4;
  betatertiary  = D3Angle / 4;
  beta2         = beta * beta;
  beta3         = beta * beta2;
  beta4         = beta2 * beta2;
  beta5         = beta3 * beta2;
  beta6         = beta3 * beta3;
  betaprim2     = betaprim * betaprim;
  betaprim3     = betaprim * betaprim2;

  if (std::abs(beta) < NullAngle)
  {
    // On calcul b par D.L
    double cf = -2.0 / 21;
    double Num, Denom, aux;
    Num   = 0.2 + cf * beta2;
    Denom = 1 + 0.2 * beta2;
    aux   = (cf * Denom - 0.2 * Num) / (Denom * Denom);
    b     = -Num / Denom;
    bpr   = -2 * beta * betaprim * aux;
    bsc  = 2 * aux * (betaprim2 + beta * betasecn - 2 * beta * betaprim2);
    // For small beta, d(aux)/dt ~ 0, so bter ~ 2*aux*d^2/dt^2(betaprim^2+beta*betasecn-2*beta*betaprim^2)
    bter = 2 * aux
           * (3 * betaprim * betasecn + beta * betatertiary
              - 2 * (betaprim3 + beta * 2 * betaprim * betasecn));
  }
  else
  {
    b    = ((double)-1) / beta2;
    bpr  = (2 * betaprim) / beta3;
    bsc  = (2 * betasecn - 6 * betaprim * (betaprim / beta)) / beta3;
    bter = (2 * betatertiary - 18 * betaprim * betasecn / beta + 24 * betaprim3 / beta2) / beta3;
    if ((M_PI / 2 - beta) > NullAngle)
    {
      tan_b   = std::tan(beta);
      dtan_b  = betaprim * (1 + tan_b * tan_b);
      d2tan_b = betasecn * (1 + tan_b * tan_b) + 2 * betaprim * tan_b * dtan_b;
      // d^3/dt^3[tan(A)] = A'''*sec^2 + 6*A'*A''*tan*sec^2 + 2*A'^3*sec^2*(1+3*tan^2)
      {
        double sec2 = 1 + tan_b * tan_b;
        d3tan_b     = betatertiary * sec2 + 6 * betaprim * betasecn * tan_b * sec2
                  + 2 * betaprim3 * sec2 * (1 + 3 * tan_b * tan_b);
      }

      b2         = tan_b - beta;
      double aux = betaprim * tan_b - beta * dtan_b;
      b += beta / (3 * b2);
      bpr += aux / (3 * b2 * b2);
      daux = betasecn * tan_b - beta * d2tan_b;
      bsc += (daux - 2 * aux * betaprim * tan_b * tan_b / b2) / (3 * b2 * b2);
      // Third derivative of beta/(3*(tan_b - beta)) via iterated quotient rule
      // q = beta/g, q' = (f'-q*g')/g, q'' = (f''-2*q'*g'-q*g'')/g,
      // q''' = (f'''-3*q''*g'-3*q'*g''-q*g''')/g, then bter += q'''/3
      double g    = tan_b - beta;
      double gp   = dtan_b - betaprim;
      double gpp  = d2tan_b - betasecn;
      double gppp = d3tan_b - betatertiary;
      double q    = beta / g;
      double qp   = (betaprim - q * gp) / g;
      double qpp  = (betasecn - 2 * qp * gp - q * gpp) / g;
      double qppp = (betatertiary - 3 * qpp * gp - 3 * qp * gpp - q * gppp) / g;
      bter += qppp / 3;
    }
  }

  c    = ((double)1) / 3 + b;
  b2   = b * b;
  c2   = c * c;
  bpr2 = bpr * bpr;

  // X = U*U - V*V
  Vx(3) = beta2 * (2 * b - 1);
  Vx(5) = beta4 * (b2 - 2 * c);
  Vx(7) = -beta6 * c2;
  DVx.Init(0);
  DVx(3) = 2 * (beta * betaprim * (2 * b - 1) + bpr * beta2);
  DVx(5) = 4 * beta3 * betaprim * (b2 - 2 * c) + 2 * beta4 * bpr * (b - 1);
  DVx(7) = -6 * beta5 * betaprim * c2 - 2 * beta6 * bpr * c;
  D2Vx.Init(0);
  D2Vx(3) =
    2 * ((betaprim2 + beta * betasecn) * (2 * b - 1) + 8 * beta * betaprim * bpr + bsc * beta2);
  D2Vx(5) = 4 * (b2 - 2 * c) * (3 * beta2 * betaprim2 + beta3 * betasecn)
            + 16 * beta3 * betaprim * bpr * (b - 1) + 2 * beta4 * (bsc * (b - 1) + bpr2);
  D2Vx(7) = -6 * c2 * (5 * beta4 * betaprim2 + beta5 * betasecn) - 24 * beta5 * betaprim * bpr * c
            - 2 * beta6 * (bsc * c + bpr2);
  // D3Vx by Leibniz: D3[f*g] = f'''*g + 3*f''*g' + 3*f'*g'' + f*g'''
  D3Vx.Init(0);
  D3Vx(3) = 2 * (3 * betaprim * betasecn + beta * betatertiary) * (2 * b - 1)
            + 3 * 2 * (betaprim2 + beta * betasecn) * 2 * bpr
            + 3 * 2 * beta * betaprim * 2 * bsc + beta2 * 2 * bter;
  D3Vx(5) = 4 * (6 * beta * betaprim3 + 9 * beta2 * betaprim * betasecn + beta3 * betatertiary)
               * (b2 - 2 * c)
             + 3 * 4 * (3 * beta2 * betaprim2 + beta3 * betasecn) * 2 * bpr * (b - 1)
             + 3 * 4 * beta3 * betaprim * 2 * (bsc * (b - 1) + bpr2)
             + beta4 * 2 * (bter * (b - 1) + 3 * bpr * bsc);
  D3Vx(7) =
    -(6 * (20 * beta3 * betaprim3 + 20 * beta4 * betaprim * betasecn + beta5 * betatertiary) * c2
      + 3 * 6 * (5 * beta4 * betaprim2 + beta5 * betasecn) * 2 * c * bpr
      + 3 * 6 * beta5 * betaprim * 2 * (bsc * c + bpr2)
      + beta6 * 2 * (bter * c + 3 * bpr * bsc));

  // Y = 2*U*V
  Vy(2) = 2 * beta;
  Vy(4) = beta3 * 2 * (c + b);
  Vy(6) = 2 * beta5 * b * c;
  DVy.Init(0);
  DVy(2) = 2 * betaprim;
  DVy(4) = 6 * beta2 * betaprim * (b + c) + 4 * beta3 * bpr;
  DVy(6) = 10 * beta4 * betaprim * b * c + 2 * beta5 * bpr * (b + c);
  D2Vy.Init(0);
  D2Vy(2) = 2 * betasecn;
  D2Vy(4) = 6 * (b + c) * (2 * beta * betaprim2 + beta2 * betasecn)
            + 24 * beta2 * betaprim * bpr * (b + c) + 4 * beta3 * bsc;
  D2Vy(6) = 10 * b * c * (4 * beta3 * betaprim2 + beta4 * betasecn)
            + 40 * beta4 * betaprim * bpr * (b + c) + 2 * beta5 * (bsc * (b + c) + 2 * bpr2);
  // D3Vy by Leibniz
  D3Vy.Init(0);
  D3Vy(2) = 2 * betatertiary;
  D3Vy(4) =
    (6 * betaprim3 + 18 * beta * betaprim * betasecn + 3 * beta2 * betatertiary) * 2 * (b + c)
    + 3 * (6 * beta * betaprim2 + 3 * beta2 * betasecn) * 4 * bpr
    + 3 * 3 * beta2 * betaprim * 4 * bsc + beta3 * 4 * bter;
  D3Vy(6) =
    (60 * beta2 * betaprim3 + 60 * beta3 * betaprim * betasecn + 5 * beta4 * betatertiary) * 2
      * b * c
    + 3 * (20 * beta3 * betaprim2 + 5 * beta4 * betasecn) * 2 * bpr * (b + c)
    + 3 * 5 * beta4 * betaprim * 2 * (bsc * (b + c) + 2 * bpr2)
    + beta5 * 2 * (bter * (b + c) + 6 * bpr * bsc);

  // W = U*U + V*V
  Vw(3) = beta2 * (1 + 2 * b);
  Vw(5) = beta4 * (2 * c + b2);
  Vw(7) = beta6 * c2;
  DVw.Init(0);
  DVw(3) = 2 * beta * (betaprim * (1 + 2 * b) + beta * bpr);
  DVw(5) = 2 * beta3 * (2 * betaprim * (2 * c + b2) + beta * bpr * (b + 1));
  DVw(7) = 2 * beta5 * c * (3 * betaprim * c + beta * bpr);
  D2Vw.Init(0);
  D2Vw(3) =
    2 * ((betaprim2 + beta * betasecn) * (2 * b + 1) + 8 * beta * betaprim * bpr + bsc * beta2);
  D2Vw(5) = 4 * (b2 + 2 * c) * (3 * beta2 * betaprim2 + beta3 * betasecn)
            + 16 * beta3 * betaprim * bpr * (b + 1) + 2 * beta4 * (bsc * (b + 1) + bpr2);
  D2Vw(7) = 6 * c2 * (5 * beta4 * betaprim2 + beta5 * betasecn) + 24 * beta5 * betaprim * bpr * c
            + 2 * beta6 * (bsc * c + bpr2);
  // D3Vw by Leibniz
  D3Vw.Init(0);
  D3Vw(3) = 2 * (3 * betaprim * betasecn + beta * betatertiary) * (2 * b + 1)
            + 3 * 2 * (betaprim2 + beta * betasecn) * 2 * bpr
            + 3 * 2 * beta * betaprim * 2 * bsc + beta2 * 2 * bter;
  D3Vw(5) = 4 * (6 * beta * betaprim3 + 9 * beta2 * betaprim * betasecn + beta3 * betatertiary)
               * (b2 + 2 * c)
             + 3 * 4 * (3 * beta2 * betaprim2 + beta3 * betasecn) * 2 * bpr * (b + 1)
             + 3 * 4 * beta3 * betaprim * 2 * (bsc * (b + 1) + bpr2)
             + beta4 * 2 * (bter * (b + 1) + 3 * bpr * bsc);
  D3Vw(7) =
    6 * (20 * beta3 * betaprim3 + 20 * beta4 * betaprim * betasecn + beta5 * betatertiary) * c2
    + 3 * 6 * (5 * beta4 * betaprim2 + beta5 * betasecn) * 2 * c * bpr
    + 3 * 6 * beta5 * betaprim * 2 * (bsc * c + bpr2)
    + beta6 * 2 * (bter * c + 3 * bpr * bsc);

  // Calcul des poles
  Px = B * Vx;
  Py = B * Vy;
  W.Multiply(B, Vw);
  DPx = B * DVx;
  DPy = B * DVy;
  DW.Multiply(B, DVw);
  D2Px = B * D2Vx;
  D2Py = B * D2Vy;
  D2W.Multiply(B, D2Vw);
  D3Px = B * D3Vx;
  D3Py = B * D3Vy;
  D3W.Multiply(B, D3Vw);

  gp_XYZ P, DP, D2P, D3P;
  double wi, dwi;
  for (ii = 1; ii <= Ordre; ii++)
  {
    wi  = W(ii);
    dwi = DW(ii);
    P.SetCoord(Px(ii) / wi, Py(ii) / wi, 0);
    DP.SetCoord(DPx(ii) / wi, DPy(ii) / wi, 0);
    D2P.SetCoord(D2Px(ii) / wi, D2Py(ii) / wi, 0);
    D3P.SetCoord(D3Px(ii) / wi, D3Py(ii) / wi, 0);

    // Rational derivatives: D^k(Px/W), computed in decreasing order D3, D2, D1
    double r  = dwi / wi;
    double r2 = r * r;
    D3P -= 3 * r * D2P;
    D3P += 3 * (2 * r2 - D2W(ii) / wi) * DP;
    D3P += (-6 * r * r2 + 6 * r * D2W(ii) / wi - D3W(ii) / wi) * P;

    D2P -= 2 * r * DP;
    D2P += (2 * r2 - D2W(ii) / wi) * P;
    DP -= r * P;

    // 3D assembly: Poles = M*P + Center, so
    // DPoles = MPrim*P + M*DP + DCenter
    // D2Poles = MSecn*P + 2*MPrim*DP + M*D2P + D2Center
    // D3Poles = MTer*P + 3*MSecn*DP + 3*MPrim*D2P + M*D3P + D3Center
    Poles(ii).ChangeCoord() = M * P + Center.XYZ();
    auxyz.SetLinearForm(1, MPrim * P, 1, M * DP, DCenter.XYZ());
    DPoles(ii).SetXYZ(auxyz);
    auxyz.SetLinearForm(1, MSecn * P, 2, MPrim * DP, 1, M * D2P, D2Center.XYZ());
    D2Poles(ii).SetXYZ(auxyz);
    auxyz = MTer * P;
    auxyz += 3 * (MSecn * DP);
    auxyz += 3 * (MPrim * D2P);
    auxyz += M * D3P;
    auxyz += D3Center.XYZ();
    D3Poles(ii).SetXYZ(auxyz);

    Weights(ii)   = wi;
    DWeights(ii)  = dwi;
    D2Weights(ii) = D2W(ii);
    D3Weights(ii) = D3W(ii);
  }
}
