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

#include <Law_Function.hxx>
#include <Standard_Type.hxx>

#include <algorithm>
#include <cmath>

IMPLEMENT_STANDARD_RTTIEXT(Law_Function, Standard_Transient)

//=================================================================================================

void Law_Function::D3(const double X, double& F, double& Df, double& D2f, double& D3f)
{
  D2(X, F, Df, D2f);
  const double h = std::max(1.0e-7, std::abs(X) * 1.0e-6);
  double       Fp, Dp, D2p, Fm, Dm, D2m;
  D2(X + h, Fp, Dp, D2p);
  D2(X - h, Fm, Dm, D2m);
  D3f = (D2p - D2m) / (2.0 * h);
}