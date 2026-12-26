/**********************************************************************
data.cpp - Unit tests for Open Babel data classes

Copyright (C) 2005-2006 Geoffrey R. Hutchison
 
This file is part of the Open Babel project.
For more information, see <http://openbabel.org/>

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation version 2 of the License.
 
This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.
***********************************************************************/

// used to set import/export for Cygwin DLLs
#ifdef WIN32
#define USING_OBDLL
#endif

#include <openbabel/babelconfig.h>

#include <cmath>
#include <cstdio>
#include <iostream>

#include <openbabel/mol.h>
#include <openbabel/data.h>
#include <openbabel/elements.h>

using namespace std;
using namespace OpenBabel;

int datatest(int argc, char* argv[])
{
  int defaultchoice = 1;
  
  int choice = defaultchoice;

  if (argc > 1) {
    if(sscanf(argv[1], "%d", &choice) != 1) {
      printf("Couldn't parse that input as a number\n");
      return -1;
    }
  }

  cout << "# Unit tests for data tables \n";

  // the number of tests for "prove"
  cout << "1..6\n";

  cout << "ok 1\n"; // for loading tests

  double mass = OBElements::GetMass(2);
  if ( fabs(mass - 4.0026 ) < 2e-3 )
    cout << "ok 2\n";
  else
    cout << "not ok 2\n";

  // van der Waals radii from Table 12 of https://doi.org/10.1021/jp8111556
  const double vdw[3] = { 1.93, 2.17, 2.06 }; // In, Sn, Sb
  for (unsigned int i = 0; i < 3; ++i) {
    if ( fabs(OBElements::GetVdwRad(49 + i) - vdw[i]) < 1e-3 )
      cout << "ok " << 3 + i << "\n";
    else
      cout << "not ok " << 3 + i << "\n";
  }

  // standard atomic weight of Sn from https://www.ciaaw.org/tin.htm
  mass = OBElements::GetMass(50);
  if ( fabs(mass - 118.710 ) < 1e-3 )
    cout << "ok 6\n";
  else
    cout << "not ok 6\n";

  return(0);
}
