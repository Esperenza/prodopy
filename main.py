# Copyright (C) 2026 Ciarán Nevis Baumann
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation;
# version 2.1 of the License.

from prodopy import spinsystem
import sympy
from example_pulse_sequences import HMQC
import numpy as np

#---------------Define spinsystem------------------
spins = spinsystem(2)

spins.groups['C'] = [2,]
spins.groups['H'] = [1,]

spins.add_shifts('H',sympy.symbols('wH'))
spins.add_shifts('C',sympy.symbols('wC'))
spins.add_couplings('H','C', sympy.symbols('JCH'))

#-------------------Define useful variables---------------
delta = 1/(sympy.symbols('JCH'))

x = 'x'
y = 'y'
z = 'z'

#---------------------Use pulse program HMQC, simplify expressions and output results -----------
HMQC(spins,delta)
spins.simplify()
spins.cart()

