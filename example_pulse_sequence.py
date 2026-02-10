# Copyright (C) 2026 Ciarán Nevis Baumann
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation;
# version 2.1 of the License.
"""
This is a simple HMQC pulse sequence as an example.
To use this pulse sequence write in your code where you want to use it:

from example_pulse_sequences import HMQC

and then use it by writing:

HMQC(your_spinsystem, delta)

where you define delta as 1/sympy.symbols('JCH') for the ideal case (or however you named the coupling between C and H)
"""
import sympy

# define variable names for convenience
x = 'x'
y = 'y'
z = 'z'

H = 'H'
C = 'C'

t1 = sympy.symbols('t1')

#------------ Pulse sequence ----------------------
def HMQC(spins, delta):
    spins.start_with(H)
    spins.channel(H,sympy.pi/2,x)
    spins.precess(delta/2)
    spins.channel(C,sympy.pi/2,x)
    spins.precess(t1/2)
    spins.channel(H,sympy.pi,x)
    spins.precess(t1/2)
    spins.channel(C,sympy.pi/2,x)
    spins.precess(delta/2)
