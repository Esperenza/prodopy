# Copyright (C) 2026 Ciarán Nevis Baumann
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation;
# version 2.1 of the License.

import numpy as np
from itertools import product
import sympy

class spinsystem:
    
    def __init__(self, tot_nuc):

        self.total_nuclei = tot_nuc # number of nuclei in the spin system
        self.basis = {} # initialize basis operators Ix='z', Iy = 'y Iz = 'z', and the identity E = '1'
        self.product_operators = {} # initialize to generate the product operators of the spin system (see for loop in constructor below). Each operator can be accessed with the name: product_operators['y1'] will give the operator [y1] for example
        self.density_matrix = {} # contains the factors that multiply the product operators, which are usually terms consisting of cosines and sines. The factor of each operator can be accessed with the name: density_matrix['y1'] = cos(w1*t) for example
        self.couplings = {} # couplings between nuclei
        self.shifts = {} # shifts of each nuclei
        self.groups = {} # groups of nuclei
        self.basis['z'] = np.matrix('1 0; 0 -1').astype(complex) # for Iz use basis['z']
        self.basis['x'] = np.matrix('0 1; 1 0').astype(complex) # for Ix use basis['x']
        self.basis['y'] = np.matrix('0 -1j; 1j 0').astype(complex) # for Iy use basis['y']
        self.basis['1'] = np.matrix('1 0; 0 1').astype(complex) # for the identity matrix for 1 spin use basis['1']

        for a in product('xyz1', repeat=self.total_nuclei):
            b = ''.join(a)
            self.product_operators[b] = np.matrix('1').astype(complex)
            self.density_matrix[b] = 0 # the operator to start with can be set = 1 later
            for i in b: # for each character
                self.product_operators[b] = np.kron(self.product_operators[b],self.basis[i]) # generates the operator in the form of a matrix. The operator is the Kronecker product of the corresponding basis

    def find_key(self, operator=np.matrix): # takes the matrix representation of an operator and gives the name as a string. Returns 'y1' for example
        for key in self.product_operators:
             if (self.product_operators[key] == operator).all():
                 return key

    def cart(self): # prints the the name of the operator multiplied by it's factor stored in the dictionary density_matrix
        for a in self.density_matrix:
            if (self.density_matrix[a] != 0):
                print('['+a+']', '*', str(self.density_matrix[a]))
        print('------')

    def cart_observable(self): # prints the cartesian product_operators that are not MQ and their factors
        for a in self.density_matrix:
            e = a.count('x') + a.count('y')
            if e == 1:
                if (self.density_matrix[a] != 0):
                    print('['+a+']', '*', str(self.density_matrix[a]))
        print('------')

    def rotate(self, hamiltonian, angle): # uses the operator specified as hamiltonian to rotate all magnetizations of the spinsystem. Use 'z1' to rotate nucleus 1 around the z axis for example. Use 'zz' to couple nucleus 1 and 2 for example.
        b_densities = {} # new terms to add to density_matrix after all operators have been iterated through
        for a in self.density_matrix:
            if(self.density_matrix[a] != 0 and hamiltonian != a): # it cannot rotate itself
                commutator = 1j*(np.dot(self.product_operators[hamiltonian], self.product_operators[a])-np.dot(self.product_operators[a], self.product_operators[hamiltonian])) # finding the new operator. See "Understanding NMR spectroscopy" by James Keeler
                new_operator = self.find_key(0.5*commutator) # using the matrix found above to obtain the name of the new operator
                if new_operator != None:
                    b_densities[new_operator] = -self.density_matrix[a]*sympy.sin(angle)
                    self.density_matrix[a] = self.density_matrix[a]*sympy.cos(angle)
                else: # what if 1z is acting on x1: need to fix bug
                    new_operator = self.find_key(-0.5*commutator)
                    if new_operator !=None:
                        b_densities[new_operator] = self.density_matrix[a]*sympy.sin(angle)
                        self.density_matrix[a] = self.density_matrix[a]*sympy.cos(angle)
        for a in b_densities:
            self.density_matrix[a] += b_densities[a]

    def pulse(self, nuc, angle, axis): # applies a pulse on the specified nucleus. Nuclei are numbered 1 to n where n is the number of nuclei.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc - 1:
                hamiltonian += axis
            else:
                hamiltonian += '1'
        self.rotate(hamiltonian,angle)

    def channel(self, nucs, angle, axis): # applies a pulse to a group of nuclei. Nuclei groups are defined for each spin system: example_spinsystem.groups['group name'] = [i,...,j] where the number of each nuclei is included in the array [i,...,j]. nucs = 'group name'
        for a in self.groups[nucs]:
            self.pulse(a, angle, axis)

    def couple(self, nuc1, nuc2, angle): # evolves the coupling between nuc1 and nuc2 by the amount specified in angle
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc1 - 1:
                hamiltonian += 'z'
            elif a == nuc2 - 1:
                hamiltonian += 'z'
            else:
                hamiltonian += '1'
        self.rotate(hamiltonian,angle)

    def evolve(self, time): # time evolution of each nuclei based on its omega in self.shifts; no coupling
        for a in self.shifts:
            self.rotate(a, self.shifts[a]*time)

    def couple_all(self, time): # evolves the couplings between all nuclei specified in couplings.
        for a in self.couplings:
            self.rotate(a, sympy.pi*self.couplings[a]*time)

    def precess(self, time): # time evolution of each nuclei and evolves the couplings between all nuclei specified in couplings
        self.evolve(time)
        self.couple_all(time)
        self.simplify()

    def add_shift(self, nuc, shift): # adds a shift for the nucleus with the number specified in nuc. Nuclei are numbered 1 to n where n is the number of nuclei.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc - 1:
                hamiltonian += 'z'
            else:
                hamiltonian += '1'
        self.shifts[hamiltonian] = shift

    def add_shifts(self, nucs, shift): # for adding shifts to a group of nuclei. Nuclei groups are defined for each spin system: example_spinsystem.groups['group name'] = [i,...,j] where the number of each nuclei is included in the array [i,...,j]. nucs = 'group name'
        for nuc in self.groups[nucs]:
            self.add_shift(nuc, shift)

    def add_coupling(self, nuc1, nuc2,coupling): # adds a coupling(coupling constant) for the two nuclei with the numbers specified in nuc1 and nuc2. Nuclei are numbered 1 to n where n is the number of nuclei.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc1 - 1:
                hamiltonian += 'z'
            elif a == nuc2 - 1:
                hamiltonian += 'z'
            else:
                hamiltonian += '1'
        self.couplings[hamiltonian] = coupling

    def add_couplings(self, nucs1, nucs2, coupling): # for adding couplings(coupling constants) between two groups of nuclei. Nuclei groups are defined for each spin system: example_spinsystem.groups['group name'] = [i,...,j] where the number of each nuclei is included in the array [i,...,j]. nucs1 or nucs2 = 'group name'
        for nuc1 in self.groups[nucs1]:
            for nuc2 in self.groups[nucs2]:
                self.add_coupling(nuc1, nuc2, coupling)

    def simplify(self): # simplifies all the terms/ factors stored in self.density_matrix
        for a in self.density_matrix:
            self.density_matrix[a] = sympy.simplify(self.density_matrix[a])

    def start(self, nuc): # defines which nucleus to start with. Will not reset all other product_operators: For that use the clear() function to reset all values to zero.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc - 1:
                hamiltonian += 'z'
            else:
                hamiltonian += '1'
        self.density_matrix[hamiltonian] = 1

    def start_with(self, nucs): # defines which group of nuclei to start with. Will not reset all other product_operators: For that use the clear() function to reset all values to zero.
        for nuc in self.groups[nucs]:
            hamiltonian = ''
            for a in range(self.total_nuclei):
                if a == nuc - 1:
                    hamiltonian += 'z'
                else:
                    hamiltonian += '1'
            self.density_matrix[hamiltonian] = 1

    def clear(self): # sets all values stored in the density_matrix to zero. Use start() or start_with() in order to start over again with the spin system.
        for a in self.density_matrix:
            self.density_matrix[a] = 0

    def keep(self, operators): # define in operators which operators you would like to keep. The value stored in density_matrix for all operators not specified will be set to 0.
        for magnetization in self.density_matrix:
            to_keep = False
            for operator in operators:
                if operator == magnetization:
                    to_keep = True
            if to_keep == False:
                self.density_matrix[magnetization] = 0


