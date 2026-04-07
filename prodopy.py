# Copyright (C) 2026 Ciarán Nevis Baumann
#
# This library is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public
# License as published by the Free Software Foundation;
# version 2.1 of the License.

import numpy as np
from itertools import product
import sympy
from sympy.simplify.fu import TR8

def convert_topolar(matrix):
    matrix_polar = {}
    for term in matrix:
        new_terms = {}
        new_terms[''] = matrix[term]
        for component in term:
            new_terms_temp = {}
            for a in new_terms:
                match component:
                    case 'x':
                        new_terms_temp[a + '+'] = new_terms[a]/2
                        new_terms_temp[a + '-'] = new_terms[a]/2
                    case 'y':
                        new_terms_temp[a + '+'] = new_terms[a]*sympy.I/2
                        new_terms_temp[a + '-'] = -new_terms[a]*sympy.I/2
                    case 'z':
                         new_terms_temp[a + 'z'] = new_terms[a]
                    case _:
                        for a in new_terms:
                            new_terms_temp[a + '1'] = new_terms[a]
            new_terms.clear()
            new_terms.update(new_terms_temp)
        for new_term in new_terms:
            if matrix_polar.get(new_term) == None:
                matrix_polar[new_term] = new_terms[new_term]
            else:
                matrix_polar[new_term] += new_terms[new_term]
    return matrix_polar

def convert_tocart(matrix):
    matrix_polar = {}
    for term in matrix:
        new_terms = {}
        new_terms[''] = matrix[term]
        for component in term:
            new_terms_temp = {}
            for a in new_terms:
                match component:
                    case '+':
                        new_terms_temp[a + 'x'] = new_terms[a]
                        new_terms_temp[a + 'y'] = new_terms[a]*sympy.I
                    case '-':
                         new_terms_temp[a + 'x'] = new_terms[a]
                         new_terms_temp[a + 'y'] = -new_terms[a]*sympy.I
                    case 'z':
                         new_terms_temp[a + 'z'] = new_terms[a]
                    case _:
                        for a in new_terms:
                            new_terms_temp[a + '1'] = new_terms[a]
            new_terms.clear()
            new_terms.update(new_terms_temp)
        for new_term in new_terms:
            if matrix_polar.get(new_term) == None:
                matrix_polar[new_term] = new_terms[new_term]
            else:
                matrix_polar[new_term] += new_terms[new_term]
    return matrix_polar

class spinsystem:

    def __init__(self, tot_nuc):
        self.total_nuclei = tot_nuc # number of nuclei in the spin system
        self.basis = {} # initialize basis operators Ix='z', Iy = 'y Iz = 'z', and the identity E = '1'
        self.product_operators = {} # initialize to generate the product operators of the spin system (see for loop in constructor below). Each operator can be accessed with the name: product_operators['y1'] will give the operator [y1] for example
        self.density_matrix = {} # contains the factors that multiply the product operators, which are usually terms consisting of cosines and sines. The factor of each operator can be accessed with the name: density_matrix['y1'] = cos(w1*t) for example
        self.output_iseverystep = True
        self.couplings = {} # couplings between nuclei
        self.shifts = {} # shifts of each nucleus
        self.gammas = {} # gammas of each nulceus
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

    def cart(self,**kwargs): # prints the the name of the operator multiplied by it's factor stored in the dictionary density_matrix
        only_observable = kwargs.get('only_observable', True)
        
        nuclei = kwargs.get('nuclei',set())
        group = kwargs.get('group','')
        groups = kwargs.get('groups',set())
        measured_nuclei = set()
        measured_nuclei.update(nuclei)
        if group in self.groups:
            measured_nuclei.update(self.groups[group])
        for g in groups:
            measured_nuclei.update(self.groups[g])
        
        decouple_nuclei = kwargs.get('decouple_nuclei',set())
        decouple_group = kwargs.get('decouple_group','')
        decouple_groups = kwargs.get('decouple_groups',set())
        decouple = kwargs.get('decouple', set())
        decouple.update(decouple_nuclei)
        if decouple_group in self.groups:
            decouple.update(self.groups[decouple_group])
        for g in decouple_groups:
            decouple.update(self.groups[g])

        if not measured_nuclei: # checks if specific nuclei were specified to be measured if not then will ignore measured_nuclei set
            if only_observable == True:
                for a in self.density_matrix:
                    e = a.count('x') + a.count('y')
                    z = [i + 1 for i, c in enumerate(a) if c in ('x','y','z')]
                    if e == 1:
                        if (self.density_matrix[a] != 0): # add decoupling: only print if a.find(z)
                            if not set(z) & set(decouple):
                                print('['+a+']', '*', str(self.density_matrix[a]))
                print('------')
            else:
                for a in self.density_matrix:
                    if (self.density_matrix[a] != 0):
                        print('['+a+']', '*', str(self.density_matrix[a]))
                print('------')
        else: 
            for a in self.density_matrix:
                z = [i + 1 for i, c in enumerate(a) if c in ('x','y','z')]
                e = a.count('x') + a.count('y')
                x_index = 1 + a.find('x')
                y_index = 1 + a.find('y')
                indices = [i for i in [x_index, y_index] if i != 0]
                if e == 1: # and the index from indices is in measured_nuclei:
                    if x_index in measured_nuclei or y_index in measured_nuclei:
                        if not set(z) & set(decouple):
                            if (self.density_matrix[a] != 0):
                                print('['+a+']', '*', str(self.density_matrix[a]))
            print('------')
    
    def output_step(self, header):
        if self.output_iseverystep == True:
            print(header)
            self.cart(only_observable = False)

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
        self.simplify()

    def pulse(self, nuc, angle, axis): # applies a pulse on the specified nucleus. Nuclei are numbered 1 to n where n is the number of nuclei.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc - 1:
                hamiltonian += axis
            else:
                hamiltonian += '1'
        self.rotate(hamiltonian,angle)
        self.output_step("Rotate nucleus " + str(nuc) + " by " + str(angle) + " along " + str(axis) +":")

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
        self.output_step("Evolve scalar coupling of nucleus " +str(nuc1)+ " and " +str(nuc2)+ " by "+ angle + ":")

    def evolve(self, time): # time evolution of each nuclei based on its omega in self.shifts; no coupling
        for a in self.shifts:
            self.rotate(a, self.shifts[a]*time)
        self.output_step("Chemical shift evolution of all nuclei for a duration of "+str(time)+":")

    def gradient(self, strength):
        for a in self.gammas:
            self.rotate(a, self.gammas[a]*strength)
        self.output_step("Apply a gradient of strength " +str(strength)+":")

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

    def add_gamma(self, nuc, gamma): # adds a gamma for the nucleus with the number specified in nuc. Nuclei are numbered 1 to n where n is the number of nuclei.
        hamiltonian = ''
        for a in range(self.total_nuclei):
            if a == nuc - 1:
                hamiltonian += 'z'
            else:
                hamiltonian += '1'
        self.gammas[hamiltonian] = gamma

    def add_shifts(self, nucs, shift): # for adding shifts to a group of nuclei. Nuclei groups are defined for each spin system: example_spinsystem.groups['group name'] = [i,...,j] where the number of each nuclei is included in the array [i,...,j]. nucs = 'group name'
        for nuc in self.groups[nucs]:
            self.add_shift(nuc, shift)
    
    def add_gammas(self, nucs, gamma): # for adding shifts to a group of nuclei. Nuclei groups are defined for each spin system: example_spinsystem.groups['group name'] = [i,...,j] where the number of each nuclei is included in the array [i,...,j]. nucs = 'group name'
        for nuc in self.groups[nucs]:
            self.add_gamma(nuc, gamma)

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
        #x = sympy.Wild('x')
        for a in self.density_matrix:
            self.density_matrix[a] = sympy.trigsimp(self.density_matrix[a], method="matching", recursive=True) # best version I think
            #self.density_matrix[a] = sympy.trigsimp(self.density_matrix[a])
            #self.density_matrix[a] = sympy.fu(self.density_matrix[a])
            #self.density_matrix[a] = sympy.sympify(self.density_matrix[a])
            #self.density_matrix[a] = self.density_matrix[a].replace(sympy.sin(x)**2 + sympy.cos(x)**2, 1)
            #self.density_matrix[a] = self.density_matrix[a]
            #self.density_matrix[a] = self.density_matrix[a].replace(sympy.cos())
            #self.density_matrix[a] = sympy.trigsimp(self.density_matrix[a])
            #self.density_matrix[a] = sympy.simplify(self.density_matrix[a])
            #self.density_matrix[a] = TR9(self.density_matrix[a])

    def prod2sum(self):# converts products to sums 
        for a in self.density_matrix:
            self.density_matrix[a] = TR8(self.density_matrix[a])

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

    def polar(self,**kwargs): # prints the the name of the operator multiplied by it's factor stored in the dictionary density_matrix
        matrix_polar = convert_topolar(self.density_matrix)
        only_observable = kwargs.get('only_observable', True)
        
        nuclei = kwargs.get('nuclei',set())
        group = kwargs.get('group','')
        groups = kwargs.get('groups',set())
        measured_nuclei = set()
        measured_nuclei.update(nuclei)
        if group in self.groups:
            measured_nuclei.update(self.groups[group])
        for g in groups:
            measured_nuclei.update(self.groups[g])
        
        decouple_nuclei = kwargs.get('decouple_nuclei',set())
        decouple_group = kwargs.get('decouple_group','')
        decouple_groups = kwargs.get('decouple_groups',set())
        decouple = kwargs.get('decouple', set())
        decouple.update(decouple_nuclei)
        if decouple_group in self.groups:
            decouple.update(self.groups[decouple_group])
        for g in decouple_groups:
            decouple.update(self.groups[g])

        if not measured_nuclei: # checks if specific nuclei were specified to be measured if not then will ignore measured_nuclei set
            if only_observable == True:
                for a in matrix_polar:
                    e = a.count('+') + a.count('-')
                    z = [i + 1 for i, c in enumerate(a) if c in ('+','-','z')]
                    if e == 1:
                        if (matrix_polar[a] != 0): # add decoupling: only print if a.find(z)
                            if not set(z) & set(decouple):
                                print('['+a+']', '*', str(matrix_polar[a]))
                print('------')
            else:
                for a in matrix_polar:
                    if (matrix_polar[a] != 0):
                        print('['+a+']', '*', str(matrix_polar[a]))
                print('------')
        else: 
            for a in matrix_polar:
                z = [i + 1 for i, c in enumerate(a) if c in ('+','-','z')]
                e = a.count('+') + a.count('-')
                p_index = 1 + a.find('+')
                m_index = 1 + a.find('-')
                indices = [i for i in [p_index, m_index] if i != 0]
                if e == 1: # and the index from indices is in measured_nuclei:
                    if p_index in measured_nuclei or m_index in measured_nuclei:
                        if not set(z) & set(decouple):
                            if (matrix_polar[a] != 0):
                                print('['+a+']', '*', str(matrix_polar[a]))
            print('------')



    def coherence(self, coherence_lvls):
        matrix_polar = convert_topolar(self.density_matrix)
        for magnetization in matrix_polar:
            magnetization_coherence = 0
            for component in magnetization:
                if component == '+':
                    magnetization_coherence += 1
                elif component == '-':
                    magnetization_coherence -= 1
            to_keep = False
            for coherence_lvl in coherence_lvls:

                if (magnetization_coherence == coherence_lvl):
                    to_keep = True
            if to_keep == False:
                matrix_polar[magnetization] = 0
        self.density_matrix= convert_tocart(matrix_polar)
        self.simplify()
