# ProdoPy
*Prod*uct *Op*erator formalism using *Py*thon. A Python module for performing product operator calculations.
## What It Does

ProdoPy is a Python library for simulating NMR experiments using the product operator formalism. It allows users to:

- Define spin-½ systems and groups of nuclei  
- Add chemical shifts and scalar couplings  
- Apply selective and nonselective RF pulses  
- Simulate delays, J-couplings, and pulsed field gradients  
- Output the resulting product operators in cartesian or polar form  

The program provides analytical expressions for the evolution of spin systems under pulse sequences, enabling both educational demonstrations and computational assistance in NMR pulse sequence development.

## Installation
ProdoPy requires Python 3.8 or newer.
Clone the repository and install the dependencies:
````
git clone https://github.com/your-org/ProdoPy.git
cd ProdoPy
pip install -r requirements.txt
````
## Usage

ProdoPy allows you to define spin systems, apply pulse sequences, and calculate product operator evolution analytically. Here’s a minimal example using a COSY pulse sequence for two spins:

```python
from prodopy import spinsystem
import sympy

# Define a spin system of 2 nuclei
spins = spinsystem(2)

# Define groups
spins.groups['H'] = [1,]
spins.groups['h'] = [2,]

# Add chemical shifts
spins.add_shifts('H', sympy.symbols('wH'))
spins.add_shifts('h', sympy.symbols('wh'))

# Add scalar coupling
spins.add_couplings('H', 'h', sympy.symbols('JHh'))

# Define pulse sequence variables
t1 = sympy.symbols('t1')
theta = sympy.symbols('theta')

# Pulse program
spins.start(1)
spins.channel('H', sympy.pi/2, 'x')
spins.precess(t1)
spins.channel('H', theta, 'x')
spins.channel('h', theta, 'x')

# Simplify expressions and output observable operators
spins.simplify()
print(spins.cart_observable())
```
This will return the observable product operators after the pulse sequence
## License
This project is licensed under the GNU Lesser General Public License v2.1. See the LICENSE file for details.
