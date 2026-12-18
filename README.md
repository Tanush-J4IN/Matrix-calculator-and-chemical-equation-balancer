# Matrix-calculator-and-chemical-equation-balancer
matrix calculator and chemical equation balancer in Python written in high school.

What it does:
- Basic matrix ops (add, subtract, multiply, scalar multiply, transpose, trace, power, matrix exponential)
- Determinant, adjoint, and inverse via recursive cofactor expansion
- Matrix type checker (square, diagonal, scalar, identity, symmetric, skew-symmetric, zero, nilpotent A^2=0, involutory)
- Chemical equation balancer (fixes one compound's coefficient to 1 and solves via matrix inverse)
- Optional local save/load via pickle (`matrix.dat`) and MySQL table export.

How to run:
- Requires Python 3.x (no external libraries needed for options 1-5; option 6 uses `mysql-connector-python` and a local MySQL instance)
- Run `python Project3.py`

limitations:
- Cofactor-based det/inverse gets slow on larger matrices and doesn't handle singular matrices
- Chemistry parser assumes elements = compounds - 1 and doesn't handle repeated elements inside one formula (like CH3COOH)  
