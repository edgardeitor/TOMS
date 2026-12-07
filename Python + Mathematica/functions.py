class Vector:
    '''This class defines a vector and a dummy version of it to make the code faster.'''
    def __init__(self, name):
        '''
        This function generates a vector as a 1D matrix, and defines its coordinates as symbolic dummy variables.

        :param name: This variable represents the name that will be used to call the coordinates of the vector,
        which follow the structure (name1, name2, ...).
        '''
        self.dummy = []
        self.actualcoord = []
        for varnum in range(nvar):
            self.dummy.append(symbols(name + str(varnum)))
            self.actualcoord.append(symbols(name + str(varnum)))
        self.dummy=Matrix(self.dummy)
            
class matrix:
    '''This class defines a sympy square Matrix and a dummy version of it to make the code faster.'''
    def __init__(self, name, ncol = nvar, refmatrix = ones(nvar)):
        '''
        This function generates a matrix, and defines its coordinates as symbolic dummy variables. Extra
        arguments can be passed to give the size of the square matrix, if different from the number of
        variables of the system, and store the actual coordinates of the matrix that can be used for
        later substitution.

        :param name: This variable represents the name that will be used to call the coordinates of the matrix,
        which follow the structure ((name11, name12, ...), (name21, name22, ...), ...).
        :param ncol: This variable represents the number of rows and columns of the square matrix being created.
        :param refmatrix: This variable represents the reference matrix to be defined as the actual coordinates
        of the matrix for later substitution if provided.
        '''
        self.dummy = zeros(ncol)
        if refmatrix!=ones(nvar):
            self.actualcoord = refmatrix
        for row in range(ncol):
            for col in range(ncol):
                if refmatrix[row,col]!=0:
                    self.dummy[row, col] = symbols(name + '_' + str(row + 1) + '^' + str(col + 1))

def isfloat(value):
    '''
    This function checks whether a string corresponds to a floating point number or not.
    
    :param value: This variable is the string to be checked whether it corresponds to a floating point number or not.
    
    :return: This function returns True if the string corresponds to a floating point number and False otherwise.
    '''
    try:
      float(eval(value))
      return True
    except:
      return False
                    
def crossorderapplied(u, parameter, equilibrium):
    '''
    This function computes the change of the first order Taylor expansion of f with respect to a parameter
    at the equilibrium in the direction of u.
    
    :param u: This variable is a vector that represents the direction in which the first order expansion
    is being applied.
    :param parameter: This variable represents the parameter with respect to which the change of the first
    derivative is being tracked.
    :param equilibrium: This variable represents the coordinates of the equilibrium of the system.

    :return: This function returns a vector that represents the change of the first order Taylor expansion
    of f with respect to the parameter at the equilibrium in the direction of u.
    '''
    SS = zeros(nvar, 1)
    firstordereval = firstorderderivatives
    for counter1 in range(nvar):
        for counter2 in range(nvar):
            firstordereval[counter1] = Matrix(firstordereval[counter1]).subs(var[counter2], equilibrium[counter2])
    for counter1 in range(nvar):
        SS = Add(SS, Mul(u.dummy[counter1], \
                         diff(firstordereval[counter1], parameter)))
    return SS
    
def secondorderapplied(u, v):
    '''
    This function computes the second order Taylor expansion of f at any point in the directions of u, v.

    :param u: This variable is a vector that represents the first direction in which the second order expansion
    is being applied.
    :param v: This variable is a vector that represents the second direction in which the second order expansion
    is being applied.

    :return: This function returns a vector that represents the second order Taylor expansion of f at any point
    in the directions of u, v.
    '''
    DS = zeros(nvar, 1)
    for counter1 in range(nvar):
        for counter2 in range(nvar):
            DS = Add(DS, Mul(u.dummy[counter1], v.dummy[counter2], \
                             secondorderderivatives[counter1][counter2]))
    
    return Mul(Pow(2, -1), DS)
    
def thirdorderapplied(u, v, w):
    '''
    This function computes the third order Taylor expansion of f at any point in the directions of u, v, w.
    
    :param u: This variable is a vector that represents the first direction in which the third order expansion
    is being applied.
    :param v: This variable is a vector that represents the second direction in which the third order expansion
    is being applied.
    :param w: This variable is a vector that represents the third direction in which the third order expansion
    is being applied.

    :return: This function returns a vector that represents the third order Taylor expansion of f at any point
    in the directions of u, v, w
    '''
    TS = zeros(nvar, 1)
    for counter1 in range(nvar):
        for counter2 in range(nvar):
            for counter3 in range(nvar):
                TS = Add(TS, Mul(u.dummy[counter1], v.dummy[counter2], w.dummy[counter3], \
                                 thirdorderderivatives[counter1][counter2][counter3]))
    
    return Mul(Pow(math.factorial(3), -1), TS)

def fourthorderapplied(u, v, w, r):
    '''
    This function computes the fourth order Taylor expansion of f at any point in the directions of u, v, w, r.
    
    :param u: This variable is a vector that represents the first direction in which the fourth order expansion
    is being applied.
    :param v: This variable is a vector that represents the second direction in which the fourth order expansion
    is being applied.
    :param w: This variable is a vector that represents the third direction in which the fourth order expansion
    is being applied.
    :param r: This variable is a vector that represents the fourth direction in which the fourth order expansion
    is being applied.

    :return: This function returns a vector that represents the fourth order Taylor expansion of f at any point
    in the directions of u, v, w, r.
    '''
    Q4S = zeros(nvar, 1)
    for counter1 in range(nvar):
        for counter2 in range(nvar):
            for counter3 in range(nvar):
                for counter4 in range(nvar):
                    Q4S = Add(Q4S, Mul(u.dummy[counter1], v.dummy[counter2], w.dummy[counter3], r.dummy[counter4], \
                                       fourthorderderivatives[counter1][counter2][counter3][counter4]))
    
    return Mul(Pow(math.factorial(4), -1), Q4S)

def fifthorderapplied(u, v, w, r, s):
    '''
    This function computes the fifth order Taylor expansion of f at any point in the directions of u, v, w, r, s.
    
    :param u: This variable is a vector that represents the first direction in which the fifth order expansion
    is being applied.
    :param v: This variable is a vector that represents the second direction in which the fifth order expansion
    is being applied.
    :param w: This variable is a vector that represents the third direction in which the fifth order expansion
    is being applied.
    :param r: This variable is a vector that represents the fourth direction in which the fifth order expansion
    is being applied.
    :param s: This variable is a vector that represents the fifth direction in which the fifth order expansion
    is being applied.

    :return: This function returns a vector that represents the fifth order Taylor expansion of f at any point
    in the directions of u, v, w, r, s.
    '''
    Q5S = zeros(nvar, 1)
    for counter1 in range(nvar):
        for counter2 in range(nvar):
            for counter3 in range(nvar):
                for counter4 in range(nvar):
                    for counter5 in range(nvar):
                        Q5S = Add(Q5S, Mul(u.dummy[counter1], v.dummy[counter2], \
                                           w.dummy[counter3], r.dummy[counter4], s.dummy[counter5], \
                                               fifthorderderivatives[counter1][counter2][counter3][counter4][counter5]))
    
    return Mul(Pow(math.factorial(5), -1), Q5S)

def dummyvareval(vector, negativeRHS, coefmat):
    '''
    This function evaluates the dummy variables used to solve linear systems algebraically present on the
    variable vector.
    
    :param vector: This variable represents the vector for which the dummy variables are being replaced.
    :param negativeRHS: This variable represents a vector with the actual coordinates of the right hand
    side of the equation solved by the vector.
    :param coefmat: This variable represents the matrix of coefficients of the system solved by the vector.

    :return: This function returns the variable vector after evaluating all the dummy variables present on it.
    '''
    for row in range(nvar):
        vector=vector.subs(negativeRHS.dummy[row],negativeRHS.actualcoord[row])
        for col in range(nvar):
            vector=vector.subs(coefmat.dummy[row,col],coefmat.actualcoord[row, col])
    return vector

def linearsolver(vector, negativeRHS, coefmat):
    '''
    This function solves a linear system of equations with an invertible matrix of coefficients.

    :param vector: This variable represents the vector for which the dummy variables are being replaced.
    :param negativeRHS: This variable represents a vector with the actual coordinates of the right hand side
    of the equation solved by the vector.
    :param coefmat: This variable represents the matrix of coefficients of the system solved by the vector.

    :return: This function returns the solution to a regular linear system of equations with an invertible
    matrix of coefficients.
    '''
    vector.actualcoord=linsolve(Add(Mul(coefmat.dummy,vector.dummy),negativeRHS.dummy),list(vector.dummy))
    vector.actualcoord=transpose(Matrix(list(vector.actualcoord)))
    vector.actualcoord=dummyvareval(vector.actualcoord,negativeRHS,coefmat)
    return vector

def critical_linearsolver(vector, negativeRHS, criticalcol, coefsubmatrix, submatrixrows, submatrixcols):
    '''
    This function solves a degenerate system of equations with a non-invertible matrix of coefficients
    with a 1-dimensional kernel.

    :param vector: This variable represents the vector that solves the system.
    :param negativeRHS: This variable represents the right hand side of the system of equations.
    :param criticalcol: This variable represents the number of the column that is being removed to obtain
    an invertible submatrix from the noninvertible matrix of coefficients.
    :param submatrixrows: This variable represents the indices of the rows of coefsubmatrix.
    :param submatrixcols: This variable represents the indices of the columns of coefsubmatrix.

    :return: This function returns a solution to a degneerate system of linear equations with a
    non-invertible matrix of coefficients with a 1-dimensional kernel.
    '''
    vector.dummy[criticalcol] = 0
    vector.actualcoord[criticalcol] = 0
    
    auxiliaryterm, = linsolve(Add(Mul(coefsubmatrix.dummy, Matrix(vector.actualcoord).extract(submatrixcols, [0])),
                                  negativeRHS.dummy.extract(submatrixrows, [0])),
                              list(Matrix(vector.actualcoord).extract(submatrixcols, [0])))
        
    vector.actualcoord[0:criticalcol] = auxiliaryterm[0:criticalcol]
    vector.actualcoord[criticalcol + 1:nvar] = auxiliaryterm[criticalcol:nvar - 1]
    
    vector.actualcoord = Matrix(vector.actualcoord)
    
    for row in range(nvar):
        vector.actualcoord = vector.actualcoord.subs(negativeRHS.dummy[row], negativeRHS.actualcoord[row])
        for col in range(nvar-1):
            if row<nvar-1:
                vector.actualcoord = vector.actualcoord.subs(coefsubmatrix.dummy[row, col],
                                                             coefsubmatrix.actualcoord[row, col])
                
    return vector

def evaluation_dict(vector):
    '''
    This function generates a dictionary used to evaluate the dummy coordinates of a vector.

    :param vector: This variable represents the vector that is to be evaluated.

    :return: This function returns a dictionary that can be used to evaluate the dummy variables associated
    with the variable vector.
    '''
    actual_dict = dict(zip(vector.dummy, vector.actualcoord))
    return actual_dict

def write_vector(vector, file):
    '''
    This function saves the coordinates of a vector into a text file.
    
    :param vector: This variable represents the vector that is to be saved by this function into a file.
    :param file: This variable represents the file that will be used to save the vector into.
    '''
    for varnum in range(nvar):
        if varnum<nvar - 1:
            file.write(mathematica_code(vector.actualcoord[varnum]) + ',')
        else:
            file.write(mathematica_code(vector.actualcoord[varnum]) + '\n')