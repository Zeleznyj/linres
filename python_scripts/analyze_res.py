"""
This is used for reading the output from the calculation in a nympy format.

Can be used interactively in ipython, allows for easy analysis and plotting...

The main subroutine is read_result, which reads the results and stores it as 
a class result.

Examples:

    res = read_result()

    To get a tensor with gamma=0.001, formula number 2, projection 1 and nk=100**3 do:

        res.get_result((0.001,2,1,100**3))

    For a spin-Hall effect there are no projections so do:

        res.get_result((0.001,2,100**3))
"""
import numpy as np
import itertools

def read_result(dire='.',fil='linres_out'):
    dire + '/' + fil
    with open(dire + '/' + fil) as f:
        lines = f.readlines()

    for line in lines:
        if 'Version' in line:
            version = line.split(':')[1].strip()

    vs = version.split('.')
    for i,v in enumerate(vs):
        vs[i] = int(v)
    if version == '0.1.0':
        return result_0_1_0(dire,fil)
    elif vs[0] == 0 and vs[1] == 2:
        return result(dire,fil)
    else:
        print 'unknown version'

class result:
    def __init__(self,dire='.',fil='linres_out'):
        """
        Reads the result.

        Args:
            dire(string): the directory where the result is located
        """

        self.dat = {}
        self.pars = []
        self.npars = 3

        self.file = dire + '/' + fil

        self.output = self.read_output()

        self.gams,self.fors,self.Efs = self.find_pars()

        self.calc,self.nks = self.read_input()


        for i,gam in enumerate(self.gams):
            for j,Ef in enumerate(self.Efs):
                for f in self.fors:
                    X = self.read_tensor(self.calc,gam,Ef,f)
                    self.add_tensor((i,j,f),X)

    def add_tensor(self,pars,tensor):
        if  (type(pars) != tuple) or (len(pars) != self.npars):
            raise TypeError
        self.dat[pars] = tensor
        if pars in self.pars:
            print 'Tensor for this pars is already present!'
            print 'pars:', pars
        else:
            self.pars.append(pars)

    def get_tensor(self,pars):
        if pars in self.dat:
            return self.dat[pars]
        else:
            if pars[0] in self.gams:
                found_g = True
            else:
                found_g = False
            if pars[1] in self.Efs:
                found_Ef = True
            else:
                found_Ef = False
            if pars[2] in self.fors:
                found_for = True
            else:
                found_Ef = False
        if found_g and found_Ef and found_for:
            return self.dat[(self.gams.index(pars[0]),self.Efs.index(pars[1]),pars[2])]
        else:
            print 'wrong parameters'
            raise KeyError

    def read_output(self):

        with open(self.file) as f:
            lines = f.readlines()

        for i in range(len(lines)):
            if 'Unformatted output:' in lines[i]:
                start = i+1

        for i in range(start,len(lines)):
            linc = lines[i].split()
             
            for j in [0,1,4]:
                linc[j] = int(linc[j])
            for j in [2,3,5]:
                linc[j] = float(linc[j])

            lines[i]=linc

        return lines[start:]

    def read_input(self):

        with open(self.file) as f:
            lines = f.readlines()

        for i in range(len(lines)):
            if 'Input parameters:' in lines[i]:
                start = i+1

        for line in lines:
            if 'Calculation' in line:
                calc = line.split(':')[1].rstrip()
            if 'nk' in line:
                nks = line.split(':')[1].split()
                for nk in nks:
                    nk = int(nk)

        return calc,nks

    def find_pars(self):

        lines = self.output

        gams = []
        fors = []
        Efs = []

        for i in range(len(lines)):
            #I believe there should be no problems with rounding errors here
            if lines[i][2] not in gams:
                gams.append(lines[i][2])
            if lines[i][3] not in Efs:
                Efs.append(lines[i][3])
            if lines[i][4] not in fors:
                fors.append(lines[i][4])


        return gams,fors,Efs

    def read_tensor(self,calc,gamma,Ef,nfor,dire='.'):

        if calc == 'cisp' or calc == 'cond':
            X = np.zeros((3,3))
        if calc == 'she':
            X = np.zeros((3,3,3))

        lines = self.output
        for i in range(len(lines)):
            if abs(lines[i][2]-gamma) < 1e-10 and abs(lines[i][3]-Ef) < 1e-10 and lines[i][4] == nfor:
                if calc == 'cisp' or calc == 'cond':
                    X[lines[i][0]-1,lines[i][1]-1] = lines[i][5]
                if calc == 'she':
                    ind1 = (lines[i][0]-1) / 3
                    ind2 = lines[i][0]-1 - ind1*3
                    X[ind1,ind2,lines[i][1]-1] = lines[i][5]

        return X

class result_0_1_0:
    def __init__(self,dire='.',fil='linres_out'):
        """
        Reads the result.

        Args:
            dire(string): the directory where the result is located
        """

        self.dat = {}
        self.pars = []
        self.npars = 2

        self.file = dire + '/' + fil

        self.output = self.read_output()

        self.gams,self.fors = self.find_pars()

        self.calc,self.nks,self.Ef = self.read_input()


        for gam in self.gams:
            for f in self.fors:
                X = self.read_tensor(self.calc,gam,f)
                self.add_tensor((gam,f),X)

    def add_tensor(self,pars,tensor):
        if  (type(pars) != tuple) or (len(pars) != self.npars):
            raise TypeError
        self.dat[pars] = tensor
        if pars in self.pars:
            print 'Tensor for this pars is already present!'
        else:
            self.pars.append(pars)

    def get_tensor(self,pars):
        return self.dat[pars]

    def read_output(self):

        with open(self.file) as f:
            lines = f.readlines()

        for i in range(len(lines)):
            if 'Unformatted output:' in lines[i]:
                start = i+1

        for i in range(start,len(lines)):
            linc = lines[i].split()
             
            for j in [0,1,3]:
                linc[j] = int(linc[j])
            for j in [2,4]:
                linc[j] = float(linc[j])

            lines[i]=linc

        return lines[start:]

    def read_input(self):

        with open(self.file) as f:
            lines = f.readlines()

        for i in range(len(lines)):
            if 'Input parameters:' in lines[i]:
                start = i+1

        for line in lines:
            if 'Calculation' in line:
                calc = line.split(':')[1].rstrip()
            if 'nk' in line:
                nks = line.split(':')[1].split()
                for nk in nks:
                    nk = int(nk)
            if 'Ef' in line:
                Ef = float(line.split(':')[1])

        return calc,nks,Ef

    def find_pars(self):

        lines = self.output

        gams = []
        fors = []

        for i in range(len(lines)):
            #I believe there should be no problems with rounding errors here
            if lines[i][2] not in gams:
                gams.append(lines[i][2])
            if lines[i][3] not in fors:
                fors.append(lines[i][3])

        return gams,fors

    def read_tensor(self,calc,gamma,nfor,dire='.'):

        if calc == 'cisp' or calc == 'cond':
            X = np.zeros((3,3))
        if calc == 'she':
            X = np.zeros((3,3,3))

        lines = self.output
        for i in range(len(lines)):
            if abs(lines[i][2]-gamma) < 1e-10 and lines[i][3] == nfor:
                if calc == 'cisp' or calc == 'cond':
                    X[lines[i][0]-1,lines[i][1]-1] = lines[i][4]
                if calc == 'she':
                    ind1 = (lines[i][0]-1) / 3
                    ind2 = lines[i][0]-1 - ind1*3
                    X[ind1,ind2,lines[i][1]-1] = lines[i][4]

        return X

def convert_tensor_3op(ten,T):
    """
    Converts a tensor, which describes a 3 operator linear response.
    Args:
        tensor: The tensor to be transformed.
        T (matrix): Coordinate transformation matrix. If it is set, the symmetry operations will be transformed by this matrix.
            Symmetry operations are given in basis A. T transforms from A to B, ie Tx_A = x_B.
    Returns:
        ten_T: The transformed tensor.
    """


    mat1 = T
    mat2 = T.inv().T
    ten_T = np.zeros((3,3,3))
 
    for ind1 in itertools.product(range(3),range(3),range(3)):
        for ind2 in itertools.product(range(3),range(3),range(3)):
            factor = 1
            for i in range(3):
                if i == 0:
                    factor *= mat1[ind1[i],ind2[i]]
                elif i == 1:
                    factor *= mat1[ind1[i],ind2[i]]
                else:
                    factor *= mat2[ind1[i],ind2[i]]
            print ind1,ind2,factor
            ten_T[ind1] += factor*ten[ind2]
    
    return ten_T
