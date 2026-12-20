import src.unit_conv as conv
from math import pi
from numpy import sqrt

h_eff = 9
m = 163.929*1822.888353
add = 131
cdd = 12*pi*add/m*conv.hartree_to_nK/conv.mum_to_atm**3


def evalVdd(d, h, n_part):
    rho = (n_part/2/h)
    return cdd/4/pi*rho**2/d*2*(1 - 1/sqrt((h/d)**2 + 1))
