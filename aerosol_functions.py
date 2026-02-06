# Aerosol functions relevant for this project 
import numpy as np
import rubbish.DMA as DMA
from scipy.optimize import fsolve
import constants
#from constants import EO, BOLTZ, E, ALPHA
from constants import ALPHA
 


def v2z(V):
    """
    Voltage to mobility conversion

    V : float or numpy.array(n,1)
        voltage,
        unit: V
    
    Returns
    -------

    float or numpy.array(n,1)
        mobility of the particle given the 
        DMA specifications

    """
    return(1/V * np.log(DMA.R_OUTER/DMA.R_INNER) / (2*np.pi*DMA.L) * (DMA.Q_SH + DMA.Q_EX)/2)


def z2v(Z):
    """
    Mobility to voltage conversion 

    Z : float or numpy.array(n,1)
        mobility,
        unit: m^2/(V s)

    Returns
    -------

    float or numpy.array(n,1)
        voltage needed to select particle
        of that mobility given the DMA
        specifications
    """
    return(1/Z * np.log(DMA.R_OUTER/DMA.R_INNER) / (2*np.pi*DMA.L) * (DMA.Q_SH + DMA.Q_EX)/2)



def z2dp(Z, i, T, P):
    """
    Mobility to mobility diameter given
    the number of charges i on the particle

    Z : float or numpy.array(n,1)
        mobility
        unit: m^2/(V s)
    i : int
        number of charges on the particle
        unit: None
    T : float  
        temperature
        unit: K
    P: float 
        pressure
        unit: Pa

    Returns
    -------
    float or numpy.array(n,1)
        mobility equivalent diameter
        unit: m
    """
 

    dp = 1e-9 * np.ones(Z.size)
    dpt = np.ones(Z.size)

    while (np.max(np.abs(dp-dpt)/dpt) > 1e-6):
        dp = dpt
        dpt = i * constants.E * cunn(dp, T, P) / (3*np.pi * visc(T) * Z)
    return(dpt)


def dp2z(dp, i, T, P):
    """
    Mobility diameter to mobility given the
    number of charges i on the particle

    dp : float or numpy.array(n,1)
        aerosol particle diameter
        unit: m
    i : int 
        number of charges on the particle
        unit: None 
    T : float  
        temperature
        unit: K
    P : float 
        pressure
        unit: Pa

    Returns
    -------
    float or numpy.array(n,1)
        mobilility of the particle
        unit: m^2/V/s
    """

    return(i * constants.E * cunn(dp, T, P) / (3 * np.pi * visc(T) * dp))


def v2z(V):
    return(1/V * np.log(DMA.R_OUTER/DMA.R_INNER) / (2 * np.pi * DMA.L) * (DMA.Q_SH + DMA.Q_EX)/2)

def z2v(Z):
    return(1/Z * np.log(DMA.R_OUTER/DMA.R_INNER) / (2 * np.pi * DMA.L) * (DMA.Q_SH + DMA.Q_EX)/2)

def visc(T):
    """
    Viscosity of the air

    T : float 
        temperature,
        unit: K

    Returns
    -------
    float
        viscosity of the air
        unit: Pa s

    """
    return((174 + 0.433 * (T-273) ) * 1e-7)
    #return(2.791 * 1e-7 * (T-273.15)**(0.7355))

def cunn(dp, T, P):
    """
    Cunningham slip correction

    dp : numpy.array(n,1)
        diameter(s) of the aerosol particle
        unit: m
    T : float
        temperature
        unit: K
    P : float 
        pressure
        unit: Pa


    Returns
    -------
    float 
        cunningham slip correction
        unit: None
    """

    return(1 + rlambda(T,P) / dp * (2.514 + 0.800 * np.exp(-0.55 * dp/rlambda(T,P))) )


def rlambda(T, P):
    """
    Mean free path

    T : float 
        tempearture,
        unit: K
    P : float
        pressure, 
        unit: Pa

    Returns
    -------

    float
        mean free path of an air molecule
        unit: m
    """

    return(constants.R_GAS * T / (np.sqrt(2) * constants.AVOG * P * np.pi * constants.D_AIR**2))

def ltubefl(dp, plength, pflow, T, P):
    """
    Tube losses laminar flow

    dp : numpy.array(n,1)
        aerosol partilce diameter(s).
        unit: m 
    plength : float
        pipe length
        unit: m
    pflow : float
        pipe flow rate
        unit: m3/s
    T : float
        temperature
        unit: K
    P : float
        pressure
        unit: Pa

    Returns
    -------

    numpy.array(n,1)
        penetration efficiency according to the 
        diameter of the particle
        unit: None
    """

    rmuu = np.pi * diffus(dp, T, P)*plength/pflow

    res = np.zeros(len(dp))

    for i in range(len(dp)):
        if rmuu[i] < 0.02:
            res[i]=1-2.56*rmuu[i]**(2/3)+1.2*rmuu[i]+0.177*rmuu[i]**(4/3)
        else:
            res[i]=0.819*np.exp(-3.657*rmuu[i])+0.097*np.exp(-22.3*rmuu[i])+0.032*np.exp(-57*rmuu[i])

    return(res)


def diffus(dp, T, P):
    """
    Particle diffusivity
    
    dp : numpy.array(n,1)
        aerosol partilce diameter(s).
        unit: m
    T : float
        temperature
        unit: K
    P : float
        pressure
        unit: Pa

    Returns
    -------

    numpy.array(n,1)
        diffusivity of the particle 
        of diameter dp
        unit: m2/s
    """
    return((constants.BOLTZ * T * cunn(dp,T,P)) / (3*np.pi*visc(T)*dp))

def f_wied(dp,T, max_charge):
    """
    Wiedensohler charge fraction (1988) with Gunn Woessner for the large sizes and higher charges

    dp : numpy.array(n,1)
        aerosol particle diameter(s),
        unit: m
    T : float 
        temperature,
        unit: K
    max_charge : int 
        maximum number of charges imagined for the aerosol
        particle, this is bounded by 6

    Returns
    -------

    numpy.array(2*max_char + 1,n)
        charge fraction from wiedensohler (and gunn woessner 
        for particles larger than 1 micronmeter, or charge greater than 2)
        unit: None

    """

    if max_charge > 6:
        print("The maximum number of charges exceeds 6")
        return 

    coeff = np.zeros((2*max_charge + 1, len(dp)))

    #coeff = np.zeros((2*max_charge + 1, len(dp)))
    #indx = np.array(dp > 1e-6)
    #print(coeff)

    #if max_charge == 2:
    

    if max_charge == 1:
        coeff = [10**(ALPHA[0,N] * np.log10(dp/1e-9)**0 
                         + ALPHA[1,N] * np.log10(dp/1e-9)**1 
                         + ALPHA[2,N] * np.log10(dp/1e-9)**2 
                         + ALPHA[3,N] * np.log10(dp/1e-9)**3 
                         + ALPHA[4,N] * np.log10(dp/1e-9)**4
                         + ALPHA[5,N] * np.log10(dp/1e-9)**5) for N in range(1,4)]
        return coeff

    elif max_charge == 0:
        coeff = 10**(ALPHA[0,0] * np.log10(dp/1e-9)**0 
                         + ALPHA[1,0] * np.log10(dp/1e-9)**1 
                         + ALPHA[2,0] * np.log10(dp/1e-9)**2 
                         + ALPHA[3,0] * np.log10(dp/1e-9)**3 
                         + ALPHA[4,0] * np.log10(dp/1e-9)**4
                         + ALPHA[5,0] * np.log10(dp/1e-9)**5)
        return coeff
        

    q = np.arange(-max_charge, max_charge+1)

    indx = ((q >= -2) & (q <= 2))
    coeff[indx, :] = np.array([10**(ALPHA[0,N] * np.log10(dp/1e-9)**0 
                     + ALPHA[1,N] * np.log10(dp/1e-9)**1 
                     + ALPHA[2,N] * np.log10(dp/1e-9)**2 
                     + ALPHA[3,N] * np.log10(dp/1e-9)**3 
                     + ALPHA[4,N] * np.log10(dp/1e-9)**4
                     + ALPHA[5,N] * np.log10(dp/1e-9)**5) for N in range(5)])
    

    # for particles greater than 1 micronmeter

    indx = (dp > 1e-6)

    term = 2 * np.pi * constants.EO * dp[indx] * constants.BOLTZ * T/constants.E**2
    
    coeff[:,indx] = [1/np.sqrt(term*2*np.pi) * np.exp(-(q - term * -0.1335)**2 /(2*term)) for q in q]# for q in range(-max_charge, +max_charge+1)]

    
    # for charges greater than 2
    if max_charge > 2:
        indx = ((q < -2) | (q > 2))

        term = 2 * np.pi * constants.EO * dp * constants.BOLTZ * T/constants.E**2

        coeff[indx, :] = [1/np.sqrt(term*2*np.pi) * np.exp(-(q - term * -0.1335)**2 /(2*term)) for q in q[indx]]

    return coeff


def f_chen(dp, T, max_charge, Zp, Zn):
    """
    Chen charge fraction (2018)
    dp : numpy.array(n,1)
        aerosol particle diameter(s),
        unit: m 
    T : float 
        temperature, 
        unit: K
    max_charge : int
        maximum number of charged imagined for the aerosol particle,
        typically less than 6 or sometimes even up to 10

    Returns
    -------

    numpy.array(2*max_char +1,n)
        charge fraction from Chen (2018), basically
        Gunn Woessner's formula but modified for 20 nm to 70 nm 
        to match with Fuch's charge fraction
        unit: None

    """
    

    q = np.arange(-max_charge, max_charge +1)

    coeff = -99*np.ones((2*max_charge+1, len(dp)))

    #a = 0.9939 + 1.2128 * np.exp(-0.0640 * dp) # q = 1
    #a = 0.9826 + 0.9435 * np.exp(-0.0478 * dp) # q = 2
    #a = 1 # q >= 3 

    term = 2 * np.pi * constants.EO * dp * constants.BOLTZ * T/constants.E**2
    
    a = np.ones((2*max_charge+1, len(dp)))


    #print("a = ", a)
    #print("np.abs(q) == 1",np.abs(q) == 1)

    a[np.abs(q) == 1,:] = 0.9939 + 1.2128 * np.exp(-0.0640 * dp * 1e9)
    a[np.abs(q) == 2,:] = 0.9826 + 0.9435 * np.exp(-0.0478 * dp * 1e9) 


    print([1/np.sqrt(term*2*np.pi*a[i]) * np.exp(-(q[i] - term*a[i] * np.log(Zp/Zn))**2 /(2*term*a[i])) for i in range(2*max_charge +1)])

    coeff = [1/np.sqrt(term*2*np.pi*a[i]) * np.exp(-(q[i] - term*a[i] * np.log(Zp/Zn))**2 /(2*term*a[i])) for i in range(2*max_charge +1)]

    return(coeff)

    

