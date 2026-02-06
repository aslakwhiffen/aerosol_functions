# aerosol_functions

2024-Mar-26
Aslak Whiffen

This is a simple package with a few aerosol functions that I will be updating in the future. They are mostly based at this moment around the Differential Mobility Analyzer, which in simple terms selects the electrical mobility of aerosol particles by submitting them to a voltage inside a cylindrical tube. Only particles with just the right electrical mobility will filter through a narrow slit etched into the inside cylinder wall. More information is described in Flagan 2011. 

Example:

One of the conversions that we would like to perform is that of voltage to electrical mobility, so that we know which electrical mobilities we are selecting based on the voltage. Or electrical mobility to diameter so that we get an estimate for the size of the particle. These are given by the functions v2z(V, dma) and z2dp(Z, i, T, P). 

The first function takes in the voltage V and a DMA object defined in the module (this can be defined by dma = aerosol_functions.DMA(q_sh, q_ex, l, r_outer, r_inner) where q_sh is the sheath flow of the DMA and the other parameters are additional specifications for the DMA). 

The second function takes the electrical mobility Z, the number of charges expected i on the particle (for sub 20 nm typically this is only 1), and T and P are the temperature and pressure. 




References
----------

+ Electrical Mobility Methods for Submicrometer Particle Characterization, Flagan, Richard C., 2011, doi:https://doi.org/10.1002/9781118001684.ch15
