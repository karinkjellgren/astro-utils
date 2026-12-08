import numpy as np
import h5py 
from astropy import constants as const
from astropy import units as u
from .units import _read_units_from_file
from functools import cached_property

kpc = const.kpc.cgs.value
Msun = const.M_sun.cgs.value
m_p = const.m_p.cgs.value
Myr = ((1.*u.Myr).to(u.s).value)
G = const.G.cgs.value
k_B = const.k_B.to("(cm2 g) / (s2 K)").value

class SnapQuantities:
    def __init__(self,filename):
        self.filename = filename
        self.f = None

    def __enter__(self):
        self.f = h5py.File(self.filename,"r")
        self.U = _read_units_from_file(self.f)
        self.boxsize = self.f["Parameters"].attrs["BoxSize"]
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.f is not None:
            self.f.close()
            self.f = None

    @cached_property
    def pos(self):
        return np.array(self.f["PartType0/Coordinates"])*self.U["UnitLength"]
    
    @cached_property
    def xctr(self):
        return self.pos[:,0]-self.boxsize/2*self.U["UnitLength"]
    
    @cached_property
    def yctr(self):
        return self.pos[:,1]-self.boxsize/2*self.U["UnitLength"]

    @cached_property
    def zctr(self):
        return self.pos[:,2]-self.boxsize/2*self.U["UnitLength"]

    @cached_property
    def radxy(self): 
        return np.sqrt(self.xctr**2+self.yctr**2)

    @cached_property
    def mass(self):
        return np.array(self.f["PartType0/Masses"])*self.U["UnitMass"]

    @cached_property
    def dens(self):
        return np.array(self.f['PartType0/Density'])*self.U["UnitDensity"]

    @cached_property
    def volume(self):
        return self.mass/self.dens

    @cached_property
    def eth_spec(self):
        return np.array(self.f["PartType0/InternalEnergy"])*self.U["UnitEspecific"]

    @cached_property
    def chem(self):
        return np.array(self.f["PartType0/ChemicalAbundances"])

    @cached_property
    def nu_100TeV(self):
        if "nu_100TeV" not in self.f["PartType0"].keys():
            return None
        return np.array(self.f["PartType0/nu_100TeV"])*self.volume
        
    @cached_property
    def ecr(self):
        if "CosmicRaySpecificEnergy" not in self.f["PartType0"].keys():
            return None
        return np.array(self.f["PartType0/CosmicRaySpecificEnergy"]) * self.U["UnitEspecific"] * self.dens
    
    def temp(self,ABHE=0.1):
        a = (5/3-1)*self.eth_spec/k_B
        b = (1+4*ABHE)*m_p/(1+ABHE+self.chem[:,1]-self.chem[:,0])
        return a*b

