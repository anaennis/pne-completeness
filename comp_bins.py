# functions for obtaining bins for completeness calculation

#%matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from astropy.io import ascii
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs import utils
import astropy.units as u
import astropy.coordinates as coords
from astropy.table import Table, hstack, Column
from scipy import interpolate
from scipy.integrate import simps
from astropy import wcs

# some functions and classes we'll be using
class galaxy(object):
    def __init__(self, RA_center, dec_center, PA, ell, r_ell, distance):
        self.RA_center = coords.Angle(RA_center, unit = u.hourangle)
        self.dec_center = coords.Angle(dec_center, unit = u.deg)
        self.PA = u.Quantity(0.5*np.pi, u.radian) - u.Quantity(PA, u.radian)
        self.ell = ell
        self.r_ell = u.Quantity(r_ell, unit = u.arcsecond)
        self.distance = distance

    @property
    def distance_modulus(self):
        return 5.*np.log10(self.distance) - 5.

def area_ellipse(ell, a_arr):
    A = [np.pi*(1.-ell)*(a_arr[0]**2)]
    for i in range(1,len(a_arr)):
        A.append(np.pi*(1.-ell)*(a_arr[i]**2 - a_arr[i-1]**2))
    return np.array(A)

class PNe(object):
    def __init__(self, ID, RA, dec, mag, vel, vel_err, galaxy):
        self.ID = ID
        self.RA = coords.Angle(RA, unit = u.hourangle)
        self.dec = coords.Angle(dec, unit = u.deg)
        self.mag = mag
        self.vel = vel
        self.vel_err = vel_err
        self.galaxy = galaxy

    @property
    def RA_shifted(self):
        return self.RA - self.galaxy.RA_center

    @property
    def dec_shifted(self):
        return self.dec - self.galaxy.dec_center

    @property
    def r_major(self):
# RA and dec are already shifted wrt center coordinates
# RA, dec --> astropy angles
# output in degrees
        q = 1. - self.galaxy.ell
        x = self.RA_shifted.degree * np.cos(self.galaxy.PA) - self.dec_shifted.degree
        y = self.RA_shifted.degree * np.sin(self.galaxy.PA) + self.dec_shifted.degree 
        return np.sqrt(x**2 + y**2/q**2)

    @property
    def radius(self):
        return np.sqrt(self.RA_shifted.degree**2 + self.dec_shifted.degree**2)

    @property
    def angle(self):
        x = self.RA_shifted.degree * np.cos(self.galaxy.PA) - self.dec_shifted.degree 
        y = self.RA_shifted.degree * np.sin(self.galaxy.PA) + self.dec_shifted.degree 
        angl = coords.Angle(np.arctan2(y,x), unit = u.rad)
        return angle
    
    
    
class MC_survey_bkg(object):
    def __init__(self, Nmax, a_arr, xmin, xmax, ymin, ymax,background_image, background_threshold, galaxy, WCS, save = None):
        self.Nmax = int(Nmax)
        self.a_arr = a_arr
        self.xmin = xmin
        self.xmax = xmax
        self.ymin = ymin
        self.ymax = ymax
        self.bkg = background_image
        self.bkg_tresh = background_threshold
        self.galaxy = galaxy
        self.WCS = WCS
        self.save = save
        
    def ellipse_area(self):
        area = []
        for i in range(1,len(self.a_arr)):
            area.append(np.pi*(1-self.galaxy.ell)*(self.a_arr[i]**2 - self.a_arr[i-1]**2))
        return np.array(area)
    
    
    def in_region_rectangle(self, xMC, yMC):
# returns true if trial coordinates are within (at least) 1 of the observed fie
        out_array = []
        if (self.xmin <= xMC <= self.xmax) and (self.ymin <= yMC <= self.ymax):
            return True
        else:
            return False
        
    def in_background(self, xMC, yMC):
        coordinates = self.WCS.wcs_world2pix(np.array([[xMC, yMC]]), 0)
        xcoord = coordinates[0,0]
        ycoord = coordinates[0,1]
        if int(ycoord) - 1 < 0 or int(xcoord) - 1 < 0:
            return False
        else:
            try:
                self.bkg[int(ycoord) - 1, int(xcoord) - 1]
                if self.bkg[int(ycoord) - 1, int(xcoord) - 1] > self.bkg_tresh:
                    return False
                else:
                    return True
            except IndexError:
                    return False

    def random_ab(self, a, b):
        return (b - a)*np.random.random(self.Nmax) + a
    
    def in_region_ellipse(self, xMC, yMC):
# rotate coordinates
        xr = xMC*np.cos(self.galaxy.PA) - yMC*np.sin(self.galaxy.PA)
        yr = xMC*np.sin(self.galaxy.PA) + yMC*np.cos(self.galaxy.PA)
        q = 1. - self.galaxy.ell
        for a in self.a_arr:
            if xr**2 + yr**2/q**2 <= a**2: break
        if xr**2 + yr**2/q**2 > a**2:
            return 0
        else:
            return a
    
    @property
    def MC(self):
# get borders for sample region
        amax = np.max(self.a_arr)
        bmax = amax * np.sqrt(1. - self.galaxy.ell**2)
        if self.galaxy.PA == 0:
            xmax = bmax
            ymax = amax
        else:
            x1 = np.linspace(-bmax, bmax, 100)
            x2 = np.linspace(-bmax, bmax, 100)
            
            y1 = np.sqrt(amax**2 * (1. - x1**2/bmax**2))
            y2 = -y1
            xcoord = np.append(x1, x2)
            ycoord = np.append(y1, y2)
            xr = xcoord*np.cos(self.galaxy.PA) - ycoord*np.sin(self.galaxy.PA)
            yr = xcoord*np.sin(self.galaxy.PA) + ycoord*np.cos(self.galaxy.PA)
            
            xmax= max(xr)
            xmax+= 0.05*xmax
            ymax= max(yr)
            ymax+= 0.05*ymax

        xmin= -xmax
        ymin = -ymax
        
        
        xMC = self.random_ab(xmin, xmax)
        yMC = self.random_ab(ymin, ymax)

        # store results
        Nbins = len(self.a_arr)
        out = np.full((Nbins, self.Nmax), -999.)
        
        for i in range(self.Nmax):
            a = self.in_region_ellipse(xMC[i], yMC[i])
            j = np.where(self.a_arr == a)
            
            out[j,i] = self.in_background(xMC[i] + self.galaxy.RA_center.deg, yMC[i] + self.galaxy.dec_center.deg )
            
        a_frac = []
        SUM = 0
        for i in range(1, Nbins):
            arr = out[i,:]
            in_bins = float(len(np.where(arr == 1)[0]))
            in_ellipse = float(len(np.where(arr > -999)[0]))
            SUM += in_ellipse
            
            if in_ellipse == 0:
                a_frac.append(0.)
            else:
                frac = in_bins/in_ellipse
                a_frac.append(frac)
                
        a_frac = np.array(a_frac)
        a_total = self.ellipse_area()
        
        area = a_frac*a_total
        
        # if SUM != self.Nmax:
        #     print('Not all trials covered')
        #     return
        
        if self.save != None:
            f = open(self.save, 'w')
            print(f, '# r_major A_frac')
            print(f, '# objects with r = 0 fall are outside max(a_arr)')
            for i in range(1, len(a_frac)):
                print(f, '{0:5.3f} {1:6.3f}'.format(self.a_arr[i], area[i]))
        
            print("Wrote to " + self.save)
            f.close()
            
        return area 