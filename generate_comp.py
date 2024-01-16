import numpy as np
import matplotlib.pyplot as plt
import idlwrap
import scipy
from scipy import integrate
import random
import matplotlib.patches as mpatches
from astropy.io import ascii,fits
from astropy.wcs import utils
from astropy.table import Table, hstack, Column
from scipy import interpolate
from scipy.integrate import simps
from astropy import wcs

# version of idl function used to interpolate

def idl_tabulate(x, f, p=5) :
    def newton_cotes(x, f) :
        if x.shape[0] < 2 :
            return 0
        rn = (x.shape[0] - 1) * (x - x[0]) / (x[-1] - x[0])
        weights = scipy.integrate.newton_cotes(rn)[0]
        return (x[-1] - x[0]) / (x.shape[0] - 1) * np.dot(weights, f)
    ret = 0
    for idx in range(0, x.shape[0], p - 1) :
        ret += newton_cotes(x[idx:idx + p], f[idx:idx + p])
    return ret


# first we generate a list of positions and magnitudes considering the shape of the luminosity function

def generate_random(wv0, sigma, sli , num, magmin, magmax, xpix, ypix, path, show ,rotate=False):
    
# consider the velocity dispersion

# consider the velocity dispersion
    if wv0 != None and sigma != None:
        mu, sigma = wv0, sigma # mean and standard deviation
        s = np.random.normal(mu, sigma, num*sli)
        
    if show == True:
        count, bins, ignored = plt.hist(s, 20, density=True)
        plt.plot(bins, 1/(sigma * np.sqrt(2 * np.pi)) *
                np.exp( - (bins - mu)**2 / (2 * sigma**2) ),
                    linewidth=2, color='k')
        plt.vlines(mu,0,0.04,color='k')
        plt.show()
            
            
    for p in range(1,sli+1):
# parameters: num, maximum amount of sources per slice
#             magmin,magmax, self explanatorry

        num = num
        magmin = magmin
        magmax = magmax
    
# we establish the shape of the lumfunc
        lumf = idlwrap.fltarr(2,100)
        for i in range(100):
            lumf[:,0][i] = magmin +((magmax-magmin)/100)*i
            lumf[:,1][i] = np.exp(0.307*lumf[:,0][i])*(1-np.exp(3*(magmin-lumf[:,0][i])))
        
        lumf[:,1] = lumf[:,1] + np.abs(lumf[1,0])
            
# we interpolate

        result = idl_tabulate(lumf[:,0],lumf[:,1])
        lumf[:,1] = (num/result)*lumf[:,1]
        
        area = idl_tabulate(lumf[:,0],lumf[:,1])
            
            
# check
        
        if show == True:
            plt.title('Ciardullo (1989) Luminosity function (input)')
            plt.plot(lumf[:,0],lumf[:,1])
            plt.xlabel('$m_{5007}$')
            plt.ylabel('$N_{PN}$')
            plt.show()
         

        nbin = 18
        dm = (magmax-magmin)/nbin

        cmag = idlwrap.fltarr(nbin)
        numpar = idlwrap.fltarr(nbin)
            
        cmag[0] = magmin+dm/2

        for i in range(1,nbin):
            cmag[i] = cmag[i-1]+dm

        for i in range(nbin):
            l = 0
            while(lumf[:,0][l]<=cmag[i]):
                l = l+1
            numero = random.random()
    
            if (numero>0.5):
                u = 1
            if (numero<=0.5):
                u = -1
        
            numpar[i] = int(((lumf[:,1][l-1]+lumf[:,1][l])/2)*dm)
            
            
        
        if show == True:
            plt.title('Binned PNLF')
            plt.xlabel('$m_{5007}$')
            plt.ylabel('$N_{PN}$')
            plt.bar(cmag,numpar,width=dm, edgecolor='w', linewidth=2)
            plt.show()        
        
        ocubin = idlwrap.fltarr(nbin)
        cc = 0

        for i in range(nbin):
            cc = cc+numpar[i]
            
        if(cc<num):
            for i in range(int(num-cc)):
                random.seed(10)
                numero = int(random.random()*nbin)
                numpar[numero]=numpar[numero]+1
        num = cc
        magnipar = idlwrap.fltarr(num)

        
        if show == True:
            plt.title('Binned PNLF (logarithmic)')
            plt.xlabel('$m_{5007}$')
            plt.ylabel('$\log_{10} N_{PN}$')
            plt.bar(cmag,np.log10(numpar), width=dm, edgecolor='w', linewidth=2)
            plt.show()
       
        a = idlwrap.fltarr(3,num)
        aa = idlwrap.fltarr(3,num)

        i = 0
        for i in range(int(num)):
            l = 0
            for j in range(nbin):
                if(ocubin[j]<numpar[j]):
                    l = l+1
            ind = idlwrap.fltarr(l)
            for ii in range(l):
                for j in range(nbin):
                    if(ocubin[j]<numpar[j]):
                        ind[ii] = j
            num1 = int(random.random()*l)

            j = int(ind[num1])
            ocubin[j] = ocubin[j] + 1

            numero = random.random()
            if (numero<0.5):
                magnipar[i] = random.random()*(dm/2)+cmag[j]
            if(numero>0.5):
                magnipar[i] = cmag[j] - random.random()*(dm/2)
            a[:,2][i] = magnipar[i]

            
        random.seed(10)
        num1 = int(random.random()*l)
        j = int(ind[num1])
        ocubin[j] = ocubin[j] + 1

        numero = random.random()
        if (numero<0.5):
            magnipar[i] = random.random()*(dm/2)+cmag[j]
        if(numero>0.5):
            magnipar[i] = cmag[j] - random.random()*(dm/2)
            
# assign coordinates to the magnitudes
            
        x_pix = xpix
        y_pix = ypix

        b = idlwrap.fltarr(2,num)
        for i in range(int(num)):
            a[:,0][i] = x_pix * random.random() 
            a[:,1][i] = y_pix * random.random() 
            b[:,0][i] = (a[:,0][i]*np.cos(-0.6)-a[:,1][i]*np.sin(-0.6))
            b[:,1][i] = (a[:,1][i]*np.cos(-0.6)+a[:,0][i]*np.sin(-0.6))+170

        
        if show == True:
            sc=plt.scatter(a[:,0],a[:,1], s=3, c=a[:,2], vmin=magmin, vmax=magmax)
            plt.title('Distribution on Detector')
            plt.xlabel("X [pix]")
            plt.ylabel("Y [pix]")
            cb=plt.colorbar(sc)
            cb.set_label('$m_{5007}$')
            plt.show()

#        binw = int((magmax-magmin)/dm)-1
#        result2 = np.histogram(magnipar,bins=binw,range=(magmin,magmax))

        #plt.plot(cmag,result2[1])
        #plt.show()
        #plt.plot(lumf[:,0],np.log10(lumf[:,1]*dm))
        #plt.show()
 

        if rotate==True: numbers = np.column_stack((b[:,0],b[:,1],a[:,2]))
        else: numbers = np.column_stack((a[:,0],a[:,1],a[:,2]))
                
        
        
# matching with the velocity dispersion

        if wv0 != None and sigma != None:
            wv = (wv0-sli/2)+(1.25*p-1)

            indexes = np.where((s>wv)&(s<wv+1.25))
            ar = s[indexes]
    
        mg = np.array([[0,0,0,0]])
        for j in range(len(ar)):
            random.shuffle(numbers[:,2])
            element = np.array([[numbers[:,0][j],numbers[:,1][j],numbers[:,2][j],ar[j]]])
            mg = np.concatenate((mg,element),axis=0)
        mg = np.delete(mg,(0),axis=0)

        filename = 'cat_{}.dat'.format(p)
        tab = Table(data=[mg[:,0], mg[:,1], mg[:,2]], names=('x0', 'y0', 'mag'))
        tab.write(path+filename, format='ascii',overwrite=True)
        
    return tab
        