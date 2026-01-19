"""
Compact helper module extracted from `comp_gensrc_big.ipynb`.

Contains:
- idl_tabulate: composite Newton-Cotes integration
- generate_points_within_polygon: rejection-sampling points inside polygon
- generate_random: synthetic PN generation (keeps original behavior)

Note: heavy dependencies (photutils) are imported inside functions to
avoid loading them at module import time.
"""
import numpy as np
import random
from scipy import integrate
from shapely.geometry import Polygon, Point
from astropy.io import fits
from astropy.table import Table
from astropy.stats import sigma_clipped_stats
from astropy.modeling import models
import idlwrap
import matplotlib.pyplot as plt


def idl_tabulate(x, f, p=5):
    """Composite Newton-Cotes integration.

    Parameters
    ----------
    x : array-like
        Independent variable (e.g., magnitudes).
    f : array-like
        Function values at x.
    p : int
        Points per Newton-Cotes segment (default 5).

    Returns
    -------
    float
        Integral estimate of f over x.
    """
    def newton_cotes(xseg, fseg):
        if xseg.shape[0] < 2:
            return 0.0
        rn = (xseg.shape[0] - 1) * (xseg - xseg[0]) / (xseg[-1] - xseg[0])
        weights = integrate.newton_cotes(rn)[0]
        return (xseg[-1] - xseg[0]) / (xseg.shape[0] - 1) * np.dot(weights, fseg)

    ret = 0.0
    for idx in range(0, x.shape[0], p - 1):
        ret += newton_cotes(x[idx:idx + p], f[idx:idx + p])
    return ret


def generate_points_within_polygon(vertices, num_points):
    """Generate uniform random points inside a polygon using rejection sampling.

    Parameters
    ----------
    vertices : sequence of (x, y)
        Polygon vertices describing the footprint.
    num_points : int
        Number of points to generate.

    Returns
    -------
    list of (x, y)
        Random points inside an inset polygon (15 px inset to avoid edges).
    """
    og_polygon = Polygon(vertices)
    polygon = og_polygon.buffer(-15)
    points_within_polygon = []
    min_x, min_y, max_x, max_y = polygon.bounds

    while len(points_within_polygon) < num_points:
        pt = Point(random.uniform(min_x, max_x), random.uniform(min_y, max_y))
        if polygon.contains(pt):
            points_within_polygon.append((pt.x, pt.y))

    return points_within_polygon


def generate_random(numtot, magmin, magmax, sli, im, wv0=None, sigma=None, show=True, rotate=False):
    """Generate synthetic planetary nebulae and produce catalogues + fake FITS.

    This function preserves behavior from the notebook but is packaged here
    so the notebook can import and call it. Photutils imports are done inside
    the function to avoid making the module heavy at import time.
    """
    from photutils.datasets import make_model_sources_image, make_noise_image

    for p in range(1, sli + 1):
        # Build fine PNLF grid (Ciardullo 1989 form)
        lumf = idlwrap.fltarr(2, 100)
        for i in range(100):
            lumf[:, 0][i] = magmin + ((magmax - magmin) / 100) * i
            lumf[:, 1][i] = np.exp(0.307 * lumf[:, 0][i]) * (1 - np.exp(3 * (magmin - lumf[:, 0][i])))

        # Small offset and normalize to numtot
        lumf[:, 1] = lumf[:, 1] + np.abs(lumf[1, 0])
        result = idl_tabulate(lumf[:, 0], lumf[:, 1])
        if result == 0:
            continue
        lumf[:, 1] = (numtot / result) * lumf[:, 1]

        # === VISUALIZE PNLF (optional) ===
        if show:
            try:
                plt.figure(figsize=(9, 5))
                plt.plot(lumf[:, 0], lumf[:, 1], lw=2)
                plt.xlabel('$m_{5007}$')
                plt.ylabel('$N_{PN}$')
                plt.title('Ciardullo (1989) PNLF (normalized)')
                plt.grid(alpha=0.3)
                plt.show()
            except Exception:
                pass

        # Bin the PNLF and sample magnitudes
        nbin = 18
        dm = (magmax - magmin) / nbin
        cmag = idlwrap.fltarr(nbin)
        numpar = idlwrap.fltarr(nbin)
        cmag[0] = magmin + dm / 2
        for i in range(1, nbin):
            cmag[i] = cmag[i - 1] + dm

        for i in range(nbin):
            l = 0
            while lumf[:, 0][l] <= cmag[i]:
                l = l + 1
            numpar[i] = int(((lumf[:, 1][l - 1] + lumf[:, 1][l]) / 2) * dm)

        # === VISUALIZE BINNED PNLF (optional) ===
        if show:
            try:
                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))
                ax1.bar(cmag, numpar, width=dm, edgecolor='w')
                ax1.set_title('Binned PNLF')
                ax1.set_xlabel('$m_{5007}$')
                ax1.set_ylabel('N per bin')
                safe = np.clip(numpar, 1, None)
                ax2.bar(cmag, np.log10(safe), width=dm, edgecolor='w')
                ax2.set_title('Binned PNLF (log)')
                ax2.set_xlabel('$m_{5007}$')
                ax2.set_ylabel('$\\log_{10} N$')
                plt.tight_layout()
                plt.show()
            except Exception:
                pass

        # Ensure total source count
        ocubin = idlwrap.fltarr(nbin)
        cc = sum(numpar)
        if cc < numtot:
            for _ in range(int(numtot - cc)):
                idx = int(random.random() * nbin)
                numpar[idx] = numpar[idx] + 1

        num = int(sum(numpar))
        magnipar = idlwrap.fltarr(num)

        a = idlwrap.fltarr(3, num)
        aa = idlwrap.fltarr(3, num)

        i = 0
        for i in range(int(num)):
            l = 0
            for j in range(nbin):
                if (ocubin[j] < numpar[j]):
                    l = l + 1
            ind = idlwrap.fltarr(l)
            for ii in range(l):
                for j in range(nbin):
                    if (ocubin[j] < numpar[j]):
                        ind[ii] = j
            num1 = int(random.random() * l)

            j = int(ind[num1])
            ocubin[j] = ocubin[j] + 1

           # random.seed(20)

            numero = random.random()
            if (numero<0.5):
                magnipar[i] = random.random()*(dm/2)+cmag[j]
            if(numero>0.5):
                magnipar[i] = cmag[j] - random.random()*(dm/2)
            a[:,2][i] = magnipar[i]

            
        num1 = int(random.random()*l)
        j = int(ind[num1])
        ocubin[j] = ocubin[j] + 1

        numero = random.random()
        if (numero<0.5):
            magnipar[i] = random.random()*(dm/2)+cmag[j]
        if(numero>0.5):
            magnipar[i] = cmag[j] - random.random()*(dm/2)

        # Spatial coordinates: determine image footprint and sample inside it
        img = fits.open(im)
        img[1].data[np.isnan(img[1].data)] = -1000000
        contours = __import__('skimage.measure', fromlist=['find_contours']).find_contours(img[1].data, -1000000, fully_connected='low', positive_orientation='low')
        if len(contours) == 0:
            continue
        longest_contour = max(contours, key=len)
        yv, xv = longest_contour[:, 0], longest_contour[:, 1]
        polygon_vertices = [(xv[i], yv[i]) for i in range(len(xv))]
        generated_points = generate_points_within_polygon(polygon_vertices, len(a[:, 1]))
        a[:, 0], a[:, 1] = zip(*generated_points)

        numbers = np.column_stack((a[:, 0], a[:, 1], a[:, 2]))
        print(f'Processing slice {p} / {sli}')
        random.shuffle(numbers[:, 2])
        mg = numbers

        # Save catalogue (include photometric amplitude derived from m5007)
        # m5007 relation (Jacoby 1989): m = -2.5 log10(F) - 13.74  =>  F = 10**(-0.4 * (m + 13.74))
        mvals = np.array(mg[:, 2], dtype=float)

        filename = f'cat_{p}.dat'
        tab = Table(data=[mg[:, 0], mg[:, 1], mvals], names=('x_0', 'y_0', 'mag'))
        tab.write(filename, format='ascii', overwrite=True)

        # Create synthetic FITS
        new = fits.open(im)
        OIII_flux = new
        oiii_norm = OIII_flux[1].data
        mean, median, std = sigma_clipped_stats(oiii_norm, sigma=3.0)

        model = models.Moffat2D(gamma=3, alpha=2.45)
        shape = oiii_norm.shape

        try:
            from photutils.datasets import make_noise_image, make_model_sources_image
            noise = make_noise_image(shape, distribution='gaussian', mean=mean, stddev=std)
            # Convert magnitudes to fluxes using Jacoby (1989) and apply normalisation
            normalisation = (np.pi * model.gamma**2 / (model.alpha - 1.))
            tab['amplitude'] = (10**(-0.4 * (tab['mag'] + 13.74)) / normalisation) / np.power(10.0, -20)
            sources = tab['x_0', 'y_0', 'amplitude']
            stars = make_model_sources_image(shape, model, sources)
            OIII_flux[1].data = stars + OIII_flux[1].data
        except Exception:
            # If photutils not available or columns mismatch, skip source addition but still save image
            print('Warning: photutils not available or source table incompatible; skipped source injection.')

        # === VISUALIZE SYNTHETIC IMAGE (optional) ===
        if show:
            try:
                plt.figure(figsize=(10, 8))
                plt.imshow(OIII_flux[1].data, origin='lower', vmin=-10, vmax=15)
                # overlay footprint contour
                try:
                    plt.plot(xv, yv, color='yellow', lw=1.5)
                except Exception:
                    pass
                try:
                    xs = np.array(a[:, 0], dtype=float)
                    ys = np.array(a[:, 1], dtype=float)
                    plt.scatter(xs, ys, s=40, edgecolors='red', facecolors='none')
                except Exception:
                    pass
                plt.title(f'Synthetic image (slice {p})')
                plt.xlabel('X [pix]')
                plt.ylabel('Y [pix]')
                plt.show()
            except Exception:
                pass

        outputimage = f'fake_{p}.fits'
        OIII_flux.writeto(outputimage, overwrite=True)
        OIII_flux = None
        img = None
