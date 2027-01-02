;+
; NAME:
;   DMAG2STAR
;
; PURPOSE: 
;   Given the luminosity of a reference star and the delta mag to another,
;   interpolates Mamajek's table to determine the properties of
;   the other star.
;
; DESCRIPTION:
;   This is intended to give rough starting values for an AO-detected
;   companion star.
;
; CALLING SEQUENCE:
;    dmag2star, lstar1, dmag, rstar2, mstar2, teff2
;
; INPUTS:
;    LSTAR1 - The luminoisty of the reference star (lsun)
;
;    DMAG   - The difference in magnitude between the reference star
;             and the other star.
; OUTPUTS:
;
;    RSTAR2 - The stellar radius of the companion (rsun)
;    MSTAR2 - The stellar mass of the companion (msun)
;    TEFF2  - The stellar effective temperature of the companion (K)
;
; OPTIONAL INPUTS:
;    MINMASS - The minimum mass. Nominally, Mamajek's table
;              goes to 0.075 msun. However, if you're deriving
;              properties to seed a MIST fit, the minimum mass should
;              be 0.1 (the default).
;
; MODIFICATION HISTORY
;  2042/08 -- Public release -- Jason Eastman (CfA)
;-
pro dmag2star, lstar1, dmag, rstar2, mstar2, teff2, minmass=minmass
  
  if n_elements(minmass) eq 0 then minmass = 0.1d0
  
  mamajek = read_mamajek()
  good = where(mamajek.mstar ge minmass)
  mstartab = mamajek.mstar[good]
  rstartab = mamajek.rstar[good]
  lstartab = 10^mamajek.logl[good]
  tefftab = mamajek.teff[good]

  ;; compute lstar2 from lstar1 and delta mag
  lstar2 = lstar1*(10^(-0.4*dmag))
  
  ;; interpolate table at lstar2
  lstarx = interpol(indgen(n_elements(lstartab)),lstartab,lstar2)
  rstar2 = interpolate(rstartab,lstarx)
  mstar2 = interpolate(mstartab,lstarx)
  teff2 = interpolate(tefftab,lstarx)

;   ;; take the nearest match, don't bother interpolating
;   junk = min(abs(lstartab - lstar2),ndx)
;   rstar2 = rstartab[ndx]
;   mstar2 = mstartab[ndx]
;   teff2 = tefftab[ndx]
  
  ;; if this is used for a starting value,
  ;; we can't start off the MIST grid
  if mstar2 lt minmass then begin
     rstar2 = rstartab[n_elements(rstartab)-1]
     mstar2 = mstartab[n_elements(rstartab)-1]
     teff2 = tefftab[n_elements(rstartab)-1]
  endif
  
end
