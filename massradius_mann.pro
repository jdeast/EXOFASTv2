;+
; NAME:
;   MASSRADIUS_MANN
;
; PURPOSE: 
;   Uses the Mann relations
;      https://ui.adsabs.harvard.edu/abs/2015ApJ...804...64M/abstract (radius)
;      https://ui.adsabs.harvard.edu/abs/2019ApJ...871...63M/abstract (mass)
;   to compute the stellar mass and radius given Ks and [Fe/H]
;
; CALLING SEQUENCE:
;    massradius_mann, ks0, mstar, rstar, feh=feh,
;                     sigma_rstar=sigma_rstar, sigma_mstar=sigma_mstar, 
;                     distance=distance
;
; INPUTS:
;    KS0  - The K-band magnitude. If distance is given, this is
;           interpreted as the apparent magnitude. If distance is not
;           given, it's interpreted as the absolute magnitude.
; OPTIONAL INPUTS
;    FEH  - The stellar metallicity. If supplied, we use equation
;           5. If not, we use equation 4.
;    DISTANCE - The stellar distance (pc). If supplied, we
;               assume KS0 is the apparent magnitude and we compute the
;               absolute magnitude
; OUTPUTS:
;    MSTAR       - The stellar mass, in solar masses
;    RSTAR       - The stellar radius, in solar radii
;    SIGMA_MSTAR - The stellar mass uncertainty, in solar masses
;    SIGMA_RSTAR - The stellar radius uncertainty, in solar radii
;
; MODIFICATION HISTORY
; 
;  2023/08 -- Public release -- Jason Eastman
;  2024/06 -- Bug fix for 5th order term in mass
;  2026/08 -- Bug fix for [Fe/H] f term (multiply, not add) in radius
;             NOTE: the sign of f is wrong in the 2015 paper,
;             corrected in the 2016 erratum (it was always right here,
;             but almost reverted in this edit)
;-
pro massradius_mann, ks0, mstar, rstar, feh=feh, $
                     sigma_rstar=sigma_rstar, sigma_mstar=sigma_mstar,$
                     distance=distance, $
                     mstar_floor=mstar_floor, rstar_floor=rstar_floor

if n_elements(rstar_floor) eq 0 then rstar_floor = -1
if n_elements(mstar_floor) eq 0 then mstar_floor = -1
  
;; compute the absolute magnitude if given the apparent magnitude
if n_elements(distance) eq 0 then begin
   ks = ks0
endif else begin
   ks = ks0 - 5d0*alog10(distance/10d0)
endelse

;; Mann+ 2015 to get Rstar
if n_elements(feh) eq 0 then begin
   if rstar_floor eq -1 then rstar_floor = 0.0289d0
   ;; eq 4, table 1
   ai = [1.9515d0, -0.3520d0, 0.01680d0]            
   rstar = ai[0] + ai[1]*ks + ai[2]*ks^2
   sigma_rstar = rstar*rstar_floor
endif else begin
   if rstar_floor eq -1 then rstar_floor = 0.027d0
   ;; eq 5, table 1 -- f multiplies the polynomial. f = +0.04458 per
   ;; the 2016 erratum (ApJ 819, 87) and arXiv:1501.01635; the 2015
   ;; ApJ print run shows -0.04458 (press error). Do not flip it.
   ai = [1.9305d0, -0.3466d0, 0.01647d0,0.04458d0] 
   rstar = (ai[0] + ai[1]*ks + ai[2]*ks^2)*(1d0 + ai[3]*feh)
   sigma_rstar = rstar*rstar_floor
endelse

;; Mann+ 2019 to get mass
zp = 7.5d0
if n_elements(feh) eq 0 then begin
   if mstar_floor eq -1 then mstar_floor = 0.020d0
   ;; eq 4, table 6 (n=5)
   bi = [-0.642d0,-0.208d0,-8.43d-4,7.87d-3,1.42d-4,-2.13d-4]
   mstar = 10d0^(bi[0] + bi[1]*(ks-zp) + bi[2]*(ks-zp)^2 + bi[3]*(ks-zp)^3 + bi[4]*(ks-zp)^4 + bi[5]*(ks-zp)^5)
   sigma_mstar = mstar*mstar_floor
endif else begin
   if mstar_floor eq -1 then mstar_floor = 0.021d0
   ;; eq 5, table 6 (n=5)
   bi = [-0.647d0,-0.207d0,-6.53d-4,7.13d-3,1.84d-4,-1.6d-4,-0.0035]
   mstar = (1d0+feh*bi[6])*10d0^(bi[0] + bi[1]*(ks-zp) + bi[2]*(ks-zp)^2 + bi[3]*(ks-zp)^3 + bi[4]*(ks-zp)^4 + bi[5]*(ks-zp)^5)
   sigma_mstar = mstar*mstar_floor
endelse

;; mann 2015 mass relation (not nearly as good)
;bi = [0.5858d0, 0.3872d0, -0.1217d0, 0.0106d0, -2.7262d-4] 
;mstar = bi[0] + bi[1]*ks + bi[2]*ks^2 + bi[3]*ks^3 + bi[4]*ks^4
;sigma_mstar = mstar*0.018d0

end
