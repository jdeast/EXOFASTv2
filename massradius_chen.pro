; https://ui.adsabs.harvard.edu/abs/2017ApJ...834...17C/abstract
function massradius_chen, mp, rperr=rperr

  ;; Chen & Kipping (2017), Table 1: log10(R/R_earth) = C + S*log10(M/M_earth)
  ;; with C = 0.00346 for the Terran segment. Later segments inherit
  ;; this normalization (n1) so the relation stays continuous at each
  ;; transition mass
  n1 = 10d0^0.00346d0

  ;; Table 2
  if mp le 2.04d0 then begin
     ;; Terran worlds (<= 2.04 M_earth)
     rp = n1*mp^0.279d0
     rperr = rp*0.0403d0
  endif else if mp le 131.58079d0 then begin ;; 0.414 M_jupiter
     ;; Neptunian worlds (2.04 M_earth < Mp <= 0.414 M_jupiter)
     norm = n1*2.04d0^(0.279d0-0.589d0)
     rp = norm*mp^0.589d0
     rperr = rp*0.1460d0
  endif else if mp le 26644.8321d0 then begin ;; 0.08 M_sun
     ;; Jovian worlds (0.414 M_jupiter < Mp <= 0.08 M_sun)
     norm = n1*2.04d0^(0.279d0-0.589d0)*131.58079d0^(0.589d0+0.044d0)
     rp = norm*mp^(-0.044d0)
     rperr = rp*0.0737d0
  endif else begin
     ;; Stars (> 0.08 M_sun)
     norm = n1*2.04d0^(0.279d0-0.589d0)*131.58079d0^(0.589d0+0.044d0)*26644.8321d0^(-0.044d0-0.881d0)
     rp = norm*mp^(0.881d0)
     rperr = rp*0.0443d0 ;; Chen & Kipping 2017 Table 1: 4.43%
  endelse

  return, rp

end
