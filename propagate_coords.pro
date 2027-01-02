;+
; NAME:
;   PROPAGATE_COORDS
;
; PURPOSE: 
;   Propagated celestial coordinates from one epoch to another.
;
; DESCRIPTION:
;
;    translation from SORA python code "spatial_motion"
;    https://github.com/riogroup/SORA/blob/master/sora/star/utils.py
;    to implement Butkevich & Lindegren, 2014
;    https://ui.adsabs.harvard.edu/abs/2014A%26A...570A..62B
;
; CALLING SEQUENCE:
;   propagate_coords, ra, dec, pmra, pmdec, parallax=parallax, rad_vel=rad_vel, dt=dt
; 
; INPUTS:
;
;   RA    - Right Ascension of the star at t=0 epoch, in deg.
;   DEC   - Declination of the star at t=0 epoch, in deg.
;   PMRA  - Proper Motion in RA of the star at t=0 epoch, in mas/year.
;   PMDEC - Proper Motion in DEC of the star at t=0 epoch, in mas/year.
;
; OPTIONAL INPUTS:
;
;   PARALLAX - Parallax of the star at t=0 epoch, in mas.
;              Default=0d0 mas
;
;   RAD_VEL  - Radial Velocity of the star at t=0 epoch, in km/s.
;              Default=0 km/s
;   DT       - Variation of time from catalogue epoch, in days.
;
;   COV_MATRIX - 6x6 covariance matrix. (not implemented)
;  
; MODIFICATION HISTORY
; 
;  2024/08 -- Documented.
;
;-
pro propagate_coords, ra_0, dec_0, pmra_0, pmdec_0, epoch_0, epoch, ra, dec, parallax_0=parallax_0, parallax=parallax, rad_vel_0=rad_vel_0 ;, cov_matrix=Nonep
  
  const = mkconstants()
  
  A = const.au/1d5                     ;; Astronomical units in km
  c = const.c/1d5*const.day*365.25d0   ;; c in km/year
  
  par = 1
  ;; Eliminate negative or zero parallaxes
  if n_elements(parallax_0) eq 0 then begin
     par = 0B
     parallax_0 = 1e-4
  endif else if parallax_0 le 0 then begin
     par = 0B
     parallax_0 = 1e-4
  endif

  if n_elements(rad_vel_0) eq 0 then rad_vel_0 = 0d0
  
  if n_elements(cov_matrix) ne 0 and n_elements(cov_matrix) ne 36 then $
     message, 'Covariance matrix must be a 6x6 matrix'
  
  ra0 = ra_0*!dpi/180d0                        ;; deg to radians
  dec0 = dec_0*!dpi/180d0                      ;; deg to radians
  parallax0 = parallax_0/1d3/3600*!dpi/180d0   ;; mas to radians
  pmra0 = pmra_0/1d3/3600*!dpi/180d0           ;; mas/yr to radians/yr
  pmdec0 = pmdec_0/1d3/3600*!dpi/180d0         ;; mas/yr to radians/yr
  rad_vel0 = rad_vel_0/A*const.day*365.25d0    ;; km/s to AU/yr
  dt0 = (epoch-epoch_0)/365.25d0               ;; yr

  ;; normal triad relative to the celestial sphere
  ;; p0 points to growing RA, q0 to growing DEC and r0 to growing distance.
  p0 = [-sin(ra0), cos(ra0), 0.0]
  q0 = [-sin(dec0)*cos(ra0), -sin(dec0)*sin(ra0), cos(dec0)]
  r0 = [cos(dec0)*cos(ra0), cos(dec0)*sin(ra0), sin(dec0)]

  b0 = A/parallax0
  tau_0 = b0/c
  tau_A = A/c
  
  vec_b0 = b0*r0                        ;; distance vector
  vec_u0 = vec_b0/sqrt(total(vec_b0^2)) 
  vec_mi0 = p0*pmra0 + q0*pmdec0        ;; proper motion vector
  
  mi_r0 = rad_vel0/b0
  mi0 = sqrt(pmra0^2+pmdec0^2)  ;; total proper motion
  
  v0 = b0*(r0*mi_r0+vec_mi0) ;; apparent space velocity
  v_r0 = sqrt(total(v0^2))
  
  ;; Scaling factors of time, distance and velocity due to light time       
  v0xvecb0 = crossp(v0,vec_b0)

  f_T = ((dt0 + 2d0*tau_0)/(tau_0+(1d0-v_r0/c)*dt0 + sqrt(total((vec_b0+v0*dt0)^2) + (2d0*dt0/(c^2*tau_0))*total(v0xvecb0^2))/c))
  f_D = sqrt(1d0+2*mi_r0*dt0*f_T + (mi0^2 + mi_r0^2)*(dt0*f_T)^2)
  f_V = (1d0 + (tau_A/parallax0)*(mi_r0*(f_D - 1d0) + f_D*(mi0^2 + mi_r0^2)*dt0*f_T))

  vec_u = (r0*(1 + mi_r0*dt0*f_T) + vec_mi0*dt0*f_T)*f_D
  vec_mi = (vec_mi0*(1 + mi_r0*dt0*f_T) - vec_u0*mi0^2*f_T)*f_D^3*f_V
  mi_r = (mi_r0 + (mi0^2 + mi_r0^2)*dt0*f_T)*f_D^2*f_V

  dec = asin(vec_u[2])*180d0/!dpi                            ;; new dec (deg)
  ra = atan(vec_u[1]/cos(dec0), vec_u[0]/cos(dec0))*180d0/!dpi ;; new ra (deg)
  parallax = parallax_0*f_D*180d0/!dpi*3600d0*1d3            ;; new parallax (mas)

  if ra lt 0 then ra += 360 ;; 0 <= RA < 360.0
  
  
  ;; if par:
  ;;     coord = SkyCoord(ra*u.rad, dec*u.rad, new_dist*u.km)
  ;; else:
  ;;     coord = SkyCoord(ra*u.rad, dec*u.rad)
  
  ;; if n_elements(cov_matrix) eq 0 then return, coord
  
  ;; p = np.array([-np.sin(ra), np.cos(ra), 0.0])
  ;; q = np.array([-np.sin(dec)*np.cos(ra), -np.sin(dec)*np.sin(ra), np.cos(dec)])
  
  ;; Z = np.sqrt(1 + (dt0 + 2*tau_A/parallax0)*mi0^2*dt0 + (2 + mi_r0*dt0)*mi_r0*dt0)
  ;; Y = parallax0*dt0 + tau_A*(1 + Z - mi_r0*dt0)
  ;; X = parallax0*dt0 + 2*tau_A
  
  ;; # partial derivatives of the logarithm of the velocity factor
  ;; # chi_parallax = (1/parallax0)*(1 - f_V)  # not used
  ;; chi_pm = (tau_A/parallax0)*dt0*f_T*f_D*(mi_r*dt0*f_T - 2*f_V)
  ;; chi_r = (tau_A/parallax0)*(f_V + f_D*(f_V + (1 + mi_r0*dt0*f_T)*(mi_r*dt0*f_T - 2*f_V)))
  ;; # chi_T = -(tau_A/parallax0)*f_D^3*mi0^2*dt0*f_T  # not used
  
  ;; # partial derivatives of the logarithmic of the time factor
  ;; psi_parallax = dt0/X - (dt0/Y)*(1 - (mi0^2*tau_A^2)/(Z*parallax0^2))
  ;; psi_pm = -((dt0*tau_A)/(Y*Z))*(dt0 + 2*tau_A/parallax0)
  ;; psi_r = -(dt0*tau_A/Y)*((1 + mi_r0*dt0)/Z - 1)
  
  ;; ni = vec_mi*(1 - dt0*f_T*(3*mi_r/f_V + (tau_A/parallax0)*mi0^2*f_D^3*f_V)) - vec_mi0*f_D^3*f_V
  ;; eta = mi_r*(1 - dt0*f_T*(2*mi_r/f_V + (tau_A/parallax0)*mi0^2*f_D^3*f_V)) - mi_r0*f_D^2*f_V
  
  ;; p_l = p/np.linalg.norm(p)
  ;; q_l = q/np.linalg.norm(q)
  
  ;; pmra = np.dot(p_l, vec_mi)  # new pmra
  ;; pmdec = np.dot(q_l, vec_mi)  # new pmdec
  
  ;; # Jacobian matrix
  ;; J = np.zeros((6, 6))
  
  ;; # d(alpha)/d(valores inicias)
  ;; J[0, 0] = np.dot(p_l, p0)*(1 + mi_r0*dt0*f_T)*f_D - np.dot(p_l, r0)*pmra0*dt0*f_T*f_D
  ;; J[0, 1] = np.dot(p_l, q0)*(1 + mi_r0*dt0*f_T)*f_D - np.dot(p_l, r0)*pmdec0*dt0*f_T*f_D
  ;; J[0, 2] = - np.dot(p_l, r0)*f_D*psi_parallax
  ;; J[0, 3] = np.dot(p_l, p0)*dt0*f_T*f_D - np.dot(p_l, r0)*pmra0*f_D*psi_pm
  ;; J[0, 4] = np.dot(p_l, q0)*dt0*f_T*f_D - np.dot(p_l, r0)*pmdec0*f_D*psi_pm
  ;; J[0, 5] = - pmra*(dt0*f_T)^2/f_V - np.dot(p_l, r0)*f_D*psi_r
  
  ;; # d(delta)/d(valores inicias)
  ;; J[1, 0] = np.dot(q_l, p0)*(1 + mi_r0*dt0*f_T)*f_D - np.dot(q_l, r0)*pmra0*dt0*f_T*f_D
  ;; J[1, 1] = np.dot(q_l, q0)*(1 + mi_r0*dt0*f_T)*f_D - np.dot(q_l, r0)*pmdec0*dt0*f_T*f_D
  ;; J[1, 2] = - np.dot(q_l, r0)*f_D*psi_parallax
  ;; J[1, 3] = np.dot(q_l, p0)*dt0*f_T*f_D - np.dot(q_l, r0)*pmra0*f_D*psi_pm
  ;; J[1, 4] = np.dot(q_l, q0)*dt0*f_T*f_D - np.dot(q_l, r0)*pmdec0*f_D*psi_pm
  ;; J[1, 5] = - pmdec*(dt0*f_T)^2/f_V - np.dot(q_l, r0)*f_D*psi_r
  
  ;; # d(parallax)/d(valores inicias)
  ;; J[2, 0] = 0
  ;; J[2, 1] = 0
  ;; J[2, 2] = f_D - parallax*(mi_r*dt0*f_T/f_V)*psi_parallax
  ;; J[2, 3] = - parallax*pmra0*((dt0*f_T)^2*f_D^2 + (mi_r*dt0*f_T/f_V)*psi_pm)
  ;; J[2, 4] = - parallax*pmdec0*((dt0*f_T)^2*f_D^2 + (mi_r*dt0*f_T/f_V)*psi_pm)
  ;; J[2, 5] = - parallax*((1 + mi_r0*dt0*f_T)*dt0*f_T*f_D^2 + (mi_r*dt0*f_T/f_V)*psi_r)
  
  ;; # d(pmra)/d(valores inicias)
  ;; J[3, 0] = - np.dot(p_l, p0)*mi0^2*dt0*f_T*f_D^3*f_V - np.dot(p_l, r0)*pmra0*(1+mi_r0*dt0*f_T)*f_D^3*f_V
  ;; J[3, 1] = - np.dot(p_l, q0)*mi0^2*dt0*f_T*f_D^3*f_V - np.dot(p_l, r0)*pmdec0*(1+mi_r0*dt0*f_T)*f_D^3*f_V
  ;; J[3, 2] = np.dot(p_l, ni)*psi_parallax
  ;; J[3, 3] = np.dot(p_l, p0)*(1 + mi_r0*dt0*f_T)*f_D^3*f_V - 2*np.dot(p_l, r0)*pmra0*dt0*f_T*f_D^3*f_V \
  ;;     - 3*pmra*pmra0*(dt0*f_T)^2*f_D^2*f_V + pmra*pmra0*chi_pm + np.dot(p_l, ni)*pmra0*psi_pm
  ;; J[3, 4] = np.dot(p_l, q0)*(1 + mi_r0*dt0*f_T)*f_D^3*f_V - 2*np.dot(p_l, r0)*pmdec0*dt0*f_T*f_D^3*f_V \
  ;;     - 3*pmra*pmdec0*(dt0*f_T)^2*f_D^2*f_V + pmra*pmdec0*chi_pm + np.dot(p_l, ni)*pmdec0*psi_pm
  ;; J[3, 5] = np.dot(p_l, (vec_mi0*f_D - 3*vec_mi*(1 + mi_r0*dt0*f_T)))*dt0*f_T*f_D^2*f_V
  
  ;; # d(pmdec)/d(valores inicias)
  ;; J[4, 0] = - np.dot(q_l, p0)*mi0^2*dt0*f_T*f_D^3*f_V - np.dot(q_l, r0)*pmra0*(1+mi_r0*dt0*f_T)*f_D^3*f_V
  ;; J[4, 1] = - np.dot(q_l, q0)*mi0^2*dt0*f_T*f_D^3*f_V - np.dot(q_l, r0)*pmdec0*(1+mi_r0*dt0*f_T)*f_D^3*f_V
  ;; J[4, 2] = np.dot(q_l, ni)*psi_parallax
  ;; J[4, 3] = np.dot(q_l, p0)*(1 + mi_r0*dt0*f_T)*f_D^3*f_V - 2*np.dot(q_l, r0)*pmra0*dt0*f_T*f_D^3*f_V \
  ;;     - 3*pmdec*pmra0*(dt0*f_T)^2*f_D^2*f_V + pmdec*pmra0*chi_pm + np.dot(q_l, ni)*pmra0*psi_pm
  ;; J[4, 4] = np.dot(q_l, q0)*(1 + mi_r0*dt0*f_T)*f_D^3*f_V - 2*np.dot(q_l, r0)*pmdec0*dt0*f_T*f_D^3*f_V \
  ;;     - 3*pmdec*pmdec0*(dt0*f_T)^2*f_D^2*f_V + pmdec*pmdec0*chi_pm + np.dot(q_l, ni)*pmdec0*psi_pm
  ;; J[4, 5] = np.dot(q_l, (vec_mi0*f_D - 3*vec_mi*(1 + mi_r0*dt0*f_T)))*dt0*f_T*f_D^2*f_V
  
  ;; # d(rad_vel)/d(valores inicias)
  ;; J[5, 0] = 0
  ;; J[5, 1] = 0
  ;; J[5, 2] = eta*psi_parallax
  ;; J[5, 3] = 2*pmra0*(1 + mi_r0*dt0*f_T)*dt0*f_T*f_D^4*f_V + pmra0*mi_r*chi_pm + pmra0*eta*psi_pm
  ;; J[5, 4] = 2*pmdec0*(1 + mi_r0*dt0*f_T)*dt0*f_T*f_D^4*f_V + pmdec0*mi_r*chi_pm + pmdec0*eta*psi_pm
  ;; J[5, 5] = ((1 + mi_r0*dt0*f_T)^2 - mi0^2*(dt0*f_T)^2)*f_D^4*f_V + mi_r*chi_r + eta*psi_r
  
  ;; # Propagated covariance matrix
  ;; C = np.matmul(J, np.matmul(cov_matrix, J.T))
  
  ;; err = np.array([np.sqrt(C[i, i]) for i in np.arange(3)])
  ;; if not par:
  ;;     err = err[:2]
  
  ;; return coord, err
  
end
